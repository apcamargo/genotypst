//! Circular genome map layout: rings, radius fitting, labels, and leaders.
//!
//! The radius depends on the room external labels need, and which labels are
//! external depends on the radius, so both are resolved together here. Lengths
//! are in points relative to the map center, with y pointing down. Angles are in
//! radians, clockwise from 12 o'clock.

use crate::circular_labels::{
    Effort, ExternalLabel, LabelSpec, Sector, Side, Spacing, Zone, place_labels,
};
use crate::feature::{Feature, FeatureLabel, InlineText, LabelSize, validate_features};
use crate::geometry::{Line, Point, Rect, RotatedBox, distance, half_chord, interpolate, polar};
use crate::inline::{FeatureSpan, InlineLabelStyle};
use crate::intervals::{EPSILON_PT, visible_intervals};
use crate::tracks::{StackEdge, TrackOptions, TrackStack};
use serde::{Deserialize, Serialize};
use std::f64::consts::{FRAC_PI_2, TAU};

/// Outer ring radius used when the available width is unbounded.
const UNBOUNDED_RADIUS_PT: f64 = 140.0;

/// Layouts tried to find the largest radius that fits the available width.
const RADIUS_ATTEMPTS: usize = 10;
/// Other radii tried once a layout fits.
const RADIUS_REFINEMENTS: usize = 1;
/// Parts into which the range of radii is split when no layout fits.
const FALLBACK_RADII: u32 = 12;
/// Unused fraction of the width at which the search stops.
const ACCEPTED_SLACK: f64 = 0.01;
const WIDTH_TOLERANCE_PT: f64 = 1e-6;

/// Cost of a label inside the rings when the side is automatic, relative to moving it
/// one level away from the rings. It is high enough that labels only go inside where
/// they would be crowded outside.
const INSIDE_COST: f64 = 6.0;
/// Cost of a label on the opposite side of the requested one. It only happens to
/// labels that do not fit.
const WRONG_SIDE_COST: f64 = 1000.0;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
enum LabelSide {
    Outside,
    Inside,
    /// Outside, except for the labels that would be too crowded there.
    Auto,
}

/// Request from Typst for a complete circular layout.
#[derive(Debug, Clone, Deserialize)]
pub(crate) struct CircularRequest {
    /// Available width, or `None` when it is unbounded.
    width_pt: Option<f64>,
    length: u64,
    rotation_rad: f64,
    tracks: TrackOptions,
    backbone_thickness_pt: f64,
    head_length_pt: f64,
    inline_label_style: InlineLabelStyle,
    label_side: LabelSide,
    label_track_gap_pt: f64,
    label_leader_offset_pt: f64,
    label_horizontal_gap_pt: f64,
    label_vertical_gap_pt: f64,
    label_line_distance_pt: f64,
    features: Vec<Feature>,
    axis: Option<Axis>,
    center_label: Option<LabelSize>,
}

#[derive(Debug, Clone, Deserialize)]
struct Axis {
    outside: bool,
    track_gap_pt: f64,
    tick_height_pt: f64,
    label_gap_pt: f64,
    /// Alternative tick selections, from most to least dense.
    tick_sets: Vec<Vec<Tick>>,
}

#[derive(Debug, Clone, Deserialize)]
struct Tick {
    position: u64,
    width_pt: f64,
    height_pt: f64,
}

/// Resolved layout returned to Typst.
#[derive(Debug, Clone, Serialize)]
pub(crate) struct CircularResponse {
    width_pt: f64,
    height_pt: f64,
    center_x_pt: f64,
    center_y_pt: f64,
    backbone_radius_pt: f64,
    features: Vec<PlacedFeature>,
    inline_labels: Vec<PlacedInlineLabel>,
    external_labels: Vec<PlacedExternalLabel>,
    axis: Option<PlacedAxis>,
}

#[derive(Debug, Clone, Serialize)]
struct PlacedFeature {
    inner_radius_pt: f64,
    outer_radius_pt: f64,
    start_rad: f64,
    end_rad: f64,
    /// Angle covered by the arrowhead.
    head_rad: f64,
}

/// Label drawn along its feature. The radius is that of the middle of the
/// cap height.
#[derive(Debug, Clone, Serialize)]
struct PlacedInlineLabel {
    source_index: usize,
    radius_pt: f64,
    angle_rad: f64,
    /// Whether the text reads counterclockwise, so that it stays upright.
    flipped: bool,
}

/// Horizontal label with the visible parts of its leader. `top_pt` is the top of
/// the cap height.
#[derive(Debug, Clone, Serialize)]
struct PlacedExternalLabel {
    source_index: usize,
    left_pt: f64,
    top_pt: f64,
    leader_paths: Vec<Vec<Point>>,
}

#[derive(Debug, Clone, Serialize)]
struct PlacedAxis {
    tick_set: usize,
    tick_start_radius_pt: f64,
    tick_end_radius_pt: f64,
    label_radius_pt: f64,
    ticks: Vec<PlacedTick>,
}

#[derive(Debug, Clone, Serialize)]
struct PlacedTick {
    angle_rad: f64,
    flipped: bool,
}

/// Radii that depend only on the outer radius of the outermost ring.
#[derive(Debug, Clone, Copy)]
struct Frame {
    outer_radius: f64,
    backbone_radius: f64,
    axis: Option<AxisRadii>,
    /// Outer and inner radii of everything drawn on or beside the rings.
    outer_extent: f64,
    inner_extent: f64,
    /// Outer and inner radii of the rings where no feature was moved to an additional
    /// one, without the coordinate axis.
    outer_edge: f64,
    inner_edge: f64,
}

#[derive(Debug, Clone, Copy)]
struct AxisRadii {
    tick_start: f64,
    tick_end: f64,
    label: f64,
}

#[derive(Debug, Clone)]
struct Plan {
    frame: Frame,
    inline: Vec<PlacedInlineLabel>,
    external: Vec<ExternalLabel>,
    bounds: Rect,
}

/// Request with everything that does not depend on the radius resolved.
struct Layout<'a> {
    request: &'a CircularRequest,
    rings: TrackStack,
    /// Maximum `(width, height)` of any axis tick label.
    axis_tick_size: Option<(f64, f64)>,
}

pub(crate) fn compute_layout(request: &CircularRequest) -> Result<CircularResponse, String> {
    if request.length == 0 {
        return Err("length must be at least 1".to_string());
    }
    validate_features(&request.features, request.length)?;
    let layout = Layout::new(request);
    let plan = layout.fit()?;
    Ok(layout.finish(plan))
}

/// Returns whether text centered at an angle must be flipped to stay upright.
fn is_flipped(angle: f64) -> bool {
    let angle = angle.rem_euclid(TAU);
    angle > FRAC_PI_2 + 1e-9 && angle < 3.0 * FRAC_PI_2 - 1e-9
}

/// Returns the box around an arc. The part between the arc and the center may
/// extend beyond it.
fn arc_bounds(radius: f64, start: f64, sweep: f64) -> Rect {
    let first_quarter = (start / FRAC_PI_2).ceil() as i64;
    let last_quarter = ((start + sweep) / FRAC_PI_2).floor() as i64;
    (first_quarter..=last_quarter)
        .map(|quarter| polar(radius, quarter as f64 * FRAC_PI_2))
        .fold(
            Rect::around(polar(radius, start), polar(radius, start + sweep)),
            |bounds, point| bounds.include(point),
        )
}

impl<'a> Layout<'a> {
    fn new(request: &'a CircularRequest) -> Self {
        let style = &request.inline_label_style;
        let rings = TrackStack::new(
            &request.features,
            request.length,
            request.tracks,
            style.feature_height_pt,
        );
        let axis_tick_size = request.axis.as_ref().map(|axis| {
            axis.tick_sets
                .iter()
                .flatten()
                .fold((0.0_f64, 0.0_f64), |(w, h), tick| {
                    (w.max(tick.width_pt), h.max(tick.height_pt))
                })
        });
        Self {
            request,
            rings,
            axis_tick_size,
        }
    }

    /// Returns the angle of a zero-based position between two bases.
    fn angle(&self, position: f64) -> f64 {
        self.request.rotation_rad + TAU * position / self.request.length as f64
    }

    /// Returns the arc length of one base at `radius`.
    fn arc_scale(&self, radius: f64) -> f64 {
        TAU * radius / self.request.length as f64
    }

    /// Returns the start and end angles of a feature.
    fn feature_arc(&self, feature: &Feature) -> (f64, f64) {
        let span = feature.span();
        (self.angle(span.start as f64), self.angle(span.end as f64))
    }

    /// Returns the inner and outer radii of the ring that holds a feature.
    fn ring_radii(&self, outer_radius: f64, feature: usize) -> (f64, f64) {
        let outer = outer_radius - self.rings.feature_offset(feature);
        let height = self.request.inline_label_style.feature_height_pt;
        (outer - height, outer)
    }

    fn frame(&self, outer_radius: f64) -> Frame {
        let request = self.request;
        let half_stroke = request.inline_label_style.stroke_thickness_pt / 2.0;
        let innermost = outer_radius - self.rings.height();
        let backbone_radius = outer_radius - self.rings.backbone_offset();
        let half_backbone = request.backbone_thickness_pt / 2.0;
        let mut outer_extent = (outer_radius + half_stroke).max(backbone_radius + half_backbone);
        let mut inner_extent = (innermost - half_stroke).min(backbone_radius - half_backbone);

        let main = self.rings.main_range();
        let outer_edge = (outer_radius - main.0 + half_stroke).max(backbone_radius + half_backbone);
        let inner_edge = (outer_radius - main.1 - half_stroke).min(backbone_radius - half_backbone);

        let axis = request
            .axis
            .as_ref()
            .zip(self.axis_tick_size)
            .map(|(axis, (width, height))| {
                let offset = axis.tick_height_pt + axis.label_gap_pt + height / 2.0;
                let (tick_start, tick_end, label) = if axis.outside {
                    let tick_start = outer_extent + axis.track_gap_pt;
                    let label = tick_start + offset;
                    outer_extent = (label + height / 2.0).hypot(width / 2.0);
                    (tick_start, tick_start + axis.tick_height_pt, label)
                } else {
                    let tick_start = inner_extent - axis.track_gap_pt;
                    // The corners of a straight label reach farther out than its
                    // middle, so it moves inward to clear the tick.
                    let clearance = (tick_start - offset + height / 2.0).max(1.0);
                    let half_width = (width / 2.0).min(clearance);
                    let label = half_chord(clearance, half_width) - height / 2.0;
                    inner_extent = label - height / 2.0;
                    (tick_start, tick_start - axis.tick_height_pt, label)
                };
                AxisRadii {
                    tick_start,
                    tick_end,
                    label,
                }
            });

        Frame {
            outer_radius,
            backbone_radius,
            axis,
            outer_extent,
            inner_extent,
            outer_edge,
            inner_edge,
        }
    }

    /// Returns the densest tick selection whose labels do not collide.
    fn choose_tick_set(&self, axis: &Axis, radius: f64) -> Option<usize> {
        axis.tick_sets.iter().position(|ticks| {
            (0..ticks.len()).all(|index| {
                let tick = &ticks[index];
                let next = &ticks[(index + 1) % ticks.len()];
                let turn = if index + 1 == ticks.len() {
                    self.request.length
                } else {
                    0
                };
                let angle = TAU * (next.position + turn - tick.position) as f64
                    / self.request.length as f64;
                let needed = (tick.width_pt + next.width_pt) / 2.0 + tick.height_pt;
                angle * radius >= needed
            })
        })
    }

    /// Finds the largest radius whose labels fit the available width.
    fn fit(&self) -> Result<Plan, String> {
        let Some(width) = self.request.width_pt else {
            let radius = UNBOUNDED_RADIUS_PT.max(self.smallest_radius());
            return Ok(self.plan(radius, Effort::Full));
        };
        let smallest = self.smallest_radius();
        let largest = width / 2.0;
        if self.frame(smallest).outer_extent > largest + WIDTH_TOLERANCE_PT {
            return Err(
                "width is too small for the rings. Increase width, or reduce feature-height."
                    .to_string(),
            );
        }

        // Labels reach about as far from the rings at any radius, so the excess
        // width tells how much the radius should change. They spread farther when
        // they are crowded, so the steps grow until a layout fits. Drafts are
        // enough to get close.
        let mut effort = Effort::Draft;
        let mut best: Option<(f64, Plan)> = None;
        let mut refinements = 0;
        let mut too_large = largest;
        let mut radius = largest;
        for attempt in 1..=RADIUS_ATTEMPTS {
            if radius <= smallest || attempt + 1 >= RADIUS_ATTEMPTS {
                effort = Effort::Full;
            }
            let plan = self.plan(radius, effort);
            let slack = width - (plan.bounds.right - plan.bounds.left);
            let fits = slack >= -WIDTH_TOLERANCE_PT;
            if fits && effort == Effort::Draft {
                effort = Effort::Full;
                continue;
            }
            if fits {
                best = Some((radius, plan));
                if slack <= ACCEPTED_SLACK * width {
                    break;
                }
            } else {
                too_large = radius;
            }
            radius = match &best {
                None if radius <= smallest => break,
                None if attempt + 1 == RADIUS_ATTEMPTS => smallest,
                None => (radius + slack * attempt as f64 / 2.0).max(smallest),
                Some(_) if refinements == RADIUS_REFINEMENTS => break,
                // The largest radius already fits.
                Some((fitting, _)) if too_large <= *fitting => break,
                Some((fitting, _)) => {
                    refinements += 1;
                    let next = radius + slack / 2.0;
                    if next > *fitting && next < too_large {
                        next
                    } else {
                        (fitting + too_large) / 2.0
                    }
                }
            };
        }
        // A slightly different radius can make crowded labels take less room, and so
        // does the inside of the map.
        let fallback = || {
            let step = (largest - smallest) / f64::from(FALLBACK_RADII);
            let label_side = match self.request.label_side {
                LabelSide::Auto => LabelSide::Inside,
                side => side,
            };
            (1..FALLBACK_RADII)
                .map(|index| {
                    let radius = largest - f64::from(index) * step;
                    self.plan_with_side(radius, label_side, Effort::Full)
                })
                .find(|plan| plan.bounds.right - plan.bounds.left <= width + WIDTH_TOLERANCE_PT)
        };
        best.map(|(_, plan)| plan).or_else(fallback).ok_or_else(|| {
            "width is too small for the feature labels. Increase width, reduce label-size, or \
             shorten the labels."
                .to_string()
        })
    }

    /// Returns the outer radius that leaves a hole as wide as one ring.
    fn smallest_radius(&self) -> f64 {
        let hole = self.request.inline_label_style.feature_height_pt;
        let mut low = 0.0;
        let mut high = 1.0;
        while self.frame(high).inner_extent < hole {
            low = high;
            high *= 2.0;
        }
        for _ in 0..40 {
            let middle = (low + high) / 2.0;
            if self.frame(middle).inner_extent < hole {
                low = middle;
            } else {
                high = middle;
            }
        }
        high
    }

    fn plan(&self, outer_radius: f64, effort: Effort) -> Plan {
        self.plan_with_side(outer_radius, self.request.label_side, effort)
    }

    fn plan_with_side(&self, outer_radius: f64, label_side: LabelSide, effort: Effort) -> Plan {
        let frame = self.frame(outer_radius);
        let mut inline = Vec::new();
        let mut not_inline = Vec::new();
        for (index, feature) in self.request.features.iter().enumerate() {
            let Some(label) = feature.label else {
                continue;
            };
            if let Some(placed) = self.place_inline(outer_radius, index, label) {
                inline.push(placed);
                continue;
            }
            not_inline.push(index);
        }

        let sides = match label_side {
            LabelSide::Outside => &[Side::Outside][..],
            LabelSide::Inside | LabelSide::Auto => &[Side::Outside, Side::Inside],
        };
        let zones: Vec<_> = sides
            .iter()
            .map(|&side| self.zone(&frame, label_side, side))
            .collect();
        let external = self.place_external(&frame, &zones, &not_inline, effort);

        let edge = match &self.request.axis {
            Some(axis) if axis.outside => frame.outer_extent,
            _ => frame.outer_edge,
        };
        let edge = Rect::centered(2.0 * edge, 2.0 * edge);
        let sector_bounds = zones
            .iter()
            .filter(|zone| zone.side == Side::Outside)
            .flat_map(|zone| &zone.sectors)
            .map(|sector| arc_bounds(sector.radius, sector.start, sector.sweep))
            .fold(edge, |bounds, rect| bounds.union(&rect));

        // Leaders can bend farther out than labels that were moved aside.
        let bounds = external
            .iter()
            .map(|label| label.rect.include(label.bend()))
            .fold(sector_bounds, |bounds, rect| bounds.union(&rect));
        Plan {
            frame,
            inline,
            external,
            bounds,
        }
    }

    /// Returns the extent of a feature along a circle.
    fn feature_span(&self, index: usize, radius: f64) -> FeatureSpan {
        let feature = &self.request.features[index];
        let scale = self.arc_scale(radius);
        let span = feature.span();
        let left = span.start as f64 * scale;
        let right = span.end as f64 * scale;
        FeatureSpan {
            left,
            right,
            head: self.request.head_length_pt.min(right - left),
            strand: feature.strand,
        }
    }

    fn place_inline(
        &self,
        outer_radius: f64,
        index: usize,
        label: FeatureLabel,
    ) -> Option<PlacedInlineLabel> {
        let text = label.inline?;
        let style = &self.request.inline_label_style;
        let (inner, outer) = self.ring_radii(outer_radius, index);
        let radius = (inner + outer) / 2.0;
        let scale = self.arc_scale(radius);

        let ink_height = style.ink_height(label.height_pt);
        let (width, height) = match text {
            InlineText::Curved => (label.width_pt, ink_height),
            InlineText::Straight => {
                let half_width = label.width_pt / 2.0;
                if half_width >= inner {
                    return None;
                }
                let sagitta = outer - half_chord(outer, half_width);
                let height = ink_height + sagitta;
                let inner_edge = radius - height / 2.0;
                (2.0 * radius * half_width.atan2(inner_edge), height)
            }
        };

        let span = self.feature_span(index, radius);
        let extent = style.padded_extent(span, (span.left, span.right), width, height)?;
        let half_stroke = style.stroke_thickness_pt / 2.0;
        let covered = (
            (extent.0 - half_stroke) / scale + 1e-9,
            (extent.1 + half_stroke) / scale - 1e-9,
        );
        if self.rings.is_covered(index, covered) {
            return None;
        }

        let angle = self.angle((extent.0 + extent.1) / 2.0 / scale);
        let flipped = is_flipped(angle);
        // Ink is centered in the ring, which leaves the cap height off center.
        let cap_shift = (style.overshoot_above_pt - style.overshoot_below_pt) / 2.0;
        let ink_radius = radius - (height - ink_height) / 2.0;
        Some(PlacedInlineLabel {
            source_index: index,
            radius_pt: ink_radius + if flipped { cap_shift } else { -cap_shift },
            angle_rad: angle,
            flipped,
        })
    }

    /// Returns the features that stick out of the edge of the main rings.
    fn sectors(&self, frame: &Frame, side: Side) -> Vec<Sector> {
        let half_stroke = self.request.inline_label_style.stroke_thickness_pt / 2.0;
        (0..self.request.features.len())
            .filter_map(|index| {
                let (inner, outer) = self.ring_radii(frame.outer_radius, index);
                let (radius, sticks_out) = match side {
                    Side::Outside => {
                        let radius = outer + half_stroke;
                        (radius, radius > frame.outer_edge + EPSILON_PT)
                    }
                    Side::Inside => {
                        let radius = inner - half_stroke;
                        (radius, radius < frame.inner_edge - EPSILON_PT)
                    }
                };
                sticks_out.then(|| {
                    let (start, end) = self.feature_arc(&self.request.features[index]);
                    Sector {
                        start,
                        sweep: end - start,
                        radius,
                    }
                })
            })
            .collect()
    }

    /// Returns whether other features lie between a feature and one side of the
    /// rings, where its leader would pass. `radius` is that of the feature.
    fn is_leader_blocked(&self, index: usize, side: Side, radius: f64) -> bool {
        let request = self.request;
        let stroke = request.inline_label_style.stroke_thickness_pt;
        let clearance = stroke / 2.0 + request.label_line_distance_pt;
        let margin = clearance / self.arc_scale(radius);
        let middle = request.features[index].span().middle();
        let edge = match side {
            Side::Outside => StackEdge::First,
            Side::Inside => StackEdge::Last,
        };
        self.rings
            .is_blocked(index, (middle - margin, middle + margin), edge)
    }

    /// Returns the region for labels on one side of the rings.
    fn zone(&self, frame: &Frame, label_side: LabelSide, side: Side) -> Zone {
        let gap = self.request.label_track_gap_pt;
        let (edge_radius, obstacle) = match side {
            Side::Outside => (frame.outer_edge, None),
            Side::Inside => {
                let center = self
                    .request
                    .center_label
                    .map(|size| Rect::centered(size.width_pt, size.height_pt).inflate(gap, gap));
                (frame.inner_edge, center)
            }
        };
        let cost = match (label_side, side) {
            (LabelSide::Auto, Side::Inside) => INSIDE_COST,
            (LabelSide::Inside, Side::Outside) => WRONG_SIDE_COST,
            _ => 0.0,
        };
        Zone {
            side,
            cost,
            edge_radius,
            sectors: self.sectors(frame, side),
            label_gap: gap,
            obstacle,
            ticks: self.tick_areas(frame, side),
        }
    }

    /// Places labels off the rings.
    fn place_external(
        &self,
        frame: &Frame,
        zones: &[Zone],
        features: &[usize],
        effort: Effort,
    ) -> Vec<ExternalLabel> {
        let request = self.request;
        let specs: Vec<_> = features
            .iter()
            .filter_map(|&index| Some((index, request.features[index].label?)))
            .map(|(index, label)| {
                let (outer_anchor, inner_anchor) = self.anchors(frame, index);
                LabelSpec {
                    source_index: index,
                    angle: self.angle(request.features[index].span().middle()),
                    outer_anchor,
                    inner_anchor,
                    width: label.width_pt,
                    height: request.inline_label_style.ink_height(label.height_pt),
                }
            })
            .collect();
        let spacing = Spacing {
            horizontal: request.label_horizontal_gap_pt,
            vertical: request.label_vertical_gap_pt,
            line: request.label_line_distance_pt,
        };
        place_labels(&specs, zones, spacing, effort)
    }

    /// Returns the radii at which the leader of a feature starts outside and inside.
    fn anchors(&self, frame: &Frame, index: usize) -> (f64, f64) {
        let (inner, outer) = self.ring_radii(frame.outer_radius, index);
        let radius = (inner + outer) / 2.0;
        let span = self.feature_span(index, radius);
        let height = outer - inner;
        let distance = |side: Side| {
            // A leader that crosses other features touches its own one, so that it is
            // clear where it ends. Others stay out of the ring.
            if self.is_leader_blocked(index, side, radius) {
                -span.inset_at_middle(height)
            } else {
                span.clearance_at_middle(height, self.request.label_leader_offset_pt)
            }
        };
        (
            outer + distance(Side::Outside),
            inner - distance(Side::Inside),
        )
    }

    /// Returns the areas of the ticks and tick labels on one side of the rings.
    fn tick_areas(&self, frame: &Frame, side: Side) -> Vec<Rect> {
        let (Some(axis), Some(radii)) = (&self.request.axis, frame.axis) else {
            return Vec::new();
        };
        if axis.outside != (side == Side::Outside) {
            return Vec::new();
        }
        let Some(tick_set) = self.tick_set(axis, radii) else {
            return Vec::new();
        };
        let ticks = axis.tick_sets[tick_set].iter();
        ticks
            .flat_map(|tick| {
                let angle = self.tick_angle(tick);
                let line =
                    Rect::around(polar(radii.tick_start, angle), polar(radii.tick_end, angle));
                let label = polar(radii.label, angle);
                let mut areas =
                    RotatedBox::new(label, tick.width_pt, tick.height_pt, angle).cover();
                areas.push(line);
                areas
            })
            .collect()
    }

    /// Returns the densest tick selection that fits the axis.
    fn tick_set(&self, axis: &Axis, radii: AxisRadii) -> Option<usize> {
        let (_, height) = self.axis_tick_size?;
        self.choose_tick_set(axis, radii.label - height / 2.0)
    }

    /// Returns the angle of a tick, in the middle of its base.
    fn tick_angle(&self, tick: &Tick) -> f64 {
        self.angle(tick.position as f64 - 0.5)
    }

    /// Returns the parts of a leader that no tick label or other label covers,
    /// shifted by `origin` into page coordinates.
    fn visible_leader(
        &self,
        label: &ExternalLabel,
        labels: &[ExternalLabel],
        ticks: &[RotatedBox],
        origin: Point,
    ) -> Vec<Vec<Point>> {
        let line_margin = self.request.label_line_distance_pt;
        let shift = |(x, y): Point| (origin.0 + x, origin.1 + y);
        let mut paths: Vec<Vec<Point>> = Vec::new();
        for (from, to) in label.segments() {
            // Round and square caps would draw an empty segment as a dot.
            if distance(from, to) <= EPSILON_PT {
                continue;
            }
            let line = Line::segment(from, to);
            let mut blocked: Vec<(f64, f64)> = labels
                .iter()
                .filter(|other| other.source_index != label.source_index)
                // Leaders are only interrupted by labels they actually cross.
                .filter(|other| other.rect.clip(&line).is_some())
                .filter_map(|other| other.rect.inflate(line_margin, line_margin).clip(&line))
                .chain(ticks.iter().filter_map(|tick| tick.clip(from, to)))
                .collect();
            blocked.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));

            let shifted_from = shift(from);
            for (start, end) in visible_intervals(0.0, 1.0, blocked) {
                let end_point = shift(interpolate(from, to, end));
                match paths.last_mut() {
                    // Keep the elbow joined when both of its sides are visible.
                    Some(path) if start == 0.0 && path.last() == Some(&shifted_from) => {
                        path.push(end_point);
                    }
                    _ => paths.push(vec![shift(interpolate(from, to, start)), end_point]),
                }
            }
        }
        paths
    }

    fn finish(&self, plan: Plan) -> CircularResponse {
        let request = self.request;
        let frame = &plan.frame;
        let bounds = &plan.bounds;
        let content_width = bounds.right - bounds.left;
        let width = request.width_pt.unwrap_or(content_width);
        let center_x = (width - content_width) / 2.0 - bounds.left;
        let center_y = -bounds.top;

        let features = request
            .features
            .iter()
            .enumerate()
            .map(|(index, feature)| {
                let (inner, outer) = self.ring_radii(frame.outer_radius, index);
                let (start, end) = self.feature_arc(feature);
                PlacedFeature {
                    inner_radius_pt: inner,
                    outer_radius_pt: outer,
                    start_rad: start,
                    end_rad: end,
                    head_rad: (request.head_length_pt * 2.0 / (inner + outer)).min(end - start),
                }
            })
            .collect();

        let mut tick_boxes = Vec::new();
        let axis = request
            .axis
            .as_ref()
            .zip(frame.axis)
            .and_then(|(axis, radii)| {
                let tick_set = self.tick_set(axis, radii)?;
                let line_margin = request.label_line_distance_pt;
                let ticks = axis.tick_sets[tick_set]
                    .iter()
                    .map(|tick| {
                        let angle = self.tick_angle(tick);
                        tick_boxes.push(RotatedBox::new(
                            polar(radii.label, angle),
                            tick.width_pt + 2.0 * line_margin,
                            tick.height_pt + 2.0 * line_margin,
                            angle,
                        ));
                        PlacedTick {
                            angle_rad: angle,
                            flipped: is_flipped(angle),
                        }
                    })
                    .collect();
                Some(PlacedAxis {
                    tick_set,
                    tick_start_radius_pt: radii.tick_start,
                    tick_end_radius_pt: radii.tick_end,
                    label_radius_pt: radii.label,
                    ticks,
                })
            });

        let external_labels = plan
            .external
            .iter()
            .map(|label| PlacedExternalLabel {
                source_index: label.source_index,
                left_pt: center_x + label.rect.left,
                top_pt: center_y + label.rect.top + request.inline_label_style.overshoot_above_pt,
                leader_paths: self.visible_leader(
                    label,
                    &plan.external,
                    &tick_boxes,
                    (center_x, center_y),
                ),
            })
            .collect();

        CircularResponse {
            width_pt: width,
            height_pt: bounds.bottom - bounds.top,
            center_x_pt: center_x,
            center_y_pt: center_y,
            backbone_radius_pt: frame.backbone_radius,
            features,
            inline_labels: plan.inline,
            external_labels,
            axis,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::feature::Strand;
    use crate::geometry::segments_cross;
    use crate::testing::Lcg;
    use crate::tracks::TrackLayout;
    use std::f64::consts::PI;

    const WIDTH_PT: f64 = 450.0;
    const FORWARD: Option<Strand> = Some(Strand::Forward);
    const REVERSE: Option<Strand> = Some(Strand::Reverse);

    fn feature(start: u64, end: u64, strand: Option<Strand>, label_width: f64) -> Feature {
        Feature {
            start,
            end,
            strand,
            label: Some(FeatureLabel {
                width_pt: label_width,
                height_pt: 6.0,
                inline: None,
            }),
        }
    }

    fn request(features: Vec<Feature>) -> CircularRequest {
        CircularRequest {
            width_pt: Some(WIDTH_PT),
            length: 10_000,
            rotation_rad: 0.0,
            tracks: TrackOptions {
                layout: TrackLayout::Middle,
                resolve_overlaps: true,
                max_overlap: 0.125,
                gap_pt: 4.0,
            },
            backbone_thickness_pt: 0.75,
            head_length_pt: 4.0,
            inline_label_style: InlineLabelStyle {
                feature_height_pt: 12.0,
                stroke_thickness_pt: 0.75,
                overshoot_above_pt: 0.5,
                overshoot_below_pt: 1.5,
                x_padding_pt: 2.0,
                y_padding_pt: 0.75,
            },
            label_side: LabelSide::Outside,
            label_track_gap_pt: 4.5,
            label_leader_offset_pt: 0.0,
            label_horizontal_gap_pt: 2.0,
            label_vertical_gap_pt: 2.0,
            label_line_distance_pt: 1.5,
            features,
            axis: None,
            center_label: None,
        }
    }

    fn random_request(random: &mut Lcg, count: u64) -> CircularRequest {
        let features = (0..count)
            .map(|_| {
                let start = 1 + random.below(10_000);
                let end = start + 20 + random.below(600);
                let strand = [FORWARD, REVERSE, None][random.below(3) as usize];
                feature(start, end, strand, 10.0 + random.below(50) as f64)
            })
            .collect();
        CircularRequest {
            rotation_rad: random.below(628) as f64 / 100.0,
            ..request(features)
        }
    }

    fn fitted(request: &CircularRequest) -> Plan {
        Layout::new(request).fit().unwrap()
    }

    fn external(plan: &Plan, source_index: usize) -> &ExternalLabel {
        plan.external
            .iter()
            .find(|label| label.source_index == source_index)
            .expect("label should be external")
    }

    fn assert_labels_are_apart(plan: &Plan) {
        for (index, label) in plan.external.iter().enumerate() {
            for other in &plan.external[index + 1..] {
                assert!(
                    !label.rect.inflate(-1e-6, -1e-6).intersects(&other.rect),
                    "{label:?} overlaps {other:?}"
                );
            }
        }
    }

    #[test]
    fn outside_labels_never_collide() {
        let mut random = Lcg(7);
        for trial in 0..60 {
            let request = random_request(&mut random, 1 + trial);
            let plan = fitted(&request);
            assert_eq!(plan.external.len(), request.features.len());
            assert_labels_are_apart(&plan);
            assert!(plan.bounds.right - plan.bounds.left <= WIDTH_PT + 1e-5);

            let leaders: Vec<_> = plan
                .external
                .iter()
                .map(ExternalLabel::bent_segment)
                .collect();
            let crossings = leaders
                .iter()
                .enumerate()
                .flat_map(|(index, &a)| leaders[index + 1..].iter().map(move |&b| (a, b)))
                .filter(|&(a, b)| segments_cross(a, b))
                .count();
            // Leaders may only cross on maps that are too crowded to avoid it.
            assert!(
                crossings == 0 || (trial > 30 && crossings <= 3),
                "trial {trial}: {crossings}"
            );
        }
    }

    /// Checks that labels and the bent parts of leaders touch no feature.
    fn assert_features_are_clear(request: &CircularRequest, plan: &Plan) {
        let layout = Layout::new(request);
        let covers = |index: usize, (x, y): Point| {
            let (inner, outer) = layout.ring_radii(plan.frame.outer_radius, index);
            let (start, end) = layout.feature_arc(&request.features[index]);
            let sweep = end - start;
            let radius = x.hypot(y);
            let offset = (x.atan2(-y) - start).rem_euclid(TAU);
            radius > inner + 1e-6 && radius < outer - 1e-6 && offset < sweep
        };
        let along = |from: Point, to: Point| {
            (0..=20).map(move |step| interpolate(from, to, f64::from(step) / 20.0))
        };
        for label in &plan.external {
            let Rect {
                left,
                top,
                right,
                bottom,
            } = label.rect;
            let points = along((left, top), (right, top))
                .chain(along((left, bottom), (right, bottom)))
                .chain(along(label.leader[1], label.leader[2]));
            for point in points {
                let covered = (0..request.features.len()).find(|&index| covers(index, point));
                assert_eq!(covered, None, "{label:?}");
            }
        }
    }

    #[test]
    fn labels_and_leaders_stay_off_features() {
        let mut random = Lcg(42);
        for trial in 0..60 {
            let mut request = random_request(&mut random, 1 + trial);
            if trial % 2 == 0 {
                request.tracks.layout = TrackLayout::SeparateStrands;
            }
            if trial % 3 == 0 {
                request.label_side = LabelSide::Auto;
            }
            let plan = fitted(&request);
            assert_features_are_clear(&request, &plan);
            for label in &plan.external {
                let [_, (bend, end)] = label.segments();
                let leader = Line::segment(bend, end);
                assert!(label.rect.clip(&leader).is_none(), "trial {trial}");
            }
        }
    }

    #[test]
    fn moved_features_do_not_push_other_labels_out() {
        let features = |moved_end: u64| {
            vec![
                feature(1, 2_000, FORWARD, 20.0),
                feature(500, moved_end, FORWARD, 20.0),
                feature(4_000, 6_000, FORWARD, 20.0),
            ]
        };
        let gap = |features: Vec<Feature>| {
            let request = request(features);
            let layout = Layout::new(&request);
            let plan = layout.fit().unwrap();
            let (x, y) = external(&plan, 2).leader[2];
            x.hypot(y) - layout.ring_radii(plan.frame.outer_radius, 2).1
        };
        // The second feature shares the ring of the first one only if it is short.
        let mut alone = features(700);
        alone.remove(1);
        alone.insert(1, feature(2_100, 2_300, FORWARD, 20.0));
        assert!((gap(features(700)) - gap(alone)).abs() < 0.5);
    }

    #[test]
    fn wide_inside_labels_never_collide() {
        let mut random = Lcg(77);
        for trial in 0..60 {
            let mut request = random_request(&mut random, 1 + trial % 40);
            request.label_side = LabelSide::Inside;
            for feature in &mut request.features {
                feature.label.as_mut().unwrap().width_pt += 40.0;
            }
            // Labels may not fit on the most crowded maps.
            if let Ok(plan) = Layout::new(&request).fit() {
                assert_labels_are_apart(&plan);
            }
        }
    }

    #[test]
    fn inside_labels_stay_within_the_rings_and_clear_the_center() {
        let mut random = Lcg(99);
        for trial in 0..40 {
            let mut request = random_request(&mut random, 1 + trial);
            request.label_side = LabelSide::Inside;
            request.center_label = Some(LabelSize {
                width_pt: 80.0,
                height_pt: 30.0,
            });
            let plan = fitted(&request);
            assert_eq!(plan.external.len(), request.features.len());
            assert_labels_are_apart(&plan);
            assert_features_are_clear(&request, &plan);

            let center = Rect::centered(80.0, 30.0);
            for label in &plan.external {
                let rect = label.rect;
                assert!(!rect.intersects(&center));
                assert!(
                    label
                        .segments()
                        .iter()
                        .all(|&(from, to)| rect.clip(&Line::segment(from, to)).is_none())
                );
                assert!(
                    rect.max_radius() <= plan.frame.inner_edge
                        || rect.min_radius() >= plan.frame.outer_edge - 1e-6
                );
            }
        }
    }

    #[test]
    fn inside_label_search_ends_when_moving_inward_drops_a_feature() {
        let mut request = request(vec![
            feature(5_201, 5_900, REVERSE, 88.0),
            feature(6_501, 7_000, REVERSE, 84.0),
            feature(5_601, 6_000, REVERSE, 12.0),
            feature(5_801, 6_100, FORWARD, 28.0),
            feature(7_301, 7_700, FORWARD, 36.0),
        ]);
        request.width_pt = Some(400.0);
        request.head_length_pt = 4.2;
        request.inline_label_style.overshoot_above_pt = 0.37;
        request.inline_label_style.overshoot_below_pt = 2.19;
        request.label_side = LabelSide::Inside;
        request.label_track_gap_pt = 9.0;
        request.label_leader_offset_pt = 3.5;
        request.label_horizontal_gap_pt = 3.0;
        request.label_vertical_gap_pt = 3.0;
        request.label_line_distance_pt = 0.75;
        let response = compute_layout(&request).unwrap();
        assert_eq!(response.external_labels.len(), 5);
    }

    #[test]
    fn leaders_leave_a_gap_unless_they_cross_other_features() {
        // The second feature moves outward and covers the middle of the first.
        let mut request = request(vec![
            feature(1_000, 3_000, FORWARD, 30.0),
            feature(1_800, 2_200, FORWARD, 30.0),
        ]);
        request.label_leader_offset_pt = 4.5;
        request.label_track_gap_pt = 12.0;
        let layout = Layout::new(&request);
        let plan = layout.fit().unwrap();
        let gap = |index: usize| {
            let (x, y) = external(&plan, index).leader[0];
            x.hypot(y) - layout.ring_radii(plan.frame.outer_radius, index).1
        };
        assert!(gap(0).abs() < 1e-9);
        assert!((gap(1) - 4.5).abs() < 1e-9);
        for label in &plan.external {
            // The leader never turns back toward the rings.
            let [start, bend, end] = label.leader.map(|(x, y)| x.hypot(y));
            assert!(start <= bend + 1e-9 && bend <= end + 1e-9);
        }
    }

    #[test]
    fn leaders_never_start_beyond_their_labels() {
        for side in [LabelSide::Outside, LabelSide::Inside] {
            let mut request = request(vec![
                feature(500, 1_000, FORWARD, 30.0),
                feature(3_000, 4_000, FORWARD, 30.0),
            ]);
            request.label_side = side;
            for offset in [25.0, 400.0] {
                request.label_leader_offset_pt = offset;
                let plan = fitted(&request);
                for label in &plan.external {
                    let [start, _, end] = label.leader;
                    assert!(distance(start, end) < 1e-6, "{side:?} {offset}: {label:?}");
                }
            }
        }
    }

    #[test]
    fn leader_paths_have_no_empty_segments() {
        let paths = |track_gap: f64| {
            let mut request = request(vec![feature(1_000, 3_000, FORWARD, 30.0)]);
            request.label_leader_offset_pt = 3.5;
            request.label_track_gap_pt = track_gap;
            let mut response = compute_layout(&request).unwrap();
            response.external_labels.remove(0).leader_paths
        };
        // Without a gap, the label leaves no room for a leader.
        assert!(paths(0.0).is_empty());
        let paths = paths(12.0);
        assert_eq!(paths.len(), 1);
        assert_eq!(paths[0].len(), 2);
    }

    #[test]
    fn leaders_follow_the_outline_of_short_arrows() {
        // At this width, the arrowhead takes up the whole feature.
        let mut request = request(vec![feature(1_000, 1_010, FORWARD, 30.0)]);
        request.label_track_gap_pt = 12.0;
        let distance_to_corner = |offset: f64| {
            let mut request = request.clone();
            request.label_leader_offset_pt = offset;
            let layout = Layout::new(&request);
            let plan = layout.fit().unwrap();
            let (x, y) = plan.external[0].leader[0];
            let (inner, outer) = layout.ring_radii(plan.frame.outer_radius, 0);
            let span = layout.feature_span(0, (inner + outer) / 2.0);
            (x.hypot(y) - outer).hypot((span.right - span.left) / 2.0)
        };
        // The nearest part of the outline is the back corner.
        for offset in [1.0, 4.5] {
            assert!((distance_to_corner(offset) - offset).abs() < 1e-9);
        }
    }

    #[test]
    fn arc_bounds_reach_the_quarters_they_cross() {
        let bounds = arc_bounds(10.0, -0.5, 1.0);
        assert!((bounds.top + 10.0).abs() < 1e-9);
        assert!((bounds.right - 10.0 * 0.5_f64.sin()).abs() < 1e-9);
        let bounds = arc_bounds(10.0, 6.0, TAU);
        assert!((bounds.left + 10.0).abs() < 1e-9 && (bounds.bottom - 10.0).abs() < 1e-9);
    }

    fn count_inside(plan: &Plan) -> usize {
        let is_inside = |label: &&ExternalLabel| label.rect.max_radius() < plan.frame.inner_extent;
        plan.external.iter().filter(is_inside).count()
    }

    #[test]
    fn automatic_side_puts_labels_inside_only_where_they_are_crowded() {
        let mut request = request(vec![
            feature(2_400, 2_600, FORWARD, 30.0),
            feature(7_400, 7_600, REVERSE, 30.0),
        ]);
        request.label_side = LabelSide::Auto;
        assert_eq!(count_inside(&fitted(&request)), 0);

        request.features = (0..12)
            .map(|step| feature(1_000 + 40 * step, 1_030 + 40 * step, FORWARD, 30.0))
            .collect();
        let plan = fitted(&request);
        let inside = count_inside(&plan);
        assert!((1..12).contains(&inside), "{inside} labels are inside");
        assert_labels_are_apart(&plan);
        assert_features_are_clear(&request, &plan);
    }

    #[test]
    fn automatic_side_uses_the_inside_to_fit_the_width() {
        // Long labels at the sides of the map leave no room for the rings.
        let mut request = request(vec![
            feature(2_400, 2_600, FORWARD, 140.0),
            feature(7_400, 7_600, FORWARD, 140.0),
        ]);
        request.width_pt = Some(310.0);
        assert!(Layout::new(&request).fit().is_err());
        request.label_side = LabelSide::Auto;
        assert!(count_inside(&fitted(&request)) > 0);
    }

    #[test]
    fn labels_use_the_room_between_ticks_on_both_sides() {
        for is_outside in [true, false] {
            let mut request = request(vec![feature(2_400, 2_600, FORWARD, 30.0)]);
            request.label_side = if is_outside {
                LabelSide::Outside
            } else {
                LabelSide::Inside
            };
            let tick = |position| Tick {
                position,
                width_pt: 20.0,
                height_pt: 6.0,
            };
            request.axis = Some(Axis {
                outside: is_outside,
                track_gap_pt: 4.0,
                tick_height_pt: 4.0,
                label_gap_pt: 2.0,
                tick_sets: vec![vec![tick(5_000), tick(10_000)]],
            });
            let leader_length = |request: &CircularRequest| {
                let plan = fitted(request);
                let [start, _, end] = external(&plan, 0).leader;
                distance(start, end)
            };
            let length = leader_length(&request);
            request.axis = None;
            assert!((length - leader_length(&request)).abs() < 0.5, "{length}");
        }
    }

    #[test]
    fn labels_draw_inside_features_that_can_hold_them() {
        let mut features = vec![
            feature(1, 3_400, FORWARD, 40.0),
            feature(3_500, 3_520, FORWARD, 40.0),
            feature(9_000, 11_000, None, 40.0),
        ];
        for feature in &mut features {
            feature.label.as_mut().unwrap().inline = Some(InlineText::Curved);
        }
        let mut request = request(features);
        request.tracks.resolve_overlaps = false;
        let plan = fitted(&request);
        // The second feature is too short. The first covers the middle of the
        // last one, which crosses the origin.
        let inline: Vec<_> = plan.inline.iter().map(|label| label.source_index).collect();
        assert_eq!(inline, [0]);
        assert_eq!(plan.external.len(), 2);
    }

    #[test]
    fn straight_labels_need_more_room_than_curved_ones() {
        let fits = |text: InlineText, width: f64| {
            let mut request = request(vec![feature(1, 5_000, None, width)]);
            request.features[0].label.as_mut().unwrap().inline = Some(text);
            !fitted(&request).inline.is_empty()
        };
        assert!(fits(InlineText::Curved, 200.0));
        assert!(fits(InlineText::Straight, 40.0));
        assert!(!fits(InlineText::Straight, 200.0));
    }

    #[test]
    fn flips_text_on_the_lower_half_after_rotation() {
        assert!(!is_flipped(0.0));
        assert!(!is_flipped(FRAC_PI_2));
        assert!(is_flipped(PI));
        assert!(is_flipped(-PI));
        assert!(!is_flipped(TAU + 0.1));
    }

    #[test]
    fn tick_labels_are_thinned_until_they_fit() {
        let ticks = |step: u64| {
            (1..=10_000 / step)
                .map(|index| Tick {
                    position: index * step,
                    width_pt: 30.0,
                    height_pt: 6.0,
                })
                .collect::<Vec<_>>()
        };
        let mut request = request(vec![feature(1, 500, FORWARD, 20.0)]);
        request.axis = Some(Axis {
            outside: false,
            track_gap_pt: 3.0,
            tick_height_pt: 3.0,
            label_gap_pt: 2.0,
            tick_sets: vec![ticks(100), ticks(500), ticks(5_000)],
        });
        let response = compute_layout(&request).unwrap();
        assert_eq!(response.axis.unwrap().ticks.len(), 20);

        request.width_pt = Some(160.0);
        let response = compute_layout(&request).unwrap();
        assert_eq!(response.axis.unwrap().ticks.len(), 2);
    }

    #[test]
    fn separate_strands_keep_the_backbone_between_them() {
        let mut request = request(vec![
            feature(1, 500, FORWARD, 20.0),
            feature(1, 500, REVERSE, 20.0),
        ]);
        request.tracks.layout = TrackLayout::SeparateStrands;
        let response = compute_layout(&request).unwrap();
        let [forward, reverse] = &response.features[..] else {
            panic!("expected two features");
        };
        assert!(forward.inner_radius_pt > response.backbone_radius_pt);
        assert!(reverse.outer_radius_pt < response.backbone_radius_pt);
    }

    #[test]
    fn reports_widths_that_cannot_hold_the_map() {
        let mut request = request(vec![feature(1, 500, FORWARD, 20.0)]);
        request.width_pt = Some(20.0);
        assert!(compute_layout(&request).unwrap_err().contains("rings"));

        request.width_pt = Some(100.0);
        request.features[0].label.as_mut().unwrap().width_pt = 300.0;
        assert!(compute_layout(&request).unwrap_err().contains("labels"));
    }

    #[test]
    fn unbounded_width_uses_a_default_radius() {
        let mut request = request(vec![feature(1, 500, FORWARD, 20.0)]);
        request.width_pt = None;
        let response = compute_layout(&request).unwrap();
        assert!((response.features[0].outer_radius_pt - UNBOUNDED_RADIUS_PT).abs() < 1e-9);
    }

    #[test]
    fn rejects_features_that_do_not_fit_the_molecule() {
        for (start, end) in [(0, 10), (10_001, 10_002), (500, 499), (5, 10_005)] {
            let request = request(vec![feature(start, end, None, 20.0)]);
            assert!(compute_layout(&request).is_err());
        }
    }
}

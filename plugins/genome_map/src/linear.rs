//! Linear genome map layout: tracks, inline labels, and external labels above
//! and below the tracks.
//!
//! Lengths are in points from the top-left corner of the map.

use crate::feature::{Feature, FeatureLabel, validate_features};
use crate::inline::{FeatureSpan, InlineLabelStyle};
use crate::linear_labels::{self, LayoutRequest, LayoutResponse, MeasuredLabel};
use crate::tracks::{StackEdge, TrackOptions, TrackStack};
use serde::{Deserialize, Serialize};

/// Request from Typst for a complete linear layout.
#[derive(Debug, Clone, Deserialize)]
pub(crate) struct LinearRequest {
    width_pt: f64,
    /// First and last positions of the region, 1-based and inclusive.
    region_start: u64,
    region_end: u64,
    tracks: TrackOptions,
    head_length_pt: f64,
    inline_label_style: InlineLabelStyle,
    /// Height of a level of external labels.
    label_height_pt: f64,
    label_track_gap_pt: f64,
    label_leader_offset_pt: f64,
    label_horizontal_gap_pt: f64,
    label_vertical_gap_pt: f64,
    label_line_distance_pt: f64,
    features: Vec<Feature>,
}

/// Resolved layout returned to Typst.
#[derive(Debug, Clone, Serialize)]
pub(crate) struct LinearResponse {
    height_pt: f64,
    backbone_y_pt: f64,
    features: Vec<PlacedFeature>,
    inline_labels: Vec<PlacedInlineLabel>,
    external_labels: Vec<PlacedExternalLabel>,
}

#[derive(Debug, Clone, Copy, Serialize)]
struct PlacedFeature {
    left_pt: f64,
    top_pt: f64,
    width_pt: f64,
    head_pt: f64,
}

/// Label drawn inside its feature. `top_pt` is the top of the cap height.
#[derive(Debug, Clone, Serialize)]
struct PlacedInlineLabel {
    source_index: usize,
    left_pt: f64,
    top_pt: f64,
}

/// Label drawn off the tracks. The line spans its feature, on the side of the
/// label that faces the tracks.
#[derive(Debug, Clone, Serialize)]
struct PlacedExternalLabel {
    source_index: usize,
    left_pt: f64,
    top_pt: f64,
    line_left_pt: f64,
    line_y_pt: f64,
    line_width_pt: f64,
    leader_x_pt: f64,
    /// Top and length of the visible parts of the leader.
    leader_segments: Vec<(f64, f64)>,
}

/// Request with the tracks and the horizontal geometry resolved.
struct Layout<'a> {
    request: &'a LinearRequest,
    stack: TrackStack,
    /// Width of one position.
    scale: f64,
    /// Start and end of the main tracks within the stack. Features moved by
    /// overlaps can lie on additional tracks before and after them.
    main_range: (f64, f64),
    /// Features on the additional tracks.
    moved: Vec<usize>,
}

pub(crate) fn compute_layout(request: &LinearRequest) -> Result<LinearResponse, String> {
    let layout = Layout::new(request)?;
    Ok(layout.resolve())
}

impl<'a> Layout<'a> {
    fn new(request: &'a LinearRequest) -> Result<Self, String> {
        if request.region_start == 0 || request.region_end < request.region_start {
            return Err("region must span at least 1 position".to_string());
        }
        // Tracks are assigned as if the features were on a circular molecule that
        // ends with the last one, so none crosses the origin.
        let ends = request.features.iter().map(|feature| feature.end);
        let length = ends.max().unwrap_or(1);
        validate_features(&request.features, length)?;

        let stack = TrackStack::new(
            &request.features,
            length,
            request.tracks,
            request.inline_label_style.feature_height_pt,
        );
        let main_range = stack.main_range();
        let moved = (0..request.features.len())
            .filter(|&index| {
                let offset = stack.feature_offset(index);
                offset < main_range.0 || offset >= main_range.1
            })
            .collect();
        let positions = request.region_end - request.region_start + 1;
        Ok(Self {
            request,
            scale: request.width_pt / positions as f64,
            main_range,
            moved,
            stack,
        })
    }

    fn resolve(&self) -> LinearResponse {
        let request = self.request;
        let mut features: Vec<_> = request
            .features
            .iter()
            .map(|feature| self.place_feature(feature))
            .collect();

        let mut inline_labels = Vec::new();
        let mut above = Vec::new();
        let mut below = Vec::new();
        for (index, feature) in request.features.iter().enumerate() {
            let Some(label) = feature.label else {
                continue;
            };
            let placed = &features[index];
            if let Some(position) = self.place_inline(index, placed, label) {
                inline_labels.push(position);
                continue;
            }
            let (edge, measured) = self.measure_external(index, placed, label);
            match edge {
                StackEdge::First => above.push((index, measured)),
                StackEdge::Last => below.push((index, measured)),
            }
        }

        // Label boxes start at the cap height. Ascenders extend above it, toward
        // the line of labels below the tracks.
        let ascender = request.inline_label_style.overshoot_above_pt;
        let above = LabelBlock::new(request, above, 0.0);
        let below = LabelBlock::new(request, below, ascender);
        // Labels start next to the main tracks, so they share the space above and
        // below them with the additional tracks.
        let (main_start, main_end) = self.main_range;
        let tracks_top = above.depth.max(main_start) - main_start;
        let height = tracks_top + main_end + below.depth.max(self.stack.height() - main_end);
        for (index, feature) in features.iter_mut().enumerate() {
            feature.top_pt = tracks_top + self.stack.feature_offset(index);
        }
        for label in &mut inline_labels {
            label.top_pt += features[label.source_index].top_pt;
        }
        // Labels below the tracks are laid out as if they were above them, and
        // mirrored here.
        let above_top = tracks_top + main_start - above.depth;
        let below_bottom = tracks_top + main_end + below.depth;
        let mut external_labels = above.place(&features, |y, _| above_top + y);
        external_labels.extend(below.place(&features, |y, length| below_bottom - y - length));

        LinearResponse {
            height_pt: height,
            backbone_y_pt: tracks_top + self.stack.backbone_offset(),
            features,
            inline_labels,
            external_labels,
        }
    }

    /// Resolves the horizontal geometry of a feature.
    fn place_feature(&self, feature: &Feature) -> PlacedFeature {
        let position = feature.start as f64 - self.request.region_start as f64;
        let width = feature.span().len() as f64 * self.scale;
        PlacedFeature {
            left_pt: position * self.scale,
            top_pt: 0.0,
            width_pt: width,
            head_pt: width.min(self.request.head_length_pt),
        }
    }

    fn feature_span(&self, index: usize, placed: &PlacedFeature) -> FeatureSpan {
        FeatureSpan {
            left: placed.left_pt,
            right: placed.left_pt + placed.width_pt,
            head: placed.head_pt,
            strand: self.request.features[index].strand,
        }
    }

    /// Converts a horizontal interval to zero-based genomic coordinates.
    fn genomic_interval(&self, left: f64, right: f64) -> (f64, f64) {
        let origin = (self.request.region_start - 1) as f64;
        (origin + left / self.scale, origin + right / self.scale)
    }

    /// Places a label inside its feature, with the top relative to the feature.
    /// Returns `None` if it does not fit or if another feature would touch it.
    fn place_inline(
        &self,
        index: usize,
        placed: &PlacedFeature,
        label: FeatureLabel,
    ) -> Option<PlacedInlineLabel> {
        label.inline?;
        let style = &self.request.inline_label_style;
        let span = self.feature_span(index, placed);
        let visible = (span.left.max(0.0), span.right.min(self.request.width_pt));
        let ink_height = style.ink_height(label.height_pt);
        let (left, right) = style.padded_extent(span, visible, label.width_pt, ink_height)?;

        let half_stroke = style.stroke_thickness_pt / 2.0;
        let covered = self.genomic_interval(left - half_stroke, right + half_stroke);
        (!self.stack.is_covered(index, covered)).then(|| PlacedInlineLabel {
            source_index: index,
            left_pt: left + style.x_padding_pt,
            top_pt: (style.feature_height_pt - ink_height) / 2.0 + style.overshoot_above_pt,
        })
    }

    /// Chooses the side of an external label and resolves its horizontal geometry.
    ///
    /// Labels go above the tracks, and below them for features on the reverse
    /// side. They switch sides when other features are in the way of the leader
    /// on one side only.
    fn measure_external(
        &self,
        index: usize,
        placed: &PlacedFeature,
        label: FeatureLabel,
    ) -> (StackEdge, MeasuredLabel) {
        let request = self.request;
        let style = &request.inline_label_style;
        let center = placed.left_pt + placed.width_pt / 2.0;
        let clearance = style.stroke_thickness_pt / 2.0 + request.label_line_distance_pt;
        let leader = self.genomic_interval(center - clearance, center + clearance);
        let is_blocked = |edge| self.stack.is_blocked(index, leader, edge);

        let (preferred, other) = if self.stack.is_on_reverse_side(index) {
            (StackEdge::Last, StackEdge::First)
        } else {
            (StackEdge::First, StackEdge::Last)
        };
        let is_preferred_blocked = is_blocked(preferred);
        let crosses_features = is_preferred_blocked && is_blocked(other);
        let edge = if is_preferred_blocked && !crosses_features {
            other
        } else {
            preferred
        };

        let offset = self.stack.feature_offset(index);
        let depth = match edge {
            StackEdge::First => offset - self.main_range.0,
            StackEdge::Last => self.main_range.1 - offset - style.feature_height_pt,
        };
        // A leader that crosses other features touches its own one, so that it is
        // clear where it ends.
        let leader_offset = if crosses_features {
            let span = self.feature_span(index, placed);
            -span.inset_at_middle(style.feature_height_pt)
        } else {
            request.label_leader_offset_pt
        };

        let width = label.width_pt;
        let left = (center - width / 2.0)
            .min(request.width_pt - width)
            .max(0.0);
        let right = left + width;
        let (line_left, line_width) = feature_line(placed);
        let extent = (left.min(line_left), right.max(line_left + line_width));
        let measured = MeasuredLabel {
            left_pt: left,
            right_pt: right,
            dodge_left_pt: extent.0,
            dodge_right_pt: extent.1,
            gene_center_pt: center,
            leader_depth_pt: depth - leader_offset,
            base_height_pt: self.rise_of_features(extent, edge),
        };
        (edge, measured)
    }

    /// Returns how far features on additional tracks rise from the main tracks
    /// toward one side, within a horizontal extent.
    fn rise_of_features(&self, (left, right): (f64, f64), edge: StackEdge) -> f64 {
        let style = &self.request.inline_label_style;
        let margin = style.stroke_thickness_pt / 2.0 + self.request.label_line_distance_pt;
        let extent = self.genomic_interval(left - margin, right + margin);
        self.moved
            .iter()
            .filter(|&&index| {
                let span = self.request.features[index].span();
                (span.start as f64) < extent.1 && span.end as f64 > extent.0
            })
            .map(|&index| {
                let offset = self.stack.feature_offset(index);
                match edge {
                    StackEdge::First => self.main_range.0 - offset,
                    StackEdge::Last => offset + style.feature_height_pt - self.main_range.1,
                }
            })
            .fold(0.0, f64::max)
    }
}

/// Returns the left edge and width of the line that joins a label to a feature.
fn feature_line(placed: &PlacedFeature) -> (f64, f64) {
    let width = (placed.width_pt - 1.0).max(1.0);
    (placed.left_pt + placed.width_pt / 2.0 - width / 2.0, width)
}

/// External labels on one side of the tracks.
struct LabelBlock {
    source_indices: Vec<usize>,
    labels: Vec<MeasuredLabel>,
    layout: LayoutResponse,
    /// Height of a label, including the room above its cap height.
    label_height: f64,
    /// Room above the cap height of each label.
    headroom: f64,
    /// Distance from the far edge of the block to the tracks.
    depth: f64,
}

impl LabelBlock {
    fn new(request: &LinearRequest, labels: Vec<(usize, MeasuredLabel)>, headroom: f64) -> Self {
        let (source_indices, labels) = labels.into_iter().unzip();
        let block = LayoutRequest {
            label_height_pt: request.label_height_pt + headroom,
            label_horizontal_gap_pt: request.label_horizontal_gap_pt,
            label_vertical_gap_pt: request.label_vertical_gap_pt,
            label_line_distance_pt: request.label_line_distance_pt,
            label_track_gap_pt: request.label_track_gap_pt,
            labels,
        };
        let layout = linear_labels::compute_layout(&block);
        let depth = if layout.labels.is_empty() {
            0.0
        } else {
            layout.level_block_height_pt + request.label_track_gap_pt
        };
        Self {
            source_indices,
            labels: block.labels,
            layout,
            label_height: block.label_height_pt,
            headroom,
            depth,
        }
    }

    /// Converts the block to page coordinates. `to_page` takes the top and height
    /// of an element within the block and returns its top on the page.
    fn place(
        &self,
        features: &[PlacedFeature],
        to_page: impl Fn(f64, f64) -> f64,
    ) -> Vec<PlacedExternalLabel> {
        self.layout
            .labels
            .iter()
            .map(|positioned| {
                let source_index = self.source_indices[positioned.source_index];
                let label = &self.labels[positioned.source_index];
                let (line_left, line_width) = feature_line(&features[source_index]);
                PlacedExternalLabel {
                    source_index,
                    left_pt: label.left_pt,
                    top_pt: to_page(positioned.top_pt, self.label_height) + self.headroom,
                    line_left_pt: line_left,
                    line_y_pt: to_page(positioned.underline_y_pt, 0.0),
                    line_width_pt: line_width,
                    leader_x_pt: label.gene_center_pt,
                    leader_segments: positioned
                        .leader_segments
                        .iter()
                        .map(|&(top, length)| (to_page(top, length), length))
                        .collect(),
                }
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::feature::InlineText;
    use crate::testing::Lcg;
    use crate::tracks::TrackLayout;

    const FORWARD: Option<i8> = Some(1);
    const REVERSE: Option<i8> = Some(-1);

    fn feature(start: u64, end: u64, strand: Option<i8>, label_width: f64) -> Feature {
        Feature {
            start,
            end,
            strand,
            label: Some(FeatureLabel {
                width_pt: label_width,
                height_pt: 6.0,
                inline: Some(InlineText::Straight),
            }),
        }
    }

    fn request(features: Vec<Feature>) -> LinearRequest {
        LinearRequest {
            width_pt: 500.0,
            region_start: 1,
            region_end: 1000,
            tracks: TrackOptions {
                layout: TrackLayout::Middle,
                resolve_overlaps: true,
                max_overlap: 0.125,
                gap_pt: 4.0,
            },
            head_length_pt: 4.0,
            inline_label_style: InlineLabelStyle {
                feature_height_pt: 12.0,
                stroke_thickness_pt: 1.0,
                overshoot_above_pt: 0.5,
                overshoot_below_pt: 1.5,
                x_padding_pt: 2.0,
                y_padding_pt: 0.75,
            },
            label_height_pt: 8.0,
            label_track_gap_pt: 4.5,
            label_leader_offset_pt: 4.5,
            label_horizontal_gap_pt: 0.8,
            label_vertical_gap_pt: 8.0,
            label_line_distance_pt: 0.7,
            features,
        }
    }

    fn external(response: &LinearResponse, source_index: usize) -> &PlacedExternalLabel {
        response
            .external_labels
            .iter()
            .find(|label| label.source_index == source_index)
            .expect("label should be external")
    }

    #[test]
    fn single_track_keeps_labels_above() {
        let features = vec![
            feature(1, 40, FORWARD, 60.0),
            feature(500, 540, REVERSE, 60.0),
        ];
        let response = compute_layout(&request(features)).unwrap();
        assert_eq!(response.height_pt, 24.5);
        assert_eq!(response.backbone_y_pt, 18.5);
        for (index, placed) in response.features.iter().enumerate() {
            assert_eq!(placed.top_pt, 12.5);
            assert_eq!(external(&response, index).top_pt, 0.0);
        }
    }

    #[test]
    fn labels_move_to_the_side_that_is_not_blocked() {
        // The second feature moves up and covers the center of the first one.
        let features = vec![
            feature(100, 200, REVERSE, 200.0),
            feature(120, 180, FORWARD, 200.0),
        ];
        let response = compute_layout(&request(features)).unwrap();
        let [first, second] = response.features[..] else {
            panic!("expected two features");
        };
        assert!(second.top_pt < first.top_pt);
        assert!(external(&response, 1).top_pt < second.top_pt);
        assert!(external(&response, 0).top_pt > first.top_pt + 12.0);
    }

    #[test]
    fn blocked_leaders_cross_features_and_touch_their_own() {
        let features = vec![
            feature(100, 200, FORWARD, 200.0),
            feature(120, 180, FORWARD, 200.0),
            feature(120, 181, REVERSE, 200.0),
        ];
        let response = compute_layout(&request(features)).unwrap();
        let (top, length) = external(&response, 0).leader_segments[0];
        assert!((top + length - response.features[0].top_pt).abs() < 1e-9);
    }

    #[test]
    fn labels_below_mirror_labels_above() {
        let layout = |strand, ascender| {
            let mut request = request(vec![
                feature(100, 140, strand, 60.0),
                feature(150, 190, strand, 60.0),
            ]);
            request.tracks.layout = TrackLayout::SeparateStrands;
            request.inline_label_style.overshoot_above_pt = ascender;
            compute_layout(&request).unwrap()
        };
        let (above, below) = (layout(FORWARD, 0.0), layout(REVERSE, 0.0));
        assert_eq!(above.height_pt, below.height_pt);
        for index in 0..2 {
            let (a, b) = (external(&above, index), external(&below, index));
            assert!((a.top_pt + b.top_pt + 8.0 - above.height_pt).abs() < 1e-9);
            assert!((a.line_y_pt + b.line_y_pt - above.height_pt).abs() < 1e-9);
            for (a, b) in a.leader_segments.iter().zip(&b.leader_segments) {
                assert!((a.0 + b.0 + b.1 - above.height_pt).abs() < 1e-9);
            }
        }
        assert!(below.backbone_y_pt < below.features[0].top_pt);

        let gap = |response: &LinearResponse| {
            let label = external(response, 0);
            label.top_pt - label.line_y_pt
        };
        assert!(gap(&layout(REVERSE, 2.0)) >= gap(&below) + 2.0);
        assert!(above.backbone_y_pt > above.features[0].top_pt + 12.0);
    }

    #[test]
    fn inline_labels_avoid_the_overlaps_that_tracks_allow() {
        // The shared 10 positions are exactly the limit, so both stay together.
        let features = |label_width| {
            vec![
                feature(100, 179, None, label_width),
                feature(170, 600, None, 20.0),
            ]
        };
        let narrow = compute_layout(&request(features(24.0))).unwrap();
        assert_eq!(narrow.features[0].top_pt, narrow.features[1].top_pt);
        assert_eq!(narrow.inline_labels.len(), 2);

        // This label fits its feature, but the other outline would touch it.
        let wide = compute_layout(&request(features(34.0))).unwrap();
        assert_eq!(wide.features[0].top_pt, wide.features[1].top_pt);
        let inline: Vec<_> = wide
            .inline_labels
            .iter()
            .map(|label| label.source_index)
            .collect();
        assert_eq!(inline, [1]);
    }

    #[test]
    fn moved_features_only_lift_the_labels_near_them() {
        let features = |moved_end: u64| {
            vec![
                feature(100, 400, FORWARD, 200.0),
                feature(120, moved_end, FORWARD, 60.0),
                feature(700, 720, FORWARD, 60.0),
                feature(850, 870, FORWARD, 60.0),
            ]
        };
        let response = compute_layout(&request(features(180))).unwrap();
        assert!(response.features[1].top_pt < response.features[0].top_pt);
        for index in [2, 3] {
            let label = external(&response, index);
            let gap = response.features[index].top_pt - (label.top_pt + 8.0);
            assert!((gap - 4.5).abs() < 1e-9);
        }
        let moved = external(&response, 1);
        assert!(moved.top_pt + 8.0 + 4.5 <= response.features[1].top_pt + 1e-9);
    }

    #[test]
    fn labels_stay_by_the_main_track_when_unlabeled_features_move() {
        for strand in [FORWARD, REVERSE] {
            let unlabeled = |start, end| Feature {
                label: None,
                ..feature(start, end, strand, 0.0)
            };
            let mut request = request(vec![
                unlabeled(1, 400),
                unlabeled(100, 200),
                unlabeled(100, 200),
                feature(700, 720, strand, 60.0),
            ]);
            request.tracks.layout = TrackLayout::SeparateStrands;
            let response = compute_layout(&request).unwrap();
            let label = external(&response, 3);
            let top = response.features[3].top_pt;
            let gap = if strand == FORWARD {
                top - (label.top_pt + 8.0)
            } else {
                label.top_pt - (top + 12.0)
            };
            // Below the tracks, the label also leaves room for its ascenders.
            assert!((gap - 4.5).abs() <= 0.5 + 1e-9, "{strand:?}: {gap}");
        }
    }

    #[test]
    fn labels_never_touch_features() {
        let mut random = Lcg(9);
        for trial in 0..200 {
            let features: Vec<_> = (0..20)
                .map(|_| {
                    let start = 1 + random.below(900);
                    let strand = [FORWARD, REVERSE, None][random.below(3) as usize];
                    feature(
                        start,
                        start + 5 + random.below(150),
                        strand,
                        10.0 + random.below(60) as f64,
                    )
                })
                .collect();
            let mut request = request(features);
            request.region_end = 1100;
            if trial % 2 == 0 {
                request.tracks.layout = TrackLayout::SeparateStrands;
            }
            let widths: Vec<f64> = request
                .features
                .iter()
                .map(|feature| feature.label.unwrap().width_pt)
                .collect();
            let response = compute_layout(&request).unwrap();
            for label in &response.external_labels {
                let (left, right) = (label.left_pt, label.left_pt + widths[label.source_index]);
                assert!(label.top_pt >= -1e-9);
                assert!(label.top_pt + 8.0 <= response.height_pt + 1e-9);
                for placed in &response.features {
                    let is_beside =
                        placed.left_pt >= right || placed.left_pt + placed.width_pt <= left;
                    let is_apart = label.top_pt + 8.0 <= placed.top_pt - 4.5 + 1e-9
                        || label.top_pt >= placed.top_pt + 12.0 + 4.5 - 1e-9;
                    assert!(is_beside || is_apart, "trial {trial}: {label:?} {placed:?}");
                }
            }
        }
    }

    #[test]
    fn leaders_never_cross_other_features_when_a_side_is_free() {
        let mut random = Lcg(5);
        for trial in 0..200 {
            let features: Vec<_> = (0..20)
                .map(|_| {
                    let start = 1 + random.below(900);
                    let strand = [FORWARD, REVERSE, None][random.below(3) as usize];
                    feature(
                        start,
                        start + 5 + random.below(150),
                        strand,
                        10.0 + random.below(60) as f64,
                    )
                })
                .collect();
            let mut request = request(features);
            request.region_end = 1100;
            request.label_leader_offset_pt = 1.0;
            if trial % 2 == 0 {
                request.tracks.layout = TrackLayout::SeparateStrands;
            }
            let response = compute_layout(&request).unwrap();
            for label in &response.external_labels {
                let own = &response.features[label.source_index];
                let crosses = |below: bool| {
                    response.features.iter().any(|other| {
                        let is_on_side = if below {
                            other.top_pt > own.top_pt
                        } else {
                            other.top_pt < own.top_pt
                        };
                        is_on_side
                            && other.left_pt < label.leader_x_pt
                            && other.left_pt + other.width_pt > label.leader_x_pt
                    })
                };
                let is_below = label.top_pt > own.top_pt;
                assert!(
                    !crosses(is_below) || crosses(!is_below) || {
                        // The free side may still be too close to another outline.
                        let near = |x: f64| (x - label.leader_x_pt).abs() < 1.2 + 1e-9;
                        response.features.iter().any(|other| {
                            near(other.left_pt) || near(other.left_pt + other.width_pt)
                        })
                    }
                );
            }
        }
    }

    #[test]
    fn decodes_requests_from_typst() {
        let json = r#"{
            "width_pt": 200.0, "region_start": 1, "region_end": 100,
            "tracks": {
                "layout": "separate-strands", "resolve_overlaps": true,
                "max_overlap": 0.125, "gap_pt": 4.0
            },
            "head_length_pt": 4.0,
            "inline_label_style": {
                "feature_height_pt": 12.0, "stroke_thickness_pt": 0.75,
                "overshoot_above_pt": 0.5, "overshoot_below_pt": 1.5,
                "x_padding_pt": 2.0, "y_padding_pt": 0.75
            },
            "label_height_pt": 8.0, "label_track_gap_pt": 4.5,
            "label_leader_offset_pt": 4.5, "label_horizontal_gap_pt": 0.8,
            "label_vertical_gap_pt": 8.0, "label_line_distance_pt": 0.7,
            "features": [
                {"start": 1, "end": 50, "strand": 1, "label": null},
                {"start": 20, "end": 60, "strand": -1,
                 "label": {"width_pt": 9.0, "height_pt": 6.0, "inline": "straight"}}
            ]
        }"#;
        let bytes = crate::layout_linear_map(json.as_bytes()).unwrap();
        let response: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(response["features"].as_array().unwrap().len(), 2);
        assert_eq!(response["inline_labels"][0]["source_index"], 1);
    }

    #[test]
    fn rejects_invalid_requests() {
        let mut invalid = request(vec![feature(1, 5, None, 10.0)]);
        invalid.region_end = 0;
        assert!(compute_layout(&invalid).is_err());
    }
}

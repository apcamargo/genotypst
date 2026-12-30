//! External labels of circular maps.
//!
//! As in linear maps, leaders go straight out from their features, here along the
//! radius of the map. Labels are packed into levels, can lie off-center on their
//! leaders, and can hide parts of the leaders of others. Each label takes the
//! position with the lowest cost.
//!
//! Labels stay horizontal, so at the sides of the map, features can be closer
//! together than rows of text. Leaders may bend there, at a cost.

use crate::geometry::{
    Line, Point, Rect, distance, distance_to_origin, interpolate, polar, segments_cross,
};
use crate::intervals::{EPSILON_PT, visible_intervals};
use std::cmp::Reverse;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// Costs are relative to moving a label one level away from the rings.
///
/// Cost of a label that is off-center on its leader by the height of a level.
const OFF_CENTER_COST: f64 = 0.25;
/// Cost of a leader that leaves the radius of its feature.
const BENT_LEADER_COST: f64 = 1.5;
/// Moving along the circle, in levels, has a linear and a quadratic cost, so that
/// crowded labels share the displacement.
const SHIFT_COST: f64 = 2.5;
const SQUARED_SHIFT_COST: f64 = 0.3;
/// Additional cost of a bent leader between two close neighbors, where it stands out
/// among straight ones and has no free space to bend into.
const FLANKED_BEND_COST: f64 = 3.5;
/// Neighbors are close up to this multiple of the distance at which two labels fit side
/// by side.
const CLOSE_NEIGHBOR_REACH: f64 = 1.5;
/// Cost of a leader that passes behind a label.
const CROSSED_LABEL_COST: f64 = 2.5;
/// Cost of hiding a stretch of a leader as long as one level.
const HIDDEN_LEADER_COST: f64 = 2.0;
/// Cost of a leader that ends next to another one, which makes it unclear which
/// label belongs to which feature.
const TOUCHING_LEADERS_COST: f64 = 2.0;
/// Cost of crossing leaders. It is high enough to happen only when labels have no
/// other place left.
const CROSSING_LEADERS_COST: f64 = 12.0;

/// Positions of a label along its leader tried on each side of its center.
const OFF_CENTER_STEPS: i32 = 4;
/// Shortest distance between a leader and the corners of its label.
const CORNER_INSET: f64 = 0.75;
/// Length of the straight part of bent leaders, and the extra room that they get
/// to reach their label.
const BENT_LEADER_START: f64 = 2.0;
const BENT_LEADER_ROOM: f64 = 4.0;

/// Positions along the circle tried on each side of a feature for bent leaders.
const SHIFT_STEPS: i32 = 8;
const SHIFTS_PER_LEVEL: f64 = 2.0;
/// Rounds in which labels may move to a better position, after the first one.
const IMPROVEMENT_ROUNDS: usize = 3;

/// Largest number of neighboring labels that are placed again together, and the
/// orders in which they are tried.
const GROUP_SIZE: usize = 3;
const GROUP_ORDERS: [[usize; GROUP_SIZE]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];
const GROUP_ROUNDS: usize = 3;
/// Cost of the conflicts within a group above which it is placed again.
const GROUP_CONFLICT_COST: f64 = 1.0;

/// Room between a label and a feature that sticks out beside it.
const SECTOR_MARGIN: f64 = 1.5;

/// Distance, in levels, within which a move makes others look for a new position.
const UPDATE_MARGIN: f64 = 1.0;

/// Label to place, with the angle of its feature.
#[derive(Debug, Clone, Copy)]
pub(crate) struct LabelSpec {
    pub(crate) source_index: usize,
    pub(crate) angle: f64,
    /// Radii at which the leader starts on each side of the rings, unless the first
    /// label level is closer to them.
    pub(crate) outer_anchor: f64,
    pub(crate) inner_anchor: f64,
    pub(crate) width: f64,
    pub(crate) height: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    Outside,
    Inside,
}

impl Side {
    /// Returns the direction of the labels along a radius.
    fn sign(self) -> f64 {
        match self {
            Side::Outside => 1.0,
            Side::Inside => -1.0,
        }
    }
}

/// Region that receives labels, on one side of the rings.
#[derive(Debug, Clone)]
pub(crate) struct Zone {
    pub(crate) side: Side,
    /// Cost of a label on this side, wherever it lies.
    pub(crate) cost: f64,
    /// Edge of the rings where no feature sticks out.
    pub(crate) edge_radius: f64,
    /// Features that stick out of the edge.
    pub(crate) sectors: Vec<Sector>,
    /// Gap between the edge and the first label level.
    pub(crate) label_gap: f64,
    /// Area that labels and leaders must avoid.
    pub(crate) obstacle: Option<Rect>,
    /// Text and ticks that are already there. Labels avoid them as they avoid each
    /// other.
    pub(crate) ticks: Vec<Rect>,
}

/// Part of a circle where the edge of the rings has another radius.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Sector {
    pub(crate) start: f64,
    /// Angle covered from the start.
    pub(crate) sweep: f64,
    pub(crate) radius: f64,
}

impl Sector {
    fn overlaps(&self, (from, to): (f64, f64)) -> bool {
        let offset = (from - self.start).rem_euclid(TAU);
        offset < self.sweep || offset + (to - from) > TAU
    }
}

impl Zone {
    /// Returns the radius of the edge that clears a range of angles.
    fn edge(&self, range: (f64, f64)) -> f64 {
        let sectors = self
            .sectors
            .iter()
            .filter(|sector| sector.overlaps(range))
            .map(|sector| sector.radius);
        match self.side {
            Side::Outside => sectors.fold(self.edge_radius, f64::max),
            Side::Inside => sectors.fold(self.edge_radius, f64::min),
        }
    }

    /// Returns the radius of the first label level next to an edge.
    fn label_radius(&self, edge: f64) -> f64 {
        edge + self.side.sign() * self.label_gap
    }

    /// Returns how far along a ray a box must be to touch a circle from this side,
    /// or `None` if it does not fit. The box is relative to the end of the ray.
    fn box_distance(&self, path: &Path, radius: f64) -> Option<f64> {
        match self.side {
            Side::Outside => Some(distance_outside(
                &path.relative,
                path.direction,
                &path.ray,
                radius,
            )),
            Side::Inside => distance_inside(&path.relative, path.direction, radius),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Effort {
    /// Places each label once, which is enough to estimate the space they need.
    Draft,
    Full,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Spacing {
    pub(crate) horizontal: f64,
    pub(crate) vertical: f64,
    /// Distance between leaders and labels.
    pub(crate) line: f64,
}

/// Placed label, with its leader from anchor to bend to end.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ExternalLabel {
    pub(crate) source_index: usize,
    pub(crate) rect: Rect,
    pub(crate) leader: [Point; 3],
}

impl ExternalLabel {
    pub(crate) fn bend(&self) -> Point {
        self.leader[1]
    }

    pub(crate) fn bent_segment(&self) -> (Point, Point) {
        (self.leader[1], self.leader[2])
    }

    pub(crate) fn segments(&self) -> [(Point, Point); 2] {
        [(self.leader[0], self.leader[1]), self.bent_segment()]
    }
}

/// Placed label with the areas used to compare it with others.
#[derive(Debug, Clone, Copy)]
struct Candidate {
    label: ExternalLabel,
    side: Side,
    /// Cost of its side and of its distance from the position next to the feature.
    distance_cost: f64,
    /// Bent part of the leader.
    line: Line,
    /// Its length.
    length: f64,
    /// Label box that leaders should not enter.
    padded: Rect,
    /// Area around the bent part of the leader, up to where it may touch others.
    leader_bounds: Rect,
    /// Area that holds the padded box and the area around the leader.
    bounds: Rect,
}

impl Candidate {
    /// Returns a box without a leader that never moves.
    fn fixed(rect: Rect, side: Side, spacing: Spacing) -> Self {
        let center = rect.center();
        let padded = rect.inflate(spacing.line, spacing.line);
        Self {
            label: ExternalLabel {
                // It has no source, and it is never returned.
                source_index: usize::MAX,
                rect,
                leader: [center; 3],
            },
            side,
            distance_cost: 0.0,
            line: Line::segment(center, center),
            length: 0.0,
            padded,
            leader_bounds: Rect::around(center, center),
            bounds: padded,
        }
    }

    fn has_leader(&self) -> bool {
        self.length > EPSILON_PT
    }
}

/// Direction in which a label can move away from the rings.
#[derive(Debug, Clone, Copy)]
struct Path {
    angle: f64,
    direction: Point,
    ray: Line,
    /// Label box relative to a point that moves along the angle.
    relative: Rect,
    /// Cost of the path, whatever the distance.
    cost: f64,
    is_bent: bool,
}

/// Label being placed, with values derived from its angle.
struct Target<'a> {
    spec: &'a LabelSpec,
    /// Whether it has close neighbors on both sides.
    is_flanked: bool,
    direction: Point,
    own_edge: f64,
    anchor_radius: f64,
    /// Cost of any position on this side of the rings.
    side_cost: f64,
}

/// Reusable scratch buffers for candidate search.
#[derive(Default)]
struct SearchScratch {
    radial_paths: Vec<Path>,
    blocked: Vec<(f64, f64)>,
}

/// Finds positions for labels on one side of the rings.
struct Placer<'a> {
    zone: &'a Zone,
    spacing: Spacing,
    level_height: f64,
    /// Radius of the first label level where no feature sticks out.
    base_radius: f64,
    /// Whether each label would have close neighbors on both sides.
    flanked: Vec<bool>,
}

/// Places labels on all sides of the rings.
struct Board<'a> {
    specs: &'a [LabelSpec],
    placers: Vec<Placer<'a>>,
    /// Distance within which a move makes others look for a new position.
    update_margin: f64,
}

/// Places labels, each in the zone where it costs least. Labels that do not fit are
/// left out, but they always fit outside.
pub(crate) fn place_labels(
    specs: &[LabelSpec],
    zones: &[Zone],
    spacing: Spacing,
    effort: Effort,
) -> Vec<ExternalLabel> {
    let height = specs.iter().map(|spec| spec.height).fold(0.0, f64::max);
    let level_height = height + spacing.vertical;
    let placers = zones.iter().map(|zone| {
        let base_radius = zone.label_radius(zone.edge_radius);
        Placer {
            zone,
            spacing,
            level_height,
            base_radius,
            flanked: flanked_labels(specs, base_radius, spacing),
        }
    });
    let board = Board {
        specs,
        placers: placers.collect(),
        update_margin: UPDATE_MARGIN * level_height,
    };
    let order = placement_order(specs);

    // The ticks follow the labels, as neighbors that are already in place.
    let ticks = zones.iter().flat_map(|zone| {
        let fixed = |&rect| Some(Candidate::fixed(rect, zone.side, spacing));
        zone.ticks.iter().map(fixed)
    });
    let mut placed: Vec<Option<Candidate>> = vec![None; specs.len()];
    placed.extend(ticks);
    let mut needs_update = vec![true; specs.len()];
    let mut others = Vec::new();
    let mut scratch = SearchScratch::default();
    let rounds = match effort {
        Effort::Draft => 1,
        Effort::Full => 1 + IMPROVEMENT_ROUNDS,
    };
    for _ in 0..rounds {
        if !needs_update.contains(&true) {
            break;
        }
        for &index in &order {
            if !std::mem::take(&mut needs_update[index]) {
                continue;
            }
            others.clear();
            others.extend(
                (0..placed.len())
                    .filter(|&other| other != index)
                    .filter_map(|other| placed[other].as_ref())
                    .filter(|other| board.can_touch(index, other)),
            );
            let old = placed[index];
            let new = board.best_position(index, old, &others, &mut scratch);
            if new.map(|new| new.label.rect) == old.map(|old| old.label.rect) {
                continue;
            }
            placed[index] = new;
            // A move matters to the labels near its start and its end.
            for (other, flag) in needs_update.iter_mut().enumerate() {
                if other == index || *flag {
                    continue;
                }
                if placed[other].as_ref().is_none_or(|other| {
                    let area = other
                        .bounds
                        .inflate(board.update_margin, board.update_margin);
                    [old, new]
                        .iter()
                        .flatten()
                        .any(|label| area.intersects(&label.bounds))
                }) {
                    *flag = true;
                }
            }
        }
    }

    if effort == Effort::Full {
        board.untangle_leaders(&order, &mut placed, &mut scratch);
        board.improve_groups(&mut placed, &mut scratch);
        board.untangle_leaders(&order, &mut placed, &mut scratch);
    }

    placed.truncate(specs.len());
    placed
        .into_iter()
        .flatten()
        .map(|placed| placed.label)
        .collect()
}

/// Returns the order in which labels are placed: a few that are far apart, then
/// the ones between them.
///
/// Going around the circle instead would make every label push the next one
/// farther from its feature.
fn placement_order(specs: &[LabelSpec]) -> Vec<usize> {
    let around = labels_around(specs);

    // Positions divisible by a larger power of two come first.
    let mut order: Vec<usize> = (0..specs.len()).collect();
    order.sort_by_key(|&position| Reverse(position.trailing_zeros()));
    order.into_iter().map(|position| around[position]).collect()
}

/// Returns the labels in the order of their features along the circle.
fn labels_around(specs: &[LabelSpec]) -> Vec<usize> {
    let mut around: Vec<usize> = (0..specs.len()).collect();
    around.sort_by(|&a, &b| specs[a].angle.total_cmp(&specs[b].angle));
    around
}

/// Returns whether each label has close neighbors on both sides when labels lie at a
/// radius.
fn flanked_labels(specs: &[LabelSpec], radius: f64, spacing: Spacing) -> Vec<bool> {
    let around = labels_around(specs);
    let is_close = |a: usize, b: usize| {
        let (a, b) = (&specs[a], &specs[b]);
        let gap = (b.angle - a.angle).rem_euclid(TAU);
        let (across, along) = polar(1.0, a.angle + gap / 2.0);
        let width = (a.width + b.width) / 2.0 + spacing.horizontal;
        let height = (a.height + b.height) / 2.0 + spacing.vertical;
        // Distance along the circle at which the labels fit side by side.
        let room = (width / along.abs()).min(height / across.abs());
        gap * radius < CLOSE_NEIGHBOR_REACH * room
    };
    let count = around.len();
    let mut flanked = vec![false; count];
    // A label is not its own neighbor.
    if count > 1 {
        for (position, &index) in around.iter().enumerate() {
            let previous = around[(position + count - 1) % count];
            let next = around[(position + 1) % count];
            flanked[index] = is_close(previous, index) && is_close(index, next);
        }
    }
    flanked
}

impl Path {
    fn at(&self, distance: f64) -> Rect {
        self.relative
            .translate((distance * self.direction.0, distance * self.direction.1))
    }
}

impl Board<'_> {
    /// Returns whether a placed label may touch any of the possible positions of
    /// another one.
    fn can_touch(&self, index: usize, other: &Candidate) -> bool {
        self.placer(other.side).can_touch(&self.specs[index], other)
    }

    fn placer(&self, side: Side) -> &Placer<'_> {
        self.placers
            .iter()
            .find(|placer| placer.zone.side == side)
            .expect("placed labels lie in a zone")
    }

    /// Places labels with crossing leaders again, in either order. Moving one at a
    /// time cannot swap two labels.
    fn untangle_leaders(
        &self,
        order: &[usize],
        placed: &mut [Option<Candidate>],
        scratch: &mut SearchScratch,
    ) {
        for (position, &a) in order.iter().enumerate() {
            for &b in &order[position + 1..] {
                let (Some(old_a), Some(old_b)) = (placed[a], placed[b]) else {
                    continue;
                };
                let crosses = old_a.leader_bounds.intersects(&old_b.leader_bounds)
                    && segments_cross(old_a.label.bent_segment(), old_b.label.bent_segment());
                if !crosses {
                    continue;
                }

                let mut others: Vec<_> = placed
                    .iter()
                    .enumerate()
                    .filter(|&(other, _)| other != a && other != b)
                    .filter_map(|(_, label)| *label)
                    .collect();
                let mut lowest = self.cost(&old_a, &others);
                others.push(old_a);
                lowest += self.cost(&old_b, &others);
                others.pop();
                for (first, second) in [(a, b), (b, a)] {
                    let Some(new_first) = self.best_position(first, None, &others, scratch) else {
                        continue;
                    };
                    let mut cost = self.cost(&new_first, &others);
                    others.push(new_first);
                    let new_second = self.best_position(second, None, &others, scratch);
                    if let Some(new_second) = new_second {
                        cost += self.cost(&new_second, &others);
                        if cost < lowest {
                            lowest = cost;
                            placed[first] = Some(new_first);
                            placed[second] = Some(new_second);
                        }
                    }
                    others.pop();
                }
            }
        }
    }

    /// Places groups of neighboring labels again, in any order, where they are in
    /// the way of each other. Moving one label at a time cannot reach a layout in
    /// which every step on the way costs more.
    fn improve_groups(&self, placed: &mut [Option<Candidate>], scratch: &mut SearchScratch) {
        let mut around = labels_around(self.specs);
        around.retain(|&index| placed[index].is_some());
        let size = around.len().min(GROUP_SIZE);
        if size < 2 {
            return;
        }
        // The labels wrap around the circle.
        around.extend_from_within(..size - 1);
        let groups: Vec<&[usize]> = around.windows(size).collect();
        let mut needs_update = vec![true; groups.len()];
        let mut others = Vec::new();
        for _ in 0..GROUP_ROUNDS {
            if !needs_update.contains(&true) {
                break;
            }
            for (index, group) in groups.iter().enumerate() {
                if !std::mem::take(&mut needs_update[index]) {
                    continue;
                }
                let old: Vec<_> = group.iter().filter_map(|&member| placed[member]).collect();
                let distance_cost: f64 = old.iter().map(|label| label.distance_cost).sum();
                if self.group_cost(&old, &mut Vec::new()) - distance_cost <= GROUP_CONFLICT_COST {
                    continue;
                }
                others.clear();
                others.extend(
                    (0..placed.len())
                        .filter(|other| !group.contains(other))
                        .filter_map(|other| placed[other])
                        .filter(|other| {
                            let can_touch = |&member: &usize| self.can_touch(member, other);
                            group.iter().any(can_touch)
                        }),
                );
                let Some(new) = self.best_group(group, &old, &mut others, scratch) else {
                    continue;
                };
                for (&member, &label) in group.iter().zip(&new) {
                    placed[member] = Some(label);
                }
                for (other, flag) in groups.iter().zip(&mut needs_update) {
                    *flag |= other
                        .iter()
                        .filter_map(|&member| placed[member])
                        .any(|label| {
                            let area = label.bounds.inflate(self.update_margin, self.update_margin);
                            old.iter()
                                .chain(&new)
                                .any(|moved| area.intersects(&moved.bounds))
                        });
                }
            }
        }
    }

    /// Returns cheaper positions for a group of labels, if there are any.
    fn best_group(
        &self,
        group: &[usize],
        old: &[Candidate],
        others: &mut Vec<Candidate>,
        scratch: &mut SearchScratch,
    ) -> Option<Vec<Candidate>> {
        let count = others.len();
        let mut lowest = self.group_cost(old, others);
        let mut best = None;
        for order in GROUP_ORDERS {
            let order = order.into_iter().filter(|&member| member < group.len());
            others.truncate(count);
            for member in order.clone() {
                others.extend(self.best_position(group[member], None, others, scratch));
            }
            if others.len() < count + group.len() {
                continue;
            }
            // The first ones could not take the later ones into account.
            let mut new = old.to_vec();
            for member in order {
                let label = others.remove(count);
                let label = self
                    .best_position(group[member], Some(label), others, scratch)
                    .unwrap_or(label);
                others.push(label);
                new[member] = label;
            }
            others.truncate(count);
            let cost = self.group_cost(&new, others);
            if cost < lowest - EPSILON_PT {
                lowest = cost;
                best = Some(new);
            }
        }
        others.truncate(count);
        best
    }

    /// Returns the cost of a group of labels among others, with each pair counted
    /// once.
    fn group_cost(&self, group: &[Candidate], others: &mut Vec<Candidate>) -> f64 {
        let count = others.len();
        let mut cost = 0.0;
        for &label in group {
            cost += self.cost(&label, others);
            others.push(label);
        }
        others.truncate(count);
        cost
    }

    /// Returns the cost of a label among others. Positions that are not acceptable
    /// have an infinite cost.
    fn cost(&self, label: &Candidate, others: &[Candidate]) -> f64 {
        self.placer(label.side)
            .penalty(label, others, f64::INFINITY)
            .map_or(f64::INFINITY, |penalty| label.distance_cost + penalty)
    }

    /// Returns the cheapest position of a label among those already placed.
    fn best_position(
        &self,
        index: usize,
        current: Option<Candidate>,
        others: &[Candidate],
        scratch: &mut SearchScratch,
    ) -> Option<Candidate> {
        // The cost of the current position rules out most others early.
        let mut best = current.map(|label| (self.cost(&label, others), label));
        for placer in &self.placers {
            let target = placer.target(&self.specs[index], placer.flanked[index]);
            placer.find_position(&target, others, scratch, &mut best);
        }
        best.map(|(_, label)| label)
    }
}

impl Placer<'_> {
    /// Returns whether a placed label may touch any of the possible positions of
    /// another one on this side.
    fn can_touch(&self, spec: &LabelSpec, other: &Candidate) -> bool {
        // The leader ends in a sector around the angle of the feature, and the label
        // extends from there by at most its own size.
        let turn = f64::from(SHIFT_STEPS) / SHIFTS_PER_LEVEL * self.level_height / self.base_radius;
        let x_margin = spec.width + self.spacing.horizontal + self.spacing.line;
        let y_margin = spec.height + self.spacing.vertical + self.spacing.line;
        // Directions that point away from the sector, across its two sides.
        let away = [turn + FRAC_PI_2, -turn - FRAC_PI_2].map(|side| polar(1.0, spec.angle + side));
        let area = other.bounds.inflate(x_margin, y_margin);
        let is_beyond = |&(x, y): &Point| {
            (area.left * x).min(area.right * x) + (area.top * y).min(area.bottom * y) > 0.0
        };
        turn >= FRAC_PI_2 || !away.iter().any(is_beyond)
    }

    /// Returns the values of a label that do not depend on its position.
    fn target<'a>(&self, spec: &'a LabelSpec, is_flanked: bool) -> Target<'a> {
        let own_edge = self.zone.edge((spec.angle, spec.angle));
        // Leaders never start beyond the first label level, where they would turn back
        // toward the rings.
        let label_radius = self.zone.label_radius(own_edge);
        let anchor_radius = match self.zone.side {
            Side::Outside => spec.outer_anchor.min(label_radius),
            Side::Inside => spec.inner_anchor.max(label_radius),
        };
        // Leaders are longer across other rings.
        let leader_cost = (label_radius - anchor_radius).abs() / self.level_height;
        Target {
            spec,
            is_flanked,
            direction: polar(1.0, spec.angle),
            own_edge,
            anchor_radius,
            side_cost: self.zone.cost + leader_cost,
        }
    }

    /// Replaces the best position with the cheapest one on this side, if it costs
    /// less.
    fn find_position(
        &self,
        target: &Target<'_>,
        others: &[Candidate],
        scratch: &mut SearchScratch,
        best: &mut Option<(f64, Candidate)>,
    ) {
        if target.side_cost >= lowest_cost(best) {
            return;
        }
        self.fill_radial_paths(target, &mut scratch.radial_paths);
        for path in &scratch.radial_paths {
            self.try_path(target, path, others, &mut scratch.blocked, best);
        }
        let steps = (1..=SHIFT_STEPS).flat_map(|step| [step, -step]);
        for step in std::iter::once(0).chain(steps) {
            let path = self.bent_path(target, f64::from(step) / SHIFTS_PER_LEVEL);
            if target.side_cost + path.cost >= lowest_cost(best) {
                break;
            }
            self.try_path(target, &path, others, &mut scratch.blocked, best);
        }
    }

    /// Replaces the best position with a cheaper one on a path, if there is any.
    fn try_path(
        &self,
        target: &Target<'_>,
        path: &Path,
        others: &[Candidate],
        blocked: &mut Vec<(f64, f64)>,
        best: &mut Option<(f64, Candidate)>,
    ) {
        let path_cost = target.side_cost + path.cost;
        if path_cost >= lowest_cost(best) {
            return;
        }
        let Some((base, nearest)) = self.first_distances(target.own_edge, path) else {
            return;
        };
        for distance in self.free_distances(path, nearest, others, blocked) {
            let cost = path_cost + (distance - base).abs() / self.level_height;
            if cost >= lowest_cost(best) {
                break;
            }
            let Some(mut label) = self.position(target, path, distance) else {
                continue;
            };
            label.distance_cost = cost;
            if let Some(penalty) = self.penalty(&label, others, lowest_cost(best) - cost) {
                *best = Some((cost + penalty, label));
            }
        }
    }

    /// Fills `paths` with the paths on which the leader stays on the radius of
    /// its feature, from the cheapest to the most expensive.
    fn fill_radial_paths(&self, target: &Target<'_>, paths: &mut Vec<Path>) {
        let spec = target.spec;
        let direction = target.direction;
        paths.clear();
        let ray = Line::ray_dir(direction);
        let half = (spec.width / 2.0, spec.height / 2.0);
        let outward = self.zone.side.sign();
        // The leader ends at the horizontal or the vertical edge of the label that
        // faces the rings.
        let edges = [
            (direction.0, direction.1, half.0, half.1, false),
            (direction.1, direction.0, half.1, half.0, true),
        ];
        for (across, toward, half_across, half_toward, is_vertical) in edges {
            if toward.abs() < 1e-3 {
                continue;
            }
            let reach = (half_across - CORNER_INSET).max(0.0);
            // Offset at which the leader points at the center of the label.
            let centered = (half_toward * outward * across / toward.abs()).clamp(-reach, reach);
            let steps = (-OFF_CENTER_STEPS..=OFF_CENTER_STEPS)
                .map(|step| reach * f64::from(step) / f64::from(OFF_CENTER_STEPS));
            for along_edge in steps.chain([centered]) {
                let away = half_toward * outward * toward.signum();
                let center = if is_vertical {
                    (away, along_edge)
                } else {
                    (along_edge, away)
                };
                let off_center = (center.0 * direction.1 - center.1 * direction.0).abs();
                paths.push(Path {
                    angle: spec.angle,
                    direction,
                    ray,
                    relative: Rect::centered(spec.width, spec.height).translate(center),
                    cost: off_center / self.level_height * OFF_CENTER_COST,
                    is_bent: false,
                });
            }
        }
        paths.sort_by(|a, b| a.cost.total_cmp(&b.cost));
    }

    /// Returns a path for a label that is moved along the circle by a number of
    /// levels.
    fn bent_path(&self, target: &Target<'_>, shift: f64) -> Path {
        let spec = target.spec;
        let angle = spec.angle + shift * self.level_height / self.base_radius;
        let direction = polar(1.0, angle);
        let flanked_cost = if target.is_flanked {
            FLANKED_BEND_COST
        } else {
            0.0
        };
        Path {
            angle,
            direction,
            ray: Line::ray_dir(direction),
            relative: Rect::centered(spec.width, spec.height),
            cost: BENT_LEADER_COST
                + flanked_cost
                + shift.abs() * SHIFT_COST
                + shift * shift * SQUARED_SHIFT_COST,
            is_bent: true,
        }
    }

    /// Returns two distances along a path: next to the edge at the feature of the
    /// label, from which its cost is measured, and next to everything that sticks
    /// out where the label lies.
    fn first_distances(&self, own_edge: f64, path: &Path) -> Option<(f64, f64)> {
        let own_radius = self.zone.label_radius(own_edge);
        let distance = |edge: f64| {
            let room = if path.is_bent { BENT_LEADER_ROOM } else { 0.0 };
            let radius = self.zone.label_radius(edge) + self.zone.side.sign() * room;
            self.zone.box_distance(path, radius)
        };
        let mut edge = self.zone.edge_radius;
        let mut nearest = distance(edge)?;
        // Radial paths follow the end of the leader, so their cost grows with its
        // length. Bent ones follow the center of the label.
        let base = if path.is_bent {
            distance(own_edge).unwrap_or(nearest)
        } else {
            own_radius
        };
        loop {
            let label_edge = self.edge_near_label(&path.at(nearest));
            // Inside, the edge only moves inward. Otherwise, an off-center label could
            // alternate between two positions forever.
            let next_edge = match self.zone.side {
                Side::Outside => label_edge,
                Side::Inside => label_edge.min(edge),
            };
            if next_edge == edge {
                return Some((base, nearest));
            }
            edge = next_edge;
            nearest = distance(edge)?;
            // Labels cover a smaller angle farther out, but a larger one farther in,
            // where they may reach other features.
            if self.zone.side == Side::Outside {
                return Some((base, nearest));
            }
        }
    }

    /// Returns the radius of the edge that clears the angles covered by a label.
    fn edge_near_label(&self, rect: &Rect) -> f64 {
        if self.zone.sectors.is_empty() {
            return self.zone.edge_radius;
        }
        let margin = SECTOR_MARGIN + self.spacing.line;
        let center = rect.center();
        let distance = center.0.hypot(center.1);
        let half = (
            (rect.right - rect.left) / 2.0 + margin,
            (rect.bottom - rect.top) / 2.0 + margin,
        );
        // Half the extent of the label across the direction of its center, and along
        // it toward the center of the map.
        let (sin, cos) = (center.0.abs() / distance, center.1.abs() / distance);
        let across = half.0 * cos + half.1 * sin;
        let along = half.0 * sin + half.1 * cos;
        let reach = if distance > along {
            across.atan2(distance - along)
        } else {
            PI
        };
        let angle = center.0.atan2(-center.1);
        self.zone.edge((angle - reach, angle + reach))
    }

    /// Yields the start of each stretch in which a label moving away from the
    /// rings overlaps no other label.
    fn free_distances<'a>(
        &self,
        path: &Path,
        nearest: f64,
        others: &[Candidate],
        blocked: &'a mut Vec<(f64, f64)>,
    ) -> impl Iterator<Item = f64> + 'a {
        // Measured from the nearest position, so that both sides grow.
        let sign = self.zone.side.sign();
        let length = match self.zone.side {
            Side::Outside => f64::INFINITY,
            Side::Inside => nearest,
        };
        blocked.clear();
        blocked.extend(
            others
                .iter()
                .filter_map(|other| {
                    // Positions of the moving point at which the boxes are too close.
                    let rect = &other.label.rect;
                    Rect {
                        left: rect.left - path.relative.right,
                        top: rect.top - path.relative.bottom,
                        right: rect.right - path.relative.left,
                        bottom: rect.bottom - path.relative.top,
                    }
                    .inflate(self.spacing.horizontal, self.spacing.vertical)
                    .clip(&path.ray)
                })
                .map(|(start, end)| {
                    let (a, b) = (sign * (start - nearest), sign * (end - nearest));
                    (a.min(b), a.max(b))
                })
                .filter(|&(_, end)| end > EPSILON_PT),
        );
        blocked.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        visible_intervals(0.0, length, blocked.iter().copied())
            .map(move |(offset, _)| nearest + sign * offset)
    }

    /// Returns a label with its leader, or `None` if the leader would cross the rings
    /// or the label would come too close to them.
    fn position(&self, target: &Target<'_>, path: &Path, distance_pt: f64) -> Option<Candidate> {
        let spec = target.spec;
        let anchor_radius = target.anchor_radius;
        let rect = path.at(distance_pt);
        let center = rect.center();
        // The leader follows the angle of its feature until it clears everything
        // on its way to the label.
        let clearance = self.spacing.line / self.zone.edge_radius;
        let edge = self.zone.edge((
            path.angle.min(spec.angle) - clearance,
            path.angle.max(spec.angle) + clearance,
        ));
        let start_length = if path.is_bent { BENT_LEADER_START } else { 0.0 };
        let bend_radius = match self.zone.side {
            Side::Outside => edge.max(anchor_radius + start_length),
            Side::Inside => edge.min(anchor_radius - start_length),
        };
        let scale_dir = |radius: f64| (radius * target.direction.0, radius * target.direction.1);
        let bend = scale_dir(bend_radius);
        // Bent leaders point at the center of the label.
        let target = if path.is_bent {
            center
        } else {
            scale_dir(distance_pt)
        };
        let padded = rect.inflate(self.spacing.line, self.spacing.line);
        let end = match padded.clip(&Line::segment(bend, target)) {
            Some((start, _)) => interpolate(bend, target, start),
            // The label is too close for a visible leader.
            None if !path.is_bent => bend,
            None => return None,
        };
        let touches_rings = match self.zone.side {
            Side::Outside => distance_to_origin(bend, end) < edge - 1e-6,
            Side::Inside => {
                let label_radius = self.zone.label_radius(self.edge_near_label(&rect));
                end.0.hypot(end.1) > edge + 1e-6 || rect.max_radius() > label_radius + 1e-6
            }
        };
        if touches_rings {
            return None;
        }
        let label = ExternalLabel {
            source_index: spec.source_index,
            rect,
            leader: [scale_dir(anchor_radius), bend, end],
        };
        let line_margin = self.spacing.line;
        let leader_bounds = Rect::around(bend, end).inflate(line_margin, line_margin);
        Some(Candidate {
            label,
            side: self.zone.side,
            distance_cost: 0.0,
            line: Line::segment(bend, end),
            length: distance(bend, end),
            padded,
            leader_bounds,
            bounds: padded.union(&leader_bounds),
        })
    }

    /// Returns the cost of the leaders that a label hides and of the labels that
    /// its leader passes, or `None` if the position is not acceptable or costs at
    /// least `limit`.
    fn penalty(&self, candidate: &Candidate, others: &[Candidate], limit: f64) -> Option<f64> {
        let leader = candidate.label.bent_segment();
        if let Some(obstacle) = &self.zone.obstacle
            && (obstacle.intersects(&candidate.label.rect)
                || obstacle.clip(&candidate.line).is_some())
        {
            return None;
        }

        let line_box = Rect::centered(2.0 * self.spacing.line, 2.0 * self.spacing.line);
        let is_near = |end: Point, line: &Line| line_box.translate(end).clip(line).is_some();
        let mut penalty = 0.0;
        for other in others {
            if !candidate.bounds.intersects(&other.bounds) {
                continue;
            }
            penalty += self.hiding_cost(other, candidate) + self.hiding_cost(candidate, other);
            if other.has_leader() && candidate.leader_bounds.intersects(&other.leader_bounds) {
                let line = other.label.bent_segment();
                if segments_cross(leader, line) {
                    penalty += CROSSING_LEADERS_COST;
                }
                if is_near(leader.1, &other.line) || is_near(line.1, &candidate.line) {
                    penalty += TOUCHING_LEADERS_COST;
                }
            }
            if penalty >= limit {
                return None;
            }
        }
        Some(penalty)
    }

    /// Returns the cost of the leader of `other` passing behind or close to a label.
    fn hiding_cost(&self, label: &Candidate, other: &Candidate) -> f64 {
        if !other.has_leader() {
            return 0.0;
        }
        let Some((start, end)) = label.padded.clip(&other.line) else {
            return 0.0;
        };
        let length = (end - start) * other.length;
        let crossed = if label.label.rect.clip(&other.line).is_some() {
            CROSSED_LABEL_COST
        } else {
            0.0
        };
        crossed + HIDDEN_LEADER_COST * length / self.level_height
    }
}

/// Returns the cost that a new position must stay below to be the best one.
fn lowest_cost(best: &Option<(f64, Candidate)>) -> f64 {
    best.as_ref().map_or(f64::INFINITY, |(cost, _)| *cost)
}

/// Returns how far along a ray from the origin a box must be to touch a circle from
/// the outside. The box is relative to the end of the ray.
fn distance_outside(relative: &Rect, direction: Point, ray: &Line, radius: f64) -> f64 {
    // The box is clear once the ray leaves the area in which it would be closer than
    // the radius: a mirrored box with rounded corners.
    let mirrored = Rect {
        left: -relative.right,
        top: -relative.bottom,
        right: -relative.left,
        bottom: -relative.top,
    };
    let sides = [
        mirrored.inflate(radius, 0.0).clip(ray),
        mirrored.inflate(0.0, radius).clip(ray),
    ];
    let sides = sides.into_iter().flatten().map(|(_, end)| end);
    let corners = corner_distances(relative, direction, radius)
        .into_iter()
        .flatten();
    sides.chain(corners).fold(0.0, f64::max)
}

/// Returns how far along a ray from the origin a box must be for its farthest
/// corner to lie on a circle, or `None` if the box does not fit.
fn distance_inside(relative: &Rect, direction: Point, radius: f64) -> Option<f64> {
    if radius <= 0.0 {
        return None;
    }
    let distance = corner_distances(relative, direction, radius)
        .into_iter()
        .try_fold(f64::INFINITY, |nearest, corner| Some(nearest.min(corner?)))?;
    (distance > 0.0).then_some(distance)
}

/// Returns how far along a ray each corner of a box leaves a circle.
fn corner_distances(relative: &Rect, direction: Point, radius: f64) -> [Option<f64>; 4] {
    [
        (relative.left, relative.top),
        (relative.right, relative.top),
        (relative.left, relative.bottom),
        (relative.right, relative.bottom),
    ]
    .map(|(x, y)| {
        let along = x * direction.0 + y * direction.1;
        let squared = along * along - x * x - y * y + radius * radius;
        (squared >= 0.0).then(|| squared.sqrt() - along)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::Lcg;
    use std::slice::from_ref;

    #[test]
    fn boxes_touch_the_circle() {
        for relative in [
            Rect::centered(40.0, 8.0),
            Rect::centered(40.0, 8.0).translate((12.0, -4.0)),
        ] {
            for step in 0..64 {
                let angle = TAU * f64::from(step) / 64.0;
                let direction = polar(1.0, angle);
                let ray = Line::ray_dir(direction);
                let rect = |distance| relative.translate(polar(distance, angle));

                let outside = rect(distance_outside(&relative, direction, &ray, 100.0));
                assert!((outside.min_radius() - 100.0).abs() < 1e-6);

                let inside = rect(distance_inside(&relative, direction, 100.0).unwrap());
                assert!((inside.max_radius() - 100.0).abs() < 1e-6);
            }
        }
        let wide = Rect::centered(40.0, 8.0);
        assert_eq!(distance_inside(&wide, polar(1.0, FRAC_PI_2), 20.0), None);
    }

    fn zone(side: Side) -> Zone {
        Zone {
            side,
            cost: 0.0,
            edge_radius: 100.0,
            sectors: Vec::new(),
            label_gap: 5.0,
            obstacle: None,
            ticks: Vec::new(),
        }
    }

    const SPACING: Spacing = Spacing {
        horizontal: 3.0,
        vertical: 1.0,
        line: 1.5,
    };

    fn specs(angles: impl IntoIterator<Item = f64>, width: f64) -> Vec<LabelSpec> {
        angles
            .into_iter()
            .enumerate()
            .map(|(source_index, angle)| LabelSpec {
                source_index,
                angle,
                outer_anchor: 100.0,
                inner_anchor: 100.0,
                width,
                height: 8.0,
            })
            .collect()
    }

    #[test]
    fn placement_starts_with_labels_that_are_far_apart() {
        let specs = specs([0.5, 0.1, 0.3, 0.2, 0.4], 10.0);
        assert_eq!(placement_order(&specs), [1, 0, 2, 3, 4]);
    }

    #[test]
    fn crowded_labels_stay_near_their_features() {
        let specs = specs((0..15).map(|step| f64::from(step) * 0.08), 16.0);
        let placed = place_labels(&specs, &[zone(Side::Outside)], SPACING, Effort::Full);
        for (label, spec) in placed.iter().zip(&specs) {
            let (x, y) = label.rect.center();
            let shift = (x.atan2(-y) - spec.angle).abs() * 105.0;
            assert!(shift < 2.0 * 9.0, "{label:?} moved by {shift}");
        }
    }

    fn is_bent(label: &ExternalLabel) -> bool {
        let [start, bend, end] = label.leader;
        let along = (bend.0 - start.0, bend.1 - start.1);
        let across = (end.0 - bend.0, end.1 - bend.1);
        (along.0 * across.1 - along.1 * across.0).abs() > 1e-9
    }

    /// Checks that a leader stays on the radius of its feature.
    fn assert_is_radial(label: &ExternalLabel, spec: &LabelSpec) {
        let direction = polar(1.0, spec.angle);
        for (x, y) in label.leader {
            let off_radius = (x * direction.1 - y * direction.0).abs();
            assert!(off_radius < 1e-9, "{label:?}");
        }
    }

    #[test]
    fn leaders_of_isolated_labels_are_short_and_radial() {
        for side in [Side::Outside, Side::Inside] {
            let specs = specs((0..16).map(|step| TAU * f64::from(step) / 16.0), 20.0);
            let placed = place_labels(&specs, &[zone(side)], SPACING, Effort::Full);
            assert_eq!(placed.len(), specs.len());
            for (label, spec) in placed.iter().zip(&specs) {
                assert_is_radial(label, spec);
                let (x, y) = label.leader[2];
                assert!((x.hypot(y) - 100.0).abs() < 6.0, "{label:?}");
            }
        }
    }

    #[test]
    fn most_crowded_leaders_follow_the_radius() {
        // Features at the top are closer together than their labels are wide. One
        // leader may bend to keep labels closer to the rings.
        let specs = specs((0..12).map(|step| (f64::from(step) - 5.5) * 0.08), 16.0);
        let placed = place_labels(&specs, &[zone(Side::Outside)], SPACING, Effort::Full);
        assert_eq!(placed.len(), specs.len());
        let bent = placed.iter().filter(|label| is_bent(label)).count();
        assert!(bent <= 1, "{placed:?}");
        assert_eq!(hidden_leaders(&placed), 0);
    }

    #[test]
    fn only_labels_over_a_sector_move_out() {
        let zone = Zone {
            sectors: vec![Sector {
                start: -0.1,
                sweep: 0.2,
                radius: 116.0,
            }],
            ..zone(Side::Outside)
        };
        let specs = specs([0.0, 1.0, 6.0], 20.0);
        let placed = place_labels(&specs, from_ref(&zone), SPACING, Effort::Full);
        // Distance between the rings, or the sector, and the bottom of each label.
        assert!((-placed[0].rect.bottom - 121.0).abs() < 1e-9);
        for label in &placed[1..] {
            let (x, y) = label.leader[2];
            assert!(x.hypot(y) < 108.0, "{label:?}");
        }
    }

    #[test]
    fn labels_of_features_that_stick_out_go_straight_out() {
        for side in [Side::Outside, Side::Inside] {
            let zone = Zone {
                sectors: vec![Sector {
                    start: 0.98,
                    sweep: 0.04,
                    radius: if side == Side::Outside { 116.0 } else { 84.0 },
                }],
                ..zone(side)
            };
            let mut specs = specs([1.0], 10.0);
            specs[0].outer_anchor = zone.sectors[0].radius;
            specs[0].inner_anchor = zone.sectors[0].radius;
            let placed = place_labels(&specs, from_ref(&zone), SPACING, Effort::Full);
            assert_is_radial(&placed[0], &specs[0]);
        }
    }

    #[test]
    fn sectors_overlap_ranges_across_the_origin() {
        let sector = Sector {
            start: TAU - 0.1,
            sweep: 0.3,
            radius: 1.0,
        };
        assert!(sector.overlaps((0.1, 0.15)));
        assert!(sector.overlaps((-0.3, -0.05)));
        assert!(sector.overlaps((-1.0, 1.0)));
        assert!(!sector.overlaps((0.25, 0.5)));
        assert!(!sector.overlaps((-0.5, -0.15)));
    }

    #[test]
    fn crowded_labels_share_levels_at_the_top() {
        // Stacking these labels in one column would take 12 levels.
        let specs = specs((0..12).map(|step| (f64::from(step) - 5.5) * 0.08), 20.0);
        let placed = place_labels(&specs, &[zone(Side::Outside)], SPACING, Effort::Full);
        let highest = placed
            .iter()
            .map(|label| -label.rect.top)
            .fold(0.0, f64::max);
        assert_eq!(placed.len(), 12);
        assert!(highest < 105.0 + 5.0 * 9.0, "labels reach {highest}");
    }

    #[test]
    fn leaders_of_uncrowded_labels_do_not_cross() {
        let mut random = Lcg(3);
        for trial in 0..200 {
            let mut specs = specs((0..20).map(|_| random.below(6283) as f64 / 1000.0), 10.0);
            for spec in &mut specs {
                spec.width += random.below(40) as f64;
            }
            let placed = place_labels(&specs, &[zone(Side::Outside)], SPACING, Effort::Full);
            for (index, a) in placed.iter().enumerate() {
                for b in &placed[index + 1..] {
                    assert!(
                        !segments_cross(a.bent_segment(), b.bent_segment()),
                        "trial {trial}"
                    );
                }
            }
        }
    }

    #[test]
    fn leaders_stay_visible_next_to_their_labels() {
        // Default spacing of circular maps.
        let spacing = Spacing {
            horizontal: 3.0,
            vertical: 3.0,
            line: 0.75,
        };
        let shortest = spacing.horizontal.min(spacing.vertical) - 2.0 * spacing.line;
        let mut hidden_parts = 0;
        for side in [Side::Outside, Side::Inside] {
            for start in 0..16 {
                let start = TAU * f64::from(start) / 16.0;
                let specs = specs((0..12).map(|step| start + f64::from(step) * 0.06), 16.0);
                let placed = place_labels(&specs, &[zone(side)], spacing, Effort::Full);
                assert!(!placed.is_empty());
                for label in &placed {
                    let (bend, end) = label.bent_segment();
                    let length = distance(bend, end);
                    let line = Line::segment(bend, end);
                    for other in &placed {
                        if other.source_index == label.source_index
                            || other.rect.clip(&line).is_none()
                        {
                            continue;
                        }
                        let padded = other.rect.inflate(spacing.line, spacing.line);
                        let (_, hidden_end) = padded.clip(&line).unwrap();
                        let visible = (1.0 - hidden_end) * length;
                        assert!(visible >= shortest - 1e-6, "{label:?} shows {visible}");
                        hidden_parts += 1;
                    }
                }
            }
        }
        assert!(hidden_parts > 0);
    }

    fn hidden_leaders(placed: &[ExternalLabel]) -> usize {
        let is_hidden = |label: &&ExternalLabel| {
            let (bend, end) = label.bent_segment();
            let line = Line::segment(bend, end);
            placed.iter().any(|other| other.rect.clip(&line).is_some())
        };
        placed.iter().filter(is_hidden).count()
    }

    #[test]
    fn neighboring_labels_hide_few_leaders() {
        // Groups of short genes: tRNA genes of the human mitochondrial genome, and
        // vapB and vapC of the F plasmid. Outside, hiding one leader of the tRNA genes
        // is cheaper than bending another one far to the side.
        let trna: &[f64] = &[122.1, 123.7, 125.9, 127.3];
        let vap: &[f64] = &[64.3, 65.3];
        for (side, groups) in [
            (Side::Outside, [(trna, 21.0, 1), (vap, 16.0, 0)]),
            (Side::Inside, [(trna, 21.0, 0), (vap, 16.0, 0)]),
        ] {
            for (angles, width, most_hidden) in groups {
                let specs = specs(angles.iter().map(|angle| angle.to_radians()), width);
                let placed = place_labels(&specs, &[zone(side)], SPACING, Effort::Full);
                assert_eq!(placed.len(), specs.len());
                assert!(
                    hidden_leaders(&placed) <= most_hidden,
                    "{side:?} {angles:?}"
                );
            }
        }
    }

    #[test]
    fn labels_avoid_ticks_on_both_sides() {
        for side in [Side::Outside, Side::Inside] {
            // One tick lies where the label would be, and the others are far away.
            let radius = 100.0 + side.sign() * 12.0;
            let ticks: Vec<_> = [1.0, 2.0, 5.0]
                .map(|angle| Rect::centered(16.0, 8.0).translate(polar(radius, angle)))
                .into();
            let zone = Zone {
                ticks: ticks.clone(),
                ..zone(side)
            };
            let specs = specs([1.0, 4.0], 20.0);
            let placed = place_labels(&specs, &[zone], SPACING, Effort::Full);
            assert_eq!(placed.len(), 2);
            for label in &placed {
                assert!(ticks.iter().all(|tick| !tick.intersects(&label.rect)));
            }
            // Ticks elsewhere do not push a label away from its feature.
            let (x, y) = placed[1].leader[2];
            assert!((x.hypot(y) - 100.0).abs() < 6.0, "{placed:?}");
        }
    }

    #[test]
    fn crowded_labels_hide_few_leaders() {
        let mut random = Lcg(11);
        let (mut hidden, mut total) = (0, 0);
        for _ in 0..60 {
            let start = random.below(6283) as f64 / 1000.0;
            let count = 3 + random.below(4);
            let angles = (0..count).map(|step| start + 0.03 * step as f64);
            let specs = specs(angles, 20.0);
            let placed = place_labels(&specs, &[zone(Side::Outside)], SPACING, Effort::Full);
            hidden += hidden_leaders(&placed);
            total += placed.len();
        }
        assert!(
            hidden * 20 <= total,
            "{hidden} of {total} leaders are hidden"
        );
    }

    #[test]
    fn labels_with_close_neighbors_on_both_sides_are_flanked() {
        let flanked_at = |radius: f64, angles: &[f64]| {
            flanked_labels(&specs(angles.iter().copied(), 20.0), radius, SPACING)
        };
        let flanked = |angles: &[f64]| flanked_at(105.0, angles);
        // The second group wraps around the start of the circle.
        assert_eq!(flanked(&[1.0, 1.05, 1.1, 3.0]), [false, true, false, false]);
        assert_eq!(flanked(&[0.0, 0.1, TAU - 0.1]), [true, false, false]);
        assert_eq!(flanked(&[1.0]), [false]);
        assert_eq!(flanked(&[1.0, 1.05]), [false, false]);
        // The same features are closer together inside the rings.
        let angles = [1.4, 1.55, 1.7];
        assert_eq!(flanked_at(105.0, &angles), [false; 3]);
        assert_eq!(flanked_at(60.0, &angles), [false, true, false]);
    }

    #[test]
    fn flanked_leaders_rarely_bend() {
        let mut random = Lcg(5);
        let (mut bent, mut total) = (0, 0);
        for _ in 0..60 {
            let start = random.below(6283) as f64 / 1000.0;
            let specs = specs((0..5).map(|step| start + 0.1 * f64::from(step)), 20.0);
            let placed = place_labels(&specs, &[zone(Side::Outside)], SPACING, Effort::Full);
            bent += placed[1..4].iter().filter(|label| is_bent(label)).count();
            total += 3;
        }
        assert!(bent * 20 <= total, "{bent} of {total} flanked leaders bend");
    }

    #[test]
    fn labels_that_do_not_fit_are_left_out() {
        let specs = specs([0.0, 1.0], 220.0);
        let placed = place_labels(&specs, &[zone(Side::Inside)], SPACING, Effort::Full);
        assert!(placed.is_empty());
    }

    #[test]
    fn inside_labels_keep_the_gap_to_the_rings() {
        let mut random = Lcg(8);
        for trial in 0..400 {
            let zone = Zone {
                edge_radius: 45.0,
                label_gap: [0.0, 9.0][trial % 2],
                ..zone(Side::Inside)
            };
            let mut specs = specs((0..8).map(|_| random.below(6283) as f64 / 1000.0), 10.0);
            for spec in &mut specs {
                spec.inner_anchor = 45.0;
                spec.width += random.below(55) as f64;
            }
            let placed = place_labels(&specs, from_ref(&zone), SPACING, Effort::Full);
            for label in &placed {
                assert!(
                    label.rect.max_radius() <= 45.0 - zone.label_gap + 1e-5,
                    "{label:?}"
                );
            }
        }
    }

    #[test]
    fn inside_labels_avoid_the_obstacle() {
        let obstacle = Rect::centered(120.0, 120.0);
        let zone = Zone {
            obstacle: Some(obstacle),
            ..zone(Side::Inside)
        };
        let specs = specs((0..30).map(|step| f64::from(step) * 0.05), 15.0);
        let placed = place_labels(&specs, &[zone], SPACING, Effort::Full);
        assert!((1..30).contains(&placed.len()));
        assert!(placed.iter().all(|label| !label.rect.intersects(&obstacle)));
    }
}

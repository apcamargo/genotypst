//! External labels of linear maps: packing, vertical geometry, and leader
//! routing.
//!
//! Labels are stacked in levels above the tracks. Callers mirror the result to
//! draw them below.

use crate::intervals::{EPSILON_PT, visible_intervals};
use std::collections::BTreeSet;

/// Largest extra lift, in levels, that aligns a label with others in the same row.
const MAX_ALIGNMENT_LIFT: f64 = 0.2;

/// Smallest difference between the widths of labels that affects their order.
const PACKING_SPAN_STEP_PT: f64 = 1e-6;

/// Spacing and horizontal geometry of a block of labels.
#[derive(Debug, Clone)]
pub(crate) struct LayoutRequest {
    pub(crate) label_height_pt: f64,
    pub(crate) label_horizontal_gap_pt: f64,
    pub(crate) label_vertical_gap_pt: f64,
    pub(crate) label_line_distance_pt: f64,
    /// Gap between the lowest label level and the main track.
    pub(crate) label_track_gap_pt: f64,
    pub(crate) labels: Vec<MeasuredLabel>,
}

/// Horizontal geometry of a label and depth of its leader.
#[derive(Debug, Clone)]
pub(crate) struct MeasuredLabel {
    pub(crate) left_pt: f64,
    pub(crate) right_pt: f64,
    pub(crate) dodge_left_pt: f64,
    pub(crate) dodge_right_pt: f64,
    pub(crate) gene_center_pt: f64,
    /// Distance from the start of the main track to the end of the leader.
    /// Negative when the leader ends before the track.
    pub(crate) leader_depth_pt: f64,
    /// How far features on additional tracks rise above the main track where the
    /// label lies.
    pub(crate) base_height_pt: f64,
}

impl MeasuredLabel {
    fn center_pt(&self) -> f64 {
        (self.left_pt + self.right_pt) / 2.0
    }
}

/// Vertical layout of a block of labels, measured from its top.
#[derive(Debug, Clone)]
pub(crate) struct LayoutResponse {
    pub(crate) level_block_height_pt: f64,
    pub(crate) labels: Vec<PositionedLabel>,
}

#[derive(Debug, Clone)]
pub(crate) struct PositionedLabel {
    pub(crate) source_index: usize,
    pub(crate) top_pt: f64,
    pub(crate) underline_y_pt: f64,
    /// Top and length of the visible parts of the leader.
    pub(crate) leader_segments: Vec<(f64, f64)>,
}

/// Label carried through both sort phases.
#[derive(Debug, Clone)]
struct WorkingLabel<'a> {
    source_index: usize,
    measured: &'a MeasuredLabel,
    level: usize,
}

/// Per-level state: intervals sorted by left edge for efficient overlap checks.
struct LevelState {
    height_pt: f64,
    intervals: Vec<(f64, f64)>,
}

#[derive(Debug, Clone, Copy)]
struct RoutingLabel {
    level: usize,
    hit_left_pt: f64,
    hit_right_pt: f64,
    query_x_pt: f64,
    line_top_pt: f64,
    line_bottom_pt: f64,
}

/// Variant ordering is significant: the sweep-line algorithm sorts events by
/// `(x_pt, kind, label_index)`, and correctness requires `Start < Query < End`
/// so that at equal x-positions, insertions are processed before queries,
/// and queries before removals.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum EventKind {
    Start,
    Query,
    End,
}

#[derive(Debug, Clone, Copy)]
struct SweepEvent {
    x_pt: f64,
    kind: EventKind,
    label_index: usize,
}

#[derive(Debug, Clone, Copy)]
struct LevelGeometry {
    raw_top_pt: f64,
    raw_bottom_pt: f64,
    block_top_pt: f64,
    block_bottom_pt: f64,
}

#[derive(Debug, Clone, Copy)]
struct LayoutGeometry {
    level_block_height_pt: f64,
    track_top_pt: f64,
    label_height_pt: f64,
    label_line_clearance_pt: f64,
    underline_offset_pt: f64,
}

fn build_working_labels(request: &LayoutRequest) -> Vec<WorkingLabel<'_>> {
    request
        .labels
        .iter()
        .enumerate()
        .map(|(source_index, measured)| WorkingLabel {
            source_index,
            measured,
            level: 0,
        })
        .collect()
}

fn sort_for_packing(labels: &mut [WorkingLabel<'_>]) {
    // Labels of equal width can differ by rounding noise, which must not decide
    // their order.
    let rounded_span = |label: &MeasuredLabel| {
        ((label.dodge_right_pt - label.dodge_left_pt) / PACKING_SPAN_STEP_PT).round()
    };
    labels.sort_unstable_by(|a, b| {
        rounded_span(b.measured)
            .total_cmp(&rounded_span(a.measured))
            .then_with(|| a.measured.center_pt().total_cmp(&b.measured.center_pt()))
            .then_with(|| a.source_index.cmp(&b.source_index))
    });
}

/// Checks whether a candidate interval fits in a level without overlapping any
/// existing interval under the given spacing.
///
/// Only the immediate predecessor and successor can conflict, because existing
/// intervals are pairwise non-overlapping under the same non-negative spacing.
fn fits_in_level(intervals: &[(f64, f64)], left: f64, right: f64, spacing: f64) -> bool {
    let pos = intervals.partition_point(|&(l, _)| l < left);
    if pos < intervals.len() {
        let (succ_l, _) = intervals[pos];
        if right > succ_l - spacing {
            return false;
        }
    }
    if pos > 0 {
        let (_, pred_r) = intervals[pos - 1];
        if left < pred_r + spacing {
            return false;
        }
    }
    true
}

/// Returns the lowest height at which a label clears the features below it.
///
/// Labels line up with the levels that start at the main track if that lifts them
/// only a little. Otherwise, they keep the usual gap to the features.
fn lowest_height(base_pt: f64, step_pt: f64) -> f64 {
    if base_pt <= 0.0 {
        return 0.0;
    }
    let aligned_pt = (base_pt / step_pt - EPSILON_PT).ceil() * step_pt;
    if aligned_pt - base_pt <= step_pt * MAX_ALIGNMENT_LIFT {
        aligned_pt
    } else {
        base_pt
    }
}

/// Assigns each working label to a level using first-fit packing, and returns the
/// height of each level above the main track, in ascending order.
///
/// Labels must be sorted with `sort_for_packing` before calling this function.
/// Each one takes the lowest free height above the features below it. Levels are
/// `step_pt` apart, except where features on additional tracks shift them.
fn assign_levels(labels: &mut [WorkingLabel<'_>], spacing: f64, step_pt: f64) -> Vec<f64> {
    let mut levels: Vec<LevelState> = Vec::with_capacity(8);
    let mut heights = Vec::with_capacity(labels.len());

    for label in labels.iter() {
        let left = label.measured.dodge_left_pt;
        let right = label.measured.dodge_right_pt;

        let mut height_pt = lowest_height(label.measured.base_height_pt, step_pt);
        for level in &levels {
            if level.height_pt >= height_pt + step_pt - EPSILON_PT {
                break;
            }
            let is_below = level.height_pt + step_pt <= height_pt + EPSILON_PT;
            if !is_below && !fits_in_level(&level.intervals, left, right, spacing) {
                height_pt = level.height_pt + step_pt;
            }
        }
        heights.push(height_pt);

        let index = levels.partition_point(|level| level.height_pt < height_pt - EPSILON_PT);
        let is_new = levels
            .get(index)
            .is_none_or(|level| level.height_pt > height_pt + EPSILON_PT);
        if is_new {
            let intervals = Vec::new();
            levels.insert(
                index,
                LevelState {
                    height_pt,
                    intervals,
                },
            );
        }
        let intervals = &mut levels[index].intervals;
        let position = intervals.partition_point(|&(l, _)| l < left);
        intervals.insert(position, (left, right));
    }

    for (label, height_pt) in labels.iter_mut().zip(heights) {
        label.level = levels.partition_point(|level| level.height_pt < height_pt - EPSILON_PT);
    }
    levels.into_iter().map(|level| level.height_pt).collect()
}

fn layout_geometry(request: &LayoutRequest, highest_level_pt: f64) -> LayoutGeometry {
    let label_height_pt = request.label_height_pt;
    let level_block_height_pt = highest_level_pt + label_height_pt;

    LayoutGeometry {
        level_block_height_pt,
        track_top_pt: level_block_height_pt + request.label_track_gap_pt,
        label_height_pt,
        label_line_clearance_pt: label_height_pt * 0.25,
        underline_offset_pt: label_height_pt * 0.14,
    }
}

fn precompute_level_geometries(layout: &LayoutGeometry, heights: &[f64]) -> Vec<LevelGeometry> {
    let base_top_pt = layout.level_block_height_pt - layout.label_height_pt;
    heights
        .iter()
        .map(|height_pt| {
            let top_pt = base_top_pt - height_pt;
            let bottom_pt = top_pt + layout.label_height_pt;
            LevelGeometry {
                raw_top_pt: top_pt,
                raw_bottom_pt: bottom_pt,
                block_top_pt: top_pt - layout.label_line_clearance_pt,
                block_bottom_pt: bottom_pt + layout.label_line_clearance_pt,
            }
        })
        .collect()
}

pub(crate) fn compute_layout(request: &LayoutRequest) -> LayoutResponse {
    if request.labels.is_empty() {
        return LayoutResponse {
            level_block_height_pt: 0.0,
            labels: Vec::new(),
        };
    }

    let mut working = build_working_labels(request);

    sort_for_packing(&mut working);

    let step_pt = request.label_height_pt + request.label_vertical_gap_pt;
    let heights = assign_levels(&mut working, request.label_horizontal_gap_pt, step_pt);

    // Labels with the same center stay in packing order.
    working.sort_by(|a, b| a.measured.center_pt().total_cmp(&b.measured.center_pt()));

    let highest_level_pt = heights.last().copied().unwrap_or(0.0);
    let layout = layout_geometry(request, highest_level_pt);
    let level_geometries = precompute_level_geometries(&layout, &heights);

    let mut routing_labels = Vec::with_capacity(working.len());
    for wl in &working {
        let geometry = level_geometries[wl.level];
        routing_labels.push(RoutingLabel {
            level: wl.level,
            hit_left_pt: wl.measured.left_pt - request.label_line_distance_pt,
            hit_right_pt: wl.measured.right_pt + request.label_line_distance_pt,
            query_x_pt: wl.measured.gene_center_pt,
            line_top_pt: geometry.raw_bottom_pt + layout.underline_offset_pt,
            line_bottom_pt: layout.track_top_pt + wl.measured.leader_depth_pt,
        });
    }

    let leader_segments = compute_leader_segments(&routing_labels, &level_geometries);

    let labels = working
        .iter()
        .zip(&routing_labels)
        .zip(leader_segments)
        .map(|((wl, routing), leader_segments)| PositionedLabel {
            source_index: wl.source_index,
            top_pt: level_geometries[wl.level].raw_top_pt,
            underline_y_pt: routing.line_top_pt,
            leader_segments,
        })
        .collect();

    LayoutResponse {
        level_block_height_pt: layout.level_block_height_pt,
        labels,
    }
}

fn visible_segments_for_levels(
    label_level: usize,
    line_top_pt: f64,
    line_bottom_pt: f64,
    active_levels: &BTreeSet<usize>,
    level_geometries: &[LevelGeometry],
) -> Vec<(f64, f64)> {
    let blocked_intervals = active_levels
        .range(..label_level)
        .rev()
        .filter_map(|level| {
            let geometry = level_geometries[*level];
            // Levels whose clearance alone reaches the leader do not hide it.
            let is_crossed = geometry.raw_bottom_pt + EPSILON_PT >= line_top_pt
                && geometry.raw_top_pt <= line_bottom_pt + EPSILON_PT;
            let start_pt = geometry.block_top_pt.max(line_top_pt);
            let end_pt = geometry.block_bottom_pt.min(line_bottom_pt);
            (is_crossed && end_pt > start_pt + EPSILON_PT).then_some((start_pt, end_pt))
        });

    visible_intervals(line_top_pt, line_bottom_pt, blocked_intervals)
        .into_iter()
        .map(|(start_pt, end_pt)| (start_pt, end_pt - start_pt))
        .collect()
}

// Sweep across precomputed label hit intervals and scan the exact active lower
// levels for each leader query.
fn compute_leader_segments(
    labels: &[RoutingLabel],
    level_geometries: &[LevelGeometry],
) -> Vec<Vec<(f64, f64)>> {
    let mut events = Vec::with_capacity(labels.len() * 3);
    for (label_index, label) in labels.iter().enumerate() {
        events.push(SweepEvent {
            x_pt: label.hit_left_pt,
            kind: EventKind::Start,
            label_index,
        });
        events.push(SweepEvent {
            x_pt: label.query_x_pt,
            kind: EventKind::Query,
            label_index,
        });
        events.push(SweepEvent {
            x_pt: label.hit_right_pt,
            kind: EventKind::End,
            label_index,
        });
    }

    events.sort_unstable_by(|a, b| {
        a.x_pt
            .total_cmp(&b.x_pt)
            .then_with(|| a.kind.cmp(&b.kind))
            .then_with(|| a.label_index.cmp(&b.label_index))
    });

    let mut segments_by_label = vec![Vec::new(); labels.len()];
    let mut active_counts = vec![0usize; level_geometries.len()];
    let mut active_levels = BTreeSet::<usize>::new();
    for event in events {
        match event.kind {
            EventKind::Start => {
                let level = labels[event.label_index].level;
                if active_counts[level] == 0 {
                    active_levels.insert(level);
                }
                active_counts[level] += 1;
            }
            EventKind::Query => {
                let label = labels[event.label_index];
                segments_by_label[event.label_index] = visible_segments_for_levels(
                    label.level,
                    label.line_top_pt,
                    label.line_bottom_pt,
                    &active_levels,
                    level_geometries,
                );
            }
            EventKind::End => {
                let level = labels[event.label_index].level;
                active_counts[level] -= 1;
                if active_counts[level] == 0 {
                    active_levels.remove(&level);
                }
            }
        }
    }

    segments_by_label
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::Lcg;

    const LABEL_HEIGHT_PT: f64 = 10.0;
    const LABEL_TRACK_GAP_PT: f64 = 6.0;
    const LABEL_LEADER_OFFSET_PT: f64 = 4.0;
    const LABEL_LINE_DISTANCE_PT: f64 = 1.0;
    const UNDERLINE_OFFSET_PT: f64 = LABEL_HEIGHT_PT * 0.14;
    const CLEARANCE_PT: f64 = LABEL_HEIGHT_PT * 0.25;

    fn assert_close(left: f64, right: f64) {
        assert!(
            (left - right).abs() < 1e-6,
            "expected {left} to be close to {right}"
        );
    }

    fn assert_segments(actual: &[(f64, f64)], expected: &[(f64, f64)]) {
        assert_eq!(actual.len(), expected.len());
        for (actual, expected) in actual.iter().zip(expected) {
            assert_close(actual.0, expected.0);
            assert_close(actual.1, expected.1);
        }
    }

    fn level_block_height(level_count: usize, label_vertical_gap_pt: f64) -> f64 {
        level_count as f64 * LABEL_HEIGHT_PT
            + (level_count.saturating_sub(1)) as f64 * label_vertical_gap_pt
    }

    /// Routes the leaders of labels given as their level, left and right edges, and
    /// leader position.
    fn route(
        level_count: usize,
        label_vertical_gap_pt: f64,
        line_bottom_pt: f64,
        labels: &[(usize, f64, f64, f64)],
    ) -> Vec<Vec<(f64, f64)>> {
        let level_base_top_pt =
            level_block_height(level_count, label_vertical_gap_pt) - LABEL_HEIGHT_PT;
        let level_geometries: Vec<_> = (0..level_count)
            .map(|level| {
                let top_pt =
                    level_base_top_pt - level as f64 * (LABEL_HEIGHT_PT + label_vertical_gap_pt);
                let bottom_pt = top_pt + LABEL_HEIGHT_PT;
                LevelGeometry {
                    raw_top_pt: top_pt,
                    raw_bottom_pt: bottom_pt,
                    block_top_pt: top_pt - CLEARANCE_PT,
                    block_bottom_pt: bottom_pt + CLEARANCE_PT,
                }
            })
            .collect();
        let routing_labels: Vec<_> = labels
            .iter()
            .map(|&(level, left_pt, right_pt, query_x_pt)| RoutingLabel {
                level,
                hit_left_pt: left_pt - LABEL_LINE_DISTANCE_PT,
                hit_right_pt: right_pt + LABEL_LINE_DISTANCE_PT,
                query_x_pt,
                line_top_pt: level_geometries[level].raw_bottom_pt + UNDERLINE_OFFSET_PT,
                line_bottom_pt,
            })
            .collect();
        compute_leader_segments(&routing_labels, &level_geometries)
    }

    fn routed_segments(
        level_count: usize,
        label_vertical_gap_pt: f64,
        labels: &[(usize, f64, f64, f64)],
    ) -> Vec<Vec<(f64, f64)>> {
        let line_bottom_pt = level_block_height(level_count, label_vertical_gap_pt)
            + LABEL_TRACK_GAP_PT
            - LABEL_LEADER_OFFSET_PT;
        route(level_count, label_vertical_gap_pt, line_bottom_pt, labels)
    }

    #[test]
    fn lower_level_blocker_splits_visible_leader_segments() {
        let segments = routed_segments(2, 4.0, &[(0, 20.0, 40.0, 30.0), (1, 24.0, 44.0, 30.0)]);

        assert_segments(&segments[1], &[(11.4, 0.1)]);
    }

    #[test]
    fn non_blocking_lower_level_keeps_full_leader() {
        let segments = routed_segments(2, 4.0, &[(0, 0.0, 8.0, 4.0), (1, 10.0, 28.0, 34.0)]);

        assert_segments(&segments[1], &[(11.4, 14.6)]);
    }

    #[test]
    fn clearance_only_overlap_keeps_full_leader() {
        let labels = [(0, 20.0, 40.0, 30.0), (1, 24.0, 44.0, 30.0)];
        let segments = route(2, 4.0, level_block_height(2, 4.0) + 1.0 - 12.0, &labels);

        assert_segments(&segments[1], &[(11.4, 1.6)]);
    }

    #[test]
    fn blocker_starting_at_query_x_is_active_for_routing() {
        let segments = routed_segments(2, 4.0, &[(0, 11.0, 31.0, 21.0), (1, 0.0, 20.0, 10.0)]);

        assert_segments(&segments[1], &[(11.4, 0.1)]);
    }

    #[test]
    fn same_level_multiplicity_keeps_blocker_active_until_last_label_ends() {
        let segments = routed_segments(
            2,
            4.0,
            &[
                (0, 0.0, 9.0, 4.0),
                (0, 0.0, 20.0, 10.0),
                (1, 20.0, 40.0, 10.5),
            ],
        );

        assert_segments(&segments[2], &[(11.4, 0.1)]);
    }

    #[test]
    fn multiple_active_levels_merge_when_clearance_overlaps() {
        let segments = routed_segments(
            3,
            1.0,
            &[
                (0, 20.0, 40.0, 30.0),
                (1, 20.0, 40.0, 30.0),
                (2, 20.0, 40.0, 30.0),
            ],
        );

        assert!(segments[2].is_empty());
    }

    /// Reference packer that checks every label of every level. It is meant to be
    /// obviously correct, not fast.
    fn reference_assign_levels(labels: &mut [WorkingLabel<'_>], spacing: f64) -> usize {
        let mut level_intervals: Vec<Vec<(f64, f64)>> = Vec::new();

        for label in labels.iter_mut() {
            let left = label.measured.dodge_left_pt;
            let right = label.measured.dodge_right_pt;
            let mut assigned_level = None;

            for (idx, intervals) in level_intervals.iter_mut().enumerate() {
                let overlaps = intervals
                    .iter()
                    .any(|&(il, ir)| left < ir + spacing && right > il - spacing);
                if !overlaps {
                    assigned_level = Some(idx);
                    intervals.push((left, right));
                    break;
                }
            }

            if assigned_level.is_none() {
                assigned_level = Some(level_intervals.len());
                level_intervals.push(vec![(left, right)]);
            }
            label.level = assigned_level.unwrap();
        }

        level_intervals.len()
    }

    fn simple_measured_label(
        center_pt: f64,
        half_width_pt: f64,
        gene_center_pt: f64,
    ) -> MeasuredLabel {
        measured_label(
            center_pt - half_width_pt,
            center_pt + half_width_pt,
            gene_center_pt,
        )
    }

    fn measured_label(left_pt: f64, right_pt: f64, gene_center_pt: f64) -> MeasuredLabel {
        MeasuredLabel {
            left_pt,
            right_pt,
            dodge_left_pt: left_pt,
            dodge_right_pt: right_pt,
            gene_center_pt,
            leader_depth_pt: -LABEL_LEADER_OFFSET_PT,
            base_height_pt: 0.0,
        }
    }

    fn assert_layout_matches_reference_levels(request: &LayoutRequest) {
        let mut working = build_working_labels(request);
        sort_for_packing(&mut working);
        let level_count = reference_assign_levels(&mut working, request.label_horizontal_gap_pt);
        working.sort_by(|a, b| a.measured.center_pt().total_cmp(&b.measured.center_pt()));

        let step_pt = request.label_height_pt + request.label_vertical_gap_pt;
        let highest_level_pt = level_count.saturating_sub(1) as f64 * step_pt;
        let layout = layout_geometry(request, highest_level_pt);
        let response = compute_layout(request);
        assert_close(response.level_block_height_pt, layout.level_block_height_pt);
        assert_eq!(response.labels.len(), working.len());

        for (actual, expected) in response.labels.iter().zip(&working) {
            let top_pt = highest_level_pt - expected.level as f64 * step_pt;
            let underline_y_pt = top_pt + layout.label_height_pt + layout.underline_offset_pt;
            assert_eq!(actual.source_index, expected.source_index);
            assert_close(actual.top_pt, top_pt);
            assert_close(actual.underline_y_pt, underline_y_pt);
        }
    }

    #[test]
    fn layout_matches_reference_equal_spans() {
        let labels: Vec<MeasuredLabel> = (0..10)
            .map(|i| simple_measured_label(15.0 + i as f64 * 8.0, 10.0, 15.0 + i as f64 * 8.0))
            .collect();
        let request = LayoutRequest {
            label_height_pt: LABEL_HEIGHT_PT,
            label_horizontal_gap_pt: 1.0,
            label_vertical_gap_pt: 4.0,
            label_line_distance_pt: LABEL_LINE_DISTANCE_PT,
            label_track_gap_pt: LABEL_TRACK_GAP_PT,
            labels,
        };
        assert_layout_matches_reference_levels(&request);
    }

    #[test]
    fn layout_matches_reference_just_touching() {
        let spacing = 1.0;
        let labels = vec![
            simple_measured_label(15.0, 10.0, 15.0),
            simple_measured_label(36.0, 10.0, 36.0),
        ];
        let request = LayoutRequest {
            label_height_pt: LABEL_HEIGHT_PT,
            label_horizontal_gap_pt: spacing,
            label_vertical_gap_pt: 4.0,
            label_line_distance_pt: LABEL_LINE_DISTANCE_PT,
            label_track_gap_pt: LABEL_TRACK_GAP_PT,
            labels,
        };
        assert_layout_matches_reference_levels(&request);
    }

    #[test]
    fn layout_preserves_source_order_for_equal_packing_and_center() {
        let request = LayoutRequest {
            label_height_pt: LABEL_HEIGHT_PT,
            label_horizontal_gap_pt: 1.0,
            label_vertical_gap_pt: 4.0,
            label_line_distance_pt: LABEL_LINE_DISTANCE_PT,
            label_track_gap_pt: LABEL_TRACK_GAP_PT,
            labels: vec![
                measured_label(0.0, 20.0, 10.0),
                measured_label(0.0, 20.0, 10.0),
            ],
        };
        let response = compute_layout(&request);
        let source_order: Vec<usize> = response
            .labels
            .iter()
            .map(|label| label.source_index)
            .collect();

        assert_eq!(source_order, vec![0, 1]);
    }

    #[test]
    fn layout_differential_randomized() {
        let mut random = Lcg(13);
        let mut next = || random.below(1_000_000) as f64 / 1e6;

        for _ in 0..200 {
            let n = 2 + (next() * 30.0) as usize;
            let label_height = 8.0 + next() * 6.0;
            let h_gap = next() * 2.0;
            let v_gap = 1.0 + next() * 5.0;
            let line_dist = 0.5 + next() * 1.5;
            let track_gap = 3.0 + next() * 5.0;

            let labels: Vec<MeasuredLabel> = (0..n)
                .map(|_| {
                    let center = next() * 300.0;
                    let half_width = 3.0 + next() * 25.0;
                    let gene_center = center + (next() - 0.5) * 10.0;
                    simple_measured_label(center, half_width, gene_center)
                })
                .collect();

            let request = LayoutRequest {
                label_height_pt: label_height,
                label_horizontal_gap_pt: h_gap,
                label_vertical_gap_pt: v_gap,
                label_line_distance_pt: line_dist,
                label_track_gap_pt: track_gap,
                labels,
            };

            assert_layout_matches_reference_levels(&request);
        }
    }

    #[test]
    fn rounding_noise_does_not_change_the_order() {
        let labels = vec![
            measured_label(0.0, 20.0, 10.0),
            measured_label(2.0, 22.0 + 1e-12, 12.0),
        ];
        let response = compute_layout(&LayoutRequest {
            label_height_pt: LABEL_HEIGHT_PT,
            label_horizontal_gap_pt: 1.0,
            label_vertical_gap_pt: 4.0,
            label_line_distance_pt: LABEL_LINE_DISTANCE_PT,
            label_track_gap_pt: LABEL_TRACK_GAP_PT,
            labels,
        });
        assert!(response.labels[0].top_pt > response.labels[1].top_pt);
    }

    #[test]
    fn features_below_a_label_only_lift_that_label() {
        let heights = |base_height_pt: f64| {
            let mut lifted = simple_measured_label(50.0, 10.0, 50.0);
            lifted.base_height_pt = base_height_pt;
            let labels = vec![
                simple_measured_label(10.0, 10.0, 10.0),
                lifted,
                simple_measured_label(52.0, 9.0, 52.0),
                simple_measured_label(90.0, 10.0, 90.0),
            ];
            let response = compute_layout(&LayoutRequest {
                label_height_pt: LABEL_HEIGHT_PT,
                label_horizontal_gap_pt: 1.0,
                label_vertical_gap_pt: 4.0,
                label_line_distance_pt: LABEL_LINE_DISTANCE_PT,
                label_track_gap_pt: LABEL_TRACK_GAP_PT,
                labels,
            });
            let bottom = response.level_block_height_pt - LABEL_HEIGHT_PT;
            response
                .labels
                .iter()
                .map(|label| bottom - label.top_pt)
                .collect::<Vec<_>>()
        };
        // Levels are 14 pt apart. The third label overlaps the second one.
        assert_eq!(heights(0.0), [0.0, 0.0, 14.0, 0.0]);
        // A small extra lift aligns the label with a level, and the freed level is
        // used by the other one.
        assert_eq!(heights(12.0), [0.0, 14.0, 0.0, 0.0]);
        // Otherwise, the label stays next to the feature. Overlapping labels are
        // still a level apart.
        assert_eq!(heights(16.0), [0.0, 16.0, 0.0, 0.0]);
        assert_eq!(heights(4.0), [0.0, 4.0, 18.0, 0.0]);
    }

    #[test]
    fn leaders_reach_the_depth_of_their_gene() {
        let mut deep = simple_measured_label(50.0, 10.0, 50.0);
        deep.leader_depth_pt = 16.0;
        let response = compute_layout(&LayoutRequest {
            label_height_pt: LABEL_HEIGHT_PT,
            label_horizontal_gap_pt: 1.0,
            label_vertical_gap_pt: 4.0,
            label_line_distance_pt: LABEL_LINE_DISTANCE_PT,
            label_track_gap_pt: LABEL_TRACK_GAP_PT,
            labels: vec![simple_measured_label(15.0, 10.0, 15.0), deep],
        });
        let ends: Vec<f64> = response
            .labels
            .iter()
            .map(|label| &label.leader_segments[0])
            .map(|(top_pt, length_pt)| top_pt + length_pt)
            .collect();
        assert_close(ends[0], 12.0);
        assert_close(ends[1], 32.0);
    }
}

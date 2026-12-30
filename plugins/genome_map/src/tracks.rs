//! Assignment of genome map features to stacked tracks.
//!
//! Linear maps stack tracks from top to bottom, and circular maps from the
//! outermost ring to the innermost one.

use crate::feature::{Feature, GenomicSpan, Strand};
use serde::Deserialize;

/// Extra room given to the overlap limit so exact ratios are not rejected.
const OVERLAP_EPSILON_BP: f64 = 1e-6;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub(crate) enum TrackLayout {
    /// Every feature starts on one shared track.
    Middle,
    /// Forward and reverse features have their own tracks.
    SeparateStrands,
}

#[derive(Debug, Clone, Copy, Deserialize)]
pub(crate) struct TrackOptions {
    pub(crate) layout: TrackLayout,
    pub(crate) resolve_overlaps: bool,
    /// Largest overlap allowed on one track, as a fraction of the shorter feature.
    pub(crate) max_overlap: f64,
    pub(crate) gap_pt: f64,
}

/// Direction from a track toward the first or the last track of the stack.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum StackEdge {
    First,
    Last,
}

/// Features that share positions with another one.
#[derive(Debug, Clone, Copy)]
struct Overlap {
    feature: usize,
    length: u64,
}

/// Tracks of a map, numbered from the first one of the stack.
pub(crate) struct TrackStack {
    layout: TrackLayout,
    gap_pt: f64,
    feature_height_pt: f64,
    length: u64,
    spans: Vec<GenomicSpan>,
    /// Lane of each track, in descending order.
    lanes: Vec<i32>,
    /// Track of each feature.
    tracks: Vec<usize>,
    /// Features that overlap each feature, on any track.
    overlaps: Vec<Vec<Overlap>>,
}

impl TrackStack {
    /// Assigns features to tracks.
    ///
    /// `length` is the length of a circular molecule. On linear maps, it is any
    /// position that no feature exceeds.
    pub(crate) fn new(
        features: &[Feature],
        length: u64,
        options: TrackOptions,
        feature_height_pt: f64,
    ) -> Self {
        let spans: Vec<_> = features.iter().map(Feature::span).collect();
        let overlaps = find_overlaps(&spans, length);
        let feature_lanes = assign_lanes(features, &overlaps, options);

        let mut lanes = feature_lanes.clone();
        lanes.sort_unstable_by(|a, b| b.cmp(a));
        lanes.dedup();
        let tracks = feature_lanes
            .iter()
            .map(|lane| lanes.partition_point(|other| other > lane))
            .collect();

        Self {
            layout: options.layout,
            gap_pt: options.gap_pt,
            feature_height_pt,
            length,
            spans,
            lanes,
            tracks,
            overlaps,
        }
    }

    /// Returns the distance from the start of the stack to the track that holds
    /// a feature.
    pub(crate) fn feature_offset(&self, feature: usize) -> f64 {
        self.track_offset(self.tracks[feature])
    }

    fn track_offset(&self, track: usize) -> f64 {
        track as f64 * (self.feature_height_pt + self.gap_pt)
    }

    pub(crate) fn height(&self) -> f64 {
        self.track_offset(self.lanes.len().saturating_sub(1)) + self.feature_height_pt
    }

    /// Returns where the main tracks start and end, without those that only hold
    /// features moved by overlaps. The backbone is part of the range.
    pub(crate) fn main_range(&self) -> (f64, f64) {
        let is_main = |lane: i32| match self.layout {
            TrackLayout::Middle => lane == 0,
            TrackLayout::SeparateStrands => lane.abs() == 1,
        };
        let backbone = self.backbone_offset();
        self.lanes
            .iter()
            .enumerate()
            .filter(|&(_, &lane)| is_main(lane))
            .map(|(track, _)| self.track_offset(track))
            .fold((backbone, backbone), |(start, end), offset| {
                (start.min(offset), end.max(offset + self.feature_height_pt))
            })
    }

    /// Returns the distance from the start of the stack to the backbone.
    ///
    /// The backbone runs through the shared track or between the strands. It is
    /// outside the stack when one of the strands has no features.
    pub(crate) fn backbone_offset(&self) -> f64 {
        match self.layout {
            TrackLayout::Middle => {
                let main = self.lanes.iter().position(|&lane| lane == 0).unwrap_or(0);
                self.track_offset(main) + self.feature_height_pt / 2.0
            }
            TrackLayout::SeparateStrands => {
                let forward = self.lanes.partition_point(|&lane| lane > 0);
                self.track_offset(forward) - self.gap_pt / 2.0
            }
        }
    }

    /// Returns whether a feature is on the side of the stack where conflicts move
    /// reverse features.
    pub(crate) fn is_on_reverse_side(&self, feature: usize) -> bool {
        self.lanes[self.tracks[feature]] < 0
    }

    /// Returns whether another feature on the same track covers part of an
    /// interval within a feature.
    ///
    /// The interval is in zero-based genomic coordinates. Only features known to
    /// overlap this one are checked, and most features have none.
    pub(crate) fn is_covered(&self, feature: usize, interval: (f64, f64)) -> bool {
        self.is_covered_by(feature, interval, |other| {
            self.tracks[other] == self.tracks[feature]
        })
    }

    /// Returns whether a feature on another track is between an interval within a
    /// feature and one edge of the stack.
    pub(crate) fn is_blocked(&self, feature: usize, interval: (f64, f64), edge: StackEdge) -> bool {
        self.is_covered_by(feature, interval, |other| match edge {
            StackEdge::First => self.tracks[other] < self.tracks[feature],
            StackEdge::Last => self.tracks[other] > self.tracks[feature],
        })
    }

    fn is_covered_by(
        &self,
        feature: usize,
        (left, right): (f64, f64),
        is_candidate: impl Fn(usize) -> bool,
    ) -> bool {
        let turn = self.length as f64;
        self.overlaps[feature]
            .iter()
            .filter(|overlap| is_candidate(overlap.feature))
            .any(|overlap| {
                let span = self.spans[overlap.feature];
                // Copies one turn away reach across the origin of circular maps.
                [-turn, 0.0, turn].into_iter().any(|shift| {
                    span.start as f64 + shift < right && span.end as f64 + shift > left
                })
            })
    }
}

/// Returns how many positions two spans share on a circular molecule.
fn shared_length(a: GenomicSpan, b: GenomicSpan, length: u64) -> u64 {
    let shared =
        |a: GenomicSpan, b: GenomicSpan| a.end.min(b.end).saturating_sub(a.start.max(b.start));
    let shift = |span: GenomicSpan| GenomicSpan {
        start: span.start + length,
        end: span.end + length,
    };
    shared(a, b) + shared(shift(a), b) + shared(a, shift(b))
}

/// Returns, for each feature, the features that share positions with it.
fn find_overlaps(spans: &[GenomicSpan], length: u64) -> Vec<Vec<Overlap>> {
    // Features that cross the origin also have a piece at the start.
    let mut pieces: Vec<(u64, u64, usize)> = Vec::with_capacity(spans.len());
    for (index, span) in spans.iter().enumerate() {
        pieces.push((span.start, span.end.min(length), index));
        if span.end > length {
            pieces.push((0, span.end - length, index));
        }
    }
    pieces.sort_unstable();

    let mut overlaps = vec![Vec::new(); spans.len()];
    for (position, &(_, end, index)) in pieces.iter().enumerate() {
        for &(_, _, other) in pieces[position + 1..]
            .iter()
            .take_while(|&&(start, _, _)| start < end)
        {
            if other != index {
                let length = shared_length(spans[index], spans[other], length);
                overlaps[index].push(Overlap {
                    feature: other,
                    length,
                });
                overlaps[other].push(Overlap {
                    feature: index,
                    length,
                });
            }
        }
    }
    overlaps
}

/// Assigns each feature to a lane, with larger numbers closer to the first track.
///
/// Lane 0 is the shared track of the `Middle` layout. `SeparateStrands` leaves it
/// empty: forward features use lane 1 and reverse features lane -1. When
/// overlaps are resolved, longer features are placed first and conflicts move
/// up or outward on the forward strand and down or inward on the reverse strand.
/// Strandless features are placed after all others.
fn assign_lanes(
    features: &[Feature],
    overlaps: &[Vec<Overlap>],
    options: TrackOptions,
) -> Vec<i32> {
    if !options.resolve_overlaps {
        return features
            .iter()
            .map(|feature| candidate_lane(options.layout, feature.strand, 0))
            .collect();
    }

    let mut order: Vec<usize> = (0..features.len()).collect();
    order.sort_by_key(|&index| {
        let span = features[index].span();
        (
            features[index].strand.is_none(),
            std::cmp::Reverse(span.len()),
            span.start,
        )
    });

    let mut lanes: Vec<Option<i32>> = vec![None; features.len()];
    let mut taken = Vec::new();
    for index in order {
        let own_len = features[index].span().len();
        taken.clear();
        taken.extend(
            overlaps[index]
                .iter()
                .filter(|overlap| {
                    let shorter = own_len.min(features[overlap.feature].span().len()) as f64;
                    let limit = options.max_overlap * shorter + OVERLAP_EPSILON_BP;
                    overlap.length as f64 > limit
                })
                .filter_map(|overlap| lanes[overlap.feature]),
        );
        taken.sort_unstable();
        lanes[index] = (0..)
            .map(|step| candidate_lane(options.layout, features[index].strand, step))
            .find(|lane| taken.binary_search(lane).is_err());
    }
    lanes
        .into_iter()
        .map(|lane| lane.expect("an unused lane is always free"))
        .collect()
}

/// Returns the lane a feature tries after `step` conflicts.
fn candidate_lane(layout: TrackLayout, strand: Option<Strand>, step: i32) -> i32 {
    match (layout, strand) {
        (TrackLayout::Middle, Some(Strand::Reverse)) => -step,
        (TrackLayout::Middle, _) => step,
        (TrackLayout::SeparateStrands, Some(Strand::Reverse)) => -step - 1,
        (TrackLayout::SeparateStrands, Some(Strand::Forward)) => step + 1,
        (TrackLayout::SeparateStrands, None) => {
            if step == 0 {
                1
            } else {
                -step
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::Lcg;

    const FORWARD: Option<Strand> = Some(Strand::Forward);
    const REVERSE: Option<Strand> = Some(Strand::Reverse);

    fn lanes(features: &[(u64, u64, Option<Strand>)], layout: TrackLayout, limit: f64) -> Vec<i32> {
        assign(features, layout, limit, true)
    }

    fn assign(
        features: &[(u64, u64, Option<Strand>)],
        layout: TrackLayout,
        max_overlap: f64,
        resolve_overlaps: bool,
    ) -> Vec<i32> {
        feature_lanes(&stack_with(features, layout, max_overlap, resolve_overlaps))
    }

    /// Builds a feature from zero-based, half-open coordinates.
    fn feature(start: u64, end: u64, strand: Option<Strand>) -> Feature {
        Feature {
            start: start + 1,
            end,
            strand,
            label: None,
        }
    }

    fn feature_lanes(stack: &TrackStack) -> Vec<i32> {
        stack
            .tracks
            .iter()
            .map(|&track| stack.lanes[track])
            .collect()
    }

    fn stack_with(
        features: &[(u64, u64, Option<Strand>)],
        layout: TrackLayout,
        max_overlap: f64,
        resolve_overlaps: bool,
    ) -> TrackStack {
        let features: Vec<_> = features
            .iter()
            .map(|&(start, end, strand)| feature(start, end, strand))
            .collect();
        let options = TrackOptions {
            layout,
            resolve_overlaps,
            max_overlap,
            gap_pt: 4.0,
        };
        TrackStack::new(&features, 1000, options, 12.0)
    }

    fn stack(features: &[(u64, u64, Option<Strand>)], layout: TrackLayout) -> TrackStack {
        stack_with(features, layout, 0.125, true)
    }

    #[test]
    fn stacks_tracks_from_the_highest_lane() {
        let features = [(0, 300, FORWARD), (0, 200, FORWARD), (0, 100, REVERSE)];
        let middle = stack(&features, TrackLayout::Middle);
        let offsets = [0, 1, 2].map(|index| middle.feature_offset(index));
        assert_eq!(offsets, [16.0, 0.0, 32.0]);
        assert_eq!((middle.height(), middle.backbone_offset()), (44.0, 22.0));

        let separate = stack(&features, TrackLayout::SeparateStrands);
        assert_eq!(
            (separate.height(), separate.backbone_offset()),
            (44.0, 30.0)
        );
    }

    #[test]
    fn main_range_leaves_out_tracks_of_moved_features() {
        let features = [(0, 300, FORWARD), (0, 200, FORWARD), (0, 100, REVERSE)];
        let middle = stack(&features, TrackLayout::Middle);
        assert_eq!(middle.main_range(), (16.0, 28.0));
        let separate = stack(&features, TrackLayout::SeparateStrands);
        assert_eq!(separate.main_range(), (16.0, 44.0));
        let single = stack(&features[..1], TrackLayout::SeparateStrands);
        assert_eq!(single.main_range(), (0.0, 14.0));
    }

    #[test]
    fn backbone_stays_beside_a_single_strand() {
        let separate = TrackLayout::SeparateStrands;
        assert_eq!(stack(&[(0, 9, FORWARD)], separate).backbone_offset(), 14.0);
        assert_eq!(stack(&[(0, 9, REVERSE)], separate).backbone_offset(), -2.0);
    }

    #[test]
    fn finds_features_that_cover_or_block_an_interval() {
        // The first two share a track, and the third moves toward the last one.
        let features = [(0, 400, FORWARD), (390, 700, FORWARD), (100, 200, REVERSE)];
        let stack = stack(&features, TrackLayout::Middle);
        assert!(!stack.is_covered(0, (100.0, 390.0)));
        assert!(stack.is_covered(0, (100.0, 391.0)));
        assert!(stack.is_blocked(0, (150.0, 151.0), StackEdge::Last));
        assert!(!stack.is_blocked(0, (150.0, 151.0), StackEdge::First));
        assert!(!stack.is_blocked(0, (250.0, 251.0), StackEdge::Last));
        assert!(stack.is_blocked(2, (150.0, 151.0), StackEdge::First));
    }

    #[test]
    fn coverage_reaches_across_the_origin() {
        let features = [(800, 1100, FORWARD), (90, 400, FORWARD)];
        let stack = stack(&features, TrackLayout::Middle);
        assert!(stack.is_covered(0, (1080.0, 1095.0)));
        assert!(stack.is_covered(1, (95.0, 120.0)));
        assert!(!stack.is_covered(1, (100.0, 120.0)));
    }

    #[test]
    fn middle_moves_the_shorter_feature_by_strand() {
        let forward_shorter = [(0, 200, REVERSE), (100, 200, FORWARD)];
        let reverse_shorter = [(0, 200, FORWARD), (100, 200, REVERSE)];
        assert_eq!(lanes(&forward_shorter, TrackLayout::Middle, 0.125), [0, 1]);
        assert_eq!(lanes(&reverse_shorter, TrackLayout::Middle, 0.125), [0, -1]);
    }

    #[test]
    fn same_strand_conflicts_add_lanes_in_both_layouts() {
        let forward = [(0, 300, FORWARD), (0, 200, FORWARD), (0, 100, FORWARD)];
        let reverse = [(0, 300, REVERSE), (0, 200, REVERSE), (0, 100, REVERSE)];
        assert_eq!(lanes(&forward, TrackLayout::Middle, 0.125), [0, 1, 2]);
        assert_eq!(lanes(&reverse, TrackLayout::Middle, 0.125), [0, -1, -2]);
        let separate = TrackLayout::SeparateStrands;
        assert_eq!(lanes(&forward, separate, 0.125), [1, 2, 3]);
        assert_eq!(lanes(&reverse, separate, 0.125), [-1, -2, -3]);
    }

    #[test]
    fn limit_is_inclusive_and_relative_to_the_shorter_feature() {
        let at_limit = [(0, 400, FORWARD), (390, 470, FORWARD)];
        let above_limit = [(0, 400, FORWARD), (389, 469, FORWARD)];
        assert_eq!(lanes(&at_limit, TrackLayout::Middle, 0.125), [0, 0]);
        assert_eq!(lanes(&above_limit, TrackLayout::Middle, 0.125), [0, 1]);
    }

    #[test]
    fn equal_features_keep_their_input_order() {
        let features = [(0, 100, FORWARD), (0, 100, FORWARD)];
        assert_eq!(lanes(&features, TrackLayout::Middle, 0.0), [0, 1]);
    }

    #[test]
    fn strandless_features_are_placed_last() {
        let features = [(0, 500, None), (0, 100, FORWARD)];
        assert_eq!(lanes(&features, TrackLayout::Middle, 0.125), [1, 0]);

        let separate = TrackLayout::SeparateStrands;
        assert_eq!(lanes(&features, separate, 0.125), [-1, 1]);
        let both = [(0, 500, None), (0, 100, FORWARD), (0, 100, REVERSE)];
        assert_eq!(lanes(&both, separate, 0.125), [-2, 1, -1]);
        assert_eq!(lanes(&[(0, 500, None)], separate, 0.125), [1]);
    }

    #[test]
    fn overlaps_across_the_origin_are_detected() {
        let features = [(900, 1200, FORWARD), (100, 250, REVERSE)];
        assert_eq!(lanes(&features, TrackLayout::Middle, 0.125), [0, -1]);
        let clear = [(900, 1100, FORWARD), (100, 250, REVERSE)];
        assert_eq!(lanes(&clear, TrackLayout::Middle, 0.0), [0, 0]);
    }

    #[test]
    fn full_circle_features_conflict_with_everything() {
        let features = [(500, 1500, FORWARD), (100, 200, FORWARD)];
        assert_eq!(lanes(&features, TrackLayout::Middle, 0.125), [0, 1]);
    }

    #[test]
    fn tracks_never_hold_conflicting_features() {
        let mut random = Lcg(11);
        for trial in 0..200 {
            let max_overlap = [0.0, 0.125, 0.5][trial % 3];
            let layout = [TrackLayout::Middle, TrackLayout::SeparateStrands][trial % 2];
            let features: Vec<_> = (0..40)
                .map(|_| {
                    let start = random.below(1000);
                    let strand = [FORWARD, REVERSE, None][random.below(3) as usize];
                    (start, start + 1 + random.below(300), strand)
                })
                .collect();
            let lanes = lanes(&features, layout, max_overlap);
            let covered: Vec<Vec<bool>> = features
                .iter()
                .map(|&(start, end, _)| {
                    let mut covered = vec![false; 1000];
                    (start..end).for_each(|position| covered[position as usize % 1000] = true);
                    covered
                })
                .collect();
            for index in 0..features.len() {
                for other in (index + 1..features.len()).filter(|&o| lanes[index] == lanes[o]) {
                    let pairs = covered[index].iter().zip(&covered[other]);
                    let shared = pairs.filter(|(a, b)| **a && **b).count();
                    let length = |feature: usize| features[feature].1 - features[feature].0;
                    let shorter = length(index).min(length(other)) as f64;
                    assert!(shared as f64 <= max_overlap * shorter + 1e-6);
                }
            }
        }
    }

    #[test]
    fn unresolved_overlaps_stay_on_the_main_lanes() {
        let features = [(0, 200, FORWARD), (0, 200, REVERSE), (0, 200, None)];
        assert_eq!(
            assign(&features, TrackLayout::Middle, 0.0, false),
            [0, 0, 0]
        );
        let separate = TrackLayout::SeparateStrands;
        assert_eq!(assign(&features, separate, 0.0, false), [1, -1, 1]);
    }

    #[test]
    fn assigns_f_plasmid_coding_sequences() {
        let features: Vec<_> = include_str!("../../../docs/data/NC_002483.gff3")
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| line.split('\t').collect::<Vec<_>>())
            .filter(|fields| fields.get(2) == Some(&"CDS"))
            .map(|fields| Feature {
                start: fields[3].parse().unwrap(),
                end: fields[4].parse().unwrap(),
                strand: if fields[6] == "+" { FORWARD } else { REVERSE },
                label: None,
            })
            .collect();
        let count = |max_overlap: f64, lane: i32| {
            let options = TrackOptions {
                layout: TrackLayout::Middle,
                resolve_overlaps: true,
                max_overlap,
                gap_pt: 4.0,
            };
            let lanes = feature_lanes(&TrackStack::new(&features, 99_159, options, 12.0));
            lanes.into_iter().filter(|&other| other == lane).count()
        };
        assert_eq!([1, 0, -1].map(|lane| count(0.125, lane)), [4, 105, 0]);
        assert_eq!([2, 1, 0, -1].map(|lane| count(0.0, lane)), [1, 17, 89, 2]);
    }
}

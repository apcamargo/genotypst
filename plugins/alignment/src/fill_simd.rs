//! Vectorized DP matrix fill.

use fearless_simd::{Level, Simd, dispatch, i16x8, prelude::*};
use fearless_simd_macros::simd;

use crate::alignment::{Arrows, DPMatrix, FillResult};
use crate::scoring::{ScoringConfig, SubstitutionScorer};

const LANES: usize = 8;

/// Stands in for forbidden substitutions and unreachable lanes.
const FORBIDDEN: i16 = i16::MIN;

/// Largest magnitude a real cell score or candidate may reach.
///
/// Below half the `i16` range, adding a real score to [`FORBIDDEN`] always
/// stays under every real score, so forbidden candidates never win or tie.
const SCORE_LIMIT: u64 = 16_000;

/// Substitution scores of each distinct `seq1` residue against all of `seq2`.
struct QueryProfile {
    /// Vectors needed to cover `seq2`.
    vectors: usize,
    /// One row of `vectors` per distinct residue. Lanes past `seq2` are forbidden.
    scores: Vec<[i16; LANES]>,
    /// First vector of the profile row used by each `seq1` position.
    row_starts: Vec<usize>,
}

impl QueryProfile {
    fn new(seq1: &[u8], seq2: &[u8], score: impl Fn(u8, u8) -> i16) -> Self {
        let vectors = seq2.len().div_ceil(LANES);
        let mut scores = Vec::new();
        let mut starts = [None; 256];
        let row_starts = seq1
            .iter()
            .map(|&residue| {
                *starts[usize::from(residue)].get_or_insert_with(|| {
                    let start = scores.len();
                    scores.extend(seq2.chunks(LANES).map(|chunk| {
                        let mut lanes = [FORBIDDEN; LANES];
                        for (lane, &other) in lanes.iter_mut().zip(chunk) {
                            *lane = score(residue, other);
                        }
                        lanes
                    }));
                    start
                })
            })
            .collect();
        Self {
            vectors,
            scores,
            row_starts,
        }
    }
}

/// Fills `matrix` with 16-bit SIMD lanes.
///
/// Returns `None`, leaving `matrix` untouched, when scores might not fit the
/// lanes or a residue is not covered by the scoring matrix.
pub(crate) fn fill_matrix(
    matrix: &mut DPMatrix,
    seq1: &[u8],
    seq2: &[u8],
    scoring: &ScoringConfig,
    local: bool,
) -> Option<FillResult> {
    if seq1.is_empty() || seq2.is_empty() {
        return None;
    }

    let largest_substitution = match &scoring.scorer {
        SubstitutionScorer::Simple {
            match_score,
            mismatch_score,
        } => match_score
            .unsigned_abs()
            .max(mismatch_score.unsigned_abs()),
        SubstitutionScorer::Matrix(table) => table
            .scores()
            .iter()
            .filter(|&&score| score != i32::MIN)
            .map(|score| score.unsigned_abs())
            .max()?,
    };
    let largest_step = u64::from(largest_substitution.max(scoring.gap_open.unsigned_abs()));
    // A path to any cell takes at most one step per residue. The padding covers
    // the unused lanes of the last vector and the offsets of the prefix scan.
    let steps = (seq1.len() + seq2.len() + 2 * LANES) as u64;
    if largest_step.checked_mul(steps)? > SCORE_LIMIT {
        return None;
    }

    let gap = scoring.gap_open as i16;
    let profile = match &scoring.scorer {
        SubstitutionScorer::Simple {
            match_score,
            mismatch_score,
        } => {
            let (match_score, mismatch_score) = (*match_score as i16, *mismatch_score as i16);
            QueryProfile::new(seq1, seq2, |a, b| {
                if a.eq_ignore_ascii_case(&b) {
                    match_score
                } else {
                    mismatch_score
                }
            })
        }
        SubstitutionScorer::Matrix(table) => {
            let map = table.lookup_map();
            if seq1
                .iter()
                .chain(seq2)
                .any(|&c| map[usize::from(c)].is_none())
            {
                return None;
            }
            let index = |residue: u8| {
                usize::from(map[usize::from(residue)].expect("residue checked above"))
            };
            let (scores, dimension) = (table.scores(), table.score_dimension());
            QueryProfile::new(seq1, seq2, |a, b| {
                i16::try_from(scores[index(a) * dimension + index(b)]).unwrap_or(FORBIDDEN)
            })
        }
    };

    let level = Level::new();
    Some(dispatch!(level, simd => if local {
        fill_rows::<_, true>(simd, matrix, &profile, gap)
    } else {
        fill_rows::<_, false>(simd, matrix, &profile, gap)
    }))
}

/// Fills every row below the first from the scores already in row and column 0.
#[simd]
fn fill_rows<S: Simd, const LOCAL: bool>(
    simd: S,
    matrix: &mut DPMatrix,
    profile: &QueryProfile,
    gap: i16,
) -> FillResult {
    let cols = matrix.cols;
    let columns = cols - 1;
    let gaps = i16x8::splat(simd, gap);
    let gaps_2 = i16x8::splat(simd, gap * 2);
    let gaps_4 = i16x8::splat(simd, gap * 4);
    let gap_ramp = i16x8::from_fn(simd, |lane| gap * (lane as i16 + 1));
    let forbidden = i16x8::splat(simd, FORBIDDEN);
    let zero = i16x8::splat(simd, 0);
    let diagonal_bit = i16x8::splat(simd, i16::from(Arrows::DIAGONAL));
    let up_bit = i16x8::splat(simd, i16::from(Arrows::UP));
    let left_bit = i16x8::splat(simd, i16::from(Arrows::LEFT));

    // Rows are padded to whole vectors here, then copied into the matrix.
    let mut row = vec![[0i16; LANES]; profile.vectors];
    let mut row_scores = vec![[0i32; LANES]; profile.vectors];
    let mut row_arrows = vec![[0u8; LANES]; profile.vectors];
    for (lane, &score) in row
        .as_flattened_mut()
        .iter_mut()
        .zip(&matrix.scores[1..cols])
    {
        *lane = score as i16;
    }

    let mut max_score = 0;
    let mut max_positions = Vec::new();

    for (row_index, &profile_start) in profile.row_starts.iter().enumerate() {
        let i = row_index + 1;
        let row_offset = i * cols;
        let substitutions = &profile.scores[profile_start..profile_start + profile.vectors];
        // Only the last lane of these is read: the cells left of the vector.
        let mut above = i16x8::splat(simd, matrix.scores[row_offset - cols] as i16);
        let mut previous = i16x8::splat(simd, matrix.scores[row_offset] as i16);
        let mut row_max = zero;

        for (((scores, substitution), wide), arrows) in row
            .iter_mut()
            .zip(substitutions)
            .zip(&mut row_scores)
            .zip(&mut row_arrows)
        {
            let prior = i16x8::load_array_ref(simd, scores);
            let diagonal = above
                .slide::<7>(prior)
                .saturating_add(i16x8::load_array_ref(simd, substitution));
            let up = prior + gaps;
            above = prior;

            // Resolve left gaps with a prefix maximum over the vector, then
            // extend the last cell of the previous vector across all lanes.
            let mut best = diagonal.max(up);
            if LOCAL {
                best = best.max(zero);
            }
            best = best.max(forbidden.slide::<7>(best).saturating_add(gaps));
            best = best.max(forbidden.slide::<6>(best).saturating_add(gaps_2));
            best = best.max(forbidden.slide::<4>(best).saturating_add(gaps_4));
            best = best.max(i16x8::splat(simd, previous[LANES - 1]) + gap_ramp);

            let left = previous.slide::<7>(best) + gaps;
            previous = best;

            let mut bits = (diagonal.simd_eq(best).to_vector() & diagonal_bit)
                | (up.simd_eq(best).to_vector() & up_bit)
                | (left.simd_eq(best).to_vector() & left_bit);
            if LOCAL {
                bits &= best.simd_gt(zero).to_vector();
                row_max = row_max.max(best);
            }

            best.store_array(scores);
            let (low, high) = best.widen();
            low.store_slice(&mut wide[..4]);
            high.store_slice(&mut wide[4..]);
            let packed: fearless_simd::u64x2<S> = bits.narrow(bits).bitcast();
            *arrows = packed[0].to_le_bytes();
        }

        let row_scores = &row_scores.as_flattened()[..columns];
        matrix.scores[row_offset + 1..row_offset + cols].copy_from_slice(row_scores);
        matrix.arrow_bits[row_offset + 1..row_offset + cols]
            .copy_from_slice(&row_arrows.as_flattened()[..columns]);

        if LOCAL {
            // The padding lanes may exceed the real cells, so this only decides
            // whether the row is worth scanning.
            let row_max = i32::from(row_max.reduce_max());
            if row_max > 0 && row_max >= max_score {
                for (column, &score) in row_scores.iter().enumerate() {
                    if score > max_score {
                        max_score = score;
                        max_positions.clear();
                    }
                    if score == max_score && score > 0 {
                        max_positions.push((i, column + 1));
                    }
                }
            }
        }
    }

    if !LOCAL {
        max_score = matrix.scores[matrix.scores.len() - 1];
    }
    FillResult {
        max_score,
        max_positions,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligners::{GlobalAligner, LocalAligner};
    use crate::alignment::fill_matrix_scalar;
    use crate::matrices::BuiltinMatrix;

    fn initial_matrix(scoring: &ScoringConfig, n: usize, m: usize, local: bool) -> DPMatrix {
        if local {
            LocalAligner::new(scoring.clone()).initialize_matrix(n, m)
        } else {
            GlobalAligner::new(scoring.clone()).initialize_matrix(n, m)
        }
    }

    /// Deterministic residues with enough repeats to produce ties.
    fn sequence(alphabet: &[u8], len: usize, seed: u64) -> Vec<u8> {
        let mut state = seed;
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                alphabet[(state >> 33) as usize % alphabet.len()]
            })
            .collect()
    }

    fn assert_matches_scalar(seq1: &[u8], seq2: &[u8], scoring: &ScoringConfig) {
        for local in [false, true] {
            let mut expected = initial_matrix(scoring, seq1.len(), seq2.len(), local);
            let mut actual = expected.clone();
            let expected_result =
                fill_matrix_scalar(&mut expected, seq1, seq2, scoring, local).unwrap();
            let actual_result = fill_matrix(&mut actual, seq1, seq2, scoring, local)
                .expect("scores must fit the SIMD lanes");

            let context = format!("{scoring:?}, {}x{}, local={local}", seq1.len(), seq2.len());
            assert_eq!(actual.scores, expected.scores, "{context}");
            assert_eq!(actual.arrow_bits, expected.arrow_bits, "{context}");
            assert_eq!(actual_result, expected_result, "{context}");
        }
    }

    #[test]
    fn matches_the_scalar_fill() {
        let simple = [
            (3, -1, -2),
            (1, -1, 0),
            (5, -4, -7),
            (2, -3, 1),
            (0, 0, 0),
            (-1, 2, -1),
        ];
        // PAM1 contains forbidden substitutions.
        let matrices = [("BLOSUM62", -4), ("PAM1", -10), ("PAM1", 0), ("PAM250", 2)];
        for len2 in 1..=26 {
            for len1 in [1, 7, 20] {
                let seed = (len1 * 100 + len2) as u64;
                let dna = sequence(b"ACGTacgt", len1, seed);
                let other_dna = sequence(b"ACGTacgt", len2, seed + 1);
                for (matched, mismatched, gap) in simple {
                    let scoring = ScoringConfig::linear(matched, mismatched, gap, gap);
                    assert_matches_scalar(&dna, &other_dna, &scoring);
                }

                let protein = sequence(b"ARNDCQEGHILKMFPSTWYV", len1, seed);
                let other_protein = sequence(b"ARNDCQEGHILKMFPSTWYV", len2, seed + 1);
                for (name, gap) in matrices {
                    let matrix = BuiltinMatrix::from_name(name).unwrap();
                    let scoring = ScoringConfig::with_matrix(matrix, gap, gap);
                    assert_matches_scalar(&protein, &other_protein, &scoring);
                }
            }
        }
    }

    #[test]
    fn rejects_scores_that_could_overflow_the_lanes() {
        let (seq1, seq2) = (sequence(b"ACGT", 40, 1), sequence(b"ACGT", 40, 2));
        // 40 + 40 residues and 16 padding lanes make 96 steps.
        let largest = (SCORE_LIMIT / 96) as i32;
        for (matched, gap) in [(largest, -1), (1, -largest), (1, largest)] {
            let scoring = ScoringConfig::linear(matched, -1, gap, gap);
            assert_matches_scalar(&seq1, &seq2, &scoring);
        }
        for (matched, gap) in [(largest + 1, -1), (1, -largest - 1), (i32::MAX, i32::MIN)] {
            let scoring = ScoringConfig::linear(matched, -1, gap, gap);
            let mut matrix = initial_matrix(&scoring, seq1.len(), seq2.len(), false);
            assert!(fill_matrix(&mut matrix, &seq1, &seq2, &scoring, false).is_none());
        }
    }
}

//! Core alignment data structures and DP helpers.

use crate::fill_simd;
use crate::scoring::{AlignmentError, ScoringConfig, SubstitutionScorer};

/// Arrow directions stored as a 3-bit bitmask.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) struct Arrows(u8);

impl Arrows {
    pub(crate) const DIAGONAL: u8 = 1;
    pub(crate) const UP: u8 = 2;
    pub(crate) const LEFT: u8 = 4;

    pub(crate) fn new() -> Self {
        Self(0)
    }

    pub(crate) fn bits(&self) -> u8 {
        self.0
    }

    pub(crate) fn has_diagonal(&self) -> bool {
        (self.0 & 1) != 0
    }

    pub(crate) fn has_up(&self) -> bool {
        (self.0 & 2) != 0
    }

    pub(crate) fn has_left(&self) -> bool {
        (self.0 & 4) != 0
    }

    #[cfg(test)]
    pub(crate) fn from_bits(bits: u8) -> Self {
        Self(bits)
    }

    pub(crate) fn set_up(&mut self) {
        self.0 |= Self::UP;
    }

    pub(crate) fn set_left(&mut self) {
        self.0 |= Self::LEFT;
    }
}

/// A cell in the dynamic programming matrix.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Cell {
    pub(crate) score: i32,
    pub(crate) arrows: Arrows,
}

impl Cell {
    pub(crate) fn new(score: i32) -> Self {
        Self {
            score,
            arrows: Arrows::new(),
        }
    }

    pub(crate) fn with_arrows(score: i32, arrows: Arrows) -> Self {
        Self { score, arrows }
    }
}

/// The dynamic programming matrix.
#[derive(Debug, Clone)]
pub(crate) struct DPMatrix {
    pub(crate) rows: usize,
    pub(crate) cols: usize,
    /// Row-major cell scores.
    pub(crate) scores: Vec<i32>,
    /// Row-major [`Arrows`] bitmasks.
    pub(crate) arrow_bits: Vec<u8>,
}

impl DPMatrix {
    pub(crate) fn new(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            scores: vec![i32::MIN; rows * cols],
            arrow_bits: vec![0; rows * cols],
        }
    }

    pub(crate) fn get(&self, i: usize, j: usize) -> Cell {
        let index = i * self.cols + j;
        Cell::with_arrows(self.scores[index], Arrows(self.arrow_bits[index]))
    }

    pub(crate) fn set(&mut self, i: usize, j: usize, cell: Cell) {
        let index = i * self.cols + j;
        self.scores[index] = cell.score;
        self.arrow_bits[index] = cell.arrows.bits();
    }
}

/// A step in the traceback path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct TracebackStep {
    pub(crate) i: usize,
    pub(crate) j: usize,
}

/// A complete traceback path.
#[derive(Debug, Clone)]
pub(crate) struct TracebackPath {
    pub(crate) steps: Vec<TracebackStep>,
}

impl TracebackPath {
    pub(crate) fn push(&mut self, i: usize, j: usize) {
        self.steps.push(TracebackStep { i, j });
    }
}

/// A pair of aligned sequences.
#[derive(Debug, Clone)]
pub(crate) struct AlignedPair {
    pub(crate) seq1_aligned: String,
    pub(crate) seq2_aligned: String,
}

/// The complete result of an alignment operation.
#[derive(Debug, Clone)]
pub(crate) struct AlignmentResult {
    pub(crate) matrix: DPMatrix,
    pub(crate) traceback_paths: Vec<TracebackPath>,
    pub(crate) alignments: Vec<AlignedPair>,
    pub(crate) final_score: i32,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct FillResult {
    pub max_score: i32,
    pub max_positions: Vec<(usize, usize)>,
}

fn compute_cell_score(diag_score: i32, up_score: i32, left_score: i32, local: bool) -> (i32, u8) {
    let max_candidate = diag_score.max(up_score).max(left_score);
    let cell_score = if local {
        max_candidate.max(0)
    } else {
        max_candidate
    };
    let mut arrows = 0u8;
    if !local || cell_score > 0 {
        if diag_score == cell_score {
            arrows |= Arrows::DIAGONAL;
        }
        if up_score == cell_score {
            arrows |= Arrows::UP;
        }
        if left_score == cell_score {
            arrows |= Arrows::LEFT;
        }
    }
    (cell_score, arrows)
}

pub(crate) fn fill_matrix_linear(
    matrix: &mut DPMatrix,
    seq1: &[u8],
    seq2: &[u8],
    scoring: &ScoringConfig,
    local: bool,
) -> Result<FillResult, AlignmentError> {
    if let Some(result) = fill_simd::fill_matrix(matrix, seq1, seq2, scoring, local) {
        return Ok(result);
    }
    fill_matrix_scalar(matrix, seq1, seq2, scoring, local)
}

/// Fills any matrix, including those whose scores do not fit SIMD lanes.
pub(crate) fn fill_matrix_scalar(
    matrix: &mut DPMatrix,
    seq1: &[u8],
    seq2: &[u8],
    scoring: &ScoringConfig,
    local: bool,
) -> Result<FillResult, AlignmentError> {
    match &scoring.scorer {
        SubstitutionScorer::Simple {
            match_score,
            mismatch_score,
        } => Ok(fill_matrix_linear_simple(
            matrix,
            seq1,
            seq2,
            *match_score,
            *mismatch_score,
            scoring.gap_open,
            local,
        )),
        SubstitutionScorer::Matrix(matrix_scorer) => fill_matrix_linear_matrix(
            matrix,
            seq1,
            seq2,
            matrix_scorer.lookup_map(),
            matrix_scorer.scores(),
            matrix_scorer.score_dimension(),
            scoring.gap_open,
            local,
        ),
    }
}

fn fill_matrix_linear_simple(
    matrix: &mut DPMatrix,
    seq1: &[u8],
    seq2: &[u8],
    match_score: i32,
    mismatch_score: i32,
    gap: i32,
    local: bool,
) -> FillResult {
    let n = seq1.len();
    let m = seq2.len();
    let cols = matrix.cols;
    let seq2_upper_storage = uppercase_ascii_if_needed(seq2);
    let seq2_upper = seq2_upper_storage.as_deref().unwrap_or(seq2);

    let mut max_score = 0;
    let mut max_positions = Vec::new();

    for i in 1..=n {
        let row_offset = i * cols;
        let prev_row_offset = (i - 1) * cols;
        let (prior_rows, current_and_after) = matrix.scores.split_at_mut(row_offset);
        let prev_row = &prior_rows[prev_row_offset..row_offset];
        let row = &mut current_and_after[..cols];
        let arrow_row = &mut matrix.arrow_bits[row_offset..row_offset + cols];
        let seq1_char = seq1[i - 1].to_ascii_uppercase();

        for j in 1..=m {
            let seq2_char = seq2_upper[j - 1];
            let substitution = if seq1_char == seq2_char {
                match_score
            } else {
                mismatch_score
            };
            let diag_score = prev_row[j - 1].saturating_add(substitution);
            let up_score = prev_row[j].saturating_add(gap);
            let left_score = row[j - 1].saturating_add(gap);

            let (cell_score, arrows) = compute_cell_score(diag_score, up_score, left_score, local);
            row[j] = cell_score;
            arrow_row[j] = arrows;

            if local {
                if cell_score > max_score {
                    max_score = cell_score;
                    max_positions.clear();
                    if cell_score > 0 {
                        max_positions.push((i, j));
                    }
                } else if cell_score == max_score && cell_score > 0 {
                    max_positions.push((i, j));
                }
            }
        }
    }

    if local {
        FillResult {
            max_score,
            max_positions,
        }
    } else {
        FillResult {
            max_score: matrix.scores[n * cols + m],
            max_positions: Vec::new(),
        }
    }
}

fn fill_matrix_linear_matrix(
    matrix: &mut DPMatrix,
    seq1: &[u8],
    seq2: &[u8],
    lookup_map: &[Option<u8>; 256],
    score_table: &[i32],
    score_dimension: usize,
    gap: i32,
    local: bool,
) -> Result<FillResult, AlignmentError> {
    let n = seq1.len();
    let m = seq2.len();
    let cols = matrix.cols;
    let seq1_indices = encode_matrix_sequence(seq1, lookup_map)?;
    let seq2_indices = encode_matrix_sequence(seq2, lookup_map)?;

    let mut max_score = 0;
    let mut max_positions = Vec::new();

    for i in 1..=n {
        let row_offset = i * cols;
        let prev_row_offset = (i - 1) * cols;
        let (prior_rows, current_and_after) = matrix.scores.split_at_mut(row_offset);
        let prev_row = &prior_rows[prev_row_offset..row_offset];
        let row = &mut current_and_after[..cols];
        let arrow_row = &mut matrix.arrow_bits[row_offset..row_offset + cols];
        let seq1_index = seq1_indices[i - 1] * score_dimension;

        for j in 1..=m {
            let substitution = score_table[seq1_index + seq2_indices[j - 1]];
            let diag_score = prev_row[j - 1].saturating_add(substitution);
            let up_score = prev_row[j].saturating_add(gap);
            let left_score = row[j - 1].saturating_add(gap);

            let (cell_score, arrows) = compute_cell_score(diag_score, up_score, left_score, local);
            row[j] = cell_score;
            arrow_row[j] = arrows;

            if local {
                if cell_score > max_score {
                    max_score = cell_score;
                    max_positions.clear();
                    if cell_score > 0 {
                        max_positions.push((i, j));
                    }
                } else if cell_score == max_score && cell_score > 0 {
                    max_positions.push((i, j));
                }
            }
        }
    }

    Ok(if local {
        FillResult {
            max_score,
            max_positions,
        }
    } else {
        FillResult {
            max_score: matrix.scores[n * cols + m],
            max_positions: Vec::new(),
        }
    })
}

fn uppercase_ascii_if_needed(seq: &[u8]) -> Option<Vec<u8>> {
    seq.iter()
        .any(|byte| byte.is_ascii_lowercase())
        .then(|| seq.iter().map(|byte| byte.to_ascii_uppercase()).collect())
}

fn encode_matrix_sequence(
    seq: &[u8],
    lookup_map: &[Option<u8>; 256],
) -> Result<Vec<usize>, AlignmentError> {
    seq.iter()
        .map(|&residue| {
            lookup_map[residue as usize]
                .ok_or(AlignmentError::InvalidCharacter(residue))
                .map(|idx| idx as usize)
        })
        .collect()
}

struct TracebackContext<'a> {
    matrix: &'a DPMatrix,
    seq1: &'a [u8],
    seq2: &'a [u8],
    all_paths: &'a mut Vec<TracebackPath>,
    all_alignments: &'a mut Vec<AlignedPair>,
    stop_condition: Box<dyn Fn(usize, usize, &Cell) -> bool + 'a>,
    stop_on_no_arrows: bool,
}

pub(crate) fn traceback_all_paths(
    matrix: &DPMatrix,
    seq1: &[u8],
    seq2: &[u8],
    start_positions: &[(usize, usize)],
    stop_condition: impl Fn(usize, usize, &Cell) -> bool + Copy,
    stop_on_no_arrows: bool,
) -> (Vec<TracebackPath>, Vec<AlignedPair>) {
    let mut all_paths = Vec::new();
    let mut all_alignments = Vec::new();
    let capacity = seq1.len() + seq2.len();
    let mut current_path = TracebackPath {
        steps: Vec::with_capacity(capacity),
    };
    let mut current_aln1 = Vec::with_capacity(capacity);
    let mut current_aln2 = Vec::with_capacity(capacity);

    let mut ctx = TracebackContext {
        matrix,
        seq1,
        seq2,
        all_paths: &mut all_paths,
        all_alignments: &mut all_alignments,
        stop_condition: Box::new(stop_condition),
        stop_on_no_arrows,
    };

    for &(start_i, start_j) in start_positions {
        current_path.steps.clear();
        current_aln1.clear();
        current_aln2.clear();

        traceback_recursive(
            &mut ctx,
            start_i,
            start_j,
            &mut current_path,
            &mut current_aln1,
            &mut current_aln2,
        );
    }

    drop(ctx);
    (all_paths, all_alignments)
}

fn traceback_recursive(
    ctx: &mut TracebackContext,
    i: usize,
    j: usize,
    current_path: &mut TracebackPath,
    current_aln1: &mut Vec<u8>,
    current_aln2: &mut Vec<u8>,
) {
    current_path.push(i, j);

    let cell = ctx.matrix.get(i, j);
    if (ctx.stop_condition)(i, j, &cell) || (ctx.stop_on_no_arrows && cell.arrows.bits() == 0) {
        let pair = AlignedPair {
            seq1_aligned: reversed_utf8_string(current_aln1),
            seq2_aligned: reversed_utf8_string(current_aln2),
        };

        ctx.all_paths.push(TracebackPath {
            steps: current_path.steps.clone(),
        });
        ctx.all_alignments.push(pair);
        current_path.steps.pop();
        return;
    }

    let arrows = cell.arrows;

    if arrows.has_diagonal() && i > 0 && j > 0 {
        current_aln1.push(ctx.seq1[i - 1]);
        current_aln2.push(ctx.seq2[j - 1]);

        traceback_recursive(ctx, i - 1, j - 1, current_path, current_aln1, current_aln2);

        current_aln1.pop();
        current_aln2.pop();
    }

    if arrows.has_up() && i > 0 {
        current_aln1.push(ctx.seq1[i - 1]);
        current_aln2.push(b'-');

        traceback_recursive(ctx, i - 1, j, current_path, current_aln1, current_aln2);

        current_aln1.pop();
        current_aln2.pop();
    }

    if arrows.has_left() && j > 0 {
        current_aln1.push(b'-');
        current_aln2.push(ctx.seq2[j - 1]);

        traceback_recursive(ctx, i, j - 1, current_path, current_aln1, current_aln2);

        current_aln1.pop();
        current_aln2.pop();
    }

    current_path.steps.pop();
}

fn reversed_utf8_string(bytes: &[u8]) -> String {
    let reversed: Vec<u8> = bytes.iter().rev().copied().collect();
    String::from_utf8_lossy(&reversed).into_owned()
}

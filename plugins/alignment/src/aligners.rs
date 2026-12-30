//! Pairwise alignment algorithms.

use crate::alignment::{
    AlignmentResult, Arrows, Cell, DPMatrix, fill_matrix_linear, traceback_all_paths,
};
use crate::scoring::{AlignmentError, ScoringConfig};

/// Global alignment algorithm.
#[derive(Debug, Clone)]
pub(crate) struct GlobalAligner {
    scoring: ScoringConfig,
}

impl GlobalAligner {
    pub(crate) fn new(scoring: ScoringConfig) -> Self {
        Self { scoring }
    }

    pub(crate) fn align(
        &self,
        seq1: &[u8],
        seq2: &[u8],
    ) -> Result<AlignmentResult, AlignmentError> {
        let n = seq1.len();
        let m = seq2.len();

        self.scoring.ensure_linear()?;

        // Validate sequences first
        self.scoring.scorer.validate(seq1)?;
        self.scoring.scorer.validate(seq2)?;

        let mut matrix = self.initialize_matrix(n, m);
        fill_matrix_linear(&mut matrix, seq1, seq2, &self.scoring, false)?;

        let final_score = matrix.get(n, m).score;
        let start_positions = [(n, m)];
        let (traceback_paths, alignments) = traceback_all_paths(
            &matrix,
            seq1,
            seq2,
            &start_positions,
            |i, j, _| i == 0 && j == 0,
            false,
        );

        Ok(AlignmentResult {
            matrix,
            traceback_paths,
            alignments,
            final_score,
        })
    }

    pub(crate) fn initialize_matrix(&self, n: usize, m: usize) -> DPMatrix {
        let mut matrix = DPMatrix::new(n + 1, m + 1);
        matrix.set(0, 0, Cell::new(0));

        for i in 1..=n {
            let score = self.scoring.gap_penalty(i);
            let mut arrows = Arrows::new();
            arrows.set_up();
            matrix.set(i, 0, Cell::with_arrows(score, arrows));
        }

        for j in 1..=m {
            let score = self.scoring.gap_penalty(j);
            let mut arrows = Arrows::new();
            arrows.set_left();
            matrix.set(0, j, Cell::with_arrows(score, arrows));
        }

        matrix
    }
}

#[cfg(test)]
mod global_tests {
    use super::*;
    use crate::matrices::BuiltinMatrix;

    #[test]
    fn identical_sequences_align_without_gaps() {
        let aligner = GlobalAligner::new(ScoringConfig::default());
        let result = aligner.align(b"ACGT", b"ACGT").unwrap();

        // All matches: 4 * 3 = 12
        assert_eq!(result.final_score, 12);
        assert_eq!(result.alignments.len(), 1);
        assert_eq!(result.alignments[0].seq1_aligned, "ACGT");
        assert_eq!(result.alignments[0].seq2_aligned, "ACGT");
    }

    #[test]
    fn alignment_is_case_insensitive() {
        let aligner = GlobalAligner::new(ScoringConfig::default());
        let result = aligner.align(b"aCgT", b"AcGt").unwrap();

        assert_eq!(result.final_score, 12);
        assert_eq!(result.alignments[0].seq1_aligned, "aCgT");
        assert_eq!(result.alignments[0].seq2_aligned, "AcGt");
    }

    #[test]
    fn traceback_preserves_utf8_sequences() {
        let aligner = GlobalAligner::new(ScoringConfig::default());
        let result = aligner.align("á".as_bytes(), "á".as_bytes()).unwrap();

        assert_eq!(result.final_score, 6);
        assert_eq!(result.alignments[0].seq1_aligned, "á");
        assert_eq!(result.alignments[0].seq2_aligned, "á");
    }

    #[test]
    fn sequences_of_different_lengths_align_with_gaps() {
        let aligner = GlobalAligner::new(ScoringConfig::default());
        let result = aligner.align(b"ACGT", b"AGT").unwrap();

        assert!(
            result
                .alignments
                .iter()
                .any(|a| a.seq1_aligned.contains('-') || a.seq2_aligned.contains('-'))
        );
    }

    #[test]
    fn ambiguous_traceback_preserves_branch_order() {
        let scoring = ScoringConfig::linear(1, -1, 0, 0);
        let aligner = GlobalAligner::new(scoring);
        let result = aligner.align(b"AAA", b"AA").unwrap();
        let seq2_alignments: Vec<&str> = result
            .alignments
            .iter()
            .map(|alignment| alignment.seq2_aligned.as_str())
            .collect();

        assert_eq!(seq2_alignments, vec!["-AA", "A-A", "AA-"]);
    }

    #[test]
    fn empty_sequences_align_to_gaps_only() {
        let aligner = GlobalAligner::new(ScoringConfig::default());
        let result = aligner.align(b"ACGT", b"").unwrap();

        // All gaps: 4 * -2 = -8
        assert_eq!(result.final_score, -8);
    }

    #[test]
    fn related_proteins_score_above_zero_with_a_matrix() {
        let scoring = ScoringConfig::with_matrix(BuiltinMatrix::Blosum62, -2, -2);
        let aligner = GlobalAligner::new(scoring);
        // HEAGAWGHEE vs PAWHEAE
        let result = aligner.align(b"HEAGAWGHEE", b"PAWHEAE").unwrap();
        assert!(result.final_score > 0);
    }

    #[test]
    fn forbidden_substitutions_are_replaced_by_gaps() {
        let scoring =
            ScoringConfig::with_matrix(BuiltinMatrix::from_name("PAM1").unwrap(), -10, -10);
        let aligner = GlobalAligner::new(scoring);
        // A vs W is forbidden (-inf) in PAM1.
        // An alignment should prefer gaps over matching A with W.
        let result = aligner.align(b"AA", b"AW").unwrap();

        // Aligned pair should NOT be (A, A) and (A, W)
        // Instead it should be something like:
        // A A -
        // A - W
        // (A-A, A--, -W)
        for aln in result.alignments {
            assert_ne!(aln.seq1_aligned, "AA");
            assert_ne!(aln.seq2_aligned, "AW");
        }
    }

    #[test]
    fn characters_outside_the_matrix_are_rejected() {
        let scoring = ScoringConfig::with_matrix(BuiltinMatrix::Ednafull, -2, -2);
        let aligner = GlobalAligner::new(scoring);
        let result = aligner.align(b"ATGCX", b"ATGC");
        assert!(matches!(
            result,
            Err(AlignmentError::InvalidCharacter(b'X'))
        ));
    }
}

/// Local alignment algorithm.
#[derive(Debug, Clone)]
pub(crate) struct LocalAligner {
    scoring: ScoringConfig,
}

impl LocalAligner {
    pub(crate) fn new(scoring: ScoringConfig) -> Self {
        Self { scoring }
    }

    pub(crate) fn align(
        &self,
        seq1: &[u8],
        seq2: &[u8],
    ) -> Result<AlignmentResult, AlignmentError> {
        let n = seq1.len();
        let m = seq2.len();

        self.scoring.ensure_linear()?;

        // Validate sequences first
        self.scoring.scorer.validate(seq1)?;
        self.scoring.scorer.validate(seq2)?;

        let mut matrix = self.initialize_matrix(n, m);
        let fill_result = fill_matrix_linear(&mut matrix, seq1, seq2, &self.scoring, true)?;
        let final_score = fill_result.max_score;
        let max_positions = fill_result.max_positions;

        let (traceback_paths, alignments) = if final_score > 0 {
            traceback_all_paths(
                &matrix,
                seq1,
                seq2,
                &max_positions,
                |i, j, cell| cell.score == 0 || (i == 0 && j == 0),
                true,
            )
        } else {
            // No alignment found (all scores <= 0)
            (Vec::new(), Vec::new())
        };

        Ok(AlignmentResult {
            matrix,
            traceback_paths,
            alignments,
            final_score,
        })
    }

    pub(crate) fn initialize_matrix(&self, n: usize, m: usize) -> DPMatrix {
        // In local alignment, first row and column are initialized to 0
        // (no arrows needed - they represent the option to start fresh)
        let mut matrix = DPMatrix::new(n + 1, m + 1);

        for i in 0..=n {
            matrix.set(i, 0, Cell::new(0));
        }
        for j in 0..=m {
            matrix.set(0, j, Cell::new(0));
        }

        matrix
    }
}

#[cfg(test)]
mod local_tests {
    use super::*;

    #[test]
    fn identical_sequences_align_without_gaps() {
        let aligner = LocalAligner::new(ScoringConfig::default());
        let result = aligner.align(b"ACGT", b"ACGT").unwrap();

        // All matches: 4 * 3 = 12
        assert_eq!(result.final_score, 12);
        assert_eq!(result.alignments.len(), 1);
        assert_eq!(result.alignments[0].seq1_aligned, "ACGT");
        assert_eq!(result.alignments[0].seq2_aligned, "ACGT");
    }

    #[test]
    fn finds_the_best_matching_region() {
        let scoring = ScoringConfig::linear(2, -1, -2, -2);
        let aligner = LocalAligner::new(scoring);

        // The best local alignment should be "GCT" matching "GCT"
        let result = aligner.align(b"AAAGCTAAA", b"CGCT").unwrap();

        // Score should be 3 matches * 2 = 6
        assert_eq!(result.final_score, 6);
        assert!(
            result
                .alignments
                .iter()
                .any(|a| a.seq1_aligned.contains("GCT") && a.seq2_aligned.contains("GCT"))
        );
    }

    #[test]
    fn scores_are_never_negative() {
        let aligner = LocalAligner::new(ScoringConfig::default());
        let result = aligner.align(b"ACGT", b"TGCA").unwrap();

        // All cells should have score >= 0
        for &score in &result.matrix.scores {
            assert!(score >= 0, "Found negative score: {score}");
        }
    }
}

use crate::prediction::{
    DangleModel,
    dense::{DenseRows, LengthTerms, MAX_LEFT_PADDING, StemTerms},
    sequence::Base,
};

use super::{
    ScoringModel, interior_origin,
    params::contrafold::{
        BASE_PAIR, BULGE_0X1_NUCLEOTIDES, BULGE_LENGTH, DANGLE_LEFT, DANGLE_RIGHT, EXTERNAL_PAIRED,
        EXTERNAL_UNPAIRED, HAIRPIN_LENGTH, HELIX_CLOSING, HELIX_STACKING, INTERNAL_1X1_NUCLEOTIDES,
        INTERNAL_ASYMMETRY, INTERNAL_EXPLICIT, INTERNAL_LENGTH, INTERNAL_SYMMETRIC_LENGTH,
        MULTI_BASE, MULTI_PAIRED, MULTI_UNPAIRED, TERMINAL_MISMATCH,
    },
};

const MAX_LOOP: usize = 30;
const EXPLICIT_MAX: usize = 4;
const SYMMETRIC_MAX: usize = 15;
const ASYMMETRY_MAX: usize = 28;

const fn build_single_cache() -> [[f64; MAX_LOOP + 1]; MAX_LOOP + 1] {
    let mut cache = [[0.0; MAX_LOOP + 1]; MAX_LOOP + 1];
    let mut left = 0;
    while left <= MAX_LOOP {
        let mut right = 0;
        while right <= MAX_LOOP {
            if left == 0 && right != 0 {
                cache[left][right] += BULGE_LENGTH[right];
            } else if right == 0 && left != 0 {
                cache[left][right] += BULGE_LENGTH[left];
            } else if left != 0 {
                let total = if left + right < MAX_LOOP {
                    left + right
                } else {
                    MAX_LOOP
                };
                cache[left][right] += INTERNAL_LENGTH[total];
                if left <= EXPLICIT_MAX && right <= EXPLICIT_MAX {
                    let index = if left <= right {
                        left * EXPLICIT_MAX + right
                    } else {
                        right * EXPLICIT_MAX + left
                    };
                    cache[left][right] += INTERNAL_EXPLICIT[index];
                }
                if left == right {
                    let index = if left < SYMMETRIC_MAX {
                        left
                    } else {
                        SYMMETRIC_MAX
                    };
                    cache[left][right] += INTERNAL_SYMMETRIC_LENGTH[index];
                } else {
                    let difference = left.abs_diff(right);
                    let index = if difference < ASYMMETRY_MAX {
                        difference
                    } else {
                        ASYMMETRY_MAX
                    };
                    cache[left][right] += INTERNAL_ASYMMETRY[index];
                }
            }
            right += 1;
        }
        left += 1;
    }
    cache
}

const SINGLE_CACHE: [[f64; MAX_LOOP + 1]; MAX_LOOP + 1] = build_single_cache();

/// `SINGLE_CACHE` by right padding, laid out for `DenseRows`.
static LENGTH_TERMS: [LengthTerms<f64>; MAX_LOOP + 1] = {
    let mut terms = [LengthTerms::FORBIDDEN; MAX_LOOP + 1];
    let mut right = 0;
    while right <= MAX_LOOP {
        let mut left = 0;
        while left <= MAX_LEFT_PADDING && left + right <= MAX_LOOP {
            terms[right].set(left, SINGLE_CACHE[left][right]);
            left += 1;
        }
        right += 1;
    }
    terms
};

pub(crate) struct ContraFoldModel;

impl ContraFoldModel {
    fn pair(left: u8, right: u8) -> f64 {
        BASE_PAIR[usize::from(right) * 5 + usize::from(left)]
    }

    fn stacking(i: u8, i1: u8, j_1: u8, j: u8) -> f64 {
        HELIX_STACKING
            [usize::from(i) * 125 + usize::from(j) * 25 + usize::from(i1) * 5 + usize::from(j_1)]
    }

    fn closing(left: u8, right: u8) -> f64 {
        HELIX_CLOSING[usize::from(left) * 5 + usize::from(right)]
    }

    fn mismatch(i: u8, i1: u8, j_1: u8, j: u8) -> f64 {
        TERMINAL_MISMATCH
            [usize::from(i) * 125 + usize::from(j) * 25 + usize::from(i1) * 5 + usize::from(j_1)]
    }

    fn dangle_left(i: u8, i1: u8, j: u8) -> f64 {
        DANGLE_LEFT[usize::from(i) * 25 + usize::from(j) * 5 + usize::from(i1)]
    }

    fn dangle_right(i: u8, j_1: u8, j: u8) -> f64 {
        DANGLE_RIGHT[usize::from(i) * 25 + usize::from(j) * 5 + usize::from(j_1)]
    }

    fn junction_a(i: usize, j: usize, nucs: &[u8]) -> f64 {
        let left = nucs[i];
        let right = nucs[j];
        Self::closing(left, right)
            + nucs
                .get(i + 1)
                .map_or(0.0, |&next| Self::dangle_left(left, next, right))
            + j.checked_sub(1)
                .map_or(0.0, |prev| Self::dangle_right(left, nucs[prev], right))
    }

    fn junction_b(i: usize, j: usize, nucs: &[u8]) -> f64 {
        Self::closing(nucs[i], nucs[j]) + Self::mismatch(nucs[i], nucs[i + 1], nucs[j - 1], nucs[j])
    }
}

impl ScoringModel for ContraFoldModel {
    const MIN_HAIRPIN_UNPAIRED: usize = 0;

    type Score = f64;

    type InteriorTerms = StemTerms<f64>;

    fn new(_sequence: &[Base], _dangles: DangleModel) -> Self {
        Self
    }

    fn encode(base: Base) -> u8 {
        base as u8
    }

    fn hairpin(&self, i: usize, j: usize, nucs: &[u8]) -> f64 {
        HAIRPIN_LENGTH[(j - i - 1).min(MAX_LOOP)] + Self::junction_b(i, j, nucs)
    }

    fn helix(&self, i: usize, j: usize, p: usize, q: usize, nucs: &[u8]) -> f64 {
        Self::stacking(nucs[i], nucs[i + 1], nucs[j - 1], nucs[j]) + Self::pair(nucs[p], nucs[q])
    }

    fn single(&self, i: usize, j: usize, p: usize, q: usize, nucs: &[u8]) -> f64 {
        let left = p - i - 1;
        let right = j - q - 1;
        let nucleotide = match (left, right) {
            (0, 1) => BULGE_0X1_NUCLEOTIDES[usize::from(nucs[q + 1])],
            (1, 0) => BULGE_0X1_NUCLEOTIDES[usize::from(nucs[p - 1])],
            (1, 1) => {
                INTERNAL_1X1_NUCLEOTIDES[usize::from(nucs[p - 1]) * 5 + usize::from(nucs[q + 1])]
            }
            _ => 0.0,
        };
        (Self::junction_b(i, j, nucs) + Self::junction_b(q, p, nucs))
            + ((SINGLE_CACHE[left][right] + Self::pair(nucs[p], nucs[q])) + nucleotide)
    }

    fn multi(&self, i: usize, j: usize, nucs: &[u8]) -> f64 {
        Self::junction_a(i, j, nucs) + MULTI_PAIRED + MULTI_BASE
    }

    #[allow(clippy::cast_precision_loss)]
    fn multi_unpaired(&self, count: usize) -> f64 {
        count as f64 * MULTI_UNPAIRED
    }

    fn m1(&self, i: usize, j: usize, nucs: &[u8]) -> f64 {
        Self::junction_a(j, i, nucs) + Self::pair(nucs[i], nucs[j]) + MULTI_PAIRED
    }

    fn external_paired(&self, i: usize, j: usize, nucs: &[u8]) -> f64 {
        Self::junction_a(j, i, nucs) + EXTERNAL_PAIRED + Self::pair(nucs[i], nucs[j])
    }

    #[allow(clippy::cast_precision_loss)]
    fn external_unpaired(&self, count: usize) -> f64 {
        count as f64 * EXTERNAL_UNPAIRED
    }

    fn interior_terms(bases: &[Base], nucs: &[u8]) -> StemTerms<f64> {
        StemTerms::new(bases, |left, right| Self::junction_b(left, right, nucs))
    }

    fn relax_interior(
        &self,
        terms: &StemTerms<f64>,
        rows: &mut DenseRows<f64>,
        i: usize,
        j: usize,
        score: f64,
        nucs: &[u8],
    ) {
        let junction = Self::junction_b(j, i, nucs);
        let pair = Self::pair(nucs[i], nucs[j]);

        for (right_padding, lengths) in LENGTH_TERMS.iter().enumerate() {
            let right = j + 1 + right_padding;
            if right >= nucs.len() {
                break;
            }
            let origin = interior_origin(i, right_padding);

            // Stacks and loops with at most one unpaired base per side have
            // sequence-dependent terms of their own.
            let special = if right_padding <= 1 { 2 } else { 0 };
            for left_padding in 0..special.min(i) {
                let left = i - 1 - left_padding;
                if terms.get(left, right).is_some() {
                    let loop_score = if left_padding + right_padding == 0 {
                        self.helix(left, right, i, j, nucs)
                    } else {
                        self.single(left, right, i, j, nucs)
                    };
                    rows.raise(right, left, score + loop_score, origin);
                }
            }

            rows.raise_run(
                right,
                i,
                special..(MAX_LEFT_PADDING + 1).min(MAX_LOOP + 1 - right_padding),
                score,
                (terms.row(right), junction),
                (lengths, pair),
                origin,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primitive_scores_match_independent_reference_values() {
        let model = ContraFoldModel;
        assert!((ContraFoldModel::pair(0, 3) - 0.597_911_99).abs() < 1e-12);
        assert!((model.multi_unpaired(3) + 0.59499).abs() < 1e-12);
        assert!((model.external_unpaired(4) + 0.038_916).abs() < 1e-12);
    }

    #[test]
    fn single_loop_cache_uses_each_boundary_policy() {
        assert!((SINGLE_CACHE[0][1] + 2.399_548_472).abs() < 1e-12);
        assert!((SINGLE_CACHE[1][1] + 1.151_228_810_5).abs() < 1e-12);
        assert!((SINGLE_CACHE[30][30] + 6.978_013_930_31).abs() < 1e-12);
        assert!((SINGLE_CACHE[1][29] + 9.813_701_408_01).abs() < 1e-12);
    }
}

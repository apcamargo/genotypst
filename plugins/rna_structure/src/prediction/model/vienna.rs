use crate::prediction::{
    DangleModel,
    dense::{DenseRows, LengthTerms, MAX_LEFT_PADDING, StemTerms},
    sequence::Base,
};

use super::{
    Score, ScoringModel, interior_origin,
    params::vienna::{
        BULGE37, DANGLE3_37, DANGLE5_37, HAIRPIN37, HEXALOOP37, INT11_37, INT21_37, INT22_37,
        INTERNAL_LOOP37, LXC37, MAX_NINIO, MISMATCH_EXT37, MISMATCH_H37, MISMATCH_I37,
        MISMATCH_M37, MISMATCH1N_I37, MISMATCH23_I37, ML_CLOSING37, ML_INTERN37, NINIO37, STACK37,
        TERMINAL_AU37, TETRALOOP37, TRILOOP37,
    },
};

const MAX_LOOP: usize = 30;
const TRI_LOOPS: [&[u8]; 2] = [b"CAACG", b"GUUAC"];
const TETRA_LOOPS: [&[u8]; 16] = [
    b"CAACGG", b"CCAAGG", b"CCACGG", b"CCCAGG", b"CCGAGG", b"CCGCGG", b"CCUAGG", b"CCUCGG",
    b"CUAAGG", b"CUACGG", b"CUCAGG", b"CUCCGG", b"CUGCGG", b"CUUAGG", b"CUUCGG", b"CUUUGG",
];
const HEXA_LOOPS: [&[u8]; 4] = [b"ACAGUACU", b"ACAGUGAU", b"ACAGUGCU", b"ACAGUGUU"];

/// Length and asymmetry scores by right padding, laid out for `DenseRows`.
static LENGTH_TERMS: [LengthTerms<i32>; MAX_LOOP + 1] = {
    let mut terms = [LengthTerms::FORBIDDEN; MAX_LOOP + 1];
    let mut right = 0;
    while right <= MAX_LOOP {
        let mut left = 0;
        while left <= MAX_LEFT_PADDING && left + right <= MAX_LOOP {
            let energy = if left == 0 || right == 0 {
                BULGE37[left + right]
            } else {
                let asymmetry = left.abs_diff(right) as i32 * NINIO37;
                INTERNAL_LOOP37[left + right]
                    + if asymmetry < MAX_NINIO {
                        asymmetry
                    } else {
                        MAX_NINIO
                    }
            };
            terms[right].set(left, -energy);
            left += 1;
        }
        right += 1;
    }
    terms
};

/// Scores of the outer pair in each class of loop with a length-based energy.
pub(crate) struct InteriorTerms {
    /// Loops with at least two unpaired bases per side, except 2x2 and 2x3.
    interior: StemTerms<i32>,
    /// Loops with one unpaired base on one side and at least three on the other.
    one_sided: StemTerms<i32>,
    /// Bulges of at least two bases.
    bulge: StemTerms<i32>,
}

pub(crate) struct ViennaModel {
    dangles: DangleModel,
    sequence: Vec<u8>,
}

impl ViennaModel {
    fn pair_type(left: u8, right: u8) -> usize {
        match (left, right) {
            (1, 4) => 5,
            (2, 3) => 1,
            (3, 2) => 2,
            (3, 4) => 3,
            (4, 3) => 4,
            (4, 1) => 6,
            _ => 0,
        }
    }

    /// Returns the score of a helix end that a long bulge leaves unstacked.
    fn terminal_score(pair_type: usize) -> i32 {
        if pair_type > 2 { -TERMINAL_AU37 } else { 0 }
    }

    fn table3(table: &[i32], a: usize, b: u8, c: u8) -> i32 {
        table[a * 25 + usize::from(b) * 5 + usize::from(c)]
    }

    fn stack(first: usize, second: usize) -> i32 {
        STACK37[first * 8 + second]
    }

    fn special_loop_from_motif(motif: &[u8], size: usize) -> Option<i32> {
        match size {
            3 => TRI_LOOPS
                .iter()
                .position(|candidate| motif == *candidate)
                .map(|index| TRILOOP37[index]),
            4 => TETRA_LOOPS
                .iter()
                .position(|candidate| motif == *candidate)
                .map(|index| TETRALOOP37[index]),
            6 => HEXA_LOOPS
                .iter()
                .position(|candidate| motif == *candidate)
                .map(|index| HEXALOOP37[index]),
            _ => None,
        }
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
    fn loop_energy(table: &[i32; 31], size: usize) -> i32 {
        if size <= MAX_LOOP {
            table[size]
        } else {
            table[MAX_LOOP] + (LXC37 * (size as f64 / MAX_LOOP as f64).ln()) as i32
        }
    }

    fn hairpin_core(size: usize, pair_type: usize, si1: u8, sj1: u8, motif: Option<&[u8]>) -> i32 {
        let energy = Self::loop_energy(&HAIRPIN37, size);
        if size < 3 {
            return energy;
        }
        if let Some(motif) = motif
            && let Some(special) = Self::special_loop_from_motif(motif, size)
        {
            return special;
        }
        if size == 3 {
            return energy + if pair_type > 2 { TERMINAL_AU37 } else { 0 };
        }
        energy + Self::table3(&MISMATCH_H37, pair_type, si1, sj1)
    }

    fn hairpin_energy(&self, i: usize, j: usize, nucs: &[u8]) -> i32 {
        let size = j - i - 1;
        let pair_type = Self::pair_type(nucs[i], nucs[j]);
        let motif = self.sequence.get(i..j + 1);
        Self::hairpin_core(size, pair_type, nucs[i + 1], nucs[j - 1], motif)
    }

    #[allow(clippy::too_many_arguments)]
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    fn degree_two_energy(
        n1: usize,
        n2: usize,
        first_type: usize,
        second_type: usize,
        si1: u8,
        sj1: u8,
        sp1: u8,
        sq1: u8,
    ) -> i32 {
        let (long, short) = if n1 > n2 { (n1, n2) } else { (n2, n1) };

        if long == 0 {
            return Self::stack(first_type, second_type);
        }
        if short == 0 {
            let mut energy = Self::loop_energy(&BULGE37, long);
            if long == 1 {
                energy += Self::stack(first_type, second_type);
            } else {
                if first_type > 2 {
                    energy += TERMINAL_AU37;
                }
                if second_type > 2 {
                    energy += TERMINAL_AU37;
                }
            }
            return energy;
        }

        if short == 1 {
            if long == 1 {
                let index = (((first_type * 8 + second_type) * 5 + usize::from(si1)) * 5)
                    + usize::from(sj1);
                return INT11_37[index];
            }
            if long == 2 {
                let index = if n1 == 1 {
                    ((((first_type * 8 + second_type) * 5 + usize::from(si1)) * 5
                        + usize::from(sq1))
                        * 5)
                        + usize::from(sj1)
                } else {
                    ((((second_type * 8 + first_type) * 5 + usize::from(sq1)) * 5
                        + usize::from(si1))
                        * 5)
                        + usize::from(sp1)
                };
                return INT21_37[index];
            }
            let mut energy = Self::loop_energy(&INTERNAL_LOOP37, long + 1);
            energy += MAX_NINIO.min((long - short) as i32 * NINIO37);
            energy += Self::table3(&MISMATCH1N_I37, first_type, si1, sj1);
            energy += Self::table3(&MISMATCH1N_I37, second_type, sq1, sp1);
            return energy;
        }

        if short == 2 {
            if long == 2 {
                let index = (((((first_type * 8 + second_type) * 5 + usize::from(si1)) * 5
                    + usize::from(sp1))
                    * 5
                    + usize::from(sq1))
                    * 5)
                    + usize::from(sj1);
                return INT22_37[index];
            }
            if long == 3 {
                return INTERNAL_LOOP37[5]
                    + NINIO37
                    + Self::table3(&MISMATCH23_I37, first_type, si1, sj1)
                    + Self::table3(&MISMATCH23_I37, second_type, sq1, sp1);
            }
        }

        Self::loop_energy(&INTERNAL_LOOP37, long + short)
            + MAX_NINIO.min((long - short) as i32 * NINIO37)
            + Self::table3(&MISMATCH_I37, first_type, si1, sj1)
            + Self::table3(&MISMATCH_I37, second_type, sq1, sp1)
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    fn single_energy(i: usize, j: usize, p: usize, q: usize, nucs: &[u8]) -> i32 {
        let first_type = Self::pair_type(nucs[i], nucs[j]);
        let second_type = Self::pair_type(nucs[q], nucs[p]);
        let n1 = p - i - 1;
        let n2 = j - q - 1;
        Self::degree_two_energy(
            n1,
            n2,
            first_type,
            second_type,
            nucs[i + 1],
            nucs[j - 1],
            nucs[p - 1],
            nucs[q + 1],
        )
    }

    pub(crate) fn circular_unpaired_score(length: usize) -> i64 {
        let kt = (37.0 + 273.15) * 1.98717 / 1000.0;
        let penalty = (100.0 * kt * (4.385 + 1.5 * (length as f64).ln()) + 0.5).floor() as i32;
        -i64::from(penalty)
    }

    pub(crate) fn circular_hairpin_score(&self, i: usize, j: usize, nucs: &[u8]) -> i64 {
        let n = self.sequence.len();
        let u = n - j + i - 1;
        if u < 3 {
            return i64::MIN;
        }
        let pair_type = Self::pair_type(nucs[j], nucs[i]);
        let si1 = nucs[(j + 1) % n];
        let sj1 = nucs[(i + n - 1) % n];

        let mut motif_buf = [0u8; 8];
        let motif = if u == 3 || u == 4 || u == 6 {
            let total_len = u + 2;
            for (idx, byte) in motif_buf.iter_mut().enumerate().take(total_len) {
                let seq_idx = (j + idx) % n;
                *byte = self.sequence[seq_idx];
            }
            Some(&motif_buf[..total_len])
        } else {
            None
        };

        -i64::from(Self::hairpin_core(u, pair_type, si1, sj1, motif))
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn circular_internal_score(
        i: usize,
        j: usize,
        p: usize,
        q: usize,
        nucs: &[u8],
    ) -> i64 {
        let n = nucs.len();
        let n1 = p - j - 1;
        let n2 = i + n - q - 1;
        let first_type = Self::pair_type(nucs[j], nucs[i]);
        let second_type = Self::pair_type(nucs[q], nucs[p]);
        let si1 = nucs[j + 1];
        let sj1 = nucs[(i + n - 1) % n];
        let sp1 = nucs[p - 1];
        let sq1 = nucs[(q + 1) % n];

        -i64::from(Self::degree_two_energy(
            n1,
            n2,
            first_type,
            second_type,
            si1,
            sj1,
            sp1,
            sq1,
        ))
    }

    pub(crate) fn circular_multiloop_stem_score(&self, i: usize, j: usize, nucs: &[u8]) -> i64 {
        let n = nucs.len();
        let pair_type = Self::pair_type(nucs[i], nucs[j]);
        let left = nucs[(i + n - 1) % n];
        let right = nucs[(j + 1) % n];
        -i64::from(self.ml_stem(pair_type, Some(left), Some(right)))
    }

    pub(crate) const fn circular_multiloop_closing_score() -> i64 {
        -(ML_CLOSING37 as i64)
    }

    fn ml_stem(&self, pair_type: usize, left: Option<u8>, right: Option<u8>) -> i32 {
        let mut energy = 0;
        if self.dangles == DangleModel::Both {
            energy += match (left, right) {
                (Some(left), Some(right)) => Self::table3(&MISMATCH_M37, pair_type, left, right),
                (Some(left), None) => DANGLE5_37[pair_type * 5 + usize::from(left)],
                (None, Some(right)) => DANGLE3_37[pair_type * 5 + usize::from(right)],
                (None, None) => 0,
            };
        }
        if pair_type > 2 {
            energy += TERMINAL_AU37;
        }
        energy + ML_INTERN37
    }

    fn external_stem(&self, pair_type: usize, left: Option<u8>, right: Option<u8>) -> i32 {
        let mut energy = 0;
        if self.dangles == DangleModel::Both {
            energy += match (left, right) {
                (Some(left), Some(right)) => Self::table3(&MISMATCH_EXT37, pair_type, left, right),
                (Some(left), None) => DANGLE5_37[pair_type * 5 + usize::from(left)],
                (None, Some(right)) => DANGLE3_37[pair_type * 5 + usize::from(right)],
                (None, None) => 0,
            };
        }
        if pair_type > 2 {
            energy += TERMINAL_AU37;
        }
        energy
    }
}

impl ScoringModel for ViennaModel {
    const MIN_HAIRPIN_UNPAIRED: usize = 3;

    type Score = i64;

    type InteriorTerms = InteriorTerms;

    fn new(sequence: &[Base], dangles: DangleModel) -> Self {
        let sequence = sequence
            .iter()
            .map(|base| match base {
                Base::A => b'A',
                Base::C => b'C',
                Base::G => b'G',
                Base::U => b'U',
                Base::Unknown => b'N',
            })
            .collect();
        Self { dangles, sequence }
    }

    fn encode(base: Base) -> u8 {
        match base {
            Base::Unknown => 0,
            Base::A => 1,
            Base::C => 2,
            Base::G => 3,
            Base::U => 4,
        }
    }

    fn hairpin(&self, i: usize, j: usize, nucs: &[u8]) -> i64 {
        -i64::from(self.hairpin_energy(i, j, nucs))
    }

    fn helix(&self, i: usize, j: usize, p: usize, q: usize, nucs: &[u8]) -> i64 {
        -i64::from(Self::single_energy(i, j, p, q, nucs))
    }

    fn single(&self, i: usize, j: usize, p: usize, q: usize, nucs: &[u8]) -> i64 {
        -i64::from(Self::single_energy(i, j, p, q, nucs))
    }

    fn multi(&self, i: usize, j: usize, nucs: &[u8]) -> i64 {
        let pair_type = Self::pair_type(nucs[j], nucs[i]);
        -i64::from(self.ml_stem(pair_type, Some(nucs[j - 1]), Some(nucs[i + 1])) + ML_CLOSING37)
    }

    fn multi_unpaired(&self, _count: usize) -> i64 {
        0
    }

    fn m1(&self, i: usize, j: usize, nucs: &[u8]) -> i64 {
        let pair_type = Self::pair_type(nucs[i], nucs[j]);
        -i64::from(self.ml_stem(
            pair_type,
            i.checked_sub(1).map(|index| nucs[index]),
            nucs.get(j + 1).copied(),
        ))
    }

    fn external_paired(&self, i: usize, j: usize, nucs: &[u8]) -> i64 {
        let pair_type = Self::pair_type(nucs[i], nucs[j]);
        -i64::from(self.external_stem(
            pair_type,
            i.checked_sub(1).map(|index| nucs[index]),
            nucs.get(j + 1).copied(),
        ))
    }

    fn external_unpaired(&self, _count: usize) -> i64 {
        0
    }

    fn interior_terms(bases: &[Base], nucs: &[u8]) -> InteriorTerms {
        let mismatch = |table: &[i32], left: usize, right: usize| {
            let pair_type = Self::pair_type(nucs[left], nucs[right]);
            -Self::table3(table, pair_type, nucs[left + 1], nucs[right - 1])
        };
        InteriorTerms {
            interior: StemTerms::new(bases, |left, right| mismatch(&MISMATCH_I37, left, right)),
            one_sided: StemTerms::new(bases, |left, right| mismatch(&MISMATCH1N_I37, left, right)),
            bulge: StemTerms::new(bases, |left, right| {
                Self::terminal_score(Self::pair_type(nucs[left], nucs[right]))
            }),
        }
    }

    fn relax_interior(
        &self,
        terms: &InteriorTerms,
        rows: &mut DenseRows<i32>,
        i: usize,
        j: usize,
        score: i64,
        nucs: &[u8],
    ) {
        let score = score.to_lane();
        // Scores with the terms of the enclosed pair already added.
        let inner_type = Self::pair_type(nucs[j], nucs[i]);
        let mismatch =
            |table: &[i32]| score - Self::table3(table, inner_type, nucs[j + 1], nucs[i - 1]);
        let interior = mismatch(&MISMATCH_I37);
        let one_sided = mismatch(&MISMATCH1N_I37);
        let bulge = score + Self::terminal_score(inner_type);

        for (right_padding, lengths) in LENGTH_TERMS.iter().enumerate() {
            let right = j + 1 + right_padding;
            if right >= nucs.len() {
                break;
            }
            let origin = interior_origin(i, right_padding);

            // Left paddings below `first` belong to other loop classes.
            let (stems, base, first) = match right_padding {
                0 => (&terms.bulge, bulge, 2),
                1 => (&terms.one_sided, one_sided, 3),
                2 => (&terms.interior, interior, 4),
                3 => (&terms.interior, interior, 3),
                _ => (&terms.interior, interior, 2),
            };
            for left_padding in 0..first.min(i).min(MAX_LOOP + 1 - right_padding) {
                let left = i - 1 - left_padding;
                let Some(bulge_term) = terms.bulge.get(left, right) else {
                    continue;
                };
                let candidate = match (left_padding, right_padding) {
                    (0, 2..) => bulge + bulge_term + lengths.get(0),
                    (1, 3..) => {
                        let Some(term) = terms.one_sided.get(left, right) else {
                            continue;
                        };
                        one_sided + term + lengths.get(1)
                    }
                    _ => score - Self::single_energy(left, right, i, j, nucs),
                };
                rows.raise(right, left, candidate, origin);
            }

            rows.raise_run(
                right,
                i,
                first..(MAX_LEFT_PADDING + 1).min(MAX_LOOP + 1 - right_padding),
                base,
                (stems.row(right), 0),
                (lengths, 0),
                origin,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn special_hairpins_use_their_reference_scores() {
        assert_eq!(ViennaModel::hairpin_core(3, 1, 0, 0, Some(b"CAACG")), 680);
        assert_eq!(ViennaModel::hairpin_core(4, 1, 0, 0, Some(b"CAACGG")), 550);
        assert_eq!(
            ViennaModel::hairpin_core(6, 5, 0, 0, Some(b"ACAGUACU")),
            280
        );
    }

    #[test]
    fn ordinary_hairpins_and_degree_two_loops_use_their_reference_scores() {
        assert_eq!(ViennaModel::hairpin_core(4, 1, 1, 1, None), 410);
        assert_eq!(ViennaModel::degree_two_energy(0, 0, 1, 1, 0, 0, 0, 0), -240);
        assert_eq!(ViennaModel::degree_two_energy(1, 0, 1, 1, 0, 0, 0, 0), 140);
    }

    #[test]
    fn one_sided_multiloop_dangles_use_their_reference_scores() {
        let model = ViennaModel {
            dangles: DangleModel::Both,
            sequence: Vec::new(),
        };

        assert_eq!(model.ml_stem(1, Some(1), None), -140);
        assert_eq!(model.ml_stem(1, None, Some(1)), -200);
    }

    #[test]
    fn dangle_modes_change_multiloop_and_external_scores() {
        let both = ViennaModel {
            dangles: DangleModel::Both,
            sequence: Vec::new(),
        };
        let none = ViennaModel {
            dangles: DangleModel::None,
            sequence: Vec::new(),
        };
        assert_eq!(both.ml_stem(1, Some(0), Some(0)), -140);
        assert_eq!(none.ml_stem(1, Some(0), Some(0)), -90);
        assert_eq!(both.external_stem(1, Some(0), Some(0)), -50);
        assert_eq!(none.external_stem(1, Some(0), Some(0)), 0);
    }
}

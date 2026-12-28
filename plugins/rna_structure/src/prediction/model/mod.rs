mod contrafold;
mod params {
    pub(in crate::prediction::model) mod contrafold;
    pub(in crate::prediction::model) mod vienna;
}
mod vienna;

use std::{cmp::Ordering, fmt::Debug, ops::Add};

use crate::prediction::{
    DangleModel,
    dense::{DenseRows, Lane},
    sequence::Base,
};

pub(crate) use contrafold::ContraFoldModel;
pub(crate) use vienna::ViennaModel;

pub(crate) trait Score:
    Copy + Debug + PartialEq + PartialOrd + Add<Output = Self> + Send + Sync + 'static
{
    const ZERO: Self;
    const NEG_INFINITY: Self;

    /// Form this score takes in [`DenseRows`].
    type Lane: Lane;

    fn total_cmp(self, other: Self) -> Ordering;
    fn to_lane(self) -> Self::Lane;
    fn from_lane(lane: Self::Lane) -> Self;
}

impl Score for i64 {
    const ZERO: Self = 0;
    const NEG_INFINITY: Self = i64::MIN;

    type Lane = i32;

    fn total_cmp(self, other: Self) -> Ordering {
        self.cmp(&other)
    }

    /// Sequences up to `dense::MAX_LENGTH` keep every reached score in range.
    #[allow(clippy::cast_possible_truncation)]
    fn to_lane(self) -> i32 {
        self as i32
    }

    fn from_lane(lane: i32) -> Self {
        Self::from(lane)
    }
}

impl Score for f64 {
    const ZERO: Self = 0.0;
    const NEG_INFINITY: Self = f64::NEG_INFINITY;

    type Lane = f64;

    fn total_cmp(self, other: Self) -> Ordering {
        f64::total_cmp(&self, &other)
    }

    fn to_lane(self) -> f64 {
        self
    }

    fn from_lane(lane: f64) -> Self {
        lane
    }
}

pub(crate) trait ScoringModel: Sized {
    const MIN_HAIRPIN_UNPAIRED: usize;

    type Score: Score;

    /// Pair-dependent score terms tabulated for `relax_interior`.
    type InteriorTerms;

    fn new(sequence: &[Base], dangles: DangleModel) -> Self;
    fn encode(base: Base) -> u8;
    fn hairpin(&self, i: usize, j: usize, nucs: &[u8]) -> Self::Score;
    fn helix(&self, i: usize, j: usize, p: usize, q: usize, nucs: &[u8]) -> Self::Score;
    fn single(&self, i: usize, j: usize, p: usize, q: usize, nucs: &[u8]) -> Self::Score;
    fn multi(&self, i: usize, j: usize, nucs: &[u8]) -> Self::Score;
    fn multi_unpaired(&self, count: usize) -> Self::Score;
    fn m1(&self, i: usize, j: usize, nucs: &[u8]) -> Self::Score;
    fn external_paired(&self, i: usize, j: usize, nucs: &[u8]) -> Self::Score;
    fn external_unpaired(&self, count: usize) -> Self::Score;

    fn interior_terms(bases: &[Base], nucs: &[u8]) -> Self::InteriorTerms;

    /// Raises every pair that encloses the pair `(i, j)` across a stack, bulge,
    /// or interior loop of at most 30 unpaired bases.
    ///
    /// Candidates score exactly as `helix` and `single` do. Their origins are
    /// packed with [`interior_origin`].
    fn relax_interior(
        &self,
        terms: &Self::InteriorTerms,
        rows: &mut DenseRows<<Self::Score as Score>::Lane>,
        i: usize,
        j: usize,
        score: Self::Score,
        nucs: &[u8],
    );
}

/// Packs the enclosed left end and the right padding of an interior loop.
pub(crate) const fn interior_origin(i: usize, right_padding: usize) -> usize {
    i << 5 | right_padding
}

/// Reverses [`interior_origin`].
pub(crate) const fn unpack_interior_origin(origin: usize) -> (usize, usize) {
    (origin >> 5, origin & 31)
}

/// Integrity guards for the two energy parameter sets.
///
/// These checksums cover parameter entries that the folding examples may not
/// use. A damaged entry could therefore leave those examples passing while
/// changing the model. After an intentional parameter update, copy the failing
/// test's reported `left` hash into the expected value.
#[cfg(test)]
mod parameter_tests {
    use super::params::{contrafold as c, vienna as v};

    const FNV_OFFSET: u64 = 0xcbf2_9ce4_8422_2325;
    const FNV_PRIME: u64 = 0x0000_0100_0000_01b3;

    fn hash_bytes(mut hash: u64, bytes: &[u8]) -> u64 {
        for byte in bytes {
            hash ^= u64::from(*byte);
            hash = hash.wrapping_mul(FNV_PRIME);
        }
        hash
    }

    #[test]
    fn contrafold_parameter_checksum_matches_reference() {
        let tables: &[&[f64]] = &[
            &c::BASE_PAIR,
            &c::INTERNAL_1X1_NUCLEOTIDES,
            &c::HELIX_STACKING,
            &c::TERMINAL_MISMATCH,
            &c::BULGE_0X1_NUCLEOTIDES,
            &c::HELIX_CLOSING,
            &c::DANGLE_LEFT,
            &c::DANGLE_RIGHT,
            &c::INTERNAL_EXPLICIT,
            &c::HAIRPIN_LENGTH,
            &c::BULGE_LENGTH,
            &c::INTERNAL_LENGTH,
            &c::INTERNAL_SYMMETRIC_LENGTH,
            &c::INTERNAL_ASYMMETRY,
        ];
        let mut hash = FNV_OFFSET;
        for table in tables {
            for value in *table {
                hash = hash_bytes(hash, &value.to_le_bytes());
            }
        }
        assert_eq!(
            hash, 0xc4f6_86bd_8764_aaf5,
            "ContraFold parameters changed; see the module comment before updating this hash"
        );
    }

    #[test]
    fn vienna_parameter_checksum_matches_reference() {
        let tables: &[&[i32]] = &[
            &v::TRILOOP37,
            &v::TETRALOOP37,
            &v::HEXALOOP37,
            &v::STACK37,
            &v::HAIRPIN37,
            &v::BULGE37,
            &v::INTERNAL_LOOP37,
            &v::MISMATCH_I37,
            &v::MISMATCH_H37,
            &v::MISMATCH_M37,
            &v::MISMATCH1N_I37,
            &v::MISMATCH23_I37,
            &v::MISMATCH_EXT37,
            &v::DANGLE5_37,
            &v::DANGLE3_37,
            &v::INT11_37,
            &v::INT21_37,
            &v::INT22_37,
        ];
        let mut hash = FNV_OFFSET;
        for table in tables {
            for value in *table {
                hash = hash_bytes(hash, &value.to_le_bytes());
            }
        }
        assert_eq!(
            hash, 0x2d15_0dd4_97ad_583a,
            "Vienna parameters changed; see the module comment before updating this hash"
        );
    }
}

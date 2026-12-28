//! Dense, vectorized relaxation for the two hottest loops of the chart fill.
//!
//! Extending a pair or an M2 state outward tries every left end up to
//! `MAX_LEFT_PADDING + 1` bases away. The chart beams are hash maps, so updating
//! them for each candidate dominates the fill. The kernels here instead keep the
//! best candidate per left end in contiguous rows, several lanes at a time, and
//! hand each finished row to its beam once.

use fearless_simd::{Level, Simd, dispatch, f64x2, i32x4, i64x2, prelude::*};
use fearless_simd_macros::simd;

use crate::prediction::sequence::Base;

/// Rows an interior loop can reach: its right padding is at most 30, and the
/// row being drained must not be reused yet.
pub(crate) const INTERIOR_ROWS: usize = 32;

/// Most unpaired bases between a new left end and the state it encloses.
pub(crate) const MAX_LEFT_PADDING: usize = 29;

/// Longest sequence whose scores and origins are certain to fit 32-bit lanes.
///
/// Vienna loop energies stay within 1,000 per base, far below [`Lane::UNREACHED`]
/// at this length.
pub(crate) const MAX_LENGTH: usize = 100_000;

/// Slots covered by one relaxation, rounded up to whole vectors.
const WINDOW: usize = 32;

/// Slots before the first base, so windows near the sequence start stay in range.
const PADDING: usize = WINDOW;

/// Slots tracked together when finding the touched parts of a row.
const BLOCK: usize = 32;

/// Score representation used in vector lanes.
pub(crate) trait Lane: Copy + PartialOrd + 'static {
    /// Integer of the same width, so score masks also select origins.
    type Origin: Copy + Default;

    /// Value of a cell without a candidate, below every real score.
    const UNREACHED: Self;
    /// Term of an impossible candidate, which keeps its sum below `UNREACHED`.
    /// At most two of these are added together.
    const FORBIDDEN: Self;
    /// Offset that leaves every term unchanged, including the sign of zero.
    const NO_OFFSET: Self;

    fn origin(value: usize) -> Self::Origin;
    fn origin_value(origin: Self::Origin) -> usize;

    /// Raises each cell to `base + ((stem + stem_offset) + (length + length_offset))`.
    fn raise(cells: Cells<'_, Self>, terms: Terms<'_, Self>);
}

/// Equally long slices of the cells to raise, holding whole vectors.
pub(crate) struct Cells<'a, L: Lane> {
    scores: &'a mut [L],
    origins: &'a mut [L::Origin],
}

/// Terms of a run of candidates. The slices match the cells they are added to.
#[derive(Clone, Copy)]
pub(crate) struct Terms<'a, L: Lane> {
    base: L,
    stems: &'a [L],
    stem_offset: L,
    lengths: &'a [L],
    length_offset: L,
    origin: L::Origin,
}

impl Lane for f64 {
    type Origin = i64;
    const UNREACHED: Self = f64::NEG_INFINITY;
    const FORBIDDEN: Self = f64::NEG_INFINITY;
    const NO_OFFSET: Self = -0.0;

    #[allow(clippy::cast_possible_wrap)]
    fn origin(value: usize) -> i64 {
        value as i64
    }

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn origin_value(origin: i64) -> usize {
        origin as usize
    }

    fn raise(cells: Cells<'_, Self>, terms: Terms<'_, Self>) {
        let level = Level::new();
        dispatch!(level, simd => raise::<_, f64x2<_>, i64x2<_>>(simd, cells, terms));
    }
}

impl Lane for i32 {
    type Origin = i32;
    const UNREACHED: Self = -(1 << 28);
    const FORBIDDEN: Self = -(1 << 29);
    const NO_OFFSET: Self = 0;

    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    fn origin(value: usize) -> i32 {
        value as i32
    }

    #[allow(clippy::cast_sign_loss)]
    fn origin_value(origin: i32) -> usize {
        origin as usize
    }

    fn raise(cells: Cells<'_, Self>, terms: Terms<'_, Self>) {
        let level = Level::new();
        dispatch!(level, simd => raise::<_, i32x4<_>, i32x4<_>>(simd, cells, terms));
    }
}

#[simd]
fn raise<S, V, O>(simd: S, cells: Cells<'_, V::Element>, terms: Terms<'_, V::Element>)
where
    S: Simd,
    V: SimdBase<S>,
    V::Element: Lane<Origin = O::Element>,
    V::Mask: Select<V> + Select<O>,
    O: SimdBase<S>,
{
    let base = V::splat(simd, terms.base);
    let stem_offset = V::splat(simd, terms.stem_offset);
    let length_offset = V::splat(simd, terms.length_offset);
    let origin = O::splat(simd, terms.origin);

    for (((scores, origins), stems), lengths) in cells
        .scores
        .chunks_exact_mut(V::LEN)
        .zip(cells.origins.chunks_exact_mut(V::LEN))
        .zip(terms.stems.chunks_exact(V::LEN))
        .zip(terms.lengths.chunks_exact(V::LEN))
    {
        // This grouping is part of the result: `f64` addition is not associative.
        let candidates = base
            + ((V::from_slice(simd, stems) + stem_offset)
                + (V::from_slice(simd, lengths) + length_offset));
        let current = V::from_slice(simd, scores);
        let better = candidates.simd_gt(current);
        if better.any_true() {
            better.select(candidates, current).store_slice(scores);
            better
                .select(origin, O::from_slice(simd, origins))
                .store_slice(origins);
        }
    }
}

/// Length-dependent terms for each left padding, in slot order.
#[derive(Clone, Copy)]
pub(crate) struct LengthTerms<L>([L; WINDOW]);

impl<L: Lane> LengthTerms<L> {
    pub(crate) const FORBIDDEN: Self = Self([L::FORBIDDEN; WINDOW]);

    pub(crate) const fn set(&mut self, left_padding: usize, term: L) {
        self.0[WINDOW - 1 - left_padding] = term;
    }

    pub(crate) const fn get(&self, left_padding: usize) -> L {
        self.0[WINDOW - 1 - left_padding]
    }
}

/// Scores that depend on a pair and the bases just inside it.
///
/// Those two bases on the right side form a context, and every context has one
/// row of terms over all left ends.
pub(crate) struct StemTerms<L> {
    stride: usize,
    terms: Vec<L>,
    /// Row of the context at each right end.
    rows: Vec<usize>,
}

impl<L: Lane> StemTerms<L> {
    /// Tabulates `term(left, right)`, which may read only the bases at `left`,
    /// `left + 1`, `right - 1`, and `right`.
    pub(crate) fn new(bases: &[Base], term: impl Fn(usize, usize) -> L) -> Self {
        let stride = PADDING + bases.len();
        let mut terms = Vec::new();
        let mut contexts = [[None; 5]; 5];
        let mut rows = vec![0; bases.len()];
        for right in 1..bases.len() {
            let context = &mut contexts[bases[right - 1] as usize][bases[right] as usize];
            rows[right] = *context.get_or_insert_with(|| {
                let row = terms.len() / stride;
                terms.resize(terms.len() + PADDING, L::FORBIDDEN);
                terms.extend((0..bases.len()).map(|left| {
                    if left + 1 < bases.len() && bases[left].can_pair(bases[right]) {
                        term(left, right)
                    } else {
                        L::FORBIDDEN
                    }
                }));
                row
            });
        }
        Self {
            stride,
            terms,
            rows,
        }
    }

    pub(crate) fn row(&self, right: usize) -> &[L] {
        &self.terms[self.rows[right] * self.stride..][..self.stride]
    }

    /// Returns the term of one pair, or `None` when its bases cannot pair.
    pub(crate) fn get(&self, left: usize, right: usize) -> Option<L> {
        let term = self.row(right)[PADDING + left];
        (term > L::FORBIDDEN).then_some(term)
    }
}

/// Best candidate for each left end, in rows that are reused cyclically.
pub(crate) struct DenseRows<L: Lane> {
    stride: usize,
    row_count: usize,
    scores: Vec<L>,
    origins: Vec<L::Origin>,
    /// One past the last step that touched each block, or zero.
    last_touch: Vec<usize>,
}

impl<L: Lane> DenseRows<L> {
    /// `row_count` must be a power of two.
    pub(crate) fn new(length: usize, row_count: usize) -> Self {
        debug_assert!(row_count.is_power_of_two());
        let stride = (PADDING + length).next_multiple_of(BLOCK);
        Self {
            stride,
            row_count,
            scores: vec![L::UNREACHED; stride * row_count],
            origins: vec![L::Origin::default(); stride * row_count],
            last_touch: vec![0; stride / BLOCK],
        }
    }

    /// Returns a row of forbidden terms laid out like the rows of [`StemTerms`].
    pub(crate) fn forbidden_terms(&self) -> Vec<L> {
        vec![L::FORBIDDEN; self.stride]
    }

    /// Position of a left end in a row of terms.
    pub(crate) const fn term_index(left: usize) -> usize {
        PADDING + left
    }

    fn slot(&self, row: usize, left: usize) -> usize {
        (row & (self.row_count - 1)) * self.stride + PADDING + left
    }

    /// Records that step `step` may raise cells left of `inner`. Calls
    /// `first_touch` with the left ends of every block new to this step.
    pub(crate) fn touch(
        &mut self,
        inner: usize,
        step: usize,
        mut first_touch: impl FnMut(std::ops::Range<usize>),
    ) {
        let end = PADDING + inner;
        for block in [(end - WINDOW) / BLOCK, (end - 1) / BLOCK] {
            if self.last_touch[block] != step + 1 {
                self.last_touch[block] = step + 1;
                let start = block * BLOCK;
                first_touch(start.saturating_sub(PADDING)..(start + BLOCK).saturating_sub(PADDING));
            }
        }
    }

    /// Raises one cell of `row`, keeping the earlier candidate on ties.
    pub(crate) fn raise(&mut self, row: usize, left: usize, score: L, origin: usize) {
        let slot = self.slot(row, left);
        if score > self.scores[slot] {
            self.scores[slot] = score;
            self.origins[slot] = L::origin(origin);
        }
    }

    /// Raises the cells of `row` whose left padding before `inner` lies in
    /// `paddings`, keeping earlier candidates on ties.
    ///
    /// The range grows to whole vectors, so `lengths` must forbid any padding
    /// past its end that is not a candidate.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn raise_run(
        &mut self,
        row: usize,
        inner: usize,
        paddings: std::ops::Range<usize>,
        base: L,
        (stems, stem_offset): (&[L], L),
        (lengths, length_offset): (&LengthTerms<L>, L),
        origin: usize,
    ) {
        /// Lanes of the widest vector used by any [`Lane`].
        const MAX_LANES: usize = 4;

        let count = paddings.len().next_multiple_of(MAX_LANES);
        let length_start = WINDOW - paddings.start - count;
        let stem_start = inner + length_start;
        let start = (row & (self.row_count - 1)) * self.stride + stem_start;
        L::raise(
            Cells {
                scores: &mut self.scores[start..start + count],
                origins: &mut self.origins[start..start + count],
            },
            Terms {
                base,
                stems: &stems[stem_start..stem_start + count],
                stem_offset,
                lengths: &lengths.0[length_start..length_start + count],
                length_offset,
                origin: L::origin(origin),
            },
        );
    }

    /// Empties `row`, passing each reached left end with its score and origin.
    ///
    /// Only blocks touched at or after step `oldest` are searched.
    pub(crate) fn drain(
        &mut self,
        row: usize,
        oldest: usize,
        mut visit: impl FnMut(usize, L, usize),
    ) {
        let start = (row & (self.row_count - 1)) * self.stride;
        let (scores, _) = self.scores[start..start + self.stride].as_chunks_mut::<BLOCK>();
        let (origins, _) = self.origins[start..start + self.stride].as_chunks::<BLOCK>();
        for (block, (scores, origins)) in scores.iter_mut().zip(origins).enumerate() {
            if self.last_touch[block] <= oldest {
                continue;
            }
            for (offset, (score, &origin)) in scores.iter_mut().zip(origins).enumerate() {
                if *score > L::UNREACHED {
                    visit(
                        block * BLOCK + offset - PADDING,
                        *score,
                        L::origin_value(origin),
                    );
                    *score = L::UNREACHED;
                }
            }
        }
    }
}

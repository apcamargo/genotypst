//! JSON output serialization for alignment results.

use fearless_simd::{Level, Simd, dispatch, i16x8, i32x4, prelude::*, u8x16, u32x4};
use fearless_simd_macros::simd;
use serde::Serialize;
use serde::ser::{SerializeSeq, Serializer};
use std::io::Write;

use crate::alignment::{AlignedPair, AlignmentResult, TracebackPath};

/// Serialize an alignment result into the JSON payload expected by Typst.
pub(crate) fn serialize_alignment_result(
    result: &AlignmentResult,
) -> Result<Vec<u8>, serde_json::Error> {
    let mut json = serde_json::to_vec(&AlignmentResultOutputRef {
        alignment_score: result.final_score,
        alignments: AlignmentsRef(&result.alignments),
        traceback_paths: TracebackPathsRef(&result.traceback_paths),
    })?;

    // The DP matrix holds almost all of the payload, so its dense row-major
    // arrays are formatted here instead of cell by cell through serde.
    let matrix = &result.matrix;
    let level = Level::new();
    json.pop();
    write!(
        json,
        ",\"dp_matrix\":{{\"rows\":{},\"cols\":{},\"scores\":[",
        matrix.rows, matrix.cols
    )
    .map_err(serde_json::Error::io)?;
    dispatch!(level, simd => append_scores(simd, &mut json, &matrix.scores));
    json.extend_from_slice(b"],\"arrow_bits\":[");
    dispatch!(level, simd => append_digits(simd, &mut json, &matrix.arrow_bits));
    json.extend_from_slice(b"]}}");
    Ok(json)
}

/// Appends comma-separated integers, converting four scores to decimal at once.
#[simd]
fn append_scores<S: Simd>(simd: S, json: &mut Vec<u8>, scores: &[i32]) {
    /// Longest `i32` with its comma.
    const MAX_TOKEN_LEN: usize = "-2147483648,".len();
    /// Every token is written as a whole `u64`, then overlapped by the next.
    const WRITE_LEN: usize = 8;
    /// Largest magnitude handled by the four-digit conversion.
    const MAX_FOUR_DIGITS: u32 = 9_999;

    let mut end = json.len();
    json.resize(end + scores.len() * MAX_TOKEN_LEN + WRITE_LEN, 0);

    for chunk in scores.chunks(4) {
        let mut lanes = [0; 4];
        lanes[..chunk.len()].copy_from_slice(chunk);
        let magnitudes = i32x4::load_array(simd, lanes).abs();
        let unsigned: u32x4<S> = magnitudes.bitcast();
        if unsigned.simd_gt(MAX_FOUR_DIGITS).any_true() {
            for score in chunk {
                let token = format!("{score},");
                json[end..end + token.len()].copy_from_slice(token.as_bytes());
                end += token.len();
            }
            continue;
        }

        // Split each lane into two-digit halves, then each half into digits.
        // The multiply-shift pairs are exact divisions by 100 and 10 here.
        let hundreds = (magnitudes * 5243) >> 19;
        let halves: i16x8<S> = (hundreds | ((magnitudes - hundreds * 100) << 16)).bitcast();
        let tens = (halves * 103) >> 10;
        let digits: u32x4<S> = (tens | ((halves - tens * 10) << 8)).bitcast();

        // Each lane now holds its digits in text order from the lowest byte.
        for (&score, digits) in chunk.iter().zip(digits.to_array()) {
            // The marker bit keeps the last digit when every digit is zero.
            let leading_zeros = (digits | 1 << 24).trailing_zeros() / 8;
            let text = u64::from(digits | u32::from_le_bytes(*b"0000")) | u64::from(b',') << 32;
            let mut token = text >> (8 * leading_zeros);
            let mut token_len = 5 - leading_zeros as usize;
            if score < 0 {
                token = token << 8 | u64::from(b'-');
                token_len += 1;
            }
            json[end..end + WRITE_LEN].copy_from_slice(&token.to_le_bytes());
            end += token_len;
        }
    }
    // Drop the unused space and the trailing comma.
    json.truncate(end - usize::from(!scores.is_empty()));
}

/// Appends comma-separated integers that are all below 10.
#[simd]
fn append_digits<S: Simd>(simd: S, json: &mut Vec<u8>, digits: &[u8]) {
    let zeros = u8x16::splat(simd, b'0');
    let commas = u8x16::splat(simd, b',');
    let start = json.len();
    json.resize(start + 2 * digits.len(), b',');

    let (chunks, rest) = digits.as_chunks::<16>();
    let (pairs, rest_pairs) = json[start..].as_chunks_mut::<32>();
    for (chunk, pair) in chunks.iter().zip(pairs) {
        let (low, high) = (u8x16::load_array_ref(simd, chunk) | zeros).interleave(commas);
        low.store_slice(&mut pair[..16]);
        high.store_slice(&mut pair[16..]);
    }
    for (&digit, pair) in rest.iter().zip(rest_pairs.as_chunks_mut::<2>().0) {
        pair[0] = b'0' | digit;
    }
    // Drop the trailing comma.
    json.truncate(json.len() - usize::from(!digits.is_empty()));
}

#[derive(Serialize)]
struct AlignmentResultOutputRef<'a> {
    alignment_score: i32,
    alignments: AlignmentsRef<'a>,
    traceback_paths: TracebackPathsRef<'a>,
}

struct AlignmentsRef<'a>(&'a [AlignedPair]);

impl Serialize for AlignmentsRef<'_> {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        let mut seq = serializer.serialize_seq(Some(self.0.len()))?;
        for pair in self.0 {
            seq.serialize_element(&AlignmentOutputRef {
                seq1: &pair.seq1_aligned,
                seq2: &pair.seq2_aligned,
            })?;
        }
        seq.end()
    }
}

#[derive(Serialize)]
struct AlignmentOutputRef<'a> {
    seq1: &'a str,
    seq2: &'a str,
}

struct TracebackPathsRef<'a>(&'a [TracebackPath]);

impl Serialize for TracebackPathsRef<'_> {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        let mut seq = serializer.serialize_seq(Some(self.0.len()))?;
        for path in self.0 {
            seq.serialize_element(&TracebackPathRef(path))?;
        }
        seq.end()
    }
}

struct TracebackPathRef<'a>(&'a TracebackPath);

impl Serialize for TracebackPathRef<'_> {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        let mut seq = serializer.serialize_seq(Some(self.0.steps.len()))?;
        for step in &self.0.steps {
            seq.serialize_element(&[step.i, step.j])?;
        }
        seq.end()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::aligners::GlobalAligner;
    use crate::alignment::{Arrows, Cell, DPMatrix};
    use crate::scoring::ScoringConfig;
    use serde_json::{Value, json};

    /// Serializes a result holding only `matrix` and returns its `dp_matrix`.
    fn dp_matrix_json(matrix: DPMatrix) -> Value {
        let json = serialize_alignment_result(&AlignmentResult {
            matrix,
            traceback_paths: Vec::new(),
            alignments: Vec::new(),
            final_score: 0,
        })
        .unwrap();
        serde_json::from_slice::<Value>(&json).unwrap()["dp_matrix"].take()
    }

    #[test]
    fn dp_matrix_is_serialized_as_flat_arrays() {
        let aligner = GlobalAligner::new(ScoringConfig::default());
        let output = dp_matrix_json(aligner.align(b"AC", b"AC").unwrap().matrix);

        assert_eq!(
            output,
            json!({
                "rows": 3,
                "cols": 3,
                "scores": [0, -2, -4, -2, 3, 1, -4, 1, 6],
                "arrow_bits": [0, 4, 4, 2, 1, 4, 2, 2, 1],
            })
        );
    }

    #[test]
    fn traceback_paths_are_serialized_as_coordinate_pairs() {
        let aligner = GlobalAligner::new(ScoringConfig::default());
        let result = aligner.align(b"AC", b"AC").unwrap();

        let json = serialize_alignment_result(&result).unwrap();
        let value: Value = serde_json::from_slice(&json).unwrap();
        let traceback_paths = value["traceback_paths"].as_array().unwrap();

        // Check traceback_paths is Vec<Vec<[usize; 2]>>
        assert!(!traceback_paths.is_empty());
        for path in traceback_paths {
            let path = path.as_array().unwrap();
            assert!(!path.is_empty());
            for coord in path {
                assert_eq!(coord.as_array().unwrap().len(), 2);
            }
        }
    }

    #[test]
    fn dp_matrix_arrays_match_their_cells() {
        // Cover every digit count, both signs, and the values around the switch
        // to general formatting, at each position within a vector.
        let mut scores = vec![0, i32::MIN, i32::MAX];
        for power in 0..=9 {
            let value = 10_i32.pow(power);
            scores.extend([value - 1, value, 1 - value, -value]);
        }
        scores.extend(-10_050..=10_050);

        for len in (0..40).chain([scores.len()]) {
            let mut matrix = DPMatrix::new(1, len);
            for (j, &score) in scores[..len].iter().enumerate() {
                matrix.set(
                    0,
                    j,
                    Cell::with_arrows(score, Arrows::from_bits(j as u8 % 8)),
                );
            }
            let output = dp_matrix_json(matrix.clone());

            assert_eq!(output["scores"], json!(matrix.scores));
            assert_eq!(output["arrow_bits"], json!(matrix.arrow_bits));
        }
    }
}

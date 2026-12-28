//! seq-align: Pairwise sequence alignment WASM plugin

// Without this flag, `fearless_simd` silently falls back to scalar code.
#[cfg(all(target_arch = "wasm32", not(target_feature = "simd128")))]
compile_error!("build from the plugin directory so that `.cargo/config.toml` enables `simd128`");

mod aligners;
mod alignment;
mod fill_simd;
mod matrices;
mod output;
mod scoring;

use aligners::{GlobalAligner, LocalAligner};
use matrices::BuiltinMatrix;
use scoring::{AlignmentError, ScoringConfig};
use serde::Deserialize;
#[cfg(target_arch = "wasm32")]
use wasm_minimal_protocol::*;

#[cfg(target_arch = "wasm32")]
initiate_protocol!();

#[derive(Deserialize, Default, Clone, Copy, PartialEq, Eq, Debug)]
#[serde(rename_all = "kebab-case")]
enum AlignMode {
    #[default]
    Global,
    Local,
}

/// Configuration for alignment, deserialized from JSON.
#[derive(Deserialize)]
struct AlignConfig {
    #[serde(default)]
    mode: AlignMode,
    #[serde(default)]
    matrix: Option<BuiltinMatrix>,
    #[serde(default)]
    match_score: Option<i32>,
    #[serde(default)]
    mismatch_score: Option<i32>,
    gap_open: i32,
    gap_extend: i32,
}

impl AlignConfig {
    fn validate(&self) -> Result<(), AlignmentError> {
        let has_matrix = self.matrix.is_some();
        let has_match = self.match_score.is_some();
        let has_mismatch = self.mismatch_score.is_some();

        if has_matrix && (has_match || has_mismatch) {
            return Err(AlignmentError::Other("Cannot use both 'matrix' and 'match_score'/'mismatch_score' - they are mutually exclusive".into()));
        }
        if !has_matrix && has_match != has_mismatch {
            return Err(AlignmentError::Other(
                "Both 'match_score' and 'mismatch_score' are required when not using a matrix"
                    .into(),
            ));
        }
        if !has_matrix && !has_match {
            return Err(AlignmentError::Other("Scoring method required: provide either 'matrix' or both 'match_score' and 'mismatch_score'".into()));
        }
        if self.gap_open != self.gap_extend {
            return Err(AlignmentError::Other(format!(
                "Affine gap penalties not supported: gap_open ({}) must equal gap_extend ({})",
                self.gap_open, self.gap_extend
            )));
        }
        Ok(())
    }
}

/// WASM entry point for sequence alignment (supports both global and local).
///
/// # Arguments
/// * `seq1` - First sequence as UTF-8 bytes
/// * `seq2` - Second sequence as UTF-8 bytes
/// * `config` - JSON-encoded configuration object
///
/// # Returns
/// JSON bytes of the alignment result payload or an error string.
#[cfg_attr(target_arch = "wasm32", wasm_func)]
pub fn align(seq1: &[u8], seq2: &[u8], config: &[u8]) -> Result<Vec<u8>, String> {
    let seq1_str =
        std::str::from_utf8(seq1).map_err(|e| format!("Invalid UTF-8 in seq1: {}", e))?;
    let seq2_str =
        std::str::from_utf8(seq2).map_err(|e| format!("Invalid UTF-8 in seq2: {}", e))?;

    let config: AlignConfig =
        serde_json::from_slice(config).map_err(|e| format!("Invalid config JSON: {}", e))?;

    config.validate().map_err(|e| e.to_string())?;

    let scoring = if let Some(bm) = config.matrix {
        ScoringConfig::with_matrix(bm, config.gap_open, config.gap_extend)
    } else {
        ScoringConfig::linear(
            config
                .match_score
                .expect("match_score must be Some after validation"),
            config
                .mismatch_score
                .expect("mismatch_score must be Some after validation"),
            config.gap_open,
            config.gap_extend,
        )
    };

    let result = match config.mode {
        AlignMode::Global => {
            let aligner = GlobalAligner::new(scoring);
            aligner.align(seq1_str.as_bytes(), seq2_str.as_bytes())
        }
        AlignMode::Local => {
            let aligner = LocalAligner::new(scoring);
            aligner.align(seq1_str.as_bytes(), seq2_str.as_bytes())
        }
    };

    match result {
        Ok(alignment_result) => output::serialize_alignment_result(&alignment_result)
            .map_err(|e| format!("Serialization failed: {}", e)),
        Err(e) => Err(e.to_string()),
    }
}

/// WASM entry point for retrieving built-in scoring matrix data.
///
/// # Arguments
/// * `name` - Matrix name as UTF-8 bytes (e.g., "BLOSUM62")
///
/// # Returns
/// JSON bytes with matrix data (name, alphabet, scores) or an error string.
#[cfg_attr(target_arch = "wasm32", wasm_func)]
pub fn matrix_info(name: &[u8]) -> Result<Vec<u8>, String> {
    let name_str =
        std::str::from_utf8(name).map_err(|e| format!("Invalid UTF-8 in matrix name: {}", e))?;

    let matrix = BuiltinMatrix::from_name(name_str)
        .ok_or_else(|| format!("Unknown matrix name: '{}'", name_str))?;

    // Convert alphabet from Vec<u8> to Vec<String> for JSON output
    let output = serde_json::json!({
        "name": matrix.name(),
        "alphabet": matrix.alphabet().iter().map(|&b| (b as char).to_string()).collect::<Vec<_>>(),
        "scores": matrix.scores()
    });

    serde_json::to_vec(&output).map_err(|e| format!("Serialization failed: {}", e))
}

/// WASM entry point for listing all available scoring matrices.
///
/// # Returns
/// JSON bytes with array of matrix names.
#[cfg_attr(target_arch = "wasm32", wasm_func)]
pub fn list_matrices() -> Result<Vec<u8>, String> {
    let names = BuiltinMatrix::all_names();
    let result = serde_json::json!({ "matrices": names });
    serde_json::to_vec(&result).map_err(|e| format!("Serialization failed: {}", e))
}

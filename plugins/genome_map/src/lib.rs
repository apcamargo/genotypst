//! genome-map: Linear and circular genome map layout and GFF3 parsing WASM plugin

mod circular;
mod circular_labels;
mod feature;
mod geometry;
mod gff;
mod inline;
mod intervals;
mod linear;
mod linear_labels;
#[cfg(test)]
mod testing;
mod tracks;

use serde::Serialize;
use serde::de::DeserializeOwned;

#[cfg(target_arch = "wasm32")]
use wasm_minimal_protocol::*;

#[cfg(target_arch = "wasm32")]
initiate_protocol!();

fn decode<T: DeserializeOwned>(config: &[u8]) -> Result<T, String> {
    serde_json::from_slice(config).map_err(|e| format!("Invalid config JSON: {e}"))
}

fn encode<T: Serialize>(response: &T) -> Result<Vec<u8>, String> {
    serde_json::to_vec(response).map_err(|e| format!("Serialization failed: {e}"))
}

#[cfg_attr(target_arch = "wasm32", wasm_func)]
/// Full layout pipeline for linear maps: track assignment, label placement, and
/// leader routing.
pub fn layout_linear_map(config: &[u8]) -> Result<Vec<u8>, String> {
    encode(&linear::compute_layout(&decode(config)?)?)
}

#[cfg_attr(target_arch = "wasm32", wasm_func)]
/// Full layout pipeline for circular maps: track assignment, radius fitting, label
/// placement, and leader routing.
pub fn layout_circular_map(config: &[u8]) -> Result<Vec<u8>, String> {
    encode(&circular::compute_layout(&decode(config)?)?)
}

#[cfg_attr(target_arch = "wasm32", wasm_func)]
/// Parses GFF3 feature data into genome-map feature dictionaries.
///
/// # Arguments
/// * `data` - GFF3 source as UTF-8 bytes
/// * `config` - JSON-encoded parser filter configuration
///
/// # Returns
/// JSON bytes of genome-map-compatible feature dictionaries or an error string.
pub fn parse_gff(data: &[u8], config: &[u8]) -> Result<Vec<u8>, String> {
    encode(&gff::parse_gff(data, &decode(config)?)?)
}

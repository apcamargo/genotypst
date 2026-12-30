//! Features and label measurements shared by the linear and circular layouts.

use serde::Deserialize;

/// Feature with 1-based inclusive coordinates. On circular maps, `end` exceeds
/// the molecule length when the feature crosses the origin.
#[derive(Debug, Clone, Deserialize)]
pub(crate) struct Feature {
    pub(crate) start: u64,
    pub(crate) end: u64,
    pub(crate) strand: Option<i8>,
    pub(crate) label: Option<FeatureLabel>,
}

impl Feature {
    pub(crate) fn span(&self) -> GenomicSpan {
        GenomicSpan {
            start: self.start - 1,
            end: self.end,
        }
    }
}

/// Zero-based, half-open genomic interval.
#[derive(Debug, Clone, Copy)]
pub(crate) struct GenomicSpan {
    pub(crate) start: u64,
    pub(crate) end: u64,
}

impl GenomicSpan {
    pub(crate) fn len(&self) -> u64 {
        self.end - self.start
    }

    pub(crate) fn middle(&self) -> f64 {
        (self.start + self.end) as f64 / 2.0
    }
}

#[derive(Debug, Clone, Copy, Deserialize)]
pub(crate) struct FeatureLabel {
    pub(crate) width_pt: f64,
    pub(crate) height_pt: f64,
    /// `None` when the label may not be drawn inside its feature.
    pub(crate) inline: Option<InlineText>,
}

/// How a label may be drawn inside its feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "lowercase")]
pub(crate) enum InlineText {
    /// The text can follow the curve of the feature.
    Curved,
    /// The text has to stay straight.
    Straight,
}

#[derive(Debug, Clone, Copy, Deserialize)]
pub(crate) struct LabelSize {
    pub(crate) width_pt: f64,
    pub(crate) height_pt: f64,
}

/// Checks coordinates. Features may span at most `length` positions and must start
/// within them.
pub(crate) fn validate_features(features: &[Feature], length: u64) -> Result<(), String> {
    for (index, feature) in features.iter().enumerate() {
        let is_valid = (1..=length).contains(&feature.start)
            && feature.end >= feature.start
            && feature.end - feature.start < length;
        if !is_valid {
            return Err(format!("features[{index}] does not fit the molecule"));
        }
    }
    Ok(())
}

//! Fit test for labels drawn inside their features.
//!
//! Positions are measured along the track, so the same test serves straight
//! features and features that follow a circle.

use crate::feature::Strand;
use serde::Deserialize;

/// Measurements shared by every inline label of a map.
#[derive(Debug, Clone, Deserialize)]
pub(crate) struct InlineLabelStyle {
    pub(crate) feature_height_pt: f64,
    pub(crate) stroke_thickness_pt: f64,
    /// How far ink extends above the cap height.
    pub(crate) overshoot_above_pt: f64,
    /// How far ink extends below the baseline.
    pub(crate) overshoot_below_pt: f64,
    pub(crate) x_padding_pt: f64,
    pub(crate) y_padding_pt: f64,
}

/// Extent of a feature along its track.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FeatureSpan {
    pub(crate) left: f64,
    pub(crate) right: f64,
    pub(crate) head: f64,
    pub(crate) strand: Option<Strand>,
}

impl FeatureSpan {
    /// Returns how far the outline lies from the edge of the track at the middle of
    /// the feature. It is zero unless the arrowhead reaches the middle.
    pub(crate) fn inset_at_middle(&self, height: f64) -> f64 {
        let to_tip = (self.right - self.left) / 2.0;
        if self.strand.is_none() || self.head <= to_tip {
            return 0.0;
        }
        height / 2.0 * (1.0 - to_tip / self.head)
    }

    /// Returns how far from the edge of the track a point over the middle of the
    /// feature must be to keep a distance to the outline. It never lies inside the
    /// track.
    pub(crate) fn clearance_at_middle(&self, height: f64, distance: f64) -> f64 {
        let to_tip = (self.right - self.left) / 2.0;
        if self.strand.is_none() || self.head <= to_tip {
            return distance;
        }
        // The nearest part of the outline is either the slanted edge or the corner
        // at which the arrowhead starts, which short features have next to their
        // middle.
        let to_corner = self.head - to_tip;
        let slant = (height / 2.0).hypot(self.head);
        let clearance = if distance * height / 2.0 / slant <= to_corner {
            distance * slant / self.head - self.inset_at_middle(height)
        } else {
            (distance * distance - to_corner * to_corner).sqrt()
        };
        clearance.max(0.0)
    }
}

impl InlineLabelStyle {
    pub(crate) fn ink_height(&self, label_height_pt: f64) -> f64 {
        self.overshoot_above_pt + label_height_pt + self.overshoot_below_pt
    }

    /// Returns the padded extent of a label centered on the visible part of its
    /// feature, or `None` if it does not fit.
    ///
    /// The padded label must fit in the rectangular part of the feature, but it
    /// is centered on that part plus half of the arrowhead, since the tip carries
    /// little visual weight. It must also clear the slanted edges of a long
    /// arrowhead. `ink_height` is passed separately
    /// because straight text on a curved feature needs extra room.
    pub(crate) fn padded_extent(
        &self,
        feature: FeatureSpan,
        visible: (f64, f64),
        width: f64,
        ink_height: f64,
    ) -> Option<(f64, f64)> {
        let padded_height = ink_height + 2.0 * self.y_padding_pt;
        if padded_height > self.feature_height_pt - self.stroke_thickness_pt {
            return None;
        }

        let half_stroke = self.stroke_thickness_pt / 2.0;
        let inset = |strand: Strand| {
            if feature.strand == Some(strand) {
                feature.head
            } else {
                half_stroke
            }
        };
        let body_left = visible.0.max(feature.left + inset(Strand::Reverse));
        let body_right = visible.1.min(feature.right - inset(Strand::Forward));
        if width + 2.0 * self.x_padding_pt > body_right - body_left {
            return None;
        }

        let half_head = |strand: Strand| {
            if feature.strand == Some(strand) {
                feature.head / 2.0
            } else {
                0.0
            }
        };
        let center = (visible.0.max(feature.left + half_head(Strand::Reverse))
            + visible.1.min(feature.right - half_head(Strand::Forward)))
            / 2.0;
        let (left, right) = (center - width / 2.0, center + width / 2.0);
        if let Some(strand) = feature.strand {
            // Distance from the tip at which the arrowhead is tall enough for the
            // text. The outline is wider along the slanted edges.
            let slope = 2.0 * feature.head / self.feature_height_pt;
            let clearance = slope * ink_height / 2.0 + half_stroke * (1.0 + slope * slope).sqrt();
            let distance = match strand {
                Strand::Forward => feature.right - right,
                Strand::Reverse => left - feature.left,
            };
            if distance < clearance {
                return None;
            }
        }

        Some((left - self.x_padding_pt, right + self.x_padding_pt))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tests a feature that covers 10 to 50 pt, with an 8 pt tall label.
    fn extent(strand: Option<Strand>, visible: (f64, f64), width: f64) -> Option<(f64, f64)> {
        let style = InlineLabelStyle {
            feature_height_pt: 12.0,
            stroke_thickness_pt: 1.0,
            overshoot_above_pt: 0.5,
            overshoot_below_pt: 1.5,
            x_padding_pt: 2.0,
            y_padding_pt: 0.75,
        };
        let span = FeatureSpan {
            left: 10.0,
            right: 50.0,
            head: 4.0,
            strand,
        };
        style.padded_extent(span, visible, width, 8.0)
    }

    #[test]
    fn outline_is_lower_where_the_arrowhead_covers_the_middle() {
        let inset = |head, strand| {
            let span = FeatureSpan {
                left: 0.0,
                right: 10.0,
                head,
                strand,
            };
            span.inset_at_middle(12.0)
        };
        assert_eq!(inset(4.0, Some(Strand::Forward)), 0.0);
        assert_eq!(inset(10.0, Some(Strand::Forward)), 3.0);
        assert_eq!(inset(10.0, Some(Strand::Reverse)), 3.0);
        assert_eq!(inset(10.0, None), 0.0);
    }

    #[test]
    fn clearance_is_the_distance_to_the_outline() {
        let height = 12.0;
        for width in [0.5, 2.0, 4.0, 7.0, 10.0, 16.0, 40.0] {
            for head in [width, width * 0.6, width * 0.3] {
                for distance in [0.0, 1.0, 3.5, 8.0] {
                    let span = FeatureSpan {
                        left: 0.0,
                        right: width,
                        head,
                        strand: Some(Strand::Forward),
                    };
                    let y = span.clearance_at_middle(height, distance);
                    // Distance to points along the upper edge of the outline.
                    let nearest = (0..=20_000)
                        .map(|step| {
                            let x = width * f64::from(step) / 20_000.0;
                            let below = (x - (width - head)).max(0.0) / head * height / 2.0;
                            (x - width / 2.0).hypot(y + below)
                        })
                        .fold(f64::INFINITY, f64::min);
                    let is_exact = (nearest - distance).abs() < 1e-3;
                    assert!(
                        is_exact || (y == 0.0 && nearest > distance),
                        "{width} {head} {distance}: {nearest}"
                    );
                }
            }
        }
    }

    #[test]
    fn centers_a_label_that_fits() {
        assert_eq!(extent(None, (10.0, 50.0), 20.0), Some((18.0, 42.0)));
    }

    #[test]
    fn centers_on_the_body_and_half_of_the_arrowhead() {
        // The arrowhead is 4 pt long.
        let whole = (10.0, 50.0);
        assert_eq!(
            extent(Some(Strand::Forward), whole, 20.0),
            Some((17.0, 41.0))
        );
        assert_eq!(
            extent(Some(Strand::Reverse), whole, 20.0),
            Some((19.0, 43.0))
        );
        // The arrowhead does not matter if it is clipped away.
        assert_eq!(
            extent(Some(Strand::Forward), (10.0, 40.0), 10.0),
            Some((18.0, 32.0))
        );
    }

    #[test]
    fn rejects_labels_that_reach_the_outline_or_arrowhead() {
        let fits = |strand, width| extent(strand, (10.0, 50.0), width).is_some();
        assert!(fits(None, 35.0));
        assert!(!fits(None, 35.1));
        assert!(!fits(Some(Strand::Reverse), 35.0));

        // The body is 35.5 pt long, and the label needs 4 pt of padding.
        assert!(fits(Some(Strand::Forward), 31.5));
        assert!(!fits(Some(Strand::Forward), 31.6));
    }

    #[test]
    fn centers_on_the_visible_part_of_a_clipped_feature() {
        assert_eq!(extent(None, (30.0, 50.0), 10.0), Some((33.0, 47.0)));
        assert_eq!(extent(None, (30.0, 50.0), 20.0), None);
    }
}

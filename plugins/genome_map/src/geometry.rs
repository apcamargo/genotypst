//! Plane geometry for circular layouts.
//!
//! Points are relative to the map center, with y pointing down. Angles are in
//! radians, clockwise from 12 o'clock.

pub(crate) type Point = (f64, f64);

pub(crate) fn polar(radius: f64, angle: f64) -> Point {
    let (sin, cos) = angle.sin_cos();
    (radius * sin, -radius * cos)
}

pub(crate) fn distance(a: Point, b: Point) -> f64 {
    (b.0 - a.0).hypot(b.1 - a.1)
}

/// Returns the point at fraction `t` of a segment, which is exact at both ends.
pub(crate) fn interpolate(from: Point, to: Point, t: f64) -> Point {
    (from.0 * (1.0 - t) + to.0 * t, from.1 * (1.0 - t) + to.1 * t)
}

/// Returns half the width of a circle at height `y`, or zero beyond its poles.
pub(crate) fn half_chord(radius: f64, y: f64) -> f64 {
    (radius * radius - y * y).max(0.0).sqrt()
}

/// Returns the distance from the origin to the closest point of a segment.
pub(crate) fn distance_to_origin(from: Point, to: Point) -> f64 {
    let (dx, dy) = (to.0 - from.0, to.1 - from.1);
    let squared_length = dx * dx + dy * dy;
    let t = if squared_length > 0.0 {
        (-(from.0 * dx + from.1 * dy) / squared_length).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let closest = interpolate(from, to, t);
    closest.0.hypot(closest.1)
}

pub(crate) fn segments_cross(a: (Point, Point), b: (Point, Point)) -> bool {
    let side = |line: (Point, Point), point: Point| {
        (line.1.0 - line.0.0) * (point.1 - line.0.1) - (line.1.1 - line.0.1) * (point.0 - line.0.0)
    };
    side(a, b.0) * side(a, b.1) < 0.0 && side(b, a.0) * side(b, a.1) < 0.0
}

/// Segment or ray, prepared for repeated comparisons with boxes.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Line {
    from: Point,
    /// Reciprocals of the horizontal and vertical lengths of one unit.
    inverse: Point,
    /// Length in units.
    reach: f64,
}

impl Line {
    /// Returns a segment. Positions along it go from 0 to 1.
    pub(crate) fn segment(from: Point, to: Point) -> Self {
        Self::new(from, (to.0 - from.0, to.1 - from.1), 1.0)
    }

    /// Returns a ray from the origin. Positions along it are distances.
    #[cfg(test)]
    pub(crate) fn ray(angle: f64) -> Self {
        Self::ray_dir(polar(1.0, angle))
    }

    pub(crate) fn ray_dir(direction: Point) -> Self {
        Self::new((0.0, 0.0), direction, f64::INFINITY)
    }

    fn new(from: Point, unit: Point, reach: f64) -> Self {
        // Reciprocals must stay finite, so that a box edge in line with the start
        // does not give an undefined product.
        let invert = |length: f64| length.abs().max(1e-12).copysign(length).recip();
        Self {
            from,
            inverse: (invert(unit.0), invert(unit.1)),
            reach,
        }
    }
}

/// Axis-aligned box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rect {
    pub(crate) left: f64,
    pub(crate) top: f64,
    pub(crate) right: f64,
    pub(crate) bottom: f64,
}

impl Rect {
    /// Returns the smallest box that holds two points.
    pub(crate) fn around(a: Point, b: Point) -> Self {
        Self {
            left: a.0.min(b.0),
            top: a.1.min(b.1),
            right: a.0.max(b.0),
            bottom: a.1.max(b.1),
        }
    }

    pub(crate) fn centered(width: f64, height: f64) -> Self {
        Self {
            left: -width / 2.0,
            top: -height / 2.0,
            right: width / 2.0,
            bottom: height / 2.0,
        }
    }

    pub(crate) fn center(&self) -> Point {
        (
            (self.left + self.right) / 2.0,
            (self.top + self.bottom) / 2.0,
        )
    }

    /// Returns the positions at which a line enters and leaves the box.
    pub(crate) fn clip(&self, line: &Line) -> Option<(f64, f64)> {
        let left = (self.left - line.from.0) * line.inverse.0;
        let right = (self.right - line.from.0) * line.inverse.0;
        let top = (self.top - line.from.1) * line.inverse.1;
        let bottom = (self.bottom - line.from.1) * line.inverse.1;
        let start = left.min(right).max(top.min(bottom)).max(0.0);
        let end = left.max(right).min(top.max(bottom)).min(line.reach);
        (end > start).then_some((start, end))
    }

    pub(crate) fn translate(&self, (x, y): Point) -> Self {
        Self {
            left: self.left + x,
            top: self.top + y,
            right: self.right + x,
            bottom: self.bottom + y,
        }
    }

    pub(crate) fn inflate(&self, x: f64, y: f64) -> Self {
        Self {
            left: self.left - x,
            top: self.top - y,
            right: self.right + x,
            bottom: self.bottom + y,
        }
    }

    /// Extends the box to a point.
    pub(crate) fn include(&self, (x, y): Point) -> Self {
        Self {
            left: self.left.min(x),
            top: self.top.min(y),
            right: self.right.max(x),
            bottom: self.bottom.max(y),
        }
    }

    pub(crate) fn intersects(&self, other: &Self) -> bool {
        self.left < other.right
            && other.left < self.right
            && self.top < other.bottom
            && other.top < self.bottom
    }

    pub(crate) fn union(&self, other: &Self) -> Self {
        Self {
            left: self.left.min(other.left),
            top: self.top.min(other.top),
            right: self.right.max(other.right),
            bottom: self.bottom.max(other.bottom),
        }
    }

    /// Distance from the origin to the farthest corner of the box.
    pub(crate) fn max_radius(&self) -> f64 {
        self.left
            .abs()
            .max(self.right.abs())
            .hypot(self.top.abs().max(self.bottom.abs()))
    }

    /// Distance from the origin to the nearest point of the box.
    #[cfg(test)]
    pub(crate) fn min_radius(&self) -> f64 {
        self.left
            .max(-self.right)
            .max(0.0)
            .hypot(self.top.max(-self.bottom).max(0.0))
    }
}

/// Box rotated about its center.
#[derive(Debug, Clone, Copy)]
pub(crate) struct RotatedBox {
    center: Point,
    /// Box relative to its center, before the rotation.
    rect: Rect,
    sin: f64,
    cos: f64,
}

impl RotatedBox {
    pub(crate) fn new(center: Point, width: f64, height: f64, angle: f64) -> Self {
        let (sin, cos) = angle.sin_cos();
        Self {
            center,
            rect: Rect::centered(width, height),
            sin,
            cos,
        }
    }

    /// Returns upright boxes that cover the box closely, one after the other along its
    /// width.
    pub(crate) fn cover(&self) -> Vec<Rect> {
        let (width, height) = (
            self.rect.right - self.rect.left,
            self.rect.bottom - self.rect.top,
        );
        let count = (width / height).ceil().max(1.0) as usize;
        let step = width / count as f64;
        // Extent of each part along the horizontal and vertical axes.
        let (sin, cos) = (self.sin.abs(), self.cos.abs());
        let part = Rect::centered(step * cos + height * sin, step * sin + height * cos);
        (0..count)
            .map(|index| {
                let offset = self.rect.left + (index as f64 + 0.5) * step;
                part.translate((
                    self.center.0 + offset * self.cos,
                    self.center.1 + offset * self.sin,
                ))
            })
            .collect()
    }

    /// Returns the fractions of a segment that lie inside the box.
    pub(crate) fn clip(&self, from: Point, to: Point) -> Option<(f64, f64)> {
        let local = |point: Point| {
            let (x, y) = (point.0 - self.center.0, point.1 - self.center.1);
            (x * self.cos + y * self.sin, y * self.cos - x * self.sin)
        };
        self.rect.clip(&Line::segment(local(from), local(to)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn interpolation_is_exact_at_both_ends() {
        for step in 0..64 {
            let angle = f64::from(step) * 0.1;
            let (from, to) = (polar(40.0, angle), polar(170.0, angle));
            assert_eq!(interpolate(from, to, 0.0), from);
            assert_eq!(interpolate(from, to, 1.0), to);
        }
    }

    #[test]
    fn clips_segments_to_rotated_boxes() {
        let target = RotatedBox::new((0.0, 0.0), 8.0, 2.0, 0.0);
        assert_eq!(target.clip((-8.0, 0.0), (8.0, 0.0)), Some((0.25, 0.75)));
        assert_eq!(target.clip((-8.0, 2.0), (8.0, 2.0)), None);

        let target = RotatedBox::new((0.0, 0.0), 8.0, 2.0, FRAC_PI_2);
        let (start, end) = target.clip((-8.0, 0.0), (8.0, 0.0)).unwrap();
        assert!((start - 0.4375).abs() < 1e-9 && (end - 0.5625).abs() < 1e-9);
    }

    #[test]
    fn upright_boxes_cover_rotated_ones() {
        for step in 0..16 {
            let angle = f64::from(step) * 0.4;
            let (sin, cos) = angle.sin_cos();
            let cover = RotatedBox::new((30.0, -20.0), 24.0, 7.0, angle).cover();
            for (x, y) in [
                (-11.9, -3.4),
                (-6.0, 3.4),
                (0.0, 0.0),
                (5.0, -3.4),
                (11.9, 3.4),
            ] {
                let point = (30.0 + x * cos - y * sin, -20.0 + x * sin + y * cos);
                let dot = Rect::around(point, point).inflate(1e-3, 1e-3);
                assert!(cover.iter().any(|rect| rect.intersects(&dot)), "{angle}");
            }
        }
        let upright = RotatedBox::new((0.0, 0.0), 24.0, 8.0, 0.0).cover();
        assert_eq!(upright.len(), 3);
        assert_eq!((upright[0].left, upright[2].right), (-12.0, 12.0));
    }

    #[test]
    fn clips_rays_to_boxes() {
        let target = Rect::centered(4.0, 2.0).translate((10.0, 0.0));
        let (start, end) = target.clip(&Line::ray(FRAC_PI_2)).unwrap();
        assert!((start - 8.0).abs() < 1e-9 && (end - 12.0).abs() < 1e-9);
        assert_eq!(target.clip(&Line::ray(-FRAC_PI_2)), None);
        assert_eq!(target.clip(&Line::ray(0.0)), None);

        let above = Rect::centered(4.0, 2.0).translate((0.0, -10.0));
        assert!(above.clip(&Line::ray(0.0)).is_some());
    }

    #[test]
    fn measures_segment_distance_to_origin() {
        assert_eq!(distance_to_origin((-5.0, 3.0), (5.0, 3.0)), 3.0);
        assert_eq!(distance_to_origin((3.0, 4.0), (6.0, 8.0)), 5.0);
    }

    #[test]
    fn detects_crossing_segments() {
        let diagonal = ((0.0, 0.0), (2.0, 2.0));
        assert!(segments_cross(diagonal, ((0.0, 2.0), (2.0, 0.0))));
        assert!(!segments_cross(diagonal, ((3.0, 0.0), (3.0, 5.0))));
    }
}

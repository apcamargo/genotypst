//! Interval helpers shared by the linear and circular layouts.

pub(crate) const EPSILON_PT: f64 = 1e-9;

/// Returns the parts of a line that no blocked interval covers.
///
/// Blocked intervals must be sorted by start and clipped to the line. Positions
/// are measured along the line, so its direction on the page does not matter.
pub(crate) fn visible_intervals<I>(
    line_start: f64,
    line_end: f64,
    blocked: I,
) -> impl Iterator<Item = (f64, f64)>
where
    I: IntoIterator<Item = (f64, f64)>,
{
    let mut blocked = blocked.into_iter().fuse();
    let mut cursor = line_start;

    std::iter::from_fn(move || {
        for (blocked_start, blocked_end) in blocked.by_ref() {
            let start = cursor;
            cursor = cursor.max(blocked_end);
            if blocked_start > start + EPSILON_PT {
                return Some((start, blocked_start));
            }
        }
        let start = cursor;
        cursor = cursor.max(line_end);
        (line_end > start + EPSILON_PT).then_some((start, line_end))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visible_intervals_merge_overlapping_blocks() {
        let visible: Vec<_> =
            visible_intervals(0.0, 10.0, [(1.0, 4.0), (2.0, 3.0), (3.5, 6.0)]).collect();
        assert_eq!(visible, vec![(0.0, 1.0), (6.0, 10.0)]);
    }

    #[test]
    fn visible_intervals_are_empty_when_the_line_is_covered() {
        assert!(visible_intervals(0.0, 10.0, [(0.0, 10.0)]).next().is_none());
        assert!(visible_intervals(5.0, 5.0, []).next().is_none());
    }
}

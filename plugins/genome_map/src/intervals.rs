//! Interval helpers shared by the linear and circular layouts.

pub(crate) const EPSILON_PT: f64 = 1e-9;

/// Returns the parts of a line that no blocked interval covers.
///
/// Blocked intervals must be sorted by start and clipped to the line. Positions
/// are measured along the line, so its direction on the page does not matter.
pub(crate) fn visible_intervals<I>(line_start: f64, line_end: f64, blocked: I) -> Vec<(f64, f64)>
where
    I: IntoIterator<Item = (f64, f64)>,
{
    let mut visible = Vec::new();
    let mut cursor = line_start;

    for (blocked_start, blocked_end) in blocked {
        if blocked_start > cursor + EPSILON_PT {
            visible.push((cursor, blocked_start));
        }
        cursor = cursor.max(blocked_end);
    }

    if line_end > cursor + EPSILON_PT {
        visible.push((cursor, line_end));
    }

    visible
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visible_intervals_merge_overlapping_blocks() {
        let visible = visible_intervals(0.0, 10.0, [(1.0, 4.0), (2.0, 3.0), (3.5, 6.0)]);
        assert_eq!(visible, vec![(0.0, 1.0), (6.0, 10.0)]);
    }

    #[test]
    fn visible_intervals_are_empty_when_the_line_is_covered() {
        assert!(visible_intervals(0.0, 10.0, [(0.0, 10.0)]).is_empty());
        assert!(visible_intervals(5.0, 5.0, []).is_empty());
    }
}

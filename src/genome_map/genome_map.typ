#import "../common/axis_scale.typ": (
  _default-axis-label-gap, _default-scale-label-gap,
)
#import "../common/colors.typ": _light-gray
#import "../common/strokes.typ": _default-axis-stroke, _default-outline-stroke
#import "./genome_map_circular.typ": _render-circular-map
#import "./genome_map_linear.typ": _render-linear-map

/// Renders a linear genome map with optional feature labels, a coordinate axis,
/// and a scale bar.
///
/// Each feature dictionary in the input array can have the following fields: start (int): Feature start coordinate (required, 1-indexed inclusive), end (int): Feature end coordinate (required, 1-indexed inclusive), strand (int, str, none): Feature direction (1 or -1, "+" or "-", none draws a block), label (content, str, none): Label text, color (color, none): Fill color (none uses default-color).
///
/// Features may be given in either coordinate order and are normalized to an
/// inclusive interval before rendering.
///
/// Labels are drawn above the tracks. Features that moved down because of an overlap
/// and reverse features below the backbone have their labels below the tracks. A
/// label also switches sides when another feature is in the way of its leader.
/// Features on additional tracks only push away the labels next to them.
///
/// - features (array): Feature dictionaries to render.
/// - width (length, auto, ratio, relative): Total map width (default: 100%).
/// - start (int, auto): 1-indexed inclusive region start coordinate. `auto`
///   uses the minimum feature start (default: auto).
/// - end (int, auto): 1-indexed inclusive region end coordinate. `auto` uses
///   the maximum feature end (default: auto).
/// - strand-layout (str): "middle" places features on one shared track. "separate-strands" places forward features above the backbone and reverse features below it (default: "middle").
/// - resolve-overlaps (bool): Whether to move overlapping features to additional tracks. The shorter feature moves up if it is on the forward strand and down if it is on the reverse strand (default: true).
/// - max-overlap (ratio): Largest overlap allowed between features on the same track, relative to the shorter feature. Only used when `resolve-overlaps` is true (default: 12.5%).
/// - feature-height (length): Feature block height (default: 12pt).
/// - head-length (length, auto): Arrowhead length (default: auto).
/// - min-head-length (length): Minimum arrowhead length (default: 3.5pt).
/// - track-gap (length): Gap between tracks (default: 4pt).
/// - default-color (color): Default feature fill (default: light gray).
/// - inline-labels (bool): Whether to draw labels inside their features when they fit with some padding. Other labels are drawn off the tracks, including those that another feature would touch and those of features without an opaque fill (default: false).
/// - label-color (color, auto, none): Feature label color. `none` inherits from the document. `auto` does the same, but switches inline labels to black or white when the document color has too little contrast with the feature. Colors set within a label take precedence (default: none).
/// - feature-stroke (stroke, none): Stroke for feature outlines. `none` hides them (default: 0.75pt black, mitered).
/// - backbone-stroke (stroke, auto, none): Stroke for the line that represents the molecule. `auto` uses `feature-stroke`, and `none` hides it (default: auto).
/// - label-leader-stroke (stroke, none): Stroke for label leader lines and underlines. `none` hides them (default: 0.75pt black, butt caps).
/// - axis-stroke (stroke, none): Stroke for the coordinate axis and its ticks. `none` hides them (default: 0.75pt black, butt caps). Tick labels always inherit the ambient text color.
/// - label-size (length): Label font size (default: 0.85em).
/// - label-horizontal-gap (length): Horizontal spacing between labels (default: 1.5pt).
/// - label-vertical-gap (length): Vertical gap between label levels. Leaders can disappear between levels when it is less than about half the label size (default: 0.8em).
/// - label-leader-distance (length): Extra horizontal spacing kept between label leaders and nearby labels (default: 0.7pt).
/// - label-leader-offset (length): Vertical gap between features and their label leaders (default: 4.5pt).
/// - label-track-gap (length): Gap between the labels and the tracks (default: 4.5pt).
/// - show-scale-bar (bool): Whether to draw a scale bar (default: false).
/// - scale-length (auto, int, float): Requested scale-bar length. Positive when specified (default: auto).
/// - scale-min-auto-width (length): Minimum auto-selected scale-bar width when space allows (default: 2.5em).
/// - unit (str, none): Optional unit suffix for the scale bar and coordinate axis (default: none).
/// - show-coordinate-axis (bool): Whether to draw the coordinate axis (default: false).
/// - axis-gap (length): Gap between the tracks, including labels below them, and the coordinate axis (default: 6pt).
/// - axis-tick-length (length): Coordinate-axis tick length (default: 5pt).
/// - axis-label-size (length): Coordinate-axis tick-label size (default: 0.85em).
/// - axis-label-gap (length): Gap between the axis ticks and their labels (default: 2.5pt).
/// - scale-stroke (stroke, none): Stroke for the scale bar and its ticks. `none` hides them (default: 0.75pt black, butt caps).
/// - scale-gap (length): Vertical gap above the scale bar (default: 6pt).
/// - scale-tick-length (length): Scale-bar tick length (default: 5pt).
/// - scale-label-size (length): Scale-bar label size (default: 0.85em).
/// - scale-label-gap (length): Gap between the scale-bar ticks and its label (default: 1.5pt).
/// -> content
#let render-linear-genome-map(
  features,
  width: 100%,
  start: auto,
  end: auto,
  strand-layout: "middle",
  resolve-overlaps: true,
  max-overlap: 12.5%,
  feature-height: 12pt,
  head-length: auto,
  min-head-length: 3.5pt,
  track-gap: 4pt,
  default-color: _light-gray,
  inline-labels: false,
  label-color: none,
  feature-stroke: _default-outline-stroke,
  backbone-stroke: auto,
  label-leader-stroke: _default-axis-stroke,
  axis-stroke: _default-axis-stroke,
  label-size: 0.85em,
  label-horizontal-gap: 1.5pt,
  label-vertical-gap: 0.8em,
  label-leader-distance: 0.7pt,
  label-leader-offset: 4.5pt,
  label-track-gap: 4.5pt,
  show-scale-bar: false,
  scale-length: auto,
  scale-min-auto-width: 2.5em,
  unit: none,
  show-coordinate-axis: false,
  axis-gap: 6pt,
  axis-tick-length: 5pt,
  axis-label-size: 0.85em,
  axis-label-gap: _default-axis-label-gap,
  scale-stroke: _default-axis-stroke,
  scale-gap: 6pt,
  scale-tick-length: 5pt,
  scale-label-size: 0.85em,
  scale-label-gap: _default-scale-label-gap,
) = _render-linear-map((
  features: features,
  width: width,
  start: start,
  end: end,
  strand-layout: strand-layout,
  resolve-overlaps: resolve-overlaps,
  max-overlap: max-overlap,
  feature-height: feature-height,
  head-length: head-length,
  min-head-length: min-head-length,
  track-gap: track-gap,
  default-color: default-color,
  inline-labels: inline-labels,
  label-color: label-color,
  feature-stroke: feature-stroke,
  backbone-stroke: backbone-stroke,
  label-leader-stroke: label-leader-stroke,
  axis-stroke: axis-stroke,
  label-size: label-size,
  label-horizontal-gap: label-horizontal-gap,
  label-vertical-gap: label-vertical-gap,
  label-leader-distance: label-leader-distance,
  label-leader-offset: label-leader-offset,
  label-track-gap: label-track-gap,
  show-scale-bar: show-scale-bar,
  scale-length: scale-length,
  scale-min-auto-width: scale-min-auto-width,
  unit: unit,
  show-coordinate-axis: show-coordinate-axis,
  axis-gap: axis-gap,
  axis-tick-length: axis-tick-length,
  axis-label-size: axis-label-size,
  axis-label-gap: axis-label-gap,
  scale-stroke: scale-stroke,
  scale-gap: scale-gap,
  scale-tick-length: scale-tick-length,
  scale-label-size: scale-label-size,
  scale-label-gap: scale-label-gap,
))

/// Renders a circular genome map of a complete molecule, such as a plasmid or an
/// organellar genome.
///
/// Features are dictionaries with the fields described in
/// `render-linear-genome-map`. A feature that crosses the origin has either a start
/// coordinate greater than its end coordinate or, as in GFF3 files, an end
/// coordinate greater than the length of the molecule. The feature direction depends
/// only on its strand.
///
/// As in linear maps, crowded labels are packed into several levels, and leaders
/// can pass behind other labels. Leaders follow the radius of the map. They only
/// bend where features are too close together for rows of text.
///
/// - features (array): Feature dictionaries to render.
/// - width (length, auto, ratio, relative): Total map width, including labels (default: 100%).
/// - genome-length (int, auto): Length of the molecule. `auto` uses the largest feature coordinate (default: auto).
/// - rotation (angle): Clockwise rotation of the map. Without rotation, the first position is at the top (default: 0deg).
/// - strand-layout (str): "middle" places features on one shared ring. "separate-strands" places forward features outside the backbone and reverse features inside it (default: "middle").
/// - resolve-overlaps (bool): Whether to move overlapping features to additional rings. The shorter feature moves outward if it is on the forward strand and inward if it is on the reverse strand (default: true).
/// - max-overlap (ratio): Largest overlap allowed between features on the same ring, relative to the shorter feature. Only used when `resolve-overlaps` is true (default: 12.5%).
/// - feature-height (length): Feature block height (default: 12pt).
/// - head-length (length, auto): Arrowhead length (default: auto).
/// - min-head-length (length): Minimum arrowhead length (default: 3.5pt).
/// - track-gap (length): Gap between rings (default: 4pt).
/// - default-color (color): Default feature fill (default: light gray).
/// - inline-labels (bool): Whether to draw labels inside their features when they fit with some padding. Plain, bold, italic, and colored text follows the curve of the feature, unless it has smart quotes (default: false).
/// - label-side (str): Where to draw the other labels. "outside", "inside", or "auto", which draws labels outside and moves some inside where they would be crowded. Labels that do not fit inside are drawn outside (default: "outside").
/// - label-color (color, auto, none): Feature label color. `none` inherits from the document. `auto` does the same, but switches inline labels to black or white when the document color has too little contrast with the feature. Colors set within a label take precedence (default: none).
/// - center-label (content, str, none): Content drawn at the center of the map (default: none).
/// - feature-stroke (stroke, none): Stroke for feature outlines. `none` hides them (default: 0.75pt black, mitered).
/// - backbone-stroke (stroke, auto, none): Stroke for the circle that represents the molecule. `auto` uses `feature-stroke`, and `none` hides it (default: auto).
/// - label-leader-stroke (stroke, none): Stroke for label leader lines. `none` hides them (default: 0.75pt black, butt caps).
/// - axis-stroke (stroke, none): Stroke for the coordinate axis and its ticks. `none` hides them (default: 0.75pt black, butt caps). Tick labels always inherit the ambient text color.
/// - label-size (length): Label font size (default: 0.85em).
/// - label-horizontal-gap (length): Horizontal spacing between labels (default: 3pt).
/// - label-vertical-gap (length): Vertical gap between labels (default: 3pt).
/// - label-leader-distance (length): Distance kept between leaders and labels. Leaders can disappear between labels unless both label gaps are more than twice this distance (default: 0.75pt).
/// - label-leader-offset (length): Gap between features and their label leaders. Leaders that cross other features touch their own feature instead (default: 3.5pt).
/// - label-track-gap (length): Gap between the labels and the features or coordinate axis next to them (default: 9pt).
/// - show-scale-bar (bool): Whether to draw a scale bar below the map. Its length is measured along the backbone (default: false).
/// - scale-length (auto, int, float): Requested scale-bar length. Positive when specified (default: auto).
/// - scale-min-auto-width (length): Minimum auto-selected scale-bar width when space allows (default: 2.5em).
/// - unit (str, none): Optional unit suffix for the scale bar and coordinate axis (default: none).
/// - show-coordinate-axis (bool): Whether to draw coordinate ticks (default: false).
/// - axis-side (str): Side of the rings on which ticks are drawn, "inside" or "outside" (default: "inside").
/// - axis-gap (length): Gap between the rings and the ticks (default: 6pt).
/// - axis-tick-length (length): Coordinate-axis tick length (default: 5pt).
/// - axis-label-size (length): Tick-label size (default: 0.85em).
/// - axis-label-gap (length): Gap between the axis ticks and their labels (default: 2.5pt).
/// - scale-stroke (stroke, none): Stroke for the scale bar and its ticks. `none` hides them (default: 0.75pt black, butt caps).
/// - scale-gap (length): Vertical gap above the scale bar (default: 6pt).
/// - scale-tick-length (length): Scale-bar tick length (default: 5pt).
/// - scale-label-size (length): Scale-bar label size (default: 0.85em).
/// - scale-label-gap (length): Gap between the scale-bar ticks and its label (default: 1.5pt).
/// -> content
#let render-circular-genome-map(
  features,
  width: 100%,
  genome-length: auto,
  rotation: 0deg,
  strand-layout: "middle",
  resolve-overlaps: true,
  max-overlap: 12.5%,
  feature-height: 12pt,
  head-length: auto,
  min-head-length: 3.5pt,
  track-gap: 4pt,
  default-color: _light-gray,
  inline-labels: false,
  label-side: "outside",
  label-color: none,
  center-label: none,
  feature-stroke: _default-outline-stroke,
  backbone-stroke: auto,
  label-leader-stroke: _default-axis-stroke,
  axis-stroke: _default-axis-stroke,
  label-size: 0.85em,
  label-horizontal-gap: 3pt,
  label-vertical-gap: 3pt,
  label-leader-distance: 0.75pt,
  label-leader-offset: 3.5pt,
  label-track-gap: 9pt,
  show-scale-bar: false,
  scale-length: auto,
  scale-min-auto-width: 2.5em,
  unit: none,
  show-coordinate-axis: false,
  axis-side: "inside",
  axis-gap: 6pt,
  axis-tick-length: 5pt,
  axis-label-size: 0.85em,
  axis-label-gap: _default-axis-label-gap,
  scale-stroke: _default-axis-stroke,
  scale-gap: 6pt,
  scale-tick-length: 5pt,
  scale-label-size: 0.85em,
  scale-label-gap: _default-scale-label-gap,
) = _render-circular-map((
  features: features,
  width: width,
  genome-length: genome-length,
  rotation: rotation,
  strand-layout: strand-layout,
  resolve-overlaps: resolve-overlaps,
  max-overlap: max-overlap,
  feature-height: feature-height,
  head-length: head-length,
  min-head-length: min-head-length,
  track-gap: track-gap,
  default-color: default-color,
  inline-labels: inline-labels,
  label-side: label-side,
  label-color: label-color,
  center-label: center-label,
  feature-stroke: feature-stroke,
  backbone-stroke: backbone-stroke,
  label-leader-stroke: label-leader-stroke,
  axis-stroke: axis-stroke,
  label-size: label-size,
  label-horizontal-gap: label-horizontal-gap,
  label-vertical-gap: label-vertical-gap,
  label-leader-distance: label-leader-distance,
  label-leader-offset: label-leader-offset,
  label-track-gap: label-track-gap,
  show-scale-bar: show-scale-bar,
  scale-length: scale-length,
  scale-min-auto-width: scale-min-auto-width,
  unit: unit,
  show-coordinate-axis: show-coordinate-axis,
  axis-side: axis-side,
  axis-gap: axis-gap,
  axis-tick-length: axis-tick-length,
  axis-label-size: axis-label-size,
  axis-label-gap: axis-label-gap,
  scale-stroke: scale-stroke,
  scale-gap: scale-gap,
  scale-tick-length: scale-tick-length,
  scale-label-size: scale-label-size,
  scale-label-gap: scale-label-gap,
))

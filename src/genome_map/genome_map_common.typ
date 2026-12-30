#import "../common/axis_scale.typ": (
  _draw-scale-bar-row, _format-scale-label, _resolve-scale-bar-length,
  _tick-row-height,
)
#import "../common/colors.typ": _color-is-opaque, _readable-text-color
#import "../common/interval.typ": _validate-optional-int-at-least
#import "../common/layout_math.typ": _assert-length, _render-width-is-valid
#import "../common/strokes.typ": _resolve-stroke-thickness
#import "./curved_text.typ": _split-clusters

/// Text whose extents stand in for any single-line label, so that labels share
/// one height whether or not they have ascenders or descenders
#let _label-reference-text = "pjfI"

/// Minimum horizontal space between an inline label and the feature outline
#let _inline-label-x-padding = 2pt

/// Minimum vertical space between an inline label and the feature outline
#let _inline-label-y-padding = 0.75pt

/// Validates the arguments shared by linear and circular maps that can be checked
/// without context.
///
/// - config (dictionary): Arguments keyed by public parameter name.
/// -> none
#let _validate-shared-config(config) = {
  assert(
    config.strand-layout in ("middle", "separate-strands"),
    message: "strand-layout must be 'middle' or 'separate-strands'.",
  )
  assert(
    type(config.max-overlap) == ratio
      and config.max-overlap >= 0%
      and config.max-overlap <= 100%,
    message: "max-overlap must be a ratio between 0% and 100%.",
  )
  assert(
    type(config.resolve-overlaps) == bool,
    message: "resolve-overlaps must be a boolean.",
  )
  assert(
    type(config.inline-labels) == bool,
    message: "inline-labels must be a boolean.",
  )
  assert(
    type(config.show-coordinate-axis) == bool,
    message: "show-coordinate-axis must be a boolean.",
  )
  assert(
    type(config.show-scale-bar) == bool,
    message: "show-scale-bar must be a boolean.",
  )
  assert(
    config.unit == none or type(config.unit) == str,
    message: "unit must be a string or none.",
  )
}

/// Validates the length arguments shared by linear and circular maps and resolves
/// them to absolute lengths.
///
/// Also validates the thickness of the strokes that the layout does not measure.
/// Lengths may mix em and absolute parts, so this must be called in context.
///
/// - config (dictionary): Arguments keyed by public parameter name.
/// -> dictionary
#let _resolve-shared-lengths(config) = {
  assert(
    _render-width-is-valid(config.width),
    message: "width must be auto or a positive length, ratio, or relative width.",
  )
  config.feature-height = _assert-length(
    config.feature-height,
    "feature-height must be positive.",
    positive: true,
  )
  if config.head-length != auto {
    config.head-length = _assert-length(
      config.head-length,
      "head-length must be auto or a non-negative length.",
    )
  }
  config.min-head-length = _assert-length(
    config.min-head-length,
    "min-head-length must be non-negative.",
  )
  config.track-gap = _assert-length(
    config.track-gap,
    "track-gap must be non-negative.",
  )
  config.label-size = _assert-length(
    config.label-size,
    "label-size must be positive.",
    positive: true,
  )
  config.label-horizontal-gap = _assert-length(
    config.label-horizontal-gap,
    "label-horizontal-gap must be non-negative.",
  )
  config.label-vertical-gap = _assert-length(
    config.label-vertical-gap,
    "label-vertical-gap must be non-negative.",
  )
  config.label-leader-distance = _assert-length(
    config.label-leader-distance,
    "label-leader-distance must be non-negative.",
  )
  config.label-leader-offset = _assert-length(
    config.label-leader-offset,
    "label-leader-offset must be non-negative.",
  )
  config.label-track-gap = _assert-length(
    config.label-track-gap,
    "label-track-gap must be non-negative.",
  )
  if config.show-coordinate-axis {
    config.axis-gap = _assert-length(
      config.axis-gap,
      "axis-gap must be non-negative.",
    )
    config.axis-tick-length = _assert-length(
      config.axis-tick-length,
      "axis-tick-length must be positive.",
      positive: true,
    )
    config.axis-label-size = _assert-length(
      config.axis-label-size,
      "axis-label-size must be positive.",
      positive: true,
    )
    config.axis-label-gap = _assert-length(
      config.axis-label-gap,
      "axis-label-gap must be non-negative.",
    )
    let _ = _resolve-stroke-thickness(
      config.axis-stroke,
      "axis-stroke",
      line.stroke,
    )
  }
  if config.show-scale-bar {
    config.scale-gap = _assert-length(
      config.scale-gap,
      "scale-gap must be non-negative.",
    )
    config.scale-tick-length = _assert-length(
      config.scale-tick-length,
      "scale-tick-length must be positive.",
      positive: true,
    )
    config.scale-label-size = _assert-length(
      config.scale-label-size,
      "scale-label-size must be positive.",
      positive: true,
    )
    config.scale-label-gap = _assert-length(
      config.scale-label-gap,
      "scale-label-gap must be non-negative.",
    )
    let _ = _resolve-stroke-thickness(
      config.scale-stroke,
      "scale-stroke",
      line.stroke,
    )
  }
  let _ = _resolve-stroke-thickness(
    config.label-leader-stroke,
    "label-leader-stroke",
    line.stroke,
  )
  config
}

/// Normalizes feature dictionaries and applies defaults.
///
/// - features (array): Array of feature dictionaries (strand may be 1, -1, "+", or "-").
/// - default-color (color): Default fill color for features.
/// - sort-coordinates (bool): Whether to swap coordinates given in descending
///   order. Circular maps keep them, since they mark features that cross the origin.
/// -> array
#let _normalize-features(features, default-color, sort-coordinates: true) = {
  assert(type(features) == array, message: "features must be an array.")
  assert(features.len() > 0, message: "features cannot be empty.")
  let normalized = ()

  for feature in features {
    assert(
      type(feature) == dictionary,
      message: "each feature must be a dictionary.",
    )
    assert(
      "start" in feature and "end" in feature,
      message: "each feature must define start and end.",
    )
    assert(
      feature.start != none,
      message: "feature.start must be an integer >= 1.",
    )
    assert(feature.end != none, message: "feature.end must be an integer >= 1.")
    _validate-optional-int-at-least(feature.start, "feature.start", 1)
    _validate-optional-int-at-least(feature.end, "feature.end", 1)

    let (feature-start, feature-end) = if sort-coordinates {
      (
        calc.min(feature.start, feature.end),
        calc.max(feature.start, feature.end),
      )
    } else {
      (feature.start, feature.end)
    }
    let strand = feature.at("strand", default: none)
    let normalized-strand = if strand == "+" {
      1
    } else if strand == "-" {
      -1
    } else {
      strand
    }
    assert(
      normalized-strand in (1, -1, none),
      message: "strand must be 1, -1, '+', '-', or none.",
    )

    let label = feature.at("label", default: none)
    let raw-color = feature.at("color", default: none)
    let color = if raw-color != none { raw-color } else { default-color }

    normalized.push((
      start: feature-start,
      end: feature-end,
      strand: normalized-strand,
      label: label,
      color: color,
    ))
  }

  normalized
}

/// Measures how far text extends beyond its cap-height and baseline edges.
///
/// Must be called in context.
///
/// - label-size (length): Label font size.
/// -> dictionary with `above` and `below` lengths
#let _label-overshoot(label-size) = {
  let height(top-edge, bottom-edge) = {
    measure(text(
      _label-reference-text,
      size: label-size,
      top-edge: top-edge,
      bottom-edge: bottom-edge,
    )).height
  }
  let cap-height = height("cap-height", "baseline")
  (
    above: calc.max(0pt, height("bounds", "baseline") - cap-height),
    below: calc.max(0pt, height("cap-height", "bounds") - cap-height),
  )
}

/// Builds a label whose box spans from the cap height to the baseline.
///
/// - label (content, str): Label body.
/// - fill (color, none): Text color. `none` inherits from the document.
/// - label-size (length): Label font size.
/// -> content
#let _make-cap-height-label(label, fill, label-size) = text(
  size: label-size,
  top-edge: "cap-height",
  bottom-edge: "baseline",
  ..if fill != none { (fill: fill) },
)[#label]

/// Resolves the color of a label drawn inside a feature.
///
/// Must be called in context.
///
/// - feature-color (color): Opaque feature fill.
/// - label-color (color, auto, none): Feature label color.
/// -> color, none
#let _inline-label-fill(feature-color, label-color) = {
  if label-color == auto {
    _readable-text-color(text.fill, feature-color)
  } else {
    label-color
  }
}

/// Draws a label off the tracks.
///
/// - label (dictionary): Position resolved by the layout.
/// - measured (dictionary): Label record from `_measure-labels`.
/// - label-color (color, auto, none): Feature label color.
/// - label-size (length): Label font size.
/// -> content
#let _draw-external-label(label, measured, label-color, label-size) = place(
  top + left,
  dx: label.left,
  dy: label.top,
  box(width: measured.width, _make-cap-height-label(
    measured.body,
    if label-color == auto { none } else { label-color },
    label-size,
  )),
)

/// Measures the feature labels.
///
/// Must be called in context.
///
/// - features (array): Normalized feature dictionaries.
/// - inline-labels (bool): Whether labels may be drawn inside their features.
/// - label-size (length): Label font size.
/// - curved (bool): Whether labels should follow the curve of their features.
/// -> array: `none` for features without a label or with an empty one, or
///   dictionaries with keys:
///   - body (content, str): Label body.
///   - clusters (array, none): Clusters used to curve the text, if possible.
///   - inline (str, none): "curved" or "straight" when the label may be drawn
///     inside its feature.
///   - width, height (length): Size from the cap height to the baseline.
#let _measure-labels(
  features,
  inline-labels,
  label-size,
  curved: false,
) = features.map(feature => {
  if feature.label == none { return none }
  let size = measure(_make-cap-height-label(feature.label, none, label-size))
  // Empty labels would leave leaders that point at nothing.
  if size.width == 0pt { return none }
  let may-be-inline = inline-labels and _color-is-opaque(feature.color)
  let clusters = if curved and may-be-inline {
    _split-clusters(feature.label)
  } else {
    none
  }
  (
    body: feature.label,
    clusters: clusters,
    inline: if clusters != none {
      "curved"
    } else if may-be-inline {
      "straight"
    } else {
      none
    },
    ..size,
  )
})

/// Builds the part of the layout request shared by linear and circular maps.
///
/// Must be called in context.
///
/// - config (dictionary): Arguments with lengths from `_resolve-shared-lengths`.
/// - features (array): Normalized feature dictionaries.
/// - labels (array): Label records from `_measure-labels`.
/// - feature-stroke-thickness (length): Rendered thickness of the feature outline.
/// -> dictionary
#let _build-shared-layout-payload(
  config,
  features,
  labels,
  feature-stroke-thickness,
) = (
  strand-layout: config.strand-layout,
  resolve-overlaps: config.resolve-overlaps,
  max-overlap: config.max-overlap,
  track-gap: config.track-gap,
  head-length: calc.max(
    config.min-head-length,
    if config.head-length == auto {
      config.feature-height * 0.35
    } else {
      config.head-length
    },
  ),
  inline-label-style: (
    feature-height: config.feature-height,
    stroke-thickness: feature-stroke-thickness,
    overshoot: _label-overshoot(config.label-size),
    x-padding: _inline-label-x-padding,
    y-padding: _inline-label-y-padding,
  ),
  label-track-gap: config.label-track-gap,
  label-leader-offset: config.label-leader-offset,
  label-horizontal-gap: config.label-horizontal-gap,
  label-vertical-gap: config.label-vertical-gap,
  label-leader-distance: config.label-leader-distance,
  features: features
    .zip(labels)
    .map(((feature, label)) => (
      start: feature.start,
      end: feature.end,
      strand: feature.strand,
      label: label,
    )),
)

/// Resolves the scale bar drawn below a map.
///
/// Must be called in context.
///
/// - config (dictionary): Arguments with lengths from `_resolve-shared-lengths`.
/// - span (int): Number of positions shown in the map.
/// - x-scale (length): Rendered length per position.
/// - map-size (dictionary): `width` and `height` of the content above the bar.
/// -> dictionary, none: `none` when the scale bar is disabled, or a dictionary
///   with keys:
///   - label (str): Formatted scale-bar length.
///   - label-size (length): Label font size.
///   - tick-length (length): Tick length.
///   - label-gap (length): Gap between ticks and label.
///   - row-width (length): Width of the scale-bar row.
///   - width (length): Scale bar width.
///   - top, bottom (length): Vertical extent of the row, including its label.
#let _prepare-scale-bar(config, span, x-scale, map-size) = {
  if not config.show-scale-bar { return none }
  let label-size = config.scale-label-size
  let tick-length = config.scale-tick-length
  let bar = _resolve-scale-bar-length(
    config.scale-length,
    span,
    x-scale,
    map-size.width,
    min-auto-width: config.scale-min-auto-width,
    zero-length-message: "region span must be at least 1 bp",
  )
  let label = _format-scale-label(bar.length, config.unit)
  let top = map-size.height + config.scale-gap
  (
    label: label,
    label-size: label-size,
    tick-length: tick-length,
    label-gap: config.scale-label-gap,
    row-width: map-size.width,
    width: bar.width,
    top: top,
    bottom: top
      + _tick-row-height(
        (label,),
        label-size,
        tick-length,
        config.scale-label-gap,
      ),
  )
}

/// Draws a scale bar below a map, aligned to the left.
///
/// - scale-plan (dictionary): Result of `_prepare-scale-bar`.
/// - scale-stroke (stroke, none): Stroke styling for the bar and its ticks.
/// -> content
#let _draw-map-scale-bar(scale-plan, scale-stroke) = _draw-scale-bar-row(
  scale-plan.row-width,
  scale-plan.top,
  0pt,
  scale-plan.width,
  scale-plan.tick-length,
  scale-plan.label-gap,
  scale-plan.label-size,
  scale-plan.label,
  scale-stroke,
)

#import "../common/axis_scale.typ": (
  _draw-coordinate-axis, _draw-horizontal-segment, _draw-vertical-segment,
  _format-scale-label, _tick-row-height,
)
#import "../common/interval.typ": _validate-interval
#import "../common/layout_math.typ": _width-is-unbounded
#import "../common/strokes.typ": _resolve-stroke-thickness
#import "./genome_map_backend.typ": _genome-map-layout-linear
#import "./genome_map_common.typ": (
  _build-shared-layout-payload, _draw-external-label, _draw-map-scale-bar,
  _inline-label-fill, _label-reference-text, _make-cap-height-label,
  _measure-labels, _normalize-features, _prepare-scale-bar,
  _resolve-shared-lengths, _validate-shared-config,
)

/// Width of a linear map whose available width is unbounded, the same as the
/// default ring diameter of circular maps
#let _unbounded-map-width = 280pt

/// Resolves the region shown by a linear map.
///
/// - features (array): Normalized feature dictionaries.
/// - start (int, auto): Requested region start.
/// - end (int, auto): Requested region end.
/// -> dictionary with inclusive `start` and `end` coordinates and the `span`
///   between them
#let _resolve-region(features, start, end) = {
  assert(start != none, message: "start must be auto or an integer >= 1.")
  assert(end != none, message: "end must be auto or an integer >= 1.")
  _validate-interval(
    if start == auto { none } else { start },
    if end == auto { none } else { end },
    min: 1,
  )
  let region-start = if start == auto {
    calc.min(..features.map(feature => feature.start))
  } else {
    start
  }
  let region-end = if end == auto {
    calc.max(..features.map(feature => feature.end))
  } else {
    end
  }
  let span = region-end - region-start + 1
  assert(span >= 1, message: "region span must be at least 1 bp.")
  (start: region-start, end: region-end, span: span)
}

/// Draws a feature as an arrow or block.
///
/// - feature (dictionary): Normalized feature dictionary.
/// - geometry (dictionary): Position and size resolved by the layout.
/// - feature-height (length): Height of feature arrows/blocks.
/// - feature-stroke (stroke, none): Stroke styling for features.
/// -> content
#let _draw-linear-feature(feature, geometry, feature-height, feature-stroke) = {
  let (
    left: feature-left,
    top: feature-top,
    width: feature-width,
    head,
  ) = geometry
  // The tail is the flat end, and the shoulder is where the arrowhead starts.
  let (tail, tip) = if feature.strand == -1 {
    (feature-width, 0pt)
  } else {
    (0pt, feature-width)
  }
  let shoulder = if feature.strand == none {
    tip
  } else {
    tip - feature.strand * head
  }
  let has-body = shoulder != tail
  let points = (
    (tail, 0pt),
    ..if has-body { ((shoulder, 0pt),) },
    ..if feature.strand != none { ((tip, feature-height / 2),) },
    ..if has-body { ((shoulder, feature-height),) },
    (tail, feature-height),
  )

  place(top + left, dx: feature-left, dy: feature-top, polygon(
    fill: feature.color,
    stroke: feature-stroke,
    ..points,
  ))
}

/// Draws the tracks of a linear map with their labels.
///
/// Must be called in context.
///
/// - plan (dictionary): Layout from `_genome-map-layout-linear`.
/// - features (array): Normalized feature dictionaries.
/// - labels (array): Label records from `_measure-labels`.
/// - width (length): Map width.
/// - config (dictionary): Arguments with lengths from `_resolve-shared-lengths`.
/// -> content
#let _draw-linear-tracks(plan, features, labels, width, config) = {
  _draw-horizontal-segment(
    0pt,
    plan.backbone-y,
    width,
    config.backbone-stroke,
  )
  for (feature, geometry) in features.zip(plan.features) {
    _draw-linear-feature(
      feature,
      geometry,
      config.feature-height,
      config.feature-stroke,
    )
  }

  // Labels are drawn after every feature so none is covered.
  for label in plan.inline-labels {
    place(top + left, dx: label.left, dy: label.top, _make-cap-height-label(
      labels.at(label.source-index).body,
      _inline-label-fill(
        features.at(label.source-index).color,
        config.label-color,
      ),
      config.label-size,
    ))
  }

  for label in plan.external-labels {
    _draw-horizontal-segment(
      label.line-left,
      label.line-y,
      label.line-width,
      config.label-leader-stroke,
    )
    for segment in label.leader-segments {
      _draw-vertical-segment(
        label.leader-x,
        segment.top,
        segment.length,
        config.label-leader-stroke,
      )
    }
    _draw-external-label(
      label,
      labels.at(label.source-index),
      config.label-color,
      config.label-size,
    )
  }
}

/// Renders a linear genome map from the arguments of `render-linear-genome-map`.
///
/// - config (dictionary): Arguments keyed by public parameter name.
/// -> content
#let _render-linear-map(config) = {
  _validate-shared-config(config)
  if config.backbone-stroke == auto {
    config.backbone-stroke = config.feature-stroke
  }
  let features = _normalize-features(config.features, config.default-color)
  let region = _resolve-region(features, config.start, config.end)

  context {
    let config = _resolve-shared-lengths(config)
    block(width: config.width, layout(size => {
      let labels = _measure-labels(
        features,
        config.inline-labels,
        config.label-size,
      )
      let map-width = if _width-is-unbounded(config.width, size.width) {
        _unbounded-map-width
      } else {
        size.width
      }
      let payload = _build-shared-layout-payload(
        config,
        features,
        labels,
        _resolve-stroke-thickness(
          config.feature-stroke,
          "feature-stroke",
          polygon.stroke,
        ),
      )
      let _ = _resolve-stroke-thickness(
        config.backbone-stroke,
        "backbone-stroke",
        line.stroke,
      )
      let plan = _genome-map-layout-linear((
        ..payload,
        width: map-width,
        region-start: region.start,
        region-end: region.end,
        label-height: measure(text(
          _label-reference-text,
          size: config.label-size,
          top-edge: "cap-height",
          bottom-edge: "bounds",
        )).height,
      ))

      let x-scale = map-width / region.span
      let axis-gap = if config.show-coordinate-axis {
        config.axis-gap
      } else {
        0pt
      }
      let axis-height = if config.show-coordinate-axis {
        _tick-row-height(
          (region.start, region.end).map(bound => (
            _format-scale-label(bound, config.unit)
          )),
          config.axis-label-size,
          config.axis-tick-length,
          config.axis-label-gap,
        )
      } else {
        0pt
      }
      let axis-top = plan.height + axis-gap
      let axis-bottom = axis-top + axis-height
      let scale-plan = _prepare-scale-bar(
        config,
        region.span,
        x-scale,
        (width: map-width, height: axis-bottom),
      )
      let total-height = if scale-plan != none {
        scale-plan.bottom
      } else {
        axis-bottom
      }

      box(width: map-width, height: total-height, {
        _draw-linear-tracks(
          plan,
          features,
          labels,
          map-width,
          config,
        )
        if config.show-coordinate-axis {
          // A single position has its tick in the middle of the full width.
          let axis-left = if region.span == 1 { 0pt } else { x-scale / 2 }
          _draw-coordinate-axis(
            region.start,
            region.end,
            map-width - 2 * axis-left,
            axis-top,
            config.axis-tick-length,
            config.axis-label-gap,
            config.axis-label-size,
            config.axis-stroke,
            unit: config.unit,
            axis-left: axis-left,
          )
        }
        if scale-plan != none {
          _draw-map-scale-bar(scale-plan, config.scale-stroke)
        }
      })
    }))
  }
}

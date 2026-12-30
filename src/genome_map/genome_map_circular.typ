#import "../common/axis_scale.typ": (
  _draw-line, _format-scale-label, _resolve-coordinate-axis-tick-sets,
)
#import "../common/interval.typ": _validate-optional-int-at-least
#import "../common/layout_math.typ": _width-is-unbounded
#import "../common/strokes.typ": _resolve-stroke-thickness
#import "./curved_text.typ": _cluster-positions
#import "./genome_map_backend.typ": _genome-map-layout-circular
#import "./genome_map_common.typ": (
  _build-shared-layout-payload, _draw-external-label, _draw-map-scale-bar,
  _inline-label-fill, _make-cap-height-label, _measure-labels,
  _normalize-features, _prepare-scale-bar, _resolve-shared-lengths,
  _validate-shared-config,
)

/// Validates the arguments of `render-circular-genome-map` that can be checked
/// without context.
///
/// - config (dictionary): Arguments keyed by public parameter name.
/// -> none
#let _validate-circular-config(config) = {
  _validate-shared-config(config)
  assert(
    config.genome-length != none,
    message: "genome-length must be auto or an integer >= 1.",
  )
  if config.genome-length != auto {
    _validate-optional-int-at-least(config.genome-length, "genome-length", 1)
  }
  assert(type(config.rotation) == angle, message: "rotation must be an angle.")
  assert(
    config.label-side in ("outside", "inside", "strand"),
    message: "label-side must be 'outside', 'inside', or 'strand'.",
  )
  if config.show-coordinate-axis {
    assert(
      config.axis-side in ("outside", "inside"),
      message: "axis-side must be 'outside' or 'inside'.",
    )
  }
}

/// Resolves the molecule length and the features that cross its origin.
///
/// - features (array): Normalized features with coordinates in their original order.
/// - genome-length (int, auto): Requested molecule length.
/// -> dictionary with keys:
///   - genome-length (int): Molecule length.
///   - features (array): Features whose `end` is never below `start`. It exceeds the
///     molecule length when the feature crosses the origin.
#let _resolve-circular-coordinates(features, genome-length) = {
  let resolved-length = if genome-length == auto {
    calc.max(..features.map(feature => calc.max(feature.start, feature.end)))
  } else {
    genome-length
  }
  let features = features.map(feature => {
    let end = (
      feature.end
        + if feature.start > feature.end { resolved-length } else { 0 }
    )
    if (
      feature.start > resolved-length or end - feature.start >= resolved-length
    ) {
      assert(
        false,
        message: (
          "feature "
            + str(feature.start)
            + "-"
            + str(feature.end)
            + " does not fit a genome of length "
            + str(resolved-length)
            + "."
        ),
      )
    }
    (..feature, end: end)
  })
  (genome-length: resolved-length, features: features)
}

/// Builds the measured tick selections offered to the layout.
///
/// Must be called in context.
///
/// - genome-length (int): Molecule length.
/// - unit (str, none): Optional unit suffix.
/// - label-size (length): Tick-label font size.
/// -> array: Tick selections from most to least dense, each an array of
///   dictionaries with keys:
///   - position (int): Tick coordinate.
///   - body (content): Tick label.
///   - width, height (length): Size of the label from the cap height to the
///     baseline.
#let _build-circular-tick-sets(genome-length, unit, label-size) = {
  let tick-sets = _resolve-coordinate-axis-tick-sets(1, genome-length)
  tick-sets.map(ticks => ticks.map(position => {
    let body = _make-cap-height-label(
      _format-scale-label(position, unit),
      none,
      label-size,
    )
    (position: position, body: body, ..measure(body))
  }))
}

/// Returns the page position of a point on a circle.
///
/// - center (dictionary): Circle center, with `x` and `y` lengths.
/// - radius (length): Circle radius.
/// - angle (angle): Clockwise angle from 12 o'clock.
/// -> array
#let _polar-point(center, radius, angle) = (
  center.x + radius * calc.sin(angle),
  center.y - radius * calc.cos(angle),
)

/// Approximates a circular arc with Bézier segments that continue a curve.
///
/// - center (dictionary): Circle center, with `x` and `y` lengths.
/// - radius (length): Circle radius.
/// - start (angle): Angle at which the arc starts.
/// - end (angle): Angle at which the arc ends. May be smaller than `start`.
/// -> array
#let _arc-segments(center, radius, start, end) = {
  let count = calc.max(1, calc.ceil(calc.abs((end - start) / 45deg)))
  let step = (end - start) / count
  let handle = radius * 4 / 3 * calc.tan(step / 4)
  range(count).map(index => {
    let from = start + index * step
    let to = from + step
    let (from-x, from-y) = _polar-point(center, radius, from)
    let (to-x, to-y) = _polar-point(center, radius, to)
    curve.cubic(
      (from-x + handle * calc.cos(from), from-y + handle * calc.sin(from)),
      (to-x - handle * calc.cos(to), to-y - handle * calc.sin(to)),
      (to-x, to-y),
    )
  })
}

/// Draws a feature as an arc-shaped arrow or block.
///
/// - feature (dictionary): Normalized feature dictionary.
/// - geometry (dictionary): Radii and angles resolved by the layout.
/// - center (dictionary): Map center, with `x` and `y` lengths.
/// - feature-stroke (stroke, none): Stroke styling for features.
/// -> content
#let _draw-circular-feature(feature, geometry, center, feature-stroke) = {
  let (inner-radius, outer-radius, start, end, head) = geometry
  let point = _polar-point.with(center)
  let arc = _arc-segments.with(center)
  let components = if (
    feature.strand == none and end - start >= 360deg - 1e-9deg
  ) {
    (
      curve.move(point(outer-radius, start)),
      ..arc(outer-radius, start, end),
      curve.close(),
      curve.move(point(inner-radius, start)),
      ..arc(inner-radius, start, end),
      curve.close(),
    )
  } else {
    // The tail is the flat end, and the shoulder is where the arrowhead starts.
    let (tail, tip) = if feature.strand == -1 {
      (end, start)
    } else {
      (start, end)
    }
    let shoulder = if feature.strand == none {
      tip
    } else {
      tip - feature.strand * head
    }
    let has-body = calc.abs((shoulder - tail) / 1rad) > 1e-9
    (
      curve.move(point(outer-radius, tail)),
      ..if has-body { arc(outer-radius, tail, shoulder) },
      ..if feature.strand != none {
        (curve.line(point((inner-radius + outer-radius) / 2, tip)),)
      },
      curve.line(point(inner-radius, shoulder)),
      ..if has-body { arc(inner-radius, shoulder, tail) },
      curve.close(mode: "straight"),
    )
  }
  place(top + left, curve(
    fill: feature.color,
    fill-rule: "even-odd",
    stroke: feature-stroke,
    ..components,
  ))
}

/// Draws content centered on a circle and turned along it.
///
/// - body (content): Content to draw.
/// - size (dictionary): Measured `width` and `height` of the content.
/// - center (dictionary): Map center, with `x` and `y` lengths.
/// - radius (length): Radius of the middle of the content.
/// - angle (angle): Clockwise angle from 12 o'clock.
/// - flipped (bool): Whether the bottom of the content faces outward.
/// -> content
#let _draw-along-circle(body, size, center, radius, angle, flipped) = {
  let (x, y) = _polar-point(center, radius, angle)
  place(
    top + left,
    dx: x - size.width / 2,
    dy: y - size.height / 2,
    rotate(
      if flipped { angle + 180deg } else { angle },
      box(width: size.width, height: size.height, body),
    ),
  )
}

/// Draws a label inside its feature, following the curve when possible.
///
/// Must be called in context.
///
/// - label (dictionary): Position resolved by the layout.
/// - measured (dictionary): Label record from `_measure-labels`.
/// - fill (color, none): Text color.
/// - label-size (length): Label font size.
/// - center (dictionary): Map center, with `x` and `y` lengths.
/// -> content
#let _draw-circular-inline-label(
  label,
  measured,
  fill,
  label-size,
  center,
) = {
  let style(body) = _make-cap-height-label(body, fill, label-size)
  let draw(body, size, angle) = _draw-along-circle(
    body,
    size,
    center,
    label.radius,
    angle,
    label.flipped,
  )
  if measured.clusters == none {
    return draw(style(measured.body), measured, label.angle)
  }
  let direction = if label.flipped { -1 } else { 1 }
  for cluster in _cluster-positions(measured.clusters, style) {
    let offset = direction * cluster.offset / label.radius * 1rad
    // Clusters of other font sizes share the baseline of the label.
    draw(
      align(bottom, cluster.body),
      (width: cluster.width, height: measured.height),
      label.angle + offset,
    )
  }
}

/// Draws a resolved circular map.
///
/// Must be called in context.
///
/// - plan (dictionary): Layout from `_genome-map-layout-circular`.
/// - features (array): Normalized feature dictionaries.
/// - labels (array): Label records from `_measure-labels`.
/// - tick-sets (array): Tick selections from `_build-circular-tick-sets`.
/// - center-label (dictionary, none): Center `body` with its measured size.
/// - config (dictionary): Arguments with lengths from `_resolve-shared-lengths`.
/// -> content
#let _draw-circular-map(
  plan,
  features,
  labels,
  tick-sets,
  center-label,
  config,
) = {
  let center = plan.center
  if config.backbone-stroke != none {
    place(
      top + left,
      dx: center.x - plan.backbone-radius,
      dy: center.y - plan.backbone-radius,
      circle(
        radius: plan.backbone-radius,
        fill: none,
        stroke: config.backbone-stroke,
      ),
    )
  }

  for (feature, geometry) in features.zip(plan.features) {
    _draw-circular-feature(feature, geometry, center, config.feature-stroke)
  }

  // Labels are drawn after every feature so none is covered.
  for label in plan.inline-labels {
    let feature = features.at(label.source-index)
    _draw-circular-inline-label(
      label,
      labels.at(label.source-index),
      _inline-label-fill(feature.color, config.label-color),
      config.label-size,
      center,
    )
  }

  if plan.axis != none {
    let axis = plan.axis
    for (tick, placed) in tick-sets.at(axis.tick-set).zip(axis.ticks) {
      _draw-line(
        _polar-point(center, axis.tick-start-radius, placed.angle),
        _polar-point(center, axis.tick-end-radius, placed.angle),
        config.axis-stroke,
      )
      _draw-along-circle(
        tick.body,
        tick,
        center,
        axis.label-radius,
        placed.angle,
        placed.flipped,
      )
    }
  }

  for label in plan.external-labels {
    for path in label.leader-paths {
      let (first, ..rest) = path
      place(top + left, curve(
        fill: none,
        stroke: config.label-leader-stroke,
        curve.move((first.x, first.y)),
        ..rest.map(point => curve.line((point.x, point.y))),
      ))
    }
    _draw-external-label(
      label,
      labels.at(label.source-index),
      config.label-color,
      config.label-size,
    )
  }

  if center-label != none {
    place(
      top + left,
      dx: center.x - center-label.width / 2,
      dy: center.y - center-label.height / 2,
      box(width: center-label.width, center-label.body),
    )
  }
}

/// Renders a circular genome map from the arguments of
/// `render-circular-genome-map`.
///
/// - config (dictionary): Arguments keyed by public parameter name.
/// -> content
#let _render-circular-map(config) = {
  _validate-circular-config(config)
  if config.backbone-stroke == auto {
    config.backbone-stroke = config.feature-stroke
  }
  let (genome-length, features) = _resolve-circular-coordinates(
    _normalize-features(
      config.features,
      config.default-color,
      sort-coordinates: false,
    ),
    config.genome-length,
  )

  context {
    let config = _resolve-shared-lengths(config)
    block(width: config.width, layout(size => {
      let labels = _measure-labels(
        features,
        config.inline-labels,
        config.label-size,
        curved: true,
      )
      let tick-sets = if config.show-coordinate-axis {
        _build-circular-tick-sets(
          genome-length,
          config.unit,
          config.axis-label-size,
        )
      } else {
        none
      }
      let center-label = if config.center-label != none {
        let body = align(center, config.center-label)
        (body: body, ..measure(body))
      } else {
        none
      }

      let plan = _genome-map-layout-circular((
        .._build-shared-layout-payload(
          config,
          features,
          labels,
          _resolve-stroke-thickness(
            config.feature-stroke,
            "feature-stroke",
            curve.stroke,
          ),
        ),
        width: if _width-is-unbounded(config.width, size.width) {
          auto
        } else {
          size.width
        },
        genome-length: genome-length,
        rotation: config.rotation,
        backbone-thickness: _resolve-stroke-thickness(
          config.backbone-stroke,
          "backbone-stroke",
          circle.stroke,
        ),
        label-side: config.label-side,
        axis: if config.show-coordinate-axis {
          (
            outside: config.axis-side == "outside",
            track-gap: config.axis-gap,
            tick-length: config.axis-tick-length,
            label-gap: config.axis-label-gap,
            tick-sets: tick-sets,
          )
        } else {
          none
        },
        center-label: center-label,
      ))
      // The length of a position depends on the ring, so the bar is measured along
      // the backbone.
      let scale-plan = _prepare-scale-bar(
        config,
        genome-length,
        2 * calc.pi * plan.backbone-radius / genome-length,
        (width: plan.width, height: plan.height),
      )
      let total-height = if scale-plan != none {
        scale-plan.bottom
      } else {
        plan.height
      }

      box(width: plan.width, height: total-height, {
        _draw-circular-map(
          plan,
          features,
          labels,
          tick-sets,
          center-label,
          config,
        )
        if scale-plan != none {
          _draw-map-scale-bar(scale-plan, config.scale-stroke)
        }
      })
    }))
  }
}

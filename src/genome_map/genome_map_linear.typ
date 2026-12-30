#import "../common/axis_scale.typ": (
  _default-axis-label-gap, _draw-coordinate-axis, _draw-horizontal-segment,
  _draw-vertical-segment, _format-scale-label, _tick-row-height,
)
#import "../common/interval.typ": _validate-interval
#import "../common/layout_math.typ": _width-is-unbounded
#import "../common/strokes.typ": _resolve-stroke-thickness
#import "./genome_map_backend.typ": _genome-map-layout-linear
#import "./genome_map_common.typ": (
  _build-shared-layout-payload, _draw-external-label, _draw-map-scale-bar,
  _inline-label-fill, _label-reference-text, _make-cap-height-label,
  _measure-labels, _normalize-genes, _prepare-scale-bar,
  _resolve-shared-lengths, _validate-shared-config,
)

/// Width of a linear map whose available width is unbounded, the same as the
/// default ring diameter of circular maps
#let _unbounded-map-width = 280pt

/// Resolves the region shown by a linear map.
///
/// - genes (array): Normalized gene dictionaries.
/// - start (int, auto): Requested region start.
/// - end (int, auto): Requested region end.
/// -> dictionary with inclusive `start` and `end` coordinates and the `span`
///   between them
#let _resolve-region(genes, start, end) = {
  assert(start != none, message: "start must be auto or an integer >= 1.")
  assert(end != none, message: "end must be auto or an integer >= 1.")
  _validate-interval(
    if start == auto { none } else { start },
    if end == auto { none } else { end },
    min: 1,
  )
  let region-start = if start == auto {
    calc.min(..genes.map(gene => gene.start))
  } else {
    start
  }
  let region-end = if end == auto {
    calc.max(..genes.map(gene => gene.end))
  } else {
    end
  }
  let span = region-end - region-start + 1
  assert(span >= 1, message: "region span must be at least 1 bp.")
  (start: region-start, end: region-end, span: span)
}

/// Draws a gene as an arrow or block.
///
/// - gene (dictionary): Normalized gene dictionary.
/// - geometry (dictionary): Position and size resolved by the layout.
/// - gene-height (length): Height of gene arrows/blocks.
/// - gene-stroke (stroke, none): Stroke styling for genes.
/// -> content
#let _draw-linear-gene(gene, geometry, gene-height, gene-stroke) = {
  let (left: gene-left, top: gene-top, width: gene-width, head) = geometry
  // The tail is the flat end, and the shoulder is where the arrowhead starts.
  let (tail, tip) = if gene.strand == -1 {
    (gene-width, 0pt)
  } else {
    (0pt, gene-width)
  }
  let shoulder = if gene.strand == none {
    tip
  } else {
    tip - gene.strand * head
  }
  let has-body = shoulder != tail
  let points = (
    (tail, 0pt),
    ..if has-body { ((shoulder, 0pt),) },
    ..if gene.strand != none { ((tip, gene-height / 2),) },
    ..if has-body { ((shoulder, gene-height),) },
    (tail, gene-height),
  )

  place(top + left, dx: gene-left, dy: gene-top, polygon(
    fill: gene.color,
    stroke: gene-stroke,
    ..points,
  ))
}

/// Draws the tracks of a linear map with their labels.
///
/// Must be called in context.
///
/// - plan (dictionary): Layout from `_genome-map-layout-linear`.
/// - genes (array): Normalized gene dictionaries.
/// - labels (array): Label records from `_measure-labels`.
/// - width (length): Map width.
/// - config (dictionary): Arguments with lengths from `_resolve-shared-lengths`.
/// -> content
#let _draw-linear-tracks(plan, genes, labels, width, config) = {
  _draw-horizontal-segment(
    0pt,
    plan.backbone-y,
    width,
    config.backbone-stroke,
  )
  for (gene, geometry) in genes.zip(plan.genes) {
    _draw-linear-gene(gene, geometry, config.gene-height, config.gene-stroke)
  }

  // Labels are drawn after every gene so none is covered.
  for label in plan.inline-labels {
    place(top + left, dx: label.left, dy: label.top, _make-cap-height-label(
      labels.at(label.source-index).body,
      _inline-label-fill(
        genes.at(label.source-index).color,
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
      config.label-stroke,
    )
    for segment in label.leader-segments {
      _draw-vertical-segment(
        label.leader-x,
        segment.top,
        segment.length,
        config.label-stroke,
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
    config.backbone-stroke = config.gene-stroke
  }
  let genes = _normalize-genes(config.genes, config.default-color)
  let region = _resolve-region(genes, config.start, config.end)

  context {
    let config = _resolve-shared-lengths(config)
    block(width: config.width, layout(size => {
      let labels = _measure-labels(
        genes,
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
        genes,
        labels,
        _resolve-stroke-thickness(
          config.gene-stroke,
          "gene-stroke",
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
      let axis-gap = if config.coordinate-axis {
        config.coordinate-axis-track-gap
      } else {
        0pt
      }
      let axis-height = if config.coordinate-axis {
        _tick-row-height(
          (region.start, region.end).map(bound => (
            _format-scale-label(bound, config.unit)
          )),
          config.coordinate-axis-label-size,
          config.scale-tick-height,
          _default-axis-label-gap,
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
          genes,
          labels,
          map-width,
          config,
        )
        if config.coordinate-axis {
          // A single position has its tick in the middle of the full width.
          let axis-left = if region.span == 1 { 0pt } else { x-scale / 2 }
          _draw-coordinate-axis(
            region.start,
            region.end,
            map-width - 2 * axis-left,
            axis-top,
            config.scale-tick-height,
            _default-axis-label-gap,
            config.coordinate-axis-label-size,
            config.axis-stroke,
            unit: config.unit,
            axis-left: axis-left,
          )
        }
        if scale-plan != none {
          _draw-map-scale-bar(scale-plan, config.axis-stroke)
        }
      })
    }))
  }
}

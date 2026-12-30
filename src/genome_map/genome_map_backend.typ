#let _genome-map-backend = plugin("genome_map.wasm")

/// Parses GFF3 feature data through the WASM backend.
///
/// - data (str): Raw GFF3 source.
/// - config (dictionary): Parser filter configuration.
/// -> array
#let _genome-map-parse-gff(data, config) = {
  let result = _genome-map-backend.parse_gff(
    bytes(data),
    bytes(json.encode(config, pretty: false)),
  )
  json(result)
}

/// Encodes a measured size.
///
/// - size (dictionary, none): Dictionary with `width` and `height` lengths.
/// -> dictionary, none
#let _encode-size(size) = if size != none {
  (width_pt: size.width / 1pt, height_pt: size.height / 1pt)
} else {
  none
}

/// Encodes the part of the layout request shared by linear and circular maps.
///
/// - payload (dictionary): Result of `_build-shared-layout-payload`.
/// -> dictionary
#let _encode-shared-payload(payload) = (
  tracks: (
    layout: payload.strand-layout,
    resolve_overlaps: payload.resolve-overlaps,
    max_overlap: payload.max-overlap / 100%,
    gap_pt: payload.track-gap / 1pt,
  ),
  head_length_pt: payload.head-length / 1pt,
  inline_label_style: (
    feature_height_pt: payload.inline-label-style.feature-height / 1pt,
    stroke_thickness_pt: payload.inline-label-style.stroke-thickness / 1pt,
    overshoot_above_pt: payload.inline-label-style.overshoot.above / 1pt,
    overshoot_below_pt: payload.inline-label-style.overshoot.below / 1pt,
    x_padding_pt: payload.inline-label-style.x-padding / 1pt,
    y_padding_pt: payload.inline-label-style.y-padding / 1pt,
  ),
  label_track_gap_pt: payload.label-track-gap / 1pt,
  label_leader_offset_pt: payload.label-leader-offset / 1pt,
  label_horizontal_gap_pt: payload.label-horizontal-gap / 1pt,
  label_vertical_gap_pt: payload.label-vertical-gap / 1pt,
  label_line_distance_pt: payload.label-leader-distance / 1pt,
  features: payload.features.map(feature => (
    start: feature.start,
    end: feature.end,
    strand: feature.strand,
    label: if feature.label != none {
      (.._encode-size(feature.label), inline: feature.label.inline)
    } else {
      none
    },
  )),
)

/// Resolves a linear genome-map layout through the WASM backend.
///
/// Lengths in the result are relative to the top-left corner of the map.
///
/// - payload (dictionary): Validated options, features, and measured sizes.
/// -> dictionary with keys:
///   - height (length): Height of the tracks and their labels.
///   - backbone-y (length): Vertical position of the backbone.
///   - features (array): Dictionaries with `left`, `top`, `width`, and `head`
///     lengths, in input order.
///   - inline-labels (array): Dictionaries with `source-index` (int), `left`,
///     and `top`.
///   - external-labels (array): Dictionaries with `source-index` (int), `left`,
///     `top`, `line-left`, `line-y`, `line-width`, `leader-x`, and
///     `leader-segments` (array of dictionaries with `top` and
///     `length` lengths).
#let _genome-map-layout-linear(payload) = {
  let result = _genome-map-backend.layout_linear_map(bytes(json.encode(
    (
      .._encode-shared-payload(payload),
      width_pt: payload.width / 1pt,
      region_start: payload.region-start,
      region_end: payload.region-end,
      label_height_pt: payload.label-height / 1pt,
    ),
    pretty: false,
  )))
  let response = json(result)
  (
    height: response.height_pt * 1pt,
    backbone-y: response.backbone_y_pt * 1pt,
    features: response.features.map(feature => (
      left: feature.left_pt * 1pt,
      top: feature.top_pt * 1pt,
      width: feature.width_pt * 1pt,
      head: feature.head_pt * 1pt,
    )),
    inline-labels: response.inline_labels.map(label => (
      source-index: label.source_index,
      left: label.left_pt * 1pt,
      top: label.top_pt * 1pt,
    )),
    external-labels: response.external_labels.map(label => (
      source-index: label.source_index,
      left: label.left_pt * 1pt,
      top: label.top_pt * 1pt,
      line-left: label.line_left_pt * 1pt,
      line-y: label.line_y_pt * 1pt,
      line-width: label.line_width_pt * 1pt,
      leader-x: label.leader_x_pt * 1pt,
      leader-segments: label.leader_segments.map(((segment-top, extent)) => (
        top: segment-top * 1pt,
        length: extent * 1pt,
      )),
    )),
  )
}

/// Resolves a circular genome-map layout through the WASM backend.
///
/// Lengths in the result are relative to the top-left corner of the map. Angles
/// are clockwise from 12 o'clock.
///
/// - payload (dictionary): Validated options, features, and measured sizes.
/// -> dictionary with keys:
///   - width, height (length): Size of the map.
///   - center (dictionary): Center of the rings, with `x` and `y` lengths.
///   - backbone-radius (length): Radius of the backbone.
///   - features (array): Dictionaries with `inner-radius`, `outer-radius`, and
///     the angles `start`, `end`, and `head`, in input order.
///   - inline-labels (array): Dictionaries with `source-index` (int), `radius`,
///     `angle`, and `flipped` (bool).
///   - external-labels (array): Dictionaries with `source-index` (int), `left`,
///     `top`, and `leader-paths` (array of arrays of dictionaries
///     with `x` and `y` lengths).
///   - axis (dictionary, none): `tick-set` (int), `tick-start-radius`,
///     `tick-end-radius`, `label-radius`, and `ticks` (array) with `angle` and
///     `flipped`.
#let _genome-map-layout-circular(payload) = {
  let axis = payload.axis
  let result = _genome-map-backend.layout_circular_map(bytes(json.encode(
    (
      .._encode-shared-payload(payload),
      width_pt: if payload.width != auto { payload.width / 1pt } else { none },
      length: payload.genome-length,
      rotation_rad: payload.rotation.rad(),
      backbone_thickness_pt: payload.backbone-thickness / 1pt,
      label_side: payload.label-side,
      axis: if axis != none {
        (
          outside: axis.outside,
          track_gap_pt: axis.track-gap / 1pt,
          tick_height_pt: axis.tick-length / 1pt,
          label_gap_pt: axis.label-gap / 1pt,
          tick_sets: axis.tick-sets.map(ticks => ticks.map(tick => (
            position: tick.position,
            .._encode-size(tick),
          ))),
        )
      } else {
        none
      },
      center_label: _encode-size(payload.center-label),
    ),
    pretty: false,
  )))
  let response = json(result)
  (
    width: response.width_pt * 1pt,
    height: response.height_pt * 1pt,
    center: (x: response.center_x_pt * 1pt, y: response.center_y_pt * 1pt),
    backbone-radius: response.backbone_radius_pt * 1pt,
    features: response.features.map(feature => (
      inner-radius: feature.inner_radius_pt * 1pt,
      outer-radius: feature.outer_radius_pt * 1pt,
      start: feature.start_rad * 1rad,
      end: feature.end_rad * 1rad,
      head: feature.head_rad * 1rad,
    )),
    inline-labels: response.inline_labels.map(label => (
      source-index: label.source_index,
      radius: label.radius_pt * 1pt,
      angle: label.angle_rad * 1rad,
      flipped: label.flipped,
    )),
    external-labels: response.external_labels.map(label => (
      source-index: label.source_index,
      left: label.left_pt * 1pt,
      top: label.top_pt * 1pt,
      leader-paths: label.leader_paths.map(path => path.map(((x, y)) => (
        x: x * 1pt,
        y: y * 1pt,
      ))),
    )),
    axis: if response.axis != none {
      (
        tick-set: response.axis.tick_set,
        tick-start-radius: response.axis.tick_start_radius_pt * 1pt,
        tick-end-radius: response.axis.tick_end_radius_pt * 1pt,
        label-radius: response.axis.label_radius_pt * 1pt,
        ticks: response.axis.ticks.map(tick => (
          angle: tick.angle_rad * 1rad,
          flipped: tick.flipped,
        )),
      )
    } else {
      none
    },
  )
}

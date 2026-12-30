#import "../common/content_funcs.typ": (
  _sequence-content-func, _space-content-func, _styled-content-func,
  _symbol-content-func,
)

/// Characters at which Typst breaks a line of text
#let _line-break-pattern = regex("[\n-\r\u{85}\u{2028}\u{2029}]")

/// Splits content into grapheme clusters that can be drawn one by one.
///
/// Supports plain text and text styled with emphasis, strong emphasis, or `text`
/// arguments. Returns `none` for any other content, such as equations, and for
/// text with line breaks. Smart quotes are not supported either, since their shape
/// depends on the text before them.
///
/// - body (content, str): Text to split.
/// - wrap (function): Applies the styles of the enclosing elements.
/// -> array, none: Styled clusters as content.
#let _split-clusters(body, wrap: it => it) = {
  if type(body) == str {
    if body.contains(_line-break-pattern) { return none }
    return body.clusters().map(cluster => wrap(cluster))
  }
  if type(body) != content { return none }

  let func = content.func(body)
  if func == _space-content-func { return (wrap(" "),) }
  if func in (text, _symbol-content-func) {
    return _split-clusters(body.text, wrap: wrap)
  }
  if func in (emph, strong) {
    // Labels are fields too, but functions do not take them.
    let (body: inner, label: _, ..args) = (label: none, ..body.fields())
    return _split-clusters(inner, wrap: it => wrap(func(..args, it)))
  }
  if func == _sequence-content-func {
    let clusters = ()
    for child in body.children {
      let nested = _split-clusters(child, wrap: wrap)
      if nested == none { return none }
      clusters += nested
    }
    return clusters
  }
  if func == _styled-content-func {
    return _split-clusters(body.child, wrap: it => wrap(func(it, body.styles)))
  }
  none
}

/// Measures where each cluster of a line of text is drawn.
///
/// Positions come from measuring the text up to each cluster, which keeps the
/// kerning of the font. Must be called in context.
///
/// - clusters (array): Styled clusters from `_split-clusters`.
/// - style (function): Applies the text style shared by all clusters.
/// -> array of dictionaries with keys:
///   - body (content): Styled cluster.
///   - width (length): Measured width of the cluster.
///   - offset (length): Distance from the middle of the line to the middle of
///     the cluster.
#let _cluster-positions(clusters, style) = {
  let line-width = measure(style(clusters.join())).width
  let positions = ()
  for (index, cluster) in clusters.enumerate() {
    let body = style(cluster)
    let width = measure(body).width
    // Trailing spaces are not measured, so clusters are placed by their right
    // edge.
    let right = measure(style(clusters.slice(0, index + 1).join())).width
    positions.push((
      body: body,
      width: width,
      offset: right - width / 2 - line-width / 2,
    ))
  }
  positions
}

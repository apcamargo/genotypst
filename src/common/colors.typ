#let _light-gray = oklch(85%, 0.012, 264.5deg)
#let _light-medium-gray = oklch(79.4%, 0.012, 264.5deg)
#let _medium-gray = oklch(70%, 0.012, 264.5deg)
#let _dark-gray = oklch(37.5%, 0.012, 264.5deg)
#let _blue = rgb("#4D78FF")
#let _red = rgb("#E44356")
#let _yellow = rgb("#FAD338")

#let diverging-color-map = (
  rgb("#e50d2e"),
  rgb("#ff553c"),
  rgb("#ff936d"),
  rgb("#fcc1a3"),
  rgb("#dedfe0"),
  rgb("#a4dcf0"),
  rgb("#69c4e5"),
  rgb("#4fa2d5"),
  rgb("#5477ce"),
)

/// Minimum text contrast ratio, from WCAG level AA for normal-size text
#let _min-text-contrast = 4.5

/// Returns whether a paint is a solid color without transparency.
///
/// - paint (any): Paint to check.
/// -> bool
#let _color-is-opaque(paint) = {
  type(paint) == color and rgb(paint).components().last() == 100%
}

/// Returns the WCAG relative luminance of a color, ignoring transparency.
///
/// - value (color): Color to measure.
/// -> float
#let _relative-luminance(value) = {
  let (red, green, blue) = color
    .linear-rgb(value)
    .components(alpha: false)
    .map(float)
  0.2126 * red + 0.7152 * green + 0.0722 * blue
}

/// Returns the WCAG contrast ratio between two opaque colors, from 1 to 21.
///
/// - first (color): First color.
/// - second (color): Second color.
/// -> float
#let _contrast-ratio(first, second) = {
  let luminances = (first, second).map(_relative-luminance)
  (calc.max(..luminances) + 0.05) / (calc.min(..luminances) + 0.05)
}

/// Returns a readable text color for an opaque background.
///
/// Keeps the preferred paint when it is an opaque color with enough contrast.
/// Otherwise returns black or white, whichever contrasts more. The better of
/// the two never falls below a ratio of 4.58.
///
/// - preferred (color, gradient, tiling): Paint to keep when readable.
/// - background (color): Opaque background color.
/// -> color
#let _readable-text-color(preferred, background) = {
  if (
    _color-is-opaque(preferred)
      and _contrast-ratio(preferred, background) >= _min-text-contrast
  ) {
    preferred
  } else if (
    _contrast-ratio(black, background) >= _contrast-ratio(white, background)
  ) {
    black
  } else {
    white
  }
}

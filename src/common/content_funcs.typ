/// Element functions that Typst does not expose by name
#let _space-content-func = content.func(text[ ])
#let _styled-content-func = content.func(text(fill: black)[x])
#let _sequence-content-func = content.func([x#linebreak()y])
#let _symbol-content-func = content.func([#sym.alpha])

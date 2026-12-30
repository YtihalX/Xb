// typst-slides theme: clean, academic, graphical talk slides on touying.
// Each deck keeps its own copy of this file next to the deck; package versions live only here.
//
// Exports, besides touying (`alert`, `appendix`, `utils`, ...), cetz, cetz-plot's `plot` and fletcher:
//   settings   palette-name, font, pal (colour roles), sizes (type scale)
//   theme      slides-theme, title-slide, thanks-slide, backup
//   text       concept, muted, lead, punchline, doi-link, arxiv-link
//   blocks     tint-box, aside, booktabs, with-source
//   figures    cut-box, mark-arrow, mark-ring, mark-note
//   plots      plot-colours, things, thing, series, band, greys, ink, maps, plot-canvas, tick-label

#import "@preview/touying:0.8.0": *
#import themes.simple: simple-theme
#import "@preview/cetz:0.5.3"
#import "@preview/cetz-plot:0.1.4": plot
#import "@preview/fletcher:0.6.0" as fletcher: diagram, edge, node

// ------------------------------------------------------------------ settings

// Palette: cas (default), tol, okabe-ito, metropolis, tab10.
#let palette-name = "cas"

// Text font: the first family of the template's list that `typst fonts` lists on this machine.
#let font = "Liberation Sans"

// Colour roles, for text, boxes and schematics: title and text; concept (named concepts, column
// heads); alert (key numbers, key punchlines); mark (arrows, rings and lead words drawn on
// figures); link (citations and links); muted (secondary text); tint (category-box fill, stroked
// in concept); aside (neutral boxes). Data take the colours of their things instead (see plots).
#let palettes = (
  // Measured from official sources: ITP wordmark navy, itp.cas.cn accent red and link blue.
  // CAS (cas.cn logo #004098) and UCAS (ucas.ac.cn #0C4994) share this blue family.
  cas: (
    title: black,
    text: black,
    concept: rgb("#002E85"),
    alert: rgb("#CA3434"),
    mark: rgb("#CA3434"),
    link: rgb("#0046CE"),
    muted: rgb("#5F6B7A"),
    tint: rgb("#002E85").lighten(88%),
    aside: rgb("#F2F4F7"),
  ),
  // Paul Tol's vibrant scheme with his pale blue as the tint (personal.sron.nl/~pault).
  tol: (
    title: black,
    text: black,
    concept: rgb("#0077BB"),
    alert: rgb("#CC3311"),
    mark: rgb("#EE7733"),
    link: rgb("#009988"),
    muted: rgb("#5F6B7A"),
    tint: rgb("#BBCCEE"),
    aside: rgb("#F2F4F7"),
  ),
  // Okabe-Ito colour-universal-design set (jfly.uni-koeln.de/color).
  okabe-ito: (
    title: black,
    text: black,
    concept: rgb("#0072B2"),
    alert: rgb("#D55E00"),
    mark: rgb("#E69F00"),
    link: rgb("#009E73"),
    muted: rgb("#5F6B7A"),
    tint: rgb("#0072B2").lighten(88%),
    aside: rgb("#F2F4F7"),
  ),
  // Beamer metropolis (mtheme): dark-teal text, one orange, green examples.
  metropolis: (
    title: rgb("#23373B"),
    text: rgb("#23373B"),
    concept: rgb("#23373B"),
    alert: rgb("#EB811B"),
    mark: rgb("#EB811B"),
    link: rgb("#14B03D"),
    muted: rgb("#5F6B7A"),
    tint: rgb("#23373B").lighten(88%),
    aside: rgb("#F2F4F7"),
  ),
  // matplotlib tab10, matching default matplotlib figures.
  tab10: (
    title: black,
    text: black,
    concept: rgb("#1F77B4"),
    alert: rgb("#D62728"),
    mark: rgb("#FF7F0E"),
    link: rgb("#2CA02C"),
    muted: rgb("#5F6B7A"),
    tint: rgb("#1F77B4").lighten(88%),
    aside: rgb("#F2F4F7"),
  ),
)
#let pal = palettes.at(palette-name)

// Type scale. Title slide: speaker 23pt, institution 20pt, event 19pt, paper 15pt.
#let sizes = (
  body: 18pt,
  note: 17pt, // notes placed on canvases
  label: 15pt, // labels inside diagrams, sub-captions
  small: 13pt, // citations, captions, figure source lines
  tick: 11pt, // tick labels and level values drawn in canvases (11-12pt)
  punchline: 24pt,
  thanks: 36pt,
)

// ------------------------------------------------------------------ theme

// `event`: (name: content, url: str, dates: content), url and dates optional.
// `paper`: content, the paper the talk is based on. `logo`: content, usually an image.
// Level-2 headings start slides; level-1 headings make no slide.
#let slides-theme(
  title: none,
  speaker: none,
  institution: none,
  event: none,
  paper: none,
  logo: none,
  body,
) = {
  let heading = text(1.2em, weight: "bold", fill: pal.title, utils.display-current-heading(level: 2))
  show: simple-theme.with(
    aspect-ratio: "16-9",
    header: none,
    header-right: none,
    primary: pal.alert,
    subslide-preamble: block(below: 0.9em, if logo == none { heading } else {
      grid(columns: (1fr, auto), column-gutter: 12pt, align: horizon, heading, logo)
    }),
    config-info(title: title, author: speaker, institution: institution),
    // One slide per page: overflowing content raises a warning instead of a new page.
    config-common(show-strong-with-alert: false, breakable: false, new-section-slide-fn: none),
    config-store(event: event, paper: paper, logo: logo),
  )
  set text(font: font, size: sizes.body, fill: pal.text, lang: "en")
  body
}

#let title-slide(config: (:)) = touying-slide-wrapper(self => {
  let info = self.info
  let (event, paper, logo) = (self.store.event, self.store.paper, self.store.logo)
  self = utils.merge-dicts(
    self,
    config-common(freeze-slide-counter: true),
    config-page(background: if logo != none { align(top + right, pad(top: 36pt, right: 36pt, logo)) }),
  )
  let body = {
    text(1.4em, weight: "bold", fill: pal.title, info.title)
    v(1.5em)
    text(23pt, info.author)
    parbreak()
    text(20pt, info.institution)
    if event != none {
      let url = event.at("url", default: none)
      let dates = event.at("dates", default: none)
      v(0.9em)
      text(19pt)[
        #if url == none { event.name } else { link(url, event.name) }
        #if dates != none [\ #text(fill: pal.muted, dates)]
      ]
    }
    if paper != none {
      v(1.9em)
      align(left, text(15pt, paper))
    }
  }
  touying-slide(self: self, config: config, setting: b => align(center + horizon, b), body)
})

#let thanks-slide(body: [Thanks for your attention!]) = touying-slide-wrapper(self => {
  self = utils.merge-dicts(self, config-common(freeze-slide-counter: true))
  touying-slide(self: self, setting: b => align(center + horizon, b), text(sizes.thanks, body))
})

// Backup slides after the thanks slide: `#show: backup`. They leave the slide total alone and
// show no counter.
#let backup(body) = touying-set-config(
  utils.merge-dicts(config-common(appendix: true), config-store(footer-right: none)),
  body,
  defer: true,
)

// ------------------------------------------------------------------ text

#let concept(body) = text(fill: pal.concept, body)
#let muted(body) = text(fill: pal.muted, body)
// Bold lead word of a note on a figure, in the mark colour.
#let lead(body) = text(fill: pal.mark, weight: "bold", body)

// A slide's takeaway: one centred line at the end; `key: true` for the key question or result.
#let punchline(key: false, body) = align(center, text(
  size: sizes.punchline,
  fill: if key { pal.alert } else { pal.text },
  body,
))

// Journal reference linked through its DOI.
#let doi-link(doi, body) = link("https://doi.org/" + doi, text(fill: pal.link, body))
// arXiv link pinned to a version ("2403.00754v2"); `page` links into the PDF, for a figure.
#let arxiv-link(id, page: none, body) = link(
  if page == none { "https://arxiv.org/abs/" + id } else { "https://arxiv.org/pdf/" + id + "#page=" + str(page) },
  text(fill: pal.link, body),
)

// ------------------------------------------------------------------ blocks

// Category box: `color` lightened 88 % with a 0.6pt stroke of `color`; default the palette's
// concept colour and tint.
#let tint-box(color: none, body) = block(
  fill: if color == none { pal.tint } else { color.lighten(88%) },
  stroke: 0.6pt + if color == none { pal.concept } else { color },
  inset: 0.6em,
  radius: 3pt,
  body,
)
#let aside(body) = block(fill: pal.aside, inset: 0.6em, body)

// Booktabs table: top, mid and bottom rules, no vertical lines.
#let booktabs(columns: auto, align: center + horizon, header: (), ..cells) = table(
  columns: columns,
  align: align,
  stroke: none,
  inset: (x: 0.7em, y: 0.4em),
  table.hline(stroke: 1pt),
  table.header(..header.map(h => text(weight: "bold", h))),
  table.hline(stroke: 0.6pt),
  ..cells.pos(),
  table.hline(stroke: 1pt),
)

// A third-party figure with its source line underneath.
#let with-source(figure, source) = stack(spacing: 0.3em, figure, align(center, text(sizes.small, source)))

// ------------------------------------------------------------------ figures

// A region of a vector figure of natural size `size` (from `measure(image(path))`): `x` and `y`
// are (from, to) fractions of its width and height, and the whole figure is drawn `full-width`
// wide, so regions cut at one `full-width` share one type size.
#let cut-box(path, size, x, y, full-width) = {
  let k = full-width / size.width
  box(
    width: (x.at(1) - x.at(0)) * full-width,
    height: (y.at(1) - y.at(0)) * size.height * k,
    clip: true,
    // Both sides given: with only the width, the image would be fitted into the smaller box.
    place(
      top + left,
      dx: -x.at(0) * full-width,
      dy: -y.at(0) * size.height * k,
      image(path, width: full-width, height: size.height * k),
    ),
  )
}

// Marks drawn on a figure in a cetz canvas, as one would mark up a plot by hand. Each lies on a
// white halo `mark-halo` wide, which parts it from any colour of the figure, red included.
#let mark-halo = 1.2pt
#let mark-arrow(from, to, via) = {
  let head = (end: ">", scale: 1.4)
  cetz.draw.bezier(from, to, via, stroke: 1.8pt + 2 * mark-halo + white, mark: head + (fill: white))
  cetz.draw.bezier(from, to, via, stroke: 1.8pt + pal.mark, mark: head + (fill: pal.mark))
}
#let mark-ring(center, radius) = {
  cetz.draw.circle(center, radius: radius, stroke: 1.8pt + 2 * mark-halo + white)
  cetz.draw.circle(center, radius: radius, stroke: 1.8pt + pal.mark)
}
// A note on a canvas of length 1cm: `width` in cm, top-left corner at `pos`.
#let mark-note(pos, width, body) = cetz.draw.content(
  pos,
  box(width: width * 1cm, text(sizes.note, body)),
  anchor: "north-west",
)

// ------------------------------------------------------------------ plots

// Plot colours, from plot-colours.toml beside the deck, which figs/plot_colours.py reads too. Each
// thing shown in data (the speaker's result, another work, a dataset) keeps one colour on every
// slide: in native plots, drawn charts and the speaker's own figures.
#let plot-colours = toml("plot-colours.toml")
#let ink = rgb(plot-colours.style.ink) // text, axes and ticks of plots
// Context: `dark` for reference lines and thresholds, `light` for other works in the background.
#let greys = (dark: rgb(plot-colours.greys.dark), light: rgb(plot-colours.greys.light))

// Thing colours by name: each thing, in order, takes the next scheme colour not named under
// [colour]; a thing named there takes that scheme colour or black.
#let things = {
  let scheme = plot-colours.scheme
  let fixed = plot-colours.at("colour", default: (:))
  let free = scheme.order.filter(c => c not in fixed.values())
  let unnamed = plot-colours.things.filter(t => t not in fixed)
  assert(unnamed.len() <= free.len(), message: (
    "plot-colours.toml: " + str(unnamed.len()) + " things for " + str(free.len()) + " free scheme colours; "
      + "draw a background thing in greys.light, or give it the colour of a thing it never shares a slide with"
  ))
  let names = unnamed.zip(free).to-dict() + fixed
  plot-colours
    .things
    .map(t => {
      let c = names.at(t)
      assert(c == "black" or c in scheme.hex, message: "plot-colours.toml: unknown colour " + repr(c) + " for " + t)
      (t, if c == "black" { black } else { rgb(scheme.hex.at(c)) })
    })
    .to-dict()
}

// WCAG contrast of a colour against white.
#let contrast-on-white(c) = {
  let linear(v) = if v <= 0.04045 { v / 12.92 } else { calc.pow((v + 0.055) / 1.055, 2.4) }
  let (r, g, b) = rgb(c).components(alpha: false).map(v => linear(v / 100%))
  1.05 / (0.2126 * r + 0.7152 * g + 0.0722 * b + 0.05)
}
// A colour for text: mixed toward black in Oklab, in 1 % steps, until 4.5:1 on white, as
// `text_colour` in figs/plot_colours.py.
#let text-colour(c) = {
  let shade(t) = rgb(color.mix((c, 100% - t), (black, t), space: oklab))
  let t = 0%
  while contrast-on-white(shade(t)) < 4.5 { t += 1% }
  shade(t)
}
#let thing-text = things.pairs().map(((t, c)) => (t, text-colour(c))).to-dict()

// Text naming a thing, in its colour darkened for text: `#thing("model")[this work]`.
#let thing(name, body) = text(fill: thing-text.at(name), body)
// cetz-plot styles: a thing's line, `plot.add(.., style: series("model"))`, and its band,
// `plot.add-fill-between(.., style: band("model"))`, added before the line.
#let series(name) = (stroke: plot-colours.style.line-width * 1pt + things.at(name))
#let band(name) = (
  fill: things.at(name).transparentize((1 - plot-colours.style.band-opacity) * 100%),
  stroke: none,
)

// Colour maps as gradients (`maps.sequential.sample(30%)`): sequential for densities, diverging
// for signed quantities centred on zero. 2D maps are drawn in matplotlib with
// figs/plot_colours.py; these serve colour bars and fills drawn in the deck.
#let maps = {
  let builtin = (viridis: color.map.viridis, cividis: color.map.cividis, mako: color.map.mako)
  let get(name) = if name in builtin { gradient.linear(..builtin.at(name)) } else {
    gradient.linear(..plot-colours.maps.stops.at(name).map(rgb), space: rgb)
  }
  (sequential: get(plot-colours.maps.sequential), diverging: get(plot-colours.maps.diverging))
}

// A native plot: a cetz canvas holding one `plot.plot`, with tick labels at sizes.tick and axes,
// ticks and labels in `ink`; legends are frameless. Label a data point through `plot.add-anchor`
// and `content` after the plot: content inside `plot.annotate` inflates the canvas (cetz-plot 0.1.4).
#let plot-canvas(length: 1cm, body) = {
  set text(size: sizes.tick, fill: ink)
  cetz.canvas(length: length, {
    let width = plot-colours.style.axes-line-width
    cetz.draw.set-style(
      axes: (stroke: width * 1pt + ink, tick: (stroke: width * 1pt + ink, minor-stroke: width * 0.5pt + ink)),
      legend: (stroke: none, fill: none),
    )
    body
  })
}
// Tick labels in the text font, as in matplotlib figures (cetz-plot sets them as math):
// `plot.plot(.., x-format: tick-label, y-format: tick-label)`.
#let tick-label(v) = str(calc.round(v, digits: 3))

// FTCF talk, figure-heavy version revised after A. Nefediev's comments:
// charm sector stressed throughout, no commas between formulae, conclusions as a pitch.
// v3: the comments on v2 applied (BOEFT and lattice citations, s-channel counting diagram, LSE diagrams).
// v4: the lattice and solutions slides drawn as canvases, with marks pointing into their figures.
// Build: typst compile FTCF-v4.typ

#import "@preview/touying:0.8.0": *
#import themes.simple: *
#import "@preview/cetz:0.4.2"
#import "BOchiEFT.typ": bo-figure, key-stroke, ome-counting-diagram, transition-diagram

// English ITP wordmark, set in the seal's navy for a white background:
// http://english.itp.cas.cn/images/en_logo.png
#let itp-wordmark-width = 134pt
#let itp-wordmark = image(
  "figs/itp-cas-english.png",
  width: itp-wordmark-width,
  alt: "Institute of Theoretical Physics, Chinese Academy of Sciences",
)

#show: simple-theme.with(
  aspect-ratio: "16-9",
  header: none,
  subslide-preamble: block(
    below: 0.9em,
    grid(
      columns: (1fr, itp-wordmark-width),
      column-gutter: 12pt,
      align: horizon,
      text(1.2em, weight: "bold", utils.display-current-heading(level: 2)), itp-wordmark,
    ),
  ),
  config-info(
    title: [Towards Born-Oppenheimer chiral effective field theory],
    author: [Yu Zhang],
  ),
  config-common(show-strong-with-alert: false),
)
#set text(font: "Arial", size: 18pt, lang: "en")

#let short-col = blue // short-range physics, lattice
#let long-col = rgb("#FF6600") // long-range physics, experiment
#let ref-col = rgb("#507831") // links to references

// Journal reference linked through its DOI.
#let doi-link(doi, body) = link("https://doi.org/" + doi, text(fill: ref-col, body))

// Compact-bottomonium probability as a colour: blue (molecular) to magenta (compact),
// matching the colour bar of the pole-trajectory figure.
#let mol-col = rgb("#1f6fb4")
#let comp-col = rgb("#c8217f")
#let pbb-col(p) = color.mix((mol-col, 100 - p), (comp-col, p), space: oklab)

// ------------------------------------------------------------------ figures

// Bulava et al. (2024), Fig. 9: lattice static energies at the physical point, as a vector crop
// with its axes and inset intact, and its citation.
#let bulava-fig9(width) = align(center, stack(
  spacing: 0.2em,
  image(
    "figs/bulava-2024-fig9.pdf",
    width: width,
    alt: "Physical-point static energies with an inset showing the two string-breaking regions.",
  ),
  text(size: 13pt)[
    Bulava _et al._, #doi-link("10.1016/j.physletb.2024.138754")[Phys. Lett. B 854 (2024) 138754],
    #link("https://arxiv.org/pdf/2403.00754v2#page=8")[Fig. 9]
  ],
))

// A region of a vector figure of natural size `size`: `x` and `y` are fractions of its width and
// height, and the whole figure is drawn `full-width` wide, so regions cut at one `full-width`
// share one type size.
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
// Arrows and rings drawn on a figure, as one would mark up a plot on a slide.
#let mark-col = rgb("#FF6600")
#let mark-stroke = 1.8pt + mark-col
#let mark-arrow(from, to, via) = cetz.draw.bezier(
  from,
  to,
  via,
  stroke: mark-stroke,
  mark: (end: ">", fill: mark-col, scale: 1.4),
)
#let mark-ring(center, radius) = cetz.draw.circle(center, radius: radius, stroke: mark-stroke)

// The paper's pole-trajectory figure: (a) and (b) on top, (c) below, the C-axis title at the bottom.
#let trajectory-fig = "figs/levels_three_channel_projected.pdf"

// The pole-trajectory slide as one canvas: (a) and (b) on the left, without the colour bar, which
// a legend replaces; (c) at the bottom right; notes around them, each with an arrow to what it
// describes. Canvas positions are in cm, y downward from the top left; positions on the figure
// are fractions of its width and height, read off the figure.
#let trajectory-canvas = context {
  let size = measure(image(trajectory-fig))
  let full = 11cm // width of the whole figure
  let fw = full / 1cm
  let fh = fw * (size.height / size.width)
  let c0 = (16.6, 6.2) // top left of (c)
  let ab(fx, fy) = (fx * fw, -fy * fh)
  let c(fx, fy) = (c0.at(0) + fx * fw, -(c0.at(1) + (fy - 0.68) * fh))
  let lead(body) = text(fill: mark-col, weight: "bold", body)
  cetz.canvas(length: 1cm, {
    import cetz.draw: *
    let piece(pos, x, y) = content(pos, cut-box(trajectory-fig, size, x, y, full), anchor: "north-west", padding: 0)
    let note(pos, width, body) = content(pos, box(width: width * 1cm, text(size: 17pt, body)), anchor: "north-west")
    // the tick-label row is cut wider than the panels, to keep the last label of (b) whole
    piece((0, 0), (0, 0.874), (0, 0.647))
    piece((0, -0.647 * fh), (0, 0.9), (0.647, 0.68))
    piece((0, -0.68 * fh), (0, 0.874), (0.958, 1))
    piece((c0.at(0), -c0.at(1)), (0, 0.87), (0.68, 1))

    // (b), left end: the shallow X_b just below threshold
    note((11, -0.3), 15, [#lead[Shallow scenario]: $X_b$ just below threshold, as in BOEFT studies])
    mark-arrow((10.9, -0.7), ab(0.536, 0.088), (7.8, -0.7))
    // avoided crossing, in (b) and in the compact content of (c)
    mark-ring(ab(0.703, 0.233), (0.38, 0.28))
    mark-ring(c(0.533, 0.840), (0.48, 0.76))
    note((11, -2.2), 15, [#lead[Avoided crossing]: the near-threshold states exchange their compact content])
    mark-arrow((10.9, -2.6), (8.02, -3.5), (9.0, -2.6))
    mark-arrow((25.5, -2.95), (23.0, -8.75), (25.6, -8.75))
    // (b), right end: the X_b of the physical fit, on the measured 10.513 GeV
    note((11, -4.3), 10, [#lead[Physical fit]: deeply bound molecular $X_b$ at the measured 10.513 GeV])
    mark-arrow((10.9, -4.85), ab(0.861, 0.306), (10.2, -4.86))
    // line colour, replacing the colour bar: a long bar with small end labels under it
    rect((11, -6.85), (16.2, -7.15), fill: gradient.linear(mol-col, comp-col, space: oklab), stroke: 0.5pt)
    content((11, -7.2), text(size: 11pt)[molecular], anchor: "north-west")
    content((16.2, -7.2), text(size: 11pt)[compact], anchor: "north-east")
    // (a): the spurious deep pole, absent from (b)
    note((11, -8.1), 5.2, [#lead[Spurious deep pole] from the $1 slash r^3$ OME tensor force, projected out in (b)])
    mark-arrow((10.9, -8.5), ab(0.449, 0.603), (7.6, -9.0))
  })
}

// The lattice slide as one canvas. Bulava et al. Fig. 9 carries cartoons of what the lattice
// computes: the string between a static b̄ and b at short distance, under the rising level, and
// the B B̄ pair it breaks into at large distance, under the flat level; arrows point at the two
// string-breaking distances. The matrix potential fitted to the levels is on the right, the B B̄
// projection below. Positions in cm, y downward from the top left; `rv(r, v)` is the point at
// r/√t0 = r and (V - 2E)√t0 = v in the main panel, through its axes as read off the figure.
#let lattice-canvas = context {
  let path = "figs/bulava-2024-fig9.pdf"
  let size = measure(image(path))
  let fw = 13.0 // figure width
  let fh = fw * (size.height / size.width)
  let rv(r, v) = ((0.1079 + 0.08731 * (r - 2)) * fw, -(0.0272 + 0.5783 * (0.4 - v)) * fh)
  let lead(body) = text(fill: mark-col, weight: "bold", body)
  cetz.canvas(length: 1cm, {
    import cetz.draw: *
    let lbl(pos, anchor, body, size: 14pt) = content(pos, text(size: size, body), anchor: anchor, padding: 0.05)
    // a flux tube, a static source (b̄ open, b filled) and a light quark
    let tube(a, b) = rect(
      (a.at(0), a.at(1) - 0.07),
      (b.at(0), b.at(1) + 0.07),
      radius: 0.07,
      fill: luma(185),
      stroke: none,
    )
    let source(p, anti) = circle(p, radius: 0.13, fill: if anti { white } else { black }, stroke: 0.9pt)
    let light(p) = circle(p, radius: 0.075, fill: rgb("#2b8a3e"), stroke: none)

    content((0, 0), image(path, width: fw * 1cm), anchor: "north-west", padding: 0)
    content((fw / 2, -fh - 0.1), anchor: "north", text(size: 13pt)[
      Bulava _et al._, #doi-link("10.1016/j.physletb.2024.138754")[Phys. Lett. B 854 (2024) 138754],
      #link("https://arxiv.org/pdf/2403.00754v2#page=8")[Fig. 9], annotated
    ])

    // short distance: the string between static b̄ and b, under the rising level
    let (s0, s1) = (rv(3.7, -0.8), rv(6.1, -0.8))
    tube(s0, s1)
    source(s0, true)
    source(s1, false)
    lbl((s0.at(0) - 0.16, s0.at(1)), "east", $macron(b)$)
    lbl((s1.at(0) + 0.16, s1.at(1)), "west", $b$)
    line(
      (s0.at(0), s0.at(1) + 0.42),
      (s1.at(0), s1.at(1) + 0.42),
      stroke: 0.7pt,
      mark: (start: ">", end: ">", fill: black, scale: 0.6),
    )
    lbl(((s0.at(0) + s1.at(0)) / 2, s0.at(1) + 0.42), "south", $r$)
    lbl(((s0.at(0) + s1.at(0)) / 2, s0.at(1) - 0.15), "north", lead[string])
    mark-arrow(rv(5.85, -0.6), rv(6.05, -0.33), rv(6.3, -0.5))

    // large distance: the string broken into B B̄, under the flat B B̄ level
    let yb = rv(10, -0.1).at(1)
    tube((9.8, yb), (10.3, yb))
    tube((11.0, yb), (11.5, yb))
    source((9.8, yb), true)
    light((10.3, yb))
    light((11.0, yb))
    source((11.5, yb), false)
    lbl((9.6, yb), "east", $B$)
    lbl((11.7, yb), "west", $macron(B)$)

    // the two string-breaking distances, marked by the bars of the figure
    lbl(rv(7.95, 0.27), "east", lead[string breaking], size: 15pt)
    mark-arrow(rv(8.0, 0.22), rv(8.38, 0.09), rv(8.25, 0.25))
    mark-arrow(rv(8.0, 0.29), rv(9.18, 0.2), rv(8.9, 0.32))

    // the matrix potential fitted to the levels
    content((fw + 0.5, -(fh + 0.55) / 2), anchor: "west", box(width: 12.9cm)[
      Matrix potential:
      $
        mat(
          delim: "(",
          V(r), #text(fill: red)[$sqrt(2) g_l$], g_s;
          #text(fill: red)[$sqrt(2) g_l$], hat(E)_1, 0;
          g_s, 0, hat(E)_2
        )
      $
      #text(size: 15pt)[
        basis ${macron(b)b, B macron(B), B_s macron(B)_s}$ #h(1em) $g_l = 35.0(5)_"stat" (3)_"sys"$ MeV
      ]
      $
        lr(chevron.l B macron(B)^*(""^3S_1) mid(|) hat(g) mid(|) [macron(b)b]_1(n P) chevron.r) = g psi_n (p)
      $
    ])

    // the B B̄ operator in BO quantum numbers
    content((0, -fh - 1.2), anchor: "north-west", box(width: 26cm)[
      Lattice $B macron(B)$ operator projected onto $lr(|j_ell, lambda_ell chevron.r)$ and $lr(|s_(macron(b)b), m_(macron(b)b) chevron.r)$:
      #v(0.3em)
      - $lr(|B macron(B) chevron.r) = 1/2 lr(|0_ell, 0 chevron.r) lr(|0_(macron(b)b), 0 chevron.r)
        + 1/2 sum_(lambda_ell = plus.minus 1, 0) (-1)^(lambda_ell + 1) lr(|1_ell, lambda_ell chevron.r) lr(|1_(macron(b)b), -lambda_ell chevron.r)$
      - $g = underbrace(2, lr(|1_ell\, 0 chevron.r) lr(|1_(macron(b)b)\, 0 chevron.r) "term") times underbrace(1 / sqrt(3), Sigma_g^(+') -> S"-wave") times underbrace(sqrt(2) g_l, "lattice") = 57$ MeV
    ])
  })
}

// Distance scales: which approach covers which range, and where the information comes from.
#let scales-figure = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let (x0, xm, x1) = (3.4, 13.6, 25.2)
  let lbl(pos, anchor, body, size: 15pt) = content(pos, text(size: size, body), anchor: anchor, padding: 0.1)
  let solid(a, b, y, col, body) = {
    rect((a, y - 0.38), (b, y + 0.38), fill: col.lighten(70%), stroke: 0.6pt + col)
    lbl(((a + b) / 2, y), "center", body)
  }
  let dashed(a, b, y, body) = {
    rect((a, y - 0.38), (b, y + 0.38), stroke: (paint: gray, dash: "dashed", thickness: 0.8pt))
    lbl(((a + b) / 2, y), "center", text(fill: luma(90), body))
  }
  // sources of information
  rect((x0, 1.1), (xm - 0.1, 3.0), fill: short-col.lighten(90%), stroke: 0.6pt + short-col)
  lbl(((x0 + xm) / 2, 2.5), "center", text(fill: short-col)[*Lattice QCD*], size: 17pt)
  lbl(((x0 + xm) / 2, 1.6), "center")[static $Q macron(Q)$ potentials, string breaking]
  rect((xm + 0.1, 1.1), (x1, 3.0), fill: long-col.lighten(88%), stroke: 0.6pt + long-col)
  lbl(((xm + x1) / 2, 2.5), "center", text(fill: long-col)[*Experiment*], size: 17pt)
  lbl(((xm + x1) / 2, 1.6), "center")[line shapes, branching fractions]
  // distance axis
  line((x0, 0.45), (x1 + 0.5, 0.45), stroke: 0.8pt, mark: (end: "stealth", fill: black))
  lbl((x1 + 0.5, 0.45), "west")[$r$]
  line((xm, 0.3), (xm, 0.6), stroke: 0.8pt)
  lbl((xm, 0.3), "north", [$1 slash Lambda_"QCD"$], size: 13pt)
  lbl(((x0 + xm) / 2, 0.45), "south", text(fill: luma(90))[quarks and gluons], size: 13pt)
  lbl(((xm + x1) / 2, 0.45), "south", text(fill: luma(90))[hadrons], size: 13pt)
  // approaches
  lbl((x0 - 0.3, -0.9), "east", [*BOEFT*], size: 16pt)
  solid(x0, xm - 0.1, -0.9, short-col)[Schrödinger eqs. with lattice potentials]
  dashed(xm + 0.1, x1, -0.9)[long range parametrised]
  lbl((x0 - 0.3, -2.0), "east", [*$chi$EFT*], size: 16pt)
  dashed(x0, xm - 0.1, -2.0)[expansion in $Q slash Lambda_chi$]
  solid(xm + 0.1, x1, -2.0, long-col)[chiral EFT: meson exchanges]
})

// Heavy-meson line from `a` to `b`: single line B, double line B*. Returns cetz draw commands.
#let meson-line(a, b, starred) = {
  import cetz.draw: line
  if starred {
    let (dx, dy) = (b.at(0) - a.at(0), b.at(1) - a.at(1))
    let l = calc.sqrt(dx * dx + dy * dy)
    let (nx, ny) = (-dy / l * 0.055, dx / l * 0.055)
    line((a.at(0) + nx, a.at(1) + ny), (b.at(0) + nx, b.at(1) + ny), stroke: 0.8pt)
    line((a.at(0) - nx, a.at(1) - ny), (b.at(0) - nx, b.at(1) - ny), stroke: 0.8pt)
  } else { line(a, b, stroke: 0.8pt) }
}

// The three pieces of the LO potential as diagrams; `kind` is "s", "t" or "c".
// Single line B, double line B*; no B B φ vertex, so φ exchange turns B B̄* into B* B̄.
#let piece-diagram(kind) = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let lbl(pos, anchor, body) = content(pos, text(size: 15pt, body), anchor: anchor, padding: 0.08)
  let dot(p) = circle(p, radius: 0.08, fill: black, stroke: none)
  let out = if kind == "t" { ($B^*$, $macron(B)$) } else { ($B$, $macron(B)^*$) }
  if kind == "s" {
    meson-line((0, 2), (1.4, 1), false)
    meson-line((0, 0), (1.4, 1), true)
    meson-line((3.6, 1), (5, 2), false)
    meson-line((3.6, 1), (5, 0), true)
    line((1.4, 1), (3.6, 1), stroke: 2pt + red)
    dot((1.4, 1))
    dot((3.6, 1))
    lbl((2.5, 1.12), "south", text(fill: red)[$[macron(b)b]_1(n P)$])
  } else if kind == "t" {
    meson-line((0, 2), (2.5, 2), false)
    meson-line((2.5, 2), (5, 2), true)
    meson-line((0, 0), (2.5, 0), true)
    meson-line((2.5, 0), (5, 0), false)
    line((2.5, 2), (2.5, 0), stroke: (thickness: 0.8pt, dash: "dashed"))
    dot((2.5, 2))
    dot((2.5, 0))
    lbl((2.62, 1), "west", text(fill: red)[$pi, eta$])
  } else {
    meson-line((0, 2), (2.5, 1), false)
    meson-line((0, 0), (2.5, 1), true)
    meson-line((2.5, 1), (5, 2), false)
    meson-line((2.5, 1), (5, 0), true)
    rect((2.28, 0.78), (2.72, 1.22), fill: red, stroke: none)
  }
  lbl((0, 2), "east", $B$)
  lbl((0, 0), "east", $macron(B)^*$)
  lbl((5, 2), "west", out.at(0))
  lbl((5, 0), "west", out.at(1))
})

// s-channel bottomonium exchange B B̄* -> B B̄* in the layout of `ome-counting-diagram`, with the
// order of each piece: S-wave vertices O(Q^0); the propagator O(Q^-2) near threshold, O(Q^0) far
// from it.
#let s-counting-diagram = cetz.canvas(length: 1.3cm, {
  import cetz.draw: *
  let label(pos, anchor, body, fill: black) = content(
    pos,
    text(size: 15pt, fill: fill, body),
    anchor: anchor,
    padding: 0.08,
  )
  let (x1, x2, w) = (1.5, 4.9, 6.4) // the two vertices and the total width
  meson-line((0, 2), (x1, 1), false)
  meson-line((0, 0), (x1, 1), true)
  meson-line((x2, 1), (w, 2), false)
  meson-line((x2, 1), (w, 0), true)
  line((x1, 1), (x2, 1), stroke: 2pt + red)
  circle((x1, 1), radius: 0.07, fill: black, stroke: none)
  circle((x2, 1), radius: 0.07, fill: black, stroke: none)
  label((0, 2.12), "south", $B(bold(p))$)
  label((w, 2.12), "south", $B(bold(p)')$)
  label((0, -0.14), "north", $macron(B)^*(-bold(p))$)
  label((w, -0.14), "north", $macron(B)^*(-bold(p)')$)
  label(((x1 + x2) / 2, 1.12), "south", text(fill: red)[$[macron(b)b]_1(n P)$])
  label(((x1 + x2) / 2, 0.88), "north", [$cal(O)(Q^(-2))$ or $cal(O)(Q^0)$], fill: key-stroke)
  // vertex orders inside the wedge of the two meson lines
  label((x1 - 0.5, 1), "east", $cal(O)(Q^0)$, fill: key-stroke)
  label((x2 + 0.5, 1), "west", $cal(O)(Q^0)$, fill: key-stroke)
})

// The LSE solved as its resummation series T = V + V G V + V G V G V + ...: a two-meson state is a
// pair of lines; circle the amplitude T, square the potential V; the pair of lines between two
// squares is the two-meson propagator G.
#let resummation-diagram = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let lbl(pos, anchor, body, size: 16pt) = content(pos, text(size: size, body), anchor: anchor, padding: 0.08)
  let h = 0.25 // half the distance between the two meson lines
  let (leg, side, prop, gap) = (0.7, 0.9, 1.3, 1.4) // external lines, V square, G, between terms
  // the lines run through the blobs, which are drawn on top
  let pair(x0, x1) = {
    line((x0, h), (x1, h), stroke: 0.8pt)
    line((x0, -h), (x1, -h), stroke: 0.8pt)
  }
  // n potentials joined by n - 1 propagators, starting at x
  let width(n) = 2 * leg + n * side + (n - 1) * prop
  let chain(x, n) = {
    pair(x, x + width(n))
    for i in range(n) {
      let x0 = x + leg + i * (side + prop)
      rect((x0, -side / 2), (x0 + side, side / 2), fill: white, stroke: 0.8pt)
      lbl((x0 + side / 2, 0), "center", $V$)
    }
  }
  pair(0, 3.6)
  circle((1.8, 0), radius: 0.6, fill: luma(215), stroke: 0.8pt)
  lbl((1.8, 0), "center", $T$)
  lbl((0.6, h), "south", $alpha, p$, size: 15pt)
  lbl((3.0, h), "south", $alpha', p'$, size: 15pt)
  let x = 3.6
  for n in (1, 2, 3) {
    lbl((x + gap / 2, 0), "center", if n == 1 { $=$ } else { $+$ }, size: 20pt)
    x += gap
    chain(x, n)
    if n == 2 {
      let xg = x + leg + side + prop / 2 // centre of the propagator
      lbl((xg, side / 2), "south", $alpha'', q < Lambda$, size: 15pt)
      lbl((xg, -h), "north", $G$, size: 15pt)
    }
    x += width(n)
  }
  lbl((x + gap / 2, 0), "center", $+$, size: 20pt)
  lbl((x + gap, 0), "west", $dots.c$, size: 20pt)
})

// V of the LSE as the sum of its three pieces, with the channels each piece acts in.
#let potential-row = {
  let piece(kind) = scale(95%, reflow: true, piece-diagram(kind))
  let note(body) = text(size: 14pt, fill: luma(90), body)
  grid(
    columns: 6,
    column-gutter: 0.6em,
    row-gutter: 0.3em,
    align: center + horizon,
    $V = display(sum_(n = 1)^N)$, piece("s"), $+$, piece("t"), $+$, piece("c"),
    [], note[$S$-wave], [], note[tensor force, \ 3-body cuts], [], note[$S$-wave],
  )
}

// Mass in GeV to height in cm on the broken axis of the solutions slide.
#let fit-y(m) = if m < 10.4 { (m - 9.85) / 0.45 * 3.0 } else { 3.65 + (m - 10.49) / 0.13 * 6.0 }

// The solutions slide as one canvas: measured levels and the physical fit on the left, on a broken
// mass axis and coloured by compact content; on the right the fit, notes pointing at the states
// they describe, and the shallow case. Positions in cm; a level of mass m sits at height
// fit-y(m), the physical-fit levels span x = 5.55 to 7.85 and their labels end near x = 10.3.
#let solutions-canvas = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let y = fit-y
  let lbl(pos, anchor, body, size: 13pt) = content(pos, text(size: size, body), anchor: anchor, padding: 0.06)
  let note(pos, width, body) = content(pos, box(width: width * 1cm, text(size: 17pt, body)), anchor: "north-west")
  let lead(body) = text(fill: mark-col, weight: "bold", body)
  let w = 1.15
  // axis with a break
  line((-0.2, 0), (-0.2, y(10.30)), stroke: 0.7pt)
  line((-0.2, y(10.49)), (-0.2, y(10.62)), stroke: 0.7pt)
  for yy in (y(10.30) + 0.23, y(10.49) - 0.15) {
    line((-0.4, yy - 0.08), (0.0, yy + 0.08), stroke: 0.7pt)
  }
  for (m, s) in ((9.9, "9.90"), (10.1, "10.10"), (10.3, "10.30"), (10.5, "10.50"), (10.55, "10.55"), (10.6, "10.60")) {
    line((-0.2, y(m)), (-0.05, y(m)), stroke: 0.7pt)
    lbl((-0.25, y(m)), "east", s, size: 12pt)
  }
  content((-1.85, y(10.25)), text(size: 14pt)[$M$ (GeV)], angle: 90deg)
  // threshold
  line((0, y(10.604)), (10.4, y(10.604)), stroke: (paint: red, thickness: 0.8pt, dash: "dashed"))
  lbl((0, y(10.604)), "south-west", text(fill: red)[$B macron(B)^*$ threshold], size: 12pt)
  // Each level is (mass, compact probability or none).
  let columns = (
    (1.5, [Experiment], ((9.893, none), (10.255, none), (10.513, none))),
    (6.7, [Physical fit], ((9.893, 100), (10.255, 98), (10.513, 2), (10.544, 85))),
  )
  for (x, title, levels) in columns {
    lbl(
      (x, y(10.62) + 0.3),
      "south",
      text(weight: "bold", top-edge: "cap-height", bottom-edge: "descender", title),
      size: 15pt,
    )
    for (m, p) in levels {
      let s = if p == none { 2pt + black } else { 2.6pt + pbb-col(p) }
      line((x - w, y(m)), (x + w, y(m)), stroke: s)
      let txt = if p == none [#m] else [#m #h(0.2em) #text(fill: pbb-col(p))[(#p%)]]
      lbl((x + w + 0.08, y(m)), "west", txt, size: 11pt)
    }
  }
  // colour bar
  rect((2.8, -1.02), (7.3, -0.77), fill: gradient.linear(mol-col, comp-col, space: oklab), stroke: 0.5pt)
  lbl((2.7, -0.89), "east", [molecular], size: 12pt)
  lbl((7.4, -0.89), "west", [compact #h(0.3em) ($cal(P)_(macron(b)b)$)], size: 12pt)

  // the fit
  content((11.3, 10.45), anchor: "north-west", stack(
    spacing: 1.0em, // room for the radical below the heading
    text(fill: blue, weight: "bold")[Fit to the observed spectrum],
    [$Delta M = sqrt(1/3 sum_(n = 1)^3 (M_n - M_n^"exp")^2) =$ #text(fill: red)[$0$]],
  ))
  // the predicted state at 10.544 GeV
  rect((5.35, y(10.544) - 0.36), (10.6, y(10.544) + 0.36), radius: 0.2, stroke: mark-stroke)
  note((11.6, y(10.544) + 1.2), 12.5)[#lead[Prediction] of a predominantly compact state]
  mark-arrow((11.5, y(10.544) + 0.88), (10.65, y(10.544) + 0.15), (11.0, y(10.544) + 0.9))
  // the measured 10.513 GeV peak: molecular in this fit, the compact χ_b1(3P) in the RPP
  rect((0.15, y(10.513) - 0.36), (10.6, y(10.513) + 0.36), radius: 0.2, stroke: mark-stroke)
  note((11.6, y(10.513) + 0.95), 12.5)[
    #lead[Identified as molecular] $X_b$, where the Review of Particle Physics lists the compact $chi_(b 1)(3P)$ \
    #text(
      size: 13pt,
    )[RPP, #doi-link("10.1142/s0217751x26300115")[Int. J. Mod. Phys. A 41 (2026) 2630011]]\
    binding energy $E_B =$ #text(fill: red)[91 MeV] \
  ]
  mark-arrow((11.5, y(10.513) + 0.6), (10.65, y(10.513)), (11.05, y(10.513) + 0.5))
  // the shallow case
  content((11.3, 2.3), anchor: "north-west", block(fill: luma(246), inset: 0.6em, width: 13cm)[
    #set text(size: 15pt)
    *Shallow $X_b$: the BOEFT scenario accessible*\
    #text(size: 13pt)[Brambilla _et al._, #doi-link("10.1103/pdy7-hvg7")[Phys. Rev. Lett. 135 (2025) 131902]]\
    a different binding energy of $X_b$ as #text(fill: red)[1 MeV] \
    best $Delta M approx$#text(fill: red)[15 MeV], against 0 in physical fit\
  ])
})


// Conclusions: lattice QCD and experiment both feed BOχEFT, which describes heavy-quark hadrons.
#let pitch-figure = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let arrow(a, b) = line(a, b, stroke: 1.2pt, mark: (end: "stealth", fill: black))
  let node(a, b, col, body) = {
    rect(a, b, fill: col.lighten(88%), stroke: 0.8pt + col, radius: 0.15)
    content(((a.at(0) + b.at(0)) / 2, (a.at(1) + b.at(1)) / 2), align(center, text(size: 15pt, body)))
  }
  node(
    (0, 0),
    (7, 2.2),
    short-col,
  )[#text(fill: short-col)[*Lattice QCD*] \ static $Q macron(Q)$ potentials \ string breaking]
  node((9.5, 0), (15.5, 2.2), red)[#text(fill: red)[*BO$chi$EFT*] \ chiral EFT + BO \ power counting]
  node((18, 0), (25, 2.2), long-col)[#text(fill: long-col)[*Experiment*] \ charm–tau factory \ masses and line shapes]
  arrow((7, 1.1), (9.5, 1.1))
  arrow((18, 1.1), (15.5, 1.1))
  arrow((12.5, 0), (12.5, -0.8))
  content((12.5, -1.3), text(
    size: 15pt,
  )[quarkonium-like states of heavy quarks])
})
// ------------------------------------------------------------------ slides

#title-slide(
  config: config-page(
    // Match the Simple theme's 2em headline inset at the 18pt deck size.
    background: align(top + right, pad(top: 36pt, right: 36pt, itp-wordmark)),
  ),
)[
  = Towards Born-Oppenheimer \ chiral effective field theory

  #v(1.5em)
  #text(size: 23pt)[Yu Zhang]

  #text(size: 20pt)[Institute of Theoretical Physics, Chinese Academy of Sciences]

  #v(0.9em)
  #text(size: 19pt)[
    #link(
      "https://indico.pnp.ustc.edu.cn/event/6379/",
      [The 8th International Workshop on Future Tau Charm Facilities (FTCF2026)],
    ) \
    #text(fill: luma(85))[22–26 November 2026]
  ]

  #v(1.9em)
  #align(left)[#text(size: 15pt)[
      Yu Zhang, F.-K. Guo, C. Hanhart, A. Nefediev, P. Pütz, “Born-Oppenheimer chiral effective field theory and its application to $X_b$”,
      #link(
        "https://arxiv.org/abs/2610.19066v1",
        text(fill: ref-col)[arXiv:2610.19066 [hep-ph]],
      )]
  ]
]

== Two complementary frameworks
Non-perturbative QCD from two complementary sources of information
#v(0.4em)
#align(center, scale(85%, reflow: true, scales-figure))
#v(0.4em)
- #text(fill: blue)[BOEFT] #text(
    size: 13pt,
  )[(Berwein _et al._, #doi-link("10.1103/PhysRevD.110.094040")[Phys. Rev. D 110 (2024) 094040]\;
    Brambilla _et al._, #doi-link("10.1103/pdy7-hvg7")[Phys. Rev. Lett. 135 (2025) 131902])] \
  - EFT built on Born-Oppenheimer separation, direct connection to lattice potentials
- #text(fill: blue)[$chi$EFT]\
  - Well-developed hadronic EFT describing low-energy hadron–hadron interactions
#v(0.25em)
#align(center, text(
  size: 24pt,
  fill: red,
)[Can we combine the strengths of both frameworks?])

== BO$chi$EFT in a nutshell
- BO separation between slow and fast dynamics $arrow.long.double$ BO symmetries & static potentials
- Plus well-defined $chi$EFT
- Incorporates both compact quarkonium states and hadronic channels
#grid(
  columns: (1fr, 1fr),
  column-gutter: 1.5em,
  row-gutter: 0.6em,
  align: (left + horizon, left + horizon),
  text(fill: blue)[_s_-channel exchange of quarkonium], text(fill: blue)[_t_-channel exchange of light mesons],

  align(center, s-counting-diagram), align(center, ome-counting-diagram),
  [
    - Each $S$-wave vertex: #text(fill: red)[$cal(O)(Q^0)$]
    - Near threshold: #text(fill: red)[$cal(O)(Q^(-2))$]
    - Far from threshold: #text(fill: red)[$cal(O)(Q^0)$] $=>$ in $C(N)$
  ],
  [
    - Two $cal(O)(Q)$ vertices, $cal(O)(Q^(-2))$ propagator
    - Left-hand cuts in range $=>$ explicit
    - Plus $C(Lambda)$, which also absorbs $B_s^((*)) macron(B)_s^((*))$
  ],
)
- LO calculation: $V = V^((Q macron(Q))) + V^((op("OME"))) + C$

== Proof-of-concept calculation at LO
Scattering of $B macron(B)^*$ in $1^(++)$
$ V = sum_(n = 1)^N V_n^((macron(b) b)) + V^"(OME)" + C(Lambda, N) $
#v(0.8em)
#grid(
  columns: (1fr, 1fr, 1fr),
  align: center + top,
  column-gutter: 0.5em,
  row-gutter: 1em,
  ..("s", "t", "c").map(k => scale(125%, reflow: true, piece-diagram(k))),
  [#text()[*_s_-channel bottomonia*] \ #text(
      size: 15pt,
    )[interquark potential and \ $macron(b)b -> B macron(B)^*$ strength from lattice]],
  [#text()[*_t_-channel $pi$ and $eta$ exchange*] \ #text(size: 15pt)[chiral EFT, \ no free parameters]],
  [#text()[*contact term*] \ #text(size: 15pt)[absorbs short-distance physics]],
)
#v(1.2em)
Remaining parameters fixed to the experimental $chi_(b 1)$ spectrum
#v(0.4em)

== Short-range physics: bottomonium states
Schrödinger equation at LO:
$
  lr([2m_b - 1/m_b class("normal", nabla)^2 + V(r)])Psi^((macron(b)b)) = M^((macron(b)b))Psi^((macron(b)b))
$
#grid(
  columns: (1fr, auto),
  column-gutter: 1em,
  align: horizon,
  [
    #align(center, $display(V(r) = V_0 + sigma r + gamma / r)$)
    #v(0.25em)
    - Lattice QCD values: \ $sigma = 0.198 op("GeV")^2$ #h(1em) $gamma = -0.434$
    - $V_0$: global offset to be fitted
    - $1^(++)$ states $[macron(b)b]_1(n P)$
    - At LO they couple only to $S$-wave $B macron(B)^*$
  ],
  bulava-fig9(13cm),
)
#align(center)[
  Physical state: #h(0.3em)
  $lr(bar.v Psi chevron.r) = (lambda_1 lr(bar.v [macron(b)b]_1(1P) chevron.r), lambda_2 lr(bar.v [macron(b)b]_1(2P) chevron.r), dots.h, phi.alt(q) lr(bar.v B macron(B)^* chevron.r))^T$,
  #text(fill: red)[$cal(P)_(macron(b)b) = sum_(n=1)^N |lambda_n|^2$]
]

== Coupling bottomonia to $B macron(B)^*$
#grid(
  columns: (auto, 1fr),
  column-gutter: 1.5em,
  align: horizon,
  scale(120%, reflow: true, transition-diagram()),
  [
    - $macron(b)$ and $b$ act as spectators, a light $q macron(q)$ pair is created
    - Heavy quarks carry most of the momentum, $p$ enters the $macron(b)b$ form factor
    $
      lr(chevron.l B macron(B)^*(""^3S_1) mid(|) hat(g) mid(|) [macron(b)b]_1(n P) chevron.r) = g psi_n (p)
    $
  ],
)
#v(0.5em)
$
  V_S^((macron(b)b) + "CT")(p', p) = g^2 / (4pi) sum_(n = 1)^N (psi_n (p') psi_n^* (p)) / (M - M_n^((macron(b)b))) + C(N) quad
  psi_n (p) = 4pi integral_0^infinity r^2 dif r thin j_0(p r) R_(1 n)(r)
$
#v(0.3em)
$macron(b)b$ couples only to the $S$ wave, OME couples $S$ and $D$ waves with $J^(P C) = 1^(++)$
#align(center, grid(
  columns: 2,
  column-gutter: 0.8em,
  row-gutter: 0.7em,
  align: (right + horizon, left + horizon),
  [2-body channels:], ${B macron(B)^*(""^3S_1), B macron(B)^*(""^3D_1), B^* macron(B)^* (""^5D_1)}$,
  [3-body intermediate states:],
  ${B macron(B) phi.alt, B^* macron(B)^* phi.alt, B macron(B)^* phi.alt, macron(B)^* B phi.alt} quad phi.alt in {pi, eta}$,
))

== Born-Oppenheimer symmetries
Static $b$ and $macron(b)$ define an axis $hat(bold(r))$, giving quantum numbers labelled by #text(fill: red)[$Lambda_eta^sigma$]
#v(0.6em)
#align(center, bo-figure())
#v(0.6em)
Static BO potentials $V_(Lambda_eta^sigma)(r)$ labelled by BO quantum numbers
#v(0.4em)
$j_ell^(P C), s_(macron(b)b)^(P C) in {0^(-+), 1^(--)}$ giving two possible BO quantum numbers
$
  1_ell^(--) times.o 1_(macron(b)b)^(--) = 0^(++) plus.o #text(fill: red)[$1^(++)$] plus.o 2^(++) quad
  lambda_ell = 0 -> #text(fill: red)[$Sigma_g^(+')$] quad lambda_ell = plus.minus 1 -> #text(fill: red)[$Pi_g$]
$

// == BO configurations and partial waves
// #v(0.4em)
// #grid(
//   columns: (1fr, auto, 1fr),
//   column-gutter: 1em,
//   align: center + horizon,
//   [
//     #text(fill: blue)[Partial waves] \
//     #text(size: 15pt)[$(bold(s)_(macron(b)b) + bold(j)_ell)_S + bold(L)$]
//     $
//       lr(|B macron(B)^*(""^3S_1) chevron.r) \
//       lr(|B macron(B)^*(""^3D_1) chevron.r) \
//       lr(|B^* macron(B)^*(""^5D_1) chevron.r)
//     $
//   ],
//   [
//     #text(size: 15pt)[orthogonal]
//     $
//       arrow.l.r #h(0.3em) mat(
//         delim: "(",
//         1/sqrt(3), 1/sqrt(6), -1/sqrt(2);
//         sqrt(2/3), -1/(2sqrt(3)), 1/2;
//         0, sqrt(3)/2, 1/2
//       ) #h(0.3em) arrow.l.r
//     $
//   ],
//   [
//     #text(fill: blue)[BO configurations] \
//     #text(size: 15pt)[$(bold(L) + bold(j)_ell)_(J_ell) + bold(s)_(macron(b)b)$]
//     $
//       lr(|Sigma_g^(+') chevron.r) & quad J_ell = 1 \
//           lr(|Pi_g\; 1 chevron.r) & quad J_ell = 1 \
//           lr(|Pi_g\; 2 chevron.r) & quad J_ell = 2
//     $
//   ],
// )
// #v(0.9em)
// $
//   V(r) = V_C (r) bb(1) + V_T (r) mat(delim: "(", 0, -sqrt(2), sqrt(6); -sqrt(2), 1, sqrt(3); sqrt(6), sqrt(3), -1) quad
//   V_C = 1/3 [V_(Sigma_g^(+')) + 2V_(Pi_g)] quad V_T = 1/6 [V_(Pi_g) - V_(Sigma_g^(+'))]
// $
// #v(0.6em)
// - $V_(Sigma_g^(+'))$ and $V_(Pi_g)$ are degenerate as $r -> 0$ and approach the same threshold as $r -> infinity$
// - BO$chi$EFT: #text(fill: long-col)[long range] from OME; #text(fill: short-col)[short range] from contact terms (LO: only $C$ in the $S$ wave)
//
== Lattice input with string breaking
#lattice-canvas

== Application of BO$chi$EFT to $X_b$
Lippmann–Schwinger equation for #h(0.3em) $alpha in {B macron(B)^*(""^3S_1), B macron(B)^*(""^3D_1), B^* macron(B)^*(""^5D_1)}$
#v(0.8em)
#align(center, resummation-diagram)
#v(1.1em)
#align(center, potential-row)
#v(0.9em)
- Poles and residues of $T$ $=>$ masses and compositions of the $1^(++)$ states
- Free parameters $C$ and $V_0$ fitted to the three $chi_(b 1)$ states: #h(0.5em) $(Delta M)^2 = 1/3 sum_(n = 1)^3 (M_n - M_n^"exp")^2$

== The solutions
#solutions-canvas

== Connecting the shallow case to the physical fit
#trajectory-canvas

== From bottom to charm

BO$chi$EFT is flexible: the construction holds for all heavy quarkonium-like states

#v(1em)
- Same static-potential input and string breaking couplings in the heavy-quark limit
  - lattice works in the static limit $arrow.double.long$ #text(fill: red)[independent] of the heavy-quark flavour
  #v(1em)
- OME from chiral EFT: $B$ mesons replaced by $D$ mesons
  - at LO the axial coupling is #text(fill: red)[independent] of the heavy-quark flavour
  #v(1em)
- Short-range contact term still needs special care
  - its dependence on the heavy-quark mass is not clear

#v(1em)
#align(center, text(size: 24pt)[Proceeding to charmonium-like states is under investigation])

== Conclusions
#align(center, pitch-figure)
#v(0.6em)
#text(size: 17pt)[
  - *Novel approach*: BO treatment of heavy quarks combined with chiral dynamics of light mesons
  - Information from both lattice QCD and experimental data in one framework
  - *General*: applies to heavy quarkonium-like states, bottomonium as a first test \
    $->$ $10.513$ GeV can be a molecular $X_b$ #h(0.4em) $->$ compact state predicted at $10.544$ GeV
  - *Outlook*: exotic states in the charmonium spectrum under way
    - precise data from a charm–tau factory are an essential input and test
]

#align(center + horizon, text(size: 36pt)[Thanks for your attention!])

// Canvas: one free board on a single tall page, read in a browser through view.html (drag to pan,
// scroll to zoom). Build: `typst compile xb2-canvas.typ xb2-canvas.svg`; the PDF is a fallback.
// Layout follows handwritten_0{1,2,3}.png, one continuous top-down note.
// No pages, frames or headings: items sit where they belong and arrows carry the story.
// Board coordinates are in cm from the board's top-left corner, x to the right, y downwards.

#import "theme.typ": *

#set text(font: font, size: sizes.body, fill: pal.text, lang: "en")

// ------------------------------------------------------------------ notation and data

#let BB = $B macron(B)$
#let BBs = $B macron(B)^*$
#let BsBs = $B^* macron(B)^*$

// Baseline bound states on (+,+,+) at g_lat (MeV).
#let baseline-bound = (9893.35, 10255.86, 10520.98, 10547.72, 10548.50)
// Shallow-fit bound states on (+,+,+) (MeV) and the (-,-,+) resonance.
#let shallow-bound = (9883.44, 10245.83, 10539.27, 10547.71)
#let shallow-resonance = 10611.32
#let pdg-chib2 = (9912.21, 10268.65, 10524.02)

// Figures with their natural size (pt), for placing marks at fractions of their width and height.
#let census = (path: "figs/baseline-2pp-cutoff-census.pdf", w: 756, h: 604.8)
#let hqss-limit = (path: "figs/shallow-hqss-partner-limit.pdf", w: 540, h: 518.4)
#let baseline-hqss = (path: "figs/baseline-hqss-partner-limit.pdf", w: 540, h: 345.6)
#let separation = (path: "figs/baseline-2pp-separation-cdf.pdf", w: 288, h: 180)

// ------------------------------------------------------------------ helpers

#let at(x, y) = (x, -y)
#let put(x, y, body, anchor: "north-west") = cetz.draw.content(at(x, y), body, anchor: anchor, padding: 0.06)

// A story arrow in the concept colour. `via` is a control point (board coordinates).
#let flow-arrow(from, to, via: none) = {
  let head = (end: "stealth", fill: pal.concept, scale: 1.3)
  if via == none {
    cetz.draw.line(at(..from), at(..to), stroke: 2pt + pal.concept, mark: head)
  } else {
    cetz.draw.bezier(at(..from), at(..to), at(..via), stroke: 2pt + pal.concept, mark: head)
  }
}
// A red bubble with a word (e.g. "same") on top of an annotation arrow.
#let bubble(cx, cy, body: "same") = {
  cetz.draw.circle(at(cx, cy), radius: 0.62, fill: white, stroke: 1.4pt + pal.mark)
  cetz.draw.content(at(cx, cy), text(size: 14pt, fill: pal.mark, weight: "bold", body), anchor: "center")
}

// ------------------------------------------------------------------ the three pieces of the potential

#let piece-diagram(kind) = cetz.canvas(length: 1.1cm, {
  import cetz.draw: *
  let lbl(pos, anchor, body, size: sizes.tick) = content(pos, text(size, body), anchor: anchor, padding: 0.07)
  let dot(p) = circle(p, radius: 0.08, fill: black, stroke: none)
  let legs = if kind == "t" { ($B^((*))$, $macron(B)^((*))$) } else { ($B^*$, $macron(B)^*$) }
  if kind == "s" {
    edge((1.2, 3.4), (2.3, 1.8), "-", stroke: 0.8pt)
    edge((1.2, 0.2), (2.3, 1.8), "-", stroke: 0.8pt)
    edge((2.3, 1.8), (4.5, 1.8), "-", stroke: 2pt + pal.concept)
    edge((4.5, 1.8), (5.6, 3.4), "-", stroke: 0.8pt)
    edge((4.5, 1.8), (5.6, 0.2), "-", stroke: 0.8pt)
    dot((2.3, 1.8))
    dot((4.5, 1.8))
    lbl((3.4, 2.05), "south", text(fill: pal.concept)[$chi_(b 2)(n P)$], size: sizes.label)
  } else if kind == "t" {
    edge((1.2, 3.4), (5.6, 3.4), "-", stroke: 0.8pt)
    edge((1.2, 0.2), (5.6, 0.2), "-", stroke: 0.8pt)
    edge((3.4, 3.4), (3.4, 0.2), "--", stroke: 0.8pt)
    dot((3.4, 3.4))
    dot((3.4, 0.2))
    lbl((3.55, 1.8), "west", text(fill: pal.concept)[$pi, eta$], size: sizes.label)
  } else {
    edge((1.2, 3.4), (3.4, 1.8), "-", stroke: 0.8pt)
    edge((1.2, 0.2), (3.4, 1.8), "-", stroke: 0.8pt)
    edge((3.4, 1.8), (5.6, 3.4), "-", stroke: 0.8pt)
    edge((3.4, 1.8), (5.6, 0.2), "-", stroke: 0.8pt)
    rect((3.18, 1.58), (3.62, 2.02), fill: pal.concept, stroke: none)
    lbl((3.4, 2.12), "south", text(fill: pal.concept)[$C$], size: sizes.label)
  }
  lbl((1.05, 3.4), "east", legs.at(0))
  lbl((1.05, 0.2), "east", legs.at(1))
  lbl((5.75, 3.4), "west", legs.at(0))
  lbl((5.75, 0.2), "west", legs.at(1))
})

// ------------------------------------------------------------------ level charts

// Height (cm) of mass m above a chart's bottom: 3 cm for 9850-10300, a break, then
// 7.5 cm for 10490-10660. Higher mass sits higher, as in the sketch.
#let lv(m) = if m < 10400 { (m - 9850) / 450 * 3.0 } else { 3.8 + (m - 10490) / 170 * 7.5 }
#let col-x = ((0.6, 2.6), (5.6, 7.6))

#let level-frame(x0, ybot) = {
  let ink-axis = plot-colours.style.axes-line-width * 1pt + ink
  let th = (paint: greys.dark, thickness: 0.8pt, dash: "dashed")
  cetz.draw.line(at(x0, ybot), at(x0, ybot - lv(10300)), stroke: ink-axis)
  cetz.draw.line(at(x0, ybot - lv(10490)), at(x0, ybot - lv(10660)), stroke: ink-axis)
  for yy in (ybot - lv(10300), ybot - lv(10490)) {
    cetz.draw.line(at(x0 - 0.18, yy + 0.1), at(x0 + 0.18, yy - 0.1), stroke: ink-axis)
  }
  for m in (9900, 10100, 10300, 10500, 10550, 10600, 10650) {
    let yy = ybot - lv(m)
    cetz.draw.line(at(x0, yy), at(x0 + 0.15, yy), stroke: ink-axis)
    put(x0 - 0.15, yy, text(size: 10pt, fill: ink, str(m)), anchor: "east")
  }
  put(x0 - 2.0, ybot - 5.6, rotate(-90deg, text(size: 12pt, fill: ink)[$M$ (MeV)]), anchor: "center")
  for (m, pair) in ((10559.04, BB), (10604.27, BBs), (10649.50, BsBs)) {
    let yy = ybot - lv(m)
    cetz.draw.line(at(x0, yy), at(x0 + 12.8, yy), stroke: th)
    put(x0 + 13.0, yy, text(size: 11pt, fill: greys.dark)[#pair #h(0.2em) #str(m)], anchor: "west")
  }
  for (x, head) in ((1.6, [$1^(++)$]), (6.6, [$2^(++)$]), (10.8, [RPP])) {
    put(x0 + x, ybot - lv(10660) - 0.55, text(size: 16pt, fill: ink, head), anchor: "south")
  }
}

#let level(x0, ybot, col, m, stroke: 2pt + pal.concept, label: none, dy: 0) = {
  let (a, b) = col-x.at(col)
  let yy = ybot - lv(m)
  cetz.draw.line(at(x0 + a, yy), at(x0 + b, yy), stroke: stroke)
  if label != none {
    if dy != 0 { cetz.draw.line(at(x0 + b + 0.05, yy), at(x0 + b + 0.3, yy + dy), stroke: 0.5pt + greys.dark) }
    put(x0 + b + 0.32, yy + dy, text(size: 10pt, fill: ink, label), anchor: "west")
  }
}

#let rpp(x0, ybot) = for m in pdg-chib2 {
  let yy = ybot - lv(m)
  cetz.draw.circle(at(x0 + 10.8, yy), radius: 0.13, fill: white, stroke: 1.3pt + things.experiment)
  put(x0 + 11.0, yy, text(size: 10pt, fill: ink, str(m)), anchor: "west")
}

#let pair-ring(x0, ybot, m1, m2, cx: 5.5, rx: 5.8) = {
  let yy = ybot - (lv(m1) + lv(m2)) / 2
  cetz.draw.circle(at(x0 + cx, yy), radius: (rx, 0.8), stroke: 1.6pt + pal.concept)
}
#let ring-at(x0, ybot, m1, m2) = (x0 + 5.5, ybot - (lv(m1) + lv(m2)) / 2)

// ------------------------------------------------------------------ board

#let (board-w, board-h) = (62, 88)

#let board = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  rect(at(0, 0), at(board-w, board-h), stroke: none)

  // ------------------------------------------------ question, inputs
  put(16.1, 0.6, text(25pt, weight: "bold")[Spin-2 partner of $X_b$])
  put(16.45, 2.4)[Is there a $2^(++)$ partner $X_(b 2)$ of $X_b$ near the #BsBs threshold?]
  put(16.45, 3.6)[Migrate the $1^(++)$ calculation to $2^(++)$.]

  // 1++ / 2++ comparison, drawn row by row so the "same" entries can be ringed.
  let (cx1, cx2, cx3) = (16.45, 21.4, 26.3)
  for (x, h) in ((cx2, [$1^(++)$]), (cx3, [$2^(++)$])) { put(x, 5.6, text(16pt, h)) }
  line(at(16.3, 6.45), at(30.4, 6.45), stroke: 0.6pt + ink)
  for (i, row) in (
    ([$S$-wave channel], [#BBs$(""^3 S_1)$], [#BsBs$(""^5 S_2)$]),
    ([bare states], [$chi_(b 1)(n P)$], [$chi_(b 2)(n P)$]),
    ([coupling $g$], [57.15 MeV], text(fill: pal.alert, weight: "bold")[same]),
    ([contact $C$], [$-16.27$ GeV#super[−2]], text(fill: pal.alert, weight: "bold")[same]),
  ).enumerate() {
    let y = 6.7 + 0.9 * i
    for (x, c) in ((cx1, row.at(0)), (cx2, row.at(1)), (cx3, row.at(2))) { put(x, y, text(16pt, c)) }
  }
  line(at(16.3, 10.35), at(30.4, 10.35), stroke: 0.6pt + ink)
  for y in (8.5, 9.4) { circle(at(cx3 + 0.7, y + 0.37), radius: (1.0, 0.42), stroke: 1.4pt + pal.mark) }

  // 2++ channels.
  put(32.0, 3.2, {
    set text(size: 15pt)
    booktabs(
      columns: 3,
      header: ([$alpha$], [$2^(++)$ channel], [threshold (MeV)]),
      [1], [$B macron(B) (""^1 D_2)$], [10559.04],
      [2], [$B macron(B)^* (""^3 D_2)$], [10604.27],
      [3], [$B^* macron(B)^* (""^5 S_2)$], table.cell(rowspan: 4)[10649.50],
      [4], [$B^* macron(B)^* (""^1 D_2)$],
      [5], [$B^* macron(B)^* (""^5 D_2)$],
      [6], [$B^* macron(B)^* (""^5 G_2)$],
    )
  })
  put(32.0, 9.9, text(15pt)[bare to $S$-wave coupling: $g_(chi_(b 2) B^* macron(B)^*) = g_(chi_(b 1) B macron(B)^*)$])

  // Same quark model, on the left.
  put(3.0, 12.0, box(width: 13.6cm, {
    set text(size: 16pt)
    set par(leading: 0.95em)
    [
      also same quark model \
      $H = 2 m_b - nabla^2 / m_b + V(r), quad V(r) = V_0 + sigma r + gamma / r$ \
      $m_b = 4.5340$ GeV, $V_0 = 371.47$ MeV #text(fill: pal.mark)[from $1^(++)$] \
      $sigma = 0.1984$ GeV#super[2], $gamma = -0.434$ #text(fill: pal.mark)[from lattice] \
      spin-independent $H$ $=>$ bare $chi_(b 2)$ = bare $chi_(b 1)$
    ]
  }))
  flow-arrow((13.9, 15.75), (17.2, 15.75))
  put(15.55, 15.55, text(13pt, fill: pal.concept)[form factor], anchor: "south")
  put(15.55, 15.95, text(13pt, fill: pal.concept)[spectrum], anchor: "north")

  // The three pieces of V.
  put(17.0, 12.9, piece-diagram("s"))
  put(25.0, 12.9, piece-diagram("t"))
  put(33.0, 12.9, piece-diagram("c"))
  for (x, a, b) in (
    (15.2, [bare $chi_(b 2)(n P)$ exchange], [$n = 1, 2, 3, 4$ (same in $1^(++)$)]),
    (23.2, [$pi$ and $eta$ exchange], [6 channels]),
    (31.2, [contact $C$ in #BsBs$(""^5 S_2)$], []),
  ) {
    put(x, 17.5, box(width: 10cm, align(center)[#text(15pt, a) \ #text(13pt, fill: pal.muted, b)]))
  }
  mark-arrow(at(cx3 - 0.2, 8.95), at(20.7, 13.2), at(22.0, 10.8))
  mark-arrow(at(cx3 + 1.7, 9.95), at(36.6, 13.1), at(32.0, 10.9))

  // LSE.
  put(17.0, 19.9, text(17pt)[$ T_(alpha' alpha)(p', p) = V_(alpha' alpha)(p', p) - sum_(alpha'') integral_0^Lambda (q^2 dif q) / (2 pi^2) V_(alpha' alpha'')(p', q) G_(alpha'')(q) T_(alpha'' alpha)(q, p) $])
  put(17.0, 22.3, text(17pt)[$ G_alpha(q) = 1 / (E - delta_alpha - q^2 / (2 mu_alpha) + i epsilon), quad M = 2 m_(B^*) + E $])
  put(30.2, 22.8, box(width: 15cm, text(15pt)[$delta_alpha$: threshold relative to $2 m_(B^*)$: $-90.46$, $-45.23$, $0$ MeV]))

  // ------------------------------------------------ looking for poles
  put(16.1, 25.4, text(20pt, weight: "bold")[Looking for poles])
  put(16.6, 26.8)[sheets labelled by the signs of $op("Im") k$ at $(#BB, #BBs, #BsBs)$]
  let (t1, t2, t3, sx0, ay, by1) = (19.8, 23.4, 27.0, 16.6, 29.2, 31.1)
  line(at(sx0, ay), at(t3 + 1.0, ay), stroke: 0.7pt + ink, mark: (end: ">"))
  put(t3 + 1.15, ay, [$M$], anchor: "west")
  rect(at(sx0, ay - 0.2), at(t1, ay + 0.2), fill: things.baseline.lighten(80%), stroke: 0.6pt + greys.dark)
  rect(at(t1, ay), at(t2, by1), fill: pal.aside, stroke: 0.8pt + greys.dark)
  rect(at(t2, ay), at(t3, by1), fill: pal.aside, stroke: 0.8pt + greys.dark)
  put((sx0 + t1) / 2, ay + 0.7, text(14pt)[$+ + +$], anchor: "center")
  for (tx, pair, sign, mid) in ((t1, BB, $- + +$, (t1 + t2) / 2), (t2, BBs, $- - +$, (t2 + t3) / 2), (t3, BsBs, none, none)) {
    put(tx, ay - 0.2, text(12pt, fill: greys.dark, pair), anchor: "south")
    if sign != none { put(mid, (ay + by1) / 2, text(14pt, sign), anchor: "center") }
  }

  // ------------------------------------------------ deep bound X_b2 (baseline)
  put(15.2, 33.4, text(20pt, weight: "bold")[Results: deep bound $X_(b 2)$])
  put(25.0, 33.65, text(14pt, fill: pal.muted)[$Delta M = 13.27$ MeV])
  let (x0, yb) = (16.3, 47.4)
  level-frame(x0, yb)
  let c = things.baseline
  for (m, lab) in ((9893, [9893]), (10255, [10255]), (10513.28, [$X_b$ 10513.28]), (10544, [10544])) {
    level(x0, yb, 0, m, stroke: 2pt + c, label: lab)
  }
  for (m, lab, dy) in ((9893.35, [9893.35], 0), (10255.86, [10255.86], 0), (10520.98, [$X_(b 2)$ 10520.98], 0), (10548.50, [10548.50], -0.35)) {
    level(x0, yb, 1, m, stroke: 2pt + c, label: lab, dy: dy)
  }
  level(x0, yb, 1, 10547.72, stroke: (paint: pal.mark, thickness: 1.8pt, dash: "dotted"), label: text(fill: pal.mark)[D/G 10547.72], dy: 0.3)
  rpp(x0, yb)
  pair-ring(x0, yb, 10513.28, 10520.98)
  let ring = ring-at(x0, yb, 10513.28, 10520.98)

  let ydg = yb - lv(10547.72) + 0.3
  mark-arrow(at(x0 + 11.0, ydg + 0.15), at(32.8, ydg + 0.15), at(30.0, ydg + 0.3))
  put(33.0, 33.9)[#lead[$Lambda$-dependent,] $D\/G$ wave OME generated]
  put(33.0, 35.2, image(census.path, width: 14cm))

  flow-arrow((x0 + 4.5, ring.at(1) + 0.8), (x0 + 4.3, 48.9))
  put(17.2, 49.0, text(17pt)[#lead[agree in heavy-quark limit]])
  put(17.2, 50.3, {
    set text(size: 15pt)
    booktabs(
      columns: 4,
      header: ([weight (%)], [$X_b$], [$X_(b 2)$], [HQSS limit]),
      [$(1,1) S$], [41.05], [32.80], [37.17],
      [$(1,1) D$], [35.59], [41.83], [38.70],
      [$cal(P)_(macron(b) b)$], [1.89], [2.91], [2.47],
      [$cal(P)_"der"$], [21.36], [21.53], [21.66],
    )
  })
  put(0.8, 46.6, box(width: 15.6cm, {
    set text(size: 14pt)
    [partial-wave channels $alpha$: #BB$(""^1 D_2)$, #BBs$(""^3 D_2)$, #BsBs$(""^5 S_2, ""^1 D_2, ""^5 D_2, ""^5 G_2)$ \
     states of definite $(s_(macron(b) b), J_ell) L$, $quad |(s_(macron(b) b), J_ell) L⟩ = sum_alpha U_(\(s_(macron(b) b), J_ell\) L, alpha) |alpha⟩$ \
     #text(12pt, fill: pal.muted)[$U$: spin decomposition into $|s_(macron(b) b)⟩ |j_ell⟩$, then a $6j$ coupling $L$ to $j_ell$: $bold(J)_ell = bold(L) + bold(j)_ell$]]
    v(0.25cm)
    set text(size: 13pt)
    booktabs(
      columns: 7,
      header: ([$(s_(macron(b) b), J_ell) L$], [1], [2], [3], [4], [5], [6]),
      [$(1,1) S$], [0], [0], [1], [0], [0], [0],
      [$(1,1) D$], [$+sqrt(3/20)$], [$+sqrt(9/20)$], [0], [$-sqrt(1/20)$], [$+sqrt(7/20)$], [0],
      [$(1,2) D$], [$-1\/2$], [$-sqrt(1/12)$], [0], [$+sqrt(1/12)$], [$+sqrt(7/12)$], [0],
      [$(1,3) D$], [$+sqrt(7/20)$], [$-sqrt(7/15)$], [0], [$-sqrt(7/60)$], [$+sqrt(1/15)$], [0],
      [$(1,3) G$], [0], [0], [0], [0], [0], [1],
      [$(0,2) D$], [$+1\/2$], [0], [0], [$+sqrt(3)\/2$], [0], [0],
    )
  }))
  put(17.2, 54.75, text(13pt, fill: pal.muted)[$m_(B^*) - m_B = x_"hf" Delta m_"phys"$: physical $x_"hf" = 1$, HQSS limit $x_"hf" = 0$])
  put(17.2, 55.9, text(16pt)[$X_(b 2)$ binding energy: *128.52 MeV* (to #BsBs)])
  put(17.2, 57.1, box(width: 14.5cm, text(16pt)[
    estimated radius (median meson--meson separation):
    $ F(r) = (sum_alpha integral_0^r |u_alpha|^2 dif r') / (sum_alpha integral_0^infinity |u_alpha|^2 dif r') = 1/2 quad => quad r = bold(0.555) "fm" $
  ]))
  put(33.5, 47.4, image(baseline-hqss.path, width: 13cm))
  put(33.5, 56.0, image(separation.path, width: 8cm))
  flow-arrow((26.8, 49.4), (33.3, 50.4), via: (30.5, 48.9))

  // ------------------------------------------------ shallow resonance X_b2
  put(14.8, 61.2, text(20pt, weight: "bold")[Shallow resonance $X_(b 2)$])
  put(14.8, 62.5, text(14pt, fill: pal.muted)[shallow fit: $C = +2.66$ GeV#super[−2], $V_0 = 361.60$ MeV; $Delta M = 24.37$ MeV])
  let (x1, yb2) = (15.0, 75.8)
  level-frame(x1, yb2)
  let s = things.shallow
  for (m, lab) in ((9884, [9884]), (10246, [10246]), (10535, [10535]), (10603.27, [$X_b$ 10603.27])) {
    level(x1, yb2, 0, m, stroke: 2pt + s, label: lab, dy: if m > 10600 { 0.25 } else { 0 })
  }
  for (m, lab) in ((9883.44, [9883.44]), (10245.83, [10245.83]), (10539.27, [10539.27])) {
    level(x1, yb2, 1, m, stroke: 2pt + s, label: lab)
  }
  level(x1, yb2, 1, 10547.71, stroke: (paint: pal.mark, thickness: 1.8pt, dash: "dotted"), label: text(fill: pal.mark)[D/G 10547.71])
  level(x1, yb2, 1, shallow-resonance, stroke: (paint: s, thickness: 2pt, dash: "dashed"), label: [$X_(b 2)$ 10611.32, $Gamma = 11$ MeV], dy: -0.45)
  rpp(x1, yb2)
  pair-ring(x1, yb2, 10603.27, shallow-resonance, cx: 4.1, rx: 4.3)
  let ring2 = ring-at(x1, yb2, 10603.27, shallow-resonance)

  flow-arrow((x1 + 6.6, ring2.at(1) + 0.68), (32.8, 65.3), via: (26.5, 66.4))
  put(33.0, 64.8, text(17pt)[#lead[agree in heavy-quark limit]])
  put(33.0, 66.2, image(hqss-limit.path, width: 12cm))
  put(13.0, 78.4, {
    set text(size: 15pt)
    booktabs(
      columns: 4,
      header: ([weight (%)], [$X_b$], [$X_(b 2)$ resonance], [HQSS limit]),
      [$(1,1) S$], [66.09], [$21.64 - 6.96 i$], [41.68],
      [$(1,1) D$], [17.39], [$55.66 + 8.59 i$], [39.96],
      [$cal(P)_(macron(b) b)$], [8.26], [$3.19 - 0.49 i$], [6.37],
      [$cal(P)_"der"$], [6.52], [$10.78 - 2.66 i$], [12.00],
    )
  })

  put(15.0, 76.6, text(18pt)[The resonance: #lead[mostly $(s_(macron(b) b), J_ell) = (1,1)$ $D$ wave]])
  put(33.5, 78.4, box(width: 19cm)[
    #set text(size: 16pt)
    *Gamow state, complex probability* \
    bilinear product (no complex conjugate):
    $ lr(chevron.l tilde(psi) mid(|) psi chevron.r) = 1, quad Z = sum_a lr(chevron.l tilde(psi) mid(|) chi_a chevron.r) lr(chevron.l chi_a mid(|) psi chevron.r) $
    $ X_alpha = integral_0^infinity (q^2 dif q) / (2 pi^2) psi_alpha (q)^2, quad 1 = cal(P)_(macron(b) b) + sum_alpha X_alpha + cal(P)_"der" $
    #text(13pt)[T. Sekihara, T. Hyodo, D. Jido, #doi-link("10.1093/ptep/ptv081")[PTEP 2015, 063D04]; #arxiv-link("1411.2308v4")[arXiv:1411.2308v4], Eqs. (79)--(85).]
  ])
})

// ------------------------------------------------------------------ page

#set page(width: board-w * 1cm, height: board-h * 1cm, margin: 0pt)
#board

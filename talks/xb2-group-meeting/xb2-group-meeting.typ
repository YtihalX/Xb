// Going to 2++: group-meeting slides on the 2++ sector solved with the 1++ inputs. Results only, no
// conclusions, outlook or thanks slide (user, 2026-12-06).
// Revision notes, one line per version:
//   v1 2026-12-06: setup, quark model, channels, LSE, search domain, baseline and shallow-X_b poles.
//   v2 2026-12-07: the user's edits and notes; delta_alpha defined; bare states and channels on one
//      slide; bound-state table on the chart slide.
//   v3 2026-12-07: the g -> 0 figure whole on one slide; g_lat, not g_fit (user).
//   v4: widened resonance search; shallow-X_b level chart; binding energies and deck plot colours.
//   v5: full-page shallow-fit pole spectrum versus g, after the shallow-X_b spectrum.
//   v6: binding-energy tables follow the spectrum charts, highest mass first.
//   v7: binding momentum of the unprojected 10147.49 MeV pole on slide 7.
//   v8: spectrum levels use the avoided-crossing plot's viridis scale for compact weight.
//   v9: RPP levels as black open circles, the pole marker of the g-trajectory figures.
//   v10: baseline with the molecule-dominated 10547.72 MeV pole projected out, after the g -> 0 slide.
// Numbers: followup.tex, Secs. I C-E; code/xb2c/results/{baseline,shallow}-2pp{.jsonl,-compact.json};
// code/xb2c/results/baseline-2pp-mol-projection.json (epsilon = 10 GeV, frozen at g_lat).
// Wider search: code/xb2c/results/{baseline,shallow}-2pp-wide.jsonl.
// figs/g-trajectories-2pp.pdf: copy of code/xb2c/results/g-trajectories-2pp.pdf, drawn at slide size by
// code/xb2c/scripts/g_trajectories_2pp.py.
// figs/g-trajectories-shallow-2pp.pdf: copy of code/xb2c/results/g-trajectories-shallow-2pp.pdf.
// Build: typst compile xb2-group-meeting.typ

#import "theme.typ": *

#show: slides-theme.with(
  title: [Going to $2^(++)$: \ looking for the spin-2 partner of $X_b$],
  speaker: [Yu Zhang],
  institution: [Institute of Theoretical Physics, Chinese Academy of Sciences],
  event: (name: [Group meeting]),
)

// ------------------------------------------------------------------ notation and data

#let BB = $B macron(B)$
#let BBs = $B macron(B)^*$
#let BsBs = $B^* macron(B)^*$
#let Pbb = $cal(P)_(macron(b) b)$

// Two-meson thresholds: mass (MeV), printed mass, pair.
#let thresholds = ((10559.04, "10559.04", BB), (10604.27, "10604.27", BBs), (10649.50, "10649.50", BsBs))
#let bound-mass-floor = 9849.50
#let resonance-im-floor = -40 // MeV
#let width-limit = -2 * resonance-im-floor
// Bare chi_bJ(nP) masses (MeV), the same for J = 1 and 2 at the baseline V_0.
#let bare-masses = ("9894.70", "10261.16", "10561.46", "10825.96")
// Bound states on (+,+,+), in ascending M: M, 2 m_B* - M (MeV), total and largest bare-level weights (%).
#let baseline-poles = (
  ("9893.35", "756.15", "99.66", "1P: 99.66"),
  ("10255.86", "393.64", "98.61", "2P: 98.60"),
  ("10520.98", "128.52", "2.91", "3P: 2.00"),
  ("10547.72", "101.78", "11.97", "3P: 11.96"),
  ("10548.50", "101.00", "77.70", "3P: 77.56"),
)
#let shallow-poles = (
  ("9879.94", "769.56", "98.62", "1P: 98.62"),
  ("10147.49", "502.01", "1.53", "1P: 1.27"),
  ("10246.13", "403.37", "98.60", "2P: 98.59"),
  ("10539.27", "110.23", "92.46", "3P: 92.36"),
  ("10547.71", "101.79", "0.04", "3P: 0.04"),
)
#let shallow-resonance = "10611.68" // Re M in MeV on (-,-,+)
// PDG 2026 masses (MeV) of the peaks listed as chi_b2(1P, 2P, 3P).
#let pdg-chib2 = ("9912.21", "10268.65", "10524.02")
// Baseline after projecting out the 10547.72 MeV pole (epsilon = 10 GeV, no refit), in ascending M.
// A `none` compact weight marks the removed pole, drawn as an empty dotted level.
#let mol-projected-poles = (
  ("9893.35", "756.15", "99.66"),
  ("10255.87", "393.63", "98.61"),
  ("10521.08", "128.42", "2.99"),
  ("10547.72", "101.78", none),
  ("10548.42", "101.08", "89.43"),
)

#let pole-table(poles) = align(center)[
  #set text(sizes.label)
  #booktabs(
    columns: 3,
    header: ([$E_B$ (MeV)], [#Pbb (%)], [largest bare level (%)]),
    ..poles.rev().map(row => row.slice(1)).flatten(),
  )
  #text(sizes.small, fill: pal.muted)[$E_B = 2 m_(B^*) - M$]
]

// ------------------------------------------------------------------ figures

// Bare levels of both sectors, joined level by level. Canvas in cm, y up, 6.5 cm per GeV.
#let bare-canvas = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let y(m) = (float(m) - 9850) / 1000 * 6.5
  let lbl(pos, anchor, body, size: sizes.tick) = content(pos, text(size, body), anchor: anchor, padding: 0.06)
  for (x, head) in ((0, [bare $chi_(b 1)$]), (4.2, [bare $chi_(b 2)$])) {
    let h = text(weight: "bold", top-edge: "cap-height", bottom-edge: "descender", head)
    lbl((x + 1, y("10825.96") + 0.5), "south", h, size: sizes.label)
  }
  for (n, m) in bare-masses.enumerate() {
    line((0, y(m)), (2, y(m)), stroke: 2.2pt + pal.concept)
    line((2.15, y(m)), (4.05, y(m)), stroke: (paint: pal.muted, thickness: 0.7pt, dash: "dotted"))
    line((4.2, y(m)), (6.2, y(m)), stroke: 2.2pt + pal.concept)
    lbl((-0.1, y(m)), "east", [#(n + 1)P], size: 12pt)
    lbl((6.3, y(m)), "west", [#m MeV], size: 12pt)
  }
})

// OME entries (row alpha', column alpha, in the table's channel order) that vanish for pi and eta:
// no B B pi vertex, or zero after the partial-wave projection.
#let ome-zero = ((1, 1), (1, 2), (2, 1), (2, 4), (4, 2), (3, 6), (6, 3))

// Which channels the potential connects: a 6 x 6 grid. Canvas in cm, y up, row 1 on top.
#let coupling-map = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let s = 0.9
  let at(r, c) = ((c - 0.5) * s, -(r - 0.5) * s)
  let lbl(pos, anchor, body) = content(pos, text(sizes.label, body), anchor: anchor, padding: 0.08)
  rect((2 * s, -2 * s), (3 * s, -3 * s), fill: pal.tint, stroke: 0.8pt + pal.concept)
  for i in range(1, 7) {
    lbl(at(i, 0), "center", str(i))
    lbl(at(0, i), "center", str(i))
    for j in range(1, 7) {
      if ome-zero.contains((i, j)) {
        circle(at(i, j), radius: 0.12, stroke: 0.8pt + pal.muted)
      } else {
        circle(at(i, j), radius: 0.2, fill: pal.concept, stroke: none)
      }
    }
  }
  lbl((3 * s, 0.95), "south", $alpha$)
  lbl((-0.95, -3 * s), "east", $alpha'$)
  // legend
  let lx = 6 * s + 0.9
  circle((lx, -0.7), radius: 0.2, fill: pal.concept, stroke: none)
  lbl((lx + 0.35, -0.7), "west", [OME ($pi$ and $eta$)])
  circle((lx, -1.6), radius: 0.12, stroke: 0.8pt + pal.muted)
  lbl((lx + 0.35, -1.6), "west", [no OME])
  rect((lx - 0.3, -2.25), (lx + 0.3, -2.85), fill: pal.tint, stroke: 0.8pt + pal.concept)
  lbl((lx + 0.35, -2.55), "west", [also bare $chi_(b 2)(n P)$ and $C$])
})

// The three pieces of the potential: "s" bare-state exchange, "t" pi and eta exchange, "c" contact.
// Heavy mesons as lines; fletcher edges in a cetz canvas.
#let piece-diagram(kind) = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let lbl(pos, anchor, body) = content(pos, text(sizes.label, body), anchor: anchor, padding: 0.08)
  let dot(p) = circle(p, radius: 0.08, fill: black, stroke: none)
  let legs = if kind == "t" { ($B^((*))$, $macron(B)^((*))$) } else { ($B^*$, $macron(B)^*$) }
  if kind == "s" {
    edge((0, 2), (1.4, 1), "-", stroke: 0.8pt)
    edge((0, 0), (1.4, 1), "-", stroke: 0.8pt)
    edge((1.4, 1), (3.6, 1), "-", stroke: 2pt + pal.concept)
    edge((3.6, 1), (5, 2), "-", stroke: 0.8pt)
    edge((3.6, 1), (5, 0), "-", stroke: 0.8pt)
    dot((1.4, 1))
    dot((3.6, 1))
    lbl((2.5, 1.12), "south", text(fill: pal.concept)[$chi_(b 2)(n P)$])
  } else if kind == "t" {
    edge((0, 2), (5, 2), "-", stroke: 0.8pt)
    edge((0, 0), (5, 0), "-", stroke: 0.8pt)
    edge((2.5, 2), (2.5, 0), "--", stroke: 0.8pt)
    dot((2.5, 2))
    dot((2.5, 0))
    lbl((2.62, 1), "west", text(fill: pal.concept)[$pi, eta$])
  } else {
    edge((0, 2), (2.5, 1), "-", stroke: 0.8pt)
    edge((0, 0), (2.5, 1), "-", stroke: 0.8pt)
    edge((2.5, 1), (5, 2), "-", stroke: 0.8pt)
    edge((2.5, 1), (5, 0), "-", stroke: 0.8pt)
    rect((2.28, 0.78), (2.72, 1.22), fill: pal.concept, stroke: none)
    lbl((2.5, 1.3), "south", text(fill: pal.concept)[$C$])
  }
  lbl((0, 2), "east", legs.at(0))
  lbl((0, 0), "east", legs.at(1))
  lbl((5, 2), "west", legs.at(0))
  lbl((5, 0), "west", legs.at(1))
})

// Real mass in MeV to x in cm on the search-domain sketch: compressed below the BB threshold,
// stretched above it.
#let dom-x(m) = if m <= 10559.04 {
  (m - bound-mass-floor) / (10559.04 - bound-mass-floor) * 8.0
} else {
  8.0 + (m - 10559.04) / (10649.50 - 10559.04) * 11.0
}

// Search regions in the complex mass plane, with baseline bound states marked. The imaginary
// coordinate is drawn at 0.10 cm per MeV, on every sheet.
#let domain-canvas = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let x = dom-x
  let y(im) = im * 0.10
  let bottom = y(resonance-im-floor)
  let lbl(pos, anchor, body, size: sizes.label) = content(pos, text(size, body), anchor: anchor, padding: 0.06)
  let base = things.baseline
  let strip-stroke = 0.8pt + greys.dark
  let threshold-stroke = (paint: greys.dark, thickness: 0.8pt, dash: "dashed")
  rect((x(bound-mass-floor), y(-5)), (x(10559.04), y(5)), fill: base.lighten(88%), stroke: 0.8pt + base)
  rect((x(10559.04), bottom), (x(10604.27), 0), fill: pal.aside, stroke: strip-stroke)
  rect((x(10604.27), bottom), (x(10649.50), 0), fill: pal.aside, stroke: strip-stroke)
  line((-0.4, 0), (x(10649.50) + 0.8, 0), stroke: 0.7pt + ink, mark: (end: ">"))
  lbl((x(10649.50) + 0.9, 0), "west", [$op("Re") M$])
  for (m, printed, pair) in thresholds {
    line((x(m), bottom - 0.25), (x(m), y(5) + 0.25), stroke: threshold-stroke)
    lbl((x(m), y(5) + 0.3), "south", text(fill: greys.dark, pair))
    lbl((x(m), bottom - 0.3), "north", printed, size: 12pt)
  }
  lbl((x(bound-mass-floor), y(-5) - 0.3), "north", str(bound-mass-floor), size: 12pt)
  lbl((x(10200), y(5) + 0.3), "south", [$(+,+,+)$: bound states])
  lbl((x((10559.04 + 10604.27) / 2), bottom / 2), "center", $(-,+,+)$)
  lbl((x((10604.27 + 10649.50) / 2), bottom / 2), "center", $(-,-,+)$)
  let bx = x(10649.50) + 0.35
  line((bx, -0.15), (bx, bottom), stroke: strip-stroke, mark: (start: "|", end: "|"))
  lbl((bx + 0.2, bottom / 2), "west", [$Gamma <= #width-limit$ MeV])
  for row in baseline-poles {
    let c = x(float(row.first()))
    line((c - 0.14, -0.14), (c + 0.14, 0.14), stroke: 1.4pt + base)
    line((c - 0.14, 0.14), (c + 0.14, -0.14), stroke: 1.4pt + base)
  }
  lbl((x(10200), y(-5) - 0.3), "north", thing("baseline", [$times$ bound states]), size: 12pt)
})

// Mass in MeV to height in cm on the broken spectrum axis, shared by both scenarios.
#let level-y(m) = if m < 10400 { (m - 9850) / 450 * 3.0 } else { 3.65 + (m - 10490) / 170 * 7.5 }

// Discrete pole spectrum against the RPP chi_b2 peaks. The resonance is drawn at Re M.
#let spectrum-chart(scenario, poles, resonance: none) = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let y = level-y
  let lbl(pos, anchor, body, size: sizes.tick) = content(pos, text(size, body), anchor: anchor, padding: 0.06)
  let axis = plot-colours.style.axes-line-width * 1pt + ink
  let half = plot-colours.style.line-width * 0.5pt / 1cm
  let threshold = (paint: greys.dark, thickness: 0.8pt, dash: "dashed")
  // broken mass axis
  line((-0.2, 0), (-0.2, y(10300)), stroke: axis)
  line((-0.2, y(10490)), (-0.2, y(10660)), stroke: axis)
  for yy in (y(10300) + 0.23, y(10490) - 0.15) {
    line((-0.4, yy - 0.08), (0.0, yy + 0.08), stroke: axis)
  }
  for m in (9900, 10100, 10300, 10500, 10550, 10600, 10650) {
    line((-0.2, y(m)), (-0.05, y(m)), stroke: axis)
    lbl((-0.25, y(m)), "east", text(fill: ink, str(m)), size: 12pt)
  }
  content((-2.0, y(10250)), text(sizes.label, fill: ink)[$M$ (MeV)], angle: 90deg)
  for (m, _, pair) in thresholds {
    line((0, y(m)), (8.9, y(m)), stroke: threshold)
    lbl((9.0, y(m)), "west", text(fill: greys.dark, pair), size: 12pt)
  }
  for (x, head) in ((1.5, text(fill: ink)[$2^(++)$ poles]), (6.15, thing("experiment", [RPP $chi_(b 2)$]))) {
    let h = text(weight: "bold", top-edge: "cap-height", bottom-edge: "descender", head)
    lbl((x, y(10660) + 0.3), "south", h, size: sizes.label)
  }
  // Stagger labels downwards if adjacent levels are closer than one line of text.
  let label-y = y(10660)
  let rows = poles.rev()
  let close = 2 * half + 0.02
  for (i, row) in rows.enumerate() {
    let m = row.first()
    let ym = y(float(m))
    // Split overlapping levels horizontally, retaining both exact mass heights.
    let (left, right) = if i > 0 and y(float(rows.at(i - 1).first())) - ym < close {
      (0.35, 1.40)
    } else if i + 1 < rows.len() and ym - y(float(rows.at(i + 1).first())) < close {
      (1.60, 2.65)
    } else {
      (0.35, 2.65)
    }
    let removed = row.at(2) == none
    if removed {
      rect((left, ym - half), (right, ym + half), stroke: (paint: greys.dark, thickness: 0.8pt, dash: "dotted"))
    } else {
      rect(
        (left, ym - half),
        (right, ym + half),
        fill: maps.sequential.sample(float(row.at(2)) * 1%),
        stroke: 0.35pt + ink,
      )
    }
    label-y = calc.min(ym, label-y - 0.52)
    if label-y != ym { line((right, ym), (2.8, label-y), stroke: 0.5pt + greys.dark) }
    lbl((2.85, label-y), "west", if removed { text(fill: greys.dark)[#m removed] } else { text(fill: ink, m) })
  }
  if resonance != none {
    let ym = y(float(resonance))
    let dash = (paint: things.at(scenario), thickness: plot-colours.style.line-width * 1pt, dash: "dashed")
    line((0.35, ym), (2.65, ym), stroke: dash)
    lbl((2.85, ym), "west", thing(scenario, resonance))
  }
  // RPP peaks: open black circles, as the poles at g_lat in the g-trajectory figures; no bar,
  // so they cannot be read as a low-compact-weight level.
  for m in pdg-chib2 {
    let ym = y(float(m))
    circle((6.15, ym), radius: 0.13, fill: white, stroke: 1.4pt + things.experiment)
    lbl((6.4, ym), "west", thing("experiment", m))
  }
  let (left, right, bottom) = (1.3, 7.65, -0.37)
  rect((left, bottom), (right, -0.12), fill: maps.sequential, stroke: 0.4pt + ink)
  lbl((left - 0.18, -0.245), "east", [#Pbb (%)])
  for p in (0, 50, 100) {
    let x = left + (right - left) * p / 100
    line((x, bottom), (x, bottom - 0.08), stroke: 0.5pt + ink)
    lbl((x, bottom - 0.08), "north", text(fill: ink, str(p)))
  }
})

// ------------------------------------------------------------------ slides


== spin-2 partner of $X_b$
*Question:* is there a $2^(++)$ partner $X_(b 2)$ of $X_b$ near the #BsBs threshold?
#v(0.2em)
*Plan:* take our $1^(++)$ model as it is and solve it in $2^(++)$
#h(0.3em) #text(sizes.small)[Zhang _et al._, #arxiv-link("2610.19066v1")[arXiv:2610.19066]]
#v(1fr)
#grid(
  columns: (auto, 1fr),
  column-gutter: 2em,
  align: horizon,
  booktabs(
    columns: 3,
    align: (left + horizon, center + horizon, center + horizon),
    header: ([], [$1^(++)$], [$2^(++)$]),
    [$S$-wave channel],
    [$B macron(B)^*(""^3S_1)$],
    [$B^* macron(B)^*(""^5S_2)$],
    [bare states],
    [$chi_(b 1)(n P)$],
    [$chi_(b 2)(n P)$],
    [coupling $g$],
    [57.15 MeV],
    alert[same],
    [contact $C$],
    [$-16.27 op("GeV")^(-2)$],
    alert[same],
    [cutoff $Lambda$],
    [4 GeV],
    alert[same],
  ),
  [
    Bare state to $S$-wave channel:
    $
        & g[(macron(b) b)_2 thin "–" thin B^* macron(B)^*(""^5S_2)] \
      = & g[(macron(b) b)_1 thin "–" thin B macron(B)^*(""^3S_1)] \
      = & 2/sqrt(3) sqrt(2) thin g_l
    $
  ],
)
#v(1fr)
#punchline[every parameter comes from the $1^(++)$ result]

== Potential and LSE
Same three pieces as in $1^(++)$:
#v(0.4em)
#grid(
  columns: (1fr, 1fr, 1fr),
  align: center + top,
  column-gutter: 0.5em,
  row-gutter: 0.8em,
  ..("s", "t", "c").map(k => piece-diagram(k)),
  [*bare-state exchange* \ #text(sizes.label)[$n = 1, dots, 4$; $BsBs(""^5S_2)$ channel]],
  [*$pi$ and $eta$ exchange* ],
  [*contact $C$* \ #text(sizes.label)[$BsBs(""^5S_2)$ channel]],
)
#v(1fr)
$
  T_(alpha' alpha)(p', p) = V_(alpha' alpha)(p', p) - sum_(alpha'' = 1)^6 integral_0^Lambda (q^2 dif q) / (2 pi^2)
  thin V_(alpha' alpha'')(p', q) thin G_(alpha'')(q) thin T_(alpha'' alpha)(q, p)
$
$ G_alpha (q) = 1 / (q^2 \/ (2 mu_alpha) + delta_alpha - E - i epsilon) quad quad M = 2 m_(B^*) + E $
$delta_alpha$: threshold of channel $alpha$ minus $2 m_(B^*)$, with $Delta m = m_(B^*) - m_B = 45.23$ MeV
$ delta_(B^* macron(B)^*) = 0 quad delta_(B macron(B)^*) = -Delta m quad delta_(B macron(B)) = -2 Delta m $
#v(1fr)

== Same quark model; six channels
Bare $macron(b) b$ states from the same quark model:
$ H = 2 m_b - (nabla^2) / m_b + V(r) quad quad V(r) = V_0 + sigma r + gamma / r $
#grid(
  columns: (1fr, auto),
  column-gutter: 1.5em,
  align: horizon,
  [
    - $m_b = 4.534$ GeV #h(1em) $V_0 = 371.47$ MeV:\ #h(12em) #alert[from $1^(++)$ result]
    - $sigma = 0.198 op("GeV")^2$ #h(1em) $gamma = -0.434$: lattice \
      #text(sizes.small)[Bulava _et al._, #doi-link("10.1016/j.physletb.2024.138754")[Phys. Lett. B 854 (2024) 138754]]
    - No spin dependence in $V(r)$ \
      $=>$ bare $chi_(b 2)(n P)$ = bare $chi_(b 1)(n P)$
  ],
  booktabs(
    columns: 3,
    header: ([$alpha$], [channel], [threshold (MeV)]),
    [1],
    [$B macron(B)(""^1D_2)$],
    [10559.04],
    [2],
    [$B macron(B)^*(""^3D_2)$],
    [10604.27],
    [3],
    [$B^* macron(B)^*(""^5S_2)$],
    table.cell(rowspan: 4)[10649.50],
    [4],
    [$B^* macron(B)^*(""^1D_2)$],
    [5],
    [$B^* macron(B)^*(""^5D_2)$],
    [6],
    [$B^* macron(B)^*(""^5G_2)$],
  ),
)
#v(1fr)

== Looking for poles
Sheets labelled by the signs of
$op("Im") k$ at $(#BB, #BBs, #BsBs)$
#v(1fr)
#align(center, domain-canvas)
#v(1fr)
- Adjacent sheets searched down to $op("Im") M = #resonance-im-floor$ MeV.

== Baseline: bound states vs RPP $chi_(b 2)$
#grid(
  columns: (auto, 1fr),
  column-gutter: 1.2em,
  align: horizon,
  spectrum-chart("baseline", baseline-poles),
  [
    #set text(15pt)
    #pole-table(baseline-poles)
    #v(0.4em)
    #aside[
      *Lowest three poles vs RPP*, paired by order \
      $M - M^"exp":$ #h(0.4em) $-18.86$ #h(0.8em) $-12.79$ #h(0.8em) $-3.04$ MeV
      #v(0.2em)
      $Delta M = sqrt(1/3 sum_(n = 1)^3 (M_n - M_n^"exp")^2) =$ #text(fill: pal.alert)[13.27 MeV]
    ]
    #v(0.4em)
    #align(center, muted[Also a spurious pole at 9241.29 MeV with #Pbb = 0.15 %, projected out])
  ],
)

== Poles as $g -> 0$
#align(center + horizon, image(
  "figs/g-trajectories-2pp.pdf",
  width: 100%,
  alt: "Baseline 2++ poles as the bare-continuum coupling g goes to zero, C, V0, Lambda and N fixed",
))

== Baseline: 101.78 MeV pole projected out
#grid(
  columns: (auto, 1fr),
  column-gutter: 1.2em,
  align: horizon,
  spectrum-chart("baseline", mol-projected-poles),
  [
    #set text(sizes.label)
    Test only: add $epsilon |Psi⟩⟨Psi|$ on the molecule-dominated pole \
    $epsilon = 10 "GeV"$, no refit
    #v(0.4em)
    #align(center, booktabs(
      columns: 3,
      header: ([$E_B$ (MeV)], [$delta M$ (MeV)], [#Pbb (%)]),
      [101.08],
      [$-0.0777$],
      [77.70 $->$ #text(fill: pal.alert)[89.43]],
      [101.78],
      [removed],
      [11.97 $->$ ---],
      [128.42],
      [$+0.0968$],
      [2.91 $->$ 2.99],
      [393.63],
      [$+0.0106$],
      [98.61 $->$ 98.61],
      [756.15],
      [$+0.0002$],
      [99.66 $->$ 99.66],
    ))
    #align(center, text(sizes.small, fill: pal.muted)[$E_B = 2 m_(B^*) - M$ after projection])
    #v(0.4em)
    #aside[
      *Lowest three vs RPP:* $Delta M = 13.26$ MeV (was 13.27) \
      *As $g -> 0$:* no avoided crossing; $3P$ crosses #BB at $g = 23.46$ MeV (was 23.47);
      the 10547.82 MeV hadronic level is gone at $g = 0$
    ]
  ],
)

== With the shallow-$X_b$ parameters
#grid(
  columns: (auto, 1fr),
  column-gutter: 1.2em,
  align: horizon,
  spectrum-chart("shallow", shallow-poles, resonance: shallow-resonance),
  [
    #set text(sizes.label)
    $1^(++)$ fit with $X_b$ 1 MeV below #BBs \
    $C = 2.66 op("GeV")^(-2) quad V_0 = 361.60 "MeV" quad Lambda = 4 "GeV"$
    #v(0.4em)
    #pole-table(shallow-poles)
    #v(0.4em)
    #tint-box(color: things.shallow)[
      *Resonance on $(-,-,+)$ (dashed)* \
      $M - i Gamma \/ 2 = (#shallow-resonance - 5.62 thin i)$ MeV \
      $Gamma = 11.24$ MeV #h(0.7em) 37.82 MeV below #BsBs
    ]
    #text(sizes.small, fill: pal.muted)[
      *Deep pole* at 10147.49 MeV: \
      $kappa_(#BsBs) = sqrt(2 mu_(#BsBs) E_B) = 1.635 thin "GeV"$
    ]
  ],
)

== Shallow-$X_b$: poles versus $g$
#align(center + horizon, image(
  "figs/g-trajectories-shallow-2pp.pdf",
  width: 96%,
  alt: "Shallow-fit 2++ pole masses and bound-state compact weights versus g, including the resonance on (-,-,+)",
))

// Backup slides: no counter, outside the slide total
#show: backup

== Backup: bare-level weights, baseline
#v(1fr)
#align(center, booktabs(
  columns: 6,
  header: ([$M$ (MeV)], [$cal(P)_(1P)$], [$cal(P)_(2P)$], [$cal(P)_(3P)$], [$cal(P)_(4P)$], [#Pbb]),
  [9893.35],
  [99.656],
  [0.002],
  [0.000],
  [0.000],
  [99.659],
  [10255.86],
  [0.007],
  [98.598],
  [0.003],
  [0.000],
  [98.607],
  [10520.98],
  [0.110],
  [0.763],
  [2.000],
  [0.035],
  [2.908],
  [10547.72],
  [0.000],
  [0.004],
  [11.959],
  [0.006],
  [11.969],
  [10548.50],
  [0.001],
  [0.086],
  [77.561],
  [0.056],
  [77.704],
))
#align(center, muted[all in %])
#v(1fr)
$
  cal(P)_n = (u_n^2 \/ g^2) / (bold(u)^T [partial_E hat(tau)^(-1)] bold(u)) quad quad
  hat(tau)^(-1) = hat(v)^(-1) + hat(J) quad quad hat(tau)^(-1)(E_"pole") bold(u) = 0
$
#v(1fr)

== Backup: numerical checks
- Search: 16 Gauss--Legendre nodes per 250 MeV panel; every pole re-refined with 32 nodes and on a
  second, node-free contour 50 MeV deep
- Baseline poles move by $<= 1.1 times 10^(-12)$ MeV (nodes) and $<= 4.8 times 10^(-13)$ MeV (contour)
- Shallow-$X_b$ resonance: $1.3 times 10^(-13)$ MeV (nodes), $9.8 times 10^(-14)$ MeV (contour)
- #Pbb: the last step halving of $partial_E hat(J)$ changes it by $< 6 times 10^(-4)$ percentage points
- OME kernel against direct angular projection: all 36 entries agree to $5 times 10^(-13)$
- $g -> 0$ trace: $hat(J)$ and $tilde(D)_"OME"$ do not depend on $g$, so one energy grid gives every $g$;
  22 fresh solves agree with the traced poles to $1.5 times 10^(-9)$ MeV; near #BB,
  $Gamma \/ g^2 prop k^(4.99)$ (D wave: 5)
- $Lambda = 4$ GeV and $N = 4$ throughout

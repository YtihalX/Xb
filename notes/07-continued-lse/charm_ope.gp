# notes/07-continued-lse/charm_ope.gp
# Run from the repository root:
#   gnuplot notes/07-continued-lse/charm_ope.gp
#
# Explanatory overlay only: neutral TOPT OPE branch points at E = -0.16 - 4i MeV
# on the same chosen spectator path C as charm_paths.gp. This is not a fit,
# a certification, or a model choice.

navy = "#13243d"
teal = "#0b8587"
berry = "#b0124a"
orange = "#c2551b"
periwinkle = "#6875d8"
gray = "#788599"
darkgray = "#596273"

# Same MeV numbers as charm_paths.gp and charm_ope.py
m = 1864.84
mv = 2006.97
mpi = 134.98
mu = m * mv / (m + mv)
er = -0.16
d = er - (m + mpi - mv)

# Branch-point trajectory and chosen cut helpers
Xf(t) = sqrt(mu * (sqrt(d * d + t * t) + d))
Yf(t) = mu * t / Xf(t)
Yb = Yf(-4.0)
Xb = sqrt(2.0 * mu * d + Yb * Yb)

# Teal deformed spectator contour y = -0.45 * min(x, 260 - x)
Vdef(x) = -0.45 * (x <= 130 ? x : 260 - x)

# Positive self-energy cut: x(y) = sqrt(2*mu*d + y^2), y from Yb to frame top
Ycut(s, ytop) = Yb + s * (ytop - Yb)
Xcut(s, ytop) = sqrt(2.0 * mu * d + Ycut(s, ytop) * Ycut(s, ytop))

reset
set encoding utf8

# Read all branch-point rows once from the Python helper.
set table $roots
plot '< uv run --script notes/07-continued-lse/charm_ope.py' using 1:2:3:4:5 with table
unset table
if (GPVAL_SYSTEM_ERRNO != 0 || |$roots| == 0) { exit error "Cannot generate OPE roots" }
# Projected endpoint and its foot on the contour, for the gap annotation.
stats $roots using ($2==4 ? $4 : 1/0) name "X" nooutput
stats $roots using ($2==4 ? $5 : 1/0) name "Y" nooutput
gap = sqrt((X_max-X_min)**2 + (Y_max-Y_min)**2)

do for [fmt=1:2] {
  if (fmt == 1) {
    set terminal pngcairo size 1600,1450 enhanced font "DejaVu Sans,21" background rgb "#ffffff"
    set output "notes/07-continued-lse/charm_ope.png"
    psz = 0.40
    dot = 2.0
  } else {
    set terminal pdfcairo size 10in,9in enhanced font "DejaVu Sans,13" background rgb "#ffffff"
    set output "notes/07-continued-lse/charm_ope.pdf"
    psz = 0.18
    dot = 1.0
  }

  unset label
  unset arrow
  set parametric
  set samples 401
  set border 15 lw 1.1 lc rgb "#aab1bc"
  set tics in nomirror textcolor rgb navy
  set tics scale 0.8,0.45
  set xlabel "Re q (MeV)" tc rgb navy
  set ylabel "Im q (MeV)" tc rgb navy
  set xzeroaxis lt 1 dt (6,4) lw 2.0 lc rgb gray
  set multiplot layout 2,1 margins 0.115,0.985,0.17,0.935 spacing 0.05,0.14

  # ---------------- Panel A: full q plane ----------------
  set key off
  set xrange [-15:270]
  set yrange [-215:165]
  set xtics 50
  set ytics 50
  set title "{/:Bold A   Neutral pion exchange at E = −0.16 − 4i MeV}" tc rgb navy

  set label 2 "" at Xb, Yb front point pt 7 ps dot lc rgb orange

  plot [0:1] 260*t,Vdef(260*t) with lines lw 3.4 lc rgb teal, \
             Xcut(t, 165),Ycut(t, 165) with lines lw 3.0 lc rgb orange, \
             $roots using ($2==1 ? $4 : 1/0):5 with points pt 7 ps psz lc rgb berry, \
             $roots using ($2==3 ? $4 : 1/0):5 with points pt 7 ps psz lc rgb periwinkle, \
             $roots using ($2==2 ? $4 : 1/0):5 with points pt 7 ps psz lc rgb darkgray

  # ---------------- Panel B: close-up ----------------
  set key at screen 0.5,0.05 center center maxrows 2 samplen 2.2 spacing 1.15 textcolor rgb navy
  set xrange [0:260]
  set yrange [-100:50]
  set xtics 40
  set ytics 25
  set title "{/:Bold B   The path between the OPE branch points}" tc rgb navy
  set label 3 sprintf("Closest sample: %.2f MeV", gap) at 54,28 center tc rgb navy
  set arrow 1 from 51,21 to X_mean,Y_mean nohead lw 1.5 lc rgb navy

  plot [0:1] 260*t,Vdef(260*t) with lines lw 3.4 lc rgb teal title "Spectator path", \
             Xcut(t, 50),Ycut(t, 50) with lines lw 3.0 lc rgb orange title "D* self-energy cut", \
             $roots using ($2==1 ? $4 : 1/0):5 with points pt 7 ps psz lc rgb berry notitle, \
             $roots using ($2==3 ? $4 : 1/0):5 with points pt 7 ps psz lc rgb periwinkle notitle, \
             $roots using ($2==2 ? $4 : 1/0):5 with points pt 7 ps psz lc rgb darkgray notitle, \
             $roots using ($2==4 ? $4 : 1/0):5 with linespoints lw 2 pt 6 ps 1 lc rgb navy notitle, \
             keyentry with lines lw 3.5 lc rgb berry title "OPE log endpoints", \
             keyentry with lines lw 3.5 lc rgb periwinkle title "Pion square-root points"

  unset multiplot
  unset output
}

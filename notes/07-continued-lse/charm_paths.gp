# notes/07-continued-lse/charm_paths.gp
# Run from the repository root:
#   gnuplot notes/07-continued-lse/charm_paths.gp
#
# Illustrative only: spectator-plane motion of the neutral D-pi branch points
# as Im E is lowered at fixed Re E = -0.16 MeV, and the chosen deformation of
# the spectator integration contour. This is not a fit or a model choice and
# makes no claim about other singularities or OPE.

navy = "#13243d"
teal = "#0b8587"
berry = "#b0124a"
orange = "#c2551b"

# Same MeV numbers as charm_cut.py
m = 1864.84
mv = 2006.97
mpi = 134.98
mu = m * mv / (m + mv)
E3 = m + mpi - mv
er = -0.16
d = er - E3

# Branch-point trajectory p_+(eta) = X(eta) + i Y(eta)
Xf(t) = sqrt(mu * (sqrt(d * d + t * t) + d))
Yf(t) = mu * t / Xf(t)

# Teal deformed spectator contour y = -0.45 * min(x, 260 - x)
Vdef(x) = -0.45 * (x <= 130 ? x : 260 - x)

set print "-"
print sprintf("E3 = %.4f MeV", E3)
print sprintf("mu = %.4f MeV", mu)
print sprintf("p+(eta=+4) = %.4f + %.4fi MeV", Xf(4.0), Yf(4.0))
print sprintf("p+(eta=0)  = %.4f + 0.0000i MeV", Xf(0.0))
print sprintf("p+(eta=-4) = %.4f - %.4fi MeV", Xf(-4.0), abs(Yf(-4.0)))

# For the drawing, take the cut of sqrt(epsilon) down the negative
# imaginary epsilon axis. With epsilon = E - E3 - p^2/(2 mu) = -i u,
# the positive cut at Im E = -4 is p_+(-4 + u), u >= 0.

do for [fmt=1:2] {
  reset
  set encoding utf8
  set parametric
  set samples 401

  if (fmt == 1) {
    set terminal pngcairo size 1600,1400 enhanced font "DejaVu Sans,21" background rgb "#ffffff"
    set output "notes/07-continued-lse/charm_paths.png"
  } else {
    set terminal pdfcairo size 10in,8.75in enhanced font "DejaVu Sans,13" background rgb "#ffffff"
    set output "notes/07-continued-lse/charm_paths.pdf"
  }

  set key off
  set border 15 lw 1.1 lc rgb "#aab1bc"
  set tics in nomirror textcolor rgb navy
  set tics scale 0.8,0.45
  set xlabel "Re p (MeV)" tc rgb navy
  set ylabel "Im p (MeV)" tc rgb navy
  set multiplot layout 2,1 margins 0.115,0.985,0.085,0.935 spacing 0.05,0.15

  # ---------------- Panel A ----------------
  set xrange [-170:170]
  set yrange [-55:55]
  set xtics 50
  set ytics 20
  set title "{/:Bold A   Lowering Im E from +4 to −4 MeV at Re E = −0.16 MeV}" tc rgb navy
  set xzeroaxis lt 1 dt solid lw 1.8 lc rgb "#aab1bc"
  set yzeroaxis lt 1 dt solid lw 1.3 lc rgb "#cad1da"

  set label 1 "Im E = +4" at 110, 34 right front tc rgb teal
  set label 2 "Im E = −4" at 110, -34 right front tc rgb berry
  set label 3 "Im E = +4" at -110, -34 left front tc rgb teal
  set label 4 "Im E = −4" at -110, 34 left front tc rgb berry
  set label 5 "p_{+}" at 126, 22 left front tc rgb navy
  set label 6 "p_{-}" at -126, -22 right front tc rgb navy
  set label 7 sprintf("+%.2f", Xf(0)) at 122, 6 left front tc rgb navy
  set label 8 sprintf("−%.2f", Xf(0)) at -122, 6 right front tc rgb navy
  do for [sgn=-1:1:2] {
    set label "" at sgn*Xf(4), sgn*Yf(4) front point pt 7 ps 1.8 lc rgb teal
    set label "" at sgn*Xf(-4), sgn*Yf(-4) front point pt 7 ps 1.8 lc rgb berry
    set label "" at sgn*Xf(0), 0 front point pt 7 ps 0.95 lc rgb navy
  }

  # Short aligned arrows in the direction of decreasing eta
  do for [sgn=-1:1:2] {
    do for [a in "2.6 -1.6"] {
      set arrow from sgn*Xf(a),sgn*Yf(a) to sgn*Xf(a-1),sgn*Yf(a-1) head filled size screen 0.009,20 lw 2.2 lc rgb navy front
    }
  }

  plot [-4:4] Xf(t),Yf(t) with lines lw 2.6 lc rgb navy, \
             -Xf(t),-Yf(t) with lines lw 2.6 lc rgb navy

  # Clear panel-A annotations before panel B
  unset arrow
  unset label
  unset yzeroaxis
  set xzeroaxis lt 1 dt (6,4) lc rgb "#788599" lw 2.2

  # ---------------- Panel B ----------------
  set xrange [0:260]
  set yrange [-77:50]
  set xtics 40
  set ytics 20
  set title "{/:Bold B   Passing below p_{+} at Im E = −4 MeV}" tc rgb navy

  set label 1 "Real path" at 45, 8 center front tc rgb "#647184"
  set label 2 "Chosen cut" at 135, 32 left front tc rgb orange
  set label 3 sprintf("p_{+} = %.1f − %.1fi", Xf(-4), -Yf(-4)) at 127, -24 left front tc rgb berry
  set label 4 "Deformed path" at 130, -69 center front tc rgb teal
  set label 5 sprintf("%.2f", Xf(0)) at 112, 8 right front tc rgb navy
  set label "" at Xf(0),0 front point pt 7 ps 0.95 lc rgb navy
  set label "" at Xf(-4),Yf(-4) front point pt 7 ps 2.2 lc rgb berry

  # Arrow to the right along the rising half of the deformed contour
  set arrow 1 from 140, Vdef(140) to 165, Vdef(165) head filled size screen 0.010,20 lw 2.4 lc rgb teal front

  plot [0:1] 260*t,Vdef(260*t) with lines lw 2.6 lc rgb teal, \
             Xf(-4+11*t),Yf(-4+11*t) with lines lw 3.4 lc rgb orange

  unset multiplot
  unset output
}

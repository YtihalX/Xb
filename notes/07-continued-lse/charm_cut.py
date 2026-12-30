# /// script
# dependencies = ["numpy>=1.26", "matplotlib>=3.8"]
# ///
"""Pedagogical neutral fixed-real-p boundary values from Baru et al., arXiv:1108.5644v2, Eq. (52).

Shows where the neutral D* -> D pi cut starts as a function of the spectator momentum p and the
corresponding D pi momentum rims at the fixed test energy E = -0.16 MeV.  These are physical-sheet
rim values at fixed real p, not a pole calculation and not a prescription for flipping roots along
a complex integration path.  Units are MeV.

Run: uv run --script notes/07-continued-lse/charm_cut.py
Writes notes/07-continued-lse/charm_cut.png and notes/07-continued-lse/charm_cut.pdf.
"""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

M = 1864.84
MSTAR = 2006.97
MPI = 134.98
MU = M * MSTAR / (M + MSTAR)
MU_PI = M * MPI / (M + MPI)
E3 = M + MPI - MSTAR
E_TEST = -0.16
PCRIT = np.sqrt(2.0 * MU * (E_TEST - E3))

NAVY = "#13243d"
TEAL = "#0b8587"
ORANGE = "#c2551b"
RASPBERRY = "#b0124a"
PALE_TEAL = "#dcefee"
PALE_ORANGE = "#fae5d7"
GRAY = "#98a0ac"


def ec(p):
    """D* -> D pi threshold energy at fixed spectator momentum p (MeV)."""
    return E3 + p * p / (2.0 * MU)


print(f"E3 = {E3:.2f} MeV")
print(f"pcrit = {PCRIT:.2f} MeV")
print(f"Ec(60) = {ec(60.0):.3f} MeV")
print(f"Ec(140) = {ec(140.0):.3f} MeV")

P = np.linspace(0.0, 160.0, 801)
EC = ec(P)

P_LEFT = np.linspace(0.0, PCRIT, 401)
A_LEFT = np.sqrt(2.0 * MU_PI * np.abs(E_TEST - ec(P_LEFT)))
P_RIGHT = np.linspace(PCRIT, 160.0, 281)
A_RIGHT = np.sqrt(2.0 * MU_PI * np.abs(E_TEST - ec(P_RIGHT)))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 12,
    "text.color": NAVY,
    "axes.labelcolor": NAVY,
    "xtick.color": NAVY,
    "ytick.color": NAVY,
})

fig, (ax_a, ax_b) = plt.subplots(
    2, 1, figsize=(9.0, 7.5), sharex=True,
    gridspec_kw={"hspace": 0.28},
)
fig.patch.set_facecolor("white")
fig.subplots_adjust(left=0.095, right=0.985, top=0.945, bottom=0.085)

for ax in (ax_a, ax_b):
    ax.set_facecolor("white")
    ax.set_xlim(0.0, 160.0)
    ax.set_xticks(np.arange(0.0, 160.1, 20.0))
    ax.axvline(PCRIT, color=NAVY, lw=1.1, ls=(0, (4.5, 3.2)), alpha=0.55, zorder=1.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(NAVY)
    ax.spines["bottom"].set_color(NAVY)
    ax.spines["left"].set_linewidth(1.1)
    ax.spines["bottom"].set_linewidth(1.1)
    ax.tick_params(width=1.1, length=4.0, color=NAVY, labelcolor=NAVY)

# Panel A: where the D pi cut starts
ax_a.fill_between(P, EC, 7.5, color=PALE_TEAL, zorder=0)
ax_a.fill_between(P, -8.5, EC, color=PALE_ORANGE, zorder=0)
ax_a.plot(P, EC, color=NAVY, lw=2.3, zorder=3)
ax_a.axhline(E_TEST, color=RASPBERRY, lw=1.8, zorder=2.5)
ax_a.set_ylim(-8.5, 7.5)
ax_a.set_yticks(np.arange(-8.0, 7.0, 2.0))
ax_a.set_ylabel("E (MeV)")
ax_a.set_title("A   Where does the Dπ cut start?", loc="left", pad=10,
               fontsize=12, fontweight="bold", color=NAVY)

ax_a.text(4.0, E_TEST + 0.48, f"$E = {E_TEST:.2f}$ MeV", color=RASPBERRY,
          ha="left", va="bottom", fontsize=12, zorder=8)
ax_a.text(100.0, 5.15, "Dπ open", color=TEAL,
          ha="center", va="center", fontsize=12, zorder=8)
ax_a.text(136.0, -6.30, "Dπ closed", color=ORANGE,
          ha="center", va="center", fontsize=12, zorder=8)

ax_a.annotate(r"$E_c(p) = E_3 + \frac{p^2}{2\mu}$",
              xy=(96.0, ec(96.0)), xytext=(42.0, 5.55),
              ha="left", va="center", fontsize=12, color=NAVY,
              arrowprops=dict(arrowstyle="-", color=NAVY, lw=1.0,
                              shrinkA=5, shrinkB=3),
              zorder=9)
ax_a.annotate(f"$E_3 = {E3:.2f}$ MeV",
              xy=(0.0, E3), xytext=(8.0, -5.65),
              ha="left", va="center", fontsize=12, color=NAVY,
              arrowprops=dict(arrowstyle="-", color=NAVY, lw=1.0,
                              shrinkA=5, shrinkB=2),
              annotation_clip=False, zorder=9)
ax_a.plot(PCRIT, E_TEST, "o", color=RASPBERRY, ms=7.0, zorder=6)
ax_a.annotate(f"$p = {PCRIT:.0f}$ MeV",
              xy=(PCRIT, E_TEST), xytext=(124.0, -2.55),
              ha="left", va="center", fontsize=12, color=NAVY,
              arrowprops=dict(arrowstyle="-", color=NAVY, lw=1.0,
                              shrinkA=5, shrinkB=3),
              zorder=9)

# Panel B: D pi momentum rims at fixed E = E_TEST
ax_b.axvspan(0.0, PCRIT, color=PALE_TEAL, zorder=0)
ax_b.axvspan(PCRIT, 160.0, color=PALE_ORANGE, zorder=0)
ax_b.axhline(0.0, color=GRAY, lw=1.0, zorder=1)
ax_b.plot(P_LEFT, A_LEFT, color=TEAL, lw=2.0, zorder=3)
ax_b.plot(P_LEFT, -A_LEFT, color=TEAL, lw=2.0, ls=(0, (4.5, 3.2)), zorder=3)
ax_b.plot(P_RIGHT, A_RIGHT, color=ORANGE, lw=2.0, zorder=3)
ax_b.plot(PCRIT, 0.0, "o", color=NAVY, ms=6.5, zorder=6)
ax_b.set_ylim(-50.0, 50.0)
ax_b.set_yticks(np.arange(-50.0, 50.1, 25.0))
ax_b.set_ylabel("Dπ momentum (MeV)")
ax_b.set_xlabel("Spectator momentum p (MeV)", labelpad=6)
ax_b.set_title(f"B   Which momenta see the cut at $E = {E_TEST:.2f}$ MeV?", loc="left", pad=10,
               fontsize=12, fontweight="bold", color=NAVY)

ax_b.text(45.0, 23.0, r"Upper rim: $\mathrm{Re}\,k(E+i0)$", color=TEAL,
          ha="center", va="center", fontsize=12, zorder=8)
ax_b.text(45.0, -23.0, r"Lower rim: $\mathrm{Re}\,k(E-i0)$", color=TEAL,
          ha="center", va="center", fontsize=12, zorder=8)
ax_b.text(138.0, -18.0, "Both rims:" + "\n" + r"$\mathrm{Im}\,k(E\pm i0)$", color=ORANGE,
          ha="center", va="center", fontsize=12, zorder=8)

out_png = Path(__file__).with_suffix(".png")
out_pdf = Path(__file__).with_suffix(".pdf")
fig.savefig(out_png, dpi=160, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")

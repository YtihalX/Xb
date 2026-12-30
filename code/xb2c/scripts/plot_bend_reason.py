# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "matplotlib>=3.8"]
# ///
"""Why contour case (c) of contour-cases.pdf is bent: its rectangle's corner pushes the singular
point q = k_BB + i m_pi of the on-shell row V(k_BB, q) below the real path.

Run from the repository root with libxb.so linked as described in baseline_compact.py:
    uv run --script code/xb2c/scripts/plot_bend_reason.py <libxb.so>
"""

import argparse
import ctypes as ct
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from baseline_compact import Info, Params, bind, call  # noqa: E402
from plot_contour_cases import RESULTS, S40, boundary, certify, momenta  # noqa: E402

RECT = "1/0"  # panel (c): (-,+,+), next to the BB threshold
RED, BLUE = "#d62728", "#1f77b4"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    lib = bind(parser.parse_args().library)
    with (RESULTS / "baseline-2pp.jsonl").open() as f:
        header = json.loads(next(f))
        record = next(r for r in map(json.loads, f) if r.get("id") == RECT)
    params = Params(**(header["params"] | {"mu_pv": float("nan")}))
    model, size, info = ct.c_void_p(), ct.c_size_t(), Info()
    call(lib.xb_model_create, ct.byref(params), ct.byref(model))
    try:
        call(lib.xb_model_info, model, ct.byref(info))
        call(lib.xb_plan_size, model, ct.byref(size))
        cert, path, _ = certify(lib, model, size.value, record["bounds"], (-1, 1, 1), S40)
    finally:
        lib.xb_model_destroy(model)
    if cert.depth != record["certificate"]["depth"]:
        raise ValueError("The recertified path differs from the archived one")
    delta, mu, m_pi = 1e3 * info.threshold[0], 1e3 * info.reduced_mass[0], 1e3 * params.m_pi
    re_lo, re_hi, im_lo, im_hi = (1e3 * x for x in record["bounds"])
    if abs(re_lo - delta) > 1e-6:
        raise ValueError("Expected the rectangle to start at the BB threshold")
    k = lambda E: momenta(E, delta, mu, -1)  # flipped BB momentum, Im k <= 0

    # Im k = -m_pi: k = a - i m_pi, so E = delta + (a^2 - m_pi^2)/(2 mu) - i a m_pi / mu.
    a = np.linspace(m_pi, -im_lo * mu / m_pi, 200)  # from the left edge to the bottom edge
    curve = delta + (a**2 - m_pi**2) / (2 * mu) - 1j * a * m_pi / mu
    corner = np.append(curve, complex(re_lo, im_lo))
    centre, worst = complex((re_lo + re_hi) / 2, (im_lo + im_hi) / 2), complex(re_lo, im_lo)

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(13, 5.4), gridspec_kw={"width_ratios": [1, 1.15]})
    # (a) energy plane
    ax.add_patch(Rectangle((re_lo, im_lo), re_hi - re_lo, im_hi - im_lo, fc="#cfe2f3", ec="k", lw=1.2))
    ax.fill(corner.real, corner.imag, color=RED, alpha=0.75, lw=0)
    ax.plot(curve.real, curve.imag, color=RED, lw=1.5)
    ax.axvline(delta, color="k", ls=":", lw=1)
    ax.annotate(r"$B\bar B$ threshold", (delta, 0.6), xytext=(4, 0), textcoords="offset points", fontsize=9)
    ax.annotate(rf"$\mathrm{{Im}}\,k_{{B\bar B}}=-m_\pi$" + "\nreal path fails (C4) here",
                (curve[60].real, curve[60].imag), xytext=(40, -6), textcoords="offset points", fontsize=9.5,
                color=RED, arrowprops=dict(arrowstyle="->", color=RED))
    ax.text(-77, -2.0, "rest of the rectangle:\nreal path passes", ha="center", fontsize=9.5)
    for E, marker, label in ((centre, "*", "centre"), (worst, "D", "corner")):
        ax.plot(E.real, E.imag, marker, color="k", ms=10 if marker == "*" else 6, zorder=5)
        ax.annotate(f"{label} ${E.real:.2f}{E.imag:+.0f}i$", (E.real, E.imag), xytext=(6, 6 if E == centre else -14),
                    textcoords="offset points", fontsize=9)
    ax.set(xlim=(re_lo - 2, re_hi + 1.5), ylim=(im_lo - 1.5, im_hi + 1.5),
           xlabel=r"Re $E$ (MeV, from $2m_{B^*}$)", ylabel=r"Im $E$ (MeV)",
           title=r"(a) energy plane: rectangle (c) on sheet $(-,+,+)$")

    # (b) momentum plane
    E = boundary((re_lo, re_hi, im_lo, im_hi), 600)
    kb, sb = k(E), k(E) + 1j * m_pi
    bx.fill(kb.real, kb.imag, color="0.75", alpha=0.6, lw=0)
    upper = bx.fill(sb.real, sb.imag, color="#cfe2f3", ec=BLUE, lw=0.8)[0]
    lower = bx.fill(sb.real, sb.imag, color=RED, alpha=0.75, lw=0)[0]
    upper.set_clip_path(Rectangle((-1e4, 0), 2e4, 1e4, transform=bx.transData))
    lower.set_clip_path(Rectangle((-1e4, -1e4), 2e4, 1e4, transform=bx.transData))
    bx.plot([0, 450], [0, 0], "k-", lw=2.2, label=r"real path $[0,\Lambda]$")
    bx.plot(path.real, path.imag, "--", color="k", lw=1.6, label=f"certified bent path, $H={1e3 * cert.depth:.2f}$ MeV")
    for E0, marker in ((centre, "*"), (worst, "D")):
        k0 = complex(k(E0))
        bx.plot(k0.real, k0.imag, marker, mfc="white", mec="k", ms=10 if marker == "*" else 6, zorder=5)
        bx.plot(k0.real, k0.imag + m_pi, marker, color="k", ms=10 if marker == "*" else 6, zorder=5)
        bx.annotate("", (k0.real, k0.imag + m_pi), (k0.real, k0.imag),
                    arrowprops=dict(arrowstyle="->", color="0.3", lw=1, shrinkA=6, shrinkB=6))
    kc = complex(k(worst))
    bx.annotate(f"corner: $k_{{B\\bar B}}+im_\\pi={kc.real:.1f}{kc.imag + m_pi:+.1f}i$\nbelow the real path",
                (kc.real, kc.imag + m_pi), xytext=(-125, -62), textcoords="offset points", fontsize=9.5, color=RED,
                arrowprops=dict(arrowstyle="->", color=RED))
    bx.text(250, 100, r"$q=k_{B\bar B}+im_\pi$" + "\nover the rectangle", color=BLUE, fontsize=9.5)
    bx.text(343, -75, r"$k_{B\bar B}$ over the rectangle" + "\n(on-shell node)", color="0.35", fontsize=9.5)
    bx.text(205, 12, r"$+im_\pi$", color="0.3", fontsize=9)
    bx.set(xlim=(-20, 450), ylim=(-195, 165), aspect="equal", xlabel=r"Re $q$ (MeV)", ylabel=r"Im $q$ (MeV)",
           title=r"(b) momentum plane: singular point of $V(k_{B\bar B},q)$")
    bx.legend(loc="lower right", fontsize=9)
    fig.suptitle("Why panel (c) is bent: the singular point must stay above the path for every $E$ in the "
                 "rectangle,\nand one path serves the whole rectangle", fontsize=12)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(RESULTS / f"contour-bend-c.{ext}", dpi=150)


if __name__ == "__main__":
    main()

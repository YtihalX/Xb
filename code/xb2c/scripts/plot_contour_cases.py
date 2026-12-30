# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "matplotlib>=3.8"]
# ///
"""Integration contours met in the archived 2++ pole searches and the singularities near them.

One representative archived rectangle per contour case is certified again with the solver; the
plotted path and quadrature nodes are read from the certified plan. The kernel singular points use
the TOPT formulas of notes/07-continued-lse/_s40geom.py.

Run from the repository root with libxb.so linked as described in baseline_compact.py:
    uv run --script code/xb2c/scripts/plot_contour_cases.py <libxb.so>
"""

import argparse
import ctypes as ct
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
sys.path += [str(HERE), str(HERE.parents[2] / "notes" / "07-continued-lse")]
from baseline_compact import Certificate, Cplx, Info, Params, Rect, Sheet, bind, call  # noqa: E402
from _s40geom import ONSHELL_BETAS, sample, three_body_all  # noqa: E402

S40, MARGIN = 1, 2  # enum xb_path
CHANNELS = (("PP", r"B\bar B", "tab:blue"), ("PV", r"B\bar B^*", "tab:orange"),
            ("VV", r"B^*\bar B^*", "tab:green"))
CASES = ["0/111111520", "1/10", "1/0", "1/11111110", "1/11101", "2/10", "2/0", "2/11111110"]
CASE_COLORS = ["#c9d6df", "#9ecae1", "#3182bd", "#fdd0a2", "#e6550d", "#c7e9c0", "#31a354", "#9e9ac8"]
XLIM, YLIM = (-150, 960), (-350, 350)  # MeV
TB_COLOR = "#8c6bb1"


class Plan(ct.Structure):
    # Head of struct xb_plan (src/lse.c, internal); checked against xb_certify's output below.
    _fields_ = [("magic", ct.c_uint64), ("model", ct.c_void_p), ("rect", Rect), ("flip", ct.c_int8 * 3),
                ("cert", Certificate), ("n_q", ct.c_size_t), ("n_vertex", ct.c_size_t),
                ("vertex", Cplx * 5)]


def load(name):
    with (RESULTS / f"{name}-2pp.jsonl").open() as f:
        header = json.loads(next(f))
        rects = [r for r in map(json.loads, f) if r.get("kind") == "rectangle"]
    leaves = [r for r in rects if r["status"] not in ("split", "superseded")]
    return header, {r["id"]: r for r in rects}, leaves


def key(r):
    c = r["certificate"]
    return r["sheet"], c["depth"] > 0, tuple(c["node"])


def sheet_of(label):
    return tuple(1 if s == "+" else -1 for s in label.strip("()").split(","))


def certify(lib, model, size, bounds, sheet, path):
    buf = ct.create_string_buffer(size)
    cert = Certificate()
    call(lib.xb_certify, model, Rect(*bounds), Sheet(*sheet), path, buf, ct.byref(cert))
    plan = Plan.from_buffer(buf)
    same = all(getattr(plan.cert, f) == getattr(cert, f) for f in ("failed", "n_path", "depth"))
    if (cert.failed or not same or list(plan.cert.node) != list(cert.node) or plan.n_q != cert.n_path
            or not 2 <= plan.n_vertex <= 5):
        raise ValueError(f"Unexpected plan for {bounds}: failed={cert.failed}")
    v = 1e3 * np.array([complex(z.re, z.im) for z in plan.vertex[:plan.n_vertex]])
    q = 1e3 * np.frombuffer(buf, np.complex128, plan.n_q, ct.sizeof(Plan))
    a, b = v[:-1, None], v[1:, None]
    t = np.clip(((q - a) * np.conj(b - a)).real / np.abs(b - a) ** 2, 0, 1)
    if v[0] != 0 or np.max(np.min(np.abs(q - (a + t * (b - a))), axis=0)) > 1e-9 * abs(v[-1]):
        raise ValueError("Plan layout mismatch: the nodes do not lie on the path")
    return cert, v, q


def momenta(E, delta, mu, sign):
    """Propagator pole k_alpha(E) on the sheet: Im k >= 0 unflipped, Im k <= 0 flipped (MeV)."""
    k = np.sqrt(2 * mu * (np.asarray(E) - delta) + 0j)
    return np.where(sign * k.imag < 0, -k, k)


def boundary(b, n=400):
    re_lo, re_hi, im_lo, im_hi = b
    s = np.linspace(0, 1, n, endpoint=False)
    return np.concatenate([re_lo + (re_hi - re_lo) * s + 1j * im_lo, re_hi + 1j * (im_lo + (im_hi - im_lo) * s),
                           re_hi - (re_hi - re_lo) * s + 1j * im_hi, re_lo + 1j * (im_hi - (im_hi - im_lo) * s)])


def panel(ax, letter, bounds, sheet, cert, v, q, delta, mu, m_pi):
    E = boundary(bounds)
    Ec = complex((bounds[0] + bounds[1]) / 2, (bounds[2] + bounds[3]) / 2)
    ax.axhline(0, color="0.8", lw=0.6, zorder=0)
    ax.axvline(0, color="0.8", lw=0.6, zorder=0)
    for side in (1, -1):  # exchanged-pion points p' +- i m_pi (and -p' +- i m_pi) for p' on the path
        ax.plot(v.real, v.imag + side * m_pi, color="0.55", ls="--", lw=0.8, zorder=1)
        ax.plot(-v.real, -v.imag + side * m_pi, color="0.55", ls="--", lw=0.8, zorder=1)
    tb = three_body_all(sample(v, 1500), Ec)
    ax.plot(tb.real, tb.imag, ".", color=TB_COLOR, ms=1.5, zorder=1)
    outside = []
    for s, (_, label, color) in enumerate(CHANNELS):
        k, kc = momenta(E, delta[s], mu[s], sheet[s]), momenta(Ec, delta[s], mu[s], sheet[s])
        node = cert.node[s] == 1
        for zz, alpha in ((k, 0.45), (-k, 0.18)):
            ax.fill(zz.real, zz.imag, color=color, alpha=alpha, lw=0, zorder=2)
        style = dict(marker="*", ms=11, mfc=color, mec="k", mew=0.6) if node else \
            dict(marker="o", ms=6.5, mfc="white", mec=color, mew=1.6)
        ax.plot(kc.real, kc.imag, ls="none", zorder=5, **style)
        ax.plot(-kc.real, -kc.imag, ls="none", zorder=5, alpha=0.45, **style)
        if node:
            ex = kc + np.array([1j, -1j]) * m_pi
            ax.plot(ex.real, ex.imag, "x", color=color, ms=7, mew=1.8, zorder=5)
            ax.plot([kc.real] * 2, ex.imag, ":", color=color, lw=0.9, zorder=3)
            t3 = three_body_all(np.array([kc]), Ec, mesons=("pi",), betas=ONSHELL_BETAS[CHANNELS[s][0]])
            ax.plot(t3.real, t3.imag, "^", color=color, mec="k", mew=0.5, ms=6, zorder=5)
        if not (XLIM[0] < kc.real < XLIM[1] and YLIM[0] < kc.imag < YLIM[1]):
            outside.append(f"$\\pm k_{{{label}}}=\\pm({kc.real:.0f}{kc.imag:+.0f}i)$")
    ax.plot(v.real, v.imag, "k-", lw=2, zorder=4)
    ax.plot(q.real, q.imag, "k.", ms=2.5, zorder=4)
    signs = "(" + ",".join("+" if s > 0 else "-" for s in sheet) + ")"
    shape = "real path $[0,\\Lambda]$" if cert.depth == 0 else f"bent path, depth $H={1e3 * cert.depth:.2f}$ MeV"
    nodes = [f"$k_{{{CHANNELS[s][1]}}}$" for s in range(3) if cert.node[s]]
    ax.set_title(f"({letter}) {signs}: {shape}\n"
                 + ("on-shell nodes at " + ", ".join(nodes) if nodes else "no on-shell nodes"), fontsize=10)
    ax.text(0.99, 0.02, f"$E\\in[{bounds[0]:.2f},{bounds[1]:.2f}]+i[{bounds[2]:.2f},{bounds[3]:.2f}]$ MeV\n"
            f"{cert.n_path} path nodes; continues to $\\Lambda=4$ GeV", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=7.5, bbox=dict(fc="white", ec="0.8", alpha=0.9))
    if outside:
        ax.text(0.99, 0.98, "outside the view, centre $E$:\n" + "\n".join(outside), transform=ax.transAxes,
                ha="right", va="top", fontsize=7.5, bbox=dict(fc="white", ec="0.8", alpha=0.9))
    ax.set(xlim=XLIM, ylim=YLIM, aspect="equal")
    ax.tick_params(labelsize=8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    lib = bind(parser.parse_args().library)
    header, rects, leaves = load("baseline")
    adjacent = lambda ls: sorted((r["id"], r["bounds"], r["certificate"]["node"], r["certificate"]["dropped"],
                                  round(r["certificate"]["depth"], 12)) for r in ls if r["sheet"] != "(+,+,+)")
    _, _, shallow_leaves = load("shallow")
    if adjacent(leaves) != adjacent(shallow_leaves):
        raise ValueError("The adjacent-sheet tilings of the two searches differ")
    keys = [key(rects[i]) for i in CASES]
    if len(set(keys)) != len(CASES) or {key(r) for r in leaves + shallow_leaves} != set(keys):
        raise ValueError("The representatives do not cover the contour cases one to one")
    resonance = re.search(r"E32=\(([^,]+),([^)]+)\)", (RESULTS / "shallow-2pp-stability.txt").read_text())
    res = complex(float(resonance[1]), float(resonance[2]))  # GeV

    models, size = {}, ct.c_size_t()
    for nodes in (16, 32):
        params = Params(**(header["params"] | {"mu_pv": float("nan"), "panel_nodes": nodes}))
        models[nodes] = ct.c_void_p()
        call(lib.xb_model_create, ct.byref(params), ct.byref(models[nodes]))
    try:
        info = Info()
        call(lib.xb_model_info, models[16], ct.byref(info))
        delta = [1e3 * info.threshold[s] for s in range(3)]
        mu = [1e3 * info.reduced_mass[s] for s in range(3)]
        m_pi = 1e3 * header["params"]["m_pi"]
        call(lib.xb_plan_size, models[32], ct.byref(size))
        runs = []
        for rid in CASES:
            r = rects[rid]
            cert, v, q = certify(lib, models[16], size.value, r["bounds"], sheet_of(r["sheet"]), S40)
            c = r["certificate"]
            if (list(cert.node) != c["node"] or list(cert.dropped) != c["dropped"]
                    or cert.n_path != c["n_path"] or cert.depth != c["depth"]):
                raise ValueError(f"{rid}: recertified contour differs from the archived one")
            runs.append((rid, [1e3 * x for x in r["bounds"]], sheet_of(r["sheet"]), cert, v, q))
        local = [res.real - 1e-3, res.real + 1e-3, res.imag - 1e-3, res.imag + 1e-3]
        cert, v, q = certify(lib, models[32], size.value, local, (-1, -1, 1), MARGIN)
        runs.append(("margin", [1e3 * x for x in local], (-1, -1, 1), cert, v, q))
    finally:
        for m in models.values():
            lib.xb_model_destroy(m)

    fig = plt.figure(figsize=(16, 17.5))
    grid = fig.add_gridspec(4, 3, height_ratios=[0.8, 1, 1, 1], hspace=0.3, wspace=0.14,
                            left=0.05, right=0.99, top=0.935, bottom=0.07)
    ax = fig.add_subplot(grid[0, :])
    color = dict(zip(keys, CASE_COLORS))
    for r in leaves:
        b = [1e3 * x for x in r["bounds"]]
        ax.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fc=color[key(r)], ec="white", lw=0.5,
                               hatch="////" if any(r["certificate"]["dropped"]) else None))
    letters = "abcdefghi"
    for letter, (rid, b, *_), in zip(letters, runs):
        ls = "--" if rid == "margin" else "-"
        ax.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fill=False, ec="k", lw=1.3, ls=ls))
        ax.annotate(f"({letter})", ((b[0] + b[1]) / 2, b[3]), xytext=(0, 3), textcoords="offset points",
                    ha="center", va="bottom", fontsize=10, fontweight="bold")
    for d, (_, label, _) in zip(delta, CHANNELS):
        ax.axvline(d, color="k", ls=":", lw=1)
        ax.annotate(f"${label}$", (d, 5.9), xytext=(3, 0), textcoords="offset points", ha="left", va="top",
                    fontsize=10)
    ax.axhline(0, color="k", lw=0.6)
    for x, text in ((-46.032, r"$V_{PV\leftarrow PV}$ ($\pi$) l.h.c."), (-0.8946, r"$V_{VV\leftarrow VV}$ ($\pi$) l.h.c.")):
        ax.plot(x, 0, "v", color="crimson", ms=8, zorder=5)
        ax.annotate(text, (x, 0), xytext=(-4, 9), textcoords="offset points", ha="right", fontsize=8.5,
                    color="crimson")
    ax.plot(1e3 * res.real, 1e3 * res.imag, "*", ms=15, mfc="gold", mec="k", zorder=6)
    ax.annotate("shallow-fit resonance", (1e3 * res.real, 1e3 * res.imag), xytext=(10, -4),
                textcoords="offset points", fontsize=9)
    ax.text(-111, -10.7, "$(+,+,+)$ bound-state window\ncontinues to $-800$ MeV", fontsize=9, va="bottom")
    ax.text(-88, -11.9, "$(-,+,+)$", fontsize=10, va="bottom")
    ax.text(-43, -11.9, "$(-,-,+)$", fontsize=10, va="bottom")
    ax.set(xlim=(-112, 2), ylim=(-12.2, 6.2), xlabel=r"Re $E$ (MeV, from $2m_{B^*}$)", ylabel=r"Im $E$ (MeV)")
    ax.set_title("Search rectangles coloured by contour case; hatched: an optional near node dropped by (C4) or (C5)",
                 fontsize=11)

    for i, (letter, (rid, b, sheet, cert, v, q)) in enumerate(zip(letters, runs)):
        a = fig.add_subplot(grid[1 + i // 3, i % 3])
        panel(a, letter, b, sheet, cert, v, q, delta, mu, m_pi)
        if i % 3 == 0:
            a.set_ylabel("Im $q$ (MeV)")
        if i >= 6:
            a.set_xlabel("Re $q$ (MeV)")
    handles = [Line2D([], [], color="k", lw=2, marker=".", ms=5, label="certified path and its nodes"),
               *[Patch(fc=c, alpha=0.45, label=f"$+k_{{{l}}}$ over the rectangle") for _, l, c in CHANNELS],
               Line2D([], [], ls="none", marker="*", ms=11, mfc="0.6", mec="k", label="on-shell node (centre $E$)"),
               Line2D([], [], ls="none", marker="o", ms=7, mfc="white", mec="0.4", mew=1.5,
                      label="pole without node"),
               Line2D([], [], ls="none", marker="x", ms=7, mew=1.8, color="0.3", label=r"$k_F\pm i m_\pi$"),
               Line2D([], [], ls="none", marker="^", ms=6, mfc="0.6", mec="k",
                      label=r"three-body points of $V(k_F,q)$"),
               Line2D([], [], color="0.55", ls="--", lw=0.8, label=r"$\pm p'\pm i m_\pi$, $p'$ on the path"),
               Line2D([], [], ls="none", marker=".", ms=5, color=TB_COLOR,
                      label=r"three-body points, $p'$ on the path")]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=9.5, frameon=False)
    fig.suptitle(r"$2^{++}$ pole searches: integration contours in the loop-momentum plane and nearby singularities"
                 "\nfaint markers and fills: $-k_\\alpha$. Panels (a)–(h) recertify the archived rectangles; "
                 "(i) is the second path of the resonance stability check", fontsize=13)
    for ext in ("png", "pdf"):
        fig.savefig(RESULTS / f"contour-cases.{ext}", dpi=150)


if __name__ == "__main__":
    main()

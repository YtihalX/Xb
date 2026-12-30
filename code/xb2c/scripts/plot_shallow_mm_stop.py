# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Loop-momentum plane where the shallow-fit 2++ (-,-,+) track of
checks/shallow_hqss_partner_limit.py stopped.

(a) The last tracked point: its search box recertified, the path and nodes read from the plan,
    with the kernel singular points in the conventions of plot_contour_cases.py.
(b) One step later (dx = -2e-5), the window above the B Bbar* node: k + i m_pi and the nearest
    three-body point of V(k, q) for every energy of the box the tracker builds there (dashed;
    no path certifies it) and of a box of half that size (solid; certified), with the certified
    path and the deepest path of slope 1. The library bounds (C4) and (C5) on 8 x 8 energy cells
    of a box; the cells of the tracker's box where those two paths fail are filled, at their
    k + i m_pi image for (C4) and at their three-body image for (C5). _s40_cells.c, compiled with
    the library's src/lse.c, reports the bounds per cell and must reproduce the library's verdicts.
(c) The node momentum k over the same boxes and the band where the on-shell pair (k, k) of
    B Bbar* (ordering B Bbar pi) has Re Z <= 0, beside the left-hand cut of V(k, k) on the
    negative imaginary axis. That bound does not depend on the path.
The TOPT offsets of notes/07-continued-lse/_s40geom.py are evaluated at the masses of x_hf.

    uv run --script code/xb2c/scripts/plot_shallow_mm_stop.py [libxb.so]
"""

import argparse
import ctypes as ct
import json
import math
import os
import subprocess
import sys
import tomllib
from pathlib import Path
from tempfile import TemporaryDirectory

import plot_contour_cases as pcc  # sets the Agg backend and the _s40geom path
import _s40geom as geom
from baseline_compact import Certificate, Cplx, Info, Params, Rect, Sheet, bind, call
import matplotlib
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "checks"))
from shallow_1pp_xb_weights import DATA  # noqa: E402
from shallow_hqss_partner_limit import MIN_STEP, Path_  # noqa: E402

RESULTS = HERE.parent / "results"
SHEET = (-1, -1, 1)
PV = 1  # B Bbar* among the thresholds (BB, BB*, B*B*)
ORANGE = pcc.CHANNELS[PV][2]
LHC = "crimson"
STYLE = {"tracker": dict(ls="--", alpha=0.18, lw=1.0), "half": dict(ls="-", alpha=0.55, lw=1.4)}
N_SUB = 8  # energy cells per box side in the certificate, n_sub of src/lse.c
FAIL = {"deep": dict(fc="crimson", ec="crimson", alpha=0.75, lw=0.5),
        "black": dict(fc="0.45", ec="none", alpha=0.35)}


class Trial(ct.Structure):
    """s40_trial of _s40_cells.c: a trial path of the library's certify_s40, its verdict on the box, and
    its bounds per energy cell c = i N_SUB + j (i along Re E, j along Im E), GeV. (C5) is the smaller
    of rows (node rows and columns along the path) and pairs (node-node pairs)."""
    _fields_ = [("vertex", Cplx * 5), ("margin", ct.c_double * 5), ("c4", ct.c_double * N_SUB ** 2),
                ("rows", ct.c_double * N_SUB ** 2), ("pairs", ct.c_double * N_SUB ** 2),
                ("n_vertex", ct.c_int32), ("failed", ct.c_int32)]

    def path(self):
        return np.array([complex(z.re, z.im) for z in self.vertex[:self.n_vertex]])

    def failures(self):
        """Per cell: 4 where (C4) fails, else 5 where (C5) fails, else 0."""
        c4, c5 = np.array(self.c4), np.minimum(np.array(self.rows), np.array(self.pairs))
        return np.where(c4 <= 0, 4, np.where(c5 <= 0, 5, 0))


def cells_dll(library, build):
    """_s40_cells.c compiled with the library's src/lse.c and linked to libxb.so."""
    shared = Path(build) / "s40_cells.so"
    subprocess.run([os.getenv("CC", "cc"), "-std=gnu2y", "-fPIC", "-O2", "-fcx-limited-range",
                    "-Wno-unknown-pragmas", "-Wall", "-Wextra", "-Werror", f"-I{HERE.parent / 'src'}",
                    f"-I{HERE.parent / 'include'}", "-shared", str(HERE / "_s40_cells.c"), str(library),
                    f"-Wl,-rpath,{library.parent}", "-o", str(shared)], check=True)
    dll = ct.CDLL(str(shared))
    dll.s40_cells_per_side.restype = ct.c_size_t
    if dll.s40_cells_per_side() != N_SUB:
        raise ValueError("n_sub of src/lse.c changed; update N_SUB")
    dll.s40_trials.argtypes = [ct.c_void_p, Rect, Sheet, ct.POINTER(Trial)]
    dll.s40_trials.restype = ct.c_size_t
    return dll


def agree(trials, cert, label):
    """The helper must reproduce the library's certificate of the box: the trial that certifies, or the
    real-path failure the library keeps when none does, and the per-cell minima of a certified path."""
    kept = trials[-1] if trials[-1].failed == 0 else trials[0]
    same = kept.failed == cert.failed and all(
        (math.isnan(x) and math.isnan(y)) or abs(x - y) <= 1e-12 for x, y in zip(kept.margin, cert.margin))
    if kept.failed == 0:
        c5 = min(min(kept.rows), min(kept.pairs))
        same = same and abs(min(kept.c4) - cert.margin[3]) <= 1e-12 and abs(c5 - cert.margin[4]) <= 1e-12
    if not same:
        raise ValueError(f"{label}: _s40_cells.c does not reproduce the library's certificate")
    print(f"PASS {label}: _s40_cells.c reproduces the library's verdict (failed={cert.failed}) and margins")


def absolute(pt):
    """Absolute pole position of a track record, GeV."""
    return complex(pt["M_MeV"], -pt["Gamma_MeV"] / 2) / 1e3


def search_box(path, a, b, x, scale=1.0):
    """The tracker's box at x (sheet_track in shallow_hqss_partner_limit.py): seed extrapolated
    linearly from the records a and b, half-width min(1.5 MeV, max(0.02 MeV, 0.4 |Im seed|)),
    clipped at the real axis. GeV from 2 m_B*(x); scale shrinks the half-width."""
    m = absolute(a) + (absolute(a) - absolute(b)) * (x - a["x"]) / (a["x"] - b["x"])
    seed = m - path.origin(x, 2)
    r = scale * min(0.0015, max(2e-5, 0.4 * abs(seed.imag)))
    return [seed.real - r, seed.real + r, seed.imag - r, min(0.0, seed.imag + r)]


def set_geometry(mb, mv, m_pi):
    """Point _s40geom's channels and TOPT orderings at the masses of x_hf (MeV, from 2 m_B*)."""
    dm = mv - mb
    geom.mB, geom.mV, geom.DM = mb, mv, dm
    geom.CH = (("VV", 0.0, mv / 2, 1), ("PV", -dm, mb * mv / (mb + mv), 5), ("PP", -2 * dm, mb / 2, 6))
    geom.ORD = {1: (-2 * dm, 1 / (2 * mb), 1 / (2 * mb)), 2: (0.0, 1 / (2 * mv), 1 / (2 * mv)),
                3: (-dm, 1 / (2 * mv), 1 / (2 * mb)), 4: (-dm, 1 / (2 * mb), 1 / (2 * mv))}
    geom.MPHI["pi"] = m_pi
    geom.E3 = m_pi + geom.ORD[1][0]


class Model:
    """xb2c model at x_hf: thresholds and reduced masses in MeV from 2 m_B*(x)."""

    def __init__(self, lib, p2, path, x):
        self.lib, self.x = lib, x
        changes = path.changes(x, 2)
        p = Params(**({k: getattr(p2, k) for k, _ in Params._fields_} | changes))
        self.handle = ct.c_void_p()
        call(lib.xb_model_create, ct.byref(p), ct.byref(self.handle))
        info, size = Info(), ct.c_size_t()
        call(lib.xb_model_info, self.handle, ct.byref(info))
        call(lib.xb_plan_size, self.handle, ct.byref(size))
        self.size = size.value
        self.delta = [1e3 * info.threshold[s] for s in range(3)]
        self.mu = [1e3 * info.reduced_mass[s] for s in range(3)]
        self.mb, self.mv = 1e3 * changes["m_B"], 1e3 * changes["m_Bstar"]

    def status(self, bounds):
        cert = Certificate()
        call(self.lib.xb_certify, self.handle, Rect(*bounds), Sheet(*SHEET), pcc.S40,
             ct.create_string_buffer(self.size), ct.byref(cert))
        return cert

    def trials(self, dll, bounds):
        """The library's trial paths on the box, in its order, with their bounds per energy cell."""
        out = (Trial * 9)()
        return out[:dll.s40_trials(self.handle, Rect(*bounds), Sheet(*SHEET), out)]

    def close(self):
        self.lib.xb_model_destroy(self.handle)


def fixed_pair_re_z(k, delta, mu):
    """Re Z = Re(s_+ + nu) of the on-shell pair (k, k) of B Bbar*, ordering 1 (B Bbar pi), pion,
    with E = delta + k^2/(2 mu) on the node's own shell. MeV."""
    t, h, a = geom.ORD[1]
    k = np.asarray(k, complex)
    e = delta + k * k / (2 * mu)
    return (np.sqrt(geom.MPHI["pi"] ** 2 + 4 * k * k) + t + (h + a) * k * k - e).real


def up_points(E, k):
    """k + i m_pi and the nearest genuine three-body point of V(k, q) (pion, B Bbar* orderings)."""
    ex = k + 1j * geom.MPHI["pi"]
    tb = np.full(E.shape, np.nan + 0j)
    for i, (e, kk) in enumerate(zip(E, k)):
        z = geom.three_body_all(np.array([kk]), e, mesons=("pi",), betas=geom.ONSHELL_BETAS["PV"])
        if z.size:
            j = np.argmin(np.abs(z - ex[i]))
            if abs(z[j] - ex[i]) < 20:
                tb[i] = z[j]
    return ex, tb


def cell_images(bounds, delta, mu, n=6):
    """k + i m_pi and the three-body point over the edge of every energy cell of a box (MeV), indexed
    c = i N_SUB + j like Trial."""
    re, im = np.linspace(*bounds[:2], N_SUB + 1), np.linspace(*bounds[2:], N_SUB + 1)
    out = []
    for i in range(N_SUB):
        for j in range(N_SUB):
            E = pcc.boundary([re[i], re[i + 1], im[j], im[j + 1]], n)
            out.append(up_points(E, pcc.momenta(E, delta, mu, -1)))
    return out


def images(bounds, delta, mu, n=200):
    """k_BB* over the edge of a box (MeV) and its window-top points; the same at the centre."""
    E = pcc.boundary(bounds, n)
    k = pcc.momenta(E, delta, mu, -1)
    ex, tb = up_points(E, k)
    Ec = complex((bounds[0] + bounds[1]) / 2, (bounds[2] + bounds[3]) / 2)
    kc = complex(pcc.momenta(Ec, delta, mu, -1))
    exc, tbc = up_points(np.array([Ec]), np.array([kc]))
    return dict(k=k, ex=ex, tb=tb, kc=kc, exc=complex(exc[0]), tbc=complex(tbc[0]), r=(bounds[1] - bounds[0]) / 2)


def closed(ax, z, **kw):
    ax.plot(np.append(z.real, z.real[:1]), np.append(z.imag, z.imag[:1]), **kw)


def track_momenta(path, pts):
    """k_BB* of every (-,-,+) record at its own x_hf, Im k <= 0 (MeV)."""
    out = []
    for p in pts:
        c = path.changes(p["x"], 2)
        mb, mv = 1e3 * c["m_B"], 1e3 * c["m_Bstar"]
        k = np.sqrt(2 * mb * mv / (mb + mv) * (complex(p["M_MeV"], -p["Gamma_MeV"] / 2) - mb - mv))
        out.append(-k if k.imag > 0 else k)
    return np.array(out)


def window(ax, img, v, cert, x, cells, fails, worst):
    """Panel (b): the window above the B Bbar* node, where the path must pass below, with the energy
    cells of the tracker's box where the deepest path ("deep") and the certified one ("black") fail;
    worst is the deepest path's lowest (C5) cell and its bound (GeV)."""
    ax.axhline(0, color="0.8", lw=0.6, zorder=0)
    for name in ("black", "deep"):
        for (ex, tb), cond in zip(cells, fails[name]):
            if cond:
                z = ex if cond == 4 else tb
                ax.fill(z.real, z.imag, zorder=2, **FAIL[name])
    for name in ("tracker", "half"):
        s = STYLE[name]
        closed(ax, img[name]["ex"], color="0.25", ls=s["ls"], lw=s["lw"], zorder=3)
        closed(ax, img[name]["tb"], color=pcc.TB_COLOR, ls=s["ls"], lw=s["lw"], zorder=3)
    c = img["half"]
    ax.plot(c["exc"].real, c["exc"].imag, "x", color=ORANGE, ms=8, mew=2, zorder=6)
    ax.plot(c["tbc"].real, c["tbc"].imag, "^", color=ORANGE, mec="k", mew=0.5, ms=7, zorder=6)
    ax.plot([c["kc"].real] * 2, [c["tbc"].imag, -40], ":", color=ORANGE, lw=1, zorder=3)
    ax.annotate(f"down to $k_{{B\\bar B^*}}={c['kc'].real:.2f}{c['kc'].imag:+.2f}i$", (c["kc"].real, -28),
                xytext=(-4, 0), textcoords="offset points", fontsize=8, color=ORANGE, va="center", ha="right")
    deep = c["kc"].real
    ax.plot([0, deep, 4000], [0, -deep, 0], color="0.3", ls="-.", lw=1.3, zorder=4)
    ax.annotate(f"deepest slope-1 path, $H={deep:.2f}$ MeV", (51.5, -deep), xytext=(0, -4),
                textcoords="offset points", fontsize=8, color="0.3", va="top", ha="right")
    ax.plot(v.real, v.imag, "k-", lw=2, zorder=5)
    ax.annotate(f"certified path, $H={1e3 * cert.depth:.2f}$ MeV", (51.5, -1e3 * cert.depth),
                xytext=(0, -4), textcoords="offset points", fontsize=8, ha="right", va="top")
    count = {name: (int(np.sum(f == 4)), int(np.sum(f == 5))) for name, f in fails.items()}
    cell, bound = worst
    z = cells[cell][1]
    ax.annotate(f"(C5) bound\n{1e3 * bound:+.3f} MeV".replace("-", "\N{MINUS SIGN}"), (z.real.mean(), z.imag.mean()),
                xytext=(1.5, -16.5),
                textcoords="data", fontsize=7.5, color="crimson", va="top",
                arrowprops=dict(arrowstyle="->", color="crimson", lw=0.8))
    ax.text(0.02, 0.97,
            f"dashed: the tracker's box, half-width {img['tracker']['r']:.3f} MeV: no path certifies;\n"
            f"  of its {N_SUB ** 2} energy cells, the deepest path fails (C5) in {count['deep'][1]} (red),\n"
            f"  the certified path (C4) in {count['black'][0]} and (C5) in {count['black'][1]} more (grey)\n"
            f"solid: half-width {c['r']:.3f} MeV: certified, (C4) {1e3 * cert.margin[3]:+.1f} MeV, "
            f"(C5) {1e3 * cert.margin[4]:+.1f} MeV",
            transform=ax.transAxes, ha="left", va="top", fontsize=7.5, bbox=dict(fc="white", ec="0.8", alpha=0.9))
    ax.set(xlim=(-2, 52), ylim=(-30, 22), aspect="equal", xlabel="Re $q$ (MeV)", ylabel="Im $q$ (MeV)")
    ax.set_title(f"(b) $x_{{\\rm hf}}={x:.5f}$, one step later: the window above $k_{{B\\bar B^*}}$", fontsize=10)
    ax.tick_params(labelsize=8)


def node(ax, img, ks, delta, mu, x):
    """Panel (c): the node momentum over the boxes and the path-independent (C5) band."""
    xs, ys = np.linspace(-22, 48, 701), np.linspace(-166, -55, 1111)
    kk = xs[None, :] + 1j * ys[:, None]
    rz = fixed_pair_re_z(kk, delta, mu)
    matplotlib.rcParams["hatch.color"] = LHC
    ax.contourf(xs, ys, rz, levels=[rz.min() - 1, 0], colors="none", hatches=["////"], zorder=1)
    ax.contour(xs, ys, rz, levels=[0], colors=LHC, linewidths=0.9, zorder=2)
    kappa = np.sqrt(geom.MPHI["pi"] ** 2 - geom.DM ** 2) / 2
    ax.plot([0, 0], [-kappa, -166], color=LHC, lw=2.2, zorder=3)
    ax.plot(0, -kappa, "v", color=LHC, ms=7, zorder=4)
    ax.annotate(f"left-hand cut of $V(k,k)$\nfrom $k=-i\\,{kappa:.1f}$ MeV", (0, -kappa), xytext=(4, -57),
                textcoords="data", fontsize=8, color=LHC, va="top",
                arrowprops=dict(arrowstyle="-", color=LHC, lw=0.6))
    ax.annotate(r"Re $Z\leq0$ at $(k,k)$:" "\nno path helps", (6, -92), xytext=(12, -78),
                textcoords="data", fontsize=8, color=LHC, va="top",
                arrowprops=dict(arrowstyle="-", color=LHC, lw=0.6))
    for name in ("tracker", "half"):
        s, z = STYLE[name], img[name]["k"]
        ax.fill(z.real, z.imag, color=ORANGE, alpha=s["alpha"], lw=0, zorder=2)
        closed(ax, z, color=ORANGE, ls=s["ls"], lw=s["lw"], zorder=3)
    kc = img["half"]["kc"]
    ax.plot(kc.real, kc.imag, "*", ms=12, mfc=ORANGE, mec="k", mew=0.6, zorder=6)
    inside = (ks.real > -22) & (ks.real < 48) & (ks.imag > -166) & (ks.imag < -55)
    ax.plot(ks.real[inside], ks.imag[inside], "o", ms=3, color=ORANGE, mec="k", mew=0.3, zorder=4)
    least = {name: fixed_pair_re_z(img[name]["k"], delta, mu).min() for name in ("tracker", "half")}
    ax.text(0.98, 0.015, "smallest Re $Z$ of $(k,k)$:\n"
            f"tracker's box {least['tracker']:+.1f} MeV\nhalf-size box {least['half']:+.1f} MeV",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.5, bbox=dict(fc="white", ec="0.8", alpha=0.9))
    ax.set(xlim=(-22, 48), ylim=(-166, -55), aspect="equal", xlabel="Re $k$ (MeV)", ylabel="Im $k$ (MeV)")
    ax.set_title(f"(c) $x_{{\\rm hf}}={x:.5f}$: on-shell $k_{{B\\bar B^*}}$ over the boxes", fontsize=10)
    ax.tick_params(labelsize=8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=HERE.parent / "zig-out/lib/libxb.so")
    library = parser.parse_args().library.resolve()
    lib = bind(library)
    ref = json.loads((RESULTS / "g-trajectories-shallow-2pp.json").read_text())
    p2 = Params(**(ref["params"] | {"mu_pv": float("nan")}))
    with (DATA / "central.toml").open("rb") as f:
        path = Path_(p2, tomllib.load(f)["parameters"]["muPV"])
    track = json.loads((RESULTS / "shallow-hqss-partner-limit.json").read_text())["sheets"]["(-,-,+)"]
    pts, limit = track["points"], track["limit"]
    a, b, c = pts[-1], pts[-2], pts[-3]
    if limit is None or limit["x"] != a["x"]:
        raise ValueError("the (-,-,+) track has no limit at its last record")
    m_pi = 1e3 * p2.m_pi
    ks = track_momenta(path, pts)

    fig = plt.figure(figsize=(13, 10.5))
    grid = fig.add_gridspec(2, 2, width_ratios=[1.3, 1], height_ratios=[1, 1], hspace=0.2, wspace=0.12,
                            left=0.06, right=0.99, top=0.92, bottom=0.16)
    ax, bx, cx = fig.add_subplot(grid[:, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, 1])

    build = TemporaryDirectory()
    dll = cells_dll(library, build.name)
    last = Model(lib, p2, path, a["x"])
    try:
        bounds = search_box(path, b, c, a["x"])
        cert, v, q = pcc.certify(lib, last.handle, last.size, bounds, SHEET, pcc.S40)
        agree(last.trials(dll, bounds), cert, f"x={a['x']:.5f}, tracker's box")
        set_geometry(last.mb, last.mv, m_pi)
        print(f"last record x={a['x']:.8f}: certified, H={1e3 * cert.depth:.3f} MeV, "
              f"margins(MeV)={[round(1e3 * z, 4) for z in cert.margin]}")
        pcc.XLIM, pcc.YLIM = (-130, 420), (-390, 390)
        pcc.panel(ax, "a", [1e3 * z for z in bounds], SHEET, cert, v, q, last.delta, last.mu, m_pi)
    finally:
        last.close()
    ax.plot(ks.real, ks.imag, "-", color=ORANGE, lw=0.8, alpha=0.8, zorder=3)
    ax.plot(ks.real, ks.imag, "o", ms=2.2, color=ORANGE, zorder=3)
    for k, x in ((ks[0], pts[0]["x"]), (ks[-1], a["x"])):
        ax.annotate(f"$x_{{\\rm hf}}={x:.3g}$", (k.real, k.imag), xytext=(6, -10), textcoords="offset points",
                    fontsize=8, color=ORANGE)
    ax.plot([0, 420], [0, -420], color="0.45", ls=(0, (1, 2)), lw=1, zorder=1)
    ax.text(262, -280, "slope 1: steepest leg of an S40 path", rotation=-45, color="0.35", fontsize=8,
            ha="center", va="center")
    ax.set_title(ax.get_title().replace("(a) ", f"(a) $x_{{\\rm hf}}={a['x']:.5f}$, last tracked point; "),
                 fontsize=10)
    ax.set(xlabel="Re $q$ (MeV)", ylabel="Im $q$ (MeV)")

    x_f = a["x"] - MIN_STEP
    step = Model(lib, p2, path, x_f)
    try:
        set_geometry(step.mb, step.mv, m_pi)
        boxes = {"tracker": search_box(path, a, b, x_f), "half": search_box(path, a, b, x_f, 0.5)}
        status = step.status(boxes["tracker"])
        if not status.failed:
            raise ValueError("the tracker's box one step later certifies; the track should not have stopped")
        trials = step.trials(dll, boxes["tracker"])
        agree(trials, status, f"x={x_f:.5f}, tracker's box")
        cert_half, v_half, _ = pcc.certify(lib, step.handle, step.size, boxes["half"], SHEET, pcc.S40)
        agree(step.trials(dll, boxes["half"]), cert_half, f"x={x_f:.5f}, half-size box")
        # The two paths drawn in (b): the deepest of slope 1 and the one certified for the half-size box.
        deep = next(t for t in trials if t.n_vertex == 3 and abs(t.vertex[1].re + t.vertex[1].im) <= 1e-15)
        black = next(t for t in trials if t.n_vertex == 3 and np.allclose(1e3 * t.path(), v_half, rtol=0, atol=1e-9))
        fails = {"deep": deep.failures(), "black": black.failures()}
        c5_deep = np.minimum(np.array(deep.rows), np.array(deep.pairs))
        worst = (int(np.argmin(c5_deep)), float(c5_deep.min()))
        for name, key, t in (("deepest", "deep", deep), ("certified", "black", black)):
            f = fails[key]
            print(f"  tracker box, {name} path {np.round(1e3 * t.path(), 3)}: failed={t.failed}; "
                  f"cells failing (C4) {int(np.sum(f == 4))}, (C5) {int(np.sum(f == 5))}")
            re = np.linspace(*boxes["tracker"][:2], N_SUB + 1) * 1e3
            im = np.linspace(*boxes["tracker"][2:], N_SUB + 1) * 1e3
            for cell in np.flatnonzero(f == 5):
                i, j = divmod(int(cell), N_SUB)
                print(f"    cell E in [{re[i]:.3f}, {re[i + 1]:.3f}] + i[{im[j]:.3f}, {im[j + 1]:.3f}] MeV: "
                      f"(C5) rows {1e3 * t.rows[cell]:+.4f}, pairs {1e3 * t.pairs[cell]:+.4f} MeV")
        print(f"x={x_f:.8f}: tracker box not certified; half box certified, H={1e3 * cert_half.depth:.3f} MeV, "
              f"margins(MeV)={[round(1e3 * z, 4) for z in cert_half.margin]}")
        img = {name: images([1e3 * z for z in bnd], step.delta[PV], step.mu[PV]) for name, bnd in boxes.items()}
        for name, i in img.items():
            rz = fixed_pair_re_z(i["k"], step.delta[PV], step.mu[PV])
            print(f"  {name} box: min Re Z of the on-shell pair (k,k) on its edge = {rz.min():+.3f} MeV")
        cells = cell_images([1e3 * z for z in boxes["tracker"]], step.delta[PV], step.mu[PV])
        window(bx, img, v_half, cert_half, x_f, cells, fails, worst)
        node(cx, img, ks, step.delta[PV], step.mu[PV], x_f)
    finally:
        step.close()

    handles = [Line2D([], [], color="k", lw=2, marker=".", ms=5, label="certified path and its nodes"),
               *[Patch(fc=col, alpha=0.45, label=f"$+k_{{{lab}}}$ over the box") for _, lab, col in pcc.CHANNELS],
               Line2D([], [], ls="none", marker="*", ms=11, mfc="0.6", mec="k", label="on-shell node (centre $E$)"),
               Line2D([], [], ls="none", marker="o", ms=7, mfc="white", mec="0.4", mew=1.5,
                      label="pole without node"),
               Line2D([], [], ls="none", marker="x", ms=7, mew=1.8, color="0.3", label=r"$k_F\pm i m_\pi$"),
               Line2D([], [], ls="none", marker="^", ms=6, mfc="0.6", mec="k",
                      label=r"three-body points of $V(k_F,q)$"),
               Line2D([], [], color="0.55", ls="--", lw=0.8, label=r"$\pm p'\pm i m_\pi$, $p'$ on the path"),
               Line2D([], [], ls="none", marker=".", ms=5, color=pcc.TB_COLOR,
                      label=r"three-body points, $p'$ on the path"),
               Line2D([], [], color=ORANGE, lw=0.8, marker="o", ms=3,
                      label=r"$k_{B\bar B^*}$ along the track, $x_{\rm hf}=1\to$ stop"),
               Line2D([], [], color="0.25", lw=1.2, label=r"(b) $k_{B\bar B^*}+i m_\pi$ over a box"),
               Line2D([], [], color=pcc.TB_COLOR, lw=1.2, label=r"(b) the three-body point over a box"),
               Patch(fc="white", ec=LHC, hatch="////", label=r"(c) Re $Z\leq0$ at the on-shell pair $(k,k)$"),
               Patch(**FAIL["deep"],
                     label="(b) energy cells where the deepest path fails (C5), at their three-body image"),
               Patch(**FAIL["black"],
                     label=r"(b) cells where the certified path fails: (C4) at $k+im_\pi$, (C5) at three-body image")]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=9, frameon=False)
    fig.suptitle(r"Shallow fit, $2^{++}$ $(-,-,+)$ pole where its track stopped: loop-momentum plane"
                 "  (faint markers and fills: $-k_\\alpha$)", fontsize=12)
    for ext in ("png", "pdf"):
        fig.savefig(RESULTS / f"shallow-mm-stop-contour.{ext}", dpi=150)


if __name__ == "__main__":
    main()

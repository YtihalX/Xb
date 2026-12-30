# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Shallow X_b and the 2++ resonance continued to the strict HQSS limit.

    uv run --script checks/shallow_hqss_partner_limit.py [libxb.so] [--workers 32] [--plot-only]

Path (GLOSSARY, "Strict HQSS limit"; notes/08): m_B* - m_B = x Delta m_phys at fixed
mbar = (m_B + 3 m_B*)/4 in every threshold, reduced mass and TOPT offset, from x = 1 to x = 0,
with g = g_lat, the shallow C and V0, Lambda = 4 GeV and N = 4 unchanged; the bare chi_b2
masses equal the bare chi_b1 masses throughout (Decisions). The 1++ PV reduced mass is the
fit's muPV at x = 1 and mbar/2 at x = 0: mu(x) = m_B m_B*/(m_B + m_B*) + x (muPV - mu(1)).

1. 1++ X_b on the real path at x = 0, 0.1, ..., 1, with the projector (epsilon = 10 GeV,
   shallow.toml) built at each x from the unprojected spurious pole, and without it.
2. 2++ (-,-,+) resonance and its (-,+,+) twin, unprojected, by xb_refine on certified S40 paths
   from x = 1 downward, trying several steps at once and keeping the longest that converges.
   A rectangle that fails the certificate is halved, up to HALVINGS times, before the step is
   shortened. Below B Bbar* the (-,-,+) pole keeps its B Bbar* node. The twin's B Bbar*
   channel is unflipped and its rectangle stays below that threshold, so it needs no node
   there. The twin is followed until it is 0.02 MeV above B Bbar.
3. 2++ bound state on the real path at x = 0, 0.05, ..., 0.3, then its B Bbar crossing x_c, the
   sign change of the full determinant just below B Bbar, with and without the projector built
   from the 2++ spurious pole at each x.
The real-path windows hold one root each: the spurious pole 430-550 MeV and the state within
20 MeV below the lowest threshold.
Checks: x = 1 reproduces the archived poles. At x = 0 the rotated (1,1) momentum matrices and
sources of the two sectors agree; the spurious poles, the states and their weights coincide;
every (s_H, j_l) row outside (1,1) vanishes; xb_refine (the C assembly, not the Python matrix)
reproduces the unprojected states. Doubled nodes repeat the x = 0 states and selected S40
points. The twin's Re(E - E_BB), extrapolated, vanishes at the bound-side x_c.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from dataclasses import dataclass
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from baseline_2pp_projection import (POS_TOL, RESULTS, WEIGHT_TOL, Cplx, Deep, Grid, Params, Rect, XB2C,
                                     bind, bridge, call, check, model)
from baseline_compact import Root
from hqss_2pp import TOLERANCE
from shallow_1pp_xb_weights import DATA, LAYOUT as LAYOUT_1PP, full, root
from shallow_2pp_c_trajectory import LocalFailure, Uncertified, plan_at
from shallow_2pp_resonance_weights import Pole, layout_2pp
import numpy as np
from scipy.optimize import brentq

STEM = RESULTS / "shallow-hqss-partner-limit"
X_XB = np.round(np.linspace(1.0, 0.0, 11), 10)
X_UP = np.round(np.arange(0.0, 0.3 + 1e-9, 0.05), 10)
SPURIOUS = (-0.55, -0.43)  # GeV from the origin; the 2P levels stay above, 1P below
STATE = 0.020  # GeV below the lowest threshold searched for the X_b and the 2++ state
SHEETS = {"(-,-,+)": (-1, -1, 1), "(-,+,+)": (-1, 1, 1)}
# (-,+,+) zero at the shallow C and physical masses, the end of the forward C-trajectory
# (shallow-2pp-c-trajectory.json); the (-,-,+) start is the archived resonance.
TWIN_START = complex(-34.8139559, -5.24549657) / 1e3
SPECULATE = (2, 1, 0.5, 0.25, 0.125, 0.0625)  # trial steps at once, in units of the current step
MAX_STEP, MIN_STEP = 0.025, 2e-5
HALVINGS = 4  # a rectangle that fails the certificate is halved up to this many times
MAX_JUMP = 0.004  # GeV of pole motion per step
STOP_BB = 0.00002  # GeV: end the twin this far above B Bbar
CAP_BELOW = 0.0005  # GeV: below B Bbar* by more than this, keep the twin's rectangle under that threshold
BELOW = 1e-10  # GeV below B Bbar for the crossing determinant
EPS = None  # projector strength from shallow.toml, set in main()
M_PI = None


class Path_:
    """The x_hf family of masses."""

    def __init__(self, p, mu_fit):
        self.mbar = (p.m_B + 3 * p.m_Bstar) / 4
        self.dm = p.m_Bstar - p.m_B
        self.mu_offset = mu_fit - p.m_B * p.m_Bstar / (p.m_B + p.m_Bstar)

    def changes(self, x, sector):
        mb, mbs = self.mbar - 0.75 * x * self.dm, self.mbar + 0.25 * x * self.dm
        out = dict(m_B=mb, m_Bstar=mbs)
        if sector == 1:
            out["mu_pv"] = mb * mbs / (mb + mbs) + x * self.mu_offset
        return out

    def origin(self, x, sector):
        """Energy origin of the model: 2 m_B* in 2++, m_B + m_B* in 1++."""
        return 2 * self.mbar + (0.5 if sector == 2 else -0.5) * x * self.dm

    def thresholds(self, x):
        return tuple(2 * self.mbar + c * x * self.dm for c in (-1.5, -0.5, 0.5))

    def lhc_pv(self, x):
        """B Bbar* one-pion-exchange left-hand branch point, k^2 = -(m_pi^2 - Delta^2)/4, absolute."""
        mb, mbs = self.mbar - 0.75 * x * self.dm, self.mbar + 0.25 * x * self.dm
        mu = mb * mbs / (mb + mbs)
        return mb + mbs - (M_PI**2 - (x * self.dm)**2) / (8 * mu)


def window_root(f, lo, hi, pool, n):
    """The single sign change of f in [lo, hi]; None if there is none."""
    try:
        return root(f, lo, hi, pool, n)
    except ValueError as exc:
        if "found 0" in str(exc):
            return None
        raise


# Real-path states (1++ X_b, 2++ bound state) ----------------------------------------------

def states(lib, dll, p, path, sector, x, pool, *, seeds=None, panel_nodes=None, weights=False):
    """Unprojected spurious pole, and the projected and unprojected state below the lowest
    threshold, relative to the origin. With seeds (doubled-node repeats), narrow windows."""
    g = p.g
    changes = path.changes(x, sector) | ({"panel_nodes": panel_nodes} if panel_nodes else {})
    with model(lib, p, **changes) as (handle, q):
        grid = Grid(lib, dll, handle, q, (-0.65, 0.0))
        bb = grid.bb

        def unproj(z):
            return full(grid, g, 0, None, None, z)

        if seeds is None:
            es = root(unproj, *SPURIOUS, pool, 25)
        else:
            es = root(unproj, seeds[0] - 0.001, seeds[0] + 0.001, pool, 8)
        deep = Deep(grid, (es - 0.001, es + 0.001), pool)
        deep.verify(g)
        v = deep.wave(g)[1]

        def proj(z):
            return full(grid, g, EPS, deep, v, z)

        out = {"x": float(x), "origin": path.origin(x, sector), "spurious": es}
        for key, f, s in (("proj", proj, None if seeds is None else seeds[1]),
                          ("unproj", unproj, None if seeds is None else seeds[2])):
            if seeds is None:
                out[key] = window_root(f, bb - STATE, bb - 1e-7, pool, 41)
            else:
                out[key] = root(f, s - 2e-4, min(s + 2e-4, bb - 1e-7), pool, 8)
        if weights:
            e = out["proj"]
            h = min(1e-5, 0.01 * abs(e - bb))
            layout = LAYOUT_1PP if sector == 1 else layout_2pp()
            out["weights"] = Pole(grid, deep, g, EPS, e, layout, f"sector {sector} at x={x:g}").weights(
                pool, (h, h / 2), slopes=False)
    shown = []
    for k in ("proj", "unproj"):
        e = out[k]
        shown.append(f"{k} unbound" if e is None else
                     f"{k} M={1e3 * (out['origin'] + e):.6f} MeV ({1e3 * (e - bb):+.6f} from the lowest threshold)")
    tag = "1++ X_b" if sector == 1 else "2++ state"
    print(f"INFO {tag} x={x:.3f}: {'; '.join(shown)}; spurious M={1e3 * (out['origin'] + es):.5f} MeV", flush=True)
    return out


def crossing_det(lib, dll, p2, path, x, pool, spurious_seed, eps, ref):
    """Full determinant just below B Bbar, scaled by exp(-ref); its sign change in x is x_c.
    With ref None, return the log modulus that sets the scale."""
    g = p2.g
    with model(lib, p2, **path.changes(x, 2)) as (handle, q):
        grid = Grid(lib, dll, handle, q, (-0.65, 0.0))
        z = grid.bb - BELOW
        if eps:
            es = root(lambda e: full(grid, g, 0, None, None, e), spurious_seed - 0.001, spurious_seed + 0.001,
                      pool, 8)
            deep = Deep(grid, (es - 0.001, es + 0.001), pool)
            s, ld = full(grid, g, eps, deep, deep.wave(g)[1], z)
        else:
            s, ld = full(grid, g, 0, None, None, z)
    return s * np.exp(ld - ref) if ref is not None else ld


def crossing(lib, dll, p2, path, pool, rows, eps, key):
    """x_c between the last bound grid point and the next one."""
    i = max(i for i, r in enumerate(rows) if r[key] is not None)
    check(i + 1 < len(rows), f"{key}: the 2++ state is unbound before the end of the grid")
    lo, hi = rows[i]["x"], rows[i + 1]["x"]

    def f(x, ref):  # spurious seed: its absolute mass, linear in x between the grid points
        absolute = ((hi - x) * (rows[i]["origin"] + rows[i]["spurious"]) +
                    (x - lo) * (rows[i + 1]["origin"] + rows[i + 1]["spurious"])) / (hi - lo)
        return crossing_det(lib, dll, p2, path, x, pool, absolute - path.origin(x, 2), eps, ref)

    ref = f(lo, None)
    check(np.sign(f(lo, ref)) != np.sign(f(hi, ref)), f"{key}: one B Bbar crossing in x in [{lo:.2f}, {hi:.2f}]")
    xc = brentq(lambda x: f(x, ref), lo, hi, xtol=1e-8)
    print(f"INFO 2++ state ({key}) reaches B Bbar at x_c={xc:.9f}", flush=True)
    return xc


# 2++ adjacent-sheet poles on S40 ----------------------------------------------------------

@dataclass
class SheetPoint:
    x: float
    e: complex  # relative to 2 m_B*(x)
    depth: float
    nodes: tuple
    origin: float
    radius: float  # half-width of the certified rectangle
    slope: float  # largest slope of its path; above 1 on a steep trial (notes/07, S40(a))

    def record(self, path):
        m = self.origin + self.e.real
        return {"x": self.x, "M_MeV": 1e3 * m, "Gamma_MeV": -2e3 * self.e.imag,
                "M_minus_thresholds_MeV": [1e3 * (m - t) for t in path.thresholds(self.x)],
                "H_MeV": 1e3 * self.depth, "path_slope": self.slope, "on_shell_nodes": list(self.nodes),
                "box_half_width_MeV": 1e3 * self.radius}


def s40(lib, p2, path, sheet, x, seed, radius, cap=None, panels=None):
    hi = seed.real + radius if cap is None else min(seed.real + radius, cap)
    rect = Rect(seed.real - radius, hi, seed.imag - radius, min(0.0, seed.imag + radius))
    if seed.imag >= 0:
        raise LocalFailure("predictor reached the real axis")
    changes = path.changes(x, 2) | ({"panel_nodes": panels} if panels else {})
    with model(lib, p2, **changes) as (handle, _):
        ws = ct.c_void_p()
        call(lib.xb_ws_create, handle, ct.byref(ws))
        try:
            plan, cert = plan_at(lib, handle, rect, sheet, 1)
            r = Root()
            call(lib.xb_refine, handle, ws, plan, Cplx(seed.real, seed.imag), 1e-12, ct.byref(r))
        finally:
            lib.xb_ws_destroy(ws)
    z = complex(r.energy.re, r.energy.im)
    if not r.converged or abs(z - seed) >= radius:
        raise LocalFailure(f"no converged zero within {1e3*radius:.4g} MeV of {1e3*seed:.9g} MeV")
    return z, cert


def sheet_track(lib, p2, path, name, start, twin):
    sheet = SHEETS[name]
    z, cert = s40(lib, p2, path, sheet, 1.0, start, 0.002)
    pts = [SheetPoint(1.0, z, cert.depth, tuple(cert.node), path.origin(1.0, 2), 0.002, cert.slope)]

    def attempt(a, b, h):
        x = max(0.0, a.x - h)
        o = path.origin(x, 2)
        m = a.origin + a.e
        if b is not None:
            m += (m - (b.origin + b.e)) * (x - a.x) / (a.x - b.x)
        seed = m - o
        _, pv, _ = (t - o for t in path.thresholds(x))
        radius = min(0.0015, max(2e-5, 0.4 * abs(seed.imag)))
        cap = pv - 1e-5 if twin and seed.real < pv - CAP_BELOW else None
        try:
            for _ in range(HALVINGS):
                try:
                    z, cert = s40(lib, p2, path, sheet, x, seed, radius, cap)
                    break
                except Uncertified:
                    radius /= 2
            else:  # the last halving: its failure is reported
                z, cert = s40(lib, p2, path, sheet, x, seed, radius, cap)
            if abs(o + z - (a.origin + a.e)) > MAX_JUMP:
                raise LocalFailure("pole step too large")
        except (LocalFailure, RuntimeError) as exc:
            return h, None, str(exc)
        return h, SheetPoint(x, z, cert.depth, tuple(cert.node), o, radius, cert.slope), None

    step, limit = 0.05, None
    with ThreadPoolExecutor(len(SPECULATE)) as trials:
        while pts[-1].x > 0:
            a, b = pts[-1], (pts[-2] if len(pts) > 1 else None)
            hs = sorted({min(MAX_STEP, step * f, a.x) for f in SPECULATE if step * f >= MIN_STEP}, reverse=True)
            got = list(trials.map(lambda h: attempt(a, b, h), hs))
            ok = [g for g in got if g[1] is not None]
            if not ok:
                step = hs[-1] / 2 if hs else 0
                if step < MIN_STEP:
                    limit = {"x": a.x, "reason": got[-1][2] if got else "step below the floor"}
                    print(f"LIMIT {name} at x={a.x:.6f}: {limit['reason']}", flush=True)
                    break
                continue
            h, p, _ = max(ok, key=lambda g: g[0])
            pts.append(p)
            r = p.record(path)
            print(f"INFO {name} x={p.x:.6f}: M={r['M_MeV']:.5f}, Gamma={r['Gamma_MeV']:.5f} MeV; "
                  f"M-BB={r['M_minus_thresholds_MeV'][0]:+.4f}, M-BB*={r['M_minus_thresholds_MeV'][1]:+.4f} MeV",
                  flush=True)
            if twin and p.origin + p.e.real - path.thresholds(p.x)[0] < STOP_BB:
                break
            step = min(MAX_STEP, 1.5 * h)
    return pts, limit


def doubled_s40(lib, p2, path, name, point, twin):
    """Re-solve an S40 point with doubled panel nodes on a smaller rectangle."""
    sheet = SHEETS[name]
    bb, pv, _ = (t - point.origin for t in path.thresholds(point.x))
    cap = pv - 1e-5 if twin and point.e.real < pv - CAP_BELOW else None
    radius = min(1e-4, max(1e-6, 0.4 * abs(point.e.imag), 0.25 * abs(point.e.real - bb)))
    error = None
    for _ in range(4):
        try:
            z, _ = s40(lib, p2, path, sheet, point.x, point.e, radius, cap, panels=2 * p2.panel_nodes)
            break
        except LocalFailure as exc:
            error, radius = str(exc), radius / 4
    else:
        check(False, f"{name} x={point.x:.6f}: doubled S40 nodes: {error}")
    d = 1e3 * abs(z - point.e)
    check(d < POS_TOL, f"{name} x={point.x:.6f}: doubled S40 nodes move the pole by {d:.2g} MeV")
    return d


# Strict-HQSS identities ---------------------------------------------------------------------

def rotated(grid, u, e):
    nq, nch = len(grid.q), len(u)
    a = grid.matrix(e).reshape(nq, nch, nq, nch)
    return np.einsum("ai,piqj,bj->abpq", u, a, u, optimize=True)


def block_identity(lib, dll, p1, p2, path, e):
    """The rotated (1,1) problems of 1++ and 2++ at x = 0: momentum blocks and bare/contact
    sources, compared up to the sign convention of each row. Returns the largest relative
    differences of the matrix and of the sources."""
    out = {}
    for sector, p, u in ((1, p1, LAYOUT_1PP.u), (2, p2, layout_2pp().u)):
        with model(lib, p, **path.changes(0.0, sector)) as (handle, q):
            grid = Grid(lib, dll, handle, q, (-0.65, 0.0))
            nq = len(grid.q)
            src = np.einsum("ai,pij->apj", u, grid.columns.reshape(nq, len(u), -1))
            out[sector] = (rotated(grid, u, e)[:2, :2], src[:2])
    (a1, f1), (a2, f2) = out[1], out[2]
    s = np.sign(np.sum(f1[0] * f2[0]))  # relative sign of the (1,1)S rows
    d = s * np.sign(np.sum(a1[0, 1] * a2[0, 1]))  # and of the (1,1)D rows
    sign = np.array([s, d])
    a2 = sign[:, None, None, None] * a2 * sign[None, :, None, None]
    f2 = sign[:, None, None] * f2
    return np.max(abs(a1 - a2)) / np.max(abs(a1)), np.max(abs(f1 - f2)) / np.max(abs(f1))


def c_refine(lib, p, path, sector, e):
    """xb_refine on the physical sheet at x = 0 (the library's own assembly), unprojected,
    seeded 0.05 MeV away from the Python root so that it has to converge back to it."""
    rect = Rect(e - 2e-4, min(e + 2e-4, -1e-8), -1e-7, 1e-7)
    with model(lib, p, **path.changes(0.0, sector)) as (handle, _):
        ws = ct.c_void_p()
        call(lib.xb_ws_create, handle, ct.byref(ws))
        try:
            plan, _ = plan_at(lib, handle, rect, (1, 1, 1), 1)
            r = Root()
            call(lib.xb_refine, handle, ws, plan, Cplx(e - 5e-5, 0.0), 1e-12, ct.byref(r))
        finally:
            lib.xb_ws_destroy(ws)
    check(r.converged and abs(r.energy.im) < 1e-12, f"sector {sector}: xb_refine converged on the real axis")
    return r.energy.re


# Plot ---------------------------------------------------------------------------------------

def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.5, 7.2), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
    xs = np.linspace(0, 1, 101)
    mbar, dm = data["mbar_MeV"], data["dm_phys_MeV"]
    for c, lab, ls in ((-1.5, r"$B\bar B$", ":"), (-0.5, r"$B\bar B^*$", "--"), (0.5, r"$B^*\bar B^*$", "-.")):
        ax.plot(xs, 2 * mbar + c * xs * dm, color="0.45", ls=ls, lw=1, label=lab)
    xb = data["xb_1pp"]
    # Every curve is without the spurious-pole projector, as the resonance tracks are.
    ax.plot([r["x"] for r in xb], [r["M_unprojected_MeV"] for r in xb], color="C0", lw=2, marker="o", ms=3,
            label=r"$1^{++}$ $X_b$")
    for name, colour in (("(-,-,+)", "C3"), ("(-,+,+)", "C1")):
        pts = data["sheets"][name]["points"]
        ax.plot([p["x"] for p in pts], [p["M_MeV"] for p in pts], color=colour, lw=1.6,
                label=rf"$2^{{++}}$ {name}")
        bx.plot([p["x"] for p in pts], [p["Gamma_MeV"] for p in pts], color=colour, lw=1.6)
    xc = data["x_c"]["unproj"]
    pts = sorted([(r["x"], r["M_unprojected_MeV"]) for r in data["state_2pp"] if r["M_unprojected_MeV"] is not None]
                 + [(xc, 2 * mbar - 1.5 * xc * dm)])
    ax.plot(*zip(*pts), color="C2", lw=2, marker="o", ms=3, label=r"$2^{++}$ bound")
    ax.axvline(xc, color="C2", lw=0.6)
    # The x axis runs from 1 to 0: ha="left" extends towards smaller x.
    ax.text(xc - 0.01, 10597, r"$x<x_c$: bound below $B\bar B$", color="C2", fontsize=7, ha="left")
    lim = data["sheets"]["(-,-,+)"]["limit"]
    if lim:
        ax.axvline(lim["x"], color="C3", lw=0.6, ls=":")
        ax.text(lim["x"] + 0.01, 10597, "(-,-,+) followed to here", color="C3", fontsize=7, ha="right")
    ax.set_ylim(10596, 10632)
    ax.set_ylabel("Mass (MeV)")
    ax.legend(fontsize=7, ncol=2, loc="upper left")
    ax.set_title(r"Shallow fit continued to strict HQSS ($g_{\rm lat}$, $\Lambda=4$ GeV)")
    bx.set_xlabel(r"Hyperfine splitting $x_{\rm hf}=(m_{B^*}-m_B)/\Delta m_{\rm phys}$")
    bx.set_ylabel(r"$\Gamma$ (MeV)")
    bx.set_xlim(1, 0)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)


# Main ---------------------------------------------------------------------------------------

def main():
    global EPS, M_PI
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=32, help="total threads")
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.plot_only:
        plot(json.loads(STEM.with_suffix(".json").read_text()))
        return
    lib = bind(args.library.resolve())
    ref = json.loads((RESULTS / "g-trajectories-shallow-2pp.json").read_text())
    with (DATA / "shallow.toml").open("rb") as f:
        shallow = tomllib.load(f)
    with (DATA / "central.toml").open("rb") as f:
        mu_fit = tomllib.load(f)["parameters"]["muPV"]
    EPS = shallow["epsilon"]
    check(shallow["C"] == ref["params"]["contact"] and shallow["V0"] == ref["params"]["v0"],
          "the 2++ transfer uses the shallow.toml C and V0")
    p2 = Params(**(ref["params"] | {"mu_pv": float("nan")}))
    p1 = Params(**(ref["params"] | {"sector": 1, "mu_pv": mu_fit}))
    M_PI = p2.m_pi
    path = Path_(p2, mu_fit)
    xb_ref = json.loads((RESULTS / "shallow-1pp-xb-weights.json").read_text())
    res_start = complex(*json.loads((RESULTS / "shallow-2pp-c-trajectory.json").read_text())
                        ["backward"]["points"][0]["E_MeV"]) / 1e3
    # The two sheet tracks take 2 x len(SPECULATE) threads; the real-path samples take the rest.
    shared = max(8, args.workers - 2 * len(SPECULATE))

    with TemporaryDirectory() as build, ThreadPoolExecutor(shared) as pool, \
         ThreadPoolExecutor(2 + len(X_XB) + len(X_UP)) as outer:
        dll = bridge(args.library.resolve(), build)
        tracks = {name: outer.submit(sheet_track, lib, p2, path, name, start, name == "(-,+,+)")
                  for name, start in (("(-,-,+)", res_start), ("(-,+,+)", TWIN_START))}
        xb_jobs = [outer.submit(states, lib, dll, p1, path, 1, x, pool, weights=(x == 0)) for x in X_XB]
        up_jobs = [outer.submit(states, lib, dll, p2, path, 2, x, pool, weights=(x == 0)) for x in X_UP]
        xb = [j.result() for j in xb_jobs]
        up = [j.result() for j in up_jobs]
        for r in xb:
            check(r["proj"] is not None and r["unproj"] is not None, f"1++ x={r['x']:.1f}: one X_b in its window")
        d = abs(1e3 * (xb[0]["origin"] + xb[0]["proj"]) - xb_ref["M_MeV"])
        check(d < POS_TOL, f"x=1: X_b reproduces shallow-1pp-xb-weights.json within {d:.2g} MeV")
        xc = dict(zip(("proj", "unproj"), outer.map(lambda a: crossing(lib, dll, p2, path, pool, up, *a),
                                                     ((EPS, "proj"), (0, "unproj")))))
        xb0, p0 = xb[-1], up[0]
        for key in ("spurious", "proj", "unproj"):
            d = 1e3 * abs(p0[key] - xb0[key])  # both origins are 2 mbar at x = 0
            check(d < POS_TOL, f"x=0: 2++ and 1++ {key} states coincide, |dM|={d:.2g} MeV")
        w1, w2 = xb0["weights"], p0["weights"]
        pairs = [(w1["P_bb"], w2["P_bb"]), (w1["P_der"], w2["P_der"])] + \
                [(w1["P_hqss"][r], w2["P_hqss"][r]) for r in ("(1,1)S", "(1,1)D")]
        dw = max(abs(complex(*a) - complex(*b)) for a, b in pairs)
        check(dw < WEIGHT_TOL, f"x=0: P_bb, P_der and the (1,1) rows agree between 1++ and 2++ within {dw:.2g}")
        outside = max(abs(complex(*v)) for w in (w1, w2) for r, v in w["P_hqss"].items() if not r.startswith("(1,1)"))
        check(outside < WEIGHT_TOL, f"x=0: every (s_H,j_l) row outside (1,1) vanishes, max |P|={outside:.2g}")
        rel, src = block_identity(lib, dll, p1, p2, path, xb0["proj"])
        check(rel < TOLERANCE and src < TOLERANCE,
              f"x=0: rotated (1,1) momentum matrices of 1++ and 2++ agree to {rel:.2g} relative, "
              f"bare and contact sources to {src:.2g}")
        refined = list(outer.map(lambda a: c_refine(lib, *a), ((p1, path, 1, xb0["unproj"]), (p2, path, 2, p0["unproj"]))))
        for sector, e, mine in zip((1, 2), refined, (xb0["unproj"], p0["unproj"])):
            d = 1e3 * abs(e - mine)
            check(d < POS_TOL, f"x=0: xb_refine (sector {sector}) reproduces the unprojected state within {d:.2g} MeV")
        repeats = list(outer.map(
            lambda a: states(lib, dll, a[0], path, a[1], 0.0, pool, seeds=(a[2]["spurious"], a[2]["proj"], a[2]["unproj"]),
                             panel_nodes=2 * a[0].panel_nodes),
            ((p1, 1, xb0), (p2, 2, p0))))
        dn = max(1e3 * abs(r[k] - s[k]) for r, s in zip(repeats, (xb0, p0)) for k in ("proj", "unproj"))
        check(dn < POS_TOL, f"x=0: doubled nodes move the 1++ and 2++ states by at most {dn:.2g} MeV")
        sheets = {name: job.result() for name, job in tracks.items()}

        d0 = 1e3 * abs(sheets["(-,-,+)"][0][0].e - res_start)
        check(d0 < POS_TOL, f"x=1: (-,-,+) reproduces the archived resonance, |dE|={d0:.2g} MeV")
        d0 = 1e3 * abs(sheets["(-,+,+)"][0][0].e - TWIN_START)
        check(d0 < POS_TOL, f"x=1: (-,+,+) reproduces the C-trajectory endpoint, |dE|={d0:.2g} MeV")
        twin = sheets["(-,+,+)"][0]
        t = [(p.x, (p.origin + p.e.real) - path.thresholds(p.x)[0]) for p in twin[-3:]]
        (x2, y2), (x3, y3) = t[-2], t[-1]
        lin = x3 - y3 * (x3 - x2) / (y3 - y2)
        quad = np.roots(np.polyfit([a for a, _ in t], [b for _, b in t], 2))
        quad = float(quad[np.argmin(abs(quad - lin))].real)
        err = abs(quad - lin)
        # Floor: brentq's xtol on x_c and the two routes' pole positions (1e-8 MeV over 68 MeV per unit x).
        check(abs(lin - xc["unproj"]) < 3 * err + 1e-7,
              f"(-,+,+) twin: Re(E-E_BB) extrapolates to zero at x={lin:.8f} (quadratic {quad:.8f}); "
              f"bound-side x_c={xc['unproj']:.8f}")
        selected = []
        for name in SHEETS:
            pts = sheets[name][0]
            i_pv = min(range(len(pts)), key=lambda i: abs(pts[i].origin + pts[i].e.real - path.thresholds(pts[i].x)[1]))
            selected += [(name, pts[i]) for i in sorted({0, i_pv, len(pts) // 2, len(pts) - 1})]
        doubled = list(outer.map(lambda a: doubled_s40(lib, p2, path, a[0], a[1], a[0] == "(-,+,+)"), selected))

    # Distance between the two sheet copies where the (-,-,+) pole crosses B Bbar*.
    res, tw = sheets["(-,-,+)"][0], sheets["(-,+,+)"][0]
    i = min(range(len(res)), key=lambda i: abs(res[i].origin + res[i].e.real - path.thresholds(res[i].x)[1]))
    xs = np.array([p.x for p in tw])[::-1]
    ms = np.array([p.origin + p.e for p in tw])[::-1]
    twin_at = np.interp(res[i].x, xs, ms.real) + 1j * np.interp(res[i].x, xs, ms.imag)
    gap = {"x": res[i].x, "dM_MeV": 1e3 * (twin_at.real - (res[i].origin + res[i].e.real)),
           "dGamma_MeV": -2e3 * (twin_at.imag - res[i].e.imag)}
    print(f"INFO where (-,-,+) crosses B Bbar* (x={gap['x']:.5f}) the (-,+,+) twin differs by "
          f"dM={gap['dM_MeV']:+.4f}, dGamma={gap['dGamma_MeV']:+.4f} MeV", flush=True)
    lim = sheets["(-,-,+)"][1]
    if lim:
        last = res[-1]
        lim["lhc_branch_point_MeV"] = 1e3 * path.lhc_pv(last.x)
        lim["last_M_minus_lhc_MeV"] = 1e3 * (last.origin + last.e.real - path.lhc_pv(last.x))

    def mass(r, k):
        return None if r[k] is None else 1e3 * (r["origin"] + r[k])

    data = {
        "inputs": {"g_MeV": 1e3 * p2.g, "C_GeV^-2": p2.contact, "V0_GeV": p2.v0, "epsilon_GeV": EPS,
                   "cutoff_GeV": p2.cutoff, "n_bare": p2.n_bare, "panel_nodes": p2.panel_nodes,
                   "mu_PV_fit_GeV": mu_fit},
        "mbar_MeV": 1e3 * path.mbar, "dm_phys_MeV": 1e3 * path.dm,
        "xb_1pp": [{"x": r["x"], "M_MeV": mass(r, "proj"), "M_unprojected_MeV": mass(r, "unproj"),
                    "spurious_M_MeV": mass(r, "spurious"), "E_B_lowest_MeV": -1e3 * r["proj"],
                    **({"weights": r["weights"]} if "weights" in r else {})} for r in xb],
        "state_2pp": [{"x": r["x"], "M_MeV": mass(r, "proj"), "M_unprojected_MeV": mass(r, "unproj"),
                       "spurious_M_MeV": mass(r, "spurious"),
                       **({"weights": r["weights"]} if "weights" in r else {})} for r in up],
        "x_c": xc,
        "sheets": {name: {"points": [p.record(path) for p in pts], "limit": lim_}
                   for name, (pts, lim_) in sheets.items()},
        "twin_threshold_extrapolation": {"linear": lin, "quadratic": quad},
        "twin_gap_at_BBstar": gap,
        "checks": {"block_identity_relative": rel, "sources_relative": src, "x0_weights_max_diff": dw,
                   "x0_rows_outside_11_max": outside, "x0_doubled_nodes_max_dM_MeV": dn,
                   "doubled_s40_max_dE_MeV": max(doubled)},
    }
    STEM.with_suffix(".json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    plot(data)


if __name__ == "__main__":
    main()

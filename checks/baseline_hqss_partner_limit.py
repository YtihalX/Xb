# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Baseline X_b and 2++ bound levels continued to the strict HQSS limit (real axis).

    uv run --script checks/baseline_hqss_partner_limit.py [libxb.so] [--workers 32] [--plot-only]

Baseline-fit inputs: archived 4 GeV C and V0, g = g_lat, Lambda = 4 GeV, N = 4, physical
masses at x_hf = 1 (code/xb2c/results/g-trajectories-2pp.json) and muPV from central.toml.
The baseline rule keeps the deep spurious pole (no projector), so all real-axis states use
the full determinant without projection; weights are the Pole residue weights at epsilon = 0
(P_bb, P_der, (s_H, j_l) rows of hqss_2pp.py, same definitions as the shallow scripts).

Path (GLOSSARY, "Strict HQSS limit"; notes/08; checks/shallow_hqss_partner_limit.py):
m_B* - m_B = x Delta m_phys at fixed mbar = (m_B + 3 m_B*)/4 in every threshold, reduced
mass and TOPT offset, from x = 1 to x = 0, with g = g_lat, C, V0, Lambda and N unchanged.
The 1++ PV reduced mass has the shallow-script offset rule:
mu(x) = m_B m_B*/(m_B + m_B*) + x (muPV - mu(1)).

1. At x = 1 solve the 1++ X_b (archived 10513.276 MeV), the five 2++ physical bound levels
   (9893.348, 10255.858, 10520.980, 10547.722, 10548.497 MeV; the deep 9241.29 MeV pole is
   kept and not tracked), rotate both sectors to (s_H, j_l) rows and report weights.
2. Continue all six states from x = 1 to x = 0 on the real axis, tracking each root in a
   narrow predicted window (partitioned by the neighbouring predicted levels) and checking
   the normalized two-meson wave-function overlap with the previous point. Any state that
   reaches the lowest threshold stops there and its x_c is reported.
3. At x = 0 compare the 1++ X_b with the 2++ level degenerate with it: mass difference and
   every (s_H, j_l) row weight difference (union of the 1++ and 2++ rows).
Checks: x = 1 reproduces the archived masses; doubled panel nodes at x = 1 and x = 0 repeat
the X_b and its 2++ partner; every weight set sums to 1; the x = 0 partner comparison.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from baseline_2pp_projection import POS_TOL, RESULTS, WEIGHT_TOL, Grid, Params, XB2C, bind, bridge, check, model
from shallow_1pp_xb_weights import DATA, LAYOUT as LAYOUT_1PP
from shallow_2pp_resonance_weights import Pole, layout_2pp
from shallow_hqss_partner_limit import Path_
import numpy as np
from scipy.optimize import brentq

STEM = RESULTS / "baseline-hqss-partner-limit"
BOUND = (-0.80, 0.0)  # GeV relative to 2m_B* (2++) or m_B+m_B* (1++), includes 1P..near threshold
BELOW = 1e-10  # GeV below the lowest threshold for the crossing determinant
ROOT_XTOL = 1e-13  # GeV
MAX_SEARCH = 0.0015  # GeV (1.5 MeV) cap on the predicted search window
MIN_OVERLAP = 0.80  # normalized radial wave-function overlap
DX_MAX, DX_MIN = 0.10, 1e-5
# Labels in ascending archived g_lat mass order (baseline-2pp-compact.json).
NAMES_2PP = ("2pp_1P", "2pp_2P", "2pp_10520", "2pp_10547", "2pp_10548")
ROWS_2PP = ("(1,1)S", "(1,1)D", "(1,2)D", "(1,3)D", "(1,3)G", "(0,2)D")
ROWS_1PP = ("(1,1)S", "(1,1)D", "(1,2)D")


class SerialMap:
    def map(self, fn, seq):
        return [fn(x) for x in seq]


SERIAL = SerialMap()


class State:
    def __init__(self, name, sector, e_seed, mass_seed):
        self.name, self.sector, self.e_seed, self.mass_seed = name, sector, e_seed, mass_seed
        self.layout = LAYOUT_1PP if sector == 1 else layout_2pp()
        self.hist = []
        self.psis = []


def det_and_log(grid, g, z):
    """sign(det K) and log|det M / prod(free - z)| on the real path (no projector)."""
    y, ld, sign = grid.response(z, grid.columns)
    j = grid.columns.T @ y
    k = grid.block(z, g, 0, (j + j.T) / 2)
    return np.real(sign) * np.linalg.det(k), ld


def wave_at(grid, g, e, prev=None):
    """Normalized two-meson wave function at a full-determinant root.

    A contact/bare-coupled state has a singular secular block K (size n_bare+1) and
    psi = -M^-1 X s w. At strict HQSS a (1,3)/(0,2) state can decouple from the
    S-wave contact and bare sources: its root is det M = 0 with K nonsingular, so
    the null vector of M itself is the wave function (inverse iteration from prev).
    """
    y, ld, sign = grid.response(e, grid.columns)
    j = grid.columns.T @ y
    k = grid.block(e, g, 0, (j + j.T) / 2)
    u, sv, vh = np.linalg.svd(k)
    if sv[-1] < 1e-8 * sv[0]:
        w = vh[-1].conj()
        s = np.r_[np.full(grid.n_bare, g), 1.0]
        psi = -y @ (s * w)
        n = np.linalg.norm(psi)
        return psi / n, w, sv, k, "K"
    from scipy.linalg import eigh, lu_factor, lu_solve
    m = grid.matrix(e)
    scale = max(float(np.max(abs(m))), 1.0)
    lu, piv = lu_factor(m, check_finite=False)
    b = np.ones(len(m)) if prev is None else prev
    x = lu_solve((lu, piv), b, check_finite=False)
    x /= np.linalg.norm(x)
    x = lu_solve((lu, piv), x, check_finite=False)
    x /= np.linalg.norm(x)
    ratio = np.linalg.norm(m @ x) / scale
    if not np.isfinite(ratio) or ratio > 1e-4:
        tol = 1e-3 * scale
        vals, vecs = eigh(m, subset_by_value=(-tol, tol), check_finite=False)
        if len(vals):
            i = int(np.argmin(abs(vals)))
            x = vecs[:, i]
            x /= np.linalg.norm(x)
            sv = np.r_[1.0, abs(vals[i]) / scale]
        else:
            from scipy.linalg import svd
            _, svs, vhs = svd(m, full_matrices=False, check_finite=False)
            x = vhs[-1].conj()
            sv = np.r_[svs[0], svs[-1]]
    return x, None, sv, k, "M"


def interval_roots(grid, g, lo, hi, n_scan=9):
    """All sign changes of det K in [lo, hi] (one normally), refined by Brent."""
    def fscale(a, la, b, lb):
        ref = max(la, lb)

        def f(z):
            v, ld = det_and_log(grid, g, z)
            return v * np.exp(ld - ref)

        return f
    va, la = det_and_log(grid, g, lo)
    vb, lb = det_and_log(grid, g, hi)
    if np.sign(va) * np.sign(vb) < 0:
        return [brentq(fscale(lo, la, hi, lb), lo, hi, xtol=ROOT_XTOL)]
    zs = np.linspace(lo, hi, n_scan + 1)
    vals = [(va, la)] + [det_and_log(grid, g, z) for z in zs[1:-1]] + [(vb, lb)]
    flips = [i for i in range(n_scan) if np.sign(vals[i][0]) * np.sign(vals[i + 1][0]) < 0]
    return [brentq(fscale(zs[i], vals[i][1], zs[i + 1], vals[i + 1][1]), zs[i], zs[i + 1], xtol=ROOT_XTOL)
            for i in flips]


def solve_cell(lib, dll, params, path, sector, x, lo, hi, prev_psi, name):
    """One state at fixed x in [lo, hi]: all roots, pick the largest overlap with prev_psi."""
    with model(lib, params[sector], **path.changes(x, sector)) as (handle, q):
        g = q.g
        grid = Grid(lib, dll, handle, q, BOUND)
        hi = min(hi, grid.bb - 1e-9)
        lo = max(lo, BOUND[0])
        if hi <= lo:
            return None
        roots = interval_roots(grid, g, lo, hi)
        if not roots:
            mid = 0.5 * (lo + hi)
            half = max(4.0 * 0.5 * (hi - lo), 2e-4)
            lo2, hi2 = max(BOUND[0], mid - half), min(grid.bb - 1e-9, mid + half)
            roots = interval_roots(grid, g, lo2, hi2, n_scan=9)
        if not roots:
            return None
        best = None
        for e in roots:
            psi, w, sv, k, kind = wave_at(grid, g, e, prev_psi)
            overlap = 1.0 if prev_psi is None else float(abs(psi @ prev_psi))
            if best is None or overlap > best[0]:
                best = (overlap, e, psi, float(sv[-1] / sv[0]),
                        float(sv[-2] / sv[0]) if len(sv) > 1 else 0.0, kind)
        overlap, e, psi, sv_ratio, gap_ratio, kind = best
        rec = {"x": float(x), "e": float(e), "M_MeV": 1e3 * (path.origin(x, sector) + e),
               "E_from_lowest_threshold_MeV": 1e3 * (e - grid.bb),
               "thresholds_MeV": [1e3 * t for t in path.thresholds(x)],
               "candidates": len(roots), "overlap": overlap,
               "s_min_over_s_max": sv_ratio, "s_next_over_s_max": gap_ratio, "root_kind": kind}
        return rec, psi


def threshold_det(lib, dll, params, path, sector, x):
    """Signed full determinant just below the lowest threshold at x (for a crossing)."""
    with model(lib, params[sector], **path.changes(x, sector)) as (handle, q):
        g = q.g
        grid = Grid(lib, dll, handle, q, BOUND)
        v, ld = det_and_log(grid, q.g, grid.bb - BELOW)
    return v, ld


def load_inputs():
    base = json.loads((RESULTS / "g-trajectories-2pp.json").read_text())
    with (DATA / "central.toml").open("rb") as f:
        mu_fit = tomllib.load(f)["parameters"]["muPV"]
    p2 = Params(**(base["params"] | {"mu_pv": float("nan")}))
    p1 = Params(**(base["params"] | {"sector": 1, "mu_pv": mu_fit}))
    check(abs(p2.contact - (-16.26782020427067)) < 1e-14 and abs(1e3 * p2.v0 - 371.4694358359325) < 1e-10,
          f"baseline C={p2.contact:.14g} GeV^-2 and V0={1e3*p2.v0:.13g} MeV match the archive")
    check(p2.cutoff == 4.0 and p2.n_bare == 4 and p2.panel_nodes == 16 and abs(1e3 * p2.g - 57.15476066494084) < 1e-9,
          f"baseline g_lat={1e3*p2.g:.12g} MeV, Lambda={p2.cutoff:g} GeV, N={p2.n_bare}, "
          f"{p2.panel_nodes} nodes/panel")
    path = Path_(p2, mu_fit)
    ref1 = json.loads((RESULTS / "baseline-1pp-separation-cutoff.json").read_text())
    masses2 = [r["mass_MeV"] for r in json.loads((RESULTS / "baseline-2pp-compact.json").read_text())]
    check(len(masses2) == 5, "baseline archive has the five physical 2++ bound levels")
    states = [State("1pp_xb", 1, 1e-3 * ref1["reference"]["M_MeV"] - path.origin(1.0, 1),
                    ref1["reference"]["M_MeV"])]
    for name, m in zip(NAMES_2PP, masses2, strict=True):
        states.append(State(name, 2, 1e-3 * m - path.origin(1.0, 2), m))
    return p1, p2, path, mu_fit, ref1, masses2, states


def predict(hist, x_new):
    if len(hist) == 1:
        return hist[-1]["e"]
    a, b = hist[-2], hist[-1]
    slope = (b["e"] - a["e"]) / (b["x"] - a["x"])
    return b["e"] + slope * (x_new - b["x"])


def cells(states, x_new, path):
    """Predicted windows partitioned by neighbouring predicted roots in each sector."""
    out = {}
    for sector in (1, 2):
        group = [s for s in states if s.sector == sector]
        preds = {s.name: predict(s.hist, x_new) for s in group}
        order = sorted(group, key=lambda s: preds[s.name])
        bb = (path.thresholds(x_new)[0] if sector == 2 else path.thresholds(x_new)[1]) - path.origin(x_new, sector)
        for i, s in enumerate(order):
            p = preds[s.name]
            rad = MAX_SEARCH
            lo_cell = -np.inf if i == 0 else 0.5 * (p + preds[order[i - 1].name])
            hi_cell = np.inf if i == len(order) - 1 else 0.5 * (p + preds[order[i + 1].name])
            lo = max(BOUND[0], lo_cell, p - rad)
            hi = min(bb - 1e-9, hi_cell, p + rad)
            out[s.name] = (lo, hi)
    return out


def find_crossing(lib, dll, params, path, sector, xa, xb):
    """x_c in [xb, xa] where the determinant just below threshold changes sign."""
    va, la = threshold_det(lib, dll, params, path, sector, xa)
    vb, lb = threshold_det(lib, dll, params, path, sector, xb)
    if np.sign(va) * np.sign(vb) >= 0:
        return None
    ref = max(la, lb)

    def f(x):
        v, ld = threshold_det(lib, dll, params, path, sector, x)
        return v * np.exp(ld - ref)

    return float(brentq(f, xb, xa, xtol=1e-9))


def run_tracking(lib, dll, params, path, states, pool):
    # Initial x = 1 from the archived seeds (windows smaller than the 0.775 MeV pair gap).
    def initial(s):
        lo, hi = s.e_seed - 0.0002, s.e_seed + 0.0002
        return solve_cell(lib, dll, params, path, s.sector, 1.0, lo, hi, None, s.name)

    for s, res in zip(states, pool.map(initial, states), strict=True):
        check(res is not None, f"{s.name}: initial x=1 root found")
        rec, psi = res
        s.hist.append(rec)
        s.psis.append(psi)
        print(f"INFO {s.name} x=1.000: M={rec['M_MeV']:.7f} MeV, "
              f"M-lowest={rec['E_from_lowest_threshold_MeV']:+.5f} MeV", flush=True)

    active = list(states)
    crossings = {}
    x, dx, accepted = 1.0, 0.005, 0
    while x > 1e-12 and active:
        x_new = max(0.0, x - dx)
        windows = cells(active, x_new, path)
        results = list(pool.map(
            lambda s: solve_cell(lib, dll, params, path, s.sector, x_new, *windows[s.name], s.psis[-1], s.name),
            active))
        bad = [i for i, r in enumerate(results) if r is None or r[0]["overlap"] < MIN_OVERLAP]
        if bad:
            if dx > DX_MIN:
                dx = max(DX_MIN, min(dx / 2, x / 2)) if x_new == 0.0 else dx / 2
                continue
            # A state may have left the bound spectrum at the lowest threshold.
            for i in bad:
                s = active[i]
                xc = find_crossing(lib, dll, params, path, s.sector, x, x_new)
                if xc is not None and s.hist[-1]["E_from_lowest_threshold_MeV"] < 0.02e3:
                    crossings[s.name] = {"x_c": xc, "sector": s.sector}
                    print(f"INFO {s.name}: reaches the lowest threshold at x_c={xc:.9f}", flush=True)
                    s.stopped = {"x_c": xc, "last_bound": s.hist[-1]}
                else:
                    raise ValueError(f"{s.name} x={x_new:.6f}: root missing/overlap low "
                                     f"({None if results[i] is None else results[i][0]})")
            active = [s for s in active if not hasattr(s, "stopped")]
            if not active:
                break
            dx = min(dx, x / 2)
            continue
        for s, (rec, psi) in zip(active, results, strict=True):
            s.hist.append(rec)
            s.psis.append(psi)
            print(f"INFO {s.name} x={x_new:.4f}: M={rec['M_MeV']:.7f} MeV, "
                  f"M-lowest={rec['E_from_lowest_threshold_MeV']:+.5f} MeV, "
                  f"overlap={rec['overlap']:.8f}", flush=True)
        x = x_new
        accepted += 1
        if x > 0:
            dx = 0.025 if accepted == 1 else 0.05 if accepted == 2 else min(DX_MAX, 1.5 * dx)
    return crossings


def weights_at(lib, dll, params, path, states, x, pool, names=None):
    """Residue weights at x for selected states with a point at x, using a neighbour-gap step."""
    def rec_at(s):
        for r in reversed(s.hist):
            if abs(r["x"] - x) < 1e-9:
                return r
        return None

    present = [s for s in states if rec_at(s) is not None]
    if names is not None:
        present = [s for s in present if s.name in names]
    energies = {}
    for sector in (1, 2):
        group = sorted((s for s in present if s.sector == sector), key=lambda s: rec_at(s)["e"])
        for i, s in enumerate(group):
            gaps = []
            if i > 0:
                gaps.append(abs(rec_at(s)["e"] - rec_at(group[i - 1])["e"]))
            if i + 1 < len(group):
                gaps.append(abs(rec_at(group[i + 1])["e"] - rec_at(s)["e"]))
            energies[s.name] = min(gaps) if gaps else None

    def job(s):
        rec = rec_at(s)
        e = rec["e"]
        with model(lib, params[s.sector], **path.changes(x, s.sector)) as (handle, q):
            g = q.g
            grid = Grid(lib, dll, handle, q, BOUND)
            h = min(1e-5, 0.01 * abs(e - grid.bb))
            gap = energies[s.name]
            if gap is not None:
                h = min(h, max(2e-4 * gap, 1e-9))
            pole = Pole(grid, None, g, 0.0, e, s.layout, f"{s.name} x={x:g}")
            w = pole.weights(SERIAL, (h, h / 2), False)
        return s.name, w, h

    out = {r[0]: (r[1], r[2]) for r in pool.map(job, present)}
    for s in present:
        w, h = out[s.name]
        rec = rec_at(s)
        rec["weights"] = w
        rec["weight_steps_MeV"] = [1e3 * h, 1e3 * h / 2]
    return out

def weight_sum(w):
    return (sum(complex(*v).real for v in w["P_bare"].values()) +
            sum(complex(*v).real for v in w["P_hqss"].values()) +
            complex(*w["P_der"]).real)


def doubled_state(lib, dll, params, path, state, x, e_seed):
    """Re-solve one state with doubled panel nodes around the known root."""
    with model(lib, params[state.sector], panel_nodes=2 * params[state.sector].panel_nodes,
               **path.changes(x, state.sector)) as (handle, q):
        g = q.g
        grid = Grid(lib, dll, handle, q, BOUND)
        roots = interval_roots(grid, g, e_seed - 1e-4, min(e_seed + 1e-4, grid.bb - 1e-9))
        check(len(roots) == 1, f"{state.name} x={x:g}: doubled nodes bracket exactly one root")
        return 1e3 * (path.origin(x, state.sector) + roots[0])


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    xs = np.linspace(0.0, 1.0, 101)
    mbar, dm = data["mbar_MeV"], data["dm_phys_MeV"]
    for c, lab, ls in ((-1.5, r"$B\bar B$", ":"), (-0.5, r"$B\bar B^*$", "--"), (0.5, r"$B^*\bar B^*$", "-.")):
        ax.plot(xs, 2 * mbar + c * xs * dm, color="0.45", ls=ls, lw=1, label=lab)
    colours = {"1pp_xb": "C0", "2pp_10520": "C2", "2pp_10547": "C3", "2pp_10548": "C1"}
    styles = {"1pp_xb": "-", "2pp_10520": "-", "2pp_10547": "-", "2pp_10548": "--"}
    for name, col in colours.items():
        tr = data["trajectories"].get(name)
        if not tr:
            continue
        ax.plot([r["x"] for r in tr], [r["M_MeV"] for r in tr], color=col, lw=2 if name == "1pp_xb" else 1.5,
                ls=styles[name], marker="o", ms=2.5,
                label=rf"$1^{{++}}$ $X_b$" if name == "1pp_xb" else rf"$2^{{++}}$ {name.split('_')[1]}")
        if "x_c" in (data["crossings"].get(name) or {}):
            xc = data["crossings"][name]["x_c"]
            ax.axvline(xc, color=col, lw=0.6, ls=":")
    for name, tr in data["trajectories"].items():
        if name in colours or not tr:
            continue
        ax.plot([r["x"] for r in tr], [r["M_MeV"] for r in tr], color="0.7", lw=0.8, ls="--")
    p = data.get("partner")
    if p and p.get("mass_difference_MeV") is not None:
        ax.plot([0.0], [data["x0"][p["xb"]]["M_MeV"]], marker="*", color="k", ms=8, ls="none",
                label=rf"$x_{{\rm hf}}=0$ pair, $\Delta M={p['mass_difference_MeV']:.2g}$ MeV")
    ax.set_xlim(1, 0)
    near = [r["M_MeV"] for n, tr in data["trajectories"].items()
            if n in colours for r in tr]
    if near:
        ax.set_ylim(min(near) - 12, max(2 * mbar + 0.5 * dm * 1.0, max(near)) + 12)
    ax.set_xlabel(r"Hyperfine splitting $x_{\rm hf}=(m_{B^*}-m_B)/\Delta m_{\rm phys}$")
    ax.set_ylabel("Mass (MeV)")
    ax.set_title(r"Baseline fit continued to strict HQSS ($g_{\rm lat}$, $\Lambda=4$ GeV)")
    ax.legend(fontsize=7, ncol=2, loc="upper left")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=32, help="total threads")
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.plot_only:
        plot(json.loads(STEM.with_suffix(".json").read_text()))
        return
    lib = bind(args.library.resolve())
    p1, p2, path, mu_fit, ref1, masses2, states = load_inputs()
    params = {1: p1, 2: p2}
    by_name = {s.name: s for s in states}
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        crossings = run_tracking(lib, dll, params, path, states, pool)
        states_x0 = [s for s in states if abs(s.hist[-1]["x"]) < 1e-9]

        xb = by_name["1pp_xb"]
        m_xb1 = xb.hist[0]["M_MeV"]
        d = abs(m_xb1 - ref1["reference"]["M_MeV"])
        check(d < POS_TOL, f"x=1: 1++ X_b reproduces archived {ref1['reference']['M_MeV']:.6f} MeV within {d:.2g} MeV")
        main2 = by_name["2pp_10520"]
        d = abs(main2.hist[0]["M_MeV"] - masses2[2])
        check(d < POS_TOL, f"x=1: 2++ (1,1)-dominated level reproduces archived {masses2[2]:.6f} MeV within {d:.2g} MeV")
        dmass2 = max(abs(by_name[n].hist[0]["M_MeV"] - m) for n, m in zip(NAMES_2PP, masses2, strict=True))
        check(dmass2 < POS_TOL, f"x=1: all five 2++ bound levels reproduce the archive, max |dM|={dmass2:.2g} MeV")

        # Partner at x=0.
        check(all(abs(by_name[n].hist[-1]["x"]) < 1e-9 for n in ("1pp_xb", "2pp_10520")),
              "1++ X_b and the tracked 2++ (1,1)-dominated level reach x=0 bound")
        xb0 = xb.hist[-1]
        candidates = [s for s in states_x0 if s.sector == 2]
        partner = min(candidates, key=lambda s: abs(s.hist[-1]["M_MeV"] - xb0["M_MeV"]))
        p0 = partner.hist[-1]
        dM = abs(p0["M_MeV"] - xb0["M_MeV"])
        print(f"INFO x=0 masses (MeV): " + ", ".join(
            f"{s.name}={s.hist[-1]['M_MeV']:.6f}" for s in states_x0), flush=True)
        print(f"INFO closest 2++ level to X_b at x=0: {partner.name}, dM={dM:.3g} MeV; "
              f"binding below 2mbar={2e3*path.mbar:.6f} MeV: "
              f"X_b {2e3*path.mbar - xb0['M_MeV']:.6f}, 2++ {2e3*path.mbar - p0['M_MeV']:.6f}", flush=True)
        weights_at(lib, dll, params, path, states, 1.0, pool,
                   names=("1pp_xb", "2pp_10520", "2pp_10547", "2pp_10548"))
        weights_at(lib, dll, params, path, states_x0, 0.0, pool, names=("1pp_xb", partner.name))
        # Weight sums at both endpoints.
        max_sum = 0.0
        for label, group in (("x=1", [s for s in states if s.hist[0].get("weights")]),
                             ("x=0", [s for s in states_x0 if s.hist[-1].get("weights")])):
            for s in group:
                w = s.hist[-1]["weights"] if label == "x=0" else s.hist[0]["weights"]
                s1 = weight_sum(w)
                s2 = (sum(complex(*v).real for v in w["P_bare"].values()) +
                      sum(complex(*v).real for v in w["P_channel"].values()) +
                      complex(*w["P_der"]).real)
                err = max(abs(s1 - 1), abs(s2 - 1))
                max_sum = max(max_sum, err)
                if not err < WEIGHT_TOL:
                    check(False, f"{label} weights {s.name}: sums {s1:.12g}, {s2:.12g}")
        check(max_sum < WEIGHT_TOL, f"weights sum to 1 at x=1 and x=0, max |sum-1|={max_sum:.2g}")
        w_xb, w_p = xb0["weights"], p0["weights"]
        row_diff = {}
        for row in ROWS_2PP:
            a = complex(*w_xb["P_hqss"].get(row, [0.0, 0.0]))
            b = complex(*w_p["P_hqss"].get(row, [0.0, 0.0]))
            row_diff[row] = abs(a - b)
        aux_diff = {k: abs(complex(*w_xb[k]) - complex(*w_p[k])) for k in ("P_bb", "P_der")}
        dw = max(list(row_diff.values()) + list(aux_diff.values()))
        print("INFO x=0 weight differences:", flush=True)
        for row in ROWS_2PP:
            print(f"INFO   {row:7s}: X_b={complex(*w_xb['P_hqss'].get(row, [0,0])).real:.12f}, "
                  f"2++={complex(*w_p['P_hqss'].get(row, [0,0])).real:.12f}, diff={row_diff[row]:.3g}", flush=True)
        for k in ("P_bb", "P_der"):
            print(f"INFO   {k:7s}: X_b={complex(*w_xb[k]).real:.12f}, "
                  f"2++={complex(*w_p[k]).real:.12f}, diff={aux_diff[k]:.3g}", flush=True)
        check(dM < POS_TOL, f"x=0: 1++ X_b and 2++ {partner.name} masses agree within {dM:.2g} MeV")
        check(dw < WEIGHT_TOL, f"x=0: HQSS rows, P_bb and P_der agree within {dw:.2g}")

        # Doubled nodes at x=1 and x=0 for X_b and its 2++ partner.
        jobs = [
            (xb, 1.0, xb.hist[0]["e"]), (main2, 1.0, main2.hist[0]["e"]),
            (xb, 0.0, xb0["e"]), (partner, 0.0, p0["e"]),
        ]
        doubled = list(pool.map(lambda a: doubled_state(lib, dll, params, path, *a), jobs))
        for (s, x, _), m2 in zip(jobs, doubled, strict=True):
            m1 = s.hist[0]["M_MeV"] if x == 1.0 else s.hist[-1]["M_MeV"]
            d = abs(m2 - m1)
            check(d < POS_TOL, f"doubled nodes x={x:g} {s.name}: |dM|={d:.2g} MeV")

    # Assemble data for JSON and plot.
    def clean_hist(hist):
        return [{k: v for k, v in r.items()} for r in hist]

    data = {
        "inputs": {"g_MeV": 1e3 * p2.g, "C_GeV^-2": p2.contact, "V0_GeV": p2.v0, "cutoff_GeV": p2.cutoff,
                   "n_bare": p2.n_bare, "panel_nodes": p2.panel_nodes, "mu_PV_fit_GeV": mu_fit,
                   "projector": None, "policy": "baseline keeps the deep spurious pole (no projector)"},
        "mbar_MeV": 1e3 * path.mbar, "dm_phys_MeV": 1e3 * path.dm,
        "trajectories": {s.name: clean_hist(s.hist) for s in states},
        "crossings": crossings,
        "x0": {s.name: {"M_MeV": s.hist[-1]["M_MeV"],
                        "binding_below_2mbar_MeV": 2e3 * path.mbar - s.hist[-1]["M_MeV"],
                        "weights": s.hist[-1].get("weights")} for s in states_x0},
        "partner": {"xb": "1pp_xb", "partner": partner.name, "mass_difference_MeV": dM,
                    "row_weight_differences": row_diff, "aux_weight_differences": aux_diff,
                    "max_weight_difference": dw},
        "checks": {"max_weight_sum_error": max_sum, "doubled_nodes_M_MeV": [
            {"state": s.name, "x_hf": x, "M_MeV": m2} for (s, x, _), m2 in zip(jobs, doubled, strict=True)]},
    }
    STEM.with_suffix(".json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    plot(data)


if __name__ == "__main__":
    main()

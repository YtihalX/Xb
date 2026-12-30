# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Referee B, point 3: the 1++ spectrum versus the transition coupling g, refitted at each g.

Run: uv run --script checks/referee_b3_g_scan.py [libxb.so] [--g MeV ...]
m_b, Lambda = 4 GeV and N = 4 stay at the values of Zhang:2026iyr v1. Default g: Eq. (18),
unrounded (57.15 MeV), and 28 and 85 MeV, about 50% below and above it.
  deep     C and V0 minimise Delta M over (1P, 2P, X_b), no projector, as in Table V;
  shallow  C fixes E_B[X_b] = 1 MeV, V0 minimises Delta M over (1P, 2P, 3P), with the
           spurious state projected out by Eq. (G1), eps = 10 GeV, as in Table VIII, row 1.
Fit targets as in the paper: E_B = 711, 349 and 91 MeV, i.e. the measured masses below a
threshold rounded to 10604 MeV. Masses are quoted from the unrounded one, 10604.27 MeV.
The fits use interpolated determinants; levels and P_bb are then solved from the full
matrix, and the levels again on doubled nodes.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import TARGET, inputs, library
from baseline_2pp_projection import RESULTS, XB2C, Grid, Params, bridge, check, model
from referee_b6_full_projector import EPS, FLOOR, Kernel, States, spurious
from _shallow_binding_fit import ShallowFit
import numpy as np
from scipy.optimize import least_squares, minimize_scalar

OUTPUT = RESULTS / "referee-b3-g-scan.json"
V0_GRID = np.arange(.34, .3901, .005)  # GeV; 0.30-0.48 finds the same minima
# Printed rows at g = 57 MeV: C, V0, Delta M; masses in GeV and P_bb in % by increasing mass.
PRINTED = {"deep": (-16.27, 371, 0.0, (9.893, 10.255, 10.513, 10.544), (100, 98, 2, 85)),
           "shallow": (2.66, 362, 15.0, (9.884, 10.246, 10.535, 10.603), (100, 99, 86, 8))}


def fit_deep(fit):
    """Unknowns V0 and the X_b energy x; C follows from x, so the minimum is searched over all C."""
    b, m = fit.b, len(fit.b) + 1
    target = (TARGET - fit.origin) / 1e3

    def polynomials(v0):
        a = fit.jmass[:, :m, :m].copy()
        a[:, b, b] -= v0
        d = fit.dmass[:, None] * np.stack((np.linalg.det(a[:, :-1, :-1]), np.linalg.det(a)), axis=1)
        return [w.fit(y) for w, y in zip(fit.windows, d.reshape(len(fit.windows), -1, 2))]

    def solve(v0, x):
        poly = polynomials(v0)
        top = fit.windows[2]
        n, d = np.polynomial.chebyshev.chebval((x - top.mid) / top.half, poly[2])
        c = -n / d
        e = []
        for w, p, t in zip(fit.windows[:2], poly, target):
            roots = w.roots(p @ [1, c])[1]
            if not len(roots):
                return c, None
            e.append(roots[np.argmin(abs(roots - t))])
        return c, 1e3 * (np.array([*e, x]) - target)

    seeds = [(np.linalg.norm(r), v) for v in V0_GRID if (r := solve(v, target[2])[1]) is not None]
    start = min(seeds)[1]
    best = least_squares(lambda u: solve(u[0] / 1e3, target[2] + u[1] / 1e3)[1], [1e3 * start, 0.0],
                         diff_step=1e-5, x_scale=[1, 1], xtol=1e-13, ftol=1e-13, gtol=1e-12)
    v0 = best.x[0] / 1e3
    c, r = solve(v0, target[2] + best.x[1] / 1e3)
    return float(c), v0, float(np.sqrt(np.mean(r**2)))


def fit_shallow(fit):
    def rms(v0):
        try:
            return fit.evaluate(1.0, v0)["Delta_M_MeV"]
        except (ValueError, RuntimeError):  # a compact level left its 64 MeV window
            return np.inf

    y = np.array([rms(v) for v in V0_GRID])
    i = int(np.argmin(y))
    if not np.isfinite(y[i-1:i+2]).all():
        raise ValueError(f"shallow minimum not enclosed: V0={V0_GRID[i]}, {y}")
    best = minimize_scalar(rms, bounds=(V0_GRID[i-1], V0_GRID[i+1]), method="bounded", options={"xatol": 1e-9})
    r = fit.evaluate(1.0, best.x)
    return r["C"], best.x, r["Delta_M_MeV"]


def solve_row(kernels, p, scenario, c, v0, rms, pool, origin):
    target = TARGET + origin - round(origin)
    masses = []
    for kernel in kernels:
        s = States(kernel, p.g, c, v0 - p.v0, pool)
        raw = s.levels()
        es, us, ws = spurious(s, raw)
        update = s.two_meson_projector(us, EPS) if scenario == "shallow" else None
        e = s.levels(update) if update else raw[raw != es]
        e = e[e > -1.0]
        masses.append(origin + 1e3 * e)
        if kernel is kernels[0]:
            pbb = [s.state(x, update)[1][0] for x in e]
            deep = origin + 1e3 * es, ws[0]
    check(len(masses[0]) == len(masses[1]) == 4, f"g={1e3*p.g:.2f} MeV, {scenario}: four physical levels")
    shift = float(np.max(abs(masses[1] - masses[0])))
    fitted = masses[0][:3]  # deep: 1P, 2P, X_b; shallow: 1P, 2P, 3P
    direct = float(np.sqrt(np.mean((fitted - target)**2)))
    check(shift < 1e-4 and abs(direct - rms) < 1e-3,
          f"  doubled nodes move the levels by {shift:.1g} MeV; Delta M direct - fit = {direct-rms:.1g} MeV")
    print(f"  C={c:.4f} V0={1e3*v0:.3f} dM={rms:.3f} | " +
          " ".join(f"{m:.3f} ({100*w:.2f}%)" for m, w in zip(masses[0], pbb)) +
          f" | spurious {deep[0]:.1f} ({100*deep[1]:.2f}%)", flush=True)
    return {"g_MeV": 1e3 * p.g, "scenario": scenario, "C_GeV^-2": c, "V0_MeV": 1e3 * v0, "Delta_M_MeV": rms,
            "M_MeV": masses[0].tolist(), "P_bb": pbb, "spurious_M_MeV": deep[0], "spurious_P_bb": deep[1],
            "doubled_node_shift_MeV": shift}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--g", type=float, nargs="+", help="MeV; prints only, no output file")
    parser.add_argument("--workers", type=int, default=24)
    args = parser.parse_args()
    lib = library(args.library.resolve())
    base, central = inputs()
    base = Params(**({k: getattr(base, k) for k, _ in Params._fields_} |
                     {"sector": 1, "mu_pv": central["parameters"]["muPV"]}))
    origin = 1e3 * (base.m_B + base.m_Bstar)
    rows = []
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        # The OME matrix and the form factors do not depend on g, C or V0.
        with model(lib, base) as (handle, p), model(lib, base, panel_nodes=2 * base.panel_nodes) as (fine, pf):
            grid = Grid(lib, dll, handle, p, (-1.3, 0.0))
            kernels = [Kernel(Grid(lib, dll, h, q, (FLOOR, 0.0)), pool) for h, q in ((handle, p), (fine, pf))]
            for g in [x / 1e3 for x in args.g] if args.g else [.028, base.g, .085]:
                q = Params(**({k: getattr(p, k) for k, _ in Params._fields_} | {"g": g}))
                fit = ShallowFit(grid, q, pool, np.array([1.0]))
                fit.origin = round(origin)
                for scenario, solve in (("deep", fit_deep), ("shallow", fit_shallow)):
                    rows.append(solve_row(kernels, q, scenario, *solve(fit), pool, origin))
    if args.g:
        return
    for r in rows[2:4]:
        c, v0, rms, mass, pbb = PRINTED[r["scenario"]]
        dm = np.array(r["M_MeV"]) - 1e3 * np.array(mass)
        print(f"INFO {r['scenario']} at g = 57 MeV, recalculated - printed masses: {np.round(dm, 2)} MeV")
        # Delta M is flat in V0 at the shallow minimum, and C moves by -0.03 per MeV of V0.
        check(abs(r["C_GeV^-2"] - c) < .01 and abs(r["V0_MeV"] - v0) < .5 and abs(r["Delta_M_MeV"] - rms) < .05
              and np.max(abs(dm)) < .5 and np.max(abs(100 * np.array(r["P_bb"]) - pbb)) < .5,
              f"printed {r['scenario']} row reproduced, C within 0.01 GeV^-2")
    OUTPUT.write_text(json.dumps({"targets_E_B_MeV": (round(origin) - TARGET).tolist(), "threshold_MeV": origin,
                                  "epsilon_GeV": EPS, "rows": rows}, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

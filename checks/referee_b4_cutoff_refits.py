# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15"]
# ///
"""Referee B, point 4: the 1++ spectrum versus cutoff with the quark-model inputs held fixed.

Run: uv run --script checks/referee_b4_cutoff_refits.py [libxb.so]
N = 4, Lambda = 3, 4, 5 GeV, and the targets of the paper's own fits: E_B = 711, 349 and
91 MeV, i.e. M_th = 10604 MeV. (baseline_1pp_cutoff_fit.py uses the unrounded threshold,
10604.27 MeV, which lowers V0 by 0.27 MeV and moves C at 4 GeV from -16.27 to -16.38.)
  published  m_b of Table VI, C and V0 refitted: must reproduce the table;
  C, V0      m_b fixed to Eq. (39), C and V0 refitted;
  C          m_b and V0 fixed to their 4 GeV values, C refitted to E_B[X_b] = 91 MeV.
The full determinant on doubled nodes brackets every pole.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from baseline_1pp_cutoff_fit import CUTOFFS, LABELS, full_root, inputs, library, state_windows
from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Params, check, model
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import least_squares

OUTPUT = RESULTS / "referee-b4-cutoff-refits.json"
TARGET = np.array([711.0, 349.0, 91.0])  # E_B of 1P, 2P, X_b in MeV
TABLE_VI = {3.0: (4.578, 10.55, 287), 4.0: (4.534047672900046, -16.27, 371), 5.0: (4.517, -0.67, 405)}
THIRD = [61, 61, 60]  # E_B of 3P in Table VI


def solve(lib, params, cutoff, m_b, v0, pool, *, refit_v0):
    p = Params(**({k: getattr(params, k) for k, _ in Params._fields_} | {"cutoff": cutoff, "m_b": m_b, "v0": v0}))
    windows = state_windows(lib, p, np.r_[-TARGET, -61.0] / 1e3, pool, True)
    mx = windows[2]

    def contact(dv, dx):
        n, d = cheb.chebval(dx / mx.half, mx.coefficients(dv))
        return np.array([d, -n]) / np.hypot(n, d)

    def residual(u):
        dv, dx = np.asarray(u) / 1e3
        c = contact(dv, dx)
        return TARGET + 1e3 * np.array([*(w.root(dv, c) for w in windows[:2]), mx.center + dx])

    def jacobian(u):
        return np.column_stack([(residual(u + d) - residual(u - d)) / 2e-3 for d in 1e-3 * np.eye(2)])

    u = np.zeros(2)
    if refit_v0:
        fit = least_squares(residual, u, jac=jacobian, xtol=1e-12, ftol=1e-12, gtol=1e-11)
        check(fit.success and fit.optimality < 1e-5, f"Lambda={cutoff:g}, m_b={m_b:.3f}: interior minimum")
        u = fit.x
    dv, dx = u / 1e3
    k = contact(dv, dx)
    e, weight = map(np.array, zip(*(w.root(dv, k, weight=True) for w in windows)))
    c, v0 = k[1] / k[0], p.v0 + dv
    with model(lib, p, contact=c, v0=v0, panel_nodes=2 * p.panel_nodes) as (handle, _):
        fine = np.array(list(pool.map(lambda z: full_root(lib, handle, z, POS_TOL / 1e3), e)))
    return {"cutoff_GeV": cutoff, "m_b_GeV": m_b, "C_GeV^-2": c, "V0_MeV": 1e3 * v0,
            "E_B_MeV": dict(zip(LABELS, -1e3 * e)), "P_bb": dict(zip(LABELS, weight)),
            "Delta_M_MeV": float(np.sqrt(np.mean((1e3 * e[:3] + TARGET) ** 2))),
            "doubled_node_shift_MeV": float(1e3 * np.max(abs(fine - e)))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=16)
    args = parser.parse_args()
    lib = library(args.library)
    params, central = inputs()
    params = Params(**({k: getattr(params, k) for k, _ in Params._fields_} |
                       {"sector": 1, "mu_pv": central["parameters"]["muPV"]}))
    m_b = params.m_b
    with ThreadPoolExecutor(args.workers) as pool:
        rows = {"published": [solve(lib, params, x, TABLE_VI[x][0], TABLE_VI[x][2] / 1e3, pool, refit_v0=True)
                              for x in CUTOFFS],
                "C, V0": [solve(lib, params, x, m_b, params.v0, pool, refit_v0=True) for x in CUTOFFS]}
        v0 = rows["C, V0"][1]["V0_MeV"] / 1e3
        rows["C"] = [solve(lib, params, x, m_b, v0, pool, refit_v0=False) for x in CUTOFFS]
    for name, group in rows.items():
        print(f"INFO refit: {name}")
        for r in group:
            print(f"  {r['cutoff_GeV']:g}  m_b={r['m_b_GeV']:.3f}  C={r['C_GeV^-2']:+9.4f}  V0={r['V0_MeV']:8.3f}  E_B=" +
                  " ".join(f"{x:8.3f}" for x in r["E_B_MeV"].values()) + "  P_bb=" +
                  " ".join(f"{100*x:6.2f}" for x in r["P_bb"].values()) + f"  dM={r['Delta_M_MeV']:.3f}")
    flat = [r for group in rows.values() for r in group]
    check(max(r["doubled_node_shift_MeV"] for r in flat) < POS_TOL, "doubled nodes move no pole by more than "
          f"{max(r['doubled_node_shift_MeV'] for r in flat):.2g} MeV")
    for r, third in zip(rows["published"], THIRD, strict=True):
        _, c, v0 = TABLE_VI[r["cutoff_GeV"]]
        # m_b is published to 1 MeV, so V0 is only fixed to about 2 MeV by the printed row.
        check(abs(r["C_GeV^-2"] - c) < .01 and abs(r["V0_MeV"] - v0) < 1.5 and r["Delta_M_MeV"] < .05
              and round(r["E_B_MeV"]["3P"]) == third, f"Table VI at Lambda={r['cutoff_GeV']:g} GeV reproduced")
    OUTPUT.write_text(json.dumps({"targets_E_B_MeV": TARGET.tolist(), "refits": rows}, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

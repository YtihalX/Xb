# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13"]
# ///
"""Shallow-fit 1++ X_b: residue weights by channel and (s_H, j_l) block, beside the
shallow-transfer 2++ resonance of shallow_2pp_resonance_weights.py.

    uv run --script checks/shallow_1pp_xb_weights.py [libxb.so]

Inputs: C, V0 and epsilon = 10 GeV from code/HadronDynamics.jl/data/bochiEFT/shallow.toml,
the fit's PV reduced mass from central.toml, g_lat, Lambda = 4 GeV and N = 4, as in the 2++
transfer. The spurious pole near 10.13 GeV (Zhang:2026iyr v1, App. G) is projected out with
its unit-two-meson-norm wave function at the same g. Weights and pole slopes as for 2++, on
the real path, so every weight is real. Rows (1,1)S, (1,1)D, (1,2)D from hqss_2pp.py; the
strict-HQSS kernel must be block diagonal in them. Literature: Zhang:2026iyr v1, Table VIII,
projected row (M = 10.60327 GeV, P_bb = 8%), with the tolerances of checks/shallow_fit.jl.
Doubled nodes repeat the solve.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from baseline_2pp_projection import (
    POS_TOL, RESULTS, WEIGHT_TOL, Deep, Grid, Params, XB2C, bind, bridge, check, model, select, small_j,
)
from hqss_2pp import HEAVY_1PP, PARTICLE_1PP, PHASE_1PP, TOLERANCE, rotation
from shallow_2pp_resonance_weights import Layout, Pole, block_diagonal, flatten
import numpy as np
from scipy.optimize import brentq

DATA = XB2C.parent / "HadronDynamics.jl/data/bochiEFT"
LAYOUT = Layout(("BB*(3S1)", "BB*(3D1)", "B*B*(5D1)"), {"S": [0], "D": [1, 2]},
                ("(1,1)S", "(1,1)D", "(1,2)D"), {"(1,1)": [0, 1], "(1,2)": [2]},
                np.array(rotation(1, PARTICLE_1PP, HEAVY_1PP, PHASE_1PP), dtype=float))
# The X_b lies 1 MeV below threshold, the nearest singularity of K(E); steps of
# 0.001/0.0005 MeV keep the un-extrapolated differences near (h/1 MeV)^2 = 1e-6.
STEPS = (1e-6, 5e-7)
SPURIOUS = (-0.60, -0.40)  # GeV from B Bbar*: App. G places the pole at 10.13 GeV
XB_WINDOW = (-0.004, -0.0001)  # GeV from B Bbar*
PUBLISHED = {"M_MeV": 10603.27, "P_bb": 0.08}  # Table VIII, projected row
MASS_GATE, WEIGHT_GATE = 1.0, 0.01  # MeV and absolute, as in checks/shallow_fit.jl


def full(grid, g, eps, deep, v, z):
    """sign(det M) det K and log|det M| on the real path: their product is the full determinant."""
    if deep is None:
        y, ld, sign = grid.response(z, grid.columns)
        j = grid.columns.T @ y
    else:
        j, ld, sign = small_j(grid, deep, z)
        j = select(j[None], v[None])[0, 0]
    # The real path carries complex node arrays, so the sign is returned as a complex unit.
    return np.real(sign) * np.linalg.det(grid.block(z, g, eps, (j + j.T) / 2)), ld


def root(f, lo, hi, pool, n):
    """The single sign change of the full determinant in [lo, hi]."""
    zs = np.linspace(lo, hi, n)
    values = [s for s, _ in pool.map(f, zs)]
    flips = [i for i in range(n - 1) if np.sign(values[i]) != np.sign(values[i + 1])]
    if len(flips) != 1:
        raise ValueError(f"expected one root in [{1e3*lo:.4f},{1e3*hi:.4f}] MeV, found {len(flips)}")
    a, b = zs[flips[0]], zs[flips[0] + 1]
    ref = max(f(a)[1], f(b)[1])
    return brentq(lambda z: (lambda r: r[0] * np.exp(r[1] - ref))(f(z)), a, b, xtol=1e-15)


def solve(lib, dll, params, eps, pool, panel_nodes, seed=None):
    g = params.g
    with model(lib, params, panel_nodes=panel_nodes) as (handle, p):
        grid = Grid(lib, dll, handle, p, (SPURIOUS[0] - 0.01, 0.0))
        lo, hi, n = SPURIOUS + (41,) if seed is None else (seed[0] - 5e-4, seed[0] + 5e-4, 5)
        es = root(lambda z: full(grid, g, 0, None, None, z), lo, hi, pool, n)
        deep = Deep(grid, (es - 0.001, es + 0.001), pool)
        err = deep.verify(g)
        v = deep.wave(g)[1]
        lo, hi, n = XB_WINDOW + (12,) if seed is None else (seed[1] - 2e-4, seed[1] + 2e-4, 5)
        ex = root(lambda z: full(grid, g, eps, deep, v, z), lo, hi, pool, n)
        pole = Pole(grid, deep, g, eps, ex, LAYOUT, f"1++ X_b, {panel_nodes} nodes per panel")
        return es, ex, err, pole.weights(pool, STEPS, slopes=seed is None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    lib = bind(args.library.resolve())
    ref = json.loads((RESULTS / "g-trajectories-shallow-2pp.json").read_text())
    with (DATA / "shallow.toml").open("rb") as f:
        shallow = tomllib.load(f)
    with (DATA / "central.toml").open("rb") as f:
        mu_pv = tomllib.load(f)["parameters"]["muPV"]
    eps = shallow["epsilon"]
    check(shallow["C"] == ref["params"]["contact"] and shallow["V0"] == ref["params"]["v0"],
          "the 2++ transfer used the shallow.toml C and V0")
    params = Params(**(ref["params"] | {"sector": 1, "mu_pv": mu_pv}))
    mbar = (params.m_B + 3 * params.m_Bstar) / 4
    origin = 1e3 * (params.m_B + params.m_Bstar)

    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        off = block_diagonal(lib, dll, params, LAYOUT, mu_pv=mbar / 2)
        check(off <= TOLERANCE, f"1++ rotation: strict-HQSS kernel block diagonal, max relative off-block {off:.2g}")
        es, ex, err, coarse = solve(lib, dll, params, eps, pool, params.panel_nodes)
        check(abs(origin + 1e3 * es - 10130) < 10 and err < 1e-9,
              f"unprojected spurious pole at {origin + 1e3*es:.5f} MeV; projector residual {err:.2g}")
        es2, ex2, _, fine = solve(lib, dll, params, eps, pool, 2 * params.panel_nodes, seed=(es, ex))
    mass = origin + 1e3 * ex
    pbb = coarse["P_bb"][0]
    check(abs(mass - PUBLISHED["M_MeV"]) < MASS_GATE and abs(pbb - PUBLISHED["P_bb"]) < WEIGHT_GATE,
          f"X_b M={mass:.5f} MeV (E_B={-1e3*ex:.5f} MeV), P_bb={100*pbb:.3f}%; Table VIII: 10603.27 MeV, 8%")
    de = 1e3 * abs(ex2 - ex)
    dw = np.max(abs(flatten(coarse) - flatten(fine)))
    check(de < POS_TOL and dw < WEIGHT_TOL,
          f"doubled nodes move the X_b by {de:.2g} MeV and its weights by {dw:.2g}; spurious pole by "
          f"{1e3*abs(es2-es):.2g} MeV")

    partner = json.loads((RESULTS / "shallow-2pp-resonance-weights.json").read_text())["variants"]["10"]
    show = lambda z: f"{100*z[0]:+8.3f}{100*z[1]:+8.3f}i"  # noqa: E731
    print("INFO weight (%)        1++ X_b              2++ resonance", flush=True)
    for label in ("P_bb", "P_der"):
        print(f"INFO {label:16s}{show(coarse[label])}  {show(partner[label])}", flush=True)
    for row in partner["P_hqss"]:
        mine = coarse["P_hqss"].get(row)
        print(f"INFO {row:16s}{show(mine) if mine else ' ' * 17}  {show(partner['P_hqss'][row])}", flush=True)

    data = {"g_MeV": 1e3 * params.g, "C_GeV^-2": shallow["C"], "V0_GeV": shallow["V0"], "epsilon_GeV": eps,
            "mu_PV_GeV": mu_pv, "origin_MeV": origin, "steps_MeV": [1e3 * h for h in STEPS],
            "hqss_rows": list(LAYOUT.rows), "strict_hqss_off_block": float(off),
            "spurious_M_MeV": origin + 1e3 * es, "M_MeV": mass, "E_B_MeV": -1e3 * ex,
            "weights": coarse, "doubled_nodes": {"M_MeV": origin + 1e3 * ex2, "max_weight_diff": float(dw)},
            "published": PUBLISHED}
    (RESULTS / "shallow-1pp-xb-weights.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

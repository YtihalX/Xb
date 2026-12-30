# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13"]
# ///
"""Note 08: real-axis residue norms and independent channel-shift pole slopes.

Run: uv run --script checks/baseline_2pp_wave_weights.py [libxb.so]
At g=0 the null vector of the quadrature-weighted two-meson matrix is
v = sqrt(dmu) Psi, up to scale. With v^T v=1, the residue denominator is
-v^T A'(E) v; A(E)=H_0 + V_OME(E) + V_CT - E in the weighted basis.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Grid, Params, bind, bridge, check, model
from baseline_2pp_hyperfine import masses
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.linalg.blas import dger
from scipy.optimize import newton

CHANNELS = ("BB(1D2)", "BB*(3D2)", "B*B*(5S2)", "B*B*(1D2)", "B*B*(5D2)", "B*B*(5G2)")
WAVES = {"S": [2], "D": [0, 1, 3, 4], "G": [5]}
TOL = 1e-6  # absolute fraction; stricter than the reported 0.001 percentage point
STEPS = (0.00008, 0.00004)  # GeV; two central differences and their Richardson limit


def compare(lib, dll, params, row, workers):
    e0 = row["E_from_VV_MeV"] / 1e3
    x = row["x_hf"]
    with model(lib, params, **masses(params, x)) as (handle, p), ThreadPoolExecutor(workers) as pool:
        grid = Grid(lib, dll, handle, p, (e0 - 0.002, e0 + 0.002))
        f = np.ascontiguousarray(grid.columns[:, -1])
        diag = np.arange(len(f))

        def matrix(e):
            if e >= grid.bb:
                raise ValueError(f"left the bound domain at x_hf={x:g}, E={e:g} GeV")
            return dger(p.contact, f, f, a=grid.matrix(e), overwrite_a=True)

        base = matrix(e0)
        eig, vectors = eigh(base, subset_by_index=(0, 5), check_finite=False)
        i = int(np.argmin(abs(eig)))
        v = vectors[:, i]
        check(abs(eig[i]) < POS_TOL / 1e3 and np.min(abs(np.delete(eig, i))) > 1e-4,
              f"x_hf={x:g}: archived energy gives an isolated null vector; |lambda|={abs(eig[i]):.3g} GeV")
        conditional = np.sum(v.reshape(-1, len(CHANNELS))**2, axis=0)
        kernels = list(pool.map(matrix, [e0 + sign * h for h in STEPS for sign in (1, -1)]))
        scalars = [v @ (a @ v) for a in kernels]
        del kernels
        norm = [-(a - b) / (2*h) for h, a, b in zip(STEPS, scalars[::2], scalars[1::2], strict=True)]
        denom = (4 * norm[1] - norm[0]) / 3
        check(denom > 0 and abs(1/norm[1] - 1/norm[0]) < TOL,
              f"x_hf={x:g}: residue normalization {denom:.10g}, halving changes 1/N by {abs(1/norm[1]-1/norm[0]):.3g}")
        channel = conditional / denom
        partial = {name: float(channel[ids].sum()) for name, ids in WAVES.items()}

        def shifted(job):
            name, eta = job
            offset = np.zeros(len(CHANNELS))
            offset[WAVES[name]] = eta
            shift = np.tile(offset, len(grid.q))

            def eig_at(e):
                a = base.copy(order="F") if e == e0 else matrix(e)
                a[diag, diag] += shift
                return eigvalsh(a, subset_by_index=(i, i), overwrite_a=True, check_finite=False)[0]

            e = newton(eig_at, e0, x1=e0 + eta / 2, tol=2e-13, maxiter=8)
            if abs(e - e0) > 2 * abs(eta):
                raise ValueError(f"channel shift left the isolated root: {name}, x_hf={x:g}")
            return float(e)

        jobs = [(name, sign*h) for name in WAVES for h in STEPS for sign in (1, -1)]
        roots = dict(zip(jobs, pool.map(shifted, jobs), strict=True))
        probes = {}
        for name in WAVES:
            slope = [(roots[name, h] - roots[name, -h]) / (2*h) for h in STEPS]
            limit = (4*slope[1] - slope[0]) / 3
            check(abs(limit - partial[name]) < TOL and abs(slope[1] - slope[0]) < TOL,
                  f"x_hf={x:g} {name}: integral={partial[name]:.10g}, pole slope={limit:.10g}, "
                  f"half-step change={abs(slope[1]-slope[0]):.3g}")
            probes[name] = {"slopes": slope, "extrapolated": limit,
                            "shifted_E_MeV": [[1e3*roots[name, -h], 1e3*roots[name, h]] for h in STEPS]}
        if x == 0:
            check(partial["S"] < 1e-20, "strict HQSS (1,3) block has no S-wave component")
        print(f"INFO x_hf={x:g} channel norm={channel.tolist()}, conditional={conditional.tolist()}, "
              f"P_OME_derivative={1-1/denom:.12g}", flush=True)
    return {"x_hf": x, "M_MeV": row["M_MeV"], "E_from_VV_MeV": 1e3*e0, "residue_denominator": denom,
            "channel_weights": dict(zip(CHANNELS, channel, strict=True)), "partial_weights": partial,
            "conditional_two_meson": {name: float(conditional[ids].sum()) for name, ids in WAVES.items()},
            "P_OME_derivative": 1 - 1/denom, "energy_shift_check": probes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    lib = bind(args.library)
    baseline = json.loads((RESULTS / "g-trajectories-2pp.json").read_text())
    trajectory = json.loads((RESULTS / "baseline-2pp-hyperfine.json").read_text())
    params = Params(**(baseline["params"] | {"mu_pv": float("nan")}))
    check(trajectory["status"] == "bound_at_HQSS" and [trajectory["points"][i]["x_hf"] for i in (0, -1)] == [1, 0],
          "both bound endpoints of the agreed hyperfine trajectory are available")
    with TemporaryDirectory() as build:
        dll = bridge(args.library.resolve(), build)
        rows = [compare(lib, dll, params, trajectory["points"][i], args.workers) for i in (0, -1)]
    (RESULTS / "baseline-2pp-wave-weights.json").write_text(json.dumps(
        {"steps_MeV": [1e3*h for h in STEPS], "panel_nodes": params.panel_nodes, "rows": rows},
        indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

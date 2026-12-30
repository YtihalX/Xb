# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Two-meson separation of the baseline 1++ X_b versus cutoff.

Run: uv run --script checks/baseline_1pp_separation_cutoff.py [libxb.so] [--plot-only]
The transform, definitions and checks of baseline_2pp_separation_cutoff.py, for
the 1++ channels PV(3S1), PV(3D1), VV(5D1) with the fit's PV reduced mass. At the
census cutoffs (3-5 GeV in 0.25 GeV steps), C(Lambda) and V0(Lambda) are the
fixed-m_b 1++ fits; the archived 4 GeV inputs are the reference. X_b is solved from
its sorted eigenvalue of the scaled matrix near the fitted mass. Independent routes:
the fit's own X_b mass (secular determinant of xb_jhat, or xb_det for the archived
inputs) and the full determinant xb_det on doubled nodes.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import OUTPUT as FITS, TARGET, full_root, inputs, library
from baseline_2pp_cutoff import Bound, table_fit
from baseline_2pp_cutoff_census import STEM as CENSUS
from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Grid, bridge, check, model
from baseline_2pp_separation_cutoff import CURVE, HBARC, WINDOWS, compare, plot, separation
import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq

STEM = RESULTS / "baseline-1pp-separation-cutoff"
TITLE = r"$1^{++}$ $X_b$; $C(\Lambda),V_0(\Lambda)$ from $1^{++}$ fits"
ROOT_TOL = 5e-13  # GeV, as in the census
BRACKET = 1e-4  # GeV on either side of the fitted mass


def solve(lib, dll, p, changes, seed):
    """X_b from its sorted eigenvalue of the scaled matrix, and from xb_det on doubled nodes."""
    with model(lib, p, **changes) as (handle, current):
        pencil = Bound(Grid(lib, dll, handle, current, (seed - .002, seed + .002)), current)
        a, _ = pencil.matrix(seed, current.g)
        k = int(np.argmin(abs(eigvalsh(a, subset_by_index=(0, 9), overwrite_a=True, check_finite=False))))
        e = brentq(lambda z: pencil.value(z, current.g, k), seed - BRACKET, seed + BRACKET, xtol=ROOT_TOL)
    with model(lib, p, panel_nodes=2 * p.panel_nodes, **changes) as (handle, _):
        try:
            return e, full_root(lib, handle, e, POS_TOL / 1e3)
        except ValueError:
            return e, None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--plot-only", action="store_true", help="render the saved scan without solving it again")
    args = parser.parse_args()
    output = STEM.with_suffix(".json")
    if args.plot_only:
        plot(json.loads(output.read_text()), STEM, TITLE)
        return
    p, central = inputs()
    mu_pv = central["parameters"]["muPV"]
    fits = json.loads(FITS.read_text())
    census = json.loads(CENSUS.with_suffix(".json").read_text())
    check(fits["mu_PV_GeV"] == mu_pv and census["m_b_GeV"] == fits["m_b_GeV"] == p.m_b,
          "1++ fits, census and inputs share mu_PV and m_b")
    origin = 1e3 * (p.m_B + p.m_Bstar)  # MeV: the 1++ energy origin, the B Bbar* threshold
    sector = {"sector": 1, "mu_pv": mu_pv}
    jobs = [("archived 4 GeV", sector, fits["archived_4_GeV"]["mass_MeV"]["X_b"])]
    for row in census["cutoffs"]:
        jobs.append((f"Lambda={row['cutoff_GeV']:g}", sector | table_fit(row | {"V0_GeV": 1e-3 * row["V0_MeV"]}),
                     TARGET[2] + row["fit_1pp_residuals_MeV"][2]))
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        lib = library(args.library)
        dll = bridge(args.library.resolve(), build)
        roots = list(pool.map(lambda job: solve(lib, dll, p, job[1], 1e-3 * (job[2] - origin)), jobs))
        for (label, _, fitted), (e, fine) in zip(jobs, roots, strict=True):
            m = origin + 1e3 * e
            check(abs(m - fitted) < POS_TOL,
                  f"{label}: X_b from the scaled matrix at {m:.6f} MeV matches the 1++ fit within {abs(m - fitted):.2g} MeV")
            check(fine is not None and 1e3 * abs(fine - e) < POS_TOL,
                  f"{label}: the full determinant on doubled nodes brackets X_b"
                  + ("" if fine is None else f" (|dM|={1e3 * abs(fine - e):.2g} MeV)"))
        tasks = [(changes, e, nodes) for (_, changes, _), (e, _) in zip(jobs, roots, strict=True)
                 for nodes in (p.panel_nodes, 2 * p.panel_nodes)]
        results = list(pool.map(lambda t: separation(lib, dll, p, *t, curve=t[2] == p.panel_nodes), tasks))
    pairs = [results[k:k + 2] for k in range(0, len(results), 2)]
    for (label, *_), (a, b) in zip(jobs, pairs, strict=True):
        compare(label, a, b)
    mu = np.array([mu_pv, p.m_Bstar / 2])  # PV, VV
    rows = []
    for (label, changes, fitted), (e, fine), pair in zip(jobs, roots, pairs, strict=True):
        binding = -np.array([e, e - (p.m_Bstar - p.m_B)])  # GeV below B Bbar* and B* Bbar*
        rows.append({"cutoff_GeV": changes.get("cutoff", p.cutoff), "C_GeV^-2": changes.get("contact", p.contact),
                     "V0_MeV": 1e3 * changes.get("v0", p.v0), "M_MeV": origin + 1e3 * e, "M_fit_MeV": fitted,
                     "doubled_node_shift_MeV": 1e3 * (fine - e), "binding_BBstar_BstarBstar_MeV": (1e3 * binding).tolist(),
                     "free_lengths_fm": (HBARC / np.sqrt(2 * mu * binding)).tolist(), "results": pair})
        a = pair[0]
        print(f"INFO {label}: M={rows[-1]['M_MeV']:.3f} MeV, R50={a['R50_fm']:.4f}, R90={a['R90_fm']:.4f} fm, "
              + ", ".join(f"<r>_{w['R_max_fm']:g}={w['mean_fm']:.4f}" for w in a["windowed"])
              + f", A={a['tail_A_fm']:.3g} fm, S/D={a['conditional_S_D_G'][0]:.3f}/{a['conditional_S_D_G'][1]:.3f}",
              flush=True)
    data = {"g_MeV": 1e3 * p.g, "mu_PV_GeV": mu_pv, "m_b_GeV": p.m_b, "panel_nodes": p.panel_nodes,
            "hbarc_GeV_fm": HBARC, "windows_fm": WINDOWS, "curve_R_fm": CURVE.tolist(),
            "reference": rows[0] | {"label": "archived 4 GeV fit"}, "cutoffs": rows[1:]}
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    plot(data, STEM, TITLE)


if __name__ == "__main__":
    main()

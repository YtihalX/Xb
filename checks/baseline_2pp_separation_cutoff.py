# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Two-meson separation of the (1,1)-dominated baseline 2++ level versus cutoff.

Run: uv run --script checks/baseline_2pp_separation_cutoff.py [libxb.so] [--plot-only]
Take the level and its C(Lambda), V0(Lambda) from the matched census
(baseline-2pp-cutoff-census.json: fixed-m_b 1++ fits, g_lat, physical masses),
plus the archived 4 GeV pole as reference. Fourier-Bessel transform the six
two-meson components with the sharp projection q <= Lambda,
    u_a(r) = r/pi^(3/2) int_0^Lambda dq q^2 j_{L_a}(q r) Psi_a(q),
in the momentum measure q^2 dq/(2 pi^2). Conditional on the two-meson part,
F(R) is the fraction at separations below R. Report R50 and R90, where F = 0.5
and 0.9, and windowed moments int_0^R r^n dF / F(R). The sharp endpoint makes
1 - F(R) ~ A/R, so the unrestricted mean and RMS diverge.
Checks: the null mode is isolated at the stored energy; doubling the momentum
nodes; the coordinate norm at 16 fm plus the endpoint tail against the momentum
norm; the archived 4 GeV values of the earlier calculation.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import inputs
from baseline_2pp_cutoff import Bound, table_fit
from baseline_2pp_cutoff_census import STEM as CENSUS, dominant
from baseline_2pp_projection import RESULTS, XB2C, Grid, Params, bind, bridge, check, model
import numpy as np
from scipy.interpolate import BarycentricInterpolator
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.special import roots_legendre, spherical_jn

STEM = RESULTS / "baseline-2pp-separation-cutoff"
HBARC = 0.1973  # GeV fm, CONVENTIONS.md
# Orbital L in the C solver's channel order (xb.h): 1++ PV(3S1), PV(3D1), VV(5D1);
# 2++ PP(1D2), PV(3D2), VV(5S2), VV(1D2), VV(5D2), VV(5G2).
ORBITAL = {1: np.array([0, 2, 2]), 2: np.array([2, 2, 0, 2, 2, 4])}
WINDOWS = (1.0, 1.2, 1.6)  # fm
NORM_RADIUS = 16.0  # fm
CURVE = np.linspace(0, 1.6, 241)  # fm
RULE, NORM_RULE = roots_legendre(96), roots_legendre(512)
# Earlier archived-pole calculation (NOTEBOOK.md): quantiles in fm, and windowed
# (mean, RMS) from piecewise-linear interpolation of its saved curve, rounded to 1e-3 fm.
EARLIER_QUANTILES = (0.5547207931233927, 0.8272090222875844)
EARLIER_WINDOWED = ((0.574, 0.594), (0.587, 0.612), (0.593, 0.620))
EARLIER_TOL = 6e-4  # fm: rounding (5e-4) plus the interpolation estimate (1.6e-5)


def separation(lib, dll, p, changes, e, nodes, *, curve=False):
    with model(lib, p, panel_nodes=nodes, **changes) as (handle, current):
        pencil = Bound(Grid(lib, dll, handle, current, (e - .002, e + .002)), current)
        a, scale = pencil.matrix(e, current.g)
        vals, vecs = eigh(a, subset_by_index=(0, 9), overwrite_a=True, check_finite=False)
        i = int(np.argmin(abs(vals)))
        gap = float(np.min(abs(vals[i] - np.delete(vals, i))))
        check(abs(vals[i]) < 1e-9 and gap > 1e-4, f"Lambda={current.cutoff:g}, {nodes} nodes/panel: isolated null mode "
              f"at the stored energy, |lambda|={abs(vals[i]):.2g}, gap={gap:.2g}")
        state = pencil.state(e, vecs[:, i], scale, i)
    ls = ORBITAL[current.sector]
    groups = [(ell, np.flatnonzero(ls == ell)) for ell in (0, 2, 4)]
    v = state.vector[:pencil.size].reshape(-1, len(ls))
    v /= np.linalg.norm(v)
    q, s = state.q, state.s
    weight_q = (v * v).sum(axis=0)
    # With unit two-meson norm, u_l(r) = 2 sqrt(pi) r sum_i j_l(q_i r) s_i v_i.
    source = (2 * np.sqrt(np.pi) * s[:, None]) * v

    def moment(radius_fm, power=0, rule=RULE):
        """Per channel, int_0^R dr r^power u_a(r)^2 with r in GeV^-1."""
        x, w = rule
        half = radius_fm / (2 * HBARC)
        r = (1 + x) * half
        qr = r[:, None] * q
        u = np.empty((len(r), len(ls)))
        for ell, cols in groups:
            u[:, cols] = (spherical_jn(ell, qr) @ source[:, cols]) * r[:, None]
        return (half * w * r**power) @ (u * u)

    def fraction(radius_fm):
        return float(moment(radius_fm).sum())

    psi_at_cutoff = BarycentricInterpolator(q[-8:], v[-8:] / s[-8:, None])(current.cutoff)
    tail = (current.cutoff * psi_at_cutoff)**2 / (2 * np.pi**3)  # per channel: 1 - F(R) -> tail / R, R in GeV^-1
    position_norm = moment(NORM_RADIUS, rule=NORM_RULE)
    err = float(np.max(abs(position_norm + tail / (NORM_RADIUS / HBARC) - weight_q)))
    check(err < 1e-4, f"Lambda={current.cutoff:g}, {nodes} nodes/panel: coordinate norm at {NORM_RADIUS:g} fm plus "
          f"the endpoint tail matches the momentum norm per channel within {err:.2g}")
    windowed = []
    for radius in WINDOWS:
        f, m1, m2 = (float(moment(radius, n).sum()) for n in (0, 1, 2))
        windowed.append({"R_max_fm": radius, "F": f, "mean_fm": HBARC * m1 / f, "rms_fm": HBARC * np.sqrt(m2 / f)})
    ranges = HBARC / np.array([current.m_pi, current.m_eta])
    out = {
        "nodes_per_panel": nodes,
        "momentum_nodes": len(q),
        "R50_fm": brentq(lambda r: fraction(r) - .5, 0, 4, xtol=1e-9),
        "R90_fm": brentq(lambda r: fraction(r) - .9, 0, 4, xtol=1e-9),
        "windowed": windowed,
        "tail_A_fm": HBARC * float(tail.sum()),
        "F_at_pion_range": fraction(ranges[0]),
        "F_at_eta_range": fraction(ranges[1]),
        "fraction_q_gt_1_GeV": float(np.sum(v[q > 1]**2)),
        "conditional_S_D_G": [float(weight_q[cols].sum()) for _, cols in groups],
        "max_norm_discrepancy": err,
    }
    if curve:
        out["F_curve"] = [fraction(r) for r in CURVE]
    return out


def compare(label, a, b):
    lengths = [abs(a[k] - b[k]) for k in ("R50_fm", "R90_fm")] + [
        abs(x[k] - y[k]) for x, y in zip(a["windowed"], b["windowed"], strict=True) for k in ("mean_fm", "rms_fm")]
    fractions = [abs(a[k] - b[k]) for k in ("F_at_pion_range", "F_at_eta_range", "fraction_q_gt_1_GeV")] + [
        abs(x["F"] - y["F"]) for x, y in zip(a["windowed"], b["windowed"], strict=True)]
    check(b["momentum_nodes"] == 2 * a["momentum_nodes"] and max(lengths) < 1e-3 and max(fractions) < 1e-4,
          f"{label}: doubling the momentum nodes ({a['momentum_nodes']} to {b['momentum_nodes']}) moves lengths by "
          f"{max(lengths):.2g} fm and fractions by {max(fractions):.2g}")


def plot(data, stem=STEM, title=r"$(1,1)$-dominated $2^{++}$ level; $C(\Lambda),V_0(\Lambda)$ from $1^{++}$ fits"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.ticker import PercentFormatter

    cuts = [row["cutoff_GeV"] for row in data["cutoffs"]]
    norm = Normalize(min(cuts), max(cuts))
    # Drop plasma's pale yellow end, which is hard to see on white.
    cmap = LinearSegmentedColormap.from_list("plasma85", plt.get_cmap("plasma")(np.linspace(0, .85, 256)))
    fig, ax = plt.subplots(figsize=(6.6, 3.9), layout="constrained")
    for row in data["cutoffs"]:
        ax.plot(data["curve_R_fm"], row["results"][0]["F_curve"], color=cmap(norm(row["cutoff_GeV"])), lw=1.3)
    ax.axhline(.5, color=".6", ls=":", lw=1)
    ax.axhline(.9, color=".6", ls=":", lw=1)
    fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=ax, label=r"Cutoff $\Lambda$ (GeV)")
    ax.set(xlabel=r"Meson–meson separation $R$ (fm)", ylabel=r"Conditional cumulative fraction $F(R)$",
           title=title, xlim=(0, data["curve_R_fm"][-1]), ylim=(0, 1.04), yticks=np.linspace(0, 1, 5))
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.grid(alpha=.15)
    fig.savefig(stem.with_suffix(".png"), dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--plot-only", action="store_true", help="render the saved scan without solving it again")
    args = parser.parse_args()
    output = STEM.with_suffix(".json")
    if args.plot_only:
        plot(json.loads(output.read_text()))
        return
    p, _ = inputs()
    census = json.loads(CENSUS.with_suffix(".json").read_text())
    check(census["m_b_GeV"] == p.m_b and census["panel_nodes"] == p.panel_nodes,
          "census shares m_b and the production quadrature")
    origin = 2e3 * p.m_Bstar
    with (RESULTS / "baseline-2pp.jsonl").open() as records:
        head = json.loads(next(records))
        summary = next(json.loads(line) for line in records if '"kind":"summary"' in line)
    archived = Params(**(head["params"] | {"mu_pv": float("nan")}))
    pole, = (row for row in summary["poles"] if row["id"] == "0/111101")
    jobs = [("archived 4 GeV", archived, {}, pole["E"][0])]
    rows = []
    for row in census["cutoffs"]:
        level = max((v for v in row["levels"] if dominant(v) == "(1, 1)"), key=lambda v: v["M_MeV"])
        jobs.append((f"Lambda={row['cutoff_GeV']:g}", p, table_fit(row | {"V0_GeV": 1e-3 * row["V0_MeV"]}),
                     1e-3 * (level["M_MeV"] - origin)))
        rows.append({"cutoff_GeV": row["cutoff_GeV"], "C_GeV^-2": row["C_GeV^-2"], "V0_MeV": row["V0_MeV"],
                     "M_MeV": level["M_MeV"], "M_minus_BB_MeV": level["M_minus_BB_MeV"], "P_bb": level["P_bb"],
                     "conditional_block_shares": level["conditional_block_shares"]})
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        lib = bind(args.library)
        dll = bridge(args.library.resolve(), build)
        tasks = [(params, changes, e, nodes) for _, params, changes, e in jobs
                 for nodes in (p.panel_nodes, 2 * p.panel_nodes)]
        results = list(pool.map(lambda t: separation(lib, dll, *t, curve=t[3] == p.panel_nodes), tasks))
    pairs = [results[k:k + 2] for k in range(0, len(results), 2)]
    for (label, *_), (a, b) in zip(jobs, pairs, strict=True):
        compare(label, a, b)
    reference = pairs[0][0]
    check(max(abs(reference[k] - x) for k, x in zip(("R50_fm", "R90_fm"), EARLIER_QUANTILES)) < 1e-8,
          "archived 4 GeV quantiles reproduce the earlier calculation within 1e-8 fm")
    worst = max(abs(w[k] - x) for w, pair in zip(reference["windowed"], EARLIER_WINDOWED, strict=True)
                for k, x in zip(("mean_fm", "rms_fm"), pair))
    check(worst < EARLIER_TOL, f"direct-quadrature windowed moments match the earlier interpolated values within {worst:.2g} fm")
    for row, pair in zip(rows, pairs[1:], strict=True):
        row["results"] = pair
        a = pair[0]
        print(f"INFO Lambda={row['cutoff_GeV']:g}: M={row['M_MeV']:.3f} MeV, R50={a['R50_fm']:.4f}, R90={a['R90_fm']:.4f} fm, "
              + ", ".join(f"<r>_{w['R_max_fm']:g}={w['mean_fm']:.4f}" for w in a["windowed"]) + f", A={a['tail_A_fm']:.3g} fm",
              flush=True)
    data = {"g_MeV": 1e3 * p.g, "m_b_GeV": p.m_b, "panel_nodes": p.panel_nodes, "hbarc_GeV_fm": HBARC,
            "windows_fm": WINDOWS, "curve_R_fm": CURVE.tolist(),
            "reference": {"label": "archived 4 GeV fit", "M_MeV": 1e3 * pole["M"], "results": pairs[0]},
            "cutoffs": rows}
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    plot(data)


if __name__ == "__main__":
    main()

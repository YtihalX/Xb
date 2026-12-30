# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Cutoff running of the isolated strict-HQSS (s_H,j_l)=(1,3) block of 2++.

Run: uv run --script checks/block13_cutoff_2pp.py [libxb.so]
At m_B=m_B* the Wigner recoupling U of hqss_2pp.py makes the six-channel
matrix A(E) block diagonal (Note 08). The contact and the bare form factors,
hence C, V0 and g, enter A only in the VV(5S2) rows and columns, where both
(1,3) rows of U vanish: the (1,3) block is kinetic energy plus full OME, and
the sharp cutoff is its only adjustable input. Count its bound states at
threshold by Sylvester inertia of the free-propagator-scaled block, solve
each from its sorted eigenvalue, and locate the cutoffs where a level reaches
threshold. Independent route: the full xb_det with the fixed-m_b 1++ refits
C(Lambda), V0(Lambda) and g_lat, on doubled nodes, brackets every (1,3) root
at the matched cutoffs.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import pairwise
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import OUTPUT as FITS, full_root, library
from baseline_2pp_hyperfine import BLOCKS, MIN_GAP, masses, rotate_matrix
from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Grid, Params, bridge, check, model
from hqss_2pp import HEAVY_2PP, PARTICLE_2PP, PHASE_2PP, rotation
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq

STEM = RESULTS / "hqss13-cutoff-2pp"
CUTOFFS = np.arange(4, 49) / 4  # 1 to 12 GeV in whole 0.25 GeV panels
FLOOR = -8.0  # GeV below 2 mbar: certified real-path range of every grid
ROOT_TOL = 5e-13  # GeV
CUTOFF_TOL = 1e-9  # GeV, locating the cutoff at which a level reaches threshold
CUTOFF_BAR = 1e-6  # GeV under node doubling: POS_TOL at a slope of about 100 MeV/GeV
DOUBLED = (6.0, 8.0, 10.0, 12.0)  # node-doubling brackets beyond the matched cutoffs
S_WAVE = 2  # VV(5S2) in the C channel order PP, PV, VV(S,D,D,G)
# Rows (1,3)D and (1,3)G of U in the C channel order, as in baseline_2pp_hyperfine.py.
U13 = np.array(rotation(2, PARTICLE_2PP, HEAVY_2PP, PHASE_2PP), dtype=float)[:, [5, 4, 0, 1, 2, 3]][list(BLOCKS[(1, 3)])]


def strict(params, cutoff, **changes):
    return {"cutoff": cutoff, **masses(params, 0.0), **changes}


class Block:
    """The (1,3) block of A(E) on one quadrature rule; momentum-major, D before G."""

    def __init__(self, grid):
        if any(grid.info.threshold) or len(set(grid.info.reduced_mass)) != 1:
            raise ValueError("model is not at strict HQSS")
        self.grid = grid
        # One free energy per node at degeneracy, so the scaling commutes with U.
        self.free = grid.free.real.reshape(-1, 6)[:, 0]

    def unscaled(self, e):
        return rotate_matrix(self.grid.matrix(e).T, U13)  # symmetric: .T is the C-ordered view

    def scaled(self, e):
        s = np.repeat(1 / np.sqrt(self.free - e), 2)
        b = self.unscaled(e)
        b *= s[:, None]
        b *= s[None, :]
        return b, s

    def sigma(self, e, k):
        return eigvalsh(self.scaled(e)[0], subset_by_index=(k, k), overwrite_a=True, check_finite=False)[0]


@dataclass
class Level:
    cutoff: float
    k: int  # sorted from the deepest; level k+1 is the (k+1)-th to reach threshold
    energy: float  # GeV from 2 mbar
    d_fraction: float  # of the two-meson norm
    gap: float

    def record(self, origin, mu):
        return {"level": self.k + 1, "E_MeV": 1e3 * self.energy, "M_MeV": origin + 1e3 * self.energy,
                "binding_momentum_MeV": 1e3 * np.sqrt(-2 * mu * self.energy), "D_fraction": self.d_fraction,
                "scaled_eigenvalue_gap": self.gap}


def threshold(lib, dll, params, cutoff, panel_nodes):
    """Lowest scaled and unscaled eigenvalues of the block at E=0."""
    with model(lib, params, **strict(params, cutoff, panel_nodes=panel_nodes)) as (handle, p):
        block = Block(Grid(lib, dll, handle, p, (FLOOR, 0.0)))
        b = block.unscaled(0.0)
        raw = eigvalsh(b, subset_by_index=(0, 3), check_finite=False)
        s = np.repeat(1 / np.sqrt(block.free), 2)
        b *= s[:, None]
        b *= s[None, :]
        return eigvalsh(b, subset_by_index=(0, 3), overwrite_a=True, check_finite=False), raw


def solve(lib, dll, params, cutoff, k, at_threshold, lower):
    """Level k from a sign change of the k-th scaled eigenvalue on [lower, 0]."""
    with model(lib, params, **strict(params, cutoff)) as (handle, p):
        block = Block(Grid(lib, dll, handle, p, (FLOOR, 0.0)))
        values = {0.0: at_threshold}

        def sigma(e):
            if e not in values:
                values[e] = block.sigma(e, k)
            return values[e]

        # With dV/dE negative the level lies above the k-th eigenvalue of
        # H(0); lower the bracket only if that ordering fails.
        lo = lower
        while sigma(lo) <= 0:
            lo = min(2 * lo, lo - 1e-3)
            if lo < FLOOR:
                raise ValueError(f"no lower bracket for level {k + 1} at Lambda={cutoff:g} GeV")
        e = brentq(sigma, lo, 0.0, xtol=ROOT_TOL)
        b, s = block.scaled(e)
        first = max(0, k - 1)
        vals, vecs = eigh(b, subset_by_index=(first, k + 1), overwrite_a=True, check_finite=False)
        j = k - first
        gap = float(np.min(abs(vals[j] - np.delete(vals, j))))
        if abs(vals[j]) > 1e-8 or gap <= MIN_GAP:
            raise ValueError(f"level {k + 1} at Lambda={cutoff:g} GeV not isolated: {vals}")
        wave = vecs[:, j] * s
        wave /= np.linalg.norm(wave)
        return Level(cutoff, k, e, float(wave[0::2] @ wave[0::2]), gap)


def critical(lib, dll, params, n, lo, hi, panel_nodes):
    """Cutoff where the n-th scaled threshold eigenvalue changes sign."""
    return brentq(lambda c: threshold(lib, dll, params, c, panel_nodes)[0][n], lo, hi, xtol=CUTOFF_TOL)


def doubled_bracket(lib, dll, params, level):
    with model(lib, params, **strict(params, level.cutoff, panel_nodes=2 * params.panel_nodes)) as (handle, p):
        block = Block(Grid(lib, dll, handle, p, (FLOOR, 0.0)))
        h = POS_TOL / 1e3
        return block.sigma(level.energy - h, level.k), block.sigma(level.energy + h, level.k)


def full_determinant(lib, params, fit, level):
    """Full D~ with bare states, contact and g_lat: a different assembly and solver."""
    changes = strict(params, fit["cutoff_GeV"], g=params.g, contact=fit["C_GeV^-2"], v0=fit["V0_GeV"],
                     panel_nodes=2 * params.panel_nodes)
    with model(lib, params, **changes) as (handle, _):
        try:
            return full_root(lib, handle, level.energy, POS_TOL / 1e3)
        except ValueError:
            return None


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colours = ("#13688c", "#c8553d", "#6a8d2f")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), layout="constrained")
    full, zoom = axes
    for ax, top in ((full, np.inf), (zoom, 5.1)):
        ax.axhline(0, color="0.4", lw=1, ls=":")
        for n, c in enumerate(data["critical_cutoffs_GeV"]):
            if c > top:
                continue
            x, y = zip(*[(r["cutoff_GeV"], v["E_MeV"]) for r in data["scan"] for v in r["levels"] if v["level"] == n + 1])
            ax.plot([c, *x], [0, *y], "o-", color=colours[n], lw=1.6, ms=3,
                    label=rf"level {n + 1}: bound for $\Lambda>{c:.3f}$ GeV")
            ax.plot(c, 0, "D", color=colours[n], mfc="white", ms=6)
    full.axvspan(3, 5, color="0.9", zorder=0, label=r"matched $1^{++}$ cutoffs")
    full.set(xlim=(CUTOFFS[0] - 0.2, CUTOFFS[-1] + 0.2), xlabel=r"Cutoff $\Lambda$ (GeV)",
             ylabel=r"$E=M-2\bar m_B$ (MeV)", title=r"Isolated $(s_H,j_\ell)=(1,3)$ block, strict HQSS")
    full.legend(loc="lower left", frameon=False)
    shown = [v["E_MeV"] for r in data["scan"] if 2.9 <= r["cutoff_GeV"] <= 5.1 for v in r["levels"]]
    last = data["matched"][-1]["cutoff_GeV"]
    for m in data["matched"]:
        zoom.axvline(m["cutoff_GeV"], color="0.6", lw=0.8, ls="--")
        text = rf"$C={m['C_GeV^-2']:+.2f}\ \mathrm{{GeV}}^{{-2}}$" "\n" rf"$V_0={m['V0_MeV']:.2f}$ MeV"
        if not m["levels"]:
            text += "\nno bound level"
        right = m["cutoff_GeV"] == last
        zoom.annotate(text, (m["cutoff_GeV"], 0), (-4, -45) if right else (4, -10), textcoords="offset points",
                      fontsize=8, va="top", ha="right" if right else "left", color="0.3")
        for v in m["levels"]:
            zoom.plot(m["cutoff_GeV"], v["full_determinant_E_MeV"], "o", ms=9, mfc="none", mec="black")
    zoom.plot([], [], "o", ms=9, mfc="none", mec="black", label=r"full $\tilde D$: fitted $C,V_0$; $g_{\rm lat}$")
    zoom.set(xlim=(2.9, 5.1), ylim=(1.08 * min(shown), 0.12 * -min(shown)), xlabel=r"Cutoff $\Lambda$ (GeV)",
             ylabel=r"$E=M-2\bar m_B$ (MeV)", title=r"Matched cutoffs, fitted $C(\Lambda),V_0(\Lambda)$")
    zoom.legend(loc="lower left", frameon=False)
    for ax in axes:
        ax.grid(alpha=0.15)
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--plot-only", action="store_true", help="render the saved scan without solving it again")
    args = parser.parse_args()
    output = STEM.with_suffix(".json")
    if args.plot_only:
        plot(json.loads(output.read_text()))
        return
    lib = library(args.library)
    baseline = json.loads((RESULTS / "g-trajectories-2pp.json").read_text())
    params = Params(**(baseline["params"] | {"mu_pv": float("nan")}))
    records = json.loads(FITS.read_text())
    check(records["m_b_GeV"] == params.m_b and records["panel_nodes"] == params.panel_nodes,
          "fixed-m_b 1++ refits share m_b and the production quadrature")
    fits = {r["cutoff_GeV"]: r for r in records["fits"]}
    check(not U13[:, S_WAVE].any(), "both (1,3) rows of U vanish in VV(5S2): C, V0 and g drop out of the block")
    mbar = masses(params, 0.0)["m_B"]
    origin, mu = 2e3 * mbar, mbar / 2
    nodes = params.panel_nodes

    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        rows = list(pool.map(lambda c: threshold(lib, dll, params, c, nodes), CUTOFFS))
        check(all(s[-1] > 0 for s, _ in rows), "every threshold count lies within the four lowest modes")
        counts = [int(np.sum(s < 0)) for s, _ in rows]
        print(f"INFO bound (1,3) levels at threshold: {dict(zip(CUTOFFS.tolist(), counts))}", flush=True)
        jobs = [(c, k, s[k], raw[k]) for c, (s, raw) in zip(CUTOFFS, rows) for k in range(int(np.sum(s < 0)))]
        found = list(pool.map(lambda job: solve(lib, dll, params, *job), jobs))
        levels = {c: [v for v in found if v.cutoff == c] for c in CUTOFFS}

        steps = [(a, b, min(na, nb), nb - na) for (a, na), (b, nb) in pairwise(zip(CUTOFFS, counts)) if na != nb]
        check(all(d == 1 for *_, d in steps), f"levels only enter, one per cutoff step: {steps}")
        crit = list(pool.map(lambda s: critical(lib, dll, params, s[2], s[0], s[1], nodes), steps))
        crit_doubled = list(pool.map(lambda c: critical(lib, dll, params, c[1][2], c[0] - .01, c[0] + .01, 2 * nodes),
                                     zip(crit, steps)))
        for n, (c, d) in enumerate(zip(crit, crit_doubled)):
            check(abs(d - c) < CUTOFF_BAR, f"level {n + 1} reaches threshold at Lambda={c:.9f} GeV; "
                  f"doubled nodes {d:.9f} GeV (|dLambda|={abs(d - c):.3g} GeV)")

        anchor = json.loads((RESULTS / "baseline-2pp-hyperfine.json").read_text())["hqss"]["E_MeV"]
        err = abs(1e3 * levels[4.0][0].energy - anchor)
        check(err < POS_TOL, f"Lambda=4: level 1 reproduces the Note 08 hyperfine endpoint {anchor:.9f} MeV: |dE|={err:.3g} MeV")

        tests = [(fits[c], v) for c in sorted(fits) for v in levels[c]]
        roots = list(pool.map(lambda t: full_determinant(lib, params, *t), tests))
        empty = [c for c in sorted(fits) if not levels[c]]
        empty_doubled = list(pool.map(lambda c: threshold(lib, dll, params, c, 2 * nodes)[0][0], empty))
        far = [v for c in DOUBLED for v in levels[c]]
        brackets = list(pool.map(lambda v: doubled_bracket(lib, dll, params, v), far))

    for (fit, v), e in zip(tests, roots):
        check(e is not None and abs(1e3 * (e - v.energy)) < POS_TOL,
              f"Lambda={v.cutoff:g}: full D~ with C={fit['C_GeV^-2']:+.6f} GeV^-2, V0={1e3 * fit['V0_GeV']:.5f} MeV, "
              f"g_lat on doubled nodes brackets level {v.k + 1} at {1e3 * v.energy:.9f} MeV"
              + ("" if e is None else f": |dE|={1e3 * abs(e - v.energy):.3g} MeV"))
    for c, s in zip(empty, empty_doubled):
        check(s > 0, f"Lambda={c:g}: no (1,3) bound level on doubled nodes either (lowest scaled mode {s:.6f})")
    for v, (lo, hi) in zip(far, brackets):
        check(lo > 0 > hi, f"Lambda={v.cutoff:g}: doubled nodes bracket level {v.k + 1} at {1e3 * v.energy:.6f} MeV "
              f"within {POS_TOL:g} MeV")

    scan = [{"cutoff_GeV": c, "count": n, "threshold_scaled_eigenvalues": s.tolist(),
             "threshold_unscaled_eigenvalues_MeV": (1e3 * raw).tolist(),
             "levels": [v.record(origin, mu) for v in levels[c]]}
            for c, n, (s, raw) in zip(CUTOFFS.tolist(), counts, rows)]
    matched = []
    for c in sorted(fits):
        out = [v.record(origin, mu) | {"full_determinant_E_MeV": 1e3 * e}
               for (fit, v), e in zip(tests, roots) if v.cutoff == c]
        matched.append({"cutoff_GeV": c, "C_GeV^-2": fits[c]["C_GeV^-2"], "V0_MeV": 1e3 * fits[c]["V0_GeV"],
                        "g_MeV": 1e3 * params.g, "levels": out})
    data = {"block": "(s_H,j_l)=(1,3): rows (1,3)D, (1,3)G of U; C channel order PP, PV, VV(S,D,D,G)",
            "U13": U13.tolist(), "mbar_GeV": mbar, "threshold_MeV": origin, "reduced_mass_GeV": mu,
            "ome": {"g_b": params.g_b, "f_pi_GeV": params.f_pi, "m_pi_GeV": params.m_pi, "m_eta_GeV": params.m_eta},
            "panel_length_GeV": params.panel_length, "panel_nodes": nodes,
            "critical_cutoffs_GeV": crit, "critical_cutoffs_doubled_GeV": crit_doubled,
            "matched": matched, "scan": scan,
            "doubled_brackets": [{"cutoff_GeV": v.cutoff, "level": v.k + 1, "scaled_mode_at_E_minus_plus": list(b)}
                                 for v, b in zip(far, brackets)]}
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    plot(data)
    for r in scan:
        if r["cutoff_GeV"] in (3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0, 12.0):
            print(f"INFO Lambda={r['cutoff_GeV']:g}: " + "; ".join(
                f"level {v['level']}: E={v['E_MeV']:.4f} MeV, D={100 * v['D_fraction']:.3f}%" for v in r["levels"]),
                flush=True)


if __name__ == "__main__":
    main()

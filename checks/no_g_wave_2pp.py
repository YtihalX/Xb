# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""2++ bound states with the B*B*(5G2) channel removed (TODO.md, first item).

Run: uv run --script checks/no_g_wave_2pp.py [libxb.so] [--workers N] [--plot-only]
The five-channel problem is the six-channel momentum matrix of the census
(checks/baseline_2pp_cutoff_census.py) with every row and column of the G-wave
channel deleted: the G channel is absent, not only its OME. Inputs: the archived
baseline and shallow C, V0 at Lambda=4 GeV, and the fixed-m_b 1++ refits C(Lambda),
V0(Lambda) stored in the census at Lambda=3-5 GeV; g_lat, N=4, physical masses, no
projector. Bound states are counted by Sylvester inertia between the census floor
and B Bbar and solved from their sorted eigenvalue, as in the census.
Checks: with the G channel kept, the same code reproduces the archived census at 4
and 5 GeV and the archived shallow search; on doubled nodes the counts at the floor
and at threshold agree and the inertia count brackets every root within POS_TOL.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import library
from baseline_2pp_cutoff import Bound
from baseline_2pp_cutoff_census import CHANNELS, FLOOR, SECTORS, TOP, U, Census, composition, dominant
from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Grid, bridge, check, model
from baseline_compact import Params
import numpy as np

STEM = RESULTS / "no-g-wave-2pp"
CENSUS = RESULTS / "baseline-2pp-cutoff-census.json"
G = CHANNELS.index("B*B*(5G2)")


class NoG:
    """The census grid restricted to the channels in `keep` (all six when keep is None)."""

    def __init__(self, grid, keep=None):
        self.grid = grid
        nq = len(grid.q)
        mask = np.ones(6, bool) if keep is None else np.isin(np.arange(6), keep)
        self.mask, self.rows = mask, np.flatnonzero(np.tile(mask, nq))
        for name in ("q", "s", "bare", "bb", "contact", "n_bare"):
            setattr(self, name, getattr(grid, name))
        self.free, self.columns = grid.free[self.rows], grid.columns[self.rows]

    def matrix(self, e):
        return np.asfortranarray(self.grid.matrix(e)[np.ix_(self.rows, self.rows)])

    def full(self, v):
        """Six-channel weighted vector with zeros in the removed channels."""
        out = np.zeros((len(self.q), 6))
        out[:, self.mask] = v.reshape(len(self.q), -1)
        return out.ravel()


def weights(pencil, grid, state):
    """Census residue weights; the two-meson part embedded in the six-channel layout."""
    n, nb = pencil.size, len(grid.bare)
    v, c = state.vector[:n], state.vector[n:n + nb]
    e = state.energy
    h = min(2e-5, (pencil.bb - e) / 4)
    slope = (grid.matrix(e + h) - grid.matrix(e - h)) / (2 * h)
    derivative = -float(v @ (slope @ v)) - float(v @ v)
    norm = float(c @ c) + float(v @ v) + derivative
    radial = grid.full(v).reshape(-1, 6)
    sector = ((radial @ U.T)**2).sum(axis=0) / float(v @ v)
    blocks = {"(1, 1)": sector[[0, 1]].sum(), "(1, 2)": sector[2], "(1, 3)": sector[[3, 4]].sum(), "(0, 2)": sector[5]}
    return {"P_bb": float(c @ c) / norm, "P_OME_derivative": derivative / norm,
            "channel_weights": dict(zip(CHANNELS, ((radial**2).sum(axis=0) / norm).tolist(), strict=True)),
            "conditional_sector_shares": dict(zip(SECTORS, sector.tolist(), strict=True)),
            "conditional_block_shares": {k: float(x) for k, x in blocks.items()}}


def spectrum(lib, dll, p, fit, keep, pool, *, label):
    """Bound states below B Bbar for one input set; doubled-node counts bracket every root."""
    origin, g = 2e3 * p.m_Bstar, p.g
    with model(lib, p, **fit) as (handle, current):
        grid = NoG(Grid(lib, dll, handle, current, (FLOOR, 0.0)), keep)
        pencil = Bound(grid, current)
        survey = Census(pencil, g, pool)
        bb, top = pencil.bb, pencil.bb - TOP
        found = list(pool.map(survey.solve, survey.brackets(top)))
        info = list(pool.map(lambda s: weights(pencil, grid, s[0]), found))
        counts = [survey.raw[e] - survey.offset for e in (FLOOR, top)]
    energies = [s.energy for s, _ in found]
    with model(lib, p, panel_nodes=2 * p.panel_nodes, **fit) as (handle, current):
        doubled = Census(Bound(NoG(Grid(lib, dll, handle, current, (FLOOR, 0.0)), keep), current), g, pool)
        w = POS_TOL / 1e3
        probes = [FLOOR, top, *(x for e in energies for x in (e - w, min(e + w, top)))]
        raw = doubled.count(probes)
        d_counts = [n - doubled.offset for n in raw[:2]]
        steps = [b - a for a, b in zip(raw[2::2], raw[3::2], strict=True)]
    check(d_counts == counts, f"{label}: doubled-node counts at floor and threshold {d_counts} equal {counts}")
    for e, step in zip(energies, steps, strict=True):
        check(step == 1, f"{label}: doubled-node inertia brackets M={origin + 1e3 * e:.6f} MeV within {POS_TOL:g} MeV")
    levels = [{"M_MeV": origin + 1e3 * s.energy, "M_minus_BB_MeV": 1e3 * (s.energy - bb), "scaled_gap": gap} | x
              for (s, gap), x in zip(found, info, strict=True)]
    return {"count_below_floor": counts[0], "count_below_BB": counts[1], "levels": levels}


def show(label, levels):
    print(f"INFO {label}: " + "; ".join(
        f"{v['M_MeV']:.4f} MeV (P_bb={100 * v['P_bb']:.2f}%, {dominant(v)}, "
        f"(1,3)D={100 * v['conditional_sector_shares']['(1,3)D']:.2f}%)" for v in levels), flush=True)


def same(label, ours, ref, tol=POS_TOL):
    ok = len(ours) == len(ref) and all(abs(a - b) < tol for a, b in zip(ours, ref))
    check(ok, f"{label}: six-channel reproduction of {len(ref)} archived masses within {tol:g} MeV"
          + (f" (max {max(abs(a - b) for a, b in zip(ours, ref)):.2g})" if len(ours) == len(ref) else f" (got {len(ours)})"))


def archived(name):
    with (XB2C / f"results/{name}-2pp.jsonl").open() as f:
        params = json.loads(next(f))["params"]
    return Params(**(params | {"mu_pv": float("nan")}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.plot_only:
        plot(json.loads(STEM.with_suffix(".json").read_text()))
        return
    lib = library(args.library)
    census = json.loads(CENSUS.read_text())
    no_g = [c for c in range(6) if c != G]
    out = {"removed_channel": CHANNELS[G], "floor_from_VV_GeV": FLOOR, "channels": CHANNELS, "sectors": SECTORS}
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        fixed = {}
        for name in ("baseline", "shallow"):
            p = archived(name)
            fit = {"cutoff": p.cutoff, "contact": p.contact, "v0": p.v0}
            six = spectrum(lib, dll, p, fit, None, pool, label=f"{name} 4 GeV, six channels")
            ref = [r["mass_MeV"] for r in json.loads((RESULTS / f"{name}-2pp-compact.json").read_text())]
            window = [v["M_MeV"] for v in six["levels"] if v["M_MeV"] > 2e3 * p.m_Bstar - 800]
            same(f"{name} 4 GeV", window, ref)
            five = spectrum(lib, dll, p, fit, no_g, pool, label=f"{name} 4 GeV, no G")
            show(f"{name} 4 GeV six channels", six["levels"])
            show(f"{name} 4 GeV no G", five["levels"])
            fixed[name] = {"C_GeV^-2": p.contact, "V0_MeV": 1e3 * p.v0, "cutoff_GeV": p.cutoff,
                           "six_channels": six, "no_G": five}
        p = archived("baseline")
        rows = []
        for row in census["cutoffs"]:
            fit = {"cutoff": row["cutoff_GeV"], "contact": row["C_GeV^-2"], "v0": row["V0_MeV"] / 1e3}
            lam = row["cutoff_GeV"]
            if lam in (4.0, 5.0):
                six = spectrum(lib, dll, p, fit, None, pool, label=f"refit {lam:g} GeV, six channels")
                same(f"census {lam:g} GeV", [v["M_MeV"] for v in six["levels"]], [v["M_MeV"] for v in row["levels"]])
            five = spectrum(lib, dll, p, fit, no_g, pool, label=f"refit {lam:g} GeV, no G")
            show(f"refit {lam:g} GeV no G", five["levels"])
            rows.append({"cutoff_GeV": lam, "C_GeV^-2": row["C_GeV^-2"], "V0_MeV": row["V0_MeV"],
                         "six_channel_census": row["levels"]} | five)
    out |= {"threshold_BB_MeV": 2e3 * p.m_B, "fixed_4GeV": fixed, "refits": rows}
    STEM.with_suffix(".json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    plot(out)


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    bb = data["threshold_BB_MeV"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), layout="constrained")
    for ax, (lo, hi) in zip(axes, ((9850, 10575), (10385, 10565)), strict=True):
        for key, marker, dx, label in (("six_channel_census", "o", -.03, "six channels (census)"),
                                       ("levels", "x", .03, r"no $B^*\bar B^*(^5G_2)$")):
            pts = [(r["cutoff_GeV"] + dx, v["M_MeV"], 100 * v["P_bb"]) for r in data["refits"] for v in r[key]
                   if lo < v["M_MeV"] < hi]
            x, y, c = zip(*pts)
            sc = ax.scatter(x, y, c=c, cmap="viridis", vmin=0, vmax=100, marker=marker, s=40,
                            edgecolors="black" if marker == "o" else None, linewidths=.5, label=label)
        ax.axhline(bb, color="0.4", lw=1, ls="--")
        ax.set(xlim=(2.88, 5.12), ylim=(lo, hi), xlabel=r"Cutoff $\Lambda$ (GeV)", ylabel=r"$M$ (MeV)")
        ax.ticklabel_format(axis="y", useOffset=False)
        ax.grid(alpha=.15)
    axes[0].set_title(r"$2^{++}$ bound states, $C(\Lambda),V_0(\Lambda)$ from $1^{++}$; $g_{\rm lat}$")
    axes[1].set_title(r"Near $B\bar B$")
    axes[1].legend(loc="lower left", frameon=False, fontsize=8)
    fig.colorbar(sc, ax=axes, label=r"$\mathcal{P}_{\bar bb}$ (%)", shrink=.7)
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()

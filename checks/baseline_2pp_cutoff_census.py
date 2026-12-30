# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Every baseline 2++ bound state versus cutoff, with the fixed-m_b 1++ refits.

Run: uv run --script checks/baseline_2pp_cutoff_census.py [libxb.so] [--plot-only]
Note 08 continued only the near-threshold pair and the g=0 target. Here every
cutoff from 3 to 5 GeV in 0.25 GeV steps takes C(Lambda), V0(Lambda) from the
fixed-m_b 1++ fit (stored at 3, 4, 5 GeV; refitted elsewhere, as Note 08 did
along its path), with g_lat and physical masses. Count bound states by Sylvester
inertia of the free-propagator-scaled matrix with explicit bare amplitudes
between FLOOR and B Bbar, isolate each by bisection in that count, and solve it
from its sorted eigenvalue. Report residue weights and the two-meson shares in
the HQSS recoupled basis. Independent routes: the full xb_det on doubled nodes
brackets every root, and doubled-node counts at the floor and at threshold agree.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import OUTPUT as FITS, fit, full_root, inputs, library
from baseline_2pp_cutoff import Bound, table_fit
from baseline_2pp_hyperfine import BLOCKS, MIN_GAP
from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Grid, bridge, check, model
from hqss_2pp import HEAVY_2PP, PARTICLE_2PP, PHASE_2PP, rotation
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq

STEM = RESULTS / "baseline-2pp-cutoff-census"
CUTOFFS = np.arange(12, 21) / 4  # GeV: the matched 1++ range of Note 08
FLOOR = -60.0  # GeV from 2 m_B*
TOP = 1e-7  # GeV below B Bbar: the threshold count
ROOT_TOL = 5e-13  # GeV
SPLIT_TOL = 1e-9  # GeV: two roots closer than this are not resolved
MODES = 24  # lowest eigenvalues computed for a count; the last must be positive
SCAN = np.r_[-40, -20, -10, -6, -3, np.linspace(-2, -.3, 18), np.linspace(-.3, 0, 60)[1:]]
CHANNELS = ("BB(1D2)", "BB*(3D2)", "B*B*(5S2)", "B*B*(1D2)", "B*B*(5D2)", "B*B*(5G2)")
SECTORS = ("(1,1)S", "(1,1)D", "(1,2)D", "(1,3)D", "(1,3)G", "(0,2)D")
# HEAVY_2PP rows; legacy columns VV(S,D,D,G), PV, PP mapped to the C order.
U = np.array(rotation(2, PARTICLE_2PP, HEAVY_2PP, PHASE_2PP), dtype=float)[:, [5, 4, 0, 1, 2, 3]]


class Census:
    def __init__(self, pencil, g, pool):
        self.pencil, self.g, self.pool = pencil, g, pool
        # With C>0 the contact auxiliary of the large-|C| chart adds one
        # negative direction (Bound.pick); raw counts index sorted modes.
        self.offset = int(pencil.aux and pencil.grid.contact > 0)
        self.raw = {}

    def _negative(self, e):
        a, _ = self.pencil.matrix(e, self.g)
        vals = eigvalsh(a, subset_by_index=(0, MODES - 1), overwrite_a=True, check_finite=False)
        if vals[-1] <= 0:
            raise ValueError(f"more than {MODES - 1} negative modes at E={e:g} GeV")
        return int(np.count_nonzero(vals < 0))

    def count(self, es):
        new = [e for e in dict.fromkeys(es) if e not in self.raw]
        self.raw.update(zip(new, self.pool.map(self._negative, new)))
        return [self.raw[e] for e in es]

    def brackets(self, top):
        es = [FLOOR, *SCAN[(SCAN > FLOOR) & (SCAN < top)], top]
        self.count(es)
        out = [(a, b) for a, b in pairwise(es) if self.raw[b] != self.raw[a]]
        while wide := [(a, b) for a, b in out if self.raw[b] - self.raw[a] > 1]:
            if min(b - a for a, b in wide) < SPLIT_TOL:
                raise ValueError(f"unresolved roots in {wide}")
            mids = [(a + b) / 2 for a, b in wide]
            self.count(mids)
            split = {ab: [(ab[0], m), (m, ab[1])] for ab, m in zip(wide, mids, strict=True)}
            out = [s for ab in out for s in split.get(ab, [ab]) if self.raw[s[1]] != self.raw[s[0]]]
        check(all(self.raw[b] >= self.raw[a] for a, b in pairwise(sorted(self.raw))),
              f"Lambda={self.pencil.cutoff:g}: count of negative modes never falls with E ({len(self.raw)} energies)")
        return out

    def solve(self, bracket):
        lo, hi = bracket
        k, pencil = self.raw[lo], self.pencil
        e = brentq(lambda z: pencil.value(z, self.g, k), lo, hi, xtol=ROOT_TOL)
        a, scale = pencil.matrix(e, self.g)
        first = max(0, k - 1)
        vals, vecs = eigh(a, subset_by_index=(first, k + 1), overwrite_a=True, check_finite=False)
        j = k - first
        gap = float(np.min(abs(vals[j] - np.delete(vals, j))))
        if abs(vals[j]) > 1e-8 or gap <= MIN_GAP:
            raise ValueError(f"root at E={e:g} GeV not isolated: {vals}")
        return pencil.state(e, vecs[:, j], scale, k), gap


def composition(pencil, state):
    """Residue weights: N = |c|^2 + |v|^2 - v.S V' S.v with the weighted two-meson part v."""
    n, e = pencil.size, state.energy
    v, c = state.vector[:n], state.vector[n:]
    h = min(2e-5, (pencil.bb - e) / 4)
    slope = (pencil.grid.matrix(e + h) - pencil.grid.matrix(e - h)) / (2 * h)  # S V' S - 1
    derivative = -float(v @ (slope @ v)) - float(v @ v)
    norm = float(c @ c) + float(v @ v) + derivative
    radial = v.reshape(-1, 6)
    channel = (radial**2).sum(axis=0) / norm
    sector = ((radial @ U.T)**2).sum(axis=0) / float(v @ v)
    return {"P_bb": float(c @ c) / norm, "P_OME_derivative": derivative / norm,
            "channel_weights": dict(zip(CHANNELS, channel.tolist(), strict=True)),
            "conditional_sector_shares": dict(zip(SECTORS, sector.tolist(), strict=True)),
            "conditional_block_shares": {str(b): float(sector[list(rows)].sum()) for b, rows in BLOCKS.items()}}


def census(lib, dll, p, row, pool):
    origin, g = 2e3 * p.m_Bstar, p.g
    with model(lib, p, **table_fit(row)) as (handle, current):
        pencil = Bound(Grid(lib, dll, handle, current, (FLOOR, 0.0)), current)
        bb, survey = pencil.bb, Census(pencil, g, pool)
        top = bb - TOP
        found = list(pool.map(survey.solve, survey.brackets(top)))
        weights = list(pool.map(lambda s: composition(pencil, s[0]), found))
        floor_count, top_count = (survey.raw[e] - survey.offset for e in (FLOOR, top))
    levels = [{"M_MeV": origin + 1e3 * s.energy, "M_minus_BB_MeV": 1e3 * (s.energy - bb), "scaled_gap": gap} | w
              for (s, gap), w in zip(found, weights, strict=True)]
    energies = [s.energy for s, _ in found]
    with model(lib, p, panel_nodes=2 * p.panel_nodes, **table_fit(row)) as (handle, current):
        doubled = Census(Bound(Grid(lib, dll, handle, current, (FLOOR, 0.0)), current), g, pool)
        doubled_counts = [n - doubled.offset for n in doubled.count([FLOOR, top])]

        def root(i):
            e = energies[i]
            near = [abs(e - f) for j, f in enumerate(energies) if j != i]
            width = min(POS_TOL / 1e3, (bb - e) / 4, *(d / 4 for d in near))
            try:
                return full_root(lib, handle, e, width)
            except ValueError:
                return None

        roots = list(pool.map(root, range(len(energies))))
    for level, e, f in zip(levels, energies, roots, strict=True):
        check(f is not None and abs(1e3 * (f - e)) < POS_TOL,
              f"Lambda={row['cutoff_GeV']:g}: full D~ on doubled nodes brackets M={level['M_MeV']:.6f} MeV"
              + ("" if f is None else f" (|dM|={1e3 * abs(f - e):.2g} MeV)"))
        level["doubled_node_shift_MeV"] = None if f is None else 1e3 * (f - e)
    check(doubled_counts == [floor_count, top_count],
          f"Lambda={row['cutoff_GeV']:g}: doubled-node counts below the floor and at threshold "
          f"{doubled_counts} equal {[floor_count, top_count]}")
    return {"cutoff_GeV": row["cutoff_GeV"], "C_GeV^-2": row["C_GeV^-2"], "V0_MeV": 1e3 * row["V0_GeV"],
            "fit_1pp_residuals_MeV": row["residuals_MeV"], "fit_1pp_matched": row["matched"],
            "count_below_floor": floor_count, "count_below_BB": top_count, "levels": levels}


def dominant(level):
    if level["P_bb"] > .5:
        return "compact"
    shares = level["conditional_block_shares"]
    return max(shares, key=shares.get)


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    markers = {"compact": "o", "(1, 1)": "D", "(1, 3)": "s", "(1, 2)": "^", "(0, 2)": "v"}
    labels = {"compact": r"$\mathcal{P}_{\bar bb}>50\%$"} | {
        b: rf"two-meson part mostly $(s_{{\bar bb}},J_\ell)={b.replace(' ', '')}$" for b in markers if b != "compact"}
    bb = data["threshold_BB_MeV"]
    floor = 9850  # MeV: the spurious deep levels lie below
    panels = ((9850, 10575, rf"$2^{{++}}$ bound states above {floor} MeV"), (10385, 10565, r"Near $B\bar B$"),
              (10517.5, 10522.5, r"Zoom: $(1,1)$-dominated level"), (10547.4, 10548.7, r"Zoom: $3P$-dominated level"))
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.4), layout="constrained")
    # Adiabatic order at the sampled cutoffs: rank from the lowest level above the floor.
    ranks = {}
    for row in data["cutoffs"]:
        for r, v in enumerate(w for w in row["levels"] if w["M_MeV"] > floor):
            ranks.setdefault(r, []).append((row["cutoff_GeV"], v["M_MeV"]))
    for ax, (lo, hi, title) in zip(axes.flat, panels, strict=True):
        if lo < bb < hi:
            ax.axhline(bb, color="0.4", lw=1, ls="--")
            ax.text(5.08, bb + .004 * (hi - lo), r"$B\bar B$", ha="right", va="bottom", fontsize=9, color="0.3")
        for points in ranks.values():
            ax.plot(*zip(*points), color="0.7", lw=1, zorder=1)
        for kind, marker in markers.items():
            pts = [(row["cutoff_GeV"], v["M_MeV"], 100 * v["P_bb"]) for row in data["cutoffs"]
                   for v in row["levels"] if dominant(v) == kind and lo < v["M_MeV"] < hi]
            if pts:
                x, y, c = zip(*pts)
                sc = ax.scatter(x, y, c=c, cmap="viridis", vmin=0, vmax=100, marker=marker, s=44,
                                edgecolors="black", linewidths=.5, zorder=3, label=labels[kind])
        ax.set(xlim=(2.88, 5.12), ylim=(lo, hi), xlabel=r"Cutoff $\Lambda$ (GeV)", ylabel=r"$M$ (MeV)", title=title)
        ax.grid(alpha=.15)
        ax.ticklabel_format(axis="y", useOffset=False)
    axes[0, 0].text(.03, .7, r"$C(\Lambda),V_0(\Lambda)$ from the fixed-$m_b$ $1^{++}$ fits; $g_{\rm lat}$",
                    transform=axes[0, 0].transAxes, fontsize=8, color="0.3")
    axes[0, 1].legend(loc="lower left", frameon=False, fontsize=8)
    fig.colorbar(sc, ax=axes, label=r"compact weight $\mathcal{P}_{\bar bb}$ (%)", shrink=.6)
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--plot-only", action="store_true", help="render the saved census without solving it again")
    args = parser.parse_args()
    output = STEM.with_suffix(".json")
    if args.plot_only:
        plot(json.loads(output.read_text()))
        return
    lib = library(args.library)
    p, cm = inputs()
    records = json.loads(FITS.read_text())
    check(records["m_b_GeV"] == p.m_b and records["panel_nodes"] == p.panel_nodes,
          "fixed-m_b 1++ refits share m_b and the production quadrature")
    fits = {r["cutoff_GeV"]: r for r in records["fits"]}
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        for c in CUTOFFS.tolist():
            if c not in fits:
                fits[c] = fit(lib, p, cm, c, pool, predicted=False)
        rows = []
        for c in CUTOFFS.tolist():
            rows.append(census(lib, dll, p, fits[c], pool))
            print(f"INFO Lambda={c:g}: below floor {rows[-1]['count_below_floor']}; " + "; ".join(
                f"{v['M_MeV']:.4f} MeV (P_bb={100 * v['P_bb']:.2f}%, {dominant(v)})" for v in rows[-1]["levels"]),
                flush=True)
    data = {"threshold_BB_MeV": 2e3 * p.m_B, "g_MeV": 1e3 * p.g,
            "m_b_GeV": p.m_b, "panel_nodes": p.panel_nodes, "floor_from_VV_GeV": FLOOR,
            "channels": CHANNELS, "sectors": SECTORS, "U": U.tolist(), "cutoffs": rows}
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    plot(data)


if __name__ == "__main__":
    main()

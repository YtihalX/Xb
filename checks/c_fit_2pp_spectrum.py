# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""2++ spectrum and compositions at the 1++-fitted C and at the Delta M minimum of c_fit_2pp.py.

Run: uv run --script checks/c_fit_2pp_spectrum.py [libxb.so] [--workers N] [--plot-only]
Six channels, Lambda=4 GeV, g_lat, N=4, no projector, V0 fixed at each fit. Levels below B Bbar from
the census machinery of no_g_wave_2pp.py (inertia count, doubled-node bracket); weights are the
census residue weights: P_bb, the OME energy-derivative part, and the two-meson norm in HQSS blocks.
Check: the nearest-pole masses equal those stored in c-fit-2pp.json within 0.1 MeV.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import library
from baseline_2pp_projection import RESULTS, XB2C, bridge, check
from no_g_wave_2pp import archived, spectrum
import numpy as np

STEM = RESULTS / "c-fit-2pp-spectrum"
BLOCKS = ["(1, 1)", "(1, 2)", "(1, 3)", "(0, 2)"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=24)
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if not args.plot_only:
        fit = json.loads((RESULTS / "c-fit-2pp.json").read_text())
        lib, out = library(args.library), {"PDG_MeV": fit["PDG_MeV"], "cases": []}
        with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
            dll = bridge(args.library.resolve(), build)
            for name in ("baseline", "shallow"):
                p = archived(name)
                recs = fit["cases"][name]["records"]
                for label, r in (("1++ fit", recs[0]), ("min Delta M", next(x for x in recs if x["label"].startswith("global")))):
                    s = spectrum(lib, dll, p, {"cutoff": p.cutoff, "contact": r["C_GeV^-2"], "v0": p.v0}, None, pool,
                                 label=f"{name} {label}")
                    masses = np.array([v["M_MeV"] for v in s["levels"]])
                    near = [masses[np.argmin(abs(masses - m))] for m in fit["PDG_MeV"]]
                    check(np.allclose(near, r["nearest_full_MeV"], atol=0.1), f"{name} {label}: nearest poles match c-fit-2pp.json")
                    out["cases"].append({"fit": name, "label": label, "C_GeV^-2": r["C_GeV^-2"], "Delta_M_MeV": r["Delta_M_MeV"],
                                         "nearest_MeV": near, "levels": s["levels"]})
                    for v in sorted(s["levels"], key=lambda v: -v["M_MeV"]):
                        two = 1 - v["P_bb"]
                        print(f"INFO {name} {label} C={r['C_GeV^-2']:.3f}: {v['M_MeV']:.2f} MeV  P_bb {100 * v['P_bb']:.1f}%  "
                              + "  ".join(f"{b} {100 * two * v['conditional_block_shares'][b]:.1f}%" for b in BLOCKS), flush=True)
        STEM.with_suffix(".json").write_text(json.dumps(out, indent=2) + "\n")
    plot(json.loads(STEM.with_suffix(".json").read_text()))


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cases = data["cases"]
    fig, ax = plt.subplots(figsize=(9, 6), layout="constrained")
    for i, c in enumerate(cases):
        prev = None
        for v in sorted(c["levels"], key=lambda v: v["M_MeV"]):
            if v["M_MeV"] < 9800:
                continue
            col = plt.cm.viridis(v["P_bb"])
            ax.hlines(v["M_MeV"], i - .35, i + .35, color=col, lw=3)
            y = v["M_MeV"] + (8 if prev is not None and v["M_MeV"] - prev < 5 else 0)  # lift a near-degenerate label
            ax.annotate(f"{100 * v['P_bb']:.0f}%", (i + .37, y), fontsize=7, va="center")
            prev = v["M_MeV"]
    for m in data["PDG_MeV"]:
        ax.axhline(m, color="red", lw=.8, ls=":")
    ax.axhline(10559.04, color="0.4", lw=1, ls="--")
    ax.set_xticks(range(len(cases)), [f"{c['fit']}\n{c['label']}\n$C={c['C_GeV^-2']:.2f}$\n$\\Delta M={c['Delta_M_MeV']:.1f}$ MeV"
                                       for c in cases])
    ax.set(xlim=(-.6, len(cases) - .2), ylabel=r"$M$ (MeV)",
           title=r"$2^{++}$ bound states (red dotted: PDG $\chi_{b2}(nP)$; dashed: $B\bar B$); label $\mathcal{P}_{\bar bb}$ (compact)")
    ax.ticklabel_format(axis="y", useOffset=False)
    fig.colorbar(plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(0, 100)), ax=ax, label=r"$\mathcal{P}_{\bar bb}$ (%)")
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)


if __name__ == "__main__":
    main()

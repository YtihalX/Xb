# /// script
# requires-python = ">=3.11"
# dependencies = ["matplotlib>=3.8"]
# ///
"""Plot the archived 2++ spectra without assigning poles to measured peaks."""

import argparse
import json
from math import hypot
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

RESULTS = Path(__file__).resolve().parents[1] / "results"
# PDG 2026, rpp2026-list-chi-b2-{1P,2P,3P}.pdf, p. 1. For 3P the
# 0.53 MeV systematic includes the Upsilon(3S) mass uncertainty.
MEASURED = [
    (1, 9912.21, hypot(0.26, 0.31)),
    (2, 10268.65, hypot(0.22, 0.50)),
    (3, 10524.02, hypot(0.57, 0.53)),
]
SEARCH_FLOOR = 9849.50  # MeV: lower end of the bound-state search reported in followup.tex
COLORS = {"bound": "#13688c", "resonance": "#6843a0", "removed": "0.55"}
STYLES = {"bound": "-", "resonance": "--", "removed": ":"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shallow", action="store_true", help="plot the shallow-$X_b$ transfer")
    parser.add_argument("--mol-projected", action="store_true",
                        help="plot the baseline with the 10547.72 MeV pole projected out")
    args = parser.parse_args()
    shallow, projected = args.shallow, args.mol_projected
    case = "shallow" if shallow else "baseline"
    with (RESULTS / f"{case}-2pp.jsonl").open() as source:
        header = json.loads(next(source))
        mass_origin = 2000 * header["params"]["m_Bstar"]
        if shallow:
            summary = json.loads(source.readlines()[-1])
            if summary["kind"] != "summary":
                raise ValueError("Expected a completed shallow search")
    if shallow:
        bound = sorted(1000 * p["M"] for p in summary["poles"] if p["sheet"] == "(+,+,+)")
        resonances = [p for p in summary["poles"] if p["sheet"] == "(-,-,+)"]
        if len(bound) != 5 or len(resonances) != 1 or len(summary["poles"]) != 6:
            raise ValueError("Expected five bound states and one resonance on (-,-,+)")
        resonance = resonances[0]
        levels = [(mass, f"{mass:.2f}", "bound") for mass in bound]
        mass, width = 1000 * resonance["M"], 1000 * resonance["Gamma"]
        levels.append((mass, rf"{mass:.2f}  ·  $\Gamma={width:.2f}$ MeV", "resonance"))
    elif projected:
        # Projector strength 10 GeV, frozen at g_lat; checks/baseline_2pp_mol_projection.py.
        data = json.loads((RESULTS / "baseline-2pp-mol-projection.json").read_text())
        variant = data["variants"]["10_frozen"]
        i = variant["g_MeV"].index(data["g_lat_MeV"])
        poles = sorted(r for rows in variant["bound"].values() for r in rows[i] if r[0] > SEARCH_FLOOR)
        if len(poles) != 4:
            raise ValueError("Expected four bound states above the search floor after the projection")
        levels = [(mass, f"{mass:.2f}  ·  {weight:.2%} compact", "bound") for mass, weight in poles]
        removed = data["target_M_MeV"]
        levels = sorted([*levels, (removed, f"{removed:.2f}  ·  projected out", "removed")])
    else:
        composition = json.loads((RESULTS / "baseline-2pp-compact.json").read_text())
        if len(composition) != 5:
            raise ValueError("Expected five archived refined poles with compact weights")
        poles = sorted((p["mass_MeV"], p["compact_weight"]) for p in composition)
        levels = [(mass, f"{mass:.2f}  ·  {weight:.2%} compact", "bound") for mass, weight in poles]

    fig, axes = plt.subplots(1, 2, figsize=(12, 6), layout="constrained")
    title = (
        r"$2^{++}$: shallow-$X_b$ poles and RPP values" if shallow
        else r"$2^{++}$: baseline with the 10547.72 MeV pole projected out" if projected
        else r"$2^{++}$: T matrix poles and RPP values"
    )
    fig.suptitle(title, fontsize=15)
    thresholds = list(
        zip(
            [r"$B\bar B$", r"$B\bar B^*$", r"$B^*\bar B^*$"],
            (mass_origin + 1000 * e for e in header["thresholds"]),
            strict=True,
        )
    )
    for ax, zoom in zip(axes, (False, True), strict=True):
        zoom_limits = (10510, 10667) if shallow else (10512, 10565)
        lo, hi = zoom_limits if zoom else (9850, 10710)
        ax.set(
            xlim=(-0.35, 2.45),
            ylim=(lo, hi),
            ylabel="Mass (MeV)",
            title=("Open-bottom threshold region" if shallow else "Zoomed in 3P region")
            if zoom else "Full spectrum",
        )
        ax.set_xticks([0, 1.4], ["Shallow-fit poles" if shallow else "Projected poles" if projected
                                 else "Baseline poles", "Experiment"])
        ax.yaxis.set_major_locator(ticker.MultipleLocator((25 if shallow else 10) if zoom else 200))
        ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:.0f}"))
        ax.spines[["top", "right"]].set_visible(False)
        for name, mass in thresholds:
            if lo < mass < hi:
                ax.axhline(mass, color="0.65", ls=":", lw=1, zorder=0)
                ax.annotate(
                    name,
                    (2.37, mass),
                    xytext=(0, 3),
                    textcoords="offset points",
                    ha="right",
                    color="0.32",
                    fontsize=9,
                )
        if shallow:
            offsets = (0, 0, 0, -6, 6, 0) if zoom else (0, 0, 0, -7, 7, 0)
        else:
            offsets = (0, 0, 0, -9, 9) if zoom else (0, 0, -16, -8, 11)
        for (mass, text, kind), dy in zip(levels, offsets, strict=True):
            if not lo < mass < hi:
                continue
            color = COLORS[kind]
            ax.hlines(mass, -0.16, 0.16, color=color, lw=2 if zoom else 2.6, ls=STYLES[kind])
            arrow = (
                {"arrowstyle": "-", "color": color, "lw": 0.75, "relpos": (0, 0.5)}
                if dy
                else None
            )
            ax.annotate(
                text,
                (0.17, mass),
                xytext=(9, dy),
                textcoords="offset points",
                ha="left",
                va="center",
                color=color,
                fontsize=9,
                arrowprops=arrow,
            )
        for n, mass, err in MEASURED:
            if lo < mass < hi:
                ax.errorbar(
                    1.4,
                    mass,
                    yerr=err,
                    fmt="o",
                    mfc="white",
                    mec="#983c27",
                    ecolor="#983c27",
                    capsize=3,
                    zorder=3,
                )
                text = rf"$\chi_{{b2}}({n}P)$" + (f"  {mass:.2f}" if zoom else "")
                ax.annotate(
                    text,
                    (1.4, mass),
                    xytext=(9, 0),
                    textcoords="offset points",
                    ha="left",
                    va="center",
                    color="#983c27",
                )
    if shallow:
        fig.supxlabel(
            r"Dashed: resonance on $(-,-,+)$. Solid: bound states. "
            "No spurious-pole projection applied in the tensor sector.",
            fontsize=9,
        )
    if projected:
        fig.supxlabel(
            r"Dotted grey: the projected-out baseline pole. Projector strength $\varepsilon=10$ GeV; "
            "all other parameters as in the baseline, no refit.",
            fontsize=9,
        )
    stem = RESULTS / f"{case}-2pp-{'mol-projected-' if projected else ''}spectrum"
    fig.savefig(stem.with_suffix(".png"), dpi=180)
    fig.savefig(stem.with_suffix(".pdf"))


if __name__ == "__main__":
    main()

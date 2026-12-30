# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "matplotlib>=3.8"]
# ///
"""All recorded double-projected branches on a common linear mass scale.

Run: uv run --script checks/plot_projected_spectrum.py
Inputs from projected_c_trajectories.py and the PDG values of c_fit_2pp_projected.py.
"""

import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from _projected_track_plot import draw_bound, segments

RESULTS = Path(__file__).resolve().parents[1] / 'code/xb2c/results'
SHEETS = {'(-,+,+)': '#0069ac', '(-,-,+)': '#cb4800'}


def overview(data, pdg, stem):
    case = data['cases']['baseline']
    fig, (main, width) = plt.subplots(2, 1, figsize=(8.4, 9), sharex=True,
                                      height_ratios=[4.8, 1.05])
    fig.subplots_adjust(left=.11, right=.875, top=.905, bottom=.08, hspace=.06)
    fig.suptitle(rf'$2^{{++}}$ spectrum with both projectors, $V_0={case["V0_MeV"]:.2f}$ MeV',
                 fontsize=17, y=.988)
    norm = plt.Normalize(0, 100)
    bb, pv, vv = data['thresholds_MeV']
    ticks = [-16, -12, -8, -4, 0, 2]
    points = case['bound']['points']
    ranks = range(max(len(p['masses']) for p in points))
    main.set_ylim(9840, 10690)
    main.set_yticks(np.arange(9900, 10601, 100))
    main.ticklabel_format(axis='y', useOffset=False)
    main.set_xlim(-16.55, 2.96)
    width.set(ylim=(-3, 67), xlabel=r'$C$ (GeV$^{-2}$)', xticks=ticks, yticks=[0, 20, 40, 60])
    # Use the gap between 1P and 2P for an expanded view, without breaking
    # the main mass axis. Both panels use the same magnification.
    zoom = main.inset_axes([.115, .155, .84, .273], facecolor='#f4f7fa')
    zoom.set(xlim=main.get_xlim(), ylim=(10512, 10624), xticks=ticks,
             yticks=[10520, 10560, 10600])
    zoom.ticklabel_format(axis='y', useOffset=False)
    zoom.text(.98, .05, 'Near threshold', fontsize=9, ha='right', transform=zoom.transAxes)
    for edge in zoom.spines.values():
        edge.set_color('#92a0ad')
    for ax in (main, zoom, width):
        ax.tick_params(labelsize=8 if ax is zoom else 10)
        ax.grid(axis='x', color='#e1e7eb', lw=.6)
    for ax in (main, zoom):
        line = draw_bound(ax, case, ranks if ax is main else ranks[2:], norm, linewidth=2 if ax is main else 1.65)
        for value, label in zip((bb, pv, vv), (r'$B\bar B$', r'$B\bar B^*$', r'$B^*\bar B^*$')):
            if value > ax.get_ylim()[1]:
                continue
            ax.axhline(value, color='#79838a', lw=.9, ls='--', zorder=0)
            if ax is main:
                ax.text(.012, value+3, label, transform=ax.get_yaxis_transform(), fontsize=9,
                        va='bottom', color='#374854', bbox=dict(fc='white', ec='none', pad=.4))
    for n, mass in enumerate(pdg, 1):
        main.axhline(mass, color='#9a3368', lw=1, ls=(0, (1.5, 2)), zorder=0)
        main.text(.98, mass + (6 if n < 3 else -8), rf'PDG $\chi_{{b2}}({n}P)$',
                  color='#85234f', fontsize=9, ha='right', va='bottom' if n < 3 else 'top',
                  transform=main.get_yaxis_transform())
    for sheet, color in SHEETS.items():
        rows = case['resonances'][sheet]
        for j, idx in enumerate(segments(rows, case['switch'])):
            for ax in (main, zoom, width):
                field = 'Gamma_MeV' if ax is width else 'M_MeV'
                ax.plot([rows[i]['C'] for i in idx], [rows[i][field] for i in idx],
                        color=color, lw=1.65, ls='-' if sheet == '(-,+,+)' else (0, (4, 1.4)),
                        label=rf'${sheet}$' if j == 0 else None)
    for rank in (0, 1):
        masses = [r['masses'][rank] for r in points]
        main.text(.014, min(masses)-9, rf'${rank+1}P$   {min(masses):.1f}–{max(masses):.1f} MeV',
                  fontsize=9, va='top', transform=main.get_yaxis_transform())
    main.set_ylabel(r'Pole mass  $\mathrm{Re}\,M$ (MeV)')
    width.set_ylabel(r'$\Gamma$ (MeV)')
    handles, labels = width.get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(.5, .958), ncol=2,
               frameon=False, handlelength=3, fontsize=10)
    fig.colorbar(line, cax=fig.add_axes([.9, .27, .017, .55]), label=r'Bound-state compact fraction $\mathcal{P}_{\bar b b}$ (%)')
    for ext in ('.png', '.pdf'):
        fig.savefig(stem.with_suffix(ext), dpi=180, bbox_inches='tight')
    plt.close(fig)


if __name__ == '__main__':
    data = json.loads((RESULTS/'projected-c-trajectories.json').read_text())
    pdg = json.loads((RESULTS/'c-fit-2pp-projected.json').read_text())['PDG_MeV']
    overview(data, pdg, RESULTS/'projected-c-spectrum')

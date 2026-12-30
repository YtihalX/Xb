# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "matplotlib>=3.8"]
# ///
"""Map both independently solved halves of the shallow scan by Eq. (75).

Only the two lowest right-hand square roots are uniformized. The third
momentum stays on the positive-Im sheet of the full coupled calculation.
"""

import cmath
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from _omega_check import verify
from _shallow_binding_plot import COLORS, _paired, segments

RESULTS = Path(__file__).resolve().parents[1] / 'code/xb2c/results'
STEM = RESULTS / 'shallow-binding-omega'


def coordinate(e, delta, sheet):
    # u_j = k_j/sqrt(2 mu_j Delta). The masses cancel from each ratio.
    u = cmath.sqrt(e/delta)
    v = cmath.sqrt((e-delta)/delta)
    if u.imag > 0:  # both tracked sheets have Im k_1 < 0
        u = -u
    if (v.imag > 0) != (sheet == '(-,+,+)'):
        v = -v
    return u + v


def mapped(lower, upper, bb, delta):
    vv = lower['thresholds_MeV'][1]
    for key in ('points', 'shadow'):
        for low, high in _paired(lower[key], upper[key]):
            energies = (complex(low['M_MeV']-bb, -low['Gamma_MeV']/2),
                        complex(*high['E_MeV']) + (vv-bb))
            for half, e in zip(('lower', 'upper'), energies, strict=True):
                w = coordinate(e, delta, low['sheet'])
                yield {'sheet': low['sheet'], 'half': half, 'branch': low['branch'],
                       'EB_Xb_MeV': low['EB_Xb_MeV'], 'E_BB_MeV': [e.real, e.imag],
                       'omega': [w.real, w.imag]}


def plot(rows):
    fig, ax = plt.subplots(figsize=(10, 7))
    fig.subplots_adjust(left=.08, right=.98, bottom=.16, top=.92)
    ax.set(xlim=(-2.2, 2.2), ylim=(-1.28, 1.33), aspect='equal',
           xlabel=r'$\mathrm{Re}\,\omega$', ylabel=r'$\mathrm{Im}\,\omega$')
    ax.set_title(r'$2^{++}$ pole trajectories in the $\omega$ plane', pad=9, fontsize=14)
    ax.grid(color='#e6ebef', lw=.55)
    ax.set_axisbelow(True)
    ink = '#303944'
    ax.axhline(0, color=ink, lw=.85)
    ax.axvline(0, color=ink, lw=.85)
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, ls='--', lw=1.1, color='#78828b'))
    # Physical real-energy path: +i infinity to i, the first-quadrant
    # arc to +1, then the positive real axis above the second threshold.
    t = np.linspace(np.pi/2, 0, 150)
    ax.plot(np.r_[0, np.cos(t), 2.2], np.r_[1.33, np.sin(t), 0], color=ink, lw=2.1)
    ax.scatter([0, 1], [1, 0], color=ink, s=22, zorder=4)
    ax.annotate(r'$B\bar B$', (0, 1), xytext=(-8, 9), ha='right', textcoords='offset points')
    ax.annotate(r'$B\bar B^*$', (1, 0), xytext=(8, 9), textcoords='offset points')
    for side in (-1, 1):
        for x, y, name, signs in [(1.62, .78, 'I', '+,+'), (.25, .35, 'II', '-,+'),
                                   (1.70, -.97, 'III', '-,-'), (.36, -.40, 'IV', '+,-')]:
            ax.text(side*x, y, rf'$\mathrm{{{name}}}\;({signs})$', color='#657280',
                    ha='center', va='center', fontsize=10)
    for j, sheet in enumerate(('(-,-,+)', '(-,+,+)')):
        for half in ('upper', 'lower'):
            group = [r for r in rows if r['sheet'] == sheet and r['half'] == half]
            x, y = np.array([r['omega'] for r in group]).T
            color = COLORS[j]
            for idx in segments(group):
                ax.plot(x[idx], y[idx], '-o', lw=1.6, color=color, ms=3.7,
                        mfc='white' if half == 'upper' else color, mew=1, zorder=3)
            if half == 'lower':
                offsets = ({.1:(6,-2), 10:(-16,9), 25:(-20,-2), 50:(6,-6)},
                           {.1:(-23,0), 10:(6,-9), 25:(-21,-2), 50:(4,10)})[j]
                for i, row in enumerate(group):
                    eb = row['EB_Xb_MeV']
                    if eb in offsets:
                        ax.annotate(f'{eb:g}', (x[i], y[i]), xytext=offsets[eb],
                                    textcoords='offset points', fontsize=9, color=color)
    handles = [Line2D([], [], color=ink, lw=2.1, label='Physical axis'),
               Line2D([], [], marker='o', color=ink, ls='', label=r'$\mathrm{Im}\,E<0$'),
               Line2D([], [], marker='o', color=ink, mfc='white', ls='', label=r'$\mathrm{Im}\,E>0$')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.53, .014), ncol=3, frameon=False)
    for ext in ('.pdf', '.png'):
        fig.savefig(STEM.with_suffix(ext), dpi=200)
    plt.close(fig)


def main():
    lower = json.loads((RESULTS/'shallow-binding-both.json').read_text())
    upper = json.loads((RESULTS/'shallow-upper-poles.json').read_text())
    pv, vv = lower['thresholds_MeV']
    mb, mstar = pv - vv/2, vv/2
    bb, delta = 2*mb, mstar-mb
    rows = list(mapped(lower, upper, bb, delta))
    checks = verify(rows, delta, (mb/2, mb*mstar/pv))
    print('PASS', checks)
    data = {'thresholds_MeV': [bb, pv, vv], 'checks': checks, 'poles': rows}
    STEM.with_suffix('.json').write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    plot(rows)


if __name__ == '__main__':
    main()

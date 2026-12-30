"""Nearest-pole RMS and before/after spectra for the double projection."""

import numpy as np


def plot(data, stem):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11, 7.2), layout='constrained')
    fig.suptitle(r'$2^{++}$ with two $+10$ GeV terms: frozen OME $(1,3)$ and moving spurious state')
    ticks = [-np.inf, -5, -2, -1, 0, 1, 2, 5, np.inf]
    bb = data['threshold_BB_MeV']
    for (ax, levels), (name, case) in zip(axes.T, data['cases'].items(), strict=True):
        scan = case['scan']
        theta = np.array(scan['theta'])
        splits = np.searchsorted(theta, [s['theta'] for s in case['switches']])
        for part in np.split(np.arange(len(theta)), splits):
            ax.plot(theta[part], np.asarray(scan['Delta_M_MeV'])[part], color='0.3', lw=1.2)
        ax.set_xticks(np.arctan(ticks), [r'$-\infty$', *map(str, ticks[1:-1]), r'$+\infty$'])
        ax.set(xlim=(-1.61, 1.61), xlabel=r'$C$ (GeV$^{-2}$, $\arctan$ scale)', ylabel=r'$\Delta M$ (MeV)',
               title=rf"{name.capitalize()}  $V_0={case['V0_MeV']:.2f}$ MeV")
        ax.grid(alpha=.15)
        for x, (key, color, marker) in enumerate([('input', '#13688c', 'o'), ('best', '#c1541b', '*')]):
            rec = case[key]
            c = float(rec['C_GeV^-2'])
            label = rf"{key}: $C={c:.4g}$, $\Delta M={rec['Delta_M_MeV']:.2f}$ MeV"
            ax.plot(rec['theta'], rec['Delta_M_MeV'], marker, color=color, ms=9, label=label)
            # Levels are highest first. Space labels separately from the masses.
            ceiling = bb - 30
            for row in rec['levels']:
                m = row['M_MeV']
                if m < 9800:
                    continue
                y = min(ceiling, m)
                levels.hlines(m, x-.34, x-.02, color=color, lw=2)
                levels.plot([x-.02, x+.06], [m, y], color=color, lw=.7)
                levels.text(x+.08, y, f"{m:.1f}  ({100*row['P_bb']:.1f}%)", color=color, va='center', fontsize=8,
                            bbox={'facecolor': 'white', 'edgecolor': 'none', 'pad': .1})
                ceiling = y - 46
        ax.legend(fontsize=8, framealpha=.92)
        for m in data['PDG_MeV']:
            levels.axhline(m, color='#983c27', lw=1, ls=':', zorder=0)
        levels.axhline(bb, color='0.4', lw=1, ls='--', zorder=0)
        levels.set(xlim=(-.43, 1.63), ylim=(9800, bb+35), ylabel=r'$M$ (MeV)',
                   title=r'Mass ($\mathcal{P}_{\bar b b}$); dotted: PDG, dashed: $B\bar B$',
                   xticks=[0, 1], xticklabels=[r'$1^{++}$ input', 'Best projected fit'])
        levels.ticklabel_format(axis='y', useOffset=False)
    for ext in ('.pdf', '.png'):
        fig.savefig(stem.with_suffix(ext), dpi=180)
    plt.close(fig)

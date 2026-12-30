"""Bound and complex pole trajectories for the two projected potentials."""

import numpy as np


def segments(rows, switch):
    """No interpolation through a projector switch or an unsampled interval."""
    c = np.array([p['C'] for p in rows])
    cut = (np.diff(c) > 1) | ((c[:-1] < switch) & (c[1:] >= switch))
    return np.split(np.arange(len(rows)), np.flatnonzero(cut)+1)


def draw_bound(ax, case, ranks, norm, *, linewidth=2.8):
    """Draw bound-mass trajectories for the given ranks and return the last LineCollection."""
    from matplotlib.collections import LineCollection

    scan, switch = case['bound'], case['switch']
    for k in ranks:
        rows = [r for r in scan['points'] if len(r['masses']) > k]
        for idx in segments(rows, switch):
            xy = np.array([(rows[i]['C'], rows[i]['masses'][k]) for i in idx])
            p = np.array([100*rows[i]['P_bb'][k] for i in idx])
            line = LineCollection(np.stack([xy[:-1], xy[1:]], axis=1), cmap='viridis', norm=norm,
                                  linewidths=linewidth, capstyle='round')
            line.set_array((p[:-1]+p[1:])/2)
            ax.add_collection(line)
    return line


def plot(data, stem):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 2, figsize=(11.2, 8.2), sharex=True, sharey='row', layout='constrained',
                             height_ratios=[1.2, 1, .85])
    fig.suptitle(r'$2^{++}$ pole trajectories  •  frozen $(1,3)$ and moving spurious-state projectors', fontsize=14)
    bb, pv, _ = data['thresholds_MeV']
    norm = plt.Normalize(0, 100)
    for (bound, mass, width), (name, case) in zip(axes.T, data['cases'].items(), strict=True):
        scan, switch = case['bound'], case['switch']
        bound.set_title(rf"{name.capitalize()}  $V_0={case['V0_MeV']:.2f}$ MeV", fontsize=11)
        for ax in (bound, mass, width):
            ax.grid(alpha=.15)
            ax.axvline(switch, color='.5', lw=.9, ls=':', label='Projector switch')
            ax.tick_params(labelsize=9)
        bound.axhline(bb, color='.4', ls='--', lw=.9)
        bound.text(.02, bb-2.8, r'$B\bar B$', transform=bound.get_yaxis_transform(), fontsize=9)
        bound.axvline(scan['crossing'], color='#783d8f', lw=1.1, ls='--',
                      label=f"Avoided crossing ({scan['gap_MeV']:.2f} MeV gap)")
        bound.axvline(scan['onset'], color='#bc3754', lw=1.1, ls='-.',
                      label=rf"$B\bar B$ onset at $C={scan['onset']:.3f}$")
        # Rank from the bottom, not from threshold: only the upper branch leaves.
        line = draw_bound(bound, case, (2, 3), norm)
        bound.legend(loc='lower right', fontsize=8, framealpha=1, edgecolor='none')
        for sheet, color in [('(-,+,+)', '#0072B2'), ('(-,-,+)', '#cf5700')]:
            rows = case['resonances'][sheet]
            for j, idx in enumerate(segments(rows, switch)):
                for ax, key in [(mass, 'M_MeV'), (width, 'Gamma_MeV')]:
                    ax.plot([rows[i]['C'] for i in idx], [rows[i][key] for i in idx], '-o',
                            color=color, lw=1.5, ms=2.6, label=sheet if not j else None)
        for value, text in [(bb, r'$B\bar B$'), (pv, r'$B\bar B^*$')]:
            mass.axhline(value, color='.4', ls='--', lw=.9, zorder=0)
            mass.text(.04 if value == bb else .53, value+1.5, text, transform=mass.get_yaxis_transform(), fontsize=9)
        handles, labels = mass.get_legend_handles_labels()
        mass.legend(handles[1:], labels[1:], loc='center left', fontsize=9, frameon=False, title='Sheet', title_fontsize=9)
        width.set_xlabel(r'$C$ (GeV$^{-2}$)')
    axes[0, 0].set(xlim=(-16.5, 2.9), ylim=(10511, bb+2), ylabel='Bound mass (MeV)')
    axes[1, 0].set(ylim=(bb-4, pv+18), ylabel=r'Re $M$ (MeV)')
    axes[2, 0].set(ylabel=r'$\Gamma$ (MeV)', xticks=[-16, -14, -12, -10, -8, -6, -4, -2, 0, 2])
    for ax in axes[:2, 0]:
        ax.ticklabel_format(axis='y', useOffset=False, style='plain')
    fig.colorbar(line, ax=axes[0, :], label=r'Compact fraction $\mathcal{P}_{\bar b b}$ (%)', pad=.015)
    for ext in ('.pdf', '.png'):
        fig.savefig(stem.with_suffix(ext), dpi=180)
    plt.close(fig)

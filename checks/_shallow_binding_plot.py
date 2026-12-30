"""Binding energy of the shallow (-,-,+) 2++ pole across the X_b scan."""

from pathlib import Path

import numpy as np

COLORS = ('C0', '#cf5700', 'C2', 'C3')
CHANGE = '#c8d0d6'


def segments(rows):
    """Split where the projector branch changes or the scan has a visible gap."""
    if not rows:
        return []
    x = np.array([p['EB_Xb_MeV'] for p in rows])
    branch = np.array([p['branch'] for p in rows])
    cuts = np.flatnonzero((np.diff(branch) != 0) | (np.diff(x) > 1.01)) + 1
    return np.split(np.arange(len(rows)), cuts)


def plot(data, stem):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    rows = sorted(data['points'], key=lambda p: p['EB_Xb_MeV'])
    shadow = sorted(data.get('shadow', []), key=lambda p: p['EB_Xb_MeV'])
    sheets = list(dict.fromkeys(p['sheet'] for p in rows + shadow))
    colors = {sheet: COLORS[i % len(COLORS)] for i, sheet in enumerate(sheets)}
    fig, (real, imag) = plt.subplots(2, 1, figsize=(7.4, 6.2), sharex=True,
                                     layout='constrained', height_ratios=[1.25, 1])
    fig.suptitle(r'$2^{++}$ resonance with both projectors', fontsize=12)
    handles = {}
    changes = set()
    for sheet in sheets:
        group = sorted((p for p in rows + shadow if p['sheet'] == sheet),
                       key=lambda p: p['EB_Xb_MeV'])
        if not group:
            continue
        x = np.array([p['EB_Xb_MeV'] for p in group])
        re = np.array([p['Re_EB_Xb2_MeV'] for p in group])
        im = np.array([p['Im_EB_Xb2_MeV'] for p in group])
        color = colors[sheet]
        for idx in segments(group):
            line, = real.plot(x[idx], re[idx], '-o', color=color, lw=1.4, ms=3, mew=.6)
            imag.plot(x[idx], im[idx], '-o', color=color, lw=1.4, ms=3, mew=.6)
            handles.setdefault(sheet, line)
        branch = np.array([p['branch'] for p in group])
        changes.update(x[np.flatnonzero(np.diff(branch) != 0) + 1])
    pv, vv = data['thresholds_MeV']
    splitting = vv - pv
    for binding, channel in ((splitting, r'$B\bar B^*$'), (2*splitting, r'$B\bar B$')):
        real.axhline(binding, color='.4', lw=1, ls='--', zorder=1)
        real.text(.52, binding + .6, f'{channel} threshold ({binding:.2f} MeV)',
                  transform=real.get_yaxis_transform(), ha='center', va='bottom',
                  fontsize=9, color='.3')
    real.set_ylim(top=2*splitting + 6)
    real.set_ylabel(r'$\mathrm{Re}\,E_B[X_{b2}]=2m_{B^*}-M$ (MeV)')
    imag.set_ylabel(r'$\mathrm{Im}\,E_B[X_{b2}] = \Gamma/2$ (MeV)')
    imag.set_xlabel(r'$E_B[X_b] = m_B + m_{B^*} - M_{X_b}$ (MeV)')
    for ax in (real, imag):
        for xv in sorted(changes):
            ax.axvline(xv, color=CHANGE, lw=1, ls=':', zorder=0)
        ax.set_xticks(np.linspace(0, 50, 11))
        ax.grid(color='#e1e7eb', lw=.6)
        ax.tick_params(labelsize=9)
        ax.ticklabel_format(axis='y', useOffset=False, style='plain')
    if handles:
        real.legend(list(handles.values()), list(handles), loc='upper left', ncol=len(handles),
                   frameon=False, fontsize=9)
    for ext in ('.pdf', '.png'):
        fig.savefig(Path(stem).with_suffix(ext), dpi=200)
    plt.close(fig)


def _paired(rows, upper_rows):
    if len(rows) != len(upper_rows):
        raise ValueError(f'lower has {len(rows)} points, upper has {len(upper_rows)}')
    paired = []
    for low, high in zip(rows, upper_rows, strict=True):
        key = (low['sheet'], low['EB_Xb_MeV'])
        if (high['sheet'], high['EB_Xb_MeV']) != key:
            raise ValueError(f'upper point {(high["sheet"], high["EB_Xb_MeV"])} does not match lower {key}')
        paired.append((low, high))
    return sorted(paired, key=lambda pair: pair[0]['EB_Xb_MeV'])


def plot_plane(data, upper, stem):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    rows = _paired(data['points'], upper['points'])
    shadow = _paired(data.get('shadow', []), upper['shadow'])
    sheets = list(dict.fromkeys(low['sheet'] for low, _ in rows + shadow))
    colors = {sheet: COLORS[i % len(COLORS)] for i, sheet in enumerate(sheets)}
    pv, vv = data['thresholds_MeV']
    splitting = vv - pv
    fig, ax = plt.subplots(figsize=(8.4, 6.9), layout='constrained')
    ax.set(xlim=(-94, -27), ylim=(-27, 27), xlabel=r'$\mathrm{Re}\,E_{\rm pole}=M-2m_{B^*}$ (MeV)',
           ylabel=r'$\mathrm{Im}\,E$ (MeV)',
           title=r'$2^{++}$ pole trajectories')
    ax.grid(color='#e1e7eb', lw=.6)
    ax.axhline(0, color='.5', lw=.8)
    for x, name in [(-2*splitting, r'$B\bar B$'), (-splitting, r'$B\bar B^*$')]:
        ax.axvline(x, ls='--', color='.6', lw=.9)
        ax.text(x, 24, name, ha='center', fontsize=10, backgroundcolor='white')
    for group, offsets in [(rows, {0.1:(5,-14), 15:(8,-3), 25:(-21,-3), 50:(8,-3)}),
                           (shadow, {0.1:(-6,9), 15:(-7,10), 25:(-7,-16), 50:(-7,-16)})]:
        color = colors[group[0][0]['sheet']]
        lower = [low for low, _ in group]
        high = [up for _, up in group]
        x = np.array([r['M_MeV'] - vv for r in lower])
        y = np.array([-r['Gamma_MeV']/2 for r in lower])
        ux = np.array([u['E_MeV'][0] for u in high])
        uy = np.array([u['E_MeV'][1] for u in high])
        for k, idx in enumerate(segments(lower)):
            ax.plot(x[idx], y[idx], '-o', color=color, lw=1.6, ms=3.6,
                    label=lower[0]['sheet'] if k == 0 else None)
            ax.plot(ux[idx], uy[idx], '--o', color=color, lw=1.2, ms=3.6, mfc='white')
        for i, r in enumerate(lower):
            eb = r['EB_Xb_MeV']
            if eb in offsets:
                ax.annotate(f'{eb:g}', (x[i], y[i]), xytext=offsets[eb],
                            textcoords='offset points', color=color, fontsize=10)
    ax.legend(loc='lower right', title='Sheet', frameon=False)
    ax.text(.20, .94, 'Open markers: upper-half-plane solves', transform=ax.transAxes,
            fontsize=9, color='.3', va='top')
    for ext in ('.pdf', '.png'):
        fig.savefig(Path(stem).with_suffix(ext), dpi=200)
    plt.close(fig)

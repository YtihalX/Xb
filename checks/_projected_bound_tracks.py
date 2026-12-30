"""Bound 2++ double-projected trajectories versus C on a production Scan.

The moving spurious-state projector follows the archived unprojected
predominantly-hadronic branch; its wave is held fixed at the energy of that
unprojected branch when the projected determinant is evaluated, as in
c_fit_2pp_projected.Panel.joint.  Compact weights use bare cofactors of the
projected secular determinant at fixed projector waves:
P_bb = (sum_i cofactor_ii) / (dD/dE), evaluated by the same Chebyshev
interpolation as Panel.candidates.  No refitting and no finite-C derivative
enter the weights.
"""

import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import brentq, minimize_scalar

from baseline_2pp_projection import POS_TOL, WEIGHT_TOL, check
from c_fit_2pp_projected import EPS, chart, direction


def _cofactor_fits(scan):
    """Chebyshev fits of d * EPS * bare cofactor sums of the bordered determinant.

    For each panel and each contact choice (without and with the contact
    column), the bordered secular matrix contains the bare tower, the fixed
    projector, the contact auxiliary when requested, and one moving-projector
    coordinate built from the projector wave v.  Its bare cofactor sum is
    A(t)/EPS + v^T B(t) v with A = sum_i det(k_{-i}) and
    B = sum_i det(k_{-i}) S_{-i}; multiplying by d * EPS gives d*A + d*EPS*v^T B v,
    the two Chebyshev fits returned here.
    """
    nb = scan.grid.n_bare
    n = nb + 2
    nbasis = scan.basis.shape[1]
    fits = []
    for panel in scan.panels:
        j = panel.j
        panel_fits = []
        for m in (n - 1, n):
            k = j[:, :m, :m]
            h = j[:, :m, n:]
            jbb = j[:, n:, n:]
            a = np.zeros(len(panel.es))
            b = np.zeros((len(panel.es), nbasis, nbasis))
            for i in range(nb):
                keep = np.array([q for q in range(m) if q != i], dtype=int)
                ki = k[:, keep][:, :, keep]
                hi = h[:, keep, :]
                di = np.linalg.det(ki)
                si = jbb - hi.transpose(0, 2, 1) @ np.linalg.solve(ki, hi)
                a += di
                b += di[:, None, None] * si
            a_poly = panel.fit(panel.d * a)
            b_poly = panel.fit(panel.d[:, None, None] * EPS * b)
            panel_fits.append((a_poly, b_poly))
        fits.append(panel_fits)
    return fits


def _panel_state(panel, fits, u, v):
    """Projected roots and compact weights on one panel for fixed u and v."""
    q = panel.q
    q0 = (q[0] @ v) @ v
    q1 = (q[1] @ v) @ v
    d_poly = u[0] * q0 + u[1] * q1
    ts, es = panel.roots(d_poly)
    if not len(ts):
        return es, np.empty(0)
    num0 = fits[0][0] + np.einsum('tij,i,j->t', fits[0][1], v, v)
    num1 = fits[1][0] + np.einsum('tij,i,j->t', fits[1][1], v, v)
    num_poly = u[0] * num0 + u[1] * num1
    de = panel.half if panel.bb is None else -2 * panel.half * (panel.mid + panel.half * ts)
    denom = cheb.chebval(ts, cheb.chebder(d_poly))
    weights = cheb.chebval(ts, num_poly) * de / denom
    return es, weights


def _state(scan, fits, theta, branch=None):
    rows = scan.candidates(theta)
    if branch is None:
        branch = int(np.argmin([row[1] for row in rows]))
    row = rows[branch]
    u = chart(theta)
    v = direction(row)
    es, ws = [], []
    for panel, panel_fits in zip(scan.panels, fits, strict=True):
        e, w = _panel_state(panel, panel_fits, u, v)
        es.append(e)
        ws.append(w)
    es = np.concatenate(es)
    ws = np.concatenate(ws)
    order = np.argsort(es)
    return {'C': float(np.tan(theta)), 'masses': (scan.origin + 1e3*es[order]).tolist(),
            'P_bb': ws[order].tolist()}


def bound_tracks(scan, case, cmin, cmax):
    fits = _cofactor_fits(scan)
    archive = case['scan']
    theta = np.asarray(archive['theta'])
    entries = archive['spectrum_MeV']
    sel = np.flatnonzero((theta >= np.arctan(cmin)) & (theta <= np.arctan(cmax)))
    # Only the highest of four bound states in this window reaches BB.
    falls, = [i for i in sel[:-1] if len(entries[i]) == 4 and len(entries[i+1]) == 3]
    def threshold(t):
        row = min(scan.candidates(t), key=lambda r: r[1])
        v = direction(row)
        # The last Chebyshev node is exactly BB; use the bordered determinant.
        return cheb.chebval(1., chart(t) @ ((scan.panels[-1].q @ v) @ v))
    onset = brentq(threshold, theta[falls], theta[falls+1], xtol=1e-14)

    def gap(t):
        masses = scan.solve(t)[4]
        return masses[-1] - masses[-2]
    i = min(sel[sel <= falls], key=lambda k: entries[k][-1] - entries[k][-2])
    cross = minimize_scalar(gap, bounds=(theta[i-1], theta[i+1]), method='bounded', options={'xatol': 1e-12})
    switch = case['switches'][0]['theta']
    print(f'INFO onset C={np.tan(onset):.9f}, closest C={np.tan(cross.x):.6f}, gap={cross.fun:.6f} MeV', flush=True)

    # Nearest archived samples on a linear C mesh plus all points in the
    # crossing region. Do not attach a probability to the threshold itself.
    idx = np.unique(np.r_[np.searchsorted(theta, np.arctan(np.linspace(cmin, cmax, 601)[1:-1])),
                          sel[abs(theta[sel]-cross.x) < .014], falls, falls+1])
    points, errors = [], []
    for i in idx:
        point = _state(scan, fits, theta[i])
        points.append(point)
        if len(point['masses']) != len(entries[i]):
            raise ValueError(f'changed pole count at C={point["C"]:.7g}')
        errors.append(float(np.max(abs(np.asarray(point['masses']) - entries[i]))))
    check(max(errors) < POS_TOL, f'{len(idx)} archived spectra: max mass error {max(errors):.3g} MeV')
    for t in (np.arctan(cmin), np.arctan(cmax), cross.x, switch-1e-7, switch+1e-7):
        points.append(_state(scan, fits, t))
    points.sort(key=lambda p: p['C'])
    w = np.concatenate([p['P_bb'] for p in points])
    check(np.all((-WEIGHT_TOL <= w) & (w <= 1+WEIGHT_TOL)), f'compact fractions {min(w):.5g} to {max(w):.5g}')

    # Full momentum eigenvectors include the OME energy derivative in the
    # residue norm. No bare cofactors enter this independent calculation.
    probes = []
    for t in (cross.x-.01, cross.x+.01, switch-1e-7, switch+1e-7):
        point = _state(scan, fits, t)
        full = scan.record(t)['levels'][::-1]
        err = float(np.max(abs(np.asarray(point['P_bb']) - [r['P_bb'] for r in full])))
        check(err < WEIGHT_TOL, f"full momentum weights at C={point['C']:.7g}, max error {err:.3g}")
        probes.append({'C': point['C'], 'max_dP_bb': err})
    return {'points': points, 'onset': np.tan(onset), 'crossing': np.tan(cross.x),
            'gap_MeV': cross.fun, 'checks': {'max_dM_MeV': max(errors), 'full_momentum': probes}}

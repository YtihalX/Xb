"""Check the Eq. (75) omega-plane reconstruction and reflection pairing."""

import numpy as np

SIGNS = {'(-,-,+)': (-1, -1), '(-,+,+)': (-1, 1)}


def verify(rows, delta, mus):
    w = np.array([complex(*r['omega']) for r in rows])
    ebb = np.array([complex(*r['E_BB_MeV']) for r in rows])
    mu1, mu2 = mus
    k1 = np.sqrt(mu1 * delta / 2) * (w + 1 / w)
    k2 = np.sqrt(mu2 * delta / 2) * (w - 1 / w)
    e1 = k1**2 / (2 * mu1)
    e2 = delta + k2**2 / (2 * mu2)
    err1 = np.abs(e1 - ebb)
    err2 = np.abs(e2 - ebb)
    tol = 1e-10
    upper, lower = {}, {}
    for i, row in enumerate(rows):
        sheet = row['sheet']
        half = row['half']
        signs = SIGNS.get(sheet)
        if signs is None:
            raise ValueError(f'row {i}: unknown sheet {sheet!r}')
        if half not in ('upper', 'lower'):
            raise ValueError(f'row {i}: unknown half {half!r}')
        if not (err1[i] < tol and err2[i] < tol):
            raise ValueError(f'row {i}: reconstructed energy errors '
                             f'({err1[i]:.12g}, {err2[i]:.12g}) MeV >= {tol:g} MeV')
        for j, (k, sign) in enumerate(((k1[i], signs[0]), (k2[i], signs[1])), 1):
            if not ((sign < 0 and k.imag < 0) or (sign > 0 and k.imag > 0)):
                raise ValueError(f'row {i}: Im k{j}={k.imag:.12g} does not match sheet {sheet}')
        if not ((half == 'lower' and w[i].real > 0) or (half == 'upper' and w[i].real < 0)):
            raise ValueError(f'row {i}: Re omega={w[i].real:.12g} invalid for {half} half')
        if sheet == '(-,-,+)':
            if not (abs(w[i]) > 1 and w[i].imag < 0):
                raise ValueError(f'row {i}: omega={w[i]!r} is not outside below the real axis')
        elif not (abs(w[i]) < 1 and w[i].imag > 0):
            raise ValueError(f'row {i}: omega={w[i]!r} is not inside above the real axis')
        key = (sheet, row['EB_Xb_MeV'])
        bucket = upper if half == 'upper' else lower
        if key in bucket:
            raise ValueError(f'row {i}: duplicate {half} record for {key}')
        bucket[key] = i
    if upper.keys() != lower.keys():
        missing = sorted(upper.keys() ^ lower.keys(), key=repr)
        raise ValueError(f'unmatched (sheet, EB_Xb_MeV) keys: {missing}')
    u1 = k1 / np.sqrt(2 * mu1 * delta)
    u2 = k2 / np.sqrt(2 * mu2 * delta)
    max_reflection = 0.0
    for key, i_up in upper.items():
        i_low = lower[key]
        err = abs(w[i_up] + np.conj(w[i_low]))
        bound = (1 / abs(u1[i_up] - np.conj(u1[i_low])) +
                 1 / abs(u2[i_up] - np.conj(u2[i_low]))) * 1e-4 / delta + 1e-12
        if not err <= bound:
            raise ValueError(f'{key}: reflection error {err!r} exceeds bound {bound!r}')
        max_reflection = max(max_reflection, float(err))
    return {'pairs': len(upper),
            'max_energy_error_MeV': float(max(err1.max(), err2.max())),
            'max_reflection_error': max_reflection}

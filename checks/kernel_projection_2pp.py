# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2.1"]
# ///
"""The production 2++ OME kernel, xb_kernel of code/xb2c, against direct Eq. (80) projection.

Route: the literal Cartesian projectors of Baru:2019xnh v2 App. B and the Zhang:2026iyr v1
Eq. (68) vertices with the Eqs. (72)-(77) TOPT propagators (checks/_projection_2pp.py),
integrated over both solid angles. None of the C kernel enters this route: its spin tables,
time-ordering pairs, TOPT offsets, angular moments, channel order, isospin weights and
normalisation are all under test.

Quadrature. Incoming directions: the product rule of _projection.sphere. About each one,
outgoing directions in polar coordinates: x = n.n' by Gauss-Legendre in
E_phi = sqrt(A - B x), A = p^2 + p'^2 + m_phi^2, B = 2 p p', where the forward peak of
1/[E_phi (E_phi + nu)] at large momenta becomes smooth (in x itself where B < A/10); the
azimuth by the trapezoidal rule, exact for the trigonometric polynomials of degree below
N_phi that the projectors and q q produce. This is still the double solid-angle integral of
Eq. (80); _projection.project's product rule converges slowly once p p' >> m_phi^2.

Probes, fixed before the run: the energies of the two baseline poles near 10548 MeV
(NOTEBOOK.md, Established, Stage 7 baseline pole stability), the physical masses and
couplings of the archived baseline run, and nine momentum pairs spanning the real path
[0, 4] GeV: the first path node, one small momentum (extended-precision moments), the binding
momenta of the three thresholds, equal and unequal large momenta, the cutoff.

Tolerance (provisional): every directed entry within TOL = 1e-8 of the largest |V| at its
probe and meson. The C kernel's design error is 1e-10 per moment (NOTEBOOK.md, Decisions,
Moment precision), about 1e-9 of the block after the ten moment terms of an entry; the
on-shell T target is 1e-6. The direct route must change by less than TOL/10 from the coarse
to the fine rule.

Run: uv run --script checks/kernel_projection_2pp.py [libxb.so]
The library defaults to code/xb2c/zig-out/lib/libxb.so, linked from zig-out/lib/libxb.a as in
code/xb2c/scripts/baseline_compact.py (LP64 OpenBLAS).
"""
import ctypes as ct
import json
import sys
from pathlib import Path

import numpy as np

from _projection import sphere
from _projection_2pp import potential_2pp, projectors_2pp

ROOT = Path(__file__).resolve().parent.parent
XB2C = ROOT / 'code/xb2c'
sys.path.insert(0, str(XB2C / 'scripts'))
from baseline_compact import Cplx, Params, bind, call  # noqa: E402

TOL = 1e-8
J = 2
# (incoming sphere order, x nodes, azimuths) of the two rules.
COARSE, FINE = (4, 24, 12), (6, 36, 16)
ENERGIES = (-0.101777758, -0.101003129)  # GeV from 2 m_B*: baseline poles at 10547.72, 10548.50 MeV
MOMENTA = [  # (p' outgoing, p incoming) in GeV
    (0.0013, 0.0021),
    (0.0013, 1.9), (1.9, 0.0013),
    (0.12, 0.45), (0.24, 0.24), (0.54, 0.73),
    (1.5, 1.5), (0.8, 3.2), (3.95, 3.95),
]
# Channel i of _projection_2pp (canonical order) is channel CURRENT[i] of the C library
# (NOTEBOOK.md, Decisions, 2++ channel order).
CURRENT = (2, 3, 4, 5, 1, 0)
LABELS = ('BB(1D2)', 'BB*(3D2)', 'B*B*(5S2)', 'B*B*(1D2)', 'B*B*(5D2)', 'B*B*(5G2)')


def frame(n):
    """Unit vectors e1, e2 completing each n[t] to an orthonormal frame."""
    helper = np.where(np.abs(n[:, 2:]) < 0.9, np.array([0., 0., 1.]), np.array([1., 0., 0.]))
    e1 = helper - np.sum(helper * n, axis=1, keepdims=True) * n
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    return e1, np.cross(n, e1)


def outgoing(n, pout, pin, mass, n_x, n_phi):
    """Outgoing directions dirs[t, k] about each incoming n[t] and the weights of dOmega'/4pi."""
    a, b = pout**2 + pin**2 + mass**2, 2 * pout * pin
    t, w = np.polynomial.legendre.leggauss(n_x)
    if b < a / 10:
        x, wx = t, w
    else:
        lo, hi = np.sqrt(a - b), np.sqrt(a + b)
        e = (hi + lo) / 2 + (hi - lo) / 2 * t
        x, wx = (a - e**2) / b, w * (hi - lo) / 2 * 2 * e / b
    phi = 2 * np.pi * np.arange(n_phi) / n_phi
    sine = np.sqrt(1 - x**2)
    c = (sine[:, None] * np.cos(phi)).ravel()
    s = (sine[:, None] * np.sin(phi)).ravel()
    e1, e2 = frame(n)
    dirs = (np.repeat(x, n_phi)[None, :, None] * n[:, None, :]
            + c[None, :, None] * e1[:, None, :] + s[None, :, None] * e2[:, None, :])
    return dirs, np.repeat(wx / 2, n_phi) / n_phi


def direct(channels, pout, pin, energies, mass, masses, gb, fpi, rule):
    """Eq. (80) for one exchanged meson, without isospin factor: V[e, a', a], canonical order."""
    order, n_x, n_phi = rule
    n, w_in = sphere(order)
    dirs, w_out = outgoing(n, pout, pin, mass, n_x, n_phi)
    t, k = dirs.shape[:2]
    q = pin * n[:, None, :] - pout * dirs
    p_in = [c.projector(n) for c in channels]
    p_out = []
    for c in channels:
        value = c.projector(dirs.reshape(-1, 3))
        p_out.append(value.reshape(t, k, *value.shape[1:]).conj())
    potential = potential_2pp(masses, gb, fpi, mass)
    result = np.zeros((len(energies), len(channels), len(channels)), dtype=complex)
    for i, energy in enumerate(energies):
        blocks = {}
        for a, out in enumerate(channels):
            for b, inc in enumerate(channels):
                key = (out.species, inc.species)
                if key not in blocks:
                    blocks[key] = potential(q, *key, pout, pin, 2 * masses['V'] + energy)
                result[i, a, b] = np.einsum('t,k,tkam,tkab,tbm->', w_in, w_out, p_out[a],
                                            blocks[key], p_in[b], optimize=True)
    return result / (2 * J + 1)


def to_current(v):
    """Reorder the last two axes from the canonical channel order to the C library's."""
    rows, cols = np.ix_(CURRENT, CURRENT)
    out = np.empty_like(v)
    out[..., rows, cols] = v
    return out


def main():
    library = Path(sys.argv[1]) if len(sys.argv) > 1 else XB2C / 'zig-out/lib/libxb.so'
    if not library.exists():
        print(f'FAIL C library not found: {library} (link it from zig-out/lib/libxb.a)')
        return 1
    header = json.loads((XB2C / 'results/baseline-2pp.jsonl').open().readline())
    pars = header['params']
    lib = bind(library)
    lib.xb_kernel.argtypes = [ct.c_void_p, ct.c_void_p, Cplx, Cplx, Cplx, ct.c_size_t,
                              ct.POINTER(Cplx), ct.POINTER(Cplx)]
    lib.xb_kernel.restype = ct.c_int32
    params = Params(**(pars | {'mu_pv': float('nan')}))
    masses = {'P': pars['m_B'], 'V': pars['m_Bstar']}
    mesons = (('pi', pars['m_pi'], 3.0), ('eta', pars['m_eta'], 1 / 3))
    channels = projectors_2pp()

    model, ws = ct.c_void_p(), ct.c_void_p()
    call(lib.xb_model_create, ct.byref(params), ct.byref(model))
    failed = False
    worst_error = worst_quad = 0.0
    try:
        call(lib.xb_ws_create, model, ct.byref(ws))
        for pout, pin in MOMENTA:
            production = {}
            for energy in ENERGIES:
                v = [(Cplx * 36)(), (Cplx * 36)()]
                call(lib.xb_kernel, model, ws, Cplx(pout, 0), Cplx(pin, 0), Cplx(energy, 0), 36, *v)
                production[energy] = [np.array([complex(z.re, z.im) for z in x]).reshape(6, 6) for x in v]
            for index, (name, mass, weight) in enumerate(mesons):
                fine, coarse = (weight * to_current(direct(channels, pout, pin, ENERGIES, mass, masses,
                                                           pars['g_b'], pars['f_pi'], rule))
                                for rule in (FINE, COARSE))
                for i, energy in enumerate(ENERGIES):
                    got = production[energy][index]
                    scale = np.max(np.abs(fine[i]))
                    error = np.abs(got - fine[i]) / scale
                    quad = np.max(np.abs(fine[i] - coarse[i])) / scale
                    r, c = np.unravel_index(np.argmax(error), error.shape)
                    ok = error[r, c] <= TOL and quad <= TOL / 10
                    failed |= not ok
                    worst_error, worst_quad = max(worst_error, error[r, c]), max(worst_quad, quad)
                    print(f'{"PASS" if ok else "FAIL"} E={1e3 * energy:.3f} MeV p\'={pout:g} p={pin:g} GeV '
                          f'{name}: max|V|={scale:.4g} GeV^-2, max|dV|/max|V|={error[r, c]:.2e} '
                          f'at {LABELS[r]}<-{LABELS[c]}, quadrature {quad:.1e}', flush=True)
    finally:
        lib.xb_ws_destroy(ws)
        lib.xb_model_destroy(model)
    print(f'{"FAIL" if failed else "PASS"} all 36 directed entries at {len(MOMENTA) * len(ENERGIES)} probes, '
          f'pi and eta: worst {worst_error:.2e} (bar {TOL:g}), worst quadrature change {worst_quad:.1e} '
          f'(bar {TOL / 10:g})')
    return int(failed)


if __name__ == '__main__':
    sys.exit(main())

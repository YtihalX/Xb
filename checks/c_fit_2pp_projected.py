# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""C alone free, six physical channels, both Eq. (G1) terms present before solving.

uv run --script checks/c_fit_2pp_projected.py [libxb.so] [--workers N] [--plot-only]
The frozen direction is the physical OME-only pole near 10547.69 MeV. The moving
one is the unit two-meson wave of the unprojected 9241 -> 10147 MeV branch,
following the predominantly hadronic member past 1P and 2P. The much deeper
regulator root is not that branch. Positive 10 GeV per direction, no rotation.

Use the OME-separated determinant as in baseline_2pp_projection.Window. At
fixed energy the contact is rank one: store coefficients of 1 and C, then
contract the second rank-one update with the moving vector. The projected
answer itself is NOT affine in C. All energies relative to VV in GeV internally.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import library
from baseline_2pp_cutoff import Bound
from baseline_2pp_cutoff_census import Census, composition
from baseline_2pp_projection import Grid, RESULTS, XB2C, bridge, check, model
from no_g_wave_2pp import archived
from c_fit_2pp import TARGET, THETAS, nearest
from _projected_c_check import verify
from _projected_c_plot import plot
from _projected_c_refs import verify_singles
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize_scalar

STEM = RESULTS / 'c-fit-2pp-projected'
FLOOR = -2.5
EPS = 10.


def chart(theta):
    # The spurious branch is defined by continuation on the real line. Keep
    # both one-sided limits: the pole running to -infinity changes the indexing.
    if abs(theta) == np.pi / 2:
        return np.array([0., np.sign(theta)])
    return np.array([np.cos(theta), np.sin(theta)])


def contact(theta):
    return float(np.tan(theta)) if abs(theta) < np.pi / 2 else np.copysign(np.inf, theta)


def finite_label(c):
    return c if np.isfinite(c) else ('+inf' if c > 0 else '-inf')


def null(a):
    vals, vec = eigh(a, subset_by_index=(0, 8), overwrite_a=True, check_finite=False)
    i = np.argmin(abs(vals))
    if abs(vals[i]) > 1e-7:
        raise ValueError(f'no null mode: {vals}')
    return vec[:, i]


def frozen_ome(grid, origin):
    lo, hi = (np.array([10547.40, 10547.79]) - origin) / 1000
    def det(e):
        _, ld, sign = grid.response(e, grid.columns[:, -1])
        return sign.real * np.exp(ld)
    e = brentq(det, lo, hi, xtol=1e-14)
    return e, null(grid.matrix(e))


def minor_sum(k, nb):
    return sum(np.linalg.det(np.delete(np.delete(k, i, axis=1), i, axis=2)) for i in range(nb))


class Panel:
    """Chebyshev representation of regular determinants and contact responses."""
    def __init__(self, lo, hi, n, bb):
        self.bb = bb if hi == bb else None
        x = [lo, hi] if self.bb is None else [-np.sqrt(bb - lo), 0.]
        self.mid, self.half = np.mean(x), (x[1] - x[0]) / 2
        t = np.cos(np.linspace(np.pi, 0, n))
        self.es = self.energy(t)
        self.es[0], self.es[-1] = lo, hi
        self.transform = np.linalg.inv(cheb.chebvander(t, n - 1))

    def energy(self, t):
        x = self.mid + self.half * t
        return x if self.bb is None else self.bb - x*x

    def fit(self, y):
        return np.tensordot(self.transform, y, axes=1)

    def roots(self, poly):
        if abs(poly[0]) > np.sum(abs(poly[1:])):
            return np.empty(0), np.empty(0)
        r = cheb.chebroots(poly)
        # Intervals closed on the left, open on the right (BB is not bound).
        t = r.real[(abs(r.imag) < 1e-8) & (r.real >= -1 - 1e-11) & (r.real < 1 - 1e-11)]
        return t, self.energy(t)

    def sample(self, grid, g, pool):
        f = grid.columns.copy()
        f[:, :-1] *= g
        y, log, sign = zip(*pool.map(lambda e: grid.response(e, f), self.es))
        d = np.real(sign) * np.exp(log - np.max(log))
        y = np.array(y)
        k = f.T @ y
        b = np.arange(grid.n_bare)
        k[:, b, b] += self.es[:, None] - grid.bare
        # K_b contains just the bare tower, K_c adds a contact auxiliary
        # with zero diagonal counterterm (coefficient of C, not C=0).
        kb = k[:, :-1, :-1]
        self.d = d
        self.unproj = self.fit(d[:, None] * np.stack([np.linalg.det(kb), np.linalg.det(k)], axis=1))
        self.cof = self.fit(d[:, None] * np.stack([minor_sum(kb, len(b)), minor_sum(k, len(b))], axis=1))
        # adj(H_with_bare) f_contact, up to the free determinant. At ANY
        # simple contact-dependent root this is parallel to its two-meson wave,
        # including at C=0 by continuity. No resolvent poles to interpolate.
        x = y[:, :, -1:] - y[:, :, :-1] @ np.linalg.solve(kb, k[:, :-1, -1:])
        self.waves = x[:, :, 0] * (d * np.linalg.det(kb))[:, None]
        self.waves /= np.max(np.linalg.norm(self.waves, axis=1))

    def border(self, grid, g, basis, fixed, pool):
        # Include the frozen projector as an auxiliary with diagonal 1/EPS.
        f = np.column_stack((g * grid.columns[:, :-1], fixed, grid.columns[:, -1], basis))
        def response(e):
            return f.T @ grid.response(e, f)[0]
        j = np.array(list(pool.map(response, self.es)))
        b = np.arange(grid.n_bare)
        j[:, b, b] += self.es[:, None] - grid.bare
        j[:, len(b), len(b)] += 1 / EPS
        n = len(b) + 2
        self.j = j
        # For each contact coefficient store v^T Q v, ||v||=1. The
        # Schur complement includes cross terms between both projectors.
        qs = []
        for m in (n-1, n):
            k, h = j[:, :m, :m], j[:, :m, n:]
            q = j[:, n:, n:] - h.transpose(0, 2, 1) @ np.linalg.solve(k, h)
            q *= EPS
            q += np.eye(basis.shape[1])
            qs.append(self.fit((self.d * np.linalg.det(k))[:, None, None] * q))
        self.q = np.array(qs)
        self.wave = self.fit(self.waves @ basis)
        del self.waves

    def candidates(self, u):
        d = self.unproj @ u
        ts, es = self.roots(d)
        if not len(ts):
            return []
        de = self.half if self.bb is None else -2*self.half*(self.mid + self.half*ts)
        p = cheb.chebval(ts, self.cof @ u) * de / cheb.chebval(ts, cheb.chebder(d))
        return [(e, w, self, t) for e, w, t in zip(es, p, ts)]

    def joint(self, u, v):
        d = (self.q @ v) @ v
        return self.roots(u @ d)[1]

    def single(self, u, v):
        # Replace the frozen column by just the requested wave. Regression
        # against the two earlier *single* projector calculations.
        nb = self.j.shape[-1] - len(v) - 2
        a = np.eye(len(v) + nb + 2)[:, [*range(nb), nb+1, nb]].copy()
        a[nb, -1] = 0
        a[nb+2:, -1] = v
        k = a.T @ self.j @ a
        k[:, -1, -1] += 1 / EPS
        k[:, nb, :] *= u[1]
        k[:, nb, nb] += u[0]
        return self.roots(self.fit(self.d * np.linalg.det(k)))[1]


def direction(row):
    _, _, panel, t = row
    v = cheb.chebval(t, panel.wave)
    return v / np.linalg.norm(v)


class Scan:
    def __init__(self, grid, p, pool):
        self.grid, self.p, self.pool = grid, p, pool
        self.origin = 2000 * p.m_Bstar
        self.ome_e, self.fixed = frozen_ome(grid, self.origin)
        print(f'OME-only mass {self.origin + 1000*self.ome_e:.8f} MeV', flush=True)
        edges = [FLOOR, -1.2, -.6, -.3, -.16, -.11, grid.bb]
        self.panels = [Panel(lo, hi, 20, grid.bb) for lo, hi in zip(edges, edges[1:])]
        for panel in self.panels:
            panel.sample(grid, p.g, pool)
        _, s, vh = np.linalg.svd(np.vstack([w.waves for w in self.panels]), full_matrices=False)
        self.basis = vh[s > 1e-14*s[0]].T.copy()
        for panel in self.panels:
            panel.border(grid, p.g, self.basis, self.fixed, pool)
        grid.contact = 0.
        self.below = Census(Bound(grid, p), p.g, pool).count([FLOOR])[0]
        self.floor_det = cheb.chebval(-1., self.panels[0].unproj)
        print(f'{self.basis.shape[1]} response directions; {self.below} roots below floor at C=0', flush=True)

    def candidates(self, theta):
        u = chart(theta)
        rows = [r for panel in self.panels for r in panel.candidates(u)]
        # One rank-one contact changes the inertia at the floor by at most
        # one. Track absolute indices 1..3, excluding the ultradeep mode 0.
        below = self.below
        if (self.floor_det @ u) * self.floor_det[0] < 0:
            below -= int(np.sign(u[1]))
        if not 0 <= below <= 1 or len(rows) < 4 - below:
            raise ValueError(f'unresolved target at C={contact(theta)}: {below=}, {rows=}')
        return rows[1-below:4-below]

    def solve(self, theta, branch=None):
        rows = self.candidates(theta)
        if branch is None:
            branch = min(range(3), key=lambda i: rows[i][1])
        row = rows[branch]
        u, v = chart(theta), direction(row)
        es = np.concatenate([panel.joint(u, v) for panel in self.panels])
        masses = self.origin + 1000 * es
        picked, rms = nearest(masses)
        return rms, branch, row, v, masses, picked

    def singles(self, name):
        theta = np.arctan(self.p.contact)
        u = chart(theta)
        def one(v):
            return self.origin + 1000*np.concatenate([w.single(u, v) for w in self.panels])
        deep = direction(min(self.candidates(theta), key=lambda r: r[1]))
        dg = None
        if name == 'baseline':
            rows = [r for panel in self.panels for r in panel.candidates(u)]
            dg = one(direction(min(rows, key=lambda r: abs(r[0] - self.ome_e))))
        return verify_singles(name, one(deep), dg)

    def record(self, theta, branch=None):
        rms, index, row, v, masses, picked = self.solve(theta, branch)
        c = contact(theta)
        self.grid.contact = c
        deep = self.basis @ v
        def matrix(e):
            return self.grid.matrix(e) + update
        update = EPS * (np.outer(self.fixed, self.fixed) + np.outer(deep, deep))
        pencil = Bound(self.grid, self.p, matrix)
        def level(m):
            e = (m - self.origin)/1000
            a, scale = pencil.matrix(e, self.p.g)
            state = pencil.state(e, null(a), scale, 0)
            return {'M_MeV': m} | composition(pencil, state)
        levels = list(self.pool.map(level, masses[::-1]))
        print(f'C={c:.8g}, deep={self.origin+1000*row[0]:.6f}, RMS={rms:.6f} MeV, ' +
              ', '.join(f"{r['M_MeV']:.5f} ({100*r['P_bb']:.2f}%)" for r in levels), flush=True)
        return {'C_GeV^-2': finite_label(c), 'theta': theta, 'Delta_M_MeV': rms,
                'deep_M_MeV': self.origin + 1000*row[0], 'deep_P_bb': row[1], 'deep_index': index+1,
                'levels': levels, 'nearest_MeV': picked.tolist(), 'residuals_MeV': (picked-TARGET).tolist()}

    def sweep(self, name):
        tests = self.singles(name)
        theta = np.r_[-np.pi/2, THETAS]
        curve, indices, targets, picks, spectra = [], [], [], [], []
        for t in theta:
            rms, idx, row, _, masses, picked = self.solve(t)
            curve.append(rms)
            indices.append(idx)
            targets.append(self.origin + 1000*row[0])
            picks.append(picked.tolist())
            spectra.append(masses.tolist())
        # A branch switch can cause a discontinuity. Compare the one-sided
        # limits separately and never minimize across such a switch.
        switches = []
        cuts = np.flatnonzero(np.diff(indices))
        for i in cuts:
            a, b = indices[i:i+2]
            def gap(t):
                rows = self.candidates(t)
                return rows[a][1] - rows[b][1]
            t = brentq(gap, theta[i], theta[i+1], xtol=1e-14)
            sides = [self.solve(t, j) for j in (a, b)]
            switches.append({'theta': t, 'C_GeV^-2': contact(t),
                             'Delta_M_sides_MeV': [s[0] for s in sides],
                             'deep_sides_MeV': [self.origin + 1000*s[2][0] for s in sides]})
        print(f'{name}: switches {switches}', flush=True)
        minima = []
        bounds = [-np.pi/2, *(s['theta'] for s in switches), np.pi/2]
        for (lo, hi), group in zip(zip(bounds, bounds[1:]), np.split(np.arange(len(theta)), cuts+1), strict=True):
            branch = indices[group[0]]
            def objective(t):
                return self.solve(t, branch)[0]
            x = np.r_[lo, theta[group], hi]
            y = np.r_[objective(lo), np.asarray(curve)[group], objective(hi)]
            x, keep = np.unique(x, return_index=True)
            y = y[keep]
            for i in range(len(x)):
                if (i and y[i-1] < y[i]) or (i+1 < len(x) and y[i+1] < y[i]):
                    continue
                start, end = x[max(0, i-1)], x[min(len(x)-1, i+1)]
                optimum = minimize_scalar(objective, bounds=(start, end), method='bounded', options={'xatol': 1e-11})
                t = x[i] if y[i] <= optimum.fun else optimum.x
                rec = self.record(t, branch)
                rec['location'] = ('interior' if lo < t < hi else
                                   'one-sided limit from above' if t == lo else 'one-sided limit from below')
                minima.append(rec)
        best = min(minima, key=lambda r: r['Delta_M_MeV'])
        return {'V0_MeV': 1000*self.p.v0, 'OME_M_MeV': self.origin+1000*self.ome_e,
                'single_checks': tests, 'input': self.record(np.arctan(self.p.contact)), 'best': best,
                'minima': minima, 'switches': switches,
                'scan': {'theta': theta.tolist(), 'Delta_M_MeV': curve, 'deep_M_MeV': targets,
                         'nearest_MeV': picks, 'spectrum_MeV': spectra}}


def run(lib, dll, pool, name):
    p = archived(name)
    with model(lib, p) as (handle, current):
        grid = Grid(lib, dll, handle, current, (FLOOR, 0.))
        scan = Scan(grid, current, pool)
        result = scan.sweep(name)
    with model(lib, p, panel_nodes=2*p.panel_nodes) as (handle, fine):
        grid = Grid(lib, dll, handle, fine, (FLOOR, 0.))
        for r in [result['input'], *result['minima']]:
            energies = [(v['M_MeV'] - scan.origin)/1000 for v in reversed(r['levels'])]
            r['full_check'] = verify(grid, fine, contact(r['theta']), (r['deep_M_MeV']-scan.origin)/1000,
                                     scan.ome_e, energies, pool)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path, nargs='?', default=XB2C / 'zig-out/lib/libxb.so')
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--plot-only', action='store_true')
    args = parser.parse_args()
    path = STEM.with_suffix('.json')
    if args.plot_only:
        plot(json.loads(path.read_text()), STEM)
        return
    lib = library(args.library)
    data = {'PDG_MeV': TARGET.tolist(), 'threshold_BB_MeV': 2000*archived('baseline').m_B,
            'epsilon_GeV_each': EPS, 'floor_from_VV_GeV': FLOOR, 'cases': {}}
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        for name in ('baseline', 'shallow'):
            data['cases'][name] = run(lib, dll, pool, name)
    path.write_text(json.dumps(data, allow_nan=False) + '\n')
    plot(data, STEM)


if __name__ == '__main__':
    main()

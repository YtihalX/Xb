# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Plot the two-projector spectrum between the two input contacts, at each fixed V0.

uv run --script checks/projected_c_trajectories.py [libxb.so] [--workers N] [--plot-only]

Keep the physical-sheet projector energies from the real scan. For each certified
resonance rectangle compute both two-meson waves on its actual quadrature path
at those energies (note 07, st:projection), normalize with transposes, and use
the homogeneous equation to extend them to any on-shell nodes. The wave energies
lie below the rectangle: the bounds on Re Z for the kernel and mixed node rows
can only improve. No free pole of either bound state crosses a graph deforming
downwards at positive Re q. The projected secular determinant has
two extra auxiliary columns. These are tracks of local zeros, not a pole census.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from c_fit_2pp_projected import EPS, FLOOR, RESULTS, XB2C, Grid, Scan, archived, check, model
from baseline_1pp_cutoff_fit import library
from baseline_2pp_projection import POS_TOL
from shallow_2pp_c_trajectory import BB, BB_PV, MARGIN, S40, Rect, label, plan_at, Uncertified
from _projected_bound_tracks import bound_tracks
from _projected_track_grid import bridge, path, response
from _projected_track_plot import plot
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import lu_factor, lu_solve

STEM = RESULTS / 'projected-c-trajectories'


class Contour:
    """One common bound/resonance path; weights include q²/(2π²)."""
    real = False  # complex storage also on a straight S40 path
    matrix = Grid.matrix

    def __init__(self, lib, dll, handle, plan, scan, c, energies):
        self.lib, self.dll, self.handle, self.plan = lib, dll, handle, plan
        q, dq = path(dll, plan)
        self.q = q
        self.s = np.sqrt(dq * q**2 / (2*np.pi**2))
        self.free = range(6*len(q))  # Grid.matrix uses only the dimension
        nb = scan.p.n_bare
        forms = np.empty((len(q), nb), dtype=complex)
        dll.projection_forms(handle, len(q), q.ctypes.data, nb, forms.ctypes.data)
        self.columns = f = np.zeros((len(q), 6, nb+3), dtype=complex)
        f[:, 2, :nb], f[:, 2, nb] = forms, 1.
        self.energies = energies
        self.bare, self.g = scan.grid.bare, scan.p.g
        for i, e in enumerate(energies):
            a = self.matrix(complex(e))
            # Stabilize a null solve by a rank-one source t: (A+tt^T)v=t
            # gives Av=0, t^T v=1 at a simple zero with nonzero overlap.
            t = np.zeros((len(q), 6), dtype=complex)
            if i == 0:
                t[:, 5] = self.s  # G wave of the OME-only state
            else:
                t[:, 2] = self.s
                ff = self.s[:, None] * forms
                a[2::6, 2::6] += (ff * (self.g**2/(e-self.bare))) @ ff.T + c*np.outer(self.s, self.s)
            t = t.ravel()
            a += np.outer(t, t)
            lu = lu_factor(a, overwrite_a=True, check_finite=False)
            v = lu_solve(lu, t, check_finite=False)
            f[:, :, nb+1+i] = v.reshape(-1, 6) / (self.s[:, None] * np.sqrt(v @ v))

    def required_contact(self, z):
        j = response(self.dll, self.handle, self.plan, z, self.columns, self.energies)
        n = len(self.bare)
        b = np.arange(n)
        j[b, b] += (z - self.bare) / self.g**2
        j[n+1, n+1] += 1/EPS
        j[n+2, n+2] += 1/EPS
        # At this C both projector waves are held fixed while correcting E.
        return -np.linalg.det(np.delete(np.delete(j, n, 0), n, 1)) / np.linalg.det(j)


class Track:
    def __init__(self, scan, handle, sheet, path_kind=S40):
        self.scan, self.handle, self.sheet, self.kind = scan, handle, sheet, path_kind
        self.lib, self.dll = scan.grid.lib, scan.grid.dll

    def box(self, z, width):
        for _ in range(7):
            rect = Rect(z.real-width, z.real+width, z.imag-width, min(0., z.imag+width))
            try:
                plan, cert = plan_at(self.lib, self.handle, rect, self.sheet, self.kind)
            except Uncertified as err:
                reason = str(err)
                width /= 2
            else:
                return rect, plan, cert
        raise Uncertified(f'{label(self.sheet)} at {z}: {reason}')

    def root(self, c, seed):
        scan = self.scan
        deep = min(scan.candidates(np.arctan(c)), key=lambda r: r[1])[0]
        return self.root_at(c, seed, deep)

    def root_at(self, c, seed, deep):
        scan = self.scan
        energies = np.array([scan.ome_e, deep])
        z, prev, contour = seed, None, None
        for _ in range(14):
            if z.imag >= 0 or abs(z - seed) > .012:
                raise ValueError(f'predictor left local sheet at C={c}: {seed} -> {z}')
            if contour is None or not (rect.re_lo <= z.real <= rect.re_hi and rect.im_lo <= z.imag <= rect.im_hi):
                width = .0015 if self.kind == S40 else .0001
                rect, plan, cert = self.box(z, width)
                if max(energies) >= rect.re_lo:
                    raise ValueError('bound wave outside common analytic range')
                contour = Contour(self.lib, self.dll, self.handle, plan, scan, c, energies)
            f = contour.required_contact(z) - c
            if prev is None:
                h = min(1e-5, (rect.re_hi-z.real)/2)
                slope = (contour.required_contact(z+h) - c - f)/h
            else:
                z0, f0 = prev
                slope = (f-f0)/(z-z0)
            dz = f/slope
            if abs(dz) < 2e-10:
                return {'C': c, 'M_MeV': scan.origin + 1000*z.real, 'Gamma_MeV': -2000*z.imag,
                        'depth_MeV': cert.depth*1000, 'nodes': list(cert.node), 'correction_MeV': abs(dz)*1000}
            prev = z, f
            z -= dz
        raise ValueError(f'{label(self.sheet)} corrector did not converge at C={c}, z={z}')


def energy(record, origin):
    return complex(record['M_MeV']-origin, -.5*record['Gamma_MeV']) / 1000


def tracks(scan, handle, prior, case, cmin, cmax, pool):
    # Only use unprojected anchors as seeds. Solve the projected equation at
    # every plotted point, including both sides of the projector switch.
    switch, onset = case['switch'], case['bound']['onset']
    result = {}
    for sheet, key in [(BB, 'forward'), (BB_PV, 'backward')]:
        refs = sorted(prior[key]['points'], key=lambda r: r['C_GeV^-2'])
        cs = [r['C_GeV^-2'] for r in refs]
        z = [complex(*r['E_MeV'])/1000 for r in refs]
        seed = CubicSpline(cs, z)
        start = onset+.05 if sheet == BB else cmin
        mesh = np.unique(np.r_[np.linspace(start, cmax, 1+int(np.ceil((cmax-start)/.45))),
                               switch-.001, switch+.001, np.linspace(-.8, .8, 13)])
        trace = Track(scan, handle, sheet)
        def point(c):
            if sheet == BB:
                # Shift the threshold anchor in C; D-wave width ~ (E-BB)^(5/2).
                dc = c-onset
                if dc < .2:
                    guess = complex(scan.grid.bb+.0053*dc, -.00004*dc**2.5)
                else:
                    guess = complex(seed(c+(prior['BB_onset_C_GeV^-2']-onset)*(cmax-c)/(cmax-onset)))
            else:
                guess = complex(seed(c))
            return trace.root(c, guess)
        rows = list(pool.map(point, mesh))
        if sheet == BB:
            rows.insert(0, {'C': onset, 'M_MeV': scan.origin+1000*scan.grid.bb, 'Gamma_MeV': 0.})
        zs = np.array([energy(r, scan.origin) for r in rows])
        jump = max(abs(np.diff(zs)))
        check(jump < .004, f'{label(sheet)}: {len(rows)} points, largest pole step {jump*1000:.5g} MeV')
        print(f"{label(sheet)}: endpoints {rows[0]} -> {rows[-1]}", flush=True)
        result[label(sheet)] = rows
    return result


def replay(scan, lib, params, tracks, pool):
    # Compare two certified contours only in the strip adjacent to each
    # sheet. S40 still works across the other threshold and on broad poles.
    with ExitStack() as stack:
        handles = [stack.enter_context(model(lib, params, panel_nodes=2*params.panel_nodes,
                                               pole_margin=m))[0] for m in (.05, .01)]
        jobs = []
        for sheet in (BB, BB_PV):
            rows = tracks[label(sheet)]
            for c in ([-4., 0., 2.665] if sheet == BB else [-16.27, -6., 2.665]):
                jobs.append((sheet, min(rows, key=lambda r: abs(r['C']-c))))

        def compare(job):
            sheet, row = job
            c, z = row['C'], energy(row, scan.origin)
            out = {'sheet': label(sheet), 'C': c}
            for kind in (S40, MARGIN):
                if kind == MARGIN and any((z.real > t) != (s < 0) for t, s in zip(scan.grid.info.threshold, sheet)):
                    out['margin_limit'] = 'outside adjacent strip'
                    continue
                for handle in handles:
                    try:
                        r = Track(scan, handle, sheet, kind).root(c, z)
                    except Uncertified as err:
                        if kind == S40:
                            raise
                        out['margin_limit'] = str(err)
                        continue
                    delta = 1000*abs(energy(r, scan.origin)-z)
                    check(delta < POS_TOL, f'{label(sheet)} C={c:.6g}: doubled path {kind}, |dE|={delta:.3g} MeV')
                    out['S40_MeV' if kind == S40 else 'margin_MeV'] = delta
                    out.pop('margin_limit', None)
                    break
            return out
        tests = list(pool.map(compare, jobs))
        for sheet in (BB, BB_PV):
            check(any(r['sheet']==label(sheet) and 'margin_MeV' in r for r in tests),
                  f'{label(sheet)}: at least one second certified path')
        return tests


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path, nargs='?', default=XB2C/'zig-out/lib/libxb.so')
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--plot-only', action='store_true')
    args = parser.parse_args()
    dest = STEM.with_suffix('.json')
    if args.plot_only:
        plot(json.loads(dest.read_text()), STEM)
        return
    ref = json.loads((RESULTS/'c-fit-2pp-projected.json').read_text())
    prior = json.loads((RESULTS/'shallow-2pp-c-trajectory.json').read_text())
    cmin, cmax = [archived(k).contact for k in ('baseline', 'shallow')]
    lib = library(args.library.resolve())
    data = {'cases': {}}
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        for name, old in ref['cases'].items():
            print(f'INFO {name}', flush=True)
            with model(lib, archived(name)) as (handle, p), model(lib, archived(name), panel_nodes=8) as (coarse, pc):
                grid = Grid(lib, dll, handle, p, (FLOOR, 0.))
                scan = Scan(grid, p, pool)
                data['thresholds_MeV'] = [scan.origin+1000*t for t in grid.info.threshold]
                case = data['cases'][name] = {'V0_MeV': old['V0_MeV'], 'switch': old['switches'][0]['C_GeV^-2']}
                case['bound'] = bound_tracks(scan, old, cmin, cmax)
                case['resonances'] = tracks(scan, coarse, prior, case, cmin, cmax, pool)
                case['checks'] = replay(scan, lib, pc, case['resonances'], pool)
    dest.write_text(json.dumps(data, allow_nan=False) + '\n')
    plot(data, STEM)


if __name__ == '__main__':
    main()

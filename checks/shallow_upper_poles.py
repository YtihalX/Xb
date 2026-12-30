# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Solve the two-projector equation directly at Im E > 0 on both shallow tracks.

Use the earlier fixed-V0 contact scan for displaced initial guesses only. The
binding-scan lower poles enter only after solving, for the reflection test.
Local solves, not an argument-principle count of all poles in the upper plane.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from baseline_1pp_cutoff_fit import library
from baseline_2pp_projection import Grid, POS_TOL, RESULTS, XB2C, call, check, model
from c_fit_2pp_projected import archived
from projected_c_trajectories import Contour, Track
from shallow_2pp_c_trajectory import BB, BB_PV, label
from _projected_track_grid import bridge
from _shallow_binding_transfer import seeds
from _shallow_binding_plot import plot_plane
import numpy as np

OUTPUT = RESULTS / 'shallow-upper-poles.json'


def upper_root(track, c, deep, start):
    """Secant corrector on the upper contour, with energies and momenta in GeV."""
    scan = track.scan
    energies = np.array([scan.ome_e, deep])
    z, contour, previous = start, None, None
    for iteration in range(16):
        if not (z.imag > 0 and abs(z-start) < .012):
            raise ValueError(f'{label(track.sheet)} C={c}: left upper neighborhood {start} -> {z}')
        if contour is None or not (rect.re_lo <= z.real <= rect.re_hi and rect.im_lo <= -z.imag <= rect.im_hi):
            # The real kernel parameters make the geometric certificate invariant
            # under reflection. Only the box and path are reflected, not the LSE.
            rect, plan, cert = track.box(z.conjugate(), .0015)
            if max(energies) >= rect.re_lo:
                raise ValueError('bound wave outside common analytic range')
            call(track.dll.track_upper_plan, plan)
            contour = Contour(track.lib, track.dll, track.handle, plan, scan, c, energies)
        f = contour.required_contact(z) - c
        if previous is None:
            h = 1e-5
            slope = (contour.required_contact(z+h) - c - f)/h
        else:
            z0, f0 = previous
            slope = (f-f0)/(z-z0)
        step = f/slope
        if abs(step) < 2e-10 and abs(f) < 1e-7:
            if iteration == 0:
                raise ValueError('seed already a zero; require a displaced start')
            return {'E_MeV': [1000*z.real, 1000*z.imag], 'start_MeV': [1000*start.real, 1000*start.imag],
                    'iterations': iteration, 'abs_contact_residual_GeV^-2': abs(f),
                    'correction_MeV': 1000*abs(step), 'height_MeV': cert.depth*1000,
                    'nodes': list(cert.node)}
        previous = z, f
        z -= step
    raise ValueError(f'{label(track.sheet)} C={c}: no convergence from {start}')


def calculate(lib, dll, data, pool):
    p = archived('shallow')
    origin = 2000*p.m_Bstar
    ome = (data['OME_M_MeV']-origin)/1000
    upper = {'panel_nodes': p.panel_nodes, 'threshold_MeV': origin}
    for key, sheet in [('points', BB_PV), ('shadow', BB)]:
        fits = [{k: r[k] for k in ('EB_Xb_MeV', 'C', 'V0_MeV', 'spurious_2pp_MeV')} for r in data[key]]
        guesses = seeds(p, fits, sheet)

        def solve(fit, predictor):
            # Start off the fixed-offset trajectory, including at the narrow end.
            start = complex(predictor.real + .0002, abs(predictor.imag) + .00005)
            with model(lib, p, contact=fit['C'], v0=fit['V0_MeV']/1000) as (handle, q):
                grid = Grid(lib, dll, handle, q, (-1.25, 0.))
                scan = SimpleNamespace(grid=grid, p=q, ome_e=ome)
                root = upper_root(Track(scan, handle, sheet), fit['C'],
                                  (fit['spurious_2pp_MeV']-origin)/1000, start)
            return {'sheet': label(sheet), 'EB_Xb_MeV': fit['EB_Xb_MeV'], **root}

        rows = upper[key] = list(pool.map(solve, fits, guesses))
        for r, lower in zip(rows, data[key], strict=True):
            expected = complex(lower['M_MeV']-origin, lower['Gamma_MeV']/2)
            r['reflection_error_MeV'] = abs(complex(*r['E_MeV']) - expected)
        worst = max(r['reflection_error_MeV'] for r in rows)
        check(worst < POS_TOL, f'{label(sheet)}: {len(rows)} upper roots, max |E_upper - E_lower*|={worst:.4g} MeV')
    return upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=16)
    parser.add_argument('--plot-only', action='store_true')
    args = parser.parse_args()
    data = json.loads((RESULTS/'shallow-binding-both.json').read_text())
    if args.plot_only:
        upper = json.loads(OUTPUT.read_text())
    else:
        path = (XB2C/'zig-out/lib/libxb.so').resolve()
        lib = library(path)
        with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
            upper = calculate(lib, bridge(path, build), data, pool)
        OUTPUT.write_text(json.dumps(upper, indent=2, allow_nan=False) + '\n')
    plot_plane(data, upper, RESULTS/'shallow-binding-plane')


if __name__ == '__main__':
    main()

# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Shallow 1++ constrained refits and double-projected (-,-,+) partner poles.

    uv run --script checks/shallow_binding_scan.py [libxb.so]

At each trial V0 retune C to place the projected Xb pole, then minimize the
three chi_b1 mass RMS as in Zhang:2026iyr Table VIII. No 2++ refit. Use the
same frozen OME and moving spurious-state terms as projected_c_trajectories.
Binding is threshold minus the complex pole mass, hence Im E_B = +Gamma/2.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from baseline_1pp_cutoff_fit import library
from baseline_2pp_cutoff import Bound
from baseline_2pp_cutoff_census import Census
from baseline_2pp_projection import Grid, POS_TOL, RESULTS, XB2C, check, model
from c_fit_2pp_projected import EPS, archived
from _projected_c_check import _wave
from _projected_track_grid import bridge
from _shallow_binding_fit import DeepLevels, ShallowFit
from _shallow_binding_transfer import seeds, solve
from shallow_2pp_c_trajectory import BB, BB_PV, label
from _shallow_binding_plot import plot
import numpy as np
from scipy.linalg.blas import dger

STEM = RESULTS / 'shallow-binding-both'
BINDINGS = np.r_[.1, .25, .5, np.arange(1., 51.)]
PROBES = (1., 25., 28., 50.)


def check_bound(lib, dll, p, mu, fit, pool):
    """Independent doubled-grid inertia brackets, without the interpolated fit matrix."""
    eb = fit['EB_Xb_MeV']
    with model(lib, p, sector=1, mu_pv=mu, panel_nodes=2*p.panel_nodes,
               contact=fit['C'], v0=fit['V0_MeV']/1000) as (handle, fine):
        grid = Grid(lib, dll, handle, fine, (-1., 0.))
        origin = 1000*(p.m_B + p.m_Bstar)
        e = (fit['spurious_1pp_MeV'] - origin)/1000
        values, waves = _wave(Bound(grid, fine), p.g, e)
        i = np.argmin(abs(values))
        check(abs(values[i]) < 1e-7, f'Xb {eb:g} MeV: doubled 1++ spurious mode at {e*1000:.6f} MeV')
        v = waves[:, i] / np.linalg.norm(waves[:, i])

        def projected(z):
            return dger(EPS, v, v, a=grid.matrix(z), overwrite_a=True)

        levels = np.r_[np.asarray(fit['chi_b1_MeV']) - origin, -eb]
        probes = [(m + step)/1000 for m in levels for step in (-POS_TOL, POS_TOL)]
        counts = Census(Bound(grid, fine, projected), p.g, pool).count(probes)
        check(all(b == a+1 for a, b in zip(counts[::2], counts[1::2])),
              f'Xb {eb:g} MeV: 1P,2P,3P,Xb doubled momentum brackets ±{POS_TOL} MeV: {counts}')
        return counts


def anchor(fit):
    # Published rounded masses and RMS; the C library uses converged panels
    # rather than the reference's single 24-node rule.
    delta = np.max(abs(np.array(fit['chi_b1_MeV']) - [9884., 10246., 10535.]))
    check(delta < 1 and abs(fit['Delta_M_MeV']-15) < .05 and abs(fit['V0_MeV']-362) < .5,
          f"Table VIII projected: max mass difference {delta:.5f} MeV, RMS {fit['Delta_M_MeV']:.5f} MeV, "
          f"V0={fit['V0_MeV']:.5f} MeV, C={fit['C']:.7f} vs 2.66 GeV^-2")


def calculate(lib, dll, pool):
    p = archived('shallow')
    with (XB2C.parent/'HadronDynamics.jl/data/bochiEFT/central.toml').open('rb') as f:
        mu = tomllib.load(f)['parameters']['muPV']
    with model(lib, p, sector=1, mu_pv=mu) as (handle, q):
        fit = ShallowFit(Grid(lib, dll, handle, q, (-1., 0.)), q, pool, BINDINGS)
        fits = [row for x in BINDINGS if (row := fit.fit(x)) is not None]
        gaps = sorted(set(BINDINGS) - {r['EB_Xb_MeV'] for r in fits})
        print('No self-consistent interior minimum:', gaps, flush=True)
    check(max(r['constraint_residual'] for r in fits) < 1e-10, f'{len(fits)} projected Xb constraints')
    anchor(next(r for r in fits if r['EB_Xb_MeV'] == 1))
    origin = 2000*p.m_Bstar
    ome_mass = json.loads((RESULTS/'c-fit-2pp-projected.json').read_text())['cases']['shallow']['OME_M_MeV']
    ome = (ome_mass - origin)/1000
    with model(lib, p) as (handle, q):
        deep = DeepLevels(Grid(lib, dll, handle, q, (-1., 0.)), q, pool)
        for r in fits:
            r.update(deep.transfer(r))
            r['branch'] += 3*r['member_1pp']
            print(f"FIT {r['EB_Xb_MeV']:5.2f} MeV C={r['C']:.7f} V0={r['V0_MeV']:.6f} MeV "
                  f"RMS={r['Delta_M_MeV']:.5f} MeV", flush=True)
        original = {'C': p.contact, 'V0_MeV': 1000*p.v0}
        original.update(deep.transfer(original))

    def pole(r, seed, nodes, sheet=BB_PV):
        return solve(lib, dll, p, r, (r['spurious_2pp_MeV']-origin)/1000, ome, seed, nodes, sheet)

    # Isolate the replay at the exact archived parameters from changes due to refitting.
    guesses = seeds(p, [*fits, original])
    reference = guesses.pop()
    coarse = p.panel_nodes//2
    replay = pole(original, reference, coarse)
    diff = abs(complex(replay['Re_EB_Xb2_MeV'], replay['Im_EB_Xb2_MeV']) + 1000*reference)
    check(diff < POS_TOL, f'archived double-projected pole at original inputs: |dE|={diff:.3g} MeV')
    tests, tracks = [], []
    for sheet in (BB, BB_PV):
        guesses = seeds(p, fits, sheet)
        def point(job):
            r, guess = job
            return r | pole(r, guess, p.panel_nodes, sheet)
        rows = list(pool.map(point, zip(fits, guesses, strict=True)))
        tracks.append(rows)
        z = np.array([complex(r['Re_EB_Xb2_MeV'], r['Im_EB_Xb2_MeV']) for r in rows])
        same = np.diff([r['branch'] for r in rows]) == 0
        jump = max(abs(np.diff(z)[same]))
        check(jump < 4 and np.all(z.imag > 0), f'{label(sheet)} max step {jump:g} MeV; endpoint {z[-1]}')
        for r, b in zip(rows, z, strict=True):
            eb = r['EB_Xb_MeV']
            if eb not in PROBES:
                continue
            counts = check_bound(lib, dll, p, mu, r, pool) if sheet == BB else None
            fine = pole(r, -b/1000, 2*r['panel_nodes'], sheet)
            shift = abs(b - complex(fine['Re_EB_Xb2_MeV'], fine['Im_EB_Xb2_MeV']))
            check(shift < POS_TOL, f'{label(sheet)} Xb {eb:g} MeV: doubled path |dE|={shift:.3g} MeV')
            tests.append({'sheet': label(sheet), 'EB_Xb_MeV': eb, 'inertia_1pp': counts, 'shift_2pp_MeV': shift})
    return {'points': tracks[1], 'shadow': tracks[0], 'gaps_MeV': gaps, 'checks': tests, 'epsilon_GeV': EPS,
            'thresholds_MeV': [1000*(p.m_B+p.m_Bstar), origin], 'OME_M_MeV': ome_mass,
            'archived_input': original | replay, 'replay_shift_MeV': diff,
            'bound_panel_nodes': p.panel_nodes, 'tolerance_MeV': POS_TOL}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path, nargs='?', default=XB2C/'zig-out/lib/libxb.so')
    parser.add_argument('--workers', type=int, default=12)
    parser.add_argument('--plot-only', action='store_true')
    args = parser.parse_args()
    dest = STEM.with_suffix('.json')
    if args.plot_only:
        data = json.loads(dest.read_text())
    else:
        lib = library(args.library.resolve())
        with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
            data = calculate(lib, bridge(args.library.resolve(), build), pool)
        dest.write_text(json.dumps(data, allow_nan=False, indent=2) + '\n')
    plot(data, STEM)


if __name__ == '__main__':
    main()

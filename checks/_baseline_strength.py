"""Continue the projected baseline (-,-,+) pole as both projector strengths vanish."""

from types import SimpleNamespace
import json

from baseline_2pp_projection import Grid, RESULTS, check, model
from _projected_track_grid import response
from projected_c_trajectories import Contour, Track, energy
from shallow_2pp_c_trajectory import BB_PV, label
import numpy as np
from scipy.optimize import newton


CENTER = -0.04523 - 0.03071j
RADIUS = 0.0012
WIDTH = 0.0015
STEPS = (10., 5., 2., 1., .5, .2, .1, .05, .02, .01, 0.)
TOL = 1e-4  # MeV


def strength(lib, dll, p, pool):
    ref = json.loads((RESULTS / 'c-fit-2pp-projected.json').read_text())['cases']['baseline']
    traj = json.loads((RESULTS / 'projected-c-trajectories.json').read_text())['cases']['baseline']
    origin = 2000 * p.m_Bstar
    ome = (ref['OME_M_MeV'] - origin) / 1000
    deep = (ref['input']['deep_M_MeV'] - origin) / 1000
    energies = np.array([ome, deep])
    seed = min(traj['resonances'][label(BB_PV)], key=lambda r: abs(r['C'] - p.contact))
    z0 = energy(seed, origin)

    with model(lib, p) as (handle, q):
        grid = Grid(lib, dll, handle, q, (-1., 0.))
        scan = SimpleNamespace(grid=grid, p=q, origin=origin, ome_e=ome)
        rect, plan, _ = Track(scan, handle, BB_PV).box(CENTER, WIDTH)
        radius = min(RADIUS, .95*(rect.re_hi-CENTER.real))
        contour = Contour(lib, dll, handle, plan, scan, p.contact, energies)

        angles = 2 * np.pi * np.arange(16) / 16
        points = CENTER + radius * np.exp(1j * angles)
        samples = np.array(list(pool.map(
            lambda pt: response(dll, handle, plan, pt, contour.columns, contour.energies), points)))
        coeffs = np.fft.fft(samples, axis=0) / len(samples)
        powers = np.arange(len(samples))
        nb = len(grid.bare)
        bare = np.arange(nb)

        def taylor(z):
            s = (z - CENTER) / radius
            return np.tensordot(s ** powers, coeffs, axes=(0, 0))

        def determinant(z, j, eps):
            a = j.copy()
            a[bare, bare] += (z - grid.bare) / p.g**2
            a[nb, nb] += 1 / p.contact
            a[-2:, :] *= eps
            a[-2, -2] += 1.
            a[-1, -1] += 1.
            return np.linalg.det(a)

        def det_taylor(z, eps):
            return determinant(z, taylor(z), eps)

        rows, z = [], z0
        for eps in STEPS:
            start = z
            z = newton(lambda zz: det_taylor(zz, eps), start, x1=start + 2e-7,
                       tol=1e-12, maxiter=20)
            print(eps, z, flush=True)
            if abs(z - CENTER) > radius:
                raise ValueError(f'baseline pole outside the Taylor disk at eps={eps}: z={z}')
            rows.append((eps, z))

        h = 1e-7
        jobs = [(eps, z, (det_taylor(z + h, eps) - det_taylor(z - h, eps)) / (2 * h))
                for eps, z in rows]

        def direct(item):
            eps, z, slope = item
            j = response(dll, handle, plan, z, contour.columns, contour.energies)
            return 1000 * abs(determinant(z, j, eps) / slope)

        errors = list(pool.map(direct, jobs))
        check(all(err < TOL for err in errors),
              f"baseline projector strengths: direct response residuals < {TOL:g} MeV "
              f"(max {max(errors):.3g})")
        return [{'eps_GeV': float(eps),
                 'E_MeV': [1000 * float(z.real), 1000 * float(z.imag)],
                 'error_MeV': float(err)}
                for (eps, z), err in zip(rows, errors)]

"""Doubled-grid full momentum inertia, independent of the small determinant."""

from copy import copy

from baseline_2pp_cutoff import Bound
from baseline_2pp_cutoff_census import Census
from baseline_2pp_projection import POS_TOL, check
import numpy as np
from scipy.linalg import eigh
from scipy.linalg.blas import dger


WIDTH = POS_TOL / 1000  # GeV


def _wave(pencil, g, energy):
    a, scale = pencil.matrix(energy, g)
    vals, vectors = eigh(a, subset_by_index=(0, 8), overwrite_a=True, check_finite=False)
    return vals, vectors[:pencil.size] * scale[:pencil.size, None]


def verify(grid, p, contact, deep_e, ome_e, energies, pool):
    """Rebuild the two unprojected waves and bracket every projected root."""
    lo, hi = -2.5, grid.bb - 1e-8
    grid.contact = contact
    ome = copy(grid)
    ome.contact = 0.
    waves = []
    for source, g, e, label in [(ome, 0., ome_e, 'OME'), (grid, p.g, deep_e, 'spurious')]:
        pencil = Bound(source, p)
        modes = pool.submit(_wave, pencil, g, e)
        left, right = Census(pencil, g, pool).count([e-WIDTH, e+WIDTH])
        vals, vectors = modes.result()
        # The crossing eigenvector has index equal to the raw inertia on
        # its low-energy side, even in the auxiliary chart at 1/C=0.
        check(right == left + 1 and np.argmin(abs(vals)) == left,
              f'C={contact:.9g}: doubled {label} null mode at {2000*p.m_Bstar+1000*e:.7f} MeV')
        v = vectors[:, left]
        waves.append(v / np.linalg.norm(v))

    def sample(e):
        a = grid.matrix(e)
        for v in waves:
            a = dger(10., v, v, a=a, overwrite_a=True)
        return a

    survey = Census(Bound(grid, p, sample), p.g, pool)
    probes = [lo, hi, *(x for e in energies for x in (max(lo, e-WIDTH), min(hi, e+WIDTH)))]
    low, high, *counts = survey.count(probes)
    # Check absolute counts, not just sign changes: no skipped or repeated root.
    expected = [i for k in range(low, high) for i in (k, k+1)]
    check(counts == expected and high - low == len(energies),
          f'C={contact:.9g}: doubled inertia {low}->{high}, {counts} for {len(energies)} brackets ±{POS_TOL:g} MeV')
    return {'window_GeV': [lo, hi], 'half_width_MeV': POS_TOL, 'inertia': [low, high], 'brackets': counts}

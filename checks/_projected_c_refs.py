"""Regress Eq. (G1) against the archived one-projector runs at g_lat."""

import json

from baseline_2pp_projection import POS_TOL, RESULTS, check
import numpy as np


def compare(label, masses, bound, gs, g_lat):
    i = int(np.argmin(abs(np.asarray(gs) - g_lat)))
    check(abs(gs[i] - g_lat) < 1e-9, f'{label}: archive includes g_lat')
    rows = [level for group in bound.values() for level in group[i]] if isinstance(bound, dict) else bound[i]
    expected = sorted(m for m, _ in rows)
    check(len(masses) == len(expected), f'{label}: {len(masses)} levels vs {len(expected)} archived')
    err = float(np.max(abs(masses - expected)))
    check(err < POS_TOL, f'{label}: max |dM|={err:.3g} MeV')
    return err


def verify_singles(name, deep_masses, dg_masses):
    # The molecule archive uses the full g_lat wave, NOT the production
    # OME-only direction. Reconstruct its original wave just for this check.
    ref = json.loads((RESULTS / f'{name}-2pp-projection.json').read_text())
    gs = ref['g_MeV' if name == 'baseline' else 'bound_g_MeV']
    out = {'deep_max_error_MeV': compare(f'{name} deep-only', deep_masses,
                                         ref['variants']['10']['bound'], gs, ref['g_lat_MeV'])}
    if name == 'baseline':
        mol = json.loads((RESULTS / 'baseline-2pp-mol-projection.json').read_text())
        variant = mol['variants']['10_frozen']
        out['dg_max_error_MeV'] = compare('baseline (1,3)-only', dg_masses, variant['bound'],
                                          variant['g_MeV'], mol['g_lat_MeV'])
    return out

"""Transfer shallow 1++ fitted (C, V0) to the double-projected 2++ (-,-,+) pole."""

from types import SimpleNamespace
import json

from baseline_2pp_projection import Grid, RESULTS, model
from projected_c_trajectories import Track, energy
from shallow_2pp_c_trajectory import BB_PV, label
import numpy as np


def solve(lib, dll, p, fit, deep, ome, seed, nodes, sheet=BB_PV):
    """Solve the projected 2++ pole at the fitted C and V0."""
    c = fit['C']
    with model(lib, p, v0=fit['V0_MeV']/1000, contact=c, panel_nodes=nodes) as (handle, q):
        grid = Grid(lib, dll, handle, q, (-1., 0.))
        scan = SimpleNamespace(grid=grid, p=q, origin=2000*q.m_Bstar, ome_e=ome)
        root = Track(scan, handle, sheet).root_at(c, seed, deep)
    root['Re_EB_Xb2_MeV'] = 2000*p.m_Bstar - root['M_MeV']
    root['Im_EB_Xb2_MeV'] = root['Gamma_MeV']/2
    root['panel_nodes'] = nodes
    root['sheet'] = label(sheet)
    return root


def _linear(cs, zs, c):
    if c <= cs[0]:
        i = 0
    elif c >= cs[-1]:
        i = len(cs) - 2
    else:
        i = min(int(np.searchsorted(cs, c, side='right')) - 1, len(cs) - 2)
    t = (c - cs[i]) / (cs[i+1] - cs[i])
    return zs[i] + t*(zs[i+1] - zs[i])


def seeds(p, fits, sheet=BB_PV):
    """Interpolate archived pole seeds on the sheet at each fit C, never across the switch."""
    data = json.loads((RESULTS / 'projected-c-trajectories.json').read_text())
    case = data['cases']['shallow']
    rows = sorted((r for r in case['resonances'][label(sheet)] if r['Gamma_MeV'] != 0), key=lambda r: r['C'])
    origin = 2000*p.m_Bstar
    cs = np.array([r['C'] for r in rows])
    zs = np.array([energy(r, origin) for r in rows])
    switch = case['switch']
    sides = []
    for mask in (cs < switch, cs > switch):
        x, z = cs[mask], zs[mask]
        _, keep = np.unique(x, return_index=True)
        sides.append((x[keep], z[keep]))
    out = []
    for fit in fits:
        c = fit['C']
        x, z = sides[0] if c < switch else sides[1]
        out.append(_linear(x, z, c))
    return out

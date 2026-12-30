# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy", "scipy", "sympy", "matplotlib"]
# ///
"""Broad sheet-III pole: original fit, then fixed-mb 1++ refits without projectors."""
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
import json
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import library
from _baseline_strength import strength
from _projected_track_grid import bridge
from baseline_2pp_projection import RESULTS, XB2C, Params, Cplx, call, check
from shallow_2pp_c_trajectory import BB_PV, Rect, S40, archive, plan_at, solve, workspace, Uncertified
import numpy as np


def locate(lib, p, seed):
    # Local secant on the full bordered determinant. Recenter the certified
    # plan as necessary; never clip the sheet at the PV threshold line.
    with workspace(lib, p, panel_nodes=8) as (h, ws):
        def value(z):
            for w in (.001, .00025, .00005):
                try:
                    plan, _ = plan_at(lib, h, Rect(z.real-w,z.real+w,z.imag-w,z.imag+w), BB_PV, S40)
                    break
                except Uncertified:
                    if w == .00005:
                        raise
            ld = Cplx()
            call(lib.xb_det, h, ws, plan, Cplx(z.real,z.imag), ct.byref(ld), 0, None)
            return np.exp(complex(ld.re,ld.im))
        prev = seed + .00005
        old = value(prev)
        z = seed
        for _ in range(18):
            f = value(z)
            step = f*(z-prev)/(f-old)
            if abs(step) < 1e-9:
                return z
            prev,old = z,f
            z -= step/max(1.,abs(step)/.003)
            if z.imag >= 0:
                break
        raise ValueError(f'no root at {p.cutoff}: {z}')


def main():
    path = (XB2C/'zig-out/lib/libxb.so').resolve()
    lib = library(path)
    base = archive('baseline')[0]['params'] | {'mu_pv':float('nan')}
    fits = json.loads((RESULTS/'baseline-2pp-cutoff-census.json').read_text())['cutoffs']
    params = [Params(**base)] + [Params(**(base | dict(cutoff=r['cutoff_GeV'], contact=r['C_GeV^-2'],
                                                      v0=r['V0_MeV']/1000))) for r in fits]
    def rough(p):
        z = locate(lib,p,-.04523-.03071j)
        print('coarse',p.cutoff,z*1000,flush=True)
        return z
    def refine(pair):
        p,z = pair
        pole = solve(lib,p,BB_PV,p.contact,z,.0005,panels=16)
        shift = abs(z-pole.e)*1000
        check(shift < .1, f'Lambda={p.cutoff} E={1000*pole.e} MeV, doubling shift {shift:g} MeV')
        return pole.record() | dict(cutoff_GeV=p.cutoff,V0_MeV=p.v0*1000,shift_MeV=shift)
    with ThreadPoolExecutor(12) as pool, TemporaryDirectory() as build:
        trace = strength(lib, bridge(path, build), params[0], pool)
        roots = list(pool.map(rough,params))
        rows = list(pool.map(refine,zip(params,roots)))
        # Check every link outward from the original fit, without assuming
        # that independent solves with a common starting value track one pole.
        center = next(i for i,p in enumerate(params) if i and p.cutoff == 4)
        def link(i):
            prior = 0 if i == center else i + (1 if i < center else -1)
            z = locate(lib, params[i], complex(*rows[prior]['E_MeV'])/1000)
            error = 1000*abs(z-roots[i])
            check(error < .001, f'neighbor seed Lambda={params[i].cutoff}: {error:g} MeV')
            return error
        links = list(pool.map(link, range(1,len(params))))
    for r, err in zip(rows[1:], links, strict=True):
        r['neighbor_error_MeV'] = err
    for sample, reference in [(trace[0], complex(-45.16766471743,-30.76152166687)),
                              (trace[-1], complex(*rows[0]['E_MeV']))]:
        delta = abs(complex(*sample['E_MeV'])-reference)
        check(delta < .0001, f"strength endpoint {sample['eps_GeV']}: {delta:g} MeV")
    data = {'original':rows[0], 'matched':rows[1:], 'strength':trace}
    (RESULTS/'baseline-broad-cutoff.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()

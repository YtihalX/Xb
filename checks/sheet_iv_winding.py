# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Empirical argument-principle count for the projected 1 MeV transfer on (+,-,+).

Each certified rectangle has its own fixed contour. Count the full bordered
matrix, not the meromorphic contact quotient. All box coordinates are MeV.
"""

from concurrent.futures import ThreadPoolExecutor
import json
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from baseline_1pp_cutoff_fit import library
from baseline_2pp_projection import Grid, RESULTS, XB2C, model
from c_fit_2pp_projected import EPS, archived
from projected_c_trajectories import Contour
from shallow_2pp_c_trajectory import Rect, S40, Uncertified, plan_at
from _projected_track_grid import bridge, response
import numpy as np

SHEET = (1, -1, 1)
NODES = 6
BOX = (-85., -2.5, -30., -1.)


def area(box):
    a, b, c, d = box
    return (b-a)*(d-c)


def tiles(lib, handle, pool):
    def certify(box):
        try:
            return plan_at(lib, handle, Rect(*(x/1000 for x in box)), SHEET, S40)
        except Uncertified as exc:
            return str(exc).split()[0]

    # First split isolates the mandatory PV node's difficult subthreshold region.
    pending = [(a, b, c, d) for a, b in [(-85., -55.), (-55., -50.), (-50., -48.),
                                         (-48., -40.), (-40., -20.), (-20., -2.5)]
               for c, d in [(-30., -20.), (-20., -10.), (-10., -5.), (-5., -1.)]]
    ok, excluded = [], []
    while pending:
        batch, pending = pending, []
        for box, result in zip(batch, pool.map(certify, batch), strict=True):
            if not isinstance(result, str):
                ok.append((box, *result))
                continue
            a, b, c, d = box
            if max(b-a, d-c) <= 2.5:
                excluded.append({'box': box, 'condition': result})
            elif b-a > d-c:
                pending.extend([(a, (a+b)/2, c, d), ((a+b)/2, b, c, d)])
            else:
                pending.extend([(a, b, c, (c+d)/2), (a, b, (c+d)/2, d)])
    return ok, excluded


def determinant(contour, c, z):
    # det(A) det(diag((z-e_n)/g²,1/C,1/eps,1/eps)+X^T G A^-1 X).
    # The product cancels the OME resolvent poles; omitted factors are constant.
    j, phase, logabs = response(contour.dll, contour.handle, contour.plan, z,
                                contour.columns, contour.energies, with_det=True)
    n = len(contour.bare)
    i = np.arange(n)
    j[i, i] += (z-contour.bare)/contour.g**2
    j[n, n] += 1/c
    j[n+1, n+1] += 1/EPS
    j[n+2, n+2] += 1/EPS
    sign, ld = np.linalg.slogdet(j)
    if not np.isfinite(ld + logabs):
        raise ValueError(f'singular boundary at {z}')
    return phase*sign, float(ld+logabs)


def boundary(box, n):
    a, b, c, d = box
    corners = np.array([a+1j*c, b+1j*c, b+1j*d, a+1j*d])/1000
    return np.linspace(corners, np.roll(corners, -1), n, endpoint=False).T.ravel()


def count(contours, c, pool):
    # Reuse all old vertices on doubling. Each side has n segments.
    active = list(range(len(contours)))
    samples = [{} for _ in active]
    for n in (2, 4, 8, 16, 32, 64):
        edges = {i: boundary(contours[i][0]['box'], n) for i in active}
        jobs = [(i, z) for i in active for z in edges[i] if z not in samples[i]]
        def evaluate(job):
            i, z = job
            return determinant(contours[i][1], c, z)
        for (i, z), value in zip(jobs, pool.map(evaluate, jobs), strict=True):
            samples[i][z] = value
        for i in list(active):
            row, _ = contours[i]
            phase, ld = zip(*(samples[i][z] for z in edges[i]))
            steps = np.angle(np.roll(phase, -1)*np.conj(phase))
            w = float(np.sum(steps)/(2*np.pi))
            if not np.isfinite(w) or abs(w-round(w)) > 1e-7:
                raise ValueError(f'invalid winding {w}')
            counts = row['windings']
            counts.append(round(w))
            row['max_step_rad'] = float(max(abs(steps)))
            row['max_log_step'] = float(max(abs(np.roll(ld, -1)-ld)))
            if (n >= 8 and len(set(counts[-3:])) == 1 and w > -.5 and
                    row['max_step_rad'] < np.pi/2 and row['max_log_step'] < np.log(8)):
                row['count'] = round(w)
                active.remove(i)
        print(f'{n} segments/side: {len(jobs)} new samples, {len(active)} unresolved', flush=True)
        if not active:
            break


def main():
    data = json.loads((RESULTS/'shallow-binding-both.json').read_text())
    fit = next(r for r in data['points'] if r['EB_Xb_MeV'] == 1.)
    c, origin = fit['C'], data['thresholds_MeV'][1]
    energies = (np.array([data['OME_M_MeV'], fit['spurious_2pp_MeV']])-origin)/1000
    path = (XB2C/'zig-out/lib/libxb.so').resolve()
    lib = library(path)
    with TemporaryDirectory() as build, ThreadPoolExecutor(20) as pool, model(
            lib, archived('shallow'), contact=c, v0=fit['V0_MeV']/1000, panel_nodes=NODES) as (h, p):
        dll = bridge(path, build)
        grid = Grid(lib, dll, h, p, (-1., 0.))
        scan = SimpleNamespace(grid=grid, p=p)
        ok, excluded = tiles(lib, h, pool)
        print(f'{len(ok)} certified, {len(excluded)} excluded', flush=True)
        def prepare(tile):
            box, plan, cert = tile
            row = {'box': box, 'depth_MeV': 1000*cert.depth, 'windings': [], 'count': None}
            return row, Contour(lib, dll, h, plan, scan, c, energies)
        contours = list(pool.map(prepare, ok))
        count(contours, c, pool)
    rows = [row for row, _ in contours]
    resolved = [r for r in rows if r['count'] is not None]
    assert sum(area(r['box']) for r in rows+excluded) == area(BOX)
    result = {'sheet': SHEET, 'box_MeV': BOX, 'nodes_per_panel': NODES, 'C': c, 'V0_MeV': fit['V0_MeV'],
              'count_in_resolved': sum(r['count'] for r in resolved),
              'fraction_resolved': sum(area(r['box']) for r in resolved)/area(BOX),
              'rectangles': rows, 'excluded': excluded}
    (RESULTS/'sheet-iv-winding.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print('Empirical count:', result['count_in_resolved'], 'area fraction:', result['fraction_resolved'])
    for row in rows:
        if row['count'] != 0:
            print(row)


if __name__ == '__main__':
    main()

# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "scipy>=1.11", "matplotlib>=3.8"]
# ///
"""Baseline 2++ poles as the bare-continuum coupling g is scaled to zero, every other input fixed.

xb.h, xb_jhat: J^ = F^T G (1 + V^(OME) G)^(-1) F depends on neither g, C nor V0, and
    D~(E; g) = D~_OME(E) det(1 + v^ J^),   v^ = diag(g^2/(E - eps_n), C),
with D~_OME the determinant of the same model at g = C = 0. Multiplying the bare rows by g^2,
    D~(E; g) = C F(E; g),   F = D~_OME det M / prod_n (E - eps_n),
    M = diag(E - eps_n, 1/C) + diag(g^2, ..., g^2, 1) J^,
so exact J^ and D~_OME on real energy grids below the BB threshold give the physical-sheet poles at
every g. F is smooth in E (D~_OME cancels the poles of J^ where the OME alone binds); it is splined
between the exact grid values, near the BB threshold in kappa = sqrt(E_BB - E), in which it is
analytic. Along a level, P_n = dE/d eps_n (Feynman-Hellmann; algebraically the residue
normalisation of Xb.tex, Eq. (residue-normalisation)) = D~_OME cof_nn(M) / prod / dF/dE.

The pole that ends on the bare 3P level crosses the BB threshold as g decreases; from there to
g = 0 it is solved directly, with xb_refine on a certified S40 plan of (-,+,+).
Checks: at g_lat = (2/sqrt 3) sqrt 2 g_l, the value of g from the lattice coupling g_l (CONVENTIONS.md),
the roots reproduce the archived refined poles and P_n the archived residue weights; fresh xb_refine
solves of the full model at other g reproduce the spline roots.

The figure is drawn at slide size (10.6 x 5.25 in, text 10-12.5 pt) for the group-meeting deck.

Run from the repository root with libxb.so linked as described in baseline_compact.py:
    uv run --script code/xb2c/scripts/g_trajectories_2pp.py [libxb.so]
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import MaxNLocator
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
XB2C = HERE.parent
RESULTS = XB2C / "results"
sys.path.insert(0, str(HERE))
from baseline_compact import Certificate, Cplx, Info, Params, Rect, Root, Sheet, bind, call  # noqa: E402

CACHE = RESULTS / "g-scan-2pp.npz"
NODES = 16  # Gauss-Legendre nodes per 250 MeV panel: the rule of the archived search
G_MAX, N_G = 1.5, 301  # g grid on [0, G_MAX g_lat], g_lat on the grid
E_LO, TOP_GAP = -1.42, 1e-5  # GeV: floor of the real path, its gap below the BB threshold
VALIDATE = (0.25, 0.5, 0.75, 1.25)  # g / g_lat of the fresh xb_refine checks
# Provisional bars: a tenth of a keV in position, a tenth of a percentage point in weight, both far
# below what the plot resolves and below the 0.1 MeV pole target.
POS_TOL, WEIGHT_TOL = 1e-4, 1e-3  # MeV; absolute probability
DEEP_MEV = 9241.287547  # NOTEBOOK.md, Established, "Sixth baseline bound state"


def mev_to_e(m, m_star):
    return (np.asarray(m, float) - m_star) / 1000


def merge(*grids, min_gap=2e-6):
    """Sorted union of energy grids (GeV) without points closer than min_gap."""
    e = np.unique(np.round(np.concatenate(grids), 12))
    return e[np.concatenate([[True], np.diff(e) > min_gap])]


def windows(e_bb, m_star):
    """Energy grids (GeV) around each trajectory; True where the spline abscissa is kappa."""
    grid = lambda lo, hi, step: mev_to_e(np.arange(lo, hi + step / 2, step), m_star)
    kappa = np.linspace(np.sqrt(23.0), np.sqrt(2000 * TOP_GAP), 400)  # sqrt(MeV); top 2 TOP_GAP below E_BB
    return {
        "deep": (merge(grid(9234.0, 9252.0, 0.1)), False),
        "1P": (merge(grid(9889.0, 9897.0, 0.05)), False),
        "2P": (merge(grid(10248.0, 10263.0, 0.05)), False),
        "mol": (merge(grid(10514.0, 10526.0, 0.05)), False),
        "top": (merge(e_bb - kappa**2 / 1000, grid(10545.5, 10550.5, 0.02)), True),
    }


def create(lib, params):
    model = ct.c_void_p()
    call(lib.xb_model_create, ct.byref(params), ct.byref(model))
    return model


def with_params(params, **changes):
    return Params(**({name: getattr(params, name) for name, _ in Params._fields_} | changes))


def certify(lib, model, rect, sheet):
    size = ct.c_size_t()
    call(lib.xb_plan_size, model, ct.byref(size))
    plan, cert = ct.create_string_buffer(size.value), Certificate()
    call(lib.xb_certify, model, rect, sheet, 1, plan, ct.byref(cert))  # XB_PATH_S40
    if cert.failed:
        raise ValueError(f"plan not certified: condition C{cert.failed} on {sheet.pp, sheet.pv, sheet.vv}")
    return plan, cert


def scan(lib, params, energies, e_bb):
    """Exact J^ (real 5 x 5) and log D~_OME, its sign, at each energy on the real path."""
    full, ome = create(lib, params), create(lib, with_params(params, g=0.0, contact=0.0))
    try:
        rect, sheet = Rect(E_LO, e_bb - TOP_GAP, -1e-6, 1e-6), Sheet(1, 1, 1)
        plans = {}
        for name, model in (("full", full), ("ome", ome)):
            plan, cert = certify(lib, model, rect, sheet)
            if cert.depth != 0 or any(cert.node):
                raise ValueError("expected the node-free real path below the BB threshold")
            plans[name] = plan

        def chunk(es):
            wf, wo = ct.c_void_p(), ct.c_void_p()
            call(lib.xb_ws_create, full, ct.byref(wf))
            try:
                call(lib.xb_ws_create, ome, ct.byref(wo))
                try:
                    rows = []
                    for e in es:
                        j = np.empty((5, 5), np.complex128)
                        call(lib.xb_jhat, full, wf, plans["full"], Cplx(e, 0.0), j.size,
                             j.ctypes.data_as(ct.POINTER(Cplx)))
                        ld = Cplx()
                        call(lib.xb_det, ome, wo, plans["ome"], Cplx(e, 0.0), ct.byref(ld), 0, None)
                        scale = np.max(np.abs(j))
                        if np.max(np.abs(j.imag)) > 1e-12 * scale or np.max(np.abs(j - j.T)) > 1e-10 * scale:
                            raise ValueError(f"J^ not real symmetric at E={e}")
                        if abs(np.sin(ld.im)) > 1e-12:
                            raise ValueError(f"D~_OME not real at E={e}")
                        rows.append((0.5 * (j.real + j.real.T), ld.re, 1.0 if np.cos(ld.im) > 0 else -1.0))
                    return rows
                finally:
                    lib.xb_ws_destroy(wo)
            finally:
                lib.xb_ws_destroy(wf)

        workers = os.cpu_count() or 1
        with ThreadPoolExecutor(workers) as pool:
            rows = [r for part in pool.map(chunk, np.array_split(energies, 4 * workers)) for r in part]
    finally:
        lib.xb_model_destroy(full)
        lib.xb_model_destroy(ome)
    return np.array([r[0] for r in rows]), np.array([r[1] for r in rows]), np.array([r[2] for r in rows])


def secular(e, j, ld, sg, eps, inv_c, y):
    """F and D~_OME cof_nn(M) / prod_n (E - eps_n) on the grid for g^2 = y (common scale dropped)."""
    m = j.copy()
    m[:, :4, :] *= y
    idx = np.arange(4)
    m[:, idx, idx] += e[:, None] - eps
    m[:, 4, 4] += inv_c
    d = sg * np.exp(ld - ld.max()) / np.prod(e[:, None] - eps, axis=1)
    keep = [np.delete(np.arange(5), n) for n in range(4)]
    cof = np.stack([np.linalg.det(m[:, k][:, :, k]) for k in keep], axis=1)
    return d * np.linalg.det(m), d[:, None] * cof


class Window:
    """Spline roots of F(E; g) on one grid, with the bare weights P_n there."""

    def __init__(self, e, j, ld, sg, kappa, e_bb, eps, inv_c):
        x = np.sqrt(np.maximum(1000 * (e_bb - e), 0.0)) if kappa else 1000 * e
        order = np.argsort(x)
        self.x, self.e, self.j, self.ld, self.sg = x[order], e[order], j[order], ld[order], sg[order]
        self.kappa, self.e_bb, self.eps, self.inv_c = kappa, e_bb, eps, inv_c

    def x_to_e(self, x):
        return self.e_bb - x**2 / 1000 if self.kappa else x / 1000

    def dxde(self, x):
        return -500 / x if self.kappa else 1000.0

    def splines(self, g):
        f, h = secular(self.e, self.j, self.ld, self.sg, self.eps, self.inv_c, g * g)
        return CubicSpline(self.x, f), CubicSpline(self.x, h, axis=0), f

    def roots(self, g):
        """[(E in GeV, P_n)] ascending in E."""
        fs, hs, f = self.splines(g)
        out = []
        for a in np.nonzero(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]:
            x = brentq(fs, self.x[a], self.x[a + 1], xtol=1e-14, rtol=4 * np.finfo(float).eps)
            out.append((self.x_to_e(x), hs(x) / (fs(x, 1) * self.dxde(x))))
        return sorted(out, key=lambda r: r[0])


def refine(lib, params, g, rect, sheet, seed, bound=1e-12):
    """A fresh full-D~ zero of the model at coupling g on a certified S40 plan."""
    model = create(lib, with_params(params, g=g))
    try:
        plan, cert = certify(lib, model, rect, sheet)
        ws = ct.c_void_p()
        call(lib.xb_ws_create, model, ct.byref(ws))
        try:
            root = Root()
            call(lib.xb_refine, model, ws, plan, Cplx(seed.real, seed.imag), bound, ct.byref(root))
        finally:
            lib.xb_ws_destroy(ws)
    finally:
        lib.xb_model_destroy(model)
    return complex(root.energy.re, root.energy.im), bool(root.converged), root.residual, cert


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    lib = bind(parser.parse_args().library)
    lib.xb_det.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_void_p, Cplx, ct.POINTER(Cplx), ct.c_size_t,
                           ct.c_void_p]
    lib.xb_det.restype = ct.c_int32
    with (RESULTS / "baseline-2pp.jsonl").open() as f:
        lines = f.read().splitlines()
    head, summary = json.loads(lines[0]), json.loads(lines[-1])
    params = Params(**(head["params"] | {"mu_pv": float("nan"), "panel_nodes": NODES}))
    g_lat, m_star = params.g, 2000 * params.m_Bstar
    probe = create(lib, params)
    info = Info()
    call(lib.xb_model_info, probe, ct.byref(info))
    lib.xb_model_destroy(probe)
    eps = np.array([info.bare[i].energy for i in range(info.n_bare)])
    e_bb = info.threshold[0]
    grids = windows(e_bb, m_star)

    # Exact J^ and D~_OME on every grid, cached with the parameters they were computed for.
    key = json.dumps({name: getattr(params, name) for name, _ in Params._fields_}, sort_keys=True,
                     default=str)
    energies = np.concatenate([e for e, _ in grids.values()])
    cached = np.load(CACHE) if CACHE.exists() else None
    if cached is not None and str(cached["key"]) == key and np.array_equal(cached["energies"], energies):
        jgrid, lgrid, sgrid = cached["jhat"], cached["logdet"], cached["sign"]
    else:
        jgrid, lgrid, sgrid = scan(lib, params, energies, e_bb)
        np.savez_compressed(CACHE, key=key, energies=energies, jhat=jgrid, logdet=lgrid, sign=sgrid)
    split = np.cumsum([len(e) for e, _ in grids.values()])[:-1]
    wins = {
        name: Window(e, j, l, s, kappa, e_bb, eps, 1 / params.contact)
        for (name, (e, kappa)), j, l, s in zip(grids.items(), np.split(jgrid, split), np.split(lgrid, split),
                                                 np.split(sgrid, split))
    }

    # Physical-sheet trajectories: the k-th root of each window, in ascending energy.
    gs = np.linspace(0.0, G_MAX * g_lat, N_G)
    i_lat = int(np.argmin(np.abs(gs - g_lat)))
    gs[i_lat] = g_lat
    tracks = {}
    for name, w in wins.items():
        per_g = [w.roots(g) for g in gs]
        width = max(map(len, per_g))
        e_tr = np.full((N_G, width), np.nan)
        p_tr = np.full((N_G, width, 4), np.nan)
        for i, rs in enumerate(per_g):
            for k, (e, p) in enumerate(rs):
                e_tr[i, k], p_tr[i, k] = e, p
        tracks[name] = (e_tr, p_tr)

    failed = False

    def check(ok, text):
        nonlocal failed
        failed |= not ok
        print(f"{'PASS' if ok else 'FAIL'} {text}", flush=True)

    # Root counts: a level leaves the physical sheet only through the BB threshold.
    counts = {name: [int(np.sum(np.isfinite(e_tr[i]))) for i in range(N_G)] for name, (e_tr, _) in tracks.items()}
    for name in ("deep", "1P", "2P", "mol"):
        check(set(counts[name]) == {1}, f"{name}: one root at every g in its window")
    top = np.array(counts["top"])
    crossing = int(np.argmax(top == 2))
    check(np.all(top[:crossing] == 1) and np.all(top[crossing:] == 2),
          f"top: one root below g = {gs[crossing]:.3f} GeV, two above")

    # At g_lat: the archived refined poles (same 16-node rule) and residue weights.
    archived = sorted(p["E"][0] for p in summary["poles"] if p["sheet"] == "(+,+,+)")
    at_lat = sorted([tracks[n][0][i_lat, 0] for n in ("1P", "2P", "mol")] + list(tracks["top"][0][i_lat, :2]))
    for e_spline, e_arch in zip(at_lat, archived):
        check(abs(e_spline - e_arch) * 1e3 <= POS_TOL,
              f"g_lat: spline root {m_star + 1e3 * e_spline:.6f} MeV vs archived {m_star + 1e3 * e_arch:.6f} MeV "
              f"(|dE| = {abs(e_spline - e_arch) * 1e3:.1e} MeV)")
    deep_lat = m_star + 1e3 * tracks["deep"][0][i_lat, 0]
    print(f"INFO g_lat: deep root {deep_lat:.6f} MeV, recorded {DEEP_MEV:.6f} MeV")
    weights = sorted(json.loads((RESULTS / "baseline-2pp-compact.json").read_text()), key=lambda r: r["mass_MeV"])
    p_lat = sorted([(tracks[n][0][i_lat, 0], tracks[n][1][i_lat, 0]) for n in ("1P", "2P", "mol")]
                   + [(tracks["top"][0][i_lat, k], tracks["top"][1][i_lat, k]) for k in range(2)], key=lambda r: r[0])
    for (e, p), rec in zip(p_lat, weights):
        dev = np.max(np.abs(p - np.array(rec["bare_weights"])))
        check(dev <= WEIGHT_TOL, f"g_lat: P_n = dE/d eps_n at {rec['mass_MeV']:.2f} MeV, sum {p.sum():.6f} vs "
                                 f"residue {rec['compact_weight']:.6f} (max |dP_n| = {dev:.1e})")
    # The slope at g_lat against the identity dE/d ln g^2 = sum_n P_n (E - eps_n) with the residue weights.
    step = 1e-4
    shifted = [sorted(r[0] for name in ("1P", "2P", "mol", "top") for r in wins[name].roots(g_lat * (1 + s)))
               for s in (-step, step)]
    for e_minus, e_plus, (e, _), rec in zip(*shifted, p_lat, weights):
        slope = 1e3 * (e_plus - e_minus) / (np.log1p(step) - np.log1p(-step)) / 2  # MeV per unit ln g^2
        expect = 1e3 * float(np.dot(rec["bare_weights"], e - eps))
        check(abs(slope - expect) <= 10 * POS_TOL,
              f"g_lat: dE/d ln g^2 at {rec['mass_MeV']:.2f} MeV = {slope:.6f} MeV vs sum_n P_n (E - eps_n) = "
              f"{expect:.6f} MeV")

    # Fresh full-D~ solves of the model at other g reproduce the spline roots.
    rect, phys = Rect(E_LO, e_bb - TOP_GAP, -1e-6, 1e-6), Sheet(1, 1, 1)
    jobs = []
    for r in VALIDATE:
        i = int(np.argmin(np.abs(gs - r * g_lat)))
        for name, (e_tr, _) in tracks.items():
            for k in np.nonzero(np.isfinite(e_tr[i]))[0]:
                jobs.append((gs[i], name, k, e_tr[i, k]))
    with ThreadPoolExecutor(os.cpu_count() or 1) as pool:
        results = list(pool.map(lambda job: refine(lib, params, job[0], rect, phys, complex(job[3], 0.0)), jobs))
    worst = 0.0
    for (g, name, k, e), (root, ok, residual, _) in zip(jobs, results):
        dev = abs(root.real - e) * 1e3
        worst = max(worst, dev)
        check(ok and dev <= POS_TOL and abs(root.imag) * 1e3 <= POS_TOL,
              f"g = {g * 1e3:.2f} MeV, {name}[{k}]: xb_refine {m_star + 1e3 * root.real:.6f} MeV "
              f"(|dE| = {dev:.1e} MeV, residual {residual:.1e})")

    # g_c, where the upper top-window root reaches the BB threshold (kappa = 0).
    w = wins["top"]
    f0 = lambda g: w.splines(g)[0](0.0)
    lo = crossing
    while lo > 0 and np.sign(f0(gs[lo - 1])) == np.sign(f0(gs[crossing])):
        lo -= 1
    g_c = brentq(f0, gs[lo - 1], gs[lo], xtol=1e-12)
    print(f"INFO the bare-3P pole reaches the BB threshold at g_c = {g_c * 1e3:.4f} MeV = {g_c / g_lat:.4f} g_lat")

    # Below g_c that pole is a resonance on (-,+,+), solved directly; at g = 0 it is the bare level.
    upper = Rect(e_bb + 2e-5, eps[2] + 5e-4, -2e-3, 0.0)
    ratios = np.array([0.98, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05])
    seeds = [complex(eps[2] + (e_bb - eps[2]) * r**2, -1e-7) for r in ratios]
    with ThreadPoolExecutor(len(ratios)) as pool:
        res = list(pool.map(lambda a: refine(lib, params, a[0], upper, Sheet(-1, 1, 1), a[1]),
                            zip(ratios * g_c, seeds)))
    resonance = []
    for r, (root, ok, residual, cert) in zip(ratios, res):
        check(ok and root.imag <= 0 and root.real > e_bb,
              f"(-,+,+), g = {r:.2f} g_c: M = {m_star + 1e3 * root.real:.6f} MeV, "
              f"Gamma = {-2e3 * root.imag:.3e} MeV (residual {residual:.1e}, {cert.n_path} path nodes, "
              f"nodes {list(cert.node)}, depth {cert.depth * 1e3:.2f} MeV)")
        resonance.append((r * g_c, root))
    # Independent physics check: a D-wave threshold gives Gamma = c g^2 k^5 as k -> 0 (k the BB momentum).
    near = [(g, z) for g, z in resonance[:3]]
    k = np.array([np.sqrt(2 * (500 * params.m_B) * 1e3 * (z.real - e_bb)) for _, z in near])  # MeV
    rate = np.array([-2e3 * z.imag / (1e3 * g) ** 2 for g, z in near])
    power = np.polyfit(np.log(k), np.log(rate), 1)[0]
    check(abs(power - 5) <= 0.2, f"(-,+,+): Gamma / g^2 ~ k^{power:.3f} over the three solves nearest the BB "
                                 f"threshold (D wave: 5)")
    resonance.append((0.0, complex(eps[2], 0.0)))

    # The pair near 10548 MeV: minimum separation and character exchange.
    e_top = tracks["top"][0]
    both = np.isfinite(e_top[:, 1])
    gap = (e_top[:, 1] - e_top[:, 0]) * 1e3
    i_min = np.nanargmin(np.where(both, gap, np.nan))
    pbb = tracks["top"][1].sum(axis=2)
    print(f"INFO top pair: gap {gap[i_lat]:.4f} MeV at g_lat; minimum {gap[i_min]:.4f} MeV at "
          f"g = {gs[i_min] * 1e3:.3f} MeV = {gs[i_min] / g_lat:.4f} g_lat, P_bb = "
          f"({pbb[i_min, 0]:.3f}, {pbb[i_min, 1]:.3f})")
    for name, (e_tr, p_tr) in tracks.items():
        for k in range(e_tr.shape[1]):
            ok = np.isfinite(e_tr[:, k])
            i0 = int(np.argmax(ok))
            print(f"INFO {name}[{k}]: g = {gs[i0] * 1e3:.2f} MeV -> {m_star + 1e3 * e_tr[i0, k]:.4f} MeV "
                  f"(P_bb {p_tr[i0, k].sum():.4f}); g_lat -> {m_star + 1e3 * e_tr[i_lat, k]:.4f} MeV "
                  f"(P_bb {p_tr[i_lat, k].sum():.4f}); {G_MAX} g_lat -> {m_star + 1e3 * e_tr[-1, k]:.4f} MeV "
                  f"(P_bb {p_tr[-1, k].sum():.4f})")

    out = {
        "params": head["params"] | {"panel_nodes": NODES},
        "g_lat_MeV": 1e3 * g_lat, "g_c_MeV": 1e3 * g_c, "bare_MeV": list(m_star + 1e3 * eps),
        "threshold_BB_MeV": m_star + 1e3 * e_bb,
        "physical": {
            f"{name}[{k}]": {"g_MeV": list(1e3 * gs[np.isfinite(e_tr[:, k])]),
                             "M_MeV": list(m_star + 1e3 * e_tr[np.isfinite(e_tr[:, k]), k]),
                             "P_n": p_tr[np.isfinite(e_tr[:, k]), k].tolist()}
            for name, (e_tr, p_tr) in tracks.items() for k in range(e_tr.shape[1])
        },
        "resonance_ppm": [{"g_MeV": 1e3 * g, "M_MeV": m_star + 1e3 * z.real, "Gamma_MeV": -2e3 * z.imag}
                          for g, z in resonance],
    }
    (RESULTS / "g-trajectories-2pp.json").write_text(json.dumps(out, indent=1))
    plot(gs, g_lat, g_c, tracks, resonance, eps, e_bb, m_star, archived + [(DEEP_MEV - m_star) / 1e3],
         (gs[i_min], e_top[i_min]))
    print(f"{'FAIL' if failed else 'PASS'} all checks; worst xb_refine deviation {worst:.1e} MeV")
    return int(failed)


def colored(ax, g, m, p, norm, **kw):
    pts = np.column_stack([g, m])[:, None, :]
    lc = LineCollection(np.concatenate([pts[:-1], pts[1:]], axis=1), cmap="viridis", norm=norm, **kw)
    lc.set_array(0.5 * (p[:-1] + p[1:]))
    ax.add_collection(lc)
    return lc


def plot(gs, g_lat, g_c, tracks, resonance, eps, e_bb, m_star, poles, closest, out=RESULTS):
    plt.rcParams.update({
        "font.family": "Liberation Sans", "mathtext.fontset": "cm", "pdf.fonttype": 42, "font.size": 11,
        "axes.titlesize": 12.5, "axes.labelsize": 12, "xtick.labelsize": 11, "ytick.labelsize": 11,
        "legend.fontsize": 10, "legend.title_fontsize": 10,
    })
    to_m = lambda e: m_star + 1e3 * np.asarray(e)
    x, gl, gc = 1e3 * gs, 1e3 * g_lat, 1e3 * g_c
    norm = Normalize(0, 1)
    fig = plt.figure(figsize=(10.6, 5.25))
    outer = GridSpec(1, 2, figure=fig, width_ratios=[1.2, 1.15], wspace=0.24, left=0.085, right=0.985,
                     top=0.94, bottom=0.15)
    lgrid = outer[0].subgridspec(4, 1, height_ratios=[2.4, 1, 1, 1], hspace=0.12)
    rgrid = outer[1].subgridspec(2, 1, height_ratios=[1.6, 1], hspace=0.38)
    ztop = rgrid[0].subgridspec(1, 2, width_ratios=[1, 0.035], wspace=0.04)
    wbot = rgrid[1].subgridspec(1, 2, width_ratios=[1, 0.78], wspace=0.04)
    left = [fig.add_subplot(lgrid[0])]
    left += [fig.add_subplot(lgrid[i], sharex=left[0]) for i in (1, 2, 3)]
    zoom, cax = fig.add_subplot(ztop[0]), fig.add_subplot(ztop[1])
    weight, key = fig.add_subplot(wbot[0]), fig.add_subplot(wbot[1])
    key.axis("off")

    def frame(ax, lo, hi):
        ax.axvspan(gl, x[-1], color="0.93", zorder=0)
        ax.axvline(gl, color="k", ls="-.", lw=0.8)
        for m in to_m(poles):
            if lo < m < hi:
                ax.plot(gl, m, "o", mfc="none", mec="k", ms=5, zorder=5)
        for m in to_m(eps):
            if lo < m < hi:
                ax.plot(0, m, "s", mfc="none", mec="C3", ms=6, clip_on=False, zorder=5)

    def draw(ax, keys, lw):
        for name in keys:
            e_tr, p_tr = tracks[name]
            for k in range(e_tr.shape[1]):
                ok = np.isfinite(e_tr[:, k])
                lc = colored(ax, x[ok], to_m(e_tr[ok, k]), p_tr[ok, k].sum(axis=1), norm, linewidth=lw)
        return lc

    # overview: every bound state on a broken mass axis
    ranges = [(10514, 10569), (10247, 10267), (9888, 9899), (9233, 9253)]
    names = [["mol", "top"], ["2P"], ["1P"], ["deep"]]
    for i, (ax, (lo, hi), keys) in enumerate(zip(left, ranges, names)):
        lc = draw(ax, keys, 1.8)
        ax.set_ylim(lo, hi)
        frame(ax, lo, hi)
        ax.tick_params(labelbottom=False)
        if i > 0:
            ax.yaxis.set_major_locator(MaxNLocator(3))
    left[-1].tick_params(labelbottom=True)
    left[-1].set_xlabel(r"bare–continuum coupling $g$ (MeV)")
    left[0].set_xlim(0, x[-1])
    fig.supylabel("Mass (MeV)", x=0.012, fontsize=12)
    rg = np.array([1e3 * g for g, _ in resonance] + [gc])
    rm = np.array([to_m(z.real) for _, z in resonance] + [to_m(e_bb)])
    order = np.argsort(rg)
    widest = max(-2e3 * z.imag for _, z in resonance)  # MeV
    exponent = int(np.floor(np.log10(widest)))
    left[0].plot(rg[order], rm[order], color="C1", ls="--", lw=1.6,
                 label=rf"on $(-,+,+)$, $\Gamma\leq{widest / 10**exponent:.1f}\times10^{{{exponent}}}$ MeV: Re $M$")
    left[0].axhline(to_m(e_bb), color="C3", ls=":", lw=1)
    left[0].text(x[-1] * 0.99, to_m(e_bb) - 2.0, r"$B\bar B$ threshold", ha="right", va="top", color="C3",
                 fontsize=10)
    left[0].legend(loc="center left", bbox_to_anchor=(0.0, 0.3), frameon=False)
    left[0].set_title(r"Baseline $2^{++}$ bound states; $C$, $V_0$, $\Lambda$, $N$ fixed")
    at_zero = {name: to_m(tracks[name][0][0, 0]) for name in ("deep", "mol", "top")}
    notes = [(left[0], to_m(eps[2]), "bare 3P"), (left[0], at_zero["top"], f"{at_zero['top']:.2f} at $g=0$"),
             (left[0], at_zero["mol"], f"{at_zero['mol']:.2f} at $g=0$"), (left[1], to_m(eps[1]), "bare 2P"),
             (left[2], to_m(eps[0]), "bare 1P"), (left[3], at_zero["deep"], f"{at_zero['deep']:.2f} at $g=0$")]
    for ax, m, text in notes:
        ax.annotate(text, (0, m), xytext=(7, 2), textcoords="offset points", fontsize=10.5, va="bottom")
    # zoom on the closest approach of the pair
    g_min, (e_lo, e_hi) = closest
    draw(zoom, ["top"], 2.2)
    zoom.set_xlim(40, 76)
    zoom.set_ylim(10545.6, 10550.0)
    frame(zoom, 10545.6, 10550.0)
    zoom.annotate("", (1e3 * g_min, to_m(e_hi)), (1e3 * g_min, to_m(e_lo)),
                  arrowprops=dict(arrowstyle="<->", color="C3", lw=1.2, shrinkA=0, shrinkB=0))
    zoom.text(1e3 * g_min + 0.8, to_m(e_hi) + 0.25,
              f"closest approach {1e3 * (e_hi - e_lo):.2f} MeV\nat $g$ = {g_min / g_lat:.3f} $g_{{\\rm lat}}$",
              color="C3", fontsize=10.5, va="bottom")
    zoom.set_title("Zoom on the pair near 10548 MeV")
    zoom.set_xlabel(r"$g$ (MeV)", labelpad=1)
    zoom.set_ylabel("Mass (MeV)")
    # bare-state content along the way
    e_tr, p_tr = tracks["top"]
    for k, label in ((1, "pair, upper $\\to$ bare 3P"), (0, f"pair, lower $\\to$ {at_zero['top']:.2f}")):
        ok = np.isfinite(e_tr[:, k])
        weight.plot(x[ok], p_tr[ok, k].sum(axis=1), lw=1.8, color=f"C{k}", label=label)
    for name, label, color in (("mol", f"$\\to$ {at_zero['mol']:.2f}", "C2"), ("1P", "$\\to$ bare 1P", "C4"),
                               ("2P", "$\\to$ bare 2P", "C6"), ("deep", f"$\\to$ {at_zero['deep']:.2f}", "C7")):
        weight.plot(x, tracks[name][1][:, 0].sum(axis=1), lw=1.1, color=color, label=label)
    weight.axvline(gc, color="C3", ls=":", lw=1)
    weight.text(gc + 2.5, 0.5, r"reaches $B\bar B$", color="C3", fontsize=10, rotation=90, va="center")
    weight.set_xlim(0, x[-1])
    weight.set_ylim(-0.02, 1.02)
    weight.axvspan(gl, x[-1], color="0.93", zorder=0)
    weight.axvline(gl, color="k", ls="-.", lw=0.8)
    weight.set_xlabel(r"$g$ (MeV)")
    weight.set_ylabel(r"$\mathcal{P}_{\bar bb}$")
    key.legend(*weight.get_legend_handles_labels(), loc="center left", frameon=False, handlelength=1.5,
               title="level $\\to$ its $g=0$ end")
    fig.colorbar(lc, cax=cax).set_label(r"$\mathcal{P}_{\bar bb}$ (line colour)")
    fig.text(0.012, 0.012, rf"squares: bare levels; circles: poles at $g_{{\rm lat}}={gl:.2f}$ MeV (dash-dot); "
             r"shaded: $g>g_{\rm lat}$", fontsize=10.5)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"g-trajectories-2pp.{ext}", dpi=200, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())

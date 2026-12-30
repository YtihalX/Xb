# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Bound-only baseline 2++ hyperfine scan at g=0 (notes/08-baseline-molecular-pole-spec.tex).

Run: uv run --script checks/baseline_2pp_hyperfine.py [libxb.so]
The real, symmetric momentum pencil uses the full OME plus S-wave contact,
not the contact-only secular equation or the decoupled bare levels. Follow
one isolated eigenvalue through zero, testing the two-meson wave overlap.
At degeneracy re-solve in the Wigner-recouped HQSS blocks. Use xb_det on
doubled nodes to check the particle-basis roots independently of the pencil.
"""

import argparse
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_2pp_projection import (
    CLOSED, POS_TOL, RESULTS, XB2C, Certificate, Cplx, Grid, Info, Params, Rect,
    bind, bridge, call, check, model,
)
from hqss_2pp import HEAVY_2PP, PARTICLE_2PP, PHASE_2PP, TOLERANCE, rotation
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.linalg.blas import dger
from scipy.optimize import brentq

STEM = RESULTS / "baseline-2pp-hyperfine"
X_STEP = 1 / 8
X_TOL = 1 / 16384
ROOT_TOL = 2e-12  # GeV
MIN_OVERLAP = 0.995  # normalized radial vectors, not residue probabilities
MIN_GAP = 1e-7  # spectral isolation in the free-propagator-scaled matrix
BLOCKS = {(1, 1): (0, 1), (1, 2): (2,), (1, 3): (3, 4), (0, 2): (5,)}


class Pencil:
    def __init__(self, grid):
        self.grid = grid
        self.free = grid.free.real
        self.contact_source = np.ascontiguousarray(grid.columns[:, -1])

    def matrix(self, e):
        # D is positive on the bound side. At the threshold the q>0 nodes
        # also have D>0 and sqrt(w) q / sqrt(D) has a finite q=0 limit.
        a = dger(self.grid.contact, self.contact_source, self.contact_source,
                 a=self.grid.matrix(e), overwrite_a=True)
        scale = 1 / np.sqrt(self.free - e)
        a *= scale[:, None]
        a *= scale[None, :]
        return a

    def mode(self, e, index):
        lo, hi = max(0, index - 1), index + 1
        v, u = eigh(self.matrix(e), subset_by_index=(lo, hi), overwrite_a=True, check_finite=False)
        i = index - lo
        # Undo D^(-1/2) scaling of the matrix to compare radial wave functions.
        wave = u[:, i] / np.sqrt(self.free - e)
        wave /= np.linalg.norm(wave)
        return v[i], wave, np.min(abs(v[i] - np.delete(v, i)))


def masses(params, x):
    mbar = (params.m_B + 3 * params.m_Bstar) / 4
    dm = x * (params.m_Bstar - params.m_B)
    return dict(m_B=mbar - 3 * dm / 4, m_Bstar=mbar + dm / 4, g=0.0)


@dataclass
class Point:
    x: float
    e: float
    bb: float
    origin: float
    thresholds: tuple
    wave: np.ndarray
    gap: float
    overlap: float | None

    @property
    def offset(self):
        return self.e - self.bb

    def record(self):
        return {"x_hf": self.x, "M_MeV": 1e3 * (self.origin + self.e), "E_from_VV_MeV": 1e3 * self.e,
                "E_from_BB_MeV": 1e3 * self.offset, "thresholds_MeV": [1e3 * t for t in self.thresholds],
                "radial_overlap_with_previous": self.overlap, "scaled_eigenvalue_gap": self.gap}


def correct(pencil, index, guess, radius, previous, x, origin):
    bb = pencil.grid.bb
    hi = min(guess + radius, bb)
    lo = min(guess - radius, hi - radius)
    cache = {}

    def mode(e):
        if e not in cache:
            cache[e] = pencil.mode(e, index)
        return cache[e]

    high, limit_wave, gap = mode(hi)
    low = mode(lo)[0]
    # A positive threshold eigenvalue indicates a candidate crossing, provided
    # the same direction is still isolated. The sign is checked on both x edges.
    if previous is not None and hi == bb and high >= 0 and low > 0:
        if gap > MIN_GAP and abs(limit_wave @ previous.wave) >= MIN_OVERLAP:
            return None, float(high)
    if not (low > 0 > high):
        return None, None
    e = brentq(lambda z: mode(z)[0], lo, hi, xtol=ROOT_TOL)
    residual, wave, gap = mode(e)
    overlap = None if previous is None else abs(wave @ previous.wave)
    if abs(residual) > 1e-8 or gap <= MIN_GAP or (overlap is not None and overlap < MIN_OVERLAP):
        return None, None
    return Point(x, e, bb, origin, tuple(origin + d for d in pencil.grid.info.threshold), wave, gap, overlap), None


def trajectory(lib, dll, params, anchor):
    with model(lib, params, **masses(params, 1.0)) as (handle, p):
        pencil = Pencil(Grid(lib, dll, handle, p, (-0.24, 0.0)))
        origin = 2 * p.m_Bstar
        seed = anchor / 1e3 - origin
        spectrum = eigvalsh(pencil.matrix(seed), subset_by_index=(0, 5), overwrite_a=True, check_finite=False)
        index = int(np.argmin(abs(spectrum)))
        first, _ = correct(pencil, index, seed, 0.0002, None, 1.0, origin)
        error = np.inf if first is None else abs(1e3 * (first.e + origin) - anchor)
        check(error < POS_TOL, f"physical g=0 anchor {anchor:.8f} MeV reproduced: |dM|={error:.3g} MeV")

    points, step = [first], X_STEP
    crossing = None
    while points[-1].x > 0:
        a = points[-1]
        x = max(0.0, a.x - step)
        dx = a.x - x
        predicted = a.offset
        if len(points) > 1:
            b = points[-2]
            predicted += (a.offset - b.offset) * dx / (b.x - a.x)
        with model(lib, params, **masses(params, x)) as (handle, p):
            pencil = Pencil(Grid(lib, dll, handle, p, (-0.24, 0.0)))
            point, at_threshold = correct(pencil, index, pencil.grid.bb + predicted,
                                          0.001 + 0.092 * dx, a, x, 2 * p.m_Bstar)
        if point is not None:
            points.append(point)
            step = min(X_STEP, 2 * dx)
            print(f"INFO x_hf={x:.7f}: M={1e3*(point.e + point.origin):.7f}, "
                  f"M-2m_B={1e3*point.offset:+.7f} MeV, overlap={point.overlap:.8f}", flush=True)
        elif dx <= X_TOL:
            if at_threshold is not None:
                with model(lib, params, **masses(params, a.x)) as (handle, p):
                    pencil = Pencil(Grid(lib, dll, handle, p, (-0.24, 0.0)))
                    bound_sign, wave, gap = pencil.mode(pencil.grid.bb, index)
                if bound_sign < 0 < at_threshold and gap > MIN_GAP and abs(wave @ a.wave) >= MIN_OVERLAP:
                    crossing = (x, a.x)
            break
        else:
            step = dx / 2
    return points, index, crossing


def determinant_check(lib, params, point, sector=2):
    """Fresh full D~ (divide out the bare factors at g=0), not a pencil eigensolve."""
    inputs = masses(params, point.x)
    if sector == 1:
        inputs["mu_pv"] = inputs["m_B"] / 2  # only used at exact degeneracy
    with model(lib, params, **inputs, sector=sector, panel_nodes=2 * params.panel_nodes) as (handle, p):
        info, size, cert = Info(), ct.c_size_t(), Certificate()
        call(lib.xb_model_info, handle, ct.byref(info))
        bare = np.array([b.energy for b in info.bare[:p.n_bare]])
        anchor = point.e  # same energy origin for the two sectors at x=0
        h = min(POS_TOL / 1e3, -point.offset / 3)
        lo, hi = anchor - h, anchor + h
        call(lib.xb_plan_size, handle, ct.byref(size))
        plan, ws = ct.create_string_buffer(size.value), ct.c_void_p()
        call(lib.xb_certify, handle, Rect(lo, hi, -1e-8, 1e-8), CLOSED, 1, plan, ct.byref(cert))
        check(cert.failed == 0 and not any(cert.node) and cert.depth == 0,
              f"doubled-grid real path certified for {sector}++ at x_hf={point.x:g}")
        call(lib.xb_ws_create, handle, ct.byref(ws))
        try:
            def logdet(e):
                ld = Cplx()
                call(lib.xb_det, handle, ws, plan, Cplx(e, 0), ct.byref(ld), 0, None)
                factors = e - bare
                sign = np.copysign(1.0, np.cos(ld.im)) * np.prod(np.sign(factors))
                return sign, ld.re - np.log(abs(factors)).sum()

            sl, ll = logdet(lo)
            sr, lr = logdet(hi)
            check(sl * sr < 0, f"full {sector}++ determinant brackets at x_hf={point.x:g} within {1e3*h:.3g} MeV")
            scale = max(ll, lr)

            def f(e):
                sign, measure = logdet(e)
                return sign * np.exp(measure - scale)

            root = brentq(f, lo, hi, xtol=ROOT_TOL)
        finally:
            lib.xb_ws_destroy(ws)
    return {"sector": sector, "x_hf": point.x, "panel_nodes": p.panel_nodes,
            "E_from_VV_MeV": 1e3 * root, "dE_MeV": 1e3 * (root - point.e)}


def rotate_matrix(a, u):
    n = a.shape[0] // 6
    return np.einsum("ai,piqj,bj->paqb", u, a.reshape(n, 6, n, 6), u, optimize=True).reshape(n * len(u), -1)


def hqss_endpoint(lib, dll, params, points):
    # Wigner-rotation canonical order: VV(S,D,D,G), PV(D), PP(D). The C
    # radial basis is PP, PV, VV(S,D,D,G), with the same channel phases.
    u = np.array(rotation(2, PARTICLE_2PP, HEAVY_2PP, PHASE_2PP), dtype=float)[:, [5, 4, 0, 1, 2, 3]]
    last = points[-1]
    with model(lib, params, **masses(params, 0.0)) as (handle, p):
        pencil = Pencil(Grid(lib, dll, handle, p, (-0.24, 0.0)))
        check(pencil.grid.bb == 0 and np.all(np.array(pencil.grid.info.threshold) == 0),
              f"strict HQSS: three degenerate thresholds at {2e3*p.m_B:.6f} MeV")
        keys = [(h, j) for h, _, j, _ in HEAVY_2PP]
        forbidden = np.array([[a != b for b in keys] for a in keys])
        probe = last.e if last.x == 0 else max(a.offset for a in points) / 2
        a = rotate_matrix(pencil.matrix(probe), u).reshape(-1, 6, len(pencil.grid.q), 6)
        matrix_scale = np.max(abs(a))
        off = max(np.max(abs(a[:, i, :, j])) for i, j in zip(*np.nonzero(forbidden))) / matrix_scale
        check(off <= TOLERANCE, f"recoupled HQSS matrix is block diagonal: max relative off-block entry={off:.3g}")
        del a

        def block(e, key):
            return rotate_matrix(pencil.matrix(e), u[list(BLOCKS[key])])

        if last.x == 0:
            wave = last.wave.reshape(-1, 6) @ u.T
            norms = {key: np.linalg.norm(wave[:, cols]) for key, cols in BLOCKS.items()}
            key = max(norms, key=norms.get)
            leakage = np.linalg.norm([w for label, w in norms.items() if label != key])
            check(leakage < 1e-6, f"endpoint wave lies in (s_H,j_l)={key}: off-block norm={leakage:.3g}")
            e0 = last.e
            v = eigvalsh(block(e0, key), subset_by_index=(0, 5), overwrite_a=True, check_finite=False)
            i = int(np.argmin(abs(v)))
            h = min(0.001, -e0 / 2)

            def eigenvalue(e):
                return eigvalsh(block(e, key), subset_by_index=(i, i), overwrite_a=True, check_finite=False)[0]

            e = brentq(eigenvalue, e0 - h, e0 + h, xtol=ROOT_TOL)
            err = 1e3 * abs(e - e0)
            check(err < POS_TOL, f"separate HQSS block {key} root: E={1e3*e:.8f} MeV, |dE|={err:.3g} MeV")
            return {"connected": True, "s_H": key[0], "j_l": key[1], "E_MeV": 1e3 * e,
                    "dE_MeV": 1e3 * (e - e0), "relative_off_block_matrix": off, "off_block_wave_norm": leakage}

        # A bound branch that stopped earlier is not identified with any of these
        # candidates. Count negative modes by block to detect multiple sign
        # changes rather than using the sign of the entire determinant alone.
        floor = min(a.offset for a in points)
        energies = np.linspace(floor, 0.0, 1 + int(np.ceil(-floor / 0.0005)))
        rows = []
        for e in energies:
            a = pencil.matrix(e)
            rows.append({key: len(eigvalsh(rotate_matrix(a, u[list(cols)]), subset_by_value=(-np.inf, 0),
                                          overwrite_a=True, check_finite=False)) for key, cols in BLOCKS.items()})
        roots = []
        for a, b, left, right in zip(energies, energies[1:], rows, rows[1:]):
            for key in BLOCKS:
                for i in range(min(left[key], right[key]), max(left[key], right[key])):
                    def mode(e):
                        return eigvalsh(block(e, key), subset_by_index=(i, i), overwrite_a=True, check_finite=False)[0]

                    e = brentq(mode, a, b, xtol=ROOT_TOL)
                    roots.append({"s_H": key[0], "j_l": key[1], "E_MeV": 1e3 * e, "strictly_bound": bool(e < 0)})
        print(f"INFO standalone HQSS search in [{1e3*floor:.6f},0] MeV: {roots}", flush=True)
        return {"connected": False, "search_window_MeV": [1e3 * floor, 0], "roots": roots,
                "relative_off_block_matrix": off}


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    points = data["points"]
    x = [p["x_hf"] for p in points]
    y = [p["E_from_BB_MeV"] for p in points]
    fig, ax = plt.subplots(figsize=(7.6, 4.6), layout="constrained")
    xx = np.array([0.0, 1.0])
    dm = data["physical_splitting_MeV"]
    ax.axhline(0, color="0.4", lw=1, ls=":", label=r"$B\bar B$")
    ax.plot(xx, dm * xx, color="0.5", lw=1, ls="--", label=r"$B\bar B^*$")
    ax.plot(xx, 2 * dm * xx, color="0.5", lw=1, ls="-.", label=r"$B^*\bar B^*$")
    ax.plot(x, y, "o-", color="#13688c", lw=1.7, ms=3.5, label=r"Tracked $2^{++}$ pole")
    if data["status"] == "bound_at_HQSS":
        h, j = (data["hqss"][k] for k in ("s_H", "j_l"))
        ax.annotate(rf"$(s_H,j_\ell)=({h},{j})$", (x[-1], y[-1]), (9, 19), textcoords="offset points",
                    color="#13688c", ha="left", va="bottom")
    elif data["crossing_x_hf"] is not None:
        ax.plot(np.mean(data["crossing_x_hf"]), 0, "x", color="#13688c", label="Threshold crossing")
    ax.set(xlim=(-0.025, 1.025), xlabel=r"Hyperfine splitting $x_{\rm hf}=\Delta m/\Delta m_{\rm phys}$",
           ylabel=r"Mass relative to moving $B\bar B$ threshold (MeV)",
           title=r"Baseline $2^{++}$ at $g=0$: physical splitting to strict HQSS")
    ax.legend(loc="upper left", frameon=False, ncols=2)
    ax.grid(axis="y", alpha=0.15)
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--plot-only", action="store_true", help="render the saved earlier scan without solving it again")
    args = parser.parse_args()
    output = STEM.with_suffix(".json")
    if args.plot_only:
        plot(json.loads(output.read_text()))
        return
    library = args.library.resolve()
    lib = bind(library)
    lib.xb_det.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_void_p, Cplx, ct.POINTER(Cplx), ct.c_size_t, ct.c_void_p]
    lib.xb_det.restype = ct.c_int32
    baseline = json.loads((RESULTS / "g-trajectories-2pp.json").read_text())
    params = Params(**(baseline["params"] | {"mu_pv": float("nan")}))
    anchor = baseline["physical"]["top[0]"]["M_MeV"][0]
    with TemporaryDirectory() as build:
        dll = bridge(library, build)
        points, index, crossing = trajectory(lib, dll, params, anchor)
        last = points[-1]
        check(len(points) > 1 and all(p.offset < 0 for p in points), "all accepted points strictly below BB on the physical sheet")
        if crossing is not None:
            signs = []
            for x in crossing:
                with model(lib, params, **masses(params, x), panel_nodes=2 * params.panel_nodes) as (handle, p):
                    pencil = Pencil(Grid(lib, dll, handle, p, (-0.24, 0.0)))
                    signs.append(pencil.mode(pencil.grid.bb, index)[0])
            check(signs[0] > 0 > signs[1], f"BB threshold sign bracket on doubled nodes: [{crossing[0]:.7f},{crossing[1]:.7f}]")
        hqss = hqss_endpoint(lib, dll, params, points)
        middle = min(points, key=lambda p: abs(p.x - 0.5))
        probes = [points[i] for i in sorted({0, points.index(middle), len(points) - 1})]
        jobs = [(p, 2) for p in probes]
        if hqss["connected"] and hqss["j_l"] == 1:
            jobs.append((last, 1))
        with ThreadPoolExecutor(min(3, len(jobs))) as pool:
            fine = list(pool.map(lambda job: determinant_check(lib, params, *job), jobs))
    check(True, f"separate full determinants: largest |dE|={max(abs(p['dE_MeV']) for p in fine):.3g} MeV; "
          f"smallest consecutive radial overlap={min(p.overlap for p in points[1:]):.8f}")
    status = "bound_at_HQSS" if last.x == 0 else "reaches_BB" if crossing is not None else "unresolved"
    data = {"status": status, "g_MeV": 0.0, "cutoff_GeV": params.cutoff, "C_GeV^-2": params.contact,
            "physical_splitting_MeV": 1e3 * (params.m_Bstar - params.m_B), "panel_nodes": params.panel_nodes,
            "panel_length_GeV": params.panel_length, "physical_anchor_MeV": anchor, "crossing_x_hf": crossing,
            "points": [p.record() for p in points], "hqss": hqss, "doubled_determinant_checks": fine}
    output.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    plot(data)
    check(status != "unresolved", f"trajectory status: {status} (last bound x_hf={last.x:.7f})")


if __name__ == "__main__":
    main()

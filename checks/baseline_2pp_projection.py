# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "scipy>=1.15"]
# ///
"""Baseline 2++ sensitivity to the two-meson projector of Zhang:2026iyr v1, App. G.

    uv run --script checks/baseline_2pp_projection.py [libxb.so]

Only g changes (no refit). At each g take the deepest *unprojected* bound state,
normalize its six two-meson components to one, and add epsilon |psi><psi|. Compare
0, 5, 10, and 50 GeV, and a 10 GeV projector frozen at g_lat. All inner products
under continuation are bilinear. At fixed g the projector is held fixed in the
compact-probability derivative, since it is a term in the potential of that solve.

With S = diag(sqrt(w q^2/(2 pi^2))), H = H_0 + S V_OME(E) S - E, and X holding
the weighted bare form factors, the contact, and the projector, the secular
matrix is diag(E-e_n, 1/C, 1/epsilon) + s X^T H^-1 X s, s = diag(g,...,g,1,1).
Drop the projector row at epsilon=0. The OME determinant cancels the poles of
H^-1 before interpolation. Independently bracket projected roots in the full
momentum matrix on a doubled grid, without using this secular matrix.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import ctypes as ct
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.interpolate import BarycentricInterpolator
from scipy.linalg import lu_factor, lu_solve, qr
from scipy.linalg.blas import dger
from scipy.optimize import brentq, newton
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
XB2C = HERE.parent / "code/xb2c"
RESULTS = XB2C / "results"
sys.path.insert(0, str(XB2C / "scripts"))
from baseline_compact import Certificate, Cplx, Info, Params, Rect, Sheet, bind, call  # noqa: E402

POS_TOL = 1e-4  # MeV: the existing baseline g-scan tolerance
WEIGHT_TOL = 1e-3  # absolute probability, as in that scan
CLOSED = Sheet(1, 1, 1)
BB_OPEN = Sheet(-1, 1, 1)


def check(ok, msg):
    print(f"{'PASS' if ok else 'FAIL'} {msg}", flush=True)
    if not ok:
        raise ValueError(msg)


def bridge(library, build):
    shared = Path(build) / "grid.so"
    subprocess.run([os.getenv("CC", "cc"), "-std=gnu2y", "-fPIC", "-O2", "-Wall", "-Wextra", "-Werror",
                    f"-I{XB2C / 'src'}", f"-I{XB2C / 'include'}", "-shared", str(HERE / "_projection_2pp_grid.c"),
                    str(library), f"-Wl,-rpath,{library.parent}", "-o", str(shared)], check=True)
    dll = ct.CDLL(str(shared))
    ptr = ct.c_void_p
    dll.projection_forms.argtypes = [ptr, ct.c_size_t, ptr, ct.c_size_t, ptr]
    dll.projection_forms.restype = None
    dll.projection_matrix.argtypes = [ptr, ptr, Cplx, ct.c_size_t, ptr, ptr, ct.c_int32, ptr]
    dll.projection_matrix.restype = ct.c_int32
    return dll


@contextmanager
def model(lib, params, **changes):
    p = Params(**({k: getattr(params, k) for k, _ in Params._fields_} | changes))
    handle = ct.c_void_p()
    call(lib.xb_model_create, ct.byref(p), ct.byref(handle))
    try:
        yield handle, p
    finally:
        lib.xb_model_destroy(handle)


class Grid:
    def __init__(self, lib, dll, handle, p, bound_range, *, adjacent=None):
        self.lib, self.dll, self.handle = lib, dll, handle
        self.info = Info()
        call(lib.xb_model_info, handle, ct.byref(self.info))
        self.bare = np.array([b.energy for b in self.info.bare[:p.n_bare]])
        # Lowest threshold: B Bbar in 2++, B Bbar* (the energy origin) in 1++.
        self.bb = float(np.nanmin(self.info.threshold[:]))
        self.contact, self.real = p.contact, adjacent is None
        self.n_bare = len(self.bare)
        if self.real:
            self.rect = Rect(bound_range[0], self.bb - 1e-8, -1e-7, 1e-7)
            sheet = CLOSED
        else:
            sheet, self.rect = adjacent
        size, cert = ct.c_size_t(), Certificate()
        call(lib.xb_plan_size, handle, ct.byref(size))
        plan = ct.create_string_buffer(size.value)
        call(lib.xb_certify, handle, self.rect, sheet, 1 if self.real else 2, plan, ct.byref(cert))
        if cert.failed or any(cert.node):
            raise ValueError(f"expected a node-free certified contour; got C{cert.failed}, depth {cert.depth}")
        h = self.depth = cert.depth
        # The wave-function energy range has no free pole crossed by this
        # deformation, and the S35 log margin only grows as Re E falls.
        if h and min(np.sqrt(2 * mu * (delta - bound_range[1]))
                     for mu, delta in zip(self.info.reduced_mass, self.info.threshold)) <= h:
            raise ValueError("bound-state solve does not share the adjacent path's analytic overlap")
        if not self.real:
            # Resolve the nearest flipped denominators without refining the whole grid.
            k_max = np.sqrt(2 * self.info.reduced_mass[0] * (self.rect.re_hi - self.bb))
            tip, split = complex(h, -h), complex(k_max + 2 * h, -h)
            end = complex(np.nextafter(p.cutoff - h, 0), -h)
            segments = ((0, tip, p.panel_length), (tip, split, min(4 * h, p.panel_length)),
                        (split, end, p.panel_length), (end, p.cutoff, p.panel_length))
        else:
            segments = ((0, p.cutoff, p.panel_length),)
        u, v = roots_legendre(p.panel_nodes)
        nodes, weights = [], []
        for a, b, length in segments:
            count = int(np.ceil(abs(b - a) / length))
            step = (b - a) / count
            nodes.append((a + (np.arange(count)[:, None] + (u + 1) / 2) * step).ravel())
            weights.append(np.tile(v * step / 2, count))
        q = self.q = np.concatenate(nodes).astype(np.complex128)
        if self.real and len(q) != cert.n_path:
            raise ValueError("panel rule differs from certified path")
        self.s = np.sqrt(np.concatenate(weights) * q**2 / (2 * np.pi**2))
        # Threshold (BB, BB*, B*B*) of each channel in xb.h order, and the S-wave channel
        # that carries the contact and the bare form factors: 2++ VV(5S2), 1++ PV(3S1).
        species, s_wave = {2: ([0, 1, 2, 2, 2, 2], 2), 1: ([1, 1, 2], 0)}[p.sector]
        self.free = (q[:, None]**2 / (2 * np.array(self.info.reduced_mass)[species]) +
                     np.array(self.info.threshold)[species]).ravel()
        f = np.empty((len(q), p.n_bare), np.complex128)
        dll.projection_forms(handle, len(q), q.ctypes.data, p.n_bare, f.ctypes.data)
        self.columns = np.zeros((len(q), len(species), p.n_bare + 1), dtype=float if self.real else complex)
        ff = self.s[:, None] * np.column_stack((f, np.ones(len(q))))
        self.columns[:, s_wave, :] = ff.real if self.real else ff
        self.columns = self.columns.reshape(-1, p.n_bare + 1)

    def matrix(self, e):
        a = np.empty((len(self.free), len(self.free)), dtype=self.columns.dtype, order="F")
        ws = ct.c_void_p()
        call(self.lib.xb_ws_create, self.handle, ct.byref(ws))
        try:
            call(self.dll.projection_matrix, self.handle, ws, Cplx(e.real, e.imag), len(self.q), self.q.ctypes.data,
                 self.s.ctypes.data, int(self.real), a.ctypes.data)
        finally:
            self.lib.xb_ws_destroy(ws)
        return a

    def response(self, e, x):
        lu, p = lu_factor(self.matrix(e), overwrite_a=True, check_finite=False)
        d = np.diag(lu) / (self.free - e)
        mag = abs(d)
        sign = np.prod(d / mag) * (-1)**np.count_nonzero(p != np.arange(len(p)))
        return lu_solve((lu, p), x, check_finite=False), np.log(mag).sum(), sign

    def block(self, e, g, strength, j):
        s = np.r_[np.full(self.n_bare, g), 1.0, *([1.0] if strength else [])]
        diag = np.r_[e - self.bare, 1 / self.contact, *([1 / strength] if strength else [])]
        return j * np.outer(s, s) + np.diag(diag)


class Deep:
    def __init__(self, grid, bounds, pool):
        # X(E_d) = H(E_d)^-1 F is smooth across the tiny shift of the deep pole
        # with g. Keep its span at six Chebyshev energies; verify the interpolated
        # wavefunction against the full homogeneous matrix at solved energies.
        self.grid, self.bounds = grid, bounds
        nodes = np.mean(bounds) + np.diff(bounds)[0] / 2 * np.cos(np.linspace(np.pi, 0, 6))
        waves = list(pool.map(lambda e: grid.response(e, grid.columns)[0], nodes))
        self.basis = qr(np.hstack(waves), mode="economic")[0]
        self.x = BarycentricInterpolator(nodes, [self.basis.conj().T @ a for a in waves], rng=0)
        self.fx = grid.columns.T @ self.basis
        self.metric = self.basis.T @ self.basis
        self.sources = np.column_stack((grid.columns, self.basis))

    def wave(self, g):
        def k(e):
            return self.grid.block(e, g, 0, self.fx @ self.x(e))

        e = brentq(lambda z: np.linalg.det(k(z)).real, *self.bounds, xtol=1e-14)
        u = np.linalg.svd(k(e))[2][-1].conj()
        v = self.x(e) @ (np.r_[np.full(self.grid.n_bare, g), 1] * u)
        return e, v / np.sqrt(v @ self.metric @ v)

    def verify(self, g):
        grid = self.grid
        e, coeff = self.wave(g)
        wave = self.basis @ coeff
        f = grid.columns
        interaction = np.r_[g*g / (e - grid.bare), grid.contact]
        rhs = f @ (interaction * (f.T @ wave))
        err = np.linalg.norm(grid.matrix(e) @ wave + rhs) / np.linalg.norm(rhs)
        if err > 1e-9 or abs(wave.T @ wave - 1) > 1e-11:
            raise ValueError(f"invalid deep projector at g={1e3*g:.4f} MeV: relative residual {err:.3g}")
        return err


def small_j(grid, deep, e):
    x = deep.sources
    y, ld, sign = grid.response(e, x)
    j = x.T @ y
    return (j + j.T) / 2, ld, sign


def select(j, v):
    """Contract the reusable deep-state span to one row and column for each g."""
    n = j.shape[-1] - v.shape[-1]
    cross = np.einsum("eiz,gz->egi", j[:, :n, n:], v)
    last = np.einsum("gz,ezw,gw->eg", v, j[:, n:, n:], v)
    out = np.empty((*last.shape, n + 1, n + 1), dtype=j.dtype)
    out[:, :, :n, :n] = j[:, None, :n, :n]
    out[:, :, :n, n] = out[:, :, n, :n] = cross
    out[:, :, n, n] = last
    return out


class Window:
    def __init__(self, grid, deep, bounds, n, kappa, pool):
        self.grid, self.deep, self.kappa = grid, deep, kappa
        x = -np.sqrt(np.maximum(0, grid.bb - np.array(bounds))) if kappa else bounds
        self.mid, self.half = np.mean(x), np.diff(x)[0] / 2
        self.t = np.cos(np.linspace(np.pi, 0, n))
        self.e = self.energy(self.t)
        if kappa:
            self.e[-1] = grid.bb
        j, log, sign = zip(*pool.map(lambda e: small_j(grid, deep, e), self.e))
        self.j = np.array(j)
        self.d = np.real(sign) * np.exp(np.array(log) - np.max(log))

    def energy(self, t):
        x = self.mid + self.half * t
        return self.grid.bb - x*x if self.kappa else x

    def track(self, gs, strengths, vectors, i_lat):
        grid = self.grid
        nb, gn = grid.n_bare, len(gs)
        centers = self.e[:, None, None] - grid.bare
        for name, (epsilon, frozen) in strengths.items():
            if epsilon:
                v = np.broadcast_to(vectors[i_lat], vectors.shape) if frozen else vectors
                k = select(self.j, v)
            else:
                k = np.broadcast_to(self.j[:, None, :nb+1, :nb+1], (len(self.e), gn, nb+1, nb+1)).copy()
            scales = np.ones((gn, k.shape[-1]))
            scales[:, :nb] = gs[:, None]
            k *= scales[None, :, :, None] * scales[None, :, None, :]
            idx = np.arange(nb)
            k[:, :, idx, idx] += centers
            k[:, :, nb, nb] += 1 / grid.contact
            if epsilon:
                k[:, :, -1, -1] += 1 / epsilon
            d = self.d[:, None]
            c = cheb.chebfit(self.t, d * np.linalg.det(k), len(self.t) - 1)
            minors = np.zeros((len(self.t), gn))
            for i in idx:  # sum of the bare diagonal cofactors
                keep = np.arange(k.shape[-1]) != i
                minors += np.linalg.det(k[:, :, keep, :][:, :, :, keep])
            cp = cheb.chebfit(self.t, d * minors, len(self.t) - 1)
            rows = []
            for cg, pg in zip(c.T, cp.T):
                r = cheb.chebroots(cg)
                r = np.sort(r.real[(abs(r.imag) < 1e-8) & (abs(r.real) <= 1)])
                dedt = -2 * self.half * (self.mid + self.half * r) if self.kappa else self.half
                p = cheb.chebval(r, pg) * dedt / cheb.chebval(r, cheb.chebder(cg))
                rows.append(list(zip(self.energy(r), p)))
            yield name, rows

    def crossing(self, g_lat, epsilon, frozen):
        def value(g):
            j = self.j[-1:]
            if epsilon:
                v = self.deep.wave(g_lat if frozen else g)[1]
                j = select(j, v[None, :])[0]
            else:
                j = j[:, :self.grid.n_bare+1, :self.grid.n_bare+1]
            return np.linalg.det(self.grid.block(self.grid.bb, g, epsilon, j[0]))

        return brentq(value, 0.0, g_lat, xtol=1e-14)


def direct_bracket(grid, deep, g, epsilon, e, coeff):
    """Full momentum determinant with explicit bare exchange and projector, no small block."""
    f, wave = grid.columns, deep.basis @ coeff

    def sign(z):
        a = grid.matrix(z)
        for col, v in zip(f.T, np.r_[g*g / (z - grid.bare), grid.contact]):
            a = dger(v, col, col, a=a, overwrite_a=True)
        a = dger(epsilon, wave, wave, a=a, overwrite_a=True)
        return np.linalg.slogdet(a)[0]

    h = POS_TOL / 1e3
    return sign(e - h) * sign(e + h) < 0


def continuation(grid, deep, pool):
    """Interpolate J on the real edge of the certified box, then evaluate at complex k_BB."""
    k0, k1 = np.sqrt(np.array([grid.rect.re_lo, grid.rect.re_hi]) - grid.bb)
    mid, half = (k0 + k1) / 2, (k1 - k0) / 2
    t = np.cos(np.linspace(np.pi, 0, 11))
    js = np.array(list(pool.map(lambda e: small_j(grid, deep, e)[0], grid.bb + (mid + half*t)**2)))
    coeffs = cheb.chebfit(t, js.reshape(len(t), -1), len(t)-1).reshape(js.shape)
    return lambda z: cheb.chebval((np.sqrt(z - grid.bb) - mid) / half, coeffs)


def open_det(grid, deep, g, epsilon, jhat):
    v = deep.wave(g)[1] if epsilon else None

    def det(z):
        if not grid.rect.re_lo <= z.real <= grid.rect.re_hi or not grid.rect.im_lo <= z.imag <= 0:
            raise ValueError(f"resonance iterate outside certified contour: g={1e3*g:.4f} MeV, E={z}")
        j = jhat(z)
        j = select(j[None, :, :], v[None, :])[0, 0] if epsilon else j[:grid.n_bare+1, :grid.n_bare+1]
        return np.linalg.det(grid.block(z, g, epsilon, j))

    return det


def open_root(det, seed):
    return newton(det, seed, x1=seed + 2e-7, tol=3e-14, maxiter=12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    library = args.library.resolve()
    lib = bind(library)
    ref = json.loads((RESULTS / "g-trajectories-2pp.json").read_text())
    params = Params(**(ref["params"] | {"mu_pv": float("nan")}))
    origin = 2000 * params.m_Bstar
    gl = params.g
    gs = np.array(ref["physical"]["1P[0]"]["g_MeV"]) / 1e3
    i_lat = np.argmin(abs(gs - gl))
    gs[i_lat] = gl
    strengths = {k: (float(k), False) for k in ("0", "5", "10", "50")} | {"10_frozen": (10.0, True)}
    labels = ["deep", "1P", "2P", "mol", "top"]
    tracks = {name: {} for name in strengths}
    gc = {}

    def window_bounds(label, pad):
        m = [m for name, branch in ref["physical"].items() if name.startswith(label) for m in branch["M_MeV"]]
        return (min(m) - origin - pad) / 1e3, (max(m) - origin + pad) / 1e3

    bounds = window_bounds("deep", 12)
    with TemporaryDirectory() as build:
        dll = bridge(library, build)
        with model(lib, params) as (handle, p), ThreadPoolExecutor(args.workers) as pool:
            grid = Grid(lib, dll, handle, p, bounds)
            deep = Deep(grid, bounds, pool)
            vectors = np.array([deep.wave(g)[1] for g in gs])
            errs = list(pool.map(deep.verify, (0.0, gl, gs[-1])))
            check(True, f"two-meson projector on unprojected deep pole; max relative residual {max(errs):.3g}")
            for label, pad, n in zip(labels, (12, 5, 5, 5, 5), (8, 11, 11, 15, 25)):
                box = window_bounds(label, pad)
                if label == "top":
                    box = (box[0], grid.bb)
                w = Window(grid, deep, box, n, label == "top", pool)
                for name, rows in w.track(gs, strengths, vectors, i_lat):
                    tracks[name][label] = rows
                    if label == "top":
                        gc[name] = w.crossing(gl, *strengths[name])
                print(f"INFO solved {label} window on the baseline g grid", flush=True)

        pos_err, wgt_err = 0.0, 0.0
        for label, rows in tracks["0"].items():
            for i in range(max(map(len, rows))):
                ref_branch = ref["physical"][f"{label}[{i}]"]
                g, e, p = np.array([(1e3*g, origin + 1e3*r[i][0], r[i][1]) for g, r in zip(gs, rows) if len(r) > i]).T
                check(len(g) == len(ref_branch["g_MeV"]) and np.max(abs(g - ref_branch["g_MeV"])) < 1e-10,
                      f"unprojected {label}[{i}] exists at the archived couplings")
                pos_err = max(pos_err, np.max(abs(e - ref_branch["M_MeV"])))
                wgt_err = max(wgt_err, np.max(abs(p - np.sum(ref_branch["P_n"], axis=-1))))
        check(pos_err < POS_TOL and wgt_err < WEIGHT_TOL,
              f"unprojected scan: max |dM|={pos_err:.3g} MeV, |dP_bb|={wgt_err:.3g}")
        print(f"INFO direct unprojected g_c minus archived threshold extrapolation: "
              f"{1e3*gc['0']-ref['g_c_MeV']:+.3g} MeV", flush=True)

        for name, branch in tracks.items():
            check(all(len(r) == (name == "0") for r in branch["deep"]), f"epsilon={name}: expected deep-window count")
            check(all(all(len(r) == 1 for r in branch[label]) for label in labels[1:-1]) and
                  all(len(r) == (1 + (g > gc[name])) for g, r in zip(gs, branch["top"])),
                  f"epsilon={name}: unchanged bound-branch count either side of g_c={1e3*gc[name]:.6f} MeV")

        central = tracks["10"]
        raw_lat = [m for label in labels[1:] for m in tracks["0"][label][i_lat]]
        proj_lat = [m for label in labels[1:] for m in central[label][i_lat]]
        print("INFO g_lat projected-minus-unprojected (MeV, percentage points), in mass order:",
              [(1e3*(a-c), 1e2*(b-d)) for (a,b), (c,d) in zip(proj_lat, raw_lat)], flush=True)
        bare_endpoint_error = max(abs(central[name][0][0][0] - e) * 1e3
                                  for name, e in zip(("1P", "2P"), grid.bare))
        check(bare_endpoint_error < POS_TOL, f"decoupled 1P and 2P endpoints: |dM| <= {bare_endpoint_error:.3g} MeV")
        order = 2 * params.panel_nodes
        with model(lib, params, panel_nodes=order) as (handle, p), ThreadPoolExecutor(min(args.workers, 4)) as pool:
            fine = Grid(lib, dll, handle, p, bounds)
            df = Deep(fine, bounds, pool)
            check(True, f"doubled-grid deep waves; max relative residual {max(pool.map(df.verify, (0.0, gl))):.3g}")
            v_lat, v0 = df.wave(gl)[1], df.wave(0.0)[1]
            jobs = [(gl, e, v_lat) for name in labels[1:] for e, _ in central[name][i_lat]]
            jobs += [(0.0, central[n][0][0][0], v0) for n in ("mol", "top")]
            checked = list(pool.map(lambda z: direct_bracket(fine, df, z[0], 10.0, z[1], z[2]), jobs))
            check(all(checked), f"full projected determinant brackets {sum(checked)}/{len(jobs)} roots within {POS_TOL:g} MeV "
                  "at g_lat and g=0 on doubled nodes")
            j = small_j(fine, df, fine.bb)[0]
            def det_at_bb(g, epsilon):
                block = j[:p.n_bare+1, :p.n_bare+1]
                if epsilon:
                    v = df.wave(g)[1]
                    block = select(j[None, :, :], v[None, :])[0, 0]
                return np.linalg.det(fine.block(fine.bb, g, epsilon, block))

            gc_err = max(1e3 * abs(brentq(det_at_bb, 0.0, gl, args=(eps,), xtol=1e-14) - gc[name])
                         for name, eps in (("0", 0.0), ("10", 10.0)))
            check(gc_err < POS_TOL, f"doubled threshold grid, with and without projection: max |dg_c|={gc_err:.3g} MeV")

        samples = [r for r in ref["resonance_ppm"] if 0 < r["g_MeV"] < 1e3 * 0.96 * min(gc["0"], gc["10"])]
        seeds = [(r["g_MeV"]/1e3, complex((r["M_MeV"] - origin)/1e3, -r["Gamma_MeV"]/2e3)) for r in samples]
        # The (-,+,+) pole is narrow and just above BB.
        bb = (ref["threshold_BB_MeV"] - origin) / 1e3
        top = (ref["bare_MeV"][2] - origin) / 1e3
        adjacent = (BB_OPEN, Rect(bb + 0.000055, top + 0.0005, -2e-6, 0))
        with model(lib, params, pole_margin=0.010) as (handle, p), ThreadPoolExecutor(args.workers) as pool:
            opened = Grid(lib, dll, handle, p, bounds, adjacent=adjacent)
            od = Deep(opened, bounds, pool)
            check(True, f"deep wave on the bent contour: relative residual {od.verify(gl):.3g}")
            jhat = continuation(opened, od, pool)
            for g, seed in seeds:
                det = open_det(opened, od, g, 0, jhat)
                err = abs(open_root(det, seed) - seed) * 1e3
                if err >= 1e-7:
                    raise ValueError(f"node-free unprojected pole at {1e3*g:.4f} MeV vs archived S40: |dE|={err:.3g} MeV")
            check(True, f"{len(seeds)} node-free unprojected (-,+,+) poles vs archived S40: |dE| < 1e-7 MeV")
            dets = [open_det(opened, od, g, 10, jhat) for g, _ in seeds]
            projected = [open_root(det, seed) for det, (_, seed) in zip(dets, seeds)]
            bare_3p = opened.bare[2]
            check(all(z.real > opened.bb and z.imag < 0 for z in projected),
                  f"{len(projected)} sampled projected resonances on (-,+,+)")
            # Test the complex interpolation directly at the widest pole and
            # the pole nearest the branch point, where its errors matter most.
            probes = {int(np.argmin(np.imag(projected))), int(np.argmin(np.real(projected)))}

            def correction(i):
                pole, det = projected[i], dets[i]
                h = 1e-7
                slope = (det(pole + h) - det(pole - h)) / (2 * h)
                direct = open_det(opened, od, seeds[i][0], 10, lambda z: small_j(opened, od, z)[0])
                return 1e3 * abs(direct(pole) / slope)

            err = max(pool.map(correction, probes))
            check(err < 1e-7, f"direct complex (-,+,+) residuals, divided by the local slope: {err:.3g} MeV")

    result = {"g_lat_MeV": gl * 1e3, "g_MeV": (gs * 1e3).tolist(), "threshold_BB_MeV": ref["threshold_BB_MeV"],
              "columns": ["M_MeV", "P_bb"], "variants": {}}
    for name, branch in tracks.items():
        mass = lambda e: origin + 1e3 * e
        gap = min((mass(r[1][0])-mass(r[0][0]), 1e3*g) for g, r in zip(gs, branch["top"]) if len(r) == 2)
        result["variants"][name] = {"g_c_MeV": 1e3 * gc[name], "min_gap_and_g_MeV": gap,
                                    "bound": {n: [[(mass(e), p) for e, p in r] for r in b] for n, b in branch.items()}}
        print(f"INFO epsilon={name}: g_c={gc[name]*1e3:.6f} MeV, sampled pair gap={gap[0]:.6f} MeV at g={gap[1]:.4f} MeV",
              flush=True)
    result["resonance_10"] = [{"g_MeV": g * 1e3, "M_MeV": origin + z.real*1e3, "Gamma_MeV": -2e3*z.imag}
                              for (g, _), z in sorted(zip(seeds, projected))]
    result["resonance_10"].insert(0, {"g_MeV": 0.0, "M_MeV": origin + bare_3p*1e3, "Gamma_MeV": 0.0})
    (RESULTS / "baseline-2pp-projection.json").write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

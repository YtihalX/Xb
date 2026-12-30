# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15"]
# ///
"""Note 08: baseline-branch 1++ refits at fixed Cornell mass, before transfer to 2++.

Run: uv run --script checks/baseline_1pp_cutoff_fit.py [libxb.so]
Only C and V0 vary. Eliminate C algebraically in favor of the X_b mass, so
crossing C=infinity as a function of the cutoff cannot switch the fit branch.
The two-parameter minimum uses local pole windows, not a new pole census.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import ctypes as ct
import json
from pathlib import Path
import tomllib

from baseline_2pp_projection import (
    CLOSED, POS_TOL, RESULTS, XB2C, Certificate, Cplx, Info, Params, Rect, bind, call, check, model,
)
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import brentq, least_squares

OUTPUT = RESULTS / "baseline-1pp-fixed-mb-cutoff.json"
TARGET = np.array([9893.0, 10255.0, 10513.0])
PUBLISHED = [*TARGET, 10544.0]
LABELS = ("1P", "2P", "X_b", "3P")
CUTOFFS = (3.0, 4.0, 5.0)
MASS_GATE = 1.0  # MeV per fitted state (Note 08)
POLY = np.cos(np.linspace(np.pi, 0, 11))


def inputs():
    baseline = json.loads((RESULTS / "g-trajectories-2pp.json").read_text())
    p = Params(**(baseline["params"] | {"mu_pv": float("nan")}))
    with (XB2C.parent / "HadronDynamics.jl/data/bochiEFT/central.toml").open("rb") as f:
        central = tomllib.load(f)
    return p, central


def library(path):
    lib = bind(path)
    ptr = ct.c_void_p
    lib.xb_det.argtypes = [ptr, ptr, ptr, Cplx, ct.POINTER(Cplx), ct.c_size_t, ptr]
    lib.xb_det.restype = ct.c_int32
    return lib


@contextmanager
def real_session(lib, handle, lo, hi):
    size, cert, ws = ct.c_size_t(), Certificate(), ct.c_void_p()
    call(lib.xb_plan_size, handle, ct.byref(size))
    plan = ct.create_string_buffer(size.value)
    call(lib.xb_certify, handle, Rect(lo, hi, -1e-8, 1e-8), CLOSED, 1, plan, ct.byref(cert))
    if cert.failed or any(cert.node) or cert.depth:
        raise ValueError(f"not certified below threshold: [{lo:g},{hi:g}], C{cert.failed}")
    call(lib.xb_ws_create, handle, ct.byref(ws))
    try:
        yield ws, plan
    finally:
        lib.xb_ws_destroy(ws)


def logdet(lib, handle, pair, e):
    ld = Cplx()
    call(lib.xb_det, handle, *pair, Cplx(e, 0), ct.byref(ld), 0, None)
    if abs(np.sin(ld.im)) > 1e-12:
        raise ValueError(f"determinant not real on physical bound-state path: E={e:g}")
    return ld.re, float(np.copysign(1, np.cos(ld.im)))


def full_root(lib, handle, e, width, *, divide_bare=None):
    """Root from the full momentum determinant rather than the reduced interpolant."""
    lo, hi = e - width, e + width
    with real_session(lib, handle, lo, hi) as pair:
        def signed(e):
            mag, sign = logdet(lib, handle, pair, e)
            if divide_bare is not None:
                delta = e - divide_bare
                mag -= np.log(abs(delta)).sum()
                sign *= np.prod(np.sign(delta))
            return mag, sign

        fl, sl = signed(lo)
        fh, sh = signed(hi)
        if sl * sh >= 0:
            raise ValueError(f"full determinant does not bracket E={e:.9g} GeV within {1e3*width:g} MeV")
        scale = max(fl, fh)

        def value(z):
            mag, sign = signed(z)
            return sign * np.exp(mag - scale)

        return brentq(value, lo, hi, xtol=5e-13)


class Window:
    """Chebyshev interpolation of both contact coefficients with OME poles cancelled."""

    def __init__(self, center, half, energy, bare, g, samples, nodes):
        j, mag, sign = zip(*samples)
        self.center, self.half, self.nodes = center, half, nodes
        self.nb = len(bare)
        self.j = np.array(j) * np.outer([*np.full(self.nb, g), 1], [*np.full(self.nb, g), 1])
        ii = np.arange(self.nb)
        self.j[:, ii, ii] += energy[:, None] - bare
        self.scale = np.array(sign) * np.exp(np.array(mag) - np.max(mag))

    def coefficients(self, dv):
        a = self.j.copy()
        ii = np.arange(self.nb)
        a[:, ii, ii] -= dv
        # Multiplication by the analytic OME determinant cancels poles of the inverse.
        parts = np.column_stack((np.linalg.det(a[:, :-1, :-1]), np.linalg.det(a)))
        return cheb.chebfit(self.nodes, self.scale[:, None] * parts, len(self.nodes) - 1)

    def root(self, dv, contact, *, weight=False):
        poly = self.coefficients(dv) @ contact
        x = brentq(lambda z: cheb.chebval(z, poly), -1, 1, xtol=2e-12)
        e = self.center + self.half*x
        if not weight:
            return e
        h = 1e-6
        dp = (self.coefficients(dv + h) - self.coefficients(dv - h)) @ contact / (2*h)
        w = -self.half * cheb.chebval(x, dp) / cheb.chebval(x, cheb.chebder(poly))
        return e, w


def state_windows(lib, params, starts, pool, wide):
    # Intermediate cutoffs need only the local anchor fit. The narrower
    # windows use a shorter interpolation at the same momentum quadrature.
    half = np.array([0.014, 0.014, 0.012, 0.014]) if wide else np.full(len(starts), .004)
    nodes = POLY if wide else POLY[::2]
    ranges = starts[:, None] + half[:, None] * nodes
    lo, hi = float(ranges.min()) - 1e-7, float(ranges.max()) + 1e-7
    with model(lib, params) as (handle, p), model(lib, params, g=0.0, contact=0.0) as (ome, _):
        info = Info()
        call(lib.xb_model_info, handle, ct.byref(info))
        bare = np.array([b.energy for b in info.bare[:p.n_bare]])
        n = len(bare) + 1

        def sample(e):
            with real_session(lib, handle, lo, hi) as (ws, plan), real_session(lib, ome, lo, hi) as op:
                j = np.empty((n, n), dtype=np.complex128)
                call(lib.xb_jhat, handle, ws, plan, Cplx(e, 0), j.size, j.ctypes.data_as(ct.POINTER(Cplx)))
                if not np.isfinite(j).all() or abs(j.imag).max() > 1e-11 * max(1, abs(j).max()):
                    raise ValueError(f"non-real OME Jhat at E={e:g}")
                mag, sign = logdet(lib, ome, op, e)
                delta = e - bare
                return (j.real + j.real.T) / 2, mag - np.log(abs(delta)).sum(), sign * np.prod(np.sign(delta))

        rows = list(pool.map(sample, ranges.ravel()))
    return [Window(c, h, es, bare, p.g, rows[i*len(nodes):(i+1)*len(nodes)], nodes)
            for i, (c, h, es) in enumerate(zip(starts, half, ranges, strict=True))]


def fit(lib, params, cm, cutoff, pool, *, predicted=True):
    mu = cm["parameters"]["muPV"]
    origin = 1e3 * (params.m_B + params.m_Bstar)
    p = Params(**({k: getattr(params, k) for k, _ in Params._fields_} |
                  {"sector": 1, "cutoff": cutoff, "mu_pv": mu}))
    names = LABELS if predicted else LABELS[:3]
    seeds = {r["name"]: r["seed_GeV"] for r in cm["states"]}
    starts = np.r_[(TARGET - origin)/1e3, seeds["chi_b1_3P"]][:len(names)]
    windows = state_windows(lib, p, starts, pool, predicted)
    mx = windows[2]

    def evaluate(u):
        dv, dx = np.asarray(u) / 1e3
        xc = dx / mx.half
        n, d = cheb.chebval(xc, mx.coefficients(dv))
        # Use homogeneous contact coordinates (denominator, numerator), also at C=infinity.
        contact = np.array([d, -n])
        contact /= np.linalg.norm(contact)
        fit_roots = [w.root(dv, contact) for w in windows[:2]] + [mx.center + dx]
        return 1e3 * np.array(fit_roots) + origin - TARGET, contact

    def jacobian(u):
        # An absolute step in MeV avoids differencing the root solver's noise
        # when the fitted displacement of X_b is close to zero.
        h = 0.001
        return np.column_stack([(evaluate(u+d)[0] - evaluate(u-d)[0]) / (2*h) for d in h*np.eye(2)])

    limits = np.array([9, 8]) if predicted else np.array([2.5, 2.0])
    optimum = least_squares(lambda u: evaluate(u)[0], [0., 0.], jac=jacobian, bounds=(-limits, limits),
                            xtol=5e-12, ftol=5e-12, gtol=5e-11)
    err, contact = evaluate(optimum.x)
    if not optimum.success or np.any(abs(optimum.x) >= limits - .05) or optimum.optimality > 1e-5:
        raise ValueError(f"no interior fixed-mb minimum at Lambda={cutoff:g}: {optimum.message}, "
                         f"x={optimum.x}, optimality={optimum.optimality:.3g}")
    dv = optimum.x[0] / 1e3
    ee, weights = map(np.array, zip(*(w.root(dv, contact, weight=True) for w in windows)))
    shifts = 1e3*ee[:3] + origin - TARGET
    if np.max(abs(shifts - err)) > POS_TOL or not np.all(weights[:2] > .5) or weights[2] >= .5 or (
        predicted and weights[3] <= .5
    ):
        raise ValueError(f"fit lost the baseline state assignment at Lambda={cutoff:g}: P_bb={weights}")
    match = bool(np.max(abs(shifts)) <= MASS_GATE)
    c = contact[1] / contact[0]
    result = {"cutoff_GeV": cutoff, "C_GeV^-2": c, "V0_GeV": p.v0 + dv, "inv_C_GeV^2": contact[0]/contact[1],
              "mass_MeV": dict(zip(names, origin + 1e3*ee, strict=True)),
              "compact": dict(zip(names, weights, strict=True)), "residuals_MeV": shifts.tolist(),
              "rms_MeV": float(np.linalg.norm(shifts)/np.sqrt(3)), "matched": match}
    if predicted:
        with model(lib, p, contact=c, v0=p.v0+dv, panel_nodes=2*p.panel_nodes) as (handle, _):
            fine = list(pool.map(lambda e: full_root(lib, handle, e, POS_TOL / 1e3), ee))
        result["doubled_node_shift_MeV"] = dict(zip(names, 1e3*(fine-ee), strict=True))
        match_fine = bool(np.max(abs(1e3*np.asarray(fine[:3]) + origin - TARGET)) <= MASS_GATE)
        check(match == match_fine, f"Lambda={cutoff:g}: 1++ matching classification stable on doubled nodes")
    print(f"INFO Lambda={cutoff:.7g}: C={c:+.8g}, V0={1e3*(p.v0+dv):.8f} MeV; "
          f"1++ residuals (MeV)={np.round(shifts, 6).tolist()}, {'matched' if match else 'diagnostic'}", flush=True)
    return result


def calibrate(lib, p, cm, pool):
    origin = 1e3 * (p.m_B + p.m_Bstar)
    names = ("chi_b1_1P", "chi_b1_2P", "X_b", "chi_b1_3P")
    seeds = {r["name"]: r["seed_GeV"] for r in cm["states"]}
    with model(lib, p, sector=1, mu_pv=cm["parameters"]["muPV"]) as (handle, _):
        energies = list(pool.map(lambda name: full_root(lib, handle, seeds[name], .001), names))
    mass = origin + 1e3*np.array(energies)
    err = float(np.max(abs(mass - PUBLISHED)))
    check(err < MASS_GATE, f"archived Lambda=4 inputs reproduce all four published 1++ masses: max |dM|={err:.6f} MeV")
    return dict(zip(LABELS, mass, strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    lib = library(args.library)
    p, cm = inputs()
    with ThreadPoolExecutor(args.workers) as pool:
        anchor = calibrate(lib, p, cm, pool)
        fits = [fit(lib, p, cm, cutoff, pool) for cutoff in (4.0, 3.0, 5.0)]
    output = {"m_b_GeV": p.m_b, "mu_PV_GeV": cm["parameters"]["muPV"], "g_lat_MeV": p.g*1e3,
              "panel_nodes": p.panel_nodes, "targets_MeV": TARGET.tolist(), "matching_gate_MeV": MASS_GATE,
              "archived_4_GeV": {"C_GeV^-2": p.contact, "V0_GeV": p.v0, "mass_MeV": anchor},
              "fits": sorted(fits, key=lambda row: row["cutoff_GeV"])}
    OUTPUT.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

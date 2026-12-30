# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26"]
# ///
"""Compact residue weights at the archived 2++ bound-state poles.

Run with the xb.h API in a shared library. On Linux, from code/xb2c, link
zig-out/lib/libxb.a with cc -shared and --whole-archive/--no-whole-archive,
plus -lgsl -lmpc -lmpfr -lgmp -lopenblas -lm (use LP64 OpenBLAS).
Pass the library path and add --shallow for the shallow-X_b parameter transfer.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
import json
from pathlib import Path

import numpy as np

RESULTS = Path(__file__).resolve().parents[1] / "results"
WEIGHT_TOL = 1e-5  # 0.001 percentage point under step halving.


class Params(ct.Structure):
    # code/xb2c/include/xb.h (public C ABI)
    _fields_ = [(name, ct.c_int32) for name in ("sector", "n_bare", "panel_nodes")] + [
        (name, ct.c_double) for name in (
            "m_b", "sigma", "gamma", "v0", "contact", "g", "g_b", "f_pi", "cutoff",
            "m_B", "m_Bstar", "m_pi", "m_eta", "mu_pv", "panel_length", "pole_margin",
        )
    ]


class Cplx(ct.Structure):
    _fields_ = [("re", ct.c_double), ("im", ct.c_double)]


class Rect(ct.Structure):
    _fields_ = [(name, ct.c_double) for name in ("re_lo", "re_hi", "im_lo", "im_hi")]


class Root(ct.Structure):
    _fields_ = [("energy", Cplx), ("residual", ct.c_double), ("iterations", ct.c_int32),
                ("converged", ct.c_int32)]


class Sheet(ct.Structure):
    _fields_ = [(name, ct.c_int8) for name in ("pp", "pv", "vv")]


class Certificate(ct.Structure):
    _fields_ = [("failed", ct.c_int32), ("n_path", ct.c_int32), ("node", ct.c_int8 * 3),
                ("dropped", ct.c_int8 * 3), ("depth", ct.c_double), ("slope", ct.c_double),
                ("margin", ct.c_double * 5)]


class Bare(ct.Structure):
    _fields_ = [(name, ct.c_double) for name in ("energy", "reference_mass", "norm_residual", "tail_residual")]


class Info(ct.Structure):
    _fields_ = [("n_channels", ct.c_int32), ("n_bare", ct.c_int32), ("threshold", ct.c_double * 3),
                ("reduced_mass", ct.c_double * 3), ("bare", Bare * 16)]  # XB_MAX_BARE


def bind(path):
    lib = ct.CDLL(str(path.resolve()))
    ptr, size, pint = ct.c_void_p, ct.c_size_t, ct.POINTER
    for name, args, status in [
        ("xb_model_create", [pint(Params), pint(ptr)], True),
        ("xb_model_info", [ptr, pint(Info)], True),
        ("xb_model_destroy", [ptr], False),
        ("xb_ws_create", [ptr, pint(ptr)], True),
        ("xb_ws_destroy", [ptr], False),
        ("xb_plan_size", [ptr, pint(size)], True),
        ("xb_certify", [ptr, Rect, Sheet, ct.c_int32, ptr, pint(Certificate)], True),
        ("xb_jhat", [ptr, ptr, ptr, Cplx, size, pint(Cplx)], True),
        ("xb_refine", [ptr, ptr, ptr, Cplx, ct.c_double, pint(Root)], True),
    ]:
        fun = getattr(lib, name)
        fun.argtypes = args
        fun.restype = ct.c_int32 if status else None
    return lib


def call(fun, *args):
    status = fun(*args)
    if status != 0:
        raise RuntimeError(f"{fun.__name__}: xb_status={status}")


def compact(lib, model, plan_size, params, bare, pole, refine):
    pole_id, energy, bounds = pole
    n = params.n_bare + 1
    cert = Certificate()
    plan = ct.create_string_buffer(plan_size)
    call(lib.xb_certify, model, Rect(*bounds), Sheet(1, 1, 1), 1, plan, ct.byref(cert))  # XB_PATH_S40
    if cert.failed or cert.depth != 0 or any(cert.node):
        raise ValueError(f"{pole_id}: expected a certified, node-free real path")
    ws = ct.c_void_p()
    call(lib.xb_ws_create, model, ct.byref(ws))
    try:
        drift = 0.0
        if refine:
            root = Root()
            call(lib.xb_refine, model, ws, plan, Cplx(energy, 0.0), 1e-12, ct.byref(root))
            drift = abs(root.energy.re - energy)
            if not root.converged or not drift <= 1e-4 or not abs(root.energy.im) <= 1e-12:
                raise ValueError(f"{pole_id}: fine-grid bound pole did not reproduce the search seed")
            energy = root.energy.re

        def jhat(e):
            result = np.empty((n, n), dtype=np.complex128)
            call(lib.xb_jhat, model, ws, plan, Cplx(e, 0.0), result.size,
                 result.ctypes.data_as(ct.POINTER(Cplx)))
            scale = max(1, np.max(np.abs(result)))
            if not np.all(np.isfinite(result)) or max(np.max(np.abs(result.imag)),
                                                       np.max(np.abs(result - result.T))) > 1e-12 * scale:
                raise ValueError(f"{pole_id}: Jhat is not finite and real symmetric at E={e}")
            return 0.5 * (result.real + result.real.T)

        inv_g2 = 1 / params.g**2
        a = jhat(energy) + np.diag([*((energy - bare) * inv_g2), 1 / params.contact])
        eigvals, eigvecs = np.linalg.eigh(a)
        i = np.argmin(np.abs(eigvals))
        gap = np.min(np.abs(np.delete(eigvals, i)))
        if gap == 0 or abs(eigvals[i]) > 1e-8 * gap:
            raise ValueError(f"{pole_id}: no isolated null vector ({eigvals})")
        u = eigvecs[:, i]
        weights = inv_g2 * u[:-1]**2

        # A_E = d(v^-1)/dE + Jhat_E. Use the same certified grid at E +/- h.
        previous = None
        for level in range(10):
            h = 2e-5 / (2**level)  # Start at 0.020 MeV, then halve.
            if not bounds[0] < energy - h < energy + h < bounds[1]:
                raise ValueError(f"{pole_id}: derivative leaves the certified rectangle")
            jp = (jhat(energy + h) - jhat(energy - h)) / (2 * h)
            norm = float(weights.sum() + u @ jp @ u)
            if not np.isfinite(norm) or norm == 0:
                raise ValueError(f"{pole_id}: singular residue normalization ({norm})")
            fine = weights / norm
            if previous is not None:
                step_change = abs(float((fine - previous).sum()))
                if step_change <= WEIGHT_TOL:
                    break
            previous = fine
        else:
            raise ValueError(f"{pole_id}: compact weight did not settle under step halving")
    finally:
        lib.xb_ws_destroy(ws)
    return dict(id=pole_id, mass_MeV=1000 * (energy + 2 * params.m_Bstar),
                bare_weights=fine.tolist(), compact_weight=float(fine.sum()),
                refinement_shift_MeV=1000 * drift,
                derivative_step_MeV=1000 * h, step_change=step_change,
                null_eigenvalue=float(eigvals[i]), eigenvalue_gap=float(gap),
                residue_norm=norm, n_path=cert.n_path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("--shallow", action="store_true", help="use the archived shallow-Xb search")
    args = parser.parse_args()
    case = "shallow" if args.shallow else "baseline"
    with (RESULTS / f"{case}-2pp.jsonl").open() as f:
        header = json.loads(next(f))
        rectangles = {r["id"]: r for r in map(json.loads, f) if r.get("kind") == "rectangle" and r["status"] == "pole"}
    if args.shallow:
        poles = [
            (pole_id, r["pole"]["E"][0], r["bounds"])
            for pole_id, r in rectangles.items() if r["sheet"] == "(+,+,+)"
        ]
    else:
        poles = []
        for line in (RESULTS / "baseline-2pp-stability.txt").read_text().splitlines():
            status, pole_id, *items = line.split()
            record = rectangles[pole_id]
            if status != "PASS" or record["sheet"] != "(+,+,+)":
                raise ValueError(f"Not a verified physical-sheet pole: {line}")
            energy = float(next(s for s in items if s.startswith("E32=("))[5:].split(",")[0])
            poles.append((pole_id, energy, record["bounds"]))
    if len(poles) != 5:
        raise ValueError("Expected five archived bound-state poles")

    lib = bind(args.library)
    params = Params(**(header["params"] | {"mu_pv": float("nan"), "panel_nodes": 32}))
    model = ct.c_void_p()
    call(lib.xb_model_create, ct.byref(params), ct.byref(model))
    try:
        info = Info()
        call(lib.xb_model_info, model, ct.byref(info))
        bare = np.array([info.bare[i].energy for i in range(info.n_bare)])
        size = ct.c_size_t()
        call(lib.xb_plan_size, model, ct.byref(size))
        with ThreadPoolExecutor(max_workers=len(poles)) as pool:
            jobs = [
                pool.submit(compact, lib, model, size.value, params, bare, pole, args.shallow)
                for pole in poles
            ]
            results = [f.result() for f in jobs]
    finally:
        lib.xb_model_destroy(model)
    print(json.dumps(sorted(results, key=lambda r: r["mass_MeV"]), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

"""Certified S40 and margin paths with two additional projector columns."""

import ctypes as ct
import os
from pathlib import Path
import subprocess

from baseline_2pp_projection import Cplx, HERE, XB2C, call
import numpy as np
from scipy.linalg import lu_factor, lu_solve


def bridge(library, build):
    shared = Path(build) / 'projected_track_grid.so'
    subprocess.run([os.getenv('CC', 'cc'), '-std=gnu2y', '-fPIC', '-O2', '-fcx-limited-range',
                    '-Wno-unknown-pragmas', '-Wall', '-Wextra', '-Werror',
                    f"-I{XB2C/'src'}", f"-I{XB2C/'include'}", '-shared', str(HERE/'_projected_track_grid.c'),
                    str(library), f'-Wl,-rpath,{library.parent}', '-lgsl', '-lm', '-o', str(shared)], check=True)
    dll = ct.CDLL(str(shared))
    ptr, size = ct.c_void_p, ct.c_size_t
    dll.projection_forms.argtypes = [ptr, size, ptr, size, ptr]
    dll.projection_forms.restype = None
    dll.projection_matrix.argtypes = [ptr, ptr, Cplx, size, ptr, ptr, ct.c_int32, ptr]
    dll.xb_ws_create.argtypes = [ptr, ct.POINTER(ptr)]
    dll.xb_ws_destroy.argtypes = [ptr]
    dll.xb_ws_destroy.restype = None
    dll.track_upper_plan.argtypes = [ptr]
    dll.track_upper_plan.restype = ct.c_int32
    dll.track_path.argtypes = [ptr, ct.POINTER(size), ct.POINTER(size), ct.POINTER(ptr)]
    dll.track_matrix.argtypes = [ptr, ptr, ptr, Cplx, size, size, size, ptr, ptr, ptr, ptr, ct.POINTER(ptr)]
    return dll


def _view(ptr, n):
    return np.ctypeslib.as_array((ct.c_double * (2*n)).from_address(ptr.value)).view(complex)


def path(dll, plan):
    """The two views borrow the certified plan; keep it live throughout."""
    nq, dim, data = ct.c_size_t(), ct.c_size_t(), ct.c_void_p()
    call(dll.track_path, plan, ct.byref(nq), ct.byref(dim), ct.byref(data))
    plan.dim = dim.value
    return _view(data, 2*nq.value).reshape(2, nq.value)


def response(dll, handle, plan, z, columns, energies, *, with_det=False):
    """Return X^T G (1 + V_OME G)^-1 X including all on-shell nodes."""
    nq, nc, ncols = columns.shape
    if nc != 6 or columns.dtype != complex or not columns.flags.c_contiguous:
        raise ValueError('expected contiguous complex six-channel sources')
    energies = np.ascontiguousarray(energies, dtype=float)
    if energies.shape != (2,):
        raise ValueError('expected both bound-state energies')
    g = np.empty(plan.dim, dtype=complex)
    x = np.empty((plan.dim, ncols), dtype=complex)
    ws, matrix = ct.c_void_p(), ct.c_void_p()
    call(dll.xb_ws_create, handle, ct.byref(ws))
    try:
        call(dll.track_matrix, handle, ws, plan, Cplx(z.real, z.imag), nq, plan.dim, ncols,
             columns.ctypes.data, energies.ctypes.data, g.ctypes.data, x.ctypes.data, ct.byref(matrix))
        a = _view(matrix, plan.dim**2).reshape(plan.dim, plan.dim)
        # A is row major. Factor its transpose in place, solve with A.
        lu = lu_factor(a.T, overwrite_a=True, check_finite=False)
        j = (x.T * g) @ lu_solve(lu, x, trans=1, check_finite=False)
        if not with_det:
            return j
        piv = lu[1]
        swaps = np.count_nonzero(piv != np.arange(piv.size))
        diagonal = np.diagonal(lu[0])
        mag = np.abs(diagonal)
        logabs = float(np.sum(np.log(mag)))
        sign = (-1.0)**swaps * np.prod(diagonal / mag)
        return j, sign, logabs
    finally:
        dll.xb_ws_destroy(ws)

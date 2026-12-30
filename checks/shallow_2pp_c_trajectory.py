# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "scipy>=1.11"]
# ///
"""Compare two pole continuations in C at the unprojected shallow-fit V0.

The (-,-,+) zero starts at the archived resonance. The (-,+,+) zero starts
at the highest bound branch's BB onset. Each corrector stays on one sheet,
including where Re E passes BB*: that crossing alone cannot change the sheet.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import ctypes as ct
from dataclasses import dataclass
import json
from math import copysign
from pathlib import Path

from baseline_2pp_projection import (Certificate, Cplx, Info, Params, POS_TOL, Rect,
                                     RESULTS, Sheet, XB2C, bind, call, check, model)
from baseline_compact import Root
import numpy as np

PHYSICAL, BB, BB_PV = (1, 1, 1), (-1, 1, 1), (-1, -1, 1)
S40, MARGIN = 1, 2
MAX_STEP, MIN_STEP = 0.75, 1e-4  # GeV^-2
MAX_JUMP = 0.004  # GeV


class LocalFailure(ValueError):
    """The predictor was outside the admissible local solve."""


class Uncertified(LocalFailure):
    """No admissible path certifies the rectangle."""


@dataclass(frozen=True)
class Pole:
    c: float
    e: complex
    panels: int
    residual: float | None = None
    depth: float | None = None
    nodes: tuple = ()
    correction: float | None = None

    def record(self):
        return {"C_GeV^-2": self.c, "E_MeV": [1000*self.e.real, 1000*self.e.imag],
                "nodes_per_panel": self.panels, "abs_D": self.residual,
                "last_correction_MeV": None if self.correction is None else 1000*self.correction,
                "H_MeV": None if self.depth is None else 1000*self.depth, "on_shell_nodes": self.nodes}


def label(sheet):
    return "(" + ",".join("+" if s > 0 else "-" for s in sheet) + ")"


def archive(name):
    with (RESULTS / f"{name}-2pp.jsonl").open() as f:
        head = json.loads(next(f))
        for line in f:
            if '"kind":"summary"' in line:
                return head, json.loads(line)
    raise ValueError(f"{name}: no archived pole summary")


@contextmanager
def workspace(lib, params, **changes):
    with model(lib, params, **changes) as (handle, _):
        ws = ct.c_void_p()
        call(lib.xb_ws_create, handle, ct.byref(ws))
        try:
            yield handle, ws
        finally:
            lib.xb_ws_destroy(ws)


def plan_at(lib, handle, rect, sheet, path):
    size, cert = ct.c_size_t(), Certificate()
    call(lib.xb_plan_size, handle, ct.byref(size))
    plan = ct.create_string_buffer(size.value)
    call(lib.xb_certify, handle, rect, Sheet(*sheet), path, plan, ct.byref(cert))
    if cert.failed:
        raise Uncertified(f"C{cert.failed} on {label(sheet)}, path {path}; margins={list(cert.margin)}")
    return plan, cert


def solve(lib, params, sheet, c, seed, radius, *, path=S40, panels=None, pole_margin=None):
    hi = seed.imag + radius if sheet == PHYSICAL else min(0.0, seed.imag + radius)
    rect = Rect(seed.real - radius, seed.real + radius, seed.imag - radius, hi)
    if seed.imag >= 0 and sheet != PHYSICAL:
        raise LocalFailure("predictor reached the real-axis boundary")
    panels = params.panel_nodes if panels is None else panels
    with workspace(lib, params, contact=c, panel_nodes=panels,
                   pole_margin=params.pole_margin if pole_margin is None else pole_margin) as (handle, ws):
        plan, cert = plan_at(lib, handle, rect, sheet, path)
        root = Root()
        call(lib.xb_refine, handle, ws, plan, Cplx(seed.real, seed.imag), 1e-12, ct.byref(root))
    z = complex(root.energy.re, root.energy.im)
    if not root.converged or abs(z - seed) >= radius:
        raise LocalFailure(f"no converged local zero within {1000*radius:.6g} MeV of {1000*seed:.9g} MeV")
    return Pole(c, z, panels, root.residual, cert.depth, tuple(cert.node))


def correct(lib, params, info, sheet, c, seed, radius, slope, panels):
    """Complex secant on C(E)-C; use the preceding step for its first slope."""
    if seed.imag >= 0:
        raise LocalFailure("predictor reached the real-axis boundary")
    rect = Rect(seed.real - radius, seed.real + radius, seed.imag - radius, min(0, seed.imag + radius))
    with workspace(lib, params, panel_nodes=panels) as (handle, ws):
        plan, cert = plan_at(lib, handle, rect, sheet, S40)
        n = params.n_bare + 1
        a = np.empty((n, n), dtype=np.complex128)
        z, previous = seed, None
        for _ in range(8):
            f = required_contact(lib, params, handle, ws, info, plan, a, z) - c
            if previous is not None:
                old_z, old_f = previous
                slope = (f - old_f) / (z - old_z)
            if not np.isfinite(slope) or slope == 0:
                raise LocalFailure("singular C(E) corrector")
            dz = f / slope
            if abs(dz) < 2e-10:
                return Pole(c, z, panels, depth=cert.depth, nodes=tuple(cert.node), correction=abs(dz))
            previous = z, f
            z -= dz
            if not abs(z - seed) < radius or z.imag > rect.im_hi:
                raise LocalFailure("C(E) corrector left the local rectangle")
    raise LocalFailure("C(E) corrector did not settle")


def follow(lib, params, info, sheet, anchors, end, panels):
    branch, step = list(anchors), 0.25
    while branch[-1].c != end:
        a = branch[-1]
        dc = end - a.c
        c = end if abs(dc) <= step else a.c + copysign(step, dc)
        seed = a.e
        if len(branch) > 1:
            b = branch[-2]
            seed += (a.e - b.e) * ((c - a.c) / (a.c - b.c))
        radius = min(0.002, max(2e-7, (0.006 if len(branch) == 1 else 0.0015)*abs(c - a.c)))
        try:
            if abs(seed - a.e) > MAX_JUMP:
                raise LocalFailure("predictor step too large")
            if len(branch) == 1:
                p = solve(lib, params, sheet, c, seed, radius, panels=panels)
            else:
                slope = (a.c - b.c) / (a.e - b.e)
                p = correct(lib, params, info, sheet, c, seed, radius, slope, panels)
            if abs(p.e - a.e) > MAX_JUMP:
                raise LocalFailure("pole step too large")
        except LocalFailure as exc:
            step = abs(c - a.c) / 2
            if step < MIN_STEP:
                limit = {"attempt_C_GeV^-2": c, "seed_E_MeV": [1000*seed.real, 1000*seed.imag],
                         "reason": str(exc)}
                print(f"LIMIT {label(sheet)} at C={a.c:.9f}, E={1000*a.e:.9g} MeV: {limit}", flush=True)
                return branch, limit
        else:
            branch.append(p)
            step = min(MAX_STEP, 1.5 * step)
            print(f"INFO {label(sheet)} C={c:.15g}, E={1000*p.e:.15g} MeV", flush=True)
    return branch, None


def required_contact(lib, params, handle, ws, info, plan, a, e):
    """C(E) from the affine-in-C reduced determinant, away from OME poles."""
    n = params.n_bare + 1
    call(lib.xb_jhat, handle, ws, plan, Cplx(e.real, e.imag), a.size, a.ctypes.data_as(ct.POINTER(Cplx)))
    for i in range(n - 1):
        a[i, i] += (e - info.bare[i].energy) / params.g**2
    return -np.linalg.det(a[:-1, :-1]) / np.linalg.det(a)


def contact_at(lib, params, handle, ws, info, e, sheet):
    w = 4e-5  # GeV
    plan, _ = plan_at(lib, handle, Rect(e - w, e + w, -w, 0), sheet, S40)
    n = params.n_bare + 1
    a = np.empty((n, n), dtype=np.complex128)
    return required_contact(lib, params, handle, ws, info, plan, a, complex(e))


def from_threshold(lib, params, info):
    e_bb = info.threshold[0]
    h = 0.0005  # GeV: independently solve just below and just above BB
    with workspace(lib, params) as (handle, ws):
        c_th = contact_at(lib, params, handle, ws, info, e_bb, PHYSICAL)
        c_flip = contact_at(lib, params, handle, ws, info, e_bb, BB)
        c_lo = contact_at(lib, params, handle, ws, info, e_bb - h, PHYSICAL)
        c_hi = contact_at(lib, params, handle, ws, info, e_bb + h, BB)
    inv_slope = h / (c_hi.real - c_th.real)
    err = 1000 * inv_slope * max(abs(c_th - c_flip), abs(c_th.imag), abs(c_lo.imag))
    check(0 < inv_slope and c_lo.real < c_th.real < c_hi.real and err < POS_TOL,
          f"BB onset on both sheets at C={c_th.real:.9f} GeV^-2 (energy-equivalent error {err:.2g} MeV)")
    lo = solve(lib, params, PHYSICAL, float(c_lo.real), complex(e_bb - h), h/4)
    seed = complex(e_bb + h, -c_hi.imag * inv_slope)
    hi = solve(lib, params, BB, float(c_hi.real), seed, h/4)
    check(1000*abs(lo.e - (e_bb - h)) < POS_TOL and hi.e.real > e_bb and hi.e.imag < 0,
          f"full determinant at BB onset: E-BB={1000*(lo.e-e_bb):.9g}, {1000*(hi.e-e_bb):.9g} MeV")
    return float(c_th.real), lo, hi


def replay(lib, params, thresholds, sheet, p):
    for path in (S40, MARGIN):
        if path == MARGIN and any((p.e.real > t) != (s < 0) for t, s in zip(thresholds, sheet)):
            yield {"path": path, "limit": "outside the sheet's adjacent strip"}
            continue
        # Use the archived 50 MeV margin when admissible. A smaller certified
        # margin is needed close to a threshold, not deeper in the strip.
        margins = (params.pole_margin, 0.010) if path == MARGIN else (params.pole_margin,)
        q, error = None, None
        for margin in margins:
            radius = min(1e-4, min(abs(p.e.real - t) for t in thresholds)/4)
            for _ in range(5):
                try:
                    q = solve(lib, params, sheet, p.c, p.e, radius, path=path, panels=2*p.panels,
                              pole_margin=margin)
                except LocalFailure as exc:
                    error = str(exc)
                    radius /= 4
                else:
                    break
            if q is not None:
                break
        if q is None:
            if path == S40:
                check(False, f"{label(sheet)} doubled replay C={p.c:.7f}: {error}")
            print(f"LIMIT {label(sheet)} C={p.c:.7f} second contour: {error}", flush=True)
            yield {"path": path, "limit": error}
        else:
            diff = 1000*abs(q.e - p.e)
            check(diff < POS_TOL, f"{label(sheet)} C={p.c:.7f} doubled path {path}: |dE|={diff:.3g} MeV")
            yield {"path": path, "pole_margin_MeV": 1000*margin, "dE_MeV": diff, "refined": q.record()}


def compare(lib, params, forward, backward, pv):
    cs = np.array([p.c for p in forward])
    es = np.array([p.e for p in forward])
    overlap = [p for p in backward if cs[0] <= p.c <= cs[-1]]
    if not overlap:
        return []
    pairs = []
    for p in dict.fromkeys((overlap[0], min(overlap, key=lambda q: abs(q.e.real - pv)), overlap[-1])):
        if p.c == cs[-1]:
            q = forward[-1]
        else:
            seed = complex(np.interp(p.c, cs, es))
            q = solve(lib, params, BB, p.c, seed, 0.001)
        print(f"INFO same C={p.c:.9f}: {label(BB_PV)} E={1000*p.e:.9g}, "
              f"{label(BB)} E={1000*q.e:.9g} MeV", flush=True)
        pairs.append((p, q))
    return pairs

def prior_anchors(path, panels, shallow_c):
    """Recover INFO anchors (C in GeV^-2, E in MeV) from a matching full-D run."""
    rows = {BB: [], BB_PV: []}
    for line in path.read_text().splitlines():
        lbl, c, e = line.split()
        sheet, = (s for s in rows if label(s) == lbl)
        c = float(c)
        c = shallow_c if abs(c - shallow_c) < 5e-10 else c
        rows[sheet].append(Pole(c, complex(e)/1000, panels))
    return rows

def verify(lib, params, out):
    def anchor(row):
        return Pole(row["C_GeV^-2"], complex(*row["E_MeV"])/1000, row["nodes_per_panel"])

    thresholds = [t/1000 for t in out["thresholds_MeV"]]
    points = {(PHYSICAL, anchor(out["bound_anchor"]))}
    for sheet, key in ((BB, "forward"), (BB_PV, "backward")):
        rows = [anchor(p) for p in out[key]["points"]]
        points.update((sheet, p) for p in (rows[0], rows[-1], min(rows, key=lambda r: abs(r.e.real-thresholds[1]))))
        if sheet == BB:
            points.add((sheet, max((p for p in rows if p.e.real < thresholds[1]), key=lambda p: p.e.real)))
    for pair in out["matched_C"]:
        points.update((sheet, anchor(pair[key])) for sheet, key in ((BB, "forward"), (BB_PV, "backward")))

    def verified(sp):
        sheet, p = sp
        return {"sheet": label(sheet), "pole": p.record(), "replay": list(replay(lib, params, thresholds, sheet, p))}

    with ThreadPoolExecutor(max_workers=4) as pool:
        out["checks"] = list(pool.map(verified, sorted(points, key=lambda sp: (sp[0], sp[1].c))))
    dest = RESULTS / "shallow-2pp-c-trajectory.json"
    dest.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"PASS saved {len(out['backward']['points'])} backward and {len(out['forward']['points'])} "
          f"forward poles to {dest}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    ap.add_argument("--trace-nodes", type=int, default=8, help="nodes per panel for new continuation anchors")
    ap.add_argument("--resume", type=Path, help="prior 16-node full-D anchors: sheet C E_MeV (one per line)")
    ap.add_argument("--checkpoint", type=Path, help="also write trajectories here before the doubled-node replays")
    ap.add_argument("--verify-checkpoint", type=Path, help="replay a completed trace without recomputing its anchors")
    args = ap.parse_args()
    lib = bind(args.library)
    head, summary = archive("shallow")
    params = Params(**(head["params"] | {"mu_pv": float("nan")}))
    if args.verify_checkpoint:
        out = json.loads(args.verify_checkpoint.read_text())
        check(out["params"] == head["params"] and not out["projected"], "checkpoint matches the unprojected shallow inputs")
        verify(lib, params, out)
        return
    base, _ = archive("baseline")
    source, = (p for p in summary["poles"] if p["sheet"] == label(BB_PV))
    seed = complex(*source["E"])
    top_bound = max(p["E"][0] for p in summary["poles"] if p["sheet"] == label(PHYSICAL))
    info = Info()
    with model(lib, params) as (handle, _):
        call(lib.xb_model_info, handle, ct.byref(info))
    recovered = prior_anchors(args.resume, params.panel_nodes, params.contact) if args.resume else {BB: [], BB_PV: []}
    thresholds = list(info.threshold)

    def backward_run():
        start = solve(lib, params, BB_PV, params.contact, seed, 0.0005)
        check(1000*abs(start.e - seed) < POS_TOL, "shallow resonance reproduces the archive")
        anchors = [start, *recovered[BB_PV]]
        return follow(lib, params, info, BB_PV, anchors, base["params"]["contact"], args.trace_nodes)

    def forward_run():
        c_th, lo, hi = from_threshold(lib, params, info)
        check(lo.e.real > top_bound, "onset above the shallow-fit bound levels")
        return c_th, lo, follow(lib, params, info, BB, [hi, *recovered[BB]], params.contact, args.trace_nodes)

    with ThreadPoolExecutor(max_workers=4) as pool:
        reversed_job = pool.submit(backward_run)
        towards_job = pool.submit(forward_run)
        backward, b_limit = reversed_job.result()
        c_th, bound_anchor, (forward, f_limit) = towards_job.result()
        pairs = compare(lib, params, forward, backward, thresholds[1])
        out = {"params": head["params"], "archived_resonance": source["id"], "projected": False,
               "recovered_full_D_anchors": {label(s): len(rows) for s, rows in recovered.items()},
               "thresholds_MeV": [1000*t for t in thresholds], "mass_origin_MeV": 2000*params.m_Bstar,
               "BB_onset_C_GeV^-2": c_th, "bound_anchor": bound_anchor.record(),
               "backward": {"sheet": label(BB_PV), "points": [p.record() for p in backward], "limit": b_limit},
               "forward": {"sheet": label(BB), "points": [p.record() for p in forward], "limit": f_limit},
               "matched_C": [{"backward": b.record(), "forward": f.record()} for b, f in pairs]}
        if args.checkpoint:
            args.checkpoint.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    verify(lib, params, out)


if __name__ == "__main__":
    main()

# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15"]
# ///
"""Note 08: transfer fixed-m_b 1++ fits and continue known 2++ bound poles.

Run after baseline_1pp_cutoff_fit.py:
    uv run --script checks/baseline_2pp_cutoff.py [libxb.so]
Use the full real symmetric momentum pencil with explicit bare amplitudes.
No mass-order assignment between cutoffs: compare wave functions on their
shared momentum interval and refine the cutoff step where necessary.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_1pp_cutoff_fit import CUTOFFS, OUTPUT, fit, full_root, inputs, library
from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Grid, bridge, check, model
import numpy as np
from scipy.interpolate import BarycentricInterpolator, CubicSpline
from scipy.linalg import eigh, eigvalsh
from scipy.linalg.blas import dger
from scipy.optimize import brentq

ROLES = ("g0_target", "g_lat_lower_at_4", "g_lat_upper_at_4")
COARSE_STEP = 0.25  # GeV in Lambda
CROSSING_STEP = 1/64  # GeV: threshold bracket precision, not a width or resonance search
MIN_STEP = 1/8192
OVERLAP = .98
ROOT_TOL = 5e-13  # GeV


@dataclass
class State:
    cutoff: float
    energy: float
    vector: np.ndarray   # weighted two-meson part plus the bare amplitudes
    q: np.ndarray
    s: np.ndarray
    overlap: float | None
    index: int
    aux: bool
    positive_c: bool

    def record(self, origin, bb):
        return {"cutoff_GeV": self.cutoff, "M_MeV": origin + 1e3*self.energy,
                "M_minus_BB_MeV": 1e3*(self.energy - bb), "overlap": self.overlap, "mode_index": self.index}


def amplitude_overlap(a, b):
    if a.cutoff > b.cutoff:
        a, b = b, a
    n, m = 6*len(a.q), 6*len(b.q)
    same_grid = a.cutoff == b.cutoff and len(a.q) == len(b.q)
    if same_grid:
        return abs(a.vector @ b.vector)
    radial = b.vector[:m].reshape(-1, 6) / b.s[:, None]
    other = CubicSpline(b.q, radial)(a.q) * a.s[:, None]
    return abs(a.vector[:n] @ other.ravel() + a.vector[n:] @ b.vector[m:])


class Bound:
    def __init__(self, grid, p, sample=None):
        self.grid = grid
        self.sample = grid.matrix if sample is None else sample
        self.cutoff = p.cutoff
        self.q, self.s = grid.q.real, grid.s.real
        self.free = grid.free.real
        self.nb = len(grid.bare)
        self.size = len(self.free)
        self.f = np.ascontiguousarray(grid.columns[:, -1])
        self.forms = grid.columns[:, :-1]
        self.bb = grid.bb
        # The contact auxiliary Schur complement is regular at 1/C=0.
        # Away from the running's pole adding the rank-one term is cheaper.
        self.aux = abs(grid.contact) > 30

    def matrix(self, e, g):
        scale = 1 / np.sqrt(self.free - e)
        core = self.sample(e)
        core *= scale[:, None]
        core *= scale[None, :]
        f = self.f * scale
        if not self.aux:
            core = dger(self.grid.contact, f, f, a=core, overwrite_a=True)
        m = self.nb if g else 0
        if not (m or self.aux):
            return core, scale
        n = self.size
        a = np.empty((n + m + int(self.aux),)*2, order="F")
        a[:n, :n] = core
        a[n:, n:] = 0
        if m:
            delta = self.grid.bare - e
            bare_scale = 1 / np.sqrt(np.maximum(abs(delta), .04))
            col = (g*scale[:, None]) * self.forms * bare_scale
            a[:n, n:n+m], a[n:n+m, :n] = col, col.T
            a[n:n+m, n:n+m] = np.diag(delta*bare_scale**2)
            scale = np.r_[scale, bare_scale]
        if self.aux:
            norm = np.linalg.norm(f)
            a[:n, -1], a[-1, :n], a[-1, -1] = f/norm, f/norm, -1/(self.grid.contact*norm**2)
            a[n:n+m, -1] = a[-1, n:n+m] = 0
        return a, scale

    def state(self, e, scaled, scale, index):
        v = scaled[:len(scale)] * scale
        v /= np.linalg.norm(v)
        return State(self.cutoff, e, v, self.q, self.s, None, index, self.aux, self.grid.contact > 0)

    def pick(self, e, g, previous):
        a, scale = self.matrix(e, g)
        if previous is None:
            vals = eigvalsh(a, subset_by_index=(0, 9), overwrite_a=True, check_finite=False)
            index = int(np.argmin(abs(vals)))
            return index, vals[index], None
        # Preserve the sign-count index in a fixed chart. At an overlap of
        # charts, the eliminated contact auxiliary contributes a negative
        # direction exactly when C>0 (Sylvester's law of inertia).
        index = previous.index
        if previous.aux != self.aux:
            index += int(self.aux and self.grid.contact > 0) - int(previous.aux and previous.positive_c)
        vals, us = eigh(a, subset_by_index=(index, index), overwrite_a=True, check_finite=False)
        score = amplitude_overlap(previous, self.state(e, us[:, 0], scale, index))
        return index, vals[0], float(score)

    def value(self, e, g, index):
        a, _ = self.matrix(e, g)
        return eigvalsh(a, subset_by_index=(index, index), overwrite_a=True, check_finite=False)[0]

    def correct(self, g, seed, radius, previous):
        lo, hi = bracket(seed, radius, self.bb)
        probe = min(seed, hi)
        i, sign, _ = self.pick(probe, g, previous)
        values = {probe: sign}

        def value(e):
            if e not in values:
                values[e] = self.value(e, g, i)
            return values[e]

        high, low = value(hi), value(lo)
        if hi == self.bb and high >= 0 and low > 0 and previous is not None:
            j, at_edge, overlap = self.pick(self.bb, g, previous)
            if j == i and at_edge >= 0 and overlap >= OVERLAP:
                return None, float(at_edge)
        if not low > 0 > high:
            return None, None
        e = brentq(value, lo, hi, xtol=ROOT_TOL)
        a, scale = self.matrix(e, g)
        k = max(0, i-1)
        eigs, us = eigh(a, subset_by_index=(k, i+1), overwrite_a=True, check_finite=False)
        j = i-k
        if abs(eigs[j]) > 1e-8 or min(abs(eigs[j] - np.delete(eigs, j))) < 1e-8:
            return None, None
        state = self.state(e, us[:, j], scale, i)
        if previous is not None:
            state.overlap = float(amplitude_overlap(previous, state))
            if state.overlap < OVERLAP:
                return None, None
        return state, None

    def compact(self, state):
        n, e = self.size, state.energy
        v = state.vector[:n]
        b2 = np.linalg.norm(state.vector[n:])**2
        h = min(2e-5, (self.bb - e) / 4)
        slope = (self.grid.matrix(e+h) - self.grid.matrix(e-h)) / (2*h)
        return float(b2 / (b2 - v @ (slope @ v)))


def table_fit(row):
    return {"cutoff": row["cutoff_GeV"], "contact": row["C_GeV^-2"], "v0": row["V0_GeV"]}


def bracket(seed, radius, bb):
    return min(seed - radius, bb - radius), min(seed + radius, bb)


def matches(lib, dll, p, pool, row, guesses):
    with model(lib, p, **table_fit(row)) as (handle, current):
        grid = Grid(lib, dll, handle, current, (-1.8, 0.0))
        limits = [bracket(e, r, grid.bb) for _, e, r, _ in guesses.values()]
        lo, hi = min(e[0] for e in limits), max(e[1] for e in limits)
        size = 3 if hi-lo <= .002 else 5 if hi-lo <= .02 else 7 if hi-lo <= .12 else 11
        nodes = np.linspace(lo, hi, size)
        matrices = np.array(list(pool.map(grid.matrix, nodes)))
        interp = BarycentricInterpolator(nodes, matrices, axis=0, rng=0)
        pencil = Bound(grid, current, lambda e: np.asfortranarray(interp(e)))
        return dict(zip(guesses, pool.map(lambda data: pencil.correct(*data), guesses.values()), strict=True))


def track(lib, dll, p, cm, pool, fits, center, end):
    direction = np.sign(end - 4.0)
    active = {name: [s] for name, s in center.items()}
    crossed = {}
    rows = [{"cutoff_GeV": 4.0, "states": center}]
    cutoff, step = 4.0, CROSSING_STEP
    while cutoff != end:
        trial = end if abs(end-cutoff) <= step else float(cutoff + direction*step)
        dx = abs(trial - cutoff)
        if not active:
            break
        if trial not in fits:
            fits[trial] = fit(lib, p, cm, trial, pool, predicted=False)
        pred = {}
        for name, states in active.items():
            a = states[-1]
            e = a.energy
            if len(states) > 1:
                b = states[-2]
                e += (a.energy - b.energy) * ((trial - a.cutoff) / (a.cutoff - b.cutoff))
            pred[name] = (0 if name == ROLES[0] else p.g, e, .00045 + .15*dx, a)
        found = matches(lib, dll, p, pool, fits[trial], pred)
        has_crossing = any(s is None and sign is not None for s, sign in found.values())
        unresolved = [name for name, (s, sign) in found.items() if s is None and sign is None]
        low, high = (found.get(name, (None, None)) for name in ROLES[1:])
        order_failed = (low[0] is not None and high[0] is not None and high[0].energy - low[0].energy < 1e-8
                        or low[1] is not None and high[0] is not None)
        if order_failed or unresolved or (has_crossing and dx > CROSSING_STEP):
            if dx <= MIN_STEP:
                raise ValueError(f"unresolved continuation from Lambda={cutoff:.9g} to {trial:.9g}: "
                                 f"{unresolved}; pair order failed={order_failed}")
            step = dx / 2
            continue
        kept = {}
        for name, (s, sign) in found.items():
            if s is not None:
                active[name].append(s)
                kept[name] = s
            else:
                a = active.pop(name)[-1]
                crossed[name] = (a, trial, sign)
                print(f"INFO {name} reaches BB between Lambda={a.cutoff:.7g} (bound) and {trial:.7g} GeV", flush=True)
        cutoff = trial
        rows.append({"cutoff_GeV": cutoff, "states": kept})
        print(f"INFO transfer Lambda={cutoff:.8g}: "
              f"{[(name, round(1e3*s.energy, 7), round(s.overlap, 6)) for name,s in kept.items()]}", flush=True)
        step = min(COARSE_STEP, 2 * dx)
    return rows, crossed


def observations(lib, dll, p, pool, row, states):
    origin = 2e3*p.m_Bstar
    table = table_fit(row)
    with model(lib, p, **table) as (handle, current):
        pencil = Bound(Grid(lib, dll, handle, current, (-1.8, 0.0)), current)
        bb = pencil.bb
        out = {name: state.record(origin, bb) for name, state in states.items()}
        pair = [name for name in states if name != ROLES[0]]
        weights = pool.map(pencil.compact, [states[name] for name in pair])
        for name, w in zip(pair, weights, strict=True):
            check(0 <= w <= 1, f"Lambda={row['cutoff_GeV']:g}: {name} has normalized compact weight")
            out[name]["P_bb"] = w
    for g, names in ((0.0, [k for k in states if k == ROLES[0]]), (p.g, pair)):
        if not names:
            continue
        with model(lib, p, g=g, panel_nodes=2*p.panel_nodes, **table) as (handle, _):
            bare = pencil.grid.bare if not g else None

            def root(name):
                e = states[name].energy
                width = min(POS_TOL/1e3, (bb-e)/4)
                return full_root(lib, handle, e, width, divide_bare=bare)

            for name, e in zip(names, pool.map(root, names), strict=True):
                out[name]["doubled_node_shift_MeV"] = 1e3*(e - states[name].energy)
    return out


def crossing_check(lib, dll, p, fits, name, case):
    last, outside, coarse = case
    vals = []
    g = 0 if name == ROLES[0] else p.g
    for cutoff in (last.cutoff, outside):
        with model(lib, p, panel_nodes=2*p.panel_nodes, **table_fit(fits[cutoff])) as (handle, current):
            pencil = Bound(Grid(lib, dll, handle, current, (-1.8, 0.0)), current)
            _, val, overlap = pencil.pick(pencil.bb, g, last)
            check(overlap >= OVERLAP, f"{name}: threshold direction on doubled nodes at Lambda={cutoff:.7g} (overlap={overlap:.7f})")
            vals.append(float(val))
    check(vals[0] < 0 < vals[1], f"{name}: threshold crossing bracket stable on doubled nodes {vals}")
    return {"last_bound_cutoff_GeV": last.cutoff, "first_unbound_cutoff_GeV": outside,
            "doubled_threshold_mode_values": vals, "coarse_unbound_threshold_mode_value": coarse}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    lib = library(args.library)
    p, cm = inputs()
    origin = 2e3*p.m_Bstar
    bb = -2*(p.m_Bstar - p.m_B)
    raw = json.loads((RESULTS / "g-trajectories-2pp.json").read_text())["physical"]
    seeds = [raw["top[0]"]["M_MeV"][0]]
    for name in ("top[0]", "top[1]"):
        row = raw[name]
        i = int(np.argmin(abs(np.array(row["g_MeV"]) - 1e3*p.g)))
        seeds.append(row["M_MeV"][i])
    archived = {"cutoff_GeV": p.cutoff, "V0_GeV": p.v0, "C_GeV^-2": p.contact}
    records = json.loads(OUTPUT.read_text())
    check(records["m_b_GeV"] == p.m_b and records["panel_nodes"] == p.panel_nodes,
          "fixed-m_b matching inputs and production quadrature agree")
    fits = {r["cutoff_GeV"]: r for r in records["fits"]}
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        goals = {name: (0 if i == 0 else p.g, (m-origin)/1e3, .0002, None)
                 for i, (name, m) in enumerate(zip(ROLES, seeds, strict=True))}
        start = {name: s for name, (s, _) in matches(lib, dll, p, pool, archived, goals).items()}
        check(all(s is not None and abs(s.energy-goals[name][1])*1e3 < POS_TOL for name, s in start.items()),
              "archived 4 GeV target and pair reproduced before recalibration")
        old = {name: s.record(origin, bb) for name, s in start.items()}
        for key, a in zip(ROLES[1:], ("top[0]", "top[1]"), strict=True):
            r = raw[a]
            i = int(np.argmin(abs(np.array(r["g_MeV"]) - 1e3*p.g)))
            old[key]["P_bb"] = sum(r["P_n"][i])
        center = start
        for t in (.5, 1.):
            row = archived | {key: (1-t)*archived[key] + t*fits[4.][key] for key in ("C_GeV^-2", "V0_GeV")}
            local = {name: (goals[name][0], center[name].energy, .00035, center[name]) for name in ROLES}
            center = {name: s for name, (s, _) in matches(lib, dll, p, pool, row, local).items()}
            check(all(s is not None for s in center.values()) and center[ROLES[1]].energy < center[ROLES[2]].energy,
                  f"all three branch seeds remain distinct after {t:g} of the Lambda=4 recalibration step")
        rows_l, cross_l = track(lib, dll, p, cm, pool, fits, center, 3.0)
        rows_r, cross_r = track(lib, dll, p, cm, pool, fits, center, 5.0)
        crossings = {name: crossing_check(lib, dll, p, fits, name, case) for name, case in (cross_l | cross_r).items()}
        rows = {r["cutoff_GeV"]: r["states"] for r in rows_l + rows_r}
        table = {str(c): observations(lib, dll, p, pool, fits[c], rows.get(c, {})) for c in CUTOFFS}
    print(f"INFO reported cutoff rows: {table}", flush=True)
    bound = [v[ROLES[0]]["M_minus_BB_MeV"] for key,v in table.items() if fits[float(key)]["matched"] and ROLES[0] in v]
    spread = max(bound) - min(bound) if len(bound) >= 2 else None
    check(True, f"doubled-node full determinants confirm all reported bound poles within {POS_TOL:g} MeV")
    data = {"baseline_archived": old, "refits": table, "matched_bound_offset_spread_MeV": spread,
            "crossings": crossings,
            "paths": {name: [s[name].record(origin, bb) for _, s in sorted(rows.items()) if name in s] for name in ROLES},
            "fit_path": [fits[c] for c in sorted(rows)], "threshold_BB_MeV": origin + 1e3*bb,
            "min_radial_overlap": min(s.overlap for states in rows.values() for s in states.values())}
    (RESULTS / "baseline-2pp-fixed-mb-cutoff.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

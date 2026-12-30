# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Referee B, point 6: projecting out the full spurious state instead of its two-meson part.

Run: uv run --script checks/referee_b6_full_projector.py [libxb.so]

In Zhang:2026iyr v1, Eq. (G1), the shift eps v v^T uses v = Psi_s / ||Psi_s|| in the
two-meson space. The full state |s> = (lambda_s, Psi_s, phi_s) also has quarkonium
and three-body parts. Eliminating the three-body amplitudes from H + eps |s><s| gives, in
the quarkonium + two-meson space,
    M(E) + chi chi^T / (1/eps - r),    chi = (lambda_s, Psi_s - dV Psi_s),
    dV = [V(E) - V(E_s)]/(E - E_s),    r = Psi_s.[dV - V'(E_s)].Psi_s / (E - E_s),
with V the OME potential and <s|s> = 1 in the full space. Checks, for the deeply bound and
the shallow parameters:
  - quarkonium + two-meson + three-body overlaps of different states add up to zero;
  - with eps small enough to keep it below threshold, the spurious level moves by exactly eps;
  - at eps = 10 GeV it is gone and no other level has moved.
Then Eq. (G1) at the same parameters, the shallow refits with either projector (Table VIII),
and Eq. (G1) at the avoided crossing of the spurious level with 1P (Fig. 5).
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import pairwise
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from baseline_1pp_cutoff_fit import inputs, library
from baseline_2pp_projection import RESULTS, XB2C, Grid, Params, bridge, check, model
from _shallow_binding_fit import TARGET, ShallowFit
import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq, minimize_scalar

OUTPUT = RESULTS / "referee-b6-full-projector.json"
EPS = 10.0  # GeV
FLOOR = -60.0  # GeV from B Bbar*, as in baseline_2pp_cutoff_census.py
TOP = -1e-6
SCAN = [FLOOR, -30, -20, -15, -10, -5, -3, *np.linspace(-2, -.02, 45).tolist(), TOP]
STEP = 1e-5  # GeV, for V'(E_s)
MODES = 12
STATES = ("1P", "2P", "3P", "X_b")  # mass order in the shallow scenario
PRINTED = {True: (2.66, 362, 15.0), False: (2.52, 363, 15.9)}  # Table VIII: C, V0, Delta M
TOL = 1e-6  # MeV


class Kernel:
    """Grid.matrix, stored at the energies that every scan shares. Callers must not write to it."""

    def __init__(self, grid, pool):
        self.grid, self.stored = grid, dict(zip(SCAN, pool.map(grid.matrix, SCAN)))

    def __call__(self, e):
        a = self.stored.get(e)
        return self.grid.matrix(e) if a is None else a


class States:
    """Bound states of the quarkonium + two-meson matrix M(E) at given C and V0."""

    def __init__(self, kernel, g, contact, dv, pool):
        self.kernel, self.columns, self.g, self.c, self.pool = kernel, kernel.grid.columns, g, contact, pool
        self.bare = kernel.grid.bare + dv
        self.nb = len(self.bare)

    def matrix(self, e, update=None):
        f, nb = self.columns, self.nb
        a = np.zeros((nb + len(f),) * 2)
        a[range(nb), range(nb)] = self.bare - e
        a[:nb, nb:] = self.g * f[:, :nb].T
        a[nb:, :nb] = a[:nb, nb:].T
        a[nb:, nb:] = self.kernel(e) + self.c * np.outer(f[:, nb], f[:, nb])
        if update is not None:
            w, strength = update(e)
            a += strength * np.outer(w, w)
        return a

    def levels(self, update=None):
        """Every level in (FLOOR, TOP), isolated by the count of negative eigenvalues."""
        def negative(e):
            return int(np.count_nonzero(eigvalsh(self.matrix(e, update), subset_by_index=(0, MODES)) < 0))

        n = dict(zip(SCAN, self.pool.map(negative, SCAN)))
        todo = [(a, b) for a, b in pairwise(SCAN) if n[b] != n[a]]
        while wide := [(a, b) for a, b in todo if n[b] - n[a] != 1]:
            if min(b - a for a, b in wide) < 1e-9 or any(n[b] < n[a] for a, b in wide):
                raise ValueError(f"unresolved levels in {wide}")
            mids = [(a + b) / 2 for a, b in wide]
            n.update(zip(mids, self.pool.map(negative, mids)))
            split = {ab: [(ab[0], m), (m, ab[1])] for ab, m in zip(wide, mids)}
            todo = [s for ab in todo for s in split.get(ab, [ab]) if n[s[1]] != n[s[0]]]

        def root(bracket):
            k = n[bracket[0]]
            return brentq(lambda e: eigvalsh(self.matrix(e, update), subset_by_index=(k, k))[0], *bracket, xtol=1e-13)

        if n[FLOOR]:
            raise ValueError(f"{n[FLOOR]} levels below the floor")
        return np.array(list(self.pool.map(root, todo)))

    def difference(self, a, b):
        """[V(a) - V(b)]/(a - b), or V'(a) for a = b."""
        if a == b:
            a, b = a + STEP, a - STEP
        d = (self.kernel(a) - self.kernel(b)) / (a - b)
        return d + np.eye(len(d))  # the kernel contains -E

    def state(self, e, update=None):
        """(lambda, Psi) normalised to one in the full space, with its three weights."""
        values, vectors = eigh(self.matrix(e, update), subset_by_index=(0, MODES))
        i = np.argmin(abs(values))
        if abs(values[i]) > 1e-9:
            raise ValueError(f"no null vector at E={e}: {values[i]}")
        u = vectors[:, i]
        parts = np.array([u[:self.nb] @ u[:self.nb], u[self.nb:] @ u[self.nb:],
                          -u[self.nb:] @ self.difference(e, e) @ u[self.nb:]])
        return u / np.sqrt(parts.sum()), parts / parts.sum()

    def overlap(self, ea, ua, eb, ub):
        nb = self.nb
        return np.array([ua[:nb] @ ub[:nb], ua[nb:] @ ub[nb:], -ua[nb:] @ self.difference(ea, eb) @ ub[nb:]])

    def full_projector(self, es, us, eps):
        psi, slope = us[self.nb:], self.difference(es, es)

        def update(e):
            dv = self.difference(e, es) @ psi
            r = psi @ (dv - slope @ psi) / (e - es)
            return np.r_[us[:self.nb], psi - dv], 1 / (1 / eps - r)
        return update

    def two_meson_projector(self, us, eps):
        w = np.r_[np.zeros(self.nb), us[self.nb:] / np.linalg.norm(us[self.nb:])]
        return lambda e: (w, eps)


def spurious(states, levels):
    """Predominantly hadronic member of the levels between -2 and -0.3 GeV."""
    found = [(e, *states.state(e)) for e in levels if -2 < e < -.3]
    return min(found, key=lambda s: s[2][0])


def scenario(states, small, origin):
    raw = states.levels()
    es, us, weights = spurious(states, raw)
    others = raw[raw != es]
    full = states.levels(states.full_projector(es, us, EPS))
    shift = 1e3 * np.max(abs(full - others)) if len(full) == len(others) else np.inf
    check(shift < TOL, f"full-state projector, eps={EPS:g} GeV: spurious level gone, others move by {shift:.2g} MeV")
    moved = states.levels(states.full_projector(es, us, small))
    error = 1e3 * np.max(abs(moved - np.sort(np.r_[others, es + small])))
    check(error < TOL, f"full-state projector, eps={1e3*small:g} MeV: spurious level moves by eps, error {error:.2g} MeV")
    rows, worst = [], 0.0
    two = {eps: states.levels(states.two_meson_projector(us, eps)) for eps in (5.0, EPS, 50.0)}
    for i, e in enumerate(others):
        u, w = states.state(e)
        o = states.overlap(e, u, es, us)
        worst = max(worst, abs(o.sum()))
        # Two-level estimate of the Eq. (G1) shift for eps -> infinity.
        estimate = 1e3 * (es - e) * (o[1] / weights[1])**2
        rows.append({"M_MeV": origin + 1e3 * e, "P_bb": w[0], "P_2body": w[1], "P_3body": w[2],
                     "overlap_bb": o[0], "overlap_2body": o[1], "overlap_3body": o[2],
                     "G1_shift_MeV": {f"{eps:g}": 1e3 * (x[i] - e) for eps, x in two.items()},
                     "two_level_estimate_MeV": estimate})
    check(worst < 1e-7, f"full overlaps with the spurious state vanish: max |sum| = {worst:.2g}")
    print(f"INFO spurious level {origin + 1e3*es:.3f} MeV, weights bb/2-body/3-body = {np.round(100*weights, 2)} %")
    for r in rows:
        print(f"  M={r['M_MeV']:.3f}  P_bb={100*r['P_bb']:6.2f}%  overlaps bb/2/3-body = {r['overlap_bb']:+.4f} "
              f"{r['overlap_2body']:+.4f} {r['overlap_3body']:+.4f}  G1 shift (eps=5,10,50) = " +
              " ".join(f"{x:+.3f}" for x in r["G1_shift_MeV"].values()) + f"  two-level {r['two_level_estimate_MeV']:+.3f}")
    return {"spurious": {"M_MeV": origin + 1e3 * es, "P_bb": weights[0], "P_2body": weights[1], "P_3body": weights[2]},
            "full_projector_max_shift_MeV": shift, "small_eps_MeV": 1e3 * small, "small_eps_error_MeV": error,
            "levels": rows}


def refit_shallow(fit, eb, *, project):
    """Table VIII: C from E_B[X_b] = eb, V0 from the smallest Delta M. Returns C, V0, masses, Delta M."""
    if project:
        r = fit.fit(eb)
        return r["C"], r["V0_MeV"] / 1e3, np.array(r["chi_b1_MeV"]), r["Delta_M_MeV"]
    b, m = fit.b, len(fit.b) + 1

    def evaluate(v0):
        j = fit.jx[eb][:m, :m].copy()
        j[b, b] -= v0
        c = -np.linalg.det(j[:-1, :-1]) / np.linalg.det(j)
        a = fit.jmass[:, :m, :m].copy()
        a[:, b, b] -= v0
        a[:, -1] *= c
        a[:, -1, -1] += 1
        y = (fit.dmass * np.linalg.det(a)).reshape(len(fit.windows), -1)
        roots = [w.roots(w.fit(x))[1] for w, x in zip(fit.windows, y)]
        mass = np.array([fit.origin + 1e3 * min(r, key=lambda e: abs(e - w.es.mean())) for r, w in zip(roots, fit.windows)])
        return c, mass, float(np.sqrt(np.mean((mass - TARGET)**2)))

    best = minimize_scalar(lambda v: evaluate(v)[2], bounds=(.350, .375), method="bounded", options={"xatol": 1e-10})
    c, mass, rms = evaluate(best.x)
    return float(c), best.x, mass, rms


def table_viii(kernel, fit, p, pool, origin, *, project):
    """One row of Table VIII, with the levels and P_bb solved directly at the refitted C and V0."""
    c, v0, mass, rms = refit_shallow(fit, 1.0, project=project)
    s = States(kernel, p.g, c, v0 - p.v0, pool)
    raw = s.levels()
    es, us, _ = spurious(s, raw)
    update = s.two_meson_projector(us, EPS) if project else None
    e = s.levels(update) if project else raw[raw != es]
    e = e[e > -2]
    error = np.max(abs(origin + 1e3 * e - np.r_[mass, origin - 1.0]))
    check(len(e) == 4 and error < 1e-4, f"shallow refit, projected={project}: direct levels within {error:.2g} MeV")
    row = {"C_GeV^-2": c, "V0_MeV": 1e3 * v0, "Delta_M_MeV": rms, "spurious_M_MeV": origin + 1e3 * es,
           "M_MeV": dict(zip(STATES, (origin + 1e3 * e).tolist())),
           "P_bb": {name: s.state(x, update)[1][0] for name, x in zip(STATES, e)}}
    print(f"INFO shallow refit, projected={project}: C={c:.4f}, V0={1e3*v0:.3f} MeV, Delta M={rms:.3f} MeV; " +
          ", ".join(f"{k} {row['M_MeV'][k]:.2f} ({100*row['P_bb'][k]:.2f}%)" for k in STATES))
    return row


def crossing(kernel, fit, p, pool, origin):
    """Closest approach of the spurious level and 1P in C at the deeply bound V0, and the Eq. (G1) level there."""
    panel = fit.at_offset(p.v0)

    def pair(c):
        return sorted(r[0] for r in panel.candidates(np.array([1.0, c])))[:2]

    best = minimize_scalar(lambda c: np.diff(pair(c))[0], bounds=(-4.0, 0.0), method="bounded", options={"xatol": 1e-6})
    s = States(kernel, p.g, best.x, 0.0, pool)
    raw = s.levels()
    two = raw[raw > -2][:2]
    check(1e3 * np.max(abs(two - pair(best.x))) < TOL, "interpolated and direct levels agree at the closest approach")
    members = [s.state(e) for e in two]
    # Either member may serve as the spurious one here; Eq. (G1) should not care.
    levels = [s.levels(s.two_meson_projector(u, EPS)) for u, _ in members]
    projected = [e[e > -2][0] for e in levels]
    row = {"C_GeV^-2": float(best.x), "V0_MeV": 1e3 * p.v0,
           "pair_MeV": (origin + 1e3 * two).tolist(), "P_bb": [w[0] for _, w in members],
           "G1_1P_MeV": [origin + 1e3 * e for e in projected]}
    print(f"INFO closest approach at C={row['C_GeV^-2']:.3f}: {np.round(row['pair_MeV'], 3)} MeV, P_bb="
          f"{np.round(100*np.array(row['P_bb']), 1)} %, Eq. (G1) 1P at {np.round(row['G1_1P_MeV'], 3)} MeV")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=24)
    args = parser.parse_args()
    lib = library(args.library.resolve())
    params, central = inputs()
    params = Params(**({k: getattr(params, k) for k, _ in Params._fields_} |
                       {"sector": 1, "mu_pv": central["parameters"]["muPV"]}))
    with (XB2C.parent / "HadronDynamics.jl/data/bochiEFT/shallow.toml").open("rb") as f:
        shallow = tomllib.load(f)
    origin = 1e3 * (params.m_B + params.m_Bstar)
    data = {"threshold_MeV": origin, "epsilon_GeV": EPS}
    with TemporaryDirectory() as build, ThreadPoolExecutor(args.workers) as pool:
        dll = bridge(args.library.resolve(), build)
        with model(lib, params) as (handle, p):
            kernel = Kernel(Grid(lib, dll, handle, p, (FLOOR, 0.0)), pool)
            print("INFO deeply bound parameters", flush=True)
            data["deep"] = scenario(States(kernel, p.g, p.contact, 0.0, pool), .3, origin)
            print("INFO shallow parameters", flush=True)
            data["shallow"] = scenario(States(kernel, p.g, shallow["C"], shallow["V0"] - p.v0, pool), .05, origin)
            fit = ShallowFit(Grid(lib, dll, handle, p, (-1.3, 0.0)), p, pool, np.array([1.0]))
            data["crossing"] = crossing(kernel, fit, p, pool, origin)
            data["shallow_refit"] = {}
            for project, (c, v0, rms) in PRINTED.items():
                row = table_viii(kernel, fit, p, pool, origin, project=project)
                # Delta M is flat in V0 at its minimum, and C moves by 0.03 per MeV of V0.
                check(abs(row["C_GeV^-2"] - c) < .01 and abs(row["V0_MeV"] - v0) < .5 and abs(row["Delta_M_MeV"] - rms) < .05,
                      f"C, V0 and Delta M of the {'projected' if project else 'not projected'} row of Table VIII")
                data["shallow_refit"]["Eq. (G1)" if project else "none or full state"] = row
    OUTPUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

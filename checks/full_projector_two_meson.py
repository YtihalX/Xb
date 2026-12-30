# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Note 09: the full spurious-state projector as a potential between two-meson states.

Run: uv run --script checks/full_projector_two_meson.py [libxb.so]

Here both the quarkonium and the three-body parts are eliminated, so the projector is
    V_spur(E) = F F^T / (1/eps - D),   F = [1 - dV] Psi_s,   D = Psi_s.[dV - V'(E_s)].Psi_s / (E - E_s),
    dV = [V(E) - V(E_s)]/(E - E_s),
with V the complete potential (quarkonium exchange + OME; the contact term drops out).
referee_b6_full_projector.py keeps the quarkonium amplitudes explicit instead; its stored
levels are the input. With A(E) = H(E) - E in the two-meson space, a level E solves
    s(E) = 1 + F^T A(E)^-1 F / (1/eps - D) = 0,
and stays where it is without projection if F^T Psi = 0 there. Checked for the deeply bound
and the shallow parameters:
  - F^T Psi_a = 0 for every physical state, and D from V equals D from the quarkonium amplitudes;
  - the spurious level moves to E_s + eps;
and, for comparison, how far the physical levels move for eps -> infinity if F is frozen at E_s,
F = [1 - V'(E_s)] Psi_s.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from baseline_1pp_cutoff_fit import inputs, library
from baseline_2pp_projection import RESULTS, XB2C, Grid, Params, bridge, check, model
from referee_b6_full_projector import FLOOR, States
import numpy as np
from scipy.optimize import brentq

NAMES = {"deep": ("1P", "2P", "X_b", "3P"), "shallow": ("1P", "2P", "3P", "X_b")}
SMALL = {"deep": .3, "shallow": .05}  # GeV, keeps E_s + eps below threshold


class TwoMeson:
    def __init__(self, states, es):
        self.st, self.es = states, es
        u, _ = states.state(es)
        self.lam, self.psi = u[:states.nb], u[states.nb:]
        self.f = states.columns[:, :states.nb]
        self.slope = self.difference(es) @ self.psi

    def difference(self, e):
        """[V(E) - V(E_s)]/(E - E_s) of the complete potential, V'(E_s) at E = E_s."""
        st = self.st
        return st.difference(e, self.es) - st.g**2 * (self.f / ((e - st.bare) * (self.es - st.bare))) @ self.f.T

    def vertex(self, e):
        dv = self.difference(e) @ self.psi
        return self.psi - dv, self.psi @ (dv - self.slope) / (e - self.es)

    def solve(self, e, x):
        """A(E)^-1 x with the quarkonium exchange and the contact term written out."""
        st, c = self.st, self.st.columns[:, self.st.nb]
        a = st.kernel(e) + st.g**2 * (self.f / (e - st.bare)) @ self.f.T + st.c * np.outer(c, c)
        return np.linalg.solve(a, x)


def shift(tm, ea, vertex, strength):
    """Move, in MeV, of the level at ea; vertex and strength are functions of E."""
    def h(e):  # (E - E_a) s(E) is smooth at E_a
        f = vertex(e)
        return (e - ea) * (1 + strength(e) * f @ tm.solve(e, f))
    # Quarkonium poles of A lie close to 1P, so step out from the level.
    for r in (.2, .5, 1, 2, 4, 8):
        for lo, hi in ((ea + 1e-9, ea + 1e-3 * r), (ea - 1e-3 * r, ea - 1e-9)):
            if h(lo) * h(hi) < 0:
                e = brentq(h, lo, hi, xtol=1e-13)
                if abs(h(e)) < 1e-6:
                    return 1e3 * (e - ea)
    raise ValueError(f"no level within 8 MeV of E={ea}")


def scenario(name, st, ref, origin):
    es = (ref["spurious"]["M_MeV"] - origin) / 1e3
    tm = TwoMeson(st, es)
    f, d = tm.vertex(-.05)
    direct = tm.lam**2 @ (1 / (-.05 - st.bare))
    dv = st.difference(-.05, es) @ tm.psi
    ome = tm.psi @ (dv - st.difference(es, es) @ tm.psi) / (-.05 - es)
    check(abs(d - direct - ome) < 1e-10, f"{name}: quarkonium part of D equals sum |lambda_n|^2/(E - E_n), {direct:.6f} of {d:.6f} GeV^-1")
    small = es + SMALL[name]
    f, d = tm.vertex(small)
    s = 1 + f @ tm.solve(small, f) / (1 / SMALL[name] - d)
    check(abs(s) < 1e-8, f"{name}: eps={1e3*SMALL[name]:g} MeV, level at E_s + eps, |s| = {abs(s):.2g}")

    frozen = tm.psi - tm.slope
    out = {"levels": {}}
    masses = [r["M_MeV"] for r in ref["levels"] if r["M_MeV"] > 9000]
    for label, m in zip(NAMES[name], masses, strict=True):
        ea = (m - origin) / 1e3
        psi = st.state(ea)[0][st.nb:]
        full = tm.vertex(ea)[0] @ psi
        check(abs(full) < 1e-9, f"{name} {label}: <F(E_a)|Psi_a> = {full:.1e}")
        moved = shift(tm, ea, lambda e: frozen, lambda e: -1 / tm.vertex(e)[1])
        out["levels"][label] = {"overlap_F": full, "overlap_frozen_F": frozen @ psi, "shift_frozen_F_MeV": moved}
        print(f"  {name} {label}: M={m:.3f}  frozen F: overlap {frozen @ psi:+.4f}, shift {moved:+.3f} MeV")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    args = parser.parse_args()
    lib = library(args.library.resolve())
    params, central = inputs()
    params = Params(**({k: getattr(params, k) for k, _ in Params._fields_} |
                       {"sector": 1, "mu_pv": central["parameters"]["muPV"]}))
    with (XB2C.parent / "HadronDynamics.jl/data/bochiEFT/shallow.toml").open("rb") as f:
        shallow = tomllib.load(f)
    ref = json.loads((RESULTS / "referee-b6-full-projector.json").read_text())
    with TemporaryDirectory() as build, ThreadPoolExecutor(1) as pool:
        dll = bridge(args.library.resolve(), build)
        with model(lib, params) as (handle, p):
            grid = Grid(lib, dll, handle, p, (FLOOR, 0.0))

            class Direct:
                def __init__(self):
                    self.grid, self.stored = grid, {}

                def __call__(self, e):
                    if e not in self.stored:
                        self.stored[e] = grid.matrix(e)
                    return self.stored[e]

            kernel = Direct()
            data = {name: scenario(name, States(kernel, p.g, c, dv, pool), ref[name], ref["threshold_MeV"])
                    for name, c, dv in (("deep", p.contact, 0.0), ("shallow", shallow["C"], shallow["V0"] - p.v0))}
    (RESULTS / "full-projector-two-meson.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

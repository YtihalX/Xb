# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13"]
# ///
"""Complex residue weights of the shallow-transfer 2++ (-,-,+) resonance at g_lat.

    uv run --script checks/shallow_2pp_resonance_weights.py [libxb.so]

Gamow normalisation of Sekihara:2014kya v4, Sec. 2.4: (psi| = <psi*|, so every inner
product on the continued path is bilinear and every weight is complex. Same model, path
box and projector as checks/shallow_2pp_projection.py (no refit), at g_lat for
epsilon = 10 GeV (main) and 0, 5, 50 GeV.

On the node-free path let M(E) = H_0 + S V_OME(E) S - E, X hold the weighted bare form
factors, the contact and the projector, s = (g,...,g,1,1), and
K(E) = diag(E - e_n, 1/C, 1/epsilon) + s X^T M^-1 X s. The null vector w of K(E_R) gives
the bare amplitudes c_n = w_n and the two-meson wave function psi = -M^-1 X s w:
    N = sum_n c_n^2 + psi^T psi - psi^T S V'_OME S psi  (= w^T K'(E_R) w),
    P_n = c_n^2/N,  P_alpha = psi_alpha^T psi_alpha/N,  P_der = -psi^T S V'_OME S psi/N,
and P_r = sum_q [U psi(q)]_r^2/N in the (s_H, j_l) rows r of hqss_2pp.py.
Second route, without null vector or wave function: each weight is the slope of the pole
under a shift of its own term, dE/d(eta) = -(dF/d eta)/(dF/dE) with F = det K. A bare
mass e_n -> e_n + eta gives P_n, a channel threshold P_alpha, eta U_r^T U_r added at every
node P_r, and V_OME(E) -> V_OME(E + eta) gives -P_der. A second certified path with
doubled nodes repeats the residue route. At strict HQSS the rotated kernel must be block
diagonal.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_2pp_projection import (
    POS_TOL, RESULTS, WEIGHT_TOL, Deep, Grid, Params, Rect, Sheet, XB2C,
    bind, bridge, check, model, open_det, open_root, small_j,
)
from baseline_2pp_hyperfine import masses
from hqss_2pp import HEAVY_2PP, PARTICLE_2PP, PHASE_2PP, TOLERANCE, rotation
import numpy as np
from scipy.linalg import lu_factor, lu_solve

RESONANCE = Sheet(-1, -1, 1)
BARE = ("1P", "2P", "3P", "4P")
STRENGTHS = (10.0, 0.0, 5.0, 50.0)  # GeV; 10 is the main projector
# GeV: two central differences and their Richardson limit. Their difference moves the
# un-extrapolated norm by 5e-6 relative at 0.04/0.02 MeV, so the nearest singularity of
# K(E) is about 20 MeV away; at 0.01/0.005 MeV it moves the norm by about 3e-7.
STEPS = (1e-5, 5e-6)
TOL = 1e-6  # absolute, as in checks/baseline_2pp_wave_weights.py


@dataclass(frozen=True)
class Layout:
    channels: tuple
    waves: dict
    rows: tuple
    blocks: dict
    u: np.ndarray  # (s_H, j_l) rows by channels in the C order; real orthogonal


def layout_2pp():
    # Wigner-rotation canonical order VV(S,D,D,G), PV, PP; the C order is PP, PV, VV(S,D,D,G).
    u = np.array(rotation(2, PARTICLE_2PP, HEAVY_2PP, PHASE_2PP), dtype=float)[:, [5, 4, 0, 1, 2, 3]]
    return Layout(("BB(1D2)", "BB*(3D2)", "B*B*(5S2)", "B*B*(1D2)", "B*B*(5D2)", "B*B*(5G2)"),
                  {"S": [2], "D": [0, 1, 3, 4], "G": [5]},
                  ("(1,1)S", "(1,1)D", "(1,2)D", "(1,3)D", "(1,3)G", "(0,2)D"),
                  {"(1,1)": [0, 1], "(1,2)": [2], "(1,3)": [3, 4], "(0,2)": [5]}, u)


def pair(z):
    return [float(np.real(z)), float(np.imag(z))]


def richardson(d):
    return (4 * d[1] - d[0]) / 3, abs(d[1] - d[0])


def block_diagonal(lib, dll, params, layout, **changes):
    """Largest relative kernel entry between (s_H, j_l) blocks at strict HQSS."""
    with model(lib, params, **(masses(params, 0.0) | changes)) as (handle, p):
        grid = Grid(lib, dll, handle, p, (-0.24, 0.0))
        nq, nch = len(grid.q), len(layout.channels)
        a = grid.matrix(-0.05).reshape(nq, nch, nq, nch)
    a = np.einsum("ai,piqj,bj->abpq", layout.u, a, layout.u, optimize=True)
    label = np.empty(nch, int)
    for k, rows in enumerate(layout.blocks.values()):
        label[rows] = k
    return np.max(abs(a[label[:, None] != label[None, :]])) / np.max(abs(a))


class Pole:
    def __init__(self, grid, deep, g, eps, e, layout, name):
        self.grid, self.g, self.eps, self.e, self.layout, self.name = grid, g, eps, e, layout, name
        v = deep.wave(g)[1] if eps else None
        self.x = np.column_stack((grid.columns, deep.basis @ v)) if eps else grid.columns
        self.s = np.r_[np.full(grid.n_bare, g), 1.0, *([1.0] if eps else [])]

    def secular(self, m, z):
        y = lu_solve(lu_factor(m, check_finite=False), self.x, check_finite=False)
        j = self.x.T @ y
        return self.grid.block(z, self.g, self.eps, (j + j.T) / 2), y

    def weights(self, pool, steps, slopes):
        grid, e, nb, lay, name = self.grid, self.e, self.grid.n_bare, self.layout, self.name
        nq, nch = len(grid.q), len(lay.channels)
        zs = [e] + [e + sign * h for h in steps for sign in (1, -1)]
        mats = dict(zip(zs, pool.map(grid.matrix, zs)))
        secular = dict(zip(zs, pool.map(lambda z: self.secular(mats[z], z), zs)))
        k = {z: secular[z][0] for z in zs}
        _, sv, vh = np.linalg.svd(k[e])
        w = vh[-1].conj()
        check(sv[-1] < 1e-10 * sv[0] and sv[-2] > 1e6 * sv[-1],
              f"{name}: isolated secular null vector, singular values {sv[-1]/sv[0]:.2g}, "
              f"{sv[-2]/sv[0]:.2g} of the largest")
        psi = -secular[e][1] @ (self.s * w)
        lhs = np.r_[(e - grid.bare) * w[:nb], w[nb] / grid.contact, *([w[-1] / self.eps] if self.eps else [])]
        err = np.max(abs(lhs - self.s * (self.x.T @ psi))) / np.max(abs(lhs))
        check(err < 1e-9, f"{name}: bare, contact and projector equations hold for (c, psi); "
              f"relative residual {err:.2g}")

        def central(f):
            return richardson([(f(e + h) - f(e - h)) / (2 * h) for h in steps])

        wave = psi.reshape(nq, nch)
        channel = np.sum(wave**2, axis=0)
        rows = np.sum((wave @ lay.u.T)**2, axis=0)
        mp, dmp = central(lambda z: psi @ (mats[z] @ psi))  # M' = S V' S - 1
        der = -mp - channel.sum()
        n = w[:nb] @ w[:nb] + channel.sum() + der
        n1, _ = central(lambda z: w @ k[z] @ w)
        moved = (1 + np.max(abs(np.r_[w[:nb]**2, channel, der] / n))) * dmp / abs(n)
        check(moved < TOL and abs(n1 / n - 1) < TOL,
              f"{name}: wave-function norm N={n:.10g}; secular w^T K' w gives |N1/N-1|={abs(n1/n-1):.2g}; "
              f"step halving moves the weights by {moved:.2g}")
        out = {"E_MeV": pair(1e3 * e), "N": pair(n),
               "P_bare": dict(zip(BARE, map(pair, w[:nb]**2 / n))),
               "P_bb": pair(w[:nb] @ w[:nb] / n),
               "P_channel": dict(zip(lay.channels, map(pair, channel / n))),
               "P_wave": {key: pair(channel[ids].sum() / n) for key, ids in lay.waves.items()},
               "P_hqss": dict(zip(lay.rows, map(pair, rows / n))),
               "P_block": {key: pair(rows[ids].sum() / n) for key, ids in lay.blocks.items()},
               "P_der": pair(der / n)}
        if not slopes:
            return out

        # Second route: the pole slope under a shift of one term, from F = det K alone.
        fe, dfe = central(lambda z: np.linalg.det(k[z]))
        base = mats[e]
        node = np.arange(nq)[:, None] * nch + np.arange(nch)[None, :]

        def slope(build):
            d = [(np.linalg.det(build(h)) - np.linalg.det(build(-h))) / (2 * h) for h in steps]
            fd, change = richardson(d)
            return -fd / fe, change / abs(fe)

        def node_shift(op):
            def build(eta):
                m = base.copy(order="F")
                m[node[:, :, None], node[:, None, :]] += eta * op
                return self.secular(m, e)[0]

            return slope(build)

        def bare_shift(i):
            unit = np.zeros_like(k[e])
            unit[i, i] = 1
            return slope(lambda eta: k[e] - eta * unit)

        def ome_shift(_):
            # M(E + eta) + eta = H_0 + S V_OME(E + eta) S - E: only the OME energy moves.
            return slope(lambda eta: self.secular(mats[e + eta] + eta * np.eye(len(base)), e)[0])

        unit = np.eye(nch)
        run = {"bare": bare_shift, "channel": lambda a: node_shift(np.outer(unit[a], unit[a])),
               "row": lambda r: node_shift(np.outer(lay.u[r], lay.u[r])), "ome": ome_shift}
        jobs = [("bare", i) for i in range(nb)] + [("channel", a) for a in range(nch)] + \
               [("row", r) for r in range(nch)] + [("ome", 0)]
        found = dict(zip(jobs, pool.map(lambda job: run[job[0]](job[1]), jobs)))
        fh = {kind: np.array([found[kind, i][0] for i in range(count)])
              for kind, count in (("bare", nb), ("channel", nch), ("row", nch))}
        fh_der = -found["ome", 0][0]
        total = fh["bare"].sum() + fh["channel"].sum() + fh_der
        diffs = np.r_[fh["bare"] - w[:nb]**2 / n, fh["channel"] - channel / n, fh["row"] - rows / n,
                      fh_der - der / n]
        # A change of dF/dE rescales every slope; a change of dF/d(eta) moves its own slope.
        change = max(v[1] for v in found.values()) + \
            np.max(abs(np.r_[fh["bare"], fh["channel"], fh["row"], fh_der])) * dfe / abs(fe)
        check(change < TOL, f"{name}: step halving moves the pole slopes by at most {change:.2g}")
        check(np.max(abs(diffs)) < TOL,
              f"{name}: bare, channel, (s_H,j_l) row and OME-energy pole slopes match the residue weights; "
              f"max |diff|={np.max(abs(diffs)):.2g}")
        check(abs(total - 1) < TOL, f"{name}: pole slopes sum to {total:.10g}")
        out["slopes"] = {"P_bare": dict(zip(BARE, map(pair, fh["bare"]))),
                         "P_channel": dict(zip(lay.channels, map(pair, fh["channel"]))),
                         "P_hqss": dict(zip(lay.rows, map(pair, fh["row"]))),
                         "P_der": pair(fh_der), "sum": pair(total), "max_diff": float(np.max(abs(diffs)))}
        return out


def flatten(w):
    return np.array([complex(*v) for key in ("P_bare", "P_channel", "P_hqss") for v in w[key].values()] +
                    [complex(*w["P_der"])])


def run_path(lib, dll, params, bounds, box, seeds, *, panel_nodes, margin, slopes, workers):
    g, layout = params.g, layout_2pp()
    with model(lib, params, panel_nodes=panel_nodes, pole_margin=margin) as (handle, p), \
         ThreadPoolExecutor(workers) as pool, ThreadPoolExecutor(len(STRENGTHS)) as outer:
        grid = Grid(lib, dll, handle, p, bounds, adjacent=(RESONANCE, box))
        deep = Deep(grid, bounds, pool)
        err = deep.verify(g)
        check(True, f"{panel_nodes} nodes per panel, node-free path at depth {1e3*grid.depth:.2f} MeV, "
              f"projector residual {err:.2g}")

        def solve(eps):
            e = open_root(open_det(grid, deep, g, eps, lambda z: small_j(grid, deep, z)[0]), seeds[eps])
            return Pole(grid, deep, g, eps, e, layout, f"2++ epsilon={eps:g}").weights(pool, STEPS, slopes)

        rows = dict(zip(STRENGTHS, outer.map(solve, STRENGTHS)))
        return rows, 1e3 * grid.depth, len(grid.q)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    lib = bind(args.library.resolve())
    ref = json.loads((RESULTS / "g-trajectories-shallow-2pp.json").read_text())
    proj = json.loads((RESULTS / "shallow-2pp-projection.json").read_text())
    params = Params(**(ref["params"] | {"mu_pv": float("nan")}))
    origin = ref["thresholds_MeV"][-1]
    pv = (ref["thresholds_MeV"][1] - origin) / 1e3
    res = ref["resonance"]
    track = (np.array(res["M_MeV"]) - origin - 0.5j * np.array(res["Gamma_MeV"])) / 1e3
    box = Rect(pv + 0.002, max(track.real) + 0.006, min(track.imag) - 0.005, 0.0)  # as shallow_2pp_projection.py
    source = (np.array(ref["bound"]["M_MeV"])[:, 1] - origin) / 1e3
    bounds = (min(source) - 0.001, max(source) + 0.001)
    r_lat = proj["resonance_g_MeV"].index(proj["g_lat_MeV"])
    check(abs(1e3 * params.g - proj["g_lat_MeV"]) < 1e-9, "model coupling is g_lat")
    seeds = {}
    for eps in STRENGTHS:
        m, gamma = proj["variants"][str(int(eps))]["resonance"][r_lat]
        seeds[eps] = (m - origin - 0.5j * gamma) / 1e3

    with TemporaryDirectory() as build:
        dll = bridge(args.library.resolve(), build)
        off = block_diagonal(lib, dll, params, layout_2pp())
        check(off <= TOLERANCE, f"2++ rotation: strict-HQSS kernel block diagonal, max relative off-block {off:.2g}")
        coarse, depth1, nq1 = run_path(lib, dll, params, bounds, box, seeds, panel_nodes=params.panel_nodes,
                                       margin=0.008, slopes=True, workers=args.workers)
        fine, depth2, nq2 = run_path(lib, dll, params, bounds, box, seeds, panel_nodes=2 * params.panel_nodes,
                                     margin=0.011, slopes=False, workers=args.workers)
    check(depth2 > depth1, f"second path is deeper: {depth2:.2f} vs {depth1:.2f} MeV")
    variants = {}
    for eps in STRENGTHS:
        a, b = coarse[eps], fine[eps]
        e = complex(*a["E_MeV"])
        de = abs(e / 1e3 - seeds[eps]) * 1e3
        check(de < POS_TOL, f"epsilon={eps:g}: pole reproduces shallow-2pp-projection.json, |dE|={de:.2g} MeV")
        de2 = abs(complex(*b["E_MeV"]) - e)
        dw = np.max(abs(flatten(a) - flatten(b)))
        check(de2 < POS_TOL and dw < WEIGHT_TOL,
              f"epsilon={eps:g}: doubled nodes on the second path move E by {de2:.2g} MeV, weights by {dw:.2g}")
        a["M_MeV"], a["Gamma_MeV"] = origin + e.real, -2 * e.imag
        a["second_path"] = {"E_MeV": b["E_MeV"], "max_weight_diff": float(dw), "dE_MeV": float(de2)}
        variants[str(int(eps))] = a
        p = lambda z: f"{100*z[0]:+.3f}{100*z[1]:+.3f}i%"  # noqa: E731
        print(f"INFO epsilon={eps:g} GeV: M={a['M_MeV']:.5f} MeV, Gamma={a['Gamma_MeV']:.5f} MeV; "
              f"P_bb={p(a['P_bb'])}; {', '.join(f'{k} {p(v)}' for k, v in a['P_channel'].items())}; "
              f"{', '.join(f'{k} {p(v)}' for k, v in a['P_hqss'].items())}; P_der={p(a['P_der'])}", flush=True)
    data = {"g_MeV": proj["g_lat_MeV"], "origin_MeV": origin, "sheet": "(-,-,+)",
            "normalisation": "Gamow (bilinear), Sekihara:2014kya v4 Sec. 2.4",
            "steps_MeV": [1e3 * h for h in STEPS], "hqss_rows": list(layout_2pp().rows),
            "strict_hqss_off_block": float(off),
            "paths": {"main": {"panel_nodes": params.panel_nodes, "pole_margin_GeV": 0.008, "depth_MeV": depth1,
                               "nodes": nq1},
                      "second": {"panel_nodes": 2 * params.panel_nodes, "pole_margin_GeV": 0.011,
                                 "depth_MeV": depth2, "nodes": nq2}},
            "variants": variants}
    (RESULTS / "shallow-2pp-resonance-weights.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

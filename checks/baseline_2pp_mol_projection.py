# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "scipy>=1.15"]
# ///
"""Baseline 2++: project out the molecule-dominated 10547.72 MeV pole (E_B = 101.78 MeV).

    uv run --script checks/baseline_2pp_mol_projection.py [libxb.so]

Exploratory, at the user's request: the projector of Zhang:2026iyr v1, Eq. (G1),
on a physical molecule-dominated pole (P_bb = 11.97%) instead of a spurious one.
No refit; the deep 9241.29 MeV pole is kept, as in the baseline. Two choices of
the projected unit-two-meson-norm wave function:

  frozen  the pole's wave at g_lat, one fixed potential for every g;
  per-g   the lower member of the near-BB pair at each g <= g_lat. That member is
          molecule-dominated only up to the avoided crossing at 1.025 g_lat.

Bound branches use the real-path small determinant of baseline_2pp_projection.
The full momentum determinant on doubled nodes brackets the projected roots. The
(-,+,+) 3P resonance below the BB crossing is solved on the node-free contour and
checked there without interpolation.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_2pp_projection import (
    BB_OPEN, POS_TOL, RESULTS, WEIGHT_TOL, XB2C, Deep, Grid, Params, Rect, Window,
    bind, bridge, check, continuation, direct_bracket, model, open_det, open_root, select, small_j,
)
import numpy as np
from scipy.interpolate import BarycentricInterpolator
from scipy.linalg import qr
from scipy.optimize import brentq


class Pole(Deep):
    """Deep for a window holding a bound state of the OME alone.

    There H(E)^-1 has a pole and X(E) = H^-1 F is not polynomial. Interpolate
    d(E) X(E) and the scaled OME determinant d(E) separately; both are smooth, and
    d det(diag + s F^T X s) has no pole. The wave is checked against the full
    homogeneous matrix by verify(), which shares none of this interpolation.
    """

    def __init__(self, grid, bounds, pool, n=9):
        self.grid, self.bounds = grid, bounds
        nodes = np.mean(bounds) + np.diff(bounds)[0] / 2 * np.cos(np.linspace(np.pi, 0, n))
        out = list(pool.map(lambda e: grid.response(e, grid.columns), nodes))
        top = max(ld for _, ld, _ in out)
        d = np.array([s * np.exp(ld - top) for _, ld, s in out])
        if grid.real:
            d = d.real  # the determinant's sign is +-1 on the real path
        ys = [y * dk for (y, _, _), dk in zip(out, d)]
        self.basis = qr(np.hstack(ys), mode="economic")[0]
        self.x = BarycentricInterpolator(nodes, [self.basis.conj().T @ y for y in ys], rng=0)
        self.scale = BarycentricInterpolator(nodes, d, rng=0)
        self.fx = grid.columns.T @ self.basis
        self.metric = self.basis.T @ self.basis
        self.sources = np.column_stack((grid.columns, self.basis))

    def wave(self, g):
        def k(e):
            return self.grid.block(e, g, 0, self.fx @ self.x(e) / self.scale(e))

        e = brentq(lambda z: (self.scale(z) * np.linalg.det(k(z))).real, *self.bounds, xtol=1e-14)
        u = np.linalg.svd(k(e))[2][-1].conj()
        v = self.x(e) @ (np.r_[np.full(self.grid.n_bare, g), 1] * u)
        return e, v / np.sqrt(v @ self.metric @ v)


LABELS = ("deep", "1P", "2P", "mol", "top")


class Fixed:
    """A projector wave held at its g_lat value, in the interface open_det expects."""

    def __init__(self, v):
        self.v = v

    def wave(self, g):
        return None, self.v


def crossings(w, gs, epsilon, vector):
    """Couplings where a root passes E = BB: sign changes of the determinant there."""
    nb = w.grid.n_bare
    j = w.j[-1]  # the kappa window ends at BB

    def value(g):
        block = select(j[None], vector(g)[None])[0, 0] if epsilon else j[:nb+1, :nb+1]
        return np.linalg.det(w.grid.block(w.grid.bb, g, epsilon, block))

    vals = [value(g) for g in gs]
    return [brentq(value, a, b, xtol=1e-14) for a, b, fa, fb in zip(gs, gs[1:], vals, vals[1:]) if fa * fb < 0]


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
    i_lat = int(np.argmin(abs(gs - gl)))
    gs[i_lat] = gl
    low = gs[:i_lat + 1]

    def window_bounds(label, pad):
        m = [m for name, branch in ref["physical"].items() if name.startswith(label) for m in branch["M_MeV"]]
        return (min(m) - origin - pad) / 1e3, (max(m) - origin + pad) / 1e3

    # The lower pair member on [0, g_lat] sits below the upper one with a gap of at
    # least 0.68 MeV; a window between them isolates it for every g in that range.
    pair = ref["physical"]
    lower = np.array(pair["top[0]"]["M_MeV"][:i_lat + 1])
    upper = [m for g, m in zip(pair["top[1]"]["g_MeV"], pair["top[1]"]["M_MeV"]) if g <= 1e3 * gl + 1e-9]
    target = ((lower.min() - 0.3 - origin) / 1e3, ((lower.max() + min(upper)) / 2 - origin) / 1e3)
    p_lat = np.sum(pair["top[0]"]["P_n"][i_lat])
    check(abs(lower[-1] - 10547.72) < 0.005 and abs(origin - lower[-1] - 101.78) < 0.005 and p_lat < 0.5,
          f"target: archived pole at {lower[-1]:.5f} MeV, E_B={origin - lower[-1]:.5f} MeV, P_bb={100*p_lat:.3f}%")

    frozen = {"0": (0.0, False)} | {f"{e}_frozen": (float(e), True) for e in (5, 10, 50)}
    per_g = {"10_per_g": (10.0, False)}
    tracks = {name: {} for name in (*frozen, *per_g)}
    floor = window_bounds("deep", 12)[0]
    with TemporaryDirectory() as build:
        dll = bridge(library, build)
        with model(lib, params) as (handle, p), ThreadPoolExecutor(args.workers) as pool:
            grid = Grid(lib, dll, handle, p, (floor, target[1]))
            mol = Pole(grid, target, pool)
            waves = [mol.wave(g) for g in low]
            err = max(abs(origin + 1e3 * e - m) for (e, _), m in zip(waves, lower))
            res = max(pool.map(mol.verify, (0.0, gl / 2, gl)))
            check(err < POS_TOL, f"projected wave follows the lower pair member on [0, g_lat]: "
                  f"max |dE|={err:.3g} MeV vs archive, relative residual {res:.3g}")
            v_lat = waves[-1][1]
            per_g_vectors = np.array([v for _, v in waves])
            for label, pad, n in zip(LABELS, (12, 5, 5, 5, 5), (8, 11, 11, 15, 25)):
                box = window_bounds(label, pad)
                top = label == "top"
                if top:
                    box = (box[0], grid.bb)
                w = Window(grid, mol, box, n, top, pool)
                for name, rows in w.track(gs, frozen, np.tile(v_lat, (len(gs), 1)), i_lat):
                    tracks[name][label] = rows
                for name, rows in w.track(low, per_g, per_g_vectors, i_lat):
                    tracks[name][label] = rows
                if top:
                    gc = {name: crossings(w, gs, eps, lambda g: v_lat) for name, (eps, _) in frozen.items()}
                    gc["10_per_g"] = crossings(w, low, 10.0, lambda g: mol.wave(g)[1])
                print(f"INFO solved {label} window", flush=True)

        pos_err, wgt_err = 0.0, 0.0
        for label, rows in tracks["0"].items():
            for i in range(max(map(len, rows))):
                branch = ref["physical"][f"{label}[{i}]"]
                g, e, pb = np.array([(1e3*g, origin + 1e3*r[i][0], r[i][1]) for g, r in zip(gs, rows) if len(r) > i]).T
                check(len(g) == len(branch["g_MeV"]) and np.max(abs(g - branch["g_MeV"])) < 1e-10,
                      f"unprojected {label}[{i}] exists at the archived couplings")
                pos_err = max(pos_err, np.max(abs(e - branch["M_MeV"])))
                wgt_err = max(wgt_err, np.max(abs(pb - np.sum(branch["P_n"], axis=-1))))
        check(pos_err < POS_TOL and wgt_err < WEIGHT_TOL,
              f"unprojected scan: max |dM|={pos_err:.3g} MeV, |dP_bb|={wgt_err:.3g}")
        check(len(gc["0"]) == 1 and abs(1e3 * gc["0"][0] - 23.470888) < POS_TOL,
              f"unprojected BB crossing at g={1e3*gc['0'][0]:.6f} MeV, as in the deep-pole projection check")
        lat = {name: sorted(r for label in LABELS for r in t[label][i_lat]) for name, t in tracks.items()}
        same = max(abs(a[0] - b[0]) for a, b in zip(lat["10_frozen"], lat["10_per_g"])) * 1e3
        check(len(lat["10_frozen"]) == len(lat["10_per_g"]) and same < 1e-9,
              f"frozen and per-g projectors coincide at g_lat: max |dM|={same:.3g} MeV")
        for name, t in tracks.items():
            counts = {label: sorted(set(map(len, t[label]))) for label in LABELS}
            print(f"INFO {name}: root counts per window over its g range {counts}; BB crossings at "
                  f"{[round(1e3 * g, 6) for g in gc[name]]} MeV", flush=True)

        order = 2 * params.panel_nodes
        with model(lib, params, panel_nodes=order) as (handle, p), ThreadPoolExecutor(min(args.workers, 4)) as pool:
            fine = Grid(lib, dll, handle, p, (floor, target[1]))
            fm = Pole(fine, target, pool)
            res = max(pool.map(fm.verify, (0.0, gl)))
            v_lat_f, v0_f = fm.wave(gl)[1], fm.wave(0.0)[1]
            jobs = [(gl, e, v_lat_f) for e, _ in lat["10_frozen"]]
            jobs += [(0.0, e, v_lat_f) for label in ("mol", "top") for e, _ in tracks["10_frozen"][label][0]]
            jobs += [(0.0, e, v0_f) for label in ("mol", "top") for e, _ in tracks["10_per_g"][label][0]]
            ok = list(pool.map(lambda job: direct_bracket(fine, fm, job[0], 10.0, *job[1:]), jobs))
            check(all(ok), f"doubled-grid full determinant brackets {sum(ok)}/{len(ok)} projected roots within "
                  f"{POS_TOL:g} MeV at g_lat and g=0 (projector residual {res:.3g})")

        g_max = 0.96 * min(min(c) for c in gc.values() if c)
        samples = [r for r in ref["resonance_ppm"] if 0 < r["g_MeV"] < 1e3 * g_max]
        seeds = [(r["g_MeV"] / 1e3, complex((r["M_MeV"] - origin) / 1e3, -r["Gamma_MeV"] / 2e3)) for r in samples]
        bb = (ref["threshold_BB_MeV"] - origin) / 1e3
        top3p = (ref["bare_MeV"][2] - origin) / 1e3
        adjacent = (BB_OPEN, Rect(bb + 0.000055, top3p + 0.0005, -2e-6, 0))
        resonance = {}
        with model(lib, params, pole_margin=0.010) as (handle, p), ThreadPoolExecutor(args.workers) as pool:
            opened = Grid(lib, dll, handle, p, (floor, target[1]), adjacent=adjacent)
            om = Pole(opened, target, pool)
            check(True, f"molecular wave on the bent contour (depth {1e3*opened.depth:.2f} MeV): "
                  f"relative residual {om.verify(gl):.3g}")
            jhat = continuation(opened, om, pool)
            err = max(abs(open_root(open_det(opened, om, g, 0, jhat), z) - z) * 1e3 for g, z in seeds)
            check(err < 1e-7, f"{len(seeds)} node-free unprojected (-,+,+) poles vs archived S40: max |dE|={err:.3g} MeV")
            sources = {"10_frozen": Fixed(om.wave(gl)[1]), "10_per_g": om}
            for name, src in sources.items():
                dets = [open_det(opened, src, g, 10.0, jhat) for g, _ in seeds]
                roots = [open_root(det, z) for det, (_, z) in zip(dets, seeds)]
                check(all(z.real > opened.bb and z.imag < 0 for z in roots),
                      f"{name}: {len(roots)} sampled projected 3P resonances on (-,+,+)")
                probes = {int(np.argmin(np.imag(roots))), int(np.argmin(np.real(roots)))}

                def correction(i, src=src, dets=dets, roots=roots):
                    h = 1e-7
                    slope = (dets[i](roots[i] + h) - dets[i](roots[i] - h)) / (2 * h)
                    direct = open_det(opened, src, seeds[i][0], 10.0, lambda z: small_j(opened, om, z)[0])
                    return 1e3 * abs(direct(roots[i]) / slope)

                err = max(pool.map(correction, probes))
                check(err < 1e-7, f"{name}: direct complex residuals, divided by the local slope: {err:.3g} MeV")
                resonance[name] = roots

    mass = lambda e: origin + 1e3 * e
    out = {"target_M_MeV": lower[-1], "g_lat_MeV": 1e3 * gl, "threshold_BB_MeV": ref["threshold_BB_MeV"],
           "bare_MeV": ref["bare_MeV"], "columns": ["M_MeV", "P_bb"], "variants": {}}
    for name, t in tracks.items():
        g_range = gs if name in frozen else low
        out["variants"][name] = {
            "g_MeV": (1e3 * g_range).tolist(), "bb_crossings_MeV": [1e3 * g for g in gc[name]],
            "bound": {label: [[(mass(e), p) for e, p in r] for r in rows] for label, rows in t.items()}}
        print(f"INFO {name} at g_lat: {[(round(mass(e), 5), round(100 * p, 3)) for e, p in lat[name]]}", flush=True)
        print(f"INFO {name} at g=0: {[(round(mass(e), 5), round(100 * p, 3)) for label in LABELS for e, p in t[label][0]]}",
              flush=True)
    for name, roots in resonance.items():
        out["variants"][name]["resonance"] = [{"g_MeV": 1e3 * g, "M_MeV": mass(z.real), "Gamma_MeV": -2e3 * z.imag}
                                             for (g, _), z in zip(seeds, roots)]
        print(f"INFO {name} resonance: max |dM|={max(abs(z.real - s.real) for (_, s), z in zip(seeds, roots))*1e3:.6f} MeV, "
              f"max |dGamma|={max(abs(z.imag - s.imag) for (_, s), z in zip(seeds, roots))*2e3:.3g} MeV over "
              f"{len(roots)} samples below g={1e3*g_max:.3f} MeV", flush=True)
    (RESULTS / "baseline-2pp-mol-projection.json").write_text(json.dumps(out, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

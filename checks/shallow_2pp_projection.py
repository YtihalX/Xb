# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "scipy>=1.15"]
# ///
"""Project the 10147.49 MeV pole in the shallow-Xb parameter transfer to 2++.

    uv run --script checks/shallow_2pp_projection.py [libxb.so]

Same projector as the baseline check (Zhang:2026iyr v1, Eq. G1), but use the
second bound level of the unprojected spectrum. Update its unit-two-meson-norm
wave function at each g. Keep C, V0, Lambda and N fixed: no refit. Check bound
roots with the full momentum determinant, and resonance positions without
interpolation on a second certified contour, both with doubled quadrature.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from baseline_2pp_projection import (
    POS_TOL, RESULTS, WEIGHT_TOL, XB2C, Deep, Grid, Params, Rect, Sheet,
    Window, bind, bridge, check, direct_bracket, model, open_det, open_root, small_j,
)
import numpy as np
from numpy.polynomial import chebyshev as cheb

STRENGTHS = {str(eps): (float(eps), False) for eps in (0, 5, 10, 50)}
RESONANCE = Sheet(-1, -1, 1)


def bound_tracks(lib, dll, params, bounds, ref, gs, i_lat, workers):
    origin = ref["thresholds_MeV"][-1]
    archived = (np.array(ref["bound"]["M_MeV"]) - origin) / 1e3
    archived_p = np.array(ref["bound"]["P_n"]).sum(axis=-1)
    gl = gs[i_lat]
    # Cover the original bound-state interval including the gaps. Only the
    # two close levels need the denser grid in the threshold variable.
    lo, hi = archived.min(axis=0), archived.max(axis=0)
    floor = min(-0.8, lo[0] - 0.015)
    edges = (floor, (hi[0] + lo[1]) / 2, (hi[1] + lo[2]) / 2,
             (hi[2] + lo[3]) / 2, lo[3] - 0.023, (ref["thresholds_MeV"][0] - origin) / 1e3)
    tracks = {key: [[] for _ in gs] for key in STRENGTHS}
    counts = {key: [] for key in STRENGTHS}
    with model(lib, params) as (handle, p), ThreadPoolExecutor(workers) as pool:
        grid = Grid(lib, dll, handle, p, (floor, bounds[1]))
        target = Deep(grid, bounds, pool)
        vectors = np.array([target.wave(g)[1] for g in gs])
        err = max(pool.map(target.verify, (0.0, gl, gs[-1])))
        target_err = max(1e3 * abs(target.wave(g)[0] - e) for g, e in zip(gs, archived[:, 1]))
        check(target_err < POS_TOL, f"10147.49 MeV branch matches the archive at all g; "
              f"max |dE|={target_err:.3g} MeV, wave-function residual {err:.3g}")
        for i, (a, b, n) in enumerate(zip(edges, edges[1:], (15, 18, 16, 14, 25))):
            top = i == len(edges) - 2
            w = Window(grid, target, (a, grid.bb if top else b), n, top, pool)
            for name, rows in w.track(gs, STRENGTHS, vectors, i_lat):
                for row, extra in zip(tracks[name], rows):
                    row.extend(extra)
                counts[name].append(sorted(set(map(len, rows))))
        bare = grid.bare.copy()

    check(all(len(r) == 5 for r in tracks["0"]), f"unprojected counts per interval: {counts['0']}")
    tracks["0"] = np.asarray(tracks["0"])
    err = 1e3 * np.max(abs(tracks["0"][..., 0] - archived))
    perr = np.max(abs(tracks["0"][..., 1] - archived_p))
    check(err < POS_TOL and perr < WEIGHT_TOL,
          f"unprojected bound scan: max |dE|={err:.3g} MeV and |dP_bb|={perr:.3g} vs archive")
    for key in STRENGTHS:
        if key == "0":
            continue
        check(counts[key] == [[1], [0], [1], [0], [2]],
              f"epsilon={key} GeV: bound counts per interval {counts[key]} below BB")
        branch = tracks[key] = np.asarray(tracks[key])
        err = 1e3 * np.max(abs(branch[0, [0, 1, 3], 0] - bare[:3]))
        w = branch[..., 1]
        check(err < POS_TOL and np.max(abs(w[0] - [1, 1, 0, 1])) < WEIGHT_TOL and
              np.all((-WEIGHT_TOL <= w) & (w <= 1 + WEIGHT_TOL)),
              f"epsilon={key} GeV: three decoupled bare endpoints and one hadronic bound endpoint")

    projected = tracks["10"]
    close = int(np.argmin(projected[:, -1, 0] - projected[:, -2, 0]))
    with model(lib, params, panel_nodes=2*params.panel_nodes) as (handle, p), ThreadPoolExecutor(min(4, workers)) as pool:
        fine = Grid(lib, dll, handle, p, (floor, bounds[1]))
        target = Deep(fine, bounds, pool)
        err = max(pool.map(target.verify, (0.0, gl, gs[close])))
        check(True, f"doubled-grid projector: max relative wave-function residual {err:.3g}")
        jobs = [(g, e, target.wave(g)[1]) for g, es in
                ((gl, projected[i_lat, :, 0]), (0.0, projected[0, 2:3, 0]), (gs[close], projected[close, -2:, 0]))
                for e in es]
        ok = list(pool.map(lambda job: direct_bracket(fine, target, job[0], 10, *job[1:]), jobs))
        check(all(ok), f"doubled-grid full determinant brackets {sum(ok)}/{len(ok)} roots within {POS_TOL:g} MeV "
              "at g_lat, the hadronic g=0 endpoint and the avoided crossing")
    return tracks


def resonate(grid, target, gs, seeds, pool):
    # Interpolate around the archived complex track, not along the real cut.
    # At each fixed strength follow the nearby zero in g. This does not assign a
    # pole identity through small, intermediate projector strengths.
    mid, span = (seeds[0] + seeds[-1])/2, 0.7 * (seeds[-1] - seeds[0])
    t = np.cos(np.linspace(np.pi, 0, 15))
    js = np.array(list(pool.map(lambda z: small_j(grid, target, z)[0], mid + span*t)))
    coeffs = cheb.chebfit(t, js.reshape(len(t), -1), len(t)-1).reshape(js.shape)

    def jhat(z):
        return cheb.chebval((z - mid) / span, coeffs)

    tracks = {}
    for key, (eps, _) in STRENGTHS.items():
        roots = []
        for i, (g, seed) in enumerate(zip(gs, seeds)):
            predictor = seed if i == 0 else roots[-1] + (seed - seeds[i - 1])
            root = open_root(open_det(grid, target, g, eps, jhat), predictor)
            if abs(root - seed) > 0.0015:
                raise ValueError(f"no nearby resonance at g={1e3*g:.3f} MeV, epsilon={eps:g} GeV")
            roots.append(root)
        tracks[key] = np.array(roots)
    return tracks, jhat


def resonance_tracks(lib, dll, params, bounds, ref, workers):
    res = ref["resonance"]
    origin = ref["thresholds_MeV"][-1]
    pv = (ref["thresholds_MeV"][1] - origin) / 1e3
    gs = np.array(res["g_MeV"]) / 1e3
    seeds = (np.array(res["M_MeV"]) - origin - 0.5j * np.array(res["Gamma_MeV"])) / 1e3
    lat = int(np.argmin(abs(gs - params.g)))
    box = Rect(pv + 0.002, max(seeds.real) + 0.006, min(seeds.imag) - 0.005, 0.0)
    adjacent = (RESONANCE, box)
    with model(lib, params, pole_margin=0.008) as (handle, p), ThreadPoolExecutor(workers) as pool:
        coarse = Grid(lib, dll, handle, p, bounds, adjacent=adjacent)
        target = Deep(coarse, bounds, pool)
        err = target.verify(params.g)
        check(True, f"projector analytically continued on a node-free path at depth {1e3*coarse.depth:.2f} MeV; "
              f"wave-function residual {err:.3g}")
        tracks, jhat = resonate(coarse, target, gs, seeds, pool)
        err = 1e3 * np.max(abs(tracks["0"] - seeds))
        check(err < POS_TOL, f"all {len(gs)} unprojected (-,-,+) poles match the S40 scan; max |dE|={err:.3g} MeV")
        for key, row in tracks.items():
            check(np.all((pv < row.real) & (row.real < 0) & (row.imag < 0)) and np.max(abs(np.diff(row))) < 0.002,
                  f"epsilon={key} GeV: sampled resonance branch stays between BB* and B*B*, with nonzero width at g=0")
        h = 1e-7
        probes = (0, lat, len(gs) - 1)
        slopes = []
        for i in probes:
            z = tracks["10"][i]
            det = open_det(coarse, target, gs[i], 10, jhat)
            slopes.append((det(z + h) - det(z - h)) / (2*h))
    with model(lib, params, panel_nodes=2*params.panel_nodes, pole_margin=0.011) as (handle, p), \
         ThreadPoolExecutor(min(3, workers)) as pool:
        fine = Grid(lib, dll, handle, p, bounds, adjacent=adjacent)
        target = Deep(fine, bounds, pool)

        def correction(sample):
            i, slope = sample
            det = open_det(fine, target, gs[i], 10, lambda z: small_j(fine, target, z)[0])
            return 1e3 * abs(det(tracks["10"][i]) / slope)

        err = max(pool.map(correction, zip(probes, slopes)))
        check(err < POS_TOL, f"direct doubled-grid (-,-,+) evaluations at g=0, g_lat and max g, "
              f"second certified depth {1e3*fine.depth:.2f} MeV: max estimated |dE|={err:.3g} MeV")
    return tracks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    lib = bind(args.library.resolve())
    ref = json.loads((RESULTS / "g-trajectories-shallow-2pp.json").read_text())
    params = Params(**(ref["params"] | {"mu_pv": float("nan")}))
    origin = ref["thresholds_MeV"][-1]
    gs = np.array(ref["bound"]["g_MeV"]) / 1e3
    lat = int(np.argmin(abs(gs - params.g)))
    source = (np.array(ref["bound"]["M_MeV"])[:, 1] - origin) / 1e3
    bounds = (min(source) - 0.001, max(source) + 0.001)
    check(abs(1e3*source[lat] + origin - 10147.49) < 0.01, "target is the archived shallow 10147.49 MeV pole")
    with TemporaryDirectory() as build:
        dll = bridge(args.library.resolve(), build)
        bound = bound_tracks(lib, dll, params, bounds, ref, gs, lat, args.workers)
        resonance = resonance_tracks(lib, dll, params, bounds, ref, args.workers)
    data = {"g_lat_MeV": ref["g_lat_MeV"], "thresholds_MeV": ref["thresholds_MeV"], "bare_MeV": ref["bare_MeV"],
            "params": ref["params"], "bound_g_MeV": ref["bound"]["g_MeV"], "resonance_g_MeV": ref["resonance"]["g_MeV"],
            "resonance_sheet": "(-,-,+)", "bound_columns": ["M_MeV", "P_bb"],
            "resonance_columns": ["M_MeV", "Gamma_MeV"], "variants": {}}
    r_lat = data["resonance_g_MeV"].index(data["g_lat_MeV"])
    for key in STRENGTHS:
        rows = bound[key].copy()
        rows[..., 0] = origin + 1e3 * rows[..., 0]
        z = resonance[key]
        pole = np.column_stack((origin + 1e3*z.real, -2e3*z.imag))
        data["variants"][key] = {"bound": rows.tolist(), "resonance": pole.tolist()}
        print(f"INFO epsilon={key} GeV: bound at g_lat {rows[lat].tolist()}, "
              f"resonance at g_lat {pole[r_lat].tolist()}", flush=True)
    (RESULTS / "shallow-2pp-projection.json").write_text(json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()

# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "sympy>=1.13", "matplotlib>=3.8"]
# ///
"""Steep against gentle S40 paths at the points of the shallow (-,-,+) track.

Run: uv run --script checks/shallow_steep_path_independence.py [libxb.so] [--workers 32]

For each (-,-,+) point of shallow-hqss-partner-limit.json with x <= X_MAX, the pole is refined
again at the same x, from the recorded pole, on a sequence of halved rectangles. The largest
rectangle whose certified path has a leg steeper than 1 (a steep trial of notes/07, S40(a),
bounded by S35(b)) and the largest whose path has slopes at most 1 are kept. Where both exist,
the two poles must agree within POS_TOL, because certified paths give the same D (S40(f)); each
must also reproduce the recorded pole, whichever path the track used. Doubled panel nodes on the
steep rectangle must move its pole by less than POS_TOL.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import tomllib

from baseline_2pp_projection import POS_TOL, RESULTS, XB2C, Params, bind, check
from shallow_1pp_xb_weights import DATA
from shallow_2pp_c_trajectory import LocalFailure
from shallow_hqss_partner_limit import SHEETS, STEM, Path_, s40

X_MAX = 0.45
HALVINGS = 8
GENTLE = 1 + 1e-12  # largest slope of a path with slopes at most 1, with the library's rounding


def compare(lib, p2, path, point):
    """The steep and gentle poles at one track point, and the steep one on doubled nodes."""
    x, origin = point["x"], path.origin(point["x"], 2)
    seed = complex(point["M_MeV"], -point["Gamma_MeV"] / 2) / 1e3 - origin
    radius = min(0.0015, max(2e-5, 0.4 * abs(seed.imag)))
    steep = gentle = None
    for _ in range(HALVINGS + 1):
        try:
            z, cert = s40(lib, p2, path, SHEETS["(-,-,+)"], x, seed, radius)
        except LocalFailure:
            radius /= 2
            continue
        if cert.slope > GENTLE and steep is None:
            steep = {"radius": radius, "E": z, "slope": cert.slope, "depth": cert.depth}
        if cert.slope <= GENTLE:
            gentle = {"radius": radius, "E": z, "depth": cert.depth}
            break
        radius /= 2
    out = {"x": x, "recorded": seed, "steep": steep, "gentle": gentle}
    if steep is not None:
        try:
            z, cert = s40(lib, p2, path, SHEETS["(-,-,+)"], x, steep["E"], steep["radius"],
                          panels=2 * p2.panel_nodes)
            out["doubled"] = {"E": z, "slope": cert.slope}
        except LocalFailure as exc:
            out["doubled"] = {"error": str(exc)}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", nargs="?", type=Path, default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--workers", type=int, default=32, help="threads")
    args = parser.parse_args()
    lib = bind(args.library.resolve())
    ref = json.loads((RESULTS / "g-trajectories-shallow-2pp.json").read_text())
    with (DATA / "central.toml").open("rb") as f:
        mu_fit = tomllib.load(f)["parameters"]["muPV"]
    p2 = Params(**(ref["params"] | {"mu_pv": float("nan")}))
    path = Path_(p2, mu_fit)
    track = json.loads(STEM.with_suffix(".json").read_text())["sheets"]["(-,-,+)"]["points"]
    points = [p for p in track if p["x"] <= X_MAX]
    with ThreadPoolExecutor(args.workers) as pool:
        rows = list(pool.map(lambda p: compare(lib, p2, path, p), points))

    pairs = doubled = 0
    for r in rows:
        s, g = r["steep"], r["gentle"]
        line = f"x={r['x']:.6f}:"
        if s is not None:
            line += (f" steep (box {1e3 * s['radius']:.4f} MeV, slope {s['slope']:.3f}, "
                     f"H {1e3 * s['depth']:.2f} MeV) E={1e3 * s['E']:.9f} MeV;")
        if g is not None:
            line += f" gentle (box {1e3 * g['radius']:.4f} MeV, H {1e3 * g['depth']:.2f} MeV) E={1e3 * g['E']:.9f} MeV"
        print("INFO " + line, flush=True)
        for name, v in (("steep", s), ("gentle", g)):
            if v is not None:
                d = 1e3 * abs(v["E"] - r["recorded"])
                check(d < POS_TOL, f"x={r['x']:.6f}: the {name} path reproduces the recorded pole, |dE|={d:.2g} MeV")
        if s is not None and g is not None:
            pairs += 1
            d = 1e3 * abs(s["E"] - g["E"])
            check(d < POS_TOL, f"x={r['x']:.6f}: steep and gentle paths give the same pole, |dE|={d:.2g} MeV")
        if s is not None:
            dd = r["doubled"]
            check("E" in dd and dd["slope"] > GENTLE,
                  f"x={r['x']:.6f}: the doubled-node rule certifies a steep path again: {dd}")
            doubled += 1
            d = 1e3 * abs(dd["E"] - s["E"])
            check(d < POS_TOL, f"x={r['x']:.6f}: doubled nodes move the steep pole by {d:.2g} MeV")
    check(pairs > 0, f"{pairs} points with both a steep and a gentle path; {doubled} doubled-node repeats")

    def c(z):
        return None if z is None else [1e3 * z.real, 1e3 * z.imag]

    out = [{"x": r["x"], "recorded_E_MeV": c(r["recorded"]),
            **{k: None if r[k] is None else {**{q: v for q, v in r[k].items() if q != "E"}, "E_MeV": c(r[k]["E"])}
               for k in ("steep", "gentle")},
            "doubled_E_MeV": c(r.get("doubled", {}).get("E"))} for r in rows]
    (RESULTS / "shallow-steep-path-independence.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()

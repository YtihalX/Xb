# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "scipy>=1.15", "matplotlib>=3.8"]
# ///
"""Nearest-pole 2++ mass RMS versus the contact C, and its minima (TODO.md, second item).

Run: uv run --script checks/c_fit_2pp.py [libxb.so]
C alone is free; V0 is held at the baseline (371.47 MeV) or shallow (361.60 MeV) value,
Lambda=4 GeV, g_lat, N=4, six channels, no projector. Delta M is the RMS over the PDG 2026
chi_b2(1P,2P,3P) central masses of (M_nearest - M_PDG), M_nearest the bound pole nearest
to each mass (shallow-transfer definition in NOTEBOOK.md).

Scan: with J^ and D~_OME from the cache of c_trajectories_2pp.py (independent of C, V0, g),
    F(E; theta) = D~_OME(E) [sin(theta) det A0 + cos(theta) det M] / prod(E - eps_n^(0)),   C = tan(theta),
is regular in E and covers C = +-infinity at theta = pi/2. Bound states are its zeros on the
cached real-energy grid (linear interpolation). Each local minimum in theta is refined by a
bounded scalar search. At every minimum the three nearest poles are solved again from the full
xb_det of a model built with that C, on the production and on doubled nodes.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
XB2C = HERE.parent / "code/xb2c"
sys.path.insert(0, str(XB2C / "scripts"))
from baseline_compact import Params  # noqa: E402
from c_trajectories_2pp import CACHE, PDG, archive, create, parts  # noqa: E402
from baseline_1pp_cutoff_fit import full_root, library  # noqa: E402

STEM = XB2C / "results/c-fit-2pp"
THETAS = np.linspace(-np.pi / 2, np.pi / 2, 18001)[1:]  # (-pi/2, pi/2]: every C once
POS_TOL = 1e-4  # MeV, full-determinant agreement
TARGET = np.array([m for _, m in PDG])


def check(ok, msg):
    print(f"{'PASS' if ok else 'FAIL'} {msg}", flush=True)
    if not ok:
        raise SystemExit(msg)


class Scan:
    def __init__(self, base):
        cache = np.load(CACHE)
        self.e, j, l, s = cache["energies"], cache["jhat"], cache["logdet"], cache["sign"]
        p = Params(**(base["params"] | {"mu_pv": float("nan"), "panel_nodes": 16}))
        self.g, self.v_base, self.origin = p.g, p.v0, 2e3 * p.m_Bstar
        self.j = j
        self.eps0 = np.array(base["bare"])
        # D~_OME carries the decoupled bare zeros prod(E - eps0) of its g=0 model; dividing them out
        # leaves D~ = D~_OME g^(2N) S / prod(E - eps0) (c_trajectories_2pp.py), regular below B Bbar.
        self.weight = s * np.exp(l - np.median(l)) / np.prod(self.e[:, None] - self.eps0, axis=1)

    def eps(self, v0):
        return self.eps0 + (v0 - self.v_base)

    def pieces(self, v0):
        da, dm = parts(self.e, self.j, self.eps(v0), self.g)
        return self.weight * da, self.weight * dm

    def roots(self, theta, pieces):
        a, m = pieces
        f = np.sin(theta) * a + np.cos(theta) * m
        i = np.flatnonzero(np.sign(f[:-1]) != np.sign(f[1:]))
        t = f[i] / (f[i] - f[i + 1])
        return self.origin + 1e3 * (self.e[i] + t * (self.e[i + 1] - self.e[i]))

    def compact(self, theta, v0, masses, d=1e-6):
        """P_bb = dE/dV0 at fixed C = -(d_V0 F)/(d_E F) at each grid zero (c_trajectories_2pp.py)."""
        f = lambda v: np.sin(theta) * self.pieces(v)[0] + np.cos(theta) * self.pieces(v)[1]
        f0, dv = f(v0), (f(v0 + d) - f(v0 - d)) / (2 * d)
        e = (np.asarray(masses) - self.origin) / 1e3
        i = np.searchsorted(self.e, e) - 1
        t = (e - self.e[i]) / (self.e[i + 1] - self.e[i])
        slope = (f0[i + 1] - f0[i]) / (self.e[i + 1] - self.e[i])
        return -(dv[i] + t * (dv[i + 1] - dv[i])) / slope


def nearest(masses):
    idx = np.argmin(abs(masses[None, :] - TARGET[:, None]), axis=1)
    picked = masses[idx]
    return picked, float(np.sqrt(np.mean((picked - TARGET)**2)))


def full_masses(lib, params, contact, v0, seeds, every, nodes):
    p = Params(**({f: getattr(params, f) for f, _ in Params._fields_} | {"contact": contact, "v0": v0,
                                                                         "panel_nodes": nodes}))
    model = create(lib, p)
    try:
        width, bb = 0.2e-3, 2 * p.m_B - 2 * p.m_Bstar  # GeV

        def root(m):
            e = (m - 2e3 * p.m_Bstar) / 1e3
            gap = min((abs(m - x) for x in every if x != m), default=np.inf) / 1e3  # nearest other zero
            return 2e3 * p.m_Bstar + 1e3 * full_root(lib, model, e, min(width, (bb - e) / 2, gap / 3))

        with ThreadPoolExecutor(len(seeds)) as pool:
            return np.array(list(pool.map(root, seeds)))
    finally:
        lib.xb_model_destroy(model)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--plot-only", action="store_true")
    args = parser.parse_args()
    if args.plot_only:
        plot(json.loads(STEM.with_suffix(".json").read_text()))
        return
    lib = library(args.library)
    base, shallow = archive("baseline"), archive("shallow")
    scan = Scan(base)
    params = Params(**(base["params"] | {"mu_pv": float("nan")}))
    out = {"PDG_MeV": TARGET.tolist(), "definition": "nearest bound pole to each PDG mass", "cases": {}}
    for name, run in (("baseline", base), ("shallow", shallow)):
        c0, v0 = run["params"]["contact"], run["params"]["v0"]
        pieces = scan.pieces(v0)

        def dm(theta):
            return nearest(scan.roots(theta, pieces))[1]

        curve = np.array([dm(t) for t in THETAS])
        # Reproduce the archived masses at the fitted C.
        theta0 = np.arctan(c0)
        start_masses, start_dm = nearest(scan.roots(theta0, pieces))
        archived = json.loads((XB2C / f"results/{name}-2pp-compact.json").read_text())
        ref = np.array([r["mass_MeV"] for r in archived])
        inside = scan.roots(theta0, pieces)
        inside = inside[inside > scan.origin - 800]
        check(len(inside) == len(ref) and np.max(abs(inside - ref)) < 1e-2,
              f"{name}: grid zeros at the fitted C reproduce the archived masses within 0.01 MeV "
              f"(max {np.max(abs(inside - ref)):.2g})")
        dp = np.max(abs(scan.compact(theta0, v0, inside) - [r["compact_weight"] for r in archived]))
        check(dp < 1e-2, f"{name}: grid P_bb at the fitted C reproduces the archived residue weights within 0.01 "
              f"(max {dp:.1e})")
        minima = []
        idx = [i for i in range(1, len(THETAS) - 1) if curve[i] <= curve[i - 1] and curve[i] <= curve[i + 1]]
        for i in idx:
            r = minimize_scalar(dm, bounds=(THETAS[i - 1], THETAS[i + 1]), method="bounded",
                                options={"xatol": 1e-10})
            minima.append((float(r.x), float(r.fun)))
        # Descent from the fitted C along the scan.
        i = int(np.argmin(abs(THETAS - theta0)))
        while True:
            nbrs = [k for k in (i - 1, i + 1) if 0 <= k < len(THETAS)]
            k = min(nbrs, key=lambda k: curve[k])
            if curve[k] >= curve[i]:
                break
            i = k
        r = minimize_scalar(dm, bounds=(THETAS[max(i - 1, 0)], THETAS[min(i + 1, len(THETAS) - 1)]),
                            method="bounded", options={"xatol": 1e-10})
        local = float(r.x)
        best = min(minima, key=lambda m: m[1])[0]
        cases = [("fitted C", theta0)] + [
            (("global minimum" if t == best else "local minimum")
             + (", descent from fitted C" if abs(t - local) < 1e-6 else ""), t) for t, _ in sorted(minima)]
        records = []
        for label, theta in cases:
            masses, value = nearest(scan.roots(theta, pieces))
            contact = np.tan(theta)
            every = scan.roots(theta, pieces)
            full = full_masses(lib, params, contact, v0, masses, every, 16)
            doubled = full_masses(lib, params, contact, v0, masses, every, 32)
            check(np.max(abs(full - masses)) < 0.1,
                  f"{name}, {label}: full xb_det poles within 0.1 MeV of the linear grid zeros (max {np.max(abs(full - masses)):.2g} MeV)")
            rms = float(np.sqrt(np.mean((full - TARGET)**2)))
            records.append({"label": label, "theta": theta, "C_GeV^-2": contact, "Delta_M_grid_MeV": value,
                            "nearest_full_MeV": full.tolist(), "residuals_MeV": (full - TARGET).tolist(),
                            "nearest_P_bb": scan.compact(theta, v0, masses).tolist(),
                            "Delta_M_MeV": rms, "doubled_node_shift_MeV": (doubled - full).tolist(),
                            "all_bound_masses_MeV": every.tolist(),
                            "all_bound_P_bb": scan.compact(theta, v0, every).tolist()})
            print(f"INFO {name} {label}: C={contact:.6f} GeV^-2, nearest {np.round(full, 4).tolist()} MeV "
                  f"(P_bb {np.round(100 * scan.compact(theta, v0, masses), 2).tolist()}%), "
                  f"residuals {np.round(full - TARGET, 3).tolist()}, Delta M={rms:.4f} MeV "
                  f"(doubled-node |shift| max {np.max(abs(doubled - full)):.1e} MeV); all bound: "
                  + ", ".join(f"{m:.3f} ({100 * w:.1f}%)" for m, w in zip(every, scan.compact(theta, v0, every))),
                  flush=True)
        out["cases"][name] = {"V0_MeV": 1e3 * v0, "C_fit_GeV^-2": c0, "records": records,
                              "local_minima": [{"theta": t, "C_GeV^-2": float(np.tan(t)), "Delta_M_grid_MeV": v}
                                               for t, v in minima],
                              "scan": {"theta": THETAS[::10].tolist(), "Delta_M_MeV": curve[::10].tolist()}}
        print(f"INFO {name}: {len(minima)} local minima; lowest five: " + ", ".join(
            f"C={np.tan(t):.4g} ({v:.3f} MeV)" for t, v in sorted(minima, key=lambda m: m[1])[:5]), flush=True)
    STEM.with_suffix(".json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    plot(out)


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), layout="constrained")
    ticks = [-np.inf, -5, -2, -1, 0, 1, 2, 5, np.inf]
    for ax, (name, case) in zip(axes, data["cases"].items(), strict=True):
        th, y = np.array(case["scan"]["theta"]), np.array(case["scan"]["Delta_M_MeV"])
        ax.plot(th, y, lw=1, color="C0")
        for r in case["records"]:
            marker = "s" if r["label"] == "fitted C" else "*" if r["label"].startswith("global") else "o"
            ax.plot(r["theta"], r["Delta_M_MeV"], marker, ms=9, mec="k", label=f"{r['label']}: "
                    f"$C={r['C_GeV^-2']:.3g}$, $\\Delta M={r['Delta_M_MeV']:.2f}$ MeV")
        ax.set_xticks([np.arctan(t) for t in ticks], [r"$\pm\infty$" if np.isinf(t) else f"{t:g}" for t in ticks])
        ax.set(xlim=(-np.pi / 2, np.pi / 2), xlabel=r"$C$ (GeV$^{-2}$, axis $\arctan C$)",
               ylabel=r"nearest-pole $\Delta M$ (MeV)", title=f"{name}: $V_0={case['V0_MeV']:.2f}$ MeV")
        ax.grid(alpha=.2)
        ax.legend(fontsize=8, frameon=False)
    for ext in ("png", "pdf"):
        fig.savefig(STEM.with_suffix(f".{ext}"), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    main()

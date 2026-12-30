# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "scipy>=1.11", "matplotlib>=3.8"]
# ///
"""Track the archived shallow-fit 2++ poles at fixed C, V0, cutoff and bare tower.

The physical-sheet levels use the same OME-separated determinant and bound-state
weights as g_trajectories_2pp.py. The resonance is followed from its archived
zero by full-determinant solves on certified local S40 contours on (-,-,+).
In the lower E half-plane k_VV = -sqrt(2 mu_VV E) on this sheet (principal sqrt).

    uv run --script code/xb2c/scripts/g_trajectories_shallow_2pp.py [libxb.so]
    uv run --script code/xb2c/scripts/g_trajectories_shallow_2pp.py --plot-only
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from dataclasses import dataclass
import json
from pathlib import Path

from baseline_compact import Cplx, Info, Params, Rect, Sheet, bind, call
from g_trajectories_2pp import E_LO, G_MAX, N_G, POS_TOL, WEIGHT_TOL, Window, colored, create, refine, scan
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator
import numpy as np

XB2C = Path(__file__).resolve().parents[1]
RESULTS = XB2C / "results"
STEM = "g-trajectories-shallow-2pp"
DATA = RESULTS / f"{STEM}.json"
PHYSICAL = Sheet(1, 1, 1)
RESONANCE = Sheet(-1, -1, 1)
RESONANCE_LABEL = "(-,-,+)"
JUMP = 0.005  # GeV: largest accepted displacement between continuation anchors
MIN_STEP = 1e-4  # in (g/g_lat)^2
CURVE_TOL = 0.00003  # GeV: midpoint departure from the plotted chord


@dataclass(frozen=True)
class Pole:
    y: float  # (g/g_lat)^2, including the decoupled limit at y = 0
    energy: complex
    residual: float


def require(ok, message):
    if not ok:
        raise ValueError(message)


def local_pole(lib, params, y, seed, radius):
    if seed.imag > 0:
        raise ValueError(f"predictor left the lower half-plane: E={seed}")
    rect = Rect(seed.real - radius, seed.real + radius, seed.imag - radius, min(0, seed.imag + radius))
    z, ok, residual, _ = refine(lib, params, params.g * np.sqrt(y), rect, RESONANCE, seed)
    require(ok and abs(z - seed) < radius, f"no local zero around E={seed} with radius {1e3 * radius:.3f} MeV")
    return Pole(y, z, residual)


def follow(lib, params, anchor, end):
    """Predict and correct on the same sheet; never change signs at a projected threshold."""
    branch = [anchor]
    step = 0.25
    while branch[-1].y != end:
        a = branch[-1]
        y = end if abs(end - a.y) <= step else a.y + np.copysign(step, end - a.y)
        seed = a.energy
        if len(branch) > 1:
            b = branch[-2]
            seed += (a.energy - b.energy) * ((y - a.y) / (a.y - b.y))
        # Shrink the box with a rejected step: certifying a neighbourhood is harder than certifying its centre.
        radius = min(0.004, 0.0003 + 0.010 * abs(y - a.y) + 0.25 * abs(seed - a.energy))
        try:
            require(abs(seed - a.energy) <= JUMP, "predictor step too large")
            p = local_pole(lib, params, y, seed, radius)
            require(abs(p.energy - a.energy) <= JUMP, "corrector step too large")
        except ValueError as exc:
            step = abs(y - a.y) / 2
            if step < MIN_STEP:
                return branch, f"toward {np.sqrt(end):g} g_lat at {np.sqrt(y):.6f} g_lat: {exc}"
        else:
            branch.append(p)
            step = min(0.25, 1.5 * step)
    return branch, None


def resonance_track(lib, params, archived):
    anchor = local_pole(lib, params, 1.0, archived, 0.001)
    delta = abs(anchor.energy - archived)
    require(1e3 * delta <= POS_TOL, f"g_lat resonance differs from archive by {1e3 * delta:.3g} MeV")
    print(f"PASS g_lat resonance vs archive: |dE|={1e3 * delta:.2g} MeV", flush=True)
    with ThreadPoolExecutor() as pool:
        lo = pool.submit(follow, lib, params, anchor, 0.0)
        hi = pool.submit(follow, lib, params, anchor, G_MAX**2)
        (left, low_limit), (right, high_limit) = lo.result(), hi.result()
        track = left[:0:-1] + right
        print(f"INFO resonance anchors: {len(track)} on {RESONANCE_LABEL}, from "
              f"{np.sqrt(track[0].y):.6f} to {np.sqrt(track[-1].y):.6f} g_lat", flush=True)
        intervals = list(zip(track, track[1:]))

        def midpoint(ab):
            a, b = ab
            seed = (a.energy + b.energy) / 2
            return local_pole(lib, params, (a.y + b.y) / 2, seed, min(0.002, 0.0004 + abs(b.energy - a.energy) / 3))

        # Verify continuity/resolution with additional full solves between the anchors.
        worst = 0.0
        while intervals:
            more = []
            for (a, b), mid in zip(intervals, pool.map(midpoint, intervals)):
                track.append(mid)
                deviation = abs(mid.energy - (a.energy + b.energy) / 2)
                if deviation > CURVE_TOL:
                    require((b.y - a.y) / 2 >= MIN_STEP, "resonance chord does not resolve the pole trajectory")
                    more.extend([(a, mid), (mid, b)])
                else:
                    worst = max(worst, deviation)
            intervals = more
    track.sort(key=lambda p: p.y)
    print(f"PASS {len(track)} resonance samples; largest accepted midpoint correction {1e3 * worst:.3g} MeV "
          f"and max |D~|={max(p.residual for p in track):.2g}", flush=True)
    return track, [limit for limit in (low_limit, high_limit) if limit is not None]


def bound_track(lib, params, eps, e_bb, archived, gs, i_lat):
    def grid(lo, hi, step):
        return np.linspace(lo, hi, 1 + int(np.ceil((hi - lo) / step)))

    def around(i, n):
        ends = sorted([archived[i], eps[n]])
        return grid(ends[0] - 0.012, ends[1] + 0.012, 0.0008)

    # The three isolated levels and the pair below BB stay in disjoint windows.
    # Sample the pair more closely at the position of the almost stationary upper level at g_lat.
    e_top = e_bb - grid(np.sqrt(0.001), np.sqrt(e_bb - archived[-2] + 0.030), 0.0012)**2
    e_top = np.unique(np.r_[e_top, grid(archived[-1] - 0.001, archived[-1] + 0.001, 0.00006)])
    grids = [around(0, 0), grid(archived[1] - 0.012, archived[1] + 0.012, 0.0008), around(2, 1), e_top]
    lengths = np.cumsum(list(map(len, grids)))[:-1]
    data = scan(lib, params, np.concatenate(grids), e_bb)
    windows = [Window(e, j, logdet, sign, i == 3, e_bb, eps, 1 / params.contact)
               for i, (e, j, logdet, sign) in enumerate(zip(grids, *(np.split(a, lengths) for a in data)))]
    energies, weights = np.empty((len(gs), 5)), np.empty((len(gs), 5, len(eps)))
    for i, g in enumerate(gs):
        entries = []
        for w, count in zip(windows, (1, 1, 1, 2)):
            f, h, _ = w.splines(g)
            # Both levels can fall between the same two knots at the avoided crossing.
            xs = f.roots(extrapolate=False)
            require(len(xs) == count, f"expected {count} bound roots in window at g={1e3 * g:.4f} MeV; got {xs}")
            entries.extend((w.x_to_e(x), h(x) / (f(x, 1) * w.dxde(x))) for x in xs)
        energies[i], weights[i] = zip(*sorted(entries, key=lambda r: r[0]))
    require(np.all(energies < e_bb), "a bound-state root left the physical-sheet window")
    require(np.all((-WEIGHT_TOL <= weights) & (weights <= 1 + WEIGHT_TOL)), "invalid bound-state weights")

    residues = sorted(json.loads((RESULTS / "shallow-2pp-compact.json").read_text()), key=lambda r: r["mass_MeV"])
    mass_error = 1e3 * np.max(abs(energies[i_lat] - archived))
    weight_error = np.max(abs(weights[i_lat] - [r["bare_weights"] for r in residues]))
    require(mass_error <= POS_TOL and weight_error <= WEIGHT_TOL,
            f"g_lat disagrees with archive: max |dE|={mass_error:.3g} MeV, max |dP_n|={weight_error:.3g}")
    print(f"PASS five bound poles at every g; g_lat vs archive: max |dE|={mass_error:.2g} MeV, "
          f"max |dP_n|={weight_error:.2g}", flush=True)

    closest = int(np.argmin(energies[:, -1] - energies[:, -2]))
    bare_error = 1e3 * np.max(abs(energies[0, [0, 2, 4]] - eps[:3]))
    require(bare_error <= POS_TOL, f"decoupled 1P, 2P, 3P endpoints: max |dE|={bare_error:.3g} MeV")
    rect = Rect(E_LO, e_bb - 1e-5, -1e-6, 1e-6)
    jobs = [(gs[i], e) for i in (0, closest, len(gs) - 1) for e in energies[i]]
    with ThreadPoolExecutor(max_workers=len(jobs)) as pool:
        roots = list(pool.map(lambda job: refine(lib, params, job[0], rect, PHYSICAL, complex(job[1])), jobs))
    error = max(1e3 * abs(root - e) for (_, e), (root, _, _, _) in zip(jobs, roots))
    require(all(ok for _, ok, _, _ in roots) and error <= POS_TOL, f"bound interpolation vs full solves: {error:.3g} MeV")
    print(f"PASS bare endpoints at g=0: max |dE|={bare_error:.2g} MeV; {len(jobs)} full bound-state solves "
          f"at the endpoints and closest approach: max |dE|={error:.2g} MeV", flush=True)
    return energies, weights, closest


def compute(lib):
    lib.xb_det.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_void_p, Cplx, ct.POINTER(Cplx), ct.c_size_t, ct.c_void_p]
    lib.xb_det.restype = ct.c_int32
    with (RESULTS / "shallow-2pp.jsonl").open() as f:
        head, *_, summary = map(json.loads, f)
    params = Params(**(head["params"] | {"mu_pv": float("nan")}))
    info = Info()
    model = create(lib, params)
    try:
        call(lib.xb_model_info, model, ct.byref(info))
    finally:
        lib.xb_model_destroy(model)
    eps = np.array([b.energy for b in info.bare[:info.n_bare]])
    m_vv = 2000 * params.m_Bstar  # MeV
    to_mass = lambda e: m_vv + 1e3 * np.asarray(e)
    phys = sorted((p for p in summary["poles"] if p["sheet"] == "(+,+,+)"), key=lambda p: p["E"][0])
    archived, = (complex(*p["E"]) for p in summary["poles"] if p["sheet"] == RESONANCE_LABEL)
    bound_seeds = [p["E"][0] for p in phys]
    gs = np.linspace(0.0, G_MAX * params.g, N_G)
    i_lat = int(np.argmin(abs(gs - params.g)))
    gs[i_lat] = params.g
    with ThreadPoolExecutor(max_workers=2) as pool:
        resonant = pool.submit(resonance_track, lib, params, archived)
        bound = pool.submit(bound_track, lib, params, eps, info.threshold[0], bound_seeds, gs, i_lat)
        e, weights, closest = bound.result()
        poles, limits = resonant.result()

    zs = np.array([p.energy for p in poles])
    k = -np.sqrt(2 * info.reduced_mass[2] * zs)  # physical branch of VV, for Im E <= 0
    require(np.all(k.imag >= 0) and np.all(k.real <= 0), "wrong VV momentum branch")
    require(np.max(abs(k**2 / (2 * info.reduced_mass[2]) - zs)) < 1e-12, "VV momentum does not reconstruct E")
    print("PASS VV momenta on the + branch reconstruct every complex energy", flush=True)
    rg = 1e3 * params.g * np.sqrt([p.y for p in poles])
    for i in sorted({0, int(np.argmin(abs(rg - 1e3 * params.g))), len(poles) - 1}):
        print(f"INFO g={rg[i]:.6f} MeV: E={1e3 * zs[i]:.6f} MeV; k_VV={1e3 * k[i]:.6f} MeV", flush=True)
    for limit in limits:
        print(f"LIMIT {limit}", flush=True)
    return {
        "params": head["params"], "g_lat_MeV": 1e3 * params.g, "g_max_over_g_lat": G_MAX,
        "thresholds_MeV": to_mass(info.threshold).tolist(), "bare_MeV": to_mass(eps).tolist(),
        "bound": {"pole_ids_at_g_lat": [p["id"] for p in phys], "g_MeV": (1e3 * gs).tolist(),
                  "M_MeV": to_mass(e).tolist(), "P_n": weights.tolist(), "closest_index": closest},
        "resonance": {"sheet": RESONANCE_LABEL, "limits": limits, "g_MeV": rg.tolist(),
                      "M_MeV": to_mass(zs.real).tolist(), "Gamma_MeV": (-2e3 * zs.imag).tolist(),
                      "k_VV_MeV": (1e3 * np.column_stack([k.real, k.imag])).tolist(),
                      "abs_D": [p.residual for p in poles]},
    }


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(RESULTS / f"{stem}.{ext}", dpi=200)
    plt.close(fig)


def plot_k(data):
    gl = data["g_lat_MeV"]
    res = data["resonance"]
    g = np.array(res["g_MeV"])
    x, y = np.array(res["k_VV_MeV"]).T
    fig, ax = plt.subplots(figsize=(7.8, 4.9), layout="constrained")
    lc = colored(ax, x, y, g, Normalize(0, gl * data["g_max_over_g_lat"]), linewidth=3)
    ax.autoscale()
    ax.margins(0.13)
    ax.set_aspect("equal", adjustable="datalim")
    marks = [(0, "s", r"$g=0$" if g[0] == 0 else "lowest certified $g$"),
             (np.argmin(abs(g - gl)), "o", r"$g=g_{\rm lat}$"),
             (-1, "^", r"$g=1.5\,g_{\rm lat}$" if np.isclose(g[-1], gl * data["g_max_over_g_lat"])
              else "highest certified $g$")]
    for i, marker, label in marks:
        ax.plot(x[i], y[i], marker=marker, ls="none", mfc="white", mec="black", ms=7, mew=1.1, label=label, zorder=5)
    ax.legend(loc="best", framealpha=0.95)
    ax.grid(alpha=0.2)
    ax.set_xlabel(r"$\operatorname{Re} k_{B^*\bar B^*}$ (MeV)")
    ax.set_ylabel(r"$\operatorname{Im} k_{B^*\bar B^*}$ (MeV)")
    text = r"$k_{B^*\bar B^*}^2=2\mu_{B^*\bar B^*}(M-2m_{B^*}-i\Gamma/2)$"
    ax.set_title(rf"Shallow-$X_b$ fit: $2^{{++}}$ pole on ${res['sheet']}$" + "\n" + text)
    cbar = fig.colorbar(lc, ax=ax)
    cbar.set_label(r"Bare–continuum coupling $g$ (MeV)")
    ticks = [0, gl / 2, gl, gl * data["g_max_over_g_lat"]]
    cbar.set_ticks(ticks, labels=["0", *(f"{tick:.2f}" for tick in ticks[1:])])
    save(fig, "g-resonance-k-shallow-2pp")


def plot_levels(data):
    gl = data["g_lat_MeV"]
    g = np.array(data["bound"]["g_MeV"])
    m = np.array(data["bound"]["M_MeV"])
    p = np.array(data["bound"]["P_n"]).sum(axis=-1)
    i_lat = np.argmin(abs(g - gl))
    i_close = data["bound"]["closest_index"]
    res = data["resonance"]
    bare = data["bare_MeV"]
    threshold = data["thresholds_MeV"]
    norm = Normalize(0, 1)
    fig = plt.figure(figsize=(10.6, 5.25))
    blocks = fig.add_gridspec(1, 2, left=0.083, right=0.93, bottom=0.178, top=0.90, wspace=0.27)
    ll = blocks[0].subgridspec(4, 1, height_ratios=[2.7, 1, 1, 1], hspace=0.15)
    rr = blocks[1].subgridspec(2, 1, height_ratios=[1.2, 1], hspace=0.43)
    zz = rr[0].subgridspec(1, 2, width_ratios=[1, 0.037], wspace=0.06)
    first = fig.add_subplot(ll[0])
    left = [first] + [fig.add_subplot(ll[i], sharex=first) for i in range(1, 4)]
    zoom, cax = fig.add_subplot(zz[0]), fig.add_subplot(zz[1])
    weight = fig.add_subplot(rr[1])

    def style(ax):
        ax.axvspan(gl, g[-1], color="0.94", zorder=0)
        ax.axvline(gl, color="0.35", ls="-.", lw=0.8)

    def draw(ax, indices):
        style(ax)
        for j in indices:
            line = colored(ax, g, m[:, j], p[:, j], norm, linewidth=2)
        ax.plot([gl] * len(indices), m[i_lat, indices], "o", mfc="none", mec="black", ms=4.5, zorder=4)
        for v in bare:
            if ax.get_ylim()[0] < v < ax.get_ylim()[1]:
                ax.plot(0, v, "s", mfc="none", mec="C3", ms=5, clip_on=False, zorder=4)
        return line

    upper = np.r_[m[:, -2:].ravel(), res["M_MeV"], threshold]
    first.set_ylim(upper.min() - 6, upper.max() + 10)
    draw(first, [3, 4])
    first.plot(res["g_MeV"], res["M_MeV"], "--", color="C1", linewidth=1.9)
    j_lat = np.argmin(abs(np.array(res["g_MeV"]) - gl))
    first.plot(gl, res["M_MeV"][j_lat], "o", mfc="white", mec="C1", ms=4.5, zorder=4)
    for t, label, side in zip(threshold, (r"$B\bar B$", r"$B\bar B^*$", r"$B^*\bar B^*$"), (1, -1, -1)):
        first.axhline(t, lw=0.85, ls=":", color="0.5")
        first.annotate(label, (g[-1], t), (-5, 3 * side), textcoords="offset points", ha="right",
                       va="bottom" if side > 0 else "top", color="0.35", fontsize=9)
    first.set_title(r"Shallow-$X_b$ fit: $2^{++}$ poles at fixed $C$, $V_0$, $\Lambda$, $N$")
    for ax, j, label in zip(left[1:], [2, 1, 0], [r"bare $2P$", f"{m[0, 1]:.2f} MeV at $g=0$", r"bare $1P$"]):
        ax.set_ylim(m[:, j].min() - 1.6, m[:, j].max() + 1.6)
        draw(ax, [j])
        side = 1 if j == 1 else -1
        ax.annotate(label, (0, m[0, j]), (6, 2 * side), textcoords="offset points", fontsize=9,
                    va="bottom" if side > 0 else "top")
        ax.yaxis.set_major_locator(MaxNLocator(3))
    for ax in left[:-1]:
        ax.tick_params(axis="x", bottom=False, labelbottom=False)
    first.set_xlim(0, g[-1])
    left[-1].set_xlabel(r"Bare–continuum coupling $g$ (MeV)")
    fig.supylabel("Mass (MeV)", x=0.012)

    gc = g[i_close]
    zoom.set_xlim(max(0, gc - 7), min(g[-1], gc + 7))
    near = (g >= zoom.get_xlim()[0]) & (g <= zoom.get_xlim()[1])
    zoom.set_ylim(m[near, -2].min() - 0.4, m[near, -1].max() + 0.5)
    lc = draw(zoom, [3, 4])
    zoom.annotate("", (gc, m[i_close, -2]), (gc, m[i_close, -1]),
                  arrowprops=dict(arrowstyle="<->", color="C3", shrinkA=0, shrinkB=0))
    zoom.set_title(f"Avoided crossing: {m[i_close, -1] - m[i_close, -2]:.2f} MeV gap")
    zoom.set_xlabel(r"$g$ (MeV)")
    zoom.set_ylabel("Mass (MeV)")
    zoom.ticklabel_format(axis="y", style="plain", useOffset=False)
    fig.colorbar(lc, cax=cax).set_label(r"$\mathcal{P}_{\bar bb}$ (line colour)")

    style(weight)
    for j, label in enumerate([r"$1P$", f"{m[0, 1]:.2f}", r"$2P$", f"{m[0, 3]:.2f}", r"$3P$"]):
        weight.plot(g, p[:, j], label=label, color=f"C{j}", lw=1.45, ls="--" if j in (1, 2) else "-")
    weight.set_xlim(0, g[-1])
    weight.set_ylim(-0.025, 1.025)
    weight.set_xlabel(r"$g$ (MeV)")
    weight.set_ylabel(r"$\mathcal{P}_{\bar bb}$")
    weight.legend(ncols=2, loc="center right", fontsize=8.8, title=r"Bound endpoints at $g=0$",
                  title_fontsize=8.8, columnspacing=0.9, handlelength=1.4)
    fig.text(0.012, 0.050,
             rf"Dashed orange: pole mass $M$ on ${res['sheet']}$; "
             rf"$\Gamma(g_{{\rm lat}})=$ {res['Gamma_MeV'][j_lat]:.2f} MeV. No probability shown for the resonance.",
             fontsize=9.5)
    fig.text(0.012, 0.018, rf"Squares: bare levels. Circles: poles at $g_{{\rm lat}}=$ {gl:.2f} MeV. "
             r"Shaded: $g>g_{\rm lat}$.", fontsize=9.5)
    save(fig, STEM)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path, nargs="?", default=XB2C / "zig-out/lib/libxb.so")
    parser.add_argument("--plot-only", action="store_true", help="render the saved pole data without recomputing it")
    args = parser.parse_args()
    if args.plot_only:
        data = json.loads(DATA.read_text())
    else:
        data = compute(bind(args.library))
        DATA.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    plt.rcParams.update({"font.family": "Liberation Sans", "mathtext.fontset": "cm", "pdf.fonttype": 42,
                         "font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11})
    plot_k(data)
    plot_levels(data)
    return int(bool(data["resonance"]["limits"]))


if __name__ == "__main__":
    raise SystemExit(main())

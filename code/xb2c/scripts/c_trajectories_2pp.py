# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy>=1.26", "matplotlib>=3.8"]
# ///
"""Bound-state poles of the 2++ amplitude as functions of the contact C (cf. Xb.tex, Fig. levels).

xb.h, xb_jhat: J^ = F^T G (1 + V^(OME) G)^(-1) F depends on neither C, V0 nor g, and
    D~(E) = D~_OME(E) det(1 + v^ J^),   v^ = diag(g^2/(E - eps_n), C),
with D~_OME the determinant of the model with g = C = 0. With A0 = J^ + diag((E - eps_n)/g^2, 0)
and M its bare block this gives
    D~(E; C, V0) = D~_OME(E) g^(2N) S(E; C, V0) / prod_n (E - eps_n^(0)),   S = C det A0 + det M,
where eps_n^(0) are the bare energies of the model D~_OME was computed with. S is linear in C and V0
enters only through eps_n = eps_n^(0) + (V0 - V0^(0)), so one pass over a real energy grid gives the
bound states for every C and V0. The factor D~_OME cancels the poles of S where the OME alone binds.
Along a level, P_bb = dE/dV0 at fixed C (Feynman-Hellmann; algebraically the residue normalisation of
Xb.tex, Eq. (Pbb)) = -(d_V0 S)/(d_E S).

Run from the repository root with libxb.so linked as described in baseline_compact.py:
    uv run --script code/xb2c/scripts/c_trajectories_2pp.py <libxb.so>
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
import json
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"
sys.path.insert(0, str(HERE))
from baseline_compact import Certificate, Cplx, Info, Params, Rect, Sheet, bind, call  # noqa: E402

CACHE = RESULTS / "c-scan-2pp.npz"
E_LO, WINDOW = -2.0, -0.8  # GeV from 2 m_B*: scan floor; floor of the archived bound-state search
C_GRID = np.linspace(3.5, -18.0, 1291)  # GeV^-2
PDG = [(1, 9912.21), (2, 10268.65), (3, 10524.02)]  # MeV, PDG 2026 chi_b2(nP)
POS_TOL, WEIGHT_TOL, IDENTITY_TOL = 1e-6, 1e-4, 1e-9  # MeV; absolute probability; relative


def archive(name):
    with (RESULTS / f"{name}-2pp.jsonl").open() as f:
        return json.loads(next(f))


def create(lib, params):
    model = ct.c_void_p()
    call(lib.xb_model_create, ct.byref(params), ct.byref(model))
    return model


def with_ws(lib, model, job):
    ws = ct.c_void_p()
    call(lib.xb_ws_create, model, ct.byref(ws))
    try:
        return job(ws)
    finally:
        lib.xb_ws_destroy(ws)


class Kernel:
    """J^(E) and log D~_OME(E) on the real path below the BB threshold."""

    def __init__(self, lib, params, e_hi):
        self.lib = lib
        lib.xb_det.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_void_p, Cplx, ct.POINTER(Cplx), ct.c_size_t,
                               ct.c_void_p]
        lib.xb_det.restype = ct.c_int32
        self.full = create(lib, params)
        self.ome = create(lib, Params(**{f: getattr(params, f) for f, _ in Params._fields_} | {"g": 0.0,
                                                                                               "contact": 0.0}))
        size = ct.c_size_t()
        call(lib.xb_plan_size, self.full, ct.byref(size))
        self.plans = {}
        for name, model in (("full", self.full), ("ome", self.ome)):
            plan, cert = ct.create_string_buffer(size.value), Certificate()
            call(lib.xb_certify, model, Rect(E_LO, e_hi, -1e-6, 1e-6), Sheet(1, 1, 1), 1, plan, ct.byref(cert))
            if cert.failed or cert.depth != 0 or any(cert.node):
                raise ValueError("Expected a certified real path below the BB threshold")
            self.plans[name] = plan

    def close(self):
        self.lib.xb_model_destroy(self.full)
        self.lib.xb_model_destroy(self.ome)

    def jhat(self, ws, e):
        out = np.empty((5, 5), np.complex128)
        call(self.lib.xb_jhat, self.full, ws["full"], self.plans["full"], Cplx(e, 0.0), out.size,
             out.ctypes.data_as(ct.POINTER(Cplx)))
        if np.max(np.abs(out.imag)) > 1e-12 * np.max(np.abs(out)):
            raise ValueError("J^ is not real below the BB threshold")
        return out.real

    def logdet(self, ws, e, which="ome"):
        ld = Cplx()
        call(self.lib.xb_det, getattr(self, which), ws[which], self.plans[which], Cplx(e, 0.0), ct.byref(ld), 0, None)
        if abs(np.sin(ld.im)) > 1e-12:
            raise ValueError("D~ is not real below the BB threshold")
        return ld.re, (1.0 if np.cos(ld.im) > 0 else -1.0)

    def session(self, job):
        return with_ws(self.lib, self.full, lambda wf: with_ws(self.lib, self.ome, lambda wo: job(
            {"full": wf, "ome": wo})))


def parts(e, j, eps, g):
    """det A0 and det M for one or many energies; j real (..., 5, 5)."""
    a0 = j.copy()
    idx = np.arange(4)
    a0[..., idx, idx] += (np.asarray(e)[..., None] - eps) / g**2
    return np.linalg.det(a0), np.linalg.det(a0[..., :4, :4])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    lib = bind(parser.parse_args().library)
    base, shallow = archive("baseline"), archive("shallow")
    c_base, v_base = base["params"]["contact"], base["params"]["v0"]
    c_sh, v_sh = shallow["params"]["contact"], shallow["params"]["v0"]
    params = Params(**(base["params"] | {"mu_pv": float("nan"), "panel_nodes": 16}))
    g, m_star = params.g, 2000 * params.m_Bstar
    info = Info()
    probe = create(lib, params)
    call(lib.xb_model_info, probe, ct.byref(info))
    lib.xb_model_destroy(probe)
    eps0 = np.array([info.bare[i].energy for i in range(info.n_bare)])
    thr = info.threshold[0]
    eps = lambda v0: eps0 + (v0 - v_base)
    prod0 = lambda e: np.prod(np.asarray(e)[..., None] - eps0, axis=-1)
    # 0.5 MeV steps, 0.1 MeV within 60 MeV of the BB threshold, 5 keV around the close pair near -101 MeV.
    energies = np.union1d(np.concatenate([np.arange(E_LO, -0.15, 5e-4), np.arange(-0.15, thr - 5e-5, 1e-4)]),
                          np.arange(-0.104, -0.099, 5e-6))
    workers = os.cpu_count() or 1
    kernel = Kernel(lib, params, thr - 1e-5)
    try:
        cached = np.load(CACHE) if CACHE.exists() else None
        known = {} if cached is None else {e: i for i, e in enumerate(cached["energies"])}
        missing = np.array([e for e in energies if e not in known])
        rows = {}
        if len(missing):
            def chunk(es):
                return kernel.session(lambda ws: [(e, kernel.jhat(ws, e), *kernel.logdet(ws, e)) for e in es])
            with ThreadPoolExecutor(workers) as pool:
                rows = {r[0]: r[1:] for part in pool.map(chunk, np.array_split(missing, 4 * workers)) for r in part}
        pick = lambda key, k: np.array([rows[e][k] if e in rows else cached[key][known[e]] for e in energies])
        jgrid, lgrid, sgrid = pick("jhat", 0), pick("logdet", 1), pick("sign", 2)
        if len(missing):
            np.savez_compressed(CACHE, energies=energies, jhat=jgrid, logdet=lgrid, sign=sgrid)

        def secular(ws, e, c, v0):
            """D~(E)/(g^(2N) exp(l0)) with D~_OME rescaled by exp(-l0); zero at the poles."""
            j = kernel.jhat(ws, e)
            l, s = kernel.logdet(ws, e)
            da, dm = parts(e, j, eps(v0), g)
            return s * np.exp(l - l0) * (c * da + dm) / prod0(e), j, l, s

        l0 = float(np.median(lgrid))
        # Check the factorisation against the full determinant of the fitted baseline model.
        def identity(ws):
            out = []
            for e in (-1.2, -0.5, -0.105):
                f, *_ = secular(ws, e, c_base, v_base)
                lf, sf = kernel.logdet(ws, e, "full")
                out.append(abs(sf * np.exp(lf - l0 - 2 * len(eps0) * np.log(g)) / f - 1))
            return max(out)
        worst = kernel.session(identity)
        passed = worst < IDENTITY_TOL
        print(f"{'PASS' if passed else 'FAIL'} D~ = D~_OME g^(2N) S / prod(E - eps): max relative deviation "
              f"{worst:.1e} at three energies")

        def weight(ws, e, c, v0):
            """P_bb = -(d_V0 S)/(d_E S) at a root, d_E of the pole-free D~ by central differences."""
            j = kernel.jhat(ws, e)
            l, s = kernel.logdet(ws, e)
            d = 1e-6
            dv = sum(sign * (c * a + m) for sign, (a, m) in ((1, parts(e, j, eps(v0 + d), g)),
                                                             (-1, parts(e, j, eps(v0 - d), g)))) / (2 * d)
            gv = s * np.exp(l - l0) * dv / prod0(e)
            h, previous = 2e-5, None
            for _ in range(8):
                fe = (secular(ws, e + h, c, v0)[0] - secular(ws, e - h, c, v0)[0]) / (2 * h)
                w = -gv / fe
                if previous is not None and abs(w - previous) < 1e-6:
                    return w
                previous, h = w, h / 2
            raise ValueError(f"P_bb did not settle at E = {e}")

        def refine(bracket, c, v0):
            def job(ws):
                lo, hi = bracket
                f = lambda e: secular(ws, e, c, v0)[0]
                flo, fhi, side, e = f(lo), f(hi), 0, lo
                for _ in range(80):  # Illinois regula falsi
                    prev, e = e, (lo * fhi - hi * flo) / (fhi - flo)
                    fe = f(e)
                    if fe == 0 or abs(e - prev) < 1e-13:
                        break
                    if np.sign(fe) == np.sign(fhi):
                        hi, fhi = e, fe
                        flo *= 0.5 if side == -1 else 1
                        side = -1
                    else:
                        lo, flo = e, fe
                        fhi *= 0.5 if side == 1 else 1
                        side = 1
                return e, weight(ws, e, c, v0)
            return kernel.session(job)

        scale = sgrid * np.exp(lgrid - l0) / prod0(energies)  # D~_OME / (exp(l0) prod(E - eps^(0)))

        def levels_at(cvals, v0):
            """Roots of D~ on the grid for each C, by linear interpolation; P_bb from the same bracket."""
            da, dm = parts(energies, jgrid, eps(v0), g)
            d = 1e-6
            (dap, dmp), (dam, dmm) = parts(energies, jgrid, eps(v0 + d), g), parts(energies, jgrid, eps(v0 - d), g)
            f = scale * (cvals[:, None] * da + dm)
            gv = scale * (cvals[:, None] * (dap - dam) + (dmp - dmm)) / (2 * d)
            ci, ei = np.nonzero(np.sign(f[:, :-1]) != np.sign(f[:, 1:]))
            t = f[ci, ei] / (f[ci, ei] - f[ci, ei + 1])
            step = energies[ei + 1] - energies[ei]
            slope = (f[ci, ei + 1] - f[ci, ei]) / step
            return cvals[ci], energies[ei] + t * step, -(gv[ci, ei] + t * (gv[ci, ei + 1] - gv[ci, ei])) / slope

        levels = {v0: levels_at(C_GRID, v0) for v0 in (v_base, v_sh)}
        zeros = np.nonzero(np.sign(scale[:-1]) != np.sign(scale[1:]))[0]
        print("zeros of D_OME (bound states of the OME potential alone) near M = "
              + ", ".join(f"{1e3 * energies[i] + m_star:.2f}" for i in zeros) + " MeV")

        cases = {"baseline": (c_base, v_base), "shallow": (c_sh, v_sh)}
        brackets = {}
        for name, (c, v0) in cases.items():
            da, dm = parts(energies, jgrid, eps(v0), g)
            f = scale * (c * da + dm)
            brackets[name] = [(energies[i], energies[i + 1]) for i in np.nonzero(np.sign(f[:-1]) != np.sign(f[1:]))[0]]
        with ThreadPoolExecutor(workers) as pool:
            jobs = {k: [pool.submit(refine, b, *cases[k]) for b in bs] for k, bs in brackets.items()}
            found = {k: [f.result() for f in fs] for k, fs in jobs.items()}
    finally:
        kernel.close()

    for name, poles in found.items():
        ref = json.loads((RESULTS / f"{name}-2pp-compact.json").read_text())
        inside = [p for p in poles if p[0] >= WINDOW]
        same = len(inside) == len(ref)
        dpos = max(abs(1e3 * e + m_star - r["mass_MeV"]) for (e, _), r in zip(inside, ref)) if same else np.inf
        dw = max(abs(w - r["compact_weight"]) for (_, w), r in zip(inside, ref)) if same else np.inf
        ok = same and dpos < POS_TOL and dw < WEIGHT_TOL
        passed &= ok
        print(f"{'PASS' if ok else 'FAIL'} {name}: {len(inside)} poles in the archived search window "
              f"(archive {len(ref)}); max |dM| = {dpos:.2e} MeV, max |dP_bb| = {dw:.2e}")
        for e, w in poles:
            print(f"    M = {1e3 * e + m_star:12.6f} MeV  E = {1e3 * e:11.6f} MeV  P_bb = {100 * w:8.4f} %"
                  + ("" if e >= WINDOW else "   <- below the archived search window"))
        _, es, ps = levels_at(np.array([cases[name][0]]), cases[name][1])
        dev = max(abs(p - w) for p, (_, w) in zip(ps, poles)) if len(es) == len(poles) else np.inf
        ok = dev < 0.01
        passed &= ok
        print(f"{'PASS' if ok else 'FAIL'} {name}: P_bb interpolated on the grid (plot colours) within "
              f"{100 * dev:.2f} percentage points of the refined values")

    # Feynman-Hellmann: dE/dC = u_C^2 / C^2 / (u^T A' u) >= 0 for positive-norm bound states; grid
    # interpolation resolves levels to about 1 keV.
    for v0, (cs, es, _) in levels.items():
        counts, bad = [], 0
        tracks = {}
        for c in C_GRID:
            row = np.sort(es[cs == c])
            counts.append(len(row))
            for k, e in enumerate(row):
                tracks.setdefault(k, []).append((c, e))
        for k, pts in tracks.items():
            pts = np.array(pts)  # C decreasing along the grid
            bad += int(np.sum(np.diff(pts[:, 1]) > 1e-6))
        print(f"{'PASS' if not bad else 'FAIL'} V0 = {1e3 * v0:.3f} MeV: no level rises by more than 1 keV as C "
              f"decreases ({bad} violations); levels below BB: {max(counts)} at C = {C_GRID[np.argmax(counts)]:.2f}, "
              f"{min(counts)} at C = {C_GRID[np.argmin(counts)]:.2f}")
        passed &= not bad
        top = [max(es[cs == c]) for c in C_GRID]
        exits = [i for i in range(len(C_GRID) - 1) if counts[i] != counts[i + 1]]
        for i in exits:
            print(f"    the number of bound states changes between C = {C_GRID[i]:.3f} and {C_GRID[i + 1]:.3f} "
                  f"GeV^-2 (top level at {1e3 * top[i] + m_star:.3f} / {1e3 * top[i + 1] + m_star:.3f} MeV)")

    plot(levels, found, cases, m_star, 1e3 * thr + m_star, v_base, v_sh)
    if not passed:
        raise SystemExit(1)


def plot(levels, found, cases, m_star, m_thr, v_base, v_sh):
    norm, cmap = Normalize(0, 1), plt.get_cmap("viridis")
    fig, axes = plt.subplots(2, 2, figsize=(14, 12), sharex=True)
    for row, (v0, label) in enumerate(((v_base, "baseline"), (v_sh, "shallow-$X_b$ fit"))):
        cs, es, ws = levels[v0]
        for col, (lo, hi) in enumerate([(1e3 * E_LO + m_star, m_thr + 5), (10495, m_thr + 1.5)]):
            ax = axes[row, col]
            ax.scatter(cs, 1e3 * es + m_star, c=np.clip(ws, 0, 1), cmap=cmap, norm=norm, s=2.5, lw=0, zorder=3)
            for name, (c, v_fit) in cases.items():
                ax.axvline(c, color="k", ls="-." if name == "baseline" else ":", lw=1)
                if v_fit == v0:
                    for e, w in found[name]:
                        ax.plot(c, 1e3 * e + m_star, "o" if name == "baseline" else "s", ms=8, mfc=cmap(norm(w)),
                                mec="k", zorder=5)
            for n, m in PDG:
                if lo < m < hi:
                    ax.axhline(m, color="crimson", ls="--", lw=0.8)
                    ax.annotate(rf"$\chi_{{b2}}({n}P)$", (-17.8, m), xytext=(0, 2), textcoords="offset points",
                                ha="right", va="bottom", color="crimson", fontsize=9)
            ax.axhline(m_thr, color="k", lw=1.2)
            ax.annotate(r"$B\bar B$", (3.3, m_thr), xytext=(0, -2), textcoords="offset points", va="top", fontsize=9)
            if lo < 1e3 * WINDOW + m_star:
                ax.axhline(1e3 * WINDOW + m_star, color="0.5", ls=":", lw=1)
                ax.annotate("floor of the archived search", (-17.8, 1e3 * WINDOW + m_star), xytext=(0, -2),
                            textcoords="offset points", ha="right", va="top", fontsize=8.5, color="0.4")
            labels = ([("$1P$", -5.0, 9955, "left"),
                       ("$2P$", -5.0, 10305, "left")] if col == 0 else
                      [("$3P$", 2.5, 10549.6 if row == 0 else 10540.8, "left"),
                       ("OME bound state", 2.5, 10546.3 if row == 0 else 10549.2, "left")])
            for text, x, y, ha in labels:
                ax.annotate(text, (x, y), ha=ha, va="center", fontsize=9, color="0.15")
            if col == 0:
                ax.annotate("deep hadronic level (spurious)", (-8.0, 9540.0), xytext=(1.0, 9300.0), fontsize=9,
                            arrowprops=dict(arrowstyle="->", lw=0.8))
            if col == 1:
                ax.annotate("molecular level", (-12.0, 10533.0), xytext=(-1.0, 10527.0), fontsize=9,
                            arrowprops=dict(arrowstyle="->", lw=0.8))
            if col == 1:
                ax.annotate(r"reaches $B\bar B$ at $C\approx-6.2$", (-6.2, m_thr), xytext=(1.5, 10555.0),
                            fontsize=9, arrowprops=dict(arrowstyle="->", lw=0.8))
            ax.set(xlim=(3.5, -18), ylim=(lo, hi), ylabel="Mass (MeV)")
            ax.set_title(f"({'abcd'[2 * row + col]}) $V_0={1e3 * v0:.2f}$ MeV ({label})"
                         + (", near threshold" if col else ""), fontsize=11)
            if row:
                ax.set_xlabel(r"$C$ (GeV$^{-2}$)")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    fig.colorbar(sm, ax=axes, label=r"${\cal P}_{\bar bb}$", fraction=0.025, pad=0.02)
    fig.suptitle(r"$2^{++}$ bound-state poles versus the contact $C$ ($\Lambda=4$ GeV, $N=4$, no spurious-pole "
                 r"projection)" "\ndot-dashed: baseline $C=-16.27$ GeV$^{-2}$ (circles); dotted: shallow-$X_b$ "
                 r"$C=2.66$ GeV$^{-2}$ (squares)", fontsize=12)
    for ext in ("png", "pdf"):
        fig.savefig(RESULTS / f"c-trajectories-2pp.{ext}", dpi=150)


if __name__ == "__main__":
    main()

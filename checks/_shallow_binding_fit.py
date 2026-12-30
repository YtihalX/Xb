"""Variable-V0 real-axis solves for the shallow Xb correlation (GeV internally)."""

from baseline_1pp_cutoff_fit import TARGET
from c_fit_2pp_projected import EPS, Panel, minor_sum
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import minimize_scalar, newton


class DeepLevels:
    """Interpolate regular determinants, not the singular OME resolvent.

    The deep window includes 1P, the moving spurious state and 2P in both
    sectors. V0 translates the entire bare tower without changing its sources.
    """
    def __init__(self, grid, p, pool):
        self.origin = 1000 * (p.m_B + p.m_Bstar if p.sector == 1 else 2*p.m_Bstar)
        self.v0 = p.v0
        self.panel = panel = Panel(-1.25, -.30, 40, grid.bb)
        f = self.sources = grid.columns.copy()
        f[:, :-1] *= p.g
        y, ld, sign = zip(*pool.map(lambda e: grid.response(e, f), panel.es))
        self.d = np.real(sign) * np.exp(ld - np.max(ld))
        self.j = f.T @ y
        self.b = np.arange(grid.n_bare)
        self.j[:, self.b, self.b] += panel.es[:, None] - grid.bare
        if p.sector == 1:
            # Only this span enters the projected fit. Weight by the OME
            # determinant to remove resolvent poles before compression.
            a = (np.array(y) * self.d[:, None, None]).transpose(0, 2, 1)
            a = a.reshape(-1, len(f))
            _, s, vh = np.linalg.svd(a, full_matrices=False)
            self.basis = vh[s > s[0]*1e-14].T
            self.y = (a @ self.basis).reshape(len(y), f.shape[1], -1)

    def at_offset(self, v0, *, wave=False):
        k = self.j.copy()
        k[:, self.b, self.b] -= v0 - self.v0
        kb = k[:, :-1, :-1]
        det = np.linalg.det(kb)
        panel = self.panel
        panel.unproj = panel.fit(self.d[:, None] * np.stack((det, np.linalg.det(k)), axis=1))
        weights = [minor_sum(a, len(self.b)) for a in (kb, k)]
        panel.cof = panel.fit(self.d[:, None] * np.stack(weights, axis=1))
        if wave:
            # The adjugate acting on the contact source is parallel to the
            # two-meson null vector at a simple contact-dependent pole.
            u = np.linalg.solve(kb, k[:, :-1, -1:])
            x = self.y[:, -1] - (u.transpose(0, 2, 1) @ self.y[:, :-1])[:, 0]
            panel.wave = panel.fit(det[:, None] * x)
        return panel

    @staticmethod
    def member(panel, c, index=None):
        levels = sorted(panel.candidates(np.array([1., c])), key=lambda r: r[0])
        if len(levels) != 3:
            raise ValueError(f'expected 1P, spurious and 2P at C={c}: {levels}')
        i = min(range(3), key=lambda j: levels[j][1]) if index is None else index
        e, weight, _, t = levels[i]
        return i, e, weight, t

    def transfer(self, fit):
        panel = self.at_offset(fit['V0_MeV']/1000)
        i, e, weight, _ = self.member(panel, fit['C'])
        return {'branch': i, 'spurious_2pp_MeV': self.origin + 1000*e, 'spurious_2pp_Pbb': weight}


class ShallowFit(DeepLevels):
    def __init__(self, grid, p, pool, bindings):
        super().__init__(grid, p, pool)
        self.windows = [Panel(e-.032, e+.032, 13, grid.bb) for e in (-.72, -.358, -.069)]
        es = np.r_[-bindings/1000, np.concatenate([w.es for w in self.windows])]
        f = np.column_stack((self.sources, self.basis))

        def sample(e):
            y, ld, sign = grid.response(e, f)
            j = f.T @ y
            j[self.b, self.b] += e - grid.bare + self.v0
            return j, ld, sign.real

        j, ld, sign = zip(*pool.map(sample, es))
        self.jx = dict(zip(bindings, j[:len(bindings)], strict=True))
        self.jmass = np.array(j[len(bindings):])
        self.dmass = np.array(sign[len(bindings):]) * np.exp(ld[len(bindings):] - np.max(ld))

    def projected(self, j, v0, v):
        # Contract the normalized moving wave to one projector column.
        n = len(self.b) + 1
        a = np.empty((*j.shape[:-2], n+1, n+1))
        a[..., :n, :n] = j[..., :n, :n]
        a[..., self.b, self.b] -= v0
        a[..., -1, :n] = a[..., :n, -1] = j[..., :n, n:] @ v
        a[..., -1, -1] = (j[..., n:, n:] @ v) @ v + 1/EPS
        return a

    def evaluate(self, eb, v0, index=None):
        panel = self.at_offset(v0, wave=True)
        j = self.jx[eb]
        n = len(self.b)
        bare = j[:n+1, :n+1].copy()
        bare[self.b, self.b] -= v0
        start = -np.linalg.det(bare[:-1, :-1]) / np.linalg.det(bare)

        def constraint(c, *, solution=False):
            i, e, weight, t = self.member(panel, c, index)
            v = cheb.chebval(t, panel.wave)
            v /= np.linalg.norm(v)
            a = self.projected(j, v0, v)
            # Multiplying the contact row by C avoids a singularity at C=0.
            a[n] *= c
            a[n, n] += 1
            if solution:
                return i, e, weight, v, np.linalg.svd(a, compute_uv=False)[-1]
            return np.linalg.det(a)

        c = newton(constraint, start, tol=1e-11)
        member, e, weight, v, residual = constraint(c, solution=True)
        a = self.projected(self.jmass, v0, v)
        a[:, n] *= c
        a[:, n, n] += 1
        values = (self.dmass * np.linalg.det(a)).reshape(len(self.windows), -1)
        masses = []
        for w, y in zip(self.windows, values, strict=True):
            roots = w.roots(w.fit(y))[1]
            if len(roots) > 1 and abs(roots + eb/1000).min() < 1e-7:
                roots = np.delete(roots, np.argmin(abs(roots + eb/1000)))
            if len(roots) != 1:
                raise ValueError(f'1++ E_B={eb} V0={v0} C={c}: ambiguous compact level {roots}')
            masses.append(self.origin + 1000*roots[0])
        return {'EB_Xb_MeV': eb, 'C': c, 'V0_MeV': 1000*v0, 'chi_b1_MeV': masses,
                'member_1pp': member,
                'Delta_M_MeV': np.sqrt(np.mean((masses - TARGET)**2)), 'constraint_residual': residual,
                'spurious_1pp_MeV': self.origin + 1000*e, 'spurious_1pp_Pbb': weight}

    def fit(self, eb):
        if 24 < eb < 29:
            # Continue each ordered member separately through the avoided crossing.
            # Accept only stationary fits projecting the predominantly hadronic member.
            candidates = []
            for i in (0, 1):
                result = minimize_scalar(lambda v: self.evaluate(eb, v, i)['Delta_M_MeV'],
                                         bounds=(.350, .375), method='bounded', options={'xatol': 1e-10})
                row = self.evaluate(eb, result.x, i)
                if result.success and self.member(self.panel, row['C'])[0] == i:
                    candidates.append(row)
            return min(candidates, key=lambda r: r['Delta_M_MeV'], default=None)
        result = minimize_scalar(lambda v: self.evaluate(eb, v)['Delta_M_MeV'], bounds=(.350, .375),
                                 method='bounded', options={'xatol': 1e-10})
        if not result.success or not .3500001 < result.x < .3749999:
            raise ValueError(f'no interior shallow minimum at E_B={eb}: {result}')
        return self.evaluate(eb, result.x)

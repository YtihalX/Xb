# /// script
# dependencies = ["numpy>=1.26"]
# ///
"""Neutral TOPT OPE branch points for the D D* elastic channel on the deformed V path C.

Scope: explanatory plot data only -- an overlay of the OME kernel branch points in the
q-plane for p' running along the chosen path C of charm_paths.gp.  This is not a
certification, fit, or model choice, and the diagnostics are plot integrity only.
Units are MeV.  E = -0.16 + i eta with eta = +4, 0, -4; C runs from 0 via
130 - 58.5i to 260 MeV, and p' = x - 0.45 i min(x, 260 - x) for x = 0..260
in steps of 0.125 MeV.

Usage (invoked once by gnuplot notes/07-continued-lse/charm_ope.gp):
    uv run --script notes/07-continued-lse/charm_ope.py

stdout: homogeneous whitespace-separated numeric rows, no header:
    eta kind Re(p') Re(q) Im(q)
for the plotted eta = -4, kind 1 = D D pi log endpoints, 2 = D* D* pi log
endpoints, 3 = exchanged pi roots q = +-p' +- i mpi (all four), and two kind-4
annotation rows at eta = -4: column 3 = 0 gives the closest kind-1 root q, column 3 = 1
gives its closest point on C.  stderr: per-eta accepted counts by kind, worst
unsquared residual for accepted log roots, and sampled minimum Euclidean distance of
each kind's roots from C (with p', q, and closest point on C).
"""
import sys

import numpy as np

M = 1864.84
MV = 2006.97
MPI = 134.98
ER = -0.16
ETAS = (4, 0, -4)
TOL = 1e-7

X = np.linspace(0.0, 260.0, 2081)  # step 0.125 MeV, inclusive
P = X - 0.45j * np.minimum(X, 260.0 - X)

# Path C: 0 -> 130 - 58.5i -> 260 MeV.
C0, C1, C2 = P[0], P[len(P) // 2], P[-1]


def log_roots(p, eta, offset, mass):
    """Accepted genuine roots q of sqrt(MPI^2 + (p - q)^2) + c + a q^2 = 0 (principal sqrt)."""
    a = 1.0 / (2.0 * mass)
    c = offset + a * p * p - complex(ER, eta)
    # Squaring gives a^2 q^4 + (2ac - 1) q^2 + 2 p q + (c^2 - MPI^2 - p^2) = 0.
    b = (2.0 * a * c - 1.0) / (a * a)
    c1 = 2.0 * p / (a * a)
    d = (c * c - MPI * MPI - p * p) / (a * a)

    n = p.size
    comp = np.zeros((n, 4, 4), dtype=np.complex128)
    comp[:, 0, 1] = 1.0
    comp[:, 1, 2] = 1.0
    comp[:, 2, 3] = 1.0
    comp[:, 3, 0] = -d
    comp[:, 3, 1] = -c1
    comp[:, 3, 2] = -b
    q = np.linalg.eigvals(comp)  # (n, 4)

    s_minus = np.sqrt(MPI * MPI + (p[:, None] - q) ** 2)
    res = np.abs(s_minus + c[:, None] + a * q * q)
    ok = res < TOL

    # For the other angular endpoint the roots are exactly the negatives.
    external, roots = p[np.nonzero(ok)[0]], q[ok]
    return np.tile(external, 2), np.concatenate((roots, -roots)), res[ok]


def closest_to_C(z):
    """Closest points on the two finite C segments, orthogonal projection clipped to [0, 1]."""
    def project(a, b):
        return a + (b - a) * np.clip(((z - a) / (b - a)).real, 0, 1)

    left, right = project(C0, C1), project(C1, C2)
    return np.where(np.abs(z - left) <= np.abs(z - right), left, right)


def report(eta, kind, p, q):
    name = {1: "DDπ", 2: "D*D*π", 3: "pion sqrt"}[kind]
    if not q.size:
        print(f"η={eta:+d} {name}: no roots", file=sys.stderr)
        return
    foot = closest_to_C(q)
    distance = np.abs(q - foot)
    j = distance.argmin()
    print(f"η={eta:+d} {name}: {q.size} points, min gap {distance[j]:.5f} MeV "
          f"at p'={p[j]:.4f}, q={q[j]:.4f}, path={foot[j]:.4f}", file=sys.stderr)
    if eta == -4:
        np.savetxt(sys.stdout, np.column_stack((p.real, q.real, q.imag)),
                   fmt=f"{eta} {kind} %.12g %.12g %.12g")
        if kind == 1:
            for i, z in enumerate((q[j], foot[j])):
                print(eta, 4, i, z.real, z.imag)


if __name__ == "__main__":
    for eta in ETAS:
        for kind, offset, mass in ((1, M - MV, M), (2, MV - M, MV)):
            p, q, residual = log_roots(P, eta, offset, mass)
            report(eta, kind, p, q)
            if residual.size:
                print(f"  max unsquared residual {residual.max():.3e} MeV", file=sys.stderr)

    # The pion square-root branch points do not move with E.
    q = np.concatenate([sign * P + shift * 1j * MPI for sign in (-1, 1) for shift in (-1, 1)])
    report(-4, 3, np.tile(P, 4), q)

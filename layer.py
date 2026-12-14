"""Step g (PROJECT.md session 5): the ring boundary layer solved at FINITE kappa delta (leading order in ke/ko).  B = 0, p = 0.
Sine harmonics h_m of the exact hierarchy, chi = n / delta, k(chi) = kappa delta / (1 + kappa delta chi) (inner wall; kappa < 0 outer),
(T h)_n = (h'_(n-1) + h'_(n+1)) / 2 - k ((n-1) h_(n-1) - (n+1) h_(n+1)) / 2.  Layer: even e = T o (e_2 = 0, from momentum balance),
odd o = T e for m >= 3 (closed system), wall data for m >= 3 as in the flat layer; then h1 = -h3 + eps, eps' = k (eps - 4 h3), eps(inf) = 0.
Flux J = int h1/2 dn.  Staggered second-order differences, o on nodes, e on midpoints, stretched grid.  No fitted constant.
usage: python layer.py   (about 70 s)"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
import channel, ringslip as rs, g0


def solve(kd, which, M=100, n=1200, L=30.0, beta=5.0):
    """M odd modes m = 3, 5, ...; which = 0 (strain data) or 1 (second-derivative data). Returns chi, h1, eps."""
    t = np.linspace(0, 1, n + 1)
    chi = L * np.sinh(beta * t) / np.sinh(beta)
    mid = 0.5 * (chi[1:] + chi[:-1])
    dx, dm = np.diff(chi), np.diff(mid)
    m = 3 + 2 * np.arange(M)                     # odd
    q = 4 + 2 * np.arange(M)                     # even, from 4 (e_2 = 0)
    eye = np.eye(M)
    low = np.eye(M, k=-1)
    # e_q couples o_(q-1) (same index) and o_(q+1) (next index)
    Se = sp.csr_matrix(0.5 * (eye + np.eye(M, k=1)))
    Ke = sp.csr_matrix(-0.5 * (np.diag(q - 1) - np.diag(q[:-1] + 1, 1)))
    # o_m couples e_(m-1) (previous index; e_2 = 0 for m = 3) and e_(m+1) (same index)
    So = sp.csr_matrix(0.5 * (eye + low))
    Ko = sp.csr_matrix(-0.5 * (np.diag(m[1:] - 1, -1) - np.diag(m + 1)))
    k = lambda x: kd / (1 + kd * x)
    D1 = sp.diags([-1 / dx, 1 / dx], [0, 1], shape=(n, n + 1))
    A1 = sp.diags([np.full(n, .5), np.full(n, .5)], [0, 1], shape=(n, n + 1))
    E = sp.kron(D1, Se) + sp.kron(sp.diags(k(mid)) @ A1, Ke)          # midpoints <- nodes
    D2 = sp.diags([-1 / dm, 1 / dm], [0, 1], shape=(n - 1, n))
    A2 = sp.diags([np.full(n - 1, .5), np.full(n - 1, .5)], [0, 1], shape=(n - 1, n))
    O = sp.kron(D2, So) + sp.kron(sp.diags(k(chi[1:-1])) @ A2, Ko)    # interior nodes <- midpoints
    A = O @ E - sp.kron(sp.eye(n - 1, n + 1, k=1), sp.eye(M))
    A = A.tocsc()
    wall = 8 / (np.pi * (m + 2) * (m - 2)) if which == 0 else np.eye(M)[0]
    data = -(-1.0)**np.arange(M) * wall          # sine basis alternates; h1 = -h3 = +a3 at kappa = 0
    inner = spsolve(A[:, M:n * M], -(A[:, :M] @ data))
    o = np.vstack([data, inner.reshape(n - 1, M), np.zeros(M)])
    h3 = o[:, 0]
    eps = np.zeros(n + 1)
    for i in range(n - 1, -1, -1):               # trapezoidal rule backwards
        h = dx[i]
        a_, b_ = k(chi[i]), k(chi[i + 1])
        eps[i] = (eps[i + 1] * (1 - h * b_ / 2) + 2 * h * (a_ * h3[i] + b_ * h3[i + 1])) / (1 + h * a_ / 2)
    return chi, -h3 + eps, eps


def flux(kd, which, **kw):
    chi, h1, eps = solve(kd, which, **kw)
    return 0.5 * np.trapezoid(h1, chi), eps[0]


def checks():
    I = channel.layer_integrals()
    for kw in (dict(M=50, n=600), dict(M=100, n=1200), dict(M=200, n=2400)):
        print(kw, "kd = 0 flux / (I0, I1):", [f"{flux(0.0, w, **kw)[0] / I[w]:.5f}" for w in (0, 1)])
    print("first-order coefficient d ln J / d(kd), and identity R - 1 over kd (g0: 2 M_i / I_i):")
    (I0, M0), (I1, M1) = g0.moments()
    for w, (Ii, Mi) in enumerate(((I0, M0), (I1, M1))):
        for kw in (dict(M=100, n=1200), dict(M=200, n=2400)):
            h = 1e-3
            J0 = flux(0.0, w, **kw)[0]
            Jp, e = flux(h, w, **kw)
            Jm = flux(-h, w, **kw)[0]
            print(f"   data {w} {kw}: dlnJ {(Jp - Jm) / (2 * h) / J0:+.3f};  R-1 over kd {(e / (-4 * h * 2 * Jp) - 1) / h:.3f}  g0 {2 * Mi / Ii:.3f}")


def compare():
    """J / J_flat predicted by the curved layer against the kinetic values of ringslip_scan.py (PROJECT.md sessions 4, 5)"""
    cases = (((0.5, 1, 2, .004), .635), ((0.5, 1, 2, .003), .674), ((0.5, 1, 2, .002), .731), ((0.5, 1, 2, .0015), .777), ((0.5, 1, 2, .001), .858),
             ((0.5, 4, 2, .001), .675), ((0.5, 4, 2, .0007), .731), ((2, 1, 2, .003), .874), ((2, 1, 2, .002), .917))
    I = channel.layer_integrals()
    print("case (a, ko, G, ke)    kd     J ratio: measured  curved layer (M=100 / M=200)   first order   identity R   c_P = 4 R J/Jflat")
    for (a, ko, G, ke), meas in cases:
        i, s, dnw, kappa, *_ = rs.basis(a, ko, G)[5]["inner"]
        B = 2 * kappa * s - 0.5 * dnw
        kd = kappa * np.sqrt(ke * ko)
        base = s * I[0] + ko * B * I[1]
        out = []
        for kw in (dict(M=100, n=1200), dict(M=200, n=2400)):
            f0, f1 = flux(kd, 0, **kw), flux(kd, 1, **kw)
            J = s * f0[0] + ko * B * f1[0]
            out.append(J / base)
        eps0 = s * f0[1] + ko * B * f1[1]
        first = 1 + (s * I[0] * -3.782 + ko * B * I[1] * -4.261) * kd / base
        print(f"{str((a, ko, G, ke)):22s} {kd:.3f}            {meas:.3f}     {out[0]:.3f} / {out[1]:.3f}                  {first:.3f}       {eps0 / (-8 * kd * J):.3f}        {4 * eps0 / (-8 * kd * J) * out[1]:.3f}")


if __name__ == "__main__":
    checks()
    compare()

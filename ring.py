"""Ring channel a < r < a+1, driven azimuthally by E = -(R/r), R = mean radius. B = 0, p = 0.
Constant curvature on each wall and purely circular flow: a clean test of the curvature terms."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from channel import layer_Y
from constriction import cheb


def theory(a, ke, ko=2.0, G=2.0, n=80, curv=1.0, grad=1.0, layer=True):
    """Same slip formula as constriction.py; curv and grad scale its two tomographic terms."""
    s, D = cheb(n)
    r = a + 0.5 * (s + 1)
    D = 2 * D                                    # d/dr; index 0 = outer wall, n = inner
    R = a + 0.5
    L = 0.25 * (D @ D + np.diag(1 / r) @ D - np.diag(1 / r**2)) - np.eye(n + 1) / G**2
    L[[0, n]] = np.eye(n + 1)[[0, n]]
    rhs = -R / r
    rhs[[0, n]] = 0
    u0 = np.linalg.solve(L, rhs)
    w = D @ u0 + u0 / r                          # vorticity = wall strain s
    dw = D @ w
    walls = {}
    for name, i, kappa, dn, tsign in (("outer", 0, -1 / (a + 1), -1, 1), ("inner", n, 1 / a, 1, -1)):
        sw, dnw = w[i], dn * dw[i]
        g = -32 / (15 * np.pi) * sw - curv * ko * kappa * sw + grad * ko / 4 * dnw
        walls[name] = (i, sw, dnw, kappa, tsign, g)
    rhs = -ko / G**2 * (u0 / G**2 - R / r)
    for i, *_, tsign, g in walls.values():
        rhs[i] = tsign * g
    u2 = np.linalg.solve(L, rhs)
    mom = np.array([0 if k % 2 else 2 / (1 - k**2) for k in range(n + 1)])
    wts = 0.5 * np.linalg.solve(np.polynomial.chebyshev.chebvander(s, n).T, mom)
    Q = wts @ (u0 + ke * u2)
    if layer:                                    # integrate the layer in its own coordinate
        d = np.linspace(0, min(1.0, 40 * np.sqrt(ke * ko)), 4001)
        for _, sw, dnw, kappa, tsign, _ in walls.values():
            chi = d / np.sqrt(ke * ko)
            uT = layer_Y(chi, 0) * sw + ko * layer_Y(chi, 1) * (2 * curv * kappa * sw - 0.5 * grad * dnw)
            Q += ke * tsign * np.trapezoid(uT, d)
    return Q, wts @ u0


def kinetic(a, ke, ko=2.0, G=2.0, nr=300, nth=128, profile=False):
    """cos(p) dh/dr - sin(p)/r dh/dp + collisions = 2 ke sin(p) R/r, h = 0 on incoming walls."""
    p = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    q = 0.95 * np.pi / 2
    s = np.linspace(-1, 1, nr)
    ds = s[1] - s[0]
    r = a + 0.5 * (1 + np.sin(q * s) / np.sin(q))
    drds = 0.5 * q * np.cos(q * s) / np.sin(q)
    m = np.fft.fftfreq(nth, 1 / nth).astype(int)
    rate = np.where(m % 2 == 0, 1 / ke, 1 / ko)
    rate[np.abs(m) == 1] = 0
    rate = rate + ke / G**2
    rate[m == 0] = 0
    M = np.fft.ifft(rate[:, None] * np.fft.fft(np.eye(nth), axis=0), axis=0).real

    def upwind(n, d, sign, periodic):
        D = sp.lil_matrix((n, n))
        for i in range(n):
            back = i if sign > 0 else n - 1 - i
            if not periodic and back == 0:
                continue
            st = [(0, 1.0), (1, -1.0)] if (back == 1 and not periodic) else [(0, 1.5), (1, -2.0), (2, 0.5)]
            for off, c in st:
                D[i, (i - sign * off) % n] += sign * c / d
        return D.tocsr()

    c, sn = np.cos(p), np.sin(p)
    A = sum(sp.kron(sp.diags(1 / drds) @ upwind(nr, ds, g, False), sp.diags(np.where(g * c > 0, c, 0)))
            for g in (1, -1))
    for g in (1, -1):                            # advection speed in p is -sin(p)/r
        A = A + sp.kron(sp.diags(1 / r), sp.diags(np.where(-g * sn > 0, -sn, 0)) @ upwind(nth, p[1] - p[0], g, True))
    A = (A + sp.kron(sp.eye(nr), sp.csr_matrix(M))).tocsr()
    b = (2 * ke * (a + 0.5) / r[:, None] * sn).ravel()
    inc = np.zeros((nr, nth), bool)
    inc[0], inc[-1] = c > 0, c < 0
    mask = inc.ravel()
    A = sp.diags((~mask).astype(float)) @ A + sp.diags(mask.astype(float))
    b[mask] = 0
    h = spsolve(A.tocsc(), b).reshape(nr, nth)
    if profile == 'full':                        # (r, p, h(r, p)) for harmonic analysis
        return r, p, h
    if profile:                                  # (r, j(r) = <sin p h>), j = azimuthal current density
        return r, (h * sn).mean(1)
    return np.trapezoid((h * sn).mean(1) * drds, s)


if __name__ == "__main__":
    print("check: huge radius must match the straight-channel value 0.498 at ke = 0.1")
    print("  kinetic", round(kinetic(200, 0.1), 4), " theory", round(theory(200, 0.1)[0], 4))
    for ke in (0.1, 0.025, 0.00625):
        for nr, nth in ((200, 96), (300, 128), (400, 192)):
            print(f"a=0.5 ke={ke} grid {nr}x{nth}: kinetic {kinetic(0.5, ke, nr=nr, nth=nth):.5f}"
                  f"  theory {theory(0.5, ke)[0]:.5f}", flush=True)

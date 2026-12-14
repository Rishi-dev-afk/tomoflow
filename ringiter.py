"""Step 3 diagnostic (session 7): size of the iterated-slip resummation on the ring. Same theory as ringB.theory (krc = 0, p = 0; ring.theory is untouched),
but the wall vorticity w and its normal derivative in the order-ke slip and in the layer are taken from u0 + ke u2 (fixed point, iter sweeps) instead of u0.
This resums terms of relative order ke ko in the slip, which are ke^2 in the current: it cannot change the ke -> 0 coefficient of the ke^1.5 leftover, only the
finite-ke error. Output: dQ / (Q0 ke^1.5), to be compared with the 'missing' column of the session-3 tables (same units)."""
import numpy as np
from constriction import cheb
from channelB import layer_functions


def theory(a, ke, ko=2.0, G=2.0, n=80, N=201, iters=0):
    s, D = cheb(n)
    r = a + 0.5 * (s + 1)
    D = 2 * D
    R = a + 0.5
    L = 0.25 * (D @ D + np.diag(1 / r) @ D - np.diag(1 / r**2)) - np.eye(n + 1) / G**2
    L[[0, n]] = np.eye(n + 1)[[0, n]]
    rhs = -R / r
    rhs[[0, n]] = 0
    u0 = np.linalg.solve(L, rhs)
    mom = np.array([0 if k % 2 else 2 / (1 - k**2) for k in range(n + 1)])
    wts = 0.5 * np.linalg.solve(np.polynomial.chebyshev.chebvander(s, n).T, mom)
    lf_cache = {}
    d = np.linspace(0, min(1.0, 40 * np.sqrt(ke * ko)), 4001)
    lf = layer_functions(d / np.sqrt(ke * ko), ko, 0.0, ke, 0, N)
    u, u2 = u0.copy(), None
    for it in range(iters + 1):
        w = D @ u + u / r
        dw = D @ w
        walls = {}
        for name, i, kappa, dn, tsign in (("outer", 0, -1 / (a + 1), -1, 1), ("inner", n, 1 / a, 1, -1)):
            sw, dnw = w[i], dn * dw[i]
            Bg = 2 * kappa * sw - 0.5 * dnw
            walls[name] = (i, sw, Bg, tsign, -32 / (15 * np.pi) * sw - ko / 2 * Bg)
        rhs = -ko / G**2 * (u0 / G**2 - R / r)
        for i, _, _, tsign, g in walls.values():
            rhs[i] = tsign * g
        u2 = np.linalg.solve(L, rhs)
        u = u0 + ke * u2
    Q = wts @ u
    for name, (i, sw, Bg, tsign, _) in walls.items():
        Q += ke * tsign * np.trapezoid(lf["Y0"] * sw + ko * lf["Y1"] * Bg, d)
    return Q, wts @ u0


if __name__ == "__main__":
    import ringB
    print("iters = 0 reproduces ringB.theory(krc = 0):", max(abs(theory(a, ke, ko, G)[0] / ringB.theory(a, ke, ko, G)[0] - 1) for a, ke, ko, G in ((0.5, 0.01, 2, 2), (2, 0.003, 1, 3))))
    print("a ko G ke | dQ/(Q0 ke^1.5) for 1 and 5 sweeps | dQ/(Q ke^2)")
    for a, ko, G in ((0.5, 1, 2), (0.5, 4, 2), (1, 2, 2), (2, 2, 2), (10, 2, 2)):
        for ke in (0.0125, 0.00625, 0.003125, 0.0015625):
            q0, h = theory(a, ke, ko, G)
            q1 = theory(a, ke, ko, G, iters=1)[0]
            q5 = theory(a, ke, ko, G, iters=5)[0]
            print(f"{a:4} {ko} {G} {ke:9.7f} | {(q1 - q0) / h / ke**1.5:8.3f} {(q5 - q0) / h / ke**1.5:8.3f} | {(q5 - q0) / q0 / ke**2:8.3f}")

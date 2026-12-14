"""Session 6, step (m) part 2: pure-bulk test (no kinetic data) of the second-order-bulk hypothesis.
Field u = u0 + ke u2 (slip beyond g1 set to 0), exact hierarchy harmonics (3 sweeps, as wallident.bulk), then
net = [sum_k w_k h_k^b(a) - h3b/8] - ke tsign g1[actual field]/4, relative to the theory term, versus ke ko.  Diagnostic only."""
import numpy as np, ringslip as rs, wallident as wi
Cheb = np.polynomial.chebyshev.Chebyshev
def net(a, ko, G, ke, sweeps=3, deg=24, M=12):
    z, rc_, u0, u2, chi, g1 = rs.basis(a, ko, G)
    i, s, dnw, kappa, ts, g = g1["inner"]
    P = Cheb(np.linalg.solve(np.polynomial.chebyshev.chebvander(z, len(z) - 1), u0 + ke * u2), domain=[-1, 1])
    zz = np.cos(np.pi * np.arange(deg + 1) / deg); rr = a + 0.5 * (zz + 1)
    fit = lambda v: Cheb(np.polynomial.chebyshev.chebfit(zz, v, deg), domain=[-1, 1])
    h = {m: np.zeros(deg + 1) for m in range(1, M + 2)}; h[1] = 2 * P(zz)
    for _ in range(sweeps):
        for n in range(2, M + 1):
            lhs = 0.5 * 2 * fit(h[n - 1] + h[n + 1]).deriv()(zz) - ((n - 1) * h[n - 1] - (n + 1) * h[n + 1]) / (2 * rr)
            h[n] = -lhs / ((1 / ke if n % 2 == 0 else 1 / ko) + ke / G**2)
    hv = {m: fit(h[m])(-1.0) for m in range(2, M + 1)}
    ev = np.arange(2, M + 1, 2); wk = -(wi.S(1, ev) + wi.S(3, ev)) / 8
    T = sum(wk[j] * hv[k] for j, k in enumerate(ev)) - hv[3] / 8
    u_, d1, d2 = P(-1.0), P.deriv(1)(-1.0) * 2, P.deriv(2)(-1.0) * 4
    w, dw = d1 + u_ / a, d2 + d1 / a - u_ / a**2
    th = ke * ts * (-32 / (15 * np.pi) * w - ko * kappa * w + ko / 4 * dw) / 4
    return (T - th) / th
if __name__ == "__main__":
    for a, ko, G in ((0.5, 4., 2.), (0.5, 1., 2.), (1., 2., 2.)):
        print((a, ko, G), " ".join(f"ke={ke:g}: {100 * net(a, ko, G, ke):+.3f}% ({net(a, ko, G, ke) / (ke * ko):+.2f}/keko)" for ke in (0.004, 0.002, 0.001, 0.0005, 0.00025)))

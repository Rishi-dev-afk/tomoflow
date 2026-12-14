"""Kinetic check of step g0 (PROJECT.md session 5). Same identity test as ringident.py, but the harmonics get the SAME extrapolation as
ringslip.limit_profile (nth 256/384/512 at nr 201, plus the nr 201/401/801 correction at nth 128); ringident.py omitted the nr correction
while subtracting a bulk fitted to the nr-corrected profile.  Needs ringslip_scan profiles.  python g0check.py a ko G ke"""
import os, sys
import numpy as np
import ring, ringslip as rs, g0

a, ko, G, ke = (float(x) for x in sys.argv[1:5])


def harm(nr, nth):
    f = os.path.join(rs.SCR, f"harm_a{a}_ko{ko}_G{G}_ke{ke}_{nr}_{nth}.npy")
    if not os.path.exists(f):
        r, p, h = ring.kinetic(a, ke, ko=ko, G=G, nr=nr, nth=nth, profile='full')
        np.save(f, np.array([r] + [2 * (h * np.sin(m * p)).mean(1) for m in (1, 2, 3)]))
    return np.load(f)


A = {n: harm(201, n)[1:] for n in (256, 384, 512)}
B = {n: harm(n, 128)[1:, ::(n - 1) // 200] for n in (201, 401, 801)}
r = harm(201, 256)[0]
H = {}
for name, pth, pr in (("main", 2.0, 2.0), ("lo", 1.5, 1.5), ("hi", 3.0, 2.0)):
    th = rs.rich([1 / n for n in (256, 384, 512)], [A[n] for n in (256, 384, 512)], pth)
    H[name] = th + rs.rich([1 / 200, 1 / 400, 1 / 800], [B[n] for n in (201, 401, 801)], pr) - B[201]

z, rc, u0, u2, chi, g1 = rs.basis(a, ko, G)
out = rs.fit(a, ko, G, ke, 0, 0, limit=True, verbose=False)
cin, cout = out["inner"][0], out["outer"][0]
P = np.polynomial.chebyshev.Chebyshev(np.linalg.solve(np.polynomial.chebyshev.chebvander(z, len(z) - 1), u0 + ke * u2 + cin * chi["inner"] + cout * chi["outer"]), domain=[-1, 1])
d = lambda k: P.deriv(k)(2 * (r - a) - 1) * 2**k
u, v1, v2, v3 = d(0), d(1), d(2), d(3)
h1b = 2 * u


def bulk_harmonics(M=8, sweeps=3, deg=20):
    """bulk h2 ... hM (asymptotic: more than about 3-4 sweeps amplifies derivative noise, so the count is fixed at 3) of the exact ring hierarchy with h1 = 2 u_bulk, by fixed-point sweeps on Chebyshev series (rates: even 1/ke, odd 1/ko, plus ke/G^2)"""
    zz = np.cos(np.pi * np.arange(deg + 1) / deg)
    rr = a + 0.5 * (zz + 1)
    fit = lambda v: Cheb(np.polynomial.chebyshev.chebfit(zz, v, deg), domain=[-1, 1])
    h = {m: np.zeros(deg + 1) for m in range(1, M + 2)}
    h[1] = 2 * P(zz)
    for _ in range(sweeps):
        for n in range(2, M + 1):
            dsum = 2 * (fit(h[n - 1] + h[n + 1]).deriv()(zz))       # d/dr
            lhs = 0.5 * dsum - ((n - 1) * h[n - 1] - (n + 1) * h[n + 1]) / (2 * rr)
            h[n] = -lhs / ((1 / ke if n % 2 == 0 else 1 / ko) + ke / G**2)
    return {m: fit(h[m])(2 * (r - a) - 1) for m in (2, 3)}


Cheb = np.polynomial.chebyshev.Chebyshev
bh = bulk_harmonics()
h2b, h3b = bh[2], bh[3]
vals = [bulk_harmonics(*c)[3][0] for c in ((8, 3, 16), (8, 3, 20), (8, 4, 16), (8, 4, 20), (8, 6, 24))]
band_h3 = max(abs(v - h3b[0]) for v in vals)
kappa, delta = 1 / a, np.sqrt(ke * ko)
Jm, Jp = out["flux"]["inner"]
sm = out["inner"][0]
i, s, dnw, *_ = g1["inner"]
import hot
flat = -ke**1.5 * 4 / np.sqrt(ko) * (hot.C0 * s + ko * hot.C1 * (2 * kappa * s - 0.5 * dnw))
pr = g0.predict(a, ko, G, ke)
print(f"a={a} ko={ko} G={G} ke={ke}: kappa*delta {kappa * delta:.3f}; g0 prediction R = {pr['R']:.3f}")
for name, h in H.items():
    h1L, h2L, epsL = h[0] - h1b, h[1] - h2b, h[0] + h[2] - h1b - h3b
    for w in (7, 9):
        m = r <= a + w * delta
        I = np.trapezoid(h1L[m], r[m])
        N = np.trapezoid((r[m] - a) * h1L[m], r[m]) / I
        print(f"  {name:4s} cut {w}d: int h1L {I:+.3e} (ringslip 2J {2 * Jm:+.3e})  kappa N {kappa * N:+.3f}  R {epsL[0] / (-4 * kappa * I):.3f}"
              f"  R(2J) {epsL[0] / (-8 * kappa * Jm):.3f}  c_P = -(eps(0)/2)/(kappa J_pred) {-0.5 * epsL[0] / (kappa * Jp):.3f}"
              f"  (slip-flat)/(-eps(0)/2) {(sm - flat) / (-0.5 * epsL[0]):.3f}")
h = H["main"]
h1L, epsL = h[0] - h1b, h[0] + h[2] - h1b - h3b
lead = np.array([-4 * kappa * np.trapezoid(h1L[k:181], r[k:181]) for k in range(len(r[:181]))])
print("  n/delta   h1L        eps^L      -4 kappa int_n h1L")
for x in (0, .25, .5, 1, 2, 3, 4, 5, 6, 7):
    k = np.argmin(abs(r - a - x * delta))
    print(f"  {(r[k] - a) / delta:5.2f}  {h1L[k]:+.3e}  {epsL[k]:+.3e}  {lead[k]:+.3e}")

# term by term (main extrapolation, cut 9 delta), each relative to the leading -4 kappa int h1L; g0 predicts 1 - kN, +3 kN, -N/(kappa G^2)
m = r <= a + 9 * delta
h2L = h[1] - h2b
L0 = -4 * kappa * np.trapezoid(h1L[m], r[m])
t = (-np.trapezoid(4 * h1L[m] / r[m], r[m]), np.trapezoid(3 * epsL[m] / r[m], r[m]), np.trapezoid(2 * h2L[m] / ke, r[m]))
kN = kappa * np.trapezoid((r[m] - a) * h1L[m], r[m]) / np.trapezoid(h1L[m], r[m])
print(f"  terms/leading: measured {t[0] / L0:+.3f} {t[1] / L0:+.3f} {t[2] / L0:+.3f} (sum {sum(t) / L0:.3f}, eps(0) {epsL[0] / L0:.3f});"
      f" g0 with measured N {1 - kN:+.3f} {3 * kN:+.3f} {-kN / (kappa * G)**2:+.3f}")
cP, X = -0.5 * epsL[0] / (kappa * Jp), (sm - flat) / (-0.5 * epsL[0])
print(f"SUMMARY kd {kappa * delta:.3f} J/Jpred {Jm / Jp:.3f} R {epsL[0] / (-8 * kappa * Jm):.3f} +-{band_h3 / abs(8 * kappa * Jm):.3f} c_P {cP:.3f} c_eff {(sm - flat) / (kappa * Jp):.3f} X {X:.3f} flat share {flat / (-ke**1.5 * hot.g3(s, dnw, kappa, ko)):.3f}")

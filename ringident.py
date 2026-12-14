"""SUPERSEDED by g0check.py (PROJECT.md session 5): the harmonics here lack the nr correction that the subtracted bulk has, so R = 0.74-0.78 is wrong.
Direct test of the exact identity behind P_T(0) = -kappa J on the kinetic ring solution (PROJECT.md session 4).
Harmonics h_m(r) = 2 <sin(m p) h> from ring.kinetic(profile='full').  Reports, at the inner wall:
  (1) eps^L(0) = (h1 + h3)(wall) - bulk value,  vs  -8 kappa J_meas   (identity: eps^L(0) = -int (4 kappa h1^L - 3 kappa eps^L - 2 dh2/ke) dn)
  (2) the size of dh2 = h2 - h2_bulk across the layer against ke^2.5 and the term 2 int dh2/ke dn.
Single grid (nr, nth), no extrapolation: a consistency test of the algebra, not a precision measurement.  python ringident.py a ko G ke [nr nth]"""
import sys, numpy as np, ring, ringslip as rs, hot
a, ko, G, ke = (float(x) for x in sys.argv[1:5])
nr, nth = (int(x) for x in sys.argv[5:7]) if len(sys.argv) > 6 else (201, 0)
def harm(nth_):
    r_, p_, h_ = ring.kinetic(a, ke, ko=ko, G=G, nr=nr, nth=nth_, profile='full')
    return r_, {m: 2 * (h_ * np.sin(m * p_)).mean(1) for m in (1, 2, 3)}
NTH = (256, 384, 512) if nth == 0 else (nth,)
HH = {}
for n_ in NTH:
    r, HH[n_] = harm(n_)
if len(NTH) == 3:                                   # fixed-order Richardson on the last two, orders 1.5 / 2 / 3 -> band
    hs = [1.0 / n_ for n_ in NTH]
    lim = lambda m, pw: rs.rich(hs, [HH[n_][m] for n_ in NTH], pw)
    H = {m: lim(m, 2.0) for m in (1, 2, 3)}
    Hband = {m: np.abs(lim(m, 1.5) - lim(m, 3.0)).max() / 2 for m in (1, 2, 3)}
    print("  harmonic band (max over nodes):", {m: f"{b:.1e}" for m, b in Hband.items()})
else:
    H = HH[NTH[0]]
# bulk from the limit-profile fit (needs the cached profiles of ringslip_scan)
rl, jl, band = rs.limit_profile(a, ko, G, ke)
z, rc, u0, u2, chi, g1 = rs.basis(a, ko, G)
out = rs.fit(a, ko, G, ke, 0, 0, limit=True, verbose=False)
cin, cout = out["inner"][0], out["outer"][0]
ub = lambda rr: rs.ev(z, u0 + ke * u2, rr, a) + cin * rs.ev(z, chi["inner"], rr, a) + cout * rs.ev(z, chi["outer"], rr, a)
# analytic bulk: the bulk u is a Chebyshev polynomial; exact derivatives (no numerical gradients)
Cheb = np.polynomial.chebyshev.Chebyshev
cu = np.linalg.solve(np.polynomial.chebyshev.chebvander(z, len(z) - 1), u0 + ke * u2 + cin * chi["inner"] + cout * chi["outer"])
P = Cheb(cu, domain=[-1, 1])                      # in z = 2 (r - a) - 1
d = lambda k, rr: P.deriv(k)(2 * (rr - a) - 1) * 2**k
u, u1, u2_, u3 = d(0, r), d(1, r), d(2, r), d(3, r)
h1b = 2 * u
h2l = -ke * (u1 - u / r)                                            # leading bulk stress
h2l1 = -ke * (u2_ - u1 / r + u / r**2)
h2l2 = -ke * (u3 - u2_ / r + 2 * u1 / r**2 - 2 * u / r**3)
h3b = -ko * (0.5 * h2l1 - h2l / r)
h3b1 = -ko * (0.5 * h2l2 - h2l1 / r + h2l / r**2)
h2b = 0.5 * ke * ((h1b - 3 * h3b) / r - (2 * u1 + h3b1))          # complete bulk stress, h4 neglected (O(ke^2 ko^2))
Jm = out["flux"]["inner"][0]
i, sw, dnw, kappa, tsign, g = g1["inner"]
# inner wall = lowest r node (index 0 of kinetic r)
eps_tot = H[1] + H[3]
eps_b = h1b + h3b
epsL0 = eps_tot[0] - eps_b[0]
# j sign: u(azimuthal) = h1/2 ; J_meas in u sign
print(f"a={a} ko={ko} G={G} ke={ke} grid {nr}x{nth}: kappa={kappa:.3f}")
print(f"  eps^L(0) = {epsL0:+.3e};  -8 kappa J_meas = {-8 * kappa * Jm:+.3e};  ratio {epsL0 / (-8 * kappa * Jm):.3f}")
# layer pieces
m = r < a + 7 * np.sqrt(ke * ko)
h1L = H[1] - h1b
dh2 = H[2] - h2b
I1 = np.trapezoid(4 * kappa * h1L[m] , r[m])
I2 = np.trapezoid(2 * dh2[m] / ke, r[m])
print(f"  int 4 kappa h1L dn = {I1:+.3e}; int 2 dh2/ke dn = {I2:+.3e}; max|dh2| = {np.abs(dh2[m]).max():.2e} (ke^2.5 = {ke**2.5:.1e}, ke^2 = {ke**2:.1e}, ke*h1L max = {ke * np.abs(h1L[m]).max():.1e})")
print(f"  h3 total at wall {H[3][0]:+.3e}, bulk h3 {h3b[0]:+.3e}; h1 total {H[1][0]:+.3e}, bulk {h1b[0]:+.3e}")

# exact identity on the data:  eps^L(0) = -int [ (4 h1L - 3 epsL)/r - 2 dh2/ke ] dr   (all on this grid, so consistency is grid-independent)
epsL = (H[1] + H[3]) - eps_b
mm = r < a + 9 * np.sqrt(ke * ko)
t1 = -np.trapezoid(4 * h1L[mm] / r[mm], r[mm])
t2 = np.trapezoid(3 * epsL[mm] / r[mm], r[mm])
t3 = np.trapezoid(2 * dh2[mm] / ke, r[mm])
print(f"exact identity: eps^L(0) = {epsL[0]:+.3e}  vs  [-int 4 h1L/r] {t1:+.3e} + [+int 3 epsL/r] {t2:+.3e} + [+int 2 dh2/ke] {t3:+.3e} = {t1 + t2 + t3:+.3e}")
print(f"  relative size of the three terms to eps^L(0): {t1 / epsL[0]:.3f}, {t2 / epsL[0]:.3f}, {t3 / epsL[0]:.3f}   (asymptotically 1, 0, 0)")
Rasym = epsL[0] / (-np.trapezoid(4 * kappa * h1L[mm], r[mm]))
print(f"RESULT kappa*delta = {kappa * np.sqrt(ke * ko):.3f}   R = eps^L(0) / (-4 kappa int h1L dn) = {Rasym:.3f}   (1 if P_T(0) = -kappa J holds asymptotically; 3.25/4 = 0.81)")

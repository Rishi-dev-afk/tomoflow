"""Independent polar-coordinate check (sympy) of the ring curvature algebra behind the 4 kappa J term of g3 (hot.py).
Starts from the ring kinetic equation  cos p dh/dr - (sin p / r) dh/dp + Gamma h = S  and the sine-harmonic expansion
h = sum_m h_m(r) sin(m p); it does NOT reuse the wall-frame algebra of PROJECT.md 'Next-order slip'.   Run: python ringderiv.py
Prints each check as OK / FAIL (symbolic difference must be exactly zero)."""
import sympy as sp

r, p, ke, ko, rw = sp.symbols("r p ke ko r_w", positive=True)
M = 6
h = [None] + [sp.Function(f"h{m}")(r) for m in range(1, M + 1)]
H = sum(h[m] * sp.sin(m * p) for m in range(1, M + 1))
stream = sp.cos(p) * sp.diff(H, r) - sp.sin(p) / r * sp.diff(H, p)
avg = lambda f: sp.simplify(sp.integrate(sp.expand(f), (p, 0, 2 * sp.pi)) / (2 * sp.pi))
ok = lambda name, d: print(("OK    " if sp.simplify(d) == 0 else "FAIL  ") + name)

# 1. streaming couples sin(n p) to sin((n -+ 1) p):  coefficient of sin(n p) (n <= 4 so the truncation at M = 6 is irrelevant)
for n in range(1, 5):
    coef = sp.simplify(sp.integrate(sp.expand(stream * sp.sin(n * p)), (p, 0, 2 * sp.pi)) / sp.pi)
    hm = h[n - 1] if n > 1 else 0
    pred = sp.diff(hm, r) / 2 - (n - 1) / (2 * r) * hm + sp.diff(h[n + 1], r) / 2 + (n + 1) / (2 * r) * h[n + 1]
    ok(f"streaming coefficient of sin({n}p) = h_{n-1}'/2 - {n-1} h_{n-1}/2r + h_{n+1}'/2 + {n+1} h_{n+1}/2r  (h_0 = 0)", coef - pred)

# 2. moments in harmonics: current, P = <sin p cos^2 p h>, <sin^3 p h>
j, P, S3 = avg(sp.sin(p) * H), avg(sp.sin(p) * sp.cos(p)**2 * H), avg(sp.sin(p)**3 * H)
ok("<sin p h> = h1/2", j - h[1] / 2)
ok("P = <sin p cos^2 p h> = (h1 + h3)/8", P - (h[1] + h[3]) / 8)
ok("<sin^3 p h> = (3 h1 - h3)/8", S3 - (3 * h[1] - h[3]) / 8)

# 3. exact moment identities (no collisions, no source): stream projected on sin p cos p and on sin p
T = avg(sp.sin(p) * sp.cos(p) * H)
ok("<sin p cos p stream> = dP/dr + 2P/r - <sin^3 p h>/r", avg(sp.sin(p) * sp.cos(p) * stream) - (sp.diff(P, r) + 2 * P / r - S3 / r))
ok("<sin p stream> = dT/dr + 2T/r  (tangential momentum, T = <sin p cos p h>)", avg(sp.sin(p) * stream) - (sp.diff(T, r) + 2 * T / r))
# so P' = -2P/r + <sin^3 h>/r - (1/ke + ke/G^2) T. Layer part: T_T is O(ke^2.5) (momentum relaxation only), P_T = (h1+h3)/8 is itself small, hence
#   (h1 + h3)' = (h1 - 3 h3)/r  [= the n = 2 equation with h2 = 0]  ->  h3 = -h1 + eps,  eps' = 4 h1 / r
#   P_T(0) = eps(0)/8 = -(1/2) int_0^inf h1 dn / r_w  = -kappa J,   J = int u_T dn,  u_T = h1/2     (inner wall, r increasing into the fluid)
# Outer wall: n = -r_hat, d/dn = -d/dr, kappa = -1/r, t = +theta_hat: same form P_T(0) = -kappa J.  Inner wall t = -theta_hat flips P and J together.

# 4. outer-solution data at the wall: h2 = -ke (u' - u/r), h3 = -ko (h2'/2 - h2/r), h1 = 2u, with u(r_w) = 0, u'(r_w) = om0, u'' = c
om0, c = sp.symbols("omega0 c")
u = om0 * (r - rw) + c * (r - rw)**2 / 2
h2 = -ke * (sp.diff(u, r) - u / r)
h3 = -ko * (sp.diff(h2, r) / 2 - h2 / r)
om = sp.diff(u, r) + u / r                                    # vorticity (1/r) d(r u)/dr
at = lambda f: sp.simplify(f.subs(r, rw))
ok("h3(wall) = ko ke (omega'/2 - 2 omega / r)", at(h3) - ko * ke * (at(sp.diff(om, r)) / 2 - 2 * at(om) / rw))
# local wall frames: inner  n = +r_hat, t = -theta_hat: h_m(local) = -h_m;  outer  n = -r_hat, t = +theta_hat: h_m(local) = (-1)^(m+1) h_m
kap_in, dn_in, f3_in, f2_in = 1 / rw, 1, -1, -1
kap_out, dn_out, f3_out, f2_out = -1 / rw, -1, 1, -1
for name, kap, dn, f3, f2 in (("inner", kap_in, dn_in, f3_in, f2_in), ("outer", kap_out, dn_out, f3_out, f2_out)):
    B = 2 * kap * at(om) - dn * at(sp.diff(om, r)) / 2         # B = 2 kappa w0 - d_n w0 / 2
    ok(f"{name} wall: h3(local) = ko ke B,  B = 2 kappa w0 - d_n w0 / 2", f3 * at(h3) - ko * ke * B)
    ok(f"{name} wall: h2(local) = ke A, A = w0 (strain = vorticity at a no-slip wall)", f2 * at(h2) - ke * at(om))

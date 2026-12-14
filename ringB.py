"""Ring a < r < a + 1 with a perpendicular magnetic field (krc = ko/rc) and odd rates of Eq. 12 (p = 0 or 4).  Session 7, step 2.
Azimuthal drive E = -(R/r) theta-hat, R = a + 1/2, as in ring.py.  Theory from arXiv:2503.14461v2 Table I (as printed); kinetic = Eq. 5 with the Lorentz
term +(1/rc) d/dp and the full diffuse condition Eq. 15.  ring.theory is NOT used or changed; at krc = 0, p = 0 this module reproduces it.

Derived here (by hand from Table I, our reading, not in the paper): for the axisymmetric azimuthal flow u = u(r) theta-hat (u_r = 0 by Eq. 18a and no penetration)
 - the theta component of Eqs. 18c, 18e contains no B term (the Hall viscosity and the eps_ij terms act on u_r = 0): the bulk equation is the B = 0 one with ko -> ko/(1 + (3 krc)^2);
 - the radial component of 18b gives the Hall field -d(dmu)/dr = (2/rc) u;
 - N = [n_i n_j n_k d_k S_ij] = d_r S_rr = 0 (S_rr = -2 d_r u_r = 0), so the Y2 / T2 terms drop out: the ring does NOT exercise Y2 / T2;
 - slip  u_t(2) = tsign * ( -32/(15 pi) s - ko/(2 (1 + (3 krc)^2)) * Bg ),  Bg = 2 kappa s - dn(w)/2 (the B = 0 combination, kappa s - X/2 of the paper),  s = wall vorticity;
 - layer  u_T = Y0(chi; krc) s + ko Y1(chi; krc) Bg.
Commands: python ringB.py check   (B = 0 identities, about 1 min)"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from constriction import cheb
from channelB import layer_functions, lam_odd


def theory(a, ke, ko=2.0, G=2.0, krc=0.0, p=0, n=80, N=201, hall=False):
    """Returns (Q, Q0 hydrodynamic, dict).  Q = bulk (u0 + ke u2) flux plus the layer flux ke * int u_T d(distance)."""
    s, D = cheb(n)
    r = a + 0.5 * (s + 1)
    D = 2 * D                                    # d/dr; index 0 = outer wall, n = inner
    R = a + 0.5
    kB = ko / (1 + (3 * krc) ** 2)
    L = 0.25 * (D @ D + np.diag(1 / r) @ D - np.diag(1 / r**2)) - np.eye(n + 1) / G**2
    L[[0, n]] = np.eye(n + 1)[[0, n]]
    rhs = -R / r
    rhs[[0, n]] = 0
    u0 = np.linalg.solve(L, rhs)
    w = D @ u0 + u0 / r
    dw = D @ w
    walls = {}
    for name, i, kappa, dn, tsign in (("outer", 0, -1 / (a + 1), -1, 1), ("inner", n, 1 / a, 1, -1)):
        sw, dnw = w[i], dn * dw[i]
        Bg = 2 * kappa * sw - 0.5 * dnw
        g = -32 / (15 * np.pi) * sw - kB / 2 * Bg
        walls[name] = (i, sw, Bg, tsign, g)
    rhs = -kB / G**2 * (u0 / G**2 - R / r)
    for i, _, _, tsign, g in walls.values():
        rhs[i] = tsign * g
    u2 = np.linalg.solve(L, rhs)
    mom = np.array([0 if k % 2 else 2 / (1 - k**2) for k in range(n + 1)])
    wts = 0.5 * np.linalg.solve(np.polynomial.chebyshev.chebvander(s, n).T, mom)
    Q = wts @ (u0 + ke * u2)
    d = np.linspace(0, min(1.0, 40 * np.sqrt(ke * ko)), 4001)
    chi = d / np.sqrt(ke * ko)
    lf = layer_functions(chi, ko, krc, ke, p, N)
    uTs = {}
    for name, (i, sw, Bg, tsign, _) in walls.items():
        uT = lf["Y0"] * sw + ko * lf["Y1"] * Bg
        uTs[name] = (d, uT, tsign)
        Q += ke * tsign * np.trapezoid(uT, d)
    extra = dict(r=r, u0=u0, u2=u2, u_bulk=u0 + ke * u2, walls=walls, layer=uTs, wts=wts)
    if hall:
        extra["hall_bulk"] = 2 * krc / ko * (u0 + ke * u2)       # -d(dmu)/dr = (2/rc)(u0 + ke u2)  (18b, 18c, radial component)
    return Q, wts @ u0, extra


def hall_field(a, ke, ko, G, krc, p, rr, n=80, N=201):
    """Radial Hall field -d(dmu)/dr at the radii rr (session 7). Bulk: (2/rc)(u0 + ke u2) (Eq. 18b, 18c radial component).
    Layer: Eq. 20e with n inward, t = eps n, u_T.t = uT (the scalar in theory()), [n t S] = wall vorticity, N = 0:
        d(dmu)/dn |layer = ke [ (2/rc) uT + T0 s / ko + T1 Bg ]   (n_r = +1 at the inner wall, -1 at the outer wall)
    so  hall = bulk - n_r * ke [ ... ] summed over the two walls.  Returns (bulk_only, with_layer)."""
    from scipy.interpolate import BarycentricInterpolator
    Q, Q0, ex = theory(a, ke, ko, G, krc, p, n=n, N=N)
    rc_inv = krc / ko
    ub = BarycentricInterpolator(ex["r"], ex["u_bulk"])(rr)
    bulk = 2 * rc_inv * ub
    tot = bulk.copy()
    for name, nr_sign, dist in (("inner", 1, rr - a), ("outer", -1, a + 1 - rr)):
        i, sw, Bg, tsign, _ = ex["walls"][name]
        lf = layer_functions(np.clip(dist, 0, None) / np.sqrt(ke * ko), ko, krc, ke, p, N)
        uT = lf["Y0"] * sw + ko * lf["Y1"] * Bg
        tot -= nr_sign * ke * (2 * rc_inv * uT + lf["T0"] * sw / ko + lf["T1"] * Bg)
    return bulk, tot


def kinetic(a, ke, ko=2.0, G=2.0, krc=0.0, p=0, nr=201, nth=128, profile=False):
    """cos(p) dh/dr - sin(p)/r dh/dp + (1/rc) dh/dp + collisions = 2 ke R/r sin(p).  Full diffuse walls (Eq. 15); the m = 0 mode carries a 1e-9 rate
    (h = const solves the homogeneous problem).  Node 0 is the INNER wall (r = a), node nr-1 the outer one."""
    rc_inv = krc / ko
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    dp = th[1] - th[0]
    q = 0.95 * np.pi / 2
    s = np.linspace(-1, 1, nr)
    ds = s[1] - s[0]
    r = a + 0.5 * (1 + np.sin(q * s) / np.sin(q))
    drds = 0.5 * q * np.cos(q * s) / np.sin(q)
    m = np.fft.fftfreq(nth, 1 / nth).astype(int)
    am = np.abs(m)
    lam = lam_odd(np.maximum(am, 1), ko, ke, p)
    rate = np.where(am % 2 == 0, 1 / ke, lam / ko)
    rate[am == 1] = 0
    rate = rate + ke / G**2
    rate[m == 0] = 1e-9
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

    c, sn = np.cos(th), np.sin(th)
    A = sum(sp.kron(sp.diags(1 / drds) @ upwind(nr, ds, g, False), sp.diags(np.where(g * c > 0, c, 0))) for g in (1, -1))
    Dp = {g: upwind(nth, dp, g, True) for g in (1, -1)}
    for g in (1, -1):                            # advection speed in p: rc_inv - sin(p)/r
        blocks = []
        for i in range(nr):
            V = rc_inv - sn / r[i]
            blocks.append(sp.diags(np.where(g * V > 0, V, 0)) @ Dp[g])
        A = A + sp.block_diag(blocks, format="csr")
    A = (A + sp.kron(sp.eye(nr), sp.csr_matrix(M))).tocsr()
    b = (2 * ke * (a + 0.5) / r[:, None] * sn).ravel()
    inc = np.zeros((nr, nth), bool)
    inc[0], inc[-1] = c > 0, c < 0               # incoming (into the fluid) at the inner / outer wall
    mask = inc.ravel()
    wgt = 0.5 * dp * np.abs(c)
    rows, cols, vals = [], [], []
    for node, incoming in ((0, c > 0), (nr - 1, c < 0)):
        out = np.where(~incoming)[0]
        for j in np.where(incoming)[0]:
            rows += [node * nth + j] * len(out)
            cols += [node * nth + k for k in out]
            vals += [-wgt[k] for k in out]
    A = sp.diags((~mask).astype(float)) @ A + sp.diags(mask.astype(float)) + sp.coo_matrix((vals, (rows, cols)), shape=A.shape)
    b[mask] = 0
    h = spsolve(A.tocsc(), b).reshape(nr, nth)
    j = (h * sn).mean(1)
    out = dict(r=r, u=j, mu=h.mean(1), Q=float(np.trapezoid(j * drds, s)))
    if profile == "full":
        out["h"] = h
    return out


def check():
    import ring
    print("B = 0, p = 0: theory against ring.theory")
    worst = 0
    for a, ke, ko, G in ((0.5, 0.0125, 2.0, 2.0), (2.0, 0.00625, 1.0, 1.0), (1.0, 0.025, 4.0, 3.0)):
        t0 = ring.theory(a, ke, ko, G)
        t1 = theory(a, ke, ko, G)
        d = max(abs(t1[0] / t0[0] - 1), abs(t1[1] / t0[1] - 1))
        worst = max(worst, d)
        print(f"  a={a} ke={ke} ko={ko} G={G}: Q {t1[0]:.8f} vs {t0[0]:.8f}  rel diff {d:.1e}")
    print("B = 0: kinetic (full diffuse, gauge) against ring.kinetic on the same grid")
    for a, ke, nr, nth in ((0.5, 0.0125, 101, 64), (1.0, 0.025, 101, 64)):
        k0 = ring.kinetic(a, ke, nr=nr, nth=nth)
        k1 = kinetic(a, ke, nr=nr, nth=nth)["Q"]
        d = abs(k1 / k0 - 1)
        worst = max(worst, d)
        print(f"  a={a} ke={ke} grid {nr}x{nth}: {k1:.9f} vs {k0:.9f}  rel diff {d:.1e}")
    return worst


def scan(budget=250):
    """Resumable scan -> ringBscan.csv. Grids (nr, nth): (201,256), (201,384), (401,128), (201,128). a = 1, ko = G = 2."""
    import csv, pathlib, time
    path = pathlib.Path(__file__).resolve().parent / "ringBscan.csv"
    rows = list(csv.DictReader(open(path))) if path.exists() else []
    have = {(r["krc"], r["p"], r["ke"], r["nr"], r["nth"]) for r in rows}
    t0 = time.time()
    new = not path.exists()
    with open(path, "a", newline="") as fh:
        w = csv.DictWriter(fh, ["a", "ko", "G", "krc", "p", "ke", "nr", "nth", "Q_kin", "Q_theory", "Q_hydro"])
        if new:
            w.writeheader()
        for krc, p in ((0.0, 0), (1.0, 0), (3.0, 0), (1.0, 4)):
            for ke in (0.025, 0.0125, 0.00625, 0.003125):
                th = theory(1.0, ke, 2.0, 2.0, krc, p)
                for nr, nth in ((201, 256), (201, 384), (401, 128), (201, 128)):
                    if (str(krc), str(p), str(ke), str(nr), str(nth)) in have:
                        continue
                    if time.time() - t0 > budget:
                        print("budget used; rerun")
                        return
                    k = kinetic(1.0, ke, 2.0, 2.0, krc, p, nr=nr, nth=nth)["Q"]
                    w.writerow(dict(a=1.0, ko=2.0, G=2.0, krc=krc, p=p, ke=ke, nr=nr, nth=nth, Q_kin=repr(float(k)), Q_theory=repr(float(th[0])), Q_hydro=repr(float(th[1]))))
                    fh.flush()
                    print(krc, p, ke, nr, nth, f"{k:.7f}", flush=True)


def _f(x):
    import re
    return float(re.sub(r"np\.float64\((.*)\)", r"\1", x))


def table():
    import csv, pathlib
    rows = list(csv.DictReader(open(pathlib.Path(__file__).resolve().parent / "ringBscan.csv")))
    d = {}
    for r in rows:
        d.setdefault((float(r["krc"]), int(r["p"]), float(r["ke"])), {})[(int(r["nr"]), int(r["nth"]))] = r
    print("limit = Q(201,384) + 0.8 (Q(201,384) - Q(201,256)) [order-2 angle] + (Q(401,128) - Q(201,128)) [nr]; band = |angle shift| + |nr shift|")
    print("krc p  ke        error %     band %   error/ke")
    for (krc, p, ke), g in sorted(d.items()):
        if len(g) < 4:
            continue
        q = {k: _f(v["Q_kin"]) for k, v in g.items()}
        sa = 0.8 * (q[(201, 384)] - q[(201, 256)])
        sr = q[(401, 128)] - q[(201, 128)]
        lim = q[(201, 384)] + sa + sr
        th = _f(g[(201, 256)]["Q_theory"])
        e = th / lim - 1
        print(f"{krc:3.0f} {p}  {ke:8.6f} {100*e:+9.3f}  {100*(abs(sa)+abs(sr))/lim:8.3f}  {e/ke:8.2f}")


if __name__ == "__main__":
    import sys
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        print("worst:", check())
    elif cmd == "scan":
        scan()
        table()
    elif cmd == "table":
        table()


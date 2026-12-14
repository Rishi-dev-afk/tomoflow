"""Next-order, O(ke^1.5), tangential wall slip at B = 0, p = 0. Derivation: PROJECT.md 'Next-order slip'. Not from the paper; not claimed new.
  g3 = ke^1.5 * [ 4 ko^-0.5 (C0 A + ko C1 B)  +  4 kappa ko^0.5 (I0 A + ko I1 B)  -  9/4 ko^1.5 I2 d2A/ds2 ],
  A = w0, B = 2 kappa w0 - dn_w0 / 2 (each wall), I2 = 32 / (15 pi)
  C_i = <cos |sin|^3 d(f_i)/dchi at the wall>,  I_i = int Y_i dchi.   No fitted constant.
Run: python hot.py [coef|flat|neck|ring]"""
import sys
import numpy as np
import channel, constriction, extrap, ring

I0, I1 = channel.layer_integrals()


def coefficients(N=801):
    m = np.arange(3, N + 1, 2)
    n = len(m)
    A = 0.5 * np.eye(n) - 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    A[0, 0] = 0.25
    w, V = np.linalg.eig(np.linalg.inv(A))
    w, V = w.real, V.real
    z, wz = np.polynomial.legendre.leggauss(1200)
    th, wt = np.pi / 4 * (z + 1), np.pi / 4 * wz
    kern = wt * np.cos(th) * np.sin(th)**3 * 2 / np.pi            # <cos |sin|^3 f> for odd cosine harmonics
    mom = np.cos(np.outer(th, np.r_[1, m])).T @ kern
    out = []
    for wall in (8 / (np.pi * (m + 2) * (m - 2)), np.eye(n)[0]):
        d = -V @ (np.sqrt(w) * np.linalg.solve(V, wall))          # a_m'(0), m >= 3
        out.append(mom[0] * d[0] + mom[1:] @ d)                    # a1 = a3
    return tuple(out)


C0, C1 = coefficients()


def third_integral(N=801):
    """I2 = [sqrt(B_N)]_33 of the sine-mode layer f2 (Eqs. 50, 56b): int b3 dchi = -3/4 I2 at B = 0."""
    n = (N - 1) // 2
    B = 0.5 * np.eye(n) - 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    w, V = np.linalg.eigh(B)
    return float(V[0]**2 @ np.sqrt(w))


I2 = third_integral()


def g3(s, dnw, kappa, ko, curv=1.0):
    """slip per ke^1.5 along the wall's own tangent"""
    B = 2 * kappa * s - 0.5 * dnw
    return 4 / np.sqrt(ko) * (C0 * s + ko * C1 * B) + curv * 4 * kappa * np.sqrt(ko) * (I0 * s + ko * I1 * B)


def flat_theory(ke, ko, G):
    """integrated channel.asymptotic (exact y integral), and the same plus g3"""
    t = np.tanh(1 / G)
    Q0 = G**2 * (1 - G * t)
    # int cosh(2x/G)/cosh(1/G) = G t ;  int 2x sinh(2x/G)/cosh(1/G) = G - G^2 t
    ich = G * t
    ixs = G - G**2 * t
    iB = (64 / (15 * np.pi) * G * t + ko) * ich + ko / (2 * G) * (ixs - t * ich)
    delta = np.sqrt(ke * ko)
    iT = delta * (-4 * G * t * I0 - 4 * ko * I1)
    old = Q0 + ke * (iB + iT)
    return old, old + ke**1.5 * g3(-2 * G * t, 4.0, 0.0, ko) * G * t


def flat_kinetic(ke, ko, G):
    res = {}
    for nx, nth in ((1500, 64), (3000, 64), (6000, 64), (1500, 128)):
        x, u = channel.kinetic(ke, ko, G, nx=nx, nth=nth)
        res[nx, nth] = np.trapezoid(u, x)
    n = [1500, 3000, 6000]
    q = [res[k, 64] for k in n]
    lim, d = extrap.band([extrap.rich(n, q, p)[0] for p in (1.5, 2)])
    dth = res[1500, 128] - res[1500, 64]
    return lim + dth * 4 / 3, d + abs(dth) / 3


def test_flat():
    x = np.linspace(-0.5, 0.5, 200001)
    for ko, G in ((2.0, 2.0), (0.5, 2.0), (2.0, 8.0), (2.0, 0.5)):
        quad = np.trapezoid(channel.asymptotic(x, 0.01, ko, G)[1], x)
        print(f"-- ko={ko} G={G}   (analytic integral vs quadrature at ke=0.01: {flat_theory(0.01, ko, G)[0] / quad - 1:+.1e})")
        prev = None
        for ke in (0.025, 0.0125, 0.00625, 0.003125):
            K, dK = flat_kinetic(ke, ko, G)
            old, new = flat_theory(ke, ko, G)
            e0, e1 = old / K - 1, new / K - 1
            order = "" if prev is None else f"   orders {np.log2(abs(prev[0] / e0)):.2f} -> {np.log2(abs(prev[1] / e1)):.2f}"
            print(f"   ke={ke:<9} err old {e0:+.3e}  with g3 {e1:+.3e}  (grid +-{dK / K:.0e})  new/ke^2 {e1 / ke**2:+.2f}{order}", flush=True)
            prev = (e0, e1)


def ring_response(a, ko=2.0, G=2.0, n=80, curv=1.0):
    """current from g3 per ke^1.5 in the ring a < r < a + 1 (same operator and wall data as ring.theory)"""
    z, D = constriction.cheb(n)
    r = a + 0.5 * (z + 1)
    D = 2 * D
    L = 0.25 * (D @ D + np.diag(1 / r) @ D - np.diag(1 / r**2)) - np.eye(n + 1) / G**2
    L[[0, n]] = np.eye(n + 1)[[0, n]]
    rhs = -(a + 0.5) / r
    rhs[[0, n]] = 0
    u0 = np.linalg.solve(L, rhs)
    w = D @ u0 + u0 / r
    dw = D @ w
    b = np.zeros(n + 1)
    for i, kappa, dn, tsign in ((0, -1 / (a + 1), -1, 1), (n, 1 / a, 1, -1)):
        b[i] = tsign * g3(w[i], dn * dw[i], kappa, ko, curv)
    u = np.linalg.solve(L, b)
    mom = np.array([0 if k % 2 else 2 / (1 - k**2) for k in range(n + 1)])
    return 0.5 * np.linalg.solve(np.polynomial.chebyshev.chebvander(z, n).T, mom) @ u


def ring_kinetic(a, ke):
    """Richardson in nr and nth separately (order 2 assumed, spread over orders 1.5-2 as band)"""
    q = {k: ring.kinetic(a, ke, nr=k[0], nth=k[1]) for k in ((200, 128), (400, 128), (800, 128), (200, 192), (200, 256))}
    out, band = q[200, 128], 0.0
    for keys, n in ((((200, 128), (400, 128), (800, 128)), [200, 400, 800]), (((200, 128), (200, 192), (200, 256)), [128, 192, 256])):
        v = [q[k] for k in keys]
        lim, d = extrap.band([extrap.rich(n, v, p)[0] for p in (1.5, 2)])
        out += lim - q[200, 128]
        band += d
    return out, band


def test_ring():
    for a in (0.5, 2.0):
        r1, r0 = ring_response(a), ring_response(a, curv=0.0)
        print(f"-- ring inner radius {a}: g3 current per ke^1.5 {r1:+.5f}, without the 4 kappa J term {r0:+.5f}")
        for ke in (0.025, 0.0125, 0.00625, 0.003125):
            K, dK = ring_kinetic(a, ke)
            old = ring.theory(a, ke)[0]
            e = [(old + ke**1.5 * r) / K - 1 for r in (0.0, r0, r1)]
            print(f"   ke={ke:<9} err/ke^2: old {e[0] / ke**2:+9.2f}  no-kappaJ {e[1] / ke**2:+9.2f}  full {e[2] / ke**2:+8.2f}   (full err {e[2]:+.2e}, grid +-{dK / K:.0e})", flush=True)


def neck_response(a, L=2.0, ko=2.0, G=2.0, nx=48, ny=40, curv=1.0, second=1.0):
    r = constriction.solve(a=a, L=L, ko=ko, G=G, nx=nx, ny=ny)
    w = r["wall"]
    d2 = lambda v: (w["dx"] @ ((w["dx"] @ v) / w["root"])) / w["root"]       # d2/ds2, same on both walls' tangents
    extra = lambda v: -second * 2.25 * ko**1.5 * I2 * d2(v)
    return w["slip_response"](g3(w["s"], w["dnw"], w["kappa"], ko, curv) + extra(w["s"]),
                              g3(w["st"], w["dnwt"], w["kappa"], ko, curv) + extra(w["st"]))


def test_neck():
    R = extrap.load()
    for a, kes in ((0.15, [0.0125 / 2**i for i in range(7)]), (0.05, [0.00078125, 0.000390625, 0.0001953125])):
        dQ = neck_response(a)
        print(f"   without the d2w/ds2 term: {neck_response(a, second=0.0):+.6f};  I2 = {I2:.6f} vs 32/(15 pi) = {32 / (15 * np.pi):.6f}")
        print(f"-- a={a}: g3 current per ke^1.5 = {dQ:+.6f}  (grid change {neck_response(a, nx=64, ny=48) / dQ - 1:+.1e})")
        for ke in kes:
            q = extrap.analyse(R, a, ke)
            th = constriction.solve(a=a, ke=ke, nx=48, ny=40)["Qdisp"]
            new = (1 + q["err"]) * (1 + ke**1.5 * dQ / th) - 1
            print(f"   ke={ke:<12.7g} err/ke old {q['err'] / ke:+.3f}  with g3 {new / ke:+.3f} +-{q['derr'] / ke:.3f}   new/ke^2 {new / ke**2:+.0f}", flush=True)


if __name__ == "__main__":
    print(f"C0 = {C0:.6f}  C1 = {C1:.6f}  I0 = {I0:.6f}  I1 = {I1:.6f}")
    for t in [v for v in sys.argv[1:] if v != "coef15"] or ([] if "coef15" in sys.argv else ["coef", "flat", "neck"]):
        if t == "coef":
            for N in (101, 201, 401, 801, 1201):
                print("   N", N, coefficients(N))
        else:
            {"flat": test_flat, "neck": test_neck, "ring": test_ring}[t]()


def test_coef15():
    """predicted ke -> 0 coefficient of the OLD error (-dQ/Q0) against data; fits of the leftover with a free ke^1.5 term; 13 geometries"""
    import geomfit
    R = extrap.load()
    for a in (0.15, 0.05):
        r = constriction.solve(a=a, ke=1e-9, nx=48, ny=40)
        pred = -neck_response(a) / r["Q0"]
        print(f"-- a={a}: predicted old error / ke^1.5 as ke -> 0 = {pred:.2f}   (without d2w/ds2 term {-neck_response(a, second=0) / r['Q0']:.2f})")
    kes = np.array([0.0125 / 2**i for i in range(7)])
    dQ = neck_response(0.15)
    rows = [extrap.analyse(R, 0.15, k) for k in kes]
    th = [constriction.solve(a=0.15, ke=k, nx=48, ny=40)["Qdisp"] for k in kes]
    res = np.array([((1 + q["err"]) * (1 + k**1.5 * dQ / t) - 1) / k**1.5 for q, k, t in zip(rows, kes, th)])
    sig = np.array([max(q["derr"], 1e-5) for q in rows]) / kes**1.5
    print("   leftover / ke^1.5:", np.round(res, 1), "+-", np.round(sig, 1))
    for pw in ((0, .5, 1), (0, .5, 1, 1.5), (.5, 1, 1.5), (.5, 1)):
        for lo in (0, 2):
            if len(kes) - lo <= len(pw):
                continue
            A = np.array([kes**p for p in pw]).T[lo:] / sig[lo:, None]
            c = np.linalg.lstsq(A, res[lo:] / sig[lo:], rcond=None)[0]
            err = np.sqrt(np.diag(np.linalg.inv(A.T @ A)))
            c15 = f"   leftover ke^1.5 coefficient {c[0]:+.1f} +-{err[0]:.1f}" if pw[0] == 0 else "   (ke^1.5 leftover fixed to 0)"
            print(f"   powers beyond 1.5: {pw} from ke <= {kes[lo]:.4g}: chi2 {np.sum((A @ c - res[lo:] / sig[lo:])**2):8.1f} / {len(kes) - lo - len(pw)}{c15}")
    print("-- 13 geometries: error/ke^2 old -> with g3, at ke = 0.0125 and 0.00625")
    P = geomfit.points()
    cache = {}
    for L, a in geomfit.CASES:
        d = neck_response(a, L=L, nx=48, ny=40)
        out = []
        for ke in (0.0125, 0.00625):
            p = next(p for p in P if (p["L"], p["a"], p["ke"]) == (L, a, ke))
            t = constriction.solve(a=a, L=L, ke=ke, nx=48, ny=40)["Qdisp"]
            e0 = p["err"] * ke
            e1 = (1 + e0) * (1 + ke**1.5 * d / t) - 1
            out.append((e0 / ke**2, e1 / ke**2, abs(e0), abs(e1)))
        print(f"   L={L:<4} a={a:<7} old {out[0][0]:+7.1f} {out[1][0]:+7.1f}   new {out[0][1]:+7.1f} {out[1][1]:+7.1f}   |new/old| error at 0.00625: {out[1][3] / out[1][2]:.2f}")


if __name__ == "__main__" and "coef15" in sys.argv:
    test_coef15()

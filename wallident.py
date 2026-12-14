"""Session 6, step (l) (PROJECT.md): the exact wall identity of the ring evaluated term by term on kinetic inner-wall harmonics.  B = 0, p = 0.  DIAGNOSTIC ONLY.
Setting: h(r, p) = sum_m h_m(r) sin(m p), h = 0 on the walls for the incoming directions (cos p > 0 at the inner wall), so with S_mk = sigma(m-k) - sigma(m+k),
sigma(j) = 2 sin(j pi/2) / (pi j) (sigma(0) = 0) the wall condition is EXACTLY  h_m(a) = - sum_(k even) S_mk h_k(a)  for odd m.
Projection on v_t v_n^2 = (sin p + sin 3p)/4:   (h1 + h3)(a)/8 = sum_(k even) w_k h_k(a),   w_k = -(S_1k + S_3k)/8      (identity W).
Bulk/layer split: h1 = h1b + h1L etc. (bulk from the fitted bulk and the exact hierarchy, as g0check.py), h1b = 2 u(a),  P_T(0) = (h1L + h3L)(a)/8 = eps^L(0)/8.  So
   u/4 = T1 + T2 - h3b/8 - P_T(0),   T1 = sum w_k h_k^b(a),  T2 = sum w_k (h_k - h_k^b)(a)     (even harmonics: bulk part and layer part).
Theory: u(a) = tsign (ke g1 + ke^1.5 g3), g3 = flat + 4 kappa J-block; hence  T1 - h3b/8 = ke tsign g1/4 (bulk, order ke),  T2 = flat/4 (layer even content, order ke^1.5),  P_T(0) = -(block)/4.
Each is compared with the kinetic value; the sum over k is shown against its truncation K.
Same nth + nr extrapolation as g0check.py (nth 256/384/512 at nr 201, order 2, plus nr 201/401/801 at nth 128, order 2; bands from orders 1.5 and 3).
usage: python wallident.py gen a ko G ke [budget_s]   (kinetic grids, harmonics 1..60 cached in ../scratch, also writes the profile files of ringslip.py; rerun until DONE)
       python wallident.py an a ko G ke"""
import os, sys, time
import numpy as np
import ring, ringslip as rs, hot, layer, ringcurved as rc

MH = 60
GRIDS = [(201, 256), (201, 384), (201, 512), (201, 128), (401, 128), (801, 128)]


def hfile(a, ko, G, ke, nr, nth):
    return os.path.join(rs.SCR, f"wharm_a{a}_ko{ko}_G{G}_ke{ke}_{nr}_{nth}.npy")


def gen(a, ko, G, ke, budget=200.0):
    t0 = time.time()
    for nr, nth in GRIDS:
        f = hfile(a, ko, G, ke, nr, nth)
        if os.path.exists(f):
            continue
        if time.time() - t0 > budget:
            print("STOPPED (rerun)")
            return
        r, p, h = ring.kinetic(a, ke, ko=ko, G=G, nr=nr, nth=nth, profile="full")
        H = np.array([r] + [2 * (h * np.sin(m * p)).mean(1) for m in range(1, MH + 1)])
        np.save(f, H)
        pf = rs.fname(a, ko, G, ke, nr, nth)
        if not os.path.exists(pf):
            np.save(pf, np.array([r, (h * np.sin(p)).mean(1)]))
        print(f"  done {nr}x{nth} ({time.time() - t0:.0f} s)", flush=True)
        del h
    print("DONE")


def sig(j):
    j = np.asarray(j, float)
    out = np.zeros_like(j)
    nz = j != 0
    out[nz] = 2 * np.sin(j[nz] * np.pi / 2) / (np.pi * j[nz])
    return out


def S(m, k):
    return sig(m - k) - sig(m + k)


def load(a, ko, G, ke):
    A = {n: np.load(hfile(a, ko, G, ke, 201, n))[1:] for n in (256, 384, 512)}
    B = {n: np.load(hfile(a, ko, G, ke, n, 128))[1:, ::(n - 1) // 200] for n in (201, 401, 801)}
    r = np.load(hfile(a, ko, G, ke, 201, 256))[0]
    H = {}
    for name, pth, pr in (("main", 2.0, 2.0), ("lo", 1.5, 1.5), ("hi", 3.0, 2.0)):
        th = rs.rich([1 / n for n in (256, 384, 512)], [A[n] for n in (256, 384, 512)], pth)
        H[name] = th + rs.rich([1 / 200, 1 / 400, 1 / 800], [B[n] for n in (201, 401, 801)], pr) - B[201]
    return r, H


def bulk(a, ko, G, ke, r, M=10, sweeps=3, deg=20):
    """fitted bulk u (as g0check) and its exact-hierarchy harmonics h_2 ... h_M (3 fixed-point sweeps)"""
    Cheb = np.polynomial.chebyshev.Chebyshev
    z, rc_, u0, u2, chi, g1 = rs.basis(a, ko, G)
    out = rs.fit(a, ko, G, ke, 0, 0, limit=True, verbose=False)
    cin, cout = out["inner"][0], out["outer"][0]
    P = Cheb(np.linalg.solve(np.polynomial.chebyshev.chebvander(z, len(z) - 1), u0 + ke * u2 + cin * chi["inner"] + cout * chi["outer"]), domain=[-1, 1])
    zz = np.cos(np.pi * np.arange(deg + 1) / deg)
    rr = a + 0.5 * (zz + 1)
    fit = lambda v: Cheb(np.polynomial.chebyshev.chebfit(zz, v, deg), domain=[-1, 1])
    h = {m: np.zeros(deg + 1) for m in range(1, M + 2)}
    h[1] = 2 * P(zz)
    for _ in range(sweeps):
        for n in range(2, M + 1):
            dsum = 2 * fit(h[n - 1] + h[n + 1]).deriv()(zz)
            lhs = 0.5 * dsum - ((n - 1) * h[n - 1] - (n + 1) * h[n + 1]) / (2 * rr)
            h[n] = -lhs / ((1 / ke if n % 2 == 0 else 1 / ko) + ke / G**2)
    x = 2 * (r - a) - 1
    return {m: fit(h[m])(x) for m in range(2, M + 1)}, P(x), out, g1, P


def an(a, ko, G, ke):
    r, H = load(a, ko, G, ke)
    hb, ub, out, g1, P = bulk(a, ko, G, ke, r)
    i, s, dnw, kappa, tsign, g = g1["inner"]
    delta = np.sqrt(ke * ko)
    cin = out["inner"][0]
    flat = tsign * ke**1.5 * 4 / np.sqrt(ko) * (hot.C0 * s + ko * hot.C1 * (2 * kappa * s - 0.5 * dnw))
    Jp = out["flux"]["inner"][1]
    ev = np.arange(2, MH + 1, 2)
    wk = -(S(1, ev) + S(3, ev)) / 8
    print(f"a={a} ko={ko} G={G} ke={ke}: kappa*delta {kappa * delta:.3f}, inner wall = first node (r = {r[0]:.4f})")
    res = {}
    for name in ("main", "lo", "hi"):
        h = H[name]
        wall = h[:, 0]                       # h_1 ... h_MH at the inner wall
        h1b, h3b = 2 * ub[0], hb[3][0]
        W_lhs = (wall[0] + wall[2]) / 8
        hkb = np.array([hb[k][0] if k <= 10 else 0.0 for k in ev])
        hk = wall[ev - 1]
        PT = (wall[0] + wall[2] - h1b - h3b) / 8
        res[name] = dict(W=W_lhs, wk=wk, hk=hk, hkb=hkb, PT=PT, h3b=h3b, h1b=h1b, wall=wall)
    m = res["main"]
    print("-- wall condition closure h_m(a) = -sum_k S_mk h_k(a), odd m, truncation K (kinetic wall harmonics, main extrapolation):")
    print("   K      m=1 lhs/rhs     m=3 lhs/rhs     m=5 lhs/rhs   (lhs = kinetic h_m(a), rhs = -sum_(k<=K) S_mk h_k(a))")
    for K in (2, 4, 8, 16, 32, 48, 60):
        sel = ev <= K
        line = f"   {K:3d} "
        for mm in (1, 3, 5):
            rhs = -np.sum(S(mm, ev[sel]) * m["hk"][sel])
            line += f"  {m['wall'][mm - 1]:+.5e}/{rhs:+.5e}"
        print(line)
    print("-- identity W: (h1+h3)(a)/8 = sum_k w_k h_k(a), cumulative in K, and its split T1 (bulk even content) + T2 (layer even content):")
    print("   K    sum_k w_k h_k      T1 (bulk)         T2 (layer)       (h1+h3)(a)/8 - sum")
    for K in (2, 4, 8, 16, 32, 48, 60):
        sel = ev <= K
        tot = np.sum(wk[sel] * m["hk"][sel]); T1 = np.sum(wk[sel] * m["hkb"][sel]); T2 = np.sum(wk[sel] * (m["hk"][sel] - m["hkb"][sel]))
        print(f"   {K:3d}  {tot:+.6e}  {T1:+.6e}  {T2:+.6e}   {m['W'] - tot:+.3e}")
    print("   per-k terms w_k h_k(a) (main), k = 2 ... 12:", ", ".join(f"{k}: {w * h:+.3e}" for k, w, h in zip(ev[:6], wk[:6], m["hk"][:6])))
    print("   even harmonics at the wall, layer part h_k - h_k^b, k = 2 ... 12:", ", ".join(f"{h - hb_:+.3e}" for h, hb_ in zip(m["hk"][:6], m["hkb"][:6])))
    # level of the theory pieces
    u_tot = ub[0]
    print(f"-- level check: u(a) (fitted bulk at the wall) {u_tot:+.6e}; ke*tsign*g1 {ke * tsign * g:+.6e}; slip beyond g1 c_in {cin:+.6e}; flat part {flat:+.6e}; block pred (flat J) {4 * kappa * Jp:+.6e}")
    # curved-layer prediction of P_T(0): -4 P_T = tsign ke^1.5 curved block, for the J the layer gives
    C = rc.cache()
    flatb, curved, kd, Lc, ts = rc.wall_blocks(a, ko, G, ke, "inner", "def", C, g1)
    PT_flat_pred = -ts * ke**1.5 * flatb / 4        # identity at kappa delta -> 0: P_T = -kappa J
    PT_curv_pred = -ts * ke**1.5 * curved / 4
    out_rows = []
    for name in ("main", "lo", "hi"):
        q = res[name]
        K = 60
        sel = ev <= K
        T1 = np.sum(wk[sel] * q["hkb"][sel]); T2 = np.sum(wk[sel] * (q["hk"][sel] - q["hkb"][sel]))
        bulkpart = T1 - q["h3b"] / 8                        # theory: ke tsign g1 / 4
        out_rows.append((name, bulkpart, T2, q["PT"], q["W"], np.sum(wk[sel] * q["hk"][sel])))
    print("-- term by term against the theory (K = 60): kinetic value | theory value | difference | difference / |P_T(0) curved|")
    print(f"   {'':6s}{'T1-h3b/8':>14s}{'ke*tsign*g1/4':>16s}{'T2':>14s}{'flat/4':>14s}{'P_T(0)':>14s}{'P_T flat J':>14s}{'P_T curved':>14s}")
    for name, bp, T2, PT, W, tot in out_rows:
        print(f"   {name:6s}{bp:+14.5e}{ke * tsign * g / 4:+16.5e}{T2:+14.5e}{flat / 4:+14.5e}{PT:+14.5e}{PT_flat_pred:+14.5e}{PT_curv_pred:+14.5e}")
    name, bp, T2, PT, W, tot = out_rows[0]
    d_bulk, d_T2, d_PT = bp - ke * tsign * g / 4, T2 - flat / 4, PT - PT_curv_pred
    d_PT_flat = PT - PT_flat_pred
    print(f"   differences (main), kinetic - theory:  bulk (T1-h3b/8 - ke tsign g1/4) {d_bulk:+.3e};  T2 - flat/4 {d_T2:+.3e};  P_T(0) - curved-layer P_T {d_PT:+.3e} (against flat-J P_T {d_PT_flat:+.3e})")
    sm_minus = (cin - flat)                                  # slip beyond g1 minus flat part  (= -4 P_T if X = 1)
    ex_slip = sm_minus - (-4 * PT_curv_pred)                 # same excess as g0check's X - 1, in slip units
    print(f"   slip-level excess (c_in - flat) - (-4 P_T curved) = {ex_slip:+.3e}  (= {ex_slip / (-4 * PT_curv_pred):+.3f} of the curved-layer block, X - 1);  quarter: {ex_slip / 4:+.3e}")
    ex_meas = (cin - flat) / 4 + PT                          # (slip beyond g1 - flat)/4 + P_T(0) measured; exactly d_bulk + d_T2 by identity W
    print(f"   accounting: (c_in - flat)/4 + P_T(0)_measured = {ex_meas:+.4e} = bulk {d_bulk:+.4e} + T2 {d_T2:+.4e} (sum {d_bulk + d_T2:+.4e});  X - 1 against the measured P_T = {-4 * ex_meas / (4 * PT):+.3f}")
    for name, bp, T2, PT, W, tot in out_rows:
        print(f"   band {name}: T2 {T2:+.4e}  P_T {PT:+.4e}  T1-h3b/8 {bp:+.4e}")
    # O(ke) slip law evaluated on the ACTUAL bulk field (fitted P incl. slip and ke u2), instead of the leading-order w0, dn w0
    u_, d1, d2 = P(-1.0), P.deriv(1)(-1.0) * 2, P.deriv(2)(-1.0) * 4
    w_a, dw_a = d1 + u_ / a, d2 + d1 / a - u_ / a**2
    g1_act = -32 / (15 * np.pi) * w_a - ko * kappa * w_a + ko / 4 * dw_a
    d_act = bp - ke * tsign * g1_act / 4
    print(f"-- O(ke) slip law on the actual bulk field: w0 {s:+.5f} -> w {w_a:+.5f} ({w_a / s - 1:+.3%}), dn w0 {dnw:+.4f} -> {dw_a:+.4f};  g1 {g:+.5f} -> {g1_act:+.5f}")
    print(f"   T1 - h3b/8 = {bp:+.5e};  ke tsign g1[w0]/4 = {ke * tsign * g / 4:+.5e} (diff {bp - ke * tsign * g / 4:+.3e});  ke tsign g1[actual]/4 = {ke * tsign * g1_act / 4:+.5e} (diff {d_act:+.3e})")
    print(f"   remaining quarter-excess after using the actual field: {d_act + d_T2:+.3e} vs before {d_bulk + d_T2:+.3e};  as slip units x4: {4 * (d_act + d_T2):+.3e} = {4 * (d_act + d_T2) / (4 * PT):+.3f} of 4 P_T(0) measured")
    return dict(kd=kappa * delta, ex_meas=ex_meas, PT=PT, d_bulk=d_bulk, d_T2=d_T2, d_PT=d_PT, d_act=d_act, g1_act=g1_act, d_PT_flat=d_PT_flat, ex_slip=ex_slip, PT_curv=PT_curv_pred, flat4=flat / 4, block4=-PT_flat_pred)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if sys.argv[1] == "summary":
        pass
    a, ko, G, ke = (float(x) for x in sys.argv[2:6]) if len(sys.argv) > 5 else (0, 0, 0, 0)
    if cmd == "gen":
        gen(a, ko, G, ke, float(sys.argv[6]) if len(sys.argv) > 6 else 200.0)
    elif cmd == "an":
        an(a, ko, G, ke)


def summary(cases):
    """compact table over cases (needs gen for each): excess relative to the measured 4 P_T(0), before and after using the actual bulk field in the O(ke) slip law"""
    print("   a   ko    ke     kd     X-1 (vs measured P_T)   bulk part   T2 part   |  bulk after actual-field g1 | remaining/(4 P_T)  | P_T meas / P_T curved layer")
    rows = []
    for a, ko, G, ke in cases:
        import io, contextlib
        with contextlib.redirect_stdout(io.StringIO()):
            d = an(a, ko, G, ke)
        den = 4 * d["PT"]
        rem = -4 * (d["d_act"] + d["d_T2"]) / den
        rows.append((a, ko, ke, d["kd"], -4 * d["ex_meas"] / den, -4 * d["d_bulk"] / den, -4 * d["d_T2"] / den, -4 * d["d_act"] / den, rem, d["PT"] / d["PT_curv"]))
        print("  %4.1f %3.0f %7.4f %6.3f   %+8.3f           %+8.3f   %+8.3f  |  %+8.3f                  |  %+8.3f           | %.3f" % rows[-1])
    return rows


if __name__ == "__main__" and sys.argv[1] == "summary":
    summary([(0.5, 4.0, 2.0, 0.001), (0.5, 4.0, 2.0, 0.0007), (0.5, 1.0, 2.0, 0.004), (0.5, 1.0, 2.0, 0.002), (1.0, 4.0, 2.0, 0.002)])


def h3band(a, ko, G, ke):
    """band of the bulk quantities at the wall from the fixed-point variants (sweeps, Chebyshev degree) of g0check: h3b(a), and the induced change of X - 1 (through P_T and T1 - h3b/8)"""
    r, H = load(a, ko, G, ke)
    out = []
    ev = np.arange(2, MH + 1, 2)
    wk = -(S(1, ev) + S(3, ev)) / 8
    h = H["main"]
    wall = h[:, 0]
    for sw, dg in ((3, 20), (3, 16), (3, 24), (4, 16), (4, 20)):
        hb, ub, out_, g1, P = bulk(a, ko, G, ke, r, sweeps=sw, deg=dg)
        i, s, dnw, kappa, tsign, g = g1["inner"]
        cin = out_["inner"][0]
        flat = tsign * ke**1.5 * 4 / np.sqrt(ko) * (hot.C0 * s + ko * hot.C1 * (2 * kappa * s - 0.5 * dnw))
        PT = (wall[0] + wall[2] - 2 * ub[0] - hb[3][0]) / 8
        ex = (cin - flat) / 4 + PT
        out.append((sw, dg, hb[3][0], -ex / PT))
    return out


if __name__ == "__main__" and sys.argv[1] == "band":
    for c in ((0.5, 4.0, 2.0, 0.001), (0.5, 4.0, 2.0, 0.0007), (0.5, 1.0, 2.0, 0.004), (0.5, 1.0, 2.0, 0.002)):
        o = h3band(*c)
        x = [v[3] for v in o]
        print(c, "h3b(a):", ", ".join(f"{v[2]:+.4e}" for v in o), "| X-1:", ", ".join(f"{v:+.3f}" for v in x), f"| range {max(x) - min(x):.3f}")

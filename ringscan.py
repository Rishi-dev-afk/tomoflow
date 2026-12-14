"""Step 1c: does the ring leftover of the next-order slip (hot.py) shrink with radius and ke?  Ring, ko = G = 2, B = 0, p = 0.
Raw kinetic rows (every grid) go to ringscan.csv; resumable.  Usage:
  python ringscan.py run [budget_s]   compute missing rows, stops itself after budget_s (default 200); rerun until DONE
  python ringscan.py table            analysis (procedure fixed in advance, below)
Procedure for the kinetic limit at one (a, ke):
  nr:  q(nr, 128) at nr = 200, 400, 800, Richardson at fixed order 1.5 and 2, middle of the two = limit, half-range = d_r
  nth: q(200, nth) at nth = 128, 192, 256, same two fixed orders -> d_th
  cross term: q(400,256) - [q(400,128) + q(200,256) - q(200,128)]   (0 if the two errors are separable); |cross| is added to the band
  K = q(200,128) + (limit_r - q(200,128)) + (limit_th - q(200,128));  band = d_r + d_th + |cross|  (linear sum, conservative)
Theory: old = ring.theory(a, ke)[0];  new = old + ke^1.5 hot.ring_response(a);  error = theory / K - 1."""
import csv, os, sys, time
import numpy as np
import extrap, hot, ring

AS = [0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0]
KES = [0.025, 0.0125, 0.00625, 0.003125, 0.0015625]
GRIDS = [(200, 128), (400, 128), (800, 128), (200, 192), (200, 256), (400, 256)]
FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ringscan.csv")


def rows():
    if not os.path.exists(FILE):
        return {}
    return {(float(r["a"]), float(r["ke"]), int(r["nr"]), int(r["nth"])): float(r["q"]) for r in csv.DictReader(open(FILE))}


def run(budget=200.0):
    t0 = time.time()
    R = rows()
    new = not os.path.exists(FILE)
    with open(FILE, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["a", "ke", "nr", "nth", "q"])
        for a in AS:
            for ke in KES:
                for nr, nth in GRIDS:
                    if (a, ke, nr, nth) in R:
                        continue
                    if time.time() - t0 > budget:
                        print("STOPPED (rerun)")
                        return
                    q = ring.kinetic(a, ke, nr=nr, nth=nth)
                    w.writerow([a, ke, nr, nth, repr(float(q))])
                    f.flush()
    print("DONE")


def limit(a, ke, R):
    q = lambda nr, nth: R[a, ke, nr, nth]
    out = []
    for n, v in (([200, 400, 800], [q(200, 128), q(400, 128), q(800, 128)]), ([128, 192, 256], [q(200, 128), q(200, 192), q(200, 256)])):
        lim, d = extrap.band([extrap.rich(n, v, p)[0] for p in (1.5, 2)])
        out.append((lim - v[0], d, extrap.rich(n, v)[1]))
    cross = q(400, 256) - (q(400, 128) + q(200, 256) - q(200, 128))
    return q(200, 128) + out[0][0] + out[1][0], out[0][1] + out[1][1] + abs(cross), out[0][2], out[1][2], cross


def table():
    R = rows()
    for a in AS:
        if not all((a, ke, nr, nth) in R for ke in KES for nr, nth in GRIDS):
            continue
        r1 = hot.ring_response(a)
        print(f"-- a = {a}   g3 current per ke^1.5 = {r1:+.5f}")
        prev = None
        for ke in KES:
            K, band, pr, pt, cross = limit(a, ke, R)
            old = ring.theory(a, ke)[0]
            e0, e1 = old / K - 1, (old + ke**1.5 * r1) / K - 1
            ex = "" if prev is None else f"  local exponent old {np.log2(abs(prev[0] / e0)):5.2f}  new {np.log2(abs(prev[1] / e1)):5.2f}"
            fo = lambda v: "  -  " if v is None else f"{v:5.2f}"
            Q0 = ring.theory(a, ke)[1]
            print(f"   ke={ke:<9.7g} K={K:.7f} band {band / K:.1e} (orders r {fo(pr)} th {fo(pt)}, cross {cross / K:+.1e})  "
                  f"err old/ke^1.5 {e0 / ke**1.5:+8.2f} (pred {-r1 / Q0:+.2f})  new/ke^1.5 {e1 / ke**1.5:+8.2f} +-{band / K / ke**1.5:.2f}  new/ke^2 {e1 / ke**2:+8.2f}{ex}", flush=True)
            prev = (e0, e1)


def term_responses(a, ko=2.0, G=2.0, n=80):
    """current per ke^1.5 (relative to the hydrodynamic Q0) from each of the six pieces of g3 separately, ring a < r < a + 1:
    T1 4 ko^-.5 C0 A | T2 4 ko^.5 C1 (-dn_w/2) | T3 4 ko^.5 C1 (2 kappa A) | T4 4 kappa ko^.5 I0 A | T5 4 kappa ko^1.5 I1 (2 kappa A) | T6 4 kappa ko^1.5 I1 (-dn_w/2)"""
    import constriction
    C0, C1, I0, I1 = hot.C0, hot.C1, hot.I0, hot.I1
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
    mom = np.array([0 if k % 2 else 2 / (1 - k**2) for k in range(n + 1)])
    wts = 0.5 * np.linalg.solve(np.polynomial.chebyshev.chebvander(z, n).T, mom)
    Q0 = wts @ u0
    names = ["T1", "T2", "T3", "T4", "T5", "T6"]
    out = {}
    for t in range(6):
        b = np.zeros(n + 1)
        for i, kappa, dn, tsign in ((0, -1 / (a + 1), -1, 1), (n, 1 / a, 1, -1)):
            A, dnw = w[i], dn * dw[i]
            pieces = [4 / np.sqrt(ko) * C0 * A, 4 * np.sqrt(ko) * C1 * (-0.5 * dnw), 4 * np.sqrt(ko) * C1 * 2 * kappa * A,
                      4 * kappa * np.sqrt(ko) * I0 * A, 4 * kappa * ko**1.5 * I1 * 2 * kappa * A, 4 * kappa * ko**1.5 * I1 * (-0.5 * dnw)]
            b[i] = tsign * pieces[t]
        out[names[t]] = (wts @ np.linalg.solve(L, b)) / Q0
    return out


def terms():
    """DIAGNOSTIC ONLY (nothing is adopted): the measured missing response -c15(a) (mean of the M1/M2 fits) is regressed on c0 + f * T_i(a), one
    piece i at a time (c0 = flat-channel leftover, free).  A clean f (0.5, 1, ...) with small chi2 would point at a coefficient; an unclean one does not."""
    R = rows()
    d, sg, T = [], [], []
    for a in AS:
        r1, Q0 = hot.ring_response(a), ring.theory(a, 0.01)[1]
        vals = []
        for tag_m, pw, sl in (("M1", (0, 0.5), slice(1, 4)), ("M2", (0, 0.5, 1), slice(0, 4))):
            y, s, x = [], [], []
            for ke in KES[:-1]:
                K, band = limit(a, ke, R)[:2]
                y.append(((ring.theory(a, ke)[0] + ke**1.5 * r1) / K - 1) / ke**1.5); s.append(max(band / K / ke**1.5, 1e-4)); x.append(ke)
            y, s, x = map(np.array, (y, s, x))
            A_ = np.array([x**p for p in pw]).T[sl] / s[sl, None]
            c = np.linalg.lstsq(A_, y[sl] / s[sl], rcond=None)[0]
            vals.append((c[0], np.sqrt(np.diag(np.linalg.inv(A_.T @ A_)))[0]))
        d.append(-0.5 * (vals[0][0] + vals[1][0]))
        sg.append(max(np.hypot(0.5 * (vals[0][1] + vals[1][1]), 0.5 * abs(vals[0][0] - vals[1][0])), 0.05))
        T.append(term_responses(a))
        tot = sum(T[-1].values())
        assert abs(tot * Q0 / r1 - 1) < 1e-9, (a, tot * Q0, r1)
    d, sg = np.array(d), np.array(sg)
    print("   a      missing response -c15   +-     " + "   ".join(f"{k:>8}" for k in T[0]))
    for a, di, si, Ti in zip(AS, d, sg, T):
        print(f"  {a:5.1f}   {di:+10.3f}   {si:6.3f}   " + "   ".join(f"{v:+8.3f}" for v in Ti.values()))
    cands = {k: np.array([t[k] for t in T]) for k in T[0]}
    cands["T4+T5+T6 (4 kappa J)"] = cands["T4"] + cands["T5"] + cands["T6"]
    cands["T3 (C1 2kappa A)"] = cands["T3"]
    cands["T3+T4+T5+T6 (all kappa)"] = cands["T3"] + cands["T4"] + cands["T5"] + cands["T6"]
    cands["T1+T2 (flat type)"] = cands["T1"] + cands["T2"]
    cands["T1+..+T6 (all g3)"] = sum(cands[k] for k in ("T1", "T2", "T3", "T4", "T5", "T6"))
    print("   single-piece regressions  missing = c0 + f * piece   (all 7 radii; and a <= 3 only)")
    for name, v in cands.items():
        line = f"   {name:28s}"
        for sl in (slice(0, 7), slice(0, 5)):
            A_ = np.array([np.ones(len(d)), v]).T[sl] / sg[sl, None]
            c = np.linalg.lstsq(A_, d[sl] / sg[sl], rcond=None)[0]
            cov = np.linalg.inv(A_.T @ A_)
            chi = np.sum((A_ @ c - d[sl] / sg[sl])**2)
            line += f"  c0 {c[0]:+7.3f}  f {c[1]:+7.3f} +-{np.sqrt(cov[1, 1]):.3f}  chi2 {chi:7.1f}/{len(d[sl]) - 2}  |"
        print(line)


def fit():
    """leftover coefficient c15 = lim_{ke->0} new/ke^1.5 per radius, from y(ke) = new/ke^1.5 (weights = kinetic band).  Two model forms, spread = model uncertainty:
    M1 = c15 + c2 sqrt(ke)           over ke = 0.0125, 0.00625, 0.003125   (3 points, 1 dof)
    M2 = c15 + c2 sqrt(ke) + c25 ke  over ke = 0.025 ... 0.003125         (4 points, 1 dof)
    Same for the OLD error: its limit should be -r1/Q0 (predicted)."""
    R = rows()
    print("   a     pred(old)   old: M1      M2        new c15: M1 +-stat   M2 +-stat   spread   | 4kJ share r1-r0 (per Q0)   c15(M1,M2 mean)/share")
    for a in AS:
        r1, r0, Q0 = hot.ring_response(a), hot.ring_response(a, curv=0.0), ring.theory(a, 0.01)[1]
        out = {}
        for tag in ("old", "new"):
            y, s, x = [], [], []
            for ke in KES[:-1]:
                K, band = limit(a, ke, R)[:2]
                old = ring.theory(a, ke)[0]
                e = (old + (ke**1.5 * r1 if tag == "new" else 0)) / K - 1
                y.append(e / ke**1.5); s.append(max(band / K / ke**1.5, 1e-4)); x.append(ke)
            y, s, x = map(np.array, (y, s, x))
            res = []
            for pw, sl in (((0, 0.5), slice(1, 4)), ((0, 0.5, 1), slice(0, 4))):
                A = np.array([x**p for p in pw]).T[sl] / s[sl, None]
                c = np.linalg.lstsq(A, y[sl] / s[sl], rcond=None)[0]
                res.append((c[0], np.sqrt(np.diag(np.linalg.inv(A.T @ A)))[0]))
            out[tag] = res
        c1, c2 = out["new"]
        share = (r1 - r0) / Q0
        mean = 0.5 * (c1[0] + c2[0])
        print(f"  {a:5.1f}  {-r1 / Q0:+8.2f}   {out['old'][0][0]:+8.2f} {out['old'][1][0]:+8.2f}     {c1[0]:+8.3f} +-{c1[1]:.3f}  {c2[0]:+8.3f} +-{c2[1]:.3f}  {abs(c1[0] - c2[0]):.3f}   | {share:+9.3f}   {mean / -share:+.3f}")


if __name__ == "__main__":
    if sys.argv[1] == "terms":
        terms()
    elif sys.argv[1] == "fit":
        fit()
    elif sys.argv[1] == "run":
        run(float(sys.argv[2]) if len(sys.argv) > 2 else 200.0)
    else:
        table()

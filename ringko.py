"""Step 1c, extension (2026-12-11): ko and G dependence of the ring g3 leftover.  Same fixed procedure as ringscan.py (limit(), same grids, same fits M1/M2),
only (ko, G) vary.  Raw kinetic rows -> ringko.csv; resumable.  Usage:
  python ringko.py run [budget_s]   (rerun until DONE)      python ringko.py table
Cases: a in (0.5, 1) x (ko, G) in (1,2) (4,2) (2,1) (2,4); (2,2) is in ringscan.csv.  ke = 0.025 ... 0.003125 (ke = 0.0015625 not used, as in ringscan).
Diagnostic only: nothing is adopted."""
import csv, os, sys, time
import numpy as np
import hot, ring, ringscan

CASES = [(0.5, 1.0, 2.0), (0.5, 4.0, 2.0), (0.5, 2.0, 1.0), (0.5, 2.0, 4.0), (1.0, 1.0, 2.0), (1.0, 4.0, 2.0), (1.0, 2.0, 1.0), (1.0, 2.0, 4.0),
         (0.5, 2.0, 0.5), (1.0, 2.0, 0.5), (0.5, 2.0, 0.35), (1.0, 2.0, 0.35)]   # last four (2026-12-12): small G, spreads T6/T5 from 0.28 to 0.96
KES = [0.025, 0.0125, 0.00625, 0.003125]
GRIDS = ringscan.GRIDS
FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ringko.csv")


def rows():
    if not os.path.exists(FILE):
        return {}
    return {(float(r["a"]), float(r["ko"]), float(r["G"]), float(r["ke"]), int(r["nr"]), int(r["nth"])): float(r["q"]) for r in csv.DictReader(open(FILE))}


def run(budget=200.0):
    t0 = time.time()
    R = rows()
    new = not os.path.exists(FILE)
    with open(FILE, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["a", "ko", "G", "ke", "nr", "nth", "q"])
        for a, ko, G in CASES:
            for ke in KES:
                for nr, nth in GRIDS:
                    if (a, ko, G, ke, nr, nth) in R:
                        continue
                    if time.time() - t0 > budget:
                        print("STOPPED (rerun)")
                        return
                    q = ring.kinetic(a, ke, ko=ko, G=G, nr=nr, nth=nth)
                    w.writerow([a, ko, G, ke, nr, nth, repr(float(q))])
                    f.flush()
    print("DONE")


def sub(R, a, ko, G):
    return {(a, ke, nr, nth): R[a, ko, G, ke, nr, nth] for ke in KES for nr, nth in GRIDS if (a, ko, G, ke, nr, nth) in R}


def leftover(a, ko, G, R):
    """ke -> 0 coefficient of (new error)/ke^1.5, fits M1 (3 lowest ke, c + d sqrt ke) and M2 (all 4, c + d sqrt ke + e ke), as in ringscan"""
    S = sub(R, a, ko, G)
    r1 = hot.ring_response(a, ko=ko, G=G)
    y, s = [], []
    for ke in KES:
        K, band = ringscan.limit(a, ke, S)[:2]
        old = ring.theory(a, ke, ko=ko, G=G)[0]
        y.append(((old + ke**1.5 * r1) / K - 1) / ke**1.5)
        s.append(max(band / K / ke**1.5, 1e-4))
    y, s, x = map(np.array, (y, s, KES))
    out = []
    for pw, sl in (((0, 0.5), slice(1, 4)), ((0, 0.5, 1), slice(0, 4))):
        A_ = np.array([x**p for p in pw]).T[sl] / s[sl, None]
        c = np.linalg.lstsq(A_, y[sl] / s[sl], rcond=None)[0]
        out.append((c[0], np.sqrt(np.diag(np.linalg.inv(A_.T @ A_)))[0]))
    return out, r1, y


def table():
    R = rows()
    print("   a   ko   G | g3 resp/ke^1.5 | leftover M1 / M2 (new err/ke^1.5, ke->0) | missing = -leftover | pieces of g3 (T1..T6, same units)")
    res = []
    for a, ko, G in CASES:
        if len(sub(R, a, ko, G)) < len(KES) * len(GRIDS):
            continue
        (m1, m2), r1, y = leftover(a, ko, G, R)
        T = ringscan.term_responses(a, ko=ko, G=G)
        miss = -0.5 * (m1[0] + m2[0])
        sig = np.hypot(0.5 * (m1[1] + m2[1]), 0.5 * abs(m1[0] - m2[0]))
        res.append((a, ko, G, miss, sig, T))
        kJ = T["T4"] + T["T5"] + T["T6"]
        tot = sum(T.values())
        print(f"  {a:4.1f} {ko:3.0f} {G:4.2f} | {r1:+.4f} | {m1[0]:+7.2f}+-{m1[1]:.2f} / {m2[0]:+7.2f}+-{m2[1]:.2f} | {miss:+7.3f}+-{sig:.3f} | "
              + " ".join(f"{k}{v:+.3f}" for k, v in T.items()) + f" | 4kJ {kJ:+.3f} all {tot:+.3f}  miss/4kJ {miss / kJ:+.3f}  miss/all {miss / tot:+.3f}")
    return res




def fit():
    """Pooled diagnostic (nothing adopted): missing response -leftover over ALL cases (7 radii at ko = G = 2 from ringscan.csv + the 8 cases here),
    regressed as missing = c0 + f * piece (c0 free, one for all) and missing = f * piece (no constant), one candidate piece at a time.
    Distinguishes the pieces by their different ko, G and a dependence (T3, T4 ~ ko^0.5; T5, T6 ~ ko^1.5; T1 ~ ko^-0.5)."""
    R = rows()
    R0 = {(a, 2.0, 2.0, ke, nr, nth): q for (a, ke, nr, nth), q in ringscan.rows().items() for a in [a]}
    pts = []
    for a in ringscan.AS:
        (m1, m2), r1, y = leftover(a, 2.0, 2.0, R0)
        pts.append((a, 2.0, 2.0, m1, m2))
    for a, ko, G in CASES:
        (m1, m2), r1, y = leftover(a, ko, G, R)
        pts.append((a, ko, G, m1, m2))
    miss, sg, T = [], [], []
    for a, ko, G, m1, m2 in pts:
        miss.append(-0.5 * (m1[0] + m2[0]))
        sg.append(max(np.hypot(0.5 * (m1[1] + m2[1]), 0.5 * abs(m1[0] - m2[0])), 0.05))
        T.append(ringscan.term_responses(a, ko=ko, G=G))
    miss, sg = np.array(miss), np.array(sg)
    c = {k: np.array([t[k] for t in T]) for k in T[0]}
    c["T5+T6 (ko^1.5 kappa)"] = c["T5"] + c["T6"]
    c["T4+T5+T6 (4 kappa J)"] = c["T4"] + c["T5"] + c["T6"]
    c["T3+T4"] = c["T3"] + c["T4"]
    c["all g3"] = sum(c[k] for k in ("T1", "T2", "T3", "T4", "T5", "T6"))
    print(f"   {len(miss)} points (7 radii at ko=G=2 + {len(CASES)} ko/G cases); missing range {miss.min():.2f} ... {miss.max():.2f}")
    for name in ("T5", "T6", "T5+T6 (ko^1.5 kappa)", "T4", "T3+T4", "T4+T5+T6 (4 kappa J)", "all g3"):
        v = c[name]
        line = f"   {name:24s}"
        for const in (False, True):
            A_ = np.array([v] + ([np.ones(len(v))] if const else [])).T / sg[:, None]
            co = np.linalg.lstsq(A_, miss / sg, rcond=None)[0]
            cov = np.linalg.inv(A_.T @ A_)
            chi = np.sum((A_ @ co - miss / sg)**2)
            line += f" | {'const' if const else 'no const'}: f {co[0]:+.3f}+-{np.sqrt(cov[0, 0]):.3f}" + (f" c0 {co[1]:+.3f}" if const else "") + f" chi2 {chi:6.1f}/{len(v) - len(co)}"
        print(line)
    print("   per point: a ko G | missing | missing/(T4+T5+T6) | missing/(T5+T6)")
    for (a, ko, G, *_), m, s, k4, k56 in zip(pts, miss, sg, c["T4+T5+T6 (4 kappa J)"], c["T5+T6 (ko^1.5 kappa)"]):
        print(f"   {a:5.1f} {ko:3.0f} {G:5.2f} | {m:+8.3f}+-{s:.3f} | {m / k4:+.3f} | {m / k56:+.3f}")



def wall_responses(a, ko, G, n=80):
    """per-wall current response (per ke^1.5, relative to Q0) of the kappa J block (T4+T5+T6) and of the rest of g3 (T1+T2+T3).
    Same coding as ringscan.term_responses: Chebyshev index 0 is the outer wall (r = a + 1, kappa = -1/(a + 1)), index n the inner wall (r = a, kappa = +1/a).
    Keys are (label, 'kJ' or 'rest')."""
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
    out = {}
    for i, kappa, dn, tsign, name in ((0, -1 / (a + 1), -1, 1, "kappa<0 (r=a... index 0)"), (n, 1 / a, 1, -1, "kappa>0 (index n)")):
        A, dnw = w[i], dn * dw[i]
        kj = 4 * kappa * np.sqrt(ko) * I0 * A + 4 * kappa * ko**1.5 * I1 * 2 * kappa * A + 4 * kappa * ko**1.5 * I1 * (-0.5 * dnw)
        rest = 4 / np.sqrt(ko) * C0 * A + 4 * np.sqrt(ko) * C1 * (-0.5 * dnw) + 4 * np.sqrt(ko) * C1 * 2 * kappa * A
        for lab, val in (("kJ", kj), ("rest", rest)):
            b = np.zeros(n + 1)
            b[i] = tsign * val
            out[(name, lab)] = (wts @ np.linalg.solve(L, b)) / Q0
    return out


def walls():
    """Diagnostic (nothing adopted): the 15 missing values regressed on the per-wall kJ responses, missing = f_a * kJ(index 0 wall) + f_b * kJ(index n wall) (+ c0 optional).
    Equal f_a = f_b would mean the missing part is a single fraction of the kJ block; different values would say it is odd in kappa."""
    R = rows()
    R0 = {(a, 2.0, 2.0, ke, nr, nth): q for (a, ke, nr, nth), q in ringscan.rows().items()}
    cases = [(a, 2.0, 2.0) for a in ringscan.AS] + CASES
    miss, sg, X = [], [], []
    for a, ko, G in cases:
        (m1, m2), _, _ = leftover(a, ko, G, R0 if (ko, G) == (2.0, 2.0) and (a, ko, G) not in CASES else R)
        miss.append(-0.5 * (m1[0] + m2[0]))
        sg.append(max(np.hypot(0.5 * (m1[1] + m2[1]), 0.5 * abs(m1[0] - m2[0])), 0.05))
        W = wall_responses(a, ko, G)
        k = [v for (nm, lab), v in W.items() if lab == "kJ"]
        X.append(k)
    miss, sg, X = np.array(miss), np.array(sg), np.array(X)
    print("   per-wall kJ responses (index 0 wall: kappa < 0; index n wall: kappa > 0), first 3 cases:", np.round(X[:3], 3).tolist())
    for const in (False, True):
        A_ = np.column_stack([X] + ([np.ones(len(miss))] if const else [])) / sg[:, None]
        co = np.linalg.lstsq(A_, miss / sg, rcond=None)[0]
        cov = np.linalg.inv(A_.T @ A_)
        chi = np.sum((A_ @ co - miss / sg)**2)
        print(f"   {'const' if const else 'no const'}: f_(kappa<0) {co[0]:+.3f}+-{np.sqrt(cov[0, 0]):.3f}  f_(kappa>0) {co[1]:+.3f}+-{np.sqrt(cov[1, 1]):.3f}" + (f"  c0 {co[2]:+.3f}" if const else "") + f"  chi2 {chi:.1f}/{len(miss) - len(co)}")
    s = X.sum(axis=1)
    A_ = np.column_stack([s, np.ones(len(miss))]) / sg[:, None]
    co = np.linalg.lstsq(A_, miss / sg, rcond=None)[0]
    print(f"   single f (both walls), const: f {co[0]:+.3f}  chi2 {np.sum((A_ @ co - miss / sg)**2):.1f}/{len(miss) - 2}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "run":
        run(float(sys.argv[2]) if len(sys.argv) > 2 else 200.0)
    elif len(sys.argv) > 1 and sys.argv[1] == "fit":
        fit()
    elif len(sys.argv) > 1 and sys.argv[1] == "walls":
        walls()
    else:
        table()

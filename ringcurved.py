"""Session 6, step (k) (PROJECT.md): does the curved layer (layer.py) change the ring current leftover of sessions 2-3?  DIAGNOSTIC ONLY, nothing adopted.
No new kinetic runs: K and bands from ringscan.csv / ringko.csv through ringscan.limit, same M1/M2 fits as ringko.leftover.
Theory change: on each wall the g3 block 4 kappa sqrt(ko) (I0 A + ko I1 B) -> (-eps(0)/2)/sqrt(ke) per ke^1.5, eps(0) from layer.solve at kd = kappa sqrt(ke ko).
New y(ke) = old y(ke) + Delta(ke)/K(ke), Delta = current response (same Chebyshev operator as hot.ring_response) to the wall values [curved - flat block].
Outer wall (kappa < 0): k = kd/(1 + kd chi) is singular at chi = 1/|kd|; the solve is cut at chi_c (variants below) and the result is compared across cutoffs.
Layer values are cached in ringcurved.csv (kd, chi_c, M, n -> J0, e0, J1, e1 per unit data; the file is data, regenerate with `run`).
usage: python ringcurved.py run [variant ...] [budget_s]  |  table  |  cutoff
variants: def (inner chi_c = 30, outer min(30, 0.5/|kd|)), f03, f07 (outer 0.3/|kd|, 0.7/|kd|), rw (both walls also cut at the ring width 1/delta)."""
import csv, os, sys, time
import numpy as np
import channel, constriction, hot, ring, ringscan, ringko, layer

FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ringcurved.csv")
M, NG = 100, 1200
I0, I1 = hot.I0, hot.I1


def chi_cut(variant, kd, delta, wall):
    L = 30.0
    f = {"def": 0.5, "f03": 0.3, "f07": 0.7, "rw": 0.5}[variant]
    if wall == "outer":
        L = min(L, f / abs(kd))
    if variant == "rw":
        L = min(L, 1.0 / delta)
    return L


def cache():
    if not os.path.exists(FILE):
        return {}
    return {(float(r["kd"]), float(r["Lc"]), int(r["M"]), int(r["n"])): tuple(float(r[k]) for k in ("J0", "e0", "J1", "e1")) for r in csv.DictReader(open(FILE))}


def key(kd, Lc, m=M, n=NG):
    return (float(f"{kd:.10g}"), float(f"{Lc:.10g}"), m, n)


def layer_vals(kd, Lc, C, m=M, n=NG, store=True):
    k = key(kd, Lc, m, n)
    if k in C:
        return C[k]
    f0, f1 = layer.flux(k[0], 0, L=k[1], M=m, n=n), layer.flux(k[0], 1, L=k[1], M=m, n=n)
    v = (f0[0], f0[1], f1[0], f1[1])
    C[k] = v
    if store:
        new = not os.path.exists(FILE)
        with open(FILE, "a", newline="") as f:
            w = csv.writer(f)
            if new:
                w.writerow(["kd", "Lc", "M", "n", "J0", "e0", "J1", "e1"])
            w.writerow([repr(k[0]), repr(k[1]), m, n] + [repr(float(x)) for x in v])
    return v


# ---- cases ----------------------------------------------------------------------------------------------------------------------------------
def cases():
    """(a, ko, G, source) : 7 radii at ko = G = 2 from ringscan.csv, 12 cases from ringko.csv"""
    return [(a, 2.0, 2.0) for a in ringscan.AS] + list(ringko.CASES)


def wall_data(a, ko, G):
    z, rc, u0, u2, chi, g1 = __import__("ringslip").basis(a, ko, G)
    return g1


def need(variants):
    """all (kd, Lc) pairs the variants need"""
    out = set()
    seen = set()
    for a, ko, G in cases():
        for ke in ringko.KES:
            if (a, ko, ke) in seen:
                continue
            seen.add((a, ko, ke))
            g1 = wall_data(a, ko, G)
            for wall in ("inner", "outer"):
                kappa = g1[wall][3]
                kd = kappa * np.sqrt(ke * ko)
                for v in variants:
                    out.add(key(kd, chi_cut(v, kd, np.sqrt(ke * ko), wall)))
    return sorted(out, key=lambda t: (abs(t[0]), t[1]))


def run(variants, budget=200.0):
    t0 = time.time()
    C = cache()
    todo = [k for k in need(variants) if k not in C]
    print(f"{len(todo)} layer solves to do")
    for k in todo:
        if time.time() - t0 > budget:
            print("STOPPED (rerun)")
            return
        layer_vals(k[0], k[1], C)
    print("DONE")


# ---- response operator ----------------------------------------------------------------------------------------------------------------------
_op = {}


def unit_resp(a, ko, G, n=80):
    """current response (absolute, as hot.ring_response) to a unit wall value b at Chebyshev index 0 (outer) and n (inner), tsign not included"""
    k = (a, G)
    if k not in _op:
        z, D = constriction.cheb(n)
        r = a + 0.5 * (z + 1)
        D = 2 * D
        L = 0.25 * (D @ D + np.diag(1 / r) @ D - np.diag(1 / r**2)) - np.eye(n + 1) / G**2
        L[[0, n]] = np.eye(n + 1)[[0, n]]
        mom = np.array([0 if q % 2 else 2 / (1 - q**2) for q in range(n + 1)])
        wts = 0.5 * np.linalg.solve(np.polynomial.chebyshev.chebvander(z, n).T, mom)
        res = {}
        for name, i in (("outer", 0), ("inner", n)):
            b = np.zeros(n + 1)
            b[i] = 1.0
            res[name] = wts @ np.linalg.solve(L, b)
        _op[k] = res
    return _op[k]


def wall_blocks(a, ko, G, ke, wall, variant, C, g1, m=M, n=NG):
    """per ke^1.5, per wall (tangent frame of that wall, before tsign): (flat block, curved block, kd, chi_c)"""
    i, s, dnw, kappa, tsign, g = g1[wall]
    B = 2 * kappa * s - 0.5 * dnw
    delta = np.sqrt(ke * ko)
    kd = kappa * delta
    Lc = chi_cut(variant, kd, delta, wall)
    J0, e0, J1, e1 = layer_vals(kd, Lc, C, m, n)
    flat = 4 * kappa * np.sqrt(ko) * (I0 * s + ko * I1 * B)
    curved = -0.5 * (s * e0 + ko * B * e1) / np.sqrt(ke)
    return flat, curved, kd, Lc, tsign


def delta_resp(a, ko, G, ke, variant, C, walls=("inner", "outer"), m=M, n=NG):
    g1 = wall_data(a, ko, G)
    U = unit_resp(a, ko, G)
    tot, info = 0.0, {}
    for wall in walls:
        flat, curved, kd, Lc, ts = wall_blocks(a, ko, G, ke, wall, variant, C, g1, m, n)
        tot += ts * (curved - flat) * U[wall]
        info[wall] = (flat, curved, kd, Lc)
    return tot, info


# ---- fits (same as ringko.leftover, generalised to a mask) --------------------------------------------------------------------------------------
def fit_pts(x, y, s, idx_sets):
    """returns [(c, sigma_c, dof)] for M1 (c + d sqrt ke) and M2 (c + d sqrt ke + e ke); idx_sets = (indices for M1, indices for M2); None if too few points"""
    out = []
    for pw, idx in zip(((0, 0.5), (0, 0.5, 1)), idx_sets):
        idx = list(idx)
        if len(idx) < len(pw):
            out.append(None)
            continue
        A_ = np.array([x[idx]**p for p in pw]).T / s[idx, None]
        c = np.linalg.lstsq(A_, y[idx] / s[idx], rcond=None)[0]
        out.append((c[0], np.sqrt(np.diag(np.linalg.inv(A_.T @ A_)))[0], len(idx) - len(pw)))
    return out


def combine(m1, m2):
    """missing = -leftover, sigma as in ringko.table: M1/M2 spread + fit error, floor 0.05; with one fit only: its fit error with the floor"""
    fits = [f for f in (m1, m2) if f is not None]
    if not fits:
        return None
    c = -np.mean([f[0] for f in fits])
    st = np.mean([f[1] for f in fits])
    sp = 0.5 * abs(fits[0][0] - fits[1][0]) if len(fits) == 2 else 0.0
    return c, max(np.hypot(st, sp), 0.05), len(fits)


def kinetic(a, ko, G, RR):
    """K, band, old theory, r1 per ke (ringko.KES); RR = dict of raw rows keyed (a, ko, G, ke, nr, nth)"""
    S = ringko.sub(RR, a, ko, G)
    r1 = hot.ring_response(a, ko=ko, G=G)
    K, band, old = [], [], []
    for ke in ringko.KES:
        k_, b_ = ringscan.limit(a, ke, S)[:2]
        K.append(k_); band.append(b_); old.append(ring.theory(a, ke, ko=ko, G=G)[0])
    return np.array(K), np.array(band), np.array(old), r1


def raw_rows():
    R = ringko.rows()
    R0 = {(a, 2.0, 2.0, ke, nr, nth): q for (a, ke, nr, nth), q in ringscan.rows().items()}
    return R0, R


def point_flags(a, ko, G, ke):
    g1 = wall_data(a, ko, G)
    delta = np.sqrt(ke * ko)
    kds = [abs(g1[w][3]) * delta for w in ("inner", "outer")]
    return max(kds) > 0.2, delta >= 0.156, max(kds)


def analyse(variant="def", walls=("inner", "outer"), mask_mode="all", C=None, m=M, n=NG, case_list=None):
    """returns list of per-case dicts: old/new missing (mean of M1, M2), sigma, block, flags.  mask_mode: 'all' or 'unflagged' (drop ke points flagged by A or B)"""
    C = cache() if C is None else C
    R0, R = raw_rows()
    out = []
    for a, ko, G in (case_list or cases()):
        RR = R0 if (ko, G) == (2.0, 2.0) and (a, ko, G) not in ringko.CASES else R
        K, band, old, r1 = kinetic(a, ko, G, RR)
        ke = np.array(ringko.KES)
        y0 = ((old + ke**1.5 * r1) / K - 1) / ke**1.5
        s = np.maximum(band / K / ke**1.5, 1e-4)
        dl = np.array([delta_resp(a, ko, G, k, variant, C, walls, m, n)[0] for k in ke])
        y1 = y0 + dl / K
        fl = [point_flags(a, ko, G, k) for k in ke]
        ok = np.array([not (f[0] or f[1]) for f in fl])
        i1, i2 = [1, 2, 3], [0, 1, 2, 3]
        if mask_mode == "unflagged":
            i1, i2 = [i for i in i1 if ok[i]], [i for i in i2 if ok[i]]
        row = {"case": (a, ko, G), "flags": fl, "ke": ke, "y0": y0, "y1": y1, "dl_rel": dl / K / ke**1.5, "s": s}
        for tag, y in (("old", y0), ("new", y1)):
            f1_, f2_ = fit_pts(ke, y, s, (i1, i2))
            row[tag] = (f1_, f2_, combine(f1_, f2_))
        T = ringscan.term_responses(a, ko=ko, G=G)
        row["block"] = T["T4"] + T["T5"] + T["T6"]
        out.append(row)
    return out


def pooled(rows, tag, const=True, keep=None):
    pts = [(r["case"], r[tag][2], r["block"]) for r in rows if r[tag][2] is not None and (keep is None or keep(r))]
    miss = np.array([p[1][0] for p in pts]); sg = np.array([p[1][1] for p in pts]); blk = np.array([p[2] for p in pts])
    A_ = np.array([blk] + ([np.ones(len(blk))] if const else [])).T / sg[:, None]
    co = np.linalg.lstsq(A_, miss / sg, rcond=None)[0]
    cov = np.linalg.inv(A_.T @ A_)
    chi = np.sum((A_ @ co - miss / sg)**2)
    return co[0], np.sqrt(cov[0, 0]), (co[1] if const else 0.0), chi, len(blk) - len(co), len(blk)


def show(rows, title):
    print(f"== {title}")
    print("   a    ko   G    | kd_in(ke=.025 .0125 .00625 .003125) flags(A/B) | missing old M1 / M2 -> new M1 / M2 | mean old -> new (sigma) | block | miss/block old -> new")
    for r in rows:
        a, ko, G = r["case"]
        g1 = wall_data(a, ko, G)
        kds = [g1["inner"][3] * np.sqrt(k * ko) for k in r["ke"]]
        fl = " ".join(("A" if f[0] else "-") + ("B" if f[1] else "-") for f in r["flags"])
        fo, fn = r["old"], r["new"]
        fmt = lambda f: "  n/a " if f is None else f"{-f[0]:+6.2f}"
        co, cn = fo[2], fn[2]
        sc = lambda c: "n/a" if c is None else f"{c[0]:+6.2f}(+-{c[1]:.2f})"
        rat = lambda c: "  n/a " if c is None else f"{c[0] / r['block']:+.3f}"
        print(f"  {a:4.1f} {ko:3.0f} {G:5.2f} | {' '.join(f'{k:.3f}' for k in kds)} [{fl}] | {fmt(fo[0])} /{fmt(fo[1])} -> {fmt(fn[0])} /{fmt(fn[1])} | {sc(co)} -> {sc(cn)} | {r['block']:+.3f} | {rat(co)} -> {rat(cn)}")


def pooled_report(rows, label, keep=None):
    for tag in ("old", "new"):
        for const in (True, False):
            f, sf, c0, chi, dof, npt = pooled(rows, tag, const, keep)
            print(f"   {label:32s} {tag}: {'const' if const else 'no const':8s} f {f:+.3f} +-{sf:.3f}" + (f" c0 {c0:+.3f}" if const else "          ") + f"  chi2 {chi:5.1f}/{dof}  ({npt} points)")


def table():
    C = cache()
    rows = analyse("def", C=C)
    show(rows, "variant def, both walls, all ke points")
    print("-- pooled f = missing / (4 kappa J block):  (old: ringko.py fit reproduces f = -0.256 +-0.012, chi2 2.7/17 with const)")
    pooled_report(rows, "all points, both walls")
    # per-ko ratio at a = 0.5 (ko = 1, 2, 4 at G = 2)
    for tag in ("old", "new"):
        v = {}
        for r in rows:
            if r["case"][0] == 0.5 and r["case"][2] == 2.0 and r["case"][1] in (1.0, 2.0, 4.0) and r[tag][2]:
                v[r["case"][1]] = (r[tag][2][0] / r["block"], r[tag][2][1] / abs(r["block"]))
        if len(v) == 3:
            q = v[4.0][0] / v[1.0][0]
            sq = q * np.hypot(v[4.0][1] / v[4.0][0], v[1.0][1] / v[1.0][0])
            print(f"   a = 0.5, G = 2 {tag}: missing/block ko = 1, 2, 4: " + ", ".join(f"{v[k][0]:+.3f}+-{v[k][1]:.3f}" for k in (1.0, 2.0, 4.0)) + f";  ratio ko4/ko1 = {q:.2f} +-{sq:.2f}")
    return rows


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "run":
        args = sys.argv[2:]
        bud = float(args[-1]) if args and args[-1].replace(".", "").isdigit() else 200.0
        vs = [x for x in args if x in ("def", "f03", "f07", "rw")] or ["def"]
        run(vs, bud)
    elif cmd == "extra":
        pass
    elif cmd == "table":
        table()


# ---- extra analysis (session 6) -----------------------------------------------------------------------------------------------------------------
def per_ke(rows):
    """model-free: m(ke) = -y(ke)/block at each ke, old and new (y = (new theory / K - 1)/ke^1.5); no fit, no extrapolation.  m(old, ke -> 0) is the quoted 'missing/block' of -0.25"""
    print("   m(ke) = -y/block (miss/block per point; sign as in the tables: negative = theory current below kinetic after g3)   flags A/B per ke in brackets")
    print("   a    ko   G     |  ke = .025   .0125   .00625  .003125  (old)   |  same, new  (+- from kinetic band) ")
    for r in rows:
        a, ko, G = r["case"]
        if a > 1.0:
            continue
        o = [-y / r["block"] for y in r["y0"]]
        n_ = [-y / r["block"] for y in r["y1"]]
        e = [s / abs(r["block"]) for s in r["s"]]
        fl = "".join(("A" if f[0] else "-") + ("B" if f[1] else "-") + " " for f in r["flags"])
        print(f"  {a:4.1f} {ko:3.0f} {G:5.2f} | " + " ".join(f"{v:+.3f}" for v in o) + " | " + " ".join(f"{v:+.3f}" for v in n_) + " | +-" + " ".join(f"{v:.3f}" for v in e) + f" | {fl}")


def extra():
    C = cache()
    base = analyse("def", C=C)
    per_ke(base)
    print("-- cutoff dependence of the outer wall (pooled f, a = 0.5 / 1 case values of mean missing, new); all points")
    for v in ("def", "f03", "f07", "rw"):
        rows = analyse(v, C=C)
        f, sf, c0, chi, dof, npt = pooled(rows, "new", True)
        sel = [r for r in rows if r["case"][0] == 0.5 and r["case"][2] == 2.0 and r["case"][1] in (1.0, 2.0, 4.0)]
        print(f"   variant {v:4s}: pooled new f {f:+.3f}+-{sf:.3f} c0 {c0:+.3f} chi2 {chi:.1f}/{dof} | a=0.5 ko=1,2,4 missing new " + ", ".join(f"{r['new'][2][0]:+.2f}" for r in sel))
    print("   outer-wall contribution to the current correction Delta/K (all cases, per ke^1.5) for the variants: max over points of |Delta_outer| / |Delta_inner|, and spread between variants")
    worst = 0.0
    for a, ko, G in cases():
        for ke in ringko.KES:
            res = {}
            for v in ("def", "f03", "f07", "rw"):
                res[v] = delta_resp(a, ko, G, ke, v, C, ("outer",))[0]
            inn = delta_resp(a, ko, G, ke, "def", C, ("inner",))[0]
            sp = max(res.values()) - min(res.values())
            worst = max(worst, abs(sp / inn))
    print(f"   largest spread between the four outer-wall cutoff variants, relative to the inner-wall Delta: {worst:.2e}")
    print("-- inner-wall-only version (outer wall keeps the flat block)")
    ri = analyse("def", walls=("inner",), C=C)
    show(ri, "inner wall only, all points")
    pooled_report(ri, "inner only, all points")
    print("-- fits without flagged points (A: |kd| > 0.2, B: 2*3.2*delta >= 1)  [exact 2/3-parameter fits are labelled by 0 dof in the sigma column: not constrained]")
    ru = analyse("def", mask_mode="unflagged", C=C)
    for r in ru:
        a, ko, G = r["case"]
        if a <= 1.0:
            o, n_ = r["old"][2], r["new"][2]
            fm = lambda c: "no fit" if c is None else f"{c[0]:+6.2f} (+-{c[1]:.2f}, {c[2]} fit(s))"
            nun = sum(1 for f in r["flags"] if not (f[0] or f[1]))
            print(f"   {a:4.1f} {ko:3.0f} {G:5.2f}: unflagged ke points {nun}: old {fm(o)} -> new {fm(n_)}")
    pooled_report(ru, "unflagged points only")
    low = lambda r: not (r["flags"][3][0] or r["flags"][3][1])
    print("-- pooled over cases whose lowest ke (0.003125) is unflagged (all their points used)")
    pooled_report(base, "cases with lowest ke unflagged", keep=low)
    print("   cases kept:", [r["case"] for r in base if low(r)])
    return base


if __name__ == "__main__" and sys.argv[1] == "extra":
    extra()


def a_scaling():
    """missing * a for the 7 radii (ko = G = 2), old and new (all points and unflagged-only); chi2 against a constant"""
    C = cache()
    for label, mm in (("all points", "all"), ("unflagged points", "unflagged")):
        rows = [r for r in analyse("def", mask_mode=mm, C=C) if r["case"][1] == 2.0 and r["case"][2] == 2.0]
        for tag in ("old", "new"):
            v = [(r["case"][0], r[tag][2]) for r in rows if r[tag][2] is not None]
            x = np.array([a * c[0] for a, c in v]); s = np.array([a * c[1] for a, c in v])
            w = 1 / s**2
            m = np.sum(w * x) / np.sum(w)
            print(f"   {label:17s} {tag}: missing*a = " + ", ".join(f"a={a:g}: {a * c[0]:.2f}+-{a * c[1]:.2f}" for a, c in v) + f"  | weighted mean {m:.2f}+-{1 / np.sqrt(np.sum(w)):.2f}, chi2 {np.sum(w * (x - m)**2):.1f}/{len(x) - 1}")


if __name__ == "__main__" and sys.argv[1] == "scaling":
    a_scaling()

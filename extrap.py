"""Grid-extrapolated kinetic current and the theory error, with an uncertainty band. Reads lowke.csv (full solves; ny full = 2 ny_half - 1)
and lowke2.csv (solve_sym2 rows). Same nodes and stencils in both, so rows are interchangeable (checked: 0.1706431 from both).
Procedure, fixed in advance (the same for every a, ke, so the sequence in ke is comparable):
 1. x: at the base ny (the one with the most nx values, at least 3; ties: largest nx), the three largest nx are extrapolated three ways: fixed order 2,
    fixed order 3, and free order (3-point; used only if 1.5 <= p <= 5). Q_x = middle of the extreme results, half-range = dx.
 2. y: at the largest nx that has >= 3 ny values (or 2), the ny correction to infinity from fixed order 2 and 3 (and free order if usable);
    correction = middle, half-range = dy. Applied additively.
 3. nth: rows with nth = 64 and 32 at the same nx, ny give r = Q64/Q32 - 1; correction relative r * (1 ... 4/3) (second order to nth -> inf);
    middle applied, half-range = dn. If none for that (a, ke) the value from the nearest ke at the same a is used and flagged.
Total uncertainty = dx + dy + dn (linear sum, deliberately conservative). Error = theory(disp) / Q - 1."""
import csv, collections, sys
import numpy as np
from scipy.optimize import brentq


def load():
    R = {}
    for path, full in (("lowke.csv", True), ("lowke2.csv", False)):
        try:
            for r in csv.DictReader(open(path)):
                if full:
                    key = (float(r["a"]), float(r["ke"]), 2.0, 2.0, int(r["nx"]), (int(r["ny"]) + 1) // 2, int(r["nth"]))
                else:
                    key = (float(r["a"]), float(r["ke"]), float(r["ko"]), float(r["G"]), int(r["nx"]), int(r["ny_half"]), int(r["nth"]))
                R[key] = (float(r["kinetic"]), float(r["disp"]), float(r["bulk"]))
        except FileNotFoundError:
            pass
    return R


def rich(n, q, p=None):
    """limit of q (values at sizes n, ascending, last three used) for fixed order p or free order; returns (limit, p)"""
    n, q = np.array(n[-3:], float), np.array(q[-3:], float)
    if p is None:
        f = lambda pp: (q[0] - q[1]) / (q[1] - q[2]) - (n[0]**-pp - n[1]**-pp) / (n[1]**-pp - n[2]**-pp)
        try:
            p = brentq(f, 0.2, 8)
        except ValueError:
            return None, None
        if not 1.5 <= p <= 5:
            return None, p
    C = (q[2] - q[1]) / (n[2]**-p - n[1]**-p)
    return q[2] - C * n[2]**-p, p


def band(vals):
    v = [x for x in vals if x is not None]
    return 0.5 * (min(v) + max(v)), 0.5 * (max(v) - min(v))


def analyse(R, a, ke, ko=2.0, G=2.0, nth_rel=None):
    rows = {k[4:]: v for k, v in R.items() if k[:4] == (a, ke, ko, G)}
    disp = next(iter(rows.values()))[1]
    q32 = {(nx, ny): v[0] for (nx, ny, nth), v in rows.items() if nth == 32}
    bases = collections.Counter(ny for nx, ny in q32)
    nyb = max((ny for ny, c in bases.items() if c >= 3), key=lambda ny: (bases[ny], max(nx for nx, n2 in q32 if n2 == ny)), default=None)
    if nyb is None:
        return None
    nxs = sorted(nx for nx, ny in q32 if ny == nyb)
    qx = [q32[(nx, nyb)] for nx in nxs]
    lim = [rich(nxs, qx, 2)[0], rich(nxs, qx, 3)[0], rich(nxs, qx)[0]]
    Qx, dx = band(lim)
    ycands = collections.defaultdict(list)
    for (nx, ny) in q32:
        ycands[nx].append(ny)
    nxy = max((nx for nx, l in ycands.items() if len(l) >= 3), default=None) or max((nx for nx, l in ycands.items() if len(l) >= 2))
    nys = sorted(ycands[nxy])
    qy = [q32[(nxy, ny)] for ny in nys]
    if len(nys) >= 3:
        cs = [rich(nys, qy, 2)[0], rich(nys, qy, 3)[0], rich(nys, qy)[0]]
    else:
        n0, n1 = nys[-2:]
        q0, q1 = qy[-2:]
        cs = [q1 + (q1 - q0) * n1**-p / (n0**-p - n1**-p) for p in (2, 3)]
    cs = [None if c is None else c - qy[-1] for c in cs]
    cy, dy = band(cs)
    cy_total = cy + qy[-1] - q32[(nxy, nyb)]      # correction from the base ny to infinity, measured at nxy
    dy_total = dy
    # nth
    rel = []
    for (nx, ny, nth), v in rows.items():
        if nth == 64 and (nx, ny, 32) in rows:
            rel.append(v[0] / rows[(nx, ny, 32)][0] - 1)
    flag = ""
    if rel:
        r = np.mean(rel)
    elif nth_rel is not None:
        r, flag = nth_rel, " (nth correction borrowed)"
    else:
        r, flag = 0.0, " (NO nth correction)"
    cn, dn = r * (7 / 6), abs(r) / 6                       # middle 7/6 r, range 1 ... 4/3 r
    Q = Qx + cy_total + cn * Qx
    dtot = dx + dy_total + dn * Qx
    err = disp / Q - 1
    return dict(a=a, ke=ke, ko=ko, G=G, nyb=nyb, nxs=nxs, Qx=Qx, dx=dx, nxy=nxy, nys=nys, cy=cy_total, dy=dy_total, nth_rel=r, nth_flag=flag,
                Q=Q, dQ=dtot, disp=disp, err=err, derr=dtot / Q * (1 + err), ratio=err / ke, dratio=dtot / Q * (1 + err) / ke)


if __name__ == "__main__":
    R = load()
    todo = sorted({k[:4] for k in R})
    borrow = {}
    for k in todo:
        try:
            r = analyse(R, *k)
        except Exception as e:
            print(k, "cannot analyse:", e)
            continue
        if r is None:
            continue
        print(f"a={r['a']} ke={r['ke']:.7g} ko={r['ko']} G={r['G']} | nx {r['nxs'][-3:]}@ny{r['nyb']}: Qx {r['Qx']:.7f}+-{r['dx']:.1e} | ny {r['nys']}@nx{r['nxy']}: "
              f"corr {r['cy']:+.2e}+-{r['dy']:.1e} | nth {r['nth_rel']:+.1e}{r['nth_flag']} | Q {r['Q']:.7f}+-{r['dQ']:.1e} | theory {r['disp']:.7f} | "
              f"error {100 * r['err']:+.4f}+-{100 * r['derr']:.4f}% error/ke {r['ratio']:.2f}+-{r['dratio']:.2f}")

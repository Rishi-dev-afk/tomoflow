"""Geometry dependence of the constriction leftover on the excess over the flat baseline (task 1d). Resumable: `python geomfit.py` until DONE,
then `python geomfit.py fit`. The 13 necklaw geometries, ko = G = 2, ke = 0.0125, 0.00625, 0.003125, kinetic by solve_sym2 with one ladder:
nx per unit length 16, 24, 32 at ny_half = 129; ny_half 129, 193, 257 at the largest nx; nth 32 -> 64 at the smallest nx. Extrapolation = extrap.analyse.
Flat baselines: a = 0 at widths W (ke/W, ko/W, G/W), same ny ladder and nth step. Writes geom.csv, geomflat.csv."""
import csv, os, sys, time
import numpy as np
import constriction, kinetic2d, extrap

CASES = [(2.0, a) for a in (0.15, 0.025, 0.05, 0.1, 0.2)] + [(4.0, a) for a in (0.05, 0.1, 0.15, 0.2, 0.25)] + [(1.0, a) for a in (0.0125, 0.025, 0.05)]
KES = (0.00625, 0.0125, 0.003125)
WIDTHS = sorted({round(1 - 2 * a, 4) for _, a in CASES} | {1.0})


def grids(L):
    n = [int(round(p * L)) for p in (16, 24, 32)]
    return [(n[0], 129, 32), (n[1], 129, 32), (n[2], 129, 32), (n[2], 193, 32), (n[2], 257, 32), (n[0], 129, 64)]


def read(path):
    return list(csv.DictReader(open(path))) if os.path.exists(path) else []


def append(path, row):
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.DictWriter(f, row.keys())
        if new:
            w.writeheader()
        w.writerow(row)


def run():
    start = time.time()
    done = {(float(r["L"]), float(r["a"]), float(r["ke"]), int(r["nx"]), int(r["ny"]), int(r["nth"])) for r in read("geom.csv")}
    fdone = {(float(r["W"]), float(r["ke"]), int(r["ny"]), int(r["nth"])) for r in read("geomflat.csv")}

    def over():
        if time.time() - start > 230:
            print(f"partial: {len(done)} geometry rows, {len(fdone)} flat rows"); sys.exit()

    for ke in KES:
        for W in WIDTHS:
            for ny, nth in ((129, 32), (193, 32), (257, 32), (129, 64)):
                if (W, ke, ny, nth) in fdone:
                    continue
                over()
                r = kinetic2d.solve_sym2(0.0, ke=ke / W, ko=2 / W, G=2 / W, nx=8, ny=ny, nth=nth)
                assert r["info"] == 0
                th = constriction.solve(a=0.0, ke=ke / W, ko=2 / W, G=2 / W, nx=8, ny=48)["Qdisp"]
                append("geomflat.csv", dict(W=W, ke=ke, ny=ny, nth=nth, kinetic=f"{r['Qmean']:.9g}", theory=f"{th:.9g}"))
                fdone.add((W, ke, ny, nth))
        for L, a in CASES:
            th = None
            for nx, ny, nth in grids(L):
                if (L, a, ke, nx, ny, nth) in done:
                    continue
                over()
                if th is None:
                    t1 = constriction.solve(a=a, L=L, ke=ke, nx=32, ny=32)["Qdisp"]
                    th = constriction.solve(a=a, L=L, ke=ke, nx=48, ny=40)["Qdisp"]
                    tdiff = th / t1 - 1
                r = kinetic2d.solve_sym2(a, ke=ke, L=L, nx=nx, ny=ny, nth=nth)
                assert r["info"] == 0
                append("geom.csv", dict(L=L, a=a, ke=ke, nx=nx, ny=ny, nth=nth, kinetic=f"{r['Qmean']:.9g}", theory=f"{th:.9g}", theory_grid=f"{tdiff:.1e}"))
                done.add((L, a, ke, nx, ny, nth))
    print("DONE")


def flat_error(W, ke):
    R = {(int(r["ny"]), int(r["nth"])): (float(r["kinetic"]), float(r["theory"])) for r in read("geomflat.csv")
         if float(r["W"]) == W and float(r["ke"]) == ke}
    q = [R[(n, 32)][0] for n in (129, 193, 257)]
    lim = [extrap.rich([129, 193, 257], q, p)[0] for p in (2, 3)]
    Q, d = extrap.band(lim)
    rel = R[(129, 64)][0] / R[(129, 32)][0] - 1
    Q *= 1 + 7 / 6 * rel
    return R[(129, 32)][1] / Q - 1, d / Q + abs(rel) / 6


def points():
    rows = read("geom.csv")
    out = []
    for L, a, ke in sorted({(float(r["L"]), float(r["a"]), float(r["ke"])) for r in rows}):
        R = {(a, ke, 2.0, 2.0, int(r["nx"]), int(r["ny"]), int(r["nth"])): (float(r["kinetic"]), float(r["theory"]), 0.0)
             for r in rows if (float(r["L"]), float(r["a"]), float(r["ke"])) == (L, a, ke)}
        if len(R) < 6:
            continue
        g = extrap.analyse(R, a, ke)
        W = round(1 - 2 * a, 4)
        ef, df = flat_error(W, ke)
        # alternative baseline: local flat channels in series (hydrodynamic weights 1/Q(width))
        x = np.arange(400) / 400
        w = 1 - a * (1 - np.cos(2 * np.pi * x)) * 1.0
        ws = np.array(WIDTHS)
        es = np.array([flat_error(v, ke)[0] for v in ws])
        el = np.interp(w, ws, es)
        wt = 1 / (4 * (w - 2 * np.tanh(w / 2)))
        eloc = np.sum(wt * el) / np.sum(wt)
        k = 2 * np.pi / L
        out.append(dict(L=L, a=a, ke=ke, kappa=a * k**2 / 2, slope=a * k / 2, W=W, k=k, err=g["err"] / ke, derr=g["derr"] / ke,
                        flat=ef / ke, dflat=df / ke, ex=(g["err"] - ef) / ke, exloc=(g["err"] - eloc) / ke))
    return out


def lsq(X, y):
    c = np.linalg.lstsq(X / y[:, None], np.ones_like(y), rcond=None)[0]      # relative residuals
    return c, np.sqrt(np.mean((X @ c / y - 1)**2))


def fit():
    P = points()
    print("L     a      ke       kappa  slope  err/ke   +-     flat/ke  excess/ke  excess_local/ke")
    for p in P:
        print(f"{p['L']:<4} {p['a']:<7}{p['ke']:<9.6g}{p['kappa']:6.3f} {p['slope']:6.3f} {p['err']:7.3f} {p['derr']:.3f} {p['flat']:7.3f} {p['ex']:9.3f} {p['exloc']:9.3f}")
    for key in ("ex", "exloc"):
        for ke in KES:
            Q = [p for p in P if p["ke"] == ke]
            if len(Q) < 13:
                continue
            y, kap, sl, a, k, W = (np.array([p[n] for p in Q]) for n in (key, "kappa", "slope", "a", "k", "W"))
            print(f"-- baseline {'neck width' if key == 'ex' else 'local series'}, ke={ke}, {len(Q)} geometries, min excess {y.min():.4f}")
            if y.min() <= 0:
                print("   non-positive excess: relative-residual fits skipped"); continue
            for name, X in (("kappa", [kap]), ("slope^2", [sl**2]), ("kappa, slope^2", [kap, sl**2]), ("slope^2, slope^4", [sl**2, sl**4]),
                            ("kappa^2, slope^2", [kap**2, sl**2])):
                c, rms = lsq(np.array(X).T, y)
                print(f"   linear [{name:18s}] rms rel {rms:.3f}  coeffs {np.array2string(c, precision=3)}")
            for name, X, lab in (("a^p k^q", [a, k], "p q"), ("a^p k^q W^r", [a, k, W], "p q r")):
                A = np.c_[np.ones(len(y)), np.log(np.array(X)).T]
                c = np.linalg.lstsq(A, np.log(y), rcond=None)[0]
                rms = np.sqrt(np.mean((np.exp(A @ c) / y - 1)**2))
                print(f"   power  [{name:18s}] rms rel {rms:.3f}  C {np.exp(c[0]):.3g}  {lab} = {np.array2string(c[1:], precision=2)}")


if __name__ == "__main__":
    fit() if "fit" in sys.argv else run()

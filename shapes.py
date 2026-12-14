"""General wall shapes (session 7, step 1): walls y = +-h(x), width 1 at the widest section, period L, B = 0, p = 0.
Every factory returns shape(x) -> (h, h', h'') with analytic derivatives, the convention of constriction.solve; the kinetic
solvers (kinetic2d.solve, solve_sym, solve_sym2) take the same callable through shape=.
  cos   : the original neck, s = (1 - cos kx)/2, h = 1/2 - a s
  sq    : h = 1/2 - a s^2, even in x, sharper neck and flatter outside than cos (same depth a)
  warp  : h = 1/2 - a (1 - cos t)/2, t = kx + b (1 - cos kx), |b| < 1: NOT even in x (slow rise, fast fall); depth a at t = pi
Commands: python shapes.py check        (derivatives vs finite differences, seconds)
          python shapes.py consistency  (kinetic solvers against each other on the same nodes, about 1 min)
          python shapes.py scan [shape ...]   (theory vs kinetic table, resumable, shapescan.csv)"""
import csv
import pathlib
import sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent


def make(name, a, L=2.0, b=0.6):
    k = 2 * np.pi / L
    if name == "cos":
        def f(x):
            return (0.5 - 0.5 * a * (1 - np.cos(k * x)), -0.5 * a * k * np.sin(k * x), -0.5 * a * k**2 * np.cos(k * x))
    elif name == "sq":
        def f(x):
            s, s1, s2 = 0.5 * (1 - np.cos(k * x)), 0.5 * k * np.sin(k * x), 0.5 * k**2 * np.cos(k * x)
            return 0.5 - a * s**2, -a * 2 * s * s1, -a * (2 * s1**2 + 2 * s * s2)
    elif name == "warp":
        def f(x):
            t = k * x + b * (1 - np.cos(k * x))
            t1 = k * (1 + b * np.sin(k * x))
            t2 = k**2 * b * np.cos(k * x)
            g, g1 = 0.5 * (1 - np.cos(t)), 0.5 * np.sin(t) * t1
            g2 = 0.5 * np.cos(t) * t1**2 + 0.5 * np.sin(t) * t2
            return 0.5 - a * g, -a * g1, -a * g2
    else:
        raise ValueError(name)
    return f


def check():
    for name in ("cos", "sq", "warp"):
        for L in (2.0, 3.0):
            f = make(name, 0.15, L)
            x = np.linspace(0, L, 801)[1:-1]
            e = 1e-5
            h, h1, h2 = f(x)
            d1 = (f(x + e)[0] - f(x - e)[0]) / (2 * e)
            d2 = (f(x + e)[1] - f(x - e)[1]) / (2 * e)
            per = abs(f(np.array([0.0]))[0] - f(np.array([L]))[0])[0]
            print(f"{name:5s} L = {L}: h in [{h.min():.4f}, {h.max():.4f}], |h' - fd| {np.abs(h1 - d1).max():.1e}, "
                  f"|h'' - fd| {np.abs(h2 - d2).max():.1e}, periodic jump {per:.1e}")
    f = make("warp", 0.15)
    x = np.linspace(0, 2, 9)
    print("warp even in x?  max |h(L-x) - h(x)| =", np.abs(f(2 - x)[0] - f(x)[0]).max())


def consistency():
    import kinetic2d
    kw = dict(ke=0.0125, nx=32, nth=32)
    worst = 0
    for name in ("cos", "sq", "warp"):
        f = make(name, 0.15)
        full = kinetic2d.solve(0, ny=65, shape=f, **kw)
        half = kinetic2d.solve_sym(0, ny=33, shape=f, **kw)
        d1 = np.abs(half["Q"] / full["Q"] - 1).max()
        line = f"{name:5s} solve vs solve_sym: max |dQ/Q| = {d1:.1e}  (Q mean {full['Q'].mean():.6f})"
        if name != "warp":
            q = kinetic2d.solve_sym2(0, ny=33, shape=f, **kw)
            d2 = abs(q["Qmean"] / full["Q"].mean() - 1)
            line += f";  solve_sym2 vs solve (mean) = {d2:.1e}"
            worst = max(worst, d2)
        else:
            try:
                kinetic2d.solve_sym2(0, ny=33, shape=f, **kw)
                line += ";  solve_sym2 did NOT refuse the non-even shape (BUG)"
                worst = 1
            except ValueError:
                line += ";  solve_sym2 refuses it (as designed)"
        worst = max(worst, d1)
        print(line, flush=True)
    # translation: shifting the shape by whole nodes must roll Q (x-dependence enters only through shape)
    f = make("warp", 0.15)
    nx = 32
    sh = 5
    g = lambda x: f(x - sh * 2.0 / nx)
    A = kinetic2d.solve_sym(0, ny=33, shape=f, **kw)["Q"]
    B = kinetic2d.solve_sym(0, ny=33, shape=g, **kw)["Q"]
    d = np.abs(np.roll(A, sh) / B - 1).max()
    print(f"warp translated by {sh} nodes: max |roll(Q) / Q' - 1| = {d:.1e}")
    # reciprocity: mirroring the channel in x (h(x) -> h(L - x)) must leave the total current unchanged (B = 0)
    L = 2.0
    mir = lambda x: (lambda h, h1, h2: (h, -h1, h2))(*f(L - x))
    Qm = kinetic2d.solve_sym(0, ny=33, shape=mir, **kw)
    d3 = abs(Qm["Q"].mean() / A.mean() - 1)
    import constriction
    t1 = constriction.solve(L=L, ke=0.0125, nx=32, ny=32, shape=f)["Qdisp"]
    t2 = constriction.solve(L=L, ke=0.0125, nx=32, ny=32, shape=mir)["Qdisp"]
    print(f"warp mirrored in x: kinetic mean current ratio - 1 = {d3:.1e}; theory (Qdisp) ratio - 1 = {abs(t2 / t1 - 1):.1e}")
    # the density gauge must not matter where the problem is consistent (even shape)
    fs = make("sq", 0.15)
    q1 = kinetic2d.solve_sym(0, ny=33, shape=fs, gauge=True, **kw)["Q"].mean()
    q0 = kinetic2d.solve_sym(0, ny=33, shape=fs, gauge=False, **kw)["Q"].mean()
    d4 = abs(q1 / q0 - 1)
    print(f"sq (solve_sym): gauge on / off, mean current ratio - 1 = {d4:.1e}")
    return max(worst, d, d3, d4)


FIELDS = ["shape", "a", "L", "ke", "ko", "G", "nx", "ny_half", "nth", "Q_kin", "Q_bulk", "Q_disp", "Q_hydro"]


def scan(names=("cos", "sq", "warp"), a=0.15, L=2.0, kes=(0.0125, 0.00625, 0.003125), ko=2.0, G=2.0, budget=240):
    """Theory (constriction.solve, nx = ny = 32) against the kinetic current on a fixed grid ladder; rows are appended to
    shapescan.csv and skipped when present. Grids: (nx, ny_half, nth) = (48, 129, 32), (96, 129, 32), (96, 193, 32), (48, 129, 64)."""
    import kinetic2d
    import constriction
    path = HERE / "shapescan.csv"
    rows = list(csv.DictReader(open(path))) if path.exists() else []
    have = {(r["shape"], r["a"], r["L"], r["ke"], r["ko"], r["G"], r["nx"], r["ny_half"], r["nth"]) for r in rows}
    grids = ((48, 129, 32), (96, 129, 32), (96, 193, 32), (48, 129, 64))
    import time
    t0 = time.time()
    new = not path.exists()
    with open(path, "a", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS)
        if new:
            w.writeheader()
        for name in names:
            f = make(name, a, L)
            for ke in kes:
                th = constriction.solve(L=L, ke=ke, ko=ko, G=G, nx=32, ny=32, shape=f)
                for nx, ny, nth in grids:
                    key = (name, str(a), str(L), str(ke), str(ko), str(G), str(nx), str(ny), str(nth))
                    if key in have:
                        continue
                    if time.time() - t0 > budget:
                        print("budget used; rerun to continue")
                        return
                    if name == "warp":
                        r = kinetic2d.solve_sym(0, ke=ke, ko=ko, G=G, L=L, nx=nx, ny=ny, nth=nth, shape=f)
                        Qk = r["Q"].mean()
                    else:
                        r = kinetic2d.solve_sym2(0, ke=ke, ko=ko, G=G, L=L, nx=nx, ny=ny, nth=nth, shape=f)
                        Qk = r["Qmean"]
                    assert r["info"] == 0, "GMRES not converged"
                    w.writerow(dict(shape=name, a=a, L=L, ke=ke, ko=ko, G=G, nx=nx, ny_half=ny, nth=nth, Q_kin=repr(float(Qk)),
                                    Q_bulk=repr(float(th["Q"])), Q_disp=repr(float(th["Qdisp"])), Q_hydro=repr(float(th["Q0"]))))
                    fh.flush()
                    print(name, ke, nx, ny, nth, f"{Qk:.7f}", f"theory {th['Qdisp']:.7f}", flush=True)


def table():
    rows = list(csv.DictReader(open(HERE / "shapescan.csv")))
    out = {}
    for r in rows:
        out.setdefault((r["shape"], float(r["ke"])), {})[(int(r["nx"]), int(r["ny_half"]), int(r["nth"]))] = r
    print("error = Q_disp / Q_kin - 1 (percent). base = grid (96,129,32); band = |nx 48->96| + |ny 129->193| + |nth 32->64| (assumed second-order, so a bound on the change, not an extrapolation)")
    print("shape   ke        error(base)   band     error/ke   bulk-only err")
    for (name, ke), g in sorted(out.items()):
        need = [(48, 129, 32), (96, 129, 32), (96, 193, 32), (48, 129, 64)]
        if not all(k in g for k in need):
            continue
        q = {k: float(v["Q_kin"]) for k, v in g.items()}
        t = float(g[(96, 129, 32)]["Q_disp"])
        tb = float(g[(96, 129, 32)]["Q_bulk"])
        base = q[(96, 129, 32)]
        band = abs(q[(96, 129, 32)] / q[(48, 129, 32)] - 1) + abs(q[(96, 193, 32)] / base - 1) + abs(q[(48, 129, 64)] / q[(48, 129, 32)] - 1)
        e = t / base - 1
        print(f"{name:6s} {ke:9.6f} {100 * e:+10.4f}  {100 * band:7.4f}  {e / ke:9.3f}  {100 * (tb / base - 1):+9.4f}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        check()
    elif cmd == "consistency":
        print("worst:", consistency())
    elif cmd == "scan":
        scan(tuple(sys.argv[2:]) or ("cos", "sq", "warp"))
        table()
    elif cmd == "table":
        table()

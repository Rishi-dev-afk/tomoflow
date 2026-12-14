"""Direct kinetic solve of the constriction WITH a magnetic field (session 7, step 2). Same discretisation as kinetic2d.solve (p = 0: even rate 1/ke,
odd rate 1/ko, m = 1 conserved) plus the Lorentz term +(1/rc) d h/d theta (second-order upwind in theta), full diffuse walls, full domain (the field breaks the
y and x mirror symmetries, so solve_sym / solve_sym2 do not apply). GMRES on the full distribution h (nth * nx * ny unknowns): the Lorentz source is taken
from the previous iterate, the per-angle-pair factorisations of kinetic2d.solve are the sweep. Density gauge: + mean(h) in the operator. krc = ko/rc."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu, gmres, LinearOperator
from kinetic2d import upwind, _geometry


def solve_B(a, ke=0.1, ko=2.0, G=2.0, L=2.0, nx=48, ny=65, nth=64, tol=1e-9, shape=None, krc=0.0, x0=None):
    """shape(x) -> (h, h', ...) replaces the cosine neck (a is then ignored); walls y = +-h(x), any periodic h > 0."""
    x = np.arange(nx) * L / nx
    s = np.linspace(-1, 1, ny)
    q = 0.9 * np.pi / 2
    eta = np.sin(q * s) / np.sin(q)           # cluster points near the walls
    deta = q * np.cos(q * s) / np.sin(q)
    k = 2 * np.pi / L
    h, hp = _geometry(a, L, x, shape)
    n = nx * ny
    H, HP = np.repeat(h, ny), np.repeat(hp, ny)
    ETA, DETA = np.tile(eta, nx), np.tile(deta, nx)
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    c, sn = np.cos(th), np.sin(th)
    alpha = 0.5 * (1 / ke + 1 / ko) + ke / G**2
    beta = 0.5 * (1 / ke - 1 / ko)
    Dx = {g: sp.kron(upwind(nx, L / nx, g, True), sp.eye(ny)).tocsr() for g in (1, -1)}
    De = {g: sp.kron(sp.eye(nx), upwind(ny, s[1] - s[0], g, False)).tocsr() for g in (1, -1)}

    wall = []                                 # per angle: mask of incoming wall nodes
    ops = []
    for j in range(nth):
        ce = (sn[j] - ETA * HP * c[j]) / H / DETA
        T = sp.diags(c[j] * np.ones(n)) @ Dx[1 if c[j] > 0 else -1]
        T = (T + sp.diags(np.where(ce > 0, ce, 0)) @ De[1]
               + sp.diags(np.where(ce < 0, ce, 0)) @ De[-1] + alpha * sp.eye(n))
        inc = np.zeros((2, nx), bool)
        inc[0] = sn[j] - c[j] * (-hp) > 0     # bottom wall y = -h
        inc[1] = sn[j] - c[j] * hp < 0        # top wall y = +h
        wall.append(inc)
        ops.append(T.tocsr())

    bot, top = np.arange(nx) * ny, np.arange(nx) * ny + ny - 1
    lus, masks = [], []
    for j in range(nth // 2):
        pair = (j, j + nth // 2)
        mask = np.zeros(2 * n, bool)
        for p, jj in enumerate(pair):
            mask[p * n + bot[wall[jj][0]]] = True
            mask[p * n + top[wall[jj][1]]] = True
        M = sp.bmat([[ops[pair[0]], beta * sp.eye(n)], [beta * sp.eye(n), ops[pair[1]]]]).tocsr()
        keep = sp.diags((~mask).astype(float))
        lus.append(splu((keep @ M + sp.diags(mask.astype(float))).tocsc()))
        masks.append(mask)

    # outgoing flux weights |v.n| at each wall node
    wb = np.array([np.where(wall[j][0], 0, np.abs(sn[j] + c[j] * hp)) for j in range(nth)])
    wt = np.array([np.where(wall[j][1], 0, np.abs(sn[j] - c[j] * hp)) for j in range(nth)])
    wb /= wb.sum(0)
    wt /= wt.sum(0)

    rc_inv = krc / ko
    dth = th[1] - th[0]

    def lorentz(h):                              # d/dtheta, second-order upwind (speed sign = sign of rc_inv)
        if rc_inv >= 0:
            return (3 * h - 4 * np.roll(h, 1, 0) + np.roll(h, 2, 0)) / (2 * dth)
        return -(3 * h - 4 * np.roll(h, -1, 0) + np.roll(h, -2, 0)) / (2 * dth)

    def sweep(hp, source):
        mu, ux, uy = hp.mean(0), (c[:, None] * hp).mean(0), (sn[:, None] * hp).mean(0)
        Cb, Ct = (wb * hp[:, bot]).sum(0), (wt * hp[:, top]).sum(0)
        lz = rc_inv * lorentz(hp) if rc_inv else 0 * hp
        h_all = np.empty((nth, n))
        for j in range(nth // 2):
            rhs = []
            for jj in (j, j + nth // 2):
                r = (1 / ke + ke / G**2) * mu + 2 / ko * (ux * c[jj] + uy * sn[jj])
                r = r + source * 2 * ke * c[jj] - lz[jj]
                r[bot[wall[jj][0]]] = Cb[wall[jj][0]]
                r[top[wall[jj][1]]] = Ct[wall[jj][1]]
                rhs.append(r)
            h_all[[j, j + nth // 2]] = lus[j].solve(np.concatenate(rhs)).reshape(2, n)
        return h_all

    size = nth * n
    b = sweep(np.zeros((nth, n)), 1).ravel()
    count = [0]
    ones = np.ones(size)
    mv = lambda v: v - sweep(v.reshape(nth, n), 0).ravel() + ones * v.mean()      # + density gauge (h = const solves the homogeneous problem)
    z, info = gmres(LinearOperator((size, size), matvec=mv), b, x0=x0, rtol=tol, restart=200, maxiter=20,
                    callback=lambda r: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
    hfull = z.reshape(nth, n)
    ux = (c[:, None] * hfull).mean(0).reshape(nx, ny)
    Q = np.trapezoid(ux * deta, s, axis=1) * h
    return dict(x=x, h=h, eta=eta, ux=ux, Q=Q, info=info, iters=count[0], z=z, mu=hfull.mean(0).reshape(nx, ny))


def scan(budget=230, krcs=(0.0, 1.0, 3.0), kes=(0.025, 0.0125, 0.00625), a=0.15):
    """Resumable constriction scan (cosine neck, L = 2, ko = G = 2, p = 0) -> necklaw B: BscanC.csv. Grids (nx, ny, nth): (32,65,32), (48,65,32), (32,129,32), (32,65,64)."""
    import csv, pathlib, time
    import constriction
    path = pathlib.Path(__file__).resolve().parent / "neckB.csv"
    rows = list(csv.DictReader(open(path))) if path.exists() else []
    have = {(r["krc"], r["ke"], r["nx"], r["ny"], r["nth"]) for r in rows}
    t0 = time.time()
    new = not path.exists()
    with open(path, "a", newline="") as fh:
        w = csv.DictWriter(fh, ["a", "krc", "ke", "nx", "ny", "nth", "iters", "info", "Q_kin", "Q_spread", "Q_disp", "Q_bulk", "Q_hydro"])
        if new:
            w.writeheader()
        for krc in krcs:
            for ke in kes:
                th = constriction.solve(a=a, ke=ke, krc=krc, nx=32, ny=32)
                for nx, ny, nth in ((32, 65, 32), (48, 65, 32), (32, 129, 32), (32, 65, 64)):
                    if (str(krc), str(ke), str(nx), str(ny), str(nth)) in have:
                        continue
                    if time.time() - t0 > budget:
                        print("budget used; rerun")
                        return
                    r = solve_B(a, ke=ke, nx=nx, ny=ny, nth=nth, krc=krc)
                    w.writerow(dict(a=a, krc=krc, ke=ke, nx=nx, ny=ny, nth=nth, iters=r["iters"], info=r["info"], Q_kin=repr(float(r["Q"].mean())),
                                    Q_spread=float(np.ptp(r["Q"]) / r["Q"].mean()), Q_disp=repr(float(th["Qdisp"])), Q_bulk=repr(float(th["Q"])), Q_hydro=repr(float(th["Q0"]))))
                    fh.flush()
                    print(krc, ke, nx, ny, nth, r["iters"], r["info"], f"{r['Q'].mean():.6f}", f"theory {th['Qdisp']:.6f}", f"{time.time() - t0:.0f}s", flush=True)


def table():
    import csv, pathlib
    rows = list(csv.DictReader(open(pathlib.Path(__file__).resolve().parent / "neckB.csv")))
    d = {}
    for r in rows:
        d.setdefault((float(r["krc"]), float(r["ke"])), {})[(int(r["nx"]), int(r["ny"]), int(r["nth"]))] = r
    print("error = Q_disp / Q_kin - 1 on (32,65,32); band = |nx 32->48| + |ny 65->129| + |nth 32->64| (bound on the change, no extrapolation). bulk-only = Q_bulk / Q_kin - 1")
    print("krc   ke        error %    band %   error/ke   bulk-only %  converged")
    for (krc, ke), g in sorted(d.items()):
        need = [(32, 65, 32), (48, 65, 32), (32, 129, 32), (32, 65, 64)]
        if not all(k in g for k in need):
            continue
        q = {k: float(v["Q_kin"]) for k, v in g.items()}
        base = q[(32, 65, 32)]
        band = abs(q[(48, 65, 32)] / base - 1) + abs(q[(32, 129, 32)] / base - 1) + abs(q[(32, 65, 64)] / base - 1)
        t = float(g[(32, 65, 32)]["Q_disp"])
        e = t / base - 1
        ok = all(v["info"] == "0" for v in g.values())
        print(f"{krc:3.0f} {ke:9.5f} {100 * e:+9.3f} {100 * band:8.3f} {e / ke:9.2f} {100 * (float(g[(32, 65, 32)]['Q_bulk']) / base - 1):+11.3f}   {ok}")


if __name__ == "__main__":
    import sys
    cmd = sys.argv[1] if len(sys.argv) > 1 else "scan"
    if cmd == "scan":
        scan()
    table() if cmd in ("scan", "table") else None

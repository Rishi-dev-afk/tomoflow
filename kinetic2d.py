"""Direct solve of the kinetic equation (Eq. 5) in the periodic constriction, B = 0, p = 0.
Independent of the asymptotic theory. Mapped grid, 2nd-order upwind, discrete angles.
Opposite angle pairs are factorised separately; GMRES iterates on moments and wall values."""
import time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu, gmres, LinearOperator


def upwind(n, d, sign, periodic):
    D = sp.lil_matrix((n, n))
    for i in range(n):
        if periodic:
            st = [(0, 1.5), (1, -2.0), (2, 0.5)]
        else:
            back = i if sign > 0 else n - 1 - i
            if back == 0:
                continue                      # inflow node: wall condition goes here
            st = [(0, 1.0), (1, -1.0)] if back == 1 else [(0, 1.5), (1, -2.0), (2, 0.5)]
        for off, c in st:
            D[i, (i - sign * off) % n] += sign * c / d
    return D.tocsr()


def _geometry(a, L, x, shape=None):
    """Wall half-width h(x) and slope h'(x) at the nodes x (walls y = +-h). Default: the cosine neck of the earlier
    versions (identical expressions). shape(x) -> (h, h', h'') or (h, h') is the same convention as constriction.solve; only
    h and h' enter the kinetic discretisation. h must be positive and periodic with period L (not checked beyond h > 0)."""
    if shape is None:
        k = 2 * np.pi / L
        return 0.5 - 0.5 * a * (1 - np.cos(k * x)), -0.5 * a * k * np.sin(k * x)
    out = shape(x)
    h, hp = (np.broadcast_to(np.asarray(v, float), np.shape(x)).copy() for v in out[:2])
    if not (h > 0).all():
        raise ValueError("shape: h(x) must be positive")
    return h, hp


def _gauged(sweep, size, n, gauge, shape):
    """GMRES operator v - sweep(v, 0), optionally with a rank-one density gauge.
    The homogeneous problem has an exact solution h = const (particle number is conserved; state z0 = [mu = 1, ux = uy = 0, wall values = 1]),
    so v - sweep(v) is singular. For shapes even in x the drive is exactly compatible (reflection symmetry) and GMRES converges to the
    tolerance. For a shape that is not even in x the discretisation (second-order upwind on the mapped grid, not exactly conservative) leaves
    an incompatibility of truncation size, GMRES stalls at a residual floor (about 5e-7 of the right-hand side at nx = 32, observed 2026-12-13,
    session 7) and its iterate is only good to about 1e-4 in the current. gauge adds z0 * mean(mu): the operator becomes nonsingular and the
    incompatibility is absorbed into a uniform density shift, which does not enter ux, uy or the current. gauge = None switches it on exactly
    when a shape is given (the default cosine path is unchanged to the last bit); gauge = True / False forces it."""
    on = (shape is not None) if gauge is None else gauge
    if not on:
        return lambda v: v - sweep(v, 0)
    z0 = np.zeros(size)
    z0[:n] = 1.0
    z0[3 * n:] = 1.0
    return lambda v: v - sweep(v, 0) + z0 * v[:n].mean()


def solve(a, ke=0.1, ko=2.0, G=2.0, L=2.0, nx=48, ny=65, nth=64, tol=1e-9, shape=None, gauge=None):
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

    def sweep(z, source):
        mu, ux, uy = z[:n], z[n:2*n], z[2*n:3*n]
        Cb, Ct = z[3*n:3*n+nx], z[3*n+nx:]
        h_all = np.empty((nth, n))
        for j in range(nth // 2):
            rhs = []
            for jj in (j, j + nth // 2):
                r = (1 / ke + ke / G**2) * mu + 2 / ko * (ux * c[jj] + uy * sn[jj])
                r = r + source * 2 * ke * c[jj]
                r[bot[wall[jj][0]]] = Cb[wall[jj][0]]
                r[top[wall[jj][1]]] = Ct[wall[jj][1]]
                rhs.append(r)
            h_all[[j, j + nth // 2]] = lus[j].solve(np.concatenate(rhs)).reshape(2, n)
        return np.concatenate([h_all.mean(0), (c[:, None] * h_all).mean(0),
                               (sn[:, None] * h_all).mean(0),
                               (wb * h_all[:, bot]).sum(0), (wt * h_all[:, top]).sum(0)])

    size = 3 * n + 2 * nx
    b = sweep(np.zeros(size), 1)
    count = [0]
    z, info = gmres(LinearOperator((size, size), matvec=_gauged(sweep, size, n, gauge, shape)), b,
                    rtol=tol, restart=200, maxiter=20,
                    callback=lambda r: count.__setitem__(0, count[0] + 1), callback_type="pr_norm")
    ux = z[n:2*n].reshape(nx, ny)
    # current through each section: integrate ux over y (trapezoid in s)
    Q = np.trapezoid(ux * deta, s, axis=1) * h
    return dict(x=x, h=h, eta=eta, ux=ux, Q=Q, info=info, iters=count[0])


if __name__ == "__main__":
    for a in (0.0, 0.15):
        for nx, ny, nth in ((32, 49, 48), (48, 65, 64)):
            r = solve(a, nx=nx if a else 8, ny=ny, nth=nth)
            i = len(r["Q"]) // 2
            print(f"a={a} grid {nx if a else 8}x{ny}x{nth}: widest {r['Q'][0]:.4f}  neck {r['Q'][i]:.4f}"
                  f"  iterations {r['iters']}  converged {r['info'] == 0}", flush=True)


def solve_sym(a, ke=0.1, ko=2.0, G=2.0, L=2.0, nx=48, ny=33, nth=64, tol=1e-9, x0=None, budget=None, restart=200, shape=None, gauge=None):
    """Same discretisation as solve(), on the lower half y <= 0 only (added 2026-12-10, for small ke).
    The device and the flow are mirror symmetric, f(x, -y, theta) = f(x, y, -theta). ny counts nodes from the
    wall to the centreline (ny = 257 here has the same nodes as solve() with ny = 513). Angles are factorised in
    quadruples (theta, theta + pi, -theta, pi - theta): the centreline inflow (value of the mirrored angle) and
    the mirrored ghost node of the second-order stencil next to the centreline are ordinary matrix entries, so
    GMRES iterates on the same unknowns as solve() (moments and bottom-wall values) and needs as many iterations.
    (A first version carried the centreline as GMRES unknowns and needed 4x more iterations.) Reproduces solve()
    to solver tolerance. Needs nth divisible by 4. budget (seconds) makes the GMRES resumable: pass the returned
    z back as x0."""
    t0 = time.time()
    x = np.arange(nx) * L / nx
    s = np.linspace(-1, 0, ny)
    q = 0.9 * np.pi / 2
    eta = np.sin(q * s) / np.sin(q)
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
    d = s[1] - s[0]
    Dm = upwind(ny, d, -1, False).tolil()          # downward stencil, second order up to the centreline:
    Dm[ny - 2, :] = 0                              # its third point there is the mirrored ghost (added below)
    Dm[ny - 2, ny - 2], Dm[ny - 2, ny - 1] = -1.5 / d, 2.0 / d
    Dx = {g: sp.kron(upwind(nx, L / nx, g, True), sp.eye(ny)).tocsr() for g in (1, -1)}
    De = {1: sp.kron(sp.eye(nx), upwind(ny, d, 1, False)).tocsr(), -1: sp.kron(sp.eye(nx), Dm.tocsr()).tocsr()}
    bot, cen = np.arange(nx) * ny, np.arange(nx) * ny + ny - 1
    nb = cen - 1
    ce_nb = np.array([np.minimum((sn[j] - eta[-2] * hp * c[j]) / h / deta[-2], 0) for j in range(nth)])
    inc_b = [sn[j] + c[j] * hp > 0 for j in range(nth)]    # incoming at the bottom wall y = -h
    ops = []
    for j in range(nth):
        ce = (sn[j] - ETA * HP * c[j]) / H / DETA
        T = sp.diags(c[j] * np.ones(n)) @ Dx[1 if c[j] > 0 else -1]
        ops.append((T + sp.diags(np.where(ce > 0, ce, 0)) @ De[1]
                    + sp.diags(np.where(ce < 0, ce, 0)) @ De[-1] + alpha * sp.eye(n)).tocsr())
    quads = [(j, j + nth // 2, nth - 1 - j, nth // 2 - 1 - j) for j in range(nth // 4)]
    mir = {0: 2, 1: 3, 2: 0, 3: 1}
    lus = []
    for quad in quads:
        blocks = [[None] * 4 for _ in range(4)]
        for p in range(4):
            blocks[p][p] = ops[quad[p]]
        for p, r in ((0, 1), (1, 0), (2, 3), (3, 2)):
            blocks[p][r] = beta * sp.eye(n)
        M = sp.bmat(blocks).tolil()
        for p, jj in enumerate(quad):
            o, om = p * n, mir[p] * n
            for i in np.nonzero(ce_nb[jj] < 0)[0]:          # ghost: f_jj(+dy) = f_mirror(-dy)
                M[o + nb[i], om + nb[i]] = -0.5 * ce_nb[jj][i] / d
            rows = o + bot[inc_b[jj]]
            M[rows, :] = 0
            M[rows, rows] = 1                               # bottom inflow: value from the RHS
            if sn[jj] < 0:                                  # centreline inflow = mirrored outgoing value
                rows = o + cen
                M[rows, :] = 0
                M[rows, rows] = 1
                M[rows, om + cen] = -1
        lus.append(splu(M.tocsc()))
        del M, blocks
    wb = np.array([np.where(inc_b[j], 0, np.abs(sn[j] + c[j] * hp)) for j in range(nth)])
    wb /= wb.sum(0)

    def sweep(z, source):
        mu, ux, uy, Cb = z[:n], z[n:2*n], z[2*n:3*n], z[3*n:]
        h_all = np.empty((nth, n))
        for quad, lu in zip(quads, lus):
            rhs = []
            for jj in quad:
                r = (1 / ke + ke / G**2) * mu + 2 / ko * (ux * c[jj] + uy * sn[jj]) + source * 2 * ke * c[jj]
                r[bot[inc_b[jj]]] = Cb[inc_b[jj]]
                if sn[jj] < 0:
                    r[cen] = 0
                rhs.append(r)
            h_all[list(quad)] = lu.solve(np.concatenate(rhs)).reshape(4, n)
        return np.concatenate([h_all.mean(0), (c[:, None] * h_all).mean(0), (sn[:, None] * h_all).mean(0),
                               (wb * h_all[:, bot]).sum(0)])

    size = 3 * n + nx
    t_fact = time.time() - t0
    b = sweep(np.zeros(size), 1)
    count = [0]
    op = LinearOperator((size, size), matvec=_gauged(sweep, size, n, gauge, shape))
    cb = lambda r: count.__setitem__(0, count[0] + 1)
    if budget is None:
        z, info = gmres(op, b, rtol=tol, restart=restart, maxiter=20, callback=cb, callback_type="pr_norm")
    else:
        z = np.zeros(size) if x0 is None else x0
        bn, info = np.linalg.norm(b), 1
        while time.time() - t0 < budget:
            z, _ = gmres(op, b, x0=z, rtol=tol, restart=restart, maxiter=1, callback=cb, callback_type="pr_norm")
            if np.linalg.norm(b - op.matvec(z)) / bn < tol:
                info = 0
                break
    ux = z[n:2*n].reshape(nx, ny)
    Q = 2 * np.trapezoid(ux * deta, s, axis=1) * h
    return dict(x=x, h=h, eta=eta, ux=ux, Q=Q, info=info, iters=count[0], z=z, t_fact=t_fact)


def upwind_refl(m1, d, sign):
    """x-derivative stencil (same 3-point upwind as upwind(..., periodic=True)) on nodes 0..m1-1 = 0..nx/2, where the end nodes are the
    fixed points of the reflection x -> -x (x = 0 and x = L/2). Returns (Din, Dgh): Dgh holds the entries that fall outside the
    domain, already moved to the reflected in-domain node; the caller couples them to the mirror angle (theta -> pi - theta) with a
    factor -1 (the drive E_x is odd under the reflection, so f(-x, y, pi - theta) = -f(x, y, theta))."""
    m = m1 - 1
    Din, Dgh = sp.lil_matrix((m1, m1)), sp.lil_matrix((m1, m1))
    for i in range(m1):
        for off, cf in ((0, 1.5), (1, -2.0), (2, 0.5)):
            j, v = i - sign * off, sign * cf / d
            if j < 0:
                Dgh[i, -j] += v
            elif j > m:
                Dgh[i, 2 * m - j] += v
            else:
                Din[i, j] += v
    return Din.tocsr(), Dgh.tocsr()


def solve_sym2(a, ke=0.1, ko=2.0, G=2.0, L=2.0, nx=48, ny=33, nth=64, tol=1e-9, x0=None, budget=None, restart=200,
               permc="COLAMD", shape=None, gauge=None):
    """solve_sym with a second symmetry (added 2026-12-10): the reflection about the widest section and the neck,
    x -> -x (equal to x -> L - x by periodicity). Same nodes and stencils as solve() / solve_sym() (nx counts the full period and
    must be even; nodes 0..nx/2 are kept, with the end nodes at x = 0 and x = L/2), ny counts nodes wall to centreline, nth must be
    divisible by 4. The angle quadruple (theta, theta + pi, -theta, pi - theta) is closed under both mirrors: y -> -y maps
    theta -> -theta, x -> -x maps theta -> pi - theta with a factor -1. Both are matrix entries, so GMRES iterates on the same
    unknowns. Q is returned on nodes 0..nx/2; Qmean is the period average (end nodes weighted 1/2). budget / x0 as in solve_sym."""
    t0 = time.time()
    m1 = nx // 2 + 1
    x = np.arange(m1) * L / nx
    s = np.linspace(-1, 0, ny)
    q = 0.9 * np.pi / 2
    eta = np.sin(q * s) / np.sin(q)
    deta = q * np.cos(q * s) / np.sin(q)
    k = 2 * np.pi / L
    h, hp = _geometry(a, L, x, shape)
    if shape is not None:                     # the quarter domain needs h(-x) = h(x), i.e. h(L - x) = h(x)
        hm, hpm = _geometry(a, L, L - x, shape)
        if np.abs(hm - h).max() > 1e-10 or np.abs(hpm + hp).max() > 1e-10:
            raise ValueError("solve_sym2 needs a shape even in x (h(L - x) = h(x)); use solve_sym or solve")
    n = m1 * ny
    H, HP = np.repeat(h, ny), np.repeat(hp, ny)
    ETA, DETA = np.tile(eta, m1), np.tile(deta, m1)
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    c, sn = np.cos(th), np.sin(th)
    alpha = 0.5 * (1 / ke + 1 / ko) + ke / G**2
    beta = 0.5 * (1 / ke - 1 / ko)
    d = s[1] - s[0]
    Dm = upwind(ny, d, -1, False).tolil()
    Dm[ny - 2, :] = 0
    Dm[ny - 2, ny - 2], Dm[ny - 2, ny - 1] = -1.5 / d, 2.0 / d
    Dxr = {g: upwind_refl(m1, L / nx, g) for g in (1, -1)}
    Dx = {g: sp.kron(Dxr[g][0], sp.eye(ny)).tocsr() for g in (1, -1)}
    Dg = {g: sp.kron(Dxr[g][1], sp.eye(ny)).tocsr() for g in (1, -1)}
    De = {1: sp.kron(sp.eye(m1), upwind(ny, d, 1, False)).tocsr(), -1: sp.kron(sp.eye(m1), Dm.tocsr()).tocsr()}
    bot, cen = np.arange(m1) * ny, np.arange(m1) * ny + ny - 1
    nb = cen - 1
    ce_nb = np.array([np.minimum((sn[j] - eta[-2] * hp * c[j]) / h / deta[-2], 0) for j in range(nth)])
    inc_b = [sn[j] + c[j] * hp > 0 for j in range(nth)]
    ops = []
    for j in range(nth):
        ce = (sn[j] - ETA * HP * c[j]) / H / DETA
        g = 1 if c[j] > 0 else -1
        ops.append((c[j] * Dx[g] + sp.diags(np.where(ce > 0, ce, 0)) @ De[1]
                    + sp.diags(np.where(ce < 0, ce, 0)) @ De[-1] + alpha * sp.eye(n)).tocsr())
    quads = [(j, j + nth // 2, nth - 1 - j, nth // 2 - 1 - j) for j in range(nth // 4)]
    ymir = {0: 2, 1: 3, 2: 0, 3: 1}                 # y -> -y : theta -> -theta
    xmir = {0: 3, 1: 2, 2: 1, 3: 0}                 # x -> -x : theta -> pi - theta (factor -1)
    lus = []
    for quad in quads:
        blocks = [[None] * 4 for _ in range(4)]
        for p in range(4):
            blocks[p][p] = ops[quad[p]]
            jj = quad[p]
            blocks[p][xmir[p]] = -c[jj] * Dg[1 if c[jj] > 0 else -1]
        for p, r in ((0, 1), (1, 0), (2, 3), (3, 2)):
            blocks[p][r] = beta * sp.eye(n)
        M = sp.bmat(blocks).tocsr()
        gr, gc, gv, zr, ir, ic, iv = [], [], [], [], [], [], []
        for p, jj in enumerate(quad):
            o, om = p * n, ymir[p] * n
            i = np.nonzero(ce_nb[jj] < 0)[0]
            gr.append(o + nb[i]); gc.append(om + nb[i]); gv.append(-0.5 * ce_nb[jj][i] / d)
            rows = o + bot[inc_b[jj]]
            zr.append(rows); ir.append(rows); ic.append(rows); iv.append(np.ones(len(rows)))
            if sn[jj] < 0:
                rows = o + cen
                zr.append(rows); ir.append(rows); ic.append(rows); iv.append(np.ones(len(rows)))
                ir.append(rows); ic.append(om + cen); iv.append(-np.ones(len(rows)))
        N4 = 4 * n
        M = M + sp.coo_matrix((np.concatenate(gv), (np.concatenate(gr), np.concatenate(gc))), shape=(N4, N4)).tocsr()
        keep = np.ones(N4)
        keep[np.concatenate(zr)] = 0
        M = sp.diags(keep) @ M + sp.coo_matrix((np.concatenate(iv), (np.concatenate(ir), np.concatenate(ic))), shape=(N4, N4)).tocsr()
        lus.append(splu(M.tocsc(), permc_spec=permc))
        del M, blocks
    wb = np.array([np.where(inc_b[j], 0, np.abs(sn[j] + c[j] * hp)) for j in range(nth)])
    wb /= wb.sum(0)

    def sweep(z, source):
        mu, ux, uy, Cb = z[:n], z[n:2*n], z[2*n:3*n], z[3*n:]
        h_all = np.empty((nth, n))
        for quad, lu in zip(quads, lus):
            rhs = []
            for jj in quad:
                r = (1 / ke + ke / G**2) * mu + 2 / ko * (ux * c[jj] + uy * sn[jj]) + source * 2 * ke * c[jj]
                r[bot[inc_b[jj]]] = Cb[inc_b[jj]]
                if sn[jj] < 0:
                    r[cen] = 0
                rhs.append(r)
            h_all[list(quad)] = lu.solve(np.concatenate(rhs)).reshape(4, n)
        return np.concatenate([h_all.mean(0), (c[:, None] * h_all).mean(0), (sn[:, None] * h_all).mean(0),
                               (wb * h_all[:, bot]).sum(0)])

    size = 3 * n + m1
    t_fact = time.time() - t0
    b = sweep(np.zeros(size), 1)
    count = [0]
    op = LinearOperator((size, size), matvec=_gauged(sweep, size, n, False if gauge is None else gauge, shape))
    # (no gauge here: the quarter domain is the x-odd sector, which has no constant mode; the operator is nonsingular)
    cb = lambda r: count.__setitem__(0, count[0] + 1)
    if budget is None:
        z, info = gmres(op, b, rtol=tol, restart=restart, maxiter=20, callback=cb, callback_type="pr_norm")
    else:
        z = np.zeros(size) if x0 is None else x0
        bn, info = np.linalg.norm(b), 1
        while time.time() - t0 < budget:
            z, _ = gmres(op, b, x0=z, rtol=tol, restart=restart, maxiter=1, callback=cb, callback_type="pr_norm")
            if np.linalg.norm(b - op.matvec(z)) / bn < tol:
                info = 0
                break
    ux = z[n:2*n].reshape(m1, ny)
    Q = 2 * np.trapezoid(ux * deta, s, axis=1) * h
    w = np.ones(m1); w[0] = w[-1] = 0.5
    return dict(x=x, h=h, eta=eta, ux=ux, Q=Q, Qmean=float((w * Q).sum() / w.sum()), info=info, iters=count[0], z=z, t_fact=t_fact)

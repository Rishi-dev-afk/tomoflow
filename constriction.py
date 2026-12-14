"""Tomographic flow through a smooth periodic constriction, zero magnetic field.
arXiv:2503.14461v2, Eqs. 18-20, in stream-function form (u = d(psi)/dy, v = -d(psi)/dx).
Walls y = +-h(x). Fourier (along) x Chebyshev (across) collocation."""
import numpy as np
from channel import layer_Y, asymptotic, layer_integrals


def cheb(n):
    s = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.r_[2, np.ones(n - 1), 2] * (-1.0) ** np.arange(n + 1)
    D = np.outer(c, 1 / c) / (s[:, None] - s[None, :] + np.eye(n + 1))
    return s, D - np.diag(D.sum(1))


def fourier(n, L):
    i = np.arange(n)
    d = i[:, None] - i[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        D = 0.5 * (-1.0) ** d / np.tan(np.pi * d / n)
    np.fill_diagonal(D, 0)
    return i * L / n, D * 2 * np.pi / L


def solve(a=0.15, L=2.0, ke=0.1, ko=2.0, G=2.0, nx=32, ny=32, shape=None, krc=0.0, p=0, nscale=1.0):
    """a = how far each wall pushes in at the neck (full width 1 -> 1-2a).
    shape(x) -> (h, h', h'') overrides the cosine neck (walls stay y = +-h; need not be mirror symmetric in x).
    krc = ko/rc (magnetic field) and p (odd rates, Eq. 12; 0 or 4) added in session 7: krc = 0, p = 0 is the old code path unchanged. With a field the bulk
    source and the slip use ko/(1 + (3 krc)^2), the slip gets the term -(kB/2)(9/4) krc N and the layer ko Y2 N, N = [n n n dS] = -2 d_t w (paper identity B9a),
    and the layer functions are channelB.layer_functions. nscale (diagnostic, default 1) multiplies N; a pair (s, l) scales the slip term and the layer (Y2) term separately. Only the current (and u) is returned; the Hall field is not computed."""
    x, Dxi = fourier(nx, L)
    eta, Deta = cheb(ny)
    k = 2 * np.pi / L
    h = 0.5 - 0.5 * a * (1 - np.cos(k * x))        # neck at x = L/2
    hp = -0.5 * a * k * np.sin(k * x)
    hpp = -0.5 * a * k**2 * np.cos(k * x)
    if shape is not None:
        h, hp, hpp = shape(x)
    m = ny + 1
    N = nx * m
    H, HP = np.repeat(h, m), np.repeat(hp, m)
    ETA = np.tile(eta, nx)
    De = np.kron(np.eye(nx), Deta)
    Dx = np.kron(Dxi, np.eye(m)) - (ETA * HP / H)[:, None] * De
    Dy = (1 / H)[:, None] * De
    Lap = Dx @ Dx + Dy @ Dy

    top = np.arange(nx) * m                        # eta = +1
    bot = top + ny                                 # eta = -1
    root = np.sqrt(1 + hp**2)
    nrm_b = np.c_[hp, np.ones(nx)] / root[:, None]     # inward normals
    nrm_t = np.c_[hp, -np.ones(nx)] / root[:, None]
    Dn_b = nrm_b[:, :1] * Dx[bot] + nrm_b[:, 1:] * Dy[bot]
    Dn_t = nrm_t[:, :1] * Dx[top] + nrm_t[:, 1:] * Dy[top]
    kappa = hpp / root**3                          # positive at the neck
    ds = root * L / nx

    # unknowns: psi (N), omega (N), Q = flux
    A = np.zeros((2 * N + 1, 2 * N + 1))
    A[:N, :N], A[:N, N:2*N] = Lap, np.eye(N)               # lap(psi) + omega = 0
    A[N:2*N, N:2*N] = Lap - 4 / G**2 * np.eye(N)           # curl of momentum
    for rows, Dn in ((bot, Dn_b), (top, Dn_t)):
        A[rows] = 0
        A[rows, rows] = 1                                  # psi = 0 or Q
        A[N + rows] = 0
        A[N + rows, :N] = Dn                               # tangential velocity
    A[top, -1] = -1
    A[-1, N:2*N] = 0.25 * (ds @ Dn_b)                      # pressure is periodic

    def run(src, g_b, g_t, c, p_b=0, p_t=0):
        r = np.zeros(2 * N + 1)
        r[N:2*N] = src
        r[bot], r[top] = p_b, p_t
        r[N + bot], r[N + top], r[-1] = g_b, g_t, c
        z = np.linalg.solve(A, r)
        return z[:N], z[N:2*N], z[-1]

    # leading order: Stokes-Ohm, no slip
    psi0, w0, Q0 = run(0, 0, 0, L)

    # order ke: bulk correction with tomographic slip (Eq. 19c)
    field = (krc != 0.0) or (p != 0)
    ns_s, ns_l = nscale if np.ndim(nscale) else (nscale, nscale)     # diagnostic scales of N in the slip / in the layer (Y2) term
    kB = ko / (1 + (3 * krc) ** 2)
    Dxi = fourier(nx, L)[1]
    walls, Ns = [], []
    for rows, Dn, tx in ((bot, Dn_b, 1), (top, Dn_t, -1)):
        s, dnw = w0[rows], Dn @ w0
        if field:
            Nw = -2 * tx * (Dxi @ s) / root                 # N = -2 d_t w ; t = +x on the bottom wall, -x on the top wall
            g = -32 / (15 * np.pi) * s - kB / 2 * (2 * kappa * s - 0.5 * dnw + 9 / 4 * krc * ns_s * Nw)
        else:
            Nw = np.zeros(nx)
            g = -32 / (15 * np.pi) * s - ko * kappa * s + ko / 4 * dnw
        walls.append((s, dnw, g))
        Ns.append(Nw)
    g_b, g_t = walls[0][2], walls[1][2]
    c = -kB / G**2 * L - ds @ g_b / G**2
    psi2, w2, Q2 = run(-4 * kB / G**4 * w0, g_b, g_t, c)

    u0, u2 = Dy @ psi0, Dy @ psi2

    # Layer flux through each section (x-current carried by the wall layer, O(ke^1.5)), per wall.
    # Diagnostic, added later: the layer flux varies along the wall, so the bulk stream function
    # does not sit at 0 and Q on the walls. psi_bulk = J_b (bottom), Q - J_t (top), where J is the
    # layer x-flux. Linear in the leading-order solve, so its effect on the current is one more solve.
    if field:
        import channelB
        I0, I1, I2 = channelB.layer_integrals(ko, krc, ke, p)
    else:
        I0, I1 = layer_integrals()
    J = []
    for (s, dnw, _), tx, Nw in zip(walls, (1, -1), Ns):
        J.append(tx * ke * np.sqrt(ke * ko) * (I0 * s + ko * I1 * (2 * kappa * s - 0.5 * dnw)
                                                + (ko * I2 * ns_l * Nw if field else 0)))
    _, _, Qd = run(0, 0, 0, 0, p_b=J[0], p_t=-J[1])   # no drive: current induced by the shift alone

    def profile(i):
        """x-velocity across section i (use the neck or the widest point)."""
        y = h[i] * eta
        uT = 0
        # tangent t points along +x on the bottom wall and -x on the top wall
        for (s, dnw, _), dist, tx, Nw in zip(walls, (y + h[i], h[i] - y), (1, -1), Ns):
            chi = dist / np.sqrt(ke * ko)
            if field:
                import channelB
                lf = channelB.layer_functions(chi, ko, krc, ke, p)
                uT = uT + tx * (lf["Y0"] * s[i] + ko * lf["Y1"] * (2 * kappa[i] * s[i] - 0.5 * dnw[i]) + ko * lf["Y2"] * ns_l * Nw[i])
            else:
                uT = uT + tx * (layer_Y(chi, 0) * s[i]
                           + ko * layer_Y(chi, 1) * (2 * kappa[i] * s[i] - 0.5 * dnw[i]))
        j = slice(i * m, (i + 1) * m)
        return y, u0[j], u0[j] + ke * (u2[j] + uT)

    def slip_response(g_b, g_t):
        """Current induced by an extra wall slip velocity (along t) with no drive. Walls may differ."""
        return run(0, g_b, g_t, -ds @ g_b / G**2)[2]

    def shift_response(Jb, Jt):
        """Current induced by a layer x-flux Jb, Jt (per wall), as used for Qdisp."""
        return run(0, 0, 0, 0, p_b=Jb, p_t=-Jt)[2]

    wall = dict(s=walls[0][0], st=walls[1][0], dnw=walls[0][1], dnwt=walls[1][1], kappa=kappa, root=root, ds=ds,
                dx=fourier(nx, L)[1], slip_response=slip_response, shift_response=shift_response)

    return dict(wall=wall, x=x, h=h, eta=eta, Q0=Q0, Q=Q0 + ke * Q2, Qdisp=Q0 + ke * Q2 + Qd, Jb=J[0], Jt=J[1],
                profile=profile,
                speed=np.hypot(Dy @ (psi0 + ke * psi2), Dx @ (psi0 + ke * psi2)))


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    print("TEST 1: flat walls must reproduce the analytic channel")
    r = solve(a=0.0, nx=8)
    y, u0, u = r["profile"](0)
    ref0, ref = asymptotic(y, 0.1, 2.0, 2.0)
    print("  max difference:", np.abs(u0 - ref0).max(), np.abs(u - ref).max())

    print("TEST 2: grid convergence, constriction a = 0.15")
    for nx, ny in ((24, 24), (32, 32), (48, 36)):
        r = solve(nx=nx, ny=ny)
        print(f"  {nx}x{ny}: hydrodynamic Q = {r['Q0']:.6f}  tomographic Q = {r['Q']:.6f}")

    r = solve(nx=48, ny=36)
    X = np.repeat(r["x"][:, None], len(r["eta"]), 1)
    Y = r["h"][:, None] * r["eta"][None, :]
    fig, ax = plt.subplots(2, 1, figsize=(7, 8))
    im = ax[0].pcolormesh(X, Y, r["speed"].reshape(X.shape), shading="gouraud")
    fig.colorbar(im, ax=ax[0], label="bulk flow speed")
    ax[0].set_aspect("equal")
    y, u0, u = r["profile"](24)
    ax[1].plot(y, u, label="tomographic")
    ax[1].plot(y, u0, "--", label="ordinary hydrodynamics")
    ax[1].set_xlabel("position across the neck")
    ax[1].set_ylabel("velocity")
    ax[1].legend()
    fig.tight_layout()
    fig.savefig("constriction.png", dpi=150)

    print("TEST 3: current including the boundary layer, at two cross-sections")
    for name, i in (("widest", 0), ("neck", 24)):
        yc, a0, a1 = r["profile"](i)
        # Clenshaw-Curtis weights for the collocation points
        n = len(r["eta"]) - 1
        V = np.polynomial.chebyshev.chebvander(r["eta"], n)
        mom = np.array([0 if k % 2 else 2 / (1 - k**2) for k in range(n + 1)])
        wts = np.linalg.solve(V.T, mom) * r["h"][i]
        print(f"  {name:7s} hydrodynamic {wts @ a0:.4f}   with layer {wts @ a1:.4f}   bulk only {r['Q']:.4f}")

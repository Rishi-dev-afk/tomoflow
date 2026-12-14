"""Tomographic electron flow in a straight channel, zero magnetic field.
Theory: Ben-Shachar & Hofmann, arXiv:2503.14461v2. Equation numbers refer to it.
Channel spans x in [-1/2, 1/2]; constant odd-mode relaxation (p = 0)."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve


def layer_Y(chi, which, N=201):
    """Boundary-layer functions Y0, Y1 (Eqs. 50-57) for B = 0."""
    m = np.arange(3, N + 1, 2)
    n = len(m)
    A = 0.5 * np.eye(n) - 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    A[0, 0] = 0.25                      # because a1 = a3
    w, V = np.linalg.eig(np.linalg.inv(A))   # D = identity for p = 0
    w, V = w.real, V.real
    wall = 8 / (np.pi * (m + 2) * (m - 2)) if which == 0 else np.eye(n)[0]  # Eqs. 54, 55
    c = np.linalg.solve(V, wall)
    return 0.5 * (np.exp(-np.outer(chi, np.sqrt(w))) @ (V[0] * c))  # Y = a3/2


def layer_integrals(N=201):
    """Exact integrals of the layer functions over their coordinate: (int Y0 dchi, int Y1 dchi).
    Same eigen-decomposition as layer_Y; each exponential integrates to 1/sqrt(w)."""
    m = np.arange(3, N + 1, 2)
    n = len(m)
    A = 0.5 * np.eye(n) - 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    A[0, 0] = 0.25
    w, V = np.linalg.eig(np.linalg.inv(A))
    w, V = w.real, V.real
    out = []
    for wall in (8 / (np.pi * (m + 2) * (m - 2)), np.eye(n)[0]):
        c = np.linalg.solve(V, wall)
        out.append(0.5 * np.sum(V[0] * c / np.sqrt(w)))
    return tuple(out)


def asymptotic(x, ke, ko, G):
    """Velocity profile, Eqs. 59, 64, 65, 66. Returns (hydrodynamic, tomographic)."""
    t, c = np.tanh(1 / G), np.cosh(1 / G)
    ch, sh = np.cosh(2 * x / G) / c, np.sinh(2 * x / G) / c
    u0 = G**2 * (1 - ch)
    uB = (64 / (15 * np.pi) * G * t + ko) * ch + ko / (2 * G) * (2 * x * sh - t * ch)
    L, R = (0.5 + x) / np.sqrt(ke * ko), (0.5 - x) / np.sqrt(ke * ko)
    uT = (-2 * G * t * (layer_Y(L, 0) + layer_Y(R, 0))
          - 2 * ko * (layer_Y(L, 1) + layer_Y(R, 1)))
    return u0, u0 + ke * (uB + uT)


def kinetic(ke, ko, G, nx=300, nth=128):
    """Direct steady solve of the linearised kinetic equation (Eq. 5)."""
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    x = np.linspace(-0.5, 0.5, nx)
    dx = x[1] - x[0]
    m = np.fft.fftfreq(nth, 1 / nth).astype(int)
    rate = np.where(m % 2 == 0, 1 / ke, 1 / ko)
    rate[np.abs(m) == 1] = 0            # momentum is conserved by e-e collisions
    rate += ke / G**2                   # impurity scattering
    rate[m == 0] = 0                    # charge is conserved
    F = np.fft.fft(np.eye(nth), axis=0)
    M = (np.fft.ifft(rate[:, None] * F, axis=0)).real

    # second-order upwind derivative; h = 0 on incoming walls (by antisymmetry)
    def upwind():
        D = sp.lil_matrix((nx, nx))
        D[1, 1], D[1, 0] = 1 / dx, -1 / dx
        for i in range(2, nx):
            D[i, i], D[i, i-1], D[i, i-2] = 1.5 / dx, -2 / dx, 0.5 / dx
        return D.tocsr()
    Dp = upwind()
    P = sp.eye(nx, format="csr")[::-1]
    Dm = -(P @ Dp @ P)
    cos = np.cos(th)
    A = (sp.kron(Dp, sp.diags(np.where(cos > 0, cos, 0)))
         + sp.kron(Dm, sp.diags(np.where(cos < 0, cos, 0)))
         + sp.kron(sp.eye(nx), sp.csr_matrix(M))).tolil()
    b = np.tile(2 * ke * np.sin(th), nx)
    for j in range(nth):                # wall conditions
        row = j if cos[j] > 0 else (nx - 1) * nth + j
        A.rows[row], A.data[row], b[row] = [row], [1.0], 0.0
    h = spsolve(A.tocsc(), b).reshape(nx, nth)
    return x, (h * np.sin(th)).mean(axis=1)


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ko, G = 2.0, 2.0
    print(" ke    hydrodynamic error   asymptotic error  (channel current)")
    for ke in (0.2, 0.1, 0.05, 0.025):
        x, u = kinetic(ke, ko, G)
        u0, ua = asymptotic(x, ke, ko, G)
        err = lambda v: abs(np.trapezoid(v - u, x) / np.trapezoid(u, x)) * 100
        print(f"{ke:<7}{err(u0):12.1f}%{err(ua):18.1f}%")
        if ke == 0.1:
            plt.plot(x, u, "o", ms=2, label="direct kinetic solve")
            plt.plot(x, ua, label="tomographic theory")
            plt.plot(x, u0, "--", label="ordinary hydrodynamics")
    plt.xlabel("position across channel")
    plt.ylabel("flow velocity")
    plt.title("ke = 0.1, ko = 2, G = 2")
    plt.legend()
    plt.savefig("channel.png", dpi=150)

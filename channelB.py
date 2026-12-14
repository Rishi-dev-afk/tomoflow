"""Straight channel with magnetic field (1/rc) and mode-dependent odd relaxation (Eq. 12, p = 0 or 4).  Session 6.
Theory: Ben-Shachar & Hofmann, arXiv:2503.14461v2 (PDF supplied by the user), Eqs. 12, 47-57 (layer functions), 59-66 (velocity), 68-73 (Hall field).
Written from the paper's equations as printed; NOT yet verified (see PROJECT.md for the verification status).  Channel x in [-1/2, 1/2], E_y = -1, 1/rc = krc/ko.
Kinetic reference: channelB.kinetic (Eq. 5 with the Lorentz term, full diffuse condition Eq. 15, which is needed once B != 0 because the density is no longer constant)."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve


def lam_odd(m, ko, ke, p):
    """Eq. 12: lambda_m = (K + 3^-p) / (K + m^-p), K = 3^-p / (ko/ke - 1); lambda_3 = 1.  p = 0 gives 1."""
    m = np.asarray(m, float)
    if p == 0:
        return np.ones_like(m)
    K = 3.0**-p / (ko / ke - 1)
    return (K + 3.0**-p) / (K + m**-p)


def layer_functions(chi, ko, krc, ke=None, p=0, N=201):
    """Y0, Y1, Y2, T0, T1, T2 at the points chi (>= 0), for k = ko/rc = krc.  Eqs. 50-57.  Returns dict of arrays.
    N = largest odd harmonic kept (paper used 100; the p = 0, B = 0 case is checked against N = 201 in channel.py)."""
    m = np.arange(3, N + 1, 2)
    n = len(m)
    D = np.diag(lam_odd(m, ko, ke if ke else 1.0, p))
    Cm = np.diag(m.astype(float))
    off = 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    A = 0.5 * np.eye(n) - off
    A[0, 0] = 0.25                                      # a1 = a3
    Bm = 0.5 * np.eye(n) - off                          # b1 = 0
    Z = np.zeros((n, n))
    big = np.block([[A, Z], [Z, Bm]])
    rhs = np.block([[D, krc * Cm], [-krc * Cm, D]])
    w, V = np.linalg.eig(np.linalg.solve(big, rhs))
    s = np.sqrt(w.astype(complex))
    s = np.where(s.real < 0, -s, s)                     # decaying branch
    d = 1 + (3 * krc) ** 2
    a_f0 = 8 / (np.pi * (m + 2) * (m - 2)); b_f0 = np.zeros(n)
    e3 = np.eye(n)[0]
    walls = {"0": (a_f0, b_f0), "1": (e3 / d, 3 * krc / d * e3), "2": (9 / 4 * krc / d * e3, -0.75 / d * e3)}
    chi = np.atleast_1d(chi)
    E = np.exp(-np.outer(chi, s))
    out = {}
    for k, (a, b) in walls.items():
        c = np.linalg.solve(V, np.concatenate([a, b]))
        a3 = (E @ (V[0] * c)).real                      # a3(chi)
        b3pp = (E @ (V[n] * c * w)).real                # b3''(chi) = sum c lambda v exp
        out["Y" + k] = a3 / 2
        out["T" + k] = -0.25 * b3pp
    return out


def asymptotic(x, ke, ko, G, krc=0.0, p=0, N=201):
    """Velocity profile Eqs. 59, 64, 65, 66 and Hall field Eqs. 68, 70, 71, 72.  krc = ko/rc.  Returns dict.
    u_hyd, u (tomographic), hall (= -d mu/dx), hall_bulk (Lorentz part only, (2/rc) u)."""
    rc_inv = krc / ko
    t, c = np.tanh(1 / G), np.cosh(1 / G)
    ch, sh = np.cosh(2 * x / G) / c, np.sinh(2 * x / G) / c
    kB = ko / (1 + (3 * krc) ** 2)
    u0 = G**2 * (1 - ch)
    u2 = (64 / (15 * np.pi) * G * t + kB) * ch + kB / (2 * G) * (2 * x * sh - t * ch)
    sq = np.sqrt(ke * ko)
    Lc, Rc = (0.5 + x) / sq, (0.5 - x) / sq
    lf = layer_functions(np.concatenate([Lc, Rc]), ko, krc, ke, p, N)
    nx = len(x)
    S = lambda k: lf[k][:nx] + lf[k][nx:]
    uT = -2 * G * t * S("Y0") - 2 * ko * S("Y1")                               # Eq. 65
    u = u0 + ke * (u2 + uT)                                                    # Eq. 66
    hall_T = 2 * rc_inv * uT - 2 * S("T1") - 2 * G / ko * t * S("T0")          # Eq. 71 = -sqrt(ke) d mu3_T/dx ... as printed
    hall = 2 * rc_inv * (u0 + ke * u2) + ke * hall_T                           # Eq. 72
    return dict(u_hyd=u0, u=u, hall=hall, hall_bulk=2 * rc_inv * u, u2_bulk=u2, uT=uT)


def kinetic(ke, ko, G, krc=0.0, p=0, nx=300, nth=128):
    """Direct steady solve of Eq. 5 in the channel, full diffuse wall condition (Eq. 15).  Returns x, u_y(x), delta_mu(x), h."""
    rc_inv = krc / ko
    th = 2 * np.pi * (np.arange(nth) + 0.5) / nth
    dth = 2 * np.pi / nth
    x = np.linspace(-0.5, 0.5, nx)
    dx = x[1] - x[0]
    m = np.fft.fftfreq(nth, 1 / nth).astype(int)
    am = np.abs(m)
    lam = lam_odd(np.maximum(am, 1), ko, ke, p)
    rate = np.where(am % 2 == 0, 1 / ke, lam / ko)
    rate[am == 1] = 0
    rate = rate + ke / G**2
    rate[m == 0] = 1e-9                                   # fixes the arbitrary constant in h (charge is conserved: solvable)
    F = np.fft.fft(np.eye(nth), axis=0)
    M = np.fft.ifft(rate[:, None] * F, axis=0).real
    Dth = np.fft.ifft(1j * m[:, None] * F, axis=0).real   # d/dtheta
    cos = np.cos(th)

    def upwind():
        D = sp.lil_matrix((nx, nx))
        D[1, 1], D[1, 0] = 1 / dx, -1 / dx
        for i in range(2, nx):
            D[i, i], D[i, i - 1], D[i, i - 2] = 1.5 / dx, -2 / dx, 0.5 / dx
        return D.tocsr()
    Dp = upwind()
    P = sp.eye(nx, format="csr")[::-1]
    Dm = -(P @ Dp @ P)
    A = (sp.kron(Dp, sp.diags(np.where(cos > 0, cos, 0))) + sp.kron(Dm, sp.diags(np.where(cos < 0, cos, 0)))
         + sp.kron(sp.eye(nx), sp.csr_matrix(M + rc_inv * Dth))).tolil()          # + (1/rc) d/dtheta : Lorentz term (sign irrelevant for u)
    b = np.tile(2 * ke * np.sin(th), nx)
    for wall, inc in ((0, cos > 0), (nx - 1, cos < 0)):                            # left wall n = +x, right wall n = -x
        out = ~inc
        wgt = 0.5 * dth * np.abs(cos) * out
        for j in np.where(inc)[0]:
            row = wall * nth + j
            A.rows[row] = [row] + [wall * nth + k for k in np.where(out)[0]]
            A.data[row] = [1.0] + [-wgt[k] for k in np.where(out)[0]]
            b[row] = 0.0
    h = spsolve(A.tocsc(), b).reshape(nx, nth)
    return x, (h * np.sin(th)).mean(axis=1), h.mean(axis=1), h


def layer_integrals(ko, krc, ke=None, p=0, N=201):
    """I0, I1, I2 = int_0^inf Y_i dchi (exact sum over the decaying eigenmodes, same eigenproblem as layer_functions)."""
    m = np.arange(3, N + 1, 2)
    n = len(m)
    D = np.diag(lam_odd(m, ko, ke if ke else 1.0, p))
    Cm = np.diag(m.astype(float))
    off = 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    A = 0.5 * np.eye(n) - off
    A[0, 0] = 0.25
    Bm = 0.5 * np.eye(n) - off
    Z = np.zeros((n, n))
    w, V = np.linalg.eig(np.linalg.solve(np.block([[A, Z], [Z, Bm]]), np.block([[D, krc * Cm], [-krc * Cm, D]])))
    s = np.sqrt(w.astype(complex))
    s = np.where(s.real < 0, -s, s)
    d = 1 + (3 * krc) ** 2
    e3 = np.eye(n)[0]
    walls = [(8 / (np.pi * (m + 2) * (m - 2)), np.zeros(n)), (e3 / d, 3 * krc / d * e3), (9 / 4 * krc / d * e3, -0.75 / d * e3)]
    out = []
    for a, b in walls:
        cj = np.linalg.solve(V, np.concatenate([a, b]))
        out.append(float((V[0] * cj / s).sum().real) / 2)
    return tuple(out)

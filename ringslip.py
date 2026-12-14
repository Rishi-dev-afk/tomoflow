"""Per-wall slip read off the kinetic ring profile (PROJECT.md 'session 4', step 1(f)).  B = 0, p = 0, ring a < r < a + 1.
In the interior (more than ~7 layer widths from both walls) the kinetic current density j(r) = <sin p h> is the bulk solution:
    j = u0 + ke u2(g1) + c_in chi_in + c_out chi_out      (u0, u2 as in ring.theory; chi = homogeneous solutions of the bulk operator)
c_in, c_out are the slip corrections BEYOND the O(ke) slip g1 at the inner / outer wall (u at the wall = tsign * slip, tsign = -1 inner, +1 outer).
They are compared with ke^1.5 * g3 from hot.g3 (g3 per ke^1.5, along each wall's own tangent).
Usage: python ringslip.py run a ko G ke [nr nth]  (one kinetic solve, profile cached in ../scratch);  python ringslip.py fit a ko G ke
Everything here is diagnostic; nothing is adopted into the theory."""
import os, sys
import numpy as np
import ring, hot, constriction

SCR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scratch")
os.makedirs(SCR, exist_ok=True)


def fname(a, ko, G, ke, nr, nth):
    return os.path.join(SCR, f"prof_a{a}_ko{ko}_G{G}_ke{ke}_{nr}_{nth}.npy")


def get_profile(a, ko, G, ke, nr, nth):
    f = fname(a, ko, G, ke, nr, nth)
    if not os.path.exists(f):
        r, j = ring.kinetic(a, ke, ko=ko, G=G, nr=nr, nth=nth, profile=True)
        np.save(f, np.array([r, j]))
    return np.load(f)


def rich(h, v, p):
    """value at h -> 0 from three values at h[0] > h[1] > h[2] ... fixed order p, two-point Richardson on the last pair; returns the limit"""
    return v[-1] + (v[-1] - v[-2]) / ((h[-2] / h[-1])**p - 1)


def limit_profile(a, ko, G, ke, nths=(256, 384, 512), nr0=201):
    """Kinetic profile on the nr0 nodes extrapolated to nr -> inf and nth -> inf, procedure fixed in advance:
    nth: P(nr0, nth) for nths, fixed-order Richardson on the last two (order 2) -> limit; band = |order 1.5 - order 3|
    nr : Richardson (order 2) of P(., 128) over nr = 201, 401, 801 on the common nodes, added as a correction.
    Returns r, j_limit, band (max over nodes)."""
    P = {n: get_profile(a, ko, G, ke, nr0, n)[1] for n in nths}
    r = get_profile(a, ko, G, ke, nr0, nths[0])[0]
    h = [1.0 / n for n in nths]
    lims = [rich(h, [P[n] for n in nths], p) for p in (1.5, 2.0, 3.0)]
    jth = lims[1]
    band_th = np.abs(lims[0] - lims[2]).max() / 2
    Q = {nr: get_profile(a, ko, G, ke, nr, 128) for nr in (201, 401, 801)}
    q201, q401, q801 = Q[201][1], Q[401][1][::2], Q[801][1][::4]
    hr = [1 / 200, 1 / 400, 1 / 800]
    c2 = rich(hr, [q201, q401, q801], 2.0) - q201
    c15 = rich(hr, [q201, q401, q801], 1.5) - q201
    return r, jth + c2, band_th + np.abs(c2 - c15).max() / 2


def basis(a, ko, G, n=80):
    """Chebyshev bulk fields: u0, u2 (with the first-order slip g1), homogeneous solutions, wall data. Same operator as ring.theory."""
    z, D = constriction.cheb(n)
    r = a + 0.5 * (z + 1)
    D = 2 * D
    R = a + 0.5
    L = 0.25 * (D @ D + np.diag(1 / r) @ D - np.diag(1 / r**2)) - np.eye(n + 1) / G**2
    L[[0, n]] = np.eye(n + 1)[[0, n]]
    rhs = -R / r
    rhs[[0, n]] = 0
    u0 = np.linalg.solve(L, rhs)
    w = D @ u0 + u0 / r
    dw = D @ w
    g1 = {}
    for name, i, kappa, dn, tsign in (("outer", 0, -1 / (a + 1), -1, 1), ("inner", n, 1 / a, 1, -1)):
        g1[name] = (i, w[i], dn * dw[i], kappa, tsign, -32 / (15 * np.pi) * w[i] - ko * kappa * w[i] + ko / 4 * dn * dw[i])
    rhs2 = -ko / G**2 * (u0 / G**2 - R / r)
    for i, *_, tsign, g in g1.values():
        rhs2[i] = tsign * g
    u2 = np.linalg.solve(L, rhs2)
    chi = {}
    for name, i in (("outer", 0), ("inner", n)):
        b = np.zeros(n + 1)
        b[i] = 1.0
        chi[name] = np.linalg.solve(L, b)
    return z, r, u0, u2, chi, g1


def ev(z, vals, rr, a):
    """evaluate a Chebyshev-node field at radii rr"""
    c = np.linalg.solve(np.polynomial.chebyshev.chebvander(z, len(z) - 1), vals)
    return np.polynomial.chebyshev.chebval(2 * (rr - a) - 1, c)


def fit(a, ko, G, ke, nr, nth, width=7.0, verbose=True, limit=False):
    if limit:
        r, j, band = limit_profile(a, ko, G, ke)
        nr = nth = 0
    else:
        r, j = get_profile(a, ko, G, ke, nr, nth)
    z, rc, u0, u2, chi, g1 = basis(a, ko, G)
    d = width * np.sqrt(ke * ko)
    sel = (r > a + d) & (r < a + 1 - d)
    base = ev(z, u0 + ke * u2, r[sel], a)
    X = np.array([ev(z, chi["inner"], r[sel], a), ev(z, chi["outer"], r[sel], a)]).T
    c, res, *_ = np.linalg.lstsq(X, j[sel] - base, rcond=None)
    rms = np.sqrt(np.mean((X @ c - (j[sel] - base))**2))
    out = {}
    for k, name in enumerate(("inner", "outer")):
        i, sw, dnw, kappa, tsign, g = g1[name]
        pred = tsign * ke**1.5 * hot.g3(sw, dnw, kappa, ko)
        out[name] = (c[k], pred, rms)
    # layer flux: residual of the kinetic current density against the fitted bulk, integrated over the layer zone of each wall
    full = ev(z, u0 + ke * u2, r, a) + c[0] * ev(z, chi["inner"], r, a) + c[1] * ev(z, chi["outer"], r, a)
    rho = j - full
    flux = {}
    for name, lo, hi in (("inner", a, a + d), ("outer", a + 1 - d, a + 1)):
        m = (r >= lo) & (r <= hi)
        Jm = np.trapezoid(rho[m], r[m])
        i, sw, dnw, kappa, tsign, g = g1[name]
        B = 2 * kappa * sw - 0.5 * dnw
        Jp = tsign * ke**1.5 * np.sqrt(ko) * (hot.I0 * sw + ko * hot.I1 * B)
        flux[name] = (Jm, Jp)
    out["flux"] = flux
    if verbose:
        print(f"a={a} ko={ko} G={G} ke={ke} grid {nr}x{nth}: interior {sel.sum()} nodes, fit rms {rms:.2e}")
        for name in ("inner", "outer"):
            print(f"   {name}: layer flux J measured {flux[name][0]:+.3e}   predicted ke^1.5 (sqrt(ko) I0 A + ko^1.5 I1 B) {flux[name][1]:+.3e}   ratio {flux[name][0] / flux[name][1]:+.3f}")
        for name in ("inner", "outer"):
            cm, pred, _ = out[name]
            print(f"   {name}: measured slip correction (u at wall, beyond g1) {cm:+.3e}   ke^1.5 g3 predicted {pred:+.3e}   ratio {cm / pred:+.3f}")
    return out


if __name__ == "__main__":
    cmd = sys.argv[1]
    a, ko, G, ke = (float(x) for x in sys.argv[2:6])
    nr, nth = (int(x) for x in sys.argv[6:8]) if len(sys.argv) > 7 else (401, 128)
    if cmd == "run":
        get_profile(a, ko, G, ke, nr, nth)
    if cmd == "limit":
        fit(a, ko, G, ke, 0, 0, limit=True)
    else:
        fit(a, ko, G, ke, nr, nth)

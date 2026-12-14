"""Numerical tests of the three 1(c) hypotheses (PROJECT.md 'Constriction error'). Run: python hyptest.py [i|ii|iii]
(i)   response of the current to extra wall-slip terms, mirror and non-mirror walls; checks dQ = -(1/(4L)) oint w0 g ds (both walls).
(ii)  x-flux of the layer field through a VERTICAL section (nearest-point construction) against the J(x) used in Qdisp.
(iii) fits of error/ke against ke with and without a constant (O(ke) residual) term, data from extrap.py."""
import sys
import numpy as np
from scipy.optimize import brentq
import constriction, extrap
from channel import layer_Y, layer_integrals

L, ko, G = 2.0, 2.0, 2.0
K = 2 * np.pi / L


def cosine(a):
    return lambda x: (0.5 - 0.5 * a * (1 - np.cos(K * x)), -0.5 * a * K * np.sin(K * x), -0.5 * a * K**2 * np.cos(K * x))


def skew(a, b):
    """neck plus a second harmonic: no mirror section"""
    f = cosine(a)

    def g(x):
        h, hp, hpp = f(x)
        return h + b * np.sin(2 * K * x), hp + 2 * K * b * np.cos(2 * K * x), hpp - 4 * K**2 * b * np.sin(2 * K * x)
    return g


def test_i():
    for name, shape in (("mirror a=0.15", cosine(0.15)), ("non-mirror a=0.15 b=0.04", skew(0.15, 0.04))):
        for n in (48, 64):
            w = constriction.solve(L=L, ko=ko, G=G, nx=n, ny=40, shape=shape)["wall"]
            s, st, dx, root, ds, kap = w["s"], w["st"], w["dx"], w["root"], w["ds"], w["kappa"]
            # each wall uses its own vorticity and its own tangent (t = +x bottom, -x top); w0 is odd in y
            Db = lambda v: (dx @ v) / root
            Dt = lambda v: -(dx @ v) / root
            kb, kt = Db(kap), Dt(kap)
            terms = {"w (control)": (s, st), "kappa w (control)": (kap * s, kap * st),
                     "dw/ds": (Db(s), Dt(st)), "d(kappa w)/ds": (Db(kap * s), Dt(kap * st)), "kappa dw/ds": (kap * Db(s), kap * Dt(st)),
                     "d2w/ds2": (Db(Db(s)), Dt(Dt(st))), "kappa' dw/ds": (kb * Db(s), kt * Dt(st))}
            print(f"-- {name}, nx={n}")
            for t, (gb, gt) in terms.items():
                dQ = w["slip_response"](gb, gt)
                pred = -(ds @ (s * gb) + ds @ (st * gt)) / (4 * L)
                scale = (ds @ np.abs(s * gb) + ds @ np.abs(st * gt)) / (4 * L)
                parity = "allowed" if np.allclose(gt, -gb, atol=1e-3 * np.abs(gb).max()) else "forbidden" if np.allclose(gt, gb, atol=1e-3 * np.abs(gb).max()) else "?"
                print(f"   {t:18s} y-mirror {parity:9s} dQ {dQ:+.4e}  reciprocity {pred:+.4e}  diff {dQ - pred:+.1e}  |dQ|/scale {abs(dQ) / scale:.1e}")


def interp(x, v):
    c = np.fft.rfft(v) / len(v)
    c[1:] *= 2
    if len(v) % 2 == 0:
        c[-1] *= 0.5
    k = 2 * np.pi * np.arange(len(c)) / L
    return lambda z: np.real(np.exp(1j * np.multiply.outer(z, k)) @ c)


def vertical_flux(x0, a, ke, fs, fd, nq=200, chimax=14.0):
    """x-flux through x = x0 of the layer of the bottom wall y = -h(x), by nearest-point (normal) coordinates."""
    f = cosine(a)
    delta = np.sqrt(ke * ko)
    h0, hp0, _ = f(x0)
    zt, zw = np.polynomial.legendre.leggauss(nq)
    top = chimax * delta * np.sqrt(1 + hp0**2)
    ys = -h0 + 0.5 * top * (zt + 1)
    feet = []
    for y in ys:
        def eq(xf):
            h, hp, _ = f(xf)
            return (x0 - xf) + (y + h) * (-hp)
        guess = x0 - (y + h0) * hp0
        lo, hi = guess - 0.02, guess + 0.02
        while eq(lo) * eq(hi) > 0:
            lo, hi = lo - 0.02, hi + 0.02
        feet.append(brentq(eq, lo, hi, xtol=1e-14))
    feet = np.array(feet)
    h, hp, hpp = f(feet)
    root = np.sqrt(1 + hp**2)
    d = np.hypot(x0 - feet, ys + h)
    kap = hpp / root**3
    s, dnw = fs(feet), fd(feet)
    U = layer_Y(d / delta, 0) * s + ko * layer_Y(d / delta, 1) * (2 * kap * s - 0.5 * dnw)
    return ke * np.sum(0.5 * top * zw * U / root)


def test_ii():
    I0, I1 = layer_integrals()
    for a in (0.15, 0.05):
        base = constriction.solve(a=a, L=L, ko=ko, G=G, nx=32, ny=40)
        w, x = base["wall"], base["x"]
        fs, fd = interp(x, w["s"]), interp(x, w["dnw"])
        print(f"-- a={a}: dQ_sec = current change if the vertical-section flux replaces J in the shift solve")
        prev = None
        for ke in (0.0015625, 0.00078125, 0.000390625, 0.0001953125):
            delta = np.sqrt(ke * ko)
            J = ke * delta * (I0 * w["s"] + ko * I1 * (2 * w["kappa"] * w["s"] - 0.5 * w["dnw"]))
            Jv = np.array([vertical_flux(xx, a, ke, fs, fd) for xx in x])
            dJ = Jv - J
            dQ = w["shift_response"](dJ, dJ)
            rel = np.abs(dJ).max() / np.abs(J).max()
            Q = constriction.solve(a=a, L=L, ke=ke, ko=ko, G=G, nx=32, ny=40)["Qdisp"]
            order = "" if prev is None else f"  order in ke {np.log(prev / abs(dQ)) / np.log(2):.2f}"
            print(f"   ke={ke:.7g} max|dJ|/max|J| {rel:.2e}  dQ_sec/Q/ke {dQ / Q / ke:+.2e}{order}")
            prev = abs(dQ)


def test_iii():
    R = extrap.load()
    for a in (0.15, 0.05):
        kes = [0.0125 / 2**i for i in range(7)] if a == 0.15 else [0.00078125, 0.000390625, 0.0001953125]
        rows = [extrap.analyse(R, a, k) for k in kes]
        k = np.array(kes)
        r = np.array([q["ratio"] for q in rows])
        sig = np.array([max(q["dratio"], 0.01) for q in rows])
        print(f"-- a={a}: ke, error/ke:", ", ".join(f"{x:.3g}: {y:.3f}+-{z:.3f}" for x, y, z in zip(k, r, sig)))
        if a != 0.15:
            continue
        models = {"k^.5, k": (0.5, 1), "k^.5, k, k^1.5": (0.5, 1, 1.5), "1, k^.5, k": (0, 0.5, 1), "1, k^.5, k, k^1.5": (0, 0.5, 1, 1.5),
                  "1, k": (0, 1), "1, k, k^1.5": (0, 1, 1.5), "k^.5 lnk, k^.5, k": ("log", 0.5, 1)}
        for lo in (0, 2, 3):
            print(f"   window ke <= {k[lo]:.4g} ({len(k) - lo} points)")
            for name, pw in models.items():
                if len(k) - lo <= len(pw):
                    continue
                A = np.array([np.sqrt(k) * np.log(k) if p == "log" else k**p for p in pw]).T[lo:] / sig[lo:, None]
                c, *_ = np.linalg.lstsq(A, r[lo:] / sig[lo:], rcond=None)
                cov = np.linalg.inv(A.T @ A)
                chi2 = np.sum((A @ c - r[lo:] / sig[lo:])**2)
                const = f"  constant {c[0]:+.3f}+-{np.sqrt(cov[0, 0]):.3f}" if pw[0] == 0 else ""
                print(f"      [{name:18s}] chi2 {chi2:8.1f} / {len(k) - lo - len(pw)} dof{const}  coeffs {np.array2string(c, precision=3)}")


if __name__ == "__main__":
    for t in sys.argv[1:] or ["i", "ii", "iii"]:
        print(f"==== ({t})")
        {"i": test_i, "ii": test_ii, "iii": test_iii}[t]()

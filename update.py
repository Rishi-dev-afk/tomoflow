"""Re-run checks, rewrite the results block in PROJECT.md, log the pass, rebuild the zip.
Usage: python update.py ["what changed"]"""
import datetime, pathlib, re, shutil, sys
import numpy as np
import channel, constriction, kinetic2d, ring, shapes, ringB, channelB, kinetic2dB

root = pathlib.Path(__file__).resolve().parent
checks, rows = [], []


def check(name, value, limit):
    checks.append(f"- {'PASS' if value < limit else 'FAIL'}: {name} = {value:.2e} (limit {limit:.1e})")


r = constriction.solve(a=0.0, nx=8)
y, _, u = r["profile"](0)
check("flat walls, 2D theory vs analytic", np.abs(u - channel.asymptotic(y, 0.1, 2, 2)[1]).max(), 1e-8)
xf = np.linspace(-0.5, 0.5, 4001)
rd = constriction.solve(a=0.0, nx=8, ke=0.025, ny=48)["Qdisp"]
check("flat walls, bulk + layer-displacement current vs integrated channel.asymptotic, ke = 0.025 (relative)",
      abs(rd / np.trapezoid(channel.asymptotic(xf, 0.025, 2, 2)[1], xf) - 1), 2e-4)
x, uk = channel.kinetic(0.1, 2, 2)
ua = channel.asymptotic(x, 0.1, 2, 2)[1]
check("flat channel, theory vs kinetic (relative)", abs(np.trapezoid(ua - uk, x) / np.trapezoid(uk, x)), 0.015)
c, f = (kinetic2d.solve(0.15, nx=n, ny=m, nth=t) for n, m, t in ((32, 65, 48), (48, 129, 64)))
check("constriction kinetic grid change (relative)", abs(c["Q"].mean() / f["Q"].mean() - 1), 0.005)
fs, hs = kinetic2d.solve(0.15, ke=0.0125, nx=32, ny=129, nth=32), kinetic2d.solve_sym(0.15, ke=0.0125, nx=32, ny=65, nth=32)
check("half-domain kinetic (solve_sym) vs full solve, same nodes (relative)", abs(hs["Q"].mean() / fs["Q"].mean() - 1), 1e-8)
h2 = kinetic2d.solve_sym2(0.15, ke=0.0125, nx=32, ny=65, nth=32)
check("quarter-domain kinetic (solve_sym2, x and y mirrors) vs full solve, same nodes (relative)", abs(h2["Qmean"] / fs["Q"].mean() - 1), 1e-8)
wf = shapes.make("warp", 0.15)           # not even in x: solve_sym2 does not apply; needs the density gauge (kinetic2d._gauged)
wk = dict(ke=0.0125, nx=32, nth=32)
wfull, whalf = kinetic2d.solve(0, ny=65, shape=wf, **wk), kinetic2d.solve_sym(0, ny=33, shape=wf, **wk)
check("non-even wall shape (shapes.warp), solve_sym vs solve, same nodes (relative, max over x)", np.abs(whalf["Q"] / wfull["Q"] - 1).max(), 1e-8)
wmir = kinetic2d.solve_sym(0, ny=33, shape=lambda x: (lambda h, h1, h2: (h, -h1, h2))(*wf(2.0 - x)), **wk)
check("same shape mirrored in x, kinetic mean current (reciprocity, relative)", abs(wmir["Q"].mean() / whalf["Q"].mean() - 1), 1e-8)
check("ringB (krc = 0, p = 0) theory and kinetic vs ring.py, worst relative difference", ringB.check(), 1e-8)
_kf = dict(ke=0.0125, nx=24, ny=65, nth=32)
check("kinetic2dB.solve_B (krc = 0) vs kinetic2d.solve, same nodes (relative, mean current)",
      abs(kinetic2dB.solve_B(0.15, **_kf)["Q"].mean() / kinetic2d.solve(0.15, **_kf)["Q"].mean() - 1), 1e-8)
_xf = np.linspace(-0.5, 0.5, 4001)
_rf = constriction.solve(a=0.0, nx=8, ke=0.0125, ny=48, krc=1.0)["Qdisp"]
check("flat walls with field (krc = 1): constriction.solve bulk + layer-displacement current vs integrated channelB.asymptotic (relative)",
      abs(_rf / np.trapezoid(channelB.asymptotic(_xf, 0.0125, 2.0, 2.0, 1.0, 0)["u"], _xf) - 1), 1e-6)
_d = max(abs(channelB.layer_functions(np.array([0.0]), 2.0, kr, 0.0125, pp)[k][0] - v)
         for kr, pp in ((0.5, 0), (1.0, 0), (2.0, 0), (1.0, 4)) for k, v in (("Y1", 0.5 / (1 + 9 * kr**2)), ("Y2", 9 * kr / 8 / (1 + 9 * kr**2))))
check("layer functions at the wall: Y1(0) = 1/(2d), Y2(0) = 9 krc/(8 d), d = 1 + 9 krc^2 (consistency with the slip, Eq. 19c); max abs difference", _d, 1e-8)

def flat_err(ke, G):
    x, uk = channel.kinetic(ke, 2, G)
    return np.trapezoid(channel.asymptotic(x, ke, 2, G)[1] - uk, x) / np.trapezoid(uk, x)


check("flat channel G = 0.25, error ratio ke 0.00625 / 0.0125 (about 0.25 if error ~ ke^2)",
      flat_err(0.00625, 0.25) / flat_err(0.0125, 0.25), 0.4)

import hot


def flat_err_g3(ke):
    x, uk = channel.kinetic(ke, 2, 2, nx=3000, nth=64)
    return hot.flat_theory(ke, 2, 2)[1] / np.trapezoid(uk, x) - 1


check("flat channel with next-order slip (hot.py), error ratio ke 0.00625 / 0.0125 (ke^2: 0.25, ke^1.5: 0.35)",
      flat_err_g3(0.00625) / flat_err_g3(0.0125), 0.30)

import bulkroot
check("bulk decay rate: |delta + ke ko / (2 G^2)| / (ke ko / (2 G^2)), ke = 0.001, G = 0.5, ko = 2",
      abs(bulkroot.delta(0.001, 2, 0.5) + 0.001 * 2 / (2 * 0.25)) / (0.001 * 2 / (2 * 0.25)), 0.02)

ke = 0.0015625
A, B = (ring.kinetic(0.5, ke, nr=300, nth=n) for n in (256, 384))
K = B + 0.8 * (B - A)                  # extrapolate to infinite angular resolution
check("ring, |theory - kinetic| / ke", abs(ring.theory(0.5, ke)[0] - K) / ke, 1.0)

for ke in (0.1, 0.025, 0.00625):
    t = constriction.solve(a=0.15, ke=ke)
    k = kinetic2d.solve(0.15, ke=ke, nx=32, ny=129)["Q"].mean()
    rows.append(f"| {ke} | {k:.3f} | {t['Q']:.3f} | {t['Qdisp']:.3f} | {t['Q0']:.3f} |")

block = "\n".join([f"Generated {datetime.date.today()}", "", *checks, "",
                   "Constriction a = 0.15, ko = 2, G = 2, current:", "",
                   "| ke | kinetic (total current) | theory, bulk flux only | theory, bulk + layer displacement | hydrodynamic |", "|---|---|---|---|---|", *rows])
doc = root / "PROJECT.md"
text = re.sub(r"(<!-- AUTO:START -->).*?(<!-- AUTO:END -->)",
              lambda m: f"{m[1]}\n{block}\n{m[2]}", doc.read_text(), flags=re.S)
if len(sys.argv) > 1:
    text = text.rstrip() + f"\n- {datetime.date.today()}: {sys.argv[1]}\n"
doc.write_text(text)
shutil.rmtree(root / "__pycache__", ignore_errors=True)
shutil.make_archive(str(root.parent / root.name), "zip", root.parent, root.name)
print("\n".join(checks))

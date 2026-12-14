"""Separate wall curvature from width gradient in the constriction error. Resumable: rerun until DONE.
Varies depth a and period L at ke = 0.0125 and 0.00625 (ko = 2, G = 2). Neck curvature kappa = a k^2 / 2,
largest wall slope h' = a k / 2, k = 2 pi / L. Kinetic: nx = 24 L, ny = 193, nth = 32 (these reproduce the
nx = 48, ny = 257, nth = 64 current of a = 0.15, L = 2, ke = 0.00625 to 0.005%). Theory: nx = ny = 32.
Writes necklaw.csv: L, a, ke, kinetic, bulk, disp."""
import csv, os, sys, time
import numpy as np
import constriction, kinetic2d

path = "necklaw.csv"
cases = [(2.0, a) for a in (0.025, 0.05, 0.1, 0.15, 0.2)] + [(4.0, a) for a in (0.05, 0.1, 0.15, 0.2, 0.25)] \
        + [(1.0, a) for a in (0.0125, 0.025, 0.05)]
kes = (0.0125, 0.00625)
done = {}
if os.path.exists(path):
    done = {(float(r[0]), float(r[1]), float(r[2])): [float(v) for v in r] for r in csv.reader(open(path)) if r and r[0] != "L"}
else:
    csv.writer(open(path, "w")).writerow(["L", "a", "ke", "kinetic", "bulk", "disp"])
start = time.time()
for L, a in cases:
    for ke in kes:
        if (L, a, ke) in done:
            continue
        if time.time() - start > 230:
            raise SystemExit(f"partial: {len(done)} of {len(cases) * len(kes)}")
        k = kinetic2d.solve(a, ke=ke, L=L, nx=int(round(24 * L)), ny=193, nth=32)["Q"].mean()
        t = constriction.solve(a=a, L=L, ke=ke, nx=32, ny=32)
        row = [L, a, ke, k, t["Q"], t["Qdisp"]]
        csv.writer(open(path, "a")).writerow([f"{v:.7g}" for v in row])
        done[(L, a, ke)] = row
        print(f"L={L} a={a} ke={ke} done [{time.time() - start:.0f}s]", flush=True)
print("DONE")

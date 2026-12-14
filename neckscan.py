"""Constriction scan: theory vs kinetic current over ke for several neck depths a. Resumable.
Usage: python neckscan.py [a ...]   (default a = 0.15 0.05); writes neckscan.csv, prints a table at the end.
Kinetic: nx = 48, ny = 257, nth = 64 (converged to ~0.01% in the mean current at ke = 0.0016 and 0.00625, a = 0.15).
Theory: constriction.solve at nx = ny = 32. Columns: bulk = Q0 + ke Q2 (paper's O(ke) theory, bulk flux);
disp = bulk + O(ke^1.5) layer-displacement correction (see PROJECT.md; a diagnostic, not the paper's theory)."""
import csv, os, sys, time
import numpy as np
import constriction, kinetic2d

path = "neckscan.csv"
avals = [float(v) for v in sys.argv[1:]] or [0.15, 0.05]
kes = (0.1, 0.05, 0.025, 0.0125, 0.00625, 0.003125, 0.0015625)
head = ["a", "ke", "kinetic", "kin_neck", "kin_widest", "Q0", "bulk", "disp", "J_neck", "J_widest"]
done = {}
if os.path.exists(path):
    done = {(float(r[0]), float(r[1])): r for r in csv.reader(open(path)) if r and r[0] != "a"}
else:
    csv.writer(open(path, "w")).writerow(head)
start = time.time()
for a in avals:
    for ke in kes:
        if (a, ke) in done:
            continue
        if time.time() - start > 230:
            raise SystemExit(f"partial: {len(done)} of {len(avals) * len(kes)}")
        k = kinetic2d.solve(a, ke=ke, nx=48, ny=257, nth=64)
        t = constriction.solve(a=a, ke=ke, nx=32, ny=32)
        i = 16
        row = [a, ke, k["Q"].mean(), k["Q"][24], k["Q"][0], t["Q0"], t["Q"], t["Qdisp"],
               t["Jb"][i] + t["Jt"][i], t["Jb"][0] + t["Jt"][0]]
        csv.writer(open(path, "a")).writerow([f"{v:.6g}" for v in row])
        done[(a, ke)] = row
        print(f"a={a} ke={ke} done [{time.time() - start:.0f}s]", flush=True)

print("a      ke        kinetic   bulk err%   disp err%   (error = theory/kinetic - 1)")
for a in avals:
    for ke in kes:
        r = [float(v) for v in done[(a, ke)]]
        print(f"{a:<6} {ke:<9} {r[2]:.5f}   {100*(r[6]/r[2]-1):+8.2f}   {100*(r[7]/r[2]-1):+8.2f}")
print("DONE")

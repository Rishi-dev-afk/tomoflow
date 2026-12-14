"""Smaller ke in the constriction (a = 0.15 and 0.05, L = 2, ko = G = 2), with the kinetic grid convergence
recorded row by row. Resumable: rerun until DONE. Writes lowke.csv: a, ke, nx, ny, nth, kinetic, bulk, disp.
Kinetic convergence is judged from the rows themselves (nx and ny varied separately, see PROJECT.md)."""
import csv, os, time
import constriction, kinetic2d

path = "lowke.csv"
plan = {0.00078125: [(48, 385), (64, 385), (80, 385), (48, 513)],
        0.000390625: [(48, 513), (64, 513), (48, 769)]}
avals = (0.15, 0.05)
done = set()
if os.path.exists(path):
    done = {(float(r[0]), float(r[1]), int(r[2]), int(r[3])) for r in csv.reader(open(path)) if r and r[0] != "a"}
else:
    csv.writer(open(path, "w")).writerow(["a", "ke", "nx", "ny", "nth", "kinetic", "bulk", "disp"])
start = time.time()
for a in avals:
    for ke, grids in plan.items():
        t = None
        for nx, ny in grids:
            if (a, ke, nx, ny) in done:
                continue
            if time.time() - start > 150:
                raise SystemExit("partial; rerun")
            k = kinetic2d.solve(a, ke=ke, nx=nx, ny=ny, nth=32)["Q"].mean()
            t = t or constriction.solve(a=a, ke=ke, nx=32, ny=32)
            csv.writer(open(path, "a")).writerow([a, ke, nx, ny, 32, f"{k:.7g}", f"{t['Q']:.7g}", f"{t['Qdisp']:.7g}"])
            print(f"a={a} ke={ke} grid {nx}x{ny}: kinetic {k:.6f} [{time.time() - start:.0f}s]", flush=True)
print("DONE")

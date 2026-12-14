"""One kinetic constriction solve with solve_sym2 (both mirror symmetries), resumable across shell calls.
Usage: python run2.py a ke nx ny [nth] [ko] [G] [budget_s]; ny counts wall-to-centreline nodes (full-equivalent 2 ny - 1).
Rerun the same command until it prints DONE; the GMRES state is kept in ../scratch (outside the zip).
On completion appends to lowke2.csv: a, ke, ko, G, nx, ny_half, nth, kinetic (period mean), Q spread, iterations, theory bulk, theory disp.
Each case should be run in a fresh process (memory)."""
import csv, os, resource, sys, time
import numpy as np
import constriction, kinetic2d

a, ke, nx, ny = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
nth = int(sys.argv[5]) if len(sys.argv) > 5 else 32
ko = float(sys.argv[6]) if len(sys.argv) > 6 else 2.0
G = float(sys.argv[7]) if len(sys.argv) > 7 else 2.0
budget = float(sys.argv[8]) if len(sys.argv) > 8 else 240.0
os.makedirs("../scratch", exist_ok=True)
tag = f"../scratch/s2_{a}_{ke}_{ko}_{G}_{nx}_{ny}_{nth}.npz"
x0, iters0 = None, 0
if os.path.exists(tag):
    st = np.load(tag)
    x0, iters0 = st["z"], int(st["iters"])
r = kinetic2d.solve_sym2(a, ke=ke, ko=ko, G=G, nx=nx, ny=ny, nth=nth, x0=x0, budget=budget)
iters0 += r["iters"]
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
print(f"a={a} ke={ke} ko={ko} G={G} nx={nx} ny_half={ny} nth={nth}: Qmean {r['Qmean']:.7f} iters {iters0} "
      f"t_fact {r['t_fact']:.0f}s peak {peak:.0f} MB converged {r['info'] == 0}", flush=True)
if r["info"] == 0:
    t = constriction.solve(a=a, ke=ke, ko=ko, G=G, nx=32, ny=32)
    path = "lowke2.csv"
    new = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["a", "ke", "ko", "G", "nx", "ny_half", "nth", "kinetic", "Qspread", "iters", "bulk", "disp", "peak_MB"])
        w.writerow([a, ke, ko, G, nx, ny, nth, f"{r['Qmean']:.8g}", f"{r['Q'].max() / r['Q'].min() - 1:.3g}", iters0,
                    f"{t['Q']:.7g}", f"{t['Qdisp']:.7g}", f"{peak:.0f}"])
    if os.path.exists(tag):
        os.remove(tag)
    print("DONE")
else:
    np.savez(tag, z=r["z"], iters=iters0)
    print("partial; rerun")

"""ko and G dependence of the constriction leftover (task 1a). Resumable: rerun until DONE.
Geometries (L, a): (2, 0.05), (2, 0.15), (4, 0.2). (4, 0.2) has the same neck curvature as (2, 0.05)
(kappa = a k^2 / 2 = 0.247) but twice the largest wall slope, so the pair separates slope from curvature.
(ko, G) = (2, 2) baseline, ko = 0.5, 1, 4 at G = 2, G = 1, 4 at ko = 2. ke = 0.0125, 0.00625, 0.003125.
Kinetic: nx = 24 L, ny = 193 (257 at ke = 0.003125), nth = 32 (the necklaw grid). Theory nx = ny = 32.
Rows after the first 24 use kinetic2d.solve_sym (same nodes, identical to 2e-10).
Each row also stores flat-channel references (a = 0, same solvers): width 1 (flat1) and the neck width
W = 1 - 2a (flatW, computed as width 1 with ke/W, ko/W, G/W; relative errors are scale invariant).
Writes kogscan.csv."""
import csv, os, time
import constriction, kinetic2d

path = "kogscan.csv"
geoms = [(2.0, 0.05), (2.0, 0.15), (4.0, 0.2)]
combos = [(2.0, 2.0), (0.5, 2.0), (1.0, 2.0), (4.0, 2.0), (2.0, 1.0), (2.0, 4.0)]
kes = (0.0125, 0.00625, 0.003125)
head = ["L", "a", "ko", "G", "ke", "kinetic", "bulk", "disp", "flat1_kin", "flat1_th", "flatW_kin", "flatW_th"]
done = set()
if os.path.exists(path):
    done = {tuple(float(v) for v in r[:5]) for r in csv.reader(open(path)) if r and r[0] != "L"}
else:
    csv.writer(open(path, "w")).writerow(head)


def flat(ke, ko, G, ny):
    k = kinetic2d.solve_sym(0.0, ke=ke, ko=ko, G=G, nx=8, ny=(ny + 1) // 2, nth=32)["Q"].mean()
    return k, constriction.solve(a=0.0, ke=ke, ko=ko, G=G, nx=8, ny=48)["Qdisp"]


start = time.time()
for ke in kes:
    for ko, G in combos:
        for L, a in geoms:
            key = (L, a, ko, G, ke)
            if key in done:
                continue
            if time.time() - start > 170:
                raise SystemExit(f"partial: {len(done)} of {len(geoms) * len(combos) * len(kes)}")
            ny = 193 if ke > 0.005 else 257
            k = kinetic2d.solve_sym(a, ke=ke, ko=ko, G=G, L=L, nx=int(round(24 * L)), ny=(ny + 1) // 2, nth=32)["Q"].mean()
            t = constriction.solve(a=a, L=L, ke=ke, ko=ko, G=G, nx=32, ny=32)
            W = 1 - 2 * a
            row = [L, a, ko, G, ke, k, t["Q"], t["Qdisp"], *flat(ke, ko, G, ny), *flat(ke / W, ko / W, G / W, ny)]
            csv.writer(open(path, "a")).writerow([f"{v:.8g}" for v in row])
            done.add(key)
            print(f"L={L} a={a} ko={ko} G={G} ke={ke} [{time.time() - start:.0f}s]", flush=True)
print("DONE")

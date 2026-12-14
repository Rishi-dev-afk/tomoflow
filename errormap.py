"""Map the theory's current error in ring channels. Resumable: rerun until it prints DONE.
Usage: python errormap.py [G]   (default G = 2 -> errormap.csv; other G -> errormap_G<G>.csv)"""
import csv, os, sys, time
import numpy as np
import ring

radii, kos, kes = (0.25, 0.5, 1.0, 3.0, 10.0), (0.5, 2.0), (0.1, 0.05, 0.025, 0.0125, 0.00625)
G = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
path = "errormap.csv" if G == 2.0 else f"errormap_G{G:g}.csv"
done = {}
if os.path.exists(path):
    done = {tuple(map(float, r[:3])): float(r[3]) for r in csv.reader(open(path))}
start = time.time()
for a in radii:
    for ko in kos:
        for ke in kes:
            if (a, ko, ke) in done:
                continue
            if time.time() - start > 250:
                raise SystemExit(f"partial: {len(done)} of 50")
            A, B = (ring.kinetic(a, ke, ko=ko, G=G, nr=200, nth=n) for n in (192, 256))
            K = B + (B - A) * 192**2 / (256**2 - 192**2)
            done[a, ko, ke] = err = 100 * (ring.theory(a, ke, ko=ko, G=G)[0] - K) / K
            csv.writer(open(path, "a")).writerow([a, ko, ke, f"{err:.3f}"])

print(f"current error of theory, % (G = {G:g})\ninner radius  ko   " + "  ".join(f"ke={k}" for k in kes) + "   largest ke within 5%")
for a in radii:
    for ko in kos:
        e = [done[a, ko, k] for k in kes]
        ok = "none tested"
        for i, k in enumerate(kes):
            if all(abs(v) <= 5 for v in e[i:]):
                ok = k
                break
        print(f"{a:<13}{ko:<5}" + "  ".join(f"{v:7.1f}" for v in e) + f"   {ok}")
print("DONE")

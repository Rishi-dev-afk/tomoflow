"""Flat-channel theory error vs ke over a grid of G and ko; fits err = c15 ke^1.5 + c2 ke^2.
Resumable (flatscan.csv). Usage: python fitflat.py   (rerun until it prints DONE)"""
import csv, os, time
import numpy as np
import channel

Gs, kos = (0.25, 0.35, 0.5, 0.7, 1.0), (0.5, 1.0, 2.0, 4.0)
kes_fit = (0.025, 0.0125, 0.00625, 0.003125, 0.0015625)
kes = (0.2, 0.1, 0.05) + kes_fit
path = "flatscan.csv"
done = {}
if os.path.exists(path):
    done = {tuple(map(float, r[:3])): float(r[3]) for r in csv.reader(open(path))}
start = time.time()
for G in Gs:
    for ko in kos:
        for ke in kes:
            if (G, ko, ke) in done:
                continue
            if time.time() - start > 240:
                raise SystemExit(f"partial: {len(done)} of {len(Gs)*len(kos)*len(kes)}")
            x, uk = channel.kinetic(ke, ko, G, nx=900, nth=64)
            ua = channel.asymptotic(x, ke, ko, G)[1]
            done[G, ko, ke] = e = np.trapezoid(ua - uk, x) / np.trapezoid(uk, x)
            csv.writer(open(path, "a")).writerow([G, ko, ke, f"{e:.6e}"])

print("fit err = c15 ke^1.5 + c2 ke^2 over ke = 0.025 ... 0.0015625; rms = relative misfit")
print("G      ko    c15      c2     rms")
for G in Gs:
    for ko in kos:
        k = np.array(kes_fit)
        e = np.array([done[G, ko, v] for v in kes_fit])
        A = np.c_[k**1.5, k**2] / np.abs(e)[:, None]
        c, *_ = np.linalg.lstsq(A, np.sign(e), rcond=None)
        rms = np.sqrt(np.mean((A @ c - np.sign(e))**2))
        print(f"{G:<6}{ko:<5}{c[0]:8.2f}{c[1]:9.1f}{rms:8.3f}")
print("\nmeasured: largest ke with |error| <= 5% at it and at every smaller ke tested (flat channel, kinetic nx=900, nth=64)")
print("G      " + "  ".join(f"ko={ko:<4}" for ko in kos))
for G in Gs:
    row = []
    for ko in kos:
        ok = None
        for i, ke in enumerate(kes):
            if all(abs(done[G, ko, v]) <= 0.05 for v in kes[i:]):
                ok = ke
                break
        row.append("none" if ok is None else f"{ok:g}")
    print(f"{G:<7}" + "  ".join(f"{r:<8}" for r in row))
print("DONE")

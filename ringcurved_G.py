"""Session 6, step (n): sensitivity of step (k) to the first-order G term of the identity (g0.py: R = 1 + kappa N (2 - 1/(kappa G)^2)), which layer.py omits.
Inner-wall curved block multiplied by R_G / (1 + 2 kappa N) (first-order factor, applied at every ke; outer wall unchanged). Sensitivity only, not a derivation at finite kappa delta."""
import numpy as np, g0, ringcurved as rc
orig = rc.wall_blocks
def patched(a, ko, G, ke, wall, variant, C, g1, m=rc.M, n=rc.NG):
    flat, curved, kd, Lc, ts = orig(a, ko, G, ke, wall, variant, C, g1, m, n)
    if wall == "inner":
        p = g0.predict(a, ko, G, ke)
        curved = curved * p["R"] / (1 + 2 * p["kN"])
    return flat, curved, kd, Lc, ts
if __name__ == "__main__":
    C = rc.cache()
    for lab in ("without G term (step k)", "with G term"):
        rc.wall_blocks = patched if lab == "with G term" else orig
        rows = rc.analyse("def", C=C)
        print("==", lab)
        for r in rows:
            if r["case"][2] < 1.0 or r["case"][0] <= 1.0 and r["case"][1] == 2.0:
                c = r["new"][2]
                print("   ", r["case"], f"missing new {c[0]:+.2f} +-{c[1]:.2f}  missing/block {c[0] / r['block']:+.3f}")
        rc.pooled_report(rows, "all points")
        rc.pooled_report(rc.analyse("def", mask_mode="unflagged", C=C), "unflagged only")

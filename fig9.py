"""Session 6: reproduces the paper's Fig. 9 (channel conductance error, ko = 2, G -> infinity (G = 100 here), p = 4) with channelB.  python fig9.py [nx nth]"""
import sys, time, numpy as np, channelB as cb
nx, nth = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (300, 128)
G, ko = 100.0, 2.0
print(f"nx = {nx}, nth = {nth}, G = {G}, ko = {ko}, p = 4;  dG = (asymptotic - kinetic)/kinetic of the channel current")
for irc in (0.0, 0.1):
    for ke in (0.4, 0.2, 0.1, 0.05, 0.025):
        t = time.time()
        x, u, dm, h = cb.kinetic(ke, ko, G, krc=ko * irc, p=4, nx=nx, nth=nth)
        a = cb.asymptotic(x, ke, ko, G, krc=ko * irc, p=4)
        c, ca = np.trapezoid(u, x), np.trapezoid(a['u'], x)
        print(f"  1/rc = {irc:4.2f}  ke = {ke:6.3f}:  dG = {100 * (ca - c) / c:+8.3f}%   (kinetic {c:.5f}, {time.time() - t:.0f} s)", flush=True)

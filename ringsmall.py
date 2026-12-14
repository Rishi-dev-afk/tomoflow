"""Ring theory error at smaller ke, angle-extrapolated (nth = 256, 384; second order), a = 0.25.
Usage: python ringsmall.py ko G"""
import sys, time, numpy as np, ring
ko, G = float(sys.argv[1]), float(sys.argv[2]); a = 0.25
prev = None
for ke in (0.00625, 0.003125, 0.0015625):
    t = time.time()
    A, B = (ring.kinetic(a, ke, ko=ko, G=G, nr=300, nth=n) for n in (256, 384))
    K = B + 0.8 * (B - A)
    e = 100 * (ring.theory(a, ke, ko=ko, G=G)[0] - K) / K
    print(f"ko={ko} G={G} ke={ke}: err {e:+.3f}%  (nth256 vs 384 differ by {100*abs(A-B)/B:.3f}%)  "
          f"slope {'' if prev is None else f'{np.log2(prev/e):.2f}'}  [{time.time()-t:.0f}s]", flush=True)
    prev = e

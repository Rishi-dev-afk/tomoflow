"""Step 1(a) (2026-12-12): is the first-order tomographic layer (cosine-mode functions f0, f1 of hot.coefficients) continuous in angle at the wall near grazing (theta = pi/2)?
Same eigen-decomposition as hot.coefficients (modes m = 3, 5, ..., N; a1 = a3 enforced by the corner entry).  f_i(theta, chi) = a1 cos(theta) + sum_m a_m cos(m theta),
a(chi) = V exp(-sqrt(w) chi) V^-1 wall.  `python grazing.py` prints values and finite-difference slopes near theta = pi/2 at chi = 0 and small chi for N = 401 and 801.  Diagnostic only."""
import numpy as np


def setup(N):
    m = np.arange(3, N + 1, 2)
    n = len(m)
    A = 0.5 * np.eye(n) - 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    A[0, 0] = 0.25
    w, V = np.linalg.eig(np.linalg.inv(A))
    return m, w.real, V.real


def f(theta, chi, which, N):
    m, w, V = setup(N)
    wall = 8 / (np.pi * (m + 2) * (m - 2)) if which == 0 else np.eye(len(m))[0]
    a = V @ (np.exp(-np.sqrt(w) * chi) * np.linalg.solve(V, wall))
    th = np.atleast_1d(theta)
    return np.cos(np.outer(th, np.r_[1, m])) @ np.r_[a[0], a]


if __name__ == "__main__":
    for which in (0, 1):
        print(f"--- f{which}  (wall data {'8/(pi (m+2)(m-2))' if which == 0 else 'unit m = 3'})")
        for N in (401, 801):
            for chi in (0.0, 1e-3, 1e-2):
                eps = np.array([0.2, 0.1, 0.05, 0.02, 0.01])
                lo = f(np.pi / 2 - eps, chi, which, N)      # approach from theta < pi/2
                print(f"  N={N} chi={chi:<6g} f(pi/2 - eps) eps = .2 .1 .05 .02 .01: " + " ".join(f"{v:+.5f}" for v in lo)
                      + "   slope df/dtheta at pi/2 - eps: " + " ".join(f"{(f(np.pi/2-e+1e-4, chi, which, N)[0]-f(np.pi/2-e-1e-4, chi, which, N)[0])/2e-4:+.4f}" for e in eps))

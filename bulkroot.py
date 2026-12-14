"""Exact hydrodynamic decay rate kappa of the bulk (no walls), straight channel, p = 0, B = 0.
Modes sin(m theta), h ~ exp(-kappa x):  Gamma_m b_m = (kappa/2)(b_{m-1} + b_{m+1}), b_0 = 0.
Gamma_1 = ke/G^2, even m: 1/ke + ke/G^2, odd m >= 3: 1/ko + ke/G^2. Leading theory: kappa = 2/G."""
import numpy as np
from scipy.linalg import eig


def kappa(ke, ko, G, N=400):
    m = np.arange(1, N + 1)
    gam = np.where(m % 2 == 0, 1 / ke, np.where(m == 1, 0.0, 1 / ko)) + ke / G**2
    T = 0.5 * (np.eye(N, k=1) + np.eye(N, k=-1))
    w = eig(np.diag(gam), T, right=False)
    w = w[np.isfinite(w)]
    r = w[(np.abs(w.imag) < 1e-9 * np.abs(w)) & (w.real > 0)].real
    return r.min()


def delta(ke, ko, G, **kw):
    return kappa(ke, ko, G, **kw) * G / 2 - 1


if __name__ == "__main__":
    print("convergence in N, ke=0.025 ko=2 G=0.5:", [f"{delta(0.025, 2, 0.5, N=n):.8f}" for n in (100, 200, 400)])
    print("delta vs predicted -ke ko/(2G^2) at small ke:")
    for G, ko in ((0.5, 2.0), (1.0, 2.0), (0.25, 1.0)):
        for ke in (0.002, 0.001):
            print(f"G={G} ko={ko} ke={ke}: delta {delta(ke, ko, G):+.6f}  predicted {-ke*ko/(2*G**2):+.6f}")

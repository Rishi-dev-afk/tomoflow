"""Step g0 (PROJECT.md session 5): first-order-in-kappa-delta correction to the ring identity behind P_T(0) = -kappa J.  B = 0, p = 0, inner wall.
With n = distance from the wall, N = int n h1L dn / int h1L dn, expanding eps' = (4 h1 - 3 eps)/r - 2 dh2/ke and dh2' + 2 dh2/r = -2 ke h1L / G^2:
    R = eps^L(0) / (-4 kappa int h1L) = 1 + kappa N (2 - 1/(kappa G)^2) + O((kappa delta)^2)
      (parts: 1/r variation -kappa N, -3 kappa eps term +3 kappa N, dh2 term -N/(kappa G^2))
N = sqrt(ke ko) (M0 A + ko M1 B) / (I0 A + ko I1 B), M_i = int chi Y_i dchi (leading layer functions, exact from the eigen-decomposition).
usage: python g0.py"""
import numpy as np
import channel, ringslip as rs


def moments(N=801):
    m = np.arange(3, N + 1, 2)
    n = len(m)
    A = 0.5 * np.eye(n) - 0.25 * (np.eye(n, k=1) + np.eye(n, k=-1))
    A[0, 0] = 0.25
    w, V = np.linalg.eig(np.linalg.inv(A))
    w, V = w.real, V.real
    out = []
    for wall in (8 / (np.pi * (m + 2) * (m - 2)), np.eye(n)[0]):
        c = np.linalg.solve(V, wall)
        out.append([0.5 * np.sum(V[0] * c / w**p) for p in (0.5, 1.0)])   # int Y, int chi Y
    return out   # [[I0, M0], [I1, M1]]


def predict(a, ko, G, ke):
    (I0, M0), (I1, M1) = moments()
    i, s, dnw, kappa, tsign, g = rs.basis(a, ko, G)[5]["inner"]
    B = 2 * kappa * s - 0.5 * dnw
    N = np.sqrt(ke * ko) * (M0 * s + ko * M1 * B) / (I0 * s + ko * I1 * B)
    return dict(kd=kappa * np.sqrt(ke * ko), kN=kappa * N, R=1 + kappa * N * (2 - 1 / (kappa * G)**2))


if __name__ == "__main__":
    for N in (201, 401, 801, 1601):
        print("N", N, "[[I0, M0], [I1, M1]] =", np.round(moments(N), 6).tolist())
    for Y in (0, 1):
        chi = np.array([0, .25, .5, 1, 2, 3, 4, 6, 8])
        print(f"Y{Y} at chi", chi.tolist(), np.round(channel.layer_Y(chi, Y), 5).tolist())
    for c in ((0.5, 4, 2, 0.001), (0.5, 4, 2, 0.0007), (0.5, 1, 2, 0.004), (0.5, 1, 2, 0.002), (0.5, 1, 2, 0.001), (0.5, 2, 2, 0.002), (2, 1, 2, 0.002)):
        p = predict(*c)
        print(f"a={c[0]} ko={c[1]} G={c[2]} ke={c[3]}: kappa*delta {p['kd']:.3f}  kappa*N {p['kN']:+.4f}  R {p['R']:.3f}  4R {4 * p['R']:.3f}")

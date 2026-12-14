"""Scan of the effective kappa-J coefficient from the kinetic ring slip (PROJECT.md session 4).  python ringslip_scan.py a ko G ke [ke ...]
Per case: kinetic profile limit (nth 256/384/512 at nr 201, nr correction from 201/401/801 at nth 128; see ringslip.limit_profile), interior fit,
c_eff = (slip_meas - g3 non-kappaJ part) / (kappa J), with J predicted and measured.  Diagnostic only."""
import sys, numpy as np, ringslip as rs, hot
a, ko, G = (float(x) for x in sys.argv[1:4])
for ke in (float(x) for x in sys.argv[4:]):
    for nr in (201, 401, 801): rs.get_profile(a, ko, G, ke, nr, 128)
    for nth in (256, 384, 512): rs.get_profile(a, ko, G, ke, 201, nth)
    out = rs.fit(a, ko, G, ke, 0, 0, limit=True, verbose=False)
    z, rc, u0, u2, chi, g1 = rs.basis(a, ko, G)
    i, sw, dnw, kappa, tsign, g = g1["inner"]
    B = 2 * kappa * sw - 0.5 * dnw
    flat = tsign * ke**1.5 * 4 / np.sqrt(ko) * (hot.C0 * sw + ko * hot.C1 * B)
    Jm, Jp = out["flux"]["inner"]
    sm, sp_, rms = out["inner"]
    print(f"a={a} ko={ko} G={G} ke={ke}: J ratio {Jm/Jp:.3f} slip ratio {sm/sp_:.3f} c_eff(J_pred) {(sm-flat)/(kappa*Jp):.3f} c_eff(J_meas) {(sm-flat)/(kappa*Jm):.3f} flat share {flat/sp_:.3f} fit rms {rms:.1e}", flush=True)

"""Clean entry points on top of the verified solvers (session 6). Thin wrappers only: no new physics, nothing here changes channel.py, ring.py, constriction.py.
Scope (zero magnetic field, p = 0, diffuse walls) is the scope of PROJECT.md. Every result carries a `validity` block built from the error maps recorded there:
 channel: lookup of the measured 5% table (flatscan.csv, PROJECT.md 'Straight-channel validity'), conservative: the smaller ke of the neighbouring grid cells;
 ring:    the EMPIRICAL rule ke ko / a <= 0.025 and ke ko / G^2 <= 0.4 (fitted on the 150 error-map points, held out at 3 points; about 2x conservative);
 constriction: no validated rule (one comparison, 4.5% at ke = 0.025, a = 0.15, ko = G = 2); a warning only.
Lengths are in units of the device width (ring: width 1, a = inner radius; constriction: width 1 at the widest, period L)."""
import numpy as np
import channel, channelB, ring, constriction, ringB, shapes

# measured: largest tested ke with |error| <= 5% at it and at every smaller ke (0.2 = 'at least 0.2'); rows G, columns ko
_G = [0.25, 0.35, 0.5, 0.7, 1.0]
_KO = [0.5, 1.0, 2.0, 4.0]
_KE5 = np.array([[0.05, 0.025, 0.0125, 0.00625], [0.2, 0.05, 0.025, 0.0125], [0.2, 0.1, 0.05, 0.0125], [0.1, 0.2, 0.1, 0.025], [0.1, 0.2, 0.2, 0.05]])


def _check(name, ok, msg, out):
    out["checks"].append({"rule": name, "ok": bool(ok), "message": msg})


def channel_validity(ke, ko, G):
    out = {"model": "straight channel, p = 0, B = 0", "source": "flatscan.csv table, measured against the kinetic solver", "checks": []}
    if G < _G[0] or G > 1.0 or ko < _KO[0] or ko > _KO[-1]:
        _check("table range", False, f"G = {G}, ko = {ko} outside the tested range G 0.25-1, ko 0.5-4: no validity information (G >= 1 is the paper's own regime)", out)
        out["within_5pct"] = None if G > 1.0 else False
        return out
    gi = np.searchsorted(_G, G); gs = sorted({max(gi - 1, 0), min(gi, len(_G) - 1)})
    ki = np.searchsorted(_KO, ko); ks = sorted({max(ki - 1, 0), min(ki, len(_KO) - 1)})
    lim = _KE5[np.ix_(gs, ks)].min()
    ok = ke <= lim
    _check("5% table", ok, f"largest ke with error <= 5% in the neighbouring cells is {lim} (0.2 means at least 0.2); you asked ke = {ke}", out)
    out["within_5pct"] = bool(ok)
    return out


def ring_validity(a, ke, ko, G):
    out = {"model": "ring channel, width 1, p = 0, B = 0", "source": "empirical rule from 150 error-map points (not derived)", "checks": []}
    x1, x2 = ke * ko / a, ke * ko / G**2
    _check("ke ko / a <= 0.025", x1 <= 0.025, f"ke ko / a = {x1:.4f}; error is roughly 90 ke ko / a percent for a <= 1", out)
    _check("ke ko / G^2 <= 0.4", x2 <= 0.4, f"ke ko / G^2 = {x2:.4f}", out)
    out["within_5pct"] = bool(x1 <= 0.025 and x2 <= 0.4)
    out["estimated_error_percent"] = None if a > 1 else round(90 * x1, 2)
    return out


def channel_validity_B(ke, ko, G, inv_rc, p):
    out = {"model": "straight channel with magnetic field and/or p = 4 (channelB.py)", "source": "paper Fig. 6 profiles and Fig. 9 error reproduced once (G -> infinity, ko = 2, p = 4); no table like the B = 0 one", "checks": [], "within_5pct": None}
    _check("unvalidated table", False, "No measured 5% table for B != 0 or p = 4. Measured at G = 100, ko = 2, p = 4 (PROJECT.md session 6): channel-current error -3.8% at ke = 0.2 and -12.3% at 0.4 for 1/rc = 0; -0.7% and -5.8% for 1/rc = 0.1; below 0.3% for ke <= 0.05. Outside those parameters: no information.", out)
    return out


def channel_solve(ke, ko, G, n=201, inv_rc=0.0, p=0):
    """inv_rc = L / R_c (magnetic field, scaled); p = 0 (constant odd rates) or 4 (Eq. 12 of the paper). B = 0 and p = 0 uses channel.py unchanged."""
    x = np.linspace(-0.5, 0.5, n)
    if inv_rc == 0 and p == 0:
        u0, u = channel.asymptotic(x, ke, ko, G)
        return {"y": x, "u_hydrodynamic": u0, "u_tomographic": u, "current": float(np.trapezoid(u, x)), "current_hydrodynamic": float(np.trapezoid(u0, x)),
                "validity": channel_validity(ke, ko, G)}
    a = channelB.asymptotic(x, ke, ko, G, krc=ko * inv_rc, p=p)
    return {"y": x, "u_hydrodynamic": a["u_hyd"], "u_tomographic": a["u"], "hall_field": a["hall"], "current": float(np.trapezoid(a["u"], x)),
            "current_hydrodynamic": float(np.trapezoid(a["u_hyd"], x)), "validity": channel_validity_B(ke, ko, G, inv_rc, p)}


def ring_validity_B(a, ke, ko, G, inv_rc, p):
    """Measured only at a = 1, ko = G = 2 (PROJECT.md 'Session 7, step 2', ringBscan.csv): theory error against the converged kinetic limit
    (krc = ko / rc): krc = 1: +0.6% (ke 0.025), +0.16% (0.0125), <= 0.03% (<= 0.00625); krc = 3: <= 0.15% for ke <= 0.025; p = 4 within 0.04 point of p = 0.
    Anywhere else there is no measurement: within_5pct is None, not True."""
    krc = ko * inv_rc
    out = {"model": "ring with magnetic field and/or p = 4 (ringB.py)", "source": "ringBscan.csv, 64 kinetic runs, a = 1, ko = G = 2 only", "checks": []}
    inbox = abs(a - 1) < 1e-9 and abs(ko - 2) < 1e-9 and abs(G - 2) < 1e-9 and krc in (1.0, 3.0) and ke <= 0.025
    _check("measured box", inbox, "a = 1, ko = G = 2, krc = ko/rc in {1, 3}, ke <= 0.025: error <= 0.6% (krc 1), <= 0.15% (krc 3)" if inbox else
           "outside the measured box (a = 1, ko = G = 2, krc = 1 or 3, ke <= 0.025): no measurement; the zero-field ring rule does not apply with a field", out)
    out["within_5pct"] = True if inbox else None
    out["hall_field_note"] = "Hall field (layer terms, Eq. 20e) compared once with the kinetic ring at a = 1, ko = G = 2, krc 1-4, ke 0.0125-0.025: rms 0.2-1.1% of the central value; no grid ladder"
    return out


def ring_solve(a, ke, ko=2.0, G=2.0, inv_rc=0.0, p=0, n_hall=201):
    """Zero field and p = 0: ring.theory unchanged. Otherwise ringB.theory (agrees with ring.theory at zero field to 1e-13) plus the radial Hall field."""
    if inv_rc == 0 and p == 0:
        Q, Q0 = ring.theory(a, ke, ko=ko, G=G)
        ex = ringB.theory(a, ke, ko, G)[2]                       # same theory (agrees with ring.theory to 1e-13): bulk profile for plotting
        return {"current": float(Q), "current_hydrodynamic": float(Q0), "r_bulk": ex["r"], "u_bulk": ex["u_bulk"], "u_hydrodynamic": ex["u0"],
                "validity": ring_validity(a, ke, ko, G)}
    Q, Q0, ex = ringB.theory(a, ke, ko, G, krc=ko * inv_rc, p=p)
    r = np.linspace(a, a + 1, n_hall)
    bulk, tot = ringB.hall_field(a, ke, ko, G, ko * inv_rc, p, r)
    near = (r - a < 0.03) | (a + 1 - r < 0.03)        # T0 diverges at the wall; the kinetic comparison excluded 0.03 W from each wall
    bulk, tot = np.where(near, np.nan, bulk), np.where(near, np.nan, tot)
    return {"current": float(Q), "current_hydrodynamic": float(Q0), "r": r, "hall_field": tot, "r_bulk": ex["r"], "u_bulk": ex["u_bulk"], "u_hydrodynamic": ex["u0"], "hall_field_bulk_only": bulk,
            "validity": ring_validity_B(a, ke, ko, G, inv_rc, p)}


_SHAPE_OK = {"cos": 2.7, "sq": 4.4, "warp": 4.3}      # measured error % at ke = 0.0125, a = 0.15, L = 2, ko = G = 2 (shapescan.csv)


def constriction_validity(a, ke, ko, G, L, inv_rc, p, shape):
    out = {"model": f"{shape} constriction, p = {p}, krc = {ko * inv_rc:g}", "checks": []}
    base = abs(a - 0.15) < 1e-9 and abs(ko - 2) < 1e-9 and abs(G - 2) < 1e-9 and abs(L - 2) < 1e-9
    if inv_rc == 0 and p == 0:
        ok = base and ke <= 0.0125 and shape in _SHAPE_OK
        out["source"] = "shapescan.csv: theory against converged kinetic, a = 0.15, L = 2, ko = G = 2 only"
        _check("measured box", ok, (f"measured error {_SHAPE_OK[shape]}% at ke = 0.0125, falling roughly like ke (1.1-1.2% at ke = 0.003125 for sq, warp), grid bands 0.01-0.16%"
               if ok else "outside the measured box (a = 0.15, L = 2, ko = G = 2, ke <= 0.0125, shape cos / sq / warp): no accuracy information; one earlier point gave +4.5% at ke = 0.025"), out)
        out["within_5pct"] = True if ok else None
    else:
        out["source"] = "one converged kinetic comparison (a = 0.15, L = 2, ko = G = 2, krc = 1, ke = 0.025: +1.6%) and flat-wall checks"
        _check("field in a constriction", False, "Current: one measured point only (+1.6%). Local velocity near the walls is NOT verified: the N / Y2 terms are as printed in the paper and a deep-neck test (a = 0.3) showed 1-3% of the peak velocity disagreement. p = 4 is untested in 2D. No Hall field is computed.", out)
        out["within_5pct"] = None
    return out


def constriction_solve(a=0.15, ke=0.05, ko=2.0, G=2.0, L=2.0, nx=32, ny=32, inv_rc=0.0, p=0, shape="cos"):
    if shape not in ("cos", "sq", "warp"):
        raise ValueError("shape must be cos, sq or warp")
    kw = {}
    if shape != "cos":
        kw["shape"] = shapes.make(shape, a, L)
    r = constriction.solve(a=a, L=L, ke=ke, ko=ko, G=G, nx=nx, ny=ny, krc=ko * inv_rc, p=p, **kw)
    return {"current": float(r["Qdisp"]), "current_bulk_only": float(r["Q"]), "current_hydrodynamic": float(r["Q0"]),
            "validity": constriction_validity(a, ke, ko, G, L, inv_rc, p, shape)}

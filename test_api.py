import numpy as np, pytest, channel, ring
from fastapi.testclient import TestClient
import tomoflow_api as T, server
c = TestClient(server.app)

def test_channel_matches_solver():
    r = T.channel_solve(0.01, 2, 2)
    x = np.linspace(-.5, .5, 201); u0, u = channel.asymptotic(x, 0.01, 2, 2)
    assert np.allclose(r["u_tomographic"], u) and abs(r["current"] - np.trapezoid(u, x)) < 1e-14
    assert r["u_tomographic"][0] < 0.1 * r["u_tomographic"].max()      # near no-slip wall, small (slip ~ ke)

def test_ring_matches_solver():
    assert T.ring_solve(1.0, 0.01)["current"] == ring.theory(1.0, 0.01)[0]

def test_ring_rule():
    assert T.ring_solve(1.0, 0.005, 2, 2)["validity"]["within_5pct"] is True
    assert T.ring_solve(0.5, 0.05, 2, 2)["validity"]["within_5pct"] is False

def test_channel_table():
    assert T.channel_validity(0.0125, 2.0, 0.5)["within_5pct"] is True    # table: 0.05 at G = 0.5, ko = 2
    assert T.channel_validity(0.1, 2.0, 0.5)["within_5pct"] is False
    assert T.channel_validity(0.1, 2.0, 5.0)["within_5pct"] is None       # outside tested range

def test_api_endpoints():
    assert c.get("/health").json() == {"ok": True}
    r = c.post("/channel", json=dict(ke=0.01, ko=2, G=2, n=21)).json(); assert len(r["y"]) == 21 and "validity" in r
    r = c.post("/ring", json=dict(a=1, ke=0.01)).json(); assert r["current"] > 0
    r = c.post("/constriction", json=dict(nx=16, ny=16)).json(); assert r["current"] > 0 and r["validity"]["within_5pct"] is None
    assert c.post("/ring", json=dict(a=1, ke=-1)).status_code == 422

def test_channelB_regression_and_B():
    import channelB
    x = np.linspace(-.5, .5, 201); u0, u = channel.asymptotic(x, 0.01, 2, 2)
    assert np.abs(channelB.asymptotic(x, 0.01, 2, 2)["u"] - u).max() < 1e-12      # B = 0, p = 0 identical to channel.py
    r = T.channel_solve(0.075, 2, 2, 201, inv_rc=1.0, p=4)
    assert "hall_field" in r and r["validity"]["within_5pct"] is None
    assert r["current"] < T.channel_solve(0.075, 2, 2, 201, 0.0, 0)["current"]    # magnetic field suppresses the slip (negative magnetoconductance, paper Fig. 6)
    assert c.post("/channel", json=dict(ke=0.05, ko=2, G=2, inv_rc=0.5, p=4)).status_code == 200
    assert c.post("/channel", json=dict(ke=0.05, ko=2, G=2, p=3)).status_code == 422

def test_ring_and_constriction_with_field():
    import ring, ringB
    assert T.ring_solve(1.0, 0.01, 2, 2, 0.0, 0)["current"] == ring.theory(1.0, 0.01)[0]                 # zero-field path unchanged
    r = T.ring_solve(1.0, 0.0125, 2, 2, inv_rc=0.5, p=0)                                                    # krc = 1
    assert abs(r["current"] - ringB.theory(1.0, 0.0125, 2, 2, krc=1.0)[0]) < 1e-14 and len(r["hall_field"]) == 201
    assert r["validity"]["within_5pct"] is True and T.ring_solve(0.7, 0.0125, 2, 2, 0.5)["validity"]["within_5pct"] is None
    q0 = T.constriction_solve(nx=16, ny=16)
    assert T.constriction_solve(nx=16, ny=16, inv_rc=0.5)["validity"]["within_5pct"] is None and q0["current"] > 0
    assert T.constriction_solve(ke=0.0125, nx=16, ny=16, shape="warp")["validity"]["within_5pct"] is True
    assert c.post("/ring", json=dict(a=1, ke=0.0125, inv_rc=0.5)).status_code == 200
    assert c.post("/constriction", json=dict(nx=16, ny=16, shape="bad")).status_code == 422

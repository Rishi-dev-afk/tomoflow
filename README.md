# tomoflow

Research software for tomographic electron flow (Ben-Shachar and Hofmann, arXiv 2503.14461): an asymptotic (Stokes-Ohm-like) solver and independent kinetic solvers, with measured accuracy limits. Zero magnetic field, p = 0, diffuse walls only. Not a finished product: see PROJECT.md for what is verified and what is open.

## Install and test
    pip install -r requirements.txt
    python -m pytest -q test_api.py
    python update.py          # the 10 project checks

## Use from Python (`tomoflow_api.py`)
    import tomoflow_api as T
    T.channel_solve(ke=0.01, ko=2, G=2)        # velocity profile and current, straight channel
    T.ring_solve(a=1.0, ke=0.01, ko=2, G=2)    # ring of width 1, inner radius a
    T.constriction_solve(a=0.15, ke=0.05)      # cosine neck, width 1 -> 1-2a (a few seconds)
Every answer has a `validity` block. Read it: the asymptotic theory fails when ke is not small (ke = l_e / width), and for small G it fails earlier.
- channel: measured 5% table (conservative lookup); outside G 0.25-1 and ko 0.5-4 there is no information.
- ring: empirical rule ke ko / a <= 0.025 and ke ko / G^2 <= 0.4 (fitted, not derived).
- constriction: no validated rule.

## Service
    uvicorn server:app --port 8000     # interactive docs at /docs
POST /channel, /ring, /constriction; GET /health. Optional local service only; the planned end product is a Windows desktop program.

## Known limits
Ring currents at ke^1.5 carry an unresolved discrepancy of order 10-25% of the curvature term (PROJECT.md, session 6): it is small for the validity ranges above but not zero. Nothing here is claimed new; the literature search is not exhaustive (known overlap: arXiv 2607.05540).

# Tomographic electron flow: theory to software

## Goal
Turn a recent theory paper into software people can use. This is real work, not a student exercise.
The brief: a mathematical theory from outside computer science, with no existing code, built into a tool.
(Whether code already exists for this paper has NOT been thoroughly checked.)

## Source
N. Ben-Shachar and J. Hofmann, "Tomographic Electron Flow in Confined Geometries: Beyond the
Dual-Relaxation-Time Approximation", https://arxiv.org/abs/2503.14461 (v2, Nov 2026).

## The physics in brief
2D electrons where even distortions of the Fermi surface relax fast (length l_e) and odd ones slowly
(l_o). Parameters, scaled by device width: ke = l_e/L (small), ko = l_o/L, G = sqrt(l_e l_mr)/L.
The paper replaces the kinetic equation (Eq. 5) with Stokes-Ohm-like equations, a modified slip
condition (Eq. 19c) and a boundary layer of width sqrt(ke ko) (Eqs. 20, 50-57).

## Files
- channel.py: straight channel, analytic theory plus a 1D kinetic solve
- constriction.py: 2D asymptotic solver, stream function, Fourier x Chebyshev
- kinetic2d.py: direct 2D kinetic solve, independent of the asymptotics (the reference)
- ring.py: ring channel (1D theory and kinetic), the curvature-term test
- errormap.py: theory error over ring radius, ko and ke (resumable). `python errormap.py [G]`;
  G = 2 writes errormap.csv, other G write errormap_G<G>.csv (G = 0.5 and 8 done).
- ringsmall.py: tight-ring (a = 0.25) theory error at ke down to 0.0016, angle-extrapolated
- bulkroot.py: exact bulk decay rate of the flow (no walls) from the angular-harmonic hierarchy
- fitflat.py, flatscan.csv: straight-channel theory error over G, ko, ke (resumable; fits and validity table)
- neckscan.py, neckscan.csv: constriction theory vs kinetic over ke (a = 0.15, 0.05), resumable
- necklaw.py, necklaw.csv: constriction error over depth a and period L (separates curvature from width gradient), resumable
- lowke.py, lowke.csv: constriction at ke = 0.00078 and 0.00039 with every kinetic grid recorded, resumable
- kinetic2d.solve_sym2 (2026-12-11): quarter-domain kinetic solve, adds the reflection about the widest section and the neck (x -> -x, equal to
  x -> L - x by periodicity; nodes 0..nx/2, nx even). The drive is odd under it, so f(-x, y, theta) = -f(x, y, pi - theta): ghost entries of the x stencil
  couple to the mirror angle with a factor -1, and the angle quadruple is closed under both mirrors. Reproduces solve() to 3e-12 (mean) and 1.3e-11
  (node by node) with the same GMRES iterations; at ke = 0.00039, a = 0.15, nx = 48, ny = 257 it gives 0.1706431, same as the full solve to 7 digits.
  Regression check in update.py. Memory (ny = 257 half): nx = 96 1.4 GB, 128 1.9 GB, 160 2.7 GB (solve_sym: 2.8 GB at nx = 96).
- run2.py, runq.py, queue2.txt, lowke2.csv, extrap.py (2026-12-11): run2 = one resumable solve_sym2 case (state in ../scratch, outside the zip);
  runq = runs queue2.txt in fresh processes, stops itself, rerun until DONE; lowke2.csv = every kinetic grid row (nth = 32 unless stated);
  extrap = fixed grid-extrapolation procedure over lowke.csv + lowke2.csv (rows interchangeable, same nodes), prints the theory error with a band.
- hot.py (2026-12-11): next-order slip g3 and its tests, `python hot.py coef|flat|neck|ring|coef15`.
- ringderiv.py (2026-12-11, needs sympy): independent polar-coordinate check of the ring curvature algebra (14 exact symbolic identities), `python ringderiv.py`, 16 s.
- ringscan.py, ringscan.csv (2026-12-11): ring radius scan of the g3 leftover; csv = every raw kinetic grid row, resumable. `python ringscan.py run [s]` (rerun until DONE),
  `table`, `fit` (leftover coefficient per radius), `terms` (diagnostic regression on the six pieces of g3, nothing adopted).
- ringko.py, ringko.csv (2026-12-11, session 3): ko and G dependence of the ring g3 leftover, same fixed procedure and grids as ringscan.py; 12 cases x 4 ke x 6 grids = 288 raw kinetic rows (8 cases 2026-12-11, 4 small-G cases 2026-12-12),
  resumable. `python ringko.py run [s]` (rerun until DONE, about 4 shell calls of 200-220 s), `table` (per case), `fit` (pooled diagnostic over these cases plus the 7 ko = G = 2 radii of ringscan.csv), `walls` (the same missing values regressed per wall).
- ringslip.py, ringslip_scan.py (2026-12-13, session 4): per-wall slip and layer flux from the converged kinetic ring profile (needs ring.kinetic(profile=True)); `python ringslip_scan.py a ko G ke [ke ...]` (one case about 60 s, profiles cached in ../scratch, outside the zip). Diagnostic only.
- layer.py (session 5): ring boundary layer at finite kappa delta and comparison with the kinetic J (`python layer.py`, about 70 s).
- g0.py, g0check.py (session 5): first-order kappa delta correction of the identity, and its kinetic test (`python g0.py`; `python g0check.py a ko G ke` after ringslip_scan).
- ringcurved.py, ringcurved.csv (session 6): step (k), curved-layer replacement of the kappa J block in the stored ring current comparison; `python ringcurved.py run def f03 f07 rw` (about 2 min), `table`, `extra`, `scaling`. Diagnostic only.
- channelB.py, fig9.py (session 6): channel with magnetic field and p = 4, asymptotic + kinetic (see 'Session 6, uploads and the magnetic-field / p = 4 channel'); `python fig9.py 300 128` reproduces the paper's Fig. 9 table (about 15 s).
- tomoflow_api.py, server.py, test_api.py, README.md (session 6): first usable layer. tomoflow_api wraps channel.asymptotic, ring.theory, constriction.solve and attaches a `validity` block (channel: measured 5% table, conservative lookup; ring: the empirical rule ke ko / a <= 0.025, ke ko / G^2 <= 0.4; constriction: none). server.py is a FastAPI service (/channel, /ring, /constriction, /health). `python -m pytest -q test_api.py` (5 tests, 1 s). Wrappers only: no solver changed. Not done: web interface, magnetic field, p = 4, kinetic solvers behind the API, general shapes.
- ringcurved_G.py (session 6): step (n), sensitivity of step (k) to the first-order G term (needs ringcurved.csv, about 1 min).
- wallident_bulk.py (session 6): step (m) part 2, pure-bulk ke ko scaling of the order-ke slip law mismatch (no kinetic data, seconds).
- wallident_m.py (session 6): step (m) first part, split of the bulk wall term by harmonic (needs the harmonics from wallident.py gen).
- wallident.py (session 6): step (l), exact ring wall identity W term by term on kinetic inner-wall harmonics 1-60 (bulk/layer split, truncation in K); `python wallident.py gen a ko G ke` (about 40 s, harmonics in ../scratch, rerun until DONE), `an a ko G ke`, `summary`, `band`. Diagnostic only.
- ringident.py (SUPERSEDED by g0check.py: no nr correction on the harmonics, truncated bulk h3): exact identity eps' = (4 h1 - 3 eps)/r - 2 h2/ke evaluated term by term on the kinetic harmonics, `python ringident.py a ko G ke` (needs the cached profiles of ringslip_scan.py; about 60-90 s, 2.8 GB). Diagnostic only.
- grazing.py (2026-12-12): angular structure of the first-order tomographic layer functions f0, f1 near grazing (theta = pi/2), N = 401 and 801 harmonics; `python grazing.py`, a few seconds.
- geomfit.py, geom.csv, geomflat.csv, geomfit.txt (2026-12-11): geometry refit of the excess over the flat baseline; resumable, `python geomfit.py fit` prints tables.
- hyptest.py (2026-12-11): numerical tests of the 1(c) hypotheses, `python hyptest.py i|ii|iii`.
- kinetic2d.solve_sym: half-domain (y <= 0) kinetic solve using the top/bottom mirror symmetry. Angles are factorised in quadruples
  (theta, theta+pi, -theta, pi-theta), so the centreline condition and the mirrored ghost node are matrix entries. Same nodes and stencils as
  solve(); reproduces it to 2e-12 with the same GMRES iteration count, about 40% faster, about half the memory. Optional budget/x0 make the
  GMRES resumable across shell calls. Regression check in update.py.
- kinetic2dB.py, neckB.csv (session 7, step 2): constriction kinetic solve with the Lorentz term (full domain, p = 0), `python kinetic2dB.py scan|table`; channelB.layer_integrals; constriction.solve takes krc, p.
- app.py, README_WINDOWS.md, requirements-gui.txt, build_windows.bat, test_app.py (session 7): the Windows desktop program (PySide6) and its build script (untested on Windows).
- ringiter.py (session 7, step 3): iterated-slip resummation size on the ring (diagnostic, seconds).
- ringB.py (session 7, step 2): ring with magnetic field and p = 4, theory + kinetic; `python ringB.py check`.
- shapes.py, shapescan.csv (session 7, step 1): general wall shapes y = +-h(x). Factories `cos`, `sq` (even in x), `warp` (NOT even in x) returning shape(x) -> (h, h', h'') with analytic derivatives; `python shapes.py check` (derivatives vs finite differences, seconds), `consistency` (kinetic solvers against each other, reciprocity, translation, 12 s), `scan [shape ...]` (theory vs kinetic on a fixed grid ladder, resumable, rerun until it stops printing 'budget used'; about 4 shell calls of 240-290 s for all three shapes), `table`. kinetic2d.solve, solve_sym and solve_sym2 now take shape= (same callable as constriction.solve) and gauge=.
- NEXT_SESSION.md: hand-off prompt for the next session.
- kogscan.py, kogscan.csv: constriction leftover over ko and G with flat-channel baselines, resumable
- update.py: checks, results block, log, zip

Run: `pip install -r requirements.txt`, then `python update.py`.

## Scope so far
Zero magnetic field, equal odd-mode rates (p = 0), diffuse smooth walls, periodic device.
Walls y = +-h(x), width 1 at the widest, 1-2a at the neck, period L = 2, drive E_x = -1.

## Conventions and pitfalls
- u = d(psi)/dy, v = -d(psi)/dx; n points into the fluid; t = n x z.
- t points along +x on the bottom wall and -x on the top wall. Getting this wrong in the
  boundary-layer term was a real bug, caught by the flat-wall test.
- Wall curvature kappa is positive at the neck.
- The boundary layer is not divergence-free at this order, so "bulk + layer" current computed section by section depends
  on the cross-section, while the kinetic total current is exactly constant along the device. CORRECTION (2026-12-10): the earlier
  advice "compare using bulk current" was WRONG. The bulk flux is not the total current; they differ by the layer flux, which is
  O(ke^1.5) and at a = 0.15 is -18% of the current at the neck (ke = 0.025). Compare the kinetic total current with the
  theory's bulk flux PLUS the layer-displacement term (Qdisp in constriction.solve, see the constriction section below).
  The flat channel and ring comparisons already included the layer, so only the constriction numbers were affected.
- Constriction kinetic grids at small ke: nth = 32 is enough (same current as nth = 64 to 5 digits). At ke = 0.00078 the x-grid
  matters: nx = 32 / 48 / 64 / 80 gives 0.17166 / 0.17185 / 0.17188 / 0.17190 (a = 0.15), so use nx >= 64. ny = 385 is enough at 0.00078
  (513 differs by 0.00001). nx = 80 with ny = 513 is killed for memory; nx = 64, ny = 513, nth = 32 runs (about 90-190 s).
- kinetic2d.py under-resolves very small ke: at ke = 0.0016 use nx >= 48, ny >= 257.
  A run at ke = 0.00039 (nx 32, ny 601) was not trustworthy.
- The 1D solve in channel.py ran out of memory at 600 x 256.
- update.py printed check limits with one significant figure (0.015 showed as 1e-02); now two.
- channel.kinetic at nth = 384, nx = 300 is killed for memory here; use nx = 900 with nth = 64 for fine spatial grids.
- solve_sym at ke = 0.00039, a = 0.15, ny = 257 (half; = 513 full), nth = 32: nx = 48 takes 40 s / 1.1 GB, nx = 96 134 s / 2.8 GB,
  nx = 112 159 s / 3.4 GB, nx = 128 is killed (exit 137). Run each solve in a fresh process. Superseded for production by solve_sym2
  (nx = 48: 17 s / 0.55 GB; nx = 160: about 2 min / 2.7 GB; ny = 513 half at nx = 96: 2.6 GB).
- The GMRES budget in solve_sym/solve_sym2 is checked only between restart cycles; one cycle (200 matvecs) takes up to 100 s at nx = 160, so a
  budget close to 300 s overshoots the shell limit (exit 124, state lost). runq.py leaves 140 s of slack.
- GMRES iterations grow as ke falls at restart = 200: about 190 at ke = 0.00039 (nx = 96), 570-750 at ke = 0.000195; nx = 160 there needs
  about 4 shell calls. Do not use the Qmean of a row marked converged False (it is moving in the 4th-5th digit).
- /usr/bin/time does not exist here; run2.py reports peak memory itself. In a shell pipeline $? is the last command's status: use ${PIPESTATUS[0]}.
- At small ke do not use short GMRES restarts: restart = 50 stalled (1000 iterations, current 0.047 against 0.171). Keep restart = 200.
- A first solve_sym carried the centreline values as GMRES unknowns: correct, but 4.4x more iterations. Couple mirror angles inside the
  direct factorisation instead (as now done).
- A ring error-map point costs about 7 s (two kinetic solves); a full 50-point map is a few minutes.
- ringko.py: 192 kinetic rows take about 4 shell calls of 200-220 s (budget argument); 1 CPU, 3 GB here, nr = 800 rows are the slowest. ringscan.term_responses(a, ko, G) takes ko, G (default 2, 2).

- ringslip: profiles need nth = 256/384/512 at nr = 201 (about 5 + 15 + 30 s, 2.8 GB peak) plus nr = 201/401/801 at nth = 128; nth = 128 alone is 0.5% off the limit at ke = 0.002. One case per shell call is safe; two cases of ke <= 0.002 took about 140 s.
- wallident.py (session 6): `gen` takes about 40 s per case (6 kinetic grids, nth = 512 at nr = 201 is the 2.8 GB one), harmonics 1-60 go to ../scratch (wharm_*.npy) and it also writes the ringslip profile files, so g0check/ringslip_scan need no second run. Single-m wall conditions converge only like 1/K (m = 1: 0.24% short at K = 60); use the combination w_k, which closes to 1e-9. The interior fit of ringslip.fit is EMPTY when 14 delta >= 1 (a = 1, ko = 4, ke = 0.002): that case is unusable, the summary prints NaN-type warnings for it.
- ringcurved.py (session 6): layer values depend only on (kd, chi_c), not on G, so about 133 solves cover all 19 cases (about 2 min for the four cutoff variants); outer wall (kappa < 0) must be cut at chi_c < 1/|kd|; the all-points fits are weighted by the kinetic band, which is tiny at large ke, so flagged points dominate them: always read them next to the unflagged-only fits.
- ring.kinetic nodes are nested only for nr = 201, 401, 801 (nr - 1 divisible); use these for pointwise Richardson.

## Current understanding
- Flat channel, G = 2, ko = 2: theory agrees with the kinetic solve to about 1% for ke <= 0.2.
- Flat channel at small G (ko = 2) is far off at ke = 0.1: -16.7% at G = 0.5, -94% at G = 0.25 (G = 1: +0.1%).
  Resolved as a property of the theory, not a bug (2026-12-10, see 'Small-G flat-channel check' below).
- Constriction (a = 0.15, 0.05): most of the earlier large error was bookkeeping (bulk flux compared with a total current).
  With the layer-displacement term included the error at a = 0.15 is +4.5% at ke = 0.025 and +0.28% at 0.0016. A smaller
  leftover depends on the width gradient, not only on curvature; its ke-scaling at the smallest ke is not settled.
  See 'Constriction error' below. The older note that (theory - kinetic)/ke was falling referred to the bulk-only comparison.
- Ring (inner radius 0.5, width 1): the curvature terms as coded are the only variant tested whose
  error/ke falls (1.72, 1.28, 0.75 for ke = 0.025, 0.0063, 0.0016). Dropping or flipping either term
  makes it grow. A three-point fit extrapolates to about 0. Strong evidence, not a proof.
- Ring current error of the theory: 31% at ke = 0.1, 12% at 0.025, 2.5% at 0.0063, 0.4% at 0.0016.
- Working conclusion: in curved geometry the theory is right in the limit but needs much smaller ke
  than the straight channel does (ko = 2, G = 2 only).
- ring.kinetic converges in angle at roughly second order; extrapolate from nth = 256 and 384.
  At ke = 0.0004 even nth = 256 was not converged, so that point is excluded.

## Prior work (searched 2026-12-10, one search, not exhaustive)
- Ben-Shachar & Hofmann, "Magnetotransport of tomographic electrons in a Corbino disk",
  https://arxiv.org/abs/2607.05540. Ring geometry. Its slip condition (Eq. 13) at B = 0 matches ours
  exactly (checked by hand). Compares theory with kinetic numerics (error at most 9% at ke = 0.1,
  ko = 3, inner radius 3), driven by radial current in a magnetic field, not our azimuthal drive.
  So: the curvature terms are NOT a new result.
- Channel in a magnetic field: https://arxiv.org/abs/2503.14431.
- Not found in that search: a map of the theory's accuracy against curvature. This does not show none exists.

## Next-order slip (2026-12-11, hot.py; B = 0, p = 0). Our derivation, not in the paper's tables, not checked by a second person, NOT claimed new
Derivation (outline):
1. Exact: even part h_e = mu - a v.grad h_o (a = ke, up to ke^3/G^2). Diffuse wall, extended by oddness: h_o = a sgn(v_n) v.grad h_o + sgn(v_n)(C - mu).
2. Project on v_t v_n^2. Order ke gives the paper's 32/(15 pi) slip (a check). Order ke^1.5: u3_t / 4 = a <v_t v_n^2 |v_n| d_n h_T> - P_T(0), P_T = <v_t v_n^2 h_T>.
3. Tangential momentum of the layer in curved coordinates: P_T(0) = -int [ d_s <(v_n^3 - 2 v_t^2 v_n) h_T> + kappa <v_t^3 h_T> ] dn.
4. Insert the paper's layer functions f0, f1 (cosine modes) and f2 (sine modes; no tangential velocity at B = 0, but it carries the d_s stress).
Result per ke^1.5, each wall with its own tangent, A = w0, B = 2 kappa A - dn_w0 / 2:
  g3 = 4 ko^-0.5 (C0 A + ko C1 B) + 4 kappa ko^0.5 (I0 A + ko I1 B) - (9/4) ko^1.5 I2 d2A/ds2
  C0 = 0.020093, C1 = 0.045032, I0, I1 = channel.layer_integrals(), I2 = 32/(15 pi). No fitted constant.
Normal condition at this order = the layer displacement already in Qdisp. Current = Qdisp + ke^1.5 slip_response(g3).

**Measured.**
- Flat channel (`python hot.py flat`): error order goes from 1.1-1.4 to 1.84-1.96; error / ke^2 = -4.1, -2.3 at ke = 0.0031 for (ko, G) = (2, 2), (0.5, 2).
  (2, 8) only ke = 0.025, 0.0125 (timed out); (2, 0.5) not run.
- Constriction a = 0.15 (`python hot.py neck coef15`): predicted ke -> 0 coefficient of the old error 59.1; the earlier independent fit gave 55-57.
  Leftover error / ke^1.5 = -31, -27, -22, -17, -14, -13(2), -24(12) for ke = 0.0125 ... 0.000195, shrinking. Fitting a free ke^1.5 leftover gives
  -2.7 +-0.3 to -7 +-3 (higher powers 0.5, 1), -27 +-20 with one more power; fixing it to 0 gives chi2 9.7/4, 2.7/2. So agreement is ~5%, exactness not shown.
- 13 geometries, ke = 0.0125 and 0.00625: old error/ke^2 grows by 1.6-2.2x on halving ke; with g3 it changes by only 1.08-1.26x (order 1.67-1.89).
- WARNING: with g3 is NOT always more accurate at moderate ke. At ke = 0.00625 |new/old| = 0.31-0.66 for gentle necks but 1.2-1.7 for the sharpest
  (L = 2 a = 0.2; L = 1 a = 0.025, 0.05): the old theory benefits from cancellation there. Do not switch an app to it without a validity test.

**NOT confirmed: the ring** (`python hot.py ring`). Predicted coefficient 92.9 (inner radius 0.5), 9.6 (radius 2); leftover ke^1.5 term extrapolates to
about -23 to -27 and -2 to -7. At radius 2, ke = 0.0125 the kinetic grid is converged (last angular step 1e-4 of an error of 4.8e-3), so the leftover is real.
The kappa J term dominates there (shares 88 and 7.4), so it is the suspect: an algebra error or a missing curvature term, or a range not yet asymptotic.
Dropping the kappa J term is clearly worse (error/ke^2 keeps growing). No coefficient has been tuned.

### Ring leftover, session 2 (2026-12-11): steps 1a and 1c. Result: g3's ring part is NOT confirmed and the failure is NOT located
**Derived (1a; `python ringderiv.py`, sympy, 14 identities, each difference exactly 0).** Independent route: ring kinetic equation cos p dh/dr - (sin p / r) dh/dp,
h = sum_m h_m(r) sin(m p); nothing taken from the wall-frame algebra above.
- Streaming couples mode n to n -+ 1 with coefficients h'/2 -+ (m/2r) h (checked n = 1..4). <sin p h> = h1/2, P = <sin p cos^2 p h> = (h1 + h3)/8, <sin^3 p h> = (3 h1 - h3)/8.
- Exact identity <sin p cos p stream> = P' + 2P/r - <sin^3 p h>/r. The layer carries no stress (tangential-momentum balance leaves T_T = O(ke^2.5)), so the n = 2 equation gives
  (h1 + h3)' = (h1 - 3 h3)/r, hence h3 = -h1 + eps with eps' = 4 h1 / r, and P_T(0) = eps(0)/8 = -kappa J, J = int h1/2 dn. Same at the inner and the outer wall (local kappa, n).
  So step 3's "4 kappa J" is reproduced, coefficient and sign. By hand (not sympy, not in code): momentum relaxation adds +(1/G^2) int n j_T dn to P_T(0), which is O(ke^2/G^2), beyond ke^1.5.
- Outer data at the wall: h3 = ko ke (w'/2 - 2 w/r), i.e. h3 = ko ke B with B = 2 kappa w - d_n w / 2 at BOTH walls, and h2 = ke A with A = w. The inputs A, B (including the 2 kappa) are confirmed.
- NOT re-derived: the wall identity of step 2 (re-read only), the layer functions f0, f1, f2, and the numbers C0, C1, I0, I1, I2. Side finding: C1 = I0 / 2 to the printed digits, so the pieces
  4 sqrt(ko) C1 (2 kappa A) and 4 kappa sqrt(ko) I0 A of g3 are numerically identical (not understood; possibly an identity).
- My own order counting says the layer's curvature corrections and the second-order layer enter the slip only at ke^2. If that counting is wrong, this is where an error would hide.

**Measured (1c; ringscan.csv: 210 raw kinetic rows, a = 0.5 ... 20, ke = 0.025 ... 0.0015625, ko = G = 2, B = 0, p = 0).** Kinetic limit per point: nr (200, 400, 800 at nth = 128) and nth (128, 192, 256 at nr = 200)
Richardson at fixed orders 1.5 and 2, plus the (400, 256) cross term, linear sum (relative band 1e-5 at a = 20 to 4e-4 at a = 0.5, against signals 1e-3 to 6e-2: not a grid effect). Observed nth order 1.7-3.0;
the free-order estimate in nr fails at ke = 0.0125, 0.00625 (outside 1.5-5), so the nr band rests on the assumed orders. ke = 0.0015625 is NOT used (band / ke^1.5 = 2-6).
ke -> 0 coefficient c of the error / ke^1.5 from M1 = c + d sqrt(ke) (ke = 0.0125 ... 0.003125) and M2 = c + d sqrt(ke) + e ke (ke = 0.025 ... 0.003125); M1-M2 spread = model uncertainty:

| a | predicted old-theory coefficient | measured old, M1 / M2 | leftover with g3, M1 | M2 |
|---|---|---|---|---|
| 0.5 | 92.9 | 72.1 / 76.3 | -24.2 +-1.6 | -20.6 +-3.1 |
| 1 | 28.4 | 22.7 / 23.2 | -7.0 +-0.8 | -6.3 +-1.5 |
| 2 | 9.65 | 7.9 / 7.6 | -2.26 +-0.37 | -2.35 +-0.75 |
| 3 | 5.63 | 4.6 / 4.3 | -1.29 +-0.25 | -1.51 +-0.51 |
| 5 | 3.34 | 2.8 / 2.5 | -0.71 +-0.16 | -0.93 +-0.31 |
| 10 | 2.27 | 2.0 / 1.8 | -0.36 +-0.08 | -0.51 +-0.16 |
| 20 | 1.98 | 1.9 / 1.7 | -0.21 +-0.04 | -0.29 +-0.09 |

- g3 over-corrects at every radius tested: measured / predicted old coefficient is 0.75-0.94 (about 0.8). At a = 0.5 and 2 this reproduces the earlier -23 to -27 and -2 to -7.
- The leftover is not an artefact of a small radius or of the ke range used: it is a ke^1.5 coefficient with the same value in both fit forms (within 15-40% at a >= 5) and it falls only like roughly 1/a.
  A flat-channel part is present too (new error / ke^1.5 = -0.46 at ke = 0.0125 in the flat test, from the ke^2 term), so the leftover at a >= 10 is small and poorly separated from it.
- Large-radius structure: the predicted curvature response in the current falls like 1/a^2 (the two walls cancel at O(kappa)); the measured change of new error / ke^1.5 between a = 10 and 20 is
  -0.13, -0.12, -0.12 at ke = 0.025, 0.0125, 0.00625 (ke-independent, so a ke^1.5 effect), against -0.29 predicted for that change in the g3 response (T3-T6 pieces). Ratio about 0.4.
**Fitted, diagnostic only, NOTHING ADOPTED** (`python ringscan.py terms`): g3 split into six pieces T1 ... T6 (T1 4 ko^-.5 C0 A; T2 4 ko^.5 C1 (-d_n w/2); T3 4 ko^.5 C1 2 kappa A; T4 4 kappa ko^.5 I0 A;
T5 4 kappa ko^1.5 I1 2 kappa A; T6 4 kappa ko^1.5 I1 (-d_n w/2); sum checked = hot.ring_response to 1e-9). Missing response regressed on constant + f * piece, 7 radii (a <= 3 only in brackets):
all of 4 kappa J (T4+T5+T6): f = -0.259 +-0.025 (-0.246 +-0.028), chi2 1.5/5 (0.0/3); all of g3: f = -0.250 +-0.024; T6 alone: f = -1.09 +-0.11, chi2 1.4/5; T5 alone: -0.35 +-0.04. T1, T2 are degenerate with the constant.
chi2 is acceptable for all of them: the data cannot say WHICH piece is off, only that about a quarter of the curvature response is missing. No derivation supports a coefficient 3 instead of 4; the numbers
are a symptom, not a correction. Not tested: the dependence on ko and G (separates T4/T5/T6 by their ko^.5 / ko^1.5 and A / d_n w content); per-wall extraction of the slip; ke < 0.003.

**Answer to "missing term or not yet asymptotic?":** the data favour a missing or wrong ke^1.5 curvature contribution (about 20-25% of the curvature part, persisting at a = 20) over a not-yet-asymptotic series, but only
for ke >= 0.003, where a second-order series with large coefficients cannot be excluded at a <= 1 (kappa sqrt(ke ko) = 0.15-0.3 there). At a >= 5 the leftover is small and its split from the flat-channel residual is not resolved.

### Ring leftover, session 3 (2026-12-11): ko and G dependence. Result: the missing part scales like the kappa ko^1.5 (I1) pieces of g3, not like the ko^0.5 pieces; location still not derived
**Measured (ringko.py; a = 0.5 and 1; (ko, G) = (1,2), (4,2), (2,1), (2,4); ke = 0.025 ... 0.003125; 192 raw kinetic rows; same grids, Richardson, M1/M2 fits and bands as ringscan.py).**
"missing" = minus the ke -> 0 coefficient of (new error)/ke^1.5, mean of M1 and M2, uncertainty = M1/M2 spread + fit error (floor 0.05). Units: current per ke^1.5 relative to the hydrodynamic Q0.

| a | ko | G | g3 response | missing | 4 kappa J block (T4+T5+T6) | missing / block |
|---|---|---|---|---|---|---|
| 0.5 | 1 | 2 | -10.47 | +8.76 +-1.55 | -32.1 | -0.273 |
| 0.5 | 2 | 2 | (ringscan) | +22.4 +-3.0 | | -0.254 |
| 0.5 | 4 | 2 | -74.29 | +66.5 +-9.8 | -246.2 | -0.270 |
| 0.5 | 2 | 1 | -20.53 | +20.4 +-2.8 | -82.7 | -0.247 |
| 0.5 | 2 | 4 | -29.81 | +23.2 +-3.1 | -90.3 | -0.257 |
| 1 | 1 | 2 | -3.48 | +3.15 +-0.86 | -9.33 | -0.338 |
| 1 | 4 | 2 | -22.31 | +18.9 +-2.9 | -70.6 | -0.268 |
| 1 | 2 | 1 | -6.29 | +5.85 +-1.01 | -23.6 | -0.248 |
| 1 | 2 | 4 | -9.31 | +6.92 +-1.26 | -26.1 | -0.265 |

- The missing response is 25-34% of the 4 kappa J block at every (ko, G) tried. Going from ko = 1 to 4 it grows 7.6x (a = 0.5) and 6.0x (a = 1), against 8.0x for T5 + T6 (explicit ko^1.5) and 2x for the
  ko^0.5 pieces T3, T4. G = 1 -> 4 changes the missing part by +13% (a = 0.5) and +18% (a = 1), the T5 + T6 block by +9% and +10%: weak, as in the g3 response itself.
- Pooled diagnostic (`python ringko.py fit`, 15 points: 7 radii at ko = G = 2 + the 8 cases; missing = c0 + f piece, c0 free; chi2 depends on the assumed uncertainties above, so compare, do not read absolutely):
  T5 + T6: f = -0.265 +-0.013, c0 = +0.27, chi2 2.6/13; T4 + T5 + T6: f = -0.257 +-0.013, chi2 2.4/13; T5 alone -0.350, chi2 3.3/13; T6 alone -1.07, chi2 8.1/13; all of g3: f = -0.248 +-0.013, chi2 2.3/13;
  **T4 alone (ko^0.5): chi2 46/13, T3 + T4: 46/13 (rejected as the carrier of the missing part).** Without c0 every candidate is worse (all g3 9.5/14, the kappa J block 20/14).
- Not separated: T5, T6, T5 + T6, the whole kappa J block and all of g3 move together (T5 is about three quarters of the block; T3 = T4 numerically), so the data say "a ko^1.5 curvature piece of about -26% is missing",
  not which of A (= w0) or d_n w0 carries it.
- Per-point ratios missing/block rise from -0.25 at a = 0.5 to -0.6, -1.1, -2.5 at a = 5, 10, 20: there the block is tiny and the constant c0 (a flat-channel-type residual, +0.27) dominates, as in session 2. Not a curvature effect.

**Per-wall split (ringko.py walls, 2026-12-11, same 15 points, no new kinetic runs; diagnostic, nothing adopted).** The kappa J response of the outer wall (kappa < 0) is 0.5-14% of the inner wall (ko = G = 2, a = 0.5, 1, 2)'s
(a = 1, ko = G = 2: +0.65 against -26.1; all cases are printed by the command), so the ring cannot tell whether the missing part is a fixed fraction of the whole block or belongs to one wall.
Fit missing = f_outer kJ_outer + f_inner kJ_inner: f_inner = -0.255 +-0.013 (with or without a constant, chi2 1.2-1.9/12-13), f_outer = +0.24 +-0.12 (no constant) or +0.04 +-0.28 (constant): unconstrained.
Single f for both walls: -0.257, chi2 2.4/13: not distinguishable from the two-parameter fit. So: the ~26% shortfall is carried by the convex (inner) wall's response in this data, and the data say nothing about the concave wall.
A geometry with a strongly concave wall (the constriction's neck walls are convex, a widening is concave) would be needed to separate an even-in-kappa term (kappa^2 pieces) from an odd one (kappa pieces); not done.

**Small-G extension (2026-12-12; 4 more cases, 96 more kinetic rows, same procedure; chosen because small G spreads T6/T5 from 0.28 (G = 2) to 0.96, which the earlier cases could not).**
| a | ko | G | T6/T5 | missing | missing / block |
|---|---|---|---|---|---|
| 0.5 | 2 | 0.5 | 0.51 | +19.1 +-3.3 | -0.252 |
| 1 | 2 | 0.5 | 0.69 | +5.28 +-1.07 | -0.247 |
| 0.5 | 2 | 0.35 | 0.68 | +21.0 +-4.7 | -0.277 |
| 1 | 2 | 0.35 | 0.96 | +5.97 +-1.77 | -0.278 |
Pooled over 19 points (7 radii at ko = G = 2 + 12 cases; c0 free): T5 + T6 f = -0.264 +-0.012 (chi2 2.9/17); T4 + T5 + T6 (kappa J block) f = -0.256 +-0.012 (2.7/17); all of g3 -0.247 +-0.011 (2.7/17);
**T5 alone f = -0.358 +-0.017 (6.3/17, mildly disfavoured); T6 alone -0.92 +-0.04 (30/17, rejected); T4 and T3 + T4 (50.6/17, rejected).** Per-wall fit: f_inner = -0.253 +-0.012 (const) / -0.251 (no const); outer unconstrained (-0.05 +-0.25, +0.21 +-0.12).
- Measured: missing / block stays at -0.25 to -0.28 over ko 1-4, G 0.35-4, a 0.5-1, although T6/T5 varies 0.28-0.96 and T5/block 0.49-0.77. So the shortfall tracks the whole kappa block (T5 + T6 with T4), not T5 or T6 separately: it looks like one multiplicative factor on the kappa-dependent part,
  about 0.74-0.75. Scaling all of g3 fits equally well, but the flat-channel tests (hot.py flat, error ~ ke^2) already constrain T1, T2, so a factor on the kappa part only is what the data and the flat test jointly allow. The small-G points carry 20-30% uncertainty (large flat ke^2 term, M1/M2 spread up to 6 units).
- Numerology, NOT evidence: 3/4 is the ratio of <v_t^3 h> = (3 h1 - h3)/8 evaluated with h3 = 0 against h3 = -h1. The layer has h3 = -h1 built in (a1 = a3 in hot.coefficients; checked in the sine basis, signs alternate) and the n = 2 identity of ringderiv.py gives P_T(0) = eps(0)/8 with eps' = 4 h1/r - 3 eps/r - 2 dh2/ke,
  dh2 = O(ke^2.5) from the n = 1 (momentum) equation, so the 4 is what the hierarchy gives. I found no reason for 3; the coincidence is recorded so nobody rediscovers it as a discovery.
- Direct extraction of the layer third moment from the kinetic ring (step 1b) is judged INFEASIBLE with the present solver (estimate, not tried): eps(0) ~ ke^1.5 sits on an O(1) bulk h1, and at ke >= 0.003 the layer (8 delta = 0.5-1) fills the ring width 1, so the bulk cannot be separated. It would need a wider ring (a larger width, not in ring.py) or the per-wall slip fit.

**Empirical / hypothesis (nothing adopted, nothing derived).**
- If the missing part is a fixed fraction of the kappa J block, the coefficient 4 in P_T(0) = -kappa J would be about 2.9-3.0 (f = -0.257 +-0.013 is 0.5 sigma from -1/4; the 7 ko = G = 2 radii are not independent of the earlier f = -0.259 +-0.025).
  Session 2 found no derivation giving 3 and the polar-coordinate identity reproduced 4 (sympy). So this is a pointer to WHICH ke^1.5 term to re-examine (the layer integrals I1 times kappa, i.e. a layer curvature correction or the
  second-order layer entering the slip), not a corrected coefficient. My order counting (session 2) puts the layer's curvature corrections at ke^2; the ko^1.5 scaling of the missing part is what a kappa-corrected f1 layer would produce, so that counting is the first thing to recheck.
- Caveats: a ko^1.5 / kappa^2 piece is exactly what grows fastest with the expansion parameter kappa sqrt(ke ko): at a = 0.5, ko = 4 this is 0.22 (ke = 0.003125) to 0.63 (ke = 0.025), so the ke -> 0 fit for that case leans on its smallest ke
  and its M1/M2 spread (+-15%) is the largest. ke = 0.0015625 not used (grid band), ke < 0.003 not tested. Only a = 0.5 and 1 for the ko/G cases.

### Ring leftover, session 4 (2026-12-13): re-derivation, then per-wall slip and layer flux read off the kinetic profile. Result: the shortfall is in the SLIP, not mainly in the flux; the effective coefficient of kappa J in the slip comes out near 3.3 +-0.3, not 4. No derivation of a 3 found.
**Re-derived (analytic, by hand; ringderiv.py identities reused, nothing new in sympy).**
- Exact ring hierarchy: n-th equation 1/2 (h_{n-1}' + h_{n+1}') - ((n-1) h_{n-1} - (n+1) h_{n+1}) / (2 r) = -rate_n h_n (ko = l_o/L, ke = l_e/L, ko is NOT multiplied by ke). n = 2 gives (h1 + h3)' = (h1 - 3 h3)/r - 2 h2/ke, so with h3 = -h1 + eps: eps' = (4 h1 - 3 eps)/r - 2 dh2/ke. dh2 (layer part of the stress) is fixed by the n = 1 momentum equation with friction rate ke/G^2: dh2 = O(ke^2.5), contributing O(ke^2) to eps(0). So P_T(0) = eps(0)/8 = -kappa J again; this step is robust as an identity.
- Wall condition exact: h_o = -sgn(v_n) h_e at the wall, h_e = -ke (v.grad h_o)_even exactly (all even modes relax at 1/ke), i.e. the wall identity keeps the angular curvature term -ke kappa sin p d_p h_o; its size is O(ke^2 kappa) (bulk odd content at the wall is 2 u_t = O(ke), layer content O(ke)). So no missing term found in step 2.
- Bulk wall data re-checked: h3 = ko ke (u'' - 3 kappa u')/2 at the wall (up to the u/r^2 term, which carries u_t = O(ke)); equals 'w'/2 - 2 kappa w' with w the vorticity. The ring bulk ke*ko correction is proportional to nabla^4 u with the vector Laplacian (verified by hand: sigma'' + 5 sigma'/r + 3 sigma/r^2 = nabla^4 u / 2), as ring.theory uses.
- Order counting redone with eta = ke/delta = sqrt(ke/ko) and eps = kappa delta (both ~ ke^0.5), delta = sqrt(ke ko): the flat ke^1.5 terms are O(eta ke), the kappa J terms are O(eps ke) (kappa ke^1.5 sqrt(ko) = eps ke), layer curvature corrections are O(eps eta ke) ~ ke^2. Reason the kappa J term is first order: the layer's own P_T^L(0) vanishes at zeroth order in eps, so its first nonvanishing value is the curvature term. This is consistent with the old counting; it does not locate the shortfall.
- Constriction cross-check (hot.neck_response with pieces scaled; a = 0.15, ko = G = 2): the kappa pieces T3..T6 carry 23.5 of the 59.1 predicted coefficient (40%; a = 0.05: 2.0 of 7.0). Scaling them by 0.75 gives 53.3 (6.5), by 0 gives 35.6. Earlier independent fits: 55-57, i.e. leftover -2.7 +-0.3 ... -7 +-3: consistent with a 10-30% shortfall on the kappa block, not tighter. The kappa-block response there comes entirely from the convex (kappa > 0) wall segments (concave segments: shift under 0.1), so the constriction cannot separate 'convex only' from 'all kappa' either.
- Reciprocity (measured, not proved): with A the layer matrix (hot.coefficients), d0 the f0 wall data and mom the slip moments <cos |sin|^3 cos(m theta)>, A d0 = -4 mom exactly for every m >= 5 (first entries modified by the a1 = a3 coupling), and C1 / (I0 / 2) = 0.99994 at N = 801. So C1 = I0/2 is a reciprocity (slip response of f1 equals flux of f0), not an accident; T3 and T4 of g3 are therefore numerically identical by construction.

**Measured (new tool: ringslip.py, ringslip_scan.py; ring.kinetic(profile=True) returns r, j = <sin p h>).** Kinetic current-density profile on the ring, converged: nth = 256/384/512 at nr = 201 (fixed order-2 Richardson on the last pair, band from orders 1.5-3), nr correction from 201/401/801 at nth = 128 (order 2, band from 1.5); profile band 3e-5 to 7e-5 absolute. In the interior (more than 7 delta from both walls) the profile is fitted with u0 + ke u2(g1) + c_in chi_in + c_out chi_out (the theory's own bulk operator; fit rms 1e-7 to 5e-6); c = slip correction beyond g1 at each wall (u at the wall). The layer flux J is the integral of the residual (profile minus fitted bulk) over 7 delta from the wall.
Angular grid matters: at ke = 0.002, nth 128 -> 256 changes the profile by 2.2e-3 (0.5%); nr 401 -> 801 by 4e-5. nth = 384 at nr = 401 needs 3.1 GB, nth = 512 at nr = 401 is killed (memory); nth = 512 at nr = 201 needs 2.8 GB.
a = 0.5, ko = 1, G = 2, inner (convex) wall, ratios measured/g3-predicted (J: layer flux; slip: correction beyond g1):

| ke | J ratio | slip ratio | c_eff, J predicted | c_eff, J measured |
|---|---|---|---|---|
| 0.004 | 0.635 | 0.833 | 3.26 | 5.14 |
| 0.003 | 0.674 | 0.843 | 3.31 | 4.91 |
| 0.002 | 0.731 | 0.850 | 3.34 | 4.57 |
| 0.0015 | 0.777 | 0.846 | 3.32 | 4.27 |
| 0.001 | 0.858 | 0.814 | 3.18 | 3.70 |

c_eff = (slip measured - g3 part without the kappa J block (T1 + T2 + T3)) / (kappa J). The identity P_T(0) = -kappa J predicts 4. Other cases (ke in brackets): (a, ko, G) = (0.5, 2, 2): c_eff(J pred) 3.25 (0.002), 3.28 (0.0015); (1, 1, 2): 3.51 (0.003), 3.45 (0.002); (0.5, 1, 0.5): 3.36 (0.002). Slip ratios 0.82-0.90.
- Measured: with the predicted J the effective coefficient is 3.2-3.5 and flat in ke over 0.0015-0.004 in six cases (ko 1-2, a 0.5-1, G 0.5-2). With the measured J it falls from 5.1 to 3.7 as ke falls, because the measured J is 14-37% below the predicted one at these ke.
- Measured: the J deficit shrinks as ke falls (ratio 0.635 -> 0.858), as a relative O(kappa delta) correction (kappa delta = 0.13-0.063) with a large coefficient would; it is not a clean sqrt(ke) law (deficit/ke 91, 109, 134, 149, 142). At ke = 0.001 the J and slip values carry a noise floor: the outer wall, where g3 and J are tiny, 'measures' +3e-5 in slip and -5.9e-6 in J (predicted 1e-6, 8e-7) at every ke, i.e. ~4% of the inner slip and ~6% of the inner J at ke = 0.001. Do not read the ke = 0.001 row beyond that.
- Measured: this is the first direct per-wall measurement (step 1f). It agrees with the current-based fits (session 3: factor ~0.75, i.e. c = 3.0) in sign and size, and gives 0.82 rather than 0.75 for the slip; the flat part of g3 (9.6% of the slip at ko = 1, 5% at ko = 2, 17.6% at a = 1) was taken as correct, and an error of 100% in it would move c_eff by 0.2-0.5.
- Empirical, NOT derived: the data say the kappa J term enters the slip with a coefficient near 3.3 +-0.3 instead of 4. The re-derivation above still gives 4 (and 3 is not what the hierarchy gives), so either an effect I have not identified acts at the same order, or the ke range reached (kappa delta 0.06-0.13, J off by 15-35%) is not asymptotic and c_eff(J pred) = 3.3 is a plateau of higher-order terms. The flatness of c_eff(J pred) over a factor 4 in ke and its agreement over ko, a, G argue against the second reading but do not exclude it; ke < 0.001 would need nth > 512 (not possible at 3 GB with this solver).
- Step (i), 2026-12-13, a = 2, ko = 1, G = 2 (kappa delta = 0.03-0.04): J ratio 0.874 (ke = 0.003), 0.917 (0.002), so the flux deficit does shrink with kappa delta; slip ratio 0.935, 0.895; c_eff(J pred) 3.63, 3.40 (J meas 4.15, 3.71). The flat part of g3 is 30% of the slip here, so c_eff is much more sensitive to any error in C0/C1 (a 30% error in the flat part moves c_eff by about 1); the two ke values differ by 0.23. Measured: c_eff does NOT move to 4 at smaller kappa; not a sharp test.
- Cleanest case, 2026-12-13: a = 0.5, ko = 4, G = 2 (flat part of g3 only 2.6% of the slip; kappa delta 0.13, 0.11): ke = 0.001: J ratio 0.675, slip ratio 0.814, c_eff(J pred) 3.236 (J meas 4.79); ke = 0.0007: 0.731, 0.817, 3.248 (4.44). Here an error of 100% in the flat part moves c_eff by only 0.1, so c_eff(J pred) = 3.24-3.25 is the best-determined value (still +-0.2 from profile noise, ~4% in slip at ke <= 0.001). Measured: slip = flat + c kappa J with c about 3.25 over ko = 1, 2, 4. Not derived; 13/4 is a number, not a mechanism.
- Direct test of the exact identity on the kinetic harmonics (2026-12-13, ringident.py; ring.kinetic(profile='full'); harmonics h_m = 2<sin(m p) h>, nth = 256/384/512 at nr = 201 with order-2 Richardson, band 1e-4 in h1, 9e-5 in h3; bulk fields from the fitted Chebyshev bulk with EXACT derivatives; numerical gradients of derived bulk fields gave nonsense, discarded). Terms of eps^L(0) = -int [(4 h1L - 3 epsL)/r - 2 dh2/ke] dr, relative to the measured eps^L(0):
  | case | kappa delta | eps^L(0) | -int 4 h1L/r | +int 3 epsL/r | +int 2 dh2/ke | sum | R = eps^L(0)/(-4 kappa int h1L) |
  |---|---|---|---|---|---|---|---|
  | a = 0.5, ko = 4, ke = 0.001 | 0.126 | 8.68e-3 | 1.069e-2 (1.23x) | -1.11e-3 (-0.13x) | -1.3e-4 (-0.015x) | 9.45e-3 | 0.74 |
  | a = 0.5, ko = 1, ke = 0.002 | 0.089 | 3.63e-3 | 4.07e-3 | -2.7e-4 | +2.9e-4 | 4.09e-3 | 0.78 |
  | a = 0.5, ko = 1, ke = 0.001 | 0.063 | 1.4e-3 | 2.36e-3 | -7.0e-4 | +7.9e-4 | 2.46e-3 | 0.49 (noise: sum misses eps^L(0) by 77%) |
  Measured: the identity closes to 9-13% at kappa delta 0.09-0.13, so it is not violated; but the terms are NOT in the asymptotic proportions 1 : 0 : 0 there. The 1/r variation across the layer and the -3 kappa eps term (I had called them O(ke^2); asymptotically they are, numerically at kappa delta ~ 0.1 they are 10-25% each) put eps^L(0) at 0.74-0.78 of the asymptotic 4 kappa |int h1L|, i.e. close to 3.25/4 = 0.81. The dh2 term is 1.5-2% at ko = 4 (max |dh2| is ~1e-4, not ke^2.5: it is the bulk ke^2 ko-corrections I only partly subtract, so this is an upper estimate).
  The test fails at smaller kappa delta (eps^L(0) is a difference of O(5e-2) numbers; floor about 1e-3), so it cannot show R -> 1 as kappa delta -> 0.
- WITHDRAWN in session 5 (see below; extrapolation mismatch in ringident.py and wrong reference J). Former reading: the effective coefficient 3.25 may be a finite-kappa-delta effect of terms the leading identity drops, which vanish only like kappa delta, not a wrong 4. Support: size of the dropped terms (0.74-0.80 vs 0.81 needed); the a = 2 cases (kappa delta 0.03-0.04) read 3.4-3.6, drifting up. Against / unresolved: c_eff(J pred) is flat at 3.2-3.35 over kappa delta 0.063-0.126 at a = 0.5, and the J deficit is separate. A decisive test needs kappa delta <= 0.03 at a signal level the profile method cannot reach here (a = 2 has 30% flat part).
- Nothing adopted: g3, hot.py, ring.theory unchanged.

### Ring leftover, session 5, step g0: first-order kappa delta terms of the identity. Result: they RAISE the coefficient; they do not give 4 -> 3.2
**CORRECTION of session 4.** The 'R = 0.74-0.78' of the ringident.py table (and the reading that the dropped terms explain 3.25) is WRONG and withdrawn. Two errors:
(1) ringident.py extrapolated the harmonics in angle only, but subtracted a bulk fitted to the nr-corrected profile (int h1L -1.48e-3 against -1.11e-3 from ringslip, a = 0.5, ko = 4, ke = 0.001), and its bulk h3
left out h4 and higher (interior tail -1.6e-4 where the layer is dead). (2) R is relative to the MEASURED J, while c_eff = 3.25 is relative to the PREDICTED J: R must not be compared with 3.25/4.
**Derived (by hand; not in sympy).** n = distance from the inner wall, N = int n h1L / int h1L. Expanding 1/r in eps' = (4 h1 - 3 eps)/r - 2 dh2/ke, with dh2' + 2 dh2/r = -2 (ke/G^2) h1L:
R = eps^L(0) / (-4 kappa int h1L) = 1 + kappa N (2 - 1/(kappa G)^2) + O((kappa delta)^2). Parts: 1/r variation -kappa N, -3 kappa eps +3 kappa N, dh2 -N/(kappa G^2) (the dh2 term is first order, not ke^2.5 as before).
The leading layer functions are positive, so N > 0 and R > 1. N is exact from their moments (g0.py: int Y0 = 0.090064, int chi Y0 = 0.048504, int Y1 = 0.212207, int chi Y1 = 0.125000).
At kappa delta = 0.063 ... 0.126: R = 1.07 ... 1.14, i.e. 4R = 4.3 ... 4.6.
**Measured (g0check.py: same nr + nth extrapolation on both sides, bulk h2, h3 from the exact hierarchy with 3 fixed-point sweeps).** Bulk sweeps are asymptotic: 4 or more amplify derivative noise (wall h3 scatters 2e-4), 9 diverge.
| a, ko, ke | kappa delta | J/J_pred | R measured (h3 band) | R first order | c_P = -eps^L(0) / (2 kappa J_pred) | c_eff (slip) | X = c_eff / c_P |
|---|---|---|---|---|---|---|---|
| 0.5, 4, 0.001 | 0.126 | 0.675 | 1.078 (0.024) | 1.144 | 2.91 | 3.24 | 1.11 |
| 0.5, 4, 0.0007 | 0.106 | 0.731 | 1.013 (0.007) | 1.121 | 2.96 | 3.25 | 1.10 |
| 0.5, 1, 0.004 | 0.126 | 0.635 | 1.117 (0.024) | 1.143 | 2.84 | 3.26 | 1.15 |
| 0.5, 1, 0.002 | 0.089 | 0.731 | 1.029 (0.003) | 1.101 | 3.01 | 3.34 | 1.11 |
| 2, 1, 0.002 | 0.022 | 0.917 | 0.85 (not usable) | 1.013 | 3.11 | 3.40 | 1.09 |
- The identity now closes to 0.1-0.2% in all five. Term by term at (0.5, 1, 0.004): 0.941, 0.192, -0.015 against first order 0.933, 0.202, -0.004.
- Uncertainty: the h3 band above does not cover everything. The measured dh2 term is -0.015 ... -0.06 against -0.004 predicted (a = 2: -0.15 against -0.01), so take about +-0.06 on R (more at a = 2, which decides nothing).

### Ring leftover, session 5, step g: the layer flux at finite kappa delta. Result: the curved layer explains most of the J deficit
**Derived (layer.py; our derivation, not checked by a second person).** At leading order in ke/ko the ring layer is closed at FINITE kappa delta: e = T o with e_2 = 0 (momentum balance), o = T e for odd m >= 3,
then h1 = -h3 + eps with eps' = k (eps - 4 h3), k = kappa delta / (1 + kappa delta chi). Wall data for m >= 3 as in the flat layer (curvature terms there are O(ke kappa)). Solved numerically, no fitted constant.
Checks: kappa = 0 gives I0, I1 to 1e-5 (M = 100, n = 1200); the small-kd identity coefficient is 1.077 / 1.178 for the two wall data, equal to g0's moment values (independent route).
First order: d ln J / d(kappa delta) = -3.78 (strain data f0), -4.26 (f1). The first-order form is poor at kappa delta ~ 0.1 (0.47 against 0.61 finite): use the finite solve.
**Measured comparison** (J measured: ringslip_scan.py, sessions 4 and 5):
| a, ko, ke | kappa delta | J/J_flat measured | curved layer | layer c_P = 4 R J/J_flat | measured c_P (g0 table) | c_eff (slip) |
|---|---|---|---|---|---|---|
| 0.5, 1, 0.004 | 0.126 | 0.635 | 0.614 | 2.79 | 2.84 | 3.26 |
| 0.5, 1, 0.003 | 0.110 | 0.674 | 0.652 | 2.91 | | 3.31 |
| 0.5, 1, 0.002 | 0.089 | 0.731 | 0.700 | 3.08 | 3.01 | 3.34 |
| 0.5, 1, 0.0015 | 0.077 | 0.777 | 0.732 | 3.18 | | 3.32 |
| 0.5, 1, 0.001 | 0.063 | 0.858 | 0.773 | 3.31 | | 3.18 (at the session-4 noise floor) |
| 0.5, 4, 0.001 | 0.126 | 0.675 | 0.613 | 2.78 | 2.91 | 3.24 |
| 0.5, 4, 0.0007 | 0.106 | 0.731 | 0.659 | 2.94 | 2.96 | 3.25 |
| 2, 1, 0.003 | 0.027 | 0.874 | 0.893 | 3.68 | | 3.63 |
| 2, 1, 0.002 | 0.022 | 0.917 | 0.912 | 3.74 | 3.11 (not usable) | 3.40 |
- Measured: at a = 0.5 the curved layer matches J within 0.02-0.06 (ke = 0.001 excluded) and c_P within 0.12; kinetic J is systematically a little higher. Not explained.
- So the kappa J slip term does need a kappa delta expansion rather than a new coefficient (layer c_P -> 4 as kappa delta -> 0), mainly because J falls, not because of the identity's dropped terms.
[Session 6 update: (1) located by wallident.py, see 'Session 6, step (l)': it sits in the order-ke bulk slip term, not in the layer; (2) tested by ringcurved.py, see 'Session 6, step (k)': not removed on unflagged points.]
**Still open.** (1) X = c_eff / c_P = 1.10-1.15 (first four usable rows): the measured slip exceeds flat - 4 P_T(0). The wall identity of step 2 misses something at these kappa delta. X -> 1 as kappa delta -> 0 is a HYPOTHESIS; the data do not show it.
(2) These are O(kappa delta) RELATIVE corrections, i.e. ke^2 terms: they do not change the ke^1.5 coefficient. They explain the finite-ke per-wall measurement, NOT YET the ke -> 0 current leftover of sessions 2-3
(missing/block flat in ko = 1, 2, 4, whereas a kappa delta effect grows like sqrt(ko) at fixed ke). The current fits may have been biased by this strongly curved ke dependence; untested.
Nothing adopted: g3, hot.py, ring.theory unchanged. Nothing claimed new (no new literature search this session).

### Session 6, step (k): does the curved layer change the ring current leftover? CRITERIA WRITTEN BEFORE ANY RESULT WAS LOOKED AT (2026-12-13)
**Procedure (fixed in advance).** No new kinetic runs: kinetic limits K and bands come from ringscan.csv (7 radii, ko = G = 2) and ringko.csv (12 cases) through ringscan.limit, unchanged. Theory change: on each wall the g3 kappa J block
4 kappa sqrt(ko) (I0 A + ko I1 B) is replaced by the curved-layer value (-eps(0)/2) / sqrt(ke) per ke^1.5 (layer.py, no fitted constant; same wall data A, B; same kinetic extrapolation; same M1/M2 fits and bands, M1 = c + d sqrt(ke) over ke = 0.0125 ... 0.003125, M2 = c + d sqrt(ke) + e ke over 0.025 ... 0.003125).
The theory current is old + ke^1.5 (r1 + Delta(ke)), where Delta(ke) = current response to the wall values [(-eps(0)/2) - 4 kd J_flat] / sqrt(ke) (kd = kappa sqrt(ke ko), J_flat = I0 A + ko I1 B), same Chebyshev operator as hot.ring_response.
Outer wall (kappa < 0): k = kd/(1 + kd chi) is singular at chi = 1/|kd|; the layer solve is cut at chi_c = min(30, f/|kd|, 1/delta) and the result is shown for several f (and with the ring-width cutoff 1/delta); also reported: inner-wall-only version (Delta applied on the inner wall only).
**Order counting written first (derived, not measured).** Delta is O(kd^2)/sqrt(ke) = O(sqrt(ke)) relative to the ke^1.5 coefficient, i.e. it is a ke^2 term. It therefore CANNOT change the true ke -> 0 coefficient c of new error/ke^1.5; in the fit forms it can only move d (the sqrt(ke) coefficient) and, through fit bias, the fitted c. So the formal expectation is 'unchanged'; what the test measures is how much of the fitted leftover is fit bias from a strongly curved ke dependence (the possibility named at the end of session 5, 'open (2)').
**What counts as what.** Quantity: pooled f = missing / (4 kappa J block), the c0-free pooled regression of ringko.py fit (now f = -0.256 +-0.012 over 19 points, all of g3 -0.247) and the per-case missing / block ratios (-0.25 to -0.28 at a = 0.5, 1; ko-flat), 'missing' = -(mean of M1, M2 leftover); block = flat 4 kappa J block response as before (not the replaced one), so old and new are compared in the same units.
- LEFTOVER REMOVED: pooled |f| <= 0.05 and every a = 0.5, 1 case within 2 sigma of 0 (sigma as before: M1/M2 spread + fit error, floor 0.05).
- LEFTOVER REDUCED: pooled |f| between 0.05 and 0.20 (a drop of more than 2 sigma_f = 0.026 and at least 20%) or a majority of the a = 0.5, 1 cases down by more than their own sigma.
- LEFTOVER UNCHANGED: pooled |f| within 0.03 of 0.256 (|f| 0.226 ... 0.286, about 2 sigma_f) and per-case changes inside their sigma.
- LEFTOVER WORSE: pooled |f| > 0.286.
- ko DEPENDENCE: now flat: missing/block = -0.273, -0.254, -0.270 for ko = 1, 2, 4 (a = 0.5; sigma about 0.05 each). Counted as unchanged if the ratio (ko = 4)/(ko = 1) of missing/block stays within its propagated 1 sigma band around 1 (about 0.8 ... 1.2); if the replacement removes more at ko = 4 than at ko = 1 (kd grows like sqrt(ko) at fixed ke) the ratio leaves that band and I will say the ko dependence has changed, and in which direction.
**Flags (fixed in advance).** (A) |kd| > 0.2 at either wall of the point; (B) layers overlap: 2 chi_99 delta >= 1 with chi_99 = 3.2 (99% of the flat layer flux is inside chi = 3.2, f0 and f1 both; measured on layer.solve(0) today), i.e. delta >= 0.156, ke ko >= 0.0244. Fits are shown with all points and without flagged ke points (a case needs >= 2 unflagged ke for an exact 2-parameter M1, labelled 0 dof; fewer: no fit), and the pooled fit with and without the cases whose lowest ke (0.003125) is itself flagged.
Hypothesis, stated before the result: little change of the fitted c, a possible shift of f of a few hundredths at most, ko dependence unchanged. If that is wrong the data decide.
**RESULT of step (k) (2026-12-13; `python ringcurved.py run def f03 f07 rw` (about 2 min), `table`, `extra`, `scaling`; layer values cached in ringcurved.csv; 133 layer solves at M = 100, n = 1200).** Nothing adopted; g3, hot.py, ring.theory unchanged.
*Checks.* With Delta = 0 the code reproduces ringko.py exactly (pooled c0-free fit f = -0.256 +-0.012, chi2 2.7/17, 19 points). The curved block equals the flat block as kd -> 0 (layer.py check, I0, I1 to 1e-5).
*Derived (order counting, written before the run):* Delta is a ke^2 term, so the true ke -> 0 coefficient cannot change; only the fit can.
*Measured, a = 0.5 and 1, G = 2 (missing = -leftover, M1/M2 mean; the flat kappa J block as the unit, as before):*
| case | missing old | missing new (all points) | missing/block old -> new |
|---|---|---|---|
| a = 0.5, ko = 1 | 8.76 +-1.55 | 5.00 +-2.24 | -0.273 -> -0.156 |
| a = 0.5, ko = 2 | 22.4 +-3.0 | 5.25 +-3.89 | -0.254 -> -0.059 |
| a = 0.5, ko = 4 | 66.5 +-9.8 | -4.9 +-5.8 | -0.270 -> +0.020 |
| a = 1, ko = 1 | 3.15 +-0.86 | 2.80 +-0.98 | -0.338 -> -0.300 |
| a = 1, ko = 2 | 6.61 +-1.19 | 4.76 +-1.33 | -0.260 -> -0.187 |
| a = 1, ko = 4 | 18.9 +-2.9 | 9.70 +-2.34 | -0.268 -> -0.137 |
Pooled over the 19 points (c0 free): f = -0.256 +-0.012 (chi2 2.7/17) -> -0.093 +-0.009 (chi2 58.6/17); c0 +0.27 -> +0.37. Inner-wall-only version: -0.093 +-0.009 (chi2 57.2/17), the same.
Cases whose lowest ke is unflagged (18 points): -0.254 -> -0.111 +-0.009 (chi2 31.5/16). Unflagged ke points only (12 points, a >= 1): -0.295 +-0.033 -> -0.231 +-0.033 (chi2 5.7/10 -> 6.1/10). At a = 0.5 the unflagged points are at most one per case (ko = 4: none), so no fit is possible there without flagged points.
*Outer-wall cutoff (item 3):* the pooled f is -0.093 for chi_c = 0.3, 0.5, 0.7 /|kd| and -0.092 with the ring-width cutoff 1/delta too; the a = 0.5 mean missing changes by at most 0.4 (ko = 4: -4.6 ... -5.0; ko = 1, 2: 5.25-5.29, 5.00). The outer-wall term is not what matters: inner-only and both walls differ by under 0.01 in every number above. Largest spread between the four cutoff variants relative to the inner-wall Delta: 0.10 (at points where the outer Delta itself is small). Result does not depend on the cutoff at the level of these tables.
*Model-free (no fit): m(ke) = -y/block per ke point* (extra, first table): old values -0.37 ... -0.57 (a = 0.5, G = 2) drifting toward -0.25 as ke falls; new values at a = 0.5, G = 2: ko = 1: -0.002, -0.003, -0.026, -0.107 (band +-0.037 at the lowest ke); ko = 2: -0.012, +0.006, +0.002, -0.034 (+-0.017); ko = 4: -0.038, -0.006, +0.011, +0.001. So at the sampled ke (0.025 ... 0.003125, kd 0.16-0.63, 3 of 4 points flagged) the curved layer takes the a = 0.5, G = 2 data to |m| <= 0.04 apart from the lowest-ke ko = 1 point. At a = 1, G = 2 the new m stays -0.10 ... -0.17 at every ke (flat in ke, i.e. a real ke^1.5 residual, not a fit effect; ko = 1: -0.13, -0.13, -0.15, -0.30 +-0.08). At G = 0.5, 0.35 it stays -0.1 ... -0.9 (the flat ke^2/G term is large there; not separated).
*Radius scaling (ko = G = 2; `python ringcurved.py scaling`):* missing x a, old: 11.2 +-1.5 (a = 0.5), 6.6, 4.6, 4.2, 4.1, 4.3, 5.0 +-1.5 (chi2 against a constant 19.4/6); new: 2.6 +-1.9, 4.8, 4.2, 4.0, 4.0, 4.3, 5.0 (weighted mean 4.23 +-0.53, chi2 1.1/6). So after the replacement the leftover is consistent with a constant 4.2 +-0.5 times kappa (kappa = 1/a) at every radius; before, a = 0.5 and 1 stuck out. That ~1/a part is what the replacement does NOT touch (a >= 2: kd <= 0.11, change under 0.2 in missing).
BUT the 1/a level is not stable against the ke range: with unflagged points only (ke <= 0.00625, M1 exact on 2 points, huge bands) missing x a = 9.4 +-1.5 (a = 1 ... 20), twice the all-points value 4.2, for the same data and the same radii where kd is irrelevant (a >= 2). So the size of the ke -> 0 leftover at large a is itself fit-range dependent by a factor 2 (flat-channel ke^2 residual and noisy lowest-ke points): do not quote 4.2 or 9.4 as the coefficient.
**Verdict against the criteria written above (each version stated, none chosen after the fact):**
- All points, pooled c0-free fit: f -0.256 -> -0.093: 'LEFTOVER REDUCED' by the registered thresholds (0.05 < |f| < 0.20), and chi2 jumps from 2.7/17 to 58.6/17: the 'proportional to the block' description no longer fits, because the a = 0.5 leftover is gone while the a >= 2 part (kd small, untouched) remains. The reduction is carried by points with kd 0.2-0.63 (flag A) or overlapping layers (flag B), where the leading-order layer is doubtful: NOT a reliable removal.
- Unflagged points only: -0.295 -> -0.231 (+-0.033): inside the 'UNCHANGED' band around 0.256 (0.226 ... 0.286), a 22% reduction relative to its own old value, about 1.4 sigma of the difference: UNCHANGED within these errors.
- Never 'removed' (|f| <= 0.05 not reached; the a >= 2 part and the a = 1 residual -0.10 ... -0.17 of the block stay), never 'worse'.
- ko dependence at a = 0.5 changes with all points (missing/block ko4/ko1: 0.99 +-0.23 -> -0.13 +-0.16; the new ko = 4 value is +0.02 +-0.02); at a = 1 the ratio goes 0.79 -> 0.46 (-0.338, -0.260, -0.268 -> -0.300, -0.187, -0.137). Every ko = 4 and a = 0.5 point is flagged, so this is where the leading-order layer is least reliable; the ko dependence 'changes' in the registered sense but not on trustworthy points.
- My hypothesis written before the run ('little change of fitted c, f shifts by a few hundredths at most, ko dependence unchanged') was WRONG on the all-points fit (f moved by 0.16 and the a = 0.5 leftover nearly vanished) and right for the unflagged points and for a >= 2.
**Reading (hypothesis, not derived).** The large leftover at a = 0.5, 1 in sessions 2-3 was mostly a fit bias from the strongly curved ke dependence (kappa delta 0.15-0.6), as session 5 suspected; what remains is a leftover proportional to kappa that does not depend on kd and sits at a >= 2 unchanged. Its size is range dependent (4.2 vs 9.4 times kappa), so session 3's '26% of the block' should be read as an upper estimate that the curved layer lowers for the strongly curved cases, not as a measured coefficient of the asymptotic theory. Not tested: whether the omitted first-order G term of the identity (g0: -N/(kappa G^2), not in layer.py) matters at G = 0.35, 0.5 (it is of the same size as the +2 kappa N term there: the small-G rows are least certain).

### Session 6, step (l): where the 10-15% sits (2026-12-13; wallident.py; diagnostic only, nothing adopted)
**Method (derived; our derivation, not checked by a second person).** Kinetic ring: h = sum_m h_m(r) sin(m p), h = 0 on the incoming half at the wall, so with S_mk = sigma(m-k) - sigma(m+k), sigma(j) = 2 sin(j pi/2)/(pi j), the wall condition is exactly h_m(a) = -sum_(k even) S_mk h_k(a) (odd m). Projected on v_t v_n^2 = (sin p + sin 3p)/4: identity W, (h1 + h3)(a)/8 = sum_k w_k h_k(a), w_k = -(S_1k + S_3k)/8.
Split bulk/layer (bulk = fitted bulk + exact hierarchy, 3 sweeps, as g0check): u/4 = [T1 - h3b/8] + T2 - P_T(0), T1 = sum w_k h_k^b(a) (even harmonics of the bulk), T2 = sum w_k (h_k - h_k^b)(a) (layer), P_T(0) = eps^L(0)/8. Theory: T1 - h3b/8 = ke tsign g1/4 (order ke), T2 = flat/4, P_T(0) = -(block)/4. By W the accounting (c_in - flat)/4 + P_T(0)_measured = (T1 - h3b/8 - ke tsign g1/4) + (T2 - flat/4) holds identically (checked: -1.328e-4 both ways at ke = 0.001).
Harmonics 1 ... 60 at the inner wall, same nth + nr extrapolation as g0check (nth 256/384/512 at nr 201, nr 201/401/801 at nth 128, orders 2; bands from 1.5/3). The 6 runs per case take 40 s.
**Measured (a = 0.5, ko = 4, G = 2, ke = 0.001, kappa delta 0.126; flat part 2.6% of the slip).**
- Truncation: W closes to 1e-9 (0.0002% of (h1+h3)/8 = 4.2269e-4) at K = 60 even harmonics, 1e-7 at K = 16, 3e-5 at K = 2; T2 = -4.7426e-5 (K = 16) -> -4.7532e-5 (K = 60); the per-k terms fall like 1/k^2 (k = 2: +4.53e-4, 4: -2.7e-5, 6: -2.5e-6, 8: -6.8e-7). The single-m wall conditions converge only like 1/K (m = 1: 0.24% short at K = 60, m = 3: 0.9%, m = 5: 3%), which is why the combination w_k is the one to use. Truncation changes nothing at the level of the excess (1.3e-4).
- Grid/extrapolation: T2 -4.753e-5 (main), -4.839e-5 (order 1.5), -4.764e-5 (order 3): +-1e-6; P_T(0) +-1e-6 (0.1%). Bulk fixed-point variants (sweeps 3/4, degree 16/20/24): h3b(a) moves 0.3%, X - 1 by up to 0.018 (ke = 0.001), 0.008 (0.0007), 0.018 (ko = 1, ke = 0.004), 0.003 (ko = 1, ke = 0.002): take these as the uncertainty on X - 1 below (the 3-sweep value is the lowest-noise one, as in g0check).
- **Layer terms are fine.** T2 (layer even content) = -4.753e-5 against flat/4 = -4.368e-5: difference -3.9e-6 (9% of a term that is 2.6% of the slip). P_T(0) measured +1.1979e-3 against the curved-layer value +1.1459e-3 (+4.5%; 1.007 at ke = 0.0007) and the flat-J value +1.6452e-3 (-27%). So the layer identity and the curved layer carry no excess.
- **The excess is in the bulk term.** T1 - h3b/8 = +7.854e-3 against ke tsign g1[w0]/4 = +7.983e-3: -1.290e-4 (1.6% of the order-ke slip), 97% of the total excess (-1.33e-4 = (X - 1)/4 of 4 P_T(0) = 0.111; session 5 had X = 1.11).
- Evaluating the order-ke slip law g1 on the ACTUAL bulk field at the wall (fitted u, u', u'' instead of w0, dn w0: w 2.757 -> 2.734 (-0.84%), dn w -8.000 -> -7.966) removes 45% of it: -1.29e-4 -> -7.0e-5; the remaining quarter-excess is -7.4e-5 (X - 1 = 0.062 of 4 P_T). Same at ke = 0.0007: -6.75e-5 -> -3.80e-5, remaining 0.055. Reading (derived by counting, partly tested here): ke g1 times the slip-induced change of the wall vorticity is O(ke) x O(slip) = ke^2, a self-consistency term, not a layer term; it is not in g3 and need not be (g3 is O(ke^1.5)).
- The remaining 0.055-0.09 of 4 P_T (0.9% of the order-ke slip, 7e-5 at ke = 0.001) is not identified. Part of it is bulk ke^2 ko content the leading-order g1 omits (the bulk h4 term adds +0.4% to T1: +1.9e-5, k = 4 step of the cumulative sum); I did not derive the rest. NOT claimed.
**Does it scale with kappa delta?** Table (usable cases only; a = 1, ko = 4, ke = 0.002 has no interior (14 delta = 1.25 > 1), its fit is empty: excluded). X - 1 against the measured P_T, uncertainty = the bulk-variant range above:
| a, ko, ke | kappa delta | X - 1 | after actual-field g1 | P_T meas / curved layer |
|---|---|---|---|---|
| 0.5, 4, 0.001 | 0.126 | 0.111 +-0.018 | 0.062 | 1.045 |
| 0.5, 4, 0.0007 | 0.106 | 0.097 +-0.008 | 0.055 | 1.007 |
| 0.5, 1, 0.004 | 0.126 | 0.149 +-0.018 | 0.091 | 1.017 |
| 0.5, 1, 0.002 | 0.089 | 0.110 +-0.003 | 0.069 | 0.977 |
- Measured: X - 1 falls with kappa delta, as a power 0.8 (ko = 1) and 0.8 (ko = 4) of kappa delta (ratios 1.35 against 1.42; 1.14 against 1.19), each with an uncertainty of about +-0.5 in the exponent from the two points; a constant (exponent 0) is 1.6 sigma from the ko = 1 pair. So the data are consistent with an O(kappa delta) relative excess (a ke^2 effect, as the order counting says) and weakly disfavour a ke^1.5 one; four points over a factor 1.4 in kappa delta do not prove it.
- At the same kappa delta = 0.126 the excess differs with ko (0.149 at ko = 1, 0.111 at ko = 4), so it is NOT a function of kappa delta alone; roughly (X - 1)/kappa delta = 1.2 (ko = 1), 0.9 (ko = 4). Not explained.
- X -> 1 as kappa delta -> 0 remains a hypothesis: the smallest kappa delta here is 0.089.
**What this means for the earlier readings (hypothesis, not derived).** The 'slip 10-15% above 4 P_T(0)' of session 5 sits in the order-ke bulk slip term evaluated on the leading-order field, about half of it is the slip-induced change of the wall vorticity, and it is a ke^2-type relative correction; it is not evidence of a missing layer term in g3. This agrees with the step-(k) finding that the curved layer removes the strongly curved part of the leftover and leaves a kappa-proportional piece at a >= 2.

**Step (m), first part (2026-12-13; wallident_m.py, diagnostic): what the remaining bulk mismatch is made of.** Split of T1 - h3b/8 by harmonic against ke tsign g1[actual field]/4 (inner wall, a = 0.5, G = 2):
| ke, ko | k = 2 piece - h3b/8 minus theory | k >= 4 bulk harmonics | total (= remaining quarter-excess) | total / (theory) | per ke ko |
|---|---|---|---|---|---|
| 0.001, 4 | -8.85e-5 | +1.81e-5 | -7.04e-5 | -0.89% | 2.2 |
| 0.0007, 4 | -4.70e-5 | +9.0e-6 | -3.80e-5 | -0.68% | 2.4 |
| 0.004, 1 | -1.75e-4 | +7.2e-5 | -1.03e-4 | -1.1% | 2.8 |
| 0.002, 1 | -4.85e-5 | +1.86e-5 | -3.00e-5 | -0.64% | 3.2 |
Measured: h3b/8 (-7.4e-3 at ke = 0.001, ko = 4) is the largest piece of the bulk slip term, the k = 2 harmonic alone is 4.5e-4, k = 4 adds +1.9e-5, k = 6 -1.1e-6. The k >= 4 content partly cancels a mismatch of 0.85-2.4% in (k = 2 piece - h3b/8), so the net is 0.64-1.1% of the order-ke slip.
Hypothesis (not derived): the net mismatch is a second-order bulk term (ke ko relative, from the h3 feedback into h2 and the h4 coupling, which g1 omits): net/theory divided by ke ko is 2.2-3.2 in all four cases, roughly constant (a factor 1.5 spread, which is not a proof). If so, the remaining 0.055-0.09 of 4 P_T is a ke^2 bulk term and X - 1 would vanish as ke ko -> 0 at fixed a; the test is a case at smaller ke ko with a signal (item (o)).

**Step (m), part 2 (wallident_bulk.py, no kinetic data; diagnostic).** Pure-bulk test of the hypothesis above: field u0 + ke u2 (no slip beyond g1), the same exact hierarchy harmonics (3 sweeps, degree 24, harmonics to 12), net = [sum w_k h_k^b(a) - h3b/8 - ke tsign g1[actual]/4] relative to the theory term.
Measured (inner wall, G = 2): a = 0.5, ko = 4: -3.9, -3.7, -3.7, -3.7 per ke ko at ke = 0.002 ... 0.00025 (-1.49% at ke = 0.001); a = 0.5, ko = 1: -4.6 ... -4.45 per ke ko (-0.45% at ke = 0.001); a = 1, ko = 2: -0.41 ... -0.37 per ke ko. At ke = 0.004, a = 0.5, ko = 4 (kappa delta 0.25) it is -17% (-10.9 per ke ko): the fixed-point sweeps leave their regime there (layers fill the ring); disregard.
So the omitted bulk term is proportional to ke ko to 1-2% over a factor 8 in ke at fixed a, ko, with a coefficient that depends strongly on a (about 4 at a = 0.5, 0.4 at a = 1): this supports 'second-order bulk term, vanishing like ke ko' as a property of the hierarchy itself, not of the wall layer. NOT a match to the kinetic numbers: the pure-bulk net at ke = 0.001 is -1.49% (ko = 4) and -0.45% (ko = 1) against the kinetic -0.89% and (ke = 0.002) -0.64% / -0.91% bulk-only at ke = 0.002; the kinetic case also carries the ke^1.5 slip and its own fit noise. Same order, not the same number: unexplained by 0.3-0.6%. Still not derived analytically.

**Step (n) (ringcurved_G.py, sensitivity only, diagnostic).** layer.py omits the first-order G term of the identity (g0.py: R = 1 + kappa N (2 - 1/(kappa G)^2)). Test: the inner-wall curved block multiplied at every ke by R_G / (1 + 2 kappa N) from g0.predict (first-order factor, applied even where kappa delta is not small; outer wall unchanged), then the step-(k) fits repeated (baseline reproduced: -0.093 all points, -0.231 unflagged).
Measured: small-G rows move a lot, (a = 0.5, G = 0.5): missing 5.27 +-1.74 -> 2.25 +-2.06; (0.5, G = 0.35): 7.46 +-1.23 -> 1.32 +-1.20; (1, G = 0.5): 3.84 -> 2.25; (1, G = 0.35): 4.56 -> 1.32; G = 1, 2, 4 rows unchanged to the printed digits at a = 0.5, 1 where tested. Pooled f: all points -0.093 -> -0.048 +-0.009 (chi2 58.6/17 -> 53.2/17); unflagged only -0.231 -> -0.153 +-0.033 (chi2 6.1/10 -> 14.1/10).
Reading (hypothesis): the G term is large enough at G = 0.35, 0.5 to change the leftover there by 2-6 units, so the small-G rows of the step-(k) tables are not a clean test of the layer; but with it the unflagged fit gets worse (chi2 6.1 -> 14.1 for 10 dof), so these data do not support adding it as a factor like this. The factor is first order and was not derived at finite kappa delta: a layer solve with the G term (the e_2 momentum relaxation in layer.py) is the proper test, not done.

**Step (p) (diagnostic, 2026-12-13; inline script on ringcurved.analyse, old theory, ko = G = 2, a = 2 ... 20).** CORRECTION of the step-(k) remark that the a >= 2 leftover is 'fit-range dependent by a factor 2'. Raw points y(ke) = error/ke^1.5 (a = 2): -4.00, -3.50, -3.08, -3.48 (bands 0.02, 0.04, 0.12, 0.47 at ke = 0.025 ... 0.003125); the three high-ke points are a smooth trend of +0.5 per halving in ke, the lowest-ke point sits 1-1.6 sigma off that trend (a = 3, 5, 10, 20 look the same). The M2 fit (4 points) gives missing x a = 4.7 +-1.5 (a = 2), 4.5 +-1.5, 4.7 +-1.6, 5.1 +-1.6, 5.8 +-1.8; the exact 2-point fit on the two lowest ke gives 8.9 +-3.3, 9.1 +-3.5, 9.6 +-3.7, 10.8 +-4.0, 13.1 +-4.6; the 3-point M1 fits give 4.5 ... 4.2 +-0.8 (0.75-0.86; its error does not include the model error). The difference between the 4-point M2 and the 2-point fit is 4.2 +-3.6 (1.2 sigma) at a = 2: NOT significant. So the 'factor 2' is the noise amplification of the exact two-point fit, not evidence of a physical range dependence. What the data do say: at a >= 2 the ke -> 0 leftover times a is 4.5-5.8 +-1.5 (M2), consistent with a constant, but the sqrt(ke) trend is set by the high-ke points with tiny kinetic bands and the lowest-ke point is not on it at 1-1.6 sigma, so the model error of M1/M2 (not in the quoted errors) is the real limit. Still no coefficient to quote.

### Session 7, step 3 (ring ke^1.5), diagnostic only (2026-12-14; ringiter.py)
**What was done.** Option (o) (kinetic ring at kappa delta <= 0.06 with signal) was NOT attempted: the earlier notes already judge ke < 0.003 infeasible with the present ring solver and I added nothing that changes that. Option (m) (analytic second-order bulk term) was NOT derived. What I added is a size measurement for the closest cheap resummation: ringiter.theory = ringB.theory (krc = 0, p = 0; ring.theory untouched) with the wall vorticity and its normal derivative in the order-ke slip and in the layer taken from u0 + ke u2 instead of u0, iterated (iters = 0 reproduces ringB.theory exactly). This is the 'g1 on the actual field' idea of step (m) applied to the whole current.
**Measured (ko = 2 unless noted, G = 2; dQ = iterated minus plain, in units of Q0 ke^1.5, 1 sweep / 5 sweeps; the plain theory has no g3 here):**
| a, ko | ke = 0.0125 | 0.00625 | 0.003125 | 0.0015625 | dQ / (Q ke^2) at 0.0125 -> 0.0015625 |
|---|---|---|---|---|---|
| 0.5, 1 | -2.54 / -2.47 | -1.87 / -1.85 | -1.36 / -1.35 | -0.98 / -0.98 | -19.5 -> -24.3 |
| 0.5, 4 | -30.8 / -28.5 | -24.0 / -23.0 | -18.1 / -17.7 | -13.3 / -13.2 | -191 -> -317 |
| 1, 2 | -4.12 / -3.98 | -3.06 / -3.01 | -2.24 / -2.22 | -1.62 / -1.62 | -31 -> -40 |
| 2, 2 | -2.23 / -2.18 | -1.65 / -1.63 | -1.20 / -1.19 | -0.87 / -0.86 | -17 -> -21.5 |
| 10, 2 | -1.34 / -1.32 | -0.98 / -0.98 | -0.71 / -0.71 | -0.51 / -0.51 | -10.7 -> -12.7 |
Measured: the correction converges in 1-2 sweeps (1 vs 5 sweeps differ by 0.1-8%), has the sign of lowering the theory current, and per halving of ke falls by a factor 0.73-0.75 (about sqrt(ke)^0.9-1), i.e. in the current it behaves like a ke^2 term with a nearly constant, strongly ko-dependent coefficient (a ke^2 coefficient rising slowly toward small ke). Its size at the fit values of ke (1.3-30 units, rising with ko and for small a) is comparable to the recorded 'missing' values (about 4-9 units at a = 0.5-1, ko = 1-2). Direction: in the tables where the theory sits below the kinetic current (negative error), lowering the theory increases the discrepancy; I did NOT redo the comparison against the kinetic table, so this is a statement about the sign of the term, not a test of the leftover.
**Reading (derived from the order counting plus the measurement; hypothesis for the leftover itself).** Terms of this size and ke^2 scaling are not removable from fits of the form c + d sqrt(ke) (+ e ke) over ke = 0.003-0.025 without a model error of the order of the quoted leftover. This agrees with the step-(p) finding that the model error of M1/M2 is the real limit, and it supports (does not prove) reading the leftover as ke^2 contamination plus a small genuine ke^1.5 piece. No coefficient is claimed. A correct test needs either the ke^2 term of the slip derived (not done) or kinetic points at ke < 0.003 (judged infeasible).

### Session 7, step 4 (partial): Hall field layer terms in the channel, kinetic vs asymptotic (2026-12-14; inline scripts on channelB.kinetic / asymptotic)
**Retraction (derived by hand, checked against the code's conventions).** The 'sign inconsistency between Eq. 20e and Eq. 71' recorded earlier is not real. With t_i = eps_ij n_j (paper), the left wall (n = +x-hat) has t = -y-hat, so u_T.t = -u_T,y there. Eq. 20e then gives -sqrt(ke) d(dmu_T^3)/dx = -(1/sqrt(ko)) d/dchi = +(2/rc) u_T,y; [n t S] = +2G tanh(1/G) (u0'(-1/2) = +2G tanh) gives -(2G/ko) tanh T0; [t n n dS] = u_y'' = -4 gives -2 T1. This is exactly Eq. 71 as printed, which channelB.asymptotic uses (printed variant reproduces asymptotic to 1e-16). The bulk statement 'Hall field = (2/rc) u_total' also fits: the (2/rc) u_T term is just the layer part of (2/rc) u.
**Measured (channelB.kinetic nx = 600 / 1200, nth = 96 / 128, p = 0, ko = G = 2; Hall field = -d(mean h)/dx by np.gradient; near-wall region 0.3 < |x| < 0.47; sigma multiplies the (2/rc) u_T layer term, +1 = printed; sigma_LS = least-squares value; rms = rms difference theory - kinetic).**
| krc | ke | sigma_LS (nx 600 / 1200) | rms printed / sigma = -1 / sigma_LS (nx 600) | size of the term (rms) |
|---|---|---|---|---|
| 1 | 0.05 | +0.23 / +0.19 | 0.0085 / 0.0097 / 0.0076 | 0.0049 |
| 1 | 0.025 | -0.14 / -0.16 | 0.0030 / 0.0025 / 0.0018 | 0.0021 |
| 1 | 0.0125 | -0.02 / -0.04 | 0.0010 / 0.0010 / 0.0004 | 0.0009 |
| 2 | 0.05 | -0.56 / -0.57 | 0.0126 / 0.0083 / 0.0078 | 0.0063 |
| 2 | 0.025 | -0.66 / -0.69 | 0.0045 / 0.0020 / 0.0019 | 0.0025 |
| 2 | 0.0125 | -0.19 / -0.29 | 0.0013 / 0.0009 / 0.0005 | 0.0010 |
| 4 | 0.05 | -0.56 / -0.56 | 0.0142 / 0.0041 / 0.0006 | 0.0091 |
| 4 | 0.025 | -0.43 / -0.51 | 0.0041 / 0.0017 / 0.0006 | 0.0028 |
| 4 | 0.0125 | +1.08 / +0.46 | 0.0016 / 0.0026 / 0.0016 | 0.0010 |
For ke <= 0.00625 the term (0.0002-0.0004) is below the discretisation error of the kinetic Hall field (sigma_LS changes by a factor 1.5-2 between nx = 600 and 1200, and is +1 ... +20 at krc = 4), so those rows are not informative and are not tabulated beyond this remark (krc 1, 2: ke = 0.00625 sigma_LS 0.4-1.0 / 0.7-1.0; ke = 0.003125 1.1-0.9 / 2.4-3.6; krc 4: 3.7-20).
Measured: where the term is resolved (size >= 0.001, nx-stable), sigma_LS is between -0.7 and +0.2; sigma = +1 (printed) is 2-3.5x worse in rms than sigma = -1 at krc = 2, 4 and ke = 0.05, 0.025, and the best value is about -0.5 there; at krc = 1 the three are within 20-30% of each other. Reading (HYPOTHESIS): the full layer expression (T0, T1 and (2/rc) u_T together) does not reproduce the kinetic Hall field near the wall to better than 0.1-0.5% of the central value at ke = 0.0125-0.05 for krc >= 2, the printed (2/rc) u_T piece is not the cause (its derivation is verified above); candidates are the T0 / T1 pieces, ke^2 terms (the layer is 0.16-0.32 wide at these ke), and the kinetic gradient accuracy. Not separated. Fig. 8 (p = 4 layer functions) is NOT compared: no numerical data of the figure are available to me (only values read by eye earlier).

### Session 7, ring Hall field (2026-12-14; ringB.hall_field)
Implemented from Eq. 20e (derivation in the step-4 section): -d(dmu)/dr = (2/rc)(u0 + ke u2) - n_r ke [(2/rc) uT + T0 s/ko + T1 Bg] summed over the walls (n_r = +1 inner, -1 outer; N = 0 on the ring). Measured against ringB.kinetic (nr = 401, nth = 192, Hall field = -d(mean h)/dr, a = 1, ko = G = 2, p = 0; rms over 0.03 < r - a < 0.97, as % of the central kinetic value): krc 2, ke 0.0125: bulk only 0.58%, with layer 0.32%; krc 2, ke 0.025: 1.2% / 1.1%; krc 4, ke 0.0125: 0.20% / 0.18%; krc 1, ke 0.0125: 1.3% / 0.66%. The layer terms improve the agreement in all four cases; the remaining 0.2-1% is not isolated (ke^2 terms, kinetic gradient accuracy: same limit as the channel). One grid per case, no ladder: accuracy statement is 'about 1% of the central value for ke <= 0.025', not a band.

### Session 7, scope freeze and the desktop program (2026-12-14)
**Decision (user, 2026-12-14).** Stop discrepancy-hunting; finish the software on the science that is verified, and document the rest as limits. The program shows only what was measured and says so where nothing was.
**API (tomoflow_api.py, server.py; 8 tests incl. test_app.py).** New: ring_solve(inv_rc, p) via ringB.theory (zero-field path still ring.theory unchanged; returns bulk profile and, with a field, the radial Hall field, masked within 0.03 W of the walls where T0 diverges and where the kinetic comparison stopped); constriction_solve(inv_rc, p, shape in cos / sq / warp). Validity policy: within_5pct is True only inside a box that was measured, None otherwise (never True by extrapolation). Boxes: ring with field a = 1, ko = G = 2, krc 1 or 3, ke <= 0.025 (ringBscan.csv); constriction B = 0 a = 0.15, L = 2, ko = G = 2, ke <= 0.0125, three shapes (shapescan.csv, errors 2.7 / 4.4 / 4.3% at ke = 0.0125); constriction with a field: always None (one converged point, +1.6%; N / Y2 near-wall velocity unverified; p = 4 untested in 2D; no Hall field).
**Program (app.py, PySide6 + matplotlib; README_WINDOWS.md, requirements-gui.txt, build_windows.bat).** Three tabs and a 'Limits and checks' tab; every result is shown with its validity box (green measured / amber no measurement / red outside); CSV (blocks by array length, parameters and validity in the header) and PNG export; calculations run in a worker thread. Tested headless (QT_QPA_PLATFORM=offscreen, PySide6 6.12.1 installed in /tmp, not in the project) by rendering all panels, screenshots inspected, plus test_app.py. NOT done: the Windows build (build_windows.bat is untested; no Windows machine), a real-screen look at DPI scaling, a user trial.
**Science frozen at (verified) / documented limits (not resolved).** Verified: channel (B, p = 4) per sessions 1-6; ring with field; shapes in 2D kinetic; Hall field in the ring (about 1% of central value) and channel layer terms (0.1-0.5% near wall at krc >= 2). Documented limits: ring ke^1.5 leftover (ke^2 contamination likely, not settled); N / Y2 terms in the constriction (printed form, partly disfavoured by one deep-neck profile test, shrinking with ke); p = 4 layer functions not compared with the paper's Fig. 8 (no numbers); literature search outstanding (no novelty claim); constriction Hall field not implemented.

### Session 7, Codespaces / CI files (2026-12-14)
User wants to work in GitHub Codespaces. Added .devcontainer/devcontainer.json (Python 3.12, desktop-lite virtual desktop on port 6080, Qt libraries, pip install) and .github/workflows/build-windows.yml (Linux test job, then PyInstaller build of tomoflow.exe on windows-latest, uploaded as artifact tomoflow-windows), .gitignore, README_WINDOWS.md section. NONE of it has been run (no GitHub access here): first run may need fixes (Qt system libraries, PyInstaller hidden imports). A Codespace cannot build a Windows exe itself; the Actions job is the route.

### Session 6, uploads and the magnetic-field / p = 4 channel (2026-12-13)
**Uploads.** (1) arXiv 2503.14461v2 PDF (26 pages, dated 26 Nov 2026 on its first page) now read in full: Table I (bulk equations, slip BC with magnetic field, layer corrections), Table II, Eqs. 12, 47-57 (layer functions for general B and odd rates), the channel solution Eqs. 58-73, Appendices C-E. (2) 66098.zip: 19 versions (3-02 ... 13-01) of Sone's 'Supplementary Notes and Errata / Supplement to Molecular Gas Dynamics' (Kyoto repository hdl.handle.net/2433/66098); text-extracted V13-01 (5408 lines) and searched all versions: errata, bibliography updates, notes on the Boltzmann equation, the ghost effect of infinitesimal curvature, and fluid-dynamic-limit proofs. It does NOT contain the second-order slip with wall curvature or the curved-wall Knudsen layer; those are in the book itself (not supplied). So it does not help the ring ke^1.5 discrepancy; nothing from it is used. Needed for that: the book, or the Sone 1969/1971 papers cited as [60, 61] in the paper.
**New: channelB.py** (channel with B and p = 4; written from the paper's printed equations). `layer_functions` (Eqs. 50-57; C = diag(m), m = 3, 5, ...; decaying branch of the complex eigenvalues), `asymptotic` (Eqs. 59, 64-66 with ko/(1 + (3 ko/rc)^2), Hall field Eqs. 68-72), `kinetic` (Eq. 5 with the Lorentz term +(1/rc) d/dtheta and the full diffuse condition Eq. 15, density constant fixed by a 1e-9 rate on m = 0).
**Verification status (measured).**
- B = 0, p = 0: asymptotic identical to channel.py (5.6e-16), kinetic identical to channel.kinetic (2.7e-14, nx = 200, nth = 64).
- Layer functions at ko/rc = 1, 3, 10 (ke = 0.01, p = 0): Y0(0.01) = 0.237, 0.231, 0.218; Y2(0.01) = 0.110, 0.039, 0.011; T1(0.01) = -0.54, -0.56, -0.56; T2 = 0.64, 0.59, 0.53; T0 diverges at 0 (2.1, 5.7, 15 at chi = 0.01). Compared by eye with the paper's Figs. 4, 5: same signs, magnitudes, the small negative dip of Y1 and T0, divergence of T0; NOT compared point by point (values were read from the plots). Truncation: p = 4, N = 101/201/401 agree to 4e-4 (T1) and 1e-5 (Y).
- Paper Fig. 6(b) (ke = 0.075, ko = 2, G = 2, p = 4): kinetic umax 0.619 and 0.536 for 1/rc = 0.025 and 1, asymptotic 0.626 and 0.541 (current error +0.49% and +1.00%): same as the circles and squares in the figure (read from the plot, about 0.62 and 0.53).
- Paper Fig. 9 (ko = 2, G -> infinity, here G = 100, p = 4), error (asymptotic - kinetic)/kinetic of the channel current, nx = 300, nth = 128: 1/rc = 0: -12.3% (ke = 0.4), -3.8% (0.2), -0.45% (0.1), +0.30% (0.05), +0.28% (0.025); 1/rc = 0.1: -5.8%, -0.74%, +0.63%, +0.61%, +0.36%. The paper says 'less than approximately 12%' at ke = 0.4 and 'less than 3% for ke <~ 0.2': mine matches at 0.4 and is 3.8% at 0.2 (not below 3%: unexplained, possibly their statement is rounded or their numerical solver differs; nothing found wrong). Sign: the paper's plot is positive, my definition gives negative at large ke (the asymptotic current is below the kinetic one).
- Small ke (G = 100, ko = 2, nx = 600, nth = 96): error/ke^1.5 = 1.06, 1.39, 1.75 for p = 4 and 1.07, 1.36, 1.69 for p = 0 at ke = 0.0125, 0.00625, 0.003125, with the nx = 300 values 5-30% higher (kinetic discretisation: nx = 300 -> 600 changes the current by 1e-4 relative at ke = 0.05, angular grid nth 64 -> 192 changes it by 3e-5). So the slope is still below 1.5 at ke = 0.003-0.01, same as the B = 0 finding of session 3 (fitflat); consistent with a ke^1.5 term plus a ke^2 term of the opposite sign, not a clean demonstration. nx = 600 with nth = 256 runs out of memory (killed at 4 GB).
- Hall field (ke = 0.075, ko = 2, G = 2, p = 4; -rc d(mu)/dx from the kinetic mean(h), np.gradient): centre |x| < 0.1: kinetic 1.309, asymptotic 1.387 (1/rc = 0.025), 1.041 against 1.072 (1/rc = 1); rms difference over |x| < 0.35: 0.069 and 0.032; the sign convention agrees (the opposite sign gives 2.4 and 1.9). So the asymptotic Hall field is 3-6% above the kinetic one at ke = 0.075 (Eq. 71 used as printed; not checked at smaller ke, no scaling test).
- NOT verified: ring and constriction with B (Table I's 2D bulk equations with the 1/rc terms are not implemented: only the channel has B); Y2, T2 are needed there and are only exercised through the layer-function table above; p = 4 layer functions against the paper's Fig. 8 (not compared, only convergence in N).
**API.** tomoflow_api.channel_solve(..., inv_rc, p) (B = 0, p = 0 unchanged) returns the Hall field too; validity block says 'no table' for B != 0 or p = 4 and quotes the measured Fig. 9 numbers above. server.py has inv_rc and p (p in {0, 4}). 6 tests pass. fig9.py reproduces the Fig. 9 table.

### Session 7, step 1: general wall shapes in the kinetic solvers (2026-12-13; zero field, p = 0, ko = G = 2, L = 2, a = 0.15)
**What changed (code).** kinetic2d.solve, solve_sym, solve_sym2 take `shape(x) -> (h, h', ...)`, the convention of constriction.solve; walls y = +-h(x), any periodic h > 0 (y-mirror symmetric; walls that differ top and bottom are NOT supported, in the kinetic solvers or in constriction.py). Only h and h' enter the kinetic scheme. Default (shape = None) is the cosine neck and is bit-identical to the old code (solve, solve_sym, solve_sym2 differences 0.0 at nx = 32, ke = 0.0125). solve_sym2 (x mirror) refuses a shape that is not even in x (h(L - x) = h(x)). New argument gauge (below).
**Found and fixed (measured; explanation derived from a dense small-grid analysis, not a published result).** For a shape NOT even in x, GMRES stalled at a relative residual floor of 5e-7 (info = 20, 4000 iterations, tol irrelevant) and the stalled current was off by 4e-5 (mean) to 1e-4 (pointwise): `solve` and `solve_sym` disagreed by 1.1e-4 on the same nodes where they agree to 1e-11 for even shapes. Cause: the homogeneous kinetic problem has the exact solution h = const (particle number is conserved: the state z0 = [mu = 1, ux = uy = 0, wall values = 1] satisfies sweep(z0) = z0 to 1e-14; dense SVD of 1 - S on an 8 x 13 x 8 grid: one singular value 1e-16 for every shape). The drive has zero overlap with the left null vector for shapes even in x (3e-16 relative, cosine) by reflection symmetry, but 4.6e-5 relative for `warp` on that coarse grid: the second-order upwind scheme on the mapped grid is not exactly conservative, so the discrete system is inconsistent at truncation size. Fix (kinetic2d._gauged): add z0 * mean(mu) to the operator (rank one, nonsingular); the inconsistency is absorbed into a uniform density shift that does not enter ux, uy or the current. On by default exactly when shape is given, except in solve_sym2, whose quarter domain is the x-odd sector (no constant mode; the gauge there is WRONG, it gave 1.3e-2 errors, and is off by default). Effect: warp converges in 43 GMRES iterations; on even shapes gauge on/off changes the current by 3e-16.
**Verified (measured; `python shapes.py check`, `consistency`; two of these are now regression checks in update.py, 12 checks).**
- Shape derivatives against finite differences: <= 1.2e-9 (h''), periodic.
- Same nodes, nx = 32, ny = 65 / 33 half, nth = 32, ke = 0.0125: solve vs solve_sym 1.9e-11 (cos), 1.8e-11 (sq), 1.6e-11 (warp, max over x); solve_sym2 vs solve (mean) 1.1e-11 (cos), 3.1e-12 (sq).
- Translation of `warp` by 5 nodes rolls Q to 3.9e-14. Mirroring `warp` in x leaves the kinetic mean current unchanged to 1.9e-14 (reciprocity at B = 0; the theory's Qdisp agrees to 6.8e-11).
**Theory against kinetic on shaped walls (measured; `python shapes.py scan`; ke = 0.0125, 0.00625, 0.003125; theory = constriction.solve nx = ny = 32 with layer displacement, the OLD theory without g3; kinetic grid ladder (nx, ny half, nth) = (48,129,32), (96,129,32), (96,193,32), (48,129,64); value on (96,129,32); band = sum of the three observed changes |nx 48 -> 96| + |ny 129 -> 193| + |nth 32 -> 64|, a bound on the change, NOT an extrapolation, since no convergence order was fitted).**
| shape | ke | error % (theory/kinetic - 1) | band % | error/ke | bulk-only error % |
|---|---|---|---|---|---|
| cos | 0.0125 | +2.691 | 0.013 | 2.15 | +6.71 |
| cos | 0.00625 | +1.351 | 0.005 | 2.16 | +2.87 |
| cos | 0.003125 | +0.612 | 0.009 | 1.96 | +1.17 |
| sq | 0.0125 | +4.393 | 0.098 | 3.52 | +10.01 |
| sq | 0.00625 | +2.344 | 0.093 | 3.75 | +4.46 |
| sq | 0.003125 | +1.120 | 0.115 | 3.58 | +1.90 |
| warp | 0.0125 | +4.303 | 0.117 | 3.44 | +10.08 |
| warp | 0.00625 | +2.352 | 0.124 | 3.76 | +4.53 |
| warp | 0.003125 | +1.148 | 0.162 | 3.67 | +1.95 |
- The `cos` rows reproduce the earlier recorded values (error/ke 2.15, 2.15, 1.93 in the common-procedure table; 1.96 here, different grid and no extrapolation: compare only within this table).
- Local exponent of the error between successive halvings of ke: cos 0.99, 1.14; sq 0.91, 1.07; warp 0.87, 1.04. All three are at or just above 1 and rising, the same behaviour as the cosine neck at these ke (previously 1.0 -> 1.3); the theory is not worse in kind on the non-cosine and the non-even shape, but its error is 1.6-1.7x larger at equal depth a = 0.15 (sq and warp both have a sharper neck). `sq` and `warp` agree with each other within 0.1 unit of error/ke at every ke (not understood; could be a coincidence of two shapes with similar neck curvature).
- The grid bands of sq and warp (0.1-0.16%) are 10-20x those of cos and are dominated by the nx step 48 -> 96 (e.g. warp ke = 0.003125: 0.1931312 against 0.1928357); if the nx order is 2 the remaining error at nx = 96 is about a third of the step, i.e. 0.03-0.05%, small against the errors above (1.1-4.4%) but not against the differences between ke values below 0.003.
- Not done: ke < 0.003, a different ko or G, other L or depths, walls not mirror symmetric in y, extrapolation of the kinetic limit by the extrap.py procedure. Nothing is claimed about the ke -> 0 coefficient for these shapes. No g3 (hot.py) comparison was run on them (hot.py unchanged).
**Pitfall.** Any kinetic row for a shape that is not even in x computed BEFORE this fix (none exist in the project; the old code had no shape argument) would carry an error of order 1e-4. For solve_sym with shape and gauge = False the stall returns, with info = 20 after 4000 matvecs (about 70 s wasted at nx = 32).

### Session 7, step 2 (started): ring with magnetic field, ringB.py (2026-12-13)
**Source.** The paper PDF was not in the zip; Table I and Eqs. 18-20, 47-57 were read from the arXiv PDF (web). Eq. (20e) and Eq. (71) appear to differ in the sign of the (2/rc) u_T term (my reading, unverified); the Hall-field layer part is therefore not used for ring or constriction. [RETRACTED 2026-12-14: the apparent sign difference was my error, see 'Session 7, step 4'.]
**Derived by hand from Table I (our reading, not checked by a second person).** For the axisymmetric azimuthal ring flow (u_r = 0): (i) the theta component of 18c, 18e has no B term (Hall viscosity and eps_ij terms act on u_r = 0), so the bulk is the B = 0 equation with ko -> ko/(1 + (3 krc)^2), krc = ko/rc; (ii) radial 18b gives -d(dmu)/dr = (2/rc) u; (iii) N = [n n n dS] = d_r S_rr = 0, so Y2/T2 are NOT exercised by the ring; (iv) slip = tsign(-32/(15 pi) s - ko/(2(1+(3krc)^2)) Bg), Bg = 2 kappa s - dn(w)/2; layer u_T = Y0 s + ko Y1 Bg with the B-dependent Y0, Y1 (channelB.layer_functions). For the constriction (not yet implemented): same replacements ko -> ko/(1+(3krc)^2) in the bulk source and the slip, plus -(ko/(2d))(9/4)(ko/rc) N in the slip and ko Y2 N in the layer, with N = -2 d_t w along the wall (from paper identity B9a: N = -2 n.lap(u), n.lap(u) = t.grad(w)); curl of 18c, 18e removes all other B terms (the Lorentz and Hall-viscosity terms are gradients, div u = 0).
**Code.** ringB.theory (does not touch ring.theory), ringB.kinetic (Eq. 5 with +(1/rc) d/dp, upwind in p with speed 1/rc - sin p / r, full diffuse wall Eq. 15, m = 0 rate 1e-9). `python ringB.py check`: at krc = 0, p = 0 theory equals ring.theory to 8e-14 and kinetic equals ring.kinetic to 5e-14 (regression check in update.py, 13 checks).
**Preliminary measured, ONE point, not converged in angle (a = 1, ko = G = 2, ke = 0.0125; theory/kinetic - 1, nth 128 / 256 at nr = 201; nr 201 -> 401 changes it by 0.01 point):** krc = 0: +2.21 / +2.04%; krc = 1, p = 0: +0.23 / +0.17%; krc = 1, p = 4: +0.21 / +0.15%. Not a result: the nth step is 0.06-0.17 point.
**Measured: ring scan with field (`python ringB.py scan`, `table`; ringBscan.csv, 64 kinetic rows; a = 1, ko = G = 2; error = theory / kinetic limit - 1).** Kinetic limit = Q(nr 201, nth 384) + 0.8 (Q(384) - Q(256)) [order-2 angle, as in update.py] + [Q(nr 401, nth 128) - Q(nr 201, nth 128)]; band = sum of the two shifts (a bound, not a fitted uncertainty).
| krc = ko/rc | p | ke = 0.025 | 0.0125 | 0.00625 | 0.003125 | band % at 0.003125 |
|---|---|---|---|---|---|---|
| 0 | 0 | +4.307 | +1.987 | +0.846 | +0.339 | 0.043 |
| 1 | 0 | +0.596 | +0.156 | +0.032 | +0.003 | 0.038 |
| 3 | 0 | +0.147 | +0.076 | +0.033 | +0.015 | 0.116 |
| 1 | 4 | +0.556 | +0.136 | +0.024 | -0.001 | 0.037 |
(errors in %, bands at the other ke 0.007-0.06%.) Measured: the theory error is much smaller with a field (a factor 7-13 at ke = 0.0125 for krc = 1, 3), as the paper's Fig. 9 does for the channel; at krc = 1 the lowest-ke values are within their bands of zero. krc = 0 reproduces the old ring behaviour (error/ke 1.7, 1.6, 1.35, 1.09, still falling). At krc = 3 the error is nearly flat in ke between 0.0125 and 0.003 (+0.076 -> +0.015 with bands 0.03-0.12): read as 'at the noise floor of the angular grid', not as a law. p = 4 changes the numbers by 0.02-0.04 point at krc = 1 (within or at the bands). Hall field, Y2/T2 and the velocity profile were NOT compared; only the current. Not tested: other a, ko, G; ke < 0.003.
**Constriction with field: theory (constriction.solve krc=, p=; derivations in the paragraph above).** Default path (krc = 0, p = 0) is bit-identical to the old code (checked on two cases). Field path at krc -> 1e-14 reproduces the default to 1.6e-15. Flat walls: bulk + layer-displacement current against the integrated channelB.asymptotic: 9.0e-8 (krc = 1), 8.4e-8 (krc = 3), 9.5e-8 (krc = 1, p = 4) at ke = 0.0125: this checks ko_eff, I0(B), I1(B) (new channelB.layer_integrals: exact mode sum) but NOT the N / Y2 terms (N = 0 on flat walls). Only the current and u are returned; no Hall field. Regression checks in update.py (15 checks).
**Kinetic reference with the Lorentz term: kinetic2dB.solve_B (new; p = 0 only, full domain only).** GMRES on the full h (the Lorentz source from the previous iterate; per-angle-pair factorisations of kinetic2d.solve as the sweep; second-order upwind in theta; + mean(h) density gauge). krc = 0 reproduces kinetic2d.solve to 2.3e-10 (regression check). Cost: iterations rise steeply with field and nth: krc = 1, ke = 0.025, nx = 32, ny = 65: 199 (nth 32), 592 (48), 1348 (64); krc = 1, ke = 0.0125, nth 32: 728; krc = 3, ke = 0.025, nth 32: 3995 (126 s). p = 4 is not implemented in the 2D kinetic solver (mode-dependent odd rates break the moment structure).
**Measured, constriction with field (a = 0.15, L = 2, ko = G = 2, p = 0; error = Qdisp / kinetic - 1; neckB.csv, `python kinetic2dB.py scan`, `table`).**
- IMPORTANT: nth = 32 is NOT converged with a field. krc = 1, ke = 0.025: Q = 0.193107, 0.194649, 0.195087 for nth = 32, 48, 64 (nx 32, ny 65); the nth step 32 -> 64 is +1.0%, against 0.03-0.3% at krc = 0. nx 32 -> 48 and ny 65 -> 129 change Q by -0.03% and +0.04%. Apparent order in nth 2.6 (three points, so only a rough indication); limit 0.19549 (fitted order) to 0.19565 (order 2), i.e. error +1.6% (+1.57 ... +1.65), with the spatial band about 0.07%. At nth = 32 the same case reads +2.9%, so the nth = 32 rows of neckB.csv (krc = 1, 3) are not usable as errors and are kept only as raw data.
- krc = 0, same ke = 0.025 (nth 32, band 0.07%): +4.58%. So a field of krc = 1 reduces the theory error at this ke from +4.6% to about +1.6% (one ke, one krc, one geometry, nth-extrapolated by hand). The ring (a = 1) shows a larger reduction (4.3% -> 0.6%); whether the smaller effect here is geometry, the N / Y2 terms, or something else is NOT known.
- Not done: any other ke or krc (krc = 3 needs more than 4000 GMRES iterations already at nth = 32; nth 48 / 64 not run), the velocity profile, the Hall field, the N / Y2 terms isolated (a test would switch the N terms off in theory and see whether the error with field changes: not run), p = 4 in 2D.
**Diagnostic of the N / Y2 terms (constriction with field; measured; constriction.solve nscale = scale of N, default 1 = as printed; a pair (s, l) scales the slip term and the layer term separately).**
- The current is blind to N: scaling N by 0, 1, 2 changes Qdisp by < 1e-11 (a = 0.15, krc = 1) and by <= 3e-8 (a = 0.4), 1e-5 only at a = 0.6, L = 1, krc = 3 (outside the asymptotic range). Reason: N = -2 d_t w is a derivative along the wall, so it integrates to zero in the flux. The 1.6% current error above is therefore NOT caused by N. N can only be tested on local fields (velocity profile, Hall potential).
- Local test (kinetic2dB nth = 32, nx = 32, ny = 65; theory nx = 32, ny = 40; rms over the wall layer, distance < 0.4, of u_theory - u_kinetic at x = L/4, divided by max |u|; a = 0.3, L = 2, ko = G = 2, ke = 0.0125; the case where N changes the theory profile by up to ~10% of u_max):
  | krc | rms, N off | rms, N as printed | best fraction sigma of the printed N (slip and layer scaled together) | rms at best |
  |---|---|---|---|---|
  | 0.5 | 4.66% | 5.99% | 0.125 (very shallow) | 4.62% |
  | 1 | 1.63% | 2.89% | 0.3 | 1.24% |
  | 2 | 1.50% | 1.54% | 0.5 | 0.96% |
  At krc = 1 the pattern is the same at nth = 48 (2.73% as printed, 1.44% off; change from nth 32 is 0.1-0.2 point, the N effect is 1.3 point). A negative scale, or scaling only the slip or only the layer part, is worse (krc = 1 grid: (slip, layer) = (1, 1) 2.89%, (1, 0) 4.75%, (0, 1) 3.73%, (-1, -1) 4.9%, (0, 0) 1.63%): the two parts partly cancel, as expected for a consistent pair.
- Reading (HYPOTHESIS, not established): the kinetic profile prefers a fraction of the N terms as I implemented them, roughly 0.25 krc over krc = 0.5-2. Candidate explanations, none tested: (a) my derivation N = -2 d_t w misses a factor or an orientation detail on the curved wall; (b) a misprint or a different convention in the printed (19c) / (20c) (the numeric 9/4, the 1/(1 + (3 ko/rc)^2) factor, or the odd-in-krc Y2 wall data in channelB.layer_functions, which has only been checked on flat walls where N = 0); (c) the kinetic profile at nth = 32-48 and ke = 0.0125 is not accurate enough, or higher-order (ke^2) terms mimic the effect; one geometry only. Not yet done: nth 48 at krc = 2 (about 3000 iterations at nth 32, 113 s), other geometry or ke, comparison of the Hall potential.
- ke dependence (measured, 2026-12-14; a = 0.3, L = 2, krc = 1, nth = 32, nx = 32, ny = 97 kinetic, 1974 GMRES iterations, 110 s; same metric): ke = 0.00625: N off 1.46%, N as printed 1.47%, best fraction 0.5 (rms 0.98%); ke = 0.0125 (above): N off 1.63%, as printed 2.89%, best fraction 0.3 (1.24%). So when ke halves the error with the printed N halves (2.89 -> 1.47, ~ proportional to ke) and the best fraction moves toward 1 (0.3 -> 0.5), while the N-off error barely changes (1.63 -> 1.46, probably a floor from the nth = 32 kinetic grid or other terms). Reading (HYPOTHESIS): this is what a correct O(ke) term with O(ke^2) corrections would do, which argues against a fixed error in how N enters (candidate (a)) and for (c); it does not prove the printed N is right, because both N variants end within 0.01 point of each other at ke = 0.00625 and the floor is not separated. Needed to settle it: a kinetic profile with the nth error removed (nth 48 / 64 at ke = 0.00625 costs about 4000+ iterations) or a ke = 0.003 point.
- Published-version check (user supplied text, 2026-12-14): the user pasted Table I and Eqs. (19c), (20c), (20e), (71) of the PRX version (v2 numbering). PROVENANCE CAVEAT: the pasted text reads like a secondary summary, not the PDF pages, so it is a weak source; I could not check it against the PDF. Taken at face value it agrees with the arXiv text I used on every point in question: 9/4 (ko/rc) [nnn dS] in (19c), ko Y2 [nnn dS] in (20c), the 1/(1 + (3ko/rc)^2) prefactor, t_i = eps_ij n_j (= my t = n x z; checked on both walls), and the same (+) sign of the (2/rc) u_T term in (20e) and (71). So candidate (b) 'arXiv vs PRX difference' is not supported; a shared misprint is still possible. Note it also states that Y_i, T_i depend on the odd rates lambda_n (our p), which channelB.layer_functions does.
- Consistency checks done after that (measured): (i) the identity N = -2 n.lap(u) = -2 d_t w was re-derived (no-slip at leading order makes d_t^2 u = -/+ kappa d_n u along the wall, and d_n u_n = 0), no gap found; (ii) channelB.layer_functions gives Y1(0) = 1/(2d) and Y2(0) = 9 krc/(8d), d = 1 + 9 krc^2, exactly (krc = 0.5, 1, 2; p = 0 and 4; N = 201 and 601 modes agree to 5 digits), i.e. the layer functions are consistent with the slip (19c): the slip and layer parts of the N term cancel at the wall as they must (regression check in update.py, 16 checks). So the layer functions and the printed slip agree with each other; what is not established is whether the combination describes the kinetic profile, which at present it does only partly. Left standing: (a) a subtle orientation or curvature error in how N enters, (c) kinetic accuracy / ke^2 terms. The Hall field sign question (20e vs 71) is unchanged: with chi = x.n / sqrt(ke ko) and n inward, -sqrt(ke) d(dmu)/dx = -(1/sqrt(ko)) d(dmu)/dchi gives -(2/rc) u_T, but (71) prints +(2/rc) u_T while its T1 and T0 terms have the sign this conversion gives. [RETRACTED 2026-12-14: with t = eps n the tangent at the left wall is -y-hat, which flips the sign; (71) follows from (20e), see 'Session 7, step 4'.]
Not done overall for step 2: Hall field (and the Eq. 20e / 71 sign question), 2D p = 4 kinetic, converged constriction scan.

## Literature search, second pass (2026-12-11; 4 web searches + the paper's full text; still not exhaustive)
Queries:
1. tomographic electron flow boundary conditions kinetic solver code github 2026 Ben-Shachar Hofmann
2. github electron hydrodynamics Boltzmann solver arbitrary geometry open source code graphene constriction two relaxation times tomographic
3. kinetic boundary layer displacement flux correction slip flow non-uniform channel varying width Knudsen layer mass flux asymptotic theory Sone curved boundary higher order
4. accuracy of asymptotic slip theory versus Boltzmann solution electron flow curved boundaries constriction tomographic numerical comparison 2026
Findings:
- The source paper is published: Phys. Rev. X 16, 041044 (17 Nov 2026), per the APS subject listing.
- No public code for it turned up, and its text (fetched from arxiv.org/pdf/2503.14461) names none. Its channel numerics use a time-marching finite-volume solve (Appendix D).
- Its validation is channel only (Fig. 6 and Appendix E: p = 4, G -> infinity in Appendix E); its outlook names constrictions as future work.
- Layer displacement: rarefied-gas generalized slip-flow theory (Sone, 2002/2007; the paper's refs 29, 30) restores zero wall flux at second order through the
  Knudsen layer's normal-velocity correction (Hadjiconstantinou review, web.mit.edu/ngh/www/ARFM24.pdf; arXiv 2012.10072 calls it a source-sink condition).
  Our term is that continuity argument applied one order beyond the paper's u_T n = 0 (its Eq. 20b). Treat it as a known type of correction, NOT new.
  Sone's books themselves were not read.
- Related, same authors: arXiv 2503.14431 (channel in a field), 2607.05540 (Corbino disk; overlap on curvature terms).
- Not found: an accuracy-versus-curvature or constriction error map for this theory. Absence in 4 searches does not show none exists.

## Literature search, third pass (2026-12-11; 3 web searches, result snippets only, no paper read in full; still not exhaustive)
Queries:
5. second-order slip boundary condition electron hydrodynamics Knudsen layer curvature tomographic
6. Sone second-order slip curved boundary Knudsen layer curvature correction Boltzmann asymptotic
7. "Tomographic Electron Flow in Confined Geometries" Ben-Shachar Hofmann citing
Findings:
- No second-order (ke^1.5) tomographic slip condition found, nor any paper citing PRX 16, 041044 beyond the authors' own channel (arXiv 2503.14431) and Corbino (2607.05540) papers.
  The search engine cannot list citing papers; this is absence in 3 queries, not evidence of absence.
- Rarefied-gas analogue, same type of object: M. Hattori and S. Takata, "Second-order Knudsen-layer analysis for the generalized slip-flow theory II: Curvature effects", J. Stat. Phys. (2015)
  (and part I, Bull. Inst. Math. Acad. Sin. 10, 423 (2015)), linearised Boltzmann, hard spheres, diffuse wall. They complete the second-order slip/jump data of Sone's generalized slip-flow theory with
  boundary-curvature terms, and their abstract says a LOCAL SINGULARITY appears in the velocity distribution function. So curvature-dependent second-order slip is an established concept, not new
  here, and a singular second-order layer is a real possibility for the ring leftover (not tested; abstracts only, the papers were not read).
- Consequence: nothing here is claimed new. A comparison of g3's structure with Sone / Hattori-Takata second-order slip (their curvature coefficients) is NOT done.

## Literature search, fourth pass (2026-12-11; 2 web searches and 1 failed fetch; snippets/abstracts only; still not exhaustive)
Queries:
8. Hattori Takata second-order Knudsen-layer analysis generalized slip-flow theory curvature effects
9. fetch of the Kyoto repository PDF of Hattori-Takata II: returned only the repository page shell (no text), so the paper was NOT read
10. tomographic electron flow next-order slip boundary condition Knudsen layer even-odd mode curvature higher-order correction hydrodynamic boundary layer 2026 (extended mode)
Findings:
- Hattori and Takata II is J. Stat. Phys. 161, 1010-1036 (Nov 2015); keywords include "divergence singularity"; abstract: second-order curvature data completed numerically (hard spheres, diffuse wall, linearised Boltzmann), and
  a local singularity of the distribution function appears when curvature is present. Whether that singularity feeds the second-order slip is unknown (not read). Still the closest analogue.
- Query 10: nothing on a ke^1.5 tomographic slip. Hits were the source paper (published, one site says 25 Nov 2026, another 17 Nov; immaterial), its channel companion 2503.14431 and the Corbino paper 2607.05540 (one review page
  describes its "curvature-dependent slip law": overlap at first order, as already recorded).
- Possibly related, snippets only, NOT checked: arXiv 2202.06623 (boundary conductance of a curved boundary: convex lowers, concave raises; ballistic conductance, not slip) and arXiv 2505.08478 (first-order Kn slip flow of a 2D electron fluid, Knudsen layers).
- Consequence unchanged: nothing here is claimed new. Ten queries in four passes; no ke^1.5 tomographic slip, no accuracy map, no code found. Absence is not evidence of absence. Hattori-Takata II was read in full on 2026-12-12 (user upload), see the fifth pass.

## Literature, fifth pass: Hattori and Takata II READ in full (2026-12-12; uploaded PDF, J. Stat. Phys. 161, 1010-1036 (2015); not checked against Sone 2007 or Sone-Takata 1992, which it cites for the S layer)
What the paper does (linearised Boltzmann, hard spheres, diffuse wall; slip expansion in eps = sqrt(pi)/2 Kn):
- Second-order slip/jump conditions (its Eq. 2) contain curvature terms through kappa_bar = (k1 + k2)/2 and kappa_ij = k1 l_i l_j + k2 m_i m_j; kappa < 0 when the centre of curvature is on the gas side (same sign as ours: inner ring wall > 0).
  Their coefficients: c4 = 4.6180 (temperature jump), b5 = -0.66012, b6 = 0.24381, b7 = 0.44728, b8 = -0.23353. These are O(1), the same size as first-order slip coefficients, and come from NEW half-space problems whose source contains
  the angle derivative of the first-order layer solution (their Eq. 8: zeta (1 - mu^2) d phi1/d mu, d psi1/d mu, d psi2/d mu).
- Table 1: the same b's were already known to 4 digits from FIRST-order layer data through a symmetry (reciprocity) relation (Takata 2009; their ref [10]): -0.6601, 0.2438, 0.4472, -0.2336 against -0.66012, 0.24381, 0.44728, -0.23353.
  So second-order curvature slip is fixed by first-order layer data, as g3 assumes, but by a reciprocity relation, not by "kappa x first-order layer moment" alone (not shown to be the same thing here).
- Singularity (their Sect. 4.2, 6): the first-order solutions behave like mu zeta ln|mu zeta| at grazing velocity on the wall (the diffuse-wall condition is discontinuous at v_n = 0), so d/d mu diverges logarithmically and the second-order
  distribution function diverges ~ 1/eta (mu zeta > 0, eta -> 0 with eta/mu fixed) and ~ ln|mu zeta| (mu zeta < 0). Macroscopic moments stay finite and the slip coefficients are well defined (limits taken with care, their Eqs. 16-18).
- Their explanation (Sect. 6): the half-space (flat wall) treatment forces a grazing discontinuity. For a CONVEX body it propagates into the gas along the wall, the continuity assumption fails in an S layer one order thinner than the Knudsen layer
  (corrections in Sone 2007 and Sone-Takata 1992, NOT given in this paper); for a CONCAVE wall the distribution is continuous even on the boundary. They call repairing this local drawback an open subject.
- Layer stress and normal velocity (their Eqs. 2b, 22): for a velocity-only problem the layer stress terms (22a-c) vanish (all are proportional to temperature gradients); the curvature-dependent layer heat-flow functions H5-H8 (a third moment, like our <v_t^3 h>) do not.

How it bears on our ring leftover (my reading; NOTHING below is derived or adopted, the gas and the tomographic problem differ in collision structure and layer width):
1. Measured (ringko, session 3): the missing ~26% sits on the CONVEX (inner, kappa > 0) wall (f_inner = -0.255 +-0.013), the outer wall is unconstrained. That coincides with the paper's statement that the grazing discontinuity matters for convex walls.
   Hypothesis (TESTED 2026-12-12 for the odd tomographic layer, see 'Tested' below: NOT supported there): the shortfall comes from the grazing-angle structure at the convex wall (our diffuse condition h_o = sgn(v_n)(...) is discontinuous at v_n = 0 as well). Originally untested: whether the tomographic first-order layer, as a function of angle, is
   discontinuous at the wall and whether the angle-derivative (m/2r) coupling of the exact hierarchy picks that up. The ringderiv.py identities are exact for all harmonics, so they do not contradict this; the closure of step 3 (layer functions truncated to f0, f1, f2) is where it could hide.
2. Order counting. In the gas theory the curvature-corrected second-order layer feeds the slip at the SAME order as the kappa x first-order terms (b5-b8 are O(1) numbers). My session-2 claim "the layer's curvature corrections enter the slip only at ke^2"
   is therefore not supported by analogy and must be re-derived for the tomographic layer. A further point from the data (measured): missing/(4 kappa J block) is flat in ko (ko = 1, 2, 4 at a = 0.5: -0.273, -0.254, -0.270) and in kappa
   (a = 0.5, 1 at ko = 2: -0.254, -0.260; a = 1, ko = 1 is -0.338 +-0.09). The curvature parameter of the odd-mode layer is kappa l_o = kappa ko, which is O(1) here. A next iterate in kappa ko would change missing/block by a factor of order kappa ko (x4 from ko = 1 to 4):
   not seen. So the data look like a wrong COEFFICIENT on pieces with the same (kappa, ko) structure as T5/T6, not a higher power of kappa ko (within the uncertainties above; mixed cases are not excluded).
3. Lesson from Table 1: a coefficient that comes from a reciprocity relation can be cross-checked against a direct half-space solve. The tomographic analogue (direct half-space layer solve with the curvature source, compared with g3's I1 pieces) has not been done.
**Tested (2026-12-12, grazing.py): the grazing hypothesis for the tomographic layer.** The first-order odd layer functions of hot.coefficients (odd cosine harmonics m >= 3 with a1 = a3, wall data 8/(pi (m+2)(m-2)) for f0, unit m = 3 for f1) were summed as functions of angle.
- Measured: both are continuous at theta = pi/2 and vanish there linearly with finite slope. f0 at chi = 0: f(pi/2 - eps) = -0.1196, -0.0631, -0.0320, -0.0128, -0.00642 for eps = 0.2, 0.1, 0.05, 0.02, 0.01; slope -> +0.642 (0.6436 at N = 401, 0.6418 at 801).
  f1 at chi = 0 is exactly cos 3 theta + cos theta, slope -> +2.000. Same values at N = 401 and 801 (to 3e-5 in f), and at chi = 1e-3, 1e-2 the slope changes by under 1.5%. No jump, no logarithm: nothing like the mu zeta ln|mu zeta| behaviour of the gas first-order solutions.
- So the log-divergent angle derivative that drives the gas second-order singularity is absent in the layer functions that g3 is built from (even modes slaved to the odd ones smooth the grazing behaviour). Within the odd-mode layer the curvature coupling is regular.
- What this does NOT test: the thin ordinary Knudsen layer of thickness ke (source of the paper's 32/(15 pi) slip), which does have the sgn(v_n) structure and is the true analogue of the gas layer. By the gas paper's counting (curvature term eps^2 kappa for slip eps) its curvature correction is O(ke^2 kappa), beyond ke^1.5; that is an
  analogy, not a derivation for this problem. It also does not test the even part of the distribution.
- Net effect on the hypotheses: the convex-wall / grazing-discontinuity explanation of the shortfall is weakened (no singular structure in the ke^1.5 layer; the singular layer enters later by analogy). The coincidence with the convex wall in ringko stays unexplained, and the
  wall-resolved fit cannot tell a wall effect from the fact that the inner wall carries almost all of the block.
Not usable: no number in the paper (hard-sphere coefficients, Knudsen-layer functions) transfers to the tomographic layer; I did not compare them with C0, C1, I0, I1. I did not verify the tensor contraction of b5 and b6 in 2D (the overlines of the symmetrised gradients were lost in the PDF text).
Consequence for novelty: nothing here is claimed new; a curvature-dependent second-order slip with a grazing singularity is established in the gas case.

## Error map (rings, G = 2, azimuthal drive, B = 0)
Largest tested ke with current error within 5% (details in errormap.csv):

| inner radius / width | ko = 0.5 | ko = 2 |
|---|---|---|
| 0.25 | 0.0125 | none tested (7% at 0.0063) |
| 0.5 | 0.025 | 0.0063 |
| 1 | 0.05 | 0.025 |
| 3 | 0.1 | 0.1 |
| 10 | 0.1 | 0.1 |

Accuracy degrades with tighter curvature and larger ko. 0.1 was the largest ke tested.

Same table at other G (same rule, files errormap_G0.5.csv and errormap_G8.csv):

| inner radius / width | G = 0.5, ko = 0.5 | G = 0.5, ko = 2 | G = 8, ko = 0.5 | G = 8, ko = 2 |
|---|---|---|---|---|
| 0.25 | 0.0125 | none tested | 0.0125 | none tested |
| 0.5 | 0.025 | 0.05 | 0.025 | 0.0063 |
| 1 | 0.1 | 0.05 | 0.05 | 0.025 |
| 3 | 0.1 | 0.05 | 0.1 | 0.1 |
| 10 | 0.1 | 0.05 | 0.1 | 0.1 |

- Large G (weak momentum relaxation): errors are larger for tight rings (57.6% at radius 0.25, ko = 2,
  ke = 0.1) and the same or smaller for wide rings, so curvature is what matters there.
- Small G, ko = 2: the error is not monotonic in ke (radius 0.25: -50.0, 4.9, 13.1, 9.5, 5.1%) and
  changes sign. The 5% entries at G = 0.5, ko = 2 (0.05) are partly a sign-change crossing, not
  steady convergence; read those cells with care. The wide-ring values equal the straight-channel
  error, so this is a straight-channel effect, not curvature.
- Cause of the small-G error: see the check below. It is a large higher-order term, not a coding error.

### Small-G flat-channel check (2026-12-10)
- Equations: `channel.asymptotic` matches paper Eqs. 59, 64, 65, 66 term by term at 1/r_c = 0. sympy
  confirms the coded profile satisfies Eq. 58 and Eq. 61 exactly and meets the slip value of Eq. 62;
  Eqs. 63a/63b magnitudes (2G tanh(1/G), 4) check. `layer_Y` matrix and boundary data match Eqs. 51a, 54, 55, 57.
  Eq. 62 also follows from Eq. 19c with 63a-c by hand (signs included).
- Kinetic solve converged: G = 0.5, ke = 0.1 gives -16.68, -16.72, -16.72% on grids 150x64, 300x128, 400x192.
  G = 2, ke = 0.0125: +0.240, 0.194, 0.184, 0.182% for nx = 150, 300, 600, 900 (nth = 64); nth 128 -> 256
  changes it by 0.001 points.
- Scaling (ko = 2, nx = 900, nth = 64). G = 2: error/ke falls 0.163, 0.146, 0.119, 0.095 for ke = 0.025 ... 0.0031,
  local slope 1.16, 1.29, 1.33, heading to the paper's ke^(3/2) (its Appendix E; not yet plateaued).
  G = 0.25: error/ke = -1.96, -1.00, -0.48, -0.20 for ke = 0.0125 ... 0.0016, error about -155 ke^2.
  A mis-coded G dependence would leave error/ke at a nonzero constant; it does not.
- Reading: the O(ke) theory is right at every G tried. At small G the ke^2 coefficient is large. Each x-derivative
  of the leading profile brings a factor 2/G, so the next-order bulk terms (more derivatives) grow as G falls.
  That is a plausible mechanism, NOT tested. Rough collapse variable is ke/G = sqrt(l_e/l_MR) (errors at equal ke/G
  agree within a factor 2-3 between G = 0.25 and 0.5), not exact.
- The paper validated only G -> infinity and G = 2 (Fig. 6, Appendix E), so the small-G failure is outside what it tested.
  The paper states a requirement ke << 1 with G, ko ~ 1 (its Eq. 14); G = 0.25-0.5 is at the edge of that.
- At G = 0.5, ko = 2 a positive ke^(3/2)-type term (about +0.1 ke^1.3 at G = 1-2) partly cancels the negative ke^2 term,
  so the error changes sign near ke = 0.003 and 'within 5%' cells there are crossings, not convergence.

## Straight-channel validity and error scaling (2026-12-10)
Kinetic solve nx = 900, nth = 64, p = 0, B = 0; error = (theory - kinetic)/kinetic of the channel current
(flatscan.csv). Largest ke with |error| <= 5% at it and at every smaller ke tested (ke = 0.2 ... 0.0016):

| G | ko = 0.5 | ko = 1 | ko = 2 | ko = 4 |
|---|---|---|---|---|
| 0.25 | 0.05 | 0.025 | 0.0125 | 0.00625 |
| 0.35 | 0.2 | 0.05 | 0.025 | 0.0125 |
| 0.5 | 0.2 | 0.1 | 0.05 | 0.0125 |
| 0.7 | 0.1 | 0.2 | 0.1 | 0.025 |
| 1 | 0.1 | 0.2 | 0.2 (cancellation, see below) | 0.05 |

- 0.2 was the largest ke tested, so 0.2 means "at least 0.2".
- Net errors at ke = 0.2 span -748% (G = 0.25, ko = 4) to +6.9% (G = 0.7, ko = 0.5).
- G >= 0.5 with ko <= 1: a positive error of +4 to +7% at ke = 0.2 that falls roughly like ke^1.3-1.5.
  At larger ko or smaller G a negative ~ke^2 term grows and dominates. Where they have opposite sign they cancel:
  G = 1, ko = 2 reads -3.6% at ke = 0.2 but +0.09% at ke = 0.1, so that cell passes by cancellation, not accuracy.
- Two-term fit err = c15 ke^1.5 + c2 ke^2 over ke = 0.025 ... 0.0016 (fitflat.py output; misfit 3-14%, so rough):
  c15 about 1.6-2.6, nearly independent of G, rising slowly with ko (1.6 at ko = 0.5, 2.2 at ko = 2).
  c2 is negative and grows with both 1/G and ko: ko = 2 gives -7.9, -13.6, -34, -81, -163 for G = 1, 0.7, 0.5, 0.35, 0.25;
  G = 0.5 gives -3.3, -9.3, -34, -113 for ko = 0.5, 1, 2, 4.
  Local growth exponents: about 1/G^2 to 1/G^2.7 and ko^1.4 to ko^2.6 (not clean powers; drifting). The naive count of
  four extra derivatives (1/G^4) is NOT seen.
- The fit failed where the terms are not separable: G = 0.25, ko = 4 gives c15 = -10 (negative), so the two-term form
  does not hold there. Do not read c15 or c2 there. Fit extrapolated to ke >= 0.05 is off by about 30% (G = 0.5, ko = 2).
- So the earlier derivative-scaling explanation is only qualitatively supported (growth at least like 1/G^2, and with ko).
  Not established.

## Bulk decay rate and the small-G error (2026-12-10)
bulkroot.py solves the wall-free kinetic equation for modes exp(-kappa x): Gamma_m b_m = (kappa/2)(b_(m-1) + b_(m+1)),
b_0 = 0, truncated at N = 400 (converged to 1e-8 by N = 100). The theory's bulk root is kappa = 2/G. With
delta = kappa G/2 - 1:
- O(ke): delta = -ke ko/(2G^2), exactly what Eq. 61 (the ko u0'''' term) implies. Independent confirmation of the
  bulk coefficient: -0.003974 against -0.004000 at ke = 0.001, G = 0.5, ko = 2.
- O(ke^2), extrapolated to x -> 0: delta = -ke ko/(2G^2) + A ke^2/G^2 + B ke^2 ko^2/G^4 with A = 0.4998 and
  B = 0.3746 (A, B = 0.4973, 0.3720 at x = 0.01; 0.49975, 0.37462 at x = 0.001). Consistent with A = 1/2, B = 3/8.
  NUMERICAL, not derived. The fit form had no cross term ke^2 ko/G^3 and matched to 3 digits.
- The paper's bulk equations stop before this order (its Eq. 18e is the last), so this term is not in the theory.
- Effect on the channel current: dQ/Q is about G * delta for small G, so root shift alone gives a leading relative error
  of -(1/(2G) + 3 ko^2/(8 G^3)) ke^2 (error = theory - kinetic, negative). Computed exactly from Q(kappa) = G^2 (1 - (2/kappa)
  tanh(kappa/2)), it reproduces the fitted c2 to within 0.55-1.06 of its value for G <= 0.7 and 0.32-0.45 at G = 1
  (G = 0.25, ko = 4 excluded: fit unreliable). The rest is presumably slip and layer terms at O(ke^2) and
  the fit's own roughness; not separated.
- The measured 5% edge of the negative-error regime sits at x = ke ko/G^2 about 0.4 (ko <= 2; about 0.2 at ko = 4;
  grid steps are factors of 2) for every G tested, 0.25 to 0.7. The cells with edges 0.05-0.10 at G >= 0.7, ko = 0.5
  are the positive ke^(3/2) error, which does not follow x.
- Working rule for the straight channel (p = 0, B = 0): trust the theory to about 5% when ke ko/G^2 <= 0.4 and ke <= 0.2.
  An empirical rule, tested on G = 0.25 ... 1, ko = 0.5 ... 4, not proved.

## Ring curvature error: scaling and a validity rule (2026-12-10)
Curvature part c = err(a) - err(a = 10) from the three ring maps (G = 0.5, 2, 8; a = inner radius, width 1):
- Always positive for ko = 0.5 and, at ke <= 0.05, for ko = 2. Decays faster than ke everywhere: local slope between
  ke = 0.0125 and 0.00625 is 1.05-1.58, rising as a grows and ke falls.
- Tightest ring pushed further (ringsmall.py, a = 0.25, ko = 2, G = 2, nth 256/384 extrapolated, nr = 300): total error
  +7.09, +3.08, +1.25% at ke = 0.00625, 0.003125, 0.0015625 (grid map gave 7.11% at 0.00625); slope 1.20 then 1.30,
  error/ke 11.3, 9.9, 8.0. Still falling, so no sign of an O(ke) residual; supports 'right in the limit'.
  The nth = 256 vs 384 difference is 0.08-0.10% of the current, so the extrapolation adds perhaps 0.05 points of doubt.
- At fixed ke, c is roughly proportional to ko^1.2 / a^1.8 and almost independent of G for G >= 2. Exponents drift with ke,
  so there is no clean collapse onto one variable.
- Empirical rule (rings, p = 0, B = 0): error <= 5% when ke ko / a <= 0.025 AND ke ko / G^2 <= 0.4.
  In-sample (chosen from the 150 map points): no violations, and it keeps 89 of the 103 points that are within 5%.
  At 0.06 instead of 0.025 there are 13 violations, so the real edge is near 0.05.
  Held-out (new a, ko, G; ke at the bound and at 2x the bound): 1x bound gives +2.26 (a = 0.75, ko = 1, G = 1), +1.39 (a = 2,
  ko = 3, G = 1.5), +2.27% (a = 0.4, ko = 1.5, G = 0.7); 2x bound gives +4.96, +2.66, +5.02%.
  So 0.025 is conservative by about 2x; the error is roughly 90 * ke ko / a percent for a <= 1 (56 at a = 2).
- Constriction: the first attempt appeared not to transfer (14% at ke = 0.025 against about 4% predicted for neck curvature
  kappa = a k^2 / 2 = 0.74, which allows ke <= 0.017 at ko = 2). That comparison used the bulk flux only. With the layer
  displacement included the error is +4.5%, in line with the ring law and rule (details below). The rule is therefore NOT contradicted by
  the constriction once the comparison is consistent, but it does not capture the width-gradient part of the error.

## Constriction error (2026-12-10)
Setup: ko = G = 2, p = 0, B = 0, period L = 2 unless stated, neck depth a (walls y = +-h(x), h = 1/2 - a(1 - cos kx)/2, k = 2 pi / L).
Error = theory / kinetic - 1 of the total current. Kinetic: nx = 48, ny = 257, nth = 64 (neckscan.csv), checked converged to
about 0.01% at ke = 0.00625 and 0.0016, a = 0.15. Theory: constriction.solve nx = ny = 32, converged to better than 1e-6 (nx, ny to 48).

**Measured: the layer-displacement term.** The layer's x-flux J(x) per wall is ke sqrt(ke ko)(I0 s + ko I1 (2 kappa s - dn(w)/2)),
with I0 = 0.09007, I1 = 0.21221 (exact, channel.layer_integrals), s the wall vorticity and kappa the wall curvature. Because J varies along the
wall, the bulk stream function is not 0 and Q on the walls but J_bottom and Q - J_top. This is linear in the leading-order solution, so its
effect on the total current is one extra solve with no free parameter (constriction.solve key Qdisp). Checks: for flat walls it reproduces
the integrated channel.asymptotic to 6e-5 relative at ke = 0.025 (regression check in update.py; 0.6% off at ke = 0.1 where the layer is as
thick as the channel half-width, as expected). This is a bookkeeping/matching term that the paper's O(ke) theory does not contain; it is
O(ke^1.5). Not novel by assumption: the literature search is not done. It is a diagnostic that explains the data, not a proved result.

| a = 0.15 | ke | 0.1 | 0.05 | 0.025 | 0.0125 | 0.00625 | 0.003125 | 0.0015625 | 0.00078 | 0.00039 |
|---|---|---|---|---|---|---|---|---|---|---|
| bulk only, % | | +55.6 | +29.8 | +14.7 | +6.71 | +2.87 | +1.17 | +0.48 | +0.18 | +0.10 |
| with displacement, % | | -0.00* | +5.28* | +4.51 | +2.682 | +1.347 | +0.604 | +0.251 | (ke = 0.0125 ... 0.0015625 redone 2026-12-11 with the common extrapolation; old values were +2.69, +1.35, +0.61, +0.28) +0.108 +-0.015 (superseded: +0.0975 +-0.0009, see 2026-12-11) | +0.0356 +-0.0014 (2026-12-11) |
| error/ke of the displaced theory | | | | 1.80 | 2.15 | 2.15 | 1.93 | 1.60 | 1.25 +-0.01 (old rows: 2.15, 2.16, 1.96, 1.80, 1.38) | 0.91 +-0.04 |

| a = 0.05 | ke | 0.1 | 0.05 | 0.025 | 0.0125 | 0.00625 | 0.003125 | 0.0015625 | 0.00078 | 0.00039 |
|---|---|---|---|---|---|---|---|---|---|---|
| bulk only, % | | +23.5 | +11.2 | +4.88 | +1.99 | +0.78 | +0.30 | +0.13 | +0.05 | +0.02 |
| with displacement, % | | +0.39* | +1.23 | +0.85 | +0.44 | +0.20 | +0.09 | +0.06 | +0.020 +-0.010 (superseded: +0.0121 +-0.0005) | +0.0035 +-0.0010 (2026-12-11) |

- * Outside the validity of the displacement term: it assumes a thin layer, and sqrt(ke ko) / (neck half-width) is 1.28, 0.90 (a = 0.15, ke = 0.1, 0.05) and 0.99
  (a = 0.05, ke = 0.1). At a = 0.15, ke = 0.1 the layer flux is -96% of the current, and the '-0.00%' is a coincidence, not agreement. I used values up to a ratio of about 0.65
  (a = 0.15, ke = 0.025) and the threshold itself is a guess.
- Uncertainties at ke <= 0.00078 are kinetic only (grid rows are in lowke.csv). The a = 0.15, ke = 0.00039 point (2026-12-10, solve_sym, ny = 513
  full-equivalent): kinetic 0.1706431, 0.1707334, 0.1707745, 0.1707799 for nx = 48, 64, 96, 112. Apparent order about 3.3 (pre-asymptotic);
  extrapolating with order 2 to 3.5 gives 0.170788-0.170795. Adding the ny correction measured only at nx = 48 (513 -> 769: +1.6e-5) gives
  error +0.04 to +0.05%, error/ke 1.0-1.2. PROVISIONAL: ny convergence at nx >= 96 is unchecked and the ny limit beyond 769 is unknown.
  a = 0.05 at ke = 0.00039 was not redone.
- The bulk-only error behaves like ke^1.3 (local slope 0.90 to 1.29 over ke = 0.1 ... 0.0016), heading toward ke^1.5, as an omitted O(ke^1.5) layer flux predicts.

**Measured: low-ke constriction with solve_sym2 (2026-12-11).** Kinetic grids: nx = 64/96/128 (96/128/160 at ke = 0.000195) at ny = 257 half;
ny = 257/385/513 at nx = 64 (and 96 at ke = 0.00039); nth = 32 with the nth = 32 -> 64 shift measured at nx = 48. All rows are in lowke.csv / lowke2.csv;
`python extrap.py` reproduces the table. Procedure (fixed in advance, same for every point): nx limit from the three largest nx by fixed order 2,
fixed order 3 and free order (if 1.5 <= p <= 5), middle of the extremes; ny correction to infinity the same way; nth correction (7/6) of the measured
64/32 shift (second order assumed); band = linear sum of the half-ranges (conservative, but it assumes the order is between 2 and about 4).
Theory (nx = ny = 32) is identical to 8 digits at 32, 48 and 64 at both ke.

| ke | a = 0.15 error, % | error/ke | a = 0.05 error, % | error/ke |
|---|---|---|---|---|
| 0.00078 | +0.0975 +-0.0009 | 1.25 +-0.01 | +0.0121 +-0.0005 | 0.15 +-0.01 |
| 0.00039 | +0.0356 +-0.0014 | 0.91 +-0.04 | +0.0035 +-0.0010 | 0.09 +-0.03 |
| 0.000195 | +0.0094 +-0.0032 | 0.48 +-0.17 | -0.0004 +-0.0018 | -0.02 +-0.09 |

- Old-row bias: the earlier rows (neckscan: nx = 48, ny = 257 full-equivalent / necklaw grids, no extrapolation) were 1-11% high in error/ke
  (ke = 0.0015625: 1.80 -> 1.60; 0.00078: 1.38 -> 1.25; 0.003125: 1.96 -> 1.93; 0.00625 and 0.0125 unchanged at 2.15). Compare only rows from the same procedure.
- Measured, a = 0.15, common procedure: error/ke = 2.15, 2.15, 1.93, 1.60, 1.25, 0.91, 0.48 for ke = 0.0125 ... 0.000195 (last: 0.48 +-0.17, upper bound 0.78).
  Ratios per halving: 1.00, 0.90, 0.83, 0.78, 0.73, then 0.53 (0.86 at the upper bound). Local exponent of the error (error ~ ke^q): 1.0, 1.16, 1.27, 1.36, 1.46,
  then 1.9 (1.2 at the upper bound). So error/ke keeps falling at every halving, the fall steepens through q = 1.46 (measured, small uncertainties), and the
  last step is uncertain. No single power law fits ke = 0.003 ... 0.000195 (free exponent q = 1.32 +- 0.01 but chi2 13 on 3 dof; fixed 1.5 chi2 418). A
  constant O(ke) offset plus a ke^1.5 term fits worse (chi2 27, offset 0.53). The data therefore show no sign of error/ke approaching a nonzero constant, but they are not
  a clean ke^1.5 either; q is still rising at the lowest ke. (An intermediate fit giving q = 1.50 +- 0.04 used the old rows and is withdrawn.)
  Uncertainties assumed for the fits: +-0.02 (ke = 0.003, 0.0016; the nx sequence is non-monotone there, 2.6e-6 scatter), 0.01, 0.04, 0.17.
- The ke = 0.000195 point rests on the y extrapolation. Without extrapolating y (ny = 513 only, nx and nth corrected) the error is +0.015% (error/ke 0.78 at a = 0.15)
  and +0.005% (0.25 at a = 0.05): an upper bound, since the ny correction is positive. So error/ke at ke = 0.000195 lies between 0.48 and 0.78 (a = 0.15) and
  between about 0 and 0.25 (a = 0.05); both are below the ke = 0.00039 value either way.
- The ny correction (to infinity from ny = 257): +2.3e-5 (a = 0.15) and +3.8e-5 (a = 0.05) at ke = 0.00039; +4.8e-5 and +8.0e-5 at ke = 0.000195; it is
  comparable to the error itself there. Apparent order in ny about 3 (not 2). The ny step is independent of nx: at ke = 0.00039, a = 0.15,
  257 -> 385 -> 513 gives +1.55e-5, +3.7e-6 at nx = 96 and +1.56e-5, +3.7e-6 at nx = 64. At ke = 0.000195 it was measured at nx = 64 only (assumed, not checked).
- The nx convergence slows at lower ke: a = 0.15, ke = 0.000195, nx = 96/128/160: 0.1701460, 0.1701671, 0.1701739 (steps 2.1e-5, 0.7e-5);
  ke = 0.00039, nx = 96/112/128/160: 0.1707745, 0.1707799, 0.1707826, 0.1707849. The apparent order drifts (3.4 -> 3.9), so the extrapolated
  limits are the least secure part at a = 0.15.
- Not tested: nth beyond 64, ke below 0.000195, nx above 160, a = 0.05 nth shift at nx > 48, and whether the ny step is independent of nx at ke = 0.000195.
- This is a statement about the displaced theory's error at ko = G = 2, L = 2 only. It is not a proof that the residual vanishes faster than ke, and it is not a result about other ko, G or L.

**Measured: what the leftover depends on** (necklaw.csv; ke = 0.0125 and 0.00625; kinetic nx = 24 L, ny = 193, nth = 32; 13 geometries):
- At fixed neck curvature kappa = 0.247 the displaced error at ke = 0.00625 is 0.154%, 0.207%, 0.618% for L = 1, 2, 4 (largest wall slope h' = 0.039, 0.079, 0.157).
  At fixed h' = 0.039, kappa from 0.062 to 0.247 changes it only from 0.109% to 0.154%. So curvature alone does not set the leftover.
- Doubling ke multiplies the error by 1.8-2.2 in every geometry, i.e. O(ke)-like in this window (ke^1.5 would give 2.8).
- Against the ring law 90 ke ko kappa %, the displaced error is 1.35-1.6x larger at a = 0.15 and 0.7-0.8x at a = 0.05; ratio ranges 0.55-3.1 over all geometries.

**Measured: ko and G dependence, with flat-channel baselines (kogscan.csv, 2026-12-10).** Geometries (L, a) = (2, 0.05), (2, 0.15), (4, 0.2);
(ko, G) = (2, 2), ko = 0.5, 1, 4 at G = 2, G = 1, 4 at ko = 2; ke = 0.0125, 0.00625, 0.003125; kinetic nx = 24 L, ny = 193 (257 at the
smallest ke), nth = 32 (necklaw grid). Every row also stores the flat-channel error from the same two solvers at width 1 and at the neck
width W = 1 - 2a. 'Excess' = displaced error minus the flat error at width W, divided by ke (fraction per unit ke):

| excess/ke at ke = 0.00625 | ko 0.5 | ko 1 | ko 2 | ko 4 | G 1 (ko 2) | G 4 (ko 2) |
|---|---|---|---|---|---|---|
| L = 2, a = 0.05 | 0.029 | 0.076 | 0.181 | 0.385 | 0.146 | 0.192 |
| L = 2, a = 0.15 | 0.369 | 0.883 | 1.969 | 3.98 | 1.717 | 2.042 |
| L = 4, a = 0.2 | 0.115 | 0.315 | 0.752 | 1.60 | 0.661 | 0.777 |

- The flat-channel error is NOT small next to the leftover: at a = 0.05 it is 40-45% of the displaced error (more at ko = 0.5). The necklaw
  two-term fit (90 kappa + 3000 h'^2) had no intercept and so absorbed it. Treat that fit as superseded; it was not refitted.
- Slope versus curvature: (4, 0.2) and (2, 0.05) share neck curvature 0.247 with 2x the wall slope. Excess ratio 4.0-4.5 at every ko and G and ke tried.
  So the geometry factor and the (ko, G) factor separate, and the gradient part is stable in its share. (The neck widths also differ, 0.6 vs 0.9, so
  '4 = slope ratio squared' is suggestive, not shown.)
- ko: excess grows like ko^1.1-1.4 (local exponents 1.2-1.4 from 0.5 to 1, falling to 1.0-1.1 from 2 to 4). Roughly proportional to ke*ko; not exact.
- G: weak. G = 4 is 1-6% above G = 2, G = 1 is 10-15% below. Momentum relaxation is not what sets the leftover.
- ke: excess/ke is nearly flat over 0.0125 ... 0.003 (falls 10-25% at ko <= 1, flat at ko >= 2). Still O(ke)-like in this window, as before.
- ko = 4 at a = 0.15, ke = 0.0125 (layer/neck-half-width ratio 0.64) and L = 4, a = 0.2, ke = 0.0125, ko = 4 (0.75) drop: displacement term at the edge of validity.
- Grid: nth = 32 and nx = 24 L not re-checked at ko = 4 or G = 1 (only at ko = G = 2). Untested there.

**Empirical only (not a law; superseded, see the flat-baseline note above):** best two-term fit of error/ke (percent per unit ke) is about 90 kappa + 3000 h'^2 (rms relative misfit 0.17, 26 points,
ko = G = 2 only). A form slope + a^2 k^3 fits nearly as well (0.18), so the data do not identify the functional form. Single terms: slope^2 0.40,
curvature 0.75. The robust statement is only: the width gradient matters, curvature alone is not enough.

**Rule check.** For ke <= 0.0125 (a = 0.15) the ring rule (ke ko kappa <= 0.025, kappa_neck = 0.74 gives ke <= 0.017) predicts <= 5%; measured 2.7% at 0.0125.
For a = 0.05 (kappa 0.247, rule ke <= 0.05) measured 1.23% at ke = 0.05 (marginal validity of the displacement term there). No violation seen, but the rule
under-describes the gradient part (a = 0.15 error is 1.35-1.6x the ring law).

**Measured (2026-12-11, second pass): ny steps at ke = 0.000195.** At nx = 96 the steps ny_half 257 -> 385 -> 513 are +3.23e-5, +7.8e-6 (a = 0.15) and
+5.41e-5, +1.30e-5 (a = 0.05), the same as at nx = 64 to about 1e-8, so the nx-independence assumed before is now checked. extrap.py values are unchanged
(a = 0.15: 0.48 +-0.17; a = 0.05: -0.02 +-0.09). At nx = 48, a = 0.15, ny_half = 769 gives 0.1698969 (a further +3.9e-6). Hand estimate (order 2 to 3.5 beyond 769,
NOT through extrap.py, whose fixed procedure does not use these rows): error/ke 0.50-0.56, and the no-y-extrapolation upper bound drops from 0.78 to about 0.65.

**Tested (2026-12-11): hypothesis (i)** (`python hyptest.py i`; theory solver, nx = 48, 64, ny = 40; mirror a = 0.15 and a non-mirror shape with a 0.04 sin 2kx term).
- The current response to an extra wall slip g matches dQ = -(1/(4L)) oint w0 g ds over both walls (w0 = leading wall vorticity) to about 1e-8 on values of order 1.
  Numerical check of a reciprocity relation; no written proof.
- Hence g = c dw0/ds gives zero for any x-shape. But the local reflection (handedness) symmetry already forbids that term at B = 0, and in a y-mirror channel every
  forbidden term (kappa dw/ds, d(kappa w)/ds) cancels between the two walls. So (i) excludes very little.
- Symmetry-allowed derivative terms do NOT vanish (d2w/ds2: +1.27, kappa' dw/ds: -1.89 at mirror a = 0.15). 'Derivative slip terms cannot matter' is false.
- constriction.solve now takes shape(x) -> (h, h', h'') and returns wall data with slip_response / shift_response; default behaviour unchanged (9 checks pass).

**Tested (2026-12-11): hypothesis (ii)** (`python hyptest.py ii`). The layer field was built in nearest-point coordinates and integrated through VERTICAL sections.
It differs from the J(x) used in Qdisp by O(sqrt(ke)) relative (1.3% -> 0.45% for ke = 0.0016 -> 0.0002, a = 0.15), and the induced current change scales as ke^2
(measured order 1.99-2.00): dQ/Q/ke = -1.5e-2, -1.9e-3 at ke = 0.0016, 0.0002 (a = 0.15), under 1% of the measured error/ke. So the section geometry does not
explain the residual. This tests only the geometry of the existing layer field, not missing next-order layer terms.

**Fits (2026-12-11): hypothesis (iii)** (`python hyptest.py iii`; empirical; r = error/ke, 7 points, a = 0.15, sigma floored at 0.01).
- r = c05 ke^0.5 + c1 ke + c15 ke^1.5 (no O(ke) error) fits all 7 points: chi2 4.6 / 4 dof, coefficients 57, -466, 1140. Two terms suffice for ke <= 0.0031
  (55, -359; chi2 2.5 / 3). So the plateau at ke = 0.006-0.0125 can be two competing terms and is no argument against a higher-order explanation.
- With a free constant c0 AND a ke^0.5 term: c0 = -0.13 +-0.07 (7 points, 4 terms), -0.09 +-0.09 (5 points), -0.29 +-0.24 (4 points): consistent with zero or slightly negative.
  The 3-term version with c0 on 7 points is rejected (chi2 31 / 4).
- WITHOUT a ke^0.5 term, r = c0 + c1 ke + c15 ke^1.5 fits the 4 lowest points with c0 = +0.35 +-0.11 (chi2 1.3 / 1). So an O(ke) residual is disfavoured only
  if one accepts a ke^1.5 error term (expected from the sqrt(ke) expansion). Not decided by data alone.

**Measured (2026-12-11): geometry refit (task 1d)** (geomfit.py, geom.csv, geomflat.csv, full table in geomfit.txt). 13 geometries, ko = G = 2, ke = 0.0125, 0.00625,
one grid ladder + the extrap.py procedure; it reproduces the fine-grid a = 0.15 values (2.149 vs 2.155, 2.147 vs 2.146). Grid bands in error/ke <= 0.023.
Excess = (error - flat error at neck width)/ke ranges 0.024 to 3.72. An alternative baseline (local flat channels in series) changes it by < 0.04.
- Empirical only: excess ~ a^1.8 k^2.7 W^-1.4 (W = neck width, k = 2 pi / L); exponents p 1.81-1.85, q 2.54-2.82, r -1.1 to -1.65 across both ke and baselines,
  rms relative misfit 12-14%. That is far above the grid uncertainty, so this is NOT the functional form.
- Single curvature (rms 63-64%) and curvature + slope^2 (25-38%) are poor; the old 90 kappa + 3000 h'^2 form is withdrawn. kappa^2 + slope^2: 12-21%.
- At fixed slope 0.079 the excess is 0.41, 0.19, 0.14 for L = 1, 2, 4: slope alone does not set it.
- Not redone: ko / G dependence (kogscan.csv keeps its old grids), ke below 0.00625 across geometries.

**Open / untested (hypotheses):**
- Update 2026-12-11: superseded by the solve_sym2 table above (0.00039: 0.91 +-0.04; 0.000195: 0.48 +-0.17, upper bound 0.78; see the old-row bias note and the local exponents 1.0 -> 1.46, then uncertain). Earlier update 2026-12-10: with ke = 0.00039 resolved in nx (provisional) error/ke at a = 0.15 reads 2.16, 1.96, 1.80, 1.38, ~1.1
  for ke = 0.00625 ... 0.00039. Still falling (factor about 0.8 per halving; ke^1.5 would give 0.71), so o(ke) is favoured but NOT shown;
  an O(ke) residual with coefficient below about 1 is not ruled out. The flat-channel error (about 0.1 per unit ke here) is included in these numbers.
- The 1(c) arguments have now been tested (see above): (i) true but narrow, (ii) confirmed at O(ke^2), (iii) inconclusive on a nonzero constant.
- Earlier statement: whether the displaced residual vanishes faster than ke is NOT established. Slopes at ke <= 0.006 are about 1.1; error/ke at a = 0.15 goes 2.16, 1.96, 1.80, 1.38 +-0.2 for ke = 0.00625 ... 0.00078 (suggestive of
  a fall, but the ke = 0.00039 point is unresolved, and the a = 0.05 values at the lowest ke are 0.3 +-0.1). A small O(ke) residual in the theory at nonzero width gradient is NOT ruled out.
- The physical origin of the gradient part is unknown. Candidates (none tested): layer terms with tangential derivatives, the vertical-section versus normal-section layer geometry,
  other O(ke^1.5) matching terms beyond the displacement shift.
- (Done 2026-12-10, see kogscan above: leftover ~ ke ko^(1.1-1.4), nearly G-independent.) Formerly: only ko = G = 2 was scanned. The suspicion 'changing cross-section' is supported (width gradient matters) but
  the main part of the original 14% was the bookkeeping above, which I had not suspected.

## Next steps
1. Ring leftover (partly done, 'Ring leftover, session 2' and '3', and the fifth literature pass): the leftover is real, ~26% of the kappa J block, same (kappa, ko) structure as the T5/T6 pieces, carried by the convex wall in the data.
   SESSION 5: (g0) done, identity terms raise the coefficient; (g) done, the curved layer (layer.py) explains most of the J deficit and gives c_P = 2.8-3.3 at kappa delta 0.06-0.13, -> 4.
   SESSION 6: (k) DONE (ringcurved.py): curved-layer replacement reduces the all-point leftover (f -0.256 -> -0.093, flagged-dominated, chi2 58/17) but leaves it unchanged on unflagged points (-0.295 -> -0.231) and at a >= 2; (l) DONE (wallident.py): the 10-15% excess is in the bulk order-ke slip term evaluated on the leading-order field (97%), not in the layer (T2 within 9% of flat/4, P_T within 4.5% of the curved layer); about half is the slip-induced change of the wall vorticity.
   SESSION 7: step 1 DONE (shapes.py, kinetic2d shape= and gauge=, see 'Session 7, step 1'). NEXT (full list in NEXT_SESSION.md): 2 ring and constriction with magnetic field (bulk (18b)-(18e), slip (19c), layer functions Y2/T2); 3 ring ke^1.5: analytic second-order bulk term (m), layer solve with the G term in a copy of layer.py (n), kappa delta <= 0.06 with signal (o); 4 p = 4 layer functions vs the paper's Fig. 8, Hall field at smaller ke; 5 literature / authors; 6 Windows desktop program last. Status of (m): net mismatch 0.6-1.1% of the order-ke slip, ~ke ko in a pure-bulk test but 0.3-0.6% off the kinetic number; (n) sensitivity only; (o) not started; (p) done (noise).
   Older list: (a) DONE 2026-12-12 (grazing.py): odd tomographic layer is continuous at grazing; (a') DONE 2026-12-12 (ringko small-G cases): the shortfall is one factor ~0.75 on the whole kappa block, not on T5, T6 or T4 alone;
   (b) re-derive the wall identity (step 2) and P_T(0) with the layer's curvature coupling kept; look for a 3 in place of the 4 in the kappa terms (no source for it found; my h2-layer estimate says the 4 stands);
   (c) 1b needs a ring with larger width (ring.py has width 1) so that the layer separates from the bulk; (d) a geometry with a strongly concave wall (separates even/odd in kappa);
   (e) ke < 0.003 with a grid study; (f) per-wall slip from the kinetic bulk profile. Gas-side S-layer corrections are in Sone 2007 and Sone-Takata 1992 (not read).
2. Literature: five passes (10 queries + 1 paper read); nothing on ke^1.5 tomographic slip found; Hattori-Takata II read: closest analogue, structure only. Ask the authors.
3. DECISION (user, 2026-12-13): the end product is a WINDOWS DESKTOP PROGRAM, not a web app; the Next.js plan is dropped and the interface is postponed until the scientific base is complete. server.py (FastAPI) stays only as an optional local service and is not the deliverable; tomoflow_api.py is the layer a desktop GUI would call. Packaging (e.g. PyInstaller .exe with a Qt or Tk front end) has to be built and tested on Windows; it cannot be built or tested in this Linux container. Priority now: the scientific base (items 1-2 and the scope extensions: magnetic field, p = 4, general shapes in the kinetic solvers).
   Magnetic field and p = 4: DONE for the straight channel only (channelB.py, session 6, verified as listed there); NOT done for the ring and constriction (needs the 2D bulk equations (18b)-(18e) with the 1/rc terms and the B-dependent slip (19c)). General shapes in the kinetic solvers (constriction.solve takes shape(x); kinetic solvers do not): NOT started. FastAPI service + Python API + README + tests: first version done (session 6, tomoflow_api.py); lookup of the channel table is a nearest-cells minimum, not a fit; no authentication, no request-size limits beyond the pydantic bounds.
The older empirical geometry law (task 1d) describes the old theory's error; the derived g3 supersedes it as the explanation for most of it.

## Latest results
<!-- AUTO:START -->
Generated 2026-12-14

- PASS: flat walls, 2D theory vs analytic = 1.05e-10 (limit 1.0e-08)
- PASS: flat walls, bulk + layer-displacement current vs integrated channel.asymptotic, ke = 0.025 (relative) = 6.04e-05 (limit 2.0e-04)
- PASS: flat channel, theory vs kinetic (relative) = 9.11e-03 (limit 1.5e-02)
- PASS: constriction kinetic grid change (relative) = 3.47e-04 (limit 5.0e-03)
- PASS: half-domain kinetic (solve_sym) vs full solve, same nodes (relative) = 4.13e-12 (limit 1.0e-08)
- PASS: quarter-domain kinetic (solve_sym2, x and y mirrors) vs full solve, same nodes (relative) = 6.93e-12 (limit 1.0e-08)
- PASS: non-even wall shape (shapes.warp), solve_sym vs solve, same nodes (relative, max over x) = 1.58e-11 (limit 1.0e-08)
- PASS: same shape mirrored in x, kinetic mean current (reciprocity, relative) = 1.91e-14 (limit 1.0e-08)
- PASS: ringB (krc = 0, p = 0) theory and kinetic vs ring.py, worst relative difference = 8.40e-14 (limit 1.0e-08)
- PASS: kinetic2dB.solve_B (krc = 0) vs kinetic2d.solve, same nodes (relative, mean current) = 2.28e-10 (limit 1.0e-08)
- PASS: flat walls with field (krc = 1): constriction.solve bulk + layer-displacement current vs integrated channelB.asymptotic (relative) = 8.99e-08 (limit 1.0e-06)
- PASS: layer functions at the wall: Y1(0) = 1/(2d), Y2(0) = 9 krc/(8 d), d = 1 + 9 krc^2 (consistency with the slip, Eq. 19c); max abs difference = 5.55e-17 (limit 1.0e-08)
- PASS: flat channel G = 0.25, error ratio ke 0.00625 / 0.0125 (about 0.25 if error ~ ke^2) = 2.49e-01 (limit 4.0e-01)
- PASS: flat channel with next-order slip (hot.py), error ratio ke 0.00625 / 0.0125 (ke^2: 0.25, ke^1.5: 0.35) = 2.55e-01 (limit 3.0e-01)
- PASS: bulk decay rate: |delta + ke ko / (2 G^2)| / (ke ko / (2 G^2)), ke = 0.001, G = 0.5, ko = 2 = 6.46e-03 (limit 2.0e-02)
- PASS: ring, |theory - kinetic| / ke = 7.73e-01 (limit 1.0e+00)

Constriction a = 0.15, ko = 2, G = 2, current:

| ke | kinetic (total current) | theory, bulk flux only | theory, bulk + layer displacement | hydrodynamic |
|---|---|---|---|---|
| 0.1 | 0.323 | 0.503 | 0.323 | 0.170 |
| 0.025 | 0.221 | 0.253 | 0.231 | 0.170 |
| 0.00625 | 0.185 | 0.190 | 0.188 | 0.170 |
<!-- AUTO:END -->

## Log
- Channel reproduced; 2D asymptotic and kinetic solvers built; discrepancy found in constriction.
- 2026-12-10: Packaged as a portable project with auto-updating results
- 2026-12-10: Ring test: coded curvature terms supported; altered versions diverge. Added ring.py and a check.
- 2026-12-10: Found Corbino paper (overlap on curvature terms). Built ring error map over radius, ko, ke.
- 2026-12-10: Ring error map extended to G = 0.5 and 8; flat channel at G = 0.5, ko = 2 is off by 17% at ke = 0.1, so that error is not curvature; cause unknown. errormap.py takes G; update.py limit display fixed
- 2026-12-10: Small-G flat-channel miss resolved: code matches paper Eqs. 58-66 (sympy), kinetic converged, error/ke -> 0 at G = 0.25-2 (large ke^2 term at small G, paper never tested small G). Added regression check
- 2026-12-10: Straight-channel validity map over G, ko, ke (fitflat.py): net error is a positive ke^1.5-like term plus a negative ke^2 term growing faster than 1/G^2 and with ko; 1/G^4 not seen; one 5% cell is a cancellation
- 2026-12-10: Exact bulk decay rate (bulkroot.py) confirms Eq. 61 at O(ke) and gives O(ke^2) coefficients 1/2, 3/8 (numerical); accounts for most of the small-G ke^2 error; straight-channel 5% edge collapses on ke ko/G^2 = 0.4
- 2026-12-10: Ring curvature error: always positive, decays faster than ke (tight ring to ke = 0.0016, slope 1.3 rising); empirical rule ke ko/a <= 0.025 and ke ko/G^2 <= 0.4 passes held-out test with 2x margin; does not transfer to the constriction (14% at ke = 0.025 vs about 4% predicted)
- 2026-12-10: Constriction: the 14% at ke = 0.025 was mostly bookkeeping (bulk flux vs total current); adding the O(ke^1.5) layer-displacement shift of the bulk stream function (no free parameter, matches flat channel to 6e-5) gives +4.5% at a = 0.15 and fits the ring rule within 1.6x; leftover depends on width gradient, not curvature alone; whether it is o(ke) is unresolved (ke <= 0.0004 not resolved). Corrected the bulk-current pitfall. Added neckscan/necklaw/lowke and a regression check
- 2026-12-10: ko/G scan of the constriction leftover (kogscan): ~ke*ko^(1.1-1.4), nearly G-independent; slope-vs-curvature ratio 4.0-4.5 at all ko, G; flat-channel error is 40-45% of the a=0.05 leftover (old fit had no intercept). Added kinetic2d.solve_sym (half domain, exact to 2e-10)
- 2026-12-10: solve_sym rewritten (mirror-angle quadruples: exact to 2e-12, same iterations, half memory, resumable) with regression check; ke = 0.00039 at a = 0.15 resolved to nx = 112: error/ke ~1.0-1.2 provisional (sequence still falling, o(ke) favoured not shown); added NEXT_SESSION.md
- 2026-12-10: solve_sym2 (x+y mirrors, check 9); ke = 0.00039 and 0.000195 grid study with extrap.py; error/ke at a = 0.15 now 1.25, 0.91, 0.48
- 2026-12-10: a = 0.15 error/ke redone with one procedure for ke = 0.0125 ... 0.000195: old rows were up to 11% high; local exponent of the error rises 1.0 -> 1.46, no single power law; (iii) partly tested
- 2026-12-10: hand-off: NEXT_SESSION.md shortened
- 2026-12-10: ny step at ke=0.000195 confirmed at nx=96; hypothesis (i) tested: reciprocity relation, forbidden term, allowed derivative terms do contribute
- 2026-12-10: hypotheses (ii) confirmed O(ke^2), (iii) inconclusive; geometry refit on excess (empirical a^1.8 k^2.7 W^-1.4, 12-14% misfit); literature pass 2: layer displacement is a Sone-type correction, no public code found
- 2026-12-11: derived ke^1.5 slip (hot.py): flat error now ~ke^2, constriction coefficient 59 vs fitted 55-57, 13 geometries near ke^2; ring still has an unexplained ke^1.5 leftover; not always more accurate at moderate ke
- 2026-12-11: ring leftover step 1a/1c: polar re-derivation reproduces 4 kappa J (sympy); radius scan a=0.5-20 shows g3 over-corrects ring by ~20-25% of curvature part, location not found; literature pass 3 (Hattori-Takata curvature)
- 2026-12-11: ring leftover session 3: ko/G scan (192 kinetic rows) shows the missing ~26% of the kappa J block scales like the kappa ko^1.5 pieces, not ko^0.5; cause still not derived; literature pass 4 (nothing on ke^1.5 slip; Hattori-Takata II unread)
- 2026-12-12: ring leftover: per-wall regression (no new kinetic data): shortfall is carried by the convex inner wall (f -0.255 +-0.013); the concave wall's share is unconstrained, so even/odd-in-kappa is not separated
- 2026-12-12: fix example labels in the per-wall note (no change in results)
- 2026-12-12: read Hattori-Takata II in full: second-order curvature slip coefficients are O(1) and tied to first-order layer data by reciprocity; grazing-discontinuity/S-layer is a convex-wall effect, which coincides with the convex-wall location of our shortfall (hypothesis); my ke^2 counting for layer curvature corrections is unsupported; nothing numerical transfers
- 2026-12-12: grazing test (grazing.py): first-order tomographic layer functions are continuous at grazing with finite slope (0.642, 2.000), so the gas-type singularity is absent; convex-wall/grazing hypothesis for the ring shortfall weakened; next is 1b on the kinetic ring solution
- 2026-12-12: ring leftover: 4 small-G cases (T6/T5 up to 0.96) show the shortfall is a single ~0.75 factor on the whole kappa block (f -0.256 +-0.012 over 19 points); T4, T6 alone rejected, T5 alone disfavoured; direct 1b extraction judged infeasible at ring width 1; cause still not derived
- 2026-12-13: ring leftover session 4: hand re-derivation still gives P_T(0) = -kappa J (4); constriction kappa block = 40% of the coefficient (consistent with 10-30% shortfall); direct per-wall slip from the converged kinetic profile (ringslip.py): effective kappa J coefficient c_eff = 3.3 +-0.3 (flat in ke, 6 cases), measured layer flux J is 14-37% below prediction at kappa delta ~ 0.1; cause still not derived; ring.kinetic gained profile=True
- 2026-12-12: session 4: re-derivation still gives 4; per-wall slip from kinetic ring profile gives effective kappa J coefficient 3.3 +-0.3 (not 4), layer flux 14-37% low at kappa delta ~0.1; cause not derived
- 2026-12-12: session 4 step (i): a = 2 profile gives c_eff(J pred) 3.4-3.6 (not 4), J deficit shrinks with kappa delta; weak test (flat part 30% of slip)
- 2026-12-12: session 4: ko = 4 case (flat part 2.6% of slip) gives c_eff(J pred) = 3.24-3.25, same as ko 1-2; kappa J slip coefficient ~3.25 not 4, not derived
- 2026-12-12: session 4: exact identity evaluated on kinetic harmonics; 1/r variation and -3 kappa eps terms are 10-25% each at kappa delta ~0.1, putting eps(0) at 0.74-0.78 of the asymptotic value; effective 3.25 may be finite-kappa-delta, not shown
- 2026-12-12: hand-off: NEXT_SESSION.md updated with session 4 conclusion and step g0
- 2026-12-12: session 5 g0: first-order kappa-delta terms raise the identity coefficient (R = 1 + kN(2 - 1/(kG)^2) > 1), so they do not give 3.2; session 4's R = 0.74-0.78 was an extrapolation mismatch, withdrawn
- 2026-12-12: session 5 g: curved layer at finite kappa delta (layer.py) explains most of the J deficit and gives 4P_T within 5%; slip still 10-15% above it; ke->0 current leftover not yet explained
- 2026-12-12: session 6 step (k): curved-layer kappa J replacement in ring current leftover: pooled f -0.256 -> -0.093 (all points, flagged-dominated, chi2 58/17), -0.295 -> -0.231 on unflagged points; a>=2 leftover untouched; not removed
- 2026-12-12: session 6 step (l): wall identity term by term on kinetic harmonics; the 10-15% slip excess is 97% in the order-ke bulk slip term on the leading-order field (half from slip-induced wall vorticity), layer terms within 9% / 4.5%; excess ~ kappa delta^0.8 +-0.5, depends on ko
- 2026-12-12: session 6: added pitfalls for wallident.py and ringcurved.py, annotated session 5 open items
- 2026-12-13: session 6 step (m) part 1: remaining bulk mismatch is 0.6-1.1% of order-ke slip, ~2-3 ke ko, k>=4 cancels part; second-order bulk term hypothesis, not derived
- 2026-12-13: session 6 step (m) part 2: pure-bulk hierarchy mismatch of the order-ke slip law is proportional to ke ko (coef 3.7-4.5 at a=0.5, 0.4 at a=1), same order as kinetic net but not equal
- 2026-12-13: session 6 step (n): first-order G factor on the curved block changes small-G leftover by 2-6 units, pooled f -0.093 -> -0.048, unflagged chi2 worsens 6.1 -> 14.1/10; sensitivity only
- 2026-12-13: session 6 step (p): the a>=2 leftover 'factor 2 range dependence' is two-point-fit noise (1.2 sigma); M2 gives 4.5-5.8 +-1.5 times kappa; earlier remark corrected
- 2026-12-13: session 6: first usable layer: tomoflow_api.py (wrappers + validity blocks), server.py (FastAPI), test_api.py (5 tests pass), README.md; no solver changed; web interface, B, p=4 not started
- 2026-12-13: session 6: removed cache dirs from the zip, verified the service with a live uvicorn request
- 2026-12-13: session 6: removed stray pip wheels (3.3 MB) accidentally downloaded into the project folder from the zip
- 2026-12-13: decision recorded: Windows desktop program, not a web app; interface postponed until the scientific base is complete
- 2026-12-13: session 6: read the paper PDF and the Sone supplements; channelB.py (magnetic field, p = 4) verified against B=0 code and paper Figs 6, 9 (large ke), Hall field 3-6% above kinetic at ke=0.075; ring/constriction with B not done; Sone supplements contain nothing on curved-wall slip
- 2026-12-13: session 6 packed: NEXT_SESSION.md rewritten with full state and a ready prompt (Windows desktop target, scientific base first, ordered next steps); PROJECT.md next-steps line replaced
- 2026-12-13: session 7 step 1: kinetic solvers take shape= (general y = +-h(x)); found and fixed a GMRES stall for shapes not even in x (exact constant null mode, gauge term, solve_sym2 excluded); theory vs kinetic on cos/sq/warp neck a = 0.15, ke 0.0125-0.003125: error 0.6-4.4%, local exponent 0.9-1.1; 2 new checks (12 pass)
- 2026-12-14: session 7 step 2 started: ringB.py (ring with B and p=4, theory + kinetic with Lorentz term), B=0 identical to ring.py to 1e-13; derivations for ring/constriction with B recorded; one preliminary point only
- 2026-12-14: session 7 step 2: ring scan with field (a = 1, krc 0/1/3, p 0/4); constriction.solve gets krc, p (flat limit 1e-7); kinetic2dB.solve_B with Lorentz term (B=0 identical 2e-10); constriction with field one nth-extrapolated point: +1.6% vs +4.6% at krc 0; nth=32 not converged with field; 15 checks
- 2026-12-14: session 7 step 2: N / Y2 diagnostic: current blind to N (integrates to zero), velocity profile in a = 0.3 neck prefers ~0.25 krc of the printed N terms (hypothesis); nscale diagnostic added to constriction.solve (default unchanged); 15 checks
- 2026-12-14: PRX text of Table I supplied by user agrees with arXiv text; N identity re-derived; layer functions Y1(0), Y2(0) consistent with slip 19c (new check, 16 checks); N-term profile discrepancy still open
- 2026-12-14: N-term profile test at ke 0.00625: printed-N error halves with ke and best fraction moves 0.3 -> 0.5, favouring higher-order/kinetic-accuracy over a formula error (hypothesis)
- 2026-12-14: step 3 diagnostic: iterated-slip resummation on the ring is a ke^2 term of 1-30 units of Q0 ke^1.5 at the fit ke (ringiter.py); no new leftover coefficient; (o) and (m) not done
- 2026-12-14: step 4 partial: retracted the 20e/71 sign flag (t = eps n flips tangent at left wall; 71 follows from 20e); Hall layer terms vs kinetic channel at ke 0.0125-0.05 differ 0.1-0.5% near wall for krc >= 2, not isolated
- 2026-12-14: scope freeze: API extended (ring with field + Hall, constriction shapes and field, strict measured-box validity), PySide6 desktop program app.py with validity boxes, CSV/PNG export, tests; Windows build script written but not run
- 2026-12-14: added devcontainer, GitHub Actions Windows build workflow, .gitignore, README section (not run)

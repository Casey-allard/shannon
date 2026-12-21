# Phase 24 / Pod S / c7-s-w2 — corrected P2 SOS SDP, solver attempts

**Write scope:** this directory only (`runs/phase24/pod_s_spectral/w2_independent_sos/`).
No git/installs/pycache/other-pod writes.

## What was corrected and validated

- **Target scaling fixed:** use adjacency indicator `A1=(M7-I)/u1` (0/1) and
  `Tcoef=ln(1/u1)/m`; earlier Phase23 used A1=M7-I=u1*indicator, which lowered target by
  factor u1. True affine face `p0` solved from `W p=m1, sum p=1`; `B=nullspace(W)` 49x24.
- Corrected direct values on P2 now match the lead exactly:
  * **uniform L_C0*=.9591810653234492** (C_full=.131764601021,target=.619539452439,R_full=1.40719882157)
  * **p1^2 L=.38430557936233767** (C_full=.503727011270,target=.275720995159,R_full=.4099998068)
  * **n2 minimizer (Phase0) L=.16168445631165107** (C_full=.612973524595,target=.228518858260,R_full=.260914675613)
  (w4 vertex .159996678 from lead not separately recomputed in this block.)
- Polynomial L(z) rebuilt analytically with corrected target: coeff range
  [-59.6911,65.9487], L_const=.95918106532345; direct-vs-polynomial random z
  validation maxdiff **1.55e-15**.

## Corrected quadratic-module SOS SDP assembled

Same ansatz: `L(z)=sigma0(z)+sum_{i=0}^{48} p_i(z) sigma_i(z)`, all sigma_i SOS
quadratic in z, `m=[1,z_0..z_23]` (25 monomials), `G_i>=0` 25x25.
50 PSD blocks -> **16,250 Gram variables**, **2,925 polynomial identity constraints**,
A shape2925x16250, **nnz=391,950**.  Saved: `outputs/A_sos_corrected.npz`,
`outputs/Lcoeff_corrected.npy`, `outputs/01_corrected_values.json`.

## Actual solver attempts: FAILED TO RETURN (timeout), no result

1. `scripts/01_sos_p2_corrected.py`: cvxpy SCS eps1e-5, max_iters30000 (then CLARABEL
   planned) — constraint build completed; SCS ran >~95s CPU and was still running at
   the lead wrap; killed.  No status/value.
2. `scripts/02_solve_sdp_fast.py` (loads saved A,L): cvxpy constraint build **19.5 s**;
   SCS eps1e-4, max_iters3000 was run with external timeout120s; **solver did not return
   before timeout** (~100s solver); process killed.

**No solver status, primal/dual objective, gap, minimum eigenvalue, constraint residual,
saved Gram matrices, rational certificate, or Farkas dual exists.**  We cannot claim
feasible or infeasible for the corrected SOS SDP.  `outputs/02_sdp_solver.json` records
the failure only.  Remaining options: smaller symmetry-reduced Gram blocks / different
SDP compiler (direct SCS/MOSEK) or longer wall clock.

All numeric; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_sos_p2_corrected.py`, `scripts/02_solve_sdp_fast.py`
- `outputs/01_corrected_values.json`, `02_sdp_solver.json`, `A_sos_corrected.npz`,
  `Lcoeff_corrected.npy`

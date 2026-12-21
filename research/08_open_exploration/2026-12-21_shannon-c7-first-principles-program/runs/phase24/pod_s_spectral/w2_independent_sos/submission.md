# Phase 24 submission — independent corrected n=2 SOS SDP; solver timed out

**Worker:** c7-s-w2 (task-140, tree-6be26c8968d658d3).

## Corrections validated
Target scaling fixed: A1=(M7-I)/u1 adjacency indicator, Tcoef=ln(1/u1)/m; true affine
face p0 solves Wp=m1,sum p=1; B=nullspace(W)49x24. Corrected P2 values:
- uniform L_C0*=.9591810653234492 (C=.131764601021,target=.619539452439,R_full=1.40719882157)
- p1² L=.38430557936233767 (C=.503727011270,target=.275720995159,R_full=.4099998068)
- n2 minimizer L=.16168445631165107 (C=.612973524595,target=.228518858260,R_full=.260914675613)
These match the lead listed values. L(z) polynomial rebuild validated at random z to
1.55e-15; L coeff range [-59.6911,65.9487], L_const=.95918106532345.

## Corrected SDP assembled
Quadratic-module ansatz L=σ0+Σ_{i=0}^{48} p_i σ_i; 50 PSD blocks25x25; 16,250 Gram
vars; 2,925 polynomial constraints; A shape2925x16250 nnz391,950. Saved A_sos_corrected.npz,
Lcoeff_corrected.npy.

## Solver attempts: no returned solution (timeout/failure)
1. SCS eps1e-5 max_iters30000 in 01_sos_p2_corrected.py: constraint build OK; still
   running after >95s CPU, killed at lead wrap; no status/value.
2. SCS eps1e-4 max_iters3000 via 02_solve_sdp_fast.py: constraint build 19.5s; solver
   did not return before external timeout120s (~100s solver), killed.
**No solver status, objective, gap, min-eig, residual, Gram matrices, rational
certificate or Farkas dual.** Feasibility/infeasibility of the corrected SOS SDP is not
claimed. Failure recorded in `outputs/02_sdp_solver.json`.
Remaining: symmetry-reduced blocks, direct SCS/MOSEK, or longer runtime.

All numeric; no finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_sos_p2_corrected.py`, `scripts/02_solve_sdp_fast.py`
- `outputs/01_corrected_values.json`, `02_sdp_solver.json`, `A_sos_corrected.npz`,
  `Lcoeff_corrected.npy`

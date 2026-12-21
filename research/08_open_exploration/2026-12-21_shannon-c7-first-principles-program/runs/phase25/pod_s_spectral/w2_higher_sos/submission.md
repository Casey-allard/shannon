# Phase 25 submission — module-level2 SOS extension on P2 (timeout, no result)

**Worker:** c7-s-w2 (task-143, tree-6be26c8968d658d3).

## What was assembled
Strict extension of Phase24 level1 (which w1 found infeasible):

`L(z)=σ0(z)+Σ_{i=0}^{48} p_i(z)σ_i(z)+Σ_{i<j} c_ij p_i(z)p_j(z)`,
`G_i≽0` 25x25 (50 blocks), `c_ij≥0` (1176 i<j pairs; p_i² absorbed in σ0).
True P2 p0=uniform1/49, B=nullspace(W)49x24; corrected L coeff from Phase24
(L_const=.959181065323, L range[-59.6911,65.9487]).

Exact sizes: **16,250 Gram variables +1,176 c variables =17,426**; **2,925 polynomial
constraints** (|α|≤3 in24 z vars); A_level1 2925x16250 nnz391,950; C 2925x1176
nnz372,120; **A_aug 2925x17426 nnz764,070**. cvxpy formulation built; SCS eps1e-7,
max_iters100000 launched.

## Solver outcome: timeout, no result
SCS did not return within ~120s wall (~2min process); killed at lead wrap. **No status,
primal/dual objective, gap, Gram matrices, min PSD eigenvalue, residual, rational
certificate, or Farkas dual.** Feasibility/infeasibility of level2 extension not claimed.
`outputs/01_module_level2.json` records sizes/failure only.

## Not attempted
Denominator Q*D SOS, symmetry-reduced G2 blocks, higher degree; w1 handles d5 Handelman.
Next: direct SCS/MOSEK with longer bounded time/warm start, G2 symmetry blocks, or dual
Farkas extraction. No finite-only Theta(C7) claim; all numeric.

## Files
- `scripts/01_module_level2.py`
- `outputs/01_module_level2.json`

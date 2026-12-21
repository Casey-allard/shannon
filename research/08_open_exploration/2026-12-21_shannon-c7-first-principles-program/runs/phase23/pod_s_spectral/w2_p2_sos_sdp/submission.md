# Phase 23 submission — quadratic-module SOS SDP on P2 (partial)

**Worker:** c7-s-w2 (task-137, tree-6be26c8968d658d3).

## Status: SDP genuinely assembled; solver not completed before wrap; no certificate

P2 dimension24, p=u+Bz (49 vars, W rank25, nullspace24), p_i(z)>=0 inequalities.
L_{C0*}=1−lnC0−C_full/C0−target cubic in z.

### Numeric P2 values (positive)
- uniform: L=1.23490206048; p1^2: .50701296607; exact n2 minimizer (Phase0): .26338491584;
- 100 random LP vertices: L in [.3481208707,.6184742739]; all positive; no negative found.
(C_full/target as in `01_sos_p2.json`.)

### Assembled SDP
Ansatz: `L(z)=sigma0(z)+Σ_{i=0}^{48} p_i(z) sigma_i(z)`, all `sigma_i(z)=m^T G_i m`
with `m=[1,z0..z23]` (25 monomials), `G_i≽0` (25x25). 50 PSD blocks, **16,250 Gram
variables**, **2,925 polynomial identity constraints** (|alpha|<=3; 24 vars),
A shape2925x16250, **nnz391,950** saved (`A_sos.npz`,`Lcoeff.npy`). L coeff range
[-59.6911,65.9487], L_const1.23490206; analytic coefficients verified vs direct formula
at random z to ~1e-15.

### Solver result
CLARABEL was launched first, then SCS; at the lead wrap request (after >45s CPU) it had
not returned.  The run was stopped.  **No solver status, primal/dual objective, gap,
minimum eigenvalue/PSD residual, Gram reconstruction or Farkas dual is available.**
Thus no proof of Q>=0 and no infeasibility claim for this SDP.

### Context / caveats
Lead reports w1 P2 Handelman degree3/4 infeasible; w3 P2 minimum .161684 and P2-H
tangent min +1.6972.  Those are separate tests.  All our values floating-point; no exact
certificates; no finite-only Theta(C7) claim; no all-n proof.

### Files
- `scripts/01_sos_p2.py`
- `outputs/01_sos_p2.json`, `Lcoeff.npy`, `A_sos.npz`

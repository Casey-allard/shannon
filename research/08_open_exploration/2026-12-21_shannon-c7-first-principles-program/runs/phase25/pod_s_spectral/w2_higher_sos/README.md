# Phase 25 / Pod S / c7-s-w2 — module-level2 SOS extension on true P2: solver timeout

**Write scope:** this directory only (`runs/phase25/pod_s_spectral/w2_higher_sos/`).
No git/installs/pycache/other-pod writes.

## Result: strict extension assembled; SCS did not return; no certificate

Phase24 w1 found the level-1 quadratic-module SOS SDP (L=σ0+Σ p_iσ_i) infeasible.
Here we assembled a **tractable strict extension**: add nonnegative products p_i p_j
(module level2 truncated at degree3):

```
L(z)=σ0(z)+Σ_{i=0}^{48} p_i(z)σ_i(z)+Σ_{0≤i<j≤48} c_ij p_i(z)p_j(z),
G_i≽0 (25x25), c_ij≥0.
```

Since p_i≥0 on true P2, this is still a valid nonnegativity certificate; the p_i p_j
terms are new quadratic nonnegative multipliers outside level1. (p_i² terms are already
SOS in σ0 via (linear p_i)², so only i<j added, 1176 variables.)

## Exact formulation size (assembled successfully)

- true P2 face: p0=uniform1/49, B=nullspace(W)49x24, W=W_u1^{⊗2}; corrected L from
  Phase24 (target fixed, true values validated; L_const .959181065323).
- 50 PSD blocks 25x25 = **16,250 Gram variables** + **1,176 c_ij≥0** = **17,426 variables**.
- 2,925 polynomial-identity constraints (monomials z^α, |α|≤3, 24 vars).
- A_level1 shape 2925x16250 nnz391,950 (saved Phase24).
- C (c_ij columns) shape 2925x1176, **nnz372,120**.
- A_aug=[A|C] shape **2925x17426**, **nnz764,070**.
- cvxpy formulation: `Gs=[Variable(25,25,symmetric)>>0]`, `cs>=0`, `Aaug@xvec==L`,
  objective0. Built successfully with warnings suppressed; launched SCS eps1e-7,
  max_iters100000.

## Solver outcome: TIMEOUT / no result

SCS was still running after ~120 s wall (~2 min total process CPU) when the lead
Phase25 wrap requested stop; process killed. **No solver status, primal/dual objective,
gap, Gram matrices, PSD minimum eigenvalue, constraint residual, rational certificate or
Farkas dual.** `outputs/01_module_level2.json` records the exact sizes and failure only.
We cannot claim feasibility or infeasibility for this module-level2 extension.

## Not done / next options

- No denominator/multiplier SOS (Q*D) or symmetry-reduced G2 blocks attempted.
- No higher SOS degree / Handelman d5 here (w1 owns d5).
- Next: better SDP compiler/direct SCS with warm start, symmetry reduction (G2=F7²⋊
  signed perms), or longer bounded time; or dual Farkas extraction from infeasible run.
- No finite-only Theta(C7) claim.

## Files
- `scripts/01_module_level2.py`
- `outputs/01_module_level2.json` (sizes/status; no Gram saved)

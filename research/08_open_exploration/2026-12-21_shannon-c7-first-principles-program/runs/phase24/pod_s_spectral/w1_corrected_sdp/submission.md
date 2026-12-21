# Phase 24 submission — `c7-s-w1`: corrected true-P2 SOS SDP

**Scope:** Phase 24, Pod S, task-140. Write scope only this directory.
**Verdict:** both bugs fixed; true-P2 level-1 quadratic-module SOS SDP actually solved. CLARABEL and SCS both return **infeasible**; no Gram/PSD certificate and no Farkas dual extracted. No finite-only Θ claim.

## 1. Corrected setup

- target scaling: adjacency indicator `A1_ind=(M7−I)/U1`; `WA=W*Aadj`, `Tcoef=ln(1/u1)/m` → correct `target=(ln(1/u1)/m)Σp_xp_yW_xy a`.
- true face: `p0=uniform1/49`, verified `max|W p0−θ⁻²1|=2.78e−17`; `B=null_space(W)` dim24, `WB=0`, B col sums ≤1.9e−15. `p=p0+Bz` preserves `Wp=θ⁻²1`.
- Corrected direct L: uniform2 `.959181065323`, p1² `.384305579362`, p2 `.161684456312`, w4 support23 vertex `.159996678354`.
- L polynomial degree≤3 in 24 z vars, 2925 coeffs, range [−59.6911,65.9487], const `.9591810653`; poly vs direct max error `9.3e−16`.

## 2. SDP dimensions

`L=σ0+Σ_{i=0}^{48}p_i σ_i`, `σ_i=m^T G_i m`, m=[1,z0..z23], G_i≽0 25×25.
50 PSD blocks; 16,250 Gram variables; 2,925 equality constraints; sparse A 2925×16250 nnz391,950 (`A_sos_trueP2.npz`, `Lcoeff_trueP2.npy`).

## 3. Solver actual results

| solver | status | value | seconds | Gram/min eig/resid |
| :--- | :--- | :--- | ---: | :--- |
| CLARABEL (max_iter500,tol1e−8) | **infeasible** | inf | 145.6 | none (infeasible) |
| SCS (eps1e−7,max_iters100000) | **infeasible** | inf | 25.3 | none (infeasible) |

No optimal/optimal_inaccurate status → no Gram matrices, no PSD min eig/identity residual to save, no polishing. No dual/Farkas extracted from CVXPY infeasible result.

## 4. Status

True-P2 level-1 quadratic-module SOS (`σ0+Σp_iσ_i`, multipliers linear in p) is numerically infeasible; complements Phase23 w1 Handelman d3/d4 infeasibility. This does not prove L<0 or certify L≥0; exact rational/interval verification and rigorous dual remain open. Next: higher module degree (p_i p_j multipliers), alternative Gram basis, or SDP dual extraction. No finite-only `Theta(C7)` claim.

## 5. Files

`scripts/01_corrected_sos_p2.py`; outputs `01_corrected_sos_p2.json`, `summary.json`, `A_sos_trueP2.npz`, `Lcoeff_trueP2.npy`; `README.md`, `submission.md`. No files outside scope; no `__pycache__`.

# Phase 24 / Pod S / worker `c7-s-w1` — corrected n=2 SOS SDP on TRUE P2

**Write scope:** only `runs/phase24/pod_s_spectral/w1_corrected_sdp/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**Corrected true-P2 quadratic-module SOS SDP was actually solved. Both solvers returned `infeasible`:**
```
CLARABEL: status infeasible, value inf, 145.6 s
SCS      : status infeasible, value inf, 25.3 s
```
No Gram/PSD certificate exists (no approximate Gram: status was infeasible, not optimal_inaccurate), and no Farkas dual was extracted. This is a numerical infeasibility result for the level-1 quadratic-module SOS ansatz; it does not prove `L<0` and is not an all-n statement.

## 1. Fixes and true-P2 validation

- **(i) target scaling fixed:** used adjacency indicator `A1_ind=(M7−I)/U1`; `WA=W*Aadj` with the true adjacency count `a(x,y)`; `Tcoef=LN/m`, so `target=(ln(1/u1)/m)Σ p_xp_y W_xy a(x,y)`.
- **(ii) true affine face:** `p0=uniform 1/49`; directly verified `max|W p0−θ⁻²1|=2.78e−17`; `B=null_space(W)` (49×24), `W B=0`, column sums of B `≤1.9e−15`. Thus `p=p0+Bz` preserves the true face `Wp=θ⁻²1` (no wrong `θ²/49` scaling).
- Corrected L direct values: uniform2 **.959181065323**, p1² **.384305579362**, p2 **.161684456312**, w4 support23 vertex **.159996678354** — all positive and matching Phase23 w1/w3/w4.
- Polynomial coefficient reconstruction: L const `.9591810653`, coefficient range [−59.6911,65.9487], 2925 monomials z^α |α|≤3; polyval vs direct L max error **9.3e−16** over random z.

## 2. SDP actually assembled

Ansatz:
```
L(z) = σ0(z) + Σ_{i=0}^{48} p_i(z) σ_i(z),   σ_i(z)=m(z)^T G_i m(z),
m(z)=[1,z0..z23],  G_i ≽ 0 (25×25).
```
- **50 PSD blocks** (σ0 + 49 multipliers p_i), **25×25**; **16,250 Gram variables**.
- **2,925 polynomial identity constraints** (`A vec(G)=L`), sparse A shape2925×16250, **nnz=391,950**.
- A/L saved: `outputs/A_sos_trueP2.npz`, `outputs/Lcoeff_trueP2.npy`.
- CVXPY formulation: `Gs` symmetric; `xvec=cp.hstack([G[triu] for G])`; constraint `A@xvec==L`; `G>>0`; objective minimize0.

## 3. Solver outcome (actual calls)

| solver | status | objective | seconds | Gram/min-eig/residual |
| :--- | :--- | :--- | ---: | :--- |
| CLARABEL (`max_iter=500,tol 1e-8`) | **infeasible** | inf | 145.6 | not produced |
| SCS (`eps 1e-7,max_iters=100000`) | **infeasible** | inf | 25.3 | not produced |

No `optimal`/`optimal_inaccurate` return, so no Gram matrices, PSD minimum eigenvalue, or identity residual exist to report; no SCS polishing applicable. No dual/Farkas was extracted (CVXPY infeasible solution did not save one).

## 4. Interpretation/status

- Within the corrected true-P2 formulation, the level-1 quadratic-module SOS certificate (`σ0+Σ p_i σ_i`, multipliers linear in p, σ quadratic in z) is numerically infeasible. This complements Phase23 w1 Handelman d3/d4 infeasibility (separate LP cones).
- It does **not** imply L<0; positivity of L on true P2 remains unproved/unrefuted; no rational/interval SOS certificate or rigorous dual Farkas was obtained.
- Possible next steps: higher module degree (p_i p_j multipliers), sparse/alternative Gram basis, or rigorous SDP infeasibility dual extraction.
- No finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_corrected_sos_p2.py` — corrected true-P2 SDP assembly + CLARABEL/SCS runs (~3 min total).
- `outputs/01_corrected_sos_p2.json`, `outputs/summary.json`, `outputs/A_sos_trueP2.npz`, `outputs/Lcoeff_trueP2.npy`.
- `README.md`, `submission.md`.

Run pinned: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_corrected_sos_p2.py`. No files outside scope; no `__pycache__`.

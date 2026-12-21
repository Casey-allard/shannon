# Phase 16 / Pod S / worker `c7-s-w1` — optimize `R_phi`, `R2` over `P_3` at `u1`

**Write scope:** only `runs/phase16/pod_s_spectral/w1_n3_optim/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No p∈P₃ with `R_phi≤0` or `R2≤0` found.** The minimum remains the n=3 hyperplane uniform point `p_H`:
```
R_phi(H) = +0.1524906629536505,   R2(H) = +0.08125121108865324,
target nΛln(1/u1) = 0.4500370470057172.
```
H is a strong **local** minimum in all tested directions: SLSQP from interior perturbations returns H; all 25 sampled feasible vertex rays from H have positive one-sided slope; all random vertices, mixtures and uniform have higher values. **No Hessian eigenvalue certificate was computed; global minimality is not proved.**

## 1. Face and objective implementation

- Face constraints `Aeq p=b` (25? for n=3: `1+2(5^3−1)/2=125` real rows of character matrix for B³; rank125) → nullspace dimension **218** (`B` 343×218 orthonormal). `p=p_H+B z`, p≥0.
- Implemented exact sequential conditional rows `q_i`, square collision `C_i=Σq_i²`, `φ(C)=min H` (two-valued Lagrange enumeration vectorized), target `(ln(1/u1)/m)p^T(W⊙a)p`, with analytic gradients wrt p via
  `d(Z f(C))/dA_j=f(C)+2f'(C)(r_j−C)`, then chain rule through `A_i[x,pre,y_i]=Σ_suffix p_y W_xy`.
- Gradient check at interior uniform point along 3 random directions: analytic vs central FD agree to ~`1e-10` relative for both Rφ and R2. At boundary H, the algebraic R2 gradient misses boundary one-sided terms from zero-support rows; SLSQP used interior starts and values; boundary local checks used FD.

## 2. Values at known and random face points (`outputs/01_face_points.json`)

| point | Rφ | R2 | target |
| :--- | ---: | ---: | ---: |
| **H (n=3 hyperplane)** | **0.152490662954** | **0.081251211089** | 0.450037047006 |
| p1³ | 0.983870796589 | 0.791889078623 | 0.413581492738 |
| p1⊗p2 | 0.759642283142 | 0.575431772276 | 0.366379355839 |
| uniform n3 | 2.219798673243 | 2.110798232355 | 0.929309178658 |
| 25 random LP vertices | min 0.777173, max 0.888235 | min 0.604210 | — |
| H mixed with random vertices (λ=.05,.2,.5,.8) | min **0.316116** (λ=.05) | min 0.171093 | — |

Values at H/p1³/p1⊗p2/uniform match Pod E w3 pilot table to <1e-9.

## 3. Optimization results (`outputs/02_slsqp.json`)

SLSQP (218 z variables, linear constraints pH+Bz≥0, analytic interior gradients, cached fun/jac):
| run | nit | final R2 | Rφ at final | p_min | seconds |
| :--- | ---: | ---: | ---: | ---: | ---: |
| R2 from 0.99H+0.01 uniform | 6 | 0.081251211102 | 0.152490663083 | −4.5e−14 | 0.47 |
| R2 from 0.999H+0.001 uniform | 8 | 0.0812512110875 | 0.152490663015 | −1.2e−13 | 1.67 |
| Rφ from 0.99H+0.01 uniform | 3 | 0.081251211078 | 0.152490662956 | −4.6e−13 | 1.65 |

All runs terminate successfully at H (up to ~1e−13 numerical noise; p_max=1/49). This is strong local-min evidence near H.

**Feasible-ray tests at H:**
- Along H→uniform (feasible for t≥0): FD eps=1e−4 gives Rφ slope≈+12.66, R2 slope≈+2.56 at t→0; both increase.
- Toward each of 25 random LP vertices q: FD `(F(H+eps(q−H))−F(H))/eps` at eps1e−4 positive for all; min slopes Rφ **+7.976757**, R2 **+1.785427**.
Thus no sampled feasible descent direction from H; H is a local min on these rays.

**Not done:** full Hessian on tangent space eigenvalues; global optimization from far starts (uniform/random) was not completed before wrap. No claim H is global min. No boundary optimum with lower value found; no Rφ≤0 or R2≤0 candidate. Best values remain H `.152490662954` / `.081251211089`, so sequential bounds remain positive on tested face points.

## Files / reproduce

- `scripts/00_objective.py` — Rφ/R2 and analytic gradients, vectorized φ.
- `scripts/01_face_points.py` — known/random/mixture evaluation → `outputs/01_face_points.json`.
- `scripts/02_slsqp.py` — SLSQP runs → `outputs/02_slsqp.json`.
- `outputs/summary.json` — consolidated.
- `README.md`, `submission.md`.

Run pinned; 01 ~10s (25 vertices), 02 ~4s. No `__pycache__`. No finite-only `Theta(C7)` claim.

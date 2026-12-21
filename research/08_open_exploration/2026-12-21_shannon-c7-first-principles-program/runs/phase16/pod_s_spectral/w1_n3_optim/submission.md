# Phase 16 submission — `c7-s-w1`: optimize `R_phi` and `R2` over `P_3` at u1

**Scope:** Phase 16, Pod S, task-118. Write scope only this directory.
**Verdict:** no `R_phi≤0` or `R2≤0` candidate found. Best minimum remains n=3 hyperplane H: **Rφ=.152490662954, R2=.081251211089**. H is a local minimum by SLSQP and sampled feasible rays; no Hessian/global certificate. No finite-only Θ claim.

## 1. Setup and implementation

Face `P3={p≥0:Aeq p=b}` at u1, `Aeq` 125×343 real character matrix rank125, nullity218. Parameter `p=pH+Bz`, B orthonormal 343×218, p≥0. Objective from Pod E w3:
- `q_i` sequential conditional 7-symbol rows; `C_i=Σq_i²`; `φ(C)` min entropy with collision C;
- `Rφ=Σ_i Eφ(C_i)−nΛln(1/u1)`, `R2=Σ_i E[−ln C_i]−nΛln(1/u1)`;
- `target=nΛln(1/u1)=(ln(1/u1)/m)p^T(W⊙a)p`, `m=θ^{-3}`.
Implemented exact vectorized evaluation and analytic gradients:
`d[Z f(C)]/dA_j=f(C)+2f'(C)(r_j−C)`, chained through `A_i[x,pre,yi]=Σ_suffix p_y W_xy`.
Interior gradient validation at uniform p along 3 random directions: analytic vs central FD agree ~1e-10 relative for Rφ and R2. At boundary H the algebraic R2 gradient misses one-sided zero-support terms; boundary tests use FD.

## 2. Point evaluations (`outputs/01_face_points.json`)

| point | Rφ | R2 | target |
| :--- | ---: | ---: | ---: |
| H n3 | **0.152490662954** | **0.081251211089** | 0.450037047006 |
| p1³ | 0.983870796589 | 0.791889078623 | 0.413581492738 |
| p1⊗p2 | 0.759642283142 | 0.575431772276 | 0.366379355839 |
| uniform n3 | 2.219798673243 | 2.110798232355 | 0.929309178658 |
| 25 random LP vertices | 0.777173–0.888235 | min0.604210 | — |
| H mixed with random vertices | min0.316116 | min0.171093 | — |

Matches Pod E w3 known values at H/p1³/p1⊗p2/uniform to <1e-9. All tested points positive; H smallest.

## 3. SLSQP optimization (`outputs/02_slsqp.json`)

218 z-variables, linear constraints `pH+Bz≥0`, analytic interior gradients, cached fun/jac. Starts:
- `0.99H+0.01uniform`: R2 min, nit6 → R2 `.081251211102`, Rφ `.152490663083`, p_min `−4.5e−14`.
- `0.999H+0.001uniform`: R2 min, nit8 → R2 `.0812512110875`, Rφ `.152490663015`, p_min `−1.2e−13`.
- Rφ from `0.99H+0.01uniform`: nit3 → Rφ `.152490662956`, R2 `.081251211078`, p_min `−4.6e−13`.
All return H up to numerical noise (p_max=1/49). Strong local-min evidence.

## 4. Local ray tests and limits

- Along H→uniform, FD slopes at t→0: Rφ≈+12.66, R2≈+2.56 (both positive).
- Toward each of 25 random LP vertices q, FD along `H+eps(q−H)` at eps=1e-4: all slopes positive; min Rφ slope **+7.976757**, min R2 **+1.785427**.
- Thus no sampled feasible descent direction from H; H local min on tested rays.

**Not certified:** full Hessian eigenvalues on tangent space; global optimization from far starts (uniform/random) not completed before wrap. No claim H global; no boundary lower point discovered. Therefore sequential bound remains positive at all tested P3 points with minimum H values above; no Rφ≤0/R2≤0 counterexample.

## 5. Files

- `scripts/00_objective.py` — objective/gradient.
- `scripts/01_face_points.py` → `outputs/01_face_points.json`.
- `scripts/02_slsqp.py` → `outputs/02_slsqp.json`.
- `outputs/summary.json`, `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.

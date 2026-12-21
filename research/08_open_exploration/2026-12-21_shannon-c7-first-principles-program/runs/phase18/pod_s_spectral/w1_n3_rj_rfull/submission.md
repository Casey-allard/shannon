# Phase 18 submission — `c7-s-w1`: optimize `R_J`, `R_full` on P3 at u1

**Scope:** Phase 18, Pod S, task-124. Write scope only this directory.
**Verdict:** no `R_J`/`R_full` value below H `.081251211088655` or ≤0 found. H remains best. No Hessian/global proof; no finite-only Θ claim.

## 1. Evaluator and validation (`outputs/01_validate_known.json`)

Implemented `jfull_lib.py` with analytic gradients:
`R_J=Σ_i −ln(EC_i)−target`, `EC_i=(1/m)Σ p_x Z_i C_i`;
`C_full=(1/m²)Σ p_x p_y² W_xy²`, `R_full=−ln C_full−target`, `m=θ⁻³`, `target=(ln(1/u1)/m)p^T(W⊙a)p`.
Gradient check at interior uniform along random directions: R_J FD/analytic match ~2e-10; R_full ~1e-10.

| point | R_J | R_full | target/notes |
| :--- | ---: | ---: | :--- |
| H n3 | **.081251211088655** | **.081251211088655** | equals R2; EC=[.587847,1,1], Cfull=.587847 |
| p1³ | .614999710200 | .614999710200 | EC=[.709737]×3, Cfull=.357514 |
| p1⊗p2 | .439696434857 | .465914579013 | R2=.575432; both below R2, all positive |
| uniform n3 | 2.110798232355 | 2.110798232355 | EC=.362994×3, Cfull=.047830 |

Hierarchy `R_J≤R2≤Rφ`, `R_full≤H−L` confirmed; all values positive. R_J and R_full coincide when all level collisions equal (p1³, uniform); at p1⊗p2 they differ but are not ordered relative to each other in general.

## 2. Search/optimization (`outputs/02_optimize_jfull.json`)

SLSQP face dim218 (`p=pH+Bz`, analytic gradients, p≥0):
- R_J from .99H+.01uniform: nit2 R_J=.081251211036, R_full=.081251211065.
- R_J from .999H+.001uniform: nit6 R_J=.081251211107, R_full=.081251211098.
- R_full from .99H+.01uniform: nit2 R_full=.08125121108865.
- R_full from .999H+.001uniform: status4 nit1 (nonconverged), value .082438649 >H.
All converged runs return H up to ~1e−13 p_min noise.

Random LP vertices (12): R_J min `.484900591`, R_full min `.412435036` — above H.
H→uniform slopes: R_J≈+2.191171, R_full≈+1.186316.
H→12 random vertices FD eps1e−4 slopes all positive: min R_J **+1.640668**, min R_full **+1.044715**.

Thus no sampled feasible descent from H; no value below H or ≤0. Full Hessian/global search not completed; no global minimality claim.

## 3. Files

- `scripts/jfull_lib.py`, `scripts/01_validate_known.py`, `scripts/02_optimize_jfull.py`.
- `outputs/01_validate_known.json`, `outputs/02_optimize_jfull.json`, `outputs/summary.json`.
- `README.md`, `submission.md`.

No files outside scope; no git/installs/`__pycache__`; no finite-only `Theta(C7)` claim.

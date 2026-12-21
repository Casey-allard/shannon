# Phase 18 / Pod S / worker `c7-s-w1` — optimize `R_J`, `R_full` on `P_3` at u1

**Write scope:** only `runs/phase18/pod_s_spectral/w1_n3_rj_rfull/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**No `p∈P₃` with `R_J` or `R_full` below H or `≤0` found.** H remains the best:
```
R_J(H)=0.081251211088655, R_full(H)=0.081251211088655, target=0.450037047005717.
```
Analytic-gradient SLSQP from interior perturbations returns H; random face vertices, mixtures, uniform and all sampled feasible rays from H have larger values. No Hessian/global proof; no finite-only Θ claim.

## 1. Evaluators and validation (`outputs/01_validate_known.json`)

Implemented in `scripts/jfull_lib.py`:
- `R_J=Σ_i −ln(E C_i)−target`, `E C_i=(1/m)Σ_{x,pre} p_x Z_i C_i`;
- `C_full=Σ_x p_x C_x=(1/m²)Σ_{x,y} p_x p_y² W_xy²`, `R_full=−ln C_full−target`;
- `target=(ln(1/u1)/m)p^T(W⊙a)p`, m=θ⁻³.
Analytic gradients derived and checked at interior uniform along random directions: `R_J` FD vs analytic agree to ~2e-10; `R_full` agree to ~1e-10.

| point | R_J | R_full | E C_i | C_full |
| :--- | ---: | ---: | :--- | ---: |
| H n3 | **0.081251211088655** | **0.081251211088655** | [.587847,.1,1] | .587847183 |
| p1³ | .614999710200 | .614999710200 | [.709737]×3 | .357513840 |
| p1⊗p2 | .439696434857 | .465914579013 | [.709737,.739722,.850667] | .435050164 |
| uniform n3 | 2.110798232355 | 2.110798232355 | [.362994]×3 | .0478297518 |

At H both equal R2=.081251211089; at p1⊗p2 `R_J=.439696 < R2 .575432`, `R_full=.465915 < R2` and both ≤H−L=.759642 (not ordered to R2). Hierarchy `R_J≤R2≤Rφ`, `R_full≤H−L` verified; at p1³/uniform R_J=R_full=R2 (all C_i equal). All positive.

## 2. Optimization/search (`outputs/02_optimize_jfull.json`)

**SLSQP on face dim218** (`p=pH+Bz`, linear constraints p≥0, analytic gradients):
- R_J from `0.99H+0.01uniform`: nit2, R_J=.081251211036, R_full=.081251211065, p_min=−2.0e−13.
- R_J from `0.999H+0.001uniform`: nit6, R_J=.081251211107, R_full=.081251211098, p_min=−1.4e−14.
- R_full from `0.99H+0.01uniform`: nit2, R_full=.08125121108865, p_min=−1.3e−14.
- R_full from `0.999H+0.001uniform`: SLSQP status4 at nit1 (not converged), value R_full=.082438649 >H; no lower value.

**Random LP vertices (12):** R_J min `.484900591`, R_full min `.412435036` — both far above H.

**Feasible rays from H:**
- H→uniform FD slopes: R_J≈**+2.191171**, R_full≈**+1.186316**.
- Toward 12 random LP vertices q, FD along `H+eps(q−H)` at eps=1e−4: all slopes positive; min R_J slope **+1.640668**, min R_full **+1.044715**.

No point below `.081251211088655` or ≤0 found; H local min on all tested directions/optimizer. Full Hessian and global optimization from far starts not completed; no claim H global.

## Files / reproduce

- `scripts/jfull_lib.py` — R_J/R_full evaluators + analytic gradients.
- `scripts/01_validate_known.py` → `outputs/01_validate_known.json`.
- `scripts/02_optimize_jfull.py` → `outputs/02_optimize_jfull.json`.
- `outputs/summary.json`, `README.md`, `submission.md`.

Run pinned command. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.

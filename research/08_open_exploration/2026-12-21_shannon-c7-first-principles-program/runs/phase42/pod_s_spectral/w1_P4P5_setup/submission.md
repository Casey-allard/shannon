# Phase 42 submission — `c7-s-w1`: P4/P5 face LP setup + first P4 vertices

**Scope:** Phase 42, Pod S, task-195. Write scope only this directory.
**Verdict:** P4/P5 face matrices verified; hitting-line crystals feasible; P4 two HiGHS random vertices solved optimal support625, R2 .948095/.904328, Rphi1.160974/1.118162 — both above hitting-line .784851/.892424; no drop/negative. P5 Gaussian LP timed out/no vertex. No finite-only Θ claim.

## 1. Setup/validation

P4 A shape625×2401 nnz50625 rank625 uniform residual3.47e−18; P5 A shape3125×16807 nnz759375 rank3125 uniform residual2.60e−18; b=θ^-n; normalization implied. Hitting lines L1230/L1240 uniform K⊥ feasible residual≤5.2e−18: n4 R2/RJ/Rfull=.784850621874,Rphi.892423554035; n5 R2/RJ/Rfull=1.488450032659,Rphi1.632356445116. Evaluator digits copy bug fixed; final values recomputed.

## 2. P4 HiGHS vertices

| objective | solve s | support | face residual | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Gaussian | .88 | 625 | ≤5.2e−12 | 1.552975443377 | .914489166271 | .195161143096 | .790910956591 | .948095114326 | 1.160974094287 | .719440520557 |
| sparse200 | 1.41 | 625 | small | 1.464750095958 | .862536558295 | .236041257693 | .739496757501 | .904327573585 | 1.118161538302 | .581212110204 |

Both status0 optimal, min p=0, sum≈1, support625=rank; vectors saved. Both above line baseline; no lower/negative.

## 3. P5

Gaussian LP started, did not return before tool SIGTERM; time_limit60 not returned before wrap; no vertex/support/eval saved; status−9 recorded. Sparse not started. No more long runs.

## 4. Files

`scripts/pn_lib.py`, `scripts/01_P4P5_lp.py`; outputs `01_P4P5_lp.json`, `vertex_n4_0_gaussian.npy`, `vertex_n4_1_sparse.npy`, `summary.json`; `README.md`, `submission.md`, `submission.json`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.

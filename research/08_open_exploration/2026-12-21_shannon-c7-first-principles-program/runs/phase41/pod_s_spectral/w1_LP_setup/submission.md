# Phase 41 submission — `c7-s-w1`: full P6 face LP setup/validation + HiGHS timeout

**Scope:** Phase 41, Pod S, task-192. Write scope only this directory.
**Verdict:** P6 matrix A verified (15625×117649, nnz11,390,625, rank15625, A p=m1); known crystals feasible residual<8e−19; evaluator validated. HiGHS full LP time-limited at90 s with no vertex returned; no R2/Rphi LP sampling result. No finite-only Θ claim.

## 1. Face setup

`B5=W0[:5,:]` rank5; `A=B5^{⊗6}` sparse CSR shape(15625,117649), nnz=11,390,625, built<1 s; rank=5^6=15625. b=m·ones; uniform residual6.29e−18; normalization implied. Known crystal table / D / EC validated: K* R2 .030747107975,Rphi .328194578473,RJ −.020398119960,D11; R2-min orbit .021955432225/.327422050195,RJ −.011568915343,D11; lead .190253473026/.328820050559,RJ .105648766899,D13; Rphi-min .296847404341/.171954789950,.145891019450 is orbit1 rows_order [[0,3],[0,1],[0,2],[1,0],[2,0],[3,1]], D11.

## 2. HiGHS attempts (`02_lp_vertices.json`)

Gaussian objective: status1 time limit reached,97.93 s; sparse1000 objective: status1 time limit reached,93.04 s. No feasible vector/vertex returned; no R2/Rphi evaluated. HiGHS primal_status Infeasible under timeout is not an infeasibility proof (known crystals feasible). Solve-time obstruction full 15625×117649 LP with11.39M nnz; no reduction attempted.

## 3. Files

`scripts/face_lib.py`, `01_face_setup.py`, `02_lp_vertices.py`; outputs `01_face_setup.json`, `01_face_setup.log`, `02_lp_vertices.json`, `summary.json`; `README.md`, `submission.md`, `submission.json`. No files outside scope; no `__pycache__`; no finite-only `Theta(C7)` claim.

# c7-e-w4 — Phase 43: corrected P5 evaluator verified; P5 LP retries timed out; no vertices

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 43; same roster) |
| Target | retry P5 random-objective LP vertices with highs-ipm/ds/presolve/longer; evaluate R2/Rφ with CORRECT w1-convention evaluator; seek below `.392719957`/`.584176014` or ≤0 |
| Status | **Correct evaluator verified:** D1=u1*A (NOT plain adjacency; Phase42 w4 bug fixed/retracted), known n5 line crystal support2401 residual2.6e−18 gives **R2=1.488450032658, Rφ=1.632356445115**, matching prior line values. **P5 LP still no vertices:** highs-ipm presolve True and highs-ds presolve True both hit 28s time limit (status1; no primal x); third highs-ipm presolve False killed at deadline. No P5 vertex R2/Rφ; no below-target/counterexample claim. Targets n5 product minima `.392719957/.584176014` remain untested by vertices. EOH out of scope; corridor unchanged. |

## 1. Correct P5 setup/evaluator

`W1=I+u1*Adj(C7)`, `R=W1[:5,:]` rank5, `A=R^{⊗5}` shape3125×16807
nnz759375, `b=θ^{-5}1`. Evaluator uses `D1=u1*Adj` for the derivative
term (so `E=p^T(Σ_site D1⊗W...)p/m` and target=E ln(1/u1)); Phase42 w4's
D1=plain adjacency omitted u1 and gave invalid P4 values—this was retracted
in Phase42 synthesis and is fixed here. Known line crystal K=line(1,2,3,0,0),
uniform on K⊥ support2401: `max|Ap−b|=2.602e−18`, **R2=1.488450032658,
Rφ=1.632356445115** (matches prior known line values). `scripts/01_P5_retry.py`,
`outputs/P5_retry.json`.

## 2. P5 LP retry results

| run | method | presolve | time | status | primal x |
|---|---|---:|---:|---|---|
| 1 | highs-ipm | True | 28.2 s | status1 Time limit reached (primal_status Feasible) | **None returned** |
| 2 | highs-ds | True | 35.3 s | status1 Time limit reached (primal_status Infeasible) | **None returned** |
| 3 | highs-ipm | False | killed at deadline | running | none |

Both completed attempts returned `res.x=None` despite time-limit; no
support/residual/vertex metrics. **Zero P5 vertices sampled or evaluated.**
No R2/Rφ values at P5 vertices; no drop below `.392719957/.584176014` or
≤0 claimed. Solver timeout is not infeasibility.

## 3. Coverage / status

P5 setup/line crystal verified only; no successful LP vertex. No sparse/
structured objectives or warm-start completed (highspy available but warm
start/crossover model not implemented before deadline). Known n5 product
minima H×p2 `.392719957/.584176014` remain the targets; n5 line crystal
1.488450/1.632356; P4 corrected values from Phase42 are ≫ targets. No
uniform proof; no unconditional Θ claim; EOH out of scope; corridor
unchanged.

## 4. Artifacts

* `scripts/01_P5_retry.py` → `outputs/P5_retry.json`, `.log`
Read-only inputs: u1/theta, prior K line/crystal values. Only this member dir
written; no pycache; no git.

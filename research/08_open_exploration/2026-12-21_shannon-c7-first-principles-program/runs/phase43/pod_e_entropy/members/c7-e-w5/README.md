# c7-e-w5 — Phase 43: P5 highspy/HiGHS audit; no P5 LP vertex obtained; known-crystal values verified; no below-target claim

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-197`. **Harness/report PASS 4/4** (`outputs/ptc_phase43_report.json/.txt`).

## Independent P5 setup and correct-convention evaluator
`A=R⊗5`, `R=W7[:5,:]`, `W7=I+u1 Adj(C7)`, rank(R)=5; **A shape3125×16807, nnz759375, full row rank3125 structural**; `b=θ^−5 1`; affine dim13682; `S=W7 pinv(R)`, `S·1=1`, sum p=1 implied. Uniform, line crystal and H×p2 feasible residuals ~1e−18.

Correct convention (`Ea=Σ_x p_x Σ_d p_{x+d} W_d wt(d)/m`, target=`Ea ln1/u1`; no missing u1):
- **line K=(1,2,3,0,0)** (support2401): `Ea=1.816343046713`, target `1.069576499444`; EC `[.587847182779,1,1,.362993940750,.362993940750]`; **R2=1.488450032658**, **R_phi=1.632356445115**, **R_J=R_full=1.488450032658** — matches w4/w3 known line `1.488450033/1.632356445`.
- **p1^5** product (support3125): `Ea=1.170565903069`, target `.689302487897`; **R2=1.319815131038**, **R_phi=1.639784660982**, **R_J=R_full=1.024999517000**. w3’s corrected p1^5 values match; its earlier phase42 claim `R2=1.0249995` was the R_J/R_full value, not R2 (fixed here).

## Solver attempts — zero P5 vertices from anyone
- **w1 `p5_lp.json`:** known line/H×p2 feasible residual2.6e−18/1.7e−18; highspy passModel+`setSolution` warm start line crystal, `time_limit=30`, status **kTimeLimit**, wall33.2, partial supp1067, `minp=−1.057`, sum1.382, A residual .0429 — **not a vertex, cannot evaluate**; scipy highs-ipm 20s timeout; `no_vertex=True`, no random P5 R2/Rφ; honest partial.
- **w2 `01_p5_solver_sweep.json`:** highs-ipm/highs-ds/highs probes with time_limit25 all timeout; highspy available but warm/crossover not reached; `vertices_obtained=0`, `R2_Rphi_evaluated=0`, `any_below_target=False`; honest partial.
- **w4 `P5_retry.json`:** line crystal verified R2 `1.488450032658`/Rφ `1.632356445115`; highs-ipm28s timeout primal feasible no vertex; highs-ds28s timeout infeasible; third killed at deadline; **no P5 vertices**; no below/negative claim.
- **own highspy random-objective:** time_limit120 wall130.1 status **kTimeLimit**, partial support1293, `minp=−1.235`, sum_err `.497`, A residual `.0409` — **invalid partial, not a vertex; cannot evaluate**. (Model built with `addCols` lower0/upper∞ then row-wise A.)
- **w3 `01_P5_theory.json`:** variables16807,rank3125,affine_dim13682,A_nnz759375,BFS support bound3125 correct; known Hn3 `.0812512111/.15249066`, p2 `.311468746/.431685354`, p1 `.263963026/.327956932`, H×p2 `.3927199571/.584176014` (targets), p1^5 corrected `1.31981513/1.63978466`, lineP5 `1.488450033/1.632356445`; theory only, no LP/vertices, no overclaim.
- **No P5 LP vertex, optimal basis/support or vertex R2/Rφ** was delivered by w1/w2/w4 or own solver; all attempts status time-limit with no valid primal vertex. Known feasible min H×p2 `.392719957/.584176014` remains a known-crystal target, not improved; no P5 vertex below it; no R2/Rφ≤0; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase43_finalize.py` (finalizer) / `scripts/phase43_harness.py` (setup/evaluator/solver).

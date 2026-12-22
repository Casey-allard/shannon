# Pod E — Phase 43 brief (goal round 42): retry P5 random-objective LP vertices with highspy/warm start/presolve/IPM; evaluate R2/Rphi; seek below n5 product min .392719957/.584176014 or counterexample

**Phase 43 · task-197 · timeline tree-6be26c8968d658d3.** Roster unchanged 6. Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`. No unconditional Theta claim; EOH out of scope. Write ONLY under `runs/phase43/pod_e_entropy/` (workers only members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No installs.

## Retry P5 LP with better solver options

From Phase42: P5 has 7^5=16807 vars, rank5^5=3125 equalities, affine dim13682. `R=W1[:5,:]` rank5; `A=R^{⊗5}` shape3125×16807, nnz759,375 (~9.1MB CSR); `b=θ^-5 1`; `W1=I+u1 Adj(C7)`, u1=1/(2cosπ/7), θ=7/(1+2u1). Sum p=1 implied. `/opt/homebrew/opt/python@3.15/bin/python3`; check `import highspy` availability (maybe highspy installed in scipy HiGHS build or site-packages). If highspy unavailable, scipy `linprog(method='highs-ipm')`, `'highs-ds'`, `options={'presolve':True,'time_limit':...}`; options `dual_feasibility_tolerance`, `primal_feasibility_tolerance`, `ipm_optimality_tolerance`, `simplex_strategy`, `threads`. No installs.

Known feasible P5 crystals:
- line crystal K line(1,2,3,0,0): uniform H=K⊥ size7^3=343? Phase42 w2 says support2401 (=7^4? K dim1 -> K⊥ size7^4=2401). Known line crystal R2 `1.488450033`,R_phi `1.632356445`; feasible `Ap=b` residual~1e−18.
- prior product minima H×p2: R2 `.392719957`,R_phi `.584176014` (targets; construct p as product of n? H n3? × p2; verify feasible/support and exact values).
- p1^n product p1 support5 nondegenerate vertex: n5 R2? p1^5 w3 reported R2 1.0249995 (but w5 flag w3 R2=RJ for p1 products; compute directly via validated n5 evaluator).
- warm start: highspy `setSolution` / `Highs.setSolution` before run; or use scipy highs with a custom basis? If highspy unavailable, warm start may not be exposed by scipy; use `highs-ipm` (interior point) or `'highs-ds'` dual simplex with `presolve=True`, longer time_limit, random objective; also try `linprog` with `method='highs-ipm'` to get basic? IPM returns interior not vertex; need crossover (`run_crossover`?) or use dual simplex. If only IPM converges interior, report non-vertex and do not claim vertex; can try crossover options.
- P5 random objective Gaussian/sparse/structured; evaluate R2/Rphi at vertices via validated n5 evaluator (Phase42 w1 evaluator `entropy_lib.py`/`p4_lp_search.py` fixed convention; w5 corrected w4 formula; use w1 convention: E = p^T(W*A_count)p/m (without 1/u) and target=E ln(1/u1); RJ etc). Verify known line/product values before sampling. Seek below `.392719957/.584176014` or ≤0; report status/vertices/support/timing.

## Tasks

1. **w1:** P5 setup/warm-start experiments highspy/scipy IPM/presolve; known line/product verification; run random-objective solves, extract vertex/status/support; evaluate n5 R2/Rphi; report best/coverage/timing.
2. **w2:** P5 solver options sweep: highs-ipm/highs-ds/highspy if available, presolve on/off, tolerance/threads, sparse/structured random objectives; evaluate vertices; seek below targets/counterexample.
3. **w3:** theory P5 vertices/support dims; warm start LP/basic solution behavior; product minima vs generic vertices; possible lowering; no overclaim.
4. **w4:** independent targeted longer runs/structured objectives/warm starts on P5; evaluate; seek below targets/counterexample.
5. **w5:** PTC audit: independent P5 setup/feasibility/status/vertex and R2/Rphi recompute; audit claims.

## Deliverables

Root: `PHASE43_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, this brief. Each member README.md, submission.json, scripts/, outputs/.

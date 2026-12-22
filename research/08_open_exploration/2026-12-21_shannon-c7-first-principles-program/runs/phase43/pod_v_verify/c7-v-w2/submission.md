# c7-v-w2 — Phase 43 submission: P5 setup/known feasibility/correct D1=u1*A verified; zero random P5 LP vertices/n5 LP-level R2/Rφ; no verified drop below product min/no ≤0; w5 kInfeasible artifact; H×p2 RJ discrepancy; no Θ

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-199). **Machine-readable:** `submission.json` (9 entries; 5 doc issues).

## 0. Explicit answer
**No complete proof/counterexample for Θ(C7); corridor unchanged; no unconditional Θ.** Phase43 Pod E: zero random P5 LP vertices; no n5 LP-level R2/Rφ; no verified drop below known P5 product minima R2 `.392719957156917`/Rφ `.584176013899461`; no R2/Rφ≤0/counterexample/proof. Zero vertices from solver timeouts/resource limits, not negative evidence. Correct convention D1=u1*Amat verified; Phase42 adjacency bug retracted.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P43-P5-SETUP-KNOWN-FEASIBILITY-CORRECT-EVALUATOR | A3125×16807 nnz759375 rank3125 dim13682 bθ^-5; line support2401 resid2.602e−18 R2 1.488450033/Rφ1.632356445; H×p2 support1029 resid1.73e−18 R2 .392719957/Rφ.584176014; p1^5 support3125 R2 1.319815131/Rφ1.639784661; correct D1=u1*A; H×p2 RJ discrepancy | **VALID** |
| P43-W1-HIGHSPY-WARMSTART-TIMEOUT-INFEASIBLE-PARTIAL-NO-VERTEX | highspy1.16.1 warm start seed4301 kTimeLimit33.22s partial INFEA support1067 minp−1.057 sum1.382 resid.0429 not vertex; scipy IPM timeout20.32s; zero P5 vertices; known H×p2/line feasible; no vertex values/drop | **VALID_FRAGMENT** |
| P43-W4-CORRECTED-D1-P5-RETRY-ZERO-VERTICES | D1=u1*A fixed; line R2 1.488450033/Rφ1.632356445; highs-ipm28.2s/highs-ds35.3s time-limits res.x None,third killed; zero vertices/values/drop; honest partial | **VALID_FRAGMENT** |
| P43-W3-P5-THEORY-KNOWN-PRODUCTS-WARMSTART-IPM | P5 dims/support; H×p2 .3927199571/.584176014/RJ.315947742/Rfull.342165891; p1^5 R2 1.31981513/Rφ1.63978466/RJ=Rfull1.024999515; line high; warm-start/IPM interior/crossover caveats; normal-cone bias; nonlinear objective not necessarily vertex-min; no LP/no obstruction/no Θ | **VALID_FRAGMENT** |
| P43-W5-PASS4-REPORT-CORRECT-EVAL-HIGHSPY-KINFEASIBLE-ARTIFACT | PASS4/4 setup/known correct eval/inventory + recorded highspy kInfeasible0.08s status8 iters0 support0 resid.00249 sum_err1; model artifact NOT infeasibility; line/p1^5 exact correct values; no vertex values/drop; docs pending report exists | **VALID_FRAGMENT** |
| P43-W2-NO-PHASE43-OUTPUTS | w2 no README/submission/output; outputs empty,probe script only; no P5 vertex claims; honest gap not negative evidence | **VALID_FRAGMENT** |
| P43-NO-P5-VERTICES-NO-LP-VALUES-NO-DROP-CONDITIONAL | zero P5 vertices/no n5 LP R2/Rφ/no verified drop below product minima/no ≤0/counterexample/proof; solver failures not infeasibility; no vertex-min/all-n proof; conditional only; no Θ | **CONDITIONAL** |
| P43-ROOT-DOCS-AUDIT | root honest zero vertices/no LP values/no drop; label w5 kInfeasible artifact; reconcile w1/w3 H×p2 RJ; w2 absent/w5 docs pending; no proof/no Θ | **VALID_FRAGMENT** |
| P43-PRIOR-NO-SOLUTION-THETA | phase42 P4 w1 30 vertices high/w4 below-n9 Rφ refuted bug; phase41 P6 zero LP vertices; phase40 G local far above minima; phase39 general G positive; phase38 M3 partial; phase37 pair edges; phase36 n21 direct no drop; phase35 Grassmann/Pod S tautology; phase34 n18; phase33 barG/G3; phase32 valid barG R2>0 n9/all13; etc; no Θ | **PRIOR_ART** |

## 2. Exact receipts
- P5 A=R^⊗5 3125×16807,nnz759375,rank3125,dim13682,bθ^-5 .00248791706690007. Known line support2401 resid2.6020852139652106e−18: w4 R2 1.4884500326581767,Rφ1.6323564451154235,RJ1.4884500326586416; w5 R2 1.488450032658316,Rφ1.632356445115412,RJ/Rfull1.4884500326586; EC [.587847182779,1,1,.362993940750,.362993940750],Ea1.816343047,target1.069576499. H×p2 support1029 resid1.73e−18: w1/w3 R2 .392719957156917,Rφ.584176013899461; w1 RJ .334809372960831 vs w3 .3159477421 discrepancy; Rfull w3 .342165891. p1^5 support3125 w5 R2 1.319815131038323,Rφ1.639784660981725,RJ=Rfull1.02499951700009. Correct D1=u1*Amat.
- w1: highspy1.16.1; warm start setSolution kOk; seed4301,time_limit30,kTimeLimit after33.22s partial INFEASIBLE supp1067,minp−1.057065,sum1.382049,resid.042907 not vertex; scipy highs-ipm time_limit20 status1 after20.32s primal feasible no x. w4: highs-ipm28.1896s status1 time limit primal feasible res.x None; highs-ds35.2591s status1 time limit primal infeasible res.x None; third killed. w5: highspy simplex kInfeasible status8 0.08096s,iters0,support0,residual.002487916,sum_err1.0,minp0.0—artifact, known feasible resid2.6e−18.
- Zero P5 vertices/values; no below product min .392719957/.584176014/no ≤0/no counterexample; w3 no LP; w2 absent; w5 README/submission pending at root (report exists).
- No vertex-min theorem; nonlinear R2/Rφ need not vertex-min; normal-cone sampling not uniform; no all-n proof/no interval/no R2/Rφ≤0/H−L counterexample; R_J/Rfull dead P6/n9; H−L positive; only R2/Rφ live; conditional only; no unconditional Θ; α(C7⁴)=108 never upper; prior phases unchanged.

Deliverables: README.md, submission.json, submission.md, carried scripts/make_submission, outputs/phase43_poll.log,pod_e_snapshot_final.json. All runs pinned.

# LEDGER (Phase 43) - Pod E, task-197

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-43 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | setup/known | A shape3125x16807 nnz759,375,b=theta^-5 verified; line crystal support2401 resid2.6e-18 R2 1.488450032658/Rphi1.632356445115; product Hxp2 support1029 resid1.73e-18 R2 .392719957157/Rphi.584176013899. docs w1/w4/w5 | verified |
| L1 | P5 LP retry | ZERO vertices: w2 scipy probes highs-ipm/ds/presolveFalse all time limit25 no solution/support+2 terminated; w1 highspy1.16.1 setSolution accepted, time_limit30 kTimeLimit after33.22s INFEASIBLE partial(supp1067,minp-1.057,sum1.382,resid.0429) not vertex; scipy highs-ipm20s time limit feasible primal no vertex; w4 highs-ipm28.2s status1 feasible res.x None, highs-ds35.3s status1 infeasible res.x None, third killed; w5 highspy Gaussian kInfeasible0.08s no x. | FAILED/TIMEOUT |
| T1 | w3 theory | P5 dims/support<=3125; product/line/p1^5 values; setSolution not basis; IPM interior support>>3125 not vertex, need crossover/dual simplex; normal-cone sampling not uniform; P4 vertices high; no monotonicity/obstruction. docs present | proved/empirical |
| M1 | Missing | P5 random vertex; more solver time/options/crossover; accepted below-target/<=0; no all-n proof; no invalid support-E L; no unconditional Theta bound | open |

## Verdict

ZERO P5 random-objective vertices, no n5 LP-level R2/Rphi; known product minimum .392719957/.584176014 remains unrefuted; no below-target/<=0/counterexample; no all-n proof; no invalid support-E L; no unconditional Theta bound; corridor unchanged; EOH out of scope.

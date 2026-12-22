# BLOCKER (Phase 42) - P4 vertices sampled but w1/w4 values conflict (~.69); P5 zero vertices (timeouts); w5 audit missing; no accepted drop

**Task:** task-194. **Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

P4/P5 random-objective HiGHS vertices: P4 sampled w1 30/30 + w4 6/6 successes support625 residual~1e-14; P5 ZERO vertices (w2 Gaussian timed out180s exit124; w4 two probes hit25s time limit status1). CRITICAL UNRESOLVED DISCREPANCY: w1 P4 R2 .906211-1.020791,Rphi1.119468-1.213623,RJ~.73 vs w4 P4 R2 .215189-.237355,Rphi.412254-.439215,RJ~.07; difference~.69 constant, likely target/E[a] derivative convention (w1 E=sum k u^k via W*count vs w4 derivative sum k u^(k-1) via adjacency1). w5 audit NOT delivered (script only); values disputed; w4 Rphi .412254 < n9 .429682791 but > n3H .152490662 is NOT accepted pending audit; w1 R2/Rphi far above targets. w3 p1^4 R2 .819999614 conflicts w1 p1^4 R2 1.055852104831/RJ.819999614. NO accepted R2/Rphi<=0 or below n9 R2 .006290758767 or n3H .081251211/.152490662; no P5 R2/Rphi. No all-n proof; no counterexample.

w3 baseline notes: H n3 R2 .0812512111,Rphi .15249066; w3 p1^4 R2 .819999614 conflicts w1 p1^4 R2 1.055852104831/RJ.819999614 - flag convention/definition discrepancy.

Missing w5 independent audit, P5 vertices, accepted below-n9/n3H values. No invalid support-E L; no all-n proof; no R2/Rphi counterexample; corridor unchanged; EOH out of scope.

# LEDGER (Phase 42) - Pod E, task-194

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-42 results | Status |
| :--- | :--- | :--- | :--- |
| P4a | w1 P4 vertices | 30/30 HiGHS successes; supports623-625; R2 .906211-1.020791,Rphi1.119468-1.213623; best k22 R2 .9062110349778972/Rphi1.119468084007547/RJ.732581. docs present | sampled; values disputed |
| P4b | w4 P4 vertices | 6/6 Gaussian HiGHS successes support625; R2 .215189-.237355,Rphi .412254-.439215; sample0 R2 .215188752169/Rphi.412254432700. Rphi<n9 .429682791 but NOT accepted pending audit. docs present | sampled; values disputed |
| P5 | P5 vertices | zero: w2 setup R^tensor5 nnz759375,known feasibility2.6e-18,Gaussian seed4242 timed out180s exit124; w4 2 objectives hit25s time limit status1. No n5 R2/Rphi. docs present | FAILED/TIMEOUT |
| T1 | w3 theory | P4 dim1776/support<=625; P5 dim13682/support<=3125; p1 nondegenerate vertex,p1^4/p1^5 nondegenerate; H n3 .081251211/.15249066; p1^4 R2 .819999614 conflicts w1 R21.055852104831/RJ.819999614. docs present | proved/empirical; conflict flagged |
| D1 | DISCREPANCY | w1 P4 R2/Rphi ~.9-1.2 vs w4 ~.2-.44, difference~.69 constant; likely target/E[a] derivative convention (w1 E=sum k u^k vs w4 k u^(k-1)); w5 PASS5/5 docs present; UNRESOLVED; w4 Rphi<n9 NOT accepted | OPEN |
| M1 | Missing | P5 vertices; more P4 objectives; accepted below-target R2/Rphi/counterexample; no all-n proof; no invalid support-E L; no unconditional Theta bound | open |

## Verdict

w1 P4 correct R2 .906211-1.020791/Rphi1.119468-1.213623; w4 corrected R2 .978327-.999912/Rphi1.181012-1.201772; no valid below-target value; P5 zero vertices due to solver timeouts; w5 PASS5/5 docs present. No R2/Rphi<=0 accepted; no all-n proof; no R2/Rphi counterexample; no invalid support-E L; no unconditional Theta bound; corridor unchanged; EOH out of scope.

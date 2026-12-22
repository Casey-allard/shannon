# PHASE 42 RESULTS - P4/P5 random-objective HiGHS vertices: P4 sampled but w1/w4 values conflict (~.69); P5 zero vertices (timeouts); w5 audit missing; discrepancy unresolved

**Phase 42, task-194, timeline tree-6be26c8968d658d3.** Roster unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

P4/P5 random-objective HiGHS vertices: P4 sampled w1 30/30 + w4 6/6 successes support625 residual~1e-14; P5 ZERO vertices (w2 Gaussian timed out180s exit124; w4 two probes hit25s time limit status1). CRITICAL UNRESOLVED DISCREPANCY: w1 P4 R2 .906211-1.020791,Rphi1.119468-1.213623,RJ~.73 vs w4 P4 R2 .215189-.237355,Rphi.412254-.439215,RJ~.07; difference~.69 constant, likely target/E[a] derivative convention (w1 E=sum k u^k via W*count vs w4 derivative sum k u^(k-1) via adjacency1). w5 audit NOT delivered (script only); values disputed; w4 Rphi .412254 < n9 .429682791 but > n3H .152490662 is NOT accepted pending audit; w1 R2/Rphi far above targets. w3 p1^4 R2 .819999614 conflicts w1 p1^4 R2 1.055852104831/RJ.819999614. NO accepted R2/Rphi<=0 or below n9 R2 .006290758767 or n3H .081251211/.152490662; no P5 R2/Rphi. No all-n proof; no counterexample.

w3 baseline notes: H n3 R2 .0812512111,Rphi .15249066; w3 p1^4 R2 .819999614 conflicts w1 p1^4 R2 1.055852104831/RJ.819999614 - flag convention/definition discrepancy.

## Details

- **w1 P4:** 30/30 HiGHS successes supports623-625, residual<=3.4e-15; R2 .906211-1.020791,Rphi1.119468-1.213623; best k22 sparse200 support625 R2 .9062110349778972,Rphi1.119468084007547,RJ.7325805652749114,Rfull.5801191766383865,H-L1.2469684153769416. Known p1^4 R2 1.0558521048306277,Rphi1.311827728785369,RJ.8199996135999985; Hxp1 R2 .3452142372963104,Rphi.480447595149993,RJ.2862511144886518. docs present.
- **w4 P4/P5:** P4 6/6 Gaussian HiGHS successes support625 residual~1e-14; sample0 R2 .215188752169/Rphi .412254432700; range R2 .215189-.237355,Rphi .412254-.439215. Rphi .412254<n9 .429682791 but >n3H .152490662; R2 .2152>n9/n3H. NOT accepted pending audit. P5 2 objectives hit25s time limit status1 zero vertices. docs present.
- **w2 P5:** setup verified R=W7[:5,:] rank5,A=R^tensor5 shape3125x16807 nnz759,375(~9.125MB CSR),rank3125,b=theta^-5 1; known crystal K line(1,2,3,0,0) uniform H2401 max|Ap-b|=2.60e-18,sum1; Gaussian seed4242 timed out180s exit124, zero vertices/no n5 R2/Rphi. docs present.
- **w3 theory:** P4 dim1776/support<=625; P5 dim13682/support<=3125; p1 support5 nondegenerate n1 vertex, p1^4/p1^5 nondegenerate vertices; H n3 R2 .0812512111,Rphi .15249066. w3 p1^4 R2 .819999614 conflicts w1 p1^4 R2 1.055852104831/RJ.819999614 - convention discrepancy. Normal-cone sampling not uniform; R2/Rphi nonlinear; heuristic coverage not proof. docs present.
- **w5:** no README/submission/output at final; script only; independent audit NOT delivered. w1-vs-w4 difference ~.69 constant for R2/Rphi/RJ suggests target/E[a] derivative convention discrepancy (w1 E=sum k u^k via W*count vs w4 derivative sum k u^(k-1) via adjacency1). Unresolved; w4 Rphi .412<n9 .42968 NOT accepted.

## Missing / audit

Missing w5 audit, P5 vertices (timeouts), accepted below-target values or counterexample; no all-n proof; no invalid support-E L; no unconditional Theta bound; corridor unchanged; EOH out of scope.

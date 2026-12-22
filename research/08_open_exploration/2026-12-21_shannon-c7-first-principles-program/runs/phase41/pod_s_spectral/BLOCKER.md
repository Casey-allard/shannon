# Pod S — Phase 41 BLOCKER (task-192, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: generate P6 face vertices (random LP objectives or
structured) and local/random mixtures; evaluate R2/Rphi; seek lower/counterexample.

## VERIFIED RESULTS

1. **P6 setup (w1,w2,w3,w5):** A=Wsel^{⊗6},Wsel first5 rows W1 rank5; shape
   **15625×117649**,nnz11,390,625,build0.43–0.46s; rankA=5^6=15625; RHS θ^-6 1
   (m=.0007498995262). Known n6 crystals feasible p≥0,sum1,A p residual
   7.6e−19, support2401. Baselines: n6 R2-min orbit5 [[0,1,0,1,2,3],
   [1,2,2,0,5,3]] R2 .021955432225414,Rphi .327422050195015,RJ−.011568915343397,
   Rfull .048171111078503,D11; n6 Rphi-min orbit1 R2 .171954789950,Rphi
   .296847404341358,RJ .145891019450,D11; K* [[0,2,3,1,1,0],[1,5,3,2,0,2]]
   R2 .030747107975,Rphi .328194578473,RJ−.020398119960,Rfull.048171111079,D11;
   leadK [[1,1,2,4,6,4],[5,3,2,1,5,6]] R2 .190253473026,Rphi .328820050559,D13.
   **Flag:** lead's .030747/.296847 pairs K* R2 with different-orbit Rphi-min;
   true n6 minima are separate points.
2. **LP vertex sampling: 0 vertices evaluated; BLOCKED by HiGHS run time.**
   w2 Gaussian objective time_limit25: status1 Time limit reached, nit2284,
   wall27.77s, no primal vertex. w1 02_lp_vertices (Gaussian/sparse1000,
   time_limit90) still running >2min at wrap, no output JSON/vertex.
   Full LP feasible but15625 equalities/11.4M nnz; no vertex R2/Rphi values.
3. **Local/coset mixtures (w4):** exact arbitrary-P6 evaluator validated on
   baselines. Single-coset scans 336 tests each for orbit5_R2min,Rphi_min,K*:
   best at delta0 for both R2/Rphi (no improvement). Random q56 each for
   orbit5/Rphi_min: baseline best. Distinct-K mixture script still running/no
   output at wrap; no new values claimed. No R2/Rphi≤0; no drop below n6 minima.
4. **w3 theory:** P6 rank15625,N117649,kernel102024,sum implied; generic vertex
   support≤15625; crystals support2401 degenerate. **All n6 crystals are
   vertices of full P6** (Fourier injectivity proof + K+P6=F7^6 checked all7
   orbits/cosets2401,hitting0). Random objective generic c a.s. returns
   support15625 vertex not crystal; crystal normal cone cut by115248
   inequalities narrow; mixtures can dip only in principle (Phase37/38 n9
   humps); KKT edge ratio test; no all-n proof.
5. **w5 audit:** early pass:false predates outputs; re-audit requested; at wrap
   no confirmed final pass (check w5 outputs). No LP vertices to audit; w1
   setup valid; w2/w3 docs present; w4 fallback; w1/w4 long runs pending.

## REMAINING BLOCKERS

### B1. No LP vertices returned
HiGHS full P6 LP too heavy/time-limited; w2 status1 time limit27.77s; w1
>2min at wrap. No random-objective vertex R2/Rphi; no targeted/structured
LP vertices; no vertex mixtures. This is computational blocker, not negative
mathematical result. Need better LP method (exploit tensor/product structure,
simplex warm start/decomposition, longer runtime, dual/primal reduced costs)
to sample vertices.

### B2. No drop/counterexample from local scans
Only w4 single-coset/random-q scans completed (all baseline best). Distinct-K
arbitrary-P6 mixtures pending/no output; local/random mixtures across vertices
not evaluated. No R2 below .021955432225 or Rphi below .296847404346; no≤0.

### B3. Audit/numeric
w5 final pending; w1/w4 runs unfinished; numeric float64 only; no exact/
interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **P6 matrix verified (15625×117649,rank15625,11.39M nnz) and all known
> crystals feasible/vertices; but NO LP vertex returned under HiGHS time
> limits (w2 status1 27.77s; w1 >2min pending)—0 vertices evaluated. Local
> single-coset/random-q P6 scans (w4 336×3+56×2) all best at baseline; no
> distinct-K mixture output at wrap. No drop below n6 R2 .021955432225/Rphi
> .296847404346 and no≤0; w5 final pending; numeric only; no all-n proof; no
> finite-only Θ.**

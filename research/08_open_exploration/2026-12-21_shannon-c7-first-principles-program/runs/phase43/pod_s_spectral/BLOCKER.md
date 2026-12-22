# Pod S — Phase 43 BLOCKER (task-198, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: construct P5 face vertices via structured/greedy
supports or LP, local search/mixtures; evaluate R2/Rphi; seek lower/counterexample.

## VERIFIED RESULTS (w5 semi-audit final pass:true,audit_complete:true)

1. **Explicit P5 vertices (w1,w3,w5):** A5=B5^⊗5 shape3125×16807,nnz759375,
   rank3125,N16807,kernel13682,RHS θ^-5=.0024879170669000715. Product-vertex
   theorem: tensor product of P_{n_i} vertices is P_{sum n_i} vertex:
   support∏|S_i|,W|_S=⊗W_{n_i}|_{S_i} injective by Kronecker rank multiplication.
   **H×p2 (n3 hitting-line uniform support49 ⊗ n2 minimizer p2 support21):**
   support**1029≤3125**,p≥0,sum1,face residual1.084e−17; dense SVD A5[:,S]
   (3125×1029) rank1029,min singular.012681327609,max9.149901835 ⇒ columns
   independent,extend to full basis ⇒ vertex. **R2=.392719957156914,
   Rphi=.584176013899459,RJ=.315947742545,Rfull=.342165886701,Ea=1.15231617465,
   target=.678555905266,Cfull=.360334759551.** p2×H same.
   Other explicit product vertices higher: H×p1² support1225 .609177263504/
   .808404527346; p4line×p1 support1715 1.048813648081/1.220380486231;
   p1³×p2 support2625 1.103357824691/1.415556147535; p1⁵ support3125
   1.319815131038/1.639784660982; H×uniform2 support2401 line 1.488450032659/
   1.632356445116. **H×p2 remains lowest valid tested P5 R2/Rphi.**
   **INVALID candidate flagged/excluded:** w1 basis product_vertex (3125-column
   extension of product support) raw spsolve x_min−15.29375,x_max13.28973,
   extra_abs_max15.29375; clipping gave face residual.0137366,support934,
   maxrowres41.99; its R2 .073664/Rphi.160790 is NOT a P5 point, not counted;
   w1 flagged valid_p5:false,renamed INVALID_basis_product_vertex_negative.npy.
   Line basis singular. w1 docs/summary present.
2. **w4 local search/mixtures:** all2801 projective lines,1360 hitting, all
   dim1 crystals evaluated. Reference line(1,2,3,0,0) R2 1.4884500326586,
   Rphi1.6323564451157. **New line minima below reference:** best R2 line
   **[0,1,3,2,2]**: R2 **1.286922578023822**,Rphi1.501033679799839,RJ
   1.235223732406792,Rfull1.406787399908458,D33; best Rphi line
   **[1,3,2,2,2]**: Rphi **1.486162931279099**,R2 1.306001904161253,RJ
   1.244529935736518,Rfull1.451641301182553,D33. Both far above H×p2.
   Kernel-direction/coset-simplex local search for reference,bestR2,bestRphi:
   142 tests each (6cosets×7ε+100 random Dirichlet q over7 cosets)=**426 tests**;
   all strictly increased R2/Rphi; δ0 baseline best along every tested direction.
   Distinct-line pairs3×5t=15 arbitrary-P5 evaluations (support4459): all humps
   worse than endpoints; best pair t=.1 R2 1.533828476836,Rphi1.774618626074.
   No negative/no drop below product. w4 docs present.
3. **w2 P5 LP:** early highspy attempts kModelEmpty due model-building bug (not
   real solves). Final repaired default dual presolve on,time_limit45:
   **HighsModelStatus.kTimeLimit**,51.2s,nit_simplex3580,nit_ipm0,successfalse,
   A_resid4.23,sum8727.99,minp0,maxp102.16,support1172; **no vertex,vertices=[]**.
   0 P5 LP vertices. w2 docs present; no improvement.
4. **w1 basis/simplex:** invalid negative candidate above; no feasible new
   LP/simplex vertex. Products valid. w1 docs present.
5. **w3 methods/theory:** P5 vertex criterion support≤3125,W_S injective,x≥0;
   generic support3125; crystals nonvertices (Phase42). Product theorem;
   methods face-restricted LP on H (rank≤2065,2401 vars), greedy simplex from
   uniform H+kernel disjoint cosets(dim336–1176),random support rarely positive,
   coset/tensor patterns,adjacent-vertex pivot ratio; mixtures may dip only in
   principle; no convexity theorem/no all-n proof. Docs present.
6. **w5 semi-audit final pass:true,audit_complete:true:** independently
   confirmed valid H×p2 vertex support1029/residual1.08e−17/rank1029 SVD min
   singular.01268,R2/Rphi; other products higher; explicitly excluded invalid
   basis candidate; audited w4 lines/local/pairs,w2 TimeLimit/no vertex,w3
   theory. Semi-audit only (no full independent matrix/vertex/mixture recompute).

## REMAINING BLOCKERS

### B1. No new P5 vertex below product; no LP vertex
H×p2 R2 .392719957157,Rphi.584176013899 remains lowest valid tested; line best
1.2869/1.4862 higher; mixtures/local around lines higher; kernel tests only3
lines; no valid LP vertex (w2 TimeLimit, w1 basis infeasible). No counterexample;
no R2/Rphi≤0.

### B2. Coverage/optimization gaps
Only one family of explicit vertices (tensor products p1^n1×p2×H); no random/
full-support3125 feasible P5 vertex besides p1⁵; no face-restricted LP on H;
no local search around H×p2 or other non-line vertices; no global P5 minima
proof; w5 semi-audit only.

### B3. Numeric
Float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim;
corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **Explicit P5 vertex H×p2 proved: support1029,rank1029 SVD min singular
> .01268,p≥0,face residual1e−17,R2 .392719957157,Rphi .584176013899 lowest
> valid tested. Other products higher; all1360 lines best R2 1.286922578/Rphi
> best1.486162931 still >>product; 426 kernel/coset tests baseline best;15 line
> pairs hump; w2 LP TimeLimit51.2s/no vertex; w1 basis candidate INFEASIBLE
> excluded. No drop/counterexample; w5 semi-audit pass true; numeric only; no
> all-n proof; no finite-only Θ.**

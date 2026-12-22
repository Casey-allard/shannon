# Pod S — POD_REPORT (Phase 43)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-198` |
| Phase | 43 — P5 vertex construction and local search/mixtures |
| Write scope | `runs/phase43/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-43 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No drop below the explicit P5 product vertex H×p2 (R2 .392719957157, Rphi .584176013899) and no counterexample.** Positive progress: w3 proved product-vertex theorem and explicit P5 vertices were constructed/certified; w4 evaluated all1,360 hitting-line crystals and found new line minima lower than reference line (best R2 **1.286922578024** at line [0,1,3,2,2]; best Rphi **1.486162931279** at line [1,3,2,2,2]) but still far above product H×p2. w1/w2 obtained **no new feasible P5 LP vertex**: w2 corrected highspy LP still status **kTimeLimit** (dual presolve on45s:51.2s,nit3580,returned p Ares4.232,sum8727.99,max102.16 incomplete—not feasible/vertex; IPM presolve on45s:45.26s,IPM nit7,incomplete Ares2.64e−6,sum1.009796,all positive not basic); earlier kModelEmpty bug flagged not real solves. w1 basis product_vertex **INFEASIBLE** x_min−15.29,face residual.0137—its low R2 .073664/Rphi.160790 INVALID and excluded; vector renamed INVALID_basis_product_vertex_negative.npy. w4 kernel/coset426 tests all strictly increased;15 distinct-line pair mixtures humps worse endpoints. H×p2 remains lowest valid tested. All float64; no exact cert; no all-n proof.

## Explicit P5 product vertices (w1,w3,w5)
P5 A5=B5^{⊗5} shape3125×16807,nnz759375,rank3125,N16807,kernel13682,RHS θ^-5=.0024879170669. Product theorem: tensor of vertices is vertex (support∏,W_S=⊗W injective; component ranks p1 5/5,p2 21/21,H 49/49 verified).
- **H×p2 (and p2×H): support1029,p≥0,sum1,face residual1.084e−17; dense SVD A5[:,S] rank1029,min singular.012681327609,max9.149901835 ⇒ columns independent, extend to basis ⇒ vertex. Ea1.15231617465,target.678555905266,Cfull.360334759551,RJ.315947742545,R2=.392719957156914,Rphi=.584176013899459,Rfull=.342165886701.** Lowest valid tested.
- H×p1²/p1×H×p1 support1225,R2 .609177263504,Rphi .808404527346,RJ .491251017889; p4line×p1 support1715,R2 1.048813648081,Rphi1.220380486231,RJ.989850525274; p1³×p2 support2625,R2 1.103357824691,Rphi1.415556147535,RJ.849696241657,Rfull.875914385813; p1⁵ support3125,R2 1.319815131038,Rphi1.639784660982,RJ.849696241657? w3 gives R2/Rphi; H×uniform2 support2401 line baseline R2 1.4884500326586,Rphi1.6323564451157,RJ=Rfull1.4884500326586. All higher than H×p2.

## w4 all hitting-line crystals + local/mixture search (docs present)
2801 projective F7^5 lines;1360 hitting; all dim1 line crystals evaluated. Reference (1,2,3,0,0) D27 R2 1.488450032658552,Rphi1.632356445115540. **New line minima:** best R2 line [0,1,3,2,2],D33: **R2 1.286922578023822,Rphi1.501033679799839,RJ1.235223732406792,Rfull1.406787399908458**,E2.315848214160,target1.363716413939,Cfull.062630442708; best Rphi line [1,3,2,2,2],D33: **Rphi1.486162931279099,R2 1.306001904161253,RJ1.244529935736518,Rfull1.451641301182553**,E2.421208183428,target1.425758959985,Cfull.056280888419. Still >>product.
Kernel-direction/coset-simplex local search for ref,bestR2,bestRphi lines:142 tests each (6cosets×7ε+100 random Dirichlet q over7 cosets)=**426 tests**; all strictly increased R2/Rphi,δ0 baseline best every tested direction. Distinct-line pairs3×5t=15 arbitrary-P5 evals (support4459): all humps worse endpoints; best pair [0,1,3,2,2],[1,3,2,2,2] t=.1 R2 1.533828476836,Rphi1.774618626074,RJ1.485207066270,Rfull1.572823620917. No negative/no product drop.

## w1/w2 LP/basis attempts
- w2 highspy corrected: A5 builds correctly after CSR/kColwise bug fixed (AC=A.tocsc). Dual presolve on t45 →kTimeLimit51.2s,nit3580,incomplete p Ares4.232,sum8727.99,support1172,max102.16 not feasible/not vertex. IPM presolve on t45 →kTimeLimit45.26s,IPM7,Ares2.64e−6,sum1.009796,all16807 positive max.000148 not basic. Third dual presolve-off running killed. **0 vertices,0 mixtures.** Docs present.
- w1 basis: product support1029 extended to basis3125 spsolve residual7e−16 but x_min−15.29375,x_max13.28973,face residual.0137366 → negative/infeasible; clipping destroys A p=b (maxrowres41.99,support934); low R2 .073664/Rphi.160790 INVALID, not counted. Line basis singular. No feasible new simplex/LP vertex. Valid product results only. Docs/summary present.

## w3 theory/audit/open
w3: vertex criterion; product theorem; methods face-restricted LP on H (2401 vars,rank≤2065), greedy simplex from uniform H+kernel directions (disjoint cosets dim336–1176), random support rarely positive, coset/tensor patterns, adjacent-vertex pivot ratio; mixtures may dip only in principle; no convexity theorem/all-n. docs present.
w5 semi-audit final **pass:true,audit_complete:true**: confirmed H×p2 valid vertex support1029/residual/rank1029 SVD min singular.01268,R2/Rphi; other products higher; explicitly excluded invalid basis candidate; audited w4 lines/local/pairs,w2 TimeLimit/no vertex,w3. Semi-audit only.
Open: no new feasible P5 LP vertex beyond explicit tensor products; H×p2 lowest valid .392719957157/.584176013899; kernel/local only around3 lines; no local search around H×p2/other vertices; no full P5 minima proof; float64 only; no exact/interval cert; no all-n proof; no R2/Rphi≤0; no drop below product; no finite-only Θ claim; corridor unchanged.

Files: PHASE43_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_P5_vertex_construct/,
w2_P5_LP/, w3_P5_vertex_methods/, w4_P5_local_search/, w5_phase43_audit/.

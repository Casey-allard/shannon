# Pod S — Phase 43 LEDGER (task-198, tree-6be26c8968d658d3)

| # | Item | Status | Evidence |
| --- | --- | --- | --- |
| BB1 | P5 setup | VERIFIED | A5 3125×16807,nnz759375,rank3125,N16807,kernel13682,RHS θ^-5.0024879170669. |
| BB2 | H×p2 explicit P5 vertex | VERIFIED (w1,w3,w5) | support1029,p≥0,sum1,face residual1.084e−17,SVD rank1029,min singular.012681327609,max9.149901835⇒vertex; R2 .392719957156914,Rphi.584176013899459,RJ.315947742545,Rfull.342165886701,Ea1.15231617465,target.678555905266,Cfull.360334759551. Lowest valid tested. |
| BB3 | Other product vertices | NUMERIC | p2×H same; H×p1² support1225 .609177263504/.808404527346; p4line×p1 support1715 1.048813648081/1.220380486231; p1³×p2 support2625 1.103357824691/1.415556147535; p1⁵ support3125 1.319815131038/1.639784660982; H×uniform2 support2401 line1.488450032659/1.632356445116. All higher than H×p2. |
| BB4 | INVALID basis candidate | EXCLUDED | w1 raw spsolve x_min−15.29375,x_max13.28973,face residual.0137366,support934,maxrowres41.99; low R2 .073664/Rphi.160790 NOT P5; flagged valid_p5:false,renamed INVALID_basis_product_vertex_negative.npy; not counted. |
| BB5 | w4 all hitting lines | NUMERIC complete | 1360 hitting lines of2801 evaluated; reference(1,2,3,0,0)1.4884500326586/1.6323564451157; best R2 line[0,1,3,2,2] R2 1.286922578023822,Rphi1.501033679799839,RJ1.235223732406792,Rfull1.406787399908458,D33; best Rphi line[1,3,2,2,2] Rphi1.486162931279099,R2 1.306001904161253,RJ1.244529935736518,Rfull1.451641301182553,D33. Still>>product. |
| BB6 | w4 kernel/coset & pairs | NUMERIC | 426 kernel/coset tests (142 each ref,bestR2,bestRphi lines): all strictly increased,δ0 baseline best. 15 distinct-line pair mixtures (3pairs×5t,support4459): all humps worse endpoints; best t=.1 R2 1.533828476836,Rphi1.774618626074. docs present. |
| BB7 | w1/w2 P5 LP vertex | NONE | w2 highspy early kModelEmpty bug; final real status kTimeLimit51.2s,nit_simplex3580,nit_ipm0,Ares4.23,sum8727.99,minp0,maxp102.16,support1172;vertices[]. w1 basis negative invalid/line singular; no feasible new LP vertex. w2 docs present. |
| BB8 | w3 methods/theory | VERIFIED | vertex criterion support≤3125,W_S injective,x≥0; product theorem; face LP on H(2401vars,rank≤2065),greedy simplex+kernel directions,random support rarely positive,coset/tensor patterns,adjacent pivot; mixtures may dip in principle; no convexity/no all-n. docs present. |
| BB9 | w5 semi-audit | SEMI-AUDIT pass:true | pass:true,audit_complete:true; confirmed H×p2 valid vertex/rank/SVD,other products higher,excluded invalid basis,w4 lines/local/pairs,w2 TimeLimit/no vertex,w3; no full independent recompute. |
| BB10 | Open | OPEN | No new feasible P5 LP vertex below product; H×p2 remains lowest .392719957157/.584176013899; no R2/Rphi≤0; coverage only tensor products/lines/local3 lines; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ; corridor unchanged. |

## One-line outcome
Explicit P5 vertex H×p2 proved/certified support1029 R2 .392719957157/Rphi .584176013899 lowest valid tested; all1360 lines best R2 1.286922578/Rphi1.486162931 higher;426 kernel/coset tests baseline best;15 line pairs hump;w2 LP TimeLimit51.2s/no vertex;w1 invalid basis excluded. No drop/counterexample; w5 semi-audit pass true; numeric only; no all-n proof; no finite-only Θ.

# c7-v-w4 — Phase-43 audit: CRITICAL Phase-42 correction — w4 P4 below-n9 Rφ .412254 INVALID (D1 missing u1); corrected sample0 R2 .988736496178, Rφ 1.185802176709, R_J .845944037937; prior E42-01 withdrawn. P5 setup/known/product valid; NO random P5 LP vertex; invalid basis product_vertex artifact; P5 lines/cosets/pairs negative; no drop/≤0/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-199`
Window 2026-12-21 20:59–21:03 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 6 candidates (`E43-01..03`, `S43-01..02`, `ALL43-01`) |
| [submission.md](submission.md) | full phase-43 audit report |
| `scripts/audit_p4_corrected.py` | corrected D1=u1*Amat recomputation of saved P4 sample0 |
| `outputs/audit_p4_corrected.out` | independent corrected receipt |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase43; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root absent cutoff; Pod S root absent; w5 Pod S early pass=false pending.

**CRITICAL Phase42 correction/retraction:** w4 P4 evaluator used `D1=Amat` missing u1; correct `D1=u1*Amat`. My independent recomputation of saved sample0 p gives E `1.6380701539588303`, m `.008254080867570464`, target `.9645982592806325`, E_neg `1.953334755458781`, E_phi `2.150400435989231`, **R2 `.9887364961781485`, Rφ `1.1858021767085982`, R_J `.8459440379366773`**. **Phase42 w4 invalid values R2 `.215188752169`, Rφ `.412254432700`, R_J `.072396293928` are RETRACTED.** Claimed Rφ `.412254<n9 .429682791149` is FALSE; corrected `1.1858` is ABOVE n9/n6 `.296847`/n3 H `.152491`; corrected R2 `.988736` also ABOVE n9/n6/n3 H; no R2/Rφ drop/≤0; **my prior E42-01 invalid/withdrawn.**

**P5 setup/known/product valid:** A=R^{⊗5} shape3125×16807,nnz759,375,rank3125,affine dim13682, b=θ^{−5}=`.0024879170669000715`; uniform residual `2.602e−18`. Known line `[1,2,3,0,0]` support2401, **R2 `1.488450032658642`, Rφ `1.6323564451156616`, R_J `1.4884500326584769`, Rfull `1.4884500326585808`, D27**. Product H×p2 support1029, maxrowres `4.2188e−15`, **R2 `.39271995715691377`, Rφ `.584176013899459`, R_J `.31594774254544866`, Rfull `.3421658867014634`**, Ea `1.1523161746497765`, target `.6785559052655981`, Cfull `.3603347595513356` = **n5 product minima**. p1^5 support3125 **R2 `1.31981513`, Rφ `1.63978466`, R_J `1.024999515`, Rfull `1.024999515`**.

**NO random P5 LP vertex:** Pod E w4 `highs-ipm` time_limit28 status1 primal feasible28.19s no x; `highs-ds` status1 primal infeasible35.26s no x. Pod S w2 highspy initial `kModelEmpty` API bug; updated `default_dual_t60` `kTimeLimit`51.2s,nit3580,Aresid `4.232`,sum `8727.993`,maxp `102.159`,support1172,vertices[]; no feasible vertex. **Pod S w1 `product_vertex` INVALID infeasible artifact:** x_min `−15.29375`,extra_abs `15.29375`,face_residual `.0137366`,maxrowres `41.987`,support934; its R2 `.073664`/Rφ `.160790` MUST NOT be used as drop; valid product separately `.392719957/.584176014`.

**P5 lines/cosets/pairs negative:** 1360 lines all R2 `1.4884500326585515`/Rφ `1.6323564451155395`/R_J `1.488450032658552`/Rfull `1.4884500326585515`,D27; best_R2 line `[0,1,3,2,2]` D33 **R2 `1.2869225780238218`, Rφ `1.5010336797998387`**,R_J `1.2352237324067916`,Rfull `1.406787399908458`; best_Rφ line `[1,3,2,2,2]` D33 **Rφ `1.4861629312790992`, R2 `1.3060019041612534`**,R_J `1.2445299357365183`,Rfull `1.4516413011825533`; h3_line cosets tested142 baseline; line pairs bestR2/bestRφ [[0,1,3,2,2],[1,3,2,2,2]] t.1,support4459,R2 `1.5338284768359765`,Rφ `1.7746186260741699`; above lines/product minima; no drop/≤0.

No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.

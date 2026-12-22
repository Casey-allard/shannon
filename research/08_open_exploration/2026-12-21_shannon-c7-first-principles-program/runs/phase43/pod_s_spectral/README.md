# Pod S — Phase 43 (`c7-pod-s`, task-198, tree-6be26c8968d658d3)

Focus: construct P5 face vertices (structured/greedy supports or LP), local
search/mixtures; R2/Rphi; seek lower/counterexample. No finite-only Θ claim.

**FINAL: no drop below explicit P5 product vertex H×p2 R2 .392719957157/Rphi
.584176013899 and no counterexample.** w3/w1/w5: **H×p2 is a certified P5
vertex** (support1029,p≥0,sum1,face residual1.08e−17,SVD A5[:,S] rank1029,min
singular.0126813) with R2 .392719957157,Rphi .584176013899,RJ .315947742545,
Rfull .342165886701; other explicit products higher (p1⁵ support3125 R2
1.319815131,Rphi1.639784661 etc). w4 all1360 hitting lines: new line minima
best R2 line[0,1,3,2,2] R2 1.286922578024,Rphi1.501033679800; best Rphi
line[1,3,2,2,2] Rphi1.486162931279,R2 1.306001904161; still >>product.
Kernel/coset local426 tests all baseline best;15 line-pair mixtures hump.
**w1 basis product_vertex INFEASIBLE (x_min−15.29,face residual.0137) — its low
R2 .073664 is INVALID/excluded; vector renamed INVALID_...npy.** w2 highspy
corrected LP dual/IPM time_limit45 both kTimeLimit (51.2s/45.26s),no vertex;
earlier kModelEmpty bug flagged. **No new feasible P5 LP vertex; 0 vertices.**
H×p2 remains lowest valid tested; no R2/Rphi≤0; w5 semi-audit final pass:true,
audit_complete:true. Numeric float64 only; no exact cert; no all-n proof;
corridor unchanged.

Read: PHASE43_RESULTS.md -> BLOCKER.md -> LEDGER.md -> ROSTER.json,
POD_REPORT.md/json -> w1_P5_vertex_construct/, w2_P5_LP/, w3_P5_vertex_methods/,
w4_P5_local_search/, w5_phase43_audit/.

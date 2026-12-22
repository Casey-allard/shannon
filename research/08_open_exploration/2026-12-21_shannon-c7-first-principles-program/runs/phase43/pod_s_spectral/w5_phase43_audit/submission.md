# w5_phase43_audit — Phase 43 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-198** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded.

## Findings
- **Valid lowest P5 point H×p2:** support1029,face residual~1e−17; **R2=.392719957157,Rφ=.584176013899,RJ=.315947742545,Rfull=.342165886701**. p1^5 support3125 R2=1.319815131038,Rφ1.639784660982; p1×H×p1 support1225 .609177263504/.808404527346; p1³×p2 support2625 1.103357824691/1.415556147535. All above product; positive.
- **w1 invalid low point excluded:** 01 product_vertex INFEASIBLE x_min−15.29,face residual.0137; low R2 .07366 invalid, not a counterexample.
- **w4:** all1360 hitting lines; best R2=1.286922578024 line[0,1,3,2,2] (Rφ1.501033679800,D33); best Rφ=1.486162931279 line[1,3,2,2,2] (R2 1.306001904161,D33); kernel/coset426 tests baseline best;15 line pairs humps best1.533828/Rφ1.774619 above endpoints. No drop/lower.
- **w2:** no valid P5 vertex: highspy TimeLimit51.2s,nit3580; earlier kModelEmpty; timeout not proof.
- Known Phase42 line baseline R2=1.488450032658642/Rφ1.632356445116 higher than product.
- Semi-audit from worker summaries/messages; no full independent recompute. No drop below product or R2/Rφ≤0; no finite-only Θ claim.

# w5_phase43_audit — Phase 43 P5 vertices/support SEMI-AUDIT (final)

**Worker:** `c7-s-w5` · **task-198** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase43/pod_s_spectral/w5_phase43_audit/`.
**Status:** semi-audit final; **pass:true, audit_complete:true**; early audit superseded.

## Findings
- P5 setup expected A5 3125×16807,rank3125,nnz759375,RHS θ⁻⁵=.0024879170669000715.
- **Valid product/structured crystals:** H×p2 support1029, valid face residual~1e−17, **R2=.392719957157,Rφ=.584176013899,RJ=.315947742545,Rfull=.342165886701** (lowest valid R2/Rφ). p1^5 support3125 R2=1.319815131038,Rφ=1.639784660982; p1×H×p1 support1225 .609177263504/.808404527346; p1³×p2 support2625 1.103357824691/1.415556147535. All positive; none below product.
- **w1 invalid point excluded:** 01 basis product_vertex INFEASIBLE x_min−15.29,face residual.0137; its low R2 .07366 is invalid and not counted.
- **w4:** all1360 hitting lines; best R2 line[0,1,3,2,2] R2=1.286922578024,Rφ1.501033679800,D33; best Rφ line[1,3,2,2,2] Rφ1.486162931279,R2=1.306001904161,D33. kernel/coset426 tests baseline best; 15 line-pair mixtures humps best R2 1.533828476836/Rφ1.774618626074 above endpoints. All above product baseline.
- **w2:** no valid P5 LP vertex; highspy TimeLimit51.2s,nit3580; earlier kModelEmpty bug. Timeout not proof infeasible.
- **w3/theory:** product H×p2 valid theorem; no lower point; no all-n proof.
- Semi-audit caveat: values audited from worker summaries/messages, not full independent matrix/vertex/mixture recompute. No drop below .392719957157/.584176013899 or R2/Rφ≤0; no finite-only Θ claim.

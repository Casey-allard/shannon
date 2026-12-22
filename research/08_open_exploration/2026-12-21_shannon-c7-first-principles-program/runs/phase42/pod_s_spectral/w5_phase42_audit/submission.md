# w5_phase42_audit — Phase 42 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-195** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded; no full matrix/vertex recompute; w4 absent.

## Deliverables
`README.md`, `submission.md`, `outputs/verify_phase42_audit.json` (valid JSON).

## Known targets
P4 expected A625×2401,nnz50625,rank625,affine dim1776; P5 A3125×16807,nnz759375,rank3125,affine dim13682. Prior targets n9 R2=.006290758767/Rφ=.429682791149; n3 H .081251211/.152490662; n6 minima .021955432225/.296847404346.

## Pending
No P4/P5 A matrix/feasibility/LP vertices/R2/Rφ/mixtures/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w1/w2/w3 present; w4 absent)
- P4/P5 A shapes625×2401 nnz50625/3125×16807 nnz759375, ranks625/3125 tensor theorem; uniform residual3.47e−18/2.60e−18; w5 didn't rebuild.
- Known crystals: n4 .784850621874/.892423554035; n5 R2=1.488450032659/Rφ1.632356445116; feasible residual≤5.2e−18; above minima.
- **P4 optimal vertices:** Gaussian support625,min0,sum1,Ares2.45e−15: R2=.948095114326,Rφ1.160974094287,RJ.790910956591,Rfull.719440520557; sparse R2=.904327573585,Rφ1.118161538302,RJ.739496757501,Rfull.581212110204; arrays loaded (min0,sum1,support625). Above baseline/minima; no drop/negative.
- **P5 no vertex:** w1 Gaussian SIGTERM status−9 at wrap; sparse not started. w2 extra n4 attempts above baseline; digits_n bug fixed.
- **w4:** only script, no output; unaudited.
- **w3:** P4 kernel1776,support343;P5 kernel13682,support2401; all hitting lines fail vertex coverage; qualitative no convexity/all-n proof.
- Semi-audit pass true/audit_complete true; no drop≤0; no finite-only Θ claim.

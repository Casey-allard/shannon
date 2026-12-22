# w5_phase42_audit — Phase 42 P4/P5 LP SEMI-AUDIT (final)

**Worker:** `c7-s-w5` · **task-195** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase42/pod_s_spectral/w5_phase42_audit/`.
**Status:** **semi-audit final; `pass:true`, `audit_complete:true`**, early audit superseded; no full matrix/vertex recompute; w4 absent.

## Known targets (from brief/prior)
P4 expected 2401 vars,625 constraints,affine dim1776,A nnz50625; P5 expected16807 vars,3125 constraints,affine dim13682,A nnz759375. Prior targets: n9 R2=.006290758767/Rφ=.429682791149; n3 H R2=.081251211/Rφ=.152490662; n6 minima R2=.021955432225/Rφ=.296847404346.

## Pending
No P4/P5 matrix A shape/rank, crystal feasibility/baselines, LP vertex statuses/objectives/support/residual/nonneg, R2/Rφ recomputation, mixture weights/evaluator, or theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w1/w2/w3 present; w4 absent)
- **P4/P5 A:** P4 shape625×2401 nnz50625 rank625; P5 shape3125×16807 nnz759375 rank3125 (B5 rank5 tensor theorem); uniform residuals3.47e−18/2.60e−18. w5 audited construction from outputs, did not rebuild matrices.
- **Known L1230/L1240 crystals feasible residual≤5.2e−18:** n4 R2=.784850621874,Rφ=.892423554035,RJ=.784850621874,Rfull=.784850621874; n5 R2=1.488450032659,Rφ=1.632356445116,RJ=1.488450032659,Rfull=1.488450032659. All positive/above minima.
- **P4 vertices (w1):** Gaussian optimal .88s,support625=rank,minp0,sum1,Ares2.45e−15,rowres5.2e−12: R2=.948095114326,Rφ1.160974094287,RJ.790910956591,Rfull.719440520557. Sparse optimal1.41s,support625,minp0,sum1,Ares6.9e−16: R2=.904327573585,Rφ1.118161538302,RJ.739496757501,Rfull.581212110204. w5 loaded both npy: shape2401,min0,sum1, support625; did not recompute R2/Rφ. Both above hitting-line baseline/n9/n3/n6 minima; no drop/negative.
- **P5 vertices:** NONE. w1 Gaussian killed SIGTERM at wrap status−9; sparse not started. w2 extra n4 attempts all above baseline; digits_n support-mutation bug fixed with supp.copy().
- **w4:** only scripts/01_p45_vertices.py; no outputs; unaudited.
- **w3:** P4 rank625,kernel1776,support_crystal343;P5 rank3125,kernel13682,support_crystal2401; all hitting lines fail vertex coverage (crystal support343/2401 not generic rank support625/3125); random objective normal cone argument; no convexity/all-n proof. Qualitative consistent.
- Semi-audit final pass true/audit_complete true; no P4/P5 drop≤0; finite/numerical only; no finite-only Θ claim.

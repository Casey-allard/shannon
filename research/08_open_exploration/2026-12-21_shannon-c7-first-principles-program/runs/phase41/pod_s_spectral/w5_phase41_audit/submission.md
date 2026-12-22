# w5_phase41_audit — Phase 41 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-192** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded; zero LP vertices due timeouts.

## Deliverables
`README.md`, `submission.md`, outputs `phase41_baselines.json`, `verify_phase41_audit.json`.

## Known baselines
- n6 R2-min orbit R2=.02195543222542118, Rphi≈.327422050 (not .296847); n6 Rphi-min orbit Rphi=.2968474043464966 at a different orbit. Lead .030747107975/.296847404346 mixes K* R2 with other-orbit Rphi-min; flagged.
- K* D11: R2=.030747107974950616,Rphi=.328194578472768,RJ−.020398119960.
- Lead K D13: R2=.19025347302616802,Rphi=.32882005055928665,RJ−.02082257009973043.

## Pending
No P6 matrix A shape/rank, crystal A p=0 feasibility, LP vertices/status/objective/support/residual/nonneg or R2/Rphi recomputation candidates, mixtures, or theory outputs at audit time. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (all worker outputs present)
- **P6 A verified from w1/w2:** A=B5^{⊗6},B5=W0[:5,:] rank5; shape15625×117649,nnz11390625,rank5^6=15625 theorem; b=m1; uniform residual6.29e−18; known crystals feasible residual7.59e−19. w5 did not rebuild matrix.
- **Known baselines:** K* .030747107975/.328194578473; R2min orbit5 .021955432225/.327422050195; leadK .190253473026/.328820050559; Rphimin orbit1 rows[[0,3],[0,1],[0,2],[1,0],[2,0],[3,1]] .171954789950/.296847404341. Lead .030747/.296847 mixes different orbit minima; flagged.
- **LP vertices:** w1 Gaussian/sparse attempts time limit status1 (97.9s/93.0s), no vertex; w2 attempt time limit25s status1/no vertex. Timeout infeasible not proof; zero vertices evaluated.
- **w4 local mixtures:**31 tested (30 pairs,1 triple),min pair R2 .294724269907,Rφ .618428656908, all positive above n6 minima; no R2<.0219554322 or Rφ<.296847404346 or≤0.
- **w3:** P6 affine dim102024/rank15625,generic vertex support15625 vs degenerate crystals2401; no convexity theorem/all-n proof. w3 known_values numeric table wrong (.312163109/.047651994) flagged; use w1/w4 values.
- Semi-audit pass true/audit_complete true; no finite-only Θ claim.

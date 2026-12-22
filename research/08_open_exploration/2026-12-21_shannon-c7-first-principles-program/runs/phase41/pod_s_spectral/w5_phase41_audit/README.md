# w5_phase41_audit — Phase 41 P6 LP-vertex SEMI-AUDIT (final)

**Worker:** `c7-s-w5` · **task-192** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase41/pod_s_spectral/w5_phase41_audit/`.
**Status:** **semi-audit final; `pass:true`, `audit_complete:true`**, early audit superseded; zero LP vertices due timeouts.

## Files
- `outputs/phase41_baselines.json`, `outputs/verify_phase41_audit.json` (valid JSON).

## Known baselines and clarification
- n6 **R2-min orbit:** R2=.02195543222542118; Rphi at this orbit≈.327422050 (Phase34 correction). **n6 Rphi-min orbit:** Rphi=.2968474043464966 at a different orbit; its R2 is not the R2-min.
- **Lead baseline .030747107975/.296847404346 mixes K* R2 with the different-orbit Rphi-min, not one crystal.** Flagged.
- K* D11: R2=.030747107974950616,Rphi=.328194578472768,RJ−.020398119960.
- Lead K D13: R2=.19025347302616802,Rphi=.32882005055928665,RJ−.02082257009973043.

## Pending
No P6 matrix A shape/rank, crystal A p=0 feasibility, LP vertices/status/objective/support/residual/nonneg or R2/Rphi recomputation candidates, mixtures, or theory outputs at audit time. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
- **P6 matrix A:** w1/w2 construct A=B5^{⊗6}, B5=W0[:5,:],W0 rank5; shape15625×117649,nnz11390625,rank(A)=5^6=15625 exact tensor theorem; b=m·1; uniform residual6.29e−18; crystals feasible residual7.59e−19. w5 audited construction/rank theorem from outputs; did not rebuild full matrix.
- **Known n6 baselines (w1/w4 agree):** K* D11 R2=.030747107975,Rφ=.328194578473; R2min orbit5 D11 R2=.021955432225,Rφ=.327422050195; leadK D13 R2=.190253473026,Rφ=.328820050559; Rphimin orbit1 rows [[0,3],[0,1],[0,2],[1,0],[2,0],[3,1]] D11 R2=.171954789950,Rφ=.296847404341. Lead .030747/.296847 mixes different orbit minima; flagged.
- **LP vertices:** w1 two HiGHS attempts Gaussian/sparse1000 hit time limit status1 97.9s/93.0s, no vertex returned; w2 one attempt time limit25s status1/no vertex. Timeout primal_status Infeasible is NOT proof; no LP vertices evaluated/available.
- **w4 local mixtures:** 31 tested (30 pairs+1 triple) among orbit5 R2min,K*,leadK,Rphimin; min pair R2=.294724269907,Rφ=.618428656908; all above n6 minima and positive; no drop/negative. Numerical JSON semi-audit; no full mixture re-eval.
- **w3 theory:** P6 rank15625,affine dim102024,generic vertex support15625,crystal support2401 degenerate; random objectives unlikely hit crystals; no convexity theorem/no all-n proof. **w3 known_values table error flagged:** claims R2min Rφ=.312163109 (actual .327422050195) and Rphimin R2=.047651994 (actual .171954789950); use w1/w4 values.
- Semi-audit final pass true/audit_complete true; no LP vertex claims; no finite-only Θ claim.

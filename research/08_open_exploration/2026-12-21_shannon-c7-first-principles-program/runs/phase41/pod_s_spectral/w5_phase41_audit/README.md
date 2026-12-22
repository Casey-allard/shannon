# w5_phase41_audit — Phase 41 P6 LP-vertex audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-192** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase41/pod_s_spectral/w5_phase41_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known n6 baselines recorded/clarified; no Phase41 worker outputs at audit time.

## Files
- `outputs/phase41_baselines.json`, `outputs/verify_phase41_audit.json` (valid JSON).

## Known baselines and clarification
- n6 **R2-min orbit:** R2=.02195543222542118; Rphi at this orbit≈.327422050 (Phase34 correction). **n6 Rphi-min orbit:** Rphi=.2968474043464966 at a different orbit; its R2 is not the R2-min.
- **Lead baseline .030747107975/.296847404346 mixes K* R2 with the different-orbit Rphi-min, not one crystal.** Flagged.
- K* D11: R2=.030747107974950616,Rphi=.328194578472768,RJ−.020398119960.
- Lead K D13: R2=.19025347302616802,Rphi=.32882005055928665,RJ−.02082257009973043.

## Pending
No P6 matrix A shape/rank, crystal A p=0 feasibility, LP vertices/status/objective/support/residual/nonneg or R2/Rphi recomputation candidates, mixtures, or theory outputs at audit time. Pass false pending outputs; no finite-only Θ claim.

# c7-pod-a (lead) — Phase 12

**Task:** shared task-107 (`solve-p12-a`), tree-6be26c8968d658d3.
**Scope:** wildcard Gibbs variational dual with local potentials for u1
entropy floor; rational interval B&B for n=2 global certification.

## Lead contributions
- Read `WILDCARD_IDEAS_2026-12-21.md`; analyzed and recorded the exact
  direction of the Gibbs variational dual:
  `D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f)≥H(p)` with equality f=−log p. Hence
  Gibbs/local potentials give upper bounds on min entropy; only
  `U_min(f)<ln49` would certify a counterexample; `U_min≥ln49` gives no
  lower certificate. The wildcard direction ("maximize... strict below")
  is misstated; w1 and w5 independently flag it.
- Integrated w1–w3,w5 results into `PHASE12_RESULTS.md`,
  `PHASE12_BLOCKER.md`, `PHASE12_LEDGER.md`, `ROSTER.json`,
  `POD_REPORT.md/json`.
- w4 delivered only `scripts/gibbs_local.py` at close (no README/submission/
  outputs); recorded honestly; w1/w5 independently cover the Gibbs result.

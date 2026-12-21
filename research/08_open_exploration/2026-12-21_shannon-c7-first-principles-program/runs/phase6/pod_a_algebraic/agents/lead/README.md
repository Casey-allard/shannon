# c7-pod-a (lead) — Phase 6

**Task:** shared task-81 (`solve-p6-a`), tree-6be26c8968d658d3.
**Scope:** G_p(C7) for 0<p<p*=0.12381820485; top-k singular-product conjecture.

## Lead contributions
- `scripts/topk_product_search_d2.py` → `outputs/topk_product_search_d2.json`:
  L-BFGS minimization of `log ∏_{i=1}^7 σ_i(M)` over general real d=2
  (56 params) and complex d=2 (112 params) fitting matrices of C7, 50+ starts
  each (identity, N7, random scales .1–3). Global minimum of top-7 product
  = **1.0 exactly at identity** (all singular values1); no product<1.
- Integration of w1–w5 results into `PHASE6_RESULTS.md`,
  `PHASE6_BLOCKER.md`, `PHASE6_LEDGER.md`, `ROSTER.json`,
  `POD_REPORT.md/json`.

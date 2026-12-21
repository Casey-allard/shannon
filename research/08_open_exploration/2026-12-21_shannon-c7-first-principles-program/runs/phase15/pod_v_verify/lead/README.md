# c7-pod-v — Pod V lead (Phase 15)

Same 6 roster; shared task-116; tree-6be26c8968d658d3. Write scope `runs/phase15/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p15.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p15.json` PASS, `check_msquad47_p15.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p15.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P15-CAL-01, P15-STATE, P15-RESULT-SUPPORT, P15-RESULT-RPHI, P15-W1-REPRO, P15-CORR-REGISTER).

Verdict: NO complete proof. Support-size bound H(Y|X)≥E[L(a)] REFUTED in direction (synthetic + exact global H×H n6 counterexample; Sgap empirical only); root Pod E corrected/retracted. R_phi/R2 valid carried bounds positive tested but unproved uniformly; no uniform Λ; no Rφ counterexample; no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE15_VERIFICATION.md`.

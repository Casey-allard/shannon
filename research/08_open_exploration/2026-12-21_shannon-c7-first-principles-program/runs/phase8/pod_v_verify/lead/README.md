# c7-pod-v — Pod V lead (Phase 8)

Same 6 roster; shared task-91; tree-6be26c8968d658d3. Write scope `runs/phase8/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p8.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p8.json` PASS, `check_msquad47_p8.json` exact L3 refutation; weighted_c5 audit carried.
- `scripts/build_ledger.py` and `scripts/build_report_p8.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P8-CAL-01, P8-STATE, P8-RESULT-ENTROPY, P8-RESULT-ALPHA, P8-W1-REPRO, P8-CORR-REGISTER).

Verdict: NO complete proof; entropy-gap floors unproved/no counterexample; alpha(Q_H²) open {21,22}; no unconditional Θ bound; corridor unchanged. See `../PHASE8_VERIFICATION.md`.

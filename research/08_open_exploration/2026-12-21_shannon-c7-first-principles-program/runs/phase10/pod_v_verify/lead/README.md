# c7-pod-v — Pod V lead (Phase 10)

Same 6 roster; shared task-99; tree-6be26c8968d658d3. Write scope `runs/phase10/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p10.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p10.json` PASS, `check_msquad47_p10.json` exact L3 refutation; weighted_c5 audit carried.
- `scripts/build_ledger.py` and `scripts/build_report_p10.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 5 lead-curated (P10-CAL-01, P10-STATE, P10-RESULT-ENTROPY, P10-W1-REPRO, P10-CORR-REGISTER).

Verdict: NO complete proof of Theta(C7); no entropy-gap/weak-TRMI/PZ proof or certified-global counterexample; envelope derivative identity refuted; PZ valid but unproved; alpha(Q_H²)=21 carried finite only; theta-tightness open; corridor unchanged. See `../PHASE10_VERIFICATION.md`.

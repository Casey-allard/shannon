# c7-pod-v — Pod V lead (Phase 9)

Same 6 roster; shared task-95; tree-6be26c8968d658d3. Write scope `runs/phase9/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p9.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p9.json` PASS, `check_msquad47_p9.json` exact L3 refutation; weighted_c5 audit carried.
- `scripts/build_ledger.py` and `scripts/build_report_p9.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P9-CAL-01, P9-STATE, P9-RESULT-HIST, P9-RESULT-ENTROPY, P9-W1-REPRO, P9-CORR-REGISTER).

Verdict: NO complete proof; all nonbinary Q_H histogram patterns excluded (only binary a=0 open), α still `[21,22]`; entropy floors/positive linear gap unproved with no certified-global counterexample; PZ valid but unproved; corridor unchanged. See `../PHASE9_VERIFICATION.md`.

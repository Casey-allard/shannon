# c7-pod-v — Pod V lead (Phase 1)

Same 6-member roster; shared task-57; tree-6be26c8968d658d3. Write scope `runs/phase1/pod_v_verify/`.
- `scripts/pod_v_harness.py`, `check_pod_l_constants.py`, `check_msquad47.py`: exact phase-0 harnesses re-run in Phase-1 scope; receipts `outputs/*_p1.json` (ALL_EXACT_SELFTESTS_PASSED / PASS / exact L3 refutation).
- `outputs/weighted_c5_reduction_audit.md/json`: PV-CORR-WC5-01 carried from Phase 0 (weighted-C5 -> C7 implication reversed; not a proof route).
- `scripts/archive_fts.py`: read-only prior-art FTS.
- `scripts/build_ledger.py`: assembles `../CLAIM_LEDGER.json/md` from `CLAIM_ENTRIES.json` (15 lead-curated entries) + worker submissions.
- `scripts/build_report_p1.py`: generates `../POD_REPORT.json/md`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: curated Phase-1 entries (anchors, carry-over statuses, Pod S/T/L/E/A result syntheses, w1 reproduction, corrections register P1-CORR-REGISTER).

Verdict: NO complete proof exists in Phase-1 materials; corridor unchanged; 0 solution claims among 80 ledger entries.
See `../PHASE1_VERIFICATION.md`, `../CLAIM_LEDGER.md`, `../POD_REPORT.md`.

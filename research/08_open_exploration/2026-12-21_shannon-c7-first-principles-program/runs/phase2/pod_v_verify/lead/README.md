# c7-pod-v — Pod V lead (Phase 2)

Same 6-member roster; shared task-63; tree-6be26c8968d658d3. Write scope `runs/phase2/pod_v_verify/`.
- `scripts/pod_v_harness.py`, `check_pod_l_constants.py`, `check_msquad47.py`: exact harnesses re-run in Phase-2 scope; receipts `outputs/*_p2.json`.
- `outputs/weighted_c5_reduction_audit.md/json`: PV-CORR-WC5-01 carried from phase0.
- `scripts/build_ledger.py`: assembles `../CLAIM_LEDGER.json/md` from `CLAIM_ENTRIES.json` (13 lead-curated entries) + worker submissions.
- `scripts/build_report_p2.py`: generates `../POD_REPORT.json/md`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: curated Phase-2 entries (anchors, carry-over targets Q_H/sparse Q~/TRMI/closure/G_p, pod result syntheses, w1 reproduction, P2-CORR-REGISTER).

Verdict: NO complete proof exists in Phase-2 materials; corridor unchanged; 0 solution claims among 71 ledger entries.
See `../PHASE2_VERIFICATION.md`, `../CLAIM_LEDGER.md`, `../POD_REPORT.md`.

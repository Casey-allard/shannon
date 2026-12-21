# c7-pod-v — Pod V lead (Phase 3, focused Q_H audit)

Same 6-member roster; shared task-65; tree-6be26c8968d658d3. Write scope `runs/phase3/pod_v_verify/`.
- Exact harness scripts copied read-only; Phase-3 receipts `outputs/pod_v_harness_p3.json` (ALL_EXACT_SELFTESTS_PASSED), `check_pod_l_constants_p3.json` (PASS), `check_msquad47_p3.json` (exact L3 refutation); weighted_c5 audit carried.
- `scripts/build_ledger.py`, `scripts/build_report_p3.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: lead-curated Q_H consensus entry P3-RESULT-QH, w1 reproduction P3-W1-REPRO, P3-CORR-REGISTER, anchors.

Verdict: NO complete proof; `21 <= alpha(Q_H^2) <= 23` exact open; theta(Q_H)=theta(C7)^3/7 exact; theta-tightness OPEN; corridor unchanged.

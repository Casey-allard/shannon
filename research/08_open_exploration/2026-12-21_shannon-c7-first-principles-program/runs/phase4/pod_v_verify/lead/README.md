# c7-pod-v — Pod V lead (Phase 4)

Same 6-member roster; shared task-71; tree-6be26c8968d658d3. Write scope `runs/phase4/pod_v_verify/`.
- Exact harness receipts `outputs/pod_v_harness_p4.json` (ALL_EXACT_SELFTESTS_PASSED), `check_pod_l_constants_p4.json` (PASS), `check_msquad47_p4.json` (exact L3 refutation); weighted_c5 audit carried.
- `scripts/build_ledger.py` (patched to accept list-valued worker verdicts) and `scripts/build_report_p4.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 9 lead-curated entries — anchors/targets P4-CAL-01, P4-QH, P4-GP plus P4-RESULT-QH, P4-RESULT-T, P4-RESULT-A (block-identity Schatten lemma PROVED), P4-RESULT-SE, P4-W1-REPRO, P4-CORR-REGISTER.

Verdict: NO complete proof; rigorous alpha(Q_H^2) in {21,22} open; four hard77 Q(T)>=4 seals; G_p(C7)>=theta for p>=0.6162986961; theta-tightness open; corridor unchanged. See `../PHASE4_VERIFICATION.md`.

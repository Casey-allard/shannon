# c7-pod-v — Pod V lead (Phase 17)

Same 6 roster; shared task-122; tree-6be26c8968d658d3. Write scope `runs/phase17/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p17.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p17.json` PASS, `check_msquad47_p17.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p17.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 7 lead-curated (P17-CAL-01, P17-STATE, P17-RESULT-RJ, P17-RESULT-RFULL, P17-RESULT-N6, P17-W1-REPRO, P17-CORR-REGISTER).

Verdict: NO complete proof. R_J valid Jensen intermediate positive all tested min+.0812512111 H u1 but no uniform/induction proof (per-coordinate drifts negative; prefix empirical only); R_full adjudicated VALID fourth lower bound via full-row Rényi-2+Jensen across x (root/w1/w3/w4 misclassification and arbitrary-joint sign error corrected; R_full not ordered vs R2/RJ/Rrep); n6 nonproduct H×H baseline .304981326/.162502422 best known, p_outer support16807 evaluated higher, all tested mixes above, generic Rphi +∞ barrier, R2 non-deterministic derivative open, samples only no global proof; no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE17_VERIFICATION.md`.

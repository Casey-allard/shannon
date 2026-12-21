# c7-pod-v — Pod V lead (Phase 18)

Same 6 roster; shared task-125; tree-6be26c8968d658d3. Write scope `runs/phase18/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p18.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p18.json` PASS, `check_msquad47_p18.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p18.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 5 lead-curated (P18-CAL-01, P18-STATE, P18-RESULT-SEARCH, P18-W1-REPRO, P18-CORR-REGISTER).

Verdict: NO complete proof. R_J/R_full valid lower bounds; direct search/optimization no R_J≤0/R_full≤0 and no feasible below-H point; H n3 u1 remains sampled min .0812512111, H×H doubles; SLSQP 5e−11 below-H infeasible slack not counterexample; n6 nonproduct outer/mixes above baseline; searches non-exhaustive no global/uniform proof/counterexample; R_full validity confirmed; w5 raw 4.439 witness invalid (normalized w2 example for non-ordering); no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE18_VERIFICATION.md`.

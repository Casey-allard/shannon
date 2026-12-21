# c7-pod-v — Pod V lead (Phase 16)

Same 6 roster; shared task-119; tree-6be26c8968d658d3. Write scope `runs/phase16/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p16.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p16.json` PASS, `check_msquad47_p16.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p16.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P16-CAL-01, P16-STATE, P16-RESULT-RREP, P16-RESULT-RPHIOPT, P16-W1-REPRO, P16-CORR-REGISTER).

Verdict: NO complete proof. R_rep/E[Z] identity refuted in general (p2 actual .6174995 vs cand .6129735; sign both ways); actual sequential R_rep positive all tested min+.0812512111 H u1 but unproved uniformly, no R_rep≤0 counterexample; R_phi/R2 optimization H sampled min/local only no global proof, raw interior Hessian not certificate; no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE16_VERIFICATION.md`.

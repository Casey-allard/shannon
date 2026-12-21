# c7-pod-v — Pod V lead (Phase 23)

Same 6 roster; shared task-139; tree-6be26c8968d658d3. Write scope `runs/phase23/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p23.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p23.json` PASS, `check_msquad47_p23.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p23.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`; corrections from `scripts/corr_p23.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P23-CAL-01, P23-STATE, P23-RESULT-P2RJB2, P23-RESULT-P2CERTQ, P23-W1-REPRO, P23-CORR-REGISTER).

Verdict: NO complete proof. Exact p2 in Q(u1) verified (RJ .23469653145681188,B2 .22611466941223177); p2 best sampled RJ/B2 only, no below-p2/negative; B1 positive all253 P2 rows min .17877708 but fails H/H×H unproved; Q baseline corrected w4 support23 vertex Q.159996678354<p2 .161684456312 but positive, Rfull.226431399>0, vertex RJ/B2 above p2; p2 not Q/Rfull min; n2 Handelman d3/d4 numerical sampled infeasible only (d4 rounded Farkas on stored float; d3 matrices absent); w2 SOS SDP unsolved no certificate, actual bug wrong target scaling (uniform valid P2 Wu=θ^-2; root invalid-subspace reason wrong); no exact/SOS/interval/global proof or counterexample; no Theta(C7) bound; corridor unchanged. See `../PHASE23_VERIFICATION.md`.

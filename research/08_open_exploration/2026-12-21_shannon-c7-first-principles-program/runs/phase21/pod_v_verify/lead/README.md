# c7-pod-v — Pod V lead (Phase 21)

Same 6 roster; shared task-133; tree-6be26c8968d658d3. Write scope `runs/phase21/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p21.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p21.json` PASS, `check_msquad47_p21.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p21.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`; corrections loaded from `scripts/corr_p21.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P21-CAL-01, P21-STATE, P21-RESULT-HANDELMAN, P21-RESULT-QSEARCH, P21-W1-REPRO, P21-CORR-REGISTER).

Verdict: NO complete proof. Full586 degree≤3 orbit-sum Handelman LP at C0* numerically infeasible on sampled P3; raw/rounded Farkas verified (q.y−.001223984,min Aᵀy+1.1844e−9), but float64 numerical only—error margins comparable, no exact rational/interval certification; NOT Q<0 counterexample/NOT Q≥0 proof; no SOS/PSD SDP/higher degree; restricted41 off-simplex and lead300 status4 invalid evidence; Q search no negative; no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE21_VERIFICATION.md`.

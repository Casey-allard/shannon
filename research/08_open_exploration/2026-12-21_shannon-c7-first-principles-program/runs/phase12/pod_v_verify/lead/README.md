# c7-pod-v — Pod V lead (Phase 12)

Same 6 roster; shared task-108; tree-6be26c8968d658d3. Write scope `runs/phase12/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p12.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p12.json` PASS, `check_msquad47_p12.json` exact L3 refutation; weighted_c5 audit carried.
- `scripts/build_ledger.py` and `scripts/build_report_p12.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 8 lead-curated (P12-CAL-01, P12-STATE, P12-RESULT-FOURIER, P12-RESULT-GIBBS, P12-RESULT-M4QUOT, P12-RESULT-N2BNB, P12-W1-REPRO, P12-CORR-REGISTER).

Verdict: NO complete proof of Theta(C7). Fourier-width lemma refuted every n≥1; Gibbs variational dual upper-bound wrong direction; m=4 SIX θ-tight not five, alpha intervals [14,17]/[15,17], α(Q_H²)≤299; n=2 B&B reported LB1/16 invalid true0, n2 global open; true collision/entropy floors open/unrefuted; alpha(Q_H²)=21 carried finite; corridor unchanged. See `../PHASE12_VERIFICATION.md`.

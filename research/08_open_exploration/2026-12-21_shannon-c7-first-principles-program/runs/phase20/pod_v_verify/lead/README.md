# c7-pod-v — Pod V lead (Phase 20)

Same 6 roster; shared task-131; tree-6be26c8968d658d3. Write scope `runs/phase20/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p20.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p20.json` PASS, `check_msquad47_p20.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p20.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`; corrections loaded from `scripts/corr_p20.json`.
- `CLAIM_ENTRIES.json`: 7 lead-curated (P20-CAL-01, P20-STATE, P20-RESULT-MIXTURE, P20-RESULT-BELLMAN, P20-RESULT-SOS, P20-W1-REPRO, P20-CORR-REGISTER).

Verdict: NO complete proof. Critical c_cap/mixture R_full `.11489899` spurious/retracted; correct mixture R_full `.403201620267`, per-n `.067200270>c_H`; H remains tightest tested; c_H stands. Bellman potentials finite-DAG equivalence only (harmonic W eigenvalue1, scaled equality, arbitrary super-solution equivalent target; all tested roots≤1 cH equal harmonic; no strict V/ρ proof/certificate; early LP sign bug fixed). SOS/Handelman NO actual certificate/LP/SDP/PSD/dual/gap; Q_C0* sampled positive; H first-order tangent LP +2.5146266578 only; 586 orbit variables unassembled/dense Gram not run/positivity multipliers missing; no Q<0 counterexample; no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE20_VERIFICATION.md`.

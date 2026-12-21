# c7-pod-v — Pod V lead (Phase 25)

Same 6 roster; shared task-145; tree-6be26c8968d658d3. Write scope `runs/phase25/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p25.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p25.json` PASS, `check_msquad47_p25.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p25.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`; corrections from `scripts/corr_p25.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P25-CAL-01, P25-STATE, P25-RESULT-SLICING, P25-RESULT-P2HIGH, P25-W1-REPRO, P25-CORR-REGISTER); all five submissions integrated.

Verdict: NO complete proof. Slice-face REFUTED at H/p2/nonproducts (H zero-gap line-uniform crystals, p2 all7 nonface two zero-gap; only products/uniform first face); no X-slice identity; naive slicing induction FALSE nonproducts; superadditivity only10 tested unproved; no amortized/all-n proof/counterexample. P2 higher-degree NO certificate: level1 both solvers numeric infeasible no Gram/PSD/dual/Farkas; w2 module2 JSON exists but SCS killed wrap no result/Gram,Farkas null,cert false; w1 d5 LP running no output; orbits d5 7639/raw2,869,685,d6 est67224/raw25,827,165,cum cols8532/75756,ranks unknown; Hessian negative sampled vertices concavity evidence only no exhaustive proof; no Q<0 counterexample; no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE25_VERIFICATION.md`.

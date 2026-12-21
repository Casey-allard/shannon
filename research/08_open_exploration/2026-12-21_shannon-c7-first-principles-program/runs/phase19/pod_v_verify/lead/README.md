# c7-pod-v — Pod V lead (Phase 19)

Same 6 roster; shared task-128; tree-6be26c8968d658d3. Write scope `runs/phase19/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p19.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p19.json` PASS, `check_msquad47_p19.json` exact L3 refutation; weighted_c5 carried.
- `scripts/build_ledger.py` and `scripts/build_report_p19.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 6 lead-curated (P19-CAL-01, P19-STATE, P19-RESULT-BELLMAN, P19-RESULT-POLY, P19-W1-REPRO, P19-CORR-REGISTER).

Verdict: NO complete proof. V≡1 pointwise Bellman contraction REFUTED at positive-prob prefixes max ratio1.640224 (H/H×H ratio1 saturation), not averaged R_rep/R_full counterexample; no V/ρ certificate, canonical potentials eigenvalue1/scaled equality, arbitrary super-solution equivalent target; correct tangent cubic Q_C0 valid finite reduction; C0*≈.40488175 passes all six known benchmarks incl uniform6 (+.03989162)/p_outer (+.00222481); known points don't refute fixed-C0; no analytic universal C0/global proof; NO SOS/moment SDP certificate/PSD/objective/gap/dual; finite scans only; no R_full≤0/below-H counterexample; no θ-tightness/Θ(C7) bound; corridor unchanged. See `../PHASE19_VERIFICATION.md`.

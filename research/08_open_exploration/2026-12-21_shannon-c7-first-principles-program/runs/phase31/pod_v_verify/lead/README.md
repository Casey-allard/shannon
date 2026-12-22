# c7-pod-v — Pod V lead (Phase 31)

Same 6 roster; shared task-163; tree-6be26c8968d658d3. Write scope runs/phase31/pod_v_verify/.
- Receipts outputs/pod_v_harness_p31.json ALL_EXACT_SELFTESTS_PASSED, check_pod_l_constants_p31.json PASS, check_msquad47_p31.json exact L3 refutation; weighted_c5 carried.
- scripts/build_ledger.py and scripts/build_report_p31.py generate ../CLAIM_LEDGER.*, ../POD_REPORT.*, ../ROSTER.json; corrections from scripts/corr_p31.json.
- CLAIM_ENTRIES.json: 6 lead-curated (P31-CAL-01, P31-STATE, P31-RESULT-COSET, P31-RESULT-ENVELOPE, P31-W1-REPRO, P31-CORR-REGISTER); all five submissions integrated.

Verdict: NO complete proof and NO R2/Rphi≤0 counterexample found. H-periodic quotient/Fourier verified p_q∈P9 every q; all343 vertices tied R2+.006290758767102833,Rphi+.5164315747890067,RJ−.020822570099733,Rfull+.003175784869; uniform q R2+6.3323946970646,Rphi+6.6593960197285. w2 all342 pairwise coset mixtures19494 eval any_R2≤0 false/any_Rphi≤0 false; per-g minima t0 vertex baseline; interiors raise values; max R2 1.001204752295,maxRphi1.361423107694. Full343-simplex NOT completed (only24 dense point evals above vertex; no SLSQP optimum). Variance envelope sharp G valid but FAILS baseline certification: ΣG=.0156185374521389,RJ+ΣG−.005204032647594<0,c_env−.000578225849733 negative,shortfall.011494791414697; mean+variance cannot certify R2>0. Pod S w1_Yidist EC>1 invalid; w5 old L retracted/final corrected; flattening14042 no R2 lower/negative. R2/Rphi positive tested only empirical/open; no all-n proof; corridor unchanged. See ../PHASE31_VERIFICATION.md.

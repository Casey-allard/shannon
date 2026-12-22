# c7-pod-v — Pod V lead (Phase 35)

Same 6 roster; shared task-175; tree-6be26c8968d658d3. Write scope runs/phase35/pod_v_verify/.
- Receipts outputs/pod_v_harness_p35.json ALL_EXACT_SELFTESTS_PASSED, check_pod_l_constants_p35.json PASS, check_msquad47_p35.json exact L3 refutation; weighted_c5 carried.
- scripts/build_ledger.py and scripts/build_report_p35.py generate ../CLAIM_LEDGER.*, ../POD_REPORT.*, ../ROSTER.json; corrections from scripts/corr_p35.json.
- CLAIM_ENTRIES.json: 6 lead-curated (P35-CAL-01, P35-STATE, P35-RESULT-GRASSMANN, P35-RESULT-SUPPORTTYPE, P35-W1-REPRO, P35-CORR-REGISTER); all five submissions integrated.

Verdict: NO complete proof and NO R2/Rphi≤0 counterexample/genuine drop below n9 minima. n9 Grassmann local search negative: best R2+.00629075876710 and global n9 Rphi min+.429682791149131 unchanged; w1 535 raw/179 feasible neighbors best tie hillclimb0; w2 22 seeds1075 eval; w4 465 eval best R2 diff~1e−15 float noise,bestRphi .429683372 above global by5.8e−7 evaluator offset,negative lists empty. w3 geometry Gr(3,9)(F7)=1,945,063,360,640,100. w3 invariance error corrected: R2/Rphi/RJ order-dependent,Rfull/hitting invariant. Support-type extraction exact185 nodes/four shapes,C constant within every(level,type) group; type envelope numeric tautology (residual3.3e−16,RJ+≈R2), NOT rigorous/distribution-free/all-n cert; size residual2.6124e−6/RJ+.006288146333. w4 six products same four types,R2/Rphi positive. Finite-state exponential barrier/no uniform automaton. No counterexample; corridor unchanged; NO complete proof. See ../PHASE35_VERIFICATION.md.

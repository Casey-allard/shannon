# c7-pod-v — Pod V lead (Phase 13)

Same 6 roster; shared task-111; tree-6be26c8968d658d3. Write scope `runs/phase13/pod_v_verify/`.
- Receipts `outputs/pod_v_harness_p13.json` ALL_EXACT_SELFTESTS_PASSED, `check_pod_l_constants_p13.json` PASS, `check_msquad47_p13.json` exact L3 refutation; weighted_c5 carried.
- Post-audit independent receipt `outputs/audit_no16_0112.json/.log`, script `scripts/audit_no16_0112.py`: own rebuilt Q_H rep[0,1,1,2] degree68, edges_total11662, allowed274 free nonneighbors, edges_in8094, rows8095 cols274, require sum_free>=15; HiGHS kInfeasible time186.1649s nodes32594 has_x=false primal0 => α(0112)≤15; verified14-set => α∈{14,15}.
- `scripts/build_ledger.py` and `scripts/build_report_p13.py` generate `../CLAIM_LEDGER.*`, `../POD_REPORT.*`, `../ROSTER.json`.
- `CLAIM_ENTRIES.json`: 7 lead-curated (P13-CAL-01, P13-STATE, P13-RESULT-M4, P13-RESULT-M5, P13-W1-REPRO, P13-CORR-REGISTER, P13-POST-ALPHA0112).

Verdict: NO complete proof of Theta(C7)/theta-tightness; m4 five of six theta-tight α exact, deg68 (0,1,1,2) post-audit α∈{14,15} exact14 vs15 open; non-tight0012=10,0113=14 exact; m5 12/14 theta-tight numeric, alpha only ILS lower, exact α/θ′/θ-tightness open; m6 H3+H3 α21/θ27.21453=.7716 low; α(C7⁴)=108 never used as upper (authority108–112,Lean114); carried α(Q_H²)=21 finite only; corridor unchanged. See `../PHASE13_VERIFICATION.md` and §5 post-audit.

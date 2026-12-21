# c7-pod-v — Phase 3 lead submission (focused Q_H audit)

**Answer: NO complete proof appears.** Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; ledger 52 entries, 0 solution claims.

Deliverables: `PHASE3_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, `README.md`; six member dirs with README/submission/scripts/outputs.

**Consensus Q_H:** `alpha(Q)=4`, `omega(Q)=8`, `theta(Q)=theta(C7)^3/7=-35+98y-42y^2` exact in Q(y) all eight; `theta(Q^2)=theta(Q)^2=27.214530150240957`; `theta'=Delsarte LP=theta`. **`21 <= alpha(Q_H^2) <= 23`** rigorous, exact open in {21,22,23}. Lower21 verified 21-set; lift 1029 words C7^6 zero conflicts rate 3.177380524; all-n `Theta(Q)>=sqrt21`. Upper24 valid, superseded by upper23 via all 1379 maximal-clique row-count ILP optimum23. Lead's exact alpha=24 MILP claim retracted/invalid (only 98 fibre constraints, 24-set has76 conflicts). One-way implication only; no theta-tightness proof/refutation; no strict multiplicative upper bound below theta(Q).

**Exact lead receipts:** `lead/outputs/pod_v_harness_p3.json` ALL_EXACT_SELFTESTS_PASSED; `check_pod_l_constants_p3.json` PASS; `check_msquad47_p3.json` exact L3 refutation; weighted_c5 audit carried.
**Corrections:** see `P3-CORR-REGISTER` in CLAIM_LEDGER and `POD_REPORT.md` §2 (invalid exact24/retraction; iff→one-way; clique weight slip; Delsarte M26 sign bug; exact solver timeouts; finite alpha not Theta bound).

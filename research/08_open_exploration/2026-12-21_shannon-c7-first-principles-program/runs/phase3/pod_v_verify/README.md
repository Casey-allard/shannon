# Pod V — Phase 3: focused Q_H audit

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 3 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-65
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase3/pod_v_verify/` only.

## Answer

**No complete proof appears; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Rigorous Q_H consensus: `theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2` exact in Q(y) all 8; `alpha(Q_H)=4`, `omega=8`; **`21 <= alpha(Q_H^2) <= 23`** exact open in {21,22,23} (NOT 27, NOT exact 24). Lower21 verified 21-set; belongs to best all-n `Theta(Q_H)>=sqrt21=4.582575695`; lift 1029 words C7^6 zero conflicts rate 3.177380524 < corridor lower. Upper24 valid (clique-translates fibre bound) superseded by upper23 (1379 maximal cliques; 49-var row-count ILP optimum23). Pod L lead's exact alpha(Q^2)=24 MILP claim RETRACTED (only 98 fibre constraints, no conflict edges; 24-set has 76 conflicts). Only one-way implication `Theta(Q_H)=theta(Q_H) => Theta(C7)=theta(C7)` and contrapositive; earlier "iff" corrected. No theta-tightness proof/refutation, no strict upper bound below theta(Q_H), no complete proof. 52-entry ledger, 0 solution claims.

Deliverables: `PHASE3_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, six member dirs with README/submission/scripts/outputs.

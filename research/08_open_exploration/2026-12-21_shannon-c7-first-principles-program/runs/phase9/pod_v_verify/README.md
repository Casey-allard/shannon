# Pod V — Phase 9: independent audit and synthesis (goal round 8) — FINAL

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 9 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-95 (`solve-p9-v`)
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase9/pod_v_verify/` only.

## Answer

**No complete proof exists in the audited Phase-9 material; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-9 ledger: **40 entries, 0 solution claims**.

Key Phase-9 audited results:
- **FINITE EXACT THEOREM: α(Q_H²)=21 exactly (computer-assisted exact; finite only, NOT a Shannon/Θ(C₇) proof).** Lower 21-set carried verified. Upper ≤21: entries≤2 (MILP m0∈{3,4} infeasible + translations); max-a MILP kOptimal max a=3 (four independent runs w1/w5/w3/lead); fixed-histogram a=1,2,3 (W reps 1,10,198) all kInfeasible independently reproduced; binary a=0 normalized MILP (49 vars, u0=1,u1=0, Σu=22, 1379 clique rows, 6763 exact cuts from normalized known binary orbit images, rows8143) **genuine HiGHS kInfeasible in three independent runs:** Pod L w1 247.424s nodes18038; Pod V w1 own independent rebuild 430.399s nodes16511; Pod V w3 independent rebuild 402.920s nodes17697. Pod V w5 own300s run hit kTimeLimit (slower, not counterexample) but validated Aut294/cliques1379/binary84/cuts6763/model. Hence no size-22 row-fibre pattern exists ⇒ α(Q_H²)=21, α(G′)=20, no 22-set. **Consequences finite only:** α(Q³)≥84, α(Q⁴)≥441, Θ(Q_H)≥√21=4.582575695, lift1029 rate3.177380524; θ(Q_H)=5.216754753 unchanged; **θ-tightness OPEN**, no all-n theta-rate family, no strict multiplicative upper below θ(Q_H); one-way implication only. **No Θ(C₇) upper bound/corridor movement.**
- **Entropy-gap/weak-TRMI:** no proof of H≥(17/16)L_n, no proof of any positive linear gap H≥L_n+c n (c>0), no proof of collision/norm/H2 or H≥(2/3)n ln7 for all window global minimizers; no certified-global counterexample. All 28 known window candidates pass; tightest u1 hyperplane c=.0980115451 gap17+.069173; outside crystals c≤.0698886. New PZ second-moment bound q_x≤1−μ²/E2 valid/unproved (passes target16/16 vs mean-only11/16); p1 E2-threshold exception wrong (correct E2=E=.234113, no exception). Support/cap route corrected (H≤lnT; cap-defect not face). n=1 exact collision bound proved; degree-2 PSD/SOS obstruction; n2/n3/n4 samples negative only. s>u1 global entropy open.
- **Carried:** H3 route dead (exact ρ₂(Q) certs; universal C open; Paley13 rigorous lower C≥1.444393); G_p p≥.1238182 proved, rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. **No complete proof of Theta(C7).**

Deliverables: `PHASE9_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, six member dirs with README/submission/scripts/outputs.

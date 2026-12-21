# Pod V — Phase 4: independent audit and synthesis (goal round 3)

**Campaign:** 2026-12-21_shannon-c7-first-principles-program · **Phase:** 4 · **Tree:** tree-6be26c8968d658d3 · **Shared task:** task-71 (`solve-p4-v`)
**Roster:** same 6 = lead `c7-pod-v` + `c7-v-w1..w5` (no new agents). Write scope: `runs/phase4/pod_v_verify/` only.

## Answer

**No complete proof exists in the audited Phase-4 material; corridor unchanged** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-4 ledger: **46 entries, 0 solution claims**.

Key Phase-4 results independently audited:
- **Q_H:** rigorous finite `21 <= alpha(Q_H^2) <= 22` (was [21,23]); exact open `{21,22}`, `alpha(G') in [20,21]`. Proof chain: row-fibre ILP optimum23 -> all size23 optima 0/1 -> unique Aut(Q)-orbit of 147 supports -> homomorphism `Q[S0]->complement(Q)` UNSAT (exhaustive AC-3/MRV; w1/w2/w3/w5/lead). Lower21 verified; no 22-set found. `theta(Q_H)=theta(C7)^3/7` exact; theta-tightness OPEN; no strict multiplicative upper bound below theta(Q_H); one-way implication only.
- **Q~ (Pod T):** FOUR hard 77-escape tensors sealed `Q(T)>=4` by full 64-equation exact-rational Krawczyk64 audits (w1/w3): E77_9, E77_20, E77_8, E77_30. Nine exact P3 certs (coordinate W rec0,1,5,7,12,14; persisted block A=B rec2,3,4). Every tensor with <=6 offdiag triples is coordinate-sealed. No Q(T)=3, no Q~<theta, no H<theta. w2 phase-4 block-scan negative INVALID/retracted.
- **G_p (Pod A):** block-identity Schatten lemma PROVED (analytic: Rotfel'd–Thompson subadditivity + pinching): `Σσ_i(M)^p >= d n^p` for `0<p<=1`, so `G_p(G)>=n^p`; n^p conjecture resolved TRUE on p<=1. `G_p(C7)>=7^p`, hence `G_p(C7)>=theta(C7)` for `p>=ln(theta)/ln7=0.6162986961`; remaining p<0.6163 and G_p>=H_f open. Q_H: best G_p 6.398402>theta_Q; box r_+(Q_H)<=5 => Phi_box<=6>theta_Q; no subtheta witness.
- **S:** finite local relaxations `rho2(Q)=4`, `VSC(Q)<theta(Q)`; conditional all-n `F2(Q)<=4C<=5<theta(Q)` if H3 C<1.3041886882 (open); separates Q only. Root PHASE4_RESULTS has stale alpha interval [21,23] flagged.
- **E:** TRMI(1/8)/RENYI(3/2) OPEN; Endpoint-MGF sufficient reduction unproved; K1 n=2 exact rational replay PASS; no global cert/counterexample; root report absent at final snapshot.

Deliverables: `PHASE4_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, six member dirs with README/submission/scripts/outputs.

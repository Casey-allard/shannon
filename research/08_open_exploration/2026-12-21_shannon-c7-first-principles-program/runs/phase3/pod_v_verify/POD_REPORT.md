# POD_REPORT — Pod V: Phase-3 focused Q_H audit and synthesis

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; **phase 3**; pod `pod_v_verify`; lead `c7-pod-v`; same 6-member roster; tree-6be26c8968d658d3; **shared task-65**.
- Generated (UTC): 2026-12-21T19:30:15+00:00. Companions: `POD_REPORT.json`, `PHASE3_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`.

## 0. Answer: does any complete proof appear?

**NO.** Pod V independently audited Pod L Phase-3 Q_H claims (plus worker outputs). No complete proof of `Theta(C7)<theta`, `Theta(Q_H)=theta(Q_H)`, or any strict multiplicative upper bound below `theta(Q_H)` exists in the audited material. **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. Phase-3 ledger: **52 entries, 0 solution claims**; classes: `CONDITIONAL`=3, `OPEN`=5, `OTHER`=1, `OVERCLAIM`=2, `PRIOR_ART`=3, `PROVED_FRAGMENT`=6, `REFUTED`=5, `VALID_FRAGMENT`=27.

## 1. Q_H consensus after Phase 3

- **alpha_Q:** 4 exact (735 max 4-sets, omega=8)
- **theta_Q:** theta(C7)^3/7=-35+98y-42y^2=5.216754752740535 exact in Q(y) all 8 Q_H
- **theta_Q2:** theta(Q)^2=27.214530150240957; theta'=Delsarte LP=theta; no below-theta screen
- **alpha_Q2_rigorous_interval:** 21 <= alpha(Q_H^2) <= 23 (exact open in {21,22,23}; NOT 27)
- **lower21:** verified w1 C++ ILS set (origin + 20 allowed indices) [0,1430,99,69,397,811,1102,1807,2073,1040,774,1139,2172,712,1844,1745,1417,1516,2135,476,384], 210 pairs 0 conflicts; lift 1029 words C7^6 zero conflicts rate 3.1773805236628263; Q^3 84-set rate 4.379519; all-n Theta(Q)>=sqrt21=4.582575694956
- **upper24:** valid Pod L w3 clique-translates fibre bound: max clique8, 49 translates cover each vertex 8 times => 8|S|<=49*4 => |S|<=24.5 => <=24; superseded
- **upper23:** w5/w1/w2/w3 independent: all 1379 maximal cliques (49 size8 + 1330 size7 via Bron-Kerbosch); row counts m_x=|S_x| in {0..4} integer satisfy sum_{x in C} m_x<=4 for every maximal clique; ILP optimum 23 (LP 24.5; size8-only gives 24; sum>=24 infeasible) => |S|<=23
- **Gprime:** Q^2[Nbar(0)] 1672 vertices 444588 edges, Stab order72, 45 orbits, omega(G')=64, fractional clique cover >=26.125, inertia bound557 weak, theta(G') unknown, alpha(G') in [20,22]
- **theta_tightness:** OPEN; no all-n lower family approaching theta(Q), no multiplicative upper bound below theta(Q)
- **implication:** ONE-WAY ONLY: Theta(Q)=theta(Q) => Theta(C7)=theta(C7) (Theta(C7)^3>=7Theta(Q)); contrapositive Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q). Converse NOT proved; earlier iff wording corrected.

## 2. Adversarial corrections

- Pod L lead exact_alpha_q2_milp claimed exact alpha(Q^2)=24: INVALID/RETRACTED 14:22:47. Model had only 98 row/column fibre clique inequalities over 49 size8 cliques, no 444588 Q^2 conflict-edge constraints; returned 24-set has 76 exact conflicts (e.g. (0,3,1,0) vs (3,0,5,5),(3,5,3,3),(3,6,2,4)); obj23/total24 vs dual -22 inconsistent; only relaxation upper bound 24; no 24-code; do not cite.
- Earlier iff/equivalence wording in Pod L PHASE3_RESULTS draft and w3 submission corrected to one-way implication; converse Theta(C7)=theta => Theta(Q)=theta(Q) not proved.
- w1 qh_cliques_aut.txt weight slip (49 cliques weight1/8 coverage8, not 1/48); bound unchanged; later corrected.
- Lead Delsarte parity M=26 C-vector reported min_fourier -25.83 sign/index verification bug; w2 rebuild true min +0.085805>=0, sum325 => valid necessary condition only; M=27 timed out 240s no infeasibility; do not cite as bound.
- Finite alpha(Q^2)<=23/24 does NOT imply any all-n Theta(Q) bound (alpha supermultiplicative not submultiplicative); sqrt23/sqrt24 are NOT valid Theta(Q) upper bounds. w2 phase2 verify_q2_20.json independent_Q2:false variable-shadow bug while witness valid.
- Root docs: Pod L PHASE3_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER present; root README absent at w2 snapshot; w1/w5 old bounds historical only (superseded by [21,23]). w3/w4 submission files not present at lead final snapshot though their scripts/outputs and audit messages were received and incorporated.

## 3. Worker deliverables

- `c7-v-w1`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=0
- `c7-v-w2`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=10
- `c7-v-w3`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=9
- `c7-v-w4`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=19
- `c7-v-w5`: README=True, submission.json=True, submission.md=True, scripts=True, outputs=True, reported_items=9

## 4. Pod root files present (Phase 3)

- `pod_l_lower`: `BLOCKER.md`, `LEDGER.md`, `PHASE3_RESULTS.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`
- `pod_s_spectral`: 
- `pod_t_tensor`: 
- `pod_e_entropy`: 
- `pod_a_algebraic`: 


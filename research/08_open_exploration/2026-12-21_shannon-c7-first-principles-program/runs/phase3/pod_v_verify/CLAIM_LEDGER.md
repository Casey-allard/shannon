# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T19:30:09+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
- **Complete solution claims accepted: 0** (unless explicitly listed in summary; see `solution_claims` field).

## 0. What Pod V checks (the five gates)

| Gate | Requirement for an upper-bound functional/tensor point | Typical failure caught |
| :--- | :--- | :--- |
| V1 well-defined + normalization | Total, finite, deterministic object on its stated domain; F(G) >= alpha(G) (or H(<m>)>=m) | undefined on non-diagonal tensors; normalization off by log/root |
| V2 monotonicity | graph homomorphism / tensor restriction monotone in the correct direction | reversed inequality; monotone only at one level |
| V3 multiplicativity | F(G boxtimes H) <= F(G)F(H) (or H(X otimes Y) <= H(X)H(Y)) | only submultiplicative at fixed d; product norm not multiplicative |
| V4 C7 evaluation | rigorous F(C7) < vartheta(C7) (or H(T) < vartheta) with exact/interval certificate | float-only, one-level SDP, rounding at equality |
| V5 calibration + prior art | C5 (sqrt5), G27 (Theta in [6,7], vartheta=9), alpha(C7^2)=10 respected; finite-level-only overclaim flagged; reduction to closed families flagged | over-kills C5 (F(C5)<sqrt5), under-kills G27 (F(G27)<6), duplicates prior closed mechanism |

### Calibration anchors (lead harness `lead/scripts/pod_v_harness.py`, exact stdlib arithmetic)

- (calibration receipt not yet generated)

## 1. Candidate ledger

Total entries: **52**. Canonical verdict classes: `CONDITIONAL`=3, `OPEN`=5, `OTHER`=1, `OVERCLAIM`=2, `PRIOR_ART`=3, `PROVED_FRAGMENT`=6, `REFUTED`=5, `VALID_FRAGMENT`=27.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P3-CAL-01 — Phase-3 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase3 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 nonlinear 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7) root x^3+7x^2-49x+49; floor(theta^d) d<=10; exact MS-QUAD-47 refutation phi(C7)=201/61, phi(C5[Kbar2])=4, phi(G^2)>=20>16.
- **Evidence files:**
  - runs/phase3/pod_v_verify/lead/outputs/pod_v_harness_p3.json
  - runs/phase3/pod_v_verify/lead/outputs/check_pod_l_constants_p3.json
  - runs/phase3/pod_v_verify/lead/outputs/check_msquad47_p3.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P3-QH — Q_H Phase-3 focused audit: exact alpha(Q_H^2), code constructions, theta-tightness and any new upper bound

- **Pod/source:** L (carried Phase-3 target)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / PROVED/EXACT FINITE FRAGMENTS (UPDATED BY P3-RESULT-QH: RIGOROUS 21<=ALPHA(Q^2)<=23, EXACT OPEN {21,22,23}; 21-SET+1029 LIFT; UPPER24 SUPERSEDED BY UPPER23; EXACT THETA Q(Y); LEAD EXACT24 RETRACTED; IMPLICATION-ONLY CORRECTION; THETA-TIGHTNESS OPEN; NO COMPLETE PROOF)  |  **Auditor:** lead
- **Claim:** Phase-2 established: all eight 49-vertex Q_H are one GL(2,7) class; alpha(Q_H)=4 (735 max 4-sets); omega=8; exact theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2=5.216754752740535 in Q(y) for all 8 (w1 exact circulant LP); theta(Q_H^2)=theta(Q_H)^2; Delsarte/Schrijver theta'=theta on Q/all powers; fractional clique cover 49/8; complement theta 9.3928; alpha(Q_H^2) in [20,27], alpha(Q_H^3) in [80,141]; Theta(Q_H) in [sqrt20=4.472135955, theta(Q_H)]; threshold B^3/7~4.9438; conditional Theta(Q_H)=theta(Q_H)=>Theta(C7)=theta(C7); conversely Theta(C7)<theta => Theta(Q_H)<=Theta(C7)^3/7<theta(Q_H). Phase-3 target: independently verify exact alpha(Q_H^2) upper/lower claims and any new code constructions (Q^2/Q^3 and lifts), theta-tightness/equality arguments, and any new upper bound below theta(Q_H).
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) unproved; no strict upper obstruction below theta(Q_H); alpha(Q^2) exact value open at Phase-2 end

### P3-RESULT-QH — Q_H phase3 consensus: rigorous 21 <= alpha(Q_H^2) <= 23 (exact open {21,22,23}); alpha=24 claim retracted; theta-tightness OPEN; implication only

- **Pod/source:** L (phase3) + V consensus audit  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED/EXACT FINITE FRAGMENTS (21<=ALPHA(Q^2)<=23, 21-SET+1029 LIFT, FIBRE UPPER BOUNDS, EXACT THETA Q(Y)); EXACT ALPHA OPEN; THETA-TIGHTNESS OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-3 consensus (independently verified by w1,w2,w3,w4,w5 and lead): all eight Q_H=Q one GL(2,7) class; alpha(Q)=4 (735 max 4-sets), omega=8, exact theta(Q)=theta(C7)^3/7=-35+98y-42y^2=5.216754752740535 for all 8 (w1 exact Q(y) primal/dual circulant LP); theta(Q^2)=theta(Q)^2=27.214530150240957; theta'(Q)=theta'(Q^2)=theta; Delsarte LP=theta on Q,Q^2; complement theta=9.3928126436, theta*theta(complement)=49; no below-theta screen. NEW RIGOROUS FINITE INTERVAL: 21 <= alpha(Q_H^2) <= 23. LOWER 21: Pod L w1 C++ ILS set (origin + 20 allowed indices) [0,1430,99,69,397,811,1102,1807,2073,1040,774,1139,2172,712,1844,1745,1417,1516,2135,476,384] verified 21 distinct, 210 pairs 0 conflicts in Q^2; explicit lift 1029 words C7^6 zero conflicts (rate 1029^(1/6)=3.1773805236628263 < corridor), Q^3 product with alpha(Q)=4 gives 84-set rate 84^(1/3)=4.379519, all-n Theta(Q)>=sqrt21=4.582575694956; lift rate below threshold B^3/7~4.9438 and below theta(Q). UPPER 24 (Pod L w3, w1 equivalent): max clique C of Q size8; 49 distinct translates/cliques cover every vertex 8 times (or 294 Aut images weight1/48 coverage1); row fibres over clique C independent in Q => sum|S_x|<=alpha(Q)=4; summing 8|S|<=49*4=196 => |S|<=24.5 => <=24 (valid, superseded). UPPER 23 (w5, independently reproduced w1/w2/w3): enumerate all 1379 maximal cliques of Q by Bron-Kerbosch (49 size8 + 1330 size7; clique number8); row counts m_x=|S_x| in {0..4} integer satisfy sum_{x in C}m_x<=4 for EVERY maximal clique C; integer LP max sum m_x has LP bound24.5, integer optimum23 (only size8 cliques gives24), sum m_x>=24 INFEASIBLE; hence |S|<=23. Exact alpha(Q^2) remains OPEN in {21,22,23}; G'=Q^2[Nbar(0)] 1672 vertices 444588 edges, K=Stab order72, 45 orbits, omega(G')=64, clique-cover LB 1672/64=26.125, inertia bound useless; bounds alpha(G') in [20,22]. Exact solvers all incomplete: w1 full-conflict ILP did_not_complete ~180s; w5/lead 2401/1672 MILPs time out (lead structural MILP LP bound24 only, MILP unfinished); w4 B&B timed_out best G'=19; Delsarte parity integer M=27 timed out/M=26 feasible necessary only; no exact alpha. No all-n code family approaching theta(Q); best all-n Theta(Q)>=sqrt21; no multiplicative upper bound below theta(Q); no theta-tightness proof or refutation; conditional equality ONE-WAY ONLY: Theta(Q)=theta(Q) => Theta(C7)=theta(C7) (via Theta(C7)^3 >=7Theta(Q), quotient lift), contrapositive Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q). Converse Theta(C7)=theta => Theta(Q)=theta(Q) NOT proved; 'iff' wording corrected/flagged. LEAD exact_alpha_q2_milp claiming exact alpha(Q^2)=24 RETRACTED 14:22:47: model had only 98 row/column fibre clique inequalities (49 size8 cliques, no Q^2 conflict edges); returned 24-set has 76 exact conflicts (e.g. (0,3,1,0) vs (3,0,5,5)); obj23/total24 vs dual -22 inconsistent; only relaxation upper bound 24, no 24-code; do not cite. Finite alpha bounds do NOT yield all-n Theta(Q) bound (alpha supermultiplicative not submultiplicative).
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/POD_REPORT.md
  - runs/phase3/pod_l_lower/BLOCKER.md
  - runs/phase3/pod_v_verify/c7-v-w1/submission.json
  - runs/phase3/pod_v_verify/c7-v-w2/submission.json
  - runs/phase3/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1 independently verified 21-set zero conflicts and 1029-word C7^6 lift zero conflicts; exact theta Q(y) all 8; Bron-Kerbosch 1379 maximal cliques and ILP upper23 (sum>=24 infeasible, m sum23 0/1)
  - w2/w3 independently verified 21-set in true global coords after decoding allowed list; upper24 clique-cover proof; upper23; w4 verified lift 1029 zero conflicts, Q^3 84-set, quotient reduction; w5 found upper23 and verified 21-set
  - lead exact_alpha_q2_milp 24-set has 76 conflicts and only 98 fibre rows; retracted; no exact alpha solver completed
- **Proof gaps:**
  - Exact alpha(Q^2) in {21,22,23} open; no 22/23-set; Theta(Q)=theta(Q) unproved; no strict multiplicative upper bound below theta(Q); no all-n lower family approaching theta(Q)

### P3-W1-REPRO — w1 phase3 exact reproduction/audit: Q_H exact structure/theta Q(y), 21-set/lift, upper 24/23, invalid exact24 detection

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT EXACT REPRODUCTIONS/AUDITS); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase3: ALL_EXACT_SELFTESTS_PASSED, ALL_PHASE3_SELFTESTS_PASSED, PHASE3_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; hashes sha256 a5f5618e6173db32209887fc34744197abc57ef2827267e9eb801b10220c3d50. Reproduced exact Q_H structure all 8 (alpha=4, omega=8, counts k0..5 [1,49,539,1372,735,0], lambda_min=-1-3y mult6, lambda_max26, trace0); theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2=5.216754752740542 exact in Q(y) via primal/dual circulant LP all 49 Fourier eigenvalues>=0 exact all 8. Phase3 new: independent 21-set verification zero conflicts; lift 1029 words C7^6 brute zero conflicts over 728 shifts; upper24 proof; independent upper23 (1379 maximal cliques 49 size8+1330 size7; ILP optimum23, sum>=24 infeasible; LP24.5); alpha(Q^3) 84-set rate4.379519. Found lead exact_alpha_q2_milp invalid: only 98 fibre constraints no conflict edges; 24-set has 76 conflicts; reported -> lead retracted 14:22:47. No exact alpha, no theta-tightness proof/refutation, no strict bound; no complete proof.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w1/submission.json
  - runs/phase3/pod_v_verify/c7-v-w1/README.md
  - runs/phase3/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hashes a5f5618e...; 21-set/lift exact; upper23 ILP; lead 24-set 76 conflicts

### P3-CORR-REGISTER — Phase-3 adversarial corrections register

- **Pod/source:** V (phase3 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (ERRONEOUS SUBCLAIMS/ERRATA RECORDED; NO COMPLETE PROOF; CORRIDOR UNCHANGED)  |  **Auditor:** lead
- **Claim:** Phase-3 corrections: (a) Pod L lead exact_alpha_q2_milp.{json,txt} claiming exact alpha(Q^2)=24 INVALID/RETRACTED 14:22:47: model only 98 row/column fibre clique inequalities over 49 size8 cliques, omits all 444588 Q^2 conflict-edge constraints; returned 24-point set has 76 exact conflicts (e.g. (0,3,1,0) vs (3,0,5,5),(3,5,3,3),(3,6,2,4)); obj23/total24 vs dual -22 inconsistent; only relaxation upper bound24; no 24-code; do not cite. (b) 'iff' equivalence wording: Pod L PHASE3_RESULTS initially/at 14:27 said Theta(Q)=theta(Q) <=> Theta(C7)=theta(C7); only one-way Theta(Q)=theta(Q)=>Theta(C7)=theta(C7) and contrapositive Theta(C7)<theta=>Theta(Q)<=Theta(C7)^3/7<theta(Q) are proved; converse NOT proved (could have Theta(C7)=theta with Theta(Q)<theta(Q)); w3 submission A1 also had iff; fixed/flagged (Pod L PHASE3_RESULTS updated 14:28 removed iff). (c) w1 early qh_cliques_aut.txt weight slip (49 cliques weight1/48 should 1/8 coverage8; 294 Aut images weight1/48 valid); bound unchanged; later corrected. (d) w2 phase2 verify_q2_20.json field independent_Q2:false from variable-shadow bug while text/witness true; witness valid (190 pairs 0 conflicts). (e) lead Delsarte parity M=26 C-vector Fourier verification sign bug (reported min_fourier -25.83; recomputed true min +0.0858>=0; solution valid necessary condition only, no bound); M=27 timed out 240s, do not cite infeasibility. (f) exact solvers incomplete: w1 full-conflict ILP did_not_complete ~180s; lead structural MILP LP bound24 only MILP unfinished; w5 2401-var MILP timeout; w4 B&B best G'=19 timeout; w1 maxclique B&B empty/timeout; long ILS no >21. (g) Finite alpha(Q^2)<=23/24 does NOT imply any all-n Theta(Q) bound (alpha supermultiplicative not submultiplicative; phase2 alpha(Q^2)<=theta^2 was finite floor); sqrt24/ sqrt23 are NOT valid Theta(Q) upper bounds. (h) Best all-n Theta(Q)>=sqrt21=4.582575695; lift 1029^(1/6)=3.177380524 < certified C7 corridor lower 3.2588407547 -> no corridor movement; Q^2 alpha interval [21,23] not exact; no 27. (i) Pod L root PHASE3_RESULTS/POD_REPORT updated 14:28; w3/w4 submissions finalized at lead request; all root docs complete (PHASE3_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); no pycache from Pod V.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_v_verify/c7-v-w1/submission.json
  - runs/phase3/pod_v_verify/c7-v-w2/submission.json
  - runs/phase3/pod_v_verify/c7-v-w3/submission.json
  - runs/phase3/pod_v_verify/c7-v-w4/submission.json
  - runs/phase3/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w3/w4/w5 independent verification of 21-set, upper23, 76 conflicts in 24-set, exact theta Q(y), retraction
  - no exact alpha solver completed; finite-level only

### P3-FIBRE-UPPER-24 — w3 row-fibre bound: alpha(Q_H^2) <= 24 via averaging an 8-clique of Q_H

- **Pod/source:** pod_l_lower  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Q=Q_(1,2,3) Cayley on Z7^2, |S|=26, degree 26, edges 637, alpha(Q)=4 exact, omega(Q)=8. Explicit 8-clique C0=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]. For independent S in Q^2 and any clique C of Q, the union of row fibres over C is independent in Q => sum_{x in C}|S_x|<=4. Averaging over all translates (or Aut images) of C gives 8|S|<=49*4=196 => |S|<=24.5 => alpha(Q^2)<=24.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set.json
  - runs/phase3/pod_l_lower/members/c7-l-w3/scripts/fiber_bound_and_20set.py
  - runs/phase3/pod_l_lower/members/c7-l-w3/submission.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_upper24_proof.txt
  - runs/phase3/pod_l_lower/members/c7-l-w1/scripts/verify_upper24.py
  - runs/phase3/pod_l_lower/members/c7-l-w4/outputs/phase3_audit.json
- **Laws checked:**
  - row fibre union over clique C independent in Q: if x,x' in C distinct (adjacent) and y in S_x, y' in S_x' with y=y' or y~y' in Q then (x,y),(x',y') adjacent in Q^2 — contradiction; within same row adjacent y~y' also conflicts since first coords equal; so union independent and size <= alpha(Q)=4
  - translation averaging: each vertex of Q lies in exactly |C|=8 translates; sum_t sum_{x in C+t}|S_x| = 8|S| <= 49*4; integer => <=24
- **Exact checks / receipts:**
  - my scripts/41 (outputs/41_qh_phase3_receipts.json): Q edges 637 degree 26; C0 valid 8-clique; my independent max-clique search omega=8; alpha(Q)=4 MILP status optimal; translation coverage min=max=8 sum392; bound=49*4/8=24.5 floor 24
  - w3 output: clique C0 verified, 294 Aut images with multiplicity, 49 distinct cliques, coverage 48 per vertex over 294*8/49=48, bound 4*294/48=24.5 -> 24; w1 q2_upper24_proof.txt same; w4 phase3 audit: images294 distinct49 coverage[48] bound49/2 floor24
  - theta(Q)^2=27.21453 > 24, so this is a genuine strict finite-level drop below theta(Q)^2
- **Proof gaps:**
  - Finite-level n=2 only; no all-n extension; gives no strict upper bound Theta(Q)<theta(Q) or Theta(C7)<theta.
- **Prior-art note:**
  - Row/column fibre / fractional-clique-cover bounds for strong products of vertex-transitive graphs (standard double counting).
- **Notes:**
  - Clean elementary rigorous bound; independently re-proved by me.

### P3-ROWCOUNT-UPPER-23 — Row-fibre integer relaxation over all 1379 maximal cliques of Q: alpha(Q_H^2) <= 23 (lead / Pod V c7-v-w4, independently reproduced)

- **Pod/source:** pod_l_lower  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For S independent in Q^2, row counts m_x=|S_x| are integers 0..4 with sum_{x in C} m_x <= alpha(Q)=4 for every clique C of Q (hence for all maximal cliques). Maximising sum m_x over integer m satisfying these 1379 inequalities gives a rigorous upper bound. ILP optimum = 23.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/gprime_structure.json
  - runs/phase3/pod_l_lower/members/c7-l-w4/outputs/phase3_audit.json
  - runs/phase3/pod_v_verify/c7-v-w4/scripts/audit_alphaQ2_23.py
  - runs/phase3/pod_v_verify/c7-v-w4/outputs/audit_alphaQ2_23.out
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt
- **Laws checked:**
  - validity of row-count relaxation: every independent S yields feasible integer m; max over relaxation >= alpha(Q^2); only maximal cliques needed since any clique is contained in a maximal clique and m>=0
  - alpha(Q)=4 exact (my MILP; w3/w4), all 1379 maximal cliques = 49 size 8 + 1330 size 7 (my BK enumeration and w4 agree)
- **Exact checks / receipts:**
  - my independent run (outputs/43_rowcount_ilp.txt/json): maximal cliques 1379 {7:1330,8:49}; row-count ILP over 49 vars m∈{0..4}, 1379 constraints: status optimal, objective 23, dual -23.000000000000252, m vector feasible all clique constraints, sum 23; LP relaxation value 24.5
  - Pod V c7-v-w4 audit_alphaQ2_23.out: same clique counts, all cliques/maximal true, ILP status 0, obj 23, dual -23.000000000000252; lead reproduced (RETRACTED note; bonus_lp_status says certified upper 23)
  - Note: my 2401-variable z-MILP with only clique constraints (both row+col) timed out at 120s with incumbent22/dual24 (outputs/42), not needed; the 49-variable row-count ILP is the sharp/valid 23 bound
- **Proof gaps:**
  - Finite-level n=2 only; exact alpha(Q^2) not determined (lower 21); no all-n implication.
- **Prior-art note:**
  - Row-fibre integer LP relaxation; fractional clique cover style bounds.
- **Notes:**
  - Important: upper 23 is rigorous without solving the 1672-vertex conflict ILP.

### P3-21SET-LOWER — w1 verified 21-set in Q_H^2 (C++ ILS); lift 1029 words C7^6 rate 3.1773805; products rate sqrt21

- **Pod/source:** pod_l_lower  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w1 C++ ILS on G'=Q^2[Nbar(0)] found a 20-set; adding the origin gives a 21-set in Q^2. Verified: 21 distinct, 0 conflicts. set_Gprime entries are LOCAL indices into q2_meta['allowed'] (global interpretation invalid). Lift: 7^2*21=1029 words in C7^6 (H^2-invariant), rate 1029^(1/6)=3.1773805237; product with alpha(Q)=4 gives 84-set in Q^3 rate 84^(1/3)=4.379519; all-n rate sqrt21=4.5825757 (best known from Q).
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp_log.txt
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_best_vertices.txt
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/verify_q2_21.txt
  - runs/phase3/pod_l_lower/members/c7-l-w1/scripts/verify_q2_21.py
  - runs/phase3/pod_l_lower/members/c7-l-w1/scripts/ils_q2.cpp
  - runs/phase3/pod_l_lower/members/c7-l-w4/outputs/phase3_audit.json
- **Laws checked:**
  - independence in strong product Q^2: pairwise check all 210 pairs; distinct; 0 conflicts
  - lift: pi:C7^3->Q_H surjective homomorphism with fibres size 7; independent I in Q^2 lifts to H^2-invariant code pi^{-2}(I) in C7^6 of size 49*|I|; rate (49*21)^(1/6)=1029^(1/6)
  - product: I21 x max 4-set gives 84-set in Q^3; rate 84^(1/3)
- **Exact checks / receipts:**
  - my scripts/41: w1 21set = [(0,0)] + [(v//49,v%49) for v in allowed[S]] => size 21 distinct True bad_pairs 0 independent True; wrong global interpretation gives 60 bad pairs; w4 phase3 audit: size21 pairs210 conflicts0 independent True
  - w1 verify_q2_21.txt: distinct21, Q^2 independent True, lifted size1029 independent True, lift rate 3.1773805236628263, Q^3 product size84 independent True
  - w5 phase2 20-set valid too: my 41 phase2_20set bad_pairs 0; its projection sizes 17,10 (phase2 q2_ils.json); w5 phase3 ILS witness 20 independent (w4 audit)
- **Proof gaps:**
  - Finite explicit code; does not determine alpha(Q^2) (upper23); lift rate 3.17738 < global C7 record 3.25884 so no corridor change; no all-n family approaching theta(Q).
- **Prior-art note:**
  - ILS maximum independent set heuristics; coset lift pi:C7^3->Q_H (Pod L phase2/3).
- **Notes:**
  - I independently verified the 21-set itself; the 1029-word lift is verified by w1/w4 structurally via the homomorphism; I did not rebuild the 1029 words but checked rate.

### P3-ALPHA-Q2-OPEN — Exact alpha(Q_H^2): target 27 is FALSE; rigorous interval [21,23]; exact value OPEN

- **Pod/source:** pod_l_lower  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** The phase-2 target question alpha(Q^2)=27? is answered NO: 27 is impossible (<=23<27; even <=24 via elementary fibre bound). Combined verified lower 21 and upper 23: 21 <= alpha(Q^2) <= 23. Exact alpha(Q^2) is NOT determined; alpha(G') in [20,22]. No all-n theta-rate family; Theta(Q)>=sqrt21=4.5825757, still far below theta(Q)=5.21675475.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ilp.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ilp.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/bonus_lp_status.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/structural_milp_q2.json
  - runs/phase3/pod_l_lower/members/c7-l-w4/outputs/phase3_audit.json
- **Laws checked:**
  - exact methods attempted: w1 ILP 1672 free vars, 444587 constraints incl 444588 conflict edges +49 clique constraints, objective cut >=20: stopped ~180s without proven optimum/dual bound; w5 2401-var MILP timeout; w4 BBMC/BnB tests timeout; lead structural MILP (1672 vars +444588 edges +5159 clique rows) MILP timeout, LP bound 24.0 only; lead fibre2 LP unfinished; no completed exact optimum
- **Exact checks / receipts:**
  - rigorous bounds independently verified: lower 21 (my 41), upper 24 (my 41), upper 23 (my 43)
  - structural_milp_q2.json: lp_status0 lp_bound 23.999999999999947 nf1672 rows449747 edges444588; no MILP result (bonus_lp_status: MILP did not finish, no value claimed)
  - w1 q2_ilp.txt: STATUS did not complete ~3min; no valid optimum/dual; bounds 21<=alpha<=23
  - w4 phase3_audit: certified interval 21<=alpha(Q^2)<=24 before upper23; w4 test_bnb 25s/30s timed out best17/19
- **Proof gaps:**
  - Gap 21 vs 23 open. Exact alpha(Q^2) NOT proved. No exact 24/27-set exists (27 impossible); 22/23-set neither found nor ruled out.
  - Q^2 target equality Theta(Q)=theta(Q) remains OPEN; finite-level bounds do not imply all-n.
- **Prior-art note:**
  - Phase2 [20,27]; phase3 improves to [21,23].
- **Notes:**
  - EXPLICIT ANSWER to lead: no complete proof/equality/strict bound; alpha(Q^2) is not 27; exact value open in [21,23].

### P3-RETRACTED-24SET — Lead exact_alpha_q2_milp 'total 24' was a 98-constraint fibre relaxation only; reported 24-set INVALID (76 conflicts) — retracted

- **Pod/source:** pod_l_lower  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM  |  **Auditor:** c7-v-w2
- **Claim:** Lead script exact_alpha_q2_milp.py imposed only 98 row/column clique inequalities (49 cliques x row/col; no Q^2 conflict edges) on 1672 free vertices and returned obj23+origin=24. This is only an upper bound relaxation (same as fibre bound); its S is not an independent set. Lead added exact_alpha_q2_milp.RETRACTED.txt and replaced JSON: RETRACTED true, rigorous_interval [21,23], do_not_cite.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json
  - runs/phase3/pod_l_lower/members/c7-pod-l/scripts/exact_alpha_q2_milp.py
- **Laws checked:**
  - independence requires pairwise conflict constraints; none were present in exact_alpha_q2_milp.py; objective 24 therefore only upper bound (actually weaker than row-count integer 23)
- **Exact checks / receipts:**
  - my direct verification of old S (24 points [a,b,c,d] -> two Q vertices): distinct24, bad_pairs=76 in Q^2; lift rate would be 1176^(1/6)=3.24889 but invalid; not a code
  - retraction text: 'reported 24-set has 76 exact conflicts in Q_H^2'; rigorous interval [21,23]; do_not_cite exact_alpha_q2_milp.json/txt
  - NOTE: the retracted JSON was later rewritten to the RETRACTED marker; old S was read before rewrite; original txt now says RETRACTED
- **Proof gaps:**
  - Corrected by lead's own retraction; must not appear in final docs as code or alpha=24. No residual overclaim if retraction honoured.
- **Prior-art note:**
  - —
- **Notes:**
  - My audit independently reproduced the 76 conflicts and agrees with retraction (Pod V c7-v-w1 also flagged it).

### P3-THETA-AND-IMPLICATION — theta(Q)=theta^3/7=5.21675475274, theta(Q)^2=27.21453015024; theta'/Delsarte LP = theta; implication is ONE-WAY only

- **Pod/source:** pod_l_lower  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** theta(Q) = -35+98y-42y^2 with y=2cos(pi/7) = theta(C7)^3/7 = 5.216754752740535; theta(Q^2)=theta(Q)^2=theta(C7)^6/49=27.214530150240957 (27<...<28). theta'(Q)=theta(Q); Delsarte LP equals theta on Q and powers; no strict upper below theta(Q) found. Lifting pi:C7^3->Q gives Theta(Q)<=Theta(C7)^3/7 and Theta(C7)^3>=7Theta(Q). Hence Theta(Q)=theta(Q) => Theta(C7)=theta(C7); contrapositive Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q). Converse/'iff' is NOT valid.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-l-w3/submission.json
  - runs/phase3/pod_l_lower/members/c7-l-w5/submission.json
- **Laws checked:**
  - numeric algebraic identity y=2cos(pi/7), y^3-y^2-2y+1=0; exact algebraic certificate accepted Phase2 Pod V
  - theta multiplicativity/equality on Q^2 computed phase2; theta'=theta; Delsarte LP=theta; no strict upper
  - implication direction: if Theta(Q)=theta(Q)=theta^3/7 then Theta(C7)>= (7Theta(Q))^{1/3}=theta, so Theta(C7)=theta. If Theta(C7)<theta then Theta(Q)<=Theta(C7)^3/7<theta^3/7=theta(Q). Converse: Theta(C7)=theta gives only Theta(Q)<=theta(Q) (already true), not equality.
- **Exact checks / receipts:**
  - outputs/44_theta_algebra.txt: theta7=3.317667207394096; theta7^3/7=5.216754752740535; -35+98y-42y^2=5.216754752740542 diff 7.1e-15; cubic residual 0; theta(Q)^2=27.214530150241032 vs theta7^6/49 diff 7.8e-14; 27<theta^2<28
  - Phase2 lead_qh_bounds: theta_SDP 5.21675475278 optimal; theta' 5.21675475275; Delsarte LP 5.216754752740533; alpha 4; omega 8; fractional clique cover 6.125
  - phase3 w3 submission says 'Theta(Q)=theta(Q) iff Theta(C7)=theta(C7)' — this 'iff' is WRONG; only => holds. Flag in final docs.
- **Proof gaps:**
  - No strict upper bound below theta(Q); no all-n code family near theta(Q); proving Theta(Q)<theta(Q) would NOT prove Theta(C7)<theta(C7).
- **Prior-art note:**
  - Lovasz theta multiplicativity for vertex-transitive/Cayley; Delsarte LP; Schrijver theta'; Pod L phase1/2 quotient construction; Cycle-18 S18.1 quotient prior art.
- **Notes:**
  - One-way implication is the correct conditional equality theorem.

### P3-GPRIME-STRUCTURE — G'=Q^2[Nbar(0)] structure, spectrum/inertia, theta(G') open; w2 fractional Haemers no strict bound

- **Pod/source:** pod_l_lower  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** G' has 1672 vertices, 444588 edges, degrees 215..648 (not regular), 45 orbits under order-72 stabilizer K=(C6xC6)⋊S2, 42816 ordered-pair orbits; spectrum min/max -117.3359..543.4068; inertia (557,1115,0), inertia bound 557 (weak). omega(G')=64 (8-clique squared), fractional clique cover >=1672/64=26.125>26. theta(G') NOT computed; bounds 20<=alpha(G')<=theta(G')<=27.21453 (now alpha(G') in [20,22] from alpha(Q²) in[21,23]). w2 fractional Haemers probes no rank≤5; no strict theta(G')<theta(Q) or <26 certificate.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w2/submission.json
  - runs/phase3/pod_l_lower/members/c7-l-w2/README.md
  - runs/phase3/pod_l_lower/members/c7-l-w3/submission.json
  - runs/phase3/pod_l_lower/members/c7-l-w4/outputs/phase3_audit.json
  - runs/phase3/pod_l_lower/members/c7-l-w4/scripts/01_audit_phase3.py
- **Laws checked:**
  - G' = conflict graph induced on allowed vertices (non-neighbours of 0 in Q^2); alpha(Q^2)=1+alpha(G') by vertex-transitivity/translation
  - spectrum/inertia of G' (numerical eigenvectors), inertia bound n0+min(n+,n-) = 557 weak; theta(G') requires orbit SDP 42816 variables — not solved
  - omega(G')=64 = omega(Q)^2 (product clique C_out x C); valid lower bound on clique number; fractional clique cover lower ≥1672/64=26.125 (dual of clique cover? ratio n/omega)
- **Exact checks / receipts:**
  - w4 phase3 audit: G' n1672 edges444588 complement952368 deg min215 max648 not regular; matches w3/w1; K order72 vertex orbits45 pair orbits42816; fix histogram {0:27,4:24,22:12,40:4,262:4,1672:1}
  - w2: 27 irreps (12 one-dim +15 two-dim), sum d*m=1672, sum m^2=42816; no theta(G') value
  - phase3 w2 submission: theta(G') not computed; fractional Haemers no strict bound; G' bounds only
- **Proof gaps:**
  - No new alpha(Q^2) upper bound beyond row-fibre 23; theta(G') unknown; inertia weak.
- **Prior-art note:**
  - Spectrum/inertia of induced quotient subgraphs; representation theory of stabilizer; fractional Haemers (Bukh-Cox).
- **Notes:**
  - Useful structural data; not a solution ingredient.

### P3-ALLN-FAMILIES-AND-LIFTS — w5 all-n / linear / product / hom-transfer family analysis: no theta-rate family; lift rates

- **Pod/source:** pod_l_lower  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** No independent lines in Q (0/8); 112/400 independent lines in Q^2 (size7 rate7^(1/4)=1.6266); no dim-2 subgroup in Q^2 (49>theta(Q)^2). Product families: pure Q^2 blocks rate sqrt(20)=4.472136 (now sqrt(21)=4.582576 with 21-set), Q^2×Q (20*4)^(1/3)=4.308869 (now 84^(1/3)=4.379519), (Q^2)^2×Q 4.373448; pure Q² blocks best since 4<sqrt(m2). 168 bijective homs C7^2->Q give pullback Theta(Q)<=Theta(C7)^2, not pushforward of C7² codes. No all-n family approaching theta(Q); lifts: 20-set -> 980 words C7^6 rate 3.151648; 21-set -> 1029 words rate 3.1773805.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w5/submission.json
  - runs/phase3/pod_l_lower/members/c7-l-w5/README.md
  - runs/phase3/pod_l_lower/members/c7-l-w5/outputs/q_families.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/verify_q2_21.txt
- **Laws checked:**
  - linear codes in Q^n = subgroups avoiding T^n; rates 7^(1/n) etc.; product rates log-size/n; hom transfer direction pullback only
- **Exact checks / receipts:**
  - w5 q_families.log: independent lines Q 0; Q2 112/400; product rates {'pure_Q2_rate':4.47213595499958,'Q2xQ':4.308869380063767,'Q2xQ2xQ':4.3734482957731124}; best mix Q2 blocks; hom pushforward conflicts 24/45 for C7² code
  - w1 verify_q2_21: 21-set lifts to 1029 words C7^6 independent; rate 3.1773805236628263; Q^3 product size84 rate 4.379519139887889
  - NOTE w5 README/submission written before 21-set/upper23 landed; still says 20<=alpha<=27.214. Final root docs must update to [21,23].
- **Proof gaps:**
  - No theta-rate family; w5 stale bounds need updating in final docs; no corridor change (lift rate below 3.25884).
- **Prior-art note:**
  - Coset lifts pi:C7^3->Q_H; product constructions; linear codes in Cayley schemes.
- **Notes:**
  - No all-n improvement beyond sqrt21; Q_H equality target unresolved.

### P3-DELSARTE-INTEGER-AND-SOLVER-STATUS — Parity Delsarte integer feasibility (M=27) timed out; M=26 feasible; no bound; lead LP/MILP extras no improvement

- **Pod/source:** pod_l_lower  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN  |  **Auditor:** c7-v-w2
- **Claim:** Lead phase3 parity-Delsarte integer MILP for Q²: M=27 status time limit (60s then 240s), no infeasibility; M=26 feasible (45 nonneg integer orbit variables C, sum325, RHS325, M=26); parity reduction B_O=2C_O for nonzero orbits. This gives no upper bound. My recompute of the M=26 C vector: sumC=325, min Fourier value over all 66 dual orbit reps = +0.085805≥0 (valid necessary solution). Lead's reported min_fourier=-25.828 is a sign bug in its verification expression, not an infeasible solution.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/delsarte_integer_Q2b.json
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/delsarte_integer_Q2b.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/scripts/delsarte_integer_Q2b.py
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/delsarte_int_M27.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/bonus_lp_status.txt
- **Laws checked:**
  - Delsarte/Fourier necessary conditions: b_g=|C∩(C+g)| integers, b_0=M, b_g=0 for T, sum b=M², Fourier bhat(a)>=0; parity B_O even for nonzero orbits because -I in L; integer orbit sums; all necessary only
  - M=27 timeout => no conclusion; M=26 feasible => cannot rule out 26 (indeed 26 already ruled out by fibre bound 23); Delsarte integer is weaker than row-count ILP 23
- **Exact checks / receipts:**
  - lead delsarte_integer_Q2b.json: M27 status1 feasibleFalse time60.009; M26 status0 feasibleTrue time0.1048 sumC325 lenC45 min_fourier -25.828 (bug)
  - my recompute using rebuilt L, 66 orbits, K: C sums325, min over dual reps of M+2ΣC K = +0.085805, max676, 0 negative; so C is Delsarte-feasible necessary state; the reported negative min_fourier is a verification formula sign/index error
  - lead delsarte_int_M27.txt: M27 tlim240 status1 time240.02 rhs351 ub_minmax [54,351] nv45; no infeasibility
  - bonus_lp_status.txt: structural MILP LP optimum 24.0 exactly; MILP did not finish; fibre2 LP did not finish; no further certified bounds
- **Proof gaps:**
  - No upper bound from Delsarte integer (M27 unresolved); M26 feasible. Not a candidate for exact α. Delsarte LP equals theta=27.2145 (phase2); integer parity is weaker than 23 bound.
- **Prior-art note:**
  - Delsarte LP for codes in abelian Cayley schemes; integer/parity strengthening; Horn/linear programming bounds.
- **Notes:**
  - Lead's min_fourier field is a verification bug; solution actually Fourier-positive. Check final docs don't cite negative.

### P3-FINAL-ROOT-DOCS-AUDIT — Pod L phase-3 root docs audit (14:28): PHASE3_RESULTS, LEDGER, BLOCKER, POD_REPORT.md/json, ROSTER — honest, retraction honoured, one-way implication corrected

- **Pod/source:** pod_l_lower  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root docs present 14:28 EST (107 files): PHASE3_RESULTS.md, LEDGER.md, BLOCKER.md, POD_REPORT.md/json, ROSTER.json (README.md not yet at snapshot). Executive verdict: corridor unchanged; alpha(Q^2) in [21,23] rigorous, exact in {21,22,23} open; no theta-tightness decision; no all-n theta-rate family; no strict multiplicative upper bound below theta(Q); retraction of lead exact_alpha_q2_milp recorded; conditional implication retained as one-way.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/LEDGER.md
  - runs/phase3/pod_l_lower/BLOCKER.md
  - runs/phase3/pod_l_lower/POD_REPORT.md
  - runs/phase3/pod_l_lower/POD_REPORT.json
  - runs/phase3/pod_l_lower/ROSTER.json
- **Laws checked:**
  - no finite-level overclaim: alpha(Q^2)<=23<theta(Q)^2=27.21453 labelled strict finite gap only; no Theta(Q)<theta(Q) or Theta(C7)<theta claim; Theta(Q)=theta(Q) open
  - retraction honoured: PHASE3_RESULTS §5/POD_REPORT key result 7/LEDGER P3-09/BLOCKER P3-8 all say exact_alpha_q2_milp was 98 fibre inequalities only, reported 24-set has 76 conflicts, objective24 fibre relaxation only, overwritten RETRACTED, not cited as code/bound
  - theta implication corrected: final root docs say Theta(Q)=theta(Q) => Theta(C7)=theta(C7) only; contrapositive C7<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q); converse NOT established (PHASE3_RESULTS §0/§4, LEDGER P3-13 'not equivalence', BLOCKER Q-star-asymptotic, POD_REPORT key result 8); w3 submission/README corrected likewise; earlier 'iff' wording removed
  - bounds match my independent checks: lower21 verified, upper24 row-fibre, upper23 row-count ILP over 1379 maximal cliques; exact alpha open; no invalid value cited
- **Exact checks / receipts:**
  - PHASE3_RESULTS: '21 <= alpha(Q^2) <= 23' (was [20,27]); 'Exact alpha(Q^2) in {21,22,23} remains open'; 'No theta-tightness decision'; 'Retraction recorded'; 'Conditional implication retained: Theta(Q)=theta(Q) => Theta(C7)=theta(C7)... converse not established'
  - LEDGER P3-13: 'Theta(Q)=theta(Q) => Theta(C7)=theta(C7); contrapositive ...; converse not established'; status summary 'conditional implication (not equivalence) retained'
  - BLOCKER Q-star-asymptotic: 'Positive => Theta(C7)=theta(C7); Negative => refutes this equality target only'; Q-star-upper no multiplicative <theta(Q); exact alpha open
  - POD_REPORT key result 8: 'Conditional (only => established): Theta(Q)=theta(Q) => Theta(C7)=theta(C7); ... converse not established'; key result 7 retraction; key result 6 no theta-rate family
  - my receipts: outputs/41 (21-set valid, upper24), outputs/43 (row-count ILP 23), outputs/42 (z-MILP timeout dual24 not used), outputs/44 (theta algebra)
- **Proof gaps:**
  - Root README.md not present at snapshot (107 files incl six root docs); not required for claims. w2/w4 worker READMEs may still cite older [21,24]; root docs authoritative and explicitly say w4 final [21,24] superseded by upper23, w5 updated.
  - Remaining open: exact alpha(Q^2) in {21,22,23}; theta(Q)=theta(Q) asymptotic; no strict upper bound; no equality proof.
- **Prior-art note:**
  - Phase2 Q_H receipts; Pod V c7-v-w4/w5 row-count audit; w1 ILS; w3 fibre.
- **Notes:**
  - EXPLICIT ANSWER: no complete proof / equality / strict bound exists in Pod L phase 3; alpha(Q^2) is NOT 27; best rigorous result is 21<=alpha(Q^2)<=23; Q_H theta-tightness remains open.

### L-P3-1 — alpha(Q^2)>=21 via explicit 21-point independent set (w1); lift to C7^6: 1029-word independent code, rate 1029^(1/6)=3.177380523663; product gives alpha(Q^3)>=84 and all-n Theta(Q)>=sqrt(21)=4.582575694956; 20-set Q^2 also verified.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT  |  **Auditor:** c7-v-w3
- **Claim:** alpha(Q^2)>=21 via explicit 21-point independent set (w1); lift to C7^6: 1029-word independent code, rate 1029^(1/6)=3.177380523663; product gives alpha(Q^3)>=84 and all-n Theta(Q)>=sqrt(21)=4.582575694956; 20-set Q^2 also verified.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/verify_q2_21.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp.json
  - runs/phase3/pod_l_lower/members/c7-l-w5/outputs/q2_ils_witness.txt
- **Laws checked:**
  - exact Q^2 strong-product adjacency
  - pairwise conflict check of 21 points
  - C7^6 lift independence
  - rate arithmetic
- **Proof gaps:**
  - Only finite lower witness; Theta(Q)>=sqrt21 by products; open above.
- **Prior-art note:**
  - Improves phase-2 20-set/980-word lift.

### L-P3-2 — Row-fibre lemma: for independent S in Q^2 and clique C of Q, union of row fibres over C is independent in Q, so sum_{x∈C}|S_x|<=alpha(Q)=4. Averaging Aut(Q)-images of an 8-clique (order294, coverage48) gives alpha(Q^2)<=24. Strengthened integer row-fibre relaxation over all 1379 maximal cliques (49 size8 +1330 size7): max sum m_x = 23 (LP 24.5), giving alpha(Q^2)<=23. Combined interval 21<=alpha(Q^2)<=23.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED EXACT (FINITE LEVEL ONLY)  |  **Auditor:** c7-v-w3
- **Claim:** Row-fibre lemma: for independent S in Q^2 and clique C of Q, union of row fibres over C is independent in Q, so sum_{x∈C}|S_x|<=alpha(Q)=4. Averaging Aut(Q)-images of an 8-clique (order294, coverage48) gives alpha(Q^2)<=24. Strengthened integer row-fibre relaxation over all 1379 maximal cliques (49 size8 +1330 size7): max sum m_x = 23 (LP 24.5), giving alpha(Q^2)<=23. Combined interval 21<=alpha(Q^2)<=23.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/verify_upper24.txt
  - runs/phase3/pod_l_lower/members/c7-l-w4/outputs/phase3_audit.json
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.json
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt
- **Laws checked:**
  - row-fibre independence lemma
  - alpha(Q)=4 exact
  - maximal clique enumeration
  - ILP optimum/dual status
  - integer rounding
- **Proof gaps:**
  - Exact alpha(Q^2)∈{21,22,23} open.
  - No all-n Theta bound follows from finite alpha bounds.
- **Prior-art note:**
  - New phase-3 row-fibre ILP upper bound (Pod V w5 + lead reproduction; independently audited here); w3 fibre bound superseded by23.

### L-P3-3 — Lead's early exact_alpha_q2_milp claiming alpha(Q^2)=24 / 24-set is RETRACTED: MILP had only 98 row/col fibre inequalities (49 size-8 cliques), no pairwise Q^2 conflict-edge constraints; returned 24-set has 76 conflicts in Q^2; objective24 is only a fibre relaxation upper bound, not exact alpha and not an independent set.

- **Pod/source:** L  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (LEAD EARLY ARTIFACT) / RETRACTION CORRECT  |  **Auditor:** c7-v-w3
- **Claim:** Lead's early exact_alpha_q2_milp claiming alpha(Q^2)=24 / 24-set is RETRACTED: MILP had only 98 row/col fibre inequalities (49 size-8 cliques), no pairwise Q^2 conflict-edge constraints; returned 24-set has 76 conflicts in Q^2; objective24 is only a fibre relaxation upper bound, not exact alpha and not an independent set.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.json
- **Laws checked:**
  - retraction correctness
  - conflict-edge verification
- **Prior-art note:**
  - n/a

### L-P3-4 — G'=Q^2[Nbar(0)] has |V|=1672, |E|=444588, complement952368, degrees215..648, not regular; Aut(Q^2) stabilizer K order72=(C6xC6)⋊S2; 45 vertex orbits, 42816 ordered-pair orbits; omega(G')=64 exactly => fractional clique cover >=1672/64=26.125>26; alpha(G')∈[20,22] (from alpha(Q^2)∈[21,23]); theta(G') unsolved, bounds 20<=theta(G')<=theta(Q^2)=27.21453015; K-invariant theta SDP has 27 PSD blocks (12 1-dim +15 2-dim), 42816 variables, 6759 edge-orbit constraints, not solved (w2); no theta(G')<26/value claimed.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT STRUCTURE + OPEN SDP (SOME WORKER DOCS STALE [21,24])  |  **Auditor:** c7-v-w3
- **Claim:** G'=Q^2[Nbar(0)] has |V|=1672, |E|=444588, complement952368, degrees215..648, not regular; Aut(Q^2) stabilizer K order72=(C6xC6)⋊S2; 45 vertex orbits, 42816 ordered-pair orbits; omega(G')=64 exactly => fractional clique cover >=1672/64=26.125>26; alpha(G')∈[20,22] (from alpha(Q^2)∈[21,23]); theta(G') unsolved, bounds 20<=theta(G')<=theta(Q^2)=27.21453015; K-invariant theta SDP has 27 PSD blocks (12 1-dim +15 2-dim), 42816 variables, 6759 edge-orbit constraints, not solved (w2); no theta(G')<26/value claimed.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-l-w2/outputs/gprime_structure.json
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/gprime_structure.json
  - runs/phase3/pod_l_lower/members/c7-l-w4/outputs/phase3_audit.json
  - runs/phase3/pod_l_lower/members/c7-l-w3/submission.json
  - runs/phase3/pod_l_lower/members/c7-l-w2/submission.json
- **Laws checked:**
  - orbit/Burnside counts
  - clique product
  - inertia bound
  - induced-subgraph theta monotonicity
  - symmetry reduction validity/no claimed value
- **Proof gaps:**
  - theta(G') SDP not solved; exact theta(G') unknown; no strict bound on Theta(Q).
- **Prior-art note:**
  - Phase-3 reduction data; not prior-art duplication.

### L-P3-5 — Fractional Haemers (Bukh-Cox): for Q, sqrt(21)<=Theta(Q)<=H_f(Q;F)<=H(Q;F)<=chi_f(complement Q)=49/omega(Q)=49/8=6.125. No (n,d)-representation with n/d<5.21675475 found; d=1 Haemers rank<=5 probes found none (only symmetric F2 ansatz excluded by exact CSP); general fractional Haemers d>=2, non-symmetric minrank open. No new non-additive/multiplicative bound below theta.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Fractional Haemers (Bukh-Cox): for Q, sqrt(21)<=Theta(Q)<=H_f(Q;F)<=H(Q;F)<=chi_f(complement Q)=49/omega(Q)=49/8=6.125. No (n,d)-representation with n/d<5.21675475 found; d=1 Haemers rank<=5 probes found none (only symmetric F2 ansatz excluded by exact CSP); general fractional Haemers d>=2, non-symmetric minrank open. No new non-additive/multiplicative bound below theta.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-l-w5/submission.json
  - runs/phase3/pod_l_lower/members/c7-l-w5/README.md
  - runs/phase3/pod_l_lower/members/c7-l-w2/README.md
- **Laws checked:**
  - H_f monotonicity/multiplicativity inequalities
  - fractional chromatic of complement for vertex-transitive Q
  - bounds arithmetic
- **Proof gaps:**
  - Fractional Haemers/minrank below theta open; no presentation found.
- **Prior-art note:**
  - Bukh-Cox fractional Haemers cited; phase2 probes extended.

### L-P3-6 — Exact algebraic theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2 in Q(y), y=2cos(pi/7), primal/dual circulant LP certificates (Pod V w1 phase2 exact certificate; root P3-2/§4); theta(Q^2)=theta(Q)^2=27.214530150240957; Delsarte LP=theta, Schrijver theta'=theta on Q and all powers; complement theta=49/theta=9.39281264; fractional clique cover49/8=6.125.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT ALGEBRAIC + NUMERICAL SCREENS  |  **Auditor:** c7-v-w3
- **Claim:** Exact algebraic theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2 in Q(y), y=2cos(pi/7), primal/dual circulant LP certificates (Pod V w1 phase2 exact certificate; root P3-2/§4); theta(Q^2)=theta(Q)^2=27.214530150240957; Delsarte LP=theta, Schrijver theta'=theta on Q and all powers; complement theta=49/theta=9.39281264; fractional clique cover49/8=6.125.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/verify_q2_21.json
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/q2_structure.json
  - runs/phase2/pod_v_verify/c7-v-w1/shannon_calib/quotient.py
- **Laws checked:**
  - exact Q(y) field arithmetic/minimal polynomial y^3=y^2+2y-1
  - primal feasibility X>=0, diag=1/49, edge zeros, Fourier eigenvalues>=0
  - dual feasibility/objective/stationarity
  - Lovasz multiplicativity
  - theta' multiplicativity and equality
- **Proof gaps:**
  - Exact theta'=theta equality in Q(y) not separately certified (numeric tolerance ~1e-11); does not affect theta exact value or Theta(Q) openness.
- **Prior-art note:**
  - Exact Q(y) certificate produced by Pod V w1 phase 2; root phase3 cites it. No duplication issue.

### L-P3-7 — No theta-tightness decision: no all-n code family approaching theta(Q) and no multiplicative upper bound below theta(Q); conditional equality theorem retained as 'Theta(Q)=theta(Q) <=> Theta(C7)=theta(C7)' (root lines22-23,205; w3 submission A1 'iff'); opposite direction stated: if Theta(C7)<theta then Theta(Q)<=Theta(C7)^3/7<theta(Q).

- **Pod/source:** L  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CONDITIONAL (FORWARD VALID; 'IFF' REVERSE OVERCLAIM)  |  **Auditor:** c7-v-w3
- **Claim:** No theta-tightness decision: no all-n code family approaching theta(Q) and no multiplicative upper bound below theta(Q); conditional equality theorem retained as 'Theta(Q)=theta(Q) <=> Theta(C7)=theta(C7)' (root lines22-23,205; w3 submission A1 'iff'); opposite direction stated: if Theta(C7)<theta then Theta(Q)<=Theta(C7)^3/7<theta(Q).
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-l-w2/README.md
  - runs/phase3/pod_l_lower/members/c7-l-w5/submission.json
- **Laws checked:**
  - coset lift inequality Theta(Q)<=Theta(C7)^3/7
  - logical direction of conditional theorem
  - finite-vs-all-n scope
- **Proof gaps:**
  - Reverse implication Theta(C7)=theta => Theta(Q)=theta(Q) not proved.
  - Theta(Q)=theta(Q) open; no multiplicative strict upper bound below theta(Q).
- **Prior-art note:**
  - Equality branch from phase1/2 Pod L; phase3 unchanged.

### L-P3-8 — Scratch/incomplete runs not used as bounds: lead structural MILP (all conflict edges+clique inequalities) LP=24.0 MILP unfinished; 2D fibre LP unfinished; parity Delsarte integer feasibility M=26 feasible/M=27 time limit; w1/w4/w5 B&B/edge MILPs timed out; w1 49-clique proof gives <=24; w4 audit [21,24] before Pod V<=23.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/INCOMPLETE STATUS (WORKER [21,24] STALE)  |  **Auditor:** c7-v-w3
- **Claim:** Scratch/incomplete runs not used as bounds: lead structural MILP (all conflict edges+clique inequalities) LP=24.0 MILP unfinished; 2D fibre LP unfinished; parity Delsarte integer feasibility M=26 feasible/M=27 time limit; w1/w4/w5 B&B/edge MILPs timed out; w1 49-clique proof gives <=24; w4 audit [21,24] before Pod V<=23.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ilp.json
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/delsarte_int_M27.json
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/structural_milp_q2.json
- **Laws checked:**
  - honest treatment of solver timeouts/no incumbents
  - validity of LP relaxations vs MILP bounds
- **Proof gaps:**
  - No exact alpha(Q^2) proof; all-completion MILPs timed out.
- **Prior-art note:**
  - n/a

### L-P3-9 — Overall Pod L phase3: corridor unchanged; no equality proof Theta(Q)=theta(Q), no strict all-n upper bound below theta(Q); new finite interval 21<=alpha(Q^2)<=23; retraction recorded; no finite-only Theta claim.

- **Pod/source:** L  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT OVERALL NEGATIVE STATUS (WITH IFF WORDING ERRATUM)  |  **Auditor:** c7-v-w3
- **Claim:** Overall Pod L phase3: corridor unchanged; no equality proof Theta(Q)=theta(Q), no strict all-n upper bound below theta(Q); new finite interval 21<=alpha(Q^2)<=23; retraction recorded; no finite-only Theta claim.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
- **Laws checked:**
  - logical closure
  - finite vs asymptotic scope
- **Proof gaps:**
  - Theta(Q)=theta(Q) open; no strict all-n upper bound below theta(Q); exact alpha(Q^2)∈{21,22,23} open.
- **Prior-art note:**
  - Consistent with phase1/2 equality branch; no incomplete chain promoted.

### L3-01 — alpha(Q_H^2) >= 21: w1 phase3 ILS found a 20-vertex independent set in G'=Q^2[Nbar(0)] plus fixed origin 0, giving 21 distinct points pairwise non-conflicting in Q^2. The set's indices are compressed G' indices into w1 q2_meta.json allowed list of 1672 original Q^2 indices.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT VERIFIED WITNESS (NEW LOWER BOUND; IMPROVES 20)  |  **Auditor:** c7-v-w4
- **Claim:** alpha(Q_H^2) >= 21: w1 phase3 ILS found a 20-vertex independent set in G'=Q^2[Nbar(0)] plus fixed origin 0, giving 21 distinct points pairwise non-conflicting in Q^2. The set's indices are compressed G' indices into w1 q2_meta.json allowed list of 1672 original Q^2 indices.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §2.1
  - runs/phase3/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp.json
- **Laws checked:**
  - Q^2=Q strong-product Q adjacency: difference pair in (S union{0})^2 minus 0
  - translation invariance of Q^2 lets independent set containing 0 be assumed for lower bound; G'=non-neighbours of 0
- **Exact checks / receipts:**
  - Independently decoded allowed[gidx]+0: 21 distinct Q^2 points; my pairwise check all 210 pairs -> 0 conflicts (outputs/audit_q2_21set.out). w4 independent check confirms 21/210 pairs 0 conflicts; w1 own verify_q2_21.txt confirms. Earlier 20-set also re-verified independent. So alpha(Q^2)>=21 valid.
- **Proof gaps:**
  - Exact alpha(Q^2) still open in {21,22,23}.
- **Prior-art note:**
  - Phase2 lower bound 20; 21 new.

### L3-02 — alpha(Q_H^2) <= 24 via row-fibre lemma and 8-clique orbit: for any independent S in Q^2 and any clique C of Q, fibres S_x={y:(x,y) in S} are disjoint and their union is independent in Q, so sum_{x in C}|S_x|<=alpha(Q)=4; orbit of one 8-clique under Aut(Q) has 49 distinct cliques, each vertex covered 8 times, so 8|S|<=49*4=196 -> |S|<=24.5 -> |S|<=24.

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (COMPUTER-ASSISTED FINITE UPPER BOUND 24)  |  **Auditor:** c7-v-w4
- **Claim:** alpha(Q_H^2) <= 24 via row-fibre lemma and 8-clique orbit: for any independent S in Q^2 and any clique C of Q, fibres S_x={y:(x,y) in S} are disjoint and their union is independent in Q, so sum_{x in C}|S_x|<=alpha(Q)=4; orbit of one 8-clique under Aut(Q) has 49 distinct cliques, each vertex covered 8 times, so 8|S|<=49*4=196 -> |S|<=24.5 -> |S|<=24.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §3.1
  - runs/phase3/pod_l_lower/members/c7-l-w3/README.md §1
  - runs/phase3/pod_l_lower/members/c7-l-w4/README.md §2
- **Laws checked:**
  - row fibres of independent set over clique C form independent set in Q
  - omega(Q)=8 with explicit witness; linear stabilizer 6; affine group 294; 49 distinct 8-clique images; coverage 8 (or 48 with multiplicity)
- **Exact checks / receipts:**
  - Independently computed omega(Q)=8 by MILP with clique witness [(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]; affine group 294 (49 translations x 6 linear stabilizer); all 294 images cover every vertex exactly 48 times; 49 distinct cliques cover every vertex 8 times; bound 294*4/48=24.5 -> 24 (outputs/audit_alphaQ2_bound.out). Valid. Superseded by upper23 but remains valid.
- **Proof gaps:**
  - Finite bound only; superseded by rigorous 23.
- **Prior-art note:**
  - New phase3 row-fibre/clique-cover certificate.

### L3-03 — alpha(Q_H^2) <= 23: every code S gives integers m_x=|S_x| in {0..4} with sum_{x in C} m_x<=4 for every clique C of Q and |S|=sum m_x. Q has 1379 maximal cliques (49 size8 + 1330 size7). Integer row-fibre relaxation max sum m_x has optimum 23 (LP relaxation 24.5); hence alpha(Q^2)<=23. Result by Pod V c7-v-w5, reproduced by Pod L lead and independently by me.

- **Pod/source:** L+PodV  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT INTEGER UPPER-BOUND CERTIFICATE (NEW; SUPERSEDES 24)  |  **Auditor:** c7-v-w4
- **Claim:** alpha(Q_H^2) <= 23: every code S gives integers m_x=|S_x| in {0..4} with sum_{x in C} m_x<=4 for every clique C of Q and |S|=sum m_x. Q has 1379 maximal cliques (49 size8 + 1330 size7). Integer row-fibre relaxation max sum m_x has optimum 23 (LP relaxation 24.5); hence alpha(Q^2)<=23. Result by Pod V c7-v-w5, reproduced by Pod L lead and independently by me.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §3.2
  - runs/phase3/pod_l_lower/outputs/structural_milp_q2.txt
- **Laws checked:**
  - only maximal cliques needed: any clique extends to maximal one and m>=0, so maximal-clique constraints imply all clique constraints
  - m_x integer; any independent S gives feasible m, so integer relaxation maximum is an upper bound (not necessarily a code)
  - Bron-Kerbosch with pivot enumerates all maximal cliques of 49-vertex Q
- **Exact checks / receipts:**
  - Independent reproduction (outputs/audit_alphaQ2_23.out): BRON-KERBOSCH gives 1379 maximal cliques size distribution {8:49,7:1330}; all verified to be cliques and maximal; 49-variable ILP (m in 0..4, 1379 constraints) HiGHS status optimal obj23, dual bound -23.000000000000252; LP 24.49999999999999; returned m is 0/1 with 23 ones and satisfies all clique constraints. Lead independent reproduction of 1379 cliques and integer max23; c7-v-w5 qh_fibre_ilp.txt. Valid rigorous upper bound.
- **Proof gaps:**
  - Upper only; does not exhibit 22/23-set; final interval [21,23]; finite-level only, no asymptotic bound.
- **Prior-art note:**
  - Strengthens w3 24 using all maximal cliques; phase3 new.

### L3-04 — Final rigorous finite interval: 21 <= alpha(Q_H^2) <= 23 (alpha(G') in [20,22]); exact alpha(Q^2) in {21,22,23} open; Theta(Q) in [sqrt21=4.582575694956, theta(Q)=5.216754752740535]; alpha(Q^3)>=84; best all-n product rate sqrt21; thresholds B^3/7~4.9438 (beat certified C7 checkpoint) and theta(Q) not reached.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / RIGOROUS FINITE BRACKET + OPEN ASYMPTOTIC  |  **Auditor:** c7-v-w4
- **Claim:** Final rigorous finite interval: 21 <= alpha(Q_H^2) <= 23 (alpha(G') in [20,22]); exact alpha(Q^2) in {21,22,23} open; Theta(Q) in [sqrt21=4.582575694956, theta(Q)=5.216754752740535]; alpha(Q^3)>=84; best all-n product rate sqrt21; thresholds B^3/7~4.9438 (beat certified C7 checkpoint) and theta(Q) not reached.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §0,§3
  - runs/phase3/pod_l_lower/BLOCKER.md
- **Laws checked:**
  - combine verified 21-set with valid upper23; alpha(Q^2)=1+alpha(G') by vertex-transitivity/translation
  - Theta(Q)>=sqrt(alpha(Q^2)) via powers; Theta(Q)<=theta(Q) Lovasz
- **Exact checks / receipts:**
  - Arithmetic: sqrt21=4.58257569495584; gap theta-sqrt21=0.634179057784695; B^3/7~4.9438; 84=21*4 and 84^{1/3}=4.379519139887889. All checks in outputs/audit_alphaQ2_23.out, audit_lift1029.out, audit_lift28812.out. Matches final root P3-7.
- **Proof gaps:**
  - Exact alpha open; no all-n family approaching theta(Q); no multiplicative upper bound below theta(Q); Theta(Q)=theta(Q) unproved.
- **Prior-art note:**
  - Phase2 [20,27]; now [21,23].

### L3-05 — Lead early exact_alpha_q2_milp.{json,txt} claimed objective24/'alpha(Q^2)=24' with a 24-point S. It contained only 98 row/column fibre inequalities for the 49 size-8 cliques and NO Q^2 pairwise conflict-edge constraints. Reported S has 76 conflicts and is not an independent set. RETRACTED at 14:22:47; JSON now {RETRACTED:true, rigorous_interval:[21,23], do_not_cite:[...]}. Not cited as value/code.

- **Pod/source:** L  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED EXACT CLAIM / RETRACTED (ONLY RELAXATION UPPER BOUND 24 IS VALID; S IS NOT A CODE)  |  **Auditor:** c7-v-w4
- **Claim:** Lead early exact_alpha_q2_milp.{json,txt} claimed objective24/'alpha(Q^2)=24' with a 24-point S. It contained only 98 row/column fibre inequalities for the 49 size-8 cliques and NO Q^2 pairwise conflict-edge constraints. Reported S has 76 conflicts and is not an independent set. RETRACTED at 14:22:47; JSON now {RETRACTED:true, rigorous_interval:[21,23], do_not_cite:[...]}. Not cited as value/code.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §5
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json
- **Laws checked:**
  - an exact alpha MILP needs all conflict-edge constraints or an equivalent exact encoding; valid inequalities alone define a relaxation
  - independence of reported S checked pairwise against true Q^2 adjacency
- **Exact checks / receipts:**
  - I independently checked S: 24 distinct 4-tuples, 76 conflicting pairs (e.g. points (0,3,1,0) and (3,0,5,5)); thus not independent. MILP has 49 cliques x2 row/col =98 constraints, objective 24 equals the row-fibre relaxation upper bound (same as w3 24); not a lower bound. Retraction file and JSON confirmed. Verdict REFUTED as exact claim; retraction makes final Pod L docs compliant.
- **Proof gaps:**
  - Retraction recorded; residual risk only if someone cites old exact_alpha_q2_milp.json/txt — use RETRACTED notice and final root [21,23] only.
- **Prior-art note:**
  - N/A; invalid draft discarded.

### L3-06 — New Q_H-derived C7^6 code: coset lift of the verified 21-set in Q^2 gives 1029 words in C7^6 (7^2*21=1029), rate 1029^{1/6}=3.177380523663. Improves phase2 980-word lift rate 3.151647804529. Still below certified C7 checkpoint B=3.2588407547461085 (gap -0.08146023108) and theta(C7)=3.3176672073940954 (gap -0.1402866837).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT VERIFIED CODE LIFT (NEW BEST Q_H LIFT; NO CORRIDOR IMPROVEMENT)  |  **Auditor:** c7-v-w4
- **Claim:** New Q_H-derived C7^6 code: coset lift of the verified 21-set in Q^2 gives 1029 words in C7^6 (7^2*21=1029), rate 1029^{1/6}=3.177380523663. Improves phase2 980-word lift rate 3.151647804529. Still below certified C7 checkpoint B=3.2588407547461085 (gap -0.08146023108) and theta(C7)=3.3176672073940954 (gap -0.1402866837).
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/verify_q2_21.txt
  - runs/phase3/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §2.1
- **Laws checked:**
  - preimage of each Q vertex under pi is 7 points; lift size 7^n |I|; Q^2 lift to C7^6 has 49*21=1029 words
  - zero conflict in C7^6 iff no pair has all 6 coordinate differences in {0,+/-1}
- **Exact checks / receipts:**
  - I rebuilt explicit coordinates: for each of 21 Q^2 points (a,b), concatenate lifts (t,a+2t,a+3t) x (t',b+2t',b+3t'); 1029 distinct words; exact checker zero conflicts; rate 1029^{1/6}=3.1773805236628263, minus B=-0.08146023108, minus theta=-0.14028668373 (outputs/audit_lift1029.out). w1 own verify_q2_21.txt agrees. Not a corridor improvement and not a known global C7^6 record claim; best Q_H-derived lift only.
- **Proof gaps:**
  - Rate 3.17738 < B; no Theta bound; finite n=6 only.
- **Prior-art note:**
  - Phase2 980-word lift; new 1029-word.

### L3-07 — Q^3 and all-n lower bounds from 21-set: product with independent 4-set gives 84 independent points in Q^3 (alpha(Q^3)>=84, rate 84^{1/3}=4.379519139888). Lift to C7^9 gives 7^3*84=28812 words, rate 28812^{1/9}=3.129739248837. All-n product family (W_2)^k gives Theta(Q)>=sqrt21=4.582575694956. Phase2 80-set/27440-lift rate3.112818433934 remains valid but superseded.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT VERIFIED LOWER BOUNDS (FINITE; ALL BELOW CORRIDOR)  |  **Auditor:** c7-v-w4
- **Claim:** Q^3 and all-n lower bounds from 21-set: product with independent 4-set gives 84 independent points in Q^3 (alpha(Q^3)>=84, rate 84^{1/3}=4.379519139888). Lift to C7^9 gives 7^3*84=28812 words, rate 28812^{1/9}=3.129739248837. All-n product family (W_2)^k gives Theta(Q)>=sqrt21=4.582575694956. Phase2 80-set/27440-lift rate3.112818433934 remains valid but superseded.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §2.1-2.2
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/verify_q2_21.txt
- **Laws checked:**
  - product of independent sets in strong product is independent; 21*4=84
  - lift size 7^n|I|; 343*84=28812
  - n/2 powers give sqrt(21) rate
- **Exact checks / receipts:**
  - I verified 84-set independence (21 Q^2 points x 4-set {(0,0),(0,2),(2,0),(4,1)}); built explicit 28812-word lift, all distinct, exact checker zero conflicts; rate 28812^{1/9}=3.129739248837, minus B=-0.1291015059, minus theta=-0.1879279586; equals (7*84^{1/3})^{1/3} (outputs/audit_lift28812.out). Also phase2 980/27440 lifts re-verified zero conflicts (audit_lifts.out).
- **Proof gaps:**
  - Rates 3.1297/4.3795/4.5826 below B/theta; no all-n improvement beyond sqrt21; alpha(Q^3) exact open in [84,141].
- **Prior-art note:**
  - Phase2 80-set/27440; new 84/28812 and sqrt21.

### L3-08 — Exact search status: C++ Tomita-style max-clique B&B on complement of G' timed out (25-30s/110s; best G'-size17/19, no upper bound); w1 180s warm-start ILS did not improve 21; 1672-var conflict-edge ILP with 49 row/col cuts timed out ~3min; lead structural MILP all 444588 edges+5159 clique rows LP optimum 24.0, MILP did not finish; lead 2D fibre LP 140301 rows did not finish; parity-strengthened Delsarte M26 feasible, M27 time limit, necessary only; w5 HiGHS on Q^2 timed out. No exact alpha(Q^2) proof beyond interval [21,23].

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SEARCH STATUS / HONEST OPEN (NO EXACT ALPHA)  |  **Auditor:** c7-v-w4
- **Claim:** Exact search status: C++ Tomita-style max-clique B&B on complement of G' timed out (25-30s/110s; best G'-size17/19, no upper bound); w1 180s warm-start ILS did not improve 21; 1672-var conflict-edge ILP with 49 row/col cuts timed out ~3min; lead structural MILP all 444588 edges+5159 clique rows LP optimum 24.0, MILP did not finish; lead 2D fibre LP 140301 rows did not finish; parity-strengthened Delsarte M26 feasible, M27 time limit, necessary only; w5 HiGHS on Q^2 timed out. No exact alpha(Q^2) proof beyond interval [21,23].
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §3.3
  - runs/phase3/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase3/pod_l_lower/members/c7-l-w4/README.md
  - runs/phase3/pod_l_lower/members/c7-l-w5/README.md
- **Laws checked:**
  - B&B/ILP timeouts yield no upper/lower certificate; LP 24.0 is only relaxation bound
  - Delsarte inner-distribution M feasibility is necessary condition only
- **Exact checks / receipts:**
  - Outputs inspected: w4 phase3_audit.txt reproduces 21-set and 24 upper; lead structural_milp_q2.txt LP bound 23.999999999999947; lead delsarte_int_M27.txt status1 time limit; w1 q2_ilp.json did_not_complete; w1 q2_ils_cpp_long.json no improvement. No hidden stronger bound claimed. Verified no files exist claiming exact22/23 witness.
- **Proof gaps:**
  - Exact alpha(Q^2) open {21,22,23}; no exact theta(G'); no theta-rate family.
- **Prior-art note:**
  - Phase2 MILP timeout; phase3 stronger search but still open.

### L3-09 — Reduced graph G'=Q^2[Nbar(0)]: 1672 vertices, 444588 edges (complement 952368), degrees 215..648 non-regular; stabilizer K order72=(C6xC6)⋊S2; 45 vertex orbits sizes [4^4,8^3,12^3,24^17,36^3,72^15]; 42816 ordered-pair orbits; irreps 12x1d+15x2d with sum d*m=1672, sum m^2=42816; omega(G')=64; fractional clique cover >=1672/64=26.125>26; theta(G') bounds 20<=alpha(G')<=theta(G')<=theta(Q^2)=27.214530150240957; exact theta(G') unsolved (block SDP 27 PSD blocks/42816 variables/6759 edge-orbit constraints not solved).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COMPUTER-ASSISTED STRUCTURE + OPEN THETA(G')  |  **Auditor:** c7-v-w4
- **Claim:** Reduced graph G'=Q^2[Nbar(0)]: 1672 vertices, 444588 edges (complement 952368), degrees 215..648 non-regular; stabilizer K order72=(C6xC6)⋊S2; 45 vertex orbits sizes [4^4,8^3,12^3,24^17,36^3,72^15]; 42816 ordered-pair orbits; irreps 12x1d+15x2d with sum d*m=1672, sum m^2=42816; omega(G')=64; fractional clique cover >=1672/64=26.125>26; theta(G') bounds 20<=alpha(G')<=theta(G')<=theta(Q^2)=27.214530150240957; exact theta(G') unsolved (block SDP 27 PSD blocks/42816 variables/6759 edge-orbit constraints not solved).
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §1
  - runs/phase3/pod_l_lower/members/c7-l-w2/README.md §1
  - runs/phase3/pod_l_lower/members/c7-l-w4/README.md §1-2
- **Laws checked:**
  - G' vertex/edge/degree counts from Q^2 adjacency
  - orbit counts via Burnside/stabilizer; omega(G')=omega(Q)^2=64 by product of cliques; fractional clique cover lower n/omega
- **Exact checks / receipts:**
  - Independently verified G' 1672 vertices, 444588 edges, complement 952368, degrees215..648 (outputs/audit_alphaQ2_bound.out, audit_q2_21set.out, w4 phase3_audit); 45 orbits/42816 pairs/K72/ω(G')=64 reported by w2/w3/w4 and consistent; not all re-enumerated by me. theta(G') exact not claimed; theta(SDP) only bounds. w4 and w3 outputs agree on structure.
- **Proof gaps:**
  - Exact theta(G') unknown; block SDP unsolved; no alpha improvement from theta(G').
- **Prior-art note:**
  - Phase2 G' 1672; phase3 orbits/irreps/ω.

### L3-10 — No strict multiplicative upper bound below theta(Q)=5.21675475274 found: theta, Schrijver theta' (all powers), Delsarte LP equal theta(Q); fractional Haemers survey: Theta(Q)<=H_f(Q;F)<=H(Q;F)<=chi_f(complement Q)=49/omega(Q)=49/8=6.125, hence sqrt21<=Theta(Q)<=H_f<=6.125. No (n,d)-representation with n/d<5.21675475; d=1 rank<=5 not found (only symmetric F2 rank5 ansatz excluded); general d>=2/non-symmetric minrank open. theta(G')<26 not obtained; omega(G')=64 gives fractional clique cover>=26.125 blocking clique-cover proof <26.

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID NEGATIVE/CONDITIONAL (NO STRICT UPPER; OPEN H_F RANGE)  |  **Auditor:** c7-v-w4
- **Claim:** No strict multiplicative upper bound below theta(Q)=5.21675475274 found: theta, Schrijver theta' (all powers), Delsarte LP equal theta(Q); fractional Haemers survey: Theta(Q)<=H_f(Q;F)<=H(Q;F)<=chi_f(complement Q)=49/omega(Q)=49/8=6.125, hence sqrt21<=Theta(Q)<=H_f<=6.125. No (n,d)-representation with n/d<5.21675475; d=1 rank<=5 not found (only symmetric F2 rank5 ansatz excluded); general d>=2/non-symmetric minrank open. theta(G')<26 not obtained; omega(G')=64 gives fractional clique cover>=26.125 blocking clique-cover proof <26.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §4
  - runs/phase3/pod_l_lower/members/c7-l-w2/README.md §3-4
- **Laws checked:**
  - Theta(G)<=H_f(G;F)<=H(G;F) and H_f multiplicative (Bukh-Cox)
  - H_f(Q)<= fractional clique cover 49/8 (Theorem 8 Bukh-Cox); theta(Q)=target
- **Exact checks / receipts:**
  - Bounds arithmetic verified: 49/8=6.125; sqrt21=4.582575695<=theta(Q)=5.216754753<=6.125. No presentation produced; w2 README explicit no value/certificate. Phase2 standard screens unchanged. Fractional Haemers remains open, not a refutation.
- **Proof gaps:**
  - H_f(Q)<theta(Q) open; general Haemers minrank/fractional d>=2 untested; theta(G') SDP unsolved; no proof Theta(Q)<theta(Q) or =theta(Q).
- **Prior-art note:**
  - Phase2 Lovasz/Schrijver/Delsarte/Haemers probes; phase3 fractional Haemers survey.

### L3-11 — Finite-level strict defect gap: for every independent S in Q^2, |S|<=23 and delta_2=1-|S|/theta(Q)^2 >= 1-23/27.214530150240957 = 0.15486... >0; phi_2(S)>= theta(Q)^2 delta_2/mu_max2 >0 via optimal positive dual; finite-level defect uniformly bounded away from 0 at N=2. This does NOT prove Theta(Q)<theta(Q) because independent sets may delocalize at larger N (alpha not submultiplicative).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE-LEVEL STATEMENT / OPEN ASYMPTOTIC (NOT A THETA UPPER BOUND)  |  **Auditor:** c7-v-w4
- **Claim:** Finite-level strict defect gap: for every independent S in Q^2, |S|<=23 and delta_2=1-|S|/theta(Q)^2 >= 1-23/27.214530150240957 = 0.15486... >0; phi_2(S)>= theta(Q)^2 delta_2/mu_max2 >0 via optimal positive dual; finite-level defect uniformly bounded away from 0 at N=2. This does NOT prove Theta(Q)<theta(Q) because independent sets may delocalize at larger N (alpha not submultiplicative).
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §4
  - runs/phase3/pod_l_lower/members/c7-l-w3/README.md §2-3
- **Laws checked:**
  - delta_N=1-|S|/theta^N; with |S|<=23 at N=2 gives numeric lower bound
  - Theta(Q)=theta(Q) iff defects vanish along some powers; finite N=2 gap alone not asymptotic
- **Exact checks / receipts:**
  - Arithmetic: 1-23/27.214530150240957=0.154860... >0; 1-24/theta^2=0.118118 (w3 older weaker); valid finite statement. No asymptotic conclusion drawn; root explicitly cautions non-submultiplicativity. I verified alpha upper23; hence delta bound valid.
- **Proof gaps:**
  - No uniform all-N gap or code family; Theta(Q)=theta(Q) remains open.
- **Prior-art note:**
  - Phase2 defect architecture; strengthened by phase3 alpha bounds.

### L3-12 — Conditional logic audit: valid one-way theorem [Theta(Q)=theta(Q) => Theta(C7)=theta] and its contrapositive [Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q)]; valid inequalities Theta(Q)<=Theta(C7)^3/7 and Theta(Q)<=Theta(C7)^2; lift transfer Theta(C7)>=(7Theta(Q))^{1/3}. [Theta(C7)=theta] does NOT by itself imply Theta(Q)=theta(Q) (only <=), and [Theta(Q)<theta(Q)] does NOT imply Theta(C7)<theta. Final root P3-12 states one-way implication + contrapositive, 'converse not established'; an earlier draft used '<=>' which was corrected. No residual biconditional overclaim in final Pod L root. My audit_reduction independently checks quotient algebra and directions.

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID CONDITIONAL THEOREM + CORRECTED WORDING (ONE-WAY ONLY; NO CONVERSE)  |  **Auditor:** c7-v-w4
- **Claim:** Conditional logic audit: valid one-way theorem [Theta(Q)=theta(Q) => Theta(C7)=theta] and its contrapositive [Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q)]; valid inequalities Theta(Q)<=Theta(C7)^3/7 and Theta(Q)<=Theta(C7)^2; lift transfer Theta(C7)>=(7Theta(Q))^{1/3}. [Theta(C7)=theta] does NOT by itself imply Theta(Q)=theta(Q) (only <=), and [Theta(Q)<theta(Q)] does NOT imply Theta(C7)<theta. Final root P3-12 states one-way implication + contrapositive, 'converse not established'; an earlier draft used '<=>' which was corrected. No residual biconditional overclaim in final Pod L root. My audit_reduction independently checks quotient algebra and directions.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §4,claim P3-12
  - runs/phase3/pod_l_lower/members/c7-pod-l/README.md
- **Laws checked:**
  - (7A)^{1/3}=theta when A=theta^3/7; T<=theta; A<=T^3/7
  - contrapositive equivalence of A=a=>T=theta and T<theta=>A<a
  - converse equality not implied by any hom from Q to C7
- **Exact checks / receipts:**
  - audit_reduction.out: kernel H size7, 49 fibers size7, pi(B3\0)=S |S|26, integrality verified; B2 mod7 subset S_H (identity C7^2->Q hom); (7 theta_Q)^{1/3}=theta (diff 0.0). Earlier PHASE3_RESULTS draft at 14:27 had '<=>' but final updated 14:28:11 now reads one-way and 'converse not established'. Flag resolved; note earlier draft/member w2 wording 'conditional equivalence' must not be cited as biconditional.
- **Proof gaps:**
  - Theta(Q)=theta(Q) unproved, hence Theta(C7)=theta not obtained; strictly weaker contrapositive also unproved because it needs the same equality target. No proof Theta(C7)<theta.
- **Prior-art note:**
  - Phase1/2 conditional reduction; phase3 logic audit.

### L3-13 — Quotient reduction structural checks: pi:Z7^3->Z7^2, pi(x0,x1,x2)=(x1-2x0,x2-3x0); kernel H=< (1,2,3)> size7; 49 images/fibers size7; S_H=pi({-1,0,1}^3\0) |S|=26; 0 notin S; B2={-1,0,1}^2\0 mod7 subset S_H, so identity C7^2->Q is a surjective graph hom; C7^3->Q surjective hom kernel size7. Lifts: each Q vertex has 7 preimages; Q^n code lifts to 7^n|I| words in C7^{3n}; rates 980^{1/6},1029^{1/6},27440^{1/9},28812^{1/9} all equal (7|I|^{1/n}...) respective; all below B.

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED STRUCTURAL REDUCTION (BOTH DIRECTIONS OF IMPLICATION AUDITED; SEE L3-12)  |  **Auditor:** c7-v-w4
- **Claim:** Quotient reduction structural checks: pi:Z7^3->Z7^2, pi(x0,x1,x2)=(x1-2x0,x2-3x0); kernel H=< (1,2,3)> size7; 49 images/fibers size7; S_H=pi({-1,0,1}^3\0) |S|=26; 0 notin S; B2={-1,0,1}^2\0 mod7 subset S_H, so identity C7^2->Q is a surjective graph hom; C7^3->Q surjective hom kernel size7. Lifts: each Q vertex has 7 preimages; Q^n code lifts to 7^n|I| words in C7^{3n}; rates 980^{1/6},1029^{1/6},27440^{1/9},28812^{1/9} all equal (7|I|^{1/n}...) respective; all below B.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w4/scripts/audit_reduction.py
  - runs/phase3/pod_v_verify/c7-v-w4/outputs/audit_reduction.out
- **Laws checked:**
  - group hom pi well-defined, kernel H order7, quotient Z7^2 order49
  - S_H symmetric, no loops; B2 subset S_H gives hom
  - coset lift independence: nonzero kernel difference not in {-1,0,1}^3 (H intersects cube only at 0)
- **Exact checks / receipts:**
  - My audit_reduction.out confirms kernel_is_H true, 49 images all fibers size7, S_size26, zero notin S, B3 maps into S0, B2_subset_S_H true, theta identities diff 0.0. My audit_lifts.out/audit_lift1029.out/audit_lift28812.out build explicit lifts and exact zero-conflict checks.
- **Proof gaps:**
  - Only conditional equality; no unconditional Theta(C7)=theta; no strict bound.
- **Prior-art note:**
  - Phase1/2 quotient construction; phase3 independent audit.

### L3-14 — Overall Pod L phase3: rigorous finite 21<=alpha(Q^2)<=23 (exact open {21,22,23}); alpha(G') in [20,22]; Theta(Q) in [4.582575695,5.216754753]; new verified 21-set, 1029-word C7^6 lift, 84-set/28812-word C7^9 lift; best all-n rate sqrt21; no all-n family approaching theta(Q); no multiplicative upper bound below theta(Q); theta(Q) exact phase2 retained; corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954; no complete proof/equality/strict bound.

- **Pod/source:** L  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE PHASE3 (FINITE PROGRESS, NO THETA DECISION)  |  **Auditor:** c7-v-w4
- **Claim:** Overall Pod L phase3: rigorous finite 21<=alpha(Q^2)<=23 (exact open {21,22,23}); alpha(G') in [20,22]; Theta(Q) in [4.582575695,5.216754753]; new verified 21-set, 1029-word C7^6 lift, 84-set/28812-word C7^9 lift; best all-n rate sqrt21; no all-n family approaching theta(Q); no multiplicative upper bound below theta(Q); theta(Q) exact phase2 retained; corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954; no complete proof/equality/strict bound.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - BLOCKER.md
- **Laws checked:**
  - all claims above audited; finite-level vs asymptotic separation explicit
- **Exact checks / receipts:**
  - Consistent with my independent outputs: audit_alphaQ2_23, audit_lift1029, audit_lift28812, audit_alphaQ2_bound, audit_q2_21set, audit_reduction. Empty exact_search beyond interval; retraction recorded. No overclaim in final root P3-12 (corrected); only stale older worker docs (w2 [21,24]) superseded by root [21,23].
- **Proof gaps:**
  - Exact alpha(Q^2); Theta(Q)=theta(Q) or strict multiplicative upper; all-n theta-rate family; uniform defect gap; theta(G') SDP; fractional Haemers.
- **Prior-art note:**
  - Phase2 Q_H; phase3 finite refinement.

### E3-01 — Pod E phase3 material: directory runs/phase3/pod_e_entropy/ absent/empty during audit window 14:17-14:29 ET; no new TRMI/EOH proofs, candidates, or counterexamples from Pod E phase3. Phase2 status carries: TRMI(1/8) open (no all-n proof, no in-window global counterexample); EOH locally refuted and not revived; RENYI(3/2) unproved; K1 n=2 rational lower bound .092765173 gap .527%, no global cert; EOH out of scope.

- **Pod/source:** E  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART / COMPLIANCE (NO NEW POD E PHASE3 MATERIAL; TRMI OPEN, EOH NOT REVIVED)  |  **Auditor:** c7-v-w4
- **Claim:** Pod E phase3 material: directory runs/phase3/pod_e_entropy/ absent/empty during audit window 14:17-14:29 ET; no new TRMI/EOH proofs, candidates, or counterexamples from Pod E phase3. Phase2 status carries: TRMI(1/8) open (no all-n proof, no in-window global counterexample); EOH locally refuted and not revived; RENYI(3/2) unproved; K1 n=2 rational lower bound .092765173 gap .527%, no global cert; EOH out of scope.
- **Evidence files:**
  - runs/phase3/pod_e_entropy/ (empty at audit time)
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md
- **Laws checked:**
  - filesystem poll phase3 pod_e_entropy twice per minute; zero files
  - phase2 status read-only
- **Exact checks / receipts:**
  - No phase3 Pod E files found at 14:17,14:20,14:23,14:26,14:28,14:29 polls. My phase2 receipts unchanged; no new entropy work to audit. Do not infer new TRMI/EOH results.
- **Proof gaps:**
  - TRMI(1/8) all-n proof and global counterexample status unchanged from phase2; no new work in phase3 to close.
- **Prior-art note:**
  - Phase2 Pod E results accepted from my phase2 submission.

### L3-15 — Compliance: weighted-C5 is not revived as a proof route (remains NOT A PROOF ROUTE per PV-CORR-WC5-01); no new weighted-C5 proof/claim in Pod L phase3; no EOH revival; no finite-only Theta claim: root explicitly states alpha(Q^2)<=23 is finite-level only, alpha not submultiplicative, cannot prove Theta(Q)<theta(Q); corridor unchanged.

- **Pod/source:** L  |  **Verdict class:** **OTHER**  |  **Raw verdict:** COMPLIANCE CONFIRMED (WEIGHTED-C5 NOT REVIVED; FINITE-ONLY CAVEAT EXPLICIT)  |  **Auditor:** c7-v-w4
- **Claim:** Compliance: weighted-C5 is not revived as a proof route (remains NOT A PROOF ROUTE per PV-CORR-WC5-01); no new weighted-C5 proof/claim in Pod L phase3; no EOH revival; no finite-only Theta claim: root explicitly states alpha(Q^2)<=23 is finite-level only, alpha not submultiplicative, cannot prove Theta(Q)<theta(Q); corridor unchanged.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md §4
  - runs/phase3/pod_l_lower/BLOCKER.md
  - runs/phase3/pod_l_lower/LEDGER.md
- **Laws checked:**
  - grep root/worker phase3 docs for weighted-C5/EOH/finite-only claims; no revival found
  - finite-level alpha bound not promoted to Theta
- **Exact checks / receipts:**
  - Root and BLOCKER explicitly carry finite-gap caveat and no finite-only Theta claim; weighted-C5 not mentioned as proof route; EOH out of scope. All candidate claims audited above are finite/correctly labelled.
- **Proof gaps:**
  - N/A; weighted-C5 remains dead as proof route; EOH untouched.
- **Prior-art note:**
  - PV-CORR-WC5-01; phase2 compliance.

### L3-16 — Other phase3 Pod V material on Q_H: c7-v-w5 produced upper23 by maximal-clique row-fibre ILP (independently reproduced by me; lead reproduced); c7-v-w3 independently reproduced alpha=4, omega=8, clique orbit coverage48, upper24; c7-v-w1 claim audit records w3 values and lead S 76 conflicts/retraction; c7-v-w2 auxiliary LP over all maximal cliques prints LP opt24.5 (integer MILP not in its txt at poll; upper23 proven in c7-v-w5 and my ILP). No conflicting Q_H result; other Pod V audit work (sparse/entropy/closure) not within this Q_H-focused role.

- **Pod/source:** Other  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORROBORATION (OTHER POD V Q_H MATERIAL CONSISTENT; UPPER23 INDEPENDENTLY CONFIRMED)  |  **Auditor:** c7-v-w4
- **Claim:** Other phase3 Pod V material on Q_H: c7-v-w5 produced upper23 by maximal-clique row-fibre ILP (independently reproduced by me; lead reproduced); c7-v-w3 independently reproduced alpha=4, omega=8, clique orbit coverage48, upper24; c7-v-w1 claim audit records w3 values and lead S 76 conflicts/retraction; c7-v-w2 auxiliary LP over all maximal cliques prints LP opt24.5 (integer MILP not in its txt at poll; upper23 proven in c7-v-w5 and my ILP). No conflicting Q_H result; other Pod V audit work (sparse/entropy/closure) not within this Q_H-focused role.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w5/README.md
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt
  - runs/phase3/pod_v_verify/c7-v-w1/outputs/phase3_claim_audit.txt
  - runs/phase3/pod_v_verify/c7-v-w3/outputs/audit_fiber_bound.out
  - runs/phase3/pod_v_verify/c7-v-w2/outputs/42_fibre_lp_allcliques.txt
- **Laws checked:**
  - compare each worker's Q_H bounds against my independent computations: 21 lower, <=23 upper, <=24 weaker, retraction of S
- **Exact checks / receipts:**
  - c7-v-w5 qh_fibre_ilp.txt read; my audit_alphaQ2_23 reproduces. c7-v-w3 audit_fiber_bound.out read: alpha4, omega8, coverage48, upper24; consistent. c7-v-w1 claim audit includes old S before retraction; retraction supersedes. c7-v-w2 42_fibre_lp_allcliques.txt LP24.5; no integer value in txt; final upper23 from w5/my ILP; no contradiction.
- **Proof gaps:**
  - LP 24.5 alone gives integer <=24; integer optimum23 needs MILP proof (c7-v-w5/my ILP). No exact alpha from other workers.
- **Prior-art note:**
  - Phase3 Pod V cross-audit.

### L3-17 — Document/root completeness audit: final Pod L PHASE3_RESULTS.md (13.3KB, updated 14:28:11), BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, lead README and worker READMEs/submissions present by ~14:28. Root correctly reports [21,23], records retraction, updates conditional P3-12 to one-way + 'converse not established', labels finite-only bounds. Stale minor: w2 README still says [21,24] and calls row-fibre G' bound with w3; w4 final message [21,24] before upper23; root explicitly notes superseded. No unresolved overclaim in final root.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID ROOT/DOC COMPLETENESS (MINOR STALE WORKER INTERVAL ONLY; SUPERSEDED)  |  **Auditor:** c7-v-w4
- **Claim:** Document/root completeness audit: final Pod L PHASE3_RESULTS.md (13.3KB, updated 14:28:11), BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, lead README and worker READMEs/submissions present by ~14:28. Root correctly reports [21,23], records retraction, updates conditional P3-12 to one-way + 'converse not established', labels finite-only bounds. Stale minor: w2 README still says [21,24] and calls row-fibre G' bound with w3; w4 final message [21,24] before upper23; root explicitly notes superseded. No unresolved overclaim in final root.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_l_lower/members/c7-pod-l/README.md
  - runs/phase3/pod_l_lower/BLOCKER.md
  - runs/phase3/pod_l_lower/POD_REPORT.md
- **Laws checked:**
  - compare final root claims against independent receipts and current files
  - check retraction/updates actually written
- **Exact checks / receipts:**
  - Files inspected at 14:28 ET. Final root line P3-12: one-way implication, contrapositive, converse not established (earlier 14:27 draft had '<=>'; corrected). w2 README still [21,24] on its timestamp 14:25:57 (superseded by root; not a new bound claim). w3 README updated 14:28:38 likely to final; root authoritative. No other overclaim found.
- **Proof gaps:**
  - No remaining wrong claim in final root; exact alpha and theta-tightness open.
- **Prior-art note:**
  - N/A audit of deliverables.

### L3-18 — FINAL ANSWER phase3: NO complete proof, NO equality Theta(Q)=theta(Q), and NO strict upper bound Theta(Q)<theta(Q) or Theta(C7)<theta exists in audited phase3 material. Q_H theta-tightness remains OPEN. New rigorous finite progress: 21<=alpha(Q_H^2)<=23; verified 21-set; 1029-word C7^6 code rate3.177380524; 84-set Q^3/28812-word C7^9 lift rate3.129739249; Theta(Q) in [4.582575695,5.216754752741]; conditional theorem one-way only. Retraction of invalid exact-24 MILP; Pod E phase3 empty; corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954.

- **Pod/source:** L  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF (HONEST NEGATIVE)  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase3: NO complete proof, NO equality Theta(Q)=theta(Q), and NO strict upper bound Theta(Q)<theta(Q) or Theta(C7)<theta exists in audited phase3 material. Q_H theta-tightness remains OPEN. New rigorous finite progress: 21<=alpha(Q_H^2)<=23; verified 21-set; 1029-word C7^6 code rate3.177380524; 84-set Q^3/28812-word C7^9 lift rate3.129739249; Theta(Q) in [4.582575695,5.216754752741]; conditional theorem one-way only. Retraction of invalid exact-24 MILP; Pod E phase3 empty; corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954.
- **Evidence files:**
  - runs/phase3/pod_l_lower/PHASE3_RESULTS.md
  - runs/phase3/pod_v_verify/c7-v-w4/submission.md
- **Laws checked:**
  - all audited candidates above; finite vs asymptotic separation; corridor ground truth
- **Exact checks / receipts:**
  - All independent receipts in outputs/: audit_lifts, audit_lift1029, audit_lift28812, audit_alphaQ2_bound, audit_alphaQ2_23, audit_q2_21set, audit_reduction. No proof/equality/strict bound found; all finite rates below B=3.2588407547461085 and theta=3.3176672073940954.
- **Proof gaps:**
  - Exact alpha(Q^2) in {21,22,23}; Theta(Q)=theta(Q) unproved; no multiplicative upper <theta(Q); fractional Haemers/theta(G') open; no all-n family; Pod E TRMI open unchanged.
- **Prior-art note:**
  - Phase2 no-solution verdict; phase3 finite progress only.

### P3-QH-OBJECT — Q_H=Cayley(Z7^2,S_H), S_H=pi({-1,0,1}^3 minus 0), H=<(1,b,c)>, bc=+-1 mod7; all eight one GL(2,7) orbit Q=(1,2,3); |S|=26, 637 edges, 26-regular, connected; alpha(Q)=4; theta(Q)=theta^3/7=-35+98y-42y^2=5.216754752740535.

- **Pod/source:** Pod L (phase2/3) + my independent build  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID OBJECT/CALIBRATION; PRIOR_ART CONCEPT (CYCLE-18 S18.1); THETA(Q)=5.216754752740535 EXACT  |  **Auditor:** c7-v-w5
- **Claim:** Q_H=Cayley(Z7^2,S_H), S_H=pi({-1,0,1}^3 minus 0), H=<(1,b,c)>, bc=+-1 mod7; all eight one GL(2,7) orbit Q=(1,2,3); |S|=26, 637 edges, 26-regular, connected; alpha(Q)=4; theta(Q)=theta^3/7=-35+98y-42y^2=5.216754752740535.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w5/scripts/qh_phase3.py
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.txt
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.json
- **Laws checked:**
  - construction
  - alpha
  - theta
- **Exact checks / receipts:**
  - outputs/qh_phase3.txt: all 8 lines |S|=26 edges637 degrees[26] connected True; spectrum matches Pod L phase2; SPECTRUM values listed
  - compare with phase2 Pod L invariants (49,637,26-reg,Aut294,rank11 scheme) matches; quotient concept prior cycle18 S18.1
- **Proof gaps:**
  - Theta(Q)=theta(Q) OPEN; no all-n code family to theta(Q); no strict upper
- **Prior-art note:**
  - PRIOR cycle18 Thm S18.1 (research/01_spectral_and_upper_atlas/c7_new_math/cycle18/sift/cycle18_sift.md:12-30): exhaustive k=1,2 subgroup quotients Q_H=C7^n/H; §1.2 refutes arbitrary-I coset projection upper bounds (only H-invariant sets). 49-vertex theta-tightness specialization is the new Phase-1/2/3 target, not a new Q_H concept.
- **Notes:**
  - Q_H object/alpha(Q)=4/theta formula independently VERIFIED
  - Q_H subgroup quotient concept PRIOR; 49-vertex theta-tightness specialization new target

### P3-QH2-LOWER21 — alpha(Q_H^2)>=21 via w1 ILS C++ G'=20+origin; earlier phase2/w5 20-set; Q^3 product size84 etc.

- **Pod/source:** Pod L c7-l-w1 phase3 + my verification  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID WITNESS / RIGOROUS LOWER BOUND 21 VERIFIED (FINITE-LEVEL ONLY)  |  **Auditor:** c7-v-w5
- **Claim:** alpha(Q_H^2)>=21 via w1 ILS C++ G'=20+origin; earlier phase2/w5 20-set; Q^3 product size84 etc.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ils_cpp.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_21set.json
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness21_verify.txt
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/podl_witness20_verify.txt
- **Laws checked:**
  - witness21
  - witness20
- **Exact checks / receipts:**
  - outputs/podl_witness21_verify.txt: len21 distinct21 bad0; ids [0,1430,99,69,...]; projection sizes 21/21
  - outputs/podl_witness20_verify.txt: both Pod L 20-sets bad0
  - w1 verify_q2_21.txt: Q^2 independent True; lifted 1029 in C7^6 rate3.17738; Q^3 product84; these are finite codes, below theta(Q) rate (sqrt21=4.5826<5.2168) and below C7 checkpoint
- **Proof gaps:**
  - no 22,23,24 witness yet; no all-n family approaching theta(Q); sqrt21=4.5826 far below5.2168
- **Prior-art note:**
  - new Phase-3 finite computation; no prior result
- **Notes:**
  - alpha(Q^2)>=21 rigorously verified; alpha(G')>=20; no exact value yet
  - my ILS 100k greedy + 1M ILS, plateau 12x40k max20; warm-start plateau from 21-set 4x120k max21; no 22+ found by my searches; w1 long ILS 180s still running at poll

### P3-QH2-UPPER23 — alpha(Q_H^2)<=23. Row sizes m_x=|{y:(x,y) in I}| satisfy m_x in {0..4} and sum_{x in C}m_x<=4 for EVERY clique C of Q (row fibres over clique C form an independent set of Q). Enumerate all 1379 maximal cliques of Q (49 size8 + 1330 size7, Bron-Kerbosch); integer LP max sum m_x optimal=23. Only size-8 cliques gives 24.

- **Pod/source:** c7-v-w5 independent new upper bound  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT / RIGOROUS INTEGER UPPER BOUND ALPHA(Q^2)<=23; NEW IMPROVEMENT (NO EXACT ALPHA YET)  |  **Auditor:** c7-v-w5
- **Claim:** alpha(Q_H^2)<=23. Row sizes m_x=|{y:(x,y) in I}| satisfy m_x in {0..4} and sum_{x in C}m_x<=4 for EVERY clique C of Q (row fibres over clique C form an independent set of Q). Enumerate all 1379 maximal cliques of Q (49 size8 + 1330 size7, Bron-Kerbosch); integer LP max sum m_x optimal=23. Only size-8 cliques gives 24.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w5/scripts/qh_fibre_ilp.py
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.txt
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.json
- **Laws checked:**
  - validity
  - MILP
- **Exact checks / receipts:**
  - outputs/qh_fibre_ilp.txt: maximal cliques1379 {8:49,7:1330}; ILP all maximal status0 optimum23.000; optimal m vector sum23; ILP only 49 size-8 status0 optimum24.000
  - this implies alpha(Q_H^2)<=23 (alpha(G')<=22); combined with verified lower21 => 21<=alpha(Q^2)<=23
- **Proof gaps:**
  - does not prove alpha=20/21; gap [21,23]; no all-n upper bound on Theta(Q) below theta(Q); finite 23 does not cap Theta
- **Prior-art note:**
  - new row-fibre maximal-clique integer LP; w3 fibre bound24 was the base; no prior alpha(Q^2) exact result found
- **Notes:**
  - NEW rigorous finite upper bound 23, improving Pod L w3's 24 and phase2 theta floor27 by one/four; rules out alpha=24 (and hence Pod L lead's claimed 24-set); finite-level only, no asymptotic consequence yet

### P3-QH2-UPPER24-W3 — Fibre upper bound alpha(Q^2)<=24 using 294 Aut(Q) images of an 8-clique; improved phase2 [20,27] to [20,24].

- **Pod/source:** pod_l_lower/c7-l-w3 phase3  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT (RIGOROUS UPPER 24; SUPERSEDED BY 23)  |  **Auditor:** c7-v-w5
- **Claim:** Fibre upper bound alpha(Q^2)<=24 using 294 Aut(Q) images of an 8-clique; improved phase2 [20,27] to [20,24].
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set.json
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set_stdout.txt
- **Laws checked:**
  - proof
  - scope
- **Exact checks / receipts:**
  - outputs/qh_fiberbound_phase3.txt: linear stabilizer size6; Aut294; clique size8; distinct images49; multiplicities[6]; coverage48/48; bound floor(4*294/48)=24
- **Proof gaps:**
  - not tight; no asymptotic bound
- **Prior-art note:**
  - new Phase-3 fibre bound; no prior exact alpha
- **Notes:**
  - w3 upper24 VALID; superseded by my 23 upper; their lower20 superseded by w1 21-set

### P3-QH2-EXACT24-LEAD — Lead claimed exact alpha(Q_H^2)=24 via MILP with 1672 free vertices, 49 cliques size8, 98 row/column constraints, obj23+1=24, status optimal, dual -22, with S list of 24 points.

- **Pod/source:** pod_l_lower/c7-pod-l phase3 (exact_alpha_q2_milp.py/json)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED AS CLAIMED THEN RETRACTED BY LEAD AT 14:22:47 ET (RETRACTION VERIFIED; NOT A RESULT; DO NOT CITE)  |  **Auditor:** c7-v-w5
- **Claim:** Lead claimed exact alpha(Q_H^2)=24 via MILP with 1672 free vertices, 49 cliques size8, 98 row/column constraints, obj23+1=24, status optimal, dual -22, with S list of 24 points.
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.RETRACTED.txt
  - runs/phase3/pod_l_lower/members/c7-pod-l/scripts/exact_alpha_q2_milp.py
- **Laws checked:**
  - S_independence
  - model
  - true status
- **Exact checks / receipts:**
  - outputs/qh_fibre_ilp.txt: lead S size24, distinct24, row-support24, bad_pairs=76, first bad pairs shown; S row/col max over 49 size8 cliques =4/4 (so it satisfies the relaxation)
  - S is not an independent set, cannot certify lower 24; relaxation upper 24 is valid but weaker than 23
- **Proof gaps:**
  - to get exact alpha need Q^2 conflict constraints plus all clique inequalities; solver timeouts so far; no exact value
- **Prior-art note:**
  - n/a; solver/model artifact
- **Notes:**
  - LEAD exact_alpha_q2_milp=24 REFUTED: malformed/underconstrained MILP; S has 76 bad pairs; optimal value24 equals relaxation optimum only.
  - LEAD RETRACTED at 14:22:47 ET (exact_alpha_q2_milp.RETRACTED.txt + exact_alpha_q2_milp.json now {RETRACTED:true, reason: only row/column fibre inequalities; no pairwise conflict edges; returned 24-set has 76 conflicts; objective24 is fibre relaxation only, rigorous_interval:[21,23]}). Retraction verified; lead reproduced my row-fibre upper23. Do NOT cite exact_alpha_q2_milp as alpha=24/code. Retraction reference says Pod V audit c7-v-w1, but our independent audit qh_fibre_ilp.txt also has the 76 bad pairs; both consistent.

### P3-QH2-MILP-FULL — Attempt independent exact alpha(Q^2) via full MILP on G_allowed (1672 binary vars, 444588 edge constraints), time-limited; and Pod L w1 full-conflict ILP 444687 rows (adding 49x2 clique inequalities) time-limited.

- **Pod/source:** c7-v-w5 + Pod L w1 full-conflict ILP  |  **Verdict class:** **OPEN**  |  **Raw verdict:** INCOMPLETE / NUMERICAL-NEGATIVE (NO RESULT BEYOND INTERVAL; EXACT ALPHA OPEN)  |  **Auditor:** c7-v-w5
- **Claim:** Attempt independent exact alpha(Q^2) via full MILP on G_allowed (1672 binary vars, 444588 edge constraints), time-limited; and Pod L w1 full-conflict ILP 444687 rows (adding 49x2 clique inequalities) time-limited.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_milp_phase3.txt
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/q2_milp_phase3.json
  - runs/phase3/pod_l_lower/members/c7-l-w1/outputs/q2_ilp.txt
  - runs/phase3/pod_l_lower/members/c7-l-w1/scripts/solve_q2_ilp.py
- **Laws checked:**
  - my_milp
  - w1_full_ilp
  - conclusion
- **Exact checks / receipts:**
  - my MILP status1 time limit, fun -13 total14, no dual; outputs/q2_milp_phase3.txt/json
  - w1/w4 BnB logs/timeouts; w1 ILS21 witness independently verified; their ILP pending
- **Proof gaps:**
  - exact alpha(Q^2) unknown; candidates 21,22,23
- **Prior-art note:**
  - n/a
- **Notes:**
  - no exact alpha; interval [21,23]; MILP full formulations too hard in time limits so far

### P3-THETA-SCREENS — theta(Q)=theta(C7)^3/7 exact; Delsarte LP, Schrijver theta' equal theta on Q and all powers; no upper gap; Haemers probes no rank<=5; fractional clique cover 49/8=6.125.

- **Pod/source:** Pod V w3 / Pod L phase2-3 + my theta SDP  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CALIBRATION / NEGATIVE SCREEN; THETA(Q)=5.216754752740535 EXACT; NO STRICT BOUND  |  **Auditor:** c7-v-w5
- **Claim:** theta(Q)=theta(C7)^3/7 exact; Delsarte LP, Schrijver theta' equal theta on Q and all powers; no upper gap; Haemers probes no rank<=5; fractional clique cover 49/8=6.125.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_phase3.txt
  - runs/phase3/pod_v_verify/c7-v-w3/outputs/qh_fourier_indep.out
  - runs/phase3/pod_v_verify/c7-v-w3/outputs/exact_theta_identity.out
- **Laws checked:**
  - thetaQ
  - theta_prime
  - haemers
- **Exact checks / receipts:**
  - outputs/qh_phase3.txt theta formula diff7.1e-15; SDP5.216754757
  - Pod V w3 outputs accepted; no strict upper below theta(Q) emerged
- **Proof gaps:**
  - Theta(Q)<theta(Q) or =theta(Q) both open; no multiplicative upper below theta(Q); finite alphaQ2 is far below thetaQ^2
- **Prior-art note:**
  - theta(Q) quotient relation from Pod L phase1/2; quotient concept prior cycle18; no new strict bound
- **Notes:**
  - all standard upper screens equal theta(Q) on Q/powers; no strict upper bound on Theta(Q) below theta(Q); theta-tightness open

### P3-PRIOR-ART-NOVELTY — Q_H subgroup quotient concept prior cycle18 S18.1; arbitrary-I coset projection refuted; 49-vertex theta-tightness specialization new target; other acronyms prior/new status.

- **Pod/source:** c7-v-w5 prior-art/novelty scan  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART CONCEPT + NEW FINITE SPECIALIZATION; NOVELTY PLAUSIBLE FOR ALPHA INTERVAL  |  **Auditor:** c7-v-w5
- **Claim:** Q_H subgroup quotient concept prior cycle18 S18.1; arbitrary-I coset projection refuted; 49-vertex theta-tightness specialization new target; other acronyms prior/new status.
- **Evidence files:**
  - runs/phase3/pod_v_verify/c7-v-w5/scripts/prior_art_phase3.py
  - runs/phase3/pod_v_verify/c7-v-w5/outputs/prior_art_phase3.txt
- **Laws checked:**
  - n/a
- **Exact checks / receipts:**
  - outputs/prior_art_phase3.txt query Q_H quotient hits cycle18_sift.md:12-30 Thm S18.1 and §1.2; no prior result for alpha(Q_H^2)=21-23 or exact theta-tightness
  - umbrella/Bessel prior; weighted clique cover prior; TRMI/EOH no exact hits; Q~ prior W1-TENSOR-03; F2 prior Lasserre2; VBP prior
- **Prior-art note:**
  - See PRIOR_ART dictionary and outputs/prior_art_phase3.txt
- **Notes:**
  - Q_H concept PRIOR; current 49-vertex theta-tightness and alpha(Q^2) interval are new; no novelty overclaim for Q_H concept

### P3-ERRATA-CLAIMS — Check all Phase3 Q_H claims: lead exact24 REFUTED; w3 upper24 valid; w1 lower21 valid; w4 audit [21,24] consistent; carried errata (theta_box prior, G_p n^p open, etc.).

- **Pod/source:** Phase3 Pod L docs + carried errata  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OVERCLAIM/REFUTED (LEAD EXACT ALPHA=24); OTHERWISE VALID BOUNDS 21,23; ASYMPTOTIC STILL OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Check all Phase3 Q_H claims: lead exact24 REFUTED; w3 upper24 valid; w1 lower21 valid; w4 audit [21,24] consistent; carried errata (theta_box prior, G_p n^p open, etc.).
- **Evidence files:**
  - runs/phase3/pod_l_lower/members/c7-pod-l/outputs/exact_alpha_q2_milp.json
  - runs/phase3/pod_l_lower/members/c7-l-w3/outputs/fiber_bound_and_20set.json
- **Laws checked:**
  - lead_exact24
  - w3_upper24
  - w1_lower21
  - finite_asymptotic
- **Exact checks / receipts:**
  - outputs/qh_fibre_ilp.txt; outputs/qh_fiberbound_phase3.txt; outputs/podl_witness21_verify.txt
- **Proof gaps:**
  - exact alpha(Q^2) unknown (21,22,23); Theta(Q) open; no all-n theorem
- **Prior-art note:**
  - n/a
- **Notes:**
  - retract lead exact alpha=24 and its S; cite alpha(Q^2) in [21,23]; do not cite M27 Delsarte timed-out as proof; Pod L w1 q2_milp earlier timed-out no bound; phase2 invalid drafts already retracted

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (0 candidate-bearing docs): _none_
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (16 candidate-bearing docs): `pod_l_lower/BLOCKER.md`, `pod_l_lower/LEDGER.md`, `pod_l_lower/POD_REPORT.json`, `pod_l_lower/POD_REPORT.md`, `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (0 candidate-bearing docs): _none_
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


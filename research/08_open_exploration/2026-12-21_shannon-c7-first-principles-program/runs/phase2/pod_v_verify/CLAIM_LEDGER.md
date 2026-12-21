# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T19:15:10+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **71**. Canonical verdict classes: `CONDITIONAL`=12, `OPEN`=2, `OTHER`=2, `OVERCLAIM`=4, `PRIOR_ART`=5, `PROVED_FRAGMENT`=10, `REFUTED`=10, `VALID_FRAGMENT`=26.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P2-CAL-01 — Phase-2 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact harnesses in phase2 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 nonlinear 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7) root x^3+7x^2-49x+49; floor(theta^d) d<=10; exact MS-QUAD-47 refutation phi(C7)=201/61, phi(C5[Kbar2])=4, phi(G^2)>=20>16.
- **Evidence files:**
  - runs/phase2/pod_v_verify/lead/outputs/pod_v_harness_p2.json
  - runs/phase2/pod_v_verify/lead/outputs/check_pod_l_constants_p2.json
  - runs/phase2/pod_v_verify/lead/outputs/check_msquad47_p2.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P2-QH — Q_H theta-tightness for eight 49-vertex quotient graphs (equality branch)

- **Pod/source:** L (carried Phase-2 primary target)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / PROVED FRAGMENTS (UPDATED BY P2-RESULT-QH: EXACT THETA=THETA^3/7 Q(Y) ALL 8, ALPHA/OMEGA/SPECTRUM EXACT, ALPHA(Q^2) IN [20,27], THETA(Q_H) IN [SQRT20,THETA_Q]; THETA-TIGHTNESS OPEN)  |  **Auditor:** lead
- **Claim:** Phase-1 Pod L found eight 49-vertex quotient graphs Q_H (H=<(1,b,c)>, bc=±1 mod7; normal Cayley graphs on Z7^2) with alpha(Q_H)=4 and theta(Q_H)=theta(C7)^3/7=5.2167547527...; if Theta(Q_H)=theta(Q_H) for any one, then Theta(C7)=theta(C7) (equality branch). Phase-1 verified one quotient theta numerically diff 4e-11. Phase-2 target: decide theta-tightness of Q_H (lower codes approaching theta(Q_H), upper bounds/Haemers/weighted clique cover/umbrella defects, or proof Theta(Q_H)=theta(Q_H)).
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) unproved; no all-n lower construction or stronger upper refutation yet

### P2-QTILDE — Sparse Q~ escape tensors on sound pattern-fitting C7 tensors

- **Pod/source:** T (carried Phase-2 target)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / PROVED FRAGMENTS (UPDATED BY P2-RESULT-T: O7 EXACT D4, 11 COORDINATE-SEALED STRATA ALL-T Q>=4, REPAIRED KRAWCZYK40 F357/F367 O34 CERT, F567 NUMERIC; NO Q=3/Q~<THETA)  |  **Auditor:** lead
- **Claim:** Phase-1 Pod T: dense P3 (>=21 offdiag) and 77-support (>=35 offdiag) sealed at H>=4; generic Q>=4 on open dense subset of 77-support spaces; 16 exact rational D4<=T certificates; escape locus sparse (<=20 nonzero offdiag P3; <=34 for 77), singular points T_cover/T_Q4 maps-only rank 40; three O34 all-ones numeric only. No Q(T)=3, no Q~<theta, no H<theta. Phase-2 target: sparse Q~ exact Q(T)/border-rank/D4 certificates, Q~>=7/2 for sound tensors, or explicit Q~<theta construction.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
- **Proof gaps:**
  - No sparse escape tensor with Q~<theta or H<theta; no all-sound lower bound Q~>=7/2

### P2-TRMI — TRMI(1/8) / EOH all-n global-minimizer entropy inequalities

- **Pod/source:** E (carried Phase-2 target)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/OPEN (UPDATED BY P2-RESULT-E: NO ALL-N PROOF, NO IN-WINDOW GLOBAL COUNTEREXAMPLE; RENYI(3/2)/S8 SUFFICIENT CANDIDATES UNPROVED; EXACT BOUNDARIES/K1 LOWER BOUND)  |  **Auditor:** lead
- **Claim:** Phase-1 Pod E: no all-n proof; TRMI(1/8) holds at S62/S65 local KKT points (.127298/.137190>.125) and computed global candidates n=1,2,3; EOH fails at S62/S65 and certified-global n=2 crystals s>=.70; U3 sign error retracted; non-crystallinity open; p* global optimality open; improved conditional bounds TRMI(1/8)->Theta<=3.3093664483, EOH->3.3165633946 (conditional). Phase-2 target: all-n proof of TRMI(1/8) or global counterexample in window; EOH status.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md
- **Proof gaps:**
  - All-n global-minimizer TRMI unproved; no global counterexample in stated window

### P2-CLOSURE — F_2 / rho_2 closure and H3

- **Pod/source:** S (carried Phase-2 target)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CONDITIONAL/REFUTED FRAGMENTS (UPDATED BY P2-RESULT-S: REFLEXIVE HOM-DENSITY HYPOTHESIS REFUTED AS SUB-THETA MECHANISM; F2/H3 UNCHANGED OPEN; NO NEW CLOSURE)  |  **Auditor:** lead
- **Claim:** Phase-1 Pod S: H2 cohomomorphism monotonicity proved for rho_2; rho_2 supermultiplicative -> F_2=sup_n rho_2(C7^n)^{1/n} exists >=Theta without H3; H3 open (C=1 false, exact C>=5/4); exact rho_2(C5)=2, C7=3, C5^2=5; F_2 empirically theta-tight only; rho_OC/rho_clq refuted; fixed-level closures theta-tight prior scope weaker Terwilliger. Phase-2 target: H3 or all-n rho_2 value/exponential deficit below theta or new closure/spectral point.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/PHASE1_RESULTS.md
- **Proof gaps:**
  - H3 constant-C submultiplicativity unproved; no strict all-n rho_2 below theta

### P2-GP — G_p Schatten-p block functional and Theta_box

- **Pod/source:** A (carried Phase-2 target)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/OPEN (UPDATED BY P2-RESULT-A: NO SUB-THETA G_P; EXHAUSTIVE MATCHING CLASS BEST=N7; N^P OPEN CONJECTURE; NO PROOF; THETA_BOX PRIOR ART NOT REVISITED)  |  **Auditor:** lead
- **Claim:** Phase-1 Pod A: G_p laws valid (alpha<=G_p, Kronecker submultiplicative, p>=1=|V|, p->0 H_f); best explicit G_p(C7)<=3.5*2^p (3.512151 p=.005, 3.548858 p=.02, 3.751207 p=.1, 4.020444 p=.2, 4.949747 p=.5, exact 7 p>=1)>theta; no sub-theta matrix/dual; G_p>=H_f open; n^p lower bound open/unrefuted. Theta_box prior art Stage-27; bar chi(C7^2)=14, C7^3=49; r_+(C7^4)<=146 (root 3.482>theta; finite only), r_+<=120 unreachable by lift; Stage27 rank-24 floor refuted by rank16 invariant Gram. Phase-2 target: G_p explicit block matrix <theta or dual >=theta; Theta_box power law/refutation.
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/PHASE1_RESULTS.md
- **Proof gaps:**
  - No explicit G_p(C7)<theta block matrix or dual lower bound; no Theta_box power law

### P2-RESULT-QH — Q_H phase2: exact theta=theta^3/7 for all 8, alpha/omega/spectrum, alpha(Q^2) in [20,27], Theta(Q_H) in [sqrt20,theta_Q]; theta-tightness OPEN

- **Pod/source:** L (phase2) + V exact audit  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED/COMPUTED_FRAGMENT (EXACT THETA VALUE/STRUCTURE/BOUNDS); THETA-TIGHTNESS OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod L phase2: all eight 49-vertex quotients Q_H (H=<(1,b,c)>, bc=+-1 mod7) are one graph up to GL(2,7) isomorphism (stabilizer 6); |V|=49, 637 edges, 26-regular connected, Aut=Z7^2 rtimes C6 order294, rank-11 translation association scheme, 3038 triangles, alpha=4 (735 max 4-sets), omega=8, not SRG/distance-regular/Paley/product. Spectrum 11 eigenvalues in Q(y), lambda_min=-1-3y=-6.4058132074 mult6, lambda_max=26. theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2=5.216754752740542 exact; w1 gives NEW EXACT CERTIFICATE via translation-symmetry-reduced circulant primal/dual SDP LP over Q(y) for ALL 8 (11 primal/14 dual vars, all 49 Fourier eigenvalues >=0 exact, primal=dual=theta^3/7; upgrades Pod L numeric SDP to exact-algebraic proof; w4 independently CLARABEL 5.2167547527837 and abelian-Cayley LP 5.216754752740533). theta(Q^2)=theta^2=27.214530150240957 (symmetry-reduced exact), Delsarte LP=Schrijver theta'=theta on Q/all powers (no gap), fractional clique cover 49/8=6.125 weak, complement theta 9.3928126, Haemers probes no rank <=5, theta'=theta. Finite codes: alpha(Q^2) in [20,27] (verified non-product 20-set in Q^2; 980-word lift in C7^6 zero-conflict rate 3.1516478045), alpha(Q^3) in [80,141] (product 20x4 verified 80-set; 27,440 lift), so Theta(Q_H) in [sqrt20=4.472135955, theta(Q_H)=5.216754753]; threshold to beat C7 checkpoint via coset lift B^3/7~4.9438 not reached. Conditional: if Theta(Q_H)=theta(Q_H) for any Q_H then Theta(C7)=theta(C7); conversely Theta(C7)<theta => Theta(Q_H)<=Theta(C7)^3/7<theta(Q_H). Theta-tightness OPEN, no strict upper obstruction, no equality construction. Invalid drafts by w1 (q2_milp missing symmetric column/vertex indices as rows -> claimed 10-set has 3 exact conflicts in Q_H^2; q2_delsarte_lp sign reversed/infeasible at n=1) retracted; corrected Delsarte n1=theta, MILP timeout no upper bound.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md
  - runs/phase2/pod_l_lower/POD_REPORT.md
  - runs/phase2/pod_v_verify/c7-v-w4/submission.json
  - runs/phase2/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w1 exact Q(y) circulant LP certificate theta(Q_H)=theta^3/7 all 8; alpha=4 omega=8 exact B&B/spectrum; w4 independent CLARABEL/LP diff<=2e-15; all 8 GL(2,7)-isomorphic brute 2016 matrices 6 maps each
  - w4 replayed w2 K1 n=2 exact rational lower bound m>=92765173/1000000000=.092765173 (gap .000491897, 0.52746%); alpha(Q^2)>=20 via 20-set and 980-word lift zero-conflict
  - invalid q2_milp/q2_delsarte flagged by w4 and w1; root docs record retraction/compliance
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) unproved; alpha(Q^2) exact open [20,27]; no strict upper obstruction below theta(Q_H); no equality construction

### P2-RESULT-T — Pod T phase2 sparse Q~: O7 exact D4, 11 all-T coordinate-sealed strata, repaired 40-row Krawczyk validates O34 F357/F367 only; F567 numeric; no Q=3/Q~<theta

- **Pod/source:** T (phase2)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED/EXACT FRAGMENTS (O7, 11 STRATA, REPAIRED 40-ROW KRAWCZYK F357/F367 O34, 16 EXACT POINTS, T_Q4); Q=3/Q~<THETA OPEN; F567 NUMERIC-ONLY; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod T phase2 results: no Q(T)=3 sound tensor, no certified Q~(T)<theta, no H(T)<theta, no corridor move. (1) Coordinate-projection blocking: min hitting set of 35 four-subsets W in 56 P3 offdiag triples is 7; explicit O7 (7 offdiag, all clique mask7) blocks all 35 W and contains no P3/F357 E_D; exact rational block-ansatz certificate (A=B block-indicator [[0,1,2,5],[3],[4],[6]], C rational rows) gives (A x B x C)T=D4 exactly over Q => Q(T)>=4 for sparse O7 tensor (valid; w1/w3/w4/w5 verified). (2) 11 of 16 Phase-1 exact certificate supports are coordinate-sealed: for every T on those strata with nonzero diagonal Q(T)>=4 by coordinate projection (w3 reconstructed all 16/35 W; exact). (3) O34_allones Krawczyk: original 36x36 INVALID/withdrawn (only 36 of 64 equations; omitted residual ~1e-6; Jsym ranks 36/39/39); repaired 40x40 interval-Krawczyk (all 40 distinct symmetric equations, 16 fixed/40 free vars, omitted 24 exact swap duplicates) independently audited by w3 (binary64 outward nextafter reimplementation) and w1 (exact rational Fraction interval arithmetic): F357 min margin 2.14694e-6 radius 2.87e-6; F367 min margin 3.36652e-6 radius 4.662e-6 -> certified real zero => Q(T)>=4 => H(T)>=Q~>=Q>=4 for every admissible M1-M3 H for O34_allones F357 and F367 (computer-assisted exact); F567 NO_RANK40_SYMMETRIC_POINT (best rank 39 over seeds 1..31) remains numeric-only ~1e-16. (4) w5 retracted 'generic on sparse stratum via containment' (im L_T subset im J_maps tangent necessary not sufficient); maps-only ranks 40..56 at 16 exact points (<64), no sparse-stratum dominance; phase-1 full-77 dominance via maps-only rank64 remains valid. (5) New sparse escape tensors: 77-milp 31 supports sizes {34:24,33:5,32:1,31:1}, all escape-free vs 3752 F357 hyperedges, ranks 16x(7,7,7),11x(7,7,6),4x(7,7,5); P3 16 records; w1 4 special weighted exact points (maps-only ranks 47/54/48/56, no generic dominance); w4 new functionals fail M1/M2/M3; hard screen partial record 2,3,4 exact per log but maps not persisted/reported-unverified; 6,8,9 numeric-only; 10-15 + hard77 unscreened. No Q=3, no Q~>=7/2, no Q~<theta/H<theta. ML-P2 OPEN. Root erratum: PHASE2_RESULTS line33-34 'combined [L_T|J] rank64' criterion false (no claim uses it); w3 'exact per log' maps not persisted; w4 README rank-count slip 10+2 vs 12; border-rank LBs do not lower-bound subrank.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/BLOCKER.md
  - runs/phase2/pod_t_tensor/LEDGER.md
  - runs/phase2/pod_v_verify/c7-v-w3/submission.json
  - runs/phase2/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w3 independent audit repaired 40x40 Krawczyk: 40 distinct equations cover all64 via exact swap symmetry, rank40, independent binary64 interval inclusion margins above; w1 independent exact rational Fraction interval arithmetic audit margins match; F567 best rank39 no proof
  - w3 verified O7 exact block certificate over Q; 11/16 coordinate-sealed strata; all 16 support lattices/35 W; 31 77 escape supports exact
  - Krawczyk original 36-row invalid confirmed by w3/w1/w5; w5 containment retraction confirmed
- **Proof gaps:**
  - No Q(T)=3, no Q~<theta/H<theta; no Q~>=7/2 for all sound T; F567 O34 numeric only; 7 hard P3 rank-(7,6,7), 15 hard 77 escape supports, higher patterns open; Krawczyk IEEE float interval not proof-assistant formalized

### P2-RESULT-E — Pod E phase2 TRMI(1/8): still OPEN; no global counterexample in window; new RENYI(3/2) sufficient candidate unproved; exact boundary/K1 lower bound

- **Pod/source:** E (phase2)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (NO ALL-N PROOF; NO IN-WINDOW GLOBAL COUNTEREXAMPLE; EXACT FINITE BOUNDARIES/CERTIFICATES); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod E phase2 (TRMI(1/8) only; EOH not revived): no all-n proof of TRMI(1/8), no certified-global counterexample inside [u1,3/5] at n=3/4; single missing lemma unchanged (TRMI(1/8)+non-crystallinity). Exact/lab status: inside window all exact/lab points pass; min global-candidate beta=Delta/(Iq/n)=0.1452883 at p* (n=3,s=3/5); n=2 s=3/5 .1636008; n=1 .3097-.3108; S62 smallest anywhere in window .12729784 (+.00230 margin), S65 .13718986; KKT+SOSC proof nearly sharp. Outside window: exact n=2 strict-local S16 crosses 1/8 at s=.6594985658 (bracket width 1e-8), n=3 continuation root .6154724588 (width1e-7); true S13 crystal s=.70-.95 fail TRMI .0614716-.0616311 (EOH .3019-.3062); certified-global crystals fail; stated window essential. New all-n/partial results: exact cap-defect KL/identity, trace/Schur-Horn bounds (too weak); S8 sublemma nDelta >= (1/8)ln(1+chi^2) implies TRMI, tensorizes, but fails S62 (.124248) and crystals (unproved sufficient); new RENYI(3/2) candidate 8nDelta>=D_{3/2} survives S62/S65, window min 1.153203 at p*, fails crystals; alpha=7/4 fails S62; alpha*=1.693415; unproved. Spectral/LSI/Renyi-2/waterfill/linear averaging/MTP2 negative diagnostics; symmetry averaging invalid. Global cert gap: DNN exact floor theta^{-n}; K1 n=2 exact rational lower bound m>=92765173/1000000000=.092765173 (gap .000491897=.52746%; closes 79.5% DNN gap, no global cert); K1 n=3 incomplete; KKT-MILP A infeasible/B incomplete; p* global optimality open. Data-label correction: w3 README row 'n=2 crystal s=.7/.8/.9' actually uniform max-code distribution (support10,m=.1,Delta0,Iq=ln10) NOT true S13 crystal (support13,m=.09630123,Delta=.070727); conclusion crystals fail remains true via true crystals. Weighted-C5 compliance NOT A PROOF ROUTE. No complete proof; conditional bounds unchanged (TRMI->3.3093664483; EOH->3.3165633946) unproved.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md
  - runs/phase2/pod_e_entropy/BLOCKER.md
  - runs/phase2/pod_v_verify/c7-v-w4/submission.json
  - runs/phase2/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w4 recomputed exact ratios/boundaries, true S13 crystal fractions, K1 n=2 exact Fraction LDL replay .092765173; w1 exact KKT margin/other points; w5 PTC harness 21/21 PASS; n=2 S16 root .6594985658 bracket width1e-8, n=3 root .6154724588 width1e-7
  - w4/w5 caught w3 n=2 crystal data-label error; root PHASE2_RESULTS notes it; EOH out-of-scope compliance; weighted-C5 compliance
- **Proof gaps:**
  - TRMI(1/8) all-n unproved; non-crystallinity open; p* global optimality open; no global SDP/MILP certificate; RENYI(3/2)/S8 sufficient candidates unproved

### P2-RESULT-S — Pod S phase2: reflexive hom-density multiplicative algebra falsified as sub-theta mechanism; no new admissible closure; F2 status unchanged; NO proof

- **Pod/source:** S (phase2)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID/PROVED FRAGMENTS (EXACT REFLEXIVE DENSITY MULTIPLICATIVITY) + REFUTED HYPOTHESES; NO NEW CLOSURE; F2 CONDITIONAL/OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod S phase2 results: (1) reflexive closure G^refl has I+A_{G boxtimes H}=(I+A_G) tensor (I+A_H); reflexive homomomorphism density t(F,G^refl)=hom(F,G^refl)/|V(G)|^{|F|} is exactly strong-product multiplicative for every loopless F (proof categorical product). Values t(K2,C5^refl)=3/5, C5^2=9/25, C7=3/7, C7^2=9/49; t(K2,G^refl)=1-2|E(Gbar)|/n^2. Complement hom densities NOT multiplicative (K2,C5bar=2/5 vs (C5^2)bar=16/25 !=4/25; w5 corrected draft). (2) Main new graph-limit hypotheses (reflexive hom-density monomial algebras / weighted-type corner generalizations) REFUTED: finite-F class sub-theta extremals falsified on disconnected graphs and monotonicity; asymmetric-corner lambda and tensor-root corners refuted; single-corner rigidity valid fragment; ESH hierarchy valid fragment; inertia bounds prior art; closure-other-hypotheses refuted. (3) F2/rho_2 status unchanged: H2 proved, rho_2 supermultiplicative => F2 exists >=Theta without H3; H3 open/C>=5/4; F2 theta-tight only strong numerical evidence (not theorem; not proved non-spectral); rho_OC/rho_clq refuted; VSC prior finite-level; no strict all-n bound. (4) no new admissible monotone multiplicative invariant with strict value below theta; no complete proof; corridor unchanged. Additional w2 final receipts: independent generation of all 31 connected F<=5 gives exact identity hom(F,C7^refl)/7=hom(F,C6^refl)/6 => any monomial valid on C6 & edgeless has f(C7)>=3*(7/6)=3.5>theta exactly (root '38 connected F<=5' count slip 31+7 extras; LP 3.5 is exact via identity); larger-F LP subtheta extremals (sqrt10, Theta_lo-pinned) invalid on exact disconnected-graph counterexamples, random validity and cohomology monotonicity violations; F_{theta'} (Schrijver theta' type refinement, w1) = CONDITIONAL: graph-level cohom monotonicity proved/audited, uniform C5 pin log sqrt5, all 120 exact C5 types n<=4 alpha=theta=theta', first strict finite type-class separation H5(U): theta'=29.0018117<theta=30.0000000 (w2 independent 120x120 SCS theta'=29.0018386 vs theta 29.999992), P1-P4/asymptotic gap open, G27=9 fails <=7, no f(C7)<theta; ESH k=3,4,5 equals alpha at n=1 (no all-n closure; C7^2 k=3,4 equal theta^2 within solver noise, k=5 incomplete); inertia bounds diverge rate7>theta useless; Pod S phase2 has zero Q_H/quotient mentions (no contribution to Q_H theta-tightness); S0 weighted-C5 compliance maintained no relapse; F2 wording clean.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/PHASE2_RESULTS.md
  - runs/phase2/pod_v_verify/c7-v-w2/submission.json
  - runs/phase2/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w2 audited reflexive multiplicativity/counterexample, asymmetric corner/tensor root refutations, single-corner rigidity, ESH hierarchy, inertia prior art, weighted-C5 Vrana obstruction, w5 phase2 certs; w1 exact t(K2) values 3/5,9/25,3/7,9/49; complement counterexample exact
  - w2 doc_issues and 12 audited candidates; Pod S root PHASE2_RESULTS at 14:13:06 audited by w2 final (pending message) / lead spot-check: no strict new invariant; reports refutations and open F2/H3
- **Proof gaps:**
  - No strict sub-theta monotone multiplicative invariant/closure; H3 open; reflexive hypothesis refuted; F2 no strict bound

### P2-RESULT-A — Pod A phase2 G_p only: no sub-theta value; exhaustive perfect-matching class best=N7 clique; n^p open conjecture; reporting bugs corrected; no proof

- **Pod/source:** A (phase2)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID/CONDITIONAL FRAGMENTS (LAWS, EXACT CERTIFICATES, NEGATIVE SEARCHES); G_P<THETA OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod A phase2 (G_p only; Theta_box explicitly not revisited, prior art): no explicit G_p(C7) matrix < theta in any phase1/2 result; no rigorous dual >=theta; G_p>=H_f=3.5 open. Laws valid: alpha<=G_p (Fan interlacing), Kronecker strong-product submult, p>=1=|V|, p->0 H_f. Best explicit remains d=2 clique-partition N7 (N^2=2N, rank7, sigma all2): G_p(C7)<=3.5*2^p = 3.512151(.005), 3.548858(.02), 3.623427(.05), 3.751207(.1), 4.020444(.2), 4.309005(.3), 4.949747(.5), 6.531231(.9), 6.761554(.95), exact7 p>=1; limit 3.5; all >theta. C5<=2.5*2^p; C5^2<=(2.5*2^p)^2. New negative searches: w4 eps-homotopy/dims/hermitian/rank targets no improvement; w5 exact certifier selftest+rational enclosures (width 3.73e-61; clique intervals certified above theta at p=1/200..19/20; new rational similarity d2 rank7 p=1/200 [3.51583760712,3.51583760722], p=1/20 [3.6618251116,3.6618251117], integer rank14 d2 p=1/200 [7.0055344589,7.0055344654] all >theta); w1 exhaustive 16,640 perfect matchings of C7[K2] (16 cycle types), best per p equals N7 clique exactly (p=.001 3.50242686, .005 3.51215112, .02 3.54885818, .1 3.75120712, .5 4.94974747, .99 6.95164747); w1 rank searches best N7; w2 symmetrization counterexample (Hermitian averaging can increase sum sigma^p p=.5 8.3496 vs 8.3097 invalid reduction). n^p status: NOT disproved; trace derivation insufficient for d>1; conjecture sum sigma_i(M)^p >= d n^p tested 15 points + 4000 random matrices/point no violation, status OPEN CONJECTURE; if proved G_p(G)>=|V|^p, C7 7^p>=theta for p>=ln(theta)/ln7=0.61645..., small p still need H_f/continuity. Reporting bugs (negative conclusion unchanged): lead gp_d2_complex_search values 5.87-6.50 worse than feasible clique because starting witness value not retained; gp_rank7_manifold 4.164 inflated by tiny zero singular values (thresholded 3.623456); lower_bound_relaxation imposes sum sigma=14 equality not valid lower bound; relaxation_global d2 minima below theta at p<=.35 for one-large limit but not shown realizable; w4 general_d2_gradient best worse than clique. No proof.
- **Evidence files:**
  - runs/phase2/pod_a_algebraic/PHASE2_RESULTS.md
  - runs/phase2/pod_a_algebraic/PHASE2_LEDGER.md
  - runs/phase2/pod_a_algebraic/PHASE2_BLOCKER.md
  - runs/phase2/pod_v_verify/c7-v-w5/submission.json
  - runs/phase2/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w5 reproduced clique baseline/tables; w5/w1 exact rational certifier enclosures; w1 exhaustive 16,640 matchings; w4 negative searches; Pod A POD_REPORT/PHASE2_RESULTS present by 14:13; no pycache remain in Pod A at final check
  - n^p open conjecture tested w4 15 points + w5 4000 random matrices/point no violation; trace derivation insufficient only
- **Proof gaps:**
  - No explicit G_p(C7)<theta block matrix or dual lower bound >=theta; G_p>=H_f open; n^p conjecture open; Theta_box not revisited (prior art, no power law)

### P2-W1-REPRO — w1 phase2 exact reproduction/extension: Q_H exact theta Q(y) certs, alpha/omega/spectrum, exact rational Krawczyk40 audit, reflexive densities, G_p certifier

- **Pod/source:** V (w1 exact reproduction harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT EXACT REPRODUCTIONS/AUDITS; Q_H THETA VALUE EXACT, KRAWCZYK40 F357/F367 AUDIT; NO NEW SOLUTION)  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase2: ALL_EXACT_SELFTESTS_PASSED, ALL_PHASE1_SELFTESTS_PASSED, ALL_PHASE2_SELFTESTS_PASSED, PHASE2_CLAIM_AUDIT_COMPLETE, EXACT_RATIONAL_KRAWCZYK40_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; hash manifest sha256 952487ea737e7e29bfeaedbc8ee22d7b31c0287d376deaf19ff66f7e5e9fe447. New exact Q_H results for all 8: Cayley 49 vertices 637 edges 26-regular; alpha=4, omega=8 exact; exact cyclotomic spectrum in Q(y) 11 distinct eigenvalues trace0 lambda_min=-1-3y, lambda_max=26; NEW EXACT theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2 in Q(y) for all eight via translation-symmetry-reduced circulant primal/dual SDP exact LP certificates (11/14 vars, all 49 Fourier eigenvalues >=0 exact); capacity still open. Verified O7 D4 exact certificate; original 36x36 Krawczyk refuted; repaired 40x40 Krawczyk audited with own exact rational Fraction interval arithmetic margins ~2.14694e-6 F357, ~3.36652e-6 F367 -> O34_allones F357/F367 Q>=4 accepted; F567 numeric only. Verified reflexive t(K2) values; Pod A validity of rank14 d2 G_p witness; Pod L invalid drafts flagged; Pod E exact points confirmed. No complete proof found.
- **Evidence files:**
  - runs/phase2/pod_v_verify/c7-v-w1/submission.json
  - runs/phase2/pod_v_verify/c7-v-w1/README.md
  - runs/phase2/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests all pass; rational interval Krawczyk40 audit margins match w3; hash manifest 952487ea...; Q_H theta exact LP certs all 8; O7/D4 exact; reflexive densities exact

### P2-CORR-REGISTER — Phase-2 adversarial corrections register (invalid Krawczyk/dominance/drafts/overclaims recorded)

- **Pod/source:** V (phase2 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (ERRONEOUS SUBCLAIMS/ERRATA RECORDED; NO COMPLETE PROOF; CORRIDOR UNCHANGED)  |  **Auditor:** lead
- **Claim:** Phase-2 corrections: (a) Pod T w3 original 36x36 Krawczyk O34_allones Q>=4 INVALID/withdrawn (only 36 of 64 equations; 20/56 vars fixed; unselected residual ~1e-6; full symmetric maps-only ranks 36/39/39); repaired 40x40 Krawczyk valid ONLY F357/F367 (F567 NO_RANK40 numeric only) and relies on IEEE binary64 outward interval (not proof-assistant formalized). (b) Pod T w5 'generic on sparse stratum via containment' im(L_T) subset im(J_maps) RETRACTED (tangent necessary not sufficient; maps-only ranks 40-56 <64 at 16 exact points; phase1 full-77 maps-only rank64 dominance stands); Pod T PHASE2_RESULTS line33-34 'or combined [L_T|J] rank64' criterion FALSE (no claim used it; remove wording). (c) Pod L w1 early q2_milp.json invalid (malformed matrix/vertex indices as rows; claimed 10-set has 3 exact conflicts in Q_H^2; corrected did_not_complete; alpha(Q^2) only [20,27]) and q2_delsarte_lp sign/difference reversed/infeasible at n=1 (correct n1=theta; n2 incomplete); both retracted. (d) Pod A G_p n^p: trace derivation insufficient for d>1; n^p NOT disproved; open conjecture sum sigma^p >= d n^p; valid lower bounds only C5 sqrt5, C5^2 5, C7 corridor. (e) Pod A lead reporting bugs: gp_d2_complex_search worse than clique due starting witness value not retained; gp_rank7_manifold 4.164 inflated by numerical-zero singular values (thresholded 3.623456); lower_bound_relaxation equality sigma sum=14 not valid lower bound; general_d2_gradient best worse than clique. (f) Pod E w3 README row 'n=2 crystal s=.7/.8/.9' mislabeled uniform max-code distribution (support10,m=.1,Delta0) not true S13 crystal (support13,m=.09630123,Delta=.070727,ratio .061472); conclusion crystals fail remains true via true crystals. (g) Pod T w3 hard screen records 2,3,4 exact per log but maps not persisted -> reported-unverified; records 6,8,9 numeric only; 10-15/hard77 unscreened; Laurent 1-PS log only no weights/D persisted preliminary; border-rank LBs do not lower-bound subrank Q~. (h) Hygiene: Pod A worker c7-a-w5 created __pycache__ in Pod A phase2 dir at 13:53-13:57 (reported by w5; no pycache remained at lead final check 14:13). (i) Pod doc completeness at 14:13: L/E/A complete root reports; T has PHASE2_RESULTS/BLOCKER/LEDGER/ROSTER but no POD_REPORT; S has PHASE2_RESULTS only (no BLOCKER/LEDGER/POD_REPORT). (j) Q_H subgroup quotient concept prior art cycle18 Thm S18.1 (k=1,2 exhaustive); 49-vertex theta-tightness specialization new. (k) Pod S root docs: QH theta-tightness not a Pod S result; F2 wording cautions from Phase 1 still apply (not proved non-spectral; theta-tight numerical only).
- **Evidence files:**
  - runs/phase2/pod_v_verify/c7-v-w3/submission.json
  - runs/phase2/pod_v_verify/c7-v-w4/submission.json
  - runs/phase2/pod_v_verify/c7-v-w5/submission.json
  - runs/phase2/pod_v_verify/c7-v-w1/submission.json
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md

### P2-REFLEXIVE-MONOMIALS — Reflexive hom-density monomials f(G)=prod_F t(F,G^refl)^{e_F} (lead + w2 + w5)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|} is exactly strong-product multiplicative because I+A_{G⊠H}=(I+A_G)⊗(I+A_H). Candidate class: real-exponent monomials. Lead LP over 9 F (K2,P3,K3,P4,K1,3,C4,P5,C5,K1,4) + testbench validity + edgeless growth: min f(C7)=3.5>theta. w2 extended to all connected F<=5 (31) and to 38 F incl C6,C7,C8,C9,P6,P7,P8: 31-F LP gives 3.5; 38-F LP gives f(C7)=sqrt(10)=3.16227766<theta (and Theta_lo-pinned ~3.25884).
- **Evidence files:**
  - runs/phase2/pod_s_spectral/lead/PHASE2_LEAD_NOTES.md
  - runs/phase2/pod_s_spectral/lead/scripts/reflexive_monomial_lp.py
  - runs/phase2/pod_s_spectral/lead/outputs/reflexive_monomial_lp.json
  - runs/phase2/pod_s_spectral/w2_closure_hypotheses/scripts/reflexive_lib.py
  - runs/phase2/pod_s_spectral/w2_closure_hypotheses/scripts/01_reflexive_monomials.py
  - runs/phase2/pod_s_spectral/w2_closure_hypotheses/outputs/01_reflexive_monomials.json
  - runs/phase2/pod_s_spectral/w2_closure_hypotheses/scripts/02_validate_reflexive_candidates.py
  - runs/phase2/pod_s_spectral/w2_closure_hypotheses/outputs/02_validate_reflexive_candidates.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/hom_density_cert.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/reflexive_lp_repro.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/reflexive_counterexample.json
- **Laws checked:**
  - L0 normalization f(K_n)=1 (t(F,K_n^refl)=1); L3 exact multiplicativity f(G⊠H)=f(G)f(H) (proved from tensor identity) — the algebra is valid
  - positive exponents: f(Kbar_n)=n^{-sum e d_F}->0 for any edge-containing F, invalid (fails alpha(Kbar_n)=n) — Lemma 2.2 valid
  - negative exponents allowed but validity must be tested on ALL graphs incl disconnected; cohom monotonicity is NOT automatic (t(K2,C5)=3/5 > 3/7=t(K2,C7) while C5<=_c C7; t(K2) itself is anti-monotone on this pair)
- **Exact checks / receipts:**
  - EXACT (my independent scripts/32, outputs/32_reflexive_extended_check.txt/json): generated all 31 connected unlabeled F<=5; brute-force hom counts on C6^refl,C7^refl; verified hom(F,C7^refl)/7 == hom(F,C6^refl)/6 EXACTLY for all 31 F. Hence t(F,C7)=t(F,C6)(6/7)^{d_F}, f(C7)=f(C6)*(7/6)^{-sum e_F d_F}. Validity f(C6)>=alpha(C6)=3 and edgeless growth -sum e d>=1 then give f(C7)>=3*(7/6)=7/2=3.5 EXACTLY. LP optimum 3.5 (same as lead) is this identity (dual marginals -1,-0.15415068=-ln(7/6)); no strict sub-theta value in the 31-F class.
  - w2 01: lead_LP f(C7)=3.499999999999; extended over all connected F<=5 (before extras) f(C7)=3.5; updated 38-F extended_LP (extras C6,C7,C8,C9,P6,P7,P8) f(C7)=3.162277660168<theta, edgeless exponent 1.0; extended_LP_with_Theta_lo f(C7)=~3.2588407547; lead_LP_with_Theta_lo etc.
  - w5 reflexive_lp_repro: LP success f(C7)=3.500000000000005 (independent exponents), min validity margin -1.3e-14 at P7, edgeless exponent 1.0
  - w5 reflexive_counterexample (exact rational t values): lead_9F_LP fails validity already on K3⊔K1 (f=0.589688<alpha=2) and P3⊔K1 (f=2.846603<3); w2_extended_LP fails on K3⊔K1 (f=1.890425<2), K2⊔K1⊔K1 (f=0.287812<3), P3⊔K1 (f=2.144004<3); w2_extended_Theta_lo also fails same (1.76655<2, 0.295865<3, 2.072123<3)
  - w2 02: extended_LP fails validity on 12 random/connected graphs (e.g. rand_n9_12 f=0.528615<alpha=3; rand_n6_8 f=2.462255<4; rand_n7_2 f=3.315423<4) and on disconnected graphs; fails cohom monotonicity on conn5_2->conn5_21 (2.08622>2.00000, margin 0.0862); lead_LP fails monotonicity conn5_0->conn5_10 (1.0 vs 3.5e-9); extended_LP f(C7)=3.16228 < audited Theta_lo=3.25884075 so cannot be a valid upper bound; extended_LP_with_Theta_lo pinned to Theta_lo still invalid/monotone-failing
  - w2 02 identity all 31 hold; single density nonmonotone t_K2(C5)=3/5 > 3/7=t_K2(C7) for C5<=_c C7; extended_T w/ Theta_lo also fails
- **Proof gaps:**
  - Refuted as a strict engine: (i) over all connected F<=5 the class cannot beat 3.5>theta (exact identity); (ii) adding F with 6-9 vertices gives sub-theta LP optima but the extremal monomials are not valid upper bounds (disconnected/random counterexamples) and are not cohom-monotone. No candidate in this class is shown valid on all graphs. Larger F (>9 vertices) untested; not a proof of impossibility for arbitrary F, but the proposed LP mechanism is killed by explicit counterexamples.
  - w2's LP testbed omitted disconnected graphs (K3⊔K1 etc.); w5 supplies exact counterexamples. lead LP minimizer also fails validity on disconnected graphs.
- **Prior-art note:**
  - Graphon homomorphism densities and categorical products (reflexive graphs); hom-density algebra standard. t(F,K_n^refl)=1, t(F,I_n)=n^{c(F)-|V(F)|}.
- **Notes:**
  - Exact identity a_F(C7)=a_F(C6) for F<=5 is a clean new observation (also independently found by w2). Lead note complement-density example has a normalization slip: t(K2,C5bar)=2/5 not 0.2; t(K2,(C5⊠C5)bar)=16/25 not 0.32; nonmultiplicativity still holds (16/25 != 4/25).

### P2-ASYMMETRIC-CORNER-CLAMBDA — w4 asymmetric enlargement corner C_lambda(G)=conv(TH(Gbar) ∪ lambda VP(G))

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** For vertex-transitive G, f_lambda(G)=1/max(1/theta(G), lambda alpha(G)/n). w4: C5 tight for all lambda<=1; C7<theta requires lambda>7/(3theta)=0.70330542139; Kbar2 validity/C3 requires lambda<=1/2; also W32.3 product f(C7)f(C7bar)>=7 requires lambda<=7/(3theta) exactly (for lambda>0.5 f(C7)=7/(3lambda), f(C7bar)=theta(C7bar)). Hence no lambda gives a valid strict C7 point.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/01_asymmetric_enlargement.json
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/corner_ledger.json
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/README.md
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/submission.md
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/asymmetric_corner_cert.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/asymmetric_corner_cert.log
- **Laws checked:**
  - C1 normalization K1; C3 direct-sum compatibility; validity f>=alpha; W32.3 product f(C7)f(C7bar)>=7
  - Kbar2 forcing: C1+C3 force C(Kbar_m)=simplex, f(Kbar_m)=m; for lambda>1/2, (lambda,lambda) in C_lambda(Kbar2) has sum 2lambda>1 outside simplex; f_lambda(Kbar2)=1/lambda<2
- **Exact checks / receipts:**
  - thresholds: lambda_below_theta = 7/(3*theta(C7)) = 0.7033054213915806; 1/2 = 0.5; exact gap 0.2033054213915806>0; w5 asymmetric_corner_cert PASS, exact rational bracket lambda_min 9990733848941719167408001786146465954679226368/14205398600758343792487649404688207334766876723 .. 89202980794122492566142873090593446023921664/126833916078199498147211155399001851203275685 (~0.7033054214), gap to 1/2 0.2033054214
  - C5: f=sqrt5 for all lambda<=1 (sqrt5/2=1.118034 max); C7: valid iff lambda<=7/9, below theta iff lambda>7/(3theta), G27: valid iff lambda<=3/4 and <=7 iff lambda>=9/14 (window [9/14,3/4] but lambda>1/2 already kills Kbar2)
  - W32.3: f(C7)f(C7bar)>=7 iff lambda<=7/(3theta) — exactly opposite to f(C7)<theta; so any lambda lowering C7 violates product. Sample lambda=3/4: C7=3.111111<theta, G27=6<=7, but Kbar2=1.3333<2 and product 6.56418<7.
  - lambda=1/2: f(C7)=theta exactly; f(C7^2)=49/(0.5*10)=9.8<alpha(C7^2)=10 -> invalid; no strict improvement
- **Proof gaps:**
  - Exact incompatibility; no lambda survives. Single-corner convexity/set geometry is valid; the functor axioms C1/C3 fail together with validity for lambda>1/2.
- **Prior-art note:**
  - Corners of fractional vertex packing bodies / antiblockers; Lovasz theta, fractional clique cover, fractional Haemers; W32.3 complement-sacrifice window from Phase 0/1.
- **Notes:**
  - Clean exact kill; w5 exact rational certificate.

### P2-TENSOR-ROOT-CORNERS — w4 tensor-root corners D_k^A(G)={x>=0: x^{⊗k}∈C_theta(G^k)}, D_k^B(G)={x>=0: x^{⊗k}∈TH(Gbar^k)}

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** For vertex-transitive G both tensor-root sets have max geometric mean = 1/theta(G) (uniform point attains), so f=theta(G), never below: C5 sqrt5, C7 theta, C7^n theta^n, G27 9 (fails <=7). A: C1,C2-left proved, C4 open; B: C1,C4 proved, C2-left open; convexity, C2-right, C3 open for both. Strict enlargement D_2^A(C5)⊋TH(C5) witness x=(0.8,0.4,0,0,0.4) numerically verified.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/02_tensor_root_corners.json
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/scripts/02_tensor_root_corners.py
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/submission.md
- **Laws checked:**
  - C1 normalization; C2-left strong-product; C4 homomorphism monotonicity; C2-right/C3 open; spectral-point status NOT proved
  - value computation: max geo C_theta(G^k)=1/theta(G)^k (theta multiplicative); max geo TH(Gbar^k)=1/theta(G)^k for vertex-transitive (theta(G)theta(Gbar)=n); uniform point attains
- **Exact checks / receipts:**
  - C5 value sqrt5, C7 value theta=3.317667207394096, G27 value 9; C7² theta²=11.006915699; D_k strictly larger than TH on C5: x=(0.8,0.4,0,0,0.4) outside TH(C5) (CLARABEL and SCS infeasible), x⊗x∈C_theta(C5²) (both optimal)
  - values never <theta for vertex-transitive G; even if all axioms held, not a strict engine. G27=9>7 fails quality gate.
- **Proof gaps:**
  - Dead for strict sub-theta value; spectral point not established (C2-right/C3/convexity open) and irrelevant since value is theta.
- **Prior-art note:**
  - Theta-body corner/tensor power constructions; Lovasz theta multiplicativity; Vrana-type spectral points.
- **Notes:**
  - Useful structural note: tensor roots strictly enlarge TH on C5 but preserve value sqrt5 — shows finite-level value equality does not pin the corner.

### P2-SINGLE-CORNER-RIGIDITY — w4 set-level rigidity audit: C5 tightness of a single convex corner does NOT force equality with TH(C5)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** x=(0.8,0.4,0,0,0.4) outside TH(C5) but x^{⊗2}∈C_theta(C5²); conv(TH(C5)∪{x}) has max geo=1/sqrt5=0.447213595 (CLARABEL/SCS), so strictly larger convex corner with same C5 value. Claim (d) refuted for single convex corners; for C1-C4 functors open.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/outputs/03_claim_audit.json
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/scripts/03_claim_audit.py
  - runs/phase2/pod_s_spectral/w4_asymmetric_corners/submission.md
- **Laws checked:**
  - single convex corner (not a functor); numerical SDP feasibility; max geo computed after homogenization (w4 submission reports CLARABEL 0.447213595, SCS 0.447213834)
- **Exact checks / receipts:**
  - x outside TH(C5): CLARABEL and SCS infeasible; x⊗x∈C_theta(C5²): both solvers optimal; max geo ≈0.447213595≈1/sqrt5 within solver tolerance; w4 submission reports same_C5_value confirmed in README/submission (earlier 03_claim_audit.json had DCP error and same_C5_value False — resolved in updated output)
- **Proof gaps:**
  - Numerical SDP (not exact rational); statement only about a single convex corner, NOT a C1-C4 functor; no counterexample among C1-C4 functors; no Theta(C7) bound.
- **Prior-art note:**
  - Phase-0/1 corner rigidity question
- **Notes:**
  - Important negative audit result against an over-rigid claim; not a solution ingredient.

### P2-ESH-HIERARCHY — w3/w5 exact subgraph hierarchy (ESH) with exact k-vertex subgraph constraints on C5, C7, C7²

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Level-k theta SDP with exact subgraph constraints X[W] in STAB²(G[W]) for every k-vertex induced subgraph W. w3 01_esh_results: on C5, ESH_{3,4,5}(C5)=2.00000000=alpha(C5) (< theta(C5)=sqrt5); on C7, ESH_{3,4,5}(C7)=3.00000000=alpha(C7) (< theta(C7)=3.3177) — strict finite-level drop at n=1; on C7², ESH_3=11.006915728 and ESH_4=11.006915716 = theta(C7²)=11.006915699 within solver noise (NO drop at n=2); ESH_5(C7²) not completed in phase-2 timebox.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/scripts/eshlib.py
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/scripts/01_esh_results.py
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/outputs/01_esh_results.json
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/outputs/probe_esh_c7sq_k3.json
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/outputs/probe_esh_c7sq_k4.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/esh_recheck.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/esh_recheck.log
- **Laws checked:**
  - ESH_k is an upper bound on alpha (adds valid constraints), so ESH_k(G)>=alpha(G); on C5,C7 values 2,3 equal alpha; on C7² value>=alpha=10 and ≈theta²=11.0069
  - finite-level only: ESH_k(C7) = alpha(C7)=3 < theta at n=1 is NOT a Theta bound; the same k at C7² gives theta², so the finite drop does not persist. Need liminf_n ESH_k(C7^n)^{1/n}<theta for an all-n bound; data: n=1 root 3.0, n=2 root sqrt(11.0069157)=3.317667 = theta (no strict <theta at n=2). No closure/rate theorem supplied.
- **Exact checks / receipts:**
  - w3 01_esh_results: C5 k=3 2.00000000269 (ineq6), k=4 2.00000001998 (ineq4), k=5 2.00000004327 (ineq3); C7 k=3 3.00000000905 (ineq14), k=4 3.00000000535 (ineq17), k=5 2.99999999965 (ineq21); C7² k=3 11.00691572806178 (ineq164), k=4 11.006915716281691 (ineq2377, optimal_inaccurate); k=5 None not_completed
  - theta values: C5 2.2360679797; C7 3.3176671892; C7² exact 11.006915699018; ESH k3,k4 on C7² exceed exact theta² by +2.9e-8,+1.7e-8 (solver tolerance; no improvement); w5 esh_recheck PASS: orbit counts (C5 2,1,1; C7 4,4,3; C7² 63,627,5061) and probes within 1e-5 of theta²; no discrepancies
  - w3 03_other_bounds: theta'(C5)=2.236067978, theta'(C7)=3.317667201, theta'(C7bar)=2.109916312 all =theta; theta'(C7²)=11.0069274 vs theta(C7²)=11.0069308 (solver noise); no improvement over theta'
- **Proof gaps:**
  - ESH drops below theta only at n=1 (where it equals alpha=3, already the known exact independence number); at n=2 on C7² it is theta² within 3e-8 (no strict drop); no all-n closure theorem; finite-level laboratory data only. k=5 on C7² not completed. Cannot prove Theta(C7)<theta.
- **Prior-art note:**
  - Exact subgraph constraints / Lasserre-Schrijver-type theta hierarchies (Schrijver theta', Laurent); theta'=theta on C5,C7,C7bar already in Phase 0/1; Phase-1 local redundancy theorem explains redundancy at powers n>=2 for invariant relaxations.
- **Notes:**
  - Clean finite-level trap: ESH_3(C7)=3<theta would be a strict single-graph upper bound on alpha(C7) (trivially alpha=3), but ESH_3(C7²)=theta²; not a Theta bound and no strict rate.

### P2-INERTIA-BOUNDS — w3/w5 inertia (Cvetkovic) bounds on C7^n

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** alpha(G)<=n0+min(n+,n-) gives for C7^n bounds: n=1:3, n=2:21, n=3:117, n=4:825; roots 3, 4.5826, 4.8910, 5.3594 — grow far above theta^n (ratios to theta^n 0.904,1.908,3.204,6.810,...). I+A(C7) is not a valid adjacency inertia instance (nonzero diagonal would give 2<alpha=3).
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/outputs/02_inertia_bounds.json
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/scripts/02_inertia_bounds.py
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/inertia_bounds.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/inertia_bound.log
- **Laws checked:**
  - Cvetkovic inertia bound alpha<=n0+min(n+,n-) valid for adjacency matrices (zero diagonal); values checked by two independent scripts (w3,w5) using Kronecker sums; w5 also checks C5,C5²,C7bar,G27
- **Exact checks / receipts:**
  - w3 rows: C7 n=1 (n+,n-,n0)=(3,4,0) bound 3; n=2 (21,28,0) bound 21; n=3 (117,226,0) bound 117; n=4 (825,1576,0) bound 825; roots/theta^n: 0.90425,1.90789,3.20396,6.80962; growing
  - w5 inertia_bounds PASS: C5 bound2; C7 bound3; C7bar bound3; G27 bound6; C5² bound12; C7² bound24; C7³ bound171; C7⁴ bound1184; matches w3 for C7^n
  - inertia bound on C7^n is supermultiplicative-ish and explodes; e.g. n=2 bound 21 > theta²=11.007; useless as upper closure
- **Proof gaps:**
  - Classical bound; not competitive with theta on C7^n; no new candidate.
- **Prior-art note:**
  - Cvetkovic inertia bound (classical); spectral bound for Shannon capacity
- **Notes:**
  - Documented negative/prior-art; w5 corrects invalid use on I+A.

### P2-CLOSURE-OTHER-HYPOTHESES — w2 other closure hypotheses: target/cover closure, catalytic closure, ordinary hom-density monomials, operator norm

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** (a) Target closure f_beta(G)=inf{beta(T):G<=_cT} equals beta for cohom-monotone beta (trivial); for beta=Phi_box, f_beta(C7)=3 but f_beta(C7²)>=10>9=f_beta(C7)^2, so target closure is NOT submultiplicative. (b) Catalysis: F^cat_inf=inf_H F(G⊠H)/F(H), F^cat_sup=sup_H...; submultiplicative F => F^cat_sup=F; supermultiplicative F => F^cat_inf=F; theta/chibar_f/H_f multiplicative => both=F; alpha supermult => inf=alpha, sup at C5 >=α(C5²)/α(C5)=2.5>theta; rho_2 supermult => inf=rho_2(C5)=2<sqrt5 invalid; powder exponent p only p=1 valid; half-ratio sqrt(theta) gives 5^{1/4}<alpha(C5). (c) Ordinary loopless hom-density monomials C n^b prod t_F(G)^{a_F}, t_F=hom(F,G)/n^{|V(F)|}: any edge-containing F has t_F(K1)=0 and t_F(Kbar_m)=0, so finite nonzero at K1 forces all a_i=0; then M=C n^b, M(K1)=1 => C=1, cohom monotonicity K_n<=_cK1<=_cK_n forces M(K_n)=1 for all n => b=0, contradicting validity on Kbar_m (1<m). (d) F(G)=||I+A_G||_op=1+rho(A_G) exactly multiplicative but F(Kbar_m)=1<m invalid; |V|/(1+rho) at C5=5/3<2 invalid.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w2_closure_hypotheses/scripts/03_closure_other.py
  - runs/phase2/pod_s_spectral/w2_closure_hypotheses/outputs/03_closure_other.json
- **Laws checked:**
  - monotone closure identity; submultiplicativity preservation; catalysis identities; normalization/monotonicity on K_n and Kbar_m; validity f(Kbar_m)>=m
- **Exact checks / receipts:**
  - target closure Phi_box contradiction: f(C7)=3 exactly (alpha=3 lower, Phi_box(C7)=3 upper), f(C7²)>=alpha(C7²)=10, but if submultiplicative f(C7²)<=3²=9 -> impossible; exact assuming recorded Phi_box(C7)=3 and Phi_box>=alpha
  - catalysis numbers: theta(C5)^0.5=5^{1/4}=1.495<2=alpha(C5); alpha(C5²)/alpha(C5)=5/2=2.5; rho2(C5)=2; rho2(C5²)/rho2(C5)=5/2; chi(C5)=3, chi(C7)=3, chi(C7bar)=4; chi(C5bar orb Kbar2)=3 (coloring MILP)
  - ordinary t_K2: K1 0, Kbar2 0, K2 1/2, K3 2/3, C5 3/5, C7 3/7; argument exact
  - operator norm F(Kbar_m)=1<m; |V|/(1+rho(A_C5))=5/3<2
- **Proof gaps:**
  - No new candidate survives; target closure of Phi_box fails submultiplicativity exactly; catalysis of existing bounds reduces to the same theta-tight/known points; ordinary hom-density monomials and operator norm fail validity/normalization.
- **Prior-art note:**
  - Target-cover closure (Phase-0 closure theorem context); catalytic transformations; homomorphism densities of loopless graphs; operator-norm multiplicative bound
- **Notes:**
  - Reinforces that no simple closure/catalysis of theta/rho_2/Phi_box gives a strict engine; consistent with Phase-1 finite-min/closure obstructions.

### P2-THETA-PRIME-TYPE-REFINEMENT — w1 new candidate: Schrijver theta-prime type refinement F_{theta'}(C5,P)=limsup (1/n) log theta'(C5^n[T_{P_n}^n])

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** theta'(H)=Schrijver theta prime (theta SDP + X>=0); alpha<=theta'<=theta. Candidate F_{theta'} on C5 type classes. Proved: alpha<=theta'<=theta; graph-level cohomomorphism monotonicity of theta' (pushforward Y=PXP^T); upper bound & uniform-C5 pin F_{theta'}(C5,U)=log sqrt5; finite-level separation theta'(H_5(U))=29.0018117 < 30=theta(H_5(U)), alpha=25 exactly. Not proved: P1-P4 (concavity/subadditivity/P3), asymptotic gap lemma E', spectral point status. G27: theta'(G27)=9 fails <=7 quality signal.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w1_weighted_type/submission.md
  - runs/phase2/pod_s_spectral/w1_weighted_type/README.md
  - runs/phase2/pod_s_spectral/w1_weighted_type/outputs/01_vrana_obstruction.json
  - runs/phase2/pod_s_spectral/w1_weighted_type/outputs/02_small_types_n4.json
  - runs/phase2/pod_s_spectral/w1_weighted_type/outputs/03_named_types.json
  - runs/phase2/pod_s_spectral/w1_weighted_type/outputs/05_crosscheck_h5u.json
- **Laws checked:**
  - L1 alpha<=theta'<=theta (valid); finite values theta'>=alpha checked
  - L2 graph-level cohom monotonicity of theta' proved (Y=PXP^T, fibers cliques, X>=0, objective preserved) — proof audited valid
  - L3 strong-product/subadditivity/additivity for theta'/F_{theta'}: OPEN, not claimed; P1-P4 open
  - L6b/W32.3: any spectral point f<=theta pointwise forces f(C7)=theta; theta' is pointwise<=theta and G27=9 fails quality => cannot give f(C7)<theta if spectral
  - L5: theta'<theta at n=5 uniform is finite-level only; roots: theta'^(1/5)=1.9610, theta^(1/5)=1.9744, e^lambda=2.2361; no asymptotic gap theorem
- **Exact checks / receipts:**
  - w1 02: all 120 exact C5 types n=2,3,4: max|theta-alpha|=1.98e-10, max|theta'-theta|=1.54e-10, all theta=alpha=theta' within 1e-6; finite deficit logtheta/n - lambda in [-0.34657,+9.8e-9], count positive deficit 0; theta/e^{n lambda} in [0.375,1.00000004] (finite-level convergence to lambda, not asymptotic bound)
  - w1 03: H_5(U) N=120 edges=720 alpha=25 exact (HiGHS gap0); theta=29.99999998 (orbital), theta'=29.00181171; e^{5lambda}=55.9017; theta' root 1.96103; n=6 (2,1,1,1,1) alpha=45 exact, theta=45.000308, theta'=45.0000; n=7 types in 03b/03c finite only
  - MY INDEPENDENT CHECK (scripts/33, outputs/33_theta_prime_type5.txt): built all 120 words (permutations of 0..4, degree 12, edges 720); full 120x120 SCS theta=29.99999220 (2.68s), theta'=29.00183860 (3.51s), root theta' 1.96103; separation theta-theta'≈0.998 > solver noise, confirms finite-level strict separation. (CLARABEL full SDP attempt too slow, killed; SCS matches w1 full SDP SCS.)
  - w1 01: theta(C5)=sqrt5 < H_f(C5)=2.5; theta(C7)=3.317667<H_f(C7)=3.5; H_f(G27)<=rank_Q(I-A_G27)=7<9=theta(G27); no single known point realizes min on C5/C7 vs G27; rank 7 exact rational
  - w1 05 crosscheck: full SDP SCS theta=29.9999922, theta'=29.0018386; orbital reference theta=29.99999998, theta'=29.00181171 (diff 2.7e-5)
- **Proof gaps:**
  - F_{theta'} is NOT a verified spectral point: P1-P4 (especially multiplicative/subadditive laws; only graph-level cohom monotonicity and uniform-C5 pin proved) and evaluation lemma E' are open; theta' fails G27 quality (9>7) and is pointwise<=theta so W32.3 would force f(C7)=theta even if spectral. No f(C7)<theta obtained. Finite separation 29.0018<30 is finite-level laboratory data, not an all-n bound.
- **Prior-art note:**
  - Schrijver theta' (1979); Vrana's type refinement framework (P1-P4, Prop 3.4, Thm 1.2); Marton lambda / theta-body; Phase-0 F_pin candidate analysis; W32.3 complement sacrifice.
- **Notes:**
  - Valuable finite-level first strict type-class theta'<theta separation; candidate at best weighted-category (C5[q]), not C7.

### P2-WEIGHTED-C5-VRANA-OBSTRUCTION — w1: weighted-C5 / Vrana refinement route — what a strict weighted-type gap can and cannot give

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** A strict weighted-pentagon fixed-type gap (C(C5,P*)<lambda(C5,P*)) yields via G-join formula + Zuiddam a spectral point f with f(C5[q])=Theta(C5[q])<theta(C5[q]) on the weighted blow-up C5[q] (742 vertices), NOT f(C7)<theta. No recorded inequality links C7 to the weighted blow-up. W32.3: any spectral point f<=theta pointwise satisfies f(C7)=theta (f(C7)f(C7bar)>=7, f(C7bar)<=theta(C7bar)=7/theta => f(C7)>=theta); strict C7 point needs f(C7bar)>theta(C7bar)=2.109916264. Weighted-C5 gap supplies no such value.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w1_weighted_type/submission.md
  - runs/phase2/pod_s_spectral/w1_weighted_type/outputs/01_vrana_obstruction.json
  - runs/phase2/pod_s_spectral/lead/PHASE2_LEAD_NOTES.md
- **Laws checked:**
  - W32.3 complement sacrifice: valid spectral point f with f<=theta pointwise forces f(C7)=theta (since 7<=f(C7)f(C7bar)<=f(C7) theta(C7bar)); need f(C7bar)>theta(C7bar) to lower C7
  - weighted-category point: G-join formula, Zuiddam's theorem; conclusion only for C5[q]; weighted-C5 gap is NOT A PROOF ROUTE to Theta(C7)<theta (reaffirms Phase-0 PV-CORR-WC5-01)
  - known point crossing: theta better on C5/C7, H_f better on G27 (rank7), no single known point realizes min on all; data on C5 types does not select C7 minimizer
- **Exact checks / receipts:**
  - theta(C5)=2.2360679775 < H_f(C5)=2.5; theta(C7)=3.3176672074 < H_f(C7)=3.5; H_f(G27)<=7<9=theta(G27); rank_Q(I-A_G27)=7 exact rational
  - theta(C7bar)=7/theta(C7)=2.109916264174742; W32.3 window for strict C7: f(C7bar)>2.109916264; weighted-C5 gap gives no C7bar value
  - phase-0 correction PV-CORR-WC5-01: Theta_w(P*) sits on lower-bound side (Theta(C7)^5>=Theta_w(H6); Theta_w(P*)<=...<=322+Theta_w(Q)); no Step-19 upper-bound w.r.t. C7
- **Proof gaps:**
  - No new spectral point on C7; weighted-type route at best produces weighted-category points; exact missing global P1-P4 extension with C7 bound not constructed.
- **Prior-art note:**
  - Vrana 1903.01857 (spectral points, Prop 3.4, Prop 3.10, Thm 1.2); Zuiddam; Phase-0 PV-CORR-WC5-01; W32.3 complement sacrifice
- **Notes:**
  - Important S0 reinforcement: weighted-C5 strict gap remains NOT A PROOF ROUTE to Theta(C7)<theta; w1 independently re-derives obstruction.

### P2-OTHER-BOUNDS-AND-PRIOR-ART — w3 other nonconic/non-theta bounds: Schrijver theta', fractional clique cover, rank/box/H_f/G_p prior art

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** theta'=theta on C5,C7,C7bar (and C7² within solver noise); fractional clique cover chi_bar_f(C7^n)=(7/2)^n rate 3.5>theta; fractional Haemers H_f(C7)=7/2>theta; PSD box Phi_box(C7²)<=11, C7⁴<=147 (root 3.482>theta); anisotropic/rank/orthogonal/G_p(Schatten) all >=3.508>theta or >=theta; no sub-theta all-n bound from these families.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/outputs/03_other_bounds.json
  - runs/phase2/pod_s_spectral/w3_nonconic_invariants/scripts/03_other_bounds.py
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/phi_box_cert.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/phi_box_cert.log
- **Laws checked:**
  - valid upper bounds >=alpha; validity on C7/C7²; closure rate vs theta; PSD box/submultiplicativity failure
  - theta' values via SDP; fractional clique cover formula for vertex-transitive graph (n/omega)^n?
- **Exact checks / receipts:**
  - w3: theta'(C5)=2.236067978, theta'(C7)=3.317667201, theta'(C7bar)=2.109916312; fractional clique cover values 3.5,12.25,42.875,150.0625,... roots all 3.5; chi_bar_f(C7^n)=(7/2)^n
  - w5 phi_box_cert PASS: C5/C7 r_+=2 (exact integer rank-2 Gram; rank-1 impossible), Phi_box=3; C7² Vint 49x10 exact integer Gram: diag>0, all 980 nonedges strictly <0, rank mod 1000003 =10 => r_+<=10, Phi_box<=11; sqrt(11)=3.31662479<theta (theta rational bracket lo^2>11); C7⁴ rank146 witness: shape 2401x146, all 2,785,160 nonedges negative, diag positive; Phi_box<=147 root 147^{1/4}=3.482>theta
  - w5 inertia counts match; theta' C7² ~11.00693 vs exact theta² 11.0069157 (solver noise; no strict improvement)
- **Proof gaps:**
  - All these bounds are equal to/above theta or give closure rates >=theta; none yields a new strict engine. PSD box not submultiplicative (Phi(C7)²=9<10<=Phi(C7²)); root 3.482>theta.
- **Prior-art note:**
  - Pod A Phase 1 (PSD box, Schatten-p, rank bounds); W-01/H22 fractional Haemers; Schrijver theta'; fractional clique cover; theta-body entropy
- **Notes:**
  - w5 certifies PSD-box facts exactly; no new candidate.

### P2-W5-CERTIFICATIONS — w5 phase-2 independent certification suite (hom densities, reflexive LP, counterexamples, VSC, ESH, inertia, corners, PSD box)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Independent exact/numeric rechecks: exact t(F,G^refl) tables; multiplicativity; complement counterexample; negative monomial nonmonotone; reflexive LP reproduction f(C7)=3.5 (9 F) and counterexamples to w2/lead LP extremals; VSC recompute; ESH orbit/probe rechecks; inertia bounds; asymmetric corner exact bracket; PSD-box cert; anchor recheck.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/hom_density_cert.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/reflexive_lp_repro.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/reflexive_counterexample.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/vsc_recompute.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/esh_recheck.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/inertia_bounds.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/asymmetric_corner_cert.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/phi_box_cert.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/anchors_recheck.json
  - runs/phase2/pod_s_spectral/w5_phase2_cert/outputs/phase2_audit_report.json
- **Laws checked:**
  - all exact checks in Q where claimed; solver values labelled; tolerance rules (rho_2 below alpha = solver error; CLARABEL/SCS comparisons)
- **Exact checks / receipts:**
  - hom_density_cert PASS: K2 C5 3/5, C5²9/25, C7 3/7, C7²9/49; K3 C5 7/25, C5²49/625, C7 1/7, C7²1/49; P3 C5 9/25, C7 9/49; C4 C5 19/125, C7 19/343; K_n=1, Kbar2=1/2,1/4; complement t(K2,C5bar)=2/5, t(K2,(C5²)bar)=16/25 (not multiplicative: 16/25≠4/25); negative monomial f=1/t(K2): C5 5/3, C7 7/3; monotone violation on pair with values 9/5,9/7
  - reflexive_lp_repro: f(C7)=3.500000000000005, min margin -1.3e-14 at P7, edgeless 1.0; independent exponents
  - reflexive_counterexample PASS: see P2-REFLEXIVE-MONOMIALS exact counterexamples
  - vsc_recompute: prior values 2,3,5,10.93672207,... matched within solver tolerance (CLARABEL C5^1 2.0000000836, C7 3.0000000121, C5²5.0000000047; ...); discrepancies listed
  - esh_recheck PASS; inertia_bound PASS; asymmetric_corner_cert PASS exact rational bracket; phi_box_cert PASS; anchors_recheck PASS; selftests PASS
- **Proof gaps:**
  - Certifies finite-level values and counterexamples; does not create a new strict all-n bound.
- **Prior-art note:**
  - Phase-0/1 certification practice
- **Notes:**
  - w5 report flags: lead complement-density normalization slip; LP extremals nonunique/ill-conditioned; ESH probes above exact theta² by solver tolerance; w3 theta(C7²) value differs 1.5e-5 from exact due inaccurate solver.

### P2-QH-THETA-TIGHTNESS-PODS — Q_H theta-tightness: Pod S phase-2 contribution check + independent Q_H calibration

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NOT_A_CANDIDATE  |  **Auditor:** c7-v-w2
- **Claim:** Pod S phase-2 files (through audit snapshot) contain NO mention of Q_H / quotient graphs / coset lines and no closure/spectral-point claim about Q_H theta-tightness. My independent calibration: all 8 Q_H (H=<(1,b,c)>, bc=±1 mod7) have |S_H|=26, degree 26, Lovasz theta SDP 5.216754757 = theta(C7)^3/7=5.21675475274 to 4.3e-9, alpha=4 exact (HiGHS MILP optimal for all 8).
- **Evidence files:**
  - runs/phase2/pod_s_spectral/README.md (no Q_H content; grep 0 hits)
- **Laws checked:**
  - Q_H own laws: a bounded relaxation evaluated on Q_H must satisfy F(Q_H)>=alpha(Q_H)=4 and (if a valid upper bound on Theta(Q_H)) >= Theta(Q_H)>=alpha=4; theta(Q_H)=5.21675475 is an upper bound on Theta(Q_H), NOT equality; proving Theta(Q_H)=theta(Q_H) needs all-n lower family reaching rate 5.21675475 (n=1 alpha=4<5.217; n=2 greedy 17 code rate 17^{1/2}=4.123 from Pod L phase2 >4 but far below 5.217); a strict upper bound Theta(Q_H)<theta(Q_H) would kill this equality route
- **Exact checks / receipts:**
  - scripts/30_qh_calibrate.py outputs/30_qh_calibration.txt/json: 8 lines (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4); each |S|=26, degree 26; theta SDP CLARABEL 5.216754757 optimal; theta^3/7=5.216754752740535; diff 4.31e-9; alpha MILP 4 status 0 for all 8
  - grep -rIn 'Q_H|QH|quotient|coset' runs/phase2/pod_s_spectral -> 0 hits (through audit snapshot). Pod S phase-2 work is weighted-type/Vrana (w1), reflexive monomials (lead,w2), ESH/inertia/theta' (w3), asymmetric/tensor corners (w4), certification (w5).
- **Proof gaps:**
  - No Pod S phase-2 Q_H claim to audit; Q_H theta-tightness remains OPEN (Pod L phase2 is attacking it separately). My calibration only verifies the target's basic values; it neither proves nor refutes Theta(Q_H)=theta(Q_H).
- **Prior-art note:**
  - Pod L phase1/phase2 Q_H target: theta(Q_H)=theta(C7)^3/7, alpha=4; if Theta(Q_H)=theta(Q_H) then Theta(C7)=theta; Pod L phase2 reports all 8 Q_H linearly equivalent (one isomorphism class) and greedy 17-set in Q_H^2 (rate 4.123)
- **Notes:**
  - Explicit answer to lead: Pod S phase 2 does NOT contribute Q_H theta-tightness claims; only closure/spectral candidates (all refuted/conditional) relevant in general.

### P2-FINAL-ROOT-DOCS-AUDIT — Pod S phase-2 root docs (14:13): README, LEDGER Q1-Q24, BLOCKER B1-B5, PHASE2_RESULTS, POD_REPORT, ROSTER audited for overclaim / S0 weighted-C5 / F2 wording / reflexive status

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root docs present 14:13 EST (108 files at snapshot). Headline: no corridor movement; no new admissible strict monotone multiplicative invariant/closure below theta; no unproved all-n claim promoted. Reflexive monomial hypothesis exact-falsified for F<=5 (LP 3.5 via identity) and larger-F sub-theta extremals invalid on disconnected graphs/monotonicity; ESH/inertia/theta'/Phi_box/VSC theta-tight or invalid; C_lambda killed; tensor-root open but value theta; weighted-type yields only weighted-category points not C7; F_{theta'} live finite-level only with G27 fail and P1-P4 open.
- **Evidence files:**
  - runs/phase2/pod_s_spectral/README.md
  - runs/phase2/pod_s_spectral/LEDGER.md
  - runs/phase2/pod_s_spectral/BLOCKER.md
  - runs/phase2/pod_s_spectral/PHASE2_RESULTS.md
  - runs/phase2/pod_s_spectral/POD_REPORT.md
  - runs/phase2/pod_s_spectral/POD_REPORT.json
  - runs/phase2/pod_s_spectral/ROSTER.json
- **Laws checked:**
  - no overclaim check: root docs label LP 3.5 numerical, ESH probes tolerance-limited, F_{theta'} finite-level only/open, tensor-root axioms open and value theta; no strict Theta bound claimed; corridor unchanged
  - S0 weighted-C5 compliance: BLOCKER B4 says strict C(C5,p*)<lambda(p*) gives a new point only for weighted blow-up category, no C7 conclusion follows; PHASE2_RESULTS 4 says weighted-C5 reduction remains broken/not established; LEDGER Q12 PROVED/OBSTRUCTION; w1 submission Sec 1.3 re-derives obstruction and W32.3; NO relapse to 'weighted-C5 gap => Theta(C7)<theta'
  - F2 wording: root docs only say 'theta-tight rho2 closure' / 'numerically theta-tight' in focus and list fixed-level Lasserre rho_2 a_n->theta as evidence; no assertion F_2 is a spectral point or theta-tight theorem; Phase-1 overclaims not repeated
  - reflexive hypothesis status: Q1-Q7 correct: Q1 exact multiplicative PROVED; Q3 positive exponents killed; Q4 single negative killed; Q5 LP 3.5 (for F<=5) ; Q6 exact C6->C7 identity for 31 F<=5 PROVED; Q7 larger-F sub-theta points FALSIFIED globally on disconnected graphs + monotonicity
- **Exact checks / receipts:**
  - root docs present 14:13:06-14:13:47 (README, LEDGER, BLOCKER, PHASE2_RESULTS, POD_REPORT.md/json, ROSTER); 108 files; my snapshot outputs/pod_s_snapshot_final.json
  - weighted-C5 grep: BLOCKER B4 'strict C(C5,p*)<lambda(C5,p*) gives a new point only for weighted blow-up category; no C7 conclusion follows'; PHASE2_RESULTS 4 'weighted-C5 reduction remains broken'; PHASE2_RESULTS 9.4 'not established (Phase 0 audit)'; no claim 'gap implies Theta(C7)<theta'
  - F2 grep: README 'theta-tight rho2 closure' (focus line), PHASE2_RESULTS 'numerically theta-tight'; no 'not a spectral point' or unqualified theta-tight theorem; BLOCKER B1 lists rho_2 deficits halve as evidence r_n->1
  - LEDGER Q1-Q24 match worker files; Q24 NONE FOUND; POD_REPORT verdict no new strict point; corridor unchanged
- **Proof gaps:**
  - Minor doc inaccuracies (not overclaims): (1) root docs say 'all 38 connected F<=5' (PHASE2_RESULTS 2.2, LEDGER Q5, POD_REPORT) — there are only 31 connected unlabeled F<=5; 38 = 31 plus C6,C7,C8,C9,P6,P7,P8. (2) Root docs/w5 call LP optimum 3.5 'numerical, not an exact rational proof'; however w2 found and my scripts/32 independently verified exactly hom(F,C7)= (7/6)hom(F,C6) for all 31 F<=5, which gives an exact proof that any monomial over F<=5 with f(C6)>=3 and edgeless growth >=1 has f(C7)>=3.5>theta. So the F<=5 bound IS exact (LP computation itself numeric but its value explained by exact identity). (3) PHASE2_RESULTS 2.2 says '38 F' with F<=5 wording as above. (4) POD_REPORT typo 'weighted-bloy-up'. (5) w3 theta(C7^2) invariant SDP value 11.00693076 differs 1.5e-5 from exact theta^2 due optimal_inaccurate; w5 flags; ESH probes at 11.0069157 are closer.
  - F_{theta'} and tensor-root candidates remain OPEN (not refuted); no proof of any strict C7 bound.
- **Prior-art note:**
  - Phase-0/1 ledgers; W32.3; Vrana; Schrijver; Gaar ESH; Cvetkovic
- **Notes:**
  - Root docs honest overall: no solution, no late overclaim; S0 maintained; reflexive hypothesis clearly marked falsified for F<=5 and invalid for larger-F LP points; only minor count/numerical-proof wording fixes needed.

### P2-T1 — New sparse escape supports: P3 random-greedy 60 distinct inclusion-maximal hyperedge-free supports sizes {15:2,16:8,17:22,18:22,19:4,20:2}; all-ones ranks 12 drops (10 type(7,6,7), 2 type(7,7,6)) + 46 (7,7,7); 7 rank-(7,6,7) have neither coordinate-W nor A=B block-partition certificate. 77 MILP: 31 distinct supports sizes {34:24,33:5,32:1,31:1}; all escape-free and inclusion-maximal; all-ones ranks 16 (7,7,7), 11 (7,7,6), 4 (7,7,5); 15 escape both coordinate-W and block tests (4 rank-5,8 rank-6,3 rank-7). Circulant/algebraic families screened. New functionals fail M1/M2/M3. Koszul border-rank lower bounds reported.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED EXACT CLASSIFICATION + NEGATIVE RESULTS (SOME KOSZUL/REPORT ITEMS NOT RE-DERIVED)  |  **Auditor:** c7-v-w3
- **Claim:** New sparse escape supports: P3 random-greedy 60 distinct inclusion-maximal hyperedge-free supports sizes {15:2,16:8,17:22,18:22,19:4,20:2}; all-ones ranks 12 drops (10 type(7,6,7), 2 type(7,7,6)) + 46 (7,7,7); 7 rank-(7,6,7) have neither coordinate-W nor A=B block-partition certificate. 77 MILP: 31 distinct supports sizes {34:24,33:5,32:1,31:1}; all escape-free and inclusion-maximal; all-ones ranks 16 (7,7,7), 11 (7,7,6), 4 (7,7,5); 15 escape both coordinate-W and block tests (4 rank-5,8 rank-6,3 rank-7). Circulant/algebraic families screened. New functionals fail M1/M2/M3. Koszul border-rank lower bounds reported.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/escape_search_p3.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/escape77_milp.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/outputs/audit_O7_escape_krawczyk.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/README.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/submission.json
- **Laws checked:**
  - escape-free w.r.t. exact hyperedge lists
  - inclusion-maximality
  - exact flattening ranks over Q/mod primes
  - coordinate projection/block ansatz certificates
  - functional axiom counterexamples
- **Proof gaps:**
  - No Q=3 certificate and no infeasibility proof for hard candidates; 7 P3 + 15 77 supports remain only numerically probed.
  - Koszul LBs not re-derived by auditor; no implication to Q~<theta.
- **Prior-art note:**
  - New phase-2 sparse candidates extending phase-0/1 escape loci.

### P2-T2 — Lead O7 = [(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)] (7 P3 off-diag, diag+O7 14 nnz): blocks all 35 coordinate 4-subsets W, is inclusion-minimal, min coordinate-blocking set MILP=7; escapes P3 (E_D) and F357 monomial hyperedges; exact rational block-ansatz certificate (A=B blocks [[0,1,2,5],[3],[4],[6]], C rows) gives (A x B x C)T=D4 over Q; hence Q(T)>=4. All O7 triples are clique tuples (mask7).

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** Lead O7 = [(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)] (7 P3 off-diag, diag+O7 14 nnz): blocks all 35 coordinate 4-subsets W, is inclusion-minimal, min coordinate-blocking set MILP=7; escapes P3 (E_D) and F357 monomial hyperedges; exact rational block-ansatz certificate (A=B blocks [[0,1,2,5],[3],[4],[6]], C rows) gives (A x B x C)T=D4 over Q; hence Q(T)>=4. All O7 triples are clique tuples (mask7).
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/agents/c7-pod-t/scripts/block_ansatz_O7.py
  - runs/phase2/pod_t_tensor/agents/c7-pod-t/outputs/block_ansatz_O7_cert.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/o7_check.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/outputs/audit_O7_escape_krawczyk.json
- **Laws checked:**
  - exact rational D4 restriction
  - coordinate W blocking
  - monomial hyperedge escape
  - fitting support
- **Prior-art note:**
  - New phase-2 lead object.

### P2-T3 — Exactly 11 of the 16 phase-1 exact-certificate supports are coordinate-sealed: there exists W (4-subset) with no non-diagonal support triple inside W^3; then coordinate projection onto W gives D4<=T for EVERY tensor in that support stratum with nonzero diagonal, hence all-T Q(T)>=4 on those 11 strata. List: T_w4_rank4_P3, T_sparse_edge01, T_sparse_p3_extra14, T_sparse_random_P3_8, T_sparse_random_P3_12, T_sparse_random_77_S357_20, T_sparse_random_77_S367_20, T_cover, T_O20_extraheavy_allones_357/367/567. Other 5 only point block-ansatz certs.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED + EXACT  |  **Auditor:** c7-v-w3
- **Claim:** Exactly 11 of the 16 phase-1 exact-certificate supports are coordinate-sealed: there exists W (4-subset) with no non-diagonal support triple inside W^3; then coordinate projection onto W gives D4<=T for EVERY tensor in that support stratum with nonzero diagonal, hence all-T Q(T)>=4 on those 11 strata. List: T_w4_rank4_P3, T_sparse_edge01, T_sparse_p3_extra14, T_sparse_random_P3_8, T_sparse_random_P3_12, T_sparse_random_77_S357_20, T_sparse_random_77_S367_20, T_cover, T_O20_extraheavy_allones_357/367/567. Other 5 only point block-ansatz certs.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/outputs/stratum_dominance_exact.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/OBSTRUCTION_P2.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/submission.json
- **Laws checked:**
  - support lattice reconstruction
  - coordinate projection certificate for all tensors in stratum
  - count of coordinate-sealed supports
- **Proof gaps:**
  - Only 11 of 16 supports; not a classification of all sparse escape supports or all sparse tensors.
- **Prior-art note:**
  - New phase-2 all-T coordinate-projection stratum theorem.

### P2-T4 — w1 constructs exact rational D4 solution points inside lead O20 support and each O34 support lattice using W=[0,2,4,6], coordinate projection maps A=B=C=P_W, and deterministic random integer weights 1..5 on remaining support entries: O20_lead (25 nz, maps-only rank 47), O34_F357 (39 nz, rank 54), O34_F367 (36 nz, rank48), O34_F567 (39 nz, rank56). These are special exact points; no rank-64 maps-only point found; numeric ranks up to 60/59/61/63 (not proofs).

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT FRAGMENT (SPECIAL POINTS ONLY; DOMINANCE OPEN)  |  **Auditor:** c7-v-w3
- **Claim:** w1 constructs exact rational D4 solution points inside lead O20 support and each O34 support lattice using W=[0,2,4,6], coordinate projection maps A=B=C=P_W, and deterministic random integer weights 1..5 on remaining support entries: O20_lead (25 nz, maps-only rank 47), O34_F357 (39 nz, rank 54), O34_F367 (36 nz, rank48), O34_F567 (39 nz, rank56). These are special exact points; no rank-64 maps-only point found; numeric ranks up to 60/59/61/63 (not proofs).
- **Evidence files:**
  - runs/phase2/pod_t_tensor/agents/c7-t-w1/outputs/phase2_strata.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w1/outputs/phase2_strata.log
  - runs/phase2/pod_t_tensor/agents/c7-t-w1/submission.json
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
- **Laws checked:**
  - exact D4 restriction over Q
  - support lattice membership
  - maps-only Jacobian rank mod two primes
- **Proof gaps:**
  - No maps-only rank64 point in O20/O34 sparse lattices; generic sparse-stratum dominance remains open.
- **Prior-art note:**
  - New phase-2 coordinate Ansatz points.

### P2-T5 — REPAIRED 40-row interval Krawczyk certificate for O34_allones: original 36x36 one is invalid/withdrawn. Repaired version enforces ALL 40 distinct equations of the swap-symmetric ansatz (64 output rows collapse to 40 under exact symmetry; 16 variables fixed, 40 free) and reports KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS for F357 and F367, giving existence of real maps (A x B x C)T=D4 hence Q(T)>=4 over R/C; F567 reports NO_RANK40_SYMMETRIC_POINT (best rank39) and remains numeric-only.

- **Pod/source:** T  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED EXACT PROOF FOR O34_ALLONES F357 AND F367; OPEN / NUMERIC-ONLY FOR O34_ALLONES F567; ORIGINAL 36-ROW REFUTED/WITHDRAWN  |  **Auditor:** c7-v-w3
- **Claim:** REPAIRED 40-row interval Krawczyk certificate for O34_allones: original 36x36 one is invalid/withdrawn. Repaired version enforces ALL 40 distinct equations of the swap-symmetric ansatz (64 output rows collapse to 40 under exact symmetry; 16 variables fixed, 40 free) and reports KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS for F357 and F367, giving existence of real maps (A x B x C)T=D4 hence Q(T)>=4 over R/C; F567 reports NO_RANK40_SYMMETRIC_POINT (best rank39) and remains numeric-only.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/scripts/p2_krawczyk40.py
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/outputs/p2_krawczyk40.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/outputs/p2_krawczyk40.log
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/outputs/p2_summary.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/submission.json
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/submission.json
- **Laws checked:**
  - exact swap invariance of T and Phi
  - 40 distinct output equations cover all64 via symmetry
  - outward-rounded interval Krawczyk inclusion
  - exact rational center / Jacobian
  - IFT-free existence theorem
- **Proof gaps:**
  - F567 O34_allones has no Q>=4 proof (no rank40 symmetric point found; Krawczyk route fails).
  - Krawczyk interval certificate relies on standard IEEE-754 binary64 round-to-nearest Python semantics and outward nextafter; no formal proof assistant check, but independent reimplementation reproduced inclusion/margins.
- **Prior-art note:**
  - New phase-2 repair; supersedes invalid 36-row version.

### P2-T6 — Criterion corrections/retractions: (a) maps-only Jacobian rank64 is the valid sufficient dominance criterion; combined rank64 including deltaT columns is INSUFFICIENT; (b) w5's containment criterion im(L_T) subset im(J_maps)/rank([L_T|J])=rank(J) is only first-order necessary and NOT sufficient for generic dominance (earlier draft generic_on_stratum_proved:true retracted to false for all16); no sparse-stratum dominance proved; (c) w3 original 36-row Krawczyk withdrawn.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTIONS/RETRACTIONS (WITH RESIDUAL ROOT-DOC WORDING ERRATUM)  |  **Auditor:** c7-v-w3
- **Claim:** Criterion corrections/retractions: (a) maps-only Jacobian rank64 is the valid sufficient dominance criterion; combined rank64 including deltaT columns is INSUFFICIENT; (b) w5's containment criterion im(L_T) subset im(J_maps)/rank([L_T|J])=rank(J) is only first-order necessary and NOT sufficient for generic dominance (earlier draft generic_on_stratum_proved:true retracted to false for all16); no sparse-stratum dominance proved; (c) w3 original 36-row Krawczyk withdrawn.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w1/outputs/phase2_strata.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/outputs/verify_stratum_dominance.log
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/submission.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w5/OBSTRUCTION_P2.md
- **Laws checked:**
  - IFT/smoothness logic
  - counterexample to containment criterion
  - rank computations exact
- **Proof gaps:**
  - Sparse-stratum generic dominance OPEN: no maps-only rank64 point found in O20/O34 lattices.
- **Prior-art note:**
  - Phase-1 maps-only rank64 dominance remains valid; containment tangent-only criterion refuted.

### P2-T7 — w4 algebraic families (45 records) and new functional probes: no new H passes M1-M3; flattening entropy fails M1 (explicit restriction counterexample), F2 analytic rank fails M3 (log2(16/9)=0.830075<2), Koszul-ratio fails M2; algebraic families give some new rank-(7,7,6) tensors with exact coordinate certificates; Koszul border-rank LBs T_Q4 7, O20 8, O34 9, O7 8, new rank5/6 8; O7 verified; no exact rank<4; all ranks>=4 floor.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / SCREENING FRAGMENT (KOSZUL LBS REPORTED-NOT-REDERIVED; NO POSITIVE CLAIM)  |  **Auditor:** c7-v-w3
- **Claim:** w4 algebraic families (45 records) and new functional probes: no new H passes M1-M3; flattening entropy fails M1 (explicit restriction counterexample), F2 analytic rank fails M3 (log2(16/9)=0.830075<2), Koszul-ratio fails M2; algebraic families give some new rank-(7,7,6) tensors with exact coordinate certificates; Koszul border-rank LBs T_Q4 7, O20 8, O34 9, O7 8, new rank5/6 8; O7 verified; no exact rank<4; all ranks>=4 floor.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/README.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/submission.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/algebraic_families.log
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/koszul_candidates.log
  - runs/phase2/pod_t_tensor/agents/c7-t-w4/outputs/functionals_probe.json
- **Laws checked:**
  - functional axioms M1/M2/M3
  - exact ranks of algebraic families
  - Koszul border-rank bounds
  - classification scope
- **Proof gaps:**
  - No proof any hard tensor has Q=3 or Q<4; no new H.
- **Prior-art note:**
  - Extends phase-1 negative entropy/cut checks; no duplication issue.

### P2-T8 — w3 hard-candidate screen (partial) and Laurent 1-PS search: P3rec0,1,5,7 coordinate W exact Q>=4; P3rec2,3,4 block ansatz A=B exact Q>=4 (maps not persisted in JSON); P3rec6,8,9 numeric-only residual ~1e-16; P3rec10-15 and 15 hard 77 candidates not screened. Laurent 1-PS random search logged F357 RESULT 4_matching_direct after161s but exact weights/D were NOT persisted; F367/F567 unfinished -> preliminary/unverified, not a certificate.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** PARTIAL / NUMERIC-ONLY / PRELIMINARY (NOT CERTIFICATES FOR REC2/3/4 MAPS OR LAURENT RESULT AS PERSISTED; COORDINATE REC0/1/5/7 AND ROOT STATUS LABELLING VALID)  |  **Auditor:** c7-v-w3
- **Claim:** w3 hard-candidate screen (partial) and Laurent 1-PS search: P3rec0,1,5,7 coordinate W exact Q>=4; P3rec2,3,4 block ansatz A=B exact Q>=4 (maps not persisted in JSON); P3rec6,8,9 numeric-only residual ~1e-16; P3rec10-15 and 15 hard 77 candidates not screened. Laurent 1-PS random search logged F357 RESULT 4_matching_direct after161s but exact weights/D were NOT persisted; F367/F567 unfinished -> preliminary/unverified, not a certificate.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/outputs/p2_hard_screen.log
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/outputs/p2_degen_search.log
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/submission.json
  - runs/phase2/pod_t_tensor/agents/c7-t-w3/README.md
- **Laws checked:**
  - exact coordinate/block certificates where persisted
  - numeric-only labelling
  - degeneration certificate persistence
- **Proof gaps:**
  - Hard P3 rec10-15 and all hard 77 candidates not screened; rec2/3/4 maps unpersisted; Laurent certificate not persisted.
- **Prior-art note:**
  - Phase-2 w3 partial work; superseded where Krawczyk40/11-strata apply.

### P2-T9 — Overall: no corridor move; no Q(T)=3 sound tensor, no certified Q~(T)<theta, no admissible H(T)<theta. Updated ML-P2 blocker. Known lower bounds: dense/generic P3/77 monomial seals; generic full-77 Q>=4; 11 coordinate-sealed strata all-T; 16 exact points Q>=4; O7; w1 special points; O34_allones F357/F367 via repaired Krawczyk40; T_Q4 Q=Q~=4; remaining: O34_allones F567 numeric, hard P3/77 supports open.

- **Pod/source:** T  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT NEGATIVE OVERALL STATUS (ML-P2 UNRESOLVED; NO COMPLETE PROOF)  |  **Auditor:** c7-v-w3
- **Claim:** Overall: no corridor move; no Q(T)=3 sound tensor, no certified Q~(T)<theta, no admissible H(T)<theta. Updated ML-P2 blocker. Known lower bounds: dense/generic P3/77 monomial seals; generic full-77 Q>=4; 11 coordinate-sealed strata all-T; 16 exact points Q>=4; O7; w1 special points; O34_allones F357/F367 via repaired Krawczyk40; T_Q4 Q=Q~=4; remaining: O34_allones F567 numeric, hard P3/77 supports open.
- **Evidence files:**
  - runs/phase2/pod_t_tensor/PHASE2_RESULTS.md
  - runs/phase2/pod_t_tensor/BLOCKER.md
  - runs/phase2/pod_t_tensor/LEDGER.md
- **Laws checked:**
  - logical closure of all phase-2 claims
  - no finite/numeric-only overclaim in final root status
- **Proof gaps:**
  - O34_allones F567; 7 hard P3 rank-(7,6,7); 15 hard 77 escape supports; higher-order patterns; no proof Q(T)>=4 for all sound T; no Q(T)=3 tensor.
- **Prior-art note:**
  - Consistent with W1-TENSOR-03/Stage-41 frontier.

### L2-01 — Q_H construction: for the eight H=<(1,b,c)>, bc=±1 mod7, quotient pi(x0,x1,x2)=(x1-bx0,x2-cx0) to Z7^2; S_H=pi({-1,0,1}^3\{0}) has |S_H|=26, symmetric, 0 notin S; Q_H=Cay(Z7^2,S_H) is 49 vertices, 637 edges, 26-regular, connected, triangle count 3038; all eight are GL(2,7)-equivalent (4 distinct S sets, one orbit; stabilizer order 6; 6 maps between any pair); alpha(Q_H)=4 with 735 maximum 4-sets.

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (CONSTRUCTION AND ISOMORPHISM EXACT; VERIFIED)  |  **Auditor:** c7-v-w4
- **Claim:** Q_H construction: for the eight H=<(1,b,c)>, bc=±1 mod7, quotient pi(x0,x1,x2)=(x1-bx0,x2-cx0) to Z7^2; S_H=pi({-1,0,1}^3\{0}) has |S_H|=26, symmetric, 0 notin S; Q_H=Cay(Z7^2,S_H) is 49 vertices, 637 edges, 26-regular, connected, triangle count 3038; all eight are GL(2,7)-equivalent (4 distinct S sets, one orbit; stabilizer order 6; 6 maps between any pair); alpha(Q_H)=4 with 735 maximum 4-sets.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §1.1-1.2
  - runs/phase2/pod_l_lower/members/c7-l-w1/README.md §1
  - runs/phase2/pod_l_lower/members/c7-l-w4/README.md §1
  - runs/phase2/pod_l_lower/members/c7-l-w5/README.md §1
- **Laws checked:**
  - quotient is group isomorphism Z7^3/H ~ Z7^2 (H line size 7, 49 cosets)
  - S symmetric and 0 notin S gives simple undirected Cayley graph
  - GL(2,7) set maps give graph isomorphisms
- **Exact checks / receipts:**
  - Independently rebuilt all 8: |S|=26, symmetric, 0 notin, degree 26, connected; brute-force all 2016 GL(2,7) matrices: S(H0) maps onto each of the 8 with exactly 6 maps each, one class; 735 independent 4-sets for H0; independent-set counts k=0..6 = 1,49,539,1372,735,0,0 via my DFS enumeration; alpha=4 by my HiGHS MILP on all 8; 3038 triangles not independently recounted but spectrum/edge counts consistent (outputs/audit_qh.out, audit_qh_iso.out, audit_q_counts.out).
- **Proof gaps:**
  - None. Note w5 says Aut(Q)=294 (affine) full; w4 computed affine subgroup 49*6=294 and did not separately compute non-affine Aut; w3 reports full Aut 294 via colour refinement/backtracking. Minor scope nuance.
- **Prior-art note:**
  - Q_H introduced phase-1 w5; phase2 structural identification new.

### L2-02 — Structure of Q=Q_(1,2,3): spectrum 11 distinct values 26^1,10.344814283^2,2.740938811^6,1.801937736^6,0.445041868^6,-0.829084811^2,-1.246979604^6,-1.515729472^2,-2^6,-2.335125604^6,-6.405813207^6; three cubic minimal polynomials; not SRG/edge-regular/distance-regular/PDS/Paley/product; Omega=8 (MILP); 8<=chi<=15; Aut affine order 294; rank-11 symmetric translation association scheme; S is union of 21 affine cube frames, 168 GL maps with M(B2\{0}) subset S_H.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED EXACT (STRUCTURAL; SOME REPORTED NOT RE-RUN)  |  **Auditor:** c7-v-w4
- **Claim:** Structure of Q=Q_(1,2,3): spectrum 11 distinct values 26^1,10.344814283^2,2.740938811^6,1.801937736^6,0.445041868^6,-0.829084811^2,-1.246979604^6,-1.515729472^2,-2^6,-2.335125604^6,-6.405813207^6; three cubic minimal polynomials; not SRG/edge-regular/distance-regular/PDS/Paley/product; Omega=8 (MILP); 8<=chi<=15; Aut affine order 294; rank-11 symmetric translation association scheme; S is union of 21 affine cube frames, 168 GL maps with M(B2\{0}) subset S_H.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §1.3
  - runs/phase2/pod_l_lower/members/c7-l-w3/README.md §1
  - runs/phase2/pod_l_lower/members/c7-l-w5/README.md §1,§3
  - runs/phase2/pod_l_lower/members/c7-l-w4/outputs/qh_exact.json
- **Laws checked:**
  - spectrum via DFT/adjacency eigen; trace 0, row sum 26
  - cubic polynomials from Galois groups of eigenvalues
  - MILP clique witness omega=8; greedy DSATUR upper 15
  - orbit partition of linear stabilizer closure under convolution
- **Exact checks / receipts:**
  - Spectrum values agree across w3/w4/w5/lead and match my eigen check in theta/spectrum computations (eig_min -6.4058132074, eig_max 26); 3038 triangles and 637 edges consistent with 26-regular; omega=8 not independently re-run by me (MILP reported); Aut/association-scheme/cube-frame counts reported computer-assisted, not independently re-run; rank-11 AS plausible from stabilizer orbit structure.
- **Proof gaps:**
  - Full Aut order 294 rests on w3 colour-refinement/backtracking, w4 only affine; no capacity consequence.
- **Prior-art note:**
  - New phase2 structure; no known-graph match found.

### L2-03 — theta(Q)=theta(C7)^3/7=5.216754752740535; theta(Q^2)=theta(Q)^2=27.214530150240957; Delsarte/Fourier LP optimum = theta(Q) (n=1 5.216754752740532; n=2 27.2145301502392/27.2145301502409 primal/dual, 45 free vars, unique invariant vertex); Schrijver theta'=theta(Q) on Q and Q^2 and theta'(Q^n)=theta(Q)^n for all n; complement theta=49/theta(Q)=9.3928126436; Hoffman bound 9.686066; fractional clique cover 49/8=6.125. Exact rational dual certificate 437986921/83956736=5.216816921038951 > theta(Q) (exact Fraction LDL^T PSD, w4).

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED+COMPUTED FRAGMENT (NO STRICT GAP FROM ANY TESTED BOUND)  |  **Auditor:** c7-v-w4
- **Claim:** theta(Q)=theta(C7)^3/7=5.216754752740535; theta(Q^2)=theta(Q)^2=27.214530150240957; Delsarte/Fourier LP optimum = theta(Q) (n=1 5.216754752740532; n=2 27.2145301502392/27.2145301502409 primal/dual, 45 free vars, unique invariant vertex); Schrijver theta'=theta(Q) on Q and Q^2 and theta'(Q^n)=theta(Q)^n for all n; complement theta=49/theta(Q)=9.3928126436; Hoffman bound 9.686066; fractional clique cover 49/8=6.125. Exact rational dual certificate 437986921/83956736=5.216816921038951 > theta(Q) (exact Fraction LDL^T PSD, w4).
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §2
  - runs/phase2/pod_l_lower/members/c7-l-w2/README.md §2-4
  - runs/phase2/pod_l_lower/members/c7-l-w4/README.md §2
  - runs/phase2/pod_l_lower/members/c7-l-w5/README.md §4
- **Laws checked:**
  - Lovasz theta multiplicative on strong product; theta(Q)=theta(C7)^3/7 from LP/SDP and coset source
  - theta' supermultiplicative + theta'<=theta => theta'(Q^n)=theta(Q)^n all n
  - complement theta identity for vertex-transitive graph; Hoffman ratio bound
  - rational dual certificate: rational PSD slack LDL^T + dual feasibility
- **Exact checks / receipts:**
  - Independently: my CLARABEL SDP gives 5.2167547527837 (diff 4.3e-11 from theta^3/7); my abelian-Cayley LP gives 5.216754752740533 (diff 8.9e-16); target theta^3/7 high precision 5.216754752740532; all 8 lines same values; theta(Q^2)=27.214530150240538 from w2 unreduced LP matches theta^2. Rational upper 437986921/83956736=5.216816921038951 > theta(Q) by 6.2168e-5 (my arithmetic check; w4 reports exact PSD LDL^T runtime 193s, not re-run). I independently derived theta' all-n squeeze argument; valid. Fractional clique cover 49/8 consistent omega=8.
- **Proof gaps:**
  - theta(Q) exact equality theta^3/7: numerical LP/SDP plus rational upper cert; no exact algebraic lower certificate in Q(theta) beyond SDP/LP numerics (but LP value agrees to 1e-15; sufficient for all practical claims). Schrijver squeeze valid. None gives Theta(Q)<theta(Q).
- **Prior-art note:**
  - Lovasz theta/Schrijver/Delsarte standard; Q-specific computations new phase2.

### L2-04 — alpha(Q)=4 exactly; independent-set counts k=0..6: 1,49,539,1372,735,0,0; 735 maximum 4-sets; omega(Q)=8.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED  |  **Auditor:** c7-v-w4
- **Claim:** alpha(Q)=4 exactly; independent-set counts k=0..6: 1,49,539,1372,735,0,0; 735 maximum 4-sets; omega(Q)=8.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §3
  - runs/phase2/pod_l_lower/members/c7-l-w1/README.md §1-2
  - runs/phase2/pod_l_lower/members/c7-l-w4/README.md §2,§4
- **Laws checked:**
  - bitset enumeration of all independent sets up to size 6
  - MILP optimal alpha=4 and omega=8
- **Exact checks / receipts:**
  - Independent DFS enumeration over 49 vertices gives exact counts {0:1,1:49,2:539,3:1372,4:735,5:0,6:0}; total 2696; thus alpha=4 and 735 max sets (matches w1/w4/lead). My independent MILP on all 8 gives alpha=4; omega=8 reported by w4/lead MILP (not rerun by me).
- **Proof gaps:**
  - None for alpha; omega reported.
- **Prior-art note:**
  - Q-specific new.

### L2-05 — 20 <= alpha(Q^2) <= 27: verified non-product independent 20-set in Q^2 (190 pairs 0 conflicts; projections 17x10; found by ILS/greedy+swap); upper floor(theta(Q)^2)=27. Lift: 20-set lifts to verified 980-word code in C7^6 (rate 980^{1/6}=3.151647804529). Corrected symmetry-reduced MILP (1672 vars, 444588 edges, 889176 nonzeros) timed out; no MILP upper bound claimed. Earlier invalid q2_milp/delsarte drafts discarded; corrected Delsarte LP n=1 = 5.216754752740532=theta(Q) (n=2 not completed).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT FINITE BOUNDS (ALPHA(Q^2) EXACT VALUE OPEN [20,27])  |  **Auditor:** c7-v-w4
- **Claim:** 20 <= alpha(Q^2) <= 27: verified non-product independent 20-set in Q^2 (190 pairs 0 conflicts; projections 17x10; found by ILS/greedy+swap); upper floor(theta(Q)^2)=27. Lift: 20-set lifts to verified 980-word code in C7^6 (rate 980^{1/6}=3.151647804529). Corrected symmetry-reduced MILP (1672 vars, 444588 edges, 889176 nonzeros) timed out; no MILP upper bound claimed. Earlier invalid q2_milp/delsarte drafts discarded; corrected Delsarte LP n=1 = 5.216754752740532=theta(Q) (n=2 not completed).
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §3
  - runs/phase2/pod_l_lower/members/c7-l-w1/README.md §2
  - runs/phase2/pod_l_lower/members/c7-l-w1/outputs/verify_q2_20.txt
  - runs/phase2/pod_l_lower/members/c7-l-w1/outputs/q2_ils.json
  - runs/phase2/pod_l_lower/members/c7-l-w4/README.md §3
- **Laws checked:**
  - Q^2 strong product adjacency: differences in (S union {0})^2 minus 0
  - lift: each quotient vertex is coset of H^2 of size 49; 20*49=980
  - upper alpha<=theta^2=27.214530 -> <=27
- **Exact checks / receipts:**
  - Independently verified w1 ILS 20 points are distinct and pairwise nonadjacent in true Q^2 (all pair diffs not both in S0); independently built the 980-word lift in C7^6 and ran my exact zero-conflict checker: 0 conflicts over 60,074 split tests (outputs/audit_lift980.out). theta(Q)^2 bracket gives <=27. Corrected MILP timeout acknowledged; corrected Delsarte n=1 matches theta. My earlier interim bug flags were fixed/discarded by w1.
- **Proof gaps:**
  - alpha(Q^2) exact unknown; MILP timed out; no n=2 Delsarte LP value; no capacity claim.
- **Prior-art note:**
  - Finite lower bound new phase2 (improves phase1 784-word/16-set).

### L2-06 — 80 <= alpha(Q^3) <= 141: product of verified 20-set in Q^2 with exact 4-set in Q gives verified 80-set; theta upper floor(theta(Q)^3)=141; direct random greedy only 56. Lift gives 27,440-word code in C7^9 (rate 27440^{1/9}). All-n rate sqrt20=4.472135955 via W2^k; rate 80^{1/3}=4.308869380.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT FINITE BOUNDS  |  **Auditor:** c7-v-w4
- **Claim:** 80 <= alpha(Q^3) <= 141: product of verified 20-set in Q^2 with exact 4-set in Q gives verified 80-set; theta upper floor(theta(Q)^3)=141; direct random greedy only 56. Lift gives 27,440-word code in C7^9 (rate 27440^{1/9}). All-n rate sqrt20=4.472135955 via W2^k; rate 80^{1/3}=4.308869380.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §3
  - runs/phase2/pod_l_lower/members/c7-l-w5/README.md §2
  - runs/phase2/pod_l_lower/members/c7-l-w4/outputs/qh2_bounds.txt
- **Laws checked:**
  - product of independent sets in strong product is independent; 20*4=80
  - theta upper floor(141.97)=141
  - lift size 7^3*80=27440
- **Exact checks / receipts:**
  - Product independence is immediate; 27440 arithmetic confirmed; 141 floor confirmed from theta^3=141.9715295; direct greedy 56 reported by w5. No independent 27440-word conflict check by me (would follow from product).
- **Proof gaps:**
  - alpha(Q^3) exact unknown; no capacity approach.
- **Prior-art note:**
  - New phase2.

### L2-07 — Theta(Q) bounds: 4.472135955=sqrt20 <= Theta(Q) <= theta(Q)=5.216754752740535; rate target to reach theta(C7) is Theta(Q)=theta(Q); threshold to beat certified C7 checkpoint B=3.2588407547461085 via coset lift is Theta(Q)>=B^3/7~4.9438, not reached; any all-n construction approaching theta(Q) not found. Conditional: if Theta(Q)=theta(Q) then Theta(C7)=theta; if Theta(C7)<theta then Theta(Q)<=Theta(C7)^3/7<theta(Q).

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (THETA-TIGHTNESS UNDECIDED; NO EQUALITY CONSTRUCTION, NO STRICT UPPER REFUTATION)  |  **Auditor:** c7-v-w4
- **Claim:** Theta(Q) bounds: 4.472135955=sqrt20 <= Theta(Q) <= theta(Q)=5.216754752740535; rate target to reach theta(C7) is Theta(Q)=theta(Q); threshold to beat certified C7 checkpoint B=3.2588407547461085 via coset lift is Theta(Q)>=B^3/7~4.9438, not reached; any all-n construction approaching theta(Q) not found. Conditional: if Theta(Q)=theta(Q) then Theta(C7)=theta; if Theta(C7)<theta then Theta(Q)<=Theta(C7)^3/7<theta(Q).
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §3-4
  - runs/phase2/pod_l_lower/members/c7-pod-l/README.md
- **Laws checked:**
  - coset lift: Theta(C7)>=(7 Theta(Q))^{1/3}
  - Theta(Q)<=theta(Q) (Lovasz); finite rate lower from verified n=2 witness
- **Exact checks / receipts:**
  - sqrt20=4.472135955; theta(Q)=5.216754752741; B^3/7~4.9438 (compute); gap sqrt20 to theta 0.7446188. Conditional implications logically checked.
- **Proof gaps:**
  - Theta(Q)=theta(Q) unproved; no all-n family; no multiplicative upper bound below theta(Q). Any proof would settle Theta(C7)=theta (equality) if true; a strict bound only refutes the finite target, not Theta(C7)<theta.
- **Prior-art note:**
  - Phase1 conditional reduction restated; new finite bounds.

### L2-08 — All tested standard upper-bound screens on Q equal theta(Q) or are weaker: Schrijver theta'=theta on Q/Q^2 and all powers (no separation possible), Delsarte LP=theta, fractional clique cover=6.125, Hoffman=9.686, complement theta=9.3928; Haemers minrank probes (F2,F3,F5,F7 const-diag ranks (42,49),(49,30),(49,49),(49,49); diagonal local search best ranks 49,40,45,46; exact F2 CSP no symmetric rank-5 ansatz in 4816 nodes) give no admissible rank<=5; fractional Haemers not implemented. No strict upper obstruction <theta(Q) found.

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID NEGATIVE / CONDITIONAL (STANDARD SCREENS FAIL; NO STRICT UPPER OBSTRUCTION)  |  **Auditor:** c7-v-w4
- **Claim:** All tested standard upper-bound screens on Q equal theta(Q) or are weaker: Schrijver theta'=theta on Q/Q^2 and all powers (no separation possible), Delsarte LP=theta, fractional clique cover=6.125, Hoffman=9.686, complement theta=9.3928; Haemers minrank probes (F2,F3,F5,F7 const-diag ranks (42,49),(49,30),(49,49),(49,49); diagonal local search best ranks 49,40,45,46; exact F2 CSP no symmetric rank-5 ansatz in 4816 nodes) give no admissible rank<=5; fractional Haemers not implemented. No strict upper obstruction <theta(Q) found.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §2
  - runs/phase2/pod_l_lower/members/c7-l-w2/README.md §2-5
- **Laws checked:**
  - Schrijver theta' supermultiplicative (tensor of entrywise nonnegative PSD matrices feasible) + theta'<=theta => equality at all powers
  - Haemers minrank submultiplicative; rank<=5 over any field would give Theta<=5<theta(Q)
  - F2 CSP only covers symmetric M=BB^T ansatz; not general Haemers
- **Exact checks / receipts:**
  - Schrijver all-n squeeze argument valid; theta'=theta values from w2 LP/SDP; I independently reproduced theta and Delsarte LP; complement theta computed by w2; Haemers probe outputs inspected; no rank<=5 found, but non-symmetric general minrank remains open. Fractional Haemers unknown.
- **Proof gaps:**
  - General Haemers minrank and fractional Haemers untested; no proof Theta(Q)<theta(Q). Cannot claim theta-tightness either.
- **Prior-art note:**
  - Standard Lovasz/Schrijver/Haemers bounds; Q-specific probes new.

### L2-09 — Equality architecture on Q: generalized Fourier defect identity for all powers Q^N with optimal invariant dual w(a) taking values {49^1,25.270744108^2,14.024204947^6,11.246539161^6,2.227515011^2,0^32}; flat representation G=(M+J)/theta=(I+Y/theta) rank 17, diag 1, zeros on nonedges, unit handle c with c.U_x=1/sqrt(theta(Q))=0.4378242272; umbrella identity 1-|S|/theta(Q)^N=||C^N-proj C^N||^2; 735 max 4-sets delta=.2332398, phi_Q in [.0929827,.1283584] inside bounds [.0481488,.5462386]; greedy 16-set Q^2 delta_2=.4120788, phi_2=.05911824 in [.0090566,2.2601632]; error <=3.4e-13. Theta(Q)=theta(Q) iff independent S_N with delta_N->0 (equivalently umbrella defect->0 / phi_N->0 fast enough).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PROOF FRAGMENT (IDENTITIES); OPEN GAP (UNIFORM DEFECT)  |  **Auditor:** c7-v-w4
- **Claim:** Equality architecture on Q: generalized Fourier defect identity for all powers Q^N with optimal invariant dual w(a) taking values {49^1,25.270744108^2,14.024204947^6,11.246539161^6,2.227515011^2,0^32}; flat representation G=(M+J)/theta=(I+Y/theta) rank 17, diag 1, zeros on nonedges, unit handle c with c.U_x=1/sqrt(theta(Q))=0.4378242272; umbrella identity 1-|S|/theta(Q)^N=||C^N-proj C^N||^2; 735 max 4-sets delta=.2332398, phi_Q in [.0929827,.1283584] inside bounds [.0481488,.5462386]; greedy 16-set Q^2 delta_2=.4120788, phi_2=.05911824 in [.0090566,2.2601632]; error <=3.4e-13. Theta(Q)=theta(Q) iff independent S_N with delta_N->0 (equivalently umbrella defect->0 / phi_N->0 fast enough).
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §4
  - runs/phase2/pod_l_lower/members/c7-l-w3/README.md §4
  - runs/phase2/pod_l_lower/members/c7-l-w3/outputs/q_theta_defect_stdout.txt
- **Laws checked:**
  - dual optimal matrix M=theta(Q)I-J+Y with Y supported on S, PSD; h(0)=theta(Q), h(s)=Y_s; Fourier eigenvalues w(a)=theta+hat Y(a)
  - umbrella identity: C.V_w squared=prod w/theta^N; independent V_w orthonormal
  - defect identity: 1_S^T M_N 1_S=theta^N|S|-|S|^2 for independent S
- **Exact checks / receipts:**
  - Algebra checked: dual Fourier w values sum relationship; rank17/c.U=1/sqrt(theta) reported by w3 after choice of optimal dual (earlier phase2 draft rank21 was a different nonunique dual, not used now); my earlier theta SDP/LP values match; numerically I checked theta and alpha counts; defect identity generalizes phase-0 C7 theorem and product code; flat rank17 not independently re-run. Finite defects far from 0; no asymptotic refutation.
- **Proof gaps:**
  - No lower bound on phi/delta approaching 0; finite data far from tight. Rank17/flat rep depends on nonunique optimal dual choice. No capacity claim.
- **Prior-art note:**
  - Generalizes phase0 C7 dual/defect identity to abelian normal Cayley Q; new phase2.

### L2-10 — Homomorphism/quotient analysis: C7^3 ->> Q_H is surjective graph hom (kernel H size 7, fibers size7), giving Theta(Q)<=Theta(C7)^3/7 and Theta(C7)>=(7 Theta(Q))^{1/3}; 168 matrices M in GL(2,7) with M(B2\{0}) subset S_H give bijective homomorphisms C7^2 -> Q, hence Theta(Q)<=Theta(C7)^2; no hom Q->H with H triangle-free (omega(Q)=8), no Q->C7^m for m<=2; no surjective Q->C7^m (m=1 by clique, m>=2 since alpha(C7^m)>=10>4=alpha(Q)); all line quotients of Q degenerate (full image includes 0); conditional Theta(Q)=theta(Q)=>Theta(C7)=theta.

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID / PROVED FRAGMENT (CONDITIONAL REDUCTION RETAINED)  |  **Auditor:** c7-v-w4
- **Claim:** Homomorphism/quotient analysis: C7^3 ->> Q_H is surjective graph hom (kernel H size 7, fibers size7), giving Theta(Q)<=Theta(C7)^3/7 and Theta(C7)>=(7 Theta(Q))^{1/3}; 168 matrices M in GL(2,7) with M(B2\{0}) subset S_H give bijective homomorphisms C7^2 -> Q, hence Theta(Q)<=Theta(C7)^2; no hom Q->H with H triangle-free (omega(Q)=8), no Q->C7^m for m<=2; no surjective Q->C7^m (m=1 by clique, m>=2 since alpha(C7^m)>=10>4=alpha(Q)); all line quotients of Q degenerate (full image includes 0); conditional Theta(Q)=theta(Q)=>Theta(C7)=theta.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md §3
  - runs/phase2/pod_l_lower/members/c7-l-w5/README.md §4
  - runs/phase2/pod_l_lower/members/c7-l-w5/outputs/q_maps.json
- **Laws checked:**
  - surjective hom G->H: preimage of independent set is independent of size >=|I|, so Theta(H)<=Theta(G)
  - C7^2=Cay(Z7^2,B2) embeds as spanning subgraph of Q since B2 subset S_H, identity map hom
  - no hom to triangle-free via clique image; no surjection to C7^m via alpha pullback
- **Exact checks / receipts:**
  - Group hom counts: 168 GL maps; B2 subset S confirmed because x0=0 slice maps (y,z) to (y,z); C7^3 quotient map kernel H line size7, 49 cosets; logical implications checked. No independent enumeration of all 168 (w5/lead report).
- **Proof gaps:**
  - No homomorphism to C5/triangle-free target exists; no smaller quotient reduction; conditional equality target still open.
- **Prior-art note:**
  - Quotient transfer phase1; new mapping enumeration.

### L2-11 — Correction/compliance: early phase2 drafts of w1 q2_milp (missing symmetric x_i entry per edge) and q2_delsarte_lp (Fourier sign error, infeasible at n=1) were invalid and are explicitly discarded; corrected Delsarte LP n=1 = 5.216754752740532=theta(Q); corrected MILP timed out and no bound is cited; w4 independently flagged invalid q2_milp and confirmed valid witnesses. No invalid intermediate result remains in final Pod L claims.

- **Pod/source:** L  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID CORRECTION / COMPLIANCE (INVALID DRAFTS RETRACTED; NO OVERCLAIM REMAINS)  |  **Auditor:** c7-v-w4
- **Claim:** Correction/compliance: early phase2 drafts of w1 q2_milp (missing symmetric x_i entry per edge) and q2_delsarte_lp (Fourier sign error, infeasible at n=1) were invalid and are explicitly discarded; corrected Delsarte LP n=1 = 5.216754752740532=theta(Q); corrected MILP timed out and no bound is cited; w4 independently flagged invalid q2_milp and confirmed valid witnesses. No invalid intermediate result remains in final Pod L claims.
- **Evidence files:**
  - runs/phase2/pod_l_lower/members/c7-l-w1/README.md §2
  - runs/phase2/pod_l_lower/members/c7-l-w1/outputs/q2_milp.json
  - runs/phase2/pod_l_lower/members/c7-l-w1/outputs/q2_delsarte_lp.txt
  - runs/phase2/pod_l_lower/members/c7-l-w4/README.md §4
- **Laws checked:**
  - corrected MILP edge rows have 2 nonzeros per edge (889176=2*444588)
  - corrected Delsarte LP sign yields finite theta at n=1
  - w4 cross-worker audit confirms invalid 10-set not independent in Q^2
- **Exact checks / receipts:**
  - I flagged both bugs in interim; final w1/pod docs correct and discard them; my independent 20-set check shows invalid MILP optimum 10 contradicted by verified independent 20-set; corrected Delsarte n=1 matches my independent LP value 5.216754752740533.
- **Proof gaps:**
  - none for process; corrected MILP incomplete and n=2 LP incomplete, no bounds claimed.
- **Prior-art note:**
  - N/A.

### L2-12 — Exact certification engine: all 8 adjacency matrices built independently, alpha counts 1,49,539,1372,735,0,0, theta SDP with residuals <=4.2e-8 of theta^3/7, exact rational dual upper bound 437986921/83956736 with exact Fraction LDL^T PSD of rational slack (runtime 193s), alpha(Q^2)>=20 verified with 190 pairs 0 conflicts, lifted 980-word code verified, cross-worker audit of w1/w2/w3/w5/lead.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED CERTIFICATION  |  **Auditor:** c7-v-w4
- **Claim:** Exact certification engine: all 8 adjacency matrices built independently, alpha counts 1,49,539,1372,735,0,0, theta SDP with residuals <=4.2e-8 of theta^3/7, exact rational dual upper bound 437986921/83956736 with exact Fraction LDL^T PSD of rational slack (runtime 193s), alpha(Q^2)>=20 verified with 190 pairs 0 conflicts, lifted 980-word code verified, cross-worker audit of w1/w2/w3/w5/lead.
- **Evidence files:**
  - runs/phase2/pod_l_lower/members/c7-l-w4/README.md §1-2,§4
  - runs/phase2/pod_l_lower/members/c7-l-w4/outputs/qh_exact.json
  - runs/phase2/pod_l_lower/members/c7-l-w4/outputs/qh2_bounds.txt
- **Laws checked:**
  - exact bitset independent-set counting; MILP optimal alpha; SDP residuals
  - rational LDL^T PSD of dual slack + dual feasibility gives rigorous upper bound on theta
- **Exact checks / receipts:**
  - Value 437986921/83956736=5.216816921038951 > theta(Q)=5.216754752741 by 6.2e-5 (verified arithmetic); exact PSD LDL^T reported true (not rerun; 193s); alpha counts independently reproduced by me; theta LP/SDP reproduced; 980 lift independently verified by me.
- **Proof gaps:**
  - SDP optimum itself numerical (rational upper cert is 6.2e-5 above, valid bound only); no exact algebraic lower certificate of theta^3/7 beyond LP/SDP numerics; alpha(Q^2) open.
- **Prior-art note:**
  - Q-specific new.

### L2-13 — Overall Pod L phase2: theta-tightness of Q_H remains OPEN; no proof Theta(Q)=theta(Q) (which would imply Theta(C7)=theta), no strict upper obstruction Theta(Q)<theta(Q); corridor unchanged 3.2588407547461085<=Theta<=3.3176672073940954; no new equality construction; no finite-only capacity claim.

- **Pod/source:** L  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE (THE SUB-PROBLEM REMAINS UNRESOLVED)  |  **Auditor:** c7-v-w4
- **Claim:** Overall Pod L phase2: theta-tightness of Q_H remains OPEN; no proof Theta(Q)=theta(Q) (which would imply Theta(C7)=theta), no strict upper obstruction Theta(Q)<theta(Q); corridor unchanged 3.2588407547461085<=Theta<=3.3176672073940954; no new equality construction; no finite-only capacity claim.
- **Evidence files:**
  - runs/phase2/pod_l_lower/PHASE2_RESULTS.md
  - runs/phase2/pod_l_lower/BLOCKER.md
  - runs/phase2/pod_l_lower/LEDGER.md
- **Laws checked:**
  - all claims audited above
- **Exact checks / receipts:**
  - Consistent with all outputs audited; finite rates 4.4721 well below 4.9438 threshold and 5.2168 target; no complete proof.
- **Proof gaps:**
  - Theta(Q) equality/strictness open; alpha(Q^2) in [20,27]; alpha(Q^3) in [80,141]; no all-n family; standard theta_tight screens all equal theta; no strict upper bound.
- **Prior-art note:**
  - Phase1 target; phase2 exhaustive structural/screen work.

### E2-01 — TRMI(1/8) status phase2: still unproved all-n; no certified-GLOBAL counterexample inside [u1,3/5] at n=3 or n=4; all computed window candidates pass (min ratio 0.1452883 at n=3 p*, s=3/5; margin +0.020288 over 1/8; beta=1/7 margin .002431 fails S62/S65); S62/S65 local-KKT ratios .12729784/.13718986 >1/8 (both hold; non-global); certified-global failures only outside window at n=2 S13 crystals s=.70-.95 (ratios .060706-.061631) and s=1 crystals; conditional Theta bound 3.3093664483 unchanged (conditional only); p* global optimality open; exact rational certificates for all n=1,n=2,n=3 rational KKT points.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (HONEST; NO ALL-N PROOF; NO IN-WINDOW GLOBAL COUNTEREXAMPLE)  |  **Auditor:** c7-v-w4
- **Claim:** TRMI(1/8) status phase2: still unproved all-n; no certified-GLOBAL counterexample inside [u1,3/5] at n=3 or n=4; all computed window candidates pass (min ratio 0.1452883 at n=3 p*, s=3/5; margin +0.020288 over 1/8; beta=1/7 margin .002431 fails S62/S65); S62/S65 local-KKT ratios .12729784/.13718986 >1/8 (both hold; non-global); certified-global failures only outside window at n=2 S13 crystals s=.70-.95 (ratios .060706-.061631) and s=1 crystals; conditional Theta bound 3.3093664483 unchanged (conditional only); p* global optimality open; exact rational certificates for all n=1,n=2,n=3 rational KKT points.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §0,§1,§4
  - runs/phase2/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase2/pod_e_entropy/members/c7-e-w5/README.md §1
- **Laws checked:**
  - TRMI(1/8) Delta>=I_q/(8n), natural logs; global minimizer quantifier; non-crystallinity separate clause
  - exact rational KKT solves for n=1/2/3 and exact features; interval rational log bounds
- **Exact checks / receipts:**
  - Independently reproduced exact ratios (phase1 scripts) at n1/n2/n3 p* and crystals; w5 exact certs reported: all n=1/n=2 KKT G>0 in window; n=3 p* G>0; S62 G in [0.007563981,0.0075639946], S65 [0.0399838659,0.0399838795]; no global cert. Conditional 3.3093664483 verified earlier. 21/21 harness PASS reported.
- **Proof gaps:**
  - All-n TRMI(1/8) at global minimizers plus non-crystallinity open; global optimality of n=2 s<1, n=3 p*, n>=4 open; no global certificate (K1 gap 0.527% at n=2 s=.6; n=3 no bound).
- **Prior-art note:**
  - TRMI phase0/1 candidate; phase2 spectral/Renyi attacks and exact certs.

### E2-02 — EOH(9/20,1/2) is out of scope in phase2 and not revived (locally refuted at exact strict-local KKT S62/S65; fails certified-global crystals outside window); status unchanged from phase1.

- **Pod/source:** E  |  **Verdict class:** **OTHER**  |  **Raw verdict:** COMPLIANCE CONFIRMED (NO REVIVAL; PRIOR REFUTATIONS STAND)  |  **Auditor:** c7-v-w4
- **Claim:** EOH(9/20,1/2) is out of scope in phase2 and not revived (locally refuted at exact strict-local KKT S62/S65; fails certified-global crystals outside window); status unchanged from phase1.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_BRIEF.md
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §0
  - runs/phase2/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - grepped Pod E phase2 docs: EOH not revived; PHASE2_BRIEF says do not revive without genuinely new global condition
- **Exact checks / receipts:**
  - Compliance confirmed; no new EOH claims/proofs in phase2 outputs; PHASE2_RESULTS states out of scope locally refuted.
- **Proof gaps:**
  - EOH global-minimizer version remains open on stated window if it were considered; not pursued.
- **Prior-art note:**
  - Phase1 EOH status.

### E2-03 — New exact all-n spectral identities for p-reversible K_xy=p_y W_xy/m, M=D^{1/2}KD^{-1/2}, d_x=K_xx=p_x/m: Tr K=sum lambda_j=1/m; Tr M^2=1+chi^2(q||p tensor p)=sum lambda_j^2; q_x=m sum d_x^2; TrM^2>=q_x/m; pi_j:=m lambda_j probability, pi_j<=m. Schur-Horn bound (S2): H(p)>=H(pi); n Delta=m sum phi(d_x)>=H(pi)-L_n>=0, phi(t)=-t ln t, L_n=-ln m; corollaries nDelta>=L_n-ln(1+chi^2), H(p)>=L_n; valid at every SOSC/KKT point (K_T>=0 gives lambda_j in [0,1]).

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (ALL-N IDENTITIES; NUMERICALLY TOO WEAK)  |  **Auditor:** c7-v-w4
- **Claim:** New exact all-n spectral identities for p-reversible K_xy=p_y W_xy/m, M=D^{1/2}KD^{-1/2}, d_x=K_xx=p_x/m: Tr K=sum lambda_j=1/m; Tr M^2=1+chi^2(q||p tensor p)=sum lambda_j^2; q_x=m sum d_x^2; TrM^2>=q_x/m; pi_j:=m lambda_j probability, pi_j<=m. Schur-Horn bound (S2): H(p)>=H(pi); n Delta=m sum phi(d_x)>=H(pi)-L_n>=0, phi(t)=-t ln t, L_n=-ln m; corollaries nDelta>=L_n-ln(1+chi^2), H(p)>=L_n; valid at every SOSC/KKT point (K_T>=0 gives lambda_j in [0,1]).
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §1 (S1,S2)
  - runs/phase2/pod_e_entropy/members/c7-e-w3/README.md §1-2
  - runs/phase2/pod_e_entropy/members/c7-e-w3/outputs/01_spectral_probe.json
- **Laws checked:**
  - K reversible, K1=1, K_xx=p_x/m; trace K=sum p_x/m=1/m
  - M symmetric with eigenvalues lambda_j; M_xy=sqrt(p_xp_y)W_xy/m; TrM^2=sum p_xp_yW^2/m^2=1+chi^2
  - Schur-Horn: diag(M) majorized by eigenvalues; phi concave => sum phi(d)>=sum phi(lambda)
  - pi_j=m lambda_j sums to 1, pi_j<=m
- **Exact checks / receipts:**
  - All identities independently derived/checked algebraically (valid for all n, all p KKT/SOSC). Numeric verification reported <=1e-14 on 22 non-crystal+4 crystal points; my phase1/2 point values consistent (e.g. p* chi^2=29.2602, Iq=3.36139).
- **Proof gaps:**
  - Bound numerically weak (H(pi)-L .1499/.2022/.2637 vs nDelta .3305/.3631/.4884 at s=.6 n=1,2,3); does not prove TRMI.
- **Prior-art note:**
  - Phase1 cap-defect/KKT identities extended with spectral/Schur-Horn structure; new phase2.

### E2-04 — Spectral sufficient S8: n Delta_n >= (1/8) ln(1+chi^2) implies TRMI(1/8) because I_q <= D_2(q||p tensor p)=ln(1+chi^2); S8 tensorizes (nDelta additive, 1+chi^2 multiplicative); holds on all computed window global candidates (ratios nDelta/ln(1+chi^2): n=1 s=.6 .304738, n=2 s=.6 .161060, n=3 p* .143224; window minima n1 .302052, n2 .161060), but FAILS at exact strict-local KKT S62 (.124248<1/8) and at crystals; strictly stronger than TRMI at S62, so S8 cannot be a KKT/SOSC consequence.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / UNPROVED SUFFICIENT SUBLEMMA (FAILS AT S62 AND CRYSTALS)  |  **Auditor:** c7-v-w4
- **Claim:** Spectral sufficient S8: n Delta_n >= (1/8) ln(1+chi^2) implies TRMI(1/8) because I_q <= D_2(q||p tensor p)=ln(1+chi^2); S8 tensorizes (nDelta additive, 1+chi^2 multiplicative); holds on all computed window global candidates (ratios nDelta/ln(1+chi^2): n=1 s=.6 .304738, n=2 s=.6 .161060, n=3 p* .143224; window minima n1 .302052, n2 .161060), but FAILS at exact strict-local KKT S62 (.124248<1/8) and at crystals; strictly stronger than TRMI at S62, so S8 cannot be a KKT/SOSC consequence.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §1 (S8)
  - runs/phase2/pod_e_entropy/members/c7-e-w3/README.md §3
  - runs/phase2/pod_e_entropy/members/c7-e-w1/README.md §0(3)
- **Laws checked:**
  - KL-chi^2 inequality D(P||Q)<=ln(1+chi^2(P||Q))
  - tensorization: nDelta additive, 1+chi^2 multiplicative
  - ratios at exact points
- **Exact checks / receipts:**
  - Inequality direction valid; S62 ratio .124248<.125 and p* .143224>1/8 consistent with w1 spectral_candidate_tests (8nDelta/D2: S62 .993988<1, p* 1.14579); S8 stronger than TRMI at S62 numerically. No all-n proof of S8.
- **Proof gaps:**
  - S8 all-n at global minimizers open; cannot follow from KKT/SOSC; requires global minimality. Even if proved, implies TRMI hence conditional bound.
- **Prior-art note:**
  - Spectral L2 sufficient condition; phase1 w1 explored; new phase2 S8 formalization.

### E2-05 — New sufficient RENYI(3/2) candidate: for alpha>=1, D_alpha(q||p tensor p)=1/(alpha-1) ln(p^T W_{s^alpha}^{tensor n}p/m^alpha); I_q=D_1<=D_alpha<=-ln m; 8 n Delta >= D_alpha sufficient for TRMI. alpha=3/2 survives exact local KKT S62 (ratio 1.004390) and S65 (1.081989), holds all computed window rows (min 1.153203 at p*), fails outside-window crystals s=.70/.75 (.490878/.492454); alpha=7/4 fails S62 (.998808); S62 threshold alpha*=1.693414985; D_{3/2}>=D_1 and D_{3/2}<=D_2 by Renyi monotonicity/Holder. Unproved all-n.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / UNPROVED SUFFICIENT CANDIDATE (SURVIVES LOCAL KKT; FAILS OUTSIDE-WINDOW CRYSTALS)  |  **Auditor:** c7-v-w4
- **Claim:** New sufficient RENYI(3/2) candidate: for alpha>=1, D_alpha(q||p tensor p)=1/(alpha-1) ln(p^T W_{s^alpha}^{tensor n}p/m^alpha); I_q=D_1<=D_alpha<=-ln m; 8 n Delta >= D_alpha sufficient for TRMI. alpha=3/2 survives exact local KKT S62 (ratio 1.004390) and S65 (1.081989), holds all computed window rows (min 1.153203 at p*), fails outside-window crystals s=.70/.75 (.490878/.492454); alpha=7/4 fails S62 (.998808); S62 threshold alpha*=1.693414985; D_{3/2}>=D_1 and D_{3/2}<=D_2 by Renyi monotonicity/Holder. Unproved all-n.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §1 (RENYI)
  - runs/phase2/pod_e_entropy/members/c7-e-w1/README.md §2
  - runs/phase2/pod_e_entropy/members/c7-e-w1/outputs/renyi_alpha_tests.json,renyi_alpha_threshold.json
- **Laws checked:**
  - Renyi divergence D_alpha(q||p tensor p) formula with q=p_xp_yW/m
  - Renyi monotonicity alpha: D_1<=D_alpha<=D_2 for alpha in [1,2]
  - D_alpha<=-ln m since W_{s^alpha}<=W_s entrywise (s<1) and p^T W p=m
- **Exact checks / receipts:**
  - Formula and monotonicity valid algebraically; I verified D_alpha formula derivation. Numeric ratios S62/S65/p*/crystals from w1 outputs inspected; not independently recomputed by me. Threshold alpha*=1.693415 reported numeric.
- **Proof gaps:**
  - All-n RENYI(3/2) at global minimizers open; no counterexample inside window; S62 margin tiny (1.00439). At alpha=7/4 S62 fails; so alpha<=~1.693 is the only possible range; no proof.
- **Prior-art note:**
  - New phase2 candidate from w1; stronger than TRMI but weaker than S8 (S8=>RENYI(3/2) by D_{3/2}<=D_2).

### E2-06 — Negative proof-route results: (i) reversible kernel K is reducible on every computed non-crystal candidate (eigenvalue 1 multiplicity 2/3/2/3/6/10) so spectral gap 0; within-class largest sub-unit eigenvalues gaps shrink .0758->.01144->.001669->.000149 with n, so no n-uniform Poincare/LSI/SDPI; (ii) no total order makes W_s (s>0) log-supermodular/MTP2 (0/5040), so standard FKG/HGR product-lattice machinery unavailable; (iii) Renyi-2/collision nDelta>=-ln q_x insufficient at p* (lower .348665 vs TRMI RHS .420172) and S62/S65/crystals; linear Delta>=Lambda/n too weak; H(p)>=(9/8)(-ln m) fails S62; conditional-entropy waterfill short at S62 by .004189; Rényi-conditional .551878<.616343; (iv) symmetry averaging invalid (energy raised 1.0592x); products stable but non-product minimizers win n=2,3 so product induction cannot start; non-crystallinity product-vs-code route closed.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE DIAGNOSTICS / FINITE NUMERIC (HONEST OBSTRUCTIONS; NO NEW PROOF)  |  **Auditor:** c7-v-w4
- **Claim:** Negative proof-route results: (i) reversible kernel K is reducible on every computed non-crystal candidate (eigenvalue 1 multiplicity 2/3/2/3/6/10) so spectral gap 0; within-class largest sub-unit eigenvalues gaps shrink .0758->.01144->.001669->.000149 with n, so no n-uniform Poincare/LSI/SDPI; (ii) no total order makes W_s (s>0) log-supermodular/MTP2 (0/5040), so standard FKG/HGR product-lattice machinery unavailable; (iii) Renyi-2/collision nDelta>=-ln q_x insufficient at p* (lower .348665 vs TRMI RHS .420172) and S62/S65/crystals; linear Delta>=Lambda/n too weak; H(p)>=(9/8)(-ln m) fails S62; conditional-entropy waterfill short at S62 by .004189; Rényi-conditional .551878<.616343; (iv) symmetry averaging invalid (energy raised 1.0592x); products stable but non-product minimizers win n=2,3 so product induction cannot start; non-crystallinity product-vs-code route closed.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §2
  - runs/phase2/pod_e_entropy/members/c7-e-w3/README.md §4-6
  - runs/phase2/pod_e_entropy/members/c7-e-w1/README.md §1,§3
- **Laws checked:**
  - eigenvalue 1 multiplicity = #components of compatibility graph on supp(p) at KKT; gaps numeric
  - MTP2 check over all 5040 orderings
  - numerical margins at exact points; symmetry averaging energy computed
- **Exact checks / receipts:**
  - Directions/logic valid; numeric values consistent with our exact points; MTP2 exhaustive claim not re-run; gaps/multiplicities reported from w1/w3 outputs. No proof route closed completely (only standard ones fail).
- **Proof gaps:**
  - None on negative statements; they do not exclude new non-spectral ideas. Reducibility/perron modes are structural at KKT.
- **Prior-art note:**
  - Phase1 LSI/HGR/symmetry suggestions; phase2 refutes standard implementations.

### E2-07 — Claimed new universal cap+collision distributional entropy bound: for any p with atom cap p_x<=m_n(s) and collision C=sum p_x^2=m_n(s)q_x, min entropy attained at extremal distribution with k atoms at cap m, l equal atoms r, one atom t; enumeration yields universal Delta_n>=(minH(m_n,C)-ln m_n(s))/n, sufficient at n=1 (margin +.16425) and n=2 (+.01650), insufficient at p* (-.07011), S62 (-.05378), S65 (-.02944), crystal (-.18210).

- **Pod/source:** E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CONDITIONAL / UNSUPPORTED AS 'UNIVERSAL BOUND' (NUMERICAL EXTREMAL FAMILY; NOT USED TO PROVE TRMI)  |  **Auditor:** c7-v-w4
- **Claim:** Claimed new universal cap+collision distributional entropy bound: for any p with atom cap p_x<=m_n(s) and collision C=sum p_x^2=m_n(s)q_x, min entropy attained at extremal distribution with k atoms at cap m, l equal atoms r, one atom t; enumeration yields universal Delta_n>=(minH(m_n,C)-ln m_n(s))/n, sufficient at n=1 (margin +.16425) and n=2 (+.01650), insufficient at p* (-.07011), S62 (-.05378), S65 (-.02944), crystal (-.18210).
- **Evidence files:**
  - runs/phase2/pod_e_entropy/members/c7-e-w1/README.md §3.3
  - runs/phase2/pod_e_entropy/members/c7-e-w1/outputs/cap_collision_bound.json
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §2
- **Laws checked:**
  - moment constraints sum p=1, max p<=m, sum p^2=C
  - claimed extremal support structure k cap atoms+l equal+one t
- **Exact checks / receipts:**
  - I did not verify the extremal-support theorem; w1 labels evidence 'extremal enumeration + numerical optimization of lower bound', and no proof is given that the extremal family covers all entropy minimizers under atom cap and collision. Numerical comparison table read; not recomputed. Even if valid it is insufficient for p*/S62/crystals.
- **Proof gaps:**
  - Extremal distribution classification not proved; numerical optimization only. Not a proof of any all-n inequality.
- **Prior-art note:**
  - Renyi/collision bound variants; new phase2 attempt.

### E2-08 — Global certification attempts: Parrilo K1 copositive SDP at n=2,s=3/5 gives m_K1 fresh CLARABEL .092765172912 matching Stage-30 .092765171 (s=.56/.58/.60 .091080363/.091954596/.092765173 vs candidates .091162998/.092265388/.093257070); exact rational PSD certificate (denominator 1e9, diagonal shift 1e-9, exact Fraction LDL^T) certifies m_K1>=92765173/1000000000=.092765173; remaining gap to candidate m2=143104/1534511 is .000491897 (0.527%); closes 79.5% of DNN gap. K1 n=3 constructed (Kh=1536, 564 dedup constraints) but SDP solve incomplete; no bound claimed. KKT-MILP n=2,s=.6 case A infeasible, cases B2/B1a/B1b incomplete; no global cert n=2 s<1/n=3/n=4.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT FINITE LOWER-BOUND CERTIFICATE (NO GLOBAL PROOF/COUNTEREXAMPLE)  |  **Auditor:** c7-v-w4
- **Claim:** Global certification attempts: Parrilo K1 copositive SDP at n=2,s=3/5 gives m_K1 fresh CLARABEL .092765172912 matching Stage-30 .092765171 (s=.56/.58/.60 .091080363/.091954596/.092765173 vs candidates .091162998/.092265388/.093257070); exact rational PSD certificate (denominator 1e9, diagonal shift 1e-9, exact Fraction LDL^T) certifies m_K1>=92765173/1000000000=.092765173; remaining gap to candidate m2=143104/1534511 is .000491897 (0.527%); closes 79.5% of DNN gap. K1 n=3 constructed (Kh=1536, 564 dedup constraints) but SDP solve incomplete; no bound claimed. KKT-MILP n=2,s=.6 case A infeasible, cases B2/B1a/B1b incomplete; no global cert n=2 s<1/n=3/n=4.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §3
  - runs/phase2/pod_e_entropy/members/c7-e-w2/README.md §0(1)(2)(3)
  - runs/phase2/pod_e_entropy/members/c7-e-w4/README.md §3
  - runs/phase2/pod_e_entropy/members/c7-e-w2/outputs/04_k1_n2_rational_cert.json
- **Laws checked:**
  - K1 copositive relaxation lower bound on m_n(s); symmetry-reduced SDP; rational PSD LDL^T plus exact coefficient inequalities => rigorous lower bound m_cert
  - K1 >= DNN floor theta^{-n}; candidate m2 exact KKT value
- **Exact checks / receipts:**
  - Replayed w2's exact certificate script in my write scope (copied k1_lib): exact LDL PSD with alpha=1/1000000000, m_cert=0.092765173, gap .000491897, relative .0052746 — PASS (outputs/replay_k1_n2_rational_cert.out, outputs/04_k1_n2_rational_cert.json). K1 n=2 values consistent with w4. No global certificate obtained; K1 alone does not reach candidate.
- **Proof gaps:**
  - Gap to candidate remains .000491897 (0.527%); K1 n=3 no bound (incomplete); KKT-MILP case A only infeasible, B incomplete; n=4 none. p* global optimality, n=2 s<1 global equality open.
- **Prior-art note:**
  - Phase0 DNN floor theta^{-n}; Stage30 K1 receipt; phase2 exact rational cert new.

### E2-09 — Exact thresholds/boundaries: n=1 global no TRMI crossing on [u1,1): Branch-A interval certificate [277479/500000,3/5] gives G=H+ln m-(1/8)Iq>=.1936053344>0 (ratio lower .3064137451); exact G>0 at s=5/8,13/20,7/10,4/5,9/10; G<0 at s=1 uniform max-code (G=-ln3/8, ratio 0). n=2 exact rational KKT all 11 recorded m2 re-solved; G>0 for s<=13/20, G<0 for s>=7/10 and s=1; S16 branch beta=1/8 root s=0.6594985657972391 rational bracket [2060933/3125000,65949857/100000000] width 1e-8 with opposite G signs. n=3 continuation root s=0.6154724588237206 bracket [1538681/2500000,246189/400000] width 1e-7; nine continuation points s=.60-.62 exact KKT (support 87->57 at .62), G>0 at s<=.615, G<0 at s>=.6175. Certified-global crystal phase s=.70-.95 ratios .0607-.0616. Interior branch roots strict-local only; global status OPEN.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT FINITE DATA / BOUNDARY (ROOTS NOT GLOBAL THEOREMS)  |  **Auditor:** c7-v-w4
- **Claim:** Exact thresholds/boundaries: n=1 global no TRMI crossing on [u1,1): Branch-A interval certificate [277479/500000,3/5] gives G=H+ln m-(1/8)Iq>=.1936053344>0 (ratio lower .3064137451); exact G>0 at s=5/8,13/20,7/10,4/5,9/10; G<0 at s=1 uniform max-code (G=-ln3/8, ratio 0). n=2 exact rational KKT all 11 recorded m2 re-solved; G>0 for s<=13/20, G<0 for s>=7/10 and s=1; S16 branch beta=1/8 root s=0.6594985657972391 rational bracket [2060933/3125000,65949857/100000000] width 1e-8 with opposite G signs. n=3 continuation root s=0.6154724588237206 bracket [1538681/2500000,246189/400000] width 1e-7; nine continuation points s=.60-.62 exact KKT (support 87->57 at .62), G>0 at s<=.615, G<0 at s>=.6175. Certified-global crystal phase s=.70-.95 ratios .0607-.0616. Interior branch roots strict-local only; global status OPEN.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §0(6)
  - runs/phase2/pod_e_entropy/members/c7-e-w5/README.md §1-3
  - runs/phase2/pod_e_entropy/members/c7-e-w1/README.md §0(4)
- **Laws checked:**
  - G=H+ln m-(1/8)Iq sign; exact rational KKT solve + rational log bounds
  - rational brackets with opposite signs certify crossing by continuity on a branch
- **Exact checks / receipts:**
  - Key values independently reproduced by my exact evaluator at n=1 s=.6, n=2 points, n=3 p*, S62/S65, S13 crystals; G values consistent. Brackets/roots reported by w5 from exact certificates (not re-run by me); crossing roots consistent with phase1 w1 S16 .6595 and S20 EOH; n=1 interval certificate w1/w5 both report .193605 lower.
- **Proof gaps:**
  - Interior branch points are strict-local KKT, not certified global; global optimality p* and n=2 s<1 open. Roots bound local branches; certified-global failure only outside s>=.70.
- **Prior-art note:**
  - Phase1 S62/S65 and S13 crystal record; phase2 exact rational upgrades.

### E2-10 — Local KKT/SOSC evidence: no local violation of TRMI(1/8) inside window; n=1 15 KKT min ratio .291527; n=2 248 local KKT/SOSC min .152143 (w2: 23/23/23 at s=14/25,29/50,3/5 min .197646/.179102/.163601); n=3 70 local KKT min .148446 (w2 6/11/11 min .241198/.192190/.154920); extended scans 97/99/99 pass; exact strict-local S62 ratio .12729784 is the smallest observed anywhere in window (margin +.00229784), S65 .13718986; TRMI(1/7) fails at S62/S65; random support-swap from S65 improved to .135323 not beat S62. All-KKT/SOSC strengthening plausible, not refuted; KKT-only constant capped by S62 .12729784.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID FINITE LAB / NEGATIVE SEARCH (ALL-KKT STRENGTHENING PLAUSIBLE, UNPROVED)  |  **Auditor:** c7-v-w4
- **Claim:** Local KKT/SOSC evidence: no local violation of TRMI(1/8) inside window; n=1 15 KKT min ratio .291527; n=2 248 local KKT/SOSC min .152143 (w2: 23/23/23 at s=14/25,29/50,3/5 min .197646/.179102/.163601); n=3 70 local KKT min .148446 (w2 6/11/11 min .241198/.192190/.154920); extended scans 97/99/99 pass; exact strict-local S62 ratio .12729784 is the smallest observed anywhere in window (margin +.00229784), S65 .13718986; TRMI(1/7) fails at S62/S65; random support-swap from S65 improved to .135323 not beat S62. All-KKT/SOSC strengthening plausible, not refuted; KKT-only constant capped by S62 .12729784.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §0(4)
  - runs/phase2/pod_e_entropy/members/c7-e-w2/README.md §0(4)
  - runs/phase2/pod_e_entropy/members/c7-e-w3/README.md §6
  - runs/phase2/pod_e_entropy/members/c7-e-w1/outputs/local_kkt_trmi_scan.json
- **Laws checked:**
  - local strict KKT points verified by on-support residual, positive weights/slacks, tangent curvature >0
  - ratios Delta/(Iq/n)
- **Exact checks / receipts:**
  - Exact S62/S65 ratios reproduced; random scan results reported; my exact evaluations of p*, n2 confirm min window values. No local counterexample found; does not prove global TRMI.
- **Proof gaps:**
  - Local KKT points are not global; absence of local counterexample not proof; global minimizers could still violate. KKT-only beta cannot exceed .12729784 at S62; 1/8 below that but needs proof.
- **Prior-art note:**
  - Phase1/0 local KKT scans; phase2 extended.

### E2-11 — w5 PTC phase2 harness 21/21 PASS: exact rational KKT/features and rigorous Fraction interval log certificates re-verifying all phase1/2 TRMI values; n=1 Branch A interval certificate; n=2 11 rational KKT points exact; n=3 p* and 9 continuation points; S62/S65 exact G intervals; thresholds n2 0.6594985657972391 bracket width1e-8, n3 0.6154724588237206 bracket width1e-7; independent audit of w1/w2/w3/w4 claims; catches w3 crystal-row data-label issue.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID VERIFICATION/CALIBRATION (PASS REPORTED; KEY VALUES REPRODUCED)  |  **Auditor:** c7-v-w4
- **Claim:** w5 PTC phase2 harness 21/21 PASS: exact rational KKT/features and rigorous Fraction interval log certificates re-verifying all phase1/2 TRMI values; n=1 Branch A interval certificate; n=2 11 rational KKT points exact; n=3 p* and 9 continuation points; S62/S65 exact G intervals; thresholds n2 0.6594985657972391 bracket width1e-8, n3 0.6154724588237206 bracket width1e-7; independent audit of w1/w2/w3/w4 claims; catches w3 crystal-row data-label issue.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/members/c7-e-w5/README.md
  - runs/phase2/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase2_report.txt
- **Laws checked:**
  - exact rational arithmetic; outward-rounded interval log/sqrt bounds
  - independent recomputation from k1_lib etc. read-only
- **Exact checks / receipts:**
  - Key values match my exact computations; harness not rerun end-to-end by me (report read); thresholds/brackets consistent with exact rows. w5 audits are corroborated by my own checks of S62/S65/crystals.
- **Proof gaps:**
  - No all-n proof or global certificate; n=3 SDP incomplete; exact certificates only at rational points.
- **Prior-art note:**
  - Phase1 PTC harness extended.

### E2-12 — w3 README table row labelled 'n=2 crystal s=.7/.8/.9 | k=10 | m=.100000 | nDelta=0 | Iq=2.302585 | ratio 0' actually uses the uniform max-code distribution (support 10, m=.1), not the true Stage-30 crystal global minimizer (support 13 S13, m=.09630123 at s=.7, Delta=.070727, Iq=2.301123, TRMI ratio .061472). w5 audit caught; PHASE2_RESULTS notes correction; conclusion 'crystals fail TRMI/S8' remains true via true crystals computed in w1/w4/w5. Stale mislabeled row remains in w3 README.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED DATA-LABEL / MINOR OVERCLAIM IN W3 README (CORRECTED IN POD E SYNTHESIS; VERDICT UNAFFECTED)  |  **Auditor:** c7-v-w4
- **Claim:** w3 README table row labelled 'n=2 crystal s=.7/.8/.9 | k=10 | m=.100000 | nDelta=0 | Iq=2.302585 | ratio 0' actually uses the uniform max-code distribution (support 10, m=.1), not the true Stage-30 crystal global minimizer (support 13 S13, m=.09630123 at s=.7, Delta=.070727, Iq=2.301123, TRMI ratio .061472). w5 audit caught; PHASE2_RESULTS notes correction; conclusion 'crystals fail TRMI/S8' remains true via true crystals computed in w1/w4/w5. Stale mislabeled row remains in w3 README.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §2 (w3 data-label correction)
  - runs/phase2/pod_e_entropy/members/c7-e-w3/README.md table ~line84
  - runs/phase2/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - true S13 crystal closed form m=1/(9+4/(1+s)^2), support 13, weights; uniform max-code m=.1 not global at s=.7
- **Exact checks / receipts:**
  - I independently recomputed true S13 at s=.7: m=289/3001=.09630123, Delta=.070726858, Iq=2.3011229, TRMI ratio .0614716, EOH .3018998 (phase1/2); uniform max-code has m=.1 and Delta=0, Iq=ln10=2.302585; these differ. Thus w3 row is wrong data label but not a wrong conclusion about true crystals.
- **Proof gaps:**
  - No effect on main status; w3 README should relabel row as 'uniform max-code feasible distribution (not global)'. Do not cite that row as crystal evidence; use true S13 numbers.
- **Prior-art note:**
  - S13 Stage30 certified crystals; w5 audit.

### E2-13 — Global certification status: DNN lower bound exactly vartheta^{-n} for all n,s>=u1 (phase1 proved); at n=2,s=3/5 candidate m=143104/1534511=.093257070168 vs DNN .090851972282 (gap 2.579%), K1 improved .092765173 (gap .527%), closes 79.5% of DNN gap; K1 at s=.56/.58 .091080363/.091954596 (gaps .091%/.337%); K1 at s=.70-.80 .095554052/.096379516/.096967584 not tight at crystals (Stage30 needed KKT-MILP); n=3 p* gap 3.705% DNN; Lasserre-2 n=3 .02751686 gap 3.239%; KKT-MILP at n=2 s=.6 case A infeasible, B incomplete; no new completed global certificate; no global counterexample inside window; p* global optimality open.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE GLOBAL-CERTIFICATION STATUS (HONEST; NO PROOF/COUNTEREXAMPLE)  |  **Auditor:** c7-v-w4
- **Claim:** Global certification status: DNN lower bound exactly vartheta^{-n} for all n,s>=u1 (phase1 proved); at n=2,s=3/5 candidate m=143104/1534511=.093257070168 vs DNN .090851972282 (gap 2.579%), K1 improved .092765173 (gap .527%), closes 79.5% of DNN gap; K1 at s=.56/.58 .091080363/.091954596 (gaps .091%/.337%); K1 at s=.70-.80 .095554052/.096379516/.096967584 not tight at crystals (Stage30 needed KKT-MILP); n=3 p* gap 3.705% DNN; Lasserre-2 n=3 .02751686 gap 3.239%; KKT-MILP at n=2 s=.6 case A infeasible, B incomplete; no new completed global certificate; no global counterexample inside window; p* global optimality open.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md §3
  - runs/phase2/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase2/pod_e_entropy/members/c7-e-w2/README.md
- **Laws checked:**
  - DNN floor proof (phase1) valid; K1>=DNN; gaps arithmetic
  - KKT-MILP case A infeasibility only partial
- **Exact checks / receipts:**
  - Arithmetic of gaps consistent; K1 rational cert replay PASS; no global certificate; K1 n=3 incomplete reported. No n=4 certification.
- **Proof gaps:**
  - Global optimality of n=2 s<1 and n=3 p* open; n>=4 none; KKT-MILP incomplete; K1 n=3 SDP no value.
- **Prior-art note:**
  - Phase0 DNN/Stage30 record; phase2 K1 rational improvement.

### E2-14 — Weighted-C5 compliance and mixed-LM status: weighted-C5 remains labelled NOT A PROOF ROUTE per PV-CORR-WC5-01; TRMI/EOH unaffected; mixed-LM affineness remains prior conditional equivalent reformulation; no new mixed-LM all-d proof; d=6 alpha(C7^6)>=1121 prediction prior conditional only; EOH out of scope/not revived.

- **Pod/source:** E  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** COMPLIANCE CONFIRMED / PRIOR_ART (NO STALE OVERCLAIM FOUND IN PHASE2 ROOT DOCS)  |  **Auditor:** c7-v-w4
- **Claim:** Weighted-C5 compliance and mixed-LM status: weighted-C5 remains labelled NOT A PROOF ROUTE per PV-CORR-WC5-01; TRMI/EOH unaffected; mixed-LM affineness remains prior conditional equivalent reformulation; no new mixed-LM all-d proof; d=6 alpha(C7^6)>=1121 prediction prior conditional only; EOH out of scope/not revived.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md
  - runs/phase2/pod_e_entropy/BLOCKER.md
  - runs/phase2/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - grepped phase2 Pod E docs for weighted-C5/mixed-LM; no revival/proof claims
- **Exact checks / receipts:**
  - Compliance confirmed: PHASE2_BRIEF targets only TRMI; results list no WC5/mixed-LM new proof; weighted-C5 not a proof route carried from phase0/1; mixed-LM prior conditional.
- **Proof gaps:**
  - Weighted-C5 gap open separate; mixed-LM (L) unproved; d=6 prediction conditional only.
- **Prior-art note:**
  - PV-CORR-WC5-01; phase0/1 mixed-LM.

### E2-15 — Overall Pod E phase2: no all-n proof of TRMI(1/8); no certified-global counterexample inside stated window at n=3 or n=4; only outside-window certified-global failures (n=2 crystals s>=.70, s=1); new spectral/Renyi identities and S8/RENYI(3/2) candidates unproved; K1 rational lower bound improved but not tight; no Theta(C7) bound; corridor unchanged.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (HONEST NEGATIVE PHASE2 RESULT)  |  **Auditor:** c7-v-w4
- **Claim:** Overall Pod E phase2: no all-n proof of TRMI(1/8); no certified-global counterexample inside stated window at n=3 or n=4; only outside-window certified-global failures (n=2 crystals s>=.70, s=1); new spectral/Renyi identities and S8/RENYI(3/2) candidates unproved; K1 rational lower bound improved but not tight; no Theta(C7) bound; corridor unchanged.
- **Evidence files:**
  - runs/phase2/pod_e_entropy/PHASE2_RESULTS.md
  - runs/phase2/pod_e_entropy/BLOCKER.md
  - runs/phase2/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - all claims audited above
- **Exact checks / receipts:**
  - Consistent with all outputs; no complete proof; honest labelling.
- **Proof gaps:**
  - M-TRMI(1/8) all-n global-minimizer inequality + non-crystallinity open; global optimality of candidates open; K1 gap 0.527% at n=2 s=.6; n=3 K1 SDP incomplete.
- **Prior-art note:**
  - TRMI/EOH phase0/1; phase2 new sublemmas.

### P2-NP-INEQUALITY — Candidate inequality: for M in C^{nd x nd} with all d x d diagonal blocks I_d (no other constraints), is sum_i sigma_i(M)^p >= d n^p (p<1)? If true for all d-representations then G_p(G)>=|V|^p; for C7 p>=ln(theta)/ln7~0.6165 gives G_p(C7)>=7^p>=theta (closing those p); combined with p->0 H_f=3.5 and maybe continuity would be major.

- **Pod/source:** pod_a_algebraic/c7-a-w4 test_block_np + my check  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CONDITIONAL / OPEN CONJECTURE (NOT PROVED; NOT REFUTED); W4 TEST IS INCONCLUSIVE BUT NEGATIVE-SEARCH CONSISTENT  |  **Auditor:** c7-v-w5
- **Claim:** Candidate inequality: for M in C^{nd x nd} with all d x d diagonal blocks I_d (no other constraints), is sum_i sigma_i(M)^p >= d n^p (p<1)? If true for all d-representations then G_p(G)>=|V|^p; for C7 p>=ln(theta)/ln7~0.6165 gives G_p(C7)>=7^p>=theta (closing those p); combined with p->0 H_f=3.5 and maybe continuity would be major.
- **Evidence files:**
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/test_block_np.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/test_block_np.txt
  - runs/phase2/pod_v_verify/c7-v-w5/outputs/w4_test_block_np_rerun.txt
- **Laws checked:**
  - status
  - w4_test
  - caveat
  - my_random_probe
- **Exact checks / receipts:**
  - outputs/w4_test_block_np_rerun.txt (read-only rerun of their script): all violation=False; their reported 'best' misses J⊗I equality (see e.g. n=2 d=2 p=.1 3.0365 vs 2.1435)
  - my inline random probe: best random sum sigma^p equals d n^p at p=.5,.9 for all tested n,d; at p=.1 slightly above target (2.164 vs 2.143 etc); no violation
  - if inequality true: G_p(C7)>=7^p; ln(theta)/ln7 = 0.61645...; for p>=0.6165 lower 7^p>=theta (3.3177); for p<0.6165 only 7^p<theta so still need p->0/H_f interpolation
  - related relaxation w4 relaxation_global shows constraints sum=7d, product top3d>=1 alone give one-large pattern value ->3 as d->infinity, i.e. those constraints do NOT imply the d n^p bound; block-diagonal structure is essential
- **Proof gaps:**
  - prove sum sigma_i(M)^p >= d n^p for all block matrices with diagonal blocks I_d (p<=1), OR find explicit counterexample (n>=2,d>=2); special d-representation case may be easier
- **Prior-art note:**
  - no archive hit for this block-diagonal-I Schatten inequality found; related to Schatten quasi-norm inequalities; novelty plausible.
- **Notes:**
  - n^p lower bound is NOT disproved; prior claim 'invalid' only concerns the trace derivation. It is an OPEN candidate with promising numerical support (no violation in all tested small cases); no proof
  - w4 test_block_np implementation incomplete for minima because J⊗I seed absent; still no counterexample

### P2-LEAD-SEARCH — lead complex d=2 general search (48 starts p=.005...5) reports best 5.87-6.50, below_theta false; rank7 manifold 120 trials reports best_Gp_.05=4.164, pseudodet 128-129.85; claim negative search.

- **Pod/source:** pod_a_algebraic/lead (Phase 2)  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CONDITIONAL / NUMERICAL ONLY; OVERCLAIM IF REPORTED 'BEST' CITED AS SEARCH OPTIMUM; BUGS REQUIRE FIX (EVALUATE SEED VALUE; THRESHOLD SINGULAR VALUES)  |  **Auditor:** c7-v-w5
- **Claim:** lead complex d=2 general search (48 starts p=.005...5) reports best 5.87-6.50, below_theta false; rank7 manifold 120 trials reports best_Gp_.05=4.164, pseudodet 128-129.85; claim negative search.
- **Evidence files:**
  - runs/phase2/pod_a_algebraic/agents/lead/scripts/gp_d2_complex_search.py
  - runs/phase2/pod_a_algebraic/agents/lead/outputs/gp_d2_complex_search.json
  - runs/phase2/pod_a_algebraic/agents/lead/scripts/gp_rank7_manifold.py
  - runs/phase2/pod_a_algebraic/agents/lead/outputs/gp_rank7_manifold.json
- **Laws checked:**
  - reported_best_validity
- **Exact checks / receipts:**
  - outputs/audit_pod_a_phase2.txt section A: all 8 reported bests exceed feasible clique witness by +0.92..+2.99; source check confirms best=1e9 and only r.fun compared; witness_x() in starts but initial value not evaluated
  - rank7 manifold: best_Gp_.05 reported 4.164029; recomputed from saved svals with threshold sv>1e-9 = 3.623456; recomputed including all 14 numerical svals (7 ~1e-16 zeros contribute ~0.54 at p=.05) = 4.164029. Reporting bug: numerical-zero singular values^0.05 inflated profile by +0.5406. Thresholded 3.623456 is ~clique at p=.05 (3.623427) slightly worse; still >theta (margin .3058)
  - pseudodet first7 128.0-129.85; all samples rank~7 near N7; no matrices saved (only svals) so cannot independently recompute beyond saved svals
- **Proof gaps:**
  - fix reporting bugs; save candidate matrices/vectors if claiming best values
- **Prior-art note:**
  - n/a
- **Notes:**
  - both lead phase-2 search reports have metric bugs; no evidence of any point better than clique; no sub-theta value; negative conclusion true but receipts must be fixed

### P2-W4-ROUND2 — w4 phase2: eps-homotopy d=2 search (17 seeds incl witness), d=3..6 search (incl padded clique/witness), Hermitian d=2 search, rank-target sampling; lower-bound relaxation of necessary spectral constraints and global relaxation showing one-large ->3; all no improvement.

- **Pod/source:** pod_a_algebraic/c7-a-w4 (Phase 2)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SEARCH CALIBRATION; RELAXATION LOWER-BOUND CLAIMS MUST BE LABELLED NUMERICAL/INSUFFICIENT (NOT CERTIFIED LOWER BOUNDS)  |  **Auditor:** c7-v-w5
- **Claim:** w4 phase2: eps-homotopy d=2 search (17 seeds incl witness), d=3..6 search (incl padded clique/witness), Hermitian d=2 search, rank-target sampling; lower-bound relaxation of necessary spectral constraints and global relaxation showing one-large ->3; all no improvement.
- **Evidence files:**
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/gp_round2_d2.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_d2.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/gp_round2_dims.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_dims.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/gp_round2_hermitian.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_round2_hermitian.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/gp_rank_targets.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/lower_bound_relaxation.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/lower_bound_relaxation.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/scripts/relaxation_global.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w4/outputs/relaxation_global.json
- **Laws checked:**
  - round2_d2
  - round2_dims
  - hermitian
  - rank_targets
  - lower_bound_relaxation
  - relaxation_global
- **Exact checks / receipts:**
  - read all JSONs: every improved=False; every best/witness > theta; round2_d2 witness 3.512151/.005 ..6.531231/.9
  - relaxation_global values below theta; consistent with my earlier observation x=(5,1,1,eps)->3.175 at p=.1; no proof lower bound from spectral constraints
  - lower_bound_relaxation equality sum=14 is an extra assumption (trace=14, nuclear>=14) invalid as a relaxation of all d-reps
- **Proof gaps:**
  - G_p>=H_f/theta still open; prove or refute block n^p inequality
- **Prior-art note:**
  - w4 phase2 is continuation of phase1 G_p; no exact prior duplicate; no subtheta result.
- **Notes:**
  - all w4 phase2 searches negative (no improvement over clique witness); best remains 3.5*2^p
  - relaxation route cannot yield dual >=theta; numerical relaxation values below theta confirm insufficiency
  - test_block_np: see P2-NP-INEQUALITY (open; w4 missed J⊗I equality point)

### P2-W5-CERT — w5 exact rational/interval certifier (theta enclosure via Machin/Sturm; rational-rank factorization; eigenvalue isolation); certifies clique witness intervals above theta; certifies rational similarity candidate and integer rank14 candidate above theta; searches negative; toy profile frontier thresholds.

- **Pod/source:** pod_a_algebraic/c7-a-w5 (Phase 2)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (EXACT CERTIFIER + CERTIFIED ABOVE-THETA RATIONAL CANDIDATES); SEARCHES NEGATIVE (WITH ONE REPORTING BUG); NO STRICT IMPROVEMENT  |  **Auditor:** c7-v-w5
- **Claim:** w5 exact rational/interval certifier (theta enclosure via Machin/Sturm; rational-rank factorization; eigenvalue isolation); certifies clique witness intervals above theta; certifies rational similarity candidate and integer rank14 candidate above theta; searches negative; toy profile frontier thresholds.
- **Evidence files:**
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/scripts/sharp_certifier.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/scripts/search_gp_phase2.py
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/search_gp_phase2.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/certify_clique_N7.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/candidate_rational_similarity_d2.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/certify_rational_similarity_d2.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/candidate_integer_rank14_d2.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/certify_integer_rank14_d2.json
  - runs/phase2/pod_a_algebraic/agents/c7-a-w5/outputs/profile_analysis.json
- **Laws checked:**
  - certifier
  - rational_candidate
  - integer_rank14
  - search
  - profile_frontier
- **Exact checks / receipts:**
  - outputs/w5_sharp_certifier_selftest.txt; outputs/audit_pod_a_phase2.txt section C: theta width 3.73e-61; clique p=.005 3.512151 interval above; p=.1 3.751207 above; p=.5 4.949747 above; p=.95 6.761554 above
  - certify_rational_similarity_d2.json: valid structure true, p=1/200 lower 3.515837607119 > theta (theta 3.317667) certified_above True; p=1/20 3.661825 certified_above True; no below
  - certify_integer_rank14_d2.json: p=1/200 7.005534 certified_above True; rank14
  - search_gp_phase2.json: random_integer_scan n=920 best 3.5165556; sparse best 6.005; D7 best ~clique; general_d2_gradient 6.50-6.87 (bug); similarity n=300 best_min 3.512748 >3.512151; time 9.56s
  - hygiene: w5 scripts/__pycache__ created at 13:53:48 and 13:55:12 (cpython pyc) inside Pod A phase2 dir -> violates no-pycache rule; report to lead/Pod A
- **Proof gaps:**
  - no subtheta candidate; G_p>=theta/H_f open
- **Prior-art note:**
  - w5 certifier new tool for G_p; no exact prior duplicate; exact interval method sound (verified selftest).
- **Notes:**
  - strongest new receipts: exact rational/interval G_p certificates for feasible d=2 matrices, all strictly above theta; no subtheta matrix found
  - general_d2_gradient search bug (best worse than feasible witness); should initialize best with witness value and save candidates
  - profile frontier exploratory only; no feasible one-large matrix; no lower bound

### P2-W1-W2-SEARCH — w1: rank7 manifold sampling (120 trials; 61 good rank7 real-eig), rank-r sampling r=8,9,10,12,14, 0/1 simulated annealing search; exhaustive 16640 perfect matchings of C7[K2] (16 cycle types). w2: block-circulant explore d=2,3; Hermitian/reflection/general symmetry search.

- **Pod/source:** pod_a_algebraic/c7-a-w1, c7-a-w2 (Phase 2)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE SEARCH / CALIBRATION  |  **Auditor:** c7-v-w5
- **Claim:** w1: rank7 manifold sampling (120 trials; 61 good rank7 real-eig), rank-r sampling r=8,9,10,12,14, 0/1 simulated annealing search; exhaustive 16640 perfect matchings of C7[K2] (16 cycle types). w2: block-circulant explore d=2,3; Hermitian/reflection/general symmetry search.
- **Evidence files:**
  - runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/01_rank7_manifold.log
  - runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/02_matching_search.log
  - runs/phase2/pod_a_algebraic/agents/c7-a-w1/outputs/03_rank_r_and_01_search.log
  - runs/phase2/pod_a_algebraic/agents/c7-a-w2/outputs/gp_blockcirculant_explore.log
  - runs/phase2/pod_a_algebraic/agents/c7-a-w2/outputs/gp_symmetry_general.log
- **Laws checked:**
  - w1_rank7
  - w1_ranks
  - w1_matching
  - w2
- **Exact checks / receipts:**
  - read logs; all best values > theta; matching search exhaustive over perfect matchings (not all matrices) gives clique for every p
  - w1 rank-r best values are upper bounds from AP-like sampling; no npy saved? (no matrix files scanned in phase2 yet; only logs/json)
- **Proof gaps:**
  - not all matrices covered; no proof G_p>=theta
- **Prior-art note:**
  - independent phase2 confirmations of G_p negative search; no prior duplicate issue
- **Notes:**
  - all independent structured searches negative; clique witness consistently best; perfect-matching exhaustive within class confirms clique optimal among perfect matchings
  - no subtheta value; no lower bound

### P2-THETABOX — Theta_box/box-secant carried facts: Phi_box=1+r_+, r_+(C5)=r_+(C7)=2, non-submultiplicative 10>9, sqrt11<theta finite n=2 only; r_+(C7^3)<=41, r_+(C7^4)<=146 (root147^.25=3.482>theta), target<=120 unattainable; bar chi(C7^2)=14, bar chi(C7^3)=49. Stage-27 prior art; rank-24 floor refuted by rank-16 symmetric Gram.

- **Pod/source:** Pod A (carried; Pod A phase2 STATUS: do NOT revisit)  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART RESTATEMENT + CONDITIONAL OPEN POWER LAW; FINITE-LEVEL ONLY; NO NEW PHASE2 RESULT  |  **Auditor:** c7-v-w5
- **Claim:** Theta_box/box-secant carried facts: Phi_box=1+r_+, r_+(C5)=r_+(C7)=2, non-submultiplicative 10>9, sqrt11<theta finite n=2 only; r_+(C7^3)<=41, r_+(C7^4)<=146 (root147^.25=3.482>theta), target<=120 unattainable; bar chi(C7^2)=14, bar chi(C7^3)=49. Stage-27 prior art; rank-24 floor refuted by rank-16 symmetric Gram.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/OBJECT.md
  - runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/02_lift_C7_4.json
  - runs/phase2/pod_v_verify/c7-v-w5/outputs/box_phase2.txt
- **Laws checked:**
  - normalization
  - multiplicativity
  - finite_level
- **Exact checks / receipts:**
  - outputs/box_phase2.txt: all carried explicit values re-verified (alpha, non-submult, witness, sqrt11<theta)
- **Proof gaps:**
  - r_+(C7^{2k})<=11^k-1 all k unproved; r_+(C7^4)<=120 impossible via block-simplex lift (min rank 128); full rank interval r_+(C7^4) in [107,146]
- **Prior-art note:**
  - Stage27 S3 prior art exact lines; Stage27 Thm3.2(1) rank24 REFUTED by w2 rank16; Z7-circulant asymmetric drop 24->14 claim uses 24 floor; note as prior-theorem erratum; open power law remains Tier-2/gated
- **Notes:**
  - unchanged prior art/open; no new power law construction; Pod A STATUS explicitly says do not revisit (correct)

### P2-PRIOR-ART-NOVELTY — Archive FTS for phase2 acronyms: Q_H, umbrella defect, weighted clique cover, theta-tight quotient, G_p, theta_w, TRMI/EOH, F2/rho2, Q~, VBP.

- **Pod/source:** Prior-art / novelty scan (Phase-2 acronyms + carried)  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART / NOVELTY RECORD  |  **Auditor:** c7-v-w5
- **Claim:** Archive FTS for phase2 acronyms: Q_H, umbrella defect, weighted clique cover, theta-tight quotient, G_p, theta_w, TRMI/EOH, F2/rho2, Q~, VBP.
- **Evidence files:**
  - runs/phase2/pod_v_verify/c7-v-w5/scripts/prior_art_phase2.py
  - runs/phase2/pod_v_verify/c7-v-w5/outputs/prior_art_phase2.txt
- **Laws checked:**
  - n/a
- **Exact checks / receipts:**
  - Q_H prior cycle18 S18.1 exhaustive k=1,2 subgroup quotients; §1.2 arbitrary-I coset projection refuted; phase2 Pod L 49-vertex theta-tightness is specialization (not Pod A)
  - umbrella prior art asymptotic_dual_attack / invention-first blackboard
  - weighted clique cover prior Stage18LB Lean
  - TRMI/EOH no exact archive hits (new names)
  - G_p no exact duplicate; W25.3 psi_p d=1 killed/cycle15/Li O_p/fractional Haemers
  - Theta_box Stage27 prior; rank24 floor refuted
  - Qtilde prior W1-TENSOR-03/stage11; F2 prior Lasserre-2 lineage; VBP prior external row-dependent record
- **Prior-art note:**
  - See prior_art_phase2.txt and PRIOR_ART dictionary in submission.json
- **Notes:**
  - no new Pod A acronym needing novelty claim beyond G_p (no duplicate, plausible); Q_H/umbrella/weighted clique are prior concepts; TRMI/EOH new names

### P2-ERRATA — Carried wording errata: homomorphism monotonicity direction; integer-obstruction shorthand; W1-D no-go proof gap; W2-A non-translation coherent-config scope; minrank(G27)=7; sign-theta nonpos=1; n^p status; w4 weighted-clique 'equal every p'; Stage27 rank24; w5 pycache; phase2 root docs absent.

- **Pod/source:** Phase0/1 root docs and phase2 hygiene  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM / DEFINITIONAL ERRORS CARRIED; PHASE2 STATUS CORRECT ON THETA_BOX; HYGIENE VIOLATION (PYCACHE) TO FIX  |  **Auditor:** c7-v-w5
- **Claim:** Carried wording errata: homomorphism monotonicity direction; integer-obstruction shorthand; W1-D no-go proof gap; W2-A non-translation coherent-config scope; minrank(G27)=7; sign-theta nonpos=1; n^p status; w4 weighted-clique 'equal every p'; Stage27 rank24; w5 pycache; phase2 root docs absent.
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/STATUS.md
  - runs/phase2/pod_a_algebraic/STATUS.md
- **Laws checked:**
  - homomorphism_law
  - integer
  - W1D
  - W2A
  - minrank_G27
  - n^p
- **Exact checks / receipts:**
  - phase1 README/submission detail; outputs/audit_pod_a_phase2.txt; phase2 Pod A STATUS acknowledges Theta_box prior art and restricts to G_p (correct)
  - w5 scripts/__pycache__ created inside Pod A phase2 dir at 13:53:48 and 13:55:12 -> hygiene violation (no pycache); report
  - phase2 Pod A root only STATUS.md; no OBJECT/CALIBRATION/LEDGER/BLOCKER/POD_REPORT at final poll
- **Proof gaps:**
  - fix OBJECT law M, integer shorthand, W1-D, W2-A scope, minrank G27, weighted-clique sentence; remove pycache
- **Prior-art note:**
  - n/a
- **Notes:**
  - errata still unresolved in root docs; phase2 STATUS corrected Theta_box scope; n^p status updated to open; pycache hygiene issue in w5

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (21 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_weighted_type/README.md`, `pod_s_spectral/w1_weighted_type/outputs/summary.json`, `pod_s_spectral/w1_weighted_type/submission.md`, `pod_s_spectral/w2_closure_hypotheses/README.md`, `pod_s_spectral/w2_closure_hypotheses/outputs/02_validate_reflexive_candidates.json`, `pod_s_spectral/w2_closure_hypotheses/submission.md`, `pod_s_spectral/w3_nonconic_invariants/README.md`, `pod_s_spectral/w3_nonconic_invariants/submission.md`, `pod_s_spectral/w4_asymmetric_corners/README.md`, `pod_s_spectral/w4_asymmetric_corners/outputs/corner_ledger.json`, `pod_s_spectral/w4_asymmetric_corners/submission.md`, `pod_s_spectral/w5_phase2_cert/README.md`, `pod_s_spectral/w5_phase2_cert/outputs/phase2_audit_report.json`, `pod_s_spectral/w5_phase2_cert/submission.md`
- **pod_t_tensor** (19 candidate-bearing docs): `pod_t_tensor/BLOCKER.md`, `pod_t_tensor/COMMON_BRIEF_P2.md`, `pod_t_tensor/LEDGER.md`, `pod_t_tensor/agents/c7-pod-t/README.md`, `pod_t_tensor/agents/c7-pod-t/submission.json`, `pod_t_tensor/agents/c7-t-w1/README.md`, `pod_t_tensor/agents/c7-t-w1/submission.json`, `pod_t_tensor/agents/c7-t-w2/README.md`, `pod_t_tensor/agents/c7-t-w2/outputs/hard_candidates_phase2_partial.json`, `pod_t_tensor/agents/c7-t-w2/submission.json`, `pod_t_tensor/agents/c7-t-w3/README.md`, `pod_t_tensor/agents/c7-t-w3/outputs/p2_summary.json`, `pod_t_tensor/agents/c7-t-w3/submission.json`, `pod_t_tensor/agents/c7-t-w4/README.md`, `pod_t_tensor/agents/c7-t-w4/outputs/koszul_candidates.json`, `pod_t_tensor/agents/c7-t-w4/submission.json`, `pod_t_tensor/agents/c7-t-w5/CLAIM_LEDGER_P2.md`, `pod_t_tensor/agents/c7-t-w5/README.md`, `pod_t_tensor/agents/c7-t-w5/submission.json`
- **pod_l_lower** (17 candidate-bearing docs): `pod_l_lower/BLOCKER.md`, `pod_l_lower/LEDGER.md`, `pod_l_lower/POD_REPORT.json`, `pod_l_lower/POD_REPORT.md`, `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/outputs/phase2_summary.json`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (21 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE2_BRIEF.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase1.md`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase1.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase2_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase2_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase2_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (19 candidate-bearing docs): `pod_a_algebraic/PHASE2_BLOCKER.md`, `pod_a_algebraic/PHASE2_LEDGER.md`, `pod_a_algebraic/POD_REPORT.json`, `pod_a_algebraic/POD_REPORT.md`, `pod_a_algebraic/agents/c7-a-w1/README.md`, `pod_a_algebraic/agents/c7-a-w1/submission.json`, `pod_a_algebraic/agents/c7-a-w2/README.md`, `pod_a_algebraic/agents/c7-a-w2/submission.json`, `pod_a_algebraic/agents/c7-a-w3/README.md`, `pod_a_algebraic/agents/c7-a-w3/submission.json`, `pod_a_algebraic/agents/c7-a-w4/README.md`, `pod_a_algebraic/agents/c7-a-w4/submission.json`, `pod_a_algebraic/agents/c7-a-w5/README.md`, `pod_a_algebraic/agents/c7-a-w5/outputs/best_integer_candidate.json`, `pod_a_algebraic/agents/c7-a-w5/outputs/candidate_integer_rank14_d2.json`, `pod_a_algebraic/agents/c7-a-w5/outputs/candidate_rational_similarity_d2.json`, `pod_a_algebraic/agents/c7-a-w5/submission.json`, `pod_a_algebraic/agents/lead/README.md`, `pod_a_algebraic/agents/lead/submission.json`

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


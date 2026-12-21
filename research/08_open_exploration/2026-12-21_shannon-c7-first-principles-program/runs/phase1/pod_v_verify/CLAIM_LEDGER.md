# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T18:49:12+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

- `alpha(C5)=2`, `alpha(C7)=3`, `alpha(C7bar)=2`, `alpha(C7 boxtimes C7bar)=7` (exact branch-and-bound), `alpha(C7^2)=10` (exact, rate 3.16227766).
- `vartheta(C5)=sqrt(5)=2.23606797749979`; `vartheta(C7)=3.3176672073940954` is the exact root of `x^3+7x^2-49x+49` (200-bit rational bracket).
- `G27 = SRG(27,10,1,5)`: alpha=6, omega=3, rank_Q(I-A)=7 -> `6 <= Theta(G27) <= 7 < 9 = vartheta(G27)`.
- Harness receipt: `lead/outputs/calibration_receipt.json`, status `ALL_EXACT_SELFTESTS_PASSED`, script sha256 `b245681341537dc2...`.

## 1. Candidate ledger

Total entries: **80**. Canonical verdict classes: `CONDITIONAL`=16, `OPEN`=2, `OTHER`=1, `OVERCLAIM`=3, `PRIOR_ART`=8, `PROVED_FRAGMENT`=13, `REFUTED`=9, `VALID_FRAGMENT`=28.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P1-CAL-01 — Phase-1 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran phase-0 exact harnesses in phase1 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code, C5^4 nonlinear code 25 zero-conflict; G27 SRG(27,10,1,5) alpha=6, omega=3, rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7) root of x^3+7x^2-49x+49; floor(theta^d) d<=10; exact MS-QUAD-47 refutation phi(C7)=201/61, phi(C5[Kbar2])=4, phi(G^2)>=20>16.
- **Evidence files:**
  - runs/phase1/pod_v_verify/lead/scripts/pod_v_harness.py
  - runs/phase1/pod_v_verify/lead/outputs/pod_v_harness_p1.json
  - runs/phase1/pod_v_verify/lead/outputs/check_pod_l_constants_p1.json
  - runs/phase1/pod_v_verify/lead/outputs/check_msquad47_p1.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED (script sha256 b24568134153...)
  - check_pod_l_constants PASS
  - check_msquad47 exact L3 refutation reproduced

### P1-CARRY-WC5 — Weighted-C5 -> Theta(C7) implication remains reversed/not established (PV-CORR-WC5-01)

- **Pod/source:** programme correction (carried)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (INHERITED IMPLICATION REVERSED; PHASE-0 CORRECTION CARRIED INTO PHASE-1)  |  **Auditor:** lead
- **Claim:** Inherited Step-19/21 claim that strict full-support C(C5,P)<lambda(C5,P) implies Theta(C7)<theta is reversed/not established. Primary lines: STEP19_BLACKBOARD_SYNTHESIS.md:56 Theta(C7)^5 >= Theta_w(H6) (lower bound); :132-133 & r3_dual_prover.md:53-54 D2 Theta_w(P*)<=Theta_w(H6)<=322+Theta_w(Q) (weighted pentagons only). Pod S S0 and Pod E weighted-C5 track are not-a-proof-route; TRMI/EOH unaffected.
- **Evidence files:**
  - runs/phase0/pod_v_verify/lead/outputs/weighted_c5_reduction_audit.md
  - runs/phase0/pod_v_verify/lead/CLAIM_ENTRIES.json
- **Notes:**
  - Check Phase-1 pod docs do not relapse; residual phase0 stale lines: pod_s CALIBRATION.md:52-54 and campaign PLAN.md were to be relabelled. Re-audit in Phase 1.

### P1-GP — G_p Schatten-p block functional

- **Pod/source:** A (carried live fragment)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (UPDATED BY P1-RESULT-A: NO SUB-THETA VALUE; BEST UPPER 3.5*2^P; N^P LOWER BOUND OPEN/UNPROVED)  |  **Auditor:** lead
- **Claim:** G_p(G)=inf_{d,M}||M||_p^p/d, M_vv=I_d, M_uv=0 on nonedges; alpha<=G_p (Fan interlacing), Kronecker strong-product submultiplicativity, G_p=|V| for p>=1, G_p->H_f as p->0+. Phase-0 best explicit C7 upper 3.5489 at p=.02 (clique-partition d=2 matrix, 3.5*2^p) > theta; no sub-theta value found. Phase-1 question: explicit block matrix with sum sigma^p/d<theta or dual lower bound >=theta.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/agents/c7-a-w4/scripts/block_representation_probe.py
- **Proof gaps:**
  - No explicit matrix giving G_p(C7)<theta; d->inf limit/lower bound open

### P1-THETABOX — Theta_box PSD box-secant capacity closure

- **Pod/source:** A (carried live fragment)  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART (UPDATED BY P1-RESULT-A: THETA_BOX CLOSURE IS STAGE-27 PRIOR ART; OPEN POWER LAW; NO NEW OBJECT)  |  **Auditor:** lead
- **Claim:** Phi_box=1+r_+, alpha<=Phi_box, r_+(C5)=r_+(C7)=2, non-submultiplicative 1+r_+(C7^2)>=10>9; Theta_box=liminf_n(1+r_+(G^n))^{1/n}>=Theta; finite n=2 rank-10 PSD sign witness gives sqrt11<theta (gap 1.0424e-3) prior Track H only; target power law r_+(C7^{2k})<=11^k-1 along subsequence open.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/OBJECT.md
- **Proof gaps:**
  - No power-law construction for sign matrices; naive Kronecker fails

### P1-F2 — F_2 Lasserre-2 tensor-power closure

- **Pod/source:** S (carried live fragment)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (UPDATED BY P1-RESULT-S: H2 PROVED, RHO_2 SUPERMULTIPLICATIVE => F_2 EXISTS >=THETA; H3 OPEN/C>=5/4; F_2 EMPIRICALLY THETA-TIGHT, NO STRICT BOUND)  |  **Auditor:** lead
- **Claim:** F_rho(G)=lim_n rho(G^n)^{1/n} closure theorem valid when rho>=alpha normalized monotone and rho(G boxtimes H)<=C rho(G)rho(H). Level-2 Lasserre rho_2 gives F_2 candidate; H2 cohom-monotonicity + H3 constant-C submultiplicativity open; C>=5/4 from C5^2 vs n=4 need C<1.0569; only asymptotic rho_2(C7^n)^{1/n}<theta can work.
- **Evidence files:**
  - runs/phase0/pod_s_spectral/w2_graphlimit_corner/submission.md
- **Proof gaps:**
  - H2/H3 unproved; no all-n level-2 value below theta

### P1-QTILDE — Q~ on sparse sound pattern-fitting C7 tensors

- **Pod/source:** T (carried live fragment)  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (UPDATED BY P1-RESULT-T: DENSE 77/P3 SEALED >=4; 16 EXACT D4 SEALS; GENERIC Q>=4 ON OPEN DENSE SUBSET; SPARSE ESCAPE <=34 OFFDIAG FOR 77, <=20 FOR P3; NO Q<THETA)  |  **Auditor:** lead
- **Claim:** Only unsealed tensor functional Q~; sound pattern-fitting class (P3-star 63, plus 3 maximal 77-support sound families at s=3). Every P3-fitting tensor with >=21 nonzero off-diagonal triples has monomial <4> degeneration => H>=4; escape locus <=20 nonzero off-diagonal triples. No Q~(T)<theta or >=7/2 bound known; Phase-1 asks explicit sparse T with Q~<theta or rigorous class lower bound.
- **Evidence files:**
  - runs/phase0/pod_t_tensor/BLOCKER.md
- **Proof gaps:**
  - No Q~ bound on sparse escape tensors; Q~ non-additive

### P1-ENTROPY — TRMI(1/8) / EOH(9/20,1/2) all-n global-minimizer inequalities

- **Pod/source:** E (carried live fragment)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CONDITIONAL / OPEN (UPDATED BY P1-RESULT-E: NO ALL-N PROOF; ONLY EOH FAILS LOCAL KKT; U3 RETRACTED; EOH ENLARGEMENTS REFUTED; TRMI LOCAL-ROBUST)  |  **Auditor:** lead
- **Claim:** Candidate all-n inequalities at global minimizers of m_n(s): TRMI(1/8): Delta_n(s;p)>=I_q/(8n) on [u1,3/5]; EOH(9/20,1/2): Delta_n>=0.45 Lambda_n^{1/2} on [14/25,3/5]. Both hold at computed n=1,2,3 global candidate points with small margin, fail at exact strict local KKT minimizers S62/S65; global-minimizer all-n versions open; conditional Theta<=3.3140073572 (TRMI)/3.3165802608 (EOH) unproved. Phase-1 attempts all-n proof or exact global counterexample.
- **Evidence files:**
  - runs/phase0/pod_e_entropy/OBJECT.md
  - runs/phase1/pod_e_entropy/PHASE1_BRIEF.md
- **Proof gaps:**
  - All-n global-minimizer floor unproved; local KKT counterexamples warn

### P1-LSTAR — VBP block systems and theta-tight lemma L*

- **Pod/source:** L (carried live fragment)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN / VALID FRAGMENTS (UPDATED BY P1-RESULT-L: WEIGHTED-THETA CEILING, PERFECT-CONFLICT NO-GO, M=1 CLASSIFICATION, M=2 CATALOG, QUOTIENT CONDITIONAL REDUCTION; NO THETA-TIGHT BLOCK SYSTEM)  |  **Auditor:** lead
- **Claim:** Versioned block products: weight formula, R_m(A) rate functional, universality sup R_m=Theta(C7), renormalization monotonicity R_{mN}(B)<=R_m(A); theta not Perron => no finite-state nonnegative-integer linear transfer tower attains theta; theta^d irrational floors d<=10. Lemma L*: existence of theta-tight block system; sequence form tautological/equality branch, fixed-m strictly stronger; no construction. Phase-1 asks actual theta-tight block system or new obstruction.
- **Evidence files:**
  - runs/phase0/pod_l_lower/OBJECT.md
- **Proof gaps:**
  - No theta-tight block system; L* equivalent to equality branch

### P1-RESULT-T — Pod T phase1: 77-support classification, generic Q>=4 dominance, 16 exact D4 seals, sparse escape open; no Q~<theta

- **Pod/source:** T (phase1)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT (NEW EXACT LOWER BOUNDS / OPEN DENSE DOMINANCE / EXACT D4 SEALS); ML-P1 REMAINS OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod T phase1 (same roster) results: (1) three inclusion-maximal graph-universal sound 3-mode families F357/F367/F567 (masks {3,5,7},{3,6,7},{5,6,7}), each 77 supports = 49 clique + 28 non-clique; P3 63 not maximal; (2) exact 77-support monomial classification: 90,727 4-matchings, 3,346 D7xS2 orbits, 139 feasible orbit reps (weights exact integer, 0 violations), 3,864 feasible D, 3,752 hyperedges, min hitting set 36/70 in all three families -> every 77-fitting tensor with >=35 nonzero off-diagonal triples has <4> <=_deg T, H>=4; escape locus <=34 nonzero off-diagonal; (3) generic plain-subrank dominance: exact rational/integer witnesses in F357 and F567 with (A x B x C)T=D4 over Q and MAPS-ONLY 64x84 Jacobian rank 64 -> by IFT Q(T)>=4 on a nonempty Zariski-open dense subset of each 77-support space (all three by mode permutations). Caveats: sparse/singular points excluded (T_cover, T_Q4 maps-only rank 40); P3/K3 spaces not covered; over Q/C not finite fields; gives Q>=4 not Q~>=7/2; (4) 16 exact rational D4<=T certificates (w3) independently verified incl. lead minimal P3 escape all-ones O20 (27 nnz) -> H(T)>=4 for every admissible monotone submultiplicative normalised H (additive or not); T_Q4 has Q=Q~=4 exactly (flattening ranks (7,7,4); clique-supported); (5) sparse O34 all-ones tensors Q>=4 numeric only (~1e-16 residual; no exact rational maps), Q~<=6/5 by flattening; no Q=3 witness, no Q~<theta, no H<theta. Errata: lead dominance_d4 full-Jacobian docstring wrong (maps-only needed; conclusion stands via witnesses); PHASE1_RESULTS 'all tested sparse candidates have exact Q>=4' false for three O34 numeric-only; O34 choices differ by family.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/BLOCKER.md
  - runs/phase1/pod_t_tensor/LEDGER.md
  - runs/phase1/pod_v_verify/c7-v-w3/submission.json
  - runs/phase1/pod_v_verify/c7-v-w3/outputs/verify_w5_dominance.out
  - runs/phase1/pod_v_verify/c7-v-w3/outputs/audit_enum77.out
- **Exact checks / receipts:**
  - w3 independently reproduced 90727 matchings/3346 orbits/139 feasible exact weights/3864 D/3752 hyperedges/min hitting set 36 (HiGHS), max escape offdiag 34
  - w3 reconstructed and verified all 16 (A x B x C)T=D4 exact Fraction candidates; maps-only Jacobian rank 64 for lead/w5/w1 witnesses at primes
  - w1 independently verified dominance witnesses and 16/16 certs; w2 enumeration set-equality; T_Q4 flattening ranks (7,7,4) exact
  - Caveat: 3,207 infeasible orbit reps filtered by floating LP only (no Farkas certs); feasible side exact
- **Proof gaps:**
  - No Q(T)=3 witness on sparse escape locus; no proof Q~(T)<theta or H(T)<theta for any sound C7 tensor; sparse O34 Q>=4 numeric only

### P1-RESULT-S — Pod S phase1: H2 proved, rho_2 supermultiplicative, H3 open/C>=5/4, F_2 theta-tight empirically; alternative closures rho_OC/rho_clq refuted

- **Pod/source:** S (phase1)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** PROVED_FRAGMENT (H2, SUPERMULTIPLICATIVITY, EXACT CERTIFICATES, CLOSURE OBSTRUCTIONS); F_2/H3 CONDITIONAL/OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod S phase1 results: (1) H2 cohomomorphism monotonicity of level-2 Lasserre rho_2 PROVED for all finite graphs (pseudo-distribution pushforward; verified n<=6 28,594 pairs 0 violations; lead's K1,5 'violation' was solver artifact; rho_2(K1,5)=5); (2) rho_2 is SUPERmultiplicative rho_2(G boxtimes H)>=rho_2(G)rho_2(H) (product pseudo-distribution; proof audited valid; strict C5^2: rho_2(C5^2)=5>4=rho_2(C5)^2), so F_2(G)=sup_n rho_2(G^n)^{1/n}=lim exists by Fekete and F_2>=Theta without H3; supermultiplicativity is the opposite direction to a finite-level submultiplicative handle; 'F_2 is not a spectral point/not a valid spectral point' is NOT proved (exact strong-product multiplicativity and disjoint-union additivity remain open; supermultiplicativity does not refute exact multiplicativity); (3) H3 constant-C upper submultiplicativity OPEN; C=1 FALSE; exact forced lower bounds C>=5/4 (C5^2), C>=7/6 (C5xC7), C>=10/9 (C7^2); observed sup ratio 1.25; (4) exact rational certificates rho_2(C5)=2, rho_2(C7)=3, rho_2(C5^2)=5 via alpha=theta=5; rho_2=alpha on 208 graphs n<=6; G27 rho_2=6; rho_2(C7^2) in [10.006281876,10.014761949], C7^3 [34.052169405,34.113846976], C7^4 [114.955024,116.705994]; roots a_n/theta=.9043,.9537,.9773,.9888; deficits halve => F_2 is theta-tight only as strong numerical evidence (not a theorem); no exponential absolute deficit in data; (5) closure theory: F_liminf validity for any rho>=alpha; strict <theta requires exponential absolute deficit; fixed-level closures theta-tight (prior Bucket-27 covers weaker Terwilliger/theta_k hierarchy, not automatically plain level-2 Lasserre rho_2; an extra lift is unverified; w4's Bucket-27 kill of rho_2 scope-overreaches); new closures rho_OC (odd-cycle-closed theta body) and rho_clq equal theta on C7^n n>=2 and rho_OC(C7)=3<Theta_lo -> not valid UB at n=1; pointwise min/hybrid dead; VSC remains finite-level prior art; (6) product bounds/closure theorems are NOT a Theta improvement. No complete proof.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/PHASE1_RESULTS.md
  - runs/phase1/pod_s_spectral/BLOCKER.md
  - runs/phase1/pod_s_spectral/LEDGER.md
  - runs/phase1/pod_v_verify/c7-v-w2/submission.json
  - runs/phase1/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w2 audited H2 proof line-by-line and exhaustive checks; independently verified exact rational rho_2 certs (C5=2,C7=3,C5^2=5) with Fraction LDL; exact alpha(C5xC7)=7 MILP; lead's K1,5 violation solver artifact shown
  - w1 independently verified H2 algebra; exact alpha(C5)=2 theta=5 squeeze rho_2(C5^2)=5; supermultiplicativity proof; product ratios <=1.00000004 small pairs
  - w4 structural rational checks: local redundancy theta<10/3; rho_OC/rho_clq/powers equal theta; VSC recomputation matches record
- **Proof gaps:**
  - H3 constant C unproved; F_2(C7)<theta not proved (values theta-tight empirically); rho_2(C7^2) certified interval still above 10; no strict closure
- **Notes:**
  - Late overclaims in Pod S root docs flagged by w2: README says unqualified 'F_2 theta-tight'; POD_REPORT/LEDGER say 'not a spectral point' (not proved); BLOCKER 'equivalent to d(G)=theta/rho_2 bounded' is only sufficient via R<=d(G)d(H); w4 'Bucket-27 kills rho_2 theta-tight independently of H2/H3' scope overreach (prior theorem for weaker Terwilliger theta_3, not rho_2). Corrected wording adopted here; no Theta bound claimed.

### P1-RESULT-L — Pod L phase1: weighted-theta ceiling, perfect-conflict no-go, m=1 classification, m=2/3 screens, quotient reduction; L* OPEN

- **Pod/source:** L (phase1)  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID_FRAGMENT / PROVED_FRAGMENT (WEIGHTED-THETA CEILING, PERFECT NO-GO, M=1 CLASSIFICATION, EXACT CATALOGUES, CONDITIONAL QUOTIENT REDUCTION); L* OPEN; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod L phase1 results: (1) universal weighted-theta compression ceiling theta_w(G_A)<=theta(C7)^m for every realized block system; R_m(A)<=theta; (2) perfect-conflict no-go: no block system with perfect conflict graph G_A (including s<=4) is theta-tight; (3) exact m=1 classification: theta_w=theta only for all-7-singletons system (analytic + computer-assisted; 1317 families/72 types/68 perfect); (4) m=2 catalog: 83,181 maximal codes, 980 maximum 10-codes, 3 orbits; theta_w screens numeric conditional (separated-pair merges theta_w~theta^2; includes 10-code merges lower); (5) m=3: eight 49-vertex quotient graphs Q_H with theta(Q_H)=theta^3/7~5.2167547527 and alpha(Q_H)=4; one quotient independently verified (diff 4e-11); conditional reduction Theta(Q_H)=theta(Q_H) => Theta(C7)=theta (capacity open); (6) w2 systematic box-avoiding linear codes (4,6,10) and (5,7,12) exhaustively verified (728 and 2186 nonzero u, 0 bad), rates 3.214096 and 3.111529 = known D values; prior-art; row-type set-cover reduction invalid and retracted; D7(5) open {12,13}; no density >2.5; (7) w3 flat representation G1=I+u1 A(C7) etc, defect identity tautological at block level, refuted proposed no-go classes; no unconditional all-m impossibility expected (universal singleton block system has theta_w=theta^m, R_m=Theta); L* remains OPEN with no theta-tight block system. theta_w-tight != capacity-tight.
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md
  - runs/phase1/pod_l_lower/BLOCKER.md
  - runs/phase1/pod_v_verify/c7-v-w4/submission.json
  - runs/phase1/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w4 verified w3 flat rep G1 rank5 eigs, c.u=theta^-1/2 err 2.2e-16; w5 Q_H |S|=26 alpha=4 theta=5.21675475278=theta^3/7 diff 4e-11; w2 systematic witnesses exact (w1 independently checked 728 and 2186 vectors)
  - m=2 980 max 10-codes and histogram 83181 independently checked (w4, phase0 w4)
  - w1 reproduced exact KKT and theta_w relations; no R_m=theta construction
- **Proof gaps:**
  - No theta-tight block system; no all-m impossibility; quotient capacity Theta(Q_H) open; systematic code density not improved

### P1-RESULT-E — Pod E phase1: TRMI(1/8) and EOH(9/20,1/2) still conditional/open; only EOH local-KKT fails; U3 retracted; EOH enlargements refuted

- **Pod/source:** E (phase1)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CONDITIONAL / OPEN (NO ALL-N PROOF; FINITE/EXACT CALIBRATION AND CORRECTIONS ONLY; EOH REFUTED LOCALLY/OUTSIDE WINDOW, TRMI SURVIVES LOCAL KKT); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod E phase1 results: (1) no all-n proof of TRMI(1/8) or EOH(9/20,1/2); no global counterexample inside stated windows at n=3/4; (2) correction to Phase-0 synthesis: at exact strict-local KKT points S62/S65 (n=3,s=3/5), EOH fails (ratios .340542,.358362<.45) but TRMI(1/8) HOLDS (ratios .127298,.137190>.125), TRMI(1/7) fails; other local scans n=3 s=.56/.58/.60 find no TRMI violation; TRMI may be KKT/SOSC-accessible, EOH needs global minimality; (3) w3 draft non-crystallinity Lemma U3 had a sign error (alpha_n>m1^{-n} => 1/alpha_n<m1^n, not m1^n<1/alpha_n); retracted in final Pod E docs; non-crystallinity on (u1,1) remains OPEN; (4) EOH is refuted as KKT/local inequality and for every interval enlargement containing s>=0.70 by certified-global n=2 crystal points (exact ratio .301900 at s=.70); stated window [0.56,0.60] internal to liquid phase; n=2 S20 branch crosses 0.45 near .612057, TRMI(1/8) S16 crossing ~.6595; (5) sharp constants/values: n=1 exact global min ratios TRMI .3093796 (s=u1), EOH .6800359 (s=.56); n=2 KKT .1636008/.4688713; n=3 p* .1452883/.4521595; margins +.02029/+0.002159; improved conditional bounds (correct arithmetic, hypotheses unproved): TRMI(1/8)->Theta<=3.3093664483, TRMI(1/7)->3.3078383416, EOH->3.3165633946 (w4/w3); (6) new proved all-n facts: exact cap-defect KL identity, Delta>=Renyi>=Lambda/n (too weak), product stability of EOH, DNN floor vartheta^{-n} for all n/s>=u1, gap 2.579%/3.705% at s=3/5, no n=2/n=3 global certificate; (7) weighted-C5 track correctly remains NOT A PROOF ROUTE (compliance confirmed). No complete proof.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md
  - runs/phase1/pod_e_entropy/BLOCKER.md
  - runs/phase1/pod_e_entropy/LEDGER.md
  - runs/phase1/pod_v_verify/c7-v-w4/submission.json
  - runs/phase1/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w4 recomputed exact ratios n1 .310747/.689267, n2 .163601/.468871, n3 p* .145288/.452159 from exact rational weights; S62/S65 ratios .127298/.137190 >.125 and EOH .340542/.358362<.45
  - w1 exact KKT re-solve p* m=2218112/77998197 margins TRMI +0.0227323, EOH +0.00077747; phase1 w2 n=3 rational points s=14/25,29/50 exact KKT margins positive; w4 n2 branch/crystal exact KKT
  - w4 caught U3 sign error; Pod E final docs retracted U3 and corrected S62/S65; w5 PTC harness 15/15 PASS; conditional bounds TRMI/EOH recomputed independently by w4 and w3
- **Proof gaps:**
  - All-n global-minimizer TRMI/EOH inequalities unproved; p* global optimality open; U3 retracted so non-crystallinity open; no global counterexample in window

### P1-RESULT-A — Pod A phase1: Theta_box PRIOR_ART Stage-27; clique covers 14/49 exact; r_+(C7^4)<=146 root 3.482>theta; G_p no sub-theta value; Stage27 rank-24 floor refuted

- **Pod/source:** A (phase1)  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART + PROVED_FRAGMENT (EXACT CLIQUE COVERS, R_+ C7^4<=146 FINITE ONLY, RANK-16 REFUTATION OF STAGE27 FLOOR); G_P REMAINS CONDITIONAL/OPEN WITH NO SUB-THETA VALUE; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Pod A phase1 results: (1) Theta_box closure + block-simplex lift are prior Stage-27/Stage-18 art (spectrum_proposals.md lines ~266,270-272,278,291-292,309,335-348; Stage18 dossier); treated as PRIOR_ART restatement; finite rank-10 witness same as Stage-18/Stage-18UB; (2) exact clique covers: bar chi(C7^2)=14 (LP 12.25/MILP 14), bar chi(C7^3)=49 (slice bound + explicit 49-box cover verified 343/343, boxes cliques); heuristic 59-cover valid nonoptimal; (3) block-simplex lift: explicit integer strict-Gram V in Z^{2401x146}, verified full Gram rank 146, diag positive, 5,570,320 nonedge pairs strictly negative => r_+(C7^4)<=146, Phi_box(C7^4)<=147, fourth root 147^{1/4}=3.482005>theta (NOT a beat); target r_+(C7^4)<=120 impossible within this lift (m>=ceil((7/2)^3)=43 => rank=3m-1>=128); truncation k<=115 loses strict negativity, k=120 optimization fails (max nonedge positive, crash); clique-cover lift rate in [3.5,~3.659]>theta structurally; (4) G_p: laws valid; d=2 clique representation N_7 (N^2=2N, rank7, singular values all 2) gives G_p(C7)<=3.5*2^p (3.512151 at p=.005, 3.548858 .02, 3.751207 .1, 4.020444 .2, 4.949747 .5, exact 7 p>=1), all >theta; p->0 limit 3.5; no sub-theta block matrix found across block-circulant d<=7, d2/d3 Monte Carlo, DE, PSD weighted cliques, seeded basins; lower rigorous only corridor 3.25884 / alpha-based; G_p>=H_f=3.5 open; (5) NEW prior-art correction: Stage27 Thm 3.2(1) rank-24 floor for every D7xD7-invariant PSD matrix on C7^2 is REFUTED: w2 symmetric floor n=2=16, w5 explicit 49x49 Gram D7 wr S2 (hence D7xD7)-invariant rank16, max nonedge -0.029607, lambda_min -6.1e-15; 24 is only rank of canonical M2; (6) G_p>=n^p for p<1 episode: w4 draft counterexample (U=stacked unitaries M=UU* giving n^{p/2}) arithmetically wrong (singular values n multiplicity d -> n^p); Pod A final docs corrected to open/unrefuted; valid lower bounds are C5 sqrt5, C5^2 5, C7 corridor 3.25884 (n^p neither proved nor refuted; do not cite as lower bound); (7) Pod A root docs complete at 13:42 (PHASE1_RESULTS/PHASE1_LEDGER/PHASE1_BLOCKER/ROSTER); phase-0 errata wording (hom law direction, integer shorthand, etc.) mostly carried, see w5 audit.
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/PHASE1_RESULTS.md
  - runs/phase1/pod_a_algebraic/PHASE1_LEDGER.md
  - runs/phase1/pod_a_algebraic/PHASE1_BLOCKER.md
  - runs/phase1/pod_v_verify/c7-v-w5/submission.json
  - runs/phase1/pod_v_verify/c7-v-w1/submission.json
- **Exact checks / receipts:**
  - w5 independently verified w1 rank-146 Gram (all 5,570,320 nonedges negative, rank 146), 49-box C7^3 cover (343/343), G_p clique matrix N^2=2N rank7 sigma=2, clique covers 14/49 by HiGHS/MILP; refuted Stage27 rank-24 floor with rank16 invariant Gram (R=15 infeasible delta -0.02644, R=16 feasible +0.029607), independently re-solved type MILP
  - w1 verified clique cover 14/49, clique d=2 witness exact, C7^4 rank146 not re-verified; corrected G_p n^p statement; all phase1 exact claims audited no other false exact claim
  - Theta_box prior-art exact lines cited in w5 submission/prior_art_phase1.txt; root STATUS acknowledges
- **Proof gaps:**
  - No G_p(C7)<theta explicit block matrix or dual lower bound >=theta; Theta_box power law r_+(C7^{2k})<=11^k-1 unproved; r_+(C7^4)<=120 not reached and lift structurally cannot; Stage27 rank-24 floor refuted but symmetric Gram rank16 >>theta; no complete proof

### P1-W1-REPRO — w1 phase1 exact reproduction/extension: floor(theta^d) d<=20, exact KKT margins, 16/16 D4 certs, dominance witnesses, pod claims audited

- **Pod/source:** V (w1 exact reproduction harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT EXACT REPRODUCTIONS/AUDIT; NO NEW SOLUTION CLAIM)  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase1 extended shannon_calib (exact rational interval ln/entropy, simplex KKT, Schatten-p charpoly/Sturm brackets, PSD sign-rank verifier, tensor dominance audit, overclaim cases) and independently reproduced critical exact facts: cubic/bracket, floor(theta^d) d=1..20 [3,11,36,121,401,1333,4424,14677,48696,161557,535995,1778254,5899655,19573094,64937012,215439395,714756218,2371323266,7867261438,26100955285], non-Perron; MS-QUAD-47 exact refutation; Pod E m1(3/5)=31/101, p* exact KKT with off-support slack 1833619/1949954925, certified TRMI +0.0227323 and EOH +0.00077747 margins; Pod T dominance witnesses exact ((A x B x C)T=D4, maps-only rank64 at two primes) and all 16 D4 certs; Pod A rank-10 Gram exact and G_p d=2 clique witness; Pod L exact systematic codes 728/2186 vectors 0 bad. Found Pod A draft G_p>=n^p 'counterexample' arithmetically wrong; Pod A corrected final docs to open/unrefuted. Status: ALL_PHASE1_SELFTESTS_PASSED, ALL_PHASE0_CRITICAL_FACTS_INDEPENDENTLY_REPRODUCED, HASHES_AND_HYGIENE_OK, hash manifest sha256 dd11f1ef...; no complete proof found in audited materials.
- **Evidence files:**
  - runs/phase1/pod_v_verify/c7-v-w1/submission.json
  - runs/phase1/pod_v_verify/c7-v-w1/README.md
  - runs/phase1/pod_v_verify/c7-v-w1/outputs/selftest_phase1.txt
  - runs/phase1/pod_v_verify/c7-v-w1/outputs/phase1_claim_audit.json
- **Exact checks / receipts:**
  - selftest_phase1 ALL_PASS; hashes manifest dd11f1ef7f28485488bcc2e7ef36b49ac9d91ceb10a2415fb620e397b17a7d05
  - 16/16 D4 certs exact; maps-only Jacobian rank64; p* exact KKT margins; floor(theta^d) d<=20

### P1-CORR-REGISTER — Phase-1 adversarial corrections register (recorded so false claims cannot propagate)

- **Pod/source:** V (phase1 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (ERRONEOUS SUBCLAIMS/ERRATA RECORDED AND CORRECTED; DOES NOT AFFECT CORRIDOR/NO-SOLUTION STATUS)  |  **Auditor:** lead
- **Claim:** Corrections established in Phase 1: (a) Phase-0 synthesis/POD_REPORT statement 'both TRMI and EOH fail at S62/S65' is wrong: TRMI(1/8) HOLDS at S62/S65 (.127298/.137190>.125) and arguably all scanned local KKT n=3 points; only EOH fails (.340542/.358362<.45); both points non-global (m>.m_pstar). (b) Pod E w3 draft U3 non-crystallinity proof has a sign error (alpha_n>m1^{-n} implies 1/alpha_n<m1^n, not m1^n<1/alpha_n); U3 retracted in final Pod E docs; non-crystallinity open. (c) Pod T lead dominance_d4.py docstring 'full Jacobian rank 64 implies open dominance' is insufficient/false as a general criterion (dT columns only give codimension projection); open dominance needs MAPS-ONLY rank 64; witnesses pass maps-only rank 64 so generic Q>=4 theorem stands. (d) Pod A G_p>=n^p for p<1: draft w4 'counterexample' via stacked unitaries is wrong (singular values n mult d -> n^p); Pod A final docs corrected to open/unrefuted; n^p is neither proved nor refuted; do not use as lower bound. (e) Stage27 Thm 3.2(1) rank-24 floor for D7xD7-invariant PSD sign matrices on C7^2 REFUTED by explicit rank-16 D7 wr S2-invariant Gram (w2/w5); 24 only canonical M2 rank. (f) Theta_box closure prior art Stage-27 (not new). (g) Pod T w5 early singleton-only maximality test mistakenly printed False for 77 families; actual inclusion-maximal yes (fixed). (h) PHASE1_RESULTS Pod T 'all tested sparse candidates have exact Q>=4' must read 'all except three O34_allones numeric-only'. (i) Pod S w2 phase0 README / phase1 assignment cohom order parenthetical reversed; correct G<=_c H iff hom(Gbar->Hbar) (declared in Pod S LEDGER P17); Pod E weighted-C5 remains NOT A PROOF ROUTE; TRMI/EOH C1 unaffected. (j) Pod S root docs late overclaims: README unqualified 'F_2 theta-tight' vs POD_REPORT/PHASE1_RESULTS correctly 'strong numerical evidence'; README/POD_REPORT/LEDGER/P5 assert 'F_2 is not a spectral point / not a valid spectral point' which is NOT proved (only not shown; exact multiplicativity/additivity open; supermultiplicativity does not refute exact multiplicativity); BLOCKER 'equivalent to d(G)=theta/rho_2 bounded?' only sufficient via R<=d(G)d(H); w4 Bucket-27 fixed-level theta-tightness kill of rho_2 scope-overreaches (prior theorem for weaker Terwilliger theta_3 hierarchy, not automatically plain level-2 Lasserre rho_2; extra lift unverified).
- **Evidence files:**
  - runs/phase1/pod_v_verify/c7-v-w4/submission.json
  - runs/phase1/pod_v_verify/c7-v-w3/submission.json
  - runs/phase1/pod_v_verify/c7-v-w5/submission.json
  - runs/phase1/pod_v_verify/c7-v-w1/submission.json
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md
  - runs/phase1/pod_a_algebraic/PHASE1_RESULTS.md
- **Exact checks / receipts:**
  - w4 independent TRMI/EOH ratios at S62/S65; w5 PTC harness confirms; w1 exact KKT
  - w4 caught U3 sign error; Pod E final docs retract; w1 verified 16/16 certs and Pod A final G_p wording corrected; w5 rank16 Gram explicit

### P1-RHO2-SUPERMULTIPLICATIVITY — Lead theorem: level-2 Lasserre rho_2 is supermultiplicative under strong product

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For all finite graphs G,H: rho_2(G boxtimes H) >= rho_2(G) rho_2(H). Proof by product pseudo-distribution rho(U)=mu(pi_G U) nu(pi_H U) on G boxtimes H, Gram vectors g_{pi_G(S)} tensor h_{pi_H(S)}.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/lead/SUPERMULTIPLICATIVITY.md
  - runs/phase1/pod_s_spectral/lead/scripts/product_moments_check.py
  - runs/phase1/pod_s_spectral/lead/outputs/products_supermult.json
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/scripts/04_pushforward_product.py
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/04_pushforward_product.json
- **Laws checked:**
  - feasibility of product moments: rho(U)=0 on edge-containing U; moment matrix M^rho[S,T]=rho(S union T)=<z_S,z_T> PSD with z_S=g_{pi_G(S)} tensor h_{pi_H(S)}
  - objective sum_{(u,v)} rho({(u,v)})=rho_2(G)rho_2(H)
  - immediate consequence: a_n=rho_2(G^n)^{1/n} is nondecreasing (Fekete supermultiplicative), so F_2(G)=lim_n rho_2(G^n)^{1/n}=sup_n exists WITHOUT H3
- **Exact checks / receipts:**
  - I audited the proof line by line: zero-row extension of mu to all subsets |U|<=4; g_A units and <g_0,g_S>=mu(S); projections commute with union; if U not independent in strong product then an adjacent cell pair forces an edge in pi_G(U) or pi_H(U) => rho(U)=0; identity <z_S,z_T>=mu(pi_G(S) union pi_G(T))nu(pi_H(S) union pi_H(T))=rho(S union T) holds also when a projection contains an edge (both sides 0). Proof is valid.
  - numerical checks: lead products_supermult (P3xP4, P4xP4, C5xP3, C5xC5 product moment objective matches rho_A rho_B to ~1e-8; min_eig >= -2.1e-8); w1 04 product supermult C5xC5 objective 4=2*2 feasible, C5xE2 4=2*2 feasible
  - exact strictness at C5: rho_2(C5)=2 exact (w5 rational dual), alpha(C5^2)=5, theta(C5^2)=5 => rho_2(C5^2)=5 > 4=rho_2(C5)^2; ratio =5/4=1.25 exact
- **Proof gaps:**
  - Supermultiplicativity is the WRONG direction for an upper-bound handle: it makes F_2=sup_n rho_2(G^n)^{1/n} exist and F_2>=Theta, but gives no finite-level control F_2<=rho_2(G). H3 (opposite inequality rho_2(G boxtimes H)<=C rho_2(G)rho_2(H)) remains open; C5^2 forces C>=5/4.
- **Prior-art note:**
  - alpha is supermultiplicative; Lasserre/theta hierarchies are known to be supermultiplicative at fixed level (product of pseudo-distributions); this is a clean self-contained proof for level 2.
- **Notes:**
  - New clean theorem (valid). It does NOT yield Theta(C7)<theta.

### P1-RHO2-EXACT-CERTIFICATES — w5 exact rational certificates: rho_2(C5)=2, rho_2(C7)=3, rho_2(C5^2)=5, K_n=1, Kbar_n=n

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Exact rational primal rank-one moments + exact rational dual PSD matrices certify rho_2(C5)=2, rho_2(C7)=3; level nesting rho_2<=rho_1=theta with alpha=theta=5 certifies rho_2(C5^2)=5; K_n and Kbar_n exact for all n.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w5_certification/outputs/exact_certificates.json
  - runs/phase1/pod_s_spectral/w5_certification/scripts/rho2_eval.py
  - runs/phase1/pod_s_spectral/w5_certification/outputs/rho2_values.json
  - runs/phase1/pod_s_spectral/w5_certification/outputs/rho2_values_big.json
- **Laws checked:**
  - L0/L1: rho_2 is the level-2 Lasserre upper bound; rho_2>=alpha always; dual Y>=0 with <Y,A_U>=-c_U and Y00=t certifies optimum <=t
  - level nesting rho_2(G)<=rho_1(G)=theta(G) (restrict moment matrix to |S|<=1 rows)
- **Exact checks / receipts:**
  - my independent exact verification (scripts/22_verify_exact_rho2_certs.py, outputs/22_verify_exact_rho2_certs.txt): C5 Y 11x11 symmetric, PSD by exact rational LDL, all 10 dual constraints exact, Y00=2, primal objective 2 => rho_2(C5)=2 EXACT; C7 Y 22x22 symmetric, PSD exact, all 28 dual constraints exact, Y00=3, primal objective 3 => rho_2(C7)=3 EXACT
  - C5^2: alpha=5 exact (my 00), theta(C5^2)=5 exact, rho_2<=rho_1=theta and rho_2>=alpha => rho_2(C5^2)=5 EXACT (independently also SCS 4.9999999/5.0000001)
  - K_n=1, Kbar_n=n exact proofs in w5 json; G27 SCS rho_2=6.000000000003 = alpha(G27)=6 (numeric; no exact dual stored)
- **Proof gaps:**
  - C7^2 value not certified; G27 only numeric; no all-n value.
- **Prior-art note:**
  - Lasserre level-2 exactness on C5,C7,C5^2 is consistent with small-alpha exactness; K_n/Kbar_n textbook; certificates are new exact artifacts.
- **Notes:**
  - Strongest exact content of phase 1; independently reproduced.

### P1-RHO2-CALIBRATION-BASICS — Dense rho_2 calibration: all graphs n<=6, named graphs to 15 vertices, G27, plain/signed/pos variants

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** rho_2 equals alpha on all 208 unlabeled graphs with n<=6 and on all named small graphs tested (Petersen, Groetzsch, Paley13, C9bar, etc.); plain, signed and positivity variants coincide; rho_2(G27)=6.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/lead/outputs/lead_rho2_basics.json
  - runs/phase1/pod_s_spectral/lead/outputs/h2_n6_rho.json
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/01_verify_rho2.json
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/02_exhaustive_n6.json
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/03_structured_h2.json
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/outputs/01_rho2_calibration.json
  - runs/phase1/pod_s_spectral/w5_certification/outputs/rho2_values.json
  - runs/phase1/pod_s_spectral/w5_certification/outputs/rho2_values_big.json
- **Laws checked:**
  - rho_2>=alpha; rho_2<=theta; variant comparison plain/signed/pos; solver agreement CLARABEL/SCS
- **Exact checks / receipts:**
  - my independent 20_lasserre2_indep.py reproduces lead's 13-graph table within 1.1e-9 (outputs/20_lasserre2_basics.txt, 21_verify_pod_s_phase1.txt check 1); w1 20-graph table passes known alpha (max error 5.96e-5, from SCS tolerance; CLARABEL ~1e-8)
  - lead h2_n6_rho: 208 graphs, max|rho2-alpha|<=1.33e-7 (CLARABEL); w1 n6: max_abs_rho2_minus_alpha=1.33e-7, CLARABEL vs SCS diff<=1.02e-4; rho_2(G27) SCS=6.000000000003=alpha(G27) (w5 big) ; rho_2(C5xC7) SCS=6.99999727~7 (w2)
  - w3 01: plain=signed=pos values coincide on K1..K3,Kbar2,Kbar3,P2..P7,C4,C5,C6,C7,C7bar (16 graphs), all =alpha within solver tolerance
- **Proof gaps:**
  - Numerical SDP values (solver tolerance); exact only for C5,C7,C5^2,K_n,Kbar_n. rho_2=alpha observed on small graphs is empirical; not a general theorem.
- **Prior-art note:**
  - Level-2 Lasserre is known to be exact on many small/perfect-like graphs; consistent with Bucket-27 finite-level values for C7^n (n=1..3).
- **Notes:**
  - Useful calibration; does not by itself give any sub-theta all-n bound.

### P1-RHO2-C5SQ-C5XC7-TARGETS — w2 symmetry-reduced targets: rho_2(C5^2)=5, rho_2(C5 boxtimes C7)=7 (numeric), alpha(C5xC7)=7 exact

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Symmetry-reduced (Aut-invariant) SDP on C5^2 and C5x C7; alpha by HiGHS; theta SDP; sandwich for C5^2 pins rho_2=5.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/outputs/02_targets_c5sq_c5xc7.json
  - runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/scripts/02_targets_c5sq_c5xc7.py
  - runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/scripts/rho2_lib.py
- **Laws checked:**
  - invariant optimizer exists for convex SDP with finite symmetry group (averaging); symmetry reduction exact if group action preserves constraints
  - C5^2: alpha=5=MILP, theta=5, rho_2 SCS 4.9999999159 -> rho_2(C5^2)=5 exact via alpha<=rho2<=theta
  - C5xC7: alpha MILP 7 optimal, theta 7.418529, rho_2 SCS 6.99999727 -> numeric rho_2~7 (not exact; 7<=rho2<=7.4185)
- **Exact checks / receipts:**
  - alpha(C5xC7)=7 re-verified? HiGHS reports optimal value 7 with witness of size 7; independent alpha(C5xC7) not recomputed here (witness size 7 matches alpha>=7; upper bound 7 via HiGHS dual). C5^2 alpha=5 independently verified (my 00: alpha_sq=5)
  - my independent SCS rho_2(C5^2)=4.9999125 (below alpha => solver noise) and level1=5.000000001 => exact sandwich rho_2(C5^2)=5 confirmed
  - w2 01_verify_small reproduces generic SDP values on 20 graphs (C5=2, C7=3, C4=2, C6=3, P3=2, K_n=1, Kbar_n=n, ...)
- **Proof gaps:**
  - C5xC7 rho_2 numeric only (SCS 6.99999727; not certified =7). No C7^2 value: w2/w3 attempts were still running/killed at snapshot.
- **Prior-art note:**
  - C5^2 exact value consistent with Lasserre level-1=theta=5=alpha; C5xC7 alpha standard.
- **Notes:**
  - C5^2 exact ratio rho_2(C5^2)/(rho_2(C5))^2 = 5/4 is the binding H3 constant lower bound.

### P1-H2-COHOM-MONOTONICITY — H2 (cohomomorphism monotonicity of rho_2): exhaustive n<=6 + structured tests + pushforward construction

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** rho_2 is cohomomorphism-monotone: hom(Gbar->Hbar) => rho_2(G)<=rho_2(H). Lead/w1 exhaustively test all unlabeled graphs n<=6; w1 proposes pushforward proof nu(U)=mu(prod_{h in U} sum_{g in phi^{-1}(h)} x_g) with clique fibers, numerically verified on C5->C7 and C7bar->C5.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/lead/outputs/h2_n6.json
  - runs/phase1/pod_s_spectral/lead/outputs/h2_n6.log
  - runs/phase1/pod_s_spectral/lead/scripts/h2_n6.py
  - runs/phase1/pod_s_spectral/lead/scripts/h2_small.py
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/02_exhaustive_n6.json
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/scripts/04_pushforward_product.py
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/04_pushforward_product.json
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/03_structured_h2.json
- **Laws checked:**
  - L2 cohom order: G<=_c H iff hom(Gbar->Hbar); H2 is rho_2 monotone in this order
  - pushforward proof audit: fibers of a cohomomorphism are cliques in G (two distinct vertices in one fiber cannot be nonadjacent); for independent U in H, expansion product over fibers; for edge h~h' in H, mu(S_h S_h')=0 because any g in fib(h),g' in fib(h') are adjacent or equal in G (contrapositive of cohomomorphism); moment matrix PSD from mu(P^2)>=0 for degree<=2 polynomials P in the S_h; objective sum_h nu({h})=sum_g mu_g; hence rho_2(G)<=rho_2(H)
- **Exact checks / receipts:**
  - lead h2_n6: 13556 cohom pairs, 1 reported 'violation' G=E5 -> H=(6,5)=K1,5: rho_2(E5)=5.000000007, rho_2(K1,5)=4.999949014. AUDIT: K1,5 has independent set {1,2,3,4,5} of size 5 => alpha=5 => rho_2(K1,5)>=5 mathematically; reported value below alpha is solver error (CLARABEL 'optimal_inaccurate'). My independent CLARABEL rho_2(K1,5)=5.000000020. So NO genuine H2 violation; witness phi=[1,2,3,4,5] is valid (maps E5 to 5 distinct nonadjacent leaves).
  - w1 exhaustive n6: 208 graphs, 28594 cohom pairs, H2_violations=[], H2_holds=True, tolerance 1e-4, min margin -1.6e-7; max_abs_rho2-alpha=1.33e-7; max CLARABEL-SCS diff=1.02e-4
  - w1 structured H2: 11 graphs up to 15 vertices, 58 pairs, no violations; surjective-hom pairs 7, no violations (C5<->C5bar, C7->C5 etc.)
  - w1 pushforward numeric: C5->C7 injective cohom (phi=[0,0,2,2,4]? fibers are cliques, cohom valid), rho/objectives 2=2 feasible PSD; C7bar->C5 non-injective, objectives 2=2 feasible PSD
- **Proof gaps:**
  - Full proof is in w1 submission.md §3 (pushforward of degree-4 pseudo-distribution along a cohomomorphism; fibers cliques; F_h^2=F_h; F_h F_h'=0 on H-edges; moment matrix B M B^T PSD; objective preserved). My independent check of the algebra (fibers cliques; S_h S_h'=0 when h~h' by contrapositive of cohomomorphism; N PSD from mu(P^2)>=0 for degree<=2 polynomials; objective sum_h nu_h=sum_g mu_g) confirms it is valid for all finite graphs.
  - Exhaustive n<=6 test is not a proof; all 208 graphs have rho_2=alpha (numerically), so the test is effectively alpha-monotonicity. Lead's n<=6 code tested only injective maps (13556 pairs); w1's non-injective-inclusive run has 28594 pairs and 0 violations.
- **Prior-art note:**
  - Lasserre bounds are generally not automatically cohom-monotone; if the pushforward proof is completed this is a new structural theorem.
- **Notes:**
  - Sole 'violation' in lead run is a solver accuracy artifact (rho_2<alpha); w1's independent run has 0. H2 not refuted; likely provable by pushforward.

### P1-H3-CONSTANT-SUBMULT — H3 constant-C strong-product submultiplicativity of rho_2: empirical ratios and exact lower bounds on C

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** rho_2(G boxtimes H) <= C rho_2(G) rho_2(H) for a universal constant C. Small-product ratios are ~1; C5^2 forces C>=5/4; C5xC7 >=7/6; C7^2 >=10/9. H3 is NOT proved.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/lead/outputs/h3_small.json
  - runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/outputs/01_verify_small.json
  - runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/outputs/02_targets_c5sq_c5xc7.json
  - runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/scripts/fourier_block.py
- **Laws checked:**
  - L3 submultiplicativity up to constant C; supermultiplicativity gives ratio >=1; H3 gives ratio <=C
- **Exact checks / receipts:**
  - lead h3_small: 115 pairs among graphs n<=4, max ratio 1.000000041 (all <=1+1e-5)
  - exact lower bounds: C >= rho_2(C5^2)/rho_2(C5)^2 =5/4=1.25 (exact: rho_2(C5)=2, rho_2(C5^2)=5=alpha=theta); C>=alpha(C5xC7)/(rho_2(C5)rho_2(C7))=7/6=1.1667 (alpha(C5xC7)=7 exact MILP; rho_2(C5)=2,rho_2(C7)=3 exact); C>=alpha(C7^2)/(rho_2(C7)^2)=10/9
  - w2 C5xC7 numeric ratio rho_2(C5xC7)/(2*3)=6.99999727/6=1.1666662 <=5/4; C5xC5 exact ratio 5/4 saturates C>=5/4
  - no C7^2 value available at snapshot (w2 02b and w3 c7sq SDP runs not finished/killed)
- **Proof gaps:**
  - H3 is OPEN: no proof of any finite universal C. It is logically compatible with supermultiplicativity (1<=ratio<=C).
  - Even a proof of H3 with any finite C would not give a strict bound: with supermultiplicativity F_2 exists, and H3 only makes F_2<=? multiplicative; finite-level rho_2(C7)=3<theta does NOT imply F_2<theta because F_2=sup_n rho_2(C7^n)^{1/n} can rise to theta.
- **Prior-art note:**
  - Phase 0 H3 open; C>=5/4 from C5^2 recorded there and re-derived exactly.
- **Notes:**
  - C=1 is FALSE (C5^2 ratio 5/4). H3 remains the main unproved law of the phase-0 closure theorem (though F_2 existence no longer needs it thanks to supermultiplicativity).
  - w2 ratio facts: R(G,H)>=1 always; R<=d(G)d(H) with d=theta/rho_2; d(C5)=1.118, d(C7)=1.106, d(G27)=1.5, Paley(17) d=1.374, Paley(29) d=1.345, Mycielski complements M_k d=1.118->1.1999->1.2647->1.3194; no witness of unbounded R; R(C7,C7) in [10.00628/9,10.01476/9]=[1.11181,1.11275] using the w3/Stage41 bracket; observed sup R remains 5/4 at (C5,C5).

### P1-F2-CLOSURE-STATUS — F_2(G)=lim_n rho_2(G^n)^{1/n}: well-defined via supermultiplicativity; no strict bound below theta; theta-tight prior-art claim

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** With supermultiplicativity F_2(G)=sup_n rho_2(G^n)^{1/n} exists and F_2(G)>=Theta(G); F_2 is a valid all-n upper-bound functional (not necessarily a spectral point). Strict F_2(C7)<theta would require rho_2(C7^n) <= (c theta)^n for infinitely many n with c<1. w4 argues prior Bucket-27 fixed-level theta-tightness gives F_2(C7)=theta.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/lead/SUPERMULTIPLICATIVITY.md
  - runs/phase1/pod_s_spectral/w4_alternative_closure/README.md
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/closure_ledger.json
- **Laws checked:**
  - L1 F_2>=Theta (rho_2>=alpha, lim alpha^{1/n}=Theta); existence by supermultiplicative Fekete
  - relative-gap criterion: F_liminf(C7)=theta*liminf r_n^{1/n}, r_n=rho_2(C7^n)/theta^n; strict iff exponential absolute deficit infinitely often
  - spectral point? F_2 is cohom-monotone (if H2) and normalized; multiplicity/submultiplicativity not established (H3 open); supermultiplicative is opposite direction
  - theta-tight claim: rho_2(C7^n)/theta^n -> 1 would give F_2(C7)=theta
- **Exact checks / receipts:**
  - rho_2(C7)=3 exact (w5 rational dual; my independent verification); rho_2(C7^2)=10.0170797579 numeric (w3 SCS optimal_inaccurate; alpha=10, theta^2=11.0069; root 3.1650); recorded level-2+ C7^4 lower bound 114.630277 root 3.272087<theta; no finite-level exponential deficit established
  - F_2(C7) = sup_n rho_2(C7^n)^{1/n} >= max(3, sqrt(10)=3.1623, (114.6303)^{1/4}=3.2721, Theta=3.25884) and <=theta
  - w4 Theorem 1/Theorem 3 proofs audited valid; w4 cites prior Bucket-27 for fixed-level ratio->1. CAVEAT: Bucket-44/dual-frontier A2(c) record the coupled S3 theta_3 ratio->1 as UNDECIDED (root limit theta proved via a constant-beta lift for theta_3); no analogous lift/proof for rho_2 is supplied in Pod S phase-1 files. SCOPE CAVEAT (w3 submission §3 + my audit): Bucket-27 conditioning is stated for the WEAKER fixed-level Terwilliger/k-point hierarchy theta_k (theta_3(C7^2)=10.259283>rho_2(C7^2)~10.01) and does NOT automatically lower-bound the STRONGER level-2 Lasserre rho_2; an extra conditioning lift (e.g. rho_2(G)>=theta(G-N[v])) is unverified. Hence w4 RHO_2-KILLED-theta-tight is an UNSUPPORTED scope extension; F_2(C7)=theta is a plausible prior-art expectation, NOT proved.
- **Proof gaps:**
  - No all-n proof that F_2(C7)<theta; no all-n proof that F_2(C7)=theta (prior-art citation only). Even proving F_2(C7)=Theta would not bound Theta below theta.
  - No finite-level (n<=4) values for rho_2(C7^n) beyond recorded lower bounds; C7^2 SDP attempted by w2/w3 did not finish at snapshot.
- **Prior-art note:**
  - Phase 0 w2 closure theorem; w4 Theorem 1-4; Bucket 27 (recorded fixed-level Terwilliger/Lasserre theta-tightness); Bucket 44 / dual-frontier A2(c) (ratio undecided for coupled S3 theta_3; root limit theta proved via beta lift).
- **Notes:**
  - As a strict upper-bound route F_2 is not proved and is expected/argued theta-tight; no complete proof of Theta<theta.

### P1-FIXED-LEVEL-CLOSURE-THEORY — w4 closure theory: F_liminf validity, relative-gap criterion, local redundancy theorem, finite pointwise-min theorem

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** PROVED_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** (T1) F_liminf(G)=liminf rho(G^n)^{1/n}>=Theta for any rho>=alpha, no H2/H3 needed. (T3) relative-gap criterion for rho<=theta. (T4) finite pointwise min of theta-tight closures is theta-tight. (T5) local redundancy theorem: for C7^n n>=2, any permutation-invariant convex relaxation STAB<=R<=TH with value<=theta^n has uniform optimizer of density <=(theta/7)^2<1/3, so all odd-cycle and clique inequalities are redundant on powers.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w4_alternative_closure/README.md
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/01_structural_certificates.json
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/closure_ledger.json
- **Laws checked:**
  - T1 proof: rho(G^n)^{1/n}>=alpha(G^n)^{1/n}->Theta by Fekete
  - T3 proof: rho(C7^n)^{1/n}=theta r_n^{1/n}; liminf<theta iff r_n<=(1-eps)^n infinitely often
  - T4 proof: finite intersection of eventual lower bounds
  - T5 proof: averaging optimizer over Aut => uniform optimizer; density c<= (theta/7)^n <= (theta/7)^2 < (10/21)^2=100/441<1/3 (theta<10/3 via cubic p(3)=-8,p(10/3)=13/27,p'>0); odd cycle L: Lc<=L/3<=(L-1)/2; clique |K|<=2^n: |K|c<=(2theta/7)^n<1
- **Exact checks / receipts:**
  - theta<10/3 certified rationally (p(3)=-8, p(10/3)=13/27, p'>0 on [3,10/3])
  - my exact checks (21_verify): (theta/7)^2<1/3 (0.22463), theta/7>1/3 (0.47395); 2theta/7<1 (0.94790); C5 (sqrt5/5)^2=1/5<1/3, sqrt5/5>1/3, 2sqrt5/5<1; 5*Theta_lo^2=53.1002>49
  - w4 VSC recompute (03): C5^1=2.00000008, C7^1=3.00000001, C5^2=5.00000000, C7^2=10.93672207 matching recorded 2,3,5,10.936722072597528
- **Proof gaps:**
  - T5 as stated assumes R(C7^n)<=theta^n and permutation invariance; valid. Fixed-level theta-tightness (used in RHO_2/RHO_MIN entries) is prior-art citation, not reproved here.
- **Prior-art note:**
  - w4 Theorems 1,3,4,5 are elementary/valid; T5 extends odd-cycle/clique redundancy beyond theta to any invariant relaxation; consistent with prior Bucket-27 fixed-level kill.
- **Notes:**
  - Important structural clarification: pointwise min of theta-tight closures is dead; local cuts cannot bite on powers n>=2.

### P1-RHO-OC-ODD-CYCLE-THETA — w4 new candidate: odd-cycle-closed theta body rho_OC(G)=max{sum x: x in TH(G), x(C)<=(|C|-1)/2 all odd cycles C}

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** rho_OC(C5)=2, rho_OC(C7)=3, rho_OC(C7^n)=theta(C7)^n for all n>=2, rho_OC(C5^n)=theta(C5)^n for n>=2, rho_OC(G27)=9; closure rate liminf rho_OC(C7^n)^{1/n}=theta; G27=9>7 fails quality gate.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w4_alternative_closure/README.md
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/02_odd_cycle_theta.json
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/closure_ledger.json
- **Laws checked:**
  - L1 normalization alpha<=rho_OC<=theta (STAB subset by odd-cycle inequality; inequality valid on stable sets)
  - L3-validity as Theta bound: rho_OC(C7)=3 < Theta_lo=3.25884 => rho_OC is NOT a theta/Theta upper bound (fails L3 somewhere necessarily); closure liminf =theta not <theta
  - uniform theta point feasibility: n>=2 density (theta/7)^n<1/3; G27 density 1/3, omega=3
- **Exact checks / receipts:**
  - exact inequalities verified: (theta/7)^2<1/3, theta/7>1/3 (n=1 cut), 2theta/7<1; C5 analogues; G27 omega=3 density 1/3
  - rho_OC(C7^n)=theta^n for n>=2: upper since subset of TH<=theta^n; lower since uniform theta point x=(theta/7)^n 1 is in TH(C7^n) and satisfies all odd cycle constraints L( theta/7)^n <= L/3 <=(L-1)/2; sum = theta^n. Exact.
  - rho_OC(C7)=3=alpha(C7); rho_OC(C5)=2=alpha(C5); G27=9=theta(G27) (uniform density 1/3; odd cycles tight at L=3)
- **Proof gaps:**
  - Not a strict closure: exactly theta on all powers n>=2; at n=1 it is 3<Theta so not even an upper bound on Theta. Fails G27 quality (9>7).
- **Prior-art note:**
  - theta body + odd cycle inequalities; local redundancy theorem explains failure; no prior sub-theta point.
- **Notes:**
  - Clean new exact structural negative result (valid fragment: exact all-n evaluation). Candidate killed.

### P1-RHO-CLQ-CLIQUE-THETA — w4 candidate: clique-closed theta body rho_clq(G)=max{sum x: x in TH(G), x(K)<=1 all cliques K}

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** rho_clq equals theta on C5, C7, C5^2, C7^2, G27 and all powers; no improvement.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w4_alternative_closure/README.md
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/02_odd_cycle_theta.json
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/closure_ledger.json
- **Laws checked:**
  - alpha<=rho_clq<=theta; uniform theta point satisfies clique inequality because (2theta/7)^n<1 and 2sqrt5/5<1; G27 omega=3,density 1/3 equality
- **Exact checks / receipts:**
  - (2theta/7)=0.9479049<1; 2sqrt5/5=0.894427<1; G27 density 1/3, omega=3 => 3*(1/3)=1
  - theta values SDP: C5 2.23606798, C7 3.3176672, C5^2 5.0000000, C7^2 11.0069157, G27 9.0000001 (w4 02; CLARABEL/SCS)
- **Proof gaps:**
  - Equals theta on tested graphs/powers -> no strict gap; not new.
- **Prior-art note:**
  - Lovasz theta body; clique inequalities; Bucket-27.
- **Notes:**
  - Dead (trivial theta).

### P1-RHO-MIN-HYBRID — w4 candidates: pointwise-min closures RHO_MIN=min(theta,rho_clq,rho_OC,rho_2,VSC,H_f) and hybrid min(rho_OC,H_f)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Pointwise minima could combine finite-level drops of components; G27-repaired hybrid min(rho_OC,H_f) passes G27<=7.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/closure_ledger.json
  - runs/phase1/pod_s_spectral/w4_alternative_closure/README.md
- **Laws checked:**
  - min of valid upper bounds is valid (L1); min of theta-tight closures is theta-tight (Theorem 4, valid); hybrid: for n>=2 rho_OC(C7^n)=theta^n < (7/2)^n=H_f(C7^n) so hybrid=theta^n; n=1 gives min(3,7/2)=3; closure rate theta
- **Exact checks / receipts:**
  - finite_min_theorem valid: if rho_i(C7^n)^{1/n}->theta for finitely many i, then min_i rho_i(C7^n)^{1/n}->theta (eventual lower bounds intersect finitely)
  - hybrid G27=min(9,7)=7 passes <=7 quality gate but closure still theta
- **Proof gaps:**
  - No component has a proved strict closure rate below theta (VSC open; rho_2 prior theta-tight); min cannot create strictness from theta-tight components.
- **Prior-art note:**
  - Pointwise min of spectral points not multiplicative; finite-min theorem valid.
- **Notes:**
  - No new engine; G27-repaired hybrid still theta-tight.

### P1-VSC-CLOSURE-ANALYSIS — w4: variable-split closure VSC recomputed and analyzed (prior finite-level candidate)

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** VSC(C5)=2, VSC(C7)=3, VSC(C5^2)=5, VSC(C7^2)=10.9367220726; roots 3, 3.3070715, 3.3175138 rise to theta; relative gaps to theta^n shrink 46x from n=2 to n=3; F_VSC(C7) in [3.3175138407, theta]; no useful closure proof.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/03_vsc_recompute.json
  - runs/phase1/pod_s_spectral/w4_alternative_closure/scripts/03_vsc_recompute.py
  - runs/phase1/pod_s_spectral/w4_alternative_closure/outputs/01_structural_certificates.json
- **Laws checked:**
  - alpha<=VSC<=theta; VSC not submultiplicative (VSC(C5)=2<sqrt5, VSC(C5^2)=5>4); finite-level roots not Theta bounds
- **Exact checks / receipts:**
  - my 21 verification: C5^1 2.00000008, C7^1 3.00000001, C5^2 5.00000000, C7^2 10.93672207 match recorded values
  - relative gaps: n=1 0.09575, n=2 0.0063772, n=3 0.00013868; gap ratios 0.0666 (n2/n1), 0.02175 (n3/n2) => 46x shrink n2->n3
  - constant-c thresholds: c=3.30 fails n=2,3; c=sqrt(11) passes n=2 fails n=3; root_n3 passes n=2, equality at n=3
- **Proof gaps:**
  - No exponential absolute deficit; VSC(C7^n)/theta^n->1 is consistent with data and unproved; VSC(C7^3) is SCS-only from prior record.
  - No all-n bound: VSC roots are NOT Theta bounds.
- **Prior-art note:**
  - Phase-0 recorded VSC values (HANDOFF Sec.2; 2026-12-18_split-closure); w4 recomputation agrees; VSC was already closed as finite-level curiosity.
- **Notes:**
  - Confirms phase-0 closure; no new candidate.

### P1-W5-CERTIFICATION-ANCHORS — w5 certification backdrop: anchors recheck, exact certificates, dual/primal solver receipts

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Rechecks theta constants, alpha, Haemers G27, exact rho_2 certificates; primal/dual solver agreement for CLARABEL and SCS.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w5_certification/outputs/anchors_recheck.json
  - runs/phase1/pod_s_spectral/w5_certification/outputs/exact_certificates.json
  - runs/phase1/pod_s_spectral/w5_certification/outputs/rho2_values.json
  - runs/phase1/pod_s_spectral/w5_certification/outputs/rho2_values_big.json
- **Laws checked:**
  - primal/dual residuals recorded; exact rational certificates verified in Q
- **Exact checks / receipts:**
  - my 22 independent verification: C5/C7 exact rational dual PSD and constraints verified; C5^2 sandwich; K_n/Kbar_n exact proofs in w5
  - w5 rho2 dual/primal differences <= ~1e-7 CLARABEL; SCS errors up to ~1e-4 on some graphs; exact certificates independent of solver
- **Proof gaps:**
  - Numerical solver values are labelled; exact only where certified.
- **Prior-art note:**
  - Phase-0 w5 calibration suite reused.
- **Notes:**
  - Supports exact claims; no new candidate.

### P1-W5-AUDIT-RECHECKS — w5 independent rechecks: H2 violation artifact, w2 SCS under-estimates, cohom pair count discrepancy

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Independent rho2_eval recheck of the lead's single H2 'violation' (E5 -> K1,5) and reproduction of w1/w2 tables; flags numerical discrepancies.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w5_certification/outputs/h2_violation_recheck.json
  - runs/phase1/pod_s_spectral/w5_certification/outputs/reproduce_findings.json
  - runs/phase1/pod_s_spectral/w5_certification/scripts/reproduce_findings.py
- **Laws checked:**
  - rho_2>=alpha must hold; any solver value below alpha is error; exact alpha comparison
- **Exact checks / receipts:**
  - w5 h2_violation_recheck: alpha(E5)=5, alpha(K1,5)=5 exact; phi=[1,2,3,4,5] is a valid hom(E5bar->K1,5bar); independent CLARABEL recheck gives rho_2(E5)=5.0000000075 and rho_2(K1,5) (primal) ~5 (see file) -> lead's rho_H=4.999949 is solver error below alpha
  - w5 reproduce_findings: 18 w1 calibration cases reproduced (max abs diff CLARABEL 5.09e-8); w1 01 vs lead basics agree; flags w2 C5^2 rho2_SCS=4.9999999159 < alpha=5 (underestimate 8.4e-8) and w2 C5xC7 rho2_SCS=6.99999727 < alpha=7 (underestimate 2.7e-6); flags lead pair count 13556 (injective-only hom check) vs w1 28594 (non-injective allowed)
  - rho2_table_check: values within 1e-4 tolerance of alpha for K1..K5,Kbar2..Kbar5,P3..P6,C4..C7,C7bar; 0 fails
- **Proof gaps:**
  - Solver accuracy limits: SCS/CLARABEL can return values slightly below alpha (exact lower bound) — must clamp/report as numerical; exact certificates only for C5,C7,C5^2,K_n,Kbar_n.
- **Prior-art note:**
  - Independent verification consistent with my 21 checks (H2 artifact, C5^2 sandwich).
- **Notes:**
  - Confirms the H2 'violation' is an artifact and corroborates my analysis.

### P1-W1-GAP-SEARCH — w1 search for a graph with rho_2 > alpha

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** No graph with rho_2(G)>alpha(G)+1e-4 found: exhaustive n<=6 (208 graphs), structured named graphs up to 15 vertices (Petersen, Groetzsch, Paley13, C9bar...), random n=7..10 (16 graphs) and Petersen complement all have rho_2=alpha to solver accuracy.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/05_gap_search.json
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/scripts/05_gap_search.py
  - runs/phase1/pod_s_spectral/w1_h2_monotonicity/outputs/03_structured_h2.json
- **Laws checked:**
  - rho_2>=alpha; gap where H2 could be non-trivial because alpha itself is cohom-monotone
- **Exact checks / receipts:**
  - 16 random graphs n=7..10: rho_2-alpha between -3.6e-7 and +2.4e-9 (all within 1e-4 tolerance; positive entries are solver noise); Petersen complement alpha=2 rho_2=2.0000000002
  - structured extended: Groetzsch n=11 alpha=5 rho_2=4.9999999966; Paley13 alpha=3 rho_2=3.0000000131; C9bar alpha=2 rho_2=2.0000000002; etc.
- **Proof gaps:**
  - Numerical screen only; no proof that rho_2=alpha for all graphs (known false in general for Lasserre level 2 on some graphs, but not found here); C7^2 pending.
- **Prior-art note:**
  - Lasserre level 2 is often exact on small-alpha graphs; prior H22-001/W-01 note Haemers/theta tightness on small type graphs.
- **Notes:**
  - Explains why finite H2 tests are automatically satisfied; general pushforward proof is needed and appears valid.

### P1-RHO2-C7SQ-VALUE — w3: certified bracket for rho_2(C7^2): [10.006281876, 10.014761949]; alpha=10, theta^2=11.0069

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Relayed Stage-41 certified bracket (strict-PD primal LB / CLARABEL certified dual UB; raw CLARABEL 10.0128): 10.006281876191439 <= rho_2(C7^2) <= 10.014761948714701. exact alpha(C7^2)=10; theta(C7^2)=11.006915699; Bucket-27 3-point Terwilliger theta_3(C7^2)=10.259283. w3's own symmetry SCS gave 10.017079757949 (optimal_inaccurate; 0.023% ABOVE certified UB, not certified).
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/submission.md
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/outputs/02_rho2_c7sq.json
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/scripts/02_rho2_products.py
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/scripts/rho2lib.py
  - runs/phase1/pod_s_spectral/w2_h3_submultiplicativity/scripts/02b_target_c7sq.py
- **Laws checked:**
  - rho_2>=alpha: bracket >= 10.00628 >= alpha=10 OK; rho_2<=theta: <=10.01476 <= 11.00692 OK; symmetry reduction exact (Aut(C7^2) invariance; invariant optimizer exists by averaging)
  - plain rho_2 = Stage-41 Las_2^signed (PSD forces mu_S>=0 for |S|<=2); Las_2^+ adds mu_{3,4}>=0 and is slightly tighter: [10.001019582,10.010978898]
  - first genuine rho_2>alpha gap observed (bracket above 10 by 0.006-0.015); explains why finite H2 tests on rho_2=alpha graphs were vacuous
- **Exact checks / receipts:**
  - exact alpha(C7^2)=10 (my 00 x 2; w3 MILP code_size 10 witness [0,2,12,15,17,26,29,31,41,46])
  - w3 submission: authoritative C7^2 numbers are Stage-41 certified bracket [10.006281876191439,10.014761948714701] (raw CLARABEL 10.0128); Las_2^+ bracket [10.001019582,10.010978898]; both far below theta^2=11.006915699 and below theta_3(C7^2)=10.259283
  - w3's independent symmetry SCS: 49 vertices basis 1030, 237 orbit moments, 10 blocks (44+9x42), value 10.017079757949, status optimal_inaccurate, build 13.3s solve 21.5s; this exceeds certified UB 10.014762 by 0.0023 => not certified (w3 does not use it as authoritative)
  - root bracket: [sqrt(10.006281876)=3.163270756, sqrt(10.014761949)=3.164610869] (theta=3.317667)
  - DISCREPANCY w2 vs w3: w2 02b_target_c7sq.json reports only the rigorous bracket [10,11.0069] (alpha,theta) and says numeric rho2(C7^2) not obtained (SCS invariant/Fourier runs not completed, killed at wrap-up); w3 relays the sharper Stage-41 certified signed bracket [10.006281876,10.014761949] = plain rho_2. w3 supersedes w2 on the sharp bracket; I have not independently re-derived the Stage41 certificate.
- **Proof gaps:**
  - Certified bracket is recorded Stage-41 strict-PD primal/CLARABEL dual data relayed by w3; not independently re-derived here. w2 02b direct CLARABEL/SCS runs did not complete at snapshot. SCS value 10.01708 is inaccurate (above certified UB) and must not be quoted.
- **Prior-art note:**
  - Stage-41 certified Las_2^signed/plus values; Bucket-27 3-point Terwilliger theta_3; Bucket-44.
- **Notes:**
  - Plain rho_2(C7^2) is strictly above alpha=10 (by ~0.006-0.015) yet far below theta^2; root in [3.16327,3.16461]. No all-n conclusion.

### P1-W3-ASYMPTOTICS — w3 asymptotics analysis: recorded Las_2^+ root sequence tends to theta, no exponential absolute deficit; Aitken > theta

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Recorded Stage41 Las_2^+ intervals for C7^n (n=1..4) give midpoint roots 3, 3.16323, 3.23958, 3.27828 rising to theta=3.31767; deficits 0.3177,0.1544,0.0781,0.0394 shrink ratio ~0.50 per step; geometric fit ratio 0.4993, Aitken(n=2,3,4)=3.31809 slightly above theta; plain rho_2(C7^2) certified bracket [10.00628,10.01476], root [3.16327,3.16461].
- **Evidence files:**
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/outputs/03_asymptotics_analysis.json
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/scripts/03_asymptotics_analysis.py
  - runs/phase1/pod_s_spectral/w3_asymptotics_theta/outputs/02_rho2_c7sq.json
- **Laws checked:**
  - no finite-level number quoted as Theta bound; recorded Stage41 Las_2^+ intervals labelled recorded; plain rho_2(C7^2) numeric
- **Exact checks / receipts:**
  - pos midpoint roots {1:3.0, 2:3.1632259831, 3:3.2395751200, 4:3.2782832109}; deficits {1:.3176672, 2:.1544412, 3:.0780921, 4:.0393840}; deficit ratios {.48617,.50564,.50433}; Aitken n2-4 3.3180885951 > theta (finite-sample extrapolation)
  - recorded pos value ratios to theta^n: .90425,.90906,.93103,.95338 (increasing toward 1); root ratios: .90425,.95345,.97646,.98813
  - plain w3 SCS rho_2(C7^2)=10.01707976 root 3.164977; recorded Las_2^+ interval [10.00102,10.01098] is lower as expected for stricter positivity variant
- **Proof gaps:**
  - Data-analysis/extrapolation only: recorded Stage41 values for a variant (Las_2^+), 4 data points; does NOT prove F_2(C7)=theta nor <theta. Aitken slightly above theta shows extrapolation noise; limit conjecturally theta.
- **Prior-art note:**
  - Stage41 Las_2^+ intervals (m1_wp1_1_c7_results.json, m1_wp1_3_c7_pow4_results.json) cited by w3; Bucket-27 fixed-level theta-tightness context.
- **Notes:**
  - Consistent with F_2(C7)=theta (no strict bound); no exponential absolute deficit in recorded data.

### P1-FINAL-ROOT-DOCS-AUDIT — Final Pod S root docs (13:47): README/LEDGER/BLOCKER/PHASE1_RESULTS/POD_REPORT audited for S0 compliance and late overclaims

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod S root docs present 13:47 EST; LEDGER P1-P21, BLOCKER A1/A2/C/D, PHASE1_RESULTS sections 1-6, POD_REPORT. Summary: H2 proved, supermultiplicativity proved, H3 open C>=5/4, F_2 theta-tight by strong numerical evidence (not proof), alternative closures killed, weighted-C5 reduction remains not established (not addressed this phase), corridor unchanged, no unproved all-n claim promoted to Theta bound.
- **Evidence files:**
  - runs/phase1/pod_s_spectral/README.md
  - runs/phase1/pod_s_spectral/LEDGER.md
  - runs/phase1/pod_s_spectral/BLOCKER.md
  - runs/phase1/pod_s_spectral/PHASE1_RESULTS.md
  - runs/phase1/pod_s_spectral/POD_REPORT.md
  - runs/phase1/pod_s_spectral/POD_REPORT.json
  - runs/phase1/pod_s_spectral/ROSTER.json
  - runs/phase1/pod_s_spectral/lead/submission.md
- **Laws checked:**
  - S0 compliance: LEDGER P20 'Recorded C(C5,P)<lambda(C5,P)=>Theta(C7)<theta remains not established (Step-19 letters/Thm D2 point the other way); not addressed this phase'; BLOCKER D and PHASE1_RESULTS §6.4 same substance; POD_REPORT 'weighted-C5 reduction audit remains'. NO relapse; route not revived. Label wording is softer than Phase-0 'NOT A PROOF ROUTE' (OPEN/AUDIT) but mathematically corrected.
  - L1-L6: root docs state H2 proved, supermultiplicativity proved, H3 open, F_2 exists >=Theta; no all-n bound below theta claimed; finite-level numbers labelled certified brackets from Stage-41 or numeric.
  - late-overclaim check: POD_REPORT headline 'F_2 is not a valid spectral point' and README 'F_2 is theta-tight and not a spectral point' are stronger than proved; see notes.
  - parameter/table consistency: LEDGER P12-P14 rho_OC/rho_clq/min values match w4; P9 exact certs match w5; P6 brackets match w3/Stage-41; P2/P3 proofs match w1/lead; P17 direction correction correct.
- **Exact checks / receipts:**
  - S0: nearest positive claim about weighted C5 in final docs is only 'not established/points the other way/not addressed/remains open' — no 'gap implies Theta(C7)<theta' assertion; phase-1 files contain no weighted-C5 candidate or reduction claim.
  - theta values in root docs: theta(C7)=3.3176672073940954; theta^2=11.006915699018139; theta^3=36.51728326918374; my 00/01 independently match.
  - H3 thresholds in BLOCKER: theta/(5/4)^{1/4}=3.137656..., theta/(5/4)^{1/8}=3.226406..., theta/(5/4)^{1/10}=3.244455...; arithmetic checks (theta/C^{1/n}).
  - P18 artifact key: lead flagged n=6 H2 'violation' Kbar5 -> cone(Kbar5)=K1,5, alpha=5; my independent check confirms artifact (rho_2(K1,5)>=alpha=5; CLARABEL 5.00000002).
- **Proof gaps:**
  - Wording issues only (not mathematical claims of a Theta bound): (1) README/POD_REPORT/LEDGER P5 assert F_2 'is not a spectral point' / 'not a valid spectral point'. Proved: H2 monotone, normalization, supermultiplicativity, F_2 exists >=Theta. NOT proved: F_2 is not a spectral point (would need failure of exact strong-product multiplicativity or additivity; supermultiplicativity does not refute exact multiplicativity). Correct wording: 'not proved to be a spectral point; spectral-point laws (exact multiplicativity, disjoint-union additivity) are open'. PHASE1_RESULTS table 'NO as proved' is ambiguous but reads as 'not proved'. (2) README 'F_2 is theta-tight' unqualified vs POD_REPORT 'theta-tight by strong numerical evidence' and PHASE1_RESULTS 'not plausible ... evidence not proof' — the qualified version is correct. (3) BLOCKER §6.1 'Equivalent to d(G)=theta(G)/rho_2(G) bounded?' — d bounded is SUFFICIENT via R<=d(G)d(H), not shown equivalent. (4) S0 label 'OPEN/AUDIT' vs explicit 'NOT A PROOF ROUTE' — substance corrected, no relapse.
- **Prior-art note:**
  - Phase-0 PV-CORR-WC5-01; Phase-0 verdict ledger.
- **Notes:**
  - Root docs are honest overall; the three wording overstatements (F_2 not a spectral point; unqualified theta-tight in README; d-bounded 'equivalent') should be downgraded in any final synthesis. No complete proof exists.

### P1-A1 — The maximal graph-universal boxtimes-sound 3-mode support families containing K3 are exactly F357={3,5,7}, F367={3,6,7}, F567={5,6,7}; each 77=49 clique+14+14 non-clique; mode-permutation isomorphic; P3-star 63 is not maximal.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** The maximal graph-universal boxtimes-sound 3-mode support families containing K3 are exactly F357={3,5,7}, F367={3,6,7}, F567={5,6,7}; each 77=49 clique+14+14 non-clique; mode-permutation isomorphic; P3-star 63 is not maximal.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/CALIBRATION.md (phase0)
  - runs/phase1/pod_t_tensor/agents/c7-t-w1/outputs/verify_77.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w5/outputs/audit_phase1.json
- **Laws checked:**
  - support enumeration over 8 masks
  - Stage-34 Thm T2.1 twin-partition soundness
  - mode-permutation transport
- **Prior-art note:**
  - Extends Pod V phase-0 correction; gen1 AND-closed classes only gave P3.

### P1-A2 — Per 77 family: 90,727 support 4-matchings; 3,346 D7xS2 orbits; 139 feasible orbit reps / 3,864 distinct feasible monomial <4> matchings D; diag-count hist {0:2688,1:1064,2:112}; 3,752 distinct hyperedges E_D with sizes {2:112,3:952,4:2688}; exact min hitting set 36 of 70 offdiag; hence every 77-fitting tensor with >=35 nonzero offdiag triples has <4> <=_deg T (H(T)>=4 for degeneration-monotone points), escape <=34 nonzero offdiag.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED EXACT FRAGMENT (LP-FILTER CAVEAT ON INFEASIBLE REPS)  |  **Auditor:** c7-v-w3
- **Claim:** Per 77 family: 90,727 support 4-matchings; 3,346 D7xS2 orbits; 139 feasible orbit reps / 3,864 distinct feasible monomial <4> matchings D; diag-count hist {0:2688,1:1064,2:112}; 3,752 distinct hyperedges E_D with sizes {2:112,3:952,4:2688}; exact min hitting set 36 of 70 offdiag; hence every 77-fitting tensor with >=35 nonzero offdiag triples has <4> <=_deg T (H(T)>=4 for degeneration-monotone points), escape <=34 nonzero offdiag.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/agents/c7-t-w2/outputs/enum77_results.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w4/outputs/enum77_F357.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w4/outputs/verify77.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w4/outputs/hitting77.json
- **Laws checked:**
  - 4-matching enumeration
  - coordinate-weight LP feasibility
  - exact integer/rational weight witnesses
  - hitting-set MILP
  - degeneration implication
- **Proof gaps:**
  - Infeasible orbit reps have no exact rational Farkas certificates.
  - Only 4-minimizer coordinate-weight monomial degenerations enumerated.
- **Prior-art note:**
  - New phase-1 extension of phase-0 P3 enumeration (8470 matchings/min36/escape20).

### P1-A3 — Generic plain-subrank dominance: {T in V_S : Q(T)>=4} contains a nonempty Euclidean-open and Zariski-open dense subset of each of the three 77-support spaces (V_S dim77), via exact rational points (T0,A,B,C) with (A x B x C)T0=D4 and MAPS-ONLY Jacobian rank 64; hence Q(T)>=4 (and Q~(T)>=4) for Zariski-generic 77-support fitting tensors.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED PROVED FRAGMENT (CORRECTED JUSTIFICATION)  |  **Auditor:** c7-v-w3
- **Claim:** Generic plain-subrank dominance: {T in V_S : Q(T)>=4} contains a nonempty Euclidean-open and Zariski-open dense subset of each of the three 77-support spaces (V_S dim77), via exact rational points (T0,A,B,C) with (A x B x C)T0=D4 and MAPS-ONLY Jacobian rank 64; hence Q(T)>=4 (and Q~(T)>=4) for Zariski-generic 77-support fitting tensors.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/BLOCKER.md
  - runs/phase1/pod_t_tensor/agents/c7-pod-t/outputs/dominance_lift.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w5/outputs/exact_dominance_witness.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w1/outputs/dominance_d4.json
- **Laws checked:**
  - exact D4 restriction over Q
  - maps-only Jacobian rank (not full)
  - implicit function theorem
  - mode-permutation symmetry
  - constructibility/Zariski openness
- **Proof gaps:**
  - Only generic open set; Q(T)>=4 for all sparse/escape/77 tensors is open.
  - No Q~>=7/2 theorem.
- **Prior-art note:**
  - New phase-1 dominance route; no prior matching record.

### P1-A4 — Exact rational maps A,B,C in Q^{4x7} with (A x B x C)T=D4 exist for 16 sparse/structured sound tensors (13 in p1_d4_certificates.json + 3 O20_extraheavy all-ones tensors 357/367/567 in p1_extend77.json), including T_w4_rank4_P3, T_lead_minO_allones, T_sparse_edge01, cycle7, p3_extra14, random sparse P3 sizes8/12/16/20, random sparse 77-family 20-triple tensors S357/S367/S567, T_cover, and O20_extraheavy_357/367/567. Hence Q(T)>=4 exactly.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** Exact rational maps A,B,C in Q^{4x7} with (A x B x C)T=D4 exist for 16 sparse/structured sound tensors (13 in p1_d4_certificates.json + 3 O20_extraheavy all-ones tensors 357/367/567 in p1_extend77.json), including T_w4_rank4_P3, T_lead_minO_allones, T_sparse_edge01, cycle7, p3_extra14, random sparse P3 sizes8/12/16/20, random sparse 77-family 20-triple tensors S357/S367/S567, T_cover, and O20_extraheavy_357/367/567. Hence Q(T)>=4 exactly.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/BLOCKER.md
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/outputs/p1_d4_certificates.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/outputs/p1_extend77.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/submission.json
- **Laws checked:**
  - exact tensor entry reconstruction
  - exact rational restriction (A x B x C)T=D4 entrywise
- **Prior-art note:**
  - New phase-1 exact certificates; T_cover value4 was phase-0.

### P1-A5 — All-H seal theorem: every H satisfying (M1) restriction monotone, (M2) submultiplicative H(T^{x n})<=H(T)^n, (M3) H(<m>)>=m (nonnegative) satisfies H(T)>=Q~(T)>=Q(T). Hence if Q(T0)>=4 for a sound C7 tensor T0 then H(T0)>=4>theta for EVERY admissible H, additive or non-additive.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** All-H seal theorem: every H satisfying (M1) restriction monotone, (M2) submultiplicative H(T^{x n})<=H(T)^n, (M3) H(<m>)>=m (nonnegative) satisfies H(T)>=Q~(T)>=Q(T). Hence if Q(T0)>=4 for a sound C7 tensor T0 then H(T0)>=4>theta for EVERY admissible H, additive or non-additive.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/BLOCKER.md
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/outputs/p1_audit.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/submission.json
- **Laws checked:**
  - capacity axioms M1-M3
  - Fekete supermultiplicativity of subrank
- **Prior-art note:**
  - Elementary; extends phase-0 capacity implication to arbitrary non-additive H.

### P1-A6 — T_Q4 = sum_a e_a(x)e_a(x)f_a (14 nnz, 7 offdiag) has exact flattening ranks (7,7,4), exact restriction (A x B x C)T=D4 via A=B=C=projection onto {0,2,4,6}, hence Q(T)=Q~(T)=4 exactly; tensor rank 7. It fits P3 and all 77 families and avoids all monomial degenerations. w1 notes its 7 off-diagonal triples are all clique triples (mask 7), so it is a sparse CLIQUE tensor, not a non-clique P3 tensor.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / EXACT COMPUTER-ASSISTED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** T_Q4 = sum_a e_a(x)e_a(x)f_a (14 nnz, 7 offdiag) has exact flattening ranks (7,7,4), exact restriction (A x B x C)T=D4 via A=B=C=projection onto {0,2,4,6}, hence Q(T)=Q~(T)=4 exactly; tensor rank 7. It fits P3 and all 77 families and avoids all monomial degenerations. w1 notes its 7 off-diagonal triples are all clique triples (mask 7), so it is a sparse CLIQUE tensor, not a non-clique P3 tensor.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/agents/c7-t-w4/outputs/subrank_certificate_Q4.json
  - runs/phase1/pod_t_tensor/phase0 agents/c7-t-w4/outputs/tensor_p3_rank4_Q4.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w1/README.md
- **Laws checked:**
  - flattening ranks exact
  - exact rational restriction
  - Q<=flattening rank upper bound
  - support mask classification
- **Prior-art note:**
  - Late phase-0 result independently re-verified in phase 1.

### P1-B1 — Exact invariants of sparse escape tensors: O34 all-ones (support 34 nonzero offdiag) has ranks (7,7,6) F357 (w4 O34), (7,7,7) F367, (5,7,7) F567 (w2's O34 choices); O20 extraheavy all-ones ranks (7,7,7); lead O20 all-ones ranks (7,7,7); random sparse P3/77 candidates ranks >=6; exact Koszul tensor-rank bounds and entropies; numerical LS D4 residual ~1e-16 for O34/O20 all-ones; no exact Q>=4 for O34_allones (3 tensors) yet; no Q=3 witness.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT (EXACT RANKS) + OPEN/NUMERIC (O34 D4)  |  **Auditor:** c7-v-w3
- **Claim:** Exact invariants of sparse escape tensors: O34 all-ones (support 34 nonzero offdiag) has ranks (7,7,6) F357 (w4 O34), (7,7,7) F367, (5,7,7) F567 (w2's O34 choices); O20 extraheavy all-ones ranks (7,7,7); lead O20 all-ones ranks (7,7,7); random sparse P3/77 candidates ranks >=6; exact Koszul tensor-rank bounds and entropies; numerical LS D4 residual ~1e-16 for O34/O20 all-ones; no exact Q>=4 for O34_allones (3 tensors) yet; no Q=3 witness.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/agents/c7-t-w2/outputs/phase1_invariants.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w4/outputs/sparse77_tensors.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/outputs/p1_extend77.json
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
- **Laws checked:**
  - exact rational/modular flattening ranks
  - positive diagonal and sound support membership
  - Koszul/slice bounds
  - separation of numerical vs exact
- **Proof gaps:**
  - No exact Q>=4 for O34_allones.
  - No Q=3 sound tensor found.
- **Prior-art note:**
  - New sparse 77 escape tensors; phase-0 rank4 tensor rechecked.

### P1-B2 — Size-7 orbit hand theorem: any tensor supported on true diagonals plus one of the four size-7 escape orbits ((x,x,x+-1) or (x,x+-1,x)) with nonzero diagonal has Q(T)>=4 over every field.

- **Pod/source:** T  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** Size-7 orbit hand theorem: any tensor supported on true diagonals plus one of the four size-7 escape orbits ((x,x,x+-1) or (x,x+-1,x)) with nonzero diagonal has Q(T)>=4 over every field.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/agents/c7-t-w5/OBSTRUCTION_P1.md
  - runs/phase1/pod_t_tensor/agents/c7-t-w5/submission.json
- **Laws checked:**
  - exact restriction over arbitrary field
  - acyclic shift matrix invertibility
- **Prior-art note:**
  - New phase-1 hand observation.

### P1-B3 — Certified real-valued spectral intervals (w3): for 24 evaluated sound tensors, uniform-theta CVZ intervals with upper endpoint >=4 (mostly6-7) and lower endpoint >=3.5; T_cover=4; T_w4_rank4 in [5.3061,5.8088]; none enters theta window. Candidate new non-additive H attempts: H_env^inf collapses to F_theta, H_env^sup supermultiplicative, moment-polytope functionals sup of F_theta>=3.5, fixed-basis support entropy not monotone, analytic rank/Renyi fail M2/M3; no H<theta.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT / NEGATIVE RESULT  |  **Auditor:** c7-v-w3
- **Claim:** Certified real-valued spectral intervals (w3): for 24 evaluated sound tensors, uniform-theta CVZ intervals with upper endpoint >=4 (mostly6-7) and lower endpoint >=3.5; T_cover=4; T_w4_rank4 in [5.3061,5.8088]; none enters theta window. Candidate new non-additive H attempts: H_env^inf collapses to F_theta, H_env^sup supermultiplicative, moment-polytope functionals sup of F_theta>=3.5, fixed-basis support entropy not monotone, analytic rank/Renyi fail M2/M3; no H<theta.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/outputs/p1_scan.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/outputs/p1_audit.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w3/submission.json
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
- **Laws checked:**
  - certified interval arithmetic
  - M1-M3 axioms for H candidates
  - prior Stage-34 seal scope
- **Proof gaps:**
  - w3 interval lower bounds not independently recomputed in this audit (but consistent); no claim relies on a value <theta.
- **Prior-art note:**
  - Consistent with Stage-34 F_theta>=3.5.

### P1-B4 — Arithmetic-geometry obstruction extends to sparse P3/77 tensors: every nontrivial cut rank >=4; Gaussian cut integral I(T;x)>=2Delta(x) bits => phi_cut>=4 on every sound tensor/placement; equilateral values: T_w4_rank4 5.808786, lead minimal O20 all-ones 7.0, star_677_nonclique 6.6494, 77 all-ones 7.0; convex envelope U fails multiplicativity; no evaluable non-cut compatible system/geometric point below theta; scored exterior powers have no order-3 7-dim sector.

- **Pod/source:** T  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE FRAGMENT  |  **Auditor:** c7-v-w3
- **Claim:** Arithmetic-geometry obstruction extends to sparse P3/77 tensors: every nontrivial cut rank >=4; Gaussian cut integral I(T;x)>=2Delta(x) bits => phi_cut>=4 on every sound tensor/placement; equilateral values: T_w4_rank4 5.808786, lead minimal O20 all-ones 7.0, star_677_nonclique 6.6494, 77 all-ones 7.0; convex envelope U fails multiplicativity; no evaluable non-cut compatible system/geometric point below theta; scored exterior powers have no order-3 7-dim sector.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/agents/c7-t-w1/outputs/arithmetic_sparse.json
  - runs/phase1/pod_t_tensor/agents/c7-t-w1/outputs/arithmetic_sparse.log
  - runs/phase1/pod_t_tensor/agents/c7-t-w1/README.md
- **Laws checked:**
  - cut-integral monotonicity/multiplicativity/normalization
  - floor >=4
  - candidate audits
- **Proof gaps:**
  - Individual paper compatible systems below the cut integral remain not evaluated (open, not a claimed result).
- **Prior-art note:**
  - Extends phase-0 arithmetic-geometry obstruction.

### P1-C1 — Updated missing lemma ML-P1: exhibit a sound C7-fitting tensor T with Q(T)=3 and a certified upper bound Q~(T)<theta (equiv. H(T)<theta), or prove Q(T)>=4 (or Q~(T)>=7/2) for every sound T. No complete proof exists in Pod T phase1; no corridor movement.

- **Pod/source:** T  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT NEGATIVE STATUS (ML-P1 UNRESOLVED)  |  **Auditor:** c7-v-w3
- **Claim:** Updated missing lemma ML-P1: exhibit a sound C7-fitting tensor T with Q(T)=3 and a certified upper bound Q~(T)<theta (equiv. H(T)<theta), or prove Q(T)>=4 (or Q~(T)>=7/2) for every sound T. No complete proof exists in Pod T phase1; no corridor movement.
- **Evidence files:**
  - runs/phase1/pod_t_tensor/PHASE1_RESULTS.md
  - runs/phase1/pod_t_tensor/BLOCKER.md
  - runs/phase1/pod_t_tensor/LEDGER.md
- **Laws checked:**
  - Q(T) integer between alpha(C7)=3 and theta<4
  - H(T)>=Q~(T)>=Q(T)
  - all proposed candidates sealed
- **Proof gaps:**
  - ML-P1 itself: Q(T)=3+Q~<theta construction or Q>=4/7/2 for all sound tensors.
  - Only sparse escape locus and higher-order patterns remain.
- **Prior-art note:**
  - Consistent with W1-TENSOR-03/Stage-41 frontier.

### L1-01 — Weighted-theta ceiling: for every block system A in C7^m, theta_w(G_A) <= theta(C7)^m and R_m(A)=R(G_A,w)^{1/m} <= theta_w(G_A)^{1/m} <= theta(C7). (Two proofs: lead compression Z=W X W^T with W_{v,a}=1_{v in A_a}/sqrt(w_a); w3 flat orthonormal representation.)

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT  |  **Auditor:** c7-v-w4
- **Claim:** Weighted-theta ceiling: for every block system A in C7^m, theta_w(G_A) <= theta(C7)^m and R_m(A)=R(G_A,w)^{1/m} <= theta_w(G_A)^{1/m} <= theta(C7). (Two proofs: lead compression Z=W X W^T with W_{v,a}=1_{v in A_a}/sqrt(w_a); w3 flat orthonormal representation.)
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §1 Theorem A
  - runs/phase1/pod_l_lower/members/c7-l-w3/README.md Theorem B
  - runs/phase1/pod_l_lower/members/c7-pod-l/scripts/weighted_theta.py
  - runs/phase1/pod_l_lower/members/c7-pod-l/scripts/compression_check.py
- **Laws checked:**
  - W has orthonormal columns (disjoint versions)
  - Z=W X W^T PSD, Tr Z=1, Z zero on edges of C7^m: same-version related pair impossible (independent); cross-version related pair implies conflict edge so X_ab=0
  - <J,Z>=sum sqrt(w_a w_b) X_ab = weighted theta objective
  - flat rep: G1=I+u1 A(C7)=(M*+J)/theta rank5, c.u_x=theta^{-1/2}
- **Exact checks / receipts:**
  - Compression proof checked line by line: valid. Independent numeric check of G1: eigenvalues {0,0,0.753020x2,1.692021x2,2.109916}, rank 5, max|G1-(M*+J)/theta|=1.1e-16, c.u_x=0.5490142158=theta^{-1/2} to 2.2e-16, M*_min_eig~1.7e-16 (outputs/verify_flat_rep.out).
- **Proof gaps:**
  - None for the proof; note theta_w here is the standard trace-normalized weighted theta (defect in phase-0 Def 1.5 is fixed). Necessary only: equality theta_w=theta^m does not imply R_m=theta for m>=2.
- **Prior-art note:**
  - Weighted theta Lovasz; compression argument is elementary/new packaging; theta(C7^m)=theta^m is known (theta multiplicative).

### L1-02 — Perfect-conflict no-go: if G_A is perfect (bipartite, chordal, comparability/co-comparability, disjoint unions of cliques, any graph on s<=4 vertices), then theta_w(G_A)=alpha_w(G_A)<=alpha_m<=floor(theta^m)<theta^m, so R_m(A)<=alpha_m^{1/m}<theta. No theta-tight block system has perfect conflict graph; s<=4 impossible.

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT  |  **Auditor:** c7-v-w4
- **Claim:** Perfect-conflict no-go: if G_A is perfect (bipartite, chordal, comparability/co-comparability, disjoint unions of cliques, any graph on s<=4 vertices), then theta_w(G_A)=alpha_w(G_A)<=alpha_m<=floor(theta^m)<theta^m, so R_m(A)<=alpha_m^{1/m}<theta. No theta-tight block system has perfect conflict graph; s<=4 impossible.
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §2 Theorem B
  - runs/phase1/pod_l_lower/members/c7-l-w3/README.md §3 Theorem C
  - runs/phase1/pod_l_lower/members/c7-l-w3/outputs/m1_perfect_check.json
- **Laws checked:**
  - for perfect G, weighted blowup G^{[w]} is perfect -> theta(G^{[w]})=alpha(G^{[w]})=alpha_w(G)
  - alpha_w(G_A) = size of union of pairwise separated independent versions = code in C7^m <= alpha_m
  - alpha_m <= floor(theta^m) < theta^m
- **Exact checks / receipts:**
  - Argument valid. Check against m=1 exhaustive table: 68 perfect types all satisfy theta_w=alpha_w<=3; 4 non-perfect types include C7 (theta_w=theta) and 3 below theta (max 3.23608). All graphs on <=4 vertices are perfect (no odd hole/antihole length>=5). Independent check of alpha_w<=alpha_m trivial.
- **Proof gaps:**
  - None. Gives only a no-go subclass; does not exclude non-perfect block systems.
- **Prior-art note:**
  - Weighted fractional clique cover/perfect graph duality (Lovasz); elementary application new.

### L1-03 — Exact m=1 equality classification: theta_w(G_A)=theta iff A is the all-7-singleton system. Exhaustive enumeration of all 1317 families of disjoint independent subsets of C7 -> 72 isomorphism types; unique max at C7 singletons; second best 1+sqrt5=3.2360679777 (s=6, weights [1^5,2]); 68 perfect types have theta_w=alpha_w<=3; analytic proof via uniqueness of optimal primal X*.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID (ANALYTIC PROOF + COMPUTER-ASSISTED EXACT ENUMERATION; SDP SCREEN NUMERICAL)  |  **Auditor:** c7-v-w4
- **Claim:** Exact m=1 equality classification: theta_w(G_A)=theta iff A is the all-7-singleton system. Exhaustive enumeration of all 1317 families of disjoint independent subsets of C7 -> 72 isomorphism types; unique max at C7 singletons; second best 1+sqrt5=3.2360679777 (s=6, weights [1^5,2]); 68 perfect types have theta_w=alpha_w<=3; analytic proof via uniqueness of optimal primal X*.
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §2
  - runs/phase1/pod_l_lower/members/c7-l-w3/outputs/m1_theta_check.json
  - runs/phase1/pod_l_lower/members/c7-pod-l/scripts/m1_all_families.py
  - runs/phase1/pod_l_lower/members/c7-l-w4/outputs/engine_examples.json
- **Laws checked:**
  - analytic: equality -> compressed Z (7x7, theta SDP feasible with <J,Z>=theta) is optimal; uniqueness of X* -> Z=X*; a version of size w>=2 forces X*_uv=1/7 for unrelated u!=v, contradicting X* entries f2=0.11456 or f3=0.05099; hence all versions singletons and count 7
  - exhaustive enumeration count 1317 families and 72 types; SDP screen tolerance ~4e-5
- **Exact checks / receipts:**
  - 1317/72/68 and second-best 1+sqrt5 independently reproduced by lead, w3, w4 (three scripts); lead m1_all_families.json and w3 m1_theta_check.json agree; I did not re-enumerate all 1317 families but the analytic proof and the quoted counts are mutually consistent. All SDP values are numerical within ~1e-7.
- **Proof gaps:**
  - Relies on phase-0 uniqueness of the optimal primal X* (computer-assisted linear algebra, not Lean) and on SDP numerics for the exhaustive table; the analytic singleton proof itself is sound conditional on X* uniqueness. theta_w=theta at m=1 is a screen, not capacity.
- **Prior-art note:**
  - X*/M* uniqueness from phase-0 Pod L w3; m=1 classification new phase-1.

### L1-04 — Refutation of proposed no-go classes: the class {all versions have size <= alpha_m/2} contains the universal singleton system (weights 1), which has theta_w=theta^m and R_m=Theta(C7); so proving that class has no theta-tight system would prove Theta(C7)<theta. No unconditional exclusion of all finite m is possible without settling the strict branch.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LOGICAL FRAGMENT (CONSTRAINS NO-GO CLAIMS)  |  **Auditor:** c7-v-w4
- **Claim:** Refutation of proposed no-go classes: the class {all versions have size <= alpha_m/2} contains the universal singleton system (weights 1), which has theta_w=theta^m and R_m=Theta(C7); so proving that class has no theta-tight system would prove Theta(C7)<theta. No unconditional exclusion of all finite m is possible without settling the strict branch.
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §2 Proposition E
  - runs/phase1/pod_l_lower/members/c7-l-w3/README.md §3 Proposition E
- **Laws checked:**
  - check universal singleton system belongs to class: 1<=alpha_m/2 for all m>=1 (alpha_m>=3)
  - R_m(singletons)=Theta(C7)
- **Exact checks / receipts:**
  - Logically valid. Any unconditional theorem 'no m,A theta-tight' is equivalent to Theta<M theta. Remark: for m>=2 showing theta_w<theta^m would prove theta<; but singleton systems achieve theta_w=theta^m, consistent.
- **Proof gaps:**
  - none; does not produce a construction.
- **Prior-art note:**
  - Original observation.

### L1-05 — Equality architecture/umbrella identity: for any code S subset C7^n and C=c^{tensor n}, 1-|S|/theta^n = ||C^{tensor n} - proj_{span{U_x:x in S}} C^{tensor n}||^2. For block systems and independent W, with S=C_W(A), 1-|C_W(A)|/theta^{mN} = ||C^{tensor N} - proj_{span{V_w:w in W}} C^{tensor N}||^2. Hence R_m(A)=theta requires theta_w(G_A)=theta^m and vanishing handle defect. Product-code defect identity D(C_W(A))=theta^{mN}|S|-|S|^2 is an identity (tautology at block level).

- **Pod/source:** L  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (IDENTITY; GAP REMAINS OPEN)  |  **Auditor:** c7-v-w4
- **Claim:** Equality architecture/umbrella identity: for any code S subset C7^n and C=c^{tensor n}, 1-|S|/theta^n = ||C^{tensor n} - proj_{span{U_x:x in S}} C^{tensor n}||^2. For block systems and independent W, with S=C_W(A), 1-|C_W(A)|/theta^{mN} = ||C^{tensor N} - proj_{span{V_w:w in W}} C^{tensor N}||^2. Hence R_m(A)=theta requires theta_w(G_A)=theta^m and vanishing handle defect. Product-code defect identity D(C_W(A))=theta^{mN}|S|-|S|^2 is an identity (tautology at block level).
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §1
  - runs/phase1/pod_l_lower/members/c7-l-w3/README.md Theorems D,F
  - runs/phase1/pod_l_lower/members/c7-l-w3/outputs/product_defect_check_stdout.txt
- **Laws checked:**
  - C.V_w = prod_j sqrt(w_{w_j}/theta^m), norm squared = prod w / theta^{mN}; {V_w} orthonormal for independent W; Pythagoras gives handle defect
  - defect identity (star) applied to S=C_W(A): 1_S^T M_n 1_S = theta^n|S|-|S|^2 because S independent; block Fourier factors yield same identity identically
- **Exact checks / receipts:**
  - Algebra checked; w3 product_defect_check at m=2,N=2 (four versions size 3, W weight 81, S size 81 code verified) gives weighted_sum/7^4=3252.32764962863 = |S|(theta^4-|S|) to 1.7e-11; phi_4(S)=0.03890 inside star bounds [0.02085,1.03074].
- **Proof gaps:**
  - Identity is exact but tautological as a route: it gives no lower bound on phi in terms of single-version defects; R_m=theta still open. The 'if and only if' statement is definitional (R_m<=theta always).
- **Prior-art note:**
  - Defect identity (star) phase-0 Pod L w3; product-code tautology new phase-1.

### L1-06 — m=2 exact catalog: C7^2 has 83,181 maximal codes with size histogram {7:28, 8:9016, 9:73157, 10:980}; the 980 maximum 10-codes form 3 Aut(C7^2)-orbits (sizes 392,392,196); disjoint max-code families sizes 2/3/4 total 85,946/974,316/1,537,718 (Burnside orbits 244/2498/3993), max family size 4; every disjoint maximal family has complete looped H_A so R_2=sqrt(10) exactly, theta_w=10.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED EXACT (980 & HISTOGRAM VERIFIED; ORBIT/FAMILY COUNTS REPORTED)  |  **Auditor:** c7-v-w4
- **Claim:** m=2 exact catalog: C7^2 has 83,181 maximal codes with size histogram {7:28, 8:9016, 9:73157, 10:980}; the 980 maximum 10-codes form 3 Aut(C7^2)-orbits (sizes 392,392,196); disjoint max-code families sizes 2/3/4 total 85,946/974,316/1,537,718 (Burnside orbits 244/2498/3993), max family size 4; every disjoint maximal family has complete looped H_A so R_2=sqrt(10) exactly, theta_w=10.
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §3.1
  - runs/phase1/pod_l_lower/members/c7-l-w4/README.md §4
  - runs/phase1/pod_l_lower/members/c7-pod-l/outputs/m2_max_codes.json
  - runs/phase1/pod_l_lower/members/c7-l-w2/outputs/verified_witnesses.json
- **Laws checked:**
  - Bron-Kerbosch maximal clique enumeration on compatibility graph
  - orbit counts under Aut(C7^2) (order 392) via Burnside; disjoint family enumeration
  - complete conflict graph => independent sets singletons => R_2=max weight^{1/2}=sqrt(10)
- **Exact checks / receipts:**
  - Independently confirmed max_size=10 with 980 max sets in phase 0 (MILP optimal 10; phase0 w4 and w5 both 980; my HiGHS alpha(C7^2)=10). Maximal histogram 980+73157+9016+28=83181 matches phase-0 w4 total. Orbit counts/family counts are reported computer-assisted by w4/lead; not re-run by me.
- **Proof gaps:**
  - No proof gaps in finite enumeration; no capacity claim (these are below theta).
- **Prior-art note:**
  - alpha(C7^2)=10 classical/Lean; 980 max codes appeared in phase-0 invention blackboard census. Orbit/disjoint catalog new.

### L1-07 — m=2 weighted-theta screens: merging a separated pair into a weight-2 version keeps theta_w≈theta^2 (11.00691572; optimal-face block-constancy SDP 11.006915697 vs theta^2 11.006915699; four pair types); one full 10-code merge theta_w=10.88362/10.86976/10.86134; line7 merge 11.005058; random partial colorings 66 systems max root 3.01693<theta (60/66 theta_w=alpha_w); small s=4..8 systems theta_w=alpha_w<=9; induced singleton subsets |U|<=44 roots <=3.309963; pair partition theta_w=9.012767.

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/FINITE NUMERICAL SCREEN (VALID LAB DATA, NO ALL-N CLAIM)  |  **Auditor:** c7-v-w4
- **Claim:** m=2 weighted-theta screens: merging a separated pair into a weight-2 version keeps theta_w≈theta^2 (11.00691572; optimal-face block-constancy SDP 11.006915697 vs theta^2 11.006915699; four pair types); one full 10-code merge theta_w=10.88362/10.86976/10.86134; line7 merge 11.005058; random partial colorings 66 systems max root 3.01693<theta (60/66 theta_w=alpha_w); small s=4..8 systems theta_w=alpha_w<=9; induced singleton subsets |U|<=44 roots <=3.309963; pair partition theta_w=9.012767.
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §3.2
  - runs/phase1/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase1/pod_l_lower/members/c7-pod-l/outputs/merge_diag.txt
  - runs/phase1/pod_l_lower/members/c7-l-w3/outputs/m2_merge_check_stdout.txt
- **Laws checked:**
  - weighted theta basis SDP; independent blow-up formulation; calibration C5=sqrt5,C7=theta,K2=max,edgeless=sum
  - exact MILP weighted MIS at N=1,2,3 for small systems
- **Exact checks / receipts:**
  - Lead merge_diag: theta_w=11.006915721 vs theta^2=11.006915699 (diff 2.2e-8); w3 m2_merge_check four merges theta_w-theta^2 in {2.2e-7,8.6e-8,4.0e-8,4.0e-8}, block-constancy optimum sums=11.006915699 to ~2e-10; consistent. SDP values are numerical (CLARABEL ~1e-8); exact MILP values exact. Induced U root 3.309963 (3.27 at r=40). Random max root 3.01693. All <theta (numerical).
- **Proof gaps:**
  - Merged-pair theta_w=theta^2 is only numerical within SDP tolerance; exact equality not certified. theta_w=theta^m is necessary not sufficient; capacity R_2 remains unproved for theta_w-tight systems (pair merges). No theta-tight capacity system found.
- **Prior-art note:**
  - Phase-0 VBP framework; theta_w basis SDP standard.

### L1-08 — m=3 coset target: among 44 independent lines H in F7^3, 8 theta-screen-tight coset systems H=<(1,b,c)>, bc=+-1 mod7, listed (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4); quotient Q_H on Z7^2 has |S_H|=26 (degree 26), theta(Q_H)=theta^3/7=5.216754752741, alpha(Q_H)=4 exact; theta_w(G_A)=7 theta(Q_H)=theta^3; R_3(A)=(7 Theta(Q_H))^{1/3}<=theta with equality iff Theta(Q_H)=theta(Q_H); if any Q_H is theta-tight then Theta(C7)=theta (finite 49-vertex sufficient target). Greedy 16-set in Q_H^2 for H=<(1,2,3)> lifts to a 784-word code in C7^6 (rate 3.036589).

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID / CONDITIONAL REDUCTION (THETA-SCREEN-TIGHT PLUS CAPACITY OPEN; ONE QUOTIENT INDEPENDENTLY VERIFIED)  |  **Auditor:** c7-v-w4
- **Claim:** m=3 coset target: among 44 independent lines H in F7^3, 8 theta-screen-tight coset systems H=<(1,b,c)>, bc=+-1 mod7, listed (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4); quotient Q_H on Z7^2 has |S_H|=26 (degree 26), theta(Q_H)=theta^3/7=5.216754752741, alpha(Q_H)=4 exact; theta_w(G_A)=7 theta(Q_H)=theta^3; R_3(A)=(7 Theta(Q_H))^{1/3}<=theta with equality iff Theta(Q_H)=theta(Q_H); if any Q_H is theta-tight then Theta(C7)=theta (finite 49-vertex sufficient target). Greedy 16-set in Q_H^2 for H=<(1,2,3)> lifts to a 784-word code in C7^6 (rate 3.036589).
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §3.3
  - runs/phase1/pod_l_lower/members/c7-l-w5/README.md §4
  - runs/phase1/pod_l_lower/members/c7-l-w5/outputs/tight_candidates.json
  - runs/phase1/pod_l_lower/members/c7-l-w5/outputs/block_systems.json
- **Laws checked:**
  - C7^3/H quotient Cayley graph on Z7^2; H=< (1,b,c)> line avoiding box
  - conditional reduction: codes in Q_H lift to H-invariant codes in C7^3 of size |H|*|I|=7|I|; Theta(C7)>= (7 Theta(Q_H))^{1/3}; if Theta(Q_H)=theta(Q_H)=theta^3/7 gives Theta(C7)>=theta and <=theta
- **Exact checks / receipts:**
  - Independently built Q_H for H=<(1,2,3)>: |S_H|=26, degree 26, alpha(Q_H)=4 (HiGHS MILP optimal), theta(Q_H)=5.21675475278 (my CLARABEL SDP) vs theta^3/7=5.216754752741 (diff 4.3e-11); (7 theta_Q)^{1/3}=3.3176672074. Verified formula and reduction valid (outputs/verify_quotient_tight.out). Other 7 lines reported by w5/w4 (not all rechecked; w4 cross-check reconstructed all 8 valid s=49,w=7 theta_w=36.51728344 vs theta^3=36.51728327). 784-word code reported verified by w5; not independently rebuilt by me.
- **Proof gaps:**
  - Crucial open step: Theta(Q_H)=theta(Q_H) is NOT proved (nor is strict <). theta_w=theta^3 is only a necessary SDP screen equality. The 49-vertex target is finite and concrete; alpha=4 and theta=5.21675 verified. 8 tight lines list is computer-assisted.
- **Prior-art note:**
  - Quotient/coset transfer phase-0 Pod L w5; new explicit finite target.

### L1-09 — Linear/arithmetic family: systematic form H={(u,uB)}; (m,L)=(4,6), n=10 and (5,7), n=12 systematic witnesses found with 0 bad u (recover known D_7(4)=10, D_7(5)>=12); D_7(5) in {12,13} still OPEN (best nondegenerate 5x8 residual R=8, 4 +- pairs, strict local min; MILP cutting-plane timed out); row-type set-cover reduction declared INVALID (false negatives on known feasible cases) and must not be cited; no density >2.5 found; bounds remain floor(5m/2)<=D_7(m)<=floor(2.606193906m).

- **Pod/source:** L  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID FRAGMENT / PRIOR_ART (NO IMPROVEMENT; HONEST RETRACTION OF INVALID SUB-ROUTE)  |  **Auditor:** c7-v-w4
- **Claim:** Linear/arithmetic family: systematic form H={(u,uB)}; (m,L)=(4,6), n=10 and (5,7), n=12 systematic witnesses found with 0 bad u (recover known D_7(4)=10, D_7(5)>=12); D_7(5) in {12,13} still OPEN (best nondegenerate 5x8 residual R=8, 4 +- pairs, strict local min; MILP cutting-plane timed out); row-type set-cover reduction declared INVALID (false negatives on known feasible cases) and must not be cited; no density >2.5 found; bounds remain floor(5m/2)<=D_7(m)<=floor(2.606193906m).
- **Evidence files:**
  - runs/phase1/pod_l_lower/members/c7-l-w2/README.md
  - runs/phase1/pod_l_lower/members/c7-l-w2/outputs/phase1_summary.json
  - runs/phase1/pod_l_lower/members/c7-pod-l/PHASE1_RESULTS.md §3.6
- **Laws checked:**
  - H={(u,uB)} linear; H cap B_n={0} iff all nonzero u in B_L have uB notin B_m
  - direct sum lower bound; theta upper 2.606193906m; counting 2.807m
  - invalidation of type-representative set cover: S_r depends on actual signs/permutations
- **Exact checks / receipts:**
  - Independently verified both B matrices with exact 3^L enumeration: (4,6) 728 nonzero box u all good; (5,7) 2186 all good; rates 7^{6/10}=7^{3/5}=3.21409585 and 7^{7/12}=3.11152903, both below theta and no improvement. Verified earlier D_7(2)=5 witness and no 6; bounds coefficients 2.606193906 and 2.807 verified. D_7(5) open; best R=8 reported not re-run; R=0 would give 7^{8/13}=3.31177<theta but still no equality.
- **Proof gaps:**
  - D_7(5), D_7(7) open; no density >2.5; no linear route to theta (needs delta>=2.606193906 vs 2.5).
- **Prior-art note:**
  - Phase-0 / 2026-12-16 Step-19 linear thread: same equivalence, exact D values for r=1,2,3,4,6,8, theta bound, Conjecture L; still prior-art duplicate.

### L1-10 — Recursive products/re-encoding: H_{A x B}=H_A box H_B; theta_w multiplicative; rate recurrence root sqrt(r_A r_B)<=max, so products/re-encodings cannot exceed largest primitive base root; no product recursion beats base. Noninteger weights: theta_lambda(G_A)<=theta^m max_a(lambda_a/w_a); trivial scaling gives nothing; lambda<=w strict max ratio<1 gives strict below theta^m; unrealizable reweightings can exceed theta^m but not realized. Deterministic theta/dual-derived weights on C7 collapse theta_w=alpha_w; fractional Dirichlet 39/40 collapse; no theta-tight weight found.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT / FINITE SCREEN (NO CANDIDATE)  |  **Auditor:** c7-v-w4
- **Claim:** Recursive products/re-encoding: H_{A x B}=H_A box H_B; theta_w multiplicative; rate recurrence root sqrt(r_A r_B)<=max, so products/re-encodings cannot exceed largest primitive base root; no product recursion beats base. Noninteger weights: theta_lambda(G_A)<=theta^m max_a(lambda_a/w_a); trivial scaling gives nothing; lambda<=w strict max ratio<1 gives strict below theta^m; unrealizable reweightings can exceed theta^m but not realized. Deterministic theta/dual-derived weights on C7 collapse theta_w=alpha_w; fractional Dirichlet 39/40 collapse; no theta-tight weight found.
- **Evidence files:**
  - runs/phase1/pod_l_lower/members/c7-l-w5/README.md §2-3
  - runs/phase1/pod_l_lower/members/c7-l-w5/outputs/recursive_products.json
  - runs/phase1/pod_l_lower/members/c7-l-w3/README.md §5 Proposition G
- **Laws checked:**
  - coordinate composition conflict graph strong product; weights product; theta_w multiplicative (standard)
  - theta_lambda<=theta^m max ratio via X'=D X D with D=diag(sqrt(lambda/w)) and trace/objective scaling
  - re-encoding R_{mN}=R_m(A) from phase-0 Lemma 2.1
- **Exact checks / receipts:**
  - Proofs/directions checked valid. Numeric: A1xA2 theta_w=63.000000001=9*7; coset line systems root sqrt7; 8 tight coset lines listed; weight tests numeric. No theta-tight.
- **Proof gaps:**
  - Product/re-encoding closure only; does not rule out growing/non-product new blocks. Fractional-weight screen only for realized weights.
- **Prior-art note:**
  - Phase-0 Lemma 2.1/reencoding; weighted theta standard; Dirichlet tests lab data.

### L1-11 — Small-width m=2 search: 66 random partial-coloring systems theta_w^{1/2} in [2.44949,3.01693]<theta (60/66 theta_w=alpha_w so R_2=theta_w^{1/2} exactly); 10 small systems s=4..8 exact N=1,2,3 lower bounds equal powers of alpha_w<=9; induced singleton subsets roots <=3.309963; 10-code contractions roots 3.29693..3.31767; no theta-tight capacity system; conjecture (weighted-theta homomorphism monotonicity theta_w(H_A)<=theta(C7^2) for fiber weights) NOT proved.

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** FINITE LAB / VALID NEGATIVE SCREEN; OPEN CONJECTURE EXPLICITLY LABELLED  |  **Auditor:** c7-v-w4
- **Claim:** Small-width m=2 search: 66 random partial-coloring systems theta_w^{1/2} in [2.44949,3.01693]<theta (60/66 theta_w=alpha_w so R_2=theta_w^{1/2} exactly); 10 small systems s=4..8 exact N=1,2,3 lower bounds equal powers of alpha_w<=9; induced singleton subsets roots <=3.309963; 10-code contractions roots 3.29693..3.31767; no theta-tight capacity system; conjecture (weighted-theta homomorphism monotonicity theta_w(H_A)<=theta(C7^2) for fiber weights) NOT proved.
- **Evidence files:**
  - runs/phase1/pod_l_lower/members/c7-l-w1/README.md
  - runs/phase1/pod_l_lower/members/c7-l-w1/outputs/random_search.json
  - runs/phase1/pod_l_lower/members/c7-pod-l/scripts/weighted_theta.py
- **Laws checked:**
  - weighted theta normalized trace-1 SDP; theta_w>=alpha_w; multiplicative for product weights
  - exact MILP weights N=1,2,3 for small systems
- **Exact checks / receipts:**
  - Spot values consistent with lead/w4/w3: random max root 3.016928; small systems alpha_w=9 -> root 3.0; code partitions theta values agree. SDP numerics tolerance 1e-7. No exact independent rerun of all 66 systems.
- **Proof gaps:**
  - Weighted-theta homomorphism monotonicity conjecture unproved; theta_w numeric; N=3 large systems MILP time-limited (missing not zero). No theta-tight found.
- **Prior-art note:**
  - Phase-0 VBP and weighted theta; new random screens.

### L1-12 — Exact block-system engine/calibration: per-point independence/separation/disjointness, canonicalization Aut(C7^m) orders 14/392/16464; exact MILP weights at N=1,2,3 small systems (C7 singletons 3,10,31 time-limited vs exact external 33-witness separately verified; C5 2,5,10; m2 10-code 10,100,1000; m3 splits etc.); rational Fraction-LDL PSD dual certificates for s<=12; two weighted-theta formulations agree on all 72 m1 types (max diff 1.0e-7) and on m2 merges (<=2.1e-7).

- **Pod/source:** L  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID / COMPUTER-ASSISTED CALIBRATION  |  **Auditor:** c7-v-w4
- **Claim:** Exact block-system engine/calibration: per-point independence/separation/disjointness, canonicalization Aut(C7^m) orders 14/392/16464; exact MILP weights at N=1,2,3 small systems (C7 singletons 3,10,31 time-limited vs exact external 33-witness separately verified; C5 2,5,10; m2 10-code 10,100,1000; m3 splits etc.); rational Fraction-LDL PSD dual certificates for s<=12; two weighted-theta formulations agree on all 72 m1 types (max diff 1.0e-7) and on m2 merges (<=2.1e-7).
- **Evidence files:**
  - runs/phase1/pod_l_lower/members/c7-l-w4/README.md
  - runs/phase1/pod_l_lower/members/c7-l-w4/outputs/engine_examples.json
  - runs/phase1/pod_l_lower/members/c7-pod-l/PHASE1_RESULTS.md §3.5
- **Laws checked:**
  - per-point independence F cap N({x})={x}; exact separation A cap N(B)=empty; weight rule
  - MILP exact objective verification of incumbents; rational dual PSD certificates
- **Exact checks / receipts:**
  - Trusted as reported; key small values consistent with independent checks (alpha C7=3, C7^2=10, C5=2,5,10; theta). Not all engine runs repeated. Note C7 N=3 MILP found 31 only due to time limit; this is not an exact value and must not be quoted as alpha_3=31 (exact alpha_3=33 with lean/witness).
- **Proof gaps:**
  - N=3 large systems time-limited; SDP parts numerical; alpha(C7^3)=33 upper cited from Lean/Baumert.
- **Prior-art note:**
  - Calibration values prior/Lean; engine new.

### L1-13 — Overall L*/VBP phase-1 verdict: no theta-tight block system found; no all-m impossibility; compression ceiling + perfect-graph no-go + m=1 classification; theta_w-tight non-singleton candidates exist at m=2 (pair merges) and m=3 (8 coset lines), capacity tightness open; finite target Q_H (49 vertices).

- **Pod/source:** L  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (HONEST NEGATIVE PHASE-1 RESULT)  |  **Auditor:** c7-v-w4
- **Claim:** Overall L*/VBP phase-1 verdict: no theta-tight block system found; no all-m impossibility; compression ceiling + perfect-graph no-go + m=1 classification; theta_w-tight non-singleton candidates exist at m=2 (pair merges) and m=3 (8 coset lines), capacity tightness open; finite target Q_H (49 vertices).
- **Evidence files:**
  - runs/phase1/pod_l_lower/PHASE1_RESULTS.md §0,§5
  - runs/phase1/pod_l_lower/BLOCKER.md
  - runs/phase1/pod_l_lower/LEDGER.md
- **Laws checked:**
  - all claims checked above
- **Exact checks / receipts:**
  - Consistent with all outputs audited. No claim of Theta(C7) solution; corridor unchanged.
- **Proof gaps:**
  - L* open; Theta(Q_H) tightness open; no construction reaching theta; no all-m obstruction.
- **Prior-art note:**
  - Phase-0 VBP/L* restated/sharpened.

### E1-01 — TRMI(1/8): Delta_n(s;p) >= (1/8) I_q(X;Y)/n for all n>=1, s in [u1,3/5], all global minimisers p; plus non-crystallinity (no uniform max-code minimiser on (u1,3/5]). Status: candidate, no all-n proof. Holds every verified window candidate (min ratio 0.1452883 at n=3 p*, s=3/5); S62/S65 hold narrowly; exact n=1 interval certificate [277479/500000,3/5]; certified-global counterexamples outside window at n=2 crystals s>=0.70 and s=1; no global counterexample inside window at n=3/4.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / UNPROVED CANDIDATE (HONESTLY LABELLED; EXACT FINITE RECEIPTS)  |  **Auditor:** c7-v-w4
- **Claim:** TRMI(1/8): Delta_n(s;p) >= (1/8) I_q(X;Y)/n for all n>=1, s in [u1,3/5], all global minimisers p; plus non-crystallinity (no uniform max-code minimiser on (u1,3/5]). Status: candidate, no all-n proof. Holds every verified window candidate (min ratio 0.1452883 at n=3 p*, s=3/5); S62/S65 hold narrowly; exact n=1 interval certificate [277479/500000,3/5]; certified-global counterexamples outside window at n=2 crystals s>=0.70 and s=1; no global counterexample inside window at n=3/4.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md
  - runs/phase1/pod_e_entropy/BLOCKER.md
  - runs/phase1/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase1/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - TRMI ratio Delta/(I_q/n) = n Delta/I_q
  - exact rational KKT/entropy computations at n=1,2,3 and s=62,65; certified-global n=2 S13 formula
- **Exact checks / receipts:**
  - Independently recomputed exact ratios (pure Fractions): n=1 s=3/5 .310747; n=2 s=3/5 .163601; n=3 p* .145288 (min; margin over 1/8 .020288; over 1/7 .002431); S62 .127298 and S65 .137190 (from exact Delta/Iq, both >1/8); n=2 S13 crystal s=7/10 .0614716, s=3/4 .0616311, s=4/5 .0616055 (all fail). Conditional bound 3.3093664483 verified. No all-n proof.
- **Proof gaps:**
  - Missing all-n proof M-TRMI* + non-crystallinity. Non-crystallinity is a separate open obligation (naive product-vs-code route closed). p* global optimality open (DNN exact floor vartheta^{-n}; Lasserre-2 gap 3.24%). Data support beta up to .145288 only if p* global.
- **Prior-art note:**
  - Phase-0 candidate TRMI(1/8) (w1); phase1 adds exact corrections, certified-global outside-window counterexample, stronger conditional bound, failed proof routes.

### E1-02 — EOH(9/20,1/2): Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2} for all n, s in [14/25,3/5], all global minimisers p; plus Lambda>0 (non-crystallinity). Status: candidate, no all-n proof. Holds finite window candidates (min ratio .4521595 at n=3 p*, margin .002159); REFUTED as a local-KKT inequality at S62/S65 (.340542,.358362<.45); outside-window certified-global n=2 crystals s>=.70 have ratios .30190-.30952; local S20 branch crosses .45 at s≈.612057 (bracket [.612,.613]); no global counterexample inside stated window at n=3/4.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CONDITIONAL / OPEN ON STATED WINDOW; REFUTED AS KKT/LOCAL STATEMENT AND FOR INTERVAL ENLARGEMENT CONTAINING S>=.70  |  **Auditor:** c7-v-w4
- **Claim:** EOH(9/20,1/2): Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2} for all n, s in [14/25,3/5], all global minimisers p; plus Lambda>0 (non-crystallinity). Status: candidate, no all-n proof. Holds finite window candidates (min ratio .4521595 at n=3 p*, margin .002159); REFUTED as a local-KKT inequality at S62/S65 (.340542,.358362<.45); outside-window certified-global n=2 crystals s>=.70 have ratios .30190-.30952; local S20 branch crosses .45 at s≈.612057 (bracket [.612,.613]); no global counterexample inside stated window at n=3/4.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md
  - runs/phase1/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase1/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase1/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - EOH ratio Delta/sqrt(Lambda)
  - exact KKT branches/S20,S16; n=2 crystal closed form
  - reverse envelope Delta<=F_s(Lambda)
- **Exact checks / receipts:**
  - Independently recomputed exact ratios: n=1 window min .680036 at s=.56, n=1 extended min .481212 at s_A; n=2 s=3/5 .468871; n=3 p* .452159 (margin .002159); S62/S65 .340542/.358362 fail; S13 crystals as above fail; EOH conditional bound 3.3165633946 verified (constant floor .000327677). Crossing bracket [.612,.613] reported by w5 (not re-run); exact local KKT values at .61/.62 consistent with w4 output.
- **Proof gaps:**
  - All-n EOH + non-crystallinity unproved; n=2 s<1 and n=3 global optimality open; smallest open tests n=3 s in [14/25,3/5), n=4 s=.6. Interval endpoint .6 beyond: local fails .62-.67; certified global fails >=.70.
- **Prior-art note:**
  - Phase-0 EOH candidate (w4); phase1 sharpens/refutes enlargements & KKT version.

### E1-03 — Correction to Phase-0 synthesis: at exact strict-local KKT S62/S65 (n=3,s=3/5), EOH(9/20,1/2) fails but TRMI(1/8) holds (ratios .127298/.137190 > .125); TRMI(1/7) fails at both; only EOH is refuted as KKT/local inequality. (Brief and final docs corrected.)

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION (CONFIRMED)  |  **Auditor:** c7-v-w4
- **Claim:** Correction to Phase-0 synthesis: at exact strict-local KKT S62/S65 (n=3,s=3/5), EOH(9/20,1/2) fails but TRMI(1/8) holds (ratios .127298/.137190 > .125); TRMI(1/7) fails at both; only EOH is refuted as KKT/local inequality. (Brief and final docs corrected.)
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §0(3)
  - runs/phase1/pod_e_entropy/members/c7-e-w2/README.md §0(2)
  - runs/phase1/pod_e_entropy/members/c7-e-w1/README.md §0(2)
  - runs/phase1/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - ratio computations from exact Delta,Iq,Lambda
  - non-global status: p* feasible with m*=.02843799 < m_S62=.02873622, m_S65=.02876547
- **Exact checks / receipts:**
  - Arithmetic independently checked: S62 Delta=.1396787698, Iq=3.291778575 -> 3*Delta/Iq=.12729784; S65 Delta=.1499984543, Iq=3.280091923 -> .13718986; EOH .3405417/.3583618. Both m values > m_pstar so non-global. w1 local scans (n=2 99 points; n=3 50/60) find no TRMI(1/8) violation; TRMI(1/7) fails at S62/S65.
- **Proof gaps:**
  - none; clarifies TRMI vs EOH local status.
- **Prior-art note:**
  - Corrects phase-0 synthesis sentence.

### E1-04 — Certified-global n=2 crystal counterexample outside stated windows: at Stage-30 certified-global s=.70,.75,.80,.85,.90,.95 the exact global minimizer is S13=9K1+K4, m=1/(9+4/(1+s)^2), p=m on 9 isolates and m/(1+s)^2 on K4 {0,1,7,8}; TRMI ratios .06071-.06163 <<1/8, EOH ratios .30190-.30952 <<9/20. Both inequalities fail for every interval enlargement containing s>=.70.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID (EXACT FEATURES + CONDITIONAL ON CITED STAGE-30 GLOBAL CERTIFICATION); OUTSIDE-WINDOW INTERVAL-ENLARGEMENT REFUTATION  |  **Auditor:** c7-v-w4
- **Claim:** Certified-global n=2 crystal counterexample outside stated windows: at Stage-30 certified-global s=.70,.75,.80,.85,.90,.95 the exact global minimizer is S13=9K1+K4, m=1/(9+4/(1+s)^2), p=m on 9 isolates and m/(1+s)^2 on K4 {0,1,7,8}; TRMI ratios .06071-.06163 <<1/8, EOH ratios .30190-.30952 <<9/20. Both inequalities fail for every interval enlargement containing s>=.70.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §2.1
  - runs/phase1/pod_e_entropy/members/c7-e-w4/outputs/n2_crystal_exact.json
  - runs/phase1/pod_e_entropy/members/c7-e-w1/README.md §1.2
  - runs/phase1/pod_e_entropy/members/c7-e-w5/outputs/ptc_report.txt
- **Laws checked:**
  - exact KKT/p formula verified; ratio computations from exact rational weights
  - global status cited from Stage-30 Parrilo-K1 copositive SDP + exhaustive KKT-MILP receipts (not re-run in phase1)
- **Exact checks / receipts:**
  - Independently recomputed from the closed form (pure Fractions, 13-word support [0,1,3,7,8,12,17,22,27,32,35,37,47]): s=7/10 m=289/3001, Delta=.07072686, Lambda=.05488367, Iq=2.3011229, TRMI ratio .061471604, EOH .301899787; s=3/4 m=49/505 ratios .061631093/.304314502; s=4/5 m=81/829 ratios .061605458/.306220120. Matches w4/w1. Global status is an external Stage-30 citation (was accepted phase0 record), not independently certified here.
- **Proof gaps:**
  - Global optimality relies on Stage-30 certificate (not re-run); does NOT refute stated windows [u1,3/5] / [14/25,3/5].
- **Prior-art note:**
  - Stage-30 global crystal phase prior record; exact entropy ratios new phase1.

### E1-05 — Universal all-n/all-p lemmas (w3): cap-defect KL identity n Delta = H(p)+log m = sum p_x log(m/p_x) = E_p[-log K_xx] at stationary points; q_x=Pr_q[X=Y]=Pr_q[a=0], eta=1-q_x=Pr_q[a>=1]>=Lambda; q_x<=1-Lambda; ||p||^2=m q_x<=m(1-Lambda); Delta >= (1/n)log(1/q_x) >= -(1/n)log(1-Lambda) >= Lambda/n; variance bounds (n Lambda)^2(1/eta-1)<=Var_q(a)<=n^2 Lambda(1-Lambda); Iq envelope L1(s)-Lambda log(1/s)<=I_q/n<=log vartheta - Lambda log(1/s); L1(s)=-log m_1(s)<= (1/n)log(1/m_n)<=log vartheta; I_q/n>=c_I(s)=L1(s)-log(1/s)>=log(vartheta u1)=.6103992818 (=.670308 at s=3/5).

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (ALL-N/ALL-P; TOO WEAK FOR TARGETS)  |  **Auditor:** c7-v-w4
- **Claim:** Universal all-n/all-p lemmas (w3): cap-defect KL identity n Delta = H(p)+log m = sum p_x log(m/p_x) = E_p[-log K_xx] at stationary points; q_x=Pr_q[X=Y]=Pr_q[a=0], eta=1-q_x=Pr_q[a>=1]>=Lambda; q_x<=1-Lambda; ||p||^2=m q_x<=m(1-Lambda); Delta >= (1/n)log(1/q_x) >= -(1/n)log(1-Lambda) >= Lambda/n; variance bounds (n Lambda)^2(1/eta-1)<=Var_q(a)<=n^2 Lambda(1-Lambda); Iq envelope L1(s)-Lambda log(1/s)<=I_q/n<=log vartheta - Lambda log(1/s); L1(s)=-log m_1(s)<= (1/n)log(1/m_n)<=log vartheta; I_q/n>=c_I(s)=L1(s)-log(1/s)>=log(vartheta u1)=.6103992818 (=.670308 at s=3/5).
- **Evidence files:**
  - runs/phase1/pod_e_entropy/members/c7-e-w3/README.md §2
  - runs/phase1/pod_e_entropy/members/c7-e-w3/outputs/01_global_minimizer_lemmas.json
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §1
- **Laws checked:**
  - q(x,x)=p_x^2/m, a=0 iff X=Y, 0<=a<=n
  - E[a]=n Lambda <= n Pr[a>=1] gives eta>=Lambda; q_x<=1-Lambda
  - Renyi-2 H>=H2, H2-log m=log(1/q_x); -log(1-x)>=x
  - product minimizer m_n<=m1^n and monotonicity m_n>=m_n(u1)=vartheta^{-n} for s>=u1
- **Exact checks / receipts:**
  - All derivations independently checked valid. Verified on phase-0 28 rows: all margins >= -2.2e-16, failure counts 0; our exact points satisfy (e.g. n=3 p*: Delta=.16279>=ln(1/.705607)/3=.11623>=...>=Lambda/n=.04321). Envelope lower at s=3/5 = L1-.510826=1.18107-.51083=.67024 ~ .670308.
- **Proof gaps:**
  - None; these bounds carry 1/n and are far below TRMI/EOH thresholds; they do not prove either.
- **Prior-art note:**
  - Renyi/cap-defect identities partly phase0 (w1/w4); all-n envelope & variance bounds new phase1 w3.

### E1-06 — Retracted draft Lemma U3 claimed non-crystallinity (no crystal global minimizer, Lambda>0) on (s_c,3/5], s_c=.5993788628, for all large n, via m_n<=m1(s)^n<1/alpha_n. The derivation had a sign error: c=1/m1(s)<Theta_lo<=Theta only gives alpha_n^{1/n}>c eventually -> alpha_n>m1(s)^{-n} -> 1/alpha_n < m1(s)^n (m1^n > 1/alpha_n), the opposite of what is needed. Final docs retract it; non-crystallinity on (u1,1) is OPEN (needs upper bound Theta<1/m_k(s)^{1/k} for product-vs-code route).

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED DERIVATION / OVERCLAIM (CANDIDATE RETRACTED IN FINAL POD E DOCS; NON-CRYSTALLINITY OPEN)  |  **Auditor:** c7-v-w4
- **Claim:** Retracted draft Lemma U3 claimed non-crystallinity (no crystal global minimizer, Lambda>0) on (s_c,3/5], s_c=.5993788628, for all large n, via m_n<=m1(s)^n<1/alpha_n. The derivation had a sign error: c=1/m1(s)<Theta_lo<=Theta only gives alpha_n^{1/n}>c eventually -> alpha_n>m1(s)^{-n} -> 1/alpha_n < m1(s)^n (m1^n > 1/alpha_n), the opposite of what is needed. Final docs retract it; non-crystallinity on (u1,1) is OPEN (needs upper bound Theta<1/m_k(s)^{1/k} for product-vs-code route).
- **Evidence files:**
  - runs/phase1/pod_e_entropy/members/c7-e-w3/README.md §0(3),§2.4
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §1 (Non-crystallinity route closed)
  - runs/phase1/pod_e_entropy/LEDGER.md E8
- **Laws checked:**
  - inequality direction check: alpha_n>c^n equivalently 1/alpha_n<c^{-n}=m1^n
  - necessary condition to exclude crystal via product: m1(s)^{1/k}<1/alpha_n^{1/n} eventually, needs m1<1/Theta i.e. 1/m1>Theta (upper bound on Theta)
- **Exact checks / receipts:**
  - Sign error verified: from alpha_n^{1/n}>c=1/m1(s) eventually one gets alpha_n>c^n=m1^{-n}, hence 1/alpha_n < m1^n (not m1^n<1/alpha_n). Since alpha_n^{1/n}->Theta>=Theta_lo>1/m1(3/5)=101/31, the eventual direction is m1^n>1/alpha_n. Finite checks: at n=3 m1^3=0.028918<1/33=0.030303 (product still wins there); at n=10 m1^10=7.411e-6<1/134753=7.421e-6; but asymptotically 1/alpha_n^{1/n}->1/Theta<1/m1 so product loses. Final docs retract the reversed claim.
- **Proof gaps:**
  - No proof of non-crystallinity on (u1,1); both TRMI and EOH need it as a separate clause. Caution: any earlier stale draft stating U3 as proved must not be cited; final README/RESULTS/LEDGER corrected.
- **Prior-art note:**
  - New failed proof attempt (correctly self-corrected).

### E1-07 — Improved conditional implications (all conditional on unproved all-n hypotheses; NOT Theta bounds): IF TRMI(1/8) on [u1,3/5] (plus non-crystallinity for crystals) then via F_s(Lambda)+beta Lambda log(1/s)>=beta L1(s), Lambda>=x_beta(s), x(0.6)=.031492, x(u1)=.032724, integral .002505121854, giving Theta(C7)<=3.3093664483 (beta=1/7: 3.3078383416). IF EOH(9/20,1/2)+non-crystallinity on [14/25,3/5] then x0(s) in [.004749439,.004898177], integral .000332762864, Theta<=3.3165633946 (phase0 constant-floor 3.3165802608).

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL (CORRECT ARITHMETIC; DEPENDS ON UNPROVED M-TRMI*/M-EOH* + NON-CRYSTALLINITY)  |  **Auditor:** c7-v-w4
- **Claim:** Improved conditional implications (all conditional on unproved all-n hypotheses; NOT Theta bounds): IF TRMI(1/8) on [u1,3/5] (plus non-crystallinity for crystals) then via F_s(Lambda)+beta Lambda log(1/s)>=beta L1(s), Lambda>=x_beta(s), x(0.6)=.031492, x(u1)=.032724, integral .002505121854, giving Theta(C7)<=3.3093664483 (beta=1/7: 3.3078383416). IF EOH(9/20,1/2)+non-crystallinity on [14/25,3/5] then x0(s) in [.004749439,.004898177], integral .000332762864, Theta<=3.3165633946 (phase0 constant-floor 3.3165802608).
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §1 (Conditional implications)
  - runs/phase1/pod_e_entropy/members/c7-e-w3/outputs/02_conditional_implications.json
  - runs/phase1/pod_e_entropy/members/c7-e-w3/scripts/02_conditional_implications.py
- **Laws checked:**
  - Delta<=F_s(Lambda) (reverse envelope, phase0 proved)
  - R30-1: log alpha_n/n = log theta - int_{u1}^1 Lambda_n(s)/s ds; floor on [s1,s2] gives Theta<=theta exp(-int x/s ds)
  - I_q/n=envelope lower bound L1-Lambda log(1/s)
- **Exact checks / receipts:**
  - Independently recomputed both integrals with my own scipy brentq/quad (no pod code): TRMI_1/8 x(u1)=.0327237868, x(.6)=.0314915289, integral .002505121854340, bound 3.3093664483149583 (exact match); TRMI_1/7 bound 3.30783834159953; EOH x0(.56)=.0048981766, x0(.6)=.0047494390, integral .000332762864073, bound 3.3165633946162583 (matches w3; tighter than w4 constant floor 3.3165802608).
- **Proof gaps:**
  - Not corridor movement. Both require all-n global-minimizer inequalities and non-crystallinity; TRMI fails at crystals (Delta=0,I_q=ln alpha_n>0); EOH degenerate at crystals (needs Lambda>0 separately).
- **Prior-art note:**
  - Phase0 conditional 3.3140073572; improved phase1 w3.

### E1-08 — DNN exact floor and global-certification gap: for all n,s>=u1, W_s^{tensor n}-vartheta^{-n}J = (W_{u1}^{tensor n}-vartheta^{-n}J)+(W_s^{tensor n}-W_{u1}^{tensor n}) is PSD-plus-entrywise-nonnegative, so DNN/copositive dual lower bound is exactly vartheta^{-n}; DNN numerical gaps at s=3/5: n=2 lower .0908519707 vs candidate .0932570702 (2.579%), n=3 lower .0273842934 vs candidate .0284379907 (3.705%); Lasserre-2 n=3 .02751686 gap 3.239%; spectral PSD certificate impossible because W_s has eigenvalue -0.0811626<0 at s=.6. Therefore no global certificate for n=2 s<1 or n=3 p*; p* global optimality open.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID / PROVED FRAGMENT (NEGATIVE GLOBAL-CERTIFICATION RESULT; HONEST OPEN STATUS)  |  **Auditor:** c7-v-w4
- **Claim:** DNN exact floor and global-certification gap: for all n,s>=u1, W_s^{tensor n}-vartheta^{-n}J = (W_{u1}^{tensor n}-vartheta^{-n}J)+(W_s^{tensor n}-W_{u1}^{tensor n}) is PSD-plus-entrywise-nonnegative, so DNN/copositive dual lower bound is exactly vartheta^{-n}; DNN numerical gaps at s=3/5: n=2 lower .0908519707 vs candidate .0932570702 (2.579%), n=3 lower .0273842934 vs candidate .0284379907 (3.705%); Lasserre-2 n=3 .02751686 gap 3.239%; spectral PSD certificate impossible because W_s has eigenvalue -0.0811626<0 at s=.6. Therefore no global certificate for n=2 s<1 or n=3 p*; p* global optimality open.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/members/c7-e-w2/README.md §0(5)
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §0(5),§1
  - runs/phase1/pod_e_entropy/members/c7-e-w2/outputs/04_global_lower_bounds.json
- **Laws checked:**
  - m_n(s)>=vartheta^{-n} for s>=u1 since PSD+nonneg gives p^T(W_s^n-vartheta^{-n}J)p>=0 and p^T J p=1
  - eigenvalue of W_s: 1+2s cos(6pi/7)<0 at s=.6
- **Exact checks / receipts:**
  - Proof valid (uses recorded W_{u1}^{tensor n}-vartheta^{-n}J>=0 and monotonicity in s). Numeric gaps consistent with phase0 record (DNN dual vartheta^d-tight). My independent phase0/1 checks confirm alpha(C7^2)=10, m2 candidate etc. No global counterexample inside windows.
- **Proof gaps:**
  - DNN/Lasserre bounds too weak; global optimality of p* and n=2 branch open; no counterexample inside windows.
- **Prior-art note:**
  - Phase-0 DNN theta^d-tight record; exact decomposition new phase1.

### E1-09 — n=4 products are exact KKT (by factor slacks); best product p2 tensor p2 at s=.60 energy .00869688113625 (support 400, tangent min eig .00926686, TRMI ratio .16360081, EOH .46887129); p1⊗p3 .00872849219; p1⊗p1⊗p2 .00878541755; p1^4 .00887485529. Fresh FISTA/active-set searches found no non-product below p2⊗p2 and no TRMI/EOH-violating point; n=4 global optimality open.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** FINITE LAB DATA / CONDITIONAL (NO COUNTEREXAMPLE, NO GLOBAL PROOF)  |  **Auditor:** c7-v-w4
- **Claim:** n=4 products are exact KKT (by factor slacks); best product p2 tensor p2 at s=.60 energy .00869688113625 (support 400, tangent min eig .00926686, TRMI ratio .16360081, EOH .46887129); p1⊗p3 .00872849219; p1⊗p1⊗p2 .00878541755; p1^4 .00887485529. Fresh FISTA/active-set searches found no non-product below p2⊗p2 and no TRMI/EOH-violating point; n=4 global optimality open.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/members/c7-e-w2/README.md §4
  - runs/phase1/pod_e_entropy/members/c7-e-w4/README.md §2.4
  - runs/phase1/pod_e_entropy/members/c7-e-w2/outputs/03_n4_products_and_search.json
  - runs/phase1/pod_e_entropy/members/c7-e-w4/outputs/n4_deeper.json
- **Laws checked:**
  - product of KKT points is KKT by factor slack conditions
  - finite searches numeric (not proofs)
- **Exact checks / receipts:**
  - Product energies/ratios read from w2/w4 JSON; my exact n=2 and p* values consistent with product ratios: n=4 p2⊗p2 TRMI ratio = n -weighted average = n*2*Delta/(2Iq)? For products ratios equal weighted averages of factor ratios: p2 ratio .163601 so p2⊗p2 ratio .163601 ✓; p1⊗p3 weighted average? Trust reported. No global certificate.
- **Proof gaps:**
  - n=4 global optimality and all nonproduct minimizers open; FISTA numeric.
- **Prior-art note:**
  - Phase0 product KKT idea; new phase1 n=4 search.

### E1-10 — Structural negative/positive results: global optimality of p <=> KKT + copositivity of W_s^{tensor n}-m_n J on R_+^{7^n}; within-support part = K_T>=0 = local SOSC; positive reweightings/symmetry averaging/conditioning reduce to it and cannot distinguish global from local; all 2-point copositivity cuts automatic for m<=1/2; symmetry averaging is not energy-nonincreasing (D7 wr S2 average of p2(.6) raises energy .09325707 -> .09877551, factor 1.05917 because W_s indefinite for s>u1); tensorization: Delta,Lambda size-weighted averages under products, I_q additive, TRMI/EOH product-stable by ratio/concavity, but non-product minimizers win at n=2 (m1^2=.09420645>m2=.09325707) and n=3 (m3=.02843799<m1 m2=.02862346); product induction cannot start.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT / NEGATIVE DIAGNOSTICS  |  **Auditor:** c7-v-w4
- **Claim:** Structural negative/positive results: global optimality of p <=> KKT + copositivity of W_s^{tensor n}-m_n J on R_+^{7^n}; within-support part = K_T>=0 = local SOSC; positive reweightings/symmetry averaging/conditioning reduce to it and cannot distinguish global from local; all 2-point copositivity cuts automatic for m<=1/2; symmetry averaging is not energy-nonincreasing (D7 wr S2 average of p2(.6) raises energy .09325707 -> .09877551, factor 1.05917 because W_s indefinite for s>u1); tensorization: Delta,Lambda size-weighted averages under products, I_q additive, TRMI/EOH product-stable by ratio/concavity, but non-product minimizers win at n=2 (m1^2=.09420645>m2=.09325707) and n=3 (m3=.02843799<m1 m2=.02862346); product induction cannot start.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/members/c7-e-w1/README.md §3
  - runs/phase1/pod_e_entropy/members/c7-e-w3/README.md §3
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §1,§4
- **Laws checked:**
  - copositivity equivalence; KKT+K_T>=0 local condition
  - averaging energy calculation; tensor additivity
- **Exact checks / receipts:**
  - Identities/directions valid; symmetry averaging energy increase 1.05917 consistent; non-product win inequalities verified arithmetically. Local KKT scans reported (w1: 99 n=2, 50/60 n=3; S62/S65); no TRMI violation found.
- **Proof gaps:**
  - No quantitative bound from copositivity; conditioning/within-support methods insufficient; tensorization cannot start due to non-product minimizers.
- **Prior-art note:**
  - Phase0 SP/KKT architecture; phase1 adds explicit no-go diagnostics.

### E1-11 — w5 PTC harness 15/15 PASS: exact rational KKT/features, n=1 exact phase diagram and Branch-A interval certificate over [277479/500000,3/5] (150 cells, Fraction interval arithmetic + rational log bounds): G_TRMI(1/8) in [.194304,.199056], G_TRMI(1/7) lower .175281, certified ratio bounds TRMI [.307399,.312894], EOH [.676405,.691691]; n=2 exact rational KKT table; n=2 crossing brackets: EOH S20 [612/1000,613/1000] (.450119 pass vs .447964 fail), TRMI S16 [659/1000,660/1000] (.125316 pass vs .124678 fail); n=3 p* stats; S62/S65 distinction; sharp n=1 extrema (TRMI .3093796 at u1, EOH .6786695; extended to [u1,1): .1664687/.4812118 at s_A; s=1 crystals Delta=Lambda=0, TRMI fails); n=2 product at u1 exact global.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID VERIFICATION/CALIBRATION (PASS REPORTED; KEY VALUES INDEPENDENTLY REPRODUCED)  |  **Auditor:** c7-v-w4
- **Claim:** w5 PTC harness 15/15 PASS: exact rational KKT/features, n=1 exact phase diagram and Branch-A interval certificate over [277479/500000,3/5] (150 cells, Fraction interval arithmetic + rational log bounds): G_TRMI(1/8) in [.194304,.199056], G_TRMI(1/7) lower .175281, certified ratio bounds TRMI [.307399,.312894], EOH [.676405,.691691]; n=2 exact rational KKT table; n=2 crossing brackets: EOH S20 [612/1000,613/1000] (.450119 pass vs .447964 fail), TRMI S16 [659/1000,660/1000] (.125316 pass vs .124678 fail); n=3 p* stats; S62/S65 distinction; sharp n=1 extrema (TRMI .3093796 at u1, EOH .6786695; extended to [u1,1): .1664687/.4812118 at s_A; s=1 crystals Delta=Lambda=0, TRMI fails); n=2 product at u1 exact global.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/members/c7-e-w5/README.md
  - runs/phase1/pod_e_entropy/members/c7-e-w5/outputs/ptc_report.txt
  - runs/phase1/pod_e_entropy/members/c7-e-w1/outputs/exact_ineq.json
- **Laws checked:**
  - exact rational arithmetic for KKT; Fraction interval arithmetic with outward rounding for n=1 interval
  - ratio formulas and exact crossings
- **Exact checks / receipts:**
  - My independent exact computations match all displayed key ratios: n=1 s=.56 TRMI .3097359/EOH .6800359; s=.6 .3107472/.6892666; n=2 s=14/25 .197646/.503633; s=3/5 .163601/.468871; n=3 p* .145288/.452159; S62/S65. Harness itself not rerun end-to-end by me (outputs read); crossing bracket values from its output JSON consistent with w4 exact rows at s=.61/.62.
- **Proof gaps:**
  - n=1 interval certificate uses algebraic A-vs-B branch classification + rational KKT grids (no symbolic Sturm over all supports; caveat acknowledged). No all-n proof, no global counterexample inside window.
- **Prior-art note:**
  - Phase0 harness extended phase1; consistent with w1/w2/w4.

### E1-12 — Weighted-C5 compliance: weighted-C5 strict gap C(C5,P)<lambda(C5,P) is NOT a proved route to Theta(C7)<theta (PV-CORR-WC5-01); carried as open separate question; phase-1 targets TRMI/EOH unaffected; no weighted-C5 work revived in phase1.

- **Pod/source:** E  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** COMPLIANCE CONFIRMED / PRIOR_ART (NOT A PROOF ROUTE CORRECTLY LABELLED)  |  **Auditor:** c7-v-w4
- **Claim:** Weighted-C5 compliance: weighted-C5 strict gap C(C5,P)<lambda(C5,P) is NOT a proved route to Theta(C7)<theta (PV-CORR-WC5-01); carried as open separate question; phase-1 targets TRMI/EOH unaffected; no weighted-C5 work revived in phase1.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/BLOCKER.md
  - runs/phase1/pod_e_entropy/LEDGER.md §3
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md
- **Laws checked:**
  - grepped all phase1 Pod E root/worker docs: B1 'open separate question; NOT a proved strict-branch route'; no claim of WC5->Theta(C7)<theta; TRMI/EOH unaffected.
- **Exact checks / receipts:**
  - Compliance confirmed in Pod E phase1 README/RESULTS/BLOCKER/LEDGER/member docs: 'Weighted-C5 strict gap is NOT a proved route ... Not part of phase-1 targets'. Phase0 correction recorded.
- **Proof gaps:**
  - Weighted-C5 gap itself open and independent; no route to C7 without new reduction.
- **Prior-art note:**
  - PV-CORR-WC5-01; Step-19 letter inequality; D2.

### E1-13 — Mixed-LM affineness unchanged: definition + concavity/chord/C5 identity proved; conditional affineness obstruction (L); DNN tight; decoupled covers refuted; missing all-d lemma M2; d=6 prediction alpha(C7^6)>=1121 (or >=1112 trivial UB) from (L) at d=6. No phase-1 new all-n proof; this is carried phase-0 secondary track, not revived.

- **Pod/source:** E  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART / CONDITIONAL (UNCHANGED; NO NEW PHASE1 RESULT)  |  **Auditor:** c7-v-w4
- **Claim:** Mixed-LM affineness unchanged: definition + concavity/chord/C5 identity proved; conditional affineness obstruction (L); DNN tight; decoupled covers refuted; missing all-d lemma M2; d=6 prediction alpha(C7^6)>=1121 (or >=1112 trivial UB) from (L) at d=6. No phase-1 new all-n proof; this is carried phase-0 secondary track, not revived.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/LEDGER.md §3
  - runs/phase1/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - phase1 docs list mixed-LM under 'Phase-0 secondary tracks (not revived; status unchanged)'
- **Exact checks / receipts:**
  - Grepped phase1 Pod E for mixed-LM scripts/outputs: none; d=6 prediction traces to phase-0 Pod E w3 README/POD_REPORT. Conditional affineness remains conditional on unproved discrete convexity (L) for all d; no strict-gap lever even if proved.
- **Proof gaps:**
  - (L) all-d unproved; affineness gives equivalent reformulation only; d=6 prediction is conditional on (L) and is a finite falsifiable prediction, not an alpha bound. It must not be quoted as proved.
- **Prior-art note:**
  - Phase-0 Pod E w3 mixed-LM track; phase1 unchanged.

### E1-14 — Sharp constants/intervals/finite data: window TRMI min ratios n=1 .3093796 (u1), n=2 .1636008 (s=3/5), n=3 .1452883 (p*), n=4 .1636008; EOH n=1 .6800359 (.56), n=2 .4688713, n=3 .4521595, n=4 .4688713; beta=1/7 still holds window data; EOH margin only .48%; TRMI local p*-branch crosses 1/8 ~s=.615-.6175 (n=3), S16 n=2 ~.6595; EOH S20 crosses at .612057; n=1 extended [u1,1) minima .1664687/.4812118; s=1 crystals TRMI fails (Δ=0,Iq=ln alpha_n>0), EOH degenerate; s=.62-.70 local KKT EOH fails; certified-global fails >=.70.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID FINITE DATA (LAB; CONDITIONAL CONSTANTS; NO THETA BOUND)  |  **Auditor:** c7-v-w4
- **Claim:** Sharp constants/intervals/finite data: window TRMI min ratios n=1 .3093796 (u1), n=2 .1636008 (s=3/5), n=3 .1452883 (p*), n=4 .1636008; EOH n=1 .6800359 (.56), n=2 .4688713, n=3 .4521595, n=4 .4688713; beta=1/7 still holds window data; EOH margin only .48%; TRMI local p*-branch crosses 1/8 ~s=.615-.6175 (n=3), S16 n=2 ~.6595; EOH S20 crosses at .612057; n=1 extended [u1,1) minima .1664687/.4812118; s=1 crystals TRMI fails (Δ=0,Iq=ln alpha_n>0), EOH degenerate; s=.62-.70 local KKT EOH fails; certified-global fails >=.70.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §0(4),§2.2,§2.3
  - runs/phase1/pod_e_entropy/members/c7-e-w1/outputs/{local_kkt_scan,conditional_bound}.json
  - runs/phase1/pod_e_entropy/members/c7-pod-e/outputs/lead_phase1_sharp.json
- **Laws checked:**
  - exact finite ratios; local branch continuation numeric; data-sharp constants conditional on global optimality
- **Exact checks / receipts:**
  - All exact ratios in table independently reproduced for n=1,2,3 and crystal; n=4 product ratio equals factor p2 ratio .163601/.468871 ✓. beta=1/7 margin at p* = .1452883-.142857=.002431; EOH margin .4521595-.45=.002159. Sharp constants are finite-data statements only.
- **Proof gaps:**
  - Sharpness only if p* global (open); local branches numeric & not global; constants beta,c cannot be claimed optimal/necessary.
- **Prior-art note:**
  - Phase0 sharp values; phase1 adds interval/crossing/local scan data.

### E1-15 — Overall Pod E phase1 verdict: no all-n proof of TRMI(1/8) or EOH(9/20,1/2); no global counterexample inside stated windows at n=3/4; certified-global counterexamples only outside windows (n=2 crystals s>=.70; s=1 crystals); missing M-TRMI*/M-EOH* plus non-crystallinity; p* global optimality open; no Theta(C7) bound claimed; corridor unchanged.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / OPEN (HONEST PHASE-1 RESULT; NO COMPLETE PROOF)  |  **Auditor:** c7-v-w4
- **Claim:** Overall Pod E phase1 verdict: no all-n proof of TRMI(1/8) or EOH(9/20,1/2); no global counterexample inside stated windows at n=3/4; certified-global counterexamples only outside windows (n=2 crystals s>=.70; s=1 crystals); missing M-TRMI*/M-EOH* plus non-crystallinity; p* global optimality open; no Theta(C7) bound claimed; corridor unchanged.
- **Evidence files:**
  - runs/phase1/pod_e_entropy/PHASE1_RESULTS.md §0(1)(2),§5
  - runs/phase1/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - all claims checked above
- **Exact checks / receipts:**
  - Consistent with all outputs audited; no claim of complete proof; weighted-C5 relabelled not-a-proof-route; mixed-LM unchanged conditional; finite numbers labelled.
- **Proof gaps:**
  - M-TRMI*, M-EOH*, non-crystallinity, global optimality at n=2 s<1 / n=3 p* / n>=4 all open.
- **Prior-art note:**
  - Phase0 candidates improved/corrected.

### P1-PODA-PHASE1 — Phase-1 Pod A content arrived 13:24-13:39 ET: w4 G_p block-circulant/global/weighted/DE/seeded searches + clique certificate + lower bounds; w2 symmetric PSD sign-rank floors + lower/lift rate + prior-art audit; w1/w5 exact clique cover C7^3=49 + block-simplex lift r_+(C7^4)<=146 + truncation probe; lead heuristic 59-cover, spectral relaxation, d=2 general search. Root README/OBJECT/CALIBRATION/LEDGER/BLOCKER/POD_REPORT absent at final poll (only STATUS.md).

- **Pod/source:** Pod A phase1 directory status  |  **Verdict class:** **OTHER**  |  **Raw verdict:** CONTENT ARRIVED AND AUDITED; NO COMPLETE PROOF, NO NEW SUB-THETA CANDIDATE; ROOT SYNTHESIS DOCS NOT PRESENT AT FINAL POLL  |  **Auditor:** c7-v-w5
- **Claim:** Phase-1 Pod A content arrived 13:24-13:39 ET: w4 G_p block-circulant/global/weighted/DE/seeded searches + clique certificate + lower bounds; w2 symmetric PSD sign-rank floors + lower/lift rate + prior-art audit; w1/w5 exact clique cover C7^3=49 + block-simplex lift r_+(C7^4)<=146 + truncation probe; lead heuristic 59-cover, spectral relaxation, d=2 general search. Root README/OBJECT/CALIBRATION/LEDGER/BLOCKER/POD_REPORT absent at final poll (only STATUS.md).
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/STATUS.md
  - runs/phase1/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/
- **Laws checked:**
  - content
- **Exact checks / receipts:**
  - poll log outputs/pod_a_poll.log; independent receipts outputs/audit_pod_a_phase1.txt, sym_bounds_phase1.txt, witness_c74_check.txt, gp_phase1.txt
- **Proof gaps:**
  - G_p(C7)<theta or >=theta unresolved; Theta_box power law open; root docs to be written by Pod A
- **Prior-art note:**
  - Theta_box prior Stage27 S3; rank24 prior claim refuted; G_p no exact duplicate; w2 prior_art_audit confirms prior-art
- **Notes:**
  - new valid finite results: bar chi(C7^2)=14, bar chi(C7^3)=49, r_+(C7^4)<=146 (Phi<=147 root3.482>theta), symmetric floors 16/74/448; all G_p searches >theta; Stage27 rank-24 claim REFUTED; no new sub-theta object; spectral relaxation numerical only

### P1-ERRATA-CARRIED — Phase-0 root-doc errata to check for fix in Phase 1: (1) OBJECT §0 law (M) homomorphism monotonicity direction; (2) integer-obstruction shorthand 'integer F>=alpha => F(C7)>=4' without alpha(C7^2)=10/Theta>3.25884; (3) W1-D entrywise-polynomial no-go listed as proved despite Lemma 4.3 proof gap; (4) W2-A coherent-configuration Delsarte scope beyond translation Schur rings unproved; (5) minrank(G27)=7 overclaim (rank of witness I-A=7 => <=7 only; alpha=6 => >=6); (6) sign-theta nonpos=1 normalization error.

- **Pod/source:** Phase-0 Pod A root docs (read-only check; phase1 root docs absent)  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM/DEFINITIONAL ERRORS CARRIED FROM PHASE0; PENDING FIX; NO NEW PHASE1 DOCS TO CHECK  |  **Auditor:** c7-v-w5
- **Claim:** Phase-0 root-doc errata to check for fix in Phase 1: (1) OBJECT §0 law (M) homomorphism monotonicity direction; (2) integer-obstruction shorthand 'integer F>=alpha => F(C7)>=4' without alpha(C7^2)=10/Theta>3.25884; (3) W1-D entrywise-polynomial no-go listed as proved despite Lemma 4.3 proof gap; (4) W2-A coherent-configuration Delsarte scope beyond translation Schur rings unproved; (5) minrank(G27)=7 overclaim (rank of witness I-A=7 => <=7 only; alpha=6 => >=6); (6) sign-theta nonpos=1 normalization error.
- **Evidence files:**
  - runs/phase0/pod_a_algebraic/OBJECT.md:19 (homomorphism law M still wrong in 13:07 update)
  - runs/phase0/pod_a_algebraic/LEDGER.md
  - runs/phase0/pod_a_algebraic/POD_REPORT.md
  - runs/phase0/pod_a_algebraic/BLOCKER.md
- **Laws checked:**
  - homomorphism_law
  - integer_obstruction
  - W1D
  - W2A
  - minrank_G27
- **Exact checks / receipts:**
  - phase0 receipts: runs/phase0/pod_v_verify/c7-v-w5/submission.json (23 candidates), README §5.17-5.18
  - phase1 root docs absent at 13:24; no fix to verify yet
- **Proof gaps:**
  - fix OBJECT law (M); replace integer shorthand; soften/repair W1-D lemma; restrict W2-A scope; cite minrank(G27)=7 lower bound or write <=7
- **Prior-art note:**
  - n/a
- **Notes:**
  - errata unresolved in phase-0 root docs; must be fixed before Phase-1 Pod A submission

### P1-PRIOR-ART — Archive FTS for Pod A objects and emerging Phase-1 acronyms; nearest prior and novelty status per object.

- **Pod/source:** Prior-art / novelty scan (all Phase-1 acronyms)  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART / NOVELTY RECORD  |  **Auditor:** c7-v-w5
- **Claim:** Archive FTS for Pod A objects and emerging Phase-1 acronyms; nearest prior and novelty status per object.
- **Evidence files:**
  - runs/phase1/pod_v_verify/c7-v-w5/scripts/prior_art_phase1.py
  - runs/phase1/pod_v_verify/c7-v-w5/outputs/prior_art_phase1.txt
- **Laws checked:**
  - n/a
- **Exact checks / receipts:**
  - Theta_box: PRIOR_ART Stage27 S3 exact lines/targets/witness recorded above
  - G_p: no exact duplicate; nearest W25.3 psi_p/cycle15/Li O_p/fractional Haemers
  - F_p: killed W25.3 duplicate
  - H_p: no exact duplicate; nearest Li O_p/gen11
  - R_PSD: no exact duplicate; FTS name collision with gen12/13 cosine R_PSD
  - Q-valuation: no archive hit; nearest char7_d1/R5
  - Phi_op/R: no direct hit; 10/3 overkill prior Stage18 Thm 3B.1
  - TRMI/EOH: zero archive hits (new names)
  - Qtilde: prior W1-TENSOR-03/stage11
  - VBP: prior external row-dependent record
- **Prior-art note:**
  - See PRIOR_ART dictionary in submission.json and outputs/prior_art_phase1.txt for exact paths/lines.
- **Notes:**
  - Theta_box novelty claim must be withdrawn (Stage27 prior); G_p novelty plausible only; TRMI/EOH names new in archive

### P1-W4-SEARCH — Phase-1 G_p search: block-circulant (Z7-Fourier) d=1..5,7; global Monte-Carlo d=2,3; PSD weighted fractional-clique-cover d=2; exact clique-representation certificate N_q^2=2N_q; lower/upper bounds table. Conclusion: no G_p value below theta; best rigorous upper (7/2)2^p; lower Theta corridor 3.25884; G_p>=H_f open.

- **Pod/source:** pod_a_algebraic/c7-a-w4 (Phase 1)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CALIBRATION / NEGATIVE SEARCH (NO STRICT IMPROVEMENT; NO SUB-THETA MATRIX); CLIQUE CERTIFICATE VALID FRAGMENT; WEIGHTED-CLIQUE OPTIMIZER SUBOPTIMAL (NOT A MATH REFUTATION)  |  **Auditor:** c7-v-w5
- **Claim:** Phase-1 G_p search: block-circulant (Z7-Fourier) d=1..5,7; global Monte-Carlo d=2,3; PSD weighted fractional-clique-cover d=2; exact clique-representation certificate N_q^2=2N_q; lower/upper bounds table. Conclusion: no G_p value below theta; best rigorous upper (7/2)2^p; lower Theta corridor 3.25884; G_p>=H_f open.
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/gp_blockcirculant.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_blockcirculant.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/gp_global_scan.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_global_scan.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/gp_weighted_cliques.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_weighted_cliques.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_blockcirculant_d7.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/scripts/certify_clique_rep.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/clique_rep_certificate.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/outputs/gp_lower_bounds.json
- **Laws checked:**
  - block_circulant
  - global_scan
  - weighted_cliques
  - clique_cert
- **Exact checks / receipts:**
  - outputs/audit_pod_a_phase1.txt section C: block-circulant symbol identity max diff 8.88e-16 (d=2,3); clique seed rank7 sigma all 2, profile=3.5*2^p to 8.88e-16; reported bests: d1 5.0632(p=.05), d2 3.512151(p=.005), d3 5.8150(p=.5), d4 6.0236(p=.5), d5 6.0509(p=.5), all > theta; d7 JSON values 6.011-6.835 > theta
  - outputs/audit_pod_a_phase1.txt section B: gp_global_scan top candidate d=2 reconstructed from x: diag_dev 0, nonedge_max 0, rank7, profile min 3.512637 at p=.005 (slightly worse than clique 3.512151); d=3 top candidate feasible rank21, min profile 6.885354 at p=.2; both > theta; no sub-theta sample
  - outputs/audit_pod_a_phase1.txt section D: gp_weighted_cliques PSD clique-cover d=2: clique-partition point is feasible in their polytope and has value 3.5*2^p (3.512151 at p=.005, 3.524344 at .01, 3.548858 at .02, 3.623427 at .05, 3.751207 at .1, 4.949747 at .5). Their reported best at p=.01 =4.020867, .02=4.041878, .05=4.105795, .1=4.257128 are WORSE than that feasible point by +0.48..+0.51: SLSQP missed the clique-partition vertex. Their README claim 'best values equal clique witness at every p' is inaccurate (it also prints '[worse]' in one example). All reported values still > theta; no improvement
  - outputs/audit_pod_a_phase1.txt: lead heuristic 59-box cover of C7^3 valid (343/343 covered, all boxes cliques, no clique violations)
  - gp_lower_bounds.json: rigorous lower 3.2588407547461085; rigorous upper clique 3.5*2^p; upper_above_theta true for all p in [.005,.95]; honest labels
  - clique_rep_certificate.json: N^2=2N, diag blocks I2, nonedges zero, symmetric, trace 2q, exact rank q for q=5,7 (I independently verified N feasible, rank q, sigma all 2 in gp_phase1/explicit_table)
  - late w4 outputs: diffev_gp d=2 values 7.303/.05, 8.186/.2, 10.417/.5 (worse); gp_seeded_basin: d2 witness unchanged (improved false), d4 witness values 5.274/.02, 5.375/.1, 5.655/.3, 5.975/.5 (worse than d2 clique); lead gp_d2_general_search.json: 61 real d=2 starts per p, best = clique 3.5*2^p exactly at p=.005,.01,.02,.05,.1,.2,.3,.5, below_theta false
- **Proof gaps:**
  - G_p(C7)>=theta or G_p>=H_f still open; no dual bound >=theta
- **Prior-art note:**
  - No exact G_p duplicate; nearest W25.3 psi_p d=1, cycle15, Li O_p, fractional Haemers; block-circulant/PSD-clique searches new but all above theta.
- **Notes:**
  - all Phase-1 w4 G_p searches (block-circulant d<=7, general d=2,3 Monte Carlo/DE, PSD weighted cliques d=2) fail to find any explicit matrix below theta or below clique profile; best rigorous upper remains (7/2)2^p; no new record
  - weighted-clique optimizer is unreliable (misses feasible clique point at most p); its outputs cannot be used as infimum evidence beyond being valid upper bounds; all > theta
  - exact clique-representation certificate valid; w4 README corrected earlier naive n^p lower-bound error (7^p invalid for G_p)

### P1-W2-SYM — Symmetry-structured PSD sign-rank floors for r_+(C7^n) in wreath types: n=2 ->16, n=3->74, n=4->448. Also clique cover numbers q_b=bar chi(C7^b) and block-simplex lift rate rho=lim q_b^{1/b} in [3.5, sqrt14], hence lift gives >=3.5>theta (no sub-theta). Prior-art audit of Theta_box.

- **Pod/source:** pod_a_algebraic/c7-a-w2 (Phase 1)  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** VALID FRAGMENT/CALIBRATION + PRIOR-ART CORRECTION (REFUTES STAGE27 RANK-24 FLOOR CLAIM); NO STRICT IMPROVEMENT  |  **Auditor:** c7-v-w5
- **Claim:** Symmetry-structured PSD sign-rank floors for r_+(C7^n) in wreath types: n=2 ->16, n=3->74, n=4->448. Also clique cover numbers q_b=bar chi(C7^b) and block-simplex lift rate rho=lim q_b^{1/b} in [3.5, sqrt14], hence lift gives >=3.5>theta (no sub-theta). Prior-art audit of Theta_box.
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/agents/c7-a-w2/scripts/symmetric_bounds_c7_4.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w2/outputs/symmetric_bounds_c7_4.log
  - runs/phase1/pod_a_algebraic/agents/c7-a-w2/scripts/lower_bounds_and_lift_rate.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w2/scripts/prior_art_audit.py
- **Laws checked:**
  - symmetric_MILP
  - lower_bounds
- **Exact checks / receipts:**
  - outputs/sym_bounds_phase1.txt: independent type-kernel MILP n=2: R=15 delta=-0.02644 (infeasible), R=16 delta=+0.029607 feasible, support types {(0,1,1,0):N=8, (0,2,0,0):N=4, (1,1,0,0):N=4}, rank sum 16; explicit 49x49 Gram: diag 1.0000000004, lambda_min -6.1e-15, rank 16, max nonedge -0.02960736 strict, min nonedge -0.434
  - independent n=3: R=73 delta=-0.01806, R=74 delta=+0.004325 feasible rank sum74; n=4: R=448 delta=+0.000545 feasible rank sum448 (w2 log; my independent n=4 run not completed beyond R=448 feasible; symmetric roots 16^{1/2}=4, 74^{1/3}=4.198, 448^{1/4}=4.6 all >> theta)
  - IMPORTANT: rank-16 n=2 witness is invariant under D7 wr S2 (f(g) depends only on coordinate absolute differences, the defining wreath-type condition), hence invariant under D7 x D7. It is PSD, diag>0, strictly negative on all nonedges of C7^2, rank16. This REFUTES Stage-27 Thm 3.2(1) (spectrum_proposals.md:287: 'Every D7 x D7-invariant PSD matrix X on C7^2 with X_xy<0 on all non-edges has rank 24'). Minimum over symmetry class is 16 (not 24); 24 is only the rank of the canonical M2, not a floor
  - w2 lower_bounds log: b=2 cover=14; q1=4, q2=14; rho lower 3.5; lift rate >=3.5>theta; q3 exact 49 (from w1/w5) gives rho<=49^{1/3}=3.659
- **Proof gaps:**
  - w2 n=4 sign-flip class output may still be running; not needed for conclusions
- **Prior-art note:**
  - Stage27 Thm3.2(1) rank-24 floor now REFUTED by independent rank-16 witness; other Stage27 factorized-wall conclusions unaffected. w2 prior_art_audit.py also concludes Theta_box prior art.
- **Notes:**
  - symmetric-class floors valid and huge -> no sub-theta route (indeed symmetric restriction hurts: global r_+(C7^2)<=10 <16)
  - Stage27 prior claim of D7xD7-invariant floor 24 REFUTED by explicit rank-16 symmetric Gram; prior '24->14->10' floor narrative corrected
  - block-simplex lift rate >=3.5>theta: this factorized lift can never prove Theta_box<theta (consistent Stage27 factorized wall)

### P1-W1-COVER-LIFT — Exact clique cover numbers: bar chi(C7^2)=14, bar chi(C7^3)=49 (LP with slice cuts lower 49 + explicit 49-box cover). Block-simplex lift: r_+(C7^4)<=3*49-1=146 via explicit integer strict Gram V (2401x146), so Phi_box(C7^4)<=147, fourth root 3.4820>theta. Naive rank truncation k=107..115 fails strict negativity. Target r_+(C7^4)<=120 not reached.

- **Pod/source:** pod_a_algebraic/c7-a-w1 and c7-a-w5 (Phase 1)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENTS / NEGATIVE RESULT: EXACT FINITE CLIQUE-COVER NUMBERS AND R_+(C7^4)<=146 CONFIRMED; NO SUB-THETA BOUND; TARGET<=120 UNATTAINABLE BY THIS LIFT  |  **Auditor:** c7-v-w5
- **Claim:** Exact clique cover numbers: bar chi(C7^2)=14, bar chi(C7^3)=49 (LP with slice cuts lower 49 + explicit 49-box cover). Block-simplex lift: r_+(C7^4)<=3*49-1=146 via explicit integer strict Gram V (2401x146), so Phi_box(C7^4)<=147, fourth root 3.4820>theta. Naive rank truncation k=107..115 fails strict negativity. Target r_+(C7^4)<=120 not reached.
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/agents/c7-a-w1/scripts/01_clique_cover_c7_3.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/01_clique_cover_c7_3.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w1/scripts/02_lift_C7_4.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/02_lift_C7_4.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w1/scripts/03_truncation_probe.py
  - runs/phase1/pod_a_algebraic/agents/c7-a-w5/outputs/clique_cover_c73.json
  - runs/phase1/pod_a_algebraic/agents/c7-a-w1/outputs/witness_C7_4_rank146.npy
- **Laws checked:**
  - clique_cover
  - lift
- **Exact checks / receipts:**
  - independent verification of w5 49-box cover: boxes=49, covered343/343, box sizes8, clique violations0, each box meets at most2 slices in every coordinate
  - independent verification of w1 witness_C7_4_rank146.npy (outputs/witness_c74_check.txt): shape(2401,146) int32, mod rank 146 at 1e9+7 and 1e9+9; full Gram V V^T: diag min 99993674 max 100009372, 5,570,320 nonedge pairs, max nonedge Gram -1.0 (<0 strict), min -90099952, numeric rank146 smin45.44 -> r_+(C7^4)<=146 valid
  - Phi_box(C7^4)<=147; fourth root 147^{1/4}=3.482005 > theta=3.317667; beats_theta False
  - target r_+(C7^4)<=120 is IMPOSSIBLE via this lift: any clique cover has m>=bar chi(C7^3)>=ceil((7/2)^3)=43 (actual 49), formula rank=3m-1 >=128>120; achieved 3*49-1=146
  - 03_truncation_probe: truncating 146-dim lift to k=107,108,110,112,115 gives max nonedge raw positive (+486..+545; normalized ~5e-6) -> strict negativity lost; no rank reduction
  - 04_optimize_truncated.py (k=120): stages beta up to 2e6 keep max_nonedge positive (min 5.72e-6 at stage 3, never <0); script then crashed TypeError log(...,flush=True); opt_V_C7_4_k120.npy saved but NOT strict -> no r_+(C7^4)<=120 witness
- **Proof gaps:**
  - clique cover LP with slice cuts gives lower 49; explicit cover attains; both verified. r_+(C7^4) lower is alpha-1=107, so interval [107,146], root interval [108^{1/4},147^{1/4}]=[3.223,3.482] (not below theta)
- **Prior-art note:**
  - Stage18 block-simplex lift V41 gave Phi_box(C7^3)<=42; present n=4 lift is same construction with exact bar chi(C7^3)=49 -> Phi<=147, confirming Stage27/my prediction it cannot reach sqrt11 at n=4. w5 block_simplex_lift_c74.py crashed (rational_simplex assertion) but w1 lift independently verified by me.
- **Notes:**
  - new exact finite calibration bar chi(C7^2)=14, bar chi(C7^3)=49 (both w1 LP+cover and w5 independent MILP/cover agree)
  - new finite upper r_+(C7^4)<=146 (Phi<=147) but fourth root 3.482>theta; NOT a Theta/Theta_box improvement; cannot reach prior target <=120 by fractional lower bound
  - lift route rate (q_b^{1/b}) >=3.5>theta (see P1-W2-SYM); factorized wall confirmed

### P1-LEAD-GP-RELAX — Abstract singular/eigenvalue relaxation lower bounds for G_p(C7): variables x_i (singular values), constraints sum x=7d (PSD; or >=7d), product top3d>=1, rank>=ceil(3.5d), PSD x in [0,3]; minimize sum x_i^p/d via SLSQP; output psd_lb/general_lb. Also direct real d=2 general optimization script (output gp_d2_general_search.json appears later).

- **Pod/source:** pod_a_algebraic/lead (Phase 1)  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CONDITIONAL/NUMERICAL ONLY; OVERCLAIM IF PSD_LB/GENERAL_LB PRESENTED AS RIGOROUS LOWER BOUNDS  |  **Auditor:** c7-v-w5
- **Claim:** Abstract singular/eigenvalue relaxation lower bounds for G_p(C7): variables x_i (singular values), constraints sum x=7d (PSD; or >=7d), product top3d>=1, rank>=ceil(3.5d), PSD x in [0,3]; minimize sum x_i^p/d via SLSQP; output psd_lb/general_lb. Also direct real d=2 general optimization script (output gp_d2_general_search.json appears later).
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/agents/lead/scripts/gp_spectral_relax.py
  - runs/phase1/pod_a_algebraic/agents/lead/outputs/gp_spectral_relax.json
  - runs/phase1/pod_a_algebraic/agents/lead/scripts/gp_d2_search.py
- **Laws checked:**
  - relaxation_constraints
  - numerics
- **Exact checks / receipts:**
  - outputs/gp_spectral_relax.json: many entries 1e9 (optimizer failures, e.g. psd d1 p=.7, general d1 p=.7); finite PSD min ~4.0, general min ~3.732; all >theta but purely numerical; no witness x saved in JSON
  - relaxation allows sub-theta infimum at p=.1 as shown by x=(5,1,1,eps), d=1 (constraints sum>=7, prod top3>=1, rank>=4); hence relaxation is too weak to prove G_p>=theta; lead's numeric values overestimate it
  - gp_d2_search.py: not evaluated/output absent at audit time; direct real d=2 search framework valid but results need independent verification
- **Proof gaps:**
  - global optimization/certification of relaxation; relaxation not strong enough at small p; no saved feasible vectors
- **Prior-art note:**
  - n/a; abstract spectral relaxation to G_p, no new proof.
- **Notes:**
  - do NOT use gp_spectral_relax values as rigorous lower bounds; they are heuristic solver outputs; relaxation constraints valid but nonconvex + nonsmooth optimization and relaxation itself permissive at small p
  - all finite entries >theta is consistent with no sub-theta witness but not a proof

### P1-LEAD-CLAIM-ERRATA — Check Phase-1 statements for overclaims/typos: w4 README claims weighted-clique best equals clique witness at every p; w4 README corrects 7^p invalid lower bound; STATUS ack Theta_box prior art.

- **Pod/source:** pod_a_algebraic/lead & w4 Phase-1 docs  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CONDITIONAL / MINOR OVERCLAIM IN W4 README; NUMERICAL CONCLUSIONS UNCHANGED  |  **Auditor:** c7-v-w5
- **Claim:** Check Phase-1 statements for overclaims/typos: w4 README claims weighted-clique best equals clique witness at every p; w4 README corrects 7^p invalid lower bound; STATUS ack Theta_box prior art.
- **Evidence files:**
  - runs/phase1/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase1/pod_a_algebraic/STATUS.md
  - runs/phase1/pod_a_algebraic/agents/lead/README.md (if appears)
- **Laws checked:**
  - w4_weighted_claim
  - w4_7p_note
  - STATUS_prior_art_ack
- **Exact checks / receipts:**
  - outputs/audit_pod_a_phase1.txt section D for exact values
  - see corrected outputs/gp_phase1.txt
- **Proof gaps:**
  - fix w4 README sentence; replace any n^p lower bound wording
- **Prior-art note:**
  - n/a
- **Notes:**
  - w4 README one false summary sentence (weighted-clique best equals clique at every p) must be corrected; all values still upper bounds >theta
  - Self-correction recorded: G_p lower bounds using 5^p/7^p for p<1 are invalid; phase-1 table now uses sqrt5 (C5), max(sqrt10,33^(1/3),3.25884) (C7)

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (20 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_h2_monotonicity/README.md`, `pod_s_spectral/w1_h2_monotonicity/outputs/summary.json`, `pod_s_spectral/w1_h2_monotonicity/submission.md`, `pod_s_spectral/w2_h3_submultiplicativity/README.md`, `pod_s_spectral/w2_h3_submultiplicativity/submission.md`, `pod_s_spectral/w3_asymptotics_theta/README.md`, `pod_s_spectral/w3_asymptotics_theta/outputs/01_rho2_calibration.json`, `pod_s_spectral/w3_asymptotics_theta/submission.md`, `pod_s_spectral/w4_alternative_closure/README.md`, `pod_s_spectral/w4_alternative_closure/outputs/closure_ledger.json`, `pod_s_spectral/w4_alternative_closure/submission.md`, `pod_s_spectral/w5_certification/README.md`, `pod_s_spectral/w5_certification/submission.md`
- **pod_t_tensor** (17 candidate-bearing docs): `pod_t_tensor/BLOCKER.md`, `pod_t_tensor/COMMON_BRIEF_P1.md`, `pod_t_tensor/LEDGER.md`, `pod_t_tensor/agents/c7-pod-t/README.md`, `pod_t_tensor/agents/c7-pod-t/submission.json`, `pod_t_tensor/agents/c7-t-w1/README.md`, `pod_t_tensor/agents/c7-t-w1/submission.json`, `pod_t_tensor/agents/c7-t-w2/README.md`, `pod_t_tensor/agents/c7-t-w2/submission.json`, `pod_t_tensor/agents/c7-t-w3/README.md`, `pod_t_tensor/agents/c7-t-w3/submission.json`, `pod_t_tensor/agents/c7-t-w4/README.md`, `pod_t_tensor/agents/c7-t-w4/outputs/sparse_candidates.json`, `pod_t_tensor/agents/c7-t-w4/submission.json`, `pod_t_tensor/agents/c7-t-w5/CLAIM_LEDGER_P1.md`, `pod_t_tensor/agents/c7-t-w5/README.md`, `pod_t_tensor/agents/c7-t-w5/submission.json`
- **pod_l_lower** (20 candidate-bearing docs): `pod_l_lower/BLOCKER.md`, `pod_l_lower/LEDGER.md`, `pod_l_lower/POD_REPORT.json`, `pod_l_lower/POD_REPORT.md`, `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/outputs/calibration.txt`, `pod_l_lower/members/c7-l-w1/outputs/summary.txt`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/outputs/phase1_summary.json`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/outputs/tight_candidates.json`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (19 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE1_BRIEF.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase0.md`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase0.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (16 candidate-bearing docs): `pod_a_algebraic/PHASE1_BLOCKER.md`, `pod_a_algebraic/PHASE1_LEDGER.md`, `pod_a_algebraic/POD_REPORT.json`, `pod_a_algebraic/POD_REPORT.md`, `pod_a_algebraic/agents/c7-a-w1/README.md`, `pod_a_algebraic/agents/c7-a-w1/submission.json`, `pod_a_algebraic/agents/c7-a-w2/README.md`, `pod_a_algebraic/agents/c7-a-w2/submission.json`, `pod_a_algebraic/agents/c7-a-w3/README.md`, `pod_a_algebraic/agents/c7-a-w3/submission.json`, `pod_a_algebraic/agents/c7-a-w4/README.md`, `pod_a_algebraic/agents/c7-a-w4/submission.json`, `pod_a_algebraic/agents/c7-a-w5/README.md`, `pod_a_algebraic/agents/c7-a-w5/submission.json`, `pod_a_algebraic/agents/lead/README.md`, `pod_a_algebraic/agents/lead/submission.json`

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


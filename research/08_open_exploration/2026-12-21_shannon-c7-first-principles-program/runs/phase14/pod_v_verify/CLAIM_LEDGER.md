# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T22:29:31+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **37**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=4, `OTHER`=1, `OVERCLAIM`=2, `PRIOR_ART`=2, `PROVED_FRAGMENT`=5, `REFUTED`=2, `VALID_FRAGMENT`=20.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P14-CAL-01 — Phase-14 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase14 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase14/pod_v_verify/lead/outputs/pod_v_harness_p14.json
  - runs/phase14/pod_v_verify/lead/outputs/check_pod_l_constants_p14.json
  - runs/phase14/pod_v_verify/lead/outputs/check_msquad47_p14.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P14-STATE — Phase-14 starting state: no complete proof; m4 alpha five exact + deg68 in {14,15}; alpha(C7^4)=108 NOT exact; m5 12/14 theta-tight numeric, alpha only ILS lower, no theta-tightness proof; m6 H3+H3 alpha21/theta27.2145=.7716 low; alpha(Q_H²)=21 finite carried; theta-tightness open; CE diagonal-atom positivity refuted; Gibbs dual upper-bound wrong direction; Fourier-width refuted all n; true entropy floors open; n2 global open; corridor unchanged

- **Pod/source:** carried Phase-13 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-14 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-13 post-audit state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. m4 theta-tight quotient reps eight orbits total; six Lovasz theta-tight alpha: (1,1,2,3)=15 exact,(0,1,2,3)=14 exact,(1,1,2,2)=14 exact,(1,1,1,3)=15 exact,(1,1,1,2)=15 exact, (0,1,1,2) deg68 alpha in {14,15} exact value open; non-tight (0,0,1,2)=10 exact,(0,1,1,3)=14 exact. Direct MILPs independent of alpha(C7^4); alpha(C7^4)=108 NOT exact authority108<=alpha<=112 (Lean114) never used as upper; invalid lead alpha1113=343 and w1 initial alpha=0 excluded. alpha(Q_H^2)<=theta^2=299.548039152=>299; target>=300 impossible if theta correct; product baseline196/225; no new Q_H^2 set; theta-tightness OPEN all six; lifts15->105 rate3.201085873,14->98 rate3.146346284 below carried lower3.258840745. m5:2801 lines,121 bad,2680 admissible,14 orbits; Q_H2401 vertices degrees188-242; target theta^5/7=57.42037978586719; 12/14 theta-tight numerically (LP tolerance1e-8/maxdev1.5e-9), non-tight R00(0,0,0,1,2)deg188 theta36.517283269(=theta^3),R05(0,0,1,1,3)deg224 theta54.996518237; theta numeric only; theta' m5 not obtained; alpha ILS lower28-38 verified, upper floor theta36/54/57; exact alpha open all14; ratios<=.7668; no m5 alpha(Q_H^2); no theta-tightness proof. m6/2D: general lift valid; H3+H3 target theta^6/49=27.214530150, alpha=21 exact carried, ratio.7716 low; H2+H4 theta17.307<target; K49xC7^2 ratio.9085 close1 but theta11.0069 far below target27.2145; no promising candidate. Carried exact finite alpha(Q_H^2)=21 (four independent kInfeasible runs; alpha(G')=20; no22-set); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family/no strict multiplicative upper below theta(Q); one-way implication only. CE diagonal-atom positivity refuted Phase11 at exact uniform u1 n>=2 (not true gap refutation); Gibbs variational dual D_f=H+KL>=H is UPPER bound/wrong direction; Fourier-width lemma H2(q)<=(n/3)ln7 refuted all n via p1^tensor n; true entropy gap/weakTRMI/collision/PZ open/unrefuted no proof/no certified-global counterexample. n2 rational B&B reported global LB1/16 invalid true0; Phase11 rational all-window lower m_rat=.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e-5/3.11e-4/4.92e-4. H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open; stationary theorem. Phase-14 focus: audit sequential row-entropy calculations and m4 Q_H^2 code claims.
- **Evidence files:**
  - runs/phase13/pod_v_verify/PHASE13_VERIFICATION.md
  - PHASE13_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase13 open obligations carried; sequential row-entropy/m4 Q_H^2 code claims untested

### P14-RESULT-SEQ — Phase 14 sequential full-row entropy / scalar collision bound: R_phi positive at all tested points incl 76+21, min +.15249066 at H n3 u1 (c=.05083022); no R_phi<=0 counterexample; UNPROVED uniformly; no complete proof; 1-C bound fails at H (-.037884); R2 positive min +.081251; per-coordinate obstruction; product additivity; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID FINITE POSITIVE / OPEN UNPROVED (R_PHI>0 ALL TESTED INCL MIN+.15249066 H U1 C=.05083022; NO R_PHI<=0 COUNTEREXAMPLE; NO UNIFORM PROOF; R2 POSITIVE MIN+.081251; 1-C BOUND FAILS AT H -.037884; PER-COORDINATE OBSTRUCTION; PRODUCT ADDITIVITY EXACT) + NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-14 sequential row-entropy audit (w1,w3,w4,w5; Pod E lead/w1-w5): definitions natural logs at s; global minimizer p; m_n=p^T W_s^{tensor n} p; K_x(y)=p_y W_xy/m_n row-stochastic on support; q(x,y)=p_x K_x(y); conditional rows q_i(y_i|x,y_{<i}) 7-symbol; chain rule H(Y|X)=Σ_x p_x H(K_x)=Σ_i E H(q_i); H(p)−L_n=H(Y|X)−nΛ_n ln(1/s)=Σ_i E H(q_i)−nΛ_n ln(1/s); C_i=Σ_symbols q_i²∈[1/7,1]; φ(C)=minimum Shannon entropy over 7-symbol distributions with collision C (two-valued minimizers, enumerate m≤7,k; φ≥−ln C≥1−C; H(q_i)≥φ(C_i)); R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s). If R_phi≥c n>0 uniformly then H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; no unconditional. RESULTS: R_phi POSITIVE at every tested point; no R_phi≤0 counterexample found; UNPROVED uniformly, no all-n proof. Min R_phi=+.15249066 at H n3 u1 (Ephi.60252771,target.45003705,EH.74407168,gap.29403464,loss.14154397; c=R_phi/n=.05083022). H n3 s=.6 +.19729846; H×H n6 +.30498133 (=2R H); H³ +.45747199; H^{tensor m}=m*.15249066>0; p1 +.32795693; p2 +.43168535; p1² +.65591386; p1³ +.98387080; p1⊗p2 +.75964228; uniform n1/n2/n3 +.73993289/+1.47986578/+2.21979867; p1⁴+1.31182773;p1⁵+1.639785;p1⁶+1.967742;p2²+.86337070;p2³+1.295056;p1²⊗p2+1.08759921;p1²⊗p2²+1.519285;S62+.40748063; S65 corrected +.43965000 (m=.02876547253323668,Ephi.70813756,target.26848756,EH.71163395,gap.44999536); p*+.48309750; S20+.35922273; S20²+.71844545; n1 BranchA+.32912720; Kperp n4+.94504581. Pod E w2 76 points any_R≤0 false min overall H u1; n2 30 random LP vertices+10 mixtures,n3 15 random LP vertices+8 mixtures all positive; per-n min n1+.32795693,n2+.35922273(S20 s=.6),n3+.15249066. w4 21 points all positive; w1 19 rows positive; chain-rule residual ≤2e-15. Exact product/tensor additivity: q_{p⊗r}=q_p⊗q_r; conditional C_i sequence concatenates; R_phi additive (and R2), verified diffs~1e-15; p1^m Rphi=m*.32795693, H^m=m*.15249066>0 tested. R2 surrogate=ΣE[−ln C_i]−target positive tested min H u1 +.08125121 (c2.0270837); φ≥−lnC validated grid. BUT 1−C bound fails at H: Σ(1−E C_i)=.412153<target.450037 giving R1=−.03788423 even though true Rphi+.152491 ⇒ R1 too weak cannot prove. Structural per-coordinate obstruction: q_i support≤3, C_i≥1/3; −ln C_i≥g(p)=−ln(1−2p+2p²), but g(p)<p ln1/s for p>p* (.7629 at u1,.7899 at.6); at H u1 levels i=2,3 deterministic adjacent E_adj.254749,E_H0,C_i=1,φ=0 vs positive target; cost paid at level1 Ephi.602528; pointwise/per-coordinate proofs fail; cross-coordinate/prefix structure required. No all-n proof; no counterexample to Rphi positivity or true entropy gap. Wildcard survives tests only; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_v_verify/c7-v-w1/submission.json
  - runs/phase14/pod_v_verify/c7-v-w4/submission.json
  - runs/phase14/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w4/w5 independent conditional rows/phi values match lead: H u1 Rphi+.15249066,EH.74407168,target.45003705; p1+.32795693,p2+.43168535,uniform+.73993289/+1.47986578/+2.21979867; H×H+.30498133=2R(H); S65 corrected+.43965000
  - w2 76 points any_R<=0 false; w4 21 positive; chain residual<=2e-15; R2+.081251; R1-.037884; per-coordinate H levels2,3 deterministic
  - no proof/no counterexample; conditional Theta only
- **Proof gaps:**
  - Uniform positivity R_phi≥c n>0 all window global minimizers UNPROVED; no all-n proof; R2 positivity unproved; 1-C bound fails; per-coordinate deterministic levels; no counterexample; no Theta(C7) bound

### P14-RESULT-QH2 — Phase 14 m4 Q_H² code claims for G=Q_(1,1,2,3): product baseline 225 verified zero-conflict, lifts to11025 words C7^8; no code>=226 found; theta(G²)=299.548039152=>alpha(G²)<=299; Schrijver no improvement; row-fibre LP321.5625/MILP incumbent310 dual320 weak; exact alpha(G²) in [225,299] OPEN; no product-optimality proof; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE/NEGATIVE (G DEG80 ALPHA15 EXACT; PRODUCT225 ZERO-CONFLICT LIFTS11025; NO CODE>=226 FOUND; THETA(G²)=299.548⇒ALPHA(G²)<=299; SCHRIJVER NO IMPROVEMENT; ROW-FIBRE LP321.5625/MILP INCUMBENT310 DUAL320 WEAK; EXACT ALPHA(G²) IN[225,299] OPEN; NO PRODUCT-OPTIMALITY/THETA-TIGHTNESS PROOF) + NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-14 m4 Q_H² code audit (w1,w3,w4,w5; Pod S lead/w1-w5): G=Q_H rep(1,1,2,3): 343 vertices, degree80, edges13720 undirected, simple symmetric loopless regular; adjacency matches A_E_1123; alpha(G)=15 exact prior (witness15 conflicts0). G²=G⊠G 117649 vertices, degree6400. Product baseline: A×A subset G² size225; w1/w3/w4/w5 independently verify all25200 pairs 0 conflicts; best verified independent set remains225. H=<1,1,2,3> size7,H∩D4={0}; H² order49; preimage of independent set in G² is independent in C7^8 size49m; lift baseline225→49*225=11025 words (105²) verified zero-conflict in C7^8; targets226→11074,248→12152 NOT reached. No code of size≥226 found: Pod S w2 row-fibre ILS ~110s best225 found_gain false witness full product A×A; baseline saturated N_closed(A)=all343; all225 single-removal greedy refills none>225; random destroy-repair k1..8 none; neighbor counts outside A (328 vertices:1:2,2:52,3:115,4:82,5:50,6:19,7:7,8:1). w3 structural: full row15 forces adjacent rows empty (max independent dominating); sampled46 max independent sets G: private-neighbor rows form clique, max independent private subset≤1 ⇒ single-row reduction gain≤0 in samples; not exhaustive; no construction>225; no proof product optimal. No witness/claim ≥226/248/260/290; α(G²)≥300 impossible since θ(G²)=θ(G)²=17.307456172184565²=299.5480391520896<300 ⇒ α(G²)≤floor299. Upper bounds: θ(G)=θ′(G)=17.3074561721846 (w4 current corrected); tensor nonnegative optimal θ′ primal X_G⊗X_G feasible for θ′(G²) gives θ′(G²)=θ(G²)=θ²=299.548039152 ⇒ no Schrijver improvement; α(G²)≤299. Inertia(43705,73944,0), Hoffman20048 useless; α(C7^8) theta ceiling floorθ^8=14677 /49→299 same. Row-fibre clique relaxation: 14798 maximal cliques of G (sizes7:4851,8:2058,9:3430,10:1715,11:1029,12:686,13:686,16:343, clique number16); scalar m_x∈[0,15],Σ_{x∈C}m_x≤15; LP upper321.5625; HiGHS MILP120s kTimeLimit incumbent sum_m310 (m counts0:52,1:272,2:19; scalar relaxation incumbent NOT realizable row-fibre/code) dual upper320; both far above225/299 ⇒ no improvement/no proof product optimal. Exact α(G²) ∈[225,299] OPEN; no product-optimality proof; no theta-tightness Θ(Q_H)=θ(Q_H) proof/counterexample; finite2D gaps only. New lifts rates: 105 rate3.201085873<carried lower3.258840745; 11025 rate C7^8? 11025^{1/8}=3.201085873 same; no corridor movement. Carried alpha(Q_H²)=21 old Q3 exact finite; no new C7^8 code beyond11025; no finite-only Theta improvement. alpha(C7^4)=108 never upper authority108-112 Lean114. NO Theta(C7) bound; NO complete proof.
- **Evidence files:**
  - runs/phase14/pod_s_spectral/PHASE14_RESULTS.md
  - runs/phase14/pod_v_verify/c7-v-w1/submission.json
  - runs/phase14/pod_v_verify/c7-v-w3/submission.json
  - runs/phase14/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - w1/w3/w4/w5 graph343 degree80 edges13720 alpha15 witness0 conflicts product225 all25200 pairs0 conflicts lift49*225=11025 targets11074/12152 not reached
  - θ(G)=θ'=17.3074561721846; θ(G²)=299.548039152→α<=299; θ'(G²)=θ² no improvement; inertia43705/Hoffman20048; row-fibre14798 cliques LP321.5625 MILP inc310 dual320 not tight
  - search/structural negative not exhaustive; exact alpha(G²)[225,299] open
- **Proof gaps:**
  - Exact alpha(G²) open [225,299]; no code≥226; no product-optimality proof; theta-tightness open; finite gaps only; no Theta(C7) bound

### P14-W1-REPRO — w1 phase14 final: sequential R_phi positive all tested/unproved, per-coordinate obstruction; m4 Q_H² product225 best, alpha in[225,299] open; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (INDEPENDENT SEQUENTIAL RPHI PILOT/OBSTRUCTIONS; M4 Q_H² PRODUCT225/NO≥226/ALPHA[225,299] OPEN; ALPHA(C7^4)=108 NOT USED); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase14 final: 98 files; ALL_PHASE14_SELFTESTS_PASSED, PHASE14_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 a2f65e5ad2776a967eb93aa22a6998c4b92c7d78bc62d82a589aaa88d57da711 (94 files; mismatches[]). Answer NO complete proof; corridor unchanged. Alpha(C7^4)=108 never upper; authority108-112 Lean114. Sequential row-entropy: own independent implementation audit_row_entropy_phase14.py matches lead: p1 Rphi+.32795693,Ephi.46581743,target.13786050,EH.46623639,gap.32837590; p2+.43168535; p1²+.65591386;p1³+.98387080;p1⊗p2+.75964228; H u1 Ephi.60252771,target.45003705,Rphi+.15249066,EH.74407168,gap.29403464; H s=.6+.19729846; uniform n1/2/3+.73993289/+1.47986578/+2.21979867; chain residual≤2e-15; per-level H u1 E_C=[.58784718,1,1],Ephi=[.60252771,0,0]; p1/p1²/p1³ E_C=.70973728; p2 .73972229,.85066665. Pod E w2 76 points any_R≤0 false min+.15249066 H u1; w4 21 all positive (S65 w4 outlier .42944103 wrong support; correct .43965000 per w1/w2/w5); min; R2=ΣE[-ln C_i]-target positive min H+.081251; R1=ΣE[1-C_i]-target negative at H -.037884, too weak; per-coordinate deterministic H levels2,3 C=1 φ=0 vs positive target, level1 pays; no per-coordinate proof; Rphi additive tensor; no Rphi≤0 counterexample; unproved uniformly; no all-n proof; no TRMI proof. m4 Q_H²: G=A_E_1123 343v degree80 edges13720; alpha15 witness0 conflicts; product A×A225 all25200 pairs0 conflicts; H² lift49*225=11025; targets226→11074,248→12152 not reached; Pod S w2 search no gain best225 found_gain false; row-fibre14798 cliques LP321.5625/MILP120s incumbent310 dual320 above225/299 not tight; w3 46 sampled maxsets private independent≤1 single-row gain≤0 not proof; w4 theta=theta'=17.3074561721846; theta(G²)=299.548039152→α<=299; theta'(G²)=θ² no Schrijver improvement; S_size label discrepancy; exact α(G²)[225,299] open; no α≥260/290/300; no theta-tightness. Carried Phase13 m4 alpha valid (1123=15,0123=14,1122=14,1113=15,1112=15,0112∈{14,15},nontight0113=14,0012=10); alpha(Q_H²)=21 exact finite old Q3; alpha(C7^4)=108 not exact; Phase12 B&B LB0; no new proof/new Theta bound. Receipts outputs/row_entropy_phase14_audit.json,qh2_codes_phase14_audit.json,phase14_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase14/pod_v_verify/c7-v-w1/submission.json
  - runs/phase14/pod_v_verify/c7-v-w1/README.md
  - runs/phase14/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hasha2f65e5a...94 files; sequential Rphi values match; chain residual≤2e-15; R2+.081251/R1-.037884; product225 zero-conflict lift11025; alpha(G²)[225,299] open

### P14-CORR-REGISTER — Phase-14 corrections register

- **Pod/source:** V (phase14 corrections register)  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** CORRECTED/OPEN (SEQUENTIAL RPHI POSITIVE ALL TESTED/UNPROVED, NO COUNTEREXAMPLE; R2 POSITIVE BUT UNPROVED; R1 FAILS; S65 OUTLIER CORRECTED; M4 Q_H² PRODUCT225/NO≥226/ALPHA[225,299] OPEN; NO PROOF; NO THETA(C7) BOUND)  |  **Auditor:** lead
- **Claim:** Phase-14 corrections: (a) Pod E w4 S65 row Rphi=.42944103,m=.028770445614 is OUTLIER wrong support/weights; correct exact KKT S65 m=.02876547253323668,Rphi=+.43965000,Ephi.70813756,target.26848756,EH.71163395,gap.44999536; w1/w2/w5 exact agree; root flags w4 row do not cite. Min remains H u1+.15249066; all-positive unaffected. (b) Pod E w1 initial row audit transient Ephi=inf/target mismatch at17:26:11 corrected17:26:48-59 matches pilot; Pod S w4 initial draft S_size81 and theta'6797.59/19.8 buggy rejected by w5, replaced corrected theta=theta'17.3074561721846; residual S_size field81 vs degree80 typo (81 includes zero coset) not used. (c) Sequential results: R_phi positive tested 76+21+pilot, min+.15249066 at H u1 c=.05083022, no R_phi≤0 counterexample; unproved uniformly; R2=ΣE[-ln C_i]-target positive tested min+.081251; R1=1−C bound fails H −.037884; φ≥−lnC≥1−C; per-coordinate q_i support≤3,C_i≥1/3,g(p)<p ln1/s p>p*, H levels2,3 deterministic C=1,φ=0; cross-coordinate needed; Rphi additive on tensors; no all-n proof/no confidence promotion; conditional TRMI/Theta only. (d) m4 Q_H²: G343v deg80 edges13720 alpha15 exact; product225 zero-conflict lifts11025; no code≥226 found; search/structural not exhaustive; theta(G²)=299.548039152=>alpha≤299; Schrijver no improvement; row-fibre LP321.5625/MILP incumbent310(relaxation not realizable) dual320 both above225/299 not tight; exact alpha(G²)∈[225,299] OPEN; no product-optimality/theta-tightness proof; targets226/248/260/290 unreached;≥300 impossible. (e) Carried alpha(Q_H²)=21 exact finite old Q3; m4 phase13 alpha valid (five exact,0112∈{14,15}); alpha(C7^4)=108 NOT exact/never upper authority108-112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational m2 lower .0908519569864053 valid weak; n2 global open; K1 gaps; no Θ(C7) bound/corridor movement3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open. Phase14 dirs Pod E/S/V; no Pod A/L/T phase14. Pod E/S roots complete (PHASE14_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); w1/w3/w4/w5 submissions present; w2 submission absent at final ledger build (results covered via w1/w4/w5 and messages; w2 76-point search and Pod S search). Binary hygiene flags: Pod S w2/w3 wrote .npy/.npz binary outputs (ind_E_1123_ils.npy,maxsets_sample.npy etc), Pod E w3 maybe binary; not used as proof. no Pod V pycache. NO complete proof.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_s_spectral/PHASE14_RESULTS.md
  - runs/phase14/pod_v_verify/c7-v-w1/submission.json
  - runs/phase14/pod_v_verify/c7-v-w4/submission.json
  - runs/phase14/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - S65 corrected .43965000; Rphi min+.15249066 H; R2+.081251;R1-.037884; product225 zero-conflict lift11025; alpha(G²)[225,299] open; theta(G²)=299.548

### P14-SEQUENTIAL-CHAIN-AND-PHI-VALID — Sequential full-row conditional entropy/chain rule and exact scalar collision bound φ(C) valid; independent pilot reproduced; w5 PASS6/6

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** Definitions: at s, global minimizer p on F7^n, m=p^TW_s^{⊗n}p, K_x(y)=p_yW_xy/m (row sum1 on support), q(x,y)=p_xK_x(y). Sequential 7-symbol conditional row q_i(y_i|x,y_{<i})=Σ_{y_{>i}}K_x(y)/Σ_{y_{≥i}}K_x(y); chain rule H(Y|X)=Σ_i E H(q_i); H(p)−L_n=Σ_i E H(q_i)−nΛ_n ln(1/s) (natural logs), target nΛln(1/s)=E_q[a]ln(1/s). Verified independently and by w1/w2/w4/w5; residual≤7e−14 (my independent receipt outputs/151_seq_phi_pilot.txt matches pilot digits). φ(C)=min{H(r):r∈Δ7,Σr_j²=C} enumerated exactly by support m=1..7, k atoms at b>a, m−k at a: S=b−a=sqrt((mC−1)/(k(m−k))), a=(1−kS)/m, b=a+S, a≥0, plus uniform C=1/m; φ(1/7)=ln7, φ(.2)=ln5, φ(.5)=ln2, φ(1)=0; bounds φ(C)≥−ln C(H2)≥1−C. Verified enumeration matches our independent implementation and w5 241-pt grid. C_i=Σq_i², Eφ=ΣEφ(C_i), Rφ=Eφ−target, R2=ΣE[−lnC_i]−target, loss=EH−Eφ≥0. q_i support≤3 (y_i∈{x_i,x_i±1}) so C_i∈[1/3,1]. Chain identity E H(q_i)=EH=gap+target exact; no proof claim beyond identities/enumeration.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase14/pod_e_entropy/members/c7-e-w1/outputs/sequential_chain.json
  - runs/phase14/pod_e_entropy/members/c7-e-w5/README.md
  - runs/phase14/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase14_report.txt
- **Laws checked:**
  - K_x row stochastic on support; q_i conditional from prefix sums; chain rule; H−L=HYX−E_q[a]ln1/s; target=nΛln1/s
  - φ(C) exact minimization: entropy concave; extrema of Σr=1,Σr²=C at at most two distinct positive values; support enumeration m≤7,k; boundary a≥0/uniform cases; our independent formula verifies constraints
  - EH−Eφ=loss≥0 due φ≤H; Rφ≤EH−target=gap
- **Exact checks / receipts:**
  - MY outputs/151_seq_phi_pilot.txt independent: p1 Rφ+.3279569322,Eφ.4658174298,EH.4662363948,target.1378604976; p2+.4316853509,Eφ.6602042092,EH.6765293462; p1²+.6559138644; p1³+.9838707966; p1⊗p2+.7596422831; H u1+.1524906630,Eφ.6025277100,target.4500370470,EH.7440716824,gap.2940346354; H .6+.1972984574; uniform n1/2/3 +.7399328911/+1.4798657822/+2.2197986732
  - My φ enumeration: φ(1/7)=ln7,φ(.2)=ln5,φ(.3)=1.253510916,φ(.5)=ln2,φ(.8)=.352126806,φ(1)=0; matches w1/w5
  - w5 PASS6/6; w1/w2/w4 independent match pilot; w4 initial transient fixed before final
- **Proof gaps:**
  - Identities/enumeration valid; positivity uniformly unproved; no Θ proof.
- **Prior-art note:**
  - Phase11 CE; Phase14 w1/w2/w4/w5
- **Notes:**
  - Chain rule and φ valid; all tested Rφ positive but no uniform bound.

### P14-RPHI-PILOT-POSITIVE-SCALING — All requested pilot candidates have Rφ>0; minimum +.15249066 at H n3 u1 (c=.05083022); H×H +.30498132=2H; H^{⊗m}=m*.15249066; uniform; p1^m; Rφ/R2 additive under tensor products

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** All pilot Rφ>0: p1 n1 +.3279569322; p2 n2 +.4316853509; p1² n2 +.6559138644; p1³ n3 +.9838707966; p1⊗p2 n3 +.7596422831; H n3 u1 +.1524906630 (minimum; c=Rφ/n=.0508302210); H n3 s=.6 +.1972984574; uniform n1 +.7399328911,n2 +1.4798657822,n3 +2.2197986732. Eφ/target/EH/gap/loss table matches my receipt151 and w1/w2/w4/w5. Product factorization q_{p⊗r}=q_p⊗q_r; sequential C_i sequence concatenates; Rφ and R2 additive (not φ atomwise): H×H n6 Eφ1.20505542,target.90007410,Rφ+.30498132=2×H,EH1.48814336,gap.58806927,loss.28308794=2×H; H³ n9 +.45747199; H^{⊗m} Rφ=m*.15249066>0 all m≥1 (c=.05083022); p1⁴+1.31182773,p1⁵+1.63978465,p1⁶+1.96774159 (scaled); p2²+.86337070,p2³+1.29505605; p1²⊗p2 +1.08759921; p1²⊗p2² +1.51928456; H⊗p1 +.48044759; H⊗p2 positive. R2 values (w3): H u1 +.08125121 minimum, c2=.02708374; p1 .263963,p2 .311469,p1³ .791889,p1⊗p2 .575432,H .6 .166621,uniform n1/2/3 .703599/1.407199/2.110798,S62 .287901,S65 .315645,p* .343801,n2 S20 .262098 all positive. Tensor additivity mathematically valid (conditional coordinates split into blocks); extrapolated H^m uniform p1^m positive; no negative among products.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/LEDGER.md
  - runs/phase14/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase14/pod_e_entropy/members/c7-e-w3/outputs/01_sequential_phi.json
  - runs/phase14/pod_e_entropy/members/c7-e-w4/outputs/sequential_phi.json
  - runs/phase14/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase14_report.txt
- **Laws checked:**
  - Rφ=ΣEφ(C_i)−nΛln1/s; c=Rφ/n; R2 analog; tensor q factorization gives conditional sequence concatenation and additivity
  - H u1 is global at u1; uniform u1 global; Hdef s=.6 is non-global KKT (positive anyway); H×H/H³ products global u1; no negative
  - φ(C) not additive; Rφ additive because expectation over product blocks separates
- **Exact checks / receipts:**
  - MY receipt151 matches all pilot values; H×H scaling 2H; additive R2 values from w3 cases; w4 rows H/H×H etc; w5 PASS6/6
  - min Rφ H u1 .152490663 >0; c=.050830221; R2 min .08125121; c2=.02708374; H u1 1−C sum .412153 vs .450037 negative margin−.037884
- **Proof gaps:**
  - Positive only at tested candidates/products; no uniform bound for all global minimizers; no proof.
- **Prior-art note:**
  - Phase14 w1/w2/w3/w4/w5
- **Notes:**
  - Wildcard survives tested points; minimum H u1.

### P14-WIDER-CANDIDATES-POSITIVE-NEGATIVE-COVERAGE — Wider coverage: w2 76 points and w4 21 points all Rφ>0; S62 .40748063,S65 .43965000,p* .48309750,n2 S20 .35922273,S20² .71844545,branchA .32912720,K⊥n4 .94504581; w4 S65 outlier .42944103; evidence not proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Wider candidates all Rφ>0. w1/w2/w5/w3 exact S62 n3 .6 Rφ+.40748063(Eφ.66529914,target.25781851,EH.67685482,gap.41903631,loss.011556); **S65 correct +.43965000**(Eφ.70813756,target.26848756,EH.71848292,m=.02876547253,H=3.998574844); p* +.48309750(Eφ.68173771,target.19864022,EH.68701083); n2 S20 .6 +.35922273(Eφ.51237272,target.15314999,EH.51622035); S20² +.71844545; n1 BranchA .6 +.32912720; K⊥ n4 u1 +.94504581; Hdef .6 +.19729846. w2 76 points: pilot/products, 30 n2 random LP vertices+10 mixtures, 15 n3 LP vertices+8 mixtures, S62/S65/p*/S20; all positive any_R_le_0=False; min overall H u1 .15249066; at u1 all LP/mixture points lie in P_n global; s=.6 local KKT points are not certified global. w4 21 points all positive min H u1; **w4 S65 row Rφ=.42944103 is outlier with different H=3.992366,m=.02877044561,Eφ=.69711558; not known S65 (w1/w2/w3/w5 H=3.998574844,m=.02876547253,Eφ=.70813756); root flags do not cite**; w4 min/all-positive unaffected. w1 extra products p1⁴/p2²/etc positive. Search non-exhaustive; no uniform proof/certified global counterexample; genuinely no Rφ≤0 found.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase14/pod_e_entropy/members/c7-e-w2/outputs/01_rphi_search.json
  - runs/phase14/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase14/pod_e_entropy/members/c7-e-w1/outputs/sequential_chain.json
- **Laws checked:**
  - Rφ computed exact sequential conditionals for each candidate; positivity finite evidence only; non-global KKT/local S20 at s=.6 not global, but positive anyway
  - w2 LP vertices/mixtures at u1 global face; s>.6 S62/S65/p*/S20 local KKT non-global; does not establish uniform positivity
  - S65 outlier discrepancy documented; w1/w2/w3/w5 use known H=3.99857484,m=.02876547253; w4 uses different H=3.992366,m=.02877044561
- **Exact checks / receipts:**
  - MY receipt151 pilot; independent S65? w1/w3 values R .439650,Eφ .70813756,EH .71848292; w2 corrected values match; w4 S65 .429441,Eφ.69711558,EH.71163395, support65,H3.992366 differ
  - w2 corrected output: total76,any_R_le_0=False,min H .15249066295; earlier transient wrong values (.399 p2 etc) were overwritten17:26:45; final matches pilot
  - w4 21 rows all positive; initial transient huge Eφ corrected before final; min H .15249
- **Proof gaps:**
  - Finite negative coverage only; no uniform proof; non-global points positive do not imply global proof; w4 S65 mislabel/outlier.
- **Prior-art note:**
  - Phase14 w1/w2/w4
- **Notes:**
  - Wider coverage positive; w4 S65 outlier flagged by root; not used.

### P14-UNIFORM-POSITIVITY-OPEN-CONDITIONAL — No uniform proof of Rφ≥c n>0 or R2≥c n; simple 1−C bound fails at H (margin −.037884); exact φ and Rényi-2 pass tested but unproved; pointwise per-coordinate proof impossible (support≤3,C can1, H levels deterministic); conditional TRMI/Θ only

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Uniform positivity Rφ=ΣEφ(C_i)−nΛln1/s≥c n>0 for all window global minimizers is UNPROVED; likewise R2=ΣE[−lnC_i]−target≥c2 n. Root/w1/w3/w4/w5 honestly state missing lemma; no proof, no certified-global counterexample Rφ≤0. Simple φ(C)≥1−C fails at H: Σ(1−E C_i)=.412153<target .450037 margin−.037884. Exact φ passes all tested, min Rφ=.15249066 H u1 c≤.05083022; R2 passes all tested min .08125121 H c2≤.02708374. Obstructions: q_i support≤3, C_i≥1/3; C_i can equal1 at deterministic prefixes (H levels2,3 C=1,φ=0, level1 .602528 carries cost); H E_C=[.587847,1,1]; uniform .362994 constant; no pointwise per-coordinate proof; need global cross-coordinate/prefix structure. w3 notes g(p) bound fails for p>p*; caps c≤.05083(φ), c2≤.027084(−lnC). Conditional chain: if Rφ≥c n uniform ⇒ H−L=nΔ≥cn ⇒ Δ≥c ⇒ Iq/n≤L_n/n≤lnθ ⇒ TRMI(β=c/lnθ)>0 ⇒ conditional Θ<θ via phase7; H c gives β=.04239, R2 c2 β=.02258. All conditional/unproved; no unconditional Θ; corridor unchanged; no complete proof of Θ(C7).
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/LEDGER.md
  - runs/phase14/pod_e_entropy/BLOCKER.md
  - runs/phase14/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase14/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - Rφ≤EH−target=nΔ; if Rφ≥cn then nΔ≥cn; Iq≤L_n≤nlnθ using m_n(s)≥θ^{-n}; β=c/lnθ gives nΔ≥β Iq ⇒ TRMI(β) conditional; phase7 integration conditional only
  - φ≥−lnC≥1−C valid; 1−C weak at H; no uniform lower bound on ΣEφ or ΣE[−lnC] proved
  - q_i support≤3; C_i=1 deterministic; pointwise g bound fails for at least H/uniform; global prefix argument needed
- **Exact checks / receipts:**
  - MY receipt151: H E_C [.58784718,1,1], Eφ [.60252771,0,0], EH [.74407168,0,0], target .45003705; 1−sum EC=.41215282−.45003705=−.03788423 negative; Rφ positive; R2=.08125121
  - root/w3 R2 values; c=.05083022,c2=.02708374; beta c/lnθ=.05083022/1.19926189=.042384; c2/lnθ=.02708374/1.19926189=.022583
  - no proof/counterexample; w2 any_R_le_0 False; w4 all positive; root explicit unproved uniform; no unconditional Theta
- **Proof gaps:**
  - No uniform proof of Rφ/R2 positivity; simple bounds fail; pointwise impossible; no certified-global counterexample; no unconditional Θ.
- **Prior-art note:**
  - Phase7 conditional integration; Phase11 CE refutation; Phase14
- **Notes:**
  - Wildcard survives tests but unproved; conditional only.

### P14-SOLVER-ARTIFACT-AND-OUTLIER-AUDIT — w2 transient wrong sequential output fixed; w4 initial transient fixed; final w2/w4 match pilot; w4 S65 outlier .42944103 wrong/different support flagged; w5 PASS6/6; no unverified negative/proof artifact accepted

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Solver/artifact audit: (a) w2 `01_rphi_search.json` transient at17:26:27 gave wrong n≥2 sequential values (p2 EH .643309 vs .676529, Eφ .627725 vs .660204, R .399206 vs .431685; p1² .79714/.52070; uniform n2 .8112; wrong E_C levels) due prefix recursion bug; script updated17:26:41/output17:26:45 now corrected: p2 EH.676529,Eφ.660204,R.431685,EC[.7397,.8507], p1² etc match w1/w4/pilot; final total76 any_R_le_0=False min H .15249066. (b) w4 sequential_phi.json transient huge Eφ for p2/p1 (4.688e8 / .19686) corrected before final; final 21 rows match pilot, min H; no huge values. (c) w4 S65 row uses H3.992366,m.02877044561,support65,Rφ.42944103 vs known S65 H3.99857484,m.02876547253,Rφ.43965000 (w1/w2/w3/w5); outlier/wrong-different support flagged by root; do not cite w4 S65; min/all-positive unaffected. (d) w5 PTC harness PASS6/6; pilot reproduced ≤6e−6; chain residual≤5.4e−14; φ enumeration grid; w4 S65 outlier noted. (e) w3 analytic no README/submission but output cases consistent with w1; g(p) obstruction not independently deep-checked; root cites only as obstruction. No invalid negative candidate or proof accepted.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/members/c7-e-w2/scripts/01_rphi_search.py
  - runs/phase14/pod_e_entropy/members/c7-e-w2/outputs/01_rphi_search.json
  - runs/phase14/pod_e_entropy/members/c7-e-w4/outputs/sequential_phi.json
  - runs/phase14/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase14_report.txt
- **Laws checked:**
  - comparison against independent pilot/w1/w2/w3/w5 identifies transient vs final; final w2 fixed matches; w4 S65 mismatch real persistent outlier
  - w5 PASS; no proof/counterexample accepted
- **Exact checks / receipts:**
  - current w2: p2 Eφ.66020421 EH.67652935 R.43168535 EC[.739722,.850667]; p1² .93163486/.93247279/.65591386; uniform n2 2.09940523/2.11283598/1.47986578; total76,min .15249066
  - current w4 S65: Eφ.6971155757,R.4294410346,H3.9923660226,m.02877044561; w1/w2/w3 S65 Eφ.7081375616,R.4396500032,H3.9985748444,m.02876547253
  - w5 PASS6/6; my receipt151 independent pilot
- **Proof gaps:**
  - Transient artifacts corrected; S65 label outlier; no uniform proof; no counterexample.
- **Prior-art note:**
  - Phase14 w1–w5
- **Notes:**
  - Audit: final w2 corrected; w4 S65 excluded; root flags it.

### P14-ROOT-DOCS-AUDIT — Pod E PHASE14_RESULTS/LEDGER/BLOCKER/POD_REPORT honest: wildcard survives tested points but uniform proof missing; no overclaim; w4 S65 outlier flagged; no unconditional Θ; minor: w2 final corrected transients, w4 outlier, w3 no README, S20 local quantifier

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE14_RESULTS/LEDGER/BLOCKER/POD_REPORT/ROSTER audited: correctly state sequential chain/φ identities verified; all pilot and wider tested Rφ>0 (min H u1 +.15249066,c=.05083022); R2 positive min .08125121; uniform proof MISSING; simple 1−C fails at H; pointwise impossible; conditional TRMI/Θ only; no unconditional Θ; corridor unchanged. Root flags w4 S65 outlier .42944103 and uses correct .43965000; flags w4 S65/wrong support; w5 PASS6/6; w2 final corrected values; root w2 76/w4 21 positive; no overclaim of proof/counterexample. Numeric checks agree with my receipt151 and w1/w2/w3/w4/w5. Minor/doc issues: (i) w2 README labels min per n n2 +.35922273 at S20 s=.6 (local non-global KKT) vs global u1 min p2 +.43168535; root reports min overall H; positive evidence includes non-global local points but all positive; no uniform quantifier proof. (ii) w4 S65 outlier persisted in w4 output/README, excluded by root. (iii) w2 transient wrong output overwritten; w4 transient huge Eφ overwritten; final files corrected. (iv) w3 has no README/submission in audit inventory though output/scripts exist; root cites w3 obstruction only. (v) root 'w1/w2/w5 agree S65' w3 also matches; fine. (vi) F2 etc appear only in phase12 files inventory not phase14 claims; not relevant. No other pod entropy claims found (Pod S phase14 is unrelated Q_H² code search; not audited as entropy). Root honest no complete proof of Θ(C7).
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/LEDGER.md
  - runs/phase14/pod_e_entropy/BLOCKER.md
  - runs/phase14/pod_e_entropy/POD_REPORT.md
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.json
- **Laws checked:**
  - root distinguishes tested positivity from uniform proof; no unproved claim accepted
  - root uses only valid sequential values; flags w4 S65; quantifiers global vs local: s=.6 S62/S65/p*/S20/Hdef not global; u1 face points global; positivity of local points does not prove global theorem
  - no complete proof/corridor movement
- **Exact checks / receipts:**
  - root pilot/min/EC values match my receipt151; w1/w2 final/w3/w5 match; w4 S65 flagged; w5 PASS6/6
  - grep root proof/uniform shows 'unproved uniformly'/'No uniform lower bound'/'all conditional/unproved'; no unconditional Θ; corridor unchanged
- **Proof gaps:**
  - Uniform proof missing by design; minor doc issues: S65 outlier, transient artifacts, w2 local min wording, w3 missing README; no proof complete.
- **Prior-art note:**
  - Pod E phase14 root/worker docs
- **Notes:**
  - Honest negative on proof; wildcard survives tests unproved.

### P14-PRIOR-NO-SOLUTION — No complete proof of Θ(C7); true entropy gap/weak TRMI unproved; prior conditional bounds, phase11 CE refutation, phase12 Fourier/Gibbs corrections, phase13 finite alpha closures unchanged; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase14; no uniform proof of sequential Rφ≥cn or R2≥c2n, no proof true entropy gap H−L≥cn, weak TRMI(β>0), PZ/collision/norm/H2 floors; no certified-global counterexample; no unconditional Θ; corridor unchanged 3.2588407547461085≤Θ≤θ=3.3176672073940954; EOH out of scope. Prior: phase7 conditional integration any positive uniform TRMI(β)⇒Θ<θ with conditional bounds 1/16→3.3141480544,1/32→3.3161364819,.09→3.3121615592,β0→3.3127793430,.005→3.3174837906 conditional only; phase11 Gibbs CE binary target refuted (uniform u1 n≥2/H^k; true gap open); phase12 Fourier-width refuted and Gibbs dual upper-bound direction; phase13 finite m4 alpha direct exact values/lifts finite only (alpha(C7^4)=108 retracted, only108≤α≤112 Lean114); phase9 α(Q_H²)=21 finite; K1 n=2 exact rational lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper; no unconditional Θ.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/LEDGER.md
  - runs/phase14/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - conditional chain only; phase7 integration conditional; no unconditional/finite-only Θ
  - prior refutations/finite results stand; no complete proof
- **Exact checks / receipts:**
  - root Pod E states no proof/no counterexample/unconditional only; corridor unchanged; w5 PASS6/6
  - prior audited constants unchanged
- **Proof gaps:**
  - No complete proof of Θ(C7); no uniform sequential positivity; no proof true entropy gap/weak TRMI; no unconditional Θ.
- **Prior-art note:**
  - Phase7–13
- **Notes:**
  - No solution.

### P14-Q1 — G=Q_(1,1,2,3) 343v deg80 edges13720 α=15 exact; product225 independent in G²; lift H²-invariant C7^8 code size49*225=11025; targets226→11074,248→12152.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID BASELINE + LIFT (FINITE ONLY)  |  **Auditor:** c7-v-w3
- **Claim:** G=Q_(1,1,2,3) 343v deg80 edges13720 α=15 exact; product225 independent in G²; lift H²-invariant C7^8 code size49*225=11025; targets226→11074,248→12152.

### P14-Q2 — No independent set >225 found in G²; targets≥226,≥248 not reached; search non-exhaustive; no proof product optimal.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / OPEN (225 BEST LOWER)  |  **Auditor:** c7-v-w3
- **Claim:** No independent set >225 found in G²; targets≥226,≥248 not reached; search non-exhaustive; no proof product optimal.

### P14-Q3 — Best upper θ(G²)=θ(G)²=299.548⇒α≤299; θ'=θ tight G so θ'(G²)=θ(G²) no Schrijver improvement; row-fibre LP321.56/MILP dual320 above299; inertia/Hoffman weak; α(C7^8) theta ceiling same299.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID UPPER (299) / NO IMPROVEMENT BELOW299  |  **Auditor:** c7-v-w3
- **Claim:** Best upper θ(G²)=θ(G)²=299.548⇒α≤299; θ'=θ tight G so θ'(G²)=θ(G²) no Schrijver improvement; row-fibre LP321.56/MILP dual320 above299; inertia/Hoffman weak; α(C7^8) theta ceiling same299.

### P14-Q4 — Any α(Q_H²)>=226/248/260/290/300 claims in phase14?

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN TARGETS226/248/260/290; >=300 REFUTED  |  **Auditor:** c7-v-w3
- **Claim:** Any α(Q_H²)>=226/248/260/290/300 claims in phase14?

### P14-Q5 — Pod L runs/phase14/pod_l_lower audit and asymptotic theta-tightness.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NO THETA(C7) PROOF / POD L ABSENT  |  **Auditor:** c7-v-w3
- **Claim:** Pod L runs/phase14/pod_l_lower audit and asymptotic theta-tightness.

### E14-01 — Sequential full-row entropy definitions/identity independently verified: q_i(·)=Pr_q(Y_i=·|X=x,Y_<i) 7-symbol conditional row; chain rule H(Y|X)=Σ_i E H(q_i) and H(p)-L_n=Σ_i E H(q_i)-nΛ_n ln(1/s), C_i=Σq_i², φ(C)=min entropy of 7-symbol dist with collision C, R_phi=Σ E φ(C_i)-nΛ_n ln(1/s). My independent reconstruction from p,M for p1(n1), uniform(n1-3), hyperplane H(n3,u1) and H(n3,s=.6) matches Pe w1/w4 to <=5e-16: p1 EH=.4662363948,Ephi=.4658174298,Rphi=.3279569322; uniform n1 EH1.05641799,Ephi1.04970262,Rphi.73993289; n2 EH2.11283598,Ephi2.09940523,Rphi1.47986578; n3 EH3.16925396,Ephi3.14910785,Rphi2.21979867; H u1 EH.7440716824,Ephi.6025277100,Rphi.1524906630; H s=.6 EH.8213835269,Ephi.6596099157,Rphi.1972984574. q row-sum errors <=3.5e-18. Valid definitions/identity; φ independent enumeration matches.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID VERIFIED DEFINITIONS/IDENTITY + PILOT VALUES; NO PROOF OF UNIFORM RPHI>0  |  **Auditor:** c7-v-w4
- **Claim:** Sequential full-row entropy definitions/identity independently verified: q_i(·)=Pr_q(Y_i=·|X=x,Y_<i) 7-symbol conditional row; chain rule H(Y|X)=Σ_i E H(q_i) and H(p)-L_n=Σ_i E H(q_i)-nΛ_n ln(1/s), C_i=Σq_i², φ(C)=min entropy of 7-symbol dist with collision C, R_phi=Σ E φ(C_i)-nΛ_n ln(1/s). My independent reconstruction from p,M for p1(n1), uniform(n1-3), hyperplane H(n3,u1) and H(n3,s=.6) matches Pe w1/w4 to <=5e-16: p1 EH=.4662363948,Ephi=.4658174298,Rphi=.3279569322; uniform n1 EH1.05641799,Ephi1.04970262,Rphi.73993289; n2 EH2.11283598,Ephi2.09940523,Rphi1.47986578; n3 EH3.16925396,Ephi3.14910785,Rphi2.21979867; H u1 EH.7440716824,Ephi.6025277100,Rphi.1524906630; H s=.6 EH.8213835269,Ephi.6596099157,Rphi.1972984574. q row-sum errors <=3.5e-18. Valid definitions/identity; φ independent enumeration matches.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md §0,§1
  - runs/phase14/pod_e_entropy/members/c7-e-w1/outputs/sequential_chain.json
  - runs/phase14/pod_e_entropy/members/c7-e-w4/outputs/sequential_phi.log
  - runs/phase14/pod_v_verify/c7-v-w4/outputs/audit_sequential_phi.out
- **Laws checked:**
  - chain rule over sequential coordinate conditionals; q marginals p; H(p)-L=I? H-L=H(Y|X)-nΛln1/s
  - C_i collision; φ(C) min over two-valued (k high b,m-k low a) distributions m<=7
  - my independent φ enumeration C in[1/7,1]: solve d²=(C-1/m)m/(k(m-k)), a=1/m-kd/m,b=a+d
- **Exact checks / receipts:**
  - audit_sequential_phi.out independently computes K,q conditional rows and φ(C); matches w1 sequential_chain and w4 log to ~1e-15. Valid numeric; no proof uniform.
- **Proof gaps:**
  - Uniform Rphi>=cn>0 unproved; only candidate tests.
- **Prior-art note:**
  - Wildcard sequential entropy; phase14 Pod E.

### E14-02 — Scalar φ(C) properties/bounds: φ(C)=min Shannon entropy of 7-symbol distribution with collision C; minimizers at most two distinct positive values (k atoms b>a, m-k atoms a), enumeration m=1..7,k gives φ(1/7)=ln7, φ(.2)=ln5, φ(.5)=ln2, φ(1)=0. Rigorous bounds φ(C)≥−ln C≥1−C (and H(q_i)≥φ(C_i)); Rényi-2 target R2=Σ E[−ln C_i]−nΛln1/s is positive at tested points and ≥? R_phi? Since φ≥−lnC, Ephi≥E[−lnC]; at H u1 R2=.081251, Rphi=.152491; min R2 .081251 c2=.0270837. 1−C bound too weak at H: R1=−.037884 negative though true Rphi positive, so cannot prove via1−C. w3 grid values φ(.36)=1.054920? (earlier output .?); φ(.588)=.602365>−lnC .531028; valid. φ itself not additive under products but Rphi is (E14-04).

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID EXACT Φ/BOUNDS + HONEST FAILURES: Φ>=−LNC>=1−C; R2 POSITIVE TESTS UNPROVED; 1−C BOUND REFUTED AS PROOF ROUTE AT H  |  **Auditor:** c7-v-w4
- **Claim:** Scalar φ(C) properties/bounds: φ(C)=min Shannon entropy of 7-symbol distribution with collision C; minimizers at most two distinct positive values (k atoms b>a, m-k atoms a), enumeration m=1..7,k gives φ(1/7)=ln7, φ(.2)=ln5, φ(.5)=ln2, φ(1)=0. Rigorous bounds φ(C)≥−ln C≥1−C (and H(q_i)≥φ(C_i)); Rényi-2 target R2=Σ E[−ln C_i]−nΛln1/s is positive at tested points and ≥? R_phi? Since φ≥−lnC, Ephi≥E[−lnC]; at H u1 R2=.081251, Rphi=.152491; min R2 .081251 c2=.0270837. 1−C bound too weak at H: R1=−.037884 negative though true Rphi positive, so cannot prove via1−C. w3 grid values φ(.36)=1.054920? (earlier output .?); φ(.588)=.602365>−lnC .531028; valid. φ itself not additive under products but Rphi is (E14-04).
- **Evidence files:**
  - runs/phase14/pod_e_entropy/members/c7-e-w3/outputs/02_theory_bounds.json
  - runs/phase14/pod_e_entropy/members/c7-e-w3/outputs/01_sequential_phi.json
- **Laws checked:**
  - two-valued minimizers from Lagrange; enumeration; φ>=H2=−lnC by Rényi monotonicity H>=H2; −lnC>=1−C; verified grid
  - 1−C sum at H .412153<target .450037 => R1 negative; φ sum .602528>target
- **Exact checks / receipts:**
  - Read w3 outputs; my audit_sequential_phi matches φ values at p1/uniform/H; phi(C)>=−lnC holds. Valid inequalities; R2 positive tested but unproved uniform; R1 fails at H flagged not usable. No proof.
- **Proof gaps:**
  - No uniform lower bound ΣEφ or ΣE[−lnC]; 1−C too weak; per-coordinate fails levels deterministic.
- **Prior-art note:**
  - Wildcard scalar collision; phase14 w3.

### E14-03 — Sequential scalar-collision wildcard survives all tests: 76 w2 points +21 w4 pilot + w1 scaled points, no R_phi<=0 found. Minimum Rphi=.15249066 at H n3 u1 (c=Rphi/n=.05083022); next Hdef s=.6 .19729846, H×H .30498132, p1 .32795693, p2 .43168535, p1³ .98387080, p1⊗p2 .75964228, uniform n1/2/3 .73993/1.47987/2.21980; S62 .40748063,p* .48309750,n2 S20 .35922273,S20² .71844545,n1 BranchA .32912720,Kperp n4 .94504581. R2 min .081251 at H (c2 .0270837) positive. All >0. No R≤0, no counterexample; finite sampling only; uniform proof OPEN; if Rphi>=c n>0 proved then H-L>=c n and TRMI(c/lnθ)>0 conditional Θ<θ; no unconditional claim.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID FINITE EVIDENCE/NEGATIVE SEARCH: WILDCARD POSITIVE ON ALL TESTED POINTS, MIN C=.05083022 AT H U1; NOT PROVED UNIFORMLY; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Sequential scalar-collision wildcard survives all tests: 76 w2 points +21 w4 pilot + w1 scaled points, no R_phi<=0 found. Minimum Rphi=.15249066 at H n3 u1 (c=Rphi/n=.05083022); next Hdef s=.6 .19729846, H×H .30498132, p1 .32795693, p2 .43168535, p1³ .98387080, p1⊗p2 .75964228, uniform n1/2/3 .73993/1.47987/2.21980; S62 .40748063,p* .48309750,n2 S20 .35922273,S20² .71844545,n1 BranchA .32912720,Kperp n4 .94504581. R2 min .081251 at H (c2 .0270837) positive. All >0. No R≤0, no counterexample; finite sampling only; uniform proof OPEN; if Rphi>=c n>0 proved then H-L>=c n and TRMI(c/lnθ)>0 conditional Θ<θ; no unconditional claim.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md §0,§1
  - runs/phase14/pod_e_entropy/members/c7-e-w2/outputs/01_rphi_search.json
  - runs/phase14/pod_e_entropy/members/c7-e-w4/outputs/sequential_phi.log
  - runs/phase14/pod_v_verify/c7-v-w4/outputs/audit_sequential_phi.out
- **Laws checked:**
  - Rphi=ΣEφ(C_i)-nΛln1/s; all tested positive; min at H u1
  - R2=−lnC lower bound; R1 fails
  - conditional chain only if uniform proved
- **Exact checks / receipts:**
  - Read root/w2/w4/w1; my independent sequential check reproduces H u1 Rphi .152490663, p1/uniform values; w5 audit pilot; 76 points any_R_le_0 false in w2 summary. Finite tests, no proof/counterexample. Root corrects S65 (E14-06).
- **Proof gaps:**
  - No uniform Rphi>=cn>0; finite tests; no all-n proof; conditional Theta only.
- **Prior-art note:**
  - Wildcard sequential row entropy; phase14 Pod E w1/w2/w4/w5.

### E14-04 — Tensor/product factorization exact additive: for p,r in face/product global candidates q_{p⊗r}=q_p⊗q_r; sequential conditional rows concatenate; C_i sequence and φ(C_i) same blockwise; hence Rphi(p⊗r)=Rphi(p)+Rphi(r) (and R2 additive) even though φ nonlinear. Verified p1^m Rphi=m*.32795693 (p1^2 .65591386,p1^3 .98387080,p1^4 1.31182773,p1^5 1.639785,p1^6 1.967742); H^{⊗m} Rphi=m*.15249066 (H×H .30498132,H³ .45747, etc>0); p2^m additive; p1⊗p2 .75964228; n1/n2 etc differences <=4.3e-15. All tested products positive; no negative from scaling; min per-n Rphi c=.05083022 H. Valid exact product structure for tested candidates; does not prove general Rphi>0.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT ADDITIVITY/TENSOR SCALING FOR PRODUCT CANDIDATES; ALL RPHI POSITIVE; NO UNIFORM PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Tensor/product factorization exact additive: for p,r in face/product global candidates q_{p⊗r}=q_p⊗q_r; sequential conditional rows concatenate; C_i sequence and φ(C_i) same blockwise; hence Rphi(p⊗r)=Rphi(p)+Rphi(r) (and R2 additive) even though φ nonlinear. Verified p1^m Rphi=m*.32795693 (p1^2 .65591386,p1^3 .98387080,p1^4 1.31182773,p1^5 1.639785,p1^6 1.967742); H^{⊗m} Rphi=m*.15249066 (H×H .30498132,H³ .45747, etc>0); p2^m additive; p1⊗p2 .75964228; n1/n2 etc differences <=4.3e-15. All tested products positive; no negative from scaling; min per-n Rphi c=.05083022 H. Valid exact product structure for tested candidates; does not prove general Rphi>0.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/members/c7-e-w1/outputs/product_scaling.json
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md §1
- **Laws checked:**
  - q factorizes under tensor product; conditional entropy chain contributions blockwise; C_i values repeat; φ same; Rphi additive exactly
  - linear growth m*c at H gives positive for all m tested
- **Exact checks / receipts:**
  - Read w1 product_scaling: min_Rphi .15249066, negative[], 29 rows; product checks diff ~1e-15; w3 tensor scaling matches. My H/H² independent matches; additive property proof straightforward. Valid; no uniform proof.
- **Proof gaps:**
  - Additivity applies product candidates only; arbitrary global minimizers not covered; uniform bound open.
- **Prior-art note:**
  - Phase14 w1/w3.

### E14-05 — Obstruction to per-coordinate/pointwise proof: each conditional q_i supported ≤3 symbols so C_i>=1/3; φ(C_i)>=−ln C_i>=−ln(1−2p+2p²)=g(p) with p=adjacent conditional mass; g(p)<p ln(1/s) for p>p* (.7629 at u1,.7899 at .6) so pointwise bound fails for high adjacent mass. At H u1 levels i=2,3 deterministic adjacent: E_adj=.254749 each? output E_adj .254749 for i=2,3, E_H=0,E_C=1,E_phi=0; energy/entropy cost paid at i=0 (Ephi=.602528,target .450037). Thus no per-coordinate proof possible; global cross-coordinate/prefix argument needed. Structural obstruction; no proof of uniform Rphi.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID STRUCTURAL OBSTRUCTION TO PER-COORDINATE PROOF; NO UNIFORM PROOF; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Obstruction to per-coordinate/pointwise proof: each conditional q_i supported ≤3 symbols so C_i>=1/3; φ(C_i)>=−ln C_i>=−ln(1−2p+2p²)=g(p) with p=adjacent conditional mass; g(p)<p ln(1/s) for p>p* (.7629 at u1,.7899 at .6) so pointwise bound fails for high adjacent mass. At H u1 levels i=2,3 deterministic adjacent: E_adj=.254749 each? output E_adj .254749 for i=2,3, E_H=0,E_C=1,E_phi=0; energy/entropy cost paid at i=0 (Ephi=.602528,target .450037). Thus no per-coordinate proof possible; global cross-coordinate/prefix argument needed. Structural obstruction; no proof of uniform Rphi.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/members/c7-e-w3/outputs/02_theory_bounds.json
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md §3
- **Laws checked:**
  - q_i support≤3, C_i≥1/3; C_i≤1−2p+2p² for p adjacent mass; −lnC_i>=g(p); compare g(p) vs p ln1/s thresholds
  - H levels deterministic at i=2,3
- **Exact checks / receipts:**
  - Read w3 theory outputs: thresholds u1 p*.7629,g .449052<ln_inv_s .588863; s=.6 p*.7899,g .403341<.510826; H levels E_adj=.254749,E_H=0,C=1. Valid obstruction; no counterexample to Rphi itself (sum remains positive).
- **Proof gaps:**
  - Need global cross-coordinate lower bound; support/KKT structure; no proof.
- **Prior-art note:**
  - Phase14 w3.

### E14-06 — S65 outlier correction verified: correct exact KKT point s=.6 has m=.02876547253323668, Rphi=.43965000 (Ephi=.70813756,target=.26848756,EH=.71163395,gap=.44999536,EC levels [.759284,.856054,.932274]); w1/w2/w5 agree. w4 output used wrong support/weights m=.028770445614 giving Rphi=.42944103; outlier ROOT flags 'do not cite w4 S65'. w4 min remains H u1 .15249066 and all-positive conclusion unaffected. w1 sequential_chain S65 correct values confirm. Valid correction; no overclaim in root; w4 README output likely stale.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION: W4 S65 OUTLIER WRONG; CORRECT RPHI .43965000; CONCLUSION ALL POSITIVE/MIN H U1 UNAFFECTED  |  **Auditor:** c7-v-w4
- **Claim:** S65 outlier correction verified: correct exact KKT point s=.6 has m=.02876547253323668, Rphi=.43965000 (Ephi=.70813756,target=.26848756,EH=.71163395,gap=.44999536,EC levels [.759284,.856054,.932274]); w1/w2/w5 agree. w4 output used wrong support/weights m=.028770445614 giving Rphi=.42944103; outlier ROOT flags 'do not cite w4 S65'. w4 min remains H u1 .15249066 and all-positive conclusion unaffected. w1 sequential_chain S65 correct values confirm. Valid correction; no overclaim in root; w4 README output likely stale.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md §1
  - runs/phase14/pod_e_entropy/members/c7-e-w1/outputs/sequential_chain.json
  - runs/phase14/pod_e_entropy/members/c7-e-w4/outputs/sequential_phi.log
- **Laws checked:**
  - correct S65 exact KKT weights m .0287654725; compute Ephi levels sum .3875341+.2182967+.1023067=.7081376; target nΛln1/s3*.17519844*.5108256=.2684876; Rphi .43965
  - w4 m .0287704456 wrong support/weights .42944
- **Exact checks / receipts:**
  - Read w1 S65 rows m .02876547253323668,H3.998574844,L3.548579481,gap .449995363,EC levels; sum Ephi .70813756; target .26848756;Rphi .4396500 matches root. w4 log .429441 outlier flagged. Valid correction.
- **Proof gaps:**
  - Finite candidate only; uniform proof open.
- **Prior-art note:**
  - Phase14 w1/w2/w4/w5 root correction.

### E14-07 — Pod E phase14 root/docs: PHASE14_RESULTS present17:27; w1-w5 outputs/READMEs; root honestly says wildcard positive all tests but UNPROVED uniformly; no Rphi<=0; explicit 1−C bound fails at H; S65 w4 outlier corrected; per-coordinate obstruction; product additivity; conditional TRMI/Theta only; no unconditional Theta; EOH out; corridor unchanged. No overclaim found; w5 PTC report; root min c=.05083022 etc. All claims scoped finite/conditional.

- **Pod/source:** E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: HONEST UNPROVED/CONDITIONAL LABELS; S65 OUTLIER CORRECTED; NO UNCONDITIONAL THETA; NO MATERIAL OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Pod E phase14 root/docs: PHASE14_RESULTS present17:27; w1-w5 outputs/READMEs; root honestly says wildcard positive all tests but UNPROVED uniformly; no Rphi<=0; explicit 1−C bound fails at H; S65 w4 outlier corrected; per-coordinate obstruction; product additivity; conditional TRMI/Theta only; no unconditional Theta; EOH out; corridor unchanged. No overclaim found; w5 PTC report; root min c=.05083022 etc. All claims scoped finite/conditional.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase14_report.txt
- **Laws checked:**
  - root/w1-w5 vs my independent sequential values; conditional vs unconditional labels
- **Exact checks / receipts:**
  - Root read; my audit_sequential_phi matches key pilot values to1e-15; w4 outlier flagged in root; no proof claimed. Valid honest docs.
- **Proof gaps:**
  - Uniform Rphi proof missing; finite tests; no Theta bound.
- **Prior-art note:**
  - Phase14 Pod E root.

### E14-08 — Pod E overall: sequential full-row entropy/scalar collision wildcard survives 76+21+ pilot candidates with min Rphi=.15249066, c=.05083022 at H n3 u1; no Rphi≤0; no uniform proof of positive c obtained; R2=−lnC surrogate positive min .081251/c2=.0270837; 1−C bound fails at H so not usable; per-coordinate proof impossible; product additivity exact; conditional if uniform c>0 then TRMI(c/lnθ)>0 and Θ<θ; no unconditional Θ; corridor unchanged; H3/closure unchanged.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: WILDCARD POSITIVE BUT UNPROVED; NO CERTIFIED COUNTEREXAMPLE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod E overall: sequential full-row entropy/scalar collision wildcard survives 76+21+ pilot candidates with min Rphi=.15249066, c=.05083022 at H n3 u1; no Rphi≤0; no uniform proof of positive c obtained; R2=−lnC surrogate positive min .081251/c2=.0270837; 1−C bound fails at H so not usable; per-coordinate proof impossible; product additivity exact; conditional if uniform c>0 then TRMI(c/lnθ)>0 and Θ<θ; no unconditional Θ; corridor unchanged; H3/closure unchanged.
- **Evidence files:**
  - runs/phase14/pod_e_entropy/PHASE14_RESULTS.md
  - runs/phase14/pod_e_entropy/PHASE14_BRIEF.md
- **Laws checked:**
  - finite positivity vs uniform proof; conditional implication only
- **Exact checks / receipts:**
  - Receipts audit_sequential_phi.out; root/w1-w5; no counterexample; no proof; no Theta.
- **Proof gaps:**
  - Uniform Rphi>=cn>0 all global minimizers; cross-coordinate bound; all-n proof; no Theta.
- **Prior-art note:**
  - Phase14 Pod E.

### S14-01 — G=Q_(1,1,2,3) m4 quotient baseline verified: 343 vertices, degree80, edges13720, symmetric loopless regular; α(G)=15 exact prior (phase12/13 w3 HiGHS kOptimal; witness length15 conflict0). Product A×A in G⊠G size225, all25200 pairs conflict0 (my independent audit_m4square_codes.out confirms product_size225,product_conflicts0,alpha_witness_conflicts0). Lift by H² (|H|=7, H² size49) gives H²-invariant independent set size49*225=11025 in C7^8; targets m≥226 ->49*226=11074, m≥248 ->12152; 11025<11074<12152. Exact finite baseline/lift.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT FINITE BASELINE: Α(G)=15, PRODUCT225 ZERO-CONFLICT, LIFT11025; TARGETS11074/12152 NOT REACHED; NO PROOF PRODUCT OPTIMAL  |  **Auditor:** c7-v-w4
- **Claim:** G=Q_(1,1,2,3) m4 quotient baseline verified: 343 vertices, degree80, edges13720, symmetric loopless regular; α(G)=15 exact prior (phase12/13 w3 HiGHS kOptimal; witness length15 conflict0). Product A×A in G⊠G size225, all25200 pairs conflict0 (my independent audit_m4square_codes.out confirms product_size225,product_conflicts0,alpha_witness_conflicts0). Lift by H² (|H|=7, H² size49) gives H²-invariant independent set size49*225=11025 in C7^8; targets m≥226 ->49*226=11074, m≥248 ->12152; 11025<11074<12152. Exact finite baseline/lift.
- **Evidence files:**
  - runs/phase14/pod_s_spectral/PHASE14_RESULTS.md §1,§2
  - runs/phase14/pod_s_spectral/w2_code_search/README.md
  - runs/phase14/pod_v_verify/c7-v-w4/outputs/audit_m4square_codes.out
- **Laws checked:**
  - independent set in G⊠G; A×A independent; H∩D4={0} => H²-invariant lift independent size49*m
  - targets 49*226/248 arithmetic
- **Exact checks / receipts:**
  - audit_m4square_codes.out loads A_E_1123.npy/witness: shape343 symmetric diag0 regular[80] edges13720, witness15 distinct conflicts0, product225 conflicts0, lift11025, targets11074/12152; clique list14798. Matches root/w2/w5. Valid.
- **Proof gaps:**
  - No code≥226 constructed; exact α(G²) open; no proof product optimal.
- **Prior-art note:**
  - Phase12/13 alpha15; phase14 Pod S.

### S14-02 — Search for Q_H² codes >225 finite negative: w2 row-fibre ILS/search ~110s, all225 single-removal greedy refills none>225, random destroy-repair k1-8 none improved; baseline maximal N_closed(A)=all343, no single add; neighbor counts outside A 328 vertices distribution 1:2,2:52,...; w3 sampled46 distinct maximum independent sets G, private-neighbor max independent subset≤1, single-row reduction gain≤0 for sampled sets; full row size15 maximum hence dominating; no construction>225 found; search not exhaustive; exact α(G²)∈[225,299] open; product optimality unproved.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE SEARCH NEGATIVE: NO CODE>225 FOUND; PRODUCT225 REMAINS BEST; EXACT Α(G²) OPEN; NO PROOF OPTIMAL  |  **Auditor:** c7-v-w4
- **Claim:** Search for Q_H² codes >225 finite negative: w2 row-fibre ILS/search ~110s, all225 single-removal greedy refills none>225, random destroy-repair k1-8 none improved; baseline maximal N_closed(A)=all343, no single add; neighbor counts outside A 328 vertices distribution 1:2,2:52,...; w3 sampled46 distinct maximum independent sets G, private-neighbor max independent subset≤1, single-row reduction gain≤0 for sampled sets; full row size15 maximum hence dominating; no construction>225 found; search not exhaustive; exact α(G²)∈[225,299] open; product optimality unproved.
- **Evidence files:**
  - runs/phase14/pod_s_spectral/w2_code_search/README.md
  - runs/phase14/pod_s_spectral/w2_code_search/outputs/02_search_result.json
  - runs/phase14/pod_s_spectral/w3_structural_codes/outputs/01_structural_analysis.json
- **Laws checked:**
  - row-fibre state: rows independent in G, adjacent rows union independent; baseline product maximal
  - sampled private-neighbor argument only for46 sets; not exhaustive
- **Exact checks / receipts:**
  - Read w2/w3 README/outputs; root honest 'not exhaustive'; my baseline audit matches; no improvement witness written. Finite negative; no upper≤225.
- **Proof gaps:**
  - Search heuristic/time-limited; private argument sampled46 only; exact α(G²) [225,299] open.
- **Prior-art note:**
  - Phase14 w2/w3.

### S14-03 — Upper bounds for α(G²): θ(G)=θ′(G)=17.307456172185 (w4 corrected circulant LP; θ′=θ), θ(G²)=θ(G)²=299.548039152; θ′(G²)=θ(G²)=299.548 via tensor X_G⊗X_G (X≥0 optimal for θ′, tensor feasible, upper θ'≤θ=θ²) so no Schrijver improvement; α(G²)≤floor299. Earlier w4 buggy draft (θ′6797.59/S_size81) corrected; residual S_size field81 vs degree80 flagged (root notes D4 images incl0=81). Inertia43705/Hoffman20048 weak; α(C7^8) ceiling floorθ^8=14677/49→299 same. Row-fibre clique LP/MILP w1: 14798 maximal cliques (size7:4851,8:2058,9:3430,10:1715,11:1029,12:686,13:686,16:343), max clique16; LP upper321.5625; MILP120s time limit incumbent310, dual320, gap.03226, not realizable code; both above299, no improvement. Thus 225≤α(G²)≤299 open; no code≥226.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/OPEN UPPER BOUNDS: Θ'=Θ, Α(G²)≤299; ROWFIBRE LP/MILP320/321 WEAK; EXACT Α(G²) OPEN; NO CODE>225  |  **Auditor:** c7-v-w4
- **Claim:** Upper bounds for α(G²): θ(G)=θ′(G)=17.307456172185 (w4 corrected circulant LP; θ′=θ), θ(G²)=θ(G)²=299.548039152; θ′(G²)=θ(G²)=299.548 via tensor X_G⊗X_G (X≥0 optimal for θ′, tensor feasible, upper θ'≤θ=θ²) so no Schrijver improvement; α(G²)≤floor299. Earlier w4 buggy draft (θ′6797.59/S_size81) corrected; residual S_size field81 vs degree80 flagged (root notes D4 images incl0=81). Inertia43705/Hoffman20048 weak; α(C7^8) ceiling floorθ^8=14677/49→299 same. Row-fibre clique LP/MILP w1: 14798 maximal cliques (size7:4851,8:2058,9:3430,10:1715,11:1029,12:686,13:686,16:343), max clique16; LP upper321.5625; MILP120s time limit incumbent310, dual320, gap.03226, not realizable code; both above299, no improvement. Thus 225≤α(G²)≤299 open; no code≥226.
- **Evidence files:**
  - runs/phase14/pod_s_spectral/PHASE14_RESULTS.md §1,§3
  - runs/phase14/pod_s_spectral/w4_upper_bounds/outputs/01_theta_prime.json
  - runs/phase14/pod_s_spectral/w4_upper_bounds/README.md
  - runs/phase14/pod_s_spectral/w1_rowfibre_cover/outputs/01_rowfibre_cliques_lp.json
- **Laws checked:**
  - θ multiplicity for strong product vertex-transitive; θ'≤θ; tensor of nonnegative optimal X feasible θ' square; θ(G²)=θ(G)^2
  - row-fibre clique constraints sum m_x≤15 for every clique C valid; LP/MILP upper only scalar row counts, incumbent not code
- **Exact checks / receipts:**
  - Read w4 current JSON/README, w1 output, root; w5 verify theta values17.3074561721845 and θ'=theta; my audit product225/lift; rowfibre values root; no proof/counterexample. S_size typo flagged; earlier bug retracted. Valid.
- **Proof gaps:**
  - Upper299 far from225; no SDP hierarchy improvement; row-fibre scalar relaxation loose; no proof product optimal.
- **Prior-art note:**
  - Phase13 theta; phase14 w4/w1.

### S14-04 — Structural single-row/private analysis (w3): sampled46 distinct maximum independent sets A of G; for a∈A private neighbors P_a (outside vertices with exactly one neighbor in A) form clique (else swap would yield16-set); across46 samples max independent subset in private rows≤1; reducing row a by s frees ≤s private vertices recoverable at most s? gain≤0 in sampled sets. Product row-fibre baseline saturated/dominating; no structural >225 construction; arguments only sampled, not exhaustive; no proof product optimal. Valid finite structural evidence.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID SAMPLED STRUCTURAL NEGATIVE: PRIVATE-NEIGHBOR SINGLE-ROW MOVES NO GAIN IN46 SAMPLES; NOT EXHAUSTIVE; NO PROOF OPTIMAL  |  **Auditor:** c7-v-w4
- **Claim:** Structural single-row/private analysis (w3): sampled46 distinct maximum independent sets A of G; for a∈A private neighbors P_a (outside vertices with exactly one neighbor in A) form clique (else swap would yield16-set); across46 samples max independent subset in private rows≤1; reducing row a by s frees ≤s private vertices recoverable at most s? gain≤0 in sampled sets. Product row-fibre baseline saturated/dominating; no structural >225 construction; arguments only sampled, not exhaustive; no proof product optimal. Valid finite structural evidence.
- **Evidence files:**
  - runs/phase14/pod_s_spectral/w3_structural_codes/outputs/01_structural_analysis.json
  - runs/phase14/pod_s_spectral/PHASE14_RESULTS.md §3
- **Laws checked:**
  - private neighbors of a for max IS A form clique; max independent in P_a≤1; single-row reduction gain≤s? w3 says≤0 for sampled
  - 46 samples not all max sets
- **Exact checks / receipts:**
  - Read w3 output/root; sample summary46, max_private_nonempty4, max_independent_private_size1, all_private_independent_size_le1 true; no >225; labeled sampled. Valid; no overclaim.
- **Proof gaps:**
  - Only46 max sets sampled; multi-row coordinated moves open; exact α(G²) open.
- **Prior-art note:**
  - Phase13 w5 witness search; phase14 w3.

### S14-05 — Pod S phase14 root/docs/audit: PHASE14_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/README present17:27; honest no code≥226 found, product225 best, exact α(G²)[225,299] open, no proof product optimal; no finite-only Theta; corridor unchanged. w5 audit pass true core_checks_pass true for graph reconstruction/α15 witness/product225/lift11025/theta; w5 check ran before w1/w2/w3 final outputs (rowfibre/search/structural not audited by w5; root includes them from workers); w4 corrected theta' values accepted; residual S_size typo81 flagged; earlier buggy w4 draft removed/retracted. My audit independently verifies baseline/product/lift/clique list; w2/w3 searches read finite/labelled; no overclaim.

- **Pod/source:** S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: HONEST OPEN/NO CODE>225/NO PROOF OPTIMAL; W4 BUG CORRECTED/S_SIZE TYPO; W5 PARTIAL LATE OUTPUTS; NO MATERIAL OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase14 root/docs/audit: PHASE14_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT/README present17:27; honest no code≥226 found, product225 best, exact α(G²)[225,299] open, no proof product optimal; no finite-only Theta; corridor unchanged. w5 audit pass true core_checks_pass true for graph reconstruction/α15 witness/product225/lift11025/theta; w5 check ran before w1/w2/w3 final outputs (rowfibre/search/structural not audited by w5; root includes them from workers); w4 corrected theta' values accepted; residual S_size typo81 flagged; earlier buggy w4 draft removed/retracted. My audit independently verifies baseline/product/lift/clique list; w2/w3 searches read finite/labelled; no overclaim.
- **Evidence files:**
  - runs/phase14/pod_s_spectral/PHASE14_RESULTS.md
  - runs/phase14/pod_s_spectral/w5_phase14_audit/outputs/verify_phase14_audit.json
- **Laws checked:**
  - root claims vs w4/w1/w2/w3/w5; exact vs sampled vs heuristic; earlier w4 bug retracted
- **Exact checks / receipts:**
  - Root read; audit_m4square_codes.out verifies baseline; w5 verify pass core; w4 current theta corrected; S_size typo; no proof/no Theta. No material overclaim; w5 partial coverage of late worker outputs noted.
- **Proof gaps:**
  - Exact α(G²) open; no proof product optimal; no theta-tightness/Theta.
- **Prior-art note:**
  - Phase14 Pod S root.

### S14-06 — Pod S overall: m4 Q_H²=(1,1,2,3) search no code>225; product225/lift11025 verified; θ'=θ and α(G²)≤299; row-fibre LP/MILP321.56/320 weak; inertia/Hoffman weak; structural single-row sampled no gain; exact α(G²) open; no theta-tightness; no Θ(C7) bound; corridor unchanged; no alpha(C7^4)=108 upper used. H3/closure unchanged.

- **Pod/source:** S  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: Α(G²)∈[225,299] OPEN; NO CODE>225; NO THETA-TIGHTNESS/THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod S overall: m4 Q_H²=(1,1,2,3) search no code>225; product225/lift11025 verified; θ'=θ and α(G²)≤299; row-fibre LP/MILP321.56/320 weak; inertia/Hoffman weak; structural single-row sampled no gain; exact α(G²) open; no theta-tightness; no Θ(C7) bound; corridor unchanged; no alpha(C7^4)=108 upper used. H3/closure unchanged.
- **Evidence files:**
  - runs/phase14/pod_s_spectral/PHASE14_RESULTS.md
- **Laws checked:**
  - no proof/no code>225; alpha(C7^4) not used as upper; no Theta
- **Exact checks / receipts:**
  - Receipts audit_m4square_codes.out; root/w1-w5; no complete proof; no Theta.
- **Proof gaps:**
  - Exact α(G²); code≥226; θ-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase14 Pod S.

### ALL14-01 — FINAL ANSWER phase14: NO complete proof of Theta(C7) exists in audited Pod E/Pod S phase14 material; no certified counterexample to sequential entropy wildcard; no code>225 in Q_H². Pod E: sequential row chain identity/definitions independently verified p1/uniform/H to1e-15; pilot/w2/w4 76+21 points all Rphi>0; min Rphi=.15249066 at H n3 u1 (c=.05083022); R2 −lnC min .081251/c2=.0270837 positive; 1−C bound fails at H R1=-.037884 so unusable; per-coordinate proof impossible (deterministic levels2,3; g(p)<p ln1/s at high p); product/tensor additivity exact Rphi=m*c positive; S65 w4 outlier wrong corrected to Rphi .43965000; uniform proof Rphi>=cn>0 NOT obtained; no counterexample; conditional TRMI/Theta only. Pod S: G=Q_(1,1,2,3) alpha15 exact witness conflict0, product A×A225 conflict0 (my audit), lift11025 C7^8, targets226→11074/248→12152 not reached; search ILS/rowfibre finite no>225; exact alpha(G²) in[225,299] open; theta'=theta=17.307456, theta(G²)=299.548, tensor proof theta'=theta² no Schrijver improvement; earlier w4 bug corrected S_size typo81; rowfibre LP321.5625/MILP120s dual320 weak; inertia/Hoffman weak; private-neighbor sampled46 no gain; no proof product optimal/theta-tightness. No alpha(C7^4)=108 upper use. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); SEQUENTIAL WILDCARD POSITIVE FINITE/UNPROVED, NO COUNTEREXAMPLE; Q_H² PRODUCT225 BEST, ALPHA∈[225,299] OPEN; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase14: NO complete proof of Theta(C7) exists in audited Pod E/Pod S phase14 material; no certified counterexample to sequential entropy wildcard; no code>225 in Q_H². Pod E: sequential row chain identity/definitions independently verified p1/uniform/H to1e-15; pilot/w2/w4 76+21 points all Rphi>0; min Rphi=.15249066 at H n3 u1 (c=.05083022); R2 −lnC min .081251/c2=.0270837 positive; 1−C bound fails at H R1=-.037884 so unusable; per-coordinate proof impossible (deterministic levels2,3; g(p)<p ln1/s at high p); product/tensor additivity exact Rphi=m*c positive; S65 w4 outlier wrong corrected to Rphi .43965000; uniform proof Rphi>=cn>0 NOT obtained; no counterexample; conditional TRMI/Theta only. Pod S: G=Q_(1,1,2,3) alpha15 exact witness conflict0, product A×A225 conflict0 (my audit), lift11025 C7^8, targets226→11074/248→12152 not reached; search ILS/rowfibre finite no>225; exact alpha(G²) in[225,299] open; theta'=theta=17.307456, theta(G²)=299.548, tensor proof theta'=theta² no Schrijver improvement; earlier w4 bug corrected S_size typo81; rowfibre LP321.5625/MILP120s dual320 weak; inertia/Hoffman weak; private-neighbor sampled46 no gain; no proof product optimal/theta-tightness. No alpha(C7^4)=108 upper use. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase14/pod_v_verify/c7-v-w4/submission.md
  - runs/phase14/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - sequential identities/φ/bounds/product additivity; finite positivity vs uniform proof
  - baseline225/lift11025/alpha(G²) bounds/theta' tensor; no108 upper; no Theta
- **Exact checks / receipts:**
  - Independent outputs audit_sequential_phi.out (p1 EH.4662363948/Ephi.4658174298/Rphi.3279569322; uniform values; H u1 EH.7440716824/Ephi.6025277100/Rphi.1524906630; H s=.6 Rphi.1972984574) and audit_m4square_codes.out (witness15 conflicts0, product225 conflicts0, lift11025, targets11074/12152, cliques14798). Read roots/workers; no complete proof; no certified counterexample; no code>225; no Theta bound.
- **Proof gaps:**
  - Uniform Rphi>=cn>0 all global minimizers; code≥226/exact α(G²); θ-tightness; all-n proof; no Theta.
- **Prior-art note:**
  - Phase13; wildcard sequential entropy; phase14 Pod E/Pod S.

### P14-SEQUENTIAL-PHI — Wildcard sequential full-row entropy/scalar collision bound: C_i collision of 7-symbol conditional row q_i; φ(C)=minimum entropy at collision C; Rphi=Σ_i Eφ(C_i)−nΛ_n ln(1/s); any known/window point Rphi≤0 kills wildcard; any uniform c>0 gives TRMI(c/lnθ) conditional Theta<theta.

- **Pod/source:** Pod E w1-w5, Pod V w2/w4/w1 + my independent check  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN/PARTIAL: SEQUENTIAL SCALAR RPHI POSITIVE ALL TESTED KNOWN POINTS, NO COUNTEREXAMPLE; NO UNIFORM PROOF, NO TRMI PROOF; S65 W4 OUTLIER CORRECTED TO+.43965000; Φ≥1−C FAILS AT H  |  **Auditor:** c7-v-w5
- **Claim:** Wildcard sequential full-row entropy/scalar collision bound: C_i collision of 7-symbol conditional row q_i; φ(C)=minimum entropy at collision C; Rphi=Σ_i Eφ(C_i)−nΛ_n ln(1/s); any known/window point Rphi≤0 kills wildcard; any uniform c>0 gives TRMI(c/lnθ) conditional Theta<theta.
- **Laws checked:**
  - identity
  - searches
  - product scaling
  - scope
  - root_corrections
- **Exact checks / receipts:**
  - independent uniform n1 Rphi.7399328911,p1 n1 .3279569322 verify pilot; w4 21 rows/Ew2 76 points all positive min.152490663 H n3 u1
  - no negative/counterexample; product Rphi additive; no uniform proof
  - Pod V w1 initial audit bug later fixed; no effect
- **Proof gaps:**
  - uniform positivity Rphi≥c n all n/s/global minimizers unproved; φ scalar loss at H .1415; no all-n bound; true gap open
- **Prior-art note:**
  - sequential entropy/chain rule info theory standard
- **Notes:**
  - independent uniform n1 Rphi.7399328911,p1 n1 .3279569322 verify pilot; w4 21 rows/Ew2 76 points all positive min.152490663 H n3 u1
  - no negative/counterexample; product Rphi additive; no uniform proof
  - Pod V w1 initial audit bug later fixed; no effect

### P14-QH2-M4-CODES — Phase14 m4 Q_H² code claims: new independent sets >225? theta' upper? exact alpha? theta-tightness/full proof?

- **Pod/source:** Pod S w1/w2/w3/w4/w5 + my audit  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN/PARTIAL/NEGATIVE: NO NEW CODE>225; EXACT ALPHA(Q_H²) OPEN[225,299]; THETA UPPER299 NO IMPROVEMENT; ROWFIBRE WEAK; NO THETA-TIGHTNESS PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Phase14 m4 Q_H² code claims: new independent sets >225? theta' upper? exact alpha? theta-tightness/full proof?
- **Laws checked:**
  - baseline
  - searches
  - theta upper
  - scope
- **Exact checks / receipts:**
  - product225 zero conflicts lift11025 rate3.201085873 same; no >225 found (heuristic partial)
  - theta²=299.548→alpha≤299; exact open[225,299]; target≥300 impossible
  - rowfibre upper320 far too weak; theta'=theta no Schrijver; initial w4 bug corrected
- **Proof gaps:**
  - exact alpha(G²) unknown (heuristic only, upper299); theta-tightness all-n open; no new C7 rate; no corridor movement
- **Prior-art note:**
  - Pod S phase14; theta/tensor product classic; wildcard m4 Q_H²
- **Notes:**
  - product225 zero conflicts lift11025 rate3.201085873 same; no >225 found (heuristic partial)
  - theta²=299.548→alpha≤299; exact open[225,299]; target≥300 impossible
  - rowfibre upper320 far too weak; theta'=theta no Schrijver; initial w4 bug corrected

### P14-CARRIED-ALPHA-M4 — carried alpha(Q_H²)=21, m4 alpha exact state, alpha(C7^4) record, theta status.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE THEOREM/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(Q_H²)=21, m4 alpha exact state, alpha(C7^4) record, theta status.
- **Laws checked:**
  - alpha
  - records
  - podT
- **Exact checks / receipts:**
  - alphaQH2=21 carried; m4 state as Phase13 exact; alphaC74 only[108,112] never108 upper
  - theta(Q),theta-tightness,Theta(C7) open; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha
- **Notes:**
  - alphaQH2=21 carried; m4 state as Phase13 exact; alphaC74 only[108,112] never108 upper
  - theta(Q),theta-tightness,Theta(C7) open; no Pod T

### P14-PRIOR-ART-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior art/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal
  - hygiene flags: w1 initial audit bug fixed; w4 theta_prime initial bug corrected; .npy binaries; root docs absent at poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal
  - hygiene flags: w1 initial audit bug fixed; w4 theta_prime initial bug corrected; .npy binaries; root docs absent at poll
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (17 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_rowfibre_cover/README.md`, `pod_s_spectral/w1_rowfibre_cover/submission.md`, `pod_s_spectral/w2_code_search/README.md`, `pod_s_spectral/w2_code_search/submission.md`, `pod_s_spectral/w3_structural_codes/README.md`, `pod_s_spectral/w3_structural_codes/submission.md`, `pod_s_spectral/w4_upper_bounds/README.md`, `pod_s_spectral/w4_upper_bounds/submission.md`, `pod_s_spectral/w5_phase14_audit/README.md`, `pod_s_spectral/w5_phase14_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE14_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase12.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase12.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase14_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase14_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase14_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


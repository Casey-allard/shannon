# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T22:58:02+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **26**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=2, `OVERCLAIM`=3, `PRIOR_ART`=2, `PROVED_FRAGMENT`=2, `REFUTED`=1, `VALID_FRAGMENT`=15.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P18-CAL-01 — Phase-18 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase18 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase18/pod_v_verify/lead/outputs/pod_v_harness_p18.json
  - runs/phase18/pod_v_verify/lead/outputs/check_pod_l_constants_p18.json
  - runs/phase18/pod_v_verify/lead/outputs/check_msquad47_p18.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P18-STATE — Phase-18 starting state: four valid entropy lower bounds R_phi,R2,R_J,R_full; R_J valid Jensen intermediate <=R2<=H-L positive all tested min+.0812512111 H u1 but no uniform/induction proof (per-coordinate drifts negative; prefix empirical only); R_full VALID fourth lower bound via full-row Renyi-2 H(K_x)>=-ln C_x and Jensen across x, root/w1/w3/w4 misclassification and arbitrary-joint sign error corrected; R_full/R_J not ordered vs R2/Rrep; R_full<=R2 not theorem/not needed; n6 nonproduct H×H baseline .304981326/.162502422 best known, p_outer support16807 evaluated higher, all tested mixes above, generic Rphi +∞ barrier, R2 nondeterministic derivative open, samples only no global proof; alpha(Q_H²)=21 finite carried; theta-tightness open; no Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-17 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-18 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-17 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Four valid lower bounds below H−L: R_phi=Σ_iEφ(C_i)−nΛln(1/s)<=H−L; R2=Σ_iE[−lnC_i]−target<=H−L; R_J=Σ_i−ln(E C_i)−target<=R2 (per-level Jensen); R_full=−ln C_full−target<=H−L with C_full=Σ_xp_xC_x=m^{−2}Σp_xp_y²W²=E_q[Σ_yK_x(y)²]=E_q[Πq_i(Y_i)] (full-row Renyi-2 H(K_x)>=−ln C_x plus Jensen across x with weights p_x). Proven hierarchy R_rep<=R2<=R_phi<=H−L, R_J<=R2<=H−L, R_full<=H−L; R_rep valid actual sequential Jensen −ln E_q[Z]<=R2. R_J and R_full NOT ordered vs R2/Rrep/R_J: p2 R_J.23469653<R_rep.25355816<R_full.26091468<R2.31146875; p* R_full.23834819>R_rep.22822529<R_J.25273391; R_full<=R2 not theorem/not needed; root/w1/w3/w4 misclassified R_full as unproved/empirical only by incorrect per-x sequential test (compares R_rep/R2-like objects, irrelevant) and sign-flipped arbitrary-joint example q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815: E lnZ−lnCfull=−.056048 ⇒ R2−R_full+.056048>0 ⇒ R_full<R2 satisfies; corrected by V adjudication. R_full values positive tested p1.20499990,p2.26091468,p1⊗p2.46591458,p2².52182935,H.08125121 min,uniform.70359941/1.40719882/2.11079823,S62.24157123,S65.25948500,p*.23834819,S20.21028498,p1⁴.81999961,H×H.16250242,p1⁵1.02499952,p2³.78274403; no R_full≤0; no uniform proof. R_J positive all tested min+.0812512111 at H n3 u1 (E C[.587847,1,1],c.027083737); H×H.16250242=2H,Hdef.16662106,S20.19338871,p1.20499990,S62.21074461,S65.23244166,p2.2346965315,p*.25273391,p1².40999981,p1³.61499971,p1⊗p2.4396964349,p1⁴.81999961,p2².46939306,uniform linear; w2 53 any_RJ≤0 False/all_RJ≤R2 True,w1 32,w4 22,w5 PASS5/5; additive tensors H^m=m*.08125121. NO uniform/induction proof of R_J/R2/Rphi/R_rep/R_full≥cn: per-coordinate δ_i negative H u1 levels2,3(−.150012 each;δ0.381276),Hdef/S62/S65 last negative; grouped H late−.300024; prefix sums positive w4 known rows EMPIRICAL ONLY; KKT residual~1e−16 no E C_i lower bound; slicing induction invalid; no uniform Λ. R_phi optimization carried: H n3 u1 sampled min Rphi.152490662954/R2.081251211089; P3 face dim218 random LP vertices/mixtures above; SLSQP→H; n2 best Rphi.47951126; n6 nonproduct H×H baseline Rphi.3049813259076658,R2.1625024221773247,target.9000740940114079 best known; explicit p_outer uniform H6=ker(1,2,3,1,2,3) support16807 verified P6 gives Rphi2.460887309354/R2 2.301911489432; outer ray t.001 .312993/.165283,t.1 .710510/.442205,t.5 1.776282/1.511383,t1 2.460887/2.301911; all tested mixes above baseline; no Rphi≤0/lower point; generic nonproduct Rphi right derivative +∞ barrier (deterministic levels1,2,4,5; φ(1−ε)≈(ε/2)ln(1/ε)); R2 levels0,3 analytic first variation NOT computed; no global/local proof; raw interior Hessian not certificate. Phase15 support-size bound REFUTED global H×H; Phase16 E[Z] identity false p2; carried m4 Q_H² product225 best/no≥226/α∈[225,299] open (no updates; Pod L/A absent); α(Q_H²)=21 oldQ3 exact finite; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-18 focus: audit Phase18 optimization/proof claims for R_J/R_full.
- **Evidence files:**
  - runs/phase17/pod_v_verify/PHASE17_VERIFICATION.md
  - PHASE17_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase17 open obligations carried; Phase18 R_J/R_full optimization/proof claims untested

### P18-RESULT-SEARCH — Phase 18 direct search/optimization for R_J/R_full: NO R_J<=0, R_full<=0, or feasible point below H u1 .08125121108865; H n3 u1 remains sampled min (H×H .16250242=2H); searches non-exhaustive no uniform/global proof/counterexample; R_J,R_full valid; H boundary finite positive first slopes; p_outer n6 R_J2.239112264/R_full2.184750498 >H×H; all tested mixes above; no Theta(C7) bound

- **Pod/source:** E/S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE NEGATIVE SEARCH/OPTIMIZATION EVIDENCE (R_J/R_FULL VALID BOUNDS POSITIVE ALL TESTED; NO R_J<=0/R_FULL<=0 AND NO FEASIBLE BELOW-H POINT FOUND; H U1 .08125121108865 SAMPLED MIN, H×H .16250242=2H; SLSQP 5E-11 BELOW-H IS INFEASIBLE P_MIN<0 SLACK NOT COUNTEREXAMPLE; N6 OUTER/MIXES ABOVE BASELINE; FINITE SLOPES POSITIVE; SAMPLES NOT EXHAUSTIVE NO GLOBAL/UNIFORM PROOF/COUNTEREXAMPLE) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-18 direct search/optimization audit (w1,w3,w4,w5; Pod E/S; w2 via messages): all four valid lower bounds R_phi,R2,R_J,R_full; R_J=Σ_i−ln(E C_i)−target≤R2 by per-level Jensen; R_full=−ln C_full−target≤H−L by full-row Renyi-2 H(K_x)≥−lnC_x plus Jensen across x; R_rep≤R2≤Rphi≤H−L; R_J≤R2≤H−L; R_full not ordered vs R2/R_J/R_rep. Known values: H n3 u1 R_J=R_full=R2=.08125121108865, target .4500370470057, H−L .294034635; H×H n6 R_J=R_full=R2=.1625024221773=2H. R_J/R_full values p1 .2049999034/.2049999034; p2 .2346965315/.2609146756; p1⊗p2 .4396964349/.4659145790; p2² .4693930629/.5218293512; p1⁴ .8199996136/.8199996136; H s=.6 .16662106 both; uniform n1/2/3 .70359941/1.40719882/2.11079823 both; S62 .21074461/.24157123; S65 .23244166/.25948500; p* .25273391/.23834819; S20 .19338871/.21028498; BranchA .20850467 both. All positive. Result: NO R_J≤0/R_full≤0 and NO feasible point below H u1 (.0812512111) found. H n3 u1 remains sampled minimum for both; H×H doubles .16250242. Optimizations: Pod S w1 P3 face dim218 (rank125/nullity218): SLSQP from H gives R_J .081251211036 (~5e−11 below H) but p_min≈−2.01e−13 negative ⇒ infeasible numerical slack, NOT a counterexample/not genuine below-H; R_full H_eps1e−3 .08243865>H; Powell R_full .0812512111=H; SLSQP hull R_full .0812512120 above H, R_J .0812612356>H. 12 random LP vertices min R_J .48490059/R_full .41243504; H→vertices slopes min R_J1.64067/R_full1.04471; H→uniform slopes R_J2.19117/R_full1.18632 positive finite. w3 12 random n3 vertices min R_J .50921057/R_full .47428273;60 n3 mixtures min .57579958/.49898016; coset lines min H endpoints/interior higher; n2 random verts R_J .2804-.4173,R_full .2683-.3778>p2. Pod E w4 192 rows incl60 n2 LP vertices,25 n3 LP vertices,random mixtures,n4/n6 products: min_RJ_all=min_Rfull_all=H at t=0; any_RJ≤0=[],any_Rfull≤0=[]; n2 vertices min .29334439/.26174244; n3 vertices min .48759280/.45416616. Pod E w1 n1 multistart p1 min .2049999034 both; n2 p2 min R_J.2346965315/R_full.2609146756; 500 n3 mixtures/ray samples keep H. Pod E w2 98 points min H; rays/gradients from H positive (slopes R_J1.82-2.19,R_full1.09-1.23 at1e−4); interior best R_full .0817312>H; projected-gradient line search .09323800→.08173124 never below. n6 products: p2² R_J.46939306/R_full.52182935; p1⁴ .81999961; p1²⊗p2 .64469634/.67091448; p1⁵1.02499952; S20² .38677742/.42056996; tensor additive exact. n6 nonproduct outer p_outer uniform H6 support16807: R_J=2.239112263965,R_full=2.184750497754 (R2=2.301911489432; R_full<R_J<R2 here), p_t ray increases monotonically; slopes Rphi9.808188,R2 2.560748,R_J2.191171,R_full1.186316 all positive finite (deterministic C_i=1−a_i t gives −ln(E C_i)≈a_i t positive; NO φ-type +∞ barrier for R_J/R_full). Pod E w4 n6 R_full-only coset mixes .163888/.176515/.235915/.586117/.865219≥base .162502423; uniform mixes .163222/.169894/.203830/.489126/1.192521/4.221596≥base; all tested nonproduct mixtures above H×H for R_full; dense n6 outer R_J not computed (w3 note). NO feasible below-H/H×H or R_J≤0/R_full≤0 found. Searches non-exhaustive over P2/P3 dim218/P6; no exhaustive/global lower bound/exhaustive proof; no uniform proof R_J≥c n or R_full≥c n or R2/Rphi; H boundary deterministic rows C_i=1, R_J/R_full finite slopes positive no φ kink, no ordinary Hessian/convexity certificate; per-coordinate positivity fails at H deterministic levels; prefix sums empirical only; KKT/potential no lower bound; tensor only products; nonlinear p2/S62/S65 exist. No certified-global counterexample. Conditional only R_J≥c n or R_full≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; no unconditional; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
  - runs/phase18/pod_s_spectral/PHASE18_RESULTS.md
  - runs/phase18/pod_v_verify/c7-v-w1/submission.json
  - runs/phase18/pod_v_verify/c7-v-w4/submission.json
  - runs/phase18/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - H R_J=R_full=R2 .08125121108865; p2 RJ.2346965315/Rfull.2609146756; p1⊗p2 .4396964349/.4659145790;p*.25273391/.23834819; H×H .1625024221773=2H; w1/w3/w4/w5 agree
  - SLSQP tiny below-H R_J .081251211036 has p_min≈−2.01e−13 negative infeasible slack—not feasible counterexample; feasible min H; w4 192 rows min at H any<=0 []; w2 98 points min H; p_outer R_J2.239112264/R_full2.184750498 >H×H; slopes positive finite; no proof
- **Proof gaps:**
  - No feasible R_J/R_full≤0 or below-H point found; searches non-exhaustive P2/P3/P6; no global lower bound/minimum proof; no uniform positivity R_J/R_full≥c n>0 all window minimizers; no induction/potential/KKT/Hessian certificate; no counterexample; conditional only; no Theta(C7) bound

### P18-W1-REPRO — w1 phase18 final: R_full validity confirmed; R_J/R_full search positive all tested min H .0812512111 no negative/below-H; no proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (R_FULL VALIDITY CONFIRMED; R_J/R_FULL POSITIVE TESTED MIN H+.0812512111, NO NEGATIVE/BELOW-H FEASIBLE POINT; TINY SLSQP SLACK NOT COUNTEREXAMPLE; SAMPLES NON-EXHAUSTIVE NO UNIFORM/GLOBAL PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase18 final: 108 files; ALL_PHASE18_SELFTESTS_PASSED, PHASE18_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 1f3ca0a8244ae6bb1a60e6666c7cfe4277045ee00a08e47b8b7c8af96ac6c631 (104 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. R_full validity CONFIRMED; prior Phase17 exploratory wording superseded: C_full=Σ_x p_x C_x=Σ_x p_xΣ_yK_x(y)²=m^-2Σp_xp_y²W²; H(Y|X)=Σp_xH(K_x)≥Σp_x(−lnC_x)≥−lnC_full (Renyi-2+Jensen) ⇒ R_full=−lnC_full−target≤H−L valid. Not ordered vs R2 generally; abstract-joint witness in w5 unnormalized invalid flagged by w2; w2 normalized Monte Carlo example R_full1.01613556>R2.93996460 exists; all window tested rows R_full≤R2 empirical only. R_full not R_rep/false E[Z]. Own values R_J/R_full/R2/R_rep/Rphi/gap: p1 .20499990/.20499990/.26396303/.20499990/.32795693/.32837590; p2 .23469653/.26091468/.31146875/.25355816/.43168535/.44801049; p1².40999981/.40999981/.52792605/.40999981/.65591386/.65675179; p1³.61499971/.61499971/.79188908/.61499971/.98387080/.98512769; p1⊗p2.43969643/.46591458/.57543177/.45855807/.75964228/.77638639; H u1 .08125121/.08125121/.08125121/.08125121/.15249066/.29403464; H s=.6 .16662106 both; uniform n1/2/3 .70359941/1.40719882/2.11079823 both R_J=R_full=R2,Rphi.73993289/1.47986578/2.21979867; H×H .16250242 all=R2=Rrep,Rphi.30498133,gap.58806927. Own rows R_J≤R2,R_full≤R2,R_full≤H−L all positive; R_full>R_J p2/p1⊗p2 (+.026218145),equal H/powers/uniform/H×H. Pod E w5 PASS matches within3e−6; S62 .21074461/.24157123; S65 .23244166/.25948500; p*.25273391/.23834819; S20 .19338871/.21028498. Optimization/search: Pod S w1 n1/n2/n3 SLSQP/random/LP vertices/rays best H R_J=R_full=.0812512111; random vertices RJ≥.47,Rfull≥.41; H→uniform slopes RJ+2.19117,Rfull+1.18632; H→vertices positive (min RJ+1.64067,Rfull+1.04471). Tiny SLSQP R_J .081251211036 (~5e−11 below H) has p_min−2e−13 negative numerical H NOT genuine counterexample; no Hessian/global certificate. Pod E w4 192 rows min both H at t=0; any_RJ≤0[],any_Rfull≤0[]; Pod S w3 12 n3 vertices min RJ.50921/Rfull.47428;60 mixtures .57580/.498980; coset lines return H; n6 saved R_J H×H .16250242,nonproduct mixtures .944454+>baseline; Pod S w4 rays finite positive slopes; deterministic C=1−a t gives −ln(E C)≈a t positive no φ+∞ barrier; p_outer n6 R_full2.184750498,target1.858618357>H×H; dense n6 outer R_J not computed. NO uniform/analytical/induction/local/global proof R_J≥cn or R_full≥cn; H boundary deterministic rows C_i=1 ordinary Hessian unusable; no local/global cert; no counterexample. Carried m4 Q_H² product225 best/no≥226/α∈[225,299] open; α(Q_H²)=21 oldQ3; m4 phase13 alpha valid; B&B LB0; rational lower valid weak; no new Theta bound. Receipts rj_rfull_phase18_audit.json,phase18_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase18/pod_v_verify/c7-v-w1/submission.json
  - runs/phase18/pod_v_verify/c7-v-w1/README.md
  - runs/phase18/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash1f3ca0a8...104 files; R_full proof/values; H×H=2H; search min H, any<=0[]; SLSQP 5e-11 below-H infeasible p_min<0 not counterexample; no proof

### P18-CORR-REGISTER — Phase-18 corrections register

- **Pod/source:** V (phase18 corrections register)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** CORRECTED/OPEN (R_FULL VALID CONFIRMED; R2/R_FULL NON-ORDERED; W5 RAW 4.439 WITNESS INVALID/NORMALIZED W2 EXAMPLE; W3/W4/W1 PHASE17 MISLABELS RETRACTED; SLSQP 5E-11 BELOW-H INFEASIBLE SLACK NOT COUNTEREXAMPLE; R_J/R_FULL POSITIVE ALL TESTED MIN H+.0812512111 NO FEASIBLE BELOW-H/≤0; SAMPLES ONLY NO GLOBAL/UNIFORM PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-18 corrections: (a) R_FULL VALIDITY CONFIRMED across pods: R_full≤H−L proven (full-row Renyi-2 H(K_x)≥−lnC_x + Jensen across x); w3 explicitly RETRACTS Phase17 claim R_full invalid/unproved (accepted sign-flipped counterexample wrongly); w4 RETRACTS Phase17 'R_full empirical/not valid'; w1 RETRACTS exploratory wording; root Pod E records correction. R_full&R2 not ordered; w3 phase17 q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 sign error: E lnZ−lnCfull=−.056048 ⇒ R2−R_full=+.056048>0, example R_full<R2 satisfies; w5 Phase18 interim erratum agrees it is NOT counterexample (earlier w5 Phase17 statement sign-reversed). (b) w5 Phase18 `abstract_joint_witness` R_full=4.4394>R2=.0173 is INVALID: q entries sum Z=.0236022471342 not1; raw unnormalized sums px=Σq not probabilities; normalize q/Z: C_full_norm=.50007447,R_full_norm=.69299825,R2_norm=.73283240 ⇒ R_full<R2; normalized witness does NOT witness non-ordering. w2 Monte Carlo 200k normalized Dirichlet 2×2×2 found 58,524 with R_full>R2; valid normalized example q=[[[.12237198,.00266361],[.240605,.19592929]],[[.17724586,.18723924],[.00067324,.072727177?]]]] (w2 exact best example in receipt; R_full1.01613556>R2.93996460≤H); cite w2 normalized example or state not ordered without invalid raw witness. Root must NOT cite R_full=4.439>R2=.0173; w3 final repeating 4.439/abstract witness should be corrected. Non-ordering itself remains true. (c) SLSQP Pod S w1 R_J .081251211036 (~5e−11 below H) has p_min≈−2.01e−13 negative ⇒ infeasible numerical slack/H numerical noise NOT genuine below-H counterexample; feasible tested points min H. R_full H_eps1e−3 SLSQP failed status4 .08243865>H; Powell R_full=H. No feasible below-H/R_J≤0/R_full≤0 found; searches non-exhaustive P2/P3/P6; no global/uniform proof; no certified counterexample. (d) R_J/R_full H boundary finite positive first slopes (R_J~2.19,R_full~1.19 uniform ray); no φ-type +∞ barrier for these (unlike Rphi); R_full not always≤R_J (p2 Rfull.26091468>R_J.23469653>R_rep.25355816? order w1 says Rfull>R_J; p* Rfull.23834819<R_J.25273391). R_J/R_full both valid. p_outer n6 R_J2.239112264,R_full2.184750498; R2 2.301911489; ray slopes Rphi9.808188,R2 2.560748,RJ2.191171,Rfull1.186316; dense n6 outer R_J not computed by w3; Rfull computed. (e) No uniform proof R_J/R_full≥cn; per-coordinate positivity fails H deterministic levels; prefix empirical only; no KKT/potential; no global/minimum proof; no counterexample. (f) Carried Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open (no phase18 update; Pod L/A absent); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open. Phase18 dirs Pod E/S/V; no Pod L/A/T; Pod E root has PHASE18_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root complete PHASE18_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER; w1/w3/w4/w5 submissions present; w2 submission absent at final ledger build (its audits covered via messages/w1/w3/w4/w5: R_full validity, normalized non-ordering example, 98 points, witness normalization correction); no Pod V pycache. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
  - runs/phase18/pod_s_spectral/PHASE18_RESULTS.md
  - runs/phase18/pod_v_verify/c7-v-w1/submission.json
  - runs/phase18/pod_v_verify/c7-v-w3/submission.json
  - runs/phase18/pod_v_verify/c7-v-w4/submission.json
  - runs/phase18/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - R_full valid confirmed w1/w3/w4/w5; w3 q1 example R_full<R2 not counterexample; w5 abstract witness unnormalized q sum .023602→normalized R_full.692998<R2.732832 invalid; w2 normalized MC R_full>R2 example1.01614>.93996 valid; SLSQP below-H p_min−2e−13 infeasible slack; H best feasible; no proof

### P18-RFULL-VALID-LOWER-BOUND — R_full=−ln C_full−target is a VALID lower bound on H−L: H(Y|X)≥Σp_xH(K_x)≥Σp_x(−lnC_x)≥−lnΣp_xC_x; C_full=Σp_xC_x=m^-2Σp_xp_y²W²; not ordered vs R2; values verified; no negative

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** R_full valid: C_x=Σ_yK_x(y)²; H(Y|X)=Σ_x p_x H(K_x)≥Σ_x p_x H2(K_x)=Σ_x p_x(−lnC_x) [conditional Rényi-2]≥−ln Σ_x p_x C_x=−ln C_full [Jensen]; hence R_full:=−ln C_full−target≤H(Y|X)−target=H−L. C_full=Σ_xp_xC_x=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W² (full-row collision; not E Z). R_full independent of R2; not ordered in general; does NOT need R_full≤R2. My independent receipt outputs/211_Rfull_values.txt: p1 Rfull .2049999034; p2 .2609146756 (C_full .612973524595; Rfull−R2 −.0505540705); p1² .4099998068; p1³ .6149997102; p1⊗p2 .4659145790 (C_full .435050164065); H u1 .0812512111; H .6 .1666210574; uniform n1/2/3 .7035994108/1.4071988216/2.1107982324; H×H .1625024222=2H. R_full≤H−L true all pilot (gaps H-L: p1 .328376,p2 .448010,p1⊗p2 .776386,H .294035,uniform etc); R_full≤R2 held all structured tested rows empirically (gaps .046–.177 or0) but no theorem; both valid bounds. w3 phase17 retraction correct: q1 example E[−lnZ]=.368706>.312658=−lnC ⇒R_full=.312658≤R2=.368706. Root corrected R_full status; valid search target. No negative R_full found; min H .08125121 both.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
  - runs/phase18/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase18/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase18_report.txt
- **Laws checked:**
  - H(K)≥H2(K)=−lnΣK² per x; Jensen −ln convex: Σp(−lnC_x)≥−lnΣpC_x; gives R_full≤H(Y|X)≤? H(Y|X)−target=H−L
  - R_full valid regardless of R2 order; C_full formula m^-2Σp_xp_y²W²; target=nΛln1/s
  - R_full/R2 not universally ordered; both ≤H−L; R_full positive tested only, uniform proof missing
- **Exact checks / receipts:**
  - MY receipt211 Rfull values p1 .2049999034,p2 .2609146756,p1⊗p2 .4659145790,H .0812512111,H.6 .1666210574,uniform .7035994108/1.4071988216/2.1107982324,HxH .1625024222; Rfull≤gap all true; Rfull−R2 p2 −.0505541,p1⊗p2 −.1095172,H0
  - w5 PASS6/6 known values, Rfull≤gap all19; root corrected; w3 retraction; no negative Rfull
- **Proof gaps:**
  - R_full valid lower bound but uniform positivity R_full≥cn unproved; no negative counterexample; no complete proof Θ.
- **Prior-art note:**
  - Phase17 synthesis correction; w3 phase18
- **Notes:**
  - R_full valid on H−L; not ordered vs R2; values positive tested.

### P18-OPTIMIZATION-NO-NEGATIVE-NEGATIVE-COVERAGE — Direct optimization/search finds no R_J≤0/R_full≤0 and no point below H .0812512111: w2 P3 98 points/slopes positive; w1 n1/n2/n3 multistart; w4 60 n2 LP vertices+25 n3 vertices+192 rows+products/n6 R_full mixtures; w3 rays; w5 PASS6/6; finite non-exhaustive, H global minimizer over P3/P6 open

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** All tested optimization/search points have R_J,R_full≥H u1 .0812512111>0; no negative/below-H found. w2 n3 P3 dim218 (rank W3=125,nullity218): 98 points (H,uniform,interior .99H+.01U,p1³,p1⊗p2,10 LP vertices+80 mixtures) min both H; right slopes at H along (1−t)H+tq at t=1e−4 all positive R_J 1.81757–2.19117,R_full 1.08918–1.22579; min full segments R_J .08143–.08147,R_full .08136–.08137; SLSQP convex hull R_full .0812512120>H,R_J .0812612356 iter-limit; Powell R_full=H; interior projected-gradient finite-diff norm9.1577 line search .093238→.08173124 toward H, never below, min p≈1.18e−6. w1 SLSQP multistart: n1 p1 min .2049999034 both; n2 p2 min R_J .2346965315,R_full .2609146756; n3 sample H .0812512111; 500 mixtures/lines/kernel dirs no below. w4 192 rows incl60 random n2 LP vertices min R_J .29334439 (R_full .26174244),80 n2 mixtures min R_J .60897384;25 n3 LP vertices min R_J .48759280 (R_full .45416616); n4 products p2² R_J .46939306/Rfull .52182935,p1⁴ .81999961 both,p1²⊗p2 .64469634/.67091448,S20² .38677742/.42056996; n6 R_full-only mixtures around H×H base .162502423 with coset/uniform all≥base; tensor additive. w3 rays H→uniform/p1³/p1⊗p2 all≥H, increase near t=0; R_full nonmonotone along H→p1³ but >H. w5 PASS6/6 audit; all searches finite/non-exhaustive over P3 dim218/P6; H boundary local min tested, global minimizer over full face open; n6 non-product only limited R_full mixtures, complete n6 face optimization open; no proof/uniform positivity; no negative. s=.6 local KKT values positive (S62 .21074461/.24157123,S65 .23244166/.25948500,p* .25273391/.23834819,S20 .19338871/.21028498,Hdef .16662106).
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
  - runs/phase18/pod_e_entropy/members/c7-e-w1/outputs/optimize_rj.json
  - runs/phase18/pod_e_entropy/members/c7-e-w2/outputs/01_face_opt.json
  - runs/phase18/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase18/pod_e_entropy/members/c7-e-w4/outputs/search_rj_rfull.json
  - runs/phase18/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase18_report.txt
- **Laws checked:**
  - SLSQP/Powell/interior projected gradient are local numerical optimizers, not global certificates; P3 nonconvex boundary H (C=1 kink/no ordinary Hessian); ray positivity finite t grid only
  - w4 LP vertices and mixtures; n6 R_full-only tensor operator; no negative found; all values positive; H global minimizer open
  - R_J/R_full valid lower bounds; no proof uniform; s=.6 local non-global
- **Exact checks / receipts:**
  - w2 summary count98 any_RJ_le_0False any_Rfull_le_0False min H .0812512111; slopes positive min1.81757/1.08918 max2.19117/1.22579; interior best Rfull .081731238>H .081251211
  - w1 n1 best .2049999034,n2 .2346965315/.2609146756,n3 H; w4 min_RJ_all H,min_Rfull_all H,any_RJ<=0[],any_Rfull<=0[],192 rows; w4 n2 LP min .29334439,Rfull .26174244; n3 min .48759280/.45416616
  - w3 rays min t=0 H, values increase; w5 PASS6/6; no negative
- **Proof gaps:**
  - Finite/local search negative coverage only; H global minimizer on P3/P6 unproved; n6 non-product only limited R_full; no uniform positivity proof; no certified counterexample.
- **Prior-art note:**
  - Phase18 w1-w5; Phase17 synthesis
- **Notes:**
  - No negative/below-H found; local/nonexhaustive only.

### P18-TENSOR-ADDITIVITY-VALID — R_J,R_full,R2,Rφ additive on tensor products; C_full multiplicative; H×H=.1625024222=2H, p2² R_full=.52182935=2*.26091468, p1^4 .81999961, p1⊗p2 .46591458=.20499990+.26091468; verified w3/w4/w5

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For product q_{p⊗r}=q_p⊗q_r: sequential C_i sequences concatenate; C_full(p⊗r)=C_full(p)C_full(r) since K rows product and Σ_yK² multiplies; E C_i blockwise; target additive; hence R_J,R_full,R2,Rφ additive (C_full multiplicative; E Z multiplicative for Rrep). Verified w3 tensor checks residual≤1.5e−14; w5 tensor additivity PASS: H×H=2H all bounds; p1⁴=4p1; p2² R_J .46939306=2*.2346965315,R_full .52182935=2*.2609146756; p1²⊗p2 R_J .64469634,R_full .67091448; H×H R_J=R_full=.1625024222. H^m m*.0812512111; p1^m m*.2049999034; uniform n*.7035994108; positive linear all powers. Additivity valid algebra; does not prove uniform positivity all nonproduct global minimizers.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/members/c7-e-w3/outputs/01_face_mixture_RJ_Rfull.json
  - runs/phase18/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase18_report.txt
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
- **Laws checked:**
  - q product; K rows product; C_full product; C_i concatenation; R_J/R_full/R2/Rφ additive
  - Tensor additivity valid for products only; non-product nonlinear points p2/S62/S65 exist; not all global minimizers are products
  - w5 tensor checks
- **Exact checks / receipts:**
  - H×H .1625024222=2*.0812512111; p2² Rfull .52182935=2*.2609146756; p1⁴ .81999961; p1⊗p2 Rfull .465914579=.204999903+.260914676; w3 residual≤1.5e−14; w5 PASS
- **Proof gaps:**
  - Tensor additivity valid; uniform positivity on nonproduct global minimizers unproved; no complete proof.
- **Prior-art note:**
  - Phase14-18
- **Notes:**
  - Additivity valid; products positive; nonproduct open.

### P18-W5-ABSTRACT-WITNESS-NORMALIZATION-ERROR — w5 abstract joint witness for R_full>R2 is INVALID: q_entries sum to Z=.023602247 not 1; raw R_full=4.4394>ln8 impossible; normalized q gives R_full=.692998<R2=.732832 (satisfies!), so not a witness; non-ordering true via valid normalized MC example R_full=1.016136>R2=.939965; root JSON cites invalid 4.439/.0173; fix w5/root

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** w5 phase18 `abstract_joint_witness` q_entries (X=2,Y1=2,Y2=2) **sum to Z=.0236022471342, not1**; abstract_vals uses px=row sums unnormalized, K=q/px conditional but C_full=Σpx Cx raw=.01180288127, R2 raw=.01729649131. Raw R_full=−ln C_full=4.4394116019 > ln8=2.0794415 and > any H(Y|X), impossible for a probability joint. Normalizing q→q/Z: px=[.4314953,.5685047], C_full_norm=.5000744718, **R_full_norm=−ln C_full_norm=.6929982480**, **R2_norm=.7328323958**, difference **−.0398341478 ⇒ R_full<R2: normalized witness SATISFIES R_full≤R2**, not a witness. My receipt outputs/212_Rfull_nonoedering_check.txt. Root PHASE18_RESULTS.json correction cites 'abstract witness R_full=4.4394>R2=.0173; w5'—invalid; w5 report PASS6/6 includes check R_full.non_ordering_witness computed on unnormalized q; must normalize/replace. **Non-ordering R_full vs R2 is nevertheless TRUE:** my Monte Carlo 200000 normalized Dirichlet 2×2×2 joints found58524 with R_full>R2; valid normalized example q2=[[[.12237198,.00266361],[.240605,.19592929]],[[.17724586,.18723924],[.00067324,.07327177]]] (sum1.0) gives R_full=1.0161355544>R2=.9399645877, both≤H(Y|X)≤ln4; receipt212. w3 phase17 sign-retraction correct; R_full valid on H−L; nonordering needs valid normalized witness only, not invalid raw fractions. No effect on R_full validity or search results; correct w5 report/root JSON.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.json
  - runs/phase18/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase18_report.txt
  - runs/phase18/pod_e_entropy/members/c7-e-w5/scripts/phase18_harness.py
  - runs/phase18/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - Probability joint must sum to1; R_full=−ln C_full≤H(Y|X)≤ln|Y| for valid joint; raw R_full4.439>ln8 proves q unnormalized/invalid
  - Normalization q/Z scales C_full by 1/Z? raw C_full=Z*Cfull_norm; normalized Rfull=rawRfull+lnZ=.692998; R2_norm=rawR2/Z=.732832; flips inequality
  - Monte Carlo normalized valid joints confirm non-ordering true; valid example Rfull1.0161>R2.93996≤H≤ln4
- **Exact checks / receipts:**
  - w5 q sum Z .023602247134202697; raw Rfull4.4394116019 > ln8 2.0794415417; normalized Rfull .69299824798<R2 .73283239579 diff−.03983414781
  - valid q2 sum .99999999; normalized Rfull1.0161355544>R2.9399645877 both≤ln4=1.3862943611? Wait H(Y|X)≤ln4=1.386 yes; receipt212
  - w5 report grep R_full=4.4394>R2=.0173; root JSON cite; R_full nonordering true via MC but witness invalid
- **Proof gaps:**
  - w5 witness normalization invalid: raw/entropy bound violation; normalized flips; non-ordering conclusion true via valid witness; root JSON/w5 PASS check must be corrected. R_full validity/search unaffected.
- **Prior-art note:**
  - w5 phase18; w3 phase17
- **Notes:**
  - Fix witness normalization; nonordering true but cited witness invalid.

### P18-UNIFORM-PROOF-MISSING-CONDITIONAL — No uniform proof R_J≥cn or R_full≥cn (or R2/Rφ); searches local/nonexhaustive; H boundary local min tested, global minimizer over P3 dim218/P6 open; n6 nonproduct only limited R_full mixtures; per-coordinate delta negative; no potential/KKT; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No uniform proof R_J≥cn or R_full≥cn (or R2/Rφ) obtained; no certified counterexample R_J≤0/R_full≤0; all tested positive empirical. H u1 .0812512111 minimum known both; H boundary C=[.5878,1,1], deterministic levels C2=C3=1; per-coordinate delta at H [+.381276,−.150012,−.150012]; S62/S65 level3 negative; R_full has no per-level split; C_i∈[1/3,1], C_i=1 deterministic; no KKT/PZ/potential link; ordinary Hessian unavailable at H kink; Phase16 interior .99H+.01U Hessian indefinite. Searches finite/nonexhaustive P3 dim218/P6: w2 98 tested local points/rays; w1 multistart; w4 192 rows incl LP vertices/products and limited n6 R_full-only mixtures; n6 nonproduct R_J not computed, complete face open; H global minimizer over P3/P6 unproved. Conditional only: R_J≥cn⇒R2≥cn⇒H−L≥cn or R_full≥cn⇒H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; H c=.027083737⇒β=.022583; all unproved. No unconditional Θ; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
  - runs/phase18/pod_e_entropy/LEDGER.md
  - runs/phase18/pod_e_entropy/BLOCKER.md
  - runs/phase18/pod_e_entropy/members/c7-e-w2/outputs/01_face_opt.json
  - runs/phase18/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase18/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - R_J≤R2≤H−L and R_full≤H−L valid; uniform pos would imply H−L≥cn⇒TRMI(c/lnθ)>0 conditional phase7
  - No proof uniform; all searches local/finite non-exhaustive; H boundary kink; global minimizer open; n6 nonproduct limited
  - Conditional only; no unconditional Θ
- **Exact checks / receipts:**
  - min both H .0812512111 c .027083737 β .022583; w2 98 any≤0 false; w1/w3/w4 positive; w5 PASS6/6 (witness issue); no negative
  - per-coordinate delta H [+.381276,−.150012,−.150012], S62/S65 negative level3; P3 dim218; n6 only R_full mixtures around H×H
  - K1 .092765173 gap .000491897; corridor unchanged
- **Proof gaps:**
  - No uniform proof R_J/R_full/R2/Rφ; H global minimizer on P3/P6 open; n6 non-product incomplete; no certified counterexample; conditional only; no unconditional Θ.
- **Prior-art note:**
  - Phase18 w1-w5; Phase17
- **Notes:**
  - No proof; local positives only.

### P18-ROOT-DOCS-AUDIT-WITNESS — Root Pod E PHASE18_RESULTS/LEDGER/BLOCKER/POD_REPORT honest: R_full valid, search no negative/below H, local/nonexhaustive, no uniform proof; root JSON cites invalid w5 abstract witness R_full=4.4394>R2=.0173; w5 PASS6/6 check on unnormalized q invalid; fix; otherwise accurate, w2 late present, no proof overclaim

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE18_RESULTS/LEDGER/BLOCKER/POD_REPORT accurate: R_full valid on H−L via full-row Rényi-2+Jensen; w3 phase17 sign error retracted; R_full/R2 not ordered general; all tested R_full/R_J positive min H .0812512111; w2 98 points/slopes positive, w1 multistart, w4 192 rows, w3 rays, w5 PASS6/6; searches finite/nonexhaustive, H boundary local min only, global over P3/P6 open; n6 only limited R_full mixtures, nonproduct R_J not computed; no uniform proof/no negative; conditional only; no unconditional Θ; corridor unchanged; α(C7⁴)=108 never upper. **Residual error:** PHASE18_RESULTS.json correction cites w5 abstract witness 'R_full=4.4394>R2=.0173' as non-ordering evidence; w5 q unnormalized sum.0236022 and raw Rfull>ln8 impossible; normalized q gives R_full=.692998<R2=.732832 (satisfies); w5 PASS check must use normalized valid witness (my MC q2 Rfull1.0161>R2.93996 valid) or drop invalid values. Markdown root only lists PASS check name, but JSON cites bad numbers; w5 report/README claim witness Rfull4.4394>R2.0173; fix report. Other: w2 output late but root notes present; w5 audit passes6/6 including invalid witness check. Root does not claim proof/global optimum; no overclaim beyond bad witness; no n6 nonproduct R_J optimization. No other phase18 ent claims; alpha108 never upper.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.json
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
  - runs/phase18/pod_e_entropy/LEDGER.md
  - runs/phase18/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase18_report.txt
  - runs/phase18/pod_e_entropy/members/c7-e-w5/scripts/phase18_harness.py
- **Laws checked:**
  - root main verdicts honest: R_full valid, no negative/below-H, local/nonexhaustive, no uniform proof, conditional only, no unconditional Θ
  - w5 witness normalization invalid; valid normalized example exists; root JSON cites invalid raw values; fix
  - w2 late output present and consistent; w5 PASS checks include invalid witness; n6 nonproduct only R_full mixtures
- **Exact checks / receipts:**
  - root values Rfull/RJ match receipt211/w5 known values; no negative; min H .0812512111; P3 dim218; w2 slopes positive; w4 192 rows
  - w5 q sum Z.023602247; rawRfull4.4394>ln8 2.0794 impossible; normalized .692998<.732832; valid MC q2 Rfull1.016136>R2.939965 (receipt212)
  - root JSON correction string contains 4.4394>.0173; w5 report/README same; fix
- **Proof gaps:**
  - Root JSON/w5 invalid witness must be corrected; main verdicts honest; no uniform proof R_J/R_full; no certified counterexample; no global P3/P6 optimality; no complete proof Θ.
- **Prior-art note:**
  - Pod E phase18 roots/w1-w5
- **Notes:**
  - Honest no proof; w5 nonordering witness unnormalized; nonordering true via valid example.

### P18-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_J/R_full/R2/Rφ≥cn or true entropy gap/weak TRMI; prior Phase17 R_J valid positive tested, R_full now valid on H−L; Phase16 E Z identity false actual Rrep positive tested; Phase15 support refuted; Phase14 Rφ/R2 valid; CE/Fourier/alpha finite/108 retraction; K1; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase18; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/R_full/R2/Rφ uniform positivity, Λ lower bound all unproved; no certified-global counterexample (no R_J≤0/R_full≤0 found); positivity tested/local empirical only. Prior: phase17 R_J valid Jensen positive tested min H .08125121 unproved; R_full then candidate/unproved but now valid H−L via full-row Rényi-2+Jensen; phase17 w3 sign error on R_full≤R2 retracted; phase16 proposed E Z identity false p2 actual .6174995 vs candidate .6129735; actual Rrep positive tested min H .08125121 unproved; phase15 support-size bound H(Y|X)≥E[L(a)] REFUTED global H×H EL2.1969648>HYX1.4881434; phase14 chain/φ valid Rφ/R2 positive tested; phase11 CE binary target refuted; phase12 Fourier-width refuted/Gibbs dual upper direction; phase13 finite m4 alpha direct closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional bounds only (1/16→3.3141480544,1/32→3.3161364819,.09→3.3121615592,β0→3.3127793430,.005→3.3174837906); K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper; no finite-only promotion.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_RESULTS.md
  - runs/phase18/pod_e_entropy/LEDGER.md
  - runs/phase18/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - R_full≤H−L valid; R_J≤R2≤H−L valid; R_full/R2 not ordered; all tested positive; uniform proof missing
  - prior refutations/finite alpha status unchanged; alpha(C7⁴)=108 never upper; corridor unchanged
  - conditional only; no unconditional Θ
- **Exact checks / receipts:**
  - root honest no negative/no proof; w5 PASS6/6 (witness issue); K1 constants unchanged; alpha authority108..112 Lean114
  - my receipt211 Rfull values; receipt212 witness; prior receipts191/201/173
- **Proof gaps:**
  - Uniform R_J/R_full/R2/Rφ/true entropy gap/weak TRMI unproved; searches local/nonexhaustive; H global minimizer open; no certified counterexample; no complete proof Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–17; Phase18
- **Notes:**
  - No solution; R_full now valid on H−L, R_J valid; positivity tested only.

### P18-R1 — R_full valid lower bound on H−L; R_J valid; R_full/R2 nonordering; w3 sign-reversed counterexample correction.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID BOUND / NONORDERED VS R2 (PRIOR ERRATUM CORRECTED)  |  **Auditor:** c7-v-w3
- **Claim:** R_full valid lower bound on H−L; R_J valid; R_full/R2 nonordering; w3 sign-reversed counterexample correction.

### P18-R2 — R_J/R_full optimization on P2/P3 faces/random vertices/mixtures/products seeks below H or negative.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID SAMPLES / NO COUNTEREXAMPLE / GLOBAL OPEN  |  **Auditor:** c7-v-w3
- **Claim:** R_J/R_full optimization on P2/P3 faces/random vertices/mixtures/products seeks below H or negative.

### P18-R3 — n6/products/nonproduct mixtures R_J/R_full below H×H or negative; ray slopes; tensor additivity.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PRODUCTS/RAYS/SAMPLES; GLOBAL OPEN  |  **Auditor:** c7-v-w3
- **Claim:** n6/products/nonproduct mixtures R_J/R_full below H×H or negative; ray slopes; tensor additivity.

### P18-R4 — Uniform positivity proof/induction and complete Θ(C7) proof after Phase18.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Uniform positivity proof/induction and complete Θ(C7) proof after Phase18.

### C18-01 — Phase-17/18 correction independently verified: R_full:=−ln C_full−target with C_full=Σ_x p_x C_x=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W² IS a valid lower bound R_full≤H−L. Proof: H(Y|X)=Σ_x p_x H(K_x)≥Σ_x p_x[−ln C_x] (Shannon≥Rényi-2 for row K_x) ≥−ln(Σ_x p_x C_x)=−ln C_full (Jensen); subtract target. R_full and R2 NOT ordered in general. Earlier arbitrary-joint q=(.9,.05,.05),c=(.9,.5,.5): E lnZ=−.36870635, lnC_full=−.31265806; E lnZ−lnC_full=−.05604829, so R2−R_full=+.05604829 (R2>Rfull), NOT a refutation of Rfull≤R2; earlier sign reversed. Phase17 Pod E root and my Phase17 audit labeling R_full empirical/not valid were WRONG; corrected here and in Phase17 synthesis. My audit_rfull_valid.out recomputes p1,p2,H,Hs.6,uniform: Rfull .20499990,.26091468,.08125121,.16662106,.70359941/1.40719882/2.11079823 all ≤H−L gaps (.328376,.448010,.294035,.359072,.746648/1.493297/2.239945); Rfull=RJ at p1/H/uniform, p2 Rfull .260915>RJ .234697; Rfull<R2 all tested. Valid target; no proof uniform.

- **Pod/source:** ALL  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID CORRECTION/CERTIFICATION: R_FULL IS A VALID LOWER BOUND ≤H−L; R_FULL/R2 UNORDERED; PRIOR SIGN/OVERCLAIM ERROR CORRECTED; NO UNIFORM PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Phase-17/18 correction independently verified: R_full:=−ln C_full−target with C_full=Σ_x p_x C_x=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W² IS a valid lower bound R_full≤H−L. Proof: H(Y|X)=Σ_x p_x H(K_x)≥Σ_x p_x[−ln C_x] (Shannon≥Rényi-2 for row K_x) ≥−ln(Σ_x p_x C_x)=−ln C_full (Jensen); subtract target. R_full and R2 NOT ordered in general. Earlier arbitrary-joint q=(.9,.05,.05),c=(.9,.5,.5): E lnZ=−.36870635, lnC_full=−.31265806; E lnZ−lnC_full=−.05604829, so R2−R_full=+.05604829 (R2>Rfull), NOT a refutation of Rfull≤R2; earlier sign reversed. Phase17 Pod E root and my Phase17 audit labeling R_full empirical/not valid were WRONG; corrected here and in Phase17 synthesis. My audit_rfull_valid.out recomputes p1,p2,H,Hs.6,uniform: Rfull .20499990,.26091468,.08125121,.16662106,.70359941/1.40719882/2.11079823 all ≤H−L gaps (.328376,.448010,.294035,.359072,.746648/1.493297/2.239945); Rfull=RJ at p1/H/uniform, p2 Rfull .260915>RJ .234697; Rfull<R2 all tested. Valid target; no proof uniform.
- **Evidence files:**
  - runs/phase18/pod_v_verify/c7-v-w4/outputs/audit_rfull_valid.out
  - runs/phase18/pod_e_entropy/PHASE18_BRIEF.md
  - runs/phase18/pod_s_spectral/w5_phase18_audit/outputs/rj_audit.log
- **Laws checked:**
  - H(K_x)≥H2(K_x)=−lnΣ_yK_x(y)^2
  - Jensen E_q[−ln C_x]≥−ln E_q[C_x]=−ln C_full
  - subtract target => R_full≤H-L
  - Rfull vs R2 no general order; example sign corrected
- **Exact checks / receipts:**
  - audit_rfull_valid.out rows: Cfull p1.709737,Rfull.2049999; p2 Cfull.6129735,Rfull.2609147; H Cfull.5878472,Rfull.08125121; Hs.6 .5331606/.16662106; uniform; all Rfull<=gap true. Arbitrary E_lnZ−lnCfull−.056048; R2−Rfull+.056048. Matches Phase17 synthesis correction. Valid.
- **Proof gaps:**
  - No uniform R_full≥cn>0; R_full/R2 order open; no Rfull≤0 counterexample.
- **Prior-art note:**
  - Phase17 root mislabel; Phase17 synthesis correction; Phase18 brief.

### E18-01 — R_J direct optimization/search: R_J valid (per-level Jensen R_J≤R2); positive all tested; no R_J≤0. Min n1 p1 .20499990 exact; n2 p2 .23469653 (Rfull .26091468) vs random n2 vertices .28-.49; n3 H .0812512111 (min), SLSQP/trust starts from H_eps return near H; w1 random vertices/mixtures n2 60,n3 25; w4 192 rows n2/n3 vertices + mixtures; min always H t=0; e.g. H+p1³ t.01 R_J .101608, t.05 .180545; H+uniform t.01 .103200,t.05 .191763; H+p1xp2 t.01 .100447? etc all >H; n6 HxH baseline .16250242; HxH+Hc/uniform t.001 .163888/.163222, t.01 .176515/.169894,t.05 .203830>HxH; no negative. Tensor additive R_J; H^m=m*.08125121. No proof R_J≥cn; no counterexample.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID FINITE OPTIMIZATION NEGATIVE FOR R_J: MIN H .0812512111; NO R_J≤0 OR LOWER POINT; N6 MIXTURES ABOVE HXH; UNPROVED UNIFORM  |  **Auditor:** c7-v-w4
- **Claim:** R_J direct optimization/search: R_J valid (per-level Jensen R_J≤R2); positive all tested; no R_J≤0. Min n1 p1 .20499990 exact; n2 p2 .23469653 (Rfull .26091468) vs random n2 vertices .28-.49; n3 H .0812512111 (min), SLSQP/trust starts from H_eps return near H; w1 random vertices/mixtures n2 60,n3 25; w4 192 rows n2/n3 vertices + mixtures; min always H t=0; e.g. H+p1³ t.01 R_J .101608, t.05 .180545; H+uniform t.01 .103200,t.05 .191763; H+p1xp2 t.01 .100447? etc all >H; n6 HxH baseline .16250242; HxH+Hc/uniform t.001 .163888/.163222, t.01 .176515/.169894,t.05 .203830>HxH; no negative. Tensor additive R_J; H^m=m*.08125121. No proof R_J≥cn; no counterexample.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/PHASE18_BRIEF.md
  - runs/phase18/pod_e_entropy/members/c7-e-w4/outputs/search_rj_rfull.log
  - runs/phase18/pod_e_entropy/members/c7-e-w1/outputs/optimize_rj.json
  - runs/phase18/pod_e_entropy/members/c7-e-w3/outputs/01_face_mixture_RJ_Rfull.json
- **Laws checked:**
  - R_J=Σ−ln(E C_i)−target≤R2 valid; finite optimization/search results; tensor additivity
  - H sampled min; no R_J≤0; no uniform proof
- **Exact checks / receipts:**
  - Read Pod E w4 log/rows,w1 optimize,w3 rays; min H .0812512111; no negative; all mixtures >H; matches independent E C receipt. Valid finite negative; no proof.
- **Proof gaps:**
  - No uniform R_J≥cn; no global face proof; no counterexample.
- **Prior-art note:**
  - Phase17 R_J valid; phase18 direct search.

### E18-02 — R_full direct search (now valid target R_full≤H−L): positive all tested; no R_full≤0. Min H n3 u1 .0812512111; p1 .20499990; p2 .26091468; p1⊗p2 .46591458; p2² .52182935; p1⁴ .81999961; uniform .70359941/1.40719882/2.11079823; S62 .24157123; S65 .25948500; p* .23834819; S20 .21028498; H×H .16250242; n6 HxH+uniform t.001 .16322234,t.01 .16989428,t.05 .20383045; HxH+Hc t.001 .16388806,t.01 .17651492; n2 random vertices/mixtures, n3 25 random vertices/mixtures all above p2/H; no negative. R_full additive products; R_full vs R_J p1/H equal,p2 Rfull>RJ; Rfull≤R2 all tested though unordered general. No uniform proof; no counterexample.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID FINITE SEARCH NEGATIVE FOR VALID R_FULL: MIN H .0812512111; NO R_FULL≤0/LOWER POINT; UNPROVED UNIFORM  |  **Auditor:** c7-v-w4
- **Claim:** R_full direct search (now valid target R_full≤H−L): positive all tested; no R_full≤0. Min H n3 u1 .0812512111; p1 .20499990; p2 .26091468; p1⊗p2 .46591458; p2² .52182935; p1⁴ .81999961; uniform .70359941/1.40719882/2.11079823; S62 .24157123; S65 .25948500; p* .23834819; S20 .21028498; H×H .16250242; n6 HxH+uniform t.001 .16322234,t.01 .16989428,t.05 .20383045; HxH+Hc t.001 .16388806,t.01 .17651492; n2 random vertices/mixtures, n3 25 random vertices/mixtures all above p2/H; no negative. R_full additive products; R_full vs R_J p1/H equal,p2 Rfull>RJ; Rfull≤R2 all tested though unordered general. No uniform proof; no counterexample.
- **Evidence files:**
  - runs/phase18/pod_e_entropy/members/c7-e-w4/outputs/search_rj_rfull.log
  - runs/phase18/pod_e_entropy/members/c7-e-w3/outputs/01_face_mixture_RJ_Rfull.json
  - runs/phase18/pod_v_verify/c7-v-w4/outputs/audit_rfull_valid.out
- **Laws checked:**
  - R_full valid by full-row Rényi2+Jensen; finite searches all positive; additive products
  - no Rfull≤0; no proof; Rfull/R2 not ordered general
- **Exact checks / receipts:**
  - Read w4 log/search, w3 rays; min H; n6 mixture values above HxH; audit_rfull_valid.out independent values; no negative. Valid finite; no proof.
- **Proof gaps:**
  - No uniform R_full≥cn; no global proof; no counterexample.
- **Prior-art note:**
  - Phase17 correction; phase18 direct search.

### S18-01 — Pod S independent R_J/R_full optimization: H n3 u1 sampled min R_J/R_full .0812512111; w1 SLSQP from H_eps1e-2 for R_J returns .081251211036 (5e-11 numerical below H, optimizer tolerance), R_full .081251211089; H_eps1e-3 R_J .081251211107; Rfull H_eps1e-3 failed status4 value.08243865; 12 random LP vertices min R_J .48490059,Rfull .41243504; H->vertices slopes all positive; H->uniform slopes R_J2.19117,R_full1.18632. w4 uniform ray t=1e-5..1: R_J/Rfull increase from .081251 to2.110798; slopes R_J2.19117,Rfull1.18632; HxH product ray slopes 2x (R_J4.38234,Rfull2.37263); R_J/Rfull finite no φ kink barrier. w3 12 random P3 vertices R_J .50921-.60813,Rfull .47428-.56082; 60 mixtures min R_J .57580,Rfull .49898; coset lines min at endpoints H; n2 random vertices R_J .2804-.4173,Rfull .2683-.3778 >p2 .234697/.260915; n6 saved HxH baseline R_J .162502; HxH+HgHh mixes R_J .944454; all positive. w2 p1^6 direct/additivity R_J=Rfull1.22999942; HxH .162502422; no negative or lower point. Finite/numeric; H local min along sampled directions; no global proof/no counterexample.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE OPTIMIZATION NEGATIVE: H SAMPLED MIN R_J/RFULL .08125121; ALL RAYS/VERTICES/MIXTURES ABOVE H; NO NEGATIVE; NO GLOBAL PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S independent R_J/R_full optimization: H n3 u1 sampled min R_J/R_full .0812512111; w1 SLSQP from H_eps1e-2 for R_J returns .081251211036 (5e-11 numerical below H, optimizer tolerance), R_full .081251211089; H_eps1e-3 R_J .081251211107; Rfull H_eps1e-3 failed status4 value.08243865; 12 random LP vertices min R_J .48490059,Rfull .41243504; H->vertices slopes all positive; H->uniform slopes R_J2.19117,R_full1.18632. w4 uniform ray t=1e-5..1: R_J/Rfull increase from .081251 to2.110798; slopes R_J2.19117,Rfull1.18632; HxH product ray slopes 2x (R_J4.38234,Rfull2.37263); R_J/Rfull finite no φ kink barrier. w3 12 random P3 vertices R_J .50921-.60813,Rfull .47428-.56082; 60 mixtures min R_J .57580,Rfull .49898; coset lines min at endpoints H; n2 random vertices R_J .2804-.4173,Rfull .2683-.3778 >p2 .234697/.260915; n6 saved HxH baseline R_J .162502; HxH+HgHh mixes R_J .944454; all positive. w2 p1^6 direct/additivity R_J=Rfull1.22999942; HxH .162502422; no negative or lower point. Finite/numeric; H local min along sampled directions; no global proof/no counterexample.
- **Evidence files:**
  - runs/phase18/pod_s_spectral/w1_n3_rj_rfull/outputs/02_optimize_jfull.json
  - runs/phase18/pod_s_spectral/w3_scan_rj_rfull/outputs/01_scan_rj_rfull.json
  - runs/phase18/pod_s_spectral/w4_rj_rfull_theory/outputs/02_ray_RJ_Rfull.json
  - runs/phase18/pod_s_spectral/w2_n6_rj_rfull/outputs/02_summary.json
- **Laws checked:**
  - R_J/Rfull evaluator validated known values; finite SLSQP/rays/random vertices
  - numerical 5e-11 below H is optimizer tolerance not new point; no proof global
- **Exact checks / receipts:**
  - Read w1/w2/w3/w4 outputs; values match Pod E and independent receipts; no R_J≤0/Rfull≤0; min H; SLSQP tiny negative deviation5e-11 numerical only; n6 HxH best. Valid finite negative; no proof.
- **Proof gaps:**
  - No global face proof; no uniform lower bound; n6 nonproduct R_J/Rfull sparse limited; no counterexample.
- **Prior-art note:**
  - Phase18 Pod S w1-w4.

### S18-02 — Pod S w5 independent audit PASS: H Rphi .152490663,R2/RJ/Rfull .081251211,target .450037047,H−L .294034635; p1 Rphi .327956932,R2 .263963026,RJ/Rfull .204999903; p2 Rphi .431685351,R2 .311468746,RJ .234696531,Rfull .260914676,target .228518858,gap .448010488; p1³ all; p1⊗p2 Rfull .465914579>RJ .439696435; uniform; HxH RJ/Rfull/R2 .162502422,target .900074094,gap .588069271. Rfull−RJ p2 +.026220; all positive; Rfull≤H−L; PASS discrepancies[]. w5 confirms no negative. Pod S root PHASE18_RESULTS absent cutoff17:56; worker outputs present; Pod E root absent cutoff (only brief/workers); no Pod A/L; no Q_H² updates; carried product225/alpha(G²)∈[225,299] open; alpha(C7^4)=108 never upper; no Theta.

- **Pod/source:** S/E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID INDEPENDENT AUDIT/AUDIT OF DOCS: W5 PASS; NO NEGATIVE R_J/RFULL; POD S/E ROOTS ABSENT CUTOFF; WORKER DOCS HONEST; NO Q_H²/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Pod S w5 independent audit PASS: H Rphi .152490663,R2/RJ/Rfull .081251211,target .450037047,H−L .294034635; p1 Rphi .327956932,R2 .263963026,RJ/Rfull .204999903; p2 Rphi .431685351,R2 .311468746,RJ .234696531,Rfull .260914676,target .228518858,gap .448010488; p1³ all; p1⊗p2 Rfull .465914579>RJ .439696435; uniform; HxH RJ/Rfull/R2 .162502422,target .900074094,gap .588069271. Rfull−RJ p2 +.026220; all positive; Rfull≤H−L; PASS discrepancies[]. w5 confirms no negative. Pod S root PHASE18_RESULTS absent cutoff17:56; worker outputs present; Pod E root absent cutoff (only brief/workers); no Pod A/L; no Q_H² updates; carried product225/alpha(G²)∈[225,299] open; alpha(C7^4)=108 never upper; no Theta.
- **Evidence files:**
  - runs/phase18/pod_s_spectral/w5_phase18_audit/outputs/rj_audit.log
  - runs/phase18/pod_s_spectral/w5_phase18_audit/outputs/verify_phase18_audit.json
  - runs/phase18/pod_s_spectral/w2_n6_rj_rfull/outputs/02_summary.json
- **Laws checked:**
  - w5 PASS values/order vs independent receipts; no root cutoff; no new Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read w5 log/json; matches independent audit_rfull_valid.out and phase17 values; no negative; roots absent; worker docs honest finite. Valid audit.
- **Proof gaps:**
  - Uniform R_J/Rfull proof absent; Rfull/R2 unordered; no counterexample; no Theta.
- **Prior-art note:**
  - Phase17-18 Pod E/S.

### ALL18-01 — FINAL ANSWER phase18: NO complete proof of Theta(C7) exists in audited phase18 material. Major correction verified: R_full valid lower bound R_full≤H−L via H(K_x)≥−lnC_x, Jensen; Rfull/R2 unordered; earlier arbitrary-joint sign reversed (R2−Rfull +.056048); my Phase17 audit/root wrongly labeled Rfull empirical invalid—corrected. R_J valid Jensen intermediate≤R2. Direct search R_J/R_full all positive: min H n3 u1 .0812512111 (R_J c=.02708374,Rfull same), next HxH .16250242,Hdef .16662106,p1 .20499990,p2 R_J .23469653/Rfull .26091468,S20 .19338871/.21028498,S62 .21074461/.24157123,S65 .23244166/.25948500,p* .25273391/.23834819,uniform .70359941/1.40719882/2.11079823; no R_J≤0/Rfull≤0; no point below H; n6 HxH mixtures above baseline. Pod S SLSQP near H R_J .081251211036 (5e-11 numeric tolerance), rays slopes positive; random vertices/mixtures above H; n2 p2 best. Pod S w5 independent audit PASS; no material overclaim; Pod E/S roots absent cutoff; no Pod A/L. No uniform proof any R bound; per-coordinate delta negative H, prefix positive empirical only; R_J/Rfull tensor additive; Rfull/R2 order open. No Q_H² update; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); R_FULL VALIDITY CORRECTION; R_J/R_FULL POSITIVE ALL TESTED MIN H .08125121, NO NEGATIVE; UNIFORM PROOF ABSENT; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase18: NO complete proof of Theta(C7) exists in audited phase18 material. Major correction verified: R_full valid lower bound R_full≤H−L via H(K_x)≥−lnC_x, Jensen; Rfull/R2 unordered; earlier arbitrary-joint sign reversed (R2−Rfull +.056048); my Phase17 audit/root wrongly labeled Rfull empirical invalid—corrected. R_J valid Jensen intermediate≤R2. Direct search R_J/R_full all positive: min H n3 u1 .0812512111 (R_J c=.02708374,Rfull same), next HxH .16250242,Hdef .16662106,p1 .20499990,p2 R_J .23469653/Rfull .26091468,S20 .19338871/.21028498,S62 .21074461/.24157123,S65 .23244166/.25948500,p* .25273391/.23834819,uniform .70359941/1.40719882/2.11079823; no R_J≤0/Rfull≤0; no point below H; n6 HxH mixtures above baseline. Pod S SLSQP near H R_J .081251211036 (5e-11 numeric tolerance), rays slopes positive; random vertices/mixtures above H; n2 p2 best. Pod S w5 independent audit PASS; no material overclaim; Pod E/S roots absent cutoff; no Pod A/L. No uniform proof any R bound; per-coordinate delta negative H, prefix positive empirical only; R_J/Rfull tensor additive; Rfull/R2 order open. No Q_H² update; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase18/pod_v_verify/c7-v-w4/submission.md
  - runs/phase18/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - Rfull valid proof/correction; RJ valid; finite optimization H min no negative
  - no uniform proof; no Q_H²/108/Theta; roots absent cutoff
- **Exact checks / receipts:**
  - Independent audit_rfull_valid.out verifies Rfull≤H−L all rows and arbitrary example sign R2>Rfull by .056048; read Pod E/S outputs/w5 PASS; no negative; SLSQP 5e-11 numeric only; roots absent cutoff; no complete proof; no Theta.
- **Proof gaps:**
  - Uniform R_J/Rfull≥cn; global face optimization; Rfull/R2 order; Q_H² alpha/code; theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase16-17; phase18 Pod E/S.

### P18-RJ-RFULL-OPTIMIZATION — Phase18 direct optimization/search for R_J≤0/R_full≤0 or values below H (.08125121) / proof uniform positivity.

- **Pod/source:** Pod E w1-w5, Pod S w1-w5, Pod V w1/w4 + my independent evaluator audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/PARTIAL: NO NEGATIVE OR BELOW-H CANDIDATE FOUND; BEST KNOWN H .0812512111; GLOBAL/UNIFORM POSITIVITY OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Phase18 direct optimization/search for R_J≤0/R_full≤0 or values below H (.08125121) / proof uniform positivity.
- **Laws checked:**
  - results
  - scope
- **Exact checks / receipts:**
  - min both H .0812512111; no ≤0/no below-H in w1/w2/w3/w4/w5 and my independent p1/p2/uniform
  - n6 rays/p_outer positive above HxH; all tested positive
  - only local/numeric; no global/uniform/Hessian proof
- **Proof gaps:**
  - uniform RJ≥cn/Rfull≥cn unproved; H boundary nonsmooth; local optim/SLSQP/rays not global certificate; no counterexample
- **Prior-art note:**
  - Jensen/Rényi bounds and SLSQP/Powell internal; no new external prior hit
- **Notes:**
  - min both H .0812512111; no ≤0/no below-H in w1/w2/w3/w4/w5 and my independent p1/p2/uniform
  - n6 rays/p_outer positive above HxH; all tested positive
  - only local/numeric; no global/uniform/Hessian proof

### P18-RFULL-ORDERING — R_full validity, ordering vs R2, arbitrary-joint sign and root status.

- **Pod/source:** Phase17 synthesis + Pod E w3/w5 + my proof audit  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID CORRECTION: R_FULL VALID FOURTH INTERMEDIATE LOWER BOUND; ARBITRARY-JOINT ALSO SATISFIES R_FULL<R2 (SIGN ERROR RETRACTED; NO COUNTEREXAMPLE TO R_FULL<=R2); UNIVERSAL ORDERING UNPROVED; EARLIER ROOT EMPIRICAL/UNPROVED OVERCLAIM REJECTED; MY PHASE17 SIGN ERRATUM CORRECTED  |  **Auditor:** c7-v-w5
- **Claim:** R_full validity, ordering vs R2, arbitrary-joint sign and root status.
- **Laws checked:**
  - validity
  - ordering
  - my_phase17_erratum
- **Exact checks / receipts:**
  - valid proof full-row Renyi2+Jensen; arbitrary-joint gives R2-Rfull+.056048>0 so R_full<R2 (holds), not counterexample
  - all tested satisfy R_full<=R2; universal unproved; R_full not ordered vs RJ/Rrep
  - w3/Phase17 sign error retracted; Phase18 root E correct; my Phase17 erratum recorded
- **Proof gaps:**
  - R_full uniform c>0 unproved; R_full<=R2 universal unproved but no counterexample known; R_full not ordered vs RJ/Rrep
  - R2/RJ<=H-L; Rrep<=R2<=Rphi
- **Prior-art note:**
  - Phase17 synthesis/Pod E brief; Renyi/Jensen classical
- **Notes:**
  - valid proof full-row Renyi2+Jensen; arbitrary-joint gives R2-Rfull+.056048>0 so R_full<R2 (holds), not counterexample
  - all tested satisfy R_full<=R2; universal unproved; R_full not ordered vs RJ/Rrep
  - w3/Phase17 sign error retracted; Phase18 root E correct; my Phase17 erratum recorded

### P18-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.
- **Laws checked:**
  - alpha
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - no Pod T; no complete proof
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - no Pod T; no complete proof

### P18-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; Rfull validity/ordering correction; roots absent at poll; no overclaim beyond local
  - all optimization local/numeric; no global proof; no counterexample
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; Rfull validity/ordering correction; roots absent at poll; no overclaim beyond local
  - all optimization local/numeric; no global proof; no counterexample
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_n3_rj_rfull/README.md`, `pod_s_spectral/w1_n3_rj_rfull/outputs/summary.json`, `pod_s_spectral/w1_n3_rj_rfull/submission.md`, `pod_s_spectral/w2_n6_rj_rfull/README.md`, `pod_s_spectral/w2_n6_rj_rfull/outputs/02_summary.json`, `pod_s_spectral/w2_n6_rj_rfull/submission.md`, `pod_s_spectral/w3_scan_rj_rfull/README.md`, `pod_s_spectral/w3_scan_rj_rfull/submission.md`, `pod_s_spectral/w4_rj_rfull_theory/README.md`, `pod_s_spectral/w4_rj_rfull_theory/submission.md`, `pod_s_spectral/w5_phase18_audit/README.md`, `pod_s_spectral/w5_phase18_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE18_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase17.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase17.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase18_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase18_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase18_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


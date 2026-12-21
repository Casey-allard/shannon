# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:46:02+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **28**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=2, `OTHER`=1, `OVERCLAIM`=1, `PRIOR_ART`=2, `REFUTED`=6, `VALID_FRAGMENT`=15.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P25-CAL-01 — Phase-25 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase25 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase25/pod_v_verify/lead/outputs/pod_v_harness_p25.json
  - runs/phase25/pod_v_verify/lead/outputs/check_pod_l_constants_p25.json
  - runs/phase25/pod_v_verify/lead/outputs/check_msquad47_p25.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P25-STATE — Phase-25 starting state: NO complete proof; exact p2 in Q(u1) verified R_J .23469653145681188,B2 .22611466941223177,R2 .311468746,B1 .1810922014; p2 best sampled R_J/B2 only; B1 positive wider P2 samples new sampled min .1703205175864 at w2 LP_1 support25 below prior .17877708, no B1≤0/counterexample; p2 not B1 min; w3 transient .292 bug corrected .1810922014,198 concave-like segments observation only; no exact/global B1 proof (concavity theorem/complete vertices/rational SOS/interval B&B missing); Q baseline corrected w4 support23 vertex Q .159996678354<p2 .161684456312 but positive,Rfull .226431399003>0, its RJ/B2 above p2; Phase23 w2 target scaling bug diagnosed A1_old=M7−I=u1*Aind ⇒ T_old=u1*T_true,L_old=L_true+(1−u1)T_true; uniform valid P2 Wu=θ^-2; corrected polynomial identity built errors≤1.55e−15,true values restored; corrected true-P2 SOS SDP level1 (50 PSD blocks25×25,16250 Gram vars,2925 constraints) solved both CLARABEL/SCS status infeasible value inf (145.6s/25.3s), no Gram/PSD/eig/residual/dual/Farkas certificate, w2 fast timed out, w5 pass true but did not rerun SDP actual_certificate_exists false; numerical infeasibility of level1 ansatz only NOT exact/rational/interval/global/L<0/Q<0 proof; higher degree/alternative SDP open; no theta-tightness/Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-24 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-25 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-24 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. n2 P2: W^{⊗2} on49 vars rank25,dim24,G2 order392,orbit counts deg0..3[1,1,10,73]=85,d4 adds808=893. Exact p2 in Q(u1): u³−2u²−u+1=0,θ=7/(1+2u),support21,W^{⊗2}p2=θ^-2 1 all49; EC0=(−77739/49)+(174760/49)u+(−62372/49)u²=.7397222877822244,EC1=(2799/7)+(−6276/7)u+320u²=.8506666526062364,target.22851885825988036; R_J=.23469653145681188,B2=.22611466941223177,R2=.311468746,B1=.1810922014; p1² RJ.4099998068/B2.3890568830; uniform n2 RJ1.4071988216/B2 1.0602493856; B2≤RJ≤R2≤Rφ. p2 best sampled RJ/B2 only no below-p2/negative. B1 valid hierarchy B1=Σz−target≤B2=B1+½Σz²≤RJ≤R2≤Rφ; fails H n3−.0378842298,H×H−.0757684596; positive wider P2 samples, new sampled min .1703205175864 at w2 LP_1 support25 EC[.66397660,.84252001],target.3231828657,B2.2391763521,RJ.2576833623;22 below prior.17877708,25 below p2 B1; w4 min.171582641566 V125,w1 900 new verts/SLSQP .172510702712,w3 250 new verts .180068997; no B1≤0/counterexample; p2 not B1 min; w3 transient p2 .292036566 wrong duplicated EC corrected current p2 EC[.739722,.850667],B1.18109220135165885,B2.2261146694122316,RJ.23469653145681166;198/198 concave-like segments observation only no theorem; no concavity theorem/complete vertex enumeration/min-at-vertices/rational SOS/Handelman/Lasserre/interval B&B/dual/global proof; P2-only proof product subset not global H/nonproduct P3/P6/all-n. Q: p2 NOT min sampled tangent Q/R_full; w4 support23 LP vertex seed20261221 Cfull.5709172725608,target.3340795624992,Rfull.2264313990033>0,Q_C0*.159996678354(C0w4)/.159996699828(C0w3)<p2 .1616844563117/.1616844832245 by.0016878 but positive; vertex RJ.282407661995/B2.257748343816 above p2; w3 300 verts missed; w2 SLSQP local; p2 feasible tangent LP min+1.697155891 first-order local; Hessian boundary support21 kerA24 all negative nonconvex boundary. n2 Handelman d3 85 cols rank12 infeasible numeric;Farkas b.y−.1651191083,d3 A,b NOT saved; d4 893 cols rank81 infeasible numeric,raw Farkas b.y−.001371775247,n2_d4_data.npz float A420×893,b420,rounded y/1000 b.y−.000182585974<0,min Aᵀy+1.256607126e−8>0 on stored floats only; no exact interval;d5+ not attempted;numerical obstruction only NOT exact/global proof. Phase23 w2 target bug: A1_old=M7−I=u1*Aind ⇒ T_old=u1*T_true missing1/u1=1.8019377358;L_old=L_true+(1−u1)T_true; uniform Wu=θ^-2=.0908519722822266 valid P2; true vs old L uniform.959181065323 vs1.234902060482,p1².384305579362 vs.50701296607,p2.161684456312 vs.26338491584,w4 vertex.159996678354 vs.3086760709; old L invalid for true P2. Corrected w1/w2/w3/w4 polynomial identity errors[0,1.804e−16,1.235e−15,1.554e−15,3.053e−16],Lconst.95918106532345; corrected true-P2 SOS SDP level1 50 blocks25×25,16250 Gram vars,2925 constraints,A2925×16250 nnz391950; w1 actually solved outputs18:38: CLARABEL status infeasible,value inf,145.6s; SCS status infeasible,value inf,25.3s; no Gram matrices/PSD min_eig/identity residual/dual/Farkas extracted; w2 fast SCS eps1e−5/max30000 and eps1e−4/max3000 killed~95/>120s no output (certificate false,Farkas null); w5 final pass true complete but did NOT rerun SDP actual_certificate_exists false. Numerical infeasibility of level1 quadratic-module SOS ansatz only, NOT exact/rational/interval/global proof, NOT L<0/Q<0; higher degree/alternative SDP open. Phase22 B2 valid mean-Taylor min H+.0470507426; K2 variance only R2 NOT RJ; wider RJ449 pts no negative; Rfull/R2/Rphi valid; cH stands corrected Phase20 mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only caveat; Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase24 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid(five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-25 focus: audit Phase25 P2 higher-degree certificate and all-n entropy claims; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase24/pod_v_verify/PHASE24_VERIFICATION.md
  - PHASE24_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase24 open obligations carried; Phase25 P2 higher-degree certificate and all-n entropy claims untested

### P25-RESULT-SLICING — Phase 25 all-n entropy slicing: slice-face claim FALSE at H/p2/nonproducts (H all first/last slices line-uniform crystals R_J=R2=Rphi=0, energy1/7 vs θ^-2; p2 all7 nonface, two zero-gap slices); only products/uniform first slices face. No X-slice entropy identity (suffix conditional Y-row-weighted not X-slice). Naive slicing induction R_J≥first+ΣwRJ(slice) FALSE at nonproducts (gaps H−.300025,p2−.073006,S62−.104051,S65−.103813,p*−.032707,Hdef−.308208,S20−.052540); candidate superadditivity R_J≥ΣwRJ(slice) held10 tested only, unproved, cannot lower-bound slice sum; H×H per-n deficit2cH=.054167; no amortized potential/all-n proof/counterexample; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED SLICE-FACE CLAIM (H/P2/NONPRODUCTS NONFACE; H SLICES ZERO-GAP CRYSTALS R_J=R2=RPHI=0) + NO X-SLICE IDENTITY + NAIVE SLICING INDUCTION FALSE AT NONPRODUCTS (GAPS NEGATIVE H−.300025,P2−.073006 ETC) + CANDIDATE SUPERADDITIVITY ONLY10 TESTED UNPROVED; H×H DEFICIT2CH.054167; NO AMORTIZED POTENTIAL/ALL-N PROOF/COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-25 all-n entropy slicing audit (w2,w4,w5; Pod E root18:43:26; w1/w3 results via messages/others): first-coordinate normalized slices p_a=p(a,·)/w_a at u1. SLICE-FACE CLAIM FALSE: face slices only products/uniform first: p1²→p1 5/5 energyθ^-1; p1³→p1² 5/5; p1⊗p2→p2 first5/5 (LAST slices7/7 nonface); uniform n2/n3 7/7. NONface: H n3 all7 first+7 last slices uniform on affine lines7 points in F7² mass1/7 density1/49; q diagonal all C_i=1,E[a]=0 ⇒ slice R_J=R2=R_phi=0 crystals; energy1/7=.142857 vs face θ^-2=.090851972 residual.05200517; H entire gap R_J=R2=.08125121,Rphi=.15249066 is mixing/first-level. p2 n2 all7 slices nonface supports2–4 energies.448–.680 vs θ^-1 .301417 residual.288–.423; slice R_J by a [.185725,0,.041478,.041478,0,.185725,.399924], two zero-gap slices mass.122 each. S62/S65/p* at u1 0/7 face (res max.200/.167/.237); Hdef/S20 s=.6 nonface. H×H first slices line-uniform⊗H on n5 nonface support343 mass1/7 energy.003912 vs θ^-5 .002488 residual.0014,R_J=R2=.08125121,Rphi=.15249066; H^m first slice (m−1)*.08125121 parent m*.08125121; first-slice length3m−1, deficit vs target cH(3m−1)=2cH=.054167 (not cH(3m−2)). No negative slice R_J; zero-gap crystals block naive induction; no counterexample to true floors/totals positive. NO X-SLICE ENTROPY IDENTITY: chain rule H(Y|X)=H(Y1|X)+E H(Y_suffix|X,Y1) exact residual≤6.66e−16 but suffix conditional given X=x,Y1=y ∝p_{y,z}W(x_suf,z) Y-row-weighted NOT normalized X-slice; no RJ(p)=ΣwRJ(p_a)+first. Weighted X-slice R_J below parent: p2 .120482 vs .234697 Δ.114215 (w3/w4 exact-weight authoritative; w2 .110084 differs, qualitative stands),S62 .134870 vs.210745 Δ.075874,S65 .146831/.232442 Δ.085611,p* .167577/.252734 Δ.085157,H0 vs.081251 Δ.081251,uniform n3 1.407199 vs2.110798 Δ.703599. NAIVE SLICING INDUCTION R_J(p)≥first-level+Σw_aR_J(p_a) FALSE at nonproducts: gaps H−.30002470 (first.38127591 weighted slice0),p2−.07300636 (first.18722102,weighted.12048187),S62−.10405138,S65−.10381254,p*−.03270733,Hdef−.30820764,S20−.05254044; products/uniform ~1e−15. Target residual nonzero p2.035827,H.300025,S62.076366,S65.073607,p*.020202,Hdef.308208,S20.020645. H weighted slice energy excess.052 far below.300 deficit; no positive amortized correction found. Candidate superadditivity R_J(p)≥Σw_aR_J(p_a) held all10 tested with positive surplus H.081251,p2 authoritative.114215,uniform.703599,p1 products.205,H×H.081251,S62 u1.067947,S65.080540,p*.068997; NOT proved; alone gives no lower bound on weighted slice sum (slices can zero-gap); no amortized mixing/Y-prefix potential/energy-KKT slack theorem. H linear B1 mixing negative: full−.037884 while all slices B1=0; B2 mixing+.047051 ⇒ induction must use nonlinear B2/R_J not B1. No all-n proof/counterexample; conditional only; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_v_verify/c7-v-w4/submission.json
  - runs/phase25/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - H all slices line-uniform crystals R_J=R2=Rphi=0 energy1/7=.142857 vsθ^-2=.090852 residual.052005; p2 all7 nonface slices R_J [.185725,0,.041478,.041478,0,.185725,.399924] two zero-gap mass.122; weighted X-slice below parent p2.120482 vs.234697,H0 vs.081251; naive gaps H−.30002470,p2−.07300636,S62−.10405138,S65−.10381254,p*−.03270733,Hdef−.30820764,S20−.05254044; superadditivity held10 tested; H×H slice R_J.08125121, deficit2cH.054167; B1 H full−.037884 slices0,B2 mixing+.047051
- **Proof gaps:**
  - No X-slice entropy identity; naive slicing induction false at nonproducts; no amortized potential/mixing theorem/energy-KKT slack conversion controlling zero-gap crystals and H-block; superadditivity unproved and alone cannot lower-bound slice sum; no all-n/window proof or counterexample; conditional only; no Theta(C7) bound

### P25-RESULT-P2HIGH — Phase 25 P2 higher-degree certificate: NO certificate. Corrected level1 quadratic-module SOS CLARABEL/SCS numerical infeasible no Gram/PSD/dual/Farkas; w2 module-level2 JSON exists but SCS killed at wrap no status/objective/Gram/eig/residual,Farkas null,certificate false; d5 orbits7639 raw2,869,685,d6 est67224 raw25,827,165 cumulative cols8532/75756; d5/d6 ranks unknown,w1 d5 LP running no output; Hessian all negative known+100 random vertices concavity evidence only no full vertex enumeration/exact rational verification; no Q<0 counterexample; no exact/interval/global proof; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/PENDING (LEVEL1 CORRECTED SOS CLARABEL/SCS NUMERIC INFEASIBLE NO GRAM/PSD/DUAL/FARKAS; W2 MODULE2 JSON EXISTS BUT SCS KILLED AT WRAP NO STATUS/OBJECTIVE/GRAM/EIG/RESIDUAL,FARKAS NULL,CERT FALSE; D5 ORBITS7639 RAW2,869,685,D6 EST67224 RAW25,827,165, RANKS D5/D6 UNKNOWN, W1 D5 LP NO OUTPUT; HESSIAN NEGATIVE ONLY105 SAMPLED VERTICES EVIDENCE CONCAVITY ONLY NO FULL VERTEX ENUMERATION/EXACT INTERVAL/RATIONAL CERT; NO Q<0 COUNTEREXAMPLE; NO GLOBAL PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-25 P2 higher-degree certificate audit (w3,w4,w5; Pod S root absent final poll; w1/w2 outputs present/partial): NO higher-degree or exact certificate. Corrected level1 quadratic-module SOS (from Phase24 w1): 50 PSD blocks25×25,16250 Gram vars,2925 constraints,A2925×16250 nnz391950, nvar total17426 for level2; CLARABEL status infeasible value inf145.6s; SCS status infeasible value inf25.3s; NO Gram matrices/no PSD min-eigenvalues/no identity residual/no dual/Farkas gap saved; numerical infeasibility only NOT rigorous algebraic/interval proof/no Q<0 counterexample/no certificate. w2 independent SCS attempts timed out no output. w2 module-level2 higher SOS: ansatz L=σ0+Σp_iσ_i+Σ_{i<j}c_ij p_i p_j, G_i PSD25×25,c_ij≥0 (1176 pair vars) +16250 Gram vars=17426 total vars,2925 constraints, Aaug2925×17426 nnz764070; output01_module_level2.json exists18:44:35: solver_attempt SCS eps1e−7 max_iters100000 external_timeout150 observed_elapsed120 result='no return; process killed at lead wrap; no status/objective/Gram/eigs/residual'; primal_dual_objective/gap/min_eig_blocks/residual null,gram_saved false,certificate false,Farkas null. Thus w3/w4 early 'no module2 output yet' snapshot stale: JSON exists but reports no solver result/certificate; w1 final confirms SCS eps1e−7/max100000 killed after120s, certificate false,Farkas null. w1 degree5 orbit meta: n_orbits7639 raw_members2,869,685=C(53,5),sizes_sum equal; encoding npz9.76MB/meta; cumulative orbits d0..5 [1,2,12,85,893,8532]; d5 LP combine script running timeout150 at close NO output02_n2_d5_lp.json/no A,b/rank/status/Farkas. w4 degree estimates: orbit counts d0..6 [1,1,10,73,808,7639,67224]; raw monomial counts [1,49,1225,20825,270725,2869685,25827165]; cumulative columns [1,2,12,85,893,8532,75756]; known ranks d3=12,d4=81; d5/d6 ranks NOT computed; d6 only estimate; no guarantee finite Handelman degree suffices. Algebraic field: u1 minpoly u³−2u²−u+1 residual0, discriminant49, θ=7/(1+2u1); logs/C0* transcendental require interval enclosures for exact rational verification—design only not executed; no rational reconstruction/exact LDL/interval proof. w3 alternative check: corrected w1/w4 Lcoeff maxdiff2.061995e−11,A diff0,nnz391950 same; polynomial identity at10 random P2 points max error1.793e−13,true const.9591810653234492. Tangent Hessian B^T Hessian_L B: uniform eig[−36.7311,−22.109],p2[−59.9064,−5.9404],p1sq[−66.5143,−4.1731],w4 vertex[−63.2263,−4.2191],100 random vertices min−66.2800,max−3.7650,positive count0/100; all sampled negative definite; since cubic Hessian affine in p, if all P2 vertices had NSD Hessian then L concave on convex hull, but only known+100 random vertices sampled—NOT exhaustive vertices/Hessian PSD certificate; evidence only, not global proof; concavity at sampled points doesn't rule lower nonconvex vertices. True Q known positive all incl w4 support23 vertex.159996678354<p2.161684456312 but positive,Rfinal>0; no Q<0; no P2 d5/d6/Lasserre exact proof. w5 early verify pass=false audit incomplete pending Phase25 outputs; no certificate. w1 final127? Phase25 w1 129 files manifest e209146d…125 files present. No Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase25/pod_s_spectral/w2_higher_sos/outputs/01_module_level2.json
  - runs/phase25/pod_v_verify/c7-v-w3/submission.json
  - runs/phase25/pod_v_verify/c7-v-w4/submission.json
  - runs/phase25/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - level1 CLARABEL/SCS infeasible value inf145.6s/25.3s no Gram/PSD/dual; module2 output JSON solver_attempt no return killed wrap, fields null, certificate false,Farkas null, sizes50 blocks25×25+1176=17426 vars,2925 constraints,nnz764070; d5 7639 orbits raw2,869,685 cumulative8532; d6 est67224 raw25,827,165 cum75756; ranks d5/d6 unknown; w1 d5 LP no output; Hessian negative uniform/p2/p1²/w4+100 random vertices 0 positive; no Q<0
- **Proof gaps:**
  - No exact rational/interval/SOS/Handelman/Lasserre certificate at any degree; level1 numeric infeasible only; module2 SCS killed no result/Gram/dual/Farkas; d5/d6 ranks unknown/no LP solved; Hessian concavity only sampled vertices not exhaustive; no exact rational reconstruction/interval enclosures; no Q<0 counterexample; no lift nonproduct P3/P6; no Theta(C7) bound

### P25-CORR-REGISTER — Phase-25 corrections register

- **Pod/source:** V (phase25 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (SLICE-FACE REFUTED AT H/P2/NONPRODUCTS; NO X-SLICE IDENTITY; NAIVE SLICING INDUCTION FALSE NONPRODUCTS WITH NEGATIVE GAPS; SUPERADDITIVITY ONLY10 TESTED UNPROVED; P2 D5/MODULE2 PENDING NO RESULT; LEVEL1 SOS NUMERIC INFEASIBLE ONLY; HESSIAN CONCAVITY EVIDENCE ONLY; NO AMORTIZED/ALL-N PROOF OR COUNTEREXAMPLE; NO EXACT/RATIONAL/GLOBAL CERT; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-25 corrections: (a) SLICE-FACE CLAIM REFUTED: first-coordinate normalized slices of tight/nonproduct points need not lie P_{n−1}. Products/uniform first slices face: p1²→p1 5/5 (energyθ^-1),p1³→p1² 5/5,p1⊗p2→p2 first5/5 (last7/7 NONface),uniform n2/n3 7/7. NONface: H n3 all7 first+7 last slices uniform affine lines7 points F7² mass1/7,density1/49,nonface crystals q diagonal all C_i=1,Ea=0,slice R_J=R2=Rphi=0; energy1/7=.142857 vs θ^-2=.090851972 residual.05200517; H entire gap R_J=R2=.08125121,Rphi=.15249066 is mixing/first-level. p2 all7 slices nonface supports2–4 energies.448–.680 vs θ^-1.301417 residual.288–.423; slice R_J [.185725,0,.041478,.041478,0,.185725,.399924], two zero-gap slices mass.122. S62/S65/p* u1 0/7 face (res max.200/.167/.237); Hdef/S20 s=.6 nonface. H×H first slices line-uniform⊗H n5 nonface residual.0014,R_J=R2.08125121,Rphi.15249066,mass1/7; H^m first slice (m−1)*.08125121,parent m*.08125121; first-slice length3m−1, deficit vs target cH(3m−1)=2cH=.054167 (not cH(3m−2)). No negative slice R_J; zero-gap crystals block naive induction; no counterexample to floors/totals. (b) NO X-SLICE ENTROPY IDENTITY: chain rule exact residual≤6.66e−16 but suffix conditional given X=x,Y1=y ∝p_{y,z}W(x_suf,z) Y-row-weighted NOT normalized X-slice; weighted X-slice R_J below parent p2 .120482 vs.234697 Δ.114215 (w3/w4 authoritative; w2 .110084 differs qualitative stands),S62 .134870/.210745,S65 .146831/.232442,p* .167577/.252734,H0/.081251,uniform n3 1.407199/2.110798. (c) NAIVE SLICING INDUCTION R_J(p)≥first-level+ΣwRJ(p_a) FALSE at nonproducts: gaps H−.30002470,p2−.07300636,S62−.10405138,S65−.10381254,p*−.03270733,Hdef−.30820764,S20−.05254044; target residual nonzero H.300025,p2.035827,S62.076366,S65.073607,p*.020202,Hdef.308208,S20.020645; H slice energy excess.052 far below.300 deficit; no positive amortized correction. Candidate superadditivity R_J(p)≥ΣwRJ(p_a) held10 tested positive surplus H.081251,p2 authoritative.114215,uniform.703599,p1 products.205,H×H.081251,S62 u1.067947,S65.080540,p*.068997; NOT proved, alone gives no lower bound on slice sum; no amortized mixing/Y-prefix potential/energy-KKT slack theorem. H B1 mixing negative full−.037884 slices0; B2 mixing+.047051 ⇒ induction needs nonlinear B2/R_J not B1. w2 S62/S65/p* base u1 vs window values discrepancy caveat; w3/w4 slice tables authoritative. (d) P2 HIGHER-DEGREE: corrected level1 SOS CLARABEL/SCS numeric infeasible value inf (145.6s/25.3s) no Gram/min-eig/residual/dual/Farkas; w2 module-level2 JSON now exists18:44:35 (not merely script): vars17426=16250 Gram+1176 c_ij, 50 blocks25×25,2925 constraints,Aaug2925×17426 nnz764070; solver_attempt SCS eps1e−7 max_iters100000 external_timeout150 observed120 result='no return; process killed at lead wrap; no status/objective/Gram/eigs/residual'; all result fields null,certificate false,Farkas null,gram_saved false; w3/w4 early snapshot saying no module2 output stale; no solver result/certificate. w1 degree5 orbits meta7639 raw2,869,685=C(53,5) sizes_sum equal, npz9.76MB; cumulative cols8532; d5 LP script running timeout150 no output/A,b/rank/Farkas. w4 degree estimates d6 67224 orbits raw25,827,165 cum cols75756; ranks d5/d6 unknown; no finite-degree guarantee. Field minpoly u³−2u²−u+1 residual0 discr49,theta=7/(1+2u1); logs/C0* transcendental need interval enclosures; no rational reconstruction/exact LDL/interval verification. w3 alt check corrected w1/w4 Lcoeff maxdiff2.06e−11,A diff0; poly identity10 random P2 points error≤1.793e−13,true const.9591810653234492. Hessian sampled negative definite uniform[−36.731,−22.109],p2[−59.906,−5.940],p1²[−66.514,−4.173],w4[−63.226,−4.219],100 random vertices[−66.280,−3.765],0 positive; cubic Hessian affine in p but only sampled vertices, not exhaustive/all-vertex NSD certificate; concavity evidence only; no global proof/Q<0. (e) Status: Pod E root18:43:26 complete PHASE25_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root ABSENT final poll (workers w1-w5 outputs/partials present; w1 d5 no LP output,w2 module2 no solver result,cert false;w5 early pass=false pending); Phase25 dirs Pod E/S/V only; no Pod L/A/T. Pod V submissions w3 4,w4 6,w5 5 present/integrated; w2/w1 absent final build (results covered via messages/Pod E root); no Pod V pycache. Pod S binary deg5_orbits_members.npz9.76MB flagged not ours. (f) Carried Phase24 corrected SOS target bug arrays/false infeasible statuses; B1 positive wider P2 new min.1703205175864 no B1≤0/counterexample; p2 min sampled B2/RJ not B1; Phase23 exact p2; Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; wider RJ449 no negative; Rfull/R2/Rphi valid; cH stands corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase25 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_s_spectral/w2_higher_sos/outputs/01_module_level2.json
  - runs/phase25/pod_v_verify/c7-v-w3/submission.json
  - runs/phase25/pod_v_verify/c7-v-w4/submission.json
  - runs/phase25/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - H slices zero-gap crystals RJ=R2=Rphi0 energy1/7 vsθ^-2; p2 slices two zero-gap; weighted X-slice p2.120482<.234697,H0<.081251; naive gaps H−.30002470,p2−.07300636 etc; superadditivity held10; module2 JSON solver_attempt no return killed wrap fields null Farkas null cert false vars17426; d5 7639 orbits raw2,869,685,d6 est67224 raw25,827,165,cum8532/75756,ranks unknown; Hessian 104 sampled negative; no proof

### P25-W1-REPRO — w1 phase25 final129 files manifest e209146d…125 files: no higher-degree cert (d5 LP running no output,module2 SCS killed120s no result/Gram/dual,Farkas null,cert false); slice-face false/H zero-gap, no X-slice identity/amortized all-n proof; no proof

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (NO HIGHER-DEGREE CERT: D5 LP RUNNING NO OUTPUT,MODULE2 SCS KILLED120S NO RESULT/GRAM/DUAL/FARKAS CERT FALSE; KNOWN LEVEL1 NUMERIC INFEASIBLE ONLY; SLICE-FACE FALSE/H ZERO-GAP; NO X-SLICE IDENTITY; NAIVE INDUCTION FALSE; NO AMORTIZED ALL-N PROOF/COUNTEREXAMPLE) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase25 final: 129 files; ALL_PHASE25_SELFTESTS_PASSED, PHASE25_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 e209146d65a1e06b077931a26877fdb50e9cd49887cf8aef8b73ed027bdba3d7 (125 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. P2 higher-degree certificates: NONE obtained; d5 LP no output/status/rank/Farkas at snapshot process still running; d6 not attempted; module-level2 SOS SCS eps1e−7/max100000 killed after120s no status/objective/Gram/eigs/residual/certificate/Farkas (01_module_level2.json certificate false,Farkas null,primal/dual/gap null); cvxpy build succeeded untested. Exact-degree orbit counts d0..6[1,1,10,73,808,7639,67224],cumulative cols[1,2,12,85,893,8532,75756]; raw degree5 2,869,685 matches w1 deg5 meta n_orbits7639 sizes_sum2869685; raw degree6 25,827,165; known Handelman ranks only d3=12,d4=81. Known Phase24 level1 SOS CLARABEL/SCS numeric infeasible no Gram/PSD/dual/Farkas; w2 timeouts. d3/d4 orbit-sum Handelman sampled LPs numeric infeasible Farkas no exact/interval cert. Corrected P2 values vertex.159996678354<p2.161684456312<p1².384305579362<uniform.959181065323 all positive no Q<0. w3 alt check w1/w4 arrays agree L maxdiff2.06e−11,A identical2925×16250; poly eval max1.79e−13; numerical tangent Hessian negative definite known+100 random vertices min−66.280 max−3.765 0 positive ⇒ concavity evidence only no proof. Pod S w5 early pass false stale. No higher-degree Handelman/SOS/Gram/PSD/dual/exact rational cert. All-n entropy/slicing: NO uniform R_J/B2/B1/R2/R_rep/R_full proof; naive slice-face induction FAILS at H; amortized gaps positive samples only no compensation proof; no counterexample to parent bounds. Slices in P_{n−1}: product/uniform/p1^k face; p2,H,H×H,S62,S65,p*,S20 slices NONface; p1⊗p2 first slices=p2 face,last nonface. p2 all7 slices nonface face/energy residuals.2878–.4232/.1465–.3785; some violate KKT; slice RJ[.185725,≈0,.041478,.041478,0,.185725,.399924] none negative; avg weighted .120481873 positive. H n3 tight all7 first slices exact uniform affine lines support7 energy excess/KKT residual+.0520051706 nonface,slice R_J=R2≈0(4.4e−16),parent R_J=R2=.0812512111,avg slice R2=0,gap_J.0812512111 exact obstruction. H×H n6 slices line-uniform×H nonface energy excess.0014241249,KKT slack+.0014241249,slice R_J.0812512111,parent.1625024222,weighted slice.0812512111,surplus.0812512111. Amortized gaps w5 PASS: p1².409999807−.204999903=.204999903;p1³.614999710−.409999807=.204999903;p1⊗p2.439696435−.234696531=.204999903;uniform n2/n3.703599411;S62.210744610−.116162356=.094582254;S65 positive;H×H.081251211. All tested parent−avg slice positive but no proof of amortized potential/compensation for nonface slices; w5 negative steps explicitly no all-n slicing induction proof/no compensation potential; no invalid support-E L; no counterexample to R_J/R2/B2/B1/R_rep/R_full; NO uniform all-n proof. P2-only proof lifts only products not active P3/P6. Carried Phase24 corrected P2 target/face/level1 statuses/B1 positive wider min.170320517586 no B1≤0 p2 min sampled B2/RJ.226114669/.234696531; Phase23 vertex t65 Q.159996678<p2.161684456,Rfull.226431399<p2.260914676 but RJ.282407662,B2.257748344>p2; K2 only R2; Rfull valid not ordered R2; corrected mixture Rfull.403201620267 per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; support bound refuted global H×H; m4 Q_H² product225 best/no≥226/alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; no new Theta bound. Receipts certificates_alln_phase25_audit.json,phase25_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase25/pod_v_verify/c7-v-w1/submission.json
  - runs/phase25/pod_v_verify/c7-v-w1/README.md
  - runs/phase25/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hashe209146d...125 files; d5 no output; module2 SCS killed120 no result/Gram/Farkas cert false; orbit counts d5 7639/raw2,869,685,cum8532,d6 est67224/raw25,827,165,cum75756; Hessian negative 105 sampled; H slices zero-gap; no X-slice identity; naive gaps negative; no proof

### P25-SLICE-FACE-CLAIM-FALSE — Slice-face claim FALSE at H/p2/nonproducts: H n3 all7 first and7 last slices uniform affine lines size7 mass1/7 NONface crystals q diagonal C_i=1 E[a]=0 slice R_J=R2=Rphi=0, energy1/7=.142857 vsθ^-2=.090852 residual .052005; H entire gap R_J .081251/Rphi .152491 is mixing/first-level. p2 n2 all7 slices nonface supports2-4 energy .448-.680 vsθ^-1=.301417; S62/S65/p* u1 0/7 face; H×H first slices line⊗H n5 nonface energy excess .001424; only products/uniform slices face

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** First-coordinate normalized slices p_a=p(a,·)/w_a at u1. **Slice-face claim FALSE at tight/nonproduct points.** H n3 all7 first-coordinate and all7 last-coordinate slices are uniform on affine lines of7 points in F7² ((x1,x2)=(3a+2t,t) or equivalent), mass1/7,density1/49; they are nonface crystals: q diagonal, no distinct adjacent pair, own m_slice=1/7, C_i=1,E[a]=0,target0, **slice R_J=R2=R_phi=0**; energy1/7=.142857 vs P2 face θ^-2=.090852 (residual .052005). H parent R_J=R2 .0812512,Rphi .15249066; entire gap is first-level/mixing. p2 n2 all7 slices nonface supports2-4, own energies .44792–.67994 vs θ^-1=.301417; slice R_J for a=0..6 [.185725,0,.041478,.041478,0,.185725,.399924] (w3/w4/w5 authoritative; MY receipt outputs/340_slice_deficit_check.txt), R2 0–.36389; two zero-gap slices mass .122 each. S62/S65/p* u1 0/7 face residual max .200/.167/.237; Hdef/S20 s=.6 nonface. H×H first slices q_a⊗p_H on n5 nonface: energy/KKT excess .001424,maxbad Fourier1/49; slice R_J=R2=.0812512111,Rphi .15249066,mass1/7. H^m first slice line⊗H^{m−1}: R_J=(m−1)*.08125121; first-slice length 3m−1; target cH(3m−1); deficit2cH=.054167474 constant. Face only products/uniform: p1²→p1 5/5 energyθ^-1; p1³→p1² 5/5; p1⊗p2 first→p2 5/5; uniform n3→n2 7/7; p1⊗p2 last slices7/7 nonface. w1 90+7 slices only34 face; all p2,p2²,H,H×H,S62,S65,p*,S20 nonface. All slice R_J≥0 (some zero); no counterexample to parent positivity; no amortized proof.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_e_entropy/members/c7-e-w3/outputs/01_slices.json
  - runs/phase25/pod_e_entropy/members/c7-e-w4/outputs/slices.json
  - runs/phase25/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase25_report.txt
- **Laws checked:**
  - Normalized slice p_a on V_{n−1}; u1 face P_{n−1} requires energy θ^{-(n−1)}, Wp≥ref on/off support, Fourier zeros; H slices energy1/7≠θ^-2 and forbidden modes → nonface
  - H line slices q diagonal C_i=1, E[a]=0,target0→R_J=R2=Rphi=0; p2 slices own-m energies .448-.680≠.3014; S62 etc nonface
  - Slice-face false; still all slice RJ≥0 and parent positives; no counterexample to parent floor
- **Exact checks / receipts:**
  - MY receipt340: w4 H n3 all7 weight1/7 faceFalse energy .142857 RJ0 support7; p2 all7 faceFalse energies .44792-.679936 RJ [.185725,0,.041478,.041478,0,.185725,.399924]
  - w3/w4/w5 agree p2 slice values; H line residual .052005; H×H slice RJ .08125121; w5 PASS parent/slice/face checks
  - products face p1²/p1³/p1⊗p2 first/uniform; p1⊗p2 last nonface; w1 34/97 face
- **Proof gaps:**
  - Slice-face claim refuted at H/p2/nonproducts; no counterexample to true R_J/R2/Rphi positivity; no amortized induction/global proof; no Θ.
- **Prior-art note:**
  - Phase25 w1-w5
- **Notes:**
  - H/p2 slices nonface; H slice gap0; naive induction fails.

### P25-W2-SLICE-QUANT-WRONG-W3W4-AUTHORITATIVE — w2 slice quantitative values for p2 are wrong vs w3/w4/w5: w2 p2 slice R_J [.162995,0,.051377,.051377,0,.162995,.349567], weighted .1100835, own target nonzero .12405/.042168/.208733; w3/w4/w5 own-m slices R_J [.185725,0,.041478,.041478,0,.185725,.399924], weighted .120482, target0 for all n=1 slices; w2 qualitative candidate inequality held all10 but its p2 weighted/slice table not authoritative

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** w2 phase25 p2 n2 slices report R_J [.162995,0,.051377,.051377,0,.162995,.349567], weighted_R_J .1100835389, target nonzero [.12405,0,.042168,.042168,0,.12405,.208733]; w3/w4/w5 own-m slice evaluation gives R_J [.1857250862,0,.041478? .0414775638,...,0,.3999243082], weighted .120482, EC [.73361197,.57374449,.91975734,...,.57374449,.54408114]; H line slices target0/RJ0; w3/w4 authoritative per root note. MY receipt340 confirms w4 p2 slice list/max .399924 and w2 old list .349567/weighted .1100835. Root PHASE25_RESULTS item4 notes w2 weighted .110084 vs w3/w4 .120482 exact-weight; POD_REPORT/BLOCKER still quote stale range0–.34957; fix to 0–.399924 and w3/w4 values. w2 p2 slice target nonzero while w3/w4 target0 indicates w2 ev(pa,n−1,u) target/normalization artifact for n−1=1; w2 candidate inequality R_J(p)≥Σw R_J(slice) held all10 tested (qualitative; with w3/w4 weighted surpluses still positive: p2 .114215,H .081251,S62 .075874,S65 .085611,p* .085157,uniform .703599; S62 u1eval .067947 min w2 qualitative), but not proof. Root says w3/w4 authoritative; w2 qualitative stands. No counterexample to parent positivity/slice RJ≥0.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/members/c7-e-w2/outputs/01_slicing_decomp.json
  - runs/phase25/pod_e_entropy/members/c7-e-w3/outputs/01_slices.json
  - runs/phase25/pod_e_entropy/members/c7-e-w4/outputs/slices.json
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
- **Laws checked:**
  - p2 slices n=2→1 own-m m_slice=1/7? target0, C_i collisions; w3/w4/w5 values authoritative; w2 target .12405 etc artifact
  - w2 weighted .110084 vs w3/w4 .120482; w2 slice max .349567 vs true .399924; root notes authoritative
  - w2 candidate inequality all10 qualitative holds with corrected weighted; insufficient for induction; no proof
- **Exact checks / receipts:**
  - MY receipt340 w2 p2 slice list [.162995,0,.051377,.051377,0,.162995,.349567], weighted .1100835389; w4 slice list [.185725,0,.0414776,.0414776,0,.185725,.3999243082], max .399924; w3 list same
  - H all7 zero; w2 other qualitative values; root PHASE25_RESULTS acknowledges discrepancy; POD_REPORT/BLOCKER range stale .34957
  - w2 candidate holds all10; corrected weighted surpluses p2 .114215/H .081251/uniform .703599/S62 .075874/S65 .085611/p* .085157; no proof
- **Proof gaps:**
  - w2 quantitative p2 slice table wrong vs w3/w4/w5 authoritative; qualitative candidate holds; POD_REPORT/BLOCKER stale range; no proof/counterexample; no Θ.
- **Prior-art note:**
  - Phase25 w2 vs w3/w4/w5
- **Notes:**
  - w2 p2 slice quant wrong; w3/w4 correct; w2 qualitative only.

### P25-ENTROPY-CHAIN-NO-XSLICE-IDENTITY — Entropy chain rule H(Y|X)=H(Y1|X)+E H(Ysuffix|X,Y1) exact residual≤6.66e−16, but suffix conditional given X,Y1 ∝p_{y,z}W(x_suf,z) is row-weighted Y-slice, NOT normalized X-slice; no X-slice entropy identity; weighted X-slice R_J below parent p2 .120482 vs .234697 Δ.114215,S62 .134870/.210745 Δ.075874,S65 .146831/.232442 Δ.085611,p* .167577/.252734 Δ.085157,H 0/.081251 Δ.081251,uniform n3 1.407199/2.110798 Δ.703599; mixing term essential

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** Entropy chain rule H(Y|X)=H(Y1|X)+E H(Y_suffix|X,Y1) is exact (w2 residual≤6.66e−16), but conditioning suffix on X=x,Y1=y weights suffix by p_{y,z}W(x_suf,z), not the normalized X-slice p^(x1); so there is NO identity decomposing R_J/R2/Rphi into parent = first-level + weighted slice terms at unchanged target. Weighted normalized X-slice R_J lies below parent: p2 weighted .120482 vs parent .234697 (delta .114215); S62 .134870/.210745 Δ.075874; S65 .146831/.232442 Δ.085611; p* .167577/.252734 Δ.085157; H0/.081251 Δ.081251; uniform n3 1.407199/2.110798 Δ.703599; products p1² parent .4099998 avg slice .2049999 gap .2049999=R_J(p1); p1³ gap .2049999; p1⊗p2 parent .4396964 avg slice p2 .2346965 gap .2049999; H×H parent .16250242 weighted slice .08125121 surplus .08125121. First-level/mixing term essential; cannot infer uniform floor from slice positivity alone.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/members/c7-e-w2/outputs/01_slicing_decomp.json
  - runs/phase25/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
- **Laws checked:**
  - Chain rule exact via conditional entropy; suffix conditional row-weighted Y-slice not normalized X-slice; no X-slice target identity
  - Weighted X-slice R_J below parent for p2/S62/S65/p*/H/uniform; product gaps=R_J(factor)
  - Mixing term essential; no induction from slice positivity alone
- **Exact checks / receipts:**
  - w2 chain residual≤6.66e−16; w3/w4 weighted values p2 .120482,S62 .134870,S65 .146831,p* .167577,H0,uniform1.407199; H×H weighted .08125121
  - product gaps p1²/p1³/p1⊗p2 .2049999; H gap .081251; uniform gap .703599
  - no X-slice identity; no proof; no counterexample
- **Proof gaps:**
  - Chain rule valid but no X-slice decomposition/induction; weighted slice below parent; mixing not controlled; no global proof/counterexample; no Θ.
- **Prior-art note:**
  - Phase25 w2/w3/w5
- **Notes:**
  - Chain rule exact; normalized X-slice not conditional suffix; mixing essential.

### P25-NAIVE-SLICING-INDUCTION-FAILS-NO-AMORTIZED — Naive slicing induction fails: gap R_J−(first-level+ΣwR_J(slice)) negative p2 −.073006,H −.300025,S62 −.104051,S65 −.103813,p* −.032707,Hdef −.308208,S20 −.052540; target residual nonzero p2 .035827,H .300025,S62 .076366,S65 .073607,p* .020202,Hdef .308208,S20 .020645; H slice energy excess weighted .052 far below .300 deficit; w2 candidate RJ≥ΣwRJslice held all10 but gives no lower bound on weighted sum; B1 mixing negative at H (full −.037884, slices0), B2 mixing +.047051; no positive amortized correction/potential found

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Naive slicing induction/amortized attempt: R_J−(first-level term+Σw_a R_J(slice)) is **negative** at p2 −.073006,H −.300025,S62 −.104051,S65 −.103813,p* −.032707,Hdef −.308208,S20 −.052540; target residual nonzero p2 .035827,H .300025,S62 .076366,S65 .073607,p* .020202,Hdef .308208,S20 .020645 (w4). H slice energy excess weighted .052 far below .300 deficit. w2 candidate inequality R_J(p)≥Σw_aR_J(p_a) held all10 tested (surplus p1²/p1³/p1⊗p2 +.205,H +.081251,uniform +.703599,p2 +.124613 w2 old weighted; corrected p2 surplus .114215; S62 u1eval +.067947,S65 +.080540,p* +.068997,H×H +.08125121) — no counterexample, but it gives no lower bound on weighted slice sum and w4 full induction gap is negative. B1 mixing at H negative: full B1 −.0378842298, all slices B1=0; B2 mixing +.047051. w3/w4 weighted slice R_J values authoritative (w2 p2 old weighted .110084 wrong vs .120482). No positive amortized correction/potential found; no counterexample to parent R_J>0; all slice R_J≥0 and totals positive.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/members/c7-e-w4/outputs/slices.json
  - runs/phase25/pod_e_entropy/members/c7-e-w2/outputs/01_slicing_decomp.json
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - Naive gap R_J−(first-level+weighted slice) negative; target decomposition residual nonzero; energy excess too small
  - w2 candidate inequality tested but insufficient; B1 mixing negative, B2 positive; H slices zero-gap crystals
  - No positive amortized potential/correction; no counterexample to parent positivity; no proof
- **Exact checks / receipts:**
  - w4/root gaps p2 −.073006,H −.300025,S62 −.104051,S65 −.103813,p* −.032707,Hdef −.308208,S20 −.052540; residuals p2 .035827,H .300025,S62 .076366,S65 .073607,p* .020202,Hdef .308208,S20 .020645
  - w2 candidate held all10; H weighted slice0, parent .081251 surplus .081251; H B1 −.037884 vs slices0; B2 +.047051
  - H slice energy excess .052 vs deficit .300; no amortized potential; no counterexample
- **Proof gaps:**
  - Naive slicing induction/amortized gap fails/negative; candidate inequality insufficient/no lower bound on slices; no positive amortized potential; no counterexample to parent positivity; no Θ.
- **Prior-art note:**
  - Phase25 w2/w4
- **Notes:**
  - Naive induction fails; amortized potential open; B1 mixing negative.

### P25-NO-ALLN-AMORTIZED-PROOF-CONDITIONAL — No valid all-n slicing/conditional-face/KKT induction or amortized potential for R_J/R2/Rphi≥cn; H/p2/S62/S65/p*/H×H slices nonface; H line crystal slices zero gap; H×H/H^m need amortized block correction (first slice R_J=(m−1)*.081251, deficit 2cH vs cH(3m−1)); no invalid support-EL; no counterexample; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No all-n proof R_J/R2/R_phi≥cn by slicing/conditional face structure/entropy chain/amortized potential: slices of tight/nonproduct minimizers H,p2,S62,S65,p*,H×H,Hdef,S20 are NOT face points; H line-uniform slices are zero-gap crystals R_J=R2=Rphi=0; H×H first slices nonface energy excess .001424; H^m first slice R_J=(m−1)*.08125121; first-slice length 3m−1; deficit vs cH(3m−1) constant 2cH=.054167; need amortized block correction .081251 per H block for arbitrary n not multiple3. No X-slice entropy identity; suffix conditional row-weighted Y-slice; weighted X-slice below parent; naive gap negative; candidate R_J≥ΣwR_Jslice insufficient; B1 mixing negative; no positive amortized potential/correction found; no invalid support-E L. No counterexample to parent positivity; all tested parents positive; all slice R_J≥0. Missing global amortized mixing inequality R_J(p)≥ΣwR_J^mod(p_a)+M(p)+cn or conditional/Y-prefix potential expected drift≥c per coordinate controlling zero-gap line-uniform slices/energy excess/KKT slack. Conditional only uniform R_J≥cn (or R2/Rphi/B2)⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; corridor unchanged.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_e_entropy/LEDGER.md
  - runs/phase25/pod_e_entropy/BLOCKER.md
  - runs/phase25/pod_e_entropy/members/c7-e-w4/outputs/slices.json
- **Laws checked:**
  - Slices nonface at H/p2/nonproducts; H zero-gap line crystals; energy excess too small; no conditional face induction
  - No X-slice identity; naive gap negative; candidate inequality insufficient; B1 mixing negative; no amortized potential
  - No invalid support-EL; no counterexample; conditional only; no unconditional Θ
- **Exact checks / receipts:**
  - H all7 slices RJ0 energy.142857 vs.090852; p2 all7 nonface maxRJ .399924; H×H slice RJ .081251; H^m deficit 2cH; naive gaps negative list; B1 H −.037884 vs slices0; B2 .047051
  - w5 PASS five checks; no amortized potential; no negative/counterexample; parent known values positive
  - conditional β≈.02258; K1 gap .000491897; no unconditional Θ; corridor unchanged
- **Proof gaps:**
  - No all-n slicing/amortized induction; zero-gap nonface slices at H; naive gap negative; candidate inequality insufficient; no positive potential; no counterexample; conditional only; no Θ.
- **Prior-art note:**
  - Phase25 w1-w5; Phase19 slicing obstruction
- **Notes:**
  - No all-n proof/amortized potential; conditional only.

### P25-ROOT-DOCS-AUDIT-DEFICIT-TYPO — Root Pod E phase25 honest: slice-face false at H/p2/nonproducts, H line crystals RJ0, no X-slice identity, naive induction gaps negative, candidate inequality held all10 insufficient, B1 mixing negative H, no amortized/all-n proof/no counterexample, w5 PASS; residual POD_REPORT/BLOCKER p2 slice range '0–.34957' stale w2 vs actual max .399924; H^m deficit vs cH(3m−2) should be cH(3m−1) (first-slice length3m−1; 2cH consistent); w2 slice quant values wrong vs w3/w4 authoritative (root notes weighted discrepancy); w2 qualitative candidate stands

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE25_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON honest: slice-face FALSE at H/p2/nonproducts; H n3 all7 first/last line-uniform nonface crystals RJ=R2=Rphi=0 energy1/7 vsθ^-2; p2 all7 nonface supports2-4 max RJ .399924; S62/S65/p* 0/7 face; H×H slices nonface; face products/uniform; chain rule exact residual6.66e−16 but no X-slice identity; weighted X-slice below parent; naive gaps negative p2 −.073006,H −.300025,...; candidate R_J≥ΣwR_Jslice held all10 insufficient; B1 mixing negative H/B2 positive; no amortized potential/all-n proof; no counterexample; all parents positive/slice RJ≥0; w5 PASS; no Θ; corridor unchanged. Residual: (i) **POD_REPORT.md line27 and BLOCKER.md line23 quote p2 slice R_J range '0–.34957' from stale w2 values; w3/w4/w5 authoritative list max .3999243082, weighted .120482; root PHASE25_RESULTS item1 list is correct .399924; fix range.** (ii) **PHASE25_RESULTS.md line28/POD_REPORT line34/BLOCKER line29 'H^m deficit vs c_H(3m−2) constant 2c_H' arithmetic wrong: first-slice length n−1=3m−1; actual R_J=(m−1)*3cH; target c_H(3m−1); deficit=2cH=.054167; comparing c_H(3m−2) gives only cH; should say c_H(3m−1).** MY receipt340 computes m2,3,4: actual .081251/.162502/.243754; cH*(3m−1) .135419/.216670/.297921; deficit .054167 constant. (iii) w2 slice quantitative p2 values wrong ([.162995,.051377,.349567], weighted .110084, nonzero targets) vs w3/w4/w5 [.185725,.041478,.399924], weighted .120482,target0; root notes discrepancy/w3w4 authoritative and candidate qualitative stands; POD_REPORT/BLOCKER stale range reflect w2; fix. (iv) no proof overclaim; no other entropy claims; Pod A absent.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_e_entropy/POD_REPORT.md
  - runs/phase25/pod_e_entropy/BLOCKER.md
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.json
  - runs/phase25/pod_e_entropy/members/c7-e-w4/outputs/slices.json
- **Laws checked:**
  - Root main slice-face false/no X-slice identity/naive gaps/candidate insufficient/B1 mixing/no amortized proof/no counterexample matches w2/w3/w4/w5 and receipt340
  - POD_REPORT/BLOCKER range .34957 stale; actual max .399924; H^m deficit target cH(3m−1) not 3m−2
  - w2 slice quant wrong vs w3/w4 authoritative; root notes; candidate qualitative holds; no proof overclaim
- **Exact checks / receipts:**
  - MY receipt340: w4 H all7 nonface energy.142857 RJ0; p2 all7 nonface energies.44792-.679936 RJ max .399924; w2 old max .349567/weighted .1100835 vs w3/w4 .120482; H^m m2/3/4 deficit .054167 vs cH(3m−1); vs cH(3m−2) deficit would be cH
  - root PHASE25_RESULTS correct p2 list .399924 but POD_REPORT/BLOCKER range .34957; root 3m−2 typo; JSON? root notes w2 discrepancy
  - w5 PASS; no amortized proof/counterexample; no Θ; corridor unchanged; alpha108 never upper
- **Proof gaps:**
  - Root main honest; fix POD_REPORT/BLOCKER stale p2 slice range and H^m deficit index; w2 slice quant wrong vs authoritative; no all-n proof/counterexample; no Θ.
- **Prior-art note:**
  - Pod E phase25 roots/w1-w5; MY receipt340
- **Notes:**
  - Main honest; doc range/deficit typo and w2 quant stale; no proof.

### P25-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_J/R2/Rphi/B2/B1/R_full/Rrep≥cn/true entropy gap/weak TRMI; no all-n slicing/amortized induction or certified counterexample; B1 positive sampled P2 only/min .1703205 but fails H/H×H; B2 valid mean-only; variance K2 only R2; H min R_J .08125121; cH stands; prior phase24/23/22/21/20/19/18/16/15/14/CE/Fourier/alpha/K1 unchanged; alpha(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase25; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/R2/Rphi/B2/B1/R_full/Rrep uniform positivity, Λ lower bound all unproved; no certified-global counterexample; no all-n slicing/amortized induction; slices of H tight point nonface zero-gap crystals; naive slicing gaps negative; no positive amortized potential; no invalid support-EL. Prior: phase24 B1 positive wider P2 min .1703205 no B1≤0; w3 rational formula/current p2 .181092201 corrected transient .292036566 fixed; 198/198 concavity-like no theorem; no SOS/interval/global P2 proof/counterexample; phase23 exact p2 Q(u1) RJ .23469653145681188/B2 .22611466941223177/R2 .311468746 membership/KKT vertex support21; no below-p2/negative; no global P2 proof/SOS/interval/counterexample; phase22 B2 valid mean-only min H .04705074; variance K2 valid R2 only not R_J (>RJ13/19); no negative/below H; phase21 full586 Handelman numeric only/Farkas verified no exact/no SOS/no Q<0/no degree4; phase20 finite-DAG Bellman equivalence/cH stands after ccap double-p_y retraction; phase19 V=1 false; phase18 Rfull valid/RJ valid; phase16 E Z identity false actual Rrep positive; phase15 support refuted global H×H; phase14; CE/FW refuted; finite alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; K1 gap .000491897; never use108 upper.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_e_entropy/LEDGER.md
  - runs/phase25/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No all-n slicing/amortized induction; no uniform entropy bounds; no counterexample; conditional only; no unconditional Θ
  - prior corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - H R_J .08125121; p2 .2346965315/B2 .226114669; H slices0; naive gaps negative; no amortized potential; w5 PASS; K1 gap .000491897; alpha authority108..112 Lean114
  - prior receipts phase24/23/22 etc; no Θ proof
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/entropy lower bounds unproved; no all-n slicing/amortized induction; no counterexample; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–24; Phase25
- **Notes:**
  - No solution; slice-face false/naive induction fails; amortized potential open.

### P25-D1 — P2 higher-degree orbit counts, algebraic field, corrected arrays/Hessian concavity evidence.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID META/EVIDENCE / NO GLOBAL PROOF  |  **Auditor:** c7-v-w3
- **Claim:** P2 higher-degree orbit counts, algebraic field, corrected arrays/Hessian concavity evidence.

### P25-C1 — Higher-degree Handelman d5 LP and module-level2 SOS SDP certificates/Gram/duals/gaps.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NO CERTIFICATE YET / RUNNING  |  **Auditor:** c7-v-w3
- **Claim:** Higher-degree Handelman d5 LP and module-level2 SOS SDP certificates/Gram/duals/gaps.

### P25-R1 — Q/B1/R_J if present.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID KNOWN POSITIVE / NO PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Q/B1/R_J if present.

### P25-T1 — Pod S root and complete Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod S root and complete Theta(C7).

### E25-01 — Slice-face claim REFUTED at tight/nonproduct points: first-coordinate normalized slices p_a=p(a,·)/w_a of u1 face p need NOT lie in P_{n−1}. Face slices: p1²→p1 (5/5 energy θ^-1), p1³→p1² (5/5), p1⊗p2→p2 first slices5/5 (last slices7/7 NONface), uniform n3→n2 7/7. NONface: H n3 all7 first and7 last slices are uniform on affine lines of7 points in F7² mass1/7 density1/49; nonface crystals q diagonal all C_i=1,E[a]=0, slice R_J=R2=R_phi=0; energy1/7=.142857 vs θ^-2=.090852 residual .05201; H entire gap RJ=R2=.08125121,Rphi=.15249066 is mixing/first-level. p2 n2 all7 slices nonface supports2–4 energies .448–.680 vs θ^-1 .301417; slice RJ by a [.185725,0,.041478,.041478,0,.185725,.399924], two zero-gap slices mass.122 each. S62/S65/p* at u1 0/7 face (res max .200/.167/.237); Hdef/S20 s=.6 nonface. H×H first slices line⊗H on n5 nonface residual .0014,RJ=R2=.08125121,Rphi=.15249066,mass1/7; H^m first slice line⊗H^{m−1}: RJ=(m−1)*.08125121; per-n deficit vs cH(3m−2) constant2cH=.054167. Refutation of slice-face claim only; no counterexample to true RJ/R2/Rphi positivity; all tested slices nonnegative/totals positive.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED SLICE-FACE CLAIM: H/P2/S62/S65/P*/H×H/HDEF/S20 SLICES NONFACE; H LINE-UNIFORM CRYSTALS RJ=R2=RPHI=0; HXH SLICE .081251; PRODUCTS/UNIFORM SLICES FACE; NO COUNTEREXAMPLE TO RJ POSITIVITY  |  **Auditor:** c7-v-w4
- **Claim:** Slice-face claim REFUTED at tight/nonproduct points: first-coordinate normalized slices p_a=p(a,·)/w_a of u1 face p need NOT lie in P_{n−1}. Face slices: p1²→p1 (5/5 energy θ^-1), p1³→p1² (5/5), p1⊗p2→p2 first slices5/5 (last slices7/7 NONface), uniform n3→n2 7/7. NONface: H n3 all7 first and7 last slices are uniform on affine lines of7 points in F7² mass1/7 density1/49; nonface crystals q diagonal all C_i=1,E[a]=0, slice R_J=R2=R_phi=0; energy1/7=.142857 vs θ^-2=.090852 residual .05201; H entire gap RJ=R2=.08125121,Rphi=.15249066 is mixing/first-level. p2 n2 all7 slices nonface supports2–4 energies .448–.680 vs θ^-1 .301417; slice RJ by a [.185725,0,.041478,.041478,0,.185725,.399924], two zero-gap slices mass.122 each. S62/S65/p* at u1 0/7 face (res max .200/.167/.237); Hdef/S20 s=.6 nonface. H×H first slices line⊗H on n5 nonface residual .0014,RJ=R2=.08125121,Rphi=.15249066,mass1/7; H^m first slice line⊗H^{m−1}: RJ=(m−1)*.08125121; per-n deficit vs cH(3m−2) constant2cH=.054167. Refutation of slice-face claim only; no counterexample to true RJ/R2/Rphi positivity; all tested slices nonnegative/totals positive.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md §0.1
  - runs/phase25/pod_e_entropy/members/c7-e-w3/README.md §1
  - runs/phase25/pod_e_entropy/members/c7-e-w4/outputs/slices.log
- **Laws checked:**
  - normalized X-slices need not satisfy W_{n−1}p=θ^{-(n−1)}1; H/p2/S62/S65/p*/H×H/Hdef/S20 counterexamples
  - H line-uniform slices are crystals RJ=R2=Rphi=0; energy excess .052; parent gap from mixing
- **Exact checks / receipts:**
  - Read root §0.1,w3 README slice table,w4 slices.log; H face False energy .142857 vs .090852; p2 slice RJ list; HxH slice .081251; products/uniform face. Valid refutation of slice-face claim; no positive-floors counterexample.
- **Proof gaps:**
  - No all-n induction; slices nonface/zero-gap; mixing gap essential; no amortized potential.
- **Prior-art note:**
  - Phase25 Pod E w1/w3/w4; slice wildcard.

### E25-02 — Naive slicing/entropy-chain induction FAILS/obstruction: exact chain rule H(Y|X)=H(Y1|X)+E H(Y_suffix|X,Y1) residual≤6.66e−16, but suffix conditional given X=x,Y1=y is proportional to p_{y,z}W(x_suf,z) (Y-row-weighted), NOT normalized X-slice p^(x1); no exact decomposition RJ(p)=Σw_a RJ(p_a)+first-level. Weighted X-slice RJ below parent: p2 .120482 vs .234697 (Δ.114215; w3/w4 exact-weight; w2 .110084 differs, root flags w3/w4 authoritative), S62 .134870 vs .210745 (Δ.075874), S65 .146831 vs .232442 (Δ.085611), p* .167577 vs .252734 (Δ.085157), H 0 vs .081251 (Δ.081251), uniform n3 1.407199 vs2.110798 (Δ.703599). Naive gap RJ−(first+Σw slice) negative: p2 −.073006,H −.300025,S62 −.104051,S65 −.103813,p* −.032707,Hdef −.308208,S20 −.052540; target residual nonzero; H weighted slice energy excess .052 far below .300 deficit; no positive amortized correction found. Candidate RJ(p)≥Σw slice held all10 tested (H surplus .081251,uniform +.703599,p2 +.124613,p1²/p1³/p1⊗p2 +.205,S62+.067947,S65+.080540,p*+.068997,H×H+.08125121) but alone gives no lower bound on weighted slice sum; H×H slice per-n deficit constant2cH=.054167. B1 mixing negative at H (−.037884 while slices0), B2 mixing +.047051; induction must nonlinear B2/RJ, not B1. Missing global amortized mixing/Y-prefix potential; no amortized proof/no counterexample to true floors.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID SLICING INDUCTION OBSTRUCTION: NO X-SLICE ENTROPY IDENTITY; WEIGHTED SLICES BELOW PARENT; NAIVE GAPS NEGATIVE; H ZERO-GAP SLICES/ENERGY EXCESS INSUFFICIENT; CANDIDATE SUPERADDITIVITY TESTED BUT NO LOWER BOUND; NO AMORTIZED POTENTIAL; NO PROOF/COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Naive slicing/entropy-chain induction FAILS/obstruction: exact chain rule H(Y|X)=H(Y1|X)+E H(Y_suffix|X,Y1) residual≤6.66e−16, but suffix conditional given X=x,Y1=y is proportional to p_{y,z}W(x_suf,z) (Y-row-weighted), NOT normalized X-slice p^(x1); no exact decomposition RJ(p)=Σw_a RJ(p_a)+first-level. Weighted X-slice RJ below parent: p2 .120482 vs .234697 (Δ.114215; w3/w4 exact-weight; w2 .110084 differs, root flags w3/w4 authoritative), S62 .134870 vs .210745 (Δ.075874), S65 .146831 vs .232442 (Δ.085611), p* .167577 vs .252734 (Δ.085157), H 0 vs .081251 (Δ.081251), uniform n3 1.407199 vs2.110798 (Δ.703599). Naive gap RJ−(first+Σw slice) negative: p2 −.073006,H −.300025,S62 −.104051,S65 −.103813,p* −.032707,Hdef −.308208,S20 −.052540; target residual nonzero; H weighted slice energy excess .052 far below .300 deficit; no positive amortized correction found. Candidate RJ(p)≥Σw slice held all10 tested (H surplus .081251,uniform +.703599,p2 +.124613,p1²/p1³/p1⊗p2 +.205,S62+.067947,S65+.080540,p*+.068997,H×H+.08125121) but alone gives no lower bound on weighted slice sum; H×H slice per-n deficit constant2cH=.054167. B1 mixing negative at H (−.037884 while slices0), B2 mixing +.047051; induction must nonlinear B2/RJ, not B1. Missing global amortized mixing/Y-prefix potential; no amortized proof/no counterexample to true floors.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md §0.2-§0.6
  - runs/phase25/pod_e_entropy/members/c7-e-w3/README.md §2-§3
- **Laws checked:**
  - chain rule exact but X-slices ≠ conditional suffix law; mixing essential
  - weighted slice means below parent; naive gap negative all tested; H energy excess insufficient
  - B1 mixing negative H; B2 positive; no amortized potential/induction proof
- **Exact checks / receipts:**
  - Read root §0.2-§0.6,w3 README; chain residual≤6.66e−16; slice deficits/gaps values; H×H slice .081251; no counterexample; no proof. Valid obstruction/honest.
- **Proof gaps:**
  - No all-n RJ/R2/Rphi≥cn proof; no amortized mixing/Y-prefix potential; H/H×H zero/small slice gaps; KKT/energy slack conversion missing; no counterexample.
- **Prior-art note:**
  - Phase25 Pod E w2/w3/w4/root.

### S25-01 — Higher-degree P2 certificate status: Phase24 corrected level1 SOS SDP numerically infeasible in both solvers: CLARABEL status infeasible value Infinity 145.6s; SCS infeasible value Infinity 25.3s; NO Gram matrices/PSD min-eigenvalues/identity residual/dual/Farkas gap extracted; independent w2 SCS attempts timed out/no solver output; thus numerical infeasibility only, not rigorous algebraic/interval proof, no Q<0 counterexample, no certificate. Phase25 w3 alt check: w1/w4 corrected Lcoeff agree maxdiff2.061995e−11, A diff0,nnz391950 same; polynomial identity at 10 random P2 points max abs error1.793e−13,true const .9591810653234492; tangent Hessian B^T Hessian B at sampled vertices all negative: uniform eig[−36.7311,−22.109] L.959181; p2[−59.9064,−5.9404] L.161684; p1sq[−66.5143,−4.1731] L.384306; w4[−63.2263,−4.2191] L.159997; 100 random vertices min−66.2800,max−3.7650, positive eig count0. Concavity evidence only, no global proof; no certificate; no Q<0. d3/d4 Handelman numeric infeasible; d5/d6 ambient counts huge.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERICAL NEGATIVE/CERTIFICATE ABSENT: CORRECTED LEVEL1 SOS SDP CLARABEL+SCS INFEASIBLE, NO GRAM/DUAL/FARKAS SAVED; POLYNOMIAL IDENTITY VALIDATED BUT NO CERT; TANGENT HESSIAN NEGATIVE AT SAMPLED VERTICES EVIDENCE ONLY; NO Q<0/NO GLOBAL PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Higher-degree P2 certificate status: Phase24 corrected level1 SOS SDP numerically infeasible in both solvers: CLARABEL status infeasible value Infinity 145.6s; SCS infeasible value Infinity 25.3s; NO Gram matrices/PSD min-eigenvalues/identity residual/dual/Farkas gap extracted; independent w2 SCS attempts timed out/no solver output; thus numerical infeasibility only, not rigorous algebraic/interval proof, no Q<0 counterexample, no certificate. Phase25 w3 alt check: w1/w4 corrected Lcoeff agree maxdiff2.061995e−11, A diff0,nnz391950 same; polynomial identity at 10 random P2 points max abs error1.793e−13,true const .9591810653234492; tangent Hessian B^T Hessian B at sampled vertices all negative: uniform eig[−36.7311,−22.109] L.959181; p2[−59.9064,−5.9404] L.161684; p1sq[−66.5143,−4.1731] L.384306; w4[−63.2263,−4.2191] L.159997; 100 random vertices min−66.2800,max−3.7650, positive eig count0. Concavity evidence only, no global proof; no certificate; no Q<0. d3/d4 Handelman numeric infeasible; d5/d6 ambient counts huge.
- **Evidence files:**
  - runs/phase25/pod_s_spectral/w3_alt_cert/outputs/01_alt_check.json
  - runs/phase25/pod_s_spectral/w4_degree_theory/outputs/01_degree_field_summary.json
- **Laws checked:**
  - level1 SOS CLARABEL/SCS infeasible reported no Gram/dual; numerical only not rigorous proof/Q<0
  - w1/w4 arrays/poly agree; tangent Hessian negative at sampled vertices; concavity evidence only, no global proof
- **Exact checks / receipts:**
  - Read w3 alt check,w4 degree summary,Phase24 synthesis/w5; CLARABEL/SCS infeasible no Gram/Farkas; L diff2.06e−11,A diff0; Hessian all neg sampled; no global proof/certificate. Valid numerical negative.
- **Proof gaps:**
  - No rigorous algebraic/interval SOS infeasibility/certificate; no Gram/PSD/eigenvalues/dual gap; no Q<0; no global P2 proof; d5/d6 not solved.
- **Prior-art note:**
  - Phase23/24 SDP; phase25 Pod S w3/w4/w5.

### S25-02 — Phase25 higher-degree P2 attempts pending/incomplete: w1 generated degree5 orbits meta (deg5 members npz 9.76MB) and d5 LP combine script; NO d5 LP output/solver status/Farkas at cutoff. w2 module level2 script only; NO module2 output/solver status/Gram/certificate. w4 degree field summary: P2 vars49,face dim24,symmetry group order392; orbit counts degree0..6 [1,1,10,73,808,7639,67224]; raw monomial counts [1,49,1225,20825,270725,2869685,25827165]; cumulative orbit columns [1,2,12,85,893,8532,75756]; phase23 Handelman ranks d3=12,d4=81; d5=7639 cols cumulative8532,d6=67224 cols cumulative75756 ranks not computed. Algebraic field u1 degree3 minpoly u³−2u²−u+1 residual0 disc49 θ=7/(1+2u1); log(1/u1),lnC0 transcendental need rational intervals; exact verification needs field/interval arithmetic. margin sampled min .159996678354 support23 vertex; L range−59.691..65.949 const .959181065; implications degree3/4 & level1 fail due rank/multiplier limitations not L negative. Strategies d5/d6 selected multipliers/higher module/exact rational LDL etc proposed; none implemented result. w5 verify early pass=false pending Phase25 w1/w2/w3 outputs. No certificate/no Q<0/no proof.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PENDING/INCOMPLETE HIGHER-DEGREE P2: D5 7639 COLS/D6 67224 COLS ORBIT COUNTS; D5/MODULE2 NOT SOLVED/NO OUTPUTS; FIELD/DEGREE THEORY VALID; W5 PENDING PASS FALSE; NO CERTIFICATE/Q<0/PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Phase25 higher-degree P2 attempts pending/incomplete: w1 generated degree5 orbits meta (deg5 members npz 9.76MB) and d5 LP combine script; NO d5 LP output/solver status/Farkas at cutoff. w2 module level2 script only; NO module2 output/solver status/Gram/certificate. w4 degree field summary: P2 vars49,face dim24,symmetry group order392; orbit counts degree0..6 [1,1,10,73,808,7639,67224]; raw monomial counts [1,49,1225,20825,270725,2869685,25827165]; cumulative orbit columns [1,2,12,85,893,8532,75756]; phase23 Handelman ranks d3=12,d4=81; d5=7639 cols cumulative8532,d6=67224 cols cumulative75756 ranks not computed. Algebraic field u1 degree3 minpoly u³−2u²−u+1 residual0 disc49 θ=7/(1+2u1); log(1/u1),lnC0 transcendental need rational intervals; exact verification needs field/interval arithmetic. margin sampled min .159996678354 support23 vertex; L range−59.691..65.949 const .959181065; implications degree3/4 & level1 fail due rank/multiplier limitations not L negative. Strategies d5/d6 selected multipliers/higher module/exact rational LDL etc proposed; none implemented result. w5 verify early pass=false pending Phase25 w1/w2/w3 outputs. No certificate/no Q<0/no proof.
- **Evidence files:**
  - runs/phase25/pod_s_spectral/w1_handelman_d5/outputs/deg5_orbits_meta.json
  - runs/phase25/pod_s_spectral/w4_degree_theory/outputs/01_degree_field_summary.json
  - runs/phase25/pod_s_spectral/w2_higher_sos/scripts/01_module_level2.py
- **Laws checked:**
  - d5/module2 scripts only; no outputs/solver results
  - orbit counts/field summary valid; no certificate/Q<0/global proof
- **Exact checks / receipts:**
  - Read w4 degree summary,w5 early verify,w1 meta/scripts; d5 cumulative8532,d6 75756; no d5 LP output; w2 no output; w5 pass false; no cert. Valid pending/honest.
- **Proof gaps:**
  - No d5/d6 Handelman or module2 solver result; no exact rational/interval cert; no PSD Gram/dual gap; no Q<0; no global P2 proof.
- **Prior-art note:**
  - Phase24 degree1 SOS; phase25 Pod S w1/w2/w4/w5.

### S25-03 — Docs/roots coverage: Pod E PHASE25_RESULTS.md/json present honest: slice-face claim false; H/p2 nonface slices; H line crystals RJ0; H×H slice; no X-slice identity; naive gaps negative; candidate superadditivity tested10 but no lower bound; no amortized potential/all-n proof; no counterexample; w5 PTC PASS; w2 weighted p2 .110084 vs w3/w4 .120482 discrepancy flagged root (w3/w4 authoritative; w2 qualitative conclusion stands). Pod S PHASE25_RESULTS root absent at cutoff18:44:25; w3 alt cert,w4 degree theory,w1 orbit meta+scripts,w2 script present; w5 verify pass=false audit_complete=false early pending Phase25 outputs; no d5/module2 solver outputs; no actual P2 certificate. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w5 pending accurately flagged.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST (SLICE-FACE FALSE/NO INDUCTION/NO AMORTIZED PROOF; W2 WEIGHTED DISCREPANCY FLAGGED W3/W4 AUTHORITATIVE); POD S ROOT ABSENT CUTOFF; W5 PASS FALSE PENDING D5/MODULE2; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Docs/roots coverage: Pod E PHASE25_RESULTS.md/json present honest: slice-face claim false; H/p2 nonface slices; H line crystals RJ0; H×H slice; no X-slice identity; naive gaps negative; candidate superadditivity tested10 but no lower bound; no amortized potential/all-n proof; no counterexample; w5 PTC PASS; w2 weighted p2 .110084 vs w3/w4 .120482 discrepancy flagged root (w3/w4 authoritative; w2 qualitative conclusion stands). Pod S PHASE25_RESULTS root absent at cutoff18:44:25; w3 alt cert,w4 degree theory,w1 orbit meta+scripts,w2 script present; w5 verify pass=false audit_complete=false early pending Phase25 outputs; no d5/module2 solver outputs; no actual P2 certificate. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w5 pending accurately flagged.
- **Evidence files:**
  - runs/phase25/pod_e_entropy/PHASE25_RESULTS.md
  - runs/phase25/pod_s_spectral/w5_phase25_audit/outputs/verify_phase25_audit.json
- **Laws checked:**
  - Pod E root honest incl w2 discrepancy; Pod S root absent; w5 pass false pending; no certificate
  - no other pods; no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,w5 verify,w3/w4; slices values/gaps consistent; w5 pass false pending; no cert; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - No all-n RJ/R2/Rphi proof; no amortized potential; no P2 higher-degree certificate; no Q<0; no Q_H²/Theta.
- **Prior-art note:**
  - Phase25 Pod E/S.

### ALL25-01 — FINAL ANSWER phase25: NO complete proof of Theta(C7) exists in audited phase25 material. Slice-face claim REFUTED: H n3 all7 first+7 last slices uniform affine lines (crystals RJ=R2=Rphi=0,energy1/7=.142857 vs θ^-2=.090852,residual .05201); p2 all7 slices nonface supports2–4 energies.448–.680 vs .301417,slice RJ[.185725,0,.041478,.041478,0,.185725,.399924]; S62/S65/p* 0/7 face; Hdef/S20 nonface; H×H slice line⊗H n5 RJ .081251; H^m slice (m−1)*.081251; only products/uniform slices face. No X-slice entropy identity: chain rule residual≤6.66e−16 but suffix conditional is Y-row-weighted p_yzW not X-slice; weighted slice RJ below parent H0 vs.081251,p2 .120482 vs.234697(w3/w4;w2.110084 differs),S62 .134870 vs.210745,S65 .146831 vs.232442,p* .167577 vs.252734,uniform1.407199 vs2.110798; naive gaps negative p2−.073006,H−.300025,S62−.104051,S65−.103813,p*−.032707,Hdef−.308208,S20−.052540; H energy excess .052 far below .300 deficit; candidate RJ≥Σw slice held10 tested (H surplus .081251,uniform+.703599,p2+.124613) but no lower bound on slice sum; H×H per-n deficit constant2cH=.054167; B1 mixing negative H−.037884 while slices0,B2+.047051; missing amortized mixing/Y-prefix potential; no proof/no counterexample to true floors. Pod S higher-degree P2: Phase24 corrected level1 SOS SDP CLARABEL infeasible145.6s,SCS infeasible25.3s,no Gram/dual/Farkas saved (numerical only not rigorous proof/no Q<0); w3 alt check w1/w4 arrays agree L diff2.06e−11,A diff0,poly identity max error1.79e−13; tangent Hessian at vertices all negative(-66.51..-3.765) concave evidence only; w3 no global proof; w1 d5 orbits7639 cols cumulative8532,d6 67224 cumulative75756, d5 LP/module2 scripts no outputs/solver at cutoff; w5 pass=false audit incomplete pending d5/module2; w4 field Q(u1) degree3 minpoly u³−2u²−u+1 logs transcendental; no certificate/no Q<0. Pod E root present honest,w5 PTC PASS,w2 weighted discrepancy flagged w3/w4 authoritative; Pod S root absent cutoff18:44:25; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); SLICE-FACE CLAIM REFUTED (H/P2 ETC NONFACE/ZERO-GAP); NO X-SLICE IDENTITY/NO AMORTIZED INDUCTION (NAIVE GAPS NEGATIVE); CORRECTED LEVEL1 P2 SOS NUMERICALLY INFEASIBLE NO RIGOROUS CERT/NO Q<0; D5/MODULE2 PENDING W5 PASS FALSE; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase25: NO complete proof of Theta(C7) exists in audited phase25 material. Slice-face claim REFUTED: H n3 all7 first+7 last slices uniform affine lines (crystals RJ=R2=Rphi=0,energy1/7=.142857 vs θ^-2=.090852,residual .05201); p2 all7 slices nonface supports2–4 energies.448–.680 vs .301417,slice RJ[.185725,0,.041478,.041478,0,.185725,.399924]; S62/S65/p* 0/7 face; Hdef/S20 nonface; H×H slice line⊗H n5 RJ .081251; H^m slice (m−1)*.081251; only products/uniform slices face. No X-slice entropy identity: chain rule residual≤6.66e−16 but suffix conditional is Y-row-weighted p_yzW not X-slice; weighted slice RJ below parent H0 vs.081251,p2 .120482 vs.234697(w3/w4;w2.110084 differs),S62 .134870 vs.210745,S65 .146831 vs.232442,p* .167577 vs.252734,uniform1.407199 vs2.110798; naive gaps negative p2−.073006,H−.300025,S62−.104051,S65−.103813,p*−.032707,Hdef−.308208,S20−.052540; H energy excess .052 far below .300 deficit; candidate RJ≥Σw slice held10 tested (H surplus .081251,uniform+.703599,p2+.124613) but no lower bound on slice sum; H×H per-n deficit constant2cH=.054167; B1 mixing negative H−.037884 while slices0,B2+.047051; missing amortized mixing/Y-prefix potential; no proof/no counterexample to true floors. Pod S higher-degree P2: Phase24 corrected level1 SOS SDP CLARABEL infeasible145.6s,SCS infeasible25.3s,no Gram/dual/Farkas saved (numerical only not rigorous proof/no Q<0); w3 alt check w1/w4 arrays agree L diff2.06e−11,A diff0,poly identity max error1.79e−13; tangent Hessian at vertices all negative(-66.51..-3.765) concave evidence only; w3 no global proof; w1 d5 orbits7639 cols cumulative8532,d6 67224 cumulative75756, d5 LP/module2 scripts no outputs/solver at cutoff; w5 pass=false audit incomplete pending d5/module2; w4 field Q(u1) degree3 minpoly u³−2u²−u+1 logs transcendental; no certificate/no Q<0. Pod E root present honest,w5 PTC PASS,w2 weighted discrepancy flagged w3/w4 authoritative; Pod S root absent cutoff18:44:25; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase25/pod_v_verify/c7-v-w4/submission.md
  - runs/phase25/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - slice-face false; slice crystals zero-gap; no X-slice identity; naive induction gap negative; no amortized potential
  - P2 level1 SOS numerical infeasible no cert; Hessian concave evidence only; d5/module2 pending; no Q_H²/108/Theta
- **Exact checks / receipts:**
  - Read Pod E/S roots/workers; H slices RJ0 energy.142857/p2 slice list; chain residual≤6.66e−16; gaps negative; SOS CLARABEL/SCS infeasible no Gram; w5 pass false pending; no negative true floors; no proof/no Theta; corridor unchanged.
- **Proof gaps:**
  - No all-n RJ/R2/Rphi proof; no amortized mixing/Y-prefix potential; no exact P2 higher-degree SOS/Handelman cert; level1 no Gram/dual/Farkas; no Q<0; no Q_H² alpha/code/theta-tightness; no Theta.
- **Prior-art note:**
  - Phase22-24; phase25 Pod E/S.

### P25-SLICE-FACE — Slices of u1 global minimizers are face points / conditioning structures.

- **Pod/source:** Pod E w1/w2/w3/w4/w5, Pod S/V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/CORRECTION: SLICES OF GLOBAL MINIMIZERS NOT GENERALLY FACE; H LINE-UNIFORM CRYSTALS, P2 ALL NONFACE, S62/S65/P*/HXH NONFACE; NO COUNTEREXAMPLE TO ENTROPY FLOORS  |  **Auditor:** c7-v-w5
- **Claim:** Slices of u1 global minimizers are face points / conditioning structures.
- **Laws checked:**
  - face_results
  - support
  - scope
- **Exact checks / receipts:**
  - H 7/7 first+last slices nonface line crystals energy.142857 vs.090852 residual.052,slice RJ=R2=Rphi=0
  - p2 all7 nonface supports2-4 energy.448-.680 vs.301417; slice RJ list two zero-gap; products/uniform face
  - HxH line⊗H nonface RJ.081251; H^m deficit2c_H; no negative slice; no proof/counterexample
- **Proof gaps:**
  - no proof of floors; slice-face false; zero-gap slices block induction; no amortized potential
- **Prior-art note:**
  - entropy slice/chain-rule standard; internal Phase25
- **Notes:**
  - H 7/7 first+last slices nonface line crystals energy.142857 vs.090852 residual.052,slice RJ=R2=Rphi=0
  - p2 all7 nonface supports2-4 energy.448-.680 vs.301417; slice RJ list two zero-gap; products/uniform face
  - HxH line⊗H nonface RJ.081251; H^m deficit2c_H; no negative slice; no proof/counterexample

### P25-SLICING-INDUCTION — All-n slicing/entropy-chain induction, weighted-slice/amortized potential claims, B1 mixing.

- **Pod/source:** Pod E w1-w5, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/OBSTRUCTION + CORRECTION: NAIVE SLICING INDUCTION FALSE AT NONPRODUCTS; WEIGHTED X-SLICE INEQUALITY ONLY EMPIRICAL (W2 P2 WEIGHTED DISCREPANCY FLAGGED); NO X-SLICE IDENTITY; B1 MIXING NEGATIVE; NO AMORTIZED POTENTIAL/PROOF; NO COUNTEREXAMPLE TO FLOORS  |  **Auditor:** c7-v-w5
- **Claim:** All-n slicing/entropy-chain induction, weighted-slice/amortized potential claims, B1 mixing.
- **Laws checked:**
  - identity
  - discrepancy
  - false_induction
  - B1_B2
  - potential
- **Exact checks / receipts:**
  - entropy chain exact residual6.66e−16 but suffix law not X-slice; no exact X-slice identity
  - naive induction gaps negative H−.300025,p2−.073006,S62−.104051,S65−.103813,p*−.032707,Hdef−.308208,S20−.052540; products~0
  - weighted-slice inequality held tested but unproved; w2 p2 weighted .110084 vs authoritative .120482; H B1 mixing−.037884,B2+.047051; no amortized potential/proof/counterexample
- **Proof gaps:**
  - no all-n induction; Y-row conditional not X-slice; zero-gap slices; no lower bound slice sum; w2 weighted p2 discrepancy; no potential theorem
- **Prior-art note:**
  - entropy chain-rule/slicing standard; internal Phase25
- **Notes:**
  - entropy chain exact residual6.66e−16 but suffix law not X-slice; no exact X-slice identity
  - naive induction gaps negative H−.300025,p2−.073006,S62−.104051,S65−.103813,p*−.032707,Hdef−.308208,S20−.052540; products~0
  - weighted-slice inequality held tested but unproved; w2 p2 weighted .110084 vs authoritative .120482; H B1 mixing−.037884,B2+.047051; no amortized potential/proof/counterexample

### P25-P2-HIGHDEG-SOS — P2 higher-degree Handelman d5/d6 and higher/lower SOS certificate, Hessian concavity, exact verification design.

- **Pod/source:** Pod S w1/w2/w3/w4/w5 + Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/NUMERIC + PENDING: NO HIGHER-DEGREE/LEVEL1 SOS CERTIFICATE; REPORTED NUMERICAL INFEASIBILITY WITHOUT GRAM/DUAL; CORRECTED ARRAYS VERIFIED; SAMPLED HESSIAN CONCAVITY EVIDENCE ONLY; NO GLOBAL P2 PROOF/COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** P2 higher-degree Handelman d5/d6 and higher/lower SOS certificate, Hessian concavity, exact verification design.
- **Laws checked:**
  - orbits
  - SOS
  - concavity
  - field
- **Exact checks / receipts:**
  - d5 8532 cols/7639 orbits,d6 75756/67224; ranks unknown; no Handelman d5/d6 solve
  - level1 SOS CLARABEL/SCS reported infeasible no Gram/dual/Farkas; w2 timed out; arrays verified A identical/poly error1.79e−13; no cert
  - Hessian negative at104 sampled points/vertices evidence concavity only; no all-vertex/Hessian PSD cert/vertex enum; no exact/rational reconstruction; no proof/Q<0
- **Proof gaps:**
  - d5/d6 untested, no Gram/Farkas/PSD cert; vertex enum incomplete; exact/interval reconstruction absent; Hessian evidence finite sampled; no Q<0
- **Prior-art note:**
  - Handelman/SOS/PSD standard; Q(u1) field; internal Phase25
- **Notes:**
  - d5 8532 cols/7639 orbits,d6 75756/67224; ranks unknown; no Handelman d5/d6 solve
  - level1 SOS CLARABEL/SCS reported infeasible no Gram/dual/Farkas; w2 timed out; arrays verified A identical/poly error1.79e−13; no cert
  - Hessian negative at104 sampled points/vertices evidence concavity only; no all-vertex/Hessian PSD cert/vertex enum; no exact/rational reconstruction; no proof/Q<0

### P25-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B2/K2, c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B2/K2, c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; B2 valid/K2 only R2; B1 new min .1703205 no negative; c_H stands/c_cap retracted; Q baseline vertex; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; B2 valid/K2 only R2; B1 new min .1703205 no negative; c_H stands/c_cap retracted; Q baseline vertex; no Pod T

### P25-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; w2 weighted p2 discrepancy; u1 vs window caveat; SOS numerical infeasible no Gram; d5 pending; binary npz; no Pod T
  - no complete proof/certificate/counterexample; root E present S absent poll
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; w2 weighted p2 discrepancy; u1 vs window caveat; SOS numerical infeasible no Gram; d5 pending; binary npz; no Pod T
  - no complete proof/certificate/counterexample; root E present S absent poll

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (9 candidate-bearing docs): `pod_s_spectral/w2_higher_sos/README.md`, `pod_s_spectral/w2_higher_sos/submission.md`, `pod_s_spectral/w3_alt_cert/README.md`, `pod_s_spectral/w3_alt_cert/submission.md`, `pod_s_spectral/w4_degree_theory/README.md`, `pod_s_spectral/w4_degree_theory/outputs/01_degree_field_summary.json`, `pod_s_spectral/w4_degree_theory/submission.md`, `pod_s_spectral/w5_phase25_audit/README.md`, `pod_s_spectral/w5_phase25_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE25_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase24.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase24.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase25_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase25_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase25_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


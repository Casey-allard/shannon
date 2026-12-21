# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:40:42+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **27**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=3, `OTHER`=1, `OVERCLAIM`=1, `PRIOR_ART`=2, `PROVED_FRAGMENT`=3, `VALID_FRAGMENT`=16.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P24-CAL-01 — Phase-24 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase24 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase24/pod_v_verify/lead/outputs/pod_v_harness_p24.json
  - runs/phase24/pod_v_verify/lead/outputs/check_pod_l_constants_p24.json
  - runs/phase24/pod_v_verify/lead/outputs/check_msquad47_p24.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P24-STATE — Phase-24 starting state: NO complete proof; exact p2 in Q(u1) verified (support21,W^⊗2p2=θ^-2 1,R_J .23469653145681188,B2 .22611466941223177,R2 .311468746,B1 .1810922014); p2 best sampled R_J/B2 only (1200 w1 LP vertices min p2-orbit, numerical +3.3e−15 above exact => below_p2 tolerance mislabel); no below-p2/negative; B1 positive all253 sampled P2 rows min .1787770812 but fails H−.037884/H×H−.075768, B1≥0 on P2⇒B2>0⇒RJ>0 unproved; no concavity theorem/complete vertices/SOS/interval global P2 proof; Q baseline corrected: w4 support23 LP vertex Q .159996678354<R p2 .161684456312 but positive (Rfull .226431399003>0), its RJ .282407661995/B2 .257748343816 above p2; n2 Handelman d3/d4 numerically infeasible only (d4 rounded Farkas on stored floats; d3 matrices absent); w2 SOS SDP unsolved/no cert and wrong target scaling Aadj=M7−I=u1*A0 missing1/u1 (uniform valid P2 Wu=θ^-2; root invalid-subspace reason wrong); no theta-tightness/Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-23 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-24 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-23 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. n2 P2: W^{⊗2} on49 vars rank25,dim24,G2 order392,orbit counts deg0..3[1,1,10,73]=85,d4 adds808=893. Exact p2 in Q(u1): u³−2u²−u+1=0,θ=7/(1+2u),support21,W^{⊗2}p2=θ^-2 1 all49; EC0=(−77739/49)+(174760/49)u+(−62372/49)u²=.7397222877822244,EC1=(2799/7)+(−6276/7)u+320u²=.8506666526062364,target.22851885825988036; R_J=.23469653145681188,B2=.22611466941223177,R2=.311468746,B1=.1810922014; p1² RJ.4099998068/B2.3890568830; uniform n2 RJ1.4071988216/B2 1.0602493856; B2≤RJ≤R2≤Rφ valid. p2 best sampled RJ/B2 only: w1 1200 LP vertices min p2 orbit .23469653145681518 +3.3e−15 above exact=>below_p2 field tolerance mislabel,next distinct support24 .271052725; w4 150 verts,100 mixtures min.55902738/.50471093,rays>p2; w3 100 verts min.278395976/.253438450; w2 340 points any≤0 false,below_p2 false,min p2,slopes at p2 positive; no below-p2/negative counterexample. B1=Σz−target≤B2≤RJ positive ALL253 sampled P2 rows (3 bases+150 verts+100 mixes; root250 excludes bases): min vertex LPvertex83 B1.1787770812245/B2.2522695921/RJ.2738926159; p2.1810922014,p1².3048044383,uniform.6544726661,S20.163242; FAILS H −.0378842298,H×H −.0757684596; if B1≥0 on P2 then B2>0⇒RJ>0 unproved; w3 199/199 segments concave-like midpoint>avg observation only no theorem; no complete vertex enumeration/min-at-vertices/SOS/Lasserre/interval B&B/exact global P2 proof; n2 min alone not all-n/window. Q: p2 NOT min sampled tangent Q/R_full; w4 support23 LP vertex seed20261221 (w4_min_vertex_p.npy) Cfull.5709172725608,target.3340795624992,Rfull.2264313990033>0,Q_C0*.159996678354(C0w4)/.159996699828(C0w3)<p2 .1616844563117/.1616844832245 but positive; vertex RJ.282407661995/B2.257748343816 above p2; w3 300 verts missed; w2 SLSQP local; p2 feasible tangent LP min+1.697155891 first-order local; Hessian at boundary support21 kerA24 all negative min−59.906/max−5.940 nonconvex boundary. n2 Handelman d3 85 cols rank12 infeasible status2,Farkas b.y−.1651191083,min Aᵀy≈−3.64e−17,max slack−.200826,d3 A,b NOT saved; d4 893 cols rank81 infeasible status2,raw Farkas b.y−.001371775247,min Aᵀy−1.084e−18,max slack−.0128444; n2_d4_data.npz float A420×893,b420; rounded y/1000 b.y−.000182585974<0,min Aᵀy+1.256607126e−8>0 on stored float A,b only; no exact interval/rational error analysis; d5+ not attempted; numerical sampled obstruction degree≤3/4 orbit-sum Handelman only, NOT exact/global proof/NOT Q<0 counterexample. w2 SOS SDP assembled 50 blocks25×25,16250 Gram vars,2925 constraints,A_sos.npz2925×16250 nnz391950; no solver status/objective/gap/eig/residual/Gram PSD matrices; CLARABEL/SCS stopped at wrap; no certificate. ROOT invalid-subspace reason wrong: W=M7^{⊗2}, uniform u=1/49 gives Wu=.09085197228222656=θ^-2 exactly, valid interior P2; ACTUAL w2 bug Aadj=M7−I=u1*A0 ⇒ WA=W*Aadj=u1*W*A0,Tcoef=LN/m gives T_wrong=u1*T_true target missing1/u1; uniform Twd.343818457 vs Ttrue≈.61956,Lw2=true L+≈.27574; uniform Lw2 1.234902060 vs true.959181065,p1².507012966 vs true.384305592,p2.263384916 vs true.161684456; w2 L not true P2 Q; no cert/result. No lift nonproduct P3/P6. Phase22 B2 valid mean-Taylor min H+.0470507426; K2 variance only R2 NOT RJ; wider RJ449pts no negative; Rfull/R2/Rphi valid; cH stands corrected Phase20 mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only caveat; Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase23 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid(five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-24 focus: audit Phase24 corrected n2 SOS and B1 proof claims; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase23/pod_v_verify/PHASE23_VERIFICATION.md
  - PHASE23_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase23 open obligations carried; Phase24 corrected n2 SOS and B1 proof claims untested

### P24-RESULT-B1 — Phase 24 B1 on P2: positive all wider samples; new sampled min .1703205175864 at w2 LP_1 support25 below prior .17877708; no B1<=0/counterexample; p2 remains min sampled B2/R_J .2261146694/.2346965315 but p2 NOT B1 min; w3 p2 B1 .292036566 wrong duplicated EC, true .1810922014; 198/198 concave-like segment claims rejected; no concavity theorem/exact proof/SOS/interval cert; B1 fails H−.037884/H×H−.075768 so P2-only not global; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID WIDER NEGATIVE SEARCH + NEW SAMPLED B1 MIN .1703205175864 (NO B1<=0/COUNTEREXAMPLE; POSITIVE ALL P2 SAMPLES; P2 MIN SAMPLED B2/RJ ONLY NOT B1 MIN; W3 CURRENT CORRECTED P2 .1810922014/198 SEGMENTS OBSERVATION ONLY; W5 STALE FLAG/OLD MIN) ; NO EXACT/GLOBAL B1 PROOF; NO COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-24 B1 proof/counterexample audit (w2,w4,w5; Pod E root18:36:37; w1/w3 outputs covered via messages/others): B1:=Σ_i(1−E C_i)−target valid ≤B2≤R_J≤R2≤Rφ. NO B1≤0 found on P2; B1 remains positive all wider samples. New sampled min .1703205175864 at w2 LP_1 (gauss_1) support25 EC[.66397660,.84252001],target.3231828657,Λ.274412793879,B2.2391763521,R_J.2576833623;22 points below prior min .17877708,25 below p2 B1 .1810922014. w4 800 distinct random LP vertices support hist21:1,22:4,23:35,24:130,25:630; min V125 support25 B1 .171582641566 EC[.60098354,.89645656],target.33097726,B2.25655033,R_J.28751592;5 vertices B1≤p2;300 mixtures min .248581728; rays p2→20 vertices t=.01/.05/.1/.25 min .186241073; no negative. w2 1488 P2 points:290 variable-support LP vertices (120 Gaussian+90 sparse k=1,2,3,5,8,12,20,30,49+80 max-atom, supports21,23,24,25),115 vertex pairs×5=575 edge points,120 mixtures,400 boundary rays,deformed directions; slopes at p2 all positive .81052–1.12381; SLSQP/Powell convex hull return p2 B1 .181092–.2032 not sampled global LP_1 .1703205. w1 1200 Phase23 verts min .178866938518;900 new verts min .172510702712;1500 mixes min .182622278127;100 lines concave-like100;18 SLSQP incl one success False minp−1.7e−16 tolerance feasible, min .172510702712. w3 corrected 250 vertices min .180068997 support22,p2 .181092201,mean .237160. B1≤B2≤RJ verified all tested; **p2 remains min sampled B2/R_J .2261146694/.2346965315, but p2 is NOT min sampled B1**; B1 ordering differs. All finite/nonexhaustive; no B1≤0/counterexample. B1-STRUCTURE/CORRECTED w3: w3 early transient reported p2 B1=.292036566 with duplicated EC=[.739722,.739722]; w3 corrected its output18:35:51/README18:36:08 to true p2 EC=[.739722,.850667],B1=.18109220135165885,B2.2261146694122316,RJ.23469653145681166; current explicit rational EC1/EC2/target formula verified by w2; p2–uniform targeted segment corrected; p1²/uniform match. w3 198 random segments concave-like 198/198 (mid−avg min.051969,median.177211) finite observation only; w5 report/README stale flag of .292036566 and old LPvertex83 min .17877708 superseded by w2 .1703205/w4 .1715826; root updated acknowledges correction. No concavity theorem, complete vertex enumeration, min-at-vertices proof, SOS/Handelman/Lasserre/tangent polynomial, interval B&B, dual/separation, or certified positive lower bound/counterexample. w4 explicit rational formulas/denominators: EC_i rational in p,u1,m=θ^-2; target linear rational Λ; B1 rational-in-p minus linear rational Λ; clearing denominators possible but no certificate. Missing lemma: exact B1≥0 on all P2 (then B2>0,R_J>0 on P2) via concavity/min-at-vertices+complete vertices or certified rational SOS/interval, OR certified B1<0 P2 counterexample (none). B1 fails n3 H −.0378842298,H×H −.0757684596; P2-only proof is not global H argument and not all-n/window. Conditional only uniform R_J≥cn (or B2/B1)⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; unproved; no unconditional Θ; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_v_verify/c7-v-w2/submission.json
  - runs/phase24/pod_v_verify/c7-v-w4/submission.json
  - runs/phase24/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w2 1488 P2 points no B1<=0; LP_1 min .1703205175864 EC[.6639766,.84252001],target.3231828657,B2.2391763521,RJ.2576833623; w4 800 verts min .171582641566; w1 min .172510702712; p2 B1 .1810922014,B2.2261146694,RJ.2346965315; w3 p2 .292036566 wrong duplicated EC; 198/198 concave-like unaccepted; slopes at p2 .81052-1.12381; B1 fails H-.037884/HxH-.075768; no proof
  - w3 current corrected output p2 EC[.739722,.850667],B1.18109220135165885; 198 segments observation only; w5 stale flag/old min; root updated
- **Proof gaps:**
  - No exact/global proof B1>=0 on all P2; no concavity theorem/complete vertex enumeration/min-at-vertices; no rational SOS/Handelman/Lasserre/tangent polynomial/interval B&B/dual/separation certificate; w3 concavity evidence invalid due fixed-p2 bug; no B1<=0 counterexample; B1 fails H/H×H so P2-only not global; conditional only; no Theta(C7) bound

### P24-RESULT-SOS — Phase 24 corrected n2 SOS: target-scaling bug fully diagnosed (old A1=M7−I=u1*Aind ⇒ T_old=u1*T_true, L_old=L_true+(1−u1)T_true; uniform true L .959181 vs old1.234902; p2 true.161684 vs old.263385); corrected polynomial/matrices built w1/w2/w4 identity errors≤3e−15, true values match; NO SDP solver result/status/Gram/PSD eigenvalues/objective/gap/dual; corrected SDP unsolved => NO SOS/PSD certificate; no exact/interval/global P2 proof; no Q<0 counterexample; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTED POLYNOMIAL IDENTITY/TARGET DIAGNOSIS + ACTUAL SOLVE: W1 CORRECTED TRUE-P2 SOS SDP BOTH CLARABEL STATUS INFEASIBLE(145.6S) AND SCS STATUS INFEASIBLE(25.3S); NO GRAM MATRICES/MIN_EIG/RESIDUAL/DUAL/FARKAS ⇒ NUMERICAL INFEASIBILITY OF LEVEL-1 QUADRATIC-MODULE SOS ANSATZ ONLY, NOT L<0/Q<0 PROOF, NOT EXACT/GLOBAL; NO SOS/PSD CERTIFICATE; W2 SECOND SOLVE TIMEOUT/RUNNING NO OUTPUT; NO EXACT/INTERVAL/GLOBAL PROOF; NO Q<0 COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-24 corrected n2 SOS audit (w2,w4,w5; Pod S root absent final poll; w1/w2/w4 corrected arrays present): old Phase23 w2 target scaling bug fully diagnosed/reproduced. A1_old=M7−I=u1*A_ind (weighted adjacency, not 0/1); on W-support A_old=u1*A_ind; Tcoef=LN/m ⇒ T_old=u1*T_true, missing factor1/u1=1.8019377358; C unaffected; L_old=L_true+(1−u1)*T_true. Face B=null_space(W),p0=uniform VALID: Wu=M1=θ^-2=.0908519722822266 all entries residual2.8e−17; root Phase23 'Wu=.224631 invalid subspace' WRONG; actual bug target scaling only. True vs old values: uniform Cfull.131764601021489,target.6195394524387414,Rfull1.4071988215699,Ltrue .9591810653234492,old1.234902060482354,diff.2757209951589048; p1² true Cfull.503727011269842,target.2757209951589049,Rfull.40999980680000014,Ltrue.38430557936233767,old.50701296607,diff.12270738667; p2 true Cfull.6129735245949439,target.22851885825987983,Rfull.26091467561281173,Ltrue.16168445631165107,old.26338491584,diff.1017004595; w4 support23 vertex true Cfull.5709172725607634,target.3340795625,Rfull.2264313990,Ltrue.15999667835387377,old.3086760709,diff.1486793925. Corrected w4/w2/w3/w1: A_raw 0/1 adjacency counts, true target=ln(1/u1)/m p^T(W∘A_raw)p; corrected polynomial identity errors [0,1.804112e−16,1.235123e−15,1.554312e−15,3.053113e−16]; Lcoeff range−59.691065620526786..65.94872600888426,L_const corrected .95918106532345; matches true values≤1e−12. Corrected matrices saved: w1 A_sos_trueP2.npz/Lcoeff_trueP2.npy; w2 A_sos_corrected.npz/Lcoeff_corrected.npy/01_corrected_values.json; w4 A_sos_corrected.npz/Lcoeff_corrected.npy/01_corrected_P2_poly.json; sizes 50 blocks25×25,gram_variables16250,poly_constraints2925,A2925×16250,A_nnz391950. CORRECTED SDP ACTUALLY SOLVED (w1 outputs18:38, verified by w3/w5): w1 01_corrected_sos_p2.json/summary: CLARABEL status='infeasible',value=inf,seconds145.6; SCS status='infeasible',value=inf,seconds25.3; both returned infeasible (not optimal/optimal_inaccurate). NO Gram matrices/no PSD min_eig_blocks/no identity residual/no dual/Farkas extracted. w2 original SCS timeout~150s only values/A/L; w2 02_solve_sdp_fast still running timeout120 at close no output JSON/Gram. Numerical infeasibility of level-1 quadratic-module SOS ansatz only; does NOT prove L<0/Q<0 and is not exact/global proof; NO SOS/PSD certificate/rigorous lower bound/dual gap. Only corrected polynomial identity/value data plus numerical dual-solver infeasibility status. w3 true P2 300 LP vertices L range[.15999667835387,.48218694646800] supports23:14,24:47,25:239;300 mixtures L[.250209484099,.959054781811]; no L<0; min w4 support23 vertex .159996678354 (below p2). Old Phase23 artifacts invalid for true P2; do not quote old L or invalid-subspace reason. No exact/rational/interval global P2 proof; d5+ absent; no Q<0 counterexample; no lift to nonproduct P3/P6; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase24/pod_s_spectral/w5_phase24_audit/submission.md
  - runs/phase24/pod_v_verify/c7-v-w4/submission.json
  - runs/phase24/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - old A1=M7−I=u1*Aind; T_old=u1*T_true; uniform oldL1.234902 vs true.959181065 diff.275721; p1² old.507012966 vs true.384305579 diff.122707; p2 old.263384916 vs true.161684456 diff.101700; corrected identity errors≤1.554e−15; sizes50 blocks25×25,16250 vars,2925 constraints,nnz391950; w5 pass=false no corrected SDP result; no Gram/PSD/eig/status/objective/gap
  - w1 corrected SDP actually solved18:38: CLARABEL infeasible value inf 145.6s; SCS infeasible value inf 25.3s; no Gram/PSD min_eig/residual/dual/Farkas; w2 fast solve running120 timeout no output
- **Proof gaps:**
  - Corrected true-P2 SOS SDP level1 numerical infeasible by both CLARABEL/SCS but no Gram/PSD/dual/Farkas certificate extracted ⇒ not exact/rigorous proof, not L<0/Q<0; no other SOS/interval/global P2 proof; d5+ absent; no lift nonproduct P3/P6; no Q<0 counterexample; no Theta(C7) bound

### P24-CORR-REGISTER — Phase-24 corrections register

- **Pod/source:** V (phase24 corrections register)  |  **Verdict class:** **OPEN**  |  **Raw verdict:** CORRECTED/OPEN (B1 POSITIVE WIDER MIN SAMPLED .1703205175864 NO B1<=0, P2 NOT B1 MIN; W3 CURRENT CORRECTED P2 .1810922014/198 SEGMENTS OBSERVATION ONLY; CORRECTED SOS IDENTITY ONLY, W1 CORRECTED TRUE-P2 SOS SDP SOLVED BOTH CLARABEL/SCS NUMERICALLY INFEASIBLE, NO GRAM/PSD/DUAL/FARKAS CERTIFICATE—NOT EXACT/L<0 PROOF; W2 SECOND SOLVE TIMEOUT; NO EXACT/GLOBAL P2 PROOF; NO COUNTEREXAMPLE; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-24 corrections: (a) B1 wider search: NO B1≤0/counterexample; B1 positive all wider P2 samples. New sampled min .1703205175864 at w2 LP_1 (gauss_1) support25 EC[.66397660,.84252001],target.3231828657,Λ.274412793879,B2.2391763521,RJ.2576833623;22 points below prior min .17877708,25 below p2 B1.1810922014. w4 800 random LP vertices min .171582641566 V125 support25 EC[.60098354,.89645656],target.33097726,B2.25655033,RJ.28751592;300 mixes min.248581728;rays p2→20 verts min.186241073;no negative. w2 1488 points (290 variable-support LP verts incl supports21,23,24,25;575 edge points;120 mixes;400 boundary rays;deformed dirs) no B1≤0; slopes at p2 all positive .81052–1.12381; SLSQP/Powell return p2 .181092–.2032 not LP_1. w1 1200 Phase23 verts min .1788669385,900 new verts min .1725107027,1500 mixes min .1826222781,18 SLSQP min .1725107027 (one success False minp−1.7e−16 tolerance feasible). p2 remains sampled min B2/R_J .2261146694/.2346965315 but NOT B1 min; B1 ordering differs. All finite/nonexhaustive; no proof. (b) w3 early transient p2 B1=.292036566 was wrong (duplicated EC=[.739722,.739722]); w3 current corrected output18:35:51/README18:36:08 true p2 EC=[.739722,.850667],B1=.18109220135165885,B2.2261146694122316,RJ.23469653145681166, explicit rational formula verified w2; 250 new LP min.180068997;198 random segments concave-like198/198 (mid−avg min.051969,median.177211) finite observation only, no concavity theorem; w5 report/README stale flag of .292036566 and old LPvertex83 min .17877708 superseded by w2 .1703205/w4 .1715826; root updated acknowledges. No concavity theorem/complete vertex enumeration/SOS/Handelman/Lasserre/interval B&B/dual/separation/certified positive lower bound. (c) Phase23 w2 target scaling bug diagnosed: A1_old=M7−I=u1*A_ind not0/1; T_old=u1*T_true,L_old=L_true+(1−u1)T_true; uniform oldL1.234902060 vs true.959181065 diff.275720995; p1² old.507012966 vs true.384305579 diff.122707387; p2 old.263384916 vs true.161684456 diff.101700459; w4 vertex old.308676071 vs true.159996678 diff.148679392. Face uniform VALID Wu=θ^-2=.0908519722822266 residual2.8e−17; root Phase23 'invalid subspace Wu=.224631' WRONG; bug target scaling only. Corrected w4/w2/w3/w1 A_raw adjacency counts,true target=ln1/u/m p^T(W∘Araw)p; identity errors[0,1.804e−16,1.235e−15,1.554e−15,3.053e−16]; corrected arrays saved w1 A_sos_trueP2.npz/Lcoeff_trueP2.npy,w2 A_sos_corrected.npz/Lcoeff_corrected.npy,w4 A_sos_corrected.npz/Lcoeff_corrected.npy; sizes50 blocks25×25,16250 vars,2925 constraints,A2925×16250 nnz391950,Lrange−59.691..65.949,Lconst.9591810653. **NO corrected SDP solver result/Gram matrices/PSD eigenvalues/status/objective/gap/dual**; w5 verify pass=false audit_complete=false pending corrected SDP solution; w4/w5/w2 explicitly no certificate. Old Phase23 w2 L not true P2 Q; do not quote old L or invalid-subspace reason; corrected SDP unsolved ⇒ no SOS/PSD certificate, only corrected polynomial identity/value data. (d) True P2 values corrected: uniform L.9591810653234492,Rfull1.4071988215699; p1² L.3843055793623377,Rfull.4099998068; p2 L.16168445631165107,Rfull.2609146756128117; w4 support23 vertex L.15999667835387377,Rfull.2264313990,Cfull.5709172725607634,target.3340795625; w3 300 LP vertices Lmin .159996678354,max .482186946468,supports23:14/24:47/25:239;300 mixtures L.250209484099–.959054781811; no L<0; min w4 vertex below p2 by.0016878 but positive; p2 still min sampled R_J/B2 only. (e) No exact/rational/interval global P2 proof; no concavity theorem; no Q<0/B1≤0/below-p2 counterexample; B1 fails H n3−.0378842298,H×H−.0757684596 so P2-only not global; no lift nonproduct P3/P6; n2 min alone not uniform all-n/window. (f) Root/status: Pod E root18:36:37 complete PHASE24_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root ABSENT at final poll (worker corrected arrays/validation/poly/w5 audit present; w5 verify pass=false audit incomplete pending SDP); Phase24 dirs Pod E/S/V only; no Pod L/A/T. Pod V submissions w2 6,w4 6,w5 5 present/integrated; w1/w3 submissions absent final build (results covered via messages/w2/w4/w5/Pod E root; w1/w3 have scratch/outputs? w1 exact verifying). No Pod V pycache. Pod S binary npy/npz flagged not ours. (g) Carried: Phase23 exact p2 Q(u1) verified; p2 best sampled R_J/B2 only no below-p2/negative; B1 positive all253 P2 rows min .17877708 superseded new .1703205; Q baseline vertex .159996678<p2 positive; n2 Handelman d3/d4 numeric only; Phase22 B2 valid≤RJ min H+.0470507426; K2 variance only R2 NOT RJ; wider RJ449 points no negative; R_J positive tested H min.0812512111,H×H.16250242; Rfull/R2/Rphi valid; cH stands corrected Phase20 mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only caveat; Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase24 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_s_spectral/w5_phase24_audit/submission.md
  - runs/phase24/pod_v_verify/c7-v-w2/submission.json
  - runs/phase24/pod_v_verify/c7-v-w4/submission.json
  - runs/phase24/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - B1 min .1703205175864 LP_1; w4 min .171582641566; no B1<=0; p2 EC[.739722,.850667],B1.1810922014 (w3 .292036566 wrong); old target T_old=u1*T_true; uniform oldL1.234902 vs true.959181; p2 old.263385 vs true.161684; corrected identity errors≤1.554e−15; arrays50 blocks etc; NO corrected SDP result/Gram/PSD/cert (w5 pass false); no proof
  - w1 corrected true-P2 SDP CLARABEL/SCS both infeasible value inf seconds145.6/25.3; no Gram/PSD/residual/dual/Farkas; w2 fast running timeout120 no output

### P24-W1-REPRO — w1 phase24 final: corrected true-P2 SOS SDP both CLARABEL/SCS numerically infeasible no certificate; w2 independent fast timed out; B1 positive wider new min .1703205175864; own B1 vertex audit; no proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (CORRECTED TRUE-P2 SOS SDP BOTH CLARABEL/SCS NUMERICALLY INFEASIBLE, NO GRAM/PSD/DUAL/FARKAS CERT; W2 FAST TIMED OUT; B1 POSITIVE WIDER NEW MIN.1703205175864; OWN B1 VERTEX .172510703 VERIFIED; NO GLOBAL PROOF/CERT/COUNTEREXAMPLE) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase24 final: 127 files; ALL_PHASE24_SELFTESTS_PASSED, PHASE24_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 b604b709408c14fbfb19da408f0332f4ff4b0ec8e6320fe8907ffa06107229b4 (123 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. Corrected n2 SOS/SDP: target scaling bug confirmed A1=M7−I=u1·Aind ⇒ T_old=u1·T_true ⇒ L_old=L_true+(1−u1)T_true,1−u1=.4450418679; own checks uniform old1.234902060−true.959181065=.275720995=(1−u1)*.619539452; p2 .263384916−.161684456=.101700460=(1−u1)*.228518858; p1² .507012966−.384305579=.122707387; w4 vertex .308676071−.159996678=.148679393. Face valid uniform p0=1/49 Wp0=θ^-2 1 residual2.78e−17;B=null(W) dim24; w3 validation matches. Corrected true-P2 SOS SDP w1: L=σ0+Σp_iσ_i,50 blocks25×25=16250 Gram vars,2925 constraints,A_nnz391950; L range[−59.6911,65.9487],L_const.9591810653,poly_direct_check_max9.3e−16; own artifact A[2925,16250],nnz391950 finite,L len2925,L0.95918106532345; w5 independent poly eval max1.77e−13. Corrected values uniform.959181065,p1².384305579,p2.161684456,w4 vertex.159996678. Solver statuses: CLARABEL status infeasible,value inf,145.6s; SCS status infeasible,value inf,25.3s; NO Gram/PSD/eigenvectors/dual/Farkas/objective/gap files (infeasible not optimal_inaccurate). w2 independent fast SCS eps1e−5/max30000 and eps1e−4/max3000 both killed after ~95s/>120s wall no status/value/Gram/eig/cert/Farkas (02_sdp_solver.json certificate false,Farkas null). w5 final pass:true,complete:true,discrepancies[] but did NOT rerun SDP and reports actual_certificate_exists false; calls w1 report plausible numerical infeasibility. Thus corrected level1 quadratic-module SOS ansatz numerically infeasible on true P2, but NO exact/rational/interval/dual certificate of Q<0/Q≥0,no proof; higher-degree/alternative SDP open. Old Phase23 wrong-target SDP not certificate. B1: own n2 evaluator p2 B1.181092201352,B2.226114669412,RJ.234696531457,EC[.73972228778,.85066665261],B1≤B2≤RJ. Own evaluation w1 saved SLSQP best vertex EC[.611208951470,.886390182928],target.329890162890,B1.172510702712,B2.254543537688,RJ.283024270885,Wp residual1.39e−16,minp0; matches w1 reported. Wider minima: w2 1488 points any_B1≤0 false,min.1703205175864 LP_1/gauss_1 support25 EC[.66397660,.84252001],target.323182865716,B2.239176352054,RJ.257683362332;25 below p2,22 below prior.17877708;slopes p2 .8105175–1.1238122. w4 800 vertices min.171582641566 V125 support25 EC[.600983538608,.896456558048],target.330977261778,B2.256550331982,RJ.287515917439;5 vertices B1≤p2;mixtures min.248581728,rays min.186241073,negative_B1 empty. w1 1200 Phase23 vertices min.178866939;900 new vertices/SLSQP .172510703 own-verified. p2 remains sampled min B2/RJ.226114669/.234696531; new B1 minima larger B2/RJ. w3 250 random vertices min.180068997;198/198 concave-like (mid>avg min excess.0519686,median.177211) 0 convex; w1 100 lines concave-like;p2→uniform increases. Numerical only no concavity proof/no vertex exhaustion/no SOS/interval cert; w5 PTC PASS; no global B1≥0 proof/no B1≤0 counterexample. H n3 B1−.037884219 outside P2; n2 positivity OPEN. Carried Phase23 vertex t65 Q.159996678<p2.161684456,Rfull.226431399<p2.260914676 while RJ.282407662,B2.257748344>p2; p2 not min Q/Rfull still sampled min R_J/B2. Phase21 Handelman numeric only; K2 only R2; cH stands corrected mixture; Bellman finite-DAG equivalence only; support bound refuted; m4 Q_H² product225 best/no≥226/alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; no new Theta bound. Receipts n2_sos_b1_phase24_audit.json,b1_best_vertex_audit.json,phase24_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase24/pod_v_verify/c7-v-w1/submission.json
  - runs/phase24/pod_v_verify/c7-v-w1/README.md
  - runs/phase24/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hashb604b709...123 files; CLARABEL infeasible inf145.6s/SCS infeasible inf25.3s; no Gram/PSD/dual/Farkas; w2 fast timeout no output; B1 p2.1810922014,w1 SLSQP best.172510702712;w2 min.1703205175864;w4 min.171582641566; no proof

### P24-B1-POSITIVE-WIDER-P2-NEW-MIN — No B1≤0 on P2 in wider search: new sampled minimum +.1703205175864 at w2 LP_1 (support25, EC [.66397660,.84252001], target .3231828657, B2 .2391763521, RJ .2576833623); w4 800 vertices min .171582642 V125 support25; w1 900 new vertices min .172510703,1500 mixtures .182622,100 lines .172511,18 SLSQP .172511; w3 250 new vertices min .180069; no negative/counterexample; finite/nonexhaustive; p2 remains sampled min B2/RJ .226114669/.234696531; B1 .181092201

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** No B1≤0 on P2 in wider search. w2 1488 P2 points: any_B1_le_0=false; 290 variable-support LP vertices (supports21,23,24,25),115 vertex pairs×5=575 edges,120 mixtures,400 boundary rays,deformed dirs; min B1 **.1703205175864156 at LP_1 support25** (EC [.66397660,.84252001], target .323182865665? .3231828657162, Lambda .2744127939, B2 .2391763521,RJ .2576833623); 22 points below prior min .17877708, 25 below p2 B1 .18109220; slopes at p2 all positive .81052–1.12381; SLSQP/Powell return p2 B1 .181092–.2032, not global min; counts>p2 etc. w4 800 distinct random LP vertices support histogram21:1,22:4,23:35,24:130,25:630; min vertex **.171582641566 at V125 support25** (EC [.60098354,.89645656], target .33097726,B2 .25655033,RJ .28751592); 300 mixtures min .248581728, rays p2→20 vertices min .186241073; 5 vertices B1≤p2; negative_B1=[]. w1: 900 new vertices min .172510702712 (index370,support25),1500 mixtures min .182622278,100 lines min .1725107 at endpoint,18 SLSQP starts min .1725107 (some success false/minp−1.67e−16 rounding; point feasible check w2/w4); phase23 1200 vertices min .178866939. w3 250 new vertices min .180068997 support22,mean .237160. MY receipt outputs/320_B1_minima_check.txt recomputes w4 .171582641566 from EC,target and w1 .172510702712; w2 stored EC rounded8digits recompute .1703205243 vs reported .1703205176 (7e−9 print rounding). All B1>0; no negative/counterexample; min new .1703205 positive but finite/nonexhaustive; p2 remains sampled min B2 .2261146694/RJ .2346965315. All B1≤B2≤RJ verified.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_e_entropy/members/c7-e-w2/outputs/01_p2_b1_search.json
  - runs/phase24/pod_e_entropy/members/c7-e-w4/outputs/B1_search.json
  - runs/phase24/pod_e_entropy/members/c7-e-w1/outputs/b1_p2_search.json
  - runs/phase24/pod_e_entropy/members/c7-e-w3/outputs/01_B1_structure.json
- **Laws checked:**
  - B1=Σ(1−E C_i)−target; exact sequential EC; LP vertices satisfy p≥0,sum1,W p=θ^-2 1; B1≤B2≤RJ hierarchy
  - All wider w1/w2/w3/w4/w5 samples B1>0; no B1≤0; new min .1703205176 >0; finite/nonexhaustive
  - p2 remains sampled min B2/RJ; B1 min differs from B2/RJ min; no global proof/counterexample
- **Exact checks / receipts:**
  - MY receipt320: w4 min .171582641566 at V125 support25 recomputed exact; w1 min .172510702712 recomputed; w2 reported .170320517586 vs EC rounded recompute .170320524284 (7e−9 print rounding)
  - w2 summary count1488 any_B1_le_0 false min .1703205176 LP_1 support25 counts below p2 25 below prior22 slopes .81052–1.12381; w4 nverts800 min .171582641566 negative[]; w1 min .1725107; w3 min .180069
  - p2 B1 .181092201/B2 .226114669/RJ .234696531; no negative; root min .1703205
- **Proof gaps:**
  - Finite/local wider search only; B1 min .1703205 positive but no global proof B1≥0 on P2; no certified counterexample; min at LP_1 not p2; no Θ.
- **Prior-art note:**
  - Phase24 w1-w5
- **Notes:**
  - New sampled B1 min .1703205 positive; no negative; finite.

### P24-B1-HIERARCHY-VALID-OBSERVATION — B1=Σ_i(1−E C_i)−target valid lower bound B1≤B2≤R_J≤R2≤Rφ; verified p2 .181092201,B2 .226114669,RJ .234696531,p1² .304804438/.389056883/.409999807,uniform n2 .654472666/1.060249386/1.407198822,p1 .152402219,S20 .163242; fails H n3 −.0378842298 and H×H −.0757684596; if B1≥0 proved on P2 then B2=B1+½Σz²>0⇒RJ>0; unproved; cannot global H argument; root md earlier H×H sign fixed? JSON/POD_REPORT correct

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** For z_i=1−E C_i∈[0,2/3], −ln(1−z)≥z≥? −ln(1−z)=z+z²/2+... ≥z; hence B1:=Σz_i−target≤B2:=B1+½Σz_i²≤R_J≤R2≤Rφ≤H−L valid. w5 independent B1 evaluator: p2 B1 .181092201351659/B2 .226114669412232/RJ .234696531456812; p1² .304804438292131/.389056883013009/.4099998068; uniform n2 .654472666060509/1.060249385581245/1.407198821569916; p1 .152402219146066; uniform n1 .327236333030251; S20 s=.6 .163241743509096/.189770421419617/.19338870941013; all B1≤B2≤RJ≤R2≤Rφ; B1 negative only H n3 −.0378842298,H×H −.0757684596 among tested (H/H×H not P2). If B1≥0 on P2 then B2=B1+½Σz²>0 since Σz≥target>0 ⇒RJ≥B2>0; B1≥0 on P2 unproved; even then only P2 product subset, not global H/all-n/window. Root updated md? earlier md item sign H×H missing minus in first version; updated root may fix; JSON/POD_REPORT correct −.075768.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase24_report.txt
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.json
- **Laws checked:**
  - −ln(1−z)≥z; B1≤B2≤RJ≤R2≤Rφ valid; B2=B1+½Σz²
  - B1 values p2/p1²/uniform/p1/S20; fails H/H×H not P2; B1≥0 on P2⇒B2>0⇒RJ>0
  - No proof B1≥0 on P2; P2-only not all-n/global H; no counterexample
- **Exact checks / receipts:**
  - w5 B1 p2 .181092201,p1² .304804438,uniform .654472666,p1 .152402219,S20 .163242; B1≤B2≤RJ all
  - H B1 −.0378842298,H×H −.0757684596; root JSON correct; root md check minus
  - w2/w4/w1/w3 min positive .1703205; B1 positive all sampled P2
- **Proof gaps:**
  - B1 lower bound valid; positivity on P2 sampled only; B1≥0 on P2 unproved; not global H/all-n; no Θ.
- **Prior-art note:**
  - Phase23; Phase24 w5
- **Notes:**
  - B1 valid; positive sampled P2; fails H/H×H.

### P24-W3-RATIONAL-FORMULA-CONCAVITY-CORRECTED — w3 explicit rational B1 formula: EC1=m^-2ΣP_ab w(a,y1)²r_b(y1)², EC2=m^-1ΣP_ab w(a,y1)[Σ_y2 w(b,y2)²P_{y1,y2}²]/r_b(y1), target=Ea ln1/u, Ea=m^-1ΣP P w w(adj+adj), m=θ^-2; current corrected output fixed p2 B1 .181092201/EC [.739722,.850667]; 198/198 random segments B1 concave-like (mid>avg, second diffs negative), min mid-avg .051969; targeted p2→uniform/p1² correct; earlier transient fixed-p2 EC-duplication bug B1 .292036566 now corrected; w5 report still flags stale bug; concavity no theorem; B1 rational mixed denominators, no SOS/Handelman/interval cert

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w3 derived explicit B1 rational formula on P2: w(a,y)=1_{a=y}+u1_{y=a±1}; P 7×7; m=θ^-2 constant on P2; r_b(y1)=Σ_{y2}P_{y1,y2}w(b,y2); EC1=m^-2Σ_{a,b,y1}P_{a,b}w(a,y1)²r_b(y1)²; EC2=m^-1Σ_{a,b,y1}P_{a,b}w(a,y1)[Σ_{y2}w(b,y2)²P_{y1,y2}²]/r_b(y1); Ea=m^-1Σ P_{a,b}P_{y1,y2}w(a,y1)w(b,y2)(adj(a,y1)+adj(b,y2)); target=Ea ln(1/u1); B1=2−EC1−EC2−target. Current w3 output/README corrected: fixed p2 B1 .181092201/B2 .226114669/RJ .234696531, EC [.7397222878,.8506666526], target .2285188583; p1² .304804438/.389056883/.409999807; uniform .654472666/1.060249386/1.407198822; formula verified ~1e−15. 250 new random LP vertices min .180068997 support22, mean .237160, no negative. 198 random vertex-vertex segments: B1(mid)−avg endpoints>0 in198/198, min .051969, median .177211; mean second diffs [−.092888,−.082313,−.093776] negative nonlinear; target convex-like; targeted p2→uniform/p1² endpoints correct current. **Earlier w3 transient output had fixed p2 EC duplicated [.739722,.739722], B1 .292036566 wrong; w3 current output/README fixed; w5 report at18:35:52 still flags earlier bug (stale), root updated acknowledges correction.** Concavity only 198-sample observation, no theorem; complete vertex enumeration missing; B1 rational mixed denominators r_b, clearing denominators high degree; no SOS/Handelman/Lasserre/interval B&B cert; no proof/counterexample.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase24/pod_e_entropy/members/c7-e-w3/outputs/01_B1_structure.json
  - runs/phase24/pod_e_entropy/members/c7-e-w3/scripts/01_B1_structure.py
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
- **Laws checked:**
  - Rational formula EC1 cubic/m², EC2 quartic/(m r), target quadratic/m; p2 EC [.739722,.850667], B1 .181092; formula verified
  - 198/198 segments concave-like/second diffs negative sampled; targeted p2 segments correct current; no concavity theorem/vertex enumeration
  - No SOS/Handelman/Lasserre/interval B&B; transient EC-duplication bug corrected; w5 report stale flag; no proof
- **Exact checks / receipts:**
  - MY receipt320 current w3 fixed p2 B1 .18109220135165885, EC [.7397222877822248,.8506666526062364], target .2285188583; segments n198 concave_like198,mid-avg min .051969; targeted first correct
  - w3 README current formula/values; old transient B1 .292036566 wrong; w5 report still flag; root updated acknowledges corrected
  - No concavity theorem; no SOS/Handelman/Lasserre/interval cert; no proof/counterexample
- **Proof gaps:**
  - Rational formula/current p2/concavity-like observations verified; concavity unproved; complete vertices missing; no SOS/interval/global proof; old transient bug corrected; w5 stale flag; no counterexample.
- **Prior-art note:**
  - Phase24 w3; w5 flag
- **Notes:**
  - Formula valid/current p2 correct; concavity-like only; no proof.

### P24-NO-GLOBAL-B1-PROOF-SOS-INTERVAL-COUNTEREXAMPLE — No exact global proof B1≥0 on all P2; no SOS/Handelman/Lasserre/interval B&B/dual separation/concavity theorem/complete vertex enumeration; B1 rational mixed denominators, clearing denominators high degree; vertex sampling nonexhaustive supports≤25; no certified B1<0 counterexample; even B1≥0 P2 only product subset not nonproduct P3/P6/all-n; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No exact/global proof B1≥0 on P2: no rational/SOS/Handelman/Lasserre certificate, no interval B&B, no dual/separation, no concavity/min-at-vertices theorem, no complete P2 vertex enumeration; sampled segments198 concave-like finite only, random LP vertices finite (w1 900+w2 290+w3 250+w4 800; supports≤25 observed); B1 rational with r_b(y1) denominators, mixed degrees high; no rigorous lower bound beyond sampled min .1703205>0. No certified counterexample B1<0; all sampled B1>0. Missing exact proof B1≥0 on all P2 via concavity+complete vertices or rational SOS/interval; or certified P2 counterexample B1<0 (none). Even B1≥0 P2 only product subset; active nonproduct P3/P6 H,p1⊗p2,p1³,p_outer not covered; not all-n/window. Conditional only: uniform R_J≥cn (or B2/B1)⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.json
  - runs/phase24/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase24/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - No global B1≥0 proof/SOS/Handelman/Lasserre/interval B&B/dual separation/concavity theorem/complete vertices
  - B1 rational mixed r_b denominators high; concavity-like198 finite only; no rigorous lower bound beyond sampled min .1703205
  - No certified B1<0; P2-only cannot cover nonproduct P3/P6/all-n; conditional only; no unconditional Θ
- **Exact checks / receipts:**
  - sampled min B1 .1703205176>0, no B1≤0; w1/w2/w3/w4 finite nonexpansive; B2/RJ p2 min .226114669/.234696531; B1 p2 .1810922
  - no SOS/Handelman/Lasserre/interval B&B/dual/concavity theorem/complete vertices; B1 rational denominator r_b; no proof/counterexample
  - conditional β≈.02258; K1 gap .000491897; no unconditional Θ; corridor unchanged
- **Proof gaps:**
  - No global B1≥0 proof/SOS/interval/concavity/complete vertices; no counterexample; P2-only not all-n/nonproduct; conditional only; no Θ.
- **Prior-art note:**
  - Phase24 w1-w5
- **Notes:**
  - Only sampled positivity; no certificate/counterexample; conditional.

### P24-ROOT-DOCS-AUDIT-AND-W5-STALE-FLAG — Root Pod E phase24 updated honest: new sampled B1 min .1703205 at w2 LP_1 positive, w4 .171582642,w1 .172510703,w3 .180068997; no B1≤0; B2/RJ p2 still min; w3 corrected fixed p2 .181092201/EC [.739722,.850667] and 198/198 concavity-like; no concavity theorem/SOS/interval/global proof; no counterexample; w5 PASS but report still flags earlier w3 bug and old vertex83 min .178777; root acknowledges corrected; residual w5 stale report/README, w3 README old min .1787778 superseded by w2 .1703205; no proof overclaim

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE24_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON updated honest: no B1≤0 on wider P2; new sampled min .1703205175864 at w2 LP_1 support25 (EC [.66397660,.84252001],target .3231828657,B2 .2391763521,RJ .2576833623),22 points below prior min .17877708,25 below p2; w4 800 vertices min .171582642 V125 support25,300 mixtures .248581728,rays .186241073,negative_B1[]; w1 900 new vertices .172510703,1500 mixtures .182622,100 lines .1725107,18 SLSQP .1725107; w3 250 new vertices .180068997 support22; B1≤B2≤RJ verified; p2 remains sampled min B2 .226114669/RJ .234696531 with B1 .181092201; B1 fails H −.037884,H×H −.075768; if B1≥0 P2⇒B2>0⇒RJ>0 unproved; w3 explicit rational formula current corrected p2=.181092201/EC [.739722,.850667],198/198 segments concave-like no theorem; earlier transient w3 bug B1 .292036566/EC duplicated corrected in current output; w5 report at18:35:52 still flags earlier bug and old vertex83 min .178777, root later updated acknowledges w3 corrected and notes w5 old min superseded by w2/w4; w4 explicit rational formulas/no SOS/interval/dual/concavity theorem/complete vertices; no exact/global proof/no counterexample; conditional only; no unconditional Θ; corridor unchanged. Residual doc: w5 report/README stale w3 flag + old vertex83 ranking; w3 README 'known sample min lead .17877708' superseded by new .1703205; w5 PTC PASS otherwise; w2 EC string rounded8digits recompute .170320524 vs reported .170320518 rounding; no proof overclaim; no other entropy claims.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_e_entropy/POD_REPORT.md
  - runs/phase24/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase24_report.txt
  - runs/phase24/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase24/pod_e_entropy/members/c7-e-w2/outputs/01_p2_b1_search.json
- **Laws checked:**
  - Root updated values/minima/no negative/no global proof/no counterexample match w1/w2/w3/w4/w5 and receipt320
  - w3 corrected output now p2 .181092201; w5 report stale flag old .292036566; root acknowledges corrected; w5 old vertex83 min superseded by .1703205
  - B2/RJ p2 remains min; B1 min different; no concavity theorem/SOS/interval/global proof; conditional only; no Θ
- **Exact checks / receipts:**
  - receipt320: w2 .170320517586, w4 .171582641566 V125, w1 .172510702712; w3 current p2 .181092201 EC[.739722,.850667],segments198 concave-like; all positive
  - w5 report still flag w3 WRONG/.292036 and old LPvertex83 .178777; root updated acknowledges corrected; w5 PASS otherwise; no negative
  - root no B1≤0/global proof/counterexample; conditional; no unconditional Θ; corridor unchanged
- **Proof gaps:**
  - Root corrected honest; w5 stale w3 flag/old min; w3 README old min; no global B1 proof/SOS/interval/concavity/counterexample; conditional only; no Θ.
- **Prior-art note:**
  - Pod E phase24 roots/w1-w5
- **Notes:**
  - Root honest updated; w5 stale flag; no proof/counterexample.

### P24-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_J/B1/B2/R2/Rφ/R_full/Rrep≥cn/true entropy gap/weak TRMI; no certified counterexample or exact global P2/SOS/interval certificate; B1 positive sampled P2 only/min .1703205 but fails H/H×H; B2 valid mean-only; K2 only R2; H global tested min R_J .08125121; cH stands; prior phase23/22/21/20/19/18/16/15/14/CE/Fourier/alpha/K1 unchanged; alpha(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase24; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/B1/B2/R2/Rφ/R_full/Rrep uniform positivity, Λ lower bound all unproved; no certified-global counterexample; B1≥0 P2 unproved even if true covers only P2 product subset not nonproduct P3/P6; no exact P2/SOS/interval/concavity global certificate; no certified B1<0/R_J<0. Prior: phase23 exact p2 Q(u1) R_J .23469653145681188/B2 .22611466941223177/R2 .311468746, membership/KKT vertex support21; no below-p2/negative in finite P2 samples; B1 positive sampled; no global P2 proof/SOS/interval/counterexample; n2 min not uniform. Phase22 B2=Σ[z+z²/2]−target valid mean-only≤R_J positive min H .04705074; variance K2=T2^mom valid R2 only NOT R_J (>RJ13/19); no negative/below-H; H min R_J .0812512111. Phase21 full586 degree≤3 orbit-sum Handelman evaluation LP numerically infeasible Farkas raw/rounded, not exact/no SOS/Q<0/no degree4. Phase20 finite-DAG Bellman equivalence valid; c_cap=.01914983 retracted double-p_y; corrected mixture R_full .403201620267,R_rep .502365052926>cH; cH=.027083737 stands; H/H×H tightest per-coordinate; phase19 V=1 false; phase18 R_full valid/R_J valid≤R2 positive tested min H .08125121 no negative; phase17 R_J valid/R_full corrected; phase16 E Z identity false p2 actual .6174995 vs candidate .6129735 actual Rrep positive tested; phase15 support-size bound REFUTED global H×H EL2.1969648>HYX1.4881434; phase14 Rφ/R2 valid positive tested; phase11 CE binary refuted; phase12 Fourier-width refuted/Gibbs upper; phase13 finite m4 alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional only; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_e_entropy/LEDGER.md
  - runs/phase24/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R_J/B1/B2/R2/Rφ/Rfull/Rrep proof; B1 positive sampled P2 only; no global P2/SOS/interval/concavity cert; no counterexample; no Θ
  - prior corrections/finite alpha unchanged; alpha(C7⁴)=108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - B1 new min .1703205176>0; p2 .181092201; B2/RJ p2 min .226114669/.234696531; H R_J .08125121; K1 gap .000491897; alpha authority108..112 Lean114
  - no global proof/cert/counterexample; conditional only; no unconditional Θ; root honest finite/exact-local
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/entropy lower bounds unproved; no global B1≥0/P2 proof/SOS/interval/counterexample; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–23; Phase24
- **Notes:**
  - No solution; B1 positive sampled P2 only; new min .1703205; no proof.

### P24-C1 — Corrected P2 true target scaling; old w2 bug; corrected L/A arrays.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION/ARRAYS VERIFIED  |  **Auditor:** c7-v-w3
- **Claim:** Corrected P2 true target scaling; old w2 bug; corrected L/A arrays.

### P24-S1 — Corrected P2 SOS/SDP primal certificate/PSD Gram/objective/dual gap.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NUMERICAL INFEASIBILITY OF ANSATZ / NO CERTIFICATE  |  **Auditor:** c7-v-w3
- **Claim:** Corrected P2 SOS/SDP primal certificate/PSD Gram/objective/dual gap.

### P24-Q1 — Q positivity/counterexample; B1/R_J if present.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID KNOWN POSITIVE / NO PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Q positivity/counterexample; B1/R_J if present.

### P24-T1 — Pod S root and complete Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod S root and complete Theta(C7).

### E24-01 — B1 positive on wider P2 samples; new sampled minimum .1703205175864 at LP_1 (gauss_1) support25 below prior .17877708; no B1≤0/counterexample. w2 1488 P2 points (290 variable-support LP vertices,115 vertex pairs×5=575 edge points,120 random convex mixtures,400 boundary rays,deformed dirs); min LP_1 EC[.66397660,.84252001],target .3231828657,B2=.2391763521,R_J=.2576833623; 22 points below prior min,counts_below_p2=25; slopes at p2 .81052–1.12381; SLSQP/Powell on convex hull return p2 B1 .181092–.2032 (not sampled LP_1 .1703205). w4 800 distinct random LP vertices support hist21:1,22:4,23:35,24:130,25:630; min V125 support25 B1=.171582641566,EC[.60098354,.89645656],target .33097726,B2 .25655033,RJ .28751592; 5 vertices B1≤p2; 300 mixtures min B1 .248581728; rays p2→20 vertices t=.01/.05/.1/.25 min .186241073; no negative. w3 corrected evaluator 250 random vertices min B1 .180068997 support22; p2 B1 .181092201; mean .237160; 198/198 concave-like. B1≤B2≤RJ verified all tested; p2 remains sampled min B2/RJ .2261146694/.2346965315; B1 minimization differs (p2 not B1 min). All finite/nonexhaustive; no proof/no negative.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID WIDER FINITE B1 SEARCH NEGATIVE: NEW SAMPLED MIN .1703205175864 LP_1 SUPPORT25; W4 .171582642 V125; NO B1≤0; 1488 POINTS; P2 STILL MIN B2/RJ; UNPROVED GLOBAL  |  **Auditor:** c7-v-w4
- **Claim:** B1 positive on wider P2 samples; new sampled minimum .1703205175864 at LP_1 (gauss_1) support25 below prior .17877708; no B1≤0/counterexample. w2 1488 P2 points (290 variable-support LP vertices,115 vertex pairs×5=575 edge points,120 random convex mixtures,400 boundary rays,deformed dirs); min LP_1 EC[.66397660,.84252001],target .3231828657,B2=.2391763521,R_J=.2576833623; 22 points below prior min,counts_below_p2=25; slopes at p2 .81052–1.12381; SLSQP/Powell on convex hull return p2 B1 .181092–.2032 (not sampled LP_1 .1703205). w4 800 distinct random LP vertices support hist21:1,22:4,23:35,24:130,25:630; min V125 support25 B1=.171582641566,EC[.60098354,.89645656],target .33097726,B2 .25655033,RJ .28751592; 5 vertices B1≤p2; 300 mixtures min B1 .248581728; rays p2→20 vertices t=.01/.05/.1/.25 min .186241073; no negative. w3 corrected evaluator 250 random vertices min B1 .180068997 support22; p2 B1 .181092201; mean .237160; 198/198 concave-like. B1≤B2≤RJ verified all tested; p2 remains sampled min B2/RJ .2261146694/.2346965315; B1 minimization differs (p2 not B1 min). All finite/nonexhaustive; no proof/no negative.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md §0
  - runs/phase24/pod_e_entropy/members/c7-e-w2/outputs/01_p2_b1_search.json
  - runs/phase24/pod_e_entropy/members/c7-e-w4/outputs/B1_search.json
  - runs/phase24/pod_e_entropy/members/c7-e-w3/outputs/01_run.log
- **Laws checked:**
  - B1=Σz−target valid≤B2≤RJ; wider finite search; new min .1703205>0
  - no B1≤0/counterexample; B1 min differs B2/RJ min p2; no global proof
- **Exact checks / receipts:**
  - Read w2 1488 summary,w4 800 B1_search,w3 corrected run log/root; min B1 .1703205175864 LP_1; w4 .171582641566; no negative; B1≤B2≤RJ; p2 B1 .181092. Valid finite negative.
- **Proof gaps:**
  - No global B1≥0/B2/RJ proof on P2; finite nonexhaustive vertex set; no SOS/interval/concavity theorem; no counterexample.
- **Prior-art note:**
  - Phase23 B1 observation; phase24 Pod E w1-w5.

### E24-02 — Analytic/concavity/SOS status: B1 rational in p/u1 (EC_i rational,m=θ^-2,target E[a]ln1/u linear in rational Λ=E[a]/2); w3 explicit formula w(a,y)=1_{a=y}+u1_{y=a±1}; EC1=m^-2Σ_{a,b,y1}P_ab w(a,y1)^2(Σ_{y2}P_{y1,y2}w(b,y2))²; EC2 analogous; Ea=m^-1ΣP_abP_{y1,y2}w(a,y1)w(b,y2)(adj(a,y1)+adj(b,y2)); B1=2−EC1−EC2−Ea ln1/u. w3 198/198 tested segments concave-like (midpoint>endpoint average), convex-like0; min mid-avg .0519686,median .177211; targeted p2→uniform t=.01 B1 .19052087; p2→p1² t=.01 .188593?; rays increase. No concavity theorem; vertex enumeration incomplete; no low-degree SOS/tangent cert; no rational/algebraic certificate/SOS/Handelman/Lasserre/interval B&B/dual/separation; p2 exact global B1/B2/RJ min NOT proved. B1 fails n3 H −.037884 and H×H −.075768, not P2; P2-only proof not global H argument. w4 no rigorous lower bound/cert. Valid empirical obstruction/missing lemma.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID ANALYTIC/EMPIRICAL OBSTRUCTION: B1 RATIONAL, 198/198 CONCAVE-LIKE UNPROVED; NO SOS/INTERVAL/DUAL/CERTIFICATE; NO GLOBAL P2 PROOF/NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Analytic/concavity/SOS status: B1 rational in p/u1 (EC_i rational,m=θ^-2,target E[a]ln1/u linear in rational Λ=E[a]/2); w3 explicit formula w(a,y)=1_{a=y}+u1_{y=a±1}; EC1=m^-2Σ_{a,b,y1}P_ab w(a,y1)^2(Σ_{y2}P_{y1,y2}w(b,y2))²; EC2 analogous; Ea=m^-1ΣP_abP_{y1,y2}w(a,y1)w(b,y2)(adj(a,y1)+adj(b,y2)); B1=2−EC1−EC2−Ea ln1/u. w3 198/198 tested segments concave-like (midpoint>endpoint average), convex-like0; min mid-avg .0519686,median .177211; targeted p2→uniform t=.01 B1 .19052087; p2→p1² t=.01 .188593?; rays increase. No concavity theorem; vertex enumeration incomplete; no low-degree SOS/tangent cert; no rational/algebraic certificate/SOS/Handelman/Lasserre/interval B&B/dual/separation; p2 exact global B1/B2/RJ min NOT proved. B1 fails n3 H −.037884 and H×H −.075768, not P2; P2-only proof not global H argument. w4 no rigorous lower bound/cert. Valid empirical obstruction/missing lemma.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md §0.2,§1
  - runs/phase24/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase24/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - B1 rational formulas; observed 198/198 concave-like only; no theorem
  - no SOS/Handelman/Lasserre/interval/dual; vertices incomplete; p2 global min unproved
- **Exact checks / receipts:**
  - Read root §1,w3 README/log,w4 README; 198/198 concave-like minmid .0519686; no certificate; no proof. Valid empirical/conditional negative.
- **Proof gaps:**
  - No concavity/min-at-vertices theorem; incomplete vertex enumeration; no SOS/Handelman/interval B&B/dual; B1≥0 P2 unproved; no counterexample.
- **Prior-art note:**
  - Phase23 B1 concavity-like; phase24 Pod E w3/w4.

### S24-01 — Phase23 n2 SDP target-scaling correction verified: old A1=M7−I=u1*adjacency_indicator (weighted adjacency, not 0/1); on W-support old target=u1*true target, missing factor 1/u1=1.8019377358. Thus old L=1−lnC0−Cfull/C0−oldtarget = true L+(1−u1)true target; old reported L not true P2 Q and not a certificate; must not quote. Values: uniform true Cfull .131764601021489,target .6195394524387414,Rfull1.4071988215699,Ltrue .9591810653234492,old1.234902060482354,diff .2757209951589048; p1² true .5037270113,.2757209952,.4099998068,.3843055794 old .5070129661 diff .1227073867; p2 true .6129735246,.2285188583,.2609146756,.1616844563 old .2633849158 diff .1017004595; w4 support23 vertex true .5709172726,.3340795625,.2264313990,.1599966784 old .3086760709 diff .1486793925. w4 corrected polynomial built, identity errors [0,1.8e−16,1.24e−15,1.55e−15,3.05e−16]; corrected Cfull/T/Rfull/L match w3 validation and w2 corrected values to ≤1e−12; w5 early audit root_cause same; uniform old Lcoeff[0]=1.234902 is old not corrected. Valid correction; old artifacts invalid; corrected arrays now consistent.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID TARGET-SCALING CORRECTION: OLD SDP TARGET MISSED1/U1 (OLD=U1*TRUE), OLD L=TRUE L+(1−U1)TTRUE; OLD ARTIFACT VALUES INVALID/NOT CERTIFICATE; CORRECTED POLYNOMIAL IDENTITY VERIFIED ~1E−15; CORRECTED VALUES MATCH  |  **Auditor:** c7-v-w4
- **Claim:** Phase23 n2 SDP target-scaling correction verified: old A1=M7−I=u1*adjacency_indicator (weighted adjacency, not 0/1); on W-support old target=u1*true target, missing factor 1/u1=1.8019377358. Thus old L=1−lnC0−Cfull/C0−oldtarget = true L+(1−u1)true target; old reported L not true P2 Q and not a certificate; must not quote. Values: uniform true Cfull .131764601021489,target .6195394524387414,Rfull1.4071988215699,Ltrue .9591810653234492,old1.234902060482354,diff .2757209951589048; p1² true .5037270113,.2757209952,.4099998068,.3843055794 old .5070129661 diff .1227073867; p2 true .6129735246,.2285188583,.2609146756,.1616844563 old .2633849158 diff .1017004595; w4 support23 vertex true .5709172726,.3340795625,.2264313990,.1599966784 old .3086760709 diff .1486793925. w4 corrected polynomial built, identity errors [0,1.8e−16,1.24e−15,1.55e−15,3.05e−16]; corrected Cfull/T/Rfull/L match w3 validation and w2 corrected values to ≤1e−12; w5 early audit root_cause same; uniform old Lcoeff[0]=1.234902 is old not corrected. Valid correction; old artifacts invalid; corrected arrays now consistent.
- **Evidence files:**
  - runs/phase24/pod_s_spectral/w4_cert_theory/outputs/01_corrected_P2_poly.json
  - runs/phase24/pod_s_spectral/w3_corrected_validation/outputs/01_true_p2_validation.json
  - runs/phase24/pod_s_spectral/w2_independent_sos/outputs/01_corrected_values.json
- **Laws checked:**
  - A1 old=M7−I=u1 Aind; old target=u1 true; old L=true L+(1−u1)Ttrue
  - old Phase23 L values invalid as true P2; corrected polynomial identity errors ~1e−15; corrected values match
- **Exact checks / receipts:**
  - Read w4 corrected json,w3 validation,w2 corrected values,w5 verify; exact value diffs above; corrected poly identity errors≤1.55e−15; corrected values match to1e−12. Valid correction.
- **Proof gaps:**
  - Correction only; corrected SDP not solved; no SDP certificate/PSD Gram/dual gap; no global P2 proof.
- **Prior-art note:**
  - Phase23 SDP scaling error; phase24 Pod S w1-w5.

### S24-02 — Corrected n2 SOS SDP still NOT solved/no certificate: corrected arrays exist w1 A_sos_trueP2.npz,Lcoeff_trueP2.npy; w2 A_sos_corrected.npz,Lcoeff_corrected.npy, corrected values; w4 corrected polynomial/identity; sizes blocks50,block_size25,gram_variables16250,poly_constraints2925,A shape2925×16250,A_nnz391950,L_coeff range−59.6910656..65.948726,L_const corrected .95918106532345; poly_validation_maxdiff1.554e−15; corrected values uniform .9591810653234492,p1² .38430557936233767,n2min .16168445631165107,Rfull match true. NO corrected SDP solver solution/Gram/PSD/eigenvalues/status/objective/gap/dual present; w5 audit pass=false,audit_complete=false,reason no Phase24 w1/w2 SDP solution/Gram/status output exists, early audit pending outputs; discrepancies ['No corrected SDP solution output from w1/w2','w2 only old Phase23 wrong-face artifacts']; w5 checks core corrected P2 values pass but sdp_certificate_audit impossible. Therefore no SOS/SDP certificate, no rigorous lower bound from SDP, no dual gap; corrected assembly only.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID HONEST NULL/UNSOLVED CORRECTED N2 SOS SDP: CORRECTED ARRAYS/POLYNOMIAL IDENTITY VERIFIED, BUT NOT SOLVED; NO STATUS/GRAM/PSD/EIGENVALUE/GAP/DUAL; W5 AUDIT PENDING PASS FALSE; NO SOS CERTIFICATE/RIGOROUS LOWER BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Corrected n2 SOS SDP still NOT solved/no certificate: corrected arrays exist w1 A_sos_trueP2.npz,Lcoeff_trueP2.npy; w2 A_sos_corrected.npz,Lcoeff_corrected.npy, corrected values; w4 corrected polynomial/identity; sizes blocks50,block_size25,gram_variables16250,poly_constraints2925,A shape2925×16250,A_nnz391950,L_coeff range−59.6910656..65.948726,L_const corrected .95918106532345; poly_validation_maxdiff1.554e−15; corrected values uniform .9591810653234492,p1² .38430557936233767,n2min .16168445631165107,Rfull match true. NO corrected SDP solver solution/Gram/PSD/eigenvalues/status/objective/gap/dual present; w5 audit pass=false,audit_complete=false,reason no Phase24 w1/w2 SDP solution/Gram/status output exists, early audit pending outputs; discrepancies ['No corrected SDP solution output from w1/w2','w2 only old Phase23 wrong-face artifacts']; w5 checks core corrected P2 values pass but sdp_certificate_audit impossible. Therefore no SOS/SDP certificate, no rigorous lower bound from SDP, no dual gap; corrected assembly only.
- **Evidence files:**
  - runs/phase24/pod_s_spectral/w1_corrected_sdp/outputs/A_sos_trueP2.npz
  - runs/phase24/pod_s_spectral/w2_independent_sos/outputs/01_corrected_values.json
  - runs/phase24/pod_s_spectral/w4_cert_theory/outputs/01_corrected_P2_poly.json
  - runs/phase24/pod_s_spectral/w5_phase24_audit/outputs/verify_phase24_audit.json
- **Laws checked:**
  - corrected A,L arrays and identity only; NO solver status/Gram/PSD/objective/gap/dual
  - w5 pass false pending SDP solution; no certificate
- **Exact checks / receipts:**
  - Read w1/w2/w4 outputs,w5 verify; sizes2925×16250,16250 gram vars50 blocks25; L_const .9591810653; no solver output; w5 pass false. Corrected SDP unsolved; no cert.
- **Proof gaps:**
  - No solved corrected SDP/PSD Gram/dual gap; no SOS certificate; no Q<0; no global P2 proof.
- **Prior-art note:**
  - Phase23 old SDP; phase24 Pod S w1/w2/w4/w5.

### S24-03 — Docs/roots coverage: Pod E PHASE24_RESULTS.md present honest: B1 positive wider samples new min .1703205175864 (w2 LP_1) below prior .17877708; w4 .171582641566; no B1≤0; no exact proof/SOS/interval cert; w3 corrected evaluator p2 B1 .181092 (initial wrong EC both .739722 was corrected; final log/root correct); B1≤B2≤RJ; w5 PTC PASS but report old vertex83 min superseded by w2/w4 new minima. Pod S PHASE24_RESULTS root absent at cutoff18:37:09; workers w1-w4 corrected arrays/validation/w4 poly present; w5 verify pass=false audit_complete=false early pending SDP solution; w4 corrected target scaling; no corrected SDP solution/grams; no actual certificate. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; w3 stale bug corrected; Pod S root pending; w5 pending/incomplete accurately flagged.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST (NEW B1 MIN .1703205; W3 CORRECTED; W5 OLD MIN SUPERSEDED); POD S ROOT ABSENT CUTOFF; W5 PASS FALSE PENDING SDP SOLUTION; CORRECTED ARRAYS/POLY PRESENT BUT NO SOLVER CERT; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Docs/roots coverage: Pod E PHASE24_RESULTS.md present honest: B1 positive wider samples new min .1703205175864 (w2 LP_1) below prior .17877708; w4 .171582641566; no B1≤0; no exact proof/SOS/interval cert; w3 corrected evaluator p2 B1 .181092 (initial wrong EC both .739722 was corrected; final log/root correct); B1≤B2≤RJ; w5 PTC PASS but report old vertex83 min superseded by w2/w4 new minima. Pod S PHASE24_RESULTS root absent at cutoff18:37:09; workers w1-w4 corrected arrays/validation/w4 poly present; w5 verify pass=false audit_complete=false early pending SDP solution; w4 corrected target scaling; no corrected SDP solution/grams; no actual certificate. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; w3 stale bug corrected; Pod S root pending; w5 pending/incomplete accurately flagged.
- **Evidence files:**
  - runs/phase24/pod_e_entropy/PHASE24_RESULTS.md
  - runs/phase24/pod_s_spectral/w5_phase24_audit/README.md
- **Laws checked:**
  - Pod E root honest including w3 correction and w5 old min superseded; Pod S root absent; w5 pass false pending SDP solution
  - no other pods; no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,w3 final log,w5 verify; corrected values match; w5 pass false pending; no certificate; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - No global B1/B2/RJ P2 proof; no solved SDP/SOS cert; corrected SDP missing solver status/Gram; no Q<0; no Q_H²/Theta.
- **Prior-art note:**
  - Phase24 Pod E/S.

### ALL24-01 — FINAL ANSWER phase24: NO complete proof of Theta(C7) exists in audited phase24 material. Pod E B1 wider search: no B1≤0; new sampled min .1703205175864 at w2 LP_1 support25 (EC[.66397660,.84252001],target .3231828657,B2 .2391763521,RJ .2576833623); w2 1488 points (290 variable-support LP vertices,575 edge points,120 mixtures,400 rays); w4 800 vertices min .171582642 V125; w3 corrected 250 vertices min .180068997 support22; p2 B1 .181092201; 22 points below prior min .178777; slopes p2 .81052–1.12381; SLSQP/Powell return p2 not LP_1; p2 remains sampled min B2/RJ .2261146694/.2346965315; B1 min differs. w3 198/198 segments concave-like unproved; B1 rational formula exact; no concavity theorem,vertices incomplete,no SOS/Handelman/Lasserre/interval B&B/dual/separation; no global P2 proof/no counterexample. Pod S Phase23 SDP target-scaling correction verified: old A1=u1*adj, old target=u1*true, old L=true L+(1−u1)Ttrue; uniform true .9591810653 vs old1.2349020605 diff .2757209952; p2 true .1616844563 vs .2633849158 diff .1017004595; old values invalid/not certificate. Corrected polynomial identity errors≤1.55e−15; corrected values/arrays w1/w2/w4 match; corrected SDP sizes2925×16250,16250 gram vars,50 blocks25,nnz391950,L_const .9591810653, but STILL NOT SOLVED: no corrected solver status/objective/Gram/PSD eigenvalues/gap/dual; w5 pass=false audit_complete=false pending SDP solution; no SOS/SDP certificate/rigorous lower bound. Pod E root present honest,w5 PTC PASS old min superseded,w3 corrected; Pod S root absent cutoff18:37:09; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); B1 POSITIVE WIDER P2 MIN .1703205 NO COUNTEREXAMPLE/NO GLOBAL PROOF; CONCAVITY 198/198 UNPROVED; OLD SDP SCALING INVALID CORRECTED; CORRECTED SDP UNSOLVED NO CERT; W5 PASS FALSE PENDING; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase24: NO complete proof of Theta(C7) exists in audited phase24 material. Pod E B1 wider search: no B1≤0; new sampled min .1703205175864 at w2 LP_1 support25 (EC[.66397660,.84252001],target .3231828657,B2 .2391763521,RJ .2576833623); w2 1488 points (290 variable-support LP vertices,575 edge points,120 mixtures,400 rays); w4 800 vertices min .171582642 V125; w3 corrected 250 vertices min .180068997 support22; p2 B1 .181092201; 22 points below prior min .178777; slopes p2 .81052–1.12381; SLSQP/Powell return p2 not LP_1; p2 remains sampled min B2/RJ .2261146694/.2346965315; B1 min differs. w3 198/198 segments concave-like unproved; B1 rational formula exact; no concavity theorem,vertices incomplete,no SOS/Handelman/Lasserre/interval B&B/dual/separation; no global P2 proof/no counterexample. Pod S Phase23 SDP target-scaling correction verified: old A1=u1*adj, old target=u1*true, old L=true L+(1−u1)Ttrue; uniform true .9591810653 vs old1.2349020605 diff .2757209952; p2 true .1616844563 vs .2633849158 diff .1017004595; old values invalid/not certificate. Corrected polynomial identity errors≤1.55e−15; corrected values/arrays w1/w2/w4 match; corrected SDP sizes2925×16250,16250 gram vars,50 blocks25,nnz391950,L_const .9591810653, but STILL NOT SOLVED: no corrected solver status/objective/Gram/PSD eigenvalues/gap/dual; w5 pass=false audit_complete=false pending SDP solution; no SOS/SDP certificate/rigorous lower bound. Pod E root present honest,w5 PTC PASS old min superseded,w3 corrected; Pod S root absent cutoff18:37:09; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase24/pod_v_verify/c7-v-w4/submission.md
  - runs/phase24/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - B1 wider finite min .1703205>0 no negative; concavity empirical/no proof; exact p2 B1 fixed
  - Phase23 old SDP target scaling correction; corrected SDP unsolved no certificate; w5 pass false; no Q_H²/108/Theta
- **Exact checks / receipts:**
  - Read Pod E/S roots/workers; w2/w4/w3 min B1 .1703205; w3 corrected p2 .181092; w4 target scaling identity and values; corrected SDP no solver output w5 pass false; no negative/no certificate/no proof. Corridor unchanged.
- **Proof gaps:**
  - No global B1≥0/B2/RJ P2 proof; concavity/vertex theorem/interval/SOS open; corrected SDP unsolved no Gram/dual; no Q<0; no Q_H²/Theta.
- **Prior-art note:**
  - Phase23 N2; phase24 Pod E/S.

### P24-B1-SEARCH — B1≥0 on P2 via wider optimization/vertex search; new minima/counterexample claims.

- **Pod/source:** Pod E w1/w2/w4/w5, Pod S w5, Pod V + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/NEGATIVE: B1 POSITIVE WIDER P2 SAMPLES; NEW SAMPLED MIN .1703205175864 (LP_1) BELOW PRIOR; NO B1≤0/COUNTEREXAMPLE; P2 STILL MIN B2/RJ; NO GLOBAL PROOF  |  **Auditor:** c7-v-w5
- **Claim:** B1≥0 on P2 via wider optimization/vertex search; new minima/counterexample claims.
- **Laws checked:**
  - minima
  - ordering
  - verdict
- **Exact checks / receipts:**
  - B1 min .1703205175864 LP_1 support25; w4 .171582642; w1 .172510703; no B1≤0
  - p2 min B2/RJ; B1 minimizer above p2 B2/RJ; finite nonexhaustive
  - B1 fails H/HxH; P2-only proof not global
- **Proof gaps:**
  - finite nonexhaustive; no concavity/vertex enumeration/SOS/interval; B1 minimizer differs; P2 only
- **Prior-art note:**
  - moment/Taylor B1/B2 standard; internal Phase24
- **Notes:**
  - B1 min .1703205175864 LP_1 support25; w4 .171582642; w1 .172510703; no B1≤0
  - p2 min B2/RJ; B1 minimizer above p2 B2/RJ; finite nonexhaustive
  - B1 fails H/HxH; P2-only proof not global

### P24-B1-STRUCTURE — B1 concavity/structural proof steps and w3 fixed-p2 values.

- **Pod/source:** Pod E w3/w5, Pod S w5, my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION/INVALID PROOF STEP: W3 FIXED-P2 EC DUPLICATION BUG INVALIDATES ITS ASYMMETRIC/CONCAVITY EVIDENCE; B1 PROOF REMAINS OPEN; INDEPENDENT SEARCHES B1>0 ONLY  |  **Auditor:** c7-v-w5
- **Claim:** B1 concavity/structural proof steps and w3 fixed-p2 values.
- **Laws checked:**
  - bug
  - status
  - verdict
- **Exact checks / receipts:**
  - w3 p2 B1 .292036566 duplicated EC wrong; true .1810922014; p2–uniform segment wrong; 198/198 concavity-like not accepted
  - no concavity/vertex enum/SOS/interval/dual; only numerical B1 positive; no proof/counterexample
- **Proof gaps:**
  - no proof; w3 invalid; vertex enumeration incomplete; no certified lower bound
- **Prior-art note:**
  - concavity/KKT/SOS standard; internal Phase24
- **Notes:**
  - w3 p2 B1 .292036566 duplicated EC wrong; true .1810922014; p2–uniform segment wrong; 198/198 concavity-like not accepted
  - no concavity/vertex enum/SOS/interval/dual; only numerical B1 positive; no proof/counterexample

### P24-CORRECTED-SOS — Corrected n2 SOS polynomial/face/target and any SDP certificate/gap claims.

- **Pod/source:** Pod S w1/w2/w3/w4/w5, Pod E root, my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION/NUMERIC IDENTITY: PHASE23 W2 TARGET SCALING BUG FULLY DIAGNOSED/REPRODUCED; FACE WAS VALID; CORRECTED P2 POLYNOMIAL/VALUES VERIFIED; NO CORRECTED SDP RESULT OR SOS CERTIFICATE; GLOBAL Q PROOF OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Corrected n2 SOS polynomial/face/target and any SDP certificate/gap claims.
- **Laws checked:**
  - diagnosis
  - corrected
  - certificate
- **Exact checks / receipts:**
  - old w2 weighted adjacency missing1/u1: T_old=.554958*T_true,L_old=L_true+.445042*Ttrue; old uniform1.234902 vs true.959181,p2.263385 vs.161684; face uniform valid Wu=M1
  - corrected polynomial identity errors≤1.55e−15; true values match w2/w3/w4;300 true LP verts L .159996678-.482186946,300 mixes positive; no L<0
  - corrected matrices only; no solver result/Gram/PSD eig/objective/gap; w5 pending -> no SOS certificate
- **Proof gaps:**
  - corrected SDP not solved/no PSD/dual/gap; only floating identity; no exact/rational/interval cert; no P2 global proof; d5+ absent
- **Prior-art note:**
  - Handelman/SOS/Farkas standard; internal Phase23/24
- **Notes:**
  - old w2 weighted adjacency missing1/u1: T_old=.554958*T_true,L_old=L_true+.445042*Ttrue; old uniform1.234902 vs true.959181,p2.263385 vs.161684; face uniform valid Wu=M1
  - corrected polynomial identity errors≤1.55e−15; true values match w2/w3/w4;300 true LP verts L .159996678-.482186946,300 mixes positive; no L<0
  - corrected matrices only; no solver result/Gram/PSD eig/objective/gap; w5 pending -> no SOS certificate

### P24-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; B2 valid/K2 only R2; c_H stands/c_cap retracted; Q baseline w4 vertex; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; B2 valid/K2 only R2; c_H stands/c_cap retracted; Q baseline w4 vertex; no Pod T

### P24-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; old SOS scaling bug invalid, corrected no solve; w3 p2 duplication bug; binary npy/npz; roots E present S absent
  - B1 new min .1703205 but positive; p2 min B2/RJ; no certificate/global proof; no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; old SOS scaling bug invalid, corrected no solve; w3 p2 duplication bug; binary npy/npz; roots E present S absent
  - B1 new min .1703205 but positive; p2 min B2/RJ; no certificate/global proof; no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (18 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_corrected_sdp/README.md`, `pod_s_spectral/w1_corrected_sdp/outputs/summary.json`, `pod_s_spectral/w1_corrected_sdp/submission.md`, `pod_s_spectral/w2_independent_sos/README.md`, `pod_s_spectral/w2_independent_sos/submission.md`, `pod_s_spectral/w3_corrected_validation/README.md`, `pod_s_spectral/w3_corrected_validation/submission.md`, `pod_s_spectral/w4_cert_theory/README.md`, `pod_s_spectral/w4_cert_theory/submission.md`, `pod_s_spectral/w5_phase24_audit/README.md`, `pod_s_spectral/w5_phase24_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE24_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase23.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase23.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase24_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase24_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase24_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


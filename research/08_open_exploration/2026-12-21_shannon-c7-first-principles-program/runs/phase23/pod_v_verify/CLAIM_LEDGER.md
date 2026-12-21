# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:33:06+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **31**. Canonical verdict classes: `CONDITIONAL`=4, `OPEN`=2, `OTHER`=1, `OVERCLAIM`=1, `PRIOR_ART`=2, `PROVED_FRAGMENT`=2, `VALID_FRAGMENT`=19.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P23-CAL-01 — Phase-23 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase23 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase23/pod_v_verify/lead/outputs/pod_v_harness_p23.json
  - runs/phase23/pod_v_verify/lead/outputs/check_pod_l_constants_p23.json
  - runs/phase23/pod_v_verify/lead/outputs/check_msquad47_p23.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P23-STATE — Phase-23 starting state: NO complete proof; R_J positive all wider tests, new valid mean-Taylor B2<=R_J positive tested min H+.0470507426; B1 linear fails H-.037884/H×H-.075768; variance K2 valid only R2 NOT R_J (exceeds R_J at many rows); no negative/below-H; no uniform proof; Q_C0* no Q<0/below-H, H sampled min, all8 structured P6 hyperplane patterns positive p_outer L.002224811; Phase21 full586 Handelman LP numerically infeasible Farkas raw/rounded but float error margins comparable=>numerical obstruction only not exact/not Q<0/not Q≥0 proof; Bellman finite-DAG equivalence only; c_H stands corrected mixture; no theta-tightness/Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-22 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-23 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-22 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Valid bounds: R_J=Σ−ln(E C_i)−target≤R2=ΣE[−lnC_i]−target≤R_phi≤H−L; R_J≥B1=Σz_i−target and R_J≥B2=Σ(z_i+z_i²/2)−target with z_i=1−E C_i∈[0,2/3] (mean-Taylor; B2 positive all tested min H+.0470507426,H×H.094101485,Hdef.113497399,p2.226114669,p*.249404615,uniform n3 1.590374,p1^6 1.167171); B1 fails H−.037884229785/H×H−.075768459570. K2=B2+½ΣVar(C_i)≤R2 valid only, NOT≤R_J: K2>R_J p1.22021687>.20499990,p2.26564849>.23469653,p1³.66065062>.61499971,S62.25064383>.21074461,p*.30160893>.25273391,p1⊗p2.48586537>.43969643,S20.22788256>.19338871; counts w1 12/16,w5 9/15,w4 9/15,w2 9/14; K2≤R_J only Var0; not counterexample to R_J. R_J wider search Pod E w2 449 points any_RJ≤0 False/below_H False/min H .0812512111; n2 min .19217031 s=.6; nonproduct n6 λ.8 R_J.51496632/λ.5.74813596; Pod E w1 current n1 p1.2049999034,n2 p2.2346965315(17 starts),n3 H; transient n2 +.09461820 overwritten/DO NOT CITE; products positive H×H.16250242 etc. H sampled min R_J .0812512111; no negative/below-H; no uniform proof (pointwise B2 fails p>p*≈.75187; deterministic rows z0; H levels2,3 target.150012 each negative; KKT/potential missing). Q_C0*: no Q<0/R_full≤0/below-H; H min .002224737470 at C0*.404881748688 (or H/p_outer tie.002224761133 at w3.404881769889); H×H.150591726,uniform3.856718409,p1.01335021476,p2.16168448322,p1³.607570697,p1⊗p2.463269207;134 P3 LP vertices minH;100 mixtures minH;60 rays min.002429727;780 products lowest L.039891621; structured P6 8 allowed hyperplane patterns positive Z12.6035613368 p_outer(0,2,2,2)L.002224811 ties/nearH next(0,1,2,3)L.017458537; all Cfull>0,Rfull>2.1; SLSQP giant negatives infeasible status4/8 pmin negative filtered not counterexamples; near-H pmin−1.12e−13 tolerance not counterexample. Phase21 Handelman: full586 degree≤3 orbit-sum sampled LP numerically infeasible; raw Farkas q.y−.001307884884,min A^Ty−8.67e−19; rounded y/1000 q.y−.0012239837042946622,min A^Ty+1.1843951790732696e−9,max|y|1; rank137; but epsq~1.13e−5,epsA~1.09e−11,||y||1~108 comparable to strict margins⇒no rigorous sign preservation/exact rational/interval/algebraic certificate; numerical obstruction only NOT Q<0 counterexample/NOT Q≥0 proof; restricted41 off-simplex & lead300 status4 invalid; no SOS/PSD/Gram/degree4+/other multipliers. Phase15 support bound REFUTED global H×H; Phase16 E[Z] identity false p2; corrected Phase20 mixture R_full.403201620267,R_rep.502365052926,per-n.067200270>c_H; old.11489899/.01914983 retracted; cH stands H tightest; Bellman finite-DAG harmonic equivalence only no strict V/ρ proof; roots≤1 at cH H/H×H saturation. m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase22 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid(five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-23 focus: audit Phase23 n2 exact polynomial/SOS and R_J/B2 claims; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase22/pod_v_verify/PHASE22_VERIFICATION.md
  - PHASE22_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase22 open obligations carried; Phase23 n2 exact polynomial/SOS and R_J/B2 claims untested

### P23-RESULT-P2RJB2 — Phase 23 R_J/B2 on n2 P2: exact p2 in Q(u1) (support21,W^⊗2p2=θ^-2 1,R_J .23469653145681188,B2 .22611466941223177,R2 .311468746,B1 .1810922014); p2 remains best sampled R_J/B2; no below-p2/negative counterexample; B1 positive all253 sampled P2 rows min .17877708 but fails H/H×H; B1≥0 on P2 would imply B2>0⇒RJ>0 unproved; finite/local search/concavity199/199 observation no theorem; no global P2 proof; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID EXACT P2 IN Q(U1) + FINITE/LOCAL NEGATIVE SEARCH (NO BELOW-P2/NEGATIVE R_J/B2; P2 BEST SAMPLED; W1 BELOW_P2 TOLERANCE MISLABEL +3.3E−15 ABOVE EXACT) + B1 POSITIVE ALL253 SAMPLED P2 ROWS MIN .17877708 BUT FAILS H/H×H AND UNPROVED ; NO GLOBAL P2 PROOF; NO COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-23 n2 P2 R_J/B2 audit (w1,w2,w3,w4,w5; Pod E root18:30:44): P2=ker(W^{⊗2})∩Δ, 49 variables, rank W^{⊗2}=25, affine dim24, symmetry G2=F7²⋊(C2²⋊S2) order392. EXACT p2 in Q(u1), u³−2u²−u+1=0, θ=7/(1+2u): support21, weights nonnegative sum1, exact W^{⊗2}p2=θ^-2 1 all49 states; EC0=(-77739/49)+(174760/49)u+(-62372/49)u²=.7397222877822244; EC1=(2799/7)+(-6276/7)u+320u²=.8506666526062364; target=.22851885825988036; **R_J=.23469653145681188; B2=.22611466941223177; R2=.311468746; B1=.1810922014**; z[.2602777122,.1493333474],Var[.04214363,.03692401],Cov−.0117576,E[a]=.3880682115,m=.0908519723. Known P2 values verified: p1² R_J.4099998068,B2.3890568830,R2.52792605; uniform n2 R_J1.4071988216,B2=1.0602493856 (=2*.5301246928),R2 same; p1 R_J.2049999034,B2.194528442; S20 s=.6 R_J.1933887094,B2.1897704214. B2=Σ(z_i+z_i²/2)−target≤R_J valid (z=1−EC; Phase22 K2 variance only R2 carried). NO P2 point below p2 or negative R_J/B2 found; p2 remains best sampled R_J/B2. w1 1200 unique random-objective LP vertices HiGHS: support histogram21:2,22:2,23:52,24:167,25:977; min p2-orbit vertex R_J.23469653145681518,B2.2261146694122348; numerical is +3.3e−15 ABOVE exact p2 .23469653145681188 ⇒ w1 below_p2_RJ lists same p2 orbit floating-tolerance mislabel, NOT true below; next distinct vertex support24 R_J.271052725,B2.252138412; no strictly lower/negative. w4 150 random-objective LP vertices p2 LPvertex108 min;100 mixtures min R_J.55902738/B2.50471093; rays t=.01/.05/.1 min R_J.24425550/B2.23492789>p2. w3 100 random LP min R_J.278395976/B2.253438450;199 random LP-vertex segments+targeted p2↔uniform/p1² midpoint>endpoint average199/199 concave-like (NO proof); targeted p2→uniform t.01 R_J.24867076/B2.23907283,p2→p1² t.01 .24587718/.23647355>p2. w2 340 points any_RJ≤0 False,any_B2≤0 False,below_p2 False,min both p2;150 random LP vertices minRJ.27683538/B2.25710358;120 mixtures>p2;70 deformed p2→q directions all positive slopes at p2 R_J1.10379–1.55735,B2 1.02054–1.43369; SLSQP RJ.2346965494/B2.2261146720,Powell p2. All positive; finite/nonexhaustive; no negative/below-p2. B1 OBSERVATION: B1=Σz_i−target valid ≤B2≤R_J≤R2≤Rφ; w2 receipt300/w4 3 bases+150 vertices+100 mixtures=253 rows ALL B1>0 (root '250 samples' excludes 3 bases), min vertex LPvertex83 B1.17877708122454705,B2.2522695921,RJ.2738926159; min mix .35418079413572956/.5091818748/.5686871275; bases p2 .18109220135165854,p1².3048044382921321,uniform.6544726660605021; S20 .163242. B1 fails H n3 −.0378842298 and H×H −.0757684596 (root markdown missing minus on H×H; JSON correct). If B1≥0 proved on P2 then B2=B1+½Σz²>0⇒R_J≥B2>0; possibly simpler target but unproved and cannot be global H argument (fails H/H×H). NO global proof of R_J≥R_J(p2)/B2≥B2(p2)/B1≥0 on continuous P2: EC rational/log-rational/target quadratic-over-m; no concavity theorem, complete vertex enumeration (1200/150/100 random-objective finite), min-at-vertices proof, SOS/Handelman/Lasserre/tangent polynomial/interval B&B/exact global certificate; n2 min alone not uniform all-n/window. Conditional only uniform R_J≥cn (or B2/B1)⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; unproved; no unconditional Θ; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_v_verify/c7-v-w1/submission.json
  - runs/phase23/pod_v_verify/c7-v-w2/submission.json
  - runs/phase23/pod_v_verify/c7-v-w4/submission.json
  - runs/phase23/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - p2 exact support21 Wp=θ^-2 all49; RJ.23469653145681188,B2.22611466941223177,R2.311468746,B1.1810922014; p1².4099998068/.3890568830; uniform2 1.4071988216/1.0602493856; w1 1200 verts min p2 orbit +3.3e−15 above exact not below; w4 150 verts/100 mixes/rays>p2; w3 100 verts/199 concave-like; w2 340 pts/min p2/slopes positive; B1 all253 rows>0 min .17877708,p2 .1810922, fails H−.037884/H×H−.075768; no proof
- **Proof gaps:**
  - No global proof R_J≥R_J(p2) or B2≥B2(p2) or B1≥0 on all continuous P2; no concavity theorem/complete vertex enumeration/min-at-vertices; no SOS/Handelman/Lasserre/tangent polynomial/interval B&B/exact global certificate; no below-p2/negative counterexample; n2 local min alone not uniform all-n/window; conditional only; no Theta(C7) bound

### P23-RESULT-P2CERTQ — Phase 23 n2 P2 Q/certificate audit: p2 NOT min sampled tangent Q/R_full; w4 support23 LP vertex Q=.159996678354 (C0w4)/.159996699828 (C0w3) < p2 .161684456312/.161684483225 by .0016878 but positive; R_full=.226431399003>0,R_J=.282407661995,B2=.257748343816 above p2; baseline corrected; w3 300 vertices missed. n2 Handelman d3 85 cols rank12/d4 893 cols rank81 numerically infeasible; d4 rational-rounded y/1000 b.y−.000182585974<0,minAᵀy+1.25660713e−8>0 on stored floating A,b; d3 A,b absent; no exact rational/interval certificate; w2 quadratic-module SOS SDP assembled not solved/no status/objective/Gram/PSD and polynomial uses wrong target scaling (W2u=θ^-2 valid; Aadj=M−I=u1*A0 missing1/u1); NO certificate; no Q<0/Rfull≤0 counterexample; no global proof; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID P2 Q BASELINE CORRECTION (P2 NOT SAMPLED Q/RFULL MIN; W4 SUPPORT23 VERTEX Q.159996678354<R P2 .161684456312 BUT POSITIVE; RFULL.226431399>0; R_J/B2 OF VERTEX ABOVE P2) + N2 HANDELMAN D3/D4 NUMERICAL SAMPLED INFEASIBLE ONLY (D4 ROUNDED FARKAS ON STORED FLOATS; NO EXACT INTERVAL; D3 MATRICES ABSENT) + W2 SOS SDP ASSEMBLED BUT UNSOLVED/NO CERTIFICATE AND WRONG TARGET SCALING (SUBSPACE ACTUALLY VALID) ; NO GLOBAL PROOF/COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-23 P2 polynomial/SOS/Q audit (w1,w3,w4,w5; Pod S root18:31:54 updated; Pod E n2 R_J/B2 separate). P2 geometry: N49,rank W^{⊗2}=25,affine dim24,symmetry order392; orbit counts deg0..3 [1,1,10,73]=85 (raw deg2 1225,deg3 20825 match C(50,2),C(51,3)); d4 adds808 orbits (raw270725) cumulative893. Q baseline correction: p2 is NOT min sampled tangent Q/R_full on P2. w4 random-objective LP vertex (support23, deterministic seed20261221; saved w4_min_vertex_p.npy; w5/w1 independently reproduce sum1,minp0,Wp residual1.25e−16): C_full=.5709172725608,target=.3340795624992,R_full=.2264313990033>0; Q_C0*=.159996678354 (C0w4 .404881748688)/.159996699828 (C0w3 .404881769889), BELOW p2 Q .1616844563117 (w4)/.1616844832245 (w3) by .0016878 but POSITIVE; p2 still D above R_J=.282407661995,B2=.257748343816 > p2 R_J.2346965315/B2.2261146694. Baseline min corrected to w4 vertex; w3 300 random LP vertices Qmin .181451642 missed it; w2 w3 mixtures .19556; SLSQP feasible starts local ≥.184678; lead 'baseline min probably p2' FALSE corrected. Known P2 Q: p2 .16168448,p1² .384305592,uniform .959181033; w4 p2 first-order feasible tangent-cone LP min∇Q·d=+1.697155891>0, Hessian at boundary support21 unrestricted kerA dim24 all negative min−59.906,max−5.940 nonconvex boundary; local only p2; lower vertex shows local evidence doesn't rule lower nonconvex vertices. No Q<0/R_full≤0/negative-mass valid candidate. n2 HANDELMAN: w1 d3 orbit[1,1,10,73]=85 cols, M_train300,M_test120,rank12,sv24.6845/3.09e−18; HiGHS infeasible status2; reported Farkas min b.y=−.1651191082893<0,min Aᵀy≈−3.6429e−17≈0,||y||2=17.1534,max uniform slack t=−.2008264; d4 adds808=893 cols,M_train300,M_test120,rank81,sv24.6845/4.77e−19; HiGHS infeasible status2; reported raw Farkas min b.y=−.00137177524748<0,min Aᵀy≈−1.084e−18,||y||2=15.9201,max slack t=−.0128443783. d4 `n2_d4_data.npz` saved A(420,893),b(420) float64; rational-rounded y/1000 gives b.y=−.0001825859740414<0 and min Aᵀy=+1.256607125928e−8>0 on stored FLOATING A,b (w1 JSON farkas_rational); d3 A,b matrices NOT saved (only y), so d3 Farkas signs cannot be independently recomputed; w3/w5 early snapshot said no matrices, d4 updated. **Numerical sampled infeasibility only**: A,b floats; rational y tests stored floats, NOT exact rational/interval/algebraic certificate; no rigor margin analysis; no feasible c vector; M_test120 unused for certificate; if trusted, numerical obstruction to degree≤3/4 orbit-sum Handelman on sampled P2; NOT global proof, NOT Q<0 counterexample; d5+ not attempted. w2 quadratic-module SOS SDP: ansatz L(z)=σ0+Σ p_i(z)σ_i, 50 PSD blocks25×25,16250 Gram vars,2925 constraints, A_sos.npz shape2925×16250 nnz391950; Lcoeff 2925 range−59.691..65.949; NO solver result JSON/status/objective/gap/min_eig/Gram PSD matrices; CLARABEL/SCS still running at wrap, stopped; certificate False. **ROOT CORRECTION (own independent check): Pod S root says w2 affine parametrization invalid because u=uniform with B=null_space(W2) yields W2p=θ²/49=.22463; FALSE.** Direct computation: W=np.kron(M7,M7)=M7^{⊗2}; uniform u=1/49 satisfies W u=rowsum/49=4.4517466/49=.09085197228222656 = θ^{-2} exactly; u is interior valid P2 and p=u+Bz with B=null_space(W) lies P2. Actual w2 bug: Aadj=M7−I=u1*A0, so WA=W*Aadj=u1*W*A0 and Tcoef=LN/m gives T_wrong=u1*T_true (target missing factor1/u1): uniform Twd=.343818457 vs true .61956...? script direct T=.343818, true target = μLN with μ=E[a]=p^T W A0 p/m=.5838687/u1=1.0521, T_true .61956; L_w2=1−lnC0−C/C0−T_wrong = true L + (T_true−T_wrong)≈true L+.27574; w2 uniform L1.234902060 vs true .959181; p1² .507012966 vs true .384305592; p2 n2 .263384916 vs true .161684456. Thus w2 SDP polynomial is for WRONG target (not wrong affine subspace); w2 reported L values/numeric samples not true P2 Q; no certificate/dual/result anyway; do not use w2 L or claim its subspace invalid. w4 geometry/lift theory only no lift code; P2 proof cannot lift nonproduct P3/P6 (H,p1⊗p2,p1³,p_outer nonproducts; P2 margins much larger; active P3 H margin .00222476 untouched). No exact/rational/SOS/PSD/Handelman/interval global proof; no Q<0 counterexample; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase23/pod_s_spectral/PHASE23_RESULTS.md
  - runs/phase23/pod_v_verify/c7-v-w1/submission.json
  - runs/phase23/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w4 vertex Q .1599966783539 (C0w4) < p2 .1616844563117 positive; Cfull.57091727256,target.3340795624992,Rfull.2264313990033>0; vertex RJ.282407661995,B2.257748343816>p2; geometry rank25/dim24/order392/orbits[1,1,10,73] d4+808=893; d4 rounded y/1000 b.y−.00018258597404,minAᵀy+1.2566071259e−8 on stored float A,b; d3 A,b absent; w2 A_sos unsolved/no PSD Gram/cert False; W2uniform=θ^-2 exactly .090851972282 not θ²/49 .22463; w2 target wrong by1/u1 T .343818 vs true .6196 L shift .27574; direct w2 uniform L1.234902 vs true .959181
- **Proof gaps:**
  - No exact/rational/interval/SOS/PSD/Handelman global certificate for Q on P2; d3/d4 Handelman only numerical sampled infeasible (d3 matrices absent; d4 rounded y on stored floats no rigorous interval); w2 SOS SDP unsolved/no result and wrong target; no d5+; no lift to nonproduct P3/P6; no Q<0 counterexample; no global proof; no Theta(C7) bound

### P23-W1-REPRO — w1 phase23 final: exact p2 Q(u1) values; n2 Handelman d3/d4 numeric infeasible only; w4 support23 vertex below p2 Q but positive; R_J/B2 vertex above p2; p2 sampled min R_J/B2 only; no SOS/PSD/global cert; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (EXACT P2 VALUES; N2 HANDELMAN D3/D4 SAMPLED NUMERICAL INFEASIBLE ONLY; W4 SUPPORT23 VERTEX BELOW P2 Q BUT POSITIVE; VERTEX RJ/B2 ABOVE P2; P2 MIN SAMPLED RJ/B2 ONLY; NO EXACT/SOS/GLOBAL CERT; NO COUNTEREXAMPLE) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase23 final: 126 files; ALL_PHASE23_SELFTESTS_PASSED, PHASE23_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 89f44cdb7671926e6a0d8c2e6cd5a8efd4a9cd68975901a4ee7b6fa547038ebf (122 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. n2 exact polynomial/SOS claims: NO exact certificate; sampled degree≤3 Handelman LP numerically infeasible only; no Q<0 counterexample. Own audit n2_sos_rj_phase23_audit.json. P2 geometry N49,rank W2=25,affine dim24,symmetry group392; orbit counts deg0..3 [1,1,10,73]=85; raw deg2 1225,deg3 20825 match C(50,2),C(51,3). Known p2/p1²/uniform membership Wp residual≤3.9e−16. w1 n2 Handelman d3 85 cols,Mtrain300,Mtest120,rank12,sv24.6845/3.09e−18; HiGHS infeasible status2; Farkas min bᵀy−.1651191083<0,min Aᵀy−3.64e−17 numeric0,||y||2 17.1534,max uniform t−.200826; no feasible c; d4 adds808=893 cols,rank81,sv24.6845/4.77e−19,LP infeasible status2; raw Farkas b.y−.00137177524748,min Aᵀy−1.084e−18,||y||2 15.9201,max t−.0128444; d4 rounded y/1000 b.y−.000182585974<0,min Aᵀy+1.25660713e−8>0 on stored float A,b (n2_d4_data.npz A420×893,b420); d3 A,b not saved; numerical sampled infeasibility ONLY no exact rational/interval/PSD/Gram/SOS matrix/no SDP objective/gap/global dual cannot certify Q≥0/Q<0 globally; d5 not attempted. NEW independent finding: p2 NOT min tangent Q_C0* or R_full on P2; own reproduction w4 seed20261221 p2_best_vertex.npy valid P2 vertex t65 support23,minp0,max|Wp−m1|1.25e−16: Cfull.57091727256,T.33407956250,Rfull.226431399003>0,Q_C0*.159996678354<p2 .161684456312; sequential n2 evaluator reproduces p2 EC[.73972228778,.85066665261],target.22851885826,RJ.234696531457,B2.226114669412; vertex t65 EC[.63011779241,.85672463949],target.33407956250,RJ.282407661995,B2.257748343816 both above p2; lower Q comes from lower Rfull not RJ/B2; both positive no Q<0/Rfull≤0. w3 300 LP vertices minQ.1814516 missed t65;300 mixtures.1955626; SLSQP feasible starts≥.184678; FD Hessian at p2 dim24 all negative(min−59.906,max−5.940) nonconvex boundary. w5 pass true discrepancy records w4 vertex below p2 baseline corrected. R_J/B2 on P2 positive all tested; p2 min sampled; no global/exact proof/no below-p2/negative counterexample. Own p2 RJ.234696531457,B2.226114669412; p1².4099998068/.3890568830; uniform RJ1.4071988216/B2 1.0602493856. B2=Σ(z+z²/2)−target≤RJ valid; K2 variance only R2 carried. Pod E w2 340 points anyRJ≤0 false,anyB2≤0 false,below_p2 both false,min both p2, slopes at p2 positive minRJ1.103787,B2 1.020535; Pod E w4 150 LP vertices min both p2;100 mixtures min.559027/.504711>p2;rays>p2; no interval/SOS cert; no global proof RJ≥RJ(p2) or B2≥B2(p2) continuous P2; n2 positivity OPEN. Tangent Q below p2 not RJ/B2 counterexample. Carried m4 Q_H² product225 best/no≥226/α∈[225,299] open; α(Q_H²)=21 oldQ3; m4 phase13 alpha valid; B&B LB0; rational lower valid weak; no new Theta bound. Receipts n2_sos_rj_phase23_audit.json,p2_vertex_repro_audit.json,p2_vertex_entropy_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase23/pod_v_verify/c7-v-w1/submission.json
  - runs/phase23/pod_v_verify/c7-v-w1/README.md
  - runs/phase23/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash89f44cdb...122 files; exact p2 RJ.23469653145681188,B2.22611466941223177; d4 Farkas rounded on stored float A,b; d3 matrices absent; w4 vertex Q.159996678354<p2.161684456312 but positive,Rfull.226431399>0,RJ.282407662>p2; no Q<0; no proof

### P23-CORR-REGISTER — Phase-23 corrections register

- **Pod/source:** V (phase23 corrections register)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** CORRECTED/OPEN (P2 EXACT Q(U1) & BEST SAMPLED RJ/B2 ONLY; W1 BELOW_P2 TOLERANCE MISLABEL; Q BASELINE CORRECTED TO W4 SUPPORT23 VERTEX .159996678<P2 .161684 BUT POSITIVE, RJ/B2 ABOVE P2; ROOT W2 SOS INVALID-SUBSPACE REASON WRONG—ACTUAL TARGET SCALING BUG + NO SOLVE/CERT; N2 HANDELMAN D3/D4 NUMERIC SAMPLED INFEASIBLE ONLY; NO EXACT/SOS/INTERVAL/GLOBAL CERT; NO BELOW-P2/NEGATIVE/Q<0 COUNTEREXAMPLE; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-23 corrections: (a) n2 P2 exact p2 in Q(u1) verified: support21,W^{⊗2}p2=θ^-2 1 all49,EC0=(-77739/49)+(174760/49)u+(-62372/49)u²=.7397222877822244,EC1=(2799/7)+(-6276/7)u+320u²=.8506666526062364,target.22851885825988036,RJ.23469653145681188,B2.22611466941223177,R2.311468746,R1/B1.1810922014; p1² RJ.4099998068/B2.3890568830; uniform2 RJ1.4071988216/B2 1.0602493856; p2 best sampled RJ/B2 only. w1 below_p2_RJ field lists p2-orbit numerical .23469653145681518 which is +3.3e−15 ABOVE exact .23469653145681188—floating tolerance mislabel NOT below; next distinct vertex .271052725. (b) Q BASELINE CORRECTION: p2 is NOT minimum tangent Q/R_full on P2. w4 random-objective LP vertex support23 seed20261221 (saved w4_min_vertex_p.npy, reproduced w5/w1) gives Cfull.5709172725608,target.3340795624992,Rfull.2264313990033>0,Q_C0*.159996678354(C0w4)/.159996699828(C0w3)<p2 .1616844563117/.1616844832245 by.0016878 but POSITIVE; its RJ.282407661995/B2.257748343816 ABOVE p2. p2 remains min sampled RJ/B2. w3 300 vertices missed low vertex; w2 SLSQP local; p2 first-order tangent LP min+1.697155891>0, Hessian at boundary support21 all24 eigen negative(min−59.90636,max−5.94039) nonconvex boundary—local only. Baseline Q corrected to vertex .159996678. (c) ROOT POD S w2 SOS 'invalid affine parametrization W2p=θ²/49=.22463' reason is WRONG: W=M7^{⊗2}; uniform u=1/49 gives W u=rowsum/49=4.451746642/49=.09085197228222656=θ^-2 exactly; uniform is valid interior P2,p=u+Bz with B=null_space(W) valid. ACTUAL w2 bug: Aadj=M7−I=u1*A0 so WA=W*Aadj=u1*W*A0; Tcoef=LN/m gives target T_wrong=u1*T_true (missing factor1/u1). Uniform Twd.343818457 vs Ttrue .61956; w2 L=1−lnC0−C/C0−Twrong=true L+(Ttrue−Twrong)≈true L+.27574: uniform L_w2 1.234902060 vs true .959181065; p1² .507012966 vs true .384305592; p2 n2 .263384916 vs true .161684456. Thus w2 SOS polynomial is for WRONG target (not wrong affine subspace); w2 L/numeric samples not true P2 Q; no solver result/status/objective/gap/eig/Gram PSD matrices/certificate anyway (CLARABEL/SCS still running at wrap stopped, JSON certificate False); do not use w2 L or repeat invalid-subspace reason. (d) n2 Handelman d3/d4: d3 85 cols rank12 LP infeasible,Farkas b.y−.1651191083,min Aᵀy−3.64e−17,max slack−.200826; A,b NOT saved d3. d4 893 cols rank81 LP infeasible,raw Farkas b.y−.001371775247,min Aᵀy−1.08e−18,max slack−.0128444; d4 n2_d4_data.npz saved A420×893,b420; rational-rounded y/1000 b.y−.0001825859740414<0,min Aᵀy+1.256607125928e−8>0 on stored FLOATING A,b (no rigorous interval/exact rational error analysis; rational y tests floats only); d5 not attempted; no feasible c/PSD Gram/SOS/global dual; numerical sampled obstruction only NOT exact/global Q≥0 proof/NOT Q<0 counterexample. (e) B1 OBSERVATION root count: w2 receipt300/w4 3 bases+150 LP vertices+100 mixtures=253 rows all B1>0 (root '250' excludes3 bases); min vertex LPvertex83 B1.1787770812,B2.2522695921,RJ.2738926159; min mix.3541807941/.5091818748/.5686871275; p2 .1810922014,p1².3048044383,uniform.6544726661,S20.163242. B1≤B2≤RJ valid; fails H n3−.0378842298,H×H−.0757684596 (root markdown H×H sign missing; JSON correct); if B1≥0 on P2⇒B2>0⇒RJ>0; unproved and cannot global H. (f) Concavity-like199/199 segments midpoint>avg only, no theorem; targeted rays p2→uniform/p1² above p2; no complete vertex enumeration (1200/150/100 random-objective finite); no min-at-vertices proof; no exact global P2 proof/cert; no below-p2/negative counterexample; n2 min alone not uniform all-n/window. (g) Root/status: Pod E root18:30:44 complete PHASE23_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root18:31:54 complete PHASE23_RESULTS/BLOCKER/POD_REPORT/README/ROSTER (later than early worker snapshots saying absent); all five Pod V submissions w1/w2/w3/w4/w5 present/integrated; Phase23 dirs Pod E/S/V only; Pod L/A/T absent; no Pod V pycache. Pod S many binary npy/npz flagged (w4_min_vertex_p.npy,p2_best_vertex.npy,A_sos.npz,Lcoeff.npy,n2_d4_data.npz etc) not ours. (h) Carried Phase22 B2 valid mean-Taylor≤RJ positive min H+.0470507426; K2 variance only R2 NOT RJ; wider R_J449pts no negative; R_J positive tested H min.0812512111,H×H.16250242; R_full/R2/Rphi valid; c_H stands corrected Phase20 mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numerical-only caveat; Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase23 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_s_spectral/PHASE23_RESULTS.md
  - runs/phase23/pod_v_verify/c7-v-w1/submission.json
  - runs/phase23/pod_v_verify/c7-v-w2/submission.json
  - runs/phase23/pod_v_verify/c7-v-w3/submission.json
  - runs/phase23/pod_v_verify/c7-v-w4/submission.json
  - runs/phase23/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - p2 exact RJ.23469653145681188,B2.22611466941223177; w1 below_p2 .23469653145681518 is +3.3e−15 above exact not below; w4 vertex Q.159996678354<p2.161684456312 positive,Rfull.226431399003>0,vertex RJ.282407661995>p2; W⊗2u=θ^-2=.09085197228222656 notθ²/49=.22463; w2 Twd=.343818457 vs Ttrue≈.61956/L shift.27574, uniform Lw2 1.234902 vs true.959181; d4 rounded Farkas on stored float A,b b.y−.000182585974<0,minAᵀy+1.256607126e−8>0,d3 matrices absent; w2 SDP no solve/cert; no proof

### P23-P2-EXACT-P2-VALUES-AND-KNOWN — Exact p2 in Q(u1) verified: W2 p2=θ^-2 1 all49 states, support21, EC0=(-77739/49)+(174760/49)u+(-62372/49)u², EC1=(2799/7)+(-6276/7)u+320u²; 70-digit R_J=.23469653145681188,B2=.22611466941223177,R2=.311468746; known P2 values p1² .4099998068/.3890568830/uniform 1.4071988216/1.0602493856; p2 exact local/KKT only; no global proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** w1 exact p2 in Q(u1), u³−2u²−u+1=0: support21, weights nonnegative sum1, W_{u1}^{⊗2}p2=θ^{-2}1 all49 states exact field arithmetic; exact 70-digit EC0=.7397222877822244, EC1=.8506666526062364, target=.22851885825988036, **R_J=.23469653145681188, B2=.22611466941223177**, R2=.311468746; EC0 formula (-77739/49)+(174760/49)u+(-62372/49)u²; EC1=(2799/7)+(-6276/7)u+320u²; Ea=.3880682115385749, m=.090851971? θ^-2=.09085197228222658. w5 independent exact-path evaluator/membership: p2 R_J .23469653145681216,B2 .2261146694122321,R2 .311468746068263; p1² R_J .4099998068,B2 .3890568830,R2 .52792605,Rφ .65591386; uniform n2 R_J=R2 1.4071988216,B2 1.0602493856 (=2*.5301246928); p1 R_J .2049999034,B2 .194528442; S20 s=.6 R_J .1933887094,B2 .1897704214; all B2≤RJ≤R2≤Rφ. p2,p1²,uniform membership P2 verified: energy θ^-2, Wp=θ^-2 on support and ≥off, forbidden Fourier mass~0, rank Vfull24, affine dim49−24−1=24, kernel25; p2 support21 rankE21 vertex nonlinear; p1² support25 rankE25 vertex; uniform support49 rankE25<49 not vertex; p2 KKT residual<1e−9. Root/w1/w2/w4/w5 consistent. Exact algebraic p2 values do NOT prove global P2 min; no SOS/interval global cert.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/members/c7-e-w1/outputs/p2_exact_search.json
  - runs/phase23/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase23_report.txt
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.json
- **Laws checked:**
  - u1 field Q(u1) minimal polynomial u³−2u²−u+1; p2 weights/membership exact; W^{⊗2}p=θ^-2 1 all49 states
  - Exact EC rational-quadratic formulas/70-digit values; R_J=Σ−ln(E C_i)−target, B2=Σ[z+z²/2]−target; p2 B2 .226114669<.234696531 R_J
  - P2 membership/KKT/vertex structure; uniform not vertex; exact values local not global proof
- **Exact checks / receipts:**
  - w1 p2 exact: R_J .23469653145681188,B2 .22611466941223177,target .22851885825988036, EC0 .7397222877822244,EC1 .8506666526062364; support21; membership exact true
  - w5 independent: p2 .23469653145681216/.2261146694122321/.311468746; p1² .4099998068/.3890568830/.52792605; uniform1.4071988216/1.0602493856; p1 .2049999034/.194528442; S20 .1933887094/.1897704214
  - w2/w4 values p2 .2346965314568115/.22611466941223143; p1² .3890568830; uniform1.0602493856; root consistent
- **Proof gaps:**
  - Exact p2 values/membership valid; no global proof min_P2 R_J/B2 at p2; no SOS/interval certificate; no counterexample; no Θ.
- **Prior-art note:**
  - Phase23 w1/w5; Phase22
- **Notes:**
  - Exact p2 Q(u1) values; global min open.

### P23-NO-BELOW-P2-NEGATIVE-SEARCH — No P2 point below p2 or negative R_J/B2 found: w1 1200 unique random LP vertices min p2 orbit, next distinct support24 .271052725/.252138412; w4 150 LP vertices p2 rediscovered,100 mixtures min .55902738/.50471093,rays min .24425550/.23492789; w3 100 LP min .278396/.253438,199 segments concave-like; w2 340 points min p2, slopes at p2 R_J1.10379–1.55735,B2 1.02054–1.43369, SLSQP/Powell p2; finite/nonexhaustive; w1 below_p2_RJ field mislabeled +3.3e−15 above exact p2

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** No P2 point strictly below p2 (R_J .2346965315,B2 .226114669) or negative R_J/B2 found. w1 1200 unique random-objective LP vertices via HiGHS (p=uniform+By dim24), support histogram21:2,22:2,23:52,24:167,25:977; min p2-orbit vertex R_J .23469653145681518 (slightly above exact p2 .23469653145681188 by3.3e−15, rounding), B2 .2261146694122348; next distinct support24 R_J .271052725/B2 .252138412; no vertex strictly below p2/negative. **w1 JSON `below_p2_RJ` contains that same p2 orbit with value +3.3e−15 ABOVE exact p2; label is a floating-tolerance artifact, not below; root correctly says none.** w4 150 random LP vertices p2 rediscovered LPvertex108 min .23469653145681127, next rays/mixtures; 100 mixtures min R_J .55902738098/B2 .50471092781; rays p2→p1²/uniform/vertices t=.01,.05,.1 min R_J .24425549569/B2 .23492789017 (above p2); base p2,p1²,uniform. w3 100 random LP vertices min R_J .278396/B2 .253438; 199 random LP-vertex segments+targeted p2↔uniform/p1² midpoint>endpoint average199/199 concave-like, no proof; targeted p2→uniform t=.01 .24867076/.23907283,p2→p1² .24587718/.23647355, all above p2. w2 340 points: 150 random LP vertices min R_J .27683538/B2 .25710358;120 mixtures>p2;70 deformed p2→q directions all positive slopes at p2 R_J1.10379–1.55735,B2 1.02054–1.43369; SLSQP R_J .2346965494/B2 .2261146720,Powell return p2. All finite/nonexhaustive; no certified P2 counterexample; positive local slopes only.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/members/c7-e-w1/outputs/p2_exact_search.json
  - runs/phase23/pod_e_entropy/members/c7-e-w4/outputs/p2_scan.json
  - runs/phase23/pod_e_entropy/members/c7-e-w3/outputs/01_P2_structure.json
  - runs/phase23/pod_e_entropy/members/c7-e-w2/outputs/01_p2_opt.json
- **Laws checked:**
  - P2 affine dim24; p=uniform(By) LP vertices random objectives; KKT/Wp=m1 on support; exact evaluator; SLSQP/Powell local
  - All tested R_J/B2>0 and >p2 except rounding p2 orbit; no below/negative; w1 below_p2_RJ label floating tolerance +3.3e−15 above exact p2
  - Finite/nonexhaustive; vertex enumeration incomplete; no concavity proof/global min
- **Exact checks / receipts:**
  - w1 vertices min .23469653145681518 vs exact p2 .23469653145681188 diff+3.3e−15; below_p2_RJ mislabeled same; next .271052725; n1200; support hist
  - w4 150 vertices min .23469653145681127 p2;100 mixtures min .55902738/.50471093; rays min .24425550/.23492789; w3 100LP min .278396/.253438;199 concave-like; w2 340 min p2 slopes1.10379–1.55735/1.02054–1.43369; SLSQP/Powell p2
  - MY receipt300 confirms w4 p2/B1 etc; no below/negative
- **Proof gaps:**
  - Finite/local search/optimization only; no below-p2/negative; no global min proof; no concavity/vertex theorem; w1 below_p2 label artifact; no counterexample; no Θ.
- **Prior-art note:**
  - Phase23 w1-w5
- **Notes:**
  - No below-p2/negative found; p2 best sampled; local slopes positive.

### P23-B1-OBSERVATION-POSITIVE-SAMPLES-NOT-PROOF — B1=Σ_i z_i−target=Σ(1−E C_i)−target valid B1≤B2≤R_J≤R2≤Rφ; positive on all w4 samples:150 vertices+100 mixtures=250 plus3 bases=253 total all B1>0 (MY receipt300), min vertex LPvertex83 .1787770812, min mix .3541807941, p2 .1810922014,p1² .3048044383,uniform .6544726661,S20 .163242; fails H n3 −.037884 and H×H −.075768; if B1≥0 proved on P2 then B2>0⇒RJ>0; unproved, cannot be global H argument; root markdown sign typo H×H .075768 missing minus

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** B1:=Σ_i z_i−target=Σ(1−E C_i)−target; since −ln(1−z)≥z for z∈[0,1), B1≤B2≤R_J≤R2≤Rφ. MY receipt outputs/300_p2_B1_B2_check.txt: w4 p2_scan has3 bases+150 LP vertices+100 mixtures=253 rows; all B1 values with data >0 (no negative); min vertex LPvertex83 B1=.17877708122454705,B2=.2522695921,RJ=.2738926159; min mix B1=.35418079413572956,B2=.5091818748,RJ=.5686871275; w4 reported min_vertex_B1 .17877708,min_mix_B1 .35418079; bases p2 B1 .18109220135165854,p1² .3048044382921321,uniform .6544726660605021; S20 s=.6 B1 .163242 (w3). So all253 P2 samples (root says250=vertices+mix excluding3 bases) B1>0, min .178777. Fails at H n3 B1 −.0378842298, H×H −.0757684596. **If B1≥0 proved on P2 then since B2=B1+½Σz², B2>0 (Σz≥target>0) and R_J≥B2>0**; this is possibly simpler P2 target; unproved; cannot be a global all-H argument because B1 fails H/H×H. Root POD_REPORT/JSON correct minus; root markdown item4 writes H×H '.075768' missing minus sign; fix.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/members/c7-e-w4/outputs/p2_scan.json
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.json
- **Laws checked:**
  - B1≤B2≤RJ valid by −ln(1−z)≥z; B2=B1+½Σz²; if B1≥0 on P2 then B2>0; B1 fails H/H×H
  - w4 all253 P2 samples B1>0; min vertex .17877708; min mix .35418079; bases p2 .181092,p1² .304804,uniform .654473; S20 .163242
  - Observation samples only; no proof B1≥0 on all P2; cannot global H argument; root md sign typo
- **Exact checks / receipts:**
  - MY receipt300 w4 base3+vertices150+mix100=253, all B1>0, min LPvertex83 .17877708122454705; min mix .35418079413572956; p2 .18109220135165854; root says250=150+100 excl bases; all positive
  - H B1 −.0378842298; H×H −.0757684596; root JSON/POD_REPORT correct, markdown missing minus only
  - B1 p2=.1810922014,p1² .3048044383,uniform .6544726661,S20 .163242
- **Proof gaps:**
  - B1 valid and positive on sampled P2 only; B1≥0 over all P2 unproved; cannot global H argument; no counterexample; no Θ.
- **Prior-art note:**
  - Phase23 w4/w5 new observation
- **Notes:**
  - B1 positive sampled P2; H/H×H fail; no proof.

### P23-CONCAVITY-RAY-OBSERVATIONS-NOT-THEOREM — w3 199 random LP-vertex segments +targeted p2↔uniform/p1² all concave-like (midpoint > endpoint average 199/199) for R_J and B2; targeted rays from p2 increase for small t; w2 slopes at p2 positive R_J1.10379–1.55735,B2 1.02054–1.43369; no concavity theorem, no vertex enumeration completeness; cannot reduce global min to vertices; no SOS/Handelman/Lasserre/interval B&B certificate

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** w3 structure/search: 199 random LP-vertex segments plus targeted p2↔uniform/p1²: R_J and B2 midpoint above endpoint average in199/199 cases (concave-like), min_RJ along sampled segments .29822475095,min_B2 .27623782953; targeted rays p2→uniform t=.01/.1/.25/.5/.75/.9/.99: R_J .24867076/.37399761/.59117916/.96235385/1.27484794/1.38430076/1.40696203; p2→p1² t=.01/.1/.25/.5/.75/.9/.99: .24587718/.34103203/.47774688/.61202426/.58812685/.49723457/.41955613 (nonmonotone but ≥p2). w2 slopes at p2 along uniform/p1²/LP dirs at t1e−4 positive R_J1.10379–1.55735,B2 1.02054–1.43369; SLSQP/Powell return p2; no below-p2. **But concavity is only 199-sample observation, not theorem; vertex enumeration incomplete (1200 random objective vertices finite; exact all-vertex count unknown); functions R_J log-rational/B2 rational not shown convex/concave globally; min-at-vertices unproved. No low-degree polynomial/SOS/tangent certificate; no SOS/Handelman/Lasserre; no interval B&B; no exact algebraic global proof p2 min; no certified counterexample.** p2 exact/membership/KKT local only; n2 min alone not all-n/window.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/members/c7-e-w3/outputs/01_P2_structure.json
  - runs/phase23/pod_e_entropy/members/c7-e-w2/outputs/01_p2_opt.json
  - runs/phase23/pod_e_entropy/members/c7-e-w4/outputs/p2_scan.json
- **Laws checked:**
  - R_J/B2 concave-like sampled segments midpoint>avg199/199; no global concavity proof; endpoints/rays increase near p2
  - w2 slopes positive at p2 tested dirs; SLSQP/Powell local; vertex enumeration nonexhaustive; no min-at-vertices theorem
  - No SOS/Handelman/Lasserre/tangent polynomial or interval B&B certificate; no exact global proof; no counterexample
- **Exact checks / receipts:**
  - w3 convexity n_segments199 B2_concave_like199,RJ_concave_like199,min_RJ .29822475095,min_B2 .27623782953; targeted p2→uniform/p1² values all≥p2; w2 70 dirs min slopes1.10379 RJ/1.02054 B2
  - w4 rays min RJ .24425550/B2 .23492789; w1 next vertex .271052725; w5 no exact cert
  - no concavity theorem; no SOS/Handelman/Lasserre/interval; no proof; no counterexample
- **Proof gaps:**
  - Concavity/ray/slopes observations only; no theorem/complete vertex enumeration; no SOS/interval/exact global proof; p2 local; no counterexample; no Θ.
- **Prior-art note:**
  - Phase23 w2/w3/w4
- **Notes:**
  - Concave-like sampled; no proof/min-at-vertices; no SOS cert.

### P23-NO-EXACT-GLOBAL-P2-PROOF-OR-CERT — No exact/analytic global proof min_P2 R_J=R_J(p2)=.2346965315 or B2=B2(p2)=.226114669 or B1≥0; no SOS/Handelman/Lasserre/tangent polynomial certificate, no interval B&B, no complete vertex enumeration/concavity theorem; no certified counterexample below p2/≤0; n2 min alone not all-n/window; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No exact global P2 proof obtained: no certified R_J≥.2346965315/B2≥.226114669/B1≥0 over all P2; no SOS/Handelman/Lasserre/tangent polynomial certificate; no interval B&B; no complete vertex enumeration or concavity/min-at-vertices theorem; 199 concave-like segments finite only; random LP vertices finite. Exact p2 values/membership Q(u1), KKT local, positive slopes at p2 only. No certified P2 counterexample below p2 or ≤0; all tested positive. Missing global P2 proof or certified counterexample. Even n2 min alone not all-n/window proof; missing uniform R_J≥cn (or B2/B1) over all windows; H boundary failure of B1; no unconditional Θ. Conditional only: uniform R_J≥cn (or B2/B1)⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 globally OPEN.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.json
  - runs/phase23/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase23/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - No global P2 proof; no SOS/Handelman/Lasserre/tangent/interval B&B; no concavity/complete vertices; no certified counterexample
  - n2 min alone not uniform all-n/window; conditional only; no unconditional Θ
  - B1 fails H/H×H so cannot global H argument; p2 exact local only
- **Exact checks / receipts:**
  - w5 PASS5/5 but no exact global certificate/counterexample; w1/w2/w3/w4 finite searches positive; p2 exact .2346965315/.226114669 but unproved global
  - no SOS/Handelian/Lasserre/interval outputs; 199 segments concave-like only; 1200 vertices finite; K1 constants unchanged
  - conditional β≈.02258; no unconditional Θ; corridor unchanged
- **Proof gaps:**
  - No global P2 proof/cert; no SOS/interval/complete vertices/concavity theorem; no counterexample; n2 not uniform; conditional only; no Θ.
- **Prior-art note:**
  - Phase23 w1-w5
- **Notes:**
  - No exact global P2 proof; p2 local/exact; conditional only.

### P23-ROOT-DOCS-AUDIT — Root Pod E PHASE23 honest: p2 exact Q(u1)/values/membership, no below-p2/negative, w1 1200 vertices min p2, w4/w3/w2 finite positive, B1 positive sampled P2 but fails H/H×H, concavity-like199 no proof, no SOS/interval/global cert, no counterexample, w5 PASS5/5, conditional only; residual w1 below_p2_RJ mislabel, root md H×H sign missing minus, B1 sample count250 vs253 incl bases, rank wording messy; root otherwise corrected

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE23_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON honest: exact p2 in Q(u1), support21, W2p=θ^-2 1, EC formulas, 70-digit R_J .23469653145681188/B2 .22611466941223177/R2 .311468746; known p1² .4099998068/.3890568830,R2 .52792605; uniform1.4071988216/1.0602493856; p1 .2049999034/.194528442; S20 .1933887094/.1897704214; positive all tested; no P2 below p2/negative; w1 1200 unique vertices min p2 orbit, next .271052725; w4 150 vertices+100 mixtures+rays positive; w3 100LP/199 concave-like no proof; w2 340+70 dirs slopes positive, SLSQP/Powell p2; B1 valid B1≤B2≤RJ positive w4 samples (150+100 plus3 bases=253 all>0 MY receipt300), min LPvertex83 .17877708, fails H −.037884,H×H −.075768; if B1≥0 on P2 then B2>0; no concavity theorem/complete vertices/SOS/Handelman/Lasserre/interval B&B; no exact global P2 proof; no counterexample; n2 min not uniform; w5 PASS5/5; no Θ; corridor unchanged. Residual: (i) w1 p2_exact_search `below_p2_RJ` field lists p2 orbit with RJ .23469653145681518, which is +3.3e−15 ABOVE exact p2 .23469653145681188; mislabeled floating tolerance artifact, not below; root says none strictly below; fix label/remove. (ii) root PHASE23_RESULTS.md item4 writes H×H B1 '.075768' missing minus sign; root JSON/POD_REPORT correctly −.075768; fix md. (iii) root says B1 positive on 'all 250 P2 samples' w4; w4 has150vertices+100mix=250 plus3 bases=253 total all positive (MY receipt300); count semantics minor; say253 or exclude bases explicitly. (iv) root item5 'kernel/Fourier rank Vfull=24? w5 Vfull rank24, affine dim24, kernel25' messy wording; actual rankVfull24, affine dim49−24−1=24, linear kernel dim25; p2 support21 rankE21 vertex, uniform rankE25<49 not vertex. No proof overclaim; no other entropy claims.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.json
  - runs/phase23/pod_e_entropy/POD_REPORT.md
  - runs/phase23/pod_e_entropy/members/c7-e-w1/outputs/p2_exact_search.json
  - runs/phase23/pod_e_entropy/members/c7-e-w4/outputs/p2_scan.json
- **Laws checked:**
  - Root exact p2 values/membership/no below-p2/no negative/no global proof/no SOS/no counterexample/w5 PASS match w1/w2/w3/w4/w5 and receipt300
  - Residual w1 below_p2 mislabel; root md sign typo; B1 count253 vs250; rank wording messy
  - Root honest conditional only; no unconditional Θ; corridor unchanged
- **Exact checks / receipts:**
  - w1 p2 exact .23469653145681188; vertex min .23469653145681518 diff+3.3e−15 ≥0; below_p2_RJ mislabel; next .271052725; w4 min B1 .17877708 all253>0 receipt300; H×H B1 −.0757684596; root md missing minus
  - w4 150 vertices+100 mix=250, +3 bases=253; root250=vertices+mix excluding bases; all positive
  - w5 PASS5/5; no global cert/SOS/interval/counterexample; no Θ; corridor unchanged
- **Proof gaps:**
  - Root honest finite/exact-local/no global proof; residual label/sign/count/wording notes; no global P2 proof/SOS/interval/counterexample; no Θ.
- **Prior-art note:**
  - Pod E phase23 roots/w1-w5
- **Notes:**
  - Main honest; fix w1 below-p2 label and root md sign/count notes.

### P23-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_J/B1/B2/R2/Rφ/R_full/Rrep≥cn/true entropy gap/weak TRMI; no certified counterexample or exact global P2/SOS/interval certificate; B2 valid mean-only; K2 only R2; H min .08125121; cH stands; prior phase22/21/20/19/18/16/15/14/CE/Fourier/alpha/K1 unchanged; α(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase23; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/B1/B2/R2/Rφ/R_full/Rrep uniform positivity, Λ lower bound all unproved; no certified-global counterexample; P2 exact p2 min unproved; no SOS/Handelman/Lasserre/interval/concavity global certificate; phase21 Handelman only numerical obstruction (no exact/SOS/degree4/Q<0). Prior: phase22 B2=Σ[z+z²/2]−target valid mean-only≤R_J positive all tested min H .04705074; variance K2=T2^mom valid R2 only NOT R_J (>RJ13/19); no negative/below-H; H min R_J .0812512111; phase21 full586 degree≤3 orbit-sum Handelman evaluation LP numerically infeasible Farkas raw/rounded, not exact/no SOS/Q<0/no degree4; phase20 finite-DAG Bellman equivalence valid; c_cap=.01914983 retracted double-p_y; corrected mixture R_full .403201620267,R_rep .502365052926>cH; cH=.027083737 stands; H/H×H tightest per-coordinate; phase19 V=1 false/canonical equivalence; phase18 R_full valid/R_J valid≤R2 positive tested min H .08125121 no negative; phase17 R_J valid/R_full corrected; phase16 E Z identity false p2 actual .6174995 vs candidate .6129735 actual Rrep positive tested; phase15 support-size bound REFUTED global H×H EL2.1969648>HYX1.4881434; phase14 Rφ/R2 valid positive tested; phase11 CE binary refuted; phase12 Fourier-width refuted/Gibbs upper; phase13 finite m4 alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional only; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_e_entropy/LEDGER.md
  - runs/phase23/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R_J/B1/B2/R2/Rφ/Rfull/Rrep proof; no exact global P2/counterexample; B2 valid/K2 only R2; no Θ
  - prior corrections/finite alpha unchanged; α(C7⁴)=108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - p2 exact R_J .23469653145681188/B2 .22611466941223177 but no global proof; B1 positive sampled only min .17877708; H R_J .08125121; K1 gap .000491897; alpha authority108..112 Lean114
  - root honest finite/exact-local/no Θ; conditional only
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/entropy lower bounds unproved; no exact global P2 proof/cert/counterexample; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–22; Phase23
- **Notes:**
  - No solution; exact p2 local only; n2 global proof open.

### P23-G1 — P2 geometry; sampled vertices; below-p2 low point; no negative Q.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID BELOW-P2 POSITIVE SAMPLE / NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w3
- **Claim:** P2 geometry; sampled vertices; below-p2 low point; no negative Q.

### P23-H1 — P2 Handelman orbit-sum LP d3/d4 infeasibility/Farkas; certificate.

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL NUMERICAL / NO CERTIFICATE  |  **Auditor:** c7-v-w3
- **Claim:** P2 Handelman orbit-sum LP d3/d4 infeasibility/Farkas; certificate.

### P23-S1 — P2 SOS/PSD SDP certificate L=σ0+Σp_iσ_i≥0.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** INCOMPLETE / NO CERTIFICATE  |  **Auditor:** c7-v-w3
- **Claim:** P2 SOS/PSD SDP certificate L=σ0+Σp_iσ_i≥0.

### P23-R1 — R_J/B2 values on P2; negative/below-zero.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LIMITED R_J POSITIVE / B2 POD E OUT OF SCOPE  |  **Auditor:** c7-v-w3
- **Claim:** R_J/B2 values on P2; negative/below-zero.

### P23-T1 — Pod S root docs and complete Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod S root docs and complete Theta(C7).

### E23-01 — Exact p2 n2 u1 algebraic certificate/values valid: p2 support21 [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]; W_{u1}^{⊗2}p2=theta^-2 1 all49 states exact field arithmetic u³−2u²−u+1=0, weights nonnegative sum1; EC0=(−77739/49)+(174760/49)u+(−62372/49)u²; EC1=(2799/7)+(−6276/7)u+320u²; 70-digit EC0 .7397222877822244,EC1 .8506666526062364,target .22851885825988036,R_J .23469653145681188,B2 .22611466941223177,R2 .311468746; B1 .1810922014,z [.2602777122,.1493333474],Var [.04214363,.03692401],Cov−.0117576,Ea .3880682115,m .0908519723. Known p1² R_J .4099998068,B2 .3890568830,R2 .52792605; uniform n2 R_J1.4071988216,B2 1.0602493856 (=2×.5301246928),R2 same; p1 R_J .2049999034,B2 .194528442; S20 s=.6 R_J .1933887094,B2 .1897704214. Valid exact per-point P2 membership/values; NO global proof over P2 (no exact SOS/interval/concavity).

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT P2 POINT/ALGEBRAIC P2 VALUES; NO P2 GLOBAL MIN PROOF/NO BELOW-P2/NEGATIVE FOUND  |  **Auditor:** c7-v-w4
- **Claim:** Exact p2 n2 u1 algebraic certificate/values valid: p2 support21 [0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]; W_{u1}^{⊗2}p2=theta^-2 1 all49 states exact field arithmetic u³−2u²−u+1=0, weights nonnegative sum1; EC0=(−77739/49)+(174760/49)u+(−62372/49)u²; EC1=(2799/7)+(−6276/7)u+320u²; 70-digit EC0 .7397222877822244,EC1 .8506666526062364,target .22851885825988036,R_J .23469653145681188,B2 .22611466941223177,R2 .311468746; B1 .1810922014,z [.2602777122,.1493333474],Var [.04214363,.03692401],Cov−.0117576,Ea .3880682115,m .0908519723. Known p1² R_J .4099998068,B2 .3890568830,R2 .52792605; uniform n2 R_J1.4071988216,B2 1.0602493856 (=2×.5301246928),R2 same; p1 R_J .2049999034,B2 .194528442; S20 s=.6 R_J .1933887094,B2 .1897704214. Valid exact per-point P2 membership/values; NO global proof over P2 (no exact SOS/interval/concavity).
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md §0.1-0.2
  - runs/phase23/pod_e_entropy/members/c7-e-w1/outputs/p2_exact_search.json
- **Laws checked:**
  - field arithmetic Q(u1) exact for p2 membership/EC
  - R_J/B2/R2 70-digit from exact EC/target; known values consistent
  - per-point exact only, not global minimization
- **Exact checks / receipts:**
  - Read w1 p2_exact_search/root §0.1-0.2; exact coefficients/membership all49; decimal values match w3/w4/w5 to1e-12; known values match. Valid exact p2 point; no global proof.
- **Proof gaps:**
  - No global P2 inequality; vertex enumeration incomplete; no exact SOS/Handelman/interval certificate; concavity unproved.
- **Prior-art note:**
  - Phase6 p2; phase23 Pod E w1/w5.

### E23-02 — P2 direct optimization/search for R_J/B2 negative (no below-p2/no negative) except Q baseline separately: p2 remains best sampled/optimized for R_J .2346965314568,B2 .2261146694122. w1 1200 unique random-objective LP vertices support hist 21:2,22:2,23:52,24:167,25:977; min p2 orbit support21 R_J .234696531456815,B2 .226114669412235; next distinct support24 R_J .271052725,B2 .252138412. w4 150 LP vertices p2 rediscovered LPvertex108 min; 100 mixtures min R_J .55902738/B2 .50471093; p2→p1²/uniform/10 vertices rays t=.01,.05,.1 min R_J .24425550,B2 .23492789. w3 100 random LP vertices min R_J .278396/B2 .253438. w2 340 points: 150 LP vertices min R_J .27683538/B2 .25710358;120 mixtures>p2;70 deformed p2→q slopes at p2 R_J1.10379–1.55735,B2 1.02054–1.43369; SLSQP/Powell return p2 (SLSQP R_J .2346965494/B2 .2261146720,Powell exact). All finite nonexhaustive; no R_J≤0/B2≤0/below-p2; no global proof.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID FINITE P2 SEARCH NEGATIVE FOR R_J/B2: P2 MIN SAMPLED .2346965315/.2261146694; 1200 VERTICES+MIXTURES+RAYS+SLSQP NO BELOW/NEGATIVE; UNPROVED GLOBAL  |  **Auditor:** c7-v-w4
- **Claim:** P2 direct optimization/search for R_J/B2 negative (no below-p2/no negative) except Q baseline separately: p2 remains best sampled/optimized for R_J .2346965314568,B2 .2261146694122. w1 1200 unique random-objective LP vertices support hist 21:2,22:2,23:52,24:167,25:977; min p2 orbit support21 R_J .234696531456815,B2 .226114669412235; next distinct support24 R_J .271052725,B2 .252138412. w4 150 LP vertices p2 rediscovered LPvertex108 min; 100 mixtures min R_J .55902738/B2 .50471093; p2→p1²/uniform/10 vertices rays t=.01,.05,.1 min R_J .24425550,B2 .23492789. w3 100 random LP vertices min R_J .278396/B2 .253438. w2 340 points: 150 LP vertices min R_J .27683538/B2 .25710358;120 mixtures>p2;70 deformed p2→q slopes at p2 R_J1.10379–1.55735,B2 1.02054–1.43369; SLSQP/Powell return p2 (SLSQP R_J .2346965494/B2 .2261146720,Powell exact). All finite nonexhaustive; no R_J≤0/B2≤0/below-p2; no global proof.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md §0.3
  - runs/phase23/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase23/pod_e_entropy/members/c7-e-w4/outputs/p2_scan.json
  - runs/phase23/pod_e_entropy/members/c7-e-w2/outputs/01_p2_opt.json
- **Laws checked:**
  - finite LP vertices/mixtures/rays/SLSQP/Powell; p2 min sampled RJ/B2
  - no negative/below-p2; nonexhaustive no proof
- **Exact checks / receipts:**
  - Read w1/w4/w2/w3 search outputs/root §0.3; min p2 RJ .2346965314568/B2 .2261146694122; rays min .24426; no negative/below; valid finite negative.
- **Proof gaps:**
  - No global P2 proof; finite nonexhaustive; vertex enumeration incomplete; no SOS/interval/concavity cert.
- **Prior-art note:**
  - Phase18 n2 RJ; phase23 Pod E w1-w4.

### E23-03 — New observation B1 positive on P2 samples and concavity-like evidence only: B1=Σ_i z_i−target=Σ(1−EC_i)−target is valid lower bound B1≤B2≤RJ≤R2≤Rphi; fails H n3 −.037884,H×H −.075768, but positive all250 P2 samples w4: min vertex LPvertex83 .17877708,min mix .35418079,p2 .1810922,p1² .30480444,uniform .65447267,S20 .163242. If prove B1≥0 on P2 then B2=B1+½Σz²>0 and RJ≥B2>0; perhaps simpler target but unproved; B1 cannot be global H argument since fails H. w3 199 random LP-vertex segments + targeted p2↔uniform/p1²: both RJ,B2 concave-like 199/199 (midpoint > endpoint average; B2_convex_like0,B2_concave_like199,RJ same) and min along segments at endpoints; targeted p2→uniform t.01 RJ .24867076/B2 .23907283; p2→p1² t.01 RJ .24587718/B2 .23647355. No proof of concavity; vertex enumeration incomplete; no SOS/Handelman/Lasserre/interval B&B; p2 exact global min NOT proved. Valid empirical/conditional only.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID EMPIRICAL/CONDITIONAL: B1 POSITIVE ALL P2 SAMPLES MIN .178777; PROVING B1≥0 ON P2 WOULD IMPLY RJ>0; CONCAVITY-LIKE 199/199 UNPROVED; NO GLOBAL P2 PROOF  |  **Auditor:** c7-v-w4
- **Claim:** New observation B1 positive on P2 samples and concavity-like evidence only: B1=Σ_i z_i−target=Σ(1−EC_i)−target is valid lower bound B1≤B2≤RJ≤R2≤Rphi; fails H n3 −.037884,H×H −.075768, but positive all250 P2 samples w4: min vertex LPvertex83 .17877708,min mix .35418079,p2 .1810922,p1² .30480444,uniform .65447267,S20 .163242. If prove B1≥0 on P2 then B2=B1+½Σz²>0 and RJ≥B2>0; perhaps simpler target but unproved; B1 cannot be global H argument since fails H. w3 199 random LP-vertex segments + targeted p2↔uniform/p1²: both RJ,B2 concave-like 199/199 (midpoint > endpoint average; B2_convex_like0,B2_concave_like199,RJ same) and min along segments at endpoints; targeted p2→uniform t.01 RJ .24867076/B2 .23907283; p2→p1² t.01 RJ .24587718/B2 .23647355. No proof of concavity; vertex enumeration incomplete; no SOS/Handelman/Lasserre/interval B&B; p2 exact global min NOT proved. Valid empirical/conditional only.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md §0.4-§0.5
  - runs/phase23/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase23/pod_e_entropy/members/c7-e-w4/outputs/p2_scan.json
- **Laws checked:**
  - B1≤B2≤RJ valid; B1 positive all250 P2 samples; fails H/HxH so not global H argument
  - 199/199 concave-like only; no concavity proof; no global bound
- **Exact checks / receipts:**
  - Read w4/w3 values; B1 min vertex .17877708,min mix .35418079,p2 .1810922; 199/199 concave-like; no proof. Valid empirical/conditional observation; no overclaim in root.
- **Proof gaps:**
  - B1≥0 on P2 unproved; concavity/vertex theorem unproved; no SOS/interval; exact p2 global min open.
- **Prior-art note:**
  - Phase22 B2/B1; phase23 Pod E w3/w4/root.

### S23-01 — n2 P2 symmetry-reduced Handelman degree3/4 LP numerical infeasibility, no actual certificate: d3 85 cols (orbit counts deg0..3 [1,1,10,73]), 300 samples rank12, LP infeasible status2; Farkas b·y−.165119108,min A^Ty−3.64e−17,||y||2 17.153; matrices not saved d3. d4 893 cols rank81, 300 samples LP infeasible status2; raw Farkas b·y−.00137177525,min A^Ty−1.0842e−18,||y||2 15.9201; rational rounded y/1000 b·y−.000182585974,min A^Ty+1.25660713e−8 on stored float A,b (420×893 npz; first300 train). I independently verified d4 stored A,b with y_num/1000: max|y|1,min A^Ty+1.2566071259e−8,b·y−.000182585974,valid float stored. Rational y verifies sampled infeasibility on stored float matrices, but exact interval/rational certification of A,b NOT done (orbits float); d3 matrices not saved; no exact Handelman certificate; numerical strong negative only. No Q<0 counterexample/no global Q≥0 proof. w5 earlier 'matrices not saved' stale for d4 npz later saved; d3 remains unsaved.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERICAL NEGATIVE N2 HANDELMAN D3/D4: BOTH SAMPLED LPS INFEASIBLE, D4 ROUNDED FARKAS INDEPENDENTLY VERIFIED ON STORED FLOAT A,B; NO EXACT INTERVAL/RATIONAL CERTIFICATE; D3 MATRIX UNSAVED; NO Q<0/NO GLOBAL PROOF  |  **Auditor:** c7-v-w4
- **Claim:** n2 P2 symmetry-reduced Handelman degree3/4 LP numerical infeasibility, no actual certificate: d3 85 cols (orbit counts deg0..3 [1,1,10,73]), 300 samples rank12, LP infeasible status2; Farkas b·y−.165119108,min A^Ty−3.64e−17,||y||2 17.153; matrices not saved d3. d4 893 cols rank81, 300 samples LP infeasible status2; raw Farkas b·y−.00137177525,min A^Ty−1.0842e−18,||y||2 15.9201; rational rounded y/1000 b·y−.000182585974,min A^Ty+1.25660713e−8 on stored float A,b (420×893 npz; first300 train). I independently verified d4 stored A,b with y_num/1000: max|y|1,min A^Ty+1.2566071259e−8,b·y−.000182585974,valid float stored. Rational y verifies sampled infeasibility on stored float matrices, but exact interval/rational certification of A,b NOT done (orbits float); d3 matrices not saved; no exact Handelman certificate; numerical strong negative only. No Q<0 counterexample/no global Q≥0 proof. w5 earlier 'matrices not saved' stale for d4 npz later saved; d3 remains unsaved.
- **Evidence files:**
  - runs/phase23/pod_s_spectral/w1_p2_handelman/outputs/01_n2_handelman_d3.json
  - runs/phase23/pod_s_spectral/w1_p2_handelman/outputs/01_n2_handelman_d4.json
  - runs/phase23/pod_v_verify/c7-v-w4/outputs/audit_n2_d4_farkas.out
- **Laws checked:**
  - Farkas for Ac=b,c≥0: A^Ty≥0,b·y<0; verified rounded d4 on stored float A,b
  - not exact rational/algebraic; no exact interval; d3 matrix unsaved; no certificate/Q<0/proof
- **Exact checks / receipts:**
  - audit_n2_d4_farkas.out: first300 rows A(300,893),y_num/1000 maxabs1,minATy=1.2566071259e−8>0,b·y=−.000182585974<0 valid. w1 d3/d4 outputs; exact interval not done. Valid numerical negative/no certificate.
- **Proof gaps:**
  - No admissible degree3/4 Handelman certificate on samples (numerically infeasible); exact rational/interval absent; d3 matrix unsaved; no Q<0/global Q≥0 proof; P2 lift not automatic.
- **Prior-art note:**
  - Phase21 P3 Handelman; phase23 Pod S w1/w5.

### S23-02 — n2 SOS/SDP attempt assembled but NOT solved, no certificate: P2 dim24,p_vars49,sos_blocks50,block_size25,gram_variables16250,poly_constraints2925,A_nnz391950,A shape2925×16250; ansatz L=sigma0+Σ_{i=0}^{48}p_i(z)sigma_i(z), sigma_i quadratic SOS in z=49? basis [1,z0..z23]; L_const1.23490206048,L_coeff range−59.691..65.949; polynomial check direct vs analytic at 3 random z diff~1e-15; numeric P2 L samples uniform1.23490206048,p1².50701296607,p2 .26338491584,random100 range.34812087-.61847427 all positive. SDP status assembled; CLARABEL/SCS solve still running >45s CPU stopped; NO solver status/objective/eigenvalue/residual; primal_dual_objective null,gap null,min_eig_blocks null,residual null,certificate false. Thus NO SOS/PSD certificate, no dual gap, no rigorous lower bound from SDP; only assembled sparse arrays (A_sos.npz shape2925×16250,Lcoeff.npy) and positive sample values. Effective solver pending/incomplete.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID HONEST NULL/INCOMPLETE N2 SOS SDP: ASSEMBLED 2925X16250 SPARSE SYSTEM, NOT SOLVED, NO STATUS/EIGS/GAP/RESIDUAL, CERTIFICATE FALSE; L SAMPLES POSITIVE ONLY; NO SOS PROOF  |  **Auditor:** c7-v-w4
- **Claim:** n2 SOS/SDP attempt assembled but NOT solved, no certificate: P2 dim24,p_vars49,sos_blocks50,block_size25,gram_variables16250,poly_constraints2925,A_nnz391950,A shape2925×16250; ansatz L=sigma0+Σ_{i=0}^{48}p_i(z)sigma_i(z), sigma_i quadratic SOS in z=49? basis [1,z0..z23]; L_const1.23490206048,L_coeff range−59.691..65.949; polynomial check direct vs analytic at 3 random z diff~1e-15; numeric P2 L samples uniform1.23490206048,p1².50701296607,p2 .26338491584,random100 range.34812087-.61847427 all positive. SDP status assembled; CLARABEL/SCS solve still running >45s CPU stopped; NO solver status/objective/eigenvalue/residual; primal_dual_objective null,gap null,min_eig_blocks null,residual null,certificate false. Thus NO SOS/PSD certificate, no dual gap, no rigorous lower bound from SDP; only assembled sparse arrays (A_sos.npz shape2925×16250,Lcoeff.npy) and positive sample values. Effective solver pending/incomplete.
- **Evidence files:**
  - runs/phase23/pod_s_spectral/w2_p2_sos_sdp/outputs/01_sos_p2.json
  - runs/phase23/pod_s_spectral/w2_p2_sos_sdp/README.md
  - runs/phase23/pod_s_spectral/w5_phase23_audit/outputs/verify_phase23_audit.json
- **Laws checked:**
  - SDP assembled only; no solver status/eigenvalues/gap/residual; certificate false
  - L sample values positive but not proof; no SOS proof
- **Exact checks / receipts:**
  - Read w2 01_sos_p2/README,w5 checks: A_nnz391950,gram_vars16250, blocks50; solver_status running stopped; certificate false, gap null; no proof/certificate. Valid honest null/incomplete.
- **Proof gaps:**
  - No solved SDP/PSD Gram/dual gap; no SOS certificate; no Q<0 counterexample; no global P2 proof.
- **Prior-art note:**
  - Phase21/23 Pod S w2/w5.

### S23-03 — Pod S Q_C0* P2 baseline CORRECTION: p2 is NOT Q minimizer on P2. w4 300 random LP vertices min L_C0star=.15999667835387377 at support23 (Cfull .57091727256,target .334079562499,Rfull .226431399004) < p2 Q .16168445631165038 by .00168778; vertex support max.482186946. w5 independently reconstructed w4 min vertex p (saved w4_min_vertex_p.npy; W2p residual1.249e-16,Cfull .57091727256,target .334079562499,Rfull .226431399004,Q_C0w4 .159996678354,Q_C0w3 .159996699828<p2), flagged discrepancy 'Lead assumption baseline p2 false' corrected baseline to w4 vertex; no Q<0. w3 different-seed 300 LP vertices min .18145164>p2, 300 mixtures min .19556262, SLSQP p2/p1sq/uniform stay; random vertex min .1846779; p2 feasible cone min grad·d +1.6971559>0 first-order local min; finite-diff Hessian at p2 projected kerA all24 negative eig min−59.90636,max−5.94039 (boundary p2; directions outside support infeasible not local descent). No Q<0; below-p2 witness positive; no global P2 proof; w4 says P2 proof/lift not automatic to P3/P6.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID Q P2 BASELINE CORRECTION + FINITE NEGATIVE: W4 VERTEX .159996678<P2 .161684456; P2 NOT MINIMIZER; NO Q<0; P2 LOCAL BOUNDARY FIRST-ORDER; NO GLOBAL PROOF/NO LIFT  |  **Auditor:** c7-v-w4
- **Claim:** Pod S Q_C0* P2 baseline CORRECTION: p2 is NOT Q minimizer on P2. w4 300 random LP vertices min L_C0star=.15999667835387377 at support23 (Cfull .57091727256,target .334079562499,Rfull .226431399004) < p2 Q .16168445631165038 by .00168778; vertex support max.482186946. w5 independently reconstructed w4 min vertex p (saved w4_min_vertex_p.npy; W2p residual1.249e-16,Cfull .57091727256,target .334079562499,Rfull .226431399004,Q_C0w4 .159996678354,Q_C0w3 .159996699828<p2), flagged discrepancy 'Lead assumption baseline p2 false' corrected baseline to w4 vertex; no Q<0. w3 different-seed 300 LP vertices min .18145164>p2, 300 mixtures min .19556262, SLSQP p2/p1sq/uniform stay; random vertex min .1846779; p2 feasible cone min grad·d +1.6971559>0 first-order local min; finite-diff Hessian at p2 projected kerA all24 negative eig min−59.90636,max−5.94039 (boundary p2; directions outside support infeasible not local descent). No Q<0; below-p2 witness positive; no global P2 proof; w4 says P2 proof/lift not automatic to P3/P6.
- **Evidence files:**
  - runs/phase23/pod_s_spectral/w4_p2_lift_theory/outputs/01_P2_geometry.json
  - runs/phase23/pod_s_spectral/w3_p2_global/outputs/01_p2_search.json
  - runs/phase23/pod_s_spectral/w3_p2_global/outputs/02_p2_cone.json
  - runs/phase23/pod_s_spectral/w5_phase23_audit/outputs/verify_phase23_audit.json
- **Laws checked:**
  - w4 vertex Q .159996678 < p2 .161684456; w5 reconstructs; p2 not Q minimizer
  - no Q<0; first-order local at p2; Hessian negative on unrestricted tangent boundary; no global proof
- **Exact checks / receipts:**
  - Read w4 geometry,w5 verify low_candidate,Q values,w3 search/cone; w4 min below p2 by .00168778; w5 baseline corrected; no Q<0; Hessian negative finite diff. Valid correction/finite negative.
- **Proof gaps:**
  - No Q<0 counterexample; global P2 Q≥0 unproved; p2 not min so baseline p2 false; P2 proof not automatic P3/P6; Hessian boundary/finite.
- **Prior-art note:**
  - Phase23 Pod S w3/w4/w5; my audit of baseline correction.

### S23-04 — Roots/docs coverage: Pod E PHASE23_RESULTS.md/json present honest: exact p2 Q(u1) values; no below-p2/negative; B1 positive P2 samples .178777 min; concavity-like 199/199 unproved; no SOS/interval; no global proof. Pod E w5 PTC PASS5/5. Pod S PHASE23_RESULTS root absent at cutoff18:31:50; workers w1-w5 outputs present; w5 pass true with discrepancies: (1) Lead p2 baseline false corrected to w4 vertex Q .159996678; no Q<0; (2) w1 d3/d4 numeric only no matrix saved at audit time (d4 npz later saved and I verified; d3 unsaved); w2 SDP pending no certificate; w4 no lift; no actual P2 certificate exists. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w5 discrepancies addressed.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST; POD S ROOT ABSENT CUTOFF; W5 PASS TRUE WITH DISCREPANCIES FLAGGED (BASELINE P2 FALSE; D3/D4 NUMERIC; SDP PENDING; NO CERT); NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Roots/docs coverage: Pod E PHASE23_RESULTS.md/json present honest: exact p2 Q(u1) values; no below-p2/negative; B1 positive P2 samples .178777 min; concavity-like 199/199 unproved; no SOS/interval; no global proof. Pod E w5 PTC PASS5/5. Pod S PHASE23_RESULTS root absent at cutoff18:31:50; workers w1-w5 outputs present; w5 pass true with discrepancies: (1) Lead p2 baseline false corrected to w4 vertex Q .159996678; no Q<0; (2) w1 d3/d4 numeric only no matrix saved at audit time (d4 npz later saved and I verified; d3 unsaved); w2 SDP pending no certificate; w4 no lift; no actual P2 certificate exists. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w5 discrepancies addressed.
- **Evidence files:**
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.md
  - runs/phase23/pod_e_entropy/PHASE23_RESULTS.json
  - runs/phase23/pod_s_spectral/w5_phase23_audit/README.md
- **Laws checked:**
  - roots present/pending; w5 discrepancies baseline/Handelman numeric/SDP pending; no other pods
  - no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,w5 Pod S; baseline correction verified; w1 d4 verified independently; SDP no certificate; roots absent Pod S; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - No P2 global proof/certificate; no Q<0; d3/d4 exact interval absent; SDP not solved; no Q_H²/Theta.
- **Prior-art note:**
  - Phase23 Pod E/S.

### ALL23-01 — FINAL ANSWER phase23: NO complete proof of Theta(C7) exists in audited phase23 material. Pod E exact p2 n2: support21 exact Q(u1) membership W^⊗2p2=theta^-2 1 all49; EC0=(−77739/49)+(174760/49)u+(−62372/49)u²,EC1=(2799/7)+(−6276/7)u+320u²; 70-digit RJ .23469653145681188,B2 .22611466941223177,target .22851885825988036,R2 .311468746; known p1²/uniform/S20 verified. R_J/B2 P2 search negative: p2 min sampled RJ .2346965315/B2 .2261146694; 1200+150+100 vertices/mixtures/rays/w2 340 points no below-p2/no negative; slopes at p2 1.1038-1.557; SLSQP/Powell p2. New observation B1=Σz−target positive all250 P2 samples min .17877708; if prove B1≥0 on P2 implies RJ>0 but unproved; fails H/HxH so no global H argument; 199/199 segments concave-like unproved; vertex enumeration incomplete; no exact SOS/interval/concavity proof. Pod S n2 Handelman d3 85 cols,d4 893 cols sampled LP infeasible numerically; d4 Farkas rounded y/1000 independently verified on stored float A,b: b·y−.000182586,min A^Ty+1.256607e−8; exact interval/rational certification absent,d3 matrix unsaved; no actual Handelman certificate/no Q<0. Pod S SOS SDP assembled 2925×16250 (16250 gram vars,50 blocks25,nnz391950) NOT solved: no solver status/objective/eigenvalue/residual,gap null,certificate false; L numeric samples positive only. Pod S Q P2 baseline correction: w4 vertex support23 Q .159996678354 < p2 .161684456312 (by .00168778); w5 independently reconstructs, flagged lead baseline false and corrected; no Q<0; p2 first-order local feasible cone +1.697>0; Hessian negative on kerA finite-diff boundary; no global proof/lift. Pod E root present honest, w5 PTC PASS5/5; Pod S root absent cutoff18:31:50, workers+w5 pass true discrepancies flagged; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); EXACT P2 ALGEBRAIC POINT/VALUES VALID; P2 RJ/B2 SEARCH NO BELOW/NEGATIVE BUT NO GLOBAL PROOF; B1 POSITIVE SAMPLES ONLY; N2 HANDELMAN D3/D4 NUMERICALLY INFEASIBLE NO EXACT CERT; SOS SDP NOT SOLVED NO CERT; Q P2 BASELINE FALSE (W4 VERTEX BELOW P2) NO Q<0; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase23: NO complete proof of Theta(C7) exists in audited phase23 material. Pod E exact p2 n2: support21 exact Q(u1) membership W^⊗2p2=theta^-2 1 all49; EC0=(−77739/49)+(174760/49)u+(−62372/49)u²,EC1=(2799/7)+(−6276/7)u+320u²; 70-digit RJ .23469653145681188,B2 .22611466941223177,target .22851885825988036,R2 .311468746; known p1²/uniform/S20 verified. R_J/B2 P2 search negative: p2 min sampled RJ .2346965315/B2 .2261146694; 1200+150+100 vertices/mixtures/rays/w2 340 points no below-p2/no negative; slopes at p2 1.1038-1.557; SLSQP/Powell p2. New observation B1=Σz−target positive all250 P2 samples min .17877708; if prove B1≥0 on P2 implies RJ>0 but unproved; fails H/HxH so no global H argument; 199/199 segments concave-like unproved; vertex enumeration incomplete; no exact SOS/interval/concavity proof. Pod S n2 Handelman d3 85 cols,d4 893 cols sampled LP infeasible numerically; d4 Farkas rounded y/1000 independently verified on stored float A,b: b·y−.000182586,min A^Ty+1.256607e−8; exact interval/rational certification absent,d3 matrix unsaved; no actual Handelman certificate/no Q<0. Pod S SOS SDP assembled 2925×16250 (16250 gram vars,50 blocks25,nnz391950) NOT solved: no solver status/objective/eigenvalue/residual,gap null,certificate false; L numeric samples positive only. Pod S Q P2 baseline correction: w4 vertex support23 Q .159996678354 < p2 .161684456312 (by .00168778); w5 independently reconstructs, flagged lead baseline false and corrected; no Q<0; p2 first-order local feasible cone +1.697>0; Hessian negative on kerA finite-diff boundary; no global proof/lift. Pod E root present honest, w5 PTC PASS5/5; Pod S root absent cutoff18:31:50, workers+w5 pass true discrepancies flagged; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase23/pod_v_verify/c7-v-w4/submission.md
  - runs/phase23/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - exact p2 algebraic/per-point; P2 search no below RJ/B2; B1 sample positive only
  - n2 Handelman d3/d4 numeric infeasible no exact cert; SOS SDP not solved no cert; Q baseline p2 false due w4 vertex; no Q<0/global proof/no Theta
- **Exact checks / receipts:**
  - Read Pod E/S roots/workers; independent audit_n2_d4_farkas.out verifies stored A,b rounded Farkas; Q baseline w4 .159996678<p2 .161684456 w5 reconstructed; no Q<0; no exact SOS/Handelman certificate; no complete proof/no Theta; corridor unchanged.
- **Proof gaps:**
  - No global P2 RJ/B2 proof; B1≥0/concavity/vertex theorem unproved; no exact SOS/Handelman/interval certificate; SDP unsolved; Q≥0 global proof absent; no Q_H² alpha/code/theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase17-22; phase23 Pod E/S; my independent d4 Farkas receipt.

### P23-EXACT-P2-RJ-B2 — Exact/rational p2 in Q(u1) and R_J/B2 identities, vertices, optimization, p2 global minimality claims on P2.

- **Pod/source:** Pod E w1-w5, Pod S w1/w3/w4/w5, Pod V w1 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT ALGEBRAIC VALUES + NUMERIC MINIMA FOR P2; P2 MIN SAMPLED R_J/B2; GLOBAL OVER P2 OPEN; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** Exact/rational p2 in Q(u1) and R_J/B2 identities, vertices, optimization, p2 global minimality claims on P2.
- **Laws checked:**
  - exact
  - search
  - proof
- **Exact checks / receipts:**
  - exact p2 Q(u1): EC formulas, R_J.23469653145681188,B2.22611466941223177,R2.311468746; membership all49 exact
  - p2 min sampled RJ/B2; no below-p2/negative; w1 below_p2_RJ tolerance above exact p2 not real
  - no global proof/convexity/SOS; B1 positive P2 samples unproved
- **Proof gaps:**
  - no global P2 proof (concavity unproved, incomplete vertices, no SOS/interval); p2 exact local only; B1 route unproved
- **Prior-art note:**
  - algebraic field Q(u1), moment/Taylor bounds; internal Phase23
- **Notes:**
  - exact p2 Q(u1): EC formulas, R_J.23469653145681188,B2.22611466941223177,R2.311468746; membership all49 exact
  - p2 min sampled RJ/B2; no below-p2/negative; w1 below_p2_RJ tolerance above exact p2 not real
  - no global proof/convexity/SOS; B1 positive P2 samples unproved

### P23-P2-CERTIFICATES — Exact/SOS/Handelman/interval global certificate attempts on P2: LP matrices, Farkas duals, SDP status, concavity, vertex enumeration claims.

- **Pod/source:** Pod E w1/w3/w4/w5, Pod S w1/w2/w3/w5, Pod V w1 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/ARTIFACT AUDIT: NO EXACT/SOS/HANDELMAN/INTERVAL GLOBAL CERTIFICATE ON P2; HANDELMAN NUMERICAL SAMPLE FARKAS UNVERIFIED DUE MISSING MATRICES; W2 SDP PENDING; NO GLOBAL PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Exact/SOS/Handelman/interval global certificate attempts on P2: LP matrices, Farkas duals, SDP status, concavity, vertex enumeration claims.
- **Laws checked:**
  - handelman
  - sos
  - other
  - scope
- **Exact checks / receipts:**
  - Handelman d3 85 cols rank12 Farkas−.165119; d4 893 cols rank81 Farkas−.001371775; matrices absent signs not independently verified; floating only
  - w2 SOS SDP only A_sos.npz/Lcoeff.npy no result/Gram/status -> pending no certificate
  - concavity199/199 unproved; no SOS/Lasserre/B&B/exact global proof; no negative/Q<0
- **Proof gaps:**
  - matrices/results absent; floating signs not rigorous; concavity unproved; vertices incomplete; SDP pending; no counterexample
- **Prior-art note:**
  - Handelman/SOS/Farkas standard; internal Phase23
- **Notes:**
  - Handelman d3 85 cols rank12 Farkas−.165119; d4 893 cols rank81 Farkas−.001371775; matrices absent signs not independently verified; floating only
  - w2 SOS SDP only A_sos.npz/Lcoeff.npy no result/Gram/status -> pending no certificate
  - concavity199/199 unproved; no SOS/Lasserre/B&B/exact global proof; no negative/Q<0

### P23-Q-P2-BASELINE — Q_C0* baseline/minimum on P2 and p2 local/global claims.

- **Pod/source:** Pod S w3/w4/w5 + Pod V w1 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION: LOWEST SAMPLED Q ON P2 IS W4 SUPPORT23 VERTEX .159996678 < P2 .161684483, SO P2 NOT MIN Q; RFULL/RJ/B2 POSITIVE AND ABOVE P2 RJ/B2; NO Q<0/GLOBAL PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Q_C0* baseline/minimum on P2 and p2 local/global claims.
- **Laws checked:**
  - correction
  - local
  - scope
- **Exact checks / receipts:**
  - w4 support23 P2 vertex Q=.159996678354(C0w4)/.159996700(C0w3)<p2 .161684483225; Rfull.226431399>0; RJ.282407662,B2.257748344>p2; valid, saved npy
  - w3 missed it;300 verts Qmin.18145; p2 boundary Hessian24 negative but cone tangent+1.697 local only; no Q<0
  - p2 still min sampled RJ/B2; no global Q/R proof
- **Proof gaps:**
  - Q global minimum unproved; local first-order only; vertex enumeration incomplete; no SOS certificate; no counterexample Q<0
- **Prior-art note:**
  - Q tangent C0*; internal Pod S phase23
- **Notes:**
  - w4 support23 P2 vertex Q=.159996678354(C0w4)/.159996700(C0w3)<p2 .161684483225; Rfull.226431399>0; RJ.282407662,B2.257748344>p2; valid, saved npy
  - w3 missed it;300 verts Qmin.18145; p2 boundary Hessian24 negative but cone tangent+1.697 local only; no Q<0
  - p2 still min sampled RJ/B2; no global Q/R proof

### P23-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; B2 valid/K2 only R2; c_H stands/c_cap retracted; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; B2 valid/K2 only R2; c_H stands/c_cap retracted; no Pod T

### P23-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; below_p2_RJ tolerance; Q baseline vertex correction; missing matrices/SDP pending
  - binary npys/npz; local Hessian caveat; roots E present S absent; no Pod T
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; below_p2_RJ tolerance; Q baseline vertex correction; missing matrices/SDP pending
  - binary npys/npz; local Hessian caveat; roots E present S absent; no Pod T
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (17 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_p2_handelman/README.md`, `pod_s_spectral/w1_p2_handelman/outputs/summary.json`, `pod_s_spectral/w1_p2_handelman/submission.md`, `pod_s_spectral/w2_p2_sos_sdp/README.md`, `pod_s_spectral/w2_p2_sos_sdp/submission.md`, `pod_s_spectral/w3_p2_global/README.md`, `pod_s_spectral/w3_p2_global/submission.md`, `pod_s_spectral/w4_p2_lift_theory/README.md`, `pod_s_spectral/w4_p2_lift_theory/submission.md`, `pod_s_spectral/w5_phase23_audit/README.md`, `pod_s_spectral/w5_phase23_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE23_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase22.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase22.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase23_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase23_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase23_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


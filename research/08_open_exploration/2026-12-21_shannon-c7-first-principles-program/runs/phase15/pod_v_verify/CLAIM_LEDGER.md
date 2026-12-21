# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T22:37:30+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **25**. Canonical verdict classes: `OPEN`=2, `OVERCLAIM`=1, `PRIOR_ART`=4, `REFUTED`=9, `VALID_FRAGMENT`=9.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P15-CAL-01 — Phase-15 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase15 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase15/pod_v_verify/lead/outputs/pod_v_harness_p15.json
  - runs/phase15/pod_v_verify/lead/outputs/check_pod_l_constants_p15.json
  - runs/phase15/pod_v_verify/lead/outputs/check_msquad47_p15.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P15-STATE — Phase-15 starting state: sequential scalar collision R_phi positive all tested min+.15249066 at H u1 c=.05083022 but UNPROVED uniformly; R2 positive min+.081251 unproved; 1-C bound fails at H -.037884; per-coordinate obstruction; no R_phi<=0 counterexample; m4 Q_H^2 product225 best no code>=226 alpha in[225,299] open; alpha(Q_H^2)=21 finite carried; theta-tightness open; no Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-14 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-15 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-14 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Sequential full-row entropy/scalar collision: K_x(y)=p_y W_xy/m_n; q_i seven-symbol conditional rows; chain rule H(Y|X)=Σ_i E H(q_i); H(p)-L_n=H(Y|X)-nΛ_n ln(1/s)=Σ_i E H(q_i)-nΛ_n ln(1/s); C_i=Σq_i^2 in[1/7,1]; phi(C)=min Shannon entropy of seven-symbol distribution with collision C; H(q_i)>=phi(C_i)>= -ln C_i >=1-C_i; R_phi=Σ_i E phi(C_i)-nΛ_n ln(1/s); R2=Σ_i E[-ln C_i]-nΛ_n ln(1/s). Any uniform R_phi>=c n>0 => H-L>=c n => TRMI(c/ln theta)>0 => conditional Theta<theta; no unconditional. R_phi positive ALL tested; min +.15249066 at H n3 u1 (Ephi.60252771,target.45003705,EH.74407168,gap.29403464,loss.14154397,c=.05083022); H s=.6+.19729846; HxH n6+.30498133=2R(H); H^m=m*.15249066; p1+.32795693,p2+.43168535,p1^2+.65591386,p1^3+.98387080,p1⊗p2+.75964228,uniform n1/2/3+.73993289/+1.47986578/+2.21979867,p1^4+1.31182773,p1^5+1.639785,p1^6+1.967742,p2^2+.86337070,p2^3+1.295056,p1^2⊗p2+1.08759921,p1^2⊗p2^2+1.519285,S62+.40748063,S65 corrected+.43965000,p*+.48309750,S20+.35922273,S20^2+.71844545,BranchA+.32912720,Kperp n4+.94504581. w2 76 points all positive any_R<=0 false; w4 21 rows all positive; w1 19 rows; chain residual<=2e-15; R_phi additive tensors exactly; many s=.6 candidates local non-global KKT. NO R_phi<=0 counterexample; UNPROVED uniformly; no all-n proof. R2 positive tested min H u1+.08125121(c2=.02708374) but unproved; 1-C bound FAILS H R1=-.03788423 even though true Rphi+.152491. Per-coordinate obstruction: q_i support<=3,C_i>=1/3; g(p)=-ln(1-2p+2p^2)<p ln1/s for p>p*; H u1 levels2,3 deterministic adjacent C_i=1,phi=0 vs positive target, cost at level1 Ephi.602528; global cross-coordinate/prefix/KKT needed; pointwise proof impossible. Carried m4 Q_H^2 for G=Q_(1,1,2,3): G343v degree80 edges13720; alpha(G)=15 exact; product A×A225 zero-conflict all25200 pairs; H^2 lift order49 ->11025 words C7^8; targets226→11074,248→12152 not reached; no code>=226 found; theta(G^2)=theta(G)^2=299.548039152 => alpha(G^2)<=299; Schrijver theta'(G^2)=theta^2 no improvement; inertia43705/Hoffman20048 useless; row-fibre14798 cliques LP321.5625/MILP120s incumbent310 scalar not realizable/dual320 above225/299 not tight; exact alpha(G^2) in[225,299] OPEN; no product-optimality/theta-tightness proof; no>=300. m4 phase13 alpha valid (five exact, deg68 0112 in{14,15}); alpha(C7^4)=108 NOT exact/never upper authority108<=alpha<=112(Lean114); Phase12 B&B LB1/16 invalid true0; Phase11 rational lower m2>=.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e-5/3.11e-4/4.92e-4. Carried exact finite alpha(Q_H^2)=21 old Q3 (four independent kInfeasible; alpha(G')=20; no22-set); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family/no strict multiplicative upper below theta(Q); one-way implication only. True entropy gap/weakTRMI/collision/PZ open/unrefuted; CE positivity refuted Phase11; Fourier-width refuted all n; Gibbs dual upper-bound wrong direction; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard numeric E77_6,13,16,28,F567; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-15 focus: audit any sequential-entropy support/simple-bound proof or counterexample.
- **Evidence files:**
  - runs/phase14/pod_v_verify/PHASE14_VERIFICATION.md
  - PHASE14_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase14 open obligations carried; sequential R_phi uniform positivity unproved; Phase15 support/simple-bound proof or counterexample untested

### P15-RESULT-SUPPORT — Phase 15 support-size bound H(Y|X)>=E[L(a)] REFUTED (direction invalid; synthetic + exact global H×H n6 u1 counterexample: EH=1.488143365<EL=2.196964795, Sgap=1.296890701>actual gap .588069271); Sgap empirical only; root Pod E corrected/retracted; no uniform Λ bound; no proof; no Theta(C7) bound

- **Pod/source:** V audit/E correction  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED/OVERCLAIM (SUPPORT-SIZE BOUND H(Y|X)>=E[L(A)] INVALID DIRECTION; SYNTHETIC AND EXACT GLOBAL H×H N6 U1 COUNTEREXAMPLES; H−L>=SGAP FALSE AT H×H; SGAP EMPIRICAL POSITIVE DIAGNOSTIC ONLY; ΚΜ ALGEBRA HEURISTIC ONLY; NO UNIFORM Λ BOUND; POD E ROOT CORRECTED/RETRACTED) ; NO R_PHI COUNTEREXAMPLE; TRUE ENTROPY GAP OPEN; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-15 support-size/simple-bound audit (w1,w2,w3,w4,w5; Pod E root corrected17:34:49): claimed derivation H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a)>=E[L(a)] with L(a)=ln C(n,a)+a ln2 is INVALID. For fixed (x,a), Y is supported on C(n,a)2^a states, so H(Y|X,a)<=E[L(a)] (entropy maximized by uniform on support); this is an UPPER bound, not lower. Conditioning reduces entropy H(Y|X)>=H(Y|X,a), which gives no EL lower bound; both H(Y|X) and H(Y|X,a) can lie below EL. Synthetic general counterexample: X constant,n=3,a uniform on {0,1,2},Y deterministic distinct given a; H(Y|X)=ln3=1.098612289; L0=0,L1=ln6=1.791759469,L2=ln12=2.484906650; EL=(0+ln6+ln12)/3=1.425555373>H by+.326943084; H(Y|X,a)=0<=EL. ACTUAL exact global u1 minimizer counterexample: H×H n=6 (product of two H global minimizers is global at u1); H block q_a weights {0:.7452506789629328,3:.2547493210370672}; H×H convolution {0:.5553985744947124,3:.37970420893644097,6:.06489721656884674}; μ=E[a]=1.5284959262224,Λ=.254749321037; L(a)=ln C(6,a)+a ln2: L0=0,L3=ln20+3ln2=5.075174,L6=6ln2=4.158883 ⇒ E[L(a)]=2.196964794873605. H(Y|X)=2*EH(H)=2*.7440716823761693=1.4881433647523385. EH−EL=-.708821430121<0; E[L−H]=+.708821430121. Actual gap H−L=2*.2940346353704526=.5880692707409052. target=μln(1/u1)=.9000740940; Sgap=EL−target=1.2968907009 > actual gap .588069271 by+.7088214301. Therefore BOTH H(Y|X)>=EL and H−L>=Sgap are FALSE at an exact global minimizer. Sgap>=κμ (κ=ln2−ln(1/u1)=ln(2u1)=.104284574798) is valid algebra about heuristic Sgap only (L(a)>=a ln2, equality a∈{0,n}, s=u1); it cannot be transferred to H−L/EH. Any conditional TRMI/Theta chain via Sgap is broken. Sgap numeric diagnostics positive at tested q points (EH>=EL happens numerically there): min p1 n1 u1 +.0244143935 (EL.1622748911,μ=Λ.2341131806,target.1378604976; a-dist{.7658868194,.2341131806}); BranchA s=.6+.04192639; uniform n1/n3? n1+.0548586442,n2+.4553503134,n3+.9862990081; H u1+.0796992739 (EL.5297363209,μ.7642479631,Λ.2547493210,target.4500370470,EH.7440716824); Hdef s=.6+.1650061017; S20 s=.6+.18884449;p2+.1938273555;p1²+.2973971874;p1³+.6642005707;p1⊗p2+.5569739992;S62+.34361177;S65-original+.35872441 (w4 S65-search stale .35282904 wrong weights); p*+.38322823; H×H+.1.2968907009. w2 80 points any_Sgap_le0 False min p1; w4 23 positive; w1 28 rows. No negative Sgap found; empirical only. No uniform lower bound Λ_n>=Λ0>0 proved: known min Λ=p* n3 s=.6 .129620369 (μ=.3888611069); next n2 S20 s=.6 .1499043771,S62 .1682364756,S65 .17519844,p2² .1940341058,p1 .2341131806,H .2547493210,Hdef .3016759777,uniform .5260475418; u1-face min per n n1 .234113(p1),n2 .194034(p2),n3 .207394(p1⊗p2),n4 .194034(p2²); no face Λ→0; at s=1 codes can μ=0 (global outside window/endpoint); KKT/energy/qx/PZ/reverse envelope attempts no lower bound. Pod E w3 reported nonstationary n2 p EH=.4265532653<EL=.4339398422 (not independently verified by w5; w3 submission; consistent with direction error; actual global H×H already decisive). Pod E final PHASE15_RESULTS.md corrected17:34:49 headline "support-size step NOT a lower bound/INVALID", labels Sgap empirical diagnostic and retracts all bound wording; root BLOCKER/LEDGER/POD_REPORT updated; stale PHASE15_BRIEF pre-audit, earlier w1 README/w4 README/w5 PTC early support_bound_holds=True docs superseded and not to cite. No proof of entropy gap via Sgap; no certified-global R_phi<=0 counterexample; true gap/Rho/R2 open/unproved; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_v_verify/c7-v-w1/submission.json
  - runs/phase15/pod_v_verify/c7-v-w2/submission.json
  - runs/phase15/pod_v_verify/c7-v-w4/submission.json
  - runs/phase15/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w4/w5 synthetic n3 H=ln3=1.098612289<EL=1.425555373; exact global H×H n6 u1 EL=2.1969647949>EH=1.4881433648 diff-.7088214301; Sgap=1.2968907009>gap.5880692707; w5 probe support_bound_violations ['HxH_n6_u1']; root corrected17:34:49
  - Sgap diagnostics min+.0244143935 p1; H+.0796992739; no negative; min Λ .129620369 p*; no uniform Λ proof; Rphi/R2 valid positive tested unproved
- **Proof gaps:**
  - Support bound invalid/refuted; Sgap is not a lower bound; no uniform Λ0>0 proof; Rphi/R2 positivity unproved; true entropy gap/weak TRMI open no certified-global counterexample; no Theta(C7) bound

### P15-RESULT-RPHI — Phase 15 carried sequential full-row entropy R_phi/R2: valid lower bounds (φ minimum entropy), positive at all tested points min R_phi+.15249066 H u1 c=.05083022, R2 min+.08125121; NOT refuted by H×H counterexample (Rphi(H×H)=+.304981326, actual gap+.588069271); still UNPROVED uniformly; 1−C bound fails at H -.037884; per-coordinate obstruction; no Theta(C7) bound

- **Pod/source:** E/V carried Phase14  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID CARRIED LOWER BOUNDS (R_PHI/R2 POSITIVE ALL TESTED, MIN R_PHI+.15249066 H U1, R2+.08125121; RPHI(H×H)+.304981326 NOT REFUTED; H×H REFUTES ONLY SUPPORT EL BOUND) + OPEN UNPROVED UNIFORMLY; NO CERTIFIED-GLOBAL COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase15 carried validation of Phase14 sequential full-row entropy/scalar collision bounds (w1,w3,w4,w5; Pod E): R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s) is a VALID lower bound on H−L because φ(C) is the minimum entropy over distributions with collision C and H(q_i)>=φ(C_i) by definition; R2=Σ_i E[−ln C_i]−target valid via φ>=-ln C_i. Unlike support-size E[L(a)] (maximum entropy on a shell), these are genuine lower bounds. Phase14 results confirmed: R_phi positive ALL tested candidates (w2 76 points any_R<=0 False; w4 21 rows positive; w1 19 rows; pilot), min R_phi=+.15249066 at H n3 u1 (Ephi.60252771,target.45003705,EH.74407168,gap=.294034635,c=.05083022); H s=.6+.19729846; H×H n6+.30498133=2R(H); H^m=m*.15249066; p1+.32795693;p2+.43168535;p1²+.65591386;p1³+.98387080;p1⊗p2+.75964228;uniform n1/2/3+.73993289/+1.47986578/+2.21979867;p1⁴+1.31182773;p2²+.86337070;S62+.40748063;S65 corrected+.43965000;p*+.48309750;S20+.35922273;S20²+.71844545;BranchA+.32912720;Kperp n4+.94504581. Product/tensor additivity exact (q_{p⊗r}=q_p⊗q_r; C sequence concatenates; Rphi and R2 additive verified diffs~1e−15). R2 positive tested min H u1+.08125121(c2=.02708374) but unproved. 1−C bound FAILS H: R1=-.03788423 even though true Rphi+.152491. Per-coordinate obstruction: q_i support<=3,C_i>=1/3; g(p)<p ln1/s for p>p*; H u1 levels2,3 deterministic adjacent C_i=1,phi=0 vs positive target, cost at level1; global cross-coordinate/prefix/KKT needed. H×H n6 actual exact global u1 minimizer REFUTES support-size bound H(Y|X)>=EL but does NOT refute R_phi: R_phi(H×H)=+.304981326>0 and actual entropy gap H−L=.588069271>0; no R_phi<=0/R2<=0/true-gap counterexample found. R_phi/R2 positive empirically only, UNPROVED uniformly; no all-n proof; no TRMI/Theta promotion. True entropy gap/weakTRMI/collision/PZ open/unrefuted; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_v_verify/c7-v-w1/submission.json
  - runs/phase15/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - φ minimum entropy vs EL maximum entropy distinction; Rphi positive 76+21+pilot min H u1+.15249066; R2 min+.08125121; R1 H -.03788423; Rphi(H×H)=+.304981326, gap .588069271 unchanged; no counterexample
- **Proof gaps:**
  - Uniform R_phi>=c n>0 or R2>=c2 n>0 all window global minimizers UNPROVED; no all-n proof; 1−C bound fails at H; per-coordinate deterministic levels; no R_phi<=0 counterexample; no Theta(C7) bound

### P15-W1-REPRO — w1 phase15 final: support-size bound refuted synthetic and exact global H×H; Sgap empirical only; Rphi/R2 carried unproved; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID_FRAGMENT (SUPPORT-SIZE BOUND REFUTED SYNTHETIC + EXACT GLOBAL H×H; SGAP EMPIRICAL ONLY; RPHI/R2 CARRIED VALID POSITIVE TESTED UNPROVED; ALPHA(C7^4)=108 NOT USED); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase15 final: 99 files; ALL_PHASE15_SELFTESTS_PASSED, PHASE15_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 7b85953f138135901a723355b8800dbb86bf04e0692d534a479010559adbdaa6 (95 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108-112 Lean114. SUPPORT-SIZE BOUND REFUTED: own audit_support_bound_phase15.py outputs/support_bound_phase15_audit.json: correct H(Y|X,a)<=E[L(a)] UPPER bound (support<=C(n,a)2^a); conditioning H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a) gives no EL lower bound. Synthetic X constant,n3,a uniform{0,1,2},Y deterministic: H=ln3=1.098612<EL=1.425555. EXACT GLOBAL counterexample H×H n6 u1 (product of global H): q_a {0:.555398574,3:.379704209,6:.064897217}; μ=1.528495926; target.900074094; EL=2.196964795; EH=2*.744071682=1.488143365; EH−EL=-.708821430; Sgap=1.296890701 > actual gap H−L=2*.294034635=.588069271 ⇒ H−L>=Sgap FALSE at exact global minimizer. Pod E w5 independently support_bound_violations['HxH_n6_u1']; PHASE15_RESULTS corrected17:34:49 retracts all Sgap-bound wording labels empirical diagnostic. Sgap numeric positive tested (p1+.0244143935 min; H+.0796992739; H s=.6+.1650061017; p2+.1938273555; uniform n1/n2/n3+.0548586442/+.4553503134/+.9862990081; H×H+1.2968907009); Sgap>=κμ κ=.104284574798 valid algebra heuristic only; equality p1/H/uniform n1; no uniform Λ0 proof; min known Λ=.129620369 p* s=.6. Rphi positivity NOT refuted: H×H Rphi+.304981326>0; actual gap .588069271>0; Phase14 no Rφ<=0 tested; unproved uniformly. R2 min+.08125121 unproved; R1 H -.03788423; per-coordinate obstruction. Carried m4 Q_H² code claims unchanged: product225 best, no≥226, alpha(Q_H²)∈[225,299] open, theta²=299.548039152; no theta-tightness; alpha(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; B&B LB0 correction. Receipts support_bound_phase15_audit.json,phase15_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase15/pod_v_verify/c7-v-w1/submission.json
  - runs/phase15/pod_v_verify/c7-v-w1/README.md
  - runs/phase15/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash7b85953f...95 files; synthetic H=ln3<EL1.425555; exact global H×H EH1.488143365<EL2.196964795 diff-.7088214301; Sgap1.296890701>gap.588069271; Rphi(H×H)+.304981326 not refuted; root corrected

### P15-CORR-REGISTER — Phase-15 corrections register

- **Pod/source:** V (phase15 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/REFUTED SUPPORT BOUND (SYNTHETIC + EXACT GLOBAL H×H COUNTEREXAMPLE; SGAP EMPIRICAL ONLY; ROOT POD E CORRECTED/RETRACTED; R_PHI/R2 VALID POSITIVE TESTED UNPROVED; NO UNIFORM Λ; NO THETA(C7) BOUND; NO COMPLETE PROOF)  |  **Auditor:** lead
- **Claim:** Phase-15 corrections: (a) SUPPORT-SIZE BOUND H(Y|X)>=E[L(a)], L(a)=log C(n,a)+a ln2, INVALID/REFUTED. Correct fixed-(X,a) support size C(n,a)2^a gives H(Y|X,a)<=E[L(a)] upper bound, not lower; H(Y|X)>=H(Y|X,a) cannot yield EL lower bound. Synthetic counterexample n3 X constant,a uniform{0,1,2},Y deterministic given a: H=ln3=1.098612289<EL=1.425555373 by.326943084. Actual exact global u1 minimizer H×H n6 counterexample: q_a {0:.5553985745,3:.3797042089,6:.0648972166}; L0=0,L3=ln20+3ln2=5.075174,L6=6ln2=4.158883; EL=2.1969647949>EH=1.4881433648 diff-.7088214301; actual gap=.5880692707; Sgap=1.2968907009>gap by.7088214301. H−L>=Sgap FALSE at exact global minimizer; Sgap empirical diagnostic only, not a bound. Root Pod E initial PHASE15_RESULTS/BRIEF claimed Sgap positive/proof; corrected17:34:49 headline "support-size step NOT a lower bound", labels Sgap empirical only and retracts bound wording; root BLOCKER/LEDGER/POD_REPORT updated; w2/w5 verified; w4 final notes root corrected. Stale pre-audit PHASE15_BRIEF, earlier w1 README ("support bound proof verified"), w4 README (H−L>=Sgap), w5 PTC early support_bound_holds=True sections are superseded/not to cite; w1 final submission17:35:50 updated/withdraws. Pod E w3 reported nonstationary n2 p EH=.4265532653<EL=.4339398422 (not independently verified by w5; consistent with direction error; H×H actual global decisive). (b) Sgap values numeric correct/positive; min p1 n1 u1+.0244143935; H u1+.0796992739; H×H+1.2968907009; κ=ln(2u1)=.104284574798; Sgap>=κμ valid algebra about Sgap only (equality a∈{0,n},s=u1); no transfer to H−L. w4 S65-search stale weights .35282904 vs S65-original .35872441; root distinguishes; min p1 unaffected. (c) No uniform Λ lower bound proved; known min Λ=.129620369 p* n3 s=.6; next S20 .149904,S62 .168236,S65 .175198,p2² .194034,p1 .234113,H .254749,Hdef .301676,uniform .526048; u1-face min n1 .234113,n2 .194034,n3 .207394,n4 .194034; s=1 codes μ=0 outside window; no face Λ→0. (d) R_phi/R2 genuine valid lower bounds (φ minimum entropy) positive tested; R_phi(H×H)=+.304981326>0 and actual gap .588069271>0 NOT refuted by support counterexample; R2 min+.08125121; R1=1−C fails H −.03788423; per-coordinate obstruction carried; R_phi/R2 unproved uniformly; no true-gap counterexample. (e) Carried alpha(Q_H²)=21 oldQ3 finite; m4 phase13 alpha valid (five exact,0112∈{14,15}); m4 Q_H² product225 best/no≥226/alpha∈[225,299] open; alpha(C7^4)=108 NOT exact/never upper authority108-112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower m2>=.0908519569864053 valid weak; n2 global open; K1 gaps8.26e-5/3.11e-4/4.92e-4. H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open. (f) Phase15 dirs only Pod E/V; no Pod S/L/A/T phase15; Pod E root corrected/complete; no new Q_H² code claims phase15. pod_v w1/w3/w4/w5 submissions present; w2 submission absent at final ledger build (its audit results covered via messages/w1/w3/w4/w5; synthetic counterexample, 80-point diagnostics, root recheck). Binary hygiene flags Pod E earlier .npy maybe not central; no Pod V pycache. NO complete proof; corridor unchanged3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_v_verify/c7-v-w1/submission.json
  - runs/phase15/pod_v_verify/c7-v-w4/submission.json
  - runs/phase15/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - synthetic n3 and exact global H×H n6 u1 support counterexamples; Sgap values positive diagnostics; Rphi(H×H)+.304981326 not refuted; root corrected17:34:49; no uniform Λ; min Λ.129620369 p*

### P15-SUPPORT-BOUND-HYX-GE-EL-REFUTED — Support-size lower bound H(Y|X)≥E[L(a)], L=log C(n,a)+a ln2, is REFUTED: actual global minimizer H×H n=6 u1 has E[L]=2.19696479 > H(Y|X)=1.48814336; general counterexample X const,a uniform{0,1,2},Y deterministic gives ln3<E L; Sgap is NOT a lower bound

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** The Phase15 support-size lower-bound derivation `H(Y|X)≥E[L(a)]` with L(a)=log C(n,a)+a ln2 is **REFUTED**. For fixed (X,a), Y lies in at most C(n,a)2^a states ⇒ entropy is at most E[L(a)] (H(Y|X,a)≤E L), not at least; H(Y|X)=H(Y|X,a)+H(a|X)≥H(Y|X,a) gives no EL lower bound. **Actual global-minimizer counterexample (w5; independently verified my receipt outputs/173):** H×H n=6 at u1 is global product; H block q_a {0:.7452506789629328,3:.2547493210370672}; H×H convolution q_a {0:.5553985744947124,3:.37970420893644097,6:.06489721656884674}; μ=1.5284959262224,Λ=.254749321037; L(3)=ln C(6,3)+3ln2=ln160=5.075173815, L(6)=6ln2=4.158883083; **E[L]=2.196964794873605**; actual **H(Y|X)=2*.7440716823761693=1.4881433647523385**; excess EL−HYX=+.708821430121>0. Support bound fails on a certified global minimizer. Sgap at H×H=2.19696479−target .90007409=+1.29689070, while actual gap H−L=+.58806927; **Sgap is NOT a lower bound on H−L**. General counterexample (Pod V/lead): n=3,X constant,a=a(X,Y) uniform {0,1,2},Y deterministic distinct given a: H(Y|X)=ln3=1.098612288668 < E L=(0+ln6+ln12)/3=1.425555373005 by .326943084; H(Y|X,a)=0≤EL. w3 random nonstationary n2 p: H(Y|X)=.426553265<EL=.433939842. Root docs corrected direction/retracted Sgap bound (honest), but root does not explicitly cite H×H actual refutation and w1 README/submission stale. Violation refutes support-bound route only; true entropy gap/TRMI NOT refuted (H×H actual gap .58806927>0). No uniform proof/no certified-global counterexample to true floors; no complete proof Θ(C7); corridor unchanged.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_e_entropy/LEDGER.md
  - runs/phase15/pod_e_entropy/BLOCKER.md
  - runs/phase15/pod_e_entropy/members/c7-e-w5/README.md
  - runs/phase15/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase15_report.txt
  - runs/phase15/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - support of Y|(x,a): choose a adjacent coords C(n,a) and signs2^a; entropy of distribution on N states ≤lnN ⇒ H(Y|X,a)≤E L(a) upper, not lower
  - H(Y|X)≥H(Y|X,a) but both can be below E L; general counterexample verified
  - H×H q factorizes; HYX=2HYX(H); q_a convolution; EL computed exact from q_a; EL>HYX actual; Sgap>gap; support bound false at global minimizer
- **Exact checks / receipts:**
  - MY receipt173: HxH q_a {0:.5553985744947124,3:.37970420893644097,6:.06489721656884674}, EL=2.196964794873605, HYX=1.4881433647523385, EL−HYX=.708821430121; Sgap1.29689070>gap .58806927
  - MY receipt172: n3 counterexample EL=(0+ln6+ln12)/3=1.425555373005, HYX=ln3=1.098612288668, diff .326943084337; H(Y|X,a)=0
  - w5 report: support_bound_violations_among_candidates ['HxH_n6_u1']; w5 README details; w3 nonstationary p n2 HYX .426553<EL .433940; root corrected docs
- **Proof gaps:**
  - Support lower-bound route invalid/refuted at global H×H n6 and generally; Sgap empirical only. True entropy gap/TRMI not refuted; no proof.
- **Prior-art note:**
  - Phase15 Pod V audit; w5; w3
- **Notes:**
  - Actual global counterexample H×H n6: EL2.19696479>HYX1.48814336. Sgap>gap; not a bound.

### P15-EMPIRICAL-SGAP-VALUES-DIAGNOSTIC — Sgap=E L(a)−μln(1/s) values are positive diagnostics only at tested candidates: min p1 n1 .0244143935; H u1 .07969927; S62 .34361177; S65 .35872441; p* .38322823; w2 80/w4 23/w1 27 all positive; not lower bounds; κμ algebra only about Sgap

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Sgap values (empirical diagnostic only, NOT lower bounds on H−L): min p1 n1 u1 +.0244143935 (EL=.1622748911,μ=Λ=.2341131806,target .1378604976; equality κμ); BranchA s=.6 +.0419263880; uniform n1 +.0548586442; H u1 +.0796992739 (EL=.5297363209,μ=.7642479631,target .4500370470); Hdef .6 +.1650061017; n2 S20 .6 +.1888444863; p2 +.1938273555; S62 +.3436117718; S65-original +.3587244095; S65-search +.35282904; p* +.3832282313; uniform n2 +.4553503134,n3 +.9862990081; p1² .2973971874,p1³ .6642005707,p1⊗p2 .556974; w2 80 points any_Sgap_le_0=False; w4 23/w1 27 positive. `L(a)≥a ln2` ⇒ `E L≥μln2` ⇒ `Sgap≥μ(ln2−ln1/s)≥μ(ln2−ln1/u1)=κμ`, κ=ln2−ln1/u1=ln(2u1)=.10428457479826563; equality iff a∈{0,n} a.s. and s=u1 (or μ=0). This is algebra about Sgap only; because EL may exceed H(Y|X) (H×H), Sgap≥κμ does NOT bound H−L. At tested candidates EH≥EL holds except H×H actual global where EL−EH=.7088; so no universal EL≤EH either. Sgap positivity no proof/gap. Root/w1/w2/w4/w5 empirical tables agree; my receipt171 reproduces p1 .0244143935,H .0796992739,uniform etc.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_e_entropy/LEDGER.md
  - runs/phase15/pod_e_entropy/BLOCKER.md
  - runs/phase15/pod_e_entropy/members/c7-e-w1/outputs/support_bound.json
  - runs/phase15/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase15/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - Sgap definition E L−μln1/s; EL≥μln2 since L≥a ln2; s≥u1 ⇒ κμ lower bound on Sgap only; equality a∈{0,n},s=u1
  - Sgap not H−L lower bound (H×H counterexample); empirical values diagnostics only
  - w2 80/w4 23/w1 27 rows all positive; no negative Sgap found
- **Exact checks / receipts:**
  - MY receipt171: p1 EL.1622748911,target.1378604976,Sgap.0244143935; H EL.5297363209,target.4500370470,Sgap.0796992739; p2 .1938273555; uniform n1 .0548586442; κ .10428457479826563
  - root values p* .38322823,S62 .34361177,S65 .35872441; w2/w4/w1 tables; w5 report sgap.lead_values PASS, HxH violation
  - H×H Sgap1.29689>gap.58806927 (receipt173); not bound
- **Proof gaps:**
  - Empirical diagnostics only; Sgap not lower bound; no uniform proof; no certified-global true-gap counterexample.
- **Prior-art note:**
  - Phase15 w1/w2/w4/w5
- **Notes:**
  - Values positive but H×H EL>HYX; Sgap diagnostic only.

### P15-EMPIRICAL-LAMBDA-MU-NO-LOWER-BOUND — μ=nΛ empirical values: min known Λ=.129620369 at p* n3 s=.6; next S20 .14990438,S62 .16823648,S65 .17519844,p2² .19403411,p1 .234113,H .254749; no uniform Λ≥Λ0>0 proved; s=1 codes Λ=0 outside window; even uniform Λ0 would not repair invalid Sgap step

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Empirical μ=nΛ=E_q[a] values: min known Λ p* n3 s=.6 .12962036898 (μ=.3888611069), then n2 S20 .6 .1499043771 (μ=.2998087542), S62 .1682364756 (μ=.5047094268), S65 original .1751984408 (μ=.5255953225), p2² .1940341058, p2 n2 .1940341058, p1 .2341131806, S65-search .174668? (w4), H u1 .2547493210 (μ=.7642479631), Hdef .6 .301676 (μ=.905028), uniform u1 .5260475418 (μ=n*.5260475), p1⊗p2 .2073937974, n4 products .194034; u1-face sampled min per n n1 .234113,n2 .194034,n3 .207394(p1⊗p2),n4 .194034(p2²); w2 80 no Λ→0. **No uniform lower bound Λ_n≥Λ0>0 for all window global minimizers proved.** s=1 independent codes have μ=Λ=0 (Sgap=0,H−L=0?) outside window; any bound must use window/global minimality/non-crystallinity, none obtained. Even if some uniform Λ0>0 were proved, the invalid EL≤HY step prevents Sgap≥κμ from yielding H−L≥c n; only diagnostic Sgap≥κΛ0 n would follow. Reverse envelope attempts cancel linear terms/no lower bound; w3 records obstructions. No negative/tiny Λ witness in window tested; no certified counterexample to true gap.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_e_entropy/LEDGER.md
  - runs/phase15/pod_e_entropy/BLOCKER.md
  - runs/phase15/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase15/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - μ=E_q[a]=s m'/m envelope first derivative valid; Λ=μ/n; empirical tables q_a from p; no lower bound proof
  - s=1 codes global have a=0 under q? μ=0,Sgap=0 outside window; window restriction essential
  - uniform Λ0 would bound only Sgap heuristic; invalid support bound step still blocks H−L; root explicitly retracts Sgap as bound
- **Exact checks / receipts:**
  - root/w1/w4 values: p* μ=.3888611069,Λ=.129620369; S20 μ=.2998087542,Λ=.149904377; S62 μ=.5047094268,Λ=.1682364756; S65 μ=.5255953225,Λ=.1751984408; H μ=.7642479631,Λ=.254749321; uniform μ=1.5781426254,Λ=.5260475418
  - w2 any_Sgap_le_0=False, no Λ→0; w3 explores KKT/energy/qx/PZ/reverse envelope no lower bound; root says no uniform Λ proof
  - κ=.104284574798; κ*(.129620369)=.01352 diagnostic only
- **Proof gaps:**
  - No uniform lower bound on Λ/μ proved; min empirical .12962 not theorem; even uniform Λ would not repair Sgap→H−L; no counterexample in window.
- **Prior-art note:**
  - Phase15 w1/w2/w3/w4
- **Notes:**
  - Λ lower bound missing; empirical min p*.

### P15-VALID-BOUNDS-REMAIN-PHASE14-RPHI-R2 — Only valid entropy lower bounds remain Phase14 chain H−L≥Rφ/R2 from H(q_i)≥φ(C_i)≥−lnC_i; positive empirically min Rφ .15249066/R2 .08125121 at H u1; unproved uniformly; support heuristic produced no valid new bound; no proof Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** With support-size route dead, valid lower bounds remain those of Phase14: chain rule H(Y|X)=Σ_i E H(q_i)=H−L+nΛln1/s exact; q_i 7-symbol conditional rows support≤3; C_i=Σq_i²; φ(C)=min entropy given collision C exact enumeration; H(q_i)≥φ(C_i)≥−ln C_i; thus **H−L≥Rφ=ΣEφ(C_i)−nΛln1/s≥R2=ΣE[−lnC_i]−nΛln1/s** valid. Tested positive min Rφ +.152490663 H u1 (c=.05083022), min R2 +.08125121 (c₂=.02708374); H×H Rφ+.30498132=2H; products additive; S62 .40748063,S65 .43965000,p* .48309750; no Rφ≤0/R2≤0 found. Uniform proof Rφ≥cn/R2≥c2 n missing/unproved; pointwise per-coordinate impossible (C_i can1 deterministic rows); simple 1−C fails at H by −.037884. No new valid lower bound on H(Y|X) via support size; no certified-global counterexample to true entropy gap/TRMI. Conditional only: Rφ≥cn⇒nΔ≥cn⇒Δ≥c⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved. Root correctly says no uniform proof/counterexample; corridor unchanged; global K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global open.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase15/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - Phase14 chain/φ verified independently receipt151; φ exact min; H(q_i)≥φ(C_i) valid; Rφ≤H−L; R2≤Rφ≤H−L
  - Rφ/R2 positivity observed only; uniform proof unproved; no implication from Sgap heuristic
  - conditional TRMI integration phase7 conditional only; no unconditional Theta
- **Exact checks / receipts:**
  - my Phase14 receipt151 min Rφ .152490663 H; R2 min .08125121; E_C H [.587847,1,1]; 1−C margin−.037884
  - root Phase15 §3 states Rφ/R2 valid unproved; w5 report says no unconditional entropy-gap proof accepted; no certified-global counterexample
  - K1 constants unchanged
- **Proof gaps:**
  - Rφ/R2 uniformly unproved; no valid new lower bound this phase; no certified-global counterexample; no complete proof Θ.
- **Prior-art note:**
  - Phase14 receipt; phase7 conditional
- **Notes:**
  - Valid bounds remain phase14 but unproved uniform.

### P15-ROOT-DOCS-CORRECTED-STALE-W1 — Root Pod E initially overclaimed support lower bound; corrected LEDGER/BLOCKER/POD_REPORT/RESULTS now retract Sgap as bound and honest; residual: root omits explicit global H×H refutation, w1 README/submission still stale claiming proved, w5 report p1^4 typo; w3/w5 corrected; no complete proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root docs audit: original PHASE15_RESULTS claimed `H(Y|X)≥E[L(a)]` and `H−L≥Sgap`; after Pod V audit root LEDGER/BLOCKER/POD_REPORT/PHASE15_RESULTS updated to **retract** support-size lower bound, call Sgap empirical diagnostic only, state H(Y|X,a)≤E L upper, give general Pod V counterexample ln3<EL, and say no uniform proof/no certified-global counterexample to true gap; honest overall. Residual doc issues: (i) root PHASE15_RESULTS correction does not cite the actual global minimizer counterexample H×H n6 (EL2.19696479>HYX1.48814336) found by w5/my receipt173; it only gives general X-constant counterexample; should headline support bound REFUTED at global H×H. (ii) **w1 README (17:33:52) and submission (17:34:02) STILL stale: 'Support bound proof verified ... H(Y|X)≥...≥E L(a); H−L≥Sgap', claim 27 rows support bound; root says w2/w4/w1 tables diagnostics only but does not flag w1 docs as retracted; w1 files must be corrected/superseded.** (iii) w5 README/report correctly refutes at H×H; w5 report audit line also says 'FALSE generally and at HxH n6/p1^4' but list support_bound_violations=['HxH_n6_u1']; p1^4 actually passes EL1.63245<HY1.86495; p1^4 mention is typo/inconsistent, README correct; only H×H among tested violates. (iv) w3 README corrected with nonstationary n2 counterexample HYX.426553<EL.433940; w5 external PASS6/6; root says w3/w5 docs present corrected. (v) root empirical values/H×H/PASS etc match my receipts171/172/173; no proof overclaim remains in root after correction; w1 stale worker overclaim remains. No complete proof Θ(C7); corridor unchanged.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_e_entropy/LEDGER.md
  - runs/phase15/pod_e_entropy/BLOCKER.md
  - runs/phase15/pod_e_entropy/POD_REPORT.md
  - runs/phase15/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase15/pod_e_entropy/members/c7-e-w1/submission.json
  - runs/phase15/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - root corrected direction: support gives upper not lower; Sgap empirical only; no bound; no unconditional Theta
  - w1 stale docs still assert invalid proof; root should explicitly retract/supersede
  - w5 H×H actual global counterexample verified independently; p1^4 passes EL≤HY; only H×H among candidates violates
- **Exact checks / receipts:**
  - MY receipt172 general counterexample; receipt173 H×H EL2.196964794873605>HYX1.4881433647523385; receipt171 Sgap values
  - LEDGER X1 invalid/retracted, E1 empirical only, A1 corrected; BLOCKER/POD_REPORT corrected; root PHASE15 grep INVALID/empirical/retract
  - w1 current grep still 'Support bound proof verified'; w5 report support_bound_violations ['HxH_n6_u1'], typo p1^4 mention; w3 README corrected nonstationary counterexample
- **Proof gaps:**
  - Root corrected honest; residual: missing H×H global counterexample headline, w1 stale overclaim, w5 p1^4 typo; no uniform proof; no true-gap counterexample; no Θ proof.
- **Prior-art note:**
  - Pod E phase15 roots/w1/w3/w5; Pod V audit
- **Notes:**
  - Initial root overclaim retracted; w1 README/submission still stale; H×H actual global refutation.

### P15-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform proof of true entropy gap/weak TRMI/Rφ/R2/Λ; no certified-global true-gap counterexample; prior conditional bounds/refutations/finite alpha closures unchanged; corridor unchanged; never use α(C7^4)=108 upper

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase15; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥c n, weak TRMI(β>0), Rφ/R2 uniformly positive, uniform Λ≥Λ0>0 all unproved; no certified-global counterexample to true gap (H×H is counterexample only to support-size inequality; its actual gap .58806927>0). Prior: phase14 chain/φ valid and Rφ/R2 positive tested but unproved uniform; phase11 CE binary target refuted (uniform u1 n≥2/H^k; true gap open); phase12 Fourier-width refuted/Gibbs dual upper-bound direction; phase13 direct finite m4 α closures; α(C7^4)=108 upper RETRACTED only108≤α≤112 (Lean114); phase7 conditional TRMI→Θ<θ bounds (1/16→3.3141480544,1/32→3.3161364819,.09→3.3121615592,β0→3.3127793430,.005→3.3174837906 conditional only); K1 n=2 exact lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; no unconditional Θ; no finite-only promotion.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_e_entropy/LEDGER.md
  - runs/phase15/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - no valid uniform lower bound beyond phase14 Rφ/R2 unproved; no Sgap bound; no Θ proof
  - prior conditional only; α(C7^4)=108 never upper (retracted)
  - corridor unchanged
- **Exact checks / receipts:**
  - root corrected docs explicit no uniform proof/no certified-global counterexample; w5 PASS6/6; K1 constants unchanged; α(C7^4) authority108..112 Lean114
  - my receipts171/172/173
- **Proof gaps:**
  - True entropy gap/weak TRMI/Rφ/R2 uniform openness; support route dead; no complete proof Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–14; Pod V audit
- **Notes:**
  - No solution.

### P15-E1 — Support-size bound H(Y|X)>=E[L(a)], L(a)=log C(n,a)+a ln2; Sgap=E L-μln(1/s)<=gap; Sgap>=κμ; uniform Lambda lower bound would prove gap.

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED SUPPORT BOUND / OVERCLAIM CORRECTED IN ROOT BLOCKER  |  **Auditor:** c7-v-w3
- **Claim:** Support-size bound H(Y|X)>=E[L(a)], L(a)=log C(n,a)+a ln2; Sgap=E L-μln(1/s)<=gap; Sgap>=κμ; uniform Lambda lower bound would prove gap.

### P15-E2 — Sgap and Lambda empirical values positive across tested candidates; min Sgap p1 .024414; min Lambda p* .129620; no negative/tiny; no uniform Lambda0 proof.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID DIAGNOSTIC / NOT A BOUND (LAMBDA LOWER BOUND OPEN)  |  **Auditor:** c7-v-w3
- **Claim:** Sgap and Lambda empirical values positive across tested candidates; min Sgap p1 .024414; min Lambda p* .129620; no negative/tiny; no uniform Lambda0 proof.

### P15-E3 — R_phi and R2 valid candidate-level lower bounds; R_phi min+.15249066,R2 min+.08125121 at H u1; simple1−C fails at H; no uniform proof/counterexample.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CANDIDATE-LEVEL / UNIFORM PROOF OPEN  |  **Auditor:** c7-v-w3
- **Claim:** R_phi and R2 valid candidate-level lower bounds; R_phi min+.15249066,R2 min+.08125121 at H u1; simple1−C fails at H; no uniform proof/counterexample.

### P15-E4 — Any phase15 Pod S/L or m4 Q_H² code update/theta inference.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** ABSENT/NONE; CARRIED OPEN [225,299]  |  **Auditor:** c7-v-w3
- **Claim:** Any phase15 Pod S/L or m4 Q_H² code update/theta inference.

### V15-01 — REFUTED proposed support-size lower bound H(Y|X)>=E[L(a)], L(a)=log C(n,a)+a ln2. Direction error: H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a) is true, but fixed-(X,a) support size C(n,a)2^a gives H(Y|X,a)<=E[L(a)] (uniform on support maximizes entropy), an UPPER bound, not lower; so H(Y|X)>=E L(a) does not follow. Explicit synthetic counterexample n=3: X constant, a uniform on {0,1,2}, Y deterministic distinct by a; E L=(0+ln6+ln12)/3=1.425555373 > H(Y|X)=ln3=1.098612289 (gap.326943084); H(Y|X,a)=0. Stronger actual global-minimizer counterexample: H⊗H n6 at u1 (product of global H minimizers hence global at u1); a distribution {0:.5553985745,3:.3797042089,6:.0648972166}; E L=2.1969647949 but H(Y|X)=2*.7440716824=1.4881433648; E L exceeds H(Y|X) by .70882143. Sgap=E L−μln1/s=1.29689070 is NOT lower bound on actual gap H−L=.58806927. Thus Sgap is empirical diagnostic only, not proof; κμ algebra valid only for heuristic quantity; equality a∈{0,n},s=u1. Independently verified audit_support_bound.out; Pod V w1/w2 and w5 match (w5 probe also HxH violation).

- **Pod/source:** V/E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED SUPPORT-SIZE BOUND H(Y|X)>=E L(A); SYNTHETIC+ACTUAL GLOBAL-MINIMIZER HXH COUNTEREXAMPLES; SGAP EMPIRICAL ONLY NOT A LOWER BOUND; ΚΜ HEURISTIC-ONLY  |  **Auditor:** c7-v-w4
- **Claim:** REFUTED proposed support-size lower bound H(Y|X)>=E[L(a)], L(a)=log C(n,a)+a ln2. Direction error: H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a) is true, but fixed-(X,a) support size C(n,a)2^a gives H(Y|X,a)<=E[L(a)] (uniform on support maximizes entropy), an UPPER bound, not lower; so H(Y|X)>=E L(a) does not follow. Explicit synthetic counterexample n=3: X constant, a uniform on {0,1,2}, Y deterministic distinct by a; E L=(0+ln6+ln12)/3=1.425555373 > H(Y|X)=ln3=1.098612289 (gap.326943084); H(Y|X,a)=0. Stronger actual global-minimizer counterexample: H⊗H n6 at u1 (product of global H minimizers hence global at u1); a distribution {0:.5553985745,3:.3797042089,6:.0648972166}; E L=2.1969647949 but H(Y|X)=2*.7440716824=1.4881433648; E L exceeds H(Y|X) by .70882143. Sgap=E L−μln1/s=1.29689070 is NOT lower bound on actual gap H−L=.58806927. Thus Sgap is empirical diagnostic only, not proof; κμ algebra valid only for heuristic quantity; equality a∈{0,n},s=u1. Independently verified audit_support_bound.out; Pod V w1/w2 and w5 match (w5 probe also HxH violation).
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md §0
  - runs/phase15/pod_v_verify/c7-v-w1/outputs/support_bound_phase15_audit.txt
  - runs/phase15/pod_v_verify/c7-v-w1/outputs/support_bound_phase15_audit.json
  - runs/phase15/pod_v_verify/c7-v-w2/outputs/172_support_bound_counterexample.txt
  - runs/phase15/pod_v_verify/c7-v-w4/outputs/audit_support_bound.out
- **Laws checked:**
  - H(Y|X)=H(Y|X,a)+H(a|X)>=H(Y|X,a); entropy on support≤log size => H(Y|X,a)<=E L(a), opposite needed direction
  - synthetic X const,a uniform,Y deterministic: H(Y|X)=ln3<E L=1.425555
  - HxH product global at u1; H(Y|X) additive 2*.74407168=1.48814; E L from a dist 2.19696; Sgap>actual gap
- **Exact checks / receipts:**
  - audit_support_bound.out independently computes synthetic L [0,ln6,ln12,ln24?], E L1.425555373, Hln3 1.098612289; HxH a dist product {0:.55539857,3:.37970421,6:.06489722}, E L2.196964795, HYX1.488143365, EL-H .70882143, Sgap1.296890701 vs actual gap.588069271. Matches w1/w2/w5/root correction. Valid refutation.
- **Proof gaps:**
  - Support-size route dead; valid Rphi/R2 remain unproved; no uniform Lambda lower bound; no new proof/counterexample to Rphi.
- **Prior-art note:**
  - Phase15 brief/lead suggestion; Pod V w1/w2/w5 audit; root retraction.

### V15-02 — Root overclaim/status audit: Pod E final root PHASE15_RESULTS.md/json (17:34:49) already CORRECTED/retracted: headline 'support-size step INVALID', Sgap empirical only not bound, all Phase-15 'Sgap is lower bound' wording retracted; valid remaining only Phase14 Rphi/R2 positive tested unproved; no uniform Lambda lower bound; no certified counterexample; no Theta. So final root is honest/no remaining overclaim. HOWEVER stale docs remain: PHASE15_BRIEF still states invalid derivation H(Y|X)>=H(Y|X,a)>=E[L(a)] (written before audit); w1 README says 'Support bound proof verified' and H−L>=Sgap; w4 README says H−L>=Sgap; w5 ptc report early sections label support_bound_holds True/EL<=HY for many and only later HxH violation; these must not be cited; root/JSON supersede. Ledger entry should record correction. No Pod S/L/A phase15 dirs; only Pod E/Pod V present. Pod V w1 weak_trmi_linear_K/conditional audits are prior Phase7/13 results only (linear K rate<=1/3, R>=.0817266, conditional beta bounds), no new proof/counterexample/Theta; support_bound audit new. No Q_H² new claims phase15; phase14 status carried (product225 best, no code≥226, alpha(G²)∈[225,299] open, theta' no improvement).

- **Pod/source:** E/V  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** FINAL ROOT VALID CORRECTION/NO REMAINING ROOT OVERCLAIM; STALE BRIEF/W1/W4/W5 SECTIONS OVERCLAIM SUPPORT BOUND MUST BE IGNORED; RECORD CORRECTION IN LEDGER; NO NEW Q_H²/THETA  |  **Auditor:** c7-v-w4
- **Claim:** Root overclaim/status audit: Pod E final root PHASE15_RESULTS.md/json (17:34:49) already CORRECTED/retracted: headline 'support-size step INVALID', Sgap empirical only not bound, all Phase-15 'Sgap is lower bound' wording retracted; valid remaining only Phase14 Rphi/R2 positive tested unproved; no uniform Lambda lower bound; no certified counterexample; no Theta. So final root is honest/no remaining overclaim. HOWEVER stale docs remain: PHASE15_BRIEF still states invalid derivation H(Y|X)>=H(Y|X,a)>=E[L(a)] (written before audit); w1 README says 'Support bound proof verified' and H−L>=Sgap; w4 README says H−L>=Sgap; w5 ptc report early sections label support_bound_holds True/EL<=HY for many and only later HxH violation; these must not be cited; root/JSON supersede. Ledger entry should record correction. No Pod S/L/A phase15 dirs; only Pod E/Pod V present. Pod V w1 weak_trmi_linear_K/conditional audits are prior Phase7/13 results only (linear K rate<=1/3, R>=.0817266, conditional beta bounds), no new proof/counterexample/Theta; support_bound audit new. No Q_H² new claims phase15; phase14 status carried (product225 best, no code≥226, alpha(G²)∈[225,299] open, theta' no improvement).
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.json
  - runs/phase15/pod_e_entropy/PHASE15_BRIEF.md
  - runs/phase15/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase15/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase15/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase15_report.txt
- **Laws checked:**
  - final root vs stale brief/worker docs; retraction applies to final root
  - no non-Pod-E research pods beyond Pod V verification; no new Q_H² claims
- **Exact checks / receipts:**
  - Read root md/json correction fields; w1/w4 READMEs and brief still contain invalid claim; w5 report contradictory; root retracts. audit_support_bound.out verifies counterexample. Pod V w1 linear/conditional outputs match prior. No new proof/Theta.
- **Proof gaps:**
  - Support-bound proof dead; Rphi/R2 unproved; stale worker docs; no Theta.
- **Prior-art note:**
  - Pod E phase15; Pod V audit.

### V15-03 — Empirical Sgap/Λ diagnostics only (NOT bounds): Sgap=E[L(a)]−μln1/s positive at all tested candidates; min p1 n1 u1 +.0244143935 (E L=.16227489,μ=Λ=.23411318,target.13786050,a dist {0:.765887,1:.234113}); BranchA s=.6 +.04192639; uniform n1 +.05485864; H u1 +.07969927 (E L=.52973632,μ=.76424796,Λ=.25474932,target.45003705); Hdef s=.6 +.16500610; n2 S20 +.18884449; p2 +.19382736; S62 +.34361177; S65-original +.35872441; p* +.38322823; uniform n2/n3 +.45535031/.98629901. w2 80/w4 23/w1 27 rows all positive Sgap>0. κ=ln(2u1)=.1042845748; algebra Sgap=E L−μln1/s≥μln2−μln1/s=μln(2s)≥κμ is valid for heuristic quantity only; equality iff a∈{0,n} a.s. and s=u1. Min known Λ=.129620369 at p* n3 s=.6; next S20 .149904,S62 .168236,S65 .175198; no uniform Λ0>0 proved; s=1 codes Λ=0 global outside window. Sgap must not be used as lower bound; no proof.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EMPIRICAL DIAGNOSTICS ONLY: SGAP POSITIVE TESTED MIN .024414; ΚΜ ALGEBRA HEURISTIC; MIN Λ .129620; NO UNIFORM Λ PROOF; NOT A LOWER BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Empirical Sgap/Λ diagnostics only (NOT bounds): Sgap=E[L(a)]−μln1/s positive at all tested candidates; min p1 n1 u1 +.0244143935 (E L=.16227489,μ=Λ=.23411318,target.13786050,a dist {0:.765887,1:.234113}); BranchA s=.6 +.04192639; uniform n1 +.05485864; H u1 +.07969927 (E L=.52973632,μ=.76424796,Λ=.25474932,target.45003705); Hdef s=.6 +.16500610; n2 S20 +.18884449; p2 +.19382736; S62 +.34361177; S65-original +.35872441; p* +.38322823; uniform n2/n3 +.45535031/.98629901. w2 80/w4 23/w1 27 rows all positive Sgap>0. κ=ln(2u1)=.1042845748; algebra Sgap=E L−μln1/s≥μln2−μln1/s=μln(2s)≥κμ is valid for heuristic quantity only; equality iff a∈{0,n} a.s. and s=u1. Min known Λ=.129620369 at p* n3 s=.6; next S20 .149904,S62 .168236,S65 .175198; no uniform Λ0>0 proved; s=1 codes Λ=0 global outside window. Sgap must not be used as lower bound; no proof.
- **Evidence files:**
  - runs/phase15/pod_e_entropy/PHASE15_RESULTS.md §1,§2
  - runs/phase15/pod_e_entropy/members/c7-e-w4/outputs/sgap_table.json
  - runs/phase15/pod_e_entropy/members/c7-e-w1/README.md
- **Laws checked:**
  - L(a)≥a ln2; Sgap≥μln(2s)≥κμ algebra; equality conditions
  - empirical values only; no lower bound H(Y|X)>=Sgap
- **Exact checks / receipts:**
  - Read root §1/§2 and w4 sgap table; values consistent with w1 support audit for p1/H etc. w1 support audit computed Sgap p1 .024414,H .079699; root lists. Valid diagnostics only; no bound.
- **Proof gaps:**
  - No uniform Λ lower bound; Sgap not lower bound; Rphi/R2 unproved; no Theta.
- **Prior-art note:**
  - Phase15 Pod E w1/w2/w4; Pod V audit.

### V15-04 — Pod V phase15 other audits: refreshed calibration anchors valid prior; weak_trmi_linear_K_audit reports linear hit-property K rate<=1/3, R>=((2/3)ln7−lnθ)/lnθ=.081726557>1/16, ratio→0 impossible within linear K; conditional beta audit reproduces Phase7 bounds (beta1/8 3.3093664483, 1/16 3.314147? etc) conditional only. These are prior Phase7/13 results, no new proof/certified counterexample. No Pod S/L/A phase15 pods; no new Q_H² claims; phase14 carried product225 best, no code≥226, α(G²)∈[225,299] open, θ' no improvement. No complete Theta proof; corridor unchanged; alpha(C7^4)=108 never upper.

- **Pod/source:** V  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/VALID: POD V AUDITS REPRODUCE PRIOR LINEAR-K/CONDITIONAL BOUNDS; NO NEW PROOF; NO NON-POD-E RESEARCH PODS; CARRIED Q_H² OPEN  |  **Auditor:** c7-v-w4
- **Claim:** Pod V phase15 other audits: refreshed calibration anchors valid prior; weak_trmi_linear_K_audit reports linear hit-property K rate<=1/3, R>=((2/3)ln7−lnθ)/lnθ=.081726557>1/16, ratio→0 impossible within linear K; conditional beta audit reproduces Phase7 bounds (beta1/8 3.3093664483, 1/16 3.314147? etc) conditional only. These are prior Phase7/13 results, no new proof/certified counterexample. No Pod S/L/A phase15 pods; no new Q_H² claims; phase14 carried product225 best, no code≥226, α(G²)∈[225,299] open, θ' no improvement. No complete Theta proof; corridor unchanged; alpha(C7^4)=108 never upper.
- **Evidence files:**
  - runs/phase15/pod_v_verify/c7-v-w1/outputs/weak_trmi_linear_K_audit.txt
  - runs/phase15/pod_v_verify/c7-v-w1/outputs/weak_trmi_conditional_audit.txt
  - runs/phase15/pod_v_verify/lead/CLAIM_ENTRIES.json
- **Laws checked:**
  - prior linear K theorem and conditional integration unchanged
  - no new Q_H²/Pod A/S/L claims; carried status
- **Exact checks / receipts:**
  - Read Pod V w1 audit outputs and CLAIM_ENTRIES; values match phase7/13 prior; no new claims; only Pod E/V present. No Theta.
- **Proof gaps:**
  - Uniform beta/entropy gap open; Q_H² alpha open; no Theta.
- **Prior-art note:**
  - Phase7/13; phase15 Pod V lead/w1.

### ALL15-01 — FINAL ANSWER phase15: NO complete proof of Theta(C7) exists in audited Phase15 material. Support-size bound H(Y|X)>=E[L(a)] REFUTED (direction error H(Y|X,a)<=E L(a)); synthetic counterexample n3 X const,a uniform{0,1,2},Y deterministic: H=ln3=1.098612<E L=1.425555; actual global minimizer H⊗H n6 at u1: E L=2.1969648>H(Y|X)=1.4881434, Sgap=1.2968907 not lower bound on actual gap.5880693. Sgap empirical diagnostic only, positive tested min p1 .024414; κμ algebra heuristic only; min Λ .129620 no uniform lower bound. Pod E root final corrected/retracted support bound; stale brief/w1/w4/w5 sections still overclaim must ignore; ledger correction. Valid remaining Phase14 Rphi/R2 positive tested unproved; no uniform proof/counterexample. No Pod S/L/A phase15; only Pod E/V; Pod V w1 weak_trmi audits prior; no new Q_H² claims; phase14 Q_H² product225 best, no code≥226, α(G²)∈[225,299] open, θ' no improvement. No alpha(C7^4)=108 upper. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof; no new proof of R_phi/T_RMI.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); SUPPORT-SIZE ROUTE REFUTED; ROOT CORRECTED, STALE DOCS FLAGGED; RPHI/R2 UNPROVED; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase15: NO complete proof of Theta(C7) exists in audited Phase15 material. Support-size bound H(Y|X)>=E[L(a)] REFUTED (direction error H(Y|X,a)<=E L(a)); synthetic counterexample n3 X const,a uniform{0,1,2},Y deterministic: H=ln3=1.098612<E L=1.425555; actual global minimizer H⊗H n6 at u1: E L=2.1969648>H(Y|X)=1.4881434, Sgap=1.2968907 not lower bound on actual gap.5880693. Sgap empirical diagnostic only, positive tested min p1 .024414; κμ algebra heuristic only; min Λ .129620 no uniform lower bound. Pod E root final corrected/retracted support bound; stale brief/w1/w4/w5 sections still overclaim must ignore; ledger correction. Valid remaining Phase14 Rphi/R2 positive tested unproved; no uniform proof/counterexample. No Pod S/L/A phase15; only Pod E/V; Pod V w1 weak_trmi audits prior; no new Q_H² claims; phase14 Q_H² product225 best, no code≥226, α(G²)∈[225,299] open, θ' no improvement. No alpha(C7^4)=108 upper. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof; no new proof of R_phi/T_RMI.
- **Evidence files:**
  - runs/phase15/pod_v_verify/c7-v-w4/submission.md
  - runs/phase15/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - support-bound refuted synthetic+HxH global
  - root corrected/stale docs flagged; Sgap diagnostic not bound
  - no non-Pod-E new claims; Rphi/R2 unproved; no Theta
- **Exact checks / receipts:**
  - Independent audit_support_bound.out verifies both counterexamples; read Pod E FINAL root/JSON correction and stale docs; Pod V w1/w2/w5 audits; no complete proof; no Theta bound; no Q_H² new claim; corridor unchanged.
- **Proof gaps:**
  - Uniform Rphi/R2 proof; Lambda lower bound; Rphi no counterexample; Q_H² exact α/code≥226; theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase14; phase15 Pod E correction/Pod V.

### P15-SUPPORT-BOUND — Phase15 support-size sequential-entropy proof: H(Y|X)>=H(Y|X,a)>=E[L(a)], L(a)=log C(n,a)+a ln2, Sgap=E L−μln(1/s), Sgap>=κμ; claim Sgap positive uniform/proof or counterexample.

- **Pod/source:** Pod E root/lead/w1-w5 + Pod V w1/w2 + my independent audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED/OVERCLAIM: SUPPORT-SIZE H(Y|X)>=EL IS INVALID (DIRECTION UPPER VS LOWER); EXPLICIT GENERAL AND ACTUAL H×H COUNTEREXAMPLES; SGAP NOT LOWER BOUND; ROOT CORRECTED17:34:49 TO EMPIRICAL DIAGNOSTIC  |  **Auditor:** c7-v-w5
- **Claim:** Phase15 support-size sequential-entropy proof: H(Y|X)>=H(Y|X,a)>=E[L(a)], L(a)=log C(n,a)+a ln2, Sgap=E L−μln(1/s), Sgap>=κμ; claim Sgap positive uniform/proof or counterexample.
- **Laws checked:**
  - invalid_proof
  - actual_q_counterexample
  - diagnostics
  - scope
- **Exact checks / receipts:**
  - general counterexample ln3=1.098612<EL1.425555; H(Y|X,a)<=EL upper not lower
  - actual HxH n6 u1 EH1.488143<EL2.196965; Sgap1.296891>actual gap.588069; support bound false on actual q
  - root retracted to heuristic; all positive Sgap values diagnostic only; no proof
- **Proof gaps:**
  - no valid support-derived lower bound; Λ uniform lower missing; Rphi/R2 uniform unproved; true gap open
- **Prior-art note:**
  - chain rule/entropy support max standard; wildcard support-size idea Phase15
- **Notes:**
  - general counterexample ln3=1.098612<EL1.425555; H(Y|X,a)<=EL upper not lower
  - actual HxH n6 u1 EH1.488143<EL2.196965; Sgap1.296891>actual gap.588069; support bound false on actual q
  - root retracted to heuristic; all positive Sgap values diagnostic only; no proof

### P15-CARRIED-RPHI-R2 — Valid entropy lower bounds Rphi/R2 and true gap remain.

- **Pod/source:** Phase14 valid bounds + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED LOWER BOUNDS (PHASE14); POSITIVITY NUMERICAL, NO UNIFORM PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Valid entropy lower bounds Rphi/R2 and true gap remain.
- **Laws checked:**
  - validity
- **Exact checks / receipts:**
  - Rphi/R2 valid lower bounds by φ definition; positive all tested min+.15249/+.08125
  - no uniform c>0 proof; no counterexample to true gap; Rphi/R2 positivity not support-derived
- **Proof gaps:**
  - uniform Rphi/R2≥c n unproved; Sgap route dead; true gap open
- **Prior-art note:**
  - Phase14 Pod E/V
- **Notes:**
  - Rphi/R2 valid lower bounds by φ definition; positive all tested min+.15249/+.08125
  - no uniform c>0 proof; no counterexample to true gap; Rphi/R2 positivity not support-derived

### P15-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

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

### P15-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard; Phase15 direction error + actual HxH counterexample flagged; roots/w4 stale S65 notes
  - no proof; no corridor movement
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard; Phase15 direction error + actual HxH counterexample flagged; roots/w4 stale S65 notes
  - no proof; no corridor movement

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (0 candidate-bearing docs): _none_
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE15_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase14.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase14.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase15_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase15_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase15_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


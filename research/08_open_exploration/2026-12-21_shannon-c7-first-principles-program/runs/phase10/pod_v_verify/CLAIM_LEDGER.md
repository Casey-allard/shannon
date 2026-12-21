# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T21:27:06+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **38**. Canonical verdict classes: `CONDITIONAL`=5, `OPEN`=5, `OVERCLAIM`=1, `PRIOR_ART`=2, `PROVED_FRAGMENT`=2, `REFUTED`=1, `VALID_FRAGMENT`=22.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P10-CAL-01 — Phase-10 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase10 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase10/pod_v_verify/lead/outputs/pod_v_harness_p10.json
  - runs/phase10/pod_v_verify/lead/outputs/check_pod_l_constants_p10.json
  - runs/phase10/pod_v_verify/lead/outputs/check_msquad47_p10.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P10-STATE — Phase-10 starting state: exact finite alpha(Q_H^2)=21 validated (four independent kInfeasible runs); theta-tightness open; entropy-gap/weak-TRMI unproved/no certified-global counterexample; corridor unchanged

- **Pod/source:** carried Phase-9 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-10 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-9 consensus carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. EXACT FINITE THEOREM alpha(Q_H^2)=21 (alpha(G')=20, no22-set), computer-assisted exact, finite only: any size22 row-fibre m has entries<=2; a=#{m=2} max-a MILP kOptimal a=3 (four independent runs w1/w5/w3/lead); fixed-histogram a=1(1 rep),a=2(10),a=3(198) all kInfeasible independently rerun; binary a=0 normalized MILP (49 binary vars,u0=1,u1=0,sum22,1379 clique rows,6763 exact cuts,rows8143) genuine HiGHS kInfeasible in FOUR independent runs: Pod L w1 247.424s nodes18038; Pod V w1 own430.399s nodes16511; Pod V w3 own402.920s nodes17697; Pod V w5 own204.55s nodes18038 (w5 earlier300s kTimeLimit contention superseded). Finite only: alpha(Q^3)>=84,alpha(Q^4)>=441,Theta(Q)>=sqrt21=4.582575695, lift1029 rate3.177380524, delta2=.2283533875; theta(Q)=5.216754752740535 open; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only. NO Theta(C7) upper bound/corridor movement. Entropy-gap/weak-TRMI: NO proof H(p)>=(17/16)L_n, ANY positive linear gap H>=L_n+c n (c>0), collision ||p||^2<=m_n^{17/16}/q_x<=m_n^{1/16}, or H>=(2/3)nln7 for all window global minimizers; NO certified-global counterexample. All28 known window candidates c=Delta>0 min.0980115451 at u1 hyperplane n3/HxH; Hdef.11969069; S62.13967877;p*.16279020; outside n2 crystals min.069888612 at s=.95 (s=.70.070727),s=1 c=0. PZ second-moment bound q_x<=1-mu^2/E2 valid but E2 sufficient lemma unproved; PZ/two-moment LP passes target16/16 vs mean-only11/16; p1 n1 threshold exception WRONG (E2=E=.234113; .054809 artifact). Support/cap route corrected (H<=lnT; cap-defect not face); n1 exact collision bound proved ||p||^2<=(1+2u1^2)/7=.2308510081<7^{-2/3}=.2732758833; naive degree-2 PSD/SOS obstruction (kerA dims2,24,218, nonzero v gives v^T M v=-||v||^2<0); n2/n3/n4 samples negative coverage; n4 target7^{-8/3}=.00557705884; s>u1 global entropy open. TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open; stationary theorem; Phase7 conditional weak-TRMI bounds conditional only; linear K⊥ only proved subclass ratio>=.081726557. H3 route dead (exact rho2(Q) U1/U2 certs; universal C open/Paley13 rigorous C>=1.444393); G_p p>=.1238182048518635 proved, p<p*/G_p>=H_f/top-k product unproved; Q~ remaining5 hard E77_6,13,16,28,F567 numeric. Phase-10 focus: audit Phase10 entropy-gap proof attempts/counterexamples from E/S/A; refresh ledger; report if complete proof of Theta(C7) exists.
- **Evidence files:**
  - runs/phase9/pod_v_verify/PHASE9_VERIFICATION.md
- **Proof gaps:**
  - No complete proof of Theta(C7); all Phase-9 open obligations carried

### P10-RESULT-ENTROPY — Phase 10 grand proof sprint: NO proof of any positive weak-TRMI beta, H>=L_n+c n, PZ E2 condition, H>=17/16 L_n or H>=2/3 n ln7; NO certified-global counterexample; strict PZ 28/28 pass vs mean 11/28; structural obstructions/fragments; no Theta(C7) bound

- **Pod/source:** E/S/A (phase10)+V audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/OPEN (NO PROOF OF POSITIVE BETA/H>=L+C N/PZ/E2/H>=17/16L/H>=2/3NLN7; NO CERTIFIED-GLOBAL COUNTEREXAMPLE) + VALID FRAGMENTS (PZ TABLE 28/28; EXTREMAL D=0 OBSTRUCTION; ENVELOPE DERIVATIVE CORRECTION; N1 EXACT MINIMIZER; POD A ENTROPY IDENTITY POINTWISE; POD S STRUCTURAL/ISOLATION; COPOSITIVE MIN-C NEGATIVE); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-10 entropy-gap/weak-TRMI proof sprint (Pod E, Pod S, Pod A; audited w1,w2,w3,w5): NO complete proof of Theta(C7); NO proof of ANY uniform beta>0 TRMI, H(p)>=L_n+c n (c>0), Paley–Zygmund condition E_q[a^2]<=E2max=(nLambda)^2/(1−m_n^{1/16}) (or LP E2max), H>=17/16 L_n, or H>=2/3 n ln7 for all window global minimizers; NO certified-global counterexample found. All28 known window candidates pass actual-E2 PZ and two-moment LP target qx<=m^{1/16}; trivial mean-only qx<=1−Lambda fails11/28. Tightest PZ margin +.042234 at S62 (PZ bound .758802 vs target .801036, LP .755427 margin .045609; E2maxPZ1.280288, LP1.329761); H×H margin .043861; S65 .049895; H .053376;p*.053381. Outside n2 crystals s=.70-.95 fail PZ/LP (s=.70 PZ margin-.058321,E2 deficit-.066419,LP margin-.048905); s=1 fails. Exact chain PZ=>qx<=m^{1/16}=>H2>=17/16L=>H>=17/16L=>nDelta>=L/16>=Iq/16=>TRMI(1/16)=>conditional Theta<=3.3141480544; does NOT imply strong H>=2/3nln7 or TRMI(1/8); Hdef passes PZ/Hgap/TRMI1/16 but fails1/8 and is non-global. Conditional only. EXTREMAL OBSTRUCTION: H/Hdef/p1 realize a∈{0,n}, D=nE−E2=0, E2=nE exactly; for a∈{0..n} fixed mean max E2=nE attained by two-point {0,n}; no universal E2<=c nE c<1 or D>0 from a-range+mean alone; pure mean/moment bounds cannot prove PZ; H passes weak PZ targets but interior-a S62/S65/p* need E2<nE (trivial bound fails). p1 n1: a∈{0,1}=>E2=E=nE=.234113; w1 phase9 LP threshold .054809 is n=1 infeasibility artifact; correct PZ E2max .758983>actual .234113; PZ/LP pass; phase10 w4/w5/root correctly diagnose (phase9 root exception wrong). DERIVATIVE ENVELOPE CORRECTION: fixed-p m_p(s)=Σc_a s^a: E=s m_p'/m_p, E2=E+s²m_p''/m_p valid; for envelope m_n=min_p m_p with p(s) varying only E_q[a]=s m_n'/m_n survives; total-second-derivative formula E2=s m'/m+s²m''/m is NOT universal. Exact n=1 BranchA s=3/5 w5 counterexample: m=31/101,m'=1200/10201,m''=-221500/1030301; s m'/m=720/3131=.229958=E=actual E2 (a∈{0,1}); total formula -7020/316231=-.02219896 negative impossible; diff -79740/316231. Fixed-p p_H at .6 m=179/6125,m'=54/1225,m''=36/245; E=162/179,E2=486/179 exact. w1 log m_n numerically CONCAVE in t=ln s on tested branches (n1 exact D_t²lnm=.07508-. negative; n2 -1.602..-.024; n3 -3.003..-.891; p* -1.702..-3.886) — numeric observation only not theorem; slopes E decrease; coefficient positivity gives only lower bounds Var>=0,E2>=E²,E2>=E no upper; LSI/SDPI obstruction eigenvalue1 multiplicity component count (2 n1,3 n2,2 p*,3 S62,6 S65), spectral gap0, no entropy gap. SEARCHES NEGATIVE: w4 n3 12-start FISTA s=.6 best local m=.028734677425 support73 > global p* m=.028437990688; H4.099,c.183125,gaps .327522/.207206,norm².0185746,qx.646418,E.535108,E2.972431,D.632893,PZmargin.095491; passes PZ/LP/H but NOT global. w2 quadratic FW norm ascent n2 best.06108908<bound.07467971; n3 .01560848<.02040816. w3 25 distinct random n3 LP vertices all support125=5³, H∈[4.492678,4.547828]>ln49, norm²∈[.012335,.013481]<1/49; no low-support<49 vertex found (evidence only). POD S STRUCTURE: n3 exactly8 allowed projective Fourier lines (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4) and 0 allowed planes; uniform subgroup-code minimizers exactly56 affine hyperplane cosets support49, all H=ln49, collision1/49 equality; mixtures collision<=1/49,H>=ln49, span at most55-dimensional subpolytope of218-dimensional face; P_n much larger than linear-code sector. p_H isolation under single swaps: all49×294=14406 supports (H\{x})∪{y} infeasible nonnegative; removing points from H infeasible rankA_H=49; p_H isolated among size49 under single exchange. Max-atom LP n3: max p0=theta^-3=.02738429342 attained support125 H4.5090215 collision.01282238<1/49 => pointwise p_x<=1/49 FALSE at n3 (only p_x<=theta^-n true); still passes floors. Max-atom LP n2 max p0=theta^-2=.0908519723 support24 H2.9744604 collision.05710253<target. Max-atom entropy bound n2 (w3 LP M1=theta^-2=.090851972282 numeric LP tolerance, no rational dual cert): fill k=11 atoms max plus remainder => H>=2.40164893935>L2=2.39852377516 margin.00312516 but <(17/16)L2=2.5484315111 gap.14678; max-atom alone cannot prove weak gap (distributions theta^n atoms at theta^-n plus infinitesimal tail H→nlntheta; need second-moment/tail constraint); finite n2 u1 only, not solution. Copositive/SOS: literal direct S+N formulation max-c unbounded trivial M=-lambda b b^T,S=0,N=-I+lambda 11^T,c=lambda; meaningful minimal-c SDP (w5 corrected: A rows ones+cos/sin for B² nonzero,N49,m25,rank25,b=e0; Ap=b;S>=0,N>=0,S+N=-I-A^TMA,b^T M b=-c) SCS feasibility target.0746797084 and .09 infeasible; min c SCS .0908519722814, CLARABEL .0908519729058 ≈theta^-2=.0908519722822 >>target gap.0161723; CLARABEL errors low c; no valid copositive certificate below target, relaxation no stronger than weak theta^-2/level1/autocorrelation. POD A NEW INEQUALITY w3: KKT q marginals p; M_xx=1 => atom q(x|x)=p_x/m=t_x; H(Y|X)>=Σp_x h2(p_x/m); identity H(Y|X)=H(p)−L_n+nΛln(1/s) gives H(p)−L_n >= Σ_x p_x h2(p_x/m_n) − nΛ_n ln(1/s). At u1 H n3 t=.745250679,h2(t)=.567492909,nΛln(1/s)=.450037047,RHS+.117455862>0; actual gap .294034635. Derivation valid; uniform positivity over all window global minimizers UNPROVED; max-atom cap alone insufficient (concentrating at p_x=m makes sum p_x h small). No all-n proof/counterexample. POD A n1 exact global minimizer unique support{0,1,2,3,5}, m1=(1+s−s²)/(5−s−s²),D=1+s−s²,p=[m/D,m(1−s)/D,m(1−s)/D,m/D,m]; m1(.6)=31/101,m1(.58)=3109/10209,m1(.56)=779/2579,m1(u1)=.3014166092; c=H−L1 .32838-.33053,gap17>0. n2 non-product minimizers exact rational KKT m(.56)=.091162998<m1².09123726,c.215676,gap17.281657; m(.58)=.092265388<.09274170,c.197340,gap17.245738; m(.60)=.093257070<.09420645,c.181535,gap17.214796; global optimality n>=2 not certified, DNN copositive bracket~.09085 gap~3e-4. No proof/counterexample n1-5 s∈[u1,.6]; minimum window c remains .0980115451 u1 hyperplane. Carried alpha(Q_H^2)=21 exact finite (four independent kInfeasible runs); theta-tightness open; no Theta(C7) bound; corridor unchanged.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_s_spectral/PHASE10_RESULTS.md
  - runs/phase10/pod_a_algebraic/PHASE10_RESULTS.md
  - runs/phase10/pod_v_verify/c7-v-w2/submission.json
  - runs/phase10/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w2/w5 PZ/E2 table 28/28 vs mean11/28; S62 tightest .042234; outside fail; exact n1 BranchA envelope counterexample total m'' formula -.022199 vs actual E2=.229958; fixed-p p_H exact; p1 E2=.234113/E2max.758983
  - Pod S 8 lines/0 planes/56 cosets; 14406 single swaps infeasible; max-atom n3 θ^-3 support125 H4.509 collision.01282; n2 max-atom entropy bound2.40164894<2.54843151; copositive min-c .09085197≈θ^-2>target
  - Pod A w3 entropy identity pointwise RHS+.117455862>0; n1 exact minimizer; n2 non-product exact KKT; searches no violation n1-5; no proof
- **Proof gaps:**
  - Any positive uniform weak-TRMI beta, H>=L_n+c n c>0, PZ E2 condition, H>=17/16 L_n, H>=2/3 n ln7 all UNPROVED; no certified-global counterexample; PZ pure moment bounds cannot prove due D=0 extremals; envelope second derivative no E2 identity; copositive/SOS/LSI insufficient; nonlinear u1 face and s>u1 global minimizers open; no Theta(C7) bound or complete proof

### P10-W1-REPRO — w1 phase10 final: entropy/PZ no proof/no counterexample, envelope derivative correction, Pod S/A checks; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (ENTROPY/PZ AUDIT NEGATIVE; ENVELOPE DERIVATIVE CORRECTION; POD S/A CHECKS) + CARRIED ALPHA=21 FINITE ONLY; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase10 final: 79 files; ALL_PHASE10_SELFTESTS_PASSED, PHASE10_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 cc5dc65b41aa7461939b50ed67a9b1496b796faad870dade2dd837d56f2ecf69 (75 files; mismatches[]). Answer NO complete proof of Theta(C7); NO equality/strict asymptotic; corridor unchanged. Carried exact alpha(Q_H^2)=21 finite (no counterexample found; no Theta promotion). ENTROPY-GAP/WEAK-TRMI/PZ: NO proof and NO certified counterexample in Phase10; Pod E PHASE10_RESULTS bottom line no proof any uniform beta>0, H>=L_n+c n c>0, PZ condition E_q[a^2]<=(nΛ)^2/(1−m^{1/16}); no certified-global counterexample. PZ table 28/28 window pass PZ/LP, trivial qx<=1−Lambda fails11/28, outside crystals fail (s=.70 PZ margin-.058321); min PZ margin+.042234 at S62, min E2 deficit+.160019 at p*. No universal E2 proof. Corrections: fixed-p identities valid; total envelope second derivative includes p'(s) and is NOT E2−E² (exact n1 BranchA total −7200/316231 vs actual E2 720/3131; p* s=.6 Var .446779 vs branch D_t²lnm≈−1.725); log m_n numerically concave in t=ln s on window (n1 exact-.07508 at .6; n2/n3 recorded) explicitly numeric not theorem; no upper bound/proof. POD S no proof/no counterexample: 8 allowed lines,0 planes,56 cosets equality; p_H single-swap isolated14406 tests0 feasible; max-atom n3 θ^-3 support125 H4.509 collision.01282<target; new n2 max-atom entropy bound LP M1=.09085197228 (LP tolerance only no exact dual cert) => H>=2.40164893935>L2=2.39852377516 margin+.00312516 but <(17/16)L2=2.54843151 gap-.14678 finite n2 u1 only no uniform c proof; numeric check matches. S+N warning literal max-c unbounded/trivial (M=-λbbᵀ etc); lead copos_attempt CLARABEL error before fallback; w5 audit PASS completed/discrepancies; no valid certificate beyond max-atom θ^-2. POD A no proof/no counterexample: exact n1 global support; Delsarte LP n2 norm²<=.09085197 (floor.07467971 fails), n3<=.02738429 (floor.02040816 fails); new CE nonlinear lower bound H−L_n>=Σp_x h(p_x/m_n)−nΛln(1/s), at u1 hyperplane n3 RHS+.11745586 vs actual gap .29403464 — pointwise positive only no uniform lower bound; renyi monotonicity family obstruction; w4 25 configs no counterexample. Carried weak-TRMI conditional intervals consistent all upper<θ; boundary beta<=.093411091947; linear-K ratio>=.0817265571; nonlinear open. alpha(Q²)=21 finite only; theta(Q)=5.21675 unchanged. Receipts outputs/entropy_floor_phase10_audit.json, weak_trmi_*.json, phase10_claim_audit.json, hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase10/pod_v_verify/c7-v-w1/submission.json
  - runs/phase10/pod_v_verify/c7-v-w1/README.md
  - runs/phase10/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash cc5dc65b...75 files; Pod E PZ table/derivative counterexample; Pod S max-atom/isolation; Pod A entropy identity pointwise; alpha carried

### P10-CORR-REGISTER — Phase-10 corrections register

- **Pod/source:** V (phase10 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (ENVELOPE DERIVATIVE IDENTITY REFUTED; PZ/E2 TABLE VALID BUT PZ UNPROVED; COPOSITIVE FORMULATION CORRECTED; ROOT TYPOS; NO PROOF/NO CERTIFIED COUNTEREXAMPLE; NO THETA(C7) BOUND)  |  **Auditor:** lead
- **Claim:** Phase-10 corrections: (a) ENVELOPE SECOND-DERIVATIVE IDENTITY FALSE: brief/phase10 formula E2=s m_n'/m_n+s²m_n''/m_n using total envelope m_n=min_p is invalid when p(s) varies; only E_q[a]=s m_n'/m_n survives. Exact w5 n1 BranchA s=3/5 counterexample m=31/101,m'=1200/10201,m''=-221500/1030301: s m'/m=720/3131=.229958=actual E2 (a∈{0,1}); total formula -7020/316231=-.02219896 negative impossible; diff -79740/316231. Fixed-p identity valid (p_H .6 E=162/179,E2=486/179 exact). w1 log m_n numerically concave in t=ln s tested branches (n1 exact D_t²lnm=-.0750798645 at .6; n2 -1.602,-.788,-1.007,-.738,-1.749,-.390,-.024; n3 -3.003,-1.725,-2.662,-.891; p* -1.702..-3.886): numeric observation only, not theorem; slopes E decrease; coefficient positivity gives only lower bounds Var>=0,E2>=E²,E2>=E no upper. LSI/SDPI eigenvalue1 multiplicity 2/3/2/3/6 => spectral gap0; standard unavailable. (b) Pod E root numeric typos: PHASE10_RESULTS sec0.5/LEDGER P1/BLOCKER/POD_REPORT say p1⊗p2 E=.6365,E2=1.5808,D=.8958 and n4 p2⊗p2 E=.9193,E2=.99184,D=1.40663; actual w4 pz_table u1 p1⊗p2 E=.622181392,E2=.970704794,D=.895839383; n4 S20² E=.599617508,E2=.991835622,D=1.406634411; D correct for p1xp2, E/E2 wrong; E wrong for S20², E2/D correct; correct values in w4 pz_table/w5; other root numbers H/Hdef/S62/S65/p*/S20/p1³/outside verified. (c) p1 E2 threshold: phase10 root/w4/w5 now correctly diagnose w1 phase9 .054809 as n1 infeasibility artifact; correct E2=E=nE=.234113, PZ E2max .758983; phase9 root exception error fixed for phase10. (d) PZ table: all28 window candidates pass actual-E2 PZ/two-moment LP; trivial mean-only passes11/28 (fails S62,S65,p* etc); tightest PZ margin+.042234 S62, tightest E2 deficit+.160019 p*; outside crystals s=.70-.95 fail; H/Hdef/p1 D=0 E2=nE extremal two-point a∈{0,n}; no universal D>0 or E2<c nE from a-range+mean alone; PZ unproved. (e) Pod S: 8 allowed lines/0 planes; 56 affine hyperplane cosets equality Hln49,collision1/49 span at most55-dim subpolytope of218-dim face; p_H isolated under all14406 single swaps; max-atom LP n3 max p0=theta^-3 at support125 H4.509 collision.01282 <1/49 => pointwise p_x<=1/49 FALSE (only p_x<=theta^-n true); max-atom n2 M1=theta^-2=.090851972282 numeric LP tolerance no exact dual => H>=2.40164894>L2 by.003125 but <17/16L2=2.54843151 gap.14678, weak finite n2 only; literal max-c copositive S+N unbounded/trivial M=-lambda bbᵀ etc, lead CLARABEL error; meaningful minimal-c SDP SCS .0908519722814/CLARABEL .0908519729058 ≈theta^-2 >>target gap.0161723, no valid certificate below target; copositive relaxation no stronger than weak theta^-2/level1/autocorrelation. (f) Pod A new CE inequality H−L_n>=Σp_x h(p_x/m_n)−nΛln(1/s) valid pointwise; at u1 H n3 RHS+.117455862>0 vs actual gap.294034635; uniform positivity unproved; max-atom cap alone insufficient. n1 exact global minimizer formula; n2 non-product exact rational KKT m<m1² at .56-.60 (m .091162998,.092265388,.093257070), DNN bracket~.09085 gap~3e-4 not global cert; no proof/counterexample n1-5. n3 random FISTA local m=.0287346774>global p*.0284379907 not global, passes PZ/LP/H. (g) Alpha(Q_H^2)=21 exact finite carried from Phase9 (four independent kInfeasible runs); theta-tightness open; no Theta(C7) bound. No Pod L phase10 dir; Pod E/S/A roots complete; w1/w2/w3/w5 submissions present; w4 submission absent at final ledger build (its audit receipts/results covered via w2/w5/Pod A root); no Pod V pycache. No entropy-gap/weak-TRMI proof/counterexample; no solution; corridor unchanged.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_s_spectral/PHASE10_RESULTS.md
  - runs/phase10/pod_a_algebraic/PHASE10_RESULTS.md
  - runs/phase10/pod_v_verify/c7-v-w1/submission.json
  - runs/phase10/pod_v_verify/c7-v-w2/submission.json
  - runs/phase10/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w5 exact n1 BranchA envelope counterexample; fixed-p p_H exact; PZ table 28/28 vs11/28; Pod S max-atom/isolation/copositive min-c; Pod A CE identity pointwise; searches negative; alpha carried

### P10-ENTROPY-GAP-WEAK-TRMI-PZ-UNPROVED — No proof of any uniform beta>0 TRMI, H≥L_n+c n, PZ second-moment condition, H≥17/16L_n, or H≥2/3nln7; no certified-global counterexample

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Phase10 grand proof sprint obtains NO proof of ANY uniform beta>0 TRMI, nor H≥L_n+c n (c>0), nor PZ second-moment condition E_q[a²]≤E2max=(nΛ)²/(1−m_n^{1/16}) (or LP E2max), nor entropy-gap H≥(17/16)L_n, nor H≥(2/3)nln7. No certified-global counterexample found. All 28 known window candidates pass PZ and two-moment LP target qx≤m_n^{1/16}; trivial mean-only qx≤1−Λ fails 11/28. Tightest PZ margin +.042234 at n3 S62 (H×H .043861, S65 .049895, H .053376, p* .053381); tightest E2 deficit vs PZ E2max +.160019 at p* (S62 .224178, S65 .276842). Outside n2 crystals s=.70–.95 fail PZ/LP (s=.70 PZ margin −.058321, E2 deficit −.066419, LP margin −.048905); s=1 fails. PZ condition ⇒ qx≤m^{1/16} ⇒ H2≥17/16L_n ⇒ H≥17/16L_n ⇒ nΔ≥L/16≥Iq/16 ⇒ TRMI(1/16) ⇒ conditional Θ≤3.3141480544 is exact; it does NOT imply strong H≥2/3nln7 or TRMI(1/8) (Hdef passes PZ/Hgap/TRMI1/16 but fails 1/8 and is non-global at .6). All conditional on unproved lemmas.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_e_entropy/LEDGER.md
  - runs/phase10/pod_e_entropy/BLOCKER.md
  - runs/phase10/pod_e_entropy/POD_REPORT.md
  - runs/phase10/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - PZ: qx=Pr(a=0)≤1−E²/E2=Var/(Var+E²); two-moment LP tighter; trivial a²≤n a gives E2≤nμ/mean-only
  - chain PZ⇒qx≤m^{1/16}: H2=−ln||p||²=L+ln(1/qx)≥17/16L; H≥H2; Iq≤L ⇒ TRMI(1/16); conditional integration phase7
  - outside crystals fail; no proof/counterexample
- **Exact checks / receipts:**
  - w4 pz_table: PZ_all_window_pass True, LP_all_window_pass True, trivial_all_window_pass False (11/28 fail); n_window28; S62 E=.504709,E2=1.056110,D=.458018,target .801036,PZ .758802,LP .755427,E2maxPZ1.280288,E2maxLP1.329761
  - w5 PASS6/6 audit flags consistent; root PHASE10_RESULTS explicit no proof/no counterexample
  - my arithmetic checks: H E=.764248,E2=2.292744,D=0,target .798627,PZ=.745251; Hdef E=.905028,E2=2.715084,D=0,PZ=.698324,target .801880; p* E=.388861,E2=.597992,D=.568591,PZ=.747132,target .800514
- **Proof gaps:**
  - No proof of PZ/E2 bound or any positive linear entropy gap; no certified-global violation; no unconditional Θ; corridor unchanged.
- **Prior-art note:**
  - Phase9 PZ mechanism; phase7/8 conditional reductions
- **Notes:**
  - Grand sprint negative on proof; new structural obstructions.

### P10-PZ-E2-TABLE-AND-EXTREMAL-OBSTRUCTION — All 28 window candidates pass PZ/LP with actual E2; H/Hdef/p1 realize a∈{0,n} D=0 extremal so mean+moment alone cannot prove PZ; p1 .054809 threshold is n=1 artifact

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w4/w2/w5 PZ table: actual-E2 PZ/two-moment LP qx bounds pass qx≤m_n^{1/16} at all 28 known window candidates; trivial 1−Λ fails 11/28. Tight rows: S62 E=.504709,E2=1.056110,D=nE−E2=.458018,target .801036,PZ .758802 margin .042234,LP .755427 margin .045609,E2maxPZ1.280288,E2maxLP1.329761; H×H n6 E=1.528496,E2=5.753638,D=3.417338,PZ .593944 margin .043861; S65 E=.5256,E2=1.09819,D=.47860,PZ .748449 margin .049895; H n3 E=.764248,E2=2.292744,D=0,target .798627,PZ=LP=qx .745251 margin .053376; p* E=.388861,E2=.597992,D=.568591,PZ .747132 margin .053381,LP .715705, margin .084809; Hdef E=.905028,E2=2.715084,D=0,PZ=.698324,target .801880. **H/Hdef/p1 have a∈{0,n}, D=0, E2=nE exactly; max E[a²]=nμ for mean μ is attained there; hence no universal bound E2≤c nμ c<1 or D>0 can follow from a∈[0,n]+mean; PZ still passes at H/Hdef (weak targets) but interior-a points p*,S62,S65 need E2<nμ (trivial bound fails). Pure moment bounds cannot prove PZ; extra global structure needed.** p1 n1: a∈{0,1}⇒E2=E=nE=.234113; w1 phase9 LP threshold .054809 is infeasibility artifact; correct PZ E2max .758983>actual .234113 and LP/PZ pass; phase10 w4/w5 explicitly correct. H/Hdef/p1 D=0 yet pass; no universal D>0.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_e_entropy/members/c7-e-w4/outputs/pz_table.json
  - runs/phase10/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w3/outputs/01_derivative_moment_checks.json
  - runs/phase10/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase10_report.txt
- **Laws checked:**
  - PZ inequality valid; two-moment LP max q0 with mean E2 etc; E2maxPZ=E²/(1−m^{1/16}); equivalence E2≤E2maxPZ ⇔ PZ bound passes
  - H a∈{0,3} for n=3 gives two-point {0,n} extremal, E2=nE, PZ=1−Λ=qx; so pure moment/a-range cannot improve
  - p1 n1 E2=E forced
- **Exact checks / receipts:**
  - w5 exact S62/Hdef/p* rows; w4 pz_table PZ/LP all28 pass otherwise; my arithmetic H .7452507≤.7986267, Hdef .698324≤.8018796
  - p1 w1 threshold .054809 artifact; phase10 w4 E2maxPZ .758983, actual .234113; correct
  - D values H0,Hdef0,p1 0; S62 .458018,p* .568591,S20 .193585; no universal positive D
- **Proof gaps:**
  - No universal E2/D upper/lower bound; PZ sufficient lemma unproved; phase9 p1 threshold error is a w1 artifact now correctly diagnosed by w4/w5/root phase10.
- **Prior-art note:**
  - Phase9 PZ/w1 second_moment; phase10 w3/w4/w5
- **Notes:**
  - Strengthened obstruction: H extremal D=0.

### P10-DERIVATIVE-ENVELOPE-CORRECTION — Envelope E2=s m_n'/m_n+s²m_n''/m_n is FALSE when p(s) varies; only fixed-p formulas and E_q[a]=s m_n'/m_n hold; log m_n numerically concave; LSI gap0

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For fixed p, m_p(s)=Σ c_a s^a, c_a≥0; E_p[a]=s m_p'/m_p and E_p[a²]=E_p[a]+s²m_p''/m_p=E²+Var (verified fixed-p S62 residual≤1.4e−17; fixed-p pH F=(1+2s³)/49 gives E=162/179,E2=486/179 exact at .6). For envelope m_n=min_p m_p with p(s) varying, only first derivative E_q[a]=s m_n'/m_n (Danskin) survives; **second derivative total m_n'' includes p'(s) terms and s²m_n''/m_n≠E2−E²**. Exact w5 n=1 BranchA s=3/5 counterexample: m=31/101,m'=1200/10201,m''=−221500/1030301; s m'/m=720/3131=E; actual E2=720/3131 since a∈{0,1}; total formula s m'/m+s²m''/m=−7020/316231=−.022199 (negative impossible); difference −79740/316231. Brief phase10 suggested total m'' invalid. w1 numeric: log m_n(s) is CONCAVE in t=ln s on tested branches (opposite fixed-p log-convexity): n1 D_t²ln m1∈[−.07508,−.03325]; n2 values −1.602,−.788,−1.007,−.738,−1.749,−.390,−.024 at s=.56,.58,.60,.625,.65,.70,.80; n3 −3.003,−1.725,−2.662,−.891; p* branch .6025–.6175 −1.702..−1.948. Numeric only, not theorem; even if proved gives slope ordering not E2 upper bound. LSI/SDPI obstruction: equilibrium K eigenvalue1 multiplicity component count (2 n1,3 n2,2 p*,3 S62,6 S65), spectral gap0; smallest nonzero K_T eigenvalues tiny S62 .001372,S65 .001120,p* .001231; no positive entropy gap obtained. Coefficient positivity gives only Var≥0,E2≥E²,E2≥E lower bounds, no E2 upper.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w1/outputs/logm_shape.json
  - runs/phase10/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase10_report.txt
- **Laws checked:**
  - envelope first derivative via Danskin valid at differentiability; second derivative of infimum not fixed-p second derivative; p'(s) response term
  - n=1 BranchA exact rational counterexample verified by w5 and root; a∈{0,1}⇒E2=E
  - log m_n numeric shape; LSI spectral gap0 means standard LSI/SDPI unavailable; no proof
- **Exact checks / receipts:**
  - w5 derivative audit: n1 BranchA m31/101,m'1200/10201,m''−221500/1030301; E=720/3131 actual; total formula −7020/316231 ≠ actual; fixed-p pH exact E=162/179,E2=486/179
  - w1 logm_shape numeric concavity; p* Var .446779 vs branch D_t²lnm≈−1.725; root PHASE10 includes this correction
  - LSI eigenvalues worker-reported; no entropy proof
- **Proof gaps:**
  - Envelope second-derivative formula invalid; log-concavity numeric only and not useful; LSI gap0; no E2 upper bound/proof.
- **Prior-art note:**
  - Phase10 w1/w3/w5; Danskin
- **Notes:**
  - Important correction of phase10 brief formula; no proof.

### P10-SEARCHES-AND-VERTEX-EVIDENCE — Targeted global/face searches negative; n3 random FISTA local point not global; n3 random vertices full support125 high H low norm; no low-support<49 vertex found; no violation

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w4 targeted n3 multistart FISTA at s=.6 12 starts 3000 iters best local m=.028734677425(supp73)>global p* m=.028437990688; H=4.099026,c=.183125,gap17=.327522,gap23=.207206,norm²=.0185746,qx=.646418,E=.535108,E2=.972431,D=.632893,PZ margin .095491,E2 deficit .466705,trivial margin −.020598; NOT global; passes PZ/LP/H floors; no counterexample. w2 quadratic Frank-Wolfe norm ascent n2 best norm² .06108908<threshold .07467971; n3 best .01560848<.02040816; did not exceed n3 hyperplane 1/49 or n2 p2 .06317316. w3 25 distinct random LP vertices of P_3 all support T=125=5^3, H∈[4.492678,4.547828]>ln49=3.891820, norm²∈[.012335,.013481]<1/49=.020408; min weights 1e−5–1.5e−4,max .02297–.02539; no low-support<49 vertex found; H sparse vertex T=49 equality not hit by generic objectives (evidence only). No exact rational violation; no global candidate beating known global energies found; no counterexample; numeric FISTA not certificate.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w4/outputs/n3_global_pz.json
  - runs/phase10/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w2/outputs/01_pz_face.json
  - runs/phase10/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase10/pod_e_entropy/members/c7-e-w3/outputs/02_n3_vertex_sample.json
- **Laws checked:**
  - FISTA numeric local min not global certificate; p* known lower energy; passes gaps not proof
  - random LP vertex sample not exhaustive; support/entropy evidence only; H≤lnT means high support gives upper not lower entropy bound
- **Exact checks / receipts:**
  - w4 n3_global_pz m=.028734677425 > p* .028437990688; H4.099026, etc; w2 quadratic ascent values
  - w3 n3 vertex sample supports125,H4.493–4.548,norm .0123–.0135; no low support found; earlier w2 470 vertex sample missed H/p2; rank criterion numeric
  - w5 PASS6/6; no proof/counterexample in artifacts
- **Proof gaps:**
  - Search negative coverage only; global optimality p*/n2 s<1/n4 open; no entropy-gap proof; no certified counterexample.
- **Prior-art note:**
  - Phase8/9 searches; phase10 w2/w3/w4
- **Notes:**
  - No new global candidate; local FISTA point not global.

### P10-PRIOR-AND-THETA-STATUS — Prior valid fragments/conditional Θ bounds unchanged; global certification status unchanged; no complete proof of Theta(C7)

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Phase7 conditional reduction any positive uniform TRMI(β) on closed window ⇒ Θ<θ; rigorous conditional bounds β=1/16→3.3141480544, 1/32→3.3161364819, .09→3.3121615592, β0→3.3127793430, .005→3.3174837906, all <θ, conditional only. Phase7 linear K^⊥ k≤n/3,H≥(2/3)nln7,ratio≥.081726557,direct sums .093411; phase8 H≥17/16L⇒TRMI(1/16), H2↔qx↔norm; phase9 PZ actual-E2 empirical; support-count route invalid H≤lnT; phase6 u1 global counterexample ratio .093411<1/8 and all-KKT/SOCS refutation; phase5 stationary theorem. Phase9 synthesis exact finite theorem α(Q_H²)=21 (independent validated; supersedes [21,22])—finite only, Theta(Q_H) tightness open. Global cert K1 n=2 exact rational lower .092765173 gap .000491897; p*, n2 s<1, n4 global OPEN; no unconditional Θ; EOH out of scope; corridor unchanged.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_e_entropy/LEDGER.md
  - runs/phase10/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - conditional bounds only; no unconditional/finite-only Θ claim
  - prior proved fragments/retractions stand; finite α(Q_H²)=21 does not give Θ(C7) bound
- **Exact checks / receipts:**
  - w5 PASS6/6 constants/chain consistent with phase7/8; K1 constants unchanged; root explicit no proof/no counterexample
  - phase9 synthesis α(Q_H²)=21 from independent MILPs finite only
- **Proof gaps:**
  - Weak TRMI/entropy gap unproved; conditional only; no strict Θ bound; Theta(C7) open.
- **Prior-art note:**
  - Phase5-9
- **Notes:**
  - No complete proof of Theta(C7) exists in Pod E phase10.

### P10-ROOT-DOCS-AUDIT — Pod E PHASE10_RESULTS/LEDGER/BLOCKER/POD_REPORT honest UNPROVED/no counterexample; repeated E/E2 typos for p1⊗p2 and n4 p2⊗p2; otherwise accurate

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root PHASE10_RESULTS/LEDGER/BLOCKER/POD_REPORT correctly state no proof of any uniform β>0, H≥L_n+c n, PZ condition; no certified-global counterexample; PZ/LP all28 pass, trivial fails11; tightest S62 margin .042234; outside crystals fail; chain PZ⇒...⇒conditional Θ≤3.3141480544; derivative total-m'' correction; H extremal D=0; LSI gap0 obstruction; p1 E2max .758983 vs .234113 with w1 .054809 artifact diagnosed; searches negative; no unconditional Θ. **Minor numeric typos repeated in root:** sec0.5/LEDGER P1/BLOCKER/POD_REPORT say “p1⊗p2 E=.6365,E2=1.5808,D=.8958; n4 p2⊗p2 E=.9193,E2=.99184,D=1.40663”. Actual w4 pz_table: u1 p1xp2 E=.622181392,E2=.970704794,D=.895839383; n4 S20² E=.599617508,E2=.991835622,D=1.406634411. D/E2/D correct for S20² except E; p1xp2 D correct but E/E2 wrong. Correct values from w4 pz_table/w5. Other root numbers checked: H/Hdef/S62/S65/p*/S20/PZ margins and E2max match; p1³ correct; outside fail; p1 artifact diagnosis correct.
- **Evidence files:**
  - runs/phase10/pod_e_entropy/PHASE10_RESULTS.md
  - runs/phase10/pod_e_entropy/LEDGER.md
  - runs/phase10/pod_e_entropy/BLOCKER.md
  - runs/phase10/pod_e_entropy/POD_REPORT.md
  - runs/phase10/pod_e_entropy/members/c7-e-w4/outputs/pz_table.json
- **Laws checked:**
  - root honestly unproved/no counterexample; no unconditional Θ claim
  - numeric typos only; do not affect verdict
- **Exact checks / receipts:**
  - grep root .6365/1.5808/.9193 in PHASE10_RESULTS line85, LEDGER P1, BLOCKER line84, POD_REPORT lines69-70; w4 pz_table actual rows printed
  - my arithmetic and w5 exact rows confirm corrected values; p1 threshold diagnosis correct
- **Proof gaps:**
  - Minor E/E2 typos repeated in root docs; fix. Main no-proof/no-counterexample verdict correct.
- **Prior-art note:**
  - Pod E phase10 docs
- **Notes:**
  - No complete proof of Theta(C7); no unconditional Θ bound.

### P10-S1 — Max atom M1=max_i p_i over P2 =theta^-2=.0908519722822; fill k=11 atoms at M1 plus remainder r=.0006283 gives H(p)>=2.4016489393521 > L2=2ln theta=2.3985237751601.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL / INSUFFICIENT  |  **Auditor:** c7-v-w3
- **Claim:** Max atom M1=max_i p_i over P2 =theta^-2=.0908519722822; fill k=11 atoms at M1 plus remainder r=.0006283 gives H(p)>=2.4016489393521 > L2=2ln theta=2.3985237751601.

### P10-S2 — Exactly8 allowed projective lines in F7^3, 0 allowed planes; 56 affine hyperplane cosets all H=ln49, collision1/49 equality; mixtures collision<=1/49,H>=ln49 span55-dim subpolytope of218-dim face; max atom n3=theta^-3=.027384>1/49 so p_x<=1/49 false; single-swap p_H isolated (14406 supports0 feasible); n3 max-atom vertex support125 H4.5090 collision.012822<1/49.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL / NOT EXHAUSTIVE  |  **Auditor:** c7-v-w3
- **Claim:** Exactly8 allowed projective lines in F7^3, 0 allowed planes; 56 affine hyperplane cosets all H=ln49, collision1/49 equality; mixtures collision<=1/49,H>=ln49 span55-dim subpolytope of218-dim face; max atom n3=theta^-3=.027384>1/49 so p_x<=1/49 false; single-swap p_H isolated (14406 supports0 feasible); n3 max-atom vertex support125 H4.5090 collision.012822<1/49.

### P10-S3 — No violation of collision/norm/H2/entropy floors in n1..5; all known window candidates pass H>=17/16L_n,q_x<=m_n^{1/16}; min window c=.0980115451 at u1 hyperplane n3; max qx ratio .9332; n4 products pass; n2 global optimality uncertified DNN bracket.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / SAMPLES ONLY (OPEN)  |  **Auditor:** c7-v-w3
- **Claim:** No violation of collision/norm/H2/entropy floors in n1..5; all known window candidates pass H>=17/16L_n,q_x<=m_n^{1/16}; min window c=.0980115451 at u1 hyperplane n3; max qx ratio .9332; n4 products pass; n2 global optimality uncertified DNN bracket.

### P10-S4 — Degree-2 copositive S+N SDP attempt for n=2 collision bound; literal max c unbounded/trivial; meaningful minimal c gives theta^-2=.09085197>target.0746797; no valid collision certificate. Earlier 'infeasible at target' superseded.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / CORRECTED (NO CERTIFICATE)  |  **Auditor:** c7-v-w3
- **Claim:** Degree-2 copositive S+N SDP attempt for n=2 collision bound; literal max c unbounded/trivial; meaningful minimal c gives theta^-2=.09085197>target.0746797; no valid collision certificate. Earlier 'infeasible at target' superseded.

### P10-S5 — Naive degree-2 PSD-multiplier SOS impossible on face; Delsarte/level1/autocorrelation pair-majorization relaxations all give ~theta^-n above target; no higher-degree SOS/copositive certificate found.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Naive degree-2 PSD-multiplier SOS impossible on face; Delsarte/level1/autocorrelation pair-majorization relaxations all give ~theta^-n above target; no higher-degree SOS/copositive certificate found.

### P10-A1 — For KKT/global minimizer p, Gibbs coupling q has both marginals p; exact H(p)-L_n=H(Y|X)-nΛ_n ln(1/s) >= Σp_x h(p_x/m_n)-nΛ_n ln(1/s). At u1 hyperplane n=3 RHS=+.11745586>0 (actual gap.29403464). Uniform positivity remains open.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL / INSUFFICIENT FOR PROOF  |  **Auditor:** c7-v-w3
- **Claim:** For KKT/global minimizer p, Gibbs coupling q has both marginals p; exact H(p)-L_n=H(Y|X)-nΛ_n ln(1/s) >= Σp_x h(p_x/m_n)-nΛ_n ln(1/s). At u1 hyperplane n=3 RHS=+.11745586>0 (actual gap.29403464). Uniform positivity remains open.

### P10-A2 — n1 exact global minimizer support {0,1,2,3,5}, m1(s)=(1+s-s²)/(5-s-s²), p explicit; c~.328-.331,gap17>0. n2 non-product KKT candidates beat product for s>u1: s=.56 m.091162998<m1².09123726,c.215676,gap17.281657; .58 m.092265388<.09274170,c.197340; .60 m.093257070<.09420645,c.181535; u1 tie. DNN bracket gap~3e-4; global n2 not certified.

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL / PARTIAL (N1 EXACT, N2 KKT NOT GLOBAL)  |  **Auditor:** c7-v-w3
- **Claim:** n1 exact global minimizer support {0,1,2,3,5}, m1(s)=(1+s-s²)/(5-s-s²), p explicit; c~.328-.331,gap17>0. n2 non-product KKT candidates beat product for s>u1: s=.56 m.091162998<m1².09123726,c.215676,gap17.281657; .58 m.092265388<.09274170,c.197340; .60 m.093257070<.09420645,c.181535; u1 tie. DNN bracket gap~3e-4; global n2 not certified.

### P10-A3 — u1 face P_n Fourier zero on B^n\{0}; Delsarte LP bounds ||p||²<=theta^-n: n2 .09085197228(n2 target.0746797), n3 .02738429342(target.020408), insufficient; n1 collision analytic .230851<.273276; n2 vertex p2 support21 norm².063173,H2.846534 no violation; box-line F7² none, F7³ 8 allowed lines equality at n3; sparse search no violation.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / SAMPLES ONLY (OPEN)  |  **Auditor:** c7-v-w3
- **Claim:** u1 face P_n Fourier zero on B^n\{0}; Delsarte LP bounds ||p||²<=theta^-n: n2 .09085197228(n2 target.0746797), n3 .02738429342(target.020408), insufficient; n1 collision analytic .230851<.273276; n2 vertex p2 support21 norm².063173,H2.846534 no violation; box-line F7² none, F7³ 8 allowed lines equality at n3; sparse search no violation.

### P10-A4 — No proof of any positive uniform beta/c>0 and no certified counterexample; all tested window candidates n1..5,s∈[u1,.6] have c>0,gap17>0; min c=.0980115451 at u1 hyperplane n3; max qx ratio .9332; some local minima not global; no finite-only Theta claim.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT NEGATIVE  |  **Auditor:** c7-v-w3
- **Claim:** No proof of any positive uniform beta/c>0 and no certified counterexample; all tested window candidates n1..5,s∈[u1,.6] have c>0,gap17>0; min c=.0980115451 at u1 hyperplane n3; max qx ratio .9332; some local minima not global; no finite-only Theta claim.

### A10-01 — New genuinely nonlinear conditional-entropy lower bound (w3), independently verified at tightest candidate: for a global minimizer p, KKT (Mp)_x=m on supp p and M_xx=1. Gibbs coupling q_xy=p_xp_yM_xy/m has BOTH marginals equal to p (row sum p_x(Mp)_x/m=p_x; symmetry gives columns; off support p_x=0). Conditional law Y|X=x has atom q_{x|x}/p_x=p_x/m=t_x, so H(Y|X)>=sum_x p_x h(p_x/m). Exact identity H(p)-L_n=H(Y|X)-nLambda_n ln(1/s) (since I_q=H(p)-H(Y|X)=L_n-nLambda ln1/s). Hence H(p)-L_n >= sum_x p_x h(p_x/m)-nLambda ln(1/s) =: CE. At u1 hyperplane n=3, m=theta^-3, p=1/49: my independent q construction gives max marginal error 1.04e-17, H=3.8918202981,L=3.5977856627,gap=.2940346354,HYX=.7440716824,nLambda ln1/s=.4500370470, sum p h(p/m)=.5674929087, CE RHS=+.1174558617>0 (actual gap .294). Uniform positivity of CE / any c>0 OPEN; max-atom bound p_x<=m alone insufficient. Rényi-monotonicity bounds trivial <=L_n; alpha->inf gives max atom only.

- **Pod/source:** A  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID EXACT NONLINEAR LOWER BOUND/IDENTITY (CE), POSITIVE AT TIGHTEST CANDIDATE; UNIFORM POSITIVITY UNPROVED; NOT A COMPLETE PROOF  |  **Auditor:** c7-v-w4
- **Claim:** New genuinely nonlinear conditional-entropy lower bound (w3), independently verified at tightest candidate: for a global minimizer p, KKT (Mp)_x=m on supp p and M_xx=1. Gibbs coupling q_xy=p_xp_yM_xy/m has BOTH marginals equal to p (row sum p_x(Mp)_x/m=p_x; symmetry gives columns; off support p_x=0). Conditional law Y|X=x has atom q_{x|x}/p_x=p_x/m=t_x, so H(Y|X)>=sum_x p_x h(p_x/m). Exact identity H(p)-L_n=H(Y|X)-nLambda_n ln(1/s) (since I_q=H(p)-H(Y|X)=L_n-nLambda ln1/s). Hence H(p)-L_n >= sum_x p_x h(p_x/m)-nLambda ln(1/s) =: CE. At u1 hyperplane n=3, m=theta^-3, p=1/49: my independent q construction gives max marginal error 1.04e-17, H=3.8918202981,L=3.5977856627,gap=.2940346354,HYX=.7440716824,nLambda ln1/s=.4500370470, sum p h(p/m)=.5674929087, CE RHS=+.1174558617>0 (actual gap .294). Uniform positivity of CE / any c>0 OPEN; max-atom bound p_x<=m alone insufficient. Rényi-monotonicity bounds trivial <=L_n; alpha->inf gives max atom only.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/agents/c7-a-w3/outputs/phase10_entropy_attack.json
  - runs/phase10/pod_a_algebraic/agents/c7-a-w3/README.md
  - runs/phase10/pod_v_verify/c7-v-w4/outputs/audit_entropy_ce.out
- **Laws checked:**
  - KKT for convex? global minimizer implies Mp>=m1 equality supp; q row marginal p_x(Mp)_x/m=p_x; M symmetric => both marginals p
  - M_xx=1 => conditional atom Y=x is p_x/m; entropy >= binary entropy of any atom
  - I_q=H(X)-H(Y|X)=H(p)-HYX=L_n-nLambda ln1/s; identity H-L=HYX-nLambda ln1/s
  - CE follows; uniform positive lower bound on CE remains unproved
- **Exact checks / receipts:**
  - audit_entropy_ce.out on exact hyperplane support49: q marginals error1.04e-17, HYX=.7440716824, identity residual2.2e-16, sum p h=.5674929087, nLambda ln=.4500370470, CE=+.1174558617>0. Matches w3 output/w5 spot-check. Valid lower bound; not uniform proof/no counterexample.
- **Proof gaps:**
  - Uniform CE>0 or H>=L_n+c n all global minimizers not proved; CE depends on conditional entropy/tail beyond max atom; no counterexample.
- **Prior-art note:**
  - Phase9 entropy gap; phase10 w3 new identity.

### A10-02 — n=1 exact global minimizer and entropy gap on window (w2/w5): for rational s in [u1,3/5], exhaustive 127-support exact rational KKT enumeration shows least-entropy/global branch support S={0,1,2,3,5}, m1(s)=(1+s-s²)/(5-s-s²), D=1+s-s², p=[m/D,m(1-s)/D,m(1-s)/D,m/D,m] on S; exact examples s=.56 m=779/2579=.30205506, s=.58 3109/10209=.30453521, s=.6 31/101=.30693069, s=u1 .3014166092. Entropy H1.527638(u1),1.525958,.519033,1.511664; c=H-L1=.328376(u1),.330531(.6); gap17=H-(17/16)L1=.253422(u1),.256710(.6)>0. w5 rigorous Fraction interval cert over [.55495813208737,.6]: H-17/16L lower .11134, H2-17/16L lower .070474, H-2/3ln7 lower .13356, H2-2/3ln7 lower .092693; all positive. n=1 solved exactly (entropy min at p1; other u1 global minimizers have higher H; root notes lead multistart higher-H branches). No extension to n>=2.

- **Pod/source:** A  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED N=1 EXACT GLOBAL MINIMIZER + ENTROPY GAP ON WINDOW (W5 INTERVAL CERT); N1 ONLY; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** n=1 exact global minimizer and entropy gap on window (w2/w5): for rational s in [u1,3/5], exhaustive 127-support exact rational KKT enumeration shows least-entropy/global branch support S={0,1,2,3,5}, m1(s)=(1+s-s²)/(5-s-s²), D=1+s-s², p=[m/D,m(1-s)/D,m(1-s)/D,m/D,m] on S; exact examples s=.56 m=779/2579=.30205506, s=.58 3109/10209=.30453521, s=.6 31/101=.30693069, s=u1 .3014166092. Entropy H1.527638(u1),1.525958,.519033,1.511664; c=H-L1=.328376(u1),.330531(.6); gap17=H-(17/16)L1=.253422(u1),.256710(.6)>0. w5 rigorous Fraction interval cert over [.55495813208737,.6]: H-17/16L lower .11134, H2-17/16L lower .070474, H-2/3ln7 lower .13356, H2-2/3ln7 lower .092693; all positive. n=1 solved exactly (entropy min at p1; other u1 global minimizers have higher H; root notes lead multistart higher-H branches). No extension to n>=2.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/agents/c7-a-w2/outputs/entropy_gap_analysis.json
  - runs/phase10/pod_a_algebraic/agents/c7-a-w2/README.md
  - runs/phase10/pod_a_algebraic/agents/c7-a-w5/outputs/phase10_results.json
  - runs/phase10/pod_v_verify/c7-v-w4/outputs/audit_n1_collision.out
- **Laws checked:**
  - all KKT candidates exact rational supports; global min smallest lambda; concavity entropy min vertex
  - n1 formula m1 known; H,H2,c,gap17 computed exact intervals
  - w5 interval arithmetic includes [u1,.6] and Branch-A positivity
- **Exact checks / receipts:**
  - Read w2/w5 outputs; audit_n1_collision.out confirms n1 collision max .2308510081<target, p1 weights/H1.5276377848. Values at .56/.6 match w2 formula exact; w5 interval lower bounds positive. n=1 exact; no overclaim to n>=2. Root notes lead entropy_n1 at s=u1 H1.621 is higher-entropy branch not min; w2 p1 min H.
- **Proof gaps:**
  - n>=2 global optimality/entropy gap open; n1 result cannot extend automatically.
- **Prior-art note:**
  - Phase8/9 n1; phase10 exact support enumeration/interval cert.

### A10-03 — n=2 non-product minimizers; product ansatz fails for s>u1: exact rational KKT candidates: s=.56 m=.091162998 < m1²=.09123726, c=.215676,gap17=.281657; s=.58 m=.092265388<.09274170,c=.197340,gap17=.245738; s=.60 m=.093257070<.09420645,c=.181535,gap17=.214796; u1 m=.090851972 tied product,c=.224005,gap17=.298103. Since feasible candidates give m2<=candidate<m1², m2(s)<m1² for s>u1 in window (upper-bound statement; global optimality not certified). DNN copositive SDP lower bounds SCS m_DNN=.09085207(.56),.09085221(.58),.09085115(.60), slightly below candidates, bracket gap ~3.1e-4; global optimality n2 open. All c/gap17 positive; no counterexample. Full-support KKT product p1^{⊗n} has negative entries for s>u1; boundary supports win. Caution: local n2 s=.6 with c~.173 has higher m~.093264>candidate .09325707, not global, not counterexample.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT KKT CANDIDATES + N=2 NONPRODUCT M2<M1² FOR S>U1 (UPPER BOUND); GLOBAL OPTIMALITY OPEN; ALL C/GAP17 POSITIVE; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** n=2 non-product minimizers; product ansatz fails for s>u1: exact rational KKT candidates: s=.56 m=.091162998 < m1²=.09123726, c=.215676,gap17=.281657; s=.58 m=.092265388<.09274170,c=.197340,gap17=.245738; s=.60 m=.093257070<.09420645,c=.181535,gap17=.214796; u1 m=.090851972 tied product,c=.224005,gap17=.298103. Since feasible candidates give m2<=candidate<m1², m2(s)<m1² for s>u1 in window (upper-bound statement; global optimality not certified). DNN copositive SDP lower bounds SCS m_DNN=.09085207(.56),.09085221(.58),.09085115(.60), slightly below candidates, bracket gap ~3.1e-4; global optimality n2 open. All c/gap17 positive; no counterexample. Full-support KKT product p1^{⊗n} has negative entries for s>u1; boundary supports win. Caution: local n2 s=.6 with c~.173 has higher m~.093264>candidate .09325707, not global, not counterexample.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/agents/c7-a-w2/outputs/entropy_gap_analysis.json
  - runs/phase10/pod_a_algebraic/agents/c7-a-w2/README.md
  - runs/phase10/pod_a_algebraic/PHASE10_RESULTS.md §3
- **Laws checked:**
  - feasible exact rational KKT candidate p2 satisfies primal/dual KKT; m2<=its energy strictly below m1²
  - DNN copositive SDP gives lower bound only; SCS gap ~3e-4 cannot certify global minimizer
  - entropy gap computed from candidate; local higher-energy point not admissible as global counterexample
- **Exact checks / receipts:**
  - Read w2 output/README; w5 peer check confirms n2 table consistent, DNN gap remains, any c nonpositive false. w4 multistart best m values at s>u1 match/above w2 candidates; root corrects local-min trap. Exact values and inequalities checked; feasibility exact reported in phase9 data; no global certificate.
- **Proof gaps:**
  - n2 global optimality not certified (DNN gap ~3e-4); no n>=2 entropy-gap proof; local-minima caution.
- **Prior-art note:**
  - Phase9 n2 minimizers; phase10 w2 exact analysis.

### A10-04 — u1 face P_n LP/vertex structure (w1): Fourier zeros on B^n\{0}, B={0,±1,±2}; affine dim7^n-5^n (my audit_face_dims n2 rank24/kernel25/affine24; n3 124/219/218). Box-line enumeration: F7² has 8 projective lines all meeting B²\{0} => no uniform line subgroup in P2; F7³ has57 lines, exactly8 avoid B³\{0} (examples span(1,2,3) etc), their 49-point orthogonal hyperplanes give equality norm²=1/49,H=ln49. Tensor Delsarte LP norm² upper bounds n1 .3014166=theta^-1, n2 Smin4.451746642 => norm²<=.0908520 (H2>=2.398524), n3 Smin9.392812644=>norm²<=.0273843 (H2>=3.597786), all below floors .0746797/.020408 (so insufficient). Nonlinear n2 vertex p2 support21: norm²=.0631731563<=floor.0746797, H=2.8465343>=floor2.594547>=17/16 L2=2.548432; Frank-Wolfe 120 LP starts +6 SLSQP best norm²=.0631731563/minH=2.846534 at p2; sparse reweighted-L1 n2 support24 norm².054632,H3.008276; n3 support125 norm².012202,H4.564556; no violation. Samples/relaxations only; no proof.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT FINITE STRUCTURE + LP/SEARCH NEGATIVE: LP TOO WEAK; NONLINEAR P2 PASSES; BOX-LINE ENUMERATION EXACT FOR LINES; GENERAL FLOOR OPEN  |  **Auditor:** c7-v-w4
- **Claim:** u1 face P_n LP/vertex structure (w1): Fourier zeros on B^n\{0}, B={0,±1,±2}; affine dim7^n-5^n (my audit_face_dims n2 rank24/kernel25/affine24; n3 124/219/218). Box-line enumeration: F7² has 8 projective lines all meeting B²\{0} => no uniform line subgroup in P2; F7³ has57 lines, exactly8 avoid B³\{0} (examples span(1,2,3) etc), their 49-point orthogonal hyperplanes give equality norm²=1/49,H=ln49. Tensor Delsarte LP norm² upper bounds n1 .3014166=theta^-1, n2 Smin4.451746642 => norm²<=.0908520 (H2>=2.398524), n3 Smin9.392812644=>norm²<=.0273843 (H2>=3.597786), all below floors .0746797/.020408 (so insufficient). Nonlinear n2 vertex p2 support21: norm²=.0631731563<=floor.0746797, H=2.8465343>=floor2.594547>=17/16 L2=2.548432; Frank-Wolfe 120 LP starts +6 SLSQP best norm²=.0631731563/minH=2.846534 at p2; sparse reweighted-L1 n2 support24 norm².054632,H3.008276; n3 support125 norm².012202,H4.564556; no violation. Samples/relaxations only; no proof.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/agents/c7-a-w1/outputs/03_delsarte_lp_nd.json
  - runs/phase10/pod_a_algebraic/agents/c7-a-w1/outputs/01_box_line_check.log
  - runs/phase10/pod_a_algebraic/agents/c7-a-w1/outputs/04_n2_face_opt.json
  - runs/phase10/pod_a_algebraic/agents/c7-a-w1/README.md
- **Laws checked:**
  - projective line count F7²:(49-1)/6=8; F7³:(343-1)/6=57; avoid B^n\{0}
  - Delsarte LP upper bound theta^-n inferior to collision target; p2 feasibility residual1.5e-15
  - norm2 <=7^{-2n/3} implies H2 floor; p2 passes both; sparse iterations partial
- **Exact checks / receipts:**
  - Read w1 outputs/log/README; box-line n2 avoiding0,n3 avoiding8 matches Pod S allowed-lines8; audit_face_dims verifies dims; p2 values match phase8/9; Delsarte values match w3/w1 phase8 w4; no counterexample. w1 04 output mislabels affine_dim=25 (should24; constraint_rank24; kernel25); root doesn't use this label; immaterial. No proof.
- **Proof gaps:**
  - Linear/tensor LP insufficient; no nonlinear proof/counterexample; sparse search partial; n>=3 full face open.
- **Prior-art note:**
  - Phase8/9 face/LP; phase10 box-line/Delsarte.

### A10-05 — Nonconvex multistart search n=1..5, s∈[u1,.6] (w4 + lead): 25 configs, any_violation=false, overall_violations=[]; all tested H/gap17/c positive. min c per config: n1 .32838-.33053; n2 .181535-.224005; n3 .098011-.328376 (minimum at u1 hyperplane); n4 .181535-.328376; n5 .14426-.21414; max qx ratio .9332 (n3 u1 hyperplane). Correlated/non-product beats product for s>u1; all pass floors. Some local minima (e.g. n2 s=.6 c≈.173 with m≈.093264>candidate .09325707; lead n1 higher-H branches) are not global and not counterexamples; only global minimizers enter entropy gap. Finite sample, not proof; no counterexample.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE MULTISTART NEGATIVE: NO VIOLATION N1-5; MIN C .0980115451; LOCAL TRAPS CORRECTLY EXCLUDED; NOT PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Nonconvex multistart search n=1..5, s∈[u1,.6] (w4 + lead): 25 configs, any_violation=false, overall_violations=[]; all tested H/gap17/c positive. min c per config: n1 .32838-.33053; n2 .181535-.224005; n3 .098011-.328376 (minimum at u1 hyperplane); n4 .181535-.328376; n5 .14426-.21414; max qx ratio .9332 (n3 u1 hyperplane). Correlated/non-product beats product for s>u1; all pass floors. Some local minima (e.g. n2 s=.6 c≈.173 with m≈.093264>candidate .09325707; lead n1 higher-H branches) are not global and not counterexamples; only global minimizers enter entropy gap. Finite sample, not proof; no counterexample.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/agents/c7-a-w4/outputs/phase10_search.json
  - runs/phase10/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase10/pod_a_algebraic/PHASE10_RESULTS.md §4
- **Laws checked:**
  - multistart energies/entropies checked against H>=17/16 L, c>0, qx<=m^{1/16}
  - global-minimizer quantifier: higher-energy local point cannot refute; compare m candidates
- **Exact checks / receipts:**
  - Read w4 output/configs and root; w5 peers confirms any_violation false; root identifies lead local-min traps correctly. min c .0980115451 matches exact u1 hyperplane; max qx ratio .933165 matches .74525/.798627. Finite search only.
- **Proof gaps:**
  - Finite random starts; n>=3/n4/n5 global minimizers mostly uncertified; no all-n proof/counterexample.
- **Prior-art note:**
  - Phase8/9 searches; phase10 w4/lead.

### A10-06 — Independent w5 verification/certification: definitions consistent (I_q=L_n-nLambda ln1/s=KL(q||p⊗p)>=0; qx=norm²/m; H2=L_n+ln1/qx; qx<=m^{1/16}<=>norm²<=m^{17/16}<=>H2>=17/16L_n). u1 hyperplane n3 exact KKT: W1 PSD eigenvalues [2.109916,1.692021,.753020,0,0,.753020,1.692021]; W3p=m1 all343 states max dev6.94e-18; m=theta^-3; H=ln49,L=3lnθ,c=.0980115451,gap17+.0691730, qx/m^{1/16}=.933165. 11 Pod E candidate rows all pass H/gap17/qx; cap-collision all pass. n1 exact rational grid (s=14/25,57/100,58/100,59/100,3/5) all Branch-A global and four floors positive. Rigorous Fraction ln interval cert over [.55495813208737,.6]: H-17/16L in [.11134,3.7887], H2-17/16L in [.070474,.30748], H-2/3ln7 in [.13356,3.7027], H2-2/3ln7 in [.092693,.22150]; qx interval [.684728,.862352]; lower bounds positive. Validation only for n1/known candidates/hyperplane; no n>=2 global proof/counterexample.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID INDEPENDENT VERIFICATION/CERTIFICATION: HYPERPLANE EXACT, 11 CANDIDATES PASS, N1 INTERVAL FLOORS POSITIVE; NO N>=2 PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Independent w5 verification/certification: definitions consistent (I_q=L_n-nLambda ln1/s=KL(q||p⊗p)>=0; qx=norm²/m; H2=L_n+ln1/qx; qx<=m^{1/16}<=>norm²<=m^{17/16}<=>H2>=17/16L_n). u1 hyperplane n3 exact KKT: W1 PSD eigenvalues [2.109916,1.692021,.753020,0,0,.753020,1.692021]; W3p=m1 all343 states max dev6.94e-18; m=theta^-3; H=ln49,L=3lnθ,c=.0980115451,gap17+.0691730, qx/m^{1/16}=.933165. 11 Pod E candidate rows all pass H/gap17/qx; cap-collision all pass. n1 exact rational grid (s=14/25,57/100,58/100,59/100,3/5) all Branch-A global and four floors positive. Rigorous Fraction ln interval cert over [.55495813208737,.6]: H-17/16L in [.11134,3.7887], H2-17/16L in [.070474,.30748], H-2/3ln7 in [.13356,3.7027], H2-2/3ln7 in [.092693,.22150]; qx interval [.684728,.862352]; lower bounds positive. Validation only for n1/known candidates/hyperplane; no n>=2 global proof/counterexample.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/agents/c7-a-w5/outputs/phase10_results.json
  - runs/phase10/pod_a_algebraic/agents/c7-a-w5/README.md
  - runs/phase10/pod_a_algebraic/agents/c7-a-w5/scripts/entropy_cert.py
- **Laws checked:**
  - hyperplane KKT convex QP: W1/W3 PSD and W3p=m1 => global minimizer
  - interval logs rational and Branch-A formulas exact on bracket; positivity margins certified for n1
  - definitions and thresholds checked
- **Exact checks / receipts:**
  - Read w5 outputs/README; my independent audit_entropy_ce.out reproduces hyperplane q marginals/CE; audit_n1_collision.out reproduces n1 formula/H; audit_face_dims matches. w5 interval arithmetic is code-reported rigorous; not fully reimplemented by me but values consistent. No overclaim; n1 only for interval cert.
- **Proof gaps:**
  - n>=2 global minimizers not certified; general entropy gap/all-n proof open; no counterexample.
- **Prior-art note:**
  - Phase10 w5 independent audit.

### A10-07 — Pod A phase10 root/docs/overclaim audit: PHASE10_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, STATUS present by16:25; agents lead+w1-w5 README/submission/scripts/outputs present. Root explicitly: no proof any positive uniform beta/c>0, no certified counterexample, no finite-level Theta, corridor unchanged; n1 exact; n2 global open; CE uniform positivity open; u1 face floor open; new results scoped. Minor notes: w1 04_n2_face_opt.json labels affine_dim=25 while rank24/kernel25 => correct affine dim24 (root correctly states7^n-5^n); root §3 phrase 'unique global support S' means least-entropy/min-H global branch—at u1 other global minimizers exist (all c>=p1; root parenthetical/w2 state this); lead entropy_n1 at u1 H1.621 is higher-entropy branch, root correctly defers to w2 p1 H1.527638. No overclaim affecting conclusions.

- **Pod/source:** A  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: HONEST OPEN/NO-PROOF/NO-COUNTEREXAMPLE ROOT; MINOR LABEL/WORDING NOTES IMMATERIAL; NO OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase10 root/docs/overclaim audit: PHASE10_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, STATUS present by16:25; agents lead+w1-w5 README/submission/scripts/outputs present. Root explicitly: no proof any positive uniform beta/c>0, no certified counterexample, no finite-level Theta, corridor unchanged; n1 exact; n2 global open; CE uniform positivity open; u1 face floor open; new results scoped. Minor notes: w1 04_n2_face_opt.json labels affine_dim=25 while rank24/kernel25 => correct affine dim24 (root correctly states7^n-5^n); root §3 phrase 'unique global support S' means least-entropy/min-H global branch—at u1 other global minimizers exist (all c>=p1; root parenthetical/w2 state this); lead entropy_n1 at u1 H1.621 is higher-entropy branch, root correctly defers to w2 p1 H1.527638. No overclaim affecting conclusions.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/PHASE10_RESULTS.md
  - runs/phase10/pod_a_algebraic/PHASE10_BLOCKER.md
  - runs/phase10/pod_a_algebraic/PHASE10_LEDGER.md
  - runs/phase10/pod_a_algebraic/STATUS.md
  - runs/phase10/pod_a_algebraic/agents/c7-a-w1/outputs/04_n2_face_opt.json
- **Laws checked:**
  - root vs workers receipts; check exact/sample/open labels; check affine dim and global branch wording
- **Exact checks / receipts:**
  - Read root/workers; audit_face_dims gives n2 affine24 confirming w1 label typo; audit_n1_collision gives p1 H1.527638; root/w2 consistent; w5 peer checks no errors. Minor notes only; no overclaim.
- **Proof gaps:**
  - Uniform entropy gap/all-n proof open; n2 global cert open; no unconditional Theta; no counterexample.
- **Prior-art note:**
  - Phase10 Pod A root.

### A10-08 — Pod A phase10 overall: independent algebraic/optimization/nonconic attack obtains no proof and no certified counterexample to entropy-gap H>=(17/16)L_n, any c>0, or collision qx<=m^{1/16}. New: CE nonlinear lower bound positive at tightest candidate; n1 exact and interval-certified; n2 exact KKT nonproduct beats product s>u1 but global open; box-line/Delsarte LP insufficient; multistart no violations; w5 verification. No G_p/Q_H new bounds claimed this phase; no Theta improvement; corridor 3.2588407547461085..3.3176672073940954.

- **Pod/source:** A  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE POD A: NO PROOF OF ENTROPY-GAP/WEAK TRMI; NO CERTIFIED COUNTEREXAMPLE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase10 overall: independent algebraic/optimization/nonconic attack obtains no proof and no certified counterexample to entropy-gap H>=(17/16)L_n, any c>0, or collision qx<=m^{1/16}. New: CE nonlinear lower bound positive at tightest candidate; n1 exact and interval-certified; n2 exact KKT nonproduct beats product s>u1 but global open; box-line/Delsarte LP insufficient; multistart no violations; w5 verification. No G_p/Q_H new bounds claimed this phase; no Theta improvement; corridor 3.2588407547461085..3.3176672073940954.
- **Evidence files:**
  - runs/phase10/pod_a_algebraic/PHASE10_RESULTS.md
  - runs/phase10/pod_a_algebraic/PHASE10_BLOCKER.md
- **Laws checked:**
  - all claims conditional/finite/exact only as labelled; no unconditional Theta
- **Exact checks / receipts:**
  - Root read; independent receipts audit_entropy_ce.out/audit_n1_collision.out/audit_face_dims.out consistent. No complete proof; no certified counterexample.
- **Proof gaps:**
  - Uniform c>0/CE positivity; H>=(17/16)L_n; u1-face collision; n>=2 global minimizers; s>u1; all-n proof.
- **Prior-art note:**
  - Phase9; phase10 Pod A.

### S10-01 — Pod S phase10 relevant exact/structural claims: n3 allowed Fourier lines exactly8, allowed planes0; their orthogonal hyperplanes give56 affine hyperplane cosets support49 uniform with H=ln49,collision1/49 equality; mixtures collision<=1/49,H>=ln49. p_H single-point swap isolation: all49*294=14406 supports (H\{x})∪{y} solved, feasible nonnegative0; rank A_H=49 full so removing points alone infeasible; p_H isolated among size49 by single swaps (finite exact-numeric check). Max-atom LP n3 max p0=theta^-3=.0273842934 at support125 vertex H4.5090215,collision.0128224<1/49; so p_x<=1/49 is false at n3 (only p_x<=theta^-n true). n2 maxatom theta^-2=.0908519723 at support24 H2.9744604,collision.05710253<target. w3 max-atom entropy bound H>=2.40164894>L2=2.39852378 but <(17/16)L2=2.54843151; max-atom alone cannot prove weak gap. No proof/no counterexample.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT/FINITE STRUCTURAL EVIDENCE: 8 LINES/0 PLANES/56 COSETS, EQUALITY HYPERPLANE, FINITE SWAP ISOLATION, MAX-ATOM TOO WEAK; NO FLOOR PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase10 relevant exact/structural claims: n3 allowed Fourier lines exactly8, allowed planes0; their orthogonal hyperplanes give56 affine hyperplane cosets support49 uniform with H=ln49,collision1/49 equality; mixtures collision<=1/49,H>=ln49. p_H single-point swap isolation: all49*294=14406 supports (H\{x})∪{y} solved, feasible nonnegative0; rank A_H=49 full so removing points alone infeasible; p_H isolated among size49 by single swaps (finite exact-numeric check). Max-atom LP n3 max p0=theta^-3=.0273842934 at support125 vertex H4.5090215,collision.0128224<1/49; so p_x<=1/49 is false at n3 (only p_x<=theta^-n true). n2 maxatom theta^-2=.0908519723 at support24 H2.9744604,collision.05710253<target. w3 max-atom entropy bound H>=2.40164894>L2=2.39852378 but <(17/16)L2=2.54843151; max-atom alone cannot prove weak gap. No proof/no counterexample.
- **Evidence files:**
  - runs/phase10/pod_s_spectral/PHASE10_RESULTS.md §2,§3
  - runs/phase10/pod_s_spectral/w2_counterexample_search/outputs/01_max_atom_hyperplanes.json
  - runs/phase10/pod_s_spectral/w2_counterexample_search/outputs/02_swap_trade_summary.json
  - runs/phase10/pod_s_spectral/w3_n2_cert/outputs/01_entropy_floor.json
- **Laws checked:**
  - F7^3 57 projective lines, 8 avoid B^3\{0}; orthogonal hyperplane uniform in P3 equality
  - max-atom LP vertex values; p_x<=theta^-n global KKT bound; entropy fill lower bound
  - single-swap support rank/solve finite test
- **Exact checks / receipts:**
  - Read Pod S root/w2/w3 outputs; Pod A w1 independent box-line check: n2 avoiding0,n3 avoiding8 matches; my phase9/10 audit_face_dims dims match; w5 phase10 audit verifies hyperplane/p2 etc; p_H equality exact phase6. Single swaps numeric finite reported; no overclaim. Some numeric details finite; no proof.
- **Proof gaps:**
  - p_H isolation only single swaps finite; max atom insufficient; general face floor/counterexample open.
- **Prior-art note:**
  - Phase8/9 face; phase10 Pod S structural.

### S10-02 — Pod S degree-2 copositive S+N SDP audit and correction: setup A25x49 rank25, Ap=b=e0, S PSD,N>=0,S+N=-I-A^TMA,b^TMb=-c => norm²<=c upper bound; meaningful SDP MINIMIZES c (Minimize(-b^TMb)). Corrected minimal feasible c: SCS .0908519722814, CLARABEL .0908519729058, matching theta^-2=.0908519722822 within ~6e-10; fixed c<=.09/target infeasible in SCS (CLARABEL solver error low c in lead setup); gap to target .0746797084 is .0161723. Thus degree2 S+N relaxation too weak, recovers max-atom theta^-2, no collision proof. Earlier 'unbounded' JSON was objective-direction bug: literal maximize c gives M=-lambda bb^T,S=0,N=-I+lambda11^T, c=lambda unbounded for lambda>=1; w5/root corrected. No overclaim in final root; no certificate.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTED SDP NEGATIVE: MINIMAL S+N C=THETA^-2>.TARGET; NO COLLISION PROOF; EARLIER UNBOUNDED OBJECTIVE-DIRECTION BUG DOCUMENTED/RETRACTED  |  **Auditor:** c7-v-w4
- **Claim:** Pod S degree-2 copositive S+N SDP audit and correction: setup A25x49 rank25, Ap=b=e0, S PSD,N>=0,S+N=-I-A^TMA,b^TMb=-c => norm²<=c upper bound; meaningful SDP MINIMIZES c (Minimize(-b^TMb)). Corrected minimal feasible c: SCS .0908519722814, CLARABEL .0908519729058, matching theta^-2=.0908519722822 within ~6e-10; fixed c<=.09/target infeasible in SCS (CLARABEL solver error low c in lead setup); gap to target .0746797084 is .0161723. Thus degree2 S+N relaxation too weak, recovers max-atom theta^-2, no collision proof. Earlier 'unbounded' JSON was objective-direction bug: literal maximize c gives M=-lambda bb^T,S=0,N=-I+lambda11^T, c=lambda unbounded for lambda>=1; w5/root corrected. No overclaim in final root; no certificate.
- **Evidence files:**
  - runs/phase10/pod_s_spectral/PHASE10_RESULTS.md §3
  - runs/phase10/pod_s_spectral/w5_phase10_audit/outputs/copos_audit.log
  - runs/phase10/pod_s_spectral/w5_phase10_audit/README.md
- **Laws checked:**
  - S+N decomposition gives upper bound norm²<=c; must minimize c
  - at c=theta^-2 feasible SCS/CLARABEL; at target infeasible; S+N too weak
  - literal maximize c is unbounded trivial; corrected in root
- **Exact checks / receipts:**
  - Read Pod S root/w5 copos_audit.log; solver values and residuals recorded; phase10 root explicitly retracts unbounded interpretation and reports min c. Consistent with phase9 max atom/autocorr theta^-n. No valid copositive proof; no counterexample.
- **Proof gaps:**
  - Degree2 S+N insufficient; higher-degree/no copositive certificate; floor open/no counterexample.
- **Prior-art note:**
  - Phase9 PSD obstruction; phase10 Pod S w1/w5 copositive audit.

### S10-03 — Pod S phase10 overall: no proof and no counterexample for strong collision ||p||²<=7^{-2n/3}, weak collision ||p||²<=theta^{-17n/16}, or weak entropy gap H>=(17/16)L_n; vertex/character structure gives new finite obstructions/isolation; naive copositive S+N SDP invalid/too weak; all known n<=4 samples pass both targets; corridor unchanged; no finite-only C7 claim; no H3/closure advance. Pod A phase10 independently agrees no proof/no certified counterexample. Corridor unchanged.

- **Pod/source:** S  |  **Verdict class:** **OPEN**  |  **Raw verdict:** PRIOR/OPEN CORROBORATION: NO PROOF/NO COUNTEREXAMPLE; NO H3/CLOSURE ADVANCE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase10 overall: no proof and no counterexample for strong collision ||p||²<=7^{-2n/3}, weak collision ||p||²<=theta^{-17n/16}, or weak entropy gap H>=(17/16)L_n; vertex/character structure gives new finite obstructions/isolation; naive copositive S+N SDP invalid/too weak; all known n<=4 samples pass both targets; corridor unchanged; no finite-only C7 claim; no H3/closure advance. Pod A phase10 independently agrees no proof/no certified counterexample. Corridor unchanged.
- **Evidence files:**
  - runs/phase10/pod_s_spectral/PHASE10_RESULTS.md
- **Laws checked:**
  - Pod S root labels exact vs finite vs open; no unconditional Theta
  - H3/closure no new claim; phase6 rigorous lower C bounds stand (H3 universal C open)
- **Exact checks / receipts:**
  - Read root; w5 audit; consistent with Pod A. No proof/counterexample; no H3 claim. Corridor unchanged.
- **Proof gaps:**
  - Collision/entropy floors and weak TRMI open; H3 universal C open; s>u1 open.
- **Prior-art note:**
  - Phase9/10 Pod S.

### ALL10-01 — FINAL ANSWER phase10: NO complete proof of Theta(C7) exists in audited Pod A or Pod S phase10 material; no certified counterexample to entropy-gap/weak TRMI. Pod A independent attack obtains new nonlinear CE bound H-L>=sum p h(p/m)-nLambda ln1/s, positive +.11745586 at tightest u1 hyperplane n3 (actual gap .2940), but uniform positivity unproved; n1 exact global minimizer and rigorous interval entropy gap proved; n2 exact rational KKT candidates show m2<m1² for s>u1 and all c/gap17 positive, but global optimality open (DNN gap~3e-4); u1-face box-line enumeration (n2 0/n3 8 allowed lines), Delsarte LP bounds theta^-n insufficient, nonlinear n2 p2 passes, multistart n1-5 no violations; local higher-energy traps correctly excluded. Pod S structural: 8 allowed lines/0 planes/56 cosets equality, p_H single-swap isolation14406 none feasible, max-atom too weak, copositive S+N minimal c=theta^-2>.target (unbounded bug corrected); no proof/no counterexample. CE/entropy-gap H>=(17/16)L_n/all-n positive c remain OPEN; no unconditional Theta; H3 unchanged (universal C open no upper; rigorous lower C>=1.444393409 Paley13 etc); corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. No finite-only Theta claim.

- **Pod/source:** ALL  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); NEW VALID CE NONLINEAR BOUND AND N1 EXACT ENTROPY GAP; N2 KKT NONPRODUCT BUT GLOBAL OPEN; NO CERTIFIED COUNTEREXAMPLE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase10: NO complete proof of Theta(C7) exists in audited Pod A or Pod S phase10 material; no certified counterexample to entropy-gap/weak TRMI. Pod A independent attack obtains new nonlinear CE bound H-L>=sum p h(p/m)-nLambda ln1/s, positive +.11745586 at tightest u1 hyperplane n3 (actual gap .2940), but uniform positivity unproved; n1 exact global minimizer and rigorous interval entropy gap proved; n2 exact rational KKT candidates show m2<m1² for s>u1 and all c/gap17 positive, but global optimality open (DNN gap~3e-4); u1-face box-line enumeration (n2 0/n3 8 allowed lines), Delsarte LP bounds theta^-n insufficient, nonlinear n2 p2 passes, multistart n1-5 no violations; local higher-energy traps correctly excluded. Pod S structural: 8 allowed lines/0 planes/56 cosets equality, p_H single-swap isolation14406 none feasible, max-atom too weak, copositive S+N minimal c=theta^-2>.target (unbounded bug corrected); no proof/no counterexample. CE/entropy-gap H>=(17/16)L_n/all-n positive c remain OPEN; no unconditional Theta; H3 unchanged (universal C open no upper; rigorous lower C>=1.444393409 Paley13 etc); corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954. No finite-only Theta claim.
- **Evidence files:**
  - runs/phase10/pod_v_verify/c7-v-w4/submission.md
  - runs/phase10/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - CE identity/lower bound valid; n1 exact; n2 KKT nonproduct upper bound; global n2 open
  - Delsarte/SDP/copositive insufficient; box-line/swap finite; no proof/counterexample
  - no unconditional Theta, corridor unchanged, H3 open
- **Exact checks / receipts:**
  - Independent outputs audit_entropy_ce.out (q marginals error1.04e-17; identity residual2.2e-16; CE RHS .1174558617; HYX .74407168), audit_n1_collision.out (collision .2308510081<.2732759; H1.527638), audit_face_dims.out (n2 rank24/kernel25/affine24; n3 rank124/kernel219/affine218). Read Pod A root/w1-w5 and Pod S root/w2/w3/w5; values consistent; minor label/wording notes not material. No complete proof; no certified counterexample; no Theta bound.
- **Proof gaps:**
  - Uniform CE>0 or H>=L_n+c n/all-n; H>=(17/16)L_n; collision floor; n>=2 global optimality; u1 face; s>u1; H3 universal C; no Theta bound.
- **Prior-art note:**
  - Phase9; phase10 Pod A/Pod S.

### P10-ENTROPY-GAP-NO-PROOF — Phase10 grand proof sprint: any proof of uniform beta>0 TRMI, H>=L_n+c n, PZ E2 lemma, H>=17/16L, or certified-global counterexample?

- **Pod/source:** Pod E root/w1-w5, Pod S root/w1-w5, Pod A w1-w5  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN: NO ENTROPY-GAP PROOF AND NO CERTIFIED-GLOBAL COUNTEREXAMPLE; ALL MECHANISMS INSUFFICIENT  |  **Auditor:** c7-v-w5
- **Claim:** Phase10 grand proof sprint: any proof of uniform beta>0 TRMI, H>=L_n+c n, PZ E2 lemma, H>=17/16L, or certified-global counterexample?
- **Laws checked:**
  - Pod_E
  - Pod_S
  - Pod_A
  - searches
- **Exact checks / receipts:**
  - no proof of any positive beta/gap/PZ; no certified-global counterexample
  - all known window candidates pass; outside crystals fail
  - search no violation; no complete proof
- **Proof gaps:**
  - global minimizer certification n2/n3; nonlinear all-n entropy/collision proof; s>u1 global; no uniform beta
- **Prior-art note:**
  - entropy programme phases0-9 carried
- **Notes:**
  - no proof of any positive beta/gap/PZ; no certified-global counterexample
  - all known window candidates pass; outside crystals fail
  - search no violation; no complete proof

### P10-N2-ENTROPY-FLOOR-FRAGMENT — Finite n=2 fragment: max-atom LP M1=θ^{-2}=.0908519722822264 on P2 ⇒ fill bound H(p)>=2.4016489394 > L2=2lnθ=2.3985237752 for all p∈P2; margin+.00312516.

- **Pod/source:** Pod S w3 + my independent recomputation  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/LP-NUMERIC FINITE N=2 FRAGMENT; NOT UNIFORM BETA/ALL-N PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Finite n=2 fragment: max-atom LP M1=θ^{-2}=.0908519722822264 on P2 ⇒ fill bound H(p)>=2.4016489394 > L2=2lnθ=2.3985237752 for all p∈P2; margin+.00312516.
- **Laws checked:**
  - logic
  - scope
- **Exact checks / receipts:**
  - independent Hfill2.401648939>L22.398523775 verified; margin.00312516; not17/16L
  - LP no rational dual cert; n2 only; no uniform beta/proof
- **Proof gaps:**
  - LP dual certification absent; only n2 u1 H>=L_n; target17/16L and collision open
- **Prior-art note:**
  - entropy phase9/10
- **Notes:**
  - independent Hfill2.401648939>L22.398523775 verified; margin.00312516; not17/16L
  - LP no rational dual cert; n2 only; no uniform beta/proof

### P10-COPOSITIVE-SDP-OBSTRUCTION — Degree-2 copositive S+N relaxation for n2 collision target: any valid upper certificate below θ^{-2}?

- **Pod/source:** Pod S lead/w1/w5 audit + my read  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE OBSTRUCTION / FORMULATION CORRECTION: COPOSITIVE SDP GIVES Θ^{-2} NOT TARGET  |  **Auditor:** c7-v-w5
- **Claim:** Degree-2 copositive S+N relaxation for n2 collision target: any valid upper certificate below θ^{-2}?
- **Laws checked:**
  - status
  - scope
- **Exact checks / receipts:**
  - w5 corrected min c=.0908519729≈θ^-2>target; feasibility target/.09 infeasible; no valid certificate
  - lead unbounded formulation invalid/free directions; w5 audit resolves
  - no proof/counterexample
- **Proof gaps:**
  - no higher-degree SOS/copositive proof; no certificate below target
- **Prior-art note:**
  - Pod S phase10
- **Notes:**
  - w5 corrected min c=.0908519729≈θ^-2>target; feasibility target/.09 infeasible; no valid certificate
  - lead unbounded formulation invalid/free directions; w5 audit resolves
  - no proof/counterexample

### P10-NEW-INEQUALITY-PODA — New information-theoretic lower bound: KKT q marginals=p; H(p)-L_n=H(Y|X)-nΛ_n ln(1/s) >= sum_x p_x h(p_x/m_n)-nΛ_n ln(1/s); positive +.11745586 at u1 H n3.

- **Pod/source:** Pod A w3 + my logical audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID FRAGMENT/CONDITIONAL LOWER BOUND; UNIFORM POSITIVITY OPEN  |  **Auditor:** c7-v-w5
- **Claim:** New information-theoretic lower bound: KKT q marginals=p; H(p)-L_n=H(Y|X)-nΛ_n ln(1/s) >= sum_x p_x h(p_x/m_n)-nΛ_n ln(1/s); positive +.11745586 at u1 H n3.
- **Laws checked:**
  - derivation
  - scope
- **Exact checks / receipts:**
  - identity/inequality derivation valid; hyperplane RHS+.11745586>0 actual gap.29403
  - uniform positivity unproved; cap alone insufficient; no proof
- **Proof gaps:**
  - uniform positivity of RHS; no all-n/s>u1 proof; no uniform beta
- **Prior-art note:**
  - Pod A phase10
- **Notes:**
  - identity/inequality derivation valid; hyperplane RHS+.11745586>0 actual gap.29403
  - uniform positivity unproved; cap alone insufficient; no proof

### P10-CARRIED-ALPHA-AND-THETA — carried alpha(Q_H^2)=21 status and theta(Q)/Theta(C7) status.

- **Pod/source:** carried Phase9 alpha=21 + my Phase9 independent audit; no Pod L phase10 dir  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE THEOREM (INDEPENDENT SOLVER REPRODUCTION PHASE9); NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(Q_H^2)=21 status and theta(Q)/Theta(C7) status.
- **Laws checked:**
  - alpha
  - theta
  - no_podT
- **Exact checks / receipts:**
  - alpha=21 carried and independently confirmed phase9; no new phase10 claim
  - finite only; theta(Q),Theta(C7) open
  - no Pod T phase10
- **Proof gaps:**
  - theta-tightness open; no all-n rate; no Theta(C7) bound
- **Prior-art note:**
  - Phase9 alpha proof
- **Notes:**
  - alpha=21 carried and independently confirmed phase9; no new phase10 claim
  - finite only; theta(Q),Theta(C7) open
  - no Pod T phase10

### P10-PRIOR-ART-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior art/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior internal/classical
  - hygiene: derivative identity corrected; copositive min-c correction; n2 fragment LP-numeric scope; no overclaim from Pods E/S/A
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior internal/classical
  - hygiene: derivative identity corrected; copositive min-c correction; n2 fragment LP-numeric scope; no overclaim from Pods E/S/A
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (18 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_copos_cert/README.md`, `pod_s_spectral/w1_copos_cert/submission.md`, `pod_s_spectral/w2_counterexample_search/README.md`, `pod_s_spectral/w2_counterexample_search/outputs/02_swap_trade_summary.json`, `pod_s_spectral/w2_counterexample_search/submission.md`, `pod_s_spectral/w3_n2_cert/README.md`, `pod_s_spectral/w3_n2_cert/submission.md`, `pod_s_spectral/w4_proof_structure/README.md`, `pod_s_spectral/w4_proof_structure/submission.md`, `pod_s_spectral/w5_phase10_audit/README.md`, `pod_s_spectral/w5_phase10_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE10_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase9.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase9.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase10_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase10_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase10_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (17 candidate-bearing docs): `pod_a_algebraic/PHASE10_BLOCKER.md`, `pod_a_algebraic/PHASE10_LEDGER.md`, `pod_a_algebraic/POD_REPORT.json`, `pod_a_algebraic/POD_REPORT.md`, `pod_a_algebraic/agents/c7-a-w1/README.md`, `pod_a_algebraic/agents/c7-a-w1/outputs/05_sparse_reweighted_l1_summary.json`, `pod_a_algebraic/agents/c7-a-w1/submission.json`, `pod_a_algebraic/agents/c7-a-w2/README.md`, `pod_a_algebraic/agents/c7-a-w2/submission.json`, `pod_a_algebraic/agents/c7-a-w3/README.md`, `pod_a_algebraic/agents/c7-a-w3/submission.json`, `pod_a_algebraic/agents/c7-a-w4/README.md`, `pod_a_algebraic/agents/c7-a-w4/submission.json`, `pod_a_algebraic/agents/c7-a-w5/README.md`, `pod_a_algebraic/agents/c7-a-w5/submission.json`, `pod_a_algebraic/agents/lead/README.md`, `pod_a_algebraic/agents/lead/submission.json`

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


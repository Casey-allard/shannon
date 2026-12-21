# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T21:34:18+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **37**. Canonical verdict classes: `CONDITIONAL`=4, `OPEN`=4, `OVERCLAIM`=1, `PRIOR_ART`=2, `PROVED_FRAGMENT`=4, `REFUTED`=6, `VALID_FRAGMENT`=16.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P11-CAL-01 — Phase-11 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase11 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase11/pod_v_verify/lead/outputs/pod_v_harness_p11.json
  - runs/phase11/pod_v_verify/lead/outputs/check_pod_l_constants_p11.json
  - runs/phase11/pod_v_verify/lead/outputs/check_msquad47_p11.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P11-STATE — Phase-11 starting state: no entropy-gap/weak-TRMI/PZ proof or counterexample; Gibbs-coupling CE inequality pointwise valid, uniform positivity open; n=2 nonproduct KKT candidates m2<m1² but global optimality not certified; alpha(Q_H²)=21 exact finite; theta-tightness open

- **Pod/source:** carried Phase-10 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-11 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-10 consensus carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. NO proof of any uniform beta>0 TRMI, H>=L_n+c n c>0, PZ E2 condition, H>=17/16 L_n, or H>=2/3nln7 for all window global minimizers; NO certified-global counterexample. All28 known window candidates pass actual-E2 PZ/two-moment LP; trivial mean-only fails11/28; tightest PZ margin+.042234 S62; outside n2 crystals s=.70-.95 fail PZ/LP. Extremal H/Hdef/p1 a∈{0,n}, D=nE−E2=0, E2=nE; pure moment bounds cannot prove PZ; interior-a S62/S65/p* need E2<nE. Envelope total second-derivative E2 identity FALSE (exact n1 BranchA counterexample total-.02219896 vs actual E2=.229958); fixed-p identity valid, only E_q[a]=s m_n'/m_n survives; log m_n numerically concave in ln s observation only; LSI spectral gap0. p1 E2 threshold .054809 n1 artifact; correct E2=E=nE=.234113,PZ E2max.758983. Pod S: n3 8 allowed lines/0 planes;56 affine hyperplane cosets equality Hln49,collision1/49 span<=55-dim of218-dim face; p_H isolated all14406 single swaps; max-atom n3 p0=θ^-3>1/49 => p_x<=1/49 false; max-atom n2 fill H>=2.40164894>L2 by.003125 but <17/16L2 gap.14678, weak finite n2 only; literal max-c copositive S+N unbounded/trivial, meaningful min-c SDP SCS.0908519722814/CLARABEL.0908519729058≈θ^-2>>target; naive degree2 SOS impossible on kerA; level1/autocorr/pair majorization/Delsarte relaxations >target. Pod A new Gibbs-coupling CE inequality H(p)−L_n=H(Y|X)−nΛln(1/s)>=Σp_x h(p_x/m_n)−nΛ_n ln(1/s) valid pointwise; u1 H n3 RHS+.117455862>0 vs actual gap.294034635; uniform positivity for all global minimizers UNPROVED; max-atom cap insufficient. n1 exact global minimizer support{0,1,2,3,5},m1=(1+s−s²)/(5−s−s²),D=1+s−s²; m1(.6)=31/101,.58=3109/10209,.56=779/2579,u1=.3014166092; c.32838-.33053,gap17>0; w4 rigorous n1 Fraction lower gaps H−17/16L>=.11134,H2−17/16L>=.070474. n2 non-product exact rational KKT m(.56)=.091162998<m1².09123726,c.215676,gap17.281657; .58=.092265388<.09274170,c.197340,gap17.245738; .60=.093257070<.09420645,c.181535,gap17.214796; global n2 NOT certified (DNN SCS lower .09085207/.09085221/.09085115 gap~3.1e-4). Delsarte LP n2.09085197228/n3.02738429342 >targets insufficient; no violation n1-5 s∈[u1,.6]; min window c=.0980115451 u1 H n3. EXACT FINITE alpha(Q_H^2)=21 (alpha(G')=20,no22-set) validated Phase9 four independent kInfeasible runs; theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only. NO Theta(C7) bound/corridor movement. H3 route dead (exact rho2(Q) U1/U2 certs; universal C open; Paley13 rigorous C>=1.44439340876); G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open; stationary theorem. Phase-11 focus: audit Phase11 CE/entropy and n=2 global claims.
- **Evidence files:**
  - runs/phase10/pod_v_verify/PHASE10_VERIFICATION.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase-10 open obligations carried

### P11-RESULT-CE — Phase 11: CE diagonal-atom lower-bound positivity REFUTED at exact u1 GLOBAL minimizers; CE inequality valid; true entropy gap H-L>0 still OPEN/no certified counterexample; cap-aware/quadratic bounds insufficient; no Theta(C7) bound

- **Pod/source:** E/S/A (phase11)+V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED TARGET (CE POSITIVITY/LOWER BOUND FOR ALL GLOBAL MINIMIZERS FALSE AT UNIFORM U1 N>=2, H^K N=6,9,..., KPERP, P1^4; CE INEQUALITY ITSELF VALID BUT INSUFFICIENT) + OPEN (TRUE ENTROPY GAP H-L>0, WEAK TRMI, COLLISION, PZ UNPROVED NO CERTIFIED COUNTEREXAMPLE) + CARRIED ALPHA=21 FINITE ONLY; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Gibbs-coupling diagonal-atom CE inequality VALID: for global minimizer p, q_xy=p_x p_y W_xy/m, r_x=p_x/m, H(Y|X)>=sum p_x h_bin(r_x); identity H-L_n=H(Y|X)-n Lambda_n ln(1/s) gives H-L_n>=CE(p):=sum p_x h_bin(p_x/m_n)-n Lambda_n ln(1/s). BUT CE positivity/uniform lower bound is REFUTED at exact GLOBAL minimizers: uniform p=1/7^n at s=u1 is in P_n=ker R_n cap Delta (Fourier support {0}) exact global minimizer; m=theta^-n, t=(theta/7)^n, Lambda=2u1/(1+2u1)=.52604754180084, n Lambda ln(1/u1)=.30976972621937 n; M_bin=h_bin((theta/7)^n)-.30976972621937 n: n1 +.382019891; n2 sum p h_bin=.5327070013, target .6195394524, CE=-.08683245115,c=-.04341622558; n3 .3390588234-.9293091787=-.59025035525,c=-.19675011842; n4 -1.03921421129; n5 -1.435941; n6 -1.796570; n7 -2.134953; n8 -2.460407; -> -infinity; per-coordinate asymptote -.309769726. Actual H-L positive: n2 1.493296523, n3 2.2399447844, uniform .7466482615 n. H^k direct sums at u1 exact global minimizers: HxH n6 M_bin=.686996556-.900074094=-.213077538; H^3 n9 -.6718606543; H^4 n12 -1.182279; H^5 n15 -1.711047 -> -infinity; actual gap H-L=k(.294034635)>0. K-perp n4/n5 exact global at u1 M_bin=-.40453/-.97401; p1^4 u1 global M=-.022906638 exact. At tightest hyperplane p_H n3 CE=+.117455862 (below weak target .224861604 and strong .294034635; actual gap .294034635). n3 max-atom vertex CE=-.011131; random LP vertex -.042115; w1 15 random n3 vertices all CE negative [-.061648,-.003139] while actual gaps >=.873; w5 8 coset mixtures min CE=-.555359714 actual gap positive; n2 100 random vertices CE .136838-.257588 (two below weak target .149908) actual gaps pass. Thus NO c>0 (not even M>=0) can be proved for this CE lower bound for all global minimizers; CE target dropped. This refutes ONLY the CE lower-bound positivity route, NOT true entropy gap H-L>0 or weak TRMI: actual gaps positive at all these points. TRUE OPEN TARGETS: no proof and no certified-global counterexample for any uniform beta>0 TRMI, H>=L_n+c n (c>0), H>=(17/16)L_n, collision ||p||^2<=m_n^{17/16}/q_x<=m_n^{1/16}, PZ E2 condition, or H>=(2/3)n ln7; all 28 known window candidates actual c>0 min .0980115451 at u1 H n3; outside n2 crystals min .0698886 at s=.95; s=1 c=0. POD E cap-aware phi_s (row diagonal r, offdiag atoms<=s>1/2): H(Y|X)>=sum p phi_s(r); Psi=sum p phi_s-n Lambda ln(1/s) ALSO negative uniform u1 n>=4 (n1+.382020,n2+.376014,n3+.002639,n4-.394651,n5-.768574,n6-1.118733,n7-1.452226,n8-1.775378); HxH n6-.213078; insufficient. Quadratic h_bin>=4ln2 t(1-t): M_quad positive sparse H .076345,p1 tensor H .009535 but negative uniform/HxH -.215436; insufficient. 29/36 rows positive; min positive c .013957 p1^2 tensor p2 n4; not uniform proof. Slack identity M_bin=H-L-Delta with Delta=sum p(1-r)H(w_x)>=0 offdiagonal entropy: uniform n2 H(Y|X)=2.112835 vs sum p h=.532707 Delta=1.580128; uniform n3 3.169253 vs .339059 Delta=2.830194; HxH n6 Delta=.801147; H Delta=.176579; p* .287269; S62 .171199. Proof needs full row conditional entropy/offdiagonal neighbor structure; diagonal/cap alone fails. h1=-t ln t variant fails more (u1 H -.23090754; 24 rows fail); main target binary h. Uniform kernel K=(theta/7)^n W^tensor n eigenvalues 1,.801938x2,.356896x2,0x2 spectral gap .198062; no quantitative entropy decay bound. Missing lemma isolated: exponential collision q_x=||p||^2/m_n<=e^{-c n} c>0 would give via H>=H2=L+ln(1/qx)>=L+c n positive c and weak TRMI beta=c/ln theta; no proof/counterexample exponential collision. No proof weak TRMI/entropy gap/collision/PZ; no certified counterexample; no unconditional Theta<theta. Carried exact finite alpha(Q_H^2)=21 (alpha(G')=20,no22-set; four independent kInfeasible runs); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only. H3 route dead (exact rho2(Q) certs; universal C open/Paley13 lower C>=1.444393); G_p p>=.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. NO complete proof of Theta(C7); corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_s_spectral/PHASE11_RESULTS.md
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md
  - runs/phase11/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1 exact/Decimal uniform n3 global CE .339058823407-.929309178658=-.590250355251 c=-.196750118417, H-L=2.2399447844>0; uniform n2 -.086832451,n4 -1.039214,HxH n6 -.2130775,H^3 n9 -.671861; actual gaps positive
  - w5 exact checks n2 KKT/Hessian; Pod S root CE table; Pod A root agrees CE not uniformly positive; no proof weak TRMI/entropy gap/collision
- **Proof gaps:**
  - CE positivity FALSE; true entropy gap H-L>=c n c>0, weak TRMI beta>0, H>=17/16L, collision/PZ, H>=2/3nln7 all UNPROVED; no certified-global counterexample; full row/offdiagonal structure required; no exponential collision proof; no Theta(C7) bound

### P11-RESULT-N2 — Phase 11 n=2 global: still NOT certified; exact rational strict-local KKT candidates and K1/DNN gaps; no global proof/counterexample; n2 max-atom weak entropy bound only

- **Pod/source:** S/A (phase11)+V audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN/CONDITIONAL (N2 GLOBAL OPTIMALITY UNCERTIFIED; EXACT RATIONAL STRICT-LOCAL KKT CANDIDATES VALID; K1 GAPS REDUCED BUT .56/.58 FLOATING; W4 INDEPENDENTLY VERIFIED RIGOROUS DNN-TYPE RATIONAL LOWER M_RAT=.0908519569864053 FOR ALL WINDOW BUT FAR BELOW CANDIDATES; NO CERTIFIED-GLOBAL COUNTEREXAMPLE) + VALID FINITE WEAKER N2 ENTROPY BOUND H>=2.40164894>L2 BUT BELOW TARGETS; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** n=2 global minimizer claims audited (w1,w3,w5; Pod A/S): global optimality still NOT certified; no certified-global n2 counterexample/better minimizer. Exact rational KKT candidates (w1/w2/w4; w3/w5 Fraction re-solve): s=.56=14/25 support21 m=13190812676266797/144694809804295625=.0911629981345412; s=.58=29/50 support20 m=60526034141811/655999347571844=.0922653877108960; s=.60=3/5 support20 m=143104/1534511=.09325707016762995. Exact p>0, zero on-support residual (correct support-index evaluation), positive off-support dual slacks min .0003798391/.0032741909/.0066937285>0; tangent Hessian on sum-zero support basis min eig .1242714823/.1097439414/.0962645351>0 (w3/w5/w4 independent) => strict second-order local minima; beat product m1^2 strictly at s>u1 diffs 7.4261198e-5/.0004763089/.0009493802; u1 tie theta^-2 product/nonproduct. Support orbits under (D7xD7) semidirect S2 order392: each winning orbit size98 stabilizer4; .58/.60 same orbit, .56 distinct; .56 nonproduct breaks translation symmetry (translation average .09172244898>candidate+.00055945). w1 260 projected-gradient starts x300 iters at .56/.58/.60 best .09118998 at .56 (above exact candidate), .58/.60 match exact; no better local/global minimizer found (sampled). KKT+positive Hessian does NOT prove global. LOWER BOUNDS: DNN SCS numeric approx theta^-2=.0908519722822 all window s (floating; gap ~3.1e-4); K1 copositive bounds .091080363083(.56),.091954596054(.58),.092765172912(.60 exact rational .092765173); gaps to exact candidates 8.2635e-5,3.1079e-4,4.9190e-4; K1 closes ~73% DNN->candidate gap at .56; K1 at .56/.58 and DNN are floating SDP values NOT interval-certified; .60 K1 exact rational. w5 n2_dnn_rational_certificate.json attempts rational DNN at s0=.55495813208737 slightly below u1: scale1e8, Wint49x49, m_rat=908519569864053/10000000000000000=.0908519569864053; claims N_nonneg_exact True and identity A2(s0)-m_rat J=P+N with P=Wint Wint^T/scale^2 PSD,N>=0, hence m2(s)>=m_rat for window; w4 independently reconstructed/audited N=A2(s0)-m_rat J-P entrywise>=0 exact min0, P=Wint^T Wint/1e16 Gram PSD, identity exact (outputs/audit_n2_rational_bound.out); Wint24x49 rank24; rigorous bound m2(s)>=m_rat for ALL window s>=u1 by A2(s)>=A2(s0) entrywise monotonicity. Bound is 1.5295821e-8 below theta^-2=.09085197228222658; rigorous bracket u1 [.0908519569864,.0908519722822]; gap>=.00031102585 to .56 candidate; STILL weak, global optimum not proved/counterexample none. Pod A w2 sos_k1_s056 earlier infeasible no K1 bound; w4/w5 support searches no better. No K2/certified interval/global certificate. n=2 max-atom/entropy exact (Pod S w3, w1 audited): t=theta^2 p; W^tensor2 t=1,t>=0,diag1,nonneg => t_x<=1 => p_x<=theta^-2=.09085197228222658 exact (no LP tolerance); entropy fill k=11,r=.0006283048955 => H>=2.40164893935209>L2=2.39852377516012 margin+.00312516 but <(17/16)L2=2.5484315111 gap-.14678257 and <floor2.594546865; collision target open; finite n2,u1 only, no uniform c/all-n/TRMI/Theta implication. n2 samples negative coverage only. NO proof of n2 global; NO certified counterexample; no Theta(C7) bound.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md
  - runs/phase11/pod_s_spectral/PHASE11_RESULTS.md
  - runs/phase11/pod_v_verify/c7-v-w3/submission.json
  - runs/phase11/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w3/w5 exact rational KKT m/p/residual0/slacks>0; tangent Hessian min eig .124271/.109744/.096265>0; m2<m1^2 strictly; K1 lower .091080363/.091954596/.092765173 gaps; DNN ~.090851972; no better minimizer sampled
  - w3/w5 n2 max-atom p_x<=theta^-2 exact; H>=2.40164894>L2 margin.003125 but <17/16 L2 gap.14678; finite n2 only
  - w4 independent audit_n2_rational_bound: Wint24x49 rank24, N>=0 exact min0, P Gram PSD, identity exact, m_rat=.0908519569864053 all-window lower; loss1.53e-8 below theta^-2; global still open
- **Proof gaps:**
  - n=2 global optimality open: K1 .56/.58 floating gaps 8.26e-5/3.11e-4, .60 exact rational gap4.92e-4; DNN rational certificate N matrix not stored; no K2/interval global cert; no certified-global counterexample; n2 max-atom bound weak; no Theta(C7) bound

### P11-W1-REPRO — w1 phase11 final: exact uniform u1 CE refutation, n2 KKT/local audit, alpha carried; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (EXACT CE REFUTATION AT GLOBAL UNIFORM U1, N2 KKT/LOCAL AUDIT, ALPHA CARRIED); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase11 final: 85 files; ALL_PHASE11_SELFTESTS_PASSED, PHASE11_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 28863c9c9aaa99498056c27adf0ddd4400f5313dfc4e27a1e2979aab612af15d (81 files; mismatches[]). Answer NO complete proof of Theta(C7); corridor unchanged. CE lower-bound uniform positivity REFUTED for every c>0 (CE inequality valid): uniform p on F7^3 at u1 exact global minimizer (W PSD,row sum7/theta,W^tensor3 p=theta^-3 1,Wp=m1); H=ln343=5.8377304472,L=3ln theta=3.5977856627,H-L=2.2399447844>0; M_bin=sum p h_bin(p/m)-n Lambda ln(1/s)=.339058823407-.929309178658=-.590250355251,c=-.196750118417<0; CE 2.23994>=-.59025 holds but negative; target M_bin>=cn all global false. Pod E w2/w3/w4 agree uniform n2 -.08683245115,n4 -1.03921421129,n5 -1.43594052453; p1^4 -.02290663792; HxH -.213078; H^3 -.671861 negative. Corrects Phase10 positive at all known candidates. No counterexample to actual entropy gap H-L>0 or weak TRMI at these points; no proof of either. Pod S w2 also negative CE at n3 face vertices (max-atom-.01113,random-.04212) though H/collision pass; w5 audit PASS discrepancy uniform/cosets negative. Exact n2 u1 max-atom/entropy theorem audited: Wp=theta^-2 1;t=theta^2p=>Wt=1,t>=0,diag1 nonneg=>t_x<=1=>p_x<=theta^-2=.0908519722822 exact; entropy fill k=11,r=.0006283048955=>H>=2.40164893935209>L2=2.39852377516012 margin+.0031251642 but <(17/16)L2=2.54843151111 gap-.14678257; collision/Renyi2 target open; finite n2,u1 only no uniform c/all-n/window proof. n2 global NOT certified; nonproduct KKT only local: own n2_phase11_audit.json Pod A exact rational KKT s=14/25,29/50,3/5 supports21/20/20 m=.09116299813/.09226538771/.09325707017 exact positive p,zero on-support residual,positive off-slack,lambda_min Wtangent .12427/.10974/.09626; own Fraction check m2<m1^2 strictly all3 diff~7.4e-5/4.77e-4/9.49e-4; global open K1 lower .09108036/.09195460/.09276517 gaps8.26e-5/3.11e-4/4.92e-4,K1_certified false,DNN lower .09085197 below candidate; SOS K1 s=.56 infeasible; w4 no global cert within1e-6. No certified global nonproduct proof/counterexample. Pod A w5 DNN rational artifact incomplete at snapshot even DNN bound<candidate. Pod E/S/A no proof/counterexample weakTRMI/entropy floor/collision; conditional intervals consistent; alpha(Q_H^2)=21 carried exact finite; no Theta bound. Receipts outputs/ce_phase11_audit.json,n2_phase11_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase11/pod_v_verify/c7-v-w1/submission.json
  - runs/phase11/pod_v_verify/c7-v-w1/README.md
  - runs/phase11/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash28863c9c...81 files; uniform n3 CE -.590250355; uniform n2 -.086832451; H^k negative; actual gaps positive; n2 exact rational KKT/Hessian; K1 gaps; alpha carried

### P11-CORR-REGISTER — Phase-11 corrections register

- **Pod/source:** V (phase11 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (CE POSITIVITY REFUTED AT GLOBAL MINIMIZERS; TRUE ENTROPY GAP/WEAK TRMI/PZ OPEN NO CERTIFIED COUNTEREXAMPLE; N2 GLOBAL OPEN; K1 GAPS; ALPHA=21 CARRIED FINITE ONLY; NO THETA(C7) BOUND)  |  **Auditor:** lead
- **Claim:** (a) CE POSITIVITY REFUTED at exact u1 GLOBAL minimizers: uniform p=1/7^n (n>=2), H^k direct sums (n=6,9,12,15), Kperp n4/n5, p1^4; values uniform n2 M=-.086832451 c=-.043416226,n3 -.590250355 c=-.196750118,n4 -1.039214,n5 -1.435941 -> -infinity asymptote per coord -.309769726; HxH n6 -.213077538,H^3 n9 -.671860654,H^4 n12 -1.182279,H^5 n15 -1.711047; Kperp n4 -.40453,n5 -.97401;p1^4 -.022906638. CE inequality itself valid but margin negative; no c>0 not even M>=0 can be proved for this CE bound; Phase10 synthesis/w1 'positive at all known candidates' corrected (only H+.11745586/hyperplane checked); after dropping target return to actual H(Y|X)/H-L/weak TRMI. NOT a counterexample to actual entropy gap (uniform n2 H-L=1.4932965,n3=2.2399448; HxH .5880693; all positive) or weak TRMI. Pod E root PHASE11_RESULTS headline 'Gibbs-coupling entropy bound REFUTED; true entropy gap/TRMI still open' correct; Pod S root same; Pod A root agrees CE not uniformly positive. Pod S w5 ce_audit.log note 'CE RHS positive' contradictory with same line min_CE_RHS=-.555/all_CE_positive False; root reports negative correctly; log typo only.
(b) POD E cap-aware/quadratic bounds insufficient: phi_s row entropy (diagonal r, offdiag atoms<=s): Psi negative uniform u1 n>=4 (n1+.382020,n2+.376014,n3+.002639,n4-.394651,n5-.768574,n6-1.118733,n7-1.452226,n8-1.775378), HxH n6-.213078; M_quad=h_bin-4ln2 t(1-t) negative uniform/HxH -.215436; 29/36 rows positive min c.013957 p1^2 tensor p2 n4; not uniform proof. Slack identity M_bin=H-L-Delta, Delta=sum p(1-r)H(w_x)>=0 offdiagonal entropy; uniform n2 Delta=1.580128,n3 Delta=2.830194,HxH .801147,H .176579,p*.287269,S62 .171199: diagonal-atom bound ignores dominant offdiag entropy; needs full row/neighbor structure. h1=-t ln t fails more (u1 H -.23090754,24 rows fail); main target binary h. Uniform kernel K eigenvalues 1,.801938x2,.356896x2,0x2 spectral gap .198062 no quantitative bound. w4 M_counterexamples crash hbin(0) at t=1 atoms; other outputs/root exact.
(c) N=2 GLOBAL: exact rational KKT candidates strict local minima only (w1/w3/w5 independent): s=.56 m=13190812676266797/144694809804295625=.0911629981345412 support21; .58 m=60526034141811/655999347571844=.0922653877108960 support20; .60 m=143104/1534511=.09325707016762995 support20; exact positive p, residual0, offslack .000379839/.003274191/.006693728>0; tangent Hessian min eig .124271482/.109743941/.096264535>0; m2<m1^2 diffs 7.42612e-5/4.76309e-4/9.49380e-4; .56 nonproduct breaks translation symmetry translation avg .091722449>candidate+.000559; support orbit order392 size98 stabilizer4(.58/.60 same,.56 distinct). BUG: Pod A w1 JSON residual_max approx .18/.16/.18 bogus (script used index0..m-1 instead of support[i]); corrected residual0; w1 tangent_eig_min approx 1.8e-16 projection artifact extra zero direction; w3/w5/w4 strict eig values correct; Pod A root uses corrected. K1 lower .091080363083(.56),.091954596054(.58),.092765172912(.60 exact rational .092765173); gaps8.2635e-5/3.1079e-4/4.9190e-4; K1 .56/.58 and DNN floating not interval-certified; DNN approx theta^-2=.0908519722822; w5 rational DNN s0=.55495813208737<u1 m_rat=.0908519569864053; w4 independently reconstructed N=A2(s0)-m_rat J-P (N>=0 exact min0), P Gram PSD and identity exact (audit_n2_rational_bound.out), Wint24x49 rank24; rigorous all-window lower bound by A2 entrywise nondecreasing; bound 1.5295821e-8 below theta^-2 and >=.00031102585 below .56 candidate, so still weak and global open. Root §0 DNN column theta^-2 shorthand inaccurate: actual SCS .56 .090852073974,.58 .090852205887,.60 .090851152034; CLARABEL .090851972235/.090851971397/.090851971757 disagree ~1e-6, floats not rigorous; root §1/w5 correctly call floating/not certified. K1 .60 exact rational prior m_K1=92765173/1e9=.092765173 gap .000491897; K1 .56/.58 numeric only. w1 260 PG starts best .09118998>candidate at .56; .58/.60 match; no better minimizer sampled; no K2/interval global cert; n2 global OPEN no certified counterexample. n2 max-atom weak bound H>=2.401648939>L2 margin.003125 but <(17/16)L2=2.548431511 gap.14678 (w3 warning not2.3985); finite n2,u1 only, no uniform c/Theta.
(d) True entropy gap/weak TRMI/collision/PZ remains OPEN/no certified counterexample: no proof any c>0, beta>0, H>=17/16L, collision qx<=m^{1/16}/||p||^2<=m^{17/16}, PZ E2; all28 window candidates actual c>0 min .0980115451 u1 H n3; outside crystals min .0698886 s=.95,s=1 c=0; exponential collision qx<=e^{-cn} sufficient missing lemma; no proof/counterexample. (e) Carried alpha(Q_H^2)=21 exact finite (four independent kInfeasible runs); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only; NO Theta(C7) bound/corridor movement (3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954). H3 route dead/universal C open; G_p p>=.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. Pod E/S/A roots complete (PHASE11_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); Pod T/L phase11 absent; w1/w3/w5 submissions present; w2/w4 submissions absent at final ledger build (receipts/outputs/audit messages covered via w1/w3/w5); no Pod V pycache. NO complete proof.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_s_spectral/PHASE11_RESULTS.md
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md
  - runs/phase11/pod_v_verify/c7-v-w1/submission.json
  - runs/phase11/pod_v_verify/c7-v-w3/submission.json
  - runs/phase11/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w3/w5 exact uniform/H^k/Kperp CE negatives, actual gaps positive; n2 exact rational KKT/Hessian/K1 gaps; Pod A w1 residual bug corrected; w5 rational DNN N not stored; roots correct
  - w4 audit_n2_rational_bound independent N>=0/P Gram/identity exact; rigorous weak all-window lower m_rat; DNN float disagreements flagged; K1 .60 exact .092765173

### P11-CE-BINARY-TARGET-REFUTED — Gibbs-coupling CE target M_bin(p)=Σp h_bin(p_x/m_n)−nΛln(1/s)≥c n is REFUTED for every c>0 (even c=0) at exact global minimizers: uniform at u1 n≥2, H^{⊗m}, K⊥, p1^4

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Target M_bin(p)=Σ_x p_x h_bin(p_x/m_n)−nΛ_n ln(1/s) ≥ c n for some c>0 for all window global minimizers is FALSE for every c>0 (already at c=0). Uniform p=1/7^n at s=u1 lies in P_n=ker R_n∩Δ, hence exact global minimizer with W_{u1}^{⊗n}p=θ^{-n}1, m=θ^{-n}, r=p_x/m=θ^n/7^n, Λ_n=2u1/(1+2u1)=.5260475418 independent of n. Exact M_bin: n1 +.382019891; n2 −.086832451 (c−.043416226); n3 −.590250355 (−.196750118); n4 −1.039214211 (−.259803553); n5 −1.435940525; n6 −1.796570127; n7 −2.134953004; n8 −2.460406511; c_p→−Λln(1/u1)=−.3097697262. h_bin(r_n)→0 while nΛln(1/s) grows linearly. Uniform at u1 is global for all n (not merely stationary). Also negative at exact global H⊗H n6 M=−.213077538 (c−.035512923); H³ n9 M=−.671860654; H⁴ n12 −1.182279; K⊥ n4 M=−.40453350,n5 −.97400924; nonuniform p1^4 n4 M=−.022906638; vertex family H^{⊗m} m≥2 global vertices fails; h_1(t)=−t ln t version also fails H n3 −.23090754 etc. CE inequality H(Y|X)≥Σp h_bin(r_x) itself is valid for global minimizers (binary merging/refinement) but its margin M can be negative; Δ=H(Y|X)−Σp h_bin(r) large (uniform n2 1.580128; H×H .801146). Target refuted only; actual H−L=nΔ remains positive (uniform H−L=n ln(7/θ)=.746648n), so true entropy gap/TRMI not refuted.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_e_entropy/LEDGER.md
  - runs/phase11/pod_e_entropy/BLOCKER.md
  - runs/phase11/pod_e_entropy/members/c7-e-w1/outputs/gibbs_margin_table.json
  - runs/phase11/pod_e_entropy/members/c7-e-w1/outputs/gibbs_product_margins.json
  - runs/phase11/pod_e_entropy/members/c7-e-w3/outputs/02_binary_bound_refutation.json
  - runs/phase11/pod_e_entropy/members/c7-e-w4/outputs/M_counterexamples.json
- **Laws checked:**
  - uniform at u1: W_{u1}^{⊗n}1=(1+2u1)^n1=7^nθ^{-n}1 ⇒ p uniform stationary and in Argmin_n(u1)=ker R_n∩Δ global
  - M_bin=h_bin(r_n)−nΛln(1/u1) exact; n≥2 negative; c→−.3097697262
  - H(Y|X)≥Σp h_bin(r_x) valid (merge offdiag to one atom, entropy increases under refinement), but H(Y|X)−Σp h=M+Δ with Δ large; actual H−L=H(Y|X)−nΛln1/s>0
- **Exact checks / receipts:**
  - MY independent outputs/111_CE_uniform_check.txt: n1 M+.382019891,n2−.0868324511(c−.0434162256),n3−.5902503553,n4−1.0392142113,n5−1.4359405245,n6−1.7965701274,n7−2.1349530036,n8−2.4604065110; H−L=.746648n positive; matches w3/w4/root
  - MY outputs/110_CE_Hpowers_check.txt: H² n6 M−.213077538,H³ n9−.671860654,H⁴ n12−1.182279,H⁶ n18−2.242245,H¹⁰ n30−4.293555; matches w1/root
  - w3/w4 mark uniform/K⊥/H×H exact_global_at_u1 True; w1 negative rows H²,H³,p1^4,H⊗p1²,H⊗p2; w1 README status TARGET REFUTED; w5 PASS7/7
- **Proof gaps:**
  - CE binary target false for all c; does NOT refute true entropy gap H−L≥c n or weak TRMI. No counterexample to those floors found; no proof; no unconditional Θ.
- **Prior-art note:**
  - Phase10 synthesis Gibbs-coupling bound; phase11 w1–w5
- **Notes:**
  - Key Phase11 refutation: uniform global at u1 n≥2; H−L positive while M negative.

### P11-CAP-AWARE-PHI-S-BOUND — Cap-aware row entropy φ_s bound proved (H(Y|X)≥Σpφ_s≥Σp h_bin) but φ_s target also false at uniform n≥4 and H×H; not sufficient

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Each row K_x has diagonal r_x and offdiag atoms K_xy=r_yW_xy≤s (r_y=p_y/m≤1 global KKT; a≥1 ⇒ W=s^a≤s). For s∈[u1,.6]>1/2 the minimum entropy distribution with atom r and all others≤s is φ_s(r)=h_bin(r) if r≥1−s, else −r ln r−s ln s−(1−r−s)ln(1−r−s). Valid (fill one atom at cap s, remainder≤1−s≤s). Proved H(Y|X)≥Σp_x φ_s(r_x)≥Σp_x h_bin(r_x). But Ψ=Σpφ_s(r_x)−nΛln(1/s) also fails target: uniform u1 r=(θ/7)^n→0, φ_s(r)→h_bin(s)=.687? bounded while nΛln(1/s)=n*.3097697 grows; Ψ n1 +.382020,n2 +.376014,n3 +.002639,n4 −.394651,n5 −.768574,n6 −1.118733,n7 −1.452226,n8 −1.775378 →−∞; H×H n6 Ψ=−.213078. φ_s repairs p1^4 +.290171,H⊗p1² +.061524,H⊗p2 +.053406,uniform n2 +.376014,n3 +.002639; window candidates H .117456,Hdef .149966,S62 .274159,S65 .277468,p* .267864,n2S20 .285856,p1⊗p2 .334283,p2⊗p2 .331774. So Σpφ_s≥target+cn also FALSE on global minimizers; no uniform proof.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_e_entropy/LEDGER.md
  - runs/phase11/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase11/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - offdiag atom bound K_xy=p_yW_xy/m≤W_xy≤s using p_y≤m (KKT diagonal) and a≥1
  - min entropy with diag r, other atoms cap s: concentrate offdiag mass m=1−r into atoms of size ≤s; one atom if m≤s else one at s + remainder; remainder≤1−s≤s<1/2 so feasible; splitting more increases entropy by concavity
  - H(Y|X)=Σp_x H(K_x)≥Σp_x φ_s(r_x)
- **Exact checks / receipts:**
  - root/w3 φ_s values: Ψ uniform n1+.382020,n2+.376014,n3+.002639,n4−.394651,n5−.768574,n6−1.118733; H×H−.213078; matches M when r≥1−s (H×H r .5554≥1−u1 .4450)
  - w1 README confirms φ_s proof insufficient; w3/w4 refutation outputs
  - uniform r_n formula matches my 111 receipt
- **Proof gaps:**
  - φ_s row bound proved but target false; full off-diagonal row entropy H(K_x) needed; no uniform positive bound.
- **Prior-art note:**
  - Phase11 w1/w3; lead
- **Notes:**
  - Improves binary merge but still insufficient; not a refutation of true entropy gap.

### P11-TRUE-ENTROPY-GAP-TRMI-OPEN — True entropy gap H−L_n≥c n, weak TRMI(β>0), collision/norm/H2, PZ condition remain OPEN/unrefuted; no proof, no certified-global counterexample, no n=2 global claim in Pod E

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** CE target refuted but actual H−L=nΔ positive at uniform u1 (n ln(7/θ)=.746648n) and H^k (k*.294035); Δ=H(Y|X)−Σp h_bin(r_x)≥0 large; true entropy gap H−L_n≥c n (c>0), weak TRMI(β>0), H≥17/16L_n, H≥2/3nln7, collision ||p||²≤m^{17/16}, qx≤m^{1/16}, PZ condition E2≤(nΛ)²/(1−m^{1/16}) remain open/unrefuted. No global counterexample found; all known window candidates have c=Δ>0 min .0980115451 u1 H; outside crystals fail; no proof of any positive c/β. n=2 global optimality claims in Pod E? None: global cert unchanged; n=2 s<1, p*, n4 global OPEN; K1 n=2 exact rational lower .092765173 gap .000491897; no new n=2 global certificate in phase11 Pod E. Proof must control full off-diagonal row entropy/multiplicity C(n,a)2^a weights r_y s^a/KKT coverage/support, not diagonal only. Conditional any positive gap c gives TRMI(c/lnθ)>0 and conditional Θ<θ via phase7; phase7 conditional bounds unchanged; no unconditional Θ.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_e_entropy/LEDGER.md
  - runs/phase11/pod_e_entropy/BLOCKER.md
  - runs/phase11/pod_e_entropy/POD_REPORT.md
- **Laws checked:**
  - M_bin=H−L−Δ with Δ=Σp(1−r)H(w)≥0; M can be negative while H−L positive
  - any H−L≥c n c>0 ⇒ Δ_n≥c ⇒ TRMI(c/lnθ)>0 (since Iq/n≤L_n/n≤lnθ); conditional integration phase7
  - no n=2 global cert in Pod E phase11; global optimality open
- **Exact checks / receipts:**
  - root/w1/w3/w4 confirm true H−L positive uniform/H^k, no counterexample; probe phase10 Hdef etc
  - w5 PASS7/7 and root missing_lemma; K1 constants unchanged; no n2_global key in PHASE11_RESULTS.json
  - c table min .0980115451, outside min .069888612 s=.95, s1 0
- **Proof gaps:**
  - No proof of any positive entropy gap/weak TRMI/PZ/collision; no certified-global counterexample; no n=2 global cert; no unconditional Θ.
- **Prior-art note:**
  - Phase7-10
- **Notes:**
  - CE route dead; true gap still open.

### P11-SLACK-POSITIVE-MARGINS-AUDIT — Exact slack identity/slack magnitudes and positive sparse margins verified; quadratic lower bound insufficient; w5 PASS 7/7

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** H(Y|X)=Σp_x H(K_x); M_bin=H−L−Δ, Δ=Σp_x(1−r_x)H(w_x)≥0, w_x off-diagonal conditional. Actual H(Y|X)−Σp h_bin(r): H n3 .744072−.567493=.176579; uniform n2 2.112835−.532707=1.580128; uniform n3 3.169253−.339059=2.830194; H×H n6 1.488143−.686997=.801146; p* .687011−.399742=.287269; S62 .676854−.505655=.171199. Uniform u1 H(Y|X)=n*1.056418, Σpφ_s bounded, H−L=n*.746648>0; H×H H−L=.588069,M=−.213078,Δ=.801147. Positive sparse M_bin: H n3 .117456(c .039152); Hdef .149966/.049989; S62 .247836/.082612; S65 .243936/.081312; p* .201101/.067034; n2 S20 .249466/.124733; p1 .242940; p2 .263733; p1⊗p2 .197735; p2⊗p2 .227417; n4 p1⊗H .033585 c .008396 tightest positive. 36 rows 29 positive/7 nonpositive; min positive c .013957156 at p1²⊗p2 n4 u1; quadratic h_bin(t)≥4ln2 t(1−t) verified but M_quad negative uniform/H×H (e.g. −.215436) insufficient. w5 phase11 PASS7/7.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_e_entropy/LEDGER.md
  - runs/phase11/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase11_report.txt
  - runs/phase11/pod_e_entropy/members/c7-e-w2/README.md
- **Laws checked:**
  - entropy refinement/merging inequality valid; Δ≥0; exact slack identity
  - positive margins are lab/exact finite points only, not uniform proof; quadratic bound weak
- **Exact checks / receipts:**
  - root/w1/w3 values; w5 PASS7/7; my uniform 111 and H^k 110 receipts match M negatives
  - H×H Δ .801146 positive; M=−.213078; H−L .588069
- **Proof gaps:**
  - Slack/positive margins finite; no uniform lower bound on H−L; true gap open.
- **Prior-art note:**
  - Phase11 w1–w5
- **Notes:**
  - Explains why diagonal binary merge loses offdiagonal entropy.

### P11-PRIOR-STATUS-AND-GLOBAL — Prior phase7–10 reductions, conditional Θ bounds, linear K⊥, phase6 refutations, stationary theorem, finite α(Q_H²)=21, K1 status unchanged; no proof of Theta(C7)

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** Phase7: any positive uniform TRMI(β) on closed window ⇒ Θ<θ conditional; rigorous conditional Θ bounds β=1/16→3.3141480544, 1/32→3.3161364819, .09→3.3121615592, β0→3.3127793430, .005→3.3174837906, all <θ conditional only. Phase7/8 linear K⊥ k≤n/3, H≥2/3nln7, ratio≥.081726557, direct sums .093411; H≥17/16L⇒TRMI(1/16); H2↔qx↔norm; phase9/10 PZ actual-E2 empirical, envelope derivative correction, LSI gap0; phase6 u1 global TRMI(1/8) counterexample ratio .093411<1/8 and all-KKT/SOCS refutation; phase5 stationary theorem. Phase9 finite α(Q_H²)=21 exact theorem; Theta(Q_H) tightness open. K1 n=2 exact lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; no unconditional Θ; EOH out of scope; corridor unchanged.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - conditional bounds only; prior proved/refuted fragments unchanged
  - CE refutation does not alter true gap/TRMI status
- **Exact checks / receipts:**
  - root prior statements consistent with phase7–10 audited reports; w5 constants/chain PASS7/7; K1 unchanged
- **Proof gaps:**
  - True entropy gap/weak TRMI unproved; no unconditional Θ; no solution.
- **Prior-art note:**
  - Phase5-10
- **Notes:**
  - No complete proof of Theta(C7).

### P11-ROOT-DOCS-AUDIT — Pod E PHASE11_RESULTS/LEDGER/BLOCKER/POD_REPORT correctly REFUTE CE binary target and keep true gap open; no overclaim; n=2 global not claimed

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root correctly headlines CE binary target M_bin≥c n REFUTED for every c>0 (even c=0) at exact UNIFORM global minimizers at u1 n≥2: n2 −.086832451,n3 −.590250355,n4 −1.039214211,… c→−.309769726; also K⊥ n4/n5, H×H n6, p1^4 n4, vertex H^{⊗m} m≥2; h1 alternative also fails. Root explicitly NOT refuting true H−L>0/TRMI; true gap/collision/PZ/weak TRMI open/unrefuted; no proof/no counterexample. φ_s cap-aware bound proved but also insufficient uniform n≥4/H×H; slack identity explains; positive sparse margins listed; w5 PASS7/7; no n=2 global claim in Pod E (global cert unchanged, n2 s<1 open); no unconditional Θ; corridor unchanged. No overclaim/unverified proof found. Minor wording: root says 'w1,w2,w3,w4 independently' matched uniform refutation; w1 README/phase11 artifacts support via uniform_u1_margin plus H²/H³; w3/w4 explicit global flags. All numbers checked match my receipts 110/111 and w5.
- **Evidence files:**
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.md
  - runs/phase11/pod_e_entropy/LEDGER.md
  - runs/phase11/pod_e_entropy/BLOCKER.md
  - runs/phase11/pod_e_entropy/POD_REPORT.md
  - runs/phase11/pod_e_entropy/PHASE11_RESULTS.json
- **Laws checked:**
  - root labels target REFUTED and true gap open; distinguishes actual H−L positive from CE lower bound negative
  - no n=2 global claim; p*,n2 s<1,n4 global open; no unconditional Θ
- **Exact checks / receipts:**
  - root uniform M list matches my 111 receipt; H^m list matches my 110 receipt; H/Hdef/S62/p* positive margins match w1/w3; w5 PASS7/7
  - no overclaim of proof; no n2_global claim in JSON; corridor unchanged
- **Proof gaps:**
  - No proof of true entropy gap/weak TRMI; CE route refuted; global certification unchanged; no unconditional Θ.
- **Prior-art note:**
  - Pod E phase11 root/worker docs
- **Notes:**
  - Honest refusal of CE target; true gap still open.

### P11-S1 — Gibbs/CE bound H−L_n >= mΣ t h(t)−nΛln(1/u1) is valid identity/lower bound but NOT uniformly positive and insufficient for target; uniform global minimizers n>=2 negative, p_H below targets, vertices/cosets negative.

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID PARTIAL / CE INSUFFICIENT (UNIFORM POSITIVITY REFUTED)  |  **Auditor:** c7-v-w3
- **Claim:** Gibbs/CE bound H−L_n >= mΣ t h(t)−nΛln(1/u1) is valid identity/lower bound but NOT uniformly positive and insufficient for target; uniform global minimizers n>=2 negative, p_H below targets, vertices/cosets negative.

### P11-S2 — t_x=theta^2 p_x in[0,1], W_u1^⊗2 t=1 => t_x<=1 => p_x<=theta^-2=.09085197228222658 exactly; fill entropy H(p)>=−11m lnm−r lnr=2.4016489393520914>L2=2.398523775160116.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID WEAKER BOUND (NOT TARGET)  |  **Auditor:** c7-v-w3
- **Claim:** t_x=theta^2 p_x in[0,1], W_u1^⊗2 t=1 => t_x<=1 => p_x<=theta^-2=.09085197228222658 exactly; fill entropy H(p)>=−11m lnm−r lnr=2.4016489393520914>L2=2.398523775160116.

### P11-S3 — No counterexample in t-space random LP/search: n3 80 vertices minH4.46765307,maxcollision.01371947,support125, all pass; n4 one vertex H6.1359,collision.002577,support625,tmax.7723 passes; n1/n2 known candidates pass; CE negative at max-atom/random vertices does not violate actual entropy.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / SAMPLES ONLY  |  **Auditor:** c7-v-w3
- **Claim:** No counterexample in t-space random LP/search: n3 80 vertices minH4.46765307,maxcollision.01371947,support125, all pass; n4 one vertex H6.1359,collision.002577,support625,tmax.7723 passes; n1/n2 known candidates pass; CE negative at max-atom/random vertices does not violate actual entropy.

### P11-A1 — Exact rational n2 KKT candidates at s=.56,.58,.60: s=.56 support21 m=13190812676266797/144694809804295625=.0911629981345412; .58 support20 m=60526034141811/655999347571844=.0922653877108960; .60 support20 m=143104/1534511=.09325707016762995; exact positive weights, zero residual on support, positive off-support dual slack; tangent Hessian min eig .124271/.109744/.096265>0 => strict local minima; no global certificate.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LOCAL / GLOBAL OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Exact rational n2 KKT candidates at s=.56,.58,.60: s=.56 support21 m=13190812676266797/144694809804295625=.0911629981345412; .58 support20 m=60526034141811/655999347571844=.0922653877108960; .60 support20 m=143104/1534511=.09325707016762995; exact positive weights, zero residual on support, positive off-support dual slack; tangent Hessian min eig .124271/.109744/.096265>0 => strict local minima; no global certificate.

### P11-A2 — n2 lower bounds: DNN ~theta^-2=.09085197; K1 lower .091080363(.56),.091954596(.58),.092765173(.60); gaps to exact candidates8.2635e-5,3.1079e-4,4.9190e-4; global still not certified. w5 rational DNN certificate at s0=.55495813208737 gives m_rat=908519569864053/10000000000000000=.0908519569864053 for all s window (reported; N exact nonnegative, P=WintWint^T/scale² PSD).

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL/PARTIAL LOWER BOUNDS (GLOBAL OPEN)  |  **Auditor:** c7-v-w3
- **Claim:** n2 lower bounds: DNN ~theta^-2=.09085197; K1 lower .091080363(.56),.091954596(.58),.092765173(.60); gaps to exact candidates8.2635e-5,3.1079e-4,4.9190e-4; global still not certified. w5 rational DNN certificate at s0=.55495813208737 gives m_rat=908519569864053/10000000000000000=.0908519569864053 for all s window (reported; N exact nonnegative, P=WintWint^T/scale² PSD).

### P11-A3 — CE RHS not uniformly positive: uniform p=1/7^n at s=u1 is a genuine global minimizer with CE n1+.382020,n2-.08683245,n3-.59025036; p_H +.11745586; actual gaps positive. Entropy gap reduces to exponential collision q_x=||p||²/m<=e^{-cn}; no proof/counterexample.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE / OPEN TARGET  |  **Auditor:** c7-v-w3
- **Claim:** CE RHS not uniformly positive: uniform p=1/7^n at s=u1 is a genuine global minimizer with CE n1+.382020,n2-.08683245,n3-.59025036; p_H +.11745586; actual gaps positive. Entropy gap reduces to exponential collision q_x=||p||²/m<=e^{-cn}; no proof/counterexample.

### P11-A4 — No proof any positive uniform c/β or H>=17/16L_n; no certified counterexample; n2 global uncertified; corridor unchanged, no finite-only Theta(C7) claim.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / CORRECT NEGATIVE  |  **Auditor:** c7-v-w3
- **Claim:** No proof any positive uniform c/β or H>=17/16L_n; no certified counterexample; n2 global uncertified; corridor unchanged, no finite-only Theta(C7) claim.

### A11-01 — REFUTATION of uniform positivity of the Phase-10 CE lower bound (but CE identity itself remains valid): at s=u1, uniform p_x=7^{-n} is a global minimizer for every n (Fourier support {0}⊂allowed; W^{⊗n}p=θ^{-n}1; p∈ker R_n). For uniform, t=p/m=(θ/7)^n, Λ=2u1/(1+2u1)=.5260475418008435 independent of n, so CE RHS=h((θ/7)^n)−nΛln(1/u1). Values: n=1 +.3820198910; n=2 −.0868324511; n=3 −.5902503553; n=4 −1.03921421; n=5 −1.43594052; asymptotically h(t)→0 while nΛln1/u1→∞, so CE→−∞. Actual gaps H−L=n ln(7/θ)=.7466482615n>0 (n2 1.49330,n3 2.23994); CE is only a weak lower bound, negative even where gap positive. Hyperplane n=3 CE +.11745586 < weak target .2248616 < strong target .2940346; n3 max-atom vertex CE −.01113, 15 random n3 LP vertices negative CE (min −.06165); n3 coset mixtures negative; actual gaps positive. Hence CE cannot prove uniform entropy gap; no inconsistency with CE theorem. Independently verified with my audit_ce_uniform.out: Lambda1 .5260475418, CE n1 +.3820198910,n2 −.0868324511,n3 −.5902503553; matches Pod A w3 and Pod S lead.

- **Pod/source:** A/S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** REFUTATION OF UNIFORM CE POSITIVITY (CE BOUND INSUFFICIENT/NEGATIVE AT UNIFORM GLOBAL MINIMIZERS N>=2); CE THEOREM ITSELF VALID POINTWISE; NO ENTROPY-GAP COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** REFUTATION of uniform positivity of the Phase-10 CE lower bound (but CE identity itself remains valid): at s=u1, uniform p_x=7^{-n} is a global minimizer for every n (Fourier support {0}⊂allowed; W^{⊗n}p=θ^{-n}1; p∈ker R_n). For uniform, t=p/m=(θ/7)^n, Λ=2u1/(1+2u1)=.5260475418008435 independent of n, so CE RHS=h((θ/7)^n)−nΛln(1/u1). Values: n=1 +.3820198910; n=2 −.0868324511; n=3 −.5902503553; n=4 −1.03921421; n=5 −1.43594052; asymptotically h(t)→0 while nΛln1/u1→∞, so CE→−∞. Actual gaps H−L=n ln(7/θ)=.7466482615n>0 (n2 1.49330,n3 2.23994); CE is only a weak lower bound, negative even where gap positive. Hyperplane n=3 CE +.11745586 < weak target .2248616 < strong target .2940346; n3 max-atom vertex CE −.01113, 15 random n3 LP vertices negative CE (min −.06165); n3 coset mixtures negative; actual gaps positive. Hence CE cannot prove uniform entropy gap; no inconsistency with CE theorem. Independently verified with my audit_ce_uniform.out: Lambda1 .5260475418, CE n1 +.3820198910,n2 −.0868324511,n3 −.5902503553; matches Pod A w3 and Pod S lead.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/agents/c7-a-w3/outputs/phase11_obstruction.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w3/README.md
  - runs/phase11/pod_s_spectral/lead/outputs/ce_uniform_check.json
  - runs/phase11/pod_v_verify/c7-v-w4/outputs/audit_ce_uniform.out
- **Laws checked:**
  - uniform Fourier only zero; W^{⊗n}p=θ^{-n}1; m=θ^{-n}; p∈ker R_n at u1 => global minimizer
  - q factorizes iid across coords => Λ=2u1/(1+2u1) for all n
  - CE RHS=h(t)−nΛln1/s with t=(θ/7)^n; actual gap=n ln(7/θ)
- **Exact checks / receipts:**
  - audit_ce_uniform.out independently computes Lambda from n1 q=.5260475418008435, CE n1 .3820198910, n2 -.0868324511, n3 -.5902503553; matches w3 JSON and Pod S ce_uniform_check. w3 docs state n4/n5/extras; CE negative n>=2. Valid obstruction; CE inequality still true pointwise; no counterexample to entropy gap (actual gaps positive).
- **Proof gaps:**
  - CE cannot give uniform c>0; need H2/exponential collision or new nonlinear mechanism; no proof of gap no counterexample.
- **Prior-art note:**
  - Phase10 CE bound; phase11 w3/Pod S obstruction.

### A11-02 — Valid reductions after CE failure: H(p)>=H2(p)=L_n+ln(1/q_x), q_x=||p||²/m_n, so H−L_n>=ln(1/q_x). Hence any exponential collision decay q_x≤e^{-c n} (c>0) ⇒ H−L_n≥c n ⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ. Max-atom p_x<=m only gives q_x<=1. Conditional Rényi-2 row bound: with B=Σ_x p_x p_y² M_xy², H(Y|X)>=−ln(B/m²); since M_xy²=W_{s²}^{⊗n}_xy≤W_s^{⊗n}_xy entrywise (s<1,a≥0) and (Mp)_y=m on support, B≤m||p||², so −ln(B/m²)≥ln(m/||p||²)=ln(1/q_x)=H2 gap; subtracting nΛln(1/s)>0 gives bound ≤H2 gap−nΛln1/s≤H2 gap, dominated by H2. Numerics uniform n3 R2 2.1108<H2 2.2399; hyperplane R2 .08125<H2 gap .29403. Renyi α family only ≤L_n; α→∞ max atom≤m. Exponential collision unproved; no counterexample.

- **Pod/source:** A  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID REDUCTIONS/SUFFICIENT TARGET (EXPONENTIAL COLLISION); R2 ROW BOUND DOMINATED BY H2; UNPROVED; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Valid reductions after CE failure: H(p)>=H2(p)=L_n+ln(1/q_x), q_x=||p||²/m_n, so H−L_n>=ln(1/q_x). Hence any exponential collision decay q_x≤e^{-c n} (c>0) ⇒ H−L_n≥c n ⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ. Max-atom p_x<=m only gives q_x<=1. Conditional Rényi-2 row bound: with B=Σ_x p_x p_y² M_xy², H(Y|X)>=−ln(B/m²); since M_xy²=W_{s²}^{⊗n}_xy≤W_s^{⊗n}_xy entrywise (s<1,a≥0) and (Mp)_y=m on support, B≤m||p||², so −ln(B/m²)≥ln(m/||p||²)=ln(1/q_x)=H2 gap; subtracting nΛln(1/s)>0 gives bound ≤H2 gap−nΛln1/s≤H2 gap, dominated by H2. Numerics uniform n3 R2 2.1108<H2 2.2399; hyperplane R2 .08125<H2 gap .29403. Renyi α family only ≤L_n; α→∞ max atom≤m. Exponential collision unproved; no counterexample.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/agents/c7-a-w3/outputs/phase11_obstruction.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w3/README.md
- **Laws checked:**
  - H≥H2=-ln||p||²; H2=L_n+ln1/qx
  - M_xy²=(W_s⊗... )²=W_{s²}^{⊗n}_xy≤W_s^{⊗n}_xy entrywise for s<1,a≥0
  - B=Σ_y p_y²(M_{s²}p)_y≤Σ_y p_y²(M_sp)_y=m||p||² on support; off support p_y=0
  - R2 lower≤H2 gap−nΛln1/s≤H2 gap
- **Exact checks / receipts:**
  - Algebra checked; w3 numeric R2 uniform n3 2.110798< H2 2.239945; hyperplane .081251<.294035. Valid; no proof/counterexample claimed. Note 'reduces to exponential collision' is a sufficient target, not equivalence.
- **Proof gaps:**
  - No proof q_x≤e^{-c n} or H≥L+c n; H2 gap positivity alone insufficient (ln1/qx→0 possible).
- **Prior-art note:**
  - Phase10 H2/PZ; phase11 w3 reductions.

### A11-03 — n=2 exact rational KKT candidates independently verified: s=.56 (14/25): m=13190812676266797/144694809804295625=.0911629981345412, support21; s=.58(29/50): m=60526034141811/655999347571844=.09226538771089599,support20; s=.60(3/5):m=143104/1534511=.09325707016762995,support20. All p exact rational positive sum1; on-support Mp=m exact residual0; off-support slacks exact positive min .00037983906061/.00327419090188/.00669372849070; Mp full min=m. Tangent Hessian restricted to sum-zero support space is POSITIVE DEFINITE: true min eigenvalues .12427148234(.56),.10974394141(.58),.09626453510(.60) (my independent spectrum; w1 03 corrected values); no higher zero modes => strict second-order local minima. Support orbits under (D7×D7)⋊S2: size98 stabilizer4 each; .58/.60 same orbit, .56 distinct. Entropy floors pass at these candidates rigorously (w5 intervals): H−17/16L lower .278421/.242365/.210164; H2−17/16L lower .196988/.163851/.135013; c ranges .2141-.2166/.1957-.1984/.1792-.1840. Only local KKT, NOT global optimality.

- **Pod/source:** A  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED EXACT KKT/STRICT LOCAL MINIMA N2 AT THREE RATIONAL S; EXACT M/SLACKS VERIFIED; NOT GLOBAL CERTIFICATION; W1 RAW JSON HAS TWO NUMERIC-REPORT BUGS (RESIDUAL/TANGENT EIG) BUT CLAIMS/ROOT CORRECT  |  **Auditor:** c7-v-w4
- **Claim:** n=2 exact rational KKT candidates independently verified: s=.56 (14/25): m=13190812676266797/144694809804295625=.0911629981345412, support21; s=.58(29/50): m=60526034141811/655999347571844=.09226538771089599,support20; s=.60(3/5):m=143104/1534511=.09325707016762995,support20. All p exact rational positive sum1; on-support Mp=m exact residual0; off-support slacks exact positive min .00037983906061/.00327419090188/.00669372849070; Mp full min=m. Tangent Hessian restricted to sum-zero support space is POSITIVE DEFINITE: true min eigenvalues .12427148234(.56),.10974394141(.58),.09626453510(.60) (my independent spectrum; w1 03 corrected values); no higher zero modes => strict second-order local minima. Support orbits under (D7×D7)⋊S2: size98 stabilizer4 each; .58/.60 same orbit, .56 distinct. Entropy floors pass at these candidates rigorously (w5 intervals): H−17/16L lower .278421/.242365/.210164; H2−17/16L lower .196988/.163851/.135013; c ranges .2141-.2166/.1957-.1984/.1792-.1840. Only local KKT, NOT global optimality.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/agents/c7-a-w1/outputs/01_exact_kkt_candidates.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w2/outputs/n2_certificates.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w5/outputs/n2_certification.json
  - runs/phase11/pod_v_verify/c7-v-w4/outputs/audit_n2_kkt.out
- **Laws checked:**
  - Fraction Gaussian solve of M_SS p−m1=0,sum p=1; exact p>0; dual slack (Mp)_j−m>=0 off support
  - tangent Hessian B^T M_SS B (B basis sum-zero) eigenvalues >0 => strict local min at fixed support
  - support orbit classification finite exact symmetry group order392
- **Exact checks / receipts:**
  - audit_n2_kkt.out: all sum_p=1, minp>0, actual support KKT residual=0 exactly, energy−m=0, dual slack min positive, dual feasible true; true tangent eig mins .124271/.109743/.096265>0, maxima2.5208/2.5253/2.5930; w1 03 matches. IMPORTANT: w1 01 JSON residual_max ~.181/.161/.181 is bogus due script Mv(i,j) using support ordinals instead of support[i],support[j]; actual exact residual0 (w2/w5/root use correct zero). w1 01 tangent_eig_min~0 is trivial constant-vector zero because it drops largest instead of zero eigenvector; true min tangent eig positive as above; second_order_local_min true conclusion still valid. Root uses correct true values.
- **Proof gaps:**
  - Only local KKT+SOSC at three s; global optimality open; no exhaustive support exclusion.
- **Prior-art note:**
  - Phase10 w2 candidates; phase11 exact rational certification.

### A11-04 — NEW rigorous exact rational lower bound for n=2 all window (w5), independently verified: s0=55495813208737/10^14 < u1=.5549581320873712; scale1e8; Wint 24x49 integer (rank24); m_rat=908519569864053/10^16=.0908519569864053; A2(s0)=W_{s0}⊗W_{s0} 49x49 exact; P=Wint^T Wint/scale² exact PSD by Gram; N=A2(s0)−m_rat J−P entrywise ≥0 exact (min entry exactly0); identity exact. Since every entry of A2(s) is monomial s^a (a=0,1,2) nondecreasing for s≥0 and s0<u1≤s, p^T A2(s)p≥p^T A2(s0)p=m_rat+p^T P p+p^T N p≥m_rat for p∈Δ. Hence m2(s)≥m_rat for ALL s∈[u1,3/5]. This is 1.5295821e-8 below θ^{-2}=.09085197228222658, rigorous bracket at u1 [m_rat,θ^{-2}]; still far below s=.56 candidate .091162998 (gap≥.00031102585), so GLOBAL OPTIMALITY NOT PROVED. w5 DNN values solver-dependent floats; root K1 .60 exact prior phase6 m_K1=92765173/1e9=.092765173; .56/.58 K1 numeric only.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID RIGOROUS EXACT RATIONAL LOWER BOUND M2(S)≥.0908519569864053 ALL WINDOW; INDEPENDENTLY VERIFIED; TOO WEAK TO CERTIFY N2 GLOBAL; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** NEW rigorous exact rational lower bound for n=2 all window (w5), independently verified: s0=55495813208737/10^14 < u1=.5549581320873712; scale1e8; Wint 24x49 integer (rank24); m_rat=908519569864053/10^16=.0908519569864053; A2(s0)=W_{s0}⊗W_{s0} 49x49 exact; P=Wint^T Wint/scale² exact PSD by Gram; N=A2(s0)−m_rat J−P entrywise ≥0 exact (min entry exactly0); identity exact. Since every entry of A2(s) is monomial s^a (a=0,1,2) nondecreasing for s≥0 and s0<u1≤s, p^T A2(s)p≥p^T A2(s0)p=m_rat+p^T P p+p^T N p≥m_rat for p∈Δ. Hence m2(s)≥m_rat for ALL s∈[u1,3/5]. This is 1.5295821e-8 below θ^{-2}=.09085197228222658, rigorous bracket at u1 [m_rat,θ^{-2}]; still far below s=.56 candidate .091162998 (gap≥.00031102585), so GLOBAL OPTIMALITY NOT PROVED. w5 DNN values solver-dependent floats; root K1 .60 exact prior phase6 m_K1=92765173/1e9=.092765173; .56/.58 K1 numeric only.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/agents/c7-a-w5/outputs/n2_dnn_rational_certificate.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w5/outputs/n2_certification.json
  - runs/phase11/pod_v_verify/c7-v-w4/outputs/audit_n2_rational_bound.out
- **Laws checked:**
  - P=Wint^T Wint/scale² PSD exactly (Gram)
  - A2(s0)−m_rat J−P=N≥0 exact => p^T A2(s0)p≥m_rat
  - A2(s) entrywise nondecreasing s≥0 => m2(s)≥m2(s0)≥m_rat all window
  - u1: m2(u1)=θ^{-2} by product p1⊗p1 upper and m_rat lower
- **Exact checks / receipts:**
  - audit_n2_rational_bound.out independently rebuilds A2(s0), P, N using Fractions: s0<u1 true; Wint rank24; N min entry 0, all nonnegative exact true; identity exact true; m_rat .0908519569864053; theta^-2 .09085197228222658; loss -1.529582e-8. Valid rigorous all-window lower bound; no global optimality.
- **Proof gaps:**
  - Bound is far below candidates .09116/.09227/.09326; need stronger rational PSD+N/SOS/K2 or support exclusion; global n2 open.
- **Prior-art note:**
  - Phase10 DNN floats; phase11 w5 rational PSD+N cert.

### A11-05 — n=2 global certification status remains OPEN: K1 (level-1 Parrilo/copositive) lower bounds: s=.56 .091080363083 (numeric SDP only), s=.58 .091954596054 (numeric only), s=.60 .092765173 exact rational prior Phase6/7 cert m_K1=92765173/1e9 (w5 verifies, gap .000491897 to candidate .093257070). K1 gaps 8.2635e-5(.56),3.1079e-4(.58),4.9190e-4(.60); K1 closes ~73% of DNN→candidate gap at .56. DNN bounds are floating solver outputs and are NOT rigorous: SCS .56 .090852073974,.58 .090852205887,.60 .090851152034; CLARABEL .090851972235,.090851971397,.090851971757; they disagree up to ~1e-6, not interval certified. Root §0 table lists DNN θ^-2=.090851972282 for all s; actual SCS/CLABEL values differ (SCS .60 below θ^-2; CLARABEL below θ^-2); DNN column is shorthand/not literal rigorous bound; root §1/w5 correctly label DNN floating. w2 own K1 SOS symmetry-reduced run returned SCS infeasible ~62s likely quotient bug, not used; no K2/higher cert; w5 single add/remove/swap around .6 and .56 found no better valid KKT (finite neighborhood only); w4 translation average .091722449>candidate .091162998 (worse); M=W⊗W indefinite for s>u1 (20 negative eigs); B&B coarse no gap closure. Hence global n2 not certified; no counterexample.

- **Pod/source:** A  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE WITH AUDIT FLAG: N2 GLOBAL NOT CERTIFIED; ONLY .60 K1 EXACT RATIONAL; .56/.58 K1 AND DNN ARE FLOATING SDP VALUES (NOT RIGOROUS); ROOT DNN TABLE SHORTHAND INACCURATE BUT §1/W5 CORRECT; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** n=2 global certification status remains OPEN: K1 (level-1 Parrilo/copositive) lower bounds: s=.56 .091080363083 (numeric SDP only), s=.58 .091954596054 (numeric only), s=.60 .092765173 exact rational prior Phase6/7 cert m_K1=92765173/1e9 (w5 verifies, gap .000491897 to candidate .093257070). K1 gaps 8.2635e-5(.56),3.1079e-4(.58),4.9190e-4(.60); K1 closes ~73% of DNN→candidate gap at .56. DNN bounds are floating solver outputs and are NOT rigorous: SCS .56 .090852073974,.58 .090852205887,.60 .090851152034; CLARABEL .090851972235,.090851971397,.090851971757; they disagree up to ~1e-6, not interval certified. Root §0 table lists DNN θ^-2=.090851972282 for all s; actual SCS/CLABEL values differ (SCS .60 below θ^-2; CLARABEL below θ^-2); DNN column is shorthand/not literal rigorous bound; root §1/w5 correctly label DNN floating. w2 own K1 SOS symmetry-reduced run returned SCS infeasible ~62s likely quotient bug, not used; no K2/higher cert; w5 single add/remove/swap around .6 and .56 found no better valid KKT (finite neighborhood only); w4 translation average .091722449>candidate .091162998 (worse); M=W⊗W indefinite for s>u1 (20 negative eigs); B&B coarse no gap closure. Hence global n2 not certified; no counterexample.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md §0,§1
  - runs/phase11/pod_a_algebraic/agents/c7-a-w4/outputs/phase11_summary.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w2/outputs/sos_k1_s056.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w5/outputs/n2_certification.json
- **Laws checked:**
  - K1 lower bounds only certifying if exact rational; only .60 prior exact; .56/.58 numeric SDP upper? values as lower bounds not rigorous without dual residual cert
  - DNN SDP float outputs not rigorous lower bounds; solvers disagree ~1e-6
  - single-swap finite neighborhood not exhaustive 49 choose20; B&B weak
- **Exact checks / receipts:**
  - Read root/w4/w5/w2; w5 reproduces DNN values and explicitly says NOT rigorous; w5 rational cert A11-04 is only rigorous new all-window lower bound .0908519569864053; K1 .60 exact prior phase6 found. Root honest global open. DNN table shorthand flagged; no proof/counterexample.
- **Proof gaps:**
  - Need K1/K2 exact rational lower up to candidates or exhaustive support exclusion; global n2 open; no certified counterexample.
- **Prior-art note:**
  - Phase2/5/6 K1; phase10 DNN; phase11 w4/w5.

### A11-06 — Entropy-gap status phase11: no proof of any positive uniform c/β, H≥L_n+c n, or H≥(17/16)L_n; no certified counterexample. CE uniform positivity refuted by uniform global minimizers n≥2 (A11-01); actual H−L positive on all known candidates (hyperplane n3 c=.0980115451 tightest; uniform c=.746648; n2 KKT c .1815-.2240; n1 c .3284-.3305). H2 bound H−L≥ln1/qx; exponential collision qx≤e^{-cn} sufficient unproved; R2 row bound dominated by H2; Renyi family trivial; max atom only qx≤1. n2 candidates pass floors rigorously but only local KKT; n>=3 global optimality open; s>u1 open. Corridor unchanged; no finite-level Theta.

- **Pod/source:** A  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: ENTROPY GAP UNPROVED, CE ROUTE INSUFFICIENT, NO CERTIFIED COUNTEREXAMPLE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Entropy-gap status phase11: no proof of any positive uniform c/β, H≥L_n+c n, or H≥(17/16)L_n; no certified counterexample. CE uniform positivity refuted by uniform global minimizers n≥2 (A11-01); actual H−L positive on all known candidates (hyperplane n3 c=.0980115451 tightest; uniform c=.746648; n2 KKT c .1815-.2240; n1 c .3284-.3305). H2 bound H−L≥ln1/qx; exponential collision qx≤e^{-cn} sufficient unproved; R2 row bound dominated by H2; Renyi family trivial; max atom only qx≤1. n2 candidates pass floors rigorously but only local KKT; n>=3 global optimality open; s>u1 open. Corridor unchanged; no finite-level Theta.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md
  - runs/phase11/pod_a_algebraic/PHASE11_BLOCKER.md
  - runs/phase11/pod_a_algebraic/agents/c7-a-w5/README.md
- **Laws checked:**
  - no proof/no counterexample; CE not sufficient; H2/exponential collision unproved
  - known candidates pass floors; actual gaps positive
- **Exact checks / receipts:**
  - Read root/w3/w5/Pod S; audit_ce_uniform.out confirms CE negative but gaps positive; no entropy-gap violation. Corridor unchanged.
- **Proof gaps:**
  - Proof H≥L+c n or exponential collision/stronger mechanism; all-n; s>u1; no unconditional Theta.
- **Prior-art note:**
  - Phase10 entropy gap; phase11 CE obstruction/n2.

### A11-07 — Supporting finite structure/search phase11: w1 260 projected-gradient starts x300 iterations at .56/.58/.60: best .56 .09118998096 (above exact candidate .091162998), .58 matches .092265387710896,.60 matches .093257070167630; grid s=.555 .090857180954 support48, .565 .091545249567 support22, .575 .092000146421 support20,.59 .092775711371 support20; no lower minimizer. Support orbit classification: winning supports orbit size98 stabilizer4; .58/.60 same orbit,.56 distinct; canonical supports recorded; tangent eig min5 positive; no higher-order zero modes. w4: M=W⊗W 20 negative eigenvalues for s>u1; translation average .091722449>candidate .091162998 (translation-invariant not optimal); λ_min(K_T)>0 .0100/.00589/.00250; rank P6; K1 exact only .60; B&B coarse weak; multistart/support search finite, no counterexample.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE STRUCTURE/SEARCH: LOCAL CANDIDATES/ORBITS STABLE IN TESTED NEIGHBORHOODS; NO LOWER/COUNTEREXAMPLE; NOT GLOBAL PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Supporting finite structure/search phase11: w1 260 projected-gradient starts x300 iterations at .56/.58/.60: best .56 .09118998096 (above exact candidate .091162998), .58 matches .092265387710896,.60 matches .093257070167630; grid s=.555 .090857180954 support48, .565 .091545249567 support22, .575 .092000146421 support20,.59 .092775711371 support20; no lower minimizer. Support orbit classification: winning supports orbit size98 stabilizer4; .58/.60 same orbit,.56 distinct; canonical supports recorded; tangent eig min5 positive; no higher-order zero modes. w4: M=W⊗W 20 negative eigenvalues for s>u1; translation average .091722449>candidate .091162998 (translation-invariant not optimal); λ_min(K_T)>0 .0100/.00589/.00250; rank P6; K1 exact only .60; B&B coarse weak; multistart/support search finite, no counterexample.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/agents/c7-a-w1/outputs/02_multistart_search.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w1/outputs/03_support_orbits_classification.json
  - runs/phase11/pod_a_algebraic/agents/c7-a-w4/README.md
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md
- **Laws checked:**
  - projected gradient/multistart finite; support orbit group order392; eigen computations numeric
  - translation average energy computed; no proof/min over all distributions
- **Exact checks / receipts:**
  - Read w1 outputs/w4 summary; matches exact candidates; support orbit equality w1; root consistent. Finite searches not exhaustive; no overclaim.
- **Proof gaps:**
  - Finite random/projected-gradient starts; single-swap finite; no exhaustive support exclusion or K2.
- **Prior-art note:**
  - Phase10 n2 KKT; phase11 structural.

### A11-08 — Pod A phase11 root/docs/overclaim audit: PHASE11_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, STATUS present by16:32; lead+w1-w5 outputs present. Root honest: n2 global NOT certified; K1 gaps; DNN floats not rigorous; entropy gap no proof/no certified counterexample; CE uniform positivity refuted; no finite-level Theta; corridor unchanged. Audit flags/corrections: (1) w1 01_exact_kkt_candidates.json residual_max .181/.161/.181 is bogus indexing bug; true exact support residual0 (w2/w5/root correct); (2) w1 01 tangent_eig_min ~0 is trivial constant-vector zero because script drops largest instead of zero; true tangent eigs min .124271/.109744/.096265 positive (w1 03/root correct); second_order conclusion true. (3) Root §0 DNN column .090851972282 for all s not literal solver values (SCS .56 .090852074,.58 .090852206,.60 .090851152; CLARABEL ~.0908519714-.0908519722), and not rigorous; root §1/w5 explicitly say DNN floating. (4) w2 own K1 SOS run infeasible likely bug/not used; no overclaim. No material overclaim affecting conclusions; root correct on substantive claims.

- **Pod/source:** A  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT WITH FLAGGED NUMERICAL-REPORT BUGS: ROOT HONEST/OPEN, SUBSTANTIVE CLAIMS CORRECT; W1 RAW JSON RESIDUAL/TANGENT EIG BUGS; ROOT DNN SHORTHAND; NO MATERIAL OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase11 root/docs/overclaim audit: PHASE11_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, STATUS present by16:32; lead+w1-w5 outputs present. Root honest: n2 global NOT certified; K1 gaps; DNN floats not rigorous; entropy gap no proof/no certified counterexample; CE uniform positivity refuted; no finite-level Theta; corridor unchanged. Audit flags/corrections: (1) w1 01_exact_kkt_candidates.json residual_max .181/.161/.181 is bogus indexing bug; true exact support residual0 (w2/w5/root correct); (2) w1 01 tangent_eig_min ~0 is trivial constant-vector zero because script drops largest instead of zero; true tangent eigs min .124271/.109744/.096265 positive (w1 03/root correct); second_order conclusion true. (3) Root §0 DNN column .090851972282 for all s not literal solver values (SCS .56 .090852074,.58 .090852206,.60 .090851152; CLARABEL ~.0908519714-.0908519722), and not rigorous; root §1/w5 explicitly say DNN floating. (4) w2 own K1 SOS run infeasible likely bug/not used; no overclaim. No material overclaim affecting conclusions; root correct on substantive claims.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md
  - runs/phase11/pod_a_algebraic/PHASE11_BLOCKER.md
  - runs/phase11/pod_a_algebraic/PHASE11_LEDGER.md
  - runs/phase11/pod_a_algebraic/STATUS.md
  - runs/phase11/pod_a_algebraic/agents/c7-a-w1/outputs/01_exact_kkt_candidates.json
- **Laws checked:**
  - compare root/worker claims to receipts; exact vs numeric vs floating; check global/local labels
- **Exact checks / receipts:**
  - Independent audit_n2_kkt.out/audit_n2_rational_bound.out/audit_ce_uniform.out confirm true claims and expose w1 JSON bugs; root uses corrected values; w5 rigorous rational bound verified. Minor inaccuracies documented; no overclaim on global optimality or Theta.
- **Proof gaps:**
  - n2 global open; entropy-gap/CE uniform proof absent; no counterexample; no Theta bound.
- **Prior-art note:**
  - Phase11 Pod A root.

### A11-09 — Pod A phase11 overall: exact n2 KKT local certificates; n2 global still open with K1 gaps 8.26e-5/3.11e-4/4.92e-4 and rigorous new rational all-window lower m2≥.0908519569864053; CE uniform positivity refuted by uniform global minimizers n≥2; entropy gap unproved no counterexample; no new G_p/Q_H/Theta bounds; H3/closure unchanged. Corridor unchanged 3.2588407547461085..3.3176672073940954.

- **Pod/source:** A  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / HONEST NEGATIVE POD A: NO GLOBAL N2 CERT, NO ENTROPY-GAP PROOF, CE ROUTE INSUFFICIENT; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase11 overall: exact n2 KKT local certificates; n2 global still open with K1 gaps 8.26e-5/3.11e-4/4.92e-4 and rigorous new rational all-window lower m2≥.0908519569864053; CE uniform positivity refuted by uniform global minimizers n≥2; entropy gap unproved no counterexample; no new G_p/Q_H/Theta bounds; H3/closure unchanged. Corridor unchanged 3.2588407547461085..3.3176672073940954.
- **Evidence files:**
  - runs/phase11/pod_a_algebraic/PHASE11_RESULTS.md
  - runs/phase11/pod_a_algebraic/PHASE11_BLOCKER.md
- **Laws checked:**
  - finite/local vs global; no unconditional Theta; corridor unchanged
- **Exact checks / receipts:**
  - Independent receipts confirm; no complete proof; no certified counterexample.
- **Proof gaps:**
  - Global n2; entropy gap/exponential collision; s>u1; n>=3; all-n proof.
- **Prior-art note:**
  - Phase10; phase11 Pod A.

### S11-01 — Pod S phase11 relevant CE obstruction corroboration: diagonal-atom CE bound insufficient; uniform global minimizers n≥2 negative CE (n1+.382020,n2-.086832,n3-.590250,n4-1.039214,n5-1.435941), CE→−∞ while actual gaps=n*.746648>0; hyperplane n3 CE+.117456 below weak target .224862 and strong target .294035 despite actual gap=.294035; n3 max-atom vertex CE−.01113 and 15 random n3 LP vertices negative CE min−.06165 with actual gaps≥.8734; n3 8 coset mixtures negative CE min−.55536 with actual H−L positive; n2 random vertices CE min+.13684; no new proof/no counterexample for u1-face collision/entropy floor; targets open; no finite-only Theta. Gibbs identities/t-parametrization verified. Pod S agrees with Pod A w3 uniform obstruction.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** PRIOR/CORROBORATION VALID: CE BOUND INSUFFICIENT (NEGATIVE AT GLOBAL MINIMIZERS N>=2 AND OTHER POINTS); NO ENTROPY-GAP/COLLISION PROOF OR COUNTEREXAMPLE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod S phase11 relevant CE obstruction corroboration: diagonal-atom CE bound insufficient; uniform global minimizers n≥2 negative CE (n1+.382020,n2-.086832,n3-.590250,n4-1.039214,n5-1.435941), CE→−∞ while actual gaps=n*.746648>0; hyperplane n3 CE+.117456 below weak target .224862 and strong target .294035 despite actual gap=.294035; n3 max-atom vertex CE−.01113 and 15 random n3 LP vertices negative CE min−.06165 with actual gaps≥.8734; n3 8 coset mixtures negative CE min−.55536 with actual H−L positive; n2 random vertices CE min+.13684; no new proof/no counterexample for u1-face collision/entropy floor; targets open; no finite-only Theta. Gibbs identities/t-parametrization verified. Pod S agrees with Pod A w3 uniform obstruction.
- **Evidence files:**
  - runs/phase11/pod_s_spectral/PHASE11_RESULTS.md §2
  - runs/phase11/pod_s_spectral/lead/outputs/ce_uniform_check.json
- **Laws checked:**
  - CE formula h(t) etc; uniform/fibre points in P_n global at u1; CE negative does not violate gap (actual positive)
  - targets weak .074953868n, strong .0980115451n per n
- **Exact checks / receipts:**
  - Read Pod S root/lead output; matches Pod A w3/audit_ce_uniform.out values n1-n3; n4,n5 from Pod S lead; actual gaps positive. No overclaim; CE insufficiency valid.
- **Proof gaps:**
  - u1 face collision/entropy floor open; CE not sufficient; no counterexample.
- **Prior-art note:**
  - Phase10 CE; phase11 Pod A w3/Pod S.

### ALL11-01 — FINAL ANSWER phase11: NO complete proof of Theta(C7) exists in audited Pod A/Pod S phase11 material; no certified counterexample to entropy gap or n2 global minimizer. Pod A exact n2 KKT candidates at .56/.58/.60 (m .0911629981345412/.092265387710896/.093257070167630; exact rational positive p, support KKT residual0 exact, dual slacks positive exact, tangent Hessian PD min .124271/.109744/.096265) are strict local minima only; n2 GLOBAL optimality NOT certified. New rigorous exact rational all-window lower bound m2(s)≥m_rat=.0908519569864053 (w5 PSD+nonnegative Gram cert s0< u1; independently verified N>=0 exact, P PSD, identity exact); still far below candidates .091163-.093257 (gap≥.000311) so global open; K1 lower .56 .091080363 numeric,.58 .091954596 numeric,.60 exact .092765173 prior; K1 gaps 8.26e-5/3.11e-4/4.92e-4; DNN floats solver-dependent not rigorous; root DNN table shorthand inaccuracy noted; w1 raw JSON residual/tangent eig bugs but true claims/root correct. Entropy gap: CE bound NOT uniformly positive—uniform p=1/7^n global minimizer at u1 gives CE n1+.382019891,n2-.086832451,n3-.590250355,n4-1.0392,n5-1.4359 (CE→-∞) while actual gaps .746648n>0; independently verified; CE route refuted as uniform mechanism. H2/exponential collision q_x≤e^{-cn} sufficient unproved; R2 row bound dominated by H2; Renyi trivial; max atom weak. No proof any positive c/beta/H≥17/16 L; no certified counterexample; no new G_p/Q_H/Theta bounds; s>u1 open; H3 universal C open (phase6 rigorous lower C>=1.444393409 etc); corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); CE UNIFORM POSITIVITY REFUTED; N2 ONLY LOCAL KKT + RIGOROUS WEAK LOWER BOUND, GLOBAL OPEN; N2 RATIONAL PSD+N LOWER .090851957; NO CERTIFIED COUNTEREXAMPLE; NO UNCONDITIONAL THETA  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase11: NO complete proof of Theta(C7) exists in audited Pod A/Pod S phase11 material; no certified counterexample to entropy gap or n2 global minimizer. Pod A exact n2 KKT candidates at .56/.58/.60 (m .0911629981345412/.092265387710896/.093257070167630; exact rational positive p, support KKT residual0 exact, dual slacks positive exact, tangent Hessian PD min .124271/.109744/.096265) are strict local minima only; n2 GLOBAL optimality NOT certified. New rigorous exact rational all-window lower bound m2(s)≥m_rat=.0908519569864053 (w5 PSD+nonnegative Gram cert s0< u1; independently verified N>=0 exact, P PSD, identity exact); still far below candidates .091163-.093257 (gap≥.000311) so global open; K1 lower .56 .091080363 numeric,.58 .091954596 numeric,.60 exact .092765173 prior; K1 gaps 8.26e-5/3.11e-4/4.92e-4; DNN floats solver-dependent not rigorous; root DNN table shorthand inaccuracy noted; w1 raw JSON residual/tangent eig bugs but true claims/root correct. Entropy gap: CE bound NOT uniformly positive—uniform p=1/7^n global minimizer at u1 gives CE n1+.382019891,n2-.086832451,n3-.590250355,n4-1.0392,n5-1.4359 (CE→-∞) while actual gaps .746648n>0; independently verified; CE route refuted as uniform mechanism. H2/exponential collision q_x≤e^{-cn} sufficient unproved; R2 row bound dominated by H2; Renyi trivial; max atom weak. No proof any positive c/beta/H≥17/16 L; no certified counterexample; no new G_p/Q_H/Theta bounds; s>u1 open; H3 universal C open (phase6 rigorous lower C>=1.444393409 etc); corridor unchanged 3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta.
- **Evidence files:**
  - runs/phase11/pod_v_verify/c7-v-w4/submission.md
  - runs/phase11/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - n2 exact local KKT/SOSC; global not certified
  - rigorous lower m_rat all window; K1 exact only .60; DNN floats not rigorous
  - CE uniform positivity refuted; actual gaps positive; exponential collision unproved
  - no unconditional Theta; H3/closure unchanged
- **Exact checks / receipts:**
  - Independent outputs audit_ce_uniform.out (CE +.3820199,-.08683245,-.59025036; Lambda .5260475418), audit_n2_kkt.out (exact p sums1, support residual0, dual slack positive, tangent eig min .124271/.109744/.096265), audit_n2_rational_bound.out (s0<u1, N≥0 exact, P Gram PSD rank24, identity exact, m_rat .0908519569864053, 1.53e-8 below theta^-2). Read root/w1-w5 and Pod S; no complete proof; no certified counterexample; no Theta bound.
- **Proof gaps:**
  - Global n2 optimality (K1 gaps); entropy gap/exponential collision; CE insufficient; s>u1/n>=3/all-n; H3 universal C; no Theta bound.
- **Prior-art note:**
  - Phase10; phase11 Pod A/Pod S.

### P11-CE-POSITIVITY-REFUTED — Prove Σ_x p_x h_bin(p_x/m_n) >= nΛ_n ln(1/s)+c n for all window global minimizers (CE RHS positivity), some c>0; or find counterexample.

- **Pod/source:** Pod E w2/w3/w4/w5, Pod S w1/w4/w5, Pod A w3 + my independent verification  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED TARGET (CE RHS POSITIVITY FOR ALL GLOBAL MINIMIZERS); CE LOWER BOUND VALID BUT INSUFFICIENT  |  **Auditor:** c7-v-w5
- **Claim:** Prove Σ_x p_x h_bin(p_x/m_n) >= nΛ_n ln(1/s)+c n for all window global minimizers (CE RHS positivity), some c>0; or find counterexample.
- **Laws checked:**
  - CE_identity
  - counterexample
  - scope
- **Exact checks / receipts:**
  - my independent uniform n2 CE−.086832451,n3−.590250355,HxH n6−.213077538 verified; actual H−L positive
  - CE positivity target REFUTED; CE inequality valid but weak; h1 variant worse
  - Pod A/E/S all converge; no path from CE positivity
- **Proof gaps:**
  - CE does not prove true entropy gap H−L>=c n; actual gap remains OPEN no counterexample
- **Prior-art note:**
  - Gibbs/conditional entropy standard
- **Notes:**
  - my independent uniform n2 CE−.086832451,n3−.590250355,HxH n6−.213077538 verified; actual H−L positive
  - CE positivity target REFUTED; CE inequality valid but weak; h1 variant worse
  - Pod A/E/S all converge; no path from CE positivity

### P11-TRUE-ENTROPY-GAP-OPEN — True entropy gap H(p)>=L_n+c n (c>0) or H>=17/16L, collision/PZ condition for all window global minimizers: any proof/certified counterexample?

- **Pod/source:** Pod E/S/A phase11 root/workers  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN: TRUE ENTROPY GAP/COLLISION/PZ UNPROVED, NO CERTIFIED-GLOBAL COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** True entropy gap H(p)>=L_n+c n (c>0) or H>=17/16L, collision/PZ condition for all window global minimizers: any proof/certified counterexample?
- **Laws checked:**
  - status
- **Exact checks / receipts:**
  - no proof any positive c/beta; no certified-global counterexample; all known actual gaps c>0
  - CE positivity refuted does not refute true gap; collision/H2/PZ unproved
  - Theta(C7) open corridor unchanged
- **Proof gaps:**
  - any all-n positive c/beta; global minimizer certification; nonlinear collision/entropy proof; s>u1
- **Prior-art note:**
  - entropy programme phases0-10
- **Notes:**
  - no proof any positive c/beta; no certified-global counterexample; all known actual gaps c>0
  - CE positivity refuted does not refute true gap; collision/H2/PZ unproved
  - Theta(C7) open corridor unchanged

### P11-N2-GLOBAL-CERT — n=2 global minimizer claims: exact rational KKT candidates at s=.56/.58/.60, m2<m1^2, DNN/K1 brackets, KKT/SOS, any global certificate or counterexample?

- **Pod/source:** Pod A w1/w2/w4/w5, Pod V w4/w1 + my independent exact/tangent verification  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL: EXACT RATIONAL KKT/LOCAL-MIN CERTIFICATES VALID; GLOBAL OPTIMALITY OPEN; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** n=2 global minimizer claims: exact rational KKT candidates at s=.56/.58/.60, m2<m1^2, DNN/K1 brackets, KKT/SOS, any global certificate or counterexample?
- **Laws checked:**
  - exact_candidates
  - local_SOS
  - BUG_FLAG
  - global_lower
  - search
  - claim_scope
- **Exact checks / receipts:**
  - my corrected exact solve residual0,p exact,dual slacks>0; tangent Hessian strict positive .124/.110/.096
  - DNN .090851972 < K1 .091080/.091955/.092765 < candidate; global gaps 8.26e-5/.000311/.000492; no cert
  - w1 residual_max/tangent eig min bogus fields flagged; root corrected
- **Proof gaps:**
  - global certificate n2 not achieved; DNN numeric; K1 .56/.58 numeric; no K2/interval B&B; entropy gap all-n open
- **Prior-art note:**
  - n2 StQP prior phases9/10; DNN/K1 copositive
- **Notes:**
  - my corrected exact solve residual0,p exact,dual slacks>0; tangent Hessian strict positive .124/.110/.096
  - DNN .090851972 < K1 .091080/.091955/.092765 < candidate; global gaps 8.26e-5/.000311/.000492; no cert
  - w1 residual_max/tangent eig min bogus fields flagged; root corrected

### P11-CE-STRUCTURE-AND-H1 — CE/Gibbs identities, h binary vs h1 ambiguity, kernel/t-parametrization; any new valid inequality besides CE?

- **Pod/source:** Pod E/S/A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID IDENTITIES/OBSTRUCTIONS; NO NEW PROOF; CE INSUFFICIENT  |  **Auditor:** c7-v-w5
- **Claim:** CE/Gibbs identities, h binary vs h1 ambiguity, kernel/t-parametrization; any new valid inequality besides CE?
- **Laws checked:**
  - identities
- **Exact checks / receipts:**
  - binary CE valid; h1 fails; uniform kernel gap .198 no proof; exponential collision route isolated open
- **Proof gaps:**
  - need full conditional entropy/K or new mechanism; no all-n proof
- **Prior-art note:**
  - information theory phase10-11
- **Notes:**
  - binary CE valid; h1 fails; uniform kernel gap .198 no proof; exponential collision route isolated open

### P11-CARRIED-ALPHA-AND-THETA — carried alpha(Q_H^2)=21 and theta(Q)/Theta(C7) status.

- **Pod/source:** Phase9 alpha=21 carried; no Pod L phase11 dir  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE THEOREM; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(Q_H^2)=21 and theta(Q)/Theta(C7) status.
- **Laws checked:**
  - alpha
  - theta
  - podT
- **Exact checks / receipts:**
  - alpha=21 carried; no new claim
  - theta(Q),Theta(C7) open; no asympt Theta
  - no Pod T/L phase11
- **Proof gaps:**
  - theta-tightness/all-n rate open
- **Prior-art note:**
  - Phase9 alpha proof
- **Notes:**
  - alpha=21 carried; no new claim
  - theta(Q),Theta(C7) open; no asympt Theta
  - no Pod T/L phase11

### P11-PRIOR-ART-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior art/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior internal/classical
  - hygiene: w1 residual/eig fields bug; w4 M_counterexamples crash; S log note contradiction; roots A/S matched E root absent at poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior internal/classical
  - hygiene: w1 residual/eig fields bug; w4 M_counterexamples crash; S log note contradiction; roots A/S matched E root absent at poll
  - no complete proof

### P11-PHI-CAP-AWARE — Cap-aware row-entropy bound phi_s(r): off-diagonal atoms <=s; H(Y|X)>=Σ p_x phi_s(r_x)>=Σ p_x h_bin(r_x); does it give uniform positive CE?

- **Pod/source:** Pod E root/w1-w5 phase11 + my read  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FRAGMENT/OBSTRUCTION: CAP-AWARE PHI_S IMPROVES CE AT SOME POINTS BUT STILL NEGATIVE AT UNIFORM N>=4, H×H; NO PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Cap-aware row-entropy bound phi_s(r): off-diagonal atoms <=s; H(Y|X)>=Σ p_x phi_s(r_x)>=Σ p_x h_bin(r_x); does it give uniform positive CE?
- **Laws checked:**
  - bound
  - insufficient
  - slack
  - quadratic
- **Exact checks / receipts:**
  - phi_s valid but Psi negative uniform n>=4; cap-aware not enough
  - M_bin=H−L−Δ identity; Δ large; CE refuted; full row entropy needed
- **Proof gaps:**
  - full conditional entropy H(K_x) not bounded; offdiag structure unproved; true gap/collision/TRMI open
- **Prior-art note:**
  - Pod E phase11 root; entropy row bound standard
- **Notes:**
  - VALID new cap-aware row-entropy lower bound; still insufficient to prove uniform gap
  - no proof/no counterexample to true H−L gap

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (17 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_ce_u1/README.md`, `pod_s_spectral/w1_ce_u1/submission.md`, `pod_s_spectral/w2_counterexample_search/README.md`, `pod_s_spectral/w2_counterexample_search/submission.md`, `pod_s_spectral/w3_n2_global/README.md`, `pod_s_spectral/w3_n2_global/submission.md`, `pod_s_spectral/w4_gibbs_theory/README.md`, `pod_s_spectral/w4_gibbs_theory/submission.md`, `pod_s_spectral/w5_phase11_audit/README.md`, `pod_s_spectral/w5_phase11_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE11_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase10.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase10.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase11_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase11_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase11_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (19 candidate-bearing docs): `pod_a_algebraic/PHASE11_BLOCKER.md`, `pod_a_algebraic/PHASE11_LEDGER.md`, `pod_a_algebraic/POD_REPORT.json`, `pod_a_algebraic/POD_REPORT.md`, `pod_a_algebraic/agents/c7-a-w1/README.md`, `pod_a_algebraic/agents/c7-a-w1/outputs/01_exact_kkt_candidates.json`, `pod_a_algebraic/agents/c7-a-w1/submission.json`, `pod_a_algebraic/agents/c7-a-w2/README.md`, `pod_a_algebraic/agents/c7-a-w2/submission.json`, `pod_a_algebraic/agents/c7-a-w3/README.md`, `pod_a_algebraic/agents/c7-a-w3/submission.json`, `pod_a_algebraic/agents/c7-a-w4/README.md`, `pod_a_algebraic/agents/c7-a-w4/outputs/phase11_summary.json`, `pod_a_algebraic/agents/c7-a-w4/submission.json`, `pod_a_algebraic/agents/c7-a-w5/README.md`, `pod_a_algebraic/agents/c7-a-w5/submission.json`, `pod_a_algebraic/agents/lead/README.md`, `pod_a_algebraic/agents/lead/outputs/phase11_gap_summary.json`, `pod_a_algebraic/agents/lead/submission.json`

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


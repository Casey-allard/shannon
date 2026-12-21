# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T22:45:18+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **30**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=1, `OTHER`=1, `OVERCLAIM`=1, `PRIOR_ART`=3, `PROVED_FRAGMENT`=2, `REFUTED`=8, `VALID_FRAGMENT`=13.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P16-CAL-01 — Phase-16 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase16 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase16/pod_v_verify/lead/outputs/pod_v_harness_p16.json
  - runs/phase16/pod_v_verify/lead/outputs/check_pod_l_constants_p16.json
  - runs/phase16/pod_v_verify/lead/outputs/check_msquad47_p16.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P16-STATE — Phase-16 starting state: support-size bound H(Y|X)>=E[L(a)] REFUTED (synthetic + exact global H×H n6 u1 counterexample); Sgap empirical only; R_phi/R2 valid lower bounds positive tested but UNPROVED uniformly; no R_phi<=0 counterexample; no uniform Lambda bound; alpha(Q_H²)=21 oldQ3 expired? carried exact finite; m4 alpha valid; m4 Q_H² product225 best/no>=226/alpha in[225,299] open; theta-tightness open; no Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-15 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-16 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-15 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. SUPPORT-SIZE BOUND REFUTED: claimed H(Y|X)>=E[L(a)], L=ln C(n,a)+a ln2 invalid direction; fixed-(X,a) support C(n,a)2^a gives H(Y|X,a)<=E[L(a)] upper bound; H(Y|X)>=H(Y|X,a) no EL lower bound. Synthetic X constant,n3,a uniform{0,1,2},Y deterministic given a: H=ln3=1.098612289<EL=1.425555373. Exact global u1 minimizer H×H n6: q_a{0:.5553985745,3:.3797042089,6:.0648972166}; EL=2.1969647949>EH=1.4881433648 diff-.7088214301; actual gap=.5880692707; Sgap=1.2968907009>gap; H−L>=Sgap FALSE at global H×H. Sgap empirical only; root corrected17:34:49 retracting bound wording. Sgap diagnostics positive tested min p1+.0244143935,H+.0796992739; no negative; Sgap>=κμ κ=ln(2u1)=.104284574798 heuristic algebra only. No uniform Lambda lower bound: known min Lambda=.129620369 p* n3 s=.6; s=1 codes Λ=0 outside window. R_phi/R2 VALID lower bounds (φ=min entropy on collision shell) positive tested but UNPROVED uniformly; no Rphi<=0/R2<=0/true-gap counterexample; R_phi(H×H)=+.304981326>0 actual gap .588069271>0; min Rphi+.15249066 at H u1 c=.05083022; R2 min+.08125121 c2=.02708374 unproved; R1=1−C fails H -.03788423; per-coordinate obstruction H levels2,3 deterministic C=1,phi=0; Rphi additive tensors. m4 Q_H² carried: G=Q_(1,1,2,3)343v deg80 alpha15 exact; product A×A225 zero-conflict; lift H² order49 ->11025 words C7^8; targets226->11074,248->12152 not reached; no code>=226 found; theta(G^2)=theta(G)^2=299.548039152 -> alpha<=299; Schrijver no improvement; row-fibre LP321.5625/MILP120s incumbent310 scalar not realizable/dual320 weak; exact alpha(G^2) in[225,299] OPEN; no product-optimality/theta-tightness proof. m4 phase13 alpha valid:1123=15,0123=14,1122=14,1113=15,1112=15,0112∈{14,15}; nontight0113=14,0012=10. alpha(C7^4)=108 NOT exact/never upper authority108<=alpha<=112(Lean114); Phase12 B&B LB1/16 invalid true0; Phase11 rational lower m2>=.0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e-5/3.11e-4/4.92e-4. Carried exact finite alpha(Q_H^2)=21 old Q3 (four independent kInfeasible; alpha(G')=20; no22-set); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family/no strict multiplicative upper below theta(Q); one-way implication only. H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard numeric E77_6,13,16,28,F567; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. No Pod S/L/A/T phase15. Phase-16 focus: audit R_rep identity/tests and R_phi optimization claims.
- **Evidence files:**
  - runs/phase15/pod_v_verify/PHASE15_VERIFICATION.md
  - PHASE15_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase15 open obligations carried; R_rep identity/tests and R_phi optimization claims untested

### P16-RESULT-RREP — Phase 16 R_rep/E[Z] identity REFUTED in general (p2 actual .6174995000 vs candidate .6129735246; candidate=full-row collision); sign overgeneralization actual>candidate false (23 candidate>actual,20 actual>candidate; Kperp); actual sequential R_rep positive all tested min+.0812512111 H u1 but UNPROVED uniformly; Jensen hierarchy R_rep<=R2<=Rphi<=H-L valid; no R_rep<=0 counterexample; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED IDENTITY + SIGN OVERGENERALIZATION CORRECTED (E[Z] CANDIDATE FALSE P2; FULL-ROW COLLISION NOT PRODUCT OF C_I; BOTH SIGNS; ACTUAL SEQUENTIAL R_REP POSITIVE ALL TESTED MIN+.0812512111 H U1 BUT UNPROVED UNIFORMLY; NO R_REP<=0 COUNTEREXAMPLE; JENSEN HIERARCHY VALID; CONDITIONAL ONLY) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-16 R_rep identity/tests audit (w1,w2,w3,w4,w5; Pod E lead/w1-w5): definitions C_i=Σ q_i² sequential conditional collisions, Z=Π_i C_i random over (x,Y_<i) under q; R_rep=−ln E_q[Z]−nΛ_n ln(1/s); Jensen E[−lnZ]>=−ln E[Z] gives R_rep<=R2=ΣE[−lnC_i]−target; hierarchy R_rep<=R2<=R_phi<=H−L valid (H(q_i)>=φ>=−lnC). PROPOSED IDENTITY E_q[Z]=m^{-2} Σ_x p_x p_y² W_xy² is FALSE in general. Candidate equals E_q[Σ_y K_x(y)²]=E_q[∏_i q_i(Y_i)] expected full-row collision K_x(Y), NOT product of sequential conditional collisions ∏_i C_i. p2 n2 u1: actual E[Z]=.6174995000400596, candidate=.6129735245949441, actual−candidate=+.004525975445115 (~.74%); R_rep=+.2535581619,R2=.3114687461,Jensen gap=.0579105842. p1⊗p2: actual .438262417582 vs candidate .435050164065 (diff −.003212253517); p2² actual .381305633 vs cand .375736542; S62 actual .612103164 vs cand .606900915; S65-orig .594519690 vs .589799541; p* .652551313 vs .645978919; S20 .699844903 vs .695283936. w2 identity fails43/51 (holds8: p1,p1²,p1³,uniform n1–3,H u1,Hdef s=.6); w4 fails11/22; equality only special n1/product-symmetric/deterministic C (H etc) cases. SIGN VARIES: among w2 43 failures candidate−actual positive in 23 (e.g. n2_LP_0 actual EZ=.505914604 < cand=.509525162, candidate−actual +.003610558; LP14 +.008141014) and negative in20 (p2−.004525975; n2_LP_3−.011589088). Kperp n4 u1 actual EZ=.16281893 < cand=.17253853, actual−cand=−.00971960 (candidate>actual). Therefore candidate-based −ln(candidate)−target OVERESTIMATES Rrep only when actual>candidate (w1 rows p2/p1⊗p2/S62/S65/p*/S20/p2²/p1²⊗p2/Kperp? Kperp opposite) and UNDERESTIMATES where candidate>actual (23 w2 LP/mixture failures); it is not a valid substitute in either direction. Root Pod E §0 item1/§2/LEDGER/BLOCKER/POD_REPORT wording "at all observed failures actual>candidate"/"candidate overestimates" is OVERGENERALIZED/FALSE globally; true only w1-tested rows; w1 README same restriction; must correct/record. w3 n=2 covariance formula: actual E[Z]=C1 E[c2(X1)], full-row=E[q1 c2], difference=−Cov(c2,q1); explains both signs. Transient w4 draft briefly had impossible EZ>1 (p1 3.094,H×H829.7 negative Rrep); overwritten corrected; current w4 JSON/README matches w2/w5; ignore draft. ACTUAL sequential R_rep/R2: positive at every tested point; NO R_rep<=0 counterexample found; w2 51 points any_R_rep_le_0 False; w4 22 rows negative[]/any<=0 False; w1 29 rows positive; w5 PTC PASS5/5. Minimum R_rep=+.0812512111 at H n3 u1 (EZ=.5878471827791362,R2=.08125121,Jensen gap0,c=.02708374); next H×H n6+.16250242=2H (EZ .3455643103), Hdef s=.6+.16662106 (EZ .533160638), n2 S20 s=.6+.20374654, p1 n1+.2049999034 (EZ .709737283274,R2 .2639630262,gap.0589631228), p2+.2535581619, S62+.23303594,R2 .28790137, S65-orig+.25151389,R2 .31564481, p*+.22822529,R2 .34380106, p1²+.40999981,R2 .5279260524, p1³+.61499971,R2 .7918890786, p1⊗p2+.45855807,R2 .5754317723,p2²+.50711632,R2 .62293749(gap.11582117),p1⁴+.81999961,R2 1.05585210,gap.23585249 max; p1⁵1.02499952,p1⁶1.22999942,p2³.76067449,p1²⊗p2.66355797,p1²⊗p2².91711613,H⊗p1.28625111,H⊗p2.33480937,H³.24375363,H⁴.32500484,S20².40749308,BranchA.20850467; uniform n1/2/3 EZ .3629939408/.1317646010/.0478297518, R_rep=R2 .70359941/1.40719882/2.11079823 gap0. Min per n n1 p1 .20499990; n2 S20 s=.6 .20374654 (local non-global; u1 global min LP_17 .25314334); n3 H .08125121. Jensen gaps positive where variable Z; zero at H/Hdef/H×H/uniform/p1 powers. Tensor scaling exact/valid: q_{p⊗r}=q_p⊗q_r, sequential sequence concatenates, Z_p⊗r=Z_pZ_r independent ⇒ E Z multiplicative, R_rep/R2/Rphi/Jensen gap additive (diffs≤2.6e−14); verified H×H .1625024222=2H etc. NO uniform proof of R_rep≥c n (or R2/Rphi) obtained; positivity empirical only; no certified-global counterexample. If uniform R_rep≥c n>0 proved ⇒ Jensen R2≥c n ⇒ H−L≥R2≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7 (c=.02708374 gives β≈.022583); unproved. Negative R_rep would kill only this stronger Jensen relaxation; R2/Rphi might survive; not a counterexample to true entropy gap/TRMI. No unconditional Θ; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
  - runs/phase16/pod_v_verify/c7-v-w1/submission.json
  - runs/phase16/pod_v_verify/c7-v-w2/submission.json
  - runs/phase16/pod_v_verify/c7-v-w4/submission.json
  - runs/phase16/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w4/w5 p2 actual EZ .617499500040 vs candidate .612973524595 diff+.004525975445; p1/H/uniform identity holds; w2 fails43/51 w4 fails11/22; sign both: 23 candidate>actual (Kperp actual.16281893<cand.17253853),20 actual>candidate; full-row collision not product C_i
  - actual Rrep positive w2 51/w4 22/w1 29/w5 PASS min H+.0812512111 EZ.587847182779 R2.08125121 gap0 c.02708374; p1+.2049999034,p2+.2535581619,H×H+.16250242=2H; tensor additive; no negative/no uniform proof
- **Proof gaps:**
  - Uniform R_rep>=c n>0 (or R2/Rphi) for all window global minimizers UNPROVED; no all-n proof; positivity empirical only; candidate identity invalid both signs; no certified counterexample; conditional TRMI/Theta only; no Theta(C7) bound

### P16-RESULT-RPHIOPT — Phase 16 R_phi/R2 optimization claims: H n3 u1 remains sampled minimum Rphi+.152490662954/R2+.081251211089; face/LP vertices/mixtures all above, SLSQP converges H; no Rphi<=0 or below-H counterexample; H boundary local evidence only NOT global proof; raw tangent Hessian at interior mixture negative but not certificate; no uniform proof; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE OPTIMIZATION EVIDENCE / OPEN (H U1 SAMPLED MIN RPHI+.152490662954/R2+.081251211089; ALL SAMPLED FACES/LP/MIXTURES HIGHER; SLSQP CONVERGES H; N6 NONPRODUCT NOT EXHAUSTIVE; NO RPHI<=0/BELOW-H COUNTEREXAMPLE; H BOUNDARY LOCAL EVIDENCE ONLY NOT GLOBAL PROOF; RAW INTERIOR TANGENT HESSIAN NEGATIVE NOT CERTIFICATE; NO UNIFORM PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-16 R_phi/R2 optimization audit (w1,w3,w4,w5; Pod S w1-w5): H n3 u1 remains sampled minimum R_phi=.152490662954,R2=.081251211089; target=.4500370470057; H EH=.7440716823762,H−L=.2940346353705; w5 independent audit matches residual−1.7e−16. Pod S w1 on P3 u1 face dim218 (rank125/nullity218): SLSQP starts H_eps1e-2/H_eps1e-3/interior all return H R_phi .152490662955/R2 .081251211088; 25 random LP vertices R_phi .77717–.88824 all>H; random mixtures min R_phi .31612>H; one-sided rays H→vertices min slopes dR_phi>=7.9768,dR2>=1.7854; H→uniform slopes12.65/2.5607. w3 12 random vertices R_phi .811632–.914588;60 random mixtures min .88695961; H→12 vertices lines all above H slopes dR_phi>=8.88687,dR2>=1.99741; coset translates return equal H positive barrier. w2 n3: 80 random vertices min Rphi .79845;134 mixtures min .43222; all8 hyperplane directions equal H (.15249066295/.08125121109); mixtures of8 hyperplanes Rphi1.177788–1.68 or 1.23–1.68>H; n2 120 vertices best Rphi .47951126/R2 .367963 (or .36796)/min R2 .37948578? (w1 says best R2 .37948578; w2/w4 .367963; discrepancy noted report as recorded ranges); products n6 H×H Rphi .3049813259/R2 .1625024222=2H best product; sparse6 evaluator validated H×H to1e-13; n6 nonproduct mixtures NOT evaluated; n6 nullspace not exhaustively tested. NO R_phi≤0/R2≤0 or point below H found; H is local SLSQP/ray evidence only, NOT global proof, not exhaustive. HESSIAN: H is boundary vertex support49; tangent cone z∈kerW³,z_x≥0 outside H; levels2,3 C_i=1 deterministic; φ(C) has kink/non-C² at C=1, derivative diverges; ordinary Hessian at H does not exist/meaningless. w4 raw tangent Hessian at interior mixture pδ=.99H+.01uniform (R_phi .211105846>H,R2 .106893914>H): R_phi all218 eigenvalues negative min−54638.9/max−3261.3; R2 217 negative one positive+98.61; strong nonconvexity/singular boundary curvature but NOT counterexample and NOT Hessian at H; gradients nonzero (R_phi norm37.9,R2 norm20.0); no convexity/minimum proof. Along feasible uniform ray R_phi/R2 increase: t=.001 .160325/.083812; t=.01 .211106/.106894; t=.1?; t=1 2.219799/2.110798; w5 local feasible perturbations increase both (uniform t.001/.01/.1 ΔRphi+.007835/+.058615/+.388695; sparse t.001/.01/.05 ΔRphi+.006392/+.045941/+.166651); no negative descent sampled. R_phi/R2 remain valid lower bounds positive tested, unproved uniformly; no certified-global counterexample; true entropy gap/weak TRMI open/unrefuted; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase16/pod_s_spectral/PHASE16_RESULTS.md
  - runs/phase16/pod_v_verify/c7-v-w1/submission.json
  - runs/phase16/pod_v_verify/c7-v-w4/submission.json
  - runs/phase16/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1 face samples25 vertices .77717-.88824, mixtures min.316116, SLSQP→H .152490662955; w3 12 vertices .811632-.914588,60 mixtures min.88696; w2 80 vertices min.79845,134 mixtures min.43222,8 hyperplane dirs equal H; n6 H×H .304981/.162502; w5 feasible perturbations increase; no below-H/negative
  - w4 raw interior mixture Hessian Rphi all218 negative min−54638.9,R2 217 neg+one+98.61; boundary H Hessian nonexistent/not certificate; uniform ray increases
- **Proof gaps:**
  - No global proof H minimizes Rphi/R2 over all P3/P6 etc; n6 nonproduct mixtures not evaluated; boundary H has no ordinary Hessian; raw negative tangent Hessian at interior mixture is not counterexample/certificate; no Rphi<=0/below-H counterexample found; Rphi/R2 positivity unproved uniformly; no Theta(C7) bound

### P16-W1-REPRO — w1 phase16 final: R_rep/E[Z] identity refuted p2; actual R_rep positive tested unproved; R_phi optimization H best sampled no proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID_FRAGMENT (R_REP IDENTITY REFUTED P2; ACTUAL RREP POSITIVE TESTED UNPROVED; R_PHI OPTIMIZATION H BEST SAMPLED LOCAL ONLY NO GLOBAL PROOF; CANDIDATE SIGN OVERGENERALIZATION NOTED) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase16 final: 102 files; ALL_PHASE16_SELFTESTS_PASSED, PHASE16_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 3f057daad6c53a0c9f87dc87b006f9da1a809f300ee4ad4e931cecd074e86bff (98 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. R_REP/E[Z] identity: own prefix-DP audit audit_rrep_phase16.py: p1 actual EZ .709737283=candidate .709737283,Rrep+.2049999034,R2.2639630262; p2 n2 actual .617499500040 vs candidate .612973524595 diff candidate−actual−.004525975445 (~.74%),Rrep+.2535581619,R2.3114687461,gap.0579105842; p1² holds actual.503727011,Rrep+.4099998068,R2.5279260524; p1³ holds .357513840,Rrep+.6149997102,R2.7918890786; p1⊗p2 actual .438262418 vs cand .435050164 diff−.003212253517,Rrep+.4585580653,R2.5754317723; H u1 EZ.587847182779 holds,Rrep=R2+.0812512111; H s=.6 .533160638,Rrep+.1666210574; uniform n1/2/3 EZ .3629939408/.1317646010/.0478297518,Rrep=R2.7035994108/1.4071988216/2.1107982324 gap0; H×H EZ.345564310,Rrep.1625024222=2H. Candidate equals full-row collision E[Σ_y K_x(y)²]=E[∏q_i(Y_i)] not product C_i; w2 fails43/51 (holds8),w4 fails11/22; w5 confirms. Sign both directions: w2 23 candidate>actual (Kperp n4 actual EZ.16281893<cand.17253853 diff actual−cand−.0097196),20 actual>candidate; candidate-based overestimates only actual>cand, underestimates when cand>actual; not valid substitute; root/w1 wording all observed failures actual>candidate overgeneralized. Actual Rrep positive all tested (w2 51 any<=0 False,min H+.0812512111;w4 22;w1 29;w5 PASS5/5); no Rrep<=0 found; tensor EZ multiplicative/Rrep additive exact (H×H=2H,H³.24375363,p1⁴.81999961,p2².50711632). No uniform proof Rrep>=c n; no certified counterexample; conditional chain Rrep≥cn⇒R2≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; no unconditional. R_phi optimization Pod S: best H+.152490662954/R2+.081251211089;80 random u1 vertices all Rphi≥.85,mixes higher;134 mixtures best H; n2 120 samples best Rphi.47951; n6 8-hyperplane mixes best1.1778; SLSQP→H; H local along tested directions only, n6 nullspace not exhaustive; no Rphi≤0. Raw tangent Hessian at interior mixture negative not certificate; boundary H Hessian nonexistent. Carried m4 Q_H² product225/no≥226/alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; B&B LB0; rational lower valid weak; no new Theta bound. Receipts rrep_phase16_audit.json,phase16_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase16/pod_v_verify/c7-v-w1/submission.json
  - runs/phase16/pod_v_verify/c7-v-w1/README.md
  - runs/phase16/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash3f057daa...98 files; p2 actual EZ.617499500040 vs cand.612973524595; Rrep values positive; H×H=2H; tensor additive; face optimization H best sampled; no proof

### P16-CORR-REGISTER — Phase-16 corrections register

- **Pod/source:** V (phase16 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (R_REP IDENTITY REFUTED BOTH SIGNS; ROOT/W1 SIGN OVERGENERALIZATION CORRECTED; ACTUAL RREP POSITIVE TESTED MIN+.0812512111 BUT UNPROVED UNIFORMLY; NO RREP<=0 COUNTEREXAMPLE; RPHI OPTIMIZATION H SAMPLED MIN/LOCAL ONLY NO GLOBAL PROOF; RAW HESSIAN NOT CERTIFICATE; NO THETA(C7) BOUND); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-16 corrections: (a) R_REP identity E_q[Z]=m^{-2}Σp_xp_y²W² FALSE generally; candidate=full-row collision E[Σ_yK_x(y)²]=E[∏q_i(Y_i)], actual E[∏C_i]; p2 actual .617499500040 vs candidate .612973524595 actual>cand; p1⊗p2,p2²,S62,S65,p*,S20 actual>cand; w2 fails43/51,w4 fails11/22; holds n1,p1 powers,H/Hdef,uniform,H×H. SIGN VARIES: w2 43 failures candidate−actual positive in23 (n2_LP_0 actual.505914604<cand.509525162 diff+.003610558;LP14+.008141014), negative in20 (p2−.004525975;n2_LP_3−.011589088); Kperp n4 actual EZ.16281893<cand.17253853 actual−cand−.0097196. Root Pod E PHASE16_RESULTS §0 item1/§2/LEDGER I1/BLOCKER/POD_REPORT and w1 README claim "at all observed failures actual>candidate"/"candidate overestimates" is FALSE/overgeneralized; true only w1-tested rows; candidate-based −ln(cand)−target overestimates when actual>cand but UNDERestimates when cand>actual; not valid substitute either way. Root must correct wording; identity-false verdict unaffected. w3 n2 covariance formula actual EZ=C1E[c2(X1)],full-row=E[q1c2],diff=−Cov(c2,q1). (b) w4 transient draft briefly had impossible EZ>1 (p1 3.094,H×H829.7,negative Rrep); overwritten corrected; current w4 JSON/README matches w2/w5; ignore draft. Pod V w1 initial? own audit correct; w5 PASS5/5. (c) Actual sequential Rrep valid and positive all tested; no Rrep<=0 counterexample; min Rrep+.0812512111 H u1 (c.027083737); Rrep≤R2≤Rphi≤H−L valid (Jensen+H(q)≥φ≥−lnC); Jensen gap max p1⁴.23585249, zero H/Hdef/H×H/uniform/p1 powers; R2 for p2² .62293749 (root "—" minor); S62 Rrep .23303594, R2 .28790137; S65-orig Rrep .25151389,R2 .31564481 (S65-search stale wrong weights .? do not cite); p* Rrep .22822529,R2 .34380106; S20 .20374654/R2 .26209752; p1⁴ .81999961/R2 1.05585210. Rrep additive tensors exact; positivity empirical only; NO uniform proof Rrep≥cn/R2/Rphi; no certified-global counterexample; conditional only; negative Rrep would kill only stronger Jensen relaxation not R2/Rphi/TRMI. (d) R_phi/R2 optimization: Pod S root present17:44; w1/w2/w3/w4/w5 worker outputs present; H n3 u1 sampled minimum Rphi .152490662954/R2 .081251211089; face P3 dim218 random LP vertices/mixtures all>H; SLSQP converges H; n2 120 samples best Rphi .47951; n6 H×H product .304981/.162502 best product; n6 nonproduct mixtures NOT evaluated; 8 hyperplane directions equal H, their mixtures >H; no Rphi≤0/below-H counterexample; H local sampled evidence only NOT global proof; not exhaustive. w4 raw tangent Hessian at interior mixture pδ=.99H+.01uniform negative (Rphi all218 eig neg min−54638.9/max−3261.3;R2 217neg one+98.61) but NOT Hessian at H (boundary support49,tangent cone,φ kink/non-C² at C=1) and NOT counterexample; gradients nonzero; feasible rays/local perturbations increase; no convexity proof. (e) Carried m4 Q_H² product225 best/no≥226/alpha∈[225,299] open (no phase16 update; Pod L/A absent); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational m2 lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; Phase15 support bound refuted H×H retained; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open. (f) Phase16 dirs Pod E/S/V; no Pod L/A/T; Pod E/S roots complete; all five worker submissions present/integrated. No Pod V pycache. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
  - runs/phase16/pod_s_spectral/PHASE16_RESULTS.md
  - runs/phase16/pod_v_verify/c7-v-w1/submission.json
  - runs/phase16/pod_v_verify/c7-v-w2/submission.json
  - runs/phase16/pod_v_verify/c7-v-w4/submission.json
  - runs/phase16/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - p2 identity refuted; sign both (w2 23 candidate>actual,20 actual>candidate;Kperp); actual Rrep positive w2 51/w4 22/w1 29/w5 PASS min H+.0812512111; Rphi face optimization H min sampled no proof; raw Hessian at interior mixture negative not certificate; no pycache

### P16-REP-IDENTITY-FALSE-SIGNS-VARY — Proposed E_q[Z]=m^{-2}Σp_xp_y²W² identity is FALSE: p2 actual E Z=.6174995000 vs candidate .6129735246; w2 43/51 fail; candidate is full-row collision E_q[Σ_y K_x(y)²]=E_q[∏q_i(Y_i)], actual is E_q[∏C_i]; sign of candidate−actual varies (23 pos/20 neg among 50/51 failures) — root/w1 'all failures actual>candidate/overestimates' overgeneralized

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Proposed identity `E_q[Z]=m^{-2}Σ_{x,y}p_xp_y²W_xy²` for Z=∏_i C_i sequential conditional collisions is **FALSE**. Actual E_q[Z]=E_q[∏_i C_i] by prefix-tree DP. Candidate = Σ_x p_x Σ_y K_x(y)² = E_q[Σ_y K_x(y)²] = E_q[∏_i q_i(Y_i)] (full-row collision / squared product path), not product of sums of squares. My independent receipt outputs/191_rep_pilot.txt: p2 n2 actual E Z=.617499500040, candidate=.612973524595 (cand−actual=−.004525975445); p1⊗p2 actual .438262417582 vs cand .435050164065 (−.003212253517); p1 actual .709737283274=cand; H u1 .587847182779=cand; H .6 .533160637933=cand; uniform n1/2/3 .3629939408/.1317646010/.0478297518=cand; p1² .503727011270=cand;p1³ .357513840491=cand. w2 51 points: identity fails 43, holds 8 (p1,p1²,p1³,uniform n1-3,H u1,Hdef .6); w4 22: fails11/22 incl p2,p1⊗p2,p2²,p1²⊗p2,S62,S65,p*,S20,K⊥n4. **Sign varies:** among w2 43 failures, candidate−actual positive in23 (e.g. n2_LP_0 E Z=.505914603835 < cand=.509525162167 diff +.003610558332; n2_LP_14 positive .008141014) and negative in20 (p2; n2_LP_3 diff−.011589088); my count from w2 JSON. w3 n2 formula actual−candidate=−Cov_{q1}(c2,q1), so either sign possible. Therefore candidate-based `−ln(candidate)−target` is NOT a valid substitute for R_rep: it overestimates where actual>candidate (w1's tested failures p2,p1⊗p2,S62,S65,p*,S20,p2²,p1²⊗p2) but **underestimates where candidate>actual** (23 w2 LP/mixture failures). Safe: identity false both signs; actual E Z must be computed sequentially; candidate cannot be used. Root/w1 say 'all observed failures actual>candidate'/'candidate overestimates' — true only for w1's subset, false for w2 51; must correct. Identity failure does not refute actual Rrep relaxation; actual Rrep computed exact all positive.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
  - runs/phase16/pod_e_entropy/LEDGER.md
  - runs/phase16/pod_e_entropy/BLOCKER.md
  - runs/phase16/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase16/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase16/pod_e_entropy/members/c7-e-w3/outputs/01_replica_collision.json
  - runs/phase16/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase16_report.txt
- **Laws checked:**
  - K_x(y)=p_yW_xy/m; q_i conditional; C_i=Σq_i²; Z=∏C_i random; E Z=Σ_x p_x Σ_y K_x(y)∏C_i(prefix) prefix DP
  - candidate m^-2Σp_xp_y²W²=Σp_xΣ_y K_x(y)²=E_q[ΣK²]=E_q[∏q_i(Y_i)]; not equal E_q[∏C_i] generally
  - w3 n2: E Z=C1 E[c2], candidate=E[q1c2], diff=−Cov(c2,q1) sign varies; equality if covariance0 (n1,C deterministic/product symmetry)
- **Exact checks / receipts:**
  - MY receipt191: p2 EZ .617499500040 cand .612973524595 diff −.004525975445; p1⊗p2 .438262417582/.435050164065; p1/H/Hdef/uniform/p1²/p1³ cand−actual ~0; Rrep .2049999034/.2535581619/.0812512111 etc
  - w2 JSON identity_fails43; my sign count candidate−actual positive23 (n2_LP_0 +.0036105583, LP14 +.008141014) negative20 (p2−.0045259754, LP3−.0115890884); w2 summary identity_holds_count8
  - w4 identity_failures11/22 includes p2,p1xp2,p2²,p1²⊗p2,S62,S65,p*,S20,K⊥; w1 README actual>cand only its rows; w5 confirms p2 failure
- **Proof gaps:**
  - Identity false both signs; candidate not valid substitute; root/w1 sign overgeneralization must be fixed. Actual Rrep relaxation not refuted; uniform proof missing.
- **Prior-art note:**
  - Phase16 lead pilot; w1/w2/w3/w4/w5
- **Notes:**
  - Identity false; candidate over/underestimates depending sign; actual E Z sequential.

### P16-ACTUAL-REP-POSITIVE-JENSEN-HIERARCHY — Actual R_rep=−ln E_q[Z]−nΛln(1/s)≤R2≤Rphi≤H−L valid; positive at all tested points (w2 51, w4 22, w1 29, w5 PASS5/5); min H u1 +.0812512111 (c=.02708374); p1 .20499990, p2 .25355816, S62 .23303594, S65 .25151389, p* .22822529, uniform positive; no negative R_rep found

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Actual R_rep defined by E_q[Z], Z=∏C_i, via sequential DP; `R_rep=−ln E Z−nΛln(1/s)`. Jensen E[−lnZ]≥−ln E Z ⇒ R2≥Rrep; H(q_i)≥φ(C_i)⇒H−L≥Rphi≥R2≥Rrep valid hierarchy (R2=ΣE[−lnC_i]−target, Rphi=ΣEφ(C_i)−target). My receipt191 exact: p1 E Z=.709737283274,Rrep=.2049999034,R2=.2639630262,gap Jensen .0589631228; p2 E Z=.617499500040,Rrep=.2535581619,R2=.3114687461,gap .0579105842; p1² Rrep=.4099998068,R2=.5279260524; p1³ .6149997102/.7918890786; p1⊗p2 E Z .438262417582,Rrep .4585580653,R2 .5754317723; H u1 E Z=.587847182779,Rrep=.0812512111=R2 gap0; H .6 E Z=.533160637933,Rrep=.1666210574=R2 gap0; uniform n1/2/3 E Z=.3629939408/.1317646010/.0478297518,Rrep=.7035994108/1.4071988216/2.1107982324=R2 gaps0; H×H n6 E Z=.3455643103,Rrep=.1625024222=2H. w2 51 points any_R_rep_le_0=False min H .08125121; w4 22 rows all positive min H, no negative; w1 29 rows all positive; w5 PASS5/5; additional positive: S62 E Z .6121031635,Rrep .23303594,R2 .28790137; S65-orig E Z .5945196897,Rrep .25151389,R2 .31564481; p* E Z .6525513127,Rrep .22822529,R2 .34380106; n2 S20 E Z .6998449034,Rrep .20374654,R2 .26209752; BranchA .20850467; p1⁴ Rrep .81999961,R2 1.05585210 (max observed Jensen gap .23585249); p2² .50711632; p1⁵1.02499952;p1⁶1.22999942;p2³.76067449;p1²⊗p2.66355797;p1²⊗p2².91711613;H³.24375363;H⁴.32500484;H⊗p1.28625111;H⊗p2.33480937; uniform linear. All positive values are empirical tests only, no uniform proof; no R_rep≤0/certified-global counterexample.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.json
  - runs/phase16/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase16/pod_e_entropy/members/c7-e-w2/outputs/01_rrep_search.json
  - runs/phase16/pod_e_entropy/members/c7-e-w4/outputs/rrep_table.json
  - runs/phase16/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase16_report.txt
- **Laws checked:**
  - Jensen: E[−lnZ]≥−lnE Z; Rrep≤R2 valid
  - H(q_i)≥φ(C_i)≥−lnC_i; H−L=ΣEH−target≥Rphi≥R2≥Rrep valid
  - Rrep/R2 positive tested empirical; no uniform bound; no negative counterexample
  - H/Hdef/uniform C_i constant/deterministic so Jensen gap0; p1⁴ max gap .23585
- **Exact checks / receipts:**
  - MY receipt191 all pilot E Z/Rrep/R2/gap values; matches lead/w1/w2/w4/w5
  - w2 summary count51 any_R_rep_le_0=False min .0812512111; w4 rows22 neg[] any<=0False min H; w1 README all positive; w5 PASS5/5
  - Rrep min H .0812512111 c=.027083737; H×H .1625024222=2H; p2 .2535581619; p1 .2049999034
- **Proof gaps:**
  - Positive only at tested candidates; uniform Rrep≥cn unproved; no certified counterexample/negative; no entropy-gap proof.
- **Prior-art note:**
  - Phase16 w1/w2/w4/w5; Phase14 Rphi/R2
- **Notes:**
  - Actual Rrep valid weakest bound; positive tested min H.

### P16-TENSOR-SCALING-ADDITIVE — Tensor/product scaling valid: q_{p⊗r}=q_p⊗q_r, sequential C_i concatenate, Z_{p⊗r}=Z_pZ_r independent ⇒ E Z multiplicative, R_rep/R2/Rphi/Jensen gap additive; verified H×H .16250242=2H, H³ .24375363, p1⁴ .81999961, p2² .50711632, H⊗p1 .28625111

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** For tensor product p⊗r, q_{p⊗r}=q_p⊗q_r; sequential conditional C_i sequence concatenates; Z_{p⊗r}=Z_p Z_r with independent factors under q; hence E[Z_{p⊗r}]=E Z_p E Z_r multiplicative, and R_rep, R2, Rphi, target, gap, Jensen gap additive. Candidate full-row collision also multiplicative (so identity holds/fails productwise if factors). Verified w1/w5 to ≤2.6e−14: H×H n6 E Z=.3455643103,Rrep=.1625024222=2*.0812512111,R2 same,gap0; H³ .24375363; H⁴ .32500484; p1² Rrep .4099998068=2*.2049999034; p1⁴ .81999961; p1⁵1.02499952;p1⁶1.22999942; p2² .50711632=2*.25355816; p2³ .76067449; p1⊗p2 .4585580653; p1²⊗p2 .66355797; p1²⊗p2² .91711613; H⊗p1 .28625111; H⊗p2 .33480937; S20² .40749308; uniform n linear n*.70359941. Since per-block Rrep positive tested, all powers positive; no counterexample by powers; but uniform proof over all global minimizers still missing. Additivity proof valid algebraically independent of whether E Z identity candidate holds.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/members/c7-e-w1/outputs/rep_scaling.json
  - runs/phase16/pod_e_entropy/members/c7-e-w3/outputs/01_replica_collision.json
  - runs/phase16/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase16_report.txt
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
- **Laws checked:**
  - q product factorizes over blocks; sequential coordinates split; C_i within each block independent of other block; Z=∏C_i multiplicative; expectation product independent ⇒ EZ product; −ln EZ additive
  - R2/Rphi additive per Phase14; Jensen gap additive
  - H/H×H/p1/p2/U products scaling values verified
- **Exact checks / receipts:**
  - MY receipt191: H E Z .587847182779,Rrep .0812512111; H×H E Z (.587847)^2=.3455643103,Rrep .1625024222; p1² E Z .5037270113,Rrep .4099998068; uniform n E Z .3629939^n,Rrep n*.7035994108
  - w1 rep_scaling and w5 audit consistent; H³/H⁴/p1⁴/p1⁵/p1⁶/p2²/p2³/p1²⊗p2/p1²⊗p2²/H⊗p1/H⊗p2 values in root table; no negative products
- **Proof gaps:**
  - Additivity valid; uniform Rrep/R2/Rphi positivity unproved; no negative found.
- **Prior-art note:**
  - Phase16 w1/w3/w5
- **Notes:**
  - Tensor factor additive; positive powers no proof.

### P16-UNIFORM-PROOF-MISSING-CONDITIONAL — No uniform proof of R_rep≥c n (or R2/Rphi) for all window global minimizers; no certified-global counterexample; R_rep positivity tested empirical only; conditional R_rep≥cn⇒R2≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No uniform proof of R_rep≥c n>0 or R2/Rphi≥c n for all window global minimizers obtained. R_rep positivity only empirical negative coverage (w2 51,w4 22,w1 29,pilot) min H u1 .0812512111 (c=Rrep/n=.0270837370); no certified-global counterexample Rrep≤0 found. w3 analytic: identity failure covariance sign; equality special cases; tensor additivity; no uniform lower bound on E Z/R2/Rphi; Jensen gap can be large (p1⁴ .23585,p1²⊗p2 .17584,p1³ .17689), Rrep weaker than R2. If Rrep≥cn uniformly, Jensen R2≥Rrep ⇒R2≥cn; H−L≥R2 ⇒H−L≥cn; Δ≥c; Iq≤L_n≤nlnθ ⇒TRMI(β=c/lnθ)>0; conditional Θ<θ via phase7. H c=.02708374 ⇒ β=.022583; all unproved/conditional only. Negative Rrep would kill only this relaxation, not R2/Rphi/TRMI. No unconditional Theta; corridor unchanged; global p*,n2 s<1,n4 open; K1 lower .092765173 gap .000491897.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
  - runs/phase16/pod_e_entropy/members/c7-e-w3/outputs/01_replica_collision.json
  - runs/phase16/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase16_report.txt
- **Laws checked:**
  - Rrep=−lnEZ−target; Jensen Rrep≤R2; H−L≥R2 valid ⇒ if Rrep≥cn then H−L≥cn
  - β=c/lnθ=.027083737/1.19926189=.022583; conditional phase7 integration only
  - No uniform proof; no negative counterexample; positivity empirical; Rrep weaker than R2 may be harder
- **Exact checks / receipts:**
  - min Rrep .0812512111 H u1 c=.027083737; β .022583; R2 min same .0812512111; Rphi min .152490663; Jensen gaps positive p1 .058963,p2 .057911,p1⁴ .235852,p1²⊗p2 .175837,p2² .115821
  - w2 any_R_rep_le_0=False; w4 negative_Rrep[]; w1 all positive; w5 PASS5/5
  - no proof/counterexample; no unconditional Theta
- **Proof gaps:**
  - No uniform proof of Rrep/R2/Rphi≥cn; positivity only tested empirical; no certified-global negative counterexample; conditional only; no complete proof Θ.
- **Prior-art note:**
  - Phase16 w1/w2/w3/w4/w5; Phase14
- **Notes:**
  - Rrep weaker relaxation positive tested unproved.

### P16-ROOT-DOCS-AUDIT-SIGN-ERROR — Pod E root PHASE16/LEDGER/BLOCKER/POD_REPORT honest on identity false, actual Rrep positive tested, no uniform proof/no conditional only; BUT all repeat overgeneralization 'at all observed failures actual>candidate/candidate overestimates': w2 has 23 candidate>actual (underestimates) and20 actual>candidate; fix to w1-tested failures only/both signs

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE16_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON audited: correctly report identity false at p2 (.617499500040 vs .612973524595), w2 43/51 fail/holds8, w4 11/22; candidate=full-row collision E_q[ΣK²]=E_q[∏q_i(Y_i)] not E_q[∏C_i]; actual Rrep by sequential DP; Rrep≤R2≤Rphi≤H−L valid; actual Rrep positive all tested w2 51/w4 22/w1 29/w5 PASS5/5; min H u1 .08125121 (c=.02708374); no negative Rrep; uniform proof missing; no certified counterexample; conditional only; no unconditional Θ; corridor unchanged; roots honest overall. **Repeated factual overgeneralization:** root docs say 'At all observed failures actual>candidate (w1), so −ln(candidate)−target overestimates Rrep' (PHASE16_RESULTS §0 item1, §2, LEDGER I1, BLOCKER, POD_REPORT). This is true only for w1-tested failures (p2,p1⊗p2,S62,S65,p*,S20,p2²,p1²⊗p2); **w2 JSON has 43 failures with candidate−actual positive in23 and negative in20** (e.g. n2_LP_0 E_Z=.505914603835 < cand=.509525162167 diff+.003610558; n2_LP_14 +.008141014; versus p2 −.004525975, n2_LP_3 −.011589088). Where candidate>actual, −ln(candidate)−target **underestimates** actual Rrep. w3 n2 diff actual−cand=−Cov_{q1}(c2,q1) explains sign varies. Correct wording: identity false with either sign; candidate cannot substitute actual E Z; w1's own failures happened actual>candidate/overestimate but w2 LP/mixture failures include underestimate. Does not change main verdict (identity false; actual Rrep positive tested; no proof). Other doc notes: root table p2² R2 '—' though w4 R2=.62293749 (omission only); s=.6 S62/S65/p*/S20 are local KKT non-global, u1 face LP/mixtures global—positivity evidence only; no all-global proof. w1 README current says every failure actual>candidate (its rows only) and w2 contradicts global; correct too. No stale support-bound w1 issue this phase; w5 PASS5/5 confirmed.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
  - runs/phase16/pod_e_entropy/LEDGER.md
  - runs/phase16/pod_e_entropy/BLOCKER.md
  - runs/phase16/pod_e_entropy/POD_REPORT.md
  - runs/phase16/pod_e_entropy/members/c7-e-w2/outputs/01_rrep_search.json
  - runs/phase16/pod_e_entropy/members/c7-e-w1/README.md
- **Laws checked:**
  - root main verdicts correct: identity false, actual Rrep positive tested, Jensen hierarchy valid, uniform proof missing, conditional only
  - sign error: candidate−actual sign both; w2 23 pos20 neg; candidate-based R overestimates only when actual>candidate; underestimates when candidate>actual
  - w3 covariance formula; w1 rows subset
- **Exact checks / receipts:**
  - MY receipt191 actual/candidate values; w2 JSON identity_fails43, my count pos23/neg20, examples n2_LP_0 .5059146<.5095252 diff+.00361056; n2_LP_3 .5315328>.5199438 diff−.0115891; p2 diff−.00452598
  - root PHASE16 lines20/21/79/93 + LEDGER I1 line10 + BLOCKER lines20/21 + POD_REPORT lines25/26 say all observed actual>candidate/overestimates — overgeneralized
  - w1 README actual>cand every failure its rows; w2 count; w4 identity failures11/22; w5 PASS5/5
- **Proof gaps:**
  - Root/w1 sign overgeneralization must be corrected (both signs; candidate underestimates on 23 w2 failures). No uniform proof Rrep/R2/Rphi; no negative counterexample; no complete proof Θ.
- **Prior-art note:**
  - Pod E phase16 roots/w1/w2/w3/w5
- **Notes:**
  - Honest main verdicts; sign wording error only; actual Rrep positive tested.

### P16-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform proof R_rep/R2/Rphi≥cn or true entropy gap/weak TRMI; no certified-global neg counterexample; prior support-bound refuted, phase14 Rφ/R2 valid positive tested, phase11 CE refuted, phase12 Fourier/Gibbs, phase13 finite alpha, α(C7^4)=108 upper retracted; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase16; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), Rrep≥cn, R2≥c₂n, Rφ≥cn, uniform Λ lower bound all unproved; no certified-global counterexample to true gap; no negative Rrep found. Prior: phase15 support-size lower bound H(Y|X)≥E[L(a)] REFUTED at global H×H n6 (EL2.1969648>HYX1.4881434; Sgap diagnostic only); phase14 chain/φ valid H−L≥Rφ≥R2 positive tested min Rφ .15249066,R2 .08125121 H u1 unproved uniform; phase11 CE binary target refuted (true gap open); phase12 Fourier-width refuted/Gibbs dual upper direction; phase13 direct finite m4 alpha closures; α(C7^4)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional bounds only (1/16→3.3141480544,1/32→3.3161364819,.09→3.3121615592,β0→3.3127793430,.005→3.3174837906); K1 n2 exact lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper; no finite-only promotion.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
  - runs/phase16/pod_e_entropy/LEDGER.md
  - runs/phase16/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - Rrep≤R2≤Rphi≤H−L valid lower bounds; uniform proof missing; no unconditional Θ
  - prior refutations/finite alpha status unchanged; alpha(C7^4)=108 retracted never upper
  - corridor unchanged
- **Exact checks / receipts:**
  - root honest no negative Rrep/no uniform proof/no unconditional Θ; w5 PASS5/5; K1 constants unchanged; alpha108 authority 108..112 Lean114
  - my receipts191; prior phase15 receipt173 H×H support refutation
- **Proof gaps:**
  - Uniform proof of Rrep/R2/Rphi/true entropy gap/weak TRMI missing; no certified-global counterexample; no complete proof Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–15; Phase16
- **Notes:**
  - No solution; Rrep weaker relaxation positive tested only.

### P16-R1 — Actual sequential R_rep=-ln E_q[Z]-target with Z=prod C_i; Jensen R_rep<=R2<=Rphi<=H-L; positive all tested; min H .08125121; uniform proof open.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EMPIRICAL / UNIFORM OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Actual sequential R_rep=-ln E_q[Z]-target with Z=prod C_i; Jensen R_rep<=R2<=Rphi<=H-L; positive all tested; min H .08125121; uniform proof open.

### P16-R2 — Identity E_q[Z]=m^-2 Σ p_x p_y² W_xy² (=Σ_x p_x Σ_y K_x(y)² full-row collision); actual E Z vs candidate.

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED IDENTITY (P2 COUNTEREXAMPLE)  |  **Auditor:** c7-v-w3
- **Claim:** Identity E_q[Z]=m^-2 Σ p_x p_y² W_xy² (=Σ_x p_x Σ_y K_x(y)² full-row collision); actual E Z vs candidate.

### P16-R3 — Tensor/product scaling: q_{p⊗r}=q_p⊗q_r; Z multiplicative independent; E Z multiplicative; R_rep,R2,Rphi,Jensen gap additive.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID TENSOR IDENTITY  |  **Auditor:** c7-v-w3
- **Claim:** Tensor/product scaling: q_{p⊗r}=q_p⊗q_r; Z multiplicative independent; E Z multiplicative; R_rep,R2,Rphi,Jensen gap additive.

### P16-R4 — R_phi/R2 optimization/search: H remains lowest observed; random vertices/mixtures/hyperplanes/products no lower/counterexample; local perturbations increase; no global proof.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EMPIRICAL/NO COUNTEREXAMPLE; GLOBAL PROOF OPEN  |  **Auditor:** c7-v-w3
- **Claim:** R_phi/R2 optimization/search: H remains lowest observed; random vertices/mixtures/hyperplanes/products no lower/counterexample; local perturbations increase; no global proof.

### P16-R5 — Pod L audit; any complete Theta(C7) proof after Phase16.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** ABSENT / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod L audit; any complete Theta(C7) proof after Phase16.

### E16-01 — R_rep definition/Jensen verified independently: Z=∏_i C_i random over (x,Y_<i) under q, C_i=Σq_i² sequential conditional collisions; R_rep:=−ln E_q[Z]−nΛln(1/s). Jensen E[−lnZ]≥−lnEZ gives R_rep≤R2=ΣE[−lnC_i]−target; hierarchy R_rep≤R2≤Rphi≤H−L. If uniform R_rep≥c n>0 then R2≥c n and H−L≥c n, TRMI(c/lnθ)>0 conditional Θ<θ via phase7; no unconditional claim. My independent sequential enumeration at p1,p2,H u1,H s=.6,uniform n1-3: E Z actual and candidate; Rrep p1 .2049999034,R2 .2639630262; p2 Rrep .2535581619,R2 .3114687461; H u1 Rrep=R2 .0812512111; H s=.6 .1666210574; uniform n1/2/3 Rrep .7035994108/1.4071988216/2.1107982324; Rrep≤R2 all; all positive. Valid identity/Jensen/ordering; uniform proof open.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID DEFINITIONS/JENSEN/ORDERING + INDEPENDENT PILOT VALUES; UNIFORM RREP>=CN UNPROVED; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** R_rep definition/Jensen verified independently: Z=∏_i C_i random over (x,Y_<i) under q, C_i=Σq_i² sequential conditional collisions; R_rep:=−ln E_q[Z]−nΛln(1/s). Jensen E[−lnZ]≥−lnEZ gives R_rep≤R2=ΣE[−lnC_i]−target; hierarchy R_rep≤R2≤Rphi≤H−L. If uniform R_rep≥c n>0 then R2≥c n and H−L≥c n, TRMI(c/lnθ)>0 conditional Θ<θ via phase7; no unconditional claim. My independent sequential enumeration at p1,p2,H u1,H s=.6,uniform n1-3: E Z actual and candidate; Rrep p1 .2049999034,R2 .2639630262; p2 Rrep .2535581619,R2 .3114687461; H u1 Rrep=R2 .0812512111; H s=.6 .1666210574; uniform n1/2/3 Rrep .7035994108/1.4071988216/2.1107982324; Rrep≤R2 all; all positive. Valid identity/Jensen/ordering; uniform proof open.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md §0-§2
  - runs/phase16/pod_e_entropy/PHASE16_BRIEF.md
  - runs/phase16/pod_v_verify/c7-v-w4/outputs/audit_rrep.out
- **Laws checked:**
  - sequential conditional rows q_i; Z=prod C_i; E Z actual via full path enumeration
  - Jensen E[-lnZ]>=-ln EZ => R_rep<=R2; H(q_i)>=-lnC_i=>R2 lower bound; phi>= -lnC=>Rphi>=R2
  - conditional only if uniform c>0
- **Exact checks / receipts:**
  - audit_rrep.out independently computes actual EZ by enumerating x,y paths and C_i(prefix); matches pilot to1e-15. Rrep min .0812512111 H; all Rrep<=R2; no negative. Valid.
- **Proof gaps:**
  - No uniform proof Rrep>=cn>0; positivity only tests; conditional Theta only.
- **Prior-art note:**
  - Phase14 R2/Rphi; phase16 Pod E Jensen collapse.

### E16-02 — Proposed closed-form identity E_q[Z]=m^{-2}Σ_{x,y}p_x p_y² W_xy² is FALSE in general. Z=∏_i C_i (product of sequential conditional collisions); candidate =Σ_x p_x Σ_y K_x(y)² =E_q[Σ_y K_x(y)²] =E_q[∏_i q_i(Y_i)] expected FULL-ROW collision, not product of sums of squares. At p2 n2 actual E Z=.6174995000400595 vs candidate .6129735245949444, diff=.004525975445115 (actual>candidate). Holds in special cases n=1,p1 powers,H u1/Hdef (C2=C3=1,C1 const),uniform stationary (C_i=.362994 constant),H×H; w2 fails43/51, w4 fails11/22; all observed failures actual>candidate, so −ln(candidate)−target overestimates Rrep and is not valid substitute/lower bound. w3 covariance expression E Z=C1 E[c2(X1)] vs full-row E[q1(X1)c2(X1)] difference −Cov_{q1}(c2,q1). Actual E Z must be sequential enumeration/DP. My independent check reproduces p2 failure .004525975445; candidate formula valid only special cases. Root correct/final retracted identity.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED PROPOSED IDENTITY E Z=M^-2ΣP_XP_Y²W² IN GENERAL (P2 DIFF .004526); CANDIDATE=FULL-ROW COLLISION; ACTUAL>CANDIDATE ALL FAILURES; USE SEQUENTIAL ACTUAL FOR RREP  |  **Auditor:** c7-v-w4
- **Claim:** Proposed closed-form identity E_q[Z]=m^{-2}Σ_{x,y}p_x p_y² W_xy² is FALSE in general. Z=∏_i C_i (product of sequential conditional collisions); candidate =Σ_x p_x Σ_y K_x(y)² =E_q[Σ_y K_x(y)²] =E_q[∏_i q_i(Y_i)] expected FULL-ROW collision, not product of sums of squares. At p2 n2 actual E Z=.6174995000400595 vs candidate .6129735245949444, diff=.004525975445115 (actual>candidate). Holds in special cases n=1,p1 powers,H u1/Hdef (C2=C3=1,C1 const),uniform stationary (C_i=.362994 constant),H×H; w2 fails43/51, w4 fails11/22; all observed failures actual>candidate, so −ln(candidate)−target overestimates Rrep and is not valid substitute/lower bound. w3 covariance expression E Z=C1 E[c2(X1)] vs full-row E[q1(X1)c2(X1)] difference −Cov_{q1}(c2,q1). Actual E Z must be sequential enumeration/DP. My independent check reproduces p2 failure .004525975445; candidate formula valid only special cases. Root correct/final retracted identity.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md §0,§2
  - runs/phase16/pod_v_verify/c7-v-w4/outputs/audit_rrep.out
  - runs/phase16/pod_e_entropy/members/c7-e-w1/README.md
- **Laws checked:**
  - candidate =m^{-2}Σp_xp_y²W²=Σ_xp_xΣ_yK_x(y)²=E_q[full-row collision]
  - actual Z=∏Σq_i² ≠ Σ_y∏q_i(y_i)² generally; p2 counterexample; covariance formula
  - special equality n=1/product q/constant C_i/H
- **Exact checks / receipts:**
  - audit_rrep.out p2 actual .6174995000400595 vs candidate .6129735245949444 diff .004525975445115; p1/H/uniform diff≤6e-15 identity holds; matches root/w1/w5. Valid refutation of identity; actual Rrep values remain positive.
- **Proof gaps:**
  - Identity false; no closed-form found; Rrep uniform proof open; no counterexample to Rrep positivity.
- **Prior-art note:**
  - Phase16 lead pilot; w1/w2/w3/w4/w5.

### E16-03 — Actual Rrep positive all tested (w2 51, w4 22, w1 29+pilot/w5): no Rrep≤0 found; minimum Rrep=.0812512111 at H n3 u1 (E Z=.5878471828,R2=.08125121,Jensen gap0,c=Rrep/n=.02708374); next H×H .16250242, Hdef s=.6 .16662106, n2 S20 s=.6 .20374654, p1 .20499990, p2 .25355816, S62 .23303594, S65 .25151389, p* .22822529, uniform n1/2/3 .70359941/1.40719882/2.11079823. Min per n: n1 p1 .20499990; n2 S20 .20374654; n3 H .08125121. Tensor/product scaling exact: q_{p⊗r}=q_p⊗q_r; Z_{p⊗r}=Z_pZ_r independent ⇒ E Z multiplicative, Rrep/R2/Rphi/Jensen gap additive; H×H .16250242=2H,H³ .24375363,H⁴ .32500484,p1⁴ .81999961,p2² .50711632,p1²⊗p2 .66355797 etc. Jensen gap zero constant Z (H/uniform), max .23585 p1⁴. All positive tests finite; uniform proof Rrep≥cn OPEN; no counterexample; if negative would kill only Jensen relaxation not TRMI. Root honest.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID FINITE POSITIVE TESTS + EXACT PRODUCT SCALING; MIN RREP .08125121 AT H; UNPROVED UNIFORM; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Actual Rrep positive all tested (w2 51, w4 22, w1 29+pilot/w5): no Rrep≤0 found; minimum Rrep=.0812512111 at H n3 u1 (E Z=.5878471828,R2=.08125121,Jensen gap0,c=Rrep/n=.02708374); next H×H .16250242, Hdef s=.6 .16662106, n2 S20 s=.6 .20374654, p1 .20499990, p2 .25355816, S62 .23303594, S65 .25151389, p* .22822529, uniform n1/2/3 .70359941/1.40719882/2.11079823. Min per n: n1 p1 .20499990; n2 S20 .20374654; n3 H .08125121. Tensor/product scaling exact: q_{p⊗r}=q_p⊗q_r; Z_{p⊗r}=Z_pZ_r independent ⇒ E Z multiplicative, Rrep/R2/Rphi/Jensen gap additive; H×H .16250242=2H,H³ .24375363,H⁴ .32500484,p1⁴ .81999961,p2² .50711632,p1²⊗p2 .66355797 etc. Jensen gap zero constant Z (H/uniform), max .23585 p1⁴. All positive tests finite; uniform proof Rrep≥cn OPEN; no counterexample; if negative would kill only Jensen relaxation not TRMI. Root honest.
- **Evidence files:**
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md §0,§1,§3
  - runs/phase16/pod_e_entropy/members/c7-e-w1/outputs/rep_scaling.json
  - runs/phase16/pod_e_entropy/members/c7-e-w4/outputs/rrep_table.json
- **Laws checked:**
  - Rrep=-ln E Z-target; actual>candidate means candidate estimate overestimates Rrep; use actual values
  - product q factorizes, Z multiplicative independent => additivity
  - all tested positive min H; no uniform proof
- **Exact checks / receipts:**
  - Read root/w1 rep_scaling/w4 rrep table; audit_rrep.out reproduces p1/p2/H/Hs.6/uniform Rrep values and Jensen gaps; no negative. H×H additivity .30498132 Rphi/.16250242 R2; Rrep HxH .16250242. Valid finite positive; no proof.
- **Proof gaps:**
  - No uniform Rrep>=cn>0; finite tests; Jensen gap can be large; conditional Theta only.
- **Prior-art note:**
  - Phase14 R2; phase16 Pod E w1/w2/w4/w5.

### S16-01 — Pod S Rphi/R2 u1-face optimization finite negative: H n3 u1 remains sampled minimum Rphi .15249066295 / R2 .08125121109 among all tested. w1 25 random LP vertices P3 Rphi range .77717-.88824, R2 .60421-.72606; mixtures min Rphi .316116 (R2 .171093); SLSQP from H_eps (H plus small positive uniform directions) converges back to H Rphi .15249066296,R2 .08125121109; w3 12 random vertices Rphi .811632-.914588,R2 .629399-.751601; 60 mixtures min Rphi .88695961,R2 .70334848; H→12 random vertices lines all above H initial slopes dRphi/dt≥8.88687,dR2/dt≥1.99741; coset translates equal H at endpoints positive barrier; n2 random vertices best Rphi .479511,R2 .367963 >H (per-coordinate c .2398>H .05083); w2 120 P2 samples best Rphi .47951; 80 P3 random vertices min Rphi .79845; 134 P3 mixtures min .43222; all 8 hyperplane directions equal H; mixtures of 8 hyperplanes min1.17779; products additive H×H .304981/.162502 best product; sparse6 evaluator validated HxH to1e-13; n6 nonproduct mixtures NOT evaluated. No Rphi≤0 or point below H found; H local min along sampled directions; no global proof; H is boundary vertex, not exhaustive.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE OPTIMIZATION EVIDENCE: H SAMPLED MIN RPHI .152491/R2 .081251, NO RPHI≤0 OR LOWER POINT; LOCAL MIN ALONG SAMPLED DIRECTIONS; NOT GLOBAL PROOF; N6 NONPRODUCT MIXTURES UNTESTED  |  **Auditor:** c7-v-w4
- **Claim:** Pod S Rphi/R2 u1-face optimization finite negative: H n3 u1 remains sampled minimum Rphi .15249066295 / R2 .08125121109 among all tested. w1 25 random LP vertices P3 Rphi range .77717-.88824, R2 .60421-.72606; mixtures min Rphi .316116 (R2 .171093); SLSQP from H_eps (H plus small positive uniform directions) converges back to H Rphi .15249066296,R2 .08125121109; w3 12 random vertices Rphi .811632-.914588,R2 .629399-.751601; 60 mixtures min Rphi .88695961,R2 .70334848; H→12 random vertices lines all above H initial slopes dRphi/dt≥8.88687,dR2/dt≥1.99741; coset translates equal H at endpoints positive barrier; n2 random vertices best Rphi .479511,R2 .367963 >H (per-coordinate c .2398>H .05083); w2 120 P2 samples best Rphi .47951; 80 P3 random vertices min Rphi .79845; 134 P3 mixtures min .43222; all 8 hyperplane directions equal H; mixtures of 8 hyperplanes min1.17779; products additive H×H .304981/.162502 best product; sparse6 evaluator validated HxH to1e-13; n6 nonproduct mixtures NOT evaluated. No Rphi≤0 or point below H found; H local min along sampled directions; no global proof; H is boundary vertex, not exhaustive.
- **Evidence files:**
  - runs/phase16/pod_s_spectral/w1_n3_optim/outputs/01_face_points.json
  - runs/phase16/pod_s_spectral/w1_n3_optim/outputs/02_slsqp.json
  - runs/phase16/pod_s_spectral/w2_n6_optim/outputs/05_summary.json
  - runs/phase16/pod_s_spectral/w3_mixtures_global/README.md
- **Laws checked:**
  - Rphi=ΣEφ(C_i)-target; R2=ΣE[-lnC_i]-target; finite LP/SLSQP/lines only
  - H boundary vertex; nonsmooth φ near1; no full global optimization
- **Exact checks / receipts:**
  - Read w1/w2/w3 outputs/README; w5 independent audit matches H,p1,p2,uniform,HxH and local perturbations. Values consistent; no negative; n6 nonproduct gap explicitly. Valid finite evidence; no proof.
- **Proof gaps:**
  - No global proof over P_n; n6 nonproduct space unexplored; H boundary non-smooth; no Rphi≤0 counterexample.
- **Prior-art note:**
  - Phase14/15 Rphi; phase16 Pod S w1/w2/w3/w5.

### S16-02 — Derivative/Hessian audit: H n3 u1 is boundary vertex of P3 (support49; tangent cone z∈ker W^3,z_x≥0 outside H). C_i=1 at levels2,3; φ(C) not C² at C=1 (derivative diverges), so ordinary Hessian at H does not exist; finite-diff Hessian at H meaningless. w4 computed Hessian at interior mixture pδ=.99H+.01uniform (Rphi=.211105846>H,R2=.106893914>H): Rphi all218 eigenvalues negative (min−54638.9,max−3261.3), R2 217 negative one positive+98.61 (trivial block); reflects strong nonconvexity/singular boundary curvature near C_i→1, NOT counterexample and NOT Hessian at H; no convexity/second-order proof. Along feasible uniform ray Rphi,R2 increase from H (t=.001 Rphi.160325,R2.083812; t=.01 .211106/.106894; t=1 2.219799/2.110798), slopes at0 ~9.808/2.561; coset translates barrier. H sampled local min; global proof absent. w5 local perturbations increase Rphi/R2; no negative descent found; zero-mode invalid perturbation flagged. Valid interpretation/no overclaim.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID DERIVATIVE/HESSIAN INTERPRETATION: H BOUNDARY NONSMOOTH; INTERIOR-MIXTURE HESSIAN NONCONVEX NOT COUNTEREXAMPLE; NO CONVEXITY PROOF; NO PROOF RPHI>0  |  **Auditor:** c7-v-w4
- **Claim:** Derivative/Hessian audit: H n3 u1 is boundary vertex of P3 (support49; tangent cone z∈ker W^3,z_x≥0 outside H). C_i=1 at levels2,3; φ(C) not C² at C=1 (derivative diverges), so ordinary Hessian at H does not exist; finite-diff Hessian at H meaningless. w4 computed Hessian at interior mixture pδ=.99H+.01uniform (Rphi=.211105846>H,R2=.106893914>H): Rphi all218 eigenvalues negative (min−54638.9,max−3261.3), R2 217 negative one positive+98.61 (trivial block); reflects strong nonconvexity/singular boundary curvature near C_i→1, NOT counterexample and NOT Hessian at H; no convexity/second-order proof. Along feasible uniform ray Rphi,R2 increase from H (t=.001 Rphi.160325,R2.083812; t=.01 .211106/.106894; t=1 2.219799/2.110798), slopes at0 ~9.808/2.561; coset translates barrier. H sampled local min; global proof absent. w5 local perturbations increase Rphi/R2; no negative descent found; zero-mode invalid perturbation flagged. Valid interpretation/no overclaim.
- **Evidence files:**
  - runs/phase16/pod_s_spectral/w4_theory_deriv/README.md
  - runs/phase16/pod_s_spectral/w4_theory_deriv/outputs/02_tangent_hessian.json
  - runs/phase16/pod_s_spectral/w5_phase16_audit/README.md
- **Laws checked:**
  - φ not C2 at C=1; Hessian at H nonexistent; interior mixture Hessian negative not disproof of local min at H
  - feasible ray/perturbation slopes positive; sampled local only
- **Exact checks / receipts:**
  - Read w4 README/json; values Rphi at pδ .211105846, R2 .106893914 match t=.01 uniform mix; eigs negative. w5 audit consistent; no proof/counterexample claimed. Valid finite/numerical obstruction; no overclaim.
- **Proof gaps:**
  - Hessian at H undefined; no global lower bound; nonconvex; n6 nonproduct unverified.
- **Prior-art note:**
  - Phase16 Pod S w4/w5.

### S16-03 — Q_H² code updates: no new Q_H² code or theta-tightness claim in phase16 audited outputs; Pod S phase16 focuses Rphi/R2 optimization (n3/n6), no code search. Phase14/15 carried status unchanged: G=(1,1,2,3) alpha15 exact, product225 verified best, lift11025, no code≥226 found, alpha(G²)∈[225,299] open, theta' no improvement over299, no theta-tightness; alpha(C7^4)=108 never upper. No new Q_H² claim to audit; no Theta(C7) bound.

- **Pod/source:** S  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/NO UPDATE: Q_H² PRODUCT225/ALPHA OPEN UNCHANGED; NO NEW CODE CLAIM; NO THETA-TIGHTNESS/THETA  |  **Auditor:** c7-v-w4
- **Claim:** Q_H² code updates: no new Q_H² code or theta-tightness claim in phase16 audited outputs; Pod S phase16 focuses Rphi/R2 optimization (n3/n6), no code search. Phase14/15 carried status unchanged: G=(1,1,2,3) alpha15 exact, product225 verified best, lift11025, no code≥226 found, alpha(G²)∈[225,299] open, theta' no improvement over299, no theta-tightness; alpha(C7^4)=108 never upper. No new Q_H² claim to audit; no Theta(C7) bound.
- **Evidence files:**
  - runs/phase16/pod_s_spectral/w2_n6_optim/outputs/05_summary.json
  - runs/phase16/pod_s_spectral/w2_n6_optim/README.md
- **Laws checked:**
  - no phase16 Q_H² outputs; carried status only
  - alpha(C7^4) only interval108-112 never upper
- **Exact checks / receipts:**
  - Phase16 Pod S outputs are Rphi/R2 optimization/theory; no Q_H² code files; root absent cutoff. Carried phase14 verification remains.
- **Proof gaps:**
  - Exact alpha(G²), code≥226, theta-tightness; no Theta.
- **Prior-art note:**
  - Phase14 Pod S Q_H²; phase16 none.

### S16-04 — Root/docs audit: Pod E PHASE16_RESULTS.md/json present17:42:51 honest: identity false at p2, actual Rrep positive tested min .081251 H, no uniform proof/no counterexample, Jensen/order/product additivity; no overclaim. Pod S root PHASE16_RESULTS absent at cutoff17:43:54; worker w1-w5 outputs/READMEs present; w5 independent audit PASS H/p1/p2/uniform/HxH and local perturbations; w4 corrected interpretation boundary Hessian; w2/w3 explicitly finite/non-exhaustive/n6 nonproduct not evaluated; no Rphi≤0/no lower point. No Pod A/L phase16 dirs; only Pod E/S/V. No material overclaim; root Pod S pending; values consistent.

- **Pod/source:** S/E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: POD E ROOT HONEST; POD S ROOT ABSENT BUT WORKER DOCS HONEST FINITE/NO PROOF; NO MATERIAL OVERCLAIM; W5 PASS; NO Q_H²/THETA CLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Root/docs audit: Pod E PHASE16_RESULTS.md/json present17:42:51 honest: identity false at p2, actual Rrep positive tested min .081251 H, no uniform proof/no counterexample, Jensen/order/product additivity; no overclaim. Pod S root PHASE16_RESULTS absent at cutoff17:43:54; worker w1-w5 outputs/READMEs present; w5 independent audit PASS H/p1/p2/uniform/HxH and local perturbations; w4 corrected interpretation boundary Hessian; w2/w3 explicitly finite/non-exhaustive/n6 nonproduct not evaluated; no Rphi≤0/no lower point. No Pod A/L phase16 dirs; only Pod E/S/V. No material overclaim; root Pod S pending; values consistent.
- **Evidence files:**
  - runs/phase16/pod_s_spectral/w5_phase16_audit/README.md
  - runs/phase16/pod_e_entropy/PHASE16_RESULTS.md
- **Laws checked:**
  - root vs workers; exact/numeric finite labels; Pod S root absent cutoff
- **Exact checks / receipts:**
  - Read Pod E root, w5 Pod S audit, w1-w4; my independent R_rep/sequential receipts match; no overclaim; Pod S root absent; no Pod A/L.
- **Proof gaps:**
  - Rrep/Rphi uniform proof absent; n6 nonproduct unverified; no Theta.
- **Prior-art note:**
  - Phase16 Pod E/S.

### ALL16-01 — FINAL ANSWER phase16: NO complete proof of Theta(C7) exists in audited phase16 material; no Q_H² updates. R_rep Jensen collapse valid: Z=∏C_i, Rrep=-lnEZ-target, Rrep≤R2≤Rphi≤H-L; if uniform Rrep≥cn>0 then conditional TRMI/Theta<theta; no uniform proof/no counterexample. Proposed identity EZ=m^-2Σp_xp_y²W² REFUTED at p2: actual .617499500040 vs candidate .612973524595 diff .004525975445; candidate full-row collision not sequential product; fails43/51 w2,11/22 w4; actual>candidate all failures, so candidate overestimates Rrep. Actual Rrep positive all tested; min .0812512111 H u1 c=.02708374; next HxH .16250242,Hdef .16662106,S20 .20374654,p1 .20499990,p2 .25355816; uniform .703599/.1.407199/2.110798; product additivity exact H^m=m*.08125121; no negative/no uniform proof. Pod S Rphi/R2 optimization: H remains sampled min Rphi .15249066/R2 .08125121 among P3 vertices/mixtures/SLSQP/local lines; slopes positive; H boundary non-smooth, interior-mixture Hessian negative huge not counterexample/no convexity proof; n6 nonproduct mixtures untested; no Rphi≤0/no lower point. No Pod A/L; only E/S/V; Pod E root present honest; Pod S root absent cutoff; w5 audit pass. alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); R_REP IDENTITY REFUTED AT P2; ACTUAL RREP POSITIVE TESTS UNPROVED; H SAMPLED RPHI MIN; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase16: NO complete proof of Theta(C7) exists in audited phase16 material; no Q_H² updates. R_rep Jensen collapse valid: Z=∏C_i, Rrep=-lnEZ-target, Rrep≤R2≤Rphi≤H-L; if uniform Rrep≥cn>0 then conditional TRMI/Theta<theta; no uniform proof/no counterexample. Proposed identity EZ=m^-2Σp_xp_y²W² REFUTED at p2: actual .617499500040 vs candidate .612973524595 diff .004525975445; candidate full-row collision not sequential product; fails43/51 w2,11/22 w4; actual>candidate all failures, so candidate overestimates Rrep. Actual Rrep positive all tested; min .0812512111 H u1 c=.02708374; next HxH .16250242,Hdef .16662106,S20 .20374654,p1 .20499990,p2 .25355816; uniform .703599/.1.407199/2.110798; product additivity exact H^m=m*.08125121; no negative/no uniform proof. Pod S Rphi/R2 optimization: H remains sampled min Rphi .15249066/R2 .08125121 among P3 vertices/mixtures/SLSQP/local lines; slopes positive; H boundary non-smooth, interior-mixture Hessian negative huge not counterexample/no convexity proof; n6 nonproduct mixtures untested; no Rphi≤0/no lower point. No Pod A/L; only E/S/V; Pod E root present honest; Pod S root absent cutoff; w5 audit pass. alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase16/pod_v_verify/c7-v-w4/submission.md
  - runs/phase16/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - Rrep Jensen/order/conditional only; identity refuted; actual Rrep positive tests/unproved
  - Pod S H sampled min finite; Hessian interpretation; no Q_H² update; no108 upper; no Theta
- **Exact checks / receipts:**
  - Independent audit_rrep.out: actual EZ p2 .617499500040 vs candidate .612973524595; Rrep p1 .2049999034,p2 .2535581619,H .0812512111,Hs.6 .1666210574,uniform n1/2/3 .7035994108/1.4071988216/2.1107982324; all Rrep≤R2; min .0812512111. Read roots/worker audits; no complete proof; no Theta bound.
- **Proof gaps:**
  - Uniform Rrep/R2/Rphi positivity; identity no closed form; global Rphi minimization; n6 nonproduct; Q_H² alpha/code; theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase14/15; phase16 Pod E/Pod S.

### P16-RREP-IDENTITY — Proposed identity E_q[Z]=m^{-2}Σ_x p_x p_y²W_xy² for Z=∏_i C_i sequential conditional collisions.

- **Pod/source:** Pod E root/w1-w5, Pod V w1/w2/w4 + my independent n1/n2 enumeration  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED PROPOSED IDENTITY; CANDIDATE OVERESTIMATES RREP AT P2 ETC BUT UNDERESTIMATES AT KPERP; CANNOT SUBSTITUTE; W4 KPERP REFUTES ROOT ALL-FAILURES SIGN CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** Proposed identity E_q[Z]=m^{-2}Σ_x p_x p_y²W_xy² for Z=∏_i C_i sequential conditional collisions.
- **Laws checked:**
  - formula
  - counterexample
  - failures
- **Exact checks / receipts:**
  - actual identity failure p2 EZ.617499500040 vs cand.612973524595; independent n1/n2 confirmed
  - candidate=E_q full-row collision not E∏C_i; equality special cases; Kperp opposite sign actual<candidate
  - root sign generalization all actual>candidate contradicted by w4 Kperp
- **Proof gaps:**
  - actual EZ exact via sequential enumeration only; closed form candidate invalid; no uniform bound
- **Prior-art note:**
  - sequential conditional entropy/chain rule standard; full-row collision vs product collision
- **Notes:**
  - actual identity failure p2 EZ.617499500040 vs cand.612973524595; independent n1/n2 confirmed
  - candidate=E_q full-row collision not E∏C_i; equality special cases; Kperp opposite sign actual<candidate
  - root sign generalization all actual>candidate contradicted by w4 Kperp

### P16-RREP-POSITIVITY — Actual Jensen collapse Rrep=−ln E_q[Z]−target positivity/counterexample/uniform proof.

- **Pod/source:** Pod E w1-w5 lead + Pod V w1/w2/w4 + my check  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC POSITIVITY/OPEN: ACTUAL RREP>0 ALL TESTED; NO COUNTEREXAMPLE; NO UNIFORM PROOF/TRMI  |  **Auditor:** c7-v-w5
- **Claim:** Actual Jensen collapse Rrep=−ln E_q[Z]−target positivity/counterexample/uniform proof.
- **Laws checked:**
  - values
  - structure
  - scope
- **Exact checks / receipts:**
  - actual Rrep positive all tested min+.0812512111 H n3 u1; no<=0 found (w2 51,w4 22,w1 29,w5)
  - Jensen Rrep<=R2<=Rphi<=H-L verified; gap zero H/uniform/HxH; max gap p1⁴.23585
  - tensor additivity exact; no uniform proof; negativity kills only Rrep relaxation
- **Proof gaps:**
  - uniform Rrep≥c n unproved; Jensen gap can be large; stronger than R2; Rrep positivity not proof
- **Prior-art note:**
  - Phase16 Pod E/V; Jensen inequality standard
- **Notes:**
  - actual Rrep positive all tested min+.0812512111 H n3 u1; no<=0 found (w2 51,w4 22,w1 29,w5)
  - Jensen Rrep<=R2<=Rphi<=H-L verified; gap zero H/uniform/HxH; max gap p1⁴.23585
  - tensor additivity exact; no uniform proof; negativity kills only Rrep relaxation

### P16-RPHI-OPTIMIZATION — Phase16 R_phi optimization claims/minima over P3,P2,P6, hyperplanes, mixtures, Hessian/local-min certificate.

- **Pod/source:** Pod S w1/w2/w3/w4/w5 + Pod V audits  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/PARTIAL: H BEST FOUND RPHI+.15249066,R2+.08125121; NO NEGATIVE/LOWER CANDIDATE; GLOBAL MIN/HESSIAN NOT CERTIFIED; LOCAL EVIDENCE ONLY  |  **Auditor:** c7-v-w5
- **Claim:** Phase16 R_phi optimization claims/minima over P3,P2,P6, hyperplanes, mixtures, Hessian/local-min certificate.
- **Laws checked:**
  - results
  - certificate_status
- **Exact checks / receipts:**
  - SLSQP near H returns H; random P3 vertices .777-.888, mixtures .316+, n2 .4795, n6 product HxH; no lower than H/no negative
  - all8 hyperplane dirs equal H; coset lines min H; gradients nonzero at boundary; raw Hessian negative not certificate
  - no global proof; no Rphi≤0 counterexample
- **Proof gaps:**
  - global Rphi/R2 minimum unproved; H boundary/kink; Hessian raw negative eigenvalues not valid local-min or instability proof; n6 nonproduct unevaluated
- **Prior-art note:**
  - Pod S phase16 optimization; φ piecewise-smooth; Jensen/entropy
- **Notes:**
  - SLSQP near H returns H; random P3 vertices .777-.888, mixtures .316+, n2 .4795, n6 product HxH; no lower than H/no negative
  - all8 hyperplane dirs equal H; coset lines min H; gradients nonzero at boundary; raw Hessian negative not certificate
  - no global proof; no Rphi≤0 counterexample

### P16-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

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

### P16-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; identity false both signs candidate vs actual; root all-failures sign claim contradicted by w4 Kperp
  - Hessian boundary raw negative not certificate; S65 discrepancy; root E present, root S absent poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; identity false both signs candidate vs actual; root all-failures sign claim contradicted by w4 Kperp
  - Hessian boundary raw negative not certificate; S65 discrepancy; root E present, root S absent poll
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_n3_optim/README.md`, `pod_s_spectral/w1_n3_optim/outputs/summary.json`, `pod_s_spectral/w1_n3_optim/submission.md`, `pod_s_spectral/w2_n6_optim/README.md`, `pod_s_spectral/w2_n6_optim/outputs/05_summary.json`, `pod_s_spectral/w2_n6_optim/submission.md`, `pod_s_spectral/w3_mixtures_global/README.md`, `pod_s_spectral/w3_mixtures_global/submission.md`, `pod_s_spectral/w4_theory_deriv/README.md`, `pod_s_spectral/w4_theory_deriv/submission.md`, `pod_s_spectral/w5_phase16_audit/README.md`, `pod_s_spectral/w5_phase16_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE16_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase15.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase15.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase16_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase16_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase16_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


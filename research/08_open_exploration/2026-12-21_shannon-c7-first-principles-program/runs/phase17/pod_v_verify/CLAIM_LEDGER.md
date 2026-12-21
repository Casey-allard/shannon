# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T22:52:23+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **32**. Canonical verdict classes: `CONDITIONAL`=3, `OPEN`=1, `OTHER`=1, `OVERCLAIM`=2, `PRIOR_ART`=3, `PROVED_FRAGMENT`=4, `REFUTED`=1, `VALID_FRAGMENT`=17.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P17-CAL-01 — Phase-17 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase17 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase17/pod_v_verify/lead/outputs/pod_v_harness_p17.json
  - runs/phase17/pod_v_verify/lead/outputs/check_pod_l_constants_p17.json
  - runs/phase17/pod_v_verify/lead/outputs/check_msquad47_p17.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P17-STATE — Phase-17 starting state: no complete proof; E[Z] identity REFUTED generally (p2 actual .6174995 vs candidate .6129735; full-row collision not product C_i; signs both ways; root/w1 overgeneralization corrected); actual sequential R_rep positive all tested min+.0812512111 H u1 but UNPROVED uniformly; no R_rep<=0 counterexample; Jensen hierarchy R_rep<=R2<=Rphi<=H-L valid; R_phi/R2 optimization H sampled min .152490662954/.081251211089; no Rphi<=0/below-H counterexample; H local evidence only no global proof; raw interior tangent Hessian negative not certificate/Hessian at H; no theta-tightness/Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-16 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-17 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-16 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. R_rep/E[Z]: C_i=Σq_i² sequential conditional collisions; Z=ΠC_i; R_rep=−ln E_q[Z]−nΛln(1/s); Jensen R_rep<=R2=ΣE[−lnC_i]−target<=R_phi<=H−L valid. Proposed identity E_q[Z]=m^{-2}Σp_xp_y²W² FALSE generally: candidate=E_q[Σ_yK_x(y)²]=E_q[Πq_i(Y_i)] expected full-row collision, not product C_i. p2 actual EZ .617499500040 vs candidate .612973524595 actual>cand diff+.004525975445; p1⊗p2 actual .438262417582 vs cand .435050164065; w2 fails43/51 holds8,w4 fails11/22; sign varies: w2 23 candidate>actual (n2_LP_0 actual .505914604<cand .509525162 diff+.003610558),20 actual>candidate; Kperp n4 actual EZ .16281893<cand .17253853 actual−cand−.0097196; candidate-based −ln(cand)−target overestimates only actual>cand and underestimates when cand>actual; root/w1 wording all observed failures actual>candidate overgeneralized/false globally, corrected in ledger. w3 covariance explains both signs. Actual sequential Rrep/R2 positive all tested NO Rrep<=0 counterexample; min Rrep+.0812512111 at H n3 u1 (EZ.587847182779,R2.08125121,gap0,c=.02708374); H×H n6+.16250242=2H; Hdef .6+.16662106; S20 .6+.20374654; p1+.2049999034;p2+.2535581619(R2.3114687461,gap.0579105842);S62+.23303594;S65-orig+.25151389;p*+.22822529;p1²+.4099998068;p1³+.6149997102;p1⊗p2+.4585580653;p2²+.50711632/R2.62293749;p1⁴+.81999961/R2 1.05585210 Jensen gap max .23585249;p1⁵1.02499952;p1⁶1.22999942;H³.24375363;H⁴.32500484;S20².40749308;BranchA.20850467;uniform n1/2/3 Rrep=R2 .7035994108/1.4071988216/2.1107982324 gap0. w2 51 any<=0 False; w4 22 rows negative[]/any<=0 False; w1 29; w5 PASS5/5. Tensor scaling exact EZ multiplicative,Rrep/R2/Rphi/Jensen gap additive diffs<=2.6e−14. No uniform proof Rrep>=cn/R2/Rphi; positivity empirical only; no certified counterexample. Conditional Rrep>=cn⇒R2>=cn⇒H−L>=cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ (c.02708374,β≈.022583); negative Rrep kills only stronger Jensen relaxation. R_phi/R2 optimization Pod S: H n3 u1 sampled min Rphi .152490662954/R2 .081251211089 (target .4500370470057; EH.7440716823762,gap.2940346353705;w5 residual−1.7e−16). P3 face dim218:25 random LP vertices Rphi .77717-.88824 all>H; mixtures min.31612; SLSQP starts H→H; w3 12 random vertices .811632-.914588,60 mixtures min.88696; rays slopes dRphi>=8.88687,dR2>=1.99741; 8 hyperplane dirs equal H, mixtures >H1.23-1.68; w2 80 n3 vertices min.79845,134 mixtures min.43222; n2 120 samples best Rphi.47951126 (R2 .36796-.37949 ranges>H); products n6 H×H .3049813259/.1625024222 best product; n6 nonproduct mixtures NOT evaluated,nullspace not exhaustive. No Rphi<=0/below-H found; H local sampled evidence only NOT global proof. H boundary support49,tangent cone,levels2,3 C_i=1 deterministic,phi kink/non-C² at C=1, ordinary Hessian at H nonexistent. w4 raw tangent Hessian at interior mixture pδ=.99H+.01uniform (Rphi.211105846>H,R2.106893914>H): Rphi all218 eigen neg min−54638.9/max−3261.3,R2 217neg one+98.61; strong nonconvexity/singular boundary curvature NOT counterexample/NOT Hessian at H; gradients nonzero; feasible rays/local perturbations increase; no convexity/min proof. Carried: Phase15 support bound refuted global H×H; m4 Q_H² product225 best/no>=226/alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3 exact finite; m4 phase13 alpha valid (five exact,0112∈{14,15}); alpha(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard numeric E77_6,13,16,28,F567; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-17 focus: audit R_phi induction claims and n6 non-product optimization.
- **Evidence files:**
  - runs/phase16/pod_v_verify/PHASE16_VERIFICATION.md
  - PHASE16_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase16 open obligations carried; R_phi induction claims and n6 non-product optimization untested

### P17-RESULT-RJ — Phase 17 R_J valid Jensen intermediate bound ≤R2: positive at all tested points min+.0812512111 H n3 u1; NOT ordered vs R_rep; no uniform/induction proof (per-coordinate drifts negative at H/S62/S65 etc; prefix positive empirical only; grouped H late −.300024; no potential/KKT lemma); no R_J<=0 counterexample; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID NEW INTERMEDIATE JENSEN BOUND R_J≤R2≤H−L, POSITIVE ALL TESTED MIN+.0812512111 H U1; NO UNIFORM/INDUCTION PROOF; PER-COORDINATE DRIFTS NEGATIVE; PREFIX POSITIVE EMPIRICAL ONLY; NO R_J<=0 COUNTEREXAMPLE; CONDITIONAL ONLY; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-17 R_phi induction/R_J audit (w1,w2,w3,w4,w5; Pod E): new intermediate bound R_J:=Σ_i −ln(E C_i)−nΛln(1/s), C_i=Σq_i² sequential conditional collision. For each level, E[−lnC_i]≥−ln(E C_i) by Jensen (−ln convex), hence R_J≤R2=ΣE[−lnC_i]−target; chain R_J≤R2≤Rφ≤H−L valid; R_rep≤R2 also valid; R_J vs R_rep NOT ordered: p2 R_J .2346965315 < R_rep .25355816; p* R_J .25273391 > R_rep .22822529; H/p1/uniform equal. R_J positive ALL tested; NO R_J≤0 counterexample found. Min R_J=+.0812512111 at H n3 u1 (E C=[.587847,1,1], R_J/n=.027083737, target .450037047, E phi .60252771); next H×H .16250242=2H, Hdef s=.6+.16662106, S20 s=.6+.19338871, p1+.20499990; S62+.21074461;S65+.23244166;p2+.2346965315;p*+.25273391;p1²+.40999981;p1³+.61499971;p1⊗p2+.4396964349;S20²+.38677742;p1⁴+.81999961;p2²+.46939306;p1²⊗p2+.64469634;uniform n1/2/3+.70359941/+1.40719882/+2.11079823;BranchA+.20850467;H³+.24375363;H⁴+.32500484;p1⁵1.02499952;p1⁶1.22999942;p2³.70408959;H⊗p1.28625111;H⊗p2.31594774. w2 53 points any_R_J≤0 False and all_RJ≤R2 True, any R2/Rφ/Rrep≤0 False; w1 23 direct+9 products positive (32 rows); w4 22 rows positive; w5 PASS5/5. R_J additive on tensor products (H^⊗m=m*.08125121; diffs≤1e−12). NO induction/uniform proof: per-coordinate delta_i=−ln(E C_i)−target_i (target_i=E[a_i]ln1/s) negative at some levels: H u1 [+.381276,−.150012,−.150012] sum .081251; Hdef s=.6 [.47483,−.15410,−.15410]; S62 [.17993,+.03920,−.00838]; S65 [.18942,+.05580,−.01279]; p* [.11786,.08566,.04921] all pos; p2 [.18722,+.04748]; S20 [.14278,+.05061]. Individual/pointwise positivity fails (6 rows negative drifts; H extreme); equal-share margins negative late deterministic rows. w4: ALL prefix sums of delta positive on known rows (min prefix p2 .187221, H .081251, S62 .179926, S20 .142777), empirical only; grouping H levels2+3 drift−.300024 negative, so no grouped/termwise theorem. No potential/prefix/KKT lower-bound inequality proved; KKT residual ~1e−16 gives no lower bound E C_i; tensor additivity only products; nonlinear p2/S62/S65 exist; slicing induction invalid (marginals need not be global minimizers, last delta can be negative). No uniform Λ bound. No R_J/R2/Rφ/Rrep≤0 counterexample; no certified-global counterexample. Conditional only: uniform R_J≥c n>0 ⇒ R2≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7 (c=.02708374 gives β≈.022583); no unconditional Θ; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_v_verify/c7-v-w1/submission.json
  - runs/phase17/pod_v_verify/c7-v-w2/submission.json
  - runs/phase17/pod_v_verify/c7-v-w3/submission.json
  - runs/phase17/pod_v_verify/c7-v-w4/submission.json
  - runs/phase17/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w4/w5 R_J values match pilot; R_J≤R2 all rows; w2 53 points any_RJ<=0 False; min H+.0812512111 E C .587847,1,1 c.027083737; tensor additive≤1e−12; per-level delta negative H/S62/S65; prefix positive empirical only
- **Proof gaps:**
  - Uniform R_J>=c n>0 (and R2/Rphi/Rrep) UNPROVED; no induction/coordinate-chain/potential/KKT proof; per-coordinate and grouped drifts negative; prefix sums empirical only; no R_J<=0 counterexample; conditional TRMI/Theta only; no Theta(C7) bound

### P17-RESULT-RFULL — Phase 17 ADJUDICATION: R_full=−ln C_full−target (C_full=m^-2Σp_xp_y²W²=E_q[Σ_yK_x(y)²]) IS a VALID fourth intermediate lower bound on H−L via full-row Rényi-2 H(K_x)≥−lnC_x plus Jensen across x; NOT ordered vs R2/R_J/R_rep; root/w3/w4/w1 misclassification as unproved/empirical corrected; arbitrary-joint example sign error: it satisfies R2−R_full=+.056048 not fails; per-x sequential test irrelevant; positive all tested min+.08125121 H; no uniform proof/counterexample; no Theta(C7) bound

- **Pod/source:** V adjudication/w5 proof  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PROVED LOWER BOUND R_FULL≤H−L (FULL-ROW RÉNYI-2 + JENSEN ACROSS X), FOURTH INTERMEDIATE; ROOT/W3/W4/W1 MISCLASSIFICATION CORRECTED; ARBITRARY-JOINT R_FULL≤R2 EXAMPLE SIGN-FLIPPED ACTUALLY R2−RFULL+.056048>0; PER-X SEQUENTIAL TEST IRRELEVANT; NOT ORDERED VS R2/RJ/RREP; POSITIVE TESTED MIN+.08125121 H; NO UNIFORM PROOF/COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-17 R_full adjudication. Define full-row collision C_x:=Σ_y K_x(y)², C_full:=E_q[C_x]=Σ_x p_x C_x=m^{-2}Σ_{x,y} p_x p_y² W_xy² = E_q[Σ_yK_x(y)²]=E_q[∏_i q_i(Y_i)]; R_full:=−ln C_full−target. CLAIM: R_full IS A VALID LOWER BOUND ON H−L (and hence a fourth intermediate bound), contrary to Pod E root §2/LEDGER RF/BLOCKER and w3/w4/w1 assessments 'empirical only/not proved valid'. PROOF (w5; independently checked): for each x in support, K_x(y)=p_yW_xy/m is a probability distribution in y; by Rényi-2 entropy H(K_x)≥−ln Σ_y K_x(y)²=−ln C_x. Average: H(Y|X)=Σ_x p_x H(K_x)≥Σ_x p_x(−ln C_x). Since −ln is convex on (0,∞) and weights p_x sum1, Jensen: Σ_x p_x(−ln C_x)≥−ln(Σ_x p_x C_x)=−ln C_full. Hence H(Y|X)≥−ln C_full ⇒ H−L=H(Y|X)−target≥−ln C_full−target=R_full. This uses the full-row distribution K_x, not sequential level products/Z; no factorization of Z and no per-x comparison of Σ_i E[−lnC_i|X=x] with −ln C_x. The per-x sequential test (failing at p2 for11/21 x, e.g. x4 .9101<.9889) is IRRELEVANT to this proof; it only compares R_rep/R2-like sequential objects with full-row collision. R_full is NOT necessarily ordered vs R2/R_J/R_rep: proven hierarchy R_rep≤R2≤Rφ≤H−L and R_J≤R2≤H−L; R_full≤R2 is NOT a theorem/not needed. Both R_full and R2 can be valid lower bounds below H−L with either ordering. Root §2 'w3 explicit arbitrary-joint counterexample to R_full≤R2: q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 gives E lnZ−ln C_full=−.056048 (fails)' is SIGN-FLIPPED (w2 check): R2−R_full=E[−lnZ]+lnC_full=−(E lnZ−ln C_full)=+.056048>0 ⇒ R_full<R2, example SATISFIES R_full≤R2, not a counterexample; to refute R_full≤R2 need E lnZ−ln C_full>0. w3/w4/w1 repeating counterexample/fails and 'R_full unproved/not valid bound' are INCORRECT; w2 correctly caught sign error but its 'do not use as valid bound' is too conservative because w5's proof is valid and does not rely on R_full≤R2. Root/w3/w5 must amend: R_full valid fourth intermediate lower bound, not ordered vs R2/RJ/Rrep. R_full values positive tested: p1 .20499990; p2 .26091468 (>R_rep .25355816>R_J .23469653, all<R2 .31146875); p1⊗p2 .46591458;p2².52182935;H .08125121 (min);uniform n1/2/3 .70359941/1.40719882/2.11079823;S62 .24157123;S65 .25948500;p* .23834819;p1⁴.81999961;H×H .16250242;p1⁵1.02499952;p2³.78274403;S20 .21028498. w1 all32 aggregate R_full≤R2 within rounding but empirical; relation unproved/not needed. No R_full≤0 counterexample found; R_full positive all tested; NO uniform proof R_full≥c n>0 for all window global minimizers; positivity empirical only; no certified-global counterexample. R_full is another valid intermediate bound; uniform proof would give H−L≥c n ⇒ TRMI/conditional Θ<θ only; unproved. No Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase17/pod_v_verify/c7-v-w5/submission.json
  - runs/phase17/pod_v_verify/c7-v-w2/submission.json
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_v_verify/c7-v-w3/submission.json
- **Exact checks / receipts:**
  - Proof H(Y|X)=Σp_xH(K_x)≥Σp_x(−lnC_x)≥−ln(Σp_xC_x)=−lnC_full; R_full≤H−L valid; values w1/w5/root H min+.08125121,p2 .26091468,p* .23834819; arbitrary-joint R2−R_full+.056048>0 (w2 arithmetic), so not counterexample; per-x test compares sequential object irrelevant
- **Proof gaps:**
  - Uniform R_full≥c n>0 for all window global minimizers UNPROVED; positivity empirical only; no R_full≤0 counterexample; R_full not ordered vs R2/RJ/Rrep; conditional TRMI/Theta only; no Theta(C7) bound

### P17-RESULT-N6 — Phase 17 n=6 non-product R_phi/R2 optimization: H×H baseline Rphi .304981325908/R2 .162502422177 remains best known; explicit p_outer uniform H6=ker(1,2,3,1,2,3) support16807 gives Rphi2.460887309/R2 2.301911489; all tested mixtures/P6 perturbations above baseline, none Rphi<=0; generic nonproduct Rphi first variation +∞ barrier; R2 derivative levels0,3 open; samples not exhaustive no global proof; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE/NEGATIVE OPTIMIZATION EVIDENCE (H×H BASELINE RPHI .304981325908/R2 .162502422177 BEST KNOWN; EXPLICIT NONPRODUCT P_OUTER UNIFORM H6 SUPPORT16807 EVALUATED RPHI2.460887309/R2 2.301911489; ALL TESTED MIXTURES/PERTURBATIONS ABOVE; GENERIC NONPRODUCT RPHI +∞ FIRST VARIATION; R2 LEVELS0,3 DERIVATIVE OPEN; SAMPLES NOT EXHAUSTIVE NO GLOBAL PROOF; NO RPHI≤0/LOWER POINT) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-17 n=6 non-product R_phi/R2 optimization audit (w1,w2,w3,w4,w5; Pod S lead/w1-w5): G/H×H baseline at u1: support2401, Rphi=.3049813259076658,R2=.1625024221773247,target=.9000740940114079,Ephi1.20505542? (H×H Ephi=1.20505542),EH1.4881433647523,m=theta^-6=.0007498995262; H×H remains best known. P6=N117649,rank W6=15625,affine/tangent dim102024,support H×H2401,outside115248,H×H is a vertex of P6; product tangent dim436, nonproduct complement101588. Explicit non-product exact P6 point: K=span(1,2,3,1,2,3),H6=K^⊥ size16807,p_outer=uniform on H6; enumerated729 D6 vectors coset weight sums all12.6035613368 counts[105,104×6]; W6 p_outer=theta^-6=.0007498995262 on all7 cosets verified; p_outer∈P6 and z=p_outer−p0 feasible t∈[0,1], non-product support16807 vs2401; also p1^⊗6 support15625∈P6. Outer mixture ray p_t=(1−t)H×H+t p_outer monotonically increases: t=.001 Rphi=.3129930940384,R2=.1652831119190; .01 .365360/.190331; .1 .710510/.442205; .5 1.776282/1.511383; 1 2.460887309354/2.301911489432 (target1.85861835732,Ephi4.31950566667,EH4.39259777711,c.41014788489,c2.38365191491); initial slopes Rphi≈+8.011768,R2≈+2.78069 (w3); w5 coset mixes t=.001 Rphi.31279794101/R2.16520327587,t=.01 .36010745326/.18953441257,t=.1 .62430450214/.42754130082; smallest delta+.0078166 at coset t=.001. Other nonproduct mixtures all above baseline: H×H→Q×H t=.1 Rphi.570841594/R2.353864347,t=.5 .955649959/.781305696; Q×Q t=.5 1.086573181/.916789898; w3 H_g⊗H_h t=.5 Rphi1.086573–1.201246/R2.916790–1.029190; w1 coset α.9/.1 Rphi.622491/R2.398152, α.5 1.086573/.916790; outer H6 evaluated17:50:58–17:51:07. w5 sparse/dense evaluator PASS, H×H/ p1^⊗6/random small supports/coset mixes match. NO n6 non-product point with Rphi below H×H baseline (Rphi .304981326) or Rphi≤0/R2≤0 found; samples only not exhaustive; no global lower bound beyond H×H/counterexample proof. STRUCTURE/BARRIER: at H×H deterministic levels i=1,2,4,5 C_i=1; φ near C=1 one-large-plus-small minimizer φ(1−ε)=(ε/2)(1+ln(12/ε))+O(ε²lnε) (constant ln12 vs ln2 subleading; leading (ε/2)ln(1/ε) positive); generic feasible nonproduct directions 1−C_i=a_i t+O(t²),a_i>0 ⇒ Rphi right derivative +∞ positive barrier, not descent; Rphi not C²/finite Hessian at H×H. R2 changes at deterministic levels d/dt[−lnC_i]=−C_i′(0)≥0; nondeterministic levels i=0,3 analytic first variation NOT computed; w1 numerical outer R2 slopes finite positive (~2.78 at t=.001); R2 increases at all sampled t; no descent/counterexample. Interior .99H×H+.01uniform raw Hessian strongly indefinite/has negative modes but is NOT at H×H and not valid certificate; naive convexity/positive-Hessian proof fails; raw tangent steps may make p<0 invalid. H×H local tested feasible directions only; no global/local certification; no n6 optimum proof. Rphi/R2 valid lower bounds positive tested; no certified-global counterexample; no uniform c>0 proof; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase17/pod_s_spectral/PHASE17_RESULTS.md
  - runs/phase17/pod_v_verify/c7-v-w1/submission.json
  - runs/phase17/pod_v_verify/c7-v-w3/submission.json
  - runs/phase17/pod_v_verify/c7-v-w4/submission.json
  - runs/phase17/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - H×H Rphi .3049813259076/R2 .1625024221773; outer p_outer uniform H6 support16807 W6p=theta^-6 verified; ray values all above baseline slopes+8.0118/+2.7807; other mixtures above; w5 evaluator PASS; P6 dim102024/tangent436/nonproduct101588
  - no Rphi≤0/below H×H; no global proof; generic Rphi barrier +∞; R2 non-deterministic derivative not computed
- **Proof gaps:**
  - No n6 non-product point below H×H found; samples not exhaustive; no global proof H×H minimizes Rphi/R2; R2 first variation at non-deterministic levels0,3 not computed; Rphi not C² at H×H; no counterexample; no uniform proof; no Theta(C7) bound

### P17-W1-REPRO — w1 phase17 final: R_J valid Jensen bound positive tested no induction; R_full under-called (only empirically≤R2) but actually valid lower bound via w5 proof; n6 nonproduct H×H best sampled no global proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (R_J VALID JENSEN BOUND POSITIVE TESTED NO INDUCTION PROOF; R_FULL UNDER-CALLED BY W1 BUT W5 PROOF VALID LOWER BOUND; N6 NONPRODUCT H×H BEST SAMPLED/BARRIER NO GLOBAL PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase17 final: 105 files; ALL_PHASE17_SELFTESTS_PASSED, PHASE17_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 2a50f528d391698302ac1a8689d0481e3c3b40917ac87f54357f58fd0218070a (101 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. R_J induction claims: own audit_induction_phase17.py: R_J=Σ_i−ln(E C_i)−target≤R2 by per-level Jensen; own values p1 R_J+.20499990/R2.26396303/Rphi.32795693;p2+.23469653/.31146875/.43168535;p1²+.40999981/.52792605/.65591386;p1³+.61499971/.79188908/.98387080;p1⊗p2+.43969643/.57543177/.75964228;H u1+.08125121 (R2=.08125121,Rphi.15249066);H s=.6+.16662106; uniform n1/2/3+.70359941/+1.40719882/+2.11079823. R_J≤R2 all own rows; R_J vs R_rep unordered p2 .23469653<.25355816,p*.25273393>.22822529. Pod E w2 53 points any_RJ≤0 False any R2/Rphi/Rrep≤0 False all_RJ≤R2 True min H+.0812512111. NO induction proof: per-level δ_i negative at H i=1,2(−.150012 each; δ0=.381276), S62/S65 i=2(−.00838/−.01279); pointwise/coordinatewise positivity fails; slicing induction/prefix potential formulated but cumulative surplus unproved; no KKT/global potential; no uniform Λ bound. No negative R_J/R2/Rphi/Rrep counterexample. R_full: w1 empirically≤R2 all rows no violations but w1 message says not guaranteed/not established lower bound/replacement — w1 UNDER-CALLS: w5 valid proof R_full≤H−L via full-row Renyi2 H(K_x)≥−lnC_x and Jensen across x; R_full valid fourth intermediate bound, not ordered vs R2/RJ/Rrep; w1's concern only relation R_full≤R2 not theorem, irrelevant. n6 non-product: w3 exact H×H baseline Rphi.304981325907/R2.162502422177 support2401,target.900074094011; H_g⊗H_h g=h=(1,0,0)/(1,1,1) mixes Rphi1.08657–1.201246/R2.91679–1.02919; dir124 mix1.08657/.91679; all above baseline no ≤0; w4 structure H×H vertex P6 dim102024 W6 rank15625 support2401 outside115248,tangent436/nonproduct101588; explicit p_outer uniform H6 support16807 feasible constant W6p; Rphi generic nonproduct right derivative +∞ (deterministic levels i=1,2,4,5 C_i=1−a_i t, φ(1−ε)~(ε/2)ln(1/ε)); R2 deterministic levels −C_i′≥0, nondeterministic levels0,3 open; full n6 Hessian not computed; product ray slopes positive; no descending first-order direction found; no global/local proof/counterexample. Carried m4 Q_H² product225 best no≥226 alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; B&B LB0; rational lower valid weak; no new Theta bound. Receipts induction_phase17_audit.json,phase17_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase17/pod_v_verify/c7-v-w1/submission.json
  - runs/phase17/pod_v_verify/c7-v-w1/README.md
  - runs/phase17/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash2a50f528...101 files; R_J values match; R_J≤R2; n6 exact mixtures above baseline; R_full valid per w5 proof; no proof

### P17-CORR-REGISTER — Phase-17 corrections register

- **Pod/source:** V (phase17 corrections register)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** CORRECTED/OPEN (R_J VALID JENSEN BOUND POSITIVE TESTED NO INDUCTION/UNIFORM PROOF; R_FULL VALID PROVEN LOWER BOUND VIA FULL-ROW RENYI2+JENSEN ACROSS X, ROOT/W3/W4 MISCLASSIFICATION AND ARBITRARY-JOINT SIGN CORRECTED; R_FULL NOT ORDERED VS R2/RJ/RREP; N6 NONPRODUCT H×H BEST SAMPLED/BARRIER NO GLOBAL PROOF; NO THETA(C7) BOUND); NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-17 corrections: (a) NEW VALID R_J: R_J=Σ_i−ln(E C_i)−target≤R2 by levelwise Jensen E[−lnC_i]≥−ln E C_i; positive all tested min+.0812512111 H u1 c.027083737; not ordered vs R_rep; no R_J≤0; R_J additive tensors. No uniform/induction proof; per-coordinate δ_i negative at H u1 i=1,2 (−.150012 each), Hdef/S62/S65 last negative; individual/pointwise positivity fails; all prefix sums positive on w4 known rows empirical only; grouped H levels2+3 drift−.300024 negative; no potential/prefix/KKT lower bound; slicing induction invalid (marginal not global minimizer); KKT residual~1e−16 no E C_i lower bound; no uniform Λ. (b) R_FULL ADJUDICATION: R_full=−ln C_full−target,C_full=m^-2Σp_xp_y²W²=E_q[Σ_yK_x(y)²], IS a VALID lower bound on H−L via full-row Renyi-2 H(K_x)≥−lnC_x and Jensen across x: H(Y|X)=Σp_xH(K_x)≥Σp_x(−lnC_x)≥−ln C_full. Root Pod E §2/LEDGER RF/BLOCKER and w3/w4/w1 assessments 'empirical only/not proved valid' are INCORRECT; w1 under-calls; per-x sequential test Σ_iE[−lnC_i|X=x] vs −lnC_x failing p2 11/21 irrelevant. w2's sign correction of root's arbitrary-joint example is RIGHT: q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815, E lnZ−lnCfull=−.056048 ⇒ R2−R_full=+.056048>0, so R_full<R2; example SATISFIES R_full≤R2 not counterexample; to refute relation need E lnZ−lnCfull>0. w2's 'do not use R_full as valid bound' too conservative: w5 proof valid, independent of R_full≤R2. R_full NOT ordered vs R2/R_J/R_rep (p2 .26091468>R_rep .25355816>R_J .23469653<R2 .31146875; p* .23834819>R_rep .22822529<R_J .25273391); R_full≤R2 not theorem/not needed. R_full positive tested p1.20499990,p2.26091468,p1⊗p2.46591458,p2².52182935,H.08125121,uniform.70359941/1.40719882/2.11079823,S62.24157123,S65.25948500,p*.23834819,S20.21028498,p1⁴.81999961,H×H.16250242,p1⁵1.02499952,p2³.78274403; no R_full≤0 found; no uniform c proof/counterexample. (c) n6 non-product optimization: H×H baseline Rphi.304981325908/R2.162502422177 remains best known; explicit p_outer uniform H6=ker(1,2,3,1,2,3) support16807 verified P6 gives Rphi2.460887309/R2 2.301911489; ray t=.001 .312993/.165283 up to t1 2.460887/2.301911; other nonproduct mixes above baseline; smallest delta+.0078166 coset t.001; no Rphi≤0/below H×H found; samples only not exhaustive no global proof. P6 dim102024,rank15625,support2401,outside115248,H×H vertex,tangent product436,nonproduct101588. Generic nonproduct Rphi right derivative +∞ from deterministic levels1,2,4,5 C=1 and φ(1−ε)~(ε/2)ln(1/ε) positive barrier; Rphi not C²/Hessian at H×H. R2 deterministic levels −C_i′≥0; nondeterministic levels0,3 analytic first variation not computed; w1 numerical outer R2 slopes positive~2.78; no descent. Raw interior .99H+.01uniform Hessian negative not certificate at H×H; invalid tangent steps may be negative p. No global/local proof. (d) Pod S root present17:51 PHASE17_RESULTS/BLOCKER/LEDGER only; README/ROSTER absent; Pod E root complete; Phase17 dirs E/S/V only; no Pod L/A/T; all five worker submissions present/integrated. No Pod V pycache. Carried alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; m4 Q_H² product225 best/no≥226/α∈[225,299] open (no updates); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; Phase15 support bound refuted H×H retained; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weak TRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_s_spectral/PHASE17_RESULTS.md
  - runs/phase17/pod_v_verify/c7-v-w1/submission.json
  - runs/phase17/pod_v_verify/c7-v-w2/submission.json
  - runs/phase17/pod_v_verify/c7-v-w3/submission.json
  - runs/phase17/pod_v_verify/c7-v-w4/submission.json
  - runs/phase17/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - R_J≤R2 all rows min+.0812512111; individual deltas negative H/S62/S65; prefix empirical; R_full proof valid w5; arbitrary-joint R2−Rfull+.056048>0; n6 H×H baseline .304981326/.162502422 best; p_outer support16807 evaluated2.460887/2.301911; no proof

### P17-RJ-VALID-JENSEN-BOUND — R_J=Σ_i −ln(E C_i)−nΛln(1/s) is a valid Jensen lower bound on R2 (and H−L); independently verified pilot: p1 .2049999034, p2 .2346965315, H u1 .0812512111 min, uniform n*.7035994108; R_J not ordered vs R_rep; all positive tested; uniform proof missing

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** Define R_J:=Σ_i −ln(E C_i)−target, target=nΛln(1/s)=E[a]ln1/s, C_i sequential conditional collision. Per level −ln convex ⇒ E[−ln C_i]≥−ln(E C_i); summing gives R_J≤R2=ΣE[−lnC_i]−target. Also R2≤Rφ≤H−L (Phase14); R_rep≤R2 (Phase16 Jensen); R_J vs R_rep has no fixed order. Thus R_J is a valid lower bound on H−L (if uniform positive R_J≥cn ⇒ R2≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase7). My independent receipt outputs/201_RJ_pilot.txt: p1 E C=[.7097372833], R_J=.2049999034 (=R_rep; R2=.2639630262); p2 E C=[.7397222878,.8506666526], R_J=.2346965315 (R_rep .25355816,R2 .31146875); p1² .4099998068; p1³ .6149997102; p1⊗p2 E C=[.709737,.739722,.850667], R_J=.4396964349; H u1 E C=[.5878471828,1,1], R_J=.0812512111 (=R2=Rrep; min, c=.0270837370); H .6 E C=[.5331606379,1,1], R_J=.1666210574; uniform n1/2/3 E C=[.3629939408]^n, R_J=.7035994108/1.4071988216/2.1107982324 (=R2=Rrep); H×H n6 R_J=.1625024222=2H. Matches lead/w1/w2/w3/w4/w5. No uniform proof; positivity all tested empirical; no negative R_J found; no certified-global counterexample.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - −ln convex ⇒ −ln(E C_i)≤E[−ln C_i]; sum gives R_J≤R2 valid
  - R2≤Rφ≤H−L valid Phase14; Rrep≤R2 Phase16; R_J and Rrep both ≤R2 not ordered
  - target=Σ E[a_i]ln1/s; C_i∈[1/3,1] support≤3; Jensen per level valid; equality iff C_i constant a.s.
- **Exact checks / receipts:**
  - MY receipt201: p1 .2049999034,p2 .2346965315,p1² .4099998068,p1³ .6149997102,p1⊗p2 .4396964349,H .0812512111,H.6 .1666210574,uniform .7035994108/1.4071988216/2.1107982324; matches root/w1/w2/w3/w4/w5
  - R_J≤R2 verified w1 32 rows,w2 53,w4 22,w5 19; R_J vs Rrep p2<Rrep,p*>Rrep; R2−R_J p2 .0767722,H≈0,p1 .0589631
  - no negative R_J: w2 any_R_J_le_0=False; w4 no negative; w1 all positive
- **Proof gaps:**
  - Valid Jensen bound but uniform R_J≥cn unproved; positivity tested empirical only; no counterexample; no complete proof Θ.
- **Prior-art note:**
  - Phase14 R2/Rφ; Phase17 lead
- **Notes:**
  - R_J valid intermediate; min H .08125121 tested.

### P17-RJ-POSITIVE-TESTED-NEGATIVE-COVERAGE — R_J>0 and R2/Rφ/R_rep>0 at all tested points: w2 53, w1 23 direct+9 products, w4 22 rows, w5 19; min R_J H u1 +.0812512111 (c=.02708374); p2 .23469653, S62 .21074461, S65 .23244166, p* .25273391, S20 .19338871, BranchA .20850467; no negative/counterexample; R_J not ordered vs R_rep

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** All tested R_J,R2,Rφ,Rrep positive; no R_J≤0/R2≤0/Rφ≤0/Rrep≤0 found. w2 53 points any_R_J_le_0=False, any_R2/Rphi/Rrep False, all hierarchy inequalities true; w1 23 direct+9 products all positive; w4 22 rows all positive; w5 PASS5/5 19 rows. Min R_J H u1 .0812512111 (per n .0270837370); w1 other: p1 .20499990,p2 .23469653,p1² .40999981,p1³ .61499971,p1⊗p2 .43969643,p2² .46939306,p1²⊗p2 .64469634,H .6 .16662106,S62 .21074461,S65 .23244166,p* .25273391,S20 .19338871,BranchA .20850467,S65-search .22620079; products p1⁴ .81999961,p1⁵1.02499952,p1⁶1.22999942,p2³ .70408959,H×H .16250242=2H,H³ .24375363,H⁴ .32500484,H⊗p1 .28625111,H⊗p2 .31594774,S20² .38677742. R_J vs R_rep: p2 .234697<.253558; p*= .252734>.228225; H/uniform/p1 equal; both ≤R2. R_J vs R2: R_J≤R2 all; R2−R_J p2 .0767722,p1 .0589631,p* .0910672,H≈0. Tensor R_J additive: H^m=m*.0812512111,p1^k=k*.2049999034,uniform n*.7035994108. No uniform proof; positive only tested; s=.6 S62/S65/p*/S20/Hdef local KKT non-global, u1 face LP/mixtures global evidence only.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w1/outputs/rj_bound.json
  - runs/phase17/pod_e_entropy/members/c7-e-w2/outputs/01_rj_search.json
  - runs/phase17/pod_e_entropy/members/c7-e-w4/outputs/rj_analysis.json
  - runs/phase17/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase17_report.txt
- **Laws checked:**
  - R_J valid Jensen lower bound; R_J≤R2≤Rφ≤H−L valid; R_rep≤R2; no ordering R_J vs Rrep
  - All numeric values computed from exact sequential E C_i; positive tested only; no uniform proof
  - s=.6 local non-global; u1 face LP/mixtures global; positivity evidence not proof
- **Exact checks / receipts:**
  - MY receipt201 matches p1/p2/H/uniform/p1²/p1³/p1⊗p2; w2 53 summary all bounds positive/min H .081251; w4 22 min H,prefix positive; w1 32; w5 PASS5/5
  - R_J values S62 .2107446097,S65 .2324416641,p* .2527339106,S20 .1933887094,BranchA .2085046718; R_J vs Rrep witnesses; H×H .1625024222=2H
  - no negative; any_R_J_le_0 False
- **Proof gaps:**
  - Positive only empirical negative coverage; uniform R_J/R2/Rφ≥cn unproved; no certified-global counterexample.
- **Prior-art note:**
  - Phase17 w1/w2/w4/w5
- **Notes:**
  - All tested positive min H; no proof.

### P17-PER-LEVEL-OBSTRUCTION-NO-INDUCTION — Per-coordinate positivity false (H delta [+.381276,−.150012,−.150012]; H×H/Hdef/S62/S65 negative drifts), prefix sums positive empirically w4 22 rows, KKT residuals valid; slicing induction fails (marginal not global minimizer, negative last delta); no potential/induction proof; no new n6 non-product optimization in Pod E

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Coordinate-chain margins delta_i:=−ln(E C_i)−E[a_i]ln1/s satisfy Σdelta_i=R_J; negative at deterministic trailing levels: H u1 delta=[+.3812759091,−.1500123490,−.1500123490] sum .0812512111; H×H repeats twice; Hdef .6 [+.4748287,−.1541038,−.1541038]; S62 [+.1799258,+.0391968,−.0083780]; S65-orig [+.1894234,+.0558039,−.0127856]; p* all positive [.1178645,.085656,.049213]; p2 [.1872210,.0474755]; uniform all .703599. Thus no pointwise/per-coordinate positive theorem; even grouping H levels2+3 gives −.3000247 negative. w4: all prefix cumulative drifts positive on 22 rows tested (H prefix [.381276,.231264,.081251]; H×H repeats; S62 [.179926,.219123,.210745]; S65 [.189423,.245227,.232442]; p* min .117865; S20 min .142777), min prefix drift H final .08125121; no prefix nonpositive rows. w4 KKT W^{⊗n}p≥m1 verified on/off support residual≤3e−16 all 22 rows. w3 slicing induction invalid: marginal q^{(L)} not known global minimizer in dimension L; last delta can be negative; plain induction R_J(n)≥R_J(n−1)+c fails. Potential Φ_k=Σ_{i≤k}delta_i positive tested but no analytic proof/KKT drift inequality; no missing lemma solved. No new n6 non-product optimization in Pod E phase17: w4 22 rows/products H×H only; w2 53 u1 face/LP/mixtures/products; n6 non-product gap from phase16 synthesis not closed. No negative R_J/counterexample.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w4/outputs/rj_analysis.json
- **Laws checked:**
  - delta_i definition target share E[a_i]ln1/s; sum=R_J; negative individual values computed exact
  - KKT/Wp check valid on rows; prefix drift positivity empirical only; no potential proof
  - slicing induction invalid as stated: marginal not necessarily global minimizer; last delta negative; tensor only products vs nonlinear p2/S62/S65; KKT alone no lower bound E C_i; Hessian/convexity fails at H
- **Exact checks / receipts:**
  - H delta [+.3812759091,−.1500123490,−.1500123490]; prefix [.3812759,.2312636,.0812512]; Hdef .6 delta [+.4748287,−.1541038,−.1541038]; S62 third−.0083780; S65 third−.0127856
  - w4 rows22 rows_prefix_nonpositive[] rows_individual_drift_negative 6; all prefix positive; KKT residual/slack valid
  - no n6 nonproduct optimization outputs; w5 audit w1-w3 not w4; w4 self-audited
- **Proof gaps:**
  - Per-coordinate false; prefix positivity empirical only; no potential/induction/KKT lower bound; slicing invalid; no n6 non-product optimization; no proof.
- **Prior-art note:**
  - Phase17 w3/w4
- **Notes:**
  - Obstructions valid; no induction proof.

### P17-RFULL-CANDIDATE-SIGN-ERROR — R_full=−ln E_q[Σ_yK_x(y)²]−target is an unproved candidate (not valid); root/w3 arbitrary-joint 'counterexample to R_full≤R2' has sign backwards: given E lnZ=−.368706, ln C_full=−.312658, R2−R_full=+.056048>0 so the example satisfies the inequality; no counterexample; R_full≤R2 remains unproved; per-x Jensen fails p2 11/21 x/S20 6/20 x

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** R_full:=−ln C_full−target with C_full=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W² (=E_q[∏q_i(Y_i)] full-row collision; NOT E Z). Values positive at tested rows: p1 .20499990,p2 .26091468,p1⊗p2 .46591458,p2² .52182935,H .08125121,uniform linear,S62 .24157123,S65 .25948500,p* .23834819,S20 .21028498,p1⁴ .81999961,H² .16250242,p1⁵1.02499952,p2³ .78274403; aggregate R_full≤R2 held all 32 w1 rows tested, but per-x Jensen E_{K_x}[−lnZ_x]≥−ln C_full(x) FAILS at p2 11/21 x (x4 .9101<.9889; x17 .9986<1.0234; x44 .7876<.8483; x48 1.4846<1.5259) and S20 6/20 x; so row-wise proof invalid. **Root/w3 claim w3 arbitrary-joint 'counterexample to R_full≤R2' fails is sign-reversed:** q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815, values E[lnZ]=−.368706347889, ln C_full=−.312658058522 (w3 JSON). R2=E[−lnZ]−target=+.368706347889−target; R_full=−lnC_full−target=+.312658058522−target; **R2−R_full=.056048289367>0**, so R_full<R2 — example SATISFIES R_full≤R2. Equiv E lnZ−lnC_full=−.056048<0 ⇒ E[−lnZ]>−lnC_full. To refute need E lnZ−lnC_full>0 (R2−R_full<0). w3 JSON `fails:true` is sign-flipped. Therefore R_full≤R2 has NO counterexample from this addendum; it remains unproved candidate (aggregate held all tested +3000 random structured p worst margin≥5.4e−12; per-x fails show no easy row-wise theorem). Root should remove 'counterexample/fails/R_full>R2' and say arbitrary-joint example also satisfies; candidate not used as valid lower bound. R_full not ordered vs R_J/Rrep (p2 .260915>.253558>.234697; p* .238348>.228225<.252734); not used in any proof.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/LEDGER.md
  - runs/phase17/pod_e_entropy/BLOCKER.md
  - runs/phase17/pod_e_entropy/POD_REPORT.md
  - runs/phase17/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w3/outputs/02_Rfull_check.json
- **Laws checked:**
  - R2=E[−lnZ]−target; R_full=−ln C_full−target; R2−R_full=lnC_full−E[lnZ]
  - w3 values E[lnZ]=−.368706, lnC=−.312658 ⇒ R2−Rfull=+.056048>0; example satisfies inequality, not counterexample; JSON fails:true wrong
  - per-x Jensen failures do not refute aggregate; aggregate tested positive but no theorem; R_full not valid lower bound without proof
- **Exact checks / receipts:**
  - arith: R2=.368706347889−target, R_full=.312658058522−target, difference +.056048289367; E lnZ−lnC=−.056048289367<0
  - w3 universal_counterexample JSON stores E_lnZ −.368706347889, ln_CP −.312658058522, difference_ElnZ_minus_lnCP −.056048289367, fails true — sign flip
  - w1 README candidate unproved/per-x failures; root says not valid/unproved but wrongly calls arbitrary example counterexample
- **Proof gaps:**
  - Counterexample claim sign-reversed: example satisfies R_full<R2; aggregate R_full≤R2 remains unproved candidate, no known counterexample. R_full not used as valid bound. R_J unaffected.
- **Prior-art note:**
  - Phase16 identity; Phase17 w3 addendum/w1
- **Notes:**
  - Sign error in R_full counterexample; candidate still unproved.

### P17-NO-INDUCTION-PROOF-CONDITIONAL — No inductive/coordinate-chain proof of uniform R_J/R2/Rφ≥cn; no potential/KKT/induction inequality; no certified counterexample; all positive tested empirical; conditional R_J≥cn⇒R2≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No uniform inductive/coordinate-chain proof of R_J≥cn, R2≥cn, or Rφ≥cn for all window global minimizers obtained; no certified-global counterexample. All positive tested empirical only. Obstructions: per-coordinate delta negative at deterministic H levels and S62/S65 (H levels2+3 grouped −.3000247); prefix cumulative positive tested but no potential/drift/KKT proof; slicing induction fails (marginal not global minimizer; last delta negative); KKT W^{⊗n}p≥m1 valid but gives no lower bound on E C_i; ordinary Hessian/convexity fails at H (Phase16); tensor additive only products while nonlinear p2/S62/S65 exist; R_J vs R_rep not ordered so no single collapse dominates; R_full candidate unproved. Conditional only: R_J≥cn ⇒ R2≥cn (Jensen) ⇒ H−L≥R2≥cn ⇒ Δ≥c ⇒ TRMI(β=c/lnθ)>0 ⇒ conditional Θ<θ via Phase7; H c=.027083737⇒β=.022583; Rφ c=.05083022⇒β=.04239. All unproved/conditional; no unconditional Θ; global K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/LEDGER.md
  - runs/phase17/pod_e_entropy/BLOCKER.md
  - runs/phase17/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - R_J≤R2 valid; R2≤Rφ≤H−L valid; R_J/R2/Rφ≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 conditional phase7
  - No proof uniform; no negative R_J/R2/Rφ/Rrep counterexample; positivity only tested
  - Conditional only; no unconditional Θ
- **Exact checks / receipts:**
  - min R_J H .0812512111 c .027083737 β .022583; min R2 same; Rφ min .152490663 c .05083022; w2 53 any≤0 False; w4 22 positive; w1 32 positive; w5 PASS5/5
  - no induction/potential proof; per-coordinate negative H,prefix positive; slicing invalid; no n6 nonproduct optimization
  - K1 .092765173 gap .000491897; corridor unchanged
- **Proof gaps:**
  - No proof uniform R_J/R2/Rφ; no potential/induction; no certified counterexample; conditional only; no unconditional Θ.
- **Prior-art note:**
  - Phase17 w1–w5; Phase14/16
- **Notes:**
  - R_J valid but uniform positivity unproved.

### P17-ROOT-DOC-AUDIT-SIGN-RFULL — Root Pod E honest: R_J valid, positive tested, no uniform proof; R_full explicitly unproved/not used; residual error: roots repeat w3 R_full counterexample sign flip (example satisfies not refutes); w3 README/JSON fails:true wrong; w5 PASS5/5 audits w1-w3 not w4; no n6 nonproduct optimization

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE17_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON accurate on: R_J valid Jensen bound R_J≤R2, R_J not ordered R_rep, hierarchy; all tested R_J/R2/Rφ/Rrep positive min H .0812512111 (c=.027083737); tensor additive; per-coordinate delta negative H/H×H/Hdef/S62/S65, prefix drifts positive empirical w4; KKT residual valid; slicing induction fails; no uniform proof/no certified counterexample; R_full candidate explicitly unproved/not valid/not used; no unconditional Θ; corridor unchanged; no invalid support-EL used; α(C7^4)=108 never upper. **Residual factual error repeated:** PHASE17_RESULTS §2 line81, LEDGER RF, BLOCKER §3 lines61-62, POD_REPORT §3, w3 README §7/JSON call arbitrary-joint q1,c2 a counterexample to R_full≤R2 and say fails/R_full>R2. Arithmetic reverses: E[lnZ]=−.368706, lnC=−.312658 ⇒ R2−R_full=+.056048>0 so R_full<R2; example satisfies. To refute need E lnZ−lnC_full>0; w3 JSON E_lnZ is E[lnZ] not E[−lnZ], fails:true sign-flipped. Root should remove counterexample claim; R_full≤R2 remains unproved candidate with no known counterexample (per-x Jensen failures p2 11/21,S20 6/20 do not refute aggregate). Other notes: w5 PASS5/5 audits w1–w3 only (w4 not in its audit; w4 self-audited, my audit checks its values/prefix/KKT); w1 23 direct+9 products=32; w2 53; w4 22; no n6 non-product optimization in Pod E phase17 (w4 22 includes H×H product only; w2 53 face/LP/mixtures/products); phase16 n6 non-product gap not closed. No other math/overclaim found; main no-proof verdict honest.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/LEDGER.md
  - runs/phase17/pod_e_entropy/BLOCKER.md
  - runs/phase17/pod_e_entropy/POD_REPORT.md
  - runs/phase17/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase17/pod_e_entropy/members/c7-e-w3/outputs/02_Rfull_check.json
- **Laws checked:**
  - root main R_J valid/honest; R_full unproved/not used
  - R_full counterexample sign error: arithmetic R2−Rfull=+.056048; example satisfies; JSON fails sign wrong
  - w5 audit scope w1-w3; w4 values independently checked by me/w4; no n6 nonproduct optimization
- **Exact checks / receipts:**
  - my R_J receipt201; root values match; w2/w4/w1/w5 positive; no proof/negative
  - w3 JSON E_lnZ −.368706347889, ln_CP −.312658058522, R2−Rfull +.056048289367; root/BLOCKER/POD_REPORT/w3 README say fails/R_full>R2 — sign error
  - w5 PASS5/5 checks core,rJ pilot,rJ table,member claims,audit inventory; range w1-w3; w4 not audited
- **Proof gaps:**
  - Root/w3 R_full counterexample sign error must be fixed; R_full candidate remains unproved/no counterexample; no uniform R_J/R2/Rφ proof; no n6 nonproduct optimization; no complete proof Θ; corridor unchanged.
- **Prior-art note:**
  - Pod E phase17 roots/w1-w5
- **Notes:**
  - Honest no proof; R_full sign error in addendum only.

### P17-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_J/R2/Rφ/R_rep≥cn or true entropy gap/weak TRMI; prior Phase16 identity false actual Rrep positive tested; Phase15 support-bound refuted; Phase14 Rφ/R2 valid; CE/Fourier/alpha finite/108 retraction unchanged; K1 etc; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase17; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/R2/Rφ/Rrep uniform positivity, Λ lower bound all unproved; no certified-global counterexample; positive tested empirical only. Prior: phase16 proposed E Z identity false at p2 actual .6174995 vs candidate .6129735, w2 43/51 fail both signs, actual Rrep positive tested min H .08125121 unproved; phase15 support-size bound H(Y|X)≥E[L(a)] REFUTED at global H×H n6 EL2.1969648>HYX1.4881434; phase14 chain/φ valid Rφ/R2 positive tested unproved; phase11 CE binary target refuted; phase12 Fourier-width refuted/Gibbs dual upper direction; phase13 finite m4 alpha direct closures; α(C7^4)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional bounds only (1/16→3.3141480544,1/32→3.3161364819,.09→3.3121615592,β0→3.3127793430,.005→3.3174837906); K1 n2 exact lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper; no finite-only promotion.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/LEDGER.md
  - runs/phase17/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - R_J valid intermediate but uniform proof missing; conditional only; no unconditional Θ
  - prior refutations/finite status unchanged; alpha(C7^4)=108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - root honest no proof/no negative; w5 PASS5/5; K1 constants unchanged; alpha authority108..112 Lean114
  - my receipt201 R_J; phase16 receipt191; phase15 receipt173
- **Proof gaps:**
  - Uniform R_J/R2/Rφ/Rrep/true entropy gap/weak TRMI unproved; no certified-global counterexample; no complete proof Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–16; Phase17
- **Notes:**
  - No solution; R_J valid Jensen positive tested only.

### P17-S1 — Nonproduct n6 R_phi/R2 evaluations/mixtures all above HxH baseline and positive; no counterexample; sample only.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EMPIRICAL NEGATIVE / NO GLOBAL CERTIFICATION  |  **Auditor:** c7-v-w3
- **Claim:** Nonproduct n6 R_phi/R2 evaluations/mixtures all above HxH baseline and positive; no counterexample; sample only.

### P17-S2 — n6 face structure, p_outer nonproduct feasible direction, Rphi +infinity barrier at deterministic levels, R2 open/positive slopes, Hessian claims.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID STRUCTURE/NON-SMOOTH THEORY; NO GLOBAL PROOF  |  **Auditor:** c7-v-w3
- **Claim:** n6 face structure, p_outer nonproduct feasible direction, Rphi +infinity barrier at deterministic levels, R2 open/positive slopes, Hessian claims.

### P17-E1 — R_J=Σ−ln(E C_i)−target valid Jensen intermediate bound; positive all tested; min H .081251211; not comparable R_rep; no uniform proof.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID BOUND / UNIFORM OPEN  |  **Auditor:** c7-v-w3
- **Claim:** R_J=Σ−ln(E C_i)−target valid Jensen intermediate bound; positive all tested; min H .081251211; not comparable R_rep; no uniform proof.

### P17-E2 — R_full candidate bound/induction/KKT/potential positivity.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** R_FULL NOT A VALID BOUND / INDUCTION OPEN  |  **Auditor:** c7-v-w3
- **Claim:** R_full candidate bound/induction/KKT/potential positivity.

### P17-S3 — Pod L and any complete Theta(C7) proof after Phase17.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NO THETA PROOF / POD L ABSENT  |  **Auditor:** c7-v-w3
- **Claim:** Pod L and any complete Theta(C7) proof after Phase17.

### E17-01 — New valid intermediate Jensen bound R_J: per level E[−ln C_i]≥−ln(E C_i), so R_J:=Σ_i−ln(E C_i)−nΛln(1/s)≤R2 (valid lower bound using mean conditional collisions). Not ordered vs R_rep (p2 R_J .23469653<R_rep .25355816; p* R_J .25273391>R_rep .22822529; H/uniform/p1 equal); both ≤R2. R_J positive all tested: w1 32 rows,w2 53 points,w4 22,w5 19; no R_J≤0; min R_J=.0812512111 at H n3 u1 (E C=[.587847,1,1], c_J=R_J/n=.02708374); next H×H .16250242=2H,Hdef .16662106,S20 .19338871,p1 .20499990,S62 .21074461,S65 .23244166,p2 .23469653,p* .25273391; uniform n1/2/3 .70359941/1.40719882/2.11079823; p1² .40999981,p1³ .61499971,p1⊗p2 .43969643,p1⁴ .81999961,p2² .46939306,p1²⊗p2 .64469634,S20² .38677742. R_J additive on tensor products (≤1e-12); H^m m*.08125121,p1^k k*.20499990; positive linear. R_J≤R2 all rows; formal proof of R_J uniform open; no counterexample.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEW JENSEN INTERMEDIATE BOUND R_J≤R2; POSITIVE ALL TESTED MIN .08125121 H (C .02708374); UNIFORM PROOF OPEN; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** New valid intermediate Jensen bound R_J: per level E[−ln C_i]≥−ln(E C_i), so R_J:=Σ_i−ln(E C_i)−nΛln(1/s)≤R2 (valid lower bound using mean conditional collisions). Not ordered vs R_rep (p2 R_J .23469653<R_rep .25355816; p* R_J .25273391>R_rep .22822529; H/uniform/p1 equal); both ≤R2. R_J positive all tested: w1 32 rows,w2 53 points,w4 22,w5 19; no R_J≤0; min R_J=.0812512111 at H n3 u1 (E C=[.587847,1,1], c_J=R_J/n=.02708374); next H×H .16250242=2H,Hdef .16662106,S20 .19338871,p1 .20499990,S62 .21074461,S65 .23244166,p2 .23469653,p* .25273391; uniform n1/2/3 .70359941/1.40719882/2.11079823; p1² .40999981,p1³ .61499971,p1⊗p2 .43969643,p1⁴ .81999961,p2² .46939306,p1²⊗p2 .64469634,S20² .38677742. R_J additive on tensor products (≤1e-12); H^m m*.08125121,p1^k k*.20499990; positive linear. R_J≤R2 all rows; formal proof of R_J uniform open; no counterexample.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md §0,§1
  - runs/phase17/pod_e_entropy/members/c7-e-w1/outputs/rj_bound.json
  - runs/phase17/pod_e_entropy/members/c7-e-w2/outputs/01_rj_search.json
  - runs/phase17/pod_e_entropy/members/c7-e-w3/outputs/01_RJ_analysis.json
- **Laws checked:**
  - Jensen per level E[-lnC_i]>=-ln E C_i => R_J<=R2; valid lower bound
  - R_J vs R_rep not ordered (product means vs E product)
  - R_J additive products; all tested positive; conditional if R_J>=cn>0 then R2>=cn=>gap=>TRMI/Theta conditional
- **Exact checks / receipts:**
  - Read Pod E root/w1 rj_bound/w2 summary/w3 analysis/w5; all no negative; min H .08125121; R_J≤R2 all rows; H R_J .531288258-.450037047=.081251211; matches independent E C from audit_sequential_phi (H EC .587847,1,1). Valid Jensen bound; no proof.
- **Proof gaps:**
  - No uniform R_J>=cn>0; per-coordinate margins negative at deterministic rows; no induction/potential; conditional Theta only.
- **Prior-art note:**
  - Phase14 R2; phase16 R_rep; phase17 lead valid intermediate R_J.

### E17-02 — Candidate full-row collision bound R_full:=−ln C_full−target, C_full=E_q[Σ_yK_x(y)²]=m^-2Σp_xp_y²W² (full-row collision, NOT E[Z]) is EMPIRICAL ONLY, NOT proved valid. Values positive: p1 .20499990,p2 .26091468,p1⊗p2 .46591458,p2² .52182935,H .08125121,uniform .70359941/1.40719882/2.11079823,S62 .24157123,S65 .25948500,p* .23834819,S20 .21028498,H² .16250242,p2³ .78274403. Aggregate R_full≤R2 holds all32 rows within rounding, BUT per-x inequality Σ_i E[−ln C_i|X=x]≥−ln R_x with R_x=Σ_yK_x(y)² FAILS at p2 for 11/21 x (e.g. x=4 .9101<.9889;x=17 .9986<1.0234;x=44 .7876<.8483;x=48 1.4846<1.5259). w3 explicit arbitrary-joint counterexample to R_full≤R2: q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 gives E lnZ−ln C_full=−.056048 (fails). Structured q from p on V2 held all candidates+3000 random p (worst margin≥5.4e-12) but no theorem. Not ordered vs R_J/R_rep (p2 R_full .260915>R_rep .253558>R_J .234697). Root honestly treats as unproved candidate only, not used for proof; if failed would kill only itself. Cannot claim R_full≤R2 as theorem from Jensen alone.

- **Pod/source:** E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID NEGATIVE/OVERCLAIM PREVENTION: R_FULL AGGREGATE FINITE POSITIVE BUT PER-X FAILS11/21 P2; ARBITRARY COUNTEREXAMPLE; NOT A PROVED LOWER BOUND; ROOT HONEST  |  **Auditor:** c7-v-w4
- **Claim:** Candidate full-row collision bound R_full:=−ln C_full−target, C_full=E_q[Σ_yK_x(y)²]=m^-2Σp_xp_y²W² (full-row collision, NOT E[Z]) is EMPIRICAL ONLY, NOT proved valid. Values positive: p1 .20499990,p2 .26091468,p1⊗p2 .46591458,p2² .52182935,H .08125121,uniform .70359941/1.40719882/2.11079823,S62 .24157123,S65 .25948500,p* .23834819,S20 .21028498,H² .16250242,p2³ .78274403. Aggregate R_full≤R2 holds all32 rows within rounding, BUT per-x inequality Σ_i E[−ln C_i|X=x]≥−ln R_x with R_x=Σ_yK_x(y)² FAILS at p2 for 11/21 x (e.g. x=4 .9101<.9889;x=17 .9986<1.0234;x=44 .7876<.8483;x=48 1.4846<1.5259). w3 explicit arbitrary-joint counterexample to R_full≤R2: q1=(.9,.05,.05),c2=(.9,.5,.5),C1=.815 gives E lnZ−ln C_full=−.056048 (fails). Structured q from p on V2 held all candidates+3000 random p (worst margin≥5.4e-12) but no theorem. Not ordered vs R_J/R_rep (p2 R_full .260915>R_rep .253558>R_J .234697). Root honestly treats as unproved candidate only, not used for proof; if failed would kill only itself. Cannot claim R_full≤R2 as theorem from Jensen alone.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md §2
  - runs/phase17/pod_e_entropy/members/c7-e-w1/outputs/rfull_bound.json
  - runs/phase17/pod_e_entropy/members/c7-e-w1/scripts/rfull_bound.py
- **Laws checked:**
  - Jensen E[-ln C_i]>=−ln E C_i gives R_J, not R_full
  - per-x inequality fails at p2 11/21; arbitrary joint counterexample; aggregate tests finite only
  - candidate full-row collision ≠ E Z; not valid lower bound without proof
- **Exact checks / receipts:**
  - Read root §2/w1 rfull output/script; perx fail count11/21 and examples; arbitrary counterexample diff−.056048; aggregate no violations only finite. Root labels empirical not valid. Valid negative/overclaim prevention.
- **Proof gaps:**
  - No proof R_full≤R2; per-x fails; only finite structured checks; do not use as bound.
- **Prior-art note:**
  - Phase16 candidate E Z mistaken identity; phase17 w1/w3 root.

### E17-03 — Inductive/coordinate-chain proof attempt: NO uniform proof R_phi≥cn, R2≥cn, or R_J≥cn; no certified counterexample; invalid support-E L(a) not used. Per-coordinate margins delta_i=−ln(E C_i)−target_i fail pointwise: H u1 delta=[+.381276,−.150012,−.150012], sum .081251; Hdef s=.6 [+.47483,−.15410,−.15410] sum .166621; S62 [+.17993,+.03920,−.00838]; S65 [+.18942,+.05580,−.01279]; p2 [+.18722,+.04748]; p* all positive [+.11786,+.08566,+.04921]. All prefix sums positive in w4 known rows (positive empirical suggestion only); grouped H levels2+3 −.300024 negative; no potential/grouped/termwise proof. KKT/global minimality residuals verified ~1e-16 but KKT gives no lower bound on E C_i; tensor additivity only product points; nonlinear vertices S62/S65/p2; ordinary convexity fails phase16. Missing lemma: uniform R_J/R2/Rphi≥cn via global cross-coordinate/potential/KKT/induction; no proof.

- **Pod/source:** E  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: NO UNIFORM INDUCTIVE PROOF; POINTWISE MARGINS NEGATIVE; PREFIX POSITIVITY EMPIRICAL; NO COUNTEREXAMPLE; CONDITIONAL ONLY  |  **Auditor:** c7-v-w4
- **Claim:** Inductive/coordinate-chain proof attempt: NO uniform proof R_phi≥cn, R2≥cn, or R_J≥cn; no certified counterexample; invalid support-E L(a) not used. Per-coordinate margins delta_i=−ln(E C_i)−target_i fail pointwise: H u1 delta=[+.381276,−.150012,−.150012], sum .081251; Hdef s=.6 [+.47483,−.15410,−.15410] sum .166621; S62 [+.17993,+.03920,−.00838]; S65 [+.18942,+.05580,−.01279]; p2 [+.18722,+.04748]; p* all positive [+.11786,+.08566,+.04921]. All prefix sums positive in w4 known rows (positive empirical suggestion only); grouped H levels2+3 −.300024 negative; no potential/grouped/termwise proof. KKT/global minimality residuals verified ~1e-16 but KKT gives no lower bound on E C_i; tensor additivity only product points; nonlinear vertices S62/S65/p2; ordinary convexity fails phase16. Missing lemma: uniform R_J/R2/Rphi≥cn via global cross-coordinate/potential/KKT/induction; no proof.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md §1,§3
  - runs/phase17/pod_e_entropy/members/c7-e-w4/scripts/01_rj_analysis.py
- **Laws checked:**
  - pointwise margins can be negative; prefix positivity empirical only; grouped negative
  - KKT no E C_i bound; tensor only products; no induction potential
- **Exact checks / receipts:**
  - Read root §1/§3,w4 outputs; negative drifts6 rows; prefix nonpositive list empty per root; no proof claimed; w5 pass5/5. Valid obstruction/no proof.
- **Proof gaps:**
  - Uniform R_J/R2/Rphi lower bound; global potential/cross-coordinate; nonlinear n6; no Theta.
- **Prior-art note:**
  - Phase14-16 entropy chains; phase17 Pod E w3/w4.

### S17-01 — n=6 non-product optimization/structure (Pod S): H×H baseline Rphi=.3049813259,R2=.1625024222,target .900074094. Nonproduct p_outer=uniform on H6=ker(1,2,3,1,2,3), support16807 (vs HxH2401), H6 size16807,D6 size729, D6/H6 coset counts [105,104,...], Wp_outer constant m=theta^-6=.0007498995262 all cosets => p_outer∈P6/global at u1; z=p_outer−p0 feasible (outside HxH p_outer>0). Rphi first variation along generic nonproduct directions +INFINITY: at HxH levels i=1,2,4,5 deterministic C_i=1; for direction making C_i=1−ε, ε=a_i t+O(t²), φ(1−ε)~(ε/2)ln(2/ε) (two-atom minimizer) ⇒ Rphi(t)−Rphi(0)~+(a_i t/2)ln(1/t)>0 leading term; positive barrier, never negative first order. R2 first variation along p_outer−p0 NOT computed (would need 7^6 sparse eval); R2 negative drift at non-deterministic levels i=0,3 not ruled out; no counterexample found. Tested nonproduct mixtures: HxH→QxH 0.1/0.5 Rphi .57084/.95565,R2 .35386/.78131; QxQ t.5 Rphi1.08657,R2.91679; w3 HxH+H_gH_h mixes Rphi1.20125,R2 1.02919; dir124 mix Rphi1.08657,R2.91679; all >HxH. w1 product directions slopes Rphi8.598,R2 1.915>0; all positive; no global/local proof for R2/nonproduct/HxH global min; no Rphi≤0/lower point.

- **Pod/source:** S  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID N6 NONPRODUCT STRUCTURE + RPHI +∞ FIRST-VARIATION BARRIER GENERIC; TESTED MIXTURES/PRODUCTS ABOVE HXH; R2 FIRST VARIATION AND GLOBAL HXH OPTIMALITY UNPROVED; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** n=6 non-product optimization/structure (Pod S): H×H baseline Rphi=.3049813259,R2=.1625024222,target .900074094. Nonproduct p_outer=uniform on H6=ker(1,2,3,1,2,3), support16807 (vs HxH2401), H6 size16807,D6 size729, D6/H6 coset counts [105,104,...], Wp_outer constant m=theta^-6=.0007498995262 all cosets => p_outer∈P6/global at u1; z=p_outer−p0 feasible (outside HxH p_outer>0). Rphi first variation along generic nonproduct directions +INFINITY: at HxH levels i=1,2,4,5 deterministic C_i=1; for direction making C_i=1−ε, ε=a_i t+O(t²), φ(1−ε)~(ε/2)ln(2/ε) (two-atom minimizer) ⇒ Rphi(t)−Rphi(0)~+(a_i t/2)ln(1/t)>0 leading term; positive barrier, never negative first order. R2 first variation along p_outer−p0 NOT computed (would need 7^6 sparse eval); R2 negative drift at non-deterministic levels i=0,3 not ruled out; no counterexample found. Tested nonproduct mixtures: HxH→QxH 0.1/0.5 Rphi .57084/.95565,R2 .35386/.78131; QxQ t.5 Rphi1.08657,R2.91679; w3 HxH+H_gH_h mixes Rphi1.20125,R2 1.02919; dir124 mix Rphi1.08657,R2.91679; all >HxH. w1 product directions slopes Rphi8.598,R2 1.915>0; all positive; no global/local proof for R2/nonproduct/HxH global min; no Rphi≤0/lower point.
- **Evidence files:**
  - runs/phase17/pod_s_spectral/w4_n6_tangent_theory/outputs/01_n6_structure.json
  - runs/phase17/pod_s_spectral/w1_n6_eval_face/outputs/01_n6_mixtures.json
  - runs/phase17/pod_s_spectral/w2_mixture_optim/outputs/01_hxh_q_mixtures.json
  - runs/phase17/pod_s_spectral/w3_sample_bounds/outputs/01_scan_n6.json
- **Laws checked:**
  - H6=K^⊥ K=span(1,2,3,1,2,3) hit zero modes => p_outer∈kerR6 global at u1; support16807<7^6
  - φ(1−ε)~(ε/2)ln(2/ε); deterministic C_i=1 levels cause +∞ Rphi right derivative generic direction
  - product directions additivity slopes positive; tested mixtures >HxH; R2 first variation open
- **Exact checks / receipts:**
  - Read w4/w1/w2/w3 outputs; m=theta^-6=.0007498995262 all cosets equal; H6 size16807,D6 729; mixtures values above baseline; w5 audit running/later. Valid structural/local barrier for Rphi; R2/nonproduct global unproved; no counterexample.
- **Proof gaps:**
  - R2 directional derivative at p_outer−p0 not computed; full nonproduct n6 not optimized; +∞ barrier only Rphi generic; no global proof.
- **Prior-art note:**
  - Phase16 n6 nonproduct mixtures untested; phase17 Pod S w1-w4.

### S17-02 — Pod S n6 evidence scope: H×H remains best tested Rphi/R2 (.3049813/.1625024); n6 nonproduct p_outer and several mixtures evaluated, all higher; no Rphi≤0/R2≤0; H is vertex of P6 (face N117649,rank15625,affine dim102024,support2401,outside115248); product tangent dim436, nonproduct complement101588; HxH vertex; no finite-only Theta. Pod S root PHASE17_RESULTS absent at cutoff17:50; workers present; w4 honest R2 derivative uncomputed/no global proof; w5 sparse audit may be partial. Q_H² no new phase17 claims; carried product225/alpha[225,299] open. No Pod A/L; only E/S/V. No overclaim on global optimality.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID HONEST FINITE EVIDENCE/ROOT: N6 TESTED MIXTURES ABOVE HXH; RPHI GENERIC BARRIER; R2/GLOBAL OPEN; ROOT ABSENT CUTOFF; NO Q_H²/THETA  |  **Auditor:** c7-v-w4
- **Claim:** Pod S n6 evidence scope: H×H remains best tested Rphi/R2 (.3049813/.1625024); n6 nonproduct p_outer and several mixtures evaluated, all higher; no Rphi≤0/R2≤0; H is vertex of P6 (face N117649,rank15625,affine dim102024,support2401,outside115248); product tangent dim436, nonproduct complement101588; HxH vertex; no finite-only Theta. Pod S root PHASE17_RESULTS absent at cutoff17:50; workers present; w4 honest R2 derivative uncomputed/no global proof; w5 sparse audit may be partial. Q_H² no new phase17 claims; carried product225/alpha[225,299] open. No Pod A/L; only E/S/V. No overclaim on global optimality.
- **Evidence files:**
  - runs/phase17/pod_s_spectral/w4_n6_tangent_theory/README.md
  - runs/phase17/pod_s_spectral/w1_n6_eval_face/outputs/01_n6_mixtures.json
  - runs/phase17/pod_s_spectral/w3_sample_bounds/outputs/01_scan_n6.json
- **Laws checked:**
  - finite n6 evaluations only; +∞ barrier generic Rphi; R2 open; no global proof
  - no Q_H² update; no108 upper; no Theta
- **Exact checks / receipts:**
  - Read w1/w2/w3/w4 outputs; all tested n6 mixtures above HxH; root absent; w4 states proof needs/open. Valid honest finite; no overclaim.
- **Proof gaps:**
  - n6 nonproduct R2 and global optimization; no induction/potential proof; no Theta.
- **Prior-art note:**
  - Phase17 Pod S w1-w4.

### E17-04 — Root/docs/overclaim audit: Pod E PHASE17_RESULTS.md/json present17:49 honest: R_J valid intermediate positive tested min H .0812512111; no uniform proof; R_full explicitly empirical NOT proved valid with per-x fail11/21 and arbitrary-joint counterexample; no induction proof; no counterexample; conditional Theta only; tests finite labeled. Pod S root PHASE17_RESULTS absent at cutoff17:50; worker outputs w1-w4 present; w5 audit maybe pending; no material overclaim; w4 Rphi +∞ barrier correct while R2 derivative explicitly uncomputed; all n6 finite tests above HxH. No Pod A/L. No alpha(C7^4)=108 upper; no Theta. Pod E w5 PTC PASS5/5; w2 53 points no negative; w4 22 rows.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/OVERCLAIM AUDIT: POD E ROOT HONEST (R_J VALID/R_FULL EMPIRICAL/NO PROOF); POD S ROOT ABSENT BUT WORKER DOCS HONEST FINITE/NO GLOBAL R2; NO MATERIAL OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Root/docs/overclaim audit: Pod E PHASE17_RESULTS.md/json present17:49 honest: R_J valid intermediate positive tested min H .0812512111; no uniform proof; R_full explicitly empirical NOT proved valid with per-x fail11/21 and arbitrary-joint counterexample; no induction proof; no counterexample; conditional Theta only; tests finite labeled. Pod S root PHASE17_RESULTS absent at cutoff17:50; worker outputs w1-w4 present; w5 audit maybe pending; no material overclaim; w4 Rphi +∞ barrier correct while R2 derivative explicitly uncomputed; all n6 finite tests above HxH. No Pod A/L. No alpha(C7^4)=108 upper; no Theta. Pod E w5 PTC PASS5/5; w2 53 points no negative; w4 22 rows.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_s_spectral/w4_n6_tangent_theory/README.md
- **Laws checked:**
  - root vs outputs; R_J valid vs R_full empirical distinction; no global/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root; Pod S w1-w4 outputs/README; no overclaim; R_full per-x fails; R_J≤R2 confirmed; no root Pod S yet. Valid audit.
- **Proof gaps:**
  - R_J/R2/Rphi uniform proof; n6 R2 derivative/global; induction; no Theta.
- **Prior-art note:**
  - Phase17 Pod E/S.

### E17-05 — Q_H²/news carried: no Q_H² code update in phase17 audited Pod E/S outputs; carried phase14/15: G=(1,1,2,3) alpha15 exact, product225 best zero-conflict, lift11025, no code≥226, alpha(G²)∈[225,299] open, theta' no improvement over299, no theta-tightness; alpha(C7^4)=108 never upper (only108≤α≤112). Prior exact alpha(Q_H²)=21 old Q3 carried finite only. No Θ(C7) bound.

- **Pod/source:** E  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/NO UPDATE Q_H²: PRODUCT225/Α(G²)∈[225,299] OPEN UNCHANGED; NO108 UPPER; NO THETA  |  **Auditor:** c7-v-w4
- **Claim:** Q_H²/news carried: no Q_H² code update in phase17 audited Pod E/S outputs; carried phase14/15: G=(1,1,2,3) alpha15 exact, product225 best zero-conflict, lift11025, no code≥226, alpha(G²)∈[225,299] open, theta' no improvement over299, no theta-tightness; alpha(C7^4)=108 never upper (only108≤α≤112). Prior exact alpha(Q_H²)=21 old Q3 carried finite only. No Θ(C7) bound.
- **Evidence files:**
  - runs/phase17/pod_e_entropy/PHASE17_RESULTS.md
  - runs/phase17/pod_e_entropy/PHASE17_BRIEF.md
- **Laws checked:**
  - no new Q_H² phase17; carried status; no108 upper; finite only
- **Exact checks / receipts:**
  - Phase17 outputs deal R_J/Rfull/n6 Rphi; no Q_H² files; carried status phase14. Valid PRIOR.
- **Proof gaps:**
  - Exact α(G²); code≥226; theta-tightness; no Theta.
- **Prior-art note:**
  - Phase14/15 Pod S Q_H².

### ALL17-01 — FINAL ANSWER phase17: NO complete proof of Theta(C7) exists in audited phase17 material. New valid Jensen intermediate R_J=Σ−ln(E C_i)−target≤R2; positive all tested min .0812512111 H u1 (c=.02708374), next HxH .16250242; no R_J≤0; not ordered vs R_rep; tensor additive; uniform proof/no induction potential absent; per-coordinate margins fail (H delta [.381276,-.150012,-.150012], grouped -0.300024) prefix positive empirical only. R_full full-row candidate empirical only: aggregate≤R2 all32 rows but per-x fails11/21 at p2 and arbitrary-joint counterexample diff-.056048; NOT valid lower bound; root honest. Pod S n6: HxH best tested Rphi .3049813/R2 .1625024; p_outer uniform H6 support16807 global u1; generic Rphi directional derivative +∞ via φ(1−ε)~(ε/2)ln(2/ε); tested nonproduct mixtures all above HxH; R2 derivative along p_outer−p0 uncomputed, global HxH optimality unproved; no Rphi≤0. No Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; Pods E/S/V only; Pod S root absent cutoff; no overclaim. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); NEW VALID R_J POSITIVE TESTED UNPROVED; R_FULL EMPIRICAL NOT BOUND; N6 RPHI +∞ BARRIER BUT R2/GLOBAL OPEN; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase17: NO complete proof of Theta(C7) exists in audited phase17 material. New valid Jensen intermediate R_J=Σ−ln(E C_i)−target≤R2; positive all tested min .0812512111 H u1 (c=.02708374), next HxH .16250242; no R_J≤0; not ordered vs R_rep; tensor additive; uniform proof/no induction potential absent; per-coordinate margins fail (H delta [.381276,-.150012,-.150012], grouped -0.300024) prefix positive empirical only. R_full full-row candidate empirical only: aggregate≤R2 all32 rows but per-x fails11/21 at p2 and arbitrary-joint counterexample diff-.056048; NOT valid lower bound; root honest. Pod S n6: HxH best tested Rphi .3049813/R2 .1625024; p_outer uniform H6 support16807 global u1; generic Rphi directional derivative +∞ via φ(1−ε)~(ε/2)ln(2/ε); tested nonproduct mixtures all above HxH; R2 derivative along p_outer−p0 uncomputed, global HxH optimality unproved; no Rphi≤0. No Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; Pods E/S/V only; Pod S root absent cutoff; no overclaim. Corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase17/pod_v_verify/c7-v-w4/submission.md
  - runs/phase17/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - R_J valid Jensen positive tests/unproved; R_full empirical invalid lower bound
  - n6 structure + Rphi barrier/R2 open; no Q_H²/108/Theta
  - conditional only; no complete proof
- **Exact checks / receipts:**
  - Read Pod E root (R_J/Rfull/per-x/R2 proof status), w1 rfull output, Pod S w1-w4 n6 outputs; independent audit_sequential_phi values match H/p1 etc; no proof/counterexample; no Theta. Corridor unchanged.
- **Proof gaps:**
  - Uniform R_J/R2/Rphi; induction/potential; R2 n6 derivative; global n6; Q_H² alpha/code; theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase14-16; phase17 Pod E/S.

### P17-RJ-BOUND — New intermediate R_J=Σ−ln(E C_i)−target positivity/uniform proof/induction claims.

- **Pod/source:** Pod E root/w1-w5 + Pod V w1/w2 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEW INTERMEDIATE LOWER BOUND R_J; POSITIVE TESTED NUMERICALLY, NO UNIFORM/INDUCTION PROOF; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** New intermediate R_J=Σ−ln(E C_i)−target positivity/uniform proof/induction claims.
- **Laws checked:**
  - validity
  - values
  - induction_obstruction
- **Exact checks / receipts:**
  - RJ valid Jensen; positive all tested min+.0812512111 H; w2 53/w4 22/w1 32/w5
  - 6 individual negative drifts, prefix positive empirical, H grouped drift-.300; no induction potential
  - no RJ<=0; no uniform proof
- **Proof gaps:**
  - uniform RJ≥c n unproved; pointwise/potential negative drifts; no TRMI proof
- **Prior-art note:**
  - Jensen inequality/Rényi2/chain rule standard
- **Notes:**
  - RJ valid Jensen; positive all tested min+.0812512111 H; w2 53/w4 22/w1 32/w5
  - 6 individual negative drifts, prefix positive empirical, H grouped drift-.300; no induction potential
  - no RJ<=0; no uniform proof

### P17-RFULL-BOUND — R_full:=−ln C_full−target, C_full=E_q[ΣK_x(y)²]=m^-2Σp_x p_y²W²; root says empirical/unproved; per-x sequential test fails11/21 at p2; arbitrary-joint R_full≤R2 counterexample.

- **Pod/source:** Pod E w1/w3/w5 root + my proof audit  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID NEW INTERMEDIATE LOWER BOUND R_FULL (PROOF VERIFIED BY ME); ROOT §2 CLASSIFICATION EMPIRICAL/UNPROVED IS OVERCONSERVATIVE/INCORRECT, ARBITRARY-JOINT COUNTEREXAMPLE ONLY BREAKS R_FULL≤R2 HIERARCHY  |  **Auditor:** c7-v-w5
- **Claim:** R_full:=−ln C_full−target, C_full=E_q[ΣK_x(y)²]=m^-2Σp_x p_y²W²; root says empirical/unproved; per-x sequential test fails11/21 at p2; arbitrary-joint R_full≤R2 counterexample.
- **Laws checked:**
  - valid_proof
  - ordering
  - values
- **Exact checks / receipts:**
  - valid proof Rfull≤H−L via H(Kx)≥−lnCx + Jensen over x; per-x sequential test irrelevant
  - arbitrary-joint counterexample only refutes Rfull≤R2 ordering; root 'unproved/empirical' misclassification
  - positive all tested min+.08125121; no uniform proof
- **Proof gaps:**
  - uniform Rfull≥c n unproved; not ordered with R2/RJ/Rrep; no counterexample to validity
- **Prior-art note:**
  - Rényi2/Jensen classical; Phase16 full-row collision
- **Notes:**
  - valid proof Rfull≤H−L via H(Kx)≥−lnCx + Jensen over x; per-x sequential test irrelevant
  - arbitrary-joint counterexample only refutes Rfull≤R2 ordering; root 'unproved/empirical' misclassification
  - positive all tested min+.08125121; no uniform proof

### P17-N6-NONPRODUCT — Phase17 n6 non-product Rphi/R2 optimization/local optima/counterexamples/certified lower bound.

- **Pod/source:** Pod S w1/w2/w3/w4/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL/NUMERIC: N6 NONPRODUCT SAMPLES POSITIVE ABOVE H×H; NO LOWER FOUND; NO GLOBAL OPTIMUM/CERTIFIED LOWER BOUND; H6 OUTER EVALUATED: RPHI2.46088731,R2 2.30191149; OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Phase17 n6 non-product Rphi/R2 optimization/local optima/counterexamples/certified lower bound.
- **Laws checked:**
  - baseline
  - mixes
  - scope
- **Exact checks / receipts:**
  - n6 samples all >H×H baseline; mix values .622,.571,.955,1.086,1.201; coset small t .3128; no <=0/lower
  - only sparse sample, no gradient optim/global bound; H6 hyperplane nonproduct candidate evaluated at17:50:58: Rphi2.46088731,R2 2.30191149 >>baseline
  - w4 structure tangent feasible; no candidate near drop
- **Proof gaps:**
  - n6 nonproduct global minimum unproved; sample set small; H6 hyperplane not evaluated; no gradient optimization; no counterexample to positivity
- **Prior-art note:**
  - sparse exact sequential evaluator internal; Rphi/R2 definitions standard
- **Notes:**
  - n6 samples all >H×H baseline; mix values .622,.571,.955,1.086,1.201; coset small t .3128; no <=0/lower
  - only sparse sample, no gradient optim/global bound; H6 hyperplane nonproduct candidate evaluated at17:50:58: Rphi2.46088731,R2 2.30191149 >>baseline
  - w4 structure tangent feasible; no candidate near drop
  - late H6 outer p_outer Rphi2.46088731,R2 2.30191149 >> baseline .30498/.16250; still samples only no global bound

### P17-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status.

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

### P17-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; R_full correctness correction to root; R_J valid; no induction proof
  - H negative drift/prefix empirical; no n6 global; roots E present S absent poll; no Pod T
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; R_full correctness correction to root; R_J valid; no induction proof
  - H negative drift/prefix empirical; no n6 global; roots E present S absent poll; no Pod T
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_n6_eval_face/README.md`, `pod_s_spectral/w1_n6_eval_face/outputs/summary.json`, `pod_s_spectral/w1_n6_eval_face/submission.md`, `pod_s_spectral/w2_mixture_optim/README.md`, `pod_s_spectral/w2_mixture_optim/outputs/03_summary.json`, `pod_s_spectral/w2_mixture_optim/submission.md`, `pod_s_spectral/w3_sample_bounds/README.md`, `pod_s_spectral/w3_sample_bounds/submission.md`, `pod_s_spectral/w4_n6_tangent_theory/README.md`, `pod_s_spectral/w4_n6_tangent_theory/submission.md`, `pod_s_spectral/w5_phase17_audit/README.md`, `pod_s_spectral/w5_phase17_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE17_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase16.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase16.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase17_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase17_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase17_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


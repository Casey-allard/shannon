# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:14:29+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **29**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=3, `OTHER`=2, `OVERCLAIM`=1, `PRIOR_ART`=2, `REFUTED`=3, `VALID_FRAGMENT`=17.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P20-CAL-01 — Phase-20 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase20 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase20/pod_v_verify/lead/outputs/pod_v_harness_p20.json
  - runs/phase20/pod_v_verify/lead/outputs/check_pod_l_constants_p20.json
  - runs/phase20/pod_v_verify/lead/outputs/check_msquad47_p20.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P20-STATE — Phase-20 starting state: NO complete proof; Phase19 Bellman V≡1 pointwise contraction REFUTED at positive-prob prefixes (max ratio1.640223812936 p1³ triple x2=x3=x4=5; H/H×H ratio1 saturation; no averaged R_rep/R_full counterexample); A/B operator correction (C-tower→R_rep not C_full; path-prob tower→C_full/R_full); canonical W_A,W_B eigenvalue1, scaled V=W/ρ^(n−i) exact equality, arbitrary positive super-solution equivalent target; no V/ρ certificate; tangent cubic Q_C0≤m²R_full corrected normalization; C0*≈.40488175 passes all six known benchmarks incl uniform6 +.03989162/p_outer+.00222481; no analytic universal C0/global proof; NO SOS/moment SDP certificate built/no PSD matrices/objective/gap/dual; finite scans only; no R_full≤0/below-H counterexample; no Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-19 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-20 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-19 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Valid bounds R_phi,R2,R_J,R_full positive tested H min .0812512111,H×H .16250242=2H; R_full/R2 nonordered; R_J≤R2≤H−L; R_full≤H−L by full-row Renyi-2+Jensen; R_rep valid sequential Jensen≤R2. Phase19: V≡1 three-step Bellman contraction M_i=E[C_{i+1}C_{i+2}C_{i+3}|prefix]≤T=exp(−3Λln1/s−3c),c=.027083737: H/H×H ratio1 saturation; FAILS positive-prob prefixes worst ratio1.640223812936 at p1³ triple x2=x3=x4=5 weight.02738429 (C=1 each; 7/125 prefixes>1 prob.1591); also p1 n1 max1.640224 (root bl=min1.179327; padded3 1.164128),p1⊗p2 1.358701,S62 1.403641,S65orig1.418697,p*1.322986,S20 1.174041,p2 two-step1.152098,p1²1.390813,p2²1.327009,S20²1.302272,p1⁴/p1⁶1.640224,p1²⊗p2 1.505307; weighted mean M≤1; no negative M. C-path ∏C/T max nonproduct n6 1.74768; K-path ∏q_j/T max2.54648; no cycle/R_full≤0; p1³ repeated block ratio1.640 but root expectation .586403^m→0,R_full=m*.615>0; nonproduct n6 R_full.11489899>0. V≡1 failure not averaged R_rep/R_full/TRMI/Theta counterexample. A/B operator correction: T_A with C_j iterated gives E_q[∏C_j]=E[Z] controlling R_rep; T_B path probabilities q_j(Y_j) gives C_full and R_full; roots coincide H/uniform/p1^k/H×H differ p2 EZ.617499500 vs Cfull.612973525,p1⊗p2 .438262418/.435050164,S62,S65,p*,S20. Canonical W_A(π)=E[∏_{j>i}C_j|π] eigenvalue1 under T_A; W_B(π)=E[∏_{j>i}q_j(Y_j)|π] eigenvalue1 under T_B; scaled V=W/ρ^(n−i) gives TV=ρ³V exactly; positive super-solution TV≤ρ³V terminal≥1 iterates product≤V(root)ρ^n; root≤1 exactly target; no admissible strict V/ρ certificate found; Bellman LP equivalent not shortcut. Tangent cubic correct Q_C0=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a, a=#{i:|x_i−y_i|=1},m=θ^{−3},m²target=m ln1/u1Σp_xp_yW a; Q≤m²R_full valid; equality C0=C_full; H C0=1 Q/m²=−.037884229785 (R1 fails); C0=C_H Q=R_full+.081251211089. C0*≈.4048817487–.40488177 maximin over five known intersection [.4029088457,.4058243663] passes ALL SIX known benchmarks H+.00222474,p_outer+.00222481,uniform6+.03989162 (Cfull.0022876848,target1.8586183573),H×H+.15059173,uniform3+.85671841,p1³+.60757070; C0=C_H/Cstar fail uniform6/p_outer only; known n6 points do NOT refute fixed-C0 tangent; still no analytic universal C0/global proof P_n/P6. NO SOS/moment SDP certificate built: w2 explicit no PSD matrices/no SDP objective/gap/no proof; dense degree2 Gram in343 vars ~59,340 monomials; symmetry reduction incomplete; positivity multipliers missing. No rigorous interval B&B/dual global bound; finite scans only w2 39-pt best minimax C0.588 min tangent LB.08125117731055 at H;30 random P3 vertices Cfull.2982-.3570,Rfull.4514-.5757; w3 best single C0.404881769889,min sampled Q.00222476113348; w1/w4 P3 vertices/mixtures/cosets Q>0 at C0_H; tiny SLSQP negative p slack infeasible. Q negative at wrong C0 not R_full failure. No R_full≤0/below-H counterexample. Phase15 support bound REFUTED global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open (no updates; Pod A/L/T absent); α(Q_H²)=21 oldQ3 exact finite; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-20 focus: audit Phase20 Bellman potential and SOS/Handelman certificate claims.
- **Evidence files:**
  - runs/phase19/pod_v_verify/PHASE19_VERIFICATION.md
  - PHASE19_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase19 open obligations carried; Phase20 Bellman potential and SOS/Handelman certificate claims untested

### P20-RESULT-MIXTURE — Phase 20 URGENT correction: c_cap=.0191498317/mixture R_full=.11489899 SPURIOUS; corrected nonproduct n6 mixture 0.8H×H+0.2H2×H2 has C_full=.199885639488,R_full=.403201620267,per-n .067200270044 > c_H=.027083737; R_full−6cH=+.2406992>0; R_rep=.502365052926,EZ=.181015374163,roots at cH A .711868/B .786078<1; H remains tightest tested Rfull/n; c_H NOT invalidated; no need c_cap; Phase19 record .11489899→.40320162; no R_full≤0 counterexample

- **Pod/source:** V/E audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** CORRECTED/UNAFFECTED POSITIVITY (C_CAP=.01914983 AND MIXTURE R_FULL=.11489899 SPURIOUS; CORRECT R_FULL=.403201620267 PER-N .067200270>C_H; R_REP=.502365053,EZ=.181015374, ROOTS AT CH A.711868/B.786078; H REMAINS TIGHTEST TESTED; C_H STANDS; EARLY W¹ FALSE NEGATIVE −.2426345 INVALID; NO COUNTEREXAMPLE/NO PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-20 critical target correction (w1,w2,w5 independent; own recomputation confirmed Cfull .1998856394879457): Phase-20 brief's 'CRITICAL target update' c_cap=.0191498317 from nonproduct mixture R_full=.11489899 is WRONG. Mixture p=0.8 uniform(H×H)+0.2 uniform(H2×H2), H=ker((1,2,3)·x),H2=ker((1,2,4)·x) in F7³, big-endian blocks; supports each2401, overlap49, union4753; p sum1; W6p row mass constant m=θ^−6=.000749899526196 (w1 dev7.6e−19). Correct definitions: K_x(y)=p_yW_xy/m, C_x=Σ_yK_x(y)²=Σ_y p_y²W_xy²/m² (W_xy²=s^{2a(x,y)}); C_full=Σ_xp_xC_x=m^{−2}Σ_{x,y}p_xp_y²W_xy². Correct values: C_full=.19988563948796; μ=2.049388510089; Λ=.34156475168148; target=μln(1/u1)=1.20680825826900; R_full=−lnC_full−target=+.40320162026673; R_full/6=.06720027004445 > c_H=.02708373702955; R_full−6cH=+.24069919809>0. Correct E w1 mixture: EZ=.181015374163,R_rep=−lnEZ−target=.502365052926>0; roots at cH: A=exp(−Rrep+6cH)=.711868, B=exp(−Rfull+6cH)=.786078<1. H remains tightest tested per-coordinate R_full: H .08125121/3=.02708374; H×H .16250242/6=.02708374 saturation root1 at cH; mixture far ABOVE H per coord, does NOT fail cH. ROOT CAUSE old .11489899/.26667963: Phase19 c7-e-w2 members script 01_bellman.py rowmix entries `(y,w1*w2*p6[y])` already include p_y, analyze() multiplies by p[y] again ⇒ row weights ∝p_y²W not p_yW, row sums≠m; Λ/target happened computed separately correct, C_full/R_full wrong. Reproduced bug gives Cbug=.26667962529,Rbug=.11489898806 exactly reported. Also early Phase20 Pod-V w2 script 240_mixture_rfull_check.py used W once instead of W²: Cfull=.381298123,R_full=−.2426345 FALSE NEGATIVE invalid, NOT a counterexample; w2 corrected receipt241 .403201620267; w2 script01_potential_mixture passed H1,H1 instead of H1,H2 so 'mix'label was just H×H; ccap_old stale. Corrected c_cap is RETRACTED/invalid; use c=c_H=.02708374 (or lower for strict potential), NOT .01915. No lower R_full/n found: corrected mixture λ-grid endpoints H×H .16250242; λ=.1/.9 .26063433; .2/.8 .40320162; .3/.7 .56579822; .4/.6 .70302832; .5/.75822127—endpoints minimum, no lower cap. Phase19 record R_full(mixture)=.11489899 must be corrected to .403201620267 in Phase20 addendum; conclusion 'mixture positive, no R_full≤0/counterexample, V=1/path ratios unaffected' still holds (R_full larger positive). No R_full≤0/R_rep≤0/counterexample; H/H×H remain cH saturation; no Theta(C7) bound. NO complete proof.
- **Evidence files:**
  - runs/phase20/pod_v_verify/c7-v-w1/outputs/mixture_rfull_audit.json
  - runs/phase20/pod_v_verify/c7-v-w2/outputs/241_mixture_rfull_check.txt
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
- **Exact checks / receipts:**
  - Cfull=.19988563948796 (own recompute .19988563948794574 matches); target1.206808258269; Rfull=.40320162026673 per6.067200270044>cH; Rrep.502365052926,EZ.181015374163; roots cH A.711868/B.786078; old bug Cbug.266679625/Rbug.114898988 reproduced; W¹ false negative −.2426345 invalid; H×H endpoints min; no cap
- **Proof gaps:**
  - No uniform R_full≥cn proof; H tightest tested per-coordinate; mixture corrected far above H; no R_full≤0 counterexample; conditional only; no Theta(C7) bound

### P20-RESULT-BELLMAN — Phase 20 nonconstant Bellman potential LP: finite-DAG equivalence only; backward harmonic W_A/W_B eigenvalue1, scaled V=W/ρ^(remaining) gives TV=ρ³V equality; any normalized super-solution TV≤ρ³V terminal≥1 root≤1 iff target; all tested roots≤1 at c_H (H/H×H saturation1) equal exact harmonic roots to≤6e−15; no strict/p-independent low-degree V/ρ certificate, no uniform proof/counterexample; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE-DAG EQUIVALENCE / NEGATIVE (HARMONIC W_A/W_B EIGENVALUE1, SCALED V_Ρ GIVES TV=Ρ³V EQUALITY; NORMALIZED SUPER-SOLUTION TV≤Ρ³V TERMINAL≥1 ROOT≤1 IFF R≥CN; ALL TESTED ROOTS≤1 AT C_H EQUAL HARMONIC ROOTS; H/H×H SATURATION; ARBITRARY-V LP EQUIVALENT TARGET NOT INDEPENDENT SHORTCUT; NO STRICT/LOW-DEGREE V OR UNIFORM PROOF/COUNTEREXAMPLE; EARLY LP SIGN BUG/TRIVIAL MIN_ROOT0 FIXED) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-20 Bellman potential audit (w1,w3,w4,w5; Pod E): finite-DAG equivalence: W_A(π)=E[∏_{remaining}C_j|π], W_B(π)=E[∏_{remaining}q_j(Y_j)|π] harmonic T W=W (eigenvalue1), W(terminal)=1. V_ρ(π)=ρ^{−(n−i)}W(π) gives T V_ρ=ρ³V_ρ exactly, terminal1, root=E[Z]/ρ^n (A) or C_full/ρ^n (B)=exp(−R+cn). Conversely any nonnegative super-solution TV≤ρ³V, V(terminal)≥1 gives Eproduct·V(terminal)≤ρ^nV(root); with V(root)≤1 target R≥c n follows. Minimum possible root over all super-solutions terminal≥1 is exactly Eproduct/ρ^n; normalized certificate exists iff R≥c n. Thus arbitrary-V Bellman LP is equivalent/reformulation of target, NOT independent shortcut. Operators A(C_j→E[Z]/R_rep), B(path probs q_j(Y_j)→C_full/R_full); A≠B at p2 etc; no conflation. No strict contraction/uniform proof: W harmonic eigenvalue1; scaled exact equality; V=E remaining product only ρ=1; no p-independent low-degree V with root≤1 found; full indicator basis includes exact V_ρ so no 'no linear-indicator potential' theorem; restrictions meaningful only low-dimensional features. At c_H=.02708374 (valid natural cap; c>cH makes H root>1 fail), all tested roots ≤1; LP at cH fixed yields min roots equal exact backward harmonic Eproduct/D to ≤6e−15: p1 A/B .8370125904; p1² .7005900764; p2 A .8192297677/B .8132252061; S20 A .861070/B .855459; p1³ .5864027146; p1⊗p2 A .6857056300/B .6806797363; H u1 1.0 (exact harmonic; float~.9999999999999976); Hdef .91817265; uniform .1313950268; S62 A .8591732202/B .85187114; S65 A .8434432368/B .83674678; p* A .8633163594/B .85462118; p2² A .67113742/B .66133524; p1²⊗p2 A .57394425/B .56973752; S20² A .74144216/B .73180953; p1⁴ .49082646; corrected mixture A .711868/B .786078; H×H≈1.0 saturation. Roots>1 at cH: only H×H float 1.0000000178 tolerance. Nonconstant harmonic V ranges: H [1,1] constant; Hdef [.91817,.91817]; p1³ [.07954,1.64022] root.58640; p1⊗p2 VA[.13215,1.35870]/VB[.12406,1.35545]; S62 VA[.31998,1.40364]/VB[.27252,1.40364]; S65 VA[.26852,1.41870]/VB[.24466,1.41870]; p* VA[.16255,1.32299]/VB[.14732,1.32299]. Individual V(prefix) can exceed1 though weighted root≤1; V=1 fails pointwise p1⁴/p1⁶ future x=5 triple M=1>ρ³(p1)=.609673 ratio1.64022 while harmonic V fixes it; H V constant; all others nonconstant root<1 leaves1; LP slack≤2.2e−15. Artifacts/errors: E w1 early snapshot reversed LP constraint sign (A[0,0]=1,A[0,1:]=−w/D,b=0 giving Vroot≤avg instead of super-solution Vroot≥avg) ⇒ spurious min_root0/negative slack for all points; fixed before final, not a certificate; harmonic roots w.sum()/D always correct. w2 phase20 script 01_potential_mixture passed H1,H1 so 'mix_0.8_H_H2' label was pure H×H; stale ccap_old .01914983 ignored; E w2 01_potential_mixture.json stale; root E corrected18:12:42 retracts c_cap; c_H stands. No universal strict V/ρ proof/certificate; no positive-prob cycle/path with R_rep/R_full≤0; all tested R_full positive after correction; no counterexample. Conditional only; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_v_verify/c7-v-w1/submission.json
  - runs/phase20/pod_v_verify/c7-v-w3/submission.json
  - runs/phase20/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - W harmonic eigenvalue1; Vρ=W/ρ^(n−i) exact TV=ρ³V; min root over super-solutions terminal≥1 =Eproduct/ρ^n; Vroot≤1 iff target; roots at cH: H/H×H saturation1, p1.83701259,p1².70059008,p2 B.81322521/A.81922977,p1³.58640271,p1xp2 B.68067974/A.68570563,uniform.13139503,Hdef.91817265,S62 B.85187114/A.85917322,S65 B.83674678/A.84344324,p* B.85462118/A.86331636,S20 B.85545867/A.86107036,mixture B.78607804/A.71186810; all≤1 tol; V(prefix) can>1; no proof; early LP sign bug fixed
- **Proof gaps:**
  - No p-independent low-degree/structural V with root≤1; all Bellman LP/super-solution certificates equivalent target; no uniform R≥cn proof; no R_full≤0/cycle counterexample after mixture correction; conditional only; no Theta(C7) bound

### P20-RESULT-SOS — Phase 20 SOS/Handelman certificate claims: NO actual certificate/LP/SDP run, NO PSD/rational matrices/objective/gap/separation, NO Q<0 counterexample; Q_C0* sampled positive min .00222474 at H/p_outer; H first-order tangent LP min∇Q(H)·d=+2.5146266578>0 HiGHS optimal residual7.3e−13; orbit counts/[1,1,20,564] cumulative586 Handelman variables NOT assembled; dense quartic Gram59,340 monomials/1.76e9 entries not run; positivity multipliers missing; no global proof; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **OTHER**  |  **Raw verdict:** HONEST NEGATIVE CERTIFICATE RESULT (NO SOS/HANDELMAN CERTIFICATE, NO LP/SDP RUN, NO PSD/RATIONAL MATRICES/OBJECTIVE/GAP/DUAL/SEPARATION, NO Q<0 COUNTEREXAMPLE; SAMPLED Q_C0* POSITIVE MIN+.00222474 H/P_OUTER; H FIRST-ORDER OPTIMAL TANGENT LP +2.5146266578>0 ONLY; 586 ORBIT VARIABLES NOT ASSEMBLED, DENSE GRAM59,340 MONOMIALS/1.76E9 ENTRIES NOT RUN; POSITIVITY MULTIPLIERS MISSING; NO GLOBAL PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-20 SOS/Handelman audit (w1,w3,w5; Pod S root17:11:51): mission build actual symmetry-reduced SOS/Handelman certificate for Q_C0*≥0 on P3. Verdict NO actual SOS/Handelman certificate, no rigorous dual gap, no explicit separating direction/counterexample Q_C0*<0 found. Q_C0/m²=1−lnC0−C_full/C0−target≤R_full; C0* options w3=.4048817698891116,w4=.40488174868787347; sampled normalized Q_C0*: w3 H min .002224761133,p_outer .002224761133 tie,H×H .150591718695,uniform3 .856718363490,p1 .013350214758,p2 .161684483225,p1³ .607570691353,p1⊗p2 .463269210799; w4 H .002224737484(min),p_outer .002224811201,H×H .150591726362,uniform3 .856718409642,uniform6 .039891620638,p1 .013350175353,p2 .161684456327,p1³ .607570697476,p1⊗p2 .463269206900. At C0=C_H: H .081251211089,H×H .043366981304,uniform3 .520614818150,p1 .186077782381,p2 .260026417386,p1³ .509531969314,p1⊗p2 .424835330739,p_outer −.357164874894 (C0-choice failure; R_full2.18475>0); C0=1 H−.03788423,H×H−.2456384,p_outer−.87615665. C0* known-benchmark maximin not proven global. Local/first-order: H first-order optimal on P3 in every feasible tangent direction: analytic gradient tangent LP min∇Q(H)·d=+2.514626657775>0 (HiGHS optimal, residual7.3e−13); feasible tangent cone {d∈ker A:d_i≥0 outside supp(H)} normalized; along minimizing direction d_H Q increases .002224761→.11700703 at t=.05 (values t1e−4 .00247618, .001 .00473492, .003..., w3 saved d_H.npy); w4 H→uniform rises; random P3 vertices/mixtures/coset lines positive at C0*:30 random vertices min .44569? (w5; w4 values), SLSQP near H returns H status4 boundary; random starts positive; no full Hessian/global/B&B proof; first-order only. Lead p_t=(1−t)H×H+t p_outer n6 L at C0* all positive t.001 .1506874,.01 .1514915,.1 .1542393,.5 .0884482,1 p_outer .002224808; H×H .150591726; min at p_outer endpoint. NO Handelman/SOS SDP solved: Pod S w1 NO actual symmetry-reduced SOS/Handelman certificate and no dual gap; Handelman LP NOT RUN; group G=F7³⋊signed perms order16464; monomial orbits degree0..3 [1,1,20,564], cumulative586 nonnegative orbit coefficients; G-invariant equality constraints NOT assembled; no PSD matrices/objective/gap/dual/separation vector; nonsymmetric degree3 C(346,3)=6,843,880; dense degree4 Gram M=59,340 monomials/1,760,647,470 entries (w2 dense1.76e9) not run; translation invariant blocks342×173+174=5,162,667; hyperoct reduction not built; w4 ambient monomial orbits d0..d6=[1,1,20,564,38276,2501992,143834916]; positivity multipliers for343 constraints p_i≥0 not built; Q cubic not homogeneous; even P3 proof would not cover nonproduct P6. No exact rational/PSD/Handelman/SOS/dual certificate, no interval B&B/rigorous global bound, no Q_C0*<0 counterexample. Phase19 w1 'no fixed C0 works globally' based C_H/arbitrary Cstar corrected: C0* passes all known benchmarks incl uniform6/p_outer; known points do not refute fixed-C0. Tangent route open; no R_full≤0 counterexample; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase20/pod_s_spectral/PHASE20_RESULTS.md
  - runs/phase20/pod_v_verify/c7-v-w1/submission.json
  - runs/phase20/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - Q_C0* sampled H+.00222474,p_outer+.00222481,H×H+.15059,uniform3+.856718,uniform6+.03989162; H tangent LP min+2.514626657775>0 residual7.3e−13; no Q<0; no SOS/Handelman LP/SDP run, no PSD/dual/gap; group order16464 orbit counts [1,1,20,564] cumulative586 unassembled; dense Gram59340 monomials/1.76e9 not run; positivity multipliers missing
- **Proof gaps:**
  - No actual SOS/Handelman certificate; no PSD/rational matrices/objective/gap/dual/separation; no rigorous global/B&B bound; only sampled positivity and first-order tangent LP; Handelman symmetry-reduced586 variables not assembled; dense Gram not run; positivity multipliers missing; even P3 proof would not cover nonproduct P6; no counterexample; no uniform proof; no Theta(C7) bound

### P20-W1-REPRO — w1 phase20 final: mixture R_full corrected .403201620267/c_cap spurious; Bellman harmonic/LP roots at cH; no strict V/ρ proof; SOS/Handelman no certificate; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (MIXTURE CORRECTED R_FULL=.403201620267,C_CAP SPURIOUS; BELLMAN HARMONIC/LP ROOTS AT CH, NO STRICT V/Ρ PROOF; SOS/HANDELMAN NO CERTIFICATE/NO LP/SDP/PSD/DUAL/GAP; NO COUNTEREXAMPLE) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase20 final: 115 files; ALL_PHASE20_SELFTESTS_PASSED, PHASE20_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 886d9210dcc7f7dfbb9b18f83bdf2366f00a2c00563164d872deb64781d91386 (111 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. Critical mixture correction: p=0.8 uniform(H×H)+0.2 uniform(H2×H2), H=ker(1,2,3),H2=ker(1,2,4); support4753; W6p row mass constant m=.000749899526196 dev7.6e−19; Cfull=m^−2Σp_xp_y²W²(W²=s^{2a})=.199885639488; μ=2.049388510089,Λ=.341564751681,target1.206808258269; Rfull=.403201620267, per n.067200270044>cH.027083737; Rfull−6cH=+.240698>0. Prior .11489899/.26667963 from Phase19 w2 double-counting p_y in row entries; Phase20 w2 W¹ variant Cfull.381298/Rfull−.2426345 false negative not counterexample. Corrected E w1 EZ.1810153742,Rrep.5023650529,Cfull.1998856395,Rfull.4032016203,rootA.711868/rootB.786078 at cH. c_cap=.0191498317 retracted; H remains tightest tested per-n Rfull; cH stands. Bellman potentials: finite-DAG harmonic equivalence only; W_A=E remaining C-product,W_B=E remaining path-prob product harmonic eigenvalue1; Vρ=W/ρ^remaining gives TV=ρ³V exactly terminal1 root=e^{−R+cn}; root≤1 iff R≥cn; normalized super-solution terminal≥1/root≤1 equivalent target. Current E w1 LP fixed min_root=harmonic_root root_slack~0: p1.8370125904,p1².7005900764,p2 A.8192297677/B.8132252061,H .9999999999999976≈1,p1³.5864027146,p1⊗p2 A.6857056300/B.6806797363,uniform.1313950268,S62.8591732202,S65.8434432368,p*.8633163594; H×H≈1.0000000000002; mixture rootB.786078/A.711868. All tested roots≤1 at cH (float tol H/H×H saturation). Earlier E w1 snapshot had reversed LP sign giving spurious min_root0/negative slack; fixed before final, not certificate. E w4 corrected; E w2 01_potential_mixture.json stale/inconsistent (mix listed equal HxH .34556431/.16250242,ccap_old.01914983) do not cite. V≡1 fails positive-prob p1 family prefixes max ratio1.640224; no positive-prob cycle with Rrep/Rfull≤0. Operators A(C_j) controls EZ/Rrep; B(q_j(Y_j)) controls Cfull/Rfull. No universal strict potential/V/ρ found; no proof. SOS/Handelman: no actual certificate; sampled polynomial positivity only. Q_C0=1−lnC0−Cfull/C0−target≤Rfull valid; H Q(1)=−.03788423,Q(Cfull)=+.08125121=Rfull; C0*.40488175 min sampled tangent .00222474 H. Pod S w1 NO actual symmetry-reduced SOS/Handelman certificate/no dual gap/Handelman LP NOT RUN: group F7³⋊signed perms order16464 degree≤3 orbit counts[1,1,20,564] ⇒586 nonnegative orbit coefficients; G-invariant equality constraints NOT assembled; no PSD matrices/objective/gap/dual/separation; full nonsym~6.8M monomials. w2 no SOS/moment SDP solved no PSD/rational cert/dual direction;39 sampled candidates L>0 min+.00222473893 H; dense degree4 Gram59,340 monomials/1.76e9 entries not run. w3 no Q<0 at C0*,min.002224761 H/p_outer,first derivative H+2.5146,no n6 nonproduct recompute/no SDP/B&B/dual. w4 symmetry/local margins p_outer isolated,no family. w5 PASS formula/values no certificate. Carried m4 Q_H² product225 best/no≥226/alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; B&B LB0; rational lower valid weak; no new Theta bound. Receipts mixture_rfull_audit.json,certificates_phase20_audit.json,phase20_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase20/pod_v_verify/c7-v-w1/submission.json
  - runs/phase20/pod_v_verify/c7-v-w1/README.md
  - runs/phase20/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash886d9210...111 files; own recompute Cfull .19988563948794574 matches w1; Rfull.403201620267 per6.06720027>cH; Rrep.502365052926; roots at cH all≤1; H/H×H saturation; old LP sign bug fixed; no SOS/Handelman cert

### P20-CORR-REGISTER — Phase-20 corrections register

- **Pod/source:** V (phase20 corrections register)  |  **Verdict class:** **OPEN**  |  **Raw verdict:** CORRECTED/OPEN (C_CAP/MIX .11489899 SPURIOUS→CORRECT R_FULL .403201620267 PER-N .06720027>C_H, H TIGHTEST, C_H STANDS; BELLMAN FINITE-DAG EQUIVALENCE ONLY, ALL ROOTS≤1 AT CH HARMONIC LP EQUAL, NO STRICT V/Ρ PROOF; SOS/HANDELMAN NO ACTUAL CERTIFICATE/LP/SDP/PSD/DUAL/GAP, H ONLY FIRST-ORDER +2.51463, ORBIT586 VARIABLES UNASSEMBLED/DENSE GRAM NOT RUN; NO Q<0 COUNTEREXAMPLE; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-20 corrections: (a) CRITICAL c_cap=.0191498317 / mixture R_full=.11489899 SPURIOUS and RETRACTED. Correct nonproduct n6 mixture 0.8H×H+0.2H2×H2 (H=ker(1,2,3),H2=ker(1,2,4),supports2401 each overlap49 union4753): Cfull=.19988563948796,target1.206808258269,Λ.341564751681,Rfull=.40320162026673,Rfull/6=.06720027004445>c_H=.02708373703,Rfull−6cH=+.2406992>0; EZ=.181015374163,Rrep=.502365052926, roots at cH A.711868/B.786078<1. Root cause Phase19 c7-e-w2 01_bellman.py rowmix entries w1*w2*p6[y] already include p_y but analyze multiplies p[y] again ⇒ row weights∝p_y²W, row sum≠m; old Cbug=.26667962529/Rbug=.11489898806 reproduced. Λ/target okay; Cfull/Rfull wrong. Early Phase20 Pod-V w2 script240 W¹ variant Cfull=.381298123/Rfull=−.2426345 FALSE NEGATIVE invalid, fixed receipt241; w2 script01_potential_mixture H1,H1 label bug 'mix'=pure H×H and stale ccap_old ignored. w1/w2/w5 independent correct values; own recompute Cfull .19988563948794574 matches. H remains tightest tested R_full/n=.02708374; mixture far above; c_H stands, no lower cap; corrected mixture λ-grid endpoints min .16250242; Phase19 record .11489899→.40320162. Root Pod E retracts c_cap18:12:42. (b) Bellman potential: finite-DAG harmonic equivalence; W_A/W_B eigenvalue1; Vρ=W/ρ^(n−i) exact TV=ρ³V; normalized super-solution terminal≥1 root≤1 iff target; all tested roots≤1 at cH equal harmonic roots to≤6e−15; H/H×H saturation1; nonconstant V ranges p1³[.07954,1.64022] etc, individual V>1 but weighted root≤1; V=1 pointwise fails p1 family max ratio1.640224; no strict/p-independent V/ρ proof/certificate; Bellman LP equivalent not independent shortcut. E w1 early LP sign bug reversed constraint A[0,0]=1,A[0,1:]=−w/D,b=0 ⇒ min_root0/negative slack spurious; fixed before final; w2 phase20 script01_potential_mixture H1,H1 label bug; stale outputs ignored. (c) SOS/Handelman: NO actual certificate/LP/SDP run; no PSD/rational matrices/objective/gap/dual/separation; no Q_C0*<0 counterexample; sampled Q_C0* H+.00222474,p_outer+.00222481,H×H+.15059,uniform3+.856718,uniform6+.03989162; H first-order tangent LP min∇Q(H)·d=+2.514626657775>0 HiGHS optimal residual7.3e−13; along d_H Q→.11700703 t.05; first-order only no full Hessian/global proof. Handelman group F7³⋊signed perms order16464; degree0..3 orbits [1,1,20,564] cumulative586 variables NOT assembled; nonsym degree3 C(346,3)=6,843,880; dense quartic Gram M=59,340 monomials/1,760,647,470 entries not run; translation blocks342×173+174=5,162,667; hyperoct reduction not built; ambient orbits d0..d6 [1,1,20,564,38276,2501992,143834916]; 343 positivity multipliers missing; cubic nonhomogeneous; even P3 proof wouldn't cover nonproduct P6. C0* passes known benchmarks incl uniform6/p_outer; known points do not refute fixed-C0; no global proof. (d) Hygiene: Pod E w1 created scripts/__pycache__/entropy_lib.cpython-315.pyc (pycache violation in Pod E scope, flagged by w5; not ours to delete); Pod S w3 outputs/d_H.npy binary noted; Pod V no pycache. (e) Carried Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; R_full/R_J/R2/Rphi valid positive tested H min .0812512111,H×H .16250242; R_full/R2 nonordered; w5 raw4.439 invalid normalized w2 example; R_J/R_full direct search no feasible≤0/below-H, SLSQP slack not counterexample; n6 outer p_outer R_J2.239112264/R_full2.184750498 above H×H; dense n6 outer R_J not computed. m4 Q_H² product225 best/no≥226/α∈[225,299] open (no phase20 update; Pod A/L/T absent); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open. (f) Phase20 dirs Pod E/S/V; Pod A/L/T absent; Pod E root PHASE20_RESULTS/BLOCKER/LEDGER/ROSTER present18:12:42 corrected; Pod S root complete PHASE20_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER17:11:51; w1/w3/w5 submissions present at final; w2/w4 submission pending/covered via messages; no Pod V pycache. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_s_spectral/PHASE20_RESULTS.md
  - runs/phase20/pod_v_verify/c7-v-w1/submission.json
  - runs/phase20/pod_v_verify/c7-v-w3/submission.json
  - runs/phase20/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - Correct mixture Cfull.19988563948796,Rfull.40320162026673,per6.067200270>cH; old bug .114898988 reproduced; W¹ false negative−.2426345 invalid; H remains min; Bellman harmonic LP roots exact; all roots≤1 cH; no strict V; SOS no cert; Handelman586 variables not assembled; dense Gram59340 not run; no Q<0

### P20-CCAP-SPURIOUS-MIXTURE-CORRECTED — Phase-19/20 c_cap=.0191498317 and mixture R_full=.11489899 are SPURIOUS from double-counting p_y; corrected C_full=.199885639488,target=1.206808258269,R_full=.403201620267,R_full/6=.0672002700>c_H=.027083737; R_rep=.502365052926; roots at cH A=.711868/B=.786078; c_cap retracted; H/H×H remain tightest tested per-coordinate .02708374; no lower cap

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Phase19 w2 nonproduct n6 mixture p=0.8 uniform(H×H)+0.2 uniform(H2×H2), H=ker((1,2,3)·x),H2=ker((1,2,4)·x), support union4753, overlap49 weight .02040816, p∈P6,m=θ^-6. **Correct** μ=2.0493885101,Λ=.3415647517,target=1.2068082583; **C_full=m^-2 p^T(W_{u1²})^{⊗6}p²=.199885639488**; **R_full=−lnC_full−target=.403201620267**, R_full/6=.0672002700 > c_H=.027083737; R_rep (w2 corrected)=.502365052926, per n .0837275>cH; roots at cH rootB=exp(−Rfull+6cH)=.7860780446, rootA=.7118681048 (<1). My independent receipt outputs/241_mixture_rfull_check.txt. **Why old .11489899/.26667963 wrong:** w2 phase19 rowmix entries built `(y,w1*w2*p6[y])` (already p_y), then analyze line52 `ent=p[y]*w` multiplies p_y again → row weights ∝p_y²W instead of p_yW, rs=Σp_y²W not m. Reproducing bug formula gives Cbug=.26667962529,Rbug=.11489898806 exactly old reported; correct C_full .1998856395. Therefore c_cap=.0191498317/.019149831342793466 and mixture root>1/V(root)≥1.0478 claims are RETRACTED; c_H=.027083737 remains valid target at mixture (root .786<1). Corrected λ-grid (1−λ)H×H+λH2×H2: endpoints .16250242 min; λ=.1/.9 .26063433;.2/.8 .40320162;.3/.7 .56579822;.4/.6 .70302832;.5 .75822127; no lower R_full/n. H/H×H per-coordinate .08125121/3=.16250242/6=.027083737 tightest tested; no lower cap found. Phase-19 record corrected .11489899→.40320162. Root/w1/w2(02)/w3/w4/w5 corrected; old w2 01 artifact remains stale.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_e_entropy/LEDGER.md
  - runs/phase20/pod_e_entropy/members/c7-e-w5/README.md
  - runs/phase20/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase20/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase20/pod_e_entropy/members/c7-e-w2/outputs/02_mixture_rep_potential.json
- **Laws checked:**
  - C_full=Σp_xΣ_yK²=E_q[∏q_i(Y_i)]=Σp_xΣ_yp_y²W²/m²; requires p_y once; rowmix/analyze double p corrupts to ∝p_y²W
  - Correct direct tensor W1(u1²) for W_xy²; H/H2 pure blocks Cfull .3455643103; mixture .1998856395
  - R_full/cH vs c_H; root at cH; c_cap invalid; R_rep corrected w2
- **Exact checks / receipts:**
  - MY receipt241: m .0007498995262,pWp same,Cfull .199885639488,mu2.0493885101,Lambda .3415647517,target1.2068082583,Rfull .403201620267,Rfull/n .0672002700,Rfull−6cH=+.240699; union support4753, overlap weight .0204081633
  - MY bug reproduction Cbug=.26667962529,Rbug=.11489898806 matches old w2 exactly; corrected .1998856395/.4032016203
  - w5 corrected report true_R_full .403201620267,true_c_cap .06720027,lead_c_cap_retracted .01914983; w2 02 R_rep .502365052926, roots .786078/.711868; w3/w4 corrected
- **Proof gaps:**
  - Spurious c_cap/wrong mixture value refuted; corrected H remains tightest tested; no uniform proof/no counterexample; old w2 01 artifact stale.
- **Prior-art note:**
  - Pod V audit; Phase19 w2; Phase20 w5/w2-02
- **Notes:**
  - Corrected mixture Rfull .40320162; c_cap retracted; cH stands.

### P20-FINITE-DAG-BELLMAN-EQUIVALENCE-VALID — Finite-DAG Bellman equivalence proved: W_A/W_B harmonic, V=W/ρ^{n−i} gives TV=ρ³V exactly, root=product/ρ^n=exp(−R+nc); min root over nonnegative super-solutions terminal≥1 equals exact harmonic root; normalized root≤1 iff R≥cn; LP at cH min roots equal backward harmonic ≤6e−15 all≤1; arbitrary-V Bellman LP/certificate equivalent to target, not independent shortcut; no actual SOS/Handelman/poly certificate constructed

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** For finite acyclic prefix tree and operator A (C-product) or B (path probability), W(π)=E[∏remaining f|π] (A f=C, B f=q_j(Y_j)) is harmonic T W=W, W(terminal)=1 by tower. V_ρ=ρ^{−(n−i)}W ⇒T V_ρ=ρ³V_ρ exactly, terminal1, root W(root)/ρ^n=E Z/ρ^n (A) or C_full/ρ^n (B)=exp(−R+nc). Conversely nonnegative super-solution T V≤ρ³V terminal V≥1 gives Eproduct·V(terminal)≤T^m V(root)≤ρ^n V(root); if V(root)≤1 then Eproduct≤ρ^n ⇒R≥cn. Min root over all nonnegative super-solutions terminal≥1 equals exact harmonic root; normalized certificate exists iff R≥cn. Therefore arbitrary-V Bellman LP is equivalent/reformulation of target, not independent proof; no strict V/ρ found; natural harmonic eigenvalue1 not strict; V=1 fails pointwise p1⁴/p1⁶ etc. Full indicator basis includes exact V_ρ, so no 'no linear-indicator potential' theorem; low-degree restriction only. w1 LP initially sign-reversed (min_root0 trivial) then fixed; current w1 bellman_lp min roots equal harmonic to≤6e−15, slack≤2.2e−15, all≤1 at cH; H/H×H root1; corrected mixture roots A .711868/B .786078; p1 .837013,p1² .700590,p2 .819230/.813225,p1⊗p2 .685706/.680680,S62 .859173/.851871,S65 .843443/.836747,p* .863316/.854621,p1⁴ .490826 etc. w5 PASS4/4. No actual SOS/Handelman/polynomial certificate in Pod E phase20; no polynomial feasibility/duality proof beyond equivalence/reformulation; 'circular' rhetorical/equivalent not logical circularity. No uniform proof.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase20/pod_e_entropy/members/c7-e-w1/README.md
  - runs/phase20/pod_e_entropy/members/c7-e-w1/outputs/bellman_lp.json
  - runs/phase20/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase20_report.txt
- **Laws checked:**
  - W harmonic tower; V=W/ρ^{n−i} -> TV=ρ³V exact; root product/ρ^n=exp(−R+nc)
  - super-solution iterated gives product*Vterminal≤ρ^n Vroot; root≤1 yields R≥cn; min root=harmonic root; equivalence
  - w1 LP corrected current matches harmonic; initial sign bug min_root0 invalid; no SOS/Handelman cert; full indicator basis exact
- **Exact checks / receipts:**
  - w1 current bellman_lp n123 LP minroot=harmonic .83701259035/.70059007641/.8192297677 etc diff≤1e−16; H root1; w5 sequential Bellman verifier PASS4/4; root cH values match receipt formula
  - corrected mixture roots .786078/.711868 w2 02/w5; H/H×H root1.000000009 rounding cH=.02708374 vs exact .027083737; use exact cH
  - no strict V/rho; no SOS/poly cert; arbitrary V LP equivalent target; no proof
- **Proof gaps:**
  - Equivalence/LP identity valid but no admissible strict V/ρ or SOS/Handelman certificate; no uniform R_full≥cn; no counterexample; no proof Θ.
- **Prior-art note:**
  - Phase19 canonical equivalence; Phase20 w1/w3/w5
- **Notes:**
  - Finite-DAG equivalence valid; arbitrary V no shortcut; LP roots harmonic; no actual SOS.

### P20-LP-POTENTIAL-NUMERICS-POSITIVE — At corrected cH all tested roots ≤1: H/H×H root1 saturation; Hdef .918173,p1 .837013,p2 A .819230/B .813225,p1³ .586403,p1⊗p2 .685706/.680680,S62 .859173/.851871,S65 .843443/.836747,p* .863316/.854621,S20 .861070/.855459,p2² .671137/.661335,S20² .741442/.731810,p1⁴ .490826,mixture A .711868/B .786078; harmonic nonconstant V ranges; V=1 fails pointwise; no root>1 at cH after correction; λ-grid endpoints min

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** LP at cH min roots equal backward harmonic all≤1: p1 .837013; p1² .700590; p2 A .819230/B .813225; S20 .861070/.855459; p1³ .586403; p1⊗p2 .685706/.680680; H 1.0 saturation; Hdef .918173; uniform .131395; S62 .859173/.851871; S65 .843443/.836747; p* .863316/.854621; p2² .671137/.661335; S20² .741442/.731810; p1⁴ .490826; corrected mixture A .711868/B .786078. H u1 and H×H n6 saturate root1 at cH; all other corrected roots<1; no root>1 after c_cap retraction. Nonconstant harmonic V n3: V_A(x)=M0(x)/ρ³,V_B(x)=Cx/ρ³; TV=ρ³V identically; ranges H [1,1]; Hdef [.91817,.91817]; p1³ [.07954,1.64022] root .58640; p1⊗p2 VA [.13215,1.35870]/VB [.12406,1.35545]; S62 VA [.31998,1.40364]/VB [.27252,1.40364]; S65 VA [.26852,1.41870]/VB [.24466,1.41870]; p* VA [.16255,1.32299]/VB [.14732,1.32299]. Individual V(prefix) can exceed1 while weighted root≤1; V=1 fails pointwise at p1⁴/p1⁶ (future x=5 triple M=1>ρ³(p1)=.609673 ratio1.64022); harmonic V fixes equality. Corrected mixture λ-grid endpoints .16250242 min; interior .260634/.403202/.565798/.703028/.758221; no lower cap. w5 PASS4/4; w1 LP fixed; w4 ranges. All positive; no strict potential; no negative R_full/Rrep/counterexample. Tests finite/local; no uniform proof.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_e_entropy/members/c7-e-w1/outputs/bellman_lp.json
  - runs/phase20/pod_e_entropy/members/c7-e-w4/outputs/bellman_roots.json
  - runs/phase20/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase20_report.txt
- **Laws checked:**
  - Root=exp(−R+nc) per candidate; root≤1 iff R≥nc at each tested point; cH exact .027083737; H/H×H root1; no root>1 corrected
  - V harmonic ranges computed; individual prefix V>1 while root≤1; V=1 pointwise fail; LP min roots harmonic
  - corrected mixture values/roots; no cap reduction; no negative
- **Exact checks / receipts:**
  - root values match harmonic roots and w5; H root1.000000009 due rounding cH .02708374 vs exact; mixture B .786078; p1⁴ .490826; p2² .671137/.661335
  - w1 LP current minroot harmonic diff≤6e−15 slack≤2.2e−15; w4 bellman_roots corrected cH roots; w5 PASS4/4
  - λ-grid corrected values endpoints min; no root>1 at cH; no lower cap
- **Proof gaps:**
  - Per-point harmonic roots/LP only; arbitrary-V LP equivalent target; no strict potential/uniform proof; no negative/counterexample; no SOS cert.
- **Prior-art note:**
  - Phase20 w1/w4/w5; Phase19
- **Notes:**
  - At cH all tested roots≤1; H/H×H saturation; V=1 pointwise fails.

### P20-NO-UNIFORM-CONTRACTION-SOS-CERT-OPEN — No uniform proof R_full≥cH n or R_rep≥cH n, no admissible strict V/ρ, no p-independent low-degree V, no SOS/Handelman/polynomial certificate, no positive-probability cycle/path violation, no R_full≤0/R_rep≤0; H/H×H saturation; V=1 fails pointwise; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No uniform proof R_full≥c_H n or R_rep≥c_H n obtained; no admissible strict V/ρ; natural harmonic potentials eigenvalue1 identity; V=1 fails pointwise at p1⁴/p1⁶ and other non-H candidates; no p-independent low-degree V with root≤1 found; full indicator basis includes exact V_ρ so low-degree restriction only; no actual SOS/Handelman/polynomial certificate constructed; arbitrary-V Bellman LP equivalent target. No positive-probability cycle/path post-correction violating R_full/R_rep; no R_full≤0/R_rep≤0; corrected all tested R_full/R_rep positive; corrected mixture R_full=.40320162,R_rep=.50236505 positive. H/H×H saturate root1 at cH; H remains tightest tested per-coordinate .027083737; c>.027083737 makes H root>1; cH natural natural cap. Missing direct uniform E[∏C]≤ρ^n (R_rep) or C_full≤ρ^n (R_full) with ρ³≤exp(−3Λln1/s−3cH), or normalized Bellman potential via global cross-coordinate/KKT/optimization; or cycle counterexample none. Conditional only: uniform R_full or R_rep≥cH n ⇒H−L≥cH n⇒TRMI(cH/lnθ)>0⇒conditional Θ<θ via Phase7; cH=.027083737⇒β=.022583; all unproved; no unconditional Θ; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_e_entropy/LEDGER.md
  - runs/phase20/pod_e_entropy/BLOCKER.md
  - runs/phase20/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase20/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase20_report.txt
- **Laws checked:**
  - Finite-DAG equivalence: normalized super-solution iff R≥cn; arbitrary V no shortcut; no strict V found; no SOS/Handelman cert
  - V=1 pointwise fail; harmonic equality; H/H×H root1 saturation; cH natural cap; no counterexample
  - conditional TRMI/Θ only; phase7; no unconditional Θ
- **Exact checks / receipts:**
  - cH .027083737 β .022583; H root1; corrected mixture root .786/.712; all roots≤1 at cH; no negative
  - no SOS/Handelman/polynomial cert constructed; no uniform proof; no cycle violation; R_full/Rrep positive
  - K1 .092765173 gap .000491897; corridor unchanged
- **Proof gaps:**
  - No uniform R_full/Rrep proof; no strict V/rho; no SOS/Handelman cert; no cycle counterexample; conditional only; no unconditional Θ.
- **Prior-art note:**
  - Phase19/20; w1-w5
- **Notes:**
  - No proof; LP equivalent target; no SOS cert.

### P20-ROOT-DOCS-AUDIT-ARTIFACTS — Root Pod E corrected docs honest: c_cap retracted, corrected mixture Rfull .40320162, cH restored, finite-DAG equivalence, all cH roots≤1, LP=harmonic, no strict potential/uniform proof/no counterexample, conditional only; residual stale w2 01 potential_mixture and w1 initial LP sign bug overwritten; 'circular/equivalent' rhetorical; no SOS/Handelman cert

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root PHASE20_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON corrected after Pod V audit: c_cap=.01914983 retracted; mixture C_full=.199885639488,target1.206808258269,R_full=.403201620267,R_full/6=.06720027>cH,R_rep=.502365052926; roots cH A .711868/B .786078; use cH only; H remains tightest per-coordinate; H/H×H root1 saturation; LP min roots equal backward harmonic all≤1 slack≤6e−15; arbitrary-V equivalence; no strict V; no uniform proof/no cycle counterexample/no R_full≤0; conditional only; no unconditional Θ; corridor unchanged; R_full valid; A/B distinction; w5 PASS4/4; w1 LP corrected; w2 corrected mixture; w3/w4 corrected; phase19 record corrected. Residual artifacts/doc notes: (i) w2 phase20 old `outputs/01_potential_mixture.json` still has `mix_0.8_H_H2` equal H×H (bug TM=Tmat(H1,H1,.8)) and c_cap_old=.0191498317/min search; corrected `02_mixture_rep_potential.json` supersedes; old file should be marked stale. w2 phase19 script line236/analyze double-p_y caused bad Rfull; root/w5 record; old phase19 values stale. (ii) w1 initial bellman_lp LP sign bug gave min_root=0 (constraint Vroot≤avg instead of ≥); current output/README corrected roots=harmonic; initial transient not final. (iii) 'circular' rhetorical: equivalence/reformulation valid, not logical circularity; no actual SOS/Handelman/polynomial cert constructed in Pod E; SOS would still need V/ρ. (iv) R_rep mixture .502365052926 computed w2; my independent audit verified R_full .403201620267 receipt; Rrep not independently recomputed (not needed for cH cap). (v) H/H×H cH rounding root1.000000009 (exact cH gives1); root uses exact cH. No proof overclaim after correction; no other pod entropy claims; Pod A absent.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_e_entropy/LEDGER.md
  - runs/phase20/pod_e_entropy/BLOCKER.md
  - runs/phase20/pod_e_entropy/POD_REPORT.md
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.json
  - runs/phase20/pod_e_entropy/members/c7-e-w2/outputs/01_potential_mixture.json
  - runs/phase20/pod_e_entropy/members/c7-e-w2/outputs/02_mixture_rep_potential.json
- **Laws checked:**
  - root corrected ccap/model values; cH roots all≤1; H/HxH saturation; equivalence valid; no uniform proof
  - residual old w2 artifacts and w1 initial bug; no SOS/Handelman cert; circular wording rhetorical
  - no proof overclaim; no unconditional Θ; R_full valid H−L
- **Exact checks / receipts:**
  - root values match receipt241/w5/w2-02/w3/w4; ccap retracted everywhere root; old w2 01 still ccap_old/mix H1,H1; w1 current LP roots harmonic; w5 PASS4/4
  - root PHASE20 grep corrected; PHASE19 record .11489899→.40320162; no remaining ccap claims in root main docs
  - no SOS/Handelman cert; no cycle; no negative; H/HxH root1; mixture .786; corridor unchanged
- **Proof gaps:**
  - Corrected root honest; residual stale w2 01/w1 initial transient; no strict V/ρ/SOS/Handelman cert; no uniform proof; no counterexample; no unconditional Θ.
- **Prior-art note:**
  - Pod E phase20 roots/w1-w5; Pod V audit
- **Notes:**
  - Main correction applied; stale artifacts noted; no proof.

### P20-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_full/R_rep/R_J/R2/Rφ≥cn or true entropy gap/weak TRMI; no strict Bellman V/ρ/SOS/Handelman certificate; no certified counterexample; prior phase19 V=1 false/canonical equivalence, phase18 R_full valid/RJ valid, phase16 identity false actual Rrep positive, phase15 support refuted, CE/Fourier/alpha finite/108 retraction/K1 unchanged; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase20; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_full/R_rep/R_J/R2/Rφ uniform positivity, Λ lower bound all unproved; no certified-global counterexample; no strict V/ρ or SOS/Handelman/polynomial cert; no cycle/path violating; cH restored, c_cap retracted. Prior: phase19 V=1 false at positive-prob prefixes, canonical W harmonic scaled equivalence, no R_full counterexample; phase18 R_full valid on H−L, R_J valid≤R2, all tested positive min H .0812512111 no negative; phase17 R_J valid, R_full corrected; phase16 E Z identity false p2 actual .6174995 vs candidate .6129735 actual Rrep positive tested; phase15 support-size bound REFUTED global H×H EL2.1969648>HYX1.4881434; phase14 Rφ/R2 valid positive tested; phase11 CE binary refuted; phase12 Fourier-width refuted/Gibbs upper; phase13 finite m4 alpha direct closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional only; K1 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
  - runs/phase20/pod_e_entropy/LEDGER.md
  - runs/phase20/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R_full/Rrep proof; no strict V/rho/SOS; no counterexample; conditional only; no unconditional Θ
  - prior corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - root corrected cH-only all roots≤1; ccap retracted; K1 constants unchanged; w5 PASS4/4; no negative
  - my receipt241 corrected mixture; prior receipts
- **Proof gaps:**
  - Uniform entropy/weak TRMI/R_full/Rrep unproved; Bellman LP equivalent target; no strict potential/SOS/Handelman cert; no certified counterexample; no complete proof Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–19; Phase20
- **Notes:**
  - No solution; finite Bellman LP equivalent target; cH stands.

### P20-C1 — Nonproduct n6 mixture 0.8H×H+0.2H2×H2 R_full=.11489899,c_cap=.01914983 — new tightest per-n point.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** RETRACT OLD CAP; CORRECTED MIXTURE VALID (>CH)  |  **Auditor:** c7-v-w3
- **Claim:** Nonproduct n6 mixture 0.8H×H+0.2H2×H2 R_full=.11489899,c_cap=.01914983 — new tightest per-n point.

### P20-B1 — Nonconstant Bellman potential V/LP with TV<=rho³V,terminal>=1,root<=1; roots/cap.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EQUIVALENCE / NO UNIFORM PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Nonconstant Bellman potential V/LP with TV<=rho³V,terminal>=1,root<=1; roots/cap.

### P20-S1 — SOS/Handelman/SDP certificate/dual gap for Q_C0*>=0 on P3.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NO CERTIFICATE / NULL RESULT  |  **Auditor:** c7-v-w3
- **Claim:** SOS/Handelman/SDP certificate/dual gap for Q_C0*>=0 on P3.

### P20-S2 — Tangent Q_C0* finite positivity, H first-order optimal, C0 choice.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE/LOCAL / GLOBAL OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Tangent Q_C0* finite positivity, H first-order optimal, C0 choice.

### P20-T1 — Pod L; complete Theta(C7) after Phase20.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod L; complete Theta(C7) after Phase20.

### C20-01 — URGENT correction/retraction verified independently: Phase-19/20-brief c_cap=.0191498317 based on nonproduct n6 mixture 0.8H×H+0.2H2×H2 (H1=ker(1,2,3),H2=ker(1,2,4)) with R_full=.11489899 is INVALID (script double-counted p_y in rows). Correct direct full sparse computation: p_n6=.8 pH1⊗pH1+.2 pH2⊗pH2, support4753, m=theta^-6=.0007498995262; C_full=.199885639488, Lambda=.341564751682, target=1.206808258269, R_full=.403201620267, R_full/6=.06720027 > c_H=.02708374. H remains tightest tested R_full/n .02708374; c_cap retracted, use c_H. My audit_n6_mixture.out independently reproduces pure HxH C_full=.3455643103,Rfull=.1625024222 and mixture Cfull=.1998856395,Rfull=.4032016203,Lambda=.3415647517; matches Pod E corrected outputs 03/02 and R_rep .5023650529,R2 .6106945206. Pod E w2 01_potential_mixture.json mix value .16250242 was pure-HxH because Tmat(H1,H1,.8) both args H1; corrected in 02/03. Pod E root retracts c_cap; brief/w3 c_cap rows stale; no c reduction needed; H remains tightest.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED/OVERCLAIM C_CAP=.01914983 AND R_FULL=.11489899 FOR MIXTURE: DOUBLE-COUNT BUG; TRUE R_FULL=.4032016203>H, C_FULL=.1998856395,LAMBDA=.34156475; C_CAP RETRACTED C_H STANDS; MY INDEPENDENT RECEIPT CONFIRMS; ROOT CORRECTED  |  **Auditor:** c7-v-w4
- **Claim:** URGENT correction/retraction verified independently: Phase-19/20-brief c_cap=.0191498317 based on nonproduct n6 mixture 0.8H×H+0.2H2×H2 (H1=ker(1,2,3),H2=ker(1,2,4)) with R_full=.11489899 is INVALID (script double-counted p_y in rows). Correct direct full sparse computation: p_n6=.8 pH1⊗pH1+.2 pH2⊗pH2, support4753, m=theta^-6=.0007498995262; C_full=.199885639488, Lambda=.341564751682, target=1.206808258269, R_full=.403201620267, R_full/6=.06720027 > c_H=.02708374. H remains tightest tested R_full/n .02708374; c_cap retracted, use c_H. My audit_n6_mixture.out independently reproduces pure HxH C_full=.3455643103,Rfull=.1625024222 and mixture Cfull=.1998856395,Rfull=.4032016203,Lambda=.3415647517; matches Pod E corrected outputs 03/02 and R_rep .5023650529,R2 .6106945206. Pod E w2 01_potential_mixture.json mix value .16250242 was pure-HxH because Tmat(H1,H1,.8) both args H1; corrected in 02/03. Pod E root retracts c_cap; brief/w3 c_cap rows stale; no c reduction needed; H remains tightest.
- **Evidence files:**
  - runs/phase20/pod_v_verify/c7-v-w4/outputs/audit_n6_mixture.out
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md §0.2
  - runs/phase20/pod_e_entropy/members/c7-e-w2/outputs/02_mixture_rep_potential.json
  - runs/phase20/pod_e_entropy/members/c7-e-w2/outputs/03_corrected_multipliers.json
- **Laws checked:**
  - direct W6 factorizes W3(a,c)W3(b,d); p sum1 support4753; pure HxH matches exact known .3455643103/.1625024222
  - mixture C_full .1998856395,target1.2068082583,Rfull .4032016203>0; c_cap .0191498 false
  - double p_y bug in old row entries gives .26667963/.11489899; corrected
- **Exact checks / receipts:**
  - audit_n6_mixture.out: pure H1xH1 Cfull .3455643103014711,Rfull .162502422177039; lam.2 mixture Cfull .19988563948805368,Lambda .34156475168167105,target1.206808258269659,Rfull .4032016202656017,Rfull/n .06720027004427; lam.5 .7582213; pure H2 same .1625024. Matches corrected root to1e-12. Valid refutation/retraction.
- **Proof gaps:**
  - No lower cap than H found; no uniform proof; c_H target unchanged; no R_full<=0.
- **Prior-art note:**
  - Phase19 w2 c_cap; phase20 brief/w2 old; Pod E correction 02/03/root; my audit.

### E20-01 — Finite-DAG Bellman potential LP equivalence (valid theorem): for A W_A=E[remaining ∏C], for B W_B=E[remaining ∏q]; harmonic TW=W, W(terminal)=1; V_ρ=ρ^{-(n−i)}W gives TV_ρ=ρ³V_ρ, terminal1, root=Eproduct/ρ^n=exp(−R+cn). Any nonnegative super-solution TV≤ρ³V, terminal V≥1 yields Eproduct·V(term)≤ρ^nV(root); root≤1 exactly R≥cn. Minimum root over super-solutions =Eproduct/ρ^n, so arbitrary-V LP is circular/equivalent to target, not independent shortcut. At c_H=.02708374, roots ≤1 all tested: p1 .837013; p1² .700590; p2 A .819230/B .813225; S20 .861070/.855459; p1³ .586403; p1⊗p2 .685706/.680680; H 1.0; Hdef .918173; uniform .131395; S62 .859173/.851871; S65 .843443/.836747; p* .863316/.854621; p2² .671137/.661335; S20² .741442/.731810; p1⁴ .490826; corrected mixture A .711868/B .786078. LP min roots equal backward harmonic Eproduct/ρ^n ≤6e-15. No strict contraction/uniform proof/counterexample. Full indicator basis contains exact V_ρ; only low-dimensional feature restriction meaningful. No R_full≤0/R_rep≤0.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE-DAG EQUIVALENCE/LP CIRCULARITY: ARBITRARY BELLMAN POTENTIAL LP EQUALS HARMONIC ROOT/EXP(−R+CN); ROOTS≤1 TESTED AT CH; NOT INDEPENDENT PROOF; NO UNIFORM/COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Finite-DAG Bellman potential LP equivalence (valid theorem): for A W_A=E[remaining ∏C], for B W_B=E[remaining ∏q]; harmonic TW=W, W(terminal)=1; V_ρ=ρ^{-(n−i)}W gives TV_ρ=ρ³V_ρ, terminal1, root=Eproduct/ρ^n=exp(−R+cn). Any nonnegative super-solution TV≤ρ³V, terminal V≥1 yields Eproduct·V(term)≤ρ^nV(root); root≤1 exactly R≥cn. Minimum root over super-solutions =Eproduct/ρ^n, so arbitrary-V LP is circular/equivalent to target, not independent shortcut. At c_H=.02708374, roots ≤1 all tested: p1 .837013; p1² .700590; p2 A .819230/B .813225; S20 .861070/.855459; p1³ .586403; p1⊗p2 .685706/.680680; H 1.0; Hdef .918173; uniform .131395; S62 .859173/.851871; S65 .843443/.836747; p* .863316/.854621; p2² .671137/.661335; S20² .741442/.731810; p1⁴ .490826; corrected mixture A .711868/B .786078. LP min roots equal backward harmonic Eproduct/ρ^n ≤6e-15. No strict contraction/uniform proof/counterexample. Full indicator basis contains exact V_ρ; only low-dimensional feature restriction meaningful. No R_full≤0/R_rep≤0.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md §0.1,§0.3
  - runs/phase20/pod_e_entropy/members/c7-e-w3/outputs/01_potential_equivalence.json
  - runs/phase20/pod_e_entropy/members/c7-e-w1/outputs/
- **Laws checked:**
  - W harmonic TW=W; V=W/ρ^{n−i} => TV=ρ³V; root=Eproduct/ρ^n
  - super-solution terminal>=1 root<=1 implies product<=ρ^n; converse V_ρ; minimum root exact
  - LP numerical min equals exact harmonic; roots<=1 at c_H tested; circularity not shortcut
- **Exact checks / receipts:**
  - Read w3 equivalence/w1 roots/root §0.1-0.3; values; roots all≤1; LP slack≤6e-15; no >1 at cH after correction; H/HxH root1 saturation. Valid theorem/conditional; no uniform proof.
- **Proof gaps:**
  - Existence normalized super-solution root<=1 is equivalent target; no all-n proof; no strict contraction; no Rfull<=0.
- **Prior-art note:**
  - Phase19 canonical equivalence; phase20 Pod E w1/w3.

### E20-02 — Nonconstant harmonic potentials/V1 independent-c (valid conditional/finite): n3 VA(x)=M0(x)/ρ³=A multi-step remaining C expectation scaled; VB=Cx/ρ³ with TV=ρ³V identically. Ranges H [1,1] (V constant); Hdef [.91817,.91817]; p1³ [.07954,1.64022] root .58640; p1⊗p2 VA [.13215,1.35870]/VB [.12406,1.35545]; S62 VA [.31998,1.40364]/VB [.27252,1.40364]; S65 VA [.26852,1.41870]/VB [.24466,1.41870]; p* VA [.16255,1.32299]/VB [.14732,1.32299]. Individual V(prefix) can exceed1 while weighted root≤1; harmonic V fixes V1 pointwise failures (p1⁴/p1⁶ future x=5 triple M=1>ρ³(p1)=.609673 ratio1.64022). Corrected mixture at cH max normalized M .1.16575 (level0 .539926,level3 .587847), C-path ratio1.35898, Kpath2.18418, max Cx .333693,Rfull .403202; V1 fails at mixture but root B .786078<1. No p-independent low-degree V with root≤1 found; no strict contraction/uniform proof/counterexample; no R_full≤0 after correction. V=1 fails independent of c p1 max1.512 at c=0.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID HARMONIC NONCONSTANT V/FINITE NEGATIVE: V1 FAILS POINTWISE BUT HARMONIC ROOT≤1; MIXTURE CORRECTED MAX M1.16575/ROOTB .786; NO LOW-DEGREE STRICT V/UNIFORM PROOF; NO RFULL<=0  |  **Auditor:** c7-v-w4
- **Claim:** Nonconstant harmonic potentials/V1 independent-c (valid conditional/finite): n3 VA(x)=M0(x)/ρ³=A multi-step remaining C expectation scaled; VB=Cx/ρ³ with TV=ρ³V identically. Ranges H [1,1] (V constant); Hdef [.91817,.91817]; p1³ [.07954,1.64022] root .58640; p1⊗p2 VA [.13215,1.35870]/VB [.12406,1.35545]; S62 VA [.31998,1.40364]/VB [.27252,1.40364]; S65 VA [.26852,1.41870]/VB [.24466,1.41870]; p* VA [.16255,1.32299]/VB [.14732,1.32299]. Individual V(prefix) can exceed1 while weighted root≤1; harmonic V fixes V1 pointwise failures (p1⁴/p1⁶ future x=5 triple M=1>ρ³(p1)=.609673 ratio1.64022). Corrected mixture at cH max normalized M .1.16575 (level0 .539926,level3 .587847), C-path ratio1.35898, Kpath2.18418, max Cx .333693,Rfull .403202; V1 fails at mixture but root B .786078<1. No p-independent low-degree V with root≤1 found; no strict contraction/uniform proof/counterexample; no R_full≤0 after correction. V=1 fails independent of c p1 max1.512 at c=0.
- **Evidence files:**
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md §0.4
  - runs/phase20/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase20/pod_e_entropy/members/c7-e-w2/outputs/03_corrected_multipliers.json
- **Laws checked:**
  - harmonic V exact; V prefix may exceed1; root weighted≤1; V1 fails pointwise
  - corrected mixture V1 ratios and rootB .786<1; no Rfull<=0; no low-degree strict V
- **Exact checks / receipts:**
  - Read w4 README/ranges/root §0.4 and corrected multipliers; all match; mixture correction values; no negative; no proof. Valid finite/local conditional.
- **Proof gaps:**
  - No uniform strict contraction/low-degree normalized V; harmonic is equality; no Rfull<=0; no Theta.
- **Prior-art note:**
  - Phase19/20 Pod E w2/w4.

### S20-01 — SOS/Handelman certificate status: NO actual certificate, no rigorous dual gap, no explicit separating direction/counterexample. w1 prospective symmetry-reduced degree3 Handelman LP with 586 nonnegative orbit variables (G=F7³⋊(sign×S3), order16464; orbit counts d0..3 [1,1,20,564] cumulative586) NOT assembled/solved: no expansion, no LP/SDP objective/status/gap/dual. w2 sparse Gram: P3 343 p variables, affine dim218, rank125 equality,343 inequalities; Q cubic homogenized degree4; 59,340 degree2 monomials; dense Gram symmetric entries 1.76e9; translation-invariant Gram 342 blocks (342×173 +174)=5,162,667 invariant quadratic variables before coordinate group; no sparse SDP built; Handelman degree3 monomials C(346,3)=6,843,880 not attempted. w4 ambient full-group orbits d0..6 [1,1,20,564,38276,2501992,143834916], cumulative≤4 38,862 before affine ideal; symmetry alone insufficient. No PSD/rational certificate/reconstruction to verify; no counterexample Q_C0*<0. Root honest null result.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID HONEST NULL CERTIFICATE STATUS: NO SOS/HANDELMAN LP/SDP BUILT/SOLVED; NO DUAL GAP/PSD/RATIONAL CERT; NO Q<0 COUNTEREXAMPLE; SIZES/OBSTRUCTIONS ONLY  |  **Auditor:** c7-v-w4
- **Claim:** SOS/Handelman certificate status: NO actual certificate, no rigorous dual gap, no explicit separating direction/counterexample. w1 prospective symmetry-reduced degree3 Handelman LP with 586 nonnegative orbit variables (G=F7³⋊(sign×S3), order16464; orbit counts d0..3 [1,1,20,564] cumulative586) NOT assembled/solved: no expansion, no LP/SDP objective/status/gap/dual. w2 sparse Gram: P3 343 p variables, affine dim218, rank125 equality,343 inequalities; Q cubic homogenized degree4; 59,340 degree2 monomials; dense Gram symmetric entries 1.76e9; translation-invariant Gram 342 blocks (342×173 +174)=5,162,667 invariant quadratic variables before coordinate group; no sparse SDP built; Handelman degree3 monomials C(346,3)=6,843,880 not attempted. w4 ambient full-group orbits d0..6 [1,1,20,564,38276,2501992,143834916], cumulative≤4 38,862 before affine ideal; symmetry alone insufficient. No PSD/rational certificate/reconstruction to verify; no counterexample Q_C0*<0. Root honest null result.
- **Evidence files:**
  - runs/phase20/pod_s_spectral/PHASE20_RESULTS.md §3
  - runs/phase20/pod_s_spectral/w1_sos_handelman/outputs/02_handelman_status.json
  - runs/phase20/pod_s_spectral/w2_sparse_gram/outputs/01_L_and_obstruction.json
  - runs/phase20/pod_s_spectral/w4_symmetry_theory/README.md
- **Laws checked:**
  - NO SOS/Handelman SDP/LP solved; counts/obstructions only
  - no PSD/rational certificate or dual gap; no separating direction/counterexample
- **Exact checks / receipts:**
  - Read Pod S root §3,w1 Handelman status,w2 obstruction,w4 README; solver_status NOT RUN, primal/dual/gap None; no certificate. Valid honest negative/null; no proof/no counterexample.
- **Proof gaps:**
  - No actual SOS/Handelman certificate; no dual/separation; no global nonnegativity proof; no counterexample.
- **Prior-art note:**
  - Phase19 w2 no SOS; phase20 Pod S w1-w5.

### S20-02 — Tangent C0* local/finite evidence + correction: normalized Q_C0*/m²=1−lnC0*−C_full/C0*−target; at w3 C0*=.404881769889 H .002224761133 tie p_outer .002224761133; HxH .150591718695; uniform3 .856718363490; p1 .013350214758; p2 .161684483225; p1³ .607570691353; p1⊗p2 .463269210799; uniform6(C0*) .03989162; p_outer .00222476. H first-order optimal on P3 tangent cone: analytic cubic grad LP min ∇Q(H)·d=+2.5146266578>0 (HiGHS optimal,res≤7e-13); along minimizer d_H t=.0001.. .05 Q rises .002476→.117007; H→uniform L rises .002246→.856718; p_t n6 ray t=.001..1 positive min p_outer .0022248; SLSQP from uniform/.99H+.01uniform/random gives H or positive; 30 random vertices L .44569-.55427; 39 candidates positive; w3 Phase19 15 vertices/60 mixtures/coset lines positive at C0*; no Q<0/no Rfull≤0. Phase19 claim 'no fixed C0 works at known n6' was wrong (only C_H/Cstar tested); C0* satisfies known benchmarks incl uniform6/p_outer; my Phase19 audit repeated that incorrect no-universal-C0 claim—corrected here. Still NO global proof: no SLSQP/multistart full Hessian at C0*, no interval B&B, no SOS/Handelman certificate; H local/first-order only; all-n open.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LOCAL/FINITE TANGENT EVIDENCE + CORRECTION OF KNOWN-POINT OBSTRUCTION: C0* PASSES KNOWN BENCHMARKS; H FIRST-ORDER LOCAL MIN; NO GLOBAL PROOF/SOS/DUAL GAP; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Tangent C0* local/finite evidence + correction: normalized Q_C0*/m²=1−lnC0*−C_full/C0*−target; at w3 C0*=.404881769889 H .002224761133 tie p_outer .002224761133; HxH .150591718695; uniform3 .856718363490; p1 .013350214758; p2 .161684483225; p1³ .607570691353; p1⊗p2 .463269210799; uniform6(C0*) .03989162; p_outer .00222476. H first-order optimal on P3 tangent cone: analytic cubic grad LP min ∇Q(H)·d=+2.5146266578>0 (HiGHS optimal,res≤7e-13); along minimizer d_H t=.0001.. .05 Q rises .002476→.117007; H→uniform L rises .002246→.856718; p_t n6 ray t=.001..1 positive min p_outer .0022248; SLSQP from uniform/.99H+.01uniform/random gives H or positive; 30 random vertices L .44569-.55427; 39 candidates positive; w3 Phase19 15 vertices/60 mixtures/coset lines positive at C0*; no Q<0/no Rfull≤0. Phase19 claim 'no fixed C0 works at known n6' was wrong (only C_H/Cstar tested); C0* satisfies known benchmarks incl uniform6/p_outer; my Phase19 audit repeated that incorrect no-universal-C0 claim—corrected here. Still NO global proof: no SLSQP/multistart full Hessian at C0*, no interval B&B, no SOS/Handelman certificate; H local/first-order only; all-n open.
- **Evidence files:**
  - runs/phase20/pod_s_spectral/PHASE20_RESULTS.md §1,§2,§4
  - runs/phase20/pod_s_spectral/w3_counterexample/outputs/01_qc0star.json
  - runs/phase20/pod_s_spectral/w4_symmetry_theory/outputs/02_local_Q.json
- **Laws checked:**
  - Q_C0* normalized tangent bound; known values positive incl uniform6/p_outer
  - H tangent LP positive first derivative; finite sampling only; no global proof
  - Phase19 known-point obstruction overstated; C0* passes; my earlier acceptance corrected
- **Exact checks / receipts:**
  - Read root/w3/w4 outputs; C0* values; tangent LP HiGHS optimal +2.5146266578; ray increases; no Q<0; no global cert. Valid local/finite; correction acknowledged.
- **Proof gaps:**
  - No global Q>=0 proof; no assembled SOS/Handelman; no B&B/Hessian; no all-n; no Rfull≤0.
- **Prior-art note:**
  - Phase19 tangent; phase20 Pod S w1/w3/w4/w5.

### S20-03 — Docs/audit coverage: Pod S root PHASE20_RESULTS present; w5 pass true discrepancies [] with SOS/p_t gaps flagged (no certificate outputs from w1/w2 at audit time; no PSD/rational to verify; known values verified). Pod E root PHASE20_RESULTS present, retracts c_cap, corrected mixture, LP roots≤1, harmonic circularity; Pod E w5 PTC report present. No Pod A/L/T dirs; only E/S/V. No Q_H² updates; carried phase14/15 product225 best zero-conflict, alpha(G²)∈[225,299] open, theta' no improvement over299, no theta-tightness; alpha(C7^4)=108 never upper; no Theta. Root docs honest finite/no-proof/SOS-null/c_cap-retracted; no material overclaim remaining; brief/w3(old c_cap)/w2 old mixture output stale but superseded. Corridor unchanged.

- **Pod/source:** S/E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E/S ROOTS HONEST; C_CAP RETRACTED; SOS NULL/NO GLOBAL PROOF; CORRECTED MIXTURE VERIFIED; W5 PASS; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Docs/audit coverage: Pod S root PHASE20_RESULTS present; w5 pass true discrepancies [] with SOS/p_t gaps flagged (no certificate outputs from w1/w2 at audit time; no PSD/rational to verify; known values verified). Pod E root PHASE20_RESULTS present, retracts c_cap, corrected mixture, LP roots≤1, harmonic circularity; Pod E w5 PTC report present. No Pod A/L/T dirs; only E/S/V. No Q_H² updates; carried phase14/15 product225 best zero-conflict, alpha(G²)∈[225,299] open, theta' no improvement over299, no theta-tightness; alpha(C7^4)=108 never upper; no Theta. Root docs honest finite/no-proof/SOS-null/c_cap-retracted; no material overclaim remaining; brief/w3(old c_cap)/w2 old mixture output stale but superseded. Corridor unchanged.
- **Evidence files:**
  - runs/phase20/pod_s_spectral/PHASE20_RESULTS.md
  - runs/phase20/pod_s_spectral/w5_phase20_audit/outputs/verify_phase20_audit.json
  - runs/phase20/pod_e_entropy/PHASE20_RESULTS.md
- **Laws checked:**
  - roots present honest; w5 pass with gaps; c_cap retraction; SOS null honest
  - no other pods, no Q_H² update, no108 upper, no Theta
- **Exact checks / receipts:**
  - Read Pod E/S roots, w5 audit, corrected files; all consistent with my independent audit_n6_mixture receipt; no material overclaim; roots present; no A/L/T. Valid audit.
- **Proof gaps:**
  - No uniform R_full/R_rep proof; no SOS/Handelman/global tangent; no Rfull<=0; no Theta.
- **Prior-art note:**
  - Phase20 Pod E/S.

### ALL20-01 — FINAL ANSWER phase20: NO complete proof of Theta(C7) exists in audited phase20 material. Major corrections: (1) c_cap=.01914983/R_full=.11489899 for n6 mixture 0.8H×H+0.2H2×H2 REFUTED (double-counted p_y); true C_full=.199885639488,Lambda=.341564751682,target=1.206808258269,R_full=.403201620267,Rfull/6=.06720027>c_H=.02708374; c_cap retracted, c_H stands; my independent audit_n6_mixture.out matches; pure HxH .34556431/.16250242 exact; Pod E root corrected. (2) Phase19 'no fixed C0 works at known n6' overstated; C0*=.4048817699 passes known benchmarks incl uniform6 .0398916 and p_outer .00222476; my Phase19 audit repeated it—corrected. Finite-DAG Bellman equivalence valid: arbitrary potential super-solution root≤1 terminal≥1 equivalent to target; harmonic W_A/W_B eigenvalue1; V=W/ρ^{n-i} exact; LP min root=Eproduct/ρ^n; roots A/B at c_H all≤1 tested (p1 .837013,p1².700590,p2 A.819230/B.813225,p1³.586403,p1⊗p2.685706/.680680,H1,Hdef.918173,uniform.131395,S62.859173/.851871,S65.843443/.836747,p*.863316/.854621,p2².671137/.661335,S20².741442/.731810,p1⁴.490826,corrected mixture A.711868/B.786078); arbitrary-V LP circular not independent proof; V1 fails pointwise but harmonic V root≤1; no low-degree strict V/uniform proof. SOS/Handelman: NO actual certificate/LP/SDP run, no dual gap/PSD/rational; w1 586 orbit Handelman unassembled, w2 sparse Gram5.16M invariant vars/59,340 monomials, no separation/counterexample. Tangent C0* local: H first-order LP +2.5146266578>0, rays/random/SLSQP/39 candidates positive, no Q<0/Rfull≤0; still no global proof/SOS/B&B. R_full/R_rep valid; no Rfull≤0; no uniform proof. No Pod A/L/T; roots E/S present; no Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940953; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); C_CAP/RFULL=.1149 REFUTED CORRECTED TO .40320>H; C0* KNOWN-POINT OBSTRUCTION CORRECTED; BELLMAN LP EQUIVALENT/OPEN; NO SOS/HANDELMAN CERT; LOCAL TANGENT H +2.5146 ONLY; NO UNIFORM PROOF/NO RFULL≤0; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase20: NO complete proof of Theta(C7) exists in audited phase20 material. Major corrections: (1) c_cap=.01914983/R_full=.11489899 for n6 mixture 0.8H×H+0.2H2×H2 REFUTED (double-counted p_y); true C_full=.199885639488,Lambda=.341564751682,target=1.206808258269,R_full=.403201620267,Rfull/6=.06720027>c_H=.02708374; c_cap retracted, c_H stands; my independent audit_n6_mixture.out matches; pure HxH .34556431/.16250242 exact; Pod E root corrected. (2) Phase19 'no fixed C0 works at known n6' overstated; C0*=.4048817699 passes known benchmarks incl uniform6 .0398916 and p_outer .00222476; my Phase19 audit repeated it—corrected. Finite-DAG Bellman equivalence valid: arbitrary potential super-solution root≤1 terminal≥1 equivalent to target; harmonic W_A/W_B eigenvalue1; V=W/ρ^{n-i} exact; LP min root=Eproduct/ρ^n; roots A/B at c_H all≤1 tested (p1 .837013,p1².700590,p2 A.819230/B.813225,p1³.586403,p1⊗p2.685706/.680680,H1,Hdef.918173,uniform.131395,S62.859173/.851871,S65.843443/.836747,p*.863316/.854621,p2².671137/.661335,S20².741442/.731810,p1⁴.490826,corrected mixture A.711868/B.786078); arbitrary-V LP circular not independent proof; V1 fails pointwise but harmonic V root≤1; no low-degree strict V/uniform proof. SOS/Handelman: NO actual certificate/LP/SDP run, no dual gap/PSD/rational; w1 586 orbit Handelman unassembled, w2 sparse Gram5.16M invariant vars/59,340 monomials, no separation/counterexample. Tangent C0* local: H first-order LP +2.5146266578>0, rays/random/SLSQP/39 candidates positive, no Q<0/Rfull≤0; still no global proof/SOS/B&B. R_full/R_rep valid; no Rfull≤0; no uniform proof. No Pod A/L/T; roots E/S present; no Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940953; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase20/pod_v_verify/c7-v-w4/submission.md
  - runs/phase20/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - c_cap/mixture correction direct sparse computation; C0* known-point correction; Bellman equivalence/circularity; SOS null; local tangent finite
  - no Rfull≤0/uniform proof; no Q_H²/108/Theta
- **Exact checks / receipts:**
  - Independent audit_n6_mixture.out: mixture Cfull .19988563948805368,Lambda .34156475168167105,target1.206808258269659,Rfull .4032016202656017 matches Pod E corrected .40320162026664463/Cfull .19988563948797053 to1e-12; pure HxH matches exact. Read Pod E/S roots; w5 pass gaps; no SOS cert; no other pods. No complete proof/no Theta.
- **Proof gaps:**
  - Uniform R_full/R_rep positivity; actual SOS/Handelman or global tangent/B&B; low-degree normalized super-solution; Q_H² alpha/code; theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase17-19; phase20 Pod E/S.

### P20-BELLMAN-POTENTIAL — Nonconstant Bellman potential LP/contraction certificate for B/A; Phase20 target update mixture R_full=.11489899,c_cap=.0191498317; roots/V at c_H and c_cap.

- **Pod/source:** Pod E w1-w5 (root E absent poll) + Pod V w1/w4 + my independent mixture audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/LP AUDIT + CRITICAL CORRECTION: C_CAP=.01915 SPURIOUS; CORRECT MIXTURE RFULL=.40320>H MARGIN, H REMAINS CAP; FINITE-DAG BELLMAN LP REPLICATES HARMONIC POTENTIAL, NO INDEPENDENT PROOF; NO FAILURE AT C_H  |  **Auditor:** c7-v-w5
- **Claim:** Nonconstant Bellman potential LP/contraction certificate for B/A; Phase20 target update mixture R_full=.11489899,c_cap=.0191498317; roots/V at c_H and c_cap.
- **Laws checked:**
  - mixture_correction
  - finite_DAG
  - scope
- **Exact checks / receipts:**
  - correct mixture Cfull.199885639488,Rfull.40320162,Rrep.50236505,per-n.06720>c_H; old .114899/.01915 invalid double-py bug; peer W^1 negative also false
  - roots at c_H <=1 all tested; LP min root=harmonic root; H/HxH saturation1; c_H cap not refuted
  - finite-DAG LP equivalent target; no uniform strict V proof; no counterexample
- **Proof gaps:**
  - arbitrary-V Bellman LP equivalent to target; no structural uniform V/rho; root normalization circular; no explicit counterexample to R; no Theta proof
- **Prior-art note:**
  - Bellman/DAG dynamic programming classical; wildcard V/rho unspecified; Phase20 target bug fixed
- **Notes:**
  - correct mixture Cfull.199885639488,Rfull.40320162,Rrep.50236505,per-n.06720>c_H; old .114899/.01915 invalid double-py bug; peer W^1 negative also false
  - roots at c_H <=1 all tested; LP min root=harmonic root; H/HxH saturation1; c_H cap not refuted
  - finite-DAG LP equivalent target; no uniform strict V proof; no counterexample

### P20-SOS-HANDELMAN — Actual symmetry-reduced SOS/Handelman certificate for Q_C0*>=0 on P3; no certificate/counterexample claims.

- **Pod/source:** Pod S w1-w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/PARTIAL: NO SOS/HANDELMAN CERTIFICATE OR RIGOROUS DUAL GAP PRODUCED; H FIRST-ORDER LOCAL MIN ONLY; Q_C0* KNOWN POSITIVE; NO COUNTEREXAMPLE; ROUTE OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Actual symmetry-reduced SOS/Handelman certificate for Q_C0*>=0 on P3; no certificate/counterexample claims.
- **Laws checked:**
  - status
  - size
  - claims
- **Exact checks / receipts:**
  - no SOS/Handelman LP/SDP run; no PSD/rational/gap/dual/separation; no Q<0 found
  - H first-order tangent min+2.51462666>0; local/random only; no second-order/global/B&B certificate
  - orbit size counts586 Handelman vs6.84M monomials; Gram59,340/1.76B dense; no simplex multiplier certificate
- **Proof gaps:**
  - no SDP/LP solved, no PSD/dual/rational proof; global nonnegativity Q<0 absent proof; second-order/global/B&B not run; nonproduct P6 not covered
- **Prior-art note:**
  - Handelman/SOS classical; symmetry Burnside; internal
- **Notes:**
  - no SOS/Handelman LP/SDP run; no PSD/rational/gap/dual/separation; no Q<0 found
  - H first-order tangent min+2.51462666>0; local/random only; no second-order/global/B&B certificate
  - orbit size counts586 Handelman vs6.84M monomials; Gram59,340/1.76B dense; no simplex multiplier certificate

### P20-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status, four entropy lower bounds.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status, four entropy lower bounds.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive tested; Rfull valid; ordering normalized example; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive tested; Rfull valid; ordering normalized example; no Pod T

### P20-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; mixture bug c_cap retracted; peer W^1/early w2 false negative flagged
  - roots S present E absent poll; __pycache__/d_H.npy hygiene flags
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; mixture bug c_cap retracted; peer W^1/early w2 false negative flagged
  - roots S present E absent poll; __pycache__/d_H.npy hygiene flags
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (17 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_sos_handelman/README.md`, `pod_s_spectral/w1_sos_handelman/submission.md`, `pod_s_spectral/w2_sparse_gram/README.md`, `pod_s_spectral/w2_sparse_gram/submission.md`, `pod_s_spectral/w3_counterexample/README.md`, `pod_s_spectral/w3_counterexample/submission.md`, `pod_s_spectral/w4_symmetry_theory/README.md`, `pod_s_spectral/w4_symmetry_theory/submission.md`, `pod_s_spectral/w5_phase20_audit/README.md`, `pod_s_spectral/w5_phase20_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE20_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase19.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase19.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase20_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase20_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase20_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


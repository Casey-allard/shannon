# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:27:45+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **29**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=1, `OVERCLAIM`=1, `PRIOR_ART`=2, `PROVED_FRAGMENT`=3, `REFUTED`=2, `VALID_FRAGMENT`=19.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P22-CAL-01 — Phase-22 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase22 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase22/pod_v_verify/lead/outputs/pod_v_harness_p22.json
  - runs/phase22/pod_v_verify/lead/outputs/check_pod_l_constants_p22.json
  - runs/phase22/pod_v_verify/lead/outputs/check_msquad47_p22.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P22-STATE — Phase-22 starting state: NO complete proof; valid entropy bounds R_phi,R2,R_J,R_full positive tested H min .0812512111,H×H .16250242=2H, no uniform proof; R_J≤R2≤H−L,R_full≤H−L, R_full/R2 nonordered; corrected Phase20 mixture R_full=.403201620267,R_rep=.502365052926,per-n .067200270>c_H, roots cH A.711868/B.786078; old c_cap=.01914983/.11489899 retracted; H remains tightest tested R_J/R_full; Bellman finite-DAG harmonic equivalence only no strict V/ρ proof; Phase21 full586 degree≤3 Handelman orbit-sum LP numerically infeasible on sampled P3 (raw Farkas q.y−.001307884884; rounded y/1000 q.y−.001223983704,min A^Ty+1.184395179e−9; rank137) but float64 numerical only—error margins epsq||y||1~1.224e−3 comparable to |q.y| and epsA||y||1~1.184e−9 comparable to min A^Ty, no exact rational/interval certification; NOT Q<0 counterexample, NOT Q≥0 proof; no SOS/PSD/Gram SDP/degree4; restricted41 off-simplex and lead300 status4 invalid evidence; Q_C0* known positive min+.00222474 H/p_outer, SLSQP local no negative, H first-order tangent LP+2.5146266578 only; no Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-21 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-22 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-21 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Valid bounds R_phi=ΣEφ(C_i)−target≤H−L; R2=ΣE[−lnC_i]−target≤H−L; R_J=Σ−ln(E C_i)−target≤R2 by per-level Jensen; R_full=−ln C_full−target≤H−L by full-row Renyi-2 H(K_x)≥−lnC_x+Jensen across x, C_full=Σp_xC_x=m^{−2}Σp_xp_y²W²; R_rep valid sequential Jensen≤R2. Positive tested H u1 R_phi.152490662954,R2=R_J=R_full=.08125121108865; H×H R_phi.3049813259,R2=R_J=R_full.1625024221773=2H. R_J/R_full values p1 .2049999034 both;p2 R_J.2346965315/Rfull.2609146756;p1⊗p2 .4396964349/.4659145790;Hdef .16662106;uniform n1/2/3 .70359941/1.40719882/2.11079823 both;S62 .21074461/.24157123;S65 .23244166/.25948500;p*.25273391/.23834819;S20 .19338871/.21028498;BranchA .20850467 both. No R_J≤0/R_full≤0/feasible below-H found; direct search SLSQP tiny below-H infeasible p_min−2e−13 slack not counterexample; n6 outer p_outer R_J2.239112264/R_full2.184750498 above H×H; dense n6 outer R_J not computed. Corrected Phase20 mixture R_full.403201620267 per-n.067200270>c_H.027083737,R_rep.502365052926,EZ.181015374163,roots cH A.711868/B.786078; old mixture .11489899 from double p_y bug retracted; early W¹ false negative−.2426345 invalid; cH stands H tightest tested. Bellman finite-DAG harmonic equivalence only: W_A/W_B eigenvalue1; scaled Vρ=W/ρ^(n−i) exact TV=ρ³V; arbitrary positive super-solution TV≤ρ³V terminal≥1 root≤1 iff target; min root over super-solutions=Eproduct/ρ^n; all tested roots≤1 cH equal harmonic to≤6e−15,H/H×H saturation1; V(prefix)>1 possible weighted root≤1; V=1 fails p1⁴/p1⁶ ratio1.640224; no strict/low-degree V/ρ proof/certificate. Phase21 Handelman/SOS: full586 orbit-sum degree≤3 LP at C0*≈.40488175 numerically infeasible on sampled P3; orbit group order16464, raw monomials deg0..3 [1,343,58996,6784540]=C(346,3), orbits[1,1,20,564]=586; w2 saved A140×586,q140 actual q range[1.2514463017588375,1.2658222974420497],rank137,HiGHS infeasible status2/model8; raw Farkas q.y−.001307884884198529<0,min A^Ty−8.673617e−19~0; rounded y_num/1000 q.y−.0012239837042946622<0,min A^Ty+1.1843951790732696e−09>0,max|y|1; w1 independent M180 infeasible status2,Farkas min b.y−.0028355548268450548; w2 degree2 sampled infeasible; w4 LS signed not cert; restricted41 off-simplex invalid evidence; lead M300 status4 ignore. Error margins epsq<1.13053378e−5,epsA<1.09396780e−11,||y||1=108.266 ⇒ epsq||y||1~1.224e−3 comparable to |q.y| and epsA||y||1~1.184e−9 comparable to min A^Ty: strict signs NOT rigorously preserved; float64 numerical obstruction only, NOT exact rational/interval/algebraic cert, NOT Q<0 counterexample (samples positive; known min+.002224761133 at H/p_outer), NOT Q≥0 proof; no PSD/Gram/SOS SDP run/no degree4+/other multipliers/denominators/C0/interval B&B. Q_C0* values H/p_outer+.002224761133 tie,H×H+.150591718695,uniform3+.85671836349,uniform6+.03989162,p1+.013350214758,p2+.161684483225,p1³+.607570691353,p1⊗p2+.463269210799; H first-order tangent LP+2.514626657775>0; SLSQP H stays,uniform stationary positive,random vertex descends .492947→.2708332542 positive minp0; no Q<0/separating/below-H; local/finite only no full Hessian/global proof. Phase15 support bound REFUTED global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open (no phase21 update); α(Q_H²)=21 oldQ3 exact finite; m4 phase13 alpha valid (five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-22 focus: audit Phase22 R_J/Q claims; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase21/pod_v_verify/PHASE21_VERIFICATION.md
  - PHASE21_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase21 open obligations carried; Phase22 R_J/Q claims untested

### P22-RESULT-RJ — Phase 22 R_J: positive all wider tests (Pod E w2 449 points any_RJ<=0 false/below_H false min H .0812512111; SLSQP n2 +.09461820 below p2 but per-n .04731>H; n3/n6 products positive); NO negative/below-H counterexample, NO uniform proof. New valid mean-Taylor B1<=B2<=R_J<=R2<=H-L: B2=Σ(z_i+z_i²/2)-target≤R_J valid, positive all tested min H+.0470507426; B1 linear fails H-.037884/H×H-.075768; variance K2=B2+½ΣVar valid ONLY for R2, NOT R_J: K2>R_J at many rows (p2 .26564849>.23469653,S62 .25064383>.21074461,p* .30160893>.25273391,p1 .22021687>.20499990); variance cannot rescue H Var=0; no proof/counterexample; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEW MEAN-TAYLOR LOWER BOUND B2≤R_J POSITIVE ALL TESTED MIN H+.0470507426 (B2 MEAN-ONLY; VARIANCE K2 VALID ONLY FOR R2 NOT R_J) + WIDER R_J SEARCH NO NEGATIVE/BELOW-H (MIN H .0812512111; W1 N2 CURRENT P2 .2346965315 (TRANSIENT +.09461820 OVERWRITTEN/NOT CITABLE)) ; NO UNIFORM/GLOBAL PROOF; NO COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-22 R_J audit (w1,w3,w4,w5; Pod E root18:25:44; Pod S R_J limited values): R_J=Σ_i−ln(E C_i)−target, z_i=1−E C_i∈[0,2/3]. Wider search: Pod E w2 449 points (n3 120 random LP vertices+120 mixtures+80 deformed-H dirs; n2 80 LP+30 mixtures; other s; nonproduct n6 λ=.8/.5) any_RJ≤0 False, below_H False; min R_J H n3 u1 .08125121108865; n2 min .19217031 at s=.6 (>H, not below-H); n3 min H; nonproduct n6 λ=.8 R_J .51496632 (/n .08582772) > H, λ=.5 .74813596; Hdef other s .090034/.108056/.126851/.146385/.166621. Pod E w1 current n1 p1 .2049999034; n2 p2 .2346965315 (17 starts); w2 final audit verified current wider_rj_search.json p sum1,min0,Wp deviation4e−16 and reports earlier transient n2 +.09461820 was overwritten before final—DO NOT CITE .094618; n3 1200 mixtures+200 kernel dirs min H; products H×H .16250242,H³ .24375363,p1⁴ .81999961,p2² .46939306,S20² .38677742,p2³ .70408959,p1⁵1.02499952,p1⁶1.22999942,p1²⊗p2 .64469634,p1²⊗p2² .87939287,H⊗p1 .28625111,H⊗p2 .31594779. Pod E w4 16 rows all positive. w5 PTC independent within3e−6. NO negative R_J/no below-H point found; no uniform/global proof; c n unknown; all searches finite/non-exhaustive. NEW VALID MEAN-TAYLOR BOUNDS: for x∈(0,1], −ln x=−ln(1−z)≥z+z²/2; z_i=1−E C_i ⇒ B1:=Σz_i−target≤B2:=Σ(z_i+z_i²/2)−target≤R_J≤R2≤H−L valid (B2 proof mean-only; also E[−lnC_i]≥z_i+½E[(1−C_i)²]≥z_i+z_i²/2); R1 linear fails H u1 −.037884229785 and H×H −.075768459570; passes Hdef +.004528,S62 .168173,p* .219403,p2 .181092,S20 .163242,uniform .981709. B2 positive all tested: min H +.0470507426 (z .41215282, z²/2 .084935; B1+quadratic, not variance), H×H .094101485, Hdef .113497399, S20 .189770421, p1 .194528442, S62 .204982353, S65 .225526, p2 .226114669, p* .249404615, S20² .379541, p1² .389057, p1⊗p2 .420643, p2² .452229, uniform n1 .530125, n3 1.590374, p1³ .583585, p1⁴ .778114, p1⁶1.167171. At H K3 .070388,K4 .077602; higher terms sum R_J .081251. NO uniform proof B2≥cn: pointwise z+z²/2 fails p>p*≈.75187 (h(p)<0), deterministic p=1 rows z=0 positive energy target shares; H levels i=2,3 target .150012 each negative per-coordinate; KKT/coverage/support≤3 give no relation E C_i/z_i to E[a]; H boundary ordinary Hessian unusable; prefix surplus empirical only. VARIANCE CORRECTION: T2mom=B2+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target is valid ≤R2 only, NOT ≤R_J. K2>R_J at many rows: p2 .26564849>.23469653; S62 .25064383>.21074461; S65 .273428>.232442; p* .30160893>.25273391; S20 .22788256>.19338871; p1 .22021687>.20499990; p1³ .66065062>.61499971; p1⊗p2 .48586537>.43969643; w1 count12/16,w5 9/15,w4 9/15 (row set differs); K2≤R2 all rows; K2≤R_J only Var=0 (H,Hdef,uniform,H×H). H Var=0 so variance cannot rescue worst; variance helps R2 truncations not mean-only R_J route. K2>R_J is NOT counterexample to R_J; all R_J positive tested; no negative R_J/B2/K2 counterexample. Conditional only R_J≥cn⇒R2≥cn⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via Phase7; unproved; no unconditional Θ; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_v_verify/c7-v-w1/submission.json
  - runs/phase22/pod_v_verify/c7-v-w4/submission.json
  - runs/phase22/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - Pod E w2 449 points any_RJ<=0 False, below_H False,min H .0812512111; w1 own R_J values match; n2 new min +.09461820>H; B1 H−.037884,H×H−.075768; B2 H+.0470507426,H×H+.094101485,Hdef.113497,p1.194528,p2.226115,S62.204982,p*.249405; B2≤R_J≤R2; K2>R_J p2.265648>.234697,S62.250644>.210745,p*.301609>.252734 etc count9–12/16; K2≤R2; H Var0; no negative/no proof
  - w2 final current-output audit: w1 n2 best p2.2346965315; transient +.09461820 overwritten/stale do not cite
- **Proof gaps:**
  - Uniform R_J/B2≥c n>0 UNPROVED; pointwise mean bound fails p>~.75187 and deterministic rows; no KKT/potential/energy compensation lemma; variance second moment helps R2 only not R_J; no negative/below-H counterexample; conditional only; no Theta(C7) bound

### P22-RESULT-Q — Phase 22 wider Q_C0* search no Q<0/R_full<=0/below-H point: H n3 remains sampled min (L .00222473747 at C0* .404881748688, or .002224761133 at .404881769889; p_outer L .002224811229 ties/near H); 8 allowed P6 hyperplane patterns all positive; 134 P3 LP vertices min H; 100 mixtures min H; rays/40 random LP/200 low-coset mixtures/products/K-second mixes positive; SLSQP giant negative outliers infeasible status4/8 filtered; near-H tiny pmin tolerance not counterexample; no global proof/counterexample; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE NEGATIVE SEARCH (NO Q_C0*<0/R_FULL<=0/BELOW-H POINT; H REMAINS SAMPLED MIN; ALL8 ALLOWED P6 HYPERPLANE PATTERNS POSITIVE MIN P_OUTER L.002224811; 134 P3 VERTICES/100 MIXTURES/RAYS/780 PRODUCTS/200 LOW-COSET MIXTURES POSITIVE; DIVERGED SLSQP GIANT NEGATIVES INFEASIBLE FILTERED NOT COUNTEREXAMPLES; NEAR-H PMIN TOLERANCE NOT COUNTEREXAMPLE; NO GLOBAL PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-22 Q_C0* search audit (w3,w4,w5; Pod S root18:25:41): broader multistart/extreme-point/hyperplane/P6-product/mixture search for Q_C0*<0 or R_full≤0. NO Q_C0*<0 point, NO R_full≤0 point, NO value below H baseline found. Known normalized Q: H min .002224737470 at C0*=.404881748688 (w1/w2/w4; p_outer .002224811229, H×H .150591726) or H/p_outer tie .002224761133 at w3 C0*=.404881769889; uniform3 .856718409; p1 .01335021476; p2 .16168448322; p1³ .607570697; p1⊗p2 .463269207. STRUCTURED P6 HYPERPLANES: 8 allowed patterns all positive; w2 classified19608 projective lines→29 signed-perm orbits→8 allowed; w3 verified all8 direct D6=729; Z=12.6035613368. Values pattern(z,n1,n2,n3): C_full,T,R_full,L: (0,1,1,4) .019247093,1.768964281,2.181430984,.087658387; (0,1,2,3) .017977561,1.842299693,2.176331242,.017458537; (0,1,3,2) .018173055,1.821950651,2.185864634,.037324736; (0,2,2,2) p_outer .017538289,1.858618357,2.184750498,.002224811 (min/tie H); (1,1,1,3) .020429621,1.735528686,2.155240712,.118173304; (1,1,2,2) .019403867,1.812894476,2.129388435,.043340982; (2,1,1,2) .022734471,1.673486140,2.110386811,.174523201; (3,1,1,1) product .028116585,1.379346226,2.192049443,.455370065. All L>0,Rfull>2.1,p_outer .002224811 ties/near H; worst other (0,1,2,3) .0174585; finite structured family only. P3/multistart: w1 134 LP vertices min L .002224737470 at H support49,max .556906;100 random mixtures min H;60 H rays min .002429727(t1e−4)>H; SLSQP20 uniform .856718; H_eps .0022247374 within1e−13 H; one H_eps .001 gives pmin−1.12e−13 tolerance not counterexample; valid random starts .25848-.30192>H. SLSQP outlier runs vertex0/5/8/9/mix4 produced huge negative L(−5.96e26,−7.09e31,−2.46e14,−4.43e12,−6282) but status4/8 and p_min hugely negative (−126,712,102;−4,671,790,183;−4619.5;−1200;−2.29) infeasible/diverged negative-mass outliers filtered; negative_found False; NOT Q<0 counterexamples. w2 H×H→p_outer ray t.001/.01/.1/.5/1 L .150687/.151492/.154239/.088448/.002224811 all positive;780 P3×P3 products positive/Rfull positive lowest L .039891621 uniform×uniform. w2 K-second mixtures pK L .0174585,Rfull2.17633124,RJ2.14769238; mix t.1 L.1741663,Rfull.25605286,RJ.39961421;t.5 L.1315284,Rfull1.1361333,RJ1.4341577 positive. w3 56 coset vectors min/maxQ .002224761133 H-like;n6 products .150591719;40 random LP vertices support125 minQ .405652633 (minRfull .4072634);5 reweighted minQ .380595123;200 low-point mixtures minQ .05629744>H;7 cosets? all positive; H×H↔p_outer interior uncomputed (endpoints positive). R_J limited Pod S w2 K-second values pK2.14769238,mix.1 .39961421,mix.5 1.43415767 all positive. H first-order tangent LP min∇Q(H)·d=+2.514626657775>0 carried; no full Hessian/global B&B/SOS proof. Phase21 full586 Handelman numerically infeasible but error margins comparable⇒no exact/rigorous certificate; no Q≥0 proof/certificate. Samples only; no Q<0/below-H counterexample; no global proof; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase22/pod_s_spectral/PHASE22_RESULTS.md
  - runs/phase22/pod_v_verify/c7-v-w3/submission.json
  - runs/phase22/pod_v_verify/c7-v-w4/submission.json
  - runs/phase22/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - H L.002224737470 (C0*.404881748688) or .002224761133 (w3),p_outer .002224811229,H×H .150591726; 8 hyperplane patterns all positive p_outer min .002224811; 134 P3 LP vertices min H; 100 mixtures min H;60 rays min.002429727;780 products lowest.039891621; K-second mixtures positive; SLSQP giant negatives infeasible status4/8 pmin negative filtered; no Q<0/separation
- **Proof gaps:**
  - Global Q_C0*≥0/R_full≥0 UNPROVED; search finite/multistart non-exhaustive; H×H↔p_outer interior uncomputed; SLSQP local/partial; no full Hessian/global B&B/SOS/Handelman certificate; no Q<0/below-H counterexample; no R_full≤0; no Theta(C7) bound

### P22-W1-REPRO — w1 phase22 final: R_J positive widened; B2 valid mean bound; K2 variance false for R_J; Q search no negative; phase21 Handelman caveat; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (R_J POSITIVE WIDENED MIN H; B2 VALID MEAN BOUND POSITIVE TESTED; K2 VARIANCE VALID ONLY R2 NOT R_J; Q SEARCH NO Q<0/BELOW-H; DIVERGED SLSQP FILTERED; NO EXACT/GLOBAL PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase22 final: 120 files; ALL_PHASE22_SELFTESTS_PASSED, PHASE22_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 534cbbf3354a2f19d74d4ed062b7cf9999e9f1e66c3138fa1e181d2b15dd52db (116 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. R_J: own values from Phase14 EC p1.20499990,p2.23469653,p1².40999981,p1³.61499971,p1⊗p2.43969643,H u1 .08125121,H s=.6 .16662106,uniform .70359941/1.40719882/2.11079823,H×H.16250242; min H no negative. Wider Pod E w2 449 points any_RJ≤0 false, below_H false,min H .0812512111; min by n n2 .1921703(s.6),n3 H,n6 .5149663(nonproduct λ.8); Pod E w1 SLSQP n2 found +.09461820 (below p2 .2347 but >H; per n .04731>H .02708); n3 min H; products H×H.16250242,H³.24375363,p1⁴.81999961,p2².46939306,S20².38677742,p2³.70408959,p1⁵1.02499952,p1⁶1.22999942,p1²⊗p2.64469634,p1²⊗p2².87939287,H⊗p1.28625111,H⊗p2.31594779. w5 PTC PASS within3e−6; no negative. Taylor correction: z_i=1−EC_i; valid mean series J_K=Σ_iΣ_{k≤K}z_i^k/k−target≤R_J. Linear R1 fails H/H×H −.037884229785/−.075768459570. Mean-quadratic B2=Σ(z+z²/2)−target positive all16 w4 rows, min H +.0470507426,H×H.094101485,Hdef.113497399,p1.194528442,p2.226114669,p*.249404615,S62.204982353; own B2≤R_J all rows/B2>0 all; H K3.070388,K4.077602,tail.03420. But K2=B2+½ΣVar(C_i) is lower bound on R2=ΣE[−lnC_i]−target only, NOT R_J. Own check K2>R_J at12/16 rows: p1.22021687>.20499990,p2.26564849>.23469653,p1³.66065062>.61499971,S62.25064383>.21074461,p*.30160893>.25273391,p1⊗p2.48586537>.43969643,S20.22788256>.19338871 etc; K2≤R2 all; K2≤R_J only Var0 H/Hdef/uniform/H×H. w5/w4 flag w3 K2≤R_J false. No proof B2>0/R_J>0 uniformly; needs mean collision/KKT/higher moments; variance proves R2 not R_J; no negative R_J/B2/K2 counterexample. Q tangent cubic: Q_C0=1−lnC0−Cfull/C0−target≤R_full valid; min H .002224761133,p_outer .002224811229,H×H.150591719,uniform3.856718409,p1⊗p2.463269207,p1³.607570697. Pod S w1 134 LP vertices min H .00222473747,max.5569;100 mixtures min H;H-ray min.00242973; best valid near-H SLSQP .002224737436 p_min−1.12e−13 numeric not counterexample; diverged SLSQP−7e31 filtered invalid; negative_found False. Pod S w3 extreme faces 8 hyperplanes/cosets minH .002224761;n6 products.150591719;random LP vertices.40565;reweighted.38060;200 low-point mixtures.0562974>H; H/p_outer min; no Q<0/below-H. Pod S w2 19608 lines→29 orbits→8 allowed patterns all Cfull>0,Rfull>0,L>0; p_outer L.002224811/Rfull2.184750498; max L.455370; H×H→p_outer ray Rfull.1625→2.1848 positive;780 products positive. Phase21 Handelman carried: full586 degree≤3 orbit-sum sampled LP numerically infeasible,rounded Farkas q.y−.00122398<0,min A^Ty+1.184e−9; but float error bounds epsq~1.13e−5,epsA~1.09e−11,||y||1~108 comparable to margins ⇒ signs not rigorously preserved, only strong numeric obstruction at samples; no exact/invariant pointwise proof/no global Q≥0 proof/no Q<0 counterexample. Restricted41 LP used non-P3 points p≥0 failed not evidence; lead M300 Unknown/timeout no verified dual; no SOS/Handelman/global dual certificate. Carried m4 Q_H² product225 best/no≥226/alpha∈[225,299] open; alpha(Q_H²)=21 oldQ3; m4 phase13 alpha valid; no new Theta bound. Receipts rj_q_phase22_audit.json,phase22_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase22/pod_v_verify/c7-v-w1/submission.json
  - runs/phase22/pod_v_verify/c7-v-w1/README.md
  - runs/phase22/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash534cbbf3...116 files; R_J own values match; Pod E449 points any≤0 False below_H False min H; B1 H−.037884,H×H−.075768; B2 min H+.0470507426; B2≤R_J; K2>R_J 12/16 rows p1.220217> .2049999,p2.265648>.234697,p1³.66065>.615,S62.25064>.21074,p*.301609>.252733,S20.22788>.19339; K2≤R2 only; Q values/structure positive; noQ<0

### P22-CORR-REGISTER — Phase-22 corrections register

- **Pod/source:** V (phase22 corrections register)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** CORRECTED/OPEN (B2 VALID MEAN BOUND≤R_J POSITIVE TESTED MIN H+.04705; K2 VARIANCE VALID ONLY R2 NOT R_J; R_J POSITIVE ALL WIDENED TESTS MINH .0812512111; W1 N2 CURRENT P2 .2346965315, TRANSIENT +.09461820 OVERWRITTEN NOT CITABLE; NO COUNTEREXAMPLE; NO PROOF B2/R_J≥CN; Q SEARCH NO Q<0/BELOW-H WITH INFEASIBLE SLSQP OUTLIERS FILTERED; ALL8 STRUCTURED P6 PATTERNS POSITIVE; NO EXACT/GLOBAL Q CERT/COUNTEREXAMPLE; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-22 corrections: (a) BOUNDS: z_i=1−E C_i∈[0,2/3]; −ln(1−z)≥z+z²/2 ⇒ B1:=Σz−target≤B2:=Σ(z+z²/2)−target≤R_J≤R2≤H−L valid. B2 valid mean-Taylor lower bound, NOT variance; positive all tested min H+.0470507426,H×H+.094101485,Hdef.113497399,p1.194528442,p2.226114669,p*.249404615,S62.204982353; B1 linear fails H−.037884/H×H−.075768. Pointwise B2 fails p>p*≈.75187 and deterministic rows; no uniform proof B2≥cn; mean-only series route; KKT/potential missing. (b) VARIANCE ERROR: K2/T2mom=B2+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target≤R2 valid ONLY for R2, NOT for R_J. K2>R_J many rows: w1 count12/16 including p1.22021687>.20499990,p2.26564849>.23469653,p1³.66065062>.61499971,S62.25064383>.21074461,p*.30160893>.25273391,p1⊗p2.48586537>.43969643,S20.22788256>.19338871; w5 count9/15; w4 count9/15; w2 count9/14 stored rows (sets differ); K2≤R2 all rows; K2≤R_J only Var=0 H/Hdef/uniform/H×H. H Var=0 so variance cannot rescue H; variance helps R2 truncations not mean-only R_J lower bound. K2>R_J is NOT counterexample to R_J (invalid as R_J bound); all R_J positive tested; no negative R_J/B2/K2 counterexample. (c) R_J wider search: Pod E w2 449 points any_RJ≤0 False/below_H False/min H .0812512111; n2 min .19217031 at s=.6 (>H, not below-H); n3 min H; nonproduct n6 λ.8 R_J.51496632 (/n.08582772),λ.5.74813596 positive; Pod E w1 current n1 p1.2049999034; n2 best p2.2346965315 (17 starts); w2 final audit current wider_rj_search.json verified p sum1,min0,Wp dev4e−16; earlier transient n2 +.09461820 overwritten before final—DO NOT CITE; n3 1200 mixtures/200 dirs minH; products positive H×H.16250242,H³.24375363,p1⁴.81999961,p2².46939306,S20².38677742,p2³.70408959,p1⁵1.02499952,p1⁶1.22999942,p1²⊗p2.64469634,p1²⊗p2².87939287,H⊗p1.28625111,H⊗p2.31594779. No negative/below-H; finite/nonexhaustive; H sampled min; no uniform/global proof. (d) Q search: NO Q<0/R_full≤0/below-H; known H min .002224737470 at C0*.404881748688 (w1/w2/w4) or H/p_outer tie .002224761133 at C0*.404881769889 (w3); p_outer .002224811229; H×H.150591726; uniform3.856718409; 134 P3 LP vertices minH support49;100 mixtures minH;60 H rays min.002429727;780 products lowest L.039891621; K-second mixtures positive. (e) SLOPPY SLSQP OUTLIERS: w1 vertex0/5/8/9/mix4 giant negative L(−5.96e26,−7.09e31,−2.46e14,−4.43e12,−6282) are status4/8 with p_min hugely negative(−126,712,102;−4,671,790,183;−4619.5;−1200;−2.29) infeasible/diverged negative-mass runs—filtered, NOT Q<0 counterexamples; near-H best valid SLSQP p_min−1.12e−13 numeric tolerance not counterexample; negative_found False. (f) STRUCTURED P6 HYPERPLANES: 8 allowed patterns independently verified (w3 direct D6=729, w4 exact); all positive Z=12.6035613368; p_outer(0,2,2,2) L.002224811 ties/near H; next (0,1,2,3).017458537; all Cfull>0,Rfull>2.1,L>0; finite structured family only no global proof. (g) Phase21 Handelman caveat carried: full586 degree≤3 orbit-sum LP numerically infeasible,Farkas raw/rounded verified, but float error bounds epsq~1.13e−5,epsA~1.09e−11,||y||1~108 comparable to strict margins⇒no rigorous interval/exact certificate; numerical obstruction only, NOT Q<0 counterexample/NOT Q≥0 proof; restricted41 off-simplex & lead300 status4 invalid; no SOS/PSD/Gram/degree4+/other multipliers. (h) Root status: Pod E root18:25:44 complete PHASE22_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root18:25:41 complete PHASE22_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER; Phase22 dirs Pod E/S/V only; Pod L/A/T absent; Pod V w1/w3/w4/w5 submissions present; w2 submission absent final build (covered via messages); H×H↔p_outer interior uncomputed; w5 audits pass; Pod V no pycache. (j) w2 final residuals: w5 report boilerplate 'Truncated -ln series lower bounds RJ_K<=R_J for all rows/variance essential' stale contradictory to corrected critical conclusion—root uses critical conclusion; w4 collision_moments.json/README p1^6 R2_from_moments=1.2299994204 equals R_J but exact R2=6*.2639630262=1.5837781572 (K10 lower>=1.58184), likely analytic-product R2 artifact; root doesn't use R2 p1^6; B2 p1^6 1.167171/RJ correct; root item4 'H unique T1 mean negative' vs H×H-.075768 qualify; JSON analytic_obstruction level index off-by-one minor; brief variance inequality false corrected. w2 submission final7 arrived integrated. (i) Carried: cH stands corrected Phase20 mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH; old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; support bound refuted global H×H; E[Z] identity false p2; R_full/R_J/R2/Rphi positive tested; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase22 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_s_spectral/PHASE22_RESULTS.md
  - runs/phase22/pod_v_verify/c7-v-w1/submission.json
  - runs/phase22/pod_v_verify/c7-v-w3/submission.json
  - runs/phase22/pod_v_verify/c7-v-w4/submission.json
  - runs/phase22/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - B2 H+.0470507426,H×H+.094101485; B2≤R_J; K2>R_J p2.26564849>.23469653,S62.25064383>.21074461,p*.30160893>.25273391 etc; K2≤R2; w2 449 points anyRJ≤0 False below_H False; Q H min .002224737470 or .002224761133; 8 hyperplane patterns positive p_outer min.002224811; SLSQP giant negatives infeasible filtered; no proof

### P22-B2-VALID-MEAN-TAYLOR-LOWER-BOUND — B2=Σ_i[z_i+z_i²/2]−target with z_i=1−E C_i is a VALID lower bound on R_J: R_J=Σ−ln(1−z_i)−target≥Σ(z_i+z_i²/2)−target=B2; independent receipt280 reproduces B2; positive all tested min H +.047050743; H×H .094101485; no uniform proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID  |  **Auditor:** c7-v-w2
- **Claim:** z_i=1−E C_i∈[0,2/3]; for z∈[0,1), −ln(1−z)=Σ_{k≥1}z^k/k≥z+z²/2. Hence R_J=Σ−ln(E C_i)−target=Σ−ln(1−z_i)−target≥B2:=Σ_i[z_i+z_i²/2]−target. This is a deterministic mean-only bound, no variance. My independent receipt outputs/280_B2_K2_check.txt reproduces B2 from EC,target for all rows where EC stored (H×H separate known): min H .0470507425867; H×H .094101485; Hdef .113497399; uniform n1 .530124693,n3 1.590374078;p1 .194528442;p2 .226114669;S62 .204982353;S65 .225525684;p* .249404615;S20 .189770421;p1³ .583585325;p1⊗p2 .420643111; B2≤R_J all checked. Linear T1=Σz_i−target fails H −.037884 (also H×H −.075768); passes Hdef .004528,S62 .168173,p* .219403,p2 .181092,S20 .163242,uniform .981709;p1 .152402. B2 positive all16 tested w4/w5; no negative. H EC=[.5878471828,1,1],Var≈0; mean-curvature ½(z1²)=.08495 flips T1; B2 .0470507,B3 .070388,B4 .077602→R_J .081251. Valid inequality proved; positivity at tested points lab evidence; uniform B2≥cn unproved.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_e_entropy/LEDGER.md
  - runs/phase22/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase22/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - −ln(1−z)=Σz^k/k≥z+z²/2 for z∈[0,2/3]; E C_i=1−z; sum−target gives B2≤R_J
  - No variance in B2; mean-only deterministic z; B2 min H; B2 positive tested only; no uniform proof
  - B2≤R_J≤R2≤Rφ≤H−L; conditional only
- **Exact checks / receipts:**
  - MY receipt280 B2=p1 .194528442,H .047050743,S62 .204982353,p* .249404615,p2 .226114669; B2≤RJ all
  - min B2 H .04705074; linear T1 H −.037884; quadratic term .084935; B2 positive all16
  - B2 values match w3/w4/w5/root
- **Proof gaps:**
  - B2≤RJ valid; B2 positive tested but no uniform lower bound B2≥cn; no proof R_J≥0; no counterexample; no Θ.
- **Prior-art note:**
  - Phase22 w1/w3/w4/w5
- **Notes:**
  - Valid mean-Taylor bound; min H .04705; uniform proof missing.

### P22-VARIANCE-K2-NOT-RJ-LOWER-BOUND — T2^mom=K2=B2+½ΣVar(C_i)=ΣE[(1−C)+(1−C)²/2]−target is valid for R2 ONLY, NOT a lower bound on R_J; exceeds R_J at 9/14 stored rows in my receipt280 (13/19 w5): p1 .220217>.2049999,p2 .265648>.234697,S62 .250644>.210745,p* .301609>.252734,S65 .273428>.232442,S20 .227883>.193389,p1³ .660651>.615,p1⊗p2 .485865>.439696; variance helps R2; proposed R_J≥K2 is FALSE

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** E[(1−C_i)²]=z_i²+Var(C_i). K2:=Σ_iE[(1−C_i)+(1−C_i)²/2]−target=B2+½Σ_iVar(C_i). Since E[−ln C_i]≥E[(1−C_i)+(1−C_i)²/2], K2≤R2=ΣE[−lnC_i]−target; but R_J=Σ−ln(E C_i)−target≤R2 and K2 is not ordered below R_J. My independent receipt outputs/280_B2_K2_check.txt: K2>R_J at p1 (.220216874>.204999903), p2 (.265648492>.234696531), p1² (.440433749>.409999807), p1³ (.660650623<.614999710), p1⊗p2 (.485865366>.439696435), S62 (.250643832>.210744610), S65 (.273428018>.232441664), p* (.301608929>.252733911), S20 (.227882558>.193388709): 9/14 rows with stored EC/Var; w5 says 13/19 rows incl BranchA,p1⁴,p2²,p1²⊗p2; K2≤R_J only at H/Hdef/uniforms/H×H where Var=0 or tested truncation. Therefore the Phase22 brief's proposed variance inequality R_J≥B2+½ΣVar is FALSE; variance/second moments lower-bound R2, not mean-only R_J. w3/w4/w5/root corrected; w5 detailed critical conclusion correct. Residual contradiction in w5 report boilerplate POSITIVE/NEGATIVE lines still says 'Truncated -ln series lower bounds RJ_K≤R_J for all rows' and 'variance essential'—must be deleted/corrected; detailed conclusion says NOT R_J. K2 positive tested is not proof R_J positivity.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/members/c7-e-w3/outputs/01_moment_bounds.json
  - runs/phase22/pod_e_entropy/members/c7-e-w4/outputs/collision_moments.json
  - runs/phase22/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase22_report.txt
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
- **Laws checked:**
  - K2≤R2 by pointwise series E[(1−C)^k]; K2=B2+½ΣVar; variance only in R2-type moments
  - R_J uses means only: Σ−ln(E C)=Σ[z+z²/2+...]; no Var term; K2 can exceed R_J; receipt280 counterexamples
  - Proposed R_J≥K2 false; variance helps R2 only; K2 positivity not R_J proof
- **Exact checks / receipts:**
  - MY receipt280: p1 K2 .220216874>RJ .204999903; p2 .265648492>.234696531; S62 .250643832>.210744610; p* .301608929>.252733911; 9 rows K2>RJ of14 stored; w5 13/19 incl products
  - formula B2,K2 match outputs; B2≤RJ all; K2≤R2 all w3/w4 tested
  - w5 critical conclusion correct but boilerplate lines28-33 contradictory stale
- **Proof gaps:**
  - R_J≥K2 variance inequality false; K2 valid R2 only; w5 report boilerplate must be fixed; no uniform R_J/B2 proof; no Θ.
- **Prior-art note:**
  - Phase22 brief proposal; w3/w4/w5 correction
- **Notes:**
  - Variance terms help R2 not R_J; K2 can exceed RJ.

### P22-NO-RJ-NEGATIVE-WIDER-SEARCH — Wider search/optimization finds no R_J≤0 and no point below H .0812512111: w1 n1 p1 .20499990,n2 p2 .23469653(17 starts current JSON),n3 H with1200 mixtures+200 kernel dirs; products n4–6 positive; w2 449 points incl n3 120 LP vertices+120 mixtures+80 deformed-H,n2 80 LP+30 mix,other s positive,n6 nonproduct λ.8 RJ .51496632/λ.5 .74813596; min H; finite/nonexhaustive; no proof/counterexample

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** All wider tests R_J>0, min H u1 .0812512111; no R_J≤0, no below-H found. w1: n1 p1 .2049999034; n2 p2 .2346965315 17 starts (current wider_rj_search.json n2 min at p2; I verified best_p sum1,min0,Wp deviation4e−16; earlier transient n2 .094618 was overwritten—not final); n3 H .0812512111 from1200 random P3 mixtures+200 kernel directions×5 steps; products p1⁴ .81999961,p2² .46939306,S20² .38677742,p1²⊗p2 .64469634,H×H .16250242,H³ .24375363,p1⁵1.02499952,p1⁶1.22999942,p2³.70408959,p1²⊗p2².87939287,H⊗p1 .28625111,H⊗p2 .31594774; min per n H/H^m .02708374. w2 449 points: u1 n3 120 random LP vertices,120 mixtures,80 deformed-H (1−t)H+tq t log-uniform1e−4..0.9 + base H/uniform/p1³/p1⊗p2; n2 80 LP vertices+30 mixtures+p2/p1²; other s Hdef R_J .56/.57/.58/.59/.60=.09003440/.10805604/.12685084/.14638481/.16662106; n3 grid .56/.58/.60=.43176791/.28041472/.25273391; n2 grid min .1921703130 at .60; nonproduct n6 mixture λ=.8 H×H+.2 H2×H2 R_J .5149663211 (/n .08582772; EC [.507745,.785630,.926380,.531042,.920563,.989483]) and λ=.5 .7481359640 (/n .12468933), raw-W sequential p_y once; no negative/below-H; any_R_J_le_0=false,below_H=false. Tests finite/nonexhaustive; no global proof; no certified counterexample. H×H .16250242; H s=.6 .16662106; p1 .20499990;p2 .23469653;S62 .21074461;S65 .23244166;p* .25273391;S20 .19338871;uniform .70359941/1.40719882/2.11079823;BranchA .20850467.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_e_entropy/members/c7-e-w1/outputs/wider_rj_search.json
  - runs/phase22/pod_e_entropy/members/c7-e-w1/outputs/collision_moments.json
  - runs/phase22/pod_e_entropy/members/c7-e-w2/outputs/01_wider_rj_search.json
  - runs/phase22/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase22_report.txt
- **Laws checked:**
  - R_J sequential conditional collision means; exact evaluator matches known; tensor additive products
  - w1 SLSQP multistart n1/n2/n3, mixtures/kernel directions; w2 random LP vertices/mixtures/deformed H/other s/nonproduct n6; w4 products/moments
  - All tested R_J>0 and ≥H; min H; local/finite not global proof; no counterexample
- **Exact checks / receipts:**
  - w1 current n2 p2 .2346965315, sum1/min0/Wp dev4e−16 verified; n3 H; products values; w2 449 any_R_J_le_0=false below_H=false min H .0812512111; n6 λ.8 .51496632
  - w2 other-s values and n2 grid min .19217031; w4/w5 independent R_J known values min H; all19 positive
  - No R_J≤0/below-H; finite/nonexhaustive; no global proof
- **Proof gaps:**
  - Negative coverage only; finite/nonexhaustive; no below-H/negative; no uniform proof; no Θ.
- **Prior-art note:**
  - Phase22 w1/w2/w4/w5; Phase18
- **Notes:**
  - No negative/below-H found; min H; local/finite.

### P22-ANALYTIC-OBSTRUCTION-POINTWISE-B2-FAILS — Pointwise B2 fails at deterministic-adjacent prefixes (p=1,z=0, energy share positive); w3 minimal-z h(p)=2p(1−p)+½[2p(1−p)]²−p ln1/s<0 for p>.75187, h(1)=−.58886; H levels2,3 target share .150012 each paid by i1 z=.412153 term .497063 vs total target .450037; KKT/coverage/support≤3 no relation z_i/E[a]; prefix sums H .347,.197,.047 empirical; no uniform proof/KKT/potential

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w3 analytic obstruction: pointwise lower bound B2 per prefix fails all deterministic-adjacent prefixes: if p=Pr(adjacent|prefix), conditional row collision C≤? z=1−EC≥2p(1−p)? w3 derives minimal z h(p)=2p(1−p)+½[2p(1−p)]²−p ln1/s<0 for p>.75187 (u1), h(1)=−ln1/u1? h(1)=−.5888626058<0. At H levels2,3 deterministic-adjacent p=1 have z=0 while energy share positive; target share .150012 each; paid only by level1 z=.412153 term .497063 vs total target .450037; prefix sums S_L H .347,.197,.047 positive empirical only. KKT/coverage/support≤3 give no relation E C_i/z_i to E[a]; H boundary deterministic, ordinary Hessian unusable. Exact missing lemma: global KKT/potential compensation B2≥E[a]ln1/s+cn or R_J≥cn; prefix surplus S_L≥φ(L); none proved. No uniform proof; no counterexample. B2 valid and positive tested only; pointwise decomposition fails, so need cross-coordinate global argument.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - Pointwise B2 per prefix fails when deterministic-adjacent rows p=1 z=0 energy share positive; h(p)<0 p>.75187; H levels2,3 target share .150012 each vs level1 term .497063; total target .450037
  - KKT/coverage/support≤3 no z_i/E[a] relation; H boundary no Hessian; prefix sums empirical only
  - No uniform proof; B2 validity only sum-level; no counterexample
- **Exact checks / receipts:**
  - w3 h(1)=−.58886; threshold p>.75187; H z1=.4121528 term z+z²/2=.497063; target .450037; H prefix sums .347,.197,.047
  - root/w3 obstruction consistent; B2 min H .04705 positive; no proof; no negative
  - w5 independent R_J/moments positive; no counterexample
- **Proof gaps:**
  - Pointwise B2 fails at deterministic-adjacent prefixes; no global KKT/potential proof B2≥cn; prefix sums empirical; no counterexample; no Θ.
- **Prior-art note:**
  - Phase22 w3/w5
- **Notes:**
  - Pointwise fails; global compensation missing; no uniform proof.

### P22-NO-UNIFORM-PROOF-CONDITIONAL — No uniform proof R_J≥cn or B2≥cn; no global KKT/potential/prefix compensation; no certified counterexample R_J≤0; B2 valid positive tested min H .04705; variance K2 false for R_J; wider search local/nonexhaustive; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** No uniform proof R_J=Σ−ln(E C_i)−target≥cn or B2=Σ[z+z²/2]−target≥cn; no global KKT/potential/prefix compensation; pointwise B2 fails deterministic-adjacent; variance terms do not help R_J (K2 valid R2 only); no certified-global counterexample R_J≤0 or belowH; all tested R_J positive min H .0812512111; B2 positive all16 min H .04705074; wider searches finite/nonexhaustive; H boundary deterministic; C2=C3=1; per-coordinate delta negatives. Missing: global bound on Σ(z_i+z_i²/2) vs E[a]ln1/s, or KKT/potential lower bound, or certified counterexample. Conditional only: R_J≥c n (or B2≥c n)⇒H−L≥c n (R_J≤B2? B2≤R_J≤H−L; B2≥cn⇒R_J≥cn⇒H−L≥cn)⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via Phase7; H c=.027083737⇒β=.022583; all unproved. No unconditional Θ; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_e_entropy/LEDGER.md
  - runs/phase22/pod_e_entropy/BLOCKER.md
  - runs/phase22/pod_e_entropy/members/c7-e-w3/README.md
- **Laws checked:**
  - R_J≥B2 valid; B2≥cn implies R_J≥cn; R_J≤R2≤H−L valid; conditional TRMI chain
  - No uniform proof KKT/potential/prefix; pointwise fails; search finite; no counterexample
  - conditional only; no unconditional Θ
- **Exact checks / receipts:**
  - B2 min H .04705074; R_J min H .08125121; wider w1/w2/w4/w5 no negative; K2>RJ counterexamples; h(p)<0 p>.75187
  - β=.022583 for c=.027083737; K1 .092765173 gap .000491897; no unconditional
  - root honest no proof; w5 PASS5/5; no counterexample
- **Proof gaps:**
  - No uniform R_J/B2 proof; no KKT/potential; pointwise fails; variance invalid for R_J; search finite; no counterexample; no Θ.
- **Prior-art note:**
  - Phase22 w1-w5
- **Notes:**
  - No proof; B2 min H; no negative; conditional only.

### P22-ROOT-DOCS-AUDIT — Root Pod E PHASE22 corrected honest: B2 valid≤R_J min H .04705; variance K2 valid only R2, exceeds R_J 13/19; no negative/below-H; w1 n2 p2 .23469653 current; no uniform proof/no Θ; residual w5 report boilerplate contradiction (still says RJ_K≤R_J all rows / variance essential), w4 p1^6 R2 artifact=1.229999=equal R_J should ≈1.58378, H 'unique T1 negative' vs H×H, JSON level index off-by-one i=1,2 vs actual2,3; minor, root main corrected

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE22_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON: no negative R_J/below-H in wider w1/w2/w4/w5; min H .0812512111; B2 valid≤R_J positive all16 min H .047050743; T1 fails H/H×H; variance K2=T2^mom valid only R2, NOT R_J, exceeds R_J13/19 rows (p1 .220217>.2049999,p2 .265648>.234697,S62 .250644>.210745,S65 .273428>.232442,p* .301609>.252734,S20 .227883>.193389 etc); w3 analytic obstruction pointwise B2 fails; no uniform proof/counterexample; conditional only; no unconditional Θ; corridor unchanged; w5 PASS5/5; w1 current n2 p2 .2346965315 (I verified current wider JSON sum/min/Wp; earlier transient .094618 overwritten not final); w1 n3 H; w2 449 no negative; w4 16 candidates. **Residual artifacts/doc issues:** (i) w5 report detailed critical conclusion correct (K2 not R_J; >RJ 13/19) but bottom boilerplate POSITIVE/NEGATIVE steps still says 'Truncated -ln series lower bounds RJ_K≤R_J for all rows' and 'variance essential'—contradictory stale text must be deleted; root correctly uses critical conclusion. (ii) w4 collision_moments.json p1^6 R2_from_moments=1.2299994204 equals R_J; exact R2=6*.2639630262=1.5837781572 (K10 lower ≥1.58184); w4 README table footnote says R2 K10 missing-tail approximation but p1^6 value is wrong/equals RJ; root does not use R2 p1^6, B2/RJ p1^6 correct. (iii) root item4 'H unique T1 mean negative' vs item2 H×H T1 −.075768; should say H (and H×H)/n≤3 unique; minor. (iv) user brief proposed variance moment bound is false for R_J; corrected in root/w3/w4/w5; root item2 corrected. (v) JSON analytic_obstruction says H levels 'i=1,2 ... paid only by i=0' while markdown says actual levels i=2,3 paid by i=1; off-by-one index in JSON; minor. (vi) w1 README n2 p2 consistent current; no final issue. No proof overclaim; root honest; no other entropy claims.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_e_entropy/LEDGER.md
  - runs/phase22/pod_e_entropy/POD_REPORT.md
  - runs/phase22/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase22_report.txt
  - runs/phase22/pod_e_entropy/members/c7-e-w4/outputs/collision_moments.json
- **Laws checked:**
  - Root B2 validity/variance correction/no negative/no proof match receipt280/w3/w4/w5; w1 n2 current verified
  - w5 boilerplate contradiction; w4 R2 p1^6 artifact; H unique T1 overstatement; JSON index off-by-one
  - root honest no proof/no counterexample/no Θ; conditional only
- **Exact checks / receipts:**
  - receipt280: B2 min H .047050743; K2>RJ p1 .220216874>.204999903,p2 .265648492>.234696531,S62 .250643832>.210744610,p* .301608929>.252733911; B2≤RJ all
  - w5 PASS5/5 detailed critical; boilerplate lines28-33 contradictory; w4 p1^6 R2 1.2299994204 vs exact1.5837781572; root not using
  - w1 current n2 p2 .2346965315 sum1/min0/Wp dev4e−16; w2 449 no negative; B2 positive16; corridor unchanged
- **Proof gaps:**
  - Root main corrected honest; residual w5 boilerplate/w4 R2 p1^6/H wording/JSON indices; no uniform proof; no counterexample; no Θ.
- **Prior-art note:**
  - Pod E phase22 roots/w1-w5
- **Notes:**
  - Main correction applied; stale w5 boilerplate and w4 R2 artifact noted.

### P22-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_J/B2/R2/Rφ/R_full/Rrep≥cn/true entropy gap/weak TRMI; no certified counterexample; no exact Handelman/SOS certificate (phase21 numeric only); cH stands; prior phase20/19/18/16/15/14/CE/Fourier/alpha/K1 unchanged; alpha108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase22; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/B2/R2/Rφ/R_full/Rrep uniform positivity, Λ lower bound all unproved; no certified-global counterexample; no R_J≤0/below-H found; B2 valid but only positive tested; variance inequality R_J≥K2 false; no exact Handelman/SOS certificate (phase21 only robust numeric obstruction of degree≤3 orbit-sum LP). Prior: phase21 full586 Handelman evaluation LP numerically infeasible with Farkas raw/rounded; not exact rational/interval, no SOS/Gram/degree4, no Q<0; phase20 finite-DAG Bellman equivalence W harmonic/V exact/min root harmonic/root≤1 iff R≥cn; c_cap=.01914983 retracted double p_y; corrected mixture R_full=.403201620267,R_rep=.502365052926>cH; c_H=.027083737 stands; H/H×H tightest tested per-coordinate; phase19 V=1 false/canonical equivalence; phase18 R_full valid H−L/R_J valid≤R2 positive tested min H .08125121 no negative; phase17 R_J valid/R_full corrected; phase16 E Z identity false p2 actual .6174995 vs candidate .6129735 actual Rrep positive tested; phase15 support-size bound REFUTED global H×H EL2.1969648>HYX1.4881434; phase14 Rφ/R2 valid positive tested; phase11 CE binary refuted; phase12 Fourier-width refuted/Gibbs upper; phase13 finite m4 alpha direct closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional only; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_e_entropy/LEDGER.md
  - runs/phase22/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No uniform R_J/B2/R2/Rφ/Rfull/Rrep proof; B2 valid; K2 only R2; no certified counterexample; no Θ
  - prior phases corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - root B2 min H .04705; R_J min H .08125121; variance K2>RJ counterexamples; no negative; K1 constants unchanged
  - phase21 numeric Handelman only; phase20 cH stands; alpha108 never upper; corridor unchanged
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/R_J/B2/R2/Rφ/Rfull/Rrep unproved; variance moment route false for R_J; no counterexample; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–21; Phase22
- **Notes:**
  - No solution; B2 valid mean-only bound; variance helps R2 only; min H.

### P22-Q1 — Structured P6 uniform hyperplanes K^⊥: 8 patterns, C_full/T/R_full/tangent Q positive; p_outer min; no counterexample.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE STRUCTURED CERTIFICATE (ALL8 REPRODUCED)  |  **Auditor:** c7-v-w3
- **Claim:** Structured P6 uniform hyperplanes K^⊥: 8 patterns, C_full/T/R_full/tangent Q positive; p_outer min; no counterexample.

### P22-Q2 — Broader search for Q<0/below-H on P3/P6 products/extreme faces; SLSQP artifacts.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EMPIRICAL NEGATIVE / SLSQP OUTLIERS INFEASIBLE  |  **Auditor:** c7-v-w3
- **Claim:** Broader search for Q<0/below-H on P3/P6 products/extreme faces; SLSQP artifacts.

### P22-Q3 — R_J values on structured P6 hyperplane/mixture points; any negative R_J.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LIMITED R_J VALUES POSITIVE / NO PROOF  |  **Auditor:** c7-v-w3
- **Claim:** R_J values on structured P6 hyperplane/mixture points; any negative R_J.

### E22-01 — New valid mean-Taylor lower bound B2: for x∈(0,1], −ln x≥(1−x)+(1−x)^2/2. With z_i=1−E C_i, B2:=Σ_i[z_i+z_i²/2]−target is a valid lower bound B2≤R_J (since −ln(E C_i)≥z_i+z_i²/2). Positive all 16 tested candidates; minimum H n3 u1 B2=.0470507426 (z=.412152817,z+z²/2=.49710756,target .45003705); H×H .094101485; Hdef s=.6 .113497399; S20 .189770421; p1 .194528442; S62 .204982353; S65 .225526; p2 .226114669; p* .249404615; p1³ .583585; uniform n1 .530125,n3 1.590374; p1⁶ 1.167171. Linear B1=Σ(1−EC)−target fails at H −.03788423 (and H×H −.075768); H quadratic mean-curvature term ½(.412153)²=.084935 flips to positive; higher z-terms B3 .070388,B4 .077602→R_J .081251. My audit_moment_ordering.out confirms B2≤R_J all15 rows, B2_gt_RJ empty, min B2 .0470507426 H. Valid new relaxation; positive tested only; NO uniform proof/no negative counterexample. Proving uniform B2≥cn suffices for R_J≥cn⇒conditional Theta.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID NEW B2≤R_J MEAN-TAYLOR BOUND: POSITIVE ALL TESTED MIN H +.04705074; B1 FAILS H -.037884 BUT QUADRATIC CURVATURE +.084935 FLIPS; UNPROVED UNIFORM; NO NEGATIVE COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** New valid mean-Taylor lower bound B2: for x∈(0,1], −ln x≥(1−x)+(1−x)^2/2. With z_i=1−E C_i, B2:=Σ_i[z_i+z_i²/2]−target is a valid lower bound B2≤R_J (since −ln(E C_i)≥z_i+z_i²/2). Positive all 16 tested candidates; minimum H n3 u1 B2=.0470507426 (z=.412152817,z+z²/2=.49710756,target .45003705); H×H .094101485; Hdef s=.6 .113497399; S20 .189770421; p1 .194528442; S62 .204982353; S65 .225526; p2 .226114669; p* .249404615; p1³ .583585; uniform n1 .530125,n3 1.590374; p1⁶ 1.167171. Linear B1=Σ(1−EC)−target fails at H −.03788423 (and H×H −.075768); H quadratic mean-curvature term ½(.412153)²=.084935 flips to positive; higher z-terms B3 .070388,B4 .077602→R_J .081251. My audit_moment_ordering.out confirms B2≤R_J all15 rows, B2_gt_RJ empty, min B2 .0470507426 H. Valid new relaxation; positive tested only; NO uniform proof/no negative counterexample. Proving uniform B2≥cn suffices for R_J≥cn⇒conditional Theta.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md §0.2
  - runs/phase22/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase22/pod_e_entropy/members/c7-e-w3/outputs/01_moment_bounds.json
  - runs/phase22/pod_v_verify/c7-v-w4/outputs/audit_moment_ordering.out
- **Laws checked:**
  - −ln(1−z)≥z+z²/2 for x=1−z=E C_i∈(0,1]
  - B2 uses mean EC only; valid ≤R_J; positive all tested min H .04705
  - B2 uniform proof would imply RJ uniform and conditional Theta; no proof yet
- **Exact checks / receipts:**
  - audit_moment_ordering.out B2≤RJ all15 rows no violations; min B2 .0470507426 H; values match Pod E w3/root; independent arithmetic. Valid new bound; no proof/counterexample.
- **Proof gaps:**
  - No uniform B2≥cn/RJ≥cn proof; pointwise B2 fails deterministic-adjacent rows; KKT/potential needed; no negative found.
- **Prior-art note:**
  - Phase17 RJ; phase22 Pod E w3/w4/root.

### E22-02 — CORRECTION/REFUTATION of K2≤R_J and raw-moment TK≤R_J claims: K2=B2+½ΣVar(C_i)=Σ_iE[(1−C_i)+(1−C_i)²/2]−target is a valid lower bound on R2=ΣE[−ln C_i]−target, NOT on R_J. Since −ln C≥(1−C)+(1−C)²/2 pointwise, K2≤R2; but K2 can exceed R_J; B2+½ΣVar≤R_J is FALSE. Independently checked Pod E w3 15 rows: K2>R_J in 9 rows, e.g. p1 .220216874>.204999903 (diff.015217),p2 .265648492>.234696531 (diff.030952),p1² .440433749>.409999807,p1³ .660650623>.614999710,p1⊗p2 .485865366>.439696435,S62 .250643832>.210744610,S65 .273428018>.232441664,p* .301608929>.252733911 (diff.048875); w5 says 13/19 rows. At H Var(C_i)=0 so K2=B2=.04705074; H is worst for both; variance is zero at H so variance cannot rescue worst RJ. Raw-moment truncation TK=Σ_{j≤K}E[(1−C)^j]/j−target likewise valid ≤R2, not necessarily ≤R_J; w1 collision_moments old note 'R_J>=TK' is stale/wrong (p2 TK2 .265648>RJ .234697); w1/w3 README final/root corrected: T_K^mom only R2, B2 is valid RJ mean-series. No overclaim in final root. This is a valid negative correction of a candidate variance proof route; does not refute B2/RJ/R2 positivity.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED/OVERCLAIM CORRECTED: K2=B2+½ΣVAR AND RAW TK ARE LOWER BOUNDS ON R2 ONLY, NOT R_J; K2>RJ 9/15 W3 (13/19 W5), P2 .265648>.234697; VARIANCE HELPS ONLY R2; B2 VALID RJ; FINAL ROOT CORRECTED  |  **Auditor:** c7-v-w4
- **Claim:** CORRECTION/REFUTATION of K2≤R_J and raw-moment TK≤R_J claims: K2=B2+½ΣVar(C_i)=Σ_iE[(1−C_i)+(1−C_i)²/2]−target is a valid lower bound on R2=ΣE[−ln C_i]−target, NOT on R_J. Since −ln C≥(1−C)+(1−C)²/2 pointwise, K2≤R2; but K2 can exceed R_J; B2+½ΣVar≤R_J is FALSE. Independently checked Pod E w3 15 rows: K2>R_J in 9 rows, e.g. p1 .220216874>.204999903 (diff.015217),p2 .265648492>.234696531 (diff.030952),p1² .440433749>.409999807,p1³ .660650623>.614999710,p1⊗p2 .485865366>.439696435,S62 .250643832>.210744610,S65 .273428018>.232441664,p* .301608929>.252733911 (diff.048875); w5 says 13/19 rows. At H Var(C_i)=0 so K2=B2=.04705074; H is worst for both; variance is zero at H so variance cannot rescue worst RJ. Raw-moment truncation TK=Σ_{j≤K}E[(1−C)^j]/j−target likewise valid ≤R2, not necessarily ≤R_J; w1 collision_moments old note 'R_J>=TK' is stale/wrong (p2 TK2 .265648>RJ .234697); w1/w3 README final/root corrected: T_K^mom only R2, B2 is valid RJ mean-series. No overclaim in final root. This is a valid negative correction of a candidate variance proof route; does not refute B2/RJ/R2 positivity.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/members/c7-e-w3/README.md §1-§2
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md §0.3
  - runs/phase22/pod_e_entropy/members/c7-e-w1/outputs/collision_moments.json
  - runs/phase22/pod_v_verify/c7-v-w4/outputs/audit_moment_ordering.out
- **Laws checked:**
  - K2=T2^mom≥B2 but bounded by R2 not RJ; K2>RJ numerical proves false variance inequality
  - B2+½ΣVar≤RJ false (9/15 rows w3,13/19 w5)
  - raw TK≤R2 only; old w1 note stale; root/w3 corrected
- **Exact checks / receipts:**
  - audit_moment_ordering.out: K2_gt_RJ_count9, examples above; p2 detail B2 .226114669,K2 .265648492,RJ .234696531,R2 .311468746; B2≤RJ all rows; matches w3 README/root correction. Valid refutation of variance-for-RJ claim.
- **Proof gaps:**
  - Variance/second-moment expansions cannot lower-bound RJ; B2 valid but uniform proof open; no negative RJ found.
- **Prior-art note:**
  - Phase22 Pod E w1/w3/w4/root; my independent ordering audit.

### E22-03 — Wider R_J search/optimization negative: no R_J≤0 and no point below H .0812512111 found. w2 449 points: any_R_J_le_0 False, below_H False; min base H .0812512111 (/n .02708374); n2 min s=.6 grid .192170313 (/n .096085156); n3 H; n1 p1 .2049999034; n2 p2 .2346965315; n3 120 random LP vertices+120 mixtures+80 deformed-H directions (1−t)H+tq t=1e−4..0.9; n2 80 LP+30 mixtures; other s Hdef R_J .56/.57/.58/.59/.60=.090034/.108056/.126851/.146385/.166621; n3 grid .56/.58/.60=.431768/.280415/.252734; nonproduct n6 λ=.8 R_J .51496632 (/n .08582772, EC[.507745,.785630,.926380,.531042,.920563,.989483]), λ=.5 .74813596. w1 n1 p1 min .2049999034; n2 p2 min .2346965315 (17 starts); n3 H min (1200 mixtures+200 kernel directions); products n4–6 positive H×H .16250242. Nonexhaustive finite; no proof uniform; no counterexample below H/negative.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID WIDER FINITE SEARCH NEGATIVE: R_J POSITIVE ALL449+W1; MIN H .0812512111; NO RJ≤0/NO BELOW-H; NONPRODUCT N6 ABOVE; UNPROVED UNIFORM  |  **Auditor:** c7-v-w4
- **Claim:** Wider R_J search/optimization negative: no R_J≤0 and no point below H .0812512111 found. w2 449 points: any_R_J_le_0 False, below_H False; min base H .0812512111 (/n .02708374); n2 min s=.6 grid .192170313 (/n .096085156); n3 H; n1 p1 .2049999034; n2 p2 .2346965315; n3 120 random LP vertices+120 mixtures+80 deformed-H directions (1−t)H+tq t=1e−4..0.9; n2 80 LP+30 mixtures; other s Hdef R_J .56/.57/.58/.59/.60=.090034/.108056/.126851/.146385/.166621; n3 grid .56/.58/.60=.431768/.280415/.252734; nonproduct n6 λ=.8 R_J .51496632 (/n .08582772, EC[.507745,.785630,.926380,.531042,.920563,.989483]), λ=.5 .74813596. w1 n1 p1 min .2049999034; n2 p2 min .2346965315 (17 starts); n3 H min (1200 mixtures+200 kernel directions); products n4–6 positive H×H .16250242. Nonexhaustive finite; no proof uniform; no counterexample below H/negative.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md §0.5
  - runs/phase22/pod_e_entropy/members/c7-e-w2/outputs/01_wider_rj_search.json
  - runs/phase22/pod_e_entropy/members/c7-e-w1/outputs/wider_rj_search.json
- **Laws checked:**
  - wider finite search only; min H; no RJ≤0/belowH; nonproduct n6 positive above H/n
  - no global proof/counterexample
- **Exact checks / receipts:**
  - Read w2 449 summary/w1 wider search/root §0.5; all min H .0812512111; anyRJ≤0 false; belowH false; n6 λ values positive; HxH .16250242. Valid finite negative.
- **Proof gaps:**
  - No global/minimizer proof; finite sampling/search; no counterexample.
- **Prior-art note:**
  - Phase18/20 RJ search; phase22 Pod E w1/w2.

### E22-04 — Analytic obstruction to pointwise/moment/KKT proof of B2/R_J: B2 termwise fails at deterministic-adjacent rows. With p=Pr(adjacent|prefix), z≥2p(1−p), minimal-z h(p)=2p(1−p)+½[2p(1−p)]²−p ln(1/s)<0 for p>.75187 at u1; h(1)=−.58886. Deterministic adjacent p=1 rows have z=0 while energy share positive; H levels i=2,3 have these target share .150012 each, paid only by i=1 z=.412153 term .497063 vs total target .450037. KKT/coverage/support≤3 give no relation of EC_i/z_i to E[a]; H boundary; ordinary Hessian unusable; prefix surplus S_L=Σ_{i≤L}[z_i+z_i²/2−p_i ln1/s] H prefix sums .347,.197,.047 empirical only. Missing lemma: global KKT/potential compensation bound B2≥E[a]ln1/s+c n (or B2≥0/RJ≥c n). No uniform proof/no negative counterexample. Valid obstruction; B2 positive tested but pointwise proof impossible.

- **Pod/source:** E  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID ANALYTIC OBSTRUCTION / OPEN: POINTWISE B2 FAILS DETERMINISTIC-ADJACENT ROWS; VARIANCE NOT USABLE FOR RJ; NO KKT/POTENTIAL RELATION; NO UNIFORM PROOF/NO NEGATIVE COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Analytic obstruction to pointwise/moment/KKT proof of B2/R_J: B2 termwise fails at deterministic-adjacent rows. With p=Pr(adjacent|prefix), z≥2p(1−p), minimal-z h(p)=2p(1−p)+½[2p(1−p)]²−p ln(1/s)<0 for p>.75187 at u1; h(1)=−.58886. Deterministic adjacent p=1 rows have z=0 while energy share positive; H levels i=2,3 have these target share .150012 each, paid only by i=1 z=.412153 term .497063 vs total target .450037. KKT/coverage/support≤3 give no relation of EC_i/z_i to E[a]; H boundary; ordinary Hessian unusable; prefix surplus S_L=Σ_{i≤L}[z_i+z_i²/2−p_i ln1/s] H prefix sums .347,.197,.047 empirical only. Missing lemma: global KKT/potential compensation bound B2≥E[a]ln1/s+c n (or B2≥0/RJ≥c n). No uniform proof/no negative counterexample. Valid obstruction; B2 positive tested but pointwise proof impossible.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md §0.6
  - runs/phase22/pod_e_entropy/members/c7-e-w3/README.md §3
- **Laws checked:**
  - pointwise B2 term h(p)<0 p>.75187; deterministic rows z=0 energy positive; H target shares
  - KKT/coverage/Hessian no EC/energy relation; prefix positivity empirical only
- **Exact checks / receipts:**
  - Read root §0.6/w3 README §3; h(p) formula and H prefix sums; no uniform proof claimed; no counterexample; matches H z/energy values. Valid analytic obstruction/negative.
- **Proof gaps:**
  - Global KKT/potential compensation bound B2/RJ missing; H boundary/non-C2; no uniform proof/counterexample.
- **Prior-art note:**
  - Phase19/22 Pod E w3.

### S22-01 — Pod S broader Q_C0*/R_full search negative: NO Q_C0*<0, NO R_full≤0, NO value below H baseline found. Best Q H n3 .002224737470 at w4/w1/w2 C0*=.404881748688 (p_outer .002224811229,H×H .150591726); w3 C0*=.404881769889 H/p_outer tie .002224761133. All 8 allowed P6 hyperplane-minimizer orbits positive min p_outer L=.002224811229,next .0174585; product line .45537; coset weight sums Z=12.6035613368 counts81–105. P3 134 LP vertices min at H/support49; 100 mixtures min H; 60 H→vertex rays min .002429727>H; valid SLSQP starts all≥H (invalid diverged negative-mass runs filtered); 40 random LP vertices support125 min Q .40565; 200 low-coset mixtures min .05630>H; all780 P3×P3 products positive lowest L .03989162 uniform×uniform; H×H→p_outer ray positive; second-K mixtures positive. w5 re-audit pass true,audit_complete true; discrepancies only invalid negative-mass SLSQP artifacts and resolved w4 support note. Numeric only; no proof Q≥0/Rfull≥0; no counterexample. No finite-only Theta.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID BROADER FINITE Q/R_FULL SEARCH NEGATIVE: NO Q<0/RFULL≤0/BELOWH; BEST H .002224737470; 8 HYPERPLANE ORBITS POSITIVE; PRODUCTS POSITIVE; NUMERIC ONLY/NO GLOBAL PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Pod S broader Q_C0*/R_full search negative: NO Q_C0*<0, NO R_full≤0, NO value below H baseline found. Best Q H n3 .002224737470 at w4/w1/w2 C0*=.404881748688 (p_outer .002224811229,H×H .150591726); w3 C0*=.404881769889 H/p_outer tie .002224761133. All 8 allowed P6 hyperplane-minimizer orbits positive min p_outer L=.002224811229,next .0174585; product line .45537; coset weight sums Z=12.6035613368 counts81–105. P3 134 LP vertices min at H/support49; 100 mixtures min H; 60 H→vertex rays min .002429727>H; valid SLSQP starts all≥H (invalid diverged negative-mass runs filtered); 40 random LP vertices support125 min Q .40565; 200 low-coset mixtures min .05630>H; all780 P3×P3 products positive lowest L .03989162 uniform×uniform; H×H→p_outer ray positive; second-K mixtures positive. w5 re-audit pass true,audit_complete true; discrepancies only invalid negative-mass SLSQP artifacts and resolved w4 support note. Numeric only; no proof Q≥0/Rfull≥0; no counterexample. No finite-only Theta.
- **Evidence files:**
  - runs/phase22/pod_s_spectral/PHASE22_RESULTS.md §0
  - runs/phase22/pod_s_spectral/w5_phase22_audit/outputs/verify_phase22_audit.json
- **Laws checked:**
  - broader multistart/extreme/hyperplane/P6 searches finite; no Q<0/Rfull≤0/belowH
  - valid SLSQP filtered; invalid negative-mass excluded; numeric only
- **Exact checks / receipts:**
  - Read Pod S root,Q values,w5 pass; best H .002224737470; p_outer .002224811229; rays min .002429727; products low .03989162; no negative. Valid finite negative; no proof.
- **Proof gaps:**
  - Finite searches; no global Q≥0/Rfull≥0 proof; no counterexample; invalid SLSQP negative mass excluded.
- **Prior-art note:**
  - Phase20/21 tangent; phase22 Pod S w1-w5.

### S22-02 — Carried Q/Handelman status CORRECTION of my Phase21 audit: Phase21 full586 Handelman LP numerical infeasibility is NOT an exact certificate. Phase21 synthesis: float error bounds eps_q≈1.13e−5,eps_A≈1.09e−11,||y||1≈108 are comparable to strict margins; signs not rigorously preserved; no exact/invariant pointwise impossible proof. w2 04 error_bound eps_q_tol=1.13053378e−5,eps_A_tol=1.0939678e−11; rounded y/1000 margins q·y magnitude .00122398 vs ||y||1 eps_q≈.001224 and min A^Ty 1.1844e−9 vs ||y||1 eps_A≈1.1844e−9—essentially equal, so no rigorous sign guarantee. My Phase21 audit called Farkas 'valid' and rounded margin 'strict' without flagging this error-bound caveat; corrected here: Farkas algebra valid for the float64 matrices, but does NOT certify exact infeasibility of exact sampled values; no exact rational/algebraic certificate. Status remains: degree≤3 Handelman ansatz numerically strongly obstructed; no exact proof/no global Q≥0 proof/no Q<0 counterexample. No overclaim in Phase22 roots (they only carry open/no proof).

- **Pod/source:** ALL  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTION/CAVEAT: PHASE21 HANDELMAN FARKAS ONLY NUMERICAL; ERROR BOUNDS COMPARABLE TO MARGINS, NO EXACT/INVARIANT CERTIFICATE; MY PHASE21 'VALID/STRICT' WORDING OVERSTATED; NO Q≥0 PROOF/NO Q<0 COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Carried Q/Handelman status CORRECTION of my Phase21 audit: Phase21 full586 Handelman LP numerical infeasibility is NOT an exact certificate. Phase21 synthesis: float error bounds eps_q≈1.13e−5,eps_A≈1.09e−11,||y||1≈108 are comparable to strict margins; signs not rigorously preserved; no exact/invariant pointwise impossible proof. w2 04 error_bound eps_q_tol=1.13053378e−5,eps_A_tol=1.0939678e−11; rounded y/1000 margins q·y magnitude .00122398 vs ||y||1 eps_q≈.001224 and min A^Ty 1.1844e−9 vs ||y||1 eps_A≈1.1844e−9—essentially equal, so no rigorous sign guarantee. My Phase21 audit called Farkas 'valid' and rounded margin 'strict' without flagging this error-bound caveat; corrected here: Farkas algebra valid for the float64 matrices, but does NOT certify exact infeasibility of exact sampled values; no exact rational/algebraic certificate. Status remains: degree≤3 Handelman ansatz numerically strongly obstructed; no exact proof/no global Q≥0 proof/no Q<0 counterexample. No overclaim in Phase22 roots (they only carry open/no proof).
- **Evidence files:**
  - PHASE21_SYNTHESIS.md
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/04_farkas_slack.json
  - runs/phase22/pod_s_spectral/PHASE22_RESULTS.md
- **Laws checked:**
  - Farkas valid only for exact matrix; float error interval comparable to margins so exact sign not certified
  - Phase21 synthesis correction acknowledged; no exact certificate/global proof/counterexample
- **Exact checks / receipts:**
  - Read Phase21 synthesis/w2 04 error_bound: eps_q~1.13e−5,eps_A~1.09e−11,||y||1~108; margins ~equal to tolerances; no rigorous sign. My prior wording corrected. Valid caveat; no new Q claim.
- **Proof gaps:**
  - No exact rational/algebraic Handelman/SOS certificate; no exact dual gap; no Q<0 counterexample; no global Q≥0 proof.
- **Prior-art note:**
  - Phase21 synthesis; w2 04; my Phase21 audit correction.

### S22-03 — Root/docs coverage: Pod E PHASE22_RESULTS present honest: new valid B2 positive tested min H .04705074; K2/TK only R2 correction explicit; variance not RJ; wider 449-point search no negative/below-H; analytic obstruction; no uniform proof/certified counterexample; w5 PTC PASS5/5. Pod S PHASE22_RESULTS present honest: no Q<0/Rfull≤0/belowH; w5 pass true audit complete with invalid negative-mass SLSQP artifacts filtered; numeric only/no proof. No Pod A/L/T dirs; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in final roots; w1 old 'R_J>=TK' note stale superseded by w3/root correction.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E/S ROOTS HONEST; B2 VALID & K2/TK R2-ONLY CORRECTION; NO NEGATIVE RJ/Q; NO UNIFORM PROOF/COUNTEREXAMPLE; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Root/docs coverage: Pod E PHASE22_RESULTS present honest: new valid B2 positive tested min H .04705074; K2/TK only R2 correction explicit; variance not RJ; wider 449-point search no negative/below-H; analytic obstruction; no uniform proof/certified counterexample; w5 PTC PASS5/5. Pod S PHASE22_RESULTS present honest: no Q<0/Rfull≤0/belowH; w5 pass true audit complete with invalid negative-mass SLSQP artifacts filtered; numeric only/no proof. No Pod A/L/T dirs; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in final roots; w1 old 'R_J>=TK' note stale superseded by w3/root correction.
- **Evidence files:**
  - runs/phase22/pod_e_entropy/PHASE22_RESULTS.md
  - runs/phase22/pod_s_spectral/PHASE22_RESULTS.md
  - runs/phase22/pod_s_spectral/w5_phase22_audit/README.md
- **Laws checked:**
  - roots honest finite/no proof; B2 valid/K2 R2-only correction; SLSQP invalid runs filtered
  - no other pods; no Q_H² updates; no108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E/S roots,w5 reports; all consistent with independent moment ordering audit; no material overclaim; only E/S/V. Valid docs.
- **Proof gaps:**
  - No uniform B2/RJ/Q proof; no certified negative RJ/Q<0; no exact Handelman cert; no Q_H²/Theta.
- **Prior-art note:**
  - Phase22 Pod E/S w1-w5.

### ALL22-01 — FINAL ANSWER phase22: NO complete proof of Theta(C7) exists in audited phase22 material. New valid mean-Taylor bound B2:=Σ_i[z_i+z_i²/2]−target with z_i=1−E C_i satisfies B2≤R_J (since −ln x≥(1−x)+(1−x)²/2), positive all16 tested min H +.0470507426 (H×H .094101485,Hdef .113497399,p1 .194528442,S62 .204982353,p2 .226114669,p* .249404615,uniform n1 .530125,n3 1.590374); linear B1 fails H −.037884, quadratic mean-curvature .084935 flips; B3 .070388,B4 .077602→RJ .081251. Important correction: K2=B2+½ΣVar=ΣE[(1−C)+(1−C)²/2]−target and raw-moment truncations TK are valid lower bounds on R2 only, NOT R_J; K2>RJ in9/15 w3 rows (13/19 w5): p1 .220217>.2049999,p2 .265648>.2346965,S62 .250644>.2107446,p* .301609>.2527339; variance cannot rescue RJ, H Var0; w1 old 'RJ>=TK' stale; final w3/root corrected. Wider RJ search449 points+w1 n1/n2/n3/products: no RJ≤0/no below H; min H .0812512111; nonproduct n6 λ.8 RJ .51496632; analytic obstruction pointwise B2 term h(p)<0 p>.75187, deterministic rows z0 energy positive; no KKT/potential compensation bound/uniform proof/no negative counterexample. Pod S Q/Rfull broader search no Q<0/Rfull≤0/belowH; best H .002224737470; 8 hyperplane orbits positive; 780 products positive lowest .03989162; numeric only no proof. Q/Handelman carried: Phase21 full586 numerical infeasible NOT exact certificate; error bounds eps_q~1.13e−5,eps_A~1.09e−11,||y||1~108 comparable to margins; my Phase21 audit overstated valid/strict Farkas—corrected; no exact rational/no Q≥0 proof/no Q<0 counterexample. No Pod A/L/T; roots E/S present; no Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); NEW VALID B2≤RJ POSITIVE MIN H .04705074 (UNPROVED); K2/TK R2-ONLY CORRECTED; NO NEGATIVE RJ (449 PTS); Q/RFULL BROADER SEARCH NO Q<0; PHASE21 HANDELMAN NUMERICAL ONLY NOT EXACT; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase22: NO complete proof of Theta(C7) exists in audited phase22 material. New valid mean-Taylor bound B2:=Σ_i[z_i+z_i²/2]−target with z_i=1−E C_i satisfies B2≤R_J (since −ln x≥(1−x)+(1−x)²/2), positive all16 tested min H +.0470507426 (H×H .094101485,Hdef .113497399,p1 .194528442,S62 .204982353,p2 .226114669,p* .249404615,uniform n1 .530125,n3 1.590374); linear B1 fails H −.037884, quadratic mean-curvature .084935 flips; B3 .070388,B4 .077602→RJ .081251. Important correction: K2=B2+½ΣVar=ΣE[(1−C)+(1−C)²/2]−target and raw-moment truncations TK are valid lower bounds on R2 only, NOT R_J; K2>RJ in9/15 w3 rows (13/19 w5): p1 .220217>.2049999,p2 .265648>.2346965,S62 .250644>.2107446,p* .301609>.2527339; variance cannot rescue RJ, H Var0; w1 old 'RJ>=TK' stale; final w3/root corrected. Wider RJ search449 points+w1 n1/n2/n3/products: no RJ≤0/no below H; min H .0812512111; nonproduct n6 λ.8 RJ .51496632; analytic obstruction pointwise B2 term h(p)<0 p>.75187, deterministic rows z0 energy positive; no KKT/potential compensation bound/uniform proof/no negative counterexample. Pod S Q/Rfull broader search no Q<0/Rfull≤0/belowH; best H .002224737470; 8 hyperplane orbits positive; 780 products positive lowest .03989162; numeric only no proof. Q/Handelman carried: Phase21 full586 numerical infeasible NOT exact certificate; error bounds eps_q~1.13e−5,eps_A~1.09e−11,||y||1~108 comparable to margins; my Phase21 audit overstated valid/strict Farkas—corrected; no exact rational/no Q≥0 proof/no Q<0 counterexample. No Pod A/L/T; roots E/S present; no Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase22/pod_v_verify/c7-v-w4/submission.md
  - runs/phase22/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - B2 valid≤RJ positive tested no proof; K2/TK R2-only refuted for RJ; no negative RJ
  - Q broader search negative numeric; Phase21 Handelman Farkas numerical not exact (error bounds); no108/Theta
- **Exact checks / receipts:**
  - Independent audit_moment_ordering.out: B2≤RJ all15,min .0470507426 H; K2>RJ 9/15 with p2 .265648492>.234696531; matches root/w3 correction. Read roots/wider summaries; no negative RJ/Q; no exact certificate; no Theta. Corridor unchanged.
- **Proof gaps:**
  - Uniform B2/RJ≥cn; KKT/potential compensation; no certified negative RJ; Q≥0 global proof no; Handelman exact cert no; Q_H² alpha/code/theta-tightness; all-n; no Theta.
- **Prior-art note:**
  - Phase14-21; phase22 Pod E/S.

### P22-MOMENT-BOUNDS — Moment/variance lower bounds B1,B2,K2,TK for R_J and claimed variance rescue.

- **Pod/source:** Pod E w1/w3/w4/w5 + Pod V w4 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID LOWER BOUNDS/DIAGNOSTICS: B2≤RJ POSITIVE ALL TESTED; K2/TK ONLY R2 NOT RJ; B1 FAILS; NO UNIFORM PROOF/COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** Moment/variance lower bounds B1,B2,K2,TK for R_J and claimed variance rescue.
- **Laws checked:**
  - validity
  - values
  - proof_status
- **Exact checks / receipts:**
  - B2 valid lower bound RJ positive all tested minH+.04705074; B1 fails H−.037884; H quadratic term+.084935 is z²/2 not variance
  - K2/TK valid R2 only; K2>RJ 9/15 e.g. p2 .265648>.234697; variance cannot rescue RJ/H Var0
  - no negative; no uniform proof/missing global KKT/potential
- **Proof gaps:**
  - no global KKT/moment/potential proof B2/RJ≥cn; pointwise fails; prefix empirical; H boundary
- **Prior-art note:**
  - Moment Taylor/Jensen expansion standard; internal
- **Notes:**
  - B2 valid lower bound RJ positive all tested minH+.04705074; B1 fails H−.037884; H quadratic term+.084935 is z²/2 not variance
  - K2/TK valid R2 only; K2>RJ 9/15 e.g. p2 .265648>.234697; variance cannot rescue RJ/H Var0
  - no negative; no uniform proof/missing global KKT/potential

### P22-RJ-WIDER-SEARCH — Wider R_J optimization/search for negative or below-H values.

- **Pod/source:** Pod E w1/w2/w4 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/NEGATIVE: NO R_J≤0 OR BELOW-H FOUND; H SAMPLED MIN .0812512111; UNIFORM POSITIVITY OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Wider R_J optimization/search for negative or below-H values.
- **Laws checked:**
  - results
  - scope
- **Exact checks / receipts:**
  - 449 points w2 any≤0 false/belowH false minH; w1 multistart1200 mixes/200 dirs minH; products positive
  - no negative/belowH; finite/non-exhaustive; no global proof
- **Proof gaps:**
  - finite sample non-exhaustive; no global KKT/moment proof; H boundary; no certified counterexample
- **Prior-art note:**
  - moment/variance search internal; standard numerical optimization
- **Notes:**
  - 449 points w2 any≤0 false/belowH false minH; w1 multistart1200 mixes/200 dirs minH; products positive
  - no negative/belowH; finite/non-exhaustive; no global proof

### P22-QSTRUCTURED — Q_C0* structured hyperplanes, multistart, extreme faces, mixtures counterexample search.

- **Pod/source:** Pod S w1/w2/w3/w4/w5 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERIC/PARTIAL/NEGATIVE: NO Q<0 OR BELOW-H Q FOUND; STRUCTURED HYPERPLANES/MIXES POSITIVE; H/P_OUTER SAMPLED MIN; GLOBAL PROOF OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Q_C0* structured hyperplanes, multistart, extreme faces, mixtures counterexample search.
- **Laws checked:**
  - search
  - certificate_status
  - scope
- **Exact checks / receipts:**
  - Q known positive min H/p_outer .002224761; 8 hyperplane patterns positive p_outer tie; 134 verts/100 mixes/60 rays/20 SLSQP no negative; diverged SLSQP artifact ignored
  - H×H↔p_outer interior uncomputed; no global Hessian/B&B/SOS; Phase21 Farkas non-rigorous float errors comparable margins
  - no Q<0; no proof
- **Proof gaps:**
  - no global proof/SOS/exact certificate; H×H↔p_outer interior uncomputed; diverged SLSQP artifact; Farkas not rigorous; no counterexample
- **Prior-art note:**
  - Q tangent/Handelman internal; Phase22 Pod S
- **Notes:**
  - Q known positive min H/p_outer .002224761; 8 hyperplane patterns positive p_outer tie; 134 verts/100 mixes/60 rays/20 SLSQP no negative; diverged SLSQP artifact ignored
  - H×H↔p_outer interior uncomputed; no global Hessian/B&B/SOS; Phase21 Farkas non-rigorous float errors comparable margins
  - no Q<0; no proof

### P22-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four bounds and c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four bounds and c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; c_H stands/c_cap retracted; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; c_H stands/c_cap retracted; no Pod T

### P22-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
  - corrections
- **Exact checks / receipts:**
  - prior standard/internal; Farkas error margins not rigorous; SLSQP divergent artifact; K2 correction
  - w2 n2 grid .19217>H not below-H; binary npy/hygiene; roots absent poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; Farkas error margins not rigorous; SLSQP divergent artifact; K2 correction
  - w2 n2 grid .19217>H not below-H; binary npy/hygiene; roots absent poll
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (18 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_p3_multistart/README.md`, `pod_s_spectral/w1_p3_multistart/outputs/summary.json`, `pod_s_spectral/w1_p3_multistart/submission.md`, `pod_s_spectral/w2_p6_search/README.md`, `pod_s_spectral/w2_p6_search/submission.md`, `pod_s_spectral/w3_extreme_faces/README.md`, `pod_s_spectral/w3_extreme_faces/submission.md`, `pod_s_spectral/w4_theory_structured/README.md`, `pod_s_spectral/w4_theory_structured/submission.md`, `pod_s_spectral/w5_phase22_audit/README.md`, `pod_s_spectral/w5_phase22_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE22_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase20.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase20.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase22_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase22_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase22_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


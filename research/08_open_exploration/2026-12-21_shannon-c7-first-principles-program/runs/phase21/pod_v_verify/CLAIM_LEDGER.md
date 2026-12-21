# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:22:24+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **27**. Canonical verdict classes: `CONDITIONAL`=3, `OPEN`=3, `OTHER`=2, `OVERCLAIM`=1, `PRIOR_ART`=2, `VALID_FRAGMENT`=16.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P21-CAL-01 — Phase-21 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase21 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase21/pod_v_verify/lead/outputs/pod_v_harness_p21.json
  - runs/phase21/pod_v_verify/lead/outputs/check_pod_l_constants_p21.json
  - runs/phase21/pod_v_verify/lead/outputs/check_msquad47_p21.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P21-STATE — Phase-21 starting state: NO complete proof; c_cap=.01914983/mixture R_full=.11489899 RETRACTED, correct mixture R_full=.403201620267 per-n .067200270>c_H=.027083737, R_rep=.502365052926, roots cH A.711868/B.786078; H remains tightest tested, c_H stands; Bellman finite-DAG equivalence only harmonic W eigenvalue1/scaled equality/arbitrary super-solution equivalent target, all tested roots<=1 cH equal harmonic, no strict V/ρ proof; tangent cubic Q_C0* valid, sampled positive min+.00222474 H/p_outer, H first-order tangent LP +2.5146266578 only; NO Handelman/SOS certificate, no LP/SDP run/PSD/rational/dual/gap/separation; 586 orbit variables unassembled, dense quartic Gram59,340 monomials/1.76e9 entries not run, positivity multipliers missing; no Q<0 counterexample; no Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-20 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-21 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-20 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Phase20 critical correction: c_cap=.0191498317/mixture R_full=.11489899 SPURIOUS; actual mixture p=.8 uniform(H×H)+.2 uniform(H2×H2),H=ker((1,2,3)·x),H2=ker((1,2,4)·x),support4753 feasibleP6: C_full=.19988563948796,target1.206808258269,Λ.341564751681,R_full=.40320162026673,per-n.06720027004445>c_H=.02708373703,R_full−6cH+.2406992>0,EZ.181015374163,R_rep.502365052926,roots cH A.711868/B.786078<1; H remains tightest tested Rfull/n; old .11489899 from Phase19 w2 double p_y (Cbug.266679625/Rbug.114898988); early W¹ script false negative−.2426345 invalid corrected receipt241. Valid bounds R_phi,R2,R_J,R_full positive tested H min.0812512111,H×H.162502422177=2H; R_full/R2 nonordered; R_full valid≤H−L via full-row Renyi-2+Jensen; R_J≤R2≤H−L,R_rep≤R2. Bellman: finite-DAG harmonic equivalence only; W_A=E remaining C-product,W_B=E remaining path-prob harmonic TW=W eigenvalue1; Vρ=W/ρ^(n−i) exact TVρ=ρ³Vρ terminal1 root=EZ/ρ^n (A) or Cfull/ρ^n (B)=exp(−R+cn); nonnegative super-solution TV≤ρ³V terminal≥1 ⇒Eproduct·Vterm≤ρ^nVroot, root≤1⇒R≥cn; min root over super-solutions terminal≥1 exactly Eproduct/ρ^n; arbitrary-V Bellman LP equivalent target not shortcut. Operators A(C_j)→EZ/R_rep; B(q_j(Y_j))→Cfull/R_full; differ p2 etc. At cH all tested roots≤1 equal harmonic to≤6e−15: p1.83701259,p1².70059008,p2 A.81922977/B.81322521,S20 A.861070/B.855459,p1³.58640271,p1⊗p2 A.68570563/B.68067974,H1.0,Hdef.91817265,uniform.13139503,S62 A.85917322/B.85187114,S65 A.84344324/B.83674678,p* A.86331636/B.85462118,p2² A.67113742/B.66133524,p1²⊗p2 A.57394425/B.56973752,S20² A.74144216/B.73180953,p1⁴.49082646,mixture A.711868/B.786078,H×H≈1 saturation. Nonconstant V ranges p1³[.07954,1.64022] root.58640,p1⊗p2 VA[.13215,1.35870]/VB[.12406,1.35545],S62 VA[.31998,1.40364]/VB[.27252,1.40364],S65 VA[.26852,1.41870]/VB[.24466,1.41870],p* VA[.16255,1.32299]/VB[.14732,1.32299]; V(prefix)>1 possible weighted root≤1; V=1 pointwise fails p1⁴/p1⁶ positive-prob ratio1.640224. No strict/p-independent low-degree V root≤1 found; no uniform proof/counterexample; early E w1 LP sign bug spurious min_root0 fixed; w2 script label bug/stale fields ignored. Tangent/SOS: Q_C0/m²=1−lnC0−Cfull/C0−target≤R_full valid; C0*≈.40488175; sampled Q_C0*:H min+.00222474,p_outer+.00222481,H×H+.15059173,uniform3+.85671841,uniform6+.03989162,p1+.01335018,p2+.16168446,p1³+.60757069,p1⊗p2+.46326921; at C0=C_H p_outer−.35716487 but Rfull2.18475>0 C0-choice; H first-order optimal feasible tangent LP min∇Q(H)·d=+2.514626657775>0 HiGHS optimal residual7.3e−13; along d_H Q.002224761→.11700703 t.05; no full Hessian/interval B&B/global proof. NO Handelman/SOS SDP solved: no actual symmetry-reduced SOS/Handelman certificate/dual gap; Handelman LP NOT RUN; group F7³⋊signed perms order16464; orbits degree0..3[1,1,20,564] cumulative586 orbit coefficients NOT assembled; G-invariant equality constraints NOT assembled; no PSD matrices/objective/gap/dual/separation; nonsym degree3 C(346,3)=6,843,880; dense quartic Gram M59,340 monomials/1,760,647,470 entries(1.76e9) not run; translation blocks342×173+174=5,162,667; hyperoct reduction not built; ambient orbits d0..d6[1,1,20,564,38276,2501992,143834916];343 positivity multipliers missing; cubic nonhomogeneous; even P3 proof wouldn't cover nonproduct P6. No Q<0 counterexample; no R_full≤0; tangent route open. Phase15 support bound REFUTED global H×H; Phase16 E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no updates; Pod A/L/T absent); α(Q_H²)=21 oldQ3 exact finite; m4 phase13 alpha valid(five exact,0112∈{14,15}); α(C7^4)=108 NOT exact/never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-21 focus: independently audit Phase21 Handelman/SOS LP/certificate/dual from Pod S; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase20/pod_v_verify/PHASE20_VERIFICATION.md
  - PHASE20_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase20 open obligations carried; Phase21 Handelman/SOS LP/certificate/dual claims untested

### P21-RESULT-HANDELMAN — Phase 21 full 586-orbit degree<=3 Handelman orbit-sum evaluation LP at C0* numerically INFEASIBLE on sampled P3; Farkas dual independently verified raw q.y=-.001307884884<0,min A^Ty~-8.7e-19 and rounded y/1000 q.y=-.001223983704<0,min A^Ty=+1.184395179e-09>0; NO global degree<=3 Handelman orbit-sum certificate (float64 numerical, NOT exact rational/algebraic certificate); NOT Q<0 counterexample and NOT Q>=0 proof; no PSD/SOS SDP/Gram run; higher degree/SOS/other multipliers/denominators/C0 open; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NUMERICAL SAMPLED OBSTRUCTION (FULL586 DEGREE<=3 HANDELMAN ORBIT-SUM LP INFEASIBLE; FARKAS RAW/ROUNDED VERIFIED: Q.Y−.001223983704<0,MIN A^TY+1.184395179E−09>0; NO GLOBAL DEGREE<=3 ORBIT-SUM HANDELMAN CERTIFICATE IN THAT ANSATZ; FLOAT64 NUMERICAL NOT EXACT RATIONAL/ALGEBRAIC; NOT Q<0 COUNTEREXAMPLE/NOT Q>=0 PROOF; NO SOS/PSD SDP/OTHER-DEGREE PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-21 independent audit of Pod S Handelman/SOS LP/certificate/dual (w1,w3,w4,w5; Pod S w2 results covered via messages/w1/w4/w5; Pod S root absent at final poll). Main result: full 586-orbit degree<=3 Handelman orbit-sum evaluation LP for Q_C0* on sampled P3 is numerically INFEASIBLE with robust Farkas dual. Orbit counts independently checked: group G=F7³⋊(sign×S3) order16464=343·48; raw monomials degree0..3 [1,343,58,996,6,784,540] exactly C(343+d−1,d); orbit counts [1,1,20,564]=586; orbit-size sums match raw counts. w2 matrix A140×586 for 140 random positive affine-face P3 points p=u+alpha Qz with min p≥1e−5/1e−4; rank137; saved A≥0 min9.65e−6; q=L_C0*(p)=1−lnC0*−Cfull/C0*−target with actual q range [1.2514463017588375,1.2658222974420497] all positive (w2 README earlier q range stale; w5 flags; actual saved q). LP min0 c s.t. Ac=q,c≥0: HiGHS primal INFEASIBLE status2/model8. Farkas raw y: q·y=-.001307884884198529<0, min A^Ty≈−8.673617379884035e−19≈0 (rounding), max A^Ty=.00593680533, |y|≤1. Rounded y_num/1000 saved: **q·y=-.0012239837042946622<0, min A^Ty=+1.1843951790732696e-09>0**, max|y|=1: valid strict numerical Farkas dual for saved numeric sampled system. Independent own w1/w4/w5 loads of A,q and y reproduce raw/rounded q.y, min A^Ty, rank A=rank[A q]=137; adding rhs perturbation +1e−10/+1e−8/+1e−6 still infeasible. Contradiction: if c≥0,Ac=q then 0≤c^T A^T y=q·y<0. Thus no c≥0 orbit-sum identity equals Q_C0* at those actual P3 samples; any global degree≤3 Handelman orbit-sum representation would have to match samples, so numerically obstructed. w1 independent M_train180 full586 (M_test40,rank137,sv19.0567/1.68e−17): HiGHS infeasible status2; Farkas min b^Ty=-.0028355548268450548<0,min A^Ty≈−1.735e−18,y_norm11.826; no feasible c/cert. w2 degree2:22 vars (const+deg1?+19 cross-diff orbits),39 sampled P3 points, M39×22, LP infeasible; Farkas q·y=-.8695269575618346<0,min M^Ty≈−3.9e−18,|y|≤1; sample-only degree2 not global degree3. Pod S lead M300 full586 HiGHS status4/15 Unknown/primal Infeasible = solver artifact no certificate; ignore as proof. w1 restricted41-var LP (const+20 pair orbits+1 cube+19 ordered offdiag; rank21; M_train300/M_test150) infeasible but points pH+Bz random affine hull off-simplex p not≥0; NOT a valid P3 Handelman test/evidence, do not cite; dual extraction crashed matmul 0-d. w4 600 random positive affine points rank137 (tol1e−10;121 at1e−7), svmax34.7926/svmin1.71e−19; unconstrained LS residual7.3e−14 but coeff range −209.296..+195.245 with296 neg/290 pos signed representation approximate exists but nonnegative impossible per Farkas; not certificate. w2 04: t=1.251446≈q_min max underfit; slack t=-.361498; minimax residual s=2.181555e−05 positive; overfit unbounded; consistent rank137/infeasible nonneg. INTERPRETATION: numeric Farkas on float64 orbit/sample evaluations obstructs direct degree≤3 nonnegative orbit-sum Handelman identity; **NOT a counterexample Q<0 (all sampled q positive; known H min+.00222474) and NOT proof Q≥0; NOT an exact rational/interval/algebraic certificate for exact sample values** (A,q floating incl π/log; w1/w2/w4/w5 explicitly numerical); no PSD/SOS/Gram SDP run, no PSD matrices, no global primal/dual SDP gap; does not rule out SOS, degree4/higher Handelman, other multiplier/denominator/C0 variants, or interval B&B; no feasible c/PSD/exact certificate in outputs. No complete proof; no Theta(C7) bound; corridor unchanged.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/submission.md
  - runs/phase21/pod_v_verify/c7-v-w1/submission.json
  - runs/phase21/pod_v_verify/c7-v-w4/submission.json
  - runs/phase21/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - orbit counts raw[1,343,58996,6784540] sum C(346,3)=6,843,880; orbits[1,1,20,564]=586; w2 A140x586 rank137,q range[1.2514463017588375,1.2658222974420497]; raw Farkas q.y−.001307884884,min A^Ty−8.6736e−19; rounded y/1000 q.y−.0012239837042946622<0,min A^Ty+1.1843951790732696e−09>0,|y|max1; own loads/rank/perturbations infeasible; w1 M180 infeasible status2 Farkas min b.y−.0028355548; degree2 infeasible Farkas−.869526958; restricted41 off-simplex not valid evidence; lead M300 status4 ignore; LS signed not nonnegative; no SOS/PSD cert
- **Proof gaps:**
  - Farkas is numerical float64 not exact rational/interval certificate; full586 only degree<=3 raw orbit-sum Handelman ansatz, sampled140 points; no SOS/Gram SDP run, no higher-degree Handelman, no other multiplier/denominator/C0; does not prove Q<0 or Q>=0/global positivity; no exact dual gap; no uniform R>=cn proof; no Theta(C7) bound

### P21-RESULT-QSEARCH — Phase 21 finite Q_C0* search negative: known benchmarks positive min H/p_outer +.00222474; w3 SLSQP from H stationary .002224761133, from uniform stationary .85671836349, random vertex descends positive .492947→.270833254, no Q<0/separating direction/below-H point; H first-order tangent LP +2.5146266578 carried; no full Hessian/global B&B/SOS proof; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE NEGATIVE SEARCH (KNOWN Q_C0* POSITIVE MIN+.00222474 H/P_OUTER; SLSQP H/UNIFORM STATIONARY POSITIVE, RANDOM VERTEX DESCENDS TO +.270833254 MINP0; NO Q<0/SEPARATING DIRECTION/BELOW-H; LOCAL/NUMERIC ONLY, NO GLOBAL PROOF) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-21 Q_C0* search audit (w1,w3,w4,w5; Pod S w3): no Q_C0*<0/separating direction found. Known Q_C0* at C0*=~.40488175: H+.002224761133,p_outer+.002224761133 tie,H×H+.150591718695,uniform3+.85671836349,uniform6+.03989162,p1+.013350214758,p2+.161684483225,p1³+.607570691353,p1⊗p2+.463269210799 all positive; H first-order tangent LP min∇Q(H)·d=+2.514626657775>0 residual~7e−13 carried Phase20. w3 SLSQP at C0*: from H stays H Q.002224761133 success nit5 minp0 Rfull.08125121; from uniform stationary .85671836349 nit1 minp.002915; random vertex1 descends .492947→.2708332542 nit20 minp0 Ares2.5e−13 Rfull.276956279; other starts not completed; one infeasible diverged run ignored. No Q<0/no below-H/no separation found; finite/local/random only; H remains sampled min; no full Hessian/global B&B/SOS proof; global open. C0=C_H p_outer Q negative only C0-choice failure (Rfull positive). No counterexample; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w3_counterexample_check/submission.md
  - runs/phase21/pod_v_verify/c7-v-w4/submission.json
  - runs/phase21/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - Q_C0* values H.002224761133,p_outer.002224761133,H×H.150591718695,uniform3.85671836349,uniform6.03989162; SLSQP H stays, uniform stays, random vertex .492947→.2708332542 positive minp0; no Q<0; finite only
- **Proof gaps:**
  - No full Hessian/global B&B/SOS/interval proof; H sampled min only; finite local/random search; no Q<0 counterexample; no global Q>=0 proof; no Theta(C7) bound

### P21-W1-REPRO — w1 phase21 final: orbit counts586 rawC(346,3); full586 Handelman LP infeasible Farkas; restricted41 off-simplex not valid evidence; SLSQP no Q<0; no SOS/PSD/global cert; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (ORBIT COUNTS/RAW586 EXACT; FULL586 SAMPLED DEGREE≤3 ORBIT-SUM HANDELMAN LP NUMERICALLY INFEASIBLE WITH FARKAS RAW/ROUNDED; RESTRICTED41 OFF-SIMPLEX NOT VALID P3 EVIDENCE; NO EXACT RATIONAL/PSD/SOS/GLOBAL CERT; NO Q<0 COUNTEREXAMPLE; NO PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase21 final: 117 files; ALL_PHASE21_SELFTESTS_PASSED, PHASE21_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 5e6929793f6f87f56ab6692499e583c857428825bc3dd563f30e97c8662120a6 (113 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. Handelman/SOS audit: no certificate/global dual gap; sampled full586 degree≤3 Handelman orbit-sum LP numerically INFEASIBLE with Farkas dual. Own counts: group F7³⋊signed coord perms order16464=343·48; raw monomials deg0..3 [1,343,58,996,6,784,540] exactly C(343+d−1,d); orbit counts [1,1,20,564]=586; orbit-size sums match raw. w1 restricted41-variable degree≤3 LP (const+20 pair orbits+1 cube+19 ordered offdiag; M_train300,rank21,M_test150): HiGHS infeasible status2; dual extraction crashed matmul 0-d no dual/candidate; sample-only; uses off-simplex pH+Bz affine hull p not≥0, NOT valid P3 Handelman test per w5; do not cite as P3 obstruction/evidence. w1 full586 M180(M_test40,rank137,sv19.0567/1.68e−17): infeasible status2; Farkas min b.y=−.002835554827<0,min A^Ty≈−1.73e−18≈0 numeric,||y||11.826; no feasible c/cert. w2 degree2 Handelman22 vars39 sampled P3 infeasible Farkas q.y−.86952695756<0,min M^Ty≈−3.9e−18; sample-only not degree3/global. w2 full586 M140 saved A140×586,q range[1.2514463017588375,1.2658222974420497] all positive,A≥0 min9.65e−6,rank137; LP infeasible status2; raw Farkas q.y−.001307884884<0,min A^Ty≈−8.7e−19; rounded rational y/1000 q.y−.0012239837042946622<0,min A^Ty+1.1843951790732696e−9>0,max|y|1 valid Farkas dual for saved numeric sampled system; own independent verification of saved A,q,y reproduces; caveat A,q numerical incl π/log NOT exact rational/interval certificate for exact algebraic sample values (Pod S notes); numerically rules out direct degree≤3 orbit-sum Handelman identity Q=Σc_o S_o,c≥0 on P3 samples; NOT proof Q<0 or Q≥0, not global nonnegativity/global SDP/Handelman dual gap; higher-degree Handelman/SOS/interval B&B open. Lead M300 full586 HiGHS status4 Unknown/primal Infeasible unreliable no candidate/dual ignore. No feasible c/PSD/exact/rational global cert. No Q<0 counterexample: w3 SLSQP from H Q.002224761133 success; from uniform .8567183635 success; minp0; no negative/separation. w5 final pass:true,audit_complete:true,discrepancies[] (early pass:false stale before outputs). Bellman/R_full carried corrected Phase20 mixture Cfull.199885639488,Rfull.403201620267 per-n.067200270>cH; old.11489899/.01914983 retracted; V=1 fails p1 positive prefixes; current Ew1 harmonic LP roots≤1 cH H/H×H saturation; finite-DAG equivalence only no universal V/ρ. R_full valid≤H−L not ordered R2; R_J≤R2≤Rφ≤H−L; positive H min.0812512111,H×H.1625024222; no uniform/global proof. Carried m4 Q_H² product225 best/no≥226/α∈[225,299] open; α(Q_H²)=21 oldQ3; m4 phase13 alpha valid; B&B LB0; rational lower valid weak; no new Theta bound. Receipts handelman_sos_phase21_audit.json,phase21_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase21/pod_v_verify/c7-v-w1/submission.json
  - runs/phase21/pod_v_verify/c7-v-w1/README.md
  - runs/phase21/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash5e692979...113 files; group16464/raw[1,343,58996,6784540]/orbits[1,1,20,564]=586 sums match; w2 M140 rank137 qrange[1.2514463,1.2658223]; raw/rounded Farkas values; w1 M180 infeasible; restricted41 off-simplex flagged; degree2 sampled; lead300 status4 ignore; no Q<0

### P21-CORR-REGISTER — Phase-21 corrections register

- **Pod/source:** V (phase21 corrections register)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** CORRECTED/NEGATIVE (FULL586 SAMPLED DEGREE≤3 ORBIT-SUM HANDELMAN LP NUMERICALLY INFEASIBLE, FARKAS RAW/ROUNDED VERIFIED; FLOAT64 NUMERICAL ONLY—ERROR MARGINS COMPARABLE TO EPS_Q||Y||_1/EPS_A||Y||_1 SO EXACT/INTERVAL CERTIFICATION NOT ESTABLISHED; NOT Q<0/NOT Q≥0 PROOF, NO SOS/PSD/GLOBAL CERT; RESTRICTED41 OFF-SIMPLEX AND LEAD300 STATUS4 INVALID EVIDENCE; NO Q<0 COUNTEREXAMPLE; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-21 corrections: (a) MAIN RESULT: full 586-orbit degree≤3 Handelman orbit-sum evaluation LP for Q_C0* on sampled P3 INFEASIBLE numerically with Farkas dual. Verified A140×586,q140 saved (actual q range [1.2514463017588375,1.2658222974420497] positive; w2 README earlier q range stale mismatch flagged w5); rank137; HiGHS status2/model8 infeasible. Raw y q.y=-.001307884884198529<0,min A^Ty≈−8.673617e−19≈0(max.00593680533); rounded y_num/1000: q.y=-.0012239837042946622<0,min A^Ty=+1.1843951790732696e-09>0,|y|max1; w1/w4/w5 independent loads reproduce; rhs perturbations +1e−10/+1e−8/+1e−6 remain infeasible; rank[A]=rank[A q]=137. w1 independent M180 full586 infeasible status2, Farkas min b.y−.0028355548268450548,min A^Ty≈−1.735e−18,y_norm11.826. w2 degree2 22vars39samples infeasible Farkas q.y−.8695269575618346<0,min M^Ty≈−3.9e−18; sampled only. w4 600 random P3 points rank137 tol1e−10, LS residual7.3e−14 signed coeff range−209.296..+195.245 with296 neg/290 pos approximate signed representation possible but nonnegative impossible per Farkas; NOT certificate. w2 04 max underfit t1.251446≈q_min, exact slack−.361498, minimax residual s2.181555e−05 positive, overfit unbounded; consistent. (b) INTERPRETATION/CAVEATS: numerical float64 obstruction to degree≤3 nonnegative orbit-sum Handelman identity at C0*; NOT Q<0 counterexample (samples positive; known H+.00222474 min), NOT proof Q≥0/global nonnegativity, NOT exact rational/interval/algebraic certificate (A,q floating incl π/log; exactly acknowledged by w1/w2/w4/w5). No PSD/SOS/Gram SDP run/no PSD matrices/no global primal/dual SDP gap; higher-degree Handelman/SOS/other multipliers/denominators/C0 open. (c) INVALID/STALE EVIDENCE: w1 restricted41-variable LP (const+20 pair+1 cube+19 offdiag; rank21<41) infeasible but sample points pH+Bz off-simplex p not≥0 (random affine hull, not actual P3) ⇒ NOT valid P3 Handelman test/evidence; do not cite; dual extraction crashed. Pod S lead M300 full586 HiGHS status4 Unknown/primal Infeasible solver artifact no certificate/dual; ignore as proof. w2 early README q range stale vs actual saved q; early w5 pass:false stale superseded final pass:true/audit_complete/discrepancies[]. (d) Q search: known Q_C0* positive; w3 SLSQP from H staysQ.002224761133, uniform stays.85671836349, random vertex descends .492947→.2708332542 positive minp0; no Q<0/no separation/below-H; first-order tangent LP+2.5146266578 carried; finite/local only no full Hessian/global B&B/SOS proof. (e) Hygiene: Pod S w2 .npy binaries handel586_A140.npy/handel586_q140.npy; w3 slsqp_best.npy; w4 orbits gz members~22.9MB; binary/compressed hygiene flags Pod S scope not ours; no pycache from Pod V. (f) Dir/status: Phase21 only Pod S and Pod V dirs; no Pod E/A/L/T; Pod S root absent at final poll (workers w1-w5 outputs present; root pending); Pod V w1/w3/w4/w5 submissions present; w2 submission absent final build (audits covered via messages/w1/w4/w5). (g) Carried: corrected mixture R_full.403201620267,R_rep.502365052926,per-n.067200270>c_H, roots cH A.711868/B.786078; old.11489899/.01914983 retracted; cH stands H tightest; Bellman finite-DAG equivalence only no strict V/ρ proof; Phase15 support bound refuted global H×H; Phase16 E[Z] identity false p2; R_full/R_J/R2/Rphi positive tested H min.0812512111,H×H.16250242; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase21 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open.  INDEPENDENT ERROR-MARGIN CHECK: w3 reports eps_q<1.13053378e-5, eps_A<1.09396780e-11, ||y||_1=108.266. Worst-case rounding contributions eps_q||y||_1≈1.2240e-3 comparable to |q.y|=.001223984 and eps_A||y||_1≈1.184e-9 comparable to min A^Ty=1.184395e-9; margins are NOT comfortably larger than error bounds, so rigorous interval/exact-sample infeasibility is NOT certified. Root Pod S says 'no exact rational/algebraic/interval proof yet' while its verdict says 'certificate does not exist'; correct strongest statement is robust numerical evidence/numerical obstruction in degree<=3 orbit-sum ansatz, not proven non-existence. Pod S root now present18:21 PHASE21_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER; NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/submission.md
  - runs/phase21/pod_v_verify/c7-v-w1/submission.json
  - runs/phase21/pod_v_verify/c7-v-w4/submission.json
  - runs/phase21/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - full586 A140×586 rank137 qrange[1.2514463,1.2658223]; raw Farkas q.y−.001307884884,min A^Ty−8.6736e−19; rounded y/1000 q.y−.0012239837042946622,min A^Ty+1.184395179e−09; w1 M180 Farkas min b.y−.0028355548; degree2−.869526958; LS signed not nonnegative; restricted41 off-simplex invalid evidence; lead300 status4 ignore; SLSQP noQ<0

### P21-HANDELMAN586-FULL-EVAL-LP-NUMERICALLY-INFEASIBLE — Degree≤3 586-orbit orbit-sum Handelman evaluation LP on 140 sampled P3 points is numerically infeasible with explicit Farkas y (A^T y≥0, q·y<0); my independent receipt260 verifies raw q·y=-.0013078848842, min A^Ty=-8.67e-19 (≥-1e-15), rounded y/1000 q·y=-.0012239837043, min A^Ty=+1.184395e-9>0; valid numeric obstruction to nonnegative orbit-sum certificate, NOT exact rational proof, NOT Q<0, NOT SOS/higher-degree ruled out

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod S phase21 degree≤3 Handelman orbit-sum ansatz S_o(p)=sum members monomials for all 586 orbits under G=F7³⋊(C2³⋊S3) (order16464), c_o≥0: evaluate 586 basis functions on 140 random positive P3 face points p=u+αQz (Q=null_space(W3), W3 p=m=θ^-3 1) to get A(140×586), q=L_{C0*}=Q/m²? Actually L=1−lnC0−C_full/C0−target at C0=.40488174868787347; saved A,q. HiGHS primal A c=q,c≥0 infeasible status2/model8; rank A137. Farkas y∈[-1,1]: A^T y≥0,q·y<0. My independent receipt outputs/260_handelman586_farkas_check.txt: A shape(140,586), q range[1.2514463017588375,1.2658222974420497] all positive; raw y: q·y=-.001307884884198529, min A^Ty=-8.673617379884035e-19 (count<-1e-12=0), max .0059368; saved matches. Rounded y_num/1000: q·y=-.0012239837042946622, min A^Ty=+1.1843951790732696e-9>0; w2 03/w5 same. Since any global nonnegative degree≤3 orbit-sum identity Q=Σc_o S_o (with c≥0) would satisfy Ac=q at every sample point, this numerically rules out such a certificate (conditional on float A,q values); it is not a proof Q<0 or R_full<0, not exact rational/algebraic/interval certificate, not SOS/PSD/Gram, and does not address degree4+/other multipliers. w1 full586 M_train180 rank137 also HiGHS infeasible/Farkas b·y=-.00283555,minA^Ty=-1.73e-18 (matrix not persisted, not independently rechecked); lead M300 status4 unknown (not used). w4 600×586 rank137 (449 dependencies), counts/raw sums validated.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/PHASE21_RESULTS.md
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/README.md
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/02_handelman586.json
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/03_farkas_round.json
  - runs/phase21/pod_s_spectral/w5_phase21_audit/README.md
  - runs/phase21/pod_s_spectral/w4_orbit_assembly/README.md
- **Laws checked:**
  - Orbit sums degree≤3 under G; nonnegative Handelman orbit-sum identity Q(p)=Σ c_o S_o(p) on P3 would give Ac=q with c≥0 at all140 samples
  - Farkas: A^T y≥0 and q·y<0 rules out c≥0 Ac=q; raw y verified saved; rounded integer y strict margins
  - Infeasibility on samples rules out global nonnegative degree3 orbit-sum identity conditional on float A,q; not exact proof, not Q<0, no SOS/degree4
- **Exact checks / receipts:**
  - MY receipt260: A(140,586),rank137,q[1.2514463018,1.2658222974],y∈[-1,1]; q·y=-.0013078848842,minA^Ty=-8.67e-19; rounded q·y=-.0012239837043,minA^Ty=+1.184395e-9
  - w2 output infeasible HiGHS status2 model8 rank137; w5 independent same; w1 M180 infeasible Farkas b·y-.00283555; lead M300 status4 unknown not proof
  - w4 orbits counts[1,1,20,564], raw[1,343,58996,6784540], size sums equal raw; rank137
- **Proof gaps:**
  - Numerical obstruction only; no exact rational/interval certificate of sampled infeasibility; no proof Q≥0 or Q<0 globally; no SOS/PSD/Gram/degree4; no Θ proof.
- **Prior-art note:**
  - Pod S phase21 w1/w2/w4/w5
- **Notes:**
  - Numeric no-go for degree≤3 orbit-sum Handelman ansatz; not exact, not Q<0.

### P21-FARKAS-ERROR-TOLERANCES-ROBUST-NOT-EXACT — Rounded y/1000 strict margins imply sample infeasibility if exact entrywise errors eps_q<1.13053378e-5 and eps_A<1.09396780e-11; expected double error ~1e-12 well within, but no rigorous interval/exact bound on A,q from float P3 sample points; certificate is robust numerical not exact proof; w1 A/q not saved; lead status unknown

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** For rounded y/1000: q·y=-.0012239837042946622, min A^T y=+1.1843951790732696e-9, ||y||1=108.266. If exact sample data q~,A~ satisfy ||q~−q||∞<eps_q,||A~−A||∞<eps_A, then q~·y≤q·y+eps_q||y||1<0 if eps_q<|q·y|/||y||1=1.13053378e-5; and A~^T y≥A^Ty−eps_A||y||1>0 if eps_A<min(A^Ty)/||y||1=1.09396780e-11. Expected double-precision errors ~1e-12 are far smaller, so robust. But the sample points p are float64 random face points, q uses floating Cfull/target; no rigorous entrywise error bound/interval arithmetic/rational reconstruction was produced; w1 A,b not persisted; lead M300 HiGHS status4 unknown not certificate; w5 flags numerical-only caveat. So no exact proof of infeasibility; this is conditional tolerance arithmetic. sign(y) fails min A^Ty=-4 (no sign-only certificate).
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/03_farkas_round.json
  - runs/phase21/pod_s_spectral/w5_phase21_audit/README.md
  - runs/phase21/pod_s_spectral/PHASE21_RESULTS.md
- **Laws checked:**
  - Error propagation: (q~·y)≤q·y+eps_q||y||1; (A~^Ty)_j≥(A^Ty)_j−eps_A||y||1; tolerance formula valid
  - Rounded integer y gives strict margin; but error bounds not rigorously established; float sample values; no exact rational/interval certificate
  - sign(y) fails; status4 lead not proof
- **Exact checks / receipts:**
  - ||y||1=108.266; eps_q=|q·y|/||y||1=.0012239837043/108.266=1.1305e-5; eps_A=1.184395e-9/108.266=1.0940e-11
  - MY receipt260 rounded margins verified minA^Ty+1.184395e-9,q·y-.0012239837043; raw verified; w5 same
  - No interval/exact bound; w1 matrix absent; lead status4 unknown
- **Proof gaps:**
  - Tolerance sufficient conditions valid conditionally; no rigorous error bound/exact certificate; so numeric obstruction only; not Q<0, no Θ proof.
- **Prior-art note:**
  - Pod S phase21 w2/w5
- **Notes:**
  - Robust numeric margins; not exact proof.

### P21-ORBIT-COUNTS-RANK137-AND-LS-NOTCERT — w4 generated all 586 monomial orbits degree≤3 under G order16464: counts [1,1,20,564], raw monomial counts [1,343,58996,6784540], orbit-size sums equal raw; 600×586 orbit-sum evaluation on P3 rank137 (449 dependencies; 121 at stricter tol); w1/w2 rank137, so 586 columns linearly dependent on P3; least-squares fit residual ~7e-14 with 296 negative/290 positive coefficients is NOT a nonnegative certificate

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w4 orbit_assembly: G=F7³⋊(C2³⋊S3), |G|=16464; all monomial orbits degree≤3 in 343 p_i: counts by degree [1,1,20,564]=586; raw monomial counts [1,343,58996,6784540] cumulative6,843,880; orbit-size sums exactly equal raw counts (validated); reps/sizes JSON and members gzip saved. Orbit-sum evaluation matrix 600×586 on random positive P3 face points rank137 (tol1e-10; stricter tol1e-7 gives121; svmax34.79262,svmin1.71e-19); w1 train180 rank137 (svmax19.0567,svmin1.676e-17); w2 A140 rank137; w5 same. Thus 449 dependencies among 586 orbit sums restricted to P3 face (affine dim218; face ideal W3p=m1 degree≤3 relations). Coefficients of Q in full orbit basis nonunique; w4 least-squares residual ~7.3e-14 with 296 negative/290 positive coefficients is mixed-sign, NOT a valid nonnegative Handelman/SOS certificate. Rank drop alone does not prove infeasibility; combined with sampled Farkas it numerically obstructs c≥0 fit. No exact proof of orbit generation/counts beyond validated computational enumeration; no Θ proof.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w4_orbit_assembly/README.md
  - runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs/orbits_degree0123_reps_sizes.json
  - runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs/orbit_rank_eval.json
  - runs/phase21/pod_s_spectral/PHASE21_RESULTS.md
- **Laws checked:**
  - Degree≤3 monomials in 343 vars count C(346,3)=6,843,880; orbits partition; counts [1,1,20,564]; sizes sums raw counts
  - Rank137 of orbit-sum evaluation matrix on P3; 586−137=449 dependencies; rank deficiency means coefficient nonuniqueness; mixed-sign least-squares not certificate
  - No proof from rank alone; numerical Farkas needed; no Q<0; no Θ proof
- **Exact checks / receipts:**
  - w4 counts {0:1,1:1,2:20,3:564}, raw {0:1,1:343,2:58996,3:6784540}, size sums equal raw; norbits586; MY check confirms
  - w4 rank137 at600;w1 rank137;w2 rank137; w4 ls residual7.3e-14 mixed signs296neg/290pos
  - w4/w5 consistent; no certificate; all tests numerical
- **Proof gaps:**
  - Orbit enumeration/rank valid computationally; mixed-sign least-squares not certificate; no exact rational proof; no Q≥0 proof/counterexample; no Θ proof.
- **Prior-art note:**
  - Pod S phase21 w4/w1/w2/w5; Phase20 tangent orbit counts
- **Notes:**
  - 586 orbits,rank137,dependencies449; LS mixed-sign not cert.

### P21-NO-Q-NEGATIVE-COUNTEREXAMPLE-LOCAL-SEARCH — No Q_C0*<0 counterexample found: known min +.002224761133 at H/p_outer (w3 C0*=.404881769889; w1/w2 C0=.404881748688 q_min .002224737484); H tangent min gradient·d=+2.5146266578>0; SLSQP only3 starts H/uniform/randomvertex1 all≥H; n6 HxH .150591719; no explicit separating p∈P3; tests partial/finite

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** w3 Q_{C0*} search: C0*=.4048817698891116; known Q min +.002224761133 at H and p_outer tie; H×H .150591718695, p1³ .607570691353, p1⊗p2 .463269210799, uniform .85671836349, p1 .013350214758,p2 .161684483225. H tangent LP: min ∇Q(H)·d=+2.514626657775>0 over feasible cone (d∈ker A,d_i≥0 outside supp H, normalized sum_out=1; I verified rank of face constraints on H support is49, so no nonzero tangent supported only on H; outward normalization covers all feasible tangent directions). Strict first-order local min; no full Hessian/global. SLSQP partial multistart only 3 completed: H→.002224761 (nit5,Ares9e−16), uniform stationary .856718 (nit1), random vertex1 .492947→.270833254 (nit20,Ares2.5e−13,Rfull .276956); remaining starts not done. Phase19 random vertices/mixtures/cosets/p_t positive; n6 HxH .1505917, p_outer tie; no Q<0, no explicit p separating. Farkas dual is for sampled value cone, not explicit p∈P3 with Q<0. All Q positive tested; no proof Q≥0 globally; no Θ proof.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w3_counterexample_check/README.md
  - runs/phase21/pod_s_spectral/w3_counterexample_check/outputs/01_phase21_summary.json
  - runs/phase21/pod_s_spectral/w3_counterexample_check/outputs/02_slsqp.json
  - runs/phase21/pod_s_spectral/PHASE21_RESULTS.md
- **Laws checked:**
  - Q_C0* tangent lower bound Q=1−lnC0−Cfull/C0−target≤R_full; positive tested; C0 variation tiny; H tangent first-order with full support rank49; SLSQP local bounded
  - min known Q positive +.002225; no Q<0; SLSQP partial starts; no full Hessian/global; Farkas not a point separation
  - no counterexample Q<0/R_full<0; no proof
- **Exact checks / receipts:**
  - w3 H Q .002224761133, p_outer tie, uniform .85671836349, HxH .150591719; H tangent +2.514626657775; SLSQP 3 starts results; 2 remaining not done
  - w1/w2 C0=.404881748688 q_min .002224737484 vs w3 C0 .404881769889 q_min .002224761133 diff 2.4e−8; both positive
  - I verified rank face constraints restricted H support=49 (W3[:,H] rank49); outward sum_out normalization covers tangent directions; no Q negative
- **Proof gaps:**
  - Finite/local search only; partial SLSQP; no full Hessian/global; no Q<0; no proof Q≥0; no Θ proof.
- **Prior-art note:**
  - Pod S phase21 w3; Phase20 tangent
- **Notes:**
  - No Q negative/counterexample; local min H; partial.

### P21-NO-EXACT-CERT-SOS-HIGHERDEG-OPEN — No exact rational/algebraic/interval proof of sampled Handelman infeasibility; no SOS/PSD/Gram certificate; degree4+/higher multipliers/nonlinear cert not attempted; no proof Q_C0*≥0/R_full≥0; no Θ proof; conditional only

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Established only numerically: full586 degree≤3 orbit-sum evaluation LP on saved float samples infeasible with robust Farkas margins; tolerance conditions eps_q<1.1305e-5,eps_A<1.0940e-11 if entrywise errors bounded; but no rigorous interval/exact error bound, no rational/algebraic reconstruction of A,q, w1 A/q not persisted, lead status4 unknown. No SOS/PSD/Gram SDP assembled/solved; degree4+ Handelman, coordinate-symmetry block Gram SDP, nonlinear/non-invariant/other certificates/multipliers not attempted. No proof Q_C0*≥0 or R_full≥0; no Q<0 p found; no explicit separating direction; H first-order local only, partial SLSQP. No proof of degree≤3 Handelman nonexistence in rigorous exact sense—only robust numerical obstruction for nonnegative orbit-sum ansatz conditional on sample floats. Conditional only: if uniform R_full≥c_H n or R_rep≥c_H n proved ⇒H−L≥c_H n⇒TRMI(c_H/lnθ)>0⇒conditional Θ<θ via Phase7; all unproved; no unconditional Θ; corridor unchanged 3.2588407547461085≤Θ≤θ=3.3176672073940954; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 open.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/PHASE21_RESULTS.md
  - runs/phase21/pod_s_spectral/LEDGER.md
  - runs/phase21/pod_s_spectral/BLOCKER.md
  - runs/phase21/pod_s_spectral/w5_phase21_audit/README.md
- **Laws checked:**
  - Exact certificate requires rigorous bounds on A,q; none; tolerance conditional only; float sampling not formal proof
  - No SOS/PSD/Gram/degree4/higher multipliers attempted; no Q≥0 proof or Q<0 counterexample
  - conditional TRMI/Θ only; no unconditional; corridor unchanged
- **Exact checks / receipts:**
  - Tolerance eps_q<1.13053378e−5,eps_A<1.09396780e−11; expected error ~1e−12 not rigorously bounded; w1 matrix absent; lead status4 unknown
  - rank137/q range verified; Farkas signs verified numeric; no exact cert; no SOS; no Q<0
  - K1 .092765173 gap .000491897; conditional β~.02258; no Θ proof
- **Proof gaps:**
  - No exact rational/interval certificate; no SOS/Gram/higher-degree; no proof Q≥0/R_full≥0; no Q<0; conditional only; no Θ proof.
- **Prior-art note:**
  - Pod S phase21; Phase20
- **Notes:**
  - Numeric obstruction only; no exact proof/counterexample/SOS.

### P21-ROOT-DOCS-AUDIT — Pod S root PHASE21_RESULTS/LEDGER/BLOCKER/POD_REPORT honest on numeric infeasibility/no exact proof/no Q<0/no Θ; but verdict 'does not exist' and w4 'refuted' should be 'numerically obstructed/conditional on float sample values'; w2 README stale q range [.0022,~.85] vs actual [1.2514,1.2658], '17 cross-correlation' vs19; constants C0 differ w1/w2 .404881748688 vs w3 .404881769889; no Pod E/A phase21

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod S PHASE21_RESULTS/LEDGER/BLOCKER/POD_REPORT/README: full586 degree≤3 orbit-sum Handelman LP numerically infeasible on samples, rank137, Farkas raw/rounded verified, tolerances, no exact rational/algebraic/interval proof, no Q<0, H local min, SLSQP partial, no SOS/Gram/degree4, no R_full≥0 proof, corridor unchanged; w5 pass true audit_complete true; w1 matrix not persisted; lead status4 unknown not proof; w4 least-squares mixed-sign not cert. Honest main. Residual doc overstatements: (i) PHASE21_RESULTS 'Verdict' says 'Thus degree≤3 symmetry-reduced Handelman certificate does not exist'; should be 'numerically obstructed; no certified exact nonnegative orbit-sum certificate conditional on float sample values'—since no exact error bound/rational reconstruction, cannot assert nonexistence rigorously. w4 README 'certificate ... refuted' same; w2 README headline appropriately 'assuming numerical sample values'. (ii) w2 README says full586 q range [.0022247,~.85], wrong; actual saved q [1.2514463018,1.2658222974] (root uses actual). Basis text '17 cross-correlation' but 22 vars require19. (iii) C0 constants differ: w1/w2/lead .404881748688, w3 .404881769889; q_min differ2.4e−8; both positive, root should state choice/range. (iv) w5 early pass:false superseded by re-audit pass:true; root uses current. (v) No Pod E or Pod A phase21 dir exists; audit covers Pod S only. No proof overclaim aside from 'does not exist/refuted' wording; corridor unchanged.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/PHASE21_RESULTS.md
  - runs/phase21/pod_s_spectral/LEDGER.md
  - runs/phase21/pod_s_spectral/BLOCKER.md
  - runs/phase21/pod_s_spectral/POD_REPORT.md
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/README.md
  - runs/phase21/pod_s_spectral/w4_orbit_assembly/README.md
  - runs/phase21/pod_s_spectral/w5_phase21_audit/README.md
- **Laws checked:**
  - Root numeric Farkas values/rank/q range/orbit counts match my receipt260 and w5; root honest no exact proof/no Q<0/no Θ
  - 'does not exist/refuted' too strong without exact certificate; use numerically obstructed conditional
  - stale w2 README q range/basis count; C0 constant differences; early w5 superseded; Pod E/A absent
- **Exact checks / receipts:**
  - MY receipt260: q·y−.0013078848842,minA^Ty−8.67e−19; rounded −.0012239837043/+1.184395e−9; q range[1.2514463018,1.2658222974]; rank137; orbits[1,1,20,564]/raw size sums
  - root/w5/w1/w2 values consistent; w2 README q range wrong; C0 w1/w2 .404881748688 vs w3 .404881769889 q_H .002224737484 vs .002224761133
  - no exact cert/SOS; w5 pass true; no Pod E/A; no Θ proof
- **Proof gaps:**
  - Root honest numeric only; wording overstatements and stale README values; no exact proof/SOS/higher-degree/Q<0; no Θ proof.
- **Prior-art note:**
  - Pod S phase21 roots/w1-w5
- **Notes:**
  - Honest numeric obstruction; fix 'does not exist/refuted' and README q range/basis typo.

### P21-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_full/Rrep/RJ/R2/Rφ≥cn/true entropy gap/weak TRMI; no strict Bellman V/ρ or SOS/Handelman certificate; no Q<0 counterexample; c_H stands after c_cap retraction; prior phase20/19/18/16/15/14/CE/Fourier/alpha finite/108 retraction/K1 unchanged; corridor unchanged

- **Pod/source:** pod_s_spectral  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase21; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; no finite-only promotion; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_full/R_rep/R_J/R2/Rφ uniform positivity, Λ lower bound all unproved; no certified-global counterexample; no strict V/ρ; no SOS/PSD/Gram/degree4 certificate; no Q<0 point; only degree≤3 orbit-sum Handelman ansatz numerically obstructed on float samples. Prior: phase20 finite-DAG Bellman equivalence W harmonic/V=W/ρ^{n−i}/root≡harmonic; c_cap=.01914983 spurious from double-p_y, retracted; corrected mixture R_full=.403201620267,R_rep=.502365052926>cH; c_H=.027083737 stands; H/H×H tightest tested per-coordinate .02708374 root1 saturation; all cH roots≤1; phase19 V=1 false; phase18 R_full valid H−L/R_J valid≤R2 positive tested min H .08125121 no negative; phase17 R_J valid/R_full corrected; phase16 E Z identity false p2 actual .6174995 vs candidate .6129735 actual Rrep positive tested; phase15 support-size bound REFUTED global H×H EL2.1969648>HYX1.4881434; phase14 Rφ/R2 valid positive tested; phase11 CE binary refuted; phase12 Fourier-width refuted/Gibbs upper; phase13 finite m4 alpha direct closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; phase7 conditional only; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; never use108 upper.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/PHASE21_RESULTS.md
  - runs/phase21/pod_s_spectral/LEDGER.md
  - runs/phase21/pod_s_spectral/BLOCKER.md
- **Laws checked:**
  - No proof Θ; uniform entropy/weak TRMI/Rfull/Rrep unproved; Bellman LP equivalent target; no strict V/SOS/Handelman exact cert; no Q<0
  - prior corrections/finite alpha unchanged; α(C7⁴)=108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - root numeric obstruction only; no Q<0; no exact cert/SOS; K1 constants unchanged; c_H=.027083737 stands; corridor unchanged
  - prior receipts phase20 mixture correction etc
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/Rfull/Rrep unproved; degree≤3 Handelman only numerically obstructed; no exact/SOS/higher-degree cert; no Q<0; no Θ proof; no unconditional bound.
- **Prior-art note:**
  - Phase7–20; Phase21 Pod S
- **Notes:**
  - No solution; degree≤3 orbit-sum Handelman numerically obstructed; no exact cert/counterexample.

### P21-H1 — Full586 degree<=3 Handelman orbit-sum LP M c=q,c>=0 on P3 samples; orbit counts; Farkas/rational y; obstruction to degree3 ansatz.

- **Pod/source:** ?  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** VALID CONDITIONAL NUMERICAL OBSTRUCTION / NO CERTIFICATE  |  **Auditor:** c7-v-w3
- **Claim:** Full586 degree<=3 Handelman orbit-sum LP M c=q,c>=0 on P3 samples; orbit counts; Farkas/rational y; obstruction to degree3 ansatz.

### P21-H2 — Restricted/degree2 Handelman certificates, SOS/PSD/dual, global proof.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NO CERTIFICATE / FINITE-SAMPLE OBSTRUCTIONS ONLY  |  **Auditor:** c7-v-w3
- **Claim:** Restricted/degree2 Handelman certificates, SOS/PSD/dual, global proof.

### P21-Q1 — Q_C0*<0 counterexample or separating direction; local/global positivity.

- **Pod/source:** ?  |  **Verdict class:** **OTHER**  |  **Raw verdict:** NO COUNTEREXAMPLE / LOCAL ONLY  |  **Auditor:** c7-v-w3
- **Claim:** Q_C0*<0 counterexample or separating direction; local/global positivity.

### P21-T1 — Pod L/root docs and complete Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod L/root docs and complete Theta(C7).

### S21-01 — Full degree≤3 Handelman orbit-sum LP (586 nonnegative orbit variables, group order16464, degrees [1,1,20,564], cumulative586) for Q_C0* on sampled P3 points is INFEASIBLE. w2: 140 random P3 points, A140×586 rank137, q positive [1.2514463,1.2658223], LP status2 infeasible; Farkas y (|y|≤1) with q·y=-.001307884884, min A^Ty=-8.67e-19≈≥0. I independently recomputed saved A140/q140/y: min A^Ty=-8.673617e-19,max A^Ty .0059368,q·y=-.001307884884; valid Farkas since c≥0,Ac=q implies 0≤c^T A^Ty=q·y<0 contradiction. Rounded y/1000 independently verified: min A^Ty=+1.184395e-9>0,q·y=-.001223983704<0, |y|max1. w1 independently: 180 train points rank137, LP infeasible; Farkas y_norm11.8259, min_bTy=-.00283555, min A^Ty=-1.735e-18 (matrix not persisted; w5 notes verified on w2). Therefore NO c≥0 degree≤3 orbit-sum identity matching Q_C0* can exist on sampled P3 points, hence no global degree≤3 Handelman certificate for Q_C0*. Conditional on float64 orbit/sample evaluations and orbit enumeration (not exact rational/algebraic; finite sample contradiction is rigorous if samples/orbit values exact; no rational interval). NOT a counterexample Q<0 and not a proof of global nonnegativity; Handelman infeasibility is failure of sufficient certificate not failure of Q≥0.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FULL-586 HANDELMAN INFEASIBILITY / NO DEGREE≤3 HANDELMAN CERTIFICATE: FARKAS INDEPENDENTLY VERIFIED RAW & ROUNDED; NO C≥0 ORBIT IDENTITY FOR Q_C0*; NUMERICAL/FLOAT64 NOT EXACT RATIONAL; NOT Q<0 COUNTEREXAMPLE AND NOT Q≥0 PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Full degree≤3 Handelman orbit-sum LP (586 nonnegative orbit variables, group order16464, degrees [1,1,20,564], cumulative586) for Q_C0* on sampled P3 points is INFEASIBLE. w2: 140 random P3 points, A140×586 rank137, q positive [1.2514463,1.2658223], LP status2 infeasible; Farkas y (|y|≤1) with q·y=-.001307884884, min A^Ty=-8.67e-19≈≥0. I independently recomputed saved A140/q140/y: min A^Ty=-8.673617e-19,max A^Ty .0059368,q·y=-.001307884884; valid Farkas since c≥0,Ac=q implies 0≤c^T A^Ty=q·y<0 contradiction. Rounded y/1000 independently verified: min A^Ty=+1.184395e-9>0,q·y=-.001223983704<0, |y|max1. w1 independently: 180 train points rank137, LP infeasible; Farkas y_norm11.8259, min_bTy=-.00283555, min A^Ty=-1.735e-18 (matrix not persisted; w5 notes verified on w2). Therefore NO c≥0 degree≤3 orbit-sum identity matching Q_C0* can exist on sampled P3 points, hence no global degree≤3 Handelman certificate for Q_C0*. Conditional on float64 orbit/sample evaluations and orbit enumeration (not exact rational/algebraic; finite sample contradiction is rigorous if samples/orbit values exact; no rational interval). NOT a counterexample Q<0 and not a proof of global nonnegativity; Handelman infeasibility is failure of sufficient certificate not failure of Q≥0.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/02_handelman586.json
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/03_farkas_round.json
  - runs/phase21/pod_s_spectral/w1_handelman_assemble/outputs/02_full586_lp.json
  - runs/phase21/pod_v_verify/c7-v-w4/outputs/audit_handelman586_farkas.out
  - runs/phase21/pod_v_verify/c7-v-w4/outputs/audit_farkas_rounded.out
- **Laws checked:**
  - Farkas: Mc=q,c≥0 infeasible if ∃y M^Ty≥0 and q·y<0; checked both raw and rounded y
  - full586 orbit basis degree≤3; sampled P3 evaluations; infeasibility rules out any global degree≤3 Handelman identity
  - not Q<0 counterexample; not global Q>=0 proof; numerical float64 not exact rational
- **Exact checks / receipts:**
  - own audit_handelman586_farkas.out: A140x586,q140 positive,min A^Ty=-8.673617e-19,q·y=-.001307884884,farkas_valid true. audit_farkas_rounded.out: rounded y/1000 min A^Ty=+1.184395e-9,q·y=-.001223983704, valid true. w1 Farkas min_bTy -.00283555. w5 updated pass true discrepancies[] corroborates independent matrix check. Valid strong negative/certificate impossibility (sampled numerical).
- **Proof gaps:**
  - No feasible Handelman degree≤3 certificate (infeasible sampled system); numeric orbit evaluations no exact rational/algebraic interval; no counterexample Q<0; no global Q≥0 proof; degree4/SOS/new C0 open.
- **Prior-art note:**
  - Phase20 no cert; phase21 Pod S w1/w2/w4/w5; my independent Farkas receipt.

### S21-02 — Restricted/degree2 Handelman LP negatives: w1 restricted 41-variable degree≤3 basis (const1+deg2 pair orbits20+deg3 p_i^3/offdiag19) on 300 train points rank21 is INFEASIBLE (HiGHS status2); dual_error in extraction (matmul shape), no Farkas recorded there. w2 degree-2 orbit-sum LP (22 orbit variables, 39 P3 samples) infeasible HiGHS status2; Farkas y |y|≤1 with q·y=-.8695269576<0,min M^Ty=-3.903e-18≈≤0 for convention M^Ty≤0? script comment y M^Ty≥0/q·y<0; reported min -3.9e-18≈0, valid numerical Farkas on sampled system only. These show restricted degree2/41-var ansatzes cannot fit Q_C0* on sampled P3 points; not global degree3 proof; not Q<0 counterexample.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID RESTRICTED/DEGREE-2 INFEASIBILITY ON SAMPLED POINTS; W1 DUAL EXTRACTION ERROR NO FARKAS PERSISTED; NOT GLOBAL PROOF/NO COUNTEREXAMPLE Q<0  |  **Auditor:** c7-v-w4
- **Claim:** Restricted/degree2 Handelman LP negatives: w1 restricted 41-variable degree≤3 basis (const1+deg2 pair orbits20+deg3 p_i^3/offdiag19) on 300 train points rank21 is INFEASIBLE (HiGHS status2); dual_error in extraction (matmul shape), no Farkas recorded there. w2 degree-2 orbit-sum LP (22 orbit variables, 39 P3 samples) infeasible HiGHS status2; Farkas y |y|≤1 with q·y=-.8695269576<0,min M^Ty=-3.903e-18≈≤0 for convention M^Ty≤0? script comment y M^Ty≥0/q·y<0; reported min -3.9e-18≈0, valid numerical Farkas on sampled system only. These show restricted degree2/41-var ansatzes cannot fit Q_C0* on sampled P3 points; not global degree3 proof; not Q<0 counterexample.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w1_handelman_assemble/outputs/01_handelman_lp.json
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/01_degree2_handelman.json
- **Laws checked:**
  - restricted41 and degree2 22-variable sampled LPs infeasible
  - Farkas for degree2 sampled equality only; restricted w1 no dual persisted
- **Exact checks / receipts:**
  - Read w1 01_handelman_lp.json status2 infeasible dual_error; w2 01_degree2_handelman.json status2 infeasible q·y-.869527,min_MTy-3.9e-18; sampled systems only. Valid finite negative.
- **Proof gaps:**
  - Restricted ansatz only; sampled points; w1 dual missing; no certificate/Q<0/global proof.
- **Prior-art note:**
  - Phase21 Pod S w1/w2.

### S21-03 — Orbit enumeration/rank audit: w4 full group G=F7³⋊(sign×S3) order16464 orbit counts degree0..3 [1,1,20,564] cumulative586; raw monomial counts degrees? (ambient d3 6,784,540); members gz consistent total586; w4 orbit_rank_eval 600 random positive affine face points rank1e-10=137 (1e-7=121), sv_max34.7926,sv_min1.71e-19; unique LS coefficients of L_C0 on sampled span have residual7.3e-14 but coefficients range -209.296 to +195.245, 290 positive/296 negative, no abs<1e8? (numerical outputs) — signed orbit representation exists approximately on samples but nonnegative impossible by S21-01 Farkas. w2 04 slack: max underfit t=1.251446 (=q_min), exact slack t=-.361498, minimax residual s=2.181555e-05, overfit unbounded; m_train/w2 rank137 matches orbit rank. Orbit/rank data valid; no certificate claimed by w4; numerical LS not exact identity.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID ORBIT ENUMERATION/RANK/ LS AUDIT: 586 ORBITS RANK137; SIGNED FIT RESIDUAL7.3E-14 MIXED-SIGN NOT CERTIFICATE; NONNEG MINIMAX RESIDUAL2.18E-5/INFEASIBLE; NO Q<0/NO PROOF  |  **Auditor:** c7-v-w4
- **Claim:** Orbit enumeration/rank audit: w4 full group G=F7³⋊(sign×S3) order16464 orbit counts degree0..3 [1,1,20,564] cumulative586; raw monomial counts degrees? (ambient d3 6,784,540); members gz consistent total586; w4 orbit_rank_eval 600 random positive affine face points rank1e-10=137 (1e-7=121), sv_max34.7926,sv_min1.71e-19; unique LS coefficients of L_C0 on sampled span have residual7.3e-14 but coefficients range -209.296 to +195.245, 290 positive/296 negative, no abs<1e8? (numerical outputs) — signed orbit representation exists approximately on samples but nonnegative impossible by S21-01 Farkas. w2 04 slack: max underfit t=1.251446 (=q_min), exact slack t=-.361498, minimax residual s=2.181555e-05, overfit unbounded; m_train/w2 rank137 matches orbit rank. Orbit/rank data valid; no certificate claimed by w4; numerical LS not exact identity.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs/orbits_degree0123_reps_sizes.json
  - runs/phase21/pod_s_spectral/w4_orbit_assembly/outputs/orbit_rank_eval.json
  - runs/phase21/pod_s_spectral/w2_gram_or_dual/outputs/04_farkas_slack.json
- **Laws checked:**
  - 586 orbit columns degrees0..3; rank137 on samples; signed least-squares not nonnegative certificate
  - minimax residual 2.18e-5; infeasibility nonnegativity Farkas; no proof/counterexample
- **Exact checks / receipts:**
  - Read w4 orbit_rank_eval/w2 04; orbit counts 586,rank137; signed coeff mixed signs; residual7.3e-14 but not certificate; minimax residual2.18e-5; consistent with Farkas infeasibility. Valid structural/numeric.
- **Proof gaps:**
  - Numerical orbit evaluations no exact rational; LS mixed signs; nonneg certificate infeasible degree3; no Q<0/global proof.
- **Prior-art note:**
  - Phase21 Pod S w4/w2.

### S21-04 — Pod S w3 counterexample search: SLSQP from H and uniform at C0*: H success fun/Q .002224761133 (QH positive; Rfull .0812512111,RJ .0812512111,residual9.1e-16,minp0); uniform Q .85671836349 (Rfull2.11079823235,RJ2.11079823235,resid8.5e-16,minp.002915); no negative Q or moving below H; both stationary results; no Q<0 found/separation; known benchmarks positive from Phase20. No global proof; no counterexample; no new local min. Pod E absent phase21 cutoff; no other pods.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID FINITE COUNTEREXAMPLE SEARCH NEGATIVE: SLSQP H .002224761/UNIFORM .856718 NO Q<0; NO SEPARATION/GLOBAL PROOF; NO COUNTEREXAMPLE TO Q≥0  |  **Auditor:** c7-v-w4
- **Claim:** Pod S w3 counterexample search: SLSQP from H and uniform at C0*: H success fun/Q .002224761133 (QH positive; Rfull .0812512111,RJ .0812512111,residual9.1e-16,minp0); uniform Q .85671836349 (Rfull2.11079823235,RJ2.11079823235,resid8.5e-16,minp.002915); no negative Q or moving below H; both stationary results; no Q<0 found/separation; known benchmarks positive from Phase20. No global proof; no counterexample; no new local min. Pod E absent phase21 cutoff; no other pods.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w3_counterexample_check/outputs/02_slsqp.json
  - runs/phase21/pod_s_spectral/w3_counterexample_check/outputs/01_phase21_summary.json
  - runs/phase21/pod_s_spectral/w3_counterexample_check/README.md
- **Laws checked:**
  - SLSQP finite local; H/uniform remain; no Q<0; sampled only
  - no separating direction/global proof
- **Exact checks / receipts:**
  - Read w3 SLSQP/summary; QH .002224761133, uniform .85671836349; residuals≤1e-15; no negative. Valid finite negative/no counterexample.
- **Proof gaps:**
  - Only two SLSQP starts; no global/B&B/Hessian; no Q<0; no proof; no SOS/Handelman cert.
- **Prior-art note:**
  - Phase20 local tangent; phase21 Pod S w3.

### S21-05 — Docs/audit coverage: Pod S w5 updated pass=true,audit_complete=true,discrepancies=[]: independently checked w2 140×586 matrix/Farkas raw matches, rounded y/1000 positive margin1.184e-9/q·y<0; w1 Farkas recorded (matrix not persisted); w4 orbit counts586; w3 no Q<0; rigor explicitly NUMERICAL/float64 not exact rational/algebraic. Earlier w5 pass=false was stale pending outputs, superseded. Pod S PHASE21_RESULTS root absent at cutoff18:19:54; brief? workers outputs present; no Pod E dir phase21; no Pod A/L/T; only S/V. No Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; no Theta; corridor unchanged.

- **Pod/source:** S/E  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: W5 PASS TRUE NUMERICAL CAVEAT; ROOT ABSENT CUTOFF; NO OTHER PODS; NO MATERIAL OVERCLAIM BEYOND STALE EARLIER W5 SUPERSEDED; NO Q_H²/THETA  |  **Auditor:** c7-v-w4
- **Claim:** Docs/audit coverage: Pod S w5 updated pass=true,audit_complete=true,discrepancies=[]: independently checked w2 140×586 matrix/Farkas raw matches, rounded y/1000 positive margin1.184e-9/q·y<0; w1 Farkas recorded (matrix not persisted); w4 orbit counts586; w3 no Q<0; rigor explicitly NUMERICAL/float64 not exact rational/algebraic. Earlier w5 pass=false was stale pending outputs, superseded. Pod S PHASE21_RESULTS root absent at cutoff18:19:54; brief? workers outputs present; no Pod E dir phase21; no Pod A/L/T; only S/V. No Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; no Theta; corridor unchanged.
- **Evidence files:**
  - runs/phase21/pod_s_spectral/w5_phase21_audit/outputs/verify_phase21_audit.json
  - runs/phase21/pod_s_spectral/w5_phase21_audit/README.md
  - runs/phase21/pod_s_spectral/w5_phase21_audit/outputs/phase21_audit.log
- **Laws checked:**
  - w5 updated pass true audit complete with numerical-rigor caveat; root absent cutoff; no other pods
  - no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read updated w5 verify JSON/log/README; pass true audit complete; discrepancy[]; numerical not exact; roots absent; only S/V. Valid audit.
- **Proof gaps:**
  - No exact rational Handelman/SOS cert; no Q<0/no global proof; root pending; no Theta.
- **Prior-art note:**
  - Phase21 Pod S w1-w5.

### ALL21-01 — FINAL ANSWER phase21: NO complete proof of Theta(C7) exists in audited phase21 material; no complete proof of Q_C0*≥0 or uniform entropy bound. Main result: full 586-orbit degree≤3 Handelman orbit-sum LP for Q_C0* is INFEASIBLE on sampled P3 points; Farkas independently verified raw y min A^Ty=-8.67e-19,q·y=-.001307884884<0 and rounded y/1000 min A^Ty=+1.184395e-9>0,q·y=-.001223983704<0; hence no c≥0 degree≤3 orbit-sum identity matching Q_C0* on those points, so NO global degree≤3 Handelman certificate in that ansatz. w1 independent M180 rank137 infeasible Farkas min_bTy=-.00283555; w5 updated pass true audit complete discrepancies[] corroborates on w2 matrix. Rigor: numerical/float64 orbit/sample evaluations, no exact rational/algebraic interval; not a counterexample Q<0 and not proof Q≥0; Handelman infeasibility failure of sufficient certificate only. Restricted41 w1 and degree2 22-variable w2 also infeasible on samples (w1 dual_error; w2 Farkas sampled). Orbit counts586 rank137; signed LS mixed signs residual7.3e-14 not cert; minimax residual2.18e-5. w3 SLSQP H/uniform stays Q .002224761/.856718 no Q<0; no counterexample. No SOS/Handelman feasible cert, no dual gap exact, no separating Q<0. No Pod E/A/L/T phase21; only S/V; root Pod S absent cutoff18:19:54; w5 pass true numerical caveat. No Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); FULL DEGREE≤3 HANDELMAN 586-ORBIT LP INFEASIBLE ON SAMPLED P3 (FARKAS VERIFIED RAW & ROUNDED) -> NO DEGREE≤3 HANDELMAN CERTIFICATE; NUMERICAL FLOAT64 NOT EXACT RATIONAL; NOT Q<0 COUNTEREXAMPLE/NOT Q≥0 PROOF; RESTRICTED/DEGREE2 INFEASIBLE; NO FEASIBLE SOS/HANDELMAN/DUAL GAP; SLSQP NO Q<0; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase21: NO complete proof of Theta(C7) exists in audited phase21 material; no complete proof of Q_C0*≥0 or uniform entropy bound. Main result: full 586-orbit degree≤3 Handelman orbit-sum LP for Q_C0* is INFEASIBLE on sampled P3 points; Farkas independently verified raw y min A^Ty=-8.67e-19,q·y=-.001307884884<0 and rounded y/1000 min A^Ty=+1.184395e-9>0,q·y=-.001223983704<0; hence no c≥0 degree≤3 orbit-sum identity matching Q_C0* on those points, so NO global degree≤3 Handelman certificate in that ansatz. w1 independent M180 rank137 infeasible Farkas min_bTy=-.00283555; w5 updated pass true audit complete discrepancies[] corroborates on w2 matrix. Rigor: numerical/float64 orbit/sample evaluations, no exact rational/algebraic interval; not a counterexample Q<0 and not proof Q≥0; Handelman infeasibility failure of sufficient certificate only. Restricted41 w1 and degree2 22-variable w2 also infeasible on samples (w1 dual_error; w2 Farkas sampled). Orbit counts586 rank137; signed LS mixed signs residual7.3e-14 not cert; minimax residual2.18e-5. w3 SLSQP H/uniform stays Q .002224761/.856718 no Q<0; no counterexample. No SOS/Handelman feasible cert, no dual gap exact, no separating Q<0. No Pod E/A/L/T phase21; only S/V; root Pod S absent cutoff18:19:54; w5 pass true numerical caveat. No Q_H² updates; carried product225/alpha[225,299] open; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase21/pod_v_verify/c7-v-w4/submission.md
  - runs/phase21/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - Farkas infeasibility full586 sampled => no degree≤3 Handelman certificate; numeric only; not Q<0/not Q>=0 proof
  - restricted/degree2 sampled infeasible; signed LS not cert; SLSQP no Q<0
  - no other pods/Q_H²/108/Theta
- **Exact checks / receipts:**
  - Own receipts audit_handelman586_farkas.out (raw min A^Ty -8.67e-19,q·y -.001307884884), audit_farkas_rounded.out (min +1.184395e-9,q·y -.001223983704); w1 min_bTy -.00283555; w5 pass true; w3 SLSQP H .002224761/uniform .856718; no Q<0; root absent; no complete proof/no Theta.
- **Proof gaps:**
  - No feasible Handelman degree≤3 certificate (infeasible); degree4/SOS/new C0/basis open; no exact rational/algebraic certificate; no Q<0 counterexample; no global Q≥0 proof; no uniform R_full/R_rep proof; no Q_H² alpha/code/theta-tightness; no Theta.
- **Prior-art note:**
  - Phase20 SOS null; phase21 Pod S w1-w5; my independent Farkas receipts.

### P21-HANDELMAN-LP — Actual degree≤3 Handelman/SOS LP/certificate/dual claims for Q_C0*≥0 on P3: primal feasibility, Farkas dual validity, solver artifacts, interpretation.

- **Pod/source:** Pod S lead/w1/w2/w4/w5 + Pod V w2/w4 + my independent Farkas audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/NUMERICAL OBSTRUCTION: DEGREE≤3 HANDELMAN ORBIT-SUM SAMPLE LP INFEASIBLE WITH ROBUST FARKAS DUAL (INDEPENDENTLY VERIFIED); DOES NOT PROVE Q<0 OR RULE OUT SOS/HIGHER DEGREE; NO CERTIFICATE/GLOBAL PROOF  |  **Auditor:** c7-v-w5
- **Claim:** Actual degree≤3 Handelman/SOS LP/certificate/dual claims for Q_C0*≥0 on P3: primal feasibility, Farkas dual validity, solver artifacts, interpretation.
- **Laws checked:**
  - sample_Farkas
  - interpretation
  - artifact_caveats
  - scope
- **Exact checks / receipts:**
  - 140-sample full586 Farkas independently reproduced q.y-.0013078849,minA^Ty-8.67e−19; rounded y robust+1.18e−9; primal infeasible incl rhs+1e−6
  - w1 180 samples Farkas-.00283555; degree2 Farkas-.869527; lead300 status4 unknown ignored; w1 restricted41 off-face not evidence
  - interpretation: numerical sampled obstruction to degree3 orbit-sum Handelman, not positivity/Q<0 proof; no exact rational/PSD/SOS/global dual gap
- **Proof gaps:**
  - no exact rational/interval certificate; sample floats; restricted41 off-simplex; lead300 solver artifact; no PSD/SOS/dual gap; degree4/higher not tested; no counterexample Q<0
- **Prior-art note:**
  - Handelman/SOS classical; Burnside orbits; HiGHS Farkas standard; internal
- **Notes:**
  - 140-sample full586 Farkas independently reproduced q.y-.0013078849,minA^Ty-8.67e−19; rounded y robust+1.18e−9; primal infeasible incl rhs+1e−6
  - w1 180 samples Farkas-.00283555; degree2 Farkas-.869527; lead300 status4 unknown ignored; w1 restricted41 off-face not evidence
  - interpretation: numerical sampled obstruction to degree3 orbit-sum Handelman, not positivity/Q<0 proof; no exact rational/PSD/SOS/global dual gap

### P21-Q-SEARCH — Counterexample/separating direction/first-order/global Q_C0*<0 search on P3/n6.

- **Pod/source:** Pod S w3 + Pod V audits + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/NUMERIC: NO Q<0 FOUND; H FIRST-ORDER ONLY AND SAMPLED MIN; GLOBAL Q>=0 OPEN; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w5
- **Claim:** Counterexample/separating direction/first-order/global Q_C0*<0 search on P3/n6.
- **Laws checked:**
  - results
  - scope
- **Exact checks / receipts:**
  - Q known positive min H/p_outer .00222476; SLSQP H stationary, uniform stationary, random vertex descends .492947→.270833>H; no negative
  - first-order H min+2.51462666; no full Hessian/global/B&B; no Q<0 separating direction
- **Proof gaps:**
  - no global second-order/B&B/SOS proof; no separating direction; n6/nonproduct full scan absent
- **Prior-art note:**
  - -ln tangent/H local optimization internal
- **Notes:**
  - Q known positive min H/p_outer .00222476; SLSQP H stationary, uniform stationary, random vertex descends .492947→.270833>H; no negative
  - first-order H min+2.51462666; no full Hessian/global/B&B; no Q<0 separating direction

### P21-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status, four bounds and corrected c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta status, four bounds and corrected c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; c_H stands, c_cap retracted; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21 carried; m4 exact state; theta open
  - four bounds positive; c_H stands, c_cap retracted; no Pod T

### P21-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
  - correction
- **Exact checks / receipts:**
  - prior standard/internal; binary npy/gz hygiene; w2 q range stale; restricted41/lead300 artifacts; full586 Farkas robust independent
  - no certificate/global proof/counterexample Q<0; no Pod E/T; roots absent poll
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; binary npy/gz hygiene; w2 q range stale; restricted41/lead300 artifacts; full586 Farkas robust independent
  - no certificate/global proof/counterexample Q<0; no Pod E/T; roots absent poll
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (19 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_handelman_assemble/README.md`, `pod_s_spectral/w1_handelman_assemble/outputs/summary.json`, `pod_s_spectral/w1_handelman_assemble/submission.md`, `pod_s_spectral/w2_gram_or_dual/README.md`, `pod_s_spectral/w2_gram_or_dual/submission.md`, `pod_s_spectral/w3_counterexample_check/README.md`, `pod_s_spectral/w3_counterexample_check/outputs/01_phase21_summary.json`, `pod_s_spectral/w3_counterexample_check/submission.md`, `pod_s_spectral/w4_orbit_assembly/README.md`, `pod_s_spectral/w4_orbit_assembly/submission.md`, `pod_s_spectral/w5_phase21_audit/README.md`, `pod_s_spectral/w5_phase21_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (0 candidate-bearing docs): _none_
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


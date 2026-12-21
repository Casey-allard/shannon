# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T23:53:17+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **31**. Canonical verdict classes: `CONDITIONAL`=1, `OPEN`=2, `OVERCLAIM`=1, `PRIOR_ART`=2, `PROVED_FRAGMENT`=2, `REFUTED`=9, `VALID_FRAGMENT`=14.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P26-CAL-01 — Phase-26 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase26 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase26/pod_v_verify/lead/outputs/pod_v_harness_p26.json
  - runs/phase26/pod_v_verify/lead/outputs/check_pod_l_constants_p26.json
  - runs/phase26/pod_v_verify/lead/outputs/check_msquad47_p26.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P26-STATE — Phase-26 starting state: NO complete proof; slice-face REFUTED at H/p2/nonproducts (H slices zero-gap line-uniform crystals R_J=R2=Rφ=0 energy1/7 vs θ^-2; p2 all7 nonface slice R_J max.399924 two zero-gap mass.122); no X-slice identity (suffix row-weighted not X-slice); naive slicing induction FALSE nonproducts gaps H−.30002470,p2−.07300636,S62−.10405138,S65−.10381254,p*−.03270733,Hdef−.30820764,S20−.05254044; candidate superadditivity R_J(p)≥ΣwR_J(p_a) held10 tested only unproved alone cannot lower-bound slice sum; H B1 mixing negative, B2 positive; H^m slice R_J(m−1)*.08125121 length3m−1 deficit vs target cH(3m−1)=2cH.054167; no amortized potential/all-n proof/counterexample; P2 higher-degree NO cert: level1 corrected SOS CLARABEL/SCS numeric infeasible145.6s/25.3s no Gram/PSD/dual/Farkas; w2 module2 SCS killed120s no result/Gram/eig,Farkas null,cert false; w1 d5 LP no output; orbits d5 7639 raw2,869,685,d6 est67224 raw25,827,165,cum cols8532/75756 ranks unknown; Hessian negative sampled concavity evidence only; no Q<0 counterexample; no theta-tightness/Theta(C7) bound; corridor unchanged

- **Pod/source:** carried Phase-25 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-26 TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-25 state carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. Phase25 all-n slicing: first-coordinate slices face only products/uniform FIRST p1²→p1 5/5,p1³→p1² 5/5,p1⊗p2 first→p2 5/5 (last7/7 NONface),uniform n2/n3 7/7. H n3 all7 first+7 last slices uniform affine lines7 points F7² mass1/7 nonface crystals q diagonal C_i=1,E[a]=0,slice R_J=R2=Rφ=0,energy1/7=.142857 vs θ^-2=.090851972 residual.05200517; H entire gap R_J=R2=.08125121,Rφ.15249066 mixing/first-level. p2 all7 slices nonface supports2–4 energies.448–.680 vsθ^-1.301417; slice R_J[.185725,0,.041478,.041478,0,.185725,.399924],two zero-gap mass.122. S62/S65/p* u1 0/7 face; Hdef/S20 s.6 nonface. H×H first slices line-uniform⊗H n5 nonface support343 mass1/7 energy.003912 vsθ^-5.002488 residual.0014,slice R_J=R2=.08125121,Rφ.15249066; H^m slice R_J(m−1)*.08125121,length3m−1,deficit vs target cH(3m−1)=2cH.054167 (not cH(3m−2)). w2 p2 slice quantitative table wrong (weighted.110084,max.349567,nonzero targets) vs w3/w4/w5 authoritative weighted.120482,max.399924,target0; root stale POD_REPORT/BLOCKER range0–.34957 must fix .399924. Chain rule exact residual≤6.66e−16 but suffix conditional given X=x,Y1=y ∝p_{y,z}W(x_suf,z) Y-row-weighted NOT X-slice; weighted X-slice R_J below parent p2.120482/.234697 Δ.114215,S62.134870/.210745,S65.146831/.232442,p*.167577/.252734,H0/.081251,uniform n3 1.407199/2.110798. Naive induction R_J(p)≥first+ΣwR_J(p_a) FALSE nonproducts: gaps H−.30002470,p2−.07300636,S62−.10405138,S65−.10381254,p*−.03270733,Hdef−.30820764,S20−.05254044; products/uniform~1e−15; target residual nonzero; H slice energy excess.052 far below.300 deficit. Candidate superadditivity R_J(p)≥ΣwR_J(p_a) held10 tested positive surplus H.081251,p2 authoritative.114215,uniform.703599,p1 products.205,H×H.081251,S62 u1.067947,S65.080540,p*.068997; NOT proved alone no lower bound on weighted slice sum. H B1 mixing negative full−.037884 slices0;B2 mixing+.047051 ⇒ use nonlinear B2/R_J. No amortized mixing/Y-prefix/energy-KKT theorem/all-n proof/counterexample; conditional only. P2 higher degree: NO certificate; corrected level1 SOS CLARABEL status infeasible value inf145.6s; SCS status infeasible value inf25.3s; no Gram/PSD min-eigenvalues/identity residual/dual/Farkas. w2 module-level2 vars17426=16250 Gram+1176 c_ij,50 blocks25×25,2925 constraints,Aaug2925×17426 nnz764070; 01_module_level2.json exists18:44:35 solver_attempt SCS eps1e−7 max_iters100000 external_timeout150 observed120 result no return killed at wrap no status/objective/Gram/eigs/residual; Farkas null,certificate false,gram_saved false. w1 d5 orbit meta7639 raw2,869,685=C(53,5),sizes_sum equal,npz9.76MB,cum cols8532; d5 LP running timeout150 no output/A,b/rank/Farkas. degree estimates d0..6 orbits[1,1,10,73,808,7639,67224],raw[1,49,1225,20825,270725,2869685,25827165],cum cols[1,2,12,85,893,8532,75756]; known ranks d3=12,d4=81; d5/d6 ranks unknown; no finite-degree guarantee. Field minpoly u³−2u²−u+1 discr49,θ=7/(1+2u1); logs need interval enclosures design only; no rational reconstruction/exact LDL/interval proof. w3 alt check corrected arrays agree Lcoeff maxdiff2.06e−11,A diff0; poly max error1.793e−13; tangent Hessian negative definite known+100 random vertices only concavity evidence only, not exhaustive vertices/Hessian PSD certificate; no Q<0 counterexample/exact global proof; no lift nonproduct P3/P6. Phase24 corrected SOS target bug arrays/status; B1 positive wider P2 new min.1703205175864 no B1≤0/counterexample; p2 min sampled B2/RJ.226114669/.234696531 not B1. Phase23 exact p2; Q vertex.159996678<p2.161684456 positive; Phase22 B2 valid≤RJ min H+.0470507426; K2 variance only R2 NOT RJ; wider RJ449 no negative; Rfull/R2/Rφ valid; cH stands corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase25 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182048518635 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly(u1,.6] open; stationary theorem. Phase-26 focus: audit Phase26 superadditivity/equality claims; refresh ledger; report any complete proof.
- **Evidence files:**
  - runs/phase25/pod_v_verify/PHASE25_VERIFICATION.md
  - PHASE25_SYNTHESIS.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase25 open obligations carried; Phase26 superadditivity/equality claims untested

### P26-RESULT-SUPERADD — Phase 26 universal X-slice superadditivity R_J(p)>=Σw_aR_J(p_a) REFUTED for arbitrary p under correct joint q (E w3 reliable sparse n2: parent .2305515243, weighted slices .3107921780, Δ−.0802406537; arbitrary n2 R_J/R2 can be NEGATIVE: w3 worst_negative R_J−.00153229795,R2−.00134099458,weighted1.7896e−6,Δ−.0015340876; w2 361/4000 negative min Δ−.1209108,R_J min−.0074102722; w4 n4 negative). Face/P_n tested remain positive/surplus (no face/global counterexample); off-face R_J≤H−L can be negative without refuting valid bounds. Pod S lead/w1 reported negative-D witnesses do NOT reproduce under correct joint-q per w1 re-eval (lead p gives R_J.26428124,weighted.23011440,Δ+.03416684; shared surplus_lib suspect weight mix) — do not cite their negative magnitudes; no all-n proof/linear gap; no Theta(C7) bound

- **Pod/source:** E/V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED UNIVERSAL ARBITRARY-P X-SLICE SUPERADDITIVITY (RELIABLE E W3: PARENT R_J.2305515243 VS WEIGHTED SLICE.3107921780 Δ−.0802406537; ARBITRARY N2 R_J NEGATIVE −.00153229795,R2−.00134099458; W4 N4 NEGATIVE) + POD S LEAD/W1 WITNESSES SUSPECT NONREPRODUCING (W1 RE-EVAL Δ+.03416684/+.05511155; SURPLUS_LIB WEIGHT MIX) ; FACE/P_N TESTS POSITIVE/SURPLUS NO COUNTEREXAMPLE; NO ALL-N PROOF/LINEAR GAP; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-26 superadditivity audit (w1 final,w3,w4,w5; Pod E root; Pod S root): convention joint q(x,y)=p_x p_y W_xy/m normalized over (x,y); X-marginal q_x=p_x(Wp)_x/m=p_x r_x, conditional Y|X=K_x/r_x. w1 initially claimed E w3 evaluator buggy (wrong; retracted): E w3 evaluate2 is CORRECT; own independent joint-q evaluator matches E w3 and face p2 known EC[.73972228778,.85066665261],target.22851885826,R_J.234696531457,R2.311468746068. UNIVERSAL X-slice superadditivity R_J(p)≥Σ_a w_aR_J(p_a) FALSE for arbitrary probability p. Reliable E w3 counterexamples (own w1 exact matches): worst_sparse n2 support6 indices[15,30,35,36,40,41] weights[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]: parent R_J=.230551524257,R2=.320810696189,weighted slices .310792177994,Δ=−.080240653737; EC[.89448229,.71391164],target.21795472,m.37076091; first-slice masses [0,0,.00300552,0,.38620639,.61078808,0], slices R_J a2=0,a4=0,a5 .50883799. worst_negative_RJ n2: parent R_J=−.001532297949,R2=−.001340994582,weighted slices1.789645e−6,Δ=−.001534087594; EC[.97662785,.99999964],target.02518227,m.81209349; n1 slices ~0 to.0001506 (no genuine negative n1 slice); so arbitrary nonface n2 R_J/R2 negativity is REAL (consistent R_J≤R2≤H−L where H−L can still positive off face); it does NOT refute positivity at global minimizers/P_n. worst random n2: R_J.034102872781,R2.048371043637,weighted.085318774291,Δ−.051215901510. W2 PHASE26 ARBITRARY-p EVALUATOR INVALID: omits root row mass r_x=(Wp)_x/m, weights X by p_x instead of p_x r_x; w2 reported 361/4000 Δ<0,minΔ−.1209107858175 support6(R_J.2084798941,weighted.3293906799),n3 45/740 min−.0954187925,min R_J−.0074102721773 support6 EC[.9432742311,1.0],83/4000 R_J<0 are INVALID—do not cite. w2 correct-weight receipt361 saved best_RJ gives EC[.930656388,1],R_J=+.006056644 positive,H−L+.078125686; saved best_Delta correct R_J=.408528934 not.208479894,H−L.502480268; w2 equality count538 unreliable. Valid refutation/negative evidence: w1 n2 minΔ−.1185452358,n3−.0468426138,n2 945/4686 Δ<0; w3 sparse/random; w4 n4 negative. w3 random54/400 negative min−.0512159,sparse45/300 min−.08024065; w3 random min R_J−.00258948,18/400 negative,saved−.00153230/R2−.001341. w1 random arbitrary n2 945/4686 Δ<0 min−.1185452358;n3 360/1250 negative min−.0468426138;w1 12 negative n2 min−.0015726748,n3 20 negative min−.0087310656. w4 n4 seed20261230 rand298 support16 R_J.0250664981,weighted.0352003974,Δ−.0101338993; rand297 support14 R_J.0058604962,Δ−.0083028058; rand303 support21 R_J−.0071725270,weighted≈0,Δ−.0071725270; rand305 support25 R_J−.0004805160,Δ−.0048144361; n1 random min~−2e−15 no real negative. POD S WITNESS DISPUTE: w1 final re-eval under correct joint-q of saved Pod S lead_violation_example.json p gives R_J=.264281240825,weighted slices .230114398882,Δ=+.034166841943 (Pod S reported .1917530157/.2404295734/−.0486765577); Pod S w1 best_p n2 gives R_J=.409866426992,weighted.354754872329,Δ=+.055111554663 (reported min_D−.0909493224). w1 diagnoses Pod S surplus_lib.py mixing p_x/r_x with unnormalized row mass without/m. Pod S w5 reproduced the suspect values (shared library) and Pod V w3/w4 finals accepted them; V adjudicates Pod S lead/w1 negative-D magnitudes/counts SUSPECT/UNVERIFIED, do not cite as reliable counterexamples. E w3 examples are sufficient reliable violations; universal false conclusion stands independent of Pod S witnesses. Pod S qualitative equality/exclusion findings still usable. FACE/P_n tests: face/global candidates still positive and satisfy superadditivity with positive surplus: H .081251211 (=R_J); p1² .205/.41; p1³ .205/.615; uniform2 .703599/1.407199; p1⊗p2 .204999903/.439696; H×H .08125121/.16250242; S62 u1 min .05198555; S65orig .06106059; p*.06817007; p2 .11421466 (correct weighted slice .120482,target0; w2 .110084 wrong not used); p2² .11421466; S20 .07237349; S20² .07237349; Hdef .08125121. NO face/P_n/global counterexample. Iteration cannot imply R_J≥0 arbitrary p or linear c n; leaf recursion at best nonnegativity. No all-n linear-gap proof; no face-only inequality proof; no counterexample to positive face R_J/B2/R2/Rφ; arbitrary p not global minimizer; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_v_verify/c7-v-w1/submission.json
  - runs/phase26/pod_v_verify/c7-v-w4/submission.json
- **Exact checks / receipts:**
  - joint q normalized; E w3 evaluate2 correct; sparse n2 parent.230551524257,R2.320810696189,weighted.310792177994,Δ−.080240653737 EC[.89448229,.71391164]; worst_negative RJ−.001532297949,R2−.001340994582,weighted1.7896e−6,Δ−.001534087594; w2 361/4000 Δ<0,min−.1209108,RJmin−.0074102722; w1 945/4686 n2 negative,min−.1185452358; Pod S lead p own re-eval R_J.26428124/weighted.23011440/Δ+.03416684 not negative; face surpluses positive H.081251,p2.114215,uniform.703599; no face counterexample
- **Proof gaps:**
  - Universal inequality false arbitrary p; face/P_n superadditivity unproved; n1 R_J≥0 empirical only/unproved; iteration yields at most nonnegativity not linear c n without quantitative per-level amortized surplus; no all-n proof/linear gap; no face/global counterexample; Pod S lead/w1 negative witnesses unverified/suspect; conditional only; no Theta(C7) bound

### P26-RESULT-EQUALITY — Phase 26 equality/iteration: equality partial — single-slice δ_a⊗q gives Δ=0,R_J=R_J(q); independent-support crystals W_SS diagonal give R_J=R2=target=0,Δ=0; product crystal⊗rest equality; no equality crystal in P_n (rigorous support residual lower bounds n2 .0091480277,n3 .0029187369; sampled max crystals .060054/.012872; no D→0 at residual0); no P_n equality found; classification unproved; leaf iteration only nonnegativity not linear gap; face per-level surplus irregular/arbitrary n4 negative; no face-only/all-n proof; no counterexample; no Theta(C7) bound

- **Pod/source:** S/V audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL EQUALITY (Δ_A⊗Q SINGLE-SLICE Δ0 R_J=R_J(Q); INDEPENDENT CRYSTALS R_J=R2=TARGET0,Δ0; PRODUCT CRYSTAL⊗REST EQUALITY; NO EQUALITY CRYSTAL IN P_N RIGOROUS RESIDUAL LOWER BOUNDS .009148/.0029187) + ITERATION OBSTRUCTION (LEAF RECURSION ONLY NONNEGATIVITY NOT LINEAR GAP; IRREGULAR FACE PER-LEVEL SURPLUS/ARBITRARY N4 NEGATIVE; NO FACE-ONLY/ALL-N PROOF; NO COUNTEREXAMPLE) ; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-26 equality/iteration audit (w3,w4,w5; Pod S w2/w3/w4 equality/exclusion; Pod S negative-D witness magnitudes disputed per P26-RESULT-SUPERADD but qualitative equality/exclusion usable): EQUALITY PARTIAL. (i) single-slice p=δ_a⊗q: only one nonzero first-coordinate slice w_a=1,p_a=q ⇒ R_J(p)=R_J(q)=weighted slice, Δ=0 exactly (tensor additivity); examples δ_a⊗p1 n2 R_J.2049999034,δ_a⊗p2 n3 .2346965315; point masses both0; these have R_J>0 and large face residual (n2 ≥.2106,n3 ≥.0705), not P_n. (ii) independent-support crystals: support S independent in C7^{⊠n}, W_xy=0 for distinct x,y∈S, rows K_x=δ_x deterministic,C_i=1,E[a]=0,target0 ⇒ R_J=R2=Rφ=0,Δ=0 for arbitrary positive weights; slices independent support R_J=0; tested n1 size3,n2 size9,n3 size27. (iii) product crystal⊗rest equality (rows deterministic in first coordinate, slices all r) R_J(p)=R_J(r): w=[.2,.3,.5] on independent {0,2,4}, w⊗uniform7 R_J.70359941,D~0; w⊗uniform49 R_J1.40719882,D~0. NOT all first-marginal-independent distributions equality; different slices can violate (w2 example). Classification of all equality cases UNPROVED; n1 equality at point masses/independent crystals conjectured, R_J≥0 on n1 only empirical min~−2e−15; not proof. P_n EXCLUSION: independent-support crystal not in P_n because W_SS=I would force p_x=θ^-n at support and |supp|=θ^n, impossible θ²=11.0069>α2=10 and θ³=36.5173>α3=33. Quantitative support residual lower bounds r∞≥1/α_n−θ^-n: n2 .0091480277,n3 .0029187369; support/ℓ1 residual ≥1−α_nθ^-n: n2 .0914802772,n3 .0963183171. Sampled max crystals n2 m10 residual total∞.0600541194,ℓ1.7023148274; n3 m33 total∞.0128723626,ℓ1 1.3317096064. Nonzero-R_J equality examples far from P_n. Tradeoff D vs residual: w3 H→crystal D initially rises to.278618 at t.2 then falls to0 at residual .01287236; n3 p2 tradeoff baseline wrong flagged; no D→0 at residual0 found; no equality crystal in P_n. All known P_n points have strictly positive surplus: H .081251211 (=R_J), p1² .204999903, p1³ .204999903, uniform2 .703599411, uniform3 .703599411, p2 .11421466, p1⊗p2 .204999903, H×H .081251211, S62 .05198555, S65orig .06106059, p* .06817007, S20 .07237349, p2² .11421466; empirical only no face-only inequality proof. ITERATION: even if universal inequality held and n1 R_J≥0, leaf recursion gives only R_J(p)≥Σ_leaf mass R_J(leaf)≥0, NOT c n; need quantitative per-level mixing surplus/amortized drift. Face iteration p1^m/uniform per-level surplus constant (.2049999/.703599) linear; H surplus only top-level .08125121 (slices leaf0); H×H per H block .081251; p2 levels{.114215,.120482,.114215}, S20²{.072373,.092199,.072373} irregular positive; arbitrary n4 random negative surplus (rand298 −.0101339); true conditional suffix laws row-weighted Y-slices not X-slices (Phase25). No all-n linear-gap proof/face-only proof; no face/global counterexample to positive bounds; no Theta(C7) bound; corridor unchanged; NO complete proof.
- **Evidence files:**
  - runs/phase26/pod_s_spectral/PHASE26_RESULTS.md
  - runs/phase26/pod_v_verify/c7-v-w3/submission.json
  - runs/phase26/pod_v_verify/c7-v-w4/submission.json
  - runs/phase26/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - single-slice δ_a⊗p1 R_J.2049999034,D0;δ_a⊗p2 .2346965315,D~0;crystals n1 size3,n2 size9,n3 size27 R_J=R2=target0,D0;w⊗uniform7 .70359941,D~0,w⊗uniform49 1.40719882,D~0; crystals excluded P_n θ²11.0069>α2 10,θ³36.5173>α3 33;residual LB n2.0091480277,n3.0029187369;sampled max crystal residual.060054/.012872;no D→0 at residual0; P_n surpluses H.081251,p2.114215,uniform.703599,S62.05198555 positive;arbitrary n4 rand298 Δ−.0101339; no proof
- **Proof gaps:**
  - Equality classification not exhaustive/proved; n1 R_J≥0 only empirical/unproved; no proof no P_n equality beyond residual exclusion of pure crystals/single-slice; face-only superadditivity unproved; iteration only nonnegativity not linear c n without quantitative per-level amortized mixing surplus; no face/all-n proof or counterexample; no Theta(C7) bound

### P26-W1-REPRO — w1 phase26 final: joint-q convention validated E w3 correct (earlier bug claim retracted); universal superadditivity false reliable E points; Pod S lead/w1 negative witnesses do NOT reproduce under correct joint-q (suspect weight mix); face still positive; no proof; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT (JOINT-Q CONVENTION/E W3 CORRECT; UNIVERSAL X-SLICE SUPERADDITIVITY FALSE RELIABLE E W3 EXAMPLES; ARBITRARY N2 R_J/R2 NEGATIVE REAL OFF-FACE; POD S LEAD/W1 NEGATIVE WITNESSES SUSPECT NONREPRODUCING UNDER CORRECT JOINT-Q; FACE/P_N STILL POSITIVE/SURPLUS; EQUALITY PARTIAL/CRYSTALS EXCLUDED P_N; ITERATION ONLY NONNEGATIVITY NO LINEAR GAP; NO PROOF) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase26 final: 134 files; ALL_PHASE26_SELFTESTS_PASSED, PHASE26_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 36afb7fcda03bdffc92120ff2a9e84651f1cc12635f91f801ded9ef071eada4e (130 files; mismatches[]). Answer NO complete proof; corridor unchanged; alpha(C7^4)=108 never upper authority108–112 Lean114. Convention joint q=p_xp_yW_xy/m normalized over (x,y); X-marginal q_x=p_x(Wp)_x/m=p_x r_x; Y|X=K_x/r_x. E w3 evaluate2 is CORRECT; earlier interim bug claim was WRONG and retracted. Own independent joint-q evaluator matches E w3 and face p2 known EC[.73972228778,.85066665261],target.22851885826,R_J.234696531457,R2.311468746068. Own correct joint-q values on E w3 saved points: worst random n2 parent R_J+.034102872781,R2+.048371043637,weighted slices.085318774291,Δ−.051215901510,EC[.97722902,.94070519],target.05005684,m.39038555; worst_sparse n2 R_J+.230551524257,R2+.320810696189,weighted.310792177994,Δ−.080240653737,EC[.89448229,.71391164],target.21795472,m.37076091; worst_negative_RJ n2 R_J−.001532297949,R2−.001340994582,weighted1.789645e−6,Δ−.001534087594,EC[.97662785,.99999964],target.02518227,m.81209349; its n1 slices ~0 to.0001506 (one −8e−43 numeric zero), no genuine negative n1 slice; E w3 n1 random min~−2.2e−15. Arbitrary nonface n2 R_J/R2 negativity REAL arises from superadditivity failure; R_J/R2≤H−L remain valid (H−L can still positive); no face/P_n positivity counterexample. Iteration cannot imply R_J≥0 all p or linear gap. Pod S lead/w1 reported violations DO NOT reproduce under correct joint-q—suspect evaluator bug; do not use their negative magnitudes. Own joint-q saved lead_violation_example.json p gives R_J.264281240825,weighted.230114398882,Δ+.034166841943 (Pod S reported .1917530157/.2404295734/−.0486765577); Pod S w1 best_p n2 gives R_J.409866426992,weighted.354754872329,Δ+.055111554663 (reported min_D−.0909493224). Pod S surplus_lib.py weights mix p_x/r_x with unnormalized row mass without/m. Pod S negative-D examples/counts (w1 n2 52/959 min−.09095,n3 38/494 min−.06873; lead−.04868) unverified/suspect; E w3 examples sufficient reliable; Pod S w2/w3 qualitative equality/exclusion still usable. Iteration/equality: E w4 face min surplus+.05198555 S62; random n4 dense surplus−.0101339 negative6; no all-n linear c n gap/potential. Pod S w2 crystals R_J=R2=target0⇒D0 trivial equality; product crystal⊗rest equality; single-slice equality R_J>0,D0 large face residual; no equality crystal P_n rigorous support residual LB.009148(n2)/.0029187(n3),sampled residual.060 n2/.0129 n3; tradeoff no D→0 residual0; no global equality characterization proof. No counterexample to positive face R_J/B2/R2/Rφ; no all-n proof/linear gap/no P_n equality D0. Carried Phase25 P2 higher degree no cert; Phase24 B1 positive; Phase23 exact p2; Phase21 Handelman numeric only; K2 only R2; cH stands corrected mixture Rfull.403201620267 per-n.067200270>cH; support bound refuted; alpha(Q_H²)=21; α(C7^4)=108 never upper; m4 product225 best/no≥226/α∈[225,299] open; no new Theta bound. Receipts superadditivity_phase26_audit.json,superadditivity_counterexample_audit.json,superadditivity_leads_audit.json,phase26_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase26/pod_v_verify/c7-v-w1/submission.json
  - runs/phase26/pod_v_verify/c7-v-w1/README.md
  - runs/phase26/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash36afb7fc...130 files; E w3 sparse parent.230551524257 weighted.310792177994 Δ−.080240653737; worst_negative RJ−.001532297949,R2−.001340994582,Δ−.001534087594; w1 own lead p R_J.264281240825/weighted.230114398882/Δ+.034166841943; best_p R_J.409866426992/weighted.354754872329/Δ+.055111554663; face p2 known; n4 dense surplus−.0101339; no proof

### P26-CORR-REGISTER — Phase-26 corrections register

- **Pod/source:** V (phase26 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (JOINT-Q CONVENTION/E W3 CORRECT; UNIVERSAL ARBITRARY-P R_J X-SLICE SUPERADDITIVITY REFUTED RELIABLE EXAMPLES; ARBITRARY N2 R_J/R2 NEGATIVE REAL OFF-FACE BUT FACE/P_N POSITIVE/SURPLUS; POD S LEAD/W1 NEGATIVE-D WITNESSES SUSPECT NONREPRODUCING, DO NOT CITE MAGNITUDES; EQUALITY PARTIAL, CRYSTALS EXCLUDED P_N; LEAF ITERATION ONLY NONNEGATIVITY NOT LINEAR; NO ALL-N/FACE PROOF OR COUNTEREXAMPLE; NO PROOF); NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-26 corrections: (a) convention joint q=p_xp_yW_xy/m normalized over (x,y); X-marginal q_x=p_x(Wp)_x/m, conditional Y|X=K_x/r_x. w1 interim claimed E w3 arbitrary-p evaluator omitted rowmass; WRONG and retracted: E w3 evaluate2 correct; w1 corrected joint-q evaluator matches E w3 and known face p2 exactly. Universal R_J(p)≥Σw_aR_J(p_a) FALSE for arbitrary p: E w3 reliable sparse n2 parent R_J.230551524257,R2.320810696189,weighted slice.310792177994,Δ−.080240653737; worst_negative n2 R_J−.001532297949,R2−.001340994582,weighted1.789645e−6,Δ−.001534087594, n1 slices ~0 to.0001506 no genuine negative n1 slice; worst random n2 R_J.034102872781,weighted.085318774291,Δ−.051215901510. W2 PHASE26 ARBITRARY-p EVALUATOR INVALID: omits root row mass r_x=(Wp)_x/m, weights X by p_x instead of p_x r_x; w2 reported 361/4000 Δ<0,minΔ−.1209107858175 support6(R_J.2084798941,weighted.3293906799),n3 45/740 min−.0954187925,min R_J−.0074102721773 support6 EC[.9432742311,1.0],83/4000 R_J<0 are INVALID—do not cite. w2 correct-weight receipt361 saved best_RJ gives EC[.930656388,1],R_J=+.006056644 positive,H−L+.078125686; saved best_Delta correct R_J=.408528934 not.208479894,H−L.502480268; w2 equality count538 unreliable. Valid refutation/negative evidence: w1 n2 minΔ−.1185452358,n3−.0468426138,n2 945/4686 Δ<0; w3 sparse/random; w4 n4 negative. w1 random n2 945/4686 Δ<0 min−.1185452358,n3 360/1250 negative min−.0468426138;12 negative n2 min−.0015726748,20 negative n3 min−.0087310656. w4 n4 seed20261230 rand298 Δ−.0101338993,rand303 R_J−.0071725270,rand305 R_J−.0004805160,rand297Δ−.0083028058; n1 no real negative. Arbitrary nonface negative R_J/R2 REAL (valid via w1/w3/w4); saved w3/w1 negative examples have H−L POSITIVE (+.037831721 w3 / +.033945472 w1) per w2 receipt361; w3 'because H−L<0' explanation false; root 'H−L can be negative off-face' unverified—soften/remove; negative off-face does NOT refute face/global positivity or valid R_J≤H−L. (b) POD S LEAD/W1 NEGATIVE-D WITNESS DISPUTE: Pod S root reports lead n2 R_J.1917530157,weighted.2404295734,D−.0486765577; w1 n2 52/959 minD−.0909493224,n3 38/494 minD−.0687333826; w4 arbitrary R_J−.0002761576; Pod S w5 reproduced; Pod V w3/w4 finals accepted. w1 final re-eval under correct joint-q: saved lead_violation_example.json p gives R_J.264281240825,weighted.230114398882,Δ+.034166841943; Pod S w1 best_p n2 gives R_J.409866426992,weighted.354754872329,Δ+.055111554663. Diagnoses Pod S surplus_lib.py mixing p_x/r_x with unnormalized row mass without/m. V ADJUDICATES Pod S lead/w1 negative-D magnitudes/counts SUSPECT/UNVERIFIED—do not cite as reliable counterexamples; Pod S w5 reproduction shares suspect library. E w3 examples reliable/sufficient; universal false conclusion stands independent of Pod S witnesses. Pod S w2/w3/w4 qualitative equality/exclusion findings usable. w4 final accepted Pod S witness; conflict resolved in favor of w1 re-eval diagnostic; note root Pod S takes its own witness as valid—root should either fix evaluator or note dispute. (c) EQUALITY partial: single-slice δ_a⊗q D=0,R_J=R_J(q)>0; independent-support crystals W_SS diagonal R_J=R2=target=0,D=0; product crystal⊗rest equality; not all first-marginal-independent distributions equality; classification unproved; n1 R_J≥0 empirical only min~−2e−15. Crystals excluded P_n: Wp=m1>0 all states vs support-only; θ²=11.0069>α2=10,θ³=36.5173>α3=33; rigorous residual lower bounds r∞≥1/α_n−θ^-n n2.0091480277,n3.0029187369; support/ℓ1 residual≥1−α_nθ^-n n2.0914802772,n3.0963183171; sampled max crystals residual total∞.0600541194 n2/.0128723626 n3,ℓ1.7023148274/1.3317096064; no D→0 at residual0; no equality crystal P_n; no P_n equality D0 found. (d) FACE/P_n: all tested still positive and superadditivity with positive surplus: H.081251211,p2.11421466 (correct weighted slice.120482,target0; w2.110084 wrong not used),p1²/p1³/p1p2.205/uniform.703599,S62 u1 min.05198555,S65orig.06106059,p*.06817007,H×H.08125121,S20 .07237349,Hdef.08125121; empirical only, no face-only proof/no counterexample. w2 p2 weighted .110084 wrong missing root row mass on nonstationary slices; root flags unused. Pod S w3 p2 tradeoff baseline .114214659 wrong (naive q); correct Pod E .11421466 w/ weighted .120482; Pod S root flags discrepancy and says its own weighted .1100835 per w5/w1, conflicting convention—do not use Pod S p2 tradeoff absolute numbers; exclusion bounds independent. (e) ITERATION: even if universal held+n1 R_J≥0, leaf recursion only R_J≥Σmass leaf R_J(leaf)≥0 NOT linear c n; need quantitative per-level amortized surplus. Face p1^m/uniform per-level surplus constant linear; H top-level only.08125121;slices leaf0; H×H per H block.081251; p2 levels{.114215,.120482,.114215},S20²{.072373,.092199,.072373} irregular positive; arbitrary n4 random negative surplus (rand298−.0101339). True conditional suffix row-weighted Y-slices not X-slices (Phase25). No all-n linear-gap/face-only proof; no face/global counterexample. (f) Status: Pod E root complete PHASE26_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER; Pod S root now complete PHASE26_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER (despite some worker snapshots earlier absent); Pod S root itself reports suspect negative-D witnesses as valid—conflict noted. Phase26 dirs Pod E/S/V only; no Pod L/A/T. Pod V w1 134 files manifest36afb7fc…130 files,w3 4,w4 7,w5 5 submissions present; w2 final8 present/integrated (its arbitrary-p numbers invalid—see P26-CORR) (results covered via messages/Pod E root); no Pod V pycache. Pod S binary npys flagged not ours. (g) Carried Phase25 P2 higher degree no cert; Phase24 corrected SOS/B1 min.1703205175864; exact p2 Q(u1); Q vertex.159996678<p2 positive; Phase22 B2 valid≤RJ min H+.0470507426,K2 only R2; wider RJ449 no negative; Rfull/R2/Rphi valid; cH stands corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>cH,old.11489899/.01914983 retracted; Bellman finite-DAG equivalence only; Phase21 Handelman numeric-only; support bound refuted global H×H; E[Z] identity false p2; m4 Q_H² product225 best/no≥226/α∈[225,299] open(no phase26 update); α(Q_H²)=21 oldQ3 exact; m4 phase13 alpha valid; α(C7^4)=108 never upper authority108–112 Lean114; Phase12 B&B LB1/16 invalid true0; Phase11 rational lower .0908519569864053 valid weak; n2 global OPEN; K1 gaps8.26e−5/3.11e−4/4.92e−4; H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; true entropy gap/weakTRMI/collision/PZ open/unrefuted. NO Theta(C7) bound/corridor movement3.2588407547461085≤Θ(C7)≤ϑ(C7)=3.3176672073940954; NO complete proof.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_s_spectral/PHASE26_RESULTS.md
  - runs/phase26/pod_v_verify/c7-v-w1/submission.json
  - runs/phase26/pod_v_verify/c7-v-w3/submission.json
  - runs/phase26/pod_v_verify/c7-v-w4/submission.json
  - runs/phase26/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - E w3 correct joint-q; universal false reliable sparse parent.230551524257 weighted.310792177994 Δ−.080240653737, worst_negative RJ−.001532297949,R2−.001340994582,Δ−.001534087594; Pod S lead p own joint-q R_J.264281240825/weighted.230114398882/Δ+.034166841943; best_p R_J.409866426992/weighted.354754872329/Δ+.055111554663; crystals excluded P_n θ²11.0069>α2 10,θ³36.5173>α3 33; residual LB .009148/.0029187; face surplus H.081251,p2.114215; arbitrary n4 negative surplus−.0101339; no proof

### P26-UNIVERSAL-XSLICE-SUPERADDITIVITY-REFUTED — Universal R_J(p)≥Σw_aR_J(p_a) is FALSE for arbitrary p: w3 sparse6 n2 parent RJ .23055152,weighted slice .31079218,Δ=−.08024065; w1 n2 minΔ −.1185452358 at sparse5 (parent RJ .05849266>0), n3 minΔ −.0468426138; w4 n4 random Δ=−.0101338993 (rand298), also negative RJ −.0071725270 (rand303); w1 n2 945/4686 Δ<0; w3 54/400 random n2 negative; no universal theorem; face points empirical positive only

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Universal X-slice superadditivity R_J(p)≥Σ_a w_a R_J(p_a) for arbitrary p on V_n (u1 kernel, slices own m_a/target) is **FALSE**. w3 sparse n2 support6 indices[15,30,35,36,40,41] weights[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]: parent R_J .2305515243, weighted slice R_J .3107921780, **Δ=−.0802406537**; my independent receipt outputs/360/361 weights reproduces with X marginal px*r_x (row mass). w1 n2 targeted min Δ **−.1185452358** at sparse5 (parent RJ .0584926579, weighted .1770378937); n3 min Δ −.0468426138; w1 n2 945/4686 Δ<0, n3 360/1250 Δ<0. w3 random n2 54/400 Δ<0 min −.05121590; sparse45/300 min −.08024065. w4 n4 random negative surplus rand298 −.0101338993, rand297 −.0083028058; w2 also reports negative but its Phase26 evaluator misses row mass (see separate entry; w2 numbers not authoritative). Face/global candidates still satisfy inequality with positive surplus (w4 min S62 u1 .05198555; H .08125121 top-only; p2 .11421466; p1^k .2049999; uniform .70359941; H×H .08125121); empirical only, no face/global counterexample. Equality at p=δ_a⊗q (Δ0), point masses/independent-set crystals; no complete classification. Universal KKT-free route dead.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_e_entropy/members/c7-e-w3/outputs/01_superadditivity_test.json
  - runs/phase26/pod_e_entropy/members/c7-e-w1/outputs/rj_slicing.json
  - runs/phase26/pod_e_entropy/members/c7-e-w4/outputs/slice_iteration.json
- **Laws checked:**
  - Arbitrary p: q(x,y)=px py Wxy/m, X marginal px r_x with r_x=(Wp)_x/m; Σpx r_x=1; conditional rows normalized; slices own m_a,target; Δ=RJ−Σw_aRJ(p_a)
  - w3 sparse6 Δ−.08024,w1 n2Δ−.118545,n3Δ−.046843,w4 n4Δ−.010134 negative; universal inequality false
  - Face candidates empirical positive surplus; no face/global counterexample; no Θ
- **Exact checks / receipts:**
  - MY receipt360: w3 worst_sparse parent .2305515243, weighted .3107921780, Δ−.0802406537; w1 n2 minDelta RJ .058492658, weighted .177037894, Δ−.118545236; w3 worst RJ .034102873? weighted .085318774 Δ−.051215902; matches w3 JSON
  - w1 n2 945/4686 Δ<0,n3 360/1250 Δ<0; w4 rand298 Δ−.0101338993,rand303 RJ−.007172527
  - face surpluses positive w4 min S62 u1 .05198555; H .081251; p2 weighted .120482 Δ .114215; uniform .703599
- **Proof gaps:**
  - Universal superadditivity false for arbitrary p; face/global inequality only empirical; no all-n proof; no face/global counterexample; no Θ.
- **Prior-art note:**
  - Phase25 face tests; Phase26 w1/w3/w4
- **Notes:**
  - Arbitrary universal superadditivity refuted; face positivity remains empirical.

### P26-ARBITRARY-RJ-NEGATIVE-OFF-FACE — Arbitrary probability p can have R_J<0 off-face: w1 n2 min R_J=−.0015726748 (12/4686 negative), n3 min R_J=−.0087310656 (20/1250 negative); w3 random n2 min −.00258948 (18/400), saved example R_J=−.00153230,R2=−.0013410; w4 n4 rand303 R_J=−.0071725270; n1 empirical R_J≥0 (min~−2e−16); does NOT refute face/global positive bounds; w2 min −.0074103 invalid (row-mass bug)

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Arbitrary off-face distributions can have **negative R_J**: w1 correct arbitrary evaluator n2 min R_J=−.0015726747846 (12/4686 negative), n3 min R_J=−.0087310656 (20/1250 negative); w3 random n2 min −.00258948 (18/400), saved example R_J=−.00153229795,R2=−.00134099458; w4 n4 rand303 R_J=−.0071725270,rand305 −.0004805160. My receipt outputs/361_w2_weight_HL_check.txt verifies w1 n2 minRJ example R_J−.001572675, EC [.97976878,1], H−L +.033945472; w3 saved example R_J−.001532298, EC [.97662785,.99999964], H−L +.037831721. **w3 README says negative 'because H−L<0'; for the saved examples H−L is POSITIVE (+.03783 w3,+ .03395 w1); R_J/R2 can be negative while H−L positive (R_J≤R2≤H−L).** Root phrase 'H−L can be negative off face' is not established by these examples; w4 rand303 H−L not independently computed; avoid claiming. w2 reported min R_J−.0074102722 is invalid due missing row mass (correct-weight evaluator gives +.006056644 for w2's saved example; see separate entry). n1 arbitrary R_J≥0 empirical: w3 1000 min~−2.2e−16,w2 2000 min~−2.2e−16,root25k consistent,w1 25615 min~−2.3e−16; unproved likely n1≥0. All arbitrary-negative examples are non-face, not global minimizers; no refutation of face/global positive bounds or Θ; no face/global counterexample.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/members/c7-e-w1/outputs/rj_slicing.json
  - runs/phase26/pod_e_entropy/members/c7-e-w3/outputs/01_superadditivity_test.json
  - runs/phase26/pod_e_entropy/members/c7-e-w4/outputs/slice_iteration.json
- **Laws checked:**
  - Arbitrary p off-face R_J can be negative; examples w1/w3/w4 with correct weighting; n1 empirical nonnegative
  - R_J≤R2≤H−L does NOT imply H−L<0 when R_J<0; saved w3/w1 n2 examples have H−L positive; w3 H−L<0 explanation false for saved
  - Negative off-face not face/global counterexample; no Θ
- **Exact checks / receipts:**
  - w1 n2 minRJ −.0015726748 (12/4686), n3 min −.0087310656 (20/1250); w3 random n2 −.00258948 (18/400), saved −.00153229795/R2−.00134099458; w4 rand303 −.007172527
  - MY receipt361 w3 saved H−L +.037831721, w1 min H−L +.033945472; both positive; w2 best_RJ correct-weight RJ +.006056644 not negative
  - n1 empirical min ~−2e−16 no real negative; face/global positive tests; no face counterexample
- **Proof gaps:**
  - Arbitrary off-face negative R_J valid counterexamples; does not refute face/global; n1 empirical only; w3 H−L explanation false; w2 min invalid; no proof/no Θ.
- **Prior-art note:**
  - Phase26 w1/w3/w4
- **Notes:**
  - Arbitrary off-face R_J negative; face unaffected; H−L examples positive.

### P26-W2-ARBITRARY-EVALUATOR-MISSING-ROW-MASS — w2 phase26 arbitrary-p evaluator misses root row mass r_x=(Wp)_x/m: weights px*prob instead of px*r_x; hence w2 min R_J=−.0074102722, min Δ=−.1209107858, n3Δ−.0954187925, 83/4000 negative R_J,361/4000 negative Δ are INVALID. MY receipt361 correct-weight evaluator on w2 saved best_RJ gives EC [.93065639,1], R_J=+.006056644 positive, H−L=.078125686; w2 best_Delta R_J .408528934 not .208479894; w2 usage should be fixed/removed; universal refutation still valid via w1/w3/w4

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** w2 phase26 `ev` normalizes K rows to conditional q and accumulates EC += px*prob*C with prob summing1, weighting X by px; but for arbitrary p q(x,y)=px p_y W_xy/m has row mass px*r_x, r_x=(Wp)_x/m, total Σpx*r_x=1; correct X marginal is px*r_x; w2 omits r_x. **MY receipt outputs/361_w2_weight_HL_check.txt correct-weight evaluator on w2 saved `best_RJ` p:** EC [.930656388,1.0] (w2 reports [.943274231,1]), target .065808504 same, R_J= **+.006056644 positive** (w2 reports −.007410272), H−L=+.078125686; so w2's only cited min-negative example is not negative under correct weighting. w2 saved `best_Delta`: correct EC [1,.530871110],R_J=.408528934 (w2 .208479894), H−L .502480268; its weighted slice .32939068 invalid too. w2 n3 values likewise untrusted. Root PHASE26_RESULTS/POD_REPORT/LEDGER cite w2 361/4000 Δ<0,minΔ−.1209108,n3 minΔ−.0954188,83/4000 R_J<0,minRJ−.0074103 as confirmation; **all w2 quantitative phase26 numbers must be removed/recomputed**; w2 README claims exact prefix recursion but misses row mass. Universal superadditivity refutation and arbitrary negative R_J still valid via w3 Δ−.08024065,w1 Δ−.118545/n2,RJ−.00157267/n3,RJ−.008731,w4 n4; w5 independently reproduces w3/w1/w4 but did not audit w2 numbers. w2 phase25 old .110084 bug root noted; same row-mass issue persists phase26.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/members/c7-e-w2/outputs/02_n2_negative_check.json
  - runs/phase26/pod_e_entropy/members/c7-e-w2/scripts/02_n2_negative_check.py
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_e_entropy/POD_REPORT.md
  - runs/phase26/pod_e_entropy/LEDGER.md
- **Laws checked:**
  - For arbitrary p q(x,y)=px py Wxy/m; row mass r_x=(Wp)_x/m; X marginal px*r_x; total Σpx r_x=1; evaluator must weight by px*r_x not px
  - w2 ev line row normalized K, then EC+=px*prob*C misses r_x; correct-weight result changes w2 best_RJ from −.00741 to +.00606; best_Delta R_J .40853 not .20848
  - w2 quantitative numbers invalid; w2 correctness claim false; root citations must be fixed; w1/w3/w4 refutations unaffected
- **Exact checks / receipts:**
  - MY receipt361: w2 best_RJ p correct EC [.9306563880652242,1.0], target .0658085036872, R_J .006056644, H−L .078125686; reported EC [.9432742311,1],R_J−.0074102722; w2 best_Delta correct R_J .408528934 vs reported .208479894
  - w2 code ev normalizes row then EC+=px*prob*C; no r_x; receipt rowmass_total=1; w1 phase26 correct uses unnormalized K/den prefix weights; w3 evaluate2 uses px*mi[pre] correct
  - w3/w1/w4 valid refutations unaffected; w5 PASS reproduces w3/w1/w4; root w2 citations invalid
- **Proof gaps:**
  - w2 phase26 arbitrary-p numbers invalid from missing row mass; root must remove w2 citations; universal failure/arbitrary negative still established by w1/w3/w4; no face/global counterexample; no Θ.
- **Prior-art note:**
  - Phase26 w2 vs w1/w3/w5; MY receipt361
- **Notes:**
  - w2 missing X row mass; min RJ −.00741 invalid becomes +.00606.

### P26-ITERATION-NO-LINEAR-GAP — Iteration cannot yield all-n linear gap: universal superadditivity false; even if it held +n1 R_J≥0 recursion gives only R_J(p)≥Σleaf mass R_J(leaf)≥0 (nonnegativity), not cn; need quantitative per-level mixing surplus/amortized drift. w4 face surpluses positive min S62 u1 .05198555 (H .08125121 top-only,p2 .11421466,p1^k .2049999,uniform .70359941,H×H .08125121); arbitrary n4 has negative level surplus; p1^m/uniform constant linear per-level but H only top; no linear-gap proof

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Even if universal X-slice superadditivity held and n1 R_J≥0, recursion to 1D leaves yields only R_J(p)≥Σ_leaf mass R_J(leaf)≥0 (nonnegativity), not c n; linear gap requires positive quantitative per-level mixing surplus/amortized drift. Universal premise false (w1/w3/w4). w4 iteration face rows positive surplus: min S62 u1 .05198555; S65orig .06106059; p* .06817007; H .08125121 top-level only (leaf0); Hdef .08125121; p2²/p2 .11421466; p1²/p1³/p1⊗p2/p1⁴ .20499990; S20/S20² .07237349; uniform n2/n3 .70359941; H×H/H^m per-block .08125121. p1^m/uniform per-level constant ⇒ linear; H surplus only top; p2²/S20² irregular positive; arbitrary n4 has negative level surplus (w4 rand298 etc). True conditional suffix laws row-weighted Y-slices not X-slices; Phase25 obstruction stands. Missing quantitative face-only superadditivity/mixing inequality or amortized potential; no linear-gap proof; no face/global counterexample; conditional only uniform R_J≥cn/R2/Rphi ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via phase7; all unproved; no unconditional Θ; K1 gap .000491897; corridor unchanged.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/members/c7-e-w4/outputs/slice_iteration.json
  - runs/phase26/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
- **Laws checked:**
  - Iteration identity R_J(p)=Σleaf weight R_J(leaf)+Σnodes weight Δ(node) for slices; if Δ≥0 and n1 RJ≥0 gives nonnegativity only, not cn
  - Face surpluses positive empirical (min S62 u1 .05198555); H top-only; arbitrary n4 negative level surplus; w4 iteration
  - Need positive per-level/amortized surplus for linear gap; none proved; no face/global counterexample; no Θ
- **Exact checks / receipts:**
  - w4 face min surplus S62 u1 .05198555; H .08125121 top-only; p2 .11421466; p1² .2049999; uniform .70359941; H×H .08125121
  - w4 arbitrary n4 negative level surplus rand298 −.0101339; w1 iteration face rows identity residual0; p1^m/uniform linear per-level; H only top; no amortized potential
  - conditional β≈.02258; K1 gap .000491897; no linear gap proof; no Θ
- **Proof gaps:**
  - Iteration identity valid but gives only nonnegativity not linear gap; universal premise false; need quantitative per-level/amortized surplus; none proved; no face/global counterexample; no Θ.
- **Prior-art note:**
  - Phase25; Phase26 w4
- **Notes:**
  - Iteration no linear gap; face surpluses empirical positive; arbitrary n4 negative level surplus.

### P26-EQUALITY-CHARACTERIZATION-PARTIAL — Equality Δ=0 at least for single-first-coordinate-slice p=δ_a⊗q (only slice q, R_J(p)=R_J(q)=1·R_J(p_a) by tensor additivity); point masses both0; w4 independent-set/code uniform crystals R_J=0,Δ=0; no other equality family found; exhaustive classification unproved; face candidates have positive surplus except possibly degenerate crystals/point masses

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Equality characterization partial: any distribution supported in one first-coordinate slice p=δ_a⊗q has only slice a of weight1, p_a=q, R_J(p)=R_J(q)=1·R_J(p_a), Δ=0 (tensor additivity); point masses R_J=0,Δ=0. w4 observes equality also for uniform on independent sets/codes/hard-core supports (E[a]=0,R_J=0, slices independent codes Δ=0). w2 targeted 538 equality |Δ|<1e−10 incl single-slice/atomic/near-δ; w3 trivial δ_a⊗q; w4 point masses/independent codes; no exhaustive classification; other equality families unproved. Face candidates tested have positive surplus: p1^k .2049999, p2 .114215, H .081251, uniform .703599, S62 u1 .05198555, H×H .081251; no face zero-surplus except possibly degenerate? H has positive top surplus .081251 though slices zero; H×H .081251. No counterexample to equality statement; no proof all equality cases.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase26/pod_e_entropy/members/c7-e-w3/README.md
  - runs/phase26/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - p=δ_a⊗q: w_a=1,p_a=q; tensor additivity R_J(p)=R_J(q) ⇒Δ0
  - Point masses R_J=0; independent-set/code supports E[a]=0,C_i? crystals R_J=0,Δ0 per w4
  - No exhaustive equality classification; face tested surpluses positive; no proof/no counterexample
- **Exact checks / receipts:**
  - w3 equality δ_a⊗q; w4 point masses/independent codes; w2 538 equality of4000 incl single-slice/atomic
  - face surpluses p1^k .2049999,p2 .114215,H .081251,uniform .703599,S62 u1 .05198555,H×H .081251
  - no complete equality theorem; no Θ
- **Proof gaps:**
  - Equality families observed/proved only single-slice/tensor and crystals; complete classification unproved; face surpluses empirical; no all-n proof; no Θ.
- **Prior-art note:**
  - Phase26 w2/w3/w4
- **Notes:**
  - Equality partial: δ_a⊗q, point masses, independent codes; no complete classification.

### P26-NO-FACE-ALLN-PROOF-CONDITIONAL — Universal arbitrary-p route dead; face/global candidates empirical inequality/surplus positive and R_J>0 (no face/global counterexample); no face-only superadditivity/mixing inequality or amortized potential or n1 R_J≥0 proof; no all-n linear gap; conditional only; no unconditional Θ

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **CONDITIONAL**  |  **Raw verdict:** CONDITIONAL  |  **Auditor:** c7-v-w2
- **Claim:** Universal X-slice superadditivity refuted arbitrary p; arbitrary off-face R_J can be negative; no face/global counterexample: face candidates all positive R_J and positive surplus (w4 min S62 u1 .05198555; p2 .114215,H .081251,uniform .703599,H×H .081251; p1^k .2049999), but empirical only. No proof face-only inequality R_J(p)≥Σw_aR_J(p_a) for all P_n/global minimizers, no quantitative per-level mixing surplus/amortized potential giving R_J≥cn, no n1 R_J≥0 proof, no all-n linear gap. True conditional suffix row-weighted Y-slice; Phase25 obstruction. Missing quantitative face-only superadditivity/mixing or amortized potential; universal route dead. Conditional only uniform R_J≥cn (or R2/Rphi/B2)⇒H−L≥cn⇒TRMI(c/lnθ)>0⇒conditional Θ<θ via phase7; all unproved; no unconditional Θ; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; corridor unchanged. No invalid support-EL; no face/global counterexample; no Θ.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_e_entropy/LEDGER.md
  - runs/phase26/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - Universal superadditivity false arbitrary p; arbitrary off-face R_J negative; face/global positivity empirical only
  - No face-only superadditivity/mixing/amortized proof; no n1 proof; no all-n linear gap; no face/global counterexample
  - True conditional suffix Y-slices; Phase25 obstruction; conditional only; no Θ
- **Exact checks / receipts:**
  - face surpluses positive min S62 u1 .05198555; H .081251,p2 .114215,uniform .703599; arbitrary w3 Δ−.08024,w1Δ−.118545,w4Δ−.010134; negative R_J w1−.00157267,w3−.0015323,w4−.0071725
  - no face/global counterexample/negative; no proof face-only inequality or amortized linear gap; n1 empirical only
  - conditional β≈.02258; K1 gap .000491897; no unconditional Θ; corridor unchanged
- **Proof gaps:**
  - No face-only all-n proof/amortized potential/n1 proof; universal route dead; face surpluses empirical only; no face/global counterexample; conditional only; no Θ.
- **Prior-art note:**
  - Phase25; Phase26 w1-w5
- **Notes:**
  - Universal route dead; face-only proof open; conditional only.

### P26-ROOT-DOCS-AUDIT-W2-HL-W5 — Root Pod E phase26 honest: universal superadditivity false, arbitrary off-face R_J negative, face candidates positive/surplus empirical, iteration no linear gap, equality partial, no face/global counterexample/no all-n proof/no Θ; residual root cites invalid w2 numbers (minΔ−.1209108,n3−.0954188,minRJ−.0074103,83/4000 R_J<0,361/4000 Δ<0); w2 missing row mass; w3 H−L<0 false for saved examples; w5 PASS/README/submission exist but root says pending/missing; fix

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Root Pod E PHASE26_RESULTS/LEDGER/BLOCKER/POD_REPORT/JSON honest main: universal X-slice superadditivity false arbitrary p; w3 sparse6 Δ−.08024065, w1 n2Δ−.118545,n3Δ−.046843, w4 n4Δ−.0101339; arbitrary off-face R_J negative (w1 n2 −.00157267,n3−.008731,w3−.0015323,w4−.0071725); n1 empirical≥0; face/global candidates positive/surplus positive (w4 min S62 u1 .05198555; H .081251; p2 .114215; uniform .703599); w2 phase25 .110084 corrected to .120482; equality partial δ_a⊗q/point masses/independent codes; iteration only nonnegativity not linear; no face/global counterexample; no all-n proof/no amortized potential; w5 PTC pending claimed; no unconditional Θ; corridor unchanged. **Residual:** (i) **Root cites w2 invalid phase26 numbers as confirmation:** 361/4000 Δ<0,minΔ−.1209107858,n3 45/740 minΔ−.0954188,83/4000 R_J<0,minRJ−.0074102722. w2 ev misses row mass r_x=(Wp)_x/m; MY receipt361 correct-weight evaluator gives w2 saved best_RJ R_J **+.006056644** (not −.007410272), H−L+.078125686; best_Delta R_J .408528934 (not .208479894). Remove/recompute w2 quantitative; universal failure/arbitrary negative still valid via w1/w3/w4; root line 'refuted at n2 (w2/w3), n3 (w2)' should drop w2 or recompute. (ii) **w3 README says negative because H−L<0; saved w3/w1 n2 negative examples have correct H−L positive** (+.0378317 w3,+ .0339455 w1); R_J/R2 negative can coexist with H−L positive; root 'where H−L can be negative off face' unverified by these examples; soften/remove. (iii) **Root PHASE26_RESULTS/POD_REPORT says w5 PTC pending/README/submission missing at finalization; w5 README/submission/report now all exist and report PASS (w1/w3/w4 audited; wide random no negative); update status.** (iv) w4 README 'n2/n3 random no genuine negative surplus, n4 first failure' only its random sample; w1/w3 found n2/n3 negative; root correctly cites n2/w3; clarify w4 random-only. (v) equality classification incomplete; face-only inequality unproved; no proof overclaim except invalid w2 citations/H-L explanation; no other entropy claims; Pod A absent.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_e_entropy/POD_REPORT.md
  - runs/phase26/pod_e_entropy/LEDGER.md
  - runs/phase26/pod_e_entropy/members/c7-e-w2/scripts/02_n2_negative_check.py
  - runs/phase26/pod_e_entropy/members/c7-e-w5/README.md
- **Laws checked:**
  - Root main universal false/arbitrary negative/face positive/no proof/no counterexample/no Θ matches w1/w3/w4/w5 and receipts360/361
  - w2 numbers invalid missing row mass; correct-weight changes sign; root must remove/recompute
  - w3 H−L<0 explanation false for saved examples; w5 PASS/files exist root pending stale; w4 random-only wording
- **Exact checks / receipts:**
  - MY receipt361: w2 best_RJ correct EC[.930656388,1],RJ+.006056644,H−L+.078125686; reported EC[.943274231,1],RJ−.007410272; w2 best_Delta correct .408528934 vs .208479894; w2 ev misses r_x
  - w3 saved H−L+.037831721; w1 minRJ H−L+.033945472; both positive; w3/w1 R_J negative valid
  - w5 report exists PASS w1/w3/w4; root says pending/missing; w4 README n4 first failure sample-only; no face/global counterexample; no Θ
- **Proof gaps:**
  - Root main honest; invalid w2 citations/numbers, w3 H−L explanation, stale w5 pending status, w4 random-only wording; no face/global counterexample; no all-n proof; no Θ.
- **Prior-art note:**
  - Pod E phase26 roots/w1-w5; MY receipt361
- **Notes:**
  - Root honest main; fix w2 citations/H-L/w5 status; universal refutation valid via w1/w3/w4.

### P26-PRIOR-NO-SOLUTION-THETA — No complete proof of Θ(C7); no uniform R_J/R2/Rphi/B2/B1/R_full/Rrep≥cn/true entropy gap/weak TRMI; no face-only all-n superadditivity/amortized potential; no face/global counterexample; universal arbitrary-p route dead; prior phase25 slicing obstruction/phase24 B1 etc/phase23 exact p2/phase22/21/20/19/18/16/15/14/CE/FW/alpha/K1 unchanged; alpha(C7⁴)=108 never upper; corridor unchanged

- **Pod/source:** pod_e_entropy  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase26; corridor unchanged 3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; no unconditional Θ; EOH out of scope. True entropy gap H−L≥cn, weak TRMI(β>0), R_J/R2/Rphi/B2/B1/R_full/Rrep uniform positivity, Λ lower bound all unproved; no face/global counterexample; universal arbitrary-p X-slice superadditivity false and arbitrary off-face R_J can be negative (w1/w3/w4); face-only superadditivity/mixing inequality/amortized potential/n1 R_J≥0 proof missing; iteration only nonnegativity not linear; no invalid support-EL. Prior: phase25 slice-face false at H/p2/nonproducts; H line crystals zero-gap; no X-slice identity; naive induction gaps negative; no amortized proof; phase24 B1 positive wider P2 min .1703205 no B1≤0; w3 rational formula/current p2 corrected; no global P2/SOS/interval/counterexample; phase23 exact p2 Q(u1) RJ .23469653145681188/B2 .22611466941223177/R2 .311468746 membership/KKT vertex support21; no below-p2/negative; no global P2 proof/counterexample; phase22 B2 valid mean-only min H .04705074; variance K2 valid R2 only not R_J (>RJ13/19); no negative/below H; phase21 full586 Handelman numeric only/Farkas verified no exact/no SOS/no Q<0/no degree4; phase20 finite-DAG Bellman equivalence/cH stands after ccap double-p_y retraction; phase19 V=1 false; phase18 Rfull valid/RJ valid; phase16 E Z identity false actual Rrep positive; phase15 support refuted global H×H; phase14; CE/FW refuted; finite alpha closures; α(C7⁴)=108 upper RETRACTED only108≤α≤112 Lean114; K1 gap .000491897; never use108 upper.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_e_entropy/LEDGER.md
  - runs/phase26/pod_e_entropy/BLOCKER.md
- **Laws checked:**
  - No face-only all-n proof/amortized potential; universal route dead; no face/global counterexample; no uniform entropy bounds; conditional only; no Θ
  - prior corrections/finite alpha unchanged; alpha108 never upper; corridor unchanged
- **Exact checks / receipts:**
  - R_J positive face candidates min H .08125121; arbitrary negative w1−.00157267,w3−.0015323,w4−.0071725; no face/global counterexample; no all-n proof
  - phase25/24/23/22/21/20 etc prior receipts; K1 gap .000491897; alpha authority108..112 Lean114
- **Proof gaps:**
  - Uniform entropy gap/weak TRMI/entropy lower bounds unproved; no face-only all-n superadditivity/amortized potential; universal route dead; no counterexample; no Θ; no unconditional bound.
- **Prior-art note:**
  - Phase7–25; Phase26
- **Notes:**
  - No solution; universal superadditivity false; face-only proof/no counterexample; no Θ.

### P26-S1 — Universal X-slice superadditivity R_J(p)>=Σ_a w_a R_J(p_a) for arbitrary distributions; violations/equality.

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED (ARBITRARY P) / PN RESTRICTION STILL OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Universal X-slice superadditivity R_J(p)>=Σ_a w_a R_J(p_a) for arbitrary distributions; violations/equality.

### P26-S2 — Equality characterization of D=0; crystals vs Pn; tradeoffs.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL EQUALITY / NO PN EQUALITY FOUND  |  **Auditor:** c7-v-w3
- **Claim:** Equality characterization of D=0; crystals vs Pn; tradeoffs.

### P26-Q1 — P_n restricted surplus optimization and any P2/higher-degree certificate/optimization claims.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EMPIRICAL PN POSITIVE / NO P2 CERT  |  **Auditor:** c7-v-w3
- **Claim:** P_n restricted surplus optimization and any P2/higher-degree certificate/optimization claims.

### P26-T1 — Pod S root and complete Theta(C7).

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Pod S root and complete Theta(C7).

### E26-01 — Universal X-slice superadditivity R_J(p)≥Σ_a w_aR_J(p_a) is REFUTED for arbitrary p. Explicit w3 sparse n2 counterexample support6 indices[15,30,35,36,40,41], weights[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]: parent RJ=.23055152; first-slice masses[0,0,.00300552,0,.38620639,.61078808,0]; slices RJ a2=0,a4=0,a5=.50883799; weighted slice=.31079218, Δ=−.08024065. w1 independently confirms exactly parent .2305515243172555,weighted .3107921780460451,Δ−.08024065372878958 (parent EC[.8944822938,.7139116443],target .217954718151). w1 random arbitrary n2 945/4686 Δ<0 min−.1185452358; n3 360/1250 Δ<0 min−.0468426138; w2 4000 targeted n2 361/4000 Δ<0 min−.1209107858175 support6 parent RJ.2084798941,weighted.3293906799; n3 45/740 negative min−.0954187925; w3 random54/400 min−.0512159,sparse45/300 min−.08024065; w4 n4 seed20261230 rand298 support16 RJ.0250664981,weighted.0352003974,Δ−.0101338993; rand297 support14 Δ−.0083028058. p2 correct weighted .120481872587 (w2 .110084 wrong missing mass; unused). Face/global candidates tested still positive and inequality holds with surplus (S62 u1 min .05198555,H .081251,p2 .114215,uniform .703599,HxH .081251); no face counterexample. Refutes universal arbitrary-p slicing route, NOT R_J positivity on P_n/global/TRMI/Theta.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED UNIVERSAL X-SLICE SUPERADDITIVITY FOR ARBITRARY P (EXPLICIT N2 SUPPORT6 Δ−.08024065; W2 361/4000 NEGATIVE MIN−.1209108; N3/N4 NEGATIVE); FACE P_N STILL POSITIVE/SURPLUS; NO GLOBAL-FACE COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Universal X-slice superadditivity R_J(p)≥Σ_a w_aR_J(p_a) is REFUTED for arbitrary p. Explicit w3 sparse n2 counterexample support6 indices[15,30,35,36,40,41], weights[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]: parent RJ=.23055152; first-slice masses[0,0,.00300552,0,.38620639,.61078808,0]; slices RJ a2=0,a4=0,a5=.50883799; weighted slice=.31079218, Δ=−.08024065. w1 independently confirms exactly parent .2305515243172555,weighted .3107921780460451,Δ−.08024065372878958 (parent EC[.8944822938,.7139116443],target .217954718151). w1 random arbitrary n2 945/4686 Δ<0 min−.1185452358; n3 360/1250 Δ<0 min−.0468426138; w2 4000 targeted n2 361/4000 Δ<0 min−.1209107858175 support6 parent RJ.2084798941,weighted.3293906799; n3 45/740 negative min−.0954187925; w3 random54/400 min−.0512159,sparse45/300 min−.08024065; w4 n4 seed20261230 rand298 support16 RJ.0250664981,weighted.0352003974,Δ−.0101338993; rand297 support14 Δ−.0083028058. p2 correct weighted .120481872587 (w2 .110084 wrong missing mass; unused). Face/global candidates tested still positive and inequality holds with surplus (S62 u1 min .05198555,H .081251,p2 .114215,uniform .703599,HxH .081251); no face counterexample. Refutes universal arbitrary-p slicing route, NOT R_J positivity on P_n/global/TRMI/Theta.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md §0.1
  - runs/phase26/pod_e_entropy/members/c7-e-w3/outputs/01_superadditivity_test.json
  - runs/phase26/pod_e_entropy/members/c7-e-w2/outputs/02_n2_negative_check.json
  - runs/phase26/pod_e_entropy/members/c7-e-w4/outputs/slice_iteration.log
- **Laws checked:**
  - explicit n2 support6 negative Δ; multiple independent searches n2/n3/n4
  - face P_n known points positive/surplus; off-face counterexamples not global minimizers
- **Exact checks / receipts:**
  - Read root §0.1,w3 test json/w1/w2/w4; explicit counterexample parent .23055152 weighted .31079218 Δ−.08024065; w2 min Δ−.1209107858; w4 n4 negative; face points positive. Valid refutation of universal arbitrary-p inequality only.
- **Proof gaps:**
  - Universal arbitrary-p superadditivity false; face-only inequality unproved; no quantitative mixing/amortized potential; no proof RJ≥cn; no face counterexample.
- **Prior-art note:**
  - Phase25 X-slice obstruction; phase26 Pod E w1-w4.

### E26-02 — Arbitrary n2 R_J can be NEGATIVE (off-face), refuting n2 nonnegativity/leaf-iteration premise: w2 min RJ=−.0074102721773411 support6 EC[.9432742311,1.0],Λ=.0558776386,target=.0658085037,weighted slice0,Δ−.0074102722; 83/4000 RJ<0. w3 random min−.00258948 (18/400 negative),saved example RJ−.00153230,R2−.0013410; w1 12 negative n2 min−.0015726748,n3 20 negative min−.0087310656; w4 rand303 n4 RJ−.0071725270,weighted≈0,Δ−.0071725270; rand305 n4 RJ−.000480516. n1 arbitrary min ~−2.3e−16 (no real negative; RJ≥0 likely/unproved; equality point masses/independent crystals). Consistent RJ≤H−L where H−L can be negative off global face; arbitrary p not global minimizer. Does NOT refute positive bounds at global minimizers/P_n; no face/global counterexample. Iteration to n1 cannot prove even nonnegativity for arbitrary p; must restrict to global/face and prove face superadditivity plus quantitative surplus.

- **Pod/source:** E  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED ARBITRARY N2 RJ≥0 (W2 MIN −.007410272177 SUPPORT6;83/4000 NEGATIVE; N3/N4 NEGATIVE EXAMPLES); N1 EMPIRICAL NONNEGATIVE UNPROVED; NOT GLOBAL-FACE COUNTEREXAMPLE; LEAF ITERATION ARBITRARY-P ROUTE DEAD  |  **Auditor:** c7-v-w4
- **Claim:** Arbitrary n2 R_J can be NEGATIVE (off-face), refuting n2 nonnegativity/leaf-iteration premise: w2 min RJ=−.0074102721773411 support6 EC[.9432742311,1.0],Λ=.0558776386,target=.0658085037,weighted slice0,Δ−.0074102722; 83/4000 RJ<0. w3 random min−.00258948 (18/400 negative),saved example RJ−.00153230,R2−.0013410; w1 12 negative n2 min−.0015726748,n3 20 negative min−.0087310656; w4 rand303 n4 RJ−.0071725270,weighted≈0,Δ−.0071725270; rand305 n4 RJ−.000480516. n1 arbitrary min ~−2.3e−16 (no real negative; RJ≥0 likely/unproved; equality point masses/independent crystals). Consistent RJ≤H−L where H−L can be negative off global face; arbitrary p not global minimizer. Does NOT refute positive bounds at global minimizers/P_n; no face/global counterexample. Iteration to n1 cannot prove even nonnegativity for arbitrary p; must restrict to global/face and prove face superadditivity plus quantitative surplus.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md §0.2
  - runs/phase26/pod_e_entropy/members/c7-e-w2/outputs/02_n2_negative_check.json
  - runs/phase26/pod_e_entropy/members/c7-e-w3/outputs/01_superadditivity_test.json
- **Laws checked:**
  - explicit n2 negative RJ w2 min −.007410272177; w1/w3/w4 negative off-face examples
  - off-face arbitrary p not global minimizer; face positives unaffected; n1 empirical nonnegative unproved
- **Exact checks / receipts:**
  - Read w2 02_n2_negative_check,w3 test,w1/w4; best_RJ −.007410272177 support6,EC[.9432742311,1],Δ−.007410272; negatives counts; n1 min ~−2.2e−16. Valid counterexample off-face only.
- **Proof gaps:**
  - n1 RJ≥0 unproved; face-only superadditivity/mixing inequality unproved; no uniform RJ≥cn proof; no face counterexample.
- **Prior-art note:**
  - Phase22 B2/RJ; phase26 Pod E w1-w4.

### E26-03 — Equality characterization partial/empirical: (1) any p supported in single first-coordinate slice p=δ_a⊗q has only slice q ⇒ RJ(p)=RJ(q),Δ=0 (tensor additivity; point masses both0). (2) Any distribution supported on independent set/crystal S (W_xy=0 distinct x,y∈S) has Wp|S=p_S, rows K_x=δ_x deterministic,C_i=1,E=0,target=0,RJ=0; all slices independent support⇒RJ(slice)=0; arbitrary positive weights equality Δ=0. (3) n1 equality at point masses/independent crystals, empirical min~0; conjecture/evidence RJ≥0 n1 equality iff E=0/independent support, no proof. No other equality family found/classified; face P_n known points all strict surplus (H .081251,p2 .1142147,S62 u1 .05198555,S65 .06106059,p* .06817007,uniform .703599,p1^k .2049999); no equality crystal in P_n (Wp=m1>0 all states vs independent support contradiction). Equality classification unproved; face superadditivity held known points but no proof.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL/EQUALITY OBSERVATIONS: P=Δ_A⊗Q AND INDEPENDENT-SUPPORT CRYSTALS EQUALITY Δ0; NO EQUALITY CRYSTAL IN P_N; N1/FACE EQUALITY CLASSIFICATION UNPROVED; KNOWN P_N STRICT POSITIVE SURPLUS EMPIRICAL  |  **Auditor:** c7-v-w4
- **Claim:** Equality characterization partial/empirical: (1) any p supported in single first-coordinate slice p=δ_a⊗q has only slice q ⇒ RJ(p)=RJ(q),Δ=0 (tensor additivity; point masses both0). (2) Any distribution supported on independent set/crystal S (W_xy=0 distinct x,y∈S) has Wp|S=p_S, rows K_x=δ_x deterministic,C_i=1,E=0,target=0,RJ=0; all slices independent support⇒RJ(slice)=0; arbitrary positive weights equality Δ=0. (3) n1 equality at point masses/independent crystals, empirical min~0; conjecture/evidence RJ≥0 n1 equality iff E=0/independent support, no proof. No other equality family found/classified; face P_n known points all strict surplus (H .081251,p2 .1142147,S62 u1 .05198555,S65 .06106059,p* .06817007,uniform .703599,p1^k .2049999); no equality crystal in P_n (Wp=m1>0 all states vs independent support contradiction). Equality classification unproved; face superadditivity held known points but no proof.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md §0.5
  - runs/phase26/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase26/pod_s_spectral/w4_equality_theory/outputs/01_equality_theory.json
- **Laws checked:**
  - single-slice p=δ_a⊗q equality by tensor additivity; independent-set crystals RJ0 Δ0
  - no equality crystal in P_n; n1 equality classification unproved; known P_n strict surplus empirical
- **Exact checks / receipts:**
  - Read root §0.5,w2 README,w4 equality theory; equality families δ_a⊗q,independent crystals; Pn exclusion contradiction; no complete classification/proof. Valid partial/empirical.
- **Proof gaps:**
  - No full equality classification; n1 RJ≥0/equality unproved; no face-only superadditivity proof; no quantitative surplus theorem.
- **Prior-art note:**
  - Phase25/26 Pod E and Pod S w4.

### E26-04 — Iteration cannot give all-n linear gap (and arbitrary-p fails even nonnegativity): even if universal RJ(p)≥ΣwRJ(p_a) held and n1 RJ≥0, recursion to point-mass leaves n1 gives only RJ(p)≥Σleaf mass·RJ(leaf)≥0, NOT c n; need positive quantitative mixing surplus per level/amortized drift. w4 face iteration: p1^m/uniform per-level surplus constant .2049999/.703599 ⇒ linear; H top-level surplus .08125121, slices leaf0; H×H per H block .081251; p2 [.114215 at level2],p2² levels{.114215,.120482,.114215}, S20² {.072373,.092199,.072373} irregular positive; arbitrary n4 random negative level surplus (e.g. rand298 Δ−.0101339). True conditional suffix laws are row-weighted Y-slices not X-slices (Phase25 obstruction); iteration arbitrary-p false and negative n2; face-only inequality unproved. No linear-gap proof; no face/global counterexample to RJ>0/TRMI/Theta. Missing quantitative face superadditivity/mixing potential/amortized surplus theorem; H zero-gap slices show simple per-level bound insufficient.

- **Pod/source:** E  |  **Verdict class:** **PROVED_FRAGMENT**  |  **Raw verdict:** VALID ITERATION OBSTRUCTION: LEAF RECURSION ONLY NONNEGATIVITY NOT LINEAR CN; H SURPLUS TOP-ONLY; ARBITRARY N4 NEGATIVE LEVELS; FACE-ONLY INEQUALITY/AMORTIZED SURPLUS UNPROVED; NO PROOF/NO FACE COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Iteration cannot give all-n linear gap (and arbitrary-p fails even nonnegativity): even if universal RJ(p)≥ΣwRJ(p_a) held and n1 RJ≥0, recursion to point-mass leaves n1 gives only RJ(p)≥Σleaf mass·RJ(leaf)≥0, NOT c n; need positive quantitative mixing surplus per level/amortized drift. w4 face iteration: p1^m/uniform per-level surplus constant .2049999/.703599 ⇒ linear; H top-level surplus .08125121, slices leaf0; H×H per H block .081251; p2 [.114215 at level2],p2² levels{.114215,.120482,.114215}, S20² {.072373,.092199,.072373} irregular positive; arbitrary n4 random negative level surplus (e.g. rand298 Δ−.0101339). True conditional suffix laws are row-weighted Y-slices not X-slices (Phase25 obstruction); iteration arbitrary-p false and negative n2; face-only inequality unproved. No linear-gap proof; no face/global counterexample to RJ>0/TRMI/Theta. Missing quantitative face superadditivity/mixing potential/amortized surplus theorem; H zero-gap slices show simple per-level bound insufficient.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md §0.6
  - runs/phase26/pod_e_entropy/members/c7-e-w4/outputs/slice_iteration.log
  - runs/phase26/pod_e_entropy/members/c7-e-w4/README.md
- **Laws checked:**
  - leaf recursion only nonnegativity not cn; H surplus only top level; irregular/potential negative arbitrary n4
  - true conditional laws Y-row-weighted not X-slices; face inequality unproved; no linear gap proof
- **Exact checks / receipts:**
  - Read root §0.6,w4 log; levels p1^m .2049999,uniform .703599,H top .081251,leaf0; arbitrary n4 negative; no linear theorem. Valid obstruction.
- **Proof gaps:**
  - No quantitative per-level mixing surplus/amortized potential; face superadditivity unproved; saturation H/HxH; no linear cn; no Theta.
- **Prior-art note:**
  - Phase25/26 Pod E w3/w4.

### S26-01 — Pod S independent confirmation/equality-exclusion: w1 own arbitrary-p evaluator finds 52/959 n2 negative Δ min−.09094932236 support5,38/494 n3 negative min−.06873338256 support5; independently verifies lead n2 Δ−.04867655767; known Pn points remain positive/surplus (H .081251,p2 .124613,uniform .703599); refutes global arbitrary-p slicing induction not RJ>0 on P_n/TRMI. w3 no equality crystal in P_n; rigorous support lower-bound residuals n2 .0091480277,n3 .0029187369 (1/α_n−T); sampled max crystals inf total residual .060054(n2),.012872(n3); single-slice equality distributions have RJ>0,D=0 but residual≥.0705(n3)/.2106(n2) not near P_n; mixtures tradeoff D vs residual; no D→0 at residual0. w4 equality independent-set proof; arbitrary p negative example saved. w2 equality crystals/equality search. w5 updated pass=true,audit_complete=true,discrepancies[] (earlier pass false stale pending outputs). No face/global counterexample; no proof; no finite-only Theta.

- **Pod/source:** S  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID INDEPENDENT VIOLATION/EQUALITY EXCLUSION: ARBITRARY-P NEGATIVE Δ 52/959 N2 MIN−.0909493,38/494 N3 MIN−.0687334; NO EQUALITY CRYSTAL IN PN RIGOROUS RESIDUAL BOUNDS .009148/.0029187; W5 PASS TRUE; NO FACE/GLOBAL COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Pod S independent confirmation/equality-exclusion: w1 own arbitrary-p evaluator finds 52/959 n2 negative Δ min−.09094932236 support5,38/494 n3 negative min−.06873338256 support5; independently verifies lead n2 Δ−.04867655767; known Pn points remain positive/surplus (H .081251,p2 .124613,uniform .703599); refutes global arbitrary-p slicing induction not RJ>0 on P_n/TRMI. w3 no equality crystal in P_n; rigorous support lower-bound residuals n2 .0091480277,n3 .0029187369 (1/α_n−T); sampled max crystals inf total residual .060054(n2),.012872(n3); single-slice equality distributions have RJ>0,D=0 but residual≥.0705(n3)/.2106(n2) not near P_n; mixtures tradeoff D vs residual; no D→0 at residual0. w4 equality independent-set proof; arbitrary p negative example saved. w2 equality crystals/equality search. w5 updated pass=true,audit_complete=true,discrepancies[] (earlier pass false stale pending outputs). No face/global counterexample; no proof; no finite-only Theta.
- **Evidence files:**
  - runs/phase26/pod_s_spectral/w1_violation_search/outputs/summary.json
  - runs/phase26/pod_s_spectral/w3_exclusion_quant/outputs/01_exclusion.json
  - runs/phase26/pod_s_spectral/w4_equality_theory/outputs/01_equality_theory.json
  - runs/phase26/pod_s_spectral/w5_phase26_audit/outputs/verify_phase26_audit.json
- **Laws checked:**
  - independent violations arbitrary p; known Pn positive
  - no equality crystal near P_n rigorous support residual lower bounds n2/n3; equality crystals excluded from Pn
- **Exact checks / receipts:**
  - Read w1 summary/w3 exclusion/w4 theory/w5 updated verify; 52/959 n2 min−.0909493,38/494 n3 min−.0687334; support residual bounds .009148/.0029187; w5 pass true; no Pn counterexample. Valid independent confirmation/exclusion.
- **Proof gaps:**
  - No face-only superadditivity/quantitative surplus proof; equality not fully classified off-face; no Pn counterexample; no Theta.
- **Prior-art note:**
  - Phase26 Pod S w1-w5.

### S26-02 — Docs/roots coverage: Pod E PHASE26_RESULTS.md present honest: universal arbitrary-p superadditivity false explicit w3 sparse n2 Δ−.08024065; w2 361/4000 negative min−.1209108; arbitrary n2 RJ negative min−.007410272; equality partial; iteration only nonnegativity even if true, face p1^m/uniform linear surplus,H top-only; face/global points still positive/surplus; no face counterexample; no proof. w1 random945/4686 n2 negative; root acknowledges w2 weighted p2 .110084 wrong/missing mass unused; exact .120482. Pod S PHASE26_RESULTS root absent at cutoff18:50:02; workers w1-w5 present; w5 updated pass=true,audit_complete=true,discrepancies[]; w3 exclusion/w4 equality/w2 crystals/w1 violations; no Pod S root but worker docs honest. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w5 pass true.

- **Pod/source:** E/S  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC/AUDIT: POD E ROOT HONEST (UNIVERSAL SUPERADDITIVITY FALSE; ARBITRARY N2 NEGATIVE; FACE POSITIVE EMPIRICAL; W2 WEIGHTED P2 BUG FLAGGED); POD S ROOT ABSENT CUTOFF; W5 PASS TRUE DISCREPANCIES[]; NO Q_H²/108/THETA OVERCLAIM  |  **Auditor:** c7-v-w4
- **Claim:** Docs/roots coverage: Pod E PHASE26_RESULTS.md present honest: universal arbitrary-p superadditivity false explicit w3 sparse n2 Δ−.08024065; w2 361/4000 negative min−.1209108; arbitrary n2 RJ negative min−.007410272; equality partial; iteration only nonnegativity even if true, face p1^m/uniform linear surplus,H top-only; face/global points still positive/surplus; no face counterexample; no proof. w1 random945/4686 n2 negative; root acknowledges w2 weighted p2 .110084 wrong/missing mass unused; exact .120482. Pod S PHASE26_RESULTS root absent at cutoff18:50:02; workers w1-w5 present; w5 updated pass=true,audit_complete=true,discrepancies[]; w3 exclusion/w4 equality/w2 crystals/w1 violations; no Pod S root but worker docs honest. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; no Theta; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w5 pass true.
- **Evidence files:**
  - runs/phase26/pod_e_entropy/PHASE26_RESULTS.md
  - runs/phase26/pod_s_spectral/w5_phase26_audit/README.md
- **Laws checked:**
  - roots Pod E present honest; Pod S root absent cutoff; w5 pass true; arbitrary-p refutation correctly separated from face positivity
  - no other pods; no Q_H²/108/Theta overclaim
- **Exact checks / receipts:**
  - Read Pod E root,w5 Pod S updated; w3/w4/w1 summaries; all consistent; no face counterexample; no cert; only E/S/V. Valid doc audit.
- **Proof gaps:**
  - No face-only superadditivity/amortized surplus proof; no RJ≥cn proof; no global-face counterexample; no Q_H²/Theta.
- **Prior-art note:**
  - Phase26 Pod E/S.

### ALL26-01 — FINAL ANSWER phase26: NO complete proof of Theta(C7) exists in audited phase26 material. Universal X-slice superadditivity RJ(p)≥ΣwRJ(p_a) REFUTED for arbitrary p: w3 sparse n2 support6 weights parent RJ.23055152,weighted slice.31079218,Δ−.08024065 (w1 independently exact parent.2305515243,weighted.3107921780); w2 361/4000 n2 negative minΔ−.1209107858175 support6, w1 n2 945/4686 negative min−.1185452358,n3 360/1250 min−.0468426138; w4 n4 rand298 Δ−.0101338993,rand297−.0083028058; Pod S w1 52/959 n2 min−.09094932236,38/494 n3 min−.06873338256. Arbitrary n2 RJ NEGATIVE: w2 min−.0074102721773 support6 EC[.9432742311,1],Λ.05587764,83/4000 negative; w3 min−.00258948/saved−.00153230 R2−.0013410; w1 n2 12 negative min−.0015726748,n3 20 min−.0087310656; w4 rand303 n4 RJ−.007172527. n1 empirical min~−2.3e−16 nonnegative (unproved). Equality partial: p=δ_a⊗q,independent crystals RJ0,Δ0; no other found; no equality crystal in P_n (Wp=m1); Pod S w3 rigorous support residual bounds n2 .0091480277,n3 .0029187369; single-slice equality residual≥.0705/.2106; no D→0 at residual0. Face/global tested points remain positive/surplus (S62 u1 .05198555,H .081251,p2 .114215,uniform .703599,p1^k .2049999,HxH .081251); no face/global counterexample. Iteration to n1 leaves only nonnegativity even if universal true, not linear cn; H top-only surplus, p1^m/uniform linear, arbitrary n4 negative; no quantitative amortized mixing potential; true conditional laws Y-row-weighted not X-slices. Pod E root present honest,w2 old weighted p2 .110084 flagged wrong/unused; Pod S root absent cutoff18:50:02; w5 updated pass=true audit complete discrepancies[]; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF OF THETA(C7); UNIVERSAL ARBITRARY-P X-SLICE SUPERADDITIVITY REFUTED (N2 EXPLICIT Δ−.08024065; W2 MINΔ−.1209108); ARBITRARY N2 RJ NEGATIVE −.007410272; EQUALITY PARTIAL/NO PN CRYSTAL (RESIDUAL BOUNDS .009148/.0029187); FACE PN POSITIVE/SURPLUS EMPIRICAL BUT NO PROOF/AMORTIZED POTENTIAL; LEAF ITERATION ONLY NONNEGATIVITY NOT LINEAR; NO Q_H² UPDATE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase26: NO complete proof of Theta(C7) exists in audited phase26 material. Universal X-slice superadditivity RJ(p)≥ΣwRJ(p_a) REFUTED for arbitrary p: w3 sparse n2 support6 weights parent RJ.23055152,weighted slice.31079218,Δ−.08024065 (w1 independently exact parent.2305515243,weighted.3107921780); w2 361/4000 n2 negative minΔ−.1209107858175 support6, w1 n2 945/4686 negative min−.1185452358,n3 360/1250 min−.0468426138; w4 n4 rand298 Δ−.0101338993,rand297−.0083028058; Pod S w1 52/959 n2 min−.09094932236,38/494 n3 min−.06873338256. Arbitrary n2 RJ NEGATIVE: w2 min−.0074102721773 support6 EC[.9432742311,1],Λ.05587764,83/4000 negative; w3 min−.00258948/saved−.00153230 R2−.0013410; w1 n2 12 negative min−.0015726748,n3 20 min−.0087310656; w4 rand303 n4 RJ−.007172527. n1 empirical min~−2.3e−16 nonnegative (unproved). Equality partial: p=δ_a⊗q,independent crystals RJ0,Δ0; no other found; no equality crystal in P_n (Wp=m1); Pod S w3 rigorous support residual bounds n2 .0091480277,n3 .0029187369; single-slice equality residual≥.0705/.2106; no D→0 at residual0. Face/global tested points remain positive/surplus (S62 u1 .05198555,H .081251,p2 .114215,uniform .703599,p1^k .2049999,HxH .081251); no face/global counterexample. Iteration to n1 leaves only nonnegativity even if universal true, not linear cn; H top-only surplus, p1^m/uniform linear, arbitrary n4 negative; no quantitative amortized mixing potential; true conditional laws Y-row-weighted not X-slices. Pod E root present honest,w2 old weighted p2 .110084 flagged wrong/unused; Pod S root absent cutoff18:50:02; w5 updated pass=true audit complete discrepancies[]; no Pod A/L/T; no Q_H² updates; carried product225/alpha[225,299] open; theta' no improvement; alpha(C7^4)=108 never upper; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta; H3/closure unchanged. No complete proof.
- **Evidence files:**
  - runs/phase26/pod_v_verify/c7-v-w4/submission.md
  - runs/phase26/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - explicit universal superadditivity counterexamples n2/n3/n4; arbitrary n2 RJ negative; face Pn positive empirical unaffected
  - equality partial/no equality crystal in Pn; leaf iteration only nonnegativity not cn; no amortized potential; no Q_H²/108/Theta
- **Exact checks / receipts:**
  - Read Pod E/S roots/workers; w3 counterexample parent.23055152 weighted.31079218 Δ−.08024065; w2 minRJ−.007410272177,w2 minΔ−.1209107858; Pod S minΔ−.09094932236 support5; face surpluses positive; w5 pass true; no proof/no face counterexample; corridor unchanged.
- **Proof gaps:**
  - No face-only superadditivity/quantitative mixing surplus/amortized potential; membership/face restriction unproved; no RJ≥cn proof; equality not fully classified; no face counterexample; no Q_H²/Theta.
- **Prior-art note:**
  - Phase22-25; phase26 Pod E/S.

### P26-UNIVERSAL-SUPERADD-FALSE — Universal X-slice superadditivity R_J(p)≥Σw_aR_J(p_a) for arbitrary p; equality; face-only tests.

- **Pod/source:** Pod E w1-w5, Pod S w1/w3/w4/w5/lead, Pod V w1/w2 + my independent evaluator  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED FOR ARBITRARY P: UNIVERSAL R_J X-SLICE SUPERADDITIVITY FALSE; MULTIPLE EXPLICIT COUNTEREXAMPLES INDEPENDENTLY REPRODUCED; RESTRICTION TO P_N/GLOBAL FACE REMAINS UNPROVED  |  **Auditor:** c7-v-w5
- **Claim:** Universal X-slice superadditivity R_J(p)≥Σw_aR_J(p_a) for arbitrary p; equality; face-only tests.
- **Laws checked:**
  - counterexamples
  - verdict
- **Exact checks / receipts:**
  - w3 sparse Δ−.080240654 parent.230551524 weighted.310792178; Dirichlet min−.051215902; my independent exact; Pod E w1 confirms
  - fresh n2 35/200 violations minΔ−.094587116; Pod E w1 independently confirms w3 exact; POD S w1/lead D values invalid evaluator artifact (missing q marginal weight rs_x/m); Pod V w1 updated convention inconsistent; not used
  - face P_n Δ positive tested only; no proof; w4/Pod V random negatives support counterexample
- **Proof gaps:**
  - universal theorem false; face-only proof missing; no amortized potential; no counterexample inside P_n found
- **Prior-art note:**
  - entropy/Taylor/conditional collision standard; internal Phase25/26
- **Notes:**
  - w3 sparse Δ−.080240654 parent.230551524 weighted.310792178; Dirichlet min−.051215902; my independent exact; Pod E w1 confirms
  - fresh n2 35/200 violations minΔ−.094587116; Pod E w1 independently confirms w3 exact; POD S w1/lead D values invalid evaluator artifact (missing q marginal weight rs_x/m); Pod V w1 updated convention inconsistent; not used
  - face P_n Δ positive tested only; no proof; w4/Pod V random negatives support counterexample

### P26-ARBITRARY-NEGATIVE-RJ — Arbitrary-p R_J≥0 and iteration to n1 leaves.

- **Pod/source:** Pod E w3/w2, Pod S w4/Pod V w1 + my independent evaluator  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID COUNTEREXAMPLE: ARBITRARY N2 P CAN HAVE NEGATIVE R_J/R2; N1 EMPIRICAL NONNEGATIVE ONLY; GLOBAL FACE REMAINS POSITIVE SAMPLED/OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Arbitrary-p R_J≥0 and iteration to n1 leaves.
- **Laws checked:**
  - counter
  - scope
- **Exact checks / receipts:**
  - VALID w3 saved arbitrary n2 p R_J -.00153229794871583,R2 -.001340994581796713,target .025182268967808136; my independent evaluator exact, Delta -.001534087594. w3 random n2 min R_J -.002589484958,18/400 negative; fresh n2 min -.000996562003. Pod V w1 updated and Pod S w4 examples convention inconsistent/invalid; not used.
  - n1 random min~−2e−16 numerical zero no negative; n2 18/400 negative in w3
  - off-face negative; no counterexample inside P_n; no proof
- **Proof gaps:**
  - n1 arbitrary positivity unproved; face/P_n superadditivity unproved; no all-n proof; no P_n counterexample
- **Prior-art note:**
  - entropy/conditional collision standard; internal Phase26
- **Notes:**
  - VALID w3 saved arbitrary n2 p R_J -.00153229794871583,R2 -.001340994581796713,target .025182268967808136; my independent evaluator exact, Delta -.001534087594. w3 random n2 min R_J -.002589484958,18/400 negative; fresh n2 min -.000996562003. Pod V w1 updated and Pod S w4 examples convention inconsistent/invalid; not used.
  - n1 random min~−2e−16 numerical zero no negative; n2 18/400 negative in w3
  - off-face negative; no counterexample inside P_n; no proof

### P26-EQUALITY-CRYSTALS — Equality characterization of superadditivity, crystal R_J=0, exclusion from P_n and quantitative residual/tradeoff.

- **Pod/source:** Pod S w2/w3/w4/w5, lead + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PROOFS/OBSERVATIONS FOR CRYSTAL EQUALITY AND P_N EXCLUSION; NONZERO-RJ EQUALITY SINGLE-SLICE FAR FROM P_N; TRADEOFF NUMERIC; NO P_N EQUALITY/PROOF OF POSITIVE SURPLUS  |  **Auditor:** c7-v-w5
- **Claim:** Equality characterization of superadditivity, crystal R_J=0, exclusion from P_n and quantitative residual/tradeoff.
- **Laws checked:**
  - proved
  - nonzero_equality
  - tradeoff
- **Exact checks / receipts:**
  - crystal R_J=R2=Rphi=Rfull=0 and Δ=0 any independent weights; verified n1/n2; single-slice δ⊗q Δ=0 RJ positive
  - rigorous P_n exclusion θ^n=|S|≤α(C7^n); α(C7²)=10<θ²11.0069157,α(C7³)=33<θ³36.5172833; r∞ bounds.009148/.0029187
  - δ⊗p1/p2/p1² residual.21056/.06347/.06347; tradeoff D returns0 only at residual.01287/.06005; no near-Pn equality/other family
- **Proof gaps:**
  - equality classification incomplete; positive-gap equality absent proof; tradeoff sampled; P_n only tested; no global proof
- **Prior-art note:**
  - independent sets/KKT/Taylor standard; internal Phase26
- **Notes:**
  - crystal R_J=R2=Rphi=Rfull=0 and Δ=0 any independent weights; verified n1/n2; single-slice δ⊗q Δ=0 RJ positive
  - rigorous P_n exclusion θ^n=|S|≤α(C7^n); α(C7²)=10<θ²11.0069157,α(C7³)=33<θ³36.5172833; r∞ bounds.009148/.0029187
  - δ⊗p1/p2/p1² residual.21056/.06347/.06347; tradeoff D returns0 only at residual.01287/.06005; no near-Pn equality/other family

### P26-ITERATION-LINEAR-GAP — Recursive slicing to 1D leaves and whether iteration yields linear c n gap; amortized surplus.

- **Pod/source:** Pod E w4/w3/w2, Pod S w4, my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID OBSTRUCTION/NEGATIVE: ITERATION GIVES AT BEST NONNEGATIVITY NOT LINEAR C N; UNIVERSAL STEP/N2 POSITIVITY FALSE ARBITRARY; NO AMORTIZED SURPLUS THEOREM; P_N/GLOBAL PROOF OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Recursive slicing to 1D leaves and whether iteration yields linear c n gap; amortized surplus.
- **Laws checked:**
  - logic
  - numeric
  - obstruction
- **Exact checks / receipts:**
  - iteration even if true gives only R_J≥weighted leaf sum≥0, not c n; leaves n1 nonzero possible
  - w4 surpluses variable H.081251/leaf0,p2.114215,uniform.703599,S62 u1 .051986; H^m .081251 per block; no amortized positive bound
  - premise false arbitrary + n2 negative; face/P_n proof absent; no P_n counterexample or c n proof
- **Proof gaps:**
  - no uniform positive per-level surplus; no amortized potential; superadditivity false arbitrary; P_n superadditivity unproved; no c n
- **Prior-art note:**
  - slicing/iteration entropy standard; internal Phase26
- **Notes:**
  - iteration even if true gives only R_J≥weighted leaf sum≥0, not c n; leaves n1 nonzero possible
  - w4 surpluses variable H.081251/leaf0,p2.114215,uniform.703599,S62 u1 .051986; H^m .081251 per block; no amortized positive bound
  - premise false arbitrary + n2 negative; face/P_n proof absent; no P_n counterexample or c n proof

### P26-CARRIED-ALPHA — carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B1/B2, c_H.

- **Pod/source:** carried Phase9/13 + my audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE/STATE; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(C7^4) record, alpha(Q_H²)=21, m4 state, theta, four entropy bounds, B1/B2, c_H.
- **Laws checked:**
  - alpha
  - bounds
  - podT
- **Exact checks / receipts:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33 carried; theta open
  - four bounds positive only on P_n/face tested; B2 valid/K2 only R2; B1 new min .1703205 no neg; c_H stands; no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; arbitrary R_J not positive; no complete proof
- **Prior-art note:**
  - Phase9/13 alpha/entropy
- **Notes:**
  - alphaC74 only[108,112] Lean114 never108 upper; alphaQH2=21; alphaC7²=10,alphaC7³=33 carried; theta open
  - four bounds positive only on P_n/face tested; B2 valid/K2 only R2; B1 new min .1703205 no neg; c_H stands; no Pod T

### P26-PRIOR-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior standard/internal; p2 weighted .120482 authoritative vs w2/w5 .110083 wrong; u1 vs window caveat; binary npys
  - counterexamples verified; equality crystals excluded P_n; iteration only nonnegativity; no P_n proof/counterexample; no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior standard/internal; p2 weighted .120482 authoritative vs w2/w5 .110083 wrong; u1 vs window caveat; binary npys
  - counterexamples verified; equality crystals excluded P_n; iteration only nonnegativity; no P_n proof/counterexample; no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (18 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_violation_search/README.md`, `pod_s_spectral/w1_violation_search/outputs/summary.json`, `pod_s_spectral/w1_violation_search/submission.md`, `pod_s_spectral/w2_equality_crystals/README.md`, `pod_s_spectral/w2_equality_crystals/submission.md`, `pod_s_spectral/w3_exclusion_quant/README.md`, `pod_s_spectral/w3_exclusion_quant/submission.md`, `pod_s_spectral/w4_equality_theory/README.md`, `pod_s_spectral/w4_equality_theory/submission.md`, `pod_s_spectral/w5_phase26_audit/README.md`, `pod_s_spectral/w5_phase26_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (0 candidate-bearing docs): _none_
- **pod_e_entropy** (25 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE26_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase25.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase25.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/outputs/03_summary.json`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase26_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase26_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase26_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (0 candidate-bearing docs): _none_

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


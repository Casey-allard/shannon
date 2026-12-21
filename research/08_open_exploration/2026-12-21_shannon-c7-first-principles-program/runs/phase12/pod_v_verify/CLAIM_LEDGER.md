# CLAIM_LEDGER — Pod V adversarial proof audit

- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.
- Generated (UTC): 2026-12-21T21:59:41+00:00; machine-readable companion: `CLAIM_LEDGER.json`.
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

Total entries: **38**. Canonical verdict classes: `OPEN`=3, `OVERCLAIM`=6, `PRIOR_ART`=2, `REFUTED`=12, `VALID_FRAGMENT`=15.

Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).

### P12-CAL-01 — Phase-12 refreshed exact calibration anchors

- **Pod/source:** V (lead harness)  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** lead
- **Claim:** Re-ran exact phase-0 harnesses in phase12 scope: alpha(C5)=2, alpha(C7)=3, alpha(C7^2)=10, alpha(C7 boxtimes C7bar)=7; C5^2 5-code; C5^4 25-code zero-conflict; G27 SRG(27,10,1,5) alpha=6 omega=3 rank_Q(I-A)=7 => 6<=Theta(G27)<=7<9=vartheta; exact 200-bit brackets sqrt5 and vartheta(C7); floor(theta^d) d<=10; exact MS-QUAD-47 refutation.
- **Evidence files:**
  - runs/phase12/pod_v_verify/lead/outputs/pod_v_harness_p12.json
  - runs/phase12/pod_v_verify/lead/outputs/check_pod_l_constants_p12.json
  - runs/phase12/pod_v_verify/lead/outputs/check_msquad47_p12.json
- **Exact checks / receipts:**
  - pod_v_harness exit 0 ALL_EXACT_SELFTESTS_PASSED; check_pod_l_constants PASS; check_msquad47 exact L3 refutation reproduced

### P12-STATE — Phase-12 starting state: CE diagonal-atom positivity refuted at exact global minimizers; true entropy gap/weak TRMI/PZ open no certified counterexample; n=2 global still uncertified; alpha(Q_H²)=21 finite; theta-tightness open; corridor unchanged

- **Pod/source:** carried Phase-11 state  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN (PHASE-12 WILDCARD TARGETS)  |  **Auditor:** lead
- **Claim:** Phase-11 consensus carried: corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954; no complete proof. CE diagonal-atom positivity target REFUTED for every c>0 at exact u1 GLOBAL minimizers: uniform p=1/7^n all n>=2 M_bin n2 -.086832451 c-.043416226,n3-.590250355 c-.196750118,n4-1.039214,n5-1.435941->-inf asymptote -.309769726; HxH n6-.213077538,H^3 n9-.671860654,H^4 n12-1.182279,Kperp n4/n5, p1^4-.022906638; CE inequality valid pointwise but negative margin; actual H-L positive (uniform n2 1.4932965,n3 2.2399448,HxH .5880693), NOT counterexample to true gap. True entropy gap H-L>=c n c>0, weak TRMI beta>0, H>=17/16L_n, H>=2/3nln7, collision ||p||^2<=m^{17/16}/qx<=m^{1/16}, PZ E2 condition OPEN/unrefuted no proof/no certified-global counterexample; all28 window candidates c>0 min .0980115451 u1 H n3; outside crystals min .0698886 s=.95,s=1 c=0. Cap-aware phi_s valid but insufficient Psi negative uniform n>=4/HxH; quadratic M_quad negative uniform/HxH; slack Delta large uniform n2 1.580128,n3 2.830194,HxH .801147; full row/neighbor structure needed. n=2 global NOT certified; exact rational strict-local KKT s=.56 m=13190812676266797/144694809804295625=.0911629981345412 support21; .58 .0922653877108960 support20; .60 m143104/1534511=.09325707016762995 support20; exact p>0,residual0,positive slacks,tangent Hessian min eig .124271482/.109743941/.096264535>0; m2<m1^2 strictly s>u1. K1 lower .091080363(.56 float),.091954596(.58 float),.092765173(.60 exact rational prior); gaps8.2635e-5/3.1079e-4/4.9190e-4; DNN SCS/CLARABEL floats disagree ~1e-6; w5/w4 rational DNN m_rat=.0908519569864053 rigorous weak all-window lower (N>=0 exact min0,P Gram PSD,identity exact,Wint24x49 rank24) but 1.53e-8 below theta^-2 and >=.000311 below .56 candidate; weak not global optimum. n2 max-atom exact p_x<=theta^-2=.0908519722822, fill H>=2.401648939>L2 by.003125 but <17/16L2 gap.14678 and floor. Pod A w1 JSON residual/tangent bugs caught/corrected. Carried exact finite alpha(Q_H^2)=21 (four independent kInfeasible runs; alpha(G')=20; no22-set); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only; NO Theta(C7) bound. H3 route dead/universal C open/Paley13 lower C>=1.444393; G_p p>=.1238182 proved rest open; Q~ remaining5 hard E77_6,13,16,28,F567 numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open; stationary theorem. Phase-12 focus: audit wildcard Fourier-width n=3, m=4 quotient theta/alpha, Gibbs variational dual, n2 interval B&B.
- **Evidence files:**
  - runs/phase11/pod_v_verify/PHASE11_VERIFICATION.md
  - WILDCARD_IDEAS_2026-12-21.md
- **Proof gaps:**
  - No complete proof of Theta(C7); Phase-11 open obligations carried; wildcard proposals untested

### P12-RESULT-FOURIER — Phase 12 wildcard Fourier-width lemma/quartic lower bound REFUTED for every n>=1 at exact u1 global minimizers p1,p2,p1^3,p1 tensor p2 and tensor powers; Rényi-2 uncertainty and true collision bound hold; collision/entropy floor OPEN no counterexample; no Theta(C7) bound

- **Pod/source:** E/A/V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED WILDCARD LEMMA/LOWER QUARTIC FOR ALL N>=1 (EXACT U1 GLOBAL P1,P2,P1³,P1 TENSOR P2,POWERS) + VALID EQUIVALENCE/RÉNYI-UNCERTAINTY/ONE-WAY IMPLICATION + OPEN TRUE COLLISION/ENTROPY FLOOR NO CERTIFIED COUNTEREXAMPLE; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-12 Fourier-width wildcard audited (w1,w2,w5; Pod E/A): for p in P_n=kerR_n cap Delta at s=u1, q_xi=|Fp(xi)|^2/||Fp||_2^2, H2(q)=−ln sum q^2; lemma claims H2(q)<= (n/3) ln7 for every nonnegative p in P_n (equiv lower quartic sum|p_hat|^4 >= 7^{5n/3} ||p||_2^4). Lemma/quartic lower bound REFUTED for every n>=1: exact u1 global minimizers p1 n1 H2(q)=.78615230 > target .64863672 (excess +.13752; sum q^2=.45559442; H2(p)=1.465983; collision norm^2=.230851<=.273276 pass); p2 n2 nonlinear vertex support21 H2(q)=1.80688767 > target1.29727343 (+.50961; sumq²=.16416428; H2p=2.761876; norm²=.063173<=.074680 pass); p1² n2 H2q=1.57230459>1.29727343; p1³ n3 support125 H2q=2.35845689>ln7=1.94591015 (+.41255; sumq²=.09456604; H2p=4.397948; norm²=.0123026<=.020408 pass); p1 tensor p2 n3 support105 H2q=2.59303997>ln7 (+.64713; sumq²=.07479233; H2p=4.227859; norm²=.0145836<=.020408 pass); p2² n4 H2q=3.61377534>2.59454687; p1^4 n4 3.14460919>. Tensor p1^{tensor n} is exact u1 global for every n, H2q=n*.78615230>n*.64863672, sumq²=.45559442^n vs 7^{-n/3} ratio .87152077^n→0; p2^{tensor m} worse; thus no n survives. Membership verified: max forbidden Fourier |Fp(xi)| on B^n\{0} <=8.8e-17 (p2 stored rounding<=2e-15), max|W^tensor n p−theta^{-n}1|<=2.8e-16; p1,p2,p1³,p1 tensor p2 are extreme rays of cone C3 (support ranks incl0=T:5,21,125,105; rank B^n\{0}=T−1:4,20,124,104) and already violate, so no all-pass extreme-ray enumeration exists. Pod E w2 136 n3 points =56 hyperplane cosets (pass equality H2q=ln7) +80 random HiGHS LP vertices all fail max H2q=2.92312809; w4 70 unique random-objective LP vertices all fail max2.98210298 (sumq²=.05068613,R4=.3548029,norm²=.01361386<=1/49); with150 random mixtures74/220 fail; nonexhaustive. Pod A w3 stored n3 LP vertex support125 constraint residual~5e-12; w5 recompute from saved vector R=.37220079224<1,H2q=2.934231955>ln7,H2p=4.320675382>(2/3)*3ln7=3.891820298,sum H2=7.254907337>=ln343=5.837730447; 120/120 random LP vertices R in[.3722,.4973]<1;56 cosets R=1 equality; uniform R=7; mixtures>=4.93; earlier w3 .4246/2.8025 stale vs current vector, root notes. Rényi-2 uncertainty H2(p)+H2(q)>=n ln7 holds at all points (p1 2.252135>=ln7;p2 4.568763>=2ln7;p1³6.756405>=3ln7;p1 tensor p2 6.820899>=3ln7;H equality). Equivalence: H2(q)=−ln(||Fp||_4^4/(7^{2n}||p||_2^4)); H2p+H2q=ln(7^{2n}||p||_2^4/||Fp||_4^4); Fourier-width H2q<=(n/3)ln7 <=> lower quartic sum|Fp|^4>=7^{5n/3}||p||_2^4; one-way Fourier-width=>collision ||p||_2²<=7^{-2n/3} valid but hypothesis false. True collision bound passes at all these points and is NOT refuted. Correct Rényi-2 upper quartic is sum|p_hat|^4<=N||p||_2² (root Pod E wrote N||p||_2^4 WRONG). No q-only linear width can imply collision: H2q<=C n => H2p>=(ln7−C)n needs C<=ln7/3=.648637 but p1^{tensor n} forces C>=.7861523 (p2>=.903444); best bound1.159758n<1.297273n; q additive only on tensor products, H2(q) not convex. FOURIER-WIDTH ROUTE DEAD; true collision ||p||²<=7^{-2n/3}/entropy floor H>=2/3nln7/weak TRMI/entropy gap remain OPEN/unrefuted, no proof/no certified-global counterexample. Carried exact finite alpha(Q_H²)=21; theta(Q)=5.216754752740535 open; theta-tightness OPEN; no Theta(C7) bound; corridor unchanged 3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954. NO complete proof.
- **Evidence files:**
  - runs/phase12/pod_e_entropy/PHASE12_RESULTS.md
  - runs/phase12/pod_v_verify/c7-v-w1/submission.json
  - runs/phase12/pod_v_verify/c7-v-w2/submission.json
  - runs/phase12/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1 exact/Decimal audit p1 H2q .78615230 vs target .64863672; p2 1.80688767 vs1.29727343; p1³2.35845689 vs ln7; p1 tensor p2 2.59303997; tensor p1^tensor n excess linear; collision passes all
  - Rényi uncertainty sums hold; extreme ray ranks T−1/T; LP census all random vertices fail, cosets equality; Pod A w5 recompute R=.37220079,H2q2.934232
- **Proof gaps:**
  - Fourier-width sufficient hypothesis false all n; true collision/entropy floor remains unproved no certified-global counterexample; no q-only linear width can imply collision; no Theta(C7) bound

### P12-RESULT-GIBBS — Phase 12 Gibbs variational dual with local potentials is an UPPER bound on entropy, not a lower-bound certificate; wildcard maximize/ln49 squeeze direction REFUTED; numerics all D>ln49 no counterexample/no proof

- **Pod/source:** A/V audit  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED LOGIC/DIRECTION FOR LOWER-BOUND CERTIFICATE (GIBBS DUAL IS UPPER BOUND; MAXIMIZE/SQUEEZE WRONG) + VALID NEGATIVE NUMERICS ALL D>LN49 NO COUNTEREXAMPLE/NO PROOF; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-12 Gibbs variational wildcard audited (w1,w2,w4,w5; Pod A): for any potential f and q_f∝e^{-f}, D_f(p)=E_p[f]+log Z_f=H(p)+KL(p||q_f)>=H(p), equality at f=−log p (constant offset). Hence U_min(f)=log Z_f+min_{p in P_n}E_p[f]=min_p D_f(p)>=minH: an UPPER bound on minimum entropy. If explicit D_f(p)<ln49 then some p has H(p)<=D_f(p)<ln49 (counterexample); if U_min(f)>=ln49 it gives NO lower certificate. Maximizing over f/inner max only loosens upper envelope; wrong direction for proving lower bound. Even inf over all f U=minH, but restricting to local F raises U; inf_F U=ln49 only gives minH<=ln49 (already known pH), NOT squeeze minH=ln49. Pod A w1 README/w5 state correctly; Pod A PHASE12_RESULTS sec1 lines73-75/STATUS still repeat false ln49 squeeze sentence—must remove. Pod A w1 numerical test n3 u1 inner LP over P3 HiGHS alternating p-LP/f-L-BFGS: best D translation-invariant/labeled local 1-body 4.582913354; 2-body 4.710718805; TI1+2 4.622709863; full local1+2 (non-TI) 4.573196464; all strictly >ln49=3.891820298. n2 sanity best3.00189–3.47355 >floor2.594546865. At global hyperplane pH n3 support49 H=ln49 every local class incl full12 gives D=ln343=5.8377304472 gap ln7=1.94591 (f=0 numerically optimal): finite-range local potentials far from tight on pH; nonlocal/global constraints required. Full local tight on sparse nonlinear p2(.56) D=H2.82645729 and p2 tensor p1 D=H4.354095; TI tight on p1³ H4.582913; no local class tight on pH. No D<ln49 found; alternating nonconvex/local search not global-inf proof; direction prevents lower cert. Naming caveat w1 'ti1' is site-dependent independent one-body (n x6 features) not shared translation-invariant phi; ti2/ti12 mix; numerics unaffected. Gibbs route CANNOT prove entropy floor; only counterexample search/upper-envelope gap. True collision/entropy floor/weak TRMI remain OPEN/unrefuted no proof/no certified counterexample; carried alpha(Q_H²)=21 finite; no Theta(C7) bound; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_v_verify/c7-v-w2/submission.json
  - runs/phase12/pod_v_verify/c7-v-w4/submission.json
  - runs/phase12/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w5 D_f=H+KL>=H upper bound; U_min>=minH; explicit D<target only counterexample; U>=target no lower cert; best D n3 4.573196464/4.582913354/4.622709863/4.710718805 >ln49; pH D=ln343 gap ln7; n2>floor; no D<target found
- **Proof gaps:**
  - Gibbs local/variational dual cannot certify lower entropy floor in principle; no counterexample found numerically; true entropy gap/TRMI open

### P12-RESULT-M4QUOT — Phase 12 m=4 theta-tight quotient graphs: actual 8 line orbits, SIX theta-tight (five theta'-tight) not five; exact alpha only non-tight type0=10, tight six alpha intervals [14,17]/[15,17]; alpha(Q_H^2)<=299 no >=300; theta-tightness open; new lift105 rate3.201<carried lower; no Theta(C7) bound

- **Pod/source:** S/L/V audit  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** SUPERSEDED ALPHA INTERVALS BY P12-W3-FINAL AS CORRECTED BY P12-CORR-ALPHA108 (ONLY (1,1,2,3) EXACT15; (1,1,1,2),(1,1,1,3) [15,16]; (0,1,2,3),(1,1,2,2),(0,1,1,2) [14,16]; NON-TIGHT (0,1,1,3) [14,16], TYPE0 EXACT10; Α(C7^4)=108 OVERCLAIM RETRACTED) + VALID EIGHT ORBITS/SIX THETA-TIGHT NOT FIVE; Α(Q_H²)≤299; THETA-TIGHTNESS OPEN; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-12 m=4 independent-line quotients audited (w1,w2,w3,w4,w5; Pod S w2/Pod L workers): lines H<=F7^4 with no nonzero multiple in D4={0,±1}^4; Q_H=C7^{tensor 4}/H 343-vertex Cayley graph. 400 lines, 360 admissible, 40 hit D4; 8 signed-permutation orbits sizes[24,32,32,32,48,48,48,96] (w5; Pod S agrees). CORRECTION to wildcard 'five theta-tight': there are EIGHT orbits; SIX Lovasz theta-tight reps (theta=theta(C7)^4/7=17.307456172184565): (0,1,1,2) deg68, (0,1,2,3) deg80, (1,1,1,2) deg72, (1,1,1,3) deg78, (1,1,2,2) deg76, (1,1,2,3) deg80; FIVE Schrijver theta'-tight = same excluding (0,1,1,2) (its theta'=17.180196128); two genuinely theta non-tight: (0,0,1,2) theta=theta'=11.006915699 deg62 (=theta(C7)^2), (0,1,1,3) theta=16.576864043 deg74 theta'=15.367024989. Earlier lead/wildcard five count is theta' count; lead values 17.180196128/15.367024989 exactly theta' for (0,1,1,2)/(0,1,1,3); theta/theta' mixup plus earlier asymmetric LP missing sin constraints; theta values are numerical LP matching theta^4/7 to ~1e-13 (dual gaps<=3.2e-13, min eig>=-4.7e-17), NOT exact rational/algebraic certificates. Equality implication verified (w1,w2,w4,w5): for H with H cap D4={0}, coset lift allows lexicographic code; alpha^H(C7^{4n})=7^n alpha(Q_H^n), Θ(C7)^4>=7Θ(Q_H), hence Θ(Q_H)<=Θ(C7)^4/7<=theta(C7)^4/7=theta(Q_H) for six theta-tight H. Therefore for ANY ONE of the six theta-tight quotients, Θ(Q_H)=theta(Q_H) would imply Θ(C7)=theta(C7); contrapositive Θ(C7)<theta(C7)=>all six strict; sufficient one-way equality route not necessary; theta(Q_H) tight numerically but Θ(Q_H)=theta(Q_H) OPEN for all six; non-tight reps cannot force equality. ALPHA: explicit verified independent sets (greedy/ILS) (0,1,1,2)>=14,(0,1,2,3)>=14,(1,1,1,2)>=15,(1,1,1,3)>=15,(1,1,2,2)>=14,(1,1,2,3)>=15; upper for all six alpha<=floor(theta)=17; thus alpha in [14,17] for 0112,0123,1122 and [15,17] for 1112,1113,1123; exact alpha NOT certified for six theta-tight. HiGHS MILP time-limit no optimal status: (0,1,2,3) incumbent14 dual bound19 gap.357; (1,1,1,2) incumbent15 dual19 gap.2667; others incomplete; no independent set>=16 found in those searches; w5 independently verified ILS sets size15 for (1,1,1,2) deg72 and (1,1,2,3) deg80, size14 others. ONLY exact alpha: non-theta-tight type0 (0,0,1,2) rep equivalent to [1,0,0,4] Pod L w1 orbit7: own MILP kOptimal nodes1 time0.30s alpha=10 (w1; Pod L w4 HiGHS kOptimal1.3s matches; witness10 independent). No exact alpha for six theta-tight. ALPHA(Q_H²): theta(Q_H²)=theta(Q_H)²=299.548039152089, so alpha(Q_H²)<=299 (integer floor); memo target alpha(Q_H²)>=300 would contradict theta if theta correct; product baseline 14²=196 or15²=225; no new Q_H² construction beyond products, no independent set in Q_H² (117649 vertices) computed; thresholds alpha(Q_H²)>=260 would beat certified C7 lower via quotient ((B^4/7)^2~259.603), >=290 gives sqrt>=17.0294 close to theta(Q_H)=17.307456; no obstruction to theta-tightness found; Θ(Q_H)=theta(Q_H) OPEN all six; no finite-only Θ(C7) claim. New finite lower: Pod L w5 verified independent sets size15 in (1,1,1,2)(S72) and (1,1,2,3)(S80) lift to105 words in C7^4 verified, rate105^{1/4}=3.2010858729436795; other tested types14 lift98 rate3.146346; Pod L w1 ILS also15 multiple types; all BELOW carried certified lower3.2588407547461085; no corridor movement. Inertia/Cvetkovic/Hoffman bounds weak 53-129 vs theta17; fractional clique cover343/alpha>=20.18; exact alpha open. 400 lines/360 admissible/8 orbits verified; degrees/edges/spectra/inertia/nonisomorphism. Carried alpha(Q_H²)=21 finite only; no Theta(C7) bound; corridor unchanged. NO complete proof. [ADDENDUM P12-W3-FINAL: alpha intervals [14,17]/[15,17] above superseded; CORRECTED: w3 own MILP kOptimal α=15 for (1,1,2,3) explicit15; (1,1,1,2),(1,1,1,3) only α≥15 verified sets, upper via retained α(C7^4)≤112 gives ≤16 (θ ≤17), so [15,16] NOT exact15; (0,1,2,3),(1,1,2,2),(0,1,1,2) verified14 sets only [14,16]; non-tight (0,1,1,3) [14,16]; type0 exact10. α(C7^4)=108 is NOT exact (authority only108≤α≤112, Lean114); w3's upper15 via108 RETRACTED. See P12-CORR-ALPHA108/P12-W3-FINAL.]
- **Evidence files:**
  - runs/phase12/pod_s_spectral/PHASE12_RESULTS.md
  - runs/phase12/pod_v_verify/c7-v-w1/submission.json
  - runs/phase12/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w5 Aut lines400 admissible360,8 orbits; six theta-tight values17.307456172, five theta' tight, type0 alpha10 kOptimal own; verified ILS independent witnesses14/15; lifted105 rate3.201085873; alpha(Q_H²)<=299
  - Pod S w2 theta LP primal/dual residuals<=3.2e-13; w5 confirms six tight; Pod L w4 type0 alpha10 kOptimal1.3s
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) OPEN for all six theta-tight; exact alpha tight six open [14,17]/[15,17]; alpha(Q_H²) only <=299 and product baseline196/225, no Q² independent set computed; theta values numerical LP not exact; no Theta(C7) bound

### P12-RESULT-N2BNB — Phase 12 n=2 rational interval B&B: per-box exact Fraction bound valid but reported certified global LB=1/16=.0625 INVALID (max-seen vs min-open-leaf aggregation bug); true global LB from run is 0.0; no closure; n2 global still OPEN; Phase11 all-window rational lower .0908519569864053 remains valid

- **Pod/source:** A/V audit  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID PER-BOX RATIONAL RELAXATION/METHOD + MAJOR CORRECTION/OVERCLAIM: REPORTED GLOBAL LB=1/16=.0625 INVALID (TRUE MIN-OPEN-LEAF LB=0.0); NO CLOSURE; N2 GLOBAL OPEN NO CERTIFIED COUNTEREXAMPLE; PHASE11 ALL-WINDOW RATIONAL LOWER .0908519569864053 REMAINS VALID; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Phase-12 proof-carrying n=2 interval B&B audited (w1,w2,w4,w5; Pod A): per-box relaxation VALID exact rational: for rational box [l,u], M=W_s tensor W_s entrywise nonnegative; p=l+d, 0<=d<=w=u−l, sum d=R=1−sum l; q(p)=l^T M l+2 d^T M l+d^T M d>=l^T M l+2 min (Ml)^T d; inner min exact rational fractional knapsack (sort rational costs, fill capacities); exact midpoint splits cover; pruning lb>=mstar valid. Fractions only no rounding. HOWEVER reported certified_global_LB=1/16=.0625 and gaps .028663/.029765/.030757 are INVALID/OVERCLAIM: w4 exact copy of w2 bnb_n2.py with diagnostics same60-node budget: at s=.56/.58/.60 nodes60 open_boxes12 min_open_heap_LB=0.0 max_seen_LB=.0625 reported certified_global_LB=.0625. w2 code sets certified=max LB ever seen among generated boxes (if float(lb)>float(certified): certified=lb); for incomplete tree valid global LB is MIN over open leaves; open boxes with LB0 remain, so tree has NOT raised global LB above initial root0; true rigorous global LB from this run is 0.0. w5 phase12_verification bound_validity/README statement LB1/16 valid/certified update can only understate false and missed; w2 README/JSON/root §0/§3 repeat; must retract/correct .0625 and gaps .028663/.029765/.030757; w2 README open_boxes61 stale vs JSON12. Overall conclusion 'no finite certificate/naive monotone box B&B too weak' remains TRUE and stronger (zero LB improvement). Separate Phase11 w5 exact rational all-window lower m2(s)>=m_rat=.0908519569864053 (w4 independently verified N>=0/Gram/identity) remains valid, NOT from this B&B. n2 global OPEN: exact rational strict-local KKT candidates s=.56 m=13190812676266797/144694809804295625=.0911629981345412; .58=.0922653877108960; .60=.09325707016762995; K1 lower .091080363(.56 float),.091954596(.58 float),.092765173(.60 exact rational prior); gaps8.26e-5/3.11e-4/4.92e-4; DNN floats disagree ~1e-6; no K2/exact interval global cert; no certified counterexample. n2 finite closure logically possible but naive box impractical49 dims; needs alphaBB/interval Hessian/rational K1-K2+support orbit. No Theta(C7) bound; carried alpha(Q_H²)=21 finite; corridor unchanged. NO complete proof.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_v_verify/c7-v-w4/submission.json
  - runs/phase12/pod_v_verify/c7-v-w2/submission.json
- **Exact checks / receipts:**
  - w4 exact copy diagnostics: nodes60 open_boxes12 min_open_heap_LB=0.0 max_seen_LB=.0625 reported certified_global_LB=.0625 at s=.56/.58/.60; code certified=max seen; true global LB=min open leaves=0.0
  - per-box Fraction relaxation valid; Phase11 all-window LB m_rat=.0908519569864053 remains valid; K1 gaps; no global cert
- **Proof gaps:**
  - B&B reported LB1/16 invalid; true global LB0; no finite closure; n2 global OPEN; K1 gaps; no certified counterexample; no Theta(C7) bound

### P12-W1-REPRO — w1 phase12 final: Fourier-width refuted all n, m=4 quotient/alpha audit, Gibbs direction wrong, n2 B&B no global cert; hash manifest

- **Pod/source:** V (w1 exact audit harness)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID_FRAGMENT (FOURIER-WIDTH REFUTED ALL N; M4 SIX THETA-TIGHT/ALPHA AUDIT; GIBBS DIRECTION WRONG; N2 B&B NO GLOBAL CERT) ; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** c7-v-w1 phase12 final: 89 files; ALL_PHASE12_SELFTESTS_PASSED, PHASE12_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK; manifest sha256 8a5c7eb0868293b2a1715c7a7444eae1738be1067ae5093df25fa9e17630c0f4 (85 files; mismatches[]). Answer NO complete proof of Theta(C7); no equality/strict asymptotic; corridor unchanged. Fourier-width route refuted n=1,2,3 and all n by tensor powers; own audit_fourier_width_phase12.py: p1 n1 H2q=.78615230>target.64863672; p2 n2 1.80688767>1.29727343; p1³ n3 2.35845689>ln7; p1 tensor p2 2.59303997; p1^tensor n excess linear; quartic fails; Rényi-2 sums hold; true collision passes/unrefuted; membership forbidden Fourier max<=8.8e-17,W p−theta^{-n}1<=2.8e-16; extreme-ray ranks p1,p2,p1³,p1 tensor p2 =T−1; violated so no all-pass enumeration. Pod E w1-w4/Pod A w3 independently confirm. m=4 quotients own audit:360 independent lines in8 orbits; theta Lovasz tight SIX incl deg68 (0,1,1,2)=17.307456172; Schrijver theta' tight FIVE; own theta_delsarte=theta'; target theta(C7)^4/7=17.3074561722. Exact alpha only non-theta-tight type0 [0,0,1,2]=[1,0,0,4] own MILP kOptimal nodes1 time0.30s alpha=10 witness10; matches Pod L w4. Theta-tight only lower bounds own verified ILS size15(deg78),15(deg80),14(deg80),14(deg76),15(deg72); MILPs time-limit dual~19 no exact alpha. Best verified lift m=15 size105 rate105^{1/4}=3.2010858729<carried lower3.2588407547; no Theta improvement; no claim Theta(Q_H)=theta. Gibbs variational dual direction WRONG for floor: D_f=H+KL>=H upper bound; local potentials cannot give lower certificate; Pod A best local D n3 4.5829/4.7107/4.6227/4.5732>ln49; n2 3.0-3.47>2.5945; no counterexample/no proof. n2 rational interval B&B Pod A/V w4: no global cert; reported LB1/16 invalid per w4 (true0) [w1 message said 60 nodes LB1/16 weak; w4/w5 corrected aggregation bug; trust w4/[P12-RESULT-N2BNB]]. Carried CE uniform positivity refuted Phase11; exact alpha(Q_H²)=21 carried; no new proof/counterexample for positive uniform weakTRMI/entropy floor; conditional intervals consistent; boundary beta<=.093411091947; linear-K ratio>=.0817265571; no complete proof. Receipts outputs/fourier_width_phase12_audit.json,m4_phase12_audit.json,weak_trmi_*.json,phase12_claim_audit.json,hashes.json. No complete proof.
- **Evidence files:**
  - runs/phase12/pod_v_verify/c7-v-w1/submission.json
  - runs/phase12/pod_v_verify/c7-v-w1/README.md
  - runs/phase12/pod_v_verify/c7-v-w1/outputs/hashes.json
- **Exact checks / receipts:**
  - selftests PASS; hash8a5c7eb0...85 files; Fourier p1/p2/p1³/p1 tensor p2 fail; collision passes; m4 six theta-tight/five theta' tight; type0 alpha10 own MILP kOptimal; lift105 rate3.201; no Theta bound

### P12-CORR-REGISTER — Phase-12 corrections register

- **Pod/source:** V (phase12 corrections register)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** CORRECTED/OPEN (FOURIER-WIDTH REFUTED ALL N; GIBBS DUAL UPPER-BOUND WRONG DIRECTION; M4 EIGHT ORBITS/SIX THETA-TIGHT NOT FIVE, THETA-TIGHTNESS AND ALPHA INTERVALS OPEN; B&B GLOBAL LB1/16 INVALID TRUE0; NO SOLUTION/NO THETA(C7) BOUND)  |  **Auditor:** lead
- **Claim:** (a) FOURIER-WIDTH wildcard lemma H2(q)<=(n/3)ln7/lower quartic sum|Fp|^4>=7^{5n/3}||p||_2^4 REFUTED for every n>=1 at exact u1 global minimizers p1(n1 H2q .78615230>target .64863672), p2(n2 1.80688767>1.29727343), p1^3(n3 2.35845689>ln7=1.94591015), p1 tensor p2(n3 2.59303997>ln7), tensor p1^{tensor n} excess linear; p2^tensor m worse. Rényi-2 uncertainty and true collision bound hold at them; collision/entropy floor NOT refuted, remain OPEN. Correct upper quartic Rényi-2 is sum|p_hat|^4<=N||p||_2² (Pod E root wrote N||p||_2^4 WRONG). Pod A w3 vector metadata stale .4246/2.8025 vs current recompute R=.372200792,H2q2.934231955,H2p4.320675382; root uses recompute; 120/120 random LP vertices R<1; 56 cosets equality. No q-only linear width can imply collision: C<=ln7/3=.648637 needed but p1^tensor n forces C>=.7861523; best1.159758n<1.297273n. Pod E root p1 target typo .396850 vs correct .273276 minor. Fourier-width route dead; no Theta bound.
(b) GIBBS VARIATIONAL DUAL wrong direction: D_f=E_p f+ln Z=H+KL(p||q_f)>=H is UPPER bound on entropy. U_min(f)=ln Z+min_P E_p f>=minH; explicit D<ln49 only counterexample; U>=ln49 NO lower certificate; maximizing f/inner max invalid; inf_F U=ln49 only gives minH<=ln49 already pH, NOT squeeze minH=ln49. Pod A w1 README/w5 correct; Pod A root PHASE12_RESULTS sec1 lines73-75 and STATUS still repeat false squeeze sentence—must remove. Numerics n3 best D 4.573196464-4.710718805 all>ln49; pH every local class D=ln343=5.837730447 gap ln7; n2 3.0-3.47>2.594547; no D<target/no counterexample/no proof. w1 ti1 naming site-dependent independent one-body not shared TI; numerics unaffected.
(c) M=4 QUOTIENTS: wildcard/lead five theta-tight WRONG; actual EIGHT line orbits; SIX Lovasz theta-tight reps (0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3) theta=theta(C7)^4/7=17.307456172184565; FIVE Schrijver theta'-tight excluding (0,1,1,2) theta'=17.180196128; non-tight (0,0,1,2) theta=theta'=11.006915699; (0,1,1,3) theta=16.576864043 theta'=15.367024989; Pod L w1 rep orbit5 value15.367024989 is theta' mislabeled. theta values numeric LP to ~1e-13 not exact rational/algebraic cert. Equality implication verified: alpha^H(C7^{4n})=7^n alpha(Q_H^n), Θ(Q_H)<=Θ(C7)^4/7<=theta(C7)^4/7=theta(Q_H); any ONE of six tight Θ(Q_H)=theta(Q_H)=>Θ(C7)=theta; OPEN all six. Exact alpha only non-tight type0=10 (own MILP kOptimal; Pod L w4 1.3s); tight six alpha in [14,17] for 0112,0123,1122 and [15,17] for 1112,1113,1123; verified ILS witnesses14/15; MILP time-limit incumbent14/15 dual19 no optimal; no independent set>=16 found; Pod S w3/Pod L w5 alpha searches analyzed only five reps missing tight(0,1,1,2); theta(Q_H²)=theta²=299.548039152 => alpha(Q_H²)<=299 (300 impossible if theta correct); product baseline196/225; no Q² independent set computed; thresholds260 beats carried lower,290 close; theta-tightness OPEN. New finite lower size105 rate3.201085873<carried3.258840745 no corridor movement.
(d) N=2 B&B: per-box exact Fraction bound valid; reported certified global LB=1/16=.0625 and gaps .028663/.029765/.030757 INVALID/OVERCLAIM. w2 code certified=max LB ever seen; w4 exact copy diagnostics at60 nodes open_boxes12 min_open_heap_LB=0.0 max_seen_LB=.0625 reported=.0625 at all s; valid global LB for incomplete tree is MIN over open leaves=0.0 (no improvement over root0). w2 README/JSON/w5 phase12_verification/root §0/§3 must retract; w5 missed aggregation bug; README open_boxes61 stale vs JSON12. Overall 'naive box B&B too weak/no finite cert' remains true stronger. Phase11 rational all-window lower m_rat=.0908519569864053 remains valid separately. n2 global OPEN; K1 gaps8.26e-5/3.11e-4/4.92e-4; no certified counterexample.
(e) CARRIED alpha(Q_H²)=21 exact finite (four independent kInfeasible runs; alpha(G')=20; no22-set); theta(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below theta(Q); one-way implication only; NO Theta(C7) bound/corridor movement (3.2588407547461085<=Theta(C7)<=vartheta(C7)=3.3176672073940954). H3 route dead/universal C open/Paley13 lower; G_p p>=.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. Pod E/A/S roots complete (PHASE12_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER); Pod L phase12 root docs absent at final poll (members only); Pod T phase12 absent; w1/w2/w4/w5 submissions present; w3 submission absent at final ledger build (m4 audit covered via w1/w5/Pod S root); binary hygiene flags: Pod S w3 wrote .npy binary outputs A_*.npy/ind_*.npy, Pod L compiled .bin aut_d4.bin/qgraph_m4.bin in member dirs (not used as proof); no Pod V pycache. NO complete proof. [ADDENDUM w3 FINAL: alpha intervals corrected as above, not all five/six exact; retained α(C7⁴)=108 prior input (not re-audited by w3) supplies upper15 via 7m<=108. PERIOD-7 DIAGNOSTIC in wildcard is NOT REPRODUCED under natural quotient: unique translation period subgroup of exact21-set g=(1,0,5,6) order7; Q'=Q_H²/<g> 343 vertices connection image S0xS0\{0} has312 distinct cosets zero not in S' symmetric regular degree312 edges53508; α(Q')=3 exact verified (independent HiGHS MILP 343 binary vars kOptimal3 ~12s witness[12,256,342] independent; 21-set decomposes into3 cosets); lifting arithmetic valid θ(Q_H)²/7=3.88779002146 ⇒ Θ(Q')≤3.887790; BUT independent Delsarte θ LP on natural quotient gives θ(Q')=3.3176672073941633, NOT wildcard6.168585526; θ=3.317667<lifting bound so no negative theta-tightness obstruction follows; wildcard value6.168585526 unreproduced/refuted under natural definition, either different graph or error; no Pod L/S file computed it. Pod S w4 02_theta_lp erroneous huge values rejected. w3 submission now present (5 candidates); ledger 37.]
- **Evidence files:**
  - runs/phase12/pod_e_entropy/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_s_spectral/PHASE12_RESULTS.md
  - runs/phase12/pod_v_verify/c7-v-w1/submission.json
  - runs/phase12/pod_v_verify/c7-v-w2/submission.json
  - runs/phase12/pod_v_verify/c7-v-w4/submission.json
  - runs/phase12/pod_v_verify/c7-v-w5/submission.json
- **Exact checks / receipts:**
  - w1/w2/w5 Fourier p1/p2/p1³/p1 tensor p2 exact values and tensor; Rényi sums hold; m4 six tight/five theta' tight; w4 exact B&B copy min_open_heap_LB0.0; K1; roots

### P12-W3-FINAL — w3 phase12 final: m=4 SIX θ-tight/eight orbits confirmed; exact α=15 for three tight reps via own MILP and retained α(C7⁴)=108; [14,15] for remaining four reps; period-7 natural quotient θ=3.317667 not wildcard 6.168585526, α=3 exact, no θ-tightness obstruction

- **Pod/source:** V (w3 m=4/period-7 audit)  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** CORRECTED/PARTIAL FRAGMENT (EIGHT ORBITS/SIX THETA-TIGHT; ONLY (1,1,2,3) EXACT ALPHA=15 VIA OWN KOPTIMAL; (1,1,1,2),(1,1,1,3) [15,16]; (0,1,2,3),(1,1,2,2),(0,1,1,2) [14,16]; NON-TIGHT (0,1,1,3) [14,16], TYPE0 EXACT10; Α(C7⁴)=108 OVERCLAIM RETRACTED; PERIOD-7 NATURAL QUOTIENT THETA=3.317667 NOT6.168585526, ALPHA=3 EXACT, NO THETA-TIGHTNESS OBSTRUCTION; THETA VALUES NUMERIC LP) + OPEN THETA-TIGHTNESS ETC; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** w3 phase12 final (submission5 candidates+8 errata): NO complete proof; corridor unchanged; theta(Q_H)=theta(Q_H) tight m4 OPEN; only one-way Θ(Q_H)=θ(Q_H)=>Θ(C7)=θ(C7); exact α(Q_H²)=21 phase9 finite only. M4 QUOTIENTS: 400 projective lines,360 independent H∩D4={0},40 hit; signed coordinate perms order384 EIGHT orbits sizes24,32,32,32,48,48,48,96 reps (0,0,1,2),(0,1,1,2),(0,1,1,3),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3); independent enumeration. Q_H=Cay(F7^4/H,S),343 vertices,S=π(D4\{0}) DISTINCT cosets; π NOT injective on D4 generally (v−w∈H possible), degrees vary62,68,72,74,76,78,80,80; edges10633,11662,12691,13720,12348,13377,13034,13720; simple symmetric connected Cayley; H∩D4={0} prevents loops not π-injectivity. θ(C7)^4/7=17.307456172184565. Delsarte θ LP SIX Lovasz-tight orbits (0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3); non-tight θ (0,0,1,2)=11.006915699,(0,1,1,3)=16.576864043; Schrijver θ' tight FIVE same excluding (0,1,1,2) θ'=17.180196128; θ'(0113)=15.367024989. Wildcard five theta-tight is θ' set mislabeled; actual8 orbits/six θ-tight. Pod S root/Pod L root/PodV w5 correct; Pod L w5 p12_summary/lead initial θ' mislabel; Pod S w4 02_theta_lp huge erroneous values rejected; values numerical LP to1e-13 not exact algebraic. Lifting valid despite noninjectivity: preimage of independent set in Q_H^n independent size7^n in C7^{4n}; H-invariant independent set descends; α^H(C7^{4n})=7^n α(Q_H^n), Θ(C7)^4>=7Θ(Q_H); if Θ(Q_H)=θ(Q_H)=target then Θ(C7)=θ(C7); one-way only unproved. ALPHA: (0,0,1,2) exact α=10 independently HiGHS MILP343 binary vars edges10633 kOptimal time0.07s witness valid; theta floor<=11; w4 agrees. Exact α=15 for (1,1,2,3): w3 HiGHS kOptimal15 time78.3s explicit15 set. CORRECTED per repo authority/lead: α(C7^4)=108 is NOT exact; authority says only 108≤α(C7^4)≤112 (Lean upper114), so 108 is a lower bound/conjecture, not an exact upper. w3 did NOT prove any new exact upper α(C7^4)≤108. Therefore for (1,1,1,3),(1,1,1,2): only verified α≥15 sets; upper via retained α(C7^4)≤112 gives 7m≤112⇒m≤16, or θ gives m≤17; so α∈[15,16] (θ-only [15,17]); NOT exact. For (0,1,2,3),(1,1,2,2),(0,1,1,2): verified α≥14, no15 witness; upper via α(C7^4)≤112 gives m≤16 (θ [14,17]); so α∈[14,16]; NOT exact. Non-tight (0,1,1,3): w4 incumbent14; θ=16.576⇒m≤16 and via112 m≤16; α∈[14,16]; exact not computed. No16/17 witness found. ONLY tight rep with exact α is (1,1,2,3): w3 own HiGHS MILP independent kOptimal15 78.3s explicit15 (does NOT use α(C7^4)). Pod S w3 analyzed only five θ'-tight A-E; its MILPs time-limited (A_0123 inc14 dual19 gap.357); not exact. Therefore exact alpha for all five/six tight NOT achieved: ONLY (1,1,2,3) exact15 (own kOptimal); (1,1,1,2),(1,1,1,3) in [15,16] (θ fallback [15,17]); (0,1,2,3),(1,1,2,2),(0,1,1,2) in [14,16]; non-tight (0,1,1,3) [14,16]; non-tight type0 (0,0,1,2) exact10. New finite lifts verified15-set=>105 words C7^4 rate105^{1/4}=3.201085873;14=>98 rate3.146346284; both BELOW carried lower3.2588407547; no corridor improvement. α(Q_H²)>=300 IMPOSSIBLE by θ: θ(Q_H²)=θ(Q_H)²=17.307456172²=299.5480391520896<300 ⇒ α(Q_H²)<=299; product baseline196/225; no new QH² construction computed; true value open; wildcard300 contradicts theta multiplicativity. PERIOD-7 DIAGNOSTIC: θ claim NOT REPRODUCED/REFUTED under natural quotient. Unique translation period subgroup of exact21-set g=(1,0,5,6) in F7^4 order7; S+g=S verified. Natural quotient Q'=Q_H²/<g> has343 vertices; connection S' image of (S0×S0)\{0} has312 distinct cosets, zero not in S', symmetric regular degree312, edges53508. α(Q')=3 exact verified: 21-set decomposes into3 cosets under g; explicit3 independent cosets verified; independent HiGHS MILP343 binary vars edge constraints kOptimal objective3 (run~12s) witness[12,256,342] verified independent. Lifting arithmetic valid θ(Q_H)=5.216754752740535; θ(Q_H)²=27.214530150240957;/7=3.887790021462994 ⇒ Θ(Q')<=3.887790021462994. BUT independent Delsarte θ LP on quotient (characters Hperp size343,pairs171,all312 constraints) gives θ(Q')=3.3176672073941633, NOT wildcard6.168585526. Since3.317667<lifting bound3.887790, theta upper stronger and NO negative theta-tightness obstruction follows. Wildcard6.168585526/'obviously not theta-tight' not reproduced for natural quotient; value for unstated different graph or error. alpha3 part VALID; lifting bound VALID; theta value REFUTED/UNREPRODUCED under natural definition. No phase12 Pod L/S file computed this diagnostic; only w3 audit. ERRATA: wildcard five-theta wrong actual8 orbits/six theta tight/five theta' tight; non-tight theta11.006915699/16.576864043; Pod L w5 summary/lead θ' mislabel; Pod S w4 02_theta_lp erroneous huge; alpha exactness partial; RETRACTED: w3's 'retained exact α(C7⁴)=108' is INVALID; authority only 108≤α(C7⁴)≤112 (Lean114), so only (1,1,2,3) exact15 via own MILP; others only intervals as corrected above; α(Q_H²)>=300 impossible; period7 θ6.168585526 not reproduced; natural quotient θ3.317667; finite lift105 rate3.201<carried3.25884; no corridor movement; no complete Theta(C7) proof. Receipts outputs/audit_m4_theta.{json,out},audit_m4_alpha.{json,out},audit_period7.{json,out},phase12_pods_poll.log.
- **Evidence files:**
  - runs/phase12/pod_v_verify/c7-v-w3/submission.json
  - runs/phase12/pod_v_verify/c7-v-w3/README.md
  - runs/phase12/pod_v_verify/c7-v-w3/outputs/audit_m4_theta.json
  - runs/phase12/pod_v_verify/c7-v-w3/outputs/audit_m4_alpha.json
  - runs/phase12/pod_v_verify/c7-v-w3/outputs/audit_period7.json
- **Exact checks / receipts:**
  - w3 independent MILP (0,0,1,2) alpha10 kOptimal0.07s; (1,1,2,3) alpha15 kOptimal78.3s explicit15; verified15 sets for1112/1113 + upper15 via retained α(C7⁴)=108; verified14 sets for0123/1122/0112 no15; period7 quotient α=3 kOptimal~12s witness[12,256,342]; natural quotient theta LP3.3176672073941633 vs wildcard6.168585526; lifting bound3.887790 valid
  - CORRECTION: alpha(C7^4)=108 is lower bound only; authority108<=alpha(C7^4)<=112(Lean114); w3 proved no exact upper108; exact15 only (1,1,2,3) own kOptimal78.3s; other tight reps intervals [15,16] or [14,16] via upper112; no exact15 for1112/1113
- **Proof gaps:**
  - Theta(Q_H)=theta(Q_H) open for six theta-tight; exact alpha for 0123,1122,0112 (14-15),0113 (14-15) open; alpha(Q_H²) true value open only<=299/product196/225; theta values numerical LP not exact; retained alpha(C7⁴)=108 prior input not re-audited; period-7 theta wildcard value unreproduced; no Theta(C7) bound

### P12-CORR-ALPHA108 — EXPLICIT RETRACTION: alpha(C7^4)=108 is NOT exact; authority only 108<=alpha(C7^4)<=112 (Lean114). Only (1,1,2,3) has exact alpha=15 via w3 own kOptimal; (1,1,1,2),(1,1,1,3) only [15,16]; (0,1,2,3),(1,1,2,2),(0,1,1,2) [14,16]; non-tight (0,1,1,3) [14,16]; type0 exact10

- **Pod/source:** V (lead correction)  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED/OVERCLAIM (ALPHA(C7^4)=108 EXACT CLAIM RETRACTED; ONLY (1,1,2,3) EXACT ALPHA=15 VIA OWN KOPTIMAL; OTHER TIGHT REPS INTERVALS [15,16] OR [14,16] USING UPPER112; NOT EXACT) + CARRIED CORRECTIONS; NO THETA(C7) BOUND; NO COMPLETE PROOF  |  **Auditor:** lead
- **Claim:** Correction to our Phase-12 addendum: w3's claimed 'retained exact alpha(C7^4)=108' supplying upper alpha(Q_H)<=15 via 7m<=108 is INVALID. Repo authority (STAGE41_REPORT, CYCLE4_AUDIT_SYNTHESIS, Phase0) gives only 108<=alpha(C7^4)<=112 (Lean upper114); 108 is a lower bound/conjecture, not an exact value. w3 did NOT prove any new exact upper alpha(C7^4)<=108. PHASE12_SYNTHESIS already states this correction. Therefore the only tight m=4 quotient rep with exact alpha is (1,1,2,3): w3 own HiGHS MILP kOptimal alpha=15 78.3s explicit15 set; this does NOT use alpha(C7^4). For (1,1,1,2),(1,1,1,3): verified independent sets give alpha>=15, upper via authoritative alpha(C7^4)<=112 gives 7m<=112 => m<=16 (theta gives <=17), so alpha in [15,16] (or [15,17] theta only); NOT exact. For (0,1,2,3),(1,1,2,2),(0,1,1,2): verified alpha>=14, no15 witness, upper via112 gives m<=16 (theta <=17), so alpha in [14,16]; NOT exact. Non-tight (0,1,1,3): w4 time-limit incumbent14 valid; theta=16.576 gives m<=16 and via112 m<=16; alpha in [14,16]; exact not computed. Non-tight type0 (0,0,1,2): exact alpha=10 (w3 own MILP kOptimal0.07s; Pod L w4 1.3s); no dependence on108. No independent set>=16 found for tight reps; alpha(Q_H^2)<=theta^2=299.548039152=>299 and target>=300 impossible if theta correct unaffected; product baseline196/225; theta-tightness OPEN all six; theta values numeric LP not exact. Period-7 correction unaffected: natural quotient alpha=3 exact verified, lifting bound theta(Q_H)^2/7=3.88779002146 valid, but independent Delsarte theta LP gives3.3176672073941633 not wildcard6.168585526; no negative theta-tightness obstruction. New finite lift105 rate3.201085873<carried3.2588407547 no corridor movement. Carried alpha(Q_H^2)=21 finite only; no Theta(C7) bound; corridor unchanged. Explicitly correct PHASE12_VERIFICATION, POD_REPORT, CLAIM_LEDGER, README, lead submission. NO complete proof.
- **Evidence files:**
  - PHASE12_SYNTHESIS.md
  - runs/phase12/pod_v_verify/c7-v-w3/submission.json
  - runs/phase12/pod_v_verify/PHASE12_VERIFICATION.md
  - runs/phase12/pod_v_verify/lead/CLAIM_ENTRIES.json
- **Exact checks / receipts:**
  - authority108<=alpha(C7^4)<=112(Lean114); no exact upper108 proved by w3; only (1,1,2,3) kOptimal15 own MILP; (1,1,1,2),(1,1,1,3) [15,16]; (0,1,2,3),(1,1,2,2),(0,1,1,2) [14,16]; (0,1,1,3)[14,16]; type0 exact10; alpha(Q_H^2)<=299
  - period-7 natural quotient independent Delsarte theta LP3.3176672073941633 vs wildcard6.168585526; alpha=3 exact; lifting bound3.887790 valid
- **Proof gaps:**
  - Exact alpha open for all tight reps except (1,1,2,3); alpha(C7^4) exact open108-112; theta(Q_H)=theta(Q_H) open all six; no Theta(C7) bound

### P12-FOURIER-WIDTH-LEMMA-REFUTED — Wildcard Fourier-width inequality H2(q)≤(n/3)ln7 on P_n is REFUTED for every n≥1 at exact u1 global minimizers p1,p2,p1³,p1⊗p2 and tensor powers; true collision/entropy floor remains open

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** Wildcard Fourier-width: for all nonnegative p∈P_n=ker R_n∩Δ at u1, qξ=|p̂(ξ)|²/||p̂||₂², H2(q)=−lnΣq²≤(n/3)ln7 (equiv lower quartic Σ|p̂|⁴≥7^{5n/3}||p||₂⁴). REFUTED. Exact/high-precision values: p1 n1 H2(q)=.786152296 vs target .648636716 (excess+.13751558, Σq²=.455594419, H2(p)=1.465982763); p2 n2 H2(q)=1.806887669 vs1.297273433 (+.509614236, Σq²=.164164276,H2p=2.761875810); p1² n2 1.572304593(+.275031160); p1³ n3 2.358456889 vs ln7=1.945910149 (+.412546740, H2p=4.397948289); p1⊗p2 n3 2.593039965 (+.647129816,H2p=4.227858573); p1⁴ n4 3.144609185 vs2.594546865 (+.550062320); p2² n4 3.613775338 (+1.019228473). H n3 has H2q=ln7 equality; uniform q=δ0 H2=0. p1^{⊗n} global at u1 every n: H2q=n*.786152296>n*.648636716; Σq²=.455594419^n vs7^{-n/3} ratio .87152077^n→0. p1,p2 exact u1 global/face vertices; p1³ T125,p1⊗p2 T105 face vertices/products global u1. Rényi-2 uncertainty holds at all (p1 H2p+H2q=2.252135≥ln7; p2 4.568763≥2ln7; p1³6.756405≥3ln7; p1⊗p2 6.820899≥3ln7; H equality); true collision ||p||²≤7^{-2n/3} holds at all tested (p1 .230851≤.273276; p2 .063173≤.074680; p1³ .0123026≤.020408; p1⊗p2 .0145836≤.020408; H equality1/49). FW sufficient not necessary; lower quartic false; true collision/entropy floors unrefuted/open. My independent receipt outputs/121_fourier_width_check.txt matches Pod E values to digits.
- **Evidence files:**
  - runs/phase12/pod_e_entropy/PHASE12_RESULTS.md
  - runs/phase12/pod_e_entropy/LEDGER.md
  - runs/phase12/pod_e_entropy/BLOCKER.md
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w3/README.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/README.md
- **Laws checked:**
  - DFT unnormalized, q=|p̂|²/Σ|p̂|²; H2(q)=−lnΣq²; H2(q)≤(n/3)ln7 ⇔ Σ|p̂|⁴≥7^{5n/3}||p||₂⁴
  - Rényi-2 uncertainty H2(p)+H2(q)≥n ln7 holds; FW only sufficient for collision; p1,p2 have larger uncertainty slack S than q excess E_q (M_p=S−E_q>0)
  - p1^{⊗n},p2^{⊗m} global at u1; q tensor product; H2 additive; Σq² multiplicative
- **Exact checks / receipts:**
  - MY outputs/121: p1 H2q .786152296, p2 1.806887669, p1²1.572304593,p1³2.358456889,p1⊗p2 2.593039965,p1⁴3.144609185,p2²3.613775338; H n3=ln7; uniform=0; uncertainty sums pass; collision passes
  - Pod E w2/w4 LP vertices max H2q 2.92312809/2.98210298; Pod A w3 vector R<1,H2q>ln7; w5 reproduces
  - root/w1/w3/w5 agree; no true floor violation
- **Proof gaps:**
  - Only Fourier-width sufficient lemma refuted; true collision/entropy floor remains open, no counterexample; no proof; no unconditional Θ.
- **Prior-art note:**
  - WILDCARD_IDEAS wildcard Fourier-width; Pod E phase12; Pod A w3
- **Notes:**
  - Kills fractional-Fourier-width route; not a refutation of collision.

### P12-N3-VERTEX-LP-CENSUS-AND-METADATA — n=3 LP/extreme-ray census: 56 hyperplane cosets pass equality ln7; 80 Pod E w2 LP vertices +70 w4 unique LP vertices all fail (max H2q 2.98210); generic vertices fail; non-exhaustive; Pod A w3 vector metadata now consistent

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod E w2: 136 n3 points=all56 affine hyperplane cosets (pass equality H2q=ln7) +80 random HiGHS LP vertices (all fail, max H2q=2.92312809 at LP_6). Pod E w4: 70 unique random-objective LP vertices all fail, max H2q=2.98210298 at LPvertex7 (excess+1.036193,Σq²=.05068613,R4=.3548029,norm²=.01361386≤1/49); 150 random convex mixtures,74/220? fail (count wording confusing). Larger n3 counterexamples exist; generic LP vertices fail width; hyperplane cosets are passing exception; random scan not exhaustive. Pod A w3 LP vertex support125 R<1,H2q>ln7; w5 recomputation from saved p vector gives R=.37220079,H2q=2.93423196,H2p=4.320675; the current phase12_counterexample.json now stores those vector-consistent values (R=.372200792,H2q=2.934231955); root Pod A text quoting stored .4246/2.8025 and notes inconsistency is stale (or metadata previously inconsistent; current file consistent). Both violations wide. Collision bound holds at these vertices; true floor open.
- **Evidence files:**
  - runs/phase12/pod_e_entropy/PHASE12_RESULTS.md
  - runs/phase12/pod_e_entropy/members/c7-e-w2/README.md
  - runs/phase12/pod_e_entropy/members/c7-e-w4/README.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w3/outputs/phase12_counterexample.json
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/README.md
- **Laws checked:**
  - LP vertices satisfy P3 exactly/numerically residual~5e-12/6.7e-13; H2q computed from FFT; counterexample implication valid
  - nonexhaustive random sampling does not prove all vertices fail; one violation suffices to refute universal FW; many found
- **Exact checks / receipts:**
  - w5 repro: vector p support125, sum1, H2p4.320675,H2q2.934232,R.372201; current JSON fields match
  - Pod E root LP max values; w2/w4 READMEs; my p1.. exact values independent
  - H×H n6 equality ln7; Kperp n4/n5 equality; H equality; uniform pass
- **Proof gaps:**
  - LP scans nonexhaustive; true collision not violated; no proof; metadata/root stale notes flagged.
- **Prior-art note:**
  - Pod E w2/w4; Pod A w3/w5
- **Notes:**
  - Generic LP vertices fail FW; hyperplane cosets special equality.

### P12-FOURIER-THEORY-TWO-QUARTICS — Two quartics: Rényi-2 uncertainty is upper quartic (correctly Σ|p̂|⁴≤N||p||₂², not root's N||p||₂⁴); wildcard lower quartic false; FW one-way only; no q-only linear width can imply collision; cone C2 not tensor-generated

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** With N=7^n, S2=||p||₂², unnormalized DFT: Σ|p̂|⁴=N²S2²Σq². Rényi-2 uncertainty H2(p)+H2(q)≥lnN ⇔ S2Σq²≤1/N ⇔ Σ|p̂|⁴≤N S2 = N||p||₂² (upper quartic; equality uniform q=δ0 and H q uniform on7). FW H2q≤(n/3)ln7 ⇔ lower quartic Σ|p̂|⁴≥7^{5n/3}S2² (false). Root Pod E repeatedly writes upper quartic as ≤N||p||₂⁴=N S2²; that is WRONG and fails already p1 (LHS1.1896≤N S2=1.6159 true; ≤N S2²=.3730 false). Define S=H2p+H2q−nln7≥0, E_q=H2q−(n/3)ln7, M_p=H2p−(2/3)nln7=S−E_q; FW(E_q≤0)⇒M_p≥0 one-way only; examples (S,E_q,M_p): p1(.306225,.137516,.168709),p2(.676943,.509614,.167329),p1³(.918675,.412547,.506128),p1⊗p2(.983168,.647130,.336038),H(0,0,0),uniform(0,−.648637,.648637). No corrected q-only linear width can imply collision: if H2q≤C n all face p, uncertainty gives H2p≥(ln7−C)n; need C≤ln7/3=.648637, but p1^{⊗n} forces C≥.7861523 (p2 powers≥.903444); best gives H2p≥1.159758n<1.297273n. Cone C2 not generated by C1 tensors: p2 nonlinear vertex support21 not tensor product of n1 vertices support5/7 (products support25/35/49). q tensor additive, but H2(q) not convex; cone generation wouldn't preserve FW.
- **Evidence files:**
  - runs/phase12/pod_e_entropy/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w3/README.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/README.md
- **Laws checked:**
  - Plancherel ||p̂||₂²=N S2; Σ|p̂|⁴=N Σ_h c(h)²; uncertainty derivation verified above
  - one-way FW logic valid; S,E_q,M_p definitions; q-only linear bound obstruction valid
  - tensor factorization q_{p⊗r}=q_p⊗q_r; H2 additive
- **Exact checks / receipts:**
  - my p1: Σq²=.455594; N S2=1.61596; Σ|p̂|⁴=1.1896≤1.61596 true; N S2²=.3730 false -> root upper quartic N||p||₂⁴ wrong
  - Rényi sums all pass; R4=Σq²/(7^{-n/3}) ratios; collision passes
  - p2 support21; n1 vertices support5/7; products supports25,35,49
- **Proof gaps:**
  - Upper quartic root formula typo must be corrected to ≤N||p||₂²=N S2; does not affect FW refutation/lower quartic. True collision remains open.
- **Prior-art note:**
  - Pod E phase12 theory w3; Pod A w3
- **Notes:**
  - One-way only; uncertainty slack absorbs Fourier excess.

### P12-GIBBS-DUAL-DIRECTION-ERROR — Gibbs variational dual is an UPPER bound on entropy: H(p)≤D_f(p)=E_p[f]+logZ_f; U(f)=min_p D≥minH; only explicit D<ln49 gives a floor counterexample, values ≥ln49 give NO lower-bound certificate; maximizing over f is not a lower certificate

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED  |  **Auditor:** c7-v-w2
- **Claim:** For any probability p and potential f, q_f∝e⁻ᶠ, D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f)≥H(p), equality at f=−log p. Thus D_f(p) and U(f)=logZ_f+min_{p∈P_n}E_p[f] are UPPER bounds on entropy/min entropy: min_p H(p)≤min_p D_f(p)=U(f) for every f; U(f)<ln49 would imply a counterexample H(p)≤D<ln49; U(f)≥ln49 gives NO lower-bound proof. inf over ALL f U(f)=min_p H(p) (choose f=−logp), but restricting to local F raises inf_F U(f)≥minH; its value cannot certify minH≥target. Maximizing over f or inner max gives looser upper bounds, not lower certificate. This refutes wildcard wording 'maximize... dual; if strict below entropy needs nonlocal terms' as stated, and Pod A STATUS/PHASE12_RESULTS sentence 'if inf over local f equals ln49 it would certify minH=ln49 (squeeze)': false; inf_F U=ln49 only gives minH≤ln49 (already p_H), not minH≥. w1 README and w5 audit state the correct direction; root PHASE12_RESULTS sec1 still repeats false squeeze; fix. Gibbs dual with local potentials cannot prove lower entropy floor in principle; only counterexample search or upper-envelope gap.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/PHASE12_LEDGER.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w1/README.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/README.md
  - runs/phase12/pod_a_algebraic/STATUS.md
- **Laws checked:**
  - Gibbs inequality D=H+KL(q_f||?) correctly KL(p||q_f)≥0; equality iff q_f=p ⇔ f=−log p+const
  - U(f)=min_p D_f(p)≥min_p H(p) for each f; strong duality inf_all U=minH but restriction raises inf; no lower bound from U
  - maximizing U(f) increases upper bound; inner max bounds max entropy not min
- **Exact checks / receipts:**
  - w5 random/equality tests residual≤1.7e-15; p1 D values; w1 README explicit direction
  - Pod A PHASE12_RESULTS sec1 lines 73-75 still 'if inf local f equals ln49 would certify minH=ln49 (squeeze)' false; w5 README flags it
  - Pod A PHASE12_LEDGER P12-1 correct upper bound; P12-4 correct direction; need fix RESULTS/STATUS
- **Proof gaps:**
  - The wildcard/root squeeze claim is logically false (direction/quantifier error); Gibbs upper-bound dual cannot prove lower entropy floor. No lower-bound certificate exists from this inequality. No proof of floor; no counterexample found.
- **Prior-art note:**
  - Pod A w1/w5 phase12; Gibbs variational
- **Notes:**
  - Important logic correction: U≥minH, not ≤; equality of U to known upper bound does not squeeze.

### P12-GIBBS-LOCAL-NUMERICS-NO-CERT — Local-potential Gibbs numerics: best D at n3 4.573–4.711 all >ln49=3.8918; at p_H every local class D=ln343 gap ln7; n2 best 3.0019–3.4736 >2.5945; no D<ln49 counterexample; alternating search nonconvex not global inf proof; no lower cert

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod A w1 alternating p-LP/f-L-BFGS (HiGHS inner LP over P_n) local Gibbs D: n3 best ti1 4.582913354, ti2 4.710718805, ti12 4.622709863, full12 4.573196464; all >ln49=3.891820298. n2 best 3.00189–3.47355 > floor (4/3)ln7=2.594547. Known points fixed-p: n2 p2 .56 H=2.826457, full12 D=H tight 1.3e−15, ti1/ti2/ti12/full1 gaps ~1.03–1.06; n3 p1³ TI tight D=H=4.582913; n3 p2⊗p1 only full12 tight H=4.354095 (TI gaps ~1.03–1.47); n3 hyperplane p_H H=ln49, EVERY local class incl full12 D=ln343=5.83773045 gap ln7 (f=0 numerically optimal). No D<ln49; no counterexample found; local finite-range potentials not tight on p_H, nonlocal/global constraints needed for tight Gibbs representation. But alternating coordinate search is nonconvex/local; values >ln49 do not prove inf_F U>ln49; the direction error (D upper bound) already means no lower proof regardless. Class naming: w1 'ti1' actually site-dependent independent one-body fields (n×6 features), not shared translation-invariant φ; ti2/ti12 have site-dependent 1-body + shared shared pair; full12 all1+2 body; w5 flags naming. No D<ln49 counterexample; no entropy-floor proof.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/agents/c7-a-w1/outputs/01_gibbs_local_dual.log
  - runs/phase12/pod_a_algebraic/agents/c7-a-w1/outputs/02_local_dual_known_points.log
  - runs/phase12/pod_a_algebraic/agents/c7-a-w1/README.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/README.md
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
- **Laws checked:**
  - inner LP min_p E_p f at fixed f; L-BFGS min over f at fixed p seeks joint D min = upper envelope; local search not global certificate
  - D=H+KL≥H: values above target do not certify floor; only D<target would refute/counterexample
  - at p_H zero support outside H forces local finite potentials logZ high; f=0 optimal numerical
- **Exact checks / receipts:**
  - w1 logs: n3 values; n2 values; known-point D/H; full12 p2 exact; p_H all ln343
  - w5 verification reproduces local dual values and direction; no D<ln49; no counterexample
  - my Gibbs direction derivation; target ln49=3.891820298
- **Proof gaps:**
  - Numerical local search only; no lower certificate from Gibbs; no counterexample found; local p_H gap not formal proof of non-representability beyond numeric f=0 optimum.
- **Prior-art note:**
  - Pod A w1/w5
- **Notes:**
  - Gibbs upper-bound route not a proof; p_H requires nonlocal/global terms for tightness.

### P12-N2-BNB-WEAK-NO-GLOBAL-CERT — Pod A rational interval B&B for n=2 is valid exact lower bound but weak: LB=1/16=.0625 at 60 nodes s=.56/.58/.60; gaps .0287/.0298/.0308; no closure; n=2 global optimality remains open; K1 rational brackets unchanged

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod A w2 exact-rational branch-and-bound for n=2: M=W_s⊗W_s≥0; for box l≤p≤u with sum p=1, lower bound pᵀMp≥lᵀMl+2 min_{0≤d≤u−l,Σd=1−Σl}(Ml)ᵀd solved by fractional knapsack exact Fraction; best-first widest-coordinate midpoint splitting; valid rigorous lower bound. At 60 nodes per s=.56/.58/.60 certified global LB only 1/16=.0625 at all three; gaps to candidates .0911629981345412/.092265387710896/.09325707016763 are .028663/.029765/.030757; ~3.5 s; w5 independent repro nodes60 open_boxes12 LB=1/16. No global closure; no saved certificate tree; README open_boxes61 stale/inconsistent vs JSON12. K1 brackets widths 8.26e−5/.58 3.11e−4/.60 4.92e−4; w5 rational all-window LB .0908519569864053. n=2 global optimality remains OPEN; finite certificate logically possible but naive box B&B impractical 49 dims; needs αBB/interval-Hessian, rational K1/SOS K2, symmetry/support orbit. No n=2 global claim certified; no Θ bound.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/PHASE12_LEDGER.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w2/README.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w2/outputs/bnb_n2.json
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/outputs/repro_w2_bnb.json
- **Laws checked:**
  - entrywise nonnegative M and fractional-knapsack lower bound valid; Fraction arithmetic exact; split/prune valid
  - 60-node LB 1/16 is valid but far from candidate; not closure; open boxes remain
  - n2 global optimization remains open; K1 lower exact rational unchanged
- **Exact checks / receipts:**
  - w2 JSON/w5 repro: all s nodes60 open_boxes12 LB1/16=.0625 leaves0; gaps .028663/.029765/.030757; Python exact Fractions
  - w5 audit says PASS rigor, FAIL as global certificate; no certificate tree saved; table stale open_boxes61
  - PHASE12_RESULTS cites finite cert possible but not practical; no closure claimed
- **Proof gaps:**
  - B&B valid but weak; no global certificate; n=2 global optimum OPEN; not a Θ bound.
- **Prior-art note:**
  - Pod A w2/w5; Phase11 K1
- **Notes:**
  - No finite closure; K1 brackets remain.

### P12-PRIOR-STATUS-AND-SOLUTION — No complete proof of Theta(C7) or entropy/collision floor; phase7-11 conditional results, finite α(Q_H²)=21, K1, refutations unchanged; corridor unchanged

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART  |  **Auditor:** c7-v-w2
- **Claim:** No complete proof of Θ(C7) in phase12. True collision ||p||²≤7^{-2n/3}/H2p≥(2/3)nln7/u1-face entropy floors/weak TRMI H−L≥c n remain open/unrefuted; no certified-global counterexample. Fourier-width sufficient lemma refuted; Gibbs upper-bound dual cannot prove lower floor; n=2 global B&B weak not closure. Prior: phase7 conditional reduction any positive uniform TRMI(β)⇒Θ<θ and conditional bounds 1/16→3.3141480544,1/32→3.3161364819,.09→3.3121615592,β0→3.3127793430,.005→3.3174837906 (conditional only); phase6 u1 global TRMI(1/8) counterexample ratio .093411<1/8 and all-KKT/SOCS refutation; phase11 CE binary target refuted; phase9 finite α(Q_H²)=21 theorem; K1 n=2 exact lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; corridor unchanged; no unconditional Θ; EOH out of scope.
- **Evidence files:**
  - runs/phase12/pod_e_entropy/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/PHASE12_LEDGER.md
- **Laws checked:**
  - prior conditional/proved/refuted fragments unchanged; no unconditional/finite-only Θ
  - phase12 refutations do not refute true collision/entropy floors
- **Exact checks / receipts:**
  - Pod E/Pod A roots state no proof/no solution; corridor unchanged; K1 constants unchanged
  - phase7-11 audit receipts
- **Proof gaps:**
  - No proof of Θ(C7); no proof of true entropy/collision floor/weak TRMI; no unconditional Θ.
- **Prior-art note:**
  - Phase6-11
- **Notes:**
  - No complete proof exists.

### P12-ROOT-DOCS-AUDIT — Pod E/Pod A phase12 roots: main refutation and Gibbs direction corrections honest, but root errors remain: Pod E upper quartic N||p||₂⁴ wrong; Pod A PHASE12_RESULTS still repeats false ln49 squeeze; w1 class naming/w3 metadata/w2 table stale

- **Pod/source:** pod_e+pod_a_phase12  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID_FRAGMENT  |  **Auditor:** c7-v-w2
- **Claim:** Pod E root honest: Fourier-width H2q≤(n/3)ln7 REFUTED every n via p1,p2,p1³,p1⊗p2,p1^{⊗n}; true collision/entropy floors open/unrefuted; no proof/no counterexample; no unconditional Θ; corridor unchanged. Errors: (a) PHASE12_RESULTS/LEDGER T1/BLOCKER/POD_REPORT upper quartic from Rényi-2 uncertainty written Σ|p̂|⁴≤N||p||₂⁴ (N S2²); correct is ≤N||p||₂²=N S2. p1: LHS1.1896≤N S2=1.61596 true; ≤N S2²=.3730 false. Lower quartic 7^{5n/3}||p||₂⁴ correct. (b) Pod A root honest Gibbs direction 'upper bound, no lower certificate' and Fourier refuted, B&B weak/open. BUT PHASE12_RESULTS sec1 lines73-75 still says 'if inf over local f equals ln49, that would certify min H=ln49 (squeeze); if >ln49 local potentials insufficient'—FALSE: U(f)≥minH, so inf_F U=ln49 only gives minH≤ln49 (already p_H), no lower bound; w1 README/w5 explicitly flag this; STATUS also wrong. Must remove. (c) Pod A root says w3 stored R=.4246/H2q2.8025 inconsistent; current phase12_counterexample.json now has R=.372200792,H2q=2.934231955 matching vector/w5; root stale. (d) w1 'ti1' label actually site-dependent one-body not translation-invariant shared φ (n×6 features); ti2/ti12 mix site-dependent 1-body + shared pair; w5 flags naming; numerical conclusions no D<ln49 unaffected. (e) w2 README open_boxes61 vs JSON/repro12 stale; no certificate saved; LB1/16 weak valid not closure. (f) Pod E '150 mixtures 74/220' wording confusing; nonexhaustive scans labeled. No proof overclaim beyond Pod A squeeze logic; no n=2 global closure claimed.
- **Evidence files:**
  - runs/phase12/pod_e_entropy/PHASE12_RESULTS.md
  - runs/phase12/pod_e_entropy/LEDGER.md
  - runs/phase12/pod_e_entropy/BLOCKER.md
  - runs/phase12/pod_e_entropy/POD_REPORT.md
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/PHASE12_LEDGER.md
  - runs/phase12/pod_a_algebraic/POD_REPORT.md
  - runs/phase12/pod_a_algebraic/STATUS.md
- **Laws checked:**
  - Pod E refutation main mathematically verified; upper quartic typo only
  - Pod A Gibbs direction corrected in w1/w5/ledger P12-1; squeeze sentence in root sec1 logically invalid (U≥minH)
  - n2 B&B weak LB valid, no closure; true floors open
- **Exact checks / receipts:**
  - my 121 receipt p1 LHS1.1896 vs N S2=1.61596 vs N S2²=.3730; upper typo confirmed
  - Pod A PHASE12_RESULTS lines73-75 false squeeze; w5 README critical direction error; w1 README correct
  - current phase12_counterexample.json scalar fields R .372200792,H2q2.934231955 match stored vector/w5; root stale
  - w2 JSON/repro open12 LB1/16; README61 stale; K1 brackets unchanged
- **Proof gaps:**
  - Root documentation errors remain: Pod E upper quartic formula; Pod A false squeeze; w1 class naming; w3 metadata/w2 table stale. Main results no solution/refutations correct.
- **Prior-art note:**
  - Pod E/Pod A phase12 root/worker docs
- **Notes:**
  - No unconditional Θ; no proof of true entropy floor; no complete proof of Θ(C7).

### P12-M1 — m=4 lines H≤F7^4 with H∩D4={0}: 400 lines,360 independent,40 hit; signed-perm orbits; theta-tight count

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CORRECTED (5 IS THETA', 6 IS THETA; 8 ORBITS)  |  **Auditor:** c7-v-w3
- **Claim:** m=4 lines H≤F7^4 with H∩D4={0}: 400 lines,360 independent,40 hit; signed-perm orbits; theta-tight count

### P12-M2 — Q_H=C7^⊠4/H Cayley on343 vertices; S=π(D4\{0}); theta(Q_H)=theta(C7)^4/7=17.307456172184565 for tight types; lifting equality route.

- **Pod/source:** ?  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID (NUMERIC LP) / EQUALITY ROUTE OPEN  |  **Auditor:** c7-v-w3
- **Claim:** Q_H=C7^⊠4/H Cayley on343 vertices; S=π(D4\{0}); theta(Q_H)=theta(C7)^4/7=17.307456172184565 for tight types; lifting equality route.

### P12-M3 — alpha exact/lower/upper for Q_H; alpha(Q_H^2) target>=300

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** VALID PARTIAL (EXACT ALPHA NOT ALL FIVE; >=300 REFUTED; FINITE LIFT BELOW CORRIDOR)  |  **Auditor:** c7-v-w3
- **Claim:** alpha exact/lower/upper for Q_H; alpha(Q_H^2) target>=300

### P12-M4 — Exact 21-set in old Q_H^2 has period-7 symmetry; 343-vertex quotient Q' has alpha=3, theta=6.168585526, lifting bound Theta(Q')<=3.887790021; not theta-tight.

- **Pod/source:** ?  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** PARTIAL: ALPHA3/LIFTING VALID; THETA CLAIM REFUTED (NATURAL QUOTIENT)  |  **Auditor:** c7-v-w3
- **Claim:** Exact 21-set in old Q_H^2 has period-7 symmetry; 343-vertex quotient Q' has alpha=3, theta=6.168585526, lifting bound Theta(Q')<=3.887790021; not theta-tight.

### P12-M5 — Theta(Q_H)=theta(Q_H) for tight quotients unproved; finite alpha/lift no asymptotic improvement; corridor unchanged.

- **Pod/source:** ?  |  **Verdict class:** **OPEN**  |  **Raw verdict:** OPEN / NO THETA(C7) PROOF  |  **Auditor:** c7-v-w3
- **Claim:** Theta(Q_H)=theta(Q_H) for tight quotients unproved; finite alpha/lift no asymptotic improvement; corridor unchanged.

### A12-01 — Gibbs variational dual with local potentials cannot certify the entropy lower floor; wildcard direction is wrong (w1/w5). For any potential f and q_f∝e^{-f}: D_f(p)=E_p[f]+logZ_f=H(p)+KL(p||q_f)>=H(p), equality f=-log p+const. Thus U_min(f)=logZ_f+min_{p∈P_n}E_p[f] is an UPPER bound on min_p H(p) (every D_f(p)>=H(p), min D_f>=min H => min H<=U_min). If U_min(f)<ln49, some p has H(p)<=D_f(p)<ln49, a counterexample to proposed floor ln49; if U_min(f)>=ln49 no lower certificate (min H may be lower). Maximizing over f only looser upper bounds. w1 alternating p-LP/f-LBFGS n3: best D ti1 4.582913354, ti2 4.710718805, ti12 4.622709863, full12 4.573196464 all >ln49=3.891820298; n2 best D3.00189-3.47355 > floor2.594546865; at p_H n3 every local class including full12 gives D=ln343=5.837730447 (f=0 optimal), gap ln7=1.94591; full12 tight on sparse p2/p2⊗p1 but not p_H. No D<ln49, no counterexample, no lower certificate. Route dead for lower floor.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/LOGICAL OBSTRUCTION: GIBBS LOCAL DUAL ONLY GIVES UPPER BOUNDS ON MIN ENTROPY; LOCAL POTENTIALS TOO LOOSE AT P_H; CANNOT PROVE FLOOR; NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** Gibbs variational dual with local potentials cannot certify the entropy lower floor; wildcard direction is wrong (w1/w5). For any potential f and q_f∝e^{-f}: D_f(p)=E_p[f]+logZ_f=H(p)+KL(p||q_f)>=H(p), equality f=-log p+const. Thus U_min(f)=logZ_f+min_{p∈P_n}E_p[f] is an UPPER bound on min_p H(p) (every D_f(p)>=H(p), min D_f>=min H => min H<=U_min). If U_min(f)<ln49, some p has H(p)<=D_f(p)<ln49, a counterexample to proposed floor ln49; if U_min(f)>=ln49 no lower certificate (min H may be lower). Maximizing over f only looser upper bounds. w1 alternating p-LP/f-LBFGS n3: best D ti1 4.582913354, ti2 4.710718805, ti12 4.622709863, full12 4.573196464 all >ln49=3.891820298; n2 best D3.00189-3.47355 > floor2.594546865; at p_H n3 every local class including full12 gives D=ln343=5.837730447 (f=0 optimal), gap ln7=1.94591; full12 tight on sparse p2/p2⊗p1 but not p_H. No D<ln49, no counterexample, no lower certificate. Route dead for lower floor.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md §0,§1
  - runs/phase12/pod_a_algebraic/agents/c7-a-w1/outputs/01_gibbs_local_dual.json
  - runs/phase12/pod_a_algebraic/agents/c7-a-w1/outputs/02_local_dual_known_points.log
- **Laws checked:**
  - D_f(p)=H(p)+KL(p||q_f)>=H(p) exact Gibbs variational identity
  - U_min(f)=min_p D_f(p) is upper bound on min H; U_min<ln49 counterexample, U_min>=ln49 inconclusive for lower proof
  - local feature classes evaluated numerically; f=0 at p_H yields ln343
- **Exact checks / receipts:**
  - Read w1 logs/outputs, root §1, w5 verification; values consistent: any_D_below_target false; full12 at p2 equals H to 4.9e-15; n3 hyperplane full12 D=ln343. Valid direction/no proof. No unconditional Theta.
- **Proof gaps:**
  - No lower-bound certificate from Gibbs variational; local class insufficient at p_H; no entropy-gap proof/counterexample.
- **Prior-art note:**
  - Wildcard Gibbs idea; phase12 w1/w5.

### A12-02 — Wildcard Fourier-width lemma REFUTED at n=3 (numerical LP witness): saved vector p support125 sum~1 min0 constraint residual~5.3e-12, S2=.0132909041; independent recompute (audit_fourier_width.out) gives R=Σ_h c(h)²/(49S2²)=.3722007922<1, H2(q)=ln(7/R)=2.9342319553>ln7=1.9459101491, H2(p)=4.3206753820>(2/3)*3ln7=3.891820298, H2(p)+H2(q)=7.254907337≥ln343=5.837730447; S2=.013290904<1/49=.020408163, so strong collision bound still holds on witness. R=1 equivalent to H2(q)<=ln7 for N=343; R<1 refutes sufficient Fourier-width condition. All 120 random LP vertices R∈[.3722,.4973]<1; 56 hyperplane cosets R=1 equality; uniform R=7; mixtures R>=4.93. Current saved vector gives R=.3722 not earlier stale .4246; root notes discrepancy and uses recompute; w3 README/notes stale/inconsistent (says no counterexample in one note while vector violates); use vector. Direct collision/entropy floor untouched/open; no exact algebraic cert but margin .628 from1 and residual5e-12 robust refutation; route dead.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID (COMPUTER-ASSISTED NUMERICAL, WIDE MARGIN) REFUTATION OF WILDCARD FOURIER-WIDTH LEMMA AT N=3; COLLISION/ENTROPY FLOOR STILL OPEN/NO VIOLATION; W3 STALE NUMBERS FLAGGED  |  **Auditor:** c7-v-w4
- **Claim:** Wildcard Fourier-width lemma REFUTED at n=3 (numerical LP witness): saved vector p support125 sum~1 min0 constraint residual~5.3e-12, S2=.0132909041; independent recompute (audit_fourier_width.out) gives R=Σ_h c(h)²/(49S2²)=.3722007922<1, H2(q)=ln(7/R)=2.9342319553>ln7=1.9459101491, H2(p)=4.3206753820>(2/3)*3ln7=3.891820298, H2(p)+H2(q)=7.254907337≥ln343=5.837730447; S2=.013290904<1/49=.020408163, so strong collision bound still holds on witness. R=1 equivalent to H2(q)<=ln7 for N=343; R<1 refutes sufficient Fourier-width condition. All 120 random LP vertices R∈[.3722,.4973]<1; 56 hyperplane cosets R=1 equality; uniform R=7; mixtures R>=4.93. Current saved vector gives R=.3722 not earlier stale .4246; root notes discrepancy and uses recompute; w3 README/notes stale/inconsistent (says no counterexample in one note while vector violates); use vector. Direct collision/entropy floor untouched/open; no exact algebraic cert but margin .628 from1 and residual5e-12 robust refutation; route dead.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/agents/c7-a-w3/outputs/phase12_counterexample.json
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md §0,§2
  - runs/phase12/pod_v_verify/c7-v-w4/outputs/audit_fourier_width.out
- **Laws checked:**
  - Plancherel Σ|Fp|^4=N Σc(h)^2; H2(q)=-ln[Σ|Fp|^4/(N^2 S2^2)]; R=Σc^2/(49 S2^2), N=343, 49=N/7; R>=1 ⇔H2(q)<=ln7
  - saved vector feasible P3 numerically; Rényi sum≥ln343 and S2<7^-2 verify no contradiction with collision/entropy floor
- **Exact checks / receipts:**
  - audit_fourier_width.out from current saved vector: sum .9999999999999998, min0, support125, S2 .01329090407, H2p4.32067538, H2q2.93423196, R .37220079224, sum7.25490734≥ln343. Matches w5 recompute/root; w3 README earlier .4246/2.8025 stale. Valid counterexample to Fourier-width; no violation of collision bound/Rényi uncertainty.
- **Proof gaps:**
  - Counterexample float LP vertex not exact rational algebraic cert (not needed for wide-margin refutation); Fourier-width route dead; collision/entropy floor unproved.
- **Prior-art note:**
  - Wildcard Fourier-width; phase12 w3/w5.

### A12-03 — Rational interval box lower-bound method itself is valid: for rational box [l,u] with l>=0 sum l<=1<=sum u, A=W_s⊗W_s entrywise nonnegative, p=l+d, 0<=d<=w=u-l, sum d=R=1-sum l: q(p)=l^T A l+2d^TAl+d^TAd >= l^TAl+2 min_{0<=d<=w,sum d=R}(Al)^T d; inner min is exact rational fractional knapsack (sort rational costs (Al)_i fill capacities), Fractions only. Splits [l_i,(l_i+u_i)/2],[mid,u_i] exact cover; boxes cover [0,1]^49∩sum; pruning lb>=mstar valid (mstar feasible upper). No numerical interval-arithmetic rounding in LB; exact rational. Method is a valid proof-carrying relaxation. However 60-node budget far too weak: no finite certificate, budget exhausted, leaves0, open boxes12.

- **Pod/source:** A  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID EXACT RATIONAL BOX RELAXATION/METHOD; EXACT RATIONAL FRACTIONAL-KNAPSACK LB; NO FINITE CERTIFICATE IN BUDGET  |  **Auditor:** c7-v-w4
- **Claim:** Rational interval box lower-bound method itself is valid: for rational box [l,u] with l>=0 sum l<=1<=sum u, A=W_s⊗W_s entrywise nonnegative, p=l+d, 0<=d<=w=u-l, sum d=R=1-sum l: q(p)=l^T A l+2d^TAl+d^TAd >= l^TAl+2 min_{0<=d<=w,sum d=R}(Al)^T d; inner min is exact rational fractional knapsack (sort rational costs (Al)_i fill capacities), Fractions only. Splits [l_i,(l_i+u_i)/2],[mid,u_i] exact cover; boxes cover [0,1]^49∩sum; pruning lb>=mstar valid (mstar feasible upper). No numerical interval-arithmetic rounding in LB; exact rational. Method is a valid proof-carrying relaxation. However 60-node budget far too weak: no finite certificate, budget exhausted, leaves0, open boxes12.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/agents/c7-a-w2/scripts/bnb_n2.py
  - runs/phase12/pod_a_algebraic/agents/c7-a-w2/README.md §2
  - runs/phase12/pod_v_verify/c7-v-w4/outputs/w2_bnb_probe.json
- **Laws checked:**
  - q(l+d) expansion; d>=0,A>=0 =>d^TAd>=0
  - inner linear minimization over box-slice exact fractional knapsack
  - midpoint boxes cover; pruning safe
- **Exact checks / receipts:**
  - Code inspection w2 bnb_n2.py; rational Fraction operations; my probe reproduces nodes60 open12. Method valid; only per-box lower bounds. See A12-04 for invalid global LB aggregation.
- **Proof gaps:**
  - Naive monotone box bound far too weak; tree not exhausted; no global cert; needs tighter alphaBB/K1/SOS/symmetry.
- **Prior-art note:**
  - Wildcard computational 3; phase12 w2.

### A12-04 — MAJOR AUDIT FINDING — reported 'certified_global_LB=1/16=0.0625' (w2 JSON/README, w5 audit, root §0/§3, gaps .028663/.029765/.030757) is INVALID. w2 code sets certified=max LB ever seen among generated boxes (`if float(lb)>float(certified): certified=lb`), not min over open leaves. With incomplete tree, valid global LB = min over open boxes. I reproduced w2 algorithm exactly at60 nodes: for each s=.56/.58/.60, open_boxes=12, min_open_heap_LB=0.0, max_seen_LB=.0625, reported certified_global_LB=.0625. Some open boxes still have LB 0, so the tree has NOT raised the global lower bound above initial 0. w5 `bound_validity` claim that 'reported LB 1/16 valid... certified update can only understate not overstate' is false; root and w5 missed it. True rigorous global lower bound from this B&B run is 0 (or initial root LB0); reported 1/16 is max-seen overclaim and must be retracted/corrected. Overall conclusion 'no finite certificate / naive B&B too weak' remains true and is stronger (no LB improvement at all). The separate Phase11 w5 exact rational lower m2(s)>=.0908519569864053 remains valid (A12-05) but does not come from this B&B.

- **Pod/source:** A  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OVERCLAIM / INVALID CERTIFIED LB IN W2,W5,ROOT: REPORTED 1/16 IS MAX SEEN NOT VALID GLOBAL LB; TRUE B&B LB REMAINS0; RETRACT .0625 AND GAPS .0287; NO-CERTIFICATE CONCLUSION STANDS; SEPARATE PHASE11 RATIONAL BOUND UNAFFECTED  |  **Auditor:** c7-v-w4
- **Claim:** MAJOR AUDIT FINDING — reported 'certified_global_LB=1/16=0.0625' (w2 JSON/README, w5 audit, root §0/§3, gaps .028663/.029765/.030757) is INVALID. w2 code sets certified=max LB ever seen among generated boxes (`if float(lb)>float(certified): certified=lb`), not min over open leaves. With incomplete tree, valid global LB = min over open boxes. I reproduced w2 algorithm exactly at60 nodes: for each s=.56/.58/.60, open_boxes=12, min_open_heap_LB=0.0, max_seen_LB=.0625, reported certified_global_LB=.0625. Some open boxes still have LB 0, so the tree has NOT raised the global lower bound above initial 0. w5 `bound_validity` claim that 'reported LB 1/16 valid... certified update can only understate not overstate' is false; root and w5 missed it. True rigorous global lower bound from this B&B run is 0 (or initial root LB0); reported 1/16 is max-seen overclaim and must be retracted/corrected. Overall conclusion 'no finite certificate / naive B&B too weak' remains true and is stronger (no LB improvement at all). The separate Phase11 w5 exact rational lower m2(s)>=.0908519569864053 remains valid (A12-05) but does not come from this B&B.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/agents/c7-a-w2/outputs/bnb_n2.json
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/outputs/phase12_verification.json
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md §0,§3
  - runs/phase12/pod_v_verify/c7-v-w4/outputs/w2_bnb_probe.json
  - runs/phase12/pod_v_verify/c7-v-w4/outputs/w2_bnb_probe.log
- **Laws checked:**
  - global LB of incomplete branch-and-bound tree = min LB over all open leaves; max seen is not valid unless tree exhausted or proven partition
  - actual open heap from exact reproduction has min0.0
- **Exact checks / receipts:**
  - outputs/w2_bnb_probe.json from patched copy of w2 bnb_n2.py: nodes60, open_boxes12, min_open_heap_LB 0.0, max_seen_LB .0625, certified_global_LB .0625 for all three s. Matches original output .0625/open12 and w5 reproduction. min open0 => reported .0625 invalid. This is exact-code reproduction (Fraction); no ambiguity. Also w2 README table open boxes61 vs JSON12 stale (w5 noted); root uses12.
- **Proof gaps:**
  - No finite certificate; incorrect LB aggregation; need min-over-open leaves and much tighter relaxation; entropy/n2 global open.
- **Prior-art note:**
  - Phase12 w2; w5 audit missed; root repeats.

### A12-05 — n=2 global optimality remains OPEN after phase12: exact rational KKT candidates at .56/.58/.60 are feasible upper bounds/local strict minima (Phase11); K1 brackets widths 8.26e-5/.58 3.11e-4/.60 4.92e-4; K1 exact rational only at .60 prior; .56/.58 K1 numeric; Phase11 w5 rigorous exact rational all-window lower bound m_rat=.0908519569864053 remains the strongest proven rational global LB (not from B&B); B&B 60-node run gives no improvement (true LB0); no finite global certificate; no counterexample to global optimality. Need tighter alphaBB/interval-Hessian, exact rational K1/K2 SOS + symmetry/face, or support-orbit exclusion. Corridor unchanged; no Theta bound.

- **Pod/source:** A  |  **Verdict class:** **OPEN**  |  **Raw verdict:** PRIOR/OPEN: N=2 GLOBAL NOT CERTIFIED; NO FINITE INTERVAL CERTIFICATE; STRONGEST PROVEN RATIONAL LB .0908519569864053 (PHASE11); NO COUNTEREXAMPLE  |  **Auditor:** c7-v-w4
- **Claim:** n=2 global optimality remains OPEN after phase12: exact rational KKT candidates at .56/.58/.60 are feasible upper bounds/local strict minima (Phase11); K1 brackets widths 8.26e-5/.58 3.11e-4/.60 4.92e-4; K1 exact rational only at .60 prior; .56/.58 K1 numeric; Phase11 w5 rigorous exact rational all-window lower bound m_rat=.0908519569864053 remains the strongest proven rational global LB (not from B&B); B&B 60-node run gives no improvement (true LB0); no finite global certificate; no counterexample to global optimality. Need tighter alphaBB/interval-Hessian, exact rational K1/K2 SOS + symmetry/face, or support-orbit exclusion. Corridor unchanged; no Theta bound.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md §0,§3
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/outputs/n2_certification.json
  - runs/phase12/pod_v_verify/c7-v-w4/outputs/w2_bnb_probe.json
- **Laws checked:**
  - candidate upper bounds exact feasible; K1/K2 not closed; B&B no cert; phase11 rational bound valid separately
  - no counterexample claimed
- **Exact checks / receipts:**
  - Read root/w5/w2; phase11 receipts remain; our probe refutes B&B LB1/16. n2 global open; no certified counterexample.
- **Proof gaps:**
  - Global n2 gap; K1 .56/.58 numeric; need tighter relaxation/exhaustive support; no Theta.
- **Prior-art note:**
  - Phase11 n2 rational bound/SOSC; phase12 B&B negative.

### A12-06 — Entropy-gap status phase12: no proof any positive uniform c/β or H≥(17/16)L_n; no certified counterexample. Phase11 CE uniform positivity already refuted (uniform global minimizers n≥2 negative CE); Gibbs variational local dual cannot prove lower floor (only upper bounds); Fourier-width sufficient condition refuted n=3; B&B unrelated/no cert. Direct u1-face collision/entropy floors remain open; known candidates pass; actual gaps positive. No new Theta(C7) bound; no finite-only Theta.

- **Pod/source:** A  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / HONEST NEGATIVE: ENTROPY GAP UNPROVED; GIBBS/FOURIER ROUTES INSUFFICIENT/REFUTED; NO COUNTEREXAMPLE; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Entropy-gap status phase12: no proof any positive uniform c/β or H≥(17/16)L_n; no certified counterexample. Phase11 CE uniform positivity already refuted (uniform global minimizers n≥2 negative CE); Gibbs variational local dual cannot prove lower floor (only upper bounds); Fourier-width sufficient condition refuted n=3; B&B unrelated/no cert. Direct u1-face collision/entropy floors remain open; known candidates pass; actual gaps positive. No new Theta(C7) bound; no finite-only Theta.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md §0,§4
  - runs/phase12/pod_a_algebraic/PHASE12_BLOCKER.md
- **Laws checked:**
  - local Gibbs upper-bound direction; Fourier-width counterexample; no new lower floor proof
  - no counterexample to collision/entropy floor found
- **Exact checks / receipts:**
  - Read root/blocker; phase11 CE obstruction remains; phase12 results consistent no proof/no counterexample. Corridor unchanged.
- **Proof gaps:**
  - All-n entropy gap/collision floor; no new mechanism; s>u1 open; no Theta.
- **Prior-art note:**
  - Phase11 CE obstruction; phase12 Gibbs/Fourier.

### A12-07 — Pod A phase12 root/docs/overclaim audit: PHASE12_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, STATUS present by16:54; lead+w1-w5 outputs/READMEs present. Root correctly flags Gibbs direction and Fourier-width w3 stale discrepancy (uses recomputed .3722/2.9342), honestly says no finite n2/entropy certificate, no Theta, corridor unchanged. BUT root §0/§3 repeats invalid certified global LB1/16=.0625 and gaps .0287; w2 README/JSON and w5 bound_validity also claim it; my exact probe shows min open heap LB=0.0 -> overclaim/invalid aggregation (A12-04). w2 README table open_boxes61 vs JSON12 stale (w5 noted). w3 README/notes stale numbers .4246/2.8025 and 'no counterexample' note inconsistent with current vector; root notes, use vector. No material overclaim on Gibbs direction/no-cert/no-Theta, but LB1/16 must be retracted/corrected; conclusion naive B&B too weak becomes even stronger.

- **Pod/source:** A  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** VALID DOC AUDIT WITH OVERCLAIM FLAG: ROOT/W2/W5 CERTIFIED LB1/16 INVALID; STALE W3 NUMBERS/OPEN_BOXES NOTE; OTHERWISE HONEST/NO CERT/NO THETA  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase12 root/docs/overclaim audit: PHASE12_RESULTS.md, BLOCKER, LEDGER, ROSTER, POD_REPORT, STATUS present by16:54; lead+w1-w5 outputs/READMEs present. Root correctly flags Gibbs direction and Fourier-width w3 stale discrepancy (uses recomputed .3722/2.9342), honestly says no finite n2/entropy certificate, no Theta, corridor unchanged. BUT root §0/§3 repeats invalid certified global LB1/16=.0625 and gaps .0287; w2 README/JSON and w5 bound_validity also claim it; my exact probe shows min open heap LB=0.0 -> overclaim/invalid aggregation (A12-04). w2 README table open_boxes61 vs JSON12 stale (w5 noted). w3 README/notes stale numbers .4246/2.8025 and 'no counterexample' note inconsistent with current vector; root notes, use vector. No material overclaim on Gibbs direction/no-cert/no-Theta, but LB1/16 must be retracted/corrected; conclusion naive B&B too weak becomes even stronger.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
  - runs/phase12/pod_a_algebraic/POD_REPORT.md
  - runs/phase12/pod_a_algebraic/PHASE12_LEDGER.md
  - runs/phase12/pod_a_algebraic/agents/c7-a-w5/outputs/phase12_verification.json
- **Laws checked:**
  - root vs receipts; distinguish valid method from invalid global LB aggregation; exact vs stale docs
- **Exact checks / receipts:**
  - Root present read; probe outputs/w2_bnb_probe.json min_open_heap_LB0.0 vs reported .0625; audit_fourier_width.out matches root recompute .3722/2.9342. Correct claims verified; LB overclaim flagged.
- **Proof gaps:**
  - Correct LB aggregation/no finite cert; entropy gaps open; no Theta.
- **Prior-art note:**
  - Phase12 Pod A root.

### A12-08 — Pod A phase12 overall: Gibbs local variational dual is wrong direction for lower floor (only upper bounds); Fourier-width wildcard refuted at n=3 (R=.3722<1); rational B&B method valid but far too weak, and reported certified LB1/16 is invalid (true LB0); no finite exact n=2 certificate, no entropy-gap proof, no certified counterexample; n2 global and floors open; corridor unchanged; no strict Theta bound; H3/closure unchanged.

- **Pod/source:** A  |  **Verdict class:** **OVERCLAIM**  |  **Raw verdict:** OPEN / HONEST NEGATIVE OVERALL, WITH B&B LB OVERCLAIM FLAGGED; NO COMPLETE PROOF OF THETA(C7); NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** Pod A phase12 overall: Gibbs local variational dual is wrong direction for lower floor (only upper bounds); Fourier-width wildcard refuted at n=3 (R=.3722<1); rational B&B method valid but far too weak, and reported certified LB1/16 is invalid (true LB0); no finite exact n=2 certificate, no entropy-gap proof, no certified counterexample; n2 global and floors open; corridor unchanged; no strict Theta bound; H3/closure unchanged.
- **Evidence files:**
  - runs/phase12/pod_a_algebraic/PHASE12_RESULTS.md
- **Laws checked:**
  - all outcomes independently checked; invalid B&B LB corrected
  - no unconditional Theta
- **Exact checks / receipts:**
  - Receipts audit_fourier_width.out/w2_bnb_probe.json; root/w1-w5 read; no proof/no cert counterexample; corridor unchanged.
- **Proof gaps:**
  - n2 global; entropy/collision floors; tighter B&B/K2; all-n proof.
- **Prior-art note:**
  - Phase11; phase12 Pod A.

### ALL12-01 — FINAL ANSWER phase12: NO complete proof of Theta(C7) exists in audited Pod A phase12 material; no finite exact n=2 global certificate, no entropy-gap proof, no certified counterexample. Gibbs variational local dual gives only UPPER bounds on min entropy (D=H+KL>=H); local classes values >ln49, at p_H D=ln343; direction cannot certify lower floor. Fourier-width wildcard REFUTED at n=3: independent recompute from saved LP vector S2=.0132909041, R=.3722007922<1, H2(q)=2.934231955>ln7, H2(p)=4.320675382>floor3.891820298, sum7.2549>=ln343; collision bound still holds on witness (S2<1/49); route dead; w3 stale .4246 note superseded. Rational interval B&B box relaxation exact/valid (Fraction fractional-knapsack LB, exact midpoint cover, valid pruning), but 60-node run yields NO valid positive global LB: reported certified_global_LB=1/16=.0625 in w2/w5/root is INVALID (max seen, not min open leaves); my exact reproduction shows open_boxes12, min_open_heap_LB=0.0, max_seen=.0625 at all three s; true B&B LB remains0; retract1/16 and gaps .0287; no-certificate conclusion stands stronger. n2 global open; K1 gaps8.26e-5/3.11e-4/4.92e-4; phase11 rigorous rational LB m2>=.0908519569864053 valid separately; no counterexample. Entropy gap open/no proof/no counterexample; CE uniform positivity refuted prior. No new G_p/Q_H/Theta; H3 unchanged; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta. Pod A root mostly honest but repeats invalid B&B LB and has stale w3 numbers; flagged.

- **Pod/source:** ALL  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** OPEN / EXPLICIT NO COMPLETE PROOF; GIBBS LOCAL DUAL WRONG DIRECTION; FOURIER-WIDTH REFUTED N3; RATIONAL B&B VALID BUT NO CERTIFICATE AND REPORTED LB1/16 OVERCLAIM/INVALID (TRUE0); N2/ENTROPY OPEN; NO THETA BOUND  |  **Auditor:** c7-v-w4
- **Claim:** FINAL ANSWER phase12: NO complete proof of Theta(C7) exists in audited Pod A phase12 material; no finite exact n=2 global certificate, no entropy-gap proof, no certified counterexample. Gibbs variational local dual gives only UPPER bounds on min entropy (D=H+KL>=H); local classes values >ln49, at p_H D=ln343; direction cannot certify lower floor. Fourier-width wildcard REFUTED at n=3: independent recompute from saved LP vector S2=.0132909041, R=.3722007922<1, H2(q)=2.934231955>ln7, H2(p)=4.320675382>floor3.891820298, sum7.2549>=ln343; collision bound still holds on witness (S2<1/49); route dead; w3 stale .4246 note superseded. Rational interval B&B box relaxation exact/valid (Fraction fractional-knapsack LB, exact midpoint cover, valid pruning), but 60-node run yields NO valid positive global LB: reported certified_global_LB=1/16=.0625 in w2/w5/root is INVALID (max seen, not min open leaves); my exact reproduction shows open_boxes12, min_open_heap_LB=0.0, max_seen=.0625 at all three s; true B&B LB remains0; retract1/16 and gaps .0287; no-certificate conclusion stands stronger. n2 global open; K1 gaps8.26e-5/3.11e-4/4.92e-4; phase11 rigorous rational LB m2>=.0908519569864053 valid separately; no counterexample. Entropy gap open/no proof/no counterexample; CE uniform positivity refuted prior. No new G_p/Q_H/Theta; H3 unchanged; corridor unchanged3.2588407547461085<Theta(C7)<=3.3176672073940954; no finite-only Theta. Pod A root mostly honest but repeats invalid B&B LB and has stale w3 numbers; flagged.
- **Evidence files:**
  - runs/phase12/pod_v_verify/c7-v-w4/submission.md
  - runs/phase12/pod_v_verify/c7-v-w4/outputs/
- **Laws checked:**
  - Gibbs variational direction upper bound
  - Fourier-width equivalence/R<1 counterexample; collision bound remains
  - B&B per-box bound valid vs global LB aggregation invalid; true LB=min open=0
  - no unconditional Theta; corridor unchanged
- **Exact checks / receipts:**
  - Independent outputs audit_fourier_width.out (R .37220079224, H2q2.93423196, H2p4.32067538, sum7.25490734, S2.013290904) and w2_bnb_probe.json (all s min_open_heap_LB0.0, max_seen.0625). Read root/w1-w5; invalid certified LB overclaim identified; no complete proof; no certified counterexample; no finite certificate; no Theta bound.
- **Proof gaps:**
  - No finite B&B certificate; invalid LB aggregation reported; n2 global/K1 gaps; entropy/collision floors; no all-n proof; no Theta.
- **Prior-art note:**
  - Phase11; wildcard ideas; phase12 Pod A.

### P12-FOURIER-WIDTH-REFUTED — Wildcard Fourier-width lemma: for p∈P_n at u1, H2(q)<= (n/3)ln7 (qξ=|p̂|²/||p̂||²); equivalently lower quartic Σ|p̂|⁴>=7^{5n/3}||p||⁴; would imply collision ||p||²<=7^{-2n/3}.

- **Pod/source:** Pod E root/w1-w5, Pod A w3, Pod V w3 + my independent DFT check  |  **Verdict class:** **REFUTED**  |  **Raw verdict:** REFUTED WILDCARD FOURIER-WIDTH/QUARTIC LOWER LEMMA FOR ALL N>=1 VIA P1^⊗N,P2,P1^3,P1⊗P2,LP VERTICES; TRUE COLLISION BOUND STILL OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Wildcard Fourier-width lemma: for p∈P_n at u1, H2(q)<= (n/3)ln7 (qξ=|p̂|²/||p̂||²); equivalently lower quartic Σ|p̂|⁴>=7^{5n/3}||p||⁴; would imply collision ||p||²<=7^{-2n/3}.
- **Laws checked:**
  - false_at_all_n
  - n3_LP
  - scope
  - hygiene
- **Exact checks / receipts:**
  - independent p2 H2q1.80688767>1.29727343; p1 etc from Pod E/root; LP vertices fail; tensor all n
  - Rényi uncertainty holds, collision passes; lower quartic false; wildcard route REFUTED
  - no counterexample to true collision/entropy gap
- **Proof gaps:**
  - collision/entropy gap unproved; no alternative Fourier-width proof; no Θ movement
- **Prior-art note:**
  - Fourier uncertainty classical; wildcard proposal only
- **Notes:**
  - independent p2 H2q1.80688767>1.29727343; p1 etc from Pod E/root; LP vertices fail; tensor all n
  - Rényi uncertainty holds, collision passes; lower quartic false; wildcard route REFUTED
  - no counterexample to true collision/entropy gap

### P12-GIBBS-VARIATIONAL-DUAL — Wildcard Gibbs variational dual with local 1/2-body potentials for u1 entropy floor: can it prove H>=floor or find counterexample?

- **Pod/source:** Pod A w1/w5/w4 + my direction audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE/OBSTRUCTION: GIBBS VARIATIONAL DUAL CANNOT CERTIFY ENTROPY FLOOR; LOCAL POTENTIALS FAR FROM TIGHT (BEST N3~4.57>3.89); NO COUNTEREXAMPLE FOUND  |  **Auditor:** c7-v-w5
- **Claim:** Wildcard Gibbs variational dual with local 1/2-body potentials for u1 entropy floor: can it prove H>=floor or find counterexample?
- **Laws checked:**
  - direction
  - numbers
- **Exact checks / receipts:**
  - Gibbs direction is upper bound; local best >ln49 at n3, >floor n2; no D<target
  - w1 README corrects STATUS/wildcard misinterpretation; no proof/no counterexample
- **Proof gaps:**
  - local/nonlocal potentials needed; no lower-bound Gibbs inequality; floor open
- **Prior-art note:**
  - Gibbs variational principle standard
- **Notes:**
  - Gibbs direction is upper bound; local best >ln49 at n3, >floor n2; no D<target
  - w1 README corrects STATUS/wildcard misinterpretation; no proof/no counterexample

### P12-M4-QUOTIENT — Wildcard m=4 theta-tight independent-line quotients Q_H=C7^⊠4/H: five orbit types theta=theta^4/7; exact alpha five; alpha(Q_H^2)>=300; new finite lower bounds/theta tightness.

- **Pod/source:** Pod L w1-w5, Pod S w3/w5, Pod V w3 + my orbit/rate audit  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID PARTIAL: QUOTIENT THETA VALUES/ORBITS VERIFIED; NEW FINITE LIFT105 RATE3.201 FINITE BELOW CARRIED LOWER; EXACT ALPHA TIGHT QUOTIENTS/ALPHAQH2 AND THETA TIGHTNESS OPEN; WILDCARD FIVE-ORBIT COUNT CORRECTED  |  **Auditor:** c7-v-w5
- **Claim:** Wildcard m=4 theta-tight independent-line quotients Q_H=C7^⊠4/H: five orbit types theta=theta^4/7; exact alpha five; alpha(Q_H^2)>=300; new finite lower bounds/theta tightness.
- **Laws checked:**
  - orbits
  - alpha
  - finitelower
- **Exact checks / receipts:**
  - 8 orbits not5; 6 theta-tight exact values; missing tight type in Pod S/L w5 analyses
  - exact alpha only non-tight type0=10; tight alpha MILP time-limited14/15 no exact
  - new lift105 rate3.201085873<carried3.25884; no alphaQH2>=300; no theta tightness proof
- **Proof gaps:**
  - alpha six tight quotients unknown; no exact theta-tight proof; no Θ(C7) movement
- **Prior-art note:**
  - wildcard computational proposal; Pod L phase12
- **Notes:**
  - 8 orbits not5; 6 theta-tight exact values; missing tight type in Pod S/L w5 analyses
  - exact alpha only non-tight type0=10; tight alpha MILP time-limited14/15 no exact
  - new lift105 rate3.201085873<carried3.25884; no alphaQH2>=300; no theta tightness proof

### P12-N2-INTERVAL-BNB — Wildcard proof-carrying interval branch-and-bound for exact n2 global optimum/max norm; claims/certificates?

- **Pod/source:** Pod A w2/w5 + my read  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID NEGATIVE: NAIVE RATIONAL BOX B&B INSUFFICIENT; N2 GLOBAL EXACT CERTIFICATE NOT ATTAINED; OPEN  |  **Auditor:** c7-v-w5
- **Claim:** Wildcard proof-carrying interval branch-and-bound for exact n2 global optimum/max norm; claims/certificates?
- **Laws checked:**
  - method
  - results
- **Exact checks / receipts:**
  - rigorous LB only.0625 after60 nodes; far below candidate; no cert
  - exact KKT upper candidates valid; K1 brackets small gaps but global open; no counterexample
- **Proof gaps:**
  - tight interval αBB/K2 needed; no global n2 certificate; no proof
- **Prior-art note:**
  - Pod A phase11/12
- **Notes:**
  - rigorous LB only.0625 after60 nodes; far below candidate; no cert
  - exact KKT upper candidates valid; K1 brackets small gaps but global open; no counterexample

### P12-CARRIED-ALPHA-THETA — carried alpha(Q_H^2)=21, theta(Q),Theta(C7) status.

- **Pod/source:** carried Phase9 alpha=21 + Phase12 finite lower; no Pod T/L alpha claim  |  **Verdict class:** **VALID_FRAGMENT**  |  **Raw verdict:** VALID CARRIED FINITE THEOREM; NO ASYMPTOTIC THETA CLAIM  |  **Auditor:** c7-v-w5
- **Claim:** carried alpha(Q_H^2)=21, theta(Q),Theta(C7) status.
- **Laws checked:**
  - alpha
  - theta
  - lower
- **Exact checks / receipts:**
  - alpha=21 carried finite; no new alpha claim
  - theta(Q),Theta(C7) open; finite lower3.201 below carried3.25884
  - no Pod T
- **Proof gaps:**
  - theta-tightness/all-n rate open; no corridor movement
- **Prior-art note:**
  - Phase9 alpha
- **Notes:**
  - alpha=21 carried finite; no new alpha claim
  - theta(Q),Theta(C7) open; finite lower3.201 below carried3.25884
  - no Pod T

### P12-PRIOR-ART-HYGIENE — Prior art/novelty/hygiene/errata.

- **Pod/source:** c7-v-w5 prior art/hygiene  |  **Verdict class:** **PRIOR_ART**  |  **Raw verdict:** PRIOR_ART/HYGIENE  |  **Auditor:** c7-v-w5
- **Claim:** Prior art/novelty/hygiene/errata.
- **Laws checked:**
  - prior
  - hygiene
- **Exact checks / receipts:**
  - prior classical/internal
  - hygiene flags listed; stale Pod A w3 note corrected; Gibbs direction corrected; orbit count/tight types corrected
  - no complete proof
- **Proof gaps:**
  - none
- **Prior-art note:**
  - carried
- **Notes:**
  - prior classical/internal
  - hygiene flags listed; stale Pod A w3 note corrected; Gibbs direction corrected; orbit count/tight types corrected
  - no complete proof

## 2. Pod document coverage (what was read/audited)

- **pod_s_spectral** (18 candidate-bearing docs): `pod_s_spectral/BLOCKER.md`, `pod_s_spectral/LEDGER.md`, `pod_s_spectral/POD_REPORT.json`, `pod_s_spectral/POD_REPORT.md`, `pod_s_spectral/README.md`, `pod_s_spectral/lead/README.md`, `pod_s_spectral/lead/submission.md`, `pod_s_spectral/w1_lines_graphs/README.md`, `pod_s_spectral/w1_lines_graphs/submission.md`, `pod_s_spectral/w2_theta_quotients/README.md`, `pod_s_spectral/w2_theta_quotients/submission.md`, `pod_s_spectral/w3_alpha_quotients/README.md`, `pod_s_spectral/w3_alpha_quotients/outputs/04_summary.json`, `pod_s_spectral/w3_alpha_quotients/submission.md`, `pod_s_spectral/w4_tightness/README.md`, `pod_s_spectral/w4_tightness/submission.md`, `pod_s_spectral/w5_phase12_audit/README.md`, `pod_s_spectral/w5_phase12_audit/submission.md`
- **pod_t_tensor** (0 candidate-bearing docs): _none_
- **pod_l_lower** (20 candidate-bearing docs): `pod_l_lower/BLOCKER.md`, `pod_l_lower/LEDGER.md`, `pod_l_lower/POD_REPORT.json`, `pod_l_lower/POD_REPORT.md`, `pod_l_lower/members/c7-l-w1/README.md`, `pod_l_lower/members/c7-l-w1/outputs/phase12_summary.json`, `pod_l_lower/members/c7-l-w1/submission.json`, `pod_l_lower/members/c7-l-w2/README.md`, `pod_l_lower/members/c7-l-w2/outputs/phase12_summary.json`, `pod_l_lower/members/c7-l-w2/submission.json`, `pod_l_lower/members/c7-l-w3/README.md`, `pod_l_lower/members/c7-l-w3/outputs/phase12_summary.json`, `pod_l_lower/members/c7-l-w3/submission.json`, `pod_l_lower/members/c7-l-w4/README.md`, `pod_l_lower/members/c7-l-w4/submission.json`, `pod_l_lower/members/c7-l-w5/README.md`, `pod_l_lower/members/c7-l-w5/outputs/p12_summary.txt`, `pod_l_lower/members/c7-l-w5/submission.json`, `pod_l_lower/members/c7-pod-l/README.md`, `pod_l_lower/members/c7-pod-l/submission.json`
- **pod_e_entropy** (24 candidate-bearing docs): `pod_e_entropy/BLOCKER.md`, `pod_e_entropy/LEDGER.md`, `pod_e_entropy/PHASE12_BRIEF.md`, `pod_e_entropy/POD_REPORT.json`, `pod_e_entropy/POD_REPORT.md`, `pod_e_entropy/members/c7-e-w1/README.md`, `pod_e_entropy/members/c7-e-w1/README_phase11.md`, `pod_e_entropy/members/c7-e-w1/outputs/entropy_floor_candidate.json`, `pod_e_entropy/members/c7-e-w1/outputs/spectral_candidate_tests.json`, `pod_e_entropy/members/c7-e-w1/submission.json`, `pod_e_entropy/members/c7-e-w1/submission_phase11.json`, `pod_e_entropy/members/c7-e-w2/README.md`, `pod_e_entropy/members/c7-e-w2/submission.json`, `pod_e_entropy/members/c7-e-w3/README.md`, `pod_e_entropy/members/c7-e-w3/submission.json`, `pod_e_entropy/members/c7-e-w4/README.md`, `pod_e_entropy/members/c7-e-w4/submission.json`, `pod_e_entropy/members/c7-e-w5/README.md`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase12_report.json`, `pod_e_entropy/members/c7-e-w5/outputs/ptc_phase12_report.txt`, `pod_e_entropy/members/c7-e-w5/submission.json`, `pod_e_entropy/members/c7-pod-e/README.md`, `pod_e_entropy/members/c7-pod-e/outputs/lead_phase12_summary.json`, `pod_e_entropy/members/c7-pod-e/submission.json`
- **pod_a_algebraic** (16 candidate-bearing docs): `pod_a_algebraic/PHASE12_BLOCKER.md`, `pod_a_algebraic/PHASE12_LEDGER.md`, `pod_a_algebraic/POD_REPORT.json`, `pod_a_algebraic/POD_REPORT.md`, `pod_a_algebraic/agents/c7-a-w1/README.md`, `pod_a_algebraic/agents/c7-a-w1/submission.json`, `pod_a_algebraic/agents/c7-a-w2/README.md`, `pod_a_algebraic/agents/c7-a-w2/submission.json`, `pod_a_algebraic/agents/c7-a-w3/README.md`, `pod_a_algebraic/agents/c7-a-w3/submission.json`, `pod_a_algebraic/agents/c7-a-w4/README.md`, `pod_a_algebraic/agents/c7-a-w4/submission.json`, `pod_a_algebraic/agents/c7-a-w5/README.md`, `pod_a_algebraic/agents/c7-a-w5/submission.json`, `pod_a_algebraic/agents/lead/README.md`, `pod_a_algebraic/agents/lead/submission.json`

## 3. Root causes of failure / synthesis

See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.


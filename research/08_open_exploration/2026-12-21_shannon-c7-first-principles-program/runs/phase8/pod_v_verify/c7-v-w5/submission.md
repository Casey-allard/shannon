# c7-v-w5 Phase-8 submission — u1-face floors, Pod E entropy-gap, alpha(Q_H^2), prior art

**No complete proof; corridor unchanged.** NO complete proof; corridor unchanged. u1-face entropy/norm-floor conjectures: no counterexample n<=3 in my independent LP/Frank-Wolfe (n1 7 vertices max norm².230851<.273276,minH1.527638>1.297273; n2 248 LP max norm².061394<.074680,minH2.88387>2.59455; n3 max norm²=1/49=.020408163 exact equality H=ln49=3.8918203 at hyperplane, all samples>=, no violation). Pod E/S agree n2 best norm².063173<.074680,n3 equality; nonlinear extreme points exist, finite sampling not proof. Stronger Rényi2 norm floor unproved all P_n; weak H floor unproved; linear relaxations max-atom/autocorr give θ^{-n}>target too weak. Pod E phase8 no entropy-gap proof H>=17/16 L_n; valid reductions; w4 corrected phase7 p_H tie artifact: p1⊗p2 has lower energy at .5552/.556, pH not global s>u1; global TRMI open strictly (u1,.6]. alpha(Q_H^2): no new 22-set/no alpha=21 proof; interval remains {21,22}; known90 reps all size22 sum orbit sizes23912; w5 SA2.24M steps no new pattern,5 sampled known lifts UNSAT; w3 B&B/w4 split_k/w1 MILP time-limited incomplete; lead fixedW only a1,a2 partial; any alpha=21 claim would be overclaim. Pod T phase8 absent. No complete proof; Pod S lead .npy hygiene flag.


## P8-U1-FACE-FLOORS — OPEN/NO COUNTEREXAMPLE: conjectures hold all sampled small-n vertices and known nonlinear points; unproved all P_n

**Pod:** c7-v-w5 independent search + Pod E w2/w3/w4 + Pod S w2/w3/w4  
**Claim:** u1-face (nonlinear) entropy floor H(p)>=(2/3)n ln7 and stronger norm/Rényi2 floor ||p||_2²<=7^{-2n/3} for all p∈P_n=kerR_n∩Δ; any counterexample or exact certificate small n?

**Checks:**
- `my_independent_search`: n=1 LP random objectives: 7 unique vertices, max ||p||²=.2308510081 < target .2732758833, min H=1.5276377848 > floor1.2972734327; 0 violations. n=2: exact kernel dim25/affine24; 250 random LP vertices (248 unique) max ||p||²=.0613941105, min H=2.8838684685 > floor2.5945468654; Frank-Wolfe max ||p||²=.0608110072, min H2.8997043555; 0 violations. n=3: kernel219/affine218; 120 random LP vertices (support125) max ||p||²=.0137529071, minH4.4628253; Frank-Wolfe from uniform/LP/H/random reaches p_H uniform on H={x0+2x1+3x2=0}: ||p||²=1/49=.02040816327 EXACTLY target7^{-2}, H=ln49=3.8918202981 EXACTLY floor (2/3)*3ln7, support49, face residual3.1e-17; best norm²=1/49, minH=ln49; 0 violations. Frank-Wolfe monotone norm increases (convex maximization) stopped at local/extreme points; LP vertices support25/125.
- `crosscheck`: Pod E w2: n2 400 random LP vertices max norm².0610242; n3 357 points max norm²1/49 equality; n4 40 hyperplanes+80k products max norm².00471125<7^{-8/3}=.00923? (n4 target) and min H5.419458>5.18909; n5 samples pass. Pod E w3: n2 max .0631731563 (p2), n3 max1/49 at H. Pod S w2: n2 300+4000 vertices minH~2.8465-2.90, max norm².0613-.06317<.0746797; n3 120 vertices+local minH4.4348>3.89182; direct sum equality H=ln49. Pod S w3: n2 sampled max norm².0613-.06317, n3 equality1/49; coset mixtures decrease norm²/increase H. Pod S w4: n2 sampled max .0631732, n3 FW p_H equality; n1 exact .230851/.1.527638. Consistent; no counterexample n<=3; n4 full face not enumerated (dim1776,N2401); products/structured pass only.
- `structure`: P_n affine dims 7^n−5^n (2,24,218); extreme points support≤5^n; entropy minimum at extreme; linear-code direct sums attain equality n multiples3; nonlinear extreme points exist (e.g. n2 p2 support21 H2.8465; n3 support125 vertices); finite sampling is NOT proof.
- `conjecture_status`: OPEN; finite LP/FW samples support but do not prove. Stronger norm/Rényi2 floor unproved; weak H floor unproved for all nonlinear P_n. No exact certificate found.

**Exact checks/outcomes:**
- independent n1/n2/n3 LP/FW: 0 violations; n3 exact equality p_H norm²1/49,Hln49; n1/n2 strict margins
- crosschecks Pod E/S agree best known norm² n2 .063173<.074680, n3=1/49, n1 .230851<.273276
- no counterexample n<=3; n4 full face unsearched; no proof all n; nonlinear exact certificate none

**Verdict:** OPEN/NO COUNTEREXAMPLE: conjectures hold all sampled small-n vertices and known nonlinear points; unproved all P_n
**Proof gaps:** no all-n proof; finite sampling not exhaustive; n4+ full face open; nonlinear extreme points not covered by linear-code method
**Prior art:** linear-code equality prior phase7; u1 face prior phase6/7
**Receipts:** outputs/u1_face_lp_vertices_n2.json; outputs/u1_face_lp_vertices_n3.json; outputs/u1_face_frankwolfe.json; outputs/known90_and_n1_check.txt

## P8-ENTROPY-GAP-POD-E — OPEN/NEGATIVE: no entropy-gap proof; no counterexample; valid correction of phase7 numeric tie

**Pod:** Pod E phase8 PHASE8_RESULTS/w1/w3/w4/w5  
**Claim:** Entropy-gap lemma H(p)>=(17/16)L_n for all window global minimizers; sufficient H2/collision q_x<=m^{1/16} or ||p||²<=m^{17/16}; or constant floor H>=(2/3)nln7; no proof/counterexample.

**Checks:**
- `status`: Pod E PHASE8_RESULTS 15:55: NO proof of H>=(17/16)L_n or H>=(2/3)nln7 or H2 floor; no certified-global violation. All known window candidates pass; outside-window crystals fail.
- `reductions`: Iq=L_n−nΛln(1/s)<=L_n; H>=(17/16)L_n => nΔ=H−L_n>=L_n/16>=Iq/16 => TRMI(1/16) at all window global minimizers => conditional Theta<=3.3141480544 via Phase7 integration. H>=H2=L_n+ln(1/qx); H2>=(17/16)L_n ⇔ qx<=m_n^{1/16} ⇔ ||p||²<=m_n^{17/16}. Constant floor H>=(17/16)nlnθ=1.27421575n sufficient; H>=(2/3)nln7=1.29727343n stronger gives beta0=.08172656>1/16. Any H>=L_n+c n gives beta<=c/lnθ; beta1/16 needs c>=lnθ/16=.07495386797.
- `u1_face_only`: ||p||²<=7^{-2n/3} is u1 face only; s>u1 global minimizers not in kerR_n; separate missing lemma. Tightest u1 hyperplane n3: H=H2=ln49=3.89182030,L=3lnθ=3.59778566,gap17=.06917303,norm²1/49=.02040816<=m^{17/16}=.02186983 margin.00146167,qx=.74525068<=m^{1/16}=.79862674; equality H/H2 at u1. Outside s=.7 crystal fails target gap17−.004812, H/n1.24086<1.297273; window essential.
- `global_search_correction`: Pod E w4 phase8 RESULT: previous phase7 w4 global_search p_H tie at s=.5552-.57 was ARTIFACT. Direct energies s=.5552 E(p_H)=.0273934186371 vs E(p1⊗p2)=.0273917200142 (p1⊗p2 strictly lower, diff+1.699e-6); at .60 diff+4.256e-4. FISTA multi-start best energies .0273917130,.0274161659,.0275362449,.0276806425,.0278496152,.0280413002,.0282464671,.0284379907 for s=.5552,.556,.56,.57,.58,.59,.60; pHtie=False all. So p_H NOT global for s>u1; phase7 w4 tie retracted; global TRMI/RENI open on strictly (u1,.6]. Numeric not global certificate.

**Exact checks/outcomes:**
- no proof/no certified-global violation; reductions valid; tightest u1 hyperplane; outside s=.7 fails
- w4 phase8 corrects previous p_H tie; p_H not global s>u1; numeric FISTA not certificate
- s>u1 global entropy-gap and interior global certification open

**Verdict:** OPEN/NEGATIVE: no entropy-gap proof; no counterexample; valid correction of phase7 numeric tie
**Proof gaps:** H>=(17/16)L_n all window global minimizers unproved; s>u1 separate; no global certification
**Prior art:** entropy programme prior phase0-7
**Receipts:** .../pod_e_entropy/PHASE8_RESULTS.md; .../pod_e_entropy/members/c7-e-w4/outputs/global_search.log

## P8-LINEAR-RELAXATIONS — VALID NEGATIVE RELAXATION OBSTRUCTION (diagnostic)

**Pod:** Pod S w4 + my understanding  
**Claim:** Max-atom and autocorrelation linear relaxations of u1 face too weak to prove norm floor; quadratic factorization/positivity needed.

**Checks:**
- `max_atom`: LP max p_0=θ^{-n}: n1 .3014166092, n2 .0908519723, n3 .0273842934; all > target 7^{-2n/3} .2732758833,.0746797084,.0204081633. Autocorrelation even PSD relaxation r≥0,sum1,Fourier supported in Z={0}∪{freq with some coord±3}, r_hat≥0 also max r0=θ^{-n} (n1 .3014166,n2 .0908520,n3 .0273843).
- `conclusion`: These relaxations use only positivity/Fourier support (and autocorrelation positivity), not r=p*p̃ factorization plus entropy; they cannot prove collision bound. Need nonlinear structure; no proof.

**Exact checks/outcomes:**
- max atom/autocorr max=θ^{-n} > target all n1-3
- strictly too weak; no counterexample, no proof

**Verdict:** VALID NEGATIVE RELAXATION OBSTRUCTION (diagnostic)
**Proof gaps:** not a proof of floor; nonlinear factorizability missing
**Prior art:** entropy programme
**Receipts:** .../c7-s-w4_poly_uncert/outputs/02_collision_relaxations.json

## P8-ALPHA-QH2 — UNCHANGED/OPEN: 21<=alpha(Q_H^2)<=22; no 22-set; no alpha=21 proof; no overclaim accepted

**Pod:** Pod L phase8 w1/w3/w4/w5/lead + my spot checks  
**Claim:** Any new alpha(Q_H^2) 22-set or alpha=21 proof?

**Checks:**
- `status`: NO new 22-set; NO alpha=21 proof; carried rigorous interval 21<=alpha(Q_H^2)<=22 unchanged. Pod L w5: penalty SA 914 chains/2,237,132 steps best penalty0 only known patterns; 0 new feasible patterns; canonical known90 orbit reps expand to raw Aut(Q) images=23912; all171 known collected patterns covered; 5 MILP random feasible patterns all in raw90 and exhaustive lift CSP UNSAT nodes23..55505; new_patterns.json=[]; found_sat=false. Pod L w3 custom C++ B&B prototypes did not finish; binary B&B found only12 solutions first1e6 nodes before nontermination; ternary no first solution short; exhaustion/only90 NOT proved. Pod L w4 split_k k=0,1,2,3 all HighsModelStatus.kTimeLimit (25-29s); no m; Pod L w1 p8 MILP time_limit180s nodes3590 no x; cuts11748. Lead p8_fixedW partial: a1 W=[0] infeasible (15 cuts,6.2s); a2 10 W supports [0,1],[0,2],[0,3],[0,8],[0,9],[0,10],[0,11],[0,15],[0,19],[0,26] all infeasible (cuts0..6,0.0-2.8s); only a=1,2 partial, a>=3-7 not exhausted, no conclusion alpha=21.
- `my_spot_check`: known_union_all.json num_orbits90 reps90; all reps sum m=22 and entries in{0,1,2}; orbit_sizes sum=23912 (Counter sizes {294:73,147:16,98:1}); consistent with raw images. Independent runs: no 22-set/lift found in data; not exhaustive.
- `overclaim_risk`: Any claim 'alpha=21 proved' from fixedW a1/a2 or SA absence or timeout statuses would be OVERCLAIM; honest worker outputs all say partial/open. Phase7 earlier completed:true timeout retraction carried; no recurrence seen.

**Exact checks/outcomes:**
- known90 all valid size22 patterns; orbit sizes sum23912; w5 SA2.24M steps no new;5 sampled lifts UNSAT; no new22-set
- w3/w4/w1/lead B&B/MILP time-limited/incomplete; fixedW only a1 and 10 a2 W supports infeasible; not exhaustion
- alpha=21 unproved; 22-set not found; interval21-22

**Verdict:** UNCHANGED/OPEN: 21<=alpha(Q_H^2)<=22; no 22-set; no alpha=21 proof; no overclaim accepted
**Proof gaps:** exhaustive orbit enumeration incomplete; a>=3 not excluded; no 22-set found cannot become proof; MILP time limits not infeasibility
**Prior art:** Pod L prior phase6/7
**Receipts:** .../c7-l-w5/outputs/p8_summary.txt; outputs/known90_and_n1_check.txt

## P8-PRIOR-ART-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior art/hygiene  
**Claim:** Prior art/novelty/hygiene and errata.

**Checks:**
- `prior`: u1 face Fourier arithmetic/entropy floors carry phase0-7 internal Pod E/S; linear Alon–Füredi/Jamison–Brouwer–Schrijver classical; alpha(Q_H^2) Pod L prior phases; no new external prior hits found in carried search; no new theorem claimed.
- `hygiene`: Pod S lead wrote binary .npy files in phase8 outputs: lead/outputs/n2_extreme_best.npy, n2_best_4000.npy, n2_adaptive_best_s2.npy (no-binaries discipline violation; flag); Pod S w1 01_face_vertices.json was incomplete/invalid JSON at 15:56 poll (JSONDecodeError line2507) likely partial write; w2 README says 'n1 exact min support p1 H=1.5275 > (2/3)ln7' correct; Pod S w5 audit PASS discrepancies[] and lead n2 H2.901>floor; Pod L fixedW partial not labeled proved; Pod E PHASE8_RESULTS corrects phase7 w4 p_H tie artifact—good; Pod E root docs complete15:55; Pod S/L root PHASE8 results docs absent at final poll; no Pod T phase8 dir; no pycache from me.

**Exact checks/outcomes:**
- prior classical/internal; no new proof
- hygiene flags: Pod S lead .npy binaries; w1 partial invalid JSON; phase7 w4 tie retracted by phase8; Pod S/L roots absent at poll
- no complete proof

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase8.txt

## Summary JSON
```json
{
 "n_candidates": 5,
 "complete_proof_exists": false,
 "answer": "NO complete proof; corridor unchanged. u1-face entropy/norm-floor conjectures: no counterexample n<=3 in my independent LP/Frank-Wolfe (n1 7 vertices max norm\u00b2.230851<.273276,minH1.527638>1.297273; n2 248 LP max norm\u00b2.061394<.074680,minH2.88387>2.59455; n3 max norm\u00b2=1/49=.020408163 exact equality H=ln49=3.8918203 at hyperplane, all samples>=, no violation). Pod E/S agree n2 best norm\u00b2.063173<.074680,n3 equality; nonlinear extreme points exist, finite sampling not proof. Stronger R\u00e9nyi2 norm floor unproved all P_n; weak H floor unproved; linear relaxations max-atom/autocorr give \u03b8^{-n}>target too weak. Pod E phase8 no entropy-gap proof H>=17/16 L_n; valid reductions; w4 corrected phase7 p_H tie artifact: p1\u2297p2 has lower energy at .5552/.556, pH not global s>u1; global TRMI open strictly (u1,.6]. alpha(Q_H^2): no new 22-set/no alpha=21 proof; interval remains {21,22}; known90 reps all size22 sum orbit sizes23912; w5 SA2.24M steps no new pattern,5 sampled known lifts UNSAT; w3 B&B/w4 split_k/w1 MILP time-limited incomplete; lead fixedW only a1,a2 partial; any alpha=21 claim would be overclaim. Pod T phase8 absent. No complete proof; Pod S lead .npy hygiene flag.",
 "key_findings": [
  "independent n1/n2/n3 LP/FW: 0 violations; n3 equality H=ln49,norm\u00b2=1/49; n1/n2 strict above/below bounds",
  "n4 full face unsearched; products/structured pass; no exact all-n certificate",
  "Pod E/S no entropy-gap proof; linear relaxations \u03b8^{-n}>target; w4 p_H tie retracted; p_H not global s>u1",
  "alpha unchanged {21,22}; no new22-set/no alpha=21 proof; known90 orbit sizes sum23912; SA no new; B&B/MILP incomplete",
  "Pod S lead .npy binaries; w1 partial invalid JSON; Pod T phase8 absent; no complete proof"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/u1_face_lp_vertices.txt",
  "outputs/u1_face_lp_vertices_n2.json",
  "outputs/u1_face_lp_vertices_n3.json",
  "outputs/u1_face_frankwolfe.json",
  "outputs/known90_and_n1_check.txt",
  "outputs/prior_art_phase8.txt"
 ]
}
```

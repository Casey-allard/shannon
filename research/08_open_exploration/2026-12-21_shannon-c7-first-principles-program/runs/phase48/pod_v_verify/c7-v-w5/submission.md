# c7-v-w5 Phase-48 submission — H-periodic coset search no Rφ≤0/no below n9 .429682791149; C1 vertex exact .429682791138923, uniform q Rφ6.659396020; all343 vertices tied; Pod E w4 below-baseline .429682747353 is a small evaluator artifact (not a drop), w5 .429683117055 inaccurate; KKT vertex local min sample/all342 prior; nonconvex; Rφ≥R₂; no global proof/Θ; alpha record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity refuted; Rφ positive tested but all-n unproved.** NO complete Θ(C7) proof and NO Θ/H−L counterexample; R2 positivity remains REFUTED. Rphi: NO Rphi≤0 and NO Rphi below n9 .429682791149 or overall tested n3 H .152490662954 found in Phase48. H-periodic p_q(y)=q(Ky)/|H| q∈Δ343 stays P9; all343 vertices q=δ_c tied. C1 n9best-Rphi plane rows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]: exact Pod S w2 vertex δ0/uniformH R2=.2614514876514804,Rphi=.42968279113892316; known .429682791149 (diff1e−11). Uniform q=1/343 uniform F7^9 R2=6.332394697064791,Rphi=6.659396019728753 high; C0 vertex R2.006290758767102,Rphi.516431574791495. Pod S w2 multiplane9 planes~3180 evals (pair differences golden/grid,random sparse Dirichlet k2..50,local swaps,SLSQP k5): every best Rphi at vertex q{0:1}; global best .42968279113892316 at C1; no_Rphi_below_target True; no_Rphi_nonpositive True. Coverage sparse only, no dense343 SLSQP/exhaustive342 pairs/global proof. Pod E w4 random/perturb only no completed SLSQP/PG; reported C1 minRphi .42968274735329715 is 4.38e−8 BELOW known—flag evaluator numerical artifact, NOT genuine drop; Pod E w5 C1 Rphi .429683117055331 is 3.26e−7 ABOVE known (says matches phase31 but inaccurate). Exact Pod S w2/known wins. KKT/theory: tangent342 directions e_g−e0; sample slopes at t1e−4 C0 R2+2.21..3.41,Rphi+5.49..9.38; C1 R2+1.98..3.56,Rphi+9.23..10.97; prior all342 single-coset scans vertex minima; pair midpoints and uniform q far above; nonconvex, multi-direction interior dips not excluded; no global q-simplex min proof. Pointwise φ7≥−lnC ⇒ Rphi≥R2; C0 gap.510140816,C1 gap.168231303; negative-R2 n12 witnesses Rphi still .631184/.658238/.643256; no n9 q R2≤0 found (R2 refuted at n12). Rphi remains sole live positive relaxation unproved all-n. Corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H²)=21;theta open;no Pod T;roots absent our poll;no pycache from me.


## P48-COSET-EVALUATOR-VALID — VALID COSET EVALUATOR: H-periodic p_q exact P9; C1/C0 vertex and uniform q values verified; all vertices tied; no below baseline

**Pod:** Pod S w2/w3/w5, Pod E w3/w5/w4, Pod V + my audit  
**Claim:** H-periodic 343-coset q evaluator on n9 C1 Rphi-best plane; vertices/uniform q exact values.

**Checks:**
- `structure`: For fixed hitting K≤F7^9 dim3, H=Kperp size7^6=117649, quotient F7^3 343 cosets; p_q(y)=q(Ky)/|H|, q∈Δ343; Fourier support K⊂A9 ⇒ P9 feasible; vertices q=δ_c are uniform affine cosets,crystals translations with identical metrics for fixed K. Correct evaluator row weights at X-syndrome s: q[s+Kd mod7] W_d/Z_s, Z_s=Σ_d q[s+Kd]W_d; X syndrome s~q; average over s.
- `C1_plane`: C1_n9bestRphi K rows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] (n9Rphimin RREF; original rows [(0,2,4,0,1,0,6,1,3),(6,3,2,4,4,2,2,2,4),(0,0,0,0,0,0,1,2,3)]). Pod S w2 02_summary exact vertex δ0/uniformH R2=.2614514876514804,Rphi=.42968279113892316,RJ=.2026295731376686,Rfull−.047144442520557606,Ea2.9012878582537067. Pod S w5 independent R2.26145148765148174; known Rphi .429682791149 (diff≤1e−11); uniform q=1/343 uniform F7^9 R2=6.332394697064791,Rphi=6.659396019728753,E4.734427876207751,target2.787927535974431,Z2.415977352615773,active343,weightsum1.
- `C0`: C0 n9best R2 plane rows[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]] vertex R2=.006290758767102167,Rphi=.5164315747914952,RJ−.02082257009973354,Rfull.003175784868793885; uniform q R2=6.332394697064791,Rphi=6.659396019626088.
- `scope`: evaluator exact at tested vertices/uniform; all343 vertices tied; no new below baseline from correct evaluator; numeric discrepancies in Pod E w4/w5 flagged separately.

**Exact checks/outcomes:**
- p_q=q(Ky)/|H|,343 cosets,P9 via Fourier K⊂A9; row q[s+Kd]W_d/Z_s,avg s~q
- C1 vertex R2.2614514876514804,Rphi.429682791138923 (matches known .429682791149); uniform q R2=6.332394697064791,Rphi=6.659396019728753
- C0 vertex .006290758767102/.516431574791495; uniform q6.332394697/6.659396020; all vertices translations tied

**Verdict:** VALID COSET EVALUATOR: H-periodic p_q exact P9; C1/C0 vertex and uniform q values verified; all vertices tied; no below baseline
**Proof gaps:** uniform q far above; sparse optim only; no global proof; noΘ
**Prior art:** H-periodic coset quotient/trie evaluator standard;internal Phase48
**Receipts:** .../pod_s_spectral/w2_multiplane_opt/outputs/02_summary.json; .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase48_report.txt

## P48-NO-RPHI-DROP — VALID NEGATIVE/COVERAGE: 9-plane sparse/local/SLSQP search finds no Rphi below .429682791149/no≤0; best stays C1 vertex .429682791139; no dense/exhaustive/global proof

**Pod:** Pod S w2/w4, Pod E w2/w4, Pod V + my audit  
**Claim:** Continuous/local Rphi optimization over 343-simplex q on C1 and other n9 planes; any below .429682791149 or ≤0.

**Checks:**
- `PodS`: Pod S w2 multiplane_opt 9 hitting planes (C0–C4 plus4 lowest-Rphi common-base shears). For each plane ~347–359 exact q evals: pair differences continuous golden t+grid, random sparse Dirichlet k=2,3,5,10,20,50, local swaps, SLSQP on k5 support. Every plane best_Rphi = vertex q={0:1}; best_R2 likewise vertex; global best Rphi .42968279113892316 at C1 vertex q{0:1}; no_Rphi_below_target True; no_Rphi_nonpositive True; coverage total~3180 evals~15s; sparse supports only, no dense343 SLSQP, no exhaustive all343 pair differences.
- `values`: C0 vertex Rphi .516431574791495; C1 .429682791138923; C2 orbit6 split .48131071352077; C3 orbit5 split .48068524141571; C4 bestgap .48379784957182; common base shear vertices .477095115039536 (s1,2),.482648522204126 (s2,5),.498438..., etc. All ≥ vertex; SLSQP success at vertex (nit2–5) fun≈vertex; no interior drop. Pod S w4 independent simplex pending at poll; w1 dense simplex script only.
- `PodE`: Pod E w4 coset_opt perturb/directional/random only; note 'correct X-syndrome-averaged evaluator; random/perturb only; no completed SLSQP/PG'. Plane minima reported at vertices: C1 Rphi .429682747353297 (slightly BELOW baseline by4.38e−8—flagged numerical artifact vs exact Pod S .429682791138923/known .429682791149), C2 .516431574319374, C3 .444148282112715; uniform q etc. These are not genuine below-baseline drops. Pod E w2 coset_opt script only no outputs poll; Pod E w1 no outputs.
- `conclusion`: No Rphi≤0 and no Rphi below n9 .429682791149 found; global tested Rphi minima remain n3 H .152490662954,n6 .296847404346,n9 .429682791149; n12 best .569253308209. No global minimum over Δ343 proof; search sparse/local; noΘ.

**Exact checks/outcomes:**
- Pod S w2 9 planes,~3180 exact evals,every best Rphi at q{0:1};global .42968279113892316 C1;below_target True,nonpositive True
- coverage pair golden/grid,random sparse Dirichlet k2..50,local swaps,SLSQP k5;sparse only no dense343/exhaustive332 pairs
- Pod E w4 random/perturb only no completed SLSQP/PG;C1 reported .429682747353 below baseline by4.38e−8 flagged numerical artifact;no genuine drop/no≤0/no proof

**Verdict:** VALID NEGATIVE/COVERAGE: 9-plane sparse/local/SLSQP search finds no Rphi below .429682791149/no≤0; best stays C1 vertex .429682791139; no dense/exhaustive/global proof
**Proof gaps:** sparse supports only;no dense343 SLSQP/exhaustive all pairs;global minimum unproved;no all-n;noΘ
**Prior art:** coset-simplex SLSQP/PG/Dirichlet standard;internal Phase48
**Receipts:** .../pod_s_spectral/w2_multiplane_opt/outputs/02_summary.json; .../pod_e_entropy/members/c7-e-w4/outputs/coset_opt.json

## P48-EVALUATOR-DISCREPANCY — OVERCLAIM/UNVERIFIED NUMERIC: Pod E w4 C1 Rphi .429682747353 slightly below baseline and w5 .429683117055 above are evaluator errors, not genuine drop; Pod S w2 exact matches known; no Rphi below baseline

**Pod:** Pod E w4/w5 + my adversarial audit  
**Claim:** Small Rphi discrepancies around C1 baseline: w4 below by4.38e−8, w5 above by3.26e−7; do they claim drop?

**Checks:**
- `numbers`: Known C1 uniform-H Rphi=.429682791149131 (Phase29/47), Pod S w2 exact evaluator .429682791138923 (diff −1.02e−11). Pod E w4 coset_opt C1 minRphi=.42968274735329715 (diff from baseline −4.38e−8 BELOW); its vertex R2 .26145148765148174 correct. Pod E w5 ptc report C1_vertex0 Rphi=.429683117055331 (diff +3.26e−7 ABOVE) while says matches phase31 values; R2 .26145148765148174 correct.
- `assessment`: Both Pod E w4 lower and w5 higher Rphi values show ~e−8..e−7 phi/numerical evaluation error vs exact Pod S w2/known baseline. w4 value .429682747353 is NOT a genuine below-n9 Rphi drop; do not claim improvement. Pod E w4 itself note random/perturb only, no completed SLSQP/PG; Pod S w2 SLSQP at vertex exact .429682791139.
- `scope`: flag numerical artifact; exact evaluator Pod S w2/known wins; no Rphi drop/no≤0.

**Exact checks/outcomes:**
- known C1 Rphi .429682791149;Pod S w2 exact .429682791138923 diff−1e−11
- Pod E w4 .429682747353297 diff−4.38e−8 below (artifact);Pod E w5 .429683117055331 diff+3.26e−7 above (artifact); R2s correct
- w4 below baseline not valid drop;w5 'matches' inaccurate; use exact Pod S w2/known;no improvement

**Verdict:** OVERCLAIM/UNVERIFIED NUMERIC: Pod E w4 C1 Rphi .429682747353 slightly below baseline and w5 .429683117055 above are evaluator errors, not genuine drop; Pod S w2 exact matches known; no Rphi below baseline
**Proof gaps:** phi numerical accuracy ~e−7 in some evaluators; no rigorous interval cert; noΘ
**Prior art:** phi entropy envelope numerical evaluation standard;internal Phase48 audit
**Receipts:** .../pod_e_entropy/members/c7-e-w4/outputs/coset_opt.json; .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase48_report.txt

## P48-KKT-THEORY — VALID THEORY: vertex tied geometry/local KKT slopes positive observed; nonconvex interior humps; Rphi≥R2; no global q-simplex min proof/all-n; noΘ

**Pod:** Pod S w3, Pod E w3, Pod V + my audit  
**Claim:** Coset simplex geometry, vertex KKT slopes, nonconvex interior, Rphi≥R2; possible global minimum/obstruction.

**Checks:**
- `geometry`: q∈Δ343; p_q(y)=q_{Ky}/|H|; all vertices δ_c uniform affine coset; fixed K translations tied identical metrics. C0 vertex R2.006290758767,Rphi.516431574789,RJ−.020822570100,Rfull.003175784869; C1 R2.261451487648,Rphi.429682791149,RJ.202629573138,Rfull−.047144442521. Tangent at δ0: directions e_g−e0, g∈F7^3\{0} (342).
- `kkt`: First-order KKT at vertex requires directional derivatives R2/Rphi≥0 all g. Pod S w3 sampled g=1,2,3,13,57,89,112,153,307 at t=1e−4: C0 R2 slopes +2.21..+3.41,Rphi +5.49..+9.38 per unit t; C1 R2 +1.98..+3.56,Rphi +9.23..+10.97; t=.01 values above vertex. Phase37 w4 all342 single-coset directions vertex minima; w2 pair midpoints minima vertices; Phase31 w4 5730 scans vertex minima. Observed strict local min along all sparse rays; no global proof overΔ343.
- `nonconvex`: Not convex; C0/C1 pair midpoints far above; uniform q=1/343 R2=6.332394697,Rphi=6.659396020 huge hump; random sparse/coordinate descent ≥vertex (best nonvertex approaches as weight→1e−10). Nonconvex multi-direction interior minima invisible on coordinate/pair rays possible; full343 SLSQP not completed (Pod S w2 only k5).
- `inequality`: phi7(C)≥−lnC, equality uniform conditionals ⇒Rphi≥R2 always. C0 gap .510140816,C1 gap .168231303. Rphi=R2 requires every conditional C∈{1,1/2,...,1/7} uniform; nonuniform strict. Negative-R2 n12 witness still Rphi .658238>0. φ≥0 gives trivial Rphi≥−target weak; Rphi≤0 would imply R2≤0; no n9 q with R2≤0 found. No uniform positive lower bound/global proof; no all-n; noΘ.

**Exact checks/outcomes:**
- 342 tangent directions;sample slopes C0 R2+2.21..3.41,Rphi+5.49..9.38;C1 R2+1.98..3.56,Rphi+9.23..10.97;all342 prior scans vertex local min
- nonconvex pair midpoints high,uniform q R2 6.332394697/Rphi6.659396020; best nonvertex approaches vertex only weight→0; no dense343 SLSQP/global proof
- Rphi≥R2 pointwise φ≥−lnC;C0 gap.510140816,C1.168231303;Rphi≤0⇒R2≤0;no n9 q R2≤0 found;no positivity all-n proof

**Verdict:** VALID THEORY: vertex tied geometry/local KKT slopes positive observed; nonconvex interior humps; Rphi≥R2; no global q-simplex min proof/all-n; noΘ
**Proof gaps:** local KKT/all sparse directions not global proof;dense simplex unsearched;no all-n Rphi positivity;noΘ
**Prior art:** coset simplex/Jensen/KKT standard;internal Phase48
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_coset_theory.json; .../pod_s_spectral/w3_simplex_theory/README.md

## P48-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; R2 dead; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; updated Rphi status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged.
- `status`: R2 positivity REFUTED Phase46/47; most-negative R2−.098152577054815 D149; R_J/Rfull positivity earlier refuted. Rphi remains positive tested; no Rphi≤0; no below n9 .429682791149 in Phase48 coset searches. Overall tested Rphi minima n3 H .152490662954,n6 .296847404346,n9 .429682791149; n12 best .569253308209; negative-R2 n12 witnesses Rphi .631184/.658238/.643256. Phase48 C1 vertex exact .429682791138923; all343 vertices tied; q-uniform Rphi6.659396020 high. Rphi positivity all-n unproved; sole live entropy relaxation. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- R2 positivity refuted;Rphi positive tested no Rphi≤0/no below n9 in Phase48;C1 vertex .429682791139,uniform q6.6594 high;Rphi positivity all-n unproved;c_H stands;no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; R2 dead; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** no Rphi all-n proof;no global q-simplex proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-48
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE47_SYNTHESIS.md

## P48-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: H-periodic coset simplex quotient/trie evaluator, SLSQP/Dirichlet/Frank-Wolfe/coordinates on Δ343, KKT near-vertex slopes,nonconvexity standard;internal Phase48;no external prior hit.
- `hygiene`: Roots absent our poll;no pycache phase48 poll;no npy from me;no Pod T. Pod E w4 coset_opt has C1 Rphi .429682747353 BELOW known by4.38e−8 and w5 report C1 Rphi .429683117055 ABOVE by3.26e−7—both evaluator numeric errors vs Pod S w2 exact .429682791138923/known; w4 below-baseline not valid drop flagged; w5 'matches phase31 values' inaccurate. Pod S w2 exact multiplane9 planes~3180 evals best global .429682791138923 at C1 vertex q{0:1},no_Rphi_below_target True,no_Rphi_nonpositive True; SLSQP success at vertex; no dense343/exhaustive all pairs. Pod E w4 note random/perturb only no completed SLSQP/PG; w1/w2 Pod E no outputs poll; Pod S w4/w1 scripts only at poll. Pod S w5 early baselines only. No Rphi≤0/no below n9/no global proof/noΘ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;Pod E w4/w5 Rphi discrepancies flagged;Pod S w2 exact vertex global best;no dense/exhaustive;no Rphi≤0

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase48.txt

## Summary JSON
```json
{
 "n_candidates": 6,
 "complete_proof_exists": false,
 "answer": "NO complete \u0398(C7) proof and NO \u0398/H\u2212L counterexample; R2 positivity remains REFUTED. Rphi: NO Rphi\u22640 and NO Rphi below n9 .429682791149 or overall tested n3 H .152490662954 found in Phase48. H-periodic p_q(y)=q(Ky)/|H| q\u2208\u0394343 stays P9; all343 vertices q=\u03b4_c tied. C1 n9best-Rphi plane rows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]: exact Pod S w2 vertex \u03b40/uniformH R2=.2614514876514804,Rphi=.42968279113892316; known .429682791149 (diff1e\u221211). Uniform q=1/343 uniform F7^9 R2=6.332394697064791,Rphi=6.659396019728753 high; C0 vertex R2.006290758767102,Rphi.516431574791495. Pod S w2 multiplane9 planes~3180 evals (pair differences golden/grid,random sparse Dirichlet k2..50,local swaps,SLSQP k5): every best Rphi at vertex q{0:1}; global best .42968279113892316 at C1; no_Rphi_below_target True; no_Rphi_nonpositive True. Coverage sparse only, no dense343 SLSQP/exhaustive342 pairs/global proof. Pod E w4 random/perturb only no completed SLSQP/PG; reported C1 minRphi .42968274735329715 is 4.38e\u22128 BELOW known\u2014flag evaluator numerical artifact, NOT genuine drop; Pod E w5 C1 Rphi .429683117055331 is 3.26e\u22127 ABOVE known (says matches phase31 but inaccurate). Exact Pod S w2/known wins. KKT/theory: tangent342 directions e_g\u2212e0; sample slopes at t1e\u22124 C0 R2+2.21..3.41,Rphi+5.49..9.38; C1 R2+1.98..3.56,Rphi+9.23..10.97; prior all342 single-coset scans vertex minima; pair midpoints and uniform q far above; nonconvex, multi-direction interior dips not excluded; no global q-simplex min proof. Pointwise \u03c67\u2265\u2212lnC \u21d2 Rphi\u2265R2; C0 gap.510140816,C1 gap.168231303; negative-R2 n12 witnesses Rphi still .631184/.658238/.643256; no n9 q R2\u22640 found (R2 refuted at n12). Rphi remains sole live positive relaxation unproved all-n. Corridor unchanged;alpha(C7^4)=108 never upper;alpha(Q_H\u00b2)=21;theta open;no Pod T;roots absent our poll;no pycache from me.",
 "key_findings": [
  "C1 coset vertex exact Pod S w2 R2.2614514876514804,Rphi.42968279113892316 matches known .429682791149; uniform q R2 6.332394697064791,Rphi6.659396019728753 high;C0 vertex .006290758767102/.516431574791495;all343 vertices tied",
  "Pod S w2 9 planes~3180 evals: best Rphi every plane at vertex q{0:1};global .42968279113892316 C1;no below target/no nonpositive;sparse only no dense343/exhaustive pairs/global proof",
  "Pod E w4 C1 Rphi .429682747353297 below known by4.38e\u22128 artifact;Pod E w5 C1 .429683117055 above by3.26e\u22127 inaccurate;exact Pod S w2/known wins;no genuine below-n9 drop;w4 random/perturb only no SLSQP/PG",
  "KKT sample slopes positive C0/C1;all342 prior directions vertex local min;nonconvex interior humps;no global proof;\u03c6\u2265\u2212lnC\u21d2Rphi\u2265R2;C0 gap.510140816,C1.168231303;Rphi positive negative-R2 witnesses;no Rphi\u22640",
  "Rphi sole live positive relaxation unproved all-n;n3 H Rphi .152490662954/n6 .296847404346/n9 .429682791149/n12 .569253308209;no \u0398 proof/counterexample;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase48.txt"
 ]
}
```

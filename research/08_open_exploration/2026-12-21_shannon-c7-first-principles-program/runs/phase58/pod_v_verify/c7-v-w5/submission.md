# c7-v-w5 Phase-58 submission — C1 vertex `.42968279114913` unchanged; **all342 pure rays have positive slope + negative curvature robustly**, explained by real boundary `t log(1/t)` singular term (C_log>0 all342; D2→−∞), but finite-difference magnitudes diverge∝1/h and are not converged; vertex remains strict boundary local min. **No interior dip/lower Rφ**: ray profiles > baseline; SLSQP/random/tangent/Hessian-vector searches best vertex; interior negative curvature noisy/conditional; no Rφ≤0/no new min/counterexample/proof/Θ; R₂ positivity refuted; α record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.** NO complete Θ(C7) proof, NO Θ/H−L counterexample, NO Rphi≤0, NO new lower Rphi. Phase58 independent C1 q=δ0 baseline verified: Rphi=.42968279114913,R2=.26145148765148174,Ea2.901287858253707,Z0=2.4159773526158603,D41. All342 pure rays from vertex show positive first slope and negative curvature robustly across methods (Pod E w2 h1e−3 342/342 negative D2,min−1462.1723 g7,slope9.4181,min slope6.4498 g182;w4 coarse342 neg;w1 D2 at h.005−310.047..−100.518 all342,h.0025 min−604.252;Pod S w2 342 fits curv−351.396..−137.825 slopes5.342–7.999;Pod S w4 342 curv−103.757..−55.474 slopes;w5 342 min−1460.9087). Pod S w1 R(t)=R0+A t+C t log(1/t)+... fits ALL342 C_log>0 range.642822–1.000026,maxslope residual6.05e−4: slope→+∞,D2≈−C/t→−∞ at boundary; hence negative curvature is a REAL nonanalytic singular signal, not mere noise, but finite-difference D2 magnitudes diverge∝1/h and are not a converged finite Hessian value (w2 h1e−4−13900 vs h1e−3−1462;w4 h-depend−2687/−1351/−679). Vertex is strict boundary local min along rays despite concave singular curvature. NO interior dip/lower Rphi: w1 all profile Rphi>baseline incl g1 t.01 .487569..t.5 1.374201;w2 g7 t.5 1.350232,t1 returns other vertex .429682791149;Pod S w2 min ray .440754565>vertex,min mid1.145225;2401 evals11 supports SLSQP/random best vertex .42968279113892316 delta0;Pod S w4 150 tangent dirs all negative vHv−240..−316 min−316.101 at sparse3,linear7.7956,line search best .438469>vertex,best overall vertex .429682791149131,below_base False,Rphi_le0 False;Pod E w2 interior64 dirs32 negative min−258.557 baseRphi1.80681,local best identity .42968279114914676;huge +4.525e6 at tiny h7.5e−5 noise;w4 sparse D2−10.267,random D2−47.48 bestline.92064>vertex, coarse phi grid baseline high4.24e−6. No lower value/no below n9/no new min/counterexample/proof/Θ. Rφ sole live positive relaxation unproved all-n;R2 positivity refuted Phase46/47;α(C7^4)=108 never upper;α(Q_H²)=21;theta open;no Pod T;no pycache from me.


## P58-C1-VERTEX-VALID — VALID BASELINE: C1 q=δ0 Rphi .42968279114913,R2 .26145148765148,Ea2.901287858253707;workers agree; no lower Rphi/counterexample/proof/Θ

**Pod:** Pod E w5/w1/w2, Pod S w4/w2, Pod V + my audit  
**Claim:** Exact C1 q=δ0 baseline and q-dependent target/Rphi evaluator; no lower candidate found.

**Checks:**
- `baseline`: q=δ0 n9 C1 vertex K C1 Rrows[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]] (w2 transformed variant K rows[[6,4,4,4,2,1,3,6,0],...] yields same metric): Pod E w5 independent evaluator q=δ0 R2=.26145148765148174,Rphi=.4296827911491303,Ea2.901287858253707,Z0=2.4159773526158603,row sum err<1e−10;Pod E w1 baseline R2.26145148765148196,Rphi.42968279114913077,RJ.20262957313767416,Rfull−.04714444252055672,Ea2.9012878582537063,target1.708459928276,Cfull.18988901942754197;Pod E w2 baseline vertex Rphi.42968279114914676,R2.26145148765149107 (matches known .429682791149,R2.261451487651,D41). Pod S w4 base Rphi.429682791149131,R2.26145148765148174,RJ.20262957313767194,Rfull−.047144442520557606. Pod S w2 vertex .42968279113892316,R2.2614514876514804. All agree exact vertex.
- `scope`: valid baseline; target(q) q-dependent generally; no candidate below baseline found; no Rphi≤0/proof/Θ.

**Exact checks/outcomes:**
- independent evaluator qδ0 R2.26145148765148174,Rphi.4296827911491303,Ea2.901287858253707;Z2.4159773526158603,row sum err<1e−10
- w1 .42968279114913077/.26145148765148196;w2 .42968279114914676/.26145148765149107;Pod S w4 .429682791149131/.26145148765148174;match known D41
- all q-dependent trie derivatives interior valid;no lower value/proof/Θ

**Verdict:** VALID BASELINE: C1 q=δ0 Rphi .42968279114913,R2 .26145148765148,Ea2.901287858253707;workers agree; no lower Rphi/counterexample/proof/Θ
**Proof gaps:** no global interior proof;no all-n;noΘ
**Prior art:** H-periodic coset trie/phi envelope standard;internal Phase58
**Receipts:** .../pod_e_entropy/members/c7-e-w5/outputs/ptc_phase58_report.txt; .../pod_s_spectral/w4_independent_hessian/outputs/01_hessian.json

## P58-ALL342-NEGATIVE-CURVATURE — VALID NUMERICAL: all342 pure rays have positive slope and negative curvature robustly; boundary t log(1/t) singular term C_log>0 makes D2→−∞; finite-difference magnitudes diverge∝1/h not converged—no single exact D2; negative curvature is real but no descent/lower Rphi

**Pod:** Pod E w1/w2/w4/w5, Pod S w1/w2/w4 + my audit  
**Claim:** All342 pure rays from q=δ0: positive first slope and negative second derivative/curvature; singular t log t structure.

**Checks:**
- `counts`: Pod E w2 h1e−3: n=342,n_negative_D2_Rphi=342,n_positive0; min D2 g7 −1462.17232353662,slope9.418108393748; min slope g182 6.44976165341;most negative g7,42,189.... Pod E w4 h1e−3 all342 neg; min reported g7 D2−1459.136526;h5e−4−2846.965,h2e−3−749.160 (magnitude changes with h). Pod E w1 hlist .02,.01,.005,.0025: at h=.005 D2 min−310.0471774922475 g252,max−100.517605592536,all342 negative;at h=.0025 min−604.2520392472638 g7,all342 negative;D1 .0025 min5.389622,max7.782998 all positive. Pod S w2 342 polynomial fits all negative, curv range−351.3960759111 (c238/154,slope7.9346) to−137.8245132360; all slopes positive5.342–7.999; Pod S w4 342 tested all negative curvature min−103.757491972397 at c257/142,slope6.2025,max−55.47353331,median−92.84636,min slope5.078048. Pod E w5 h.001 all342 negative min g7 D2−1460.90869612,slope8.3914606,h.002 min−748.680517.
- `nonanalytic`: Pod S w1 fit R(t)=R0+A t+C t log(1/t)+0.5 B t^2: ALL342 C_log>0, C_log range.6428220481884(c11) to1.0000263136052(c259); A range etc; max_slope resid6.0457e−4; slope(t)→+∞, second derivative≈−C/t→−∞ as t→0+. This explains finite-difference D2 divergence as h→0: w2 accuracy ladder h1e−4 g7 D2−13900.197 vs h1e−3 −1462; w4 h5e−4−2687 vs h1e−3−1351 vs h2e−3−679 (~∝1/h).
- `verdict`: VALID NUMERICAL/STRUCTURAL: negative curvature signal on all342 is robust across independent methods and is a real boundary logarithmic singularity C_log>0 (not mere noise); exact D2 at vertex is −∞/not finite, finite-difference magnitudes method/h-dependent and NOT converged; do not quote single exact D2. First slope positive (→∞); vertex remains boundary local minimum along each ray, not a descent direction. No lower Rphi found.

**Exact checks/outcomes:**
- w2 342/342 negative D2 h1e−3 min−1462.1723 g7 slope9.4181;min slope6.4498 g182;w4 342 neg coarse min−1459.1365;h-depend−2847/−749;w1 342 neg D2 .005−310..−100,.0025−604min;D1 positive5.39–7.78
- Pod S w2 342 neg curv−351.396..−137.825 slopes5.342–7.999;Pod S w4 342 neg−103.757..−55.474 slopes;w5 342 neg min−1460.9087
- Pod S w1 all342 C_log>0 range.642822–1.000026,t log(1/t) term ⇒D2~−C/t→−∞;finite-diff D2 diverges∝1/h not converged;real singular negative curvature;slope>0 vertex boundary local min not descent

**Verdict:** VALID NUMERICAL: all342 pure rays have positive slope and negative curvature robustly; boundary t log(1/t) singular term C_log>0 makes D2→−∞; finite-difference magnitudes diverge∝1/h not converged—no single exact D2; negative curvature is real but no descent/lower Rphi
**Proof gaps:** singular boundary;no finite exact D2;finite numerical fits;no global proof;noΘ
**Prior art:** coset-simplex finite differences/t log t nonanalyticity standard;internal Phase58
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_hessian.json; .../pod_s_spectral/w1_hessian_C1/outputs/01_ray_nonanalytic.json

## P58-NO-INTERIOR-DIP — VALID NEGATIVE/SEARCH: no ray/interior dip below C1 vertex .429682791149 found; all profiles ≥vertex;Slsqp/random/tangent line searches best vertex; no below n9/no≤0/no new min/counterexample/proof/Θ

**Pod:** Pod E w1/w2/w4/w5, Pod S w2/w4 + my audit  
**Claim:** Ray profiles/interior sparse mixtures/Hessian-vector/random directions and local searches: any lower Rphi/interior dip below vertex/below n9/≤0.

**Checks:**
- `profiles`: Pod E w1 ray_profile t=[.01,.05,.1,.2,.25,.4,.5,.6,.75,1]: g1 Rphi .487569,.639684,.790383,1.018622,1.105331,1.301875,1.374201,1.396795,1.346391,.868538; min at t=.01 .487569 >baseline .429683; Rphi_gt_baseline_all_profile True. Pod E w2 g7 profile t .001 .438369813,.005 .464486,.01 .491549,.02 .537628,.05 .663900,.1 .819934,.2 1.047228,.5 1.350232,1.0 .429682791149 (other vertex); interior rising hump. Pod S w2 min ray value seen .44075456531755 >vertex; min mid-ray value1.14522510529 at c112,R2.8910277; ray values all above vertex. Pod E w5 no rays below baseline Rphi/R2;min_ray_Rphi .42968279114913,max ray .43439717448; min slope5.881,max8.731.
- `local_search`: Pod S w2 supports11 SLSQP + sparse random local search2401 evals19.2s: best remains vertex q={0:1} Rphi.42968279113892316,R2.2614514876514804,delta0,no negative trajectory; every support best vertex; no Rphi below target/≤0. Pod E w2 best_dip_negative_curvature identity Rphi.42968279114914676; below_vertex/record/≤0 False. Pod S w4 150 tangent directions all negative curvature, min vHv−316.101174913107 at support[116,59,37] weights[.013559572,2.449e−7,.986440183], linear7.795571998,quad−158.0506; line search best .438469007856>vertex,one outside;best_overall vertex .429682791149131,below_base False,Rphi_le0 False. Pod E w4 best overall vertex;random negative curvature base.92899 best_line.92064>vertex.
- `verdict`: VALID NEGATIVE: no lower value/interior dip found; all tested ray/interior/local candidates ≥vertex .429682791149131; no below n9 record/no Rphi≤0/no new min/counterexample/proof/Θ.

**Exact checks/outcomes:**
- ray profiles all above baseline;g1 t .01 .487569..t.5 1.374201;g7 t.5 1.350232,t1 baseline other vertex;min ray .4407546>vertex;Pod S w2 mid min1.145225
- Pod S w2 2401 evals11 supports best vertex .42968279113892316 delta0;Pod E w2 best_dip identity,below False;e4 best vertex;no Rphi≤0
- Pod S w4 150 tangent dirs neg min vHv−316.101 linear7.796,line search best.438469>vertex;best overall vertex;no lower/interior dip

**Verdict:** VALID NEGATIVE/SEARCH: no ray/interior dip below C1 vertex .429682791149 found; all profiles ≥vertex;Slsqp/random/tangent line searches best vertex; no below n9/no≤0/no new min/counterexample/proof/Θ
**Proof gaps:** finite tested supports/directions;interior Hessian numerical;no global proof;noΘ
**Prior art:** coset simplex Hessian/line search standard;internal Phase58
**Receipts:** .../pod_s_spectral/w2_negative_search/outputs/02_summary.json; .../pod_s_spectral/w4_independent_hessian/outputs/01_hessian.json

## P58-INTERIOR-HESSIAN-QUALITY — CONDITIONAL NUMERICAL: interior Hessian-vector signals include negative directions but magnitudes/signs h-sensitive (huge +4.5e6 noise); no negative-curvature descent below vertex; not exact Hessian proof/global;no lower Rphi/noΘ

**Pod:** Pod E w2/w4/w5, Pod S w4 + my audit  
**Claim:** Interior Hessian-vector/random-direction signals and noise/accuracy; negative eigenvalues vs finite-difference artifacts.

**Checks:**
- `PodEw2`: hessian_interior n_mixtures32,n_directions64,n_negative_D2=32; min_D2−258.55748847143 at rand5_3,support5,baseRphi1.80681083889,baseR2.1.45779254746,h6.47190270324e−5; max_D2 +4525888.29512372 at rand5_3 global h7.52806339774e−5 (huge numerical artifact sign/magnitude); examples two_g1_t0.25 baseRphi1.064883694,D2−8.57065217,h.001. Accuracy ladder h1e−4 g7 D2−13900 vs h1e−3−1462.
- `PodEw4`: sparse_hessian4 supports g1.. eps.2 base.9917077066,D2−10.2673407 (Rplus.990020772,Rminus.993384374);random_dirs10 negative D2 e.g. eps.1 base.928993664,d1.435775245,d2−47.48174367,best_line.920642557 at tbest−.01>vertex; evaluator coarse phi grid10001 baseline Rphi.429687033907 high by4.24e−6 vs exact.
- `PodSw4`: 150 tangent directions all negative vHv−240..−316, most negative−316.101 at sparse3 support[116,59,37]; line search only best.438469>vertex; these are finite differences over tgrid [.001,.003,.01,.03], not exact Hessian; values not quantitatively stable across methods (compare Pod E w2 min−258 at random5, Pod S w4−316 at sparse3; singular boundaries).
- `verdict`: CONDITIONAL NUMERICAL: negative finite-difference/Hessian-vector curvature also appears at interior sparse mixtures (some directions), but signs/magnitudes sensitive h, base values mostly high and no negative-curvature descent lowers below vertex; huge positive +4.5e6/tiny h shows noise. No conclusion of true Hessian eigenvalues/global nonconvexity proof; only tested directions. No lower Rphi.

**Exact checks/outcomes:**
- w2 64 dirs32 negative min−258.557 rand5_3 base1.80681,h6.47e−5;max+4525888 tiny h7.53e−5 noise;accuracy ladder h1e−4−13900 vs h1e−3−1462
- w4 sparse4 D2−10.267 base.9917;random10 D2−47.48 base.92899 bestline.92064>vertex;coarse baseline high4.24e−6
- Pod S w4 150 tangent dirs all neg−240..−316 finite tgrid;line search best.438469>vertex;magnitudes method-dependent;no interior dip/lowervalue

**Verdict:** CONDITIONAL NUMERICAL: interior Hessian-vector signals include negative directions but magnitudes/signs h-sensitive (huge +4.5e6 noise); no negative-curvature descent below vertex; not exact Hessian proof/global;no lower Rphi/noΘ
**Proof gaps:** finite differences noisy/nonconverged;finite tested directions/mixtures;no global Hessian proof;noΘ
**Prior art:** simplex Hessian-vector finite differences standard;internal Phase58
**Receipts:** .../pod_e_entropy/members/c7-e-w2/outputs/01_hessian.json; .../pod_e_entropy/members/c7-e-w4/outputs/c1_curvature.json

## P58-THEORY-STATUS — VALID THEORY: q-linear p, quadratic target, nonconvex/nonanalytic Rphi; positive D1 and divergent negative D2 at vertex boundary explain all342 negative curvature with no descent; no global proof/counterexample/Θ

**Pod:** Pod E w3, Pod S w3, Pod V + my audit  
**Claim:** Rphi(q) structure/derivatives/boundary nonconvexity/KKT and proof/counterexample/Θ status.

**Checks:**
- `structure`: p_q(x)=q_{Kx}/|H|,|H|=7^6;row K_x(x+d)=q_{s+Kd}W_d/Z0,Z0=|H|θ^-9=2.4159773526,s=Kx;for each syndrome sum_{d:Kd=r}W_d=Z0 so row sums1 on simplex. p_x=q_s/|H| linear;E[a]=Σp_xΣK_x wt(d) quadratic in q;target=E[a]ln1/u quadratic. Prefix probabilities polynomial;conditional C_i(q)=ratio quadratic/linear;Rphi(q)=ΣEφ(C_i)−target(q) nonconvex, nonanalytic near C→1 (φ~.5δ ln(2e/δ)?), t log(1/t) boundary atδ0.
- `kkt`: At boundary vertex tangent directions e_g−e0 (g≠0,342): first derivative D1>0 all342 (5.34–9.42 across methods;→∞ near t→0 due t logt term); second derivative→−∞ singular C_log>0, negative curvature all342. KKT first-order satisfied; second-order not PSD (concave cusp) but vertex strict local min along boundary because positive slope dominates linear t over t logt for small t. No first-order descent; negative curvature alone no descent. Interior sparse mixtures Hessian negative some directions but no descent found.
- `status`: No Rphi≤0/no new lower value/no Θ proof/counterexample;Rphi vertex C1 .429682791149 remains tested global min for n9 face;corridor unchanged;Rφ sole live positive entropy relaxation unproved all-n;R2 positivity refuted Phase46/47; g/G scalar finite margins Phase54 finite only;α(C7^4)=108 never upper;θ open;no Pod T.

**Exact checks/outcomes:**
- row law/q-linear p/target quadratic/C ratios nonconvex;φ near1 nonanalytic;t logt boundary explains singular D2
- 342 tangent D1>0→vertex strict boundary local min;D2→−∞ negative curvature but no descent;interior negative some directions no lower found
- no lower Rphi≤0 no global proof/counterexample/Θ;corridor unchanged;Rphi sole live relaxation unproved;alpha etc

**Verdict:** VALID THEORY: q-linear p, quadratic target, nonconvex/nonanalytic Rphi; positive D1 and divergent negative D2 at vertex boundary explain all342 negative curvature with no descent; no global proof/counterexample/Θ
**Proof gaps:** finite tested points only;no all-n;no global positivity;noΘ
**Prior art:** coset derivatives/t log t/asymptotic φ standard;internal Phase58
**Receipts:** .../pod_e_entropy/members/c7-e-w3/outputs/01_derivative_theory.json; .../pod_s_spectral/w3_second_order_theory/README.md

## P58-CARRIED-ALPHA — VALID CARRIED FINITE/STATE; Phase58 no lower; Rphi unproved positivity; no Θ proof/counterexample

**Pod:** carried Phase9/13 + my audit  
**Claim:** carried alpha(C7^4),alpha(Q_H²)=21,m4,theta,bounds,B1/B2,c_H; updated records/status.

**Checks:**
- `alpha`: alpha(C7^4) authority ONLY108<=alpha<=112 Lean114;NEVER108 upper;alpha(Q_H²)=21 exact Phase9;alpha(C7²)=10,alpha(C7³)=33;alpha(G')=20,no22-set;m4 exact state1123=15,1112=15,1113=15,0123=14,1122=14,0113=14,0012=10;0112∈{14,15};theta(Q)=5.216754752740535 open;theta-tightness open;Theta(Q)>=sqrt21;no all-n theta rate;noTheta(C7) bound;corridor unchanged3.258840745<=Theta<=3.317667207.
- `status`: Rphi positive tested;Phase58 C1 vertex .42968279114913 unchanged best n9;all342 neg curvature/nonanalytic but no descent/lower;interior negative dirs no lower; no Rphi≤0. Records n21 .998936099358 additive D141opt⊕n9C1;n18 .859365582298;n15 .721743971163;n12 .569253308209;n9 .429682791149;n6 .296847404346;n3H .152490662954;all positive. R2 positivity REFUTED Phase46/47 most-negative−.098152577054815 D149;Phase54 corrected scalar g G n9C1 .409825940066<candidate>. LP exact .40986717,finite G/b* margins only. Rphi sole live positive relaxation unproved all-n. H u1 Rphi.15249066,R2=RJ=Rfull.08125121;B2 valid minH+.04705074;K2/TK only R2;B1 P2 new min.1703205175864;c_H.027083737 stands;corrected mixture Rfull.403201620267,Rrep.502365052926,per-n.067200270>c_H;c_cap.01915 retracted;Rfull valid/not ordered R2;Q baseline w4 vertex.159996678354<p2.161684483225;p2 min sampled P2 RJ/B2;no Pod T.

**Exact checks/outcomes:**
- alphaC74 only[108,112]Lean114 never108 upper;alphaQH2=21;alphaC7²=10,alphaC7³=33;theta open
- C1 .429682791149 unchanged;all342 neg curvature singular no descent;interior neg dirs no lower;no Rphi≤0;records above positive;Rphi all-n unproved;noΘ/no Pod T

**Verdict:** VALID CARRIED FINITE/STATE; Phase58 no lower; Rphi unproved positivity; no Θ proof/counterexample
**Proof gaps:** no global interior/all-n proof;noΘ
**Prior art:** Phase9/13 alpha/entropy + Phase46-57
**Receipts:** .../phase9/pod_v_verify/c7-v-w5/README.md §7; .../PHASE54_SYNTHESIS.md

## P58-PRIOR-HYGIENE — PRIOR_ART/HYGIENE

**Pod:** c7-v-w5 prior/hygiene  
**Claim:** Prior art/novelty/hygiene/errata.

**Checks:**
- `prior`: H-periodic coset simplex trie/derivatives, boundary t log(1/t) nonanalyticity, finite-difference Hessian-vector/line search, nonconvexity of entropy envelope standard;internal Phase58;no external prior hit.
- `hygiene`: Roots absent our poll;no pycache phase58 poll;no npy from me;no Pod T. Accuracy flags: Pod E w4 coarse phi grid10001 baseline Rphi.429687033907 high by4.24e−6 vs exact .429682791149; w4 D2 magnitudes nonconvergent h1e−3−1459 vs h5e−4−2847 vs h2e−3−749; Pod E w2 D2 h1e−4−13900 vs h1e−3−1462; interior maxD2 +4.5e6 at tiny h7.53e−5 numerical artifact; do not quote exact D2. Pod S w1 tlog fit all342 C_log>0 residual≤6.05e−4, gives real singular negative curvature; w1/w2/w5 exact baseline and no lower. Pod S w2 supports11 SLSQP2401 evals best vertex;Pod S w4 150 tangent dirs neg,line search best.438469>vertex;Pod E w4 random bestline.92064>vertex;Pod E w2 bestid.42968279114914676;Pod E w1/w5 no ray below baseline. No new lower Rphi/no Rphi≤0/counterexample/all-n proof/Θ.

**Exact checks/outcomes:**
- prior standard/internal;roots absent;no pycache;w4 coarse high4.24e−6,D2 magnitudes nonconvergent,interior huge +4.5e6 noise flagged;tlog real singular sign robust
- no lower Rphi/no≤0;no global proof/counterexample/Θ

**Verdict:** PRIOR_ART/HYGIENE
**Proof gaps:** none
**Prior art:** carried
**Receipts:** outputs/prior_art_phase58.txt

## Summary JSON
```json
{
 "n_candidates": 7,
 "complete_proof_exists": false,
 "answer": "NO complete \u0398(C7) proof, NO \u0398/H\u2212L counterexample, NO Rphi\u22640, NO new lower Rphi. Phase58 independent C1 q=\u03b40 baseline verified: Rphi=.42968279114913,R2=.26145148765148174,Ea2.901287858253707,Z0=2.4159773526158603,D41. All342 pure rays from vertex show positive first slope and negative curvature robustly across methods (Pod E w2 h1e\u22123 342/342 negative D2,min\u22121462.1723 g7,slope9.4181,min slope6.4498 g182;w4 coarse342 neg;w1 D2 at h.005\u2212310.047..\u2212100.518 all342,h.0025 min\u2212604.252;Pod S w2 342 fits curv\u2212351.396..\u2212137.825 slopes5.342\u20137.999;Pod S w4 342 curv\u2212103.757..\u221255.474 slopes;w5 342 min\u22121460.9087). Pod S w1 R(t)=R0+A t+C t log(1/t)+... fits ALL342 C_log>0 range.642822\u20131.000026,maxslope residual6.05e\u22124: slope\u2192+\u221e,D2\u2248\u2212C/t\u2192\u2212\u221e at boundary; hence negative curvature is a REAL nonanalytic singular signal, not mere noise, but finite-difference D2 magnitudes diverge\u221d1/h and are not a converged finite Hessian value (w2 h1e\u22124\u221213900 vs h1e\u22123\u22121462;w4 h-depend\u22122687/\u22121351/\u2212679). Vertex is strict boundary local min along rays despite concave singular curvature. NO interior dip/lower Rphi: w1 all profile Rphi>baseline incl g1 t.01 .487569..t.5 1.374201;w2 g7 t.5 1.350232,t1 returns other vertex .429682791149;Pod S w2 min ray .440754565>vertex,min mid1.145225;2401 evals11 supports SLSQP/random best vertex .42968279113892316 delta0;Pod S w4 150 tangent dirs all negative vHv\u2212240..\u2212316 min\u2212316.101 at sparse3,linear7.7956,line search best .438469>vertex,best overall vertex .429682791149131,below_base False,Rphi_le0 False;Pod E w2 interior64 dirs32 negative min\u2212258.557 baseRphi1.80681,local best identity .42968279114914676;huge +4.525e6 at tiny h7.5e\u22125 noise;w4 sparse D2\u221210.267,random D2\u221247.48 bestline.92064>vertex, coarse phi grid baseline high4.24e\u22126. No lower value/no below n9/no new min/counterexample/proof/\u0398. R\u03c6 sole live positive relaxation unproved all-n;R2 positivity refuted Phase46/47;\u03b1(C7^4)=108 never upper;\u03b1(Q_H\u00b2)=21;theta open;no Pod T;no pycache from me.",
 "key_findings": [
  "C1 q\u03b40 baseline .42968279114913/R2.26145148765148174/Ea2.901287858253707/Z0 2.4159773526158603 verified;no lower Rphi/no\u22640",
  "all342 pure rays: positive slope + negative curvature robust;Pod S w1 t log(1/t) fits all342 C_log>0 .642822\u20131.000026 \u21d2real boundary singular D2\u2192\u2212\u221e;finite-diff D2 magnitudes h-dependent diverge\u221d1/h not converged\u2014do not quote exact D2;vertex strict boundary min not descent",
  "no interior dip: ray profiles >baseline;PodS w2 2401 evals11 supports best vertex;PodS w4 150 tangent dirs neg min\u2212316.101,line search best .438469>vertex;PodE w2 64 dirs32 neg min\u2212258.557 base1.80681,local best identity;huge+4.525e6 noise;w4 coarse baseline high4.24e\u22126;best all vertex",
  "negative curvature alone not descent;interior Hessian conditional/noisy;no new min/counterexample/proof/\u0398;records n21 .998936099358,n18 .859365582298,n15 .721743971163,n12 .569253308209,n9 .429682791149 unchanged",
  "Rphi sole live relaxation all-n unproved;R2 positivity refuted;alpha(C7^4)=108 never upper;no Pod T;no pycache from me"
 ],
 "receipts": [
  "README.md",
  "submission.json",
  "submission.md",
  "outputs/prior_art_phase58.txt"
 ]
}
```

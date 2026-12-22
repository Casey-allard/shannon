# c7-v-w1 — Phase-37 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 37. **Tree:**
tree-6be26c8968d658d3. **Shared task:** task-181. **Write scope:** only
`runs/phase37/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
README_phase36_baseline.md, submission_phase36_baseline.md.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/Rφ≤0 counterexample; no mixture value below n9 R2
.006290758767 or global n9 Rφ .429682791149.** Corridor `3.2588407547461085
≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper**
(authority108–112,Lean114). Search partial/non-exhaustive; no all-n proof.

## 1. Construction validity

`p=Σ_jλ_jp_j`, `p_j=1_{H_j}/N`, H_j=K_j⊥,N117649, distinct n9 hitting
crystals. Each p_j≥0,sum1,Wp_j=θ^-9 1; P9 convex ⇒ p∈P9 valid u1 face point.
**Not generally a single uniform-K⊥ crystal** (support union H_j, nonuniform
weights); mixture/pseudocrystal density only, not counterexample to crystal
geometry. Exact m: `Wp_i=θ^-9 1 ⇒ p_i^TWp_j=(1/N)Σ_{y∈H_j}(Wp_i)_y=θ^-9
for all pairs ⇒ m=θ^-9 constant; Z0=Nθ^-9=2.41597735261586`. Pod S w3
unknown cross c_ab is actually constant θ^-9; E w3 correct. Row law
`K_x(x+d)=Σ_jλ_j μ_{j,x}(d)`, `μ=W_d1_{x+d∈H_j}/Z0`; `p_x=Σλ_j1_{x∈H_j}/N`;
target=Ea ln1/u,Ea=p^T(W∘A)p/m; R2=ΣE[−lnC_i]−target; Rφ=ΣEφ(C_i)−target;
RJ=Σ−lnE[C_i]−target; Rfull=−lnE[Cfull]−target. **H−L concave≥.882103906111**
(strict if different H); mixtures raise gap; no H−L refutation. No general
convexity/concavity for R2/Rφ; same-K coset interiors above vertices not
proof. Own algebra/definitions verified; interior values cross-checked E w1
exact/E w2/E w5 independent exact coset evaluator (~1e−12 agreement); no
own from-scratch mixture DP run. Own `scripts/audit_mixed_n9_phase37.py` →
`outputs/mixed_n9_phase37_audit.json`.

## 2. Exact values/searches

**E w1 exact evaluator (delivered; E root summary stale):** 3 crystals
n9best,n9Rphimin,n9localRphi (local K [[1,0,6,6,3,5,0,3,5],
[0,1,2,5,2,3,0,4,4],[0,0,0,0,0,0,1,2,3]]); 3 pairs grids21/11/11, all
interiors above endpoints,minima endpoints,no negative/below.
- n9best–n9Rphimin rank5,mult2401,nclasses97: minR2 t0
  **+.006290758767105498** (Rφ.5164315747890107,RJ−.0208225700997029,
  Rfull.0031757848687954,Ea2.80124395554572,target1.64954781503681); minRφ
  t1 **+.4296827911491319** (R2 .2614514876514833,RJ.2026295731377013,
  Rfull−.0471444425205547,Ea2.90128785825370,target1.70845992827600).
  t.1 .304424063466916/.774439266506370; t.25 .650018827861404/
  1.035452667143545; t.5 .939978155607974/1.256519525907691; t.75
  .850674145693104/1.107898941648643; t.9 .577469766560335/.793071796970876.
  Interior optimizer t≈6.61e−5 gives .0064993256845/.5168866741770 ABOVE
  endpoint,not drop.
- n9best–n9localRphi grid11 minR2 t0 .006290758767105498; minRφ t1
  **.46407611506135793** (R2 .13676212017765743,RJ.0862568985992192,
  Rfull−.0298188998643925,Ea2.87047648432532,target1.69031626233743);
  interiors above.
- n9Rphimin–n9localRphi minR2 t1 .13676212017765743; minRφ t0
  .4296827911491319; interiors above; none negative.

**E w2:** 12 crystals; only2 pairs dense t step.1: n9best–n9Rphimin and
n9best–n9scan_greedy_1 (greedy1 R2.4246402505996,Rφ.6804149898888).
any_pair_R2_le_0 false,any_pair_Rφ_le_0 false,any_below_n9_R2 false,
any_below_n9_Rφ false; min_pair_R2 t0 **.006290758767103721**;
min_pair_Rφ t1 **.42968279114913344**; interiors above. Greedy pair t.1
.303102/.776831;t.5 .988372/1.299495;t.9 .688088/1.002556;t1
.424640/.680415. Other10 crystals not pair-scanned; no multiweight/SLSQP.

**E w5 PASS independent exact coset-reduced:** K1+K2 rank5,intersection
dim4 size2401,union97 cosets,L2401,q49,cweight.0204081632653,tot_weight
error~1e−15,Zerr2.66e−15. t0 .0062907587671050536/.5164315747890094;
**t.25 .6500188278614059/1.035452667143546; t.5 .9399781556079725/
1.2565195259076913; t.75 .8506741456931022/1.1078989416486404;**
t1 .26145148765148174/.42968279114912966; interiors far above endpoints,
no drop; detailed w1–w4 claims pending at its audit time.

**E w4 endpoints only:** 4 crystals n9best,n9Rphi-min,n9local phi.444148,
n9_R2_improved.118952; mixture evaluator/search NOT completed; no minima.
**E w3 exact theory above; E root PHASE37_RESULTS.md partial/stale re w1
missing but w1 output now exists and audited here.**

**Pod S:** w3 theory present. **w4 other-P9:** single-coset tested3078,
improvement_candidates[],lower_R2_count0,lower_phi_count0,bestR2
.00631102317759 (worse than baseline .006290758767),bestRφ.516487096770
(worse than .516431574789); random-q K0 tested300 lower counts0 best both
baseline .006290758767/.516431574789; K1 tested300 lower0 best baseline
.26145148765/.429682791149; K1_single_coset tested2052 lower0 best baseline;
total random2652,wall23.57s; no drop/negative. w2 coset log only midpoints
best at vertex,no final output snapshot; w1 curves no output snapshot; w5
early pass:false/incomplete predates outputs; no Pod S mixture counterexample.

## 3. Carried

No R2≤0/Rφ≤0 counterexample; no mixture drop below n9; search partial (3
pairs E w1;2 pairs E w2;full simplex/SLSQP incomplete; E w4 no search; Pod S
w1 no output,w2 partial). No proof mixtures cannot beat vertices; no all-n
proof; corridor unchanged. n9 global R2+.006290758767,Rφ+.429682791149;
n15 best R2+.028246190992524234,Rφ+.726389806580; n15 E w2 R2neg0
min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12 best
R2+.043910864451,Rφ+.573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0; n18
exact P18 K117649/all117648 hit/K∩D18={0}/Kperp7^12/D1287–3035/H−L
1.7642078122227147; E w2 n18 minR2+.012581517534207 n9best²,minRφ
+.984583735418306 n6K*³,RJneg4,Rfullneg37; synthesis Pod S split n18 Rφ
min+.909595504277,R2.364658131. n21 exact P21 own-verified K823543/all823542
hit/K∩D21={0}/Kperp7^14=678223072849,D3993–9453,m=θ^-21,H−L2.058242447593166;
overall n21 minR2+.050201623217962 (n12bestR2⊕n9bestR2; own
+.0502016232179465),minRφ+1.01185624525192 (E w2 n9rphi2_line; own
+1.0118562452519209); E w2 17 planes R2neg0/Rφneg0/RJneg2 min−.06161881/
Rfullneg12 min−.98710474503; E w4 direct no negative; Pod S w1/w2/w4 shears
no negative/no below-n9; all positive. Phase35 Grassmannian E w2 22 seeds/
1075 evals no improvement,E w4 3000 proposed/465 evaluated bestR2 diff
1.78e−15 float noise,bestRφ worse,no negative; support baseline185 nodes4
shapes triple9/singleton156/adjacent_pair12/gap2_pair8,C constant20 groups
range≤2.22e−16;type barG≈actual gap tautological,size residual2.6124e−6;
all6 products same4 shapes,R2 positive;Pod S w5 pass:true caveat numeric
only. Phase33 late rigorous G3 interval cert n9 baseline
R2≥.006262318627345616>0 local only;barG worst G2 fails,G3 not
distribution-free positive,G4/G5 numeric. Phase32 C_i≥1/3 sequential true,
C_full distinct .191527553<1/3,Y_full>ln3,Lln3 fails,Gcond positive,
G_stratified invalid,G_det_mass numeric. Phase31 coset-simplex343 vertices
baseline,pairwise342 no R2/Rφ≤0,full343 not completed,Lln7 failed,w1Yidist
erroneous. Phase26 superadditivity FALSE;arbitrary nonface n2 RJ/R2 negative;
PodS lead/w1 violations unreproduced;crystals not in Pn;iteration no all-n
gap. Phase25 P2 higher-degree no cert(d5 LP no output;module2 SOS timeout no
status/Gram/dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown).
Corrected P2 vertex.159996678354<p2.161684456312<p1².384305579362<uniform
.959181065323;B1 min.170320517586/.171582642/.172510703(w1 own),no B1≤0,p2
min B2/RJ.226114669/.234696531;Phase23 t65 Q.159996678<p2.161684456,Rfull
.226431399<p2.260914676 while RJ.282407662,B2.257748344>p2. Phase21
Handelman numeric only;K2 bounds R2 only;corrected mixture Cfull
.199885639488,Rfull.403201620267/per n.067200270>cH;prior .11489899/
.01914983 retracted.V=1 fails p1;harmonic equivalence only;roots≤1 at cH;
support bound refuted at H×H n6;m4 QH² best225/no≥226/225≤α≤299;α(QH²)=21;
Phase13 closures;α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;
Phase11 lower .0908519569864053 valid;CE/Fourier refuted;no new Θ bound.

## Receipts

`outputs/selftest_phase37.json`, `outputs/phase37_claim_audit.json`,
`outputs/mixed_n9_phase37_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.

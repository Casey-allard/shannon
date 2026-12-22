# c7-v-w1 — Phase-37 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 37 (goal round 36), shared
task-181, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase37/pod_v_verify/c7-v-w1/`; phase0–36 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase36_baseline.md`, `submission_phase36_baseline.md`; phase36 hash
baseline `outputs/phase36_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no mixture value below n9 R2
.006290758767 or global n9 R_phi .429682791149.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 NEVER
upper** (authority108–112,Lean114). Mixture search partial/non-exhaustive;
full simplex/SLSQP incomplete; no all-n proof.

## 1. What is constructed — valid P9 face mixture, not a single crystal

Convex combination `p=Σ_j λ_j p_j`, `p_j=1_{H_j}/N`, `H_j=K_j⊥`, N=117649,
λ simplex, distinct n9 hitting crystals. Each `p_j≥0,sum1,Wp_j=θ^-9 1`;
P9 convex ⇒ `p≥0,sum1,Wp=θ^-9 1`: **valid P9 u1 face point / mixture
(pseudocrystal) density, NOT generally a uniform-K⊥ crystal** (support is
union of H_j, weights not uniform on union; intersections nonzero). It is
not a counterexample to hitting-plane geometry; all target/R2/Rphi formulas
apply to general P9 face points.

**Exact algebra (own + E w3):** `Wp_i=θ^-9 1` ⇒ for every pair
`p_i^T W p_j=(1/N)Σ_{y∈H_j}(Wp_i)_y=θ^-9`. Hence
**m=p^T W p=θ^-9 Σλ_iλ_j=θ^-9 constant; Z0=N m=Nθ^-9=2.41597735261586**
(N117649; θ^-9=2.05354686620019e−5). Pod S w3 formula
`m=Σλ²θ^-9+2Σc_ab` initially left cross `c_ab` unknown; actually
`c_ab=θ^-9` constant, so same constant; E w3 proof correct.
Row law `p_y=Σλ_j1_{y∈H_j}/N`, `K_x(x+d)=Σλ_j μ_{j,x}(d)`,
`μ_{j,x}(d)=W_d1_{x+d∈H_j}/Z0` a probability on box offsets for every x;
`p_x=Σλ_j1_{x∈H_j}/N`; target=`E[a]ln1/u`, `E[a]=p^T(W∘A)p/m`;
R2=ΣE[−lnC_i]−target; R_phi=ΣEφ(C_i)−target; R_J=Σ−lnE[C_i]−target;
R_full=−lnE[C_full]−target. **H−L concave ≥ΣλH(p_j)−9lnθ=.882103906111**
(strict if different H/coset); mixtures increase H−L; no H−L refutation.
**No general convexity/concavity theorem** for R2/R_phi along distinct-K
mixtures; same-K coset interiors above vertices (Phase31) is not proof.

Own `scripts/audit_mixed_n9_phase37.py` → `outputs/mixed_n9_phase37_audit.json`.
Own verified algebra/definitions; interior numerical values cross-checked
across E w1 exact, E w2, E w5 independent exact coset-reduced evaluator
(agreement ~1e−12); no own from-scratch mixture DP performed.

## 2. Exact mixture values / searches

**E w1 exact evaluator (delivered late; E root summary stale saying absent):**
3 crystals n9best K `[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],
[0,0,0,0,0,0,1,2,3]]`, n9Rphimin K `[[1,0,4,3,5,1,0,6,0],
[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`, n9localRphi K
`[[1,0,6,6,3,5,0,3,5],[0,1,2,5,2,3,0,4,4],[0,0,0,0,0,0,1,2,3]]`;
**3 pairs** grids21/11/11 (t=0:.05:1 or .1). **All interiors above endpoints;
minima at endpoints; no R2/Rphi≤0/no below-global/n9 minima.**
- n9best–n9Rphimin: rank5,multiplicity2401,nclasses97. Grid minR2 at t0
  **+.006290758767105498** (Rphi .5164315747890107,RJ−.0208225700997029,
  Rfull+.0031757848687954,Ea2.80124395554572,target1.64954781503681);
  minRphi at t1 **+.4296827911491319** (R2 .2614514876514833,
  RJ .2026295731377013,Rfull−.0471444425205547,Ea2.90128785825370,
  target1.70845992827600). Samples t.1 R2 .304424063466916/Rphi
  .774439266506370; t.25 .650018827861404/1.035452667143545; t.5
  .939978155607974/1.256519525907691; t.75 .850674145693104/1.107898941648643;
  t.9 .577469766560335/.793071796970876. Interior optimizer from endpoint
  t≈6.61e−5 gives R2 .0064993256845/Rphi .5168866741770 — **above endpoint,
  not a drop**.
- n9best–n9localRphi: grid11, minR2 t0 .006290758767105498; minRphi t1
  **.46407611506135793** (R2 .13676212017765743,RJ .0862568985992192,
  Rfull−.0298188998643925,Ea2.87047648432532,target1.69031626233743);
  interiors above; one-negative check false.
- n9Rphimin–n9localRphi: grid11, minR2 t1 .13676212017765743;
  minRphi t0 **.4296827911491319**; interiors above; no negatives.

**E w2:** 12 crystals assembled (includes greedy seeds); **only 2 pairs**
dense step.1: n9best–n9Rphimin and n9best–n9scan_greedy_1 (greedy1
R2 .4246402505996,Rphi .6804149898888). any_pair_R2_le_0 false,
any_pair_Rphi_le_0 false, any_below_n9_R2 false, any_below_n9_Rphi false;
min_pair_R2 at t0 **.006290758767103721**; min_pair_Rphi at t1
**.42968279114913344**; interiors above. Greedy pair samples t.1
.303102/.776831;t.5 .988372/1.299495;t.9 .688088/1.002556;t1
.424640/.680415. Other10 crystals not pair-scanned; no multiweight/SLSQP/
projected optimization.

**E w5 PASS independent exact coset-reduced grid:** K1+K2 rank5,intersection
dim4 size2401,union97 cosets,L_size2401,qsize49,cweight.0204081632653;
tot_weight error~1e−15,Zerr2.66e−15. t0 R2 .0062907587671050536/Rphi
.5164315747890094; **t.25 .6500188278614059/1.035452667143546; t.5
.9399781556079725/1.2565195259076913; t.75 .8506741456931022/
1.1078989416486404;** t1 .26145148765148174/.42968279114912966. Interiors
far above endpoints; no drop. PTC noted w1–w4 detailed claims pending at
its audit time.
**E w4 partial endpoints only:** 4 crystals n9best,n9Rphi-min,n9local
phi.444148,n9_R2_improved.118952; exact mixture evaluator/search NOT
completed; no mixture minima claims. **E w3 theory exact above.**
**E root PHASE37_RESULTS.md** is partial/stale (w1 missing announcement);
w1 output exists and is audited here; no evidence of drop.

**Pod S:** w3 theory present (same parenthetical cross c_ab unknown resolved
by E w3/own constant proof). w4 other-P9 scans find **no improvement**:
single-coset tested3078, improvement_candidates[],lower_R2_count0,
lower_phi_count0,bestR2 .00631102317759 (ε1e−5 away, worse than baseline
.006290758767),bestRphi .516487096770 (worse than .516431574789); random-q
K0 tested300 lower counts0 best both baseline .006290758767/.516431574789;
K1 tested300 lower0 best baseline .26145148765/.429682791149;
K1_single_coset tested2052 lower0 best baseline; total random2652,wall23.57s;
no drop/negative. w2 coset-search log only midpoints, best at vertex, no final
output at snapshot; w1 mixture curves no output at snapshot. w5 early
pass:false/incomplete predates outputs; no Pod S mixture counterexample.

## 3. Verdict / carried

Mixtures valid P9 face densities; m=θ^-9 constant; H−L grows; no mixture
value below n9 R2 .006290758767 or global n9 R_phi .429682791149 and no
R2/R_phi≤0 in completed evaluations; search partial (E w1 3 pairs/3 crystals;
E w2 2/66 pairs; full simplex/SLSQP incomplete; E w4 no search; Pod S w1
no output, w2 partial log). No proof mixtures cannot beat vertices; no all-n
proof; no Θ bound; corridor unchanged. Own from-scratch mixture DP not run;
relied on exact algebra plus E w1/E w2/E w5 cross-audit and Pod S w4 scans.

Carried: no R2≤0/Rφ≤0 counterexample; n9 global R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580; n15 E w2
R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12
best R2+.043910864451,Rφ+.573899143626; n6 K*/lead/exhaustive no R2/Rφ≤0;
n18 exact P18 K117649/all117648 hit/K∩D18={0}/Kperp7^12/D1287–3035/
H−L1.7642078122227147; E w2 n18 minR2+.012581517534207 n9best²,
minRφ+.984583735418306 n6K*³,RJneg4,Rfullneg37; synthesis Pod S split
n18 Rφ min+.909595504277,R2.364658131 positive. n21 exact P21 own-verified
K823543/all823542 hit/K∩D21={0}/Kperp7^14=678223072849,D3993–9453/m=θ^-21/
H−L2.058242447593166; overall lowest n21 R2+.050201623217962
(n12bestR2⊕n9bestR2; own+.0502016232179465),Rφ min+1.01185624525192
(E w2 n9rphi2_line; own+1.0118562452519209); E w2 17 planes R2neg0/Rφneg0/
RJneg2 min−.06161881/Rfullneg12 min−.98710474503; E w4 direct no negative;
Pod S w1/w2/w4 n21 shears no negative/no below-n9; all positive. Phase35
Grassmannian E w2 22 seeds/1075 evals no improvement,E w4 3000 proposed/
465 evaluated bestR2 diff1.78e−15 float noise,bestRφ worse,no negative;
support baseline185 nodes4 shapes triple9/singleton156/adjacent_pair12/
gap2_pair8,C constant20 groups range≤2.22e−16;type barG≈actual gap
tautological,size residual2.6124e−6;all6 products same4 shapes,R2 positive;
Pod S w5 pass:true caveat numeric only. Phase33 late rigorous G3 interval
cert n9 baseline R2≥.006262318627345616>0 local only;barG worst G2 fails,
G3 not distribution-free positive,G4/G5 numeric. Phase32 C_i≥1/3 sequential
true,C_full distinct .191527553<1/3,Y_full>ln3,Lln3 fails,Gcond positive,
G_stratified invalid,G_det_mass numeric. Phase31 coset-simplex343 vertices
baseline,pairwise342 no R2/Rφ≤0,full343 not completed,Lln7 failed,w1Yidist
erroneous. Phase26 superadditivity FALSE;arbitrary nonface n2 RJ/R2 negative;
PodS lead/w1 violations unreproduced;crystals not in Pn;iteration no all-n
gap. Phase25 P2 higher-degree no cert(d5 LP no output;module2 SOS timeout no
status/Gram/dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown).
Corrected P2 vertex.159996678354<p2.161684456312<p1².384305579362<uniform
.959181065323;B1 min.170320517586/.171582642/.172510703(w1 own),no B1≤0,
p2 sampled min B2/RJ.226114669/.234696531;Phase23 t65 Q.159996678<p2
.161684456,Rfull.226431399<p2.260914676 while RJ.282407662,B2.257748344>p2.
Phase21 Handelman numeric only;K2 bounds R2 only;corrected mixture Cfull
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

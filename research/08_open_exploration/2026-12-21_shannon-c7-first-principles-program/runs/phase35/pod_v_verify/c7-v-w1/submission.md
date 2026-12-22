# c7-v-w1 — Phase-35 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 35. **Tree:**
tree-6be26c8968d658d3. **Shared task:** task-175. **Write scope:** only
`runs/phase35/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
README_phase34_baseline.md, submission_phase34_baseline.md.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/Rφ≤0 counterexample; no Grassmannian drop below n9 R2
.006290758767 or global n9 Rφ .429682791149.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never
upper** (authority108–112,Lean114).

## 1. Grassmannian search

Own `scripts/audit_grassmann_support_phase35.py` →
`outputs/grassmann_support_phase35_audit.json`.

**E w2:** 22 seeds,1075 evals,RREF/entry/column/generator/shear moves,4
hillclimb+4 SA160. Hillclimb from n9best R2 stops step0 at baseline
**R2 .006290758767103277** (n9best rows [[1,0,1,2,4,1,0,0,6],
[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]],Rphi.516431574789,RJ
−.0208225700997). Best R2 unchanged; best **Rphi .429682791149131** at
n9Rphimin rows [[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],
[0,0,0,0,0,0,1,2,3]]; best RJ−.0208225700997; best Rfull−.204708068915
negative; no negative R2/Rphi.

**E w4:** proposed3000,rankfail0,hittingfail2535,evaluated465,RREF/anneal
two seeds+random hitting seeds,elapsed2.10s; best_R2_value
.006290758767102167 vs baseline .006290758767103943 — **1.78e−15 float
noise** different RREF repr, NOT genuine drop; below_baseline_R2 only
['n9best_R2']; best_Rphi .429683371984076 at start slightly worse than
global .429682791139; below_global_Rphi[],negative_R2/Rphi[]; not exhaustive.
E w3 geometry output present; E w5 PASS may be early pending detailed audit.

## 2. Support-type extraction

Pod S w1 nodes/w2 type envelope/w3 finite-state/w4 products/w5 audit.
**Baseline185 nodes**, levels[1,3,7,11,23,23,39,39,39]:
- contiguous_triple s3 count9 mass3.81165412653436;
- singleton s1 count156 mass4.20041207975955;
- adjacent_pair s2_d1 count12 mass.616243729184926;
- gap2_pair s2_d2 count8 mass.371690064521170; counts185,masses9.
Per-level: L0 triple1; L1 triple1,gap2_pair2;L2 triple1,singleton4,
adjacent_pair2;L3 triple1,adjacent_pair4,gap2_pair6;L4 singleton23;L5
triple5,singleton12,adjacent_pair6;L6/7/8 singleton39. Representative atoms:
L0 triple q[.792958893667,.103520553166,.103520553166],C.650216816902,
Y.430449407248; L1 gap2_pair C.714205544033; L1 triple C.847369104042; L2
adjacent_pair C.530629348821; L2 triple C.576242439661; singleton C1.
**C constant within each (level,type) group:20 groups,max range2.22e−16.**
Type barG sum **.027113328866836095** vs actual gap .027113328866836428,
residual3.33e−16,RJ+barG_type .006290758767103888; size barG
.027110716433221993,residual2.612433614435e−6,RJ+size .00628814633349.
All six w4 product/order crystals only same4 shapes,no new type;barG_type=
actual gap numerically residual≤1e−12,RJ+type=R2>0;size residual up to
5.2249e−6; R2 values .006290758767,.012581517534,.06149421595,
.043910864451,.0282461909925,.109497402081 all positive.
**Pod S w5 final pass:true complete:true, caveat:** type envelope numerical
tautological identity only (within each exact support-type C constant,20
groups), not rigorous certificate/distribution-free/all-n proof. E w5 PASS
(independent n9best rank3,pivots[0,1,6],342 words hit,D39,R2.006290758767,
Rphi.516431574789,RJ−.0208225701,Rfull.003175785); detailed audit pending.

## 3. Carried

No R2≤0/Rφ≤0 counterexample. n9 global R2+.006290758767,Rφ+.429682791149;
n15 best R2+.028246190992524234,Rφ+.726389806580 positive; n15 E w2 R2neg0
min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12 best
R2+.043910864451,Rφ+.573899143626; n6 K*/lead and exhaustive no R2/Rφ≤0;
RJ/Rfull negative real n6/n9/n12/n15. Phase34 n18 exact P18 own-verified
K117649 all117648 hit,K∩D18={0},Kperp7^12,D1287–3035,H−L1.7642078122227147;
E w2 48 planes minR2+.012581517534207(n9best²=2×n9),minRφ+.984583735418306
(n6K*³),RJneg4,Rfullneg37; E w4 partial no negative/no below-n9 R2;
synthesis Pod S split n18 Rφ min+.909595504277,R2.364658131 positive.
Phase33 late rigorous G3 interval cert n9 baseline per synthesis:
R_J+ΣG3∈[.006262318627345616,.006262716117765551],**R2≥
.006262318627345616>0 local only**;barG worst G2 fails,G3 not
distribution-free positive,G4/G5 numeric only. Phase32 C_i≥1/3 sequential
true(support≤3;own minC baseline .530629,closest mixture .334492>1/3);
C_full distinct .191527553<1/3,Y_full>ln3;Lln3 G2 fails;Gcond positive;
G_stratified invalid;G_det_mass numeric. Phase31 coset-simplex343 vertices
baseline,pairwise342 no R2/Rφ≤0,full343 not completed,Lln7 envelope failed,
w1Yidist erroneous. Phase26 superadditivity FALSE;arbitrary nonface n2 RJ/R2
negative;PodS lead/w1 violations unreproduced;crystals not in Pn;iteration
no all-n gap. Phase25 P2 higher-degree no cert(d5 LP no output;module2 SOS
timeout no status/Gram/dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks
unknown). Corrected P2 vertex.159996678354<p2.161684456312<p1².384305579362<
uniform.959181065323;B1 min.170320517586/.171582642/.172510703(w1 own),no
B1≤0,p2 still sampled min B2/RJ.226114669/.234696531;Phase23 t65 Q
.159996678<p2.161684456,Rfull.226431399<p2.260914676 while RJ.282407662,
B2.257748344>p2. Phase21 Handelman numeric only;K2 bounds R2 only;corrected
mixture Cfull.199885639488,Rfull.403201620267/per n.067200270>cH;prior
.11489899/.01914983 retracted. V=1 fails p1;harmonic equivalence only;roots≤1
at cH;support bound refuted at H×H n6;m4 QH² best225/no≥226/225≤α≤299;
α(QH²)=21;Phase13 closures;α(C7⁴)=108 never upper;Phase12 n2 LB1/16
invalid/correct0;Phase11 lower.0908519569864053 valid;CE/Fourier refuted;no
new Θ bound.

## Receipts

`outputs/selftest_phase35.json`, `outputs/phase35_claim_audit.json`,
`outputs/grassmann_support_phase35_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.

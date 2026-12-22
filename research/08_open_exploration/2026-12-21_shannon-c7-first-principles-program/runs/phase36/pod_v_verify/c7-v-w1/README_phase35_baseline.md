# c7-v-w1 — Phase-35 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 35 (goal round 34), shared
task-175, tree `tree-6be26c8968d658d3`. Write scope only
`runs/phase35/pod_v_verify/c7-v-w1/`; phase0–34 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Baseline docs
`README_phase34_baseline.md`, `submission_phase34_baseline.md`; phase34 hash
baseline `outputs/phase34_hashes_baseline.json`.

## Answer

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound; no R2≤0/R_phi≤0 counterexample; no drop below n9 R2 .006290758767
or global n9 R_phi .429682791149 from Grassmannian search.** Corridor
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`. **α(C7⁴)=108
NEVER upper** (authority108–112,Lean114). All evidence finite/non-exhaustive;
support-type barG_type is a numerical/tautological identity, not an all-n proof.

## 1. Grassmannian search checked

Own `scripts/audit_grassmann_support_phase35.py` →
`outputs/grassmann_support_phase35_audit.json`.

**E w2** (`01_grassmann_search.json`): **22 seeds,1075 evaluations**;
RREF/entry/column/generator/shear moves; 4 hillclimb runs +4 SA runs160 steps.
Hillclimb from n9best R2 stops at step0, baseline **R2 .006290758767103277**
(n9best rows `[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],
[0,0,0,0,0,0,1,2,3]]`, RREF equivalent original shear), Rphi .516431574789,
R_J −.0208225700997. Best overall R2 still .006290758767103277; best
**Rphi .429682791149131** at n9Rphimin rows `[[1,0,4,3,5,1,0,6,0],
[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`; best R_J −.0208225700997; best
**R_full −.204708068915174** negative at an SA shearing; no negative R2/Rphi.

**E w4** (`grassmann_search.json`): proposed3000, rankfail0, hittingfail2535,
**evaluated465**, RREF/anneal from two seeds plus random hitting seeds,
elapsed2.10s; not exhaustive. best_R2_value .006290758767102167 vs
nth_baseline .006290758767103943 — difference **1.78e−15 float noise**, a
different RREF representation, NOT a genuine drop; `below_baseline_R2` only
`['n9best_R2']`. best_Rphi .429683371984076 at start is slightly WORSE than
global .429682791139; `below_global_Rphi:[]`; negative_R2/negative_Rphi[]
both empty. E w3 Grassmann geometry output present; E w1 Grassmann candidate
outputs may be partial at snapshot; E w5 PASS may be early/pending detailed
audit.

## 2. Support-type extraction checked

Pod S w1–w5 support outputs `outputs/01_support_nodes.json`,
`outputs/01_type_envelope.json`, `outputs/01_finite_state.json`,
`outputs/01_support_types.json`, w5 verify. Own checks from w1 nodes.

**Baseline n9 census (K rows (4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),
(0,0,0,0,0,0,1,2,3); D39,Z2.41597735261586,Ea2.80124395554572,
target1.64954781503681,Cfull.191527553174288,Rfull.00317578486879):**
- **185 nodes**, levels counts `[1,3,7,11,23,23,39,39,39]`.
- Normalized support shapes/counts/masses: **contiguous_triple s3 {−1,0,1}
  count9 mass3.81165412653436; singleton s1 {0} count156 mass4.20041207975955;
  adjacent_pair s2_d1 {0,±1} count12 mass.616243729184926; gap2_pair s2_d2
  {−1,1} count8 mass.371690064521170**; counts sum185,masses sum9.
- Per-level types: L0 triple1; L1 triple1,gap2_pair2; L2 triple1,singleton4,
  adjacent_pair2; L3 triple1,adjacent_pair4,gap2_pair6; L4 singleton23;
  L5 triple5,singleton12,adjacent_pair6; L6,L7,L8 singleton39 each.
- q/probabilities/C/Y atoms in w1 nodes; representative values: L0 triple
  q[.792958893667,.103520553166,.103520553166], C=.650216816902,
  Y=.430449407248; L1 gap2_pair C=.714205544033; L1 contiguous_triple
  C=.847369104042; L2 adjacent_pair C=.530629348821; L2 contiguous_triple
  C=.576242439661; singleton C=1. **C constant within every (level,type)
  group,20 groups,max range2.22e−16(float)** — does not imply C constant
  across crystals/levels.
- **Type-conditioned barG is effectively tautological numerically:** once
  exact normalized support type conditioned, conditional Y constant within
  group; barG_type sum **.027113328866836095** vs actual gap
  .027113328866836428 (residual **3.33e−16**); R_J+barG_type=
  .006290758767103888. Size-conditioned barG sum .027110716433221993,
  residual2.612433614435e−6; R_J+barG_size=.00628814633349.
- **Pod S w4 six tested crystals** (n9 baseline; n18 n9bestR2² D1521;
  n12 K*² D121; n12 order; n15 n6bestR2+n9bestR2 D429; n15+line n18 D1287):
  only the **same four support shapes**, no new type; `barG_type` equals
  actual gap numerically (residual≤1e−12), R_J+barG_type=R2>0; size envelope
  residual up to5.2249e−6; known values R2 .006290758767,.012581517534,
  .06149421595,.043910864451,.0282461909925,.109497402081 positive.
- **Pod S w5 final pass:true,audit_complete:true**, discrepancy/caveat:
  type envelope wording must be numerical identity only, not rigorous
  certificate, because within each (level,support-type) C is constant
  (verified20 groups zero variation); grouping by exact support type
  trivially recovers actual gap; **not a distribution-free/all-n proof or
  rigorous interval certificate**. No new counterexample. E w5 status PASS
  (independent RREF/hitting/D-trie n9best rank3,pivots[0,1,6],342 nonzero
  words hit,D39,R2.006290758767,Rphi.516431574789,RJ−.0208225701,Rfull
  .003175785); detailed E-w1/w2/w3/w4 audit may be pending at snapshot.

## 3. Carried (unchanged)

No R2≤0/Rφ≤0 counterexample. n9 global R2+.006290758767,Rφ+.429682791149;
n15 best R2+.028246190992524234,Rφ+.726389806580 positive; n15 E w2 R2neg0
min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12 best
R2+.043910864451,Rφ+.573899143626; n6 K*/lead and exhaustive no R2/Rφ≤0;
RJ/Rfull negative real n6/n9/n12/n15. Phase34 n18 exact P18 own-verified
K117649 all117648 hit{3,4},K∩D18={0},Kperp7^12,D1287–3035,H−L
1.7642078122227147; E w2 48 planes minR2+.012581517534207 at n9best²=2×n9,
minRφ+.984583735418306 at n6K*³,RJneg4,Rfullneg37; E w4 partial no negative/
no below-n9 R2; synthesis records Pod S split n18 Rφ min+.909595504277
(D? n6bestR2⊕n9bestRphi⊕line,R2.364658131) below E's .961995953222 but
positive. Phase33 late rigorous G3 interval certificate n9 baseline per
synthesis: R_J+ΣG3∈[.006262318627345616,.006262716117765551],
**R2≥.006262318627345616>0 local only**; barG worst G2 fails, G3 not
distribution-free positive (constant Y→0); G4/G5 numeric only. Phase32
C_i≥1/3 sequential true (support≤3; own minC baseline .530629,closest
mixture .334492>1/3); C_full distinct .191527553<1/3,Y_full>ln3; L=ln3 G2
fails; Gcond positive; G_stratified invalid; G_det_mass numeric. Phase31
coset-simplex343 vertices baseline,pairwise342 no R2/Rφ≤0,full343 not
completed,Lln7 envelope failed,w1Yidist erroneous. Phase26 superadditivity
FALSE; arbitrary nonface n2 RJ/R2 negative; PodS lead/w1 violations
unreproduced; crystals not in Pn; iteration no all-n gap. Phase25 P2
higher-degree no cert (d5 LP no output;module2 SOS timeout no status/Gram/
dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown). Corrected
P2 vertex.159996678354<p2.161684456312<p1².384305579362<uniform.959181065323;
B1 min.170320517586/.171582642/.172510703(w1 own),no B1≤0,p2 still sampled
min B2/RJ.226114669/.234696531; Phase23 t65 Q.159996678<p2.161684456,Rfull
.226431399<p2.260914676 while RJ.282407662,B2.257748344>p2. Phase21
Handelman numeric only;K2 bounds R2 only;corrected mixture Cfull
.199885639488,Rfull.403201620267/per n.067200270>cH;prior .11489899/
.01914983 retracted. V=1 fails p1;harmonic equivalence only;roots≤1 at cH;
support bound refuted at H×H n6;m4 QH² best225/no≥226/225≤α≤299;α(QH²)=21;
Phase13 closures;α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;
Phase11 lower .0908519569864053 valid;CE/Fourier refuted;no new Θ bound.

## Receipts

`outputs/selftest_phase35.json`, `outputs/phase35_claim_audit.json`,
`outputs/grassmann_support_phase35_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`; submission.json mirrors hashes.

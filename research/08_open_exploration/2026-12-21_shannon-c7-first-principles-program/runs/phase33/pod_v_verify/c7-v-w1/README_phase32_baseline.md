# c7-v-w1 — Phase-32 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 32 (goal round 31),
shared task-166, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase32/pod_v_verify/c7-v-w1/`; phase0–31 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase31_baseline.md`, `submission_phase31_baseline.md`;
phase31 hash baseline `outputs/phase31_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-32 materials; no
counterexample to R2/R_phi positivity or to H−L/Θ.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**C_i≥1/3 is TRUE for the sequential conditional collision C_i in these
collision laws (structural support≤3), but NOT for C_full. The L=ln3
mean+variance envelope fails n9 baseline by .000944; three-moment G3 and the
support-class conditional envelope Gcond numerically certify positive R2 at
n9 baseline (Gcond all13 tested crystals) — valid numerical lower bounds,
not exact/rational/interval certificates, no all-n proof, no Θ(C7) proof.**

**C_i≥1/3 / support≤3 claim — TRUE for C_i, false for C_full**
* Own `scripts/audit_support3moment_phase32.py` →
  `outputs/support3moment_phase32_audit.json`; own support checks
  `outputs/Ci_support_own_audit.json`; G3 `G3_own_audit.json`; Gcond
  `Gcond_own_audit.json`.
* Structural proof: for H-periodic rows at the hitting-plane u1 kernel,
  next offset d_i∈{−1,0,1} (W nonzero only difference 0,±1), so conditional
  q_i has at most **3** supporting next symbols, regardless of q/syndrome/
  prefix. C_i=Σ p²≥1/support≥**1/3** (equality only uniform on 3); C_i≤1;
  Y_i=−lnC_i∈[0,ln3]. Own full trie checks: every node max children3,
  nodes with support>3=0; baseline min C=.5306293488; mixtures:
  g=(1,0,0)t=.5 minC=.35727445, g=(3,5,6)t=.5 minC=.33449244 (closest to
  1/3, still >), g=(1,0,2)t=.1 minC=.40804444, uniform minC=.36299394;
  no C<1/3. Pod S w1 summary: all tested n9/n6 crystals C≥1/3, global min
  C=.455594 (n9 bestRphi), Ymax=.786152<ln3; no violation. Max support per
  baseline level [3,3,3,3,1,3,1,1,1]; deterministic levels contribute0.
* **C_full is a different functional:** baseline C_full=.191527553<1/3,
  Y_full=−lnC_full=1.65272>ln3, R_full=.003175785. The support≤3 bound does
  NOT apply to C_full or R_full; use full range/L=ln7 there. Do not conflate
  C_i (sequential conditional collision) with C_full (full-row collision).

**Support-sharpened mean+variance L=ln3 — still fails n9 baseline**
* Own G2 formula G(μ,v;L=ln3) gives ΣG2=**.0198784628659463**, R_J=
  −.0208225700997331 → R_J+ΣG2=**−.000944107233787<0**,
  c_env2=(R_J+ΣG2)/9=**−.000104900803754<0**. Actual gap Σg=
  .0271133288668367 exceeds ΣG2 by .00723486600089. Root .01987846/.02082257/
  .000944 reproduced; per-level L_i=ln(max_support) same L=ln3 at every
  non-deterministic level (no level with max support2), so no improvement.
* E w4 all tested crystals (13 rows): only `n9best` has negative
  R_J+ΣG; n6 K* min positive R_J+ΣG=.020530>0; n9/n12/n15/H3/direct sums
  positive; random n6 scan647 positive_shortfall_count0; any_G_gt_g none.
  Base envelope cannot certify R2>0 only at n9 baseline; no atomic/Lmax
  refinement closes it; no R2≤0 counterexample.

**Support-stratified / deterministic-mass candidates**
* **E w2 `G_stratified` is NOT a valid lower bound.** SumG_stratified=
  .036474842212 > actual Σg=.027113328867; per-level e.g level2
  .002918058027 > g .002319436706; level3 .022048671655 > .017281463891.
  It is a weighted average of conditional Jensen gaps, not a lower bound on
  global g; E w2 `safe_bounds.stratified:true` merely tests >−R_J and is
  invalid. Do not use.
* E w2 `G_det_mass` (atom mass at Y=0 + grid LP on [0,L]) sum
  .026232050823>−R_J, below actual gap at levels; grid401 sum
  .026232461882; but no dual/slack/exact certificate; support_class_LP and
  third_LP arrays empty; numeric candidate only, not rigorous proof.

**Three-moment G3 — numerical certification at n9 baseline**
* Definition G3(μ,m2,m3)=μ+ln min E[e^{−Y}] subject moments through third,
  Y∈[0,ln3]; {1,y,y²,y³,e^{−y}} extended Chebyshev; two-point Gaussian
  extremizer with nodes a,b from mean,var,skew; own formula recompute
  exactly matches Pod S w3.
* Own: G3 levels [0,.002319436706,.017264762491,.000726520848,0,
  .006774367227,0,0,0], **ΣG3=.0270850872719284**, R_J+ΣG3=
  **+.006262517172>0**, c3=**.000695835241**. Own G3≤actual gap all levels.
* Pod S w5 conservative dual-adjusted lower bound: raw primal G3 sum
  .027085146353 and w2 raw sum .027085378887 slightly exceed actual gaps
  at levels1,3 (raw .00231943893>.00231943671; .00072652631>.00072652839?)
  due grid/LP tolerance; corrected downward by dual slacks
  (~1e−8–3.4e−8): **ΣG3_adj=.0270850523742066**, R_J+ΣG3_adj=
  **+.006262482274>0**, c_env3=**.000695831364**, G3_adj≤actual all levels.
  Raw values must not be used unadjusted; conservative adjusted bound is
  valid numerically. **Numerical LP/cubic-dual only, no exact rational/
  interval certificate; baseline only.**

**Support-class conditional envelope Gcond — closes n9 tighter, all tested crystals**
* Partition each level's prefixes by support class s∈{1,2,3}; use correctly
  normalized conditional μ_s=E[Y|s], v_s=Var(Y|s), L=ln s (w4 initial
  unnormalized support-class μ_s,v_s in E w2 are not conditional moments;
  w4 corrected output normalizes). G_s=G(μ_s,v_s;ln s)≤conditional gap;
  hence E[e^{−Y}|s]≥exp(G_s−μ_s) and global
  `Gcond=μ+ln Σ_s mass_s exp(G_s−μ_s) ≤ g` is a valid lower bound.
* Own recomputation from E w4 `cond_classes` matches exactly: n9 Gcond
  levels [-2.8e−16,.002319436706,.017281463891,.000723915955,0,
  .006785899881,-2.2e−16,-2.2e−16,-2.2e−16]; **ΣGcond=
  .0271107164332205**, R_J+ΣGcond=**+.006288146333488>0**,
  c_cond=**.000698682926**, Gcond≤actual gap all levels; actual gap
  shortfall only **2.6124e−6**.
* E w4 updated all13 rows: any_Gcond_gt_g all false; negative_RJ_plus_
  sumGcond empty; min R_J+ΣGcond `n9best` positive; n9 baseline and all
  tested n6/n9/n12/n15/H3 have positive certified lower bound. E w5 PASS
  independently reproduced support-class ΣG_class=.027110716433≤actual gap
  and R_J+ΣG_class=.006288146333>0; calls support-aware closure valid.
* **This is a verified numerical lower-bound certification at finite tested
  crystals (baseline/all13), not an exact rational/interval proof, not
  universal all-n/all-k, and not a proof of Θ(C7).** No R2≤0/Rφ≤0
  counterexample.

**Other audits**
* Pod S w5 final pass:true, audit_complete:true. Discrepancies: w2 raw G3
  slightly exceeds actual at levels1,3 (corrected downward); w4 atomic
  base envelope is 2-moment/support (not 3-moment) and base L3 fails n9;
  w1 raw moments_crystals baseline entry erroneous (D1,HminusL−4.9556) —
  corrected summary moments match w3/w5 to5e−13, ignore H_minus_L field;
  no counterexample/exact cert.
* Pod S w2 3-moment raw sum .027085378887 (overestimate slightly);
  Pod S w3 formula sum .027085087272; w5 dual-adjusted .027085052374.
* E w5 final status PASS: base L3 fails n9; stratified invalid; det/third
  candidates positive; support-class closure valid; no all-n proof.
* No R2≤0/R_phi≤0 counterexample; no complete Θ(C7) proof; no Θ bound moved.

**Carried (unchanged):** n9 global tested minima R2+.006290758767102833,
Rφ+.429682791149131; n15 best R2+.028246190992524234 (n6bestR2⊕n9shear),
best Rφ+.726389806580 (n12bestRphi⊕line),both positive; n15 E w2 268
planes R2neg0 min+.037037866742,Rφneg0 min+.808879819893,RJneg2,
Rfullneg263; n12 best R2+.043910864451,Rφ+.573899143626,no R2/Rφ≤0; n6
K*/lead and exhaustive no R2/Rφ≤0; RJ/Rfull negative real at n6/n9/n12/n15.
Phase31 coset-simplex: all343 vertices baseline; pairwise342 no R2/Rφ≤0,
full343-simplex not completed; variance L=ln7 envelope failed baseline
(RJ+ΣG−.005204<0); w1_Yidist erroneous. Phase26 universal superadditivity
FALSE; arbitrary nonface n2 RJ/R2 negative; Pod S lead/w1 violations
unreproduced; crystals not in Pn; iteration no all-n linear gap. Phase25
P2 higher-degree certificates absent (orbit counts d0..6[1,1,10,73,808,
7639,67224],cum[1,2,12,85,893,8532,75756]; d5 LP no output; module2 SOS
17426 vars/2925 constraints/Aaug nnz764070 timeout no status/Gram/eigs/
residual/cert/Farkas; d3/d4/level1 numeric infeasible only; d5/d6 ranks
unknown; Hessian concavity evidence only). Corrected P2 vertex
.159996678354<p2 .161684456312<p1² .384305579362<uniform .959181065323;
B1 min .170320517586(w2)/.171582642(w4)/.172510703(w1 own),no B1≤0,p2
still sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ
.282407662,B2 .257748344>p2. Phase21 Handelman numeric only; K2 bounds R2
only; corrected mixture Cfull .199885639488,Rfull .403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V≡1 fails p1;
finite-DAG harmonic equivalence only; roots≤1 at cH;no universal V/ρ
proof; support bound refuted at H×H n6; m4 QH² best225,no code≥226;
225≤α(QH²)≤299(θ²299.548039152,no improvement;rowfibre LP321.5625/MILP
dual320 weaker);no α≥260/290/300 or θ-tightness proof;α(QH²)=21;
Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};
nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2 LB1/16
invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refuted;no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase31_baseline.md, submission.md,
│   submission_phase31_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase32.py, audit_phase32_claims.py,
│           audit_support3moment_phase32.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase32.json/txt, phase32_claim_audit.json/txt,
    support3moment_phase32_audit.json/txt, Ci_support_own_audit.json,
    G3_own_audit.json, Gcond_own_audit.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase31_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound; no R2≤0/Rφ≤0
counterexample. C_i≥1/3 true for sequential conditional C_i (support≤3
structural; own minC baseline .530629, closest mixture .334492>1/3; C_full
distinct .191527553<1/3,Y_full>ln3). Support L=ln3 mean+variance envelope
fails n9 by .000944 (ΣG2=.019878463,RJ+ΣG2=−.000944107<0,c_env2=−.000104901
negative); only n9best among tested crystals. G_stratified invalid
(.03647484>actual gaps .02711333). Three-moment G3 numerically closes
baseline: own ΣG3=.027085087272,RJ+ΣG3=.006262517172,c3=.000695835241;
w5 dual-adjusted ΣG3=.027085052374,RJ+adj=.006262482274,c3=.000695831364,
≤actual all levels. Support-class Gcond closes tighter: own
ΣGcond=.027110716433,RJ+ΣGcond=.006288146333,c_cond=.000698682926,gap
shortfall2.6124e−6; Gcond≤actual all levels; E w4 all13 tested
any_Gcond_gt_g false,all RJ+Gcond>0; E w5 PASS. Numerical only; finite
tested crystals; no exact rational/interval cert; no all-n proof; no Θ
bound; corridor unchanged; α(C7⁴)=108 never upper.

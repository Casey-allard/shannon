# c7-v-w1 — Phase-32 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 32. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-166. **Write scope:** only
`runs/phase32/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase31_baseline.md`, `submission_phase31_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).
**No R2≤0/Rφ≤0 counterexample; no all-n/Θ proof.** Support-sharpened
mean+variance L=ln3 fails n9; three-moment G3 and support-class Gcond
numerically certify positive R2 at baseline (Gcond all13 tested crystals),
but are numerical lower bounds, not exact/rational/interval proofs.

## 1. C_i≥1/3 / support≤3 — true for C_i, not C_full

Own `scripts/audit_support3moment_phase32.py` →
`outputs/support3moment_phase32_audit.json`; `Ci_support_own_audit.json`;
`G3_own_audit.json`; `Gcond_own_audit.json`.
**Structural proof:** H-periodic row next offset d_i∈{−1,0,1}; conditional
q_i supported on ≤3 symbols; C_i=Σp²∈[1/3,1], Y_i=−lnC_i∈[0,ln3]. Own full
trie: max children3,nodes>3=0; baseline minC=.5306293488; mixtures
g(1,0,0)t.5 minC=.35727445,g(3,5,6)t.5 minC=.33449244 (closest, still
>1/3),g(1,0,2)t.1 minC=.40804444,uniform minC=.36299394; no C<1/3. Pod S w1
summary all tested n9/n6 C≥1/3, global minC .455594 (n9 bestRphi),Ymax
.786152<ln3; no violation. Baseline max support per level [3,3,3,3,1,3,1,1,1].
**C_full distinct:** baseline C_full=.191527553<1/3,Y_full=−lnC_full=1.65272
>ln3,R_full=.003175785; support≤3 does NOT apply to C_full/R_full.

## 2. L=ln3 mean+variance envelope and candidates

G2(μ,v;L)=ln[(d²e^{v/d}+v e^{−d})/(d²+v)],d=L−μ; own baseline ΣG2=
**.0198784628659463**; R_J=−.0208225700997331 →
R_J+ΣG2=**−.000944107233787<0**, c_env2=**−.000104900803754<0**; actual
Σg=.0271133288668367 exceeds ΣG2 by .00723486600089. Per-level L_i=
ln(max support) same; no improvement. E w4 all13 tested only n9best
negative R_J+ΣG (n6K* min positive .020530>0); random n6 scan647
positive_shortfall_count0; any_G_gt_g none.
**G_stratified INVALID:** sum .036474842212>actual gaps .027113328867;
per-level exceeds (level2 .002918058027>.002319436706; level3
.022048671655>.017281463891); `safe_bounds.stratified:true` tests only
>−R_J, invalid as lower bound. **G_det_mass** gridLP sum .026232050823>
−R_J, below actual at levels; grid401 .026232461882; no dual/slack/exact
cert; support_class_LP/third_LP arrays empty; numeric candidate only.

## 3. Three-moment G3 — numerical baseline certification

G3=μ+ln min E[e^{−Y}] with moments through third on [0,ln3]; two-point
Gaussian extremizer; own formula matches Pod S w3. Own ΣG3=
**.0270850872719284**, R_J+ΣG3=**+.006262517172>0**, c3=**.000695835241**;
G3≤actual all levels. w5 conservative dual-adjusted ΣG3_adj=
**.0270850523742066**, R_J+adj=**+.006262482274>0**, c_env3=
**.000695831364**, ≤actual all levels. Raw w2/w5 G3 sum
.027085379/.027085146 slightly exceed actual gaps at levels1,3 due LP
tolerance; corrected downward by dual slacks ~1e−8–3.4e−8; raw cannot be
used unadjusted. Numerical LP/cubic dual only; baseline only; no exact
certificate.

## 4. Support-class conditional Gcond — closes n9 tighter, all tested

Partition by support s∈{1,2,3}; normalized conditional μ_s=E[Y|s],
v_s=Var(Y|s),L=ln s (w4 corrected; E w2 unnormalized class moments not
used). G_s=G(μ_s,v_s;ln s)≤conditional gap ⇒ E[e^{−Y}|s]≥exp(G_s−μ_s);
Gcond=μ+lnΣ mass_s exp(G_s−μ_s)≤g.
Own from E w4 cond_classes: n9 Gcond levels [-2.8e−16,.002319436706,
.017281463891,.000723915955,0,.006785899881,-2.2e−16,-2.2e−16,-2.2e−16];
**ΣGcond=.0271107164332205**, R_J+ΣGcond=**+.006288146333488>0**,
c_cond=**.000698682926**, Gcond≤actual all levels, gap shortfall only
**2.6124e−6**. E w4 all13: any_Gcond_gt_g all false,negative_RJ_plus_
sumGcond empty,min n9best positive; E w5 PASS independently reproduced
support-class ΣG=.027110716433≤actual gap and R_J+Σ=.006288146333>0;
valid support-aware closure. **Numerical finite-tested-crystal
certification only; no exact rational/interval proof; no all-n proof; no Θ
proof.**

## 5. Other audits / carried

Pod S w5 final pass:true; discrepancies: raw w2 G3 slight overestimate
corrected; w4 atomic base is 2-moment not3 and fails n9; w1 raw
moments_crystals entry erroneous corrected summary moments match to5e−13,
HminusL field wrong ignore. Pod S w3 formula sum .027085087272; w2 raw
.027085378887; w5 adj .027085052374. E w5 PASS (base L3 fails n9;
stratified invalid; det/third positive; support-class valid; no all-n).
No R2≤0/Rφ≤0 counterexample.

n9 global tested R2+.006290758767,Rφ+.429682791149; n15 best
R2+.028246190992524234,Rφ+.726389806580 positive; n15 E w2 R2neg0
min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263; n12 best
R2+.043910864451,Rφ+.573899143626 no R2/Rφ≤0; n6 K*/lead and exhaustive
no R2/Rφ≤0; RJ/Rfull negative real at n6/n9/n12/n15. Phase31 coset-
simplex: all343 vertices baseline; pairwise342 no R2/Rφ≤0; full343 not
completed; L=ln7 variance envelope failed; w1_Yidist erroneous. Phase26
superadditivity FALSE; arbitrary nonface n2 RJ/R2 negative; PodS lead/w1
violations unreproduced; crystals not in Pn; iteration no all-n gap.
Phase25 P2 higher-degree no cert (d5 LP no output;module2 SOS timeout no
status/Gram/dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown).
Corrected P2 vertex .159996678354<p2 .161684456312<p1² .384305579362<
uniform .959181065323; B1 min .170320517586/.171582642/.172510703(w1 own),
no B1≤0,p2 still sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ
.282407662,B2 .257748344>p2. Phase21 Handelman numeric only;K2 bounds R2
only;corrected mixture Cfull.199885639488,Rfull.403201620267/per n
.067200270>cH;prior .11489899/.01914983 retracted. V=1 fails p1; finite-DAG
harmonic equivalence only; roots≤1 at cH;no universal V/ρ proof; support
bound refuted at H×H n6;m4 QH² best225/no code≥226;225≤α(QH²)≤299(θ²
299.548039152,no improvement;rowfibre LP321.5625/MILP dual320 weaker);
no α≥260/290/300 or θ-tightness proof;α(QH²)=21;Phase13 exact α1123=15,
0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};nontight0113=14,0012=10.
α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower
.0908519569864053 valid;CE/Fourier refuted;no new Θ bound.

## 6. Receipts

`outputs/selftest_phase32.json`, `outputs/phase32_claim_audit.json`,
`outputs/support3moment_phase32_audit.json`,
`outputs/Ci_support_own_audit.json`, `outputs/G3_own_audit.json`,
`outputs/Gcond_own_audit.json`, `outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

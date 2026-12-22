# c7-v-w1 — Phase-31 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 31. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-163. **Write scope:** only
`runs/phase31/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase30_baseline.md`, `submission_phase30_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).
**No coset-simplex R2≤0/R_phi≤0 counterexample; full343-simplex not
completed; variance envelope insufficient to prove R2>0; no all-n proof.**

## 1. Coset-simplex audit

Own `scripts/audit_coset_envelope_phase31.py` →
`outputs/coset_envelope_phase31_audit.json`; own quotient evaluator
`outputs/quotient_own_audit.json`; `outputs/envelope_own_audit.json`.

**Parametrization/row law:** n9 shear K rows `(4,5,0,2,5,1,1,0,0),
(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`; H=K⊥, |H|=7^6=117649; q∈Δ343
on syndromes s=Kx∈F7^3; p_q(x)=q([x])/|H|, Fourier support K⊂A9 ⇒ p_q∈P9
for every q; W^⊗9p_q=θ^-9·1. D9 all19683 offsets;343 syndromes each
weight Z0=2.41597735261586 (counts39–65), sum343Z0=828.68023194724=(1+2u)^9.
**Correct row law:** for X syndrome s, row weights q(s+Kd)W_d/Z_s,
Z_s=Σ_d q(s+Kd)W_d; R2/Rφ/RJ/Ea average over s~q. Single-trie q(Kd)W/Z is
only s=0 row; would falsely make uniform q equal vertex. Own correct
evaluator matches E w1/E w4/E w5.

**Vertices/uniform:** all343 vertices same baseline; own vertices (0,0,0),
(1,0,0): **R2=+.0062907587671035,R_phi=+.5164315747890067,
R_J=−.0208225700997318**,Ea2.801243955545723,target1.649547815036809.
Uniform q own: **R2=+6.3323946970646,R_phi=+6.6593960197285,
R_J=+6.3323946970645**,Ea4.7344278762076; matches E w1/E w4/E w5.
**Own mixture checks:** g=(1,0,0)t=.5 R2+.954975816799679,Rφ
+1.36142310769421,RJ+.847056339010740,Ea3.488834851630784; g=(3,5,6)t=.5
R2+1.0012047522949752,Rφ+1.2783939687661694,RJ+.9019492937774376;
g=(0,0,1)t=.9 R2+.255556389117457,Rφ+.795815168194062,RJ+.193035980652;
g=(1,0,2)t=.1 R2+.282820110246947,Rφ+.770501813261330,RJ+.212974605676.

**E w2 pairwise scan:** all342 g,t grid0:.05:1+Brent18/eval19494;
any_R2_le_0 false,any_Rphi_le_0 false. Min R2 **+.006290758767103277 at
t=0**; min Rφ **+.5164315747890067 at t=0**; max R2
**1.0012047522949752 at g=(3,5,6),t=.5**; max Rφ
**1.3614231076942094 at g=(1,0,0),t=.5**. Own evaluator matches samples;
no mixture beats vertex/reaches0. E w5 PASS independent:60 sampled mixtures,
no negatives; vertices/uniform match. Pairwise coverage not full simplex.

**Full343-simplex:** E w4 later output `quotient_results.json`: **24 point
evaluations only** (vertex subset,uniform,8 dense Dirichlet,5 perturbations);
min R2 +.006290758767103943 and min Rφ +.5164315747804009 at vertex0;
negative lists empty; Dirichlet R2 3.94–6.09/Rφ4.39–6.44; perturbations
ε=.02–.5 R2 .152–3.378/Rφ .688–3.870. **No SLSQP/full optimization
completed; no exhaustive min/max, no proof/counterexample.** Global n9
Rφ best .429682791149 on another K/order; Phase30 same-K perm best
.464045191; fixed original-order Rφ .516431574789. No crossing.

## 2. Collision-variance envelope

Y=−lnC∈[0,L],L=ln7=1.9459101490553132; Jensen gap
g=E[Y]+lnE[e^{-Y}]=E[-lnC]+lnE[C]≥0; **R2=R_J+Σg**.
Sharp G(μ,v)=ln[(d²e^{v/d}+v e^{-d})/(d²+v)],d=L−μ,0≤v≤μd, from two-point
extremizer {a=μ−v/(L−μ),L}; valid per-level G≤g (own formula recompute).
Final correct baseline moments (w2/w3/w5/own):
EC=[.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1];
E[Y]=[.430449407,.201015804,.510114941,.200706920,0,.313551502,0,0,0];
Var(Y)=[0,.004798711,.029922283,.001457489,0,.012613254,0,0,0].
G=[0,.00144977068500013,.00980629821256995,.000440203380366,
0,.00392226517420286,0,0,0], **ΣG=.0156185374521389**;
actual gaps [0,.00231943670582527,.0172814638910319,
.000726528388536069,0,.00678589988144324,0,0,0], **Σg=.0271133288668363**.
R_J=−.0208225700997322,R2=+.00629075876710306.
**Insufficient positivity proof:** R_J+ΣG=**−.00520403264759333<0**;
c_env=(R_J+ΣG)/9=**−.00057822584973259<0**. w2 tests ΣG≥−R_J margin
−.00520403265 and ΣG≥Σg margin −.01149479141 both FAIL. Shortfall
.0114947914 is higher-moment/skewness loss. No positive R2/c certified;
baseline refutes sufficiency; higher moments needed. w5 corrected earlier
wrong L=.5888626 G values to L=ln7; final w5 pass:true agrees.

## 3. Errors / polynomial flattening

**Pod S w1_Yidist output erroneous, NOT counterexample:** EC_i
[.6502168,2.27578,5.6375,8.74207,23,19.4359,39,39,39] (>1 impossible for
collision C∈[1/7,1]), negative Y means, sums R_J=R2=−23.0323116,Rφ
−1.1152229; expected_EC max diff38. Correct EC/Elog/gaps/R2/Rφ above.
Pod S w5 flags erroneous/uncorrected; w1 `quotient_trie.json` later correct.
**Pod S w4 flattening:** output tested14042; negative_R2_count0,
R2_lower_than_baseline_count0; best gap .017078442202 at shear but R2
rises .125286164, R_J .108207722,target1.492554; flattening gaps does not
lower R2; no R2/Rφ≤0; best known n9 Rφ remains .429682791149. No proof.

## 4. Carried

n9 global tested minima R2+.006290758767102833,Rφ+.429682791149131;
n15 best R2+.028246190992524234(n6bestR2⊕n9shear),best Rφ
+.726389806580(n12bestRphi⊕line),both positive; n15 E w2 268 planes
R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263;
n12 best R2+.043910864451,Rφ+.573899143626 no R2/Rφ≤0; n6 K*/lead and
exhaustive no R2/Rφ≤0; RJ/Rfull negative real at n6/n9/n12/n15. Phase26
superadditivity FALSE; arbitrary nonface n2 RJ/R2 negative; PodS lead/w1
violations unreproduced; crystals not in Pn; iteration no all-n gap.
Phase25 P2 higher-degree no cert (d5 LP no output;module2 SOS timeout no
status/Gram/dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown).
Corrected P2 vertex .159996678354<p2 .161684456312<p1² .384305579362<
uniform .959181065323; B1 min .170320517586/.171582642/.172510703(w1 own),
no B1≤0,p2 still sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ.282407662,
B2.257748344>p2. Phase21 Handelman numeric only;K2 bounds R2 only;
corrected mixture Cfull.199885639488,Rfull.403201620267/per n.067200270>cH;
prior .11489899/.01914983 retracted. V=1 fails p1; finite-DAG harmonic
equivalence only; roots≤1 at cH;no universal V/ρ proof; support bound
refuted at H×H n6;m4 QH² best225/no code≥226;225≤α(QH²)≤299(θ²
299.548039152,no improvement;rowfibre LP321.5625/MILP dual320 weaker);
no α≥260/290/300 or θ-tightness proof;α(QH²)=21;Phase13 exact α1123=15,
0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};nontight0113=14,0012=10.
α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower
.0908519569864053 valid;CE/Fourier refuted;no new Θ bound.

## 5. Receipts

`outputs/selftest_phase31.json`, `outputs/phase31_claim_audit.json`,
`outputs/coset_envelope_phase31_audit.json`, `outputs/quotient_own_audit.json`,
`outputs/envelope_own_audit.json`, `outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

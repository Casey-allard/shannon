# c7-v-w1 — Phase-34 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 34. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-172. **Write scope:** only
`runs/phase34/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase33_baseline.md`, `submission_phase33_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).
**No n18 R2≤0/R_phi≤0 counterexample; no drop below n9 R2 .006290758767
or global n9 R_phi .429682791149; no all-n/Θ proof.**

## 1. n18 exact geometry and values

Own `scripts/audit_n18_hitting_phase34.py` →
`outputs/n18_hitting_phase34_audit.json`; `outputs/n18_own_audit.json`.
Every independently evaluated plane: K dim6 **size117649**, all **117648**
nonzero codewords hit{3,4}, K∩D18={0}, K⊥ **7^12=13,841,287,201**,
D=K⊥∩{−1,0,1}^18 size **1287–3035**, Z/7^12=θ^-18 matches,
**H−L=12ln7−18lnθ=+1.7642078122227147**. MITM split9+9:19683 signed halves
each, syndrome F7^6 match sL+sR=0; trie over18; target=Ea ln1/u;
R2=ΣE[−lnC_i]−target; Rφ=ΣEφ(C_i)−target; RJ=Σ−lnEC_i−target;
Rfull=−lnCfull−target. Own matches E w2/E w1/E w4 minima.
Theory: PG(5,7)19608 points/117648 vectors; K hitting iff36 affine
hyperplanes l_i=±3 cover K\{0} (each7^5=16807 vectors); earlier “18
hyperplanes” n15 count corrected to2n; K⊥7^12.

**E w2 48-plane scan:** any_R2_le_0 false,any_Rphi_le_0 false. **Min n18 R2
+.012581517534206998 at n9best⊕n9best** (D1521,Ea5.602487911091446,
target3.299095630073618,Cfull.03668280362492987,Rfull+.006351569737588214,
RJ−.04164514019949905,R2+.012581517534207,Rφ1.032863149578009=2×n9
.516431574789); **min Rφ +.984583735418306 at n6 K*³** (D1331,
Ea5.311174672817636,target3.127552157490829,Cfull.0379280061692116,
Rfull+.1445133332356403,RJ−.0611943598791003,R2+.0922413239248541,
Rφ+.984583735418306). RJ neg4 min−.061194359879100; Rfull neg37 min
**−.9153307374491972** at shear_n6lead3_3 (D3035,R2.779457161779368,
Rφ1.214490181399403). Own reproduces min R2,min Rφ,min Rfull,n6lead³ with
exact geometry. All shears above direct minima; no drop below n9 R2 or
global n9 Rφ.

**E w4 partial-complete:** direct sums8,40 permutations minR2
.012581517534206554,minRφ **.973515619140342**; shears≥50 evaluated/hits
minR2_observed .012581517534205666,minRφ_observed **.9619959532215581**;
negative_R2/Rφ lists0; below_n9_R2[]; shear run killed deadline partial;
D1287–2197; no negative/no drop below n9. E w5 PASS.

**Pod S:** w3 theory present; w1_n18_direct,w2_n18_shears,w4_n18_search
scripts exist/processes running at snapshot, **no output JSON/npy
delivered**; w5 early pass:false/incomplete only calibrated n9best⊕n9best.
No Pod S candidates/minima auditable; no contradiction to E results.

## 2. Carried

Phase33 late result per synthesis: complete rational interval certificate
for n9 baseline G3 saved by Pod S w2 and independently rerun/reproduced by
Pod V: R_J∈[−.020822570210624846,−.02082256958379069],ΣG3∈
[.027084888837970462,.027085285701556237], R_J+ΣG3∈
[.006262318627345616,.006262716117765551] ⇒ **R2≥.006262318627345616>0
rigorously at n9 best-R2 baseline**, c3≥.00069581318081618; local only,
actual R2 not fully certified (shortfall~3.16e−6), no all-n. Phase33 final
snapshot predated this output; synthesis supersedes interval-absent status.
barG distribution-free worst-case=G2 .019878462866,RJ+=−.000944107234<0;
actual barG .027110716433 relies crystal-specific support classes. G3 not
distribution-free positive (constant Y→0); G4/G5 numeric (G4
.027110549883,RJ+G4 .006287979784>0; G5 .027113359529 matches; dual grid
violations≤6.6e−8 numeric only). Phase32 C_i≥1/3 true for sequential C_i
(support≤3;own baseline minC .530629,closest mixture .334492>1/3); C_full
distinct .191527553<1/3,Y_full>ln3; L=ln3 G2 fails; Gcond own
.027110716433,RJ+=.006288146333>0; G_stratified invalid; G_det_mass
numeric. No R2≤0/Rφ≤0 counterexample. n9 global R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580 positive;
n15 E w2 R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,
Rfullneg263; n12 best R2+.043910864451,Rφ+.573899143626 no R2/Rφ≤0; n6
K*/lead and exhaustive no R2/Rφ≤0; RJ/Rfull negative real n6/n9/n12/n15.
Phase31 coset-simplex 343 vertices baseline;pairwise342 no R2/Rφ≤0;full343
not completed;L=ln7 envelope failed;w1Yidist erroneous. Phase26
superadditivity FALSE; arbitrary nonface n2 RJ/R2 negative; PodS lead/w1
violations unreproduced; crystals not in Pn; iteration no all-n gap.
Phase25 P2 higher-degree no cert(d5 LP no output;module2 SOS timeout no
status/Gram/dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown).
Corrected P2 vertex .159996678354<p2 .161684456312<p1² .384305579362<
uniform .959181065323; B1 min .170320517586/.171582642/.172510703(w1 own),
no B1≤0,p2 still sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ
.282407662,B2 .257748344>p2. Phase21 Handelman numeric only;K2 bounds R2
only;corrected mixture Cfull.199885639488,Rfull.403201620267/per n
.067200270>cH;prior .11489899/.01914983 retracted. V=1 fails p1; finite-DAG
harmonic equivalence only; roots≤1 at cH;no universal V/ρ proof; support
bound refuted at H×H n6;m4 QH² best225/no≥226/225≤α≤299;α(QH²)=21;
Phase13 closures;α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/
correct0;Phase11 lower .0908519569864053 valid;CE/Fourier refuted;no new
Θ bound.

## 3. Receipts

`outputs/selftest_phase34.json`, `outputs/phase34_claim_audit.json`,
`outputs/n18_hitting_phase34_audit.json`, `outputs/n18_own_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

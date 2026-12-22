# c7-v-w1 — Phase-33 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 33. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-169. **Write scope:** only
`runs/phase33/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase32_baseline.md`, `submission_phase32_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).
**Neither barG nor G3 is distribution-free/all-n positive; interval
certificates absent at snapshot; no R2≤0/Rφ≤0 counterexample; no all-n/Θ
proof.**

## 1. Distribution-free barG — worst case collapses to G2, fails

Own `scripts/audit_interval_envelope_phase33.py` →
`outputs/interval_envelope_phase33_audit.json`. Any Y∈[0,ln3] realizable by
support-3 q=(1−2t,t,t), t∈[0,1/3], C=1−4t+6t² spanning[1/3,1] (Y=0 limit/
support1). For fixed global per-level moments adversary can put all prefixes
in support class s=3; then barG_i=G2_i exactly. n9: **ΣbarG_worst=G2=
.019878462866**, R_J=−.0208225700997 ⇒ **R_J+Σ=−.000944107234<0** (short
.000944107234). Actual baseline barG=.027110716433/R_J+barG=
.006288146333 relies on crystal-specific mixed support classes s1/s2/s3;
conditioning gain is not distribution-free/universal. E w4 adversarial SLSQP
incomplete (overflow fixed, killed; no minimizer table); analytic worst
matches w3. Base G2 fails n9; no universal positive barG; no all-n proof.

## 2. G3 distribution-free status and applicability

E w2 7 crystals all R_J+ΣG3_adj>0: Hn3 .081251211; n6lead .190225595;n6K*
.030747078;n9bestR2 .006262477;n12K*K* .061494156;n15K*+n9 .037009545;
n15lead+n9 .196488072. Own Phase32 G3 raw .027085087272,RJ+=.006262517172;
w5 adj .027085052374,RJ+adj=.006262482274,c3=.000695831364,capture99.55%;
E w2 adj differs~5e−9 tolerance,n9 adj .027085047272; all positive.
**Not distribution-free positive:** constant Y (v=0) admissible with all
moments and g=G3=0; no universal positive constant from G3 alone; all-n
needs KKT/crystal moment bounds absent.
Applicability: twin-node formula valid only nodes a,b∈[0,ln3]. n15K*+n9
level10 variance1.4e−17 gives nodes nan/outside; E w2 fallback G3_use0,
G3_adj−1e−8 (tiny tolerance); no uniform claim without degeneracy handling.
E w5 PASS negative steps: barG collapses G2; G3 moment-conditional local;
w4 incomplete; no all-n proof; w3 vs w2 adj~5e−9; n15 node outside; no R2
counterexample.

## 3. G4/G5 numeric and interval-certificate absence

Pod S w4 numeric 4/5-moment envelopes: **ΣG4=.0271105498832693**,
R_J+ΣG4=**.0062879797835363>0**, residual gap−G4=2.77898e−6; **ΣG5=
.0271133595288056**, R_J+G5=.006290789429 matches actual R2
.006290758767 within rounded atom input (~3e−8); G5≈actual gap rounded
.02711335952638. Residual G4 level2 1.384e−6,level3 2.75e−10,level5
1.425e−6,others0. Dual dense grid violations max quartic6.6e−8/quintic
≤5e−8 worst level; **numeric grid only, not rational/interval**; rounded
atom inputs, no outward rounding; no rigorous positivity proof from G4/G5.
**Interval certificates NOT PRESENT at snapshot:** Pod S w1_exact_field,
w2_g3_interval,w3_barG_interval scripts exist/processes running, but no
output JSON/npy in outputs dirs; cannot verify rational interval bases/log/
exp rounding/endpoints/widths/G3/barG/G4/support bounds. Pod S w5 early
**pass:false,audit_complete:false** explicitly says interval certificate
outputs absent/unaudited; only exact u1 isolation verified.
Only exact item (Pod S w5): u1 bracket [554958132087/1e12,
554958132088/1e12],width1e−12; P(a)>0,P(b)<0; P'<0 on bracket; irreducible
x³−2x²−x+1 (rational-root candidates±1 both−1). Applies to u1 field only;
no propagation to R2/Rφ/moment gap. E w5 PASS is float/PTC, not interval.
No rigorous interval cert of R2>0 or Rφ at snapshot.

## 4. Carried

Phase32 C_i≥1/3 true for sequential C_i (support≤3;own baseline minC
.530629,closest mixture .334492>1/3; C_full distinct .191527553<1/3,Y_full
>ln3); L=ln3 G2 fails n9 ΣG2 .019878462866,RJ+Σ=−.000944107<0;
support-class Gcond own ΣGcond .027110716433,RJ+Σ=.006288146333>0,Gcond≤g;
G3 adj positive; G_stratified invalid; G_det_mass numeric candidate. No
R2≤0/Rφ≤0 counterexample. n9 global R2+.006290758767,Rφ+.429682791149;n15
best R2+.028246190992524234,Rφ+.726389806580 positive;n15 E w2 R2neg0
min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263;n12 best
R2+.043910864451,Rφ+.573899143626,no R2/Rφ≤0;n6 K*/lead,exhaustive no
R2/Rφ≤0;RJ/Rfull negative n6/n9/n12/n15. Phase31 coset-simplex 343
vertices baseline;pairwise342 no R2/Rφ≤0;full343 not completed;L=ln7
envelope failed;w1Yidist erroneous. Phase26 superadditivity FALSE;arbitrary
nonface n2 RJ/R2 negative;PodS lead/w1 violations unreproduced;crystals
not in Pn;iteration no all-n gap. Phase25 P2 higher-degree no cert(d5 LP no
output;module2 SOS timeout no status/Gram/dual;d3/d4/level1 numeric
infeasible only;d5/d6 ranks unknown).Corrected P2 vertex .159996678354<p2
.161684456312<p1² .384305579362<uniform .959181065323;B1 min
.170320517586/.171582642/.172510703(w1 own),no B1≤0,p2 still sampled min
B2/RJ .226114669/.234696531;Phase23 t65 Q .159996678<p2 .161684456,Rfull
.226431399<p2 .260914676 while RJ.282407662,B2.257748344>p2.Phase21
Handelman numeric only;K2 bounds R2 only;corrected mixture Cfull
.199885639488,Rfull.403201620267/per n.067200270>cH;prior .11489899/
.01914983 retracted.V=1 fails p1;finite-DAG harmonic equivalence only;
roots≤1 at cH;no universal V/ρ proof;support bound refuted at H×H n6;m4
QH² best225/no≥226/225≤α≤299;α(QH²)=21;Phase13 closures;α(C7⁴)=108 never
upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower .0908519569864053
valid;CE/Fourier refuted;no new Θ bound.

## 5. Receipts

`outputs/selftest_phase33.json`, `outputs/phase33_claim_audit.json`,
`outputs/interval_envelope_phase33_audit.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

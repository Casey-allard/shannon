# c7-v-w1 — Phase-29 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 29. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-157. **Write scope:** only
`runs/phase29/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase28_baseline.md`, `submission_phase28_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).
**No n12 counterexample to R2 or R_phi positivity; no all-n proof.**

## 1. n12 exact P12 geometry and independent values

Own `scripts/audit_n12_hitting_phase29.py` → `outputs/n12_hitting_phase29_audit.json`;
independent evaluator receipts `n12_own_E_audit.json`,
`n12_own_best_audit.json`, Decimal-80 `n12_bestR2_decimal80.json`.
Every independently evaluated plane: K dim4 size **2401**, all **2400**
nonzero codewords hit {3,4}, K∩D12={0}, K⊥ size **7^8=5,764,801**,
D=K⊥∩{−1,0,1}^12 size **99–171**, Z/5,764,801=θ^-12,
**H−L=8ln7−12lnθ=+1.1761385414818104**. D-trie weights u1^wt/Z;
target=Ea ln1/u; R2=ΣE[−lnC_i]−target; Rφ=ΣEφ(C_i)−target;
RJ=Σ−lnEC_i−target; Rfull=−lnCfull−target. Own matches E w2/E w4/
Pod S w1/w2/w4/w5 and Decimal-80.

**E w2 132-plane scan:** R2 negative **0/132**, min
**+.0614942159499021** (`direct_star_star` K*⊕K*,D121,Ea3.540783115211757,
target2.085034771660553,Cfull.1128859802721468,Rfull+.096342222157094,
RJ−.040796239919394,R2+.061494215949902,Rφ+.656389156945537);
Rφ negative **0/132**, min same .656389156946; R_J negative **1/132**,
min −.04079623991939; Rfull negative **125/132**, min **−.2745580797852063**
(`greedy_66`,D171,Ea4.277573002496,target2.518902784585,Cfull
.105996976931,RJ.482522570871,R2.657937525551,Rφ.982157959791). Own
reproduces min R2 and min Rfull with exact P12 geometry.

**E w4 initial random:** min R2 +.061494215950; min Rφ **+.633175904380**
at K*+line+line (D99,Ea3.29888748382828,target1.94259147984171,Cfull
.11610445567618,Rfull+.210673533256,RJ.142104302218,R2.193249530152).
**E w4 shear (693 shears/798 hits):** min R2 **+.0527025402003707**
(`K*+K*_shear312`,D121,Ea3.54078311521176,target2.08503477166055,
Cfull.112885980272147,Rfull+.096342222157094,RJ−.0319670353031,R2
+.05270254020037,Rφ.655616628668); min Rφ **+.617144435353290**
(`K6+line+line_shear123`,D99,Ea3.29888748382828,target1.94259147984171,
Cfull.11610445567618,Rfull+.210673533256,RJ.274501118043,R2
.333537474830,Rφ.617144435353); negative lists empty. Own matches both
shear minima and membership.

**Pod S w2 n9-extension shears:** 8725 sampled of 588245 possible; all
hitting; `no_nonpositive=True`; sampled minima R2 +.087541969856,
Rφ +.582173454092. **Pod S w4 n12 search:** 5559 evaluations; no
negative R2/Rφ; best searched R2 +.087541969856; best searched Rφ
**+.5738991436263481** at permutation candidate rows
`(6,4,0,3,0,0,1,4,4,2,0,6),(6,6,4,0,0,0,2,4,1,2,0,3),
(0,0,3,1,0,0,0,0,0,0,0,2),(2,2,4,2,1,2,1,2,4,0,3,6)`;
own verified K2401 hitting,K∩D12={0},D141,Ea3.81228143159630,target
2.24490997770667,Cfull.111068502501680,Rfull−.0473018493392723,
RJ.272202479483955,R2.348599872351043,Rφ.573899143626348.

**Pod S w1 product/order search gives best n12 R2
+.04391086445084013** (own Decimal80; float .0439108644508406) on
permuted `kstar_plus_kstar`, order [6,9,7,0,8,3,4,5,2,11,10,1]; K rows
`(0,0,0,0,0,1,1,0,3,0,0,2),(0,0,0,1,0,2,0,2,0,0,0,5),
(0,1,2,0,3,0,0,0,0,0,1,0),(1,2,5,0,3,0,0,0,0,2,0,0)`; own verified
K2401 hitting,K∩D12={0},D121,m=θ^-12; Ea3.54078311521175662,target
2.08503477166055286,Cfull.112885980272146854,Rfull.09634222215709331,
**RJ+.00535476391236485,R2+.04391086445084013**,Rφ.654844100390.
Still positive; does not beat n9 R2 min. Other order minima: lead⊕lead
RJmin.0442636/R2min.1194501; kstar+kstar RJmin **−.04079624**,R2min
.0439109,Rφmin.6395852; kstar+lead RJmin.00173366,R2min.0816805;
n9rphibest+L3 Rφmin.58217345; n9r2best+L3 R2min.087542; four_lines
.32500484. Direct sums positive R2/Rφ; Rfull negative lead⊕lead
(−.130694) and lead⊕K* (−.0171759), positive K*⊕K* (+.0963422).

**E w3 random twists:** 1500 hits,12 evaluated,no negatives; min R2
.383633561738,min Rφ.834098222187; sample Rfull−.339341561565.
**Conclusion:** all tested n12 R2/Rφ positive; no R2≤0/Rφ≤0
counterexample; best n12 R2+.043910864451/Rφ+.573899143626; worse than
n9 minima; R_J/Rfull negativity real at n12; R2≤Rφ≤H−L valid,H−L
positive 1.1761385414818. No all-n proof; no exhaustive n12 class; no
Θ(C7) bound. Pod S w5 early pass:false snapshot stale before w2/w4.

## 2. Carried

n9 best R2+.006290758767102979,Rφ+.429682791149131; E w2 n9 5064 planes
R2 min+.01686774718,Rφ min+.43268273728,RJ neg5 min−.00031568199,Rfull
neg3604 min−.07717714482; n9 direct sums positive own-verified. n6 K*
RJ−.02039811996,R2.030747107975,Rφ.328194578473; n6 lead Rfull
−.065347000818,RJ.105648766899,R2.190253473026,Rφ.328820050559; n6
exhaustive R2 min+.021955432225,Rφ min+.296847404341,no R2/Rφ≤0; n6 scan
647 Rfull neg96,RJ neg13. Phase26 universal superadditivity FALSE;
arbitrary nonface n2 RJ/R2 can be negative; Pod S lead/w1 violations
unreproduced; crystals not in P_n; iteration no all-n gap. Phase25 P2
higher-degree no cert (d5 LP no output;module2 SOS timeout no status/Gram/
dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown;Hessian
evidence only). Corrected P2 vertex .159996678354<p2 .161684456312<p1²
.384305579362<uniform .959181065323; B1 min .170320517586/.171582642/
.172510703(w1 own),no B1≤0,p2 still sampled min B2/RJ .226114669/.234696531;
Phase23 t65 Q .159996678<p2 .161684456,Rfull .226431399<p2 .260914676
while RJ.282407662,B2.257748344>p2. Phase21 Handelman numeric only;K2
bounds R2 only;corrected mixture Cfull.199885639488,Rfull.403201620267/
per n.067200270>cH; prior .11489899/.01914983 retracted. V=1 fails p1;
finite-DAG harmonic equivalence only; roots≤1 at cH;no universal V/ρ
proof. Support bound refuted at H×H n6. m4 QH² best225,no code≥226;
225≤α(QH²)≤299(θ²299.548039152,no improvement;rowfibre LP321.5625/MILP
dual320 weaker);no α≥260/290/300 or θ-tightness proof;α(QH²)=21;Phase13
exact α1123=15,0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};nontight
0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/
correct0;Phase11 lower .0908519569864053 valid separately;CE/Fourier
refuted;no new Θ bound.

## 3. Receipts

`outputs/selftest_phase29.json`, `outputs/phase29_claim_audit.json`,
`outputs/n12_hitting_phase29_audit.json`, `outputs/n12_own_E_audit.json`,
`outputs/n12_own_best_audit.json`, `outputs/n12_bestR2_decimal80.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

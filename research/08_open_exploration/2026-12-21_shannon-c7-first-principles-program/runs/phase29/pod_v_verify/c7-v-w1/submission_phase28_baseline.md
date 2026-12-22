# c7-v-w1 — Phase-28 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 28. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-154. **Write scope:** only
`runs/phase28/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase27_baseline.md`, `submission_phase27_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).
**No n9 counterexample to R2 or R_phi positivity; no all-n positivity proof.**

## 1. n9 exact P9 membership and values

Own `scripts/audit_n9_hitting_phase28.py` → `outputs/n9_hitting_phase28_audit.json`;
`n9_own_audit.json`; `n9_podS_Ew3_own_audit.json`; `n9_bestR2_decimal80.json`.
Every independently evaluated plane: K dim3 size343, all342 nonzero
codewords hit{3,4}, K∩D9={0}, K⊥ size7^6=117649, D=K⊥∩{−1,0,1}^9 size
27–43, Z/117649=θ^-9, H−L=6ln7−9lnθ=.882103906111357. Trie DP over D:
W_d=u1^wt, Z=ΣW_d; target=Ea ln1/u1; R_J=Σ−ln EC_i−target;
R2=ΣE[−ln C_i]−target; Rφ=ΣEφ(C_i)−target; Rfull=−ln C_full−target.
Own evaluator matches E w2/Pod S values.

**E w2 5064-plane scan:** R2 neg **0**, min **+.01686774717998651**;
Rφ neg **0**, min **+.4326827372830964**; R_J neg **5**, min
**−.0003156819926886**; Rfull neg **3604**, min **−.07717714482421556**.
Own reproduces all four minima with exact geometry. Min R2 greedy_3113:
D39,Ea2.801243955545723,target1.649547815036809,Cfull.1915275531742884,
Rfull.0031757848687941,RJ−.0003156819926886,R2+.0168677471799867,
Rφ.5191326993448142. Min Rφ greedy_430: D41,Ea2.776535152100556,
target1.6349977246548348,Cfull.1947046718712228,Rfull.001273647007328,
RJ.1378547385606,R2.187077158211487,Rφ.432682737283096.

**Pod S w4 shear/local search (3125+6000 mutations) improves minima, still
positive:** best **R2=+.006290758767102979** (own Decimal80; reported
.006290758767102833) at K rows
`(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`;
K343 hitting,D39,Ea2.801243955545723,target1.6495478150368093,
Cfull.19152755317428846,Rfull+.00317578486879363,
**RJ−.02082257009973336**,**R2+.006290758767102979**,
Rφ.516431574789006,H−L.882103906111357. Best **Rφ=+.429682791149131**
(not below n6 min .296847) at K rows
`(6,4,4,4,2,1,3,6,0),(6,6,1,4,2,2,0,3,4),(0,0,0,0,0,0,1,2,3)`;
D41,Ea2.9012878582537,target1.708459928276,Cfull.189889019427542,
Rfull−.047144442520558,RJ.202629573137672,R2.261451487651482,
Rφ.429682791149131. No R2≤0/Rφ≤0 among search; 1874 negative metrics
were RJ/Rfull-type.

**Other checks:** E w4 12 hitting trials no negatives. E w3 one
indecomposable K sample own-verified: D41,Ea3.006225642518,target
1.770253865360,Cfull.18585805050059,Rfull**−.087481799377928**,RJ
.189332128134,R2.313956611922156,Rφ.650907205547291 positive R2/Rφ.
Pod S w2 shears/direct sums positive R2/Rφ. **Direct sums own-verified:**
leadK6+L3 R2.271504684114821,Rφ.481310713512937,Rfull+.015904210270508,
RJ.186899977988068; K*+L3 R2.111998319063604,Rφ.480685241426419,Rfull
+.1294223221672,RJ.0608530911289606; three_lines R2.243753633265959,
Rφ.457471988860951,Rfull+.24375363326596,RJ.243753633265958. Own matches
Pod S w5 direct-sum values; Pod S w5 early pass:false snapshot stale
before w2/w4 outputs, not failed value check.

## 2. Carried

n6 lead crystal Rfull−.065347000818,RJ.105648766899,R2.190253473026,
Rφ.328820050559,H−L.588069270741; n6 K* RJ−.02039811996,R2.030747107975,
Rφ.328194578473; n6 exhaustive R2 min+.021955432225,Rφ min+.296847404341,
no R2/Rφ≤0; n6 scan647 Rfull neg96,RJ neg13,no R2/Rφ neg. Phase26
universal superadditivity FALSE; arbitrary nonface n2 RJ/R2 can be
negative; Pod S lead/w1 violations unreproduced; equality crystals not in
P_n; iteration no all-n gap. Phase25 P2 higher-degree no cert (d5 LP no
output; module2 SOS timeout no status/Gram/dual; d3/d4/level1 numeric
infeasible only; d5/d6 ranks unknown; Hessian evidence only). Corrected
P2 vertex .159996678354<p2 .161684456312<p1² .384305579362<uniform
.959181065323; B1 min .170320517586/.171582642/.172510703(w1 own),
no B1≤0,p2 still sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ.282407662,
B2.257748344>p2. Phase21 Handelman numeric only; K2 bounds R2 only;
corrected mixture Cfull.199885639488,Rfull.403201620267/per n.067200270>
cH; prior .11489899/.01914983 retracted. V=1 fails p1; finite-DAG harmonic
equivalence only; roots≤1 at cH;no universal V/ρ proof. Support bound
refuted at H×H n6. m4 QH² best225,no code≥226;225≤α(QH²)≤299(θ²
299.548039152,no improvement;rowfibre LP321.5625/MILP dual320 weaker);
no α≥260/290/300 or θ-tightness proof;α(QH²)=21;Phase13 exact α1123=15,
0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};nontight0113=14,0012=10.
α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower
.0908519569864053 valid separately;CE/Fourier refuted;no new Θ bound.

## 3. Receipts

`outputs/selftest_phase28.json`, `outputs/phase28_claim_audit.json`,
`outputs/n9_hitting_phase28_audit.json`, `outputs/n9_own_audit.json`,
`outputs/n9_podS_Ew3_own_audit.json`, `outputs/n9_bestR2_decimal80.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

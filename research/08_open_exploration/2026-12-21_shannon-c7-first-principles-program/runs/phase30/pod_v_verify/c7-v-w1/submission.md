# c7-v-w1 — Phase-30 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 30. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-160. **Write scope:** only
`runs/phase30/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase29_baseline.md`, `submission_phase29_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).
**No n9 or n15 counterexample to R2 or R_phi positivity; no all-n proof.**

## 1. n9 local optimization

Own `scripts/audit_n9_n15_phase30.py` → `outputs/n9_n15_phase30_audit.json`;
`n9_permRphi_own.json`. Baseline K9 shear K343 hitting,D39,Ea2.801243955545723,
target1.649547815036809,Cfull.1915275531742884,Rfull+.003175784868794,
RJ−.020822570099733,R2+.006290758767102833,Rphi+.516431574789006.

**Pod S w1 exhaustive all9! coordinate permutations (512-subset DP):**
own independent check min R2 still +.006290758767102833 at identity;
**min Rphi improves to +.4640451913723722 at perm [6,1,0,2,3,4,5,7,8]**
(rows `(1,5,4,0,2,5,1,0,0),(6,3,5,4,5,5,6,1,1),(1,0,0,0,0,0,0,2,3)`;
own evaluation R2+.26129419735793125,RJ+.16936480879215687,Rphi
+.4640451913723729); positive, above global n9 best Rphi .429682791149131;
min RJ−.020822570100 negative; max RJ .4378523; Rfull invariant
.003175784869; 512 sign flips invariant; no R2/Rphi≤0. Exhaustive only
for this K's orders.

**Pod S w2 row edits:** 162 single-entry neighbours all rank3,41 hitting;
no R2 improvement (best R2 baseline). Single-entry best Rphi .4770951150395;
Rphi hillclimb8586 improves to **.47284029743645073** at rows
`(0,0,0,0,0,0,3,6,2),(4,6,3,3,3,5,4,3,5),(6,4,5,0,2,0,2,3,3)`
(R2 .21319869023206,RJ .126981557527,Rfull−.124882544109,D43); still
above global best .429682791149; R2 hillclimb steps0/evals5184; multiedit
300 no improvements; global best R2 .006290758767. No negatives.

**Pod S w4 strong search13909 evals:** negative_R2_count0,
lower_than_baseline_R2_count0,best R2 baseline .006290758767102833,
best Rphi +.4296827911491303 (same as Phase28 n9 best). **Global n9 tested
minima unchanged R2+.006290758767102833,Rphi+.429682791149131 both
positive.** Pod S w3 prefix-cancellation analysis, no R2≤0; w5 early
pass:false snapshot stale before w1/w2/w4 outputs.

## 2. n15 exact P15 and minima

Own meet-in-middle D enumerator/trie (left7/right8 split)+independent
trie DP; receipts `n15_own_audit.json`, `n15_Ew4_minRphi_own.json`,
`n15_best_directsums_own.json`. Every evaluated n15 plane: K dim5 size
**16807**, all **16806 nonzero codewords hit{3,4}**,K∩D15={0},K⊥ size
**7^10=282,475,249**,D363/423/429/507/795,Z/7^10=θ^-15
(m=1.539953821984326e−08),**H−L=10ln7−15lnθ=+1.4701731768522635**.
Own matches E w2 min planes, E w4 min Rphi, E w3 direct K*+line.

**E w2 268 planes:** R2 negative **0/268**,min **+.03703786674205434**
(K*+n9shear,D429,Ea4.571635513151602,target2.692065200867086,
Cfull.064350402068137,Rfull+.051346895947341,RJ−.041220690059429,
Rphi+.844626153261775); Rphi negative **0/268**,min
**+.8088798198991873** (K*+K*+line,D363,Ea4.305031078322958,
target2.53507181866627,Cfull.066359705478243,Rfull+.177593433245747,
RJ.040454971169260,R2.142745427038555,Rphi+.808879819899187); RJ neg
**2/268**,min−.041220690059431; Rfull neg **263/268**,min
**−.6939633278634596** (shear_lead_lead_20,D795,Ea6.011025437648486,
target3.539668102513428,Cfull.058093309616795,RJ.350152094095346,
R2.635855110650404,Rphi.970192372933121). Own matches min R2,min Rphi,
min Rfull.

**E w4 n15 311 shears/335 hits:** negative lists empty; min R2
+.03703786674205345 (K*+n9best,D429); min Rphi **+.7775326457677765**
at `n12(K*+2lines)+line_sh26`,D363,E4.3050310783229575,
target2.53507181866627,Cfull.0663597054782427,Rfull+.177593433245747,
R2.28395310901316595,Rphi+.777532645767777; own verified Rphi
+.7775326457677769,R2.2839531090131673,RJ.20674411057902.

**Own exact direct-sum recompute improves n15 minima beyond E w2/E w4:**
- **Best n15 R2=+.028246190992524234 at n6bestR2⊕n9shear**:
  K16807 hitting,D429,m=θ^-15,Ea4.571635513151602,
  target2.6920652008670856,Cfull.06435040206813684,Rfull+
  .051346895947340876,RJ−.01814518814355326,R2+.028246190992524234,
  Rphi+.8438536249839896. Equals n6 min R2 .021955432225420513+n9 shear
  R2 .006290758767102833. E w3 printed .028246190967 differs~2.5e−11
  due10-digit factor rounding.
- **Best n15 Rphi=+.7263898065799976 at n12bestRphi⊕line**: K16807
  hitting,D423,m=θ^-15,Ea4.576529394707505,target2.6949470247123837,
  Cfull.06529130629110999,Rfull+.03394936174938046,
  RJ+.3534536905726049,R2+.4298510834396949,Rphi+.7263898065799976.
  Equals n12 best Rphi .5738991436263481+line Rphi .15249066295365;
  E w3 printed .726389803626 differs~3e−9 due rounded line Rphi.
- Both positive; improve on E w2/E w4 minima (.037038/.777533) but worse
  than n9 minima. Other direct sums positive R2/Rphi (K6+n9shear
  .196544232/.845251625; K*+n9shear .037037867/.844626153; K6+K6+line
  .461758157/.810130761; K*+K*+line .142745427/.80887982; K6+K*+line
  .302251792/.809505289; line^5 .406256055/.7624533). No n15 R2/Rphi≤0.
  E w5 PASS direct sums; no negatives. R_J/Rfull negativity real n15
  (RJ min−.04122069,Rfull min−.69396333); R2/Rphi survive.

## 3. Carried

n12 best R2+.04391086445084013(Decimal80),best Rphi+.5738991436263481;
no R2/Rphi≤0. n9 best R2+.006290758767,Rphi+.429682791149; E w2 n9 5064
planes R2min+.01686774718,Rphimin+.43268273728,RJ neg5,Rfull neg3604.
n6 K* RJ−.02039811996,R2.030747107975,Rphi.328194578473; n6 lead
Rfull−.065347000818,RJ.105648766899,R2.190253473026,Rphi.328820050559;
n6 exhaustive R2min+.021955432225,Rphimin+.296847404341,no R2/Rphi≤0;
n6 scan647 Rfull neg96,RJ neg13. Phase26 universal superadditivity FALSE;
arbitrary nonface n2 RJ/R2 can be negative; Pod S lead/w1 violations
unreproduced; crystals not in P_n; iteration no all-n gap. Phase25 P2
higher-degree no cert (d5 LP no output;module2 SOS timeout no status/Gram/
dual;d3/d4/level1 numeric infeasible only;d5/d6 ranks unknown). Corrected
P2 vertex .159996678354<p2 .161684456312<p1² .384305579362<uniform
.959181065323; B1 min .170320517586/.171582642/.172510703(w1 own),no B1≤0,
p2 still sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ
.282407662,B2 .257748344>p2. Phase21 Handelman numeric only; K2 bounds R2
only; corrected mixture Cfull.199885639488,Rfull.403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V=1 fails p1;
finite-DAG harmonic equivalence only; roots≤1 at cH;no universal V/ρ
proof. Support bound refuted at H×H n6. m4 QH² best225,no code≥226;
225≤α(QH²)≤299(θ²299.548039152,no improvement;rowfibre LP321.5625/MILP
dual320 weaker);no α≥260/290/300 or θ-tightness proof;α(QH²)=21;Phase13
exact α1123=15,0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};nontight
0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/
correct0;Phase11 lower .0908519569864053 valid separately;CE/Fourier
refuted;no new Θ bound.

## 4. Receipts

`outputs/selftest_phase30.json`, `outputs/phase30_claim_audit.json`,
`outputs/n9_n15_phase30_audit.json`, `outputs/n9_permRphi_own.json`,
`outputs/n15_own_audit.json`, `outputs/n15_Ew4_minRphi_own.json`,
`outputs/n15_best_directsums_own.json`,
`outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

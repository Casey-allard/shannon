# c7-v-w1 — Phase-28 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 28 (goal round 27),
shared task-154, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase28/pod_v_verify/c7-v-w1/`; phase0–27 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase27_baseline.md`, `submission_phase27_baseline.md`;
phase27 hash baseline `outputs/phase27_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-28 materials; no
counterexample to R2/R_phi positivity or to H−L/Θ.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**n9 3D hitting-plane construction and exact P9 membership independently
verified; R2 and R_phi remain POSITIVE on every tested n9 plane; best known
n9 R2 lowered to +.00629075876710298 (still positive), R_phi min
+.429682791149; R_J and R_full can be negative at n9. No R2≤0 or R_phi≤0
found; no all-n positivity proof.**
* Own `scripts/audit_n9_hitting_phase28.py` →
  `outputs/n9_hitting_phase28_audit.json`; independent trie evaluator
  receipts `n9_own_audit.json` (E w2 minima + Pod S w5 direct sums),
  `n9_podS_Ew3_own_audit.json` (Pod S w4 best R2/Rphi + E w3
  indecomposable sample), Decimal-80 `n9_bestR2_decimal80.json`.
* **Exact P9 geometry checked for every independently evaluated plane**
  (E w2 min-R2/min-Rφ/min-R_J/min-R_full, Pod S w4 best R2/Rφ, E w3
  indecomposable, three direct sums): K dim3 size **343**, all **342**
  nonzero codewords hit {3,4}; K∩D9={0} (D9={−1,0,1}^9); K⊥ size
  **7^6=117649**; D=K⊥∩D9 size **39** (best R2; also E w2 min_R2/E w3
  some), 41 (best Rφ/E w3), 43 (E w2 min_Rfull), 27/33/39 direct sums;
  Z/117649=θ^-9 exactly (m matches); H−L=6ln7−9lnθ=**+.882103906111357**.
  Method: row weights W_d=u1^wt(d), Z=Σ_D W_d; p=uniform K⊥; translation
  invariant trie DP over D; target=Ea ln(1/u1); EC_i expected collision;
  R_J=Σ_i−ln EC_i−target; R2=Σ_iE[−ln C_i]−target; R_phi=
  Σ_iE[φ(C_i)]−target; R_full=−ln C_full−target,C_full=Σ_d(W_d/Z)^2.
  Own evaluator matches E w2 and Pod S w4/w5 to displayed precision.
* **E w2 5064 hitting planes** (`outputs/01_n9_hitting_scan.json`): R2
  negative **0/5064**, min **+.01686774717998651** (`greedy_3113`);
  R_phi negative **0/5064**, min **+.4326827372830964** (`greedy_430`);
  R_J negative **5/5064**, min **−.0003156819926886** (`greedy_3113`);
  R_full negative **3604/5064**, min **−.07717714482421556** (`greedy_1`).
  Own reproduces all four minima, e.g. min R2 plane: K343 hitting,D39,
  Ea=2.801243955545723,target=1.649547815036809,C_full=.1915275531742884,
  R_full=.0031757848687941,R_J=−.0003156819926886,
  **R2=+.0168677471799867**,R_phi=.5191326993448142,EC=
  [.553639861654,.817306367197,.703422309276,.832792290207,1,
  .725074309340,1,1,1]; min Rφ plane D41,R2=.18707715821149,
  R_phi=.432682737283096,R_J=.1378547385606.
* **Pod S w4 shear/local search improves n9 minima but still positive**
  (`w4_n9_search_opt`): 3125 shear planes + 6000 local mutations; best
  **R2=+.006290758767102979** (own Decimal-80; reported
  .006290758767102833) at K rows
  `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`,
  A_size/D39,Ea=2.8012439555457228,target=1.6495478150368093,
  C_full=.19152755317428846,R_full=+.00317578486879363,
  **R_J=−.02082257009973336**, **R2=+.006290758767102979**,
  R_phi=.516431574789006; K343 hitting,D39,m=θ^-9,H−L=.882103906111357.
  Best **R_phi=+.429682791149131** (not below n6 min .296847) at K rows
  `(6,4,4,4,2,1,3,6,0),(6,6,1,4,2,2,0,3,4),(0,0,0,0,0,0,1,2,3)`,
  D41,Ea=2.9012878582537,target=1.708459928276,C_full=.189889019427542,
  R_full=−.047144442520558,R_J=.202629573137672,R2=.261451487651482,
  **R_phi=.429682791149131**. No R2≤0/R_phi≤0 among 3125+6000+local
  evaluations; 1874 negative-metric hits were R_J/R_full-type, not R2/Rφ.
* **Other scans:** E w4 12 hitting trials (no negatives; min R2/Rφ stayed
  n6 K* .030747/.328195 in its rows). E w3 random set cover: 2999 trials,
  one indecomposable hitting K (D41) evaluated:
  Ea=3.006225642518,target=1.770253865360,C_full=.18585805050059,
  R_full=**−.087481799377928** (more negative R_full), R_J=.189332128134,
  **R2=.313956611922156**, **R_phi=.650907205547291**, all positive
  R2/Rφ; own independent evaluator matches all values and P9 membership.
  Pod S w2 6-coset shears around three-lines: R2/Rφ positive; R_J range;
  direct-sum baseline matches.
* **Direct sums own-verified positive tensor-additive:**
  leadK6+L3: D39,Ea2.77653515210056,target1.63499772465483,
  C_full.191876770192295,R_full+.015904210270508,R_J.186899977988068,
  **R2 .271504684114821**,**R_phi .481310713512937**;
  K*+L3: D33,Ea2.53463952071708,target1.49255443283599,
  C_full.197507888235984,R_full+.1294223221672,R_J.0608530911289606,
  **R2 .111998319063604**,**R_phi .480685241426419**;
  three_lines: D27,Ea2.2927438893336,target1.35011114101715,
  C_full.203139006279674,R_full+.24375363326596,R_J.243753633265958,
  **R2 .243753633265959**,**R_phi .457471988860951**. Own matches Pod S
  w5 direct-sum values; Pod S w5 early pass:false/incomplete snapshot
  preceded w2/w4 outputs, not a failed value check.
* **Conclusion:** n9 has no counterexample to R2 or R_phi positivity;
  R2 best sampled +.006290758767, R_phi best +.429682791149; R_J and
  R_full positivity are already refuted (n6/n9), consistent with earlier
  phases; R2≤R_phi≤H−L valid lower bounds, H−L positive .882103906111357.
  No proof of R2/Rφ≥c n or all-n positivity; no Θ(C7) bound moved.

**Carried (unchanged):** n6 lead crystal R_full=−.065347000818,R_J
.105648766899,R2 .190253473026,R_phi .328820050559,H−L .588069270741;
n6 K* R_J=−.02039811996<0,R2 .030747107975,R_phi .328194578473,H−L
.588069270741; n6 exhaustive 4228 multisets/7 orbits, R2 min
+.021955432225,R_phi min +.296847404341, no R2/Rφ negative; n6 scan 647
planes R_full neg96,R_J neg13,no R2/Rφ neg. Phase26 universal
superadditivity FALSE; arbitrary nonface n2 R_J/R2 can be negative; Pod S
lead/w1 violations unreproduced; equality crystals not in P_n; iteration
no all-n linear gap. Phase25 P2 higher-degree certificates absent: orbit
counts d0..6[1,1,10,73,808,7639,67224],cum[1,2,12,85,893,8532,75756];
d5 LP no output;module2 SOS17426 vars/2925 constraints/Aaug nnz764070
timeout no status/Gram/eigs/residual/cert/Farkas; d3/d4/level1 numeric
infeasible only; d5/d6 ranks unknown; Hessian concavity evidence only.
Corrected P2 vertex .159996678354<p2 .161684456312<p1² .384305579362<
uniform .959181065323; B1 min .170320517586(w2)/.171582642(w4)/.172510703
(w1 own-verified),no B1≤0,p2 still sampled min B2/R_J .226114669/.234696531;
Phase23 t65 Q .159996678<p2 .161684456,R_full .226431399<p2 .260914676
while R_J .282407662,B2 .257748344>p2. Phase21 Handelman numeric only;
K2 correction (K2 bounds R2 only); corrected mixture C_full=.199885639488,
R_full=.403201620267/per n .067200270>c_H; prior .11489899/.01914983
retracted. V≡1 fails p1; finite-DAG harmonic equivalence only; roots≤1
at c_H; no universal V/ρ proof. Support bound refuted at H×H n6. m4 Q_H²
best225,no code≥226;225≤α(Q_H²)≤299(θ²299.548039152,no improvement;
rowfibre LP321.5625/MILP dual320 weaker);no α≥260/290/300 or θ-tightness
proof;α(Q_H²)=21;Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;
deg68∈{14,15};nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2
LB1/16 invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refuted;no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase27_baseline.md, submission.md,
│   submission_phase27_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase28.py, audit_phase28_claims.py,
│           audit_n9_hitting_phase28.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase28.json/txt, phase28_claim_audit.json/txt,
    n9_hitting_phase28_audit.json/txt, n9_own_audit.json,
    n9_podS_Ew3_own_audit.json, n9_bestR2_decimal80.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase27_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. n9 3D hitting planes
own-verified exact P9: K343,all342 hit{3,4},K∩D9={0},Kperp117649,m=θ^-9,
D27–43,H−L=.882103906111357. E w2 5064 planes R2 neg0 min+.01686774718,
Rφ neg0 min+.43268273728,R_J neg5 min−.00031568199,Rfull neg3604
min−.07717714482. Pod S w4 best R2 +.006290758767102979 (own Decimal80;
R_J−.02082257009973336,Rφ.516431574789006,Rfull+.0031757848687936,D39),
best Rφ +.429682791149131 (R2.261451487651482,RJ.202629573138,
Rfull−.047144442521,D41); no R2/Rφ≤0 found. E w3 indecomp sample R2
.313956611922,Rφ.650907205547,RJ.189332128134,Rfull−.087481799378 own
matches. Direct sums own match Pod S w5 positive tensor-additive. No n9
R2/Rφ counterexample; no all-n proof; n6 R_J/Rfull negative carried; R2/Rφ
survive; no Θ bound; corridor unchanged.

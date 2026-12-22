# c7-v-w1 — Phase-30 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 30 (goal round 29),
shared task-160, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase30/pod_v_verify/c7-v-w1/`; phase0–29 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase29_baseline.md`, `submission_phase29_baseline.md`;
phase29 hash baseline `outputs/phase29_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-30 materials; no
counterexample to R2/R_phi positivity or to H−L/Θ.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**n9 local optimization does not cross zero; n15 5D hitting planes also stay
R2/R_phi positive. No R2≤0 or R_phi≤0 counterexample; no all-n proof. Best
n15 values are lower than E w2/E w4 headline minima via direct sums —
still positive and worse than n9.**
* Own `scripts/audit_n9_n15_phase30.py` → `outputs/n9_n15_phase30_audit.json`;
  receipts `n9_permRphi_own.json`, `n15_own_audit.json`,
  `n15_Ew4_minRphi_own.json`, `n15_best_directsums_own.json`.

**n9 local optimization (positive minima unchanged):**
* Baseline K9 shear rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),
  (0,0,0,0,0,0,1,2,3)`: K343 hitting,D39,Ea2.801243955545723,
  target1.649547815036809,Cfull.1915275531742884,Rfull+.003175784868794,
  **RJ−.020822570099733,R2+.006290758767102833,Rphi+.516431574789006**.
* **Pod S w1 exhaustive all 9! coordinate orders via 512-subset DP** (own
  verified): **min R2 remains +.006290758767102833 at identity** (cannot be
  lowered by order for this plane); **min Rphi improves to
  +.4640451913723722 at perm [6,1,0,2,3,4,5,7,8]** — own independent
  evaluation rows `(1,5,4,0,2,5,1,0,0),(6,3,5,4,5,5,6,1,1),
  (1,0,0,0,0,0,0,2,3)` gives R2+.26129419735793125,RJ+.16936480879215687,
  Rphi+.4640451913723729; still positive and above global n9 Rphi best
  .429682791149131. min RJ−.020822570100 negative; max RJ .4378523;
  Rfull invariant .003175784869; all 512 sign flips invariant; no
  R2/Rphi≤0. Exhaustive for this K's orders only, not all planes.
* **Pod S w2 row edits:** 162 single-entry neighbours all rank3, 41 hitting;
  no R2 improvement (single-entry best R2 baseline .006290758767).
  Single-entry best Rphi .4770951150395 at edit[1,6,2]; Rphi hillclimb
  8586 evals improves to **.47284029743645073** at rows
  `(0,0,0,0,0,0,3,6,2),(4,6,3,3,3,5,4,3,5),(6,4,5,0,2,0,2,3,3)` (R2
  .21319869023206,RJ .126981557527,Rfull−.124882544109,D43), still
  positive and above global best .429682791149; R2 hillclimb steps0/evals
  5184; multiedit 300 trials no improvements; global best R2
  .006290758767. No R2/Rphi≤0.
* **Pod S w4 strong search 13909 evals:** negative_R2_count **0**,
  lower_than_baseline_R2_count **0**, best R2 baseline
  .006290758767102833, best Rphi **+.4296827911491303** (same as Phase28
  n9 global best, own Phase28 verified); no R2/Rphi≤0.
  **Global n9 tested minima unchanged: R2 +.006290758767102833, Rphi
  +.429682791149131 both positive.**
* Pod S w3: baseline near-min is prefix cancellation; single-entry phi
  neighbours, random phi/order scans all above baseline R2; no R2≤0.
  Pod S w5 early pass:false/incomplete snapshot stale before w1/w2/w4
  outputs, not failed values. No proof; no counterexample.

**n15 5D hitting planes — exact P15 independently verified; all R2/Rphi
positive:**
* Own meet-in-the-middle D enumerator (left7/right8 cube split, 5
  syndrome constraints) + trie DP; K dim5 **size 7^5=16807**, all
  **16806 nonzero codewords hit {3,4}**, K∩D15={0}, K⊥ size
  **7^10=282,475,249**, D size **363/423/429/507/795**, Z/7^10=θ^-15
  (m=1.539953821984326e−08 matches), **H−L=10ln7−15lnθ=+1.4701731768522635**.
  Own values match E w2 min planes, E w4 min-Rphi, E w3 direct sum
  K*+line etc.
* **E w2 268-plane scan:** R2 negative **0/268**, min
  **+.03703786674205434** (`direct_kstar_n9n6`=K*⊕n9shear,D429,
  Ea4.571635513151602,target2.692065200867086,Cfull.064350402068137,
  Rfull+.051346895947341,RJ−.041220690059429,Rphi+.844626153261775);
  Rphi negative **0/268**, min **+.8088798198991873** (direct
  K*⊕K*⊕line,D363,Ea4.305031078322958,target2.53507181866627,
  Cfull.066359705478243,Rfull+.177593433245747,RJ.040454971169260,
  R2.142745427038555,Rphi.808879819899187); R_J negative **2/268**,
  min −.041220690059431; Rfull negative **263/268**, min
  **−.6939633278634596** (`shear_lead_lead_20`,D795,Ea6.011025437648486,
  target3.539668102513428,Cfull.058093309616795,RJ.350152094095346,
  R2.635855110650404,Rphi.970192372933121). Own matches min R2,min Rphi,
  min Rfull exactly.
* **E w4 n15 311 shears/335 hits:** negative lists empty; min R2
  +.03703786674205345 (K*+n9best,D429); min Rphi
  **+.7775326457677765** at `n12(K*+2lines)+line_sh26`,D363,
  E4.3050310783229575,target2.53507181866627,Cfull.0663597054782427,
  Rfull+.177593433245747,R2.28395310901316595,Rphi+.777532645767777;
  own verified hitting,D363,Rphi .7775326457677769,R2 .2839531090131673,
  RJ .20674411057902.
* **Own exact direct-sum recompute improves n15 minima beyond E w2/E w4
  reported scans:**
  - **n15 R2 best sampled = +.028246190992524234** at
    **n6bestR2 ⊕ n9shear**: K16807 hitting,D429,m=θ^-15,
    Ea4.571635513151602,target2.6920652008670856,Cfull.06435040206813684,
    Rfull+.051346895947340876,RJ−.01814518814355326,
    **R2+.028246190992524234**,Rphi+.8438536249839896. This is
    n6 min R2 .021955432225420513 + n9 shear R2 .006290758767102833.
    E w3 printed rounded direct-sum .028246190967 (diff ~2.5e−11 from
    using 10-digit factors); own exact above.
  - **n15 Rphi best sampled = +.7263898065799976** at
    **n12bestRphi ⊕ line**: K16807 hitting,D423,m=θ^-15,
    Ea4.576529394707505,target2.6949470247123837,Cfull.06529130629110999,
    Rfull+.03394936174938046,RJ+.3534536905726049,
    R2+.4298510834396949,**Rphi+.7263898065799976**. E w3 printed
    rounded .726389803626 (diff~3e−9 from rounded line Rphi .15249066 vs
    exact .15249066295365); own exact above. This is n12 best Rphi
    .5738991436263481 + n3 line Rphi .15249066295365.
  - Both remain positive and improve on E w2/E w4 reported minima
    (.037038/.777533), but are worse than n9 minima; no n15 counterexample.
  - Other direct sums positive R2/Rphi: K6+n9shear .196544232/.845251625;
    K*+n9shear .037037867/.844626153; K6+K6+line .461758157/.810130761;
    K*+K*+line .142745427/.80887982; K6+K*+line .302251792/.809505289;
    line^5 .406256055/.7624533. E w3 lists all; no negatives.
* E w5 status PASS for direct sums; its negative steps: no n15 direct-sum
  counterexample to R2/Rphi, no all-n proof. R_J/Rfull negativity at n15 is
  real (RJ min −.04122069, Rfull min −.69396333); R2/Rphi survive.
  No exhaustive n15 search; no proof.

**Carried (unchanged):** n12 best R2 +.04391086445084013 (order-minimized
K*⊕K*; Decimal80), best Rphi +.5738991436263481 (permutation candidate);
no R2/Rphi≤0; R_J/Rfull negative real. n9 previous best R2
+.006290758767102979/Rphi+.429682791149131; E w2 n9 5064 planes R2 min
+.01686774718,Rphi min+.43268273728,RJ neg5,Rfull neg3604; direct sums
positive. n6 K* RJ−.02039811996,R2.030747107975,Rphi.328194578473; n6
lead Rfull−.065347000818,RJ.105648766899,R2.190253473026,Rphi.328820050559;
n6 exhaustive R2min+.021955432225,Rphimin+.296847404341,no R2/Rphi≤0; n6
scan647 Rfull neg96,RJ neg13. Phase26 universal superadditivity FALSE;
arbitrary nonface n2 RJ/R2 can be negative; Pod S lead/w1 violations
unreproduced; crystals not in P_n; iteration no all-n linear gap. Phase25
P2 higher-degree certificates absent: orbit counts d0..6[1,1,10,73,808,
7639,67224],cum[1,2,12,85,893,8532,75756]; d5 LP no output; module2 SOS
17426 vars/2925 constraints/Aaug nnz764070 timeout no status/Gram/eigs/
residual/cert/Farkas; d3/d4/level1 numeric infeasible only; d5/d6 ranks
unknown; Hessian concavity evidence only. Corrected P2 vertex
.159996678354<p2 .161684456312<p1² .384305579362<uniform .959181065323;
B1 min .170320517586(w2)/.171582642(w4)/.172510703(w1 own),no B1≤0,p2
still sampled min B2/R_J .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ
.282407662,B2 .257748344>p2. Phase21 Handelman numeric only; K2 bounds R2
only; corrected mixture Cfull .199885639488,Rfull .403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V≡1 fails p1; finite-DAG
harmonic equivalence only; roots≤1 at cH;no universal V/ρ proof. Support
bound refuted at H×H n6. m4 QH² best225,no code≥226;225≤α(QH²)≤299(θ²
299.548039152,no improvement;rowfibre LP321.5625/MILP dual320 weaker);no
α≥260/290/300 or θ-tightness proof;α(QH²)=21;Phase13 exact α1123=15,
0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};nontight0113=14,0012=10.
α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower
.0908519569864053 valid separately;CE/Fourier refuted;no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase29_baseline.md, submission.md,
│   submission_phase29_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase30.py, audit_phase30_claims.py,
│           audit_n9_n15_phase30.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase30.json/txt, phase30_claim_audit.json/txt,
    n9_n15_phase30_audit.json/txt, n9_permRphi_own.json, n15_own_audit.json,
    n15_Ew4_minRphi_own.json, n15_best_directsums_own.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase29_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. n9 local optimization:
exhaustive all9! perms of baseline K9 min R2 stays +.006290758767 (identity),
min Rphi improves to +.4640451913723722 (perm [6,1,0,2,3,4,5,7,8], own
verified), both positive; global n9 best Rphi .429682791149131 unchanged;
row edits/hillclimb/strong13909 no lower R2 and no R2/Rphi≤0. n15 exact
P15 own verified K16807 all16806 hit,K∩D15={0},Kperp282475249,m=θ^-15,
D363–795,H−L1.4701731768522635. E w2 268 planes R2 neg0 min+.037037866742,
Rphi neg0 min+.808879819899,RJ neg2 min−.041220690059,Rfull neg263
min−.693963327863. E w4 n15 min R2 .037037866742,min Rphi+.777532645768
(own verified), no negatives. **Own direct-sum exact recompute best sampled
n15 R2=+.028246190992524 (n6bestR2⊕n9shear; RJ−.018145188144,Rfull
+.051346895947,D429), best Rphi=+.726389806580 (n12bestRphi⊕line; R2
.429851083440,RJ+.353453690573,Rfull+.033949361749,D423); both positive,
better than E w2/E w4 headlines, still > n9 minima.** No n15 R2/Rphi
counterexample; no proof; R_J/Rfull negativity real n15; R2/Rphi survive;
no Θ bound; corridor unchanged.

# c7-v-w1 — Phase-29 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 29 (goal round 28),
shared task-157, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase29/pod_v_verify/c7-v-w1/`; phase0–28 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase28_baseline.md`, `submission_phase28_baseline.md`;
phase28 hash baseline `outputs/phase28_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-29 materials; no
counterexample to R2/R_phi positivity or to H−L/Θ.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**n12 4D hitting-plane construction and exact P12 membership independently
verified; R2 and R_phi remain POSITIVE on every tested n12 plane (no
R2≤0/R_phi≤0 counterexample; no proof). Best n12 R2=+.04391086445084013
(still positive; worse than n9 +.006290758767); best n12 R_phi=
+.573899143626 (worse than n9 +.429682791149). R_J and R_full can be
negative at n12.**
* Own `scripts/audit_n12_hitting_phase29.py` →
  `outputs/n12_hitting_phase29_audit.json`; independent evaluator receipts
  `n12_own_E_audit.json`, `n12_own_best_audit.json`, Decimal-80
  `n12_bestR2_decimal80.json`.
* **Exact P12 geometry checked independently** for E w2 min planes, E w4
  initial/shear minima, Pod S w4 best-Rphi candidate, Pod S w1 best-R2
  permuted product, and n9shear+line: K dim4 size **2401**, all **2400**
  nonzero codewords hit {3,4}; K∩D12={0} (D12={−1,0,1}^12); K⊥ size
  **7^8=5,764,801**; D=K⊥∩D12 size **99–171**; Z/5,764,801=θ^-12
  (m matches); actual **H−L=8ln7−12lnθ=+1.1761385414818104**. Method:
  D-trie over weights W_d=u1^wt/Z; m=Z/|K⊥|; E[a]=ΣwtW/Z; target=E[a]ln1/u;
  prefix conditional collisions C_i; R2=ΣE[−lnC_i]−target; Rphi=
  ΣEφ(C_i)−target; RJ=Σ−lnEC_i−target; Rfull=−lnCfull−target. Own
  evaluator matches E w2/E w4/Pod S w1/w2/w4/E w5 and Decimal-80.
* **E w2 132-plane scan:** R2 negative **0/132**, min
  **+.0614942159499021** (`direct_star_star`=K*⊕K*; D121,
  Ea=3.540783115211757,target=2.085034771660553,Cfull=.1128859802721468,
  Rfull=+.096342222157094,RJ=−.040796239919394,R2=.061494215949902,
  Rphi=.656389156945537); Rphi negative **0/132**, min same .656389156946;
  R_J negative **1/132**, min −.04079623991939; Rfull negative **125/132**,
  min **−.2745580797852063** (`greedy_66`,D171,Ea4.277573002496,target
  2.518902784585,Cfull=.105996976931,RJ=.482522570871,R2=.657937525551,
  Rphi=.982157959791). Own reproduces min R2 and min Rfull (and R2/Rphi
  values) with exact P12 geometry.
* **E w4 initial random search** (14 hitting/18 trials): min R2
  +.061494215950 (K*+K*), min Rphi **+.633175904380** at K*+line+line
  (D99,Ea=3.29888748382828,target=1.94259147984171,Cfull=.11610445567618,
  Rfull=+.210673533256,RJ=.142104302218,R2=.193249530152,Rphi=.63317590438);
  no negative R2/Rphi. **E w4 shear search** (693 shears/798 hits):
  min R2 **+.0527025402003707** at `K*+K*_shear312` (D121,Ea
  3.54078311521176,target2.08503477166055,Cfull.112885980272147,
  Rfull+.096342222157094,RJ−.0319670353031,R2+.05270254020037,
  Rphi.655616628668); min Rphi **+.617144435353290** at
  `K6+line+line_shear123` (D99,Ea3.29888748382828,target1.94259147984171,
  Cfull.11610445567618,Rfull+.210673533256,RJ.274501118043,R2.33353747483,
  Rphi.617144435353); negative lists empty. Own matches both shear minima
  and membership.
* **Pod S w2 n9-extension shears:** 8725 sampled of 588245 possible; all
  hitting; `no_nonpositive=True`; sampled minima R2 +.087541969856,
  Rphi +.582173454092; no R2/Rphi≤0. Not exhaustive.
* **Pod S w4 n12 search:** 5559 evaluations; no negative R2/Rphi; best
  searched R2 +.087541969856 (baseline n9bestR2⊕line), best searched Rphi
  **+.5738991436263481** at coordinate-permutation candidate K rows
  `(6,4,0,3,0,0,1,4,4,2,0,6),(6,6,4,0,0,0,2,4,1,2,0,3),
  (0,0,3,1,0,0,0,0,0,0,0,2),(2,2,4,2,1,2,1,2,4,0,3,6)`; own verified
  K2401 hitting,K∩D12={0},D141,Ea3.81228143159630,target2.24490997770667,
  Cfull.111068502501680,Rfull=−.0473018493392723,RJ=.272202479483955,
  R2=.348599872351043,Rphi=.573899143626348; positive R2/Rphi.
* **Pod S w1 product/order search (1455/1389/1521/1521/619/751/399 orders):**
  **best n12 R2=+.04391086445084013** (own Decimal-80; float
  .0439108644508406) on permuted `kstar_plus_kstar` with coordinate order
  `[6,9,7,0,8,3,4,5,2,11,10,1]`; K rows (permuted)
  `(0,0,0,0,0,1,1,0,3,0,0,2),(0,0,0,1,0,2,0,2,0,0,0,5),
  (0,1,2,0,3,0,0,0,0,0,1,0),(1,2,5,0,3,0,0,0,0,2,0,0)`; own verified
  K2401 hitting,K∩D12={0},D121,m=θ^-12; Ea=3.54078311521175662,
  target=2.08503477166055286,Cfull=.112885980272146854,
  Rfull=.09634222215709331,**RJ=+.00535476391236485**,
  **R2=+.04391086445084013**, Rphi=.654844100390. Still positive, does not
  beat n9 R2 min; no R2/Rphi≤0. Other order minima: lead⊕lead RJmin
  .0442636/R2min .1194501; kstar+kstar RJmin **−.04079624** negative,R2min
  .0439109,Rphimin .6395852; kstar+lead RJmin .00173366,R2min .0816805;
  n9rphibest+L3 Rphimin .58217345; n9r2best+L3 R2min .087542; four_lines
  .32500484. Direct sums positive R2/Rphi; Rfull negative on lead⊕lead
  (−.130694) and lead⊕K* (−.0171759), positive on K*⊕K* (+.0963422).
* **E w3 random twists:** 1500 hits, 12 evaluated, no negatives; min
  R2 .383633561738, min Rphi .834098222187; sample Rfull −.339341561565
  (more negative Rfull); no R2/Rphi≤0.
* **Conclusion:** all tested n12 R2/R_phi positive; no n12 counterexample
  to R2 or R_phi; best sampled n12 R2 +.043910864451 / R_phi
  +.573899143626; both worse than n9 minima; R_J/R_full negativity real at
  n12 (e.g. RJ −.040796, Rfull −.339342); R2≤R_phi≤H−L valid, H−L positive
  1.1761385414818. No proof of all-n positivity; no perfect/exhaustive
  n12 classification; no Θ(C7) bound moved. Pod S w5 early pass:false
  snapshot stale before w2/w4 outputs, not a failed value.

**Carried (unchanged):** n9 best R2 +.006290758767102979,Rphi
+.429682791149131; E w2 n9 5064 planes R2 min+.01686774718,Rphi min
+.43268273728,R_J neg5 min−.00031568199,Rfull neg3604 min−.07717714482;
n9 direct sums own-verified positive. n6 K* R_J−.02039811996<0,R2
.030747107975,Rphi .328194578473; n6 lead Rfull−.065347000818,RJ
.105648766899,R2 .190253473026,Rphi .328820050559; n6 exhaustive R2
min+.021955432225,Rphi min+.296847404341, no R2/Rphi≤0; n6 scan647
Rfull neg96,RJ neg13. Phase26 universal superadditivity FALSE; arbitrary
nonface n2 R_J/R2 can be negative; Pod S lead/w1 violations unreproduced;
equality crystals not in P_n; iteration no all-n linear gap. Phase25 P2
higher-degree certificates absent: orbit counts d0..6[1,1,10,73,808,7639,
67224],cum[1,2,12,85,893,8532,75756]; d5 LP no output; module2 SOS17426
vars/2925 constraints/Aaug nnz764070 timeout no status/Gram/eigs/residual/
cert/Farkas; d3/d4/level1 numeric infeasible only; d5/d6 ranks unknown;
Hessian concavity evidence only. Corrected P2 vertex .159996678354<p2
.161684456312<p1² .384305579362<uniform .959181065323; B1 min
.170320517586(w2)/.171582642(w4)/.172510703(w1 own),no B1≤0,p2 still
sampled min B2/R_J .226114669/.234696531; Phase23 t65 Q .159996678<p2
.161684456,Rfull .226431399<p2 .260914676 while RJ .282407662,B2
.257748344>p2. Phase21 Handelman numeric only; K2 correction (K2 bounds
R2 only); corrected mixture Cfull=.199885639488,Rfull=.403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V≡1 fails p1
prefixes; finite-DAG harmonic equivalence only; roots≤1 at cH; no
universal V/ρ proof. Support bound refuted at H×H n6. m4 QH² best225,no
code≥226;225≤α(QH²)≤299(θ²299.548039152,no improvement;rowfibre LP
321.5625/MILP dual320 weaker);no α≥260/290/300 or θ-tightness proof;
α(QH²)=21;Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;
deg68∈{14,15};nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2
LB1/16 invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refuted;no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase28_baseline.md, submission.md,
│   submission_phase28_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase29.py, audit_phase29_claims.py,
│           audit_n12_hitting_phase29.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase29.json/txt, phase29_claim_audit.json/txt,
    n12_hitting_phase29_audit.json/txt, n12_own_E_audit.json,
    n12_own_best_audit.json, n12_bestR2_decimal80.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase28_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. n12 4D hitting planes
own-verified exact P12: K2401,all2400 hit{3,4},K∩D12={0},Kperp5764801,
m=θ^-12,D99–171,H−L=1.17613854148181. E w2 132 planes R2 neg0 min
+.061494215950,Rphi neg0 min+.656389156946,Rfull neg125 min−.274558079785,
RJ neg1−.040796239919. E w4 shear693 improves R2+.05270254020037,Rphi
+.617144435353,no negatives. Pod S w2 8725 shears no_nonpositive True;
Pod S w4 5559 evals best Rphi+.573899143626 (own verified),best R2
+.087542; Pod S w1 order best R2+.04391086445084013 (own Decimal80;RJ
+.005354763912,Rphi.654844100390,D121),still positive. All n12 tested
R2/Rphi positive; no counterexample; minima worse than n9; RJ/Rfull
negative real at n12. No all-n proof; no Θ bound; corridor unchanged.

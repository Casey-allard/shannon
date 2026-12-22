# c7-v-w1 — Phase-31 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 31 (goal round 30),
shared task-163, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase31/pod_v_verify/c7-v-w1/`; phase0–30 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase30_baseline.md`, `submission_phase30_baseline.md`;
phase30 hash baseline `outputs/phase30_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-31 materials; no
counterexample to R2/R_phi positivity or to H−L/Θ.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**H-periodic coset-simplex on fixed n9 best-R2 K: all vertices/pairwise
mixtures/partial full-simplex values R2 and R_phi remain positive; no
R2≤0/R_phi≤0 counterexample; full 343-simplex optimization was NOT completed;
no proof. Variance envelope G is a valid per-level lower bound on Jensen gaps
but is INSUFFICIENT to prove R2>0 even at baseline (certified c is negative).
Pod S w1_Yidist output is erroneous (negative R2/Rphi artifacts) and must
not be used as a counterexample.**

**Coset parametrization / row-law audit**
* Own `scripts/audit_coset_envelope_phase31.py` →
  `outputs/coset_envelope_phase31_audit.json`; independent quotient
  evaluator receipts `outputs/quotient_own_audit.json`; envelope
  `outputs/envelope_own_audit.json`.
* K rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`;
  H=K⊥ n9 shear, |H|=7^6=117649; q∈Δ343 over syndromes s=Kx∈F7^3;
  p_q(x)=q([x])/|H| has Fourier support K⊂A9 ⇒ p_q∈P9 face for every q,
  W^⊗9p_q=θ^-9·1, exact stationary face. D9 all 19683 offsets; 343 syndromes
  each weight Z0=2.41597735261586 (counts 39–65), sum343Z0=828.68023194724
  =(1+2u)^9; verified.
* **Correct row law (E w3/E w4/E w5/own):** for X syndrome s, row weights
  `q(s+Kd)W_d/Z_s`, Z_s=Σ_d q(s+Kd)W_d; R2/Rφ/RJ/Ea average over s~q.
  Single-trie `q(Kd)W_d/Z` is only the s=0 row (or uniform q); it would
  falsely make uniform q equal the vertex baseline. Own independent
  evaluator uses the correct X-syndrome average and matches E w1/E w4/E w5
  on vertices, uniform q and sampled mixtures.
* **Vertices:** all 343 q=δ_s give same baseline (translates of uniform H);
  own two vertices (0,0,0) and (1,0,0) give R2=+.0062907587671035,
  R_phi=+.5164315747890067, R_J=−.0208225700997318,
  Ea=2.801243955545723,target=1.649547815036809. E w1 all343: same to
  precision; counts/D weights above.
* **Uniform q:** own value R2=+6.3323946970646, R_phi=+6.6593960197285,
  R_J=+6.3323946970645,Ea=4.7344278762076; matches E w1/E w4/E w5; equals
  9×n1 uniform R2 .7035994107849.
* **Own correct mixture checks:** g=(1,0,0),t=.5: R2+.954975816799679,
  R_phi+1.36142310769421,R_J+.847056339010740,Ea3.488834851630784;
  g=(3,5,6),t=.5: R2+1.0012047522949752,R_phi+1.2783939687661694,
  R_J+.9019492937774376; g=(0,0,1),t=.9: R2+.255556389117457,
  R_phi+.795815168194062,R_J+.193035980652; g=(1,0,2),t=.1:
  R2+.282820110246947,R_phi+.770501813261330,R_J+.212974605676. These
  match E w2/E w5; all positive. No R2/Rφ≤0.

**E w2 pairwise 342-g scan**
* Coverage: all342 nonzero g, t grid 0:.05:1 plus bounded Brent18 per g;
  eval_count19494; g_table342. `any_R2_le_0:false`, `any_Rphi_le_0:false`.
* Min R2 = **+.006290758767103277 at t=0**; min R_phi =
  **+.5164315747890067 at t=0** (fixed K/order original); maxima:
  R2 **1.0012047522949752 at g=(3,5,6),t=.5**,
  R_phi **1.3614231076942094 at g=(1,0,0),t=.5**. Own evaluator matches
  these samples. No mixture beats vertex or reaches0. Pairwise coverage is
  not full-simplex proof; t optimum numerical/grid+Brent.
* E w5 independent correct evaluator: status PASS; 60 sampled mixtures,
  min R2 +.255556389 at g=(0,0,1),t=.9; min R_phi +.770501813 at
  g=(1,0,2),t=.1; vertices/uniform match; no R2/Rφ≤0; explicitly no proof.

**Full 343-simplex optimization — NOT completed**
* E w4 later produced `quotient_results.json` after initial script errors:
  **24 point evaluations only** (vertex subset, uniform q, 8 dense Dirichlet,
  5 dense vertex perturbations). Min R2 +.006290758767103943 and min R_phi
  +.5164315747804009 at vertex0; negative_R2/negative_Rphi lists empty.
  Dense Dirichlet R2 3.94–6.09/Rφ 4.39–6.44; perturbations ε=.02–.5:
  R2 .152–3.378/Rφ .688–3.870 (all far above baseline). No SLSQP/full
  optimization completed; no exhaustive min/max, no global proof, no
  counterexample.
* Global n9 context: fixed K original order Rφ baseline .516431574789; other
  coordinate orders of same K give Rφ .464045191 (Phase30 exhaustive perm
  min); another K/order gives global n9 Rφ best .429682791149 (Phase28).
  This fixed-K coset family does not improve global n9 minima; no crossing.

**Collision-variance envelope / cumulants / Jensen gaps**
* Definitions: Y_i=−ln C_i∈[0,L], L=ln7=1.9459101490553132;
  Jensen gap g_i=E[Y_i]+ln E[e^{-Y_i}]=E[−ln C_i]+ln E[C_i]≥0;
  **R2=R_J+Σ_i g_i** (identity). C_i=Σ q_i² collision functions.
* **Sharp moment envelope** for fixed μ=E[Y], v=Var(Y):
  G(μ,v)=μ+ln M_min, with two-point extremizer {a,L},
  a=μ−v/(L−μ), P(L)=v/((L−μ)²+v), giving
  `G(μ,v)=ln[(d² e^{v/d}+v e^{-d})/(d²+v)]`, d=L−μ,
  0≤v≤μ(L−μ). Own recomputes formula from final w2/w3 moments and
  reproduces G values; valid per-level lower bound G≤g.
* Baseline final correct moments (w2/w3/w5/own): EC_i=
  [.650216817,.819798773,.610892988,.818746807,1,.735823056,1,1,1];
  E[Y]=[.430449407,.201015804,.510114941,.200706920,0,.313551502,0,0,0];
  Var(Y)=[0,.004798711,.029922283,.001457489,0,.012613254,0,0,0].
  G=[0,.00144977068500013,.00980629821256995,.000440203380366,
  0,.00392226517420286,0,0,0], **ΣG=.0156185374521389**.
  Actual gaps g=[0,.00231943670582527,.0172814638910319,
  .000726528388536069,0,.00678589988144324,0,0,0],
  **Σg=.0271133288668363**. R_J=−.0208225700997322,
  R2=+.00629075876710306. Own matches all.
* **Envelope insufficient:** R_J+ΣG=**−.00520403264759333<0**;
  c_env=(R_J+ΣG)/9=**−.00057822584973259 negative**. w2 two supposed
  positivity tests FAIL: ΣG≥−R_J margin −.00520403265 (lhs .0156185 vs
  rhs .02082257), ΣG≥R2−R_J margin −.01149479141 (lhs .0156185 vs rhs
  .02711333). Actual R2 exceeds lower bound R_J+ΣG by +.0114947914; this
  is the higher-moment/skewness loss not captured by mean+variance. Thus
  mean+variance envelope **cannot certify R2>0 or any positive c**;
  baseline itself refutes sufficiency. Valid lower bound only; no proof
  R2≥0 from this route; higher moments/entropy structure needed.

**Erroneous Pod S w1_Yidist output — not a counterexample**
* `w1_Yidist/outputs/01_Y_distributions.json` reports EC_i=
  [.6502168,2.27578,5.6375,8.74207,23,19.4359,39,39,39] (>1 impossible for
  C=Σq_i²∈[1/7,1]), negative Y means, sums R_J=R2=−23.0323116,
  R_phi=−1.1152229, verification expected_EC max diff38. **ERRONEOUS
  implementation output; must not be used as R2/Rφ≤0 counterexample or
  moment data.** Correct EC/Elog/gaps/R2/Rφ as above; Pod S w5 flags it
  erroneous/uncorrected; w1 later `quotient_trie.json` is correct; Pod S
  w2/w3/w5 final moments/envelope are corrected and verified.
* Pod S w4 polynomial flattening search (not coset q optimization): output
  tested14042; no lower R2 than baseline and negative_R2_count0; best gap
  .017078442202 at a shear but R2 rises .125286164/R_J .108207722/
  target1.492554; flattening gaps does not lower R2; best Rφ in run
  baseline/known perm; no R2/Rφ≤0. (README count wording differs; output
  `tested` is 14042.) No proof.

**Carried (unchanged):** n9 global tested minima R2
+.006290758767102833,R_phi+.429682791149131 (Phase28/30); n15 best
R2+.028246190992524234 (n6bestR2⊕n9shear),best R_phi+.726389806580
(n12bestRphi⊕line),both positive; E w2 n15 268 planes R2 neg0 min
+.037037866742,Rφ neg0 min+.808879819899,RJ neg2,Rfull neg263; n12 best
R2+.043910864451,best Rφ+.573899143626,no R2/Rφ≤0; n6 K*/lead values and
exhaustive no R2/Rφ≤0. Phase26 universal superadditivity FALSE; arbitrary
nonface n2 R_J/R2 can be negative; Pod S lead/w1 violations unreproduced;
crystals not in P_n; iteration no all-n linear gap. Phase25 P2 higher-degree
certificates absent (orbit counts d0..6[1,1,10,73,808,7639,67224],
cum[1,2,12,85,893,8532,75756]; d5 LP no output; module2 SOS17426 vars/2925
constraints/Aaug nnz764070 timeout no status/Gram/eigs/residual/cert/Farkas;
d3/d4/level1 numeric infeasible only; d5/d6 ranks unknown; Hessian evidence
only). Corrected P2 vertex .159996678354<p2 .161684456312<p1²
.384305579362<uniform .959181065323; B1 min .170320517586(w2)/.171582642(w4)/
.172510703(w1 own),no B1≤0,p2 still sampled min B2/R_J .226114669/.234696531;
Phase23 t65 Q .159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while
RJ .282407662,B2 .257748344>p2. Phase21 Handelman numeric only; K2 bounds R2
only; corrected mixture Cfull .199885639488,Rfull .403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V≡1 fails p1; finite-DAG
harmonic equivalence only; roots≤1 at cH; no universal V/ρ proof. Support
bound refuted at H×H n6. m4 QH² best225,no code≥226;225≤α(QH²)≤299(θ²
299.548039152,no improvement;rowfibre LP321.5625/MILP dual320 weaker);no
α≥260/290/300 or θ-tightness proof;α(QH²)=21;Phase13 exact α1123=15,
0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};nontight0113=14,0012=10.
α(C7⁴)=108 never upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower
.0908519569864053 valid separately;CE/Fourier refuted;no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase30_baseline.md, submission.md,
│   submission_phase30_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase31.py, audit_phase31_claims.py,
│           audit_coset_envelope_phase31.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase31.json/txt, phase31_claim_audit.json/txt,
    coset_envelope_phase31_audit.json/txt, quotient_own_audit.json,
    envelope_own_audit.json, weak_trmi_linear_K_audit.json/txt,
    weak_trmi_conditional_audit.json/txt, phase30_hashes_baseline.json,
    build_certificates.txt, selftest.json/txt, hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. H-periodic n9 fixed K:
correct row law q(s+Kd)W/Z_s; 343 vertices R2+.006290758767,Rφ
+.516431574789,RJ−.02082257010; uniform q R2+6.332394697065,Rφ
+6.659396019728; E w2 all342 pairwise mixtures no R2/Rφ≤0,min vertex
+.006290758767/.516431574789,max R2 1.001204752295 at g(3,5,6)t=.5,max Rφ
1.361423107694 at g(1,0,0)t=.5; own evaluator matches. Full343-simplex NOT
completed: E w4 partial24 evals,min vertex,no negative,Dirichlet/perturb far
above; no exhaustive proof/min. Envelope G valid per-level but baseline
ΣG=.01561854, R_J+ΣG=−.00520403265<0,c_env=−.00057823; Σg=.02711333
shortfall .01149479; tests fail; cannot prove positive R2/c. Pod S w1_Yidist
erroneous (EC>1,R2/Rφ−23.03/−1.115) not counterexample; w1 quotient_trie
correct; w5 pass with correction. No n9/n15/n12/n6 R2/Rφ≤0 counterexample;
no all-n proof; no Θ bound; corridor unchanged; α(C7⁴)=108 never upper.

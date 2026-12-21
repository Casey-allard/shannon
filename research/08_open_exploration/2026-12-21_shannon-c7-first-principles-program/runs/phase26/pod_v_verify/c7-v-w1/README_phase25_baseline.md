# c7-v-w1 — Phase-25 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 25 (goal round 24),
shared task-145, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase25/pod_v_verify/c7-v-w1/`; phase0–24 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase24_baseline.md`, `submission_phase24_baseline.md`;
phase24 hash baseline `outputs/phase24_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-25 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**P2 higher-degree certificates: NO certificate of any higher degree or
higher module level exists; d5 LP still running/no output; module-level2 SOS
SCS timed out with no status/Gram/certificate; d5/d6 ranks unknown; route OPEN.**
* Own audit (`scripts/audit_certificates_alln_phase25.py` →
  `outputs/certificates_alln_phase25_audit.json`; Pod S w4 exact counts):
  P2 exact-degree orbit counts d0..6 **[1,1,10,73,808,7639,67224]**,
  cumulative columns **[1,2,12,85,893,8532,75756]**; raw degree5
  2,869,685 matches w1 `deg5_orbits_meta` n_orbits7639/sizes_sum2,869,685;
  raw degree6 25,827,165. Known Handelman ranks only **d3=12,d4=81**;
  d5/d6 ranks not computed. Phase25 w1 generated d5 orbits/members, but
  **d5 LP has no output/status/rank/Farkas at audit snapshot (process still
  running)**. d6 not attempted.
* **Module-level2 strict extension** (w2): `L=σ0+Σp_iσ_i+Σ_{i<j}c_ij p_ip_j`,
  c_ij≥0; 50 PSD25×25 blocks (16250 Gram vars) + **1176 c_ij variables =
  17426 vars**, 2925 polynomial identity constraints; A shape[2925,16250]
  nnz391950, C shape[2925,1176] nnz372120, Aaug[2925,17426] nnz764070;
  true P2/corrected L from Phase24. **SCS eps1e−7/max100000 killed
  after 120 s wall (external150s timeout); no status/objective/Gram/eigs/
  residual/certificate/Farkas** (`01_module_level2.json`: certificate false,
  Farkas null, primal/dual/gap null). cvxpy build succeeded; no feasibility/
  infeasibility claim. Module-level2 therefore untested to conclusion.
* Known Phase24 level1 quadratic-module SOS: CLARABEL and SCS both numer.
  infeasible, no Gram/PSD/Farkas; w2 SCS timeouts; **no actual certificate**
  (carried; numerical only). d3/d4 orbit-sum Handelman sampled LPs numeric
  infeasible with Farkas (no exact/interval cert); corrected P2 values
  vertex .159996678354<p2 .161684456312<p1² .384305579362<uniform
  .959181065323 all positive; no Q<0. Phase21 Handelman full586 numeric
  infeasible only.
* Pod S w3 alternative check: corrected w1/w4 arrays agree (L coeff maxdiff
  2.06e−11, A identical shape2925×16250); independent polynomial eval on
  true-P2 points max error1.79e−13; numerical tangent Hessian negative
  definite at uniform,p2,p1²,w4 vertex and **100 random vertices** (min eig
  −66.280,max−3.765,num positive0) ⇒ concavity evidence only, not a proof/
  global certificate. Pod S w5 early audit pass:false/complete:false because
  no outputs at its snapshot; stale pending higher-degree outputs, not a
  positive certificate. No d5/d6 Handelman, no module2 Gram/PSD, no exact
  rational/interval/dual certificate; higher-degree/global Q route OPEN.

**All-n entropy/slicing claims: NO proof of uniform R_J/B2/B1/R2/R_rep/R_full
lower bounds; naive slice-face induction FAILS (H tight point has nonface
slices with R_J≈0); amortized gaps positive on samples but no compensation
potential/induction theorem; no counterexample to parent bounds.**
* Own audit from Pod E w1/w3/w4/w5 (exact numeric; independent evaluators):
  - Slices `p_a∈P_{n−1}`: **product/uniform/p1^k slices are face**;
    **p2,H,H×H,S62,S65,p*,S20 slices are NONface** (p1⊗p2 first slices=
    p2∈P2 face, last slices nonface). p2 n2 first/last all7 nonface, face
    residuals .2878–.4232, energy excess .1465–.3785; some violate KKT on
    support; slice R_J values [.185725,≈0,.041478,.041478,0,.185725,
    .399924] (all ≥~0; none negative), avg weighted R_J **.120481873**>0.
  - **H n3 (tight):** all7 first slices are exact uniform affine lines,
    support7, energy excess/KKT residual **+.0520051706** (nonface), slice
    **R_J=R2=0** (4.4e−16); parent H R_J=.0812512111,R2=.0812512111,
    avg slice R2=0,gap_J=.0812512111. This is the exact obstruction to
    naive "slices face + induction".
  - **H×H n6:** slices are line-uniform×H, nonface; energy excess .0014241249,
    KKT slack+.0014241249, slice R_J=.0812512111; parent R_J=.1625024222,
    weighted slice R_J=.0812512111; surplus/gap .0812512111; P5 membership
    of slices not tested.
  - Other amortized gaps (w5 final PASS): p1² parent .409999807−avg slice
    .204999903=.204999903; p1³ .614999710−.409999807=.204999903;
    p1⊗p2 .439696435−.234696531=.204999903; uniform n2 .703599411; uniform
    n3 .703599411; S62 .210744610−.116162356=.094582254; S65 positive;
    H×H gap .081251211. **All tested gaps parent−avg_slice positive** but
    no proof of an amortized potential Φ or compensation for nonface slices;
    w5 negative steps explicitly: no all-n slicing induction proof, no
    compensation potential; all known parent R_J/R2 positive; no invalid
    support-E L used; no unconditional Θ claim.
  - Parent values still positive/consistent: H R_J .0812512111,R2 .08125121,
    R_phi .15249066; H×H .16250242/.16250242/.30498133; p2 .23469653/
    .31146875/.43168535; p1² .40999981/.52792605/.65591386; uniform values
    carried. No all-n proof, no counterexample to R_J/B2/B1/R2/R_rep/R_full.
* P2-only proof would lift only to products P2⊗P1; it would not cover active
  nonproduct P3/P6 points (H,p1⊗p2,p1³,p_outer); no all-n theorem.

**Carried (unchanged):** corrected P2 target scaling/face (Phase24); n2
level1 SOS numeric infeasible no cert; B1 positive wider samples min
.170320517586 (w2)/.171582642(w4)/.172510703(w1 own-verified), no B1≤0,
p2 still sampled min B2/R_J .226114669/.234696531; Phase23 valid vertex t65
Q .159996678<p2 .161684456,R_full .226431399<p2 .260914676 but its R_J
.282407662,B2 .257748344>p2. Phase21 Handelman numeric only; Phase22 K2
correction (K2 bounds R2 not R_J). R_full valid ≤H−L, not ordered vs R2
generally; corrected mixture C_full=.199885639488,R_full=.403201620267/per
n .067200270>c_H; prior .11489899/.01914983 retracted. V≡1 fails p1 positive
prefixes; finite-DAG harmonic potential equivalence only; roots≤1 at c_H
(H/H×H saturation1); no universal V/ρ proof. Support-size bound
`H(Y|X)≥E L(a)` refuted at global H×H n6 (EL=2.196964795>EH=1.488143365;
Sgap=1.296890701>gap .588069271), empirical only. m4 Q_H² best verified
product225; no code≥226; **225≤α(Q_H²)≤299** (θ²=299.548039152,θ′=θ no
Schrijver improvement;rowfibre LP321.5625/MILP dual320 weaker); no
α≥260/290/300 or θ-tightness proof. α(Q_H²)=21 exact; Phase13 m4 exact α:
1123=15,0123=14,1122=14,1113=15,1112=15; deg68(0112)∈{14,15}; nontight
0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2 B&B LB1/16
invalid/correct LB0 (Phase11 lower .0908519569864053 valid separately);
CE/Fourier refutations carried; no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase24_baseline.md, submission.md,
│   submission_phase24_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase25.py, audit_phase25_claims.py,
│           audit_certificates_alln_phase25.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase25.json/txt, phase25_claim_audit.json/txt,
    certificates_alln_phase25_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase24_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. P2 orbit counts d0..6
[1,1,10,73,808,7639,67224],cumulative[1,2,12,85,893,8532,75756]; d5 orbits
generated but d5 LP no output (running); module2 strict extension assembled
17426 vars/2925 constraints/Aaug nnz764070 but SCS killed/timeout no status/
objective/Gram/eigs/residual/cert/Farkas; known d3/d4 Handelman and level1
SOS numeric infeasible only; no higher-degree or exact/dual certificate;
Hessian concavity evidence only. All-n: product/uniform/p1^k slices face;
p2,H,H×H,S62,S65,p*,S20 slices NONface; H slices line uniforms energy excess
.05200517,slice R_J≈0; H×H slices gap .08125121; p2 avg slice R_J .12048187
positive,gap .11421466; all tested amortized gaps positive but NO induction/
amortized potential/compensation proof; H nonface slice is exact obstruction;
no counterexample to parent R_J/B2/B1/R2/R_rep/R_full; no uniform lower bound
proof. Carried n2 vertex/B1/K2/Phase21 Handelman/Bellman harmonic/mixture
.40320162/support bound refuted/m4 Q_H² best225/225≤α≤299/α(Q_H²)=21/
α(C7⁴)=108 never upper; corridor unchanged.

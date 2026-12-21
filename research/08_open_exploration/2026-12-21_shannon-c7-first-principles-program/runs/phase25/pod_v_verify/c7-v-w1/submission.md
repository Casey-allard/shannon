# c7-v-w1 — Phase-25 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 25. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-145. **Write scope:** only
`runs/phase25/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase24_baseline.md`, `submission_phase24_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. P2 higher-degree certificates

Own `scripts/audit_certificates_alln_phase25.py` →
`outputs/certificates_alln_phase25_audit.json`. Exact-degree orbit counts
d0..6 **[1,1,10,73,808,7639,67224]**, cumulative columns
**[1,2,12,85,893,8532,75756]**; raw degree5 2,869,685 matches w1 d5 meta
(n_orbits7639,sizes_sum2869685); raw degree6 25,827,165; known Handelman
ranks only d3=12,d4=81.
- **d5 Handelman:** w1 generated orbit meta/members; **d5 LP assembly no
  output/status/rank/Farkas at audit snapshot (process still running)**.
  d6 not attempted. No d5/d6 certificate.
- **Module-level2 SOS (w2):** L=σ0+Σp_iσ_i+Σ_{i<j}c_ij p_ip_j, c_ij≥0;
  50 PSD25×25 blocks (16250 Gram vars)+1176 c_ij=17426 vars; 2925 identity
  constraints; C[2925,1176] nnz372120,Aaug[2925,17426] nnz764070; true
  corrected P2/L. **SCS killed after120s timeout; no status/objective/Gram/
  eigs/residual/certificate/Farkas** (`01_module_level2.json`: certificate
  false,Farkas null,primal/dual/gap null). cvxpy build succeeded; extension
  untested to conclusion.
- Level1 SOS Phase24: CLARABEL/SCS numeric infeasible, w2 SCS timeouts, no
  Gram/PSD/dual/Farkas. d3/d4 Handelman sampled LPs numeric infeasible with
  Farkas, no exact/interval cert. Corrected P2 values vertex .159996678354<
  p2 .161684456312<p1² .384305579362<uniform .959181065323, all positive,
  no Q<0.
- w3 alt check: w1/w4 arrays agree (L coeff maxdiff2.06e−11,A identical
  shape2925×16250); poly eval max1.79e−13; numerical tangent Hessian negative
  definite at known points+100 random vertices(min eig−66.280,max−3.765,
  num positive0) ⇒ concavity evidence only, no proof/global certificate.
  Pod S w5 early pass:false/complete:false stale (no outputs at snapshot).
  No higher-degree Handelman/SOS/Gram/PSD/dual/exact rational certificate;
  higher-degree route OPEN.

## 2. All-n entropy/slicing claims

Own audit from Pod E w1/w3/w4/w5:
- Slices in `P_{n−1}`: **product/uniform/p1^k slices face**; **p2,H,H×H,
  S62,S65,p*,S20 slices NONface**; p1⊗p2 first slices=p2 face, last nonface.
  p2 n2 all7 slices nonface, face/energy residuals .2878–.4232/.1465–.3785;
  some violate KKT on support; slice R_J values [.185725,≈0,.041478,.041478,
  0,.185725,.399924] (none negative), avg weighted R_J .120481873>0.
- **H n3 tight point:** all7 first slices exact uniform affine lines,
  support7, energy excess/KKT residual **+.0520051706** (nonface),
  **slice R_J=R2≈0** (4.4e−16); parent H R_J=.0812512111,R2=.0812512111,
  avg slice R2=0,gap_J=.0812512111. Exact obstruction to naive slice-face
  induction.
- **H×H n6:** slices line-uniform×H nonface, energy excess .0014241249,
  KKT slack+.0014241249,slice R_J=.0812512111; parent R_J=.1625024222,
  weighted slice R_J=.0812512111,surplus/gap .0812512111; P5 membership
  not tested.
- Other amortized gaps (w5 final PASS): p1² .409999807−.204999903=
  .204999903; p1³ .614999710−.409999807=.204999903; p1⊗p2 .439696435−
  .234696531=.204999903; uniform n2 .703599411; uniform n3 .703599411;
  S62 .210744610−.116162356=.094582254; S65 positive; H×H .081251211.
  **All tested gaps parent−avg_slice positive**, but no proof of an
  amortized potential Φ or compensation for nonface slices; w5 negative
  steps: no all-n slicing induction proof, no compensation potential; no
  invalid support-E L; all known parents positive. No counterexample to
  parent R_J/R2/B2/B1/R_rep/R_full; NO uniform all-n lower-bound proof.
- P2-only proof lifts only to products P2⊗P1, not active nonproduct
  P3/P6 points (H,p1⊗p2,p1³,p_outer); no all-n theorem.

## 3. Carried

Corrected P2 target scaling/face (Phase24); level1 SOS numeric infeasible no
cert; B1 positive wider samples min .170320517586(w2)/.171582642(w4)/
.172510703(w1 own-verified), no B1≤0,p2 still sampled min B2/R_J
.226114669/.234696531; Phase23 valid vertex t65 Q .159996678<p2 .161684456,
R_full .226431399<p2 .260914676 but its R_J .282407662,B2 .257748344>p2.
Phase21 Handelman numeric only; K2 correction (K2 bounds R2 only). R_full
valid≤H−L,not ordered vsR2; mixture C_full=.199885639488,R_full=.403201620267/
per n .067200270>cH; prior .11489899/.01914983 retracted. V=1 fails p1
prefixes; finite-DAG harmonic equivalence only; roots≤1 at cH(H/H×H
saturation1); no universal V/ρ proof. Support bound refuted at H×H n6.
m4 Q_H² best225,no code≥226;225≤α(Q_H²)≤299(θ²299.548039152,θ′=θ no
improvement;rowfibre LP321.5625/MILP dual320 weaker);no α≥260/290/300 or
θ-tightness proof;α(Q_H²)=21;Phase13 exact α1123=15,0123=14,1122=14,
1113=15,1112=15;deg68∈{14,15};nontight0113=14,0012=10. α(C7⁴)=108 never
upper;Phase12 n2 LB1/16 invalid/correct0;Phase11 lower .0908519569864053
valid separately;CE/Fourier refutations carried;no new Θ bound.

## 4. Receipts

`outputs/selftest_phase25.json`, `outputs/phase25_claim_audit.json`,
`outputs/certificates_alln_phase25_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.

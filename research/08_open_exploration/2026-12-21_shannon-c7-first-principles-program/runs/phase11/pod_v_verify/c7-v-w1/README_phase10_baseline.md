# c7-v-w1 — Phase-10 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 10 (goal round 9), shared
task-99, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase10/pod_v_verify/c7-v-w1/`; phase0–9 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase9_baseline.md`, `submission_phase9_baseline.md`;
phase9 hash baseline `outputs/phase9_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-10 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.

**Carried exact finite theorem remains valid: α(Q_H²)=21 exactly (α(G′)=20 per
Pod L's finite relation), no size-22 code.** Phase 9 independently confirmed
the whole chain by own MILP runs; Phase 10 produced no counterexample or
revision to it. This supersedes the old [21,22] interval; it is finite only
(Θ(Q)≥√21 finite, θ(Q)=5.21675 unchanged; no Θ(C7) bound). No new 22-set.

**Phase-10 entropy-gap / weak-TRMI proof sprint: NO proof and NO certified
counterexample.**
* Pod E PHASE10_RESULTS bottom line: no proof of ANY uniform β>0 TRMI,
  H≥L_n+cn (c>0), or PZ second-moment condition
  E_q[a²]≤E2max=(nΛ)²/(1−m_n^{1/16}); no certified-global counterexample.
  All 28 known window candidates pass PZ/two-moment LP targets; trivial
  q_x≤1−Λ fails 11/28; outside-window n2 crystals s=.70–.95 fail. No
  universal E₂ upper bound proved.
* Pod S: no proof and no counterexample for collision or entropy gap; new
  structural results/obstructions only (below); S+N copositive formulation
  literal maximization unbounded/trivial, no valid certificate.
* Pod A: no proof and no counterexample; positive proof fragments only
  (exact n1 global support; Delsarte LP bounds too weak; nonlinear CE lower
  bound positive at hyperplane but not uniformly positive).

---

## 2. Critical Phase-10 audits / corrections

### Pod E derivative-shape corrections (qualified, not proofs)
* **Fixed-p vs envelope:** for fixed p, m_p(s)=Σ_{a=0}^n c_a s^a, c_a≥0:
  `E_q[a]=s m_p'/m_p`, `E_q[a²]=E_q[a]+s²m_p''/m_p (=E²+Var)` verified
  residuals ≤1.4e-17. But for envelope m_n=min_p m_p only first derivative
  survives: `s m_n'/m_n=E_q[a]`; the total second derivative includes p'(s)
  response and is NOT E2−E² (at p* s=.6 Var_p(a)=.446779, E2=.597992 while
  branch D_t² ln m_n≈−1.725). Exact rational n1 BranchA confirms total
  envelope formula gives −7200/316231≈−.022199 (impossible) vs actual E2
  720/3131=.229958. Earlier brief suggestion using total m_n'' invalid.
* **log m_n numerically CONCAVE in t=ln s** on window (opposite fixed-p
  log-convexity): n1 exact D_t²ln m1=−736020/9803161≈−.07508 at s=.6;
  n2 −1.602,−.788,−1.007,−.738,−1.749,−.390,−.024 at s=.56,.58,.60,.625,
  .65,.70,.80; n3 −3.003,−1.725,−2.662,−.891 at .58,.60,.62,.625.
  Explicitly a **numerical observation, not theorem**; even if proved gives
  only slope ordering/lower bounds, not an upper bound/entropy proof.
* PZ/two-moment table (28 window rows +6 outside crystals): PZ passes28/28,
  LP passes28/28, trivial fails11/28; tightest PZ margin +.0422337 at n3 S62
  (H×H+.043861,S65+.049895,H+.053376,p*+.053381); min E₂ deficit +.160019
  at p*. Outside crystals s=.70 PZ margin −.058321 etc. No universal E2 proof.

### Pod S structural results / S+N issue
* Allowed Fourier lines n=3: exactly 8 projective lines, 0 projective planes
  ⇒ uniform subgroup-code minimizers are exactly 56 affine hyperplane cosets
  (support49, H=ln49, collision=1/49 equality). Mixtures span ≤55-dim
  subpolytope of 218-dim face; p_H isolated under single swaps: 49×294=
  14406 supports tested, 0 feasible nonnegative solutions. Max-atom LP n3:
  max p0=θ^-3=.02738429342 at support125 vertex, H=4.5090215,
  collision=.0128224<target, H>floor; so atom cap alone insufficient
  (naive p≤1/49 false; analytic p≤θ^{-n} tight).
* **n=2 max-atom entropy bound (new positive finite result):** LP M1=
  .0908519722822264 (HiGHS optimal, LP tolerance only) ⇒ entropy minimized
  by fill k=11 atoms at M1 + remainder r=.0006283048955 gives
  **H≥2.40164893935>L2=2lnθ=2.39852377516** (margin+.00312516). But target
  (17/16)L2=2.5484315111 still not reached (gap−.1467826); finite n=2,u1 only;
  no uniform c>0/all-n/window proof; no exact rational dual cert. Own numeric
  check matches; does not prove TRMI(β) or resolve entropy gap.
* **S+N audit warning:** literal max-c formulation bᵀMb=−c is
  unbounded/trivial (M=−λbbᵀ,S=0,N=−I+λ11ᵀ); lead `copos_attempt.py` also
  raised CLARABEL error before fallback. Pod S w5 audit PASS records this in
  discrepancies and computes minimal feasible c (SCS target/0.09 infeasible;
  ~0.09095 feasible); therefore no valid copositive certificate beyond known
  max-atom θ^-2=.09085; no proof/counterexample. "PASS" = audit completed.

### Pod A algebraic contributions
* No proof and no counterexample (w1..w5 READMEs/status/phase10_results).
  n1 exact global support S={0,1,2,3,5}, m1=(1+s−s²)/(5−s−s²), p formulas
  verified rational examples; u1 face subgroup enumeration 8 allowed lines/
  0 planes matching Pod S.
* Tensor Delsarte LP bounds: n2 norm²≤.0908519722822 (floor .07467970837,
  fails), n3 norm²≤.0273842934215 (floor1/49=.02040816, fails); entropy
  bounds only L_n; LP numeric, too weak.
* **New nonlinear conditional-entropy lower bound (w3):** both marginals of
  q equal p (rowsum max dev 6.94e-18 at hyperplane); identity H−L_n =
  H(Y|X)−nΛln(1/s); Gibbs coupling gives H−L_n ≥ Σ_x p_x h(p_x/m_n) −
  nΛln(1/s). At u1 hyperplane n3 RHS=+.11745586174 (actual gap .29403464),
  positive; renyi monotonicity family obstruction and α∞ max-atom only
  L_n bound recorded. **No uniform positive lower bound over all n/window
  global minimizers proved**; pointwise positive is not an all-n proof;
  no counterexample. w4 search 25 configs no counterexample; w5 key checks
  PSD/Wp/H exact numeric consistent.
* No new Θ bound/cert; corridor unchanged.

---

## 3. Carried exact α(Q_H²)=21 (Phase 9, unchanged)

Phase9 own audit (record/outputs in phase9 baseline; copied scripts):
own binary a0 normalized MILP **kInfeasible 430.40s nodes16511 has_x false**
(own cuts6763, own cliques1379, own Aut294); own max_a MILP **kOptimal
60.88s max_a3**; own m0≥3 MILP **Infeasible**⇒entries≤2; own W-orbit counts
1/10/198 + fixedW a1-3 kInfeasible; lower21-set carried verified ⇒
**α(Q_H²)=21 exact, α(G′)=20 finite consequence**. All known90 lifts UNSAT
carried. No Phase-9/10 counterexample. Finite only; no promotion to Θ.
Entropy/weakTRMI Phase10 no proof/counterexample; no complete proof.

---

## 4. Files / receipts

```
c7-v-w1/
├── README.md, README_phase9_baseline.md, submission.md,
│   submission_phase9_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase10.py, audit_phase10_claims.py,
│           audit_entropy_floor_phase10.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried phase9
│           audit scripts)
└── outputs/ selftest_phase10.json/txt, phase10_claim_audit.json/txt,
    entropy_floor_phase10_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase9_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict asymptotic bound. Entropy gap,
positive uniform weak-TRMI β, and PZ second-moment condition remain UNPROVED;
no certified counterexample in Phase 10; new Pod S n2 max-atom bound
H≥2.40165>L2 is finite/numeric and below 17/16 target; Pod A CE bound
pointwise positive only. Fixed-p/envelope second-derivative and logm-shape
corrections recorded (latter numerical not theorem); S+N literal max
unbounded flagged. Carried **α(Q_H²)=21 exact** valid; corridor unchanged.

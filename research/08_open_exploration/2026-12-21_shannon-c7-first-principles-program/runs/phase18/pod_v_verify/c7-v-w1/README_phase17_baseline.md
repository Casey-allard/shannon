# c7-v-w1 — Phase-17 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 17 (goal round 16),
shared task-122, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase17/pod_v_verify/c7-v-w1/`; phase0–16 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase16_baseline.md`, `submission_phase16_baseline.md`;
phase16 hash baseline `outputs/phase16_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-17 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**R_J induction claims — new valid intermediate bound, but NO uniform /
induction proof established; all tested points positive.**
* New intermediate `R_J:=Σ_i −ln(E C_i)−nΛln(1/s)`. Per-level Jensen
  `−ln(E C_i)≤E[−ln C_i]` (`−ln` convex) gives valid hierarchy
  **R_J≤R2≤R_φ≤H−L** (and R_rep≤R2). Own audit recomputes R_J from own
  Phase14 E C_i and own Phase16 R2/R_rep (`scripts/audit_induction_phase17.py`
  → `outputs/induction_phase17_audit.json`):
  | point | E C_i | R_J | R2 | R_φ |
  |---|---|---:|---:|---:|
  | p1 n1 u1 | [.709737] | +.20499990 | .26396303 | .32795693 |
  | p2 n2 u1 | [.739722,.850667] | +.23469653 | .31146875 | .43168535 |
  | p1² n2 u1 | [.709737,.709737] | +.40999981 | .52792605 | .65591386 |
  | p1³ n3 u1 | [.709737]×3 | +.61499971 | .79188908 | .98387080 |
  | p1⊗p2 n3 u1 | [.709737,.739722,.850667] | +.43969643 | .57543177 | .75964228 |
  | H n3 u1 | [.587847,1,1] | **+.08125121** | .08125121 | .15249066 |
  | H n3 s=.6 | [.533161,1,1] | +.16662106 | .16662106 | .19729846 |
  | uniform n1/n2/n3 | [.362994]×n | +.70359941/+1.40719882/+2.11079823 | same | .73993289/+1.47986578/+2.21979867 |
  R_J≤R2 holds all own rows; R_J not ordered vs R_rep (p2 R_J .23469653<
  R_rep .25355816; p* R_J .25273393>R_rep .22822529). Pod E w2 search 53
  points: any_R_J≤0 false, min **+.0812512111 at H u1**; any R2/Rφ/R_rep≤0
  false; all_RJ_le_R2 true; lead pilot values reproduced. Pod E w3/w4 agree.
* **No induction/coordinate-chain proof.** Per-level margins
  `δ_i=−ln(E C_i)−p_i ln(1/s)` are **negative** at H u1 levels i=1,2
  (−.150012 each; only δ_0=+.381276), at H s=.6 similarly, and at S62/S65
  level i=2 (−.00838/−.01279). Pointwise/single-step positivity and
  per-coordinate lower bounds fail. Slicing induction/prefix potential
  formulated but cumulative surplus unproved; no KKT/global potential found;
  no uniform Λ lower bound. Thus **no proof of R_J≥c n, R2≥c n, Rφ≥c n,
  R_rep≥c n**; all positivity is tested/empirical only; no negative R_J,
  R2, Rφ, R_rep counterexample found. Target allocation: at H all positive
  surplus from level1, later deterministic levels pay energy with zero
  entropy; requires cross-coordinate/prefix structure.
* **R_full candidate (w1) exploratory only:** full-row-collision quantity
  `−ln E[Σ_yK_x(y)²]−target` equals R_rep at n1/powers/H/uniform but differs
  at p2 etc (candidate formula not E[Z]); w1 tested R_full≤R2 on all rows
  (no violations, no negative), but notes inequality not guaranteed and
  R_full is not an established lower bound without further proof. It does
  not replace R_rep (actual sequential E Z) or R2/Rφ.

**n6 non-product optimization — no lower point/counterexample; H×H remains
best known; no global proof.**
* Pod S w3 exact sparse evaluations (u1, n6):
  - H×H baseline Rφ=**.304981325907**, R2=**.162502422177**, target
    .900074094011, support2401.
  - 0.5 H×H + 0.5 (H_g⊗H_h), g=h=(1,0,0) or (1,1,1): Rφ=**1.20124595**,
    R2=**1.02918985**.
  - 0.5 H×H + 0.5 (H_dir124⊗H_dir124): Rφ=**1.08657318**,
    R2=**.91678990**.
  All above baseline; none Rφ≤0/R2≤0; sample not exhaustive; no bound.
* Pod S w2 H×H vs Q×H (Q direction(1,2,4)): t=.1 Rφ=.570841594,R2=.353864347;
  t=.5 Rφ=.955649959,R2=.781305696; t=.5 Q×Q Rφ=1.086573181,R2=.916789898;
  endpoints H×H (.304981326/.162502422); all above baseline.
* Pod S w4 structure: H×H is vertex; affine/tangent dim `7^6−5^6=102024`,
  W6 rank15625, support2401, outside115248; product tangent dim436,
  non-product complement101588. Explicit non-product feasible p_outer
  uniform on H6=ker(1,2,3,1,2,3) (support16807) with constant W6p via equal
  coset weights. **Rφ first variation along generic non-product feasible
  directions is +∞**, not negative: levels i=1,2,4,5 deterministic at H×H
  (C_i=1); outside mass makes C_i=1−a_i t+O(t²) and
  φ(1−ε)~(ε/2)ln(2/ε), derivative (a_i/2)ln(1/t)→+∞; no finite derivative/
  Hessian at H×H. R2: deterministic levels give nonnegative −C_i′(0);
  non-deterministic levels i=0,3 open; full n6 Hessian not computed
  (117649 states, non-C² boundary); product uniform ray slopes positive
  (~19.616 Rφ/~5.122 R2 by additivity). No descending first-order
  nonproduct direction found; **no global/local proof/counterexample**;
  H×H remains best known Rφ/R2 point. (W5 audit not complete at snapshot;
  own audit relies on reported exact enumerations + structural reasoning.)

**Carried (unchanged):** Phase15 support-size bound `H(Y|X)≥E[L(a)]`
refuted at exact global H×H n6 (EL=2.196964795>EH=1.488143365;
Sgap=1.296891>actual gap .588069); Sgap empirical only. m4 Q_H² best
verified product225; no code≥226; **225≤α(Q_H²)≤299** (θ²=299.548039152,
θ′=θ no Schrijver improvement; rowfibre LP321.5625/MILP dual320 weaker);
no α≥260/290/300 or θ-tightness proof. α(Q_H²)=21 exact; Phase13 m4 exact
α:1123=15,0123=14,1122=14,1113=15,1112=15; deg68(0112)∈{14,15}; nontight
0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2 B&B LB1/16 invalid/
correct LB0 (Phase11 lower .0908519569864053 valid separately); CE/Fourier
refutations carried; no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase16_baseline.md, submission.md,
│   submission_phase16_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase17.py, audit_phase17_claims.py,
│           audit_induction_phase17.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase17.json/txt, phase17_claim_audit.json/txt,
    induction_phase17_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase16_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. R_J new valid intermediate
(Jensen per level) ≤R2≤Rφ≤H−L; all tested positive (min R_J=.08125121 at H
u1), no negative; no uniform/induction proof (negative per-level δ_i at H
i=1,2 and S62/S65 i=2; slicing/prefix potential unproved). n6 nonproduct
mixtures above H×H baseline Rφ=.30498133/R2=.16250242, none ≤0; H×H vertex
and Rφ +∞ barrier along tested directions; R2 nondeterministic-level sign
open; no n6 Hessian/global proof. Support bound refuted carried; m4 Q_H²
best225/225≤α≤299 carried; α(Q_H²)=21 and Phase13 exact closures carried;
α(C7⁴)=108 never upper; corridor unchanged.

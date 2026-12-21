# c7-v-w1 — Phase-19 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 19 (goal round 18),
shared task-128, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase19/pod_v_verify/c7-v-w1/`; phase0–18 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase18_baseline.md`, `submission_phase18_baseline.md`;
phase18 hash baseline `outputs/phase18_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-19 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**Bellman contraction — V≡1 uniform contraction is FALSE at positive-probability
prefixes; no state-dependent V/ρ certificate or proof found; no counterexample
to R_rep/R_full.**

* Target convention: `rho3=exp(−3Λ_n ln(1/s)−3c)` with c=.027083737029551
  (H margin). Own independent checks (`scripts/audit_bellman_poly_phase19.py`
  → `outputs/bellman_poly_phase19_audit.json`) from own Phase14/18 values:
  - H n3 u1: Λ=.254749321037, target=.450037047006, rho3=**.587847182779**;
    root three-step M0=C_full(H)=**.587847182779**, ratio=1 exactly
    (V=1 saturates at H; all prefixes of H/H×H ratio1).
  - p1 n1 u1: Λ=.234113180614, rho3=**.609672894707**; max row collision
    C over positive-prob prefix =**1.0** (own Phase14 C_max=1), ratio
    **1.640223812936**. For p1³/p1⁴/p1⁶, product paths with deterministic
    rows (future x_i=5) have three-step multiplier 1 > rho3; positive
    probability => **V=1 uniform contraction fails already on the p1 family**
    (root averages can pass while intermediate prefixes fail).
  - Pod E w2 (11 points): max_M_ratio_overall=**1.640223812936**; V=1 fails
    at p1³ (1.6402), p1⊗p2 (1.3587), p2 (1.1521), p* s=.6 (1.3230),
    S20 s=.6 (1.1740), S62 s=.6 (1.4036), S65 s=.6 (1.4187);
    path-product ratios likewise; H u1/Hdef/H×H ratios ≤1 (H×H=1).
    Pod E w3/w4 agree: p1^4 prefix i=1 and p1^6 prefix i=3 M_A=M_B=1>
    rho3=.609673; no uniform pointwise V=1.
* **Operator distinction (audit correction):** A-operator
  `T_A V=E[C_{i+1}C_{i+2}C_{i+3}V|π]` iterated gives
  `E_q[∏C_i]=E_q[Z]≤ρ^n`, so it controls **R_rep** (valid, ≤R2≤H−L), NOT
  `C_full`/R_full. To control `C_full=E_q[∏q_i(Y_i)]` use B-operator with
  path probabilities `q_j(Y_j)`. The brief's statement "iterating C_j over
  triples gives C_full≤ρ^n ⇒ R_full≥cn" is misattributed; it gives the
  R_rep route (still sufficient if proven), while B is the R_full route.
  Root values differ at p2/p1⊗p2/S62/S65/p*/S20 (Phase16 data).
* **No shortcut via arbitrary V:** canonical `W_A= E[remaining product of C]`
  and `W_B=E[remaining product of path probabilities]` are eigenvalue-1
  fixed points (`T_A W_A=W_A`, `T_B W_B=W_B`); scaled by ρ^{remaining} they
  give contraction with equality. A normalized super-solution with
  terminal≥1 and root≤1 is equivalent to the desired bound. No explicit
  V/ρ or Bellman LP/SOS solution was produced; no proof of uniform c>0.
  V=1 failure is **not** a counterexample to R_rep/R_full; both remain valid
  and positive at tested points.

**Polynomial/SOS/tangent claims — tangent bound valid; NO SOS/moment SDP
certificate exists; sampled Q≥0 only, no proof/counterexample.**
* Tangent inequality: `ln C≤ln C0+C/C0−1` gives
  **Q_{C0}(p)=1−ln C0−C_full(p)/C0−target(p) ≤ R_full(p)** for any C0>0,
  equality at C0=C_full(p). Own H checks: C_full=.587847183,target=.450037047;
  Q at C0=1 = **−.037884229785** (matches R1/1−C failure); Q at
  C0=C_full = +.081251211089 = R_full. Multiplying by m² on P3 gives
  `Q_correct=m²(1−lnC0)−(m²/C0)B−m ln(1/s)S_a`; the displayed assignment
  formula had a normalization typo (extra m²/C0 on B, T/m) flagged by Pod S
  w4/w3; exact formula used. Q_{C0} is cubic in p.
* Pod S w2 README explicit: **no SOS/moment SDP certificate obtained; no
  explicit PSD matrices, no SDP objective/gap, no proof.** It only evaluates
  Q on 39 sampled P3 points: best minimax C0=.588, min tangent lower bound
  **.08125117731055** at H; 30 random vertices C_full∈[.2982,.3570],
  R_full∈[.4514,.5757], all tangent margins positive; mixtures positive.
  Dense degree-2 Gram in 343 variables would have 59,340 monomials before
  affine elimination; not built. Negative Q at C0=1 or at other C0 does not
  refute R_full (only weaker tangent bound).
* Pod S w1/w3 numerical Q scans: n3 vertices/mixtures/coset lines no
  negative at C0=C_H or best common C0; known interval intersection
  `[0.402908845676,0.4058243663...]` (H lower endpoint, p_outer upper; H×H
  positive at C0_H), best single C0**=.404881769889**, minimum sampled Q
  **.00222476113348**; sample-only, **no branch-and-bound/global certificate,
  no SOS, no proof**. Pod S w5 tangent audit confirms Q≤R_full, Q at C0=1
  negative at H, Q at C0=C_full equality, max Q−Rfull on grid ≤0; no
  discrepancy.
* No polynomial identity/SOS/PSD/dual certificate in audited materials;
  no exact rational positivity proof; no R_full/R_J/R2 negative
  counterexample.

**Carried (unchanged):** R_full valid ≤H−L (Phase18; not ordered vs R2 in
general; Phase17/18 abstract-joint witnesses corrected/retracted); R_J≤R2≤
Rφ≤H−L valid; all sampled positive min H R_J=R_full=.0812512111; no
uniform/induction/global proof. Support-size `H(Y|X)≥E L(a)` refuted at
global H×H n6 (EL=2.196964795>EH=1.488143365; Sgap=1.296890701>gap .588069271),
empirical only. m4 Q_H² best verified product225; no code≥226;
**225≤α(Q_H²)≤299** (θ²=299.548039152, θ′=θ no Schrijver improvement;
rowfibre LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness
proof. α(Q_H²)=21 exact; Phase13 m4 exact α:1123=15,0123=14,1122=14,
1113=15,1112=15; deg68(0112)∈{14,15}; nontight0113=14,0012=10. α(C7⁴)=108
never upper; Phase12 n2 B&B LB1/16 invalid/correct LB0 (Phase11 lower
.0908519569864053 valid separately); CE/Fourier refutations carried; no new
Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase18_baseline.md, submission.md,
│   submission_phase18_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase19.py, audit_phase19_claims.py,
│           audit_bellman_poly_phase19.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase19.json/txt, phase19_claim_audit.json/txt,
    bellman_poly_phase19_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase18_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Bellman V=1 pointwise
contraction false at positive-prob p1 prefixes (max ratio1.640224; H
saturates1); A-operator controls R_rep/E[Z], B-path-probability operator
controls R_full/C_full; canonical potentials eigenvalue1, Bellman
super-solution equivalent to target; no V/ρ proof/certificate. Tangent
Q_C0≤R_full valid; Q at C0=1 H −.037884, at C0=C_full equality +.08125121;
NO SOS/moment PSD certificate obtained (Pod S w2 numeric sample only);
sampled Q positive, min tangent .08125117731 at C0=.588; best common
C0=.40488177 minQ .00222476 sample-only, no global proof. No R_full/R_J/R2
counterexample. Support bound refuted carried; m4 Q_H² best225/225≤α≤299
carried; α(Q_H²)=21 and Phase13 exact closures carried; α(C7⁴)=108 never
upper; corridor unchanged.

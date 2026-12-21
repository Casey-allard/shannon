# c7-v-w1 — Phase-22 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 22 (goal round 21),
shared task-136, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase22/pod_v_verify/c7-v-w1/`; phase0–21 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase21_baseline.md`, `submission_phase21_baseline.md`;
phase21 hash baseline `outputs/phase21_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-22 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**R_J — still positive on every tested point; no negative or below-H
counterexample; NO uniform proof; variance/second-moment lower bound for
R_J claimed by w3 is FALSE (K2 bounds R2, not R_J).**
* Own R_J audit (`scripts/audit_rj_q_phase22.py` →
  `outputs/rj_q_phase22_audit.json`) recomputes from own Phase14 E C_i:
  p1 +.20499990, p2 +.23469653, p1² +.40999981, p1³ +.61499971, p1⊗p2
  +.43969643, H u1 **+.08125121**, H s=.6 +.16662106, uniform n1/n2/n3
  +.70359941/+1.40719882/+2.11079823, H×H .16250242. Min H .0812512111;
  no negative/below-H.
* Wider searches: Pod E w2 **449 points** any_R_J≤0 false, below_H false,
  min H .0812512111; min by n: n2 .1921703 (s=.6), n3 .0812512 H, n6
  .5149663 (nonproduct λ=.8). Pod E w1 SLSQP n2 found +.09461820 at
  SLSQP11 (<p2 .2347 but >H; per n .04731>H per n .02708), n3 min H;
  products H×H .16250242, H³ .24375363, p1⁴ .81999961, p2² .46939306,
  S20² .38677742, p2³ .70408959, p1⁵ 1.02499952, p1⁶ 1.22999942,
  p1²⊗p2 .64469634, p1²⊗p2² .87939287, H⊗p1 .28625111,H⊗p2 .31594779;
  min per n H .02708374. Pod E w5 PTC PASS: independent evaluator matches
  pilot within3e-6; no negative R_J.
* **Taylor/moment bounds — critical correction:** with `z_i=1−E C_i`,
  `−ln(E C_i)=Σ_k z_i^k/k`, so truncated mean-series
  `J_K=Σ_iΣ_{k≤K}z_i^k/k−target ≤ R_J` is valid; K1 (=R1, linear)
  fails at H and H×H: **−.037884229785 / −.075768459570**. K2 mean
  (`B2=Σ_i(z_i+z_i²/2)−target`) is positive on all 16 w4-tested rows,
  min H **+.0470507426**, then H×H .094101485, Hdef .113497399,
  p1 .194528442, p2 .226114669, p* .249404615, S62 .204982353; own values
  confirm B2≤R_J all own rows (e.g. p1 .194528≤.2049999; H .047051≤.081251)
  and B2>0 all. Higher mean truncations approach R_J (H K3 .070388,
  K4 .077602, tail .03420). **But `K2=B2+½ΣVar(C_i)` is a lower bound on
  R2=ΣE[−ln C_i]−target only, NOT on R_J in general.** Its variance terms
  use `E[(1−C)^2]=Var+z²`, valid for `R2`, while R_J uses only means.
  Own check from w4 moments: K2 exceeds R_J at **12/16 rows**, e.g.
  p1 K2 .22021687>R_J .20499990; p2 .26564849>.23469653; p1³
  .66065062>.61499971; S62 .25064383>.21074461; p* .30160893>.25273391;
  p1⊗p2 .48586537>.43969643; S20 .22788256>.19338871. K2≤R2 holds all
  rows; K2≤R_J only H/Hdef/uniform/H×H where Var=0. w5/w4 explicitly
  flag w3's `K2≤R_J` claim false. **No proof B2>0 uniformly; needs uniform
  lower bound on E C_i/means or higher moments/KKT; variance terms do not
  prove R_J.** No negative R_J/B2/K2 counterexample found.
* **Q tangent cubic/certificate:** `Q_C0=1−ln C0−C_full/C0−target ≤ R_full`
  valid. Tested normalized Q>0; min H **.002224761133**; p_outer n6
  .002224811229 (slightly above H), H×H .150591719, uniform3 .856718409,
  p1⊗p2 .463269207, p1³ .607570697. Pod S w1 P3 multistart: 134 LP
  vertices min L=H .00222473747 (support49; max .5569),100 mixtures min H,
  H-ray min .00242973; best valid SLSQP near H .002224737436 has
  p_min=−1.12e−13 negative (numeric, not counterexample); raw SLSQP
  diverged to −7e31 filtered invalid; negative_found false. Pod S w3
  extreme faces: 8 hyperplanes/coset family min H .002224761, n6 products
  .150591719, random LP vertices min .40565, reweighted min .38060, 200
  low-point mixtures min .0562974 all above H, known H/p_outer; **no Q<0
  or below-H point found**. Pod S w2 hyperplane lines: 19,608 projective
  lines,29 signed-perm orbits,8 allowed; all 8 patterns C_full>0,R_full>0,
  L_C0* positive; min p_outer K=(1,2,3,1,2,3) L .002224811/R_full
  2.184750498; max L .455370 pattern product line; ray H×H→p_outer
  R_full .1625→2.1848 all positive, L positive; 780 products all positive.
  Pod S w4 8 line patterns exact, p_outer ties H at C0*, no negative.
* **Phase-21 Handelman carried correction:** full586 degree≤3 orbit-sum
  sampled LP was numerically infeasible with rounded Farkas separator
  (q·y=−.00122398<0,min Aᵀy=+1.184e−9), but Phase-21 synthesis confirms
  float error bounds ε_q≈1.13e−5, ε_A≈1.09e−11,||y||₁≈108 comparable to
  the two strict margins, so signs are **not rigorously preserved**; it is
  only a strong numerical obstruction at sampled points. No exact/invariant
  pointwise proof, no global Q≥0 proof, no Q<0 counterexample. Restricted
  41-variable LP used sample points not in P3 (p≥0 failed) ⇒ not evidence;
  lead 300-point run solver Unknown/timeout without verified dual. No
  SOS/Handelman/dual certificate exists.

**Carried (unchanged):** R_full valid ≤H−L (full-row Rényi-2+Jensen; not
ordered vs R2 generally); R_J≤R2≤Rφ≤H−L valid; R_rep≤R2 valid. Corrected
Phase-20 mixture `0.8H×H+0.2H2×H2`: C_full=.199885639488,
R_full=.403201620267, per n .067200270>c_H; prior .11489899/.01914983
retracted. Bellman V≡1 fails p1 positive-prob prefixes; finite-DAG harmonic
potential equivalence only; current E w1 harmonic roots≤1 at c_H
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
├── README.md, README_phase21_baseline.md, submission.md,
│   submission_phase21_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase22.py, audit_phase22_claims.py,
│           audit_rj_q_phase22.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase22.json/txt, phase22_claim_audit.json/txt,
    rj_q_phase22_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase21_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. R_J positive on all
tested (min H .0812512111); wider449pts no negative/below-H; w1 n2 SLSQP
+.094618 still above H; products positive. Mean Taylor R1 fails H/H×H;
valid B2 positive min H .04705074,B2≤R_J; K2 with variance bounds R2 only
and exceeds R_J at12/16 rows — claim K2≤R_J false; no uniform proof B2/R_J
positivity. Q tangent positive all tested min H .002224761; p_outer
.002224811; P3/extreme/hyperplane/products no Q<0/below-H; near-H SLSQP
negative p−1.1e−13 numeric invalid; Handelman numeric infeasible not exact
cert (float margins comparable) no SOS/dual/global proof. No counterexample.
Bellman/Rfull/Rrep carried corrected; support bound refuted; m4 Q_H²
best225/225≤α≤299 carried; α(Q_H²)=21,Phase13 closures carried; α(C7⁴)=108
never upper; corridor unchanged.

# c7-v-w1 — Phase-16 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 16 (goal round 15),
shared task-119, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase16/pod_v_verify/c7-v-w1/`; phase0–15 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase15_baseline.md`, `submission_phase15_baseline.md`;
phase15 hash baseline `outputs/phase15_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-16 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**Jensen collapse R_rep and R_phi optimization — tested-positive only,
unproved uniformly; proposed E[Z] identity FALSE.**
* Definition verified: `Z=∏_i C_i(x,Y_<i)` under q, `C_i=Σ q_i²`;
  `R_rep=−ln E_q[Z]−nΛln(1/s)`. By Jensen
  `E_q[−ln Z]≥−ln E_q[Z]`, so **R_rep≤R2≤R_φ≤H−L** (and target same);
  derivations valid. Own prefix-DP audit (`scripts/audit_rrep_phase16.py` →
  `outputs/rrep_phase16_audit.json`) reproduces all pilot values.
* **Proposed identity `E_q[Z]=m^{-2}Σ_{x,y}p_xp_y²W_xy²` is FALSE in
  general.** Own independent values:
  - p2 n2: actual E_q[Z]=**.617499500040**, candidate=**.612973524595**,
    candidate−actual=**−.004525975445** (~0.74%); identity FAILS.
  - p1⊗p2 n3: actual=.438262417582, candidate=.435050164065,
    diff=−.003212253517; identity FAILS.
  - holds: p1 n1 (.709737283274), p1² n2 (.503727011270), p1³ n3
    (.357513840491), H u1 (.587847182779), H s=.6 (.533160637932),
    uniform n1/n2/n3 (.362993940750/.131764601021/.047829751776),
    H×H by factorization. Candidate equals `E_q[Σ_y K_x(y)²]` (full-row
    collision), not `E_q[∏_i C_i]` (product of sequential conditional
    collisions); hence at failures candidate<actual and
    `−ln(candidate)−target` overestimates R_rep and is not a valid substitute.
  - Pod E w2: identity fails 43/51 tested points; holds only p1,p1²,p1³,
    uniform n1–3, H u1, Hdef s=.6 (8); all observed failures actual>candidate.
    Pod E w4 fails 11/22 rows; w5 PTC independently confirms p2 failure.
* **Actual R_rep positive at every tested point; no R_rep≤0 found:**
  | point | E Z | R_rep | R2 | R2−R_rep |
  |---|---:|---:|---:|---:|
  | p1 n1 u1 | .709737283 | +.20499990 | .26396303 | .05896312 |
  | p2 n2 u1 | .617499500 | +.25355816 | .31146875 | .05791058 |
  | p1² n2 u1 | .503727011 | +.40999981 | .52792605 | .11792625 |
  | p1³ n3 u1 | .357513840 | +.61499971 | .79188908 | .17688937 |
  | p1⊗p2 n3 u1 | .438262418 | +.45855807 | .57543177 | .11687371 |
  | H n3 u1 | .587847183 | **+.08125121** | .08125121 | 0 |
  | H n3 s=.6 | .533160638 | +.16662106 | .16662106 | 0 |
  | uniform n1 | .362993941 | +.70359941 | .70359941 | 0 |
  | uniform n2 | .131764601 | +1.40719882 | 1.40719882 | 0 |
  | uniform n3 | .047829752 | +2.11079823 | 2.11079823 | 0 |
  | H×H n6 u1 | .345564310 | +.16250242 | .16250242 | 0 |
  H×H R_rep=2R_rep(H) exactly by tensor factorization; H³ .24375363,
  H⁴ .32500484, p1⁴ .81999961, p2² .50711632 etc additive. Min known R_rep
  **+.0812512111 at H u1** (per-n c=.02708374); Pod E w2 51 points
  any_R_rep_le_0 false; w4 22 rows no negative; w1/w5 product scales positive.
  No uniform proof of R_rep≥c n (or R2/Rφ) found; no certified-global
  counterexample. If uniform R_rep≥c n>0 were proved, R2≥R_rep and
  H−L≥R2 ⇒ conditional Θ<θ via Phase-7; remains unproved.
* **R_phi optimization/search:** Pod S best_Rphi remains H n3 u1
  **+.152490662954** and best_R2 H **+.081251211089**; 80 random u1 face/LP
  vertices R_phi ≥.85 (>H), 134 mixtures best H, n2 120 samples best R_phi
  .47951126/R2 .37948578, 8-hyperplane mixtures best Rphi1.177788, SLSQP on
  face converges to H (.152490663, R2 .0812512111), local convex perturbations
  increase both. No R_phi≤0 found; no lower minimum than H; no global proof
  (only tested directions; n6 nullspace not exhausted). R2/R_phi are valid
  lower bounds on true gap and remain positive on tested points; H×H
  R_phi=.304981326, R2=.162502422; no counterexample to true gap/TRMI.
* **Support-size bound carried retracted (Phase15):** H(Y|X)≥E[L(a)] false
  at exact global H×H n6 (EL2.196965>EH1.488143); Sgap empirical only; no
  uniform Λ lower bound; no new support/simple bound in Phase16.
* **m4 Q_H² codes carried unchanged (no Phase16 new claim):** best verified
  product225; no code≥226; `225≤α(Q_H²)≤299` (θ²=299.548039152, θ′=θ no
  Schrijver improvement; rowfibre LP321.5625/MILP dual320 weaker); no
  α≥260/290/300 claim; no θ-tightness proof. `α(Q_H²)=21` exact carried;
  Phase13 m4 exact α closures valid; no108 use.

---

## 2. Audit details / receipts

`scripts/audit_rrep_phase16.py` computes actual E[Z] by prefix DP over
every x,y path under K_x(y)=p_yW_xy/m, C_i=Σq_i²; candidate row collision
`Σ_x p_xΣ_yK_x(y)²`; R2=ΣE[−ln C_i]−target; R_rep=−ln EZ−target. Own values
match lead pilot and Pod E w5/w3: p1 EZ .7097372833, candidate .7097372833,
Rrep .20499990,R2 .26396303; p2 EZ .6174995000,cand .6129735246,
Rrep .25355816,R2 .31146875,Jgap .05791058; H EZ .5878471828,Rrep=.08125121
=R2; H×H .3455643103,Rrep .1625024222; uniform .3629939408/.1317646010/
.0478297518,Rrep .7035994108/1.4071988216/2.1107982324=R2.
Jensen R_rep≤R2 holds all rows; R2≤R_phi holds (e.g. p1 .263963≤.327957;
p2 .311469≤.431685; H .081251≤.152491); R_phi≤H−L exact chain rule.
Pod E root PHASE16_RESULTS: identity false, R_rep positive all tested
(w2 51,w4 22,w1,w5), min H .08125121, no proof/no negative counterexample.
Pod V w4 audit_rrep.out agrees pilot; w2 191_rep_pilot; w5 independent check.
Pod S w5 audit PASS: H Rφ .152490662954,R2 .081251211089, chain residual
−1.7e−16, H×H additive, convex mixtures increase; no negative.
Carried Phase15 support-bound refutation (H×H n6 EL=2.196965>EH=1.488143,
Sgap=1.296891>gap=.588069) remains in force; no revival.

## 3. Carried corrections (never revert)

α(C7⁴)=108 NOT exact/never upper; authority108≤α≤112,Lean114. Phase13
m4 α: (1,1,2,3)=15,(0,1,2,3)=14,(1,1,2,2)=14,(1,1,1,3)=15,(1,1,1,2)=15;
deg68 (0,1,1,2)∈{14,15}; non-tight (0,1,1,3)=14,(0,0,1,2)=10. α(Q_H²)=21
exact finite. Phase12 n2 B&B LB1/16 invalid; correct LB0; Phase11 lower
.0908519569864053 valid separately; n2 global open. CE/Fourier refutations
carried; true entropy gap/weak TRMI/collision floors open/unrefuted; no new
Θ bound.

## 4. Files / receipts

```
c7-v-w1/
├── README.md, README_phase15_baseline.md, submission.md,
│   submission_phase15_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase16.py, audit_phase16_claims.py,
│           audit_rrep_phase16.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase16.json/txt, phase16_claim_audit.json/txt,
    rrep_phase16_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase15_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Proposed E[Z] identity
FALSE at p2/p1⊗p2 (candidate=full-row collision not sequential product);
actual R_rep positive at all tested points (min +.08125121 H u1), no R_rep≤0;
R_rep≤R2≤Rφ≤H−L valid, unproved uniformly; Rφ optimization best H
+.15249066, no negative/lower counterexample, no global proof. Support-size
bound retracted carried; m4 Q_H² best225,225≤α≤299, no θ-tightness proof;
α(Q_H²)=21 and Phase13 exact closures carried; α(C7⁴)=108 never upper;
corridor unchanged.

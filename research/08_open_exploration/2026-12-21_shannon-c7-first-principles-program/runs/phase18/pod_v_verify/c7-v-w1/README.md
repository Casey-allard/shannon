# c7-v-w1 — Phase-18 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 18 (goal round 17),
shared task-125, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase18/pod_v_verify/c7-v-w1/`; phase0–17 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase17_baseline.md`, `submission_phase17_baseline.md`;
phase17 hash baseline `outputs/phase17_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-18 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**R_full validity correction (Phase-17 synthesis; own derivation confirms).**
`C_full=Σ_x p_x C_x=E_q[Σ_y K_x(y)²]=m^{-2}Σ p_xp_y²W_xy²`,
`R_full=−ln C_full−nΛln(1/s)`. For each x, Rényi-2 gives
`H(K_x)≥−ln C_x`; averaging and Jensen `Σp_x(−ln C_x)≥−ln C_full` give
`H(Y|X)≥−ln C_full`, hence **R_full≤H−L is VALID**. R_full is NOT ordered
against R2 in general (abstract-joint witness in Pod E w5:
R_full=4.4394 > R2=.0173); the earlier Phase17 w3 claim that an
arbitrary-joint example refuted R_full validity had the sign reversed.
On all own/window pilot rows R_full≤R2 holds, but this is empirical, not a
general theorem. Our Phase-17 wording "R_full exploratory/not established"
is superseded by this validity result. R_full is not `R_rep` (actual
`−ln E[Z]−target`); they coincide only in special cases.

**Optimization over faces/vertices/mixtures/products/n6 — no negative or
below-H point found; all positivity remains EMPIRICAL/unproved.**
* Own independent values (`scripts/audit_rj_rfull_phase18.py` →
  `outputs/rj_rfull_phase18_audit.json`; recomputed from own Phase14 E C_i
  and own Phase16 C_full/R2/R_rep):
  | point | C_full | R_J | R_full | R2 | R_rep | R_φ | H−L |
  |---|---:|---:|---:|---:|---:|---:|---:|
  | p1 n1 u1 | .709737283 | +.20499990 | +.20499990 | .26396303 | .20499990 | .32795693 | .32837590 |
  | p2 n2 u1 | .612973525 | +.23469653 | **+.26091468** | .31146875 | .25355816 | .43168535 | .44801049 |
  | p1² n2 u1 | .503727011 | +.40999981 | +.40999981 | .52792605 | .40999981 | .65591386 | .65675179 |
  | p1³ n3 u1 | .357513840 | +.61499971 | +.61499971 | .79188908 | .61499971 | .98387080 | .98512769 |
  | p1⊗p2 n3 u1 | .435050164 | +.43969643 | **+.46591458** | .57543177 | .45855807 | .75964228 | .77638639 |
  | H n3 u1 | .587847183 | **+.08125121** | **+.08125121** | .08125121 | .08125121 | .15249066 | .29403464 |
  | H n3 s=.6 | .533160638 | +.16662106 | +.16662106 | .16662106 | .16662106 | .19729846 | .35907207 |
  | uniform n1 | .362993941 | +.70359941 | +.70359941 | .70359941 | .70359941 | .73993289 | .74664826 |
  | uniform n2 | .131764601 | +1.40719882 | +1.40719882 | 1.40719882 | 1.40719882 | 1.47986578 | 1.49329652 |
  | uniform n3 | .047829752 | +2.11079823 | +2.11079823 | 2.11079823 | 2.11079823 | 2.21979867 | 2.23994478 |
  | H×H n6 | .345564310 | +.16250242 | +.16250242 | .16250242 | .16250242 | .30498133 | .58806927 |
  Own rows: R_J≤R2 all, R_full≤R2 all, R_full≤H−L all, R_full>0 all;
  R_full>R_J at p2/p1⊗p2 (+.026218145 each), equal at H/powers/uniform/H×H.
  Pod E w5 independent PASS matches all pilot values within 3e-6; S62
  R_J .21074461,R_full .24157123; S65 .23244166/.25948500; p* .25273391/
  .23834819; S20 .19338871/.21028498; H×H both .16250242.
* Pod S w1 (n1/n2/n3): SLSQP from H/random/LP vertices/rays; best
  R_J=R_full=.0812512111 at H; random LP vertices RJ≥.47, Rfull≥.41;
  H→uniform slopes R_J +2.19117,R_full +1.18632; H→vertices slopes positive
  (min R_J +1.64067,R_full+1.04471); SLSQP tiny candidate R_J
  .081251211036 (≈5e-11 below H) has p_min=−2.0e−13 negative and is
  numerically H — **not a genuine counterexample**; no Hessian/global proof.
* Pod E w4 search 192 rows: 60 n2 LP vertices,25 n3 LP vertices,random
  mixtures, n4/n6 products; min_RJ_all=min_Rfull_all=H at t=0; any_RJ_le_zero
  [] and any_Rfull_le_zero []; no point below H (H .0812512111 min).
* Pod S w3: 12 n3 vertices min RJ .50921/Rfull .47428; 60 n3 mixtures min
  RJ .57580/Rfull .49898; coset lines return to H at endpoints; n2 local
  random vertices all >H; n6 saved R_J H×H .16250242, nonproduct mixtures
  .94445+ > baseline. Pod S w4 ray slopes finite positive; deterministic
  levels E C_i=1−a_i t give −ln(E C_i)≈a_i t finite positive for R_J/R_full
  (no φ +∞ barrier); p_outer n6 R_full=2.184750498,target1.858618357,
  >H×H; no negative first-order direction found.
* No uniform/analytical/induction proof of R_J≥c n or R_full≥c n obtained;
  H boundary deterministic rows C_i=1/ordinary Hessian unusable; no
  certified-global or local-minimum proof; no R_J≤0 or R_full≤0
  counterexample found. Hierarchy valid: R_J≤R2≤Rφ≤H−L, R_rep≤R2≤H−L,
  R_full≤H−L. (R_φ first variation +∞ along generic nonproduct n6
  directions remains carried from Phase17; R_J/R_full finite.)

**Carried:** support-size bound `H(Y|X)≥E L(a)` refuted at global H×H n6
(EL=2.196964795>EH=1.488143365; Sgap1.296890701>gap .588069271), Sgap
empirical only. m4 Q_H² best verified product225; no code≥226;
**225≤α(Q_H²)≤299** (θ²=299.548039152,θ′=θ no improvement; rowfibre
LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness proof.
α(Q_H²)=21 exact; Phase13 m4 exact α:1123=15,0123=14,1122=14,1113=15,
1112=15; deg68(0112)∈{14,15}; nontight0113=14,0012=10. α(C7⁴)=108 never
upper; Phase12 n2 B&B LB1/16 invalid/correct LB0 (Phase11 lower
.0908519569864053 valid separately); CE/Fourier refutations carried; no
new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase17_baseline.md, submission.md,
│   submission_phase17_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase18.py, audit_phase18_claims.py,
│           audit_rj_rfull_phase18.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase18.json/txt, phase18_claim_audit.json/txt,
    rj_rfull_phase18_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase17_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. R_full is a valid lower
bound R_full≤H−L (full-row Rényi-2+Jensen), not generally ordered vs R2;
own values match (p2 R_J+.23469653,R_full+.26091468; p1⊗p2 +.43969643/
+.46591458; both minima +.08125121 at H; H×H both +.16250242). Face/n1–n6
optimization found no R_J/R_full≤0 or below-H point; SLSQP 5e-11 lower is
numerical H with negative p; no global/local proof. R_J≤R2≤Rφ≤H−L valid;
no uniform c>0 or Λ lower bound proof. Support bound refuted carried; m4
Q_H² best225/225≤α≤299 carried; α(Q_H²)=21 and Phase13 exact closures
carried; α(C7⁴)=108 never upper; corridor unchanged.

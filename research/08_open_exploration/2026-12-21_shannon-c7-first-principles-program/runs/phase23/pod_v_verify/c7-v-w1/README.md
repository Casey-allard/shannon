# c7-v-w1 — Phase-23 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 23 (goal round 22),
shared task-139, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase23/pod_v_verify/c7-v-w1/`; phase0–22 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase22_baseline.md`, `submission_phase22_baseline.md`;
phase22 hash baseline `outputs/phase22_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-23 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**n=2 P2 exact/SOS claims: no exact polynomial/SOS/Gram/PSD/rational
certificate exists; sampled degree≤3 Handelman orbit-sum LP is numerically
infeasible only. No proof of positivity, no Q<0 counterexample.**
* P2 geometry (Pod S w4, independently checked in own audit
  `scripts/audit_n2_sos_rj_phase23.py` → `outputs/n2_sos_rj_phase23_audit.json`):
  N=49, rank W2=25, affine dim **24**, symmetry group order **392**;
  orbit counts degree0..3 **[1,1,10,73] = 85**, raw degree2 monomials 1225,
  degree3 20825 (match C(50,2),C(51,3)); w4 verified known p2/p1²/uniform
  membership (Wp residual ≤3.9e−16).
* **n2 Handelman degree≤3 orbit-sum evaluation LP** (w1): 85 columns
  (deg2 10 orbits/1225 raw, deg3 73/20825), M_train=300,M_test=120, rank12,
  sv_max24.6845,sv_min3.09e−18: HiGHS **infeasible status2**;
  Farkas dual min bᵀy=**−.1651191083<0**, min Aᵀy=−3.64e−17 (numeric zero),
  ||y||₂=17.1534, max uniform offset t=−.200826 (negative ⇒ no constant
  positive floor); no feasible c vector. **Numerically sampled
  infeasibility only; no exact rational/interval error certificate, no PSD/
  Gram/SOS matrix, no SDP objective/gap, no global dual; cannot certify
  Q≥0 or Q<0 globally.**
* **New independent finding: p2 is NOT the minimum of tangent Q_C0* or
  R_full on P2** (w4 sampled vertex below p2; w3's 300-vertex sample missed
  it; w5 baseline updated). Own regeneration with w4 seed 20261221
  (`outputs/p2_vertex_repro_audit.json`, p saved `outputs/p2_best_vertex.npy`):
  vertex t=65, support23, minp=0, max|Wp−M1|=1.25e−16 valid P2, has
  C_full=.57091727256, T=.33407956250, **R_full=.226431399003**,
  **Q_C0*=.159996678354 < p2 .161684456312**. Both positive.
  Own sequential n2 evaluator (`outputs/p2_vertex_entropy_audit.json`)
  reproduces p2 EC=[.73972228778,.85066665261],target .22851885826,
  R_J=.234696531457,B2=.226114669412; for vertex t=65:
  EC=[.63011779241,.85672463949],target .33407956250,
  **R_J=.282407661995, B2=.257748343816** — both above p2.
  So the lower Q comes from lower R_full, while R_J/B2 remain minimized at
  p2 among samples. No Q<0/R_full≤0 point; p2 not min Q/R_full; p2 still
  best known sampled R_J/B2.
* Other P2 Q searches: Pod S w3 300 LP vertices min Q .1814516 (supports
  23/24/25; minp0), 300 mixtures min .1955626 all above p2, SLSQP from p2/
  p1²/uniform stays, random feasible vertex starts descend only to ≥.184678;
  numerical FD Hessian of Q at p2 on dim24 has all eigenvalues negative
  (min −59.906, max −5.940) ⇒ nonconvex/boundary, no convexity proof.
  No Q<0 found. Pod S w5 P2 audit pass:true; discrepancies record w4 vertex
  Q .159996678 below p2 .161684456 and corrected baseline to w4 min vertex.

**R_J/B2 on P2 — positive on all tested; p2 min sampled; no exact/global
proof; no negative/below-p2 counterexample.**
* p2 values own-verified above: R_J .234696531457, B2 .226114669412,
  EC [.7397223,.8506667], target .22851885826. p1² R_J .4099998068,
  B2 .3890568830, uniform n2 R_J1.4071988216,B2 1.0602493856. B2 is the
  valid mean-quadratic lower bound `B2=Σ(z_i+z_i²/2)−target≤R_J` with
  z_i=1−E C_i (Phase22; K2 with variance belongs to R2, not R_J).
* Pod E w2 340 points: any R_J≤0 false, any B2≤0 false, below_p2_RJ false,
  below_p2_B2 false; min both at p2; slopes at p2 positive min RJ1.103787,
  B2 1.020535. Pod E w4: 150 LP vertices min both at p2; 100 mixtures min
  R_J .559027 (B2 .504711) >p2; rays >p2; no interval/SOS certificate.
* No global proof R_J≥R_J(p2) or B2≥B2(p2) on continuous P2; no exact
  algebraic/Kretschmer/interval proof; n2 positivity remains OPEN. No
  negative R_J/B2 counterexample; tangent Q below p2 is not an R_J/B2
  counterexample. (H n3 remains global tested min R_J/B2 .0812512111.)
* **No exact polynomial identity/SOS/Gram/PSD/dual certificate in audited
  Phase-23 outputs; Handelman d3 numerical infeasibility is not a rigorous
  dual gap; no Q<0/R_J<0/B2<0/R_full≤0 counterexample.**

**Carried (unchanged):** Phase21 Handelman full586 degree≤3 numeric
infeasible not exact cert (float error bounds comparable to margins;
restricted41 LP used non-P3 points invalid; no SOS/global proof). Phase22
K2 correction carried (K2=B2+½ΣVar bounds R2 only, exceeds R_J at12/16
rows). R_J/B2 valid lower bounds, sampled positive H min; wider449pts no
negative/below-H. R_full valid ≤H−L, not ordered vs R2 generally; corrected
Phase20 mixture C_full=.199885639488,R_full=.403201620267/per n
.067200270>c_H; prior .11489899/.01914983 retracted. V≡1 fails p1 positive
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
├── README.md, README_phase22_baseline.md, submission.md,
│   submission_phase22_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase23.py, audit_phase23_claims.py,
│           audit_n2_sos_rj_phase23.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase23.json/txt, phase23_claim_audit.json/txt,
    n2_sos_rj_phase23_audit.json/txt, p2_vertex_repro_audit.json,
    p2_vertex_entropy_audit.json, p2_best_vertex.npy,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase22_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. n2 P2 dim24,rank25,
group392,orbits [1,1,10,73]=85; degree≤3 Handelman sampled LP numerically
infeasible with Farkas (min bᵀy−.165119,min Aᵀy≈0,||y||17.15), no feasible
c; numeric only, no exact rational/PSD/SOS/global certificate. Own
reproduced valid P2 vertex t65 has Q .159996678< p2 .161684456 and R_full
.226431399< p2 .260914676, while its R_J .282407662 and B2 .257748344 >p2
(.234696531/.226114669); p2 not min Q/R_full, still best sampled R_J/B2;
no Q<0/below-p2 R_J/B2 counterexample; no global proof; Hessian p2
nonconvex boundary. R_J/B2 valid,K2 correction carried; Bellman/Rfull
repaired carried; Phase21 Handelman numeric-only carried; support bound
refuted; m4 Q_H² best225/225≤α≤299 carried; α(Q_H²)=21,Phase13 closures
carried; α(C7⁴)=108 never upper; corridor unchanged.

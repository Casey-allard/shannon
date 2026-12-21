# c7-v-w1 — Phase-24 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 24 (goal round 23),
shared task-142, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase24/pod_v_verify/c7-v-w1/`; phase0–23 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase23_baseline.md`, `submission_phase23_baseline.md`;
phase23 hash baseline `outputs/phase23_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-24 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**Corrected n=2 SOS/SDP claims: target/face bug diagnosed; corrected true-P2
quadratic-module SOS SDP was actually invoked and returned numerical
`infeasible` in CLARABEL and SCS; NO Gram/PSD/dual/Farkas certificate; second
independent solver attempts timed out; no exact rational/interval proof and
no Q<0/Q≥0 proof.**
* **Target-scaling correction verified** (`scripts/audit_n2_sos_b1_phase24.py`
  → `outputs/n2_sos_b1_phase24_audit.json`; Pod S w3/w4/w1): old
  `A1=M7−I = u1·A_ind`, so old target `T_old=u1·T_true`, and
  `L_old=L_true+(1−u1)T_true` (`1−u1=.4450418679126288`). Own checks:
  uniform old L1.234902060482−true .959181065323=.275720995159
  =(1−u1)·.619539452439 exact; p2 old .263384915845−true .161684456312
  =.101700459533=(1−u1)·.228518858260; p1² .507012966071−.384305579362
  =.122707386708; w4 vertex .308676070880−.159996678354=.148679392526.
  **Face parametrization was valid**, not wrong: uniform p0=1/49 satisfies
  `W2 p0=θ^-2 1` residual2.78e−17; B=nullspace(W2), dim24. w3 true-P2
  validation: Wp0/M residual1e−17, corrected values match w4/expected.
* **Corrected true-P2 SOS SDP** (w1): true adjacency indicator, true face,
  ansatz `L(z)=mᵀG0m+Σ_{i=0}^{48} p_i(z) mᵀG_i m`, m=[1,z0..z23],
  **50 PSD blocks 25×25 = 16250 Gram variables**, **2925 polynomial
  constraints**, sparse A_nnz391950; L coefficient range
  [−59.69106562,65.94872601], L_const=.9591810653232388,
  poly_direct_check_max=9.30e−16; w5 independent polynomial evaluation at
  5 random z max error1.77e−13. Own artifact check: A_sos_corrected shape
  [2925,16250],nnz391950, finite; Lcoeff len2925,L0=.95918106532345 matches
  true uniform L. Corrected true values: uniform .959181065323,
  p1² .384305579362, p2 .161684456312, w4 support23 vertex .159996678354.
  **Solver statuses (w1 JSON):** CLARABEL `infeasible`, value `inf`,
  145.6 s; SCS `infeasible`, value `inf`, 25.3 s. No Gram/PSD matrices,
  eigenvectors, dual/Farkas vector, primal/dual objective, gap, or min
  eigenvalue files exist (status infeasible, not optimal_inaccurate).
  **w2 independent fast SCS** (eps1e−5/max30000 and eps1e−4/max3000):
  both killed after ~95s/>120s wall without returning status/value/Gram/eig/
  certificate/Farkas (`02_sdp_solver.json`: certificate false, Farkas null).
  **w5 final audit pass:true, complete:true, discrepancies[]**, but w5
  explicitly **did not rerun the SDP** and reports `actual_certificate_exists
  false`; it calls w1 solver infeasibility plausible numerical report, not an
  independently verified solver proof. Thus the corrected level-1
  quadratic-module SOS ansatz is numerically infeasible on true P2, but
  there is **no exact/rational/interval/dual certificate of Q<0 or Q≥0**;
  the SOS attempt itself gives no proof; higher-degree/alternative SDP open.
* Old Phase23 SDP artifacts with wrong target are not certificates for true
  P2; corrected artifacts supersede them. No actual certificate exists.

**B1 claims — positive on all wider sampled P2 points, new sampled minima
below p2/prior min; NO B1≤0 counterexample; NO analytic/concavity/SOS/interval
proof.**
* B1:=Σ(1−E C_i)−target; own n2 evaluator (`outputs/b1_best_vertex_audit.json`)
  confirms p2 B1=.181092201352, B2=.226114669412, R_J=.234696531457, EC
  [.73972228778,.85066665261]; B1≤B2≤R_J exact tiny residuals.
* Own independent evaluation of w1 saved SLSQP best vertex:
  EC=[.611208951470,.886390182928], target=.329890162890,
  **B1=.172510702712**, B2=.254543537688, R_J=.283024270885, all positive;
  Wp residual1.39e−16, sum1,minp0. Matches w1 reported new-vertex/SLSQP min
  .172510702712257. (w1's 1200 Phase23 vertices min .1788669385; its 900 new
  vertices found .17251070.)
* Wider reported minima: **w2 1488 P2 points min B1=.1703205175864 at
  LP_1/gauss_1 support25** (EC [.66397660,.84252001],target .323182865716,
  B2 .239176352054, R_J .257683362332); 25 points below p2 .181092,22 below
  prior .17877708; any_B1≤0 false; min slope at p2 .8105175, max1.1238122.
  **w4 800 vertices min B1=.171582641566 at V125 support25** (EC
  [.600983538608,.896456558048],target .330977261778,B2 .256550331982,
  R_J .287515917439); 5 vertices B1≤p2; mixtures min .248581728, rays min
  .186241073; negative_B1 empty.
* p2 remains sampled minimum for B2/R_J (.226114669/.234696531); new B1
  minima have larger B2/R_J. B1< B2< R_J verified; B1 alone positive.
* w3 structure: 250 random vertices min B1 .180068997; **198/198 line
  segments concave-like** (midpoint>endpoint average; min excess .0519686,
  median .177211),0 convex-like; w1 100/100 lines concave-like; targeted
  p2→uniform increases. This is numerical only; **no proof B1 is concave
  on P2**, no vertex enumeration/exhaustion, no SOS/interval certificate.
  w5 PTC status PASS; no analytic proof/counterexample. B1 fails at n3 H
  (−.037884) outside P2; P2-only proof would not cover nonproduct P3/P6.
  n2 global positivity remains OPEN (no B1≥0 global proof, no B1<0 point).

**Carried (unchanged):** Phase23 valid P2 vertex t65 Q_C0*=.159996678<p2
.161684456 and R_full=.226431399<p2 .260914676, while its R_J=.282407662,
B2=.257748344 >p2 (.234696531/.226114669); p2 not min Q/R_full, still sampled
min R_J/B2. Phase21 Handelman full586 numerical infeasible only (float error
comparable margins; restricted41 LP used non-P3 points invalid). Phase22 K2
correction carried: K2=B2+½ΣVar bounds R2 only, exceeds R_J at12/16 rows.
R_J/B2/R_full valid lower bounds; corrected Phase20 mixture
C_full=.199885639488,R_full=.403201620267/per n .067200270>c_H; prior
.11489899/.01914983 retracted. V≡1 fails p1 positive prefixes; finite-DAG
harmonic potential equivalence only; roots≤1 at c_H (H/H×H saturation1);
no universal V/ρ proof. Support-size bound `H(Y|X)≥E L(a)` refuted at global
H×H n6 (EL=2.196964795>EH=1.488143365; Sgap=1.296890701>gap .588069271),
empirical only. m4 Q_H² best verified product225; no code≥226;
**225≤α(Q_H²)≤299** (θ²=299.548039152,θ′=θ no Schrijver improvement;
rowfibre LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness
proof. α(Q_H²)=21 exact; Phase13 m4 exact α:1123=15,0123=14,1122=14,
1113=15,1112=15; deg68(0112)∈{14,15}; nontight0113=14,0012=10.
α(C7⁴)=108 never upper; Phase12 n2 B&B LB1/16 invalid/correct LB0
(Phase11 lower .0908519569864053 valid separately); CE/Fourier refutations
carried; no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase23_baseline.md, submission.md,
│   submission_phase23_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase24.py, audit_phase24_claims.py,
│           audit_n2_sos_b1_phase24.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase24.json/txt, phase24_claim_audit.json/txt,
    n2_sos_b1_phase24_audit.json/txt, b1_best_vertex_audit.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase23_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Old n2 SOS target bug
A1=M7−I=u1Aind diagnosed; face valid; corrected true-P2 SDP (50×25×25,
16250 vars,2925 constraints) invoked: CLARABEL and SCS both numerical
infeasible (value inf), no Gram/PSD/dual/Farkas; w2 fast SCS killed/timeout
no status; w5 pass but did not rerun, no certificate. Level1 ansatz numeric
only; no exact/rational/dual proof Q<0/Q≥0. B1 positive all wider samples;
new minima w2 .170320518,w4 .171582642,w1 .172510703(own-verified); no B1≤0
counterexample; p2 still min B2/R_J sampled; 198/198 segments concave-like
numerical only; no concavity/vertex exhaustion/SOS/interval/global proof.
Carried Q/Rfull vertex t65 below p2, K2 correction, Phase21 Handelman
numeric-only, Bellman harmonic, corrected mixture .40320162, support bound
refuted, m4 Q_H² best225/225≤α≤299, α(Q_H²)=21, α(C7⁴)=108 never upper;
corridor unchanged.

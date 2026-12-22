# c7-v-w1 — Phase-27 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 27 (goal round 26),
shared task-151, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase27/pod_v_verify/c7-v-w1/`; phase0–26 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase26_baseline.md`, `submission_phase26_baseline.md`;
phase26 hash baseline `outputs/phase26_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-27 materials.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**n6 hitting-plane crystal independently verified; lead K values reproduced
exactly; H−L brief arithmetic corrected; R_full negative confirmed. NEW
independent/updated-scan verified failure: R_J is NEGATIVE at an exact P6
face hitting-plane point (−.02039812), not only R_full. R2 and R_phi remain
positive on all 647 scanned planes.**
* **Lead K geometry** (own `scripts/audit_n6_plane_phase27.py` →
  `outputs/n6_plane_phase27_audit.json`, `n6_own_highprec.json`,
  `n6_planes_own_audit.json`, `n6_Wp_direct_audit.json`, `n6_own_rphi.json`):
  K=span{(1,1,2,4,6,4),(5,3,2,1,5,6)} size49; **all 48 nonzero codewords hit
  {3,4}**; K∩D6={0}; K⊥ size2401; row weights nonzero13 with a=0:1,4:4,5:8.
  Direct Wp for p=uniform K⊥ on 21 sampled x (support/off-support):
  `max|Wp−θ^-6 1|=7.6e−19`; Z/2401=.000749899526195768=θ^-6; exact P6
  face/KKT. Theory: W1 Fourier eigenvalues vanish exactly at k=3,4; hitting
  implies every nonzero k∈K has zero product eigenvalue; p̂ supported K=K⊥⊥;
  hence W^⊗6p=θ^-6 1 constant, p∈P6, energy θ^-6, KKT equality, exact u1
  face minimizer. K⊥∩D6 has 12 nonzero vectors ⇒ not an independent set;
  E[a]=2.012>0; call it hitting-plane face minimizer, not independent crystal.
* **Own Decimal-90 independent values at lead K**:
  E[a]=2.0122871889893556294; target=1.1849606776491176397;
  **C_full=.32640586841833427727**; **R_full=−.06534700081814610138**;
  EC levels [.49414423597094897,.82658490312890152,.72829746696662384,
  .92479492465361581,.99999999999999999999,.99999999999999999999];
  **R_J=.10564876689941299788**; **R2=.19025347302616767601**;
  Eneg[.70492782876111515,.24281916284110717,.32680743776830110,
  .10065972130476189,0,0]; **R_phi=.3288200505592853** (own independent φ
  convex-envelope implementation; V w4 matches); R_rep=.0708719499772.
  Actual **H−L=ln2401−6lnθ=.5880692707409044** (H=7.783640596221253;
  L6=7.195571325480349).
  **Brief's H−L≈4.47989 is WRONG:** 4.47988956885=6ln(1+2u)=6ln2.109916,
  not ln2401−6lnθ; Pod S w5 also flags; own value matches V w2/V w4/E w3/
  E w5. R_full<0 is a valid lower bound ≤H−L positive; kills only R_full
  positivity relaxation at this point, not H−L or R2/Rphi.
* **Updated E w2 scan (647 hitting planes, refreshed 18:58:50; earlier
  target-zero snapshot stale) independently reproduced:**
  - **R_full negative at 96/647 planes, min −.06534700081814582 at lead**;
  - **R_J negative at 13/647 planes, min R_J=−.0203981199596943 at
    v1=(4,2,1,4,3,0), v2=(4,3,1,1,0,2) (`random_9858`)**: E[a]=1.7703915576,
    target=1.0425173858303, C_full=.33598508935985066,
    R_full=.04817111107855, **R_J=−.0203981199596943**,
    R2=.0307471079749511, R_phi=.3281945784727682. Own generic evaluator
    reproduces all; plane hitting True,K size49,m=θ^-6; direct Wp max dev
    7.6e−19; H−L=.5880692707409043. EC levels
    [.7346970640956773,.7376848874290268,.6928428331296657,
    .9582643318622807,1,1].
  - R2 negative count **0/647**, min **.0219554322254203** at
    v1=(2,5,5,1,0,4),v2=(4,1,5,5,6,1); R_phi negative count **0/647**, min
    **.2968474043413580** at v1=(0,2,0,6,4,0),v2=(2,2,6,0,2,4).
  - **So R_J positivity on the exact P6 face is refuted at n6 (not just
    R_full); R_J≤R2≤R_phi≤H−L remain valid lower bounds and H−L stays
    positive .58806927; R2/R_phi positivity still holds on all scanned
    hitting planes.** No counterexample to H−L positivity.
* **Pod S w2 scan:** 7 canonical GL2 orbit reps; min R_J .1038713 positive
  in evaluated canonical ordering; its note admits R_J/R2/R_phi are not
  coordinate-permutation invariant. **Its "all evaluated orderings positive"
  is limited to its canonical reps and misses E w2 noncanonical plane
  `random_9858` with genuine R_J −.02039812 (own-verified).** Do not cite as
  R_J positivity on all P6 crystals. Pod S w2 found only lead R_full negative
  (1 orbit rep) vs E w2 96/647 scanned.
* **E w5 claim "No counterexample to R_J/R2/R_phi positivity" is stale/
  false for R_J:** E w5 status PASS audited only lead K (R_J positive
  .10565); updated E w2+own recompute give R_J negative −.02039812 at exact
  P6 face. E w5 R_full/H−L audit otherwise agrees; R2/R_phi positivity
  still holds on scanned planes. E w5 `negative_steps` should be corrected.
* **n9 analogues:** E w4 deterministic families R_full positive (K6lead+K3
  .01590421027; three_lines .24375363327); its n9 R_J/R2/R_phi for products
  via tensor additivity, not chain-evaluated n9. Pod S w4: 69 random
  K6+K3 planes min R_full .01590421,min R_J .06085309,min R2 .10320664,
  min R_phi .44933807, no negatives; random general K3×9 sampled hits=0;
  three_lines R_full .24375363 etc. **No negative n9 bound found; not
  exhaustive; no n9 positivity proof.** H−L n9=.8821039061113574.
* No complete proof; no all-n positivity; higher-degree P2/certificates still
  absent (carried). No new Θ bound.

**Carried (unchanged):** Phase25 P2 higher-degree orbit counts d0..6
[1,1,10,73,808,7639,67224], cumulative[1,2,12,85,893,8532,75756]; d5 LP no
output; module2 SOS strict extension17426 vars/2925 constraints/Aaug nnz764070
SCS killed timeout no status/objective/Gram/eigs/residual/cert/Farkas;
d3/d4 Handelman and level1 SOS numeric infeasible only; d5/d6 ranks unknown;
Hessian concavity evidence only. Phase25 slicing product/uniform/p1^k face;
p2,H,H×H,S62,S65,p*,S20 nonface;H slices lines excess .05200517,R_J≈0;H×H
gap .0812512111;p2 avg slice R_J .12048187 positive; all tested amortized
gaps positive but no induction/compensation proof. Phase26 universal
superadditivity FALSE (E w3 examples worst Δ−.0512159,worst_sparse
−.08024065,worst_negative_RJ R_J−.001532298/R2−.001340995 with n1 slices
~≥0); Pod S lead/w1 violations unreproduced (own Δ positive +.03417/+.05511);
arbitrary nonface n2 R_J/R2 can be negative; equality crystals not in P_n
(rigorous support residual lower bounds .009148 n2/.0029187 n3); iteration
no all-n linear gap (E w4 n4 random surplus −.0101339). Corrected P2 values
vertex .159996678354<p2 .161684456312<p1² .384305579362<uniform
.959181065323; B1 minima .170320517586(w2)/.171582642(w4)/.172510703(w1
own-verified),no B1≤0,p2 still sampled min B2/R_J .226114669/.234696531;
Phase23 vertex t65 Q .159996678<p2 .161684456,R_full .226431399<p2
.260914676 while R_J .282407662,B2 .257748344>p2. Phase21 Handelman numeric
only; K2 correction (K2 bounds R2 only); corrected mixture
C_full=.199885639488,R_full=.403201620267/per n .067200270>c_H; prior
.11489899/.01914983 retracted. V≡1 fails p1 prefixes; finite-DAG harmonic
potential equivalence only; roots≤1 at c_H(H/H×H saturation1); no universal
V/ρ proof. Support-size bound refuted at H×H n6 (EL=2.196964795>EH
1.488143365;Sgap1.296890701>gap .588069271), empirical only. m4 Q_H² best
verified product225; no code≥226; **225≤α(Q_H²)≤299**(θ²=299.548039152,
θ′=θ no improvement;rowfibre LP321.5625/MILP dual320 weaker); no
α≥260/290/300 or θ-tightness proof. α(Q_H²)=21 exact; Phase13 m4 exact α:
1123=15,0123=14,1122=14,1113=15,1112=15; deg68(0112)∈{14,15}; nontight
0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2 B&B LB1/16
invalid/correct LB0 (Phase11 lower .0908519569864053 valid separately);
CE/Fourier refutations carried; no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase26_baseline.md, submission.md,
│   submission_phase26_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase27.py, audit_phase27_claims.py,
│           audit_n6_plane_phase27.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase27.json/txt, phase27_claim_audit.json/txt,
    n6_plane_phase27_audit.json/txt, n6_own_highprec.json,
    n6_planes_own_audit.json, n6_Wp_direct_audit.json, n6_own_rphi.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase26_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound. Lead n6 K verified exact
P6 hitting-plane minimizer, E[a]2.012287189, C_full .326405868418334277,
R_full −.06534700081814610, R_J .105648766899413, R2 .19025347302616768,
R_phi .328820050559285, R_rep .07087195; **H−L=.5880692707409044 (brief
4.47989 wrong=6ln(1+2u))**. Updated E w2 647-plane scan own-verified:
R_full negative96,min−.065347;**R_J negative13,min−.02039811996 at exact P6
plane random_9858**; R2/R_phi all positive (min .02195543/.29684740);
R_J≤R2≤R_phi≤H−L valid lower bounds; H−L positive; R_J positivity relaxation
refuted at n6 face; Pod S w2 canonical scan misses ordering-dependent negative;
E w5 "no counterexample to R_J positivity" stale/false. n9 tested R_full
positive,min .01590421; no negatives found (69 random K6+K3 + deterministic
families; general K3x9 hits0); not exhaustive. Carried Phase25/26 P2
higher-degree no cert, superadditivity false, crystals not P_n, B1/vertex/K2/
Phase21/Bellman/mixture/support/m4/QH2/alpha; α(C7⁴)=108 never upper;
corridor unchanged.

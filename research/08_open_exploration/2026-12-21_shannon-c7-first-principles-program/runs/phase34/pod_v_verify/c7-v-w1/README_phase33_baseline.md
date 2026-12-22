# c7-v-w1 — Phase-33 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 33 (goal round 32),
shared task-169, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase33/pod_v_verify/c7-v-w1/`; phase0–32 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase32_baseline.md`, `submission_phase32_baseline.md`;
phase32 hash baseline `outputs/phase32_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-33 materials; no
counterexample to R2/R_phi positivity or to H−L/Θ.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**Neither support-conditioned barG nor 3-moment G3 is distribution-free/all-n
positive from current information. No interval/rational certificate for
moments/G/G3/barG/support counts exists in the audited snapshot; only exact
u1 bracket/minpoly is present. G4/G5 are numeric improvements only. No
R2≤0/R_phi≤0 counterexample; no all-n proof.**

**barG distribution-free worst-case = G2, fails n9**
* Own `scripts/audit_interval_envelope_phase33.py` →
  `outputs/interval_envelope_phase33_audit.json`.
* Any Y∈[0,ln3] is realizable by support-3 q=(1−2t,t,t), t∈[0,1/3],
  C=1−4t+6t² spanning [1/3,1] (Y=0 endpoint limit/support1). For fixed
  global per-level moments, adversary can put **all prefixes in support
  class s=3**; then barG_i=μ_i+ln exp(G2_i−μ_i)=G2_i exactly. At n9
  moments **ΣbarG_worst=ΣG2=.019878462866**, R_J=−.0208225700997 ⇒
  **R_J+ΣbarG_worst=−.000944107234<0**, short .000944107234. Actual
  baseline barG=.027110716433 / R_J+barG=.006288146333 relies on
  crystal-specific mixed support classes s1/s2/s3; conditioning gain is not
  distribution-free/universal. E w4 adversarial SLSQP incomplete (overflow
  fixed, killed; no minimizer table), but analytic worst-case matches w3.
  Base G2 fails n9; no universal positive barG; no all-n proof.

**G3 not distribution-free positive; local fixed-moment baseline positive**
* E w2 tested 7 crystals; all have R_J+ΣG3_adj>0:
  H n3 .081251211; n6 lead .190225595; n6 K* .030747078; n9 bestR2
  .006262477; n12 K*⊕K* .061494156; n15 K*+n9 .037009545; n15 lead+n9
  .196488072. Own Phase32 G3 raw/own sum .027085087272,R_J+=.006262517172;
  Phase32 w5 conservative adj .027085052374,R_J+adj=.006262482274,
  c3=.000695831364, capture99.55%. E w2 adjusted sums differ ~5e−9 by
  tolerance (n9 adj .027085047272); all positive.
* **Not distribution-free:** constant Y (v=0) is admissible with all moments
  and g=G3=0; no universal positive constant from G3 alone. All-n needs
  external KKT/crystal moment bounds; absent.
* Applicability caveat: G3 twin-node formula valid only when nodes
  a,b∈[0,ln3]. At n15 K*+n9 level10 variance≈1.4e−17 (numeric zero) gives
  gamma huge, nodes nan/outside; E w2 falls back G3_use=0,G3_adj=−1e−8
  (tiny tolerance, not material to positive margin); no uniform validity
  claim without handling degeneracy. No counterexample.
* E w5 status PASS: float/PTC audit; negative steps: barG distribution-free
  collapses to G2<need; G3 moment-conditional local (constant Y→0); w4
  adversarial incomplete; no uniform c/all-n proof; w3 vs w2 G3adj ~5e−9
  tolerance; n15 node outside; no R2 positivity counterexample.

**G4/G5 numeric envelope — closes baseline tighter, not exact certificate**
* Pod S w4 solved numeric quartic/quintic moment envelopes at n9:
  **ΣG4=.0271105498832693**, R_J+ΣG4=**.0062879797835363>0**, residual
  actual gap−G4=2.77898e−6; **ΣG5=.0271133595288056**, R_J+ΣG5=
  .00629078942907 matches actual R2 .00629075876710 within rounded-atom
  input error (~3e−8); actual gapΣg rounded-atoms .02711335952638.
  Per-level residual G4: level2 1.384e−6, level3 2.75e−10, level5 1.425e−6,
  others0. 5 moments pin 3-atom laws; 4 moments leave 3-atom relaxation.
* Dual quartic/quintic coefficients and dense-grid violations max quartic
  6.6e−8 / quintic≤5e−8 at worst level; **numeric grid only, not rational/
  interval certificate; no rigorous positivity proof from G4/G5.**
* 4/5-moment envelope uses rounded atom inputs from numerical trie; no
  outward-rounding exact interval evaluation; do not claim exact
  certification of R2 or Rphi.

**Interval-certificate claims — NOT PRESENT at audited snapshot**
* Pod S w1_exact_field, w2_g3_interval, w3_barG_interval scripts exist and
  processes are running, but at audit snapshot their outputs dirs contain
  **no output JSON/npy**; cannot verify rational interval bases/log/exp
  outward rounding, widths, endpoints, G3/barG/G4 enclosures, or support
  count bounds. Pod S w5 early audit **pass:false,audit_complete:false**
  explicitly says no Phase33 w1/w2/w3 interval certificate outputs and no
  w4 G4 output present at its audit time; only exact u1 isolation could be
  verified. No interval certificate claims are established as of snapshot.
* Only exact item verified (Pod S w5): u1 root of x³−2x²−x+1 isolated by
  rational bracket [554958132087/1e12,554958132088/1e12], width1e−12;
  P(a)>0,P(b)<0, P'<0 on bracket (P''<0 at b, P'(b)<0), irreducible
  (rational-root candidates ±1 both P=−1). Applies to u1 field only; no
  propagation to moment/G/G3/barG/R2/Rphi bounds.
* E w5 PASS is independent float/PTC audit, not interval arithmetic. No
  rigorous interval enclosure certifies R2>0 or Rphi at this snapshot.

**Carried (unchanged):** Phase32 C_i≥1/3 true for sequential conditional
C_i (support≤3; own baseline minC .530629,closest mixture .334492>1/3;
C_full distinct .191527553<1/3,Y_full>ln3); L=ln3 mean+variance G2 fails n9
(ΣG2 .019878462866,RJ+ΣG2−.000944107<0); support-class Gcond own
ΣGcond .027110716433,RJ+ΣGcond .006288146333>0,Gcond≤actual all levels;
G3 adj positive baseline; G_stratified invalid; G_det_mass numeric candidate.
No R2≤0/Rφ≤0 counterexample. n9 global tested R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580 positive;
n15 E w2 R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,Rfullneg263;
n12 best R2+.043910864451,Rφ+.573899143626 no R2/Rφ≤0; n6 K*/lead and
exhaustive no R2/Rφ≤0; RJ/Rfull negative real n6/n9/n12/n15. Phase31 coset-
simplex 343 vertices baseline; pairwise342 no R2/Rφ≤0; full343 not
completed; L=ln7 variance envelope failed; w1_Yidist erroneous. Phase26
superadditivity FALSE; arbitrary nonface n2 RJ/R2 negative; PodS lead/w1
violations unreproduced; crystals not in Pn; iteration no all-n gap.
Phase25 P2 higher-degree certificates absent (orbit counts d0..6[1,1,10,
73,808,7639,67224],cum[1,2,12,85,893,8532,75756]; d5 LP no output; module2
SOS17426 vars/2925 constraints/Aaug nnz764070 timeout no status/Gram/eigs/
residual/cert/Farkas; d3/d4/level1 numeric infeasible only; d5/d6 ranks
unknown; Hessian concavity evidence only). Corrected P2 vertex
.159996678354<p2 .161684456312<p1² .384305579362<uniform .959181065323;
B1 min .170320517586(w2)/.171582642(w4)/.172510703(w1 own),no B1≤0,p2
still sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q
.159996678<p2 .161684456,Rfull .226431399<p2 .260914676 while RJ
.282407662,B2 .257748344>p2. Phase21 Handelman numeric only; K2 bounds R2
only; corrected mixture Cfull .199885639488,Rfull .403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V≡1 fails p1;
finite-DAG harmonic equivalence only; roots≤1 at cH;no universal V/ρ
proof; support bound refuted at H×H n6; m4 QH² best225,no code≥226;
225≤α(QH²)≤299(θ²299.548039152,no improvement;rowfibre LP321.5625/MILP
dual320 weaker);no α≥260/290/300 or θ-tightness proof;α(QH²)=21;
Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};
nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2 LB1/16
invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refuted;no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase32_baseline.md, submission.md,
│   submission_phase32_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase33.py, audit_phase33_claims.py,
│           audit_interval_envelope_phase33.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase33.json/txt, phase33_claim_audit.json/txt,
    interval_envelope_phase33_audit.json/txt,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase32_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound; no R2≤0/Rφ≤0
counterexample. barG distribution-free worst-case=G2 .019878462866,
RJ+Σ=−.000944107234<0; actual barG .027110716 relies crystal-specific
support classes. G3 not distribution-free positive (constant Y→0); local
n9 fixed-moment G3 adj positive R_J+≈.0062625, all7 E w2 crystals positive;
n15 level10 degeneracy/fallback numeric. G4 .027110549883,RJ+G4
.006287979784>0; G5 .027113359529 matches actual; dual grid violations
~6.6e−8 numeric only. No interval/rational certificates for G/G3/barG/G4/
support counts present at snapshot (Pod S w1/w2/w3 scripts running no
outputs; w5 pass:false/incomplete flags absent interval verification);
only exact u1 bracket/minpoly verified. E w4 adversarial SLSQP incomplete;
E w5 PASS float audit. No all-n proof; no Θ bound; corridor unchanged;
α(C7⁴)=108 never upper.

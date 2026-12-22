# c7-v-w1 — Phase-27 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 27. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-151. **Write scope:** only
`runs/phase27/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase26_baseline.md`, `submission_phase26_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. n6 hitting-plane crystal — independent verification

Own `scripts/audit_n6_plane_phase27.py` → `outputs/n6_plane_phase27_audit.json`;
Decimal-90 `n6_own_highprec.json`; generic planes `n6_planes_own_audit.json`;
direct Wp `n6_Wp_direct_audit.json`; own R_phi `n6_own_rphi.json`.
**Geometry:** K size49, every nonzero codeword hits {3,4}; K∩D6={0};
K⊥ size2401; nonzero weights13 counts a=0:1,4:4,5:8; Z/2401=θ^-6
=.000749899526195768. Direct Wp on p=uniform K⊥ at 21 sampled x incl
off-support: max|Wp−θ^-6 1|=7.6e−19. Fourier: λ_k=1+2u cos(2πk/7) vanishes iff
k=3,4; hitting gives product eigenvalue0 on every nonzero k∈K; p̂ support K;
W^⊗6p=θ^-6 1 all states ⇒ p∈P6, energy θ^-6, KKT equality, exact u1 face
minimizer. K⊥∩D6 has12 nonzero vectors, not independent set; E[a]=2.012>0.
**Own values at lead K:** E[a]=2.0122871889893556,target=1.1849606776491176,
C_full=.326405868418334277,R_full=−.06534700081814610;
EC=[.49414423597094897,.82658490312890152,.72829746696662384,
.92479492465361581,.99999999999999999999,.99999999999999999999];
R_J=.10564876689941300,R2=.19025347302616768,R_phi=.3288200505592853,
R_rep=.0708719499772. **H−L=.5880692707409044** (H=ln2401=7.783640596221253,
L6=6lnθ=7.195571325480349). **Brief H−L≈4.47989 WRONG**: 6ln(1+2u)
=4.47988956885, not H−L; Pod S w5 flags; own matches V w2/V w4/E w3/E w5.
R_full<0 valid ≤H−L positive; kills only R_full positivity at this point.

## 2. Updated E w2 647-plane scan — own reproduced; R_J negative real

E w2 updated output (refreshed18:58:50; earlier target-zero snapshot stale):
647 hitting planes; **R_full negative96**,min −.06534700081814582 lead;
**R_J negative13**, min **−.0203981199596943** at `random_9858`
v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2): E[a]=1.7703915576,target=1.0425173858,
C_full=.33598508936,R_full=.04817111108,R_J=−.02039811996,
R2=.030747107975,R_phi=.32819457847; EC
[.7346970640956773,.7376848874290268,.6928428331296657,
.9582643318622807,1,1]. Own generic evaluator reproduces; plane hitting True,
Ksize49,m=θ^-6; direct Wp maxdev7.6e−19; H−L=.58806927. R2 negative count
**0/647**,min .021955432225 at (2,5,5,1,0,4),(4,1,5,5,6,1); R_phi negative
count **0/647**,min .296847404341 at (0,2,0,6,4,0),(2,2,6,0,2,4).
**Thus R_J positivity at the exact P6 face is REFUTED at n6 (not only R_full);
R_J≤R2≤R_phi≤H−L remain valid lower bounds; H−L positive .58806927;
R2/R_phi positivity still holds on all647 scanned hitting planes; no
counterexample to H−L positivity.**
**Pod S w2:** canonical7 GL2-orbit reps min R_J .1038713 positive in its
canonical order; it notes R_J/R2/R_phi non-invariant under coordinate
permutation. Its all-positive claim covers only evaluated reps/orderings and
misses E w2 noncanonical negative plane; not a proof R_J positivity on all P6.
**E w5 "No counterexample to R_J/R2/R_phi positivity" is STALE/FALSE for R_J**
(it audited only lead K); R2/R_phi still positive on scanned planes. E w5
otherwise agrees (PASS,H−L correction).

## 3. n9 analogues

E w4 deterministic n9 R_full positive: leadK6+K3 .01590421027; three_lines
.24375363327; R_J/R2/R_phi for n9 products via tensor additivity only.
Pod S w4 69 random K6+K3 planes min R_full .01590421,min R_J .06085309,
min R2 .10320664,min R_phi .44933807, no negatives; general K3×9 random
sampled hits0; three_lines R_full .24375363 etc. No negative n9 bound found;
not exhaustive; no n9 proof. H−L n9=.8821039061113574.

## 4. Carried

P2 higher-degree orbit counts d0..6 [1,1,10,73,808,7639,67224],cumulative
[1,2,12,85,893,8532,75756]; d5 LP no output; module2 SOS strict extension
17426 vars/2925 constraints/Aaug nnz764070 SCS timeout no status/Gram/eigs/
cert/Farkas; d3/d4/level1 numeric infeasible only; d5/d6 ranks unknown;
Hessian concavity evidence only. Phase25 slicing product/uniform/p1^k face;
p2,H,H×H,S62,S65,p*,S20 nonface;H slices lines excess .05200517,R_J≈0;H×H
gap .0812512111;p2 avg slice R_J .12048187 positive;no induction proof.
Phase26 universal superadditivity FALSE (E w3 examples); Pod S lead/w1
violations unreproduced; arbitrary nonface n2 R_J/R2 can be negative;
equality crystals not in P_n (support residual rigorous .009148 n2/.0029187
n3); iteration no all-n linear gap. Corrected P2 vertex .159996678354<p2
.161684456312<p1² .384305579362<uniform .959181065323; B1 min .170320517586/
.171582642/.172510703(w1 own-verified),no B1≤0,p2 still sampled min B2/R_J
.226114669/.234696531; Phase23 t65 Q .159996678<p2 .161684456,R_full
.226431399<p2 .260914676 while R_J .282407662,B2 .257748344>p2. Phase21
Handelman numeric only; K2 bounds R2 only; corrected mixture
C_full=.199885639488,R_full=.403201620267/per n .067200270>c_H; prior
.11489899/.01914983 retracted. V=1 fails p1; finite-DAG harmonic equivalence
only; roots≤1 at cH; no universal V/ρ proof. Support bound refuted at H×H n6.
m4 Q_H² best225,no code≥226;225≤α(Q_H²)≤299(θ²299.548039152,no improvement;
rowfibre LP321.5625/MILP dual320 weaker);no α≥260/290/300 or θ-tightness
proof;α(Q_H²)=21;Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;
deg68∈{14,15};nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2
LB1/16 invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refuted;no new Θ bound.

## 5. Receipts

`outputs/selftest_phase27.json`, `outputs/phase27_claim_audit.json`,
`outputs/n6_plane_phase27_audit.json`, `outputs/n6_own_highprec.json`,
`outputs/n6_planes_own_audit.json`, `outputs/n6_Wp_direct_audit.json`,
`outputs/n6_own_rphi.json`, `outputs/weak_trmi_conditional_audit.json`,
`outputs/weak_trmi_linear_K_audit.json`, `outputs/hashes.json`,
`outputs/check_hashes.txt`. Hash manifest mirrored in `submission.json`.

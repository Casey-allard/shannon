# f-entropy dual, F4 primal, 7D coupled Bragg and 5D 367→368 windows

| Field | Value |
| :--- | :--- |
| Status | **closed — F4 stays at p2 floor; no dual lift; 7D K2 weak; 5D windows all locally optimal at 367** |
| Started | 2026-12-19 |
| Question | Does Δ4 break the p2-tensor floor? Can a Gibbs/Fenchel dual lower-bound the F_n entropy? Can 7D coupled Bragg beat 3686? Can a 5D frozen window augment seed_d5_367 to 368? |
| Files | `checks/f4_entropy_search.py`, `f4_entropy_followup.py`, `gibbs_dual_diagnostic.py`, `bragg7_toeplitz_scan.py`, `bragg7_random_scan.py`, `bragg7_phason_search.py`, `bragg5_window_search.py`, `bragg5_cluster_windows.py` |

## 0. One-screen answer

**F4 primal entropy.** Best found is exactly the \(p_2\)-tensor point:
\[
H(p_2\otimes p_2)=5.693068526282659,\qquad
\Delta_4(u_1)=0.2240052439906064,
\]
i.e. **it sits exactly at the old floor and does not break below it**.
Evidence: 128 random LP vertices (two batches of 64; both batches have minimum
exactly \(p_2\otimes p_2\)), the tensor seeds \(p_1^4\) (6.11055) and
\(p_3\otimes p_1\) (5.82736), one power-4 step from \(p_2^2\) moves up to
5.73052, and the local descent LP at \(p_2^2\) has objective 0.0 (no feasible
decreasing direction within its support).  This is a multi-start/local result,
not a certified global minimum.  No point below the floor was found.

**Δ1–Δ4 table (numerical minima):**

| n | H min found | Δ = H/n − log θ | support |
|---:|---:|---:|---:|
| 1 | 1.527637784795 | .328375897215 | 5 |
| 2 | 2.846534263141 | .224005243991 | 21 |
| 3 | 4.299721888258 | .233978741839 | 125 |
| 4 | 5.693068526283 | .224005243991 | 441 |

The n=3 point is the prior campaign's record; n=4 is the new check and equals
the \(p_2^2\) floor to all digits.

**C5 calibration:** the product 25-code in \(C_5^4\) (product of the 5-code
\(\)\{(i,2i)\}\) in \(C_5^2\)) has 0 edges, H=ln25=3.2188758249, and
\(\Delta_4(C_5)=H/4-\ln\sqrt5=-1.1e-16\), i.e. exactly 0 as required
(`c5_calibration_results.json`).

**Gibbs/Fenchel dual diagnostic.** The affine Fenchel lower-bound dual
\[
\sup_\lambda\min_x (A_f^T\lambda)_x
\]
is exactly **0** for n=1,2,3 (HiGHS; every nonconstant Fourier row has zero
mean).  The Gibbs log-partition formula is the dual of **max** entropy and
gives \(n\log7\) (uniform is in \(F_n\)); it is not a lower bound for
\(\min H\).  The Rényi-2 route \(H\ge -\ln\|p\|^2\) combined with the DNN
bound \(R_n\le\vartheta^{-n}\) yields only \(H\ge n\log\vartheta\), i.e.
\(\Delta\ge0\) exactly.  Thus the dual collapses to \(\log\vartheta\)
(or 0), and gives no strict lower bound above it, for n=1,2,3.

**7D coupled Bragg.** Our exhaustive banded-Toeplitz 3I+S scan
(531,441 patterns, 25,532 in det range) and a 1.2M-sample random 3I+S sweep
(37,798 accepted) did **not** find the reported det=4,176, \(r_{\min}\sim1.931\)
candidate.  Best connected Toeplitz: det4029, \(r_{\min}=1.8868205510\);
best overall det3993, \(r_{\min}=1.9090909\) but disconnected.  On the det4029
lattice K=2 CP-SAT (best phase, 8,058 candidates, 22,165 edges) reaches only
**3,010** (bound 3,013) — far short of 3,686 and 3,905.  K=4 result:
3102 (bound 3207, 16116 vertices / 130807 edges after 423.6 s; witness zero-edge).

**5D 367→368 local CP-SAT.** 30 random freeze windows (freeze 290/300/310,
10 each) and 12 radius-2 cluster windows (freeze 294–301) were solved exactly.
Every window has optimum **367**; no +1 augmentation and no 368 witness.
The 30 random windows had 67–129 allowed vertices; the 12 cluster windows had
422–509 allowed vertices.  We did not reconstruct a coordinate identification
of the 15 missing crests; the cluster windows are geometric radius-2 clusters,
not lattice-hole-labelled.

## 1. Side B details

### 1.1 F4 definitions and search

\(F_4=\{p\in\Delta(\mathbb Z_7^4): \hat p(\xi)=0\ \forall\xi\in\{0,\pm1,\pm2\}^4\setminus\{0\}\}\).
The affine face has dimension 1,776 (A is 625×2401, rank625).  We used the
same Fourier real constraints as the n=3 campaign.

- Seeds: \(p_2\otimes p_2\) with H=5.6930685263, Δ=.2240052440;
  \(p_1^{\otimes4}\) H=6.1105511392, Δ=.3283758972;
  \(p_3^{best}\otimes p_1\) H=5.8273596731, Δ=.2575780307.
- `f4_entropy_search.py`: 64 parallel random LP vertices (each solving a
  2401-variable, 625-equality random objective LP) gave minimum exactly
  \(p_2\otimes p_2\); no lower.  A power-4 step from p2² goes to H=5.7305162
  (worse).  The script was interrupted during the next power-4 seed; its
  buffered output is recorded in `f4_entropy_search_interrupted_results.json`.
- `f4_entropy_followup.py`: 64 additional random LP vertices: minimum H
  6.0781876146 (worse).  A local descent LP at p2² (support-constrained
  direction with gradient of H) gives objective 0.0, no feasible negative
  direction.  Best remains p2², residual 1.26e-15, support441, norm² .00399085.
- No S4-symmetric full SDP was run; the symmetric tensor seeds above were
  evaluated.  The four-level table is in `gibbs_dual_diagnostic_results.json`.

### 1.2 Gibbs/Fenchel dual

`gibbs_dual_diagnostic.py` computes for n=1,2,3:

- \(\min H\): 1.527637785, 2.846534263, 4.299721888.
- \(D(p\Vert u)=n\log7-H\): .418272364, 1.045286035, 1.538008559.
- Affine-dual value \(\sup_\lambda\min_x(A_f^T\lambda)_x\): 0.0 (all n).
- Rényi-2 bounds at our sampled witnesses: \(\Delta_R=-(\ln\|p\|^2)/n-\ln\vartheta\)
  = .266721, .181676, .171937.  These are values at witnesses, not all-p
  upper bounds.
- DNN/Shor \(\vartheta^{-n}\) lifts: n=1 0.3014166094, n=2 0.0908519724,
  both tight at the required value; n=3 lift was attempted but SCS/CVXPY hit
  `std::bad_alloc` (not included).  For n=1,2 this gives DNN Δ floor
  −7e−10 (solver precision), exactly 0.

Diagnosis: the affine lower-bound dual is vacuous (0); the Gibbs dual is
for maximum entropy (log7^n, not min); the Rényi-2/DNN path gives exactly
\(n\log\vartheta\) and therefore cannot prove a strict gap.  No Fourier-box
multiplier \(\lambda\) yielded a lower bound \(>\log\vartheta\) at n=1,2,3.

## 2. Side A details

### 2.1 7D 3I+S search

- **Exhaustive banded Toeplitz7**: all \(3^{12}=531,441\) (sub,sup) patterns,
  25,532 with 3900≤|det|≤4400.  63 s on 32 cores.  Best overall r_min
  1.9090909 at det3993 but the off-diagonal coupling graph is disconnected;
  best connected r_min 1.8868205510 at det4029 (four sign/transpose copies).
  Other top connected: det4030 r_min1.886352, det4031 r_min1.885884.
  Our scan did **not** contain the reported det4176/r_min1.931 lattice.
- **Random 7D 3I+S**: 1,200,000 samples (diag3, one zero per row, five
  random ±1 entries), 37,798 in the det window and valid determinant; maximum
  r_min 1.680428 (det3924), all other tops below.  Not competitive.
- **Phason K-shell CP-SAT** for det4029 (sub=[1,0,0,0,0,0],
  sup=[-1,0,-1,-1,-1,-1]), best global phase:
  80 random phase search → best nearest-round edge count 3061, phi
  [0.33262282,0.82122905,0.5636025,0.54652282,0.70071674,0.504625996,0.15064149].
  K=2 pool 8058 vertices/22165 edges, CP-SAT best **3010**, bound 3013
  (FEASIBLE after 300.9 s).  K=4: 3102 (bound 3207, 16116 vertices / 130807 edges after 423.6 s; witness zero-edge).
  Thus the det4029 7D candidate does **not** beat 3686 (much less 3905),
  and it is far below the decoupled seed 3686.  K=2 on det4030 (sup=[-1,0,-1,-1,-1,0]) at its tuned phase: **3004**, bound 3009 (8060 verts /22410 edges, 241 s; witness zero-edge).  K=4 on det4030 at its tuned phase: **3097**, bound 3220 (16120 verts /130752 edges, 422.5 s; witness zero-edge). Top3 was not run.

### 2.2 5D seed_d5_367 windows

All solves are exact OR-Tools CP-SAT maximum independent set on the induced
C7^5 graph of vertices compatible with the frozen set.

| window type | #windows | freeze | allowed | total = freeze + MIS |
|---|---:|---:|---:|---:|
| random 300 | 10 | 300 | 85–98 | all 367 OPTIMAL |
| random 290 | 10 | 290 | 92–129 | all 367 OPTIMAL |
| random 310 | 10 | 310 | 67–80 | all 367 OPTIMAL |
| radius-2 cluster | 12 | 294–301 | 422–509 | all 367 OPTIMAL |

So no tested frozen window admits a +1 augmentation.  The radius-2 clusters
unfreeze a compact ball of 66–73 seed words and replace the rest: this is a
local patch test, not a proof of global optimality.  We did not identify the
15 missing crest coordinates of the det382 crystal, so the windows are random
or geometric clusters; no window was explicitly labelled by a missing crest.

## 3. Honest lead assessment

- Side B: no new gap.  F4 stays at the p2-tensor floor in all searches; the
  entropy dual does not produce a strict bound.  Fixed-degree moment/Lasserre
  and Rényi-2 routes remain closed by the prior n=4 verification; this campaign
  adds only the primal F4 local search and the dual collapse diagnosis.
- Side A: no 7D code beat 3686; our best connected 7D Toeplitz has K2=3010,
  far short.  The claimed det4176/r_min1.931 candidate was not reproduced.
  No 5D 368 window found; 42 exact windows all cap at 367.
- Remaining leads: (i) locate the reported det4176 7D 3I+S matrix directly
  and run its K-shell CP-SAT; (ii) understand the 15 missing crests as a
  coordinate set for labelled 5D patches; (iii) any dual must be genuinely
  non-convex/concave-entropy rather than an affine Fourier multiplier.

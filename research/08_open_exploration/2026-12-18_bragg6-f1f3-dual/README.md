# Coupled 6D Bragg search on \(C_7^6\) and F1/F2/F3 dual checks

| Field | Value |
| :--- | :--- |
| Status | **closed — no 1109 beat; new 1099 Bragg witness; F1/F2 Lasserre lead; F3 record 0.233979 > floor** |
| Started | 2026-12-18 |
| Question | Coupled 6D \(3I+S\) Bragg search on \(C_7^6\) (beat 1109 / approach 1196) and minimal beyond-DNN F1 dual / F3 entropy floor |
| Files | `checks/seed_xray.py`, `bragg6_search.py`, `bragg6_phase_multi.py`, `bragg6_ejection.py`, `bragg6_tabu.py`, `f_lasserre.py`, `f3_entropy_search.py`, `f3_entropy_sample2.py`, `f3_entropy_refine.py` |

## 0. One-screen answer

**Side A (construction).** No new global \(C_7^6\) record: 1109 stands.
The best genuinely coupled 6D Toeplitz \(3I+S\) crystal found is det 1296,
\(r_{\min}=1.944444\), and its phason-CP-SAT values improved

\[
K=2: 1089 \;(1076\text{ at the first phase}),\quad
K=4: 1096,\quad K=8: 1099
\]

(CP-SAT bounds 1135 at K=4, 1211 at K=8; n=1296 sites).  The 1099-code is a
zero-edge witness (`witness_toeplitz_bestphase_K8.npy`).  It is 10 short of
1109 and 97 short of 1196, so the coupled-lattice route did **not** reach the
certified-floor target in this test.  A full 64-corner 1-out/2-in scan and a
200-step 1-swap tabu walk from the K=8 witness gave no augmentation (details
below).

The d6 and d7 seeds are both Fourier-decoupled, as suspected:
- d6 top nonzero pair is the pure last-coordinate mode \((0,0,0,0,0,\pm3)\);
  the first 12 of the top 13 unpaired nonzero pairs live entirely in the
  first-five-coordinate block.  First mixed pair: rank 13 of the top 40.
- d7 top 14 unpaired pairs split between the first-five and last-two blocks;
  first mixed pair: rank 16.  So **yes, seed_d7_3686 is similarly decoupled**.

**Side B (dual).**
- At \(F_1\), the **level-2 Lasserre** SDP gives \(\mathbf{0.285714235}\approx2/7\),
  strictly below \(\vartheta^{-1}=0.301416609\).  Level-3 gives
  \(0.238095257\approx5/21\), level-4 \(0.23343161\); level-1 is unbounded.
  So level 2 is the smallest Lasserre level that beats the DNN/Shor value.
- The natural F2 lift (same level-2 Lasserre) gives
  \(\mathbf{0.086292126}<\vartheta^{-2}=0.090851972\), with the known feasible
  point \(0.063173156\) inside the bracket.  Thus the lift is strictly below
  the trivial quadratic value, but still above the known maximum.
- At \(F_3\), a new point was found:
  \[
  H=4.299721888258,\quad \Delta_3(u_1)=0.233978741839,
  \]
  improving the previous record \(H=4.3293920390,\ \Delta=.2438687921\).
  It is still **above the \(p_2\)-tensor floor \(0.224005244\)** by .0099735.
  A larger 5000-vertex sample plus power-4 ascent found only 4.31857; refinement
  from the best point did not improve it.  No certified branch-and-bound
  lower bound was produced; the global floor remains numerical/open.

## 1. Side A — seed X-ray and 6D Bragg search

### 1.1 Corrected d-dimensional seed FFT

The first quick X-ray used a 1-D FFT of the flattened seed array; that was a
bug and was replaced by `np.fft.fftn` on shape `(7,)*d` (see
`seed_xray.py`).  Correct results (`seed_xray_results.json`):

| seed | M | top nonzero unpaired modes (mode, power) | block |
| :--- | ---: | :--- | :--- |
| d4 108 | 108 | (0,1,-1,3) 5466.9; (-3,1,0,1) 5466.8; ... | — |
| d5 367 | 367 | (0,1,3,-1,1) 61197.5; (1,3,-1,-1,0) 59790.7; ... | — |
| d6 1109 | 1109 | **(0,0,0,0,0,3) 567333.4**; (-2,2,-2,2,-2,0) 348816.5; ... | top 12/13 pairs in first5-only block; first mixed at rank 13/40; block non-DC energy fraction 0.26624 |
| d7 3686 | 3686 | (0,0,0,0,0,1,3) 6515202.7; (0,0,0,0,0,-3,1) 6193964.6; ... | top 14/40 pairs in first5 or last2 blocks; first mixed rank 16; block fraction 0.16063 |

The d6 seed's first block is literally the d5 seed data (coords 1-5), plus a
pure mode in the last coordinate; d7 splits as first5/last2 blocks.  This is
the Fourier evidence behind the "not a coupled 6D crystal" statement.
The block energy fractions are small in the AC sense (0.266 and 0.161); the
decoupling is supported by the **top-mode coordinate support**, not by a
majority of total Fourier energy.

The old `mixed_bragg5d.cpp` literal labelled "B4_toep (det=109)" is actually
det 103.  The corrected tridiagonal det-109 matrix used in our check is
`[[3,1,0,0],[-1,3,1,0],[0,-1,3,1],[0,0,-1,3]]`, with
\(r_{\min}=1.926606\).  The B5 matrix \(3T+T^2-T^3-T^4\) has det 382.

### 1.2 The coupled 6D Toeplitz crystal

The candidate used is the old Stage-4 best banded Toeplitz (log entries
`sub/sup=[1,1,0,1,0,0,-1,0,-1,0]`, read reversed):

```
[[3, 0,-1, 0,-1,0],
 [0, 3, 0,-1, 0,-1],
 [1, 0, 3, 0,-1, 0],
 [0, 1, 0, 3, 0,-1],
 [1, 0, 1, 0, 3, 0],
 [1, 1, 0, 1, 0, 3]]
```

det 1296, r_min 1.944444, n_lt2=38.  Its off-diagonal support is connected
(no coordinate block decomposition).  Phase tuning: 300 random six-phase
shift vectors, best nearest-rounding edge count 566; a second 80-phase scan ran
CP-SAT on 38 phases.  `K` is the number of best floor/ceil corners per Bragg
site (i.e. the multi-candidate "harmonic shell"); CP-SAT enforces at most one
candidate per site.

| shell | vertices/edges | best | CP-SAT bound | time | status |
| :--- | ---: | ---: | ---: | ---: | :--- |
| K=2, phase 566 edges | 2592 / 5143 | 1076 | 1076 | 6.1 s | OPTIMAL |
| K=2, 38-phase scan | 2592 | **1089** | 1089 | 0.2–3.7 s each | OPTIMAL |
| K=4, best phase | 5184 / 32759 | **1096** | 1135 | 600.4 s | FEASIBLE |
| K=8, best phase | 10368 / 183554 | **1099** | 1211 | 901.6 s | FEASIBLE |

The K=4 and K=8 rows are lower bounds from CP-SAT within the chosen shell,
not exhaustive optimum certificates for the full torus.  The 1099 witness has
zero edges (verified independently in `save_result`).
The previous Stage-4 maximum from this Toeplitz candidate was 1091 (K=2), so
1089→1096→1099 is a modest improvement inside the Bragg family, but it does
**not** beat the global 1109 seed.

### 1.3 Random coupled 6D 3I+S sweep

2500 accepted random sparse candidates \(B=3I+S\) (diagonal 3, four random
\(\pm1\) off-diagonals and one zero per row; \(|det|\in[1220,1450]\), not
divisible by 7).  Top eight by \(r_{\min}\):

| rank | det | r_min | best K=2 |
| ---: | ---: | ---: | ---: |
| 1 | 1240 | 1.7500 | 736 |
| 2 | 1256 | 1.7166 | 763 |
| 3 | 1280 | 1.7062 | 741 |
| 4 | 1398 | 1.6924 | 759 |
| 5 | 1296 | 1.6852 | 742 |
| 6 | 1296 | 1.6852 | 758 |
| 7 | 1256 | 1.6831 | 758 |
| 8 | 1248 | 1.6827 | 738 |

These random sparse matrices all had \(r_{\min}\le1.75\), far below the
Toeplitz crystal 1.9444, and their K=2 CP-SAT values remain ≤763.  They are
valid records but not leads.  (A separate 81-candidate local sample saw the
same r_min ceiling, 1.67.)

### 1.4 Repair attempts from the K=8 witness

- **1-out/2-in exact scan** in the 64-corner universe (76,189 vertices,
  75,093 outside S): no outside vertex with 0 blockers; 203 with exactly one
  blocker across 181 blocker groups (max group 4), and no nonadjacent pair
  sharing a blocker.  So no direct 1-out2-in augmentation exists in this shell.
- **1-swap tabu walk**: 200 random single-blocker swaps in the same universe
  (starting from the 1099 witness), with a check for a free addition after
  every swap; size stayed 1099 throughout (c1 count ~150–166).  No increase.
- No full Kempe chain or C implementation was completed; the scans above are
  NumPy exact blocker computations.  The "second harmonic" was implemented as
  K=2/4/8 floor/ceil candidate shells with six independent phase coordinates,
  not as an explicit optimisation of 2K Fourier coefficients.

## 2. Side B — beyond-DNN on F1, lift to F2, and F3 entropy

Definitions as in the prior campaign: \(F_n\) = simplex slice with all Fourier
coefficients in \(\{0,\pm1,\pm2\}^n\setminus\{0\}\) zero.  We parameterize
\(p=p_0+Bt\) with \(p_0=\text{uniform}\) and \(B\) a nullspace basis of the
linear constraints; for n=1 the affine dimension is 2, n=2 is 24.

### 2.1 Lasserre order-2 on F1

The order-2 moment SDP (monomials in t of degree ≤4; moment matrix
\(M_2(y)\succeq0\), localizing matrices \(M_1(g_jy)\succeq0\) for the seven
simplex facets \(g_j(t)=p_j\ge0\)) gives:

| order | bound on \(R_1=\max_{F_1}\|p\|^2\) | note |
| :--- | ---: | :--- |
| 0/DNN | 0.301416609 | prior DNN/Shor lift, tight at \(\vartheta^{-1}\) |
| 1 | +∞ | unbounded (moment relaxation not yet bounded) |
| **2** | **0.285714235** | ≈ 2/7, strictly below \(\vartheta^{-1}\) |
| 3 | 0.238095257 | ≈ 5/21 |
| 4 | 0.23343161 | SCS `optimal_inaccurate`, approaching true 0.230851008 |

So **order 2 is the smallest useful finite Lasserre level** and gives a
beyond-DNN upper bound strictly below \(\vartheta^{-1}\).  The SDP is numeric
(SCS); no rational certificate was extracted.

### 2.2 Natural F2 lift

The same order-2 SDP on the 24-dimensional F2 affine face gives

\[
0.0631731563 \;\le\; R_2 \;\le\; \mathbf{0.0862921263} \;<\;
\vartheta^{-2}=0.0908519723.
\]

The lower end is the prior feasible witness and the upper end is SCS
(`optimal`, 12.2 s, 20,475 moments, 325×325 moment matrix, 49 localizing
25×25 blocks).  Thus the lift **does** strictly beat the trivial
\(\vartheta^{-2}\) value.  This is a numerical finite-n SDP bound; no
submultiplicativity or all-n consequence was proved.

### 2.3 F3 entropy: new record but still above the p2 floor

Prior record: \(H=4.329392038989\), \(\Delta_3=0.243868792083\) (at the norm
maximizer).  New multi-start run:

- 2500 random LP vertices; power-sum ascents from the lowest-entropy seeds;
  SLSQP polish;
- best **power-4 seed 13**: \(H=4.299721888258\),
  \(\Delta_3=0.233978741839\), support 125, \(\|p\|_2^2=0.016348869\),
  Fourier residual \(5.59e-14\);
- a second 5000-vertex sample with power-4 ascent from the top 120 seeds found
  only \(H=4.318569914\);
- refinement from the best point (powers 5..32, 1500 random tilts, SLSQP)
  did not improve it.

Compare: the \(p_2\)-tensor floor \(0.224005244\) (numerical conjecture).
The new point is still above it by \(.0099735\).  So the answer to the
question is **no break below the floor**: the floor survives, while the
finite-n entropy record improves from .243869 to .233979.  This is a
multi-start/local result, not a certified global minimum or branch-and-bound
lower bound.

## 3. Bottom line and next targets

- Side A: no new global record and no 1109 beat.  The 6D Toeplitz 3I+S
  phason route tops out at **1099** in our K=8 shell (1096 at K=4).  To beat
  1109 one needs a different crystal or a much larger/different phason
  candidate set; random dense 3I+S candidates are not competitive.
  K=8 CP-SAT bound 1211 is above 1196, so that shell cannot certify the
  target either way.
- Side B: a genuine **new algebraic lead**: level-2 Lasserre beats DNN on
  F1 (2/7 < theta^{-1}) and its F2 lift beats theta^{-2} (0.08629 < .09085).
  The remaining question is whether the level-2 sequence is bounded by a
  submultiplicative point below theta^{-n} for all n; no all-n statement is
  proved.
- F3 entropy record improves to .233979, but remains above .224005; no break.

# c7-a-w5 — Phase 2: sharp G_p certification and independent G_p search

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-2 task:** task-62.
**Write scope:** `runs/phase2/pod_a_algebraic/agents/c7-a-w5/` only. **Focus:** ONLY `G_p`; no Theta_box.
**Status:** FINAL. No sub-theta `G_p` candidate found; exact rational certifier built and exercised.

Ground truth: `3.2588407547461085 <= Theta(C7) <= theta(C7)=3.3176672073940954`.
`G_p(C7)=inf_{d,M} sum sigma_i(M)^p / d`, M a d-representation of C7
(`M_vv=I_d`, `M_uv=0_d` ordered non-edges u!=v). Window:
`3.2588407547461085 <= G_p(C7) <= (7/2)*2^p`; every clique-bound value is > 3.5 > theta.

## 0. One-screen results

1. **Standalone sharp rational/interval certifier** (`scripts/sharp_certifier.py`,
   CLI `scripts/certify_matrix.py`): verifies `M_vv=I_d`, non-edge blocks=0 exactly
   over `Fraction`; computes exact rational rank factorization `M=B X`; forms exact
   PSD `K=XX^T B^T B`; exact characteristic polynomial (Faddeev-LeVerrier), squarefree
   decomposition, Sturm isolation of all nonzero squared singular values into rational
   intervals; propagates `lambda^(u/(2v))` with integer nth roots; compares `G_p` to a
   rigorous rational enclosure of `theta(C7)` from Machin's pi + Taylor cos
   (width `3.73e-61` at 60 bits). No floats in any bound. Certifies `<theta` or `>=theta`.
2. **Exact d=2 clique witness `N_7`** certified at p=1/200,1/20,1/5,1/2:
   `G_p(N_7) = (7/2)*2^p` to interval widths `~3e-15`, all **above theta**
   (3.5121511197833 at p=.005, 3.62342723344, 4.02044424249, 4.94974746831).
   `N_7^2=2N_7`, trace14, rank7, singular values exactly `2 (x7), 0 (x7)`.
3. **Certifier exercised on non-clique candidates:** rational similarity
   `D N_7 D^{-1}` (non-integer rational) certified `G_{1/200} in [3.515837607119,3.515837607221]`
   > theta; full-rank integer d=2 candidate (rank14) certified
   `G_{1/200} in [7.0055344589,7.0055344654]` > theta. w1 Phase-2 saved 0/1 candidates
   (rank7, exact matrices) certified above theta at p=.02/.1/.5 (read-only recheck).
4. **Independent search (d=2,3; all above theta):** 920 random integer/small-integer/
   rational block matrices (dense, sparse, rank-1, Gaussian, similarity) best min-over-p
   **3.516556** (> clique 3.512151); sparse-support patterns best 6.0050; D7-symmetric
   real block-circulant d=2 best = clique 3.512151, d=3 best 6.785 (p=.005); general
   d=2 gradient best 6.50 (rank-deficient issue); 300 similarity `D N_7 D^{-1}` samples
   best 3.512748 > clique; gradient optimization over the full block-diagonal
   similarity family (7 arbitrary 2x2 real blocks) converges to the clique witness /
   stays above it at all p. Integer candidate best 6.502263 (rank13) exact-certified
   above theta at p=1/200 and 1/20. **No sub-theta candidate found.**
5. **Exact small-singular-value profile analysis** (`outputs/profile_analysis.json`):
   for d=2 rank7, one large value + six tiny eps: to beat theta at p=.005 need
   `eps < ~2e-6`; at p=.02 need `eps < ~0.027`; at p=.05 need `eps < ~0.175`
   (k=1; k>=2 thresholds much smaller or impossible). Profile frontier alone cannot
   exclude sub-theta; a structural bound forcing singular values away from 0 is needed.
   If one proves `prod_{i=1}^7 sigma_i(M) >= 2^7` for rank7 d=2 reps, AM-GM gives
   `G_p >= (7/2)2^p` (clique optimal in rank-7 class); all 120 lead Phase-2 rank7
   samples have pseudodet >= 127.9999977 (numerically consistent with 128).
6. **Sibling rechecks (read-only): all present outputs PASS** (`w1,w2,w3,w4,lead`);
   details and the w3/lead zero-singular-value numerical artifacts are in §5.

## 1. Sharp certifier: method and receipts

Files: `scripts/sharp_certifier.py`, `scripts/certify_matrix.py`,
`outputs/certify_clique_N7.json` (exact rational bounds; 158 KB),
`outputs/certify_rational_similarity_d2.json`, `outputs/certify_integer_rank14_d2.json`.

Method (all exact `fractions.Fraction`):
1. structure check: `M[v*d+a][v*d+b] = delta_ab` for every diagonal block; all blocks on
   ordered non-edges `(u,v)` with `u!=v, (u-v)%7 not in {1,6}` are zero.
2. rank factorization: Gaussian elimination on `M`, pivot columns `P`; `B=M[:,P]`
   (n x r full column rank); solve `B X[:,j]=M[:,j]` for all j -> `M=B X` exact.
3. `K = X X^T B^T B` (r x r rational symmetric PSD); its eigenvalues are the squares
   of the nonzero singular values of M (AB/BA nonzero spectrum).
4. characteristic polynomial of K by Faddeev-LeVerrier; squarefree decomposition
   `p = prod f_i^i`; each `f_i` squarefree, roots isolated into disjoint rational
   intervals by Sturm bisection on `[0, trace(K)+1]`.
5. singular values `sigma = sqrt(lambda)` bounded with integer `isqrt`; for rational
   `p=u/v`, `sigma^p = lambda^(u/(2v))` bounded with integer nth roots.
6. theta interval: `pi` via Machin `pi/4=4 atan(1/5)-atan(1/239)` with alternating-series
   error bounds; `cos(pi/7)` via alternating Taylor with explicit Lagrange remainder;
   `theta=7c/(1+c)` monotone. At 60 bits width `3.73e-61`.
7. result flags: `certified_below_theta` iff upper endpoint < theta lower rational;
   `certified_above_or_equal_theta` iff lower endpoint >= theta upper rational.

CLI: `python3 -B -W error scripts/certify_matrix.py --json <matrix.json> --p 1/200,1/20 --out <receipt.json>`
(JSON `{"d":D,"M":[[int/"num/den",...]]}`; rational strings supported). Also accepts
integer `.npy` matrices with `--npy/--d`.

Exact verification outputs:
- `certify_clique_N7.json`: structure valid; rank 7; p=1/200 G in
  `[3.512151119783259,3.512151119783262]`; p=1/20 `[3.623427233444821,3.623427233444824]`;
  p=1/5 `[4.020444242489623,4.020444242489625]`; p=1/2 `[4.949747468305832,4.949747468305835]`;
  all `certified_above_theta=True`, `certified_below_theta=False`.
- `certify_rational_similarity_d2.json`: valid non-clique rational matrix;
  p=1/200 `[3.515837607119465,3.515837607221329]`, p=1/20 `[3.661825111601501,3.661825111703365]`.
- `certify_integer_rank14_d2.json`: valid integer matrix rank14; p=1/200
  `[7.00553445890546,7.00553446542472]` above theta.
- w1 0/1 matrices (read-only, in recheck): all valid d=2 reps rank7, certified above
  theta at p=.02 (lower >=3.548858175), p=.1 (>=3.751207117), p=.5 (>=4.949747462).

## 2. Independent G_p search (families + outcomes)

`scripts/search_gp_phase2.py` -> `outputs/search_gp_phase2.json`, `.log`;
`scripts/similarity_gradient.py` -> `outputs/similarity_gradient.json`.

| family | samples | best min-over-p value | vs clique / theta |
|---|---:|---:|---|
| random integer/small-int/rank-1/Gaussian/similarity blocks d=2,3 | 920 | 3.516556 (d=2, similarity-like) | > clique 3.512151 > theta |
| sparse support patterns (k=1..14 active ordered edges, entries {-1,0,1}) d=2,3 | 1120 | 6.005004 | > theta |
| D7-symmetric real block-circulant gradient d=2 | 4 p x starts | 3.512151 (= clique) | > theta |
| D7-symmetric real block-circulant gradient d=3 | 4 p x starts | 6.7853 (p=.005) | > theta |
| general d=2 real edge-block gradient (analytic SVD) | 3 p x 4 starts | 6.5007 (random basin) | > theta |
| similarity D N7 D^-1 random samples | 300 | 3.512748 | > clique > theta |
| similarity family gradient (7 arbitrary 2x2 real D blocks) | 4 p x 3 seeds | 3.512151 (clique; never below) | > theta |
| PSD weighted-clique polytope LP vertices (Phase-1 + Phase-2) | 120 + w4 | = clique bound | > theta |
| best small-integer candidate saved (`best_integer_candidate.json`, rank13) | — | 6.502263 | exact certified > theta |

Notes:
- General d=2 gradient with analytic SVD derivative is ill-conditioned near rank
  deficiency for p<1 (zero singular values have infinite derivative; small perturbations
  create sigma^p~0.9 contributions), so random full-rank starts stay in the
  high-rank basin (~6.5). Structured rank-7/similarity families are the meaningful tests
  and all converge to or stay above the clique witness.
- w4 Phase-2 README reports one "improved" flag at d=5, p=.5: 6.179899 -> 6.099162,
  still far above clique 4.949747 and theta.

## 3. Small-singular-value profiles and exact clique witness / Phase-1 window

`scripts/profile_analysis.py` -> `outputs/profile_analysis.json`.
For d=2 minimal rank 7 (H_f(C7)*2=7), trace=14 implies `sum sigma_i >= 14`. Model
profile `k` values `a`, `7-k` values `eps`, with `k a + (7-k) eps = 14`. Threshold
`eps*` below which `G_p=(k a^p+(7-k)eps^p)/2 < theta`:
- p=.005: k=1 `eps* = 2.4e-6` (k>=2 `eps*` essentially 0 or far smaller);
- p=.02: k=1 `0.02689`; k=2 `0.00958`; k=3 `0.00227`;
- p=.05: k=1 `0.17466`; k=2 `0.09071`; k=3 `0.03806`;
- p=.1: k=1 `0.31910`; k=2 `0.18437`; k=3 `0.09024`;
- p=.5: k=1 `0.26982`; k=2 `0.08073`.
Thus beating theta at all p needs some singular values forced extremely close to 0
(or a non-rank7 high-rank profile, where more small values also must be tiny). Rank-7
manifold sampling (lead, independently rechecked) gives singular values all near 2 and
pseudodet >= 127.9999977 ~ 2^7; if one proves product >= 2^7 for all rank7 d=2
representations, AM-GM immediately gives `G_p >= (7/2)2^p` (clique optimal in rank7).
Phase-1 window: `[Theta_lower=3.2588407547461085, (7/2)2^p]`; the exact clique witness
upper bound is `(7/2)2^p > 3.5 > theta` for every p>0, so it never touches theta; gap
theta to limit 3.5 is 0.1823327926. Open window for all p in (0,1).

## 4. Prior-art status for G_p

- **G_p is new from Phase 0 (w4)**, together with single-matrix `F_p` and Hermitian `H_p`:
  classical block/fractional Schatten-p fitting functional interpolating `H_f` (p->0) and
  n (p>=1); laws normalization/submultiplicativity proved there. Phase-1/2 files are the
  first computations/certificates for it.
- Prior Stage-18/27 Schatten work (`Stage18 spectrum_r1.md` Thm B-NG1: Schatten-S_p
  orthogonal-projection collapse for p>=1) concerns a different operator-projection
  object and p>=1; it is not G_p and does not cover p in (0,1).
- Prior fractional Haemers: `H_f(C7;F)=7/2` all fields (Bukh-Cox; cycle21 A21.1);
  `minrank(C7)=4`, `minrank(C7^2)>=12`; tracial Haemers (Gao-Gribling-Li
  arXiv:2107.02567) equals k+1/2 on odd cycles =7/2, no improvement.
- External `O_p(G)` (arXiv:2612.15316) is the entanglement-assisted / Hermitian trace-norm
  Schatten-p variant; no C7 computation or `G_p>=H_f` theorem there.
- No prior `G_p` below-theta candidate or `G_p>=H_f` theorem found in the read record.

## 5. Read-only sibling rechecks (Phase 2, plus Phase-1 w4 context)

`scripts/recheck_phase2_peers.py` -> `outputs/recheck_phase2_peers.json`, `.log`.
All present deliverables checked read-only; statuses:
- **c7-a-w1 PASS**: rank7 manifold best min-over-p 3.512175 > theta; perfect-matching
  search (16,640 matchings) best per p >= clique, cycle type `(2^7)` best; rank-r
  samples best min score 4.010721 (rank8) > theta; 0/1 search best = N7=3.548858 at
  p=.02; saved 0/1 matrices exact-certified by our certifier above theta; general LBFGS
  log min best 3.548858 > theta.
- **c7-a-w2 PASS**: block-circulant d=2 ratios all 1.000000 (equal witness); symmetry
  general all best values > theta (min 3.623427 at p=.05); max ratio to witness
  1.83885 (worse); no candidate below theta.
- **c7-a-w3 PASS (with caveat)**: `d2_probe.json` raw scores include ~1e-16 zero
  singular values raised to p<1 (each ~0.48, adding ~3.4) and its `clique_x_check.obj_p02`
  accidentally uses exponent 0.2, so reported "clique" 4.4836 is not G_p. Recomputing
  with threshold 1e-8 gives best = clique bound exactly at p=.02,.1,.3,.5,.8 (all
  above theta); min_sigma7 best 0.616958 on full-rank (14 nonzero) matrices; no
  sub-theta candidate.
- **c7-a-w4 PASS**: round2 d2 improved=false all p, min value 3.512151 > theta;
  round2 dims only d=5,p=.5 improved 6.1799->6.0992 (still > theta); Hermitian no
  improvement (min 3.548858); rank-target profiles min 5.755339 > theta; lower-bound
  relaxation min 4.711494 > theta; note `relaxation_global.json` values
  3.0009..3.6195 are a *relaxed* object (not d-representation G_p candidates), do not
  beat theta as G_p. README/submission present.
- **lead PASS**: `gp_rank7_manifold.json` raw `G_p_.05` values include zero-singular
  contributions (~1e-16)^.05; recomputed with threshold 1e-9 gives best 3.512151
  (= clique) and all pseudodet >=127.9999977 ~ 128. `gp_d2_complex_search` best
  5.870937 > theta.
No sibling file modified; scripts that rewrite sibling outputs were not executed.

## 6. Missing lemmas / blockers

- `G_p(C7) < theta` remains open/not found. Need an explicit rational d-representation
  (any d) certified by the sharp certifier, or a proof of `G_p(C7) >= theta(C7)`
  (stronger `G_p >= H_f = 7/2`).
- **Minimal-rank class lemma:** for rank7 d=2 reps, prove `prod_{i=1}^7 sigma_i >= 2^7`
  (then AM-GM gives `G_p >= (7/2)2^p`, exact optimality of N7). Lead samples support
  pseudodet ~128; algebraic proof open.
- **Block-identity Schatten inequality** (w4 Phase-2 candidate): `sum sigma_i(M)^p >= d n^p`
  for all `n x n` with diagonal d x d blocks I_d, 0<p<=1; numerically supported, open;
  would imply `G_p>=7^p`, closing p >= log_7 theta ~ 0.6163.
- Structural constraints forcing small singular values away from 0 are absent in the
  profile relaxation (thresholds in §3); trace/Frobenius/rank alone are insufficient.

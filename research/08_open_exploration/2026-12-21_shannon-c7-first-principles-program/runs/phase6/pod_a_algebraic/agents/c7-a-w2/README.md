# c7-a-w2 — Phase 6: w3 top-k singular-product conjecture for C7 d-representations

**Agent:** c7-a-w2 (Pod A, lead c7-pod-a), Phase 6 / task-81, tree tree-6be26c8968d658d3.
**Scope:** `G_p(C7)` for `0<p<p*` via the top-k singular-product conjecture.
**Status:** no proof and no counterexample; numerical searches at d=1,2,3 and block-circulant d=2..7 found product >=1 with minimum 1.0 at the identity.

## 1. Conjecture (w3, Phase 5)

For every d-representation M of C7 (7x7 blocks of dxd, diagonal I_d, non-edge blocks zero,
edge blocks arbitrary complex):
  `prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1`.
If true, AM-GM on top k singular values gives `sum_i sigma_i^p >= k` for every p>0, hence
`G_p(C7) >= (7/2)` for all p>0, closing the entire G_p lower-bound programme (G_p >= H_f = 7/2
and G_p > theta). Product of *all* nonzero singular values can be <1 (w3 example), so the top-k
cutoff is essential.

## 2. Numerical searches (new this phase)

`scripts/topk_search.py`: general non-circulant d-representations with all 14 directed edge blocks
free, analytic-gradient L-BFGS-B on `sum_{i<=k} log sigma_i` from identity/random/sparse seeds;
plus Z7-translation-symmetric (block-circulant: 2 free dxd blocks) search d=2..7.

| class | d | k | min log product found | min product | violations |
|---|---:|---:|---:|---:|---|
| general complex | 1 | 4 | 0.0 (identity) | 1.0 | 0 |
| general complex | 2 | 7 | 0.0 (identity) | 1.0 | 0 |
| general complex | 3 | 11 | 0.0 (identity) | 1.0 | 0 |
| block-circulant | 2..7 | 7,11,14,18,21,25 | 0.0 each | 1.0 each | 0 |

Files: `outputs/topk_general.json`, `outputs/topk_general_d3.json`, `outputs/topk_blockcirculant.json`
(+ `.log`s). This confirms/extends w3's Phase-5 evidence: the minimum found is always the identity
(product 1); no representation with top-k product <1 was found up to d=3 general and d=7
block-circulant. All optimization is floating-point/nonconvex (upper values on the infimum of the
product, hence evidence only, not a proof).

## 3. Proof attempts / structural observations

- **Independent set gives 3d singular values >=1:** any independent 3-set S has principal submatrix
  `M[S,S] = I_{3d}`; singular-value interlacing gives `sigma_i(M) >= 1` for `i<=3d`, hence top-3d
  product >=1. The conjecture needs the extra `ceil(d/2)` singular values (indices `3d+1..ceil(7d/2)`).
- **Exterior power formulation:** `prod_{i=1}^k sigma_i(M) = || wedge^k M ||_op`, so the conjecture is
  `||wedge^k M|| >= 1`, equivalently (sufficient) some kxk minor has `|det| >= 1`. No proof that
  such a minor always exists; for d=1 random matrices had max 4x4 minor >=1 (not checked as a theorem),
  while a fixed-vertex principal minor can be <1 or zero.
- **Naive block-volume completion fails:** splitting vertices into independent `I={0,2,4}` (`U0`,
  dim 3d, principal block `I_{3d}`) and `W={1,3,5,6}` (induced `K2 + 2K1`), one might try to add
  `r=ceil(d/2)` vectors from `W`. The Schur complement is `S=Z-YX` (not `Z`); the graph/tilt terms
  `Y X` do not vanish. Random test: for d=1 the max 1x1 entry of `S` can be <1 (~0.97) while top-4
  product remains >1, so the Schur-complement-minor route is not automatic; for d=2,3 random
  max r-minor of S was >=1 in 50/50 samples per scale (unproved).
- **Perturbation/KKT:** identity is stationary (product 0 in log) and numerically the global minimum;
  no interior local minimum below 1 was found. A rigorous KKT/global-minimality analysis was not
  completed. Rank strata: rank-7 d=2 representations are similar to N7 (Phase-2), product top7=2^7;
  rank>=8 d=2 and d>=3 remain open.
- **Missing inequality:** prove `prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1` for every d-representation M
  of C7 (equivalently `||wedge^{ceil(7d/2)} M|| >= 1`). Candidate routes: a quantitative fractional-
  Haemers/exterior-algebra proof from the independent-set subspace and cycle structure; a
  determinant/minor lower bound; or a direct perturbation/global-minimum proof. No counterexample
  was found numerically.

## 4. Verdict

Conjecture remains open. No proof, no counterexample. All artifacts in this directory only.

# lq-p2-w17 — Subgroup-quotient discrete codes Z_7^10 / H (d=10)

**Status: computer-assisted (exact arithmetic); honest negative vs. target.**
Best exact verified code: **M = 79,233** points in `Z_7^10` (`H` dim 4,
`|H| = 2401`, 33 cosets), root `79233^(1/10) = 3.0895171475`.
Target was `M >= 135,093`; **not reached** (`meets_threshold = False`).
This is below the certified baseline `3.2588407547461085`, so it is NOT a
record and no corridor movement is claimed.

## Formulation

For `H <= F7^10`, `dim H = k`, let `B = {-1,0,1}^10` (closed C7-neighbourhood).
`C = union_{r in I} (r+H)` is zero-conflict iff

1. `H cap B = {0}`, and
2. `I` is independent in the Cayley graph `Cay(G, F)` on `G = F7^10/H`
   with forbidden set `F = image of B in G`.

Then `|C| = 7^k |I|`. For `k=4` (`|H|=2401`) the target needs `|I| >= 57`
(57*2401 = 136,857); the Lovasz-theta cap gives `|I| <= floor(vartheta_7^10 / 2401) = 67`.
For `k=3` (`|H|=343`) the target needs `|I| >= 394` (max ~471).

## What was done (all scripts in this directory)

- `quot.py`: F7 arithmetic, RREF, H cap B check, coset labels, image `F` of cube `B`.
- `explore1.py`, `analyze_H.py`: evaluate candidate H families (|F|, Fourier
  support, stabilizer K, base graph).
- `search_H.py`: random/local search over small-support 4-dim bases minimizing |F|.
  Best found valid H: `best_H_k4_s1.json`:
  RREF rows `[[1,0,0,0,0,2,6,0,0,5],[0,1,0,0,0,5,4,0,0,5],
  [0,0,1,0,0,0,3,0,0,1],[0,0,0,0,1,0,2,0,0,6]]`, pivots `[0,1,2,4]`,
  nonpivots `[3,5,6,7,8,9]`, `H cap B = {0}` (exact 7^4 enumeration of all 2400
  nonzero elements), `|F| = 9261`, `N = |G| = 7^6 = 117,649`, density 0.0787.
- `ig.py`: quotient-graph spectrum (6-dim FFT) and randomized greedy on `G`.
  Spectrum of best H (`spectrum_k4_best.json`): degree 9261,
  `lambda_min = -2475.5818`, `lambda_max = 9261`, only 343 nonzero eigenvalues.
  Hoffman bound `alpha <= N*(-lambda_min)/(d-lambda_min) = 24,815.5` (trivial/weak).
  Stabilizer calculation: Fourier support size 343, span rank 3 => subgroup
  `K` of order `7^3 = 343` with `K subset F`; graph is a lexicographic blow-up
  (K-cosets are 343-cliques) of a **base graph on 343 vertices** with connection
  set `Fbar = {-1,0,1}^3` (size 27, degree 26), i.e. the 3-cube graph `C7^3`.
- `base.py`: computes `K`, `Fbar`, base graph; HiGHS MILP (`scipy.optimize.milp`,
  120 s) returned objective **33** (time limit reached; matches the known exact
  `alpha(C7^3) = 33`, which certifies this base graph's alpha is at most 33 only
  via that known value, not via our MILP optimality proof). `base_graph.json`.
- `sample_H.py`: sampled 85 valid random small-support 4-dim H; 52 distinct
  (|F|, support) structures; rank distribution: 28 full rank 6, 12 rank 5,
  7 rank 4, 4 rank 3, 1 rank 2 (`sample_H_k4.json`, `sample_H_k4_rank.json`).
  Observed minimum |F| = 9261 (rank 3, C7^3 blow-up); rank-4 candidates have
  |F| 18963..29841, base `G/K` of size 2401 (degree 386..608), target would
  require an independent set of size >= 57 in that 2401-vertex base graph.
- `solve_base.py`: ILS (greedy + destroy/repair) on the lowest-degree rank-4
  base graph (`|F|=18963`, `N_base=2401`, degree 386): **best |J| = 20**
  (`M = 20*2401 = 48,020`) in 25 s / 88,908 runs (`best_base_I.json`).
  Not a proof of optimality; only a heuristic lower bound. No |J| >= 57 found.
- `finalize.py`: lifts the 343-vertex base independent set of size 33
  (`I_base` in `base_graph.json`) to one G-representative per K-coset
  (`I subset F7^6`, `|I| = 33`; exact pairwise difference check vs |F| = 9261:
  0 conflicts) and forms `C = pi_H^{-1}(I)` = 33 cosets of H = **79,233 points**.
  Write `witness_d10_H4_M79233.json` (2.5 MB), `coset_certificate.json`
  (full H RREF, F, K, base data, I) and `verification_discrete.txt`.

## Captured final outputs

```
H rows: [[1, 0, 0, 0, 0, 2, 6, 0, 0, 5], [0, 1, 0, 0, 0, 5, 4, 0, 0, 5],
         [0, 0, 1, 0, 0, 0, 3, 0, 0, 1], [0, 0, 0, 0, 1, 0, 2, 0, 0, 6]]
pivots [0, 1, 2, 4] nonpiv [3, 5, 6, 7, 8, 9]   |F| = 9261
H cap B = {0}: exact enumeration of 2400 nonzero elements ok
I subset G: |I|=33, exact pairwise difference check vs |F|=9261: 0 conflicts
lifted C size 79233
pod2_exact.verify_discrete(kdtree): {'ok': True, 'kind': 'discrete_z7', 'd': 10,
  'n': 79233, 'reason': 'ok',
  'methods': {'kdtree': {'ok': True, 'conflicting_pairs': 0}},
  'methods_passed': ['kdtree']}   t=71.34s (heavily loaded host)
sha256(witness_d10_H4_M79233.json) =
  02127460486fe2840acf28ceae94614f173f54df4fdfd77deeb3d0d9dd2f4311
check_bound: {'M': 79233, 'd': 10, 'beats_certified_baseline': False,
  'root_float': 3.089517147544579, 'threshold_d': 135093, 'meets_threshold': False}
```

Verification methods used: (i) `tools/pod2_exact.py verify_discrete` with
`methods=("kdtree",)` (exact integer coordinates; periodic `cKDTree`
`query_pairs(r=1, p=inf, boxsize=7)`); (ii) independent exact algebraic
certificate: `H cap B = {0}` by full 7^4 enumeration and `I` independent in
`Cay(G,F)` by pairwise digitwise differences (0 hits in F), which together
imply zero conflicts for `C = pi_H^{-1}(I)` (2401 points per coset, distinct).
The `bitset` method in `tools/pod2_exact.py` was intentionally not run for
d=10: it allocates `7^10` bool (~282 MB) plus roll copies and the shared host
was at load average >300; this is documented rather than hidden. The
campaign-root verifier was not run (hard-stop sync; M below threshold).

## Honest negative / blocker summary

- No valid H with dim 3 or 4 and an independent set in the quotient reaching
  the certified-baseline threshold was found.
- The best |F|-minimizing H family discovered (|F|=9261) is a blow-up of
  `C7^3` (`alpha=33`), yielding only M=79,233.
- Random small-support bases have much larger |F| (19k-37k) and their base
  graphs appear denser; heuristic independent-set sizes are far below 57 for
  rank-4 bases (best 20 on the lowest-degree sampled base).
- Structural insight: for any valid H, if K is the stabilizer of F in G, then
  `alpha(G,F) = alpha((G/K, Fbar))`, and every independent set uses at most one
  vertex per K-coset (K subset F). So `|I| = |J| <= alpha(base)`, NOT
  `|K|*|J|` (a naive full-preimage lift is invalid; checked explicitly:
  a wrong rank-4 full-preimage lift had 9,411,920 conflicts).
- No certified upper bound stronger than the trivial Hoffman bound
  (24,815.5 for best H) is claimed; the HiGHS MILP only establishes the
  base-graph value 33 together with the known exact alpha(C7^3)=33.

## Commands

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error explore1.py
$PY -B -W error search_H.py 4 400 1        # -> best_H_k4_s1.json (|F|=9261)
$PY -B -W error ig.py spectral             # -> spectrum_k4_best.json
$PY -B -W error analyze_H.py               # -> analyze_H.json
$PY -B -W error sample_H.py 4 25           # -> sample_H_k4.json
$PY -B -W error solve_base.py minF_rank4 25 1   # -> best_base_I.json (|J|=20)
$PY -B -W error finalize.py                # -> witness + coset cert + checks
```
(plus the one-off `base.py` run producing `base_graph.json`, `alpha_base=33`).

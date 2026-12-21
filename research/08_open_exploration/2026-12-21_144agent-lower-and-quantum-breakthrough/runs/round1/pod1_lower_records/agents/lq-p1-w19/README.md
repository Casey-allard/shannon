# lq-p1-w19 — d=8 fiber-release / slice-repacking local optimization from the M=12143 seed

**Pod:** pod1_lower_records (Pod 1, lower-bound records)
**Agent:** lq-p1-w19
**Assignment:** d=8 fiber-release / slice-repacking local optimization from the
read-only seed `seeds/d8_M12143.txt` (M = 12143).

## Headline result (honest status)

- **Best verified M at d=8: 12143** — the starting seed itself, re-verified
  here by two independent exact methods. **No improving 0-conflict point set
  (M >= 12144) was found.**
- M = 12143 is **NOT** a certified-baseline improvement: the minimal d=8
  packing to beat the certified baseline `3.2588407547461085` is **M = 12721**
  (exact check: `12143^8 < baseline^8 < 12721^8`; `12144^8 < baseline^8` too).
  The only exact statement is negative local-optimality evidence.
- Status: `computer-assisted (exact arithmetic)` for the verified negative
  evidence; no new witness file is written because no M >= 12144 witness exists
  in these runs.

## Seed verification (two methods + SHA-256)

Seed (read-only): `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d8_M12143.txt`

- loaded points: **12143**, all distinct, all coordinates in `[0,6]`, d=8.
- file SHA-256: `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`
- canonical (sorted points, comma separated, newline joined) SHA-256:
  `a6bffe581e6a5e9bf76baeb9f60379ae8925b8158d4d14774924883909fefe3a`
- Method A (big-integer bitmask over the 12143-point universe): per coordinate
  and value a Python big-int bitset of point indices; for each point intersect
  the three adjacent-value bitsets along all 8 coordinates; result must be
  exactly `{itself}`. Output: **0 conflict pairs, 0 bad points**.
- Method B (direct vectorized cyclic-coordinate Chebyshev pair test over all
  unordered pairs): **0 conflict pairs**.
- Also `profile_seed.py`: 0 conflict pairs, max conflict degree 0;
  `explore_pools.py`: **0 uncovered vertices** in `Z7^8` (the seed is a maximal
  independent set).

## Structure / release statistics (exact)

From `profile_seed.py` → `output_profile.json/.txt`:

- Coordinate marginals (counts over values 0..6):
  - x0: `[1817, 1492, 2178, 1492, 2178, 1492, 1494]`
  - x1: `[1859, 1468, 1835, 1835, 1494, 2184, 1468]`
  - x2: `[1502, 2168, 1510, 2142, 1502, 1817, 1502]`
  - x3..x7: all in 1662..1815 (balanced).
- For coordinates 0 and 1, **every occupied 1D fiber has exactly 1 point**
  (12143 occupied fibers, histogram `{1: 12143}`): a 1D-fiber release removes a
  single point.
- Pair-slice counts: pairs involving coordinates 0,1,2 have some empty cells
  (min 0, max 726–734); pairs among coordinates 3..7 have all 49 cells
  non-empty (min 190–208, max 292–330).

From `analyze_structure.py` → `output_structure.json/.txt`:

- Exact I-neighbour counts `cnt(q) = |N(q) ∩ I|` over all `7^8 = 5764801`
  vertices (closed `{0,±1}^8` box): min 1, mean 13.8201, max 55; on I every
  `cnt = 1`. Complete histogram in `output_structure.json`.
- `cnt = 1`: 14337 vertices = 12143 seed points + **2194 non-seed private
  neighbours**; these belong to **1866** seed points (group sizes:
  1→1540, 2→324, 3→2).
- `cnt = 2`: 41279 vertices over 32793 distinct seed-pairs (multiplicity
  histogram 1→25681, 2→6364, 3→143, 4→596, 5→2, 6→2, 7→5).
- Symmetry screening of the seed: coordinate-permutation stabiliser is
  trivial (only identity); no single-coordinate scaling `x_c -> u*x_c`
  symmetry (u ∈ {2..6}); no translation symmetry of Hamming weight ≤ 2.
  (So "multiple boundary seeds by seed automorphism" yields nothing non-trivial
  beyond affine coordinate transformations of the same code.)
- `explore_pools.py` → `output_pools.json/.txt`: single-slice release allowed
  pools `A(c,v) = Z7^7 \ (N7(S_{c,v-1}) ∪ N7(S_{c,v+1}))`:
  - coordinates 0,1,2: allowed pool 91994–231386 points (slice size 1468–2184);
  - coordinates 3..7: allowed pool 27787–38662 points (slice size 1662–1815).
  All pools are far too large to solve a max-independent-set exactly by naive
  branch-and-bound; they are reported as exact sizes only.
- Two-slice release allowed pools (freeing slices `(c,v),(c,v+1)`; each freed
  slice only constrained by the fixed slice at distance 2):
  - c=0: 169131–318851; c=1: 176005–342175; c=3: 81825–95188;
    c=5: 82455–96137. Not solved exactly.
- `explore_pools.py` also confirmed every 7-D slice is a maximal independent
  set inside its own `Z7^7` slice space (the earlier column `free_add` is
  `allowed − current`, with current ⊆ allowed).

## Exact release-and-repack (negative evidence)

`single_point_trades.py` → `output_single_point.json/.txt`:

- For each seed point p, the exact pool obtainable by removing p is
  `{p} ∪ {q : N(q) ∩ I = {p}}` (p plus its private neighbours).
- Exhaustive exact MIS on all 1866 pools with private neighbours: α = 1 in
  every case (`num_gain_groups = 0`, `best_gain = 0`); the remaining 10277
  points have pool `{p}` (α = 1 trivially). **No single-point release improves
  M = 12143.**

`trades_table.py 3` → `output_trades_K3.json/.txt`:

- Built the exact owner table `S(q) = N(q) ∩ I` for every vertex with
  `|S(q)| ≤ 3` and enumerated **every distinct owner set** R = S(q) of size 2 or
  3: **32793 pairs + 70961 triples = 103754 releases**.
- For each R, exact pool `pool(R) = {q : S(q) ⊆ R}` (union over all non-empty
  subsets of R) and exact MIS on the induced conflict graph (bitset B&B).
- Result: `gain_hist = {"0": 103754}`, `max_gain = 0`, `positives = []`.
  Pool size minus |R| ranged 1..16 (histogram in JSON). **No owner-set release
  of size 2 or 3 improves M = 12143.**
- Scope note: for |R| = 2 every pair not appearing as an owner set has pool
  exactly R plus private-neighbour cliques (at most one point each), so it
  cannot exceed |R|; the size-2 statement is therefore complete over all
  pairs. For |R| = 3 the enumeration covers all R that are themselves single
  owner sets S(q); triples that are only unions of several smaller owner sets
  (not equal to any single S(q)) were not exhaustively enumerated, and
  releases of size ≥ 4 were not exhaustively enumerated.

## Window-release screens (heuristic / partial exact)

`measure_windows.py` → `output_windows.json/.txt`:

- 312 deterministic windows: k-coordinate fibers (k=2,3,4), Hamming balls
  (r=1,2,3), cyclic boxes (h=1), asymmetric boxes. 205 windows evaluated after
  skipping empty or |R| > 4000 (e.g. 2-coordinate fibers have |R| ~200–360,
  pool ~800–14123); median pool 48.
- Greedy MIS on the 165 pools of size ≤ 500: 150 windows gain 0, 15 windows
  negative gain, **0 positive** (`num_positive_gain = 0`). This is a heuristic
  screen only, not exact negative evidence.

`exact_window_repack.py` → `output_exact_windows.json/.txt` (**PARTIAL**;
this run was interrupted by a harness restart and did not finish the window
list):

- exact bitset B&B (node limit 4,000,000 per pool) evaluated 13 windows:
  - 11 skipped as large (pool 673–14123);
  - 1 proved exact: `fiber2_c[0,1]_v[6,2]` k=8, pool=16, MIS=8, **gain 0**,
    nodes=221, proved=True;
  - 1 incomplete: `fiber2_c[1,6]_v[1,0]` k=216, pool=673, node limit hit at
    4,000,001 nodes with incumbent MIS=109 < 216 (gain −107, **not** proved
    optimal; no improvement found by the incumbent);
  - the remaining 300 windows were not processed.
- No positive gain appears in the saved partial output (`positives = []`),
  but this file must be read as partial negative evidence only.

## Files

Scripts (all runnable with the pinned interpreter, env lock, `-B -W error`):

- `common.py` — base-7 encoding / cyclic utilities.
- `profile_seed.py` — seed profile + O(M²) conflict check.
- `analyze_structure.py` — cnt histogram, owner structure, symmetry screen,
  two-slice release sizes.
- `explore_pools.py` — global uncovered count, 1D/2-slice release pools.
- `lns_engine.py` — release pool / conflict-adjacency / bitset MIS engine.
- `single_point_trades.py` — exact single-point release trades.
- `trades_table.py` — exact owner-set release enumeration (K from argv; K=3
  was run to completion).
- `measure_windows.py` — greedy window-release screen.
- `exact_window_repack.py` — exact window MIS repack (partial run saved).
- `verify_evidence.py` — independent two-method seed verification, hashes,
  JSON consistency and exact threshold comparison; exits 0 iff all checks pass.

Captured outputs: `output_profile.*`, `output_structure.*`, `output_pools.*`,
`output_single_point.*`, `output_trades_K3.*`, `output_windows.*`,
`output_exact_windows.*` (partial), `output_verify.*`, `output_pairslices.txt`,
`uncovered_idx.npy` (empty array, uncovered count 0).
The 34 MB regenerable pool cache `slice_allowed_pools.npz` was deleted after
extracting the statistics above; `explore_pools.py` recreates it in place.

Reproduction (from this directory):

```
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_evidence.py
```

and analogously `profile_seed.py`, `analyze_structure.py`, `explore_pools.py`,
`single_point_trades.py`, `trades_table.py 3`, `measure_windows.py`,
`exact_window_repack.py` (the last is long; the saved output is partial).

## Falsifier

- The seed claim is falsified if `verify_evidence.py` exits nonzero / does not
  print `ALL_CHECKS_PASS = True` (or if the seed file SHA-256 differs from
  `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`).
- The "no improvement found" negative evidence is falsified by any explicit
  zero-conflict `Z7^8` point set with M >= 12144 passing two-method exact
  verification, or by re-running `single_point_trades.py` /
  `trades_table.py 3` and finding `num_gain_groups > 0` / `max_gain > 0`.
  A witness beating the certified baseline would need M >= 12721.

## Closed-bucket check

Closest map buckets: 27 (fixed-level Terwilliger / Lasserre upper bounds) and
28 (rank/entanglement upper bounds). This work makes **no upper-bound claim**
and revives no closed engine; it is only a constructive finite-`Z7^8`
independent-set witness search plus exact local-release statistics, all inside
the campaign root and below the certified baseline threshold.

## Blockers / open remains

- No M >= 12144 witness was obtained. Exact optimization of the large
  single-slice (28k–231k allowed points) and two-slice (82k–342k) release pools
  was not possible with the bitset branch-and-bound; those remain open and
  would need a stronger max-independent-set / MILP treatment or a structural
  construction.
- The exact window repack run is partial due to the harness interruption.

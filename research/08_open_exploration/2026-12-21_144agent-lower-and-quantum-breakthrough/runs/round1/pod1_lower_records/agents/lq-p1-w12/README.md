# lq-p1-w12 — d=7 LNS / tabu assault from the M=3686 seed

Agent: `lq-p1-w12` (Pod 1, `pod1_lower_records`, 2026-12-21 campaign).
Distinct assignment: d=7 large-neighborhood search (LNS) and tabu from the
read-only seed `seeds/d7_M3686.txt` (3686 points, SHA-256
`a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a`).

## Headline result (exact, honest)

| item | value |
| :--- | :--- |
| best verified M in this directory | **3686** (the starting seed; NOT a new record) |
| new witness strictly larger than 3686 | **none found** |
| `witness_*.json` written | none (no verified improvement existed to save) |
| M=3687 intermediate milestone | not reached |
| M=3904 certified-baseline threshold | not reached |
| status | `numerical` (exact two-method check of baseline; heuristic negative search for improvements) |

No candidate claim above M=3686 is made. The seed M=3686 was re-verified from
scratch by two independent exact methods (`verify_d7.py`), and the shared Pod-6
verifier independently accepted a byte-exact baseline copy
(`baseline_seed_d7_M3686.json`):

- `verify_d7.py` → `verify_d7_output.txt/json`: `two_method_exact_ok=True`
  (method A big-integer bitmask dilation: dilated popcount 823543, intersection
  popcount 3686; method B direct cyclic-coordinate Chebyshev pair scan: 0
  conflicts; distinct = True).
- `checks/verify_lower_and_quantum.py --witness baseline_seed_d7_M3686.json` →
  `shared_verifier_baseline_output.json`: status `verified`, ok `true`,
  `root_M = 3.23227203208943`, `beats_certified_baseline = false`,
  `minimal_integer_M_to_beat_baseline = 3904`. The verifier's JSON field
  `accepted_as_certificate` refers to the baseline copy being a valid
  0-conflict certificate of size 3686; it is **not** an improvement.

## Exact structure of the M=3686 seed (useful for Round 2)

All statements below are exact integer computations from the seed.

1. **Maximality / cover profile.** With `cover[v] = |I ∩ (v + {-1,0,1}^7)|`,
   `sum cover = 3686·2187 = 8,061,282`, `min cover = 1`, `max cover = 43`,
   and `#(cover==0) = 0`: the seed is maximal (no free vertex). The 4947
   vertices with `cover==1` are "private"; each code point owns 1–3 private
   vertices (histogram 1:2429, 2:1253, 3:4; mean 1.34). So no 1-for-2 move
   exists that only uses private vertices.
2. **Rigid fiber decomposition over coordinates (5,6).** `I` occupies only 21 of
   the 49 `(x5,x6)` cells:
   - 10 "big" cells: `(4,2)=367`, seven cells of size 359
     `(0,4),(1,1),(1,6),(2,3),(3,5),(5,4),(6,6)`, and two of size 347
     `(4,0),(6,1)`;
   - 11 "small" cells: `(3,0)=(6,2)=20` and nine cells of size 8:
     `(0,0),(0,5),(1,3),(2,1),(2,6),(3,4),(5,5),(6,3),(5,0)`.
   The 10 big cells are pairwise non-adjacent in `C7^2` (i.e. a size-10
   independent set of `C7^2`, the maximum); every adjacency edge of the support
   runs between a big cell and a small cell (plus small–small edges among the
   8/20 cells).
3. **Big fibers are three base shapes up to translation in Z7^5** (normalise by
   translating the lexicographically smallest point to 0):
   - `A` (size 359): the 7 cells of size 359 are all translates of the same
     normalised set `A`;
   - `R = A ∪ E` (size 367, `|E|=8`): the isolated cell `(4,2)` carries `R`;
   - `C` (size 347, `|C∩A| = 23`): cells `(4,0),(6,1)` are translates of `C`.
   Normalised multiset frequencies over the 10 big fibers: 23 points appear 10
   times, 336 appear 8 times, 324 appear 2 times, 8 appear once (total 3574).
   The big-fiber sum is 3574; the 11 small fibers add 112 → 3686. Compared to
   the 10·367=3670 base product, the trade is −96 in big fibers for +112 in
   small fibers, net +16.
4. **Small-fiber pools are tight.** Fixing the neighbouring cell fibers, the
   Z7^5 pool of vertices compatible with all neighbours has size: 8 for
   `(0,0),(2,1),(2,6),(5,0),(6,3)`; 16 for `(0,5),(1,3),(3,4),(5,5)`;
   30 for `(3,0),(6,2)`. Randomised greedy MIS inside these pools reached
   exactly the current fiber sizes (8/20) — no single-cell enlargement with
   other cells fixed.
5. Tuple distance profile: every pair of distinct seed points has cyclic
   Chebyshev distance 2 or 3 (cyc. distance on Z7 is at most 3); ordered pair
   counts: dist-2 1,369,272, dist-3 12,213,638. Pair marginals are essentially
   uniform except the (5,6) pair (chi² = 13317), confirming the fiber axis.

## Search evidence (negative; heuristic, not an impossibility proof)

All searches start from the exact seed and use `lns.py`: integer `cover` array
over all 7^7=823543 vertices with O(2187) box updates, free vertices
`cover==0`, randomized greedy packing (`greedy_pack`) of the freed region.

- **Void-centre LNS, exhaustive over covering sets of size ≤ 2**
  (`probe_voids.py 2 8`, `probe_voids_T2_output.*`): every vertex with
  `cover ≤ 2` was enumerated — 15,225 vertices grouped into 10,215 distinct
  covering sets `R` (3,686 of size 1, 6,529 of size 2). For each `R`: remove
  `R`, then 8 randomized greedy repackings of the freed region (max freed:
  3 for m=1, 8 for m=2). Result: **0 improvements** (`better=0`,
  `equal=10209`, `worse=6`, `best_gain=0`). In particular there is no
  1-for-2 or 2-for-3 exchange of this form.
- **Cell-fiber LNS** (`probe_cells.py 4`, `probe_cells_output.*`): 122 probes —
  21 single cells, 26 adjacent-cell pairs, 52 non-adjacent small-cell pairs,
  23 big+adjacent-small pairs. Each removes the selected fiber(s) and runs 4
  randomized greedy repackings. Result: **max gain 0**; all 38 zero-gain
  probes are the small-fiber probes (and small+small pairs), while removing
  big fibers leaves large freed regions where plain random greedy refills far
  below the removed size (down to −135). This is a fixed-point check for the
  small fibers only; the big-fiber numbers are weak evidence because greedy
  repacking is far from a maximum independent set at that scale.
- The fiber pools in item 4 above (independent, greedy MIS == current size)
  are consistent with the cell probes.

**Limitations / what is NOT claimed.** The negative results are exact for the
explicitly enumerated small-neighbourhood moves (every covering set of size
≤2) under the stated greedy reinsertion, and heuristic elsewhere. They do not
prove that α(C7^⊠7) = 3686 or that no M ≥ 3687 exists; larger k-for-(k+1)
exchanges, tabu/plateau walks with conflict penalties, exact MIS on large
freed regions, and different global (non-fiber) constructions were not
completed before the hard-sync/restart. No verified M > 3686 was found.

## Files

Scripts (all runnable with the pinned interpreter):
- `d7lib.py` — loader, two-method exact verifier (bitmask dilation +
  coordinate Chebyshev pairs), witness writer, SHA-256.
- `lns.py` — exact occupancy/cover engine, free-vertex queries, randomized
  greedy packing.
- `analyze_seed.py` — seed verification, cover distribution, slice stats,
  private-vertex ownership.
- `explore_structure.py` — pair marginals, Chebyshev distance profile,
  distance-2 degrees, pair-difference tables.
- `inspect_fibers.py` — (x5,x6)-cell decomposition, translation-equivalence
  of big fibers, overlap with d5 seed translates.
- `fiber_pools.py` — cell adjacency graph, per-cell Z7^5 pools, greedy MIS in
  pools with other cells fixed.
- `probe_voids.py` — exhaustive ≤2-cover void-centre remove-and-repack probe.
- `probe_cells.py` — 122 cell-fiber remove-and-repack probes.
- `verify_d7.py` — standalone exact baseline/witness verifier.

Outputs: `analyze_seed_output.txt/json`, `explore_structure_output.txt/json`,
`inspect_fibers_output.txt/json`, `fiber_pools_output.txt/json`,
`probe_voids_T2_output.txt/json`, `probe_voids_T2_improvements.json` (empty
list `[]`), `probe_cells_output.txt/json`, `verify_d7_output.txt/json`,
`shared_verifier_baseline_output.json`.
Data: `baseline_seed_d7_M3686.json` (byte-exact re-serialization of the
read-only seed, labelled baseline, NOT a new record).

Reproduce (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_d7.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_voids.py 2 8
```

## Closed-bucket check

This is a constructive discrete lower-bound search (Z7^7 independent sets),
not an upper-bound proposal. It revives no Bucket 1–37 engine and no POD1C /
T4-SHEARER line; it only extends direct local search on the d=7 record seed
beyond the prior tournament's negative d=7 local-release screen (which
reported no route past M=3670 from a 3670 seed). No spectral or asymptotic
claim is made.

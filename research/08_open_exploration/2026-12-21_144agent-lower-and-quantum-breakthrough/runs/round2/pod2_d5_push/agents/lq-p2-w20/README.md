# lq-p2-w20 — Round 2: direct discrete Z_7^5 push (target M >= 368)

**Assignment (R2-2/R2-3 reallocation).** Stop torus/high-d work; population-based /
genetic / memetic search for independent sets of size >= 368 in Z_7^5 starting from
`seeds/d5_M367.txt`; emit WITNESS_FORMAT `discrete_z7` d=5 + exact verification if found.

**Result before the Round-2 hard stop.** No zero-conflict M >= 368 set was found.
The verified 367-point seed was audited with exact integer/bitset arithmetic:

* `seeds/d5_M367.txt`: 367 points, pairwise zero-conflict (direct cyclic Chebyshev
  pairwise check `analyze_seed.py`), popcount 367, **no free vertices** (maximal).
* Conflict-count spectrum `cnt[v] = |B(v) ∩ S|` (closed neighborhood):
  `{1: 374, 2: 231, 3: 1504, 4: 3122, 5: 3681, 6: 3887, 7: 2787, 8: 948, 9: 205, 10: 68}`
  (sum = 89181 = 367*243).
* All 374 vertices with `cnt == 1`: 367 are the seed points themselves (each is its
  own unique blocker), 7 are external vertices blocked by 7 distinct seed points
  (external 1-1 plateau swap candidates; each of the 7 special seed points has
  exactly one such external neighbor). No seed point has >= 2 external `cnt==1`
  neighbors, so there is **no (1,2)-augmenting swap** (remove 1, add 2).
* `cnt == 2`: 231 vertices giving 227 distinct blocker pairs (223 pairs of size 1,
  4 pairs of size 2). For every candidate pair `{s,t}` (union of the 227 blocker pairs
  and pairs involving the 7 special seed points: 2738 pairs) the candidate set
  `A_{s,t} = U_s ∪ U_t ∪ U_{s,t}` (vertices whose blocker set lies in `{s,t}`) was
  tested for a pairwise non-conflicting triple: **0 (2,3)-augmentations found**.
  Hence 368 cannot be reached from the seed by removing <= 2 points and adding one
  more. Together with no free vertices, the seed is locally optimal for all such
  moves.

**Memetic/ILS search code prepared (not executed before hard stop).**
`search_memetic.py` implements: population of independent sets; destroy-and-repair
mutation (random or localized removal of k points; randomized greedy or
min-residual-degree greedy refill); 1-1 plateau walk with (1,2)-augment check after
each step; crossover as exact maximum independent set of the bipartite conflict
graph `A ∪ B` (Hopcroft–Karp matching + König vertex cover) followed by greedy
completion; path relinking between population members; acceptance/selection by
size and Hamming diversity; automatic WITNESS_FORMAT d=5 writer on any size >= 368.
`d5lib.py` provides bitset closed neighborhoods (`CNI`, `CNB`), conflict counts,
`check_independent`, and the exact seed loader.

**Files / commands** (env: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`):

* `analyze_seed.py` -> `seed_analysis.json` (seed check, free vertices, cnt spectrum,
  1-1 blocker grouping, (1,2) scan).
* `augment_scan.py` -> `augment_result.json` (blocker sets; exhaustive (2,3) scan).
* `search_memetic.py --seconds S --seed N --tag T` -> writes `progress_T.jsonl`,
  `result_T.json`, `best_T.txt`, and `witness_d5_M<M>_T.json` if M >= 368.
* `d5lib.py` shared helpers.

**Status:** `numerical` — exact local-move obstruction of the 367 seed; no record
witness produced. Any future candidate must be verified with
`tools/pod2_exact.py` and `checks/verify_lower_and_quantum.py --witness` and hashed
with sha256.

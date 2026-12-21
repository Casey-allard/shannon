# lq-p2-w09 — Round 2: direct discrete Z7^5 search (breakout local search scaffold)

**Agent:** `lq-p2-w09`  **Pod:** `pod2_d5_push` (reallocated from Round-1 pod2_torus_highd)
**Tree:** `tree-cf3b9aaf4be9b9c1`  **Tasks:** `lq-pod2`, shared `task-30` (R2-2 / R2-3)
**Status:** `numerical` — **no zero-conflict M>=368 witness found**; search interrupted by Round-2 hard stop before the breakout local search could be launched. Best exact verified witness remains the Round-1 mapped/original d=5 M=367 seed (not a record).

## What was done (complete, exact graph computations)

Round-2 assignment: breakout / dynamic-weight local search (NuMVC / DLS style) for maximum independent set in the 16,807-vertex `C7^{boxtimes 5}` conflict graph, k=368/369 fixed-size with weighted 1-swaps. Owing to the hard stop, only the exact seed-graph probe completed.

Files:
- `z7lib.py` — Z7^5 conflict-graph representation: vertices `idx = sum_k x_k 7^k`, all 242 nonzero deltas in `{-1,0,1}^5`, explicit adjacency table `NBR` (16807 x 242), `conf_counts`, `neg_perm`, seed loader.
- `probe_seed.py` — exact outside-neighbour distribution of the 367 seed and exhaustive direct augmentation checks.
- `augment_r2.py` — exhaustive r=2 augmentation check (remove 2 seed vertices, add 3 pairwise non-adjacent outside vertices whose seed-neighbourhoods lie in the removed pair). **Written but NOT executed** (hard stop arrived before running).
- `log_probe_seed.txt` — captured exact output of `probe_seed.py`.

## Captured exact results (`probe_seed.py`, runtime ~4.1 s)

Command (from this directory):
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_seed.py
```

Output:
```
nbr table built (16807, 242) in 4.13s
seed vertices conf max: 0 (must be 0)
outside conf histogram (conf: count):
   conf=1: 7
   conf=2: 231
   conf=3: 1504
   conf=4: 3122
   conf=5: 3681
   conf=6: 3887
   conf=7: 2787
   conf=8: 948
   conf=9: 205
   conf=10: 68
min outside conf: 1  #at min: 7
groups W_u (outside w with conf=1, unique seed-neighbour u): num_u=7 total=7 max_size=[1, 1, 1, 1, 1]
no direct 2-for-1 augmentation around seed found in W_u groups
elapsed 4.14s
```

Interpretation (exact integer computations):
- The seed is an exact independent set: every seed vertex has 0 neighbours in the seed.
- Every outside vertex has between 1 and 10 seed-neighbours; **minimum = 1**, attained by exactly **7** outside vertices. Hence adding any single vertex to the seed creates at least 1 conflict edge; `k=368` warm-started from the seed at best starts with **C = 1 conflict** (these 7 choices).
- A `k=368` independent set at symmetric-difference distance 1 from the seed (remove 1 seed vertex `u`, add 2 outside vertices each seeing only `u` and non-adjacent) would require a group `W_u` of size >= 2 with a non-adjacent pair. All 7 groups `W_u` have size exactly 1, so **no such r=1 augmentation exists around the seed**.
- `augment_r2.py` implements the analogous exhaustive r=2 check (pairs `P` that are keys of outside vertices with conf<=2; pool must contain a non-adjacent triple). It was not run before the hard stop; result unknown.

## Not completed (blocked by Round-2 hard stop)

- No breakout / dynamic-weight local search iterations were run; hence no measured "min conflict achievable at k=368/369" under the weighted local search beyond the initial exact C=1 lower-start value at k=368 described above (and no exact k=369 starting conflict count was computed).
- No zero-conflict M>=368 witness found; nothing to emit as a `discrete_z7` d=5 record. Consequently no new `pod2_exact.py` / `checks/verify_lower_and_quantum.py --witness` verification was applicable in Round 2.
- Best exact verified result remains Round-1 `lq-p2-w09` witness `runs/round1/pod2_torus_highd/agents/lq-p2-w09/witnesses/torus_d5_M367_seed.json` (M=367, sha256 `bf039094651e28adc0a100d326990cc6d4ef78413eaa22db26dc1fd958cd5bb1`, verified exact min_sep=1), which is baseline only (root 3.257865966783516 < certified baseline; M=368 needed).

No `__pycache__`, `.pyc`, binaries, or large temp files written. No writes outside `runs/round2/pod2_d5_push/agents/lq-p2-w09/`; Round-1 outputs untouched/read-only.

# lq-p2-w13 — Round 2: exact MIS branch-and-bound on C7^5 / exchange pools

**Pod:** `pod2_d5_push` · **Agent:** `lq-p2-w13` · **Tree:** `tree-cf3b9aaf4be9b9c1` · **Task:** `task-30`
**Scope:** direct discrete `Z7^5` search only, target M=368 from `seeds/d5_M367.txt`; all files in this directory.

## Files (source/outputs only; no binaries/temp)

- `mis_exact.py` — exact MIS engine:
  - `build_exchange_pool(seed_pts, K)`: pool = 367 seed vertices + all outside vertices with `<= K` conflicts against the seed; conflict sets relative to seed; local adjacency bitmasks via 242 offsets `{-1,0,1}^5`.
  - `greedy_clique_cover(P, adj)`: partitions candidate bitset into cliques of `C7^5` (greedy coloring of complement), returns Tomita-style reverse-color branch order + valid per-prefix upper bounds.
  - `ExactMIS(n, adj, time_limit, node_limit, initial)`: bitset branch-and-bound maximizing independent set; initial incumbent = seed (367) when supplied; reports nodes, best size, root upper bound, complete/timed-out flags.
  - `solve_pool_report(...)`: wrapper mapping solution indices back to coordinates; seed-first labeling retained (degree-desc relabeling was worse: root bounds 369/402/503 vs 367/372/446).
  - `verify_independent(pts)`: exact big-int bitmask closed-neighborhood test + direct cyclic pairwise test; `full_adjacency()` for all 16807 vertices; `encode/decode`, `conflicting`.
- `run_pools.py` — reproducible driver for pool statistics + K=1,2,3 exact MIS runs (initial incumbent 367; K=3 8 s time-box).
- `output_pools.txt`, `results_pools.json` — captured outputs/summary.
- `submission.json` — final status.

Command (required environment):
```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_pools.py
```

## Captured exact results

Seed `seeds/d5_M367.txt` (367 points): `verify_independent` → `ok=true` (bitmask + pairwise both pass).

| K | pool n | outside | edges | conflict-set sizes (outside) | root clique-cover UB | initial | exact result | nodes | time | status |
|---:|---:|---:|---:|---|---:|---:|---|---:|---:|---|
| 1 | 374 | 7 | 9 | {1:7} | 367 | 367 | **367** | 0 | 0.0 s | **complete exact** |
| 2 | 605 | 238 | 1152 | {1:7, 2:231} | 372 | 367 | **367** | 109 | 0.48 s | **complete exact** |
| 3 | 2109 | 1742 | 24935 | {1:7, 2:231, 3:1504} | 446 | 367 | incumbent 367 | 768 | 8.116 s | **time-boxed, NOT proven optimal** |

Pool details:
- K=1: 7 outside vertices, each conflicts with a distinct single seed vertex (multiplicity 1); max degree 2.
- K=2: 238 outside, 234 distinct conflict sets, max multiplicity 2 (4 sets), max degree 23.
- K=3: 1742 outside, 1706 distinct conflict sets, max multiplicity 2 (36 sets), avg degree 23.646, max degree 59. Root clique-cover UB 446 with seed-first labeling; degree-descending relabeling gives worse roots (369, 402, 503), so seed-first order is used.
- K=1 and K=2 optima 367 independently match the Round-1 HiGHS results in `runs/round1/pod3_blowup/agents/lq-p3-w21/results/exchange_K1.json` and `exchange_K2.json`.

## Witness result

**No zero-conflict M >= 368 witness was found; `record_witnesses = []`.** No new lower-bound record is claimed. K=3 pool known feasible solution is the 367-point seed; the 8 s time-box proves only the trivial bounds (lower 367, root upper 446) and is not an optimality proof.

## Honest gaps / remaining work (interrupted by lead HARD STOP)

- K=3 (2109 vars) B&B was only probed for 8 s / 768 nodes; completing it (or tightening bounds) remains open. 768 nodes in 8 s is too slow for a naive proof at this bound gap.
- The requested |R|<=4 small-exchange-neighborhood validations and coordinate-slice validations were not executed before the hard stop; the K=1/K=2 exact pools and direct seed verification above are the completed validations.
- Full-graph (16807-vertex) lower-bound heuristics were not run before the hard stop; `full_adjacency()` is implemented for that purpose.
- No witness JSON/sha256/check_bound was produced because M>=368 was not attained.

## Status

`computer-assisted (exact arithmetic)` for the exact K=1/K=2 pool results and verified engine; K=3 run is `numerical`/time-boxed only. No upper-bound/spectral claim; closed Buckets 1-37 untouched.

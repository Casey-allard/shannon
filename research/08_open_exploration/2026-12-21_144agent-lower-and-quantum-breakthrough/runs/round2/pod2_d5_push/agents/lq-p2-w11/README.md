# lq-p2-w11 — Round 2: K=3/K=4 exchange MILP pools around d=5 seed M=367

**Agent:** lq-p2-w11 (Pod 2 reallocated to `pod2_d5_push`, task-30, round 2)
**Status:** `numerical` — **no witness M>=368 found**; no exact optimality proof of the K=3 pool.
Best exact verified size remains **367** (read-only seed `seeds/d5_M367.txt`); no new witness.
Hard stop issued by lead lq-pod2 while root-LP verification was still running; all searches stopped.

## What was done

1. **Rebuilt exact K-exchange pools** (`pool_build.py`) from `seeds/d5_M367.txt`
   (367 points in Z_7^5, closed cyclic king neighborhoods):
   - outside vertices with >=1 seed conflict: 16440; conflict-count histogram
     `{1:7, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68}`
     (matches Round-1 pod3 w21 independently).
   - **K=3 pool:** 1742 outside + 367 seed = **2109 vars**; outside conflict edges
     19954 + seed-candidate conflict pairs 4981 = **24935 conflict rows** (matches w21).
   - **K=4 pool:** 4864 outside + 367 seed = **5231 vars**; outside conflict edges
     154778 + seed pairs 17469 = **172247 conflict rows** (new statistics).
   - K=1/K=2 also rebuilt (374/605 vars) for sanity.

2. **Covering (exchange) MILP formulation** (`model.py`, `solve_cover.py`,
   `solve_highs.py`): variables `y_a` = outside candidate selected (1742 binary),
   `z_i` = seed vertex i removed (only 362 active seeds are conflicted by K<=3
   candidates; z kept **continuous** since at optimum z_i = max_{a∋i} y_a).
   Constraints `y_a <= z_i` (i in C(a)), `y_a+y_b<=1` (outside conflict edges),
   support `z_i <= sum_{a∋i} y_a`. Objective maximize `sum y_a - sum z_i`
   (= gain over 367). An improving solution needs integer gain >=1.

3. **Valid inequalities added:**
   - **All 16807 maximal cliques** of the full C7^5 king graph (products of
     coordinate edges), restricted to the K=3 pool and deduplicated ->
     **11558 clique rows** (outside-only cliques `sum y<=1`; seed+candidate
     cliques `sum y - z_i <=0`).
   - **Subcube alpha cuts** for k=1,2,3 (alpha=3,10,33): all 5*7^4 + 10*7^3 +
     10*7^2 = 15925 subcubes; 840 nontrivial rows added (`model2.py`).

## Captured numerical results (float solver results, NOT certificates)

| model | LP relaxation (HiGHS 1.16.1 `highs-ipm`) | bound on gain |
|---|---:|---:|
| original edge formulation (w21) | - | dual bound 373 -> gain<=6 (MILP 240s, incumbent63) |
| covering, no cliques (`solve_cover.py 3 sup`) | fun -690.0 | gain <= 690 |
| covering + all maximal cliques (`model.py 3`) | fun -5.954143679902855 | **gain <= 5.95414** |
| covering + cliques + subcube alpha cuts (`model2.py`) | fun -5.954143679902777 | **gain <= 5.95414** |

- Clique cuts collapse the LP gain bound from 690 -> 5.954 (compact
  `milp_v1.log`: 36855 rows, 2104 cols / 1742 binaries, 110883 nnz).
- Subcube alpha cuts did not further reduce this LP root bound (840 rows; bound
  identical to 1e-12).
- **HiGHS MILP (`solve_highs.py 120 v1 8`, `milp_v1.log`):** warm-start seed
  solution y=0,z=0 (gain 0, total 367) was accepted as feasible by presolve.
  However the root LP with simplex did not finish in 120 s: status
  `Time limit reached`, objective gain 0.0, dual bound gain -5.0, nodes 0.
  Thus the K=3 pool is **still undecided** numerically; LP bound 5.954 > 1
  does not rule out gain>=1, and no gain>=1 integer solution was found.

## Honest status / bottom line

- **No zero-conflict set of size >=368 was found** in the K=3/K=4 pool or
  anywhere in this agent directory. No new witness emitted; best exact size
  remains the read-only 367 seed (not a baseline-beating record; baseline
  threshold for d=5 is M=368).
- K=3 pool: 2109 vars / 24935 conflict constraints reproduced; covering+clique
  LP bound gain 5.954; MILP not concluded due to hard stop.
- K=4 pool statistics built (5231 vars, 172247 conflict rows) but no solve run.
- No `__pycache__`, `.pyc`, ELF binaries or large temp files; no writes outside
  this directory; no git operations.

## Files

- `pool_build.py` -> `pool_K{1,2,3,4}.npz`, `pool_K*_info.json`
- `solve_cover.py` -> covering LP (no cliques)
- `model.py` -> clique-strengthened covering model + LP
- `model2.py` -> adds k=1,2,3 subcube alpha cuts + LP (`model2_lp.log`)
- `solve_highs.py` -> HiGHS MILP with warm start (`milp_v1.log`, `milp_K3_v1.json`)
- `results_summary.json` -> machine-readable summary
- `submission.json` -> final machine-readable submission

## Reproduce / commands

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod2_d5_push/agents/lq-p2-w11
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error pool_build.py
$PY -B -W error solve_cover.py 3 sup
$PY -B -W error model.py 3
$PY -B -W error model2.py
$PY -B -W error solve_highs.py 120 v1 8
```

No query tools or shared verifier were invoked for a witness because no
candidate of size >=368 exists in this directory.

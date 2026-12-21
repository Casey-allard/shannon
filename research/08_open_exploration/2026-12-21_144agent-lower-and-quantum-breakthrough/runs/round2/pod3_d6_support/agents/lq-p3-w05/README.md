# lq-p3-w05 — Round-2: 2-layer band MILP releases around d6 M=1120

Timeline tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`.
Pod 3 Round-2 (`pod3_d6_support`), order R2-1 / R2-4. Write scope: this directory only.

## Result

Base: verified Round-1 intermediate witness `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`
(d=6, M=1120, sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).

For each coordinate axis `j` and adjacent cyclic value band `{c, c+1 mod 7}`, freeze the
M=1120 points with `x_j` outside the band, build the candidate pool of band vertices not
blocked by the frozen points, and solve the exact maximum-independent-set MILP with
SciPy/HiGHS (`scipy.optimize.milp`, binary `x_v`, constraints `x_u + x_v <= 1` for every
conflict edge, objective maximize `sum x_v`).

**No improvement above M=1120 was found.** 7 of the 42 band problems finished before the
Round-2 wrap-up / severe host oversubscription stopped the run:

| coord | band | cur | candidates | edges | HiGHS status | optimum/incumbent | dual bound | nodes | solve s | result |
|---:|:---|---:|---:|---:|:---|---:|---:|---:|---:|:---|
| 0 | {0,1} | 342 | 3106 | 96793 | 0 optimal | 342 | -342.0 | 1 | 29.053 | proved: no gain (total 1120) |
| 0 | {2,3} | 292 | 3197 | 109198 | 0 optimal | 292 | -292.0 | 1 | 28.497 | proved: no gain (total 1120) |
| 0 | {5,6} | 273 | 2105 | 66616 | 0 optimal | 273 | -273.0 | 1 | 9.202 | proved: no gain (total 1120) |
| 0 | {3,4} | 297 | 4437 | 214121 | 1 time limit | none | none | none | 205.227 | not an obstruction |
| 0 | {6,0} | 348 | 5413 | 265424 | 1 time limit | none | none | none | 206.218 | not an obstruction |
| 5 | {0,1} | 319 | 3775 | 141097 | 1 time limit | none | none | none | 212.132 | not an obstruction |
| 5 | {5,6} | 318 | 3860 | 146426 | 1 time limit | none | none | none | 200.488 | not an obstruction |

- The three status-0 rows are **exact MILP optima** equal to the current band size, so those
  three 2-layer band releases provably cannot exceed M=1120 (for the frozen complement).
- The four status-1 rows reached the explicit HiGHS time limits without returning an
  incumbent/dual bound (HiGHS `res.x` and `mip_dual_bound` were `None`); they are
  **not** negative proofs.
- The remaining **35 bands were not completed** at wrap-up (missing list in `results.json`).
  All 42 candidate-pool sizes and current band sizes were computed and are recorded in
  `band_candidate_counts.json`; edge counts exist only for the 7 completed runs.
- No witness with M>1120 exists because no improving band solution was found; the base
  witness remains M=1120 (below the certified d=6 threshold M>=1198).

## Why only 7 bands completed (honest blocker ledger)

The campaign runs 141 Python processes concurrently on the shared 8-core host; during
this run the system load average was ~350. HiGHS `time_limit` behaved as solver/CPU
time, so wall times were 3-5x the requested limits. The first orchestration
(`run_all_bands.py`) used 7 parallel subprocesses and 120 s (coord 0) / 45 s (others)
limits with a `tlim+180 s` wall timeout; 3 coord-0 bands solved to optimality quickly,
the rest either hit the HiGHS limit (recorded) or were killed by the wall timeout before
writing their JSON. The run then stopped at the Round-2 wrap-up order
("FINAL CALL ... stop computation"). The failed orchestration traceback and the 7
result lines are in `output/run_all_bands.log`.

Suggested Round-3 continuation (not done here): rerun the 35 missing bands (prefer
coords 1-4 and coord 0 {1,2},{4,5}) with `band_release.py <coord> <c> <limit>` on a
quieter machine, and add a warm-start/improvement-cut variant for the 4 time-limited
bands. `band_release.py` was updated after the run to build conflict edges in O(n*729)
via the 3^6 closed-neighborhood offsets (exact, same edge set as the pairwise builder);
the 7 recorded runs used the pairwise builder already in `output/`.
Any improvement would be written as a WITNESS_FORMAT `discrete_z7` JSON and verified by
both exact methods and `checks/verify_lower_and_quantum.py --witness PATH`.

## Exact commands

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w05

# single band (fast O(n*729) edge builder; explicit HiGHS time limit):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    band_release.py 0 1 120

# orchestrate all 42 (7 workers; 120 s coord0 / 45 s others):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_all_bands.py

# aggregate completed band outputs into results.json:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error finalize_bands.py
```

## Files

- `README.md`, `submission.json`
- `results.json` — summary, 7 complete records, missing-band list, candidate counts,
  blocker ledger
- `band_candidate_counts.json` — all 42 candidate-pool sizes and current band sizes
- `band_release.py` — single-band builder/solver/witness writer (exact two-method witness
  verification if an improvement is found; shared verifier hook in finalizer)
- `run_all_bands.py` — 42-band parallel orchestrator (explicit per-band time limits)
- `finalize_bands.py` — aggregates completed outputs into `results.json`
- `output/band_c*.json` — 7 completed band records (with sha256 recorded in `results.json`)
- `output/run_all_bands.log` — captured run log (5 completed lines + later 2 files; plus
  timeout traceback for the missing band 1,0)
- `output/all_bands_results.json` — not produced (run interrupted before aggregation)

## Closed-bucket check

Constructive discrete lower-bound search only (2-layer band re-optimisation around a
verified d=6 independent set). No upper-bound engine, no closed Bucket 1-37 assumption,
no change to the certified lower bound 3.2588407547461085. M=1120 remains an intermediate
integer record below the d=6 certified threshold 1198.

# lq-p1-w19 — Round 2: d=6 exact window/exact-repack MILP and fiber-release from M=1120

**Pod:** pod1_d6_push (Round-2 task-29)
**Agent:** lq-p1-w19
**Input (read-only):** `runs/round2/pod1_d6_push/START_d6_M1120.json`
(file SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`,
exact d=6 M=1120, canonical points SHA-256
`4471691aeb3c8f8de4e524a61ab0ad4d4b2c22ce555cf8b290ed3cc23bcb269e`).

## Headline result (honest)

- **Best verified M at d=6: 1120** — the starting witness itself, unchanged.
  **No verified M > 1120 witness was found in this track.** No
  `witness_d6_M1121+` / `.sha256` sidecar exists because no such witness
  exists in these runs.
- `START_d6_M1120.json` was independently verified here and re-verified by the
  shared verifier `checks/verify_lower_and_quantum.py --witness ...`
  (`output_shared_verifier.json/.txt`: status `verified`, ok true, 1/1 passed,
  both big-int and direct methods pass).
- M = 1120 is **NOT** a certified-baseline improvement. Exact threshold check:
  `floor(baseline^6) = 1197` (baseline `3.2588407547461085`), so **M >= 1198**
  is needed to beat the certified baseline; any M in 1121..1197 is only an
  intermediate integer record. Our best M = 1120 is below the baseline.
- Status: `computer-assisted (exact arithmetic)` for the verified negative
  evidence.

## Exact verification of the M=1120 input (`verify_start.py` → `output_verify_start.json/.txt`)

- 1120 distinct points in `[0,6]^6`; ALL_CHECKS_PASS = True.
- Method A (big-int bitmask over the 1120-point universe, per-coordinate value
  bitsets intersected over 6 coordinates): 0 conflict pairs, 0 bad points.
- Method B (direct vectorized cyclic Chebyshev pair test over all 626640
  unordered pairs): 0 conflict pairs.
- Consistency checks of all saved Round-2 outputs pass (see below).

## Structure / release statistics (exact, `d6_profile.py` → `output_profile.json/.txt`)

- **Uncovered vertices: 0** in `Z7^6` (the M=1120 set is maximal).
- Exact `cnt(q) = |N(q) ∩ I|` histogram over all `7^6 = 117649` vertices:
  `{1:1358, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855,
  9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58,
  17:32, 18:9, 19:2}` (mean 6.94); on I every cnt = 1. cnt=1 contains
  1120 seed points + 238 non-seed private neighbours.
- Coordinate slices sizes: c0 `[197,145,208,84,213,122,151]`; c1..c5 balanced
  around 153–168.
- 1-D fibers: 6307 occupied fibers over all six coordinates, sizes only
  1 (5894) or 2 (413) — no fiber has ≥3 points.
- Single-slice allowed pools (free slice `(c,v)`, 5-D pool compatible with the
  two fixed neighbouring slices): 341–1850 points vs current slice 84–213.
- Two-adjacent-slice allowed pools: 969–6514 per slice; e.g. c=0 up to 6514,
  c=1..5 about 1709–2481.
- Symmetry screen: coordinate-permutation stabiliser = identity only; no
  single-axis scaling `x_c -> u x_c` (u=2..6); no translation symmetry of
  Hamming weight <= 2.

## Exact negative evidence

### 1. Single-slice exact repacking (`d6_repack.py single-slice` → `output_single_slice.json/.txt`)

All **42** slices (6 coordinates x 7 values) freed one at a time; exact allowed
pool in `Z7^5`; exact MIS solved with HiGHS MILP (`scipy.optimize.milp`,
binary variables, all cyclic-Chebyshev conflict edges, mip_rel_gap 0).

- Every one of the 42 solves: `status=0` (Optimal), **alpha = current slice
  size**, **gain = 0**, `best_gain = 0`. No single-slice repacking improves
  M = 1120.

### 2. Exact owner-set release trades up to size 6 (`d6_trades.py 6` → `output_trades_K6.json/.txt`)

Owner map `S(q) = N(q) ∩ I` built for every `q` with `|S(q)| <= 6`; for every
distinct owner set R = S(q) of size 2..6 the exact pool
`pool(R) = {q : S(q) subseteq R}` and exact MIS were computed (bitset B&B).

- Distinct owner sets: size 2: 1364; size 3: 4176; size 4: 9442; size 5: 14531;
  size 6: 18343; **total evaluated 47856**.
- Result: **gain_hist = {"0": 47856}, max_gain = 0, positives = []**.
- A K=2 smoke run (`output_trades_K2.json`) gives 1364 pairs, max_gain 0.
- Scope note: this enumerates releases R that are themselves single owner sets
  S(q) of size <= 6; unions of several smaller owner sets that are not equal to
  any single S(q), and owner-set releases of size >= 7, are not exhaustively
  covered. Pools encountered had |pool|-|R| up to 23.

### 3. Exact 1-D fiber releases (`d6_fiber_release.py` → `output_fiber_release.json/.txt`)

Every occupied 1-D fiber over each of the 6 coordinates: 6307 fibers
(sizes 1→5894, 2→413). For each, exact pool and exact MIS:

- 1653 fibers had a nontrivial pool (pool size > |R|); exact bitset B&B
  (proved optimal in all cases).
- `alpha > 1` only for the 413 size-2 fibers, where alpha = 2 = |R|;
  **max_gain = 0, positives = 0**. (Size-1 fibers are single-point releases.)
- No fiber release improves M = 1120.

### 4. Exact window-release screen (`d6_windows_exact.py` → `output_windows_exact.json/.txt`, **PARTIAL checkpoint**)

Deterministic window families (Hamming balls r=0..4, cyclic boxes h=1,2,
asymmetric boxes, k-coordinate fibers k=2,3,4, k-nearest-I-points to random
centers, k in {2,3,4,6,8,12,18,25,40,60}), exact pool via box-sum + cnt and
exact MIS (bitset B&B for pools <= 260, HiGHS MILP fallback).

- The run was **stopped at Round-2 wrap-up**; saved checkpoint contains **225
  evaluated nontrivial windows, all proved optimal, all gain 0, 0 positives**
  (`output_windows_exact.txt` last line: eval=200 at t=8.5 s). The window list
  was NOT exhausted; this is partial negative evidence only.
- `verify_start.py` checks the checkpoint is internally consistent
  (`all_proved=True`, `all_gain_zero=True`, `positives=[]`).

### 5. Two-adjacent-slice MILP probe (`d6_pair_repack.py`, **UNSOLVED**)

One probe of pair `(c=1, v=0,1)`: current 324, allowed pools 2149+2159 = 4308
variables, 188534 conflict edges. HiGHS returned status 1 (time limit reached)
with no primal incumbent after 400.34 s wall (`fun=None`); see
`output_pair_slice_attempt.txt`. **Not solved, no claim.** The full pair sweep
was not run.

## Thresholds (exact `Fraction` arithmetic, in `output_verify_start.json`)

- `baseline = Fraction("3.2588407547461085")`; `floor(baseline^6) = 1197`.
- M=1120 beats baseline: **False**; M=1121 beats baseline: **False**;
  M=1198 beats baseline: **True**.
- So best verified M = 1120, and the next intermediate record would already
  require a verified M >= 1121 witness.

## Files

Scripts: `verify_start.py` (independent verification + consistency + threshold),
`d6_profile.py`, `d6_repack.py` (single-slice MILP), `d6_trades.py` (owner-set
trades), `d6_fiber_release.py`, `d6_windows_exact.py`, `d6_pair_repack.py`,
`lns_engine.py`, `common.py`, plus working coordinates `start_points.txt`.

Captured outputs: `output_verify_start.json/.txt`,
`output_shared_verifier.json/.txt`, `output_profile.json/.txt`,
`output_single_slice.json/.txt`, `output_trades_K6.json/.txt`,
`output_trades_K2.json`, `output_fiber_release.json/.txt`,
`output_windows_exact.json/.txt` (partial checkpoint),
`output_pair_slice_attempt.txt`.

Reproduction (from this directory, pinned interpreter + env lock; every
invocation uses `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`):

```
... verify_start.py
... d6_profile.py
... d6_repack.py single-slice --time-limit 120
... d6_trades.py 6
... d6_fiber_release.py
... d6_windows_exact.py --milp-time-limit 60      # was stopped early at wrap-up
```

Shared verifier run (from campaign root):

```
... checks/verify_lower_and_quantum.py --witness runs/round2/pod1_d6_push/START_d6_M1120.json \
    --json-out runs/round2/pod1_d6_push/agents/lq-p1-w19/output_shared_verifier.json
```

No `__pycache__`/`.pyc` files were produced (all runs use `-B`).

## Falsifier

- `verify_start.py` must exit 0 and print `ALL_CHECKS_PASS = True`; the START
  file SHA-256 must be `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`.
- The negative evidence is falsified by any explicit zero-conflict d=6 point
  set with M >= 1121 passing two-method exact verification, or by re-running
  `d6_repack.py single-slice`, `d6_trades.py 6`, `d6_fiber_release.py` and
  finding any `alpha > |R|` / `best_gain > 0` / `positives` nonempty.

## Closed-bucket check

Closest map buckets: 27 (fixed-level Terwilliger/Lasserre upper bounds) and 28
(rank/entanglement upper bounds). This work makes **no upper-bound claim** and
revives no closed engine; it is a constructive finite-`Z7^6` independent-set
witness search plus exact local-release statistics, all below the certified
baseline threshold M=1198.

## Blockers / open remains

- No M >= 1121 witness found in the completed exact local-release classes
  (single-slice all 42; owner-set trades |S|<=6; all 1-D fiber releases).
- The exact window screen is partial (225 windows) and large two-slice MILPs
  are unsolved (one probe timed out with no incumbent); a full window sweep and
  stronger MILP/B&B for two-slice pools remain open.

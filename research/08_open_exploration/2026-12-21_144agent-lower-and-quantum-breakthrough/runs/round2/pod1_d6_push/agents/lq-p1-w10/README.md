# lq-p1-w10 — Round 2: exact full allowed-pool release-and-repack from d=6 M=1120

Task R2-1 / task-29, tree `tree-cf3b9aaf4be9b9c1`; agent `lq-p1-w10`, pod
`pod1_d6_push`. All writes are confined to this directory; no git, no
subagents, no package installs; every Python run used the pinned interpreter
and environment lock.

## Headline / honest status

**Status: `computer-assisted (exact arithmetic)`.**

**Best verified d=6 M = 1120 (the provided START witness; not a new record of
this round). No witness with M >= 1121 was found, so no `witness_d6_M*.json`
was produced by this worker. The certified-baseline threshold is M >= 1198;
M = 1120 is an intermediate integer record only and is NOT a certified
lower-bound improvement.**

Starting point: `runs/round2/pod1_d6_push/START_d6_M1120.json`
(witness_id `lq-p1-w09-d6-M1120-lns-v1`, SHA-256 file hash
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`, matching
the provided `.sha256` sidecar). It is read-only input, not our deliverable.

## Exact results (all reproducible from the scripts below)

### 1. START verification and structure (`r2_profile.py`, `r2_profile_output.json`)

* Two independent exact methods pass: big-integer bitmask and direct
  cyclic-coordinate Chebyshev; M = 1,120 distinct integer points in
  `[0,6]^6`, C(1120,2) = **626,640 pairs checked, 0 conflicts**.
* Shared verifier `checks/verify_lower_and_quantum.py --witness START...`:
  **accepted = true, 12/12 checks pass, 0 failed**
  (`shared_verify_START_M1120.json` / `.txt`, SHA-256
  `e37030fa4a7135902719208c07c0f7483b7ab75a10e78cfe2f2b2e02a2c4f13f`).
* The START set is **maximal** in `Z_7^6`: 0 uncovered cells out of 117,649;
  conflict multiplicity max 19.
* Single-point release check: 0/1,120 points can be replaced by >= 2 cells;
  replacement-cell histogram `{0: 886, 1: 230, 2: 4}` (the 4 pairs of two
  replacements conflict with each other).
* 1-D fibers (`x0` strongly unbalanced; `x1..x5` near-uniform), 2-D slices
  and tail patterns for prefix0123/tail45, prefix01234/tail5, prefix012_tail345
  are recorded in `r2_profile_output.json`.

### 2. Full allowed-pool single-fiber exact MIS — ALL 42 SOLVED TO OPTIMALITY

For every coordinate `j in 0..5` and value `a in 0..6`: release
`R = {p in I: p_j = a}`, freeze `K = I \ R`, allowed pool = **all** cells of
`Z_7^6` compatible with K (not restricted to the released layer; it spans
neighbouring layers). Build the pool conflict graph and solve maximum
independent set exactly with SciPy/HiGHS MILP (`r2_fiber_solve.py`,
`r2_fiber_solve_output.json`, console log `r2_fiber_solve.log`).

* **42/42 solved to proven optimality** (`HiGHS Status 7: Optimal`,
  status code 0), total MILP time 152.483 s.
* **optimum == current fiber size for every fiber** (`delta = 0` for all 42);
  0 improving fibers.
* Largest pools: `x0=4`: R=213, pool=2,004 cells, 59,407 conflict edges,
  opt=213 (12.217 s); `x0=2`: R=208, pool=1,631, 38,414 edges, opt=208
  (6.658 s); `x0=0`: R=197, pool=1,376, 25,297 edges, opt=197 (3.904 s).
* Conclusion: **no single 1-D fiber release-and-repack can raise M above
  1,120** (exact finite-neighbourhood optimality statement).

### 3. Full allowed-pool single 2-D-slice exact MIS — ALL 731 NON-EMPTY SOLVED

For every coordinate pair (15 pairs) and values (49 pairs each, 735 total):
release `R = {p in I: p_j=a, p_k=b}`, keep K, solve MIS on the full allowed
pool (`r2_slice_solve.py`, `r2_slice_solve_output.json`).

* 4 slices are empty (R = empty; with a maximal set the allowed pool is empty,
  cannot improve); **731 non-empty slices solved to proven optimality**
  (`not_optimal = 0`), total ~31.7 s.
* **optimum == current slice size for every slice**; 0 improving slices;
  maximum pool size 256 (top slice `(x0,x4)=(3,1)`: R=45, pool=256, free=211).
* Conclusion: **no single 2-D-slice release-and-repack can raise M above
  1,120.**

### 4. Full allowed-pool 3-D sub-slice exact MIS — ALL 5,849 SOLVED

For every coordinate triple (20 triples), every value triple in `Z_7^3`
(343 each), and every non-empty slice with `|R| >= 2`: release R, solve MIS
on the full allowed pool (`r2_slice3_solve.py`, `r2_slice3_solve_output.json`,
console log `r2_slice3_solve.log`).

* **5,849/5,849 instances solved to proven optimality** (`not_optimal = 0`);
  total MILP time 31.027 s, wall 39.128 s.
* **0 improving instances**; maximum pool size 34, maximum edges 130.
* Conclusion: **no 3-fixed-coordinate sub-slice release with |R|>=2 can raise
  M above 1,120.** (`|R|<=1` cases are the already-closed single-point check.)

### 5. Larger multi-fiber release pools — profiled only (MILP NOT run)

`r2_release_pools.py` / `r2_release_pools_output.json` compute exact full
allowed-pool sizes for larger release families on M=1120; the lead's wrap-up
instruction stopped new searches before their MILPs were launched:

* `band2` (union of two adjacent fibers `x_j in {a,a+1}`; 42 sets):
  pool sizes **2,212 .. 8,609**; largest `x0 in {4,5}`: R=335, pool=8,609.
* `pair_any` (any two values of one coordinate; 126 sets): pool sizes
  **973 .. 10,006**; largest `x0 in {2,4}`: R=421, pool=10,006.
* `cross_fiber` (union of fibers in two different coordinates; 735 sets):
  pool sizes **1,032 .. 6,314**; largest `(x0,x4)=(0,2)`: R=354, pool=6,314.
* `band3` (three consecutive values of one coordinate; 42 sets): pools up to
  **25,515** (`x0 in {0,1,2}`, R=550).

`r2_band_solve.py` was prepared for the 2-layer-band MILPs but was not run.

## Bottom line

Exact local-optimality negatives were obtained for all single-point, all 42
single-fiber, all 731 non-empty single 2-D-slice, and all 5,849 nonempty
3-coordinate sub-slice (`|R|>=2`) full allowed-pool release-and-repack
subproblems around START M=1120. None improves M=1120. Multi-fiber pools are
profiled and remain the immediate next targets (in particular the smallest
2-layer band `x0 in {5,6}`, pool 2,212, and the larger bands/pairs), followed
by randomized clustered LNS with exact MILP repacking and P4-tail gluing.
No M >= 1198 baseline-beating witness was found or claimed.

## Files

| file | role |
|---|---|
| `verify_lib.py` | exact load / two-method verifier (big-int bitmask, direct cyclic) / WITNESS_FORMAT saver with .sha256 + canonical hash |
| `r2lib.py` | START loader, neighbour arrays, coverage, allowed-pool builder, conflict edges, HiGHS MILP MIS solver |
| `r2_profile.py` | M=1120 verification, structure, single-point check, fiber/slice/band/ball pool profiling |
| `r2_slice_solve.py` | exact full-pool MIS for all single 2-D-slice releases |
| `r2_fiber_solve.py` | exact full-pool MIS for all single 1-D-fiber releases |
| `r2_slice3_solve.py` | exact full-pool MIS for all 3-coordinate-fixed 3-D sub-slices |
| `r2_release_pools.py` | pool-size profiling for multi-fiber families |
| `r2_band_solve.py` | prepared (not run) exact solver for 2-layer band pools |
| `r2_profile_output.json` | captured profile + verification + pool statistics |
| `r2_slice_solve_output.json` | captured exact 2-D-slice solve results (731 opt, 0 improving) |
| `r2_fiber_solve_output.json`, `r2_fiber_solve.log` | captured exact 42-fiber solve results (all optimal, delta 0) |
| `r2_slice3_solve_output.json`, `r2_slice3_solve.log` | captured exact 5,849 sub-slice solve results (all optimal, 0 improving) |
| `r2_release_pools_output.json` | captured multi-fiber pool-size profile |
| `shared_verify_START_M1120.json`, `.txt` | shared Pod-6 verifier output on START (accepted, 12/12) |
| `r2_slice_best_points.txt`, `r2_slice3_best_points.txt` | M=1120 point lists after the (no-op) iterations (identical M, no new witness) |
| `submission.json` | machine-readable final submission |

No `witness_d6_M*.json` was created because no M > 1120 was found. No
`__pycache__`/`.pyc`/binaries were produced (`-B`); TMPDIR was `/tmp`.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/agents/lq-p1-w10
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_profile.py
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_slice_solve.py
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_fiber_solve.py 42 90
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_slice3_solve.py 5
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_release_pools.py
```

Shared verifier command (run from campaign root):

```bash
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round2/pod1_d6_push/START_d6_M1120.json \
  --json-out runs/round2/pod1_d6_push/agents/lq-p1-w10/shared_verify_START_M1120.json
```

# lq-p1-w10 — d=6 P4-tail / fiber-slice release profiling from the M=1118 seed

## Status and precise claim

**Status:** `computer-assisted (exact arithmetic)` — all reported numbers are exact
(integer/bool) computations from the read-only seed. **Best verified M for d=6:
M = 1118 (the provided seed); no witness with M >= 1119 was constructed.**
No new `witness_*.json` is claimed; the seed itself is not a new record.

Exact statements established here:

1. The provided `seeds/d6_M1118.txt` is a valid zero-conflict independent set in
   `Z_7^6` (M = 1,118, 1,118 distinct integer points, 0 conflicting pairs among
   C(1118,2) = 624,403 pairs), verified by two independent exact methods:
   * **A (big-integer bitmask):** for each coordinate/value an M-bit Python-int
     mask; the conflict mask of every point (intersection over coordinates of
     the three value-mask ORs for v-1, v, v+1) has popcount exactly 1 (itself).
   * **B (direct cyclic Chebyshev):** pure-Python double loop, 624,403 pairs
     checked, 0 conflicting pairs, 0 duplicates, all coordinates in `[0,6]`.
   SHA-256 of the seed file:
   `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a`
   (13,553 bytes). Exact receipt: `verify_seed_output.json`.
2. The seed is **maximal** in `Z_7^6`: all `7^6 = 117,649` cells are covered by
   the closed Chebyshev radius-1 neighbourhood `B_1(c)` of at least one seed
   point (`uncovered = 0`). Conflict-multiplicity histogram
   `mult(c) = |I cap B_1(c)|`:
   `{1:1337, 2:1524, 3:4713, 4:9873, 5:15307, 6:19023, 7:20202, 8:16927,`
   `9:12462, 10:7982, 11:4568, 12:2161, 13:961, 14:399, 15:127, 16:55,`
   `17:23, 18:5}`; mean on covered cells `6.927572695050531`.
3. **Exact negative for all single-point release-and-repack moves:** for each of
   the 1,118 points p, release `R = {p}`, keep `K = I \\ {p}`. The allowed pool
   is exactly the set of cells private to p (`mult = 1`, owner p), which always
   contains p itself; every other pool cell lies in `B_1(p)` and therefore
   conflicts with p. Replacement of p by two cells would require two
   mutually non-conflicting private cells of p. None of the 1,118 points has
   such a pair:
   * 904 points have 0 private replacement cells,
   * 209 points have 1 private replacement cell,
   * 5 points have 2 private replacement cells, but those two replacements
     conflict with each other (1 edge in each case).
   Hence the maximum independent set of the allowed pool is exactly 1 for
   every single-point release: **no single-point release can raise M above
   1118.** (This is a complete exact check over all 1,118 points.)
4. Exact allowed-pool statistics for larger release sets (see
   `probe_pools_output.json`). Removing R from I leaves K = I \\ R; a cell is
   compatible with K iff every seed point covering it lies in R
   (`mult_R(c) == mult(c)`). Pool sizes:
   * **1-D fibers** (all 42): free pool size range **287..1434**; largest:
     `x0=5`: removed 199, pool 1,633, free 1,434; `x0=0`: 202/1,505/1,303;
     `x0=2`: 198/1,378/1,180; `x4=0`: 156/969/813; `x2=3`: 161/940/779.
   * **2-D slices** with `1 <= |R| <= 25`: 607 slices evaluated; largest free
     pools: `(x1,x5)=(5,4)`: 24 removed, pool 106, free 82;
     `(x1,x2)=(5,6)`: 25/102/77; `(x1,x5)=(0,4)`: 25/98/73;
     `(x1,x2)=(4,2)`: 24/87/63; `(x4,x5)=(2,5)`: 23/78/55.
   * **radius-1 balls** `R(c) = I cap B_1(c)`: all 116,312 cells with
     `mult(c) >= 2` evaluated. Largest free pools:
     center `[1,5,4,0,6,5]`: 17 removed, pool 75, free 58;
     center `[0,5,6,0,3,5]`: 15/72/57;
     center `[1,5,0,0,6,4]`: 15/72/57;
     center `[1,6,4,0,6,5]`: 15/71/56.
   These pool sizes are only an upper-bound window on possible local
   repacking; the maximum independent set on these larger pools was **not**
   solved before the harness restart, so no nonexistence claim is made for
   fibers, slices, or balls.

## Seed profiling (d=6, M=1118)

Full data: `profile_output.json` (all 6 coordinates, all 15 coordinate pairs,
all tail/prefix axis combinations of tail size 1..3).

* **1-D fiber sizes** (fix coordinate, values 0..6):
  * `x0`: `[202,149,198,141,134,199,95]` — strongly unbalanced, minimum 95 at
    `x0=6`, maximum 202 at `x0=0` (lowest-occupancy fiber of the seed).
  * `x1`: `[161,162,162,163,160,150,160]` (min 150, max 163).
  * `x2`: `[163,157,160,161,157,162,158]` (min 157, max 163).
  * `x3`: `[153,166,155,164,158,162,160]` (min 153, max 166).
  * `x4`: `[156,158,163,156,164,156,165]` (min 156, max 165).
  * `x5`: `[161,157,165,156,160,157,162]` (min 156, max 165).
* **2-D slices:** only the coordinate pair `(x0,x4)` contains zero slices:
  3 empty slices, min 0, max 49, counts 0..49 (lowest: `(4,2)`, `(6,1)`,
  `(6,3)` all count 0; `(4,4)` count 1; `(6,6)` count 2; `(4,0)` count 3).
  All other 14 coordinate pairs are zero-free: `(x0,x1)` min 8/max 35;
  `(x0,x2)` 9/38; `(x0,x3)` 11/36; `(x0,x5)` 10/33; pairs among coordinates
  1..5 range min 17..20 and max 25..28.
* **Tail / prefix pattern types** (group by prefix coordinates, collect
  multiset of tail tuples):
  * prefix 0123 / tail 45 (`prefix0123_tail45`): 975 distinct 4-D prefixes,
    84 distinct tail-pattern types; weights `{1:833, 2:141, 3:1}`
    (833 + 2*141 + 3*1 = 1,118).
  * prefix 01234 / tail 5 (`prefix01234_tail5`): 1,112 distinct prefixes,
    11 types; weights `{1:1106, 2:6}`.
  * prefix 012 / tail 345 (`prefix012_tail345`): 335 distinct prefixes,
    301 types; weights `{1:30, 2:61, 3:102, 4:82, 5:40, 6:9, 7:10, 8:1}`
    (sum 1,118).
  * All 6 tail-1, 15 tail-2, and 20 tail-3 axis splits are recorded in
    `profile_output.json` under `tail_patterns`.
* **Single-coordinate cyclic stabilizers:** none: for every coordinate
  `j=0..5`, no nonzero shift `a in 1..6` leaves the seed set invariant
  (`single_coord_cyclic_stabilizers` all empty lists).
* **Low-occupancy candidates** worth releasing first: fiber `x0=6` (95 points),
  fibers `x0=4` (134), `x0=3` (141), `x0=1` (149), and the 3 empty / lowest
  `(x0,x4)` 2-D slices plus same-pair neighbors; balls centered at the
  maximum-multiplicity cells (`mult` up to 18).

## What was not completed (honest blocker)

After the harness restart the lead instructed to finalize from disk without new
long searches. Consequently **no P4-tail shift/swap/gluing construction was
executed** for d=6 (only its structural inputs — tail pattern types, piece
weights, fiber/slice occupancy — were profiled), and the exact maximum
independent set on the fiber/slice/ball allowed pools was not solved. No
M >= 1119 witness and no certified baseline improvement (threshold d6
M >= 1198) is claimed. The remaining next step is to feed the top
fiber/slice/ball allowed pools into the HiGHS MILP / branch-and-bound local
repacking solver, or to attempt the d=6 analogue of the prior d=8 P4-tail
glue from a lower-dimensional seed.

## Files

| file | role |
|---|---|
| `profile_seed.py` | fiber / 2-D slice / tail-pattern / coverage profiling of the seed |
| `probe_pools.py` | exact allowed-pool statistics for single points, 42 fibers, low 2-D slices, 116,312 radius-1 balls |
| `witness_lib.py` | loader + two independent exact zero-conflict verifiers (big-int bitmask, direct cyclic Chebyshev) + witness saver |
| `verify_seed.py` | verifies the d=6 M=1118 seed with both verifiers and hashes it |
| `profile_output.json` | captured exact profile output |
| `probe_pools_output.json` | captured exact release-pool output (includes all 116,312 ball records) |
| `verify_seed_output.json` | captured two-method verification + SHA-256 receipt |
| `submission.json` | machine-readable submission |

SHA-256 receipts for this directory's files:
```
c47eb548cf4fff0922c4fdfde2ec40858e917fa4c7fb8ccde8a280749661aa82  probe_pools.py
3111683c8d5f5d0a0285e0aa511977252dd971e4223a0067a64b45a7a24aabf5  profile_seed.py
27e0500b50a45166bbdb863bb312698c33343b73d0c00558d6c297ba1171b7c8  verify_seed.py
16eb8b1f4289c374cb80727233a1d8c1de39cbe828cf0eb85462a8fee6cebe08  witness_lib.py
54324b1ac7bb58c329a423319b8f13ed07808245c3d8b63c25ab74147af421da  probe_pools_output.json
44975f4f6d7665947851525d0dc3a2fd10342e2c84bfe045bab68c83b378da78  profile_output.json
17f8132aaced95946698dfa11f8a073d28b7b464278db6ac3f3a3f0b8c95d1ff  verify_seed_output.json
```
(These hashes were computed before this README and the final `submission.json`
were written; the seed hash above is the immutable read-only input hash.)

## Reproduce

All Python invocations use the pinned interpreter and environment:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w10
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_seed.py
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error profile_seed.py
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_pools.py
```

Runtime: `verify_seed.py` ~1 s; `profile_seed.py` ~15 s; `probe_pools.py`
~199 s (dominated by the 116,312 radius-1 balls). No packages were installed;
no `__pycache__`/`.pyc`/binaries are produced (`-B`); TMPDIR is `/tmp`.

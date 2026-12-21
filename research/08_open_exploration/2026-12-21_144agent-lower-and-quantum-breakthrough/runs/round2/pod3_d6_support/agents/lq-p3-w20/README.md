# lq-p3-w20 — Round-2 d=6 support: exact coordinate-fiber releases and LNS-machine port from M=1120

**Agent:** `lq-p3-w20` (Pod 3 Round-2 reallocation)  
**Campaign tree:** `tree-cf3b9aaf4be9b9c1`; **tasks:** `lq-pod3,lq-reallocate`; **shared task:** `task-31`

## Result at a glance

- **Input base:** `common/base/witness_d6_M1120.json`, SHA-256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`.
  It is a verified discrete `Z7^6` independent set of size **1120**.
- **Best exact verified size:** **M = 1120** (base unchanged).
- **Found any M > 1120:** **No.**
- **Reached baseline threshold M >= 1198:** **No.**
- **New witness JSON written:** none (`witnesses: []`). No new record is claimed.
- **Exact work completed:** exhaustive exact releases of all nonempty **1D, 2D,
  and 3D coordinate fibers/blocks** of the M=1120 base; a short fixed-RNG exact
  LNS plateau walk; and a port of the exact bitset MIS/pool machinery to
  `Z7^6` (117,649 vertices, closed neighborhood 729, conflict degree 728).
- **Not claimed:** no global optimality of 1120; no impossibility of 1121+;
  long LNS trajectories/affine hyperplane scans were not completed before the
  Round-2 wrap-up.

## 1. Seed verification and exact census

Script: `analyze_seed.py`; output: `d6_seed_census.json`, `analyze_seed.stdout.log`.

- Input SHA-256 matched the Round-2 protocol hash exactly.
- **Double exact verification of base M=1120:**
  - (A) big-integer centers bitset `S`; for each `x in S`,
    `closed_3^6(x) & S == {x}`: max centers in any closed neighborhood = 1,
    0 bad centers;
  - (B) direct pure-integer pairwise cyclic Chebyshev loop: 626,640 pairs,
    minimum Chebyshev distance = 2, 0 conflicting pairs.
- Outside-seed conflict-count histogram (number of seed centers in the closed
  729-neighborhood):
  `{1:238, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855,
  9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58,
  17:32, 18:9, 19:2}`.
- **Addable zero-conflict vertices outside seed: 0** (base is maximal).
- Private-neighbor count (`conflict count ==1`): 238; count2 outside: 1,513.
- Axis slice occupancy was uneven on axis 0 (`[197,145,208,84,213,122,151]`),
  nearly balanced on axes 1–5; coordinate fibers of dimensions 1–3 were
  therefore used for the exact block-release scans below.

## 2. Exact coordinate-fiber / block releases

Script: `block_release.py`; outputs `block_k1.json`, `block_k2.json`,
`block_k3.json` and their `*.stdout.log` / `*.stderr.log`.

For a block `R` of seed centers, keep `K=S\R` and form the candidate pool
`Cand(K) = {v : closed(v) intersect K = empty}`. This pool contains `R` and every
outside vertex whose blocker set is contained in `R`. We solved
`alpha(Cand(K))` exactly with the bitset branch-and-bound maximum-clique solver
(`mis_bitset.py`, self-tested on 480 exact random graph checks) and exact
bitmask adjacency construction (`pool_mis.py`). Since `R` is independent inside
the pool, `alpha >= |R|`; any strict gain would yield a valid set of size
`1120 - |R| + alpha > 1120`, which would be double-verified and saved.

| scan | free axes / blocks | nonempty blocks evaluated | trivial (no extra candidates) | exact pool MIS solves | max pool | histogram resulting total | exact? |
|---|---|---:|---:|---:|---:|---|---|
| `k1` | all 6 axes × 7^5 lines | 6,307 | 4,654 | 1,653 | 6 | `{1120: 6307}` | all exact |
| `k2` | all 15 pairs × 7^4 fibers | 13,204 | 8,506 | 4,698 | 19 | `{1120: 13204}` | all exact |
| `k3` | all 20 triples × 7^3 fibers | 6,402 | 1,281 | 5,121 | 34 | `{1120: 6402}` | all exact |

- Empty intersection blocks were skipped (they remove no seed center; base is
  maximal so cannot improve). Thus these are exhaustive over all **nonempty**
  coordinate fibers with 1, 2, or 3 free coordinates.
- **Every recorded block had exact gain 0; no M>1120 and no nonexact/aborted
  pool solve in these scans.**
- These coordinate-fiber blocks are distinct from sibling workers' band/slab
  attacks; this scan exhausts all axis-aligned 1D lines, 2D coordinate fibers,
  and 3D coordinate fibers of the base M=1120 witness.

## 3. Ported fixed-RNG exact LNS plateau walk

Script: `d6_lns_walk.py`; output: `d6_lns_bench10.json`,
`d6_lns_bench10.stdout.log`, plus diagnostic profile run `d6_lns_prof.json`.

The d=4 Round-1 exact-repair plateau LNS was ported to `Z7^6` using incremental
closed-neighborhood counts over all 117,649 vertices. At each proposal:

1. sample 1–3 outside vertices (weighted toward small current blocker counts);
2. let `R` be their current blocker union in `S`;
3. form the exact unblocked candidate pool after removing `R`;
4. solve its maximum independent set exactly (`max_nodes` bound enforced) and
   substitute it; equal-size moves traverse the plateau, strict gain is an
   exact improvement.

Completed fixed-RNG benchmark trajectory (`--rng-seed 2026122101 --steps 10`,
`max_nodes=300000`):

- steps completed: **10**; elapsed 15.69 s (including startup and final full
  double verification);
- best M = **1120**; gain events: **0**;
- histogram of exact pool gains: `{0: 10}`;
- accepted equal-size new-state moves: 6; same-state proposals: 4;
- distinct states visited: 7; aborted nonexact pools: 0;
- R sizes observed `{5:3, 8:2, 9:1, 10:1, 11:1, 13:2}`; candidate pools ranged
  from 6 to 29; all pool solves exact.
- A short 3-step profile run (`tag=prof`, RNG seed 777) was also executed for
  timing diagnostics and likewise found no gain.

The walk was stopped at Round-2 wrap-up after the benchmark; it is **not** a
long/exhaustive LNS campaign. No gain over 1120 appeared in the steps run.

## 4. Affine-block probe (inconclusive, stopped at wrap-up)

`block_release.py --mode affine_hyperplanes --sample-count 2 --max-nodes 100000
--tag affine_probe2` was launched as a probe of sampled primitive F7^6
directions. It was killed at the Round-2 wrap-up order before completing and
produced **no completed claim/output** used here. Affine hyperplane/line scans
therefore remain **not evaluated / open** in this submission. No result from
that probe is included in the best M or kill ledger.

## 5. Best set, threshold, and honesty of claims

- Best verified set remains the base **M=1120**; double verification is recorded
  in `d6_seed_census.json` and the base hash matches the protocol.
- Exact baseline threshold: `1198^(1/6) = 3.2589382857... > 3.2588407547461085`;
  `1120^(1/6)` is below baseline. No baseline beat is claimed.
- No size >1120 was found, so no `discrete_z7` witness for a new record is
  written and `witnesses` is empty in `submission.json`.
- **Exact negative statements (within the tested families):**
  1. Base M=1120 is maximal; its conflict census is exact over all 117,649
     vertices.
  2. No improvement is possible by exactly reoptimizing the complement of any
     nonempty 1D coordinate line, 2D coordinate fiber, or 3D coordinate fiber
     of the base: all 6,307 + 13,204 + 6,402 blocks have exact alpha=|R|.
  3. The 10-step fixed-RNG exact-repair plateau benchmark from 1120 found no
     gain.
- **Not established:** global optimality `alpha(C7^6)=1120`; impossibility of
  1121..1197; exhaustive results for larger/bands/affine/hyperplane blocks or
  long LNS runs.

## Files

Scripts:
- `d6lib.py` — Z7^6 coordinate/neighborhood/count utilities; two exact verifiers.
- `analyze_seed.py` — exact base verification and census.
- `mis_bitset.py` — exact bitset maximum-clique solver (with self-test).
- `pool_mis.py` — candidate-pool adjacency and exact induced MIS.
- `block_release.py` — exact coordinate-fiber / affine block-release driver.
- `d6_lns_walk.py` — exact-repair plateau LNS driver.

Outputs/evidence:
- `d6_seed_census.json`, `analyze_seed.stdout.log`, `analyze_seed.stderr.log`
- `block_k1.json`, `block_k2.json`, `block_k3.json` and corresponding logs
- `d6_lns_bench10.json`, `d6_lns_bench10.stdout.log`, `d6_lns_bench10.stderr.log`
- `d6_lns_prof.json` (short profiling trajectory; no gain)
- `mis_bitset.py` self-test output in `mis_bitset_selftest.log`
- `submission.json`
- `aggregate_results.json` if present (aggregate of the above; can be regenerated)

## Reproduce commands

From this directory, pinned interpreter:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error mis_bitset.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error block_release.py --mode coord_fibers --k 1 --max-nodes 2000000 --tag k1
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error block_release.py --mode coord_fibers --k 2 --max-nodes 2000000 --tag k2
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error block_release.py --mode coord_fibers --k 3 --max-nodes 2000000 --tag k3
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_lns_walk.py --rng-seed 2026122101 --steps 10 --max-nodes 300000 --tag bench10
```

All writes stayed under this agent directory; no git, no package installs, no
compiled binaries, no `__pycache__`/`.pyc`; Python was run with `-B -W error`
and `CUDA_VISIBLE_DEVICES=""`.

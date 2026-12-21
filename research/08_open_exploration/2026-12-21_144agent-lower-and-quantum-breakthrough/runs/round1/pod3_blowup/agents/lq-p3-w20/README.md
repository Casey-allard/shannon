# lq-p3-w20 — exact augmentation / twisted-union census for d=4 from seed M=108

**Agent:** `lq-p3-w20` (Pod 3, direct worker)
**Timeline tree:** `tree-cf3b9aaf4be9b9c1`; **tasks:** `lq-pod3`; **shared task:** `task-24`

## Result at a glance

- **Input seed:** `seeds/d4_M108.txt`, SHA-256
  `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`.
  Parsed 108 distinct points, verified zero-conflict by **both** independent exact
  methods (centers-bitset closed-neighborhood intersection and direct pairwise
  cyclic-coordinate Chebyshev loop).
- **Best independent set found or verified: M = 108** (the starting seed).
- **No set of size >= 109 was found; therefore no set of size >= 113 was found
  and no new lower-bound record is claimed.**
- **No new witness JSON was written** because no improvement over 108 occurred.
  The best verified object remains the seed; no witness is submitted as a record.
- Exact baseline comparison (`B=32588407547461085/10^16` as a `Fraction`):
  `108^4 = 136,048,896 < B^4`, so `108^(1/4)=3.223709795...` is below the
  baseline. `113^4 > B^4` is the first beating integer; `109..112` do not beat
  the baseline either.
- **Global impossibility is not claimed.** The global 2401-variable MILP was
  only probed for 20 s and did not solve; no 2401-vertex exhaustive optimality
  proof was completed. The exact results below are exhaustive only for the
  explicitly specified neighborhoods/families.

## Exact seed and conflict-structure census

Script `analyze_seed.py`; output `seed_census.json` / `seed_census.stdout.log`.

- Graph: 2401 vertices `Z7^4`; closed neighborhood size `3^4=81`; conflict
  degree 80; any independent set has pairwise cyclic Chebyshev distance >= 2.
- Seed is **maximal**: outside-seed conflict-count distribution is
  `{1: 6, 2: 290, 3: 684, 4: 752, 5: 398, 6: 141, 7: 19, 8: 2, 9: 1}`;
  the count of 0-conflict vertices is **0** (no pure addition).
- Private-neighbor histogram: six seed positions each have exactly one
  outside vertex whose only conflicting seed point is that position.
- Both seed checks pass:
  - bitmask: `closed_3^4(x) & S == {x}` for every `x in S` (centers bitset `S`);
  - pairwise: 5,778 pairs checked, minimum Chebyshev distance = 2, no conflict.
- Important correction recorded during the run: closed neighborhoods of
  distinct nonconfusable centers may overlap (108*81 > 2401). Independence is
  checked by intersecting each closed neighborhood with the **centers bitset**,
  not by requiring distinct closed neighborhoods.

## Exact searches performed

### 1. Exhaustive small seed-deletion exact repair (`r <= 3`)

Script `exact_local.py`; combined output `exact_local_r3.json` (also `r1`, `r2`).

For `R` a subset of seed positions, let
`Cand(R) = {v outside seed : B(v) subset R}`, where `B(v)` is the set of seed
points conflicting with `v`. We enumerated **all** `C(108,r)` subsets for
`r=1,2,3` and computed `alpha(Cand(R))` exactly with the bitset
branch-and-bound maximum-clique solver (`mis_bitset.py`, self-tested on 1,319
exact small/random graph checks).

| r | subsets enumerated | pools with size > r | exact MIS solves | max pool | max alpha | max (alpha-r) | result |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 108 | 0 | 0 | 1 | 1 | 0 | no improvement |
| 2 | 5,778 | 11 | 11 | 6 | 2 | 0 | no improvement |
| 3 | 204,156 | 646 | 646 | 8 | 3 | 0 | no improvement |

**Exact consequence:** no independent set larger than 108 can have its set of
new outside vertices `A` with `|A| > |N_seed(A)|` and blocker union
`|N_seed(A)| <= 3`; otherwise `A subset Cand(N_seed(A))` would force
`alpha(Cand(R)) > |R|`, contradicting the exhaustive table.

### 2. Exact repair for every single-outside-vertex blocker set

Script `exact_blocker_repair.py`; outputs `exact_blocker_repair.json`,
`exact_blocker_repair_v2.stdout.log`.

All **1,992 distinct** blocker sets `R = B(v)` arising from a single outside
vertex `v` were tested (sizes 1 through 9; includes sets of size >=4 not covered
by the `r<=3` exhaustive census). For each, `alpha(Cand(R))` was solved exactly
and the resulting set was double-verified if it improved.

- Histogram of `alpha(Cand(R)) - |R|`: `{-4: 248, -3: 611, -2: 832, -1: 282, 0: 19}`.
- No positive excess; after additionally accounting for the actually used
  blocker subset of the chosen replacement, every result has total <= 108
  (57 records have raw total >=108 or nonnegative excess; all actual totals are
  108). Best M = 108.
- Consequence: no improvement whose displaced seed set is exactly a single new
  vertex's blocker set `B(v)`.

### 3. Twisted-union search over all translations

Script `scan_twisted.py`; output `twisted_translations.json`.

For every one of the **2,401 translations** `t in Z7^4`, the union
`S union (S+t)` of two independent 108-sets has a bipartite conflict graph
(edges only across the two copies after removing their intersection). Its
independence number is computed exactly by Konig's theorem:
`alpha = |S union (S+t)| - maximum_matching`.

- All 2,401 tested: `alpha(S union (S+t)) = 108`; histogram `{108: 2401}`.
- No overlapping-free or overlapping translation produces an augmentation.
- Limitation: only the translation subgroup was exhaustively scanned; the full
  `D14^4 rtimes S4` automorphism group (921,984 elements) was **not** exhausted
  and coordinate-reflection/permutation sampled automorphisms were not run.

### 4. Exact slice-removal repairs

Script `slice_lns.py`; outputs `slice_lns_axis.json`, `slice_lns_affine100.json`.

For a removed subset `R` of seed points, keep `K=S\R`, take every vertex not
conflicting with `K` as the candidate pool, and solve `alpha` exactly.

- **All 28 axis slices** (`x_j = value`): `alpha=|R|` for every slice; no gain;
  max candidate pool 64.
- **Sampled affine F7-hyperplanes:** 100 of the 400 primitive nonzero direction
  vectors in `F7^4` (fixed RNG seed 20261221), all 7 values each; 697 nonempty
  slices (3 slices had `R=empty` and were skipped). All 697 had `alpha=|R|`;
  no gain; max candidate pool 167.
- Limitation: only a deterministic sample of 100/400 directions was tested, not
  all affine hyperplanes.

### 5. Exact-repair plateau LNS walks (heuristic, not exhaustive)

Script `lns_walk.py`; outputs `lns_walk_trajA.json` ... `trajD.json`.

At each proposal, one to three outside vertices are sampled (preferring small
current blocker sets), their blocker union `R` is removed from the current
108-set `S`, and the exact maximum independent set in the resulting candidate
pool is substituted. Since `R subset Cand`, size never decreases; equal-size
moves traverse the plateau.

Four deterministic trajectories (RNG seeds `2026122101`–`2026122104`), 1,500
steps each (6,000 exact pool repairs total):

| trajectory | steps | best M | gain events | accepted equal-size new states | same-state proposals | distinct states visited | exact pool cache entries |
|---|---:|---:|---:|---:|---:|---:|---:|
| trajA | 1500 | 108 | 0 | 158 | 1342 | 126 | 1471 |
| trajB | 1500 | 108 | 0 | 165 | 1335 | 118 | 1463 |
| trajC | 1500 | 108 | 0 | 159 | 1341 | 124 | 1472 |
| trajD | 1500 | 108 | 0 | 194 | 1306 | 164 | 1479 |

No trajectory ever found `alpha > |R|`; no size >=109 appeared. These are
heuristic trajectories over a subset of neighborhoods, not a proof of global
optimality.

### 6. Global MILP and LP probes (not used for a record or global kill)

- `milp_global.py --time-limit 20 --fix-origin --tag probe20`:
  exact clique-constraint MILP (`2401` binary vars, `2401` maximal `2^4`
  cliques, origin fixed to 1 by vertex-transitivity). HiGHS returned a feasible
  set of size **76**, dual bound `sum x <= 263` (min `-sum` bound `-263`), gap
  246%, status `Time limit reached` (`milp_probe20.json`). **No optimality was
  proven; this probe is not evidence of an upper bound or lower-bound record.**
- `lp_fiber.py --mode lp`: LP with all 1D fibers `<=3`, all 2D fibers `<=10`,
  all 3D fibers `<=33` (public exact `alpha(C7^3)=33` used as a valid inequality)
  and maximal cliques. HiGHS LP optimal value **150.0624999999934** (ceil 151)
  after 208.9 s, so the fiber-clique LP relaxation is too weak to decide
  `alpha(C7^4)` (`lp_fiber_result.json`). Not used as a record claim.

## Best set and verification evidence

- Best verified M remains **108** (the original seed). Its double verification
  is in `seed_census.json` and rechecked in `aggregate_results.json`:
  - centers bitset: `max_foreign_centers_in_closed_neighborhood = 0`;
  - direct cyclic pairwise: `pairs_tested = 5778`, `min_chebyshev_distance = 2`,
    `conflict_pairs_first_10 = []`.
- Exact threshold check via `fractions.Fraction` in `aggregate_results.json`:
  `108,109,110,111,112` all `beats_baseline=false`; `113` is the least
  `beats_baseline=true`; `113^(1/4)=3.260390438695... > 3.2588407547461085`.
- No new `witnesses` list entry exists; `witnesses: []` in `submission.json`.

## What is established vs. open

**Established (exact / reproducible):**
1. Seed M=108 is valid by two independent exact methods and maximal (no addable
   vertex); its outside conflict census is exact.
2. No independent set of size >108 can use a new outside set whose seed-blocker
   union has size <=3 (all `C(108,r)` repairs for r<=3 enumerated exactly).
3. No improvement through any single outside vertex's blocker set `B(v)` among
   all 1,992 distinct such sets.
4. All 2,401 translation twisted unions have exact alpha 108.
5. All 28 axis slices and 697 sampled affine-hyperplane slices have exact
   replacement alpha = removed size (no gain).

**Not established / open:**
- No exact global `alpha(C7^4)` proof; the global MILP probe timed out at 20 s.
- Arbitrary seed-deletion sets of size >=4 (other than single-vertex blocker
  sets and sampled slices) were not exhaustively enumerated.
- Coordinate reflections/permutations in the full automorphism group were not
  exhausted for twisted unions.
- LNS plateau walks are heuristic samples and may miss another basin containing
  a 109..112 set. No claim is made that M=109 is impossible; only that it was
  not found by these searches. (Public benchmark context, not used here as a
  certificate: `alpha(C7^4)` is bracketed in prior public sources; this agent
  made no upper-bound claim.)

## Files

Scripts (all runnable with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` from this directory):

- `z7lib.py` — graph construction, seed parser, two exact verifiers.
- `analyze_seed.py` — seed census.
- `mis_bitset.py` — exact bitset maximum-clique/MIS solver plus self-test.
- `exact_local.py` — exhaustive r<=3 exact repairs.
- `exact_blocker_repair.py` — all single-vertex blocker sets exact repairs.
- `scan_twisted.py` — translation/automorphism union exact bipartite scan.
- `slice_lns.py` — axis/affine slice exact repairs.
- `lns_walk.py` — iterated exact-repair plateau walk.
- `milp_global.py` — clique MILP probe.
- `lp_fiber.py` — fiber/clique LP probe.
- `aggregate_results.py` — aggregates outputs, thresholds and artifact SHA-256s.

Key outputs (exact JSON evidence; logs of each run are alongside):

- `seed_census.json`
- `exact_local_r3.json` (plus `exact_local_r1.json`, `exact_local_r2.json`)
- `exact_blocker_repair.json`
- `twisted_translations.json`
- `slice_lns_axis.json`, `slice_lns_affine100.json`
- `lns_walk_trajA.json`, `lns_walk_trajB.json`, `lns_walk_trajC.json`, `lns_walk_trajD.json`
- `lp_fiber_result.json`, `milp_probe20.json`
- `aggregate_results.json` (also contains SHA-256 of `.py/.json/.log` artifacts)
- `submission.json`

## Reproduce commands

Run from this directory with the pinned interpreter:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error mis_bitset.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exact_local.py --max-r 3 --tag exact_local_r3
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error exact_blocker_repair.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scan_twisted.py --mode translations --tag translations
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error slice_lns.py --mode axis_slices --tag axis
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error slice_lns.py --mode affine_hyperplanes --sample-directions 100 --rng-seed 20261221 --tag affine100
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lns_walk.py --rng-seed 2026122101 --steps 1500 --tag trajA
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error aggregate_results.py
```

No packages were installed; no git operations; all writes stayed under this
agent directory. No `__pycache__`/`.pyc` or compiled binaries were produced
(`-B` used throughout).

## Bottom line for Pod 3 / Round 2

Seed M=108 is a maximal, locally rigid crystal under exact small-R repair,
single-vertex blocker-set repair, all translation twisted unions, axis/hyperplane
slice repairs, and 6,000 exact plateau-LNS steps. **No M>=109 witness emerged;
no M>=113 witness exists in this search.** Any future path to a 109..112 set
will require a global/heuristic escape beyond these local neighborhoods (e.g.
global MIS with stronger cuts/branching, or a different basin), not more
augmentation of this seed within the tested exact families.

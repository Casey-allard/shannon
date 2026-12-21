# lq-p1-w03 — d=5 simulated annealing / parallel tempering search (Pod 1, Round 1)

**Distinct assignment:** direct discrete lower-bound record attack at `d = 5` in
`Z_7^5` via fast 0-conflict-energy evaluation, simulated annealing (SA) /
parallel tempering (PT), fixed-size and variable-size / plateau moves, from the
read-only `M = 367` seed and random starts.

## Result (honest, exact)

- **Best verified M = 367** (the read-only campaign seed, copied verbatim into
  `witness_d5_M367_seed.json` and independently verified as a *baseline*, NOT an
  improvement).
- **No new `d = 5` witness of size > 367 was found.** No 368-point 0-conflict
  set was found by any search executed here. Therefore:
  - `M = 367`, rate `367^(1/5) = 3.257865966783516 < 3.2588407547461085`;
  - **no certified lower-bound improvement**, and no d=5 record > 367;
  - minimum `M` that would beat the certified baseline is **368**
    (`368^(1/5) = 3.259639438692658`; exact Fraction check: `368 > baseline^5 =
    367.5493800750...`).
- This is **negative numerical evidence only**: the searches are heuristic and
  non-exhaustive; we do **not** claim a proof that `alpha(C_7^{boxtimes 5}) =
  367`.

## Exact verification of the baseline witness

`verify_witness.py witness_d5_M367_seed.json` -> `verify_seed_output.txt`:

- `witness_d5_M367_seed.json`: `d=5`, `claimed_M=367`, 367 distinct integer
  points in `[0,6]^5` (lexicographically sorted copy of
  `seeds/d5_M367.txt`; the seed file itself is untouched).
- **SHA-256** of `witness_d5_M367_seed.json`:
  `56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f`.
- **Method A (big-integer bitmask):** PASS — for each point its base-7 index bit
  is absent from the accumulated union of earlier closed `{-1,0,1}^5`
  neighbourhood masks; neighbourhood union popcount `16807` (the 367 radius-1
  cubes tile all of `Z_7^5`). Note: disjointness of the closed neighbourhood
  masks is *not* the independence test (distance-2 points may share a
  neighbourhood point); the implemented test is membership of the new point in
  the earlier union, which is exactly the conflict condition.
- **Method B (direct pairwise cyclic Chebyshev):** PASS — all `367*366/2 =
  67161` pairs have some coordinate with cyclic distance `>= 2`.
- Exact rational comparison: `Fraction(367) > Fraction("3.2588407547461085")**5`
  is **False** (`baseline^5 = 367.5493800750...`), so the baseline seed does not
  beat the certified lower bound and is labelled accordingly.

## What was searched (exact numbers)

All outputs below are captured in the listed files; see `final_summary.json`
for a machine-readable record including SHA-256 of every artifact.

### 1. Seed analysis — `analyze_seed.py` -> `analyze_seed_output.txt`, `analyze_seed_output.json`

- Seed energy recomputed from the 242-neighbour conflict graph: **0**; `c[v]`
  on all selected points is exactly 1.
- `c[v] = |S ∩ (v+{-1,0,1}^5)|` on the 16,440 unselected vertices:
  `c=1: 7`, `c=2: 231`, `c=3: 1504`, `c=4: 3122`, `c=5: 3681`, `c=6: 3887`,
  `c=7: 2787`, `c=8: 948`, `c=9: 205`, `c=10: 68`. All selected points have
  `c=1`.
- Only **7** unselected vertices have `c=1` (one covering conflict each).
- **Exhaustive 2-move extension check** (remove the unique conflicting point
  `a` of each `c=1` vertex `b`, then look for a third point `x` whose only
  neighbour in the 367-set is `a` and which is non-adjacent to `b`):
  **0** extensions to a 0-conflict 368-set.
- 1D slice counts along the 5 axes are all balanced (48–56 per slice), i.e. the
  seed is not concentrated on a few slabs.
- `theta(C7)^5 = 401.9426585010709`.

### 2. Zero-energy plateau walk on size-367 independent sets — `plateau_walk.py`

Moves: choose an unselected `b` with `c[b] = 1`, replace its unique selected
neighbour `a` by `b`; `delta E = 0`, size stays 367. At every state two
sufficient extension tests for 368 are run: (T1) any unselected `x` with
`c[x]=0` (add `x`), (T2) any `a ∈ S` having two non-adjacent `c=1` vertices
`x,y` whose unique selected neighbour is `a` (remove `a`, add `x,y`).

- Captured short run: 1000 steps, RNG seed 3, tag `final`, 1000 swaps, 0 stuck,
  best unselected `|c=1|` = 14, **no 368 found** (`plateau_walk_output.txt`).
- Pre-restart longer run (recorded in `final_summary.json`; output not saved to
  a separate file): 200,000 steps, RNG seed 2, tag `t2`, 200,000 swaps, 0
  stuck, best unselected `|c=1|` = 15, **no 368 found**; wall 87.2 s, user CPU
  13.6 s under heavy shared-machine load (load average ~140 on 8 cores).
- The 367-sets reached include states with up to 15 single-conflict unselected
  vertices, but neither extension test ever fired.

### 3. Fixed-size M=368 parallel tempering — `pt_bits.py` (main engine)

- Vectorized engagement of `R` replicas: state is a `uint64` bitset over
  `Z_7^5` (263 words) + occupancy; `masks[v]` are the 243-neighbour closed
  neighbourhood bitmasks. Swap move `a -> b`:
  `conf_a = popcount(bits & masks[a]) - 1`, `conf_b = popcount(bits ^ bit[a]
  & masks[b])`, `delta = conf_b - conf_a`, Metropolis acceptance
  `exp(-delta/T)`. Proposal modes mix uniform swaps, local relocation
  (`b ∈ a+{-1,0,1}^5`), with occupied local candidates resampled.
- Engine consistency was checked by recomputing exact energies/occupancy from
  the stored bitsets after runs (stored E == recomputed E).
- Captured short run (`test_bits.py 64 100 8` -> `pt_bits_short_output.txt`):
  R=64 replicas, 8 geometric temperature levels from 0.15 to 3.0, 100
  vectorized steps, M=368. Initial E histogram was `{1:17, 2:26, 3:5, ...}`
  (seed+1 starts on low levels); after 100 steps `E_min = 1`, mean 61.67, max
  268; **no replica reached E=0**. Throughput measured ~57k replica-moves/s
  (contended machine); a pre-restart 128-replica/300-step smoke run also did
  not reach E=0 (min E=1).
- `pt_engine.py` is the earlier numpy fancy-index prototype (same move set;
  slower, superseded by the bitset engine). Captured run (`test_engine.py 64
  100 8` -> `pt_engine_short_output.txt`): no E=0.
- A full production-length PT ramp was **not** completed: the harness restarted
  mid-session and the follow-up instruction was to finish artifacts without
  launching new long searches. The long plateau run above is the only large
  search fully completed; all 368-target runs are short smoke/negative runs.

### 4. Random greedy baseline — `greedy_probe.py`

12 random-order greedy maximal independent sets: sizes `min=234`, `max=245`,
`mean=239.5` (about 65% of 367). This confirms 367 is far above greedy and that
plain random restarts are not a viable route; no 368 found by greedy.

## Scripts (all runnable; every Python invocation uses the pinned interpreter)

Invocation prefix (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  TMPDIR="$PWD/tmp" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py> ...
```

| script | role |
|---|---|
| `common.py` | shared `Z_7^5` structures: 242-neighbour conflict graph, loaders |
| `verify_witness.py` | independent two-method exact verifier + exact Fraction threshold + SHA-256 |
| `analyze_seed.py` | seed energy / c-distribution / 2-move extension analysis |
| `plateau_walk.py` | zero-energy size-367 plateau random walk with T1/T2 extension tests |
| `pt_bits.py` | vectorized bitset fixed-M parallel-tempering / SA engine |
| `test_bits.py` | engine self-check + short captured run (takes R steps L) |
| `pt_engine.py` | earlier fancy-index PT prototype (superseded by `pt_bits.py`) |
| `test_engine.py` | prototype self-check + short captured run |
| `greedy_probe.py` | random greedy baseline statistics |
| `bench_ops.py` | microbenchmark of update strategies (motivated bitset engine) |

Reproduce the captured outputs:

```bash
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/tmp"
$PY -B -W error verify_witness.py witness_d5_M367_seed.json > verify_seed_output.txt 2>&1
$PY -B -W error analyze_seed.py > analyze_seed_output.txt 2>&1
$PY -B -W error test_bits.py 64 100 8 > pt_bits_short_output.txt 2>&1
$PY -B -W error test_engine.py 64 100 8 > pt_engine_short_output.txt 2>&1
$PY -B -W error plateau_walk.py 1000 3 final > plateau_walk_output.txt 2>&1
$PY -B -W error greedy_probe.py 12
```

(Plateau walk exits with status 1 when no 368 is found — that is the expected
negative outcome of the captured 1000-step run.)

## Files

- `witness_d5_M367_seed.json` — baseline witness in `WITNESS_FORMAT.md` (M=367,
  NOT an improvement).
- `verify_witness.py`, `verify_seed_output.txt` — exact two-method verification
  and SHA-256 (`56a69142...`).
- `analyze_seed.py`, `analyze_seed_output.txt`, `analyze_seed_output.json` —
  seed analysis.
- `plateau_walk.py`, `plateau_walk_output.txt` — plateau walk capture.
- `pt_bits.py`, `test_bits.py`, `pt_bits_short_output.txt` — bitset PT engine
  and short captured run.
- `pt_engine.py`, `test_engine.py`, `pt_engine_short_output.txt` — earlier PT
  prototype and short captured run.
- `common.py`, `greedy_probe.py`, `bench_ops.py`.
- `final_summary.json` — machine-readable result summary, exact numbers,
  search log, and SHA-256 of artifacts.
- `submission.json` — submission manifest.

## Falsifier

- The claim "best verified M = 367; no new d=5 record > 367 found" is a
  **search report**, not a proof. It is falsified immediately by any
  `WITNESS_FORMAT.md`-compliant `witness_d5_M368_*.json` (368 distinct integer
  points in `Z_7^5` with zero conflicts) passing
  `verify_witness.py` (both methods).
- Smallest runnable check of the exact baseline witness:
  `verify_witness.py witness_d5_M367_seed.json` (both methods must PASS; SHA-256
  must equal `56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f`;
  `beats_baseline_exact` must be False).

## Closed-bucket check

This is a **constructive lower-bound discrete witness search** (exact
independent sets in `Z_7^5`), not an upper-bound candidate. It proposes and
tests no spectral/entropy/tensor engine, so no Bucket 1–37 of
`MASTER_OBSTRUCTION_MAP_2026-12-20.md` is revived or dressed up. The negative
search result makes no impossibility or upper-bound claim; it only reports that
the executed heuristics did not find a 368-point zero-conflict set.

## Blockers / limitations

- **No 368 witness found**, so no record improvement or certified baseline move
  can be claimed. Searches are heuristic and non-exhaustive.
- Heavy shared-CPU contention during the session (load average ~140 on 8 cores)
  reduced search volume; the long PT ramp was not run to convergence.
- Harness restart interrupted the session; per recovery instruction only short
  final capture commands were run and no new long search was launched.
- Temporary `tmp/` is empty and no `__pycache__`/`.pyc`/compiled binaries were
  produced (all Python runs used `-B`).

# w15 — Exact scalable rational torus pairwise verification (prototype)

**Agent:** `lq-p6-w15` (Pod 6, direct worker)  
**Campaign:** `2026-12-21_144agent-lower-and-quantum-breakthrough`  
**Scope:** exact verification infrastructure for `continuous_torus` witnesses; no
spectral/upper-bound proposal and no corridor-movement claim.

## 1. Geometry and exact conventions (certification path)

Points live on the 1-torus `T = R / (7/2) Z`; a point is a rational vector
`x = (x_1,...,x_d)` with every coordinate in the **half-open** interval
`[0, 7/2)`. Define

```
cyclic_distance(a, b) = min(|a - b|, 7/2 - |a - b|)
dist_inf(x, y)        = max_i cyclic_distance(x_i, y_i)
```

A finite set `S` is a valid torus packing witness iff every unordered pair has
`dist_inf(x, y) >= 1`, **exactly**:

* `dist_inf == 1` exactly is **VALID** (non-conflicting; radius boundary is closed);
* `dist_inf < 1` is a **CONFLICT**;
* a duplicate point (canonical `Fraction` equality) is a **CONFLICT** (distance 0);
* `x_i == 7/2`, `x_i < 0`, or `x_i > 7/2` is a **malformed witness** (`7/2` is
  excluded from the half-open interval);
* JSON floats, booleans, decimal strings (`"0.5"`), exponents, and `1/0` are
  rejected; only integers and exact `"p"` / `"p/q"` strings are accepted.

All comparisons use `fractions.Fraction` only. No float is created, compared,
rounded, or used to decide any verdict in `rational_torus_checker.py`.

## 2. Files

| File | Purpose |
|---|---|
| `rational_torus_checker.py` | Prototype checker: strict parser, exact geometry, three algorithms (`sweep`, `grid`, `naive`), unified `verify_torus_witness`, CLI. |
| `selftest_and_bench.py` | Deterministic self-tests, boundary fixtures, malformed-input tests, differential fuzzing, benchmark harness. |
| `selftest_results.json` | Machine-readable self-test results (2,121 checks, 0 failures). |
| `benchmark_results.json` | All 113 benchmark rows (times in `process_time_ns`, candidate counts). |
| `report_table.md` | Human-readable benchmark table. |
| `scaling_bench.py` | Higher-repeat (21×) dedicated scaling benchmark with log-log fits. |
| `scaling_bench.json`, `scaling_bench.md` | Scaling results/fits. |
| `cli_evidence.py` | Creates explicit fixtures and runs the real CLI in clean subprocesses. |
| `fixtures/*.json` | 12 explicit valid/invalid rational torus fixtures. |
| `cli_evidence.json`, `cli_evidence.log` | 36 CLI runs (12 fixtures × 3 methods), exit codes and JSON. |
| `shared_verifier_torus_probe.py` | Read-only probe of shared `checks/verify_lower_and_quantum.py` torus checks. |
| `shared_verifier_probe.json`, `shared_verifier_probe.md` | Agreement results, timing comparison, LCM demo. |
| `submission.json` | Final submission manifest. |

Reproduction commands (all with the locked interpreter and env):

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w15/selftest_and_bench.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w15/cli_evidence.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w15/scaling_bench.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w15/shared_verifier_torus_probe.py
```

CLI example:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w15/rational_torus_checker.py \
  --witness runs/round1/pod6_verifier/agents/lq-p6-w15/fixtures/valid_boundary_d2.json \
  --method sweep --json
```

## 3. Algorithms (all exact, cross-checked by differential tests)

### 3.1 `naive` — reference all-pairs, `O(M^2 d)`

For every pair `(i,j)`, test whether all coordinates satisfy
`cyclic_distance < 1`. First such pair is a conflict. Exact but no pruning.

### 3.2 `sweep` — exact cyclic sorted sweep + best-coordinate candidate pruning

For each coordinate `c` independently, sort the `M` coordinates and work on the
doubled array `[v_0..v_{M-1}, v_0+L..v_{M-1}+L]` (`L = 7/2`). Since
`L = 3.5 > 2`, an unordered pair with cyclic distance `< 1` has a unique
forward direction within distance `< 1`. A two-pointer window counts exactly
those pairs.

```
counts = []
for c in 0..d-1:
    order  = argsort(points[:,c])          # exact Fraction comparison
    ext    = sorted_values + [v+L for v in sorted_values]
    q = 1; total_c = 0
    for p in 0..M-1:
        q = max(q, p+1)
        while q < p+M and ext[q] < ext[p] + 1: q += 1
        total_c += q - (p+1)
    counts.append(total_c)

pivot = argmin_c counts[c]
other_coords = sorted([c != pivot], key=counts[c])   # lowest pass-prob first

for (i,j) in stream_candidate_pairs(points[:,pivot]): # cyclic dist <1 in pivot
    for c in other_coords:
        if cyclic_distance(points[i,c], points[j,c]) >= 1: break  # separated
    else:
        return CONFLICT (i,j)
return VALID
```

Correctness: every conflicting pair must have cyclic distance `< 1` in every
coordinate, hence in particular in the pivot coordinate, so it appears in the
streamed candidate list. Each candidate is then checked exactly in all other
coordinates; the first one that is `< 1` in all of them is a real conflict.
Memory is `O(M d)` (streaming generator, no candidate-list materialisation).
Time is `O(d M log M + c_min * d)` exact comparisons, with `c_min <= M(M-1)/2`,
so worst case `O(M^2 d)`.

Before any scan, exact canonical duplicates are detected by hashing tuples of
`Fraction` (`O(M d)`), returning `duplicate_point` immediately.

### 3.3 `grid` — exact rational cell-bucket trie (`cells of width 1/2`)

Each coordinate is mapped to one of 7 cyclic cells
`cell(x) = floor(2x) in {0..6}` (exact integer division on the Fraction
numerator/denominator). If two points have cyclic distance `< 1` in every
coordinate, their cell indices in every coordinate differ by at most 2
cyclically; therefore only the 5 offsets `{0, +1, +2, -2, -1} mod 7` need to be
searched. A trie keyed by cell tuples is queried along those neighbour offsets,
and every retrieved candidate is then tested exactly (boundary `dist == 1`
candidates are rejected by the exact test).

```
for idx, point in enumerate(points):
    cells = tuple(cell_index(x) for x in point)
    candidates = trie_query_neighbours(root, cells, offsets={0,±1,±2})
    for other in candidates:
        if exact_pair_conflict(points[other], point): return CONFLICT
    trie_insert(root, cells, idx)
return VALID
```

Exact, memory `O(M d)`; worst-case time `O(M^2 d)` (each query may visit up to
all trie nodes) and typical much lower; candidate counts on d=14 valid sets
were far smaller than sweep's (see table). For small `d` the trie overhead
dominates; for large `d` it prunes much better.

### 3.4 Exact volume sanity bound

For a valid set, the open unit cubes centered at the points are pairwise
disjoint in `T^d`, so `M <= (7/2)^d`; in particular
`M <= floor(7^d / 2^d)`. `torus_volume_floor(d)` exposes this exact integer;
`verify_torus_witness` records it and guards against an impossible accepted
state. (It is not used to skip explicit conflict detection.)

## 4. Test / PASS evidence

All commands used the locked env:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

1. **`selftest_and_bench.py` → PASS:** `selftest checks: 2121, failures: 0,
   all_pass: True` (stored in `selftest_results.json`). Coverage:
   * strict parsing / rejection of floats, booleans, decimal strings, `1/0`,
     malformed structure, wrong `d`/`claimed_M`/lengths;
   * range `0 <= x < 7/2`, including rejection of exact `7/2` (`"7/2"`,
     `"14/4"`) and acceptance only to the left;
   * **31 exact boundary fixtures** in `d=1,2,3,14`: `dist == 1` ordinary,
     wrap-around (`3` vs `1/2`), one-coordinate-equals-1 with other
     coordinates near 0, `1 ± 1/10^6`, duplicates written as `1/2` vs `3/6`,
     single point, 27-point shifted `{0,1,2}^3` grid with minimum distance
     exactly 1. Every valid fixture had exact minimum distance `>= 1`; every
     boundary fixture requiring equality had exact min `== 1`; every conflict
     fixture had exact min `< 1`; all three methods agreed and returned a
     real conflicting pair;
   * direct sweep-primitive tests (80 random coordinate arrays + duplicate /
     boundary array) comparing `_sorted_sweep_counts` / `iter_candidate_pairs`
     against brute force by canonical unordered pairs;
   * **480 differential fuzz trials** (260 random rational point sets,
     100 structured valid shifted-grid subsets, 120 two-point boundary probes)
     with all three methods agreeing on verdict and on valid conflict pairs;
   * `torus_volume_floor` values for `d=1..14` (`3, 12, 525, ...`).
2. **`cli_evidence.py` → PASS:** 36 subprocess runs (12 fixtures × 3 methods),
   `all_ok=True`; valid fixtures exit 0, conflict/duplicate/malformed fixtures
   exit 1 with expected reasons (`cli_evidence.json`, `cli_evidence.log`).
3. **`scaling_bench.py` → PASS:** 18 valid exact witness sets (d=14 and d=5),
   all methods verdict `valid`; fits below.
4. **`shared_verifier_torus_probe.py` → PASS:** read-only probe of shared
   `checks/verify_lower_and_quantum.py`:
   * 31 boundary fixtures through `verify_torus`: all agree with expected;
   * 12 CLI fixtures through `verify_torus`: all agree;
   * 150 random differential fuzz trials: shared Fraction pairwise,
     shared LCM-integer pairwise, and w15 sweep agree on all (0 mismatches);
   * no correctness defect found in the shared verifier's torus exact checks
     (boundary, wrap, range, duplicate, float handling all correct).

## 5. Benchmark / runtime numbers (exact Fractions; CPU `process_time_ns`, min of 21)

Valid shifted `{1/7, 8/7, 15/7}^d` sets (exact boundary distance 1 between many
pairs); machine is shared with other agents, so wall clock is noisy; use the
CPU-min numbers as relative indicators.

### d = 14 scaling

| M | sweep min ms | grid min ms | naive min ms | sweep candidate pairs | sweep coord comparisons | grid cell candidates |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 0.936 | 0.536 | 0.708 | 35 | 47 | 9 |
| 32 | 2.249 | 1.294 | 2.107 | 155 | 226 | 7 |
| 64 | 6.563 | 2.991 | 8.895 | 651 | 971 | 59 |
| 96 | 12.292 | 5.835 | 15.451 | 1489 | 2193 | 117 |
| 128 | 17.901 | 10.281 | 30.309 | 2676 | 4013 | 330 |
| 160 | 24.230 | 11.914 | 42.989 | 4187 | 6395 | 411 |
| 192 | 32.853 | 15.336 | 70.290 | 6049 | 9109 | 417 |
| 224 | 45.535 | 20.223 | 93.879 | 8256 | 12247 | 621 |
| 256 | 58.401 | 29.059 | 124.104 | 10803 | 16285 | 956 |

Least-squares log-log slopes (runtime ~ `M^p`): sweep `p=1.483` (`R^2=0.998`),
grid `p=1.415` (`R^2=0.994`), naive `p=1.873` (`R^2=0.997`). Exact operation
counts scale as expected quadratically: sweep candidate pairs `p=2.061`
(`R^2=0.9999`), naive pairs `p=2.020` (`R^2=0.99999`), grid cell candidates
`p=1.871` (`R^2=0.945`). Runtime slopes below 2 reflect fixed parse/setup and
Python overhead at these small M, not a sub-quadratic worst-case guarantee.

### d = 5 scaling

| M | sweep min ms | grid min ms | naive min ms | sweep candidate pairs | sweep coord comparisons | grid cell candidates |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 0.455 | 0.329 | 0.450 | 37 | 57 | 43 |
| 32 | 1.151 | 1.007 | 1.731 | 157 | 224 | 142 |
| 64 | 3.194 | 2.919 | 6.384 | 653 | 943 | 593 |
| 96 | 5.861 | 5.913 | 13.996 | 1489 | 2120 | 1258 |
| 128 | 10.595 | 10.280 | 26.074 | 2671 | 3852 | 2236 |
| 160 | 14.804 | 19.341 | 43.243 | 4189 | 6063 | 3760 |
| 192 | 21.669 | 24.193 | 62.100 | 6055 | 8789 | 5357 |
| 224 | 34.414 | 32.749 | 87.213 | 8251 | 11964 | 6842 |
| 243 | 35.717 | 37.669 | 109.148 | 9720 | 14094 | 8282 |

Slopes: sweep `1.624`, grid `1.764`, naive `2.007`; sweep candidate count
`2.045`, naive pairs `2.020`, grid cell candidates `1.956`.

### Full harness (`selftest_and_bench.py`, 113 benchmark rows, min of 7 CPU samples)

* 53 valid shifted-grid sets `d=1..14` (including full `{0,1,2}^d` grids up to
  d=4 M=81 and d=5 M=243): max times sweep `36.1 ms`, grid `42.5 ms`,
  naive `113.2 ms` (all at d=5 M=243).
* 42 dense random rational sets (coordinate grid denominator 700, M=8/32/128):
  verdicts `33 conflict, 8 valid, 1 duplicate_point`, all three methods agreed;
  max times sweep `19.2 ms`, grid `5.5 ms`, naive `21.5 ms` (d=14 M=128).
* 4 near-miss sets (valid d=14 set plus one point perturbed by
  `-1/10^6` in one coordinate): all `conflict`; at M=256 sweep `46.4 ms`,
  grid `29.8 ms`, naive `7.6 ms` (naive finds the appended conflict early).

## 6. Worst-case `M^2` reasoning and recommended production approach

* `naive`: worst case `M(M-1)/2` pairs × up to `d` exact comparisons =
  `Theta(M^2 d)`.
* `sweep`: sorting `d` coordinates costs `O(d M log M)` exact Fraction
  comparisons. The pivot-coordinate candidate graph has at most
  `M(M-1)/2` edges, and every edge may test up to `d-1` other coordinates with
  early exit, so worst case `Theta(M^2 d)`, memory `O(M d)`. No worst-case
  subquadratic guarantee is claimed; the win is exact pruning (often only a
  constant fraction of pairs enter the candidate stream, and most fail on the
  first tested non-pivot coordinate).
* `grid`: worst case each trie query visits many existing branches
  (`O(M d)` nodes), then exact tests; worst case `O(M^2 d)`-type, memory
  `O(M d)`. On high-d valid sets it yields far fewer candidates than sweep
  (d=14 M=256: 956 vs 10,803), at the cost of Python trie overhead; on low d
  the overhead cancels the pruning gain.
* Volume bound: `M <= floor((7/2)^d)` (e.g. `d=5: 525`, `d=14:
  41,395,451`—see `selftest_results.json` for the exact list), a hard sanity
  check but not enough for verification.

**Recommended for `verify_lower_and_quantum.py` (exact, safe):**

1. Strict parse with `Fraction`; enforce `0 <= x < 7/2`; reject floats,
   booleans, decimal strings; require `len(points) == claimed_M`; canonicalise
   via `Fraction`.
2. Exact duplicate detection via `set`/dict of normalized coordinate tuples
   (`O(M d)`), returning conflict immediately.
3. For `M` small/medium and `d` high, the exact pruned sweep is the simplest
   robust choice: per-coordinate doubled-sorted two-pointer candidate counts;
   choose the coordinate with fewest candidates; stream those candidate pairs
   and test all other coordinates in increasing candidate-count order with
   exact early exit. It is ~2–4× faster than naive on the d=14 valid benchmark
   (M=256: 58 ms vs 124 ms naive; grid 29 ms).
4. For `d <= 5` or `M` tiny, either sweep or grid is fine; grid can be
   marginally faster at d=14 M=256 but has Python constant-factor overhead.
5. **Alternative worth adopting inside shared verifier:** when all coordinate
   denominators have a small common LCM `D` fitting int64, scale to exact
   integers `x = a/D`, `P = 7D/2`; then cyclic checks are exact integer
   comparisons `min(|a-b|, P-|a-b|) >= D`. A sorted sweep on these integers is
   much faster than Fractions and avoids Fraction overhead, while remaining
   100% exact/float-free. Guard `D.bit_length()`; fall back to Fraction sweep
   when `D` is large (e.g. heterogeneous snapped denominators).
6. If `M` is in the millions (high-d continuous targets), a pure-Python
   quadratic checker is not practical; use the pruned sweep/grid on a
   compiled/vectorized implementation (or exploit the witness structure), and
   always validate a small deterministic sample against the direct Fraction
   predicate. Do not rely on all-pairs for large `M`.

## 7. Read-only findings on the shared verifier's torus exact checks

Source read: `checks/verify_lower_and_quantum.py` (sha256 recorded in
`shared_verifier_probe.json`). No shared file was modified.

**Correctness:** no defect found in the torus exact checks. The strict parser,
half-open range, duplicate detection, `dist == 1` acceptance, wrap-around,
and float rejection all agreed on all w15 boundary/CLI fixtures and on 150
random differential fuzz trials (shared Fraction pairwise == shared LCM-int
pairwise == w15 sweep). Both shared paths are exact and float-free.

**Concrete performance concerns (not correctness):**

1. **All-pairs `O(M^2 d)` with no pruning.** `verify_torus` calls
   `_torus_fraction_pairwise` or `_torus_integer_pairwise`; both inspect all
   `M(M-1)/2` pairs. The numpy int64 path is well vectorized and fast for
   small/medium M (d=14 M=256: 9.65 ms; M=1024: 50.96 ms; d=5 M=243: 2.86 ms)
   but for target-scale high-d witnesses it is hopeless: d=8 M=12,721 needs
   `~647M` pair-coordinate comparisons; d=14 M=15,236,456 needs
   `~1.62e15` (days single core even at the measured ~6.8 ns/coord vectorized
   rate), before memory for the `M x d` array. Recommended: add the exact
   pruned sweep/grid above or a compiled equivalent.
2. **Threshold cliff at `pairs = M(M-1)//2*d <= 2_000_000`.** Below the
   threshold the verifier chooses the much slower pure-Fraction all-pairs path;
   above it the int64 numpy path. Measured on valid d=14 sets (min CPU ms):
   * M=256: shared full `verify_torus` **135.3 ms** (Fraction path) vs forced
     shared integer path **9.65 ms** (~14× faster), w15 grid 25.4 ms, sweep 54.4 ms;
   * M=512: shared full **604.7 ms** (Fraction path, pairs·d = 1,831,424 < 2M)
     vs forced integer **17.57 ms** (~34× faster);
   * M=560: shared full **55.34 ms** (now integer path, pairs·d > 2M) —
     **11× faster than M=512 with more points**, showing the threshold cliff;
   * at d=5 M=243: shared full 125.4 ms vs forced integer 2.86 ms (~44×).
   Recommendation: lower the Fraction threshold sharply (or use the exact
   integer numpy path whenever `fits_int64` holds, keeping the sampled
   Fraction cross-check and exact boundary logic). Even better, use exact
   int64 sweep/grid when `fits_int64`.
3. **LCM denominator growth in the integer path.** `_torus_integer_pairwise`
   sets `D = lcm(2, all coordinate denominators)` over every coordinate of
   every point. With a few large heterogeneous denominators `D` exceeds int64
   and the code silently falls back to Python big-int all-pairs. Demo: 12
   points in d=2 with distinct ~1e9 denominators give `D.bit_length() = 359`
   (`fits_int64=False`; runtime ~31 µs vs ~33 µs for common denominator at
   this tiny M, but `D` bits and big-int operands grow with M and denominator
   diversity). For snapped rational witnesses with many distinct
   denominators this can become a serious slowdown; a Fraction sweep or a
   cross-multiplication comparison avoids global LCM blow-up. If keeping LCM
   scaling, cap `D` bit length and/or compute per-pair/per-block LCMs.
4. `unique = set(parsed)` and full `parsed` list are fine at small M; for huge
   M they add another full copy of the point set in memory.

## 8. Falsifier / caveats

* Prototype was falsified only once during development at the **test-harness**
  level: a mislabeled `d=2` three-point fixture in the malformed-structure
  list was actually a valid packing; it was removed. No logic defect was
  found in the checker itself.
* A concrete falsifier for any future change would be: a valid rational pair
  with exact `dist_inf == 1` classified as conflict, a pair with exact
  `dist_inf < 1` classified valid, a duplicate canonical Fraction pair
  accepted, any coordinate `7/2` or float accepted, or any method disagreeing
  with the naive exact reference on the fuzz/boundary suite.
* Timings are CPU `process_time_ns` on a shared machine and are noisy; exact
  candidate-count slopes should be used for complexity claims. No float is
  used in certification, only in benchmark timing/reporting (`math.log`,
  milliseconds display).
* The shared-verifier probe is read-only and informational; its timing numbers
  are not used as certificates.

## 9. Closed-bucket check

This work is exact verification infrastructure only. It makes no spectral,
classical-upper-bound, entanglement-assisted, or lower-bound record claim and
does not propose or dress any closed bucket 1–37, `POD1C`, the
`T4-SHEARER-TC-1118` line, or single-vertex `P3^⊠d` local-field variance
floors. It avoids all of them by construction: it only validates exact
`Fraction` torus pair separations for explicit witnesses, writes only under
`runs/round1/pod6_verifier/agents/lq-p6-w15/`, and does not edit
`checks/verify_lower_and_quantum.py` or any other pod's files.

# lq-p1-w14 — d=7 fiber-release / local-release exact search (Pod 1, Round 1)

**Agent:** `lq-p1-w14` (direct worker, Pod 1 `pod1_lower_records`)
**Assignment:** d=7 fiber-release and local-release exact search beyond map §3,
revisiting the `469ea0d5` local-release obstruction with the current d=7
`M=3686` seed and a wider release universe.
**Tree reference:** tree-cf3b9aaf4be9b9c1 (Lower-bound and α*(C7²) 144-agent campaign).

## Result in one line

**No new witness was found. Best verified d=7 set remains the seed `M=3686`
(intermediate record only — it does NOT beat the certified baseline
`3.2588407547461085`; the minimal M to beat it is 3904).** Exact exhaustive
release-and-repack of every single base cell (all 16,807 2D fibers, occupied
and free) and of every single 1D line (all 7 axes) leaves the seed's size
unchanged: zero improving releases. All 16,807 exact single-cell optima equal
the seed's current occupancy.

`M=3686` is a valid 0-conflict independent set in `Z7^7` (three independent
exact checks, see below), but it is the seed, not a new record.

## Honest scope (what was and was not screened)

| Release universe | Status | Result |
|---|---|---|
| Every single 1D line (all 7 axes; 7-vertex C7 fibers) | **DONE exact** | 0 / 7 axes have an improving line; all lines exact-best = current |
| Every single 2D fiber over coordinates (5,6) (all 16,807 base cells, occupied + free, 49-vertex C7² fibers) | **DONE exact** | 0 / 16,807 cells improve; exact-best = current for every cell |
| Multi-cell releases: ≥2 base cells jointly (e.g. 1–4 occupied fibers or free-cell clusters, the old §3 style search) | **NOT COMPLETED** | remaining work; see "Blockers / not done" below |

The other 20 coordinate-pair decompositions were profiled (occupancy
histograms only) but not searched cell-by-cell; the (5,6) pair is the unique
pair exhibiting a sparse base-cell quotient (see profile).

## Precise definitions (coordinate convention)

Coordinates of a point are written `(x0,x1,x2,x3,x4,x5,x6) ∈ [0,6]^7`.

* **2D fiber** = fixing the first **five** coordinates `b = (x0..x4) ∈ Z7^5`
  (the "base cell", 16,807 of them) and varying the last **two**
  `f = (x5,x6) ∈ Z7^2` (a 49-vertex induced `C7 ⊠ C7 = C7²` block, α=10).
  This is the "fix 5 coordinates = 2D fiber" reading.
* **2D-indexed 5D slice** = fixing the last two coordinates `(x5,x6)` and
  varying `(x0..x4)` (a `Z7^5` slice of 16,807 vertices). There are 49 such
  slices; 21 are nonempty. Both readings are reported below (ambiguity in the
  assignment brief resolved by reporting both).
* Two points conflict iff **every** coordinate has cyclic distance mod 7 ≤ 1,
  i.e. `x_i - y_i ∈ {0,1,6} (mod 7)` for all `i`; equivalently they agree or
  are C7-adjacent in every coordinate.
* In the base/fiber split, `(b,f)` and `(b',f')` conflict iff `b,b'` conflict
  in `C7^5` (all 5 cyclic diffs ≤1) **and** `f,f'` conflict in `C7^2` (both
  cyclic diffs ≤1).

### Why base = coords 0..4, fiber = coords 5,6

`profile_seed.py` computed the 2D-fiber occupancy histogram for all 21
coordinate pairs (see `profile_output.json` → `fiber2_occupancy`). Pair `56` is
the unique sparse/base-cell-quotient structure:

* Pair **56**: occupancy over 16,807 fibers is
  `{2: 338, 3: 5, 7: 5, 8: 330, 10: 32}`, all other occupancies zero.
  Only 710 base cells are occupied, 16,097 are free; arithmetic
  `338·2 + 5·3 + 5·7 + 330·8 + 32·10 = 3686` (checked).
* Every other pair has maximum occupancy 3–5 and thousands of occupied
  fibers (e.g. pair 01: `{1:2832, 2:421, 3:4}`; pair 05: `{1:2027, 2:809, 3:3, 4:8}`).

Fiber patterns by occupancy class (coords `(x5,x6)` in the fiber):

| k | cells | distinct patterns | multiplicities |
|---:|---:|---:|---|
| 2 | 338 | 3 | 315, 20, 3 |
| 3 | 5 | 1 | 5 |
| 7 | 5 | 1 | 5 |
| 8 | 330 | 2 | 327, 3 |
| 10 | 32 | 1 | 32 |

So the seed is strongly organized: 367 base points carry large fibers
(10/8/7 → 2995 points) and 343 other base points carry small fibers (2/3 →
691 points); `2995 + 691 = 3686`. The 367-point base support is **not** the
`seeds/d5_M367.txt` set (intersection only 10; symmetric difference 714).

### 2D-indexed 5D slices (fixing x5,x6)

21 nonzero slices, sizes: `367 ×1`, `359 ×7`, `347 ×2`, `20 ×2`, `8 ×9`
(sum = 3686); 28 slices empty. Summary for all 21 coordinate pairs is in
`profile_output.json` → `slices_fix2`.

## Exact evidence

### 1. Seed verification (`seed_verification_output.json`)

Seed file `seeds/d7_M3686.txt` (read-only input), SHA-256
`a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a`,
canonical coordinate SHA-256
`7146b6b81480404bf5a0c78c435a7dd9e2b61d59c437bafdb19c014480f27ee0`.

Three independent exact methods all pass for `M=3686`, `d=7`, distinct:

1. **Split-bitset big-integer bitmask** (`common.verify_bitmask`): per point
   `p`, count points of `I` in `p`'s 3^7 closed neighbourhood via exact Python
   big-int bitsets; must equal 1 (only `p`). `ok`.
2. **Vectorised exact cyclic-distance test** (`common.verify_numpy_cyclic`,
   int64 arrays only, no floats): all coordinate cyclic diffs ≤1 boolean
   matrix has no off-diagonal pair. `ok`.
3. **Direct all-pairs pure-Python conflict test**
   (`common.verify_direct_all_pairs`, O(M²·7)). `ok`.

Exact rational threshold check (`fractions.Fraction`):
`3.2588407547461085^7 = 6517681509492217^7 / (2·10^15)^7`, floor = 3903,
so minimum integer M to beat the certified baseline is **3904**;
`Fraction(3686) > baseline^7` is **False**.

### 2. Single-cell (2D-fiber) release-and-repack — exact, exhaustive (`release_single_output.json`)

For each of the 16,807 base cells `b` (occupied and free):

* Hold all points outside cell `b` fixed.
* Candidate fiber vertices `cand(b) ⊆ C7²` = fiber points compatible with the
  whole fixed boundary `I \ I_b` (subtract closed fiber neighborhoods of all
  boundary points whose base is in the 243-point closed base neighborhood of
  `b`).
* Solve the induced maximum independent set in `C7²` exactly by bitset
  branch-and-bound (`fiber_model.exact_mis_fiber`).
* Compare to current occupancy `k_b`.

Result: **`gain_count = 0`, `max_gain = 0`**; `delta_hist = {"0": 16807}`;
`hist_exact_best` equals `hist_current` exactly
(`0:16097, 2:338, 3:5, 7:5, 8:330, 10:32`).
All 16,097 free base cells have zero candidate fiber vertices
(`candidate_size_hist` has `0: 16097`; occupied cells have candidate sizes
3, 4, 19, 27/28, 33, 49 with exact optima 2/3/7/8/10 as appropriate).
In particular the 32 fibers with occupancy 10 have full 49-point candidate
set and exact optimum 10 (= α(C7²), cross-checked by MILP below).

The MIS oracle was self-tested (`selftest_output.json`): full-mask exact MIS =
10 = MILP (HiGHS) = known α(C7²); 40 random masks match `scipy.optimize.milp`;
300 small masks match exhaustive enumeration; every returned set is verified
independent and inside its candidate mask.

### 3. Single-line (1D-fiber) release — exact, exhaustive (`profile_output.json`)

Over all 7 coordinate axes, for every occupied 1D line (7-vertex C7 fiber:
fix 6 coordinates, vary one), exact max independent set among vertices
compatible with the fixed boundary was computed from the 29 independent
subsets of C7. **0 improvable lines in every axis**
(`single_line_total_improvable = 0`; lines with points per axis
3646, 3646, 3645, 3646, 3645, 2917, 3245). 1D line occupancy histograms:
axes 0–4 have ~3604–3606 single-point lines and 40–41 double-point lines, no
triples; axis 5 has 2148 singles / 769 doubles; axis 6 has 2804 singles / 441
doubles; no line has 3 points.

### 4. Free-vertex conflict profile (`profile_output.json`)

`counts[v]` = number of seed points conflicting with `v` (closed neighborhood
count minus self). For the 819,857 free vertices: minimum 1, mean 9.828; no
free vertex has 0 conflicts (so the seed is maximal: it cannot be extended by
a single point); 1261 free vertices have exactly 1 conflict, 10,278 have 2,
19,721 have 3, 44,575 have 4, 52,822 have 5, 87,113 have 6, 53,127 have 7,
89,219 have 8, 29,338 have 9, 103,073 have 10, 37,458 have 11, 107,083 have 12
(full histogram in `profile_output.json`). Occupied vertices all have count 1.

## Interpretation / negative conclusion

The current `M=3686` seed is exactly **1-cell locally optimal** in the (5,6)
base/fiber quotient: releasing any single 2D fiber (occupied or free) and
re-solving its 49-vertex C7² subproblem given the full boundary cannot
increase the total size; likewise no single 1D line releases an improvement.
Any improvement via this quotient must therefore come from releasing **two or
more interacting base cells jointly** (or from a different mechanism), where
additional freedom lets fiber patterns be redistributed across neighboring
base cells. That multi-cell search was not completed here.

## Blockers / not done (concrete)

* **Multi-cell exact release-and-repack not completed.** The intended next
  stage — choosing release sets of 2, 3, 4+ occupied and/or free base cells
  (and enumerating candidate base clusters/quotients), then solving the
  remaining local independent-set problem exactly (branch-and-bound or
  HiGHS MILP), plus multi-line/mixed releases — was interrupted by the
  harness restart before it was implemented/run. No claim is made about its
  outcome. In particular the old map §3 report ("screened 1–4 occupied 2D
  fibers and all 129,625 4-cell free sets under base-cell quotient; no route
  past M=3670") is for the older seed and was **not** re-run on the M=3686
  seed in this session.
* Exact single-cell runs take ~49 s (`release_single.py`); profiling takes ~6
  min with the naive original bitmask (`profile_seed.py`, kept as captured);
  a faster split-bitset verifier (`common.verify_bitmask`) takes ~2.7 s for
  the seed. Multi-cell MILP/B&B is expected to be feasible for small release
  sets (tens to a few hundred candidate vertices) but was not attempted after
  the restart.

## Reproduction (pinned Python, from this directory)

```
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  verify_witness.py --txt ../../../../../seeds/d7_M3686.txt --d 7 --full \
    --json-out seed_verification_output.json

... release_single.py            # -> release_single_output.json (~49 s)
... selftest_mis.py              # -> selftest_output.json (~9 s)
... finalize_evidence.py         # -> finalize_output.json
... profile_seed.py              # -> profile_output.json (~6 min, original slow verifier)
```

(`TMPDIR` was set to this directory's `tmp/`; no `__pycache__` is created
because every invocation uses `-B`.)

## Files in this directory

Scripts:

* `common.py` — exact parsing, SHA-256, two fast exact verifiers + direct
  all-pairs verifier, witness writer.
* `fiber_model.py` — base/fiber split, neighborhoods, exact C7² MIS oracle.
* `profile_seed.py` — seed profile (1D lines, 2D fibers over all 21 pairs,
  2D-indexed 5D slices, free-vertex conflict histogram, exact single-line
  release).
* `release_single.py` — exact exhaustive single-base-cell release.
* `verify_witness.py` — standalone exact witness/seed verifier + exact
  rational baseline comparison.
* `selftest_mis.py` — independent self-test of the fiber MIS oracle vs MILP
  and exhaustive enumeration.
* `finalize_evidence.py` — occupancy arithmetic, fiber patterns, slices,
  d5 comparison, exact threshold.

Captured outputs:

* `seed_verification_output.json` / `verify_seed_stdout.txt` — seed
  three-method verification + SHA-256 + exact threshold.
* `profile_output.json` / `profile_stdout.txt` — full seed profile.
* `release_single_output.json` / `release_single_stdout.txt` — exact
  single-cell release results.
* `selftest_output.json` / `selftest_stdout.txt` — MIS oracle self-test.
* `finalize_output.json` / `finalize_stdout.txt` — structural facts.
* `submission.json` — machine-readable submission.

**No `witness_d7_M*.json` file is created**: no set larger than the seed
`M=3686` was found or claimed. `M=3686` is the seed itself and is labelled an
intermediate record, NOT a certification improvement over
`3.2588407547461085` (minimum 3904 would be needed).

## Closed-bucket check

This work is constructive lower-bound search only (explicit zero-conflict
integer sets in `Z7^7` plus exact local re-optimization). It does not propose
or revive any upper-bound certificate, so it is disjoint from the closed
upper-bound buckets 1–37 of the 2026-12-20 master obstruction map and from the
other closed lines (`POD1C`, `T4-SHEARER-TC-1118`, single-vertex `P3^⊠d`
local-field variance floors). The only "obstruction" cited (map §3 d=7
local-release report) is a prior lower-bound search bound, not an upper-bound
bucket.

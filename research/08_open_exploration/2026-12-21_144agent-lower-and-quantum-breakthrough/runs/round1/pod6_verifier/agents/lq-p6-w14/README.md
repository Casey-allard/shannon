# w14 — Exact discrete verification algorithms: bitmask shifted-union vs direct cyclic check

**Agent:** `lq-p6-w14` (Pod 6, direct worker; no subagents used)
**Status:** computer-assisted (exact arithmetic) benchmark + recommendation; no lower-bound record claimed.
**Scope:** discrete `Z_7^d` zero-conflict verification only (not torus/quantum/Lean).

## Files

| File | Purpose |
| :--- | :--- |
| `discrete_verify.py` | Exact verifier library: big-int shifted-union bitmask (`verify_bitmask`), independent direct cyclic check (`verify_direct_bucketed`, numpy; `verify_direct_pairwise`, pure Python reference), `verify_both`, `verify_witness_dict`, strict `validate_points`. |
| `benchmark.py` | Benchmark driver: 30 cases (seeds d=4..8, synthetic sparse/structured/dense up to d=10, 5 negative fixtures). One fresh subprocess per (case, method) for isolated wall time and peak RSS. |
| `benchmark_results.json` | Full machine-readable benchmark results (all cases, both methods, timings, RSS, candidate counts, decision agreement). |
| `benchmark_progress.txt`, `benchmark_stdout.txt` | Captured console log of the benchmark run (`all_pass: true`, 30/30 cases, both methods agree with expected on every case). |
| `test_discrete_verify.py` | Deterministic test suite (13 tests, `[PASS]/[FAIL]` + `test_results.json`). |
| `test_results.json`, `test_output.txt` | Captured test results: **13/13 passed**, exit code 0. |
| `shared_verifier_probe.py` | Read-only timing probe of the shared `checks/verify_lower_and_quantum.py` `conflict_bigint_bitmask` / `conflict_direct_cyclic`. |
| `shared_verifier_probe_seeds.json`, `shared_verifier_probe_seeds.log`, `shared_verifier_probe_results.json` | Captured shared-verifier probe measurements (seeds + dense d=9/10). |
| `submission.json` | Evidence-contract submission. |

To reproduce (all commands from this directory, exact interpreter/flags):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_discrete_verify.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error benchmark.py --out benchmark_results.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error shared_verifier_probe.py \
  --cases seed_d4,seed_d5,seed_d6,seed_d7,seed_d8 --out shared_verifier_probe_seeds.json
```

Environment: Python 3.15.0 (`/opt/homebrew/opt/python@3.15/bin/python3`), numpy 2.5.4, macOS (8 logical CPUs, 16 GB RAM). All decisions are exact integer arithmetic; no floating point enters any accept/reject test.

---

## 1. Algorithms

### 1.1 Big-integer shifted-union bitmask over the `7^d` cells (`verify_bitmask`)

Encode a point `x = (x_0,...,x_{d-1})` little-endian in base 7:
`idx(x) = sum_j x_j * 7^j` in `[0, 7^d - 1]`. The independent set is the bitmask
`B = OR_x (1 << idx(x))`. For coordinate `j`, let `s = 7^j`. The exact cyclic digit shifts are

```
shift_plus_j(X)  = ((X & ~SIX_j)  << s) | ((X & SIX_j)  >> 6s)
shift_minus_j(X) = ((X & ~ZERO_j) >> s) | ((X & ZERO_j) << 6s)
```

where `ZERO_j` / `SIX_j` mark cells with digit `j` equal to 0 / 6. They are generated in `O(log 7^d)` big-int operations by `_repeat_block` (binary doubling); `SIX_j = ZERO_j << 6s` exactly (shift stays inside each 7-digit block).

The shifted union over the `3^d - 1` **nonzero** Chebyshev moves is built without enumerating them:

```
S = 0
for j in 0..d-1:
    T = S | B
    S = S | shift_plus_j(T) | shift_minus_j(T)
```

Invariant after coordinate `j`: `S = OR_{v in {-1,0,1}^{j+1} x {0}^{d-j-1}, v != 0} shift(B, v)`. After all `d` steps, `S` is the union of `B` shifted by every nonzero `v in {-1,0,1}^d`, and

```
I is conflict-free   <=>   (S & B) == 0.
```

The identity shift `v = 0` is deliberately excluded: the full dilation including `v=0` always contains `B`, so testing it would be vacuous. If `S & B != 0`, the lowest set bit gives a conflicting endpoint `y`; a diagnostic pass enumerates `v in {-1,0,1}^d \ {0}` and looks up `x = y - v` to report an explicit pair. Duplicate points are detected during mask construction (before OR-collapse) and reported as `reason = "duplicate_point"` with the two indices.

Complexity: `O(d * 7^d / word)` big-int bitwise work (independent of `M`), plus `O(M d)` to build/validate; memory `O(7^d)` bits for the live masks (a few temporaries during the loop; per-coordinate masks are generated and freed inside the loop).

### 1.2 Independent direct cyclic-coordinate check (`verify_direct_bucketed`, numpy; `verify_direct_pairwise`, pure Python)

No bitmask is used in either path. `verify_direct_pairwise` is the obvious `O(M^2 d)` loop with the direct predicate `|a_j - b_j| in {0,1,6}` for every coordinate (cyclic distance `<= 1`).

`verify_direct_bucketed` is an exact integer-accelerated version for large `M`:
1. Validate coordinates to int64 array. Choose `k = min(d, 6)` minimizing the heuristic cost `3^k (log2 M + 1) + M (3/7)^k (d-k+1)`.
2. Pack the first `k` coordinates as an exact base-7 integer key; sort the keys.
3. For each batch of query points, form the exact `3^k` neighbour keys `((x + offset) mod 7)` per coordinate (offset in `{-1,0,1}^k`), locate each key's bucket with `numpy.searchsorted`, and expand all candidate pairs `(query, candidate in bucket)`.
4. A candidate is a conflict iff on the remaining `d-k` coordinates `|diff| in {0,1,6}` for all coordinates (`diff` computed directly from integer coordinates). Self-pairs (same global point index) are excluded; duplicates are distinct global indices with identical coordinates and thus counted as conflicts.

All values fit int64 comfortably for `k <= 6` (`7^6 = 117,649`; coordinate sums at most 11), and all numpy arithmetic is integer, so no floating point is involved. `verify_both` runs both recommended methods and returns `ok = both_ok AND agreement`.

---

## 2. Benchmark results

Full data: `benchmark_results.json` (30 cases; every row PASS, expected/ok matched for both methods, method decisions agree 30/30). Each `(case, method)` ran in its own fresh subprocess; wall time excludes process start/interpreter/numpy import (worker internal timing) and RSS delta is `ru_maxrss(peak after) - ru_maxrss(before algorithm)` (macOS bytes; baseline ~32–52 MiB includes Python+numpy+point list).

### 2.1 Campaign seeds d=4..8 (all valid, both methods PASS)

| case | d | M | bitmask wall | bitmask RSS Δ (peak) | direct_bucketed wall | direct RSS Δ (peak) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `seed_d4` | 4 | 108 | 0.000 s | 0.0 (31.7) MiB | 0.000 s | 0.1 (31.8) MiB |
| `seed_d5` | 5 | 367 | 0.000 s | 0.0 (31.7) MiB | 0.003 s | 1.0 (32.9) MiB |
| `seed_d6` | 6 | 1,118 | 0.002 s | 0.4 (32.0) MiB | 0.009 s | 5.9 (37.5) MiB |
| `seed_d7` | 7 | 3,686 | 0.043 s | 1.5 (33.6) MiB | 0.283 s | 10.3 (42.4) MiB |
| `seed_d8` | 8 | 12,143 | 0.161 s | 19.5 (52.5) MiB | 0.731 s | 45.1 (78.3) MiB |

Pure-Python `direct_pairwise` (reference third method) also agreed: 0.002 s (d4), 0.037 s (d5), 0.451 s (d6); it was not run for d>=7 in the benchmark (quadratic).

### 2.2 Synthetic sparse/dense sets up to d=10 (all valid, both methods PASS)

| case | d | M | structure | bitmask wall | bitmask RSS Δ (peak) | direct_bucketed wall | direct RSS Δ (peak) |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| `dense_d8` | 8 | 11,664 | I4 x I4 | 0.317 s | 16.2 (49.3) MiB | 1.162 s | 19.9 (53.1) MiB |
| `dense_d9` | 9 | 39,636 | I4 x I5 | 2.113 s | 92.5 (129.6) MiB | 6.580 s | 43.9 (81.1) MiB |
| `ternary_d10` | 10 | 59,049 | {0,2,4}^10 | 6.370 s | 508.2 (548.5) MiB | 9.185 s | 49.8 (89.5) MiB |
| `sparse_d10` | 10 | 100 | random subset of {0,2,4}^10 | 7.630 s | 453.1 (492.9) MiB | 0.001 s | 0.3 (40.3) MiB |
| **`dense_d10`** | **10** | **134,689** | **I5 x I5** | **12.988 s** | **622.3 (673.2) MiB** | **32.264 s** | **72.0 (123.2) MiB** |

Here `I4` = `seed_d4` (108 points in `Z_7^4`), `I5` = `seed_d5` (367 points in `Z_7^5`); products of independent sets are independent in the strong product. `ternary_d4..d10` and `sparse_d4..d10` are also in the JSON. Observations:

* The bitmask runtime depends on `d` (bitset `7^d` bits = 35,309,407 bytes at d=10), not on `M`: `sparse_d10` (100 points) still costs ~7.6 s, while `dense_d10` (134,689 points) costs ~13.0 s. Direct bucketed cost scales with `M` and candidate density and is negligible for sparse sets.
* Direct `dense_d10` checked 49,430,863 candidate pairs (`k=5`); `dense_d9` 6,234,732 pairs (`k=5`); `seed_d8` 2,050,901 pairs (`k=4`). Earlier isolated (uncontended) timings were bitmask 15.9 s and direct 23.8 s for `dense_d10`, so expect roughly 10–30 s variation from CPU/load.
* Peak memory is dominated by the bitmask: at d=10 the bitset is 33.7 MiB and several live big-int temporaries push RSS to 0.5–0.7 GiB; direct bucketed peaks at ~0.1 GiB.

### 2.3 Negative / adversarial fixtures (all correctly rejected, both methods agree)

| case | d | M | defect | bitmask | direct_bucketed |
| :--- | ---: | ---: | :--- | :--- | :--- |
| `duplicate_d4` | 4 | 109 | duplicate of point 0 | reject `duplicate_point` | reject `duplicate_point` |
| `wrap_conflict_d4` | 4 | 109 | coordinate 6 -> 0 wrap conflict | reject `conflict` | reject `conflict` |
| `diagonal_conflict_d8` | 8 | 11,665 | +1 mod 7 in all 8 coords | reject 0.192 s | reject 0.097 s |
| `hidden_conflict_d10` | 10 | 134,690 | -1 mod 7 in all 10 coords | reject 7.238 s, 652.9 MiB Δ (705.0 peak) | reject 6.530 s, 73.2 MiB Δ (125.4 peak) |
| `translated_wrap_d4` | 4 | 108 | valid +1 mod 7 translation | accept | accept |

All negative cases had both methods return `ok=False` with valid explicit conflict pairs; `hidden_conflict_d10` found 17 conflicting endpoints in the bitmask.

---

## 3. Tests (`test_discrete_verify.py`, 13/13 PASS, exit 0)

Key coverage: seeds d=4..8 dual-method pass; each seed mutated by duplicate / near-conflict / translation; 10 targeted wrap-boundary fixtures including the naive-unmasked-shift false-negative regression `[(6,0),(0,0)]`; duplicates/singletons/empty; `d=1` maximal independent sets; 600 random differential trials (d=1..4, mixed uniform / boundary-heavy / clustered) where bitmask, bucketed (all k variants) and pure-Python pairwise all agree and every reported pair is verified; 60 random d=5,6 mixed trials; ternary^1..7 and dense products d=5..8; exact mask-helper invariants (bit counts 7^{d-1}, zero/six disjoint, single-bit cyclic shifts equal expected indices, shifted union stays inside `[0,7^d)`); 16 malformed input shapes rejected by all three methods; witness-dict contract; every `k=1..d` bucket choice agrees with brute force on 80 random trials; `verify_both` fail-closed structure.

---

## 4. Recommendation for the campaign verifier

1. **Primary exact method:** use the `7^d`-cell **shifted-union bitmask** (`verify_bitmask`) for `d <= 10` (covers all target records d=5..10). It is fast (<= 13–16 s even for 135k points at d=10), has no floating point, is independent of `M`, and its memory is predictable (`7^d` bits; ~0.7 GiB peak RSS at d=10). For `d >= 11` the cell bitset grows 7x per dimension (d=11: ~247 MiB bitset, multi-GiB temporaries) — either accept that cost only if needed, or use the point-index bitset as primary there, but keep the direct bucketed check.
2. **Cross-check (required by protocol):** use `verify_direct_bucketed` as the second, independent method for all witnesses. It is exact (integer arithmetic), has no bitmask logic, and handles `dense_d10` (134,689 points) in ~32 s / 0.12 GiB peak, `seed_d8` in ~0.7 s. For small witnesses (`M <= ~1200`) `verify_direct_pairwise` is a cheap third pure-Python oracle.
3. **Fail closed:** accept a discrete witness only if `validate_points` succeeds, `claimed_M == len(points)`, bitmask does not report duplicates, **both** methods return `ok=True`, and they agree on the decision; if either reports a conflict while the other does not, treat as verifier failure/reject. Also validate any reported `(i,j)` pair with the direct cyclic predicate.
4. **Validation:** reject booleans (`True` is an `int` subclass), floats, strings, coordinates outside `[0,6]`, wrong lengths, `d < 1`; `WITNESS_FORMAT.md` limits `d <= 16`. Handle `M <= 1`/empty as independent but require `claimed_M >= 1` at witness level.
5. **Concrete defect in the currently published shared verifier** (`checks/verify_lower_and_quantum.py`, read-only probe): `conflict_bigint_bitmask` is not the `7^d`-cell shifted-union bitmask; it is a coordinate-value bitset over point indices with loop over all points `j` and `d` big-int intersections, i.e. `O(d M^2 / word)` word operations (`details["bigint_bits"] = M`). It is logically correct (agrees with the direct method on all seeds, dense d=9/d=10 and wrap/duplicate fixtures), but on the `dense_d10` 134,689-point set it takes **108.84 s** vs **12.99 s** for the `7^d` shifted-union bitmask (~8.4x slower). More seriously, `conflict_direct_cyclic` is an `O(M^2 d)` numpy pairwise loop: `seed_d8` 7.9–17.3 s (vs 0.73 s bucketed), `dense_d9` **122.85 s** (vs 6.58 s), and `dense_d10` was not run because quadratic scaling extrapolates to >25 min (vs 32.3 s bucketed). Since `verify_discrete` runs both methods unconditionally, a dense d=10 candidate would stall the shared verifier for tens of minutes. Recommended fix: swap in `verify_bitmask` + `verify_direct_bucketed` (or keep the point-index method only as an optional third check for d>=11).
6. **Benchmark choice heuristic:** if `d <= 10`, always run cell-bitmask + bucketed; if `d >= 11` and M is modest, consider point-index bitset or bucketed; never run `O(M^2)` pairwise when `M > ~2000` and `d >= 5`.

---

## 5. Overflow / wrap pitfalls (explicit)

* **Plain `<< 7^j` is not a cyclic coordinate shift.** It drops the wrap-around neighbour and pushes bits into carry positions/crosses block boundaries. Regression in tests: for `d=2`, `[(6,0),(0,0)]` is a real conflict (coordinate 0 cyclic distance 1), but `((B << 1) & B) == 0` with unmasked shift — a false negative. Use the `ZERO_j`/`SIX_j` masked cyclic shifts above (or a wrap-free padded encoding, which costs `9^d` bits instead of `7^d`, ~436 MiB for d=10, and is not recommended at d>=10). Tests also check `S.bit_length() <= 7^d` on every case.
* **Python `~mask` is negative (infinite two's-complement).** `X & ~SIX_j` is fine for clearing bits (result nonnegative, bounded by `X`), but never use `~mask` alone as a finite bitmask or store it; if a nonnegative complement is needed use `ALL ^ mask` with `ALL = (1 << (7**d)) - 1`.
* **Python big ints do not overflow**, but the index space does grow: `7^10 = 282,475,249` bits (35.3 MB); `7^16` would be ~4.3 TB. Any port to fixed-width C/numpy (`uint64`) would overflow bit positions/index arithmetic for `idx >= 64` or `7^d > 2^63` (d>=23); do not use numpy bit masks for cell bitsets. In the direct bucketed path keep `k <= 6` (keys < 117,649, int64 safe) and use integer arrays only.
* **Naive `mask |= 1 << idx` per point is quadratic in memory traffic** (`O(M * 7^d / word)`): at d=10 M=134,689 this is ~10^12 word ops. Build the mask via a `bytearray` of `ceil(7^d/8)` bytes setting bits at `(idx >> 3, idx & 7)` and call `int.from_bytes(buf, "little")` (benchmark build at dense d=10: 2.5 s including validation). Keep byte order little-endian consistent with bit numbering.
* **Duplicates vanish under OR:** `x | x = x`; a duplicate set would otherwise pass the zero-conflict test with `bit_count < M`. Detect duplicates before/while building (`verify_bitmask` does; `bit_count == len(points)` must hold), or check `len(set(points)) == M` at witness level.
* **The zero shift must be excluded from the shifted union.** Including `v=0` makes `S` a superset of `B`, so `S & B != 0` always; also `U & B` for the full dilation is not a conflict test (it equals `B` only trivially because `B ⊆ U`). Use only nonzero moves as in the recurrence above.
* **`int.bit_count()` requires Python >= 3.10** (3.15 here); for older versions use `bin(x).count("1")`. `int.from_bytes` with an extra top byte is fine since valid indices never set padding bits; do not interpret padding bits as points.
* **Empty set / singleton:** both are conflict-free (`ok=True`); a lower-bound witness must separately require `claimed_M >= 1`.

---

## 6. Evidence summary & blockers

* `test_discrete_verify.py`: **13/13 PASS**, exit 0 (`test_results.json`, `test_output.txt`).
* `benchmark.py`: **30/30 cases PASS**, `all_pass: true`, both methods agree with expected decisions on every case (`benchmark_results.json`, `benchmark_progress.txt`, `benchmark_stdout.txt`).
* Shared verifier probe: seeds d=4..8 both shared methods return `conflict=False`; dense d=9 both agree `False`; dense d=10 shared bigint `False` (108.84 s); no correctness counterexample to shared bigint found, only the scalability/architecture defect described in §4.5 and §2.2 (shared direct is quadratic and was not run on dense d=10).
* **Blockers:** none for w14's deliverable. The shared verifier was not edited by this worker (read-only probe only), per scope.

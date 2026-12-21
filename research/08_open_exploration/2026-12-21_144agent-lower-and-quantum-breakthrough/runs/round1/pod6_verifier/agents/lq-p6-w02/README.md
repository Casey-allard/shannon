# w02 — Exact rational continuous-torus verifier reference

Agent: `lq-p6-w02` (Pod 6 verifier, Round 1). Scope: exact
`fractions.Fraction` reference implementation for the `continuous_torus`
witness format in `WITNESS_FORMAT.md`. This is verification infrastructure; it
does not claim a new lower-bound record.

## Files

- `torus_verifier.py` — module + CLI (`check`, `selftest`). Python standard
  library only (`fractions`, `json`, `re`, `itertools`, `dataclasses`,
  `argparse`); no numpy/scipy/float arithmetic in any acceptance decision.
- `test_torus_verifier.py` — 26 deterministic unit tests (coordinate grammar,
  boundaries, schema, improvement thresholds d=1..16, pairwise strategy
  cross-validation, CLI).
- `benchmark_torus_verifier.py` — deterministic synthetic rational packing
  benchmark; writes wall-clock diagnostics only, assertions are exact.
- `selftest_output.json` — captured `torus_verifier.py selftest` result
  (`PASS`, 101 cases).
- `test_output.txt` — captured unittest log (`Ran 26 tests ... OK`).
- `benchmark_output.json` — captured benchmark timings/metrics.
- `submission.json` — evidence-contract submission.

## Exact specification implemented

A witness is UTF-8 JSON with `kind == "continuous_torus"`, non-empty string
`witness_id`, `source` provenance object (both required by default; can be
relaxed with `require_metadata=False` / `--allow-missing-metadata` for
synthetic fixtures), positive integer `d`, nonnegative integer `claimed_M`, and
`points` a JSON list of exactly `claimed_M` lists of length `d`.

1. **Coordinate parsing.** Only two JSON types are accepted:
   - JSON integers with `type(value) is int` (booleans are explicitly rejected
     even though `bool` subclasses `int`);
   - strings matching `^[+-]?[0-9]+(?:/[0-9]+)?$` (ASCII digits, optional sign
     on numerator only, unsigned denominator, no whitespace/decimal point/
     exponent/underscore/unicode digits), with nonzero denominator.

   `Fraction` is called only after the strict regex passes. Floats, bools,
   null, arrays/objects, zero denominators, signed denominators, surrounding/
   internal whitespace, and malformed strings are rejected with
   `CoordinateError`.

2. **Range.** Every exact rational coordinate must satisfy
   `0 <= x < Fraction(7, 2)`. Thus `"7/2"`, larger values, and negatives are
   rejected; `"3499999999/1000000000"` is accepted.

3. **Count / distinctness.** `len(points) == claimed_M` and every point has
   length `d`. Points are canonical `tuple[Fraction, ...]` keys, so
   `"1/2"` and `"2/4"` (and JSON integer `0` vs `"0/5"`, `"-0/7"`) are
   duplicates. Duplicate detection is exact Fraction equality, not string
   equality.

4. **Exact pairwise condition.** For every pair,
   `max_i min(|x_i-y_i|, 7/2-|x_i-y_i|) >= 1` exactly. The optimized
   predicate `pair_conflicts` is equivalent to `cyclic_linf_distance < 1`:
   a pair is safe as soon as one coordinate has `1 <= |dx| <= 5/2` (inclusive
   boundary is on the passing side). The assignment phrasing
   `Fraction(M) > Fraction("3.2588407547461085") ** d` is implemented
   literally; baseline is exactly
   `6517681509492217/2000000000000000`.

## CLI and API

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    torus_verifier.py selftest --json-out selftest_output.json

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    test_torus_verifier.py -v

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    torus_verifier.py check witness.json [--require-improvement] [--method auto|brute|kdtree|cellhash]

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    benchmark_torus_verifier.py --json-out benchmark_output.json
```

`check` always prints a JSON report (`status` is
`PASS_CERTIFIED_IMPROVEMENT`, `PASS_VALID_NO_IMPROVEMENT`, or `FAIL`; booleans
`schema_ok`, `distinct_ok`, `pairwise_ok`, `packing_ok`,
`arithmetic_improvement`, `certifies_improvement`; exact `improvement_rhs`;
conflict pair/distance or duplicate indices; pair metrics). Exit code:
`0` iff the packing is valid (`packing_ok`); with `--require-improvement`,
`0` iff valid and `arithmetic_improvement`. Invalid/malformed files exit `1`.
The Python API `verify_witness(obj, method=..., require_metadata=...,
baseline=..., leaf_size=...)` returns `VerificationReport` without raising;
`certifies_improvement(M, d)` is the exact standalone predicate.

## Scalable exact pairwise strategy

Four strategies are implemented and cross-validated:

- `brute`: exact O(M^2 d) Fraction oracle.
- `kdtree` (default for `M > 64` via `auto`): balanced k-d tree over exact
  `Fraction` coordinates, splitting on the widest axis; leaves hold <= `leaf_size`
  (default 24) point indices. For a query `q` and node bounding box
  `[lo_k, hi_k]`, the per-coordinate function
  `y -> min(|q_k-y|, 7/2-|q_k-y|)` is a concave tent on `[0,7/2]`; on an
  interval it is minimized at an endpoint (or is 0 if `q_k` lies inside the
  interval). Hence `lb_k = 0` if `q_k in [lo_k,hi_k]`, else
  `min(cycdist(q_k,lo_k), cycdist(q_k,hi_k))` is a proved lower bound on the
  k-th coordinate cyclic distance for every point in the node. If any `lb_k >= 1`,
  the L-infinity distance to every point in the node is >= 1, so the node is
  safely pruned. All unpruned leaves are checked with exact Fraction
  `pair_conflicts`; therefore no conflict below 1 can be missed (soundness) and
  every leaf not ruled out is inspected (completeness). It avoids any global
  LCM scaling, so arbitrary distinct denominators cannot blow up integer sizes.
- `cellhash`: exact independent strategy in low dimension. Partition each
  coordinate into 7 half-open cells of width `1/2` (`floor(2x) in {0..6}`).
  If cyclic coordinate distance is `< 1`, cell-index difference mod 7 is in
  `{-2,-1,0,1,2}` (difference 3 has direct gap >1 and wrap gap >3/2). Every
  conflicting pair therefore lies in one of the `5^d` cyclic neighbour cells;
  all such pairs are checked with exact Fractions. Useful as an independent
  low-d oracle; `5^d` lookups per point make it intentionally not the default
  for high d.
- `auto`: `brute` for `M <= 64`, otherwise `kdtree`.

Metrics (`nodes_visited`, `pair_checks`, `cell_probes`, ...) are recorded in
the report. Timings are never acceptance evidence.

## Verification evidence (run on 2026-12-20, Python 3.15.0)

- `selftest`: `PASS`, **101 cases** — includes exact distance 1 pass, just
  below 1 fail direct and wrap side, `7/2` and negative rejection, equivalent
  duplicate spellings, bad types/strings, metadata, all thresholds d=1..16.
- `test_torus_verifier.py -v`: **Ran 26 tests ... OK** (exit 0).
- Exact thresholds found by `Fraction(BASELINE_STRING)**d` agree with
  `TARGETS.md` for d=5..16: minimal M =
  `[4, 11, 35, 113, 368, 1198, 3904, 12721, 41455, 135093, 440246, 1434689,
  4675422, 15236456, 49653182, 161811813]` for d=1..16. In particular
  d5: 367 fails / 368 passes; d6: 1197 fails / 1198 passes; d8: 12720 fails /
  12721 passes; d10: 135092 fails / 135093 passes.
- Synthetic valid rational packings verified (exact):
  3-point 1-D grid `{0,7/6,7/3}` Cartesian powers `3^d`: d=1..6 and d=7 (2187),
  d=8 (6561) via kdtree; perturbed grids with many distinct denominators
  (e.g. d=5, 15 distinct denominators) via brute/kdtree; `{0,1}^d` unit-cube
  boundary packings have every pair at distance exactly 1 and pass.
- Boundary/near-conflict findings in reference (all exact):
  - `(0,0)` vs `(1,0)` and `(0,0)` vs `(5/2,0)`: cyclic L∞ = `1` exactly,
    **pass**; `(0,0)` vs `(1-10^-9,0)` and `(0,0)` vs `(5/2+10^-9,0)`:
    L∞ = `1-10^-9` exactly, **fail** with exact conflict distance reported.
  - `"7/2"` rejected (half-open upper endpoint); `"-1/1000000000"` rejected.
  - `"1/2"` == `"2/4"` duplicates detected; JSON `0` == `"0/5"` detected.
  - Floats/bools, zero denominators, signed denominators, decimal/exponent/
    underscore strings, and whitespace-padded strings rejected.
- Benchmark (wall-clock diagnostics, machine load varies; metrics exact): one
  run in `benchmark_output.json`: d=5 M=243 kdtree 0.35s vs brute 1.18s vs
  cellhash 5.51s; d=6 M=729 kdtree 2.36s; d=7 M=2187 kdtree 13.38s; d=8
  M=6561 kdtree 55.27s; injected conflict d=5 detected in 0.04s. In an earlier
  ad-hoc run the same kdtree code took ~0.25/1.2/5.2/18.3s for d=5/6/7/8; load
  affects timings only, not exact results.

## Recommended specs and pitfalls

- **Never call `Fraction(s)` before strict validation.** Python `Fraction`
  accepts surrounding whitespace (including `\n`), decimal/exponent forms, and
  other lenient spellings. Use `re.fullmatch` with an explicit ASCII grammar
  (or `\Z`, not `$` — in Python `$` matches before a trailing newline).
- **Bool is an `int` subclass.** Check `type(x) is int`, not
  `isinstance(x, int)`. Reject JSON floats even if exactly representable.
- **Strict JSON:** Use `parse_constant` to reject `NaN`/`Infinity`/`-Infinity`
  (Python's `json` accepts them by default) and optionally reject duplicate
  object keys. Floats elsewhere still fail the integer type checks; never use
  them for coordinates.
- **Canonicalize with `Fraction`:** Compare distinctness by exact rational
  values, not by input spelling; `"1/2"` and `"2/4"` must collide. Keep `0`
  and `"0/5"` as the same point.
- **Range is half-open `[0, 7/2)`.** `7/2` is rejected, not treated as 0.
  Negative representations such as `"-0/7"` canonicalize to 0 (accepted);
  negative nonzero values are rejected.
- **Boundary direction:** conflict is strictly `< 1`; equality at cyclic
  distance 1 (direct difference `±1` or wrapped difference `±5/2`) **passes**.
  Use exact Fraction comparisons; floating rounding around 1 is dangerous.
- **Integer LCM scaling** is an exact alternative but can explode when many
  distinct large denominators occur; if used, cross-check with Fraction and
  avoid int64 overflow (`P < 2^62`, etc.). The reference k-d tree avoids LCM by
  comparing Fractions directly.
- **Cyclic distance formula** is `min(|dx|, 7/2 - |dx|)`; note the period is
  `7/2`, not `7/4`. Do not confuse half-period with period.
- **Metadata:** The format asks for `witness_id` and `source`; reference
  enforces them by default and offers an explicit opt-out for synthetic tests.
  No arbitrary dimension cap is imposed in the reference (`d >= 1`); the
  shared campaign verifier currently restricts `d <= 16` (format section 1
  says 1..16; continuous section is silent) — align deliberately.

## Read-only audit of shared `checks/verify_lower_and_quantum.py` (torus portion)

Audited without edits. Arithmetic cross-check: its `_torus_fraction_pairwise`
and `_torus_integer_pairwise` agree with this reference brute oracle on 200
random rational instances and on direct/wrap exact-1 and just-below-1 boundary
pairs; its `exact_bound_certificate` uses exact Fraction and matches the
threshold table.

**Concrete defect found (trailing newline accepted as a coordinate):**
`_RAT_COORD_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")` is used with
`_RAT_COORD_RE.match(value)`. In Python, `$` matches just before a trailing
newline, and `Fraction("1/2\n")` strips whitespace. Consequently
`parse_rational_coord("1/2\n", ...)` and `parse_rational_coord("1\n", ...)`
are accepted, and a full witness containing coordinate `"1/2\n"` passes
`verify_torus` (`ok=True, accepted=True`, no failed checks). Other surrounding
whitespace (`" 1/2"`, `"1/2 "`, `"1/2\r\n"`) is rejected. Fix: use
`_RAT_COORD_RE.fullmatch(value)` (or anchor with `\Z`), and add selftest
fixtures for `"1/2\n"` / `"1\n"`. The shared self-tests do not currently cover
this case.

Minor observations (not arithmetic defects): the large-M path certifies with
exact LCM-scaled integers (plus sampled Fraction cross-check) rather than
Fraction-only, as the format text requests; LCM size can grow with many
distinct denominators; and `d <= 16` is enforced although the continuous
format section only says vectors of length `d`.

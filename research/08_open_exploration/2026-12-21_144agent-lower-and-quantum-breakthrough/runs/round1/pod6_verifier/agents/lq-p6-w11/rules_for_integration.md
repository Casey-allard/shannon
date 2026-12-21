# Discrete `Z7^d` witness rules for verifier integration (w11)

Derived from `WITNESS_FORMAT.md` §1, `TARGETS.md`, `checks/README.md`, and the
strict prototype in this directory (`discrete_format.py`).  These are the rules
Pod 6 should enforce in `checks/verify_lower_and_quantum.py`.

## A. Mandatory JSON/schema/typing rules

1. **UTF-8 JSON object only.** Reject non-object top levels (`NOT_OBJECT`).
   Parse with a strict loader: reject raw `NaN`/`Infinity`/`-Infinity` tokens
   (`parse_constant`), non-finite numeric literals such as `1e400`
   (`parse_float` finiteness check), duplicate JSON object keys
   (`object_pairs_hook`), invalid UTF-8, trailing/truncated data, single-quoted
   pseudo-JSON and a UTF-8 BOM. Catch `JSONDecodeError`, other `ValueError`
   (including Python's >4300-digit int-literal limit), and `RecursionError`,
   and convert them to a parse rejection; never crash.
2. **Required top-level fields:** `witness_id`, `kind`, `d`, `claimed_M`,
   `points`, `source`. (`notes` is optional.) Missing any mandatory field is a
   rejection (`MISSING_FIELD` / `SOURCE_MISSING`).
3. **Integer typing rule: `type(v) is int` for `d`, `claimed_M`, and every
   coordinate.** Do NOT use `isinstance(v, int)`: Python `bool` is an `int`
   subclass, so `True`/`False` must be rejected for all three fields. Reject
   floats including `0.0`, `1.0`, `2.0`, `1e0`, `1e400`; reject strings
   (`"0"`, `"2"`), `null`, lists, and dicts. No coercion of numeric strings.
4. **`kind` must be a JSON string exactly equal to `"discrete_z7"`**
   (case-sensitive, no whitespace/aliases). Wrong type or value is rejected.
5. **`witness_id` must be a non-empty JSON string** (`type(v) is str`, not
   whitespace-only). Booleans/ints/nulls/lists are rejected. IDs must be unique
   across all verified witnesses/manifests in a run; `verify_paths`'s global ID
   uniqueness check is required. (For extra strictness one may reject leading/
   trailing whitespace and control characters, but this is not mandated by
   `WITNESS_FORMAT.md`.)
6. **`d` must be a JSON integer in `1..16` inclusive.** Reject `0`, `17`,
   negatives, booleans, floats, strings, null, and huge ints.
7. **`claimed_M` must be a JSON integer `>= 1`.** Reject `0`, negatives,
   booleans/floats/strings/null, and any value `!= len(points)`. Also reject
   `claimed_M > 7**d` (cannot exceed the universe cardinality).
8. **`points` must be a non-empty JSON array of JSON arrays.** Empty points
   are rejected regardless of `claimed_M` (`M >= 1`). Each row must be a
   `list` of exactly `d` coordinates (square rows; no ragged lists, no short or
   long rows).
9. **Coordinates must be canonical JSON integers in `[0, 6]`.** Do NOT reduce
   modulo 7: `-1`, `7`, `8`, `13`, `-7`, and huge ints such as `10**100` are
   rejected outright, never normalized to a representative. Validate row types,
   arity, coordinate types and ranges **before** any `tuple()`/`set()` hashing so
   unhashable values (nested lists, dicts) yield a validation error rather than
   a `TypeError`.
10. **Distinct points.** Duplicate integer tuples are rejected explicitly
    (`DUPLICATE_POINT`) before conflict certification; exact integer equality
    only (no modulo canonicalization). `len(set(points)) == len(points)`.
11. **Zero-conflict condition.** For every distinct pair there must exist a
    coordinate with cyclic distance `min(|dx|, 7-|dx|) >= 2`. Equivalently no
    pair has all-coordinate cyclic distance `<= 1`; equivalently no difference
    lies in `{-1,0,1}^d mod 7`. Two independent exact methods must both pass and
    agree; a method that is unavailable/not run is unresolved, never a pass.
12. **`source` provenance is mandatory.** `source` must be a JSON object with
    non-empty JSON strings `pod`, `agent`, and `method` (the
    `WITNESS_FORMAT.md` example and `templates/discrete_witness.json` include
    all three). Missing source, non-object source, missing/empty/non-string
    subfields are rejected. Extra source keys may be ignored with a warning.
13. **`notes` optional but typed.** If present it must be a JSON string; reject
    `null`, ints, bools, lists, dicts.
14. **Unknown extra top-level fields:** tolerate with a warning rather than
    reject (forward compatibility), unless the campaign later mandates a closed
    schema.
15. **Bound improvement:** compute the certificate with
    `Fraction(M) > Fraction("3.2588407547461085") ** d` (exact rational
    comparison only; float `root_display` is display-only). Accept a claimed
    record only when schema+distinctness+both conflict methods pass and exact
    bound comparison holds.
16. **Error reporting:** return structured error code + JSON path for every
    rejection; `accepted` must be `ok and schema_ok and distinct and both
    conflict checks clean`.

## B. Exact conflict algorithms and performance rules

17. **Definition:** conflict iff `y - x ∈ {-1,0,1}^d (mod 7)`.
18. **Scalable primary method (recommended): cached coordinate-value window
    bitsets over point indices.**
    - For each coordinate `i` and value `v`, build `B[i][v]` (an `M`-bit Python
      int) with bit `j` set iff point `j`'s coordinate `i` is within cyclic
      distance 1 of `v`. Build thousands of these masks via
      `bytearray((M+7)//8)` + `int.from_bytes(..., "little")` (do **not**
      repeatedly `|= 1 << j` into a growing big int: that is quadratic).
    - Precompute `window[i][v] = B[i][v-1] | B[i][v] | B[i][v+1]` **once** for
      all `i, v` (or build the three set bits per point directly into window
      buffers, as `exact_methods.conflicts_point_bitsets` does).
    - For each point `j`: `cand = window[0][p0]`; then for `i=1..d-1`
      `cand &= window[i][p_i]`; early-exit as soon as `cand` is a single bit
      (`cand & (cand-1) == 0`), because `cand` always contains self bit `j`.
      If `cand` has any other bit, point `j` conflicts; recover one partner with
      `others = cand ^ (1 << j)`.
    - Memory: `O(7 d M)` bits (for d=12, M=200k: 84 bitsets × 25 KB ≈ 2.1 MB;
      measured total process peak RSS ≈ 65 MB including the point list).
    - Exactness: pure integer bit operations; no approximations.
19. **Do NOT use a full-universe `7^d`-bit mask beyond small d.** One int needs
    `7^d` bits: d=8 0.72 MB, d=9 5.0 MB, d=10 35 MB, d=11 247 MB, d=12 1.73 GB
    **per integer**, and digit-rotation dilation keeps several temporaries +
    periodic digit masks alive. Our prototype's `universe_bitmask` refuses
    d=12 (`7^12 = 13,841,287,201 bits = 1.61 GiB`) and measured d=8 seed
    M=12143 at ~5.3 s wall (vs 0.57–0.79 s for the point-index bitset).
20. **Do NOT run the quadratic direct pairwise method at d=12, M~200k.** It is
    exact and independent (and ideal for small/medium validation), but
    `O(M^2 d)` work/allocations:
    - d=8 seed (M=12143): our chunked int16 `direct_numpy` 12.87 s; shared
      verifier `conflict_direct_cyclic` 13.52 s (measured at high host load).
    - Direct measurements at d=12 valid subsets (curated matrix, loadavg≈240):
      n=1000 0.30 s ours / 0.36 s shared; n=2000 1.53 / 1.45 s; n=4000
      4.41 / 3.50 s (quadratic).  Extrapolating n=4000 → 200k (×50² pairs)
      gives **~2.4–3.1 hours** under those host conditions; scaling the
      earlier d=8 seed measurement gives `(200000/12143)^2 * (12/8) ≈ 407x`
      → roughly **87–91 minutes**.  Either way it is order-of-hours, not
      time-safe for verification (and the shared row-slice version allocates
      `(M-i, d)` int64 arrays per `i`).
    - Abundant/early conflicts can make invalid random sets fast (direct scan
      returns on the first row with a conflict), but a valid set or a planted
      late conflict forces the full quadratic scan.
21. **Use the independent direct method where it is safe:** for M up to about
    `25k–40k` (all current seeds d≤8 have M≤12143) run `direct_numpy` or the
    shared `conflict_direct_cyclic` as method (ii). Our `direct_numpy` has an
    explicit `max_n` guard (default 40,000) and refuses larger O(M²) scans.
22. **For d≥9 / M~200k dual-method certification:** run the cached-window
    point-index bitset as primary; use an independent exact fallback for the
    second method rather than the O(M²) scan. Options: prefix-trie exact
    neighbor traversal (`exact_methods.conflicts_trie`; memory O(number of
    distinct prefixes), measured 1.09 s on d=8 seed M=12143, but it is slower
    at d=12/M=200k and should be run as a separate audited job), or a
    vectorised meet-in-the-middle direct check. Do not mark a witness
    `accepted` while method (ii) is only estimated/skipped.
23. **Shared verifier optimization (measured):** `conflict_bigint_bitmask`
    currently recomputes `OR` of three masks per point per coordinate on top of
    the AND. Precomputing window bitsets once is **1.56× faster** on the d=12
    M=200k valid probe: 275.69 s (shared) → 177.22 s (cached prototype), same
    exact answer, same peak RSS (~65 MB); both under a host at loadavg ≈ 145.
24. **Shared verifier `details["bigint_bits"] = M` is mislabeled** — it is the
    point count, not bit count. Cosmetic; rename or report
    `bitsets = 7*d` ints × `M` bits each.
25. **Host-load caveat:** all wall times in this directory were measured on a
    shared 8-logical-CPU host with loadavg up to ~145 during the 144-agent
    campaign. Record `loadavg` per cell (bench does); use ratios and asymptotic
    complexity, not absolute seconds, for decisions.

## C. Concrete findings against the shared verifier (audited read-only)

`results/shared_verifier_audit.json`: 79 strict cases, prototype mismatches 0,
shared-verifier mismatches **8** (all false accepts):

- `source.method` is not checked at all (`verify_discrete` lines ~357–363 only
  require `source.pod` and `source.agent`). Accepted as `verified` with exit
  code 0: missing `method`, `method=""`, `method="  "`, `method=null`,
  `method=3`. `WITNESS_FORMAT.md`'s provenance example/template requires
  `method`; strict policy requires non-empty string.
- `notes` has no type check: `notes=null`, `notes=3`, `notes=["x"]` are
  accepted; strict policy requires a string when present.

All other tested pitfalls match the strict prototype: bool vs int, integral
floats/`0.0`/`1e0`, strings, null, unhashable coordinate lists/dicts,
`d=0/17/huge`, non-square/ragged rows, empty points, duplicate points,
out-of-range canonical coordinates (`-1`,`7`,`8`,`13`,`-7`, huge), `claimed_M`
typing/mismatch/zero/negative, wrap-around conflicts, duplicate JSON keys,
NaN/Infinity/`1e400`, invalid UTF-8/BOM/trailing/truncated JSON, huge int
literal, missing fields, source pod/agent typing, witness_id and kind typing.
Shared verifier `--selftest` itself passes 60/60 (`results/shared_selftest.log`);
the misses are strictness gaps outside its current fixtures.

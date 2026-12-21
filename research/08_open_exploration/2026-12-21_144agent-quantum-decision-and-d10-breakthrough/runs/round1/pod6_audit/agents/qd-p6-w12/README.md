# qd-p6-w12 — Independent exact rational torus checker and half-grid equivalence audit

**Pod 6 (independent adversarial auditor), Round 1 — complete.**
**Result: PASS — 859/859 assertions, exit 0, empty stderr, 42/42 verdicts agree
with the pinned verifier, 12/12 equivalence tests pass.**

An independent, stdlib-only reimplementation of the exact rational
continuous-torus packing checker on `(R / (7/2) Z)^d`, written from first
principles with `fractions.Fraction` and without importing any verifier code.
It is tested on 42 generated fixtures (16 valid packings, 6 conflicting
packings, 20 schema/parse rejections), cross-checked against the pinned
`checks/verify_lower_and_quantum.py` v1.1.0 (`sha256
da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`,
selftest 64/64), and used to computer-check the half-grid rounding equivalence
`M_torus(d) = alpha(C7^strong d)`.

Round-1 isolation was respected: no Pod-1..5 Round-1 output was read. Only the
shared campaign briefs/README, `checks/README.md`, the shared verifier (read
only, `--schema`/`--selftest`/`--witness` CLI only), and prior-campaign
`ROUNDING_LEMMA.md` / `WITNESS_FORMAT.md` were consulted.

## Deliverables

| Path | Description |
| :--- | :--- |
| `independent_torus_checker.py` | Standalone independent exact Fraction checker, Z7 half-grid maps, LCM cross-check, equivalence tests, CLI. |
| `make_fixtures.py` | Deterministically regenerates all 42 fixtures + `fixtures/expected.json`. |
| `run_audit.py` | Runs the independent checker, pinned verifier subprocesses, all cross-checks; writes `outputs/`. |
| `fixtures/*.json` (43 files) | 42 witnesses + `expected.json` manifest with expected verdicts/checks/methods. |
| `outputs/run_console.txt` | Captured stdout of full audit run (exit 0, 0 stderr bytes). |
| `outputs/audit_summary.json` | Machine-readable results, per-fixture table, findings, assertions. |
| `outputs/independent_report.json`, `outputs/independent_stdout.json` | Independent checker results (in-process report and standalone CLI stdout, byte-identical). |
| `outputs/independent_positive_stdout.json` | Independent CLI on the 16 valid fixtures only (exit 0). |
| `outputs/equivalence_report.json`, `equivalence_cli_report.json` | 12 half-grid/LCM equivalence tests (identical in-process and CLI output). |
| `outputs/verifier_report.{json,stdout.json,stderr}` | Pinned verifier on all 42 fixtures (`--json-out` and stdout byte-identical). |
| `outputs/verifier_positive_report.*` | Pinned verifier on the 16 valid fixtures only (exit 0). |
| `outputs/verifier_negative_report.*` | Pinned verifier on the 26 rejected fixtures only (exit 1). |
| `outputs/verifier_schema.json`, `outputs/verifier_selftest.json` + `.stderr` | Verifier interface and 64/64 selftest captures. |
| `submission.json` | Machine-readable summary with hashes of every artifact. |

## Exact convention implemented

For `x, y in [0, 7/2)^d`, with `PERIOD = Fraction(7, 2)`:

```
cyc_i(x, y)   = min(|x_i - y_i|, PERIOD - |x_i - y_i|)
cyc_Linf(x,y) = max_i cyc_i(x, y)
```

A pair **conflicts** iff `cyc_Linf(x, y) < 1`, equivalently
`cyc_i(x, y) < 1` for **every** coordinate `i`. A witness is a valid packing
iff it has `claimed_M = len(points)` distinct exact rational points in
`[0, 7/2)^d` and no conflicting pair. The boundary is **strict**: distance
exactly 1 in one coordinate is allowed; `cyc_Linf >= 1` is an existential over
coordinates (a single far coordinate suffices), not a requirement that every
coordinate be `>= 1`. The primary certification route in
`independent_torus_checker.py` is exact `Fraction` pairwise arithmetic for
every pair, lexicographically first conflicting pair reported.

### Parsing / schema details mirrored from the pinned protocol

- `kind == "continuous_torus"`, `witness_id` non-empty string, `source` object
  with non-empty `pod`/`agent`/`method`, optional `notes` must be string,
  `d` integer in `1..16`, `claimed_M` integer `>= 1`, `points` a list.
- Coordinates: JSON `int` (bool explicitly rejected) or strict rational string
  matching `[+-]?[0-9]+(?:/[0-9]+)?` via `fullmatch`, then
  `0 <= Fraction(value) < 7/2`.
- `claimed_M == len(points)`; duplicates compared after `Fraction`
  canonicalization (`"1/2"` and `"2/4"` are duplicates).
- Strict JSON: duplicate object keys, `NaN`/`Infinity`, and non-finite float
  tokens are rejected at parse time.
- `ok` requires every schema and mathematical check; `status = "verified"` and
  `accepted = True` iff `ok` and the mathematical packing/no-duplicate test
  passed. For example, a `claimed_M` mismatch rejects an otherwise valid
  packing.

Also implemented and cross-checked: exact integer-LCM scaling
(`D = lcm(2, denominators)`, `P = 7D/2`, coordinates `a/D`; conflict iff every
coordinate has `min(|a-b|, P-|a-b|) < D`). It was independently re-derived
(no verifier code imported) and agrees with `Fraction` on all 22 parsed
fixtures and 5,000 random rational pairs.

## Half-grid rounding equivalence to discrete `Z_7`

Maps:

```
e : Z_7^d -> (R/(7/2)Z)^d,   e(z) = z/2          (half-grid embedding)
R : (R/(7/2)Z)^d -> Z_7^d,   R(x)_i = floor(2 x_i + 1/2) mod 7
```

1. **Half-grid is scaled-isometric.** For `a, b in Z_7` with cyclic distance
   `delta = min(|a-b| mod 7, 7 - ...) in {0,1,2,3}`, the torus cyclic distance
   of `a/2, b/2` is `delta/2` (exact; no wrap ambiguity since `delta/2 <= 3/2
   < 7/4`). Hence `cyc(a/2,b/2) < 1 <=> delta < 2 <=> delta <= 1`: conflict on
   half-grid points is exactly `C7^strong d` conflict. Therefore every
   zero-conflict `Z_7^d` code embeds to a valid torus packing of the same size
   (`M_torus(d) >= alpha(C7^strong d)`), and `R(e(z)) = z`.
2. **Rounding preserves far pairs.** Scale to `X = 2x in [0,7)^d`; torus
   distance `>= 1` becomes scaled cyclic distance `>= 2`. If a pair has scaled
   cyclic distance `delta' in [2, 7/2]` in some coordinate, then with an
   appropriate lift `R(X) - R(Y) = floor(Y + delta' + 1/2) - floor(Y + 1/2)`
   lies in `{floor(delta'), floor(delta')+1} subset {2,3,4}`, all of cyclic
   `Z_7` distance `>= 2`. Thus every valid torus packing maps to a
   zero-conflict `Z_7^d` code, injectively (coincident rounded vectors would
   contradict the far coordinate), of the same size
   (`M_torus(d) <= alpha(C7^strong d)`).
3. Therefore `M_torus(d) = alpha(C7^strong d)` for every `d`: continuous-torus
   packings give no finite-d advantage over explicit `Z_7^d` codes.

### Computer checks (`--equiv-tests`, 12/12 pass)

| Test | Counts | Violations |
| :--- | :--- | ---: |
| `embed_scaled_isometry_d1_exhaustive` | 49 pairs | 0 |
| `embed_scaled_isometry_d2_exhaustive` | 2,401 pairs | 0 |
| `embed_conflict_equivalence_d3_exhaustive` | 58,653 pairs | 0 |
| `round_embed_identity_d1_d2_d3_exhaustive` | 399 vectors | 0 |
| `rounding_preserves_far_grid_N56_d1` | 19,110 pairs, 8,330 far | 0 |
| `rounding_difference_subset_2_3_4_grid_N56` | 33,320 combinations | 0 |
| `rounding_preserves_far_random_rationals` | 5,000 samples, 3,721 far | 0 |
| `rounding_difference_adversarial_near_boundary` | 2,226 cases | 0 |
| `random_torus_packings_round_to_same_size_z7_code` | d=1..4 greedy sizes 3,5,12,20 | 0 |
| `random_z7_codes_embed_to_valid_torus_packings` | 173 points | 0 |
| `z7_alpha_C7_equals_3_exhaustive` | alpha=3, witness `[0,2,4]` | — |
| `integer_lcm_scaling_equals_fraction_random` | 5,000 pairs | 0 |

Every one of the 16 valid fixtures was additionally checked: rounded Z7 code
has the same size, is zero-conflict, re-embeds to a valid torus packing, and
`R(e(R(p))) = R(p)` holds (16/16).

## Fixtures and cross-check against the pinned verifier

42 fixtures (`fixtures/expected.json` records expected verdict, failed checks,
and method for each):

- **16 valid packings** (independent = verifier = `verified`): d=1 M=1, M=3
  integer/rational/off-grid/unsorted/non-canonical strings; exact boundary
  (`0` vs `1`, and cyclic wrap `3` vs `1/2`); one-far-coordinate cases; d=2
  M=9 grid; d=2 M=10 half-grid (`z/2` of a zero-conflict `Z7^2` set) and an
  off-half-grid isometric translate; d=5 M=219 and M=220 product subsets.
- **6 conflicting packings** (independent = verifier = rejected on
  `conflict_certificate`, first pair identical): below-1 near miss, wrap-around
  conflict, equal-fraction duplicate (also fails `duplicates_unique`), d=2
  all-coordinates-close, wrap+close, and d=5 M=221 `[1/4,0,0,0,0]` conflict at
  pair `(0,220)`.
- **20 schema/parse rejections** with identical failed-check names on both
  checkers: endpoint `7/2`, negative coordinate, JSON float, bool, zero
  denominator, whitespace/trailing newline, negative denominator, coordinate
  `4`, wrong point length, `claimed_M` mismatch/non-int, missing/empty
  `witness_id`, missing `source`, non-string `notes`, `d=0`/`d=17`,
  `points` not a list, and an intentionally duplicate-JSON-key file rejected
  at strict parse (`json.strict_parse`, kind `parse_error`).

Results (all from `outputs/audit_summary.json`):

| Check | Result |
| :--- | :--- |
| Pinned verifier sha256 == pinned v1.1.0 | true |
| Pinned verifier selftest | 64/64 matched, exit 0 |
| Independent matches expected | 42/42 |
| Pinned verifier matches expected | 42/42 |
| Independent vs verifier verdicts (`ok`, `accepted`, `status`) | 42/42 |
| Failed-check-name agreement (modulo verifier-only `fraction_crosscheck_sample`) | 42/42 |
| First conflict pair agreement (6 known pairs) | 6/6 |
| Exact bound certificate agreement | 27/27 |
| Method selection agreement | 27/27 |
| SHA-256 field agreement | 42/42 |
| Integer-LCM vs Fraction on parsed fixtures | 22/22 |
| Rounding equivalence on valid fixtures | 16/16 |
| Verifier positive-only run | exit 0, 16/16 accepted |
| Verifier negative-only run | exit 1, 0/26 accepted |
| Verifier all-fixture run | exit 1, 16/42 accepted, 26 rejected |
| Cross-run result consistency (mixed vs focused runs) | 42/42 identical |
| Audit assertions | **859/859** |

Reproduce from this directory:

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_fixtures.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR="$PWD/tmp_work" \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_audit.py \
  > outputs/run_console.txt 2> outputs/run_console.stderr
```

`run_audit.py` recreates `tmp_work/` for the verifier's ephemeral selftest;
it is empty after a run and should be removed/left empty. No `__pycache__`,
`.pyc`, compiled binaries, installs, git commands, or writes outside this
agent directory were used.

## Findings — discrepancies and convention ambiguities

### D1. Schema says "Fraction direct for pairs*d <= 2e6", but the code switches at 120,000

`checks/verify_lower_and_quantum.py --schema` (`limits_and_conventions.
torus_large_M_method`) states:

> `exact integer LCM scaling equivalent to Fraction; Fraction direct for pairs*d <= 2e6`

The actual `verify_torus` code computes
`pairs = M * (M - 1) // 2 * d` (already coordinate-pair comparisons) and
chooses `exact_fraction_pairwise` iff `pairs <= 120_000`; otherwise it uses
`exact_integer_lcm_pairwise` plus a sampled Fraction cross-check named
`fraction_crosscheck_sample`. Evidence from fixtures:

| Fixture | M | d | `M(M-1)/2*d` | verifier `details.method` |
| :--- | ---: | ---: | ---: | :--- |
| `pos_d5_M219_fraction_branch.json` | 219 | 5 | 119,355 | `exact_fraction_pairwise` |
| `pos_d5_M220_lcm_branch.json` | 220 | 5 | 120,450 | `exact_integer_lcm_pairwise` |
| `neg_d5_M221_conflict_lcm_branch.json` | 221 | 5 | 121,550 | `exact_integer_lcm_pairwise` |

So for every value in `(120000, 2000000]` the schema's claimed direct-Fraction
route is already not the route taken. Also the docstring's "fractions.Fraction
parsing only for certification" is not literally true for large sets: the
integer-LCM path certifies all pairs in exact integers and only samples
Fraction pairs. **Impact: documentation/claim-precision only.** The integer
fallback is mathematically exact and equivalent; all 42 verdicts, conflict
pairs, pair counts and bound certificates agree with the independent
all-Fraction checker, and the independent LCM re-derivation agrees with
Fraction on every parsed fixture and 5,000 random pairs. Recommend updating
the schema text to `<= 120000` (or documenting the actual threshold), and
noting that `details["pairs_checked"]` is the point-pair count `M(M-1)/2`,
whereas the branch variable `pairs` is the coordinate-pair count
`M(M-1)/2*d`.

### A1. Domain is strictly half-open `[0, 7/2)`; inputs must be normalized

`x = 7/2` (equal to 0 mod the period), negative representatives such as
`-1/7`, and values `>= 7/2` such as `4` are rejected as schema/range errors
rather than reduced. JSON floats are rejected even when exact (`0.5`); use
rational strings or JSON ints. Witness producers must canonicalize modulo
`7/2` into `[0, 7/2)` before submission. The `[0, 7/2)` precondition also
keeps the integer-LCM fallback's `P - |a-b|` non-negative.

### A2. Rational-string grammar is permissive in places and strict in others

Accepted by the regex: leading `+`, leading zeros, explicit denominator `1`,
`-0` (normalizes to 0). Rejected: surrounding whitespace, trailing newline,
expressions, negative denominators (`1/-2` via regex). `1/0` passes the regex
and is rejected by `Fraction` as a parse error. Duplicate detection and range
checks are on the canonical `Fraction` value (`1/2` and `2/4` are duplicates).

### A3. Strict boundary and `L_infinity` semantics

Conflict is strict (`all coordinates cyc < 1`); distance exactly 1 in any one
coordinate is valid. `cyc_Linf = max_i cyc_i`, so "cyclic L∞ ≥ 1 modulo 7/2"
means there exists a far coordinate. Verified explicitly with exact-boundary,
wrap-boundary, single-far-coordinate and below-1 conflict fixtures.

### A4. Duplicates / `claimed_M` rejection interaction

Equal-fraction duplicates fail both `duplicates_unique` and
`conflict_certificate` (distance 0). A `claimed_M` mismatch yields
`status=rejected` even when the underlying packing is mathematically valid;
`accepted_as_certificate` only counts fully accepted witnesses.

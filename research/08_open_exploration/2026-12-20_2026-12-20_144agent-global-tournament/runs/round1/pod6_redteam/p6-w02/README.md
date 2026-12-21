# p6-w02 — Independent Species-1 gate checker and boundary tests

**Agent:** `p6-w02` (Pod 6 red-team, Round-1 pre-sync)
**Status:** `computer-assisted (exact arithmetic)` for the threshold audit; the shared-verifier
divergences are deterministic black-box subprocess observations. This is **not** a candidate,
makes no Θ(C₇) claim, and has `is_candidate: false`, `gate_passed: false`.

## What is here

- `script.py` — self-contained independent implementation of the Species-1 gate from
  `COMMON_BRIEF.md` A.2. It does **not** import `checks/verify_candidate.py` or any candidate
  evaluator. It builds 177 synthetic candidate directories under a `tempfile`, runs the
  independent checker on each, then runs
  `research/08_open_exploration/.../checks/verify_candidate.py` as a black-box subprocess on
  the same directory and compares the `passed` booleans and failed-check reasons.
- `output.json` — exact stdout of `script.py` (deterministic; a second run was byte-identical).
- `submission.json` — machine-readable summary.

Rerun from the repository root (about 33 s):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6-w02/script.py
```

## Independent checker semantics (strict reading of A.2)

- `species` must be a JSON **string**; stripped/lowercased with `-`/space → `_`, accepted
  species-1 spellings are `species1`, `species_1`, `1`, `d_asymptotic_obstruction`,
  `d_asymptotic`. Checked on manifest and output.
- `candidate_id` must be **absent** from the evaluator output or exactly equal to
  `manifest.candidate_id` (explicit JSON `null` is present and rejected).
- `metric_name` must be in the **evaluator output** as a string with `len(strip) >= 5`
  (no manifest fallback).
- `direction` must be in the **evaluator output** and strip/lower equal `higher_is_better`
  (no manifest fallback, no aliases).
- `values` is an object; for each `d = 4,5,6,7` the first present key in the shared alias
  order `d{d}` > `d={d}` > `{d}` > `dimension_{d}` > `d_{d}` is used.
- Values must be finite numbers (JSON bool excluded; Python ints are arbitrary-precision
  finite; floats must satisfy `math.isfinite`).
- For `d = 5,6,7` the value must be **strictly greater than the exact rational**
  `(3/7)^d`, compared with `fractions.Fraction` on the exact number carried by the JSON
  token, not against a rounded float. `d = 4` is required finite only; being at/below
  `(3/7)^4` is advisory and never fails.

## Results

**177 cases: 161 agreements, 16 disagreements; independent expectations matched 177/177.**
All 161 agreements include every normative pass/fail case: exact pass, each missing `d`,
non-finite/bool/string/null/list at each `d`, negative/zero margins, large finite margins
(1e300, `sys.float_info.max`), `d=4` at/below baseline and negative, wrong species,
`candidate_id` mismatch, short/whitespace `metric_name`, wrong direction, junk keys,
alias acceptance, and alias collisions. The shared verifier exited `0` iff `passed` and `2`
otherwise on every case (including its `OverflowError` path).

### 1. Alias collision precedence (observed in shared verifier)

For each dimension the shared verifier uses the **first present key** in this order:

```
d{d}  >  d={d}  >  {d}  >  dimension_{d}  >  d_{d}
```

The first present key wins even when it is a non-finite string, bool, or `null`; there is
**no fallback** to a later well-typed alias. Pairs tested at `d=5` in both directions:
`d5` over `d=5`, `d=5` over `5`, `5` over `dimension_5`, `dimension_5` over `d_5`;
`d5` over `d=5` and `d7` over `d=7` also confirmed. For example
`{"d5": "0.1", "d=5": 0.1}` fails; `{"d5": 0.1, "d=5": 0.0}` passes;
`{"d4": "bad", "d=4": 0.1}` fails.

### 2. Strict local-decay threshold is not enforced at the float boundary

The shared verifier compares against `(3.0/7.0)**d`, which for `d=5,6,7` is **2 ULPs below**
the correctly rounded exact rational and **below the exact rational itself**. The independent
checker compares against exact `Fraction(3,7)**d`.

| d | shared baseline `(3.0/7.0)**d` | nearest float to exact `(3/7)^d` | smallest double strictly above exact |
|---|---|---|---|
| 5 | `0.014458261438686257` | `0.014458261438686261` (2 ULP up, still < exact) | `0.014458261438686263` |
| 6 | `0.0061963977594369675` | `0.006196397759436969` (2 ULP up, still < exact) | `0.00619639775943697` |
| 7 | `0.0026555990397587` | `0.002655599039758701` (2 ULP up, still < exact) | `0.0026555990397587013` |

Consequences (6 disagreements, all shared **pass** / independent **fail**):

- Value equal to the evaluator's own `(3.0/7.0)**d`: both reject (this is the only
  "equality" that fails in the shared verifier).
- Value equal to the **correctly rounded exact rational** `float(Fraction(3,7)**d)`:
  shared **accepts** at d=5,6,7; it is not strictly above exact `(3/7)^d`.
- Value equal to `nextafter((3.0/7.0)**d, +inf)`: shared **accepts** at d=5,6,7; still
  below exact `(3/7)^d`.
- Only the smallest double strictly above exact passes both (positive boundary cases).

`threshold_audit` in `output.json` records the exact ULP/rational comparisons. This is exact
arithmetic, not numerical tolerance.

### 3. Shared verifier laxness vs. literal A.2 (8 disagreements, shared pass / independent fail)

- **metric_name fallback:** output omitting `metric_name` passes if `manifest.metric_name`
  is valid. (Explicit output `null` or `""` shadows the fallback and fails.)
- **direction fallback:** output omitting `direction` passes if `manifest.direction` is
  valid.
- **direction aliases:** shared accepts `higher`, `higher_is_better_nonnegative`, and
  `higher_is_better`; independent accepts only `higher_is_better`.
- **species `str()` coercion:** shared accepts JSON integer `1` as species `"1"` → `species1`
  in both manifest and output; independent requires a JSON string.
- **candidate_id null:** shared treats explicit output `"candidate_id": null` as absent and
  passes; independent accepts only a missing key or an exact match.

### 4. Shared verifier robustness: finite huge ints raise `OverflowError`

A finite JSON integer `10**400` at `d=5` (or `d=4`) makes `_finite_number`'s
`float(x)` raise `OverflowError: int too large to convert to float`. The CLI catches it at
top level and emits `passed: false` with an `"error"` and **no checks/failed_checks**, rather
than a clean per-check verdict. The independent checker treats Python ints as exact finite
numbers, so `d5 = 10**400` and `d4 = 10**400` pass. The same error occurs for
`d5 = -(10**400)` (both reject, but shared aborts with an error rather than reporting which
margin failed). This is a robustness bug, not a mathematical disagreement in the gate.

### 5. `d=4` advisory reporting quirk (does not affect pass/fail)

The shared check id is `advisory.d4_above_local_decay`, but it is appended with
`passed: true` **only when** `d4 <= (3/7)^4` (against the shared float baseline). When
`d4 > (3/7)^4` no advisory entry is emitted. All finite `d=4` cases at/below/above the
baseline pass as required. Explicitly, `d4` at the shared baseline, zero, or `-1.0` emits
the advisory entry; `d4 = 1.0` and the correctly rounded `(3/7)^4` emit no advisory.

## What is exact vs. what is numerical

- **Exact:** the independent threshold comparisons and the ULP/rational audit in
  `threshold_audit` use `Fraction` with no tolerance. The alias/field checks are exact
  structural predicates.
- **Runtime/black-box:** the shared-verifier disagreements are deterministic outcomes of
  running the frozen `checks/verify_candidate.py` CLI (version `2026-12-20-v1`) as a
  subprocess on synthetic candidate directories. `script.py` asserts the observed
  divergence set exactly; if the shared verifier changes, the script fails loudly instead
  of silently drifting.

## Falsifier

Run the rerun command above. `script.py` asserts 177/177 independent expectations and
exactly the 16 listed divergence cases; the threshold audit is also directly checkable with
`Fraction`. Any shared-verifier change that makes one of the 16 cases agree (or creates a new
disagreement) changes the assertion and exits non-zero, falsifying the corresponding finding.

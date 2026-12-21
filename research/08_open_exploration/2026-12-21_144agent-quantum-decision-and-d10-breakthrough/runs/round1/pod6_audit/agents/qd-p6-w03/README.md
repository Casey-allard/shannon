# qd-p6-w03 — deterministic adversarial fixture suite for the exact `Fraction` `continuous_torus` path

**Pod:** 6 (independent adversarial auditor) · **Agent:** `qd-p6-w03` · **Round:** 1 (isolated; no Pod-1..5 outputs read)

This deliverable exercises only the pinned verifier's `kind: "continuous_torus"` exact-rational
path in `checks/verify_lower_and_quantum.py` v1.1.0
(sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`).
It provides 129 deterministic fixtures (29 that must be accepted, 100 that must be rejected),
per-fixture verifier captures (exit code, stdout JSON, empty stderr hash), exact expected and
observed `failed_checks`, an independent exact-arithmetic reimplementation, and a replay
determinism check.

## Result

- **129 / 129 per-fixture assertions passed** (`captured/run_log.json`, `all_assertions_passed: true`).
- **Expected accept: 29** — every one exited **0**, `accepted: true`, `status: "verified"`,
  `failed_checks: []`.
- **Expected reject: 100** — every one exited **1**, `accepted: false`, `status: "rejected"`,
  with the exact ordered `failed_checks` predicted in `EXPECTED.json`.
- **No accept/reject defect found in the pinned v1.1.0 `continuous_torus` path within this test scope.**
- Independent reimplementation: **129/129 verdict agreements, 0 method disagreements**
  (`captured/independent_check.json`).
- Replay determinism: **129/129 identical stdout bytes, exit codes, empty stderr and saved report files**
  (`captured/determinism.json`); re-running the fixture builder reproduces byte-identical
  fixtures + `EXPECTED.json` (`captured/build_determinism.json`).
- Pinned verifier `--selftest` passes **64/64**; its sha256 is unchanged before/after
  (`captured/verifier_selftest.json`, `captured/verifier_identity.json`).

## Exact convention tested

Torus `(R / (7/2) Z)^d`. For a pair of points and each coordinate `k`:

`cyc_k = min(|a_k - b_k|, 7/2 - |a_k - b_k|)`.

A pair is confusable/conflicting iff **every** coordinate has `cyc_k < 1`.
A witness is accepted iff `points` is duplicate-free and **every** pair has **at least one**
coordinate with `cyc_k >= 1`. Thus distance **exactly 1 passes**, including on the wrap side
(`0` vs `5/2`). Coordinates are half-open: `0 <= x < 7/2`; the endpoint `7/2` is rejected.
Coordinate values are JSON integers or strict rational strings `p` / `p/q`
(`[+-]?[0-9]+(?:/[0-9]+)?` with `fullmatch`, ASCII digits only); floats and decimal strings are rejected.

## Deliverables

| Path | Contents |
|---|---|
| `scripts/build_fixtures.py` | Deterministic generator for `fixtures/*.json` and `EXPECTED.json` (stdlib only). |
| `scripts/run_suite.py` | Runs the pinned verifier once per fixture with `--witness ... --json-out ...`, captures stdout/stderr/exit code, asserts expected `accepted`/`status`/`result_kind`/exact ordered `failed_checks` plus detail assertions; also runs accept-only and all-fixture batches. `--determinism` replays all 129 checks and compares bytes. |
| `scripts/independent_check.py` | Does **not** import the verifier. Own strict JSON reader + exact rational schema reimplementation; two independent exact math methods for the pairwise condition (Fraction with 7/4 symmetry; integer LCM scaling), per-fixture math certificates. |
| `scripts/check_build_determinism.py` | Regenerates fixtures and verifies the fixture manifest + `EXPECTED.json` are byte-identical. |
| `fixtures/` (129 files) | JSON witnesses, including raw-byte fixtures for bare `NaN`/`Infinity` tokens, duplicate JSON keys, trailing comma, BOM and invalid UTF-8. |
| `EXPECTED.json` | Full expectation table (id, category, description, file, expected `accepted`/`ok`/`status`/`exit_code`/`result_kind`/ordered `failed_checks`, and extra detail assertions). |
| `captured/reports/<id>.json` | Pinned-verifier JSON report for each fixture (`--json-out`; asserted byte-equal to stdout). |
| `captured/run_log.json` | Per-fixture expected vs actual, fixture/report sha256, assertion status, batch controls, counts, verifier sha256 before/after. |
| `captured/exit_codes.json` | Verifier process exit code for every fixture (0 for all 29 accepts, 1 for all 100 rejects). |
| `captured/summary.md` | Human-readable per-fixture PASS table with actual `failed_checks`. |
| `captured/batch_accept.json`, `captured/batch_all.json` | Batch controls: 29 accepted witnesses together exit 0 (29/29 accepted); all 129 together exit 1 with summary passed=29, failed=100, accepted_as_certificate=29. |
| `captured/independent_check.json` | Independent verdict + two-method exact distance/conflict certificates per fixture. |
| `captured/determinism.json`, `captured/build_determinism.json` | Byte-determinism evidence. |
| `captured/verifier_selftest.json`, `captured/verifier_schema.json`, `captured/verifier_identity.json` | Pinned verifier selftest (64/64), schema export, hash/version identity. |
| `captured/stderr/` | Empty: no verifier invocation wrote to stderr (hash of empty stderr recorded in every run-log entry). |
| `submission.json` | Machine-readable summary with artifact hashes and findings. |

## Fixture inventory (129)

| Category | Count | What it covers |
|---|---:|---|
| `accept_boundary` | 22 | Valid packings: d=1 M=1/M=2/M=3; exact distance 1 and wrap boundary `5/2`; `{1/3,4/3,17/6}` non-dyadic wrap boundary; d=2 asymmetric far-in-one-coordinate cases, `{0,1,2}^2`, `{0,7/6,7/3}^2`; d=3 27-point products; d=4 81-point product; d=6 far-only-last-coordinate; d=16 M=1 upper schema boundary. |
| `large_M_integer_lcm` | 2 | Accepted d=6 M=729 (`{0,1,5/2}^6`, numpy int64 LCM branch, pairs·d=1,592,136) and d=5 M=243 (`{0,1+1/10^20,2+2/10^20}^5`, pure-Python big-int LCM branch because P=3.5×10^20 > 2^62). Both report `details.method = exact_integer_lcm_pairwise` and include passing `fraction_crosscheck_sample`. |
| `format_tolerance` | 3 | Exact non-canonical strings accepted by the documented regex (`+0/7`, `00`, `02/2`, `1/01`), JSON int/string mix, optional string `notes` + extra unknown top-level field ignored. |
| `conflict_strictly_below_one` | 15 | Pairs strictly below 1 in all coords: near-boundary `999999/1000000`, wrap side `2501/1000`, d=1 M=4 pigeonhole conflict `(0,3)`, d=2/d=3 conflicts, dense grid + interior point, boundary broken by micro-shift, and exact conflicts beyond float64 precision (1−10⁻³⁰ in d=1, d=2 and wrap side). |
| `format_float` | 4 | JSON floats `0.5`, `1.0`, `0.0` and raw scientific literal `1e0` rejected as float coordinates (integral-valued floats included). |
| `format_string` | 22 | Decimal strings (`0.5`, `1.0`, `.5`), `1e0`, zero denominators (`1/0`, `0/0`), negative/plus-signed denominators (`1/-2`, `1/+2`), negative numerator, whitespace (` 1/2`, `1/2 `, `1 / 2`), trailing newline (fraction and integer), `1//2`, empty, `1/`, `/2`, parentheses, underscore digits, Arabic-Indic/fullwidth Unicode digits. |
| `nan_inf` | 5 | String coordinates `NaN`, `Infinity`, `-Infinity`, `inf`, `nan` rejected as bad rational strings. |
| `strict_json` | 8 | Bare JSON `NaN`, `Infinity`, `-Infinity`, `1e400` overflow, duplicate object key, trailing comma, UTF-8 BOM, invalid UTF-8 → result kind `parse_error`, `failed_checks: ["json.strict_parse"]`. |
| `range` | 5 | Half-open upper endpoint `7/2`; `7/2+10^-30` (float rounds to 3.5); `-10^-30` (float rounds to 0.0); negative JSON int; JSON int 4. |
| `huge_denominator` | 3 | Accepted `1+1/10^30` and `5/2−1/10^30`; rejected huge JSON integer `10^40` out of range. |
| `dimension_schema` | 16 | `d=0`, `d=-1`, `d=17`, missing `d`, `d=2.0`, `d="2"`, `d=true`; point too short/long, point not list, coordinate `null`/`true`/list/object; `points` wrong type; missing `points`. |
| `dispatch_schema` | 4 | Missing `kind`, wrong `kind` with hyphen, top-level JSON list, empty JSON object → single early `schema.kind` failure (`kind: "unknown"` for missing/non-object). |
| `envelope` | 16 | Missing/blank/non-string `witness_id`; missing/empty/partial `source`; non-string `notes`; `claimed_M` mismatch high/low, zero, negative, float, bool, missing, and claimed 1 with `points: []`. |
| `duplicates` | 4 | Exact duplicate; equivalent fractions (`1/2` vs `2/4`, `0` vs `0/3`); int 1 vs string `2/2`; huge-denominator equivalent of `1/2`. Each fails `duplicates_unique` **and** `conflict_certificate`. |

The full per-fixture expected/actual table is `captured/summary.md` (and `EXPECTED.json` / `captured/run_log.json`).

## Key exact expectations worth highlighting

- Boundary exact-1 fixtures: `acc_d1_M2_exact_dist_1`, `acc_d1_M2_exact_wrap_boundary_5_2`,
  `acc_d1_M3_tight_wrap_0_1_5_2`, `acc_d2_M2_asymmetric_far_only_one_coord`,
  `acc_d3_M27_product_boundary_values`, `acc_d3_M27_product_thirds`,
  `acc_d6_M729_int64_lcm_boundary`.
- Beyond-float64 rejection fixtures: `rej_d1_conflict_beyond_float_precision`,
  `rej_d1_conflict_wrap_beyond_float_precision`, `rej_d2_huge_denominator_conflict_both_coords`,
  `rej_just_above_7_over_2_huge_denominator`, `rej_negative_tiny_beyond_float_precision`.
  Exact `Fraction` decisions are not fooled by float64 rounding onto/inside a boundary.
- Raw `NaN`/`Infinity` syntax is rejected by the strict JSON reader before `verify_torus` runs:
  result kind is `parse_error`, the only failed check is `json.strict_parse`, and the report has
  `id: null`. By contrast, quoted strings `"NaN"`/`"Infinity"` reach `verify_torus` and fail
  `schema.coords_exact_rational_in_range`.
- Duplicate points fail two checks (`duplicates_unique`, `conflict_certificate`) because the
  conflict scan still runs after the duplicate check; the reported conflict pair is `[0, 1]`.
- For the two tampered large-M fixtures (`rej_d5_M243_bigint_lcm_huge_denom_conflict`,
  `rej_d6_M729_int64_lcm_conflict`), the deterministic `fraction_crosscheck_sample` stride
  samples the conflicting pair `[0,1]`, so exact failed checks are
  `["fraction_crosscheck_sample", "conflict_certificate"]`; `duplicates_unique` passes.
- `--schema` prints to stdout and returns before honoring `--json-out`; the runner therefore
  saves schema stdout itself. `--selftest` does honor `--json-out`.
- Invalid `d`/`claimed_M`/missing `points` short-circuit coordinate and duplicate/conflict checks,
  so only the specific schema failure appears in `failed_checks` (documented in `EXPECTED.json`).

No mismatch between expected and observed behavior occurred; no verifier change is proposed.

## Reproduce

Run from this agent directory (`.../runs/round1/pod6_audit/agents/qd-p6-w03`):

```sh
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3

$PY -B -W error scripts/build_fixtures.py
$PY -B -W error scripts/independent_check.py
$PY -B -W error scripts/run_suite.py
$PY -B -W error scripts/run_suite.py --determinism
$PY -B -W error scripts/check_build_determinism.py
$PY -B -W error scripts/make_submission.py
```

`independent_check.py` runs exact Fraction loops on the two large fixtures in pure Python and
takes roughly two minutes; the verifier suite (129 single-fixture subprocesses + batch controls)
takes roughly 1m40s on the pinned interpreter. No `__pycache__`, `.pyc`, scratch temp files or
binaries remain.

## Isolation and hygiene

- Only files under this agent directory were written (plus no other campaign paths).
- No Pod-1..5 Round-1 outputs were read. Only campaign-root briefs, `checks/` verifier/schema
  and this agent's own workspace were used.
- No git commands, no installs, no network; verifier run with
  `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `PYTHONHASHSEED=0`,
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- TMPDIR was pointed at `scratch/tmp` inside this agent directory and removed after runs.

# qd-p6-w02 — deterministic adversarial fixture suite for `discrete_z7`

**Agent:** `qd-p6-w02` (Pod 6, independent adversarial auditor)
**Round:** 1 isolation
**Status:** complete — **PASS**, 115/115 single-witness fixtures matched expectations,
2/2 multi-witness invocation tests matched, zero assertion failures.

Scope is deliberately narrow: the verified `kind: "discrete_z7"` witness path of the
pinned `checks/verify_lower_and_quantum.py` (schema + strict JSON parser + double-method
exact zero-conflict check + CLI accept/reject exit code).  This suite makes no new
mathematical claim about $\Theta(C_7)$; every witness is a synthetic small test fixture.

## Pinned verifier

- Path: `checks/verify_lower_and_quantum.py` (campaign root, untouched)
- Tool/version: `verify_lower_and_quantum.py` **1.1.0**
- SHA-256: `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
  (the runner hard-fails if this changes).
- Captured `--schema` SHA-256: `4dc675f8088545e0a496da1b88cc68eec8342f3e677c5feda8fdb1a94fdb99bb`
  (`outputs/schema.json`).
- Captured `--selftest`: **64/64** cases matched, exit 0, stderr empty
  (`outputs/verifier_selftest.json`).

Every fixture invocation is a fresh subprocess, from the campaign root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness \
  runs/round1/pod6_audit/agents/qd-p6-w02/fixtures/<name>.json
```

The runner asserts stderr is byte-empty for every invocation.  It sets `TMPDIR` inside
its own `outputs/tmp` (removed after `--selftest`), so even the verifier self-test's
temporary directory leaves no files outside this agent directory.

## Deliverables

| Path | Contents |
|---|---|
| `generate_fixtures.py` | Deterministic fixture author + byte-exact regenerator (`--check` validates on-disk bytes without writing) |
| `run_fixtures.py` | Executes the pinned verifier on every fixture twice, captures exact stdout/stderr/exit code, asserts expectations, emits `results.json` and `SUMMARY.md` |
| `fixtures/` | 115 one-witness fixtures (`<name>.json`), 16 expected-accept + 99 expected-reject |
| `fixtures_batch/` | 4 witnesses used only in the two multi-witness invocation tests |
| `fixtures_manifest.json` | Per-fixture SHA-256, description, category, and full expected outcome (exit code, ordered check names, exact failed checks/details) |
| `outputs/<name>.stdout.json` | **Byte-exact stdout** of the pinned verifier for that fixture |
| `outputs/<name>.stderr.txt` | **Byte-exact stderr** (empty for all 115 + both invocation tests) |
| `outputs/invocation_*.stdout.json`, `*.stderr.txt` | Byte-exact captures for the duplicate-witness-id and mixed accept/reject batch tests |
| `outputs/results.json` | 338 KB machine-readable record: expectations vs actual, exact failed checks/details, report SHA-256s, determinism, invocation captures, summary |
| `outputs/SUMMARY.md` | 115-row human-readable table of every fixture: expected, exit code, exact failed checks and reasons |
| `outputs/schema.json`, `outputs/verifier_selftest.json` | Captured pinned verifier interface and self-test report |
| `outputs/runner_stdout.txt`, `outputs/runner_stderr.txt` | Last runner console log (PASS line; 0 bytes stderr) |
| `submission.json` | Machine-readable submission record |
| `SHA256SUMS.txt` | SHA-256 for all deliverables (excluding itself) |

## Reproduce

From anywhere (the scripts resolve the campaign root from their own location):

```bash
AGENT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod6_audit/agents/qd-p6-w02"
cd "$AGENT"
# 1. verify fixtures and manifest are exactly what the generator emits (no writes)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error generate_fixtures.py --check
# 2. run the whole suite (115 fixtures x 2 identical runs + 2 batch tests + selftest)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_fixtures.py
```

Expected last line:

```
PASS: 115/115 fixtures matched (16 expected accept, 99 expected reject); 2/2 invocation tests; double-run identical 115/115; verifier sha256 da0a578ab9c4e7b9…; selftest 64/64
```

A full suite run takes on the order of 2–3 minutes because it spawns the real verifier
~236 times; nothing is time-limited, sampled, or cached.  Regenerate fixtures with
`generate_fixtures.py` (without `--check`) after editing the generator.

## Coverage (115 single-witness fixtures)

| Category | Count | Expected | What is exercised |
|---|---:|---|---|
| `positive` | 16 | **accept**, exit 0 | d=1 M=1 minimal origin, exact cyclic gap 2, wrapping d=1 M=3; d=2 single nonzero point, exact-distance-2 boundary, non-confusable `(1,3)` delta, non-product M=6 two-row code, M=9 product; d=3 diagonal wrap and M=27 product; d=4 M=81 product; d=5 M=243 product; d=11 M=3 (exercises the `d>10` bigint index-bitset Method A); d=16 M=2 upper d boundary; optional `notes` string; unknown extra top-level fields ignored |
| `duplicate_point` | 3 | reject, exit 1 | exact duplicate adjacent, duplicate at non-adjacent indices (0,2), three identical points |
| `claimed_M` | 9 | reject, exit 1 | too high, too low, zero, float `1.0`, bool `true`, string `"1"`, negative, `null`, huge integer `10^20` |
| `out_of_range` | 4 | reject, exit 1 | coordinate 7, coordinate −1, huge `10^20`, out-of-range at a late point index |
| `non_integer_coord` | 11 | reject, exit 1 | float `0.0`, `0.5`, exponent `2e0`, numeric string `"0"` (early and late), bool `true`/`false`, `null`, nested list, nested object |
| `conflict` | 7 | reject, exit 1 | adjacent delta 1; cyclic wrap 0 vs 6; diagonal (1,1); cyclic wrap (6,1); wrap both coordinates (6,6); late pair (1,2); M=4 d=3 conflicting pair (2,3) |
| `missing_field` | 15 | reject, exit 1 | absent `witness_id`, `kind`, `d`, `claimed_M`, `points`, `source`; absent `source.{pod,agent,method}`; empty method; whitespace-only pod; non-object source; `notes` wrong type (list/int); empty JSON object |
| `malformed_json` | 17 | reject, exit 1 | empty file, truncated, trailing comma (object and array), single quotes, trailing second JSON object, `//` comment, unquoted key, UTF-8 BOM, invalid UTF-8 byte, `NaN`, `Infinity`, `-Infinity`, `1e999`, `-1e999`, `NaN` in claimed_M, `Infinity` nested in source |
| `duplicate_key` | 6 | reject, exit 1 | duplicate top-level `d`, duplicate top-level `points`, duplicate nested `source.pod`, duplicate with identical values, `witness_id` vs `witness\u005fid` escape-equivalent duplicate, duplicate key inside an unknown nested object |
| `wrong_kind` | 10 | reject, exit 1 | typo, uppercase, trailing space, integer `7`, `null`; valid JSON top-level array/string/null/number; bad `manifest_kind` override (takes precedence over `kind`) |
| `empty_or_degenerate` | 17 | reject, exit 1 | empty `points` with claimed_M 0 / 1 / 5 at d=3; `points` as object or null; point as string/object; too-short / too-long / empty point; d = 0, 17, −1, 2.0 (float), `true`, `"2"`, `null` |

Across negatives, the exact failed-check frequency is:
`json.strict_parse` 23, `schema.points_integer_range` 31, `schema.kind` 12,
`schema.claimed_M` 8, `schema.d` 8, `schema.claimed_M_matches` 7, `schema.source` 7,
`conflict_bigint_bitmask` 10, `conflict_direct_cyclic` 10, `duplicates_unique` 3,
`schema.notes_type` 2, `schema.witness_id` 1.  Exact per-case reasons are in
`outputs/SUMMARY.md` and `outputs/results.json`.

## Assertions enforced per fixture

For every one of the 115 fixtures the runner asserts, not merely checks visually:

1. exit code equals expected (0 accept / 1 reject), and stderr is byte-empty;
2. stdout parses as the deterministic verifier JSON report (`mode == ["verify"]`,
   `tool`, `version`, report `ok`, one result, exact `summary` counts);
3. result `kind`, `id`, `path`, `ok`, `accepted`, `status` match expectation;
4. the **exact ordered list of checks executed** matches expectation (so e.g. a
   structurally invalid witness must *not* silently reach the conflict stage, while
   `claimed_M` mismatch must still execute both conflict methods);
5. `failed_checks` equals the expected list, and each failed check's `detail` equals
   the exact expected reason (or contains asserted substrings for parser errors whose
   text includes line/column positions);
6. `details.sha256` echoes the fixture SHA-256; `details.methods` names the expected
   Method A (`bigint_grid_shifted_union` for d≤10, `bigint_index_coordinate_value_bitsets`
   for d>10) and Method B `direct_bucketed_cyclic_chebyshev`; `bigint_point_count`
   equals the point count; accepted witnesses carry a valid bound certificate with
   matching M and d;
7. whenever the conflict stage runs, `methods_agree` is true iff the two conflict checks
   agree, its detail equals `{"bigint_conflict": ..., "direct_conflict": ...}`, and for
   conflicting pairs the direct method reports the asserted sorted pair while the
   bigint-grid diagnostic pair is `null` (except duplicate points, where the bigint
   insertion check reports the duplicate pair).

Two batch tests additionally assert:

- **`duplicate_witness_id_pair`** — two individually valid witnesses sharing a
  `witness_id` are both rejected with `global.unique_id` appended after the 11 normal
  checks and detail `id 'p6w02-batch_dup_id_shared' appears in 2 objects`; summary
  `checked=2, passed=0, failed=2, accepted_as_certificate=0`; exit 1.
- **`mixed_positive_negative_pair`** — one valid + one `claimed_M` mismatch in a
  single invocation: positive accepted, negative rejected with
  `schema.claimed_M_matches` detail `claimed_M=9 len(points)=3`; summary
  `checked=2, passed=1, failed=1, accepted_as_certificate=1`; exit 1.

## Determinism evidence

- Fixtures and manifest are regenerated byte-for-byte: `generate_fixtures.py --check`
  passes for all 119 fixture files plus the manifest.
- `run_fixtures.py` executes every fixture and both batch invocations **twice** and
  requires identical exit code, stdout bytes, and stderr bytes: **115/115 fixtures and
  2/2 invocation tests byte-identical**.
- The complete suite was run twice end-to-end; a SHA-256 snapshot of all 360 fixture,
  batch, manifest, and captured-output files (excluding the runner console log and
  checksum list) was **identical** across the two complete runs.
- All captured stderr files are zero bytes; no `__pycache__`, `.pyc`, `.pyo`, `.so`, or
  temporary files remain anywhere under this agent directory.

## Findings / verifier behavior confirmed (no verifier defect found)

- **Double-method exact conflict check behaves consistently** on all positives and on
  duplicate, adjacent, diagonal, cyclic-wrap, late-pair, and multi-coordinate cases:
  both independent methods agree on every fixture; the direct bucketed method reports
  the expected sorted pair indices; the bigint grid is diagnostic-only for
  non-duplicate conflicts (`pair: null`) and reports the duplicate pair via its early
  duplicate insertion guard.  Duplicate points fail `duplicates_unique` and both
  conflict methods, so they cannot be accepted even if `claimed_M` is honest.
- **Strict JSON parser**: duplicate object keys are rejected even when values are
  identical or keys are escape-equivalent (`witness_id` vs `witness\u005fid`), and even
  inside unknown nested objects; bare `NaN`/`Infinity`/`-Infinity` and overflowing
  `1e999`/`-1e999` are rejected as non-finite; UTF-8 BOM and invalid UTF-8 are rejected;
  trailing data/comments/single quotes/trailing commas are invalid; valid JSON of a
  non-object top-level type is rejected by the generic dispatcher (`unrecognized kind
  None`), not by the JSON parser.
- **Type strictness**: booleans, floats (including integral `0.0`, `2e0`), numeric
  strings, null, lists, and objects are all rejected as coordinates; `d` and `claimed_M`
  must be JSON integers excluding booleans; `claimed_M` must be ≥1 and equal
  `len(points)`; `d` must lie in 1..16.  Extra unknown top-level fields are ignored
  (accept control); `notes` if present must be a string.
- **Empty/degenerate sets**: an empty `points` list does not crash the verifier — the
  conflict stage runs on zero points and finds no conflict — but it is still rejected
  because `claimed_M` must be ≥1 and must match `len(points)` (empty with `claimed_M=0`
  fails `schema.claimed_M`; empty with `claimed_M=1` fails `schema.claimed_M_matches`).
  `d=0`, out-of-range `d`, wrong point arity, and non-list points are all rejected
  before the conflict stage.
- **`kind` dispatch**: only the exact string `discrete_z7` reaches the discrete
  verifier; `manifest_kind` takes precedence over `kind` when both are present.
- **Authoring correction during development:** one initial fixture tentatively labeled
  `neg_conflict_one_coord_near_other_far` (`[[0,0],[1,3]]`, delta `(1,3)`) was
  rejected by neither method — correctly, because a conflict requires cyclic distance
  ≤1 in **every** coordinate.  The verifier was right; the fixture was reclassified as
  the positive boundary control `pos_d2_M2_one_coord_near_other_far`.  No verifier
  failure was observed in the final suite.

## Honest limitations

- Coverage is limited to the `discrete_z7` witness path plus strict-JSON/CLI behavior
  that reaches it.  `continuous_torus`, `npa_degree4`, `povm_code`, and `lean_module`
  paths were not exercised here (they need separate fixtures/matrices/Lean logs).
- Fixtures are small synthetic witnesses (M ≤ 243), not new lower-bound certificates;
  all accepted witnesses report `beats_certified_baseline: false`.
- Passing this suite is regression evidence for the pinned verifier on these 115
  adversarial cases and 2 batch cases; it is not a proof of correctness over all
  possible JSON inputs.
- No files outside
  `runs/round1/pod6_audit/agents/qd-p6-w02/` were written or modified; no Pod 1–5
  Round-1 outputs were read.  The verifier and `checks/` were not edited.

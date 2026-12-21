# w11 — Discrete witness format strictness and performance prototype

Pod 6 / `lq-pod6` / worker `lq-p6-w11`.
Scope: strict JSON typing/schema validation for `kind="discrete_z7"` witnesses
(`WITNESS_FORMAT.md` §1), exact conflict-check algorithms, and
memory/time-safety up to `d=12, M~200k`.  **Prototype only** — the authoritative
campaign verifier is `checks/verify_lower_and_quantum.py` (not modified here).

No subagents, no git commands, no package installs, CPU-only
(`CUDA_VISIBLE_DEVICES=""`), all Python run as
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.  Outputs are written
only under this directory.

## Files

| File | Purpose |
| :--- | :--- |
| `exact_methods.py` | Five exact conflict algorithms: `direct_python`, `direct_numpy` (chunked int16 O(M²d)), `universe_bitmask` (7^d-bit universe dilation), `point_bitsets` (**recommended** point-index window bitsets), `trie` (prefix-trie neighbour search). |
| `discrete_format.py` | Strict prototype validator: strict JSON loader (`loads_strict`), UTF-8/duplicate-key/NaN/Infinity rejection, type/range/arity/distinctness/source/notes checks, two-method conflict dispatch, raw/file/collection validation helpers. |
| `test_formats.py` | 142 deterministic format cases + collection-unique-id test + read-only d4 seed file smoke test. Writes `results/format_tests.json`/`.log`. |
| `test_exact_methods.py` | Cross-method agreement on 600 random sets + 441 dense conflict sets, product/wrap edge cases, seeds, planted conflicts, guards, determinism. Writes `results/exact_tests.json`/`.log`. |
| `bench_discrete.py` | Subprocess-isolated benchmark matrix (`--worker`, default curated matrix, `--heavy` for d12 M=200k valid/late-conflict). Writes `results/benchmark.json`/`.csv`/`.log`. |
| `audit_shared_verifier.py` | Read-only audit of the published shared verifier on 79 strict cases + end-to-end `--witness` CLI smoke. Writes `results/shared_verifier_audit.json`/`.log`. |
| `rules_for_integration.md` | Numbered integration rules list (mandatory fields, typing pitfalls, algorithm/performance guidance) and concrete shared-verifier findings. |
| `results/` | Captured logs/JSONs: `format_tests.*`, `exact_tests.*`, `benchmark.*`, `shared_verifier_audit.*`, `shared_selftest.log`, `probe_shared_seed_d8.log`, `probe_d12_M200000.json`. |
| `submission.json` | Evidence-contract submission for this worker. |

## Commands and PASS evidence

Run from this directory (exact interpreter, `-B -W error`):

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_formats.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_exact_methods.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_shared_verifier.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error bench_discrete.py
```

Results captured in this run:

- `test_formats.py`: **144 passed, 0 failed** (142 format cases + collection
  unique-witness-id test + read-only d4 seed file validation), exit 0.
- `test_exact_methods.py`: **9/9 suites passed**, exit 0 — 600 random small
  sets agreed across all five methods; 441 dense conflict sets all detected by
  every applicable method with a real conflicting pair; valid `{0,2,4}^d`
  d=1..5; wrap-around edge cases; seeds d4..d8 valid; planted late conflict
  detected; duplicate points invalid; `MethodUnavailable` guards; determinism.
- `audit_shared_verifier.py`: **79 cases, prototype mismatches 0, shared
  verifier mismatches 8** (all false accepts; see "Shared verifier findings").
- Shared `checks/verify_lower_and_quantum.py --selftest`: **60/60 passed**,
  exit 0 (`results/shared_selftest.log`).  The 8 misses are outside its
  current self-test fixtures.
- `bench_discrete.py`: exit 0; all methods that ran agreed valid/invalid on
  every cell; results below.

## Mandatory-field decision (per `WITNESS_FORMAT.md`)

`witness_id`, `kind`, `d`, `claimed_M`, `points`, `source` are required.
`witness_id` non-empty string and unique across the run; `kind` exactly
`"discrete_z7"` (case-sensitive); `d` integer 1..16; `claimed_M` integer >= 1
and `== len(points)`; `points` non-empty list of length-d lists of canonical
integers in `[0,6]` (no modulo reduction); `source` object with non-empty
string `pod`, `agent`, **and `method`** (example and template both include
`method`); `notes` optional but must be a string when present.  Unknown extra
fields are tolerated with a warning.  Full list in
`rules_for_integration.md`.

## Typing-pitfall coverage (all exercised in `test_formats.py`)

Python `bool` is an `int` subclass: `type(v) is int` rejects `true`/`false` in
`d`, `claimed_M`, and every coordinate (and `claimed_M=true` does not sneak
through as 1).  Floats `0.0`, `1.0`, `1e0`, `2.0`, `1e400`; strings `"0"`,
`"2"`; `null`; lists/dicts (including unhashable coordinate lists and dicts —
validated before hashing, no `TypeError`); `d=0/17/huge`; non-square/ragged
rows; empty points; duplicate points; coordinates `-1/7/8/13/-7/10**100`
(no mod reduction); `claimed_M=0/negative/mismatch/huge`; raw `NaN`,
`Infinity`, `-Infinity`, `1e400`, duplicate JSON keys, BOM, invalid UTF-8,
truncated/trailing JSON, >4300-digit int literal; missing fields;
`witness_id`/`kind`/`source`/`notes` typing; wrap-around and single-coordinate
conflicts.  See `results/format_tests.json` (142 rows) for every expected code.

## Algorithm recommendation

**Use cached coordinate-value window bitsets over point indices
(`exact_methods.conflicts_point_bitsets`).**  Memory `O(7 d M)` bits:
d=12, M=200k → 84 bitsets × 25 KB ≈ 2.1 MB bitsets; measured process peak RSS
≈ 65 MB including the point list.  Exact pure-integer bit operations; early
exit when candidate intersection is a single bit.  For all current seeds
(d4..d8) it takes well under a second to ~1.4 s even under severe host load.

- Do **not** use a full-universe 7^d-bit mask at d=12: one integer needs
  7^12 = 13.8 Gbit = **1.73 GB** (d=10 35 MB, d=11 247 MB).  Our prototype
  refuses d=12 (`1.61 GiB > 1 GiB cap`); measured d=8 seed 8.03 s vs 1.43 s
  for point bitsets in the same loaded matrix.
- Do **not** use O(M²d) pairwise direct check at d=12, M~200k for a valid/late
  conflict set.  Measured directly: d=8 seed M=12143 ours 12.9–28.0 s / shared
  13.5–16.3 s depending on load; d=12 valid subset n=4000 ours 4.41 s / shared
  3.50 s; quadratic extrapolation to 200k is roughly **1.5–3 hours** (up to
  ~2.4–3.1 h from n=4000×50² under loadavg≈240, or ~87–91 min from the
  earlier lower-load d8 scaling).  It is fine as independent method (ii) for
  M ≲ 25k–40k (all seeds qualify) and fast on abundant random conflicts, but
  use a trie/prefix exact check or a second scalable method as method (ii) at
  d≥9/M~200k, and never mark `accepted` with method (ii) skipped.
- **Shared verifier optimization:** precompute window bitsets once.  On the
  d=12 M=200k valid probe (single process, loadavg≈145): shared
  `conflict_bigint_bitmask` 275.69 s → cached prototype 177.22 s = **1.56×
  faster**, identical exact result, same ~65 MB peak RSS.

## Benchmark evidence

Captured matrix in `results/benchmark.json` / `.csv` / `.log`.  **Caveat:**
the shared 8-CPU host reached loadavg 230–260 during the curated matrix
(144-agent campaign); absolute wall times are noisy and not reproducible to
better than ~2×.  All rows agreed on validity; `refused` = explicit safety
guard; selected rows:

| Case | d | M | Method | Valid | Wall s | Peak RSS MB |
| :--- | ---: | ---: | :--- | :--- | ---: | ---: |
| seed d4 | 4 | 108 | point_bitsets | True | 0.0002 | 44 |
| seed d5 | 5 | 367 | point_bitsets | True | 0.0007 | 44 |
| seed d6 | 6 | 1118 | point_bitsets | True | 0.0875 | 44 |
| seed d7 | 7 | 3686 | point_bitsets | True | 0.1156 | 44 |
| seed d8 | 8 | 12143 | point_bitsets | True | 1.43 | 46 |
| seed d8 | 8 | 12143 | shared_bigint | True | 1.09 | 46 |
| seed d8 | 8 | 12143 | trie | True | 2.11 | 50 |
| seed d8 | 8 | 12143 | universe_bitmask | True | 8.03 | 50 |
| seed d8 | 8 | 12143 | our direct_numpy | True | 27.98 | 210 |
| seed d8 | 8 | 12143 | shared_direct | True | 16.33 | 48 |
| product {0,2,4}^9 | 9 | 19683 | point_bitsets | True | 2.30 | 47 |
| product {0,2,4}^9 | 9 | 19683 | trie | True | 0.85 | 50 |
| product {0,2,4}^10 | 10 | 59049 | point_bitsets | True | 15.97 | 53 |
| product subset d12 | 12 | 1000 | our direct_numpy | True | 0.30 | 93 |
| product subset d12 | 12 | 2000 | our direct_numpy | True | 1.53 | 230 |
| product subset d12 | 12 | 4000 | our direct_numpy | True | 4.41 | 240 |
| product subset d12 | 12 | 4000 | shared_direct | True | 3.50 | 46 |
| late conflict d12 | 12 | 4000 | point_bitsets | False | 0.35 | 45 |
| late conflict d12 | 12 | 4000 | direct_numpy | False | 4.36 | 233 |
| late conflict d12 | 12 | 4000 | shared_direct | False | 2.92 | 48 |
| late conflict d12 | 12 | 4000 | universe_bitmask | refused | — | — |
| random invalid d12 | 12 | 200000 | point_bitsets | False | 6.25 | 71 |
| random invalid d12 | 12 | 200000 | shared_bigint | False | 2.39 | 51 |
| random invalid d12 | 12 | 200000 | shared_direct | False | 0.93 | 136 |

Full d=12 M=200k **valid** probe (`results/probe_d12_M200000.json`, run at
loadavg≈145, deterministic sampling of `{0,2,4}^12`):
cached point bitsets **177.22 s**, shared big-int **275.69 s**, both valid and
conflict-free, peak RSS **64.93 MB**; shared O(M²) direct not run (not
time-safe at this scale).  Note the d8 seed ranking flipped between the
loadavg≈145 probe (ours 0.57 s vs shared 1.63 s) and the loadavg≈250 matrix
(ours 1.43 s vs shared 1.09 s): host scheduling noise dominates small-set
absolute times; the same-process M=200k probe and asymptotic scaling are the
reliable signals.

## Shared verifier findings (read-only audit)

`results/shared_verifier_audit.json`: 79 cases; prototype 0 mismatches; shared
verifier **8 false accepts** (all otherwise correctly rejected/accepted):

1. **`source.method` is not required or type-checked** in `verify_discrete`
   (only `source.pod` and `source.agent` are checked).  Accepted as
   `status="verified"` for missing `method`, `method=""`, `method="  "`,
   `method=null`, `method=3`; confirmed end-to-end via `--witness` CLI (exit 0,
   both valid seed and missing-method witness `accepted: true`).
2. **`notes` has no type check**: `notes=null`, `notes=3`, `notes=["x"]`
   accepted; strict policy requires string when present.

Action for integration: add `is_nonempty_str(source.get("method"))` to
`source_ok`, and reject non-string `notes` (or explicitly document notes as
free-form).  Optional perf fix: precompute `window[i][v]` bitsets; rename
misleading `details["bigint_bits"] = M` (point count, not bits).

## Blockers

None for this deliverable.  Host loadavg ≫ CPU count makes absolute wall-time
benchmarks noisy; relative/asymptotic evidence is reported.  The independent
second exact method at d=12/M=200k was not run to completion on the 200k valid
set (trie measured only to d=12 M=4000 and d=9 M=19683; shared direct is
quadratic) — this is a documented limitation/recommendation, not a defect in
the prototype's primary exact check.

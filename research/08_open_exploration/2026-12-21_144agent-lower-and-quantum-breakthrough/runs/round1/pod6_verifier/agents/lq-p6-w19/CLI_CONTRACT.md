# Verifier CLI contract (w19 proposal + prototype)

**Status.** Proposed contract and mock prototype for Pod-6 worker `lq-p6-w19`.
The authoritative shared verifier is now published at
`checks/verify_lower_and_quantum.py` (v1.0.0). Its CLI is
`--selftest`, `--witness`, `--manifest`, `--scan-dir`, `--json-out`,
`--rerun-lean`, `--schema`. It supersedes the mock surface below; the review in
§8 records measured compatibility findings against this proposal.

Files in this directory:
- `mock_verifier_cli.py` — dependency-free mock CLI (contract prototype only).
- `test_mock_verifier_cli.py` — 13 black-box subprocess tests.
- `schema/result.schema.json` — JSON Schema (draft 2020-12) for the result document.
- `MANIFEST_SCHEMAS.md` — proposed Pod-4/Pod-5 envelope fields and mapping to
  the published verifier's `manifest_kind` names.
- `evidence/` — captured stdout/stderr, exit codes, and determinism evidence.

## 1. Proposed argparse surface (mock)

```
mock_verifier_cli.py --selftest
mock_verifier_cli.py --discrete PATH
mock_verifier_cli.py --torus PATH
mock_verifier_cli.py --pod4-manifest PATH [--half {auto,upper,lower}]
mock_verifier_cli.py --pod5-manifest PATH
mock_verifier_cli.py --walk [--pod-dir POD ...] [--sync]
  [--root DIR] [--json-out PATH] [--max-report N]
```

- `--selftest`: deterministic self-tests; temp-dir fixtures only; never reads
  Pod-1..5 outputs or writes the repo. Combinable with `--json-out`,
  `--max-report`.
- Single-file modes: `--discrete` (kind `discrete_z7`), `--torus` (kind
  `continuous_torus`), `--pod4-manifest` (upper/lower selected by declared
  `half`, path segment `upper`/`lower`, or explicit `--half`; all available
  signals must agree), `--pod5-manifest` (kind `pod5_lean`).
- `--walk`: recursively discovers artifacts in the five canonical Round-1 pod
  dirs only. **Requires `--sync`** (operator attestation that the root
  signalled the hard sync); without `--sync` it exits 2 with
  `errors[0].code == "sync_required"` and reads nothing.
- `--pod-dir`: repeatable; accepts `pod1`..`pod5`, the canonical directory
  name, or a path inside one of those five dirs. `pod6_verifier`, `round2`,
  and every other path are rejected with exit 2 `pod_dir_not_allowed`.
- `--root DIR`: campaign root; default is the parent of the `checks/`
  directory containing the verifier.
- `--json-out PATH`: writes the identical canonical JSON bytes as stdout,
  atomically (temp file + replace), creating parent dirs. The mock emits one
  ASCII single-line JSON document (sorted keys, compact separators) plus `\n`.
- `--max-report N`: cap on `items`, `selftest.cases`, and `errors` entries
  (default 200; 0 = unlimited). `summary.total/passed/failed` and
  `counts_by_kind` remain exact; `summary.truncated` records truncation.
- `--help` is the only non-JSON stdout (argparse help, exit 0).

## 2. Exit codes (stable)

| code | status | meaning |
|---:|---|---|
| 0 | `pass` | every evaluated item passed; selftest all passed |
| 1 | `fail` | at least one candidate item failed verification |
| 2 | `usage_error` | bad/conflicting flags, missing required `--sync`, disallowed `--pod-dir`, negative `--max-report` |
| 3 | `input_error` | explicit input file missing/unreadable, missing explicit pod dir, `--json-out` write failure |
| 4 | `nothing_found` | `--walk` discovered zero candidate artifacts |
| 5 | `internal_error` | unexpected exception (captured as JSON, no traceback on stdout) |

`exit_code` and `ok` in the JSON document always equal the process exit
status. Usage/input/internal errors still emit one valid result document on
stdout.

## 3. Deterministic JSON output

- `schema = "lq-breakthrough.verifier.result.v1"`; see
  `schema/result.schema.json` for required keys and item/check shapes.
- Canonical serializer: `json.dumps(doc, sort_keys=True, separators=(",", ":"),
  ensure_ascii=True, allow_nan=False) + "\n"`. No timestamps, durations, PIDs,
  random values, environment data, absolute root paths, or unordered sets in
  the document.
- Item `path` is POSIX relative to `--root` when inside it; otherwise the
  normalized input path. `items` sorted by `(path, kind)`. Discovery order is
  sorted; `discovery.pod_dirs` sorted.
- Check `detail` strings are fixed strings or deterministic inputs; float
  values are avoided in the result document.
- `--json-out` bytes must equal stdout bytes. Tests verify this for selftest,
  walk, and single-file modes, and verify byte-identical repeats across
  `PYTHONHASHSEED` values (`0` vs `424242`, `0` vs `987654`).
- Mock stdout is one JSON line; the published shared verifier emits
  `indent=2` pretty-printed JSON (still deterministic, sorted keys).

## 4. Discovery rules (mock `--walk`; only with `--sync`)

Canonical roots under `<root>/runs/round1/`:
- `pod1_lower_records`
- `pod2_torus_highd`
- `pod3_blowup`
- `pod4_quantum_alpha`
- `pod5_lean`

Never scanned: `pod6_verifier`, `round2`, or any path outside the five roots.
Walk skips symlinks (not followed), hidden dirs, and directory names
`__pycache__`, `.git`, `.mypy_cache`, `.pytest_cache`, `.ipynb_checkpoints`,
`scratch`, `tmp`. Every regular `*.json` file is parsed; classification is by
content: `kind/ manifest_kind` or schema:
- `discrete_z7` → discrete checks
- `continuous_torus` → torus checks
- `pod4_quantum_manifest` / `lq-breakthrough.pod4.manifest.v1` → Pod-4
- `pod5_lean` / `lq-breakthrough.pod5.manifest.v1` → Pod-5

Other JSON (notes/results) is ignored and counted in `discovery.ignored_json`.
An unparseable/non-object JSON file named `manifest.json`, `lean_manifest.json`,
or `witness*` is a FAIL item `unparseable_json` (walk continues); other
unparseable JSON is ignored. Duplicate resolved paths are de-duplicated.

Discovery report includes `pod_dirs`, `files_scanned`, `json_files`,
`ignored_json`, `skipped_symlinks`, `skipped_dirs`, `skipped_other`,
`unreadable_dirs`. Zero discovered candidate artifacts → exit 4
`nothing_found`.

## 5. Exact baseline comparison

`certified_baseline = {decimal: "3.2588407547461085",
fraction: "6517681509492217/2000000000000000", claim_rule: "M > baseline^d,
exact Fraction comparison"}`. Each discrete/torus item reports
`beats_certified_baseline = Fraction(M) > Fraction("3.2588407547461085") ** d`
exactly (not float). It is informational: a valid witness below the baseline
still passes; it just does not move the record. Selftest checks exact
boundaries `d5: 367<368`, `d6: 1197<1198`, `d7: 3903<3904`.

## 6. Mock verification scope (honesty)

- Discrete single-file mode implements real exact checks on fixtures: schema,
  `d` 1..16, `claimed_M == len(points)`, integer range, distinctness, plus two
  independent zero-conflict methods: exact big-integer bitmask over base-7
  indices with closed cyclic Lee balls, and a direct cyclic-coordinate
  pairwise scan. Intended for small fixtures, not production scale.
- Torus single-file mode implements exact `fractions.Fraction` parsing
  (strings `"p"`/`"p/q"` or JSON ints only; floats/bools/bad strings rejected),
  range `0 <= x < 7/2`, distinctness, and pairwise cyclic L∞ >= 1.
- Pod-4/Pod-5 modes check only the manifest **envelope** (see
  `MANIFEST_SCHEMAS.md`): structural fields, CLARABEL-only receipt, declared
  residuals, file sha256 presence/match, static forbidden-token scan, and
  parsed axiom subset. They do **not** solve the SDP, load POVM arrays, or
  invoke Lean. Those are the shared verifier's job.

## 7. Selftest coverage (mock, 15 cases)

`baseline_boundary_exact`, `arg_validation`, `discrete_valid_d3_M27`,
`discrete_invalid_cases`, `torus_valid_rational_and_grid`,
`torus_invalid_cases`, `pod4_upper_modes`, `pod4_lower_modes`,
`pod5_lean_modes`, `walk_requires_sync`, `walk_scope_and_filter`,
`walk_empty_and_invalid_json`, `max_report_truncation`,
`json_out_and_determinism`, `missing_inputs`.

Intentional failures covered: duplicate discrete points, confusable pair
(cyclic Lee distance 1 in every coordinate), out-of-range coordinate, wrong
`claimed_M`, bool coordinate, bad `d`; float coordinate, `1/7` near-conflict,
`7/2` and negative range, duplicate torus point, bad rational string, `1/0`;
Pod-4 SCS-only solver, missing dual receipt, half mismatch, `m=10` POVM,
sha256 mismatch; Pod-5 `sorry` in source, `sorryAx` in axioms log, source hash
mismatch; walk without sync, disallowed `pod6_verifier`; empty walk; missing
input; negative max-report.

## 8. Review of the published shared verifier CLI (measured)

Commands run from the campaign root with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
checks/verify_lower_and_quantum.py ...`; raw captures in `evidence/`.

Confirmed working:
- `--selftest`: exit 0, stderr empty, 60/60 tests pass, `ok: true`; two fresh
  runs produced byte-identical 16,542-byte stdout
  (`shared_selftest_stdout.json` vs `shared_selftest_run2.stdout`).
- `--json-out`: `--selftest --json-out TMP/out.json` exit 0; file bytes equal
  stdout bytes (`json_out_identical=yes`).
- `--schema`: exit 0, valid JSON interface document (4,846 bytes).
- Valid/invalid discrete `--witness`: exit 0 / exit 1 with deterministic JSON,
  sorted keys, stderr empty.
- Unknown flag and no-mode cases: exit 2.

Compatibility defects / risks against the w19 contract (priority order):

1. **No sync gate or Pod-1..5 allow-list on `--scan-dir` (major).**
   `--scan-dir` scans any directory at any time. Measured:
   `--scan-dir /tmp/.../pod6_verifier` scanned and verified a witness there
   (`shared_scan_pre_sync_pod6.stdout`, exit 1 for the bad fixture). This
   contradicts the requirement "discovery of witnesses/manifests in Pod-1..5
   Round-1 dirs only at sync". Suggested fix: add `--sync` (or env/marker)
   required for `--scan-dir`, and reject roots outside the five canonical
   Round-1 pod dirs (including `pod6_verifier`, `round2`); or at minimum make
   `--scan-dir` default to those five only after sync.
2. **Empty or missing `--scan-dir` reports success (major false-pass risk).**
   `--scan-dir EMPTY` → exit 0, `ok: true`, `summary.checked=0`
   (`shared_scan_empty.stdout`). `--scan-dir NONEXISTENT` → exit 0, `ok: true`,
   `summary.checked=0`, with only `discovery.parse_errors[0]` noting the
   missing dir (`shared_scan_missing_dir.stdout`). An audit can silently pass
   with zero artifacts. Suggested fix: exit non-zero (`nothing_found`) and
   `ok:false` when zero candidates are found; treat missing scan dirs as
   input errors.
3. **Exit-code taxonomy is narrower.** Published: 0 pass / 1 any check fail /
   2 CLI usage; a missing explicit `--witness` file becomes an `io_error`
   result with exit 1 (`shared_witness_missing.stdout`), and usage errors
   print to stderr with empty stdout (`shared_no_mode.stderr`,
   `shared_bad_flag.stderr`). The mock proposes 0/1/2/3/4/5 and a JSON error
   document on stdout. Not a correctness failure, but scripts cannot
   distinguish "witness invalid" from "path missing"; document/align if the
   stricter contract is wanted.
4. **Manifest envelope names differ from `WITNESS_FORMAT.md` / this mock.**
   Published `classify_object` accepts `manifest_kind` (or `kind`) values
   `npa_degree4`, `povm_code`, `lean_module`, with fields documented only by
   `--schema` (e.g. NPA `claim_type: upper|lower|diagnostic`, `level: 4`,
   `solver.name: CLARABEL`, `dual_receipt`; POVM `claim_type:
   povm_m11_code|povm_control`, `m: 11`, `sites`, `data.path/sha256/...`;
   Lean `files`, `lean.version 4.32.2`, `axioms`). WITNESS_FORMAT.md still
   speaks of `manifest.json` without fixing these names, and the mock used
   `kind: pod4_quantum_manifest`/`pod5_lean` + `half`. Producers must follow
   the published `--schema`; recommend copying that schema into the campaign
   `checks/README.md` / pod briefs.
5. **Unparseable JSON under `--scan-dir` is skipped, not failed.** Parse errors
   only land in `discovery.parse_errors`; the walk continues and `ok` may stay
   true. A broken `manifest.json` can disappear from `results`. Suggested
   fix: surface candidate-named parse failures as failed items.
6. Minor: `--json-out` is written non-atomically (`write_text`); stdout is
   pretty-printed multi-line (deterministic, sorted keys) rather than the
   mock's single canonical line. Neither affects determinism.

No blocker prevents using the published verifier for explicit `--witness` /
`--manifest` checks now. Item 1 must be addressed before using `--scan-dir`
as the sync-gated campaign discovery gate.

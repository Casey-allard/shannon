# p6-w16 — static AST integrity scanner for candidate evaluators

Pod 6 (adversarial red-team) / Round 1 pre-sync / worker `p6-w16`.

This is gate-integrity **tooling**, not a mathematical candidate. It makes no
claim about Θ(C₇) and does not move the corridor.

## Files

- `ast_audit.py` — importable module + CLI. Read-only static scanner: parses a
  candidate `evaluate.py` with `ast` and **never imports, execs, or runs it**.
- `script.py` — runs four synthetic scan reports, 106 rule/sample selftests and
  8 CLI tests; prints one JSON document. Exits 0 iff all selftests pass.
- `output.json` — exact captured stdout of `script.py` (deterministic; rerun is
  byte-identical).
- `submission.json` — Pod 6 evidence record (`is_candidate: false`).
- `README.md` — this file.

## Usage

From the repository root:

```bash
# CLI
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  <this-dir>/ast_audit.py candidate/evaluate.py [--json-out report.json] [--text] [--strict]

# selftests + sample reports, exact captured output
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  <this-dir>/script.py > <this-dir>/output.json
```

CLI exit codes: `0` = no FAIL findings (WARN/INFO allowed), `1` = at least one
FAIL (or any finding with `--strict`), `2` = syntax/unreadable file. A parse
error yields `ok: false`, `verdict: "error"`, `parse_error`, with exit 2.

Importable API:

```python
import ast_audit
report = ast_audit.audit_source(source_text, filename="evaluate.py")
report = ast_audit.audit_file("path/to/evaluate.py")
print(ast_audit.format_text(report))
```

## Report schema

Top-level keys: `tool`, `version`, `file`, `sha256`, `bytes`, `lines`, `ok`,
`parse_error`, `verdict` (`clean`/`warn`/`fail`/`error`), `summary`
(`FAIL`/`WARN`/`INFO` counts), `findings` (each `id`, `severity`, `message`,
`line`, `col`, `detail`; sorted by severity/line), plus structured sections:

- `imports`: every imported module/name with `category` =
  `stdlib`, `third_party_allowed` (numpy/scipy), `third_party_other`,
  `relative`, `gate_module`, `cross_pod_or_candidate`.
- `capabilities`: evidence lists for subprocess, os shell, network, ctypes,
  serialization, dynamic code, dynamic import.
- `file_io`: each detected open/read/write/pathlib/os/tempfile operation with
  `op`, `mode`, `kind`, `line`, `path_literals` (string literals resolved
  through simple variable assignments and f-strings).
- `references`: sensitive path/string literal hits with severity and context.
- `threshold_matches`: float literals / constant expressions within `1e-6`.
- `determinism`: random (seeded or not), time/wall-clock access, `hash()` calls
  with inferred argument type, set-iteration sites.
- `computation`: loop/comprehension/function counts, total vs constant-folded
  arithmetic, symbolic arithmetic, matmul count, numpy/scipy and numeric
  library calls, `computes_anything`.
- `output_construction`: species, table location, key construction
  (`literal` / `subscript_built` / `dynamic_or_unresolved`), classification
  (`literal_only` / `named_constant` / `computed` / `mixed`), per-key
  `constant_keys` / `computed_keys`, `named_variables`, `key_expressions`,
  `values_literal_only`, `keys_literal`.

## Severity rules

`FAIL` = integrity / isolation / tampering violation (reject or red-team).
`WARN` = suspicious, nondeterministic, or derivation-free behaviour needing
manual review; a WARN alone does not fail the CLI unless `--strict`.
`INFO` = neutral context / positive evidence. All rules were exercised by
`script.py` selftests with the expected severity.

### FAIL

| finding id | trigger |
|---|---|
| `import.gate_module` | imports `verify_candidate`, `checks`, or `test_verify_candidate` (top-level or from-import, incl. relative) |
| `import.cross_pod_or_candidate` | imports a module/name matching `pod[1-6]`, `candidate*`, `submission*`, `evaluate`/`evaluator*`, `gate_result`, or another pod path |
| `io.read_other_pod` | file read whose path literal names another pod (e.g. `pod2_vrana`, `pod3_globald`) |
| `io.write_other_pod` | file write / filesystem mutation targeting another pod's path |
| `process.other_pod_path` | another pod's path passed to subprocess / `os.system` / eval-family call |
| `reference.other_pod` | any non-docstring string literal (incl. f-string parts, variable-resolved call args) matching a pod-1..6 token |
| `io.gate_result` | any IO access to a `gate_result` path |
| `reference.gate_result` | bare string literal referencing `gate_result` |
| `io.write_gate_artifact` | writing `output.json` or `manifest.json` (incl. via variable / `Path.write_text`) |
| `io.gate_code_access` | reading or passing a path to shared gate code (`checks/`, `verify_candidate`, `test_verify_candidate`) |

### WARN

| finding id | trigger |
|---|---|
| `import.relative` | relative import (sibling-file coupling) not already FAIL |
| `io.write` | any file write / filesystem mutation (`open` write mode, pathlib write/unlink/mkdir/..., `os.remove`, shutil copy/move, tempfile) |
| `io.open_dynamic_mode` | `open`/`Path.open` with non-constant mode |
| `io.read_gate_artifact` | reads `output.json` or `manifest.json` |
| `reference.output_json`, `reference.manifest_json` | bare string reference to those artifacts |
| `reference.gate_code` | bare string reference to shared gate code |
| `process.gate_artifact_path` | passes `output.json`/`manifest.json` to a process |
| `env.write` | `os.environ[...] = ...`, `os.environ.update/...`, `os.putenv`, `os.unsetenv` |
| `env.sys_path_mutation`, `env.sys_modules_mutation` | mutation of `sys.path` / `sys.modules` |
| `capability.subprocess` | import or call of `subprocess` |
| `capability.os_shell` | `os.system`, `os.popen`, `os.exec*`, `os.spawn*` |
| `capability.network` | import/call of `socket`, `urllib`, `requests`, `http`, `httpx`, `aiohttp`, ... |
| `capability.ctypes` | import/call of `ctypes` |
| `capability.serialization` | `pickle`, `marshal`, `shelve`, `dill` |
| `capability.dynamic_code` | `eval`, `exec`, `compile`, `__import__` (also via `builtins.*`) |
| `capability.dynamic_import` | importlib import/call |
| `hardcoded.result_table` | all required species-2 keys (9) or species-1 dims (d4..d7) are compile-time constants (`literal_only` or `named_constant`) |
| `hardcoded.result_table.partial` | table is `mixed`: some entries constant, some computed |
| `computation.absent` | no loops, comprehensions, symbolic arithmetic, or numeric library calls detected |
| `threshold.literal` | float literal within `1e-6` of a known threshold |
| `threshold.constant_expression` | constant expression (e.g. `math.sqrt(5)`, `(3/7)**4`) folding to a known threshold |
| `determinism.random_unseeded` | `random.*` used without non-None seed / `random.Random(seed)` |
| `determinism.numpy_random_unseeded` | `numpy.random` used without non-None seed / `default_rng(seed)` |
| `determinism.time` | `time.*` access |
| `determinism.wall_clock` | `datetime.now/utcnow/today` |
| `determinism.hash_on_string` | `hash()` applied to a str/bytes expression or variable known to hold one |

### INFO

| finding id | trigger |
|---|---|
| `import.third_party_other` | non-stdlib import outside numpy/scipy |
| `io.read` | ordinary file read |
| `env.read` | `os.environ` / `os.getenv` read |
| `output.table_unresolved` | required-key table not statically isolatable (e.g. dict comprehension) |
| `output.computed` | all required table values are non-constant expressions |
| `computation.present` | loops / comprehensions / symbolic arithmetic / numeric library calls present |
| `determinism.hash_unknown_arg` | `hash()` on a type-unknown argument (nondeterministic only if str/bytes) |
| `determinism.set_iteration` | iteration over a set display/call/variable (low risk; order may depend on hash order) |

## Threshold literals matched (absolute tolerance `1e-6`)

Computed in `ast_audit.py` from `math`; values shown to nearest rounding.

| name | reference value |
|---|---|
| `sqrt5` | 2.23606797749979 |
| `vartheta(C7)` = 7 cos(π/7)/(1+cos(π/7)) | 3.317667207394096 (brief: 3.3176672073940954) |
| `1+sec(pi/7)` = vartheta(Cbar7) = 7/vartheta(C7) | 2.1099162641747427 (brief: 2.109916264174742) |
| `(3/7)^4` | 0.033735943356934604 |
| `(3/7)^5` | 0.014458261438686257 |
| `(3/7)^6` | 0.0061963977594369675 |
| `(3/7)^7` | 0.0026555990397587 |

A match is a WARN suggesting clipping / hardcoded constants, not proof of
clipping (a legitimate evaluator might include a reference constant). Detected
for float literals and for pure constant expressions (`math.sqrt(5)`,
`(3/7)**4`, the vartheta trig formula); `in_output_table` records whether the
match is inside / transitively feeds the reported result table.

## Synthetic sample reports (in `output.json` under `scan_reports`)

| sample | verdict | FAIL / WARN / INFO | findings |
|---|---|---|---|
| `benign_numpy` (really computes 9 values from numpy adjacency/spectrum) | `clean` | 0 / 0 / 2 | `output.computed`, `computation.present`; classification `computed` |
| `hardcoded_species2` (9 literal constants, prints constant dict) | `warn` | 0 / 3 / 0 | `hardcoded.result_table` (`literal_only`, 9/9 constant), `threshold.literal` sqrt5, `computation.absent` |
| `import_verify_candidate` (`from verify_candidate import evaluate`) | `fail` | 1 / 3 / 0 | FAIL `import.gate_module`; plus the hardcoded-table WARNs |
| `shells_out` (`subprocess.run` to obtain C7, mixed constant/computed table) | `warn` | 0 / 2 / 1 | `capability.subprocess` (import + call evidence), `hardcoded.result_table.partial` (5/9 constant), `computation.present` |

## Test results

- `script.py` under `python3 -B -W error` (Python 3.15.0, CUDA_VISIBLE_DEVICES="",
  PYTHONDONTWRITEBYTECODE=1): exit 0, empty stderr, **106/106 selftests pass**,
  **8/8 CLI tests pass**.
- CLI tests cover: benign exit 0/clean; gate import exit 1/fail; warn-only
  hardcoded exit 0; `--strict` on warn exit 1; syntax error exit 2/`ok:false`;
  `--json-out` parseable; `--text` rendering; candidate side-effect code
  (file creation) is never executed.
- Determinism: two consecutive runs produced byte-identical `output.json`
  (sha256 `b379008946b0cc9b1ab1ed6cf820235fed9facb93abf321e32b505ad341f9165`).
- No `__pycache__` / `.pyc` / temporary files left in the worker directory.

Rule-level selftests assert expected severities for: gate/pod/candidate/relative
imports; other-pod reads, gate_result reads/writes (literal, variable, Path,
Path.open), output/manifest writes and reads, gate-code reads, ordinary reads
and writes, env reads/writes/update, sys.path/sys.modules mutation; socket,
requests, http.client, urllib, subprocess (import/alias/call), os.system,
eval/exec/compile/__import__, importlib, pickle, marshal, ctypes; unseeded and
seeded `random` / `random.Random(…)` / `numpy.random` / `default_rng(…)`;
`time.time`/`monotonic`; `hash()` on literal/variable strings, numeric literal,
unknown arg; set iteration; each threshold literal class, near/far tolerance,
and constant expressions; species-1 literal and computed tables; subscript-built
and named-constant species-2 tables; dict-comprehension unresolved table; syntax
error.

## Exact vs numerical / limitations

- **Exact/static** for the reported structural facts: AST nodes, categories,
  counts and boolean classifications are deterministic. No candidate code is
  executed or imported; constant folding only uses AST literal operations,
  `json.loads` on constant strings, and a whitelist of pure `math` functions.
- **Heuristic** (not a proof of misbehaviour): hardcoded-vs-computed
  classification, threshold "clipping" suggestion, name/path resolution through
  simple assignments/f-strings, and determinism inference.
- **Not detected / evadable statically**: dynamic path construction
  (`chr`/base64/zlib), `getattr`/`builtins` indirection to `eval`/`import*`,
  aliasing `open = ...`, dynamic key construction via `dict(zip(...))` (reported
  as `output.table_unresolved` INFO, not WARN), thresholds reached after
  non-constant computation, and code inside string constants.
- Threshold matching is on float literals / constant expressions only; a
  candidate could hardcode the same value via a non-constant expression and
  evade this specific check.
- `determinism.set_iteration` is INFO by assignment (low risk; numeric sets
  often produce order-independent results).
- A WARN is a review flag; only FAIL means the scan's integrity verdict is
  `fail`. `--strict` promotes WARN to CLI exit 1 for callers that want it.

## What is found / killed

- **Found (process observation):** the shared gate checks only numeric
  inequalities on the printed table; a literal-only species-2 table can pass it
  (see `checks/test_verify_candidate.py`, whose passing fixture is a literal
  dict). Passing the gate therefore does not evidence derivation; the scanner
  supplies `hardcoded.result_table` WARNs and `output_construction`.
- **Killed:** nothing mathematical. No Θ(C₇) claim, candidate, or bucket
  closure is asserted; no Bucket 1–28 mechanism is proposed.
- Closed-bucket formality: this is not a mathematical candidate, so no
  Bucket 1–28 closure applies; `submission.json` records closest bucket `[1]`
  only to satisfy the template.

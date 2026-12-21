# w17 — Strict JSON / stdlib-only input hygiene for verifier inputs

- **Agent:** `lq-p6-w17` (Pod 6 direct worker; no subagents spawned)
- **Task:** w17
- **Campaign:** `2026-12-21_144agent-lower-and-quantum-breakthrough`
- **Write scope:** this directory only (`runs/round1/pod6_verifier/agents/lq-p6-w17/`)
- **Status:** prototype complete, `69/69` self-tests pass under the locked
  environment. **Not** integrated into `checks/verify_lower_and_quantum.py`:
  the lead owns that file and integration.
- **Mathematical claims:** none. This is verifier-input hardening only; it
  proposes no upper/lower bound and revives no closed Bucket 1–37, `POD1C`,
  `T4-SHEARER-TC-1118`, or single-vertex `P3^d` local-field variance item.

## Files

| File | Purpose |
|---|---|
| `strict_json.py` | Stdlib-only module: strict UTF-8 + strict JSON loader, non-finite/float rejection, exact rational coordinate parser, declarative schema helper (no `jsonschema`), witness envelope validators, canonical JSON output, atomic writer, SHA-256 helpers, path-hardened file reading. |
| `test_strict_json.py` | Deterministic `unittest` suite (69 tests), valid fixtures + intentional bad inputs for every rejection path. Also `--summary-out` canonical JSON runner. |
| `selftest_output.txt` | Captured exact output of the locked command (verbose `unittest`, 69 `ok`, `OK`). |
| `selftest_summary.json` | Canonical JSON summary written by the test runner. |
| `submission.json` | Campaign evidence-contract submission (agent, pod, claim, status, scripts, outputs, files, falsifier, avoided closed items). |
| `MANIFEST.sha256` | SHA-256 digests of the artifacts in this directory (generated with `sha256_file`). |
| `README.md` | This document. |

## Reproduction commands

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  test_strict_json.py --summary-out selftest_summary.json
```

Run from the repository root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w17/test_strict_json.py
```

Captured result: `Ran 69 tests in 0.161s`, `OK`, `exit=0`,
`{"errors":0,"expected_failures":0,"failures":0,"passed":true,"script":"test_strict_json.py","skipped":0,"tests_run":69,"unexpected_successes":0}`.
A second run with `-X dev -W error` also exited `0` with no resource/deprecation
warnings. No `__pycache__` or other stray files are produced (`-B` plus
`PYTHONDONTWRITEBYTECODE=1`).

## Why: silent hazards in default Python `json`

Python's stdlib `json` is a permissive parser by default. Verified on the locked
Python 3.15.0 interpreter:

| Input | Default `json.loads` | `strict_json` behavior |
|---|---|---|
| `{"a": 1, "a": 2}` | silently keeps last value `2` | `DuplicateKeyError` (`DUPLICATE_KEY`) at any nesting depth; escape-equivalent (`"\u0061"` vs `"a"`) also detected |
| `NaN`, `Infinity`, `-Infinity` | accepted as non-finite floats | `NonFiniteNumberError` (`NONFINITE_NUMBER`) |
| `1e400`, `-1e400` | silently `inf` / `-inf` | `NonFiniteNumberError` (`NONFINITE_NUMBER`) via `parse_float` finiteness gate |
| `b'\xef\xbb\xbf{}'` (UTF-8 BOM) | rejected only in some call paths; `json.loads(bytes)` auto-detects UTF-16/32 | explicit strict UTF-8 decode; `InvalidUTF8Error` (`UTF8_BOM`) |
| raw invalid UTF-8 / overlong / CESU-8 / truncated | `json.loads(bytes)` auto-detects encodings; `str` path may never see bytes | `InvalidUTF8Error` (`INVALID_UTF8`) |
| `"\ud800"` (escaped lone surrogate) | Python `str` with unpaired surrogate | `InvalidStringError` (`INVALID_UNICODE`); valid pairs like `"\ud83d\ude00"` accepted as `😀` |
| `1e-400` | `0.0` | accepted (finite underflow; IEEE-754 float64 semantics) |
| bool in int slot (`true` as `d`) | `isinstance(True, int)` is true | rejected: schema requires exact `int` |
| `Fraction("1.5")`, `Fraction(" 1/2 ")` | accepts decimal/whitespace/near-rational syntax | `parse_rational` accepts only exact int or `"p"` / `"p/q"` (digit numerator, digit non-zero denominator, no whitespace/underscore/decimal/exponent/sign on denominator) |

### Interpreter limits surfaced, not hidden

- Python 3.15 limits `int` string conversion to `4300` digits by default
  (`sys.get_int_max_str_digits()`). A 5000-digit integer literal is rejected as
  `StrictJSONError` code `NUMBER_LITERAL_REJECTED`; 100-digit integers are
  exact. This module never changes `sys.set_int_max_str_digits` (process-global).
- Excessive JSON nesting raises `RecursionError` inside the C decoder; it is
  converted to `StrictJSONError` code `NESTING_TOO_DEEP` (tested at depth
  200,000), never an uncaught crash.
- Float literals are parsed as IEEE-754 float64. Floats are allowed in generic
  receipts only; **exact rational witness files reject every float literal**
  (`reject_floats=True` in `load_witness_file`), and the schemas reject floats
  structurally even on in-memory Python data.

## API overview

```python
import strict_json as sj

# 1) Strict parse from bytes (recommended) or str
obj = sj.loads_strict(raw_bytes)                    # duplicate keys, NaN/Inf, overflow, bad UTF-8 rejected
obj = sj.loads_strict(raw_bytes, reject_floats=True) # exact-only JSON (no float literals anywhere)

# 2) Strict file read with optional hardening (no default size cap)
obj = sj.load_path_strict(path, root=campaign_root, allow_symlinks=False)

# 3) Exact rational coordinate parsing
from fractions import Fraction
sj.parse_rational("9/14") == Fraction(9, 14)
sj.parse_rational(3) == Fraction(3)
# 0.5 -> FloatNotAllowedError (FLOAT_NOT_ALLOWED)
# float("nan") / inf -> NonFiniteNumberError (NONFINITE_NUMBER)
# "1.5", "1/0", " 1/2", True -> InvalidRationalError (INVALID_RATIONAL)

# 4) Structural witness validation (WITNESS_FORMAT.md)
w = sj.load_witness_file(path, root=campaign_root)  # dispatch on obj["kind"]
sj.validate_discrete_witness(w)                      # integers in [0,6]^d, shape, source, claimed_M
sj.validate_torus_witness(w)                         # int or "p"/"p/q", 0 <= x < 7/2, no floats

# 5) Canonical deterministic output + digests
text = sj.canonical_json_dumps(obj)                  # sorted keys, compact, UTF-8, finite only
data = sj.canonical_json_bytes(obj)                  # no trailing newline
sj.write_canonical_json(out_path, obj)               # temp + fsync + os.replace (atomic)
digest = sj.canonical_sha256(obj)                    # binds parsed content, key-order independent
raw_digest = sj.sha256_file(path)                    # binds exact on-disk bytes
```

### Declarative schema helper (stdlib only; no `jsonschema`)

- `AnySchema`/`ANY`, `NoneSchema`/`NULL`, `BoolSchema`, `IntSchema(minimum=None, maximum=None)`,
  `NumberSchema`, `FloatSchema`, `StrSchema(min_length, max_length, regex)`,
  `ConstSchema`, `EnumSchema`, `ListSchema(items, min_items, max_items)`,
  `ObjectSchema(fields, optional=(), additional=False)`, `PredicateSchema(check, message)`.
- `schema.check(value, path="$") -> list[SchemaIssue]` collects **all** issues;
  `validate_value(schema, value)` raises `SchemaValidationError` with `.issues`
  and a readable combined message; `schema(value)` calls `validate_value`.
- Paths are JSONPath-like (`$.points[2][1]`, `$['a-b']`).
- Types are **exact builtins**: `bool` is not accepted as int, `float` is not
  accepted as int, `True`/`1` are distinct for `Const`/`Enum`.
- `NumberSchema`/`FloatSchema` reject non-finite floats; all `StrSchema`
  checks reject unpaired surrogates; non-string dict keys are always rejected.
- Allocation/range bounds are explicit caller arguments only; no hidden limits.

### Witness envelope validators (`WITNESS_FORMAT.md`)

`validate_discrete_witness`, `validate_torus_witness`, `validate_witness`, and
`load_witness_file` enforce structure:

- `witness_id` non-empty string; `kind` const; `d` int `1..16`; `claimed_M` int
  `>= 1`; `len(points) == claimed_M`; each point a list of length `d`;
  `source.{pod,agent,method}` non-empty strings; optional `notes` string.
- Discrete: every coordinate is exact `int` in `[0, 6]` (floats/strings/bools
  rejected; non-finite floats get a "non-finite" message).
- Continuous torus: every coordinate is exact `int` or `"p"`/`"p/q"` string,
  parsed with `fractions.Fraction`; must satisfy `0 <= x < 7/2`; all floats are
  rejected (non-finite with `NONFINITE_NUMBER`-style message, finite as
  floating-point coordinates).
- `allow_extra_keys` defaults to `True` for witness helpers (tolerates extra
  provenance fields); pass `False` to reject unknown keys at top level and
  inside `source`. Generic `ObjectSchema` defaults to `additional=False`.
- **Structural only:** distinctness, zero conflicts, cyclic `L_inf >= 1`, and
  exact bound improvement (`Fraction(M) > Fraction("3.2588407547461085") ** d`
  etc.) remain the exact verifier's responsibility. The test suite explicitly
  confirms duplicate/invalid points pass the schema and must be caught later.

### Canonical JSON definition

`canonical_json_dumps(obj, ensure_ascii=False)`:

- object keys sorted by Python Unicode code-point order (equals RFC 8785 UTF-16
  code-unit order for ASCII keys);
- separators `","` and `":"`, no insignificant whitespace, no trailing newline;
- `ensure_ascii=False` emits UTF-8 directly; `ensure_ascii=True` uses ASCII
  escapes (deterministic in both modes);
- exact builtins only (`None`, `bool`, `int`, `float`, `str`, `list`, `tuple`,
  `dict`); non-finite floats, non-string keys, unpaired surrogates, cycles,
  and unsupported objects raise `StrictJSONError` with stable codes
  (`NONFINITE_NUMBER`, `NON_STRING_KEY`, `INVALID_UNICODE`,
  `CIRCULAR_REFERENCE`, `NON_SERIALIZABLE`);
- finite floats use Python's shortest round-trip `repr`; integers are exact.

**Honesty note:** this is a deterministic repository canonical form, not a
claim to be byte-identical to RFC 8785/JCS for every float (exponent formatting
can differ, e.g. Python `1e-07` vs ES6 `1e-7`). Exact claims should avoid
floats entirely (torus witnesses already do).

### Hashing helper

- `sha256_bytes`, `canonical_sha256` (canonical content digest), `sha256_file`
  (streaming raw-byte digest via `hashlib.file_digest`, same safety options).
- Canonical vs raw digests answer different questions: canonical binds parsed
  content independent of key order/whitespace; raw binds exact stored bytes
  and provenance. `MANIFEST.sha256` uses raw file digests.
- SHA-256 is an integrity digest, not a signature/authentication mechanism.

## Security / safety recommendations (report, no arbitrary limits)

1. **Path traversal.** Treat every path, `witness_id`, `source.*` string, and
   manifest field as untrusted data. Never concatenate `witness_id` or source
   strings into filesystem paths or shell commands (they are only type/format
   checked, not filename-safe). Enumerate allowed inputs from a trusted manifest
   inside the campaign root; reject absolute paths and `..` escapes from
   untrusted manifests. Use `root=<allowed_dir>` so `Path.resolve(strict=True)`
   containment rejects both `..` traversal and symlink escapes. Relative `path`
   is resolved against the process CWD; build `root / relative` explicitly.
2. **Symlinks / special files.** Default `allow_symlinks=False` rejects a
   symlinked final component (`lstat` + `O_NOFOLLOW`). Opting in still enforces
   root containment on the fully resolved target. Ancestor symlinks (e.g.
   macOS `/tmp -> /private/tmp`, iCloud paths) are followed normally; compare
   resolved paths. Non-regular inputs (directories, FIFOs, sockets, devices)
   are rejected; `O_NONBLOCK` prevents a FIFO open from blocking before
   `fstat` rejects it. Hardlinks cannot be detected portably; do not treat
   them as a trust boundary.
3. **Residual TOCTOU caveat.** `lstat` + `O_NOFOLLOW` + `fstat` closes the race
   on the final component, and containment is checked on the resolved path,
   but a hostile process concurrently renaming ancestor directories could still
   race path resolution. For an adversarial shared filesystem, traverse with
   directory fds (`os.open(dir, O_DIRECTORY)` + `dir_fd=`) and `O_NOFOLLOW`
   component-by-component, or use `openat2(RESOLVE_BENEATH)` where available.
   The provided helpers are defense in depth for repository verification, not
   an OS sandbox. Run the verifier as an unprivileged user on a trusted tree.
4. **Large files / resource use (no arbitrary caps).** Per campaign rules there
   is **no default byte-size cap**: `max_bytes=None` by default. `loads_strict`
   necessarily holds decoded text and the parsed object in memory
   (`O(file_size)`); `read_file_bytes_strict` reads the whole regular file.
   Recommendations: record/report file `st_size` and SHA-256 in receipts/logs;
   stream hashing with `sha256_file`; derive natural bounds from the format
   claim (`len(points) == claimed_M`, `d <= 16`); optionally pass an explicit
   `max_bytes` derived from caller policy (returns `INPUT_TOO_LARGE`), never a
   hidden constant. Do **not** auto-decompress gzip/zip/bz2 inputs (compression
   bombs); require plain UTF-8 JSON. The parser imposes no numeric depth cap;
   Python recursion capacity surfaces as `NESTING_TOO_DEEP`. Python's int digit
   limit is surfaced as `NUMBER_LITERAL_REJECTED`. Huge JSON arrays/objects or
   very large integer literals cost CPU/RAM; log size/digest and monitor.
5. **Output paths.** `write_canonical_json` creates parent directories and
   writes temp file + `fsync` + `os.replace` in the target directory. Derive
   output paths only from trusted verifier configuration, not from witness
   `witness_id`/source fields; refuse to write through unexpected symlinked
   output directories; atomic rename is same-directory only.
6. **Other Pod-4 artifact hygiene.** For `.npy/.npz` arrays referenced by
   manifests, load with `numpy.load(..., allow_pickle=False)` (pickle is code
   execution), check shapes/dtypes and SHA-256 raw hashes, and never `eval` or
   `exec` witness content. Apply `loads_strict` to every JSON manifest/receipt
   read by the verifier, not only witness files.

## Test evidence summary (69 tests, all passing)

- `TestStrictUTF8` (7): valid UTF-8/escapes, invalid byte sequences (overlong,
  truncated, CESU-8, UTF-16/32), BOM bytes/str, lone surrogates in `str` and
  escaped in values/keys, valid surrogate pair.
- `TestStrictNumbersAndSyntax` (10): match stdlib on valid JSON, syntax
  line/column, NaN/Infinity tokens nested, overflow literals, underflow,
  `reject_floats`, huge-int error code, excessive nesting, finite walker.
- `TestDuplicateKeys` (4): top-level/nested/array duplicates, escape-equivalent
  keys, sibling objects allowed, explicit opt-out.
- `TestRationalParsing` (4): accepted ints/strings/fractions, malformed strings,
  float/non-finite codes, non-number types.
- `TestSchemaHelpers` (11): every schema node, bool/float exactness, ranges,
  non-finite rejection, path formatting, aggregation, predicate errors.
- `TestWitnessSchemas` (14): both valid envelopes, extra-key policy, notes,
  missing fields, kind dispatch, `d`/`claimed_M`, count mismatch, discrete
  coordinate rules, torus coordinate rules/float rejection, aggregated
  errors, structural-only boundary, float-free canonical round-trip.
- `TestCanonicalAndHashing` (11): exact canonical string, key-order
  independence, Unicode direct/escaped, tuples, non-finite rejection,
  key/surrogate rejection, unsupported types, cycles, known SHA-256 constants,
  atomic write/overwrite/cleanup, raw file digest.
- `TestFileSafety` (5): root containment, traversal refusal, symlink
  reject/opt-in/escape, directory/FIFO rejection without blocking, optional
  `max_bytes`, strict file parse errors.
- `TestWitnessFileIntegration` (2) + `TestStdlibOnly` (1): valid/invalid witness
  files end-to-end; AST import audit confirms only stdlib imports and none of
  `numpy`, `scipy`, `cvxpy`, `clarabel`, `scs`, `jsonschema`.

## Handoff notes for the lead (`checks/verify_lower_and_quantum.py`)

- `strict_json.py` has no local imports; import it by path or vendor the module
  functions into the verifier. Suggested integration points:
  1. Replace every verifier `json.load(s)` / `json.loads(...)` on witness or
     manifest input with `load_witness_file` (witnesses) or
     `load_path_strict` / `loads_strict` (other JSON), ideally with
     `root=campaign_root` and `allow_symlinks=False`.
  2. Call `validate_discrete_witness` / `validate_torus_witness` immediately
     after loading, before exact conflict/`Fraction` checks. Pass
     `allow_extra_keys=False` only if the protocol is amended to forbid extra
     provenance fields; otherwise keep the default `True`.
  3. Write final receipts with `write_canonical_json` and include
     `canonical_sha256` (content) + `sha256_file` (raw bytes) for each witness
     so the red-team can bind exact artifacts.
  4. Catch `StrictJSONError`, `SchemaValidationError`, `UnsafePathError`,
     `OSError` and record stable `.code` / `.issues` in the self-test ledger.
- Decisions left to the lead: whether to reject unknown witness fields,
  whether to enforce `root` containment and symlink refusal for all pod
  artifact scans, and whether to expose the optional `max_bytes` policy.
- No blockers. No files outside this directory were written; no git commands
  were run; no Pods 1–5 Round-1 outputs were read; `checks/` was not modified.

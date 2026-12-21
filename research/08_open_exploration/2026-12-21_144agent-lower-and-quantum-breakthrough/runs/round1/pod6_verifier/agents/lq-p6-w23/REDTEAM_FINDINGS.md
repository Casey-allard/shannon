# Adversarial red-team findings — `checks/verify_lower_and_quantum.py`

Agent: `lq-p6-w23` (Pod 6). Read-only audit; the shared verifier was never edited.
All fixtures/scripts/outputs live in this directory. Every verifier invocation used:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  ../../../../../checks/verify_lower_and_quantum.py ...
```

## 0. Version note (live target)

The lead updated the shared verifier several times during this audit. Observed
sha256 sequence:

| sha256 (prefix) | bytes | notes |
|---|---:|---|
| `8aac097f13226292` | 101977 | first published version; initial audit found 19 quantum/Lean defects + CLI/path defects |
| `f78a0af5cb1bc6a6` | 148886 | Lean rewrite / new static scan; partial fixes |
| `c8b8bcd62c2b3335` | — | observed mid-run; Lean char/raw/sorryAx/axiom-override fixed |
| `3ab0a16b17bc77a6` | 149165 | observed mid-run |
| `0043ab03452f3348` | — | observed mid-run; all 57 quantum/Lean cases already clean |
| **`da0a578ab9c4e7b9`** | **152308** | **final verified stable target; full suite rerun here** |

Everything in §2–§4 was re-executed against `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
(sha unchanged before/after each probe run).  The §1 fix status compares the
initial `8aac097f…` results with the final `da0a578a…` rerun of the *same*
fixtures.  Re-run `gen_cases.py`, `gen_quantum_lean.py`, `probe_verifier.py`,
`probe_quantum_lean.py`, `probe_cli.py`, `check_thresholds.py`, `static_scan.py`
if the sha moves again.

## 1. Bottom line at final verified sha `da0a578a…`

* **Discrete + torus exact certification: clean.** 110/110 adversarial
  witness/IO cases behave as required (27 accept, 83 reject), each run twice in
  fresh processes: zero false accepts, zero false rejects, zero crashes, zero
  nondeterminism, zero timeouts.
* **Quantum/Lean manifest surface: all 57 adversarial cases pass.**  The 19
  defects found in the first published version (`8aac097f…`) are fixed; each now
  rejects with the specific check named in the ledger below, without tracebacks.
* **`--selftest`: 64/64 passing**, exit 0, byte-identical stdout across four
  runs with `PYTHONHASHSEED ∈ {0,1,12345,0}` (~3 s), stderr empty under `-W error`.
* **Thresholds:** `exact_bound_certificate` for d=1..16 matches every
  `TARGETS.md` minimal integer exactly; exact boundary M=target passes and
  M=target−1 does not; invalid inputs rejected.
* **CLI/path:** multi-witness mixing, duplicate-id global rejection, same-path
  dedupe, `--json-out` atomic write, curated/nonexistent/malformed `--scan-dir`,
  unreadable explicit witness, directory/missing/broken-symlink paths, and the
  new `--authorize-pod-scan` gate all behave correctly.
* **One remaining low-severity crash:** `--json-out` pointed at an existing
  directory (or a path whose parent is a regular file) raises an uncaught
  `OSError` traceback instead of a usage error (RT-19).  No temp file is left.
* **Two notes, not false verdicts:** (a) an NPA `dual_receipt` consisting only
  of a self-asserted `eigenvalues` list is accepted as
  `status="verified_upper_exclusion"` (explicitly allowed by `schema_document`);
  (b) `--witness` and `--manifest` are interchangeable because dispatch is by
  `kind`.
* **No side effects:** `checks/` sha unchanged, no `__pycache__`/`.pyc`, no
  files outside this agent dir, hostile `witness_id` traversal created no file.

## 2. Defect ledger — found at `8aac097f…`, all fixed at `da0a578a…`

Each row is an adversarial manifest under `qcases/` (or CLI probe).  "Now
fails on" is the check reported by the final verifier, which returns
rc=1/ok=false cleanly.

| ID | Defect in initial version | Repro (from this dir) | Initial result | Final (`da0a578a…`) fails on |
|---|---|---|---|---|
| RT-01 | Lean static scan: char literal `'"'` opens phantom string, hides real `sorry` | `--manifest qcases/lean_char_literal_bypass.json` | rc0 ok=true accepted=true | `file[0].static_no_forbidden_tokens` |
| RT-02 | Lean static scan: raw string `r#"a\"#` misparsed, hides `sorry` | `--manifest qcases/lean_rawstring_bypass.json` | rc0 ok=true accepted=true | `file[0].static_no_forbidden_tokens` |
| RT-03 | `parse_print_axioms`: "depends on axioms: [sorryAx]" overwritten by "does not depend on any axioms" (either order) | `--manifest qcases/lean_axiom_override.json` and `…_reverse.json` | rc0 ok=true accepted=true | `capture.axiom_diagnostics_clean` |
| RT-04 | `sorryAx` not in forbidden static tokens | `--manifest qcases/lean_sorryax_identifier.json` | rc0 ok=true accepted=true | `file[0].static_no_forbidden_tokens` |
| RT-05 | required `axioms` key missing or wrong type (list) accepted | `--manifest qcases/lean_axioms_key_missing.json`, `…_wrong_type.json` | rc0 ok=true accepted=true | `schema.axioms_mapping` |
| RT-06 | Lean version check was substring (`4.32.20`, `14.32.2` accepted) | `--manifest qcases/lean_version_4_32_20.json`, `…_14_32_2.json` | rc0 ok=true accepted=true | `lean.version_4_32_2` |
| RT-07 | NPA solver `{"name":"CLARABEL","backend":"SCS"}` passed CLARABEL-only | `--manifest qcases/npa_solver_backend_scs.json` | rc0 ok=true accepted=true | `solver.clarabel_only` |
| RT-08 | NPA declared `shape` coerced with `int()` (`["2","2"]`, `[2.9,2.1]` accepted) | `--manifest qcases/npa_lax_shape_strings.json`, `…_f18.json` | rc0 ok=true accepted=true | `dual_receipt.matrix[0].shape` |
| RT-10 | NPA `shape` with list/null entries → uncaught `TypeError: int()` | `--manifest qcases/npa_crash_shape_nested.json`, `…_null.json` | traceback rc1 | `dual_receipt.matrix[0].shape` |
| RT-11 | POVM unicode `vectors` with no `effects` → uncaught `TypeError: cannot conjugate non-numeric dtype` | `--manifest qcases/povm_crash_vectors_unicode.json` | traceback rc1 | `vectors.numeric_shape_for_derivation`, `data.effects_present` |
| RT-12 | POVM `rho` shape (0,0) → uncaught `ValueError: zero-size array to reduction` | `--manifest qcases/povm_crash_rho_empty.json` | traceback rc1 | `rho.square`, `effects.shape_m_49_r_r` |
| RT-13 | POVM NaN in `rho`/`effects` → report `json.dumps(allow_nan=False)` ValueError, no report | `--manifest qcases/povm_rho_nan.json`, `…_effects_nan.json` | traceback rc1 | `rho.finite`/`effects.finite` and completeness |
| RT-14 | Lean referenced file unreadable → uncaught `PermissionError` (`gen_quantum_lean.py` sets mode 000) | `--manifest qcases/lean_unreadable_file.json` | traceback rc1 | `file[0].read`, `declarations.introduced_by_source.foo` |
| RT-15 | explicit unreadable `--witness` → uncaught `PermissionError` | `chmod 000 clidata/unreadable_witness.json; --witness clidata/unreadable_witness.json` (probe_cli does this transiently) | traceback rc1 | `io.read` clean rejection |
| RT-16 | `--json-out <existing directory>` → uncaught `IsADirectoryError` | `--witness cases/d1_valid_3.json --json-out clidata` | traceback rc1 | **STILL PRESENT (RT-19)** |
| RT-17 | nonexistent `--scan-dir` returned rc0 ok=true checked=0 | `--scan-dir clidata/no_such_dir` | rc0 ok=true | rc1 ok=false, `scan_error / scan.dir_exists` |
| RT-18 | `--scan-dir` with only malformed JSON returned rc0 ok=true checked=0 | `--scan-dir clidata/badsd` | rc0 ok=true | rc1 ok=false, `scan_error / scan.candidates_found` |

Other invalid quantum/Lean cases that rejected correctly in **both** versions:
SCS-only solver names/multi-solver list, bool level, negative residual, missing
PSD/residuals/definition/objectives/dual_receipt, primal-dual gap, non-Hermitian
or NaN or empty or string matrix, eigenvalues below PSD tol, claimed min-eig
mismatch, missing rho, bad data path/sha/graph/sites, bool rank, local dimension
< rank, rho trace 2, negative/non-Hermitian effect, m=11 claim with m=10 data,
plain `sorry`, claimed-axiom mismatch, nonzero exit code, missing Lean file,
explicit `sorryAx` capture, truncated capture.
Valid cases that accept correctly: matrix-backed NPA upper receipt,
eigenvalues-only receipt (see note), classical m=10 rank-1 POVM control,
rank-2 m=2 POVM control, vectors-only rank-2 control, clean Lean module.

## 3. Remaining finding at `da0a578a…`

### RT-19 (LOW) `--json-out` bad destination crashes with a traceback
`main` writes the report atomically (`tmp.write_text`; `os.replace(tmp, out)` in
a `try/finally`) but does not catch `OSError`.  Two reproducible cases:

```
$V --witness cases/d1_valid_3.json --json-out clidata
# rc=1, stderr: IsADirectoryError: [Errno 21] Is a directory: 'clidata'  (os.replace)
$V --witness cases/d1_valid_3.json --json-out clidata/scandir/note.txt/report.json
# rc=1, stderr: FileExistsError: [Errno 17] File exists: 'clidata/scandir/note.txt' (parent is a file)
```
No report is printed to stdout even though the report contents were already
computed; the temp file is cleaned up by the `finally` block (verified: no
`*.tmp.*` left in this directory).  Normal `--json-out` (including creating
missing parent dirs) writes a file byte-identical to stdout.

## 4. Notes / strength limits (not false verdicts)

* **RT-09 NPA eigenvalue-list-only receipt.** `qcases/npa_good_eig_only.json`
  has `dual_receipt={"eigenvalues":[1.0,0.5], ...}` and no matrix/sha256; it is
  accepted with `status="verified_upper_exclusion", accepted=true`.  This is
  explicitly allowed by `schema_document` and exercised by selftest
  (`npa.positive.eigenvalue_list_receipt`), but the numbers are unbound,
  self-declared evidence — only a matrix-backed receipt is independently
  verifiable.  Recommend requiring a sha256-bound matrix for `accepted=true`
  upper exclusions, or wording the status as manifest-consistent rather than
  verified.
* **`--witness` / `--manifest` interchangeable.** Dispatch is by `kind`:
  `--witness qcases/npa_good_matrix.json` and `--manifest cases/d1_valid_3.json`
  both accept.  Harmless, but help text suggests disjoint roles.
* **Path resolution reads arbitrary local paths declared inside a manifest**
  (`..` / absolute), sha256-bound for matrices/files.  Local-read surface only;
  no write escape observed.  `--authorize-pod-scan` correctly rejects a
  synthetic path matching `/runs/round1/pod1_fake` and accepts it with the flag.
* **Strict schema evolution:** the final version also requires
  `source.method` (non-empty) and a string `notes` when present.  Fixtures were
  regenerated with `source.method` and pass.  Producers must follow the final
  `--schema` document.

## 5. Evidence of correct behaviour at final sha (pass evidence)

* `probe_results.json` / `probe_summary.md` — 110 witness + IO cases, 110 as
  expected, 0 flagged: disallowed types (bool/float/string/null), range/domain
  errors, duplicate points and equivalent fractions, wrap-around conflicts
  (`(0,0),(6,6)`; `(0,0),(6,0)`; torus `0` vs `3`; `5/2` boundary), late pair
  conflicts, d=0/17, d=16 M=1/2, huge coords 10^30, raw NaN/Infinity JSON,
  malformed/truncated/empty/non-UTF-8 files, missing/directory/broken-symlink
  paths, hostile witness_id traversal, unknown metadata.
* `torus_large` exact integer-LCM route (pairs·d > 2e6): M=2187 d=7 grid
  `{0,1,2}^7` accepted (2.5 s); wrap-conflict variant replaced by `(3,…,3)`
  rejected; denominator-10^20 variant forcing pure-Python big-int LCM accepted;
  d=1 exact boundary `0` vs `1` and `0` vs `5/2` accepted; `1−10^-20` and
  `"99999999999999999999/100000000000000000000"` rejected; `"0.5"`, `"5e-1"`,
  `" 1/2 "` rejected; `"+1/2"` accepted (deterministic policy).
* `qprobe_results.json` / `qprobe_summary.md` — 57 quantum/Lean cases, 0 flagged;
  details in §2.
* `cliprobe_results.json` — selftest 64/64 (identical across hash seeds);
  `--schema` rc0 valid JSON; multi-witness mix, duplicate global id, dedupe,
  curated scan-dir (3 accepted, malformed reported), nonexistent/malformed
  scan-dir now rc1, `--json-out` byte-equal, clean io_errors; verifier sha
  unchanged before/after.
* `threshold_audit.json` — `all_targets_ok=True`, `invalid_inputs_rejected=True`
  for d=1..16, and `root_M` float is display-only while the verdict uses
  `Fraction(M) > Fraction("3.2588407547461085") ** d`.
* `static_scan.json` / `static_scan_log.txt` — refreshed on the final sha: no
  float literal or `float()` inside any exact-ish certification function
  (`float_in_exactish_functions: []`); float usage is confined to NPA/POVM
  tolerances and the display-only `root_M`.
* No float leakage through exact certification: near-boundary huge-denominator
  torus probes behave exactly; discrete uses exact int64/Python big-int bitwise
  operations only.

## 6. Reproduction (ordered; all from this directory)

```bash
V=../../../../../checks/verify_lower_and_quantum.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gen_cases.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gen_quantum_lean.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_verifier.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_quantum_lean.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_cli.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error check_thresholds.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error static_scan.py
```

`gen_quantum_lean.py` sets `qcases/unreadable.lean` mode 000 for the unreadable
probe; the file was restored to 644 after probing (rerun
`gen_quantum_lean.py` to recreate the crash fixture; it now rejects cleanly).
`probe_cli.py` performs the chmod-000 explicit-witness probe on its own copy in
`clidata/` and restores mode 600 afterwards.

## 7. Suggested final fix for RT-19

Wrap the `--json-out` write in `try/except OSError` and print a concise
`error: cannot write --json-out PATH: ...` to stderr with usage exit code 2
(keeping the `finally` cleanup), or validate that `out` is not a directory and
its parent is a directory before writing.

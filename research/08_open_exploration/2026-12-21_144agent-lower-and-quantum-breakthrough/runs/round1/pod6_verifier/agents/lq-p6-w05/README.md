# lq-p6-w05 — Lean static scanner + kernel `#print axioms` capture/parse

Prototype for the Pod-6 verifier requirement (COMMON_BRIEF Pod 6 item 4):
static scan of Pod-5 Lean files + real Lean 4.32.2 kernel `#print axioms`
capture/parse for named declarations, with a manifest format for Pod-5 files/logs.

Status: **complete, self-tested, no blockers.** All files here are under
`runs/round1/pod6_verifier/agents/lq-p6-w05/`; nothing outside this directory
was modified, no Pods 1–5 outputs were read, and no git commands were used.

## Files

| File | Purpose |
| :--- | :--- |
| `lean_axiom_audit.py` | Stdlib-only prototype: static scanner, `#print axioms` parser/verifier, Lean 4.32.2 discovery, fresh capture, manifest builder/validator, CLI. |
| `test_lean_axiom_audit.py` | 30 deterministic `unittest` tests (static scanner edge cases, parser edge cases, real Lean capture pass/fail cases, CLI). |
| `manifest.schema.json` | JSON Schema (draft 2020-12) for the v1 manifest envelope/entries. |
| `selftest.log` | Captured output of the self-test run (`Ran 30 tests ... OK`). |
| `fixtures/` | Standalone Init-only Lean fixtures: passing module, comments/strings/identifier module, and failing `sorry`, `admit`, `axiom`, `native_decide`, bad-axiom-token modules/log. |
| `evidence/probe_lean.json` | Candidate Lean binary probe from a neutral cwd. |
| `evidence/static_scan.json` | Static scan JSON for all Lean fixtures. |
| `evidence/passing_manifest.json` | Fresh capture manifest for the passing fixtures (`verdict.ok = true`). |
| `evidence/adverse_manifest.json` | Fresh capture manifest for the failing fixtures (expected `verdict.ok = false`). |
| `evidence/passing_capture.txt`, `evidence/adverse_capture.txt` | Human-readable capture summaries. |
| `evidence/parse_bad_axiom_token.json` | Parser/allow-list rejection of a log containing `badAxiomToken`. |
| `evidence/passing_manifest_check.json`, `.txt` | `check-manifest --recapture` result for the passing manifest. |
| `submission.json` | Evidence-contract submission record. |

## Key findings

### Standalone Lean 4.32.2 binary

Exact binary present:
`/Users/casey.allard/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`
(`Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`).

**Trap found and handled:** `/opt/homebrew/bin/lean` is an elan shim. From
inside the repo it reports 4.32.2 because of the repo's `lean-toolchain`, but
from a neutral cwd (e.g. `TMPDIR` outside the repo) it resolves the default
toolchain and reports **4.37.1**. Mixing the two also produces
`incompatible header` when reading a `.olean` written by the other version.
`resolve_lean_binary()` therefore probes every candidate with `cwd="/"` and
requires exactly `version == "4.32.2"`; an explicitly supplied wrong binary is
rejected rather than silently used. `LQ_LEAN_BIN` can override the path.

### Actual Lean 4.32.2 `#print axioms` output

Observed stdout forms:

```text
'good1' does not depend on any axioms
'good2' depends on axioms: [propext, Classical.choice, Quot.sound]
```

Important details:

- Output goes to **stdout** (including elaboration errors and warnings);
  `stderr` was empty in all probes.
- Long axiom lists are **pretty-printed across multiple lines**: the first
  line ends with `[ax1,`, continuation lines start with one space and end with
  `,`, and the last continuation ends with `]`. The parser accumulates until
  the closing `]` (covered by `test_actual_lean_multiline_wrapped_output` and
  confirmed against a real 24-axiom module during probing).
- Declaration names may contain primes/namespace/quoted components, e.g.
  `'Foo.Bar.primed'' does not depend on any axioms`; the parser takes the
  greedy match before the closing `' does ...` suffix.
- `sorry` gives `sorryAx`; `admit` also gives `sorryAx` in 4.32.2;
  a custom `axiom cheat` gives `[cheat]` (and any theorem depending on it
  also prints `[cheat]`); `native_decide` gives a compiler-generated axiom
  token such as `bad_native._native.native_decide.ax_1_1` — not in the
  allowed set, so it is rejected by the allow-list as well as by the static
  scan.
- An unknown `#print axioms` declaration makes Lean exit 1 and emits
  `error(lean.unknownIdentifier): Unknown constant ...` on stdout; the parser
  reports the line as unparsed and the declaration as missing.
- A failed declaration can fall back to `sorryAx` (observed when a malformed
  proof produced an error); hence `exit_code == 0` and strict parsing are both
  part of the verdict, not only the axiom token set.

Allowed axiom set is **strictly** `{propext, Classical.choice, Quot.sound}`.
Token matching is exact and case-sensitive: `Propext`, `propext.extra`,
`sorryAx`, `Lean.ofReduceBool`, `badAxiomToken` are all rejected.
Duplicate declarations, missing expected declarations, unexpected extra
declarations, malformed brackets, or any unparsed non-empty output line all
fail verification.

### Static scanner (`scan_lean_source` / `scan_lean_file`)

Rejects the four required forbidden tokens as complete Lean identifier tokens:
`sorry`, `admit`, `axiom`, `native_decide`. Each finding records token,
1-based line, 1-based column and kind.

Correctly **ignored** (no finding):

- line comments `-- ...`;
- nested block comments `/- ... -/` and doc comments `/-- ... -/`;
- ordinary double-quoted strings with escapes (`"..."`);
- character literals, including `'"'`, `'\''`, `'\\'`, `'\u{...}'` (so a
  literal quote character cannot open a string and hide later code);
- the literal parts of interpolated strings `s!"..."`, `m!"..."`, `f!"..."`
  (e.g. `s!"literal sorry"` passes);
- identifiers that merely contain a forbidden word:
  `sorry_free`, `admit_tactic`, `axiom_free`, `native_decide_helper`,
  `my_sorry'`, `no_sorry!`, `Foo.native_decide_ok`, `Axiom`, etc.

Interpolation holes in `s!"..."` / `m!"..."` / `f!"..."` **are scanned as
code**, including nested braces, nested strings and comments, so
`s!"value {sorry}"` is caught while `s!"{(if true then "sorry" else "ok")}"`
is not.

Fail-closed extras:

- guillemet-escaped identifiers spelled exactly like a forbidden token
  (`«sorry»`, `«native_decide»`) are flagged (documented; not needed for
  normal Pod-5 proofs);
- unterminated block comments, strings, or interpolation holes are `lex_errors`
  and fail the scan (Lean would also fail to compile);
- `--extra-forbidden TOKEN` can add tokens for integration.

Limitations: this is a lightweight lexical scanner, **not** Lean's full
parser. It does not forbid metaprogramming/evaluation escapes (`macro`,
`elab`, `#eval`, `run_cmd`, `partial`, `unsafe`, `extern`, `implemented_by`),
nor literal `sorryAx`/`Lean.ofReduceBool` names not produced by one of the
four spellings. The kernel `#print axioms` gate independently rejects
`sorryAx`, `ofReduceBool`, and any custom axioms in elaborated declarations;
for fully untrusted source, the repo's existing `scripts/verify_axioms.sh`
Stage-1 parser whitelist remains the stronger static check. Compiling the
target runs Lean elaboration (possible `#eval`/metaprogramming side effects):
only run capture on cooperative Pod-5 files or isolate it.

## CLI usage

Run from this directory (or pass absolute paths), always with the mandated
Python prefix:

```bash
PY=/opt/homebrew/opt/python@3.15/bin/python3
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1

# Static scan (exit 0 = pass, 1 = forbidden token/lex error)
"$PY" -B -W error lean_axiom_audit.py scan FILE.lean [FILE2.lean ...] [--json]

# Parse/verify an existing captured stdout log for named declarations
"$PY" -B -W error lean_axiom_audit.py parse LOG.txt \
    --declaration FULL.NAME [--declaration FULL.NAME2 ...] [--json]

# Probe candidate Lean binaries and resolve standalone Lean 4.32.2
"$PY" -B -W error lean_axiom_audit.py probe-lean [--json]

# Fresh static scan + compile + #print axioms capture -> manifest
"$PY" -B -W error lean_axiom_audit.py capture \
    --lean-file FILE.lean --declaration FULL.NAME --out manifest.json --quiet
# or multi-file:
"$PY" -B -W error lean_axiom_audit.py capture \
    --spec SPEC.json --out manifest.json --quiet

# Validate a v1 manifest; --recapture re-runs Lean + static scan and compares
"$PY" -B -W error lean_axiom_audit.py check-manifest manifest.json \
    --base . [--recapture] [--json]
```

`SPEC.json` is `{"entries":[{"path":"...","declarations":["FULL.NAME", ...]}]}`
(relative paths resolve against the current working directory). The capture
routine copies the original file into a fresh `TemporaryDirectory`
(`TMPDIR`), compiles it as `Pod5Target.lean` -> `Pod5Target.olean`, writes a
generated `Pod5Capture.lean` containing `import Pod5Target` and one
`#print axioms FULL.NAME` line per declaration, runs the exact Lean 4.32.2
binary on it with `LEAN_PATH` pointing at the temp dir, and removes the
directory. No `.olean`, binary, or cache is left in the repository.

## Manifest format — `lq-p6-lean-axiom-manifest/v1`

JSON Schema: `manifest.schema.json`. Top-level envelope:

```json
{
  "schema": "lq-p6-lean-axiom-manifest/v1",
  "created_utc": "2026-12-21T02:15:00Z",
  "lean_binary": "/Users/.../.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean",
  "lean_version": "Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c..., Release)",
  "lean_version_number": "4.32.2",
  "lean_commit": "f3b06c705e6c85f5314019d5d3baab0fec5b580c",
  "allowed_axioms": ["propext", "Classical.choice", "Quot.sound"],
  "forbidden_tokens": ["sorry", "admit", "axiom", "native_decide"],
  "entries": [ /* one object per Pod-5 file */ ],
  "verdict": {"ok": true, "entries": 2, "failed_entries": [], "errors": []}
}
```

Per-entry required fields (also the exact wording requested for Pod-5
files/logs):

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `path` | string | Path as supplied to capture. If relative, resolve against campaign root / `--base` when checking. |
| `sha256` | 64-hex string | SHA-256 of the original `.lean` file bytes. Re-computed by `validate_manifest`. |
| `declarations` | non-empty list of strings | Fully-qualified Lean names as printed by `#print axioms`. |
| `command` | list of strings | Exact argv of the capture run: `[<lean-4.32.2>, "Pod5Capture.lean"]`. |
| `stdout` | string | Full captured stdout of the capture run (`#print axioms` lines). |
| `stderr` | string | Full captured stderr of the capture run. |
| `axioms` | object mapping declaration -> list[str] | Sorted kernel axiom tokens parsed from `stdout`; every list must be a subset of `allowed_axioms`. |
| `verdict` | object `{ok, errors}` | Entry-level pass/fail with error list. |

Additional evidence fields emitted by the prototype:
`compile_command` (argv for `lean -o Pod5Target.olean Pod5Target.lean`),
`exit_code` (capture run), `compile_exit_code`, `compile_stdout`,
`compile_stderr`, `capture_source` (generated `Pod5Capture.lean` text),
`static_scan` (`ok`, `findings`, `lex_errors`, `forbidden_tokens`),
`kernel` (`ok`, `missing_declarations`, `unexpected_declarations`,
`duplicate_declarations`, `disallowed_axioms`, `parse_errors`,
`unparsed_lines`, `errors`, sorted `axioms`), `lean_binary`, `lean_version`.

Entry `verdict.ok` is true iff: static scan passes (no forbidden tokens, no
lex errors), compile exits 0 and produces `.olean`, capture exits 0, the
strict parser finds only well-formed statements, the printed declaration set
exactly equals `declarations` (no missing/unexpected/duplicates), and every
printed axiom token is in the allowed set.

## Integration notes for `checks/verify_lower_and_quantum.py`

- The module is stdlib-only and can be loaded from this directory via
  `importlib.util.spec_from_file_location` (avoid relying on CWD on
  `sys.path`), or the functions can be copied into the lead's verifier.
- For each Pod-5 artifact after sync:
  1. build `(path, declarations)` pairs from Pod-5 manifests / explicit
     declaration lists (fully-qualified names);
  2. call `audit_one(path, declarations)` (fresh static scan + exact Lean
     4.32.2 capture); accept only if `entry["verdict"]["ok"]` is true;
  3. optionally aggregate entries with `build_manifest(entries)` and write
     `SYNC_*.json`-adjacent evidence.
- If Pod-5 supplies its own `path`/`sha256`/`declarations`/`command`/
  `stdout`/`stderr`/`axioms` manifest entries, call
  `validate_manifest(manifest, base_dir=campaign_root, recapture=True)` to
  re-hash the files, re-parse recorded logs against the strict allow-list,
  and compare against a fresh capture. Recorded manifests alone are not
  trusted without recapture at sync.
- Do **not** invoke `/opt/homebrew/bin/lean` from a temp directory: outside
  the repo it is 4.37.1. Use `resolve_lean_binary()` (direct v4.32.2
  toolchain path) or pass the exact path to `--lean-bin`.
- `parse_print_axioms_output` is strict by design: any unexpected non-empty
  stdout line (warning, `#eval` output, forged extra statement) fails the
  parse verdict rather than being silently ignored. Do not filter stdout
  before calling it.

## Evidence (commands run)

All Python commands used the mandated prefix and interpreter
(`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).

1. **Self-tests** (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
   /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
   test_lean_axiom_audit.py -v`): **`Ran 30 tests in 23.556s — OK`**
   (`selftest.log`). Includes real Lean captures for passing module, `sorry`,
   `admit`, custom `axiom`, `native_decide`, bad axiom token, unknown
   declaration, syntax error; parser and static-scan edge cases; CLI tests.
2. **Lean probe** (`probe-lean --json`): direct toolchain v4.32.2 path
   resolves; `/opt/homebrew/bin/lean` from `cwd=/` reports 4.37.1 and is
   rejected (`evidence/probe_lean.json`).
3. **Passing fixtures** (`capture --spec evidence/passing_spec.json --out
   evidence/passing_manifest.json --quiet`): exit **0**, `MANIFEST PASSED:
   2 entry/entries`.
   - `fixtures/good_init.lean`: `LqPod6Fixture.refl_eq -> []`,
     `LqPod6Fixture.em -> [Classical.choice, Quot.sound, propext]`,
     `LqPod6Fixture.add_zero -> []`.
   - `fixtures/clean_syntax.lean`: all declarations no axioms except
     `interp_text -> [propext]` (allowed). Comments/strings/interpolated
     literal parts and identifier names containing forbidden words caused no
     findings.
4. **Adverse fixtures** (`capture --spec evidence/adverse_spec.json --out
   evidence/adverse_manifest.json --quiet`): exit **1** as expected,
   `MANIFEST FAILED: 5 entry/entries`.

   | Fixture | Static finding | Kernel axiom token(s) | Verdict |
   | :--- | :--- | :--- | :--- |
   | `fixtures/sorry.lean` | `sorry@1:33` | `bad_sorry -> [sorryAx]` | FAIL |
   | `fixtures/admit.lean` | `admit@1:33` | `bad_admit -> [sorryAx]` | FAIL |
   | `fixtures/axiom.lean` | `axiom@1:1` | `cheat -> [cheat]`, `bad_axiom -> [cheat]` | FAIL |
   | `fixtures/native_decide.lean` | `native_decide@1:38` | `bad_native -> [bad_native._native.native_decide.ax_1_1]` | FAIL |
   | `fixtures/bad_axiom_token.lean` | `axiom@1:1` | `uses_bad -> [badAxiomToken]` | FAIL |

5. **Bad axiom token in a supplied log** (`parse fixtures/bad_axiom_token.log
   --declaration uses_good --declaration uses_bad --json`): exit **1**;
   `disallowed_axioms = {"uses_bad": ["badAxiomToken"]}` while the first
   declaration parses cleanly (`evidence/parse_bad_axiom_token.json`).
6. **Manifest re-validation with fresh recapture**
   (`check-manifest evidence/passing_manifest.json --base . --recapture`):
   exit **0**, both entries PASS, `MANIFEST CHECK PASSED`
   (`evidence/passing_manifest_check.txt`). Self-tests also confirm tampering
   with `sha256`, `stdout`, `axioms`, or `allowed_axioms` makes validation
   fail.
7. **Hygiene**: tests leave no `__pycache__`, `.pyc`, `.olean`, or binaries in
   this directory (all Lean temp work uses `TemporaryDirectory` under
   `TMPDIR`, removed on exit). `selftest.log` and evidence files were written
   only under this agent directory.

## Blockers / open items

None for this task. The scanner is intentionally lexical and documented as
such; if the lead wants parser-grade static hygiene for untrusted Pod-5
source (macro/elab/`#eval` escapes), it should additionally invoke the repo's
`scripts/verify_axioms.sh` Stage-1 whitelist or extend the forbidden list via
`--extra-forbidden`.

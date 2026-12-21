# qd-p6-w06 — Deterministic adversarial fixture suite for the `lean_module` manifest path

**Pod:** 6 (`pod6_audit`, independent adversarial auditor) · **Round:** 1 pre-sync ·
**Status:** complete, all contract assertions pass (123/123 contract runs), all
18 behaviour-probe runs match their recorded observations.

This suite drives the pinned shared verifier
`checks/verify_lower_and_quantum.py` (v1.1.0, sha256
`da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`) as a black
box through its CLI (`--manifest`, `--rerun-lean`, `--json-out`, `--schema`,
`--selftest`) plus a direct read-only inspection of its `lean_module` code path.
It does **not** import, edit, or reimplement the verifier.

## 1. Hard-rule compliance

- Wrote **only** under `runs/round1/pod6_audit/agents/qd-p6-w06/`; the verifier
  sha256 was re-checked after the run and is unchanged
  (`results.json → verifier.sha256_unchanged_after_run = true`).
- Did **not** read any Pod-1..5 Round-1 output, did not run git, installed
  nothing, and did not touch `checks/`, `ShannonC7/`, `seeds/`, or any other
  campaign path.
- Every subprocess used `CUDA_VISIBLE_DEVICES=""`,
  `PYTHONDONTWRITEBYTECODE=1`, and
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
- No `__pycache__`, `.pyc`, `.olean`, `.ilean`, or compiled binaries exist under
  this directory (`results.json → hygiene.clean = true`; `lean` was always
  invoked without `-o`).
- Lean used: the verifier's own `_find_pinned_lean()` resolves
  `~/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`
  (short version `4.32.2`, githash
  `f3b06c705e6c85f5314019d5d3baab0fec5b580c`, sha256
  `1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554`,
  matching `LEAN_PINNED_SHA256`). `/opt/homebrew/bin/lean` is a distinct binary
  (sha256 `110ee1796ee6343b363b04b87a08b91b681df859e3161381c6a77e5bb9b5c`) with
  the same version and githash; it is the verifier's second candidate and was
  used for the independent `--version` gate check.
- Baseline verifier self-test captured before the suite: `--selftest` exit 0,
  `ok: true`, **64/64** tests passed (`captures/selftest.stdout.json`).

## 2. Deliverables

| Path | Contents |
|---|---|
| `scripts/build_fixtures_and_run.py` | Deterministic builder + runner + assertions (single source of truth). |
| `scripts/run_all.sh` | Thin executable wrapper (`sh scripts/run_all.sh`). |
| `lean/` | 14 tiny Lean 4.32.2 modules: 7 good (`good_decide`, `good_classical`, `good_omega`, `good_rfl`, `good_comments`, `good_benign_identifiers`, `good_namespace`) and 7 bad (`bad_compile`, `bad_sorry`, `bad_axiom`, `bad_native_decide`, `bad_eval`, `bad_import_mathlib`, `bad_public_import`). |
| `fixtures/<id>/` | 133 self-contained fixture directories: `manifest.json`, source `.lean`, captured logs. Some contain deliberately forged captures or non-existent paths. |
| `captures/` | 443 captured files: per run `<fixture>__<mode>.stdout.json`, `.stderr.txt`, `.exit_code.txt`; plus `schema.json`, `selftest.*`, `lean_probe_*`, `json_out_rerun_pos_decide.json`, `suite_run.*`. |
| `results.json` | Machine-readable record of all 141 runs: expectations, observed exit codes, failed check names, detail assertions, parsed/replayed axiom maps, determinism and hygiene results. |
| `SUMMARY_TABLE.md` | One-line-per-run table (fixture, mode, expectation, exit code, observed verdict, failed checks, pass). |

Reproduce (from the campaign root):

```sh
sh runs/round1/pod6_audit/agents/qd-p6-w06/scripts/run_all.sh
```

The run rebuilds `fixtures/`, rewrites `captures/` and `results.json`, and exits
0 iff every contract assertion and every recorded behaviour probe matches.

## 3. Result summary

- **133 fixtures**, **141 verifier invocations**: 123 contract runs (15 accept,
  108 reject) + 18 behaviour-probe runs (14 probe-accept, 4 probe-reject).
- All 15 accept expectations exited **0** with `accepted: true`,
  `status: "verified"`; all 113 reject/probe-reject runs exited **1** with
  `accepted: false`; stderr was empty in all 141 runs.
- Determinism: re-running `pos_decide_plain` and `rerun_pos_decide` produced
  **byte-identical stdout**; `--json-out` file equals stdout byte-for-byte.
- Fresh replay parsed-axiom maps equal the captured maps on every honest
  `--rerun-lean` positive.

Per-category runs (all passed):

| category | runs | what it covers |
|---|---:|---|
| `positive` | 9 | honest tiny modules, inline/JSONL capture, comments/strings, benign identifiers, namespace, full version string, `import Init` / `import Init.Omega` |
| `rerun_positive` | 6 | `--rerun-lean` on `good_decide`, `good_classical`, `good_omega`, benign identifiers, namespace, no `lean.command` |
| `forbidden_word_token` | 45 | **every** word token in `LEAN_FORBIDDEN_TOKENS` |
| `forbidden_hash_token` | 6 | `#eval`, `#eval!`, `#exit`, `#guard_msgs`, `#guard_panic`, `#info_trees` |
| `forbidden_option` | 5 | `debug.skipKernelTC`, `compiler.extract_closed`, `warn.sorry`, `aesop.foo`, `trace.profiler.foo` |
| `non_init_import` | 6 | `Mathlib`, `Lean`, `Std`, `Foo.Bar`, `InitExtra`, malformed `import Init Mathlib` |
| `lean_version` | 7 | `4.32.1`, `4.32.20`, `4.32.2.1`, `14.32.2`, `4.32.3`, numeric `4.322`, missing |
| `compile_exit` | 6 | exit `1`, `false`, `"0"`, `-1`, missing; top-level `exit_code` fallback probe |
| `files_hash` | 9 | missing file, wrong/uppercase/missing sha256, empty/non-list files, non-UTF8 source, `.txt` extension probe |
| `axioms_capture` | 18 | `sorryAx`, custom axiom, `Lean.ofReduceBool`, claimed/parsed over- and under-claim, non-list axiom value, empty `[]` axiom list, garbage/missing/wrong-name captures, JSONL error/sorry warning, conflicting duplicates, malformed list, missing declaration from mapping, wrong-type/empty/missing `axioms` |
| `declarations` | 2 | empty declarations list, missing `declarations` field |
| `schema` | 4 | empty `claim_id`, unknown `manifest_kind`, declaration absent from source, unsafe declaration name |
| `rerun_negative` | 6 | plain-accept + rerun-reject pairs for forged/underclaimed captures and non-compiling source |
| `rerun_probe` | 2 | `lean.command = ["/bin/false"]` and a forged-echo command are ignored by replay |
| `import_bypass_probe` | 4 | `public import` / `private import` pass plain static scan, fail replay |
| `scope_probe` | 5 | extra undeclared `sorryAx` capture, duplicate claimed axioms, unqualified namespaced name, version `v4.32.2`, `.txt` extension (see findings) |

## 4. Fresh `#print axioms` evidence (`--rerun-lean`)

Direct runs of the pinned elan Lean 4.32.2 binary on the tiny modules with
`#print axioms t` appended (`--json --trust=0` and plain; exit codes 0/0; see
`captures/lean_probe_*.{jsonl,plain.txt,exit_code.txt}`):

| module | declaration | fresh `#print axioms` output | exit | `results.json → replay_parsed_axioms` |
|---|---|---|---:|---|
| `lean/good_decide.lean` (`theorem t : 1 + 1 = 2 := by decide`) | `t` | `'t' does not depend on any axioms` | 0 | `{"t": []}` |
| `lean/good_classical.lean` (`theorem t (p : Prop) : p ∨ ¬p := Classical.em p`) | `t` | `'t' depends on axioms: [propext, Classical.choice, Quot.sound]` | 0 | `{"t": ["Classical.choice","Quot.sound","propext"]}` |
| `lean/good_omega.lean` (`import Init.Omega`, `theorem t (n : Nat) : n + 1 = 1 + n := by omega`) | `t` | `'t' depends on axioms: [propext, Quot.sound]` | 0 | `{"t": ["Quot.sound","propext"]}` |

Verifier-accepted `--rerun-lean` manifests (`rerun_pos_decide`,
`rerun_pos_classical`, `rerun_pos_omega`, `rerun_pos_benign_identifiers`,
`rerun_pos_namespace`, `rerun_pos_no_command`) exit **0**, report
`capture.parsed_matches_replay` ok, and pass
`replay.pinned_lean_4_32_2`, `replay.file[0].exit_zero`,
`replay.file[0].no_problems`, `replay.file[0].not_predefined_in_Init`,
`replay.file[0].baseline_clean`, `replay.all_declarations_printed`.

`bad_compile.lean` (`theorem t : 1 = 2 := rfl`) is instructive: fresh replay
returns exit 1 and Lean prints `'t' depends on axioms: [sorryAx]` for the failed
proof. `--rerun-lean` therefore rejects it on `replay.file[0].exit_zero`,
`replay.file[0].no_problems`, `capture.parsed_matches_replay`,
`axioms.allowed.t`, and `axioms.claimed_matches.t` — even though the static scan
sees no forbidden token and plain mode (trusting the forged exit 0 + clean
capture) accepts it.

## 5. Audit findings (verifier behaviour worth knowing at sync)

**F1 — `--schema`/`--help` text does not match the active `--rerun-lean`
implementation (documentation mismatch; replay itself is stronger).**
`--schema` says `--rerun-lean` will *“re-execute lean.command from each
lean_module manifest”*. The dispatched `verify_lean()` (lines 2088–2300,
dispatched at 2496–2502) never reads `lean.command`. Instead lines 2236–2272
call `_find_pinned_lean()`, replay each recorded source file in a fresh temp
directory with `[lean, "--json", "--trust=0", <basename>]` after appending
`#print axioms <decl>` per declared name (`_replay_lean_module`, lines
1953–2036), and run an `import Init` name-collision check
(`_baseline_init_check`, lines 2039–2085). Evidence:
`rerun_pos_no_command` (no `command`) is accepted; `rerun_probe_command_false`
(`command: ["/bin/false"]`) is accepted; `rerun_probe_command_forged_echo`
(command prints a forged `[propext]` line) is accepted with
`replay.parsed_axioms = {"t": ["propext","Classical.choice","Quot.sound"]}`;
`details` has no `rerun_command` key. An unused `_verify_lean_legacy` (lines
2303–2463) does implement command execution but is never called. Audit
consequence: rely on the recorded **source**, not `lean.command`; do not report
`lean.command` as validated.

**F2 — static-only import check is bypassable with `public import` /
`private import`; replay catches it.** `lean_declarations_and_imports()` (lines
1660–1718) only inspects stripped lines starting with the literal token
`import` (line 1677). `_LEAN_IMPORT_LINE_RE` (line 1653) allows optional
`public`/`private` prefixes but is unused. Evidence: `probe_public_import` and
`probe_private_import` (`public/private import Mathlib`) are **accepted plain**
(exit 0, `accepted: true`) but **rejected with `--rerun-lean`** (exit 1;
`replay.file[0].exit_zero`, `replay.file[0].no_problems` fail). Recommendation:
run `--rerun-lean` on every `lean_module` manifest at hard sync (or wire
`_LEAN_IMPORT_LINE_RE` into the static check).

**F3 — plain mode trusts a coherent captured log; `--rerun-lean` closes it.**
`rerun_neg_forged_capture_decide` claims `[propext]` for the decide theorem;
`rerun_neg_underclaimed_classical` claims no axioms for `Classical.em p`;
`rerun_neg_compile_error_forged` pairs non-compiling `bad_compile.lean` with a
clean capture and `exit_code: 0`. All three are **accepted plain** (exit 0) and
**rejected with `--rerun-lean`** (exit 1), with replay showing the true axioms
(`[]`, all three allowed, `[sorryAx]`) and failures including
`capture.parsed_matches_replay`, `axioms.claimed_matches.t`,
`axioms.allowed.t`, `replay.file[0].exit_zero`, `replay.file[0].no_problems`.
Recommendation: treat plain-mode acceptance as insufficient evidence; require a
captured `--rerun-lean` report at sync.

**F4 — undeclared captured axiom reports are not checked (scoped to declared
names).** `probe_capture_extra_undeclared_sorryAx` keeps a clean `t` report and
adds `'ghost' depends on axioms: [sorryAx]` to the capture; it is accepted in
both plain and rerun modes (exit 0) because `axioms.allowed` /
`axioms.claimed_matches` iterate only `declared` (lines 2275–2287), and replay
only prints declared names. Mitigation: require every theorem relied upon to be
listed in `files[*].declarations` and `axioms`; treat extra source declarations
as unchecked by the axiom loop (whole-file static token scan still applies).

**F5 — file extension is not enforced in plain mode.** `probe_source_not_lean_ext`
records the source as `src.txt`; plain mode accepts it (exit 0). With
`--rerun-lean` it is rejected (`replay.file[0].no_problems` fails:
`bad_source_basename`; `replay.all_declarations_printed` also fails).
Recommendation: enforce `*.lean` in the static schema or always rerun.

**F6 — version match is a substring regex, not equality.** Lines 2184–2188
accept any string containing `4.32.2` not adjacent to digits/dots. Observed:
`"v4.32.2"` and the full Lean release string
`"Lean (version 4.32.2, commit f3b06c…, Release)"` are accepted
(`pos_version_v_prefix`, `pos_version_long_string`); `4.32.1`, `4.32.20`,
`4.32.2.1`, `14.32.2`, `4.32.3`, numeric `4.322`, and missing are rejected
(`reject_version_*`). Acceptable for real `lean --version` strings; note it is
not an exact-equality check.

**F7 — claimed axiom list comparison is set-based.** `probe_claimed_duplicate_axioms`
(`axioms: {"t": ["propext","propext"]}`, parsed `[propext]`) is accepted plain;
duplicates/order in the claimed list do not matter. Not a soundness problem
(parsed set equals allowed set), only a strictness note.

**F8 — name provenance accepts a suffix match.** `probe_unqualified_name_for_namespaced_decl`
source is `namespace Foo; theorem t …; end Foo` but the manifest declares `"t"`:
provenance passes because `any(e.endswith("." + name) for e in extracted_names)`
(line 2175). Plain mode accepts (exit 0); `--rerun-lean` rejects (exit 1:
`replay.file[0].exit_zero`, `replay.all_declarations_printed`,
`capture.parsed_matches_replay`) because replay appends `#print axioms t`
verbatim and `t` is unresolved outside `Foo`. Use fully qualified names.

**F9 — top-level `exit_code` fallback.** `probe_exit_top_level_fallback` has no
`lean.exit_code` but top-level `"exit_code": 0`; it is accepted plain because
line 2181 uses `lean_info.get("exit_code", obj.get("exit_code"))`. Schema lists
`lean.exit_code`; harmless fallback, but manifests should use the nested field.

**F10 — pinned binary identity is recorded but not enforced beyond version.**
`_find_pinned_lean()` (lines 1899–1919) tries the elan v4.32.2 toolchain first,
then `/opt/homebrew/bin/lean`, checking only `--short-version == "4.32.2"`.
`LEAN_PINNED_SHA256` and `LEAN_EXPECTED_COMMIT` (lines 101–102) are not compared
against the candidate; the sha256 is only recorded in `details.replay.identity`.
Here the selected elan binary's sha256 and githash match those constants, so no
drift occurred. Minor hardening suggestion: enforce the constants or document
that only the version string gates replay.

## 6. Limitations / honest notes

- This suite targets only the `lean_module` manifest path (the assignment). The
  other verifier paths (`discrete_z7`, `continuous_torus`, `npa_degree4`,
  `povm_code`) were not re-fixtured here; the baseline `--selftest` (64/64) is
  captured as context.
- `probe_*` fixtures document observed behaviour of verifier v1.1.0; they are
  regression probes, not claims that the verifier must fail them.
- Plain-mode rejections are reported with the exact failed check names from
  `results.json`; the static scan is a token heuristic and is not a substitute
  for the kernel replay.
- `_resolve_existing()` walks up to 8 ancestor directories for relative paths
  that do not exist next to the manifest (lines 270–292); not exercised here,
  but manifests should keep paths local to their directory.
- Captured `stderr` was empty for all 141 verifier runs; the verifier's one
  JSON report per run is the complete stdout capture.

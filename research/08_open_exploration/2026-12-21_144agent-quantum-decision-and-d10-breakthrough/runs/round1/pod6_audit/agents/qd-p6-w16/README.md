# qd-p6-w16 — fresh pinned Lean 4.32.2 kernel replay audit

- **Pod / agent:** `pod6_audit` / `qd-pod6/qd-p6-w16`
- **Round:** 1 (independent adversarial auditor)
- **Status:** complete; harness + 12/12 deterministic self-tests pass; ready to
  run on all `lean_module` manifests at the hard sync.
- **Read scope:** only campaign brief/TARGETS/PRIOR_STATE/CERTIFICATE_FORMAT,
  `checks/README.md`, `checks/test_verify_lower_and_quantum.py`, and
  `checks/verify_lower_and_quantum.py` (v1.1.0, sha256
  `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`).
  No Pod-1..5 Round-1 output was read or scanned. All writes are under this
  agent directory. No `__pycache__`, `.pyc`, `.olean`, ELF or other binary was
  left behind.

## TL;DR — canonical manifest that survives `--rerun-lean`

```json
{
  "manifest_kind": "lean_module",
  "claim_id": "nonempty-claim-id",
  "files": [
    {
      "path": "Relative/Path/To/Module.lean",
      "sha256": "<actual sha256 of the resolved source bytes>",
      "declarations": ["Namespace.thm1", "Namespace.thm2"]
    }
  ],
  "lean": {
    "version": "4.32.2",
    "exit_code": 0,
    "stdout_path": "Relative/Path/To/captured_stdout.jsonl",
    "stderr_path": "Relative/Path/To/captured_stderr.txt"
  },
  "axioms": {
    "Namespace.thm1": [],
    "Namespace.thm2": ["propext", "Classical.choice", "Quot.sound"]
  }
}
```

- `command` is **optional and ignored** by the active `--rerun-lean` path.
- Fresh replay does **not** waive the captured `#print axioms` requirement:
  the capture must be present, parse cleanly, and agree with fresh replay.
- Every declaration must be listed in its file's `declarations` and have an
  entry in `axioms`; every printed axiom must be in
  `{propext, Classical.choice, Quot.sound}`.
- Each source file is replayed alone, with only `Init*` imports. A sibling
  local module cannot be imported during replay.

## 1. Exactly what the shared verifier's `--rerun-lean` does

`verify_loaded_object` dispatches `kind == "lean_module"` (and the
`pod5-lean-evidence/1` legacy layout) to the **active** `verify_lean()`.
`_verify_lean_legacy()` is dead code (zero callers) and is not used. The CLI
help and schema say "re-execute `lean.command`", but the active implementation
never reads `lean.command`; it performs its own canonical replay.

Active path, in order:

1. **Manifest/schema/static checks.** `manifest_kind`, non-empty `claim_id`,
   non-empty `files`; each file exists, sha256 matches, UTF-8 decodes, passes
   the comment/string-aware forbidden-token scan, and imports only
   `Init`/`Init.*`; declarations are extracted from source with a conservative
   regex (`theorem|lemma|def|abbrev|instance|structure|inductive|class|opaque|axiom`)
   and each declared name must match `^[\w][\w'.]*$` (Unicode `\w`) and be
   introduced by a source file. `lean.exit_code == 0` (JSON int) and
   `lean.version` matches `4.32.2` as a version token.
2. **Captured-output aggregation.** Inline strings from
   `lean.print_axioms_output`, `lean.capture`, `lean.stdout`, `lean.output`
   (or same keys at manifest top level) plus files named by
   `stdout_path|stderr_path|log_path|capture_path|print_axioms_path` (under
   `lean` or top level) and `logs`/`capture_files` lists. Listed files must
   exist; optional `logs[].sha256` is verified when present. All parts are
   concatenated and parsed with the strict `#print axioms` parser; any error
   diagnostic, sorry warning, malformed axiom message, conflicting duplicate,
   or bad JSON line fails `capture.axiom_diagnostics_clean`. Parsed capture
   must be non-empty.
3. **Pinned binary discovery.** `_find_pinned_lean()` tries
   `~/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean` first, then
   `/opt/homebrew/bin/lean`, and accepts the first whose
   `--short-version` equals `4.32.2`. It records sha256/githash in the report
   but **does not enforce** `LEAN_PINNED_SHA256` or `LEAN_EXPECTED_COMMIT`.
4. **Fresh replay per file.** For each file record with declarations:
   - read the source bytes it already read from `files[].path` (fresh from
     disk, sha checked);
   - append `\n#print axioms <decl>\n` for each name in that file's
     `declarations` list (order preserved); if axioms-only declarations are
     uncovered and the first file's declaration list is empty, verifier puts
     them on the first file; otherwise they are never replayed and fail
     `replay.all_declarations_printed`;
   - write the augmented text as `<basename>` into a brand-new
     `tempfile.TemporaryDirectory` (only that one file is present);
   - run `[lean_bin, "--json", "--trust=0", basename]` with
     `cwd=<that temp dir>` and the sanitized environment below, capturing
     stdout/stderr bytes;
   - require exit code 0, empty stderr, every non-empty stdout line to be a
     JSON object with string `data` and `severity`, no error messages, no
     `kind == "hasSorry"` / sorry warning;
   - parse information messages by `pos.line`: the appended print line for
     each declaration must have exactly one information message whose strict
     parsed name equals that declaration; conflict/malformed/extra disallowed
     axioms from source's own prints also fail.
5. **Baseline `Init` check.** In another fresh temp dir it runs
   `[lean_bin, "--json", "--trust=0", "Baseline.lean"]` containing
   `import Init` followed by `#print axioms <decl>` per declaration. A name
   that already resolves under `import Init` fails
   `replay.<file>.not_predefined_in_Init`. Unknown-constant errors are the
   expected result (the baseline process may exit non-zero; its return code is
   recorded but not required to be 0). Empty stderr and no unexpected message
   shapes are required.
6. **Cross-checks.** Every declared name must have been printed by replay;
   if capture parsed non-empty, capture results must equal replay results.
   Every axiom must be in the allowed set, and `axioms[decl]` must match the
   replayed set. The tiny fixture exercises **40 named checks** (listed in
   `outputs/verifier_tiny_rerun_report.json`).

Environment for both Lean subprocesses (`_lean_env_sanitized`):

```json
{"HOME": "<current HOME>", "PATH": "/usr/bin:/bin", "TMPDIR": "<fresh temp dir>",
 "LANG": "en_US.UTF-8", "LC_ALL": "en_US.UTF-8"}
```

No `LEAN_PATH`, no `ELAN_*`, no CUDA variable. The binary is invoked by
absolute path; working directory is the fresh temp directory, not the manifest
directory. There is no `--root`, no `--o`, no olean lookup path supplied.

### Pinned Lean facts measured on this machine

| candidate | real target | sha256 | `--githash` | `--short-version` |
|---|---|---|---|---|
| `~/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean` | itself (regular file) | `1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554` | `f3b06c705e6c85f5314019d5d3baab0fec5b580c` | `4.32.2` from every cwd |
| `/opt/homebrew/bin/lean` | `~/.elan/.../elan-init` proxy | `110ee1796ee6343b363b04b87a08b91b736681df859e3161381c6a77e5bb9b5c` | `f3b06c...580c` from repo/campaign root, `6be762...a36` from `/tmp` | `4.32.2` from repo/campaign root, `4.37.1` from `/tmp` |

`/opt/homebrew/bin/lean` is an elan proxy whose toolchain depends on the
nearest `lean-toolchain` (repo root pins 4.32.2; default `stable` is 4.37.1).
The verifier resolved the direct toolchain binary in every test here
(`details.replay.lean_binary`), whose sha256 is the pinned hash above. If that
first candidate ever goes missing, the verifier could accept the proxy from a
repo cwd and then replay inside a temp dir where it resolves 4.37.1; the
verifier only logs the identity sha, it does not enforce it. The harness
hard-enforces sha256 + githash + short-version and rejects the proxy
(`outputs/lean_binary_probe.json`).

## 2. Manifest requirements and capture/path details

- **`files`**: non-empty list. Each entry: non-empty string `path`, actual
  `sha256` of resolved bytes, optional `declarations` list of non-empty
  strings. `declarations` should list exactly every theorem/def the manifest
  claims and should be non-empty; declarations should be unique across files.
- **Path resolution** (`_resolve_existing(base=manifest.parent, path)`):
  absolute paths are used verbatim; relative paths are tried at
  `manifest_dir/path` first, then against each of up to **8 ancestor**
  directories (campaign-root-relative paths work if the manifest is at most 8
  levels below that root). First existing candidate wins silently. The 9th
  ancestor is not searched and fails (`file[0].exists`); confirmed by
  self-test. Resolved path is absolute in the harness report; display paths
  are relative to the harness's current working directory, so run from the
  campaign root for stable output.
- **`lean`**: `version` (string containing `4.32.2` as a version token),
  `exit_code` (int 0; top-level `exit_code` fallback exists), and at least
  one parseable capture source. Recommended: `stdout_path` to a pure Lean
  `--json` JSONL or plain `#print axioms` log and `stderr_path` to an empty
  file. Any listed capture path must exist.
- **Capture fields the verifier reads**: inline `print_axioms_output`,
  `capture`, `stdout`, `output`; file keys `stdout_path`, `stderr_path`,
  `log_path`, `capture_path`, `print_axioms_path`; lists `logs`,
  `capture_files` (strings or `{path, sha256?}`). `logs[].sha256` is optional
  but verified if present. All capture text is concatenated before parsing,
  so do not include unrelated logs containing `{...}` lines or
  `file:line:col: error` lines; stderr file content is included too.
- **Legacy `pod5-lean-evidence/1`**: active verifier normalizes `modules[]`
  to `files[]` (`source_path`/`path`, `sha256`, `declarations`, module
  `axioms`), takes `lean.version` from top level, sets exit 0 iff every
  module `exit_status`/`exit_code` is int 0, and builds `logs` only from
  module `stdout`/`stderr` entries (dict `{path, sha256?}` or string).
  Top-level `logs`, `lean.command`, and other unknown fields are dropped by
  normalization. Self-test `pod5_legacy_layout_supported` passes both
  verifier and harness; the harness accepts both layouts.
- **Capture validity**: `#print axioms` data must match either
  `'<name>' does not depend on any axioms` or
  `'<name>' depends on axioms: [a, b]` with a non-empty bracket list, no
  bracket/newline in tokens, no conflicting duplicates. `sorryAx`,
  `Lean.ofReduceBool`, etc. fail the allowed-set check. Capture must include
  a result for every declared name and match fresh replay.
- **Static policy** (shared verifier): forbidden tokens (word-boundary, outside
  comments/strings) include `sorry`, `admit`, `sorryAx`, `axiom`, `unsafe`,
  `partial`, `native_decide`, `bv_decide`, `ofReduceBool`, `ofReduceNat`,
  `implemented_by`, `extern`, `macro`, `syntax`, `elab`, `run_cmd`, `run_tac`,
  `#eval`, `set_option debug.*`, … (full list in `--schema`). Imports must
  match `Init` or `Init.<ident>`. `decide` is not forbidden, is checked by the
  kernel, and in our tiny fixture produced no axioms under `--trust=0`.

## 3. Harness — `lean_replay_harness.py` (v1.0.0, standalone stdlib)

Run from the campaign root:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_audit/agents/qd-p6-w16/lean_replay_harness.py \
  --manifest runs/round1/pod5_lean/agents/<agent>/manifest.json \
  --log-dir runs/round1/pod6_audit/agents/qd-p6-w16/sync_logs \
  --json-out runs/round1/pod6_audit/agents/qd-p6-w16/outputs/sync_replay_report.json
```

- Accepts `--manifest PATH` (repeatable), `--scan-dir DIR` (repeatable;
  sorted deterministic walk, only recognized Lean manifests picked up, strict
  JSON parse errors recorded), `--json-out`, `--log-dir`, `--timeout SECONDS`
  (default `0` = no timeout, matching verifier; a timeout is recorded as an
  operational failure `replay_timeout`, never as certificate evidence),
  `--no-verifier`, `--verifier PATH`, `--lean-bin PATH` (candidate must still
  match all pin facts), `--version`. Exit 0 iff every manifest (and every scan
  dir) passes; 1 on any failure; 2 on CLI/IO usage errors.
- Default mode runs **both** (a) its own independent implementation of the
  canonical fresh replay + `Init` baseline check + axiom/claims checks and
  (b) the shared verifier with `--manifest ... --rerun-lean` per manifest as a
  cross-check. The report includes the verifier's failed checks, parsed
  axioms, capture sources, replay binary and pinned sha; a manifest's `ok`
  requires both paths to pass and `cross_check.parsed_axioms_match`.
  `--no-verifier` gives own-replay-only results (no static scan / provenance /
  capture checks); keep the default for audit.
- Output is one sorted-key JSON document with **no timestamps or elapsed
  fields**: pinned binary identity/requirement and rejected candidates,
  config, discovery counts, scan errors, per-manifest checks (full list),
  per-file `resolved_path`/sha/replay exit code/stdout+stderr sha256/bytes/
  parsed axioms/problems/baseline result, per-declaration
  `{axioms, allowed, claimed, claimed_matches}`, verifier cross-check summary,
  and summary counts. Fresh replay writes only to a fresh
  `TemporaryDirectory` (honours `TMPDIR`) and deletes it; optional logs go
  under `--log-dir/<manifest_sha16>_<claim_slug>/`.
- Independent pin enforcement: sha256 `1b370c...6554`, githash
  `f3b06c...580c`, short-version `4.32.2`; the elan proxy is explicitly
  rejected with reasons. No arbitrary resource cap: default no timeout.

### Tiny fixture and current results

`fixtures/tiny/TinyReplay.lean` (sha256
`65d88e09131970e444787461e430e0fa6b956cae95d4f9e89c77685cd3672c7c`) imports
only `Init`, declares `QdP6W16.{one_eq_one, true_intro, propext_demo, em_demo,
decide_demo}`, and ends with five `#print axioms` lines. Fresh replay returns:

| declaration | axioms |
|---|---|
| `QdP6W16.one_eq_one` | `[]` |
| `QdP6W16.true_intro` | `[]` |
| `QdP6W16.propext_demo` | `["propext"]` |
| `QdP6W16.em_demo` | `["Classical.choice", "Quot.sound", "propext"]` |
| `QdP6W16.decide_demo` | `[]` |

`fixtures/tiny/manifest.json` (canonical `lean_module`, with captured JSONL
stdout) passes the shared verifier with `--rerun-lean` (exit 0, status
`verified`, 40/40 checks, `capture_sources` = captured JSONL + empty stderr,
replay binary = direct pinned toolchain) and the harness (exit 0, ok true,
all five declarations allowed/claimed-matching, baseline names all unknown in
`Init`). Raw outputs: `outputs/verifier_tiny_rerun_report.json`,
`outputs/harness_tiny_report.json`, `outputs/probe_stdout.jsonl`,
`outputs/replay_logs/...`.

## 4. Self-tests — `selftest_harness.py` (12/12 PASS, deterministic)

Run (takes ~90 s because each case really invokes pinned Lean):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_audit/agents/qd-p6-w16/selftest_harness.py
```

Fixtures are created under this agent's `tmp/selftest_work/` (fixed path so
reports are byte-stable) and removed afterwards. The script also saved the
shared verifier's baseline `--selftest` (64/64 PASS) to
`outputs/verifier_selftest_baseline.json`.

| # | test | result |
|---:|---|---|
| 1 | `positive_canonical_manifest` — harness + verifier static + rerun; own-only mode; pin identity; baseline all unknown; repeat-run determinism | PASS |
| 2 | `stale_capture_detected_only_by_fresh_replay` — capture falsely says `em_demo` depends only on `[propext]` and manifest claims the same: verifier **static-only exits 0**, `--rerun-lean` exits 1 with `capture.parsed_matches_replay` + `axioms.claimed_matches.QdP6W16.em_demo`; harness replays true full footprint and rejects | PASS |
| 3 | `missing_capture_rejected_even_with_fresh_replay` — no capture fields/files: verifier rerun still rejects `capture.print_axioms_parsed` although all declarations replayed; harness exit 1 | PASS |
| 4 | `forbidden_sorry_rejected` — `sorry` source + `sorryAx` capture: verifier fails `static_no_forbidden_tokens`, `replay.file[0].no_problems`, `axioms.allowed...`; harness flags `replay_sorry_warning` and not-allowed | PASS |
| 5 | `manifest_command_is_ignored_by_active_rerun` — manifest `lean.command = ["/bin/false", ...]`: verifier `--rerun-lean` still exits 0 and replays with pinned binary; no `rerun_command` detail; harness passes | PASS |
| 6 | `ancestor_relative_path_resolution_within_8` — manifest 2 dirs below a root, source/log referenced by ancestor-relative path; resolves and both pass | PASS |
| 7 | `path_resolution_exact_8_ancestor_bound` — same layout deeper than 8 ancestors: both reject with `file[0].exists` | PASS |
| 8 | `manifest_nonzero_exit_metadata_rejected` — recorded `lean.exit_code=1` fails `lean.exit_code_zero` in both even though replay exits 0 | PASS |
| 9 | `pod5_legacy_layout_supported` — `schema: pod5-lean-evidence/1` module manifest passes verifier (42 checks) and harness (`style` recorded) | PASS |
| 10 | `scan_dir_discovers_only_lean_manifests` — scan dir with one good manifest, one non-Lean JSON, one malformed JSON: 1 candidate, parse error recorded, harness exit 0 | PASS |
| 11 | `scan_dir_without_lean_manifest_is_scan_error` — only non-Lean JSON: exit 1, one scan error, zero manifests | PASS |
| 12 | `timeout_is_operational_failure` — `--timeout 0.000001 --no-verifier`: exit 1, `replay_timeout` problem, `timed_out: true`; default remains no timeout | PASS |

Determinism: two complete self-test runs produced byte-identical
`outputs/selftest_report.json`, identical stdout, and all 24 captured raw
output files matched (see `outputs/determinism.txt`,
`outputs/selftest_captured_outputs.sha256`). Positive harness stdout sha256
`be257f4d...3ad55`; positive verifier rerun stdout sha256 `c656140e...5693a`.
Raw per-case harness/verifier JSON captures live under `outputs/selftest/`.

## 5. Verifier assumptions and pitfalls (for SYNC_01/02)

1. **Use `--rerun-lean` (or the harness) on every Lean manifest.** Static-only
   verification accepts a stale/forged capture if it agrees with stated
   `axioms`; self-test 2 proves static exit 0 vs rerun exit 1. Conversely,
   fresh replay alone is not enough: missing capture still fails.
2. **`lean.command` is not run.** Active replay synthesizes its own canonical
   command; CLI help/schema and dead `_verify_lean_legacy` are misleading.
   This prevents command injection, but a manifest's recorded command is not
   evidence and is not validated. Harness reproduces the canonical path.
3. **Pinned binary is discovered, not strongly verified, by the verifier.**
   Only `--short-version == 4.32.2` is tested; recorded sha256/githash are not
   enforced. `/opt/homebrew/bin/lean` is a cwd-dependent elan proxy resolving
   4.37.1 outside the repo. Check `details.replay.identity.sha256 ==
   1b370c...6554` (or use harness strict pinning). Current runs use the direct
   toolchain binary and pass that check.
4. **Path resolution has an 8-ancestor silent fallback.** Relative paths are
   manifest-dir-relative first, then ancestors up to 8; a same-named file in
   the manifest dir shadows the intended ancestor file. Absolute paths work
   but are non-portable. Prefer source next to manifest or a unique path
   relative to manifest dir. Missing the 9th ancestor fails.
5. **Capture paths must exist and stay clean.** All listed capture files and
   inline text are concatenated; missing file fails `capture.exists.*`,
   `stderr_path` content is parsed too, JSONL lines must be valid JSON objects
   with `data`/`severity`, and any error/sorry/malformed/conflicting duplicate
   fails `capture.axiom_diagnostics_clean`. Keep capture to `#print axioms`
   output (JSONL or plain) and keep stderr empty.
6. **No timeout anywhere in the verifier.** `subprocess.run` for replay and
   baseline has no timeout; a very expensive kernel reduction or hang blocks
   the audit. Harness default is also no timeout; optional `--timeout` is an
   operational failure marker only. Do not treat a timeout as mathematical
   refutation; do not silently cap work.
7. **Baseline `Init` process exits nonzero on success.** Unknown declarations
   are expected errors; the verifier does not require baseline exit 0. It only
   rejects names that resolve in `Init`, plus nonempty stderr / JSON/parse
   problems / unexpected line shapes. Declared names must be novel, safe
   identifiers (`^[\w][\w'.]*$`).
8. **Each file is replayed alone in a fresh temp dir.** No sibling/local
   imports (`Init*` only anyway); no olean search path. Multi-file modules
   must make each file self-contained. Declaration names duplicated across
   files are merged with later-file overwrite in `replay_parsed`; keep names
   unique.
9. **`axioms` keys outside `files[].declarations` are an edge trap.** They
   join `declared`; if the first file's declaration list is nonempty they are
   never replayed and `replay.all_declarations_printed` fails. If the first
   file's list is empty, all extras are appended to the first file only.
   Always list every declaration in its own file's `declarations`.
10. **Capture may contain extra declaration names not in `declared`.** The
    allowed/claimed loops only iterate `declared`; extra capture-only names
    are not checked against allowed axioms. With `--rerun-lean`, effective
    parsed results come from the replay of declared names only. Keep capture
    exactly to declared names and rely on fresh replay + source static scan.
11. **`--trust=0` does not replace the static scan.** `native_decide`,
    `ofReduceBool`, etc. are blocked statically; allowed axioms are strictly
    `{propext, Classical.choice, Quot.sound}`. Kernel `decide` is fine (no
    axioms in this fixture). Comments/strings are blanked before scanning;
    forbidden words are identifier-boundary matched.
12. **Scan authorization is the verifier's job.** `--scan-dir` on Pod-1..5
    paths requires `--authorize-pod-scan` (root hard sync). The harness has
    no such gate and was not run on Pod-1..5; use it only after sync or on
    Pod-6-owned manifests. A scan dir with zero recognized Lean manifests is
    an error in both tools.
13. **Deterministic reports require a fixed invocation cwd.** Display paths
    are relative to cwd and resolved absolute paths appear in the harness
    report; run from the campaign root. No timestamps/elapsed values are
    recorded by either tool. Lean JSON output includes only basenames and
    positions, so fresh replay stdout hashes are stable.
14. **`logs[].sha256` is optional; absent or stale capture isn't automatically
    detected without rerun.** Add sha256 in `logs` entries for extra
    tamper-evidence; capture file hashes are checked only when supplied.

## 6. Artifacts (all paths relative to this directory)

| path | sha256 / role |
|---|---|
| `lean_replay_harness.py` | `fe8c900d37c497115856204222cdd965ec922cbad9240f0662eee712db8eaac7` — harness v1.0.0 |
| `selftest_harness.py` | `2b87591baf6848355fa280d170932027e7de5f77038b4a9ed0b350ed34759f2a` — 12-case deterministic self-test |
| `fixtures/tiny/TinyReplay.lean` | `65d88e09131970e444787461e430e0fa6b956cae95d4f9e89c77685cd3672c7c` — tiny module with 5 `#print axioms` |
| `fixtures/tiny/manifest.json` | `33a048538e2b86e23f6f55d5ae365e51498b914074c282bdff6152be8ae59871` — canonical tiny manifest |
| `fixtures/tiny/captured_stdout.jsonl` | `2c385a883a216e5fae8c05fa1ca85e389e8d3ea69b7f85d263f0b13e25cdca31` — captured Lean JSONL |
| `outputs/harness_tiny_report.json` | `3f213ec6fb06764b163bf11a68578ccc8572f1ab39738cbca68ed5c12dc0db28` — harness fresh replay report |
| `outputs/verifier_tiny_rerun_report.json` | `32ecb055c29259d7a77597685cc1f1de83459c8f93fc40eda2c238af68ec5caa` — shared verifier `--rerun-lean` report (40 checks) |
| `outputs/selftest_report.json` | `4d28f620c3537833ade2df4b0743f49ebf48a0b289a12e5bd1a832951bf92816` — 12/12 PASS summary (byte-identical on repeat) |
| `outputs/verifier_selftest_baseline.json` | `cb8fc0e981df70cabf7cd4fb0730bea8ec18dc5e14cc71a75c565622e79f21f0` — shared verifier selftest 64/64 |
| `outputs/lean_binary_probe.json` | `37b347a3eb09a0522d0e811c3f257ab6533743f9b9e44cfb19123789150215cf` — direct binary vs elan proxy evidence |
| `outputs/determinism.txt` | `ab8da8fb926f75a2b2e6c615aae6ba312ef0035ea8cab2dde8fcaeae2837ec36` — repeat-run hashes |
| `outputs/replay_logs/...` | fresh replay stdout/stderr, baseline stdout/stderr, verifier stdout for tiny fixture |
| `outputs/selftest/...` | 24 raw per-case harness/verifier JSON reports + stderr captures; hashes in `outputs/selftest_captured_outputs.sha256` |
| `outputs/probe_stdout.jsonl`, `outputs/probe_stderr.txt` | initial raw pinned Lean `--json --trust=0` probe |

Reproduce the tiny fixture report and self-tests:

```bash
CAMP="research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
W="$CAMP/runs/round1/pod6_audit/agents/qd-p6-w16"
cd "$CAMP"
mkdir -p "$W/tmp"
TMPDIR="$W/tmp" CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$W/lean_replay_harness.py" --manifest "$W/fixtures/tiny/manifest.json" \
  --json-out "$W/outputs/harness_tiny_report.json" \
  --log-dir "$W/outputs/replay_logs" > /dev/null
TMPDIR="$W/tmp" CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$W/selftest_harness.py"
```

(The harness creates/deletes its own fresh replay temp dirs under `TMPDIR`;
the self-test cleans its fixture tree. `tmp/` may be removed when done.)

# w16 — Capturing Lean 4.32.2 kernel `#print axioms` for Pod-5 standalone modules

**Agent:** `lq-p6-w16` (Pod 6 verifier, direct worker)
**Date:** 2026-12-20/21 (America/New_York)
**Scope:** read-only inspection of repo scripts/docs; all writes only under
`runs/round1/pod6_verifier/agents/lq-p6-w16/`.

## 1. Lean toolchain in this environment

| Item | Value |
|---|---|
| `which lean` | `/opt/homebrew/bin/lean` → elan 4.2.4 shim (`../Cellar/elan-init/4.2.4/bin/lean`), sha256 `110ee179...` (shim, not Lean itself) |
| elan default outside repo | `stable` resolves to `leanprover/lean4:v4.37.1` — **not 4.32.2** |
| Repo pin | `lean-toolchain` = `leanprover/lean4:v4.32.2`; elan proxy inside the repo cwd reports 4.32.2 |
| Installed toolchains | `~/.elan/toolchains/{leanprover--lean4---v4.32.1, ---v4.32.2, ---v4.37.1}` |
| **Pinned standalone binary** | `/Users/casey.allard/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean` |
| Pinned binary sha256 | `1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554` |
| `--version` | `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)` |
| `--short-version` / `--githash` | `4.32.2` / `f3b06c705e6c85f5314019d5d3baab0fec5b580c` |
| `--print-prefix` / `--print-libdir` | `~/.elan/toolchains/leanprover--lean4---v4.32.2` / `.../lib/lean` |
| `lake` | `~/.elan/toolchains/.../bin/lake` (sha256 `58261a1a...`, Lake 5.0.0-src, Lean 4.32.2); repo has **no `.lake/`** directory, standalone compiles do not need lake |
| `$HOME/.elan/bin` | does **not** exist in this checkout; `scripts/verify_axioms.sh`'s `export PATH="$HOME/.elan/bin:$PATH"` is therefore a no-op, but it runs `lake env lean` from inside the repo, which resolves via elan's repo pin |

**Safe invocation rule.** Never rely on bare `lean` from a non-repo cwd (it
silently runs 4.37.1). Either call the explicit toolchain binary above or use
`ELAN_TOOLCHAIN=leanprover/lean4:v4.32.2 /opt/homebrew/bin/lean`. The w16
scripts use the explicit binary (default `~/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`),
verify `--short-version`/`--githash`/sha256, remove `LEAN_PATH`/`ELAN_TOOLCHAIN`
from the child environment, and run in a fresh temp dir.

Tiny `import Init` compile in `/tmp`: default `lean` 0.61 s; `--trust=0` 0.77 s
(+0.16 s); output identical across two different temp dirs (byte-identical).
`--trust=0` is therefore affordable and recommended (replays kernel checks of
Init instead of trusting imported `.olean`s).

## 2. Exact `#print axioms` output format (Lean 4.32.2, Init only)

All Lean messages (information, warnings, **and errors**) are written to
**stdout**; stderr was empty in every probe, including failing files.

Plain mode (no `--json`), exact strings:

```
'name' does not depend on any axioms\n
'name' depends on axioms: [a, b, c]\n
```

Long axiom lists **wrap across lines** (pretty-printer width; no fixed count).
Observed with 10 custom axioms:

```
't_many' depends on axioms: [ax_alpha,
 ax_beta,
 ax_delta,
 ...
 ax_zeta]
```

Continuation lines start with one space; the list ends with `]` at end of a
line. Declaration names are single-quoted; namespaces use dots; names needing
quoting print with guillemets, e.g. `'Long.Namespace.«weird name»'`; primed names
print as `'foo'' does not depend on any axioms` (name `foo'` plus closing
quote). Axiom lists are comma-separated, order deterministic (looks sorted for
custom axioms; `Classical.em` prints `[propext, Classical.choice, Quot.sound]`).

JSON mode (`lean --json`): one JSON object per line, e.g.

```json
{"caption":"","data":"'thm_uses_em' depends on axioms: [propext, Classical.choice, Quot.sound]","endPos":{"column":6,"line":4},"fileName":"Det.lean","isSilent":false,"keepFullRange":false,"kind":"[anonymous]","pos":{"column":0,"line":4},"severity":"information"}
```

Wrapped lists appear as embedded `\n` escapes inside the `data` string. The
`pos.line` of an information message is the line of the `#print axioms`
command. `severity` is `information` / `warning` / `error`; `sorry` produces
`kind:"hasSorry"`, `severity:"warning"`, `data:"declaration uses \`sorry\`"`.

Exact exit-status/axiom behaviour (probes in `logs/probes/`):

| Source | exit | stdout kernel line |
|---|---:|---|
| `theorem t : True := trivial` | 0 | `'t' does not depend on any axioms` |
| `def` / `inductive` / constructor / `opaque` / `Nat.add` | 0 | does not depend on any axioms |
| `by simp` | 0 | `[propext]` |
| `by omega` | 0 | `[propext, Quot.sound]` |
| `by grind` | 0 | `[propext, Classical.choice, Quot.sound]` |
| `by decide` / `by induction` | 0 | does not depend on any axioms |
| `Classical.em` | 0 | `[propext, Classical.choice, Quot.sound]` |
| `Quot.sound` | 0 | `[Quot.sound]` |
| `funext` | 0 | `[Quot.sound]` |
| `by sorry` / `by admit` | **0** | `depends on axioms: [sorryAx]`, warning on stdout |
| custom `axiom cheat : False` | 0 | `depends on axioms: [cheat]` |
| `by native_decide` | **0** | `depends on axioms: [t_native._native.native_decide.ax_1_1]` (generated name, not `Lean.ofReduceBool` in 4.32.2) |
| `by bv_decide` with `import Init` | 1 | error: must `import Std.Tactic.BVDecide`; then prints `[propext, sorryAx, Quot.sound]` |
| `#print axioms unknown_xyz` | **1** | `error(lean.unknownIdentifier): Unknown constant ...` then later prints still execute |
| syntax error | 1 | `file:line:col: error: ...` |
| `prelude` absent `import Init` | 0 | Init is auto-imported; policy still requires Init-only |

Consequences: exit status 0 is **not** a soundness test (sorry/admit/native_decide
all exit 0); stderr is not a diagnostic channel; errors must be detected from
stdout (`--json` `severity=="error"` or plain `error` locator lines).

## 3. Parse rules for axiom sets

Canonical plain-text message grammar (single logical message):

- `^(?P<name>'.+') does not depend on any axioms$` → `∅`
- `^(?P<name>'.+') depends on axioms: \[(?P<body>.*)\]$` with `re.DOTALL` → split
  `body` on `,\s*`, strip each token; empty token/brackets/newlines inside a
  token is malformed. (Greedy `.+` for the quoted name is needed because valid
  Lean names can contain `'`, e.g. `foo'`; `parse_axiom_data` in
  `scripts/pod5_evidence.py` implements this.)
- JSON mode: parse each stdout line with `json.loads`; require keys
  `severity,data,pos,kind`; parse the **decoded `data` string** with the same
  grammar; classify errors/warnings by `severity`/`kind`, not by text.

Allowed kernel axioms (the only ones permitted):

```
A = { "propext", "Classical.choice", "Quot.sound" }
```

A declaration **passes** iff its parsed set `S ⊆ A` (empty set allowed). It is
**forbidden** iff `S \ A ≠ ∅`. Forbidden names include `sorryAx`, every
generated `*._native.native_decide.ax_*`, any custom `axiom` name, and any
future/other kernel axiom (`Lean.ofReduceBool`, `Lean.ofReduceNat`,
`Lean.trustCompiler`, …) — anything not in `A` fails closed. Declaration
name/set handling: every requested declaration must have a parsed result; a
missing result fails; duplicate results for the same name must agree, otherwise
fail (do not overwrite last/first); malformed/unknown output fails; a parsed
claim differing from the recomputed set fails.

Additional fail-closed conditions (implemented in `scripts/pod5_evidence.py`):

1. Replay exit status must be 0; recorded `exit_status` must equal replay.
2. Replay stderr must be empty; `--json` output must parse as JSON objects.
3. Any `severity=="error"` message fails.
4. Any warning with `kind=="hasSorry"` or text containing `sorry` fails;
   other warnings are recorded and claimed warnings compared.
5. Each appended `#print axioms` line must yield exactly one information
   message at that `pos.line`, with printed name equal to the manifest name.
6. Any *other* axiom message printed by the source is also checked: it must be
   allowed (so an author cannot print a hidden bad theorem).
7. Source imports: only `Init` or `Init.*`; no `prelude`.
8. Static scan (defense-in-depth, after blanking `--` comments, nested `/- -/`
   comments, `"..."`/char/raw strings): forbidden tokens
   `sorry admit sorryAx axiom unsafe partial implemented_by extern csimp
   native_decide bv_decide ofReduceBool ofReduceNat trustCompiler skipKernelTC
   by_elab by_elabq run_cmd run_elab run_meta run_tac run_tacq run_io
   initialize builtin_initialize macro macro_rules syntax elab elab_rules
   declare_syntax_cat simproc addDecl addDeclCore addAndCompile addAsAxiom
   addDeclWithoutChecking mkSorry evalExpr evalConst dbg_trace dbgTrace prelude
   leading_parser trailing_parser`, plus `#eval`, `#eval!`, `#exit`,
   `#guard_msgs`, `#guard_panic`, `#info_trees`, and dangerous options
   (`set_option debug.*`, `compiler.*`, `sat.*`, `bootstrap.*`, `internal.*`,
   `interpreter.*`, `aesop.*`, `warn.sorry`, `trace.profiler.*`). Allowed
   source commands: standard pure Lean declarations (`theorem`, `lemma`, `def`,
   `abbrev`, `opaque`, `inductive`, `structure`, `class`, `instance`, `example`),
   namespaces/sections/opens, pure `#check`/`#print`/`#reduce`, and Lean core
   tactics (`rfl`, `decide`, `simp`, `omega`, `grind`, induction, …).
9. **Declaration provenance:** the verifier appends its own
   `#print axioms <decl>` commands to a temp copy of the source (does not trust
   Pod-5 logs), maps messages by `pos.line`, and separately runs
   `import Init` + `#print axioms <decl>` **without** the source. If a name
   already resolves under Init alone (e.g. `Nat.add`, `Classical.choice`), it
   is not introduced by the source → fail `not_introduced_by_source`.
10. Declaration names are restricted to `^[\w][\w'.]*$` (no whitespace,
    newlines, guillemets, `#`, brackets, comments), so they can be safely
    interpolated into the appended Lean commands; manifests with injection
    strings are rejected structurally.
11. Captures (`stdout`/`stderr`) are content-addressed (`path`, `sha256`,
    `bytes`) and compared byte-for-byte with a fresh canonical replay; recorded
    `lean_command` is descriptive only and is **never** executed (the verifier
    builds its own argv: `[pinned lean, --json, --trust=0, <basename>]`).

Canonical replay (deterministic, byte-identical across temp dirs): copy source
to a fresh temp dir as `<source basename>`, append `\n` + blank line +
`#print axioms <decl>` per declaration, run pinned binary with cwd=tempdir and
sanitized env (`HOME`, `PATH=/usr/bin:/bin`, `TMPDIR`, `LANG/LC_ALL=en_US.UTF-8`;
no `LEAN_PATH`, no `ELAN_TOOLCHAIN`), capture stdout/stderr/exit. If the source
already contains its own `#print axioms` lines, both lines appear; only the
appended line numbers are used for the authoritative result, duplicates must
agree.

## 4. Safe manifest schema and tooling

Schema: `schemas/pod5_manifest.schema.json` (JSON Schema 2020-12, id
`pod5-lean-evidence/1`). One manifest = one module; top-level
`schema, agent, pod:"pod5_lean", lean{toolchain,version,commit,binary,binary_sha256}, modules[]`.
Module entry fields (all required except `warnings`,`notes`):
`module`, `source_path` (campaign-root-relative POSIX, no `..`/absolute),
`sha256` (source file), `imports` (subset of Init/Init.*), `lean_command`
(descriptive argv list containing `--json`, `--trust=0`, basename),
`declarations` (non-empty plain fully-qualified names), `axioms`
(declaration → claimed sorted axiom list), `stdout`/`stderr`
`{path,sha256,bytes}`, `exit_status`. Python verifier additionally enforces
schema semantics that JSON Schema cannot express (keys of `axioms` equal
`declarations`, declared binary sha256 equals actual pinned binary hash
`1b370...`, declarations unique/non-empty, paths under root/optional
`--allow-prefix`). Extra properties are rejected (`additionalProperties:false`).

Scripts:

- `scripts/pod5_evidence.py emit --root <campaign_root> --source <rel>
  --decl <name> [--decl ...] --manifest <rel> --agent <agent>` — runs canonical
  replay, writes captures + manifest, then verifies; exit 0 only if pass
  (`--allow-invalid` writes even when failing, used for negative fixtures).
- `scripts/pod5_evidence.py verify --root <campaign_root> --manifest <rel>
  [--allow-prefix runs/round1/pod5_lean] [--report-out <rel>]` — independent
  re-verification (also `--manifest-dir` for recursive `manifest.json`).
- `scripts/pod5_evidence.py selftest [--report-out PATH]` — parser/static unit
  tests + positive/negative end-to-end fixtures in fresh temp dirs.
- `scripts/build_fixtures.py`, `scripts/check_fixtures.py` — persist and check
  the 10 fixture manifests under `fixtures/generated/`.
- `scripts/probe_shared_verifier.py` — read-only defect reproductions against
  the published shared verifier.

The published `checks/verify_lower_and_quantum.py` uses a
different manifest shape (`manifest_kind:"lean_module"` + `files` + `lean` +
`print_axioms_output`/`stdout_path`). The w16 schema is a stricter alternative;
the lead should either integrate the checks below or adapt the schema.

## 5. Concrete defects in the published shared verifier's Lean capture path

Reproduced by `scripts/probe_shared_verifier.py`; raw output in
`logs/shared_verifier_defect_probe.json`. File checked:
`checks/verify_lower_and_quantum.py` (2160 lines, published 21:12).

| # | Defect (function) | Reproduction / evidence | Impact |
|---|---|---|---|
| D1 | **Primed names misparsed** (`parse_print_axioms`, regex `'([^'\n]+)'`): valid Lean name containing `'` is not matched by quoted branch; unquoted fallback captures an extra prime. | Real Lean 4.32.2: `theorem foo'` prints `'foo'' does not depend on any axioms`; shared parse → `{"foo''": ()}` instead of `{"foo'": ()}`. | Manifest declaring `foo'` fails `axioms.declaration_printed` (false rejection); name `"foo''"` could masquerade. |
| D2 | **`--json` captures with wrapped axiom lists corrupt tokens** (`parse_print_axioms`): raw JSON `data` contains literal `\n` escapes; splitting on `,` then `.strip()` leaves `\n ` inside token names. | Real Lean `--json` on `Many.lean` (10 axioms) parses as `('\\n ax_beta', '\\n ax_delta', ..., 'ax_alpha')`; unit probe `json_wrapped` → `{'t_many': ['\\n ax_beta', '\\n ax_zeta', 'ax_alpha']}`. | `--json` captures (the format w16 recommends for robust line/position mapping) are falsely rejected as disallowed axioms when lists wrap; plain text is fine. |
| D3 | **Duplicate/conflicting results silently resolved; "does not depend" always wins** (`parse_print_axioms` two separate passes, dict assignment; `_AXIOM_NONE_RE` loop runs after depends loop). | Unit probe `'foo' does not depend on any axioms\n'foo' depends on axioms: [sorryAx]` → `{'foo': ()}`; same reversed order → `{'foo': ()}`. End-to-end `verify_lean` accepts this conflicting log as `foo: []` with zero failures. | A logged `sorryAx` can be hidden by an extra clean line; parser is order-dependent and should fail on disagreement, not overwrite. |
| D4 | **Unanchored regex matches quoted axiom-like text inside error messages** (`parse_print_axioms`). | `Fake.lean:1:0: error: expected 'foo' does not depend on any axioms` → `{'foo': ()}`. | Error/diagnostic text can forge a "passing" declaration; message severity is never checked and captures are concatenated stdout+stderr. |
| D5 | **Fabricated captures accepted without rerun; no binding of log to source/declarations** (`verify_lean` default path). | Source `Fake.lean` declares only `bar`; submitted log says `'foo' does not depend on any axioms`; `verify_lean` returns `accepted: True`, zero failed checks. The verifier never appends `#print axioms`, never checks the log was produced from the source, and does not require `foo` to exist. | Any claimed theorem name can be "verified" from a hand-written capture; kernel evidence is not authenticated. |
| D6 | **Init constants accepted as Pod-5 theorems** (`verify_lean` has no provenance/baseline check). | Source `import Init; theorem bar : True := trivial`; manifest declares `Classical.choice`; log `'Classical.choice' depends on axioms: [Classical.choice]`; returns `accepted: True`, zero failures. | Pre-existing/`Classical.choice`/`Nat.add` can be claimed as newly proved declarations; no check that the source introduced the name. |
| D7 | **`--rerun-lean` executes untrusted manifest `lean.command` with inherited env, cwd=base, no binary pin/allowlist; version is only a self-reported substring** (`verify_lean`, lines ~1426-1444). | Manifest command `["/usr/bin/printf", "'foo' does not depend on any axioms\n"]`, source declares only `bar`; `verify_lean(..., rerun_lean=True)` returns `accepted: True`. /opt/homebrew/bin/lean proxy outside repo is 4.37.1 while manifest claims "4.32.2" and passes. | Arbitrary command execution during `--rerun-lean`, plus spoofed output and wrong Lean version accepted; no timeout, no stderr check. |
| D8 | **Static scan blocklist far too small** (`LEAN_FORBIDDEN_TOKENS = ("sorry","admit","axiom","native_decide")`). | `lean_static_scan` returns `[]` for `#eval IO.println "x"`, `set_option debug.skipKernelTC true`, `unsafe def`, `partial def`, `initialize`, `run_cmd pure ()`, `@[implemented_by foo]`. (`#guard_msgs ... by sorry` is caught only because literal `sorry` appears.) | Metaprogramming/eval can print forged axiom lines; `skipKernelTC` can bypass kernel checking; `run_cmd`/`#eval`/`initialize` execute at elaboration; static defense is effectively absent beyond the four tokens. |
| D9 | Self-reported `exit_code`, `version`, `axioms` claims and capture files are accepted without independent recompilation by default; captures are concatenated from all provided fields/files (`stdout_path`, `stderr_path`, inline, logs). | By construction in `verify_lean`; captured `version:"4.32.2"` is a string check only; `exit_code` from manifest. | Everything in a manifest can simply be invented; D5-D8 follow from this. |
| D10 | `parse_print_axioms` accepts `'x' depends on axioms: []` as empty (Lean never emits this), and the unquoted alternative `name depends on axioms: [...]` matches bare text not produced by `#print axioms` in 4.32.2. | Regex inspection; `parse_axiom_data` in w16 rejects bare/unquoted forms by requiring surrounding quotes. | Minor false-accept surface inside free-form logs. |

Also noted (not capture-parsing but policy): shared verifier's selftest Lean
fixtures use `/opt/homebrew/bin/lean` in `lean.command`, which is the elan
4.37.1 proxy when cwd is outside the repo; the `--selftest` doesn't run Lean
unless rerun requested. The shared verifier allows non-`Init` imports (no import
scan at all) and arbitrary declaration names.

### Minimal fix directions

1. Re-run the pinned binary yourself on a temp copy with appended
   `#print axioms <decl>` lines; use `--json` and map each appended line's
   `pos.line` to its declaration. Do not execute manifest `lean.command`.
2. Parse decoded `data` strings (after `json.loads`), with greedy quoted-name
   regex `^'(?P<name>.+)' (does not depend on any axioms|depends on axioms: \[...\])$`
   or explicit startswith/endswith split; handle embedded newlines; reject
   duplicates with different sets; reject empty-list `[]` from depends form.
3. Verify `lean_binary` sha256/commit/version, `--trust=0`, sanitized env.
4. Require every declared name to be introduced by the submitted source
   (baseline `#print axioms` with `import Init` alone must error
   `Unknown constant`); reject unknown/missing prints; require exit 0, empty
   stderr, no error diagnostics, no `hasSorry` warning.
5. Expand static scan to the full blocklist in §3 item 8 (or reuse
   `scripts/verify_axioms.sh` Stage-1 parser policy); require Init-only imports.

## 6. Pass/fail evidence

- **Environment probes:** all saved in `logs/probes/` with raw stdout/stderr.
  Every probe has stderr empty; exit codes as table in §2.
- **`scripts/pod5_evidence.py selftest`:** exit 0, **35/35** tests pass
  (`logs/selftest_report.json`; includes parser, static scan, injection/path
  rejection, and 14 end-to-end Lean fixtures: good passes; sorry, custom axiom,
  native_decide, non-Init import, Init-name claim, hidden axiom, tampered
  capture, claim mismatch all rejected). Python run with
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
  (stderr empty, no `__pycache__`).
- **`scripts/build_fixtures.py` + `scripts/check_fixtures.py`:** exit 0;
  **10/10** persisted fixtures meet expectations (`logs/fixture_verification.json`).
  Good manifest (`fixtures/generated/good/manifest.json`): `W16Good.no_axioms`
  → `[]`, `W16Good.uses_em` → `[Classical.choice, Quot.sound, propext]`,
  `W16Good.uses_quotsound` → `[Quot.sound]`; stdout sha256
  `55d3e6ff...`, stderr sha256 `e3b0c442...` (empty), exit 0.
- **`scripts/probe_shared_verifier.py`:** exit 0; every defect D1-D8 above
  reproduced (`logs/shared_verifier_defect_probe.json`).
- **`scripts/verify_axioms.sh` / `docs/LEAN_VERIFICATION.md`:** read; that script
  is a 4,610-line pure-kernel parser/replay audit for in-repo `ShannonC7/`
  (`Lean.Environment.replay` trustLevel 0) run via `lake env`; it does not
  apply directly to standalone external Pod-5 modules, but its forbidden-token
  policy informed our static blocklist.
- **Artifacts:** no compiled `.olean`/`.ilean`/binaries left in the repo; Lean
  runs were in `TemporaryDirectory`/`/tmp` and cleaned; no `__pycache__`;
  writes confined to this agent directory.

## 7. Files

- `README.md` — summary/index, commands, pass/fail evidence.
- `submission.json` — campaign evidence-contract submission.
- `schemas/pod5_manifest.schema.json` — manifest schema.
- `scripts/pod5_evidence.py` — emitter, independent verifier, selftest.
- `scripts/build_fixtures.py`, `scripts/check_fixtures.py` — fixture pipeline.
- `scripts/probe_shared_verifier.py` — shared-verifier defect reproductions.
- `logs/probes/**` — raw Lean 4.32.2 probe output (tiny, matrix, JSON/wrapping,
  appended prints/baseline, tactics, determinism).
- `logs/selftest_report.json`, `logs/fixture_verification.json`,
  `logs/shared_verifier_defect_probe.json` — machine-readable evidence.
- `fixtures/generated/**` — 10 persisted fixture manifests, sources, captures.

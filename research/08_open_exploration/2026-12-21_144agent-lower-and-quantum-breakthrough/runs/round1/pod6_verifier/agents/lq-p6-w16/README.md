# lq-p6-w16 — Lean 4.32.2 `#print axioms` capture for Pod-5 standalone modules

**Agent:** `lq-p6-w16` · **Pod:** `pod6_verifier` · **Status:** complete
**Full findings:** [`findings/FINDINGS.md`](findings/FINDINGS.md)

## TL;DR

- Pinned binary: `/Users/casey.allard/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`
  (sha256 `1b370cfcbf44e80d1b004ab1b1ab9a4c73951f9f7c242140bcff9bc577576554`),
  `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`.
  Bare `lean` via `/opt/homebrew/bin/lean` is the elan shim and resolves to
  **4.37.1** outside the repo (repo `lean-toolchain` pins 4.32.2). `$HOME/.elan/bin`
  does not exist here. Use the explicit binary (or `ELAN_TOOLCHAIN=...`).
- `#print axioms` prints to **stdout**; stderr is empty even for errors, sorry,
  and warnings. Exact forms:
  - `'name' does not depend on any axioms`
  - `'name' depends on axioms: [a, b, c]` (long lists wrap onto lines starting
    with one space and end with `]`).
  - `--json`: one JSON object per line with `data`, `severity` (`information`/
    `warning`/`error`), `pos.line`, `kind`. Wrapped lists contain literal `\n`
    escapes inside `data`.
- **Exit 0 is not soundness:** `by sorry`, `by admit`, and `by native_decide`
  all exit 0. `sorry` → `[sorryAx]` + stdout warning `declaration uses \`sorry\``;
  `native_decide` → generated axiom like `[t_native._native.native_decide.ax_1_1]`;
  custom `axiom cheat` → `[cheat]`. Errors (unknown constant, syntax) exit 1 and
  print `error...` on stdout. `Classical.em` →
  `[propext, Classical.choice, Quot.sound]`.
- Allowed set is exactly `{propext, Classical.choice, Quot.sound}`; any other
  axiom name (or failure to parse an expected declaration) is forbidden.
- Designed `schemas/pod5_manifest.schema.json` (`pod5-lean-evidence/1`) and a
  working emitter/verifier/selftest: `scripts/pod5_evidence.py`. The verifier
  never executes manifest commands; it re-copies the sha256-checked source into
  a temp dir, appends its own `#print axioms` commands, runs the pinned binary
  with `--json --trust=0` in a sanitized env, maps messages by appended
  `pos.line`, checks forbidden axioms, provenance against `import Init` alone,
  static blocklist, Init-only imports, and capture hashes/bytes.
- **Shared verifier defects reproduced** (read-only probe
  `scripts/probe_shared_verifier.py`, output
  `logs/shared_verifier_defect_probe.json`): primed declaration names misparsed
  (`foo'` → key `foo''`); `--json` wrapped lists corrupt axiom tokens with
  literal `\n`; conflicting duplicate lines resolve to empty ("does not depend"
  always overwrites); unanchored regex matches quoted text inside error
  messages; fabricated captures for undeclared names accepted (`accepted: True`);
  Init constants such as `Classical.choice` accepted as source theorems;
  `--rerun-lean` executes manifest-supplied arbitrary argv (`/usr/bin/printf`
  accepted); static scan only blocks 4 tokens and misses `#eval`,
  `set_option debug.skipKernelTC true`, `unsafe`, `partial`, `initialize`,
  `run_cmd`, `@[implemented_by]`.

## Files

| Path | Contents |
|---|---|
| `findings/FINDINGS.md` | full environment, exact formats, regex/parse rules, forbidden policy, manifest schema, defects, evidence |
| `submission.json` | campaign evidence-contract submission |
| `schemas/pod5_manifest.schema.json` | JSON Schema for Pod-5 manifest (source path, sha256, lean_command, declarations, axioms, stdout/stderr, exit_status) |
| `scripts/pod5_evidence.py` | `emit` / `verify` / `selftest` (standalone, stdlib only, pinned Lean) |
| `scripts/build_fixtures.py` | writes `fixtures/generated/**` (10 fixtures) |
| `scripts/check_fixtures.py` | independently verifies the 10 fixtures vs `EXPECTED.json` |
| `scripts/probe_shared_verifier.py` | read-only reproductions of shared-verifier defects |
| `logs/probes/**` | raw Lean 4.32.2 probe sources/outputs (tiny, axiom matrix, JSON/wrapping, baseline, tactics, determinism) |
| `logs/selftest_report.json` | 35/35 selftest results (exit 0) |
| `logs/fixture_verification.json` | 10/10 fixture results (exit 0) |
| `logs/shared_verifier_defect_probe.json` | shared-verifier defect reproductions |
| `fixtures/generated/**` | 10 fixture sources, manifests, stdout/stderr captures |

## Commands run (locked Python, all stderr empty)

```bash
AG=research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w16
PY='CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error'

# 1. tiny Init-only Lean 4.32.2 compile in /tmp -> exit 0, stdout:
#    'w16_true' does not depend on any axioms, stderr empty
"$HOME/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean" Tiny.lean

# 2. parser + static + end-to-end selftest -> exit 0, 35/35 PASS
env CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$AG/scripts/pod5_evidence.py" selftest --report-out "$AG/logs/selftest_report.json"

# 3. persisted fixture manifests -> exit 0, 10/10 expectations met
env CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$AG/scripts/build_fixtures.py"
env CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$AG/scripts/check_fixtures.py"

# 4. shared-verifier defect probe -> exit 0, defects D1-D8 reproduced
env CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$AG/scripts/probe_shared_verifier.py" > "$AG/logs/shared_verifier_defect_probe.json"
```

`emit`/`verify` usage for Pod-5 artifacts:

```bash
env CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$AG/scripts/pod5_evidence.py" emit --root "$PWD" --agent <pod5-agent> \
  --source runs/round1/pod5_lean/agents/<agent>/<Module>.lean \
  --decl <Fully.Qualified.Name> [--decl ...] \
  --manifest runs/round1/pod5_lean/agents/<agent>/manifest.json
env CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  "$AG/scripts/pod5_evidence.py" verify --root "$PWD" --allow-prefix runs/round1/pod5_lean \
  --manifest runs/round1/pod5_lean/agents/<agent>/manifest.json
```

## Pass/fail evidence

- Selftest: **35/35 PASS**, exit 0 (`logs/selftest_report.json`).
- Fixtures: **10/10** as expected, exit 0 (`logs/fixture_verification.json`):
  pass `good`, `good_duplicate_print`, `good_open_namespace`; reject
  `bad_sorry` (sorryAx + warning + token), `bad_axiom` (cheat + token),
  `bad_native_decide` (`bad._native.native_decide.ax_1_1` + token),
  `bad_import` (non-Init import), `bad_init_name` (`Nat.add` not introduced by
  source), `bad_hidden_axiom` (unused custom axiom caught statically),
  `bad_capture` (tampered stdout hash/bytes/content).
- Shared-verifier defects: every reproduction in
  `logs/shared_verifier_defect_probe.json` shows the acceptance/parse outcomes
  listed above.
- Hygiene: no `__pycache__`, `.pyc`, `.olean`, `.ilean`, or compiled binaries
  under this agent dir; all Lean temp runs cleaned; no edits outside this dir.

## Blockers

None for w16. Integration note: the shared `checks/verify_lower_and_quantum.py`
Lean path should be patched per `findings/FINDINGS.md` §5 before trusting
Pod-5 evidence; until then use `scripts/pod5_evidence.py verify` (or the
patched logic) for kernel `#print axioms` acceptance.

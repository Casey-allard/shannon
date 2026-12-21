# p5_w22 — Automated Lean 4.32.2 Zero-`sorry` & `#print axioms` Audit

This directory provides a standalone, fail-closed Python audit script for `runs/round1/pod5_lean/staging/` (no modifications to `staging/` or any protected repository path).

## Files

- `audit_lean_staging.py` — Three-layer Lean 4.32.2 auditor (also supports `--self-test`, `--skip-snapshot-compile`, and `--strict-all`).
- `audit_report.json` — Full machine-readable report for all 80 `.lean` files under `runs/round1/pod5_lean/staging/` (SHA-256 hashes, static scan, compiler output, `#print axioms` audit, and `.olean` kernel-environment BFS).
- `self_test_report.json` — Synthetic 10-fixture self-test proving clean files (including comment/string mentions of `sorry`/`admit`/`axiom ` and prime-suffixed theorem names like `t_prime'`) pass while every forbidden construct is rejected.
- `submission.json` — Tournament contract metadata (`is_candidate: false`, `gate_passed: false`).

## Verification Architecture

1. **Layer 1 (Static Lexer-Aware Scan):** Strips nested `/- ... -/` block comments, `-- ...` line comments, string literals, and non-identifier char literals (keeping identifier primes like `f'` intact and preserving line numbers). Rejects `sorry`, `sorryAx`, `admit`, `admitGoal`, `axiom `, bare `axiom`, `native_decide`, `ofReduceBool`, `ofReduceNat`, `unsafe`, `partial`, `implemented_by`, `extern`, `init_quot`, `trustCompiler`, `skipKernelTC`, `unsafeCast`, `lcProof`, spoofed `_unsafe_rec`, and Lean metaprogramming/sorry-synthesis escapes.
2. **Layer 2 (Unmodified `lean` Compile & `#print axioms` Check):** Resolves the `elan` shim to the pinned Lean 4.32.2 toolchain binary (`commit f3b06c705e6c85f5314019d5d3baab0fec5b580c`) so `cwd` changes never silently switch Lean versions. Captures exit code, errors, warnings (rejecting ``uses `sorry` ``), and every `#print axioms` block (including multi-line wrapped lists and prime-suffixed theorem names). Allows only `{propext, Classical.choice, Quot.sound}`.
3. **Layer 3 (Full `.olean` Kernel Environment BFS):** For every standalone pure-Lean module that compiles to a temporary `.olean`, loads it into Lean 4.32.2 via `import Lean` + `importModules`, audits every constant declared in that module (`axiomInfo`, `quotInfo`, `opaqueInfo`, `defnInfo` safety, `._unsafe_rec` linkage to a safe `defnInfo`, theorem references to `._unsafe_rec`), and runs transitive dependency BFS over `type` and `value` from both safe declarations/theorems and all module constants. Temporary `.olean` files are deleted immediately on exit.

## Exact Results

### What is verified (exact Lean 4.32.2 kernel + static audit)
- **Self-test (`self_test_report.json`):** `10/10` passed (`all_passed: true`):
  - `clean_with_comments.lean` → `PASS`
  - `bad_sorry.lean`, `bad_admit.lean`, `bad_custom_axiom.lean`, `bad_private_axiom.lean`, `bad_native_decide.lean`, `bad_partial.lean`, `bad_unsafe.lean`, `bad_disguised_macro_sorry.lean`, `bad_print_axioms_unmarked_custom_axiom.lean` → all `REJECTED` across static, warning/`#print axioms`, and kernel layers.
- **Full staging scan (`audit_report.json`, 136.276s, 80 `.lean` files):**
  - **Standalone pure-Lean (`Init`/core only): `21/21 PASS`**
    - Total kernel constants audited: `6,617`
    - Total theorem constants audited: `4,278`
    - `#print axioms` commands / parsed output blocks: `434 / 434` (`0` disallowed, `0` unmatched)
    - Unique kernel axioms across all 21 modules: `["Classical.choice", "Quot.sound", "propext"]`
    - Comment-only keyword lines cleanly ignored: `31`
    - Note: On an earlier intermediate audit run at `20:16` local time (before the owning worker updated `Bucket26SchurRep.lean`), `Bucket26SchurRep.lean` was accurately `REJECTED` with `compile_failed_rc_1` and `disallowed_print_axioms` (`sorryAx` synthesized in 20/25 `#print axioms` blocks). After that concurrent fix, the final audit run passed `21/21`.
  - **External-import snapshot (`staging/ShannonC7/`, 59 `.lean` files):**
    - Static violations: `0 / 59`
    - Compilation: `0 / 59` (`59/59` `REJECTED_EXTERNAL_IMPORT` because `Mathlib` and `ShannonC7.*` have no local `.lake/` cache in this environment).
    - Because of those 59 non-standalone snapshot files, `summary.overall_all_files_passed` is `false` while `summary.standalone_all_passed` is `true`.

## What is only numerical / not proved / closed-bucket check
- Not a mathematical proof of any bound on `Theta(C_7)` and does not propose a candidate (`is_candidate: false`, `gate_passed: false`).
- None of the auto-rejected obstruction buckets (Buckets 1–28) apply because this is verification tooling.

## Re-run Commands

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w22/audit_lean_staging.py \
  --self-test --out /tmp/p5_w22_selftest.json

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w22/audit_lean_staging.py \
  --out /tmp/p5_w22_audit.json
```

# `r2_p5_w22` — Automated Lean 4.32.2 Zero-Sorry & Kernel-Axiom Auditor

## Summary

[audit_lean_r2.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w22/audit_lean_r2.py) dynamically discovers and audits every `*.lean` file in `runs/round2_agy/pod5_lean/staging/` using Lean `4.32.2` (`/opt/homebrew/bin/lean`) with zero temporary `.olean` artifacts left behind:

1. **Comment/string-stripped source lexical scan** — handles nested `/- ... -/` comments, `-- ...` line comments, and string/char literals; forbids `import`, `sorry`, `admit`, `native_decide`, `decide!`, `axiom`, `unsafe`, `partial`, `extern`, `implemented_by`, `opaque`, `sorryAx`, `ofReduceBool`, `trustCompiler`, `run_cmd`, `run_meta`, and flagged `set_option` directives (`linter`, `warn`, `sorry`, `debug`, `autoImplicit`).
2. **Dependency check** — `lean --deps`, verifying only `Init.olean` / `Init/*.olean` dependencies (0 external/Mathlib deps).
3. **Strict compilation** — `lean -R <dir> --json -t 0 -o <tmp>/<stem>.olean <file>`, enforcing exit code `0`, `0` errors, `0` warnings, `0` stderr output, and checking every emitted `#print axioms` message against `{propext, Classical.choice, Quot.sound}`.
4. **Exhaustive `.olean` kernel-axiom audit** — single batched Lean 4.32.2 `--run` checker calling `importModules #[{ module := modName }] {} (trustLevel := 0)`. Walks **every** constant in `modData.constNames` (including files with zero `#print axioms` directives) via transitive DFS over `type` and `value` expressions (`thmInfo`, `defnInfo`, `opaqueInfo`, and all other `ConstantInfo`). Enforces:
   - `non_init_imports == []`
   - `axiom_decls == []`, `opaque_decls == []`, `extern_decls == []`
   - `user_unsafe_decls == []`, `user_partial_decls == []` (excluding Lean-generated `._unsafe_rec` / `._cstage2` runtime helpers, while verifying `thm_unsafe_deps == []`)
   - `non_std_axioms == []` (all reachable `.axiomInfo` constants in `{propext, Classical.choice, Quot.sound}`)
   - cross-check that every `#print axioms` axiom union is a subset of `.olean` `all_axioms`.
5. **Negative-control self-test (`--self-test`)** — **9/9 PASS** on a temporary deliberate-failure module containing `sorry`, `admit`, `native_decide`, custom `axiom sneakyAxiom`, and an unused-variable warning (confirming Lean 4.32.2's synthetic `bad_native._native.native_decide.ax_1_1` axiom, `sneakyAxiom`, `sorryAx`, and compiler warnings are all caught).

## Latest Audit Results (`2026-12-21T05:47Z` snapshot)

- **Overall:** `18/21` files **PASS**, `3/21` files **FAIL** (`exit_code = 1`)
- **Totals across all 21 files (32,555 lines, 1,530,373 bytes):**
  - Forbidden source hits: `0` | Flagged `set_option`: `0` | External (non-`Init`) deps: `0`
  - Compiler errors: `58` | Warnings: `31`
  - `#print axioms` checks: `429` (`16` non-standard, all from elaboration failures in `Bucket34NeutralFlips.lean` and `Bucket35ConstR.lean`)
  - Compiled `.olean` files audited (19/21): `7,390` constants (`4,454` theorems, `2,609` defs, `46` compiler-generated `._unsafe_rec`), `0` custom axioms, `0` opaque, `0` user unsafe/partial, `0` extern, `0` theorem unsafe deps, `0` non-`Init` imports, `0` non-standard `.olean` axioms; axiom union = `['Classical.choice', 'Quot.sound', 'propext']`.
  - Timing: `422.887s` compile + `55.66s` batched `.olean` check.
  - Note: `BaseV8.lean`, `Bucket29Gamma2.lean`, and `PetbarPinch.lean` contain `0` `#print axioms` directives in source, and all `1,449` of their `.olean` constants (`799` theorems) were verified directly by the `.olean` kernel-axiom checker.

### Epistemic Classification

- **Proved (Lean, strictly passing 0 errors / 0 warnings / 0 non-std axioms — 18 files, 6,711 constants / 4,086 theorems):**
  `AlphaC13Sq39.lean`, `AlphaC9Sq18.lean`, `BaseV8.lean`, `Bucket29Gamma2.lean`, `Bucket30DiagSlice.lean`, `Bucket33Pinching.lean`, `Bucket36PolarRecip.lean`, `Cbar9CoHom.lean`, `HaemersCbar7Exact.lean`, `P6EquivKbar3.lean`, `Paley17SRG.lean`, `PetbarPinch.lean`, `RefuteP2W22.lean`, `RefutePod1c.lean`, `SmallPosetCoHom.lean`, `Species1V8Verifier.lean`, `Species2V8Verifier.lean`, `VarthetaIrrational.lean`.
- **Kernel-clean `.olean` but failed warning gate (1 file, 679 constants / 368 theorems):**
  - `Bucket31S4Gauge.lean` (`sha256=71a642bdda15`): `0` errors, **`13` warnings** (unused `simp` args / unused variable `r`), `0` non-std `#print axioms`, `.olean ok=True` (`all_axioms=['Classical.choice', 'Quot.sound', 'propext']`).
- **Failed compilation (no `.olean` emitted — 2 files, actively edited during tournament):**
  - `Bucket34NeutralFlips.lean` (`sha256=78fbcbfe24ca`): **`56` errors, `18` warnings, `14/23` non-std `#print axioms`** (`sorryAx` / failed `rootedUrsell4_eq_universal` synthesized by elaborator; `0` literal `sorry` in source).
  - `Bucket35ConstR.lean` (`sha256=34b1849f2680`): **`2` errors, `0` warnings, `2/43` non-std `#print axioms`** (`sorryAx` on `root_tight_bracket`, `c7_tight_enclosure`; improved from `66` errors / `6` warnings / `13` non-std in the earlier snapshot `sha256=28acd1009b25`).
- **Exact / numerical / killed:** `0` candidate upper-bound claims (`is_candidate: false`). This directory is pure verification tooling.

## Re-run

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w22/audit_lean_r2.py --self-test
```

Outputs: [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w22/output.json) and [compile_axiom_log.txt](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w22/compile_axiom_log.txt).

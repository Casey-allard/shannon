# `r2_p6_w17` — Independent Lean 4.32.2 Cross-Audit of Pod 5 Round-2 Staging Modules

## Command

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod6_redteam/r2_p6_w17/script.py \
  --jobs 4
```

- Lean toolchain: `/opt/homebrew/bin/lean` — `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`
- Target directory (read-only, untouched): `runs/round2_agy/pod5_lean/staging/` (21 `*.lean` files)
- Runtime: `92.641s` (`--jobs 4`, exit code `0`)
- Structured evidence: [output.json](output.json), runner: [script.py](script.py), metadata: [submission.json](submission.json)

## Evidence Separation

### Proved (Lean kernel via direct compilation & `#print axioms`)
- **21/21** staging modules pass `/opt/homebrew/bin/lean <file>` with exit code `0`, `0` errors, and `0` unsound warnings.
- **2,372/2,372** declared `theorem`/`lemma` declarations (including **163** `private` declarations) resolve in the independent `lean --stdin` `#print axioms` sweep (normalizing Lean's `_private.<mod>.<idx>.` prefix and parsing line-wrapped axiom blocks).
- **633/2,372** theorems depend on **zero** axioms (`does not depend on any axioms`).
- The remaining **1,739/2,372** theorems depend strictly on subsets of the standard Lean 4 kernel axioms `{propext, Classical.choice, Quot.sound}` — **0** `sorryAx`, **0** `Lean.ofReduceBool`, **0** `Lean.trustCompiler`, **0** custom axioms.
- **429/429** inline `#print axioms` commands emitted by the 18 files that include them match the independent sweep with **0 mismatches**.

### Exact Static / Lexical Audit
- **32,816** total lines / **1,543,810** total bytes across 21 standalone files (SHA-256 recorded per file in `output.json`).
- After Lean-aware stripping of `--` line comments, nested `/- ... -/` block comments, and string literals:
  - **0** forbidden code tokens (`sorry`, `admit`, `native_decide`, `decide_native`, `sorryAx`, `ofReduceBool`, `trustCompiler`, `lcProof`, `implemented_by`, `extern`, `csimp`).
  - **0** forbidden keywords/escape hatches (`axiom`, `unsafe`, `partial`, `opaque`, `constant`, `import`, `set_option`, `initialize`, `builtin_initialize`, `elab`, `macro`, `syntax`, `run_cmd`, `run_meta`, `open Lean`).
  - **0** scope-stack warnings (all `namespace`/`section`/`end` blocks balanced).
- All **61** raw unstripped matches for `sorry`/`admit`/`native_decide`/`ofReduceBool`/`trustCompiler`/`axiom` occur solely inside comments/docstrings (header attestations).

### Non-Blocking Observations (Not Failures)
- **3/21 files have `0` inline `#print axioms` commands** (audited here via the independent `lean --stdin` sweep):
  - `BaseV8.lean` (81 theorems, 42 zero-axiom)
  - `Bucket29Gamma2.lean` (158 theorems, 51 zero-axiom)
  - `PetbarPinch.lean` (157 theorems, 46 zero-axiom)
- **14 benign linter warnings** (`0` unsound warnings):
  - `Bucket31S4Gauge.lean`: `13` (12 unused `simp` arguments, 1 unused variable `r`)
  - `Bucket34NeutralFlips.lean`: `1` (1 unused `simp` argument)

### Numerical / Not Checked
- **Not checked by this script:** semantic alignment between Pod 5's prose claims and the formalized Lean theorem statements (this script verifies standalone `Init`-only compilation, absence of proof holes/escape hatches, and exact kernel axiom closure).
- **Candidate status:** `is_candidate: false`, `gate_passed: false` (audit tool only, no $\Theta(C_7)$ upper-bound candidate submitted).

### Killed
- None (0/21 staging modules failed audit).

## Per-File Summary

| File | Lines | Bytes | Priv | Warn | Inline `#print axioms` | Independent Sweep | Zero-Ax | Axioms Used | Time |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| `AlphaC13Sq39.lean` | 1,307 | 56,771 | 0 | 0 | 14/64 | 64/64 | 12 | `Classical.choice`, `Quot.sound`, `propext` | 10.62s |
| `AlphaC9Sq18.lean` | 839 | 38,412 | 4 | 0 | 27/79 | 79/79 | 14 | `Classical.choice`, `Quot.sound`, `propext` | 4.35s |
| `BaseV8.lean` | 1,262 | 50,117 | 6 | 0 | **0**/81 | 81/81 | 42 | `Classical.choice`, `Quot.sound`, `propext` | 3.77s |
| `Bucket29Gamma2.lean` | 2,756 | 138,751 | 17 | 0 | **0**/158 | 158/158 | 51 | `Classical.choice`, `Quot.sound`, `propext` | 5.42s |
| `Bucket30DiagSlice.lean` | 2,370 | 112,569 | 0 | 0 | 17/132 | 132/132 | 17 | `Classical.choice`, `Quot.sound`, `propext` | 3.57s |
| `Bucket31S4Gauge.lean` | 2,784 | 154,102 | 31 | 13 | 12/156 | 156/156 | 29 | `Classical.choice`, `Quot.sound`, `propext` | 30.90s |
| `Bucket33Pinching.lean` | 1,983 | 78,267 | 0 | 0 | 36/173 | 173/173 | 7 | `Classical.choice`, `Quot.sound`, `propext` | 3.08s |
| `Bucket34NeutralFlips.lean` | 2,919 | 150,576 | 16 | 1 | 23/156 | 156/156 | 20 | `Classical.choice`, `Quot.sound`, `propext` | 14.60s |
| `Bucket35ConstR.lean` | 1,811 | 93,607 | 16 | 0 | 43/180 | 180/180 | 88 | `Classical.choice`, `Quot.sound`, `propext` | 3.35s |
| `Bucket36PolarRecip.lean` | 1,026 | 44,188 | 0 | 0 | 35/67 | 67/67 | 27 | `Classical.choice`, `Quot.sound`, `propext` | 1.60s |
| `Cbar9CoHom.lean` | 1,631 | 74,258 | 20 | 0 | 42/109 | 109/109 | 8 | `Classical.choice`, `Quot.sound`, `propext` | 5.58s |
| `HaemersCbar7Exact.lean` | 1,848 | 85,278 | 0 | 0 | 15/130 | 130/130 | 20 | `Classical.choice`, `Quot.sound`, `propext` | 6.57s |
| `P6EquivKbar3.lean` | 914 | 41,787 | 7 | 0 | 15/58 | 58/58 | 19 | `Classical.choice`, `Quot.sound`, `propext` | 10.00s |
| `Paley17SRG.lean` | 725 | 29,133 | 0 | 0 | 18/58 | 58/58 | 8 | `Classical.choice`, `Quot.sound`, `propext` | 2.17s |
| `PetbarPinch.lean` | 1,542 | 77,863 | 3 | 0 | **0**/157 | 157/157 | 46 | `Quot.sound`, `propext` | 15.94s |
| `RefuteP2W22.lean` | 1,321 | 61,944 | 15 | 0 | 25/106 | 106/106 | 18 | `Quot.sound`, `propext` | 10.69s |
| `RefutePod1c.lean` | 1,230 | 58,244 | 11 | 0 | 19/105 | 105/105 | 14 | `Classical.choice`, `Quot.sound`, `propext` | 4.60s |
| `SmallPosetCoHom.lean` | 1,002 | 42,755 | 9 | 0 | 29/44 | 44/44 | 7 | `Classical.choice`, `Quot.sound`, `propext` | 2.00s |
| `Species1V8Verifier.lean` | 1,014 | 42,012 | 0 | 0 | 14/104 | 104/104 | 60 | `Classical.choice`, `Quot.sound`, `propext` | 1.58s |
| `Species2V8Verifier.lean` | 1,209 | 54,574 | 0 | 0 | 24/125 | 125/125 | 85 | `Classical.choice`, `Quot.sound`, `propext` | 6.73s |
| `VarthetaIrrational.lean` | 1,323 | 58,602 | 8 | 0 | 21/130 | 130/130 | 41 | `Classical.choice`, `Quot.sound`, `propext` | 11.78s |

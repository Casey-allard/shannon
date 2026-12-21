# `r2_p5_w01` — Standalone Round-2 `BaseV8.lean` Staging Module

## Summary

Created standalone pure Lean 4.32.2 staging foundation [`../staging/BaseV8.lean`](../staging/BaseV8.lean) (`Init`-only, zero external imports, zero Mathlib, zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms) for Round-2 Pod 5 (Gate v8) formalizations.

## Evidence Breakdown

### Proved (Lean)
- **File:** `runs/round2_agy/pod5_lean/staging/BaseV8.lean`
  - **Lines / Bytes:** `1262` lines, `50117` bytes
  - **SHA-256:** `6e3cfb542c451ba55d3441e5b533999c52e2d9f590aa02be651b4712a5fa9c01`
  - **Compiler:** `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`
  - **Compile check:** exit code `0`, `7.4131 s`, `0` errors, `0` warnings (`compile.log`)
  - **Axiom check:** exit code `0`, `6.2464 s`, `88/88` checked declarations (`75` theorems + `13` co-homomorphism witness defs), `0` missing reports, `0` nonstandard axioms (`axioms.log`)
  - **Axioms used:** `["Classical.choice", "Quot.sound", "propext"]`
  - **Forbidden-token screen (comment-stripped source):** `0` hits across `sorry`, `admit`, `native_decide`, `partial`, `unsafe`, `implemented_by`, `extern`, `axiom`, `import`
- **Core components in `namespace BaseV8`:**
  1. `SimpleGraph V`: `Adj`, `symm`, `loopless`, extensionality, `bot`, `top`, `ofBoolAdj`, `DecidableRel` instances.
  2. Independent sets & cliques: `IsIndepSet`, `IsClique`, `IsIndepList`, decidable `isIndepListBool` (sound & complete), `Nat`-bitmask `isIndepMaskBool` (sound), `maskPopCount`.
  3. Operations: `compl` (`ᶜ`), `strongProd` (`⊠`), `strongProdComm`, `strongProdAssoc`, `strongProd_isIndepSet_prod`, `diag_isIndepSet_strongProd_compl`, `disjointUnion` (`⊕g`), `StrongPowV`, `strongPow`, `strongPowPi`.
  4. Morphisms & co-homomorphisms: `GraphHom` (`→g`), `GraphIso` (`≃g`), `CoHom G H := Gᶜ →g Hᶜ` (`≤g`), reflexivity, composition, `ofIso`, `strongProdMap`, `map_isIndepSet`, `map_isIndepList`, `injective_on_indep`, `inl`/`inr`, decidable `checkBool`/`ofCheckBool`.
  5. Standard Gate v8 graphs: `Kbar`, `K`, `K1`, `K2`, `pathGraph`, `P3`, `P6`, `cycleGraph`, `C4`, `C5`, `C7`, `C9`, `C11`, `C13`, `C7bar`, `C9bar`, `C7barUnionK1`, `Pet`, `Petbar`, `Paley17`.
  6. `13` kernel-verified co-homomorphism witnesses: `P3_coHom_Kbar2`, `C4_coHom_Kbar2`, `P6_coHom_Kbar3`, `Kbar3_coHom_P6`, `P6_coHom_C7`, `C7bar_coHom_C5`, `C9bar_coHom_C7bar`, `K2_coHom_C9bar`, `C7_coHom_C9`, `Kbar4_coHom_Pet`, `Kbar2_coHom_Petbar`, `C7bar_coHom_C7barUnionK1`, `K1_coHom_C7barUnionK1`.
  7. `ExactRat`: setoid-free arbitrary-precision rational arithmetic (`num : Int`, `den : Nat`, `den_pos : 0 < den`) with `equiv` (`≈q`), `le` (`≤q`), `lt` (`<q`), `add`, `sub`, `mul`, `neg`, `inv`, `div`, `abs`, `pow`, `sq`, order/field lemmas, `geSqrt` (`0 ≤ q ∧ m ≤ q²`), `sumList`, `dotList`, `weightSum`, `isValidOnList`, and `prodGe`.

### Exact / Numerical / Killed
- **Exact:** N/A (all arithmetic results are kernel-checked in Lean).
- **Numerical:** N/A.
- **Killed:** N/A (infrastructure staging module, not an upper-bound candidate).

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w01/script.py
```

## Notes
- Not a $\Theta(C_7)$ upper-bound candidate (`is_candidate: false`, `gate_passed: false`).
- Does not touch `ShannonC7/` or any protected path.

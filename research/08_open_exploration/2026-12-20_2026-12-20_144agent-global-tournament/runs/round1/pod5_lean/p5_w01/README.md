# `p5_w01` — Standalone Lean 4.32.2 `Base.lean` Staging Module

- **Pod:** `pod5_lean`
- **Status:** `proved (Lean)` (foundational staging module; **not** a Species 1/2 upper-bound candidate: `is_candidate: false`, `gate_passed: false`)
- **Target module:** [Base.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/Base.lean) (1,108 lines, pure Lean 4.32.2 `Init` only, zero Mathlib/external imports)
- **Compiler:** `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)` at `/opt/homebrew/bin/lean`

## What Is Proved (Lean 4.32.2 Kernel, Zero `sorry`, Zero `native_decide`)

Compiles via `/opt/homebrew/bin/lean staging/Base.lean` with **exit code 0**, empty stdout, empty stderr, in **1.3314 seconds**.

Mirrors the core structures of `ShannonC7/Defs.lean` (read-only reference) in namespace `ShannonC7`:
1. **`SimpleGraph`:** `Adj`, `symm`, `loopless`, extensionality (`@[ext]`), `adj_symm`, `adj_comm`, `not_adj_self`, `irrefl`, `ne_of_adj`, `ne_of_adj_symm`, `bot`, `top`, `ofBoolAdj`.
2. **Morphisms:** `GraphHom`, `GraphIso` (`≃g`) with `refl`, `symm`, `trans`, `injective`, `eq_iff`, `ne_iff`, `isIndepSet_map`, `isClique_map`.
3. **Complement & duality:** `complement`, `complement_adj`, `complement_complement` (classical) and `complement_complement_of_decidable` (constructive), `complement_bot`, `complement_top_of_decidable`, `isIndepSet_complement_iff_isClique` (`_dec`), `isClique_complement_iff_isIndepSet`, `complementCongr`.
4. **Strong product (`⊠`):** `strongProd`, `strongProd_adj`, `eq_or_strongProd_adj` (`_classical`), `instDecidableRelStrongProd`, `strongProdCongr`, `strongProdAssoc`, `strongProdComm`, `isIndepSet_strongProd_prod`, and `isIndepSet_diag_prod_complement` (diagonal witness `{(v, v)}` is independent in `G ⊠ Gᶜ`).
5. **Canonical graphs:** `Kbar`, `K`, `cycleGraph`, `C5`, `C7`, `C7bar` with decidable adjacency instances and complement identities.
6. **Strong powers:** `StrongPowV`, `strongPow`, `strongPowCongr`, `strongPowPi`, `strongPower` (alias), `decEqFinFun`, `decForallFin`, `instDecidableRelStrongPow`, `instDecidableRelStrongPowPi`, and the canonical graph isomorphism `strongPowEquivPi : strongPow G d ≃g strongPowPi G d`.
7. **Independent sets, cliques, and decidable checkers (`Fin n` / `List` / `Bool` / `Nat` bitmask):**
   - `IsIndepSet`, `IsClique`, empty/singleton/monotonicity lemmas.
   - `checkNonAdjFrom`, `checkAdjFrom`, `checkNodup`, `checkIndepList`, `checkIndepNodupList`, `checkCliqueList`, `checkCliqueNodupList` with soundness (and completeness for `checkNonAdjFrom`, `checkIndepList`, `checkNodup`).
   - `maskMem`, `popcountMask`, `checkIndepMask` with `checkIndepMask_sound`.
   - `isSymmBool`, `isLooplessBool` with soundness theorems.
   - `wordClose`, `checkIndepWords` with `wordClose_iff_getElem`, `wordClose_symm`, `checkIndepWords_sound`.
8. **Kernel-checked sanity theorems (`decide`, zero `native_decide`):**
   - `kbar_all_indep_check` (all `m : Nat`).
   - `c5_indep_0_2` (+ `_sound`), `c7_indep_0_2_4` (+ `_sound`), `c7bar_clique_0_2_4` (+ `_sound`), `c7bar_indep_0_1` (+ `_sound`).
   - `c7_mask_0_2_4_indep` (+ `_sound`), `c7_mask_0_2_4_size = 3`, `c5_mask_0_2_indep`, `c5_mask_0_2_size = 2`.
   - Exhaustive bitmask proofs: `c5_alpha_le_two` (32 masks), `c7_alpha_le_three` (128 masks), `c7bar_alpha_le_two` (128 masks).
   - `c7_prod_c7bar_diag_indep` (+ `_sound`), `c7_prod_c7bar_diag_length = 7`.

### Axiom Audit Summary ([axioms.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w01/axioms.log))

- **89/89** declared theorems checked via `#print axioms` (`exit_code = 0`).
- **43** theorems depend on **zero axioms**.
- **6** theorems use `Classical.choice` (`complement_complement`, `eq_or_strongPowPi_adj`, `eq_or_strongProd_adj`, `eq_or_strongProd_adj_classical`, `isIndepSet_complement_iff_isClique`, `strongPowEquivPi_adj_iff`).
- Union of all axioms across all 89 theorems: **`["Classical.choice", "Quot.sound", "propext"]`**.
- **0** unexpected axioms, **0** forbidden code tokens (`import`, `sorry`, `admit`, `native_decide`, `axiom`, `unsafe`, `implemented_by`, `extern`).

## What Is Only Numerical

None. All claims in this module are pure Lean 4.32.2 kernel proofs.

## What Was Killed / Obstruction-Map Check

No candidate upper-bound functional was proposed or killed. This module is pure formalization infrastructure; it does not instantiate any closed relaxation from `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Buckets 1–28. (Note: the closest structural topics are Hilbert/PSD, Haemers rank, degree-2 RLT/Shor, and Terwilliger/Lasserre — Buckets 3, 16, 25, 27 — none of which are claimed or implemented here.)

## Verification Command

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w01/script.py
```

Outputs: [compile.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w01/compile.log), [axioms.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w01/axioms.log), [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w01/output.json).

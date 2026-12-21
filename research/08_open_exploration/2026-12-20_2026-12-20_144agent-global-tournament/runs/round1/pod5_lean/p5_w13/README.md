# `p5_w13` — `exp119` `×3 mod 7` Dual-Subspace Isomorphism (`DualSubspaceMul3.lean`)

**Status:** `proved (Lean)` (standalone pure Lean 4.32.2, `Init` only, zero external imports, zero `sorry`, zero `native_decide`, axioms strictly `[propext]` / `[propext, Quot.sound]`).  
**Candidate status:** Not a Θ(C₇) upper-bound candidate (`is_candidate: false`, `gate_passed: false`).

## Files
- [DualSubspaceMul3.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/DualSubspaceMul3.lean) — 1,388 lines, 157 theorems, 69 definitions.
- [lean_audit.log](lean_audit.log) — Lean 4.32.2 standalone compile (`EXIT_CODE=0`), forbidden-keyword check, and `#print axioms` audit (`AXIOM_EXIT_CODE=0`).
- [script.py](script.py) & [output.json](output.json) — independent Python verification of the `Fin 7` tables, `d=1..3` 1D-subspace censuses, `d=2` counterexample, and numerical `exp119` `Φ₃` evaluation.

## What Is Proved in Lean (`DualSubspaceMul3.lean`)
1. **Exact `Fin 7` bijections & forbidden sets:**
   - `mul3 x = 3 * x` and `mul5 x = 5 * x` are mutual inverses and `Fin 7`-linear automorphisms (`mul5_mul3`, `mul3_mul5`, `mul3_add`, `mul3_sub`, `mul3_neg`, `mul3_smul`).
   - `mul3` bijectively maps `{0, 1, 6} ↔ {0, 3, 4}` (`mul3_mem_B0_iff`, `mul5_mem_C7Closed_iff`) and `C₇` edges `{1, 6} ↔ {3, 4}` (`mul3_mem_step3Edge_iff`, `mul5_mem_C7Edge_iff`).
   - `mul2 x = 2 * x` (inverse `mul4`) bijectively maps `{0, 1, 6} ↔ {0, 2, 5}` and `{1, 6} ↔ {2, 5}` (`mul2_mem_C25Closed_iff`, `mul2_mem_step2Edge_iff`).
   - The full edge set `{2, 3, 4, 5}` of `Cbar_7` is the exact disjoint union `{2, 5} ⊔ {3, 4}` (`cbar7Edge_iff_union`, `step2_step3_disjoint`), and true complement duality holds (`isCbar7Edge_iff_not_c7Closed`, `isC7Edge_iff_not_cbar7Closed`).
2. **Coordinatewise lift to `Vec d := Fin d → Fin 7` (all `d : Nat`):**
   - `mul3Vec` / `mul5Vec` are mutually inverse `Z_7`-linear automorphisms preserving `dot (mul3Vec u) (mul5Vec v) = dot u v` (`dot_mul3_mul5`) and orthogonal complements `orthoComp H`.
   - Exact graph isomorphism `C_7^{⊠ d} ≃ Cay(Z_7, {3, 4})^{⊠ d}` (`mul3Vec_adjStep3Pow_iff`, `mul5Vec_adjC7Pow_iff`), proved equivalent to the standard strong-product relation (`adjC7Pow_iff_strongPow`, `adjStep3Pow_iff_strongPow`, `adjCbar7Pow_iff_strongPow`).
   - Bijection between independent sets of `C_7^{⊠ d}` and `B_0`-avoiding sets (avoiding `B_0 = {0, 3, 4}^d \ {0}`), preserving additive subgroups, `Z_7`-linear subspaces, and `orthoComp` (`dualSubspace_mul3_isomorphism`).
   - Every `Z_7`-linear subspace `H` is setwise invariant under `mul3Vec` and `mul5Vec`, so `Avoids InB0 H ↔ Avoids InC7Diff H ↔ Avoids InC25Diff H`.
   - Every independent set of the full complement `Cbar_7^{⊠ d}` is automatically `B_0`-avoiding (`isIndep_Cbar7Pow_imp_step3Pow`), mapping via `mul5Vec` and `mul4Vec` to independent sets of `C_7^{⊠ d}`.
3. **Exact strictness vs. full `Cbar_7^{⊠ d}` & `exp119` witnesses:**
   - Proved **disproof** of the stronger claim that `×3` identifies `{0, 1, 6}` with the full `Cbar_7` edge/closed-nbhd set: `2 ∈ {2,3,4,5} \ {3,4}` (`cbar7Edge_strict_superset_step3`, `mul3_c7Closed_ne_cbar7Closed`, `mul3_cbar7Edge_ne_step3Edge`).
   - `d = 1`: `S₁ = {0, 1, 2}` is `B_0`-avoiding (`Cay(Z_7,{3,4})`-independent) but contains the `Cbar_7` edge `(0, 2)` (`witnessD1_indep_step3`, `witnessD1_not_indep_cbar7`).
   - `d = 2`: `H₂ = span((1, 2))` is a `Z_7`-linear subspace avoiding `B_0` (independent in `C_7^{⊠ 2}` and `Cay(Z_7,{3,4})^{⊠ 2}`), yet contains the `Cbar_7^{⊠ 2}` edge `(0, 0) ~ (2, 4)` (`subspaceD2_avoids_B0`, `subspaceD2_indep_C7`, `subspaceD2_not_indep_cbar7`).
   - Complete 1D-subspace censuses (`projLinesD2_complete`, `projLinesD3_complete`, `census_D1_counts`, `census_D2_counts`, `census_D3_counts`, `no_line_indep_cbar7_D2`):
     * `d = 1`: `1` total (`0` avoid `B_0`, `0` avoid `{0,1,6}`, `0` indep in `Cbar_7`).
     * `d = 2`: `8` total (`4` avoid `B_0`, `4` avoid `{0,1,6}`, `0` indep in `Cbar_7^{⊠ 2}`).
     * `d = 3`: `57` total (`44` avoid `B_0`, `44` avoid `{0,1,6}`, `8` indep in `Cbar_7^{⊠ 3}`).
   - `exp119` `d = 3` witness `H₃ = span((1, 2, 3))`: independent in full `Cbar_7^{⊠ 3}` (and hence `B_0`-avoiding), with orthogonal complement `K₃ = {u : u₀ + 2u₁ + 3u₂ = 0}` proved to be in explicit bijection with `Fin 7 × Fin 7` (`orthoCompD3Bij`, `orthoCountD3_eq_49`, cardinality `49`).

## What Is Only Numerical
- `script.py` / `output.json` compute `ϑ(C_7)^3 / 49 = 0.7452506789629331` (matching `exp119`'s `Φ_3 = 0.7453`), `Ψ_3 = 0.9315633487036664`, and `max(1_{0,1}^3 * x) = 1.4905013579258662 > 1` (showing `(C3)` kills `x = (ϑ(C_7)^3/49)·1_{K_3}`).

## What Was Corrected / Refuted
- The informal phrasing "`{0, 3, 4}` (edges of `Cbar_7`)" conflates the degree-2 step-3 spanning subgraph `Cay(Z_7, {3, 4}) ≅ C_7` (closed neighborhood `{0, 3, 4}`, `α = 3`) with the full degree-4 complement `Cbar_7 = Cay(Z_7, {2, 3, 4, 5})` (closed neighborhood `{0, 2, 3, 4, 5}`, `α = 2`).
- `Cbar_7` is the edge-disjoint union `Cay(Z_7, {2, 5}) ⊔ Cay(Z_7, {3, 4})`, so full `Cbar_7^{⊠ d}`-independence strictly implies `B_0`-avoidance; the converse fails for subsets at `d = 1` and for `Z_7`-linear subspaces at `d = 2` (4 vs 0) and `d = 3` (44 vs 8).

## Closest Obstruction-Map Buckets
- Buckets **20, 21, 22, 25** (`exp117`, `exp120`, `exp122–123`, `exp126–127`; Target (a) Branch 2B). This module formalizes the exact finite-group algebraic symmetry used in `exp119`; it does not break any closed bucket or prove an all-`d` bound on `Φ_d` or `Θ(C_7)`.

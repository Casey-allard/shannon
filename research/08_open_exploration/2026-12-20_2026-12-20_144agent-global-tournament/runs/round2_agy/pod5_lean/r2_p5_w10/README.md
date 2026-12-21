# `r2_p5_w10` — Exact `Cbar_9 <= Cbar_7` & `K_2 <= Cbar_9` Co-Homomorphisms (Pure Lean 4.32.2)

Standalone, `Init`-only Lean 4.32.2 formalization: [`../staging/Cbar9CoHom.lean`](../staging/Cbar9CoHom.lean).
Zero external imports, zero Mathlib, zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms.

## Proved (Lean 4.32.2, Kernel-Checked)

All 42 `#print axioms` theorems compile cleanly (exit code `0`) using only standard Lean 4 axioms (`propext`, `Classical.choice`, `Quot.sound`). Full compile and axiom log: [`compile_axioms.log`](compile_axioms.log); structured audit: [`output.json`](output.json).

### 1. Explicit Co-Homomorphisms & General Families
- **`K_2 ≤ Cbar_9`:**
  - `K2_le_C9bar`: `[0, 1]` (matching `BaseV8.lean` / Gate v8).
  - `K2_edge_embed_C9bar_02`: `[0, 2]` (simultaneously a co-homomorphism and a graph homomorphism / edge embedding into `Cbar_9`).
  - `K2_isCoHom_all`: universal lemma — every map `f : Fin 2 → Fin n` is a co-homomorphism `K_2 ≤ G` (since `K_2` has no non-edges).
  - `K2_equiv_K1`: `K_2 ≡ K_1`, plus `Kbar1_le_K2`, `Kbar2_le_C9bar` (`[0, 1]`).
  - Strictness: `not_C9bar_le_K2` (`¬ (Cbar_9 ≤ K_2)`).
- **`Cbar_9 ≤ Cbar_7`:**
  - `C9bar_le_C7bar` / `C9_isGraphHom_C7`: `[0, 1, 2, 3, 4, 5, 6, 0, 6]` (matching `BaseV8.lean`).
  - `cycleCompl_le_step`: general `Cbar_{m+2} ≤ Cbar_m` for all `m ≥ 3` (via folding `m ↦ 0, m+1 ↦ m-1`).
  - `C7bar_le_C5` (`[0, 2, 4, 1, 3, 0, 2]`) and `C5bar_iso_C5` (`[0, 2, 4, 1, 3]`).
  - Strictness: `odd_cycle_no_hom_lt` proves no graph homomorphism `C_m → C_n` exists for any odd `3 ≤ m < n` (signed step-lift telescoping mod `n` + parity), yielding `not_C7bar_le_C9bar` and `not_C5bar_le_C7bar`.
- **`C_7 ≤ C_9`:**
  - `C7_le_C9`: `[0, 1, 2, 3, 4, 5, 6]` (matching `BaseV8.lean`).
  - `cycle_le_step`: general `C_m ≤ C_{m+2}` for all `m ≥ 3` via inclusion `i ↦ i` (instantiating `C_5 ≤ C_7`, `C_7 ≤ C_9 ≤ C_11 ≤ C_13`).
  - `Kbar4_le_C9` (`[0, 2, 4, 6]`), pure-`omega` `not_Kbar4_le_C7` (`α(C_7) ≤ 3`), strictness `not_C9_le_C7`, and `not_C7_le_Kbar3` (`ω(C_7) = 2` pigeonhole over 3 fibers).
- **`C_7 ≤ Pet`:**
  - `C7_le_Kbar4` (`[0, 0, 1, 1, 2, 2, 3]`) and `Kbar4_le_Pet` (`[0, 2, 8, 9]`, matching `BaseV8.lean`), yielding `C7_le_Pet` (`[0, 0, 2, 2, 8, 8, 9]`).
  - Distinct 5-vertex-image witness `C7_isCoHom_Pet_5img` (`[0, 0, 2, 2, 8, 6, 9]`).
  - `Kbar2_le_Petbar` (`[0, 1]`), `Pet_triangle_free` (`ω(Pet) ≤ 2`), strictness `not_Pet_le_C7`.
  - `not_exists_injective_C7_coHom_Pet`: proves **no injective co-homomorphism `C_7 ≤ Pet` exists** by classifying all 3-element dominating sets of `Pet` (via 10-bit `petMask` kernel check) as the 10 open neighborhoods `N(v)`, exhibiting an explicit induced `C_6` (`petC6 v`) avoiding `N[v]`, and proving `C_7` has no simple 6-cycle.
- **Remaining Gate v8 monotonicity witnesses:** `P3_le_Kbar2`, `C4_le_Kbar2`, `P6_le_Kbar3`, `Kbar3_le_P6`, `P6_le_C7`, `Kbar2_le_P3`, `Kbar2_le_C4`.

### 2. Exact Complement Dualities
- `Kbar_le_self_prod_compl` & `Kbar_le_compl_prod_self`: general diagonal independent set `v ↦ (v, v)` embedding `Kbar_n ≤ G ⊠ Gᶜ` (and `Kbar_n ≤ Gᶜ ⊠ G`).
- Concrete instances: `Kbar9_le_C9_prod_C9bar`, `Kbar10_le_Pet_prod_Petbar`, `Kbar7_le_C7_prod_C7bar`, `Kbar5_le_C5_prod_C5bar`.

### 3. Abstract Spectral Functional Bundle (Gate v8 Backing)
- `SpectralFunctional` packages `(R, le, mul, ofNat, phi, valid_Kbar, mono_cohom, submult)` without Mathlib `ℝ`.
- `spectral_complement_duality`, `spectral_C9_mul_C9bar_ge_9`, `spectral_Pet_mul_Petbar_ge_10`, `spectral_C7_mul_C7bar_ge_7`, `spectral_C5_mul_C5bar_ge_5`, `spectral_C9_sq_le_sq`, and `spectral_gate_v8_suite` (20-conjunct bundle backing all Gate v8 lower bounds, co-homomorphism monotonicities, `C_9 ⊠ C_9 ≤ C_9^2`, and complement dualities).

## Exact / Numerical / Killed
- **Exact:** Witness discovery & sanity checks performed with pinned Python 3.15 (`script.py` re-runs Lean and audits `#print axioms` + forbidden tokens).
- **Numerical:** None (all claims are pure-kernel Lean 4 theorems).
- **Killed:** None (infrastructure formalization, not a candidate bound). Note: `is_candidate: false`, `gate_passed: false` (this does not modify the certified corridor `3.258840066218353 ≤ Θ(C_7) ≤ 3.3176672073940954`).

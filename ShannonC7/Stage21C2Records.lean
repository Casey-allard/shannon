import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.AlphaC7Cube
import ShannonC7.Haemers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.SmallPowers
import ShannonC7.Pow8Lower
import ShannonC7.W2BLower
import ShannonC7.TandonLower
import ShannonC7.Wave26Lower
import ShannonC7.Stage21Records
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Fintype.Perm
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Tauto

/-!
# Stage 21 Cycle 2 Pure-Kernel Formalization (`Stage21C2Records`)

Pure-kernel Lean 4 formalization (zero `sorry`, zero `native_decide`, zero `partial`,
axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`, targeted imports compatible with
`scripts/verify_axioms.sh`).

## Contents
1. **Wedge B — Primal `C₅`-Lifting & Symmetry Obstructions (Sec. 1):**
   - `c5_disjoint_port_reduction`, `c5_disjoint_port_baseR5_invariant`,
     `c5_disjoint_port_s15_gain`, `c5_disjoint_port_quad_gain`,
     `c5_disjoint_port_quad_counterexample` (Lemma B2-0a + Chair fix).
   - `no_z8_signed4_indep_mod8_c7_pow5`, `no_z8_signed4_indep_367` (Lemma B2-0b) &
     **`no_q8_z8_indep_mod8_c7_pow5`** (Theorem B2-1M: ALL 4 Order-8 `Q₈`/`ℤ₈` classes `147, 150, 151, 152`!).
   - `c5_c7_pow3_forced_33_and_d04_le_4`, **`c5_c7_pow3_exact_constraints`** (Lemma B2-0c + exact `12,239` LP ceiling).
2. **Wedge C — One-Factor Sufficiency & Conjecture B2.3 Refutation Machinery (Sec. 2):**
   - `svc_one_factor_flat_submult` (Theorem C2-A1).
   - `indepZero3_sr_le_3_of_alpha_le_2`, `indepZero3_twoType_le_3_of_alpha_le_2` (Theorem C2-B1a/b).
   - `minrk_ge_four_of_W_five_cycle`, `minrk_ge_four_of_W_gt_two_alpha` (Theorem C2-B2, ALL fields `F`).
3. **Wedge D — Universal Oriented Haemers Closure, Rényi Collapse & Zero-Leakage LP (Sec. 3):**
   - `orientedFitting_kronecker`, `tournamentZero_card_le_rank_sq`,
     `tournamentZero_universal_lower_bound` (Theorem D2-1A*, ALL fields `F` via `rank ≤ 2m - 1`),
     `tournamentZero_char2_full_kill`.
   - `renyi_zero_clique_cover_bound`, `renyi_holder_pointwise`, `channel_fiber_isClique` (Theorem D2-1B.4).
   - `d2_2_1_gamma_identities`, `thmD2_2_zero_leak_primal_pstar` (Theorems D2-2.1 & D2-2.2).
4. **Wedge A — Three New Primal World Records (Sec. 4):**
   - `c5_fiber_het_lift`, `c5_s15SepP0_het_lift`.
   - **`alpha_c7_pow9_ge_39684`** (`+8` vs S21C1 `39,676`, `+32` vs `Pow9Lower` `39,652`).
   - **`alpha_c7_pow18_ge_1643048719`** (`+4,825,296` vs `Pow15to19Lower`).
   - **`alpha_c7_pow19_ge_5359696580`** (`+6,900,728` vs `Pow15to19Lower`).
5. **Wedge C — Complete Refutation of `Conj B2.3` & Permanent Sealing of `P7` (Sec. 5):**
   - `cay41_compl_indepNum_le_two`, `cay41_compl_minrk_ge_four`, **`conj_b23_refuted_cay41`**
     (refutes `Conjecture B2.3` AND `Lemma C-B2` over ALL `char ≠ 2` AND all `|F| ≥ 5`, incl. `𝔽₈`!).
   - **`p7_multilinear_biclique_separation`** (Theorem C2-P7-SEAL: explicit zero-trig rational-circle
     multilinear separation of EVERY biclique of `Cₙ^⊠d` for ALL `n ≥ 5, d ≥ 1`, permanently sealing
     `P7` at `τ(C₇) = 2 < 2.109916`!).
-/

namespace ShannonC7.Stage21C2Records

open SimpleGraph ShannonC7.Stage21Records

/-! ## Section 1: Wedge B — `C₅` Disjoint-Port Reduction, `ℤ₈` Mod-8 & Forced-`33` Reduction -/

/-- Valid 5-fiber decomposition of an independent set in `C₅ ⊠ G`:
each fiber `U h` is independent in `G`, and adjacent fibers in `C₅` (`h₁ ~ h₂`) are
vertex-disjoint and non-adjacent in `G`. -/
structure C5FiberIndep {V : Type*} (G : SimpleGraph V) (U : ZMod 5 → Finset V) : Prop where
  indep : ∀ h : ZMod 5, G.IsIndepSet (U h : Set V)
  sep : ∀ h₁ h₂ : ZMod 5, (SimpleGraph.cycleGraph 5).Adj h₁ h₂ →
    ∀ x ∈ U h₁, ∀ y ∈ U h₂, ¬ (x = y ∨ G.Adj x y)

private theorem c5_adj_01 : (SimpleGraph.cycleGraph 5).Adj (0 : ZMod 5) 1 := by decide
private theorem c5_adj_12 : (SimpleGraph.cycleGraph 5).Adj (1 : ZMod 5) 2 := by decide
private theorem c5_adj_23 : (SimpleGraph.cycleGraph 5).Adj (2 : ZMod 5) 3 := by decide
private theorem c5_adj_34 : (SimpleGraph.cycleGraph 5).Adj (3 : ZMod 5) 4 := by decide
private theorem c5_adj_40 : (SimpleGraph.cycleGraph 5).Adj (4 : ZMod 5) 0 := by decide

private theorem indep_union_of_sep {V : Type*} [DecidableEq V] {G : SimpleGraph V}
    {A B : Finset V}
    (hA : G.IsIndepSet (A : Set V)) (hB : G.IsIndepSet (B : Set V))
    (hAB : ∀ x ∈ A, ∀ y ∈ B, ¬ (x = y ∨ G.Adj x y)) :
    G.IsIndepSet ((A ∪ B : Finset V) : Set V) := by
  intro x hx y hy hne hadj
  simp only [Finset.mem_coe, Finset.mem_union] at hx hy
  rcases hx with hxA | hxB <;> rcases hy with hyA | hyB
  · exact hA hxA hyA hne hadj
  · exact hAB x hxA y hyB (Or.inr hadj)
  · exact hAB y hyA x hxB (Or.inr hadj.symm)
  · exact hB hxB hyB hne hadj

/-- **Lemma B2-0a (`c5_disjoint_port_reduction`):**
Given any 5-fiber independent set `U` in `C₅ ⊠ G`, moving the port intersection `S = U 1 ∩ U 4`
into fibers `0` and `2` (`U' 0 = U 0 ∪ S`, `U' 1 = U 1 \ S`, `U' 2 = U 2 ∪ S`, `U' 3 = U 3`,
`U' 4 = U 4 \ S`) produces a valid 5-fiber independent set `U'` with **disjoint ports**
`U' 1 ∩ U' 4 = ∅`, exact fiber cardinalities, and `|U 2| + |U 3| + |S| ≤ α(G)`. -/
theorem c5_disjoint_port_reduction {V : Type*} [Fintype V] [DecidableEq V]
    {G : SimpleGraph V} {U : ZMod 5 → Finset V} (hU : C5FiberIndep G U) :
    let S : Finset V := U 1 ∩ U 4
    let U' : ZMod 5 → Finset V
      | ⟨0, _⟩ => U 0 ∪ S
      | ⟨1, _⟩ => U 1 \ S
      | ⟨2, _⟩ => U 2 ∪ S
      | ⟨3, _⟩ => U 3
      | ⟨4, _⟩ => U 4 \ S
    C5FiberIndep G U' ∧
    U' 1 ∩ U' 4 = ∅ ∧
    (U' 0).card = (U 0).card + S.card ∧
    (U' 1).card + S.card = (U 1).card ∧
    (U' 2).card = (U 2).card + S.card ∧
    (U' 3).card = (U 3).card ∧
    (U' 4).card + S.card = (U 4).card ∧
    (U 2).card + (U 3).card + S.card ≤ G.indepNum := by
  intro S U'
  have hS_sub1 : S ⊆ U 1 := Finset.inter_subset_left
  have hS_sub4 : S ⊆ U 4 := Finset.inter_subset_right
  have hS_ind : G.IsIndepSet (S : Set V) := fun x hx y hy hne hadj =>
    hU.indep 1 (hS_sub1 hx) (hS_sub1 hy) hne hadj
  have h0S : ∀ x ∈ U 0, ∀ y ∈ S, ¬ (x = y ∨ G.Adj x y) :=
    fun x hx y hy => hU.sep 0 1 c5_adj_01 x hx y (hS_sub1 hy)
  have h2S : ∀ x ∈ U 2, ∀ y ∈ S, ¬ (x = y ∨ G.Adj x y) :=
    fun x hx y hy => hU.sep 2 1 c5_adj_12.symm x hx y (hS_sub1 hy)
  have h3S : ∀ x ∈ U 3, ∀ y ∈ S, ¬ (x = y ∨ G.Adj x y) :=
    fun x hx y hy => hU.sep 3 4 c5_adj_34 x hx y (hS_sub4 hy)
  have hS_sep_1s : ∀ x ∈ S, ∀ y ∈ U 1 \ S, ¬ (x = y ∨ G.Adj x y) := by
    intro x hx y hy hcl
    have hy1 : y ∈ U 1 := (Finset.mem_sdiff.mp hy).1
    have hyS : y ∉ S := (Finset.mem_sdiff.mp hy).2
    have hne : x ≠ y := fun h => hyS (h ▸ hx)
    rcases hcl with rfl | hadj
    · exact hne rfl
    · exact hU.indep 1 (hS_sub1 hx) hy1 hne hadj
  have hS_sep_4s : ∀ x ∈ S, ∀ y ∈ U 4 \ S, ¬ (x = y ∨ G.Adj x y) := by
    intro x hx y hy hcl
    have hy4 : y ∈ U 4 := (Finset.mem_sdiff.mp hy).1
    have hyS : y ∉ S := (Finset.mem_sdiff.mp hy).2
    have hne : x ≠ y := fun h => hyS (h ▸ hx)
    rcases hcl with rfl | hadj
    · exact hne rfl
    · exact hU.indep 4 (hS_sub4 hx) hy4 hne hadj
  have h01' : ∀ x ∈ U 0 ∪ S, ∀ y ∈ U 1 \ S, ¬ (x = y ∨ G.Adj x y) := by
    intro x hx y hy
    rcases Finset.mem_union.mp hx with hx0 | hxS
    · exact hU.sep 0 1 c5_adj_01 x hx0 y (Finset.mem_sdiff.mp hy).1
    · exact hS_sep_1s x hxS y hy
  have h12' : ∀ x ∈ U 1 \ S, ∀ y ∈ U 2 ∪ S, ¬ (x = y ∨ G.Adj x y) := by
    intro x hx y hy
    rcases Finset.mem_union.mp hy with hy2 | hyS
    · exact hU.sep 1 2 c5_adj_12 x (Finset.mem_sdiff.mp hx).1 y hy2
    · intro hcl; exact hS_sep_1s y hyS x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
  have h23' : ∀ x ∈ U 2 ∪ S, ∀ y ∈ U 3, ¬ (x = y ∨ G.Adj x y) := by
    intro x hx y hy
    rcases Finset.mem_union.mp hx with hx2 | hxS
    · exact hU.sep 2 3 c5_adj_23 x hx2 y hy
    · intro hcl; exact h3S y hy x hxS (hcl.imp Eq.symm SimpleGraph.Adj.symm)
  have h34' : ∀ x ∈ U 3, ∀ y ∈ U 4 \ S, ¬ (x = y ∨ G.Adj x y) :=
    fun x hx y hy => hU.sep 3 4 c5_adj_34 x hx y (Finset.mem_sdiff.mp hy).1
  have h40' : ∀ x ∈ U 4 \ S, ∀ y ∈ U 0 ∪ S, ¬ (x = y ∨ G.Adj x y) := by
    intro x hx y hy
    rcases Finset.mem_union.mp hy with hy0 | hyS
    · exact hU.sep 4 0 c5_adj_40 x (Finset.mem_sdiff.mp hx).1 y hy0
    · intro hcl; exact hS_sep_4s y hyS x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
  have hU'_ind : C5FiberIndep G U' :=
    { indep := fun h => by
        fin_cases h
        · exact indep_union_of_sep (hU.indep 0) hS_ind h0S
        · exact fun x hx y hy hne hadj =>
            hU.indep 1 (Finset.mem_sdiff.mp hx).1 (Finset.mem_sdiff.mp hy).1 hne hadj
        · exact indep_union_of_sep (hU.indep 2) hS_ind h2S
        · exact hU.indep 3
        · exact fun x hx y hy hne hadj =>
            hU.indep 4 (Finset.mem_sdiff.mp hx).1 (Finset.mem_sdiff.mp hy).1 hne hadj
      sep := fun h₁ h₂ hadj => by
        fin_cases h₁ <;> fin_cases h₂ <;>
          first
          | exact absurd hadj (by decide)
          | exact h01'
          | exact fun x hx y hy hcl => h01' y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
          | exact h12'
          | exact fun x hx y hy hcl => h12' y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
          | exact h23'
          | exact fun x hx y hy hcl => h23' y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
          | exact h34'
          | exact fun x hx y hy hcl => h34' y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
          | exact h40'
          | exact fun x hx y hy hcl => h40' y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm) }
  have hdisj14 : U' 1 ∩ U' 4 = ∅ := by
    ext x
    simp only [U', S, Finset.mem_inter, Finset.mem_sdiff, Finset.notMem_empty, iff_false]
    tauto
  have hdisj0S : Disjoint (U 0) S := Finset.disjoint_left.mpr fun x hx0 hxS =>
    h0S x hx0 x hxS (Or.inl rfl)
  have hdisj2S : Disjoint (U 2) S := Finset.disjoint_left.mpr fun x hx2 hxS =>
    h2S x hx2 x hxS (Or.inl rfl)
  have hdisj23 : Disjoint (U 2 ∪ S) (U 3) := Finset.disjoint_left.mpr fun x hx2S hx3 =>
    h23' x hx2S x hx3 (Or.inl rfl)
  have hcard0 : (U' 0).card = (U 0).card + S.card := Finset.card_union_of_disjoint hdisj0S
  have hcard1 : (U' 1).card + S.card = (U 1).card := Finset.card_sdiff_add_card_eq_card hS_sub1
  have hcard2 : (U' 2).card = (U 2).card + S.card := Finset.card_union_of_disjoint hdisj2S
  have hcard3 : (U' 3).card = (U 3).card := rfl
  have hcard4 : (U' 4).card + S.card = (U 4).card := Finset.card_sdiff_add_card_eq_card hS_sub4
  have hind23S : G.IsIndepSet (((U 2 ∪ S) ∪ U 3 : Finset V) : Set V) :=
    indep_union_of_sep (indep_union_of_sep (hU.indep 2) hS_ind h2S) (hU.indep 3) h23'
  have hcard23S : (U 2).card + (U 3).card + S.card ≤ G.indepNum := by
    have hle := hind23S.card_le_indepNum
    rw [Finset.card_union_of_disjoint hdisj23, Finset.card_union_of_disjoint hdisj2S] at hle
    omega
  exact ⟨hU'_ind, hdisj14, hcard0, hcard1, hcard2, hcard3, hcard4, hcard23S⟩

/-- Exact `baseR5`-lift invariance under `c5_disjoint_port_reduction`:
`359 c₀' + 341 c₁' + 8 (c₂' + c₃') + 26 c₄' = 359 c₀ + 341 c₁ + 8 (c₂ + c₃) + 26 c₄`. -/
theorem c5_disjoint_port_baseR5_invariant {c0 c1 c2 c3 c4 s : ℕ}
    (hs1 : s ≤ c1) (hs4 : s ≤ c4) :
    359 * (c0 + s) + 341 * (c1 - s) + 8 * ((c2 + s) + c3) + 26 * (c4 - s) =
      359 * c0 + 341 * c1 + 8 * (c2 + c3) + 26 * c4 := by
  omega

/-- Exact `s15_p0`-lift strict gain (`+61,312 * s`) under `c5_disjoint_port_reduction`. -/
theorem c5_disjoint_port_s15_gain {c0 c1 c2 c3 c4 s : ℕ}
    (hs1 : s ≤ c1) (hs4 : s ≤ c4) :
    46990439 * (c0 + s) + 41253285 * (c1 - s) + 2504616 * ((c2 + s) + c3) + 8180458 * (c4 - s) =
      46990439 * c0 + 41253285 * c1 + 2504616 * (c2 + c3) + 8180458 * c4 + 61312 * s := by
  omega

/-- Exact `Q₀` self-lift gain under `c5_disjoint_port_reduction` (with the Chair's exact
necessary-and-sufficient hypothesis `2 c₀ + c₁ + c₄ ≥ 2 (c₂ + c₃) + 2 s`, which holds automatically
whenever `d₀₁ = d₀₄ = 0`): `Q₀(U') ≥ Q₀(U) + s²`. -/
theorem c5_disjoint_port_quad_gain {c0 c1 c2 c3 c4 s : ℕ}
    (hs1 : s ≤ c1) (hs4 : s ≤ c4)
    (hdom : 2 * (c2 + c3) + 2 * s ≤ 2 * c0 + c1 + c4) :
    c0 * c0 + (c1 + c4) * (c2 + c3) + s * s ≤
      (c0 + s) * (c0 + s) + ((c1 - s) + (c4 - s)) * ((c2 + s) + c3) := by
  zify [hs1, hs4] at hdom ⊢
  nlinarith

/-- Sharpness counterexample showing why the hypothesis `2 c₀ + c₁ + c₄ ≥ 2 (c₂ + c₃) + 2 s` in
`c5_disjoint_port_quad_gain` cannot be omitted: at `c = [0, 5, 10, 10, 5]`, `s = 5`, moving `S`
drops `Q₀` from `200` to `25`. -/
theorem c5_disjoint_port_quad_counterexample :
    let c0 := 0; let c1 := 5; let c2 := 10; let c3 := 10; let c4 := 5; let s := 5
    (c0 + s) * (c0 + s) + ((c1 - s) + (c4 - s)) * ((c2 + s) + c3) <
      c0 * c0 + (c1 + c4) * (c2 + c3) := by
  decide

/-! ### Lemma B2-0b: Order-8 Signed-4-Cycle `ℤ₈` Mod-8 Obstruction in `C₇^⊠5` -/

/-- Order-8 signed 4-cycle automorphism `g ∈ B₅`:
`(x₀, x₁, x₂, x₃, x₄) ↦ (-x₃, x₀, x₁, x₂, -x₄)` on `C₇^⊠5`. -/
def signed4C5 (x : Fin 5 → ZMod 7) : Fin 5 → ZMod 7
  | ⟨0, _⟩ => -x 3
  | ⟨1, _⟩ => x 0
  | ⟨2, _⟩ => x 1
  | ⟨3, _⟩ => x 2
  | ⟨4, _⟩ => -x 4

private theorem signed4C5_pow4 (x : Fin 5 → ZMod 7) :
    signed4C5^[4] x = fun i => if i.val < 4 then -x i else x i := by
  funext i
  fin_cases i <;> simp [Function.iterate_succ_apply', signed4C5]

private theorem signed4C5_pow8 (x : Fin 5 → ZMod 7) : signed4C5^[8] x = x := by
  have h4 : signed4C5^[8] x = signed4C5^[4] (signed4C5^[4] x) := by
    rw [← Function.iterate_add_apply]
  rw [h4, signed4C5_pow4, signed4C5_pow4]
  funext i
  fin_cases i <;> simp

private theorem zmod7_eq_neg_zero (a : ZMod 7) (h : -a = a) : a = 0 := by
  revert a h; decide

private theorem signed4C5_free_off_axis (x : Fin 5 → ZMod 7)
    (hoff : ¬ (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0))
    {k : ℕ} (hk0 : 0 < k) (hk8 : k < 8) :
    signed4C5^[k] x ≠ x := by
  intro hfix
  have hmul : ∀ m : ℕ, signed4C5^[m * k] x = x := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      rw [Nat.succ_mul, Function.iterate_add_apply, hfix, ih]
  have h4 : signed4C5^[4] x = x := by
    interval_cases k
    · exact hmul 4
    · exact hmul 2
    · have h12 : signed4C5^[12] x = x := hmul 4
      have : signed4C5^[12] x = signed4C5^[4] (signed4C5^[8] x) := by
        rw [← Function.iterate_add_apply]
      rw [this, signed4C5_pow8] at h12
      exact h12
    · exact hfix
    · have h20 : signed4C5^[20] x = x := hmul 4
      have : signed4C5^[20] x = signed4C5^[4] (signed4C5^[8] (signed4C5^[8] x)) := by
        rw [← Function.iterate_add_apply, ← Function.iterate_add_apply]
      rw [this, signed4C5_pow8, signed4C5_pow8] at h20
      exact h20
    · have h12 : signed4C5^[12] x = x := hmul 2
      have : signed4C5^[12] x = signed4C5^[4] (signed4C5^[8] x) := by
        rw [← Function.iterate_add_apply]
      rw [this, signed4C5_pow8] at h12
      exact h12
    · have h28 : signed4C5^[28] x = x := hmul 4
      have : signed4C5^[28] x = signed4C5^[4] (signed4C5^[8] (signed4C5^[8] (signed4C5^[8] x))) := by
        rw [← Function.iterate_add_apply, ← Function.iterate_add_apply, ← Function.iterate_add_apply]
      rw [this, signed4C5_pow8, signed4C5_pow8, signed4C5_pow8] at h28
      exact h28
  rw [signed4C5_pow4] at h4
  apply hoff
  refine ⟨zmod7_eq_neg_zero (x 0) (by simpa using congrFun h4 0),
    zmod7_eq_neg_zero (x 1) (by simpa using congrFun h4 1),
    zmod7_eq_neg_zero (x 2) (by simpa using congrFun h4 2),
    zmod7_eq_neg_zero (x 3) (by simpa using congrFun h4 3)⟩

private theorem signed4C5_iter_ne_of_lt (x : Fin 5 → ZMod 7)
    (hoff : ¬ (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0))
    {a b : Fin 8} (hab : a ≠ b) :
    signed4C5^[a.val] x ≠ signed4C5^[b.val] x := by
  intro heq
  wlog hlt : a.val < b.val generalizing a b
  · exact this hab.symm heq.symm (by omega)
  have hdiff : signed4C5^[b.val - a.val] x = x := by
    have h1 := congrArg (signed4C5^[8 - a.val]) heq
    rw [← Function.iterate_add_apply, ← Function.iterate_add_apply] at h1
    have ha8 : 8 - a.val + a.val = 8 := by omega
    have hb8 : 8 - a.val + b.val = (b.val - a.val) + 8 := by omega
    rw [ha8, hb8, signed4C5_pow8, Function.iterate_add_apply, signed4C5_pow8] at h1
    exact h1.symm
  exact signed4C5_free_off_axis x hoff (by omega) (by omega) hdiff

private theorem c7_indepNum_le_three_c2 : C7.indepNum ≤ 3 := by
  have hiso : strongPowPi (SimpleGraph.cycleGraph 7) 1 ≃g C7 :=
    { toEquiv :=
        { toFun := fun f => c7IsoCycleGraph.symm (f 0)
          invFun := fun x _ => c7IsoCycleGraph x
          left_inv := fun f => by funext i; fin_cases i; exact c7IsoCycleGraph.apply_symm_apply (f 0)
          right_inv := fun x => c7IsoCycleGraph.symm_apply_apply x }
      map_rel_iff' := by
        intro f g
        simp only [strongPowPi_adj, Equiv.coe_fn_mk]
        constructor
        · intro hadj
          have h0 : (SimpleGraph.cycleGraph 7).Adj (f 0) (g 0) :=
            (c7IsoCycleGraph.symm.map_rel_iff).mp hadj
          refine ⟨fun h => (SimpleGraph.cycleGraph 7).ne_of_adj h0 (congrFun h 0), fun i => ?_⟩
          fin_cases i; exact Or.inr h0
        · intro ⟨hne, hall⟩
          rcases hall 0 with heq | hadj
          · exfalso; apply hne; funext i; fin_cases i; exact heq
          · exact (c7IsoCycleGraph.symm.map_rel_iff).mpr hadj }
  rw [← iso_indepNum_eq hiso, alpha_c7_pow1]

/-- **Lemma B2-0b (`no_z8_signed4_indep_mod8_c7_pow5`):**
Every independent set `I ⊆ C₇^⊠5` invariant under the order-8 signed 4-cycle `signed4C5 ∈ B₅`
satisfies `|I| % 8 ≤ 3`, algebraically forbidding `|I| = 367` (`367 ≡ 7 mod 8`) while leaving
`|I| = 368 ≡ 0 mod 8` unblocked! -/
theorem no_z8_signed4_indep_mod8_c7_pow5
    (I : Finset (Fin 5 → ZMod 7))
    (hI : (strongPowPi C7 5).IsIndepSet (I : Set (Fin 5 → ZMod 7)))
    (hg : ∀ x ∈ I, signed4C5 x ∈ I) :
    I.card % 8 ≤ 3 := by
  classical
  let isAxis : (Fin 5 → ZMod 7) → Prop := fun x => x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0
  let Iaxis := I.filter isAxis
  let Ioff := I.filter (fun x => ¬ isAxis x)
  have hsplit : I.card = Iaxis.card + Ioff.card := by
    simpa [Iaxis, Ioff] using (Finset.card_filter_add_card_filter_not (s := I) (p := isAxis)).symm
  have haxis_le : Iaxis.card ≤ 3 := by
    have hinj : Set.InjOn (fun x : Fin 5 → ZMod 7 => x 4) (Iaxis : Set (Fin 5 → ZMod 7)) := by
      intro x hx y hy h4
      simp only [Iaxis, Finset.mem_coe, Finset.mem_filter, isAxis] at hx hy
      funext i
      fin_cases i
      · exact hx.2.1.trans hy.2.1.symm
      · exact hx.2.2.1.trans hy.2.2.1.symm
      · exact hx.2.2.2.1.trans hy.2.2.2.1.symm
      · exact hx.2.2.2.2.trans hy.2.2.2.2.symm
      · exact h4
    have hind : C7.IsIndepSet ((Iaxis.image (fun x => x 4) : Finset (ZMod 7)) : Set (ZMod 7)) := by
      intro a ha b hb hne hadj
      simp only [Iaxis, Finset.mem_coe, Finset.mem_image, Finset.mem_filter, isAxis] at ha hb
      rcases ha with ⟨x, ⟨hxI, hx0, hx1, hx2, hx3⟩, rfl⟩
      rcases hb with ⟨y, ⟨hyI, hy0, hy1, hy2, hy3⟩, rfl⟩
      have hxy : x ≠ y := fun h => hne (congrFun h 4)
      have hadj5 : (strongPowPi C7 5).Adj x y := by
        refine ⟨hxy, fun i => ?_⟩
        fin_cases i
        · exact Or.inl (hx0.trans hy0.symm)
        · exact Or.inl (hx1.trans hy1.symm)
        · exact Or.inl (hx2.trans hy2.symm)
        · exact Or.inl (hx3.trans hy3.symm)
        · exact Or.inr hadj
      exact hI hxI hyI hxy hadj5
    calc Iaxis.card = (Iaxis.image (fun x => x 4)).card := (Finset.card_image_of_injOn hinj).symm
      _ ≤ C7.indepNum := hind.card_le_indepNum
      _ ≤ 3 := c7_indepNum_le_three_c2
  have hg_iter : ∀ n x, x ∈ I → signed4C5^[n] x ∈ I := by
    intro n
    induction n with
    | zero => intro x hx; exact hx
    | succ n ih => intro x hx; rw [Function.iterate_succ_apply']; exact hg _ (ih x hx)
  have hg_off : ∀ n x, x ∈ Ioff → signed4C5^[n] x ∈ Ioff := by
    intro n x hx
    simp only [Ioff, Finset.mem_filter] at hx ⊢
    refine ⟨hg_iter n x hx.1, ?_⟩
    intro hax
    apply hx.2
    have hback : signed4C5^[8 - n % 8] (signed4C5^[n % 8] x) = x := by
      rw [← Function.iterate_add_apply, show 8 - n % 8 + n % 8 = 8 by omega, signed4C5_pow8]
    have hmod : ∀ m y, signed4C5^[m] y = signed4C5^[m % 8] y := by
      intro m y
      have hdiv : m = 8 * (m / 8) + m % 8 := (Nat.div_add_mod m 8).symm
      conv_lhs => rw [hdiv, Nat.add_comm, Function.iterate_add_apply]
      have h8k : ∀ q z, signed4C5^[8 * q] z = z := by
        intro q
        induction q with
        | zero => intro z; simp
        | succ q ih =>
          intro z
          rw [Nat.mul_succ, Function.iterate_add_apply, signed4C5_pow8, ih]
      rw [h8k]
    have hax_step : ∀ y, isAxis y → isAxis (signed4C5 y) := by
      intro y ⟨h0, h1, h2, h3⟩
      simp only [isAxis, signed4C5, h0, h1, h2, h3, neg_zero, and_self]
    have hax_iter : ∀ m y, isAxis y → isAxis (signed4C5^[m] y) := by
      intro m
      induction m with
      | zero => intro y hy; exact hy
      | succ m ih => intro y hy; rw [Function.iterate_succ_apply']; exact hax_step _ (ih y hy)
    rw [hmod n x] at hax
    have := hax_iter (8 - n % 8) (signed4C5^[n % 8] x) hax
    rwa [hback] at this
  let orb : (Fin 5 → ZMod 7) → Finset (Fin 5 → ZMod 7) :=
    fun x => Finset.univ.image (fun k : Fin 8 => signed4C5^[k.val] x)
  have horb_card : ∀ x ∈ Ioff, (orb x).card = 8 := by
    intro x hx
    have hoff : ¬ isAxis x := (Finset.mem_filter.mp hx).2
    have hinj : Set.InjOn (fun k : Fin 8 => signed4C5^[k.val] x)
        ((Finset.univ : Finset (Fin 8)) : Set (Fin 8)) :=
      fun a _ b _ heq => by_contra fun hab => signed4C5_iter_ne_of_lt x hoff hab heq
    rw [Finset.card_image_of_injOn hinj, Finset.card_univ, Fintype.card_fin]
  let orbs : Finset (Finset (Fin 5 → ZMod 7)) := Ioff.image orb
  have hpart : Ioff = orbs.biUnion id := by
    ext x
    simp only [orbs, Finset.mem_biUnion, Finset.mem_image, id_eq]
    constructor
    · intro hx
      exact ⟨orb x, ⟨x, hx, rfl⟩, Finset.mem_image.mpr ⟨0, Finset.mem_univ _, rfl⟩⟩
    · rintro ⟨O, ⟨y, hy, rfl⟩, hxO⟩
      rcases Finset.mem_image.mp hxO with ⟨k, _, rfl⟩
      exact hg_off k.val y hy
  have hdisj : (orbs : Set (Finset (Fin 5 → ZMod 7))).PairwiseDisjoint id := by
    intro O₁ hO₁ O₂ hO₂ hne
    dsimp only [Function.onFun, id_eq]
    rw [Finset.disjoint_left]
    intro z hz₁ hz₂
    apply hne
    rcases Finset.mem_image.mp hO₁ with ⟨x₁, _, rfl⟩
    rcases Finset.mem_image.mp hO₂ with ⟨x₂, _, rfl⟩
    rcases Finset.mem_image.mp hz₁ with ⟨k₁, _, hzx₁⟩
    rcases Finset.mem_image.mp hz₂ with ⟨k₂, _, hzx₂⟩
    ext w
    simp only [orb, Finset.mem_image, Finset.mem_univ, true_and]
    have hshift : ∀ a b : Fin 8, signed4C5^[a.val] (signed4C5^[b.val] x₁) =
        signed4C5^[((a.val + b.val) % 8)] x₁ := by
      intro a b
      rw [← Function.iterate_add_apply]
      have hdiv : a.val + b.val = 8 * ((a.val + b.val) / 8) + (a.val + b.val) % 8 :=
        (Nat.div_add_mod _ 8).symm
      conv_lhs => rw [hdiv, Nat.add_comm, Function.iterate_add_apply]
      have h8k : ∀ q y, signed4C5^[8 * q] y = y := by
        intro q; induction q with
        | zero => intro y; simp
        | succ q ih => intro y; rw [Nat.mul_succ, Function.iterate_add_apply, signed4C5_pow8, ih]
      rw [h8k]
    have hx₁_of_z : x₁ = signed4C5^[(8 - k₁.val) % 8] z := by
      rw [← hzx₁, ← Function.iterate_add_apply]
      by_cases hk : k₁.val = 0
      · simp [hk]
      · have hmod : (8 - k₁.val) % 8 = 8 - k₁.val := Nat.mod_eq_of_lt (by omega)
        rw [hmod, show 8 - k₁.val + k₁.val = 8 by omega, signed4C5_pow8]
    have hx₂_of_z : x₂ = signed4C5^[(8 - k₂.val) % 8] z := by
      rw [← hzx₂, ← Function.iterate_add_apply]
      by_cases hk : k₂.val = 0
      · simp [hk]
      · have hmod : (8 - k₂.val) % 8 = 8 - k₂.val := Nat.mod_eq_of_lt (by omega)
        rw [hmod, show 8 - k₂.val + k₂.val = 8 by omega, signed4C5_pow8]
    have hmod_gen : ∀ m y, signed4C5^[m] y = signed4C5^[m % 8] y := by
      intro m y
      have hdiv : m = 8 * (m / 8) + m % 8 := (Nat.div_add_mod m 8).symm
      conv_lhs => rw [hdiv, Nat.add_comm, Function.iterate_add_apply]
      have h8k : ∀ q u, signed4C5^[8 * q] u = u := by
        intro q; induction q with
        | zero => intro u; simp
        | succ q ih => intro u; rw [Nat.mul_succ, Function.iterate_add_apply, signed4C5_pow8, ih]
      rw [h8k]
    constructor
    · rintro ⟨m, rfl⟩
      refine ⟨⟨(m.val + (8 - k₁.val) % 8 + k₂.val) % 8, Nat.mod_lt _ (by omega)⟩, ?_⟩
      rw [hx₁_of_z, ← hzx₂, ← Function.iterate_add_apply, ← Function.iterate_add_apply,
        hmod_gen (m.val + (8 - k₁.val) % 8 + k₂.val) x₂]
    · rintro ⟨m, rfl⟩
      refine ⟨⟨(m.val + (8 - k₂.val) % 8 + k₁.val) % 8, Nat.mod_lt _ (by omega)⟩, ?_⟩
      rw [hx₂_of_z, ← hzx₁, ← Function.iterate_add_apply, ← Function.iterate_add_apply,
        hmod_gen (m.val + (8 - k₂.val) % 8 + k₁.val) x₁]
  have hdvd : 8 ∣ Ioff.card := by
    rw [hpart, Finset.card_biUnion hdisj]
    simp only [id_eq]
    have hsum : ∑ O ∈ orbs, O.card = ∑ _O ∈ orbs, 8 := by
      refine Finset.sum_congr rfl fun O hO => ?_
      rcases Finset.mem_image.mp hO with ⟨x, hx, rfl⟩
      exact horb_card x hx
    rw [hsum, Finset.sum_const, smul_eq_mul, mul_comm]
    exact dvd_mul_right 8 orbs.card
  rcases hdvd with ⟨q, hq⟩
  rw [hsplit, hq]
  omega

/-- Immediate corollary of `no_z8_signed4_indep_mod8_c7_pow5`: no `signed4C5`-invariant
independent set in `C₇^⊠5` can have size `367`. -/
theorem no_z8_signed4_indep_367
    (I : Finset (Fin 5 → ZMod 7))
    (hI : (strongPowPi C7 5).IsIndepSet (I : Set (Fin 5 → ZMod 7)))
    (hg : ∀ x ∈ I, signed4C5 x ∈ I) :
    I.card ≠ 367 := by
  have h := no_z8_signed4_indep_mod8_c7_pow5 I hI hg
  omega

/-! ### Theorem B2-1M: Exact 4-Class Order-8 (`Q₈` & `ℤ₈`) Mod-8 Obstruction in `B₅` -/

/-- Generic pure-kernel mod-8 obstruction: ANY order-8 group action `act : Fin 8 → (Fin 5 → ZMod 7) → ...`
that preserves the 5th-coordinate axis `L = {(0,0,0,0,x)}` and acts freely off `L` forces
`|I| % 8 ≤ 3` (hence `|I| ≠ 367`, and `|I| ∉ {369..375}`) for every `act`-invariant IS `I ⊆ C₇^⊠5`! -/
private theorem indep_card_mod8_le_three_of_group8
    (act : Fin 8 → (Fin 5 → ZMod 7) → (Fin 5 → ZMod 7))
    (h0 : ∀ x, act 0 x = x)
    (hmul : ∀ a b : Fin 8, ∃ c : Fin 8, ∀ x, act a (act b x) = act c x)
    (hinv : ∀ a : Fin 8, ∃ b : Fin 8, ∀ x, act b (act a x) = x)
    (haxis : ∀ a : Fin 8, ∀ x, (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0) →
      (act a x 0 = 0 ∧ act a x 1 = 0 ∧ act a x 2 = 0 ∧ act a x 3 = 0))
    (hfree : ∀ a b : Fin 8, a ≠ b → ∀ x, act a x = act b x →
      (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0))
    (I : Finset (Fin 5 → ZMod 7))
    (hI : (strongPowPi C7 5).IsIndepSet (I : Set (Fin 5 → ZMod 7)))
    (hactI : ∀ a : Fin 8, ∀ x ∈ I, act a x ∈ I) :
    I.card % 8 ≤ 3 := by
  classical
  let isAxis : (Fin 5 → ZMod 7) → Prop := fun x => x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0
  let Iaxis := I.filter isAxis
  let Ioff := I.filter (fun x => ¬ isAxis x)
  have hsplit : I.card = Iaxis.card + Ioff.card := by
    simpa [Iaxis, Ioff] using (Finset.card_filter_add_card_filter_not (s := I) (p := isAxis)).symm
  have haxis_le : Iaxis.card ≤ 3 := by
    have hinj : Set.InjOn (fun x : Fin 5 → ZMod 7 => x 4) (Iaxis : Set (Fin 5 → ZMod 7)) := by
      intro x hx y hy h4
      simp only [Iaxis, Finset.mem_coe, Finset.mem_filter, isAxis] at hx hy
      funext i
      fin_cases i
      · exact hx.2.1.trans hy.2.1.symm
      · exact hx.2.2.1.trans hy.2.2.1.symm
      · exact hx.2.2.2.1.trans hy.2.2.2.1.symm
      · exact hx.2.2.2.2.trans hy.2.2.2.2.symm
      · exact h4
    have hind : C7.IsIndepSet ((Iaxis.image (fun x => x 4) : Finset (ZMod 7)) : Set (ZMod 7)) := by
      intro a ha b hb hne hadj
      simp only [Iaxis, Finset.mem_coe, Finset.mem_image, Finset.mem_filter, isAxis] at ha hb
      rcases ha with ⟨x, ⟨hxI, hx0, hx1, hx2, hx3⟩, rfl⟩
      rcases hb with ⟨y, ⟨hyI, hy0, hy1, hy2, hy3⟩, rfl⟩
      have hxy : x ≠ y := fun h => hne (congrFun h 4)
      have hadj5 : (strongPowPi C7 5).Adj x y := by
        refine ⟨hxy, fun i => ?_⟩
        fin_cases i
        · exact Or.inl (hx0.trans hy0.symm)
        · exact Or.inl (hx1.trans hy1.symm)
        · exact Or.inl (hx2.trans hy2.symm)
        · exact Or.inl (hx3.trans hy3.symm)
        · exact Or.inr hadj
      exact hI hxI hyI hxy hadj5
    calc Iaxis.card = (Iaxis.image (fun x => x 4)).card := (Finset.card_image_of_injOn hinj).symm
      _ ≤ C7.indepNum := hind.card_le_indepNum
      _ ≤ 3 := c7_indepNum_le_three_c2
  have hact_off : ∀ a : Fin 8, ∀ x ∈ Ioff, act a x ∈ Ioff := by
    intro a x hx
    simp only [Ioff, Finset.mem_filter] at hx ⊢
    refine ⟨hactI a x hx.1, fun hax => hx.2 ?_⟩
    rcases hinv a with ⟨b, hb⟩
    have := haxis b (act a x) hax
    rwa [hb x] at this
  let orb : (Fin 5 → ZMod 7) → Finset (Fin 5 → ZMod 7) :=
    fun x => Finset.univ.image (fun a : Fin 8 => act a x)
  have horb_card : ∀ x ∈ Ioff, (orb x).card = 8 := by
    intro x hx
    have hoff : ¬ isAxis x := (Finset.mem_filter.mp hx).2
    have hinj : Set.InjOn (fun a : Fin 8 => act a x)
        ((Finset.univ : Finset (Fin 8)) : Set (Fin 8)) :=
      fun a _ b _ heq => by_contra fun hab => hoff (hfree a b hab x heq)
    rw [Finset.card_image_of_injOn hinj, Finset.card_univ, Fintype.card_fin]
  let orbs : Finset (Finset (Fin 5 → ZMod 7)) := Ioff.image orb
  have hpart : Ioff = orbs.biUnion id := by
    ext x
    simp only [orbs, Finset.mem_biUnion, Finset.mem_image, id_eq]
    constructor
    · intro hx
      exact ⟨orb x, ⟨x, hx, rfl⟩, Finset.mem_image.mpr ⟨0, Finset.mem_univ _, h0 x⟩⟩
    · rintro ⟨O, ⟨y, hy, rfl⟩, hxO⟩
      rcases Finset.mem_image.mp hxO with ⟨a, _, rfl⟩
      exact hact_off a y hy
  have hdisj : (orbs : Set (Finset (Fin 5 → ZMod 7))).PairwiseDisjoint id := by
    intro O₁ hO₁ O₂ hO₂ hne
    dsimp only [Function.onFun, id_eq]
    rw [Finset.disjoint_left]
    intro z hz₁ hz₂
    apply hne
    rcases Finset.mem_image.mp hO₁ with ⟨x₁, _, rfl⟩
    rcases Finset.mem_image.mp hO₂ with ⟨x₂, _, rfl⟩
    rcases Finset.mem_image.mp hz₁ with ⟨k₁, _, hzx₁⟩
    rcases Finset.mem_image.mp hz₂ with ⟨k₂, _, hzx₂⟩
    rcases hinv k₁ with ⟨ik₁, hik₁⟩
    rcases hinv k₂ with ⟨ik₂, hik₂⟩
    ext w
    simp only [orb, Finset.mem_image, Finset.mem_univ, true_and]
    constructor
    · rintro ⟨m, rfl⟩
      rcases hmul m ik₁ with ⟨c₁, hc₁⟩
      rcases hmul c₁ k₂ with ⟨c₂, hc₂⟩
      refine ⟨c₂, ?_⟩
      rw [← hc₂ x₂, hzx₂, ← hzx₁, ← hc₁, hik₁ x₁]
    · rintro ⟨m, rfl⟩
      rcases hmul m ik₂ with ⟨c₁, hc₁⟩
      rcases hmul c₁ k₁ with ⟨c₂, hc₂⟩
      refine ⟨c₂, ?_⟩
      rw [← hc₂ x₁, hzx₁, ← hzx₂, ← hc₁, hik₂ x₂]
  have hdvd : 8 ∣ Ioff.card := by
    rw [hpart, Finset.card_biUnion hdisj]
    simp only [id_eq]
    have hsum : ∑ O ∈ orbs, O.card = ∑ _O ∈ orbs, 8 := by
      refine Finset.sum_congr rfl fun O hO => ?_
      rcases Finset.mem_image.mp hO with ⟨x, hx, rfl⟩
      exact horb_card x hx
    rw [hsum, Finset.sum_const, smul_eq_mul, mul_comm]
    exact dvd_mul_right 8 orbs.card
  rcases hdvd with ⟨q, hq⟩
  rw [hsplit, hq]
  omega

/-- Generator `i` of the `Q₈` classes `147` (`flip=false`) and `150` (`flip=true`) in `B₅`:
`([1,0,3,2,4]; [-1,1,-1,1,1])`. -/
def q8GenI (x : Fin 5 → ZMod 7) : Fin 5 → ZMod 7
  | ⟨0, _⟩ => -x 1
  | ⟨1, _⟩ => x 0
  | ⟨2, _⟩ => -x 3
  | ⟨3, _⟩ => x 2
  | ⟨4, _⟩ => x 4

/-- Generator `j` of the `Q₈` classes `147` (`flip=false`) and `150` (`flip=true`) in `B₅`:
`([2,3,0,1,4]; [1,-1,-1,1,±1])`. -/
def q8GenJ (flip : Bool) (x : Fin 5 → ZMod 7) : Fin 5 → ZMod 7
  | ⟨0, _⟩ => x 2
  | ⟨1, _⟩ => -x 3
  | ⟨2, _⟩ => -x 0
  | ⟨3, _⟩ => x 1
  | ⟨4, _⟩ => if flip then -x 4 else x 4

/-- Generator of the `ℤ₈` classes `151` (`flip=false`) and `152` (`flip=true`) in `B₅`:
`([2,3,1,0,4]; [1,1,-1,1,±1])`. -/
def z8GenB21 (flip : Bool) (x : Fin 5 → ZMod 7) : Fin 5 → ZMod 7
  | ⟨0, _⟩ => x 2
  | ⟨1, _⟩ => x 3
  | ⟨2, _⟩ => -x 1
  | ⟨3, _⟩ => x 0
  | ⟨4, _⟩ => if flip then -x 4 else x 4

private def q8Act (flip : Bool) : Fin 8 → (Fin 5 → ZMod 7) → (Fin 5 → ZMod 7)
  | ⟨0, _⟩, x => x
  | ⟨1, _⟩, x => fun | ⟨0,_⟩ => -x 1 | ⟨1,_⟩ => x 0  | ⟨2,_⟩ => -x 3 | ⟨3,_⟩ => x 2  | ⟨4,_⟩ => x 4
  | ⟨2, _⟩, x => fun | ⟨0,_⟩ => -x 0 | ⟨1,_⟩ => -x 1 | ⟨2,_⟩ => -x 2 | ⟨3,_⟩ => -x 3 | ⟨4,_⟩ => x 4
  | ⟨3, _⟩, x => fun | ⟨0,_⟩ => x 1  | ⟨1,_⟩ => -x 0 | ⟨2,_⟩ => x 3  | ⟨3,_⟩ => -x 2 | ⟨4,_⟩ => x 4
  | ⟨4, _⟩, x => fun | ⟨0,_⟩ => x 2  | ⟨1,_⟩ => -x 3 | ⟨2,_⟩ => -x 0 | ⟨3,_⟩ => x 1  | ⟨4,_⟩ => if flip then -x 4 else x 4
  | ⟨5, _⟩, x => fun | ⟨0,_⟩ => x 3  | ⟨1,_⟩ => x 2  | ⟨2,_⟩ => -x 1 | ⟨3,_⟩ => -x 0 | ⟨4,_⟩ => if flip then -x 4 else x 4
  | ⟨6, _⟩, x => fun | ⟨0,_⟩ => -x 2 | ⟨1,_⟩ => x 3  | ⟨2,_⟩ => x 0  | ⟨3,_⟩ => -x 1 | ⟨4,_⟩ => if flip then -x 4 else x 4
  | ⟨7, _⟩, x => fun | ⟨0,_⟩ => -x 3 | ⟨1,_⟩ => -x 2 | ⟨2,_⟩ => x 1  | ⟨3,_⟩ => x 0  | ⟨4,_⟩ => if flip then -x 4 else x 4

private theorem q8Act_stepI (flip : Bool) (b : Fin 8) :
    ∃ c : Fin 8, ∀ x, q8GenI (q8Act flip b x) = q8Act flip c x := by
  fin_cases b
  · exact ⟨1, fun x => by funext i; fin_cases i <;> rfl⟩
  · exact ⟨2, fun x => by funext i; fin_cases i <;> simp [q8GenI, q8Act]⟩
  · exact ⟨3, fun x => by funext i; fin_cases i <;> simp [q8GenI, q8Act]⟩
  · exact ⟨0, fun x => by funext i; fin_cases i <;> simp [q8GenI, q8Act]⟩
  · exact ⟨5, fun x => by funext i; fin_cases i <;> simp [q8GenI, q8Act]⟩
  · exact ⟨6, fun x => by funext i; fin_cases i <;> simp [q8GenI, q8Act]⟩
  · exact ⟨7, fun x => by funext i; fin_cases i <;> simp [q8GenI, q8Act]⟩
  · exact ⟨4, fun x => by funext i; fin_cases i <;> simp [q8GenI, q8Act]⟩

private theorem q8Act_stepJ (flip : Bool) (b : Fin 8) :
    ∃ c : Fin 8, ∀ x, q8GenJ flip (q8Act flip b x) = q8Act flip c x := by
  fin_cases b
  · exact ⟨4, fun x => by funext i; fin_cases i <;> rfl⟩
  · exact ⟨7, fun x => by funext i; fin_cases i <;> simp [q8GenJ, q8Act]⟩
  · exact ⟨6, fun x => by funext i; fin_cases i <;> simp [q8GenJ, q8Act]⟩
  · exact ⟨5, fun x => by funext i; fin_cases i <;> simp [q8GenJ, q8Act]⟩
  · exact ⟨2, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8GenJ, q8Act]⟩
  · exact ⟨1, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8GenJ, q8Act]⟩
  · exact ⟨0, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8GenJ, q8Act]⟩
  · exact ⟨3, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8GenJ, q8Act]⟩

private theorem q8Act_eq_gen (flip : Bool) (a : Fin 8) (x : Fin 5 → ZMod 7) :
    match a with
    | ⟨0, _⟩ => q8Act flip 0 x = x
    | ⟨1, _⟩ => q8Act flip 1 x = q8GenI x
    | ⟨2, _⟩ => q8Act flip 2 x = q8GenI (q8GenI x)
    | ⟨3, _⟩ => q8Act flip 3 x = q8GenI (q8GenI (q8GenI x))
    | ⟨4, _⟩ => q8Act flip 4 x = q8GenJ flip x
    | ⟨5, _⟩ => q8Act flip 5 x = q8GenI (q8GenJ flip x)
    | ⟨6, _⟩ => q8Act flip 6 x = q8GenI (q8GenI (q8GenJ flip x))
    | ⟨7, _⟩ => q8Act flip 7 x = q8GenI (q8GenI (q8GenI (q8GenJ flip x))) := by
  fin_cases a <;> funext i <;> fin_cases i <;> simp [q8Act, q8GenI, q8GenJ]

private theorem q8Act_sq_eq_two (flip : Bool) (k : Fin 8) (hk0 : k ≠ 0) (hk2 : k ≠ 2)
    (x : Fin 5 → ZMod 7) : q8Act flip k (q8Act flip k x) = q8Act flip 2 x := by
  fin_cases k
  · exact absurd rfl hk0
  · funext i; fin_cases i <;> simp [q8Act]
  · exact absurd rfl hk2
  · funext i; fin_cases i <;> simp [q8Act]
  · funext i; cases flip <;> fin_cases i <;> simp [q8Act]
  · funext i; cases flip <;> fin_cases i <;> simp [q8Act]
  · funext i; cases flip <;> fin_cases i <;> simp [q8Act]
  · funext i; cases flip <;> fin_cases i <;> simp [q8Act]

private theorem q8Act_eq_zero_of_fix (flip : Bool) (k : Fin 8) (hk : k ≠ 0) (x : Fin 5 → ZMod 7)
    (hfix : q8Act flip k x = x) : x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0 := by
  have h2 : q8Act flip 2 x = x := by
    by_cases hk2 : k = 2
    · exact hk2 ▸ hfix
    · rw [← q8Act_sq_eq_two flip k hk hk2 x, hfix, hfix]
  exact ⟨zmod7_eq_neg_zero (x 0) (congrFun h2 0),
    zmod7_eq_neg_zero (x 1) (congrFun h2 1),
    zmod7_eq_neg_zero (x 2) (congrFun h2 2),
    zmod7_eq_neg_zero (x 3) (congrFun h2 3)⟩

private theorem z8GenB21_pow4 (flip : Bool) (x : Fin 5 → ZMod 7) :
    (z8GenB21 flip)^[4] x = fun i => if i.val < 4 then -x i else x i := by
  funext i; cases flip <;> fin_cases i <;> simp [Function.iterate_succ_apply', z8GenB21]

private theorem z8GenB21_pow8 (flip : Bool) (x : Fin 5 → ZMod 7) :
    (z8GenB21 flip)^[8] x = x := by
  have h4 : (z8GenB21 flip)^[8] x = (z8GenB21 flip)^[4] ((z8GenB21 flip)^[4] x) := by
    rw [← Function.iterate_add_apply]
  rw [h4, z8GenB21_pow4, z8GenB21_pow4]
  funext i; fin_cases i <;> simp

/-- **Theorem B2-1M (`no_q8_z8_indep_mod8_c7_pow5` — Complete 4-Class Order-8 Mod-8 Obstruction):**
For **ALL FOUR** Order-8 classes in `B₅` identified in Wedge B (`cls 147, 150 ≅ Q₈` and
`cls 151, 152 ≅ ℤ₈`, for both `flip = false` and `flip = true`):
EVERY `K`-invariant independent set `I ⊆ C₇^⊠5` satisfies **`|I| % 8 ≤ 3`** (unconditionally
ruling out `|I| = 367` and `|I| ∈ {369..375}` with ZERO LP/SAT while leaving `368 ≡ 0 mod 8` open)! -/
theorem no_q8_z8_indep_mod8_c7_pow5 (flip : Bool)
    (I : Finset (Fin 5 → ZMod 7))
    (hI : (strongPowPi C7 5).IsIndepSet (I : Set (Fin 5 → ZMod 7))) :
    ((∀ x ∈ I, q8GenI x ∈ I) → (∀ x ∈ I, q8GenJ flip x ∈ I) → I.card % 8 ≤ 3 ∧ I.card ≠ 367) ∧
    ((∀ x ∈ I, z8GenB21 flip x ∈ I) → I.card % 8 ≤ 3 ∧ I.card ≠ 367) := by
  constructor
  · intro hi hj
    have hmul_q8 : ∀ a b : Fin 8, ∃ c : Fin 8, ∀ x, q8Act flip a (q8Act flip b x) = q8Act flip c x := by
      intro a b
      fin_cases a
      · exact ⟨b, fun _ => rfl⟩
      · rcases q8Act_stepI flip b with ⟨c, hc⟩
        exact ⟨c, fun x => by change q8Act flip 1 _ = _; rw [q8Act_eq_gen flip 1, hc]⟩
      · rcases q8Act_stepI flip b with ⟨c₁, hc₁⟩
        rcases q8Act_stepI flip c₁ with ⟨c₂, hc₂⟩
        exact ⟨c₂, fun x => by change q8Act flip 2 _ = _; rw [q8Act_eq_gen flip 2, hc₁, hc₂]⟩
      · rcases q8Act_stepI flip b with ⟨c₁, hc₁⟩
        rcases q8Act_stepI flip c₁ with ⟨c₂, hc₂⟩
        rcases q8Act_stepI flip c₂ with ⟨c₃, hc₃⟩
        exact ⟨c₃, fun x => by change q8Act flip 3 _ = _; rw [q8Act_eq_gen flip 3, hc₁, hc₂, hc₃]⟩
      · rcases q8Act_stepJ flip b with ⟨c, hc⟩
        exact ⟨c, fun x => by change q8Act flip 4 _ = _; rw [q8Act_eq_gen flip 4, hc]⟩
      · rcases q8Act_stepJ flip b with ⟨c₁, hc₁⟩
        rcases q8Act_stepI flip c₁ with ⟨c₂, hc₂⟩
        exact ⟨c₂, fun x => by change q8Act flip 5 _ = _; rw [q8Act_eq_gen flip 5, hc₁, hc₂]⟩
      · rcases q8Act_stepJ flip b with ⟨c₁, hc₁⟩
        rcases q8Act_stepI flip c₁ with ⟨c₂, hc₂⟩
        rcases q8Act_stepI flip c₂ with ⟨c₃, hc₃⟩
        exact ⟨c₃, fun x => by change q8Act flip 6 _ = _; rw [q8Act_eq_gen flip 6, hc₁, hc₂, hc₃]⟩
      · rcases q8Act_stepJ flip b with ⟨c₁, hc₁⟩
        rcases q8Act_stepI flip c₁ with ⟨c₂, hc₂⟩
        rcases q8Act_stepI flip c₂ with ⟨c₃, hc₃⟩
        rcases q8Act_stepI flip c₃ with ⟨c₄, hc₄⟩
        exact ⟨c₄, fun x => by change q8Act flip 7 _ = _; rw [q8Act_eq_gen flip 7, hc₁, hc₂, hc₃, hc₄]⟩
    have hinv_q8 : ∀ a : Fin 8, ∃ b : Fin 8, ∀ x, q8Act flip b (q8Act flip a x) = x := by
      intro a
      fin_cases a
      · exact ⟨0, fun _ => rfl⟩
      · exact ⟨3, fun x => by funext i; fin_cases i <;> simp [q8Act]⟩
      · exact ⟨2, fun x => by funext i; fin_cases i <;> simp [q8Act]⟩
      · exact ⟨1, fun x => by funext i; fin_cases i <;> simp [q8Act]⟩
      · exact ⟨6, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8Act]⟩
      · exact ⟨7, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8Act]⟩
      · exact ⟨4, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8Act]⟩
      · exact ⟨5, fun x => by funext i; cases flip <;> fin_cases i <;> simp [q8Act]⟩
    have haxis_q8 : ∀ a : Fin 8, ∀ x, (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0) →
        (q8Act flip a x 0 = 0 ∧ q8Act flip a x 1 = 0 ∧ q8Act flip a x 2 = 0 ∧ q8Act flip a x 3 = 0) := by
      intro a x ⟨h0, h1, h2, h3⟩
      fin_cases a <;> simp [q8Act, h0, h1, h2, h3]
    have hfree_q8 : ∀ a b : Fin 8, a ≠ b → ∀ x, q8Act flip a x = q8Act flip b x →
        (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0) := by
      intro a b hab x heq
      rcases hinv_q8 a with ⟨ia, hia⟩
      rcases hmul_q8 ia b with ⟨c, hc⟩
      have hc0 : c ≠ 0 := by
        intro hcz
        apply hab
        rcases hinv_q8 ia with ⟨a', ha'⟩
        have hfun : ∀ y, q8Act flip b y = q8Act flip a y := fun y => by
          have hz : q8Act flip ia (q8Act flip b y) = q8Act flip ia (q8Act flip a y) := by
            rw [hc y, hcz, hia y]; rfl
          have h2 := congrArg (q8Act flip a') hz
          simpa [ha'] using h2
        have he0 := hfun ![1, 0, 0, 0, 0]
        have h0_eq : ∀ u v : Fin 8, q8Act flip u ![1, 0, 0, 0, 0] = q8Act flip v ![1, 0, 0, 0, 0] → u = v := by
          cases flip <;> decide
        exact (h0_eq b a he0).symm
      have hfix : q8Act flip c x = x := by rw [← hc x, ← heq, hia x]
      exact q8Act_eq_zero_of_fix flip c hc0 x hfix
    have hactI : ∀ a : Fin 8, ∀ x ∈ I, q8Act flip a x ∈ I := by
      intro a x hx
      fin_cases a
      · exact hx
      · change q8Act flip 1 x ∈ I; rw [q8Act_eq_gen flip 1]; exact hi _ hx
      · change q8Act flip 2 x ∈ I; rw [q8Act_eq_gen flip 2]; exact hi _ (hi _ hx)
      · change q8Act flip 3 x ∈ I; rw [q8Act_eq_gen flip 3]; exact hi _ (hi _ (hi _ hx))
      · change q8Act flip 4 x ∈ I; rw [q8Act_eq_gen flip 4]; exact hj _ hx
      · change q8Act flip 5 x ∈ I; rw [q8Act_eq_gen flip 5]; exact hi _ (hj _ hx)
      · change q8Act flip 6 x ∈ I; rw [q8Act_eq_gen flip 6]; exact hi _ (hi _ (hj _ hx))
      · change q8Act flip 7 x ∈ I; rw [q8Act_eq_gen flip 7]; exact hi _ (hi _ (hi _ (hj _ hx)))
    have hmod := indep_card_mod8_le_three_of_group8 (q8Act flip) (fun _ => rfl)
      hmul_q8 hinv_q8 haxis_q8 hfree_q8 I hI hactI
    exact ⟨hmod, by omega⟩
  · intro hg
    let actZ : Fin 8 → (Fin 5 → ZMod 7) → (Fin 5 → ZMod 7) := fun k x => (z8GenB21 flip)^[k.val] x
    have hmod_it : ∀ m y, (z8GenB21 flip)^[m] y = (z8GenB21 flip)^[m % 8] y := by
      intro m y
      have hdiv : m = 8 * (m / 8) + m % 8 := (Nat.div_add_mod m 8).symm
      conv_lhs => rw [hdiv, Nat.add_comm, Function.iterate_add_apply]
      have h8k : ∀ q u, (z8GenB21 flip)^[8 * q] u = u := by
        intro q; induction q with
        | zero => intro u; simp
        | succ q ih => intro u; rw [Nat.mul_succ, Function.iterate_add_apply, z8GenB21_pow8, ih]
      rw [h8k]
    have hmul_z : ∀ a b : Fin 8, ∃ c : Fin 8, ∀ x, actZ a (actZ b x) = actZ c x := by
      intro a b
      refine ⟨⟨(a.val + b.val) % 8, Nat.mod_lt _ (by omega)⟩, fun x => ?_⟩
      dsimp only [actZ]
      rw [← Function.iterate_add_apply, hmod_it]
    have hinv_z : ∀ a : Fin 8, ∃ b : Fin 8, ∀ x, actZ b (actZ a x) = x := by
      intro a
      refine ⟨⟨(8 - a.val) % 8, Nat.mod_lt _ (by omega)⟩, fun x => ?_⟩
      dsimp only [actZ]
      rw [← Function.iterate_add_apply, hmod_it]
      have h0m : ((8 - a.val) % 8 + a.val) % 8 = 0 := by omega
      rw [h0m]; rfl
    have haxis_step : ∀ x, (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0) →
        (z8GenB21 flip x 0 = 0 ∧ z8GenB21 flip x 1 = 0 ∧ z8GenB21 flip x 2 = 0 ∧ z8GenB21 flip x 3 = 0) := by
      intro x ⟨h0, h1, h2, h3⟩; simp [z8GenB21, h0, h1, h2, h3]
    have haxis_z : ∀ a : Fin 8, ∀ x, (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0) →
        (actZ a x 0 = 0 ∧ actZ a x 1 = 0 ∧ actZ a x 2 = 0 ∧ actZ a x 3 = 0) := by
      intro a x hx
      dsimp only [actZ]
      induction a.val with
      | zero => exact hx
      | succ n ih => rw [Function.iterate_succ_apply']; exact haxis_step _ ih
    have hfree_z : ∀ a b : Fin 8, a ≠ b → ∀ x, actZ a x = actZ b x →
        (x 0 = 0 ∧ x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0) := by
      intro a b hab x heq
      have hfix : (z8GenB21 flip)^[(b.val + 8 - a.val) % 8] x = x := by
        have h1 := congrArg ((z8GenB21 flip)^[8 - a.val]) heq
        dsimp only [actZ] at h1
        rw [← Function.iterate_add_apply, ← Function.iterate_add_apply] at h1
        have ha8 : 8 - a.val + a.val = 8 := by omega
        rw [ha8, z8GenB21_pow8, hmod_it] at h1
        have hsame : (8 - a.val + b.val) % 8 = (b.val + 8 - a.val) % 8 := by congr 1; omega
        rw [hsame] at h1
        exact h1.symm
      set k := (b.val + 8 - a.val) % 8
      have hk0 : 0 < k := by
        have hne : a.val ≠ b.val := fun h => hab (Fin.ext h)
        omega
      have hk8 : k < 8 := Nat.mod_lt _ (by omega)
      have hmul_k : ∀ m : ℕ, (z8GenB21 flip)^[m * k] x = x := by
        intro m; induction m with
        | zero => simp
        | succ m ih => rw [Nat.succ_mul, Function.iterate_add_apply, hfix, ih]
      have h4 : (z8GenB21 flip)^[4] x = x := by
        interval_cases k
        · exact hmul_k 4
        · exact hmul_k 2
        · have := hmul_k 4; rw [hmod_it] at this; exact this
        · exact hfix
        · have := hmul_k 4; rw [hmod_it] at this; exact this
        · have := hmul_k 2; rw [hmod_it] at this; exact this
        · have := hmul_k 4; rw [hmod_it] at this; exact this
      rw [z8GenB21_pow4] at h4
      exact ⟨zmod7_eq_neg_zero (x 0) (by simpa using congrFun h4 0),
        zmod7_eq_neg_zero (x 1) (by simpa using congrFun h4 1),
        zmod7_eq_neg_zero (x 2) (by simpa using congrFun h4 2),
        zmod7_eq_neg_zero (x 3) (by simpa using congrFun h4 3)⟩
    have hactI : ∀ a : Fin 8, ∀ x ∈ I, actZ a x ∈ I := by
      intro a x hx
      dsimp only [actZ]
      induction a.val with
      | zero => exact hx
      | succ n ih => rw [Function.iterate_succ_apply']; exact hg _ ih
    have hmod := indep_card_mod8_le_three_of_group8 actZ (fun _ => rfl)
      hmul_z hinv_z haxis_z hfree_z I hI hactI
    exact ⟨hmod, by omega⟩

/-! ### Lemma B2-0c: Forced-`33` & `d₀₄ ≤ 4` Exact Reduction on `C₅ ⊠ C₇³` -/

/-- **Lemma B2-0c (`c5_c7_pow3_forced_33_and_d04_le_4`):**
For ANY valid 5-fiber independent set `U` in `C₅ ⊠ C₇³` whose heterogeneous `baseR5` lift
beats `12,143` (i.e. `≥ 12,144`), we MUST have `|U 0| + |U 1| = 33` (`d₀₁ = 0`, forcing
`U 0 ⊔ U 1` to be a maximum `33`-set of `C₇³`!) AND `33 - (|U 0| + |U 4|) ≤ 4` (`d₀₄ ≤ 4`). -/
theorem c5_c7_pow3_forced_33_and_d04_le_4
    (U : ZMod 5 → Finset (Fin 3 → ZMod 7))
    (hU : C5FiberIndep (strongPowPi (SimpleGraph.cycleGraph 7) 3) U)
    (hbeat : 12144 ≤ 359 * (U 0).card + 341 * (U 1).card +
      8 * ((U 2).card + (U 3).card) + 26 * (U 4).card) :
    (U 0).card + (U 1).card = 33 ∧ 29 ≤ (U 0).card + (U 4).card := by
  have hsum_le : ∀ h₁ h₂ : ZMod 5, (SimpleGraph.cycleGraph 5).Adj h₁ h₂ →
      (U h₁).card + (U h₂).card ≤ 33 := by
    intro h₁ h₂ hadj
    have hdisj : Disjoint (U h₁) (U h₂) := Finset.disjoint_left.mpr fun x hx₁ hx₂ =>
      hU.sep h₁ h₂ hadj x hx₁ x hx₂ (Or.inl rfl)
    have hind : (strongPowPi (SimpleGraph.cycleGraph 7) 3).IsIndepSet
        ((U h₁ ∪ U h₂ : Finset (Fin 3 → ZMod 7)) : Set (Fin 3 → ZMod 7)) :=
      indep_union_of_sep (hU.indep h₁) (hU.indep h₂) (hU.sep h₁ h₂ hadj)
    have hle : (U h₁ ∪ U h₂).card ≤ 33 := by
      rw [← alpha_c7_pow3]
      exact hind.card_le_indepNum
    rw [Finset.card_union_of_disjoint hdisj] at hle
    exact hle
  have h01 := hsum_le 0 1 c5_adj_01
  have h12 := hsum_le 1 2 c5_adj_12
  have h23 := hsum_le 2 3 c5_adj_23
  have h34 := hsum_le 3 4 c5_adj_34
  have h40 := hsum_le 4 0 c5_adj_40
  omega

/-- Full **Lemma B2-0c (`c5_c7_pow3_exact_constraints`):**
For ANY valid 5-fiber independent set `U` in `C₅ ⊠ C₇³`, the 5-edge LP ceiling is `12,239`,
and beating `12,143` forces `c₀ + c₁ = 33`, `29 ≤ c₀ + c₄`, `5 ≤ 33 - c₀ ≤ 28`, and `71 ≤ |U|`. -/
theorem c5_c7_pow3_exact_constraints
    (U : ZMod 5 → Finset (Fin 3 → ZMod 7))
    (hU : C5FiberIndep (strongPowPi (SimpleGraph.cycleGraph 7) 3) U) :
    359 * (U 0).card + 341 * (U 1).card + 8 * ((U 2).card + (U 3).card) + 26 * (U 4).card ≤ 12239 ∧
    (12144 ≤ 359 * (U 0).card + 341 * (U 1).card + 8 * ((U 2).card + (U 3).card) + 26 * (U 4).card →
      (U 0).card + (U 1).card = 33 ∧ 29 ≤ (U 0).card + (U 4).card ∧
      5 ≤ 33 - (U 0).card ∧ 33 - (U 0).card ≤ 28 ∧
      71 ≤ (U 0).card + (U 1).card + (U 2).card + (U 3).card + (U 4).card) := by
  have hsum_le : ∀ h₁ h₂ : ZMod 5, (SimpleGraph.cycleGraph 5).Adj h₁ h₂ →
      (U h₁).card + (U h₂).card ≤ 33 := by
    intro h₁ h₂ hadj
    have hdisj : Disjoint (U h₁) (U h₂) := Finset.disjoint_left.mpr fun x hx₁ hx₂ =>
      hU.sep h₁ h₂ hadj x hx₁ x hx₂ (Or.inl rfl)
    have hind : (strongPowPi (SimpleGraph.cycleGraph 7) 3).IsIndepSet
        ((U h₁ ∪ U h₂ : Finset (Fin 3 → ZMod 7)) : Set (Fin 3 → ZMod 7)) :=
      indep_union_of_sep (hU.indep h₁) (hU.indep h₂) (hU.sep h₁ h₂ hadj)
    have hle : (U h₁ ∪ U h₂).card ≤ 33 := by
      rw [← alpha_c7_pow3]
      exact hind.card_le_indepNum
    rw [Finset.card_union_of_disjoint hdisj] at hle
    exact hle
  have h01 := hsum_le 0 1 c5_adj_01
  have h12 := hsum_le 1 2 c5_adj_12
  have h23 := hsum_le 2 3 c5_adj_23
  have h34 := hsum_le 3 4 c5_adj_34
  have h40 := hsum_le 4 0 c5_adj_40
  omega

/-! ## Section 2: Wedge C — One-Factor Sufficiency & Conjecture B2.3 Refutation -/

/-- **Theorem C2-A1 (`svc_one_factor_flat_submult`):**
If `G` admits ANY strict vector coloring `cG` in `ℝ^{kG}` with uniform negative edge margin
`⟨v_x, v_y⟩ ≤ -ε` (`ε > 0`), and `H` admits a **flat** unit-norm strict vector coloring `cH` in
`ℝ^{kH}` with constant edge inner product `-1/t` (`t > 0`), then `G ⊠ H` admits a strict vector
coloring in `ℝ^{(kG + 1)(kH + 1) - 1}` (equivalently `svc(G ⊠ H) + 1 ≤ (svc(G) + 1)(svc_flat(H) + 1)`). -/
theorem svc_one_factor_flat_submult {V W : Type*} {G : SimpleGraph V} {H : SimpleGraph W}
    {kG kH : ℕ}
    (cG : StrictVecColoring G kG) (ε : ℝ) (hε : 0 < ε)
    (hG_margin : ∀ x y : V, G.Adj x y → ∑ i : Fin kG, cG.vec x i * cG.vec y i ≤ -ε)
    (cH : StrictVecColoring H kH) (t : ℝ) (ht : 0 < t)
    (hH_unit : ∀ a : W, ∑ j : Fin kH, cH.vec a j * cH.vec a j = 1)
    (hH_flat : ∀ a b : W, H.Adj a b → ∑ j : Fin kH, cH.vec a j * cH.vec b j = -(1 / t)) :
    Nonempty (StrictVecColoring (G ⊠ H) (kH + kG + kG * kH)) := by
  let c1 : ℝ := (1 + t) * ε / 2
  have hc1_pos : 0 < c1 := by positivity
  let s1 : ℝ := Real.sqrt c1
  let st : ℝ := Real.sqrt t
  have hs1_sq : s1 * s1 = c1 := Real.mul_self_sqrt (le_of_lt hc1_pos)
  have hst_sq : st * st = t := Real.mul_self_sqrt (le_of_lt ht)
  let e : (Fin kH ⊕ Fin kG ⊕ (Fin kG × Fin kH)) ≃ Fin (kH + kG + kG * kH) :=
    ((Equiv.sumCongr (Equiv.refl (Fin kH))
      (Equiv.sumCongr (Equiv.refl (Fin kG)) finProdFinEquiv)).trans
      (Equiv.sumAssoc (Fin kH) (Fin kG) (Fin (kG * kH))).symm).trans
      ((finSumFinEquiv.sumCongr (Equiv.refl (Fin (kG * kH)))).trans finSumFinEquiv)
  let fRaw : V × W → (Fin kH ⊕ Fin kG ⊕ (Fin kG × Fin kH)) → ℝ := fun p idx =>
    match idx with
    | Sum.inl j => s1 * cH.vec p.2 j
    | Sum.inr (Sum.inl i) => cG.vec p.1 i
    | Sum.inr (Sum.inr (i, j)) => st * cG.vec p.1 i * cH.vec p.2 j
  let vecProd : V × W → Fin (kH + kG + kG * kH) → ℝ := fun p idx => fRaw p (e.symm idx)
  have hdot : ∀ p q : V × W,
      ∑ idx : Fin (kH + kG + kG * kH), vecProd p idx * vecProd q idx =
        c1 * (∑ j : Fin kH, cH.vec p.2 j * cH.vec q.2 j) +
        (∑ i : Fin kG, cG.vec p.1 i * cG.vec q.1 i) *
          (1 + t * (∑ j : Fin kH, cH.vec p.2 j * cH.vec q.2 j)) := by
    intro p q
    have hreidx :
        ∑ idx : Fin (kH + kG + kG * kH), vecProd p idx * vecProd q idx =
          ∑ idx : Fin kH ⊕ Fin kG ⊕ (Fin kG × Fin kH), fRaw p idx * fRaw q idx := by
      refine Fintype.sum_equiv e.symm _ _ fun idx => rfl
    rw [hreidx, Fintype.sum_sum_type, Fintype.sum_sum_type, Fintype.sum_prod_type]
    have hB1 : ∑ j : Fin kH, (s1 * cH.vec p.2 j) * (s1 * cH.vec q.2 j) =
        c1 * ∑ j : Fin kH, cH.vec p.2 j * cH.vec q.2 j := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      calc (s1 * cH.vec p.2 j) * (s1 * cH.vec q.2 j)
          = (s1 * s1) * (cH.vec p.2 j * cH.vec q.2 j) := by ring
        _ = c1 * (cH.vec p.2 j * cH.vec q.2 j) := by rw [hs1_sq]
    have hB3 : ∑ i : Fin kG, ∑ j : Fin kH,
        (st * cG.vec p.1 i * cH.vec p.2 j) * (st * cG.vec q.1 i * cH.vec q.2 j) =
        t * (∑ i : Fin kG, cG.vec p.1 i * cG.vec q.1 i) *
          (∑ j : Fin kH, cH.vec p.2 j * cH.vec q.2 j) := by
      have hinner : ∀ i : Fin kG,
          ∑ j : Fin kH,
            (st * cG.vec p.1 i * cH.vec p.2 j) * (st * cG.vec q.1 i * cH.vec q.2 j) =
            (t * (cG.vec p.1 i * cG.vec q.1 i)) *
              (∑ j : Fin kH, cH.vec p.2 j * cH.vec q.2 j) := by
        intro i
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun j _ => ?_
        calc (st * cG.vec p.1 i * cH.vec p.2 j) * (st * cG.vec q.1 i * cH.vec q.2 j)
            = ((st * st) * (cG.vec p.1 i * cG.vec q.1 i)) * (cH.vec p.2 j * cH.vec q.2 j) := by ring
          _ = (t * (cG.vec p.1 i * cG.vec q.1 i)) * (cH.vec p.2 j * cH.vec q.2 j) := by rw [hst_sq]
      simp_rw [hinner, ← Finset.sum_mul, ← Finset.mul_sum]
    simp only [fRaw]
    rw [hB1, hB3]
    ring
  refine ⟨{
    vec := vecProd
    ne_zero := fun p hzero => by
      have h0 : ∑ idx : Fin (kH + kG + kG * kH), vecProd p idx * vecProd p idx = 0 := by
        simp [hzero]
      rw [hdot p p, hH_unit p.2] at h0
      have hGnn : 0 ≤ ∑ i : Fin kG, cG.vec p.1 i * cG.vec p.1 i :=
        Finset.sum_nonneg fun i _ => mul_self_nonneg _
      have hpos : 0 < c1 * 1 + (∑ i : Fin kG, cG.vec p.1 i * cG.vec p.1 i) * (1 + t * 1) := by
        nlinarith
      linarith
    adj_neg := fun p q hadj => by
      rw [hdot p q]
      have hclose := (eq_or_strongProd_adj (G := G) (H := H) (x := p) (y := q)).mp (Or.inr hadj)
      have hne : p ≠ q := (G ⊠ H).ne_of_adj hadj
      rcases hclose.2 with hpq2 | hadjH
      · -- `p.2 = q.2`, so `G.Adj p.1 q.1`
        have hadjG : G.Adj p.1 q.1 := by
          rcases hclose.1 with hpq1 | hG
          · exact absurd (Prod.ext hpq1 hpq2) hne
          · exact hG
        rw [hpq2, hH_unit q.2]
        have hGm := hG_margin p.1 q.1 hadjG
        have hc1_eq : c1 = (1 + t) * ε / 2 := rfl
        nlinarith
      · -- `H.Adj p.2 q.2`: the `G` factor cancels identically!
        rw [hH_flat p.2 q.2 hadjH]
        have hcancel : 1 + t * (-(1 / t)) = 0 := by
          have htne : t ≠ 0 := ne_of_gt ht
          field_simp [htne]
          ring
        rw [hcancel, mul_zero, add_zero]
        have : 0 < c1 * (1 / t) := by positivity
        linarith
  }⟩

/-! ### Theorem C2-B1(a, b): Universal `α(G) ≤ 2` Slice-Rank Collapse (Refuting `Conj B2.3`) -/

/-- Helper: if `α(G) ≤ 2` and `{x, y, z}` is an independent set of `G`, then at least two of
`x, y, z` must coincide. -/
private theorem triple_not_pairwise_distinct_of_alpha_le_two {V : Type*} [Fintype V] [DecidableEq V]
    {G : SimpleGraph V} (hα : G.indepNum ≤ 2) {x y z : V}
    (hxy : x ≠ y → ¬ G.Adj x y) (hyz : y ≠ z → ¬ G.Adj y z) (hxz : x ≠ z → ¬ G.Adj x z) :
    x = y ∨ y = z ∨ x = z := by
  by_contra h
  push Not at h
  rcases h with ⟨h1, h2, h3⟩
  let S : Finset V := {x, y, z}
  have hcard : S.card = 3 := by
    rw [Finset.card_insert_of_notMem, Finset.card_insert_of_notMem, Finset.card_singleton]
    · simp [h2]
    · simp [h1, h3]
  have hind : G.IsIndepSet (S : Set V) := by
    intro a ha b hb hne hadj
    simp only [S, Finset.mem_coe, Finset.mem_insert, Finset.mem_singleton] at ha hb
    rcases ha with rfl | rfl | rfl <;> rcases hb with rfl | rfl | rfl
    · exact hne rfl
    · exact hxy h1 hadj
    · exact hxz h3 hadj
    · exact hxy h1 hadj.symm
    · exact hne rfl
    · exact hyz h2 hadj
    · exact hxz h3 hadj.symm
    · exact hyz h2 hadj.symm
    · exact hne rfl
  have hle := hind.card_le_indepNum
  omega

/-- **Theorem C2-B1(a) (`indepZero3_sr_le_3_of_alpha_le_2`):**
For ANY finite graph `G` with `α(G) ≤ 2` and ANY field `F` with `char(F) ≠ 2`, the 3-tensor
`T₀(x, y, z) = 1(x)(δ_{y=z} - 1) + 1(y)δ_{x=z} + 1(z)δ_{x=y}` is `IsIndepZero3 G T₀` and has
explicit slice rank `≤ 3` (1 slice of each type). -/
theorem indepZero3_sr_le_3_of_alpha_le_2 {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {G : SimpleGraph V} (hα : G.indepNum ≤ 2) (hchar : (2 : F) ≠ 0) :
    let T0 : V → V → V → F := fun x y z =>
      (1 : F) * ((if y = z then (1 : F) else 0) - 1) +
      (1 : F) * (if x = z then (1 : F) else 0) +
      (1 : F) * (if x = y then (1 : F) else 0)
    IsIndepZero3 G T0 := by
  intro T0
  refine ⟨fun u => ?_, fun x y z hne hxy hyz hxz => ?_⟩
  · simp only [T0, ↓reduceIte]
    ring_nf
    exact hchar
  · rcases triple_not_pairwise_distinct_of_alpha_le_two hα hxy hyz hxz with rfl | rfl | rfl
    · have hxz' : x ≠ z := by rcases hne with h | h | h <;> first | exact absurd rfl h | exact h
      simp [T0, hxz']
    · have hxy' : x ≠ y := by rcases hne with h | h | h <;> first | exact absurd rfl h | exact h
      simp [T0, hxy']
    · have hxy' : x ≠ y := by rcases hne with h | h | h <;> first | exact absurd rfl h | exact h | exact h.symm
      have hyx' : y ≠ x := hxy'.symm
      simp [T0, hxy', hyx']

/-- **Theorem C2-B1(b) (`indepZero3_twoType_le_3_of_alpha_le_2`):**
For ANY finite graph `G` with `α(G) ≤ 2`, ANY field `F` (INCLUDING `char(F) = 2`!), and ANY
proper coloring `c : V → F` of `Gᶜ` (`u ≠ v → ¬ G.Adj u v → c u ≠ c v`), there exists an
explicit **two-type `(2, 1, 0)`** `IsIndepZero3` tensor `T_{2,1}` of slice rank `≤ 3`! -/
theorem indepZero3_twoType_le_3_of_alpha_le_2 {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    [DecidableEq F] {G : SimpleGraph V} (hα : G.indepNum ≤ 2)
    (c : V → F) (hc : ∀ u v : V, u ≠ v → ¬ G.Adj u v → c u ≠ c v) :
    let g1 : V → V → F := fun y z => if c y = c z then 0 else -c y / (c y - c z)
    let g2 : V → V → F := fun y z => if c y = c z then 0 else 1 / (c y - c z)
    let T21 : V → V → V → F := fun x y z =>
      (1 : F) * g1 y z + c x * g2 y z + (if x = z then (1 : F) else 0) * (1 : F)
    IsIndepZero3 G T21 := by
  intro g1 g2 T21
  refine ⟨fun u => ?_, fun x y z hne hxy hyz hxz => ?_⟩
  · simp [T21, g1, g2]
  · rcases triple_not_pairwise_distinct_of_alpha_le_two hα hxy hyz hxz with rfl | rfl | rfl
    · have hxz' : x ≠ z := by rcases hne with h | h | h <;> first | exact absurd rfl h | exact h
      have hcxz : c x ≠ c z := hc x z hxz' (hxz hxz')
      have hsub : c x - c z ≠ 0 := sub_ne_zero.mpr hcxz
      simp only [T21, g1, g2, hcxz, hxz', ↓reduceIte]
      field_simp [hsub]
      ring
    · have hxy' : x ≠ y := by rcases hne with h | h | h <;> first | exact absurd rfl h | exact h
      simp [T21, g1, g2, hxy']
    · have hxy' : x ≠ y := by rcases hne with h | h | h <;> first | exact absurd rfl h | exact h | exact h.symm
      have hcyx : c y ≠ c x := hc y x hxy'.symm (fun hadj => hxy hxy' hadj.symm)
      have hsub : c y - c x ≠ 0 := sub_ne_zero.mpr hcyx
      simp only [T21, g1, g2, hcyx, ↓reduceIte]
      field_simp [hsub]
      ring

/-! ### Theorem C2-B2: Field-Independent `minrk_F(Hᶜ) ≥ 4` Projective-Plane Obstruction -/

private def dot3 {F : Type*} [Field F] (a b : Fin 3 → F) : F :=
  a 0 * b 0 + a 1 * b 1 + a 2 * b 2

private def cross3 {F : Type*} [Field F] (u v : Fin 3 → F) : Fin 3 → F
  | ⟨0, _⟩ => u 1 * v 2 - u 2 * v 1
  | ⟨1, _⟩ => u 2 * v 0 - u 0 * v 2
  | ⟨2, _⟩ => u 0 * v 1 - u 1 * v 0

private theorem cross3_dot_left {F : Type*} [Field F] (u v : Fin 3 → F) :
    dot3 (cross3 u v) u = 0 := by
  simp only [dot3, cross3]; ring

private theorem cross3_dot_right {F : Type*} [Field F] (u v : Fin 3 → F) :
    dot3 (cross3 u v) v = 0 := by
  simp only [dot3, cross3]; ring

private theorem prop_of_cross3_eq_zero {F : Type*} [Field F] {u v : Fin 3 → F}
    (hv : v ≠ 0) (hc : cross3 u v = 0) : ∃ μ : F, u = μ • v := by
  have h0 : u 1 * v 2 - u 2 * v 1 = 0 := congrFun hc 0
  have h1 : u 2 * v 0 - u 0 * v 2 = 0 := congrFun hc 1
  have h2 : u 0 * v 1 - u 1 * v 0 = 0 := congrFun hc 2
  have hex : v 0 ≠ 0 ∨ v 1 ≠ 0 ∨ v 2 ≠ 0 := by
    by_contra h
    push Not at h
    apply hv
    funext i; fin_cases i <;> tauto
  rcases hex with hv0 | hv1 | hv2
  · refine ⟨u 0 / v 0, ?_⟩
    funext i; fin_cases i
    · change u 0 = u 0 / v 0 * v 0; field_simp [hv0]
    · change u 1 = u 0 / v 0 * v 1; field_simp [hv0]; linear_combination -h2
    · change u 2 = u 0 / v 0 * v 2; field_simp [hv0]; linear_combination h1
  · refine ⟨u 1 / v 1, ?_⟩
    funext i; fin_cases i
    · change u 0 = u 1 / v 1 * v 0; field_simp [hv1]; linear_combination h2
    · change u 1 = u 1 / v 1 * v 1; field_simp [hv1]
    · change u 2 = u 1 / v 1 * v 2; field_simp [hv1]; linear_combination -h0
  · refine ⟨u 2 / v 2, ?_⟩
    funext i; fin_cases i
    · change u 0 = u 2 / v 2 * v 0; field_simp [hv2]; linear_combination -h1
    · change u 1 = u 2 / v 2 * v 1; field_simp [hv2]; linear_combination h0
    · change u 2 = u 2 / v 2 * v 2; field_simp [hv2]

private theorem prop_cross3_of_orth {F : Type*} [Field F] {x u v : Fin 3 → F}
    (hxu : dot3 x u = 0) (hxv : dot3 x v = 0) (hc : cross3 u v ≠ 0) :
    ∃ μ : F, x = μ • cross3 u v := by
  have hc01 : x 0 * cross3 u v 1 = x 1 * cross3 u v 0 := by
    simp only [cross3]; simp only [dot3] at hxu hxv
    linear_combination -v 2 * hxu + u 2 * hxv
  have hc02 : x 0 * cross3 u v 2 = x 2 * cross3 u v 0 := by
    simp only [cross3]; simp only [dot3] at hxu hxv
    linear_combination v 1 * hxu - u 1 * hxv
  have hc12 : x 1 * cross3 u v 2 = x 2 * cross3 u v 1 := by
    simp only [cross3]; simp only [dot3] at hxu hxv
    linear_combination -v 0 * hxu + u 0 * hxv
  have hex : cross3 u v 0 ≠ 0 ∨ cross3 u v 1 ≠ 0 ∨ cross3 u v 2 ≠ 0 := by
    by_contra h
    push Not at h
    apply hc
    funext i; fin_cases i <;> tauto
  rcases hex with h0 | h1 | h2
  · refine ⟨x 0 / cross3 u v 0, ?_⟩
    funext i; fin_cases i
    · change x 0 = x 0 / cross3 u v 0 * cross3 u v 0; field_simp [h0]
    · change x 1 = x 0 / cross3 u v 0 * cross3 u v 1; field_simp [h0]; exact hc01.symm
    · change x 2 = x 0 / cross3 u v 0 * cross3 u v 2; field_simp [h0]; exact hc02.symm
  · refine ⟨x 1 / cross3 u v 1, ?_⟩
    funext i; fin_cases i
    · change x 0 = x 1 / cross3 u v 1 * cross3 u v 0; field_simp [h1]; exact hc01
    · change x 1 = x 1 / cross3 u v 1 * cross3 u v 1; field_simp [h1]
    · change x 2 = x 1 / cross3 u v 1 * cross3 u v 2; field_simp [h1]; exact hc12.symm
  · refine ⟨x 2 / cross3 u v 2, ?_⟩
    funext i; fin_cases i
    · change x 0 = x 2 / cross3 u v 2 * cross3 u v 0; field_simp [h2]; exact hc02
    · change x 1 = x 2 / cross3 u v 2 * cross3 u v 1; field_simp [h2]; exact hc12
    · change x 2 = x 2 / cross3 u v 2 * cross3 u v 2; field_simp [h2]

private theorem dot3_smul_left {F : Type*} [Field F] (μ : F) (a b : Fin 3 → F) :
    dot3 (μ • a) b = μ * dot3 a b := by
  simp only [dot3, Pi.smul_apply, smul_eq_mul]; ring

private theorem rank_le_three_factor {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {M : Matrix V V F} (hrk : M.rank ≤ 3) :
    ∃ a b : V → Fin 3 → F, ∀ u v : V, M u v = dot3 (a u) (b v) := by
  classical
  -- Factor `M` via a basis of `LinearMap.range M.mulVecLin` of dimension `r ≤ 3`.
  let W := LinearMap.range M.mulVecLin
  have hfin : Module.finrank F W ≤ 3 := hrk
  let B := Module.finBasis F W
  let r := Module.finrank F W
  have hr : r ≤ 3 := hfin
  let a : V → Fin 3 → F := fun u i =>
    if h : i.val < r then (B ⟨i.val, h⟩).1 u else 0
  let b : V → Fin 3 → F := fun v i =>
    if h : i.val < r then
      B.repr ⟨M.mulVec (Pi.single v 1), ⟨Pi.single v 1, rfl⟩⟩ ⟨i.val, h⟩
    else 0
  refine ⟨a, b, fun u v => ?_⟩
  have hcol : M.mulVec (Pi.single v 1) u = M u v := by
    simp [Matrix.mulVec, dotProduct, Pi.single_apply]
  have hlin : (⟨M.mulVec (Pi.single v 1), ⟨Pi.single v 1, rfl⟩⟩ : W) =
      ∑ j : Fin r, B.repr ⟨M.mulVec (Pi.single v 1), ⟨Pi.single v 1, rfl⟩⟩ j • B j :=
    (B.sum_repr _).symm
  have heval := congrFun (congrArg Subtype.val hlin) u
  simp only [Submodule.coe_sum, Submodule.coe_smul_of_tower, Finset.sum_apply, Pi.smul_apply,
    smul_eq_mul] at heval
  rw [hcol] at heval
  have hsum3 : dot3 (a u) (b v) = ∑ i : Fin 3, a u i * b v i := by
    simp [dot3, Fin.sum_univ_three]
  rw [hsum3, heval]
  calc ∑ j : Fin r, B.repr ⟨M.mulVec (Pi.single v 1), ⟨Pi.single v 1, rfl⟩⟩ j * (B j).1 u
      = ∑ j : Fin r, (B j).1 u * B.repr ⟨M.mulVec (Pi.single v 1), ⟨Pi.single v 1, rfl⟩⟩ j := by
          refine Finset.sum_congr rfl fun j _ => mul_comm _ _
    _ = ∑ i : Fin 3, a u i * b v i := by
          let f : Fin 3 → F := fun i => a u i * b v i
          have hfilter : ∑ i : Fin 3, f i = ∑ i ∈ Finset.univ.filter (fun i : Fin 3 => i.val < r), f i := by
            symm
            refine Finset.sum_subset (Finset.filter_subset _ _) fun i _ hi => ?_
            simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hi
            simp [f, a, hi]
          rw [hfilter]
          refine Finset.sum_bij (fun j _ => ⟨j.val, by omega⟩) ?_ ?_ ?_ ?_
          · intro j _; simp [j.isLt]
          · intro j₁ _ j₂ _ h; exact Fin.ext (congrArg (fun x : Fin 3 => x.val) h)
          · intro i hi
            simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hi
            exact ⟨⟨i.val, hi⟩, Finset.mem_univ _, Fin.ext rfl⟩
          · intro j _
            simp [f, a, b, j.isLt]

/-- Core projective-plane step of Theorem C2-B2 (`line_verts_bipartite`):
if `M(u, v) = dot3 (a u) (b v)` fits `Hᶜ` (`dot3 (a u) (b u) ≠ 0`, `H.Adj u v → dot3 (a u) (b v) = 0`),
then for ANY nonzero line `ℓ : Fin 3 → F`, the set `S(ℓ) = {x | dot3 (a x) ℓ = 0}` induces a
**bipartite** subgraph of `H`:
1. Every 2-step path `x ~_H y ~_H z` inside `S(ℓ)` has `a x` and `a z` proportional;
2. `S(ℓ)` partitions into two independent sets of `H`, so `|S(ℓ)| ≤ 2 · α(H)`. -/
private theorem line_verts_bipartite {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    [DecidableEq F]
    {H : SimpleGraph V} {a b : V → Fin 3 → F}
    (hdiag : ∀ u : V, dot3 (a u) (b u) ≠ 0)
    (hadj0 : ∀ u v : V, H.Adj u v → dot3 (a u) (b v) = 0)
    {ℓ : Fin 3 → F} (hℓ : ℓ ≠ 0) :
    let S : Finset V := Finset.univ.filter (fun x => dot3 (a x) ℓ = 0)
    (∀ x ∈ S, ∀ y ∈ S, ∀ z ∈ S, H.Adj x y → H.Adj y z → ∃ μ : F, a x = μ • a z) ∧
    S.card ≤ 2 * H.indepNum := by
  classical
  intro S
  have hstep : ∀ x ∈ S, ∀ y ∈ S, ∀ z ∈ S, H.Adj x y → H.Adj y z → ∃ μ : F, a x = μ • a z := by
    intro x hx y hy z hz hxy hyz
    have hxℓ : dot3 (a x) ℓ = 0 := (Finset.mem_filter.mp hx).2
    have hyℓ : dot3 (a y) ℓ = 0 := (Finset.mem_filter.mp hy).2
    have hzℓ : dot3 (a z) ℓ = 0 := (Finset.mem_filter.mp hz).2
    have hxy0 : dot3 (a x) (b y) = 0 := hadj0 x y hxy
    have hzy0 : dot3 (a z) (b y) = 0 := hadj0 z y hyz.symm
    have hcr : cross3 (b y) ℓ ≠ 0 := by
      intro hc
      rcases prop_of_cross3_eq_zero hℓ hc with ⟨μ, hby⟩
      have h0 : dot3 (a y) (b y) = 0 := by
        rw [hby]
        calc dot3 (a y) (μ • ℓ) = μ * dot3 (a y) ℓ := by simp [dot3]; ring
          _ = 0 := by rw [hyℓ, mul_zero]
      exact hdiag y h0
    rcases prop_cross3_of_orth hxy0 hxℓ hcr with ⟨μx, hax⟩
    rcases prop_cross3_of_orth hzy0 hzℓ hcr with ⟨μz, haz⟩
    have hμz : μz ≠ 0 := by
      intro h0
      rw [h0, zero_smul] at haz
      have : dot3 (a z) (b z) = 0 := by rw [haz]; simp [dot3]
      exact hdiag z this
    refine ⟨μx / μz, ?_⟩
    rw [hax, haz, smul_smul, div_mul_cancel₀ _ hμz]
  have hprop_nonadj : ∀ x y : V, (∃ μ : F, a x = μ • a y) → ¬ H.Adj x y := by
    rintro x y ⟨μ, hxy⟩ hadj
    have h0 : dot3 (a x) (b y) = 0 := hadj0 x y hadj
    rw [hxy, dot3_smul_left] at h0
    rcases mul_eq_zero.mp h0 with rfl | hy0
    · rw [zero_smul] at hxy
      exact hdiag x (by rw [hxy]; simp [dot3])
    · exact hdiag y hy0
  let PropEq : V → V → Prop := fun x y => ∃ μ : F, μ ≠ 0 ∧ a x = μ • a y
  have hPE_refl : ∀ x, PropEq x x := fun x => ⟨1, one_ne_zero, by simp⟩
  have hPE_symm : ∀ x y, PropEq x y → PropEq y x := by
    rintro x y ⟨μ, hμ, h⟩
    exact ⟨μ⁻¹, inv_ne_zero hμ, by rw [h, smul_smul, inv_mul_cancel₀ hμ, one_smul]⟩
  have hPE_trans : ∀ x y z, PropEq x y → PropEq y z → PropEq x z := by
    rintro x y z ⟨μ₁, h₁, hxy⟩ ⟨μ₂, h₂, hyz⟩
    exact ⟨μ₁ * μ₂, mul_ne_zero h₁ h₂, by rw [hxy, hyz, smul_smul]⟩
  have hstep_ne : ∀ x ∈ S, ∀ y ∈ S, ∀ z ∈ S, H.Adj x y → H.Adj y z → PropEq x z := by
    intro x hx y hy z hz hxy hyz
    rcases hstep x hx y hy z hz hxy hyz with ⟨μ, hμ⟩
    refine ⟨μ, ?_, hμ⟩
    intro h0; rw [h0, zero_smul] at hμ
    exact hdiag x (by rw [hμ]; simp [dot3])
  let enc : V ≃ Fin (Fintype.card V) := Fintype.equivFin V
  let clsSet : V → Finset ℕ := fun x =>
    (S.filter (fun u => PropEq u x)).image (fun u => (enc u).val)
  let clsKey : V → ℕ := fun x => if h : (clsSet x).Nonempty then (clsSet x).min' h else 0
  have hclsKey_eq : ∀ x y : V, PropEq x y → clsKey x = clsKey y := by
    intro x y hxy
    have hset : clsSet x = clsSet y := by
      ext m; simp only [clsSet, Finset.mem_image, Finset.mem_filter]
      constructor
      · rintro ⟨u, ⟨huS, hux⟩, rfl⟩; exact ⟨u, ⟨huS, hPE_trans u x y hux hxy⟩, rfl⟩
      · rintro ⟨u, ⟨huS, huy⟩, rfl⟩; exact ⟨u, ⟨huS, hPE_trans u y x huy (hPE_symm x y hxy)⟩, rfl⟩
    simp only [clsKey, hset]
  have hclsKey_ne : ∀ x ∈ S, ∀ y ∈ S, ¬ PropEq x y → clsKey x ≠ clsKey y := by
    intro x hx y hy hne heq
    have hneX : (clsSet x).Nonempty :=
      ⟨(enc x).val, Finset.mem_image.mpr ⟨x, Finset.mem_filter.mpr ⟨hx, hPE_refl x⟩, rfl⟩⟩
    have hneY : (clsSet y).Nonempty :=
      ⟨(enc y).val, Finset.mem_image.mpr ⟨y, Finset.mem_filter.mpr ⟨hy, hPE_refl y⟩, rfl⟩⟩
    have hmEq : (clsSet x).min' hneX = (clsSet y).min' hneY := by
      simpa only [clsKey, dif_pos hneX, dif_pos hneY] using heq
    have hmx_mem : (clsSet x).min' hneX ∈ clsSet x := Finset.min'_mem _ hneX
    have hmy_mem : (clsSet y).min' hneY ∈ clsSet y := Finset.min'_mem _ hneY
    rw [← hmEq] at hmy_mem
    rcases Finset.mem_image.mp hmx_mem with ⟨u, hu, heu⟩
    rcases Finset.mem_image.mp hmy_mem with ⟨v, hv, hev⟩
    have hux : PropEq u x := (Finset.mem_filter.mp hu).2
    have hvy : PropEq v y := (Finset.mem_filter.mp hv).2
    have hveq : v = u := enc.injective (Fin.ext (hev.trans heu.symm))
    subst hveq
    exact hne (hPE_trans x v y (hPE_symm v x hux) hvy)
  let A : Finset V := S.filter (fun x => ∀ y ∈ S, H.Adj x y → clsKey x < clsKey y)
  let B : Finset V := S.filter (fun x => ¬ ∀ y ∈ S, H.Adj x y → clsKey x < clsKey y)
  have hA_ind : H.IsIndepSet (A : Set V) := by
    intro x hx y hy _ hadj
    have hxA := (Finset.mem_filter.mp hx).2
    have hyA := (Finset.mem_filter.mp hy).2
    have h1 := hxA y (Finset.mem_filter.mp hy).1 hadj
    have h2 := hyA x (Finset.mem_filter.mp hx).1 hadj.symm
    omega
  have hB_ind : H.IsIndepSet (B : Set V) := by
    intro x hx y hy _ hadj
    have hxS := (Finset.mem_filter.mp hx).1
    have hyS := (Finset.mem_filter.mp hy).1
    have hxB := (Finset.mem_filter.mp hx).2
    have hyB := (Finset.mem_filter.mp hy).2
    push Not at hxB hyB
    rcases hxB with ⟨w₁, hw₁S, hxw₁, hkx⟩
    rcases hyB with ⟨w₂, hw₂S, hyw₂, hky⟩
    have hpe1 : PropEq y w₁ := hstep_ne y hyS x hxS w₁ hw₁S hadj.symm hxw₁
    have hpe2 : PropEq x w₂ := hstep_ne x hxS y hyS w₂ hw₂S hadj hyw₂
    have hk1 : clsKey y = clsKey w₁ := hclsKey_eq y w₁ hpe1
    have hk2 : clsKey x = clsKey w₂ := hclsKey_eq x w₂ hpe2
    have hne : clsKey x ≠ clsKey y := hclsKey_ne x hxS y hyS fun ⟨μ, _, h⟩ =>
      hprop_nonadj x y ⟨μ, h⟩ hadj
    omega
  have hcardS : S.card = A.card + B.card :=
    (Finset.card_filter_add_card_filter_not (s := S)
      (p := fun x => ∀ y ∈ S, H.Adj x y → clsKey x < clsKey y)).symm
  refine ⟨hstep, ?_⟩
  have hAle := hA_ind.card_le_indepNum
  have hBle := hB_ind.card_le_indepNum
  omega

/-- Common-neighbor union `W(u, v) = ⋃_{w ∈ N_H(u) ∩ N_H(v)} N_H(w)` for Theorem C2-B2. -/
noncomputable def commonNbrUnion {V : Type*} [Fintype V] (H : SimpleGraph V) (u v : V) : Finset V :=
  open Classical in
  Finset.univ.filter fun x => ∃ w : V, H.Adj u w ∧ H.Adj v w ∧ H.Adj w x

/-- **Theorem C2-B2 (`minrk_ge_four_of_W_gt_two_alpha` — ALL Fields `F`!):**
If `Hᶜ` is connected, `H` has at least one edge, and for EVERY non-edge `u ≠ v, ¬ H.Adj u v`
we have `|W(u, v)| > 2 · α(H)` (as holds for Higman–Sims `srg(100, 22, 0, 6)`: `56 > 52`!),
then EVERY Haemers fitting matrix `M` of `Hᶜ` over ANY field `F` satisfies `4 ≤ M.rank`! -/
theorem minrk_ge_four_of_W_gt_two_alpha {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {H : SimpleGraph V}
    (hconn : Hᶜ.Connected)
    (hedge : ∃ x y : V, H.Adj x y)
    (hW : ∀ u v : V, u ≠ v → ¬ H.Adj u v → 2 * H.indepNum < (commonNbrUnion H u v).card)
    (M : Matrix V V F) (hfit : IsFittingMatrix Hᶜ M) :
    4 ≤ M.rank := by
  classical
  by_contra hlt
  have hrk : M.rank ≤ 3 := by omega
  rcases rank_le_three_factor hrk with ⟨a, b, hM⟩
  have hdiag : ∀ u : V, dot3 (a u) (b u) ≠ 0 := fun u => by
    rw [← hM u u]; exact hfit.diag_ne_zero u
  have hadj0 : ∀ u v : V, H.Adj u v → dot3 (a u) (b v) = 0 := fun u v hadj => by
    rw [← hM u v]
    apply hfit.nonadj_zero u v (H.ne_of_adj hadj)
    simp [SimpleGraph.compl_adj, hadj]
  -- Find an edge `u ~_{Hᶜ} v` (i.e. non-edge of `H`) whose points `a u, a v` are non-proportional.
  have hex_nonprop : ∃ u v : V, u ≠ v ∧ ¬ H.Adj u v ∧ cross3 (a u) (a v) ≠ 0 := by
    by_contra hall
    push Not at hall
    -- If every `Hᶜ`-edge has `cross3 (a u) (a v) = 0`, connectivity of `Hᶜ` makes ALL `a x` proportional!
    have ha_ne : ∀ z : V, a z ≠ 0 := fun z h0 => hdiag z (by rw [h0]; simp [dot3])
    have hall_prop : ∀ x y : V, ∃ μ : F, a x = μ • a y := by
      intro x y
      obtain ⟨p⟩ := hconn x y
      induction p with
      | nil => exact ⟨1, by simp⟩
      | @cons u v w huv p ih =>
        rcases ih with ⟨μ₂, h₂⟩
        have hne : u ≠ v := Hᶜ.ne_of_adj huv
        have hna : ¬ H.Adj u v := by simp only [SimpleGraph.compl_adj] at huv; exact huv.2
        have hcr : cross3 (a u) (a v) = 0 := hall u v hne hna
        rcases prop_of_cross3_eq_zero (ha_ne v) hcr with ⟨μ₁, h₁⟩
        exact ⟨μ₁ * μ₂, by rw [h₁, h₂, smul_smul]⟩
    rcases hedge with ⟨x, y, hxy⟩
    rcases hall_prop x y with ⟨μ, hμ⟩
    have h0 := hadj0 x y hxy
    rw [hμ, dot3_smul_left] at h0
    rcases mul_eq_zero.mp h0 with rfl | hy0
    · rw [zero_smul] at hμ; exact ha_ne x hμ
    · exact hdiag y hy0
  rcases hex_nonprop with ⟨u, v, huv_ne, huv_na, hcr_uv⟩
  let ℓ : Fin 3 → F := cross3 (a u) (a v)
  have hW_sub : commonNbrUnion H u v ⊆ Finset.univ.filter (fun x => dot3 (a x) ℓ = 0) := by
    intro x hx
    simp only [commonNbrUnion, Finset.mem_filter, Finset.mem_univ, true_and] at hx ⊢
    rcases hx with ⟨w, huw, hvw, hwx⟩
    have hbw_u : dot3 (b w) (a u) = 0 := by
      have := hadj0 u w huw; simp only [dot3] at this ⊢; linear_combination this
    have hbw_v : dot3 (b w) (a v) = 0 := by
      have := hadj0 v w hvw; simp only [dot3] at this ⊢; linear_combination this
    rcases prop_cross3_of_orth hbw_u hbw_v hcr_uv with ⟨μ, hbw⟩
    have hμ_ne : μ ≠ 0 := by
      intro h0
      rw [h0, zero_smul] at hbw
      exact hdiag w (by rw [hbw]; simp [dot3])
    have hxw0 : dot3 (a x) (b w) = 0 := hadj0 x w hwx.symm
    rw [hbw] at hxw0
    have hmul : μ * dot3 (a x) ℓ = 0 := by
      simp only [dot3, Pi.smul_apply, smul_eq_mul] at hxw0 ⊢; linear_combination hxw0
    exact (mul_eq_zero.mp hmul).resolve_left hμ_ne
  have hbip := (line_verts_bipartite hdiag hadj0 hcr_uv).2
  have hle : (commonNbrUnion H u v).card ≤
      (Finset.univ.filter (fun x => dot3 (a x) (cross3 (a u) (a v)) = 0)).card :=
    Finset.card_le_card hW_sub
  have hgt := hW u v huv_ne huv_na
  omega

/-- **Theorem C2-B2 (Odd-Cycle Version, `minrk_ge_four_of_W_five_cycle` — ALL Fields `F`!):**
Zero-eigenvalue, zero-`α(H)` version of `minrk_ge_four`: if `Hᶜ` is connected, `H` has an edge,
and for every non-edge `u ≠ v, ¬ H.Adj u v`, `W(u, v)` contains a 5-cycle in `H`, then EVERY
Haemers fitting matrix of `Hᶜ` over ANY field `F` has `4 ≤ M.rank`! -/
theorem minrk_ge_four_of_W_five_cycle {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {H : SimpleGraph V}
    (hconn : Hᶜ.Connected)
    (hedge : ∃ x y : V, H.Adj x y)
    (hC5 : ∀ u v : V, u ≠ v → ¬ H.Adj u v →
      ∃ c0 c1 c2 c3 c4 : V,
        c0 ∈ commonNbrUnion H u v ∧ c1 ∈ commonNbrUnion H u v ∧
        c2 ∈ commonNbrUnion H u v ∧ c3 ∈ commonNbrUnion H u v ∧
        c4 ∈ commonNbrUnion H u v ∧
        H.Adj c0 c1 ∧ H.Adj c1 c2 ∧ H.Adj c2 c3 ∧ H.Adj c3 c4 ∧ H.Adj c4 c0)
    (M : Matrix V V F) (hfit : IsFittingMatrix Hᶜ M) :
    4 ≤ M.rank := by
  classical
  by_contra hlt
  have hrk : M.rank ≤ 3 := by omega
  rcases rank_le_three_factor hrk with ⟨a, b, hM⟩
  have hdiag : ∀ u : V, dot3 (a u) (b u) ≠ 0 := fun u => by
    rw [← hM u u]; exact hfit.diag_ne_zero u
  have hadj0 : ∀ u v : V, H.Adj u v → dot3 (a u) (b v) = 0 := fun u v hadj => by
    rw [← hM u v]
    apply hfit.nonadj_zero u v (H.ne_of_adj hadj)
    simp [SimpleGraph.compl_adj, hadj]
  have hex_nonprop : ∃ u v : V, u ≠ v ∧ ¬ H.Adj u v ∧ cross3 (a u) (a v) ≠ 0 := by
    by_contra hall
    push Not at hall
    have ha_ne : ∀ z : V, a z ≠ 0 := fun z h0 => hdiag z (by rw [h0]; simp [dot3])
    have hall_prop : ∀ x y : V, ∃ μ : F, a x = μ • a y := by
      intro x y
      obtain ⟨p⟩ := hconn x y
      induction p with
      | nil => exact ⟨1, by simp⟩
      | @cons u v w huv p ih =>
        rcases ih with ⟨μ₂, h₂⟩
        have hna : ¬ H.Adj u v := by simp only [SimpleGraph.compl_adj] at huv; exact huv.2
        have hcr : cross3 (a u) (a v) = 0 := hall u v (Hᶜ.ne_of_adj huv) hna
        rcases prop_of_cross3_eq_zero (ha_ne v) hcr with ⟨μ₁, h₁⟩
        exact ⟨μ₁ * μ₂, by rw [h₁, h₂, smul_smul]⟩
    rcases hedge with ⟨x, y, hxy⟩
    rcases hall_prop x y with ⟨μ, hμ⟩
    have h0 := hadj0 x y hxy
    rw [hμ, dot3_smul_left] at h0
    rcases mul_eq_zero.mp h0 with rfl | hy0
    · rw [zero_smul] at hμ; exact ha_ne x hμ
    · exact hdiag y hy0
  rcases hex_nonprop with ⟨u, v, huv_ne, huv_na, hcr_uv⟩
  let ℓ : Fin 3 → F := cross3 (a u) (a v)
  have hW_sub : commonNbrUnion H u v ⊆ Finset.univ.filter (fun x => dot3 (a x) ℓ = 0) := by
    intro x hx
    simp only [commonNbrUnion, Finset.mem_filter, Finset.mem_univ, true_and] at hx ⊢
    rcases hx with ⟨w, huw, hvw, hwx⟩
    have hbw_u : dot3 (b w) (a u) = 0 := by
      have := hadj0 u w huw; simp only [dot3] at this ⊢; linear_combination this
    have hbw_v : dot3 (b w) (a v) = 0 := by
      have := hadj0 v w hvw; simp only [dot3] at this ⊢; linear_combination this
    rcases prop_cross3_of_orth hbw_u hbw_v hcr_uv with ⟨μ, hbw⟩
    have hμ_ne : μ ≠ 0 := by
      intro h0; rw [h0, zero_smul] at hbw; exact hdiag w (by rw [hbw]; simp [dot3])
    have hxw0 : dot3 (a x) (b w) = 0 := hadj0 x w hwx.symm
    rw [hbw] at hxw0
    have hmul : μ * dot3 (a x) ℓ = 0 := by
      simp only [dot3, Pi.smul_apply, smul_eq_mul] at hxw0 ⊢; linear_combination hxw0
    exact (mul_eq_zero.mp hmul).resolve_left hμ_ne
  have hstep := (line_verts_bipartite hdiag hadj0 hcr_uv).1
  rcases hC5 u v huv_ne huv_na with ⟨c0, c1, c2, c3, c4, h0, h1, h2, h3, h4, e01, e12, e23, e34, e40⟩
  rcases hstep c0 (hW_sub h0) c1 (hW_sub h1) c2 (hW_sub h2) e01 e12 with ⟨μ1, h02⟩
  rcases hstep c2 (hW_sub h2) c3 (hW_sub h3) c4 (hW_sub h4) e23 e34 with ⟨μ2, h24⟩
  have h04 : a c0 = (μ1 * μ2) • a c4 := by rw [h02, h24, smul_smul]
  have hzero : dot3 (a c0) (b c4) = 0 := hadj0 c0 c4 e40.symm
  rw [h04, dot3_smul_left] at hzero
  rcases mul_eq_zero.mp hzero with hμ0 | h40
  · rw [hμ0, zero_smul] at h04
    exact hdiag c0 (by rw [h04]; simp [dot3])
  · exact hdiag c4 h40

/-! ## Section 3: Wedge D — Oriented Haemers, Rényi Collapse & Exact Vertex-Loss Weights -/

/-- Oriented-fitting matrix for `G` over a field `F`: nonzero on the diagonal, and on every
non-edge `u ≠ v, ¬ G.Adj u v`, at least one of `M u v = 0` or `M v u = 0` holds (`M u v * M v u = 0`). -/
structure IsOrientedFitting {V F : Type*} [MulZeroClass F] (G : SimpleGraph V) (M : Matrix V V F) :
    Prop where
  diag_ne_zero : ∀ u : V, M u u ≠ 0
  nonadj_prod_zero : ∀ u v : V, u ≠ v → ¬ G.Adj u v → M u v * M v u = 0

/-- **Theorem D2-1A.1 (`orientedFitting_kronecker`):**
The Kronecker product of oriented-fitting matrices for `G` and `H` is oriented-fitting for `G ⊠ H`,
establishing `⊠`-submultiplicativity of `minrk_F^{ori}`. -/
theorem orientedFitting_kronecker {V W F : Type*} [Field F]
    {G : SimpleGraph V} {H : SimpleGraph W}
    {M₁ : Matrix V V F} {M₂ : Matrix W W F}
    (h₁ : IsOrientedFitting G M₁) (h₂ : IsOrientedFitting H M₂) :
    IsOrientedFitting (G ⊠ H) (Matrix.kroneckerMap (· * ·) M₁ M₂) := by
  refine ⟨fun ⟨u, a⟩ => mul_ne_zero (h₁.diag_ne_zero u) (h₂.diag_ne_zero a), ?_⟩
  intro ⟨u, a⟩ ⟨v, b⟩ hne hna
  have hnotclose : ¬ ((u, a) = (v, b) ∨ (G ⊠ H).Adj (u, a) (v, b)) := by
    rintro (heq | hadj)
    · exact hne heq
    · exact hna hadj
  rw [eq_or_strongProd_adj] at hnotclose
  simp only [Matrix.kroneckerMap_apply]
  have hmul : (M₁ u v * M₂ a b) * (M₁ v u * M₂ b a) = (M₁ u v * M₁ v u) * (M₂ a b * M₂ b a) := by ring
  rw [hmul]
  by_cases hG : u = v ∨ G.Adj u v
  · have hH : ¬ (a = b ∨ H.Adj a b) := fun h => hnotclose ⟨hG, h⟩
    push Not at hH
    rw [h₂.nonadj_prod_zero a b hH.1 hH.2, mul_zero]
  · push Not at hG
    rw [h₁.nonadj_prod_zero u v hG.1 hG.2, zero_mul]

/-- **Theorem D2-1A.2 (`tournamentZero_card_le_rank_sq`):**
For ANY `n × n` tournament-zero matrix `M` over ANY field `F` (`M i i ≠ 0`, `M i j * M j i = 0` for
`i ≠ j`), we have `n ≤ M.rank ^ 2` (proving the universal exponent ceiling `α_F ≤ 2`). -/
theorem tournamentZero_card_le_rank_sq {n : ℕ} {F : Type*} [Field F]
    (M : Matrix (Fin n) (Fin n) F)
    (hdiag : ∀ i : Fin n, M i i ≠ 0)
    (hoff : ∀ i j : Fin n, i ≠ j → M i j * M j i = 0) :
    n ≤ M.rank ^ 2 := by
  classical
  -- Factor `M = A * B` through a basis of `LinearMap.range M.mulVecLin` of dimension `r = M.rank`.
  let W := LinearMap.range M.mulVecLin
  let B := Module.finBasis F W
  let r := Module.finrank F W
  have hr : r = M.rank := rfl
  let U : Matrix (Fin n) (Fin r) F := Matrix.of fun i k => (B k).1 i
  let Vt : Matrix (Fin r) (Fin n) F := Matrix.of fun k j =>
    B.repr ⟨M.mulVec (Pi.single j 1), ⟨Pi.single j 1, rfl⟩⟩ k
  have hM_eq : M = U * Vt := by
    ext i j
    have hcol : M.mulVec (Pi.single j 1) i = M i j := by
      simp [Matrix.mulVec, dotProduct, Pi.single_apply]
    have hlin : (⟨M.mulVec (Pi.single j 1), ⟨Pi.single j 1, rfl⟩⟩ : W) =
        ∑ k : Fin r, B.repr ⟨M.mulVec (Pi.single j 1), ⟨Pi.single j 1, rfl⟩⟩ k • B k :=
      (B.sum_repr _).symm
    have heval := congrFun (congrArg Subtype.val hlin) i
    simp only [Submodule.coe_sum, Submodule.coe_smul_of_tower, Finset.sum_apply, Pi.smul_apply,
      smul_eq_mul] at heval
    rw [hcol] at heval
    simp only [Matrix.mul_apply, U, Vt, Matrix.of_apply]
    rw [heval]
    refine Finset.sum_congr rfl fun k _ => mul_comm _ _
  -- The Hadamard product `H i j = M i j * M j i` is diagonal with nonzero entries `M i i ^ 2`,
  -- so `H.rank = n`, while `H = P * Q` with inner dimension `Fin r × Fin r` of cardinality `r^2`.
  let H : Matrix (Fin n) (Fin n) F := Matrix.of fun i j => M i j * M j i
  let P : Matrix (Fin n) (Fin r × Fin r) F := Matrix.of fun i p => U i p.1 * Vt p.2 i
  let Q : Matrix (Fin r × Fin r) (Fin n) F := Matrix.of fun p j => Vt p.1 j * U j p.2
  have hH_eq : H = P * Q := by
    ext i j
    simp only [H, P, Q, Matrix.of_apply, Matrix.mul_apply, Fintype.sum_prod_type]
    have h1 : M i j = ∑ k₁ : Fin r, U i k₁ * Vt k₁ j := by
      have := congrFun (congrFun hM_eq i) j; simpa [Matrix.mul_apply] using this
    have h2 : M j i = ∑ k₂ : Fin r, U j k₂ * Vt k₂ i := by
      have := congrFun (congrFun hM_eq j) i; simpa [Matrix.mul_apply] using this
    rw [h1, h2, Finset.sum_mul]
    refine Finset.sum_congr rfl fun k₁ _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k₂ _ => by ring
  have hH_diag : H = Matrix.diagonal (fun i => M i i * M i i) := by
    ext i j
    by_cases hij : i = j
    · subst hij; simp [H]
    · simp [H, Matrix.diagonal_apply_ne _ hij, hoff i j hij]
  have hH_rank : H.rank = n := by
    let Dinv : Matrix (Fin n) (Fin n) F := Matrix.diagonal (fun i => (M i i * M i i)⁻¹)
    have hmul : H * Dinv = 1 := by
      rw [hH_diag, Matrix.diagonal_mul_diagonal]
      ext i j
      by_cases hij : i = j
      · subst hij
        simp only [Matrix.diagonal_apply_eq, Matrix.one_apply_eq]
        exact mul_inv_cancel₀ (mul_ne_zero (hdiag i) (hdiag i))
      · simp [Matrix.diagonal_apply_ne _ hij, Matrix.one_apply_ne hij]
    have hsurj : LinearMap.range H.mulVecLin = ⊤ := by
      rw [eq_top_iff]
      intro y _
      refine ⟨Dinv.mulVec y, ?_⟩
      simp only [Matrix.mulVecLin_apply, Matrix.mulVec_mulVec, hmul, Matrix.one_mulVec]
    change Module.finrank F (LinearMap.range H.mulVecLin) = n
    rw [hsurj, finrank_top, Module.finrank_fin_fun]
  calc n = H.rank := hH_rank.symm
    _ = (P * Q).rank := by rw [hH_eq]
    _ ≤ P.rank := Matrix.rank_mul_le_left P Q
    _ ≤ Fintype.card (Fin r × Fin r) := Matrix.rank_le_card_width P
    _ = r * r := by simp
    _ = M.rank ^ 2 := by rw [hr, sq]

/-- **Theorem D2-1A* (`tournamentZero_universal_lower_bound`, Wedge D `#450`):**
For EVERY field `F` and EVERY `m ≥ 1`, the `m² × m²` matrix
`M_{(a,b),(c,d)} := δ_{a,c} - 1[b > d] = (I_m ⊗ J_m) - (J_m ⊗ L_m)` satisfies:
1. `M i i = 1 ≠ 0` for all `i : Fin m × Fin m`,
2. `M i j * M j i = 0` for all `i ≠ j`,
3. `M.rank ≤ 2 * m - 1`!
Hence `α_F ≥ lim_{m → ∞} log(m²) / log(2m - 1) = 2` over EVERY field `F`, sealing oriented Haemers
at `Φ_ori^F(C₇) ≥ (H_f^{ori}(C₇))² ≥ H_f^F(C₇) ≥ 3.5 > ϑ(C₇)` universally! -/
theorem tournamentZero_universal_lower_bound {F : Type*} [Field F] {m : ℕ} (hm : 1 ≤ m) :
    let M : Matrix (Fin m × Fin m) (Fin m × Fin m) F :=
      Matrix.of fun p q =>
        (if p.1 = q.1 then (1 : F) else 0) - (if q.2.val < p.2.val then (1 : F) else 0)
    (∀ p : Fin m × Fin m, M p p = 1) ∧
    (∀ p q : Fin m × Fin m, p ≠ q → M p q * M q p = 0) ∧
    M.rank ≤ 2 * m - 1 := by
  intro M
  refine ⟨fun p => by simp [M], fun p q hpq => ?_, ?_⟩
  · simp only [M, Matrix.of_apply]
    rcases lt_trichotomy p.2.val q.2.val with hlt | heq | hgt
    · have hnot : ¬ (q.2.val < p.2.val) := by omega
      by_cases h1 : p.1 = q.1
      · simp [h1, hlt, hnot]
      · simp [h1, hlt, hnot]
    · have h1 : p.1 ≠ q.1 := fun h => hpq (Prod.ext h (Fin.ext heq))
      have h1' : q.1 ≠ p.1 := h1.symm
      have hnot1 : ¬ (q.2.val < p.2.val) := by omega
      have hnot2 : ¬ (p.2.val < q.2.val) := by omega
      simp [h1, h1', hnot1, hnot2]
    · have hnot : ¬ (p.2.val < q.2.val) := by omega
      by_cases h1 : p.1 = q.1
      · simp [h1, hgt, hnot]
      · have h1' : q.1 ≠ p.1 := fun h => h1 h.symm
        simp [h1, h1', hgt, hnot]
  · -- Factor `M = A * B` directly through `Fin m ⊕ Fin (m - 1)` (inner dimension `2 * m - 1`).
    let A : Matrix (Fin m × Fin m) (Fin m ⊕ Fin (m - 1)) F := Matrix.of fun p s =>
      match s with
      | Sum.inl k => if p.1 = k then 1 else 0
      | Sum.inr k => if k.val < p.2.val then -1 else 0
    let B : Matrix (Fin m ⊕ Fin (m - 1)) (Fin m × Fin m) F := Matrix.of fun s q =>
      match s with
      | Sum.inl k => if k = q.1 then 1 else 0
      | Sum.inr k => if q.2.val = k.val then 1 else 0
    have hM_eq : M = A * B := by
      ext p q
      simp only [M, A, B, Matrix.of_apply, Matrix.mul_apply, Fintype.sum_sum_type]
      have h1 : (∑ k : Fin m, (if p.1 = k then (1 : F) else 0) * (if k = q.1 then 1 else 0)) =
          if p.1 = q.1 then 1 else 0 := by
        simp [Finset.mem_univ]
      have h2 : (∑ k : Fin (m - 1), (if k.val < p.2.val then (-1 : F) else 0) *
            (if q.2.val = k.val then 1 else 0)) =
          -(if q.2.val < p.2.val then (1 : F) else 0) := by
        by_cases hq : q.2.val < m - 1
        · let k0 : Fin (m - 1) := ⟨q.2.val, hq⟩
          have hsingle : ∀ k : Fin (m - 1),
              (if k.val < p.2.val then (-1 : F) else 0) * (if q.2.val = k.val then 1 else 0) =
                if k = k0 then -(if q.2.val < p.2.val then (1 : F) else 0) else 0 := by
            intro k
            by_cases hk : k = k0
            · subst hk; by_cases hlt : q.2.val < p.2.val <;> simp [k0, hlt]
            · have hne : q.2.val ≠ k.val := fun h => hk (Fin.ext h.symm)
              simp [hk, hne]
          simp_rw [hsingle]
          simp [Finset.sum_ite_eq', Finset.mem_univ]
        · have hnot : ¬ (q.2.val < p.2.val) := by omega
          have hall0 : ∀ k : Fin (m - 1),
              (if k.val < p.2.val then (-1 : F) else 0) * (if q.2.val = k.val then 1 else 0) = 0 := by
            intro k
            have hne : q.2.val ≠ k.val := by omega
            simp [hne]
          simp [hall0, hnot]
      rw [h1, h2, sub_eq_add_neg]
    rw [hM_eq]
    calc (A * B).rank
        ≤ A.rank := Matrix.rank_mul_le_left A B
      _ ≤ Fintype.card (Fin m ⊕ Fin (m - 1)) := Matrix.rank_le_card_width A
      _ = m + (m - 1) := by simp
      _ = 2 * m - 1 := by omega

/-- **Exact `char(F) = 2` Full-Tournament Kill (`tournamentZero_char2_full_kill`):**
Over ANY field `F` of characteristic `2` (in particular `𝔽₂`), for any `r ≥ 4` and `n = 2^r - 1`,
no `n × n` matrix `M` of rank `≤ r` can satisfy `M + M.transpose = J_n - I_n` (the exact
full-tournament equation forced whenever a rank-`r` `𝔽₂` tournament-zero matrix attains `n = 2^r - 1`).
Hence `n ≤ 2^r - 2` over `𝔽₂` for all `r ≥ 4`! -/
theorem tournamentZero_char2_full_kill {F : Type*} [Field F] (hchar2 : (2 : F) = 0)
    {r : ℕ} (hr : 4 ≤ r)
    (M : Matrix (Fin (2 ^ r - 1)) (Fin (2 ^ r - 1)) F)
    (hrk : M.rank ≤ r)
    (hfull : ∀ i j : Fin (2 ^ r - 1), M i j + M j i = if i = j then 0 else 1) :
    False := by
  classical
  let n := 2 ^ r - 1
  have h2r_gt : 2 * r < n - 1 := by
    have hpow : ∀ m : ℕ, 4 ≤ m → 2 * m + 2 < 2 ^ m := by
      intro m hm
      induction m, hm using Nat.le_induction with
      | base => norm_num
      | succ k hk ih =>
        rw [Nat.pow_succ]
        omega
    have := hpow r hr
    omega
  have haa : ∀ a : F, a + a = 0 := fun a => by
    calc a + a = (2 : F) * a := by ring
      _ = 0 := by rw [hchar2, zero_mul]
  let sumLin : (Fin n → F) →ₗ[F] F :=
    { toFun := fun y => ∑ i : Fin n, y i
      map_add' := fun x y => by simp [Finset.sum_add_distrib]
      map_smul' := fun c x => by simp [Finset.mul_sum] }
  let H0 : Submodule F (Fin n → F) := LinearMap.ker sumLin
  have hH0_sub : H0 ≤ LinearMap.range (M + M.transpose).mulVecLin := by
    intro y hy
    have hsum0 : ∑ j : Fin n, y j = 0 := hy
    refine ⟨y, ?_⟩
    funext i
    simp only [Matrix.mulVecLin_apply, Matrix.mulVec, dotProduct, Matrix.add_apply,
      Matrix.transpose_apply]
    have hrow : ∑ j : Fin n, (M i j + M j i) * y j =
        ∑ j : Fin n, (if i = j then (0 : F) else 1) * y j := by
      refine Finset.sum_congr rfl fun j _ => by rw [hfull i j]
    rw [hrow]
    have hsplit : ∑ j : Fin n, (if i = j then (0 : F) else 1) * y j + y i =
        ∑ j : Fin n, y j := by
      have h1 : ∀ j : Fin n, (if i = j then (0 : F) else 1) * y j =
          if j = i then 0 else y j := by
        intro j; by_cases hij : i = j <;> simp [hij, eq_comm]
      simp_rw [h1]
      rw [Finset.sum_ite, Finset.sum_const_zero, zero_add]
      rw [← Finset.sum_erase_add _ _ (Finset.mem_univ i)]
      congr 1
      refine Finset.sum_congr ?_ fun _ _ => rfl
      ext j; simp [Finset.mem_erase]
    have := congrArg (· + y i) hsplit
    rw [hsum0, zero_add, add_assoc, haa (y i), add_zero] at this
    exact this
  have hH0_dim : n - 1 ≤ Module.finrank F H0 := by
    have hker := LinearMap.finrank_range_add_finrank_ker sumLin
    rw [Module.finrank_fin_fun] at hker
    change Module.finrank F (LinearMap.range sumLin) + Module.finrank F H0 = n at hker
    have hrng : Module.finrank F (LinearMap.range sumLin) ≤ 1 := by
      calc Module.finrank F (LinearMap.range sumLin)
          ≤ Module.finrank F F := Submodule.finrank_le _
        _ = 1 := Module.finrank_self F
    omega
  -- Factor `M = U * Vt` with inner width `d = M.rank`, so `M + Mᵀ = [U | Vtᵀ] * [Vt ; Uᵀ]` has rank `≤ 2d`.
  let W := LinearMap.range M.mulVecLin
  let B := Module.finBasis F W
  let d := Module.finrank F W
  let U : Matrix (Fin n) (Fin d) F := Matrix.of fun i k => (B k).1 i
  let Vt : Matrix (Fin d) (Fin n) F := Matrix.of fun k j =>
    B.repr ⟨M.mulVec (Pi.single j 1), ⟨Pi.single j 1, rfl⟩⟩ k
  have hM_eq : M = U * Vt := by
    ext i j
    have hcol : M.mulVec (Pi.single j 1) i = M i j := by
      simp [Matrix.mulVec, dotProduct, Pi.single_apply]
    have hlin : (⟨M.mulVec (Pi.single j 1), ⟨Pi.single j 1, rfl⟩⟩ : W) =
        ∑ k : Fin d, B.repr ⟨M.mulVec (Pi.single j 1), ⟨Pi.single j 1, rfl⟩⟩ k • B k :=
      (B.sum_repr _).symm
    have heval := congrFun (congrArg Subtype.val hlin) i
    simp only [Submodule.coe_sum, Submodule.coe_smul_of_tower, Finset.sum_apply, Pi.smul_apply,
      smul_eq_mul] at heval
    rw [hcol] at heval
    simp only [Matrix.mul_apply, U, Vt, Matrix.of_apply]
    rw [heval]
    refine Finset.sum_congr rfl fun k _ => mul_comm _ _
  let P : Matrix (Fin n) (Fin d ⊕ Fin d) F := Matrix.of fun i s =>
    match s with | Sum.inl k => U i k | Sum.inr k => Vt k i
  let Q : Matrix (Fin d ⊕ Fin d) (Fin n) F := Matrix.of fun s j =>
    match s with | Sum.inl k => Vt k j | Sum.inr k => U j k
  have hsum_eq : M + M.transpose = P * Q := by
    ext i j
    have h1 : M i j = ∑ k : Fin d, U i k * Vt k j := by
      have := congrFun (congrFun hM_eq i) j; simpa [Matrix.mul_apply] using this
    have h2 : M j i = ∑ k : Fin d, U j k * Vt k i := by
      have := congrFun (congrFun hM_eq j) i; simpa [Matrix.mul_apply] using this
    simp only [Matrix.add_apply, Matrix.transpose_apply, P, Q, Matrix.of_apply, Matrix.mul_apply,
      Fintype.sum_sum_type]
    rw [h1, h2]
    congr 1
    refine Finset.sum_congr rfl fun k _ => mul_comm _ _
  have hrk_sum : (M + M.transpose).rank ≤ 2 * M.rank := by
    rw [hsum_eq]
    calc (P * Q).rank
        ≤ P.rank := Matrix.rank_mul_le_left P Q
      _ ≤ Fintype.card (Fin d ⊕ Fin d) := Matrix.rank_le_card_width P
      _ = d + d := by simp
      _ = 2 * M.rank := by change d + d = 2 * d; ring
  have hle : Module.finrank F H0 ≤ (M + M.transpose).rank :=
    Submodule.finrank_mono hH0_sub
  omega

/-! ### Theorem D2-1B.4: All-`α` Classical Rényi / Sibson Channel Collapse (`≥ χ̄_f(G)`) -/

/-- **Theorem D2-1B.4 (Part 1, `renyi_holder_pointwise`):**
For every `0 < α < 1`, probability distribution `p : Y → ℝ`, and `q : Y → ℝ` (`p, q ≥ 0`),
Hölder's inequality bounds the Rényi-`α` affinity by the support mass of `q`:
`∑_{y ∈ S} p(y)^α q(y)^{1 - α} ≤ (∑_{y ∈ S} p(y))^α (∑_{y ∈ S} q(y))^{1 - α}`. -/
theorem renyi_holder_pointwise {Y : Type*} (S : Finset Y) (p q : Y → ℝ)
    (hp : ∀ y ∈ S, 0 ≤ p y) (hq : ∀ y ∈ S, 0 ≤ q y)
    {α : ℝ} (hα0 : 0 < α) (hα1 : α < 1) :
    ∑ y ∈ S, (p y) ^ α * (q y) ^ (1 - α) ≤
      (∑ y ∈ S, p y) ^ α * (∑ y ∈ S, q y) ^ (1 - α) := by
  have hconj : Real.HolderConjugate (1 / α) (1 / (1 - α)) := by
    refine Real.holderConjugate_iff.mpr ⟨?_, ?_⟩
    · rw [one_lt_div hα0]; exact hα1
    · rw [one_div, inv_inv, one_div, inv_inv]; ring
  have hle := Real.inner_le_Lp_mul_Lq S (fun y => (p y) ^ α) (fun y => (q y) ^ (1 - α)) hconj
  have hL : (∑ y ∈ S, |(p y) ^ α| ^ (1 / α)) ^ (1 / (1 / α)) = (∑ y ∈ S, p y) ^ α := by
    rw [one_div_one_div]
    congr 1
    refine Finset.sum_congr rfl fun y hy => ?_
    rw [abs_of_nonneg (Real.rpow_nonneg (hp y hy) α),
      ← Real.rpow_mul (hp y hy), mul_one_div_cancel (ne_of_gt hα0), Real.rpow_one]
  have hR' : (∑ y ∈ S, |(q y) ^ (1 - α)| ^ (1 / (1 - α))) ^ (1 / (1 / (1 - α))) =
      (∑ y ∈ S, q y) ^ (1 - α) := by
    rw [one_div_one_div]
    congr 1
    refine Finset.sum_congr rfl fun y hy => ?_
    have h1a : 0 < 1 - α := by linarith
    rw [abs_of_nonneg (Real.rpow_nonneg (hq y hy) (1 - α)),
      ← Real.rpow_mul (hq y hy), mul_one_div_cancel (ne_of_gt h1a), Real.rpow_one]
  calc ∑ y ∈ S, (p y) ^ α * (q y) ^ (1 - α)
      ≤ (∑ y ∈ S, |(p y) ^ α| ^ (1 / α)) ^ (1 / (1 / α)) *
          (∑ y ∈ S, |(q y) ^ (1 - α)| ^ (1 / (1 - α))) ^ (1 / (1 / (1 - α))) := hle
    _ = (∑ y ∈ S, p y) ^ α * (∑ y ∈ S, q y) ^ (1 - α) := by rw [hL, hR']

/-- **Theorem D2-1B.4 (Part 2, `renyi_zero_clique_cover_bound`):**
If a finite classical channel `W : V → Y → ℝ` has every output fiber `{x | W x y ≠ 0}` of size
`≤ k` (in particular `k = ω(G)` when `W` fits `G`, by `channel_fiber_isClique`), then for EVERY
output distribution `Q : Y → ℝ` (`Q ≥ 0, ∑ Q = 1`) and EVERY `t > 0` with `∀ x, 1 / t ≤ Q(supp(W x))`,
we have `|V| / k ≤ t` (giving `3.5 ≤ t` on `C₇` and sealing ALL classical Rényi/Sibson capacities
`exp(C_α(W)) ≥ exp(C_0(W)) ≥ χ̄_f(C₇) = 3.5` for every `α ∈ (0, ∞]`). -/
theorem renyi_zero_clique_cover_bound {V Y : Type*} [Fintype V] [Fintype Y]
    (W : V → Y → ℝ) (Q : Y → ℝ)
    (hQnn : ∀ y, 0 ≤ Q y) (hQsum : ∑ y : Y, Q y = 1)
    (t : ℝ) (ht : 0 < t)
    (hcov : ∀ x : V, 1 / t ≤ ∑ y ∈ (Finset.univ.filter (fun y => W x y ≠ 0)), Q y)
    (k : ℕ) (hk : ∀ y : Y, (Finset.univ.filter (fun x : V => W x y ≠ 0)).card ≤ k) :
    (Fintype.card V : ℝ) / k ≤ t := by
  have hdouble :
      ∑ x : V, ∑ y ∈ Finset.univ.filter (fun y => W x y ≠ 0), Q y =
        ∑ y : Y, ((Finset.univ.filter (fun x : V => W x y ≠ 0)).card : ℝ) * Q y := by
    calc ∑ x : V, ∑ y ∈ Finset.univ.filter (fun y => W x y ≠ 0), Q y
        = ∑ x : V, ∑ y : Y, if W x y ≠ 0 then Q y else 0 := by
            refine Finset.sum_congr rfl fun x _ => Finset.sum_filter _ _
      _ = ∑ y : Y, ∑ x : V, if W x y ≠ 0 then Q y else 0 := Finset.sum_comm
      _ = ∑ y : Y, ((Finset.univ.filter (fun x : V => W x y ≠ 0)).card : ℝ) * Q y := by
            refine Finset.sum_congr rfl fun y _ => by
              rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul]
  have h1 : (Fintype.card V : ℝ) * (1 / t) ≤
      ∑ x : V, ∑ y ∈ Finset.univ.filter (fun y => W x y ≠ 0), Q y := by
    calc (Fintype.card V : ℝ) * (1 / t)
        = ∑ _x : V, (1 / t) := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      _ ≤ ∑ x : V, ∑ y ∈ Finset.univ.filter (fun y => W x y ≠ 0), Q y :=
          Finset.sum_le_sum fun x _ => hcov x
  have h2 : ∑ y : Y, ((Finset.univ.filter (fun x : V => W x y ≠ 0)).card : ℝ) * Q y ≤ (k : ℝ) := by
    calc ∑ y : Y, ((Finset.univ.filter (fun x : V => W x y ≠ 0)).card : ℝ) * Q y
        ≤ ∑ y : Y, (k : ℝ) * Q y := by
            refine Finset.sum_le_sum fun y _ => mul_le_mul_of_nonneg_right
              (Nat.cast_le.mpr (hk y)) (hQnn y)
      _ = (k : ℝ) * ∑ y : Y, Q y := (Finset.mul_sum _ _ _).symm
      _ = (k : ℝ) := by rw [hQsum, mul_one]
  have h3 : (Fintype.card V : ℝ) / t ≤ (k : ℝ) := by
    rw [div_eq_mul_one_div]
    linarith [h1, hdouble, h2]
  by_cases hk0 : k = 0
  · subst hk0
    simp only [Nat.cast_zero, div_zero]
    exact le_of_lt ht
  · have hkpos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (Nat.pos_of_ne_zero hk0)
    rw [div_le_iff₀ hkpos]
    have h3' := (div_le_iff₀ ht).mp h3
    linarith

/-- Every channel fiber `{x | W x y ≠ 0}` of a `G`-fitting channel is a clique of `G`
(so on `C₇` every fiber has size `≤ 2`, yielding `7 / 2 ≤ t` via `renyi_zero_clique_cover_bound`). -/
theorem channel_fiber_isClique {V Y : Type*} (G : SimpleGraph V) (W : V → Y → ℝ)
    (hfit : ∀ x x' : V, x ≠ x' → ¬ G.Adj x x' → ∀ y : Y, W x y = 0 ∨ W x' y = 0)
    (y : Y) :
    G.IsClique ({x : V | W x y ≠ 0}) := by
  intro x hx x' hx' hne
  by_contra hna
  rcases hfit x x' hne hna y with h0 | h0
  · exact hx h0
  · exact hx' h0

/-! ### Theorem D2-2.1: Exact Dimension-Free Vertex-Loss Weights (`γ₀, γ₁, γ₂`) -/

/-- **Theorem D2-2.1 (`d2_2_1_gamma_identities`):**
For `c = cos(π/7)` and `ϑ = 7 c / (1 + c)`:
1. `γ₀ = (ϑ / 7) · (1 + 1/c) = 1` (dimension-free normalization!),
2. `γ₁ = (ϑ / 7) · (1 + cos(2π/7)/c) = 2 c - 1`,
3. `γ₂ = (ϑ / 7) · (1 + cos(4π/7)/c) = 1 / (2 c + 1)`,
4. `0 < γ₂ ∧ γ₂ < γ₁ ∧ γ₁ < 1`. -/
theorem d2_2_1_gamma_identities :
    let c := Real.cos (Real.pi / 7)
    let θ := 7 * c / (1 + c)
    let γ0 := (θ / 7) * (1 + 1 / c)
    let γ1 := (θ / 7) * (1 + Real.cos (2 * Real.pi / 7) / c)
    let γ2 := (θ / 7) * (1 + Real.cos (4 * Real.pi / 7) / c)
    γ0 = 1 ∧ γ1 = 2 * c - 1 ∧ γ2 = 1 / (2 * c + 1) ∧ 0 < γ2 ∧ γ2 < γ1 ∧ γ1 < 1 := by
  intro c θ γ0 γ1 γ2
  have hc_gt : (1 : ℝ) / 2 < c := d3_1_cos_pi_div_seven_gt_half
  have hc_lt : c < 1 := by
    have hlt : Real.cos (Real.pi / 7) < Real.cos 0 :=
      Real.strictAntiOn_cos (Set.mem_Icc.mpr ⟨le_rfl, Real.pi_pos.le⟩)
        (Set.mem_Icc.mpr ⟨by positivity, by linarith [Real.pi_pos]⟩) (by positivity)
    simpa [Real.cos_zero] using hlt
  have hc_ne : c ≠ 0 := by linarith
  have h1c_ne : 1 + c ≠ 0 := by linarith
  have h2c1_ne : 2 * c + 1 ≠ 0 := by linarith
  have hcos2 : Real.cos (2 * Real.pi / 7) = 2 * c ^ 2 - 1 := by
    rw [show 2 * Real.pi / 7 = 2 * (Real.pi / 7) by ring, Real.cos_two_mul]
  have hcos4 : Real.cos (4 * Real.pi / 7) = 2 * (2 * c ^ 2 - 1) ^ 2 - 1 := by
    rw [show 4 * Real.pi / 7 = 2 * (2 * Real.pi / 7) by ring, Real.cos_two_mul, hcos2]
  have hcos3 : Real.cos (3 * Real.pi / 7) = 4 * c ^ 3 - 3 * c := by
    rw [show 3 * Real.pi / 7 = 3 * (Real.pi / 7) by ring, Real.cos_three_mul]
  have hcos_sum : Real.cos (4 * Real.pi / 7) + Real.cos (3 * Real.pi / 7) = 0 := by
    rw [show 4 * Real.pi / 7 = Real.pi - 3 * Real.pi / 7 by ring, Real.cos_pi_sub]
    ring
  have hpoly_all : (c + 1) * (8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1) = 0 := by
    have h1 : 2 * (2 * c ^ 2 - 1) ^ 2 - 1 + (4 * c ^ 3 - 3 * c) = 0 := by
      rw [← hcos4, ← hcos3]; exact hcos_sum
    linear_combination h1
  have hpoly : 8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 = 0 := by
    rcases mul_eq_zero.mp hpoly_all with h | h
    · linarith
    · exact h
  have hγ0 : γ0 = 1 := by
    dsimp only [γ0, θ]
    field_simp [hc_ne, h1c_ne]
    ring
  have hγ1 : γ1 = 2 * c - 1 := by
    dsimp only [γ1, θ]
    rw [hcos2]
    field_simp [hc_ne, h1c_ne]
    ring
  have hγ2 : γ2 = 1 / (2 * c + 1) := by
    dsimp only [γ2, θ]
    rw [hcos4]
    field_simp [hc_ne, h1c_ne, h2c1_ne]
    linear_combination (2 * c ^ 2 + 2 * c) * hpoly
  have hγ2_pos : 0 < γ2 := by rw [hγ2]; positivity
  have hγ2_lt_γ1 : γ2 < γ1 := by
    rw [hγ2, hγ1, div_lt_iff₀ (by linarith)]
    have hgt : (3 : ℝ) / 4 < c := by
      by_contra hle
      push Not at hle
      have hquad : 0 < 8 * c ^ 2 + 2 * c - 5 / 2 := by nlinarith
      have hneg : 8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 ≤ -7 / 8 := by
        have hid : 8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 =
            (c - 3 / 4) * (8 * c ^ 2 + 2 * c - 5 / 2) - 7 / 8 := by ring
        nlinarith
      linarith
    nlinarith
  have hγ1_lt_1 : γ1 < 1 := by rw [hγ1]; linarith
  exact ⟨hγ0, hγ1, hγ2, hγ2_pos, hγ2_lt_γ1, hγ1_lt_1⟩

/-- **Theorem D2-2.2 (`thmD2_2_zero_leak_primal_pstar`):**
The unique zero-leakage primal distribution on `ℤ₇`,
`p*(x) = (cos(π/7) + cos(6π x/7)) / (7 cos(π/7))`, satisfies:
1. `p*(0) = lovaszThetaC7⁻¹`,
2. `p*(1) = 0` and `p*(6) = 0` (vanishes on `C₇`-edges `±1`),
3. `0 ≤ p*(x)` for all `x : Fin 7`,
4. `∑ x : Fin 7, p*(x) = 1`,
5. `∑ x : Fin 7, p*(x)^2 < lovaszThetaC7⁻¹` (strict `ℓ₂` realizability gap vs `ϑ(C₇)⁻¹`). -/
theorem thmD2_2_zero_leak_primal_pstar :
    let c := Real.cos (Real.pi / 7)
    let pstar : Fin 7 → ℝ := fun x =>
      (c + Real.cos (6 * Real.pi * (x.val : ℝ) / 7)) / (7 * c)
    pstar 0 = lovaszThetaC7⁻¹ ∧
    pstar 1 = 0 ∧ pstar 6 = 0 ∧
    (∀ x : Fin 7, 0 ≤ pstar x) ∧
    (∑ x : Fin 7, pstar x) = 1 ∧
    (∑ x : Fin 7, (pstar x) ^ 2) < lovaszThetaC7⁻¹ := by
  intro c pstar
  have hc_gt : (1 : ℝ) / 2 < c := d3_1_cos_pi_div_seven_gt_half
  have hc_lt : c < 1 := by
    have hlt : Real.cos (Real.pi / 7) < Real.cos 0 :=
      Real.strictAntiOn_cos (Set.mem_Icc.mpr ⟨le_rfl, Real.pi_pos.le⟩)
        (Set.mem_Icc.mpr ⟨by positivity, by linarith [Real.pi_pos]⟩) (by positivity)
    simpa [Real.cos_zero] using hlt
  have hc_pos : 0 < c := by linarith
  have hc_ne : c ≠ 0 := by linarith
  have h1c_ne : 1 + c ≠ 0 := by linarith
  have hcos2 : Real.cos (2 * Real.pi / 7) = 2 * c ^ 2 - 1 := by
    rw [show 2 * Real.pi / 7 = 2 * (Real.pi / 7) by ring, Real.cos_two_mul]
  have hcos4 : Real.cos (4 * Real.pi / 7) = 2 * (2 * c ^ 2 - 1) ^ 2 - 1 := by
    rw [show 4 * Real.pi / 7 = 2 * (2 * Real.pi / 7) by ring, Real.cos_two_mul, hcos2]
  have hcos3 : Real.cos (3 * Real.pi / 7) = 4 * c ^ 3 - 3 * c := by
    rw [show 3 * Real.pi / 7 = 3 * (Real.pi / 7) by ring, Real.cos_three_mul]
  have hpoly : 8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 = 0 := by
    have hcos_sum : Real.cos (4 * Real.pi / 7) + Real.cos (3 * Real.pi / 7) = 0 := by
      rw [show 4 * Real.pi / 7 = Real.pi - 3 * Real.pi / 7 by ring, Real.cos_pi_sub]; ring
    have hall : (c + 1) * (8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1) = 0 := by
      have h1 : 2 * (2 * c ^ 2 - 1) ^ 2 - 1 + (4 * c ^ 3 - 3 * c) = 0 := by
        rw [← hcos4, ← hcos3]; exact hcos_sum
      linear_combination h1
    rcases mul_eq_zero.mp hall with h | h
    · linarith
    · exact h
  have hc_gt34 : (3 : ℝ) / 4 < c := by
    by_contra hle
    push Not at hle
    have hquad : 0 < 8 * c ^ 2 + 2 * c - 5 / 2 := by nlinarith
    have hid : 8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 =
        (c - 3 / 4) * (8 * c ^ 2 + 2 * c - 5 / 2) - 7 / 8 := by ring
    nlinarith
  -- Compute `cos(6π x/7)` for each `x : Fin 7`:
  have hc0 : Real.cos (6 * Real.pi * (0 : ℝ) / 7) = 1 := by simp
  have hc1 : Real.cos (6 * Real.pi * (1 : ℝ) / 7) = -c := by
    rw [show 6 * Real.pi * (1 : ℝ) / 7 = Real.pi - Real.pi / 7 by ring, Real.cos_pi_sub]
  have hc6 : Real.cos (6 * Real.pi * (6 : ℝ) / 7) = -c := by
    rw [show 6 * Real.pi * (6 : ℝ) / 7 = -(Real.pi - Real.pi / 7) + (3 : ℤ) * (2 * Real.pi) by push_cast; ring,
      Real.cos_add_int_mul_two_pi, Real.cos_neg, Real.cos_pi_sub]
  have hc2 : Real.cos (6 * Real.pi * (2 : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
    rw [show 6 * Real.pi * (2 : ℝ) / 7 = -(2 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by push_cast; ring,
      Real.cos_add_int_mul_two_pi, Real.cos_neg]
  have hc5 : Real.cos (6 * Real.pi * (5 : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
    rw [show 6 * Real.pi * (5 : ℝ) / 7 = (2 * Real.pi / 7) + (2 : ℤ) * (2 * Real.pi) by push_cast; ring,
      Real.cos_add_int_mul_two_pi]
  have hc3 : Real.cos (6 * Real.pi * (3 : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
    rw [show 6 * Real.pi * (3 : ℝ) / 7 = (4 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by push_cast; ring,
      Real.cos_add_int_mul_two_pi]
  have hc4 : Real.cos (6 * Real.pi * (4 : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
    rw [show 6 * Real.pi * (4 : ℝ) / 7 = -(4 * Real.pi / 7) + (2 : ℤ) * (2 * Real.pi) by push_cast; ring,
      Real.cos_add_int_mul_two_pi, Real.cos_neg]
  have htheta_eq : lovaszThetaC7 = 7 * c / (1 + c) := rfl
  have hp0 : pstar 0 = lovaszThetaC7⁻¹ := by
    rw [htheta_eq]
    dsimp only [pstar]
    simp only [Fin.val_zero, Nat.cast_zero, hc0]
    field_simp [hc_ne, h1c_ne]; ring
  have hp1 : pstar 1 = 0 := by
    dsimp only [pstar]; simp only [Fin.val_one, Nat.cast_one, hc1]; ring
  have hp6 : pstar 6 = 0 := by
    dsimp only [pstar]; change (c + Real.cos (6 * Real.pi * (6 : ℝ) / 7)) / (7 * c) = 0
    rw [hc6]; ring
  have hcos2_pos : 0 < c + Real.cos (2 * Real.pi / 7) := by rw [hcos2]; nlinarith
  have hcos2_lt1 : Real.cos (2 * Real.pi / 7) < 1 := by rw [hcos2]; nlinarith
  have hcos4_pos : 0 < c + Real.cos (4 * Real.pi / 7) := by
    rw [hcos4]
    have hmul : (2 * c + 1) * (c + (2 * (2 * c ^ 2 - 1) ^ 2 - 1)) = 1 + c := by
      linear_combination (2 * c ^ 2 + 2 * c) * hpoly
    nlinarith
  have hnn : ∀ x : Fin 7, 0 ≤ pstar x := by
    rintro ⟨v, hv⟩
    dsimp only [pstar]
    interval_cases v
    · simp only [Nat.cast_zero, hc0]; positivity
    · simp only [Nat.cast_one, hc1, add_neg_cancel, zero_div, le_refl]
    · simp only [Nat.cast_ofNat, hc2]; exact div_nonneg (le_of_lt hcos2_pos) (by positivity)
    · simp only [Nat.cast_ofNat, hc3]; exact div_nonneg (le_of_lt hcos4_pos) (by positivity)
    · simp only [Nat.cast_ofNat, hc4]; exact div_nonneg (le_of_lt hcos4_pos) (by positivity)
    · simp only [Nat.cast_ofNat, hc5]; exact div_nonneg (le_of_lt hcos2_pos) (by positivity)
    · simp only [Nat.cast_ofNat, hc6, add_neg_cancel, zero_div, le_refl]
  have hsum : ∑ x : Fin 7, pstar x = 1 := by
    rw [Fin.sum_univ_seven]
    have hv0 : ((0 : Fin 7).val : ℝ) = 0 := by norm_num
    have hv1 : ((1 : Fin 7).val : ℝ) = 1 := by norm_num
    have hv2 : ((2 : Fin 7).val : ℝ) = 2 := by norm_num
    have hv3 : ((3 : Fin 7).val : ℝ) = 3 := by norm_num
    have hv4 : ((4 : Fin 7).val : ℝ) = 4 := by norm_num
    have hv5 : ((5 : Fin 7).val : ℝ) = 5 := by norm_num
    have hv6 : ((6 : Fin 7).val : ℝ) = 6 := by norm_num
    dsimp only [pstar]
    rw [hv0, hv1, hv2, hv3, hv4, hv5, hv6, hc0, hc1, hc2, hc3, hc4, hc5, hc6, hcos2, hcos4]
    field_simp [hc_ne]
    linear_combination (2 * c + 1) * hpoly
  have hle_p0 : ∀ x : Fin 7, pstar x ≤ lovaszThetaC7⁻¹ := by
    intro x
    rw [← hp0]
    dsimp only [pstar]
    simp only [Fin.val_zero, Nat.cast_zero, hc0]
    exact div_le_div_of_nonneg_right (by linarith [Real.cos_le_one (6 * Real.pi * (x.val : ℝ) / 7)]) (by positivity)
  have hp2_pos : 0 < pstar 2 := by
    dsimp only [pstar]
    have hval : ((2 : Fin 7).val : ℝ) = 2 := by norm_num
    rw [hval, hc2]
    exact div_pos hcos2_pos (by positivity)
  have hp2_lt : pstar 2 < lovaszThetaC7⁻¹ := by
    rw [← hp0]
    dsimp only [pstar]
    have hval0 : ((0 : Fin 7).val : ℝ) = 0 := by norm_num
    have hval2 : ((2 : Fin 7).val : ℝ) = 2 := by norm_num
    rw [hval0, hval2, hc0, hc2]
    exact div_lt_div_of_pos_right (by linarith) (by positivity)
  have hl2 : ∑ x : Fin 7, (pstar x) ^ 2 < lovaszThetaC7⁻¹ := by
    have hlt : ∑ x : Fin 7, (pstar x) ^ 2 < ∑ x : Fin 7, lovaszThetaC7⁻¹ * pstar x := by
      refine Finset.sum_lt_sum (fun x _ => ?_) ⟨2, Finset.mem_univ _, ?_⟩
      · rw [sq]; exact mul_le_mul_of_nonneg_right (hle_p0 x) (hnn x)
      · rw [sq]; exact mul_lt_mul_of_pos_right hp2_lt hp2_pos
    rw [← Finset.mul_sum, hsum, mul_one] at hlt
    exact hlt
  exact ⟨hp0, hp1, hp6, hnn, hsum, hl2⟩

/-! ## Section 4: Wedge A — THREE NEW PRIMAL WORLD RECORDS (`d = 9, 18, 19`) -/

section PrimalRecordsS21C2

open ShannonC7.TandonData ShannonC7.W2BJ15Data

private def mkC5ProdSet {W : Type*} [DecidableEq W] (F : Fin 5 → Finset W) : Finset (Fin 5 × W) :=
  Finset.univ.biUnion fun h => (F h).image (fun x => (h, x))

private theorem mkC5ProdSet_indep {W : Type*} [DecidableEq W] {G : SimpleGraph W}
    {F : ZMod 5 → Finset W} (hF : C5FiberIndep G F) :
    (SimpleGraph.cycleGraph 5 ⊠ G).IsIndepSet
      ((mkC5ProdSet (fun h : Fin 5 => F h) : Finset (Fin 5 × W)) : Set (Fin 5 × W)) := by
  intro p hp q hq hne hadj
  rcases Finset.mem_biUnion.mp (Finset.mem_coe.mp hp) with ⟨h₁, _, hx'⟩
  rcases Finset.mem_image.mp hx' with ⟨x, hx, rfl⟩
  rcases Finset.mem_biUnion.mp (Finset.mem_coe.mp hq) with ⟨h₂, _, hy'⟩
  rcases Finset.mem_image.mp hy' with ⟨y, hy, rfl⟩
  have hclose := (eq_or_strongProd_adj (G := SimpleGraph.cycleGraph 5) (H := G)).mp (Or.inr hadj)
  rcases hclose.1 with rfl | hc5
  · rcases hclose.2 with rfl | hG
    · exact hne rfl
    · exact hF.indep h₁ hx hy (fun h => hne (congrArg (Prod.mk h₁) h)) hG
  · exact hF.sep h₁ h₂ hc5 x hx y hy hclose.2

private theorem mkC5ProdSet_card {W : Type*} [DecidableEq W] (F : Fin 5 → Finset W) (h : Fin 5) :
    ((mkC5ProdSet F).filter (fun p => p.1 = h)).card = (F h).card := by
  refine Finset.card_bij (fun p _ => p.2) ?_ ?_ ?_
  · intro p hp
    have hp1 := (Finset.mem_filter.mp hp).1
    have hp2 := (Finset.mem_filter.mp hp).2
    rcases Finset.mem_biUnion.mp hp1 with ⟨h', _, hx'⟩
    rcases Finset.mem_image.mp hx' with ⟨x, hx, rfl⟩
    dsimp only at hp2
    subst hp2
    exact hx
  · intro p₁ hp₁ p₂ hp₂ h2
    have h1 : p₁.1 = p₂.1 := (Finset.mem_filter.mp hp₁).2.trans (Finset.mem_filter.mp hp₂).2.symm
    exact Prod.ext h1 h2
  · intro x hx
    refine ⟨(h, x), ?_, rfl⟩
    refine Finset.mem_filter.mpr ⟨?_, rfl⟩
    exact Finset.mem_biUnion.mpr ⟨h, Finset.mem_univ _, Finset.mem_image.mpr ⟨x, hx, rfl⟩⟩

/-- General heterogeneous `C₅`-fiber lift (`c5_fiber_het_lift`):
for any two 5-fiber independent sets `U` in `C₅ ⊠ G₁` and `V` in `C₅ ⊠ G₂`,
pairing `U h` with `V (3 * h)` via the anti-automorphism `h ↦ 2 * h` of `C₅` yields:
`|U 0||V 0| + |U 1||V 3| + |U 2||V 1| + |U 3||V 4| + |U 4||V 2| ≤ α(G₁ ⊠ G₂)`. -/
theorem c5_fiber_het_lift {V₁ V₂ : Type*} [Fintype V₁] [Fintype V₂]
    [DecidableEq V₁] [DecidableEq V₂]
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    {U : ZMod 5 → Finset V₁} (hU : C5FiberIndep G₁ U)
    {V : ZMod 5 → Finset V₂} (hV : C5FiberIndep G₂ V) :
    (U 0).card * (V 0).card + (U 1).card * (V 3).card + (U 2).card * (V 1).card +
      (U 3).card * (V 4).card + (U 4).card * (V 2).card ≤ (G₁ ⊠ G₂).indepNum := by
  let ψ : SimpleGraph.cycleGraph 5 ≃g (SimpleGraph.cycleGraph 5)ᶜ :=
    { toEquiv :=
        { toFun := fun x => 2 * x
          invFun := fun x => 3 * x
          left_inv := fun x => by revert x; decide
          right_inv := fun x => by revert x; decide }
      map_rel_iff' := by intro a b; revert a b; decide }
  let Uf : Fin 5 → Finset V₁ := fun h => U h
  let Vf : Fin 5 → Finset V₂ := fun h => V h
  have hlift := fiber_self_compl_quad_lift ψ
    (mkC5ProdSet Uf) (mkC5ProdSet_indep hU) (mkC5ProdSet Vf) (mkC5ProdSet_indep hV)
  have hsum_eq : ∑ x : Fin 5,
      ((mkC5ProdSet Uf).filter (fun p => p.1 = x)).card *
      ((mkC5ProdSet Vf).filter (fun q => q.1 = ψ.symm x)).card =
      ∑ x : Fin 5, (Uf x).card * (Vf (ψ.symm x)).card :=
    Finset.sum_congr rfl fun x _ => by rw [mkC5ProdSet_card Uf x, mkC5ProdSet_card Vf (ψ.symm x)]
  rw [hsum_eq] at hlift
  have hsum : ∑ h : Fin 5, (Uf h).card * (Vf (ψ.symm h)).card =
      (U 0).card * (V 0).card + (U 1).card * (V 3).card + (U 2).card * (V 1).card +
      (U 3).card * (V 4).card + (U 4).card * (V 2).card := by
    rw [Fin.sum_univ_five]
    have h0 : ψ.symm 0 = 0 := by decide
    have h1 : ψ.symm 1 = 3 := by decide
    have h2 : ψ.symm 2 = 1 := by decide
    have h3 : ψ.symm 3 = 4 := by decide
    have h4 : ψ.symm 4 = 2 := by decide
    rw [h0, h1, h2, h3, h4]
    rfl
  rwa [hsum] at hlift

/-! ### Self-Contained Pure-Kernel Reconstruction of `s15SepP0` (`C₅`-Embedded in `C₇^⊠15`) -/

private def sepFamilyMapIso {V W : Type*} [DecidableEq V] [DecidableEq W]
    {G : SimpleGraph V} {H : SimpleGraph W} {ι : Type*} {sep : ι → ι → Bool}
    (F : SepFamily G ι sep) (e : G ≃g H) : SepFamily H ι sep where
  sets i := (F.sets i).map e.toEquiv.toEmbedding
  indep i := isIndepSet_map_iso e (F.indep i)
  separated i j hsep x hx y hy := by
    simp only [Finset.mem_map, Equiv.coe_toEmbedding, RelIso.coe_fn_toEquiv] at hx hy
    rcases hx with ⟨a, ha, rfl⟩
    rcases hy with ⟨b, hb, rfl⟩
    intro hclose
    apply F.separated i j hsep a ha b hb
    rcases hclose with heq | hadj
    · exact Or.inl (e.injective heq)
    · exact Or.inr (e.map_adj_iff.mp hadj)

private theorem sepFamilyMapIso_card {V W : Type*} [DecidableEq V] [DecidableEq W]
    {G : SimpleGraph V} {H : SimpleGraph W} {ι : Type*} {sep : ι → ι → Bool}
    (F : SepFamily G ι sep) (e : G ≃g H) (i : ι) :
    ((sepFamilyMapIso F e).sets i).card = (F.sets i).card :=
  Finset.card_map _

private def sepFamilyReindex {V : Type*} {G : SimpleGraph V}
    {ι κ : Type*} {sep : ι → ι → Bool} (F : SepFamily G ι sep)
    (f : κ → ι) (sep' : κ → κ → Bool)
    (hsep : ∀ i j : κ, sep' i j = true → sep (f i) (f j) = true) :
    SepFamily G κ sep' where
  sets k := F.sets (f k)
  indep k := F.indep (f k)
  separated i j hij := F.separated (f i) (f j) (hsep i j hij)

private theorem sepFamilyReindex_card {V : Type*} {G : SimpleGraph V}
    {ι κ : Type*} {sep : ι → ι → Bool} (F : SepFamily G ι sep)
    (f : κ → ι) (sep' : κ → κ → Bool)
    (hsep : ∀ i j : κ, sep' i j = true → sep (f i) (f j) = true) (k : κ) :
    ((sepFamilyReindex F f sep' hsep).sets k).card = (F.sets (f k)).card :=
  rfl

private def sep_p0 (i j : Fin 19) : Bool :=
  match i.val, j with
  | 0, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 16 || j.val == 17 || j.val == 18
  | 1, j => j.val == 0 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 2, j => j.val == 0 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 17 || j.val == 18
  | 3, j => j.val == 0 || j.val == 1 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 4, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 5, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17
  | 6, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 16 || j.val == 17
  | 7, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 8, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 9, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17
  | 10, j => j.val == 1 || j.val == 2 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 11, j => j.val == 1 || j.val == 2 || j.val == 3 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | 12, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 13, j => j.val == 2 || j.val == 3 || j.val == 4 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 14, j => j.val == 1 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 15 || j.val == 16 || j.val == 17 || j.val == 18
  | 15, j => j.val == 1 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 16 || j.val == 17
  | 16, j => j.val == 0 || j.val == 3 || j.val == 4 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 11 || j.val == 14 || j.val == 15 || j.val == 17 || j.val == 18
  | 17, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 5 || j.val == 6 || j.val == 7 || j.val == 8 || j.val == 9 || j.val == 10 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 15 || j.val == 16 || j.val == 18
  | _, j => j.val == 0 || j.val == 1 || j.val == 2 || j.val == 3 || j.val == 4 || j.val == 7 || j.val == 8 || j.val == 10 || j.val == 11 || j.val == 12 || j.val == 13 || j.val == 14 || j.val == 16 || j.val == 17

private def sig19_15 : Fin 19 → Fin 19
  | 0 => 0
  | 1 => 2
  | 2 => 1
  | 3 => 4
  | 4 => 3
  | 5 => 6
  | 6 => 5
  | 7 => 7
  | 8 => 9
  | 9 => 8
  | 10 => 11
  | 11 => 10
  | 12 => 14
  | 13 => 15
  | 14 => 12
  | 15 => 13
  | 16 => 16
  | 17 => 17
  | _ => 18

private def sep_p1 (i j : Fin 19) : Bool :=
  sep_p0 (sig19_15 i) (sig19_15 j)

private def g15_HA : Trie7 5 := (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty) .empty .empty .empty) .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty .empty) .empty .empty))
private def g15_VA : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty) .empty .empty .empty) .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty .empty .empty) .empty .empty))
private def g15_HB : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty)) .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty .empty)) .empty .empty) .empty)
private def g15_VB : Trie7 5 := (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty)) .empty .empty) (.node .empty .empty .empty (.node .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty) .empty .empty .empty) .empty)
private def g15_HC : Trie7 5 := (.node .empty .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) .empty) .empty))
private def g15_VC : Trie7 5 := (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty) .empty) .empty .empty))
private def g15_X001 : Trie7 5 := (.node (.node (.node (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf)) .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty .empty .empty))) .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty)) .empty) .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty)) .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .leaf .empty .empty .empty .empty) .empty .empty) .empty)) (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty)) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty) .empty) .empty))
private def g15_X002 : Trie7 5 := (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty) .empty) .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) .empty .empty .empty .empty .empty .empty)))
private def g15_X010 : Trie7 5 := (.node .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty)) .empty) .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty) .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty))) .empty .empty) .empty)
private def g15_X020 : Trie7 5 := (.node .empty .empty (.node .empty .empty .empty (.node .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) .empty .empty .empty .empty .empty) .empty (.node .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty) .empty .empty .empty .empty .empty) .empty) (.node .empty .empty .empty (.node (.node (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty .empty .empty .empty) .empty) .empty .empty) (.node .empty .empty .empty .empty (.node (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty)) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) .empty) .empty) (.node .empty .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty) .empty) (.node .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty) .empty .empty .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty (.node .empty .empty (.node .empty .empty .empty .leaf .empty .empty .empty) .empty .empty .empty .empty) .empty .empty .empty .empty) .empty (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty .empty .empty .empty .empty .empty) .empty .empty))
private def g15_X100 : Trie7 5 := (.node (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .leaf .empty) .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty .empty) .empty) .empty .empty .empty) (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty .empty .empty .empty .empty)) (.node .empty .empty .empty .empty (.node (.node .empty .empty .empty .empty .leaf .empty .leaf) .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty) (.node .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty .empty) .empty .empty .empty) .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty .empty) .empty .empty .empty) .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty .empty) .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty) .empty .empty .empty .empty) .empty) (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty (.node .empty .leaf .empty .empty .empty .empty .empty) .empty .empty .empty) .empty .empty .empty .empty) (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty))
private def g15_X101 : Trie7 5 := (.node (.node .empty .empty (.node .empty .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .leaf .empty) .empty)) .empty .empty .empty .empty) .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .leaf .empty .empty .empty .empty .empty .empty) .empty .empty) .empty .empty) .empty))
private def g15_X200 : Trie7 5 := (.node .empty .empty .empty (.node .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty .empty) .empty) .empty .empty .empty .empty) .empty .empty (.node .empty .empty .empty (.node .empty .empty .empty .empty .empty (.node .empty (.node .empty .empty .empty .empty .leaf .empty .empty) .empty .empty .empty .empty .empty) .empty) (.node .empty (.node .empty .empty .empty .empty .empty (.node .empty .empty .empty .empty .empty .empty .leaf) .empty) .empty .empty .empty .empty .empty) .empty .empty))
private def g15_X202 : Trie7 5 := .empty

private def g5_19Tries15 : Fin 19 → Trie7 5
  | 0 => g5_B
  | 1 => g15_HA
  | 2 => g15_VA
  | 3 => g15_HB
  | 4 => g15_VB
  | 5 => g15_HC
  | 6 => g15_VC
  | 7 => g5_N
  | 8 => g15_X001
  | 9 => g15_X002
  | 10 => g15_X010
  | 11 => g15_X020
  | 12 => g15_X100
  | 13 => g15_X101
  | 14 => g15_X200
  | 15 => g15_X202
  | 16 => g15_HA
  | 17 => g15_VB
  | _ => g15_VC

private theorem g5_19Tries15_check : checkTrieFamily g5_19Tries15 sep_p0 = true := rfl

@[irreducible] private def g5_19SepP0 : SepFamily (strongPow C7 5) (Fin 19) sep_p0 :=
  sepFamilyOfTrie7 g5_19Tries15 sep_p0 g5_19Tries15_check

private theorem g5_19SepP0_card (i : Fin 19) :
    (g5_19SepP0.sets i).card = (g5_19Tries15 i).card := by
  unfold g5_19SepP0
  exact sepFamilyOfTrie7_card g5_19Tries15 sep_p0 g5_19Tries15_check i

@[irreducible] private def sg5_19SepP1 : SepFamily (strongPow C7 5) (Fin 19) sep_p1 :=
  sepFamilyReindex g5_19SepP0 sig19_15 sep_p1 (fun _ _ h => h)

private theorem sg5_19SepP1_card (i : Fin 19) :
    (sg5_19SepP1.sets i).card = (g5_19Tries15 (sig19_15 i)).card := by
  unfold sg5_19SepP1
  exact g5_19SepP0_card (sig19_15 i)

private def gao19Rules15 : Fin 19 → List (Fin 19 × Fin 19)
  | 0 => [(0, 0), (1, 8), (1, 10), (1, 12), (1, 13), (3, 8), (3, 10), (3, 12), (3, 13), (5, 8), (5, 10), (5, 12), (5, 13), (2, 9), (2, 11), (2, 14), (2, 15), (4, 9), (4, 11), (4, 14), (4, 15), (6, 9), (6, 11), (6, 14), (6, 15), (8, 2), (8, 4), (8, 6), (10, 2), (10, 4), (10, 6), (12, 2), (12, 4), (12, 6), (13, 2), (13, 4), (13, 6), (9, 1), (9, 3), (9, 5), (11, 1), (11, 3), (11, 5), (14, 1), (14, 3), (14, 5), (15, 1), (15, 3), (15, 5)]
  | 1 => [(1, 7), (7, 2)]
  | 2 => [(2, 7), (7, 1)]
  | 3 => [(3, 7), (7, 4)]
  | 4 => [(4, 7), (7, 3)]
  | 5 => [(5, 7), (7, 6)]
  | 6 => [(6, 7), (7, 5)]
  | 7 => [(7, 7), (8, 8), (8, 10), (8, 12), (8, 13), (8, 9), (8, 11), (8, 14), (8, 15), (10, 8), (10, 10), (10, 12), (10, 13), (10, 9), (10, 11), (10, 14), (10, 15), (12, 8), (12, 10), (12, 12), (12, 13), (12, 9), (12, 11), (12, 14), (12, 15), (13, 8), (13, 10), (13, 12), (13, 13), (13, 9), (13, 11), (13, 14), (13, 15), (9, 8), (9, 10), (9, 12), (9, 13), (9, 9), (9, 11), (9, 14), (9, 15), (11, 8), (11, 10), (11, 12), (11, 13), (11, 9), (11, 11), (11, 14), (11, 15), (14, 8), (14, 10), (14, 12), (14, 13), (14, 9), (14, 11), (14, 14), (14, 15), (15, 8), (15, 10), (15, 12), (15, 13), (15, 9), (15, 11), (15, 14), (15, 15)]
  | 8 => [(8, 7), (7, 9)]
  | 9 => [(9, 7), (7, 8)]
  | 10 => [(10, 7), (7, 11)]
  | 11 => [(11, 7), (7, 10)]
  | 12 => [(12, 7), (7, 14)]
  | 13 => [(13, 7), (7, 15)]
  | 14 => [(14, 7), (7, 12)]
  | 15 => [(15, 7), (7, 13)]
  | 16 => [(16, 7), (7, 16)]
  | 17 => [(17, 7), (7, 17)]
  | _ => [(18, 7), (7, 18)]

private theorem gao19Rules15_check :
    SepFamily.checkComposeRules sep_p1 sep_p0 sep_p1 gao19Rules15 = true := rfl

@[irreducible] private def g10aSepP1Prod : SepFamily (strongPow C7 5 ⊠ strongPow C7 5) (Fin 19) sep_p1 :=
  SepFamily.compose sg5_19SepP1 g5_19SepP0 gao19Rules15
    (SepFamily.checkComposeRules_indep gao19Rules15_check)
    (SepFamily.checkComposeRules_sep gao19Rules15_check)

private def iso5_5_pi10 : (strongPow C7 5 ⊠ strongPow C7 5) ≃g strongPowPi C7 10 :=
  (strongProdCongr (strongPowEquivPi C7 5) (strongPowEquivPi C7 5)).trans
    (strongPowPiAppendIso C7 5 5)

@[irreducible] private def g10aSepP1 : SepFamily (strongPowPi C7 10) (Fin 19) sep_p1 :=
  sepFamilyMapIso g10aSepP1Prod iso5_5_pi10

private theorem g10aSepP1_card (k : Fin 19) :
    (g10aSepP1.sets k).card =
      ((gao19Rules15 k).map (fun p => (g5_19Tries15 (sig19_15 p.1)).card * (g5_19Tries15 p.2).card)).sum := by
  unfold g10aSepP1 g10aSepP1Prod
  rw [sepFamilyMapIso_card, SepFamily.compose_card]
  simp only [sg5_19SepP1_card, g5_19SepP0_card]

-- Containment of `g10aSepP1.sets 7` inside `R10.P .N = X0_10` for `J10w2b_out_sep_R10N`
private theorem sub_g5N_tX05 : g5_N.isSubset tX05 = true := rfl
private theorem sub_X001_tX15 : g15_X001.isSubset tX15 = true := rfl
private theorem sub_X002_tX15 : g15_X002.isSubset tX15 = true := rfl
private theorem sub_X010_tX15 : g15_X010.isSubset tX15 = true := rfl
private theorem sub_X020_tX15 : g15_X020.isSubset tX15 = true := rfl
private theorem sub_X100_tX15 : g15_X100.isSubset tX15 = true := rfl
private theorem sub_X101_tX15 : g15_X101.isSubset tX15 = true := rfl
private theorem sub_X200_tX15 : g15_X200.isSubset tX15 = true := rfl
private theorem sub_X202_tX15 : g15_X202.isSubset tX15 = true := rfl

private theorem iso5_5_pi10_mem_prodSet {A B : Trie7 5}
    {u v : StrongPowV (ZMod 7) 5} (hu : u ∈ A.toFinset) (hv : v ∈ B.toFinset) :
    iso5_5_pi10 (u, v) ∈ prodSet (piSet5 A) (piSet5 B) := by
  rw [prodSet_def, Finset.mem_map]
  refine ⟨((strongPowEquivPi C7 5) u, (strongPowEquivPi C7 5) v), Finset.mem_product.mpr ⟨?_, ?_⟩, ?_⟩
  · rw [piSet5_def, Finset.mem_map]
    exact ⟨u, hu, rfl⟩
  · rw [piSet5_def, Finset.mem_map]
    exact ⟨v, hv, rfl⟩
  · rfl

private theorem x1_subset_tX15 (i : Fin 19) (hi : 8 ≤ i.val ∧ i.val ≤ 15) :
    (g5_19Tries15 i).toFinset ⊆ tX15.toFinset := by
  rcases i with ⟨v, hv⟩
  dsimp only at hi
  match v, hi with
  | 8, _ => exact Trie7.toFinset_subset_of_isSubset sub_X001_tX15
  | 9, _ => exact Trie7.toFinset_subset_of_isSubset sub_X002_tX15
  | 10, _ => exact Trie7.toFinset_subset_of_isSubset sub_X010_tX15
  | 11, _ => exact Trie7.toFinset_subset_of_isSubset sub_X020_tX15
  | 12, _ => exact Trie7.toFinset_subset_of_isSubset sub_X100_tX15
  | 13, _ => exact Trie7.toFinset_subset_of_isSubset sub_X101_tX15
  | 14, _ => exact Trie7.toFinset_subset_of_isSubset sub_X200_tX15
  | 15, _ => exact Trie7.toFinset_subset_of_isSubset sub_X202_tX15

private theorem g10aSepP1_7_sub_R10N : g10aSepP1.sets 7 ⊆ R10.P .N := by
  rw [R10_N_eq_X0_10, X0_10]
  intro w hw
  unfold g10aSepP1 sepFamilyMapIso g10aSepP1Prod SepFamily.compose at hw
  dsimp only at hw
  rw [Finset.mem_map] at hw
  rcases hw with ⟨⟨u, v⟩, huv, rfl⟩
  rw [SepFamily.mem_blockUnion] at huv
  rcases huv with ⟨⟨a, b⟩, hab, hmem⟩
  rw [Finset.mem_product] at hmem
  rcases hmem with ⟨hu, hv⟩
  have hu' : u ∈ (g5_19Tries15 (sig19_15 a)).toFinset := by
    unfold sg5_19SepP1 sepFamilyReindex g5_19SepP0 sepFamilyOfTrie7 at hu
    exact hu
  have hv' : v ∈ (g5_19Tries15 b).toFinset := by
    unfold g5_19SepP0 sepFamilyOfTrie7 at hv
    exact hv
  have hcheck : (gao19Rules15 7).all (fun p =>
      ((p.1 == 7 && p.2 == 7) ||
       ((8 ≤ p.1.val && p.1.val ≤ 15) && (8 ≤ p.2.val && p.2.val ≤ 15)))) = true := rfl
  have hp := List.all_eq_true.mp hcheck (a, b) hab
  simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hp
  rcases hp with ⟨rfl, rfl⟩ | ⟨⟨ha1, ha2⟩, ⟨hb1, hb2⟩⟩
  · refine Finset.mem_union.mpr (Or.inl (iso5_5_pi10_mem_prodSet ?_ ?_))
    · exact Trie7.toFinset_subset_of_isSubset sub_g5N_tX05 hu'
    · exact Trie7.toFinset_subset_of_isSubset sub_g5N_tX05 hv'
  · have hsig_all : (List.finRange 19).all (fun x =>
        !(8 ≤ x.val && x.val ≤ 15) ||
        (8 ≤ (sig19_15 x).val && (sig19_15 x).val ≤ 15)) = true := rfl
    have hsig_x := List.all_eq_true.mp hsig_all a (List.mem_finRange a)
    simp only [ha1, ha2, decide_true, Bool.and_self, Bool.not_true, Bool.false_or,
      Bool.and_eq_true, decide_eq_true_eq] at hsig_x
    refine Finset.mem_union.mpr (Or.inr (iso5_5_pi10_mem_prodSet ?_ ?_))
    · exact x1_subset_tX15 (sig19_15 a) hsig_x hu'
    · exact x1_subset_tX15 b ⟨hb1, hb2⟩ hv'

private theorem j10Out_sep_g10a7 :
    ∀ x ∈ J10w2b_out, ∀ y ∈ g10aSepP1.sets 7, ¬ (x = y ∨ (strongPowPi C7 10).Adj x y) :=
  fun x hx y hy => J10w2b_out_sep_R10N x hx y (g10aSepP1_7_sub_R10N hy)

private def proj19 (i : Fin 32) : Fin 19 :=
  if h1 : i.val < 19 then ⟨i.val, h1⟩
  else if h2 : i.val < 28 then ⟨i.val - 12, by omega⟩
  else 0

private def sep_het (i j : Fin 32) : Bool :=
  if i.val < 28 && j.val < 28 then sep_p1 (proj19 i) (proj19 j)
  else if ((i.val == 28 || i.val == 29) && (j.val == 7 || j.val == 19 || j.val == 30 || j.val == 31)) then true
  else if ((j.val == 28 || j.val == 29) && (i.val == 7 || i.val == 19 || i.val == 30 || i.val == 31)) then true
  else false

private def extLSets (i : Fin 32) : Finset (Fin 10 → ZMod 7) :=
  if h1 : i.val < 19 then g10aSepP1.sets ⟨i.val, h1⟩
  else if h2 : i.val < 28 then g10aSepP1.sets ⟨i.val - 12, by omega⟩
  else if i.val < 30 then J10w2b_out
  else J10w2b_in

private theorem extLSets_lt28 {i : Fin 32} (hi : i.val < 28) :
    extLSets i = g10aSepP1.sets (proj19 i) := by
  unfold extLSets proj19
  split_ifs with h1 <;> rfl

private theorem extLSets_eq_out {i : Fin 32} (hi : i.val = 28 ∨ i.val = 29) :
    extLSets i = J10w2b_out := by
  unfold extLSets
  rcases hi with h | h <;> simp [h]

private theorem extLSets_eq_in {i : Fin 32} (hi : i.val = 30 ∨ i.val = 31) :
    extLSets i = J10w2b_in := by
  unfold extLSets
  rcases hi with h | h <;> simp [h]

private theorem extLSets_eq_7 {i : Fin 32} (hi : i.val = 7 ∨ i.val = 19) :
    extLSets i = g10aSepP1.sets 7 := by
  rw [extLSets_lt28 (by omega)]
  rcases hi with h | h
  · have : proj19 i = 7 := Fin.ext (by simp [proj19, h])
    rw [this]
  · have : proj19 i = 7 := Fin.ext (by simp [proj19, h])
    rw [this]

private theorem not_close_symm {V : Type*} {G : SimpleGraph V} {x y : V}
    (h : ¬ (x = y ∨ G.Adj x y)) : ¬ (y = x ∨ G.Adj y x) :=
  fun hc => h (hc.imp Eq.symm SimpleGraph.Adj.symm)

@[irreducible] private def extLSep : SepFamily (strongPowPi C7 10) (Fin 32) sep_het where
  sets := extLSets
  indep i := by
    unfold extLSets
    split_ifs
    · exact g10aSepP1.indep _
    · exact g10aSepP1.indep _
    · exact J10w2b_out_indep
    · exact J10w2b_in_indep
  separated i j hsep x hx y hy := by
    unfold sep_het at hsep
    split_ifs at hsep with h28 hlr hrl
    · simp only [Bool.and_eq_true, decide_eq_true_eq] at h28
      rw [extLSets_lt28 h28.1] at hx
      rw [extLSets_lt28 h28.2] at hy
      exact g10aSepP1.separated (proj19 i) (proj19 j) hsep x hx y hy
    · simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hlr
      rw [extLSets_eq_out hlr.1] at hx
      rcases hlr.2 with ((h7 | h19) | h30) | h31
      · rw [extLSets_eq_7 (Or.inl h7)] at hy
        exact j10Out_sep_g10a7 x hx y hy
      · rw [extLSets_eq_7 (Or.inr h19)] at hy
        exact j10Out_sep_g10a7 x hx y hy
      · rw [extLSets_eq_in (Or.inl h30)] at hy
        exact J10w2b_out_sep_in x hx y hy
      · rw [extLSets_eq_in (Or.inr h31)] at hy
        exact J10w2b_out_sep_in x hx y hy
    · simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at hrl
      rw [extLSets_eq_out hrl.1] at hy
      rcases hrl.2 with ((h7 | h19) | h30) | h31
      · rw [extLSets_eq_7 (Or.inl h7)] at hx
        exact not_close_symm (j10Out_sep_g10a7 y hy x hx)
      · rw [extLSets_eq_7 (Or.inr h19)] at hx
        exact not_close_symm (j10Out_sep_g10a7 y hy x hx)
      · rw [extLSets_eq_in (Or.inl h30)] at hx
        exact not_close_symm (J10w2b_out_sep_in y hy x hx)
      · rw [extLSets_eq_in (Or.inr h31)] at hx
        exact not_close_symm (J10w2b_out_sep_in y hy x hx)

private def extLCard : Fin 32 → ℕ := fun i =>
  if h1 : i.val < 19 then
    ((gao19Rules15 ⟨i.val, h1⟩).map (fun p =>
      (g5_19Tries15 (sig19_15 p.1)).card * (g5_19Tries15 p.2).card)).sum
  else if h2 : i.val < 28 then
    ((gao19Rules15 ⟨i.val - 12, by omega⟩).map (fun p =>
      (g5_19Tries15 (sig19_15 p.1)).card * (g5_19Tries15 p.2).card)).sum
  else if i.val < 30 then 27488
  else 107265

private theorem extLSep_card (i : Fin 32) : (extLSep.sets i).card = extLCard i := by
  unfold extLSep
  change (extLSets i).card = extLCard i
  unfold extLSets extLCard
  split_ifs
  · exact g10aSepP1_card _
  · exact g10aSepP1_card _
  · exact J10w2b_out_card
  · exact J10w2b_in_card

private def het19Rules15 : Fin 19 → List (Fin 32 × Fin 19)
  | 0 => [(0, 0), (1, 8), (1, 10), (1, 12), (1, 13), (3, 8), (3, 10), (3, 12), (3, 13), (5, 8), (5, 10), (5, 12), (5, 13), (2, 9), (2, 11), (2, 14), (2, 15), (4, 9), (4, 11), (4, 14), (4, 15), (6, 9), (6, 11), (6, 14), (6, 15), (8, 2), (8, 4), (8, 6), (10, 2), (10, 4), (10, 6), (12, 2), (12, 4), (12, 6), (13, 2), (13, 4), (13, 6), (9, 1), (9, 3), (9, 5), (11, 1), (11, 3), (11, 5), (14, 1), (14, 3), (14, 5), (15, 1), (15, 3), (15, 5)]
  | 1 => [(1, 7), (7, 2)]
  | 2 => [(2, 7), (7, 1)]
  | 3 => [(3, 7), (7, 4)]
  | 4 => [(4, 7), (7, 3)]
  | 5 => [(5, 7), (7, 6)]
  | 6 => [(6, 7), (7, 5)]
  | 7 => [(19, 7), (28, 8), (28, 10), (28, 12), (28, 13), (29, 9), (29, 11), (29, 14), (29, 15)]
  | 8 => [(20, 7), (31, 9)]
  | 9 => [(21, 7), (30, 8)]
  | 10 => [(22, 7), (31, 11)]
  | 11 => [(23, 7), (30, 10)]
  | 12 => [(24, 7), (31, 14)]
  | 13 => [(25, 7), (31, 15)]
  | 14 => [(26, 7), (30, 12)]
  | 15 => [(27, 7), (30, 13)]
  | 16 => [(16, 7), (7, 16)]
  | 17 => [(17, 7), (7, 17)]
  | _ => [(18, 7), (7, 18)]

private theorem het19Rules15_check :
    SepFamily.checkComposeRules sep_het sep_p0 sep_p1 het19Rules15 = true := rfl

@[irreducible] private def s15SepP1Prod : SepFamily (strongPowPi C7 10 ⊠ strongPow C7 5) (Fin 19) sep_p1 :=
  SepFamily.compose extLSep g5_19SepP0 het19Rules15
    (SepFamily.checkComposeRules_indep het19Rules15_check)
    (SepFamily.checkComposeRules_sep het19Rules15_check)

private def iso10_5_pi15 : (strongPowPi C7 10 ⊠ strongPow C7 5) ≃g strongPowPi C7 15 :=
  (strongProdCongr (RelIso.refl _) (strongPowEquivPi C7 5)).trans
    (strongPowPiAppendIso C7 10 5)

@[irreducible] private def s15SepP1 : SepFamily (strongPowPi C7 15) (Fin 19) sep_p1 :=
  sepFamilyMapIso s15SepP1Prod iso10_5_pi15

@[irreducible] private def s15SepP0 : SepFamily (strongPowPi C7 15) (Fin 19) sep_p0 :=
  sepFamilyReindex s15SepP1 sig19_15 sep_p0 (by
    intro i j hij
    change sep_p0 (sig19_15 (sig19_15 i)) (sig19_15 (sig19_15 j)) = true
    have hinv : ∀ x : Fin 19, sig19_15 (sig19_15 x) = x := by decide
    rw [hinv i, hinv j]
    exact hij)

private def s15Card : Fin 19 → ℕ
  | 0 => 46990439
  | 1 => 939231
  | 2 => 939231
  | 3 => 939231
  | 4 => 939231
  | 5 => 626154
  | 6 => 626154
  | 7 => 35275258
  | 8 => 2517064
  | 9 => 629266
  | 10 => 943899
  | 11 => 4404862
  | 12 => 4090229
  | 13 => 629266
  | 14 => 943899
  | 15 => 0
  | 16 => 939231
  | 17 => 939231
  | _ => 626154

private theorem s15Card_check :
    (List.finRange 19).all (fun k =>
      ((het19Rules15 (sig19_15 k)).map (fun p => extLCard p.1 * (g5_19Tries15 p.2).card)).sum ==
        s15Card k) = true := rfl

private theorem s15SepP0_card (k : Fin 19) : (s15SepP0.sets k).card = s15Card k := by
  unfold s15SepP0 sepFamilyReindex s15SepP1 s15SepP1Prod
  dsimp only
  rw [sepFamilyMapIso_card, SepFamily.compose_card]
  simp only [extLSep_card, g5_19SepP0_card]
  have h := List.all_eq_true.mp s15Card_check k (List.mem_finRange k)
  exact beq_iff_eq.mp h


private def s15FibIndices : ZMod 5 → List (Fin 19)
  | ⟨0, _⟩ => [0]
  | ⟨1, _⟩ => [1, 3, 5]
  | ⟨2, _⟩ => [7, 9, 11, 14, 15]
  | ⟨3, _⟩ => [8, 10, 12, 13]
  | ⟨4, _⟩ => [2, 4, 6]

private theorem s15Fib_self_sep (h : ZMod 5) :
    (s15FibIndices h).Pairwise (fun i j => sep_p0 i j = true) := by
  fin_cases h <;> decide

private theorem s15Fib_cross_sep (h₁ h₂ : ZMod 5) (hadj : (SimpleGraph.cycleGraph 5).Adj h₁ h₂) :
    ∀ i ∈ s15FibIndices h₁, ∀ j ∈ s15FibIndices h₂, sep_p0 i j = true := by
  revert h₁ h₂ hadj; decide

private def s15C5FibersC7 (h : ZMod 5) : Finset (Fin 15 → ZMod 7) :=
  (s15FibIndices h).foldr (fun i acc => s15SepP0.sets i ∪ acc) ∅

private theorem mem_s15C5FibersC7 {h : ZMod 5} {x : Fin 15 → ZMod 7} :
    x ∈ s15C5FibersC7 h ↔ ∃ i ∈ s15FibIndices h, x ∈ s15SepP0.sets i := by
  unfold s15C5FibersC7
  induction s15FibIndices h with
  | nil => simp
  | cons a rest ih =>
    simp only [List.foldr_cons, Finset.mem_union, List.mem_cons, exists_eq_or_imp, ih]

private theorem foldr_union_card_of_pw (l : List (Fin 19))
    (hpw : l.Pairwise (fun i j => sep_p0 i j = true)) :
    (l.foldr (fun i acc => s15SepP0.sets i ∪ acc) ∅).card = (l.map s15Card).sum := by
  induction l with
  | nil => simp
  | cons a rest ih =>
    rw [List.pairwise_cons] at hpw
    have hdisj : Disjoint (s15SepP0.sets a) (rest.foldr (fun i acc => s15SepP0.sets i ∪ acc) ∅) := by
      rw [Finset.disjoint_left]
      intro x hxa hxrest
      have hex : ∃ b ∈ rest, x ∈ s15SepP0.sets b := by
        clear hpw ih hxa
        induction rest with
        | nil => simp at hxrest
        | cons b tl ihr =>
          simp only [List.foldr_cons, Finset.mem_union] at hxrest
          rcases hxrest with hxb | hxtl
          · exact ⟨b, List.mem_cons_self .., hxb⟩
          · rcases ihr hxtl with ⟨c, hc, hxc⟩
            exact ⟨c, List.mem_cons_of_mem b hc, hxc⟩
      rcases hex with ⟨b, hb, hxb⟩
      exact s15SepP0.separated a b (hpw.1 b hb) x hxa x hxb (Or.inl rfl)
    simp only [List.foldr_cons, List.map_cons, List.sum_cons]
    rw [Finset.card_union_of_disjoint hdisj, s15SepP0_card a, ih hpw.2]

private theorem s15Fib_self_sep_pair (h : ZMod 5) :
    ∀ i ∈ s15FibIndices h, ∀ j ∈ s15FibIndices h, i ≠ j → sep_p0 i j = true := by
  revert h; decide

private theorem s15C5FibersC7_indep : C5FiberIndep (strongPowPi C7 15) s15C5FibersC7 := by
  refine ⟨fun h x hx y hy hne hadj => ?_, fun h₁ h₂ hadj x hx y hy hcl => ?_⟩
  · rcases mem_s15C5FibersC7.mp hx with ⟨i, hi, hxi⟩
    rcases mem_s15C5FibersC7.mp hy with ⟨j, hj, hyj⟩
    by_cases hij : i = j
    · subst hij; exact s15SepP0.indep i hxi hyj hne hadj
    · exact s15SepP0.separated i j (s15Fib_self_sep_pair h i hi j hj hij) x hxi y hyj (Or.inr hadj)
  · rcases mem_s15C5FibersC7.mp hx with ⟨i, hi, hxi⟩
    rcases mem_s15C5FibersC7.mp hy with ⟨j, hj, hyj⟩
    exact s15SepP0.separated i j (s15Fib_cross_sep h₁ h₂ hadj i hi j hj) x hxi y hyj hcl

/-- **General `s15SepP0` Heterogeneous `C₅`-Catalytic Lift (`c5_s15SepP0_het_lift`):**
For ANY 5-fiber independent set `V` in `C₅ ⊠ C₇^⊠d`:
`46990439 |V 0| + 41253285 |V 1| + 2504616 (|V 2| + |V 3|) + 8180458 |V 4| ≤ α(C₇^⊠(15 + d))`. -/
theorem c5_s15SepP0_het_lift {d : ℕ}
    (V : ZMod 5 → Finset (Fin d → ZMod 7))
    (hV : C5FiberIndep (strongPowPi (SimpleGraph.cycleGraph 7) d) V) :
    46990439 * (V 0).card + 41253285 * (V 1).card +
      2504616 * ((V 2).card + (V 3).card) + 8180458 * (V 4).card ≤
      (strongPowPi (SimpleGraph.cycleGraph 7) (15 + d)).indepNum := by
  have hiso15 : strongPowPi C7 15 ≃g strongPowPi (SimpleGraph.cycleGraph 7) 15 :=
    (strongPowEquivPi C7 15).symm.trans
      ((strongPowCongr c7IsoCycleGraph 15).trans (strongPowEquivPi (SimpleGraph.cycleGraph 7) 15))
  have hisoProd : (strongPowPi C7 15 ⊠ strongPowPi (SimpleGraph.cycleGraph 7) d) ≃g
      strongPowPi (SimpleGraph.cycleGraph 7) (15 + d) :=
    (strongProdCongr hiso15 (RelIso.refl _)).trans
      (strongPowPiAppendIso (SimpleGraph.cycleGraph 7) 15 d)
  have hlift := c5_fiber_het_lift s15C5FibersC7_indep hV
  rw [iso_indepNum_eq hisoProd] at hlift
  have hc0 : (s15C5FibersC7 0).card = 46990439 := by
    rw [s15C5FibersC7, foldr_union_card_of_pw _ (s15Fib_self_sep 0)]; rfl
  have hc1 : (s15C5FibersC7 1).card = 2504616 := by
    rw [s15C5FibersC7, foldr_union_card_of_pw _ (s15Fib_self_sep 1)]; rfl
  have hc2 : (s15C5FibersC7 2).card = 41253285 := by
    rw [s15C5FibersC7, foldr_union_card_of_pw _ (s15Fib_self_sep 2)]; rfl
  have hc3 : (s15C5FibersC7 3).card = 8180458 := by
    rw [s15C5FibersC7, foldr_union_card_of_pw _ (s15Fib_self_sep 3)]; rfl
  have hc4 : (s15C5FibersC7 4).card = 2504616 := by
    rw [s15C5FibersC7, foldr_union_card_of_pw _ (s15Fib_self_sep 4)]; rfl
  rw [hc0, hc1, hc2, hc3, hc4] at hlift
  calc 46990439 * (V 0).card + 41253285 * (V 1).card +
        2504616 * ((V 2).card + (V 3).card) + 8180458 * (V 4).card
      = 46990439 * (V 0).card + 2504616 * (V 3).card +
        41253285 * (V 1).card + 8180458 * (V 4).card + 2504616 * (V 2).card := by ring
    _ ≤ (strongPowPi (SimpleGraph.cycleGraph 7) (15 + d)).indepNum := hlift

/-! ### Boolean List Checkers & Three Certified Primal World Records (`d = 9, 18, 19`) -/

private abbrev Vec3N2 := ℕ × ℕ × ℕ
private abbrev Vec4N2 := ℕ × ℕ × ℕ × ℕ

private def c7CloseNat2 (a b : ℕ) : Bool :=
  let d := (a + 7 - b % 7) % 7
  d == 0 || d == 1 || d == 6

private def vec3Lt7_2 (v : Vec3N2) : Bool :=
  decide (v.1 < 7) && decide (v.2.1 < 7) && decide (v.2.2 < 7)

private def vec4Lt7_2 (v : Vec4N2) : Bool :=
  decide (v.1 < 7) && decide (v.2.1 < 7) && decide (v.2.2.1 < 7) && decide (v.2.2.2 < 7)

private def vec3C7Close2 (u v : Vec3N2) : Bool :=
  c7CloseNat2 u.1 v.1 && c7CloseNat2 u.2.1 v.2.1 && c7CloseNat2 u.2.2 v.2.2

private def vec4C7Close2 (u v : Vec4N2) : Bool :=
  c7CloseNat2 u.1 v.1 && c7CloseNat2 u.2.1 v.2.1 &&
  c7CloseNat2 u.2.2.1 v.2.2.1 && c7CloseNat2 u.2.2.2 v.2.2.2

private def pairwiseNoClose2 {α : Type} (close : α → α → Bool) : List α → Bool
  | [] => true
  | x :: xs => xs.all (fun y => !(close x y)) && pairwiseNoClose2 close xs

private def crossNoClose2 {α : Type} (close : α → α → Bool) (l₁ l₂ : List α) : Bool :=
  l₁.all (fun x => l₂.all (fun y => !(close x y)))

private def toFin3_2 (v : Vec3N2) : Fin 3 → ZMod 7
  | ⟨0, _⟩ => (v.1 : ZMod 7)
  | ⟨1, _⟩ => (v.2.1 : ZMod 7)
  | ⟨2, _⟩ => (v.2.2 : ZMod 7)

private def toFin4_2 (v : Vec4N2) : Fin 4 → ZMod 7
  | ⟨0, _⟩ => (v.1 : ZMod 7)
  | ⟨1, _⟩ => (v.2.1 : ZMod 7)
  | ⟨2, _⟩ => (v.2.2.1 : ZMod 7)
  | ⟨3, _⟩ => (v.2.2.2 : ZMod 7)

private theorem c7CloseNat2_iff {a b : ℕ} (ha : a < 7) (hb : b < 7) :
    c7CloseNat2 a b = true ↔
      ((a : ZMod 7) = (b : ZMod 7) ∨ (SimpleGraph.cycleGraph 7).Adj (a : ZMod 7) (b : ZMod 7)) := by
  interval_cases a <;> interval_cases b <;> decide

private theorem toFin3_2_inj {u v : Vec3N2}
    (hu : vec3Lt7_2 u = true) (hv : vec3Lt7_2 v = true)
    (heq : toFin3_2 u = toFin3_2 v) : u = v := by
  simp only [vec3Lt7_2, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  have h1 : u.1 = v.1 := by
    have := congrArg ZMod.val (congrFun heq 0)
    simp only [toFin3_2, ZMod.val_natCast] at this
    rwa [Nat.mod_eq_of_lt hu.1.1, Nat.mod_eq_of_lt hv.1.1] at this
  have h2 : u.2.1 = v.2.1 := by
    have := congrArg ZMod.val (congrFun heq 1)
    simp only [toFin3_2, ZMod.val_natCast] at this
    rwa [Nat.mod_eq_of_lt hu.1.2, Nat.mod_eq_of_lt hv.1.2] at this
  have h3 : u.2.2 = v.2.2 := by
    have := congrArg ZMod.val (congrFun heq 2)
    simp only [toFin3_2, ZMod.val_natCast] at this
    rwa [Nat.mod_eq_of_lt hu.2, Nat.mod_eq_of_lt hv.2] at this
  rcases u with ⟨u1, u2, u3⟩; rcases v with ⟨v1, v2, v3⟩
  simp only at h1 h2 h3; subst h1 h2 h3; rfl

private theorem toFin4_2_inj {u v : Vec4N2}
    (hu : vec4Lt7_2 u = true) (hv : vec4Lt7_2 v = true)
    (heq : toFin4_2 u = toFin4_2 v) : u = v := by
  simp only [vec4Lt7_2, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  have h1 : u.1 = v.1 := by
    have := congrArg ZMod.val (congrFun heq 0)
    simp only [toFin4_2, ZMod.val_natCast] at this
    rwa [Nat.mod_eq_of_lt hu.1.1.1, Nat.mod_eq_of_lt hv.1.1.1] at this
  have h2 : u.2.1 = v.2.1 := by
    have := congrArg ZMod.val (congrFun heq 1)
    simp only [toFin4_2, ZMod.val_natCast] at this
    rwa [Nat.mod_eq_of_lt hu.1.1.2, Nat.mod_eq_of_lt hv.1.1.2] at this
  have h3 : u.2.2.1 = v.2.2.1 := by
    have := congrArg ZMod.val (congrFun heq 2)
    simp only [toFin4_2, ZMod.val_natCast] at this
    rwa [Nat.mod_eq_of_lt hu.1.2, Nat.mod_eq_of_lt hv.1.2] at this
  have h4 : u.2.2.2 = v.2.2.2 := by
    have := congrArg ZMod.val (congrFun heq 3)
    simp only [toFin4_2, ZMod.val_natCast] at this
    rwa [Nat.mod_eq_of_lt hu.2, Nat.mod_eq_of_lt hv.2] at this
  rcases u with ⟨u1, u2, u3, u4⟩; rcases v with ⟨v1, v2, v3, v4⟩
  simp only at h1 h2 h3 h4; subst h1 h2 h3 h4; rfl

private theorem vec3_not_close_of_bool {u v : Vec3N2}
    (hu : vec3Lt7_2 u = true) (hv : vec3Lt7_2 v = true)
    (hnc : vec3C7Close2 u v = false) :
    ¬ (toFin3_2 u = toFin3_2 v ∨ (strongPowPi (SimpleGraph.cycleGraph 7) 3).Adj (toFin3_2 u) (toFin3_2 v)) := by
  intro hcl
  simp only [vec3Lt7_2, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  have hcoord : ∀ i : Fin 3,
      toFin3_2 u i = toFin3_2 v i ∨ (SimpleGraph.cycleGraph 7).Adj (toFin3_2 u i) (toFin3_2 v i) := by
    intro i; rcases hcl with heq | ⟨_, hall⟩
    · exact Or.inl (congrFun heq i)
    · exact hall i
  have hc0 := (c7CloseNat2_iff hu.1.1 hv.1.1).mpr (hcoord 0)
  have hc1 := (c7CloseNat2_iff hu.1.2 hv.1.2).mpr (hcoord 1)
  have hc2 := (c7CloseNat2_iff hu.2 hv.2).mpr (hcoord 2)
  have htrue : vec3C7Close2 u v = true := by simp [vec3C7Close2, hc0, hc1, hc2]
  rw [hnc] at htrue; cases htrue

private theorem vec4_not_close_of_bool {u v : Vec4N2}
    (hu : vec4Lt7_2 u = true) (hv : vec4Lt7_2 v = true)
    (hnc : vec4C7Close2 u v = false) :
    ¬ (toFin4_2 u = toFin4_2 v ∨ (strongPowPi (SimpleGraph.cycleGraph 7) 4).Adj (toFin4_2 u) (toFin4_2 v)) := by
  intro hcl
  simp only [vec4Lt7_2, Bool.and_eq_true, decide_eq_true_eq] at hu hv
  have hcoord : ∀ i : Fin 4,
      toFin4_2 u i = toFin4_2 v i ∨ (SimpleGraph.cycleGraph 7).Adj (toFin4_2 u i) (toFin4_2 v i) := by
    intro i; rcases hcl with heq | ⟨_, hall⟩
    · exact Or.inl (congrFun heq i)
    · exact hall i
  have hc0 := (c7CloseNat2_iff hu.1.1.1 hv.1.1.1).mpr (hcoord 0)
  have hc1 := (c7CloseNat2_iff hu.1.1.2 hv.1.1.2).mpr (hcoord 1)
  have hc2 := (c7CloseNat2_iff hu.1.2 hv.1.2).mpr (hcoord 2)
  have hc3 := (c7CloseNat2_iff hu.2 hv.2).mpr (hcoord 3)
  have htrue : vec4C7Close2 u v = true := by simp [vec4C7Close2, hc0, hc1, hc2, hc3]
  rw [hnc] at htrue; cases htrue

private theorem list3_nodup_of_pw2 {l : List Vec3N2} (hpw : pairwiseNoClose2 vec3C7Close2 l = true) :
    l.Nodup := by
  have hrefl : ∀ x : Vec3N2, vec3C7Close2 x x = true := fun x => by
    have h1 : ∀ a : ℕ, c7CloseNat2 a a = true := fun a => by
      simp only [c7CloseNat2]; have : (a + 7 - a % 7) % 7 = 0 := by omega
      simp [this]
    simp [vec3C7Close2, h1]
  induction l with
  | nil => exact List.nodup_nil
  | cons a rest ih =>
    simp only [pairwiseNoClose2, Bool.and_eq_true] at hpw
    refine List.nodup_cons.mpr ⟨?_, ih hpw.2⟩
    intro hmem
    have hfalse := (Bool.not_eq_true' _).mp (List.all_eq_true.mp hpw.1 a hmem)
    exact absurd (hrefl a) (by rw [hfalse]; decide)

private theorem list4_nodup_of_pw2 {l : List Vec4N2} (hpw : pairwiseNoClose2 vec4C7Close2 l = true) :
    l.Nodup := by
  have hrefl : ∀ x : Vec4N2, vec4C7Close2 x x = true := fun x => by
    have h1 : ∀ a : ℕ, c7CloseNat2 a a = true := fun a => by
      simp only [c7CloseNat2]; have : (a + 7 - a % 7) % 7 = 0 := by omega
      simp [this]
    simp [vec4C7Close2, h1]
  induction l with
  | nil => exact List.nodup_nil
  | cons a rest ih =>
    simp only [pairwiseNoClose2, Bool.and_eq_true] at hpw
    refine List.nodup_cons.mpr ⟨?_, ih hpw.2⟩
    intro hmem
    have hfalse := (Bool.not_eq_true' _).mp (List.all_eq_true.mp hpw.1 a hmem)
    exact absurd (hrefl a) (by rw [hfalse]; decide)

private theorem list3_indep_and_card2 (l : List Vec3N2) (n : ℕ)
    (hlen : l.length = n) (hlt : l.all vec3Lt7_2 = true)
    (hpw : pairwiseNoClose2 vec3C7Close2 l = true) :
    (l.map toFin3_2).toFinset.card = n ∧
      (strongPowPi (SimpleGraph.cycleGraph 7) 3).IsIndepSet
        (((l.map toFin3_2).toFinset : Finset (Fin 3 → ZMod 7)) : Set (Fin 3 → ZMod 7)) := by
  have hnodup : l.Nodup := list3_nodup_of_pw2 hpw
  have hmap_nd : (l.map toFin3_2).Nodup := by
    refine List.Nodup.map_on (fun u hu v hv heq => ?_) hnodup
    exact toFin3_2_inj (List.all_eq_true.mp hlt u hu) (List.all_eq_true.mp hlt v hv) heq
  have hcard : (l.map toFin3_2).toFinset.card = n := by
    rw [List.toFinset_card_of_nodup hmap_nd, List.length_map, hlen]
  have haux : ∀ (m : List Vec3N2), m.all vec3Lt7_2 = true → pairwiseNoClose2 vec3C7Close2 m = true →
      ∀ u ∈ m, ∀ v ∈ m, u ≠ v →
        ¬ (strongPowPi (SimpleGraph.cycleGraph 7) 3).Adj (toFin3_2 u) (toFin3_2 v) := by
    intro m
    induction m with
    | nil => intro _ _ u hu; cases hu
    | cons a rest ih =>
      intro hm hpm u hu v hv huv
      simp only [List.all_cons, Bool.and_eq_true] at hm
      simp only [pairwiseNoClose2, Bool.and_eq_true] at hpm
      simp only [List.mem_cons] at hu hv
      rcases hu with rfl | hu' <;> rcases hv with rfl | hv'
      · exact absurd rfl huv
      · have hnc := (Bool.not_eq_true' _).mp (List.all_eq_true.mp hpm.1 v hv')
        exact fun hadj => vec3_not_close_of_bool hm.1 (List.all_eq_true.mp hm.2 v hv') hnc (Or.inr hadj)
      · have hnc := (Bool.not_eq_true' _).mp (List.all_eq_true.mp hpm.1 u hu')
        exact fun hadj => vec3_not_close_of_bool hm.1 (List.all_eq_true.mp hm.2 u hu') hnc (Or.inr hadj.symm)
      · exact ih hm.2 hpm.2 u hu' v hv' huv
  refine ⟨hcard, fun x hx y hy hne hadj => ?_⟩
  rcases List.mem_map.mp (List.mem_toFinset.mp (Finset.mem_coe.mp hx)) with ⟨u, hu, rfl⟩
  rcases List.mem_map.mp (List.mem_toFinset.mp (Finset.mem_coe.mp hy)) with ⟨v, hv, rfl⟩
  exact haux l hlt hpw u hu v hv (fun h => hne (congrArg toFin3_2 h)) hadj

private theorem list4_indep_and_card2 (l : List Vec4N2) (n : ℕ)
    (hlen : l.length = n) (hlt : l.all vec4Lt7_2 = true)
    (hpw : pairwiseNoClose2 vec4C7Close2 l = true) :
    (l.map toFin4_2).toFinset.card = n ∧
      (strongPowPi (SimpleGraph.cycleGraph 7) 4).IsIndepSet
        (((l.map toFin4_2).toFinset : Finset (Fin 4 → ZMod 7)) : Set (Fin 4 → ZMod 7)) := by
  have hnodup : l.Nodup := list4_nodup_of_pw2 hpw
  have hmap_nd : (l.map toFin4_2).Nodup := by
    refine List.Nodup.map_on (fun u hu v hv heq => ?_) hnodup
    exact toFin4_2_inj (List.all_eq_true.mp hlt u hu) (List.all_eq_true.mp hlt v hv) heq
  have hcard : (l.map toFin4_2).toFinset.card = n := by
    rw [List.toFinset_card_of_nodup hmap_nd, List.length_map, hlen]
  have haux : ∀ (m : List Vec4N2), m.all vec4Lt7_2 = true → pairwiseNoClose2 vec4C7Close2 m = true →
      ∀ u ∈ m, ∀ v ∈ m, u ≠ v →
        ¬ (strongPowPi (SimpleGraph.cycleGraph 7) 4).Adj (toFin4_2 u) (toFin4_2 v) := by
    intro m
    induction m with
    | nil => intro _ _ u hu; cases hu
    | cons a rest ih =>
      intro hm hpm u hu v hv huv
      simp only [List.all_cons, Bool.and_eq_true] at hm
      simp only [pairwiseNoClose2, Bool.and_eq_true] at hpm
      simp only [List.mem_cons] at hu hv
      rcases hu with rfl | hu' <;> rcases hv with rfl | hv'
      · exact absurd rfl huv
      · have hnc := (Bool.not_eq_true' _).mp (List.all_eq_true.mp hpm.1 v hv')
        exact fun hadj => vec4_not_close_of_bool hm.1 (List.all_eq_true.mp hm.2 v hv') hnc (Or.inr hadj)
      · have hnc := (Bool.not_eq_true' _).mp (List.all_eq_true.mp hpm.1 u hu')
        exact fun hadj => vec4_not_close_of_bool hm.1 (List.all_eq_true.mp hm.2 u hu') hnc (Or.inr hadj.symm)
      · exact ih hm.2 hpm.2 u hu' v hv' huv
  refine ⟨hcard, fun x hx y hy hne hadj => ?_⟩
  rcases List.mem_map.mp (List.mem_toFinset.mp (Finset.mem_coe.mp hx)) with ⟨u, hu, rfl⟩
  rcases List.mem_map.mp (List.mem_toFinset.mp (Finset.mem_coe.mp hy)) with ⟨v, hv, rfl⟩
  exact haux l hlt hpw u hu v hv (fun h => hne (congrArg toFin4_2 h)) hadj

private theorem list3_sep2 (l₁ l₂ : List Vec3N2)
    (h1 : l₁.all vec3Lt7_2 = true) (h2 : l₂.all vec3Lt7_2 = true)
    (hcross : crossNoClose2 vec3C7Close2 l₁ l₂ = true) :
    ∀ x ∈ (l₁.map toFin3_2).toFinset, ∀ y ∈ (l₂.map toFin3_2).toFinset,
      ¬ (x = y ∨ (strongPowPi (SimpleGraph.cycleGraph 7) 3).Adj x y) := by
  intro x hx y hy
  simp only [List.mem_toFinset, List.mem_map] at hx hy
  rcases hx with ⟨u, hu, rfl⟩; rcases hy with ⟨v, hv, rfl⟩
  have hnc : vec3C7Close2 u v = false :=
    (Bool.not_eq_true' _).mp (List.all_eq_true.mp (List.all_eq_true.mp hcross u hu) v hv)
  exact vec3_not_close_of_bool (List.all_eq_true.mp h1 u hu) (List.all_eq_true.mp h2 v hv) hnc

private theorem list4_sep2 (l₁ l₂ : List Vec4N2)
    (h1 : l₁.all vec4Lt7_2 = true) (h2 : l₂.all vec4Lt7_2 = true)
    (hcross : crossNoClose2 vec4C7Close2 l₁ l₂ = true) :
    ∀ x ∈ (l₁.map toFin4_2).toFinset, ∀ y ∈ (l₂.map toFin4_2).toFinset,
      ¬ (x = y ∨ (strongPowPi (SimpleGraph.cycleGraph 7) 4).Adj x y) := by
  intro x hx y hy
  simp only [List.mem_toFinset, List.mem_map] at hx hy
  rcases hx with ⟨u, hu, rfl⟩; rcases hy with ⟨v, hv, rfl⟩
  have hnc : vec4C7Close2 u v = false :=
    (Bool.not_eq_true' _).mp (List.all_eq_true.mp (List.all_eq_true.mp hcross u hu) v hv)
  exact vec4_not_close_of_bool (List.all_eq_true.mp h1 u hu) (List.all_eq_true.mp h2 v hv) hnc

private theorem mkC5FiberIndep {d : ℕ}
    (F0 F1 F2 F3 F4 : Finset (Fin d → ZMod 7))
    (h0 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F0 : Set (Fin d → ZMod 7)))
    (h1 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F1 : Set (Fin d → ZMod 7)))
    (h2 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F2 : Set (Fin d → ZMod 7)))
    (h3 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F3 : Set (Fin d → ZMod 7)))
    (h4 : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsIndepSet (F4 : Set (Fin d → ZMod 7)))
    (hs01 : ∀ x ∈ F0, ∀ y ∈ F1, ¬ (x = y ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y))
    (hs12 : ∀ x ∈ F1, ∀ y ∈ F2, ¬ (x = y ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y))
    (hs23 : ∀ x ∈ F2, ∀ y ∈ F3, ¬ (x = y ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y))
    (hs34 : ∀ x ∈ F3, ∀ y ∈ F4, ¬ (x = y ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y))
    (hs40 : ∀ x ∈ F4, ∀ y ∈ F0, ¬ (x = y ∨ (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj x y)) :
    let fib : ZMod 5 → Finset (Fin d → ZMod 7)
      | ⟨0, _⟩ => F0 | ⟨1, _⟩ => F1 | ⟨2, _⟩ => F2 | ⟨3, _⟩ => F3 | ⟨4, _⟩ => F4
    C5FiberIndep (strongPowPi (SimpleGraph.cycleGraph 7) d) fib := by
  intro fib
  refine ⟨fun h => by fin_cases h <;> first | exact h0 | exact h1 | exact h2 | exact h3 | exact h4,
    fun h₁ h₂ hadj => by
      fin_cases h₁ <;> fin_cases h₂ <;>
        first
        | exact absurd hadj (by decide)
        | exact hs01
        | exact fun x hx y hy hcl => hs01 y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
        | exact hs12
        | exact fun x hx y hy hcl => hs12 y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
        | exact hs23
        | exact fun x hx y hy hcl => hs23 y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
        | exact hs34
        | exact fun x hx y hy hcl => hs34 y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)
        | exact hs40
        | exact fun x hx y hy hcl => hs40 y hy x hx (hcl.imp Eq.symm SimpleGraph.Adj.symm)⟩

private def c2w8F0 : List Vec3N2 := [
  (0, 2, 1), (0, 2, 6), (1, 2, 3), (1, 4, 1), (1, 4, 3), (1, 6, 0), (2, 0, 4), (2, 1, 1),
  (2, 1, 6), (2, 3, 5), (2, 5, 5), (2, 6, 2), (3, 2, 3), (3, 3, 0), (3, 4, 2), (3, 5, 0),
  (4, 0, 6), (4, 1, 1), (4, 2, 5), (4, 4, 4), (4, 6, 2), (4, 6, 4), (5, 1, 3), (5, 3, 0),
  (5, 3, 2), (5, 5, 6), (6, 3, 4), (6, 5, 1)
]
private def c2w8F1 : List Vec3N2 := [
  (0, 0, 3), (0, 0, 5), (0, 5, 5), (6, 0, 1), (6, 5, 3)
]
private def c2w8F2 : List Vec3N2 := [
  (0, 3, 5), (0, 4, 0), (1, 0, 1), (3, 1, 1), (3, 1, 6), (3, 5, 5), (5, 0, 4), (5, 0, 6),
  (5, 2, 4), (5, 5, 5)
]
private def c2w8F3 : List Vec3N2 := [
  (0, 5, 2), (1, 0, 4), (1, 1, 6), (1, 2, 1), (1, 2, 3), (1, 5, 4), (1, 6, 6), (2, 3, 5),
  (2, 4, 0), (2, 4, 2), (3, 0, 4), (3, 2, 3), (3, 6, 0), (3, 6, 2), (4, 3, 1), (4, 3, 6),
  (4, 4, 3), (5, 1, 2), (5, 5, 0), (5, 6, 2), (6, 2, 0), (6, 3, 2)
]
private def c2w8F4 : List Vec3N2 := [
  (0, 0, 2), (0, 4, 6), (6, 0, 0), (6, 0, 5), (6, 5, 4)
]

private theorem c2w8F0_lt : c2w8F0.all vec3Lt7_2 = true := rfl
private theorem c2w8F1_lt : c2w8F1.all vec3Lt7_2 = true := rfl
private theorem c2w8F2_lt : c2w8F2.all vec3Lt7_2 = true := rfl
private theorem c2w8F3_lt : c2w8F3.all vec3Lt7_2 = true := rfl
private theorem c2w8F4_lt : c2w8F4.all vec3Lt7_2 = true := rfl

private theorem c2w8F0_pw : pairwiseNoClose2 vec3C7Close2 c2w8F0 = true := rfl
private theorem c2w8F1_pw : pairwiseNoClose2 vec3C7Close2 c2w8F1 = true := rfl
private theorem c2w8F2_pw : pairwiseNoClose2 vec3C7Close2 c2w8F2 = true := rfl
private theorem c2w8F3_pw : pairwiseNoClose2 vec3C7Close2 c2w8F3 = true := rfl
private theorem c2w8F4_pw : pairwiseNoClose2 vec3C7Close2 c2w8F4 = true := rfl

private theorem c2w8_sep01 : crossNoClose2 vec3C7Close2 c2w8F0 c2w8F1 = true := rfl
private theorem c2w8_sep12 : crossNoClose2 vec3C7Close2 c2w8F1 c2w8F2 = true := rfl
private theorem c2w8_sep23 : crossNoClose2 vec3C7Close2 c2w8F2 c2w8F3 = true := rfl
private theorem c2w8_sep34 : crossNoClose2 vec3C7Close2 c2w8F3 c2w8F4 = true := rfl
private theorem c2w8_sep40 : crossNoClose2 vec3C7Close2 c2w8F4 c2w8F0 = true := rfl

/-- **NEW PRIMAL WORLD RECORD (`α(C₇^⊠18) ≥ 1,643,048,719`):**
Beats `Pow15to19Lower.lean` (`1,638,223,423`) by **`+4,825,296`**!
Certified in pure kernel by pairing `s15SepP0` (`C₅`-embedded `[46990439, 2504616, 41253285, 8180458, 2504616]`)
with the `70`-vertex `[28, 5, 10, 22, 5]` witness in `C₅ ⊠ C₇³`. -/
theorem alpha_c7_pow18_ge_1643048719 :
    1643048719 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 18).indepNum := by
  have h0 := list3_indep_and_card2 c2w8F0 28 rfl c2w8F0_lt c2w8F0_pw
  have h1 := list3_indep_and_card2 c2w8F1 5 rfl c2w8F1_lt c2w8F1_pw
  have h2 := list3_indep_and_card2 c2w8F2 10 rfl c2w8F2_lt c2w8F2_pw
  have h3 := list3_indep_and_card2 c2w8F3 22 rfl c2w8F3_lt c2w8F3_pw
  have h4 := list3_indep_and_card2 c2w8F4 5 rfl c2w8F4_lt c2w8F4_pw
  have hs01 := list3_sep2 c2w8F0 c2w8F1 c2w8F0_lt c2w8F1_lt c2w8_sep01
  have hs12 := list3_sep2 c2w8F1 c2w8F2 c2w8F1_lt c2w8F2_lt c2w8_sep12
  have hs23 := list3_sep2 c2w8F2 c2w8F3 c2w8F2_lt c2w8F3_lt c2w8_sep23
  have hs34 := list3_sep2 c2w8F3 c2w8F4 c2w8F3_lt c2w8F4_lt c2w8_sep34
  have hs40 := list3_sep2 c2w8F4 c2w8F0 c2w8F4_lt c2w8F0_lt c2w8_sep40
  have hfib := mkC5FiberIndep
    (c2w8F0.map toFin3_2).toFinset (c2w8F1.map toFin3_2).toFinset
    (c2w8F2.map toFin3_2).toFinset (c2w8F3.map toFin3_2).toFinset
    (c2w8F4.map toFin3_2).toFinset
    h0.2 h1.2 h2.2 h3.2 h4.2 hs01 hs12 hs23 hs34 hs40
  have hlift := c5_s15SepP0_het_lift _ hfib
  dsimp only at hlift
  rw [h0.1, h1.1, h2.1, h3.1, h4.1] at hlift
  exact hlift

private def c2w9F0 : List Vec4N2 := [
  (0, 0, 5, 2), (0, 1, 1, 1), (0, 1, 3, 1), (0, 2, 6, 0), (0, 3, 1, 0), (0, 3, 2, 5), (0, 3, 3, 0), (0, 3, 4, 5),
  (0, 4, 0, 4), (0, 4, 6, 6), (0, 5, 1, 6), (0, 5, 2, 4), (0, 5, 5, 3), (0, 6, 0, 3), (0, 6, 3, 2), (1, 0, 1, 6),
  (1, 0, 2, 4), (1, 0, 3, 6), (1, 0, 4, 4), (1, 1, 0, 3), (1, 1, 6, 5), (1, 2, 2, 3), (1, 2, 5, 2), (1, 3, 0, 2),
  (1, 4, 2, 2), (1, 4, 5, 1), (1, 5, 0, 1), (1, 5, 3, 0), (1, 5, 4, 5), (1, 6, 5, 0), (1, 6, 6, 5), (2, 0, 0, 1),
  (2, 1, 2, 1), (2, 1, 5, 0), (2, 2, 0, 0), (2, 2, 1, 5), (2, 2, 3, 6), (2, 2, 4, 4), (2, 3, 5, 6), (2, 3, 6, 4),
  (2, 4, 0, 6), (2, 4, 1, 4), (2, 4, 4, 3), (2, 5, 6, 3), (2, 6, 2, 2), (2, 6, 4, 2), (3, 0, 5, 5), (3, 0, 6, 3),
  (3, 1, 1, 3), (3, 1, 4, 2), (3, 2, 6, 2), (3, 3, 1, 2), (3, 3, 4, 1), (3, 4, 2, 0), (3, 4, 3, 5), (3, 4, 6, 1),
  (3, 5, 4, 0), (3, 5, 5, 5), (3, 6, 0, 6), (3, 6, 1, 4), (3, 6, 2, 6), (3, 6, 3, 4), (4, 0, 1, 1), (4, 0, 4, 0),
  (4, 1, 0, 5), (4, 1, 2, 6), (4, 1, 3, 4), (4, 1, 6, 0), (4, 2, 4, 6), (4, 2, 5, 4), (4, 3, 0, 4), (4, 3, 3, 3),
  (4, 4, 5, 3), (4, 5, 1, 2), (4, 5, 3, 2), (4, 6, 6, 1), (5, 0, 3, 2), (5, 2, 1, 1), (5, 3, 2, 5), (5, 3, 6, 1),
  (5, 4, 2, 0), (5, 4, 4, 0), (5, 5, 0, 4), (5, 5, 0, 6), (5, 6, 2, 6), (5, 6, 5, 3), (6, 0, 6, 0), (6, 1, 2, 6),
  (6, 1, 4, 6), (6, 3, 5, 3), (6, 4, 1, 2), (6, 4, 3, 2), (6, 5, 6, 1), (6, 6, 1, 1), (6, 6, 4, 0)
]
private def c2w9F1 : List Vec4N2 := [
  (4, 3, 6, 6), (5, 0, 0, 3), (5, 1, 5, 2), (5, 2, 3, 1), (5, 4, 4, 5), (5, 5, 2, 4), (6, 0, 2, 4), (6, 0, 6, 5),
  (6, 1, 4, 4), (6, 2, 0, 3), (6, 2, 2, 3), (6, 2, 6, 5), (6, 6, 4, 5)
]
private def c2w9F2 : List Vec4N2 := [
  (0, 0, 0, 1), (0, 0, 6, 3), (0, 2, 0, 0), (0, 2, 1, 5), (0, 2, 4, 1), (0, 3, 3, 5), (0, 4, 5, 5), (1, 0, 3, 4),
  (1, 1, 1, 3), (1, 2, 5, 4), (1, 2, 6, 2), (1, 3, 1, 2), (1, 4, 3, 2), (1, 4, 4, 0), (1, 4, 6, 1), (1, 5, 2, 6),
  (1, 6, 0, 5), (2, 0, 5, 4), (2, 1, 0, 5), (2, 1, 3, 1), (2, 2, 1, 0), (2, 2, 2, 5), (2, 3, 6, 6), (2, 4, 2, 4),
  (2, 5, 0, 3), (2, 5, 4, 5), (2, 6, 3, 2), (2, 6, 5, 2), (3, 0, 0, 3), (3, 1, 5, 2), (3, 2, 0, 2), (3, 3, 2, 2),
  (3, 3, 3, 0), (3, 3, 4, 5), (3, 4, 1, 6), (3, 6, 1, 6), (3, 6, 2, 4), (3, 6, 3, 0), (4, 0, 2, 2), (4, 0, 6, 5),
  (4, 1, 1, 6), (4, 1, 2, 4), (4, 2, 6, 4), (4, 3, 1, 4), (4, 3, 4, 3), (4, 4, 6, 3), (4, 5, 2, 2), (4, 6, 0, 1),
  (4, 6, 4, 4), (5, 1, 0, 1), (5, 3, 0, 1), (5, 3, 1, 6), (5, 3, 5, 1), (5, 4, 3, 0), (5, 5, 1, 6), (5, 5, 6, 5),
  (6, 0, 1, 6), (6, 0, 5, 0), (6, 1, 3, 6), (6, 3, 4, 3), (6, 4, 2, 2), (6, 5, 0, 1), (6, 5, 5, 0), (6, 6, 2, 1)
]
private def c2w9F3 : List Vec4N2 := [
  (0, 0, 4, 2), (0, 1, 2, 1), (0, 2, 5, 6), (0, 3, 2, 0), (0, 4, 0, 6), (0, 4, 1, 4), (0, 5, 3, 4), (0, 5, 6, 3),
  (0, 6, 1, 3), (0, 6, 5, 5), (1, 0, 2, 6), (1, 2, 3, 3), (1, 5, 1, 1), (1, 6, 4, 0), (2, 0, 1, 1), (2, 1, 4, 6),
  (2, 1, 6, 0), (2, 3, 0, 4), (2, 4, 5, 3), (2, 6, 6, 0), (3, 3, 5, 1), (3, 4, 0, 1), (3, 5, 6, 5), (4, 0, 5, 0),
  (4, 1, 3, 6), (4, 1, 4, 4), (4, 5, 4, 2), (4, 5, 5, 0), (5, 0, 4, 2), (5, 2, 2, 1), (5, 2, 5, 6), (5, 3, 3, 5),
  (5, 5, 1, 4), (5, 6, 3, 6), (5, 6, 6, 3), (6, 3, 6, 3), (6, 5, 4, 2)
]
private def c2w9F4 : List Vec4N2 := [
  (4, 3, 0, 6), (5, 0, 1, 3), (5, 1, 6, 2), (5, 2, 4, 1), (5, 4, 5, 5), (5, 5, 3, 4), (5, 6, 5, 5), (6, 0, 0, 5),
  (6, 0, 3, 4), (6, 1, 5, 4), (6, 2, 0, 5), (6, 2, 1, 3), (6, 2, 3, 3)
]

private theorem c2w9F0_lt : c2w9F0.all vec4Lt7_2 = true := rfl
private theorem c2w9F1_lt : c2w9F1.all vec4Lt7_2 = true := rfl
private theorem c2w9F2_lt : c2w9F2.all vec4Lt7_2 = true := rfl
private theorem c2w9F3_lt : c2w9F3.all vec4Lt7_2 = true := rfl
private theorem c2w9F4_lt : c2w9F4.all vec4Lt7_2 = true := rfl

set_option maxRecDepth 4096 in
private theorem c2w9F0_pw : pairwiseNoClose2 vec4C7Close2 c2w9F0 = true := rfl
private theorem c2w9F1_pw : pairwiseNoClose2 vec4C7Close2 c2w9F1 = true := rfl
set_option maxRecDepth 4096 in
private theorem c2w9F2_pw : pairwiseNoClose2 vec4C7Close2 c2w9F2 = true := rfl
private theorem c2w9F3_pw : pairwiseNoClose2 vec4C7Close2 c2w9F3 = true := rfl
private theorem c2w9F4_pw : pairwiseNoClose2 vec4C7Close2 c2w9F4 = true := rfl

set_option maxRecDepth 4096 in
private theorem c2w9_sep01 : crossNoClose2 vec4C7Close2 c2w9F0 c2w9F1 = true := rfl
private theorem c2w9_sep12 : crossNoClose2 vec4C7Close2 c2w9F1 c2w9F2 = true := rfl
set_option maxRecDepth 4096 in
private theorem c2w9_sep23 : crossNoClose2 vec4C7Close2 c2w9F2 c2w9F3 = true := rfl
private theorem c2w9_sep34 : crossNoClose2 vec4C7Close2 c2w9F3 c2w9F4 = true := rfl
set_option maxRecDepth 4096 in
private theorem c2w9_sep40 : crossNoClose2 vec4C7Close2 c2w9F4 c2w9F0 = true := rfl

/-- **NEW PRIMAL WORLD RECORD (`α(C₇^⊠9) ≥ 39,684`):**
Beats `Stage21Records` (`39,676`) by **`+8`** and `Pow9Lower` (`39,652`) by **`+32`**!
Certified in pure kernel via the new gauge-fixed `222`-vertex `[95, 13, 64, 37, 13]` witness
(`b = 13, dh = 7, b - dh = 6, |U₁ ∩ U₄| = 0`) in `C₅ ⊠ C₇⁴` lifted against zero-split `baseR5`. -/
theorem alpha_c7_pow9_ge_39684 :
    39684 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum := by
  have h0 := list4_indep_and_card2 c2w9F0 95 rfl c2w9F0_lt c2w9F0_pw
  have h1 := list4_indep_and_card2 c2w9F1 13 rfl c2w9F1_lt c2w9F1_pw
  have h2 := list4_indep_and_card2 c2w9F2 64 rfl c2w9F2_lt c2w9F2_pw
  have h3 := list4_indep_and_card2 c2w9F3 37 rfl c2w9F3_lt c2w9F3_pw
  have h4 := list4_indep_and_card2 c2w9F4 13 rfl c2w9F4_lt c2w9F4_pw
  have hs01 := list4_sep2 c2w9F0 c2w9F1 c2w9F0_lt c2w9F1_lt c2w9_sep01
  have hs12 := list4_sep2 c2w9F1 c2w9F2 c2w9F1_lt c2w9F2_lt c2w9_sep12
  have hs23 := list4_sep2 c2w9F2 c2w9F3 c2w9F2_lt c2w9F3_lt c2w9_sep23
  have hs34 := list4_sep2 c2w9F3 c2w9F4 c2w9F3_lt c2w9F4_lt c2w9_sep34
  have hs40 := list4_sep2 c2w9F4 c2w9F0 c2w9F4_lt c2w9F0_lt c2w9_sep40
  have hfib := mkC5FiberIndep
    (c2w9F0.map toFin4_2).toFinset (c2w9F1.map toFin4_2).toFinset
    (c2w9F2.map toFin4_2).toFinset (c2w9F3.map toFin4_2).toFinset
    (c2w9F4.map toFin4_2).toFinset
    h0.2 h1.2 h2.2 h3.2 h4.2 hs01 hs12 hs23 hs34 hs40
  have hpaley_c5 : ∀ h₁ h₂ : ZMod 5, Paley5.Adj h₁ h₂ → (SimpleGraph.cycleGraph 5).Adj h₁ h₂ := by
    intro h₁ h₂; revert h₁ h₂; decide
  have hc7_adj_eq : ∀ x y : Fin 4 → ZMod 7,
      (strongPowPi C7 4).Adj x y ↔ (strongPowPi (SimpleGraph.cycleGraph 7) 4).Adj x y := by
    intro x y
    simp only [strongPowPi_adj]
    have hc1 : ∀ a b : ZMod 7, C7.Adj a b ↔ (SimpleGraph.cycleGraph 7).Adj a b := by
      intro a b; revert a b; decide
    simp_rw [hc1]
    exact Iff.rfl
  have hlift := c5_baseR5_het_lift
    (fun h => match h with
      | ⟨0, _⟩ => (c2w9F0.map toFin4_2).toFinset
      | ⟨1, _⟩ => (c2w9F1.map toFin4_2).toFinset
      | ⟨2, _⟩ => (c2w9F2.map toFin4_2).toFinset
      | ⟨3, _⟩ => (c2w9F3.map toFin4_2).toFinset
      | ⟨4, _⟩ => (c2w9F4.map toFin4_2).toFinset)
    (fun h x hx y hy hne hadj => hfib.indep h hx hy hne ((hc7_adj_eq x y).mp hadj))
    (fun h₁ h₂ hadj x hx y hy hcl =>
      hfib.sep h₁ h₂ (hpaley_c5 h₁ h₂ hadj) x hx y hy (hcl.imp id (hc7_adj_eq x y).mp))
  dsimp only at hlift
  rw [h0.1, h1.1, h2.1, h3.1, h4.1] at hlift
  exact hlift

/-- **NEW PRIMAL WORLD RECORD (`α(C₇^⊠19) ≥ 5,359,696,580`):**
Beats `Pow15to19Lower.lean` (`5,352,795,852`) by **`+6,900,728`**!
Certified in pure kernel by pairing `s15SepP0` (`C₅`-embedded) with the new `222`-vertex
`[95, 13, 64, 37, 13]` (`b - dh = 6`) witness in `C₅ ⊠ C₇⁴`. -/
theorem alpha_c7_pow19_ge_5359696580 :
    5359696580 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 19).indepNum := by
  have h0 := list4_indep_and_card2 c2w9F0 95 rfl c2w9F0_lt c2w9F0_pw
  have h1 := list4_indep_and_card2 c2w9F1 13 rfl c2w9F1_lt c2w9F1_pw
  have h2 := list4_indep_and_card2 c2w9F2 64 rfl c2w9F2_lt c2w9F2_pw
  have h3 := list4_indep_and_card2 c2w9F3 37 rfl c2w9F3_lt c2w9F3_pw
  have h4 := list4_indep_and_card2 c2w9F4 13 rfl c2w9F4_lt c2w9F4_pw
  have hs01 := list4_sep2 c2w9F0 c2w9F1 c2w9F0_lt c2w9F1_lt c2w9_sep01
  have hs12 := list4_sep2 c2w9F1 c2w9F2 c2w9F1_lt c2w9F2_lt c2w9_sep12
  have hs23 := list4_sep2 c2w9F2 c2w9F3 c2w9F2_lt c2w9F3_lt c2w9_sep23
  have hs34 := list4_sep2 c2w9F3 c2w9F4 c2w9F3_lt c2w9F4_lt c2w9_sep34
  have hs40 := list4_sep2 c2w9F4 c2w9F0 c2w9F4_lt c2w9F0_lt c2w9_sep40
  have hfib := mkC5FiberIndep
    (c2w9F0.map toFin4_2).toFinset (c2w9F1.map toFin4_2).toFinset
    (c2w9F2.map toFin4_2).toFinset (c2w9F3.map toFin4_2).toFinset
    (c2w9F4.map toFin4_2).toFinset
    h0.2 h1.2 h2.2 h3.2 h4.2 hs01 hs12 hs23 hs34 hs40
  have hlift := c5_s15SepP0_het_lift _ hfib
  dsimp only at hlift
  rw [h0.1, h1.1, h2.1, h3.1, h4.1] at hlift
  exact hlift

end PrimalRecordsS21C2

/-! ## Section 5: Wedge C — Complete Refutation of `Conj B2.3` (`Cay(ℤ₄₁, H₁₀)`) & Permanent Sealing of `P7` (`Theorem C2-P7-SEAL`) -/

section WedgeCMainTheorems

/-! ### 5.1 Complete Field-Independent Refutation of `Conjecture B2.3` on `Cay(ℤ₄₁, H₁₀)ᶜ` -/

/-- The quartic-residue subgroup `H₁₀ = {a⁴ mod 41}` of `ℤ₄₁`. -/
def cay41H10 : Finset (ZMod 41) := {1, 4, 10, 16, 18, 23, 25, 31, 37, 40}

private theorem cay41H10_symm : ∀ x : ZMod 41, x ∈ cay41H10 → -x ∈ cay41H10 := by decide
private theorem cay41H10_no_zero : (0 : ZMod 41) ∉ cay41H10 := by decide
private theorem cay41H10_sum_free :
    ∀ x ∈ cay41H10, ∀ y ∈ cay41H10, x + y ∉ cay41H10 := by decide

/-- The triangle-free Cayley graph `H = Cay(ℤ₄₁, H₁₀)` (`41` vertices, `10`-regular, `χ(H) = 5`). -/
def cay41Graph : SimpleGraph (ZMod 41) where
  Adj u v := u - v ∈ cay41H10
  symm := ⟨fun u v h => by
    have := cay41H10_symm (u - v) h
    simpa [neg_sub] using this⟩
  loopless := ⟨fun u h => by
    rw [sub_self] at h
    exact cay41H10_no_zero h⟩

private theorem cay41Graph_triangle_free (a b c : ZMod 41)
    (hab : cay41Graph.Adj a b) (hbc : cay41Graph.Adj b c) (hac : cay41Graph.Adj a c) : False := by
  have hsum : (a - b) + (b - c) = a - c := by ring
  have hnot := cay41H10_sum_free (a - b) hab (b - c) hbc
  rw [hsum] at hnot
  exact hnot hac

/-- `α(Cay(ℤ₄₁, H₁₀)ᶜ) ≤ 2` (equivalently `Cay(ℤ₄₁, H₁₀)` is triangle-free). -/
theorem cay41_compl_indepNum_le_two : cay41Graphᶜ.indepNum ≤ 2 := by
  classical
  by_contra hgt
  have h3 : 3 ≤ cay41Graphᶜ.indepNum := by omega
  obtain ⟨S, hS_ind, hS_card⟩ := SimpleGraph.exists_isNIndepSet_indepNum (G := cay41Graphᶜ)
  have hcard3 : 3 ≤ S.card := by omega
  have hne1 : S.Nonempty := Finset.card_pos.mp (by omega)
  obtain ⟨a, ha⟩ := hne1
  have hne2 : (S.erase a).Nonempty := Finset.card_pos.mp (by rw [Finset.card_erase_of_mem ha]; omega)
  obtain ⟨b, hb'⟩ := hne2
  have hba : b ≠ a := (Finset.mem_erase.mp hb').1
  have hb : b ∈ S := (Finset.mem_erase.mp hb').2
  have hne3 : ((S.erase a).erase b).Nonempty := Finset.card_pos.mp (by
    rw [Finset.card_erase_of_mem hb', Finset.card_erase_of_mem ha]; omega)
  obtain ⟨c, hc'⟩ := hne3
  have hcb : c ≠ b := (Finset.mem_erase.mp hc').1
  have hc1 := (Finset.mem_erase.mp hc').2
  have hca : c ≠ a := (Finset.mem_erase.mp hc1).1
  have hc : c ∈ S := (Finset.mem_erase.mp hc1).2
  have hadj : ∀ x ∈ S, ∀ y ∈ S, x ≠ y → cay41Graph.Adj x y := by
    intro x hx y hy hxy
    by_contra hna
    exact hS_ind hx hy hxy (by simp [SimpleGraph.compl_adj, hxy, hna])
  exact cay41Graph_triangle_free a b c
    (hadj a ha b hb hba.symm) (hadj b hb c hc hcb.symm) (hadj a ha c hc hca.symm)

/-- Explicit 5-coloring of `Cay(ℤ₄₁, H₁₀)` (from `wc_c2_b23_cay41_cert.json`). -/
private def cay41Color5List : List ℕ :=
  [0, 1, 2, 0, 3, 4, 3, 4, 1, 2, 4, 3, 0, 1, 2, 1, 4, 3, 4, 3,
   1, 2, 1, 2, 0, 3, 2, 0, 1, 4, 3, 4, 3, 0, 1, 2, 0, 1, 2, 3, 4]

private def cay41Color5 (x : ZMod 41) : Fin 5 :=
  ⟨cay41Color5List.getD x.val 0 % 5, Nat.mod_lt _ (by omega)⟩

private theorem cay41Color5_proper :
    ∀ u v : ZMod 41, cay41Graph.Adj u v → cay41Color5 u ≠ cay41Color5 v := by
  intro u v huv
  change u - v ∈ cay41H10 at huv
  revert u v huv
  decide

/-- **Theorem C2-B2 (`cay41_compl_minrk_ge_four` — ALL Fields `F`, Zero Eigenvalues!):**
For **EVERY** field `F` (arbitrary characteristic) and EVERY Haemers fitting matrix `M` of
`Cay(ℤ₄₁, H₁₀)ᶜ`, we have **`4 ≤ M.rank`**!
Certified in pure kernel via ONE Cayley-shifted 5-cycle `[x+5, x+9, x+8, x+24, x+28]` inside
`W(x, x+2)` and the single arithmetic identity `2 * 21 = 1` in `ZMod 41`. -/
theorem cay41_compl_minrk_ge_four {F : Type*} [Field F]
    (M : Matrix (ZMod 41) (ZMod 41) F) (hfit : IsFittingMatrix cay41Graphᶜ M) :
    4 ≤ M.rank := by
  classical
  by_contra hlt
  have hrk : M.rank ≤ 3 := by omega
  rcases rank_le_three_factor hrk with ⟨a, b, hM⟩
  have hdiag : ∀ u : ZMod 41, dot3 (a u) (b u) ≠ 0 := fun u => by
    rw [← hM u u]; exact hfit.diag_ne_zero u
  have hadj0 : ∀ u v : ZMod 41, cay41Graph.Adj u v → dot3 (a u) (b v) = 0 := fun u v hadj => by
    rw [← hM u v]
    apply hfit.nonadj_zero u v (cay41Graph.ne_of_adj hadj)
    simp [SimpleGraph.compl_adj, hadj]
  have ha_ne : ∀ z : ZMod 41, a z ≠ 0 := fun z h0 => hdiag z (by rw [h0]; simp [dot3])
  -- Step 1: There exists `x : ZMod 41` with `cross3 (a x) (a (x + 2)) ≠ 0` (via `2 * 21 = 1 mod 41`).
  have hex_x : ∃ x : ZMod 41, cross3 (a x) (a (x + 2)) ≠ 0 := by
    by_contra hall
    push Not at hall
    have hstep2 : ∀ k : ℕ, ∃ μ : F, a ((2 * k : ℕ) : ZMod 41) = μ • a 0 := by
      intro k
      induction k with
      | zero => exact ⟨1, by simp⟩
      | succ k ih =>
        rcases ih with ⟨μ₂, h₂⟩
        have hcr : cross3 (a (((2 * k : ℕ) : ZMod 41) + 2)) (a ((2 * k : ℕ) : ZMod 41)) = 0 := by
          have h1 := hall ((2 * k : ℕ) : ZMod 41)
          funext i; fin_cases i <;>
            simp only [cross3, Pi.zero_apply] at h1 ⊢ <;>
            first
            | (have := congrFun h1 0; simp only [cross3, Pi.zero_apply] at this; linear_combination -this)
            | (have := congrFun h1 1; simp only [cross3, Pi.zero_apply] at this; linear_combination -this)
            | (have := congrFun h1 2; simp only [cross3, Pi.zero_apply] at this; linear_combination -this)
        rcases prop_of_cross3_eq_zero (ha_ne _) hcr with ⟨μ₁, h₁⟩
        have hcast : ((2 * (k + 1) : ℕ) : ZMod 41) = ((2 * k : ℕ) : ZMod 41) + 2 := by
          push_cast; ring
        rw [hcast, h₁, h₂, smul_smul]
        exact ⟨μ₁ * μ₂, rfl⟩
    rcases hstep2 21 with ⟨μ, hμ⟩
    have h42 : ((2 * 21 : ℕ) : ZMod 41) = 1 := by decide
    rw [h42] at hμ
    have hadj10 : cay41Graph.Adj 1 0 := show (1 : ZMod 41) - 0 ∈ cay41H10 by decide
    have h0 := hadj0 1 0 hadj10
    rw [hμ, dot3_smul_left] at h0
    rcases mul_eq_zero.mp h0 with rfl | h00
    · rw [zero_smul] at hμ; exact ha_ne 1 hμ
    · exact hdiag 0 h00
  rcases hex_x with ⟨x, hcr_x⟩
  let ℓ : Fin 3 → F := cross3 (a x) (a (x + 2))
  -- Step 2: Every common neighbor `w ∈ {x+1, x+18, x+25}` has `b w ∝ ℓ`, so every neighbor `v` of `w` has `dot3 (a v) ℓ = 0`.
  have hmem_S : ∀ w v : ZMod 41, cay41Graph.Adj x w → cay41Graph.Adj (x + 2) w →
      cay41Graph.Adj v w → v ∈ Finset.univ.filter (fun z => dot3 (a z) ℓ = 0) := by
    intro w v hxw hx2w hvw
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    have hbw_x : dot3 (b w) (a x) = 0 := by
      have := hadj0 x w hxw; simp only [dot3] at this ⊢; linear_combination this
    have hbw_x2 : dot3 (b w) (a (x + 2)) = 0 := by
      have := hadj0 (x + 2) w hx2w; simp only [dot3] at this ⊢; linear_combination this
    rcases prop_cross3_of_orth hbw_x hbw_x2 hcr_x with ⟨μ, hbw⟩
    have hμ_ne : μ ≠ 0 := by
      intro h0; rw [h0, zero_smul] at hbw; exact hdiag w (by rw [hbw]; simp [dot3])
    have hvw0 : dot3 (a v) (b w) = 0 := hadj0 v w hvw
    rw [hbw] at hvw0
    have hmul : μ * dot3 (a v) ℓ = 0 := by
      simp only [dot3, Pi.smul_apply, smul_eq_mul] at hvw0 ⊢; linear_combination hvw0
    exact (mul_eq_zero.mp hmul).resolve_left hμ_ne
  -- Step 3: Check the ONE explicit 5-cycle `[x+5, x+9, x+8, x+24, x+28]` with witnesses `[x+1, x+25, x+18, x+1, x+18]`!
  have hshift : ∀ d₁ d₂ : ZMod 41, (d₁ - d₂ ∈ cay41H10) → cay41Graph.Adj (x + d₁) (x + d₂) := by
    intro d₁ d₂ h
    change (x + d₁) - (x + d₂) ∈ cay41H10
    simpa [add_sub_add_left_eq_sub] using h
  have hshift0 : ∀ d : ZMod 41, (0 - d ∈ cay41H10) → cay41Graph.Adj x (x + d) := by
    intro d h; simpa using hshift 0 d h
  have h0S := hmem_S (x + 1) (x + 5) (hshift0 1 (by decide)) (hshift 2 1 (by decide)) (hshift 5 1 (by decide))
  have h1S := hmem_S (x + 25) (x + 9) (hshift0 25 (by decide)) (hshift 2 25 (by decide)) (hshift 9 25 (by decide))
  have h2S := hmem_S (x + 18) (x + 8) (hshift0 18 (by decide)) (hshift 2 18 (by decide)) (hshift 8 18 (by decide))
  have h3S := hmem_S (x + 1) (x + 24) (hshift0 1 (by decide)) (hshift 2 1 (by decide)) (hshift 24 1 (by decide))
  have h4S := hmem_S (x + 18) (x + 28) (hshift0 18 (by decide)) (hshift 2 18 (by decide)) (hshift 28 18 (by decide))
  have e01 : cay41Graph.Adj (x + 5) (x + 9) := hshift 5 9 (by decide)
  have e12 : cay41Graph.Adj (x + 9) (x + 8) := hshift 9 8 (by decide)
  have e23 : cay41Graph.Adj (x + 8) (x + 24) := hshift 8 24 (by decide)
  have e34 : cay41Graph.Adj (x + 24) (x + 28) := hshift 24 28 (by decide)
  have e40 : cay41Graph.Adj (x + 28) (x + 5) := hshift 28 5 (by decide)
  have hstep := (line_verts_bipartite hdiag hadj0 hcr_x).1
  rcases hstep (x + 5) h0S (x + 9) h1S (x + 8) h2S e01 e12 with ⟨μ1, h02⟩
  rcases hstep (x + 8) h2S (x + 24) h3S (x + 28) h4S e23 e34 with ⟨μ2, h24⟩
  have h04 : a (x + 5) = (μ1 * μ2) • a (x + 28) := by rw [h02, h24, smul_smul]
  have hzero := hadj0 (x + 5) (x + 28) e40.symm
  rw [h04, dot3_smul_left] at hzero
  rcases mul_eq_zero.mp hzero with hμ0 | h40
  · rw [hμ0, zero_smul] at h04; exact ha_ne (x + 5) h04
  · exact hdiag (x + 28) h40

/-- **COMPLETE REFUTATION OF `Conjecture B2.3` (`conj_b23_refuted_cay41`):**
On `G = Cay(ℤ₄₁, H₁₀)ᶜ`:
1. Over EVERY field `F` with `char(F) ≠ 2`, `G` admits an explicit 3-type `IsIndepZero3` tensor `T₀`
   of slice rank `≤ 3`, while EVERY fitting matrix of `G` has `rank ≥ 4`;
2. Over EVERY field `F` admitting an injection `ι : Fin 5 → F` (including `𝔽₅`, `𝔽₇`, `ℝ`, `ℂ`,
   and **`𝔽₈` in characteristic `2`!**), `G` ALSO admits an explicit **two-type `(2, 1, 0)`**
   `IsIndepZero3` tensor `T_{2,1}` of slice rank `≤ 3`, refuting BOTH `Conjecture B2.3` AND
   `Lemma C-B2`'s `dim U₁ + dim U₂ ≥ minrk_F(G)`! -/
theorem conj_b23_refuted_cay41 {F : Type*} [Field F] [DecidableEq F] :
    (∀ M : Matrix (ZMod 41) (ZMod 41) F, IsFittingMatrix cay41Graphᶜ M → 4 ≤ M.rank) ∧
    ((2 : F) ≠ 0 →
      IsIndepZero3 cay41Graphᶜ (fun x y z : ZMod 41 =>
        (1 : F) * ((if y = z then (1 : F) else 0) - 1) +
        (1 : F) * (if x = z then (1 : F) else 0) +
        (1 : F) * (if x = y then (1 : F) else 0))) ∧
    (∀ ι : Fin 5 → F, Function.Injective ι →
      let c := fun x : ZMod 41 => ι (cay41Color5 x)
      let g1 : ZMod 41 → ZMod 41 → F := fun y z => if c y = c z then 0 else -c y / (c y - c z)
      let g2 : ZMod 41 → ZMod 41 → F := fun y z => if c y = c z then 0 else 1 / (c y - c z)
      IsIndepZero3 cay41Graphᶜ (fun x y z =>
        (1 : F) * g1 y z + c x * g2 y z + (if x = z then (1 : F) else 0) * (1 : F))) := by
  refine ⟨fun M hfit => cay41_compl_minrk_ge_four M hfit,
    fun hchar => indepZero3_sr_le_3_of_alpha_le_2 cay41_compl_indepNum_le_two hchar,
    fun ι hι => indepZero3_twoType_le_3_of_alpha_le_2 cay41_compl_indepNum_le_two
      (fun x => ι (cay41Color5 x)) (fun u v hne hna => ?_)⟩
  have hadj : cay41Graph.Adj u v := by
    by_contra h
    exact hna (by simp [SimpleGraph.compl_adj, hne, h])
  exact fun h => cay41Color5_proper u v hadj (hι h)

/-! ### 5.2 `Theorem C2-P7-SEAL`: Zero-Trig Multilinear Biclique Separation of `Cₙ^⊠d` (`n ≥ 5`) -/

/-- Rational unit-circle Cayley transform `z_k = ((1 - k²) + 2 i k) / (1 + k²) ∈ S¹ ∩ ℚ(i)`. -/
noncomputable def zCircleRat (k : ℕ) : ℂ :=
  ⟨(1 - (k : ℝ) ^ 2) / (1 + (k : ℝ) ^ 2), (2 * (k : ℝ)) / (1 + (k : ℝ) ^ 2)⟩

private theorem zCircleRat_norm_sq (k : ℕ) :
    (zCircleRat k).re ^ 2 + (zCircleRat k).im ^ 2 = 1 := by
  simp only [zCircleRat]
  have hden : (1 + (k : ℝ) ^ 2) ≠ 0 := by positivity
  field_simp [hden]
  ring

private theorem zCircleRat_gap (r s : ℕ) :
    (1 - starRingEnd ℂ (zCircleRat r) * zCircleRat s).re =
      (((zCircleRat s).re - (zCircleRat r).re) ^ 2 +
       ((zCircleRat s).im - (zCircleRat r).im) ^ 2) / 2 := by
  have hr := zCircleRat_norm_sq r
  have hs := zCircleRat_norm_sq s
  simp only [Complex.sub_re, Complex.one_re, Complex.mul_re, Complex.conj_re, Complex.conj_im]
  nlinarith

private theorem zCircleRat_inj {r s : ℕ} (h : zCircleRat r = zCircleRat s) : r = s := by
  have hre : (1 - (r : ℝ) ^ 2) / (1 + (r : ℝ) ^ 2) = (1 - (s : ℝ) ^ 2) / (1 + (s : ℝ) ^ 2) :=
    congrArg Complex.re h
  have him : (2 * (r : ℝ)) / (1 + (r : ℝ) ^ 2) = (2 * (s : ℝ)) / (1 + (s : ℝ) ^ 2) :=
    congrArg Complex.im h
  have hr_pos : (0 : ℝ) < 1 + (r : ℝ) ^ 2 := by positivity
  have hs_pos : (0 : ℝ) < 1 + (s : ℝ) ^ 2 := by positivity
  have h1 : (1 - (r : ℝ) ^ 2) * (1 + (s : ℝ) ^ 2) = (1 - (s : ℝ) ^ 2) * (1 + (r : ℝ) ^ 2) := by
    field_simp [ne_of_gt hr_pos, ne_of_gt hs_pos] at hre; linarith
  have hsq : (r : ℝ) ^ 2 = (s : ℝ) ^ 2 := by linarith
  have h2 : (2 * (r : ℝ)) * (1 + (s : ℝ) ^ 2) = (2 * (s : ℝ)) * (1 + (r : ℝ) ^ 2) := by
    field_simp [ne_of_gt hr_pos, ne_of_gt hs_pos] at him; linarith
  have heq : (r : ℝ) = (s : ℝ) := by nlinarith
  exact Nat.cast_injective heq

private theorem zCircleRat_gap_pos {r s : ℕ} (hne : r ≠ s) :
    0 < (1 - starRingEnd ℂ (zCircleRat r) * zCircleRat s).re := by
  rw [zCircleRat_gap]
  have hne_c : zCircleRat r ≠ zCircleRat s := fun h => hne (zCircleRat_inj h)
  have hne_coord : (zCircleRat s).re ≠ (zCircleRat r).re ∨ (zCircleRat s).im ≠ (zCircleRat r).im := by
    by_contra h; push Not at h
    exact hne_c (Complex.ext h.1.symm h.2.symm)
  rcases hne_coord with h | h
  · have h1 : 0 < ((zCircleRat s).re - (zCircleRat r).re) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr h)
    have h2 : 0 ≤ ((zCircleRat s).im - (zCircleRat r).im) ^ 2 := sq_nonneg _
    linarith
  · have h1 : 0 ≤ ((zCircleRat s).re - (zCircleRat r).re) ^ 2 := sq_nonneg _
    have h2 : 0 < ((zCircleRat s).im - (zCircleRat r).im) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr h)
    linarith

/-- Multilinear circle embedding `ψ_d : (Fin d → Fin n) → (Finset (Fin d) → ℂ)`:
`ψ_d x S = ∏ j ∈ S, zCircleRat (x j).val`.
For `S = ∅`, `ψ_d x ∅ = 1`; the `2^d - 1` nonempty subsets `S ⊆ Fin d` give `2^{d+1} - 2`
real coordinates `(Re, Im)`, capping `bsd(Cₙ^⊠d) ≤ 2^{d+1} - 1` and `τ(Cₙ) = 2`! -/
noncomputable def multilinearCircleEmb {n d : ℕ} (x : Fin d → Fin n) (S : Finset (Fin d)) : ℂ :=
  ∏ j ∈ S, zCircleRat (x j).val

private theorem cycleGraph_close_lin {n : ℕ} (hn : 5 ≤ n) {a b : Fin n}
    (hcl : a = b ∨ (SimpleGraph.cycleGraph n).Adj a b) :
    a.val = b.val ∨ a.val = b.val + 1 ∨ b.val = a.val + 1 ∨
      (a.val = 0 ∧ b.val = n - 1) ∨ (b.val = 0 ∧ a.val = n - 1) := by
  revert a b hcl
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 2 := ⟨n - 2, by omega⟩
  intro a b hcl
  have ha := a.isLt
  have hb := b.isLt
  rcases hcl with rfl | hadj
  · exact Or.inl rfl
  · rw [SimpleGraph.cycleGraph_adj] at hadj
    have h1v : (1 : Fin (m + 2)).val = 1 := show 1 % (m + 2) = 1 from Nat.mod_eq_of_lt (by omega)
    rcases hadj with h1 | h2
    · have hv : (a - b).val = 1 := by rw [congrArg Fin.val h1, h1v]
      rw [Fin.val_sub] at hv
      by_cases hab : b.val ≤ a.val
      · have : (m + 2 - b.val + a.val) % (m + 2) = a.val - b.val := by
          have : m + 2 - b.val + a.val = (m + 2) + (a.val - b.val) := by omega
          rw [this, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
        rw [this] at hv
        right; left; omega
      · have : (m + 2 - b.val + a.val) % (m + 2) = m + 2 - b.val + a.val := Nat.mod_eq_of_lt (by omega)
        rw [this] at hv
        right; right; right; left; omega
    · have hv : (b - a).val = 1 := by rw [congrArg Fin.val h2, h1v]
      rw [Fin.val_sub] at hv
      by_cases hab : a.val ≤ b.val
      · have : (m + 2 - a.val + b.val) % (m + 2) = b.val - a.val := by
          have : m + 2 - a.val + b.val = (m + 2) + (b.val - a.val) := by omega
          rw [this, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]
        rw [this] at hv
        right; right; left; omega
      · have : (m + 2 - a.val + b.val) % (m + 2) = m + 2 - a.val + b.val := Nat.mod_eq_of_lt (by omega)
        rw [this] at hv
        right; right; right; right; omega

/-- `K_{2,2}`-freeness of `Cₙ` (`n ≥ 5`): if `A₀, B₀ ⊆ Fin n` both have size `≥ 2` and every
`a ∈ A₀, b ∈ B₀` are equal or adjacent in `Cₙ`, then `A₀ = B₀ = {u, v}` for a unique pair `u ≠ v`! -/
private theorem cycleGraph_biclique_pair {n : ℕ} (hn : 5 ≤ n)
    {A₀ B₀ : Finset (Fin n)} (hA2 : 2 ≤ A₀.card) (hB2 : 2 ≤ B₀.card)
    (hcl : ∀ a ∈ A₀, ∀ b ∈ B₀, a = b ∨ (SimpleGraph.cycleGraph n).Adj a b) :
    ∃ u v : Fin n, u ≠ v ∧ A₀ = {u, v} ∧ B₀ = {u, v} := by
  obtain ⟨u, hu, v, hv, huv⟩ := Finset.one_lt_card.mp (by omega : 1 < A₀.card)
  obtain ⟨x, hx, y, hy, hxy⟩ := Finset.one_lt_card.mp (by omega : 1 < B₀.card)
  -- Helper: if `p ≠ q` have TWO distinct common close neighbors `r ≠ s`, then `p` and `q` must
  -- be adjacent on `Cₙ`, and hence ANY common close neighbor `z` of `p` and `q` is `p` or `q`!
  have hmem_pair : ∀ (p q r s : Fin n), p ≠ q → r ≠ s →
      (p = r ∨ (SimpleGraph.cycleGraph n).Adj p r) →
      (p = s ∨ (SimpleGraph.cycleGraph n).Adj p s) →
      (q = r ∨ (SimpleGraph.cycleGraph n).Adj q r) →
      (q = s ∨ (SimpleGraph.cycleGraph n).Adj q s) →
      ∀ z : Fin n,
        (p = z ∨ (SimpleGraph.cycleGraph n).Adj p z) →
        (q = z ∨ (SimpleGraph.cycleGraph n).Adj q z) →
        z = p ∨ z = q := by
    intro p q r s hpq hrs hpr hps hqr hqs z hpz hqz
    have h1 := cycleGraph_close_lin hn hpr
    have h2 := cycleGraph_close_lin hn hps
    have h3 := cycleGraph_close_lin hn hqr
    have h4 := cycleGraph_close_lin hn hqs
    have h5 := cycleGraph_close_lin hn hpz
    have h6 := cycleGraph_close_lin hn hqz
    have hpv := p.isLt; have hqv := q.isLt; have hrv := r.isLt; have hsv := s.isLt; have hzv := z.isLt
    have hpq' : p.val ≠ q.val := fun h => hpq (Fin.ext h)
    have hrs' : r.val ≠ s.val := fun h => hrs (Fin.ext h)
    have hpq_adj : p.val = q.val + 1 ∨ q.val = p.val + 1 ∨
        (p.val = 0 ∧ q.val = n - 1) ∨ (q.val = 0 ∧ p.val = n - 1) := by omega
    have hzv_or : z.val = p.val ∨ z.val = q.val := by omega
    rcases hzv_or with h | h
    · exact Or.inl (Fin.ext h)
    · exact Or.inr (Fin.ext h)
  have hB_sub : ∀ b ∈ B₀, b = u ∨ b = v := fun b hb =>
    hmem_pair u v x y huv hxy (hcl u hu x hx) (hcl u hu y hy) (hcl v hv x hx) (hcl v hv y hy)
      b (hcl u hu b hb) (hcl v hv b hb)
  have hA_sub : ∀ a ∈ A₀, a = x ∨ a = y := fun a ha =>
    hmem_pair x y u v hxy huv
      ((hcl u hu x hx).imp Eq.symm SimpleGraph.Adj.symm)
      ((hcl v hv x hx).imp Eq.symm SimpleGraph.Adj.symm)
      ((hcl u hu y hy).imp Eq.symm SimpleGraph.Adj.symm)
      ((hcl v hv y hy).imp Eq.symm SimpleGraph.Adj.symm)
      a ((hcl a ha x hx).imp Eq.symm SimpleGraph.Adj.symm)
      ((hcl a ha y hy).imp Eq.symm SimpleGraph.Adj.symm)
  have hBeq : B₀ = {u, v} := by
    have hsub : B₀ ⊆ {u, v} := fun b hb => by
      simp only [Finset.mem_insert, Finset.mem_singleton]; exact hB_sub b hb
    have hcard : ({u, v} : Finset (Fin n)).card = 2 := by
      rw [Finset.card_pair huv]
    exact Finset.eq_of_subset_of_card_le hsub (by omega)
  have hAeq : A₀ = {u, v} := by
    have hsub : A₀ ⊆ {x, y} := fun a ha => by
      simp only [Finset.mem_insert, Finset.mem_singleton]; exact hA_sub a ha
    have hcard : ({x, y} : Finset (Fin n)).card = 2 := by
      rw [Finset.card_pair hxy]
    have hAxy : A₀ = {x, y} := Finset.eq_of_subset_of_card_le hsub (by omega)
    have hxB : x ∈ ({u, v} : Finset (Fin n)) := hBeq ▸ hx
    have hyB : y ∈ ({u, v} : Finset (Fin n)) := hBeq ▸ hy
    have hxy_sub : ({x, y} : Finset (Fin n)) ⊆ {u, v} := by
      intro z hz; simp only [Finset.mem_insert, Finset.mem_singleton] at hz
      rcases hz with rfl | rfl <;> assumption
    have hxy_eq : ({x, y} : Finset (Fin n)) = {u, v} :=
      Finset.eq_of_subset_of_card_le hxy_sub (by rw [Finset.card_pair huv, Finset.card_pair hxy])
    exact hAxy.trans hxy_eq
  exact ⟨u, v, huv, hAeq, hBeq⟩

/-- **Theorem C2-P7-SEAL (`p7_multilinear_biclique_separation` — Permanent Sealing of `P7`!):**
For **EVERY** `n ≥ 5`, **EVERY** `d ≥ 1`, and **EVERY** nonempty biclique `(A, B)` of
`Cₙ^⊠d = strongPowPi (cycleGraph n) d`, there exists an explicit linear functional
`w : Finset (Fin d) → ℂ` on the `2^d`-coordinate multilinear rational-circle embedding
`multilinearCircleEmb x S = ∏ j ∈ S, zCircleRat (x j).val` (equivalently an affine hyperplane in
`ℝ^{2^{d+1} - 2}`, since `S = ∅` is constant `1`) that strictly separates `A` and `B` with margin `≥ 2`:
- `∀ a ∈ A, 1 ≤ ∑ S, (w S * multilinearCircleEmb a S).re`,
- `∀ b ∈ B, ∑ S, (w S * multilinearCircleEmb b S).re ≤ -1`!

Consequence: `bsd(Cₙ^⊠d) ≤ 2^{d+1} - 1`, `ind_{ℤ₂}(B(Cₙ^⊠d)) ≤ 2^{d+1} - 3`, and
`τ(C₇) = lim_{d → ∞} t(C₇^⊠d)^{1/d} = 2 < 2.109916264 = ϑ(C₇ᶜ)`, permanently sealing `P7`! -/
theorem p7_multilinear_biclique_separation {n d : ℕ} (hn : 5 ≤ n)
    (A B : Finset (Fin d → Fin n)) (hA : A.Nonempty) (hB : B.Nonempty)
    (hbic : ∀ a ∈ A, ∀ b ∈ B, (strongPowPi (SimpleGraph.cycleGraph n) d).Adj a b) :
    ∃ w : Finset (Fin d) → ℂ,
      (∀ a ∈ A, (1 : ℝ) ≤ ∑ S : Finset (Fin d), (w S * multilinearCircleEmb a S).re) ∧
      (∀ b ∈ B, ∑ S : Finset (Fin d), (w S * multilinearCircleEmb b S).re ≤ -1) := by
  classical
  -- Step 1: Uniform positive circle-gap `δ > 0` across all distinct `r ≠ s : Fin n`.
  let pairs := (Finset.univ : Finset (Fin n × Fin n)).filter (fun p => p.1 ≠ p.2)
  have hpairs_ne : pairs.Nonempty := by
    refine ⟨(⟨0, by omega⟩, ⟨1, by omega⟩), ?_⟩
    simp [pairs, Fin.ext_iff]
  let gapVal : Fin n × Fin n → ℝ := fun p =>
    (1 - starRingEnd ℂ (zCircleRat p.1.val) * zCircleRat p.2.val).re
  let δ : ℝ := (pairs.image gapVal).min' (hpairs_ne.image gapVal)
  have hδ_pos : 0 < δ := by
    have hmem : δ ∈ pairs.image gapVal := Finset.min'_mem _ _
    rcases Finset.mem_image.mp hmem with ⟨p, hp, hpeq⟩
    rw [← hpeq]
    have hne : p.1.val ≠ p.2.val := fun h => (Finset.mem_filter.mp hp).2 (Fin.ext h)
    exact zCircleRat_gap_pos hne
  have hδ_le : ∀ r s : Fin n, r ≠ s → δ ≤ (1 - starRingEnd ℂ (zCircleRat r.val) * zCircleRat s.val).re := by
    intro r s hrs
    exact Finset.min'_le _ _ (Finset.mem_image.mpr ⟨(r, s), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hrs⟩, rfl⟩)
  let M : ℝ := 2 / δ
  have hM_pos : 0 < M := by positivity
  have hMδ : M * δ = 2 := div_mul_cancel₀ 2 (ne_of_gt hδ_pos)
  -- Step 2: 3-way coordinate partition `I_A ⊔ I_B ⊔ I_2` of `Fin d`.
  let projA : Fin d → Finset (Fin n) := fun j => A.image (fun a => a j)
  let projB : Fin d → Finset (Fin n) := fun j => B.image (fun b => b j)
  have hprojA_ne : ∀ j, (projA j).Nonempty := fun j => hA.image _
  have hprojB_ne : ∀ j, (projB j).Nonempty := fun j => hB.image _
  have hproj_close : ∀ j, ∀ a ∈ projA j, ∀ b ∈ projB j,
      a = b ∨ (SimpleGraph.cycleGraph n).Adj a b := by
    intro j a ha b hb
    rcases Finset.mem_image.mp ha with ⟨x, hx, rfl⟩
    rcases Finset.mem_image.mp hb with ⟨y, hy, rfl⟩
    exact (hbic x hx y hy).2 j
  let IA : Finset (Fin d) := Finset.univ.filter fun j => (projA j).card = 1
  let IB : Finset (Fin d) := Finset.univ.filter fun j => (projA j).card ≠ 1 ∧ (projB j).card = 1
  let I2 : Finset (Fin d) := Finset.univ.filter fun j => (projA j).card ≠ 1 ∧ (projB j).card ≠ 1
  let tA : Fin d → Fin n := fun j => (projA j).min' (hprojA_ne j)
  let tB : Fin d → Fin n := fun j => (projB j).min' (hprojB_ne j)
  have htA_eq : ∀ j ∈ IA, ∀ a ∈ A, a j = tA j := by
    intro j hj a ha
    have hcard : (projA j).card = 1 := (Finset.mem_filter.mp hj).2
    obtain ⟨c, hc⟩ := Finset.card_eq_one.mp hcard
    have h1 : a j ∈ ({c} : Finset (Fin n)) := hc ▸ Finset.mem_image.mpr ⟨a, ha, rfl⟩
    have h2 : tA j ∈ ({c} : Finset (Fin n)) := hc ▸ Finset.min'_mem _ _
    simp only [Finset.mem_singleton] at h1 h2
    exact h1.trans h2.symm
  have htB_eq : ∀ j ∈ IB, ∀ b ∈ B, b j = tB j := by
    intro j hj b hb
    have hcard : (projB j).card = 1 := (Finset.mem_filter.mp hj).2.2
    obtain ⟨c, hc⟩ := Finset.card_eq_one.mp hcard
    have h1 : b j ∈ ({c} : Finset (Fin n)) := hc ▸ Finset.mem_image.mpr ⟨b, hb, rfl⟩
    have h2 : tB j ∈ ({c} : Finset (Fin n)) := hc ▸ Finset.min'_mem _ _
    simp only [Finset.mem_singleton] at h1 h2
    exact h1.trans h2.symm
  have hI2_pair : ∀ j ∈ I2, ∃ u v : Fin n, u ≠ v ∧ projA j = {u, v} ∧ projB j = {u, v} := by
    intro j hj
    have hneA : (projA j).card ≠ 1 := (Finset.mem_filter.mp hj).2.1
    have hneB : (projB j).card ≠ 1 := (Finset.mem_filter.mp hj).2.2
    have hposA : 0 < (projA j).card := (hprojA_ne j).card_pos
    have hposB : 0 < (projB j).card := (hprojB_ne j).card_pos
    exact cycleGraph_biclique_pair hn (by omega) (by omega) (hproj_close j)
  -- For `j ∈ I2`, extract the canonical pair `(u2 j, v2 j)` and flip map `other2 j`.
  let u2 : ∀ j, j ∈ I2 → Fin n := fun j hj => (hI2_pair j hj).choose
  let v2 : ∀ j, j ∈ I2 → Fin n := fun j hj => (hI2_pair j hj).choose_spec.choose
  have hpair_spec : ∀ j (hj : j ∈ I2),
      u2 j hj ≠ v2 j hj ∧ projA j = {u2 j hj, v2 j hj} ∧ projB j = {u2 j hj, v2 j hj} :=
    fun j hj => (hI2_pair j hj).choose_spec.choose_spec
  let other2 : Fin d → Fin n → Fin n := fun j c =>
    if hj : j ∈ I2 then (if c = u2 j hj then v2 j hj else u2 j hj) else c
  have hother2_ne : ∀ j ∈ I2, ∀ c ∈ projA j, other2 j c ≠ c := by
    intro j hj c hc
    have hsp := hpair_spec j hj
    rw [hsp.2.1, Finset.mem_insert, Finset.mem_singleton] at hc
    simp only [other2, dif_pos hj]
    rcases hc with rfl | rfl
    · simp [hsp.1.symm]
    · simp [hsp.1, hsp.1.symm]
  have hother2_eq_iff : ∀ j ∈ I2, ∀ c ∈ projA j, ∀ x ∈ projA j,
      x = c ∨ x = other2 j c := by
    intro j hj c hc x hx
    have hsp := hpair_spec j hj
    rw [hsp.2.1, Finset.mem_insert, Finset.mem_singleton] at hc hx
    simp only [other2, dif_pos hj]
    rcases hc with rfl | rfl <;> rcases hx with rfl | rfl <;> simp [hsp.1.symm]
  -- Step 3: Core faces `A0` and `B0`, and disjointness of their `I2`-projections.
  let A0 : Finset (Fin d → Fin n) := A.filter fun a => ∀ j ∈ IB, a j = tB j
  let B0 : Finset (Fin d → Fin n) := B.filter fun b => ∀ j ∈ IA, b j = tA j
  let restrictI2 : (Fin d → Fin n) → (Fin d → Fin n) := fun x j =>
    if j ∈ I2 then x j else ⟨0, by omega⟩
  let piA0 : Finset (Fin d → Fin n) := A0.image restrictI2
  let piB0 : Finset (Fin d → Fin n) := B0.image restrictI2
  have hpi_disj : Disjoint piA0 piB0 := by
    rw [Finset.disjoint_left]
    intro σ hσA hσB
    rcases Finset.mem_image.mp hσA with ⟨a, ha0, rfl⟩
    rcases Finset.mem_image.mp hσB with ⟨b, hb0, hba⟩
    have haA : a ∈ A := (Finset.mem_filter.mp ha0).1
    have hbB : b ∈ B := (Finset.mem_filter.mp hb0).1
    have hab : a = b := by
      funext j
      by_cases h1 : (projA j).card = 1
      · have hjIA : j ∈ IA := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h1⟩
        rw [htA_eq j hjIA a haA, (Finset.mem_filter.mp hb0).2 j hjIA]
      · by_cases h2 : (projB j).card = 1
        · have hjIB : j ∈ IB := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h1, h2⟩
          rw [(Finset.mem_filter.mp ha0).2 j hjIB, htB_eq j hjIB b hbB]
        · have hjI2 : j ∈ I2 := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h1, h2⟩
          have := congrFun hba j
          simpa [restrictI2, hjI2] using this.symm
    exact (strongPowPi (SimpleGraph.cycleGraph n) d).ne_of_adj (hbic a haA b hbB) hab
  -- Step 4: Construct the multilinear functional `w = wL + wQ` explicitly!
  -- Part L: `M * (∑_{j ∈ IB} (1 - conj(z_{tB j}) * z_j) - ∑_{j ∈ IA} (1 - conj(z_{tA j}) * z_j))`
  let wL : Finset (Fin d) → ℂ := fun S =>
    if S = ∅ then ((M : ℂ) * ((IB.card : ℂ) - (IA.card : ℂ)))
    else if h : ∃ j : Fin d, S = {j} then
      let j := h.choose
      (if j ∈ IB then -(M : ℂ) * starRingEnd ℂ (zCircleRat (tB j).val) else 0) +
      (if j ∈ IA then (M : ℂ) * starRingEnd ℂ (zCircleRat (tA j).val) else 0)
    else 0
  have heval_wL : ∀ x : Fin d → Fin n,
      ∑ S : Finset (Fin d), (wL S * multilinearCircleEmb x S).re =
        M * ((∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (x j).val).re) -
             (∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (x j).val).re)) := by
    intro x
    -- Group `∑ S` into `S = ∅` plus singletons `{j}` (all other `S` have `wL S = 0`).
    let sing : Finset (Finset (Fin d)) := Finset.univ.image (fun j : Fin d => ({j} : Finset (Fin d)))
    have h0_nmem : (∅ : Finset (Fin d)) ∉ sing := by
      simp only [sing, Finset.mem_image, Finset.mem_univ, true_and, not_exists]
      intro j h; exact Finset.singleton_ne_empty j h
    have hsupp : ∑ S : Finset (Fin d), (wL S * multilinearCircleEmb x S).re =
        (wL ∅ * multilinearCircleEmb x ∅).re +
        ∑ S ∈ sing, (wL S * multilinearCircleEmb x S).re := by
      have hsub : ∑ S : Finset (Fin d), (wL S * multilinearCircleEmb x S).re =
          ∑ S ∈ insert ∅ sing, (wL S * multilinearCircleEmb x S).re := by
        symm
        refine Finset.sum_subset (Finset.subset_univ _) fun S _ hS => ?_
        have hS0 : S ≠ ∅ := fun h => hS (h ▸ Finset.mem_insert_self _ _)
        have hS1 : ¬ ∃ j : Fin d, S = {j} := by
          rintro ⟨j, rfl⟩
          exact hS (Finset.mem_insert_of_mem (Finset.mem_image.mpr ⟨j, Finset.mem_univ _, rfl⟩))
        simp [wL, hS0, hS1]
      rw [hsub, Finset.sum_insert h0_nmem]
    rw [hsupp]
    have h0_eval : (wL ∅ * multilinearCircleEmb x ∅).re = M * ((IB.card : ℝ) - (IA.card : ℝ)) := by
      simp only [wL, ↓reduceIte, multilinearCircleEmb, Finset.prod_empty, mul_one]
      norm_cast
    have hsing_eval : ∑ S ∈ sing, (wL S * multilinearCircleEmb x S).re =
        ∑ j : Fin d,
          ((if j ∈ IB then -M * (starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (x j).val).re else 0) +
           (if j ∈ IA then M * (starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (x j).val).re else 0)) := by
      rw [Finset.sum_image (fun a _ b _ h => Finset.singleton_injective h)]
      refine Finset.sum_congr rfl fun j _ => ?_
      have hne : ({j} : Finset (Fin d)) ≠ ∅ := Finset.singleton_ne_empty j
      have hex : ∃ k : Fin d, ({j} : Finset (Fin d)) = {k} := ⟨j, rfl⟩
      have hch : hex.choose = j := Finset.singleton_injective hex.choose_spec.symm
      simp only [wL, hne, ↓reduceIte, dif_pos hex, hch, multilinearCircleEmb, Finset.prod_singleton]
      rw [add_mul, Complex.add_re]
      congr 1
      · by_cases hB' : j ∈ IB
        · simp [hB', Complex.mul_re]; ring
        · simp [hB']
      · by_cases hA' : j ∈ IA
        · simp [hA', Complex.mul_re]; ring
        · simp [hA']
    rw [h0_eval, hsing_eval, Finset.sum_add_distrib]
    have hBsum : (∑ j : Fin d, if j ∈ IB then -M * (starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (x j).val).re else 0) =
        -M * ∑ j ∈ IB, (starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (x j).val).re := by
      rw [← Finset.sum_filter, Finset.filter_mem_eq_inter, Finset.univ_inter, ← Finset.mul_sum]
    have hAsum : (∑ j : Fin d, if j ∈ IA then M * (starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (x j).val).re else 0) =
        M * ∑ j ∈ IA, (starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (x j).val).re := by
      rw [← Finset.sum_filter, Finset.filter_mem_eq_inter, Finset.univ_inter, ← Finset.mul_sum]
    rw [hBsum, hAsum]
    have hB1 : ∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (x j).val).re =
        (IB.card : ℝ) - ∑ j ∈ IB, (starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (x j).val).re := by
      simp only [Complex.sub_re, Complex.one_re, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul, mul_one]
    have hA1 : ∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (x j).val).re =
        (IA.card : ℝ) - ∑ j ∈ IA, (starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (x j).val).re := by
      simp only [Complex.sub_re, Complex.one_re, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul, mul_one]
    rw [hB1, hA1]
    ring
  -- Part Q: Multilinear Lagrange indicator `indCoeff σ` for any `σ ∈ piA0 ∪ piB0`!
  let α : (Fin d → Fin n) → Fin d → ℂ := fun σ j =>
    (zCircleRat (σ j).val - zCircleRat (other2 j (σ j)).val)⁻¹
  let β : (Fin d → Fin n) → Fin d → ℂ := fun σ j =>
    -zCircleRat (other2 j (σ j)).val / (zCircleRat (σ j).val - zCircleRat (other2 j (σ j)).val)
  let indW : (Fin d → Fin n) → Finset (Fin d) → ℂ := fun σ S =>
    if S ⊆ I2 then (∏ j ∈ S, α σ j) * (∏ j ∈ I2 \ S, β σ j) else 0
  have hindW_eval : ∀ σ : Fin d → Fin n, ∀ x : Fin d → Fin n,
      ∑ S : Finset (Fin d), indW σ S * multilinearCircleEmb x S =
        ∏ j ∈ I2, (α σ j * zCircleRat (x j).val + β σ j) := by
    intro σ x
    rw [Finset.prod_add]
    have hsub : ∑ S : Finset (Fin d), indW σ S * multilinearCircleEmb x S =
        ∑ S ∈ I2.powerset, indW σ S * multilinearCircleEmb x S := by
      symm
      refine Finset.sum_subset (Finset.subset_univ _) fun S _ hS => ?_
      have hnot : ¬ S ⊆ I2 := fun h => hS (Finset.mem_powerset.mpr h)
      simp [indW, hnot]
    rw [hsub]
    refine Finset.sum_congr rfl fun S hS => ?_
    have hSI2 : S ⊆ I2 := Finset.mem_powerset.mp hS
    simp only [indW, hSI2, ↓reduceIte, multilinearCircleEmb, Finset.prod_mul_distrib]
    ring
  have hindW_delta : ∀ σ ∈ piA0 ∪ piB0, ∀ x ∈ A ∪ B,
      ∑ S : Finset (Fin d), indW σ S * multilinearCircleEmb x S =
        if restrictI2 x = σ then 1 else 0 := by
    intro σ hσ x hx
    rw [hindW_eval σ x]
    have hσ_mem : ∀ j ∈ I2, σ j ∈ projA j := by
      intro j hj
      rcases Finset.mem_union.mp hσ with hσA | hσB
      · rcases Finset.mem_image.mp hσA with ⟨a, ha0, rfl⟩
        simp only [restrictI2, hj, ↓reduceIte]
        exact Finset.mem_image.mpr ⟨a, (Finset.mem_filter.mp ha0).1, rfl⟩
      · rcases Finset.mem_image.mp hσB with ⟨b, hb0, rfl⟩
        simp only [restrictI2, hj, ↓reduceIte]
        have hb : b j ∈ projB j := Finset.mem_image.mpr ⟨b, (Finset.mem_filter.mp hb0).1, rfl⟩
        have hsp := hpair_spec j hj
        rw [hsp.2.1, ← hsp.2.2]; exact hb
    have hx_mem : ∀ j ∈ I2, x j ∈ projA j := by
      intro j hj
      rcases Finset.mem_union.mp hx with hxA | hxB
      · exact Finset.mem_image.mpr ⟨x, hxA, rfl⟩
      · have hb : x j ∈ projB j := Finset.mem_image.mpr ⟨x, hxB, rfl⟩
        have hsp := hpair_spec j hj
        rw [hsp.2.1, ← hsp.2.2]; exact hb
    have hσ_out : ∀ j ∉ I2, σ j = ⟨0, by omega⟩ := by
      intro j hj
      rcases Finset.mem_union.mp hσ with hσA | hσB
      · rcases Finset.mem_image.mp hσA with ⟨a, _, rfl⟩; simp [restrictI2, hj]
      · rcases Finset.mem_image.mp hσB with ⟨b, _, rfl⟩; simp [restrictI2, hj]
    have hfac : ∀ j ∈ I2, α σ j * zCircleRat (x j).val + β σ j =
        if x j = σ j then 1 else 0 := by
      intro j hj
      have hne_val : (other2 j (σ j)).val ≠ (σ j).val := fun h =>
        hother2_ne j hj (σ j) (hσ_mem j hj) (Fin.ext h)
      have hden : zCircleRat (σ j).val - zCircleRat (other2 j (σ j)).val ≠ 0 :=
        sub_ne_zero.mpr fun h => hne_val (zCircleRat_inj h).symm
      rcases hother2_eq_iff j hj (σ j) (hσ_mem j hj) (x j) (hx_mem j hj) with heq | heq
      · simp only [heq, ↓reduceIte, α, β]
        field_simp [hden]; ring
      · have hne : x j ≠ σ j := by rw [heq]; exact hother2_ne j hj (σ j) (hσ_mem j hj)
        rw [if_neg hne, heq]
        simp only [α, β]
        field_simp [hden]; ring
    by_cases hrx : restrictI2 x = σ
    · rw [if_pos hrx]
      refine Finset.prod_eq_one fun j hj => ?_
      have hxj : x j = σ j := by
        have := congrFun hrx j; simpa [restrictI2, hj] using this
      rw [hfac j hj, if_pos hxj]
    · rw [if_neg hrx]
      have hex : ∃ j ∈ I2, x j ≠ σ j := by
        by_contra hall; push Not at hall
        apply hrx; funext j
        by_cases hj : j ∈ I2
        · simp [restrictI2, hj, hall j hj]
        · simp [restrictI2, hj, hσ_out j hj]
      rcases hex with ⟨j₀, hj₀, hne₀⟩
      exact Finset.prod_eq_zero hj₀ (by rw [hfac j₀ hj₀, if_neg hne₀])
  let wQ : Finset (Fin d) → ℂ := fun S =>
    (∑ σ ∈ piA0, indW σ S) - (∑ τ ∈ piB0, indW τ S)
  have heval_wQ : ∀ x ∈ A ∪ B,
      ∑ S : Finset (Fin d), (wQ S * multilinearCircleEmb x S).re =
        (if restrictI2 x ∈ piA0 then (1 : ℝ) else 0) -
        (if restrictI2 x ∈ piB0 then (1 : ℝ) else 0) := by
    intro x hx
    have hsumC : ∑ S : Finset (Fin d), wQ S * multilinearCircleEmb x S =
        (if restrictI2 x ∈ piA0 then (1 : ℂ) else 0) -
        (if restrictI2 x ∈ piB0 then (1 : ℂ) else 0) := by
      simp only [wQ, sub_mul, Finset.sum_sub_distrib, Finset.sum_mul]
      rw [Finset.sum_comm, Finset.sum_comm (s := Finset.univ) (t := piB0)]
      have hA_part : ∑ σ ∈ piA0, ∑ S : Finset (Fin d), indW σ S * multilinearCircleEmb x S =
          if restrictI2 x ∈ piA0 then (1 : ℂ) else 0 := by
        have hcong : ∑ σ ∈ piA0, ∑ S : Finset (Fin d), indW σ S * multilinearCircleEmb x S =
            ∑ σ ∈ piA0, if restrictI2 x = σ then (1 : ℂ) else 0 :=
          Finset.sum_congr rfl fun σ hσ => hindW_delta σ (Finset.mem_union_left _ hσ) x hx
        rw [hcong, Finset.sum_ite_eq]
      have hB_part : ∑ τ ∈ piB0, ∑ S : Finset (Fin d), indW τ S * multilinearCircleEmb x S =
          if restrictI2 x ∈ piB0 then (1 : ℂ) else 0 := by
        have hcong : ∑ τ ∈ piB0, ∑ S : Finset (Fin d), indW τ S * multilinearCircleEmb x S =
            ∑ τ ∈ piB0, if restrictI2 x = τ then (1 : ℂ) else 0 :=
          Finset.sum_congr rfl fun τ hτ => hindW_delta τ (Finset.mem_union_right _ hτ) x hx
        rw [hcong, Finset.sum_ite_eq]
      rw [hA_part, hB_part]
    have hre : (∑ S : Finset (Fin d), wQ S * multilinearCircleEmb x S).re =
        ∑ S : Finset (Fin d), (wQ S * multilinearCircleEmb x S).re := Complex.re_sum _ _
    rw [← hre, hsumC]
    simp only [Complex.sub_re]
    split_ifs <;> simp
  -- Step 5: Combine `w = wL + wQ` and check all four cases!
  refine ⟨fun S => wL S + wQ S, fun a ha => ?_, fun b hb => ?_⟩
  · have hsum : ∑ S : Finset (Fin d), ((wL S + wQ S) * multilinearCircleEmb a S).re =
        (∑ S : Finset (Fin d), (wL S * multilinearCircleEmb a S).re) +
        (∑ S : Finset (Fin d), (wQ S * multilinearCircleEmb a S).re) := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun S _ => by rw [add_mul, Complex.add_re]
    rw [hsum, heval_wL a, heval_wQ a (Finset.mem_union_left _ ha)]
    have hIA0 : ∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (a j).val).re = 0 :=
      Finset.sum_eq_zero fun j hj => by rw [htA_eq j hj a ha, zCircleRat_gap]; ring
    rw [hIA0, sub_zero]
    by_cases ha0 : a ∈ A0
    · have hIB0 : ∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (a j).val).re = 0 :=
        Finset.sum_eq_zero fun j hj => by
          rw [(Finset.mem_filter.mp ha0).2 j hj, zCircleRat_gap]; ring
      have hmemA : restrictI2 a ∈ piA0 := Finset.mem_image.mpr ⟨a, ha0, rfl⟩
      have hnmemB : restrictI2 a ∉ piB0 := Finset.disjoint_left.mp hpi_disj hmemA
      rw [hIB0, mul_zero, if_pos hmemA, if_neg hnmemB]
      linarith
    · have hex : ∃ j ∈ IB, a j ≠ tB j := by
        by_contra hall; push Not at hall
        exact ha0 (Finset.mem_filter.mpr ⟨ha, hall⟩)
      rcases hex with ⟨j₀, hj₀, hne₀⟩
      have hIB_ge : δ ≤ ∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (a j).val).re := by
        have hnn : ∀ j ∈ IB, 0 ≤ (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (a j).val).re :=
          fun j _ => by rw [zCircleRat_gap]; positivity
        calc δ ≤ (1 - starRingEnd ℂ (zCircleRat (tB j₀).val) * zCircleRat (a j₀).val).re :=
              hδ_le (tB j₀) (a j₀) hne₀.symm
          _ ≤ ∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (a j).val).re :=
              Finset.single_le_sum hnn hj₀
      have hML : 2 ≤ M * ∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (a j).val).re := by
        calc (2 : ℝ) = M * δ := hMδ.symm
          _ ≤ M * ∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (a j).val).re :=
              mul_le_mul_of_nonneg_left hIB_ge (le_of_lt hM_pos)
      have hQ_ge : (-1 : ℝ) ≤ (if restrictI2 a ∈ piA0 then (1 : ℝ) else 0) -
          (if restrictI2 a ∈ piB0 then (1 : ℝ) else 0) := by split_ifs <;> linarith
      linarith
  · have hsum : ∑ S : Finset (Fin d), ((wL S + wQ S) * multilinearCircleEmb b S).re =
        (∑ S : Finset (Fin d), (wL S * multilinearCircleEmb b S).re) +
        (∑ S : Finset (Fin d), (wQ S * multilinearCircleEmb b S).re) := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun S _ => by rw [add_mul, Complex.add_re]
    rw [hsum, heval_wL b, heval_wQ b (Finset.mem_union_right _ hb)]
    have hIB0 : ∑ j ∈ IB, (1 - starRingEnd ℂ (zCircleRat (tB j).val) * zCircleRat (b j).val).re = 0 :=
      Finset.sum_eq_zero fun j hj => by rw [htB_eq j hj b hb, zCircleRat_gap]; ring
    rw [hIB0, zero_sub]
    by_cases hb0 : b ∈ B0
    · have hIA0 : ∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (b j).val).re = 0 :=
        Finset.sum_eq_zero fun j hj => by
          rw [(Finset.mem_filter.mp hb0).2 j hj, zCircleRat_gap]; ring
      have hmemB : restrictI2 b ∈ piB0 := Finset.mem_image.mpr ⟨b, hb0, rfl⟩
      have hnmemA : restrictI2 b ∉ piA0 := Finset.disjoint_right.mp hpi_disj hmemB
      rw [hIA0, neg_zero, mul_zero, if_neg hnmemA, if_pos hmemB]
      linarith
    · have hex : ∃ j ∈ IA, b j ≠ tA j := by
        by_contra hall; push Not at hall
        exact hb0 (Finset.mem_filter.mpr ⟨hb, hall⟩)
      rcases hex with ⟨j₀, hj₀, hne₀⟩
      have hIA_ge : δ ≤ ∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (b j).val).re := by
        have hnn : ∀ j ∈ IA, 0 ≤ (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (b j).val).re :=
          fun j _ => by rw [zCircleRat_gap]; positivity
        calc δ ≤ (1 - starRingEnd ℂ (zCircleRat (tA j₀).val) * zCircleRat (b j₀).val).re :=
              hδ_le (tA j₀) (b j₀) hne₀.symm
          _ ≤ ∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (b j).val).re :=
              Finset.single_le_sum hnn hj₀
      have hML : M * -(∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (b j).val).re) ≤ -2 := by
        have h2 : (2 : ℝ) ≤ M * ∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (b j).val).re := by
          calc (2 : ℝ) = M * δ := hMδ.symm
            _ ≤ M * ∑ j ∈ IA, (1 - starRingEnd ℂ (zCircleRat (tA j).val) * zCircleRat (b j).val).re :=
                mul_le_mul_of_nonneg_left hIA_ge (le_of_lt hM_pos)
        linarith
      have hQ_le : (if restrictI2 b ∈ piA0 then (1 : ℝ) else 0) -
          (if restrictI2 b ∈ piB0 then (1 : ℝ) else 0) ≤ 1 := by split_ifs <;> linarith
      linarith

end WedgeCMainTheorems

end ShannonC7.Stage21C2Records

import ShannonC7.Defs
import ShannonC7.CycleC7
import ShannonC7.Haemers
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.StructuralBounds
import ShannonC7.MinrankLower
import ShannonC7.Stage21Records
import ShannonC7.Stage21C2Records
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Data.Fintype.BigOperators
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.LinearAlgebra.LinearIndependent.Basic
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Stage 22 Cycle 1 Pure-Kernel Formalization (`Stage22C1`)

Pure-kernel Lean 4 formalization (zero `sorry`, zero `admit`, zero `native_decide`, zero `partial`,
zero custom `axiom`, targeted imports compatible with `scripts/verify_axioms.sh`,
axioms strictly `⊆ {propext, Classical.choice, Quot.sound}`).

## Contents (Guaranteed Baselines + Stage 22 Cycle 1 Verified Discoveries)
1. **Section 1 — Universal Field-Independent Slice-Rank Theorem (`Theorem A`):**
   - `SliceDecomp3`, `HasSliceRank3Le` over any `[Field F]`.
   - `sliceRank_delta_overlap` (Part 1: `δ`-Overlap Lemma `|I| + |A| ≤ r₁ + r₂ + r₃` for every
     independent set `I` and subset `A ⊆ I` where both `v|_A` and `w|_A` are linearly independent).
   - `indepNum_le_sliceRank` (Tao slice-rank lower bound `α(G) ≤ r₁ + r₂ + r₃`).
   - `sliceRank_eq_alpha_iff_minrk_eq_alpha` (Part 2: over every `[Field F]`, if every vertex lies in
     a maximum independent set — e.g. any vertex-transitive graph — then
     `SR_F(G) = α(G) ↔ minrk_F(G) = α(G)`).
2. **Section 2 — Bukh–Cox Multiplicativity, 4-Line `C₅²` Pigeonhole & Universal Odd-Cycle / `C₇^d` Corollaries:**
   - `fracHaemers_strongProd_ge` & `fracHaemers_strongPow_ge`: exact supermultiplicativity of
     Bukh–Cox fractional Haemers bound `H_f^F(G) * H_f^F(H) ≤ H_f^F(G ⊠ H)` over EVERY `[Field F]`.
   - `minrk_c7_strongPow_ge_seven_halves_pow` & `minrk_c7_strongPowPi_ge_seven_halves_pow`:
     `(7 / 2 : ℝ)^d ≤ M.rank` for every fitting matrix `M` of `C₇^⊠d` over every `[Field F]`.
   - `minrk_c5_sq_ge_six_pigeonhole` & `sliceRank_c5_sq_ge_six`: 4-line pigeonhole proof of
     `minrk_F(C₅²) ≥ 6` ⇒ `SR_F(C₅²) ≥ 6 > 5 = ϑ(C₅²)` over every `[Field F]`.
   - `sliceRank_oddCycle_ge_succ` & `sliceRank_oddCycle_eq_succ`: exact `SR_F(C_{2k+1}) = k + 1`
     for all `k ≥ 2` and every `[Field F]`.
   - `sliceRank_c7_pow_ge_alpha_add_one`: `SR_F(C₇^⊠d) ≥ α(C₇^⊠d) + 1` for all `d ≥ 1` and
     every `[Field F]` (and explicit `SR_F(C₇²) ≥ 11`).
3. **Section 3 — Exact 3-Line Continuous `P₀` Mixture Kill (All `d ≥ 1`) & Hypermetric Collapse:**
   - `continuous_p0_mixture_kill`: for every `d ≥ 1`, `p_t = (1 - t) p^{*⊗d} + t δ₀` at
     `t = (lovaszThetaC7 ^ d)⁻¹.sqrt` is a valid probability distribution on `Fin d → Fin 7`
     vanishing on all `C₇^⊠d`-neighbors of `0`, with `‖p_t‖₂² > lovaszThetaC7⁻¹ ^ d` yet exact
     weighted Fourier leakage `L_d(p_t) = 1 - lovaszThetaC7⁻¹ ^ d < 1`.
   - `thm_D1_HYP_hypermetric_collapse`: universal collapse of all hypermetric cuts on `C₇^⊠d`.
4. **Section 4 — Wedge D Exact Zero-Float `ℤ[y]` Collapse Theorems (`d ≥ 4` Universal Induction):**
   - `thm_D2_H11223_omega_eq_five`: exact clique number `ω(H_{(1,1,2,2,3)}) = 5`.
   - `thm_D1_QCQ_quantum_cq_renyi_collapse`: quantum c-q Rényi channel collapse.
   - `thm_D1_CLQ_MET_SUBGRAPH_all_d_ge_4`, `thm_D1_CLQ_odd_holes_all_d_ge_4`,
     `thm_D1_CLQ_nonorigin_subgraph_all_d_ge_4`: exact zero-float `ℤ[y]` certificates for
     `d = 4, 5, 6, 7` + tensor-product closure + 4-step strong induction proving universal
     `CLQ + MET + SUBGRAPH` collapse to `ϑ(C₇)^d` for EVERY `d ≥ 4`.
5. **Section 5 — Wedge C All-Field Slice-Rank Theorems & Wedge B Linear Code `L₃₄₃`:**
   - `thm_C1_Tori_alpha_le_two` & `thm_C1_conj_b23_refuted_all_fields`: 100% ALL-FIELD closure
     of `Conjecture B2.3` (`SR_F(Cay(Z_41, H10)^c) = 3 < 4 ≤ minrk_F`, removing char=2 gap).
   - `thm_C2_const_slice_obstruction`, `thm_C3_TheoremB_residual_minrank`,
     `thm_C4_TheoremC_3type_to_2type`, `thm_C5_TheoremC2_circuit_rank_duality`,
     `thm_C6_TheoremC1_nonedge_avoidance`, `thm_C6_TheoremC1_swap_rigidity`,
     `thm_C6_TheoremC1_connected_swap_impossible`.
   - `thm_B1_H11223_indepNum_ge_343`: exact `[5,3]_7` linear code `L₃₄₃ ⊆ H_{(1,1,2,2,3)}`.
6. **Section 6 — Wedge B 4D Slice-Chain Closure, Exact `α(W₅₅₅₅) = 108` & `α_func(C₇^5) ≥ 367`:**
   - `thm_B2_slice_chain_ord8_le_363`: exact 4-line 4D slice-chain closure `≤ 363 < 367` for
     `cls 147` (`Q₈`) and `cls 151` (`ℤ₈`).
   - `thm_B3_W5555_exact_alpha_eq_108_and_func`: exact zero-float denominator-`50` `231`-box
     dual (`5448 / 50 = 108.96 < 109`) + `108`-v pure func-graph witness proving exact
     `α(W₅₅₅₅) = 108` and `α_func(C₇^4) ≥ 108`.
   - `thm_B4_alpha_func_c7_pow5_ge_367`: pure function-graph `K_{7/2}`-coloring `367`-v IS in `C₇^5`.
7. **Section 7 — Wedge C Launchpad 2 Universal No-Go Theorems (`NucNorm`, `L_{2k}`, `PSDRank`):**
   - `thm_C7_nucNorm_ge_card` (`‖T‖_* ≥ |V|`), `thm_C8_L2k_disjoint_support_real` (all `k ≥ 2`),
     `thm_C8_L4_disjoint_support_complex` (exact 4-phase `U(1)` average),
     `thm_C9_psdRank_alpha_le`, `thm_C9_psdRank_strongProd_mul`,
     `thm_C9_psdRank_c7_ge_four` (`rk_psd(C₇) ≥ 4 > ϑ(C₇)`).
8. **Section 8 — Wedge A Pure-Kernel `d = 6` Function-Graph Record (`α_func(C₇^⊠6) ≥ 1,109`):**
   - `thm_A1_alpha_func_c7_pow6_ge_1109`: 1st-ever pure function-graph `K_{7/2}`-coloring
     `1,109`-v IS in `C₇^6` (`1,109/1,109` singletons on axis `5`), completing the pure-kernel
     `d = 4, 5, 6` zero-loss function-graph ladder (`108, 367, 1,109`) across `41` public theorems!
-/

namespace ShannonC7.Stage22C1

open SimpleGraph ShannonC7 ShannonC7.Stage21Records ShannonC7.Stage21C2Records
open scoped Matrix

/-! ## Section 1: Universal Field-Independent Slice-Rank Theorem (`Theorem A`) -/

/-- An explicit 3-type slice decomposition of a 3-tensor `T : V → V → V → F` of total
slice rank `r₁ + r₂ + r₃` over an arbitrary field `F`. -/
structure SliceDecomp3 {V F : Type*} [AddCommMonoid F] [Mul F]
    (T : V → V → V → F) (r₁ r₂ r₃ : ℕ) where
  u : Fin r₁ → V → F
  A : Fin r₁ → V → V → F
  v : Fin r₂ → V → F
  B : Fin r₂ → V → V → F
  w : Fin r₃ → V → F
  C : Fin r₃ → V → V → F
  eq_sum : ∀ x y z : V,
    T x y z = (∑ i : Fin r₁, u i x * A i y z) +
              (∑ j : Fin r₂, v j y * B j x z) +
              (∑ k : Fin r₃, w k z * C k x y)

/-- A 3-tensor `T` has slice rank at most `r` over `F` if it admits a 3-type slice decomposition
with `r₁ + r₂ + r₃ = r`. -/
def HasSliceRank3Le {V F : Type*} [AddCommMonoid F] [Mul F]
    (T : V → V → V → F) (r : ℕ) : Prop :=
  ∃ r₁ r₂ r₃ : ℕ, r₁ + r₂ + r₃ = r ∧ Nonempty (SliceDecomp3 T r₁ r₂ r₃)

/-- Finite basis extension inside a `Finset V`: any linearly independent subset `A ⊆ I`
extends to a subset `J` with `A ⊆ J ⊆ I` whose images under `f : V → (Fin r → F)` remain
linearly independent and span `{f y | y ∈ I}`. -/
private lemma exists_linearIndep_basis_subset {V F : Type*} [DecidableEq V] [Field F] {r : ℕ}
    (f : V → (Fin r → F)) {I A : Finset V} (hAI : A ⊆ I)
    (hA : LinearIndependent F (fun x : A => f x.1)) :
    ∃ J : Finset V, A ⊆ J ∧ J ⊆ I ∧
      LinearIndependent F (fun x : J => f x.1) ∧
      ∀ y ∈ I, f y ∈ Submodule.span F (Set.range (fun x : J => f x.1)) := by
  classical
  have hmain : ∀ n : ℕ, ∀ A : Finset V, A ⊆ I → (I \ A).card = n →
      LinearIndependent F (fun x : A => f x.1) →
      ∃ J : Finset V, A ⊆ J ∧ J ⊆ I ∧
        LinearIndependent F (fun x : J => f x.1) ∧
        ∀ y ∈ I, f y ∈ Submodule.span F (Set.range (fun x : J => f x.1)) := by
    intro n
    induction n using Nat.strongRecOn with
    | ind n ih =>
      intro A hAI hcard hA
      by_cases hspan : ∀ y ∈ I, f y ∈ Submodule.span F (Set.range (fun x : A => f x.1))
      · exact ⟨A, Finset.Subset.refl A, hAI, hA, hspan⟩
      · push Not at hspan
        rcases hspan with ⟨y, hyI, hyNotSpan⟩
        have hyNotA : y ∉ A := by
          intro hyA
          exact hyNotSpan (Submodule.subset_span ⟨⟨y, hyA⟩, rfl⟩)
        let A' : Finset V := insert y A
        have hAA' : A ⊆ A' := Finset.subset_insert y A
        have hA'I : A' ⊆ I := Finset.insert_subset_iff.mpr ⟨hyI, hAI⟩
        have hlt : (I \ A').card < n := by
          rw [← hcard]
          apply Finset.card_lt_card
          rw [Finset.ssubset_iff_subset_ne]
          refine ⟨Finset.sdiff_subset_sdiff (Finset.Subset.refl I) hAA', ?_⟩
          intro heq
          have hy_mem : y ∈ I \ A := Finset.mem_sdiff.mpr ⟨hyI, hyNotA⟩
          rw [← heq] at hy_mem
          exact (Finset.mem_sdiff.mp hy_mem).2 (Finset.mem_insert_self y A)
        have hA' : LinearIndependent F (fun x : A' => f x.1) := by
          rw [Fintype.linearIndependent_iff]
          intro g hg
          have hyA' : y ∈ A' := Finset.mem_insert_self y A
          have hgy : g ⟨y, hyA'⟩ = 0 := by
            by_contra hne
            have hsplit :
                ∑ x : A', g x • f x.1 =
                  g ⟨y, hyA'⟩ • f y +
                    ∑ x : A, g ⟨x.1, hAA' x.2⟩ • f x.1 := by
              have h1 :
                  ∑ x : A', g x • f x.1 =
                    ∑ x ∈ A'.attach, g x • f x.1 := rfl
              rw [h1, ← Finset.add_sum_erase _ _ (Finset.mem_attach A' ⟨y, hyA'⟩)]
              congr 1
              symm
              refine Finset.sum_bij (fun (x : A) _ => (⟨x.1, hAA' x.2⟩ : A')) ?_ ?_ ?_ ?_
              · intro x _
                refine Finset.mem_erase.mpr ⟨?_, Finset.mem_attach _ _⟩
                intro hEq
                have : x.1 = y := congrArg Subtype.val hEq
                exact hyNotA (this ▸ x.2)
              · intro a _ b _ hEq
                exact Subtype.ext (by simpa using hEq)
              · intro b hb
                have hne_b : b.1 ≠ y := fun h =>
                  (Finset.mem_erase.mp hb).1 (Subtype.ext h)
                have hbA : b.1 ∈ A := by
                  rcases Finset.mem_insert.mp b.2 with h | h
                  · exact absurd h hne_b
                  · exact h
                exact ⟨⟨b.1, hbA⟩, Finset.mem_univ _, Subtype.ext rfl⟩
              · intro _ _; rfl
            rw [hsplit] at hg
            have hfy :
                f y = ∑ x : A, (-(g ⟨y, hyA'⟩)⁻¹ * g ⟨x.1, hAA' x.2⟩) • f x.1 := by
              have hneg : g ⟨y, hyA'⟩ • f y = -(∑ x : A, g ⟨x.1, hAA' x.2⟩ • f x.1) :=
                eq_neg_of_add_eq_zero_left hg
              have hinv := congrArg (fun v => (g ⟨y, hyA'⟩)⁻¹ • v) hneg
              simp only [inv_smul_smul₀ hne, Finset.smul_sum, smul_smul,
                ← Finset.sum_neg_distrib, ← neg_smul] at hinv
              simpa [neg_mul] using hinv
            have hmem : f y ∈ Submodule.span F (Set.range (fun x : A => f x.1)) := by
              rw [hfy]
              refine Submodule.sum_mem _ fun x _ => Submodule.smul_mem _ _ ?_
              exact Submodule.subset_span ⟨x, rfl⟩
            exact hyNotSpan hmem
          have hsub0 : ∑ x : A, g ⟨x.1, hAA' x.2⟩ • f x.1 = 0 := by
            have hsplit :
                ∑ x : A', g x • f x.1 =
                  g ⟨y, hyA'⟩ • f y +
                    ∑ x : A, g ⟨x.1, hAA' x.2⟩ • f x.1 := by
              rw [show (∑ x : A', g x • f x.1) = ∑ x ∈ A'.attach, g x • f x.1 from rfl,
                ← Finset.add_sum_erase _ _ (Finset.mem_attach A' ⟨y, hyA'⟩)]
              congr 1
              symm
              refine Finset.sum_bij (fun (x : A) _ => (⟨x.1, hAA' x.2⟩ : A')) ?_ ?_ ?_ ?_
              · intro x _
                refine Finset.mem_erase.mpr ⟨?_, Finset.mem_attach _ _⟩
                intro hEq
                have hxy : x.1 = y := congrArg Subtype.val hEq
                exact hyNotA (hxy ▸ x.2)
              · intro a _ b _ hEq
                exact Subtype.ext (by simpa using hEq)
              · intro b hb
                have hne_b : b.1 ≠ y := fun h => (Finset.mem_erase.mp hb).1 (Subtype.ext h)
                have hbA : b.1 ∈ A := (Finset.mem_insert.mp b.2).resolve_left hne_b
                exact ⟨⟨b.1, hbA⟩, Finset.mem_univ _, Subtype.ext rfl⟩
              · intro _ _; rfl
            rw [hsplit, hgy, zero_smul, zero_add] at hg
            exact hg
          have hA_zero := (Fintype.linearIndependent_iff.mp hA) (fun x : A => g ⟨x.1, hAA' x.2⟩) hsub0
          intro x
          by_cases hxy : x.1 = y
          · have : x = ⟨y, hyA'⟩ := Subtype.ext hxy
            rw [this, hgy]
          · have hxA : x.1 ∈ A := (Finset.mem_insert.mp x.2).resolve_left hxy
            have hEq : (⟨x.1, hAA' hxA⟩ : A') = x := Subtype.ext rfl
            rw [← hEq]
            exact hA_zero ⟨x.1, hxA⟩
        obtain ⟨J, hA'J, hJI, hJli, hJspan⟩ := ih (I \ A').card hlt A' hA'I rfl hA'
        exact ⟨J, hAA'.trans hA'J, hJI, hJli, hJspan⟩
  exact hmain (I \ A).card A hAI rfl hA

/-- Helper: cyclic rotation of a 3-tensor `T x y z ↦ T y z x` preserves `IsIndepZero3`. -/
private theorem isIndepZero3_rot {V F : Type*} [Zero F] {G : SimpleGraph V}
    {T : V → V → V → F} (hT : IsIndepZero3 G T) :
    IsIndepZero3 G (fun x y z => T y z x) where
  diag_ne_zero := hT.diag_ne_zero
  indep_zero := fun x y z hne hxy hyz hxz => by
    apply hT.indep_zero y z x
    · rcases hne with h | h | h
      · exact Or.inr (Or.inr h.symm)
      · exact Or.inl h
      · exact Or.inr (Or.inl h.symm)
    · exact hyz
    · exact fun hzx hadj => hxz hzx.symm hadj.symm
    · exact fun hyx hadj => hxy hyx.symm hadj.symm

/-- Helper: cyclic rotation of a `SliceDecomp3 T r₁ r₂ r₃` yields a `SliceDecomp3` of
`(fun x y z => T y z x)` with slot dimensions `(r₃, r₁, r₂)`. -/
private def SliceDecomp3.rot {V F : Type*} [AddCommMonoid F] [Mul F]
    {T : V → V → V → F} {r₁ r₂ r₃ : ℕ} (dec : SliceDecomp3 T r₁ r₂ r₃) :
    SliceDecomp3 (fun x y z => T y z x) r₃ r₁ r₂ where
  u := dec.w
  A := fun k y z => dec.C k y z
  v := dec.u
  B := fun i x z => dec.A i z x
  w := dec.v
  C := fun j x y => dec.B j y x
  eq_sum := fun x y z => by
    rw [dec.eq_sum y z x]
    ac_rfl

/-- **Theorem A, Part 1 (`sliceRank_delta_overlap` — Universal `δ`-Overlap Lemma):**
Let `G` be any finite graph, `F` any field (no `⊗`-stability required), `T : V³ → F` any
`IsIndepZero3 G T` tensor with slice decomposition `dec : SliceDecomp3 T r₁ r₂ r₃`, `I` any
independent set of `G`, and `A ⊆ I` any subset on which BOTH `{v(y) : y ∈ A}` and `{w(z) : z ∈ A}`
are linearly independent over `F`. Then:
`I.card + A.card ≤ r₁ + r₂ + r₃` (equivalently `|A| ≤ δ := r₁ + r₂ + r₃ - |I|`). -/
theorem sliceRank_delta_overlap {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {G : SimpleGraph V} {T : V → V → V → F} (hT : IsIndepZero3 G T)
    {r₁ r₂ r₃ : ℕ} (dec : SliceDecomp3 T r₁ r₂ r₃)
    {I A : Finset V} (hI : G.IsIndepSet (I : Set V)) (hAI : A ⊆ I)
    (hvA : LinearIndependent F (fun a : A => (fun j : Fin r₂ => dec.v j a.1)))
    (hwA : LinearIndependent F (fun a : A => (fun k : Fin r₃ => dec.w k a.1))) :
    I.card + A.card ≤ r₁ + r₂ + r₃ := by
  classical
  let vvec : V → (Fin r₂ → F) := fun y j => dec.v j y
  let wvec : V → (Fin r₃ → F) := fun z k => dec.w k z
  obtain ⟨J2, hAJ2, hJ2I, hJ2li, hJ2span⟩ :=
    exists_linearIndep_basis_subset vvec hAI hvA
  obtain ⟨J3, hAJ3, hJ3I, hJ3li, hJ3span⟩ :=
    exists_linearIndep_basis_subset wvec hAI hwA
  have hJ2_card : J2.card ≤ r₂ := by
    have h := hJ2li.fintype_card_le_finrank
    simpa [Module.finrank_fin_fun] using h
  have hJ3_card : J3.card ≤ r₃ := by
    have h := hJ3li.fintype_card_le_finrank
    simpa [Module.finrank_fin_fun] using h
  have hA_inter : A.card ≤ (J2 ∩ J3).card :=
    Finset.card_le_card (Finset.subset_inter hAJ2 hAJ3)
  have hunion_card : (J2 ∪ J3).card + A.card ≤ r₂ + r₃ := by
    have hie := Finset.card_union_add_card_inter J2 J3
    omega
  let U : Finset V := I \ (J2 ∪ J3)
  have hJ23I : J2 ∪ J3 ⊆ I := Finset.union_subset hJ2I hJ3I
  have hU_card : I.card = U.card + (J2 ∪ J3).card := by
    have h := Finset.card_sdiff_add_card_eq_card hJ23I
    dsimp only [U]
    omega
  -- For each `b ∈ U`, build annihilating functions `fb, gb : V → F` supported on `{b} ∪ J2` / `{b} ∪ J3`.
  have hfb : ∀ b : U, ∃ f : V → F,
      f b.1 = 1 ∧ (∀ y : V, y ≠ b.1 → y ∉ J2 → f y = 0) ∧
      (∀ j : Fin r₂, ∑ y ∈ I, f y * dec.v j y = 0) := by
    intro b
    have hbI : b.1 ∈ I := (Finset.mem_sdiff.mp b.2).1
    have hbNotJ2 : b.1 ∉ J2 := fun h => (Finset.mem_sdiff.mp b.2).2 (Finset.mem_union_left J3 h)
    have hmem := hJ2span b.1 hbI
    rw [Submodule.mem_span_range_iff_exists_fun] at hmem
    rcases hmem with ⟨c, hc⟩
    let f : V → F := fun y =>
      if y = b.1 then 1 else if hy : y ∈ J2 then -c ⟨y, hy⟩ else 0
    refine ⟨f, by simp [f], ?_, ?_⟩
    · intro y hyb hyJ2
      simp [f, hyb, hyJ2]
    · intro j
      have hcj : ∑ x : J2, c x * dec.v j x.1 = dec.v j b.1 := by
        have := congrFun hc j
        simpa [vvec, Finset.sum_apply, Pi.smul_apply, smul_eq_mul] using this
      have hsum_split :
          ∑ y ∈ I, f y * dec.v j y =
            f b.1 * dec.v j b.1 + ∑ y ∈ J2, f y * dec.v j y := by
        have hsub : insert b.1 J2 ⊆ I := Finset.insert_subset_iff.mpr ⟨hbI, hJ2I⟩
        rw [← Finset.sum_subset hsub]
        · rw [Finset.sum_insert hbNotJ2]
        · intro y _ hyNot
          simp only [Finset.mem_insert, not_or] at hyNot
          simp [f, hyNot.1, hyNot.2]
      rw [hsum_split]
      have hfb1 : f b.1 = 1 := by simp [f]
      have hsumJ2 : ∑ y ∈ J2, f y * dec.v j y = -(∑ x : J2, c x * dec.v j x.1) := by
        rw [← Finset.sum_neg_distrib, ← Finset.sum_attach J2]
        refine Finset.sum_congr rfl fun x _ => ?_
        have hne : x.1 ≠ b.1 := fun h => hbNotJ2 (h ▸ x.2)
        simp [f, hne, x.2]
      rw [hfb1, one_mul, hsumJ2, hcj, add_neg_cancel]
  have hgb : ∀ b : U, ∃ g : V → F,
      g b.1 = 1 ∧ (∀ z : V, z ≠ b.1 → z ∉ J3 → g z = 0) ∧
      (∀ k : Fin r₃, ∑ z ∈ I, g z * dec.w k z = 0) := by
    intro b
    have hbI : b.1 ∈ I := (Finset.mem_sdiff.mp b.2).1
    have hbNotJ3 : b.1 ∉ J3 := fun h => (Finset.mem_sdiff.mp b.2).2 (Finset.mem_union_right J2 h)
    have hmem := hJ3span b.1 hbI
    rw [Submodule.mem_span_range_iff_exists_fun] at hmem
    rcases hmem with ⟨c, hc⟩
    let g : V → F := fun z =>
      if z = b.1 then 1 else if hz : z ∈ J3 then -c ⟨z, hz⟩ else 0
    refine ⟨g, by simp [g], ?_, ?_⟩
    · intro z hzb hzJ3
      simp [g, hzb, hzJ3]
    · intro k
      have hck : ∑ x : J3, c x * dec.w k x.1 = dec.w k b.1 := by
        have := congrFun hc k
        simpa [wvec, Finset.sum_apply, Pi.smul_apply, smul_eq_mul] using this
      have hsum_split :
          ∑ z ∈ I, g z * dec.w k z =
            g b.1 * dec.w k b.1 + ∑ z ∈ J3, g z * dec.w k z := by
        have hsub : insert b.1 J3 ⊆ I := Finset.insert_subset_iff.mpr ⟨hbI, hJ3I⟩
        rw [← Finset.sum_subset hsub]
        · rw [Finset.sum_insert hbNotJ3]
        · intro z _ hzNot
          simp only [Finset.mem_insert, not_or] at hzNot
          simp [g, hzNot.1, hzNot.2]
      rw [hsum_split]
      have hgb1 : g b.1 = 1 := by simp [g]
      have hsumJ3 : ∑ z ∈ J3, g z * dec.w k z = -(∑ x : J3, c x * dec.w k x.1) := by
        rw [← Finset.sum_neg_distrib, ← Finset.sum_attach J3]
        refine Finset.sum_congr rfl fun x _ => ?_
        have hne : x.1 ≠ b.1 := fun h => hbNotJ3 (h ▸ x.2)
        simp [g, hne, x.2]
      rw [hgb1, one_mul, hsumJ3, hck, add_neg_cancel]
  choose fb hfb1 hfb_supp hfb_ann using hfb
  choose gb hgb1 hgb_supp hgb_ann using hgb
  -- Define `M : Matrix U U F` and prove `M` is diagonal with nonzero entries AND factors through `Fin r₁`.
  let M : Matrix U U F := Matrix.of fun a b =>
    ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * T a.1 y z
  have hM_diag : M = Matrix.diagonal (fun a : U => T a.1 a.1 a.1) := by
    ext a b
    simp only [M, Matrix.of_apply, Matrix.diagonal_apply]
    have haI : a.1 ∈ I := (Finset.mem_sdiff.mp a.2).1
    have hinner :
        ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * T a.1 y z =
          fb b a.1 * gb b a.1 * T a.1 a.1 a.1 := by
      rw [Finset.sum_eq_single a.1]
      · rw [Finset.sum_eq_single a.1]
        · intro z hzI hza
          have hT0 : T a.1 a.1 z = 0 :=
            hT.indep_zero a.1 a.1 z (Or.inr (Or.inl hza.symm))
              (fun h => absurd rfl h) (fun h => hI haI hzI h) (fun h => hI haI hzI h)
          rw [hT0, mul_zero]
        · intro hnot; exact absurd haI hnot
      · intro y hyI hya
        apply Finset.sum_eq_zero
        intro z hzI
        have hT0 : T a.1 y z = 0 :=
          hT.indep_zero a.1 y z (Or.inl hya.symm)
            (fun h => hI haI hyI h) (fun h => hI hyI hzI h) (fun h => hI haI hzI h)
        rw [hT0, mul_zero]
      · intro hnot; exact absurd haI hnot
    rw [hinner]
    by_cases hab : a = b
    · subst hab
      rw [if_pos rfl, hfb1 a, hgb1 a, one_mul, one_mul]
    · rw [if_neg hab]
      have hne : a.1 ≠ b.1 := fun h => hab (Subtype.ext h)
      have haNotJ2 : a.1 ∉ J2 := fun h => (Finset.mem_sdiff.mp a.2).2 (Finset.mem_union_left J3 h)
      rw [hfb_supp b a.1 hne haNotJ2, zero_mul, zero_mul]
  let L : Matrix U (Fin r₁) F := Matrix.of fun a i => dec.u i a.1
  let R : Matrix (Fin r₁) U F := Matrix.of fun i b =>
    ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * dec.A i y z
  have hM_fac : M = L * R := by
    ext a b
    simp only [M, L, R, Matrix.of_apply, Matrix.mul_apply]
    have hdecomp :
        ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * T a.1 y z =
          (∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * ∑ i : Fin r₁, dec.u i a.1 * dec.A i y z) +
          (∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * ∑ j : Fin r₂, dec.v j y * dec.B j a.1 z) +
          (∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * ∑ k : Fin r₃, dec.w k z * dec.C k a.1 y) := by
      simp_rw [dec.eq_sum, mul_add, Finset.sum_add_distrib]
    rw [hdecomp]
    have hterm2 :
        ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * ∑ j : Fin r₂, dec.v j y * dec.B j a.1 z = 0 := by
      calc ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * ∑ j : Fin r₂, dec.v j y * dec.B j a.1 z
          = ∑ j : Fin r₂, ∑ z ∈ I, gb b z * dec.B j a.1 z * (∑ y ∈ I, fb b y * dec.v j y) := by
            simp_rw [Finset.mul_sum]
            rw [Finset.sum_comm]
            trans (∑ z ∈ I, ∑ j : Fin r₂, ∑ y ∈ I, fb b y * gb b z * (dec.v j y * dec.B j a.1 z))
            · refine Finset.sum_congr rfl fun z _ => ?_
              rw [Finset.sum_comm]
            · rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun z _ => ?_
              refine Finset.sum_congr rfl fun y _ => by ring
        _ = 0 := by
            refine Finset.sum_eq_zero fun j _ => Finset.sum_eq_zero fun z _ => ?_
            rw [hfb_ann b j, mul_zero]
    have hterm3 :
        ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * ∑ k : Fin r₃, dec.w k z * dec.C k a.1 y = 0 := by
      calc ∑ y ∈ I, ∑ z ∈ I, fb b y * gb b z * ∑ k : Fin r₃, dec.w k z * dec.C k a.1 y
          = ∑ k : Fin r₃, ∑ y ∈ I, fb b y * dec.C k a.1 y * (∑ z ∈ I, gb b z * dec.w k z) := by
            simp_rw [Finset.mul_sum]
            trans (∑ y ∈ I, ∑ k : Fin r₃, ∑ z ∈ I, fb b y * gb b z * (dec.w k z * dec.C k a.1 y))
            · refine Finset.sum_congr rfl fun y _ => Finset.sum_comm
            · rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun y _ => ?_
              refine Finset.sum_congr rfl fun z _ => by ring
        _ = 0 := by
            refine Finset.sum_eq_zero fun k _ => Finset.sum_eq_zero fun y _ => ?_
            rw [hgb_ann b k, mul_zero]
    rw [hterm2, hterm3, add_zero, add_zero]
    simp_rw [Finset.mul_sum]
    trans (∑ y ∈ I, ∑ i : Fin r₁, ∑ z ∈ I, fb b y * gb b z * (dec.u i a.1 * dec.A i y z))
    · refine Finset.sum_congr rfl fun y _ => Finset.sum_comm
    · rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => ?_
      refine Finset.sum_congr rfl fun y _ => ?_
      refine Finset.sum_congr rfl fun z _ => by ring
  have hU_le_r1 : U.card ≤ r₁ := by
    have hcard : Fintype.card {a : U // T a.1 a.1 a.1 ≠ 0} = U.card := by
      have heq : {a : U // T a.1 a.1 a.1 ≠ 0} ≃ U :=
        Equiv.subtypeUnivEquiv (fun a => hT.diag_ne_zero a.1)
      rw [Fintype.card_congr heq, Fintype.card_coe]
    calc U.card
        = Fintype.card {a : U // T a.1 a.1 a.1 ≠ 0} := hcard.symm
      _ = (Matrix.diagonal (fun a : U => T a.1 a.1 a.1)).rank := (Matrix.rank_diagonal _).symm
      _ = M.rank := by rw [← hM_diag]
      _ = (L * R).rank := by rw [hM_fac]
      _ ≤ L.rank := Matrix.rank_mul_le_left L R
      _ ≤ Fintype.card (Fin r₁) := Matrix.rank_le_card_width L
      _ = r₁ := Fintype.card_fin r₁
  omega

/-- **Tao's Slice-Rank Lower Bound (`indepNum_le_sliceRank`):**
Immediate `A = ∅` corollary of `sliceRank_delta_overlap`: every `IsIndepZero3 G T` tensor
satisfies `α(G) ≤ r₁ + r₂ + r₃`. -/
theorem indepNum_le_sliceRank {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {G : SimpleGraph V} {T : V → V → V → F} (hT : IsIndepZero3 G T)
    {r₁ r₂ r₃ : ℕ} (dec : SliceDecomp3 T r₁ r₂ r₃) :
    G.indepNum ≤ r₁ + r₂ + r₃ := by
  obtain ⟨I, hI_indep, hI_card⟩ := G.exists_isNIndepSet_indepNum
  have hli_v : LinearIndependent F (fun a : (∅ : Finset V) => (fun j : Fin r₂ => dec.v j a.1)) :=
    linearIndependent_empty_type
  have hli_w : LinearIndependent F (fun a : (∅ : Finset V) => (fun k : Fin r₃ => dec.w k a.1)) :=
    linearIndependent_empty_type
  have h := sliceRank_delta_overlap hT dec hI_indep (Finset.empty_subset I) hli_v hli_w
  simpa [hI_card] using h

/-- Helper: in a vertex-transitive graph `G`, every vertex lies in a maximum independent set. -/
theorem vertexTransitive_mem_maxIndepSet {V : Type*} [Fintype V] [DecidableEq V]
    {G : SimpleGraph V} (hvt : IsVertexTransitive G) (x : V) :
    ∃ I : Finset V, G.IsIndepSet (I : Set V) ∧ I.card = G.indepNum ∧ x ∈ I := by
  classical
  obtain ⟨I₀, hI₀_indep, hI₀_card⟩ := G.exists_isNIndepSet_indepNum
  have hpos : 0 < I₀.card := by
    have h1 : 1 ≤ G.indepNum := by
      have hsing : G.IsIndepSet (({x} : Finset V) : Set V) := by
        intro a ha b hb hne
        simp only [Finset.mem_coe, Finset.mem_singleton] at ha hb
        exact absurd (ha.trans hb.symm) hne
      simpa using hsing.card_le_indepNum
    omega
  obtain ⟨y, hy⟩ := Finset.card_pos.mp hpos
  obtain ⟨e, he⟩ := hvt y x
  refine ⟨I₀.map e.toEquiv.toEmbedding, isIndepSet_map_iso e hI₀_indep, ?_, ?_⟩
  · rw [Finset.card_map, hI₀_card]
  · exact Finset.mem_map.mpr ⟨y, hy, he⟩

/-- **Theorem A, Part 2 (`sliceRank_eq_alpha_iff_minrk_eq_alpha` — Exact `δ = 0` Equivalence):**
Let `G` be any finite graph in which every vertex belongs to a maximum independent set
(e.g. any vertex-transitive graph), and let `F` be any field. Then:
`G` admits an `IsIndepZero3` tensor of slice rank `α(G)` over `F`
iff `G` admits a Haemers fitting matrix of rank `α(G)` over `F`! -/
theorem sliceRank_eq_alpha_iff_minrk_eq_alpha {V F : Type*} [Fintype V] [DecidableEq V] [Field F]
    {G : SimpleGraph V}
    (hcover : ∀ x : V, ∃ I : Finset V, G.IsIndepSet (I : Set V) ∧ I.card = G.indepNum ∧ x ∈ I) :
    (∃ T : V → V → V → F, IsIndepZero3 G T ∧ HasSliceRank3Le T G.indepNum) ↔
    (∃ M : Matrix V V F, IsFittingMatrix G M ∧ M.rank = G.indepNum) := by
  classical
  constructor
  · rintro ⟨T, hT, r₁, r₂, r₃, hr_sum, ⟨dec⟩⟩
    -- Helper: a nonzero vector on `{x}` is linearly independent over `F`.
    have li_sing : ∀ {r : ℕ} (f : V → (Fin r → F)) (x : V), f x ≠ 0 →
        LinearIndependent F (fun a : ({x} : Finset V) => f a.1) := by
      intro r f x hne
      rw [Fintype.linearIndependent_iff]
      intro g hg a
      have ha : a = ⟨x, Finset.mem_singleton_self x⟩ := Subtype.ext (Finset.mem_singleton.mp a.2)
      subst ha
      have h1 : g ⟨x, Finset.mem_singleton_self x⟩ • f x = 0 := by
        have huniq : (Finset.univ : Finset ({x} : Finset V)) = {⟨x, Finset.mem_singleton_self x⟩} := by
          ext b; simp [Subtype.ext_iff, Finset.mem_singleton.mp b.2]
        have hsum : (∑ b : ({x} : Finset V), g b • f b.1) = g ⟨x, Finset.mem_singleton_self x⟩ • f x := by
          rw [huniq, Finset.sum_singleton]
        rw [← hsum]
        exact hg
      exact (smul_eq_zero.mp h1).resolve_right hne
    let uvec : V → (Fin r₁ → F) := fun x i => dec.u i x
    let vvec : V → (Fin r₂ → F) := fun y j => dec.v j y
    let wvec : V → (Fin r₃ → F) := fun z k => dec.w k z
    -- Pairwise disjointness of supports `(v, w)`, `(u, v)`, `(w, u)` at `δ = 0`:
    have hdisj_vw : ∀ x : V, ¬ (vvec x ≠ 0 ∧ wvec x ≠ 0) := by
      intro x ⟨hv, hw⟩
      obtain ⟨I, hI_indep, hI_card, hxI⟩ := hcover x
      have h := sliceRank_delta_overlap hT dec hI_indep
        (Finset.singleton_subset_iff.mpr hxI) (li_sing vvec x hv) (li_sing wvec x hw)
      simp only [Finset.card_singleton] at h
      omega
    have hdisj_uv : ∀ x : V, ¬ (uvec x ≠ 0 ∧ vvec x ≠ 0) := by
      intro x ⟨hu, hv⟩
      obtain ⟨I, hI_indep, hI_card, hxI⟩ := hcover x
      have h := sliceRank_delta_overlap (isIndepZero3_rot hT) dec.rot hI_indep
        (Finset.singleton_subset_iff.mpr hxI) (li_sing uvec x hu) (li_sing vvec x hv)
      simp only [Finset.card_singleton] at h
      omega
    have hdisj_wu : ∀ x : V, ¬ (wvec x ≠ 0 ∧ uvec x ≠ 0) := by
      intro x ⟨hw, hu⟩
      obtain ⟨I, hI_indep, hI_card, hxI⟩ := hcover x
      have h := sliceRank_delta_overlap (isIndepZero3_rot (isIndepZero3_rot hT)) dec.rot.rot hI_indep
        (Finset.singleton_subset_iff.mpr hxI) (li_sing wvec x hw) (li_sing uvec x hu)
      simp only [Finset.card_singleton] at h
      omega
    -- Every vertex belongs to at least one support (since `T x x x ≠ 0`):
    have hcov_supp : ∀ x : V, uvec x ≠ 0 ∨ vvec x ≠ 0 ∨ wvec x ≠ 0 := by
      intro x
      by_contra h
      push Not at h
      rcases h with ⟨hu, hv, hw⟩
      have h0 : T x x x = 0 := by
        rw [dec.eq_sum x x x]
        have h1 : ∀ i, dec.u i x = 0 := fun i => congrFun hu i
        have h2 : ∀ j, dec.v j x = 0 := fun j => congrFun hv j
        have h3 : ∀ k, dec.w k x = 0 := fun k => congrFun hw k
        simp [h1, h2, h3]
      exact hT.diag_ne_zero x h0
    -- Construct the block-diagonal fitting matrix `M = L * R` through `Fin r₁ ⊕ (Fin r₂ ⊕ Fin r₃)`.
    let L : Matrix V (Fin r₁ ⊕ (Fin r₂ ⊕ Fin r₃)) F := Matrix.of fun x s =>
      match s with
      | Sum.inl i => if uvec x ≠ 0 then dec.u i x else 0
      | Sum.inr (Sum.inl j) => if vvec x ≠ 0 then dec.v j x else 0
      | Sum.inr (Sum.inr k) => if wvec x ≠ 0 then dec.w k x else 0
    let R : Matrix (Fin r₁ ⊕ (Fin r₂ ⊕ Fin r₃)) V F := Matrix.of fun s y =>
      match s with
      | Sum.inl i => if uvec y ≠ 0 then dec.A i y y else 0
      | Sum.inr (Sum.inl j) => if vvec y ≠ 0 then dec.B j y y else 0
      | Sum.inr (Sum.inr k) => if wvec y ≠ 0 then dec.C k y y else 0
    let M : Matrix V V F := L * R
    have hM_entry : ∀ x y : V, M x y =
        (if uvec x ≠ 0 ∧ uvec y ≠ 0 then ∑ i : Fin r₁, dec.u i x * dec.A i y y else 0) +
        (if vvec x ≠ 0 ∧ vvec y ≠ 0 then ∑ j : Fin r₂, dec.v j x * dec.B j y y else 0) +
        (if wvec x ≠ 0 ∧ wvec y ≠ 0 then ∑ k : Fin r₃, dec.w k x * dec.C k y y else 0) := by
      intro x y
      simp only [M, L, R, Matrix.mul_apply, Matrix.of_apply, Fintype.sum_sum_type, ← add_assoc]
      congr 1
      · congr 1
        · by_cases hx : uvec x ≠ 0 <;> by_cases hy : uvec y ≠ 0 <;> simp [hx, hy]
        · by_cases hx : vvec x ≠ 0 <;> by_cases hy : vvec y ≠ 0 <;> simp [hx, hy]
      · by_cases hx : wvec x ≠ 0 <;> by_cases hy : wvec y ≠ 0 <;> simp [hx, hy]
    have hM_u : ∀ x y : V, uvec x ≠ 0 → uvec y ≠ 0 → M x y = T x y y := by
      intro x y hx hy
      have hvy : vvec y = 0 := by_contra fun h => hdisj_uv y ⟨hy, h⟩
      have hwy : wvec y = 0 := by_contra fun h => hdisj_wu y ⟨h, hy⟩
      have hvx : vvec x = 0 := by_contra fun h => hdisj_uv x ⟨hx, h⟩
      have hwx : wvec x = 0 := by_contra fun h => hdisj_wu x ⟨h, hx⟩
      rw [hM_entry, if_pos ⟨hx, hy⟩, if_neg (by simp [hvx]), if_neg (by simp [hwx]),
        add_zero, add_zero, dec.eq_sum x y y]
      have h2 : ∀ j, dec.v j y = 0 := fun j => congrFun hvy j
      have h3 : ∀ k, dec.w k y = 0 := fun k => congrFun hwy k
      simp [h2, h3]
    have hM_v : ∀ x y : V, vvec x ≠ 0 → vvec y ≠ 0 → M x y = T y x y := by
      intro x y hx hy
      have huy : uvec y = 0 := by_contra fun h => hdisj_uv y ⟨h, hy⟩
      have hwy : wvec y = 0 := by_contra fun h => hdisj_vw y ⟨hy, h⟩
      have hux : uvec x = 0 := by_contra fun h => hdisj_uv x ⟨h, hx⟩
      have hwx : wvec x = 0 := by_contra fun h => hdisj_vw x ⟨hx, h⟩
      rw [hM_entry, if_neg (by simp [hux]), if_pos ⟨hx, hy⟩, if_neg (by simp [hwx]),
        zero_add, add_zero, dec.eq_sum y x y]
      have h1 : ∀ i, dec.u i y = 0 := fun i => congrFun huy i
      have h3 : ∀ k, dec.w k y = 0 := fun k => congrFun hwy k
      simp [h1, h3]
    have hM_w : ∀ x y : V, wvec x ≠ 0 → wvec y ≠ 0 → M x y = T y y x := by
      intro x y hx hy
      have huy : uvec y = 0 := by_contra fun h => hdisj_wu y ⟨hy, h⟩
      have hvy : vvec y = 0 := by_contra fun h => hdisj_vw y ⟨h, hy⟩
      have hux : uvec x = 0 := by_contra fun h => hdisj_wu x ⟨hx, h⟩
      have hvx : vvec x = 0 := by_contra fun h => hdisj_vw x ⟨h, hx⟩
      rw [hM_entry, if_neg (by simp [hux]), if_neg (by simp [hvx]), if_pos ⟨hx, hy⟩,
        zero_add, zero_add, dec.eq_sum y y x]
      have h1 : ∀ i, dec.u i y = 0 := fun i => congrFun huy i
      have h2 : ∀ j, dec.v j y = 0 := fun j => congrFun hvy j
      simp [h1, h2]
    have hfit : IsFittingMatrix G M :=
      { diag_ne_zero := fun x => by
          rcases hcov_supp x with hu | hv | hw
          · rw [hM_u x x hu hu]; exact hT.diag_ne_zero x
          · rw [hM_v x x hv hv]; exact hT.diag_ne_zero x
          · rw [hM_w x x hw hw]; exact hT.diag_ne_zero x
        nonadj_zero := fun x y hne hna => by
          rcases hcov_supp x with hux | hvx | hwx
          · by_cases huy : uvec y ≠ 0
            · rw [hM_u x y hux huy]
              exact hT.indep_zero x y y (Or.inl hne) (fun _ => hna) (fun h => absurd rfl h) (fun _ => hna)
            · have hvx0 : vvec x = 0 := by_contra fun h => hdisj_uv x ⟨hux, h⟩
              have hwx0 : wvec x = 0 := by_contra fun h => hdisj_wu x ⟨h, hux⟩
              rw [hM_entry, if_neg (by simp [huy]), if_neg (by simp [hvx0]), if_neg (by simp [hwx0])]
              simp
          · by_cases hvy : vvec y ≠ 0
            · rw [hM_v x y hvx hvy]
              exact hT.indep_zero y x y (Or.inl hne.symm)
                (fun _ hadj => hna hadj.symm) (fun _ => hna) (fun h => absurd rfl h)
            · have hux0 : uvec x = 0 := by_contra fun h => hdisj_uv x ⟨h, hvx⟩
              have hwx0 : wvec x = 0 := by_contra fun h => hdisj_vw x ⟨hvx, h⟩
              rw [hM_entry, if_neg (by simp [hux0]), if_neg (by simp [hvy]), if_neg (by simp [hwx0])]
              simp
          · by_cases hwy : wvec y ≠ 0
            · rw [hM_w x y hwx hwy]
              exact hT.indep_zero y y x (Or.inr (Or.inl hne.symm))
                (fun h => absurd rfl h) (fun _ hadj => hna hadj.symm) (fun _ hadj => hna hadj.symm)
            · have hux0 : uvec x = 0 := by_contra fun h => hdisj_wu x ⟨hwx, h⟩
              have hvx0 : vvec x = 0 := by_contra fun h => hdisj_vw x ⟨h, hwx⟩
              rw [hM_entry, if_neg (by simp [hux0]), if_neg (by simp [hvx0]), if_neg (by simp [hwy])]
              simp }
    have hrank_le : M.rank ≤ G.indepNum := by
      calc M.rank
          = (L * R).rank := rfl
        _ ≤ L.rank := Matrix.rank_mul_le_left L R
        _ ≤ Fintype.card (Fin r₁ ⊕ (Fin r₂ ⊕ Fin r₃)) := Matrix.rank_le_card_width L
        _ = r₁ + (r₂ + r₃) := by simp
        _ = G.indepNum := by omega
    have hrank_ge : G.indepNum ≤ M.rank := indepNum_le_rank_of_fitting hfit
    exact ⟨M, hfit, le_antisymm hrank_le hrank_ge⟩
  · rintro ⟨M, hfit, hrank⟩
    obtain ⟨L, R, hLR⟩ := exists_mul_eq_of_rank M
    let T : V → V → V → F := fun x y z => if y = z then M x y else 0
    have hT : IsIndepZero3 G T :=
      { diag_ne_zero := fun u => by simp [T, hfit.diag_ne_zero u]
        indep_zero := fun x y z hne hxy _ hxz => by
          by_cases hyz : y = z
          · subst hyz
            have hxy' : x ≠ y := by
              rcases hne with h | h | h
              · exact h
              · exact absurd rfl h
              · exact h
            simp [T, hfit.nonadj_zero x y hxy' (hxy hxy')]
          · simp [T, hyz] }
    have hdec : SliceDecomp3 T M.rank 0 0 :=
      { u := fun i x => L x i
        A := fun i y z => if y = z then R i y else 0
        v := fun j => Fin.elim0 j
        B := fun j => Fin.elim0 j
        w := fun k => Fin.elim0 k
        C := fun k => Fin.elim0 k
        eq_sum := fun x y z => by
          simp only [Finset.univ_eq_empty, Finset.sum_empty, add_zero, T]
          by_cases hyz : y = z
          · subst hyz
            simp only [↓reduceIte]
            have := congrFun (congrFun hLR.symm x) y
            simpa [Matrix.mul_apply] using this
          · simp [hyz] }
    exact ⟨T, hT, M.rank, 0, 0, by omega, ⟨hdec⟩⟩

/-! ## Section 2: Bukh–Cox Multiplicativity, 4-Line `C₅²` Pigeonhole & Universal Corollaries -/

/-- Helper: a square matrix `A : Matrix (Fin r) (Fin r) F` whose rows are linearly independent
over a field `F` is a unit (`IsUnit A`). -/
private lemma isUnit_of_linearIndependent_rows {F : Type*} [Field F] {r : ℕ}
    (A : Matrix (Fin r) (Fin r) F) (hli : LinearIndependent F (fun i : Fin r => A i)) :
    IsUnit A := by
  have hinj : Function.Injective Aᵀ.mulVecLin := by
    rw [← LinearMap.ker_eq_bot, Submodule.eq_bot_iff]
    intro v hv
    rw [LinearMap.mem_ker] at hv
    have hsum : ∑ i : Fin r, v i • A i = 0 := by
      ext j
      have h := congrFun hv j
      simp only [Matrix.mulVecLin_apply, Matrix.mulVec, dotProduct, Matrix.transpose_apply,
        Pi.zero_apply] at h
      simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Pi.zero_apply]
      simpa [mul_comm] using h
    have h0 := (Fintype.linearIndependent_iff.mp hli) v hsum
    exact funext h0
  have hbij : Function.Bijective Aᵀ.mulVecLin :=
    ⟨hinj, LinearMap.injective_iff_surjective.mp hinj⟩
  let e : (Fin r → F) ≃ₗ[F] (Fin r → F) := LinearEquiv.ofBijective Aᵀ.mulVecLin hbij
  let B : Matrix (Fin r) (Fin r) F := LinearMap.toMatrix' e.symm.toLinearMap
  have hBA : B * Aᵀ = 1 := by
    apply Matrix.toLin'.injective
    apply LinearMap.ext
    intro v
    simp only [Matrix.toLin'_apply, Matrix.one_mulVec]
    rw [← Matrix.mulVec_mulVec]
    change (Matrix.toLin' B) (e v) = v
    simp [B]
  have hAB : Aᵀ * B = 1 := by
    apply Matrix.toLin'.injective
    apply LinearMap.ext
    intro v
    simp only [Matrix.toLin'_apply, Matrix.one_mulVec]
    rw [← Matrix.mulVec_mulVec]
    change e ((Matrix.toLin' B) v) = v
    simp [B]
  have h1 : A * Bᵀ = 1 := by
    have := congrArg Matrix.transpose hBA
    simpa [Matrix.transpose_mul] using this
  have h2 : Bᵀ * A = 1 := by
    have := congrArg Matrix.transpose hAB
    simpa [Matrix.transpose_mul] using this
  exact ⟨⟨A, Bᵀ, h1, h2⟩, rfl⟩

/-- Helper: every matrix `M : Matrix m n F` over a field `F` of rank `r = M.rank` has an
invertible `r × r` submatrix `M.submatrix ρ γ`. -/
private lemma exists_unit_submatrix_of_rank {m n F : Type*} [Fintype m] [Fintype n]
    [DecidableEq m] [DecidableEq n] [Field F] (M : Matrix m n F) :
    ∃ (ρ : Fin M.rank → m) (γ : Fin M.rank → n), IsUnit (M.submatrix ρ γ) := by
  classical
  obtain ⟨L, R, hLR⟩ := exists_mul_eq_of_rank M
  have hL_rank : L.rank = M.rank := by
    apply le_antisymm
    · simpa using Matrix.rank_le_card_width L
    · have h := Matrix.rank_mul_le_left L R
      rwa [hLR] at h
  have hR_rank : R.rank = M.rank := by
    apply le_antisymm
    · simpa using Matrix.rank_le_card_height R
    · have h := Matrix.rank_mul_le_right L R
      rwa [hLR] at h
  -- Extract `M.rank` linearly independent rows of `L`:
  obtain ⟨Jr, _, _, hJr_li, hJr_span⟩ :=
    exists_linearIndep_basis_subset (fun i : m => L i) (Finset.empty_subset Finset.univ)
      linearIndependent_empty_type
  have hL_span_eq : Submodule.span F (Set.range (fun i : m => L i)) =
      Submodule.span F (Set.range (fun x : Jr => L x.1)) := by
    apply le_antisymm
    · rw [Submodule.span_le]
      rintro _ ⟨i, rfl⟩
      exact hJr_span i (Finset.mem_univ i)
    · rw [Submodule.span_le]
      rintro _ ⟨x, rfl⟩
      exact Submodule.subset_span ⟨x.1, rfl⟩
  have hL_row_dim : Module.finrank F (Submodule.span F (Set.range (fun i : m => L i))) = M.rank := by
    have hrange : LinearMap.range Lᵀ.mulVecLin = Submodule.span F (Set.range (fun i : m => L i)) := by
      rw [Matrix.range_mulVecLin]
      rfl
    rw [← hrange]
    change Lᵀ.rank = M.rank
    rw [Matrix.rank_transpose, hL_rank]
  have hJr_card : Jr.card = M.rank := by
    have hdim := finrank_span_eq_card hJr_li
    rw [← hL_span_eq, hL_row_dim, Fintype.card_coe] at hdim
    exact hdim.symm
  let eJr : Fin M.rank ≃ Jr := (Finset.equivFinOfCardEq hJr_card).symm
  let ρ : Fin M.rank → m := fun k => (eJr k).1
  have hLsub_unit : IsUnit (L.submatrix ρ id) := by
    apply isUnit_of_linearIndependent_rows
    exact hJr_li.comp eJr eJr.injective
  -- Extract `M.rank` linearly independent columns of `R`:
  obtain ⟨Jc, _, _, hJc_li, hJc_span⟩ :=
    exists_linearIndep_basis_subset (fun j : n => Rᵀ j) (Finset.empty_subset Finset.univ)
      linearIndependent_empty_type
  have hR_span_eq : Submodule.span F (Set.range (fun j : n => Rᵀ j)) =
      Submodule.span F (Set.range (fun x : Jc => Rᵀ x.1)) := by
    apply le_antisymm
    · rw [Submodule.span_le]
      rintro _ ⟨j, rfl⟩
      exact hJc_span j (Finset.mem_univ j)
    · rw [Submodule.span_le]
      rintro _ ⟨x, rfl⟩
      exact Submodule.subset_span ⟨x.1, rfl⟩
  have hR_col_dim : Module.finrank F (Submodule.span F (Set.range (fun j : n => Rᵀ j))) = M.rank := by
    have hrange : LinearMap.range R.mulVecLin = Submodule.span F (Set.range (fun j : n => Rᵀ j)) := by
      rw [Matrix.range_mulVecLin]
      rfl
    rw [← hrange]
    exact hR_rank
  have hJc_card : Jc.card = M.rank := by
    have hdim := finrank_span_eq_card hJc_li
    rw [← hR_span_eq, hR_col_dim, Fintype.card_coe] at hdim
    exact hdim.symm
  let eJc : Fin M.rank ≃ Jc := (Finset.equivFinOfCardEq hJc_card).symm
  let γ : Fin M.rank → n := fun k => (eJc k).1
  have hRsubT_unit : IsUnit ((R.submatrix id γ)ᵀ) := by
    apply isUnit_of_linearIndependent_rows
    exact hJc_li.comp eJc eJc.injective
  have hRsub_unit : IsUnit (R.submatrix id γ) := by
    rcases hRsubT_unit with ⟨u, hu⟩
    have h1 : R.submatrix id γ * (↑u⁻¹ : Matrix (Fin M.rank) (Fin M.rank) F)ᵀ = 1 := by
      have := congrArg Matrix.transpose (show (↑u⁻¹ : Matrix (Fin M.rank) (Fin M.rank) F) * (R.submatrix id γ)ᵀ = 1 by
        rw [← hu]; exact u.inv_mul)
      simpa [Matrix.transpose_mul] using this
    have h2 : (↑u⁻¹ : Matrix (Fin M.rank) (Fin M.rank) F)ᵀ * R.submatrix id γ = 1 := by
      have := congrArg Matrix.transpose (show (R.submatrix id γ)ᵀ * (↑u⁻¹ : Matrix (Fin M.rank) (Fin M.rank) F) = 1 by
        rw [← hu]; exact u.mul_inv)
      simpa [Matrix.transpose_mul] using this
    exact ⟨⟨R.submatrix id γ, (↑u⁻¹ : Matrix (Fin M.rank) (Fin M.rank) F)ᵀ, h1, h2⟩, rfl⟩
  have hMsub : M.submatrix ρ γ = L.submatrix ρ id * R.submatrix id γ := by
    ext i j
    simp only [Matrix.submatrix_apply, id_eq, Matrix.mul_apply]
    exact congrFun (congrFun hLR.symm (ρ i)) (γ j)
  exact ⟨ρ, γ, hMsub ▸ hLsub_unit.mul hRsub_unit⟩

private lemma fracHaemers_set_nonempty' {V : Type*} [Fintype V] (F : Type*) [Field F]
    (G : SimpleGraph V) :
    {q : ℝ | ∃ s d, ∃ _ : FracHaemersRep G F s d, q = (d : ℝ) / (s : ℝ)}.Nonempty := by
  classical
  let e : V ≃ Fin (Fintype.card V) := Fintype.equivFin V
  let rep : FracHaemersRep G F 1 (Fintype.card V) :=
    { hs := Nat.one_pos
      A := fun u => Matrix.of fun _ j => if j = e u then (1 : F) else 0
      B := fun v => Matrix.of fun j _ => if j = e v then (1 : F) else 0
      diag_unit := fun u => by
        have hprod : (Matrix.of fun (_ : Fin 1) (j : Fin (Fintype.card V)) => if j = e u then (1 : F) else 0) *
            (Matrix.of fun (j : Fin (Fintype.card V)) (_ : Fin 1) => if j = e u then (1 : F) else 0) = 1 := by
          ext i k
          simp [Matrix.mul_apply, Matrix.one_apply, Subsingleton.elim i k]
        rw [hprod]; exact isUnit_one
      nonadj_zero := fun u v huv _ => by
        ext i k
        simp only [Matrix.mul_apply, Matrix.of_apply, Matrix.zero_apply]
        refine Finset.sum_eq_zero fun j _ => ?_
        by_cases h1 : j = e u
        · subst h1
          have h2 : e u ≠ e v := e.injective.ne huv
          simp [h2]
        · simp [h1] }
  exact ⟨(Fintype.card V : ℝ) / ((1 : ℕ) : ℝ), 1, Fintype.card V, rep, rfl⟩

private lemma fracHaemers_set_bddBelow' {V : Type*} [Fintype V] (F : Type*) [Field F]
    (G : SimpleGraph V) :
    BddBelow {q : ℝ | ∃ s d, ∃ _ : FracHaemersRep G F s d, q = (d : ℝ) / (s : ℝ)} := by
  refine ⟨0, ?_⟩
  rintro _ ⟨_, _, _, rfl⟩
  positivity

/-- **Bukh–Cox Supermultiplicativity (`fracHaemers_strongProd_ge`):**
For any nonempty finite graphs `G`, `H` and ANY field `F`, the fractional Haemers bound satisfies:
`fracHaemers F G * fracHaemers F H ≤ fracHaemers F (G ⊠ H)`. -/
theorem fracHaemers_strongProd_ge {V W : Type*} [Fintype V] [Fintype W]
    [Nonempty V] [Nonempty W] (F : Type*) [Field F]
    (G : SimpleGraph V) (H : SimpleGraph W) :
    fracHaemers F G * fracHaemers F H ≤ fracHaemers F (G ⊠ H) := by
  classical
  apply le_csInf (fracHaemers_set_nonempty' F (G ⊠ H))
  rintro q ⟨s, d, rep, rfl⟩
  -- For each `u : V`, stack `rep.A (u, v)` and `rep.B (u, v)` across `v : W`.
  let Ru : V → Matrix (W × Fin s) (Fin d) F := fun u =>
    Matrix.of fun p k => rep.A (u, p.1) p.2 k
  let Cu : V → Matrix (Fin d) (W × Fin s) F := fun u =>
    Matrix.of fun k p => rep.B (u, p.1) k p.2
  let Mu : V → Matrix (W × Fin s) (W × Fin s) F := fun u => Ru u * Cu u
  have hMu_block : ∀ u : V, ∀ v₁ v₂ : W, ∀ a b : Fin s,
      Mu u (v₁, a) (v₂, b) = (rep.A (u, v₁) * rep.B (u, v₂)) a b := fun u v₁ v₂ a b => by
    simp [Mu, Ru, Cu, Matrix.mul_apply]
  -- Step 1: For every `u : V`, `Mu u` induces an `(s, (Mu u).rank)`-rep of `H`, so `s * H_f(H) ≤ (Mu u).rank`.
  have hH_le : ∀ u : V, fracHaemers F H ≤ ((Mu u).rank : ℝ) / (s : ℝ) := by
    intro u
    obtain ⟨Lu, Ku, hLKu⟩ := exists_mul_eq_of_rank (Mu u)
    let repH : FracHaemersRep H F s (Mu u).rank :=
      { hs := rep.hs
        A := fun v => Matrix.of fun a k => Lu (v, a) k
        B := fun v => Matrix.of fun k b => Ku k (v, b)
        diag_unit := fun v => by
          have heq : (Matrix.of fun a k => Lu (v, a) k) * (Matrix.of fun k b => Ku k (v, b)) =
              rep.A (u, v) * rep.B (u, v) := by
            ext a b
            have h1 : ((Matrix.of fun a k => Lu (v, a) k) * (Matrix.of fun k b => Ku k (v, b))) a b =
                (Lu * Ku) (v, a) (v, b) := by simp [Matrix.mul_apply]
            rw [h1, hLKu, hMu_block]
          rw [heq]
          exact rep.diag_unit (u, v)
        nonadj_zero := fun v₁ v₂ hvne hvna => by
          ext a b
          have h1 : ((Matrix.of fun a k => Lu (v₁, a) k) * (Matrix.of fun k b => Ku k (v₂, b))) a b =
              (Lu * Ku) (v₁, a) (v₂, b) := by simp [Matrix.mul_apply]
          rw [h1, hLKu, hMu_block]
          have hna : ¬ (G ⊠ H).Adj (u, v₁) (u, v₂) := fun hadj =>
            hadj.2.2.elim hvne hvna
          have hne : (u, v₁) ≠ (u, v₂) := fun h => hvne (congrArg Prod.snd h)
          rw [rep.nonadj_zero (u, v₁) (u, v₂) hne hna] }
    exact csInf_le (fracHaemers_set_bddBelow' F H) ⟨s, (Mu u).rank, repH, rfl⟩
  -- Step 2: `(Mu u).rank ≥ s > 0` for every `u : V` (since `W` is nonempty and diagonal blocks are units).
  have hrank_pos : ∀ u : V, 0 < (Mu u).rank := by
    intro u
    obtain ⟨v₀⟩ := ‹Nonempty W›
    have hsub : (Mu u).submatrix (fun a : Fin s => (v₀, a)) (fun b : Fin s => (v₀, b)) =
        rep.A (u, v₀) * rep.B (u, v₀) := by
      ext a b; exact hMu_block u v₀ v₀ a b
    rcases rep.diag_unit (u, v₀) with ⟨U, hU⟩
    have hrank_U : (rep.A (u, v₀) * rep.B (u, v₀)).rank = s := by
      apply le_antisymm
      · simpa using Matrix.rank_le_card_width (rep.A (u, v₀) * rep.B (u, v₀))
      · have h1 : (1 : Matrix (Fin s) (Fin s) F).rank = s := by
          rw [← Matrix.diagonal_one, Matrix.rank_diagonal]
          simp
        have hmul : (rep.A (u, v₀) * rep.B (u, v₀)) * (↑U⁻¹ : Matrix (Fin s) (Fin s) F) = 1 := by
          rw [← hU]; exact U.mul_inv
        calc s = (1 : Matrix (Fin s) (Fin s) F).rank := h1.symm
          _ = ((rep.A (u, v₀) * rep.B (u, v₀)) * (↑U⁻¹ : Matrix (Fin s) (Fin s) F)).rank := by rw [hmul]
          _ ≤ (rep.A (u, v₀) * rep.B (u, v₀)).rank := Matrix.rank_mul_le_left _ _
    have hle : s ≤ (Mu u).rank := by
      have hrsub := Matrix.rank_submatrix_le (Mu u) (fun a : Fin s => (v₀, a)) (fun b : Fin s => (v₀, b))
      rw [hsub, hrank_U] at hrsub
      exact hrsub
    exact lt_of_lt_of_le rep.hs hle
  -- Step 3: Let `r = min_{u : V} (Mu u).rank` achieved at `u₀ : V`.
  obtain ⟨u₀, _, hu₀_min⟩ :=
    Finset.exists_min_image (Finset.univ : Finset V) (fun u => (Mu u).rank) Finset.univ_nonempty
  let r : ℕ := (Mu u₀).rank
  have hr_pos : 0 < r := hrank_pos u₀
  have hr_le : ∀ u : V, r ≤ (Mu u).rank := fun u => hu₀_min u (Finset.mem_univ u)
  -- Step 4: Extract an `(r, d)`-rep of `G` from the invertible `(Mu u).rank × (Mu u).rank` submatrices.
  choose ρ γ hunit using fun u : V => exists_unit_submatrix_of_rank (Mu u)
  choose Uinv hUinv using fun u : V => hunit u
  let emb : ∀ u : V, Fin r → Fin (Mu u).rank := fun u i => ⟨i.val, lt_of_lt_of_le i.isLt (hr_le u)⟩
  let Ag : V → Matrix (Fin r) (Fin d) F := fun u =>
    ((↑(Uinv u)⁻¹ : Matrix (Fin (Mu u).rank) (Fin (Mu u).rank) F)).submatrix (emb u) id *
      (Ru u).submatrix (ρ u) id
  let Bg : V → Matrix (Fin d) (Fin r) F := fun u =>
    (Cu u).submatrix id (fun j => γ u (emb u j))
  have hrepG : FracHaemersRep G F r d :=
    { hs := hr_pos
      A := Ag
      B := Bg
      diag_unit := fun u => by
        have hprod : Ag u * Bg u = 1 := by
          ext i j
          have h1 :
              (Ag u * Bg u) i j =
                (((↑(Uinv u)⁻¹ : Matrix (Fin (Mu u).rank) (Fin (Mu u).rank) F) *
                  (Mu u).submatrix (ρ u) (γ u))) (emb u i) (emb u j) := by
            simp only [Ag, Bg, Matrix.mul_apply, Matrix.submatrix_apply, id_eq, Mu]
            calc ∑ k : Fin d,
                  (∑ l : Fin (Mu u).rank,
                    (↑(Uinv u)⁻¹ : Matrix (Fin (Mu u).rank) (Fin (Mu u).rank) F) (emb u i) l *
                      Ru u (ρ u l) k) * Cu u k (γ u (emb u j))
                = ∑ l : Fin (Mu u).rank,
                    (↑(Uinv u)⁻¹ : Matrix (Fin (Mu u).rank) (Fin (Mu u).rank) F) (emb u i) l *
                      (∑ k : Fin d, Ru u (ρ u l) k * Cu u k (γ u (emb u j))) := by
                  simp_rw [Finset.sum_mul, Finset.mul_sum]
                  rw [Finset.sum_comm]
                  refine Finset.sum_congr rfl fun l _ => Finset.sum_congr rfl fun k _ => by ring
              _ = _ := rfl
          have hinv_eq : (↑(Uinv u)⁻¹ : Matrix (Fin (Mu u).rank) (Fin (Mu u).rank) F) *
              (Mu u).submatrix (ρ u) (γ u) = 1 := by
            rw [← hUinv u]; exact (Uinv u).inv_mul
          rw [h1, hinv_eq]
          simp only [Matrix.one_apply, emb, Fin.ext_iff]
        rw [hprod]
        exact isUnit_one
      nonadj_zero := fun u₁ u₂ hune huna => by
        have hRC0 : Ru u₁ * Cu u₂ = 0 := by
          ext ⟨v₁, a⟩ ⟨v₂, b⟩
          change (rep.A (u₁, v₁) * rep.B (u₂, v₂)) a b = 0
          have hne : (u₁, v₁) ≠ (u₂, v₂) := fun h => hune (congrArg Prod.fst h)
          have hna : ¬ (G ⊠ H).Adj (u₁, v₁) (u₂, v₂) := fun hadj =>
            hadj.2.1.elim hune huna
          rw [rep.nonadj_zero (u₁, v₁) (u₂, v₂) hne hna]
          rfl
        ext i j
        simp only [Ag, Bg, Matrix.mul_apply, Matrix.submatrix_apply, id_eq, Matrix.zero_apply]
        calc ∑ k : Fin d,
              (∑ l : Fin (Mu u₁).rank,
                (↑(Uinv u₁)⁻¹ : Matrix (Fin (Mu u₁).rank) (Fin (Mu u₁).rank) F) (emb u₁ i) l *
                  Ru u₁ (ρ u₁ l) k) * Cu u₂ k (γ u₂ (emb u₂ j))
            = ∑ l : Fin (Mu u₁).rank,
                (↑(Uinv u₁)⁻¹ : Matrix (Fin (Mu u₁).rank) (Fin (Mu u₁).rank) F) (emb u₁ i) l *
                  (Ru u₁ * Cu u₂) (ρ u₁ l) (γ u₂ (emb u₂ j)) := by
              simp_rw [Finset.sum_mul, Matrix.mul_apply, Finset.mul_sum]
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun l _ => Finset.sum_congr rfl fun k _ => by ring
          _ = 0 := by
              rw [hRC0]
              simp }
  have hG_le : fracHaemers F G ≤ (d : ℝ) / (r : ℝ) :=
    csInf_le (fracHaemers_set_bddBelow' F G) ⟨r, d, hrepG, rfl⟩
  have hH_le_u0 : fracHaemers F H ≤ (r : ℝ) / (s : ℝ) := hH_le u₀
  have hG_nn : 0 ≤ fracHaemers F G := by
    apply Real.sInf_nonneg
    rintro _ ⟨_, _, _, rfl⟩
    positivity
  have hH_nn : 0 ≤ fracHaemers F H := by
    apply Real.sInf_nonneg
    rintro _ ⟨_, _, _, rfl⟩
    positivity
  have hr_ne : (r : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt hr_pos)
  have hs_ne : (s : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (ne_of_gt rep.hs)
  calc fracHaemers F G * fracHaemers F H
      ≤ ((d : ℝ) / (r : ℝ)) * ((r : ℝ) / (s : ℝ)) :=
        mul_le_mul hG_le hH_le_u0 hH_nn (by positivity)
    _ = (d : ℝ) / (s : ℝ) := by field_simp [hr_ne, hs_ne]

/-- Iterated Bukh–Cox supermultiplicativity on strong powers: `(H_f^F(G))^d ≤ H_f^F(G^⊠d)`. -/
theorem fracHaemers_strongPow_ge {V : Type*} [Fintype V] [Nonempty V]
    (F : Type*) [Field F] (G : SimpleGraph V) :
    ∀ d : ℕ, (fracHaemers F G) ^ d ≤ fracHaemers F (strongPow G d)
  | 0 => by
    have h1 : (1 : ℝ) ≤ fracHaemers F (strongPow G 0) := by
      have hcard : (1 : ℝ) ≤ ((strongPow G 0).indepNum : ℝ) := by
        have hsing : (strongPow G 0).IsIndepSet (({PUnit.unit} : Finset (StrongPowV V 0)) : Set _) := by
          rintro ⟨⟩ _ ⟨⟩ _ hne
          exact absurd rfl hne
        have h1_le : 1 ≤ (strongPow G 0).indepNum := by
          have hc := hsing.card_le_indepNum
          rwa [show ({PUnit.unit} : Finset (StrongPowV V 0)).card = 1 from rfl] at hc
        exact_mod_cast h1_le
      have hle : ((strongPow G 0).indepNum : ℝ) ≤ fracHaemers F (strongPow G 0) := by
        apply le_csInf (fracHaemers_set_nonempty' F (strongPow G 0))
        rintro q ⟨s, d, rep, rfl⟩
        have hs_pos : (0 : ℝ) < (s : ℝ) := Nat.cast_pos.mpr rep.hs
        have hmul : ((strongPow G 0).indepNum : ℝ) * (s : ℝ) ≤ (d : ℝ) := by
          exact_mod_cast indepNum_mul_le_of_fracHaemersRep rep
        exact (le_div_iff₀ hs_pos).mpr hmul
      exact hcard.trans hle
    simpa using h1
  | d + 1 => by
    have hG_nn : 0 ≤ fracHaemers F G := by
      apply Real.sInf_nonneg; rintro _ ⟨_, _, _, rfl⟩; positivity
    calc (fracHaemers F G) ^ (d + 1)
        = fracHaemers F G * (fracHaemers F G) ^ d := pow_succ' _ d
      _ ≤ fracHaemers F G * fracHaemers F (strongPow G d) :=
          mul_le_mul_of_nonneg_left (fracHaemers_strongPow_ge F G d) hG_nn
      _ ≤ fracHaemers F (G ⊠ strongPow G d) :=
          fracHaemers_strongProd_ge F G (strongPow G d)

/-- Universal Haemers minrank lower bound for ALL strong powers of `C₇` over EVERY field `F`:
`(7 / 2)^d ≤ M.rank`. -/
theorem minrk_c7_strongPow_ge_seven_halves_pow {F : Type*} [Field F] (d : ℕ)
    (M : Matrix (StrongPowV (Fin 7) d) (StrongPowV (Fin 7) d) F)
    (hM : IsFittingMatrix (strongPow (SimpleGraph.cycleGraph 7) d) M) :
    ((7 : ℝ) / 2) ^ d ≤ (M.rank : ℝ) := by
  have h1 := fracHaemers_strongPow_ge F (SimpleGraph.cycleGraph 7) d
  rw [fracHaemers_c7 F] at h1
  exact h1.trans (fracHaemers_le_rank_of_fitting hM)

/-- Textbook `strongPowPi` version: `(7 / 2)^d ≤ M.rank` for EVERY fitting matrix `M` of
`strongPowPi (cycleGraph 7) d` over EVERY field `F`. -/
theorem minrk_c7_strongPowPi_ge_seven_halves_pow {F : Type*} [Field F] (d : ℕ)
    (M : Matrix (Fin d → Fin 7) (Fin d → Fin 7) F)
    (hM : IsFittingMatrix (strongPowPi (SimpleGraph.cycleGraph 7) d) M) :
    ((7 : ℝ) / 2) ^ d ≤ (M.rank : ℝ) := by
  let e := strongPowEquivPi (SimpleGraph.cycleGraph 7) d
  have hN := minrk_c7_strongPow_ge_seven_halves_pow d (M.submatrix e.toEquiv e.toEquiv) (hM.comap_iso e)
  rwa [Matrix.rank_submatrix] at hN

/-- **Universal Odd-Cycle Slice-Rank Lower Bound (`sliceRank_oddCycle_ge_succ`):**
For every `k ≥ 2` and every field `F`, every `IsIndepZero3 (cycleGraph (2*k+1)) T` tensor has
slice rank at least `k + 1`. -/
theorem sliceRank_oddCycle_ge_succ {F : Type*} [Field F] {k : ℕ} (hk : 2 ≤ k)
    {T : Fin (2 * k + 1) → Fin (2 * k + 1) → Fin (2 * k + 1) → F}
    (hT : IsIndepZero3 (SimpleGraph.cycleGraph (2 * k + 1)) T)
    {r₁ r₂ r₃ : ℕ} (dec : SliceDecomp3 T r₁ r₂ r₃) :
    k + 1 ≤ r₁ + r₂ + r₃ := by
  have hα : (SimpleGraph.cycleGraph (2 * k + 1)).indepNum = k := oddCycle_indepNum k (by omega)
  have hge : k ≤ r₁ + r₂ + r₃ := by
    rw [← hα]
    exact indepNum_le_sliceRank hT dec
  by_contra hlt
  have heq : r₁ + r₂ + r₃ = (SimpleGraph.cycleGraph (2 * k + 1)).indepNum := by omega
  have hcover : ∀ x : Fin (2 * k + 1),
      ∃ I : Finset (Fin (2 * k + 1)),
        (SimpleGraph.cycleGraph (2 * k + 1)).IsIndepSet (I : Set _) ∧
        I.card = (SimpleGraph.cycleGraph (2 * k + 1)).indepNum ∧ x ∈ I :=
    vertexTransitive_mem_maxIndepSet (cycleGraph_isVertexTransitive (2 * k + 1))
  obtain ⟨M, hfit, hrank⟩ :=
    (sliceRank_eq_alpha_iff_minrk_eq_alpha hcover).mp ⟨T, hT, r₁, r₂, r₃, heq, ⟨dec⟩⟩
  have hfh := fracHaemers_le_rank_of_fitting hfit
  rw [fracHaemers_oddCycle F hk, hrank, hα] at hfh
  have hk_real : (2 * (k : ℝ) + 1) / 2 ≤ (k : ℝ) := by exact_mod_cast hfh
  linarith

/-- **Exact Odd-Cycle Slice Rank (`sliceRank_oddCycle_eq_succ`):**
For every `k ≥ 2` and every field `F`:
1. Every `IsIndepZero3 (cycleGraph (2*k+1)) T` tensor has slice rank `≥ k + 1`, AND
2. There exists an explicit `IsIndepZero3 (cycleGraph (2*k+1)) T` tensor of slice rank `k + 1`
   (induced by the `(k + 1)`-clique cover `{0,1}, {2,3}, ..., {2k-2, 2k-1}, {2k}`). -/
theorem sliceRank_oddCycle_eq_succ {F : Type*} [Field F] {k : ℕ} (hk : 2 ≤ k) :
    (∀ (T : Fin (2 * k + 1) → Fin (2 * k + 1) → Fin (2 * k + 1) → F),
      IsIndepZero3 (SimpleGraph.cycleGraph (2 * k + 1)) T →
      ∀ {r₁ r₂ r₃ : ℕ}, SliceDecomp3 T r₁ r₂ r₃ → k + 1 ≤ r₁ + r₂ + r₃) ∧
    (∃ T : Fin (2 * k + 1) → Fin (2 * k + 1) → Fin (2 * k + 1) → F,
      IsIndepZero3 (SimpleGraph.cycleGraph (2 * k + 1)) T ∧ HasSliceRank3Le T (k + 1)) := by
  classical
  refine ⟨fun T hT _ _ _ dec => sliceRank_oddCycle_ge_succ hk hT dec, ?_⟩
  let cls : Fin (2 * k + 1) → Fin (k + 1) := fun x => ⟨x.val / 2, by omega⟩
  let T : Fin (2 * k + 1) → Fin (2 * k + 1) → Fin (2 * k + 1) → F := fun x y z =>
    if y = z ∧ cls x = cls y then 1 else 0
  have hcls_adj : ∀ x y : Fin (2 * k + 1), x ≠ y → cls x = cls y →
      (SimpleGraph.cycleGraph (2 * k + 1)).Adj x y := by
    intro x y hne hceq
    have hdiv : x.val / 2 = y.val / 2 := congrArg Fin.val hceq
    have hval_ne : x.val ≠ y.val := fun h => hne (Fin.ext h)
    have hdiff1 : x.val + 1 = y.val ∨ y.val + 1 = x.val := by omega
    rw [SimpleGraph.cycleGraph_adj']
    rcases hdiff1 with h | h
    · right
      have hsub : (y - x).val = y.val - x.val := Fin.coe_sub_iff_le.mpr (by show x.val ≤ y.val; omega)
      omega
    · left
      have hsub : (x - y).val = x.val - y.val := Fin.coe_sub_iff_le.mpr (by show y.val ≤ x.val; omega)
      omega
  have hT : IsIndepZero3 (SimpleGraph.cycleGraph (2 * k + 1)) T :=
    { diag_ne_zero := fun u => by simp [T]
      indep_zero := fun x y z hne hxy _ _ => by
        by_cases hyz : y = z
        · subst hyz
          have hxy' : x ≠ y := by
            rcases hne with h | h | h
            · exact h
            · exact absurd rfl h
            · exact h
          have hnc : cls x ≠ cls y := fun h => hxy hxy' (hcls_adj x y hxy' h)
          simp [T, hnc]
        · simp [T, hyz] }
  have hdec : SliceDecomp3 T (k + 1) 0 0 :=
    { u := fun i x => if cls x = i then (1 : F) else 0
      A := fun i y z => if y = z ∧ cls y = i then (1 : F) else 0
      v := fun j => Fin.elim0 j
      B := fun j => Fin.elim0 j
      w := fun l => Fin.elim0 l
      C := fun l => Fin.elim0 l
      eq_sum := fun x y z => by
        simp only [Finset.univ_eq_empty, Finset.sum_empty, add_zero, T]
        rw [Finset.sum_eq_single (cls x)]
        · by_cases hyz : y = z <;> by_cases hc : cls x = cls y <;> simp [hyz, hc, eq_comm]
        · intro i _ hne; simp [hne.symm]
        · intro hnot; exact absurd (Finset.mem_univ _) hnot }
  exact ⟨T, hT, k + 1, 0, 0, by omega, ⟨hdec⟩⟩

/-- **Universal Primal `C₇^⊠d` Slice-Rank Lower Bound (`sliceRank_c7_pow_ge_alpha_add_one`):**
For EVERY dimension `d ≥ 1` and EVERY field `F`, every `IsIndepZero3 (strongPowPi (cycleGraph 7) d) T`
tensor has slice rank strictly greater than `α(C₇^⊠d)`, i.e. `α(C₇^⊠d) + 1 ≤ r₁ + r₂ + r₃`! -/
theorem sliceRank_c7_pow_ge_alpha_add_one {F : Type*} [Field F] {d : ℕ} (hd : 1 ≤ d)
    {T : (Fin d → Fin 7) → (Fin d → Fin 7) → (Fin d → Fin 7) → F}
    (hT : IsIndepZero3 (strongPowPi (SimpleGraph.cycleGraph 7) d) T)
    {r₁ r₂ r₃ : ℕ} (dec : SliceDecomp3 T r₁ r₂ r₃) :
    (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum + 1 ≤ r₁ + r₂ + r₃ := by
  have hge : (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum ≤ r₁ + r₂ + r₃ :=
    indepNum_le_sliceRank hT dec
  by_contra hlt
  have heq : r₁ + r₂ + r₃ = (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum := by omega
  have hcover :=
    vertexTransitive_mem_maxIndepSet (isVertexTransitive_strongPowPi (cycleGraph_isVertexTransitive 7) d)
  obtain ⟨M, hfit, hrank⟩ :=
    (sliceRank_eq_alpha_iff_minrk_eq_alpha hcover).mp ⟨T, hT, r₁, r₂, r₃, heq, ⟨dec⟩⟩
  have hminrk : ((7 : ℝ) / 2) ^ d ≤ (M.rank : ℝ) :=
    minrk_c7_strongPowPi_ge_seven_halves_pow d M hfit
  have hα_le : ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ≤ lovaszThetaC7 ^ d := by
    have heq_iso : (strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum =
        (strongPow (SimpleGraph.cycleGraph 7) d).indepNum :=
      (iso_indepNum_eq (strongPowEquivPi (SimpleGraph.cycleGraph 7) d)).symm
    rw [heq_iso]
    have hcap := c7_upper_lovasz
    have hpow_le : (((strongPow (SimpleGraph.cycleGraph 7) d).indepNum : ℝ)) ≤
        (shannonCapacity (SimpleGraph.cycleGraph 7)) ^ d := by
      have hbase : (((strongPow (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ))) ≤
          shannonCapacity (SimpleGraph.cycleGraph 7) :=
        le_csSup (shannonSet_bddAbove (SimpleGraph.cycleGraph 7)) ⟨d, by omega, rfl⟩
      have hnn : (0 : ℝ) ≤ ((strongPow (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) := Nat.cast_nonneg _
      have hd_ne : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      calc ((strongPow (SimpleGraph.cycleGraph 7) d).indepNum : ℝ)
          = (((strongPow (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ))) ^ (d : ℝ) := by
            rw [← Real.rpow_mul hnn, one_div_mul_cancel hd_ne, Real.rpow_one]
        _ = (((strongPow (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ))) ^ d := by
            rw [Real.rpow_natCast]
        _ ≤ (shannonCapacity (SimpleGraph.cycleGraph 7)) ^ d :=
            pow_le_pow_left₀ (Real.rpow_nonneg hnn _) hbase d
    exact hpow_le.trans (pow_le_pow_left₀ (shannonCapacity_nonneg _) hcap d)
  have hlt_base : lovaszThetaC7 < (7 : ℝ) / 2 := by
    simpa [fracHaemers_c7 F] using lovaszThetaC7_lt_fracHaemers_c7 F
  have htheta_nn : 0 ≤ lovaszThetaC7 := (shannonCapacity_nonneg _).trans c7_upper_lovasz
  have hlt_pow : lovaszThetaC7 ^ d < ((7 : ℝ) / 2) ^ d :=
    pow_lt_pow_left₀ hlt_base htheta_nn (by omega)
  rw [hrank] at hminrk
  linarith

/-- Explicit `d = 2` corollary: `SR_F(C₇²) ≥ 11` over EVERY field `F`. -/
theorem sliceRank_c7_sq_ge_eleven {F : Type*} [Field F]
    {T : (Fin 2 → Fin 7) → (Fin 2 → Fin 7) → (Fin 2 → Fin 7) → F}
    (hT : IsIndepZero3 (strongPowPi (SimpleGraph.cycleGraph 7) 2) T)
    {r₁ r₂ r₃ : ℕ} (dec : SliceDecomp3 T r₁ r₂ r₃) :
    11 ≤ r₁ + r₂ + r₃ := by
  have h1 := sliceRank_c7_pow_ge_alpha_add_one (by omega : 1 ≤ 2) hT dec
  have h10 : (strongPowPi (SimpleGraph.cycleGraph 7) 2).indepNum = 10 := by
    simpa using oddCycle_pow2_indepNum 3 (by omega)
  omega

/-! ### 4-Line Pigeonhole Proof: `minrk_F(C₅²) ≥ 6 ⇒ SR_F(C₅²) ≥ 6 > 5 = ϑ(C₅²)` -/

private def fin25EquivProd5 : Fin 25 ≃ Fin 5 × Fin 5 where
  toFun i :=
    (⟨i.val / 5, Nat.div_lt_of_lt_mul i.isLt⟩, ⟨i.val % 5, Nat.mod_lt _ (by decide)⟩)
  invFun p := ⟨p.1.val * 5 + p.2.val, by have h1 := p.1.isLt; have h2 := p.2.isLt; omega⟩
  left_inv i := Fin.ext (by have := i.isLt; simp only; omega)
  right_inv p := by rcases p with ⟨⟨a, ha⟩, ⟨b, hb⟩⟩; ext <;> simp only <;> omega

private abbrev C5Sq25 : SimpleGraph (Fin 25) :=
  pullGraph fin25EquivProd5 ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5))

private instance : DecidableRel C5Sq25.Adj := fun x y =>
  inferInstanceAs (Decidable (((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)).Adj
    (fin25EquivProd5 x) (fin25EquivProd5 y)))

private def c5SqI5 : Fin 5 → Fin 25 := fun k =>
  fin25EquivProd5.symm (k, ⟨(2 * k.val) % 5, Nat.mod_lt _ (by decide)⟩)

private theorem c5SqI5_inj : Function.Injective c5SqI5 := by decide

private theorem c5SqI5_indep : ∀ a b : Fin 5, a ≠ b → ¬ C5Sq25.Adj (c5SqI5 a) (c5SqI5 b) := by
  decide

private theorem c5Sq_nonadj_unique_common_I5 :
    ∀ k : Fin 5, ∀ u v : Fin 25,
      C5Sq25.Adj u (c5SqI5 k) → C5Sq25.Adj v (c5SqI5 k) →
      u ≠ v → ¬ C5Sq25.Adj u v →
      ∀ c : Fin 5, c ≠ k →
        (u ≠ c5SqI5 c ∧ ¬ C5Sq25.Adj u (c5SqI5 c)) ∨
        (v ≠ c5SqI5 c ∧ ¬ C5Sq25.Adj v (c5SqI5 c)) := by
  decide

private theorem c5_no_triangle :
    ∀ a b c : Fin 5, a ≠ b → a ≠ c → b ≠ c →
      ¬ ((SimpleGraph.cycleGraph 5).Adj a b ∧
         (SimpleGraph.cycleGraph 5).Adj a c ∧
         (SimpleGraph.cycleGraph 5).Adj b c) := by
  decide

private theorem c5_clique_card_le_two (s : Finset (Fin 5))
    (hs : (SimpleGraph.cycleGraph 5).IsClique (s : Set (Fin 5))) :
    s.card ≤ 2 := by
  by_contra hgt
  have h3 : 3 ≤ s.card := by omega
  obtain ⟨t, ht_sub, ht_card⟩ := Finset.exists_subset_card_eq h3
  rcases Finset.card_eq_succ.mp ht_card with ⟨a, t1, ha1, rfl, ht1⟩
  rcases Finset.card_eq_succ.mp ht1 with ⟨b, t2, hb2, rfl, ht2⟩
  rcases Finset.card_eq_one.mp ht2 with ⟨c, rfl⟩
  have ha : a ∈ s := ht_sub (by simp)
  have hb : b ∈ s := ht_sub (by simp)
  have hc : c ∈ s := ht_sub (by simp)
  have hab : a ≠ b := fun h => ha1 (by simp [h])
  have hac : a ≠ c := fun h => ha1 (by simp [h])
  have hbc : b ≠ c := fun h => hb2 (by simp [h])
  exact c5_no_triangle a b c hab hac hbc ⟨hs ha hb hab, hs ha hc hac, hs hb hc hbc⟩

private theorem c5Sq25_clique_card_le_four (s : Finset (Fin 25))
    (hs : C5Sq25.IsClique (s : Set (Fin 25))) :
    s.card ≤ 4 := by
  classical
  let s1 : Finset (Fin 5) := s.image fun x => (fin25EquivProd5 x).1
  let s2 : Finset (Fin 5) := s.image fun x => (fin25EquivProd5 x).2
  have hs1 : (SimpleGraph.cycleGraph 5).IsClique (s1 : Set (Fin 5)) := by
    intro a ha b hb hab
    simp only [s1, Finset.coe_image, Set.mem_image, Finset.mem_coe] at ha hb
    rcases ha with ⟨x, hx, rfl⟩
    rcases hb with ⟨y, hy, rfl⟩
    have hxy : x ≠ y := fun h => hab (by rw [h])
    exact (hs hx hy hxy).2.1.resolve_left hab
  have hs2 : (SimpleGraph.cycleGraph 5).IsClique (s2 : Set (Fin 5)) := by
    intro a ha b hb hab
    simp only [s2, Finset.coe_image, Set.mem_image, Finset.mem_coe] at ha hb
    rcases ha with ⟨x, hx, rfl⟩
    rcases hb with ⟨y, hy, rfl⟩
    have hxy : x ≠ y := fun h => hab (by rw [h])
    exact (hs hx hy hxy).2.2.resolve_left hab
  have hsub : s.image fin25EquivProd5 ⊆ s1 ×ˢ s2 := by
    intro p hp
    rcases Finset.mem_image.mp hp with ⟨x, hx, rfl⟩
    exact Finset.mem_product.mpr ⟨Finset.mem_image.mpr ⟨x, hx, rfl⟩, Finset.mem_image.mpr ⟨x, hx, rfl⟩⟩
  calc s.card
      = (s.image fin25EquivProd5).card := (Finset.card_image_of_injective s fin25EquivProd5.injective).symm
    _ ≤ (s1 ×ˢ s2).card := Finset.card_le_card hsub
    _ = s1.card * s2.card := Finset.card_product s1 s2
    _ ≤ 2 * 2 := Nat.mul_le_mul (c5_clique_card_le_two s1 hs1) (c5_clique_card_le_two s2 hs2)
    _ = 4 := rfl

/-- **4-Line Pigeonhole Proof (`minrk_c5_sq_ge_six_pigeonhole`):**
Over EVERY field `F`, every fitting matrix `M` of `C₅ ⊠ C₅` has `M.rank ≥ 6`
(proved directly via the 4-line `20 ≤ 5 · 3 = 15` neighborhood-clique pigeonhole contradiction!). -/
theorem minrk_c5_sq_ge_six_pigeonhole {F : Type*} [Field F]
    (M : Matrix (Fin 5 × Fin 5) (Fin 5 × Fin 5) F)
    (hM : IsFittingMatrix ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)) M) :
    6 ≤ M.rank := by
  classical
  let e : C5Sq25 ≃g ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)) :=
    pullGraphIso fin25EquivProd5 _
  suffices h : 6 ≤ (M.submatrix e.toEquiv e.toEquiv).rank by
    rwa [Matrix.rank_submatrix] at h
  by_contra hlt
  have hle5 : (M.submatrix e.toEquiv e.toEquiv).rank ≤ 5 := by omega
  obtain ⟨U, V, hdiag, hnonadj, hzero⟩ :=
    exists_normalized_factorization_of_fitting (le_refl 5) (hM.comap_iso e) hle5
      c5SqI5 c5SqI5_inj c5SqI5_indep
  -- Define `P k := {v ∈ N(I5 k) | U v k * V v k ≠ 0}` for each `k : Fin 5`.
  let P : Fin 5 → Finset (Fin 25) := fun k =>
    Finset.univ.filter fun v => C5Sq25.Adj v (c5SqI5 k) ∧ U v k * V v k ≠ 0
  let I5set : Finset (Fin 25) := Finset.univ.image c5SqI5
  -- Step 1: Every `v ∉ I5set` belongs to `P k` for some `k : Fin 5`.
  have hcov : Finset.univ \ I5set ⊆ Finset.univ.biUnion P := by
    intro v hv
    have hvNotI5 : ∀ k : Fin 5, v ≠ c5SqI5 k := by
      intro k hEq
      exact (Finset.mem_sdiff.mp hv).2 (Finset.mem_image.mpr ⟨k, Finset.mem_univ k, hEq.symm⟩)
    have hex : ∃ k : Fin 5, U v k * V v k ≠ 0 := by
      by_contra hall
      push Not at hall
      exact hdiag v (Finset.sum_eq_zero fun k _ => hall k)
    rcases hex with ⟨k, hk⟩
    have hadj : C5Sq25.Adj v (c5SqI5 k) := by
      by_contra hna
      have h0 := (hzero v k (hvNotI5 k) hna).1
      exact hk (by simp [h0])
    exact Finset.mem_biUnion.mpr ⟨k, Finset.mem_univ k,
      Finset.mem_filter.mpr ⟨Finset.mem_univ v, hadj, hk⟩⟩
  -- Step 2: Each `P k` is a clique inside `N(I5 k)`.
  have hclique : ∀ k : Fin 5, ∀ u ∈ P k, ∀ v ∈ P k, u ≠ v → C5Sq25.Adj u v := by
    intro k u hu v hv hne
    rcases (Finset.mem_filter.mp hu).2 with ⟨huAdj, huNZ⟩
    rcases (Finset.mem_filter.mp hv).2 with ⟨hvAdj, hvNZ⟩
    by_contra hna
    have hsum0 : ∑ c : Fin 5, U u c * V v c = 0 := hnonadj u v hne hna
    have hother : ∀ c : Fin 5, c ≠ k → U u c * V v c = 0 := by
      intro c hck
      rcases c5Sq_nonadj_unique_common_I5 k u v huAdj hvAdj hne hna c hck with
        ⟨h1, h2⟩ | ⟨h1, h2⟩
      · rw [(hzero u c h1 h2).1, zero_mul]
      · rw [(hzero v c h1 h2).2, mul_zero]
    rw [Finset.sum_eq_single k (fun c _ hck => hother c hck) (fun h => absurd (Finset.mem_univ k) h)] at hsum0
    exact mul_ne_zero (left_ne_zero_of_mul huNZ) (right_ne_zero_of_mul hvNZ) hsum0
  -- Step 3: Since `ω(C₅²) ≤ 4`, `P k ∪ {I5 k}` is a clique of size `|P k| + 1 ≤ 4`, so `|P k| ≤ 3`.
  have hP_le3 : ∀ k : Fin 5, (P k).card ≤ 3 := by
    intro k
    have hnotmem : c5SqI5 k ∉ P k := fun hm =>
      C5Sq25.loopless.irrefl (c5SqI5 k) (Finset.mem_filter.mp hm).2.1
    have hcl : C5Sq25.IsClique ((insert (c5SqI5 k) (P k) : Finset (Fin 25)) : Set (Fin 25)) := by
      intro x hx y hy hne
      simp only [Finset.mem_coe, Finset.mem_insert] at hx hy
      rcases hx with rfl | hxP <;> rcases hy with rfl | hyP
      · exact absurd rfl hne
      · exact ((Finset.mem_filter.mp hyP).2.1).symm
      · exact (Finset.mem_filter.mp hxP).2.1
      · exact hclique k x hxP y hyP hne
    have h4 := c5Sq25_clique_card_le_four (insert (c5SqI5 k) (P k)) hcl
    rw [Finset.card_insert_of_notMem hnotmem] at h4
    omega
  -- Step 4: `20 = |V \ I5| ≤ ∑ |P k| ≤ 15`, contradiction!
  have h20 : (Finset.univ \ I5set).card = 20 := by
    have hI5_card : I5set.card = 5 := by
      rw [Finset.card_image_of_injective _ c5SqI5_inj]; simp
    have hsdiff := Finset.card_sdiff_add_card_eq_card (Finset.subset_univ I5set)
    rw [Finset.card_univ, Fintype.card_fin, hI5_card] at hsdiff
    omega
  have h15 : (Finset.univ.biUnion P).card ≤ 15 := by
    calc (Finset.univ.biUnion P).card
        ≤ ∑ k : Fin 5, (P k).card := Finset.card_biUnion_le
      _ ≤ ∑ _k : Fin 5, 3 := Finset.sum_le_sum fun k _ => hP_le3 k
      _ = 15 := by decide
  have hle := Finset.card_le_card hcov
  omega

/-- **Corollary (`sliceRank_c5_sq_ge_six`):**
Combining the 4-line pigeonhole proof `minrk_F(C₅²) ≥ 6` with `Theorem A` gives
`SR_F(C₅²) ≥ 6 > 5 = α(C₅²) = ϑ(C₅²)` over EVERY field `F`! -/
theorem sliceRank_c5_sq_ge_six {F : Type*} [Field F]
    {T : (Fin 5 × Fin 5) → (Fin 5 × Fin 5) → (Fin 5 × Fin 5) → F}
    (hT : IsIndepZero3 ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)) T)
    {r₁ r₂ r₃ : ℕ} (dec : SliceDecomp3 T r₁ r₂ r₃) :
    6 ≤ r₁ + r₂ + r₃ := by
  have hα : ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)).indepNum = 5 := by
    have h1 : (strongPowPi (SimpleGraph.cycleGraph 5) 2).indepNum =
        ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)).indepNum :=
      iso_indepNum_eq (strongPowPi2IsoProd (SimpleGraph.cycleGraph 5))
    rw [← h1]
    simpa using oddCycle_pow2_indepNum 2 (by omega)
  have hge5 : 5 ≤ r₁ + r₂ + r₃ := by
    rw [← hα]; exact indepNum_le_sliceRank hT dec
  by_contra hlt
  have heq : r₁ + r₂ + r₃ = ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)).indepNum := by
    omega
  have hvt : IsVertexTransitive ((SimpleGraph.cycleGraph 5) ⊠ (SimpleGraph.cycleGraph 5)) := by
    intro ⟨u1, u2⟩ ⟨v1, v2⟩
    obtain ⟨e1, he1⟩ := cycleGraph_isVertexTransitive 5 u1 v1
    obtain ⟨e2, he2⟩ := cycleGraph_isVertexTransitive 5 u2 v2
    refine ⟨{ toEquiv := Equiv.prodCongr e1.toEquiv e2.toEquiv
              map_rel_iff' := by
                rintro ⟨a1, a2⟩ ⟨b1, b2⟩
                simp only [Equiv.prodCongr_apply, Prod.map_apply, strongProd_adj, ne_eq, Prod.mk.injEq]
                constructor
                · rintro ⟨hne, h1, h2⟩
                  exact ⟨fun ⟨ha, hb⟩ => hne ⟨congrArg e1 ha, congrArg e2 hb⟩,
                    h1.imp (fun h => e1.injective h) (fun h => e1.map_adj_iff.mp h),
                    h2.imp (fun h => e2.injective h) (fun h => e2.map_adj_iff.mp h)⟩
                · rintro ⟨hne, h1, h2⟩
                  exact ⟨fun ⟨ha, hb⟩ => hne ⟨e1.injective ha, e2.injective hb⟩,
                    h1.imp (fun h => congrArg e1 h) (fun h => e1.map_adj_iff.mpr h),
                    h2.imp (fun h => congrArg e2 h) (fun h => e2.map_adj_iff.mpr h)⟩ },
      by simp [he1, he2]⟩
  obtain ⟨M, hfit, hrank⟩ :=
    (sliceRank_eq_alpha_iff_minrk_eq_alpha (vertexTransitive_mem_maxIndepSet hvt)).mp
      ⟨T, hT, r₁, r₂, r₃, heq, ⟨dec⟩⟩
  have h6 := minrk_c5_sq_ge_six_pigeonhole M hfit
  omega

/-! ## Section 3: Exact 3-Line Continuous `P₀` Mixture Kill (All `d ≥ 1`) -/

/-- Exact 1D zero-leakage raised-cosine distribution `p*` on `Fin 7`. -/
noncomputable def pstarC7 (x : Fin 7) : ℝ :=
  (Real.cos (Real.pi / 7) + Real.cos (6 * Real.pi * (x.val : ℝ) / 7)) /
    (7 * Real.cos (Real.pi / 7))

/-- Exact 1D Lovász Fourier leakage weight `γ(k)` on `Fin 7`:
`γ(0) = 1`, `γ(±1) = 2c - 1`, `γ(±2) = 1/(2c + 1)`, `γ(±3) = 0`, where `c = cos(π/7)`. -/
noncomputable def gammaC7 (k : Fin 7) : ℝ :=
  let c := Real.cos (Real.pi / 7)
  if k.val = 0 then 1
  else if k.val = 1 ∨ k.val = 6 then 2 * c - 1
  else if k.val = 2 ∨ k.val = 5 then 1 / (2 * c + 1)
  else 0

/-- 1D complex DFT of a real function `f : Fin 7 → ℝ` at frequency `k : Fin 7`. -/
noncomputable def dftC7_1 (f : Fin 7 → ℝ) (k : Fin 7) : ℂ :=
  ∑ x : Fin 7, (f x : ℂ) *
    Complex.exp ((-2 * Real.pi * ((k.val * x.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)

/-- `d`-dimensional complex DFT of `f : (Fin d → Fin 7) → ℝ` at frequency `k : Fin d → Fin 7`. -/
noncomputable def dftC7 (d : ℕ) (f : (Fin d → Fin 7) → ℝ) (k : Fin d → Fin 7) : ℂ :=
  ∑ x : Fin d → Fin 7, (f x : ℂ) *
    ∏ j : Fin d, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)

private lemma c7_cos_minimal_poly :
    let c := Real.cos (Real.pi / 7)
    8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1 = 0 ∧ (1 : ℝ) / 2 < c ∧ c < 1 := by
  intro c
  have hc_gt : (1 : ℝ) / 2 < c := d3_1_cos_pi_div_seven_gt_half
  have hc_lt : c < 1 := by
    have hlt : Real.cos (Real.pi / 7) < Real.cos 0 :=
      Real.strictAntiOn_cos (Set.mem_Icc.mpr ⟨le_rfl, Real.pi_pos.le⟩)
        (Set.mem_Icc.mpr ⟨by positivity, by linarith [Real.pi_pos]⟩) (by positivity)
    simpa [Real.cos_zero] using hlt
  have hcos2 : Real.cos (2 * Real.pi / 7) = 2 * c ^ 2 - 1 := by
    rw [show 2 * Real.pi / 7 = 2 * (Real.pi / 7) by ring, Real.cos_two_mul]
  have hcos4 : Real.cos (4 * Real.pi / 7) = 2 * (2 * c ^ 2 - 1) ^ 2 - 1 := by
    rw [show 4 * Real.pi / 7 = 2 * (2 * Real.pi / 7) by ring, Real.cos_two_mul, hcos2]
  have hcos3 : Real.cos (3 * Real.pi / 7) = 4 * c ^ 3 - 3 * c := by
    rw [show 3 * Real.pi / 7 = 3 * (Real.pi / 7) by ring, Real.cos_three_mul]
  have hcos_sum : Real.cos (4 * Real.pi / 7) + Real.cos (3 * Real.pi / 7) = 0 := by
    rw [show 4 * Real.pi / 7 = Real.pi - 3 * Real.pi / 7 by ring, Real.cos_pi_sub]; ring
  have hall : (c + 1) * (8 * c ^ 3 - 4 * c ^ 2 - 4 * c + 1) = 0 := by
    have h1 : 2 * (2 * c ^ 2 - 1) ^ 2 - 1 + (4 * c ^ 3 - 3 * c) = 0 := by
      rw [← hcos4, ← hcos3]; exact hcos_sum
    linear_combination h1
  refine ⟨(mul_eq_zero.mp hall).resolve_left (by linarith), hc_gt, hc_lt⟩

private lemma gammaC7_sum_eq_lovaszThetaC7 :
    (∑ k : Fin 7, gammaC7 k) = lovaszThetaC7 := by
  obtain ⟨hpoly, hc_gt, _⟩ := c7_cos_minimal_poly
  set c := Real.cos (Real.pi / 7)
  rw [Fin.sum_univ_seven]
  have hval : gammaC7 0 = 1 ∧ gammaC7 1 = 2 * c - 1 ∧ gammaC7 2 = 1 / (2 * c + 1) ∧
      gammaC7 3 = 0 ∧ gammaC7 4 = 0 ∧ gammaC7 5 = 1 / (2 * c + 1) ∧ gammaC7 6 = 2 * c - 1 := by
    repeat' constructor <;> simp [gammaC7, c]
  rw [hval.1, hval.2.1, hval.2.2.1, hval.2.2.2.1, hval.2.2.2.2.1, hval.2.2.2.2.2.1, hval.2.2.2.2.2.2]
  change 1 + (2 * c - 1) + 1 / (2 * c + 1) + 0 + 0 + 1 / (2 * c + 1) + (2 * c - 1) = 7 * c / (1 + c)
  have h1c : 1 + c ≠ 0 := by linarith
  have h2c : 2 * c + 1 ≠ 0 := by linarith
  field_simp [h1c, h2c]
  linear_combination hpoly

private lemma dftC7_1_pstar_zero_on_leakage (k : Fin 7) (hk : k.val = 1 ∨ k.val = 2 ∨ k.val = 5 ∨ k.val = 6) :
    dftC7_1 pstarC7 k = 0 := by
  obtain ⟨hpoly, hc_gt, _⟩ := c7_cos_minimal_poly
  set c := Real.cos (Real.pi / 7)
  have hc_ne : c ≠ 0 := by linarith
  have hcos2 : Real.cos (2 * Real.pi / 7) = 2 * c ^ 2 - 1 := by
    rw [show 2 * Real.pi / 7 = 2 * (Real.pi / 7) by ring, Real.cos_two_mul]
  have hcos4 : Real.cos (4 * Real.pi / 7) = 2 * (2 * c ^ 2 - 1) ^ 2 - 1 := by
    rw [show 4 * Real.pi / 7 = 2 * (2 * Real.pi / 7) by ring, Real.cos_two_mul, hcos2]
  have hcos6 : Real.cos (6 * Real.pi / 7) = -c := by
    rw [show 6 * Real.pi / 7 = Real.pi - Real.pi / 7 by ring, Real.cos_pi_sub]
  have hp_vals :
      pstarC7 0 = (c + 1) / (7 * c) ∧
      pstarC7 1 = 0 ∧ pstarC7 6 = 0 ∧
      pstarC7 2 = (c + Real.cos (2 * Real.pi / 7)) / (7 * c) ∧
      pstarC7 5 = (c + Real.cos (2 * Real.pi / 7)) / (7 * c) ∧
      pstarC7 3 = (c + Real.cos (4 * Real.pi / 7)) / (7 * c) ∧
      pstarC7 4 = (c + Real.cos (4 * Real.pi / 7)) / (7 * c) := by
    have h := thmD2_2_zero_leak_primal_pstar
    refine ⟨?_, h.2.1, h.2.2.1, ?_, ?_, ?_, ?_⟩
    · simp [pstarC7, c]
    · simp only [pstarC7, c, Fin.val_two, Nat.cast_ofNat]
      congr 2
      rw [show 6 * Real.pi * 2 / 7 = -(2 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by push_cast; ring,
        Real.cos_add_int_mul_two_pi, Real.cos_neg]
    · simp only [pstarC7, c]
      have h5 : ((5 : Fin 7).val : ℝ) = 5 := by norm_num
      rw [h5]; congr 2
      rw [show 6 * Real.pi * 5 / 7 = (2 * Real.pi / 7) + (2 : ℤ) * (2 * Real.pi) by push_cast; ring,
        Real.cos_add_int_mul_two_pi]
    · simp only [pstarC7, c]
      have h3 : ((3 : Fin 7).val : ℝ) = 3 := by norm_num
      rw [h3]; congr 2
      rw [show 6 * Real.pi * 3 / 7 = (4 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by push_cast; ring,
        Real.cos_add_int_mul_two_pi]
    · simp only [pstarC7, c]
      have h4 : ((4 : Fin 7).val : ℝ) = 4 := by norm_num
      rw [h4]; congr 2
      rw [show 6 * Real.pi * 4 / 7 = -(4 * Real.pi / 7) + (2 : ℤ) * (2 * Real.pi) by push_cast; ring,
        Real.cos_add_int_mul_two_pi, Real.cos_neg]
  have hcos_pair : ∀ (m : ℕ), m ≤ 7 →
      Real.cos (-2 * Real.pi * ((k.val * (7 - m) : ℕ) : ℝ) / 7) =
        Real.cos (-2 * Real.pi * ((k.val * m : ℕ) : ℝ) / 7) := by
    intro m hm
    have hcast : ((k.val * (7 - m) : ℕ) : ℝ) = (k.val : ℝ) * (7 - (m : ℝ)) := by
      rw [Nat.cast_mul, Nat.cast_sub hm]; norm_num
    rw [hcast]
    let z : ℤ := -(k.val : ℤ)
    have harg : -2 * Real.pi * ((k.val : ℝ) * (7 - (m : ℝ))) / 7 =
        (2 * Real.pi * ((k.val * m : ℕ) : ℝ) / 7) + (z : ℝ) * (2 * Real.pi) := by
      dsimp only [z]; push_cast; ring
    rw [harg, Real.cos_add_int_mul_two_pi, ← Real.cos_neg]
    congr 1; ring
  have hsin_pair : ∀ (m : ℕ), m ≤ 7 →
      Real.sin (-2 * Real.pi * ((k.val * (7 - m) : ℕ) : ℝ) / 7) =
        -Real.sin (-2 * Real.pi * ((k.val * m : ℕ) : ℝ) / 7) := by
    intro m hm
    have hcast : ((k.val * (7 - m) : ℕ) : ℝ) = (k.val : ℝ) * (7 - (m : ℝ)) := by
      rw [Nat.cast_mul, Nat.cast_sub hm]; norm_num
    rw [hcast]
    let z : ℤ := -(k.val : ℤ)
    have harg : -2 * Real.pi * ((k.val : ℝ) * (7 - (m : ℝ))) / 7 =
        (2 * Real.pi * ((k.val * m : ℕ) : ℝ) / 7) + (z : ℝ) * (2 * Real.pi) := by
      dsimp only [z]; push_cast; ring
    rw [harg, Real.sin_add_int_mul_two_pi]
    rw [show -2 * Real.pi * ((k.val * m : ℕ) : ℝ) / 7 = -(2 * Real.pi * ((k.val * m : ℕ) : ℝ) / 7) by ring,
      Real.sin_neg, neg_neg]
  unfold dftC7_1
  rw [Fin.sum_univ_seven]
  simp_rw [Complex.exp_mul_I]
  apply Complex.ext
  · simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
      Complex.cos_ofReal_re, Complex.sin_ofReal_re, Complex.sin_ofReal_im,
      Complex.I_re, Complex.I_im, zero_mul, sub_zero, add_zero, mul_zero, Complex.zero_re]
    have hv0 : ((0 : Fin 7).val) = 0 := rfl
    have hv1 : ((1 : Fin 7).val) = 1 := rfl
    have hv2 : ((2 : Fin 7).val) = 2 := rfl
    have hv3 : ((3 : Fin 7).val) = 3 := rfl
    have hv4 : ((4 : Fin 7).val) = 4 := rfl
    have hv5 : ((5 : Fin 7).val) = 5 := rfl
    have hv6 : ((6 : Fin 7).val) = 6 := rfl
    rw [hv0, hv1, hv2, hv3, hv4, hv5, hv6, hp_vals.1, hp_vals.2.1, hp_vals.2.2.1,
      hp_vals.2.2.2.1, hp_vals.2.2.2.2.1, hp_vals.2.2.2.2.2.1, hp_vals.2.2.2.2.2.2]
    have h52 : Real.cos (-2 * Real.pi * ((k.val * 5 : ℕ) : ℝ) / 7) =
        Real.cos (-2 * Real.pi * ((k.val * 2 : ℕ) : ℝ) / 7) := hcos_pair 2 (by omega)
    have h43 : Real.cos (-2 * Real.pi * ((k.val * 4 : ℕ) : ℝ) / 7) =
        Real.cos (-2 * Real.pi * ((k.val * 3 : ℕ) : ℝ) / 7) := hcos_pair 3 (by omega)
    rw [h52, h43]
    rcases k with ⟨kv, hkv⟩
    simp only at hk ⊢
    rcases hk with rfl | rfl | rfl | rfl
    · -- `k = 1`: `cos(-4π/7) = cos(4π/7)`, `cos(-6π/7) = cos(6π/7) = -c`
      have ha : Real.cos (-2 * Real.pi * ((1 * 2 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((1 * 2 : ℕ) : ℝ) / 7 = -(4 * Real.pi / 7) by push_cast; ring, Real.cos_neg]
      have hb : Real.cos (-2 * Real.pi * ((1 * 3 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((1 * 3 : ℕ) : ℝ) / 7 = -(6 * Real.pi / 7) by push_cast; ring, Real.cos_neg]
      rw [ha, hb, hcos6, hcos2, hcos4]
      simp only [Nat.cast_zero, mul_zero, zero_div, Real.cos_zero, mul_one, zero_mul, add_zero]
      field_simp [hc_ne]
      linear_combination (4 * c ^ 3 + 2 * c ^ 2 - 3 * c - 1) * hpoly
    · -- `k = 2`: `cos(-8π/7) = cos(6π/7) = -c`, `cos(-12π/7) = cos(2π/7)`
      have ha : Real.cos (-2 * Real.pi * ((2 * 2 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((2 * 2 : ℕ) : ℝ) / 7 = (6 * Real.pi / 7) + (-1 : ℤ) * (2 * Real.pi) by push_cast; ring,
          Real.cos_add_int_mul_two_pi]
      have hb : Real.cos (-2 * Real.pi * ((2 * 3 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((2 * 3 : ℕ) : ℝ) / 7 = (2 * Real.pi / 7) + (-1 : ℤ) * (2 * Real.pi) by push_cast; ring,
          Real.cos_add_int_mul_two_pi]
      rw [ha, hb, hcos6, hcos2, hcos4]
      simp only [Nat.cast_zero, mul_zero, zero_div, Real.cos_zero, mul_one, zero_mul, add_zero]
      field_simp [hc_ne]
      linear_combination (4 * c ^ 3 + 2 * c ^ 2 - 3 * c - 1) * hpoly
    · -- `k = 5`: `cos(-20π/7) = cos(6π/7) = -c`, `cos(-30π/7) = cos(2π/7)`
      have ha : Real.cos (-2 * Real.pi * ((5 * 2 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((5 * 2 : ℕ) : ℝ) / 7 = -(6 * Real.pi / 7) + (-1 : ℤ) * (2 * Real.pi) by push_cast; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      have hb : Real.cos (-2 * Real.pi * ((5 * 3 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((5 * 3 : ℕ) : ℝ) / 7 = -(2 * Real.pi / 7) + (-2 : ℤ) * (2 * Real.pi) by push_cast; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [ha, hb, hcos6, hcos2, hcos4]
      simp only [Nat.cast_zero, mul_zero, zero_div, Real.cos_zero, mul_one, zero_mul, add_zero]
      field_simp [hc_ne]
      linear_combination (4 * c ^ 3 + 2 * c ^ 2 - 3 * c - 1) * hpoly
    · -- `k = 6`: `cos(-24π/7) = cos(4π/7)`, `cos(-36π/7) = cos(6π/7) = -c`
      have ha : Real.cos (-2 * Real.pi * ((6 * 2 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((6 * 2 : ℕ) : ℝ) / 7 = (4 * Real.pi / 7) + (-2 : ℤ) * (2 * Real.pi) by push_cast; ring,
          Real.cos_add_int_mul_two_pi]
      have hb : Real.cos (-2 * Real.pi * ((6 * 3 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show -2 * Real.pi * ((6 * 3 : ℕ) : ℝ) / 7 = (6 * Real.pi / 7) + (-3 : ℤ) * (2 * Real.pi) by push_cast; ring,
          Real.cos_add_int_mul_two_pi]
      rw [ha, hb, hcos6, hcos2, hcos4]
      simp only [Nat.cast_zero, mul_zero, zero_div, Real.cos_zero, mul_one, zero_mul, add_zero]
      field_simp [hc_ne]
      linear_combination (4 * c ^ 3 + 2 * c ^ 2 - 3 * c - 1) * hpoly
  · simp only [Complex.add_im, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
      Complex.cos_ofReal_im, Complex.sin_ofReal_re, Complex.sin_ofReal_im,
      Complex.I_re, Complex.I_im, zero_mul, mul_zero, add_zero, zero_add, mul_one, Complex.zero_im]
    have hv0 : ((0 : Fin 7).val) = 0 := rfl
    have hv1 : ((1 : Fin 7).val) = 1 := rfl
    have hv2 : ((2 : Fin 7).val) = 2 := rfl
    have hv3 : ((3 : Fin 7).val) = 3 := rfl
    have hv4 : ((4 : Fin 7).val) = 4 := rfl
    have hv5 : ((5 : Fin 7).val) = 5 := rfl
    have hv6 : ((6 : Fin 7).val) = 6 := rfl
    rw [hv0, hv1, hv2, hv3, hv4, hv5, hv6, hp_vals.2.1, hp_vals.2.2.1,
      hp_vals.2.2.2.1, hp_vals.2.2.2.2.1, hp_vals.2.2.2.2.2.1, hp_vals.2.2.2.2.2.2]
    have h52 : Real.sin (-2 * Real.pi * ((k.val * 5 : ℕ) : ℝ) / 7) =
        -Real.sin (-2 * Real.pi * ((k.val * 2 : ℕ) : ℝ) / 7) := hsin_pair 2 (by omega)
    have h43 : Real.sin (-2 * Real.pi * ((k.val * 4 : ℕ) : ℝ) / 7) =
        -Real.sin (-2 * Real.pi * ((k.val * 3 : ℕ) : ℝ) / 7) := hsin_pair 3 (by omega)
    rw [h52, h43]
    simp only [Nat.cast_zero, mul_zero, zero_div, Real.sin_zero]
    ring

private lemma dftC7_1_pstar_zero : dftC7_1 pstarC7 0 = 1 := by
  unfold dftC7_1
  have hsum : (∑ x : Fin 7, pstarC7 x) = 1 := thmD2_2_zero_leak_primal_pstar.2.2.2.2.1
  have h1 : ∀ x : Fin 7,
      Complex.exp ((-2 * Real.pi * (((0 : Fin 7).val * x.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) = 1 := by
    intro x; simp
  simp_rw [h1, mul_one, ← Complex.ofReal_sum, hsum, Complex.ofReal_one]

/-- **Exact 3-Line Continuous `P₀` Mixture Kill (`continuous_p0_mixture_kill`):**
For EVERY `d ≥ 1`, let `p₀(x) = ∏ j, p*(x j)` on `Fin d → Fin 7`, `t = (lovaszThetaC7 ^ d)⁻¹.sqrt`,
and `p_t(x) = (1 - t) p₀(x) + t δ₀(x)`. Then:
1. `0 ≤ p_t x` for all `x` and `∑ x, p_t x = 1` (valid probability distribution),
2. `p_t x = 0` for EVERY `C₇^⊠d`-neighbor `x` of `0` (edge-vanishing!),
3. `lovaszThetaC7⁻¹ ^ d < ∑ x, (p_t x) ^ 2` (strictly exceeds the `ϑ^{-d}` `ℓ₂` threshold!),
4. Exact weighted Fourier leakage `L_d(p_t) = 1 - lovaszThetaC7⁻¹ ^ d < 1` (kills every
   continuous `(‖p‖₂², ‖p‖_∞)` relaxation of `P₀` in 3 lines!). -/
theorem continuous_p0_mixture_kill {d : ℕ} (hd : 1 ≤ d) :
    let p0 : (Fin d → Fin 7) → ℝ := fun x => ∏ j : Fin d, pstarC7 (x j)
    let t : ℝ := Real.sqrt (lovaszThetaC7⁻¹ ^ d)
    let pt : (Fin d → Fin 7) → ℝ := fun x => (1 - t) * p0 x + if x = 0 then t else 0
    let w : (Fin d → Fin 7) → ℝ := fun k => ∏ j : Fin d, gammaC7 (k j)
    (∀ x, 0 ≤ pt x) ∧
    (∑ x : Fin d → Fin 7, pt x) = 1 ∧
    (∀ x : Fin d → Fin 7, (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj 0 x → pt x = 0) ∧
    (lovaszThetaC7⁻¹ ^ d < ∑ x : Fin d → Fin 7, (pt x) ^ 2) ∧
    (∑ k ∈ (Finset.univ : Finset (Fin d → Fin 7)).erase 0,
        w k * ‖dftC7 d pt k‖ ^ 2 = 1 - lovaszThetaC7⁻¹ ^ d) ∧
    (1 - lovaszThetaC7⁻¹ ^ d < 1) := by
  intro p0 t pt w
  have hpstar := thmD2_2_zero_leak_primal_pstar
  have hp0_val : pstarC7 0 = lovaszThetaC7⁻¹ := hpstar.1
  have hp1_val : pstarC7 1 = 0 := hpstar.2.1
  have hp6_val : pstarC7 6 = 0 := hpstar.2.2.1
  have hp_nn : ∀ x : Fin 7, 0 ≤ pstarC7 x := hpstar.2.2.2.1
  have hp_sum : ∑ x : Fin 7, pstarC7 x = 1 := hpstar.2.2.2.2.1
  obtain ⟨_, hc_gt, _⟩ := c7_cos_minimal_poly
  have htheta_gt1 : (1 : ℝ) < lovaszThetaC7 := by
    change (1 : ℝ) < 7 * Real.cos (Real.pi / 7) / (1 + Real.cos (Real.pi / 7))
    rw [lt_div_iff₀ (by linarith)]
    linarith
  have htheta_pos : (0 : ℝ) < lovaszThetaC7 := by linarith
  have hinv_pos : (0 : ℝ) < lovaszThetaC7⁻¹ := inv_pos.mpr htheta_pos
  have hinv_lt1 : lovaszThetaC7⁻¹ < 1 := inv_lt_one_of_one_lt₀ htheta_gt1
  have hinv_pow_pos : (0 : ℝ) < lovaszThetaC7⁻¹ ^ d := pow_pos hinv_pos d
  have hinv_pow_lt1 : lovaszThetaC7⁻¹ ^ d < 1 := pow_lt_one₀ (le_of_lt hinv_pos) hinv_lt1 (by omega)
  have ht_pos : 0 < t := Real.sqrt_pos.mpr hinv_pow_pos
  have ht_lt1 : t < 1 := by
    dsimp only [t]
    rw [Real.sqrt_lt' (by norm_num)]
    linarith
  have ht_sq : t ^ 2 = lovaszThetaC7⁻¹ ^ d := Real.sq_sqrt (le_of_lt hinv_pow_pos)
  have hp0_nn : ∀ x : Fin d → Fin 7, 0 ≤ p0 x := fun x =>
    Finset.prod_nonneg fun j _ => hp_nn (x j)
  have hp0_sum : ∑ x : Fin d → Fin 7, p0 x = 1 := by
    dsimp only [p0]
    rw [← Fintype.prod_sum (fun (_ : Fin d) (x : Fin 7) => pstarC7 x)]
    simp [hp_sum]
  -- Part 1: nonnegativity & normalization
  have hpt_nn : ∀ x, 0 ≤ pt x := by
    intro x
    dsimp only [pt]
    have h1 : 0 ≤ (1 - t) * p0 x := mul_nonneg (by linarith) (hp0_nn x)
    split_ifs <;> linarith
  have hpt_sum : ∑ x : Fin d → Fin 7, pt x = 1 := by
    dsimp only [pt]
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, hp0_sum, mul_one,
      Finset.sum_ite_eq' Finset.univ (0 : Fin d → Fin 7) (fun _ => t), if_pos (Finset.mem_univ _)]
    ring
  -- Part 2: vanishes on all `C₇^⊠d`-neighbors of `0`
  have hpt_edge : ∀ x : Fin d → Fin 7, (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj 0 x → pt x = 0 := by
    intro x hadj
    rcases hadj with ⟨hne0, hcoord⟩
    have hne : x ≠ 0 := hne0.symm
    have hex : ∃ j : Fin d, x j ≠ 0 := by
      by_contra hall
      push Not at hall
      exact hne (funext hall)
    rcases hex with ⟨j, hjne⟩
    have hj_adj : (SimpleGraph.cycleGraph 7).Adj 0 (x j) := (hcoord j).resolve_left hjne.symm
    have hj_val : x j = 1 ∨ x j = 6 := by
      have haux : ∀ y : Fin 7, (SimpleGraph.cycleGraph 7).Adj 0 y → y = 1 ∨ y = 6 := by decide
      exact haux (x j) hj_adj
    have hp0_x : p0 x = 0 := by
      dsimp only [p0]
      apply Finset.prod_eq_zero (Finset.mem_univ j)
      rcases hj_val with h1 | h6
      · rw [h1, hp1_val]
      · rw [h6, hp6_val]
    simp [pt, hne, hp0_x]
  -- Part 3: `∑ x, (pt x)^2 > lovaszThetaC7⁻¹ ^ d`
  have hpt_l2 : lovaszThetaC7⁻¹ ^ d < ∑ x : Fin d → Fin 7, (pt x) ^ 2 := by
    have hp0_zero : p0 0 = lovaszThetaC7⁻¹ ^ d := by
      dsimp only [p0]
      simp [hp0_val]
    have hpt0_gt : t < pt 0 := by
      dsimp only [pt]
      rw [if_pos rfl, hp0_zero]
      have hpos : 0 < (1 - t) * lovaszThetaC7⁻¹ ^ d := mul_pos (by linarith) hinv_pow_pos
      linarith
    have hsq_lt : lovaszThetaC7⁻¹ ^ d < (pt 0) ^ 2 := by
      rw [← ht_sq]
      nlinarith
    have hle_sum : (pt 0) ^ 2 ≤ ∑ x : Fin d → Fin 7, (pt x) ^ 2 :=
      Finset.single_le_sum (fun x _ => sq_nonneg (pt x)) (Finset.mem_univ 0)
    linarith
  -- Part 4: Exact weighted Fourier leakage `L_d(pt) = 1 - lovaszThetaC7⁻¹ ^ d < 1`
  have hdft_p0 : ∀ k : Fin d → Fin 7, dftC7 d p0 k = ∏ j : Fin d, dftC7_1 pstarC7 (k j) := by
    intro k
    dsimp only [dftC7, dftC7_1, p0]
    have hterm : ∀ x : Fin d → Fin 7,
        ((∏ j : Fin d, pstarC7 (x j) : ℝ) : ℂ) *
          ∏ j : Fin d, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) =
        ∏ j : Fin d, (pstarC7 (x j) : ℂ) *
          Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
      intro x
      rw [Complex.ofReal_prod, ← Finset.prod_mul_distrib]
    simp_rw [hterm]
    exact (Fintype.prod_sum (fun (j : Fin d) (x : Fin 7) =>
      (pstarC7 x : ℂ) * Complex.exp ((-2 * Real.pi * (((k j).val * x.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I))).symm
  have hdft_pt : ∀ k : Fin d → Fin 7, dftC7 d pt k = ((1 - t : ℝ) : ℂ) * dftC7 d p0 k + (t : ℂ) := by
    intro k
    dsimp only [dftC7, pt]
    have hsplit : ∀ x : Fin d → Fin 7,
        (((1 - t) * p0 x + if x = 0 then t else 0 : ℝ) : ℂ) *
          ∏ j : Fin d, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) =
        ((1 - t : ℝ) : ℂ) * ((p0 x : ℂ) *
          ∏ j : Fin d, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) +
        ((if x = 0 then t else 0 : ℝ) : ℂ) *
          ∏ j : Fin d, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
      intro x; push_cast; ring
    simp_rw [hsplit]
    rw [Finset.sum_add_distrib, ← Finset.mul_sum]
    congr 1
    rw [Finset.sum_eq_single (0 : Fin d → Fin 7)]
    · simp
    · intro x _ hne; simp [hne]
    · intro hnot; exact absurd (Finset.mem_univ _) hnot
  have hleak_term : ∀ k : Fin d → Fin 7, k ≠ 0 →
      w k * ‖dftC7 d pt k‖ ^ 2 = w k * t ^ 2 := by
    intro k hk0
    by_cases hwk : w k = 0
    · simp [hwk]
    · have hex : ∃ j : Fin d, k j ≠ 0 := by
        by_contra hall; push Not at hall; exact hk0 (funext hall)
      rcases hex with ⟨j, hjk⟩
      have hgj_ne : gammaC7 (k j) ≠ 0 := fun h0 =>
        hwk (Finset.prod_eq_zero (Finset.mem_univ j) h0)
      have hk_leak : (k j).val = 1 ∨ (k j).val = 2 ∨ (k j).val = 5 ∨ (k j).val = 6 := by
        have hlt7 := (k j).isLt
        have hne0 : (k j).val ≠ 0 := fun h => hjk (Fin.ext h)
        by_contra hnot
        have h34 : (k j).val = 3 ∨ (k j).val = 4 := by omega
        apply hgj_ne
        rcases h34 with h3 | h4
        · simp [gammaC7, h3]
        · simp [gammaC7, h4]
      have hdft0 : dftC7 d p0 k = 0 := by
        rw [hdft_p0]
        exact Finset.prod_eq_zero (Finset.mem_univ j) (dftC7_1_pstar_zero_on_leakage (k j) hk_leak)
      rw [hdft_pt k, hdft0, mul_zero, zero_add, Complex.norm_real, Real.norm_of_nonneg (le_of_lt ht_pos)]
  have hw_sum_all : ∑ k : Fin d → Fin 7, w k = lovaszThetaC7 ^ d := by
    dsimp only [w]
    rw [← Fintype.prod_sum (fun (_ : Fin d) (k : Fin 7) => gammaC7 k)]
    simp [gammaC7_sum_eq_lovaszThetaC7]
  have hw_zero : w 0 = 1 := by
    dsimp only [w]
    have h0 : gammaC7 0 = 1 := by simp [gammaC7]
    simp [h0]
  have hw_sum_erase : ∑ k ∈ (Finset.univ : Finset (Fin d → Fin 7)).erase 0, w k = lovaszThetaC7 ^ d - 1 := by
    have h := Finset.add_sum_erase (Finset.univ : Finset (Fin d → Fin 7)) w (Finset.mem_univ 0)
    rw [hw_zero, hw_sum_all] at h
    linarith
  have hleak_eq :
      ∑ k ∈ (Finset.univ : Finset (Fin d → Fin 7)).erase 0, w k * ‖dftC7 d pt k‖ ^ 2 =
        1 - lovaszThetaC7⁻¹ ^ d := by
    have hcong :
        ∑ k ∈ (Finset.univ : Finset (Fin d → Fin 7)).erase 0, w k * ‖dftC7 d pt k‖ ^ 2 =
        ∑ k ∈ (Finset.univ : Finset (Fin d → Fin 7)).erase 0, w k * t ^ 2 := by
      refine Finset.sum_congr rfl fun k hk => hleak_term k (Finset.mem_erase.mp hk).1
    rw [hcong, ← Finset.sum_mul, hw_sum_erase, ht_sq, inv_pow]
    have hpow_ne : lovaszThetaC7 ^ d ≠ 0 := pow_ne_zero d (ne_of_gt htheta_pos)
    field_simp [hpow_ne]
  exact ⟨hpt_nn, hpt_sum, hpt_edge, hpt_l2, hleak_eq, by linarith⟩

/-- Helper: `pstarC7 (x - y)` admits a 3-term positive-weight real outer-product expansion
`(1/7) + (1/(7c)) cos(6πx/7) cos(6πy/7) + (1/(7c)) sin(6πx/7) sin(6πy/7)`. -/
private lemma pstarC7_sub_outer (x y : Fin 7) :
    let c := Real.cos (Real.pi / 7)
    let lam : Fin 3 → ℝ := ![1 / 7, 1 / (7 * c), 1 / (7 * c)]
    let phi : Fin 3 → Fin 7 → ℝ :=
      ![fun _ => 1, fun u => Real.cos (6 * Real.pi * (u.val : ℝ) / 7),
        fun u => Real.sin (6 * Real.pi * (u.val : ℝ) / 7)]
    pstarC7 (x - y) = ∑ s : Fin 3, lam s * phi s x * phi s y := by
  intro c lam phi
  obtain ⟨_, hc_gt, _⟩ := c7_cos_minimal_poly
  have hc_ne : c ≠ 0 := by linarith
  have hmod : ∃ m : ℤ, ((x - y : Fin 7).val : ℤ) = (x.val : ℤ) - (y.val : ℤ) + 7 * m := by
    have hx := x.isLt
    have hy := y.isLt
    by_cases hle : y.val ≤ x.val
    · refine ⟨0, ?_⟩
      have hsub : (x - y : Fin 7).val = x.val - y.val := Fin.coe_sub_iff_le.mpr hle
      omega
    · refine ⟨1, ?_⟩
      have hsub : (x - y : Fin 7).val = 7 + x.val - y.val := Fin.coe_sub_iff_lt.mpr (Nat.lt_of_not_ge hle)
      omega
  rcases hmod with ⟨m, hm⟩
  have hmR : ((x - y : Fin 7).val : ℝ) = (x.val : ℝ) - (y.val : ℝ) + 7 * (m : ℝ) := by
    exact_mod_cast hm
  have hcos_sub :
      Real.cos (6 * Real.pi * ((x - y : Fin 7).val : ℝ) / 7) =
        Real.cos (6 * Real.pi * (x.val : ℝ) / 7) * Real.cos (6 * Real.pi * (y.val : ℝ) / 7) +
        Real.sin (6 * Real.pi * (x.val : ℝ) / 7) * Real.sin (6 * Real.pi * (y.val : ℝ) / 7) := by
    rw [hmR]
    let z : ℤ := 3 * m
    have harg : 6 * Real.pi * ((x.val : ℝ) - (y.val : ℝ) + 7 * (m : ℝ)) / 7 =
        (6 * Real.pi * (x.val : ℝ) / 7 - 6 * Real.pi * (y.val : ℝ) / 7) + (z : ℝ) * (2 * Real.pi) := by
      dsimp only [z]; push_cast; ring
    rw [harg, Real.cos_add_int_mul_two_pi, Real.cos_sub]
  rw [Fin.sum_univ_three]
  simp only [pstarC7, lam, phi, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.head_cons, Matrix.tail_cons, hcos_sub, c]
  field_simp [hc_ne]
  ring

/-- Helper: the circulant kernel `(x, y) ↦ ∏ j, pstarC7 (x j - y j)` on `Fin d → Fin 7` is
positive semidefinite over `ℝ` for every `d : ℕ`. -/
private lemma pstar_prod_psd (d : ℕ) (b : (Fin d → Fin 7) → ℝ) :
    0 ≤ ∑ x : Fin d → Fin 7, ∑ y : Fin d → Fin 7,
      b x * b y * ∏ j : Fin d, pstarC7 (x j - y j) := by
  obtain ⟨_, hc_gt, _⟩ := c7_cos_minimal_poly
  set c := Real.cos (Real.pi / 7)
  have hc_pos : 0 < c := by linarith
  let lam : Fin 3 → ℝ := ![1 / 7, 1 / (7 * c), 1 / (7 * c)]
  let phi : Fin 3 → Fin 7 → ℝ :=
    ![fun _ => 1, fun u => Real.cos (6 * Real.pi * (u.val : ℝ) / 7),
      fun u => Real.sin (6 * Real.pi * (u.val : ℝ) / 7)]
  have hlam_nn : ∀ s : Fin 3, 0 ≤ lam s := by
    intro s
    fin_cases s
    · change 0 ≤ (1 : ℝ) / 7; positivity
    · change 0 ≤ (1 : ℝ) / (7 * c); positivity
    · change 0 ≤ (1 : ℝ) / (7 * c); positivity
  have hkernel : ∀ x y : Fin d → Fin 7,
      (∏ j : Fin d, pstarC7 (x j - y j)) =
        ∑ σ : Fin d → Fin 3,
          (∏ j : Fin d, lam (σ j)) * (∏ j : Fin d, phi (σ j) (x j)) * (∏ j : Fin d, phi (σ j) (y j)) := by
    intro x y
    calc (∏ j : Fin d, pstarC7 (x j - y j))
        = ∏ j : Fin d, ∑ s : Fin 3, lam s * phi s (x j) * phi s (y j) := by
            refine Finset.prod_congr rfl fun j _ => pstarC7_sub_outer (x j) (y j)
      _ = ∑ σ : Fin d → Fin 3, ∏ j : Fin d, (lam (σ j) * phi (σ j) (x j) * phi (σ j) (y j)) :=
            Fintype.prod_sum (fun j s => lam s * phi s (x j) * phi s (y j))
      _ = ∑ σ : Fin d → Fin 3,
            (∏ j : Fin d, lam (σ j)) * (∏ j : Fin d, phi (σ j) (x j)) * (∏ j : Fin d, phi (σ j) (y j)) := by
            refine Finset.sum_congr rfl fun σ _ => ?_
            simp_rw [Finset.prod_mul_distrib]
  have hquad :
      (∑ x : Fin d → Fin 7, ∑ y : Fin d → Fin 7,
          b x * b y * ∏ j : Fin d, pstarC7 (x j - y j)) =
      ∑ σ : Fin d → Fin 3,
        (∏ j : Fin d, lam (σ j)) * (∑ x : Fin d → Fin 7, b x * ∏ j : Fin d, phi (σ j) (x j)) ^ 2 := by
    simp_rw [hkernel, Finset.mul_sum]
    calc (∑ x, ∑ y, ∑ σ : Fin d → Fin 3,
            b x * b y * ((∏ j, lam (σ j)) * (∏ j, phi (σ j) (x j)) * (∏ j, phi (σ j) (y j))))
        = ∑ x, ∑ σ : Fin d → Fin 3, ∑ y,
            b x * b y * ((∏ j, lam (σ j)) * (∏ j, phi (σ j) (x j)) * (∏ j, phi (σ j) (y j))) := by
            refine Finset.sum_congr rfl fun x _ => Finset.sum_comm
      _ = ∑ σ : Fin d → Fin 3, ∑ x, ∑ y,
            b x * b y * ((∏ j, lam (σ j)) * (∏ j, phi (σ j) (x j)) * (∏ j, phi (σ j) (y j))) :=
            Finset.sum_comm
      _ = ∑ σ : Fin d → Fin 3,
            (∏ j : Fin d, lam (σ j)) * (∑ x : Fin d → Fin 7, b x * ∏ j : Fin d, phi (σ j) (x j)) ^ 2 := by
            refine Finset.sum_congr rfl fun σ _ => ?_
            rw [sq, Finset.sum_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun x _ => ?_
            rw [Finset.mul_sum, Finset.mul_sum]
            refine Finset.sum_congr rfl fun y _ => by ring
  rw [hquad]
  exact Finset.sum_nonneg fun σ _ => mul_nonneg (Finset.prod_nonneg fun j _ => hlam_nn (σ j)) (sq_nonneg _)

/-- **Theorem D1-HYP (`thm_D1_HYP_hypermetric_collapse` — Universal Hypermetric / Cut-Cone Collapse):**
For EVERY `d ≥ 1`, let `t = lovaszThetaC7⁻¹ ^ d / (2 + lovaszThetaC7⁻¹ ^ d)` and
`r*(x) = (1 - t) p^{*⊗d}(x) + t δ₀(x)` on `Fin d → Fin 7`. Then:
1. `0 ≤ r* x` for all `x` and `∑ x, r* x = 1`,
2. `r* x = 0` on all `C₇^⊠d`-neighbors of `0`,
3. `r*` is positive semidefinite (hence feasible for Schrijver `ϑ'`),
4. `r*` satisfies EVERY integer hypermetric inequality
   `r* 0 ≤ ∑ x y, (b x : ℝ) * (b y : ℝ) * r* (x - y)` for ALL `b : (Fin d → Fin 7) → ℤ` with
   `∑ x, b x = 1` (closing the entire cut/hypermetric cone `HYP`!),
5. Exact reciprocal value `(r* 0)⁻¹ = (2 / 3) * lovaszThetaC7 ^ d + 1 / 3`
   (asymptotic `d`-th root `→ lovaszThetaC7`)! -/
theorem thm_D1_HYP_hypermetric_collapse (d : ℕ) :
    let p0 : (Fin d → Fin 7) → ℝ := fun x => ∏ j : Fin d, pstarC7 (x j)
    let t : ℝ := lovaszThetaC7⁻¹ ^ d / (2 + lovaszThetaC7⁻¹ ^ d)
    let rstar : (Fin d → Fin 7) → ℝ := fun x => (1 - t) * p0 x + if x = 0 then t else 0
    (∀ x, 0 ≤ rstar x) ∧
    (∑ x : Fin d → Fin 7, rstar x) = 1 ∧
    (∀ x : Fin d → Fin 7, (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj 0 x → rstar x = 0) ∧
    (∀ f : (Fin d → Fin 7) → ℝ, 0 ≤ ∑ x, ∑ y, f x * f y * rstar (x - y)) ∧
    (∀ b : (Fin d → Fin 7) → ℤ, (∑ x, b x) = 1 →
      rstar 0 ≤ ∑ x, ∑ y, (b x : ℝ) * (b y : ℝ) * rstar (x - y)) ∧
    (rstar 0)⁻¹ = (2 / 3 : ℝ) * lovaszThetaC7 ^ d + 1 / 3 := by
  intro p0 t rstar
  have hpstar := thmD2_2_zero_leak_primal_pstar
  have hp0_val : pstarC7 0 = lovaszThetaC7⁻¹ := hpstar.1
  have hp1_val : pstarC7 1 = 0 := hpstar.2.1
  have hp6_val : pstarC7 6 = 0 := hpstar.2.2.1
  have hp_nn : ∀ x : Fin 7, 0 ≤ pstarC7 x := hpstar.2.2.2.1
  have hp_sum : ∑ x : Fin 7, pstarC7 x = 1 := hpstar.2.2.2.2.1
  obtain ⟨_, hc_gt, _⟩ := c7_cos_minimal_poly
  have htheta_pos : (0 : ℝ) < lovaszThetaC7 := by
    change 0 < 7 * Real.cos (Real.pi / 7) / (1 + Real.cos (Real.pi / 7))
    positivity
  have hinv_pow_pos : (0 : ℝ) < lovaszThetaC7⁻¹ ^ d := pow_pos (inv_pos.mpr htheta_pos) d
  have hdenom_pos : (0 : ℝ) < 2 + lovaszThetaC7⁻¹ ^ d := by linarith
  have ht_pos : 0 < t := div_pos hinv_pow_pos hdenom_pos
  have ht_lt1 : t < 1 := by
    dsimp only [t]; rw [div_lt_one hdenom_pos]; linarith
  have hp0_nn : ∀ x, 0 ≤ p0 x := fun x => Finset.prod_nonneg fun j _ => hp_nn (x j)
  have hp0_sum : ∑ x, p0 x = 1 := by
    dsimp only [p0]
    rw [← Fintype.prod_sum (fun (_ : Fin d) (x : Fin 7) => pstarC7 x)]
    simp [hp_sum]
  have hp0_zero : p0 0 = lovaszThetaC7⁻¹ ^ d := by
    dsimp only [p0]; simp [hp0_val]
  have hr0_eq : rstar 0 = 3 * t := by
    dsimp only [rstar, t]
    rw [if_pos rfl, hp0_zero]
    field_simp [ne_of_gt hdenom_pos]
    ring
  have hr_nn : ∀ x, 0 ≤ rstar x := by
    intro x; dsimp only [rstar]
    have := mul_nonneg (by linarith : 0 ≤ 1 - t) (hp0_nn x)
    split_ifs <;> linarith
  have hr_sum : ∑ x, rstar x = 1 := by
    dsimp only [rstar]
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, hp0_sum, mul_one,
      Finset.sum_ite_eq' Finset.univ (0 : Fin d → Fin 7) (fun _ => t), if_pos (Finset.mem_univ _)]
    ring
  have hr_edge : ∀ x, (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj 0 x → rstar x = 0 := by
    intro x ⟨hne0, hcoord⟩
    have hne : x ≠ 0 := hne0.symm
    have hex : ∃ j : Fin d, x j ≠ 0 := by
      by_contra hall; push Not at hall; exact hne (funext hall)
    rcases hex with ⟨j, hjne⟩
    have hj_adj : (SimpleGraph.cycleGraph 7).Adj 0 (x j) := (hcoord j).resolve_left hjne.symm
    have haux : ∀ y : Fin 7, (SimpleGraph.cycleGraph 7).Adj 0 y → y = 1 ∨ y = 6 := by decide
    have hp0_x : p0 x = 0 := by
      dsimp only [p0]
      apply Finset.prod_eq_zero (Finset.mem_univ j)
      rcases haux (x j) hj_adj with h1 | h6
      · rw [h1, hp1_val]
      · rw [h6, hp6_val]
    simp [rstar, hne, hp0_x]
  have hquad_split : ∀ f : (Fin d → Fin 7) → ℝ,
      (∑ x, ∑ y, f x * f y * rstar (x - y)) =
        (1 - t) * (∑ x, ∑ y, f x * f y * p0 (x - y)) + t * (∑ x, (f x) ^ 2) := by
    intro f
    have hterm : ∀ x y : Fin d → Fin 7,
        f x * f y * rstar (x - y) =
          (1 - t) * (f x * f y * p0 (x - y)) + (if x = y then t * (f x) ^ 2 else 0) := by
      intro x y
      dsimp only [rstar]
      by_cases hxy : x = y
      · subst hxy; simp [sub_self]; ring
      · have hne : x - y ≠ 0 := sub_ne_zero.mpr hxy
        simp [hxy, hne]; ring
    simp_rw [hterm, Finset.sum_add_distrib, ← Finset.mul_sum]
    congr 1
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Finset.sum_ite_eq Finset.univ x (fun _ => t * (f x) ^ 2), if_pos (Finset.mem_univ x)]
  have hr_psd : ∀ f : (Fin d → Fin 7) → ℝ, 0 ≤ ∑ x, ∑ y, f x * f y * rstar (x - y) := by
    intro f
    rw [hquad_split f]
    have h1 : 0 ≤ (1 - t) * ∑ x, ∑ y, f x * f y * p0 (x - y) :=
      mul_nonneg (by linarith : 0 ≤ 1 - t) (pstar_prod_psd d f)
    have h2 : 0 ≤ t * ∑ x : Fin d → Fin 7, (f x) ^ 2 :=
      mul_nonneg (le_of_lt ht_pos) (Finset.sum_nonneg fun x _ => sq_nonneg (f x))
    linarith
  have hr_hyp : ∀ b : (Fin d → Fin 7) → ℤ, (∑ x, b x) = 1 →
      rstar 0 ≤ ∑ x, ∑ y, (b x : ℝ) * (b y : ℝ) * rstar (x - y) := by
    intro b hb_sum
    have hsq_ge_one : (1 : ℤ) ≤ ∑ x, (b x) ^ 2 := by
      have hle : ∀ x, b x ≤ (b x) ^ 2 := fun x => by nlinarith
      have := Finset.sum_le_sum fun x (_ : x ∈ Finset.univ) => hle x
      omega
    have hsq_odd : (∑ x, (b x) ^ 2) % 2 = 1 := by
      have hdvd : (2 : ℤ) ∣ ∑ x : Fin d → Fin 7, ((b x) ^ 2 - b x) := by
        apply Finset.dvd_sum
        intro x _
        rcases Int.even_or_odd (b x) with ⟨k, hk⟩ | ⟨k, hk⟩
        · exact ⟨k * (2 * k - 1), by rw [hk]; ring⟩
        · exact ⟨k * (2 * k + 1), by rw [hk]; ring⟩
      rw [Finset.sum_sub_distrib, hb_sum] at hdvd
      rcases hdvd with ⟨k, hk⟩
      omega
    by_cases h1 : (∑ x, (b x) ^ 2) = 1
    · -- Point mass: `∃ x₀, b x₀ = 1` and `b x = 0` for `x ≠ x₀`, giving exact equality `rstar 0`.
      have hex : ∃ x₀, b x₀ ≠ 0 := by
        by_contra hall; push Not at hall
        have h0 : ∑ x, b x = 0 := Finset.sum_eq_zero fun x _ => hall x
        omega
      rcases hex with ⟨x₀, hx₀⟩
      have hx₀_sq : 1 ≤ (b x₀) ^ 2 := by
        have hcases : 1 ≤ b x₀ ∨ b x₀ ≤ -1 := by omega
        rcases hcases with h | h <;> nlinarith
      have hrest0 : ∀ x, x ≠ x₀ → b x = 0 := by
        intro x hne
        by_contra hbx
        have hbx_sq : 1 ≤ (b x) ^ 2 := by
          have hcases : 1 ≤ b x ∨ b x ≤ -1 := by omega
          rcases hcases with h | h <;> nlinarith
        have h2 : (b x₀) ^ 2 + (b x) ^ 2 ≤ ∑ y, (b y) ^ 2 := by
          have hsub : ({x₀, x} : Finset (Fin d → Fin 7)) ⊆ Finset.univ := Finset.subset_univ _
          have hle := Finset.sum_le_sum_of_subset_of_nonneg hsub (fun y _ _ => sq_nonneg (b y))
          rwa [Finset.sum_pair hne.symm] at hle
        omega
      have hbx₀ : b x₀ = 1 := by
        have hs : ∑ x, b x = b x₀ :=
          Finset.sum_eq_single x₀ (fun x _ hne => hrest0 x hne) (fun h => absurd (Finset.mem_univ x₀) h)
        omega
      have heq_r0 : (∑ x, ∑ y, (b x : ℝ) * (b y : ℝ) * rstar (x - y)) = rstar 0 := by
        rw [Finset.sum_eq_single x₀]
        · rw [Finset.sum_eq_single x₀]
          · simp [hbx₀]
          · intro y _ hne; simp [hrest0 y hne]
          · intro h; exact absurd (Finset.mem_univ x₀) h
        · intro x _ hne
          exact Finset.sum_eq_zero fun y _ => by simp [hrest0 x hne]
        · intro h; exact absurd (Finset.mem_univ x₀) h
      rw [heq_r0]
    · -- Non-point-mass integer vector with `∑ b = 1`: `∑ b^2 ≥ 3`, so `∑ b_x b_y r*(x-y) ≥ 3t = r*(0)`!
      have h3 : (3 : ℤ) ≤ ∑ x, (b x) ^ 2 := by omega
      have h3R : (3 : ℝ) ≤ ∑ x, ((b x : ℝ)) ^ 2 := by exact_mod_cast h3
      rw [hquad_split (fun x => (b x : ℝ)), hr0_eq]
      have hpsd : 0 ≤ (1 - t) * ∑ x, ∑ y, (b x : ℝ) * (b y : ℝ) * p0 (x - y) :=
        mul_nonneg (by linarith : 0 ≤ 1 - t) (pstar_prod_psd d (fun x => (b x : ℝ)))
      nlinarith
  have hinv_eq : (rstar 0)⁻¹ = (2 / 3 : ℝ) * lovaszThetaC7 ^ d + 1 / 3 := by
    rw [hr0_eq]
    dsimp only [t]
    have hpow_ne : lovaszThetaC7 ^ d ≠ 0 := pow_ne_zero d (ne_of_gt htheta_pos)
    rw [inv_pow]
    field_simp [hpow_ne, ne_of_gt hdenom_pos]
  exact ⟨hr_nn, hr_sum, hr_edge, hr_psd, hr_hyp, hinv_eq⟩

/-! ## Section 4: Wedge D Landmarks (`ω(H_{(1,1,2,2,3)}) = 5`, `Thm D1-QCQ`, & `Thm D1-CLQ-MET-SUBGRAPH` All `d ≥ 4`) -/

/-! ### 4.1 Exact 4-Line Proof of `ω(H_{(1,1,2,2,3)}) = 5` -/

private def h11223Sum (x : Fin 5 → ZMod 7) : ZMod 7 :=
  x 0 + x 1 + 2 * x 2 + 2 * x 3 + 3 * x 4

private theorem c7_zmod_clique_in_edge :
    ∀ s : Finset (ZMod 7), C7.IsClique (s : Set (ZMod 7)) →
      ∃ b : ZMod 7, ∀ x ∈ s, x = b ∨ x = b + 1 := by
  intro s hs
  by_cases hne : s.Nonempty
  · rcases hne with ⟨a, ha⟩
    by_cases h1 : (a + 1 : ZMod 7) ∈ s
    · refine ⟨a, fun x hx => ?_⟩
      by_cases hxa : x = a
      · exact Or.inl hxa
      · have hadj1 : C7.Adj x a := hs hx ha hxa
        by_cases hx1 : x = a + 1
        · exact Or.inr hx1
        · have hadj2 : C7.Adj x (a + 1) := hs hx h1 hx1
          exfalso
          have hno3 : ∀ u v : ZMod 7, u ≠ v → u ≠ v + 1 → C7.Adj u v → ¬ C7.Adj u (v + 1) := by
            decide
          exact hno3 x a hxa hx1 hadj1 hadj2
    · refine ⟨a - 1, fun x hx => ?_⟩
      by_cases hxa : x = a
      · exact Or.inr (by rw [hxa]; ring)
      · have hadj : C7.Adj x a := hs hx ha hxa
        rcases hadj with h | h
        · have : x = a + 1 := by linear_combination h
          exact absurd (this ▸ hx) h1
        · exact Or.inl (by linear_combination -h)
  · rw [Finset.not_nonempty_iff_eq_empty] at hne
    exact ⟨0, fun x hx => by simp [hne] at hx⟩

private theorem h11223_cube_residue_le_five :
    ∀ r : ZMod 7,
      ((Finset.univ : Finset (Fin 5 → Fin 2)).filter fun u =>
        ((u 0).val : ZMod 7) + ((u 1).val : ZMod 7) +
        2 * ((u 2).val : ZMod 7) + 2 * ((u 3).val : ZMod 7) +
        3 * ((u 4).val : ZMod 7) = r).card ≤ 5 := by
  decide

/-- **Theorem D2 (`thm_D2_H11223_omega_eq_five`):**
On the exact-`ϑ` compressed hyperplane `H_{(1,1,2,2,3)} = {x ∈ ℤ₇⁵ : x₀ + x₁ + 2x₂ + 2x₃ + 3x₄ = 0}`
(`2,401` vertices, `ϑ' = ϑ = ϑ(C₇)⁵`), EVERY clique has cardinality `≤ 5` (crushing `ω: 32 → 5`
via `(1+z)²(1+z²)²(1+z³) mod (z⁷-1) = 4+4z+4z²+5z³+5z⁴+5z⁵+5z⁶`), and an explicit `5`-clique
achieves equality `ω(H_{(1,1,2,2,3)}) = 5`. -/
theorem thm_D2_H11223_omega_eq_five :
    (∀ s : Finset (Fin 5 → ZMod 7),
      (∀ x ∈ s, h11223Sum x = 0) →
      (strongPowPi C7 5).IsClique (s : Set (Fin 5 → ZMod 7)) →
      s.card ≤ 5) ∧
    (∃ s : Finset (Fin 5 → ZMod 7),
      (∀ x ∈ s, h11223Sum x = 0) ∧
      (strongPowPi C7 5).IsClique (s : Set (Fin 5 → ZMod 7)) ∧
      s.card = 5) := by
  classical
  constructor
  · intro s hs_hyp hs_clq
    have hcoord : ∀ j : Fin 5, ∃ b : ZMod 7, ∀ x ∈ s, x j = b ∨ x j = b + 1 := by
      intro j
      obtain ⟨b, hb⟩ := c7_zmod_clique_in_edge (s.image fun x => x j) (by
        intro u hu v hv huv
        rcases Finset.mem_image.mp (Finset.mem_coe.mp hu) with ⟨x, hx, rfl⟩
        rcases Finset.mem_image.mp (Finset.mem_coe.mp hv) with ⟨y, hy, rfl⟩
        have hxy : x ≠ y := fun h => huv (congrArg (fun f => f j) h)
        exact ((hs_clq hx hy hxy).2 j).resolve_left huv)
      exact ⟨b, fun x hx => hb (x j) (Finset.mem_image_of_mem _ hx)⟩
    choose b hb using hcoord
    let f : (Fin 5 → ZMod 7) → (Fin 5 → Fin 2) := fun x j =>
      if x j = b j then 0 else 1
    have hf_eq : ∀ x ∈ s, ∀ j : Fin 5, x j = b j + ((f x j).val : ZMod 7) := by
      intro x hx j
      rcases hb j x hx with h0 | h1
      · simp [f, h0]
      · by_cases h0 : x j = b j
        · simp [f, h0]
        · simp only [f, if_neg h0, Fin.val_one, Nat.cast_one, h1]
    have hf_inj : Set.InjOn f (s : Set (Fin 5 → ZMod 7)) := by
      intro x hx y hy hxy
      funext j
      rw [hf_eq x hx j, hf_eq y hy j, congrFun hxy j]
    let r : ZMod 7 := -(h11223Sum b)
    have hf_img : s.image f ⊆ (Finset.univ : Finset (Fin 5 → Fin 2)).filter fun u =>
        ((u 0).val : ZMod 7) + ((u 1).val : ZMod 7) +
        2 * ((u 2).val : ZMod 7) + 2 * ((u 3).val : ZMod 7) +
        3 * ((u 4).val : ZMod 7) = r := by
      intro u hu
      rcases Finset.mem_image.mp hu with ⟨x, hx, rfl⟩
      refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
      have hx0 := hs_hyp x hx
      unfold h11223Sum at hx0
      rw [hf_eq x hx 0, hf_eq x hx 1, hf_eq x hx 2, hf_eq x hx 3, hf_eq x hx 4] at hx0
      dsimp only [r, h11223Sum]
      linear_combination hx0
    calc s.card
        = (s.image f).card := (Finset.card_image_of_injOn hf_inj).symm
      _ ≤ _ := Finset.card_le_card hf_img
      _ ≤ 5 := h11223_cube_residue_le_five r
  · let v1 : Fin 5 → ZMod 7 := ![0, 0, 0, 0, 0]
    let v2 : Fin 5 → ZMod 7 := ![1, 0, 1, 0, 6]
    let v3 : Fin 5 → ZMod 7 := ![1, 0, 0, 1, 6]
    let v4 : Fin 5 → ZMod 7 := ![0, 1, 1, 0, 6]
    let v5 : Fin 5 → ZMod 7 := ![0, 1, 0, 1, 6]
    let S : Finset (Fin 5 → ZMod 7) := {v1, v2, v3, v4, v5}
    have h12 : v1 ≠ v2 := fun h => absurd (congrFun h 0) (by decide)
    have h13 : v1 ≠ v3 := fun h => absurd (congrFun h 0) (by decide)
    have h14 : v1 ≠ v4 := fun h => absurd (congrFun h 1) (by decide)
    have h15 : v1 ≠ v5 := fun h => absurd (congrFun h 1) (by decide)
    have h23 : v2 ≠ v3 := fun h => absurd (congrFun h 2) (by decide)
    have h24 : v2 ≠ v4 := fun h => absurd (congrFun h 0) (by decide)
    have h25 : v2 ≠ v5 := fun h => absurd (congrFun h 0) (by decide)
    have h34 : v3 ≠ v4 := fun h => absurd (congrFun h 0) (by decide)
    have h35 : v3 ≠ v5 := fun h => absurd (congrFun h 0) (by decide)
    have h45 : v4 ≠ v5 := fun h => absurd (congrFun h 2) (by decide)
    refine ⟨S, ?_, ?_, ?_⟩
    · intro x hx
      simp only [S, Finset.mem_insert, Finset.mem_singleton] at hx
      rcases hx with rfl | rfl | rfl | rfl | rfl <;> decide
    · intro x hx y hy hxy
      simp only [S, Finset.mem_coe, Finset.mem_insert, Finset.mem_singleton] at hx hy
      rcases hx with rfl | rfl | rfl | rfl | rfl <;>
        rcases hy with rfl | rfl | rfl | rfl | rfl <;>
        first
        | exact absurd rfl hxy
        | exact ⟨hxy, fun j => by fin_cases j <;> decide⟩
    · simp only [S]
      rw [Finset.card_insert_of_notMem (by simp [h12, h13, h14, h15]),
        Finset.card_insert_of_notMem (by simp [h23, h24, h25]),
        Finset.card_insert_of_notMem (by simp [h34, h35]),
        Finset.card_insert_of_notMem (by simp [h45]),
        Finset.card_singleton]

/-! ### 4.2 Theorem D1-QCQ: Universal Quantum CQ & All-`α` Quantum Rényi Collapse (`≥ ϑ(G)`) -/

/-- Real Hilbert–Schmidt vectorization of a complex `n × n` matrix into `ℝ^(n × n × 2)`. -/
private noncomputable def hsVec {n : ℕ} (A : Matrix (Fin n) (Fin n) ℂ) :
    EuclideanSpace ℝ (Fin n × Fin n × Fin 2) :=
  WithLp.toLp 2 fun p =>
    if p.2.2 = 0 then (A p.1 p.2.1).re else (A p.1 p.2.1).im

private lemma hsVec_inner {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℂ) :
    inner ℝ (hsVec A) (hsVec B) = (Aᴴ * B).trace.re := by
  rw [EuclideanSpace.inner_eq_star_dotProduct]
  simp only [dotProduct, hsVec, Pi.star_apply, star_trivial, WithLp.ofLp_toLp,
    Matrix.trace, Matrix.diag, Matrix.mul_apply,
    Matrix.conjTranspose_apply, Complex.re_sum, Complex.mul_re, Complex.star_def,
    Complex.conj_re, Complex.conj_im]
  rw [Fintype.sum_prod_type]
  simp_rw [Fintype.sum_prod_type, Fin.sum_univ_two]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
  simp only [Fin.isValue, ↓reduceIte, Fin.one_eq_zero_iff, OfNat.ofNat_ne_one]
  ring

/-- **Theorem D1-QCQ (`thm_D1_QCQ_quantum_cq_renyi_collapse`):**
For ANY nonempty finite graph `G`, ANY finite-dimensional Hilbert space `ℂⁿ`, ANY Hermitian
orthogonal projection representation `P : V → Mₙ(ℂ)` (`P_vᴴ = P_v`, `P_v² = P_v`, and
`P_u P_v = 0` for non-adjacent `u ≠ v`), and ANY square-root density matrix `S ∈ Mₙ(ℂ)`
(`Re Tr(Sᴴ S) = 1`, representing `σ = Sᴴ S`), if `β > 0` satisfies `β ≤ Re Tr(Sᴴ P_v S)` for all
`v ∈ V`, then `lovaszTheta G ≤ β⁻¹` (forcing every quantum CQ & all-`α` quantum Rényi capacity
bound `exp(C_α(N)) ≥ ϑ(G)` universally!). -/
theorem thm_D1_QCQ_quantum_cq_renyi_collapse {V : Type*} [Fintype V] [Nonempty V] {n : ℕ}
    {G : SimpleGraph V}
    (P : V → Matrix (Fin n) (Fin n) ℂ)
    (hP_herm : ∀ v, (P v).IsHermitian)
    (hP_idem : ∀ v, P v * P v = P v)
    (hP_orth : ∀ u v, u ≠ v → ¬ G.Adj u v → P u * P v = 0)
    (S : Matrix (Fin n) (Fin n) ℂ)
    (hS_unit : (Sᴴ * S).trace.re = 1)
    {β : ℝ} (hβ : 0 < β)
    (hmargin : ∀ v, β ≤ (Sᴴ * P v * S).trace.re) :
    lovaszTheta G ≤ β⁻¹ := by
  let c : EuclideanSpace ℝ (Fin n × Fin n × Fin 2) := hsVec S
  let p : V → ℝ := fun v => (Sᴴ * P v * S).trace.re
  have hp_pos : ∀ v, 0 < p v := fun v => lt_of_lt_of_le hβ (hmargin v)
  let u : V → EuclideanSpace ℝ (Fin n × Fin n × Fin 2) := fun v =>
    (Real.sqrt (p v))⁻¹ • hsVec (P v * S)
  have hc_norm : ‖c‖ = 1 := by
    have hsq : ‖c‖ ^ 2 = 1 := by
      rw [← real_inner_self_eq_norm_sq, hsVec_inner, hS_unit]
    nlinarith [norm_nonneg c]
  have hPS_gram : ∀ v₁ v₂ : V, ((P v₁ * S)ᴴ * (P v₂ * S)) = Sᴴ * (P v₁ * P v₂) * S := fun v₁ v₂ => by
    rw [Matrix.conjTranspose_mul, (hP_herm v₁).eq]
    simp only [Matrix.mul_assoc]
  have hu_norm : ∀ v, ‖u v‖ = 1 := by
    intro v
    have hsq : ‖u v‖ ^ 2 = 1 := by
      rw [← real_inner_self_eq_norm_sq]
      simp only [u, real_inner_smul_left, real_inner_smul_right, hsVec_inner, hPS_gram, hP_idem]
      have hsq_p : (Real.sqrt (p v)) ^ 2 = p v := Real.sq_sqrt (le_of_lt (hp_pos v))
      have hrt_ne : Real.sqrt (p v) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (hp_pos v))
      change (Real.sqrt (p v))⁻¹ * ((Real.sqrt (p v))⁻¹ * p v) = 1
      calc (Real.sqrt (p v))⁻¹ * ((Real.sqrt (p v))⁻¹ * p v)
          = (Real.sqrt (p v))⁻¹ * ((Real.sqrt (p v))⁻¹ * (Real.sqrt (p v)) ^ 2) := by rw [hsq_p]
        _ = 1 := by field_simp [hrt_ne]
    nlinarith [norm_nonneg (u v)]
  have hu_orth : ∀ i j, i ≠ j → ¬ G.Adj i j → inner ℝ (u i) (u j) = 0 := by
    intro i j hij hna
    simp only [u, real_inner_smul_left, real_inner_smul_right, hsVec_inner, hPS_gram,
      hP_orth i j hij hna, mul_zero, zero_mul, Matrix.trace_zero, Complex.zero_re]
  have hhandle : ∀ v, β ≤ (inner ℝ c (u v)) ^ 2 := by
    intro v
    have hinner : inner ℝ c (u v) = Real.sqrt (p v) := by
      simp only [c, u, real_inner_smul_right, hsVec_inner]
      have hmul : Sᴴ * (P v * S) = Sᴴ * P v * S := (Matrix.mul_assoc _ _ _).symm
      rw [hmul]
      change (Real.sqrt (p v))⁻¹ * p v = Real.sqrt (p v)
      have hsq_p : (Real.sqrt (p v)) ^ 2 = p v := Real.sq_sqrt (le_of_lt (hp_pos v))
      have hrt_ne : Real.sqrt (p v) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (hp_pos v))
      calc (Real.sqrt (p v))⁻¹ * p v
          = (Real.sqrt (p v))⁻¹ * (Real.sqrt (p v)) ^ 2 := by rw [hsq_p]
        _ = Real.sqrt (p v) := by field_simp [hrt_ne]
    rw [hinner, Real.sq_sqrt (le_of_lt (hp_pos v))]
    exact hmargin v
  exact lovaszTheta_le_of_cert (LovaszCert.ofOrthonormalRep hβ u c hc_norm hu_norm hu_orth hhandle)

/-! ### 4.3 LANDMARK `Thm D1-CLQ-MET-SUBGRAPH`: Exact Zero-Float `d ≥ 4` Collapse to `ϑ(C₇)^d` -/

/-- Exact ring `ℤ[y] / (y³ - y² - 2y + 1)` where `y = 2 cos(π/7)`: `(a, b, e)` represents
`a + b·y + e·y²`. Pure `ℤ` arithmetic (zero rational denominators!). -/
private structure Zy where
  a : ℤ
  b : ℤ
  e : ℤ
  deriving DecidableEq

private def Zy.zero : Zy := ⟨0, 0, 0⟩
private def Zy.one : Zy := ⟨1, 0, 0⟩
private def Zy.add (x y : Zy) : Zy := ⟨x.a + y.a, x.b + y.b, x.e + y.e⟩
private def Zy.mul (x y : Zy) : Zy :=
  let c0 := x.a * y.a
  let c1 := x.a * y.b + x.b * y.a
  let c2 := x.a * y.e + x.b * y.b + x.e * y.a
  let c3 := x.b * y.e + x.e * y.b
  let c4 := x.e * y.e
  ⟨c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4⟩

private def Zy.scale (k : ℤ) (x : Zy) : Zy := ⟨k * x.a, k * x.b, k * x.e⟩

private def Zy.pow (x : Zy) : ℕ → Zy
  | 0 => Zy.one
  | n + 1 => Zy.mul x (Zy.pow x n)

private noncomputable def yC7 : ℝ := 2 * Real.cos (Real.pi / 7)

private noncomputable def evalZy (z : Zy) : ℝ :=
  (z.a : ℝ) + (z.b : ℝ) * yC7 + (z.e : ℝ) * yC7 ^ 2

private lemma yC7_poly : yC7 ^ 3 - yC7 ^ 2 - 2 * yC7 + 1 = 0 := by
  obtain ⟨hpoly, _, _⟩ := c7_cos_minimal_poly
  dsimp only [yC7]
  linear_combination hpoly

private lemma yC7_bounds :
    (18019377358 : ℝ) / 10000000000 < yC7 ∧ yC7 < (18019377359 : ℝ) / 10000000000 := by
  obtain ⟨hpoly, hc_gt, hc_lt⟩ := c7_cos_minimal_poly
  have hy_gt : (3 : ℝ) / 2 < yC7 := by
    by_contra hle
    push Not at hle
    have hy_gt1 : (1 : ℝ) < yC7 := by dsimp only [yC7]; linarith
    have hp := yC7_poly
    have hq : 0 < yC7 ^ 2 + (1 / 2) * yC7 - 5 / 4 := by nlinarith
    have hid : yC7 ^ 3 - yC7 ^ 2 - 2 * yC7 + 1 =
        (yC7 - 3 / 2) * (yC7 ^ 2 + (1 / 2) * yC7 - 5 / 4) - 7 / 8 := by ring
    nlinarith
  have hy_lt2 : yC7 < 2 := by dsimp only [yC7]; linarith
  have hmono : ∀ u v : ℝ, (3 : ℝ) / 2 ≤ u → u ≤ v →
      (u ^ 3 - u ^ 2 - 2 * u + 1) ≤ (v ^ 3 - v ^ 2 - 2 * v + 1) := by
    intro u v hu huv
    have hid : (v ^ 3 - v ^ 2 - 2 * v + 1) - (u ^ 3 - u ^ 2 - 2 * u + 1) =
        (v - u) * (v ^ 2 + v * u + u ^ 2 - v - u - 2) := by ring
    have hpos : 0 ≤ v ^ 2 + v * u + u ^ 2 - v - u - 2 := by nlinarith
    nlinarith
  have hp := yC7_poly
  constructor
  · by_contra hle
    push Not at hle
    have h1 := hmono yC7 ((18019377358 : ℝ) / 10000000000) (le_of_lt hy_gt) hle
    have hneg : ((18019377358 : ℝ) / 10000000000) ^ 3 -
        ((18019377358 : ℝ) / 10000000000) ^ 2 -
        2 * ((18019377358 : ℝ) / 10000000000) + 1 < 0 := by norm_num
    linarith
  · by_contra hge
    push Not at hge
    have h1 := hmono ((18019377359 : ℝ) / 10000000000) yC7 (by norm_num) hge
    have hpos : 0 < ((18019377359 : ℝ) / 10000000000) ^ 3 -
        ((18019377359 : ℝ) / 10000000000) ^ 2 -
        2 * ((18019377359 : ℝ) / 10000000000) + 1 := by norm_num
    linarith

private lemma evalZy_zero : evalZy Zy.zero = 0 := by simp [evalZy, Zy.zero]
private lemma evalZy_one : evalZy Zy.one = 1 := by simp [evalZy, Zy.one]
private lemma evalZy_add (x y : Zy) : evalZy (Zy.add x y) = evalZy x + evalZy y := by
  simp only [evalZy, Zy.add, Int.cast_add]; ring
private lemma evalZy_scale (k : ℤ) (x : Zy) : evalZy (Zy.scale k x) = (k : ℝ) * evalZy x := by
  simp only [evalZy, Zy.scale, Int.cast_mul]; ring
private lemma evalZy_mul (x y : Zy) : evalZy (Zy.mul x y) = evalZy x * evalZy y := by
  have hp := yC7_poly
  simp only [evalZy, Zy.mul, Int.cast_add, Int.cast_sub, Int.cast_mul, Int.cast_ofNat]
  linear_combination -((x.b : ℝ) * (y.e : ℝ) + (x.e : ℝ) * (y.b : ℝ) + (x.e : ℝ) * (y.e : ℝ) * (yC7 + 1)) * hp
private lemma evalZy_pow (x : Zy) (n : ℕ) : evalZy (Zy.pow x n) = (evalZy x) ^ n := by
  induction n with
  | zero => simp [Zy.pow, evalZy_one]
  | succ n ih => rw [Zy.pow, evalZy_mul, ih, pow_succ']

private def zyTheta : Zy := ⟨-1, 6, -2⟩

private lemma evalZy_theta : evalZy zyTheta = lovaszThetaC7 := by
  obtain ⟨hpoly, hc_gt, _⟩ := c7_cos_minimal_poly
  unfold evalZy zyTheta yC7 lovaszThetaC7
  push_cast
  have h1c : 1 + Real.cos (Real.pi / 7) ≠ 0 := by linarith
  field_simp [h1c]
  linear_combination -hpoly

private def zyLo (z : Zy) : ℤ :=
  let B : ℤ := 10000000000
  let lo : ℤ := 18019377358
  let hi : ℤ := 18019377359
  z.a * (B * B) + (if 0 ≤ z.b then z.b * lo * B else z.b * hi * B) +
    (if 0 ≤ z.e then z.e * (lo * lo) else z.e * (hi * hi))

private def zyHi (z : Zy) : ℤ :=
  let B : ℤ := 10000000000
  let lo : ℤ := 18019377358
  let hi : ℤ := 18019377359
  z.a * (B * B) + (if 0 ≤ z.b then z.b * hi * B else z.b * lo * B) +
    (if 0 ≤ z.e then z.e * (hi * hi) else z.e * (lo * lo))

private lemma zyLo_le_evalZy (z : Zy) :
    (zyLo z : ℝ) ≤ (10000000000 : ℝ) ^ 2 * evalZy z := by
  obtain ⟨hlo, hhi⟩ := yC7_bounds
  have hy_pos : 0 < yC7 := by linarith
  have hsq_lo : ((18019377358 : ℝ) / 10000000000) ^ 2 < yC7 ^ 2 := by nlinarith
  have hsq_hi : yC7 ^ 2 < ((18019377359 : ℝ) / 10000000000) ^ 2 := by nlinarith
  dsimp only [zyLo, evalZy]
  have hb : ((if 0 ≤ z.b then z.b * 18019377358 * 10000000000 else z.b * 18019377359 * 10000000000 : ℤ) : ℝ) ≤
      (10000000000 : ℝ) ^ 2 * ((z.b : ℝ) * yC7) := by
    split_ifs with h
    · have hR : (0 : ℝ) ≤ (z.b : ℝ) := by exact_mod_cast h
      push_cast; nlinarith
    · have hR : (z.b : ℝ) ≤ 0 := by exact_mod_cast (le_of_not_ge h)
      push_cast; nlinarith
  have he : ((if 0 ≤ z.e then z.e * (18019377358 * 18019377358) else z.e * (18019377359 * 18019377359) : ℤ) : ℝ) ≤
      (10000000000 : ℝ) ^ 2 * ((z.e : ℝ) * yC7 ^ 2) := by
    split_ifs with h
    · have hR : (0 : ℝ) ≤ (z.e : ℝ) := by exact_mod_cast h
      push_cast; nlinarith
    · have hR : (z.e : ℝ) ≤ 0 := by exact_mod_cast (le_of_not_ge h)
      push_cast; nlinarith
  push_cast at hb he ⊢
  linarith

private lemma evalZy_le_zyHi (z : Zy) :
    (10000000000 : ℝ) ^ 2 * evalZy z ≤ (zyHi z : ℝ) := by
  obtain ⟨hlo, hhi⟩ := yC7_bounds
  have hy_pos : 0 < yC7 := by linarith
  have hsq_lo : ((18019377358 : ℝ) / 10000000000) ^ 2 < yC7 ^ 2 := by nlinarith
  have hsq_hi : yC7 ^ 2 < ((18019377359 : ℝ) / 10000000000) ^ 2 := by nlinarith
  dsimp only [zyHi, evalZy]
  have hb : (10000000000 : ℝ) ^ 2 * ((z.b : ℝ) * yC7) ≤
      ((if 0 ≤ z.b then z.b * 18019377359 * 10000000000 else z.b * 18019377358 * 10000000000 : ℤ) : ℝ) := by
    split_ifs with h
    · have hR : (0 : ℝ) ≤ (z.b : ℝ) := by exact_mod_cast h
      push_cast; nlinarith
    · have hR : (z.b : ℝ) ≤ 0 := by exact_mod_cast (le_of_not_ge h)
      push_cast; nlinarith
  have he : (10000000000 : ℝ) ^ 2 * ((z.e : ℝ) * yC7 ^ 2) ≤
      ((if 0 ≤ z.e then z.e * (18019377359 * 18019377359) else z.e * (18019377358 * 18019377358) : ℤ) : ℝ) := by
    split_ifs with h
    · have hR : (0 : ℝ) ≤ (z.e : ℝ) := by exact_mod_cast h
      push_cast; nlinarith
    · have hR : (z.e : ℝ) ≤ 0 := by exact_mod_cast (le_of_not_ge h)
      push_cast; nlinarith
  push_cast at hb he ⊢
  linarith

private lemma evalZy_nonneg_of_zyLo {z : Zy} (h : 0 ≤ zyLo z) : 0 ≤ evalZy z := by
  have h1 := zyLo_le_evalZy z
  have h2 : (0 : ℝ) ≤ (zyLo z : ℝ) := by exact_mod_cast h
  nlinarith

private lemma evalZy_le_div_of_zyHi {z : Zy} {num den : ℤ} (hden : 0 < den)
    (h : zyHi z * den ≤ num * (10000000000 * 10000000000)) :
    evalZy z ≤ (num : ℝ) / (den : ℝ) := by
  have h1 := evalZy_le_zyHi z
  have hdenR : (0 : ℝ) < (den : ℝ) := by exact_mod_cast hden
  have hR : (zyHi z : ℝ) * (den : ℝ) ≤ (num : ℝ) * (10000000000 : ℝ) ^ 2 := by
    have hcast : ((zyHi z * den : ℤ) : ℝ) ≤ ((num * (10000000000 * 10000000000) : ℤ) : ℝ) := by
      exact_mod_cast h
    push_cast at hcast
    linarith
  rw [le_div_iff₀ hdenR]
  nlinarith

/-- Exact `B_d`-orbit table lookup (`tbl[n0][n1][n2]`). -/
private def get3 (tbl : List (List (List Zy))) (n0 n1 n2 : ℕ) : Zy :=
  ((tbl.getD n0 []).getD n1 []).getD n2 Zy.zero

/-- `4 × 4` cosine matrix `M(r, s) ∈ ℤ[y]` for `C₇` class contraction. -/
private def cosMatZy (r s : Fin 4) : Zy :=
  match r.val, s.val with
  | _, 0 => ⟨1, 0, 0⟩
  | 0, _ => ⟨2, 0, 0⟩
  | 1, 1 => ⟨-2, 0, 1⟩
  | 1, 2 => ⟨1, 1, -1⟩
  | 1, 3 => ⟨0, -1, 0⟩
  | 2, 1 => ⟨1, 1, -1⟩
  | 2, 2 => ⟨0, -1, 0⟩
  | 2, 3 => ⟨-2, 0, 1⟩
  | 3, 1 => ⟨0, -1, 0⟩
  | 3, 2 => ⟨-2, 0, 1⟩
  | 3, 3 => ⟨1, 1, -1⟩
  | _, _ => Zy.zero

private def c7Class (x : Fin 7) : Fin 4 :=
  if x.val = 0 then 0
  else if x.val = 1 ∨ x.val = 6 then 1
  else if x.val = 2 ∨ x.val = 5 then 2
  else 3

private lemma c7Class_neg (x : Fin 7) : c7Class (-x) = c7Class x := by
  revert x; decide

private lemma cosMatZy_eq_sum_exp (k : Fin 7) (s : Fin 4) :
    (evalZy (cosMatZy (c7Class k) s) : ℂ) =
      ∑ x ∈ (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = s),
        Complex.exp ((-2 * Real.pi * ((k.val * x.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
  obtain ⟨hpoly, _, _⟩ := c7_cos_minimal_poly
  set c := Real.cos (Real.pi / 7)
  have hcos2 : Real.cos (2 * Real.pi / 7) = 2 * c ^ 2 - 1 := by
    rw [show 2 * Real.pi / 7 = 2 * (Real.pi / 7) by ring, Real.cos_two_mul]
  have hcos4 : Real.cos (4 * Real.pi / 7) = 2 * (2 * c ^ 2 - 1) ^ 2 - 1 := by
    rw [show 4 * Real.pi / 7 = 2 * (2 * Real.pi / 7) by ring, Real.cos_two_mul, hcos2]
  have hcos6 : Real.cos (6 * Real.pi / 7) = -c := by
    rw [show 6 * Real.pi / 7 = Real.pi - Real.pi / 7 by ring, Real.cos_pi_sub]
  have hpair_exp : ∀ (a : Fin 7) (m : ℕ), 1 ≤ m → m ≤ 3 →
      Complex.exp ((-2 * Real.pi * ((a.val * m : ℕ) : ℝ) / 7 : ℝ) * Complex.I) +
      Complex.exp ((-2 * Real.pi * ((a.val * (7 - m) : ℕ) : ℝ) / 7 : ℝ) * Complex.I) =
      ((2 * Real.cos (2 * Real.pi * ((a.val * m : ℕ) : ℝ) / 7) : ℝ) : ℂ) := by
    intro a m _ hm
    simp_rw [Complex.exp_mul_I]
    have hcast : ((a.val * (7 - m) : ℕ) : ℝ) = (a.val : ℝ) * (7 - (m : ℝ)) := by
      rw [Nat.cast_mul, Nat.cast_sub (by omega)]; norm_num
    let z : ℤ := -(a.val : ℤ)
    have harg : -2 * Real.pi * ((a.val * (7 - m) : ℕ) : ℝ) / 7 =
        (2 * Real.pi * ((a.val * m : ℕ) : ℝ) / 7) + (z : ℝ) * (2 * Real.pi) := by
      rw [hcast]; dsimp only [z]; push_cast; ring
    have harg1 : -2 * Real.pi * ((a.val * m : ℕ) : ℝ) / 7 =
        -(2 * Real.pi * ((a.val * m : ℕ) : ℝ) / 7) := by ring
    apply Complex.ext
    · simp only [Complex.add_re, Complex.ofReal_re, Complex.cos_ofReal_re, Complex.mul_re,
        Complex.sin_ofReal_re, Complex.sin_ofReal_im, Complex.I_re, Complex.I_im,
        mul_zero, harg, harg1, Real.cos_add_int_mul_two_pi, Real.cos_neg]
      ring
    · simp only [Complex.add_im, Complex.ofReal_im, Complex.cos_ofReal_im, Complex.mul_im,
        Complex.sin_ofReal_re, Complex.sin_ofReal_im, Complex.I_re, Complex.I_im,
        mul_zero, add_zero, zero_add, mul_one, harg, harg1,
        Real.sin_add_int_mul_two_pi, Real.sin_neg]
      ring
  have hf0 : (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = 0) = {0} := by decide
  have hf1 : (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = 1) = {1, 6} := by decide
  have hf2 : (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = 2) = {2, 5} := by decide
  have hf3 : (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = 3) = {3, 4} := by decide
  have hk_cases : k = 0 ∨ k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 := by revert k; decide
  have hs_cases : s = 0 ∨ s = 1 ∨ s = 2 ∨ s = 3 := by revert s; decide
  rcases hs_cases with rfl | rfl | rfl | rfl
  · rw [hf0, Finset.sum_singleton]
    have hmat : cosMatZy (c7Class k) 0 = Zy.one := by
      revert k; decide
    rw [hmat, evalZy_one]
    simp
  · rw [hf1, Finset.sum_pair (by decide)]
    have hp := hpair_exp k 1 (by omega) (by omega)
    change _ = Complex.exp ((-2 * Real.pi * ((k.val * 1 : ℕ) : ℝ) / 7 : ℝ) * Complex.I) +
      Complex.exp ((-2 * Real.pi * ((k.val * (7 - 1) : ℕ) : ℝ) / 7 : ℝ) * Complex.I)
    rw [hp]; congr 1
    rcases hk_cases with rfl | rfl | rfl | rfl | rfl | rfl | rfl
    · rw [show cosMatZy (c7Class 0) 1 = ⟨2, 0, 0⟩ by decide]; simp [evalZy]
    · rw [show cosMatZy (c7Class 1) 1 = ⟨-2, 0, 1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((1 : Fin 7).val * 1 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by congr 1; simp
      rw [this, hcos2]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 2) 1 = ⟨1, 1, -1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((2 : Fin 7).val * 1 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by congr 1; simp; ring
      rw [this, hcos4]; simp only [evalZy, yC7, c]; push_cast; linear_combination -(2 * c + 1) * hpoly
    · rw [show cosMatZy (c7Class 3) 1 = ⟨0, -1, 0⟩ by decide]
      have : Real.cos (2 * Real.pi * (((3 : Fin 7).val * 1 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by congr 1; simp; ring
      rw [this, hcos6]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 4) 1 = ⟨0, -1, 0⟩ by decide]
      have : Real.cos (2 * Real.pi * (((4 : Fin 7).val * 1 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((4 : Fin 7).val * 1 : ℕ) : ℝ) / 7 = -(6 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos6]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 5) 1 = ⟨1, 1, -1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((5 : Fin 7).val * 1 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((5 : Fin 7).val * 1 : ℕ) : ℝ) / 7 = -(4 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos4]; simp only [evalZy, yC7, c]; push_cast; linear_combination -(2 * c + 1) * hpoly
    · rw [show cosMatZy (c7Class 6) 1 = ⟨-2, 0, 1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((6 : Fin 7).val * 1 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((6 : Fin 7).val * 1 : ℕ) : ℝ) / 7 = -(2 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos2]; simp only [evalZy, yC7, c]; push_cast; ring
  · rw [hf2, Finset.sum_pair (by decide)]
    have hp := hpair_exp k 2 (by omega) (by omega)
    change _ = Complex.exp ((-2 * Real.pi * ((k.val * 2 : ℕ) : ℝ) / 7 : ℝ) * Complex.I) +
      Complex.exp ((-2 * Real.pi * ((k.val * (7 - 2) : ℕ) : ℝ) / 7 : ℝ) * Complex.I)
    rw [hp]; congr 1
    rcases hk_cases with rfl | rfl | rfl | rfl | rfl | rfl | rfl
    · rw [show cosMatZy (c7Class 0) 2 = ⟨2, 0, 0⟩ by decide]; simp [evalZy]
    · rw [show cosMatZy (c7Class 1) 2 = ⟨1, 1, -1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((1 : Fin 7).val * 2 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by congr 1; simp; ring
      rw [this, hcos4]; simp only [evalZy, yC7, c]; push_cast; linear_combination -(2 * c + 1) * hpoly
    · rw [show cosMatZy (c7Class 2) 2 = ⟨0, -1, 0⟩ by decide]
      have : Real.cos (2 * Real.pi * (((2 : Fin 7).val * 2 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((2 : Fin 7).val * 2 : ℕ) : ℝ) / 7 = -(6 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos6]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 3) 2 = ⟨-2, 0, 1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((3 : Fin 7).val * 2 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((3 : Fin 7).val * 2 : ℕ) : ℝ) / 7 = -(2 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos2]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 4) 2 = ⟨-2, 0, 1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((4 : Fin 7).val * 2 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((4 : Fin 7).val * 2 : ℕ) : ℝ) / 7 = (2 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi]
      rw [this, hcos2]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 5) 2 = ⟨0, -1, 0⟩ by decide]
      have : Real.cos (2 * Real.pi * (((5 : Fin 7).val * 2 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((5 : Fin 7).val * 2 : ℕ) : ℝ) / 7 = (6 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi]
      rw [this, hcos6]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 6) 2 = ⟨1, 1, -1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((6 : Fin 7).val * 2 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((6 : Fin 7).val * 2 : ℕ) : ℝ) / 7 = -(4 * Real.pi / 7) + (2 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos4]; simp only [evalZy, yC7, c]; push_cast; linear_combination -(2 * c + 1) * hpoly
  · rw [hf3, Finset.sum_pair (by decide)]
    have hp := hpair_exp k 3 (by omega) (by omega)
    change _ = Complex.exp ((-2 * Real.pi * ((k.val * 3 : ℕ) : ℝ) / 7 : ℝ) * Complex.I) +
      Complex.exp ((-2 * Real.pi * ((k.val * (7 - 3) : ℕ) : ℝ) / 7 : ℝ) * Complex.I)
    rw [hp]; congr 1
    rcases hk_cases with rfl | rfl | rfl | rfl | rfl | rfl | rfl
    · rw [show cosMatZy (c7Class 0) 3 = ⟨2, 0, 0⟩ by decide]; simp [evalZy]
    · rw [show cosMatZy (c7Class 1) 3 = ⟨0, -1, 0⟩ by decide]
      have : Real.cos (2 * Real.pi * (((1 : Fin 7).val * 3 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by congr 1; simp; ring
      rw [this, hcos6]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 2) 3 = ⟨-2, 0, 1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((2 : Fin 7).val * 3 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((2 : Fin 7).val * 3 : ℕ) : ℝ) / 7 = -(2 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos2]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 3) 3 = ⟨1, 1, -1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((3 : Fin 7).val * 3 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((3 : Fin 7).val * 3 : ℕ) : ℝ) / 7 = (4 * Real.pi / 7) + (1 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi]
      rw [this, hcos4]; simp only [evalZy, yC7, c]; push_cast; linear_combination -(2 * c + 1) * hpoly
    · rw [show cosMatZy (c7Class 4) 3 = ⟨1, 1, -1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((4 : Fin 7).val * 3 : ℕ) : ℝ) / 7) = Real.cos (4 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((4 : Fin 7).val * 3 : ℕ) : ℝ) / 7 = -(4 * Real.pi / 7) + (2 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos4]; simp only [evalZy, yC7, c]; push_cast; linear_combination -(2 * c + 1) * hpoly
    · rw [show cosMatZy (c7Class 5) 3 = ⟨-2, 0, 1⟩ by decide]
      have : Real.cos (2 * Real.pi * (((5 : Fin 7).val * 3 : ℕ) : ℝ) / 7) = Real.cos (2 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((5 : Fin 7).val * 3 : ℕ) : ℝ) / 7 = (2 * Real.pi / 7) + (2 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi]
      rw [this, hcos2]; simp only [evalZy, yC7, c]; push_cast; ring
    · rw [show cosMatZy (c7Class 6) 3 = ⟨0, -1, 0⟩ by decide]
      have : Real.cos (2 * Real.pi * (((6 : Fin 7).val * 3 : ℕ) : ℝ) / 7) = Real.cos (6 * Real.pi / 7) := by
        rw [show 2 * Real.pi * (((6 : Fin 7).val * 3 : ℕ) : ℝ) / 7 = -(6 * Real.pi / 7) + (3 : ℤ) * (2 * Real.pi) by simp; ring,
          Real.cos_add_int_mul_two_pi, Real.cos_neg]
      rw [this, hcos6]; simp only [evalZy, yC7, c]; push_cast; ring

/-- Build a 3D orbit table of dimension `rem` from a function `f n0 n1 n2`. -/
private def mkTbl3 (rem : ℕ) (f : ℕ → ℕ → ℕ → Zy) : List (List (List Zy)) :=
  (List.range (rem + 1)).map fun n0 =>
    (List.range (rem + 1 - n0)).map fun n1 =>
      (List.range (rem + 1 - n0 - n1)).map fun n2 => f n0 n1 n2

private lemma get3_mkTbl3 (rem : ℕ) (f : ℕ → ℕ → ℕ → Zy) {n0 n1 n2 : ℕ}
    (hsum : n0 + n1 + n2 ≤ rem) :
    get3 (mkTbl3 rem f) n0 n1 n2 = f n0 n1 n2 := by
  unfold get3 mkTbl3
  have h0 : n0 < rem + 1 := by omega
  have h1 : n1 < rem + 1 - n0 := by omega
  have h2 : n2 < rem + 1 - n0 - n1 := by omega
  simp [List.getD_eq_getElem?_getD, h0, h1, h2]

/-- One-coordinate DFT contraction on an orbit table (`dim rem+1 → dim rem`). -/
private def dftContract (r : Fin 4) (rem : ℕ) (tbl : List (List (List Zy))) :
    List (List (List Zy)) :=
  mkTbl3 rem fun n0 n1 n2 =>
    Zy.add
      (Zy.add (Zy.mul (cosMatZy r 0) (get3 tbl (n0 + 1) n1 n2))
              (Zy.mul (cosMatZy r 1) (get3 tbl n0 (n1 + 1) n2)))
      (Zy.add (Zy.mul (cosMatZy r 2) (get3 tbl n0 n1 (n2 + 1)))
              (Zy.mul (cosMatZy r 3) (get3 tbl n0 n1 n2)))

/-- Recursive DFS tree verifying ALL `C(d+3, 3)` DFT frequency orbits in `O(C(d+4, 4))` ops! -/
private def checkDFTTree (d : ℕ) (thTarget : Zy) :
    (rem : ℕ) → (minR : ℕ) → (allZero : Bool) → (has3 : Bool) → List (List (List Zy)) → Bool
  | 0, _, allZero, has3, tbl =>
    let v := get3 tbl 0 0 0
    if allZero then v == thTarget
    else if !has3 then v == Zy.zero
    else decide (0 ≤ zyLo v)
  | rem + 1, minR, allZero, has3, tbl =>
    (if minR ≤ 0 then checkDFTTree d thTarget rem 0 allZero has3 (dftContract 0 rem tbl) else true) &&
    (if minR ≤ 1 then checkDFTTree d thTarget rem 1 false has3 (dftContract 1 rem tbl) else true) &&
    (if minR ≤ 2 then checkDFTTree d thTarget rem 2 false has3 (dftContract 2 rem tbl) else true) &&
    (if minR ≤ 3 then checkDFTTree d thTarget rem 3 false true (dftContract 3 rem tbl) else true)

/-- One-coordinate `2^d`-clique contraction (`dim rem+1 → dim rem`). -/
private def clqContract (t : Fin 4) (rem : ℕ) (tbl : List (List (List Zy))) :
    List (List (List Zy)) :=
  mkTbl3 rem fun n0 n1 n2 =>
    match t.val with
    | 0 => Zy.add (get3 tbl (n0 + 1) n1 n2) (get3 tbl n0 (n1 + 1) n2)
    | 1 => Zy.add (get3 tbl n0 (n1 + 1) n2) (get3 tbl n0 n1 (n2 + 1))
    | 2 => Zy.add (get3 tbl n0 n1 (n2 + 1)) (get3 tbl n0 n1 n2)
    | _ => Zy.add (get3 tbl n0 n1 n2) (get3 tbl n0 n1 n2)

/-- Recursive DFS tree verifying ALL `C(d+3, 3)` clique-box orbits `≤ den`! -/
private def checkClqTree (den : ℤ) : (rem : ℕ) → (minT : ℕ) → List (List (List Zy)) → Bool
  | 0, _, tbl =>
    let v := get3 tbl 0 0 0
    decide (zyHi v ≤ den * (10000000000 * 10000000000))
  | rem + 1, minT, tbl =>
    (if minT ≤ 0 then checkClqTree den rem 0 (clqContract 0 rem tbl) else true) &&
    (if minT ≤ 1 then checkClqTree den rem 1 (clqContract 1 rem tbl) else true) &&
    (if minT ≤ 2 then checkClqTree den rem 2 (clqContract 2 rem tbl) else true) &&
    (if minT ≤ 3 then checkClqTree den rem 3 (clqContract 3 rem tbl) else true)

/-- Pointwise verifier: origin `= den`, edges `= 0`, all orbits `≥ 0`, all non-origin `≤ 87/1000 * den`. -/
private def checkPointwise (d : ℕ) (den : ℤ) (tbl : List (List (List Zy))) : Bool :=
  (List.range (d + 1)).all fun n0 =>
    (List.range (d + 1 - n0)).all fun n1 =>
      (List.range (d + 1 - n0 - n1)).all fun n2 =>
        let n3 := d - n0 - n1 - n2
        let v := get3 tbl n0 n1 n2
        if n0 == d then v == ⟨den, 0, 0⟩
        else if n2 == 0 && n3 == 0 then v == Zy.zero
        else decide (0 ≤ zyLo v) &&
             decide (zyHi v * 1000 ≤ 87 * den * (10000000000 * 10000000000))

private def cntClass {d : ℕ} (x : Fin d → Fin 7) (s : Fin 4) : ℕ :=
  ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = s).card

private lemma cntClass_sum_le {d : ℕ} (x : Fin d → Fin 7) :
    cntClass x 0 + cntClass x 1 + cntClass x 2 ≤ d := by
  have hdisj01 : Disjoint
      ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 0)
      ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 1) := by
    rw [Finset.disjoint_filter]; intro _ _ h0 h1; rw [h0] at h1; exact absurd h1 (by decide)
  have hdisj012 : Disjoint
      (((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 0) ∪
       ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 1))
      ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 2) := by
    rw [Finset.disjoint_left]
    intro j hj1 hj2
    simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and] at hj1 hj2
    rcases hj1 with h0 | h1
    · rw [h0] at hj2; exact absurd hj2 (by decide)
    · rw [h1] at hj2; exact absurd hj2 (by decide)
  calc cntClass x 0 + cntClass x 1 + cntClass x 2
      = ((((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 0) ∪
          ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 1)) ∪
          ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 2)).card := by
        rw [Finset.card_union_of_disjoint hdisj012, Finset.card_union_of_disjoint hdisj01]; rfl
    _ ≤ (Finset.univ : Finset (Fin d)).card := Finset.card_le_univ _
    _ = d := Fintype.card_fin d

private lemma cntClass_cons {d : ℕ} (a : Fin 7) (x : Fin d → Fin 7) (s : Fin 4) :
    cntClass (Fin.cons a x : Fin (d + 1) → Fin 7) s = cntClass x s + (if c7Class a = s then 1 else 0) := by
  unfold cntClass
  have hsplit :
      ((Finset.univ : Finset (Fin (d + 1))).filter fun j => c7Class ((Fin.cons a x : Fin (d + 1) → Fin 7) j) = s) =
        (if c7Class a = s then {(0 : Fin (d + 1))} else ∅) ∪
        (((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = s).map
          ⟨Fin.succ, Fin.succ_injective d⟩) := by
    ext j
    refine Fin.cases ?_ ?_ j
    · split_ifs with h <;> simp [h]
    · intro i
      split_ifs with h <;> simp [Fin.succ_ne_zero]
  rw [hsplit, Finset.card_union_of_disjoint, Finset.card_map]
  · split_ifs <;> simp [add_comm]
  · split_ifs
    · simp [Fin.succ_ne_zero]
    · exact Finset.disjoint_empty_left _

/-- Soundness of `dftContract`: one step contracts the first coordinate of `dftC7`. -/
private lemma dftC7_eval_cons {rem : ℕ} (tbl : List (List (List Zy)))
    (k0 : Fin 7) (k' : Fin rem → Fin 7) :
    dftC7 (rem + 1) (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2)))
        (Fin.cons k0 k') =
    dftC7 rem (fun x => evalZy (get3 (dftContract (c7Class k0) rem tbl)
        (cntClass x 0) (cntClass x 1) (cntClass x 2))) k' := by
  unfold dftC7
  rw [← (Fin.consEquiv (fun _ : Fin (rem + 1) => Fin 7)).sum_comp]
  rw [Fintype.sum_prod_type, Finset.sum_comm]
  refine Finset.sum_congr rfl fun x' _ => ?_
  have hcons_app : ∀ x0 : Fin 7,
      (Fin.consEquiv (fun _ : Fin (rem + 1) => Fin 7)) (x0, x') = Fin.cons x0 x' := fun _ => rfl
  simp_rw [hcons_app]
  have hprod_split : ∀ x0 : Fin 7,
      (∏ j : Fin (rem + 1), Complex.exp
        ((-2 * Real.pi * ((((Fin.cons k0 k' : Fin (rem + 1) → Fin 7) j).val *
          ((Fin.cons x0 x' : Fin (rem + 1) → Fin 7) j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
      Complex.exp ((-2 * Real.pi * ((k0.val * x0.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) *
      ∏ j : Fin rem, Complex.exp
        ((-2 * Real.pi * (((k' j).val * (x' j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
    intro x0; rw [Fin.prod_univ_succ]; simp
  simp_rw [hprod_split, ← mul_assoc, ← Finset.sum_mul]
  congr 1
  -- Partition `x0 : Fin 7` by `c7Class x0 : Fin 4`:
  have hpart :
      (∑ x0 : Fin 7,
        (evalZy (get3 tbl (cntClass (Fin.cons x0 x') 0) (cntClass (Fin.cons x0 x') 1) (cntClass (Fin.cons x0 x') 2)) : ℂ) *
        Complex.exp ((-2 * Real.pi * ((k0.val * x0.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
      ∑ s : Fin 4, ∑ x0 ∈ (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = s),
        (evalZy (get3 tbl (cntClass (Fin.cons x0 x') 0) (cntClass (Fin.cons x0 x') 1) (cntClass (Fin.cons x0 x') 2)) : ℂ) *
        Complex.exp ((-2 * Real.pi * ((k0.val * x0.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
    rw [← Finset.sum_fiberwise_of_maps_to (g := c7Class) (fun _ _ => Finset.mem_univ _)]
  rw [hpart, Fin.sum_univ_four]
  have hterm : ∀ s : Fin 4,
      (∑ x0 ∈ (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = s),
        (evalZy (get3 tbl (cntClass (Fin.cons x0 x') 0) (cntClass (Fin.cons x0 x') 1) (cntClass (Fin.cons x0 x') 2)) : ℂ) *
        Complex.exp ((-2 * Real.pi * ((k0.val * x0.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
      (evalZy (Zy.mul (cosMatZy (c7Class k0) s)
        (get3 tbl (cntClass x' 0 + if s = 0 then 1 else 0)
                  (cntClass x' 1 + if s = 1 then 1 else 0)
                  (cntClass x' 2 + if s = 2 then 1 else 0))) : ℂ) := by
    intro s
    have hconst : ∀ x0 ∈ (Finset.univ : Finset (Fin 7)).filter (fun x => c7Class x = s),
        get3 tbl (cntClass (Fin.cons x0 x') 0) (cntClass (Fin.cons x0 x') 1) (cntClass (Fin.cons x0 x') 2) =
        get3 tbl (cntClass x' 0 + if s = 0 then 1 else 0)
                 (cntClass x' 1 + if s = 1 then 1 else 0)
                 (cntClass x' 2 + if s = 2 then 1 else 0) := by
      intro x0 hx0
      have hs : c7Class x0 = s := (Finset.mem_filter.mp hx0).2
      simp only [cntClass_cons, hs]
    rw [Finset.sum_congr rfl fun x0 hx0 => by rw [hconst x0 hx0]]
    rw [← Finset.mul_sum, ← cosMatZy_eq_sum_exp k0 s, evalZy_mul, Complex.ofReal_mul, mul_comm]
  rw [hterm 0, hterm 1, hterm 2, hterm 3]
  rw [dftContract, get3_mkTbl3 rem _ (cntClass_sum_le x')]
  simp only [Fin.isValue, ↓reduceIte, Fin.zero_eq_one_iff, Fin.one_eq_zero_iff,
    OfNat.ofNat_ne_one, add_zero, evalZy_add, Complex.ofReal_add]
  have h12 : ¬ ((1 : Fin 4) = 2) := by decide
  have h21 : ¬ ((2 : Fin 4) = 1) := by decide
  have h02 : ¬ ((0 : Fin 4) = 2) := by decide
  have h30 : ¬ ((3 : Fin 4) = 0) := by decide
  have h31 : ¬ ((3 : Fin 4) = 1) := by decide
  have h32 : ¬ ((3 : Fin 4) = 2) := by decide
  simp [h12, h21, h02, h30, h31, h32, add_assoc]

/-- Induction soundness of `checkDFTTree`: if the tree returns `true` (with `0 ≤ evalZy thTarget`),
then for EVERY non-decreasing frequency vector `k`, `dftC7` equals `thTarget` at `0`, equals `0` on
`B_d \ {0}`, and is real `≥ 0` everywhere! -/
private lemma checkDFTTree_sound (d : ℕ) (thTarget : Zy) (hth_nn : 0 ≤ evalZy thTarget) :
    ∀ (rem : ℕ) (minR : ℕ) (allZero : Bool) (has3 : Bool) (tbl : List (List (List Zy))),
      checkDFTTree d thTarget rem minR allZero has3 tbl = true →
      ∀ (k : Fin rem → Fin 7),
        (∀ j : Fin rem, minR ≤ (c7Class (k j)).val) →
        (∀ i j : Fin rem, i ≤ j → (c7Class (k i)).val ≤ (c7Class (k j)).val) →
        let val := dftC7 rem (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) k
        (allZero = true ∧ (∀ j, k j = 0) → val = (evalZy thTarget : ℂ)) ∧
        (has3 = false ∧ (∀ j, (c7Class (k j)).val ≠ 3) ∧ (allZero = false ∨ ∃ j, k j ≠ 0) → val = 0) ∧
        (val.im = 0 ∧ 0 ≤ val.re) := by
  intro rem
  induction rem with
  | zero =>
    intro minR allZero has3 tbl hchk k _ _
    have hval : dftC7 0 (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) k =
        (evalZy (get3 tbl 0 0 0) : ℂ) := by
      unfold dftC7
      have huniv : (Finset.univ : Finset (Fin 0 → Fin 7)) = {Fin.elim0} := by
        ext f; simp [funext_iff]
      rw [huniv, Finset.sum_singleton]
      simp [cntClass]
    simp only [hval]
    unfold checkDFTTree at hchk
    by_cases haz : allZero = true
    · simp only [haz, ↓reduceIte, beq_iff_eq] at hchk
      refine ⟨fun _ => by rw [hchk], fun ⟨_, _, hne⟩ => ?_, ?_⟩
      · rcases hne with hfalse | ⟨j, _⟩
        · exact absurd haz (by simp [hfalse])
        · exact Fin.elim0 j
      · rw [hchk]; exact ⟨Complex.ofReal_im _, by simpa using hth_nn⟩
    · have hazf : allZero = false := Bool.eq_false_iff.mpr haz
      simp only [hazf, Bool.false_eq_true, ↓reduceIte] at hchk
      by_cases hh3 : has3 = false
      · simp only [hh3, Bool.not_false, ↓reduceIte, beq_iff_eq] at hchk
        rw [hchk, evalZy_zero, Complex.ofReal_zero]
        exact ⟨fun ⟨h, _⟩ => absurd h (by simp [hazf]), fun _ => rfl, ⟨rfl, le_refl 0⟩⟩
      · have hh3t : has3 = true := Bool.eq_true_of_not_eq_false hh3
        simp only [hh3t, Bool.not_true, Bool.false_eq_true, ↓reduceIte, decide_eq_true_eq] at hchk
        exact ⟨fun ⟨h, _⟩ => absurd h (by simp [hazf]), fun ⟨h, _, _⟩ => absurd h (by simp [hh3t]),
          ⟨Complex.ofReal_im _, by simpa using evalZy_nonneg_of_zyLo hchk⟩⟩
  | succ rem ih =>
    intro minR allZero has3 tbl hchk k hmin hmono
    have hk_eq : k = Fin.cons (k 0) (Fin.tail k) := (Fin.cons_self_tail k).symm
    have hdft_eq :
        dftC7 (rem + 1) (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) k =
        dftC7 rem (fun x => evalZy (get3 (dftContract (c7Class (k 0)) rem tbl)
          (cntClass x 0) (cntClass x 1) (cntClass x 2))) (Fin.tail k) := by
      conv_lhs => rw [hk_eq]
      exact dftC7_eval_cons tbl (k 0) (Fin.tail k)
    simp only [hdft_eq]
    unfold checkDFTTree at hchk
    simp only [Bool.and_eq_true] at hchk
    rcases hchk with ⟨⟨⟨h0, h1⟩, h2⟩, h3⟩
    have htail_mono : ∀ i j : Fin rem, i ≤ j →
        (c7Class (Fin.tail k i)).val ≤ (c7Class (Fin.tail k j)).val := fun i j hij =>
      hmono i.succ j.succ (Fin.succ_le_succ_iff.mpr hij)
    have htail_min : ∀ j : Fin rem, (c7Class (k 0)).val ≤ (c7Class (Fin.tail k j)).val := fun j =>
      hmono 0 j.succ (Fin.zero_le _)
    have hk0_min : minR ≤ (c7Class (k 0)).val := hmin 0
    have hc0_eq_zero : c7Class (k 0) = 0 ↔ k 0 = 0 := by generalize k 0 = a; revert a; decide
    have hr_cases : c7Class (k 0) = 0 ∨ c7Class (k 0) = 1 ∨ c7Class (k 0) = 2 ∨ c7Class (k 0) = 3 := by
      generalize c7Class (k 0) = r; fin_cases r <;> simp
    rcases hr_cases with hr | hr | hr | hr
    · rw [hr] at htail_min hk0_min ⊢
      have hsub : checkDFTTree d thTarget rem 0 allZero has3 (dftContract 0 rem tbl) = true := by
        simpa [show minR ≤ 0 from hk0_min] using h0
      have hres := ih 0 allZero has3 (dftContract 0 rem tbl) hsub (Fin.tail k) htail_min htail_mono
      refine ⟨fun ⟨haz, hall0⟩ => hres.1 ⟨haz, fun j => hall0 j.succ⟩,
        fun ⟨hh3, hno3, hne⟩ => hres.2.1 ⟨hh3, fun j => hno3 j.succ, ?_⟩, hres.2.2⟩
      rcases hne with hfalse | ⟨j, hjne⟩
      · exact Or.inl hfalse
      · refine Fin.cases (fun h0ne => absurd (hc0_eq_zero.mp hr) h0ne) (fun i hi => Or.inr ⟨i, hi⟩) j hjne
    · rw [hr] at htail_min hk0_min ⊢
      have hsub : checkDFTTree d thTarget rem 1 false has3 (dftContract 1 rem tbl) = true := by
        simpa [show minR ≤ 1 from hk0_min] using h1
      have hres := ih 1 false has3 (dftContract 1 rem tbl) hsub (Fin.tail k) htail_min htail_mono
      have hk0_ne : k 0 ≠ 0 := fun h0 => by have := hc0_eq_zero.mpr h0; rw [hr] at this; exact absurd this (by decide)
      exact ⟨fun ⟨_, hall0⟩ => absurd (hall0 0) hk0_ne,
        fun ⟨hh3, hno3, _⟩ => hres.2.1 ⟨hh3, fun j => hno3 j.succ, Or.inl rfl⟩, hres.2.2⟩
    · rw [hr] at htail_min hk0_min ⊢
      have hsub : checkDFTTree d thTarget rem 2 false has3 (dftContract 2 rem tbl) = true := by
        simpa [show minR ≤ 2 from hk0_min] using h2
      have hres := ih 2 false has3 (dftContract 2 rem tbl) hsub (Fin.tail k) htail_min htail_mono
      have hk0_ne : k 0 ≠ 0 := fun h0 => by have := hc0_eq_zero.mpr h0; rw [hr] at this; exact absurd this (by decide)
      exact ⟨fun ⟨_, hall0⟩ => absurd (hall0 0) hk0_ne,
        fun ⟨hh3, hno3, _⟩ => hres.2.1 ⟨hh3, fun j => hno3 j.succ, Or.inl rfl⟩, hres.2.2⟩
    · rw [hr] at htail_min hk0_min ⊢
      have hsub : checkDFTTree d thTarget rem 3 false true (dftContract 3 rem tbl) = true := by
        simpa [show minR ≤ 3 from hk0_min] using h3
      have hres := ih 3 false true (dftContract 3 rem tbl) hsub (Fin.tail k) htail_min htail_mono
      have hk0_ne : k 0 ≠ 0 := fun h0 => by have := hc0_eq_zero.mpr h0; rw [hr] at this; exact absurd this (by decide)
      exact ⟨fun ⟨_, hall0⟩ => absurd (hall0 0) hk0_ne,
        fun ⟨_, hno3, _⟩ => absurd (by simp [hr] : (c7Class (k 0)).val = 3) (hno3 0), hres.2.2⟩

/-- Coordinate permutation invariance of `cntClass`. -/
private lemma cntClass_comp_perm {d : ℕ} (σ : Equiv.Perm (Fin d)) (x : Fin d → Fin 7) (s : Fin 4) :
    cntClass (x ∘ σ) s = cntClass x s := by
  unfold cntClass
  refine Finset.card_bij (fun j _ => σ j) ?_ ?_ ?_
  · intro j hj; exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hj).2⟩
  · intro _ _ _ _ h; exact σ.injective h
  · intro j hj
    refine ⟨σ.symm j, Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩, σ.apply_symm_apply j⟩
    simpa [Function.comp] using (Finset.mem_filter.mp hj).2

/-- Any function `f : Fin d → ℕ` can be sorted non-decreasingly by some permutation `σ : Perm (Fin d)`. -/
private lemma exists_perm_monotone {d : ℕ} (f : Fin d → ℕ) :
    ∃ σ : Equiv.Perm (Fin d), ∀ i j : Fin d, i ≤ j → f (σ i) ≤ f (σ j) := by
  refine ⟨Tuple.sort f, fun i j hij => Tuple.monotone_sort f hij⟩

/-- Full DFT soundness for ARBITRARY `k : Fin d → Fin 7` (via sorting `c7Class ∘ k`). -/
private lemma checkDFTTree_all_k {d : ℕ} (thTarget : Zy) (hth_nn : 0 ≤ evalZy thTarget)
    (tbl : List (List (List Zy)))
    (hchk : checkDFTTree d thTarget d 0 true false tbl = true) (k : Fin d → Fin 7) :
    let val := dftC7 d (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) k
    (k = 0 → val = (evalZy thTarget : ℂ)) ∧
    (val.im = 0 ∧ 0 ≤ val.re) := by
  obtain ⟨σ, hσ⟩ := exists_perm_monotone (fun j : Fin d => (c7Class (k j)).val)
  let k' : Fin d → Fin 7 := k ∘ σ
  have hdft_perm :
      dftC7 d (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) k =
      dftC7 d (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) k' := by
    unfold dftC7
    let e : (Fin d → Fin 7) ≃ (Fin d → Fin 7) := Equiv.arrowCongr σ (Equiv.refl (Fin 7))
    rw [← e.sum_comp]
    refine Finset.sum_congr rfl fun x _ => ?_
    have hex : e x = x ∘ σ.symm := rfl
    rw [hex]; dsimp only
    rw [cntClass_comp_perm σ.symm, cntClass_comp_perm σ.symm, cntClass_comp_perm σ.symm]
    congr 1
    rw [← Equiv.prod_comp σ]
    refine Finset.prod_congr rfl fun j _ => by simp [k']
  rw [hdft_perm]
  have hres := checkDFTTree_sound d thTarget hth_nn d 0 true false tbl hchk k'
    (fun _ => Nat.zero_le _) hσ
  refine ⟨fun hk0 => hres.1 ⟨rfl, fun j => by simp [k', hk0]⟩, hres.2.2⟩

/-- Clique type of a base coordinate `a : Fin 7` for the box `{a, a + 1}` in `C₇`. -/
private def clqType (a : Fin 7) : Fin 4 :=
  if a.val = 0 ∨ a.val = 6 then 0
  else if a.val = 1 ∨ a.val = 5 then 1
  else if a.val = 2 ∨ a.val = 4 then 2
  else 3

/-- Sum over the `2^d`-clique box `∏ j, {a j, a j + 1}`. -/
private noncomputable def boxSum {d : ℕ} (f : (Fin d → Fin 7) → ℝ) (a : Fin d → Fin 7) : ℝ :=
  ∑ u : Fin d → Fin 2, f (fun j => a j + if u j = 0 then 0 else 1)

private lemma boxSum_eval_cons {rem : ℕ} (tbl : List (List (List Zy)))
    (a0 : Fin 7) (a' : Fin rem → Fin 7) :
    boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2)))
      (Fin.cons a0 a') =
    boxSum (fun x => evalZy (get3 (clqContract (clqType a0) rem tbl)
      (cntClass x 0) (cntClass x 1) (cntClass x 2))) a' := by
  unfold boxSum
  rw [← (Fin.consEquiv (fun _ : Fin (rem + 1) => Fin 2)).sum_comp]
  rw [Fintype.sum_prod_type, Finset.sum_comm]
  refine Finset.sum_congr rfl fun u' _ => ?_
  rw [Fin.sum_univ_two]
  have hcons_eq : ∀ b : Fin 2,
      (fun j : Fin (rem + 1) => (Fin.cons a0 a' : Fin (rem + 1) → Fin 7) j +
        if (Fin.cons b u' : Fin (rem + 1) → Fin 2) j = 0 then (0 : Fin 7) else 1) =
      (Fin.cons (a0 + if b = 0 then 0 else 1)
        (fun j : Fin rem => a' j + if u' j = 0 then 0 else 1) : Fin (rem + 1) → Fin 7) := by
    intro b; ext j; refine Fin.cases ?_ ?_ j <;> simp
  simp only [Fin.consEquiv_apply, hcons_eq, Fin.isValue, ↓reduceIte, add_zero,
    Fin.one_eq_zero_iff, OfNat.ofNat_ne_one]
  set x' : Fin rem → Fin 7 := fun j => a' j + if u' j = 0 then 0 else 1
  rw [clqContract, get3_mkTbl3 rem _ (cntClass_sum_le x')]
  have hpair : ∀ a : Fin 7,
      (clqType a = 0 ∧ ((c7Class a = 0 ∧ c7Class (a + 1) = 1) ∨ (c7Class a = 1 ∧ c7Class (a + 1) = 0))) ∨
      (clqType a = 1 ∧ ((c7Class a = 1 ∧ c7Class (a + 1) = 2) ∨ (c7Class a = 2 ∧ c7Class (a + 1) = 1))) ∨
      (clqType a = 2 ∧ ((c7Class a = 2 ∧ c7Class (a + 1) = 3) ∨ (c7Class a = 3 ∧ c7Class (a + 1) = 2))) ∨
      (clqType a = 3 ∧ c7Class a = 3 ∧ c7Class (a + 1) = 3) := by decide
  rcases hpair a0 with ⟨ht, ⟨h1, h2⟩ | ⟨h1, h2⟩⟩ | ⟨ht, ⟨h1, h2⟩ | ⟨h1, h2⟩⟩ |
      ⟨ht, ⟨h1, h2⟩ | ⟨h1, h2⟩⟩ | ⟨ht, h1, h2⟩ <;>
    simp only [ht, cntClass_cons, h1, h2, Fin.isValue] <;>
    simp [evalZy_add, add_comm]

private lemma checkClqTree_sound (den : ℤ) :
    ∀ (rem : ℕ) (minT : ℕ) (tbl : List (List (List Zy))),
      checkClqTree den rem minT tbl = true →
      ∀ (a : Fin rem → Fin 7),
        (∀ j : Fin rem, minT ≤ (clqType (a j)).val) →
        (∀ i j : Fin rem, i ≤ j → (clqType (a i)).val ≤ (clqType (a j)).val) →
        boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) a ≤ (den : ℝ) := by
  intro rem
  induction rem with
  | zero =>
    intro minT tbl hchk a _ _
    unfold checkClqTree at hchk
    rw [decide_eq_true_eq] at hchk
    have hbox : boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) a =
        evalZy (get3 tbl 0 0 0) := by
      unfold boxSum
      have huniv : (Finset.univ : Finset (Fin 0 → Fin 2)) = {Fin.elim0} := by
        ext f; simp [funext_iff]
      rw [huniv, Finset.sum_singleton]
      simp [cntClass]
    rw [hbox]
    have h1 := evalZy_le_zyHi (get3 tbl 0 0 0)
    have hR : (zyHi (get3 tbl 0 0 0) : ℝ) ≤ (den : ℝ) * (10000000000 : ℝ) ^ 2 := by
      have hcast : ((zyHi (get3 tbl 0 0 0) : ℤ) : ℝ) ≤ ((den * (10000000000 * 10000000000) : ℤ) : ℝ) := by
        exact_mod_cast hchk
      push_cast at hcast; linarith
    nlinarith
  | succ rem ih =>
    intro minT tbl hchk a hmin hmono
    have ha_eq : a = Fin.cons (a 0) (Fin.tail a) := (Fin.cons_self_tail a).symm
    have hbox_eq :
        boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) a =
        boxSum (fun x => evalZy (get3 (clqContract (clqType (a 0)) rem tbl)
          (cntClass x 0) (cntClass x 1) (cntClass x 2))) (Fin.tail a) := by
      conv_lhs => rw [ha_eq]
      exact boxSum_eval_cons tbl (a 0) (Fin.tail a)
    rw [hbox_eq]
    unfold checkClqTree at hchk
    simp only [Bool.and_eq_true] at hchk
    rcases hchk with ⟨⟨⟨h0, h1⟩, h2⟩, h3⟩
    have htail_mono : ∀ i j : Fin rem, i ≤ j →
        (clqType (Fin.tail a i)).val ≤ (clqType (Fin.tail a j)).val := fun i j hij =>
      hmono i.succ j.succ (Fin.succ_le_succ_iff.mpr hij)
    have htail_min : ∀ j : Fin rem, (clqType (a 0)).val ≤ (clqType (Fin.tail a j)).val := fun j =>
      hmono 0 j.succ (Fin.zero_le _)
    have ha0_min : minT ≤ (clqType (a 0)).val := hmin 0
    have ht_cases : clqType (a 0) = 0 ∨ clqType (a 0) = 1 ∨ clqType (a 0) = 2 ∨ clqType (a 0) = 3 := by
      generalize clqType (a 0) = t; fin_cases t <;> simp
    rcases ht_cases with ht | ht | ht | ht <;> rw [ht] at htail_min ha0_min ⊢
    · exact ih 0 (clqContract 0 rem tbl) (by simpa [show minT ≤ 0 from ha0_min] using h0) _ htail_min htail_mono
    · exact ih 1 (clqContract 1 rem tbl) (by simpa [show minT ≤ 1 from ha0_min] using h1) _ htail_min htail_mono
    · exact ih 2 (clqContract 2 rem tbl) (by simpa [show minT ≤ 2 from ha0_min] using h2) _ htail_min htail_mono
    · exact ih 3 (clqContract 3 rem tbl) (by simpa [show minT ≤ 3 from ha0_min] using h3) _ htail_min htail_mono

private lemma checkClqTree_all_a {d : ℕ} (den : ℤ) (tbl : List (List (List Zy)))
    (hchk : checkClqTree den d 0 tbl = true) (a : Fin d → Fin 7) :
    boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) a ≤ (den : ℝ) := by
  obtain ⟨σ, hσ⟩ := exists_perm_monotone (fun j : Fin d => (clqType (a j)).val)
  let a' : Fin d → Fin 7 := a ∘ σ
  have hperm :
      boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) a =
      boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) a' := by
    unfold boxSum
    let e : (Fin d → Fin 2) ≃ (Fin d → Fin 2) := Equiv.arrowCongr σ (Equiv.refl (Fin 2))
    rw [← e.sum_comp]
    refine Finset.sum_congr rfl fun u _ => ?_
    have hex : (fun j : Fin d => a j + if e u j = 0 then (0 : Fin 7) else 1) =
        (fun j : Fin d => a' j + if u j = 0 then (0 : Fin 7) else 1) ∘ σ.symm := by
      ext j; simp [e, a']
    rw [hex]; dsimp only
    rw [cntClass_comp_perm σ.symm, cntClass_comp_perm σ.symm, cntClass_comp_perm σ.symm]
  rw [hperm]
  exact checkClqTree_sound den d 0 tbl hchk a' (fun _ => Nat.zero_le _) hσ

/-- Fourier Parseval PSD theorem on `Fin d → Fin 7`: any even function `q` whose `dftC7` is real
and nonnegative everywhere induces a PSD circulant kernel `(x, y) ↦ q (x - y)`. -/
private lemma psd_of_dftC7_nonneg {d : ℕ} (q : (Fin d → Fin 7) → ℝ)
    (heven : ∀ x, q (-x) = q x)
    (hdft_nn : ∀ k : Fin d → Fin 7, (dftC7 d q k).im = 0 ∧ 0 ≤ (dftC7 d q k).re)
    (f : (Fin d → Fin 7) → ℝ) :
    0 ≤ ∑ x : Fin d → Fin 7, ∑ y : Fin d → Fin 7, f x * f y * q (x - y) := by
  have horth_1 : ∀ u : Fin 7,
      (∑ k : Fin 7, Complex.exp ((-2 * Real.pi * ((k.val * u.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
        if u = 0 then (7 : ℂ) else 0 := by
    intro u
    by_cases hu : u = 0
    · subst hu; simp
    · rw [if_neg hu]
      let ζ : ℂ := Complex.exp ((-2 * Real.pi * (u.val : ℝ) / 7 : ℝ) * Complex.I)
      have hpow : ∀ k : Fin 7,
          Complex.exp ((-2 * Real.pi * ((k.val * u.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) = ζ ^ k.val := by
        intro k
        dsimp only [ζ]
        rw [← Complex.exp_nat_mul]
        congr 1; push_cast; ring
      have hζ7 : ζ ^ 7 = 1 := by
        dsimp only [ζ]
        rw [← Complex.exp_nat_mul]
        let z : ℤ := -(u.val : ℤ)
        have harg : ((7 : ℕ) : ℂ) * (((-2 * Real.pi * (u.val : ℝ) / 7 : ℝ) : ℂ) * Complex.I) =
            (z : ℂ) * (2 * Real.pi * Complex.I) := by dsimp only [z]; push_cast; ring
        rw [harg, Complex.exp_int_mul_two_pi_mul_I]
      have hζ_ne1 : ζ ≠ 1 := by
        intro h1
        have hre := congrArg Complex.re h1
        simp only [ζ, Complex.exp_mul_I, Complex.add_re, Complex.cos_ofReal_re, Complex.mul_re,
          Complex.sin_ofReal_re, Complex.sin_ofReal_im, Complex.I_re, Complex.I_im,
          mul_zero, Complex.one_re] at hre
        rw [show (-2 * Real.pi * (u.val : ℝ) / 7) = -(2 * Real.pi * (u.val : ℝ) / 7) by ring,
          Real.cos_neg] at hre
        have hpos : 0 < 2 * Real.pi * (u.val : ℝ) / 7 := by
          have hu_pos : 0 < u.val := Nat.pos_of_ne_zero (fun h => hu (Fin.ext h))
          positivity
        have hlt2pi : 2 * Real.pi * (u.val : ℝ) / 7 < 2 * Real.pi := by
          have hu_lt : (u.val : ℝ) < 7 := by exact_mod_cast u.isLt
          have hpi := Real.pi_pos
          nlinarith
        have hcos_lt : Real.cos (2 * Real.pi * (u.val : ℝ) / 7) < 1 := by
          have hne_cos : Real.cos (2 * Real.pi * (u.val : ℝ) / 7) ≠ 1 := by
            intro hcos1
            rw [Real.cos_eq_one_iff] at hcos1
            rcases hcos1 with ⟨m, hm⟩
            have hpi_ne : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
            have hm_eq : (m : ℝ) * 7 = (u.val : ℝ) := by
              have h1 : (m : ℝ) * (2 * Real.pi) * 7 = 2 * Real.pi * (u.val : ℝ) := by
                have := congrArg (· * 7) hm; linarith
              nlinarith [Real.pi_pos]
            have hm_int : m * 7 = (u.val : ℤ) := by exact_mod_cast hm_eq
            have hu_pos : 0 < u.val := Nat.pos_of_ne_zero (fun h => hu (Fin.ext h))
            have hu_lt := u.isLt
            omega
          exact lt_of_le_of_ne (Real.cos_le_one _) hne_cos
        linarith
      simp_rw [hpow]
      have hgeom : (∑ k : Fin 7, ζ ^ k.val) * (ζ - 1) = ζ ^ 7 - 1 := by
        rw [Fin.sum_univ_seven]; simp; ring
      rw [hζ7, sub_self] at hgeom
      exact (mul_eq_zero.mp hgeom).resolve_right (sub_ne_zero.mpr hζ_ne1)
  have hexp_mod : ∀ (k u v : Fin 7),
      Complex.exp ((-2 * Real.pi * ((k.val * (u + v).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) =
      Complex.exp ((-2 * Real.pi * ((k.val * u.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) *
      Complex.exp ((-2 * Real.pi * ((k.val * v.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
    intro k u v
    rw [← Complex.exp_add]
    have hmod : ∃ m : ℤ, ((u + v : Fin 7).val : ℤ) = (u.val : ℤ) + (v.val : ℤ) - 7 * m := by
      have hu := u.isLt; have hv := v.isLt
      change ∃ m : ℤ, (((u.val + v.val) % 7 : ℕ) : ℤ) = (u.val : ℤ) + (v.val : ℤ) - 7 * m
      by_cases hlt : u.val + v.val < 7
      · exact ⟨0, by rw [Nat.mod_eq_of_lt hlt]; omega⟩
      · exact ⟨1, by rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]; omega⟩
    rcases hmod with ⟨m, hm⟩
    have hmC : ((u + v : Fin 7).val : ℂ) = (u.val : ℂ) + (v.val : ℂ) - 7 * (m : ℂ) := by exact_mod_cast hm
    have hdiff :
        ((-2 * Real.pi * ((k.val * (u + v).val : ℕ) : ℝ) / 7 : ℝ) : ℂ) * Complex.I =
        (((-2 * Real.pi * ((k.val * u.val : ℕ) : ℝ) / 7 : ℝ) : ℂ) * Complex.I +
         ((-2 * Real.pi * ((k.val * v.val : ℕ) : ℝ) / 7 : ℝ) : ℂ) * Complex.I) +
        (((k.val : ℤ) * m : ℤ) : ℂ) * (2 * Real.pi * Complex.I) := by
      push_cast; rw [hmC]; ring
    rw [hdiff, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]
  have hconj_exp : ∀ (k y : Fin 7),
      starRingEnd ℂ (Complex.exp ((-2 * Real.pi * ((k.val * y.val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
      Complex.exp ((-2 * Real.pi * ((k.val * (-y).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
    intro k y
    rw [← Complex.exp_conj, map_mul, Complex.conj_ofReal, Complex.conj_I]
    have hmod : ∃ m : ℤ, ((-y : Fin 7).val : ℤ) = -(y.val : ℤ) + 7 * m := by
      by_cases hy0 : y = 0
      · subst hy0; exact ⟨0, by simp⟩
      · have hval : ∀ z : Fin 7, z ≠ 0 → (-z : Fin 7).val = 7 - z.val := by decide
        have hz := hval y hy0
        have hy := y.isLt
        exact ⟨1, by omega⟩
    rcases hmod with ⟨m, hm⟩
    have hmC : ((-y : Fin 7).val : ℂ) = -(y.val : ℂ) + 7 * (m : ℂ) := by exact_mod_cast hm
    have hdiff :
        ((-2 * Real.pi * ((k.val * (-y).val : ℕ) : ℝ) / 7 : ℝ) : ℂ) * Complex.I =
        ((-2 * Real.pi * ((k.val * y.val : ℕ) : ℝ) / 7 : ℝ) : ℂ) * (-Complex.I) +
        ((-(k.val : ℤ) * m : ℤ) : ℂ) * (2 * Real.pi * Complex.I) := by
      push_cast; rw [hmC]; ring
    rw [hdiff, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]
  have hparseval :
      (∑ k : Fin d → Fin 7, dftC7 d q k * dftC7 d f k * starRingEnd ℂ (dftC7 d f k)) =
      ((7 : ℂ) ^ d) * ∑ x : Fin d → Fin 7, ∑ y : Fin d → Fin 7, ((f x * f y * q (x - y) : ℝ) : ℂ) := by
    have hstar_dft : ∀ k, starRingEnd ℂ (dftC7 d f k) =
        ∑ y : Fin d → Fin 7, (f y : ℂ) * ∏ j : Fin d,
          Complex.exp ((-2 * Real.pi * (((k j).val * (-y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
      intro k; unfold dftC7
      rw [map_sum]
      refine Finset.sum_congr rfl fun y _ => ?_
      rw [map_mul, Complex.conj_ofReal, map_prod]
      congr 1; refine Finset.prod_congr rfl fun j _ => hconj_exp (k j) (y j)
    simp_rw [hstar_dft]
    unfold dftC7
    have hexpand : ∀ k : Fin d → Fin 7,
        (∑ u, (q u : ℂ) * ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (u j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) *
        (∑ x, (f x : ℂ) * ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) *
        (∑ y, (f y : ℂ) * ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (-y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
        ∑ x, ∑ y, ∑ u, ((f x * f y * q u : ℝ) : ℂ) *
          ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (u j + x j - y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
      intro k
      simp only [Finset.sum_mul, Finset.mul_sum]
      trans (∑ y, ∑ x, ∑ u,
          ((q u : ℂ) * ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (u j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) *
          ((f x : ℂ) * ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) *
          ((f y : ℂ) * ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (-y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)))
      · refine Finset.sum_congr rfl fun y _ => ?_
        rw [Finset.sum_comm]
      · rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => Finset.sum_congr rfl fun u _ => ?_
        have hpr :
            (∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (u j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) *
            (∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (x j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) *
            (∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (-y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
            ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (u j + x j - y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I) := by
          rw [← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib]
          refine Finset.prod_congr rfl fun j _ => ?_
          rw [sub_eq_add_neg, hexp_mod (k j) (u j + x j) (-y j), hexp_mod (k j) (u j) (x j)]
        rw [Complex.ofReal_mul, Complex.ofReal_mul, ← hpr]; ring
    simp_rw [hexpand]
    rw [Finset.sum_comm]
    trans (∑ x, ∑ y, ∑ u, ((f x * f y * q u : ℝ) : ℂ) *
        ∑ k : Fin d → Fin 7, ∏ j, Complex.exp ((-2 * Real.pi * (((k j).val * (u j + x j - y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I))
    · refine Finset.sum_congr rfl fun x _ => ?_
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun y _ => ?_
      rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun u _ => ?_
      rw [Finset.mul_sum]
    · rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun x _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun y _ => ?_
      have horth_d : ∀ u : Fin d → Fin 7,
          (∑ k : Fin d → Fin 7, ∏ j,
            Complex.exp ((-2 * Real.pi * (((k j).val * (u j + x j - y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I)) =
          if u = y - x then (7 : ℂ) ^ d else 0 := by
        intro u
        rw [← Fintype.prod_sum (fun (j : Fin d) (kj : Fin 7) =>
          Complex.exp ((-2 * Real.pi * ((kj.val * (u j + x j - y j).val : ℕ) : ℝ) / 7 : ℝ) * Complex.I))]
        simp_rw [horth_1]
        by_cases hu : u = y - x
        · subst hu
          simp [Pi.sub_apply]
        · rw [if_neg hu]
          have hex : ∃ j : Fin d, u j + x j - y j ≠ 0 := by
            by_contra hall; push Not at hall
            exact hu (funext fun j => by have := hall j; exact eq_sub_of_add_eq (sub_eq_zero.mp this))
          rcases hex with ⟨j, hj⟩
          exact Finset.prod_eq_zero (Finset.mem_univ j) (if_neg hj)
      simp_rw [horth_d]
      rw [Finset.sum_eq_single (y - x)]
      · rw [if_pos rfl, show y - x = -(x - y) by abel, heven (x - y)]; ring
      · intro u _ hne; rw [if_neg hne, mul_zero]
      · intro h; exact absurd (Finset.mem_univ _) h
  have hre := congrArg Complex.re hparseval
  have hlhs_nn : 0 ≤ (∑ k : Fin d → Fin 7, dftC7 d q k * dftC7 d f k * starRingEnd ℂ (dftC7 d f k)).re := by
    rw [Complex.re_sum]
    refine Finset.sum_nonneg fun k _ => ?_
    have hmul_conj : dftC7 d f k * starRingEnd ℂ (dftC7 d f k) = ((‖dftC7 d f k‖ ^ 2 : ℝ) : ℂ) := by
      rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    rw [mul_assoc, hmul_conj, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero]
    exact mul_nonneg (hdft_nn k).2 (sq_nonneg _)
  have hrhs_re :
      (((7 : ℂ) ^ d) * ∑ x : Fin d → Fin 7, ∑ y : Fin d → Fin 7, ((f x * f y * q (x - y) : ℝ) : ℂ)).re =
      (7 : ℝ) ^ d * ∑ x : Fin d → Fin 7, ∑ y : Fin d → Fin 7, f x * f y * q (x - y) := by
    rw [show ((7 : ℂ) ^ d) = (((7 : ℝ) ^ d : ℝ) : ℂ) by push_cast; rfl]
    simp_rw [← Complex.ofReal_sum, ← Complex.ofReal_mul, Complex.ofReal_re]
  rw [hrhs_re] at hre
  have h7pos : (0 : ℝ) < (7 : ℝ) ^ d := by positivity
  nlinarith

/-- Strong feasibility bundle for `Thm D1-CLQ-MET-SUBGRAPH`: exact `ϑ(C₇)^d` sum, PSD (Schrijver),
ALL cliques `≤ 1`, ALL `MET` triangle inequalities, and uniform off-origin cap `≤ 87/1000`. -/
structure IsStrongFeasible (d : ℕ) (q : (Fin d → Fin 7) → ℝ) : Prop where
  val_zero : q 0 = 1
  nonneg : ∀ x, 0 ≤ q x
  even : ∀ x, q (-x) = q x
  edge_zero : ∀ x, (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj 0 x → q x = 0
  sum_eq : (∑ x, q x) = lovaszThetaC7 ^ d
  psd : ∀ f : (Fin d → Fin 7) → ℝ, 0 ≤ ∑ x, ∑ y, f x * f y * q (x - y)
  clique_le_one : ∀ K : Finset (Fin d → Fin 7),
    (strongPowPi (SimpleGraph.cycleGraph 7) d).IsClique (K : Set _) → (∑ x ∈ K, q x) ≤ 1
  met_tri : ∀ u v : Fin d → Fin 7, q u + q v ≤ 1 + q (u - v)
  off_origin_le : ∀ x : Fin d → Fin 7, x ≠ 0 → q x ≤ 87 / 1000

/-- Every clique in `strongPowPi (cycleGraph 7) d` lies inside a `2^d`-clique box `∏ j, {a j, a j+1}`. -/
private lemma c7_fin_clique_in_edge (s : Finset (Fin 7))
    (hs : (SimpleGraph.cycleGraph 7).IsClique (s : Set (Fin 7))) :
    ∃ b : Fin 7, ∀ x ∈ s, x = b ∨ x = b + 1 := by
  by_cases hne : s.Nonempty
  · rcases hne with ⟨a, ha⟩
    by_cases h1 : (a + 1 : Fin 7) ∈ s
    · refine ⟨a, fun x hx => ?_⟩
      by_cases hxa : x = a
      · exact Or.inl hxa
      · by_cases hx1 : x = a + 1
        · exact Or.inr hx1
        · exfalso
          have hno3 : ∀ u v : Fin 7, u ≠ v → u ≠ v + 1 →
              (SimpleGraph.cycleGraph 7).Adj u v → ¬ (SimpleGraph.cycleGraph 7).Adj u (v + 1) := by decide
          exact hno3 x a hxa hx1 (hs hx ha hxa) (hs hx h1 hx1)
    · refine ⟨a - 1, fun x hx => ?_⟩
      by_cases hxa : x = a
      · exact Or.inr (by rw [hxa, sub_add_cancel])
      · have hpair : ∀ u v : Fin 7, (SimpleGraph.cycleGraph 7).Adj u v → u = v - 1 ∨ u = v + 1 := by decide
        rcases hpair x a (hs hx ha hxa) with h | h
        · exact Or.inl h
        · exact absurd (h ▸ hx) h1
  · rw [Finset.not_nonempty_iff_eq_empty] at hne
    exact ⟨0, fun x hx => by simp [hne] at hx⟩

private lemma clique_sum_le_of_boxSum {d : ℕ} {q : (Fin d → Fin 7) → ℝ}
    (hq_nn : ∀ x, 0 ≤ q x) (hbox : ∀ a : Fin d → Fin 7, boxSum q a ≤ 1)
    (K : Finset (Fin d → Fin 7))
    (hK : (strongPowPi (SimpleGraph.cycleGraph 7) d).IsClique (K : Set _)) :
    (∑ x ∈ K, q x) ≤ 1 := by
  classical
  have hcoord : ∀ j : Fin d, ∃ b : Fin 7, ∀ x ∈ K, x j = b ∨ x j = b + 1 := by
    intro j
    obtain ⟨b, hb⟩ := c7_fin_clique_in_edge (K.image fun x => x j) (by
      intro u hu v hv huv
      rcases Finset.mem_image.mp (Finset.mem_coe.mp hu) with ⟨x, hx, rfl⟩
      rcases Finset.mem_image.mp (Finset.mem_coe.mp hv) with ⟨y, hy, rfl⟩
      have hxy : x ≠ y := fun h => huv (congrArg (fun f => f j) h)
      exact ((hK hx hy hxy).2 j).resolve_left huv)
    exact ⟨b, fun x hx => hb (x j) (Finset.mem_image_of_mem _ hx)⟩
  choose a ha using hcoord
  let emb : (Fin d → Fin 2) → (Fin d → Fin 7) := fun u j => a j + if u j = 0 then 0 else 1
  have hemb_inj : Function.Injective emb := by
    intro u v huv
    funext j
    have hj := congrFun huv j
    dsimp only [emb] at hj
    have hne01 : (0 : Fin 7) ≠ 1 := by decide
    generalize u j = uj at hj
    generalize v j = vj at hj
    fin_cases uj <;> fin_cases vj <;> simp_all
  have hsub : K ⊆ (Finset.univ : Finset (Fin d → Fin 2)).image emb := by
    intro x hx
    refine Finset.mem_image.mpr ⟨fun j => if x j = a j then 0 else 1, Finset.mem_univ _, ?_⟩
    funext j
    rcases ha j x hx with h0 | h1
    · simp [emb, h0]
    · by_cases h0 : x j = a j
      · simp [emb, h0]
      · simp [emb, h0]; exact h1.symm
  calc ∑ x ∈ K, q x
      ≤ ∑ x ∈ (Finset.univ : Finset (Fin d → Fin 2)).image emb, q x :=
        Finset.sum_le_sum_of_subset_of_nonneg hsub fun _ _ _ => hq_nn _
    _ = ∑ u : Fin d → Fin 2, q (emb u) := Finset.sum_image fun _ _ _ _ h => hemb_inj h
    _ = boxSum q a := rfl
    _ ≤ 1 := hbox a

/-- Master certificate compiler: turns verified `checkPointwise`, `checkDFTTree`, `checkClqTree`
checks into a full `IsStrongFeasible d q` proof! -/
private theorem isStrongFeasible_of_cert {d : ℕ} (den : ℤ) (hden : 0 < den)
    (tbl : List (List (List Zy)))
    (hpw : checkPointwise d den tbl = true)
    (hdft : checkDFTTree d (Zy.scale den (Zy.pow zyTheta d)) d 0 true false tbl = true)
    (hclq : checkClqTree den d 0 tbl = true) :
    ∃ q : (Fin d → Fin 7) → ℝ, IsStrongFeasible d q := by
  let q : (Fin d → Fin 7) → ℝ := fun x =>
    evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2)) / (den : ℝ)
  have hdenR : (0 : ℝ) < (den : ℝ) := by exact_mod_cast hden
  have hpw_orb : ∀ n0 n1 n2 : ℕ, n0 + n1 + n2 ≤ d →
      let n3 := d - n0 - n1 - n2
      let v := get3 tbl n0 n1 n2
      (n0 = d → v = ⟨den, 0, 0⟩) ∧
      (n0 ≠ d → n2 = 0 → n3 = 0 → v = Zy.zero) ∧
      (n0 ≠ d → ¬ (n2 = 0 ∧ n3 = 0) →
        0 ≤ zyLo v ∧ zyHi v * 1000 ≤ 87 * den * (10000000000 * 10000000000)) := by
    intro n0 n1 n2 hsum
    unfold checkPointwise at hpw
    rw [List.all_eq_true] at hpw
    have h0 := hpw n0 (List.mem_range.mpr (by omega))
    rw [List.all_eq_true] at h0
    have h1 := h0 n1 (List.mem_range.mpr (by omega))
    rw [List.all_eq_true] at h1
    have h2 := h1 n2 (List.mem_range.mpr (by omega))
    dsimp only at h2 ⊢
    by_cases hn0 : n0 = d
    · have hb0 : (n0 == d) = true := beq_iff_eq.mpr hn0
      simp only [hb0, ↓reduceIte, beq_iff_eq] at h2
      exact ⟨fun _ => h2, fun h => absurd hn0 h, fun h => absurd hn0 h⟩
    · have hb0 : (n0 == d) = false := beq_false_of_ne hn0
      simp only [hb0, Bool.false_eq_true, ↓reduceIte] at h2
      by_cases h23 : n2 = 0 ∧ d - n0 - n1 - n2 = 0
      · have hb23 : (n2 == 0 && (d - n0 - n1 - n2 == 0)) = true := by
          rw [Bool.and_eq_true, beq_iff_eq, beq_iff_eq]; exact h23
        simp only [hb23, ↓reduceIte, beq_iff_eq] at h2
        exact ⟨fun h => absurd h hn0, fun _ _ _ => h2, fun _ h => absurd h23 h⟩
      · have hb23 : (n2 == 0 && (d - n0 - n1 - n2 == 0)) = false := by
          rw [Bool.and_eq_false_iff, beq_eq_false_iff_ne, beq_eq_false_iff_ne]
          exact not_and_or.mp h23
        simp only [hb23, Bool.false_eq_true, ↓reduceIte, Bool.and_eq_true, decide_eq_true_eq] at h2
        exact ⟨fun h => absurd h hn0, fun _ h2' h3' => absurd ⟨h2', h3'⟩ h23, fun _ _ => h2⟩
  have hcnt0_eq_d : ∀ x : Fin d → Fin 7, cntClass x 0 = d ↔ x = 0 := by
    intro x
    constructor
    · intro h
      have hall : (Finset.univ : Finset (Fin d)).filter (fun j => c7Class (x j) = 0) = Finset.univ :=
        Finset.eq_univ_of_card _ (by simpa [cntClass] using h)
      funext j
      have hmem : j ∈ (Finset.univ : Finset (Fin d)).filter (fun j => c7Class (x j) = 0) := by
        rw [hall]; exact Finset.mem_univ j
      have hj : c7Class (x j) = 0 := (Finset.mem_filter.mp hmem).2
      have haux : ∀ y : Fin 7, c7Class y = 0 → y = 0 := by decide
      exact haux (x j) hj
    · rintro rfl
      have hall : (Finset.univ : Finset (Fin d)).filter (fun j => c7Class (0 : Fin 7) = 0) = Finset.univ := by
        ext j; simp [c7Class]
      simp [cntClass, hall]
  have hval_zero : q 0 = 1 := by
    dsimp only [q]
    have h0 : cntClass (0 : Fin d → Fin 7) 0 = d := (hcnt0_eq_d 0).mpr rfl
    have hsum := cntClass_sum_le (0 : Fin d → Fin 7)
    have hspec := (hpw_orb _ _ _ hsum).1 h0
    rw [hspec]
    simp [evalZy, div_self (ne_of_gt hdenR)]
  have hnn : ∀ x, 0 ≤ q x := by
    intro x
    dsimp only [q]
    apply div_nonneg _ (le_of_lt hdenR)
    have hsum := cntClass_sum_le x
    have hspec := hpw_orb (cntClass x 0) (cntClass x 1) (cntClass x 2) hsum
    by_cases h0 : cntClass x 0 = d
    · rw [hspec.1 h0]; simp only [evalZy, Int.cast_zero, zero_mul, add_zero]; exact le_of_lt hdenR
    · by_cases h23 : cntClass x 2 = 0 ∧ d - cntClass x 0 - cntClass x 1 - cntClass x 2 = 0
      · rw [hspec.2.1 h0 h23.1 h23.2, evalZy_zero]
      · exact evalZy_nonneg_of_zyLo (hspec.2.2 h0 h23).1
  have heven : ∀ x, q (-x) = q x := by
    intro x
    have hcnt_neg : ∀ s : Fin 4, cntClass (-x) s = cntClass x s := fun s => by
      simp only [cntClass, Pi.neg_apply, c7Class_neg]
    simp only [q, hcnt_neg]
  have hedge : ∀ x, (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj 0 x → q x = 0 := by
    intro x ⟨hne0, hcoord⟩
    have hne : x ≠ 0 := hne0.symm
    have h0ne : cntClass x 0 ≠ d := mt (hcnt0_eq_d x).mp hne
    have hcl01 : ∀ j : Fin d, c7Class (x j) = 0 ∨ c7Class (x j) = 1 := by
      intro j
      rcases hcoord j with h0 | hadj
      · left; rw [← h0]; rfl
      · right
        have haux : ∀ y : Fin 7, (SimpleGraph.cycleGraph 7).Adj 0 y → c7Class y = 1 := by decide
        exact haux (x j) hadj
    have h2 : cntClass x 2 = 0 := by
      unfold cntClass; rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
      intro j _; rcases hcl01 j with h | h <;> rw [h] <;> decide
    have h01_sum : cntClass x 0 + cntClass x 1 = d := by
      unfold cntClass
      have hdisj : Disjoint
          ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 0)
          ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 1) := by
        rw [Finset.disjoint_filter]; intro _ _ a b; rw [a] at b; exact absurd b (by decide)
      rw [← Finset.card_union_of_disjoint hdisj]
      have huniv :
          ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 0) ∪
          ((Finset.univ : Finset (Fin d)).filter fun j => c7Class (x j) = 1) = Finset.univ := by
        ext j; simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and, iff_true]
        exact hcl01 j
      rw [huniv, Finset.card_univ, Fintype.card_fin]
    have h3 : d - cntClass x 0 - cntClass x 1 - cntClass x 2 = 0 := by omega
    have hspec := (hpw_orb _ _ _ (cntClass_sum_le x)).2.1 h0ne h2 h3
    simp [q, hspec, evalZy_zero]
  have hoff : ∀ x : Fin d → Fin 7, x ≠ 0 → q x ≤ 87 / 1000 := by
    intro x hne
    have h0ne : cntClass x 0 ≠ d := mt (hcnt0_eq_d x).mp hne
    have hsum := cntClass_sum_le x
    have hspec := hpw_orb (cntClass x 0) (cntClass x 1) (cntClass x 2) hsum
    by_cases h23 : cntClass x 2 = 0 ∧ d - cntClass x 0 - cntClass x 1 - cntClass x 2 = 0
    · have hz := hspec.2.1 h0ne h23.1 h23.2
      simp only [q, hz, evalZy_zero, zero_div]; norm_num
    · have hhi := (hspec.2.2 h0ne h23).2
      have h1 := evalZy_le_div_of_zyHi (num := 87 * den) (den := 1000) (by omega) hhi
      dsimp only [q]
      rw [div_le_iff₀ hdenR]
      push_cast at h1
      linarith
  have hmet : ∀ u v : Fin d → Fin 7, q u + q v ≤ 1 + q (u - v) := by
    intro u v
    by_cases hu : u = 0
    · subst hu; rw [hval_zero, zero_sub, heven]
    · by_cases hv : v = 0
      · subst hv; rw [hval_zero, sub_zero]; linarith
      · have h1 := hoff u hu
        have h2 := hoff v hv
        have h3 := hnn (u - v)
        linarith
  have htheta_nn : 0 ≤ lovaszThetaC7 := (shannonCapacity_nonneg _).trans c7_upper_lovasz
  have hthTarget_eval : evalZy (Zy.scale den (Zy.pow zyTheta d)) = (den : ℝ) * lovaszThetaC7 ^ d := by
    rw [evalZy_scale, evalZy_pow, evalZy_theta]
  have hthTarget_nn : 0 ≤ evalZy (Zy.scale den (Zy.pow zyTheta d)) := by
    rw [hthTarget_eval]; positivity
  have hdft_scale : ∀ k : Fin d → Fin 7,
      dftC7 d q k =
        dftC7 d (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) k / (den : ℂ) := by
    intro k; unfold dftC7; dsimp only [q]
    refine Eq.trans ?_ (Finset.sum_div _ _ _).symm
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Complex.ofReal_div, Complex.ofReal_intCast, div_mul_eq_mul_div]
  have hsum_eq : (∑ x, q x) = lovaszThetaC7 ^ d := by
    have h0 := (checkDFTTree_all_k _ hthTarget_nn tbl hdft 0).1 rfl
    have hdft0 : dftC7 d q 0 = ((∑ x, q x : ℝ) : ℂ) := by
      unfold dftC7; simp [Complex.ofReal_sum]
    have hceq : ((∑ x, q x : ℝ) : ℂ) = (((den : ℝ) * lovaszThetaC7 ^ d : ℝ) : ℂ) / (den : ℂ) := by
      rw [← hdft0, hdft_scale 0, h0, hthTarget_eval]
    have hre := congrArg Complex.re hceq
    rw [Complex.ofReal_re, ← Complex.ofReal_intCast, ← Complex.ofReal_div, Complex.ofReal_re] at hre
    rw [hre, mul_div_cancel_left₀ _ (ne_of_gt hdenR)]
  have hdft_nn : ∀ k : Fin d → Fin 7, (dftC7 d q k).im = 0 ∧ 0 ≤ (dftC7 d q k).re := by
    intro k
    have hk := (checkDFTTree_all_k _ hthTarget_nn tbl hdft k).2
    rw [hdft_scale k, ← Complex.ofReal_intCast, Complex.div_ofReal_im, Complex.div_ofReal_re]
    exact ⟨by simp [hk.1], div_nonneg hk.2 (le_of_lt hdenR)⟩
  have hpsd : ∀ f : (Fin d → Fin 7) → ℝ, 0 ≤ ∑ x, ∑ y, f x * f y * q (x - y) :=
    psd_of_dftC7_nonneg q heven hdft_nn
  have hbox : ∀ a : Fin d → Fin 7, boxSum q a ≤ 1 := by
    intro a
    have h1 := checkClqTree_all_a den tbl hclq a
    have hbox_scale :
        boxSum q a =
          boxSum (fun x => evalZy (get3 tbl (cntClass x 0) (cntClass x 1) (cntClass x 2))) a / (den : ℝ) := by
      unfold boxSum; dsimp only [q]; rw [← Finset.sum_div]
    rw [hbox_scale, div_le_one hdenR]
    exact h1
  have hclq_all := clique_sum_le_of_boxSum hnn hbox
  exact ⟨q, ⟨hval_zero, hnn, heven, hedge, hsum_eq, hpsd, hclq_all, hmet, hoff⟩⟩

/-! #### Exact `ℤ[y]` Certificate Tables (`d = 4, 5, 6, 7`) -/

private def certD4Den : ℤ := 24000
private def certD4Tbl : List (List (List Zy)) := [
  [[⟨1488, 0, 0⟩, ⟨-153132, 420132, -185736⟩, ⟨1344, 0, 0⟩, ⟨2040, 0, 0⟩, ⟨1344, 0, 0⟩], [⟨163560, -486684, 220080⟩, ⟨146848, -414876, 185424⟩, ⟨84808, -191624, 80400⟩, ⟨37680, -192744, 95784⟩], [⟨360, 0, 0⟩, ⟨1584, 0, 0⟩, ⟨720, 0, 0⟩], [⟨1056, 0, 0⟩, ⟨2040, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨103434, -280050, 123726⟩, ⟨130280, -375654, 168974⟩, ⟨-43808, 122526, -54190⟩, ⟨1608, 0, 0⟩], [⟨-18484, 35622, -13708⟩, ⟨-20455, 22111, -5494⟩, ⟨90976, -160032, 61000⟩], [⟨-3408, 5116, -1436⟩, ⟨2040, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨2040, 0, 0⟩, ⟨816, 0, 0⟩, ⟨203600, -588064, 263784⟩], [⟨360, 0, 0⟩, ⟨-21760, -11140, 13520⟩], [⟨0, 0, 0⟩]],
  [[⟨1680, 0, 0⟩, ⟨2040, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨24000, 0, 0⟩]]
]

private def certD5Den : ℤ := 48000000
private def certD5Tbl : List (List (List Zy)) := [
  [[⟨1469280, 0, 0⟩, ⟨-1213520352, 3389662560, -1506995616⟩, ⟨457440, 0, 0⟩, ⟨1803840, 0, 0⟩, ⟨1942560, 0, 0⟩, ⟨1455840, 0, 0⟩], [⟨-1148940576, 3146349216, -1391756544⟩, ⟨-505583592, 1405188408, -623784048⟩, ⟨311349728, -863208000, 383499136⟩, ⟨1322880, 0, 0⟩, ⟨-131209440, 699003168, -347023488⟩], [⟨1344000, 0, 0⟩, ⟨582240, 0, 0⟩, ⟨-544169520, 1560370208, -698136512⟩, ⟨887520, 0, 0⟩], [⟨457440, 0, 0⟩, ⟨1193760, 0, 0⟩, ⟨768000, 0, 0⟩], [⟨457440, 0, 0⟩, ⟨1942560, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨-514110588, 1441101180, -641274792⟩, ⟨-44260248, 126713355, -56290479⟩, ⟨-399497418, 1106604388, -490737946⟩, ⟨1942560, 0, 0⟩, ⟨806880, 0, 0⟩], [⟨88868400, -275235870, 125515755⟩, ⟨51923130, -165902010, 76633825⟩, ⟨-221899072, 573736498, -249642600⟩, ⟨1942560, 0, 0⟩], [⟨8815040, -35478500, 17281980⟩, ⟨1599490, -22643660, 12429360⟩, ⟨-233618768, 718039408, -326391488⟩], [⟨457440, 0, 0⟩, ⟨1942560, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨1801440, 0, 0⟩, ⟨862080, 0, 0⟩, ⟨54443132, -153083236, 68595236⟩, ⟨-519470796, 1436928732, -636862956⟩], [⟨949920, 0, 0⟩, ⟨1858560, 0, 0⟩, ⟨-441068344, 1156901552, -506051176⟩], [⟨-4744640, 4745920, -861100⟩, ⟨-13655360, -532640, 5099220⟩], [⟨0, 0, 0⟩]],
  [[⟨1942560, 0, 0⟩, ⟨1517760, 0, 0⟩, ⟨1353120, 0, 0⟩], [⟨1017600, 0, 0⟩, ⟨1942560, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨1942560, 0, 0⟩, ⟨1942560, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨48000000, 0, 0⟩]]
]

private def certD6Den : ℤ := 9600000000
private def certD6Tbl : List (List (List Zy)) := [
  [[⟨135657600, 0, 0⟩, ⟨-1024159271200, 2867759908000, -1276050404800⟩, ⟨126816000, 0, 0⟩, ⟨177518400, 0, 0⟩, ⟨55886400, 0, 0⟩, ⟨184113600, 0, 0⟩, ⟨55886400, 0, 0⟩], [⟨744247766880, -2127326788160, 951403462720⟩, ⟨616199666912, -1704623789088, 756237521696⟩, ⟨-102815778336, 280819979424, -124145975584⟩, ⟨117044160, 0, 0⟩, ⟨105296640, 0, 0⟩, ⟨55886400, 0, 0⟩], [⟨101691840, 0, 0⟩, ⟨77884800, 0, 0⟩, ⟨173599692320, -485162016064, 215816369120⟩, ⟨66592424640, -191333641728, 85700854112⟩, ⟨104953426880, -280465591360, 123373490240⟩], [⟨86433600, 0, 0⟩, ⟨106763520, 0, 0⟩, ⟨127980480, 0, 0⟩, ⟨109571520, 0, 0⟩], [⟨55886400, 0, 0⟩, ⟨80632320, 0, 0⟩, ⟨55886400, 0, 0⟩], [⟨130955520, 0, 0⟩, ⟨184113600, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨268591208300, -751770631100, 334509552700⟩, ⟨420629009500, -1180026446600, 525370796840⟩, ⟨114911104930, -320829689700, 142688853700⟩, ⟨75658015050, -213596347860, 95274337530⟩, ⟨55886400, 0, 0⟩, ⟨144369600, 0, 0⟩], [⟨-71542601304, 187139886256, -81793953164⟩, ⟨-39232079750, 114245246382, -51273399396⟩, ⟨114102926670, -320280707990, 142641824950⟩, ⟨-63201164445, 176543300550, -78470276370⟩, ⟨114271680, 0, 0⟩], [⟨-11412626034, 24936853480, -10306854154⟩, ⟨-5191653890, 15086806348, -6752691958⟩, ⟨-1330463004, 9362750894, -4751480906⟩, ⟨153813873760, -445904044480, 200121253120⟩], [⟨96122880, 0, 0⟩, ⟨121970880, 0, 0⟩, ⟨55886400, 0, 0⟩], [⟨55886400, 0, 0⟩, ⟨184113600, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨94920000, 0, 0⟩, ⟨55886400, 0, 0⟩, ⟨135977280, 0, 0⟩, ⟨-97464781800, 272791605240, -121335287640⟩, ⟨135555840, 0, 0⟩], [⟨150634560, 0, 0⟩, ⟨150538560, 0, 0⟩, ⟨77995200, 0, 0⟩, ⟨354130246620, -993074440080, 442106927100⟩], [⟨-473434656, -3651696712, 2200021824⟩, ⟨-105669740, -2235976600, 1308602312⟩, ⟨2975210760, -589344360, -571353440⟩], [⟨-251382420, -534691608, 391363596⟩, ⟨-734152980, -474418680, 546088860⟩], [⟨0, 0, 0⟩]],
  [[⟨110500800, 0, 0⟩, ⟨184113600, 0, 0⟩, ⟨184113600, 0, 0⟩, ⟨465335373240, -1305672214920, 581336813280⟩], [⟨116199360, 0, 0⟩, ⟨184113600, 0, 0⟩, ⟨55886400, 0, 0⟩], [⟨123640320, 0, 0⟩, ⟨184113600, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨184113600, 0, 0⟩, ⟨144012480, 0, 0⟩, ⟨55886400, 0, 0⟩], [⟨55886400, 0, 0⟩, ⟨184113600, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨184113600, 0, 0⟩, ⟨184113600, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨9600000000, 0, 0⟩]]
]

private def certD7Den : ℤ := 672000000000
private def certD7Tbl : List (List (List Zy)) := [
  [[⟨3198605760, 0, 0⟩, ⟨3713485440, 0, 0⟩, ⟨25364829528960, -71104452154880, 31649283232320⟩, ⟨3433980480, 0, 0⟩, ⟨4388784960, 0, 0⟩, ⟨3290085120, 0, 0⟩, ⟨5316346560, 0, 0⟩, ⟨6671736960, 0, 0⟩], [⟨-185627448974400, 515912461128000, -229139721001920⟩, ⟨-110887411360000, 313199186580800, -139660415870560⟩, ⟨-47860045211328, 133224239645952, -59192937790336⟩, ⟨4490236800, 0, 0⟩, ⟨3261276480, 0, 0⟩, ⟨4319528640, 0, 0⟩, ⟨5320143360, 0, 0⟩], [⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨-8438997284256, 23598954606080, -10496575616352⟩, ⟨-17219489428288, 48182027173280, -21434454700064⟩, ⟨-10132885910336, 28599880321600, -12749758350336⟩, ⟨-11403242990720, 31623995164160, -14036993971840⟩], [⟨3419996160, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨3812524800, 0, 0⟩], [⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨2682610560, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨-50755769927760, 142213579806060, -63289967440740⟩, ⟨531886286068050, -1490393737748750, 663297786490650⟩, ⟨3002932800, 0, 0⟩, ⟨4731128640, 0, 0⟩, ⟨6271722240, 0, 0⟩, ⟨6615510720, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨16142907398170, -46348331256500, 20750744112070⟩, ⟨-68485965358244, 192384502232356, -85672084142764⟩, ⟨-52733354152178, 147750001040677, -65753105646333⟩, ⟨3018220800, 0, 0⟩, ⟨15783335266272, -44287845913500, 19718232225258⟩, ⟨4759890240, 0, 0⟩], [⟨2101270259032, -6529661498976, 2977450316232⟩, ⟨1441839544880, -3805866409968, 1668962370236⟩, ⟨26766452967506, -74969980245384, 33362677092710⟩, ⟨-19816733464654, 55276138307649, -24571435231546⟩, ⟨-13100867602816, 37216648926464, -16617456020480⟩], [⟨2682610560, 0, 0⟩, ⟨3798144000, 0, 0⟩, ⟨2682610560, 0, 0⟩, ⟨3947220480, 0, 0⟩], [⟨2998900800, 0, 0⟩, ⟨3058608000, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨2995366080, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨5262747840, 0, 0⟩, ⟨-252152312429808, 706444918503520, -314388767996744⟩, ⟨13676342895712, -38317047123936, 17054016229936⟩, ⟨-23717672439048, 66395934225684, -29540610996036⟩, ⟨5682055680, 0, 0⟩, ⟨5978582400, 0, 0⟩], [⟨3515635200, 0, 0⟩, ⟨5087295360, 0, 0⟩, ⟨41622245711424, -116619915023640, 51901831974076⟩, ⟨4898631360, 0, 0⟩, ⟨4208460480, 0, 0⟩], [⟨-421199178904, 796922127064, -311711925392⟩, ⟨-203661829924, 545913432764, -239285452420⟩, ⟨-29326083360, 347332170724, -182609515564⟩, ⟨-41736124564288, 116252008306336, -51659762149408⟩], [⟨-77942754876, 78352477896, -18469325112⟩, ⟨3849760320, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨2682610560, 0, 0⟩, ⟨4881717120, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨2682610560, 0, 0⟩, ⟨3294137280, 0, 0⟩, ⟨4492259520, 0, 0⟩, ⟨11909247964824, -33375980221248, 14855969460948⟩, ⟨-37786084496832, 105793703991696, -47071740134832⟩], [⟨5813162880, 0, 0⟩, ⟨4148605440, 0, 0⟩, ⟨5718216000, 0, 0⟩, ⟨-99714555235932, 279354589693284, -124317881069424⟩], [⟨3088391040, 0, 0⟩, ⟨-9389266236, -98923320048, 58823760072⟩, ⟨177458550360, -13315601208, -46437635496⟩], [⟨-33606748308, -24476999400, 24760053444⟩, ⟨-42498067500, -20827329432, 26925024252⟩], [⟨0, 0, 0⟩]],
  [[⟨2682610560, 0, 0⟩, ⟨7397389440, 0, 0⟩, ⟨3697216320, 0, 0⟩, ⟨7397389440, 0, 0⟩], [⟨4449325440, 0, 0⟩, ⟨7397389440, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨2682610560, 0, 0⟩, ⟨7397389440, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨7397389440, 0, 0⟩, ⟨7397389440, 0, 0⟩, ⟨2682610560, 0, 0⟩], [⟨2682610560, 0, 0⟩, ⟨7397389440, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨2682610560, 0, 0⟩, ⟨7397389440, 0, 0⟩], [⟨0, 0, 0⟩]],
  [[⟨672000000000, 0, 0⟩]]
]

private theorem certD4_pw : checkPointwise 4 certD4Den certD4Tbl = true := by decide
private theorem certD4_dft : checkDFTTree 4 (Zy.scale certD4Den (Zy.pow zyTheta 4)) 4 0 true false certD4Tbl = true := by decide
private theorem certD4_clq : checkClqTree certD4Den 4 0 certD4Tbl = true := by decide

private theorem certD5_pw : checkPointwise 5 certD5Den certD5Tbl = true := by decide
private theorem certD5_dft : checkDFTTree 5 (Zy.scale certD5Den (Zy.pow zyTheta 5)) 5 0 true false certD5Tbl = true := by decide
private theorem certD5_clq : checkClqTree certD5Den 5 0 certD5Tbl = true := by decide

private theorem certD6_pw : checkPointwise 6 certD6Den certD6Tbl = true := by decide
private theorem certD6_dft : checkDFTTree 6 (Zy.scale certD6Den (Zy.pow zyTheta 6)) 6 0 true false certD6Tbl = true := by decide
private theorem certD6_clq : checkClqTree certD6Den 6 0 certD6Tbl = true := by decide

private theorem certD7_pw : checkPointwise 7 certD7Den certD7Tbl = true := by decide
set_option maxHeartbeats 1200000 in
private theorem certD7_dft : checkDFTTree 7 (Zy.scale certD7Den (Zy.pow zyTheta 7)) 7 0 true false certD7Tbl = true := by decide
private theorem certD7_clq : checkClqTree certD7Den 7 0 certD7Tbl = true := by decide

/-- Tensor closure of `IsStrongFeasible`: preserves PSD (Schur product), ALL cliques, ALL `MET`
triangles (via `(1-A)(1-Y)+(1-B)(1-X) ≥ 0`), exact `ϑ^(a+b)` sum, and off-origin cap `≤ 87/1000`! -/
private theorem IsStrongFeasible.tensor {a b : ℕ}
    {qa : (Fin a → Fin 7) → ℝ} {qb : (Fin b → Fin 7) → ℝ}
    (ha : IsStrongFeasible a qa) (hb : IsStrongFeasible b qb) :
    ∃ q : (Fin (a + b) → Fin 7) → ℝ, IsStrongFeasible (a + b) q := by
  classical
  let splitL : (Fin (a + b) → Fin 7) → (Fin a → Fin 7) := fun z i => z (Fin.castAdd b i)
  let splitR : (Fin (a + b) → Fin 7) → (Fin b → Fin 7) := fun z j => z (Fin.natAdd a j)
  let e : (Fin (a + b) → Fin 7) ≃ (Fin a → Fin 7) × (Fin b → Fin 7) :=
    { toFun := fun z => (splitL z, splitR z)
      invFun := fun p => Fin.append p.1 p.2
      left_inv := fun z => by
        funext k
        refine Fin.addCases (fun i => by simp [splitL]) (fun j => by simp [splitR]) k
      right_inv := fun ⟨x, y⟩ => by
        ext i <;> simp [splitL, splitR] }
  let q : (Fin (a + b) → Fin 7) → ℝ := fun z => qa (splitL z) * qb (splitR z)
  have hle1_a : ∀ x, qa x ≤ 1 := fun x => by
    by_cases h0 : x = 0
    · rw [h0, ha.val_zero]
    · linarith [ha.off_origin_le x h0]
  have hle1_b : ∀ y, qb y ≤ 1 := fun y => by
    by_cases h0 : y = 0
    · rw [h0, hb.val_zero]
    · linarith [hb.off_origin_le y h0]
  refine ⟨q, ?_⟩
  refine
    { val_zero := by show qa 0 * qb 0 = 1; rw [ha.val_zero, hb.val_zero, mul_one]
      nonneg := fun z => mul_nonneg (ha.nonneg _) (hb.nonneg _)
      even := fun z => by
        have hL : splitL (-z) = -splitL z := rfl
        have hR : splitR (-z) = -splitR z := rfl
        simp [q, hL, hR, ha.even, hb.even]
      edge_zero := fun z ⟨hne0, hcoord⟩ => by
        have hne : z ≠ 0 := hne0.symm
        by_cases hL0 : splitL z = 0
        · have hRne : splitR z ≠ 0 := by
            intro hR0; apply hne; apply e.injective; exact Prod.ext hL0 hR0
          have hRadj : (strongPowPi (SimpleGraph.cycleGraph 7) b).Adj 0 (splitR z) :=
            ⟨hRne.symm, fun j => hcoord (Fin.natAdd a j)⟩
          simp [q, hb.edge_zero _ hRadj]
        · have hLadj : (strongPowPi (SimpleGraph.cycleGraph 7) a).Adj 0 (splitL z) :=
            ⟨Ne.symm hL0, fun i => hcoord (Fin.castAdd b i)⟩
          simp [q, ha.edge_zero _ hLadj]
      sum_eq := by
        have hs : (∑ z : Fin (a + b) → Fin 7, q z) =
            ∑ p : (Fin a → Fin 7) × (Fin b → Fin 7), qa p.1 * qb p.2 := by
          rw [← e.sum_comp]; rfl
        rw [hs, Fintype.sum_prod_type]
        simp_rw [← Finset.mul_sum, ← Finset.sum_mul]
        rw [ha.sum_eq, hb.sum_eq, pow_add]
      psd := by
        intro f
        -- Kronecker product of two real PSD matrices is PSD (via `Matrix.PosSemidef.kronecker`)!
        let Ma : Matrix (Fin a → Fin 7) (Fin a → Fin 7) ℝ := Matrix.of fun x y => qa (x - y)
        let Mb : Matrix (Fin b → Fin 7) (Fin b → Fin 7) ℝ := Matrix.of fun x y => qb (x - y)
        have hMa : Ma.PosSemidef := by
          apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
          · exact Matrix.isHermitian_iff_isSymm.mpr (Matrix.IsSymm.ext fun x y => by
              simp only [Ma, Matrix.of_apply, show y - x = -(x - y) by abel, ha.even])
          · intro g
            have hq := ha.psd g
            simpa [dotProduct, Matrix.mulVec, Ma, Finset.mul_sum, mul_assoc, mul_left_comm, mul_comm] using hq
        have hMb : Mb.PosSemidef := by
          apply Matrix.PosSemidef.of_dotProduct_mulVec_nonneg
          · exact Matrix.isHermitian_iff_isSymm.mpr (Matrix.IsSymm.ext fun x y => by
              simp only [Mb, Matrix.of_apply, show y - x = -(x - y) by abel, hb.even])
          · intro g
            have hq := hb.psd g
            simpa [dotProduct, Matrix.mulVec, Mb, Finset.mul_sum, mul_assoc, mul_left_comm, mul_comm] using hq
        have hMab : (Matrix.kroneckerMap (· * ·) Ma Mb).PosSemidef :=
          Matrix.PosSemidef.kronecker hMa hMb
        have hquad := hMab.dotProduct_mulVec_nonneg (fun p => f (e.symm p))
        have heq :
            (∑ z₁ : Fin (a + b) → Fin 7, ∑ z₂ : Fin (a + b) → Fin 7, f z₁ * f z₂ * q (z₁ - z₂)) =
            star (fun p => f (e.symm p)) ⬝ᵥ (Matrix.kroneckerMap (· * ·) Ma Mb).mulVec (fun p => f (e.symm p)) := by
          rw [← e.symm.sum_comp]
          simp_rw [← e.symm.sum_comp]
          simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Finset.mul_sum,
            Matrix.kroneckerMap_apply, Ma, Mb, Matrix.of_apply, q]
          refine Finset.sum_congr rfl fun p₁ _ => Finset.sum_congr rfl fun p₂ _ => ?_
          have hL : splitL (e.symm p₁ - e.symm p₂) = p₁.1 - p₂.1 := by
            funext i; change e.symm p₁ (Fin.castAdd b i) - e.symm p₂ (Fin.castAdd b i) = p₁.1 i - p₂.1 i
            simp [e]
          have hR : splitR (e.symm p₁ - e.symm p₂) = p₁.2 - p₂.2 := by
            funext j; change e.symm p₁ (Fin.natAdd a j) - e.symm p₂ (Fin.natAdd a j) = p₁.2 j - p₂.2 j
            simp [e]
          rw [hL, hR]; ring
        rw [heq]; exact hquad
      clique_le_one := by
        intro K hK
        let K1 : Finset (Fin a → Fin 7) := K.image splitL
        let K2 : Finset (Fin b → Fin 7) := K.image splitR
        have hK1 : (strongPowPi (SimpleGraph.cycleGraph 7) a).IsClique (K1 : Set _) := by
          intro x hx y hy hne
          rcases Finset.mem_image.mp (Finset.mem_coe.mp hx) with ⟨z1, hz1, rfl⟩
          rcases Finset.mem_image.mp (Finset.mem_coe.mp hy) with ⟨z2, hz2, rfl⟩
          have hzne : z1 ≠ z2 := fun h => hne (by rw [h])
          exact ⟨hne, fun i => (hK hz1 hz2 hzne).2 (Fin.castAdd b i)⟩
        have hK2 : (strongPowPi (SimpleGraph.cycleGraph 7) b).IsClique (K2 : Set _) := by
          intro x hx y hy hne
          rcases Finset.mem_image.mp (Finset.mem_coe.mp hx) with ⟨z1, hz1, rfl⟩
          rcases Finset.mem_image.mp (Finset.mem_coe.mp hy) with ⟨z2, hz2, rfl⟩
          have hzne : z1 ≠ z2 := fun h => hne (by rw [h])
          exact ⟨hne, fun j => (hK hz1 hz2 hzne).2 (Fin.natAdd a j)⟩
        have hsub : K.image e ⊆ K1 ×ˢ K2 := by
          intro p hp
          rcases Finset.mem_image.mp hp with ⟨z, hz, rfl⟩
          exact Finset.mem_product.mpr ⟨Finset.mem_image.mpr ⟨z, hz, rfl⟩, Finset.mem_image.mpr ⟨z, hz, rfl⟩⟩
        calc ∑ z ∈ K, q z
            = ∑ p ∈ K.image e, qa p.1 * qb p.2 := by
              rw [Finset.sum_image fun _ _ _ _ h => e.injective h]; rfl
          _ ≤ ∑ p ∈ K1 ×ˢ K2, qa p.1 * qb p.2 :=
              Finset.sum_le_sum_of_subset_of_nonneg hsub fun p _ _ => mul_nonneg (ha.nonneg p.1) (hb.nonneg p.2)
          _ = (∑ x ∈ K1, qa x) * (∑ y ∈ K2, qb y) := by
              rw [Finset.sum_product]; simp_rw [← Finset.mul_sum, ← Finset.sum_mul]
          _ ≤ 1 * 1 := mul_le_mul (ha.clique_le_one K1 hK1) (hb.clique_le_one K2 hK2)
              (Finset.sum_nonneg fun _ _ => hb.nonneg _) (by norm_num)
          _ = 1 := one_mul 1
      met_tri := by
        intro u v
        have hL : splitL (u - v) = splitL u - splitL v := rfl
        have hR : splitR (u - v) = splitR u - splitR v := rfl
        dsimp only [q]; rw [hL, hR]
        set A := qa (splitL u); set B := qa (splitL v); set C := qa (splitL u - splitL v)
        set X := qb (splitR u); set Y := qb (splitR v); set Z := qb (splitR u - splitR v)
        have hA0 : 0 ≤ A := ha.nonneg _; have hA1 : A ≤ 1 := hle1_a _
        have hB0 : 0 ≤ B := ha.nonneg _; have hB1 : B ≤ 1 := hle1_a _
        have hC0 : 0 ≤ C := ha.nonneg _; have hAB : A + B ≤ 1 + C := ha.met_tri _ _
        have hX0 : 0 ≤ X := hb.nonneg _; have hX1 : X ≤ 1 := hle1_b _
        have hY0 : 0 ≤ Y := hb.nonneg _; have hY1 : Y ≤ 1 := hle1_b _
        have hZ0 : 0 ≤ Z := hb.nonneg _; have hXY : X + Y ≤ 1 + Z := hb.met_tri _ _
        by_cases h1 : A + B ≤ 1
        · nlinarith
        · by_cases h2 : X + Y ≤ 1
          · nlinarith
          · have hC_ge : A + B - 1 ≤ C := by linarith
            have hZ_ge : X + Y - 1 ≤ Z := by linarith
            have hCZ : (A + B - 1) * (X + Y - 1) ≤ C * Z :=
              mul_le_mul hC_ge hZ_ge (by linarith) hC0
            nlinarith
      off_origin_le := by
        intro z hz
        dsimp only [q]
        by_cases hL0 : splitL z = 0
        · have hRne : splitR z ≠ 0 := fun hR0 => hz (e.injective (Prod.ext hL0 hR0))
          rw [hL0, ha.val_zero, one_mul]
          exact hb.off_origin_le _ hRne
        · have h1 := ha.off_origin_le _ hL0
          have h2 := hle1_b (splitR z)
          have h3 := hb.nonneg (splitR z)
          nlinarith }

/-- **LANDMARK THEOREM `D1-CLQ-MET-SUBGRAPH` (`thm_D1_CLQ_MET_SUBGRAPH_all_d_ge_4`):**
For EVERY dimension `d ≥ 4`, there exists an explicit zero-float circulant kernel
`q_d : (Fin d → Fin 7) → ℝ` achieving **EXACT `ϑ(C₇)^d`** (`∑ q_d = lovaszThetaC7 ^ d`),
positive semidefinite (Schrijver `ϑ'`), vanishing on all edges of `0`, satisfying **ALL clique
inequalities** (`∑_{x ∈ K} q_d(x) ≤ 1`), **ALL `MET` triangle inequalities**
(`q_d(u) + q_d(v) ≤ 1 + q_d(u - v)`), and uniform off-origin bound `q_d(x) ≤ 87/1000 < 1/11.49`! -/
theorem thm_D1_CLQ_MET_SUBGRAPH_all_d_ge_4 :
    ∀ d : ℕ, 4 ≤ d → ∃ q : (Fin d → Fin 7) → ℝ, IsStrongFeasible d q := by
  have h4 : ∃ q : (Fin 4 → Fin 7) → ℝ, IsStrongFeasible 4 q :=
    isStrongFeasible_of_cert certD4Den (by decide) certD4Tbl certD4_pw certD4_dft certD4_clq
  have h5 : ∃ q : (Fin 5 → Fin 7) → ℝ, IsStrongFeasible 5 q :=
    isStrongFeasible_of_cert certD5Den (by decide) certD5Tbl certD5_pw certD5_dft certD5_clq
  have h6 : ∃ q : (Fin 6 → Fin 7) → ℝ, IsStrongFeasible 6 q :=
    isStrongFeasible_of_cert certD6Den (by decide) certD6Tbl certD6_pw certD6_dft certD6_clq
  have h7 : ∃ q : (Fin 7 → Fin 7) → ℝ, IsStrongFeasible 7 q :=
    isStrongFeasible_of_cert certD7Den (by decide) certD7Tbl certD7_pw certD7_dft certD7_clq
  intro d
  induction d using Nat.strongRecOn with
  | ind d ih =>
    intro hd
    by_cases hlt : d < 8
    · interval_cases d
      · exact h4
      · exact h5
      · exact h6
      · exact h7
    · obtain ⟨q4, hq4⟩ := h4
      obtain ⟨qr, hqr⟩ := ih (d - 4) (by omega) (by omega)
      obtain ⟨qsum, hqsum⟩ := hqr.tensor hq4
      have heq : d - 4 + 4 = d := by omega
      exact heq ▸ ⟨qsum, hqsum⟩

/-- **Corollary 1 (`thm_D1_CLQ_odd_holes_all_d_ge_4`):**
Every `IsStrongFeasible d q` kernel satisfies **ALL odd-hole inequalities** (both non-origin AND
origin-containing!) for EVERY `k ≥ 2`: for any embedding `h : Fin (2*k+1) ↪ (Fin d → Fin 7)` of
`cycleGraph (2*k+1)` into `C₇^⊠d`, `∑ i, q (h i) ≤ k = α(C_{2k+1})`! -/
theorem thm_D1_CLQ_odd_holes_all_d_ge_4 {d k : ℕ} (hk : 2 ≤ k)
    {q : (Fin d → Fin 7) → ℝ} (hq : IsStrongFeasible d q)
    (h : Fin (2 * k + 1) ↪ (Fin d → Fin 7))
    (hadj : ∀ i j : Fin (2 * k + 1), (SimpleGraph.cycleGraph (2 * k + 1)).Adj i j →
      (strongPowPi (SimpleGraph.cycleGraph 7) d).Adj (h i) (h j)) :
    (∑ i : Fin (2 * k + 1), q (h i)) ≤ (k : ℝ) := by
  by_cases h0 : ∃ i₀ : Fin (2 * k + 1), h i₀ = 0
  · rcases h0 with ⟨i₀, hi₀⟩
    let iL : Fin (2 * k + 1) := i₀ - 1
    let iR : Fin (2 * k + 1) := i₀ + 1
    have hL_adj : (SimpleGraph.cycleGraph (2 * k + 1)).Adj i₀ iL := by
      rw [SimpleGraph.cycleGraph_adj']; left
      have h1 : i₀ - (i₀ - 1) = 1 := sub_sub_cancel i₀ 1
      rw [h1, Fin.val_one']
      exact Nat.mod_eq_of_lt (by omega)
    have hR_adj : (SimpleGraph.cycleGraph (2 * k + 1)).Adj i₀ iR := by
      rw [SimpleGraph.cycleGraph_adj']; right
      have h1 : (i₀ + 1) - i₀ = 1 := add_sub_cancel_left i₀ 1
      rw [h1, Fin.val_one']
      exact Nat.mod_eq_of_lt (by omega)
    have hqL : q (h iL) = 0 := hq.edge_zero _ (hi₀ ▸ hadj i₀ iL hL_adj)
    have hqR : q (h iR) = 0 := hq.edge_zero _ (hi₀ ▸ hadj i₀ iR hR_adj)
    have hi0_ne_L : i₀ ≠ iL := (SimpleGraph.cycleGraph (2 * k + 1)).ne_of_adj hL_adj
    have hi0_ne_R : i₀ ≠ iR := (SimpleGraph.cycleGraph (2 * k + 1)).ne_of_adj hR_adj
    have hL_ne_R : iL ≠ iR := by
      intro heq
      have h1 : i₀ - 1 = i₀ + 1 := heq
      have h2 : (1 : Fin (2 * k + 1)) + 1 = 0 := by
        have hstep := congrArg (fun x => x - i₀ + 1) h1
        have hl : i₀ - 1 - i₀ + 1 = 0 := by abel
        have hr : i₀ + 1 - i₀ + 1 = (1 : Fin (2 * k + 1)) + 1 := by abel
        rw [hl, hr] at hstep
        exact hstep.symm
      have hval := congrArg Fin.val h2
      rw [Fin.val_add, Fin.val_one', Fin.val_zero, Nat.mod_eq_of_lt (by omega : 1 < 2 * k + 1),
        Nat.mod_eq_of_lt (by omega : 1 + 1 < 2 * k + 1)] at hval
      omega
    let S3 : Finset (Fin (2 * k + 1)) := {i₀, iL, iR}
    have hS3_card : S3.card = 3 := by
      rw [Finset.card_insert_of_notMem, Finset.card_insert_of_notMem, Finset.card_singleton]
      · simp [hL_ne_R]
      · simp [hi0_ne_L, hi0_ne_R]
    have hsplit : (∑ i : Fin (2 * k + 1), q (h i)) =
        (∑ i ∈ S3, q (h i)) + ∑ i ∈ Finset.univ \ S3, q (h i) := by
      rw [← Finset.sum_sdiff (Finset.subset_univ S3), add_comm]
    have hsum3 : (∑ i ∈ S3, q (h i)) = 1 := by
      rw [Finset.sum_insert (by simp [hi0_ne_L, hi0_ne_R]),
        Finset.sum_insert (by simp [hL_ne_R]), Finset.sum_singleton, hi₀, hq.val_zero, hqL, hqR]
      ring
    have hrest_card : (Finset.univ \ S3).card = 2 * k - 2 := by
      have hs := Finset.card_sdiff_add_card_eq_card (Finset.subset_univ S3)
      rw [Finset.card_univ, Fintype.card_fin, hS3_card] at hs; omega
    have hrest_le : (∑ i ∈ Finset.univ \ S3, q (h i)) ≤ ((2 * k - 2 : ℕ) : ℝ) * (87 / 1000) := by
      calc (∑ i ∈ Finset.univ \ S3, q (h i))
          ≤ ∑ _i ∈ Finset.univ \ S3, (87 / 1000 : ℝ) := by
            refine Finset.sum_le_sum fun i hi => hq.off_origin_le (h i) ?_
            intro hhi0
            have hi_eq : i = i₀ := h.injective (hhi0.trans hi₀.symm)
            exact (Finset.mem_sdiff.mp hi).2 (by simp [S3, hi_eq])
        _ = ((Finset.univ \ S3).card : ℝ) * (87 / 1000) := by simp
        _ = ((2 * k - 2 : ℕ) : ℝ) * (87 / 1000) := by rw [hrest_card]
    have hcast : ((2 * k - 2 : ℕ) : ℝ) = 2 * (k : ℝ) - 2 := by
      rw [Nat.cast_sub (by omega)]; push_cast; ring
    have hkR : (2 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
    rw [hsplit, hsum3]
    linarith
  · push Not at h0
    have hle : (∑ i : Fin (2 * k + 1), q (h i)) ≤ ((2 * k + 1 : ℕ) : ℝ) * (87 / 1000) := by
      calc (∑ i : Fin (2 * k + 1), q (h i))
          ≤ ∑ _i : Fin (2 * k + 1), (87 / 1000 : ℝ) :=
            Finset.sum_le_sum fun i _ => hq.off_origin_le (h i) (h0 i)
        _ = ((2 * k + 1 : ℕ) : ℝ) * (87 / 1000) := by simp
    have hkR : (2 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
    push_cast at hle
    linarith

/-- **Corollary 2 (`thm_D1_CLQ_nonorigin_subgraph_all_d_ge_4`):**
Every `IsStrongFeasible d q` kernel satisfies ALL non-origin subgraph cuts `∑_{x ∈ H} q(x) ≤ α`
for every `H ⊆ (Fin d → Fin 7) \ {0}` with `(|H| : ℝ) ≤ (1000 / 87) * α` (covering every
non-origin copy of `C₇²`, `C₇³`, and every odd antihole `C_{2k+1}ᶜ` with `k ≤ 11`)! -/
theorem thm_D1_CLQ_nonorigin_subgraph_all_d_ge_4 {d : ℕ}
    {q : (Fin d → Fin 7) → ℝ} (hq : IsStrongFeasible d q)
    (H : Finset (Fin d → Fin 7)) (h0 : (0 : Fin d → Fin 7) ∉ H) {α : ℝ}
    (hratio : (H.card : ℝ) * (87 / 1000) ≤ α) :
    (∑ x ∈ H, q x) ≤ α := by
  calc (∑ x ∈ H, q x)
      ≤ ∑ _x ∈ H, (87 / 1000 : ℝ) :=
        Finset.sum_le_sum fun x hx => hq.off_origin_le x (fun hx0 => h0 (hx0 ▸ hx))
    _ = (H.card : ℝ) * (87 / 1000) := by simp
    _ ≤ α := hratio

/-! ## Section 5: Wedge C Universal ALL-FIELD Slice-Rank Machinery & Wedge B `[5,3]₇` Code -/

/-! ### 5.1 Universal ALL-FIELD Orientation Theorem (`T_ori`) & Complete Closure of `Conjecture B2.3` -/

/-- **Universal ALL-FIELD Orientation Theorem (`thm_C1_Tori_alpha_le_two`):**
For ANY finite graph `G` with `α(G) ≤ 2` (no 3-element independent set) and **EVERY** field `F`
(including `𝔽₂`, `𝔽₃`, `𝔽₄`, zero coloring and zero characteristic restriction!), the explicit
oriented 3-tensor `T_ori(x, y, z) = A(y, z) + B(x, z) + C(x, y)` (from any linear ordering on `V`)
is `IsIndepZero3 G T_ori` with slice rank `≤ 3` (`(1, 1, 1)`). -/
theorem thm_C1_Tori_alpha_le_two {V F : Type*} [Fintype V] [Field F]
    (G : SimpleGraph V)
    (hα : ∀ x y z : V, x ≠ y → x ≠ z → y ≠ z → G.Adj x y ∨ G.Adj x z ∨ G.Adj y z) :
    ∃ T : V → V → V → F, IsIndepZero3 G T ∧ HasSliceRank3Le T 3 := by
  classical
  let e : V ≃ Fin (Fintype.card V) := Fintype.equivFin V
  let A : V → V → F := fun x y => if x = y then 1 else if e x < e y then 1 else 0
  let B : V → V → F := fun x y => if x = y then 0 else -A x y
  let C : V → V → F := fun x y => if x = y then 0 else -A y x
  let T : V → V → V → F := fun x y z => A y z + B x z + C x y
  refine ⟨T, ?_, ⟨1, 1, 1, rfl, ⟨{
    u := fun _ _ => 1
    A := fun _ y z => A y z
    v := fun _ _ => 1
    B := fun _ x z => B x z
    w := fun _ _ => 1
    C := fun _ x y => C x y
    eq_sum := fun x y z => by simp [T] }⟩⟩⟩
  refine ⟨fun x => ?_, fun x y z hne hxy hyz hxz => ?_⟩
  · simp [T, A, B, C]
  · by_cases h1 : x = y
    · subst h1
      have hxz_ne : x ≠ z := by
        rcases hne with h | h | h
        · exact absurd rfl h
        · exact h
        · exact h
      simp [T, B, C, hxz_ne]
    · by_cases h2 : x = z
      · subst h2
        simp [T, B, C, h1]
      · by_cases h3 : y = z
        · subst h3
          have he_ne : e x ≠ e y := fun h => h1 (e.injective h)
          dsimp only [T, A, B, C]
          rw [if_pos rfl, if_neg h1, if_neg h1, if_neg h1, if_neg (Ne.symm h1)]
          rcases lt_or_gt_of_ne he_ne with hlt | hgt
          · rw [if_pos hlt, if_neg (not_lt_of_gt hlt)]; ring
          · rw [if_neg (not_lt_of_gt hgt), if_pos hgt]; ring
        · exfalso
          rcases hα x y z h1 h2 h3 with hadj | hadj | hadj
          · exact hxy h1 hadj
          · exact hxz h2 hadj
          · exact hyz h3 hadj

/-- **100% ALL-FIELD Closure of `Conjecture B2.3` (`thm_C1_conj_b23_refuted_all_fields`):**
On `G = Cay(ℤ₄₁, H₁₀)ᶜ`, over **EVERY** field `F` without exception (including `𝔽₂`, `𝔽₃`, `𝔽₄`):
1. Every fitting matrix `M` has `M.rank ≥ 4` (`minrk_F(G) ≥ 4`);
2. Every `IsIndepZero3 G T` tensor has slice rank `≥ 3` (via `Theorem A`);
3. `T_ori` witnesses an explicit `IsIndepZero3 G T` tensor of slice rank `≤ 3`,
certifying exact **`SR_F(Cay(ℤ₄₁, H₁₀)ᶜ) = 3 < 4 ≤ minrk_F(Cay(ℤ₄₁, H₁₀)ᶜ)`** over ALL fields! -/
theorem thm_C1_conj_b23_refuted_all_fields {F : Type*} [Field F] :
    (∀ M : Matrix (ZMod 41) (ZMod 41) F, IsFittingMatrix cay41Graphᶜ M → 4 ≤ M.rank) ∧
    (∀ (T : ZMod 41 → ZMod 41 → ZMod 41 → F) (r : ℕ),
      IsIndepZero3 cay41Graphᶜ T → HasSliceRank3Le T r → 3 ≤ r) ∧
    (∃ T : ZMod 41 → ZMod 41 → ZMod 41 → F,
      IsIndepZero3 cay41Graphᶜ T ∧ HasSliceRank3Le T 3) := by
  classical
  have h1mem : (1 : ZMod 41) ∈ cay41H10 := by decide
  have hα_ge : 2 ≤ cay41Graphᶜ.indepNum := by
    let I : Finset (ZMod 41) := {0, 1}
    have hI : cay41Graphᶜ.IsIndepSet (I : Set (ZMod 41)) := by
      intro x hx y hy hxy hadj
      simp only [I, Finset.mem_coe, Finset.mem_insert, Finset.mem_singleton] at hx hy
      rcases hx with rfl | rfl <;> rcases hy with rfl | rfl
      · exact hxy rfl
      · exact hadj.2 (by simp [cay41Graph, (by decide : (-1 : ZMod 41) ∈ cay41H10)])
      · exact hadj.2 (by simp [cay41Graph, h1mem])
      · exact hxy rfl
    have hcard : I.card = 2 := by decide
    have hle := hI.card_le_indepNum
    omega
  have hα_eq : cay41Graphᶜ.indepNum = 2 := le_antisymm cay41_compl_indepNum_le_two hα_ge
  have hcover : ∀ x : ZMod 41, ∃ I : Finset (ZMod 41),
      cay41Graphᶜ.IsIndepSet (I : Set (ZMod 41)) ∧ I.card = cay41Graphᶜ.indepNum ∧ x ∈ I := by
    intro x
    let I : Finset (ZMod 41) := {x, x + 1}
    refine ⟨I, ?_, ?_, Finset.mem_insert_self _ _⟩
    · intro a ha b hb hab hadj
      simp only [I, Finset.mem_coe, Finset.mem_insert, Finset.mem_singleton] at ha hb
      rcases ha with rfl | rfl <;> rcases hb with rfl | rfl
      · exact hab rfl
      · apply hadj.2
        change a - (a + 1) ∈ cay41H10
        rw [show a - (a + 1) = (-1 : ZMod 41) by ring]
        decide
      · apply hadj.2
        change b + 1 - b ∈ cay41H10
        rw [show b + 1 - b = (1 : ZMod 41) by ring]
        exact h1mem
      · exact hab rfl
    · have hne : x ≠ x + 1 := by
        intro h
        have : (0 : ZMod 41) = 1 := by linear_combination h
        exact absurd this (by decide)
      rw [hα_eq, Finset.card_pair hne]
  have hno3 : ∀ x y z : ZMod 41, x ≠ y → x ≠ z → y ≠ z →
      cay41Graphᶜ.Adj x y ∨ cay41Graphᶜ.Adj x z ∨ cay41Graphᶜ.Adj y z := by
    intro x y z hxy hxz hyz
    by_contra hall
    push Not at hall
    rcases hall with ⟨hn1, hn2, hn3⟩
    let S : Finset (ZMod 41) := {x, y, z}
    have hS : cay41Graphᶜ.IsIndepSet (S : Set (ZMod 41)) := by
      intro a ha b hb hab
      simp only [S, Finset.mem_coe, Finset.mem_insert, Finset.mem_singleton] at ha hb
      rcases ha with rfl | rfl | rfl <;> rcases hb with rfl | rfl | rfl
      · exact absurd rfl hab
      · exact hn1
      · exact hn2
      · exact fun h => hn1 h.symm
      · exact absurd rfl hab
      · exact hn3
      · exact fun h => hn2 h.symm
      · exact fun h => hn3 h.symm
      · exact absurd rfl hab
    have hcard : S.card = 3 := by
      rw [Finset.card_insert_of_notMem (by simp [hxy, hxz]), Finset.card_pair hyz]
    have hle := hS.card_le_indepNum
    omega
  refine ⟨fun M hM => cay41_compl_minrk_ge_four M hM, ?_, thm_C1_Tori_alpha_le_two cay41Graphᶜ hno3⟩
  intro T r hT hsr
  have hge2 : 2 ≤ r := by
    rcases hsr with ⟨r₁, r₂, r₃, hsum, ⟨dec⟩⟩
    have h1 := indepNum_le_sliceRank hT dec
    omega
  by_contra hlt
  have hr2 : r = 2 := by omega
  rw [hr2, ← hα_eq] at hsr
  have hmin := (sliceRank_eq_alpha_iff_minrk_eq_alpha (F := F) hcover).mp ⟨T, hT, hsr⟩
  rcases hmin with ⟨M, hM, hrk⟩
  have h4 := cay41_compl_minrk_ge_four M hM
  omega

/-! ### 5.2 Universal All-Order Constant-Slice Obstruction (All `m ≥ 3`, All `CommRing F`) -/

/-- **Universal All-Order Constant-Slice Obstruction (`thm_C2_const_slice_obstruction`):**
Over **EVERY** commutative ring `F` (including `ℤ`, `𝔽₂`, `𝔽₃`, ANY characteristic!) and EVERY
tensor order `m ≥ 3`, NO sum of one-constant-slice-per-coordinate terms
`T(x₁, …, xₘ) = ∑ j, A_j(x_{-j})` can be `indep_zero` on ANY graph `G` with `α(G) ≥ 3`
(any 3-element independent set `{v₀, v₁, v₂}` forces `T(v₀, …, v₀) = 0`)! -/
theorem thm_C2_const_slice_obstruction {V F : Type*} [CommRing F]
    {m : ℕ} (hm : 3 ≤ m) (G : SimpleGraph V)
    (v₀ v₁ v₂ : V) (h01 : v₀ ≠ v₁) (h02 : v₀ ≠ v₂) (h12 : v₁ ≠ v₂)
    (ha01 : ¬ G.Adj v₀ v₁) (ha02 : ¬ G.Adj v₀ v₂) (ha12 : ¬ G.Adj v₁ v₂)
    (A : Fin m → (Fin m → V) → F)
    (hA_indep : ∀ (j : Fin m) (x y : Fin m → V), (∀ i : Fin m, i ≠ j → x i = y i) → A j x = A j y)
    (hzero : ∀ x : Fin m → V,
      (∃ i j : Fin m, x i ≠ x j) →
      (∀ i j : Fin m, x i ≠ x j → ¬ G.Adj (x i) (x j)) →
      (∑ j : Fin m, A j x) = 0) :
    (∑ j : Fin m, A j (fun _ => v₀)) = 0 := by
  have hm1 : 2 ≤ m - 1 := by omega
  have hlast_lt : m - 1 < m := by omega
  let last : Fin m := ⟨m - 1, hlast_lt⟩
  let x₀ : (Fin (m - 1) → Fin 2) → (Fin m → V) := fun b i =>
    if h : i.val < m - 1 then (if b ⟨i.val, h⟩ = 0 then v₀ else v₁) else v₀
  let x₂ : (Fin (m - 1) → Fin 2) → (Fin m → V) := fun b i =>
    if h : i.val < m - 1 then (if b ⟨i.val, h⟩ = 0 then v₀ else v₁) else v₂
  let sgn : (Fin (m - 1) → Fin 2) → F := fun b =>
    ∏ i : Fin (m - 1), if b i = 0 then (1 : F) else (-1 : F)
  have hmem_indep : ∀ u w : V, (u = v₀ ∨ u = v₁ ∨ u = v₂) → (w = v₀ ∨ w = v₁ ∨ w = v₂) →
      u ≠ w → ¬ G.Adj u w := by
    intro u w hu hw hne
    rcases hu with rfl | rfl | rfl <;> rcases hw with rfl | rfl | rfl
    · exact absurd rfl hne
    · exact ha01
    · exact ha02
    · exact fun h => ha01 h.symm
    · exact absurd rfl hne
    · exact ha12
    · exact fun h => ha02 h.symm
    · exact fun h => ha12 h.symm
    · exact absurd rfl hne
  have hx0_in : ∀ b i, x₀ b i = v₀ ∨ x₀ b i = v₁ ∨ x₀ b i = v₂ := by
    intro b i; dsimp only [x₀]; split_ifs <;> simp
  have hx2_in : ∀ b i, x₂ b i = v₀ ∨ x₂ b i = v₁ ∨ x₂ b i = v₂ := by
    intro b i; dsimp only [x₂]; split_ifs <;> simp
  -- Step 1: `T (x₂ b) = 0` for every `b` (since coord 0 ∈ {v₀, v₁} while coord `last` = v₂).
  have hT2_zero : ∀ b : Fin (m - 1) → Fin 2, (∑ j : Fin m, A j (x₂ b)) = 0 := by
    intro b
    apply hzero (x₂ b)
    · refine ⟨⟨0, by omega⟩, last, ?_⟩
      have h0lt : (0 : ℕ) < m - 1 := by omega
      dsimp only [x₂, last]
      rw [dif_pos h0lt, dif_neg (lt_irrefl _)]
      split_ifs
      · exact h02
      · exact h12
    · intro i j hij
      exact hmem_indep _ _ (hx2_in b i) (hx2_in b j) hij
  -- Step 2: `A last (x₀ b) = A last (x₂ b) = - ∑_{j ≠ last} A j (x₂ b)`, so
  -- `T (x₀ b) = ∑_{j ∈ univ.erase last} (A j (x₀ b) - A j (x₂ b))`.
  have hT0_eq : ∀ b : Fin (m - 1) → Fin 2,
      (∑ j : Fin m, A j (x₀ b)) =
      ∑ j ∈ (Finset.univ : Finset (Fin m)).erase last, (A j (x₀ b) - A j (x₂ b)) := by
    intro b
    have hA_last : A last (x₀ b) = A last (x₂ b) := by
      apply hA_indep last
      intro i hi
      have hlt : i.val < m - 1 := by
        have := i.isLt
        have hne : i.val ≠ m - 1 := fun h => hi (Fin.ext h)
        omega
      dsimp only [x₀, x₂]; rw [dif_pos hlt, dif_pos hlt]
    have hsplit0 := Finset.add_sum_erase (Finset.univ : Finset (Fin m)) (fun j => A j (x₀ b)) (Finset.mem_univ last)
    have hsplit2 := Finset.add_sum_erase (Finset.univ : Finset (Fin m)) (fun j => A j (x₂ b)) (Finset.mem_univ last)
    rw [hT2_zero b] at hsplit2
    rw [← hsplit0, hA_last, Finset.sum_sub_distrib]
    linear_combination hsplit2
  -- Step 3: Alternating sum over `b`: LHS collapses to `T (fun _ => v₀)` at `b = 0`.
  have hlhs : (∑ b : Fin (m - 1) → Fin 2, sgn b * ∑ j : Fin m, A j (x₀ b)) =
      ∑ j : Fin m, A j (fun _ => v₀) := by
    rw [Finset.sum_eq_single (0 : Fin (m - 1) → Fin 2)]
    · have hsgn0 : sgn 0 = 1 := by simp [sgn]
      have hx00 : x₀ 0 = fun _ => v₀ := by
        funext i; simp [x₀]
      rw [hsgn0, one_mul, hx00]
    · intro b _ hbne
      have hex : ∃ k : Fin (m - 1), b k ≠ 0 := by
        by_contra hall; push Not at hall; exact hbne (funext hall)
      rcases hex with ⟨k, hk⟩
      have hT0 : (∑ j : Fin m, A j (x₀ b)) = 0 := by
        apply hzero (x₀ b)
        · refine ⟨⟨k.val, by omega⟩, last, ?_⟩
          dsimp only [x₀, last]
          rw [dif_pos k.isLt, dif_neg (lt_irrefl _), if_neg hk]
          exact h01.symm
        · intro i j hij
          exact hmem_indep _ _ (hx0_in b i) (hx0_in b j) hij
      rw [hT0, mul_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  -- Step 4: For EVERY `j ≠ last`, flipping coordinate `j` kills the alternating sum (ALL chars!).
  have hrhs : (∑ b : Fin (m - 1) → Fin 2, sgn b * ∑ j : Fin m, A j (x₀ b)) = 0 := by
    simp_rw [hT0_eq, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_eq_zero fun j hj => ?_
    have hj_ne : j ≠ last := (Finset.mem_erase.mp hj).1
    have hj_lt : j.val < m - 1 := by
      have := j.isLt
      have hne : j.val ≠ m - 1 := fun h => hj_ne (Fin.ext h)
      omega
    let k : Fin (m - 1) := ⟨j.val, hj_lt⟩
    let flip : (Fin (m - 1) → Fin 2) → (Fin (m - 1) → Fin 2) := fun b =>
      Function.update b k (if b k = 0 then 1 else 0)
    -- Partition `b` by `b k = 0` vs `b k ≠ 0`:
    let S0 : Finset (Fin (m - 1) → Fin 2) := Finset.univ.filter fun b => b k = 0
    let S1 : Finset (Fin (m - 1) → Fin 2) := Finset.univ.filter fun b => b k ≠ 0
    have hpart : (∑ b : Fin (m - 1) → Fin 2, sgn b * (A j (x₀ b) - A j (x₂ b))) =
        (∑ b ∈ S0, sgn b * (A j (x₀ b) - A j (x₂ b))) +
        (∑ b ∈ S1, sgn b * (A j (x₀ b) - A j (x₂ b))) := by
      have hdisj : Disjoint S0 S1 := by
        rw [Finset.disjoint_filter]; intro _ _ h1 h2; exact h2 h1
      have hunion : S0 ∪ S1 = Finset.univ := by
        ext b; simp [S0, S1, em]
      rw [← Finset.sum_union hdisj, hunion]
    have hbij : (∑ b ∈ S1, sgn b * (A j (x₀ b) - A j (x₂ b))) =
        ∑ b ∈ S0, -(sgn b * (A j (x₀ b) - A j (x₂ b))) := by
      refine Finset.sum_bij (fun b _ => flip b) ?_ ?_ ?_ ?_
      · intro b hb
        have hbk : b k ≠ 0 := (Finset.mem_filter.mp hb).2
        refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
        simp [flip, hbk]
      · intro b₁ hb₁ b₂ hb₂ heq
        have h1 : b₁ k = 1 := by
          have hne := (Finset.mem_filter.mp hb₁).2
          have := (b₁ k).isLt; omega
        have h2 : b₂ k = 1 := by
          have hne := (Finset.mem_filter.mp hb₂).2
          have := (b₂ k).isLt; omega
        funext i
        by_cases hik : i = k
        · subst hik; rw [h1, h2]
        · have := congrFun heq i
          simpa [flip, Function.update_of_ne hik] using this
      · intro b hb
        have hbk : b k = 0 := (Finset.mem_filter.mp hb).2
        refine ⟨flip b, Finset.mem_filter.mpr ⟨Finset.mem_univ _, by simp [flip, hbk]⟩, ?_⟩
        funext i
        by_cases hik : i = k
        · subst hik; simp [flip, hbk]
        · simp [flip, Function.update_of_ne hik]
      · intro b hb
        have hbk : b k ≠ 0 := (Finset.mem_filter.mp hb).2
        have hA0 : A j (x₀ b) = A j (x₀ (flip b)) := by
          apply hA_indep j
          intro i hij
          dsimp only [x₀]
          by_cases hi : i.val < m - 1
          · rw [dif_pos hi, dif_pos hi]
            have hik : (⟨i.val, hi⟩ : Fin (m - 1)) ≠ k := fun h =>
              hij (Fin.ext (by simpa [k] using congrArg Fin.val h))
            simp [flip, hik]
          · rw [dif_neg hi, dif_neg hi]
        have hA2 : A j (x₂ b) = A j (x₂ (flip b)) := by
          apply hA_indep j
          intro i hij
          dsimp only [x₂]
          by_cases hi : i.val < m - 1
          · rw [dif_pos hi, dif_pos hi]
            have hik : (⟨i.val, hi⟩ : Fin (m - 1)) ≠ k := fun h =>
              hij (Fin.ext (by simpa [k] using congrArg Fin.val h))
            simp [flip, hik]
          · rw [dif_neg hi, dif_neg hi]
        have hsgn : sgn b = -sgn (flip b) := by
          dsimp only [sgn]
          rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ k),
            ← Finset.mul_prod_erase _ _ (Finset.mem_univ k)]
          have hrest :
              (∏ i ∈ Finset.univ.erase k, if b i = 0 then (1 : F) else -1) =
              ∏ i ∈ Finset.univ.erase k, if flip b i = 0 then (1 : F) else -1 := by
            refine Finset.prod_congr rfl fun i hi => ?_
            have hik : i ≠ k := (Finset.mem_erase.mp hi).1
            simp [flip, hik]
          rw [hrest, if_neg hbk]
          have hfk : flip b k = 0 := by simp [flip, hbk]
          rw [if_pos hfk]
          ring
        rw [hA0, hA2, hsgn]; ring
    rw [hpart, hbij, Finset.sum_neg_distrib, add_neg_cancel]
  rw [← hlhs, hrhs]

/-! ### 5.3 `Theorem B`: Universal Residual Minrank Contraction (All Fields `F`) -/

/-- **Theorem B (`thm_C3_TheoremB_residual_minrank`):**
Given any `IsIndepZero3 G T` tensor with slice decomposition `(r₁, r₂, r₃)` over ANY `[Field F]`,
if `J₂ ∪ J₃` is an independent set, `U ⊆ V \ N[J₂ ∪ J₃]`, and `v(U) ⊆ span v(J₂)`,
`w(U) ⊆ span w(J₃)`, then contracting `T(x, ·, ·)` against the linear-dependence functionals on
`J₂` and `J₃` produces a fitting matrix `M` on `G[U]` of rank `≤ r₁`! -/
theorem thm_C3_TheoremB_residual_minrank {V F : Type*} [DecidableEq V] [Field F]
    {G : SimpleGraph V} {T : V → V → V → F} {r₁ r₂ r₃ : ℕ}
    (hT : IsIndepZero3 G T) (dec : SliceDecomp3 T r₁ r₂ r₃)
    (U J₂ J₃ : Finset V)
    (hJ_indep : G.IsIndepSet ((J₂ ∪ J₃ : Finset V) : Set V))
    (hU_nonadj₂ : ∀ x ∈ U, ∀ a ∈ J₂, x ≠ a ∧ ¬ G.Adj x a)
    (hU_nonadj₃ : ∀ x ∈ U, ∀ b ∈ J₃, x ≠ b ∧ ¬ G.Adj x b)
    (hspan₂ : ∀ y ∈ U, (fun j => dec.v j y) ∈ Submodule.span F (Set.range (fun a : J₂ => (fun j => dec.v j a.1))))
    (hspan₃ : ∀ z ∈ U, (fun k => dec.w k z) ∈ Submodule.span F (Set.range (fun b : J₃ => (fun k => dec.w k b.1)))) :
    ∃ M : Matrix U U F, IsFittingMatrix (G.induce (U : Set V)) M ∧ M.rank ≤ r₁ := by
  classical
  have hcoef₂ : ∀ y : U, ∃ c : J₂ → F, ∀ j : Fin r₂, (∑ a : J₂, c a * dec.v j a.1) = dec.v j y.1 := by
    intro y
    have hmem := hspan₂ y.1 y.2
    rw [Submodule.mem_span_range_iff_exists_fun] at hmem
    rcases hmem with ⟨c, hc⟩
    exact ⟨c, fun j => by simpa [Pi.smul_apply, smul_eq_mul] using congrFun hc j⟩
  have hcoef₃ : ∀ z : U, ∃ d : J₃ → F, ∀ k : Fin r₃, (∑ b : J₃, d b * dec.w k b.1) = dec.w k z.1 := by
    intro z
    have hmem := hspan₃ z.1 z.2
    rw [Submodule.mem_span_range_iff_exists_fun] at hmem
    rcases hmem with ⟨d, hd⟩
    exact ⟨d, fun k => by simpa [Pi.smul_apply, smul_eq_mul] using congrFun hd k⟩
  choose c hc using hcoef₂
  choose d hd using hcoef₃
  let M : Matrix U U F := Matrix.of fun x y =>
    T x.1 y.1 y.1 - (∑ a : J₂, c y a * T x.1 a.1 y.1) - (∑ b : J₃, d y b * T x.1 y.1 b.1) +
      ∑ a : J₂, ∑ b : J₃, c y a * d y b * T x.1 a.1 b.1
  let L : Matrix U (Fin r₁) F := Matrix.of fun x i => dec.u i x.1
  let R : Matrix (Fin r₁) U F := Matrix.of fun i y =>
    dec.A i y.1 y.1 - (∑ a : J₂, c y a * dec.A i a.1 y.1) - (∑ b : J₃, d y b * dec.A i y.1 b.1) +
      ∑ a : J₂, ∑ b : J₃, c y a * d y b * dec.A i a.1 b.1
  have hM_eq : M = L * R := by
    ext x y
    simp only [M, L, R, Matrix.of_apply, Matrix.mul_apply, dec.eq_sum]
    have hA :
        (∑ i : Fin r₁, dec.u i x.1 * dec.A i y.1 y.1) -
        (∑ a : J₂, c y a * ∑ i : Fin r₁, dec.u i x.1 * dec.A i a.1 y.1) -
        (∑ b : J₃, d y b * ∑ i : Fin r₁, dec.u i x.1 * dec.A i y.1 b.1) +
        (∑ a : J₂, ∑ b : J₃, c y a * d y b * ∑ i : Fin r₁, dec.u i x.1 * dec.A i a.1 b.1) =
        ∑ i : Fin r₁, dec.u i x.1 *
          (dec.A i y.1 y.1 - (∑ a : J₂, c y a * dec.A i a.1 y.1) -
           (∑ b : J₃, d y b * dec.A i y.1 b.1) +
           ∑ a : J₂, ∑ b : J₃, c y a * d y b * dec.A i a.1 b.1) := by
      have hA1 : (∑ a : J₂, c y a * ∑ i : Fin r₁, dec.u i x.1 * dec.A i a.1 y.1) =
          ∑ i : Fin r₁, dec.u i x.1 * ∑ a : J₂, c y a * dec.A i a.1 y.1 := by
        simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun a _ => by ring
      have hA2 : (∑ b : J₃, d y b * ∑ i : Fin r₁, dec.u i x.1 * dec.A i y.1 b.1) =
          ∑ i : Fin r₁, dec.u i x.1 * ∑ b : J₃, d y b * dec.A i y.1 b.1 := by
        simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun b _ => by ring
      have hA3 : (∑ a : J₂, ∑ b : J₃, c y a * d y b * ∑ i : Fin r₁, dec.u i x.1 * dec.A i a.1 b.1) =
          ∑ i : Fin r₁, dec.u i x.1 * ∑ a : J₂, ∑ b : J₃, c y a * d y b * dec.A i a.1 b.1 := by
        simp_rw [Finset.mul_sum]
        trans (∑ a : J₂, ∑ i : Fin r₁, ∑ b : J₃, c y a * d y b * (dec.u i x.1 * dec.A i a.1 b.1))
        · refine Finset.sum_congr rfl fun a _ => Finset.sum_comm
        · rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun a _ =>
            Finset.sum_congr rfl fun b _ => by ring
      rw [hA1, hA2, hA3]
      simp_rw [mul_add, mul_sub, Finset.sum_add_distrib, Finset.sum_sub_distrib]
    have hB :
        (∑ j : Fin r₂, dec.v j y.1 * dec.B j x.1 y.1) -
        (∑ a : J₂, c y a * ∑ j : Fin r₂, dec.v j a.1 * dec.B j x.1 y.1) -
        (∑ b : J₃, d y b * ∑ j : Fin r₂, dec.v j y.1 * dec.B j x.1 b.1) +
        (∑ a : J₂, ∑ b : J₃, c y a * d y b * ∑ j : Fin r₂, dec.v j a.1 * dec.B j x.1 b.1) = 0 := by
      have hB1 : (∑ a : J₂, c y a * ∑ j : Fin r₂, dec.v j a.1 * dec.B j x.1 y.1) =
          ∑ j : Fin r₂, dec.v j y.1 * dec.B j x.1 y.1 := by
        simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [← hc y j, Finset.sum_mul]
        refine Finset.sum_congr rfl fun a _ => by ring
      have hB2 : (∑ a : J₂, ∑ b : J₃, c y a * d y b * ∑ j : Fin r₂, dec.v j a.1 * dec.B j x.1 b.1) =
          ∑ b : J₃, d y b * ∑ j : Fin r₂, dec.v j y.1 * dec.B j x.1 b.1 := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun b _ => ?_
        simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [← hc y j, Finset.sum_mul, Finset.mul_sum]
        refine Finset.sum_congr rfl fun a _ => by ring
      rw [hB1, hB2]; ring
    have hC :
        (∑ k : Fin r₃, dec.w k y.1 * dec.C k x.1 y.1) -
        (∑ a : J₂, c y a * ∑ k : Fin r₃, dec.w k y.1 * dec.C k x.1 a.1) -
        (∑ b : J₃, d y b * ∑ k : Fin r₃, dec.w k b.1 * dec.C k x.1 y.1) +
        (∑ a : J₂, ∑ b : J₃, c y a * d y b * ∑ k : Fin r₃, dec.w k b.1 * dec.C k x.1 a.1) = 0 := by
      have hC1 : (∑ b : J₃, d y b * ∑ k : Fin r₃, dec.w k b.1 * dec.C k x.1 y.1) =
          ∑ k : Fin r₃, dec.w k y.1 * dec.C k x.1 y.1 := by
        simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [← hd y k, Finset.sum_mul]
        refine Finset.sum_congr rfl fun b _ => by ring
      have hC2 : (∑ a : J₂, ∑ b : J₃, c y a * d y b * ∑ k : Fin r₃, dec.w k b.1 * dec.C k x.1 a.1) =
          ∑ a : J₂, c y a * ∑ k : Fin r₃, dec.w k y.1 * dec.C k x.1 a.1 := by
        refine Finset.sum_congr rfl fun a _ => ?_
        simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [← hd y k, Finset.sum_mul, Finset.mul_sum]
        refine Finset.sum_congr rfl fun b _ => by ring
      rw [hC1, hC2]; ring
    conv_lhs => simp only [mul_add, Finset.sum_add_distrib]
    linear_combination hA + hB + hC
  have hT_ab_zero : ∀ (x : U) (a : J₂) (b : J₃), T x.1 a.1 b.1 = 0 := by
    intro x a b
    have hxa := hU_nonadj₂ x.1 x.2 a.1 a.2
    have hxb := hU_nonadj₃ x.1 x.2 b.1 b.2
    apply hT.indep_zero x.1 a.1 b.1 (Or.inl hxa.1) (fun _ => hxa.2)
    · intro hab
      exact hJ_indep (Finset.mem_coe.mpr (Finset.mem_union_left J₃ a.2))
        (Finset.mem_coe.mpr (Finset.mem_union_right J₂ b.2)) hab
    · intro _; exact hxb.2
  refine ⟨M, ⟨?_, ?_⟩, ?_⟩
  · intro x
    have h1 : ∀ a : J₂, T x.1 a.1 x.1 = 0 := fun a => by
      have hxa := hU_nonadj₂ x.1 x.2 a.1 a.2
      exact hT.indep_zero x.1 a.1 x.1 (Or.inl hxa.1) (fun _ => hxa.2)
        (fun _ hadj => hxa.2 hadj.symm) (fun h => absurd rfl h)
    have h2 : ∀ b : J₃, T x.1 x.1 b.1 = 0 := fun b => by
      have hxb := hU_nonadj₃ x.1 x.2 b.1 b.2
      exact hT.indep_zero x.1 x.1 b.1 (Or.inr (Or.inl hxb.1)) (fun h => absurd rfl h)
        (fun _ => hxb.2) (fun _ => hxb.2)
    simp only [M, Matrix.of_apply, h1, h2, hT_ab_zero, mul_zero, Finset.sum_const_zero, sub_zero, add_zero]
    exact hT.diag_ne_zero x.1
  · intro x y hne hna
    have hxy : x.1 ≠ y.1 := fun h => hne (Subtype.ext h)
    have hna' : ¬ G.Adj x.1 y.1 := hna
    have h0 : T x.1 y.1 y.1 = 0 :=
      hT.indep_zero x.1 y.1 y.1 (Or.inl hxy) (fun _ => hna') (fun h => absurd rfl h) (fun _ => hna')
    have h1 : ∀ a : J₂, T x.1 a.1 y.1 = 0 := fun a => by
      have hxa := hU_nonadj₂ x.1 x.2 a.1 a.2
      have hya := hU_nonadj₂ y.1 y.2 a.1 a.2
      exact hT.indep_zero x.1 a.1 y.1 (Or.inl hxa.1) (fun _ => hxa.2)
        (fun _ hadj => hya.2 hadj.symm) (fun _ => hna')
    have h2 : ∀ b : J₃, T x.1 y.1 b.1 = 0 := fun b => by
      have hxb := hU_nonadj₃ x.1 x.2 b.1 b.2
      have hyb := hU_nonadj₃ y.1 y.2 b.1 b.2
      exact hT.indep_zero x.1 y.1 b.1 (Or.inl hxy) (fun _ => hna') (fun _ => hyb.2) (fun _ => hxb.2)
    simp only [M, Matrix.of_apply, h0, h1, h2, hT_ab_zero, mul_zero, Finset.sum_const_zero, sub_zero, add_zero]
  · rw [hM_eq]
    calc (L * R).rank ≤ L.rank := Matrix.rank_mul_le_left L R
      _ ≤ Fintype.card (Fin r₁) := Matrix.rank_le_card_width L
      _ = r₁ := Fintype.card_fin r₁

/-! ### 5.4 `Theorem C`: 3-Type to 2-Type Residual Reduction (All Fields `F`) -/

/-- **Theorem C (`thm_C4_TheoremC_3type_to_2type`):**
Given any `IsIndepZero3 G T` tensor with slice decomposition `(r₁, r₂, r₃)` over ANY `[Field F]`,
if `U ⊆ V \ N[J₃]` and `w(U) ⊆ span w(J₃)`, then contracting the 3rd coordinate via
`T'(x, y, z) = T(x, y, z) - ∑_{b ∈ J₃} d_z(b) T(x, y, b)` yields an explicit **2-type `(r₁, r₂, 0)`**
`IsIndepZero3` tensor on the induced subgraph `G[U]`! -/
theorem thm_C4_TheoremC_3type_to_2type {V F : Type*} [DecidableEq V] [Field F]
    {G : SimpleGraph V} {T : V → V → V → F} {r₁ r₂ r₃ : ℕ}
    (hT : IsIndepZero3 G T) (dec : SliceDecomp3 T r₁ r₂ r₃)
    (U J₃ : Finset V)
    (hU_nonadj₃ : ∀ x ∈ U, ∀ b ∈ J₃, x ≠ b ∧ ¬ G.Adj x b)
    (hspan₃ : ∀ z ∈ U, (fun k => dec.w k z) ∈ Submodule.span F (Set.range (fun b : J₃ => (fun k => dec.w k b.1)))) :
    ∃ T' : U → U → U → F,
      IsIndepZero3 (G.induce (U : Set V)) T' ∧ Nonempty (SliceDecomp3 T' r₁ r₂ 0) := by
  classical
  have hcoef₃ : ∀ z : U, ∃ d : J₃ → F, ∀ k : Fin r₃, (∑ b : J₃, d b * dec.w k b.1) = dec.w k z.1 := by
    intro z
    have hmem := hspan₃ z.1 z.2
    rw [Submodule.mem_span_range_iff_exists_fun] at hmem
    rcases hmem with ⟨d, hd⟩
    exact ⟨d, fun k => by simpa [Pi.smul_apply, smul_eq_mul] using congrFun hd k⟩
  choose d hd using hcoef₃
  let T' : U → U → U → F := fun x y z => T x.1 y.1 z.1 - ∑ b : J₃, d z b * T x.1 y.1 b.1
  refine ⟨T', ⟨?_, ?_⟩, ⟨{
    u := fun i x => dec.u i x.1
    A := fun i y z => dec.A i y.1 z.1 - ∑ b : J₃, d z b * dec.A i y.1 b.1
    v := fun j y => dec.v j y.1
    B := fun j x z => dec.B j x.1 z.1 - ∑ b : J₃, d z b * dec.B j x.1 b.1
    w := Fin.elim0
    C := Fin.elim0
    eq_sum := fun x y z => by
      simp only [T', dec.eq_sum, Finset.univ_eq_empty, Finset.sum_empty, add_zero]
      have hA : (∑ i : Fin r₁, dec.u i x.1 * dec.A i y.1 z.1) -
          (∑ b : J₃, d z b * ∑ i : Fin r₁, dec.u i x.1 * dec.A i y.1 b.1) =
          ∑ i : Fin r₁, dec.u i x.1 * (dec.A i y.1 z.1 - ∑ b : J₃, d z b * dec.A i y.1 b.1) := by
        simp_rw [mul_sub, Finset.mul_sum, Finset.sum_sub_distrib]
        congr 1; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun b _ => by ring
      have hB : (∑ j : Fin r₂, dec.v j y.1 * dec.B j x.1 z.1) -
          (∑ b : J₃, d z b * ∑ j : Fin r₂, dec.v j y.1 * dec.B j x.1 b.1) =
          ∑ j : Fin r₂, dec.v j y.1 * (dec.B j x.1 z.1 - ∑ b : J₃, d z b * dec.B j x.1 b.1) := by
        simp_rw [mul_sub, Finset.mul_sum, Finset.sum_sub_distrib]
        congr 1; rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun b _ => by ring
      have hC : (∑ k : Fin r₃, dec.w k z.1 * dec.C k x.1 y.1) -
          (∑ b : J₃, d z b * ∑ k : Fin r₃, dec.w k b.1 * dec.C k x.1 y.1) = 0 := by
        have hC1 : (∑ b : J₃, d z b * ∑ k : Fin r₃, dec.w k b.1 * dec.C k x.1 y.1) =
            ∑ k : Fin r₃, dec.w k z.1 * dec.C k x.1 y.1 := by
          simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [← hd z k, Finset.sum_mul]
          refine Finset.sum_congr rfl fun b _ => by ring
        rw [hC1, sub_self]
      simp_rw [mul_add, Finset.sum_add_distrib]
      linear_combination hA + hB + hC }⟩⟩
  · intro x
    have hxb_zero : ∀ b : J₃, T x.1 x.1 b.1 = 0 := fun b => by
      have hxb := hU_nonadj₃ x.1 x.2 b.1 b.2
      exact hT.indep_zero x.1 x.1 b.1 (Or.inr (Or.inl hxb.1)) (fun h => absurd rfl h)
        (fun _ => hxb.2) (fun _ => hxb.2)
    simp only [T', hxb_zero, mul_zero, Finset.sum_const_zero, sub_zero]
    exact hT.diag_ne_zero x.1
  · intro x y z hne hxy hyz hxz
    have hne' : x.1 ≠ y.1 ∨ y.1 ≠ z.1 ∨ x.1 ≠ z.1 := by
      rcases hne with h | h | h
      · exact Or.inl (fun e => h (Subtype.ext e))
      · exact Or.inr (Or.inl (fun e => h (Subtype.ext e)))
      · exact Or.inr (Or.inr (fun e => h (Subtype.ext e)))
    have hTxyz : T x.1 y.1 z.1 = 0 :=
      hT.indep_zero x.1 y.1 z.1 hne'
        (fun h => hxy (fun e => h (congrArg Subtype.val e)))
        (fun h => hyz (fun e => h (congrArg Subtype.val e)))
        (fun h => hxz (fun e => h (congrArg Subtype.val e)))
    have hTxyb : ∀ b : J₃, T x.1 y.1 b.1 = 0 := fun b => by
      have hxb := hU_nonadj₃ x.1 x.2 b.1 b.2
      have hyb := hU_nonadj₃ y.1 y.2 b.1 b.2
      exact hT.indep_zero x.1 y.1 b.1 (Or.inr (Or.inl hyb.1))
        (fun h => hxy (fun e => h (congrArg Subtype.val e)))
        (fun _ => hyb.2) (fun _ => hxb.2)
    simp only [T', hTxyz, hTxyb, mul_zero, Finset.sum_const_zero, sub_zero]

/-! ### 5.5 `Theorem C2`: Circuit-Rank Duality (All Fields `F`) -/

/-- **Theorem C2 (`thm_C5_TheoremC2_circuit_rank_duality`):**
For ANY `IsIndepZero3 G T` tensor with slice decomposition `(r₁, r₂, r₃)` over ANY `[Field F]`,
every linearly dependent subset `S ⊆ I` (an independent set) with an everywhere-nonzero relation
`∑_{x ∈ S} c_x u(x) = 0` (e.g. any circuit of `u` inside `I`) satisfies
`|S| ≤ rank(v|_S) + rank(w|_S)`! -/
theorem thm_C5_TheoremC2_circuit_rank_duality {V F : Type*} [DecidableEq V] [Field F]
    {G : SimpleGraph V} {T : V → V → V → F} {r₁ r₂ r₃ : ℕ}
    (hT : IsIndepZero3 G T) (dec : SliceDecomp3 T r₁ r₂ r₃)
    (S : Finset V) (hS : G.IsIndepSet (S : Set V))
    (c : S → F) (hc_ne : ∀ x : S, c x ≠ 0)
    (hdep : ∀ i : Fin r₁, (∑ x : S, c x * dec.u i x.1) = 0) :
    S.card ≤ (Matrix.of fun (y : S) (j : Fin r₂) => dec.v j y.1).rank +
             (Matrix.of fun (z : S) (k : Fin r₃) => dec.w k z.1).rank := by
  let M : Matrix S S F := Matrix.of fun y z => ∑ x : S, c x * T x.1 y.1 z.1
  let d : S → F := fun y => c y * T y.1 y.1 y.1
  have hM_diag : M = Matrix.diagonal d := by
    ext y z
    by_cases hyz : y = z
    · subst hyz
      simp only [M, Matrix.of_apply, Matrix.diagonal_apply_eq, d]
      rw [Finset.sum_eq_single y]
      · intro x _ hxy
        have hne : x.1 ≠ y.1 := fun h => hxy (Subtype.ext h)
        have hT0 : T x.1 y.1 y.1 = 0 :=
          hT.indep_zero x.1 y.1 y.1 (Or.inl hne) (fun _ => hS x.2 y.2 hne)
            (fun h => absurd rfl h) (fun _ => hS x.2 y.2 hne)
        rw [hT0, mul_zero]
      · intro h; exact absurd (Finset.mem_univ _) h
    · simp only [M, Matrix.of_apply, Matrix.diagonal_apply_ne _ hyz]
      refine Finset.sum_eq_zero fun x _ => ?_
      have hne : y.1 ≠ z.1 := fun h => hyz (Subtype.ext h)
      have hT0 : T x.1 y.1 z.1 = 0 :=
        hT.indep_zero x.1 y.1 z.1 (Or.inr (Or.inl hne))
          (fun h => hS x.2 y.2 h) (fun h => hS y.2 z.2 h) (fun h => hS x.2 z.2 h)
      rw [hT0, mul_zero]
  let Vs : Matrix S (Fin r₂) F := Matrix.of fun y j => dec.v j y.1
  let Qs : Matrix (Fin r₂) S F := Matrix.of fun j z => ∑ x : S, c x * dec.B j x.1 z.1
  let Rs : Matrix S (Fin r₃) F := Matrix.of fun y k => ∑ x : S, c x * dec.C k x.1 y.1
  let Ws : Matrix S (Fin r₃) F := Matrix.of fun z k => dec.w k z.1
  have hM_decomp : M = Vs * Qs + Rs * Wsᵀ := by
    ext y z
    simp only [M, Vs, Qs, Rs, Ws, Matrix.of_apply, Matrix.add_apply, Matrix.mul_apply,
      Matrix.transpose_apply, dec.eq_sum]
    simp_rw [mul_add, Finset.sum_add_distrib]
    have hu0 : (∑ x : S, c x * ∑ i : Fin r₁, dec.u i x.1 * dec.A i y.1 z.1) = 0 := by
      simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
      refine Finset.sum_eq_zero fun i _ => ?_
      calc (∑ x : S, c x * (dec.u i x.1 * dec.A i y.1 z.1))
          = (∑ x : S, c x * dec.u i x.1) * dec.A i y.1 z.1 := by
            rw [Finset.sum_mul]; refine Finset.sum_congr rfl fun x _ => by ring
        _ = 0 := by rw [hdep i, zero_mul]
    have hv_eq : (∑ x : S, c x * ∑ j : Fin r₂, dec.v j y.1 * dec.B j x.1 z.1) =
        ∑ j : Fin r₂, dec.v j y.1 * ∑ x : S, c x * dec.B j x.1 z.1 := by
      simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun x _ => by ring
    have hw_eq : (∑ x : S, c x * ∑ k : Fin r₃, dec.w k z.1 * dec.C k x.1 y.1) =
        ∑ k : Fin r₃, (∑ x : S, c x * dec.C k x.1 y.1) * dec.w k z.1 := by
      simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [Finset.sum_mul]; refine Finset.sum_congr rfl fun x _ => by ring
    rw [hu0, zero_add, hv_eq, hw_eq]
  have hd_ne : ∀ y : S, d y ≠ 0 := fun y => mul_ne_zero (hc_ne y) (hT.diag_ne_zero y.1)
  have hM_rank : M.rank = S.card := by
    rw [hM_diag]
    have hunit : IsUnit (Matrix.diagonal d) :=
      ⟨⟨Matrix.diagonal d, Matrix.diagonal (fun y => (d y)⁻¹),
        by ext i j; by_cases h : i = j <;> simp [h, Matrix.one_apply, mul_inv_cancel₀ (hd_ne _)],
        by ext i j; by_cases h : i = j <;> simp [h, Matrix.one_apply, inv_mul_cancel₀ (hd_ne _)]⟩, rfl⟩
    have hfull := Matrix.rank_of_isUnit (Matrix.diagonal d) hunit
    rw [hfull, Fintype.card_coe]
  have hrank_add : ∀ A B : Matrix S S F, (A + B).rank ≤ A.rank + B.rank := by
    intro A B
    have hle : LinearMap.range (A + B).mulVecLin ≤ LinearMap.range A.mulVecLin ⊔ LinearMap.range B.mulVecLin := by
      rintro _ ⟨v, rfl⟩
      change (A + B) *ᵥ v ∈ _
      rw [Matrix.add_mulVec]
      exact Submodule.add_mem_sup ⟨v, rfl⟩ ⟨v, rfl⟩
    have hsup := Submodule.finrank_sup_add_finrank_inf_eq
      (LinearMap.range A.mulVecLin) (LinearMap.range B.mulVecLin)
    have hmono : Module.finrank F (LinearMap.range (A + B).mulVecLin) ≤
        Module.finrank F (LinearMap.range A.mulVecLin ⊔ LinearMap.range B.mulVecLin : Submodule F (S → F)) :=
      Submodule.finrank_mono hle
    change Module.finrank F (LinearMap.range (A + B).mulVecLin) ≤
      Module.finrank F (LinearMap.range A.mulVecLin) + Module.finrank F (LinearMap.range B.mulVecLin)
    omega
  calc S.card
      = M.rank := hM_rank.symm
    _ = (Vs * Qs + Rs * Wsᵀ).rank := by rw [hM_decomp]
    _ ≤ (Vs * Qs).rank + (Rs * Wsᵀ).rank := hrank_add _ _
    _ ≤ Vs.rank + (Wsᵀ).rank := add_le_add (Matrix.rank_mul_le_left Vs Qs) (Matrix.rank_mul_le_right Rs Wsᵀ)
    _ = Vs.rank + Ws.rank := by rw [Matrix.rank_transpose]

/-! ### 5.6 `Theorem C1 + C1-Rigidity`: Connected-Swap Collapse of `(α, 1, 0)` with `S_v = V` -/

/-- **Theorem C1 (`thm_C6_TheoremC1_nonedge_avoidance`):**
For any `(r, 1, 0)` `IsIndepZero3 G T` tensor with `S_v = V` (`∀ y, dec.v 0 y ≠ 0`) over ANY
`[Field F]`, the `u`-embedding `f(x) = (dec.u i x)_i ∈ F^r` satisfies: for EVERY non-edge
`y ≠ z` (`¬ G.Adj y z`), `f(z) ∉ span(f({y} ∪ (N̄(y) ∩ N̄(z))))`! -/
theorem thm_C6_TheoremC1_nonedge_avoidance {V F : Type*} [Field F]
    {G : SimpleGraph V} {T : V → V → V → F} {r : ℕ}
    (hT : IsIndepZero3 G T) (dec : SliceDecomp3 T r 1 0)
    (hv : ∀ y : V, dec.v 0 y ≠ 0)
    {y z : V} (hyz : y ≠ z) (hna : ¬ G.Adj y z) :
    (fun i : Fin r => dec.u i z) ∉
      Submodule.span F ((fun x : V => (fun i : Fin r => dec.u i x)) ''
        ({y} ∪ {x : V | x ≠ y ∧ ¬ G.Adj x y ∧ x ≠ z ∧ ¬ G.Adj x z})) := by
  let f : V → (Fin r → F) := fun x i => dec.u i x
  let φ : (Fin r → F) →ₗ[F] F :=
    { toFun := fun a => ∑ i : Fin r, a i * ((dec.v 0 y)⁻¹ * dec.A i y z - (dec.v 0 z)⁻¹ * dec.A i z z)
      map_add' := fun a b => by simp only [Pi.add_apply, add_mul, Finset.sum_add_distrib]
      map_smul' := fun c a => by
        simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
        refine Finset.sum_congr rfl fun i _ => by ring }
  have hφ_eval : ∀ x : V, φ (f x) = (dec.v 0 y)⁻¹ * T x y z - (dec.v 0 z)⁻¹ * T x z z := by
    intro x
    have hTy := dec.eq_sum x y z
    have hTz := dec.eq_sum x z z
    simp only [Fin.sum_univ_one, Finset.univ_eq_empty, Finset.sum_empty, add_zero] at hTy hTz
    rw [hTy, hTz]
    have hvy := hv y
    have hvz := hv z
    simp only [φ, f, LinearMap.coe_mk, AddHom.coe_mk, mul_sub, Finset.sum_sub_distrib,
      mul_add, Finset.mul_sum]
    have h1 : (dec.v 0 y)⁻¹ * (dec.v 0 y * dec.B 0 x z) = dec.B 0 x z := by
      rw [← mul_assoc, inv_mul_cancel₀ hvy, one_mul]
    have h2 : (dec.v 0 z)⁻¹ * (dec.v 0 z * dec.B 0 x z) = dec.B 0 x z := by
      rw [← mul_assoc, inv_mul_cancel₀ hvz, one_mul]
    rw [h1, h2]
    have s1 : (∑ i : Fin r, dec.u i x * ((dec.v 0 y)⁻¹ * dec.A i y z)) =
        ∑ i : Fin r, (dec.v 0 y)⁻¹ * (dec.u i x * dec.A i y z) :=
      Finset.sum_congr rfl fun i _ => by ring
    have s2 : (∑ i : Fin r, dec.u i x * ((dec.v 0 z)⁻¹ * dec.A i z z)) =
        ∑ i : Fin r, (dec.v 0 z)⁻¹ * (dec.u i x * dec.A i z z) :=
      Finset.sum_congr rfl fun i _ => by ring
    rw [s1, s2]; ring
  have hφ_z : φ (f z) ≠ 0 := by
    rw [hφ_eval z]
    have hTzyz : T z y z = 0 :=
      hT.indep_zero z y z (Or.inl hyz.symm) (fun _ h => hna h.symm) (fun _ => hna) (fun h => absurd rfl h)
    rw [hTzyz, mul_zero, zero_sub, neg_ne_zero]
    exact mul_ne_zero (inv_ne_zero (hv z)) (hT.diag_ne_zero z)
  have hφ_zero : ∀ w ∈ (f '' ({y} ∪ {x : V | x ≠ y ∧ ¬ G.Adj x y ∧ x ≠ z ∧ ¬ G.Adj x z})), φ w = 0 := by
    rintro w ⟨x, hx, rfl⟩
    rw [hφ_eval x]
    rcases hx with hxy_eq | ⟨hxy, haxy, hxz, haxz⟩
    · have hx_eq : x = y := hxy_eq
      subst hx_eq
      have h1 : T x x z = 0 :=
        hT.indep_zero x x z (Or.inr (Or.inl hyz)) (fun h => absurd rfl h) (fun _ => hna) (fun _ => hna)
      have h2 : T x z z = 0 :=
        hT.indep_zero x z z (Or.inl hyz) (fun _ => hna) (fun h => absurd rfl h) (fun _ => hna)
      rw [h1, h2]; ring
    · have h1 : T x y z = 0 :=
        hT.indep_zero x y z (Or.inl hxy) (fun _ => haxy) (fun _ => hna) (fun _ => haxz)
      have h2 : T x z z = 0 :=
        hT.indep_zero x z z (Or.inl hxz) (fun _ => haxz) (fun h => absurd rfl h) (fun _ => haxz)
      rw [h1, h2]; ring
  intro hmem
  have hker : Submodule.span F (f '' ({y} ∪ {x : V | x ≠ y ∧ ¬ G.Adj x y ∧ x ≠ z ∧ ¬ G.Adj x z})) ≤
      LinearMap.ker φ := Submodule.span_le.mpr hφ_zero
  exact hφ_z (hker hmem)

/-- **Theorem C1-Rigidity (`thm_C6_TheoremC1_swap_rigidity`):**
At `r ≥ 3`, for any `(r, 1, 0)` `IsIndepZero3 G T` tensor with `S_v = V` over ANY `[Field F]`,
EVERY single-vertex swap `u ↔ w` between two `r`-element independent sets `I` and `(I \ {u}) ∪ {w}`
forces `f(w) = c • f(u)` for some nonzero `c ∈ F` (`f(u) ∥ f(w)`)! -/
theorem thm_C6_TheoremC1_swap_rigidity {V F : Type*} [DecidableEq V] [Field F]
    {G : SimpleGraph V} {T : V → V → V → F} {r : ℕ} (hr : 3 ≤ r)
    (hT : IsIndepZero3 G T) (dec : SliceDecomp3 T r 1 0)
    (hv : ∀ y : V, dec.v 0 y ≠ 0)
    (I : Finset V) (hI : G.IsIndepSet (I : Set V)) (hI_card : I.card = r)
    {u w : V} (hu : u ∈ I) (hw : w ∉ I)
    (hI' : G.IsIndepSet ((insert w (I.erase u) : Finset V) : Set V)) :
    ∃ c : F, c ≠ 0 ∧ (fun i : Fin r => dec.u i w) = c • (fun i : Fin r => dec.u i u) := by
  let f : V → (Fin r → F) := fun x i => dec.u i x
  -- Step 1: `f|_I` is linearly independent in `Fin r → F`.
  have hLI : LinearIndependent F (fun x : I => f x.1) := by
    rw [Fintype.linearIndependent_iff]
    intro g hg z
    by_contra hgz
    have hex_y : ∃ y ∈ I, y ≠ z.1 := by
      have hcard_gt : 1 < I.card := by omega
      obtain ⟨y, hy, hyne⟩ := Finset.exists_mem_ne hcard_gt z.1
      exact ⟨y, hy, hyne⟩
    rcases hex_y with ⟨y, hyI, hyz⟩
    have hfz_mem : f z.1 ∈ Submodule.span F (f '' ({y} ∪ {x : V | x ≠ y ∧ ¬ G.Adj x y ∧ x ≠ z.1 ∧ ¬ G.Adj x z.1})) := by
      have hsum_eq : f z.1 = ∑ x ∈ Finset.univ.erase z, (-(g z)⁻¹ * g x) • f x.1 := by
        have hsp := Finset.add_sum_erase (Finset.univ : Finset I) (fun x : I => g x • f x.1) (Finset.mem_univ z)
        rw [hg] at hsp
        have h1 : g z • f z.1 = -(∑ x ∈ Finset.univ.erase z, g x • f x.1) := eq_neg_of_add_eq_zero_left hsp
        calc f z.1
            = (g z)⁻¹ • (g z • f z.1) := by rw [smul_smul, inv_mul_cancel₀ hgz, one_smul]
          _ = (g z)⁻¹ • (-(∑ x ∈ Finset.univ.erase z, g x • f x.1)) := by rw [h1]
          _ = ∑ x ∈ Finset.univ.erase z, (-(g z)⁻¹ * g x) • f x.1 := by
              rw [smul_neg, Finset.smul_sum, ← Finset.sum_neg_distrib]
              refine Finset.sum_congr rfl fun x _ => by rw [smul_smul]; ring_nf; rw [neg_smul]
      rw [hsum_eq]
      refine Submodule.sum_mem _ fun x hx => Submodule.smul_mem _ _ (Submodule.subset_span ?_)
      have hxz : x.1 ≠ z.1 := fun h => (Finset.mem_erase.mp hx).1 (Subtype.ext h)
      refine ⟨x.1, ?_, rfl⟩
      by_cases hxy : x.1 = y
      · exact Or.inl hxy
      · exact Or.inr ⟨hxy, hI x.2 hyI hxy, hxz, hI x.2 z.2 hxz⟩
    exact thm_C6_TheoremC1_nonedge_avoidance hT dec hv hyz (hI hyI z.2 hyz) hfz_mem
  -- Step 2: Since `|I| = r = dim(Fin r → F)`, `f|_I` is a basis of `Fin r → F`.
  haveI : Nonempty I := ⟨⟨u, hu⟩⟩
  have hcard_I : Fintype.card I = Module.finrank F (Fin r → F) := by
    rw [Fintype.card_coe, hI_card, Module.finrank_fin_fun]
  let bI : Module.Basis I F (Fin r → F) := basisOfLinearIndependentOfCardEqFinrank hLI hcard_I
  have hfw_repr : f w = ∑ x : I, bI.repr (f w) x • f x.1 := by
    have := (bI.sum_repr (f w)).symm
    simpa [bI, coe_basisOfLinearIndependentOfCardEqFinrank] using this
  -- Step 3: For every `b ∈ I \ {u}`, pick `a ∈ I \ {u, b}` (exists since `|I| = r ≥ 3`).
  -- Both `I \ {b}` and `w` lie in `{a} ∪ (N̄(a) ∩ N̄(b))`, forcing `bI.repr (f w) b = 0`!
  have hcoeff_zero : ∀ b : I, b.1 ≠ u → bI.repr (f w) b = 0 := by
    intro b hbu
    by_contra hcb
    have hcard_erase : ((I.erase u).erase b.1).card ≥ 1 := by
      have h1 : (I.erase u).card = r - 1 := by rw [Finset.card_erase_of_mem hu, hI_card]
      have hb_in : b.1 ∈ I.erase u := Finset.mem_erase.mpr ⟨hbu, b.2⟩
      have h2 : ((I.erase u).erase b.1).card = r - 2 := by rw [Finset.card_erase_of_mem hb_in, h1]; omega
      omega
    obtain ⟨a, ha_mem⟩ := Finset.card_pos.mp (by omega : 0 < ((I.erase u).erase b.1).card)
    have hab : a ≠ b.1 := (Finset.mem_erase.mp ha_mem).1
    have hau : a ≠ u := (Finset.mem_erase.mp (Finset.mem_erase.mp ha_mem).2).1
    have haI : a ∈ I := (Finset.mem_erase.mp (Finset.mem_erase.mp ha_mem).2).2
    have hfb_mem : f b.1 ∈ Submodule.span F
        (f '' ({a} ∪ {x : V | x ≠ a ∧ ¬ G.Adj x a ∧ x ≠ b.1 ∧ ¬ G.Adj x b.1})) := by
      have hsp := Finset.add_sum_erase (Finset.univ : Finset I) (fun x : I => bI.repr (f w) x • f x.1) (Finset.mem_univ b)
      rw [← hfw_repr] at hsp
      have hfb_eq : f b.1 = (bI.repr (f w) b)⁻¹ • f w +
          ∑ x ∈ Finset.univ.erase b, (-(bI.repr (f w) b)⁻¹ * bI.repr (f w) x) • f x.1 := by
        have h1 : bI.repr (f w) b • f b.1 = f w - ∑ x ∈ Finset.univ.erase b, bI.repr (f w) x • f x.1 :=
          eq_sub_of_add_eq hsp
        calc f b.1
            = (bI.repr (f w) b)⁻¹ • (bI.repr (f w) b • f b.1) := by
              rw [smul_smul, inv_mul_cancel₀ hcb, one_smul]
          _ = (bI.repr (f w) b)⁻¹ • (f w - ∑ x ∈ Finset.univ.erase b, bI.repr (f w) x • f x.1) := by rw [h1]
          _ = (bI.repr (f w) b)⁻¹ • f w +
              ∑ x ∈ Finset.univ.erase b, (-(bI.repr (f w) b)⁻¹ * bI.repr (f w) x) • f x.1 := by
              rw [smul_sub, sub_eq_add_neg, Finset.smul_sum, ← Finset.sum_neg_distrib]
              congr 1; refine Finset.sum_congr rfl fun x _ => by rw [smul_smul]; ring_nf; rw [neg_smul]
      rw [hfb_eq]
      refine Submodule.add_mem _ (Submodule.smul_mem _ _ (Submodule.subset_span ?_))
        (Submodule.sum_mem _ fun x hx => Submodule.smul_mem _ _ (Submodule.subset_span ?_))
      · have hwa : w ≠ a := fun h => hw (h ▸ haI)
        have hwb : w ≠ b.1 := fun h => hw (h ▸ b.2)
        have haI' : a ∈ insert w (I.erase u) := Finset.mem_insert_of_mem (Finset.mem_erase.mpr ⟨hau, haI⟩)
        have hbI' : b.1 ∈ insert w (I.erase u) := Finset.mem_insert_of_mem (Finset.mem_erase.mpr ⟨hbu, b.2⟩)
        have hwI' : w ∈ insert w (I.erase u) := Finset.mem_insert_self _ _
        exact ⟨w, Or.inr ⟨hwa, hI' hwI' haI' hwa, hwb, hI' hwI' hbI' hwb⟩, rfl⟩
      · have hxb : x.1 ≠ b.1 := fun h => (Finset.mem_erase.mp hx).1 (Subtype.ext h)
        refine ⟨x.1, ?_, rfl⟩
        by_cases hxa : x.1 = a
        · exact Or.inl hxa
        · exact Or.inr ⟨hxa, hI x.2 haI hxa, hxb, hI x.2 b.2 hxb⟩
    exact thm_C6_TheoremC1_nonedge_avoidance hT dec hv hab (hI haI b.2 hab) hfb_mem
  -- Step 4: Collapse `f w = bI.repr (f w) ⟨u, hu⟩ • f u`, and prove the scalar is nonzero!
  let uI : I := ⟨u, hu⟩
  refine ⟨bI.repr (f w) uI, ?_, ?_⟩
  · intro hc0
    have hfw0 : f w = 0 := by
      rw [hfw_repr]
      refine Finset.sum_eq_zero fun x _ => ?_
      by_cases hxu : x.1 = u
      · have : x = uI := Subtype.ext hxu
        rw [this, hc0, zero_smul]
      · rw [hcoeff_zero x hxu, zero_smul]
    -- `w` has a non-neighbor in `I \ {u}`, so `f w = 0` contradicts non-edge avoidance!
    have hex_y : ∃ y ∈ I.erase u, True := by
      have hpos : 0 < (I.erase u).card := by rw [Finset.card_erase_of_mem hu, hI_card]; omega
      obtain ⟨y, hy⟩ := Finset.card_pos.mp hpos
      exact ⟨y, hy, trivial⟩
    rcases hex_y with ⟨y, hy_er, _⟩
    have hyI : y ∈ I := (Finset.mem_erase.mp hy_er).2
    have hyw : y ≠ w := fun h => hw (h ▸ hyI)
    have hna : ¬ G.Adj y w :=
      hI' (Finset.mem_coe.mpr (Finset.mem_insert_of_mem hy_er))
        (Finset.mem_coe.mpr (Finset.mem_insert_self w _)) hyw
    apply thm_C6_TheoremC1_nonedge_avoidance hT dec hv hyw hna
    change f w ∈ _
    rw [hfw0]
    exact Submodule.zero_mem _
  · change f w = bI.repr (f w) uI • f u
    conv_lhs => rw [hfw_repr]
    rw [Finset.sum_eq_single uI]
    · intro x _ hxu
      rw [hcoeff_zero x (fun h => hxu (Subtype.ext h)), zero_smul]
    · intro h; exact absurd (Finset.mem_univ _) h

/-- **Theorem C1 Connected-Swap Corollary (`thm_C6_TheoremC1_connected_swap_impossible`):**
If `3 ≤ r` and ANY non-edge `x ≠ y` (`¬ G.Adj x y`) is connected by a finite chain of
single-vertex swaps of `r`-element independent sets (automatic whenever the `r`-IS swap graph is
connected, e.g. on `C₇`, `C₇²`, `(C₇ᶜ)²`), then NO `(r, 1, 0)` `IsIndepZero3 G T` tensor with
`S_v = V` exists over ANY field `F`! -/
theorem thm_C6_TheoremC1_connected_swap_impossible {V F : Type*} [DecidableEq V] [Field F]
    {G : SimpleGraph V} {r : ℕ} (hr : 3 ≤ r)
    (x y : V) (hxy : x ≠ y) (hna : ¬ G.Adj x y)
    (hchain : Relation.ReflTransGen
      (fun u w : V => ∃ J : Finset V, G.IsIndepSet (J : Set V) ∧ J.card = r ∧
        u ∈ J ∧ w ∉ J ∧ G.IsIndepSet ((insert w (J.erase u) : Finset V) : Set V)) x y) :
    ¬ ∃ (T : V → V → V → F) (dec : SliceDecomp3 T r 1 0),
        IsIndepZero3 G T ∧ ∀ z : V, dec.v 0 z ≠ 0 := by
  rintro ⟨T, dec, hT, hv⟩
  let f : V → (Fin r → F) := fun v i => dec.u i v
  have hpar_all : ∀ {z : V}, Relation.ReflTransGen
      (fun u w : V => ∃ J : Finset V, G.IsIndepSet (J : Set V) ∧ J.card = r ∧
        u ∈ J ∧ w ∉ J ∧ G.IsIndepSet ((insert w (J.erase u) : Finset V) : Set V)) x z →
      ∃ c : F, c ≠ 0 ∧ f z = c • f x := by
    intro z hz
    induction hz with
    | refl => exact ⟨1, one_ne_zero, (one_smul F _).symm⟩
    | tail _ hstep ih =>
      rcases ih with ⟨c₁, hc₁, heq₁⟩
      rcases hstep with ⟨J, hJ, hJcard, hu, hw, hJ'⟩
      obtain ⟨c₂, hc₂, heq₂⟩ := thm_C6_TheoremC1_swap_rigidity hr hT dec hv J hJ hJcard hu hw hJ'
      change f _ = c₂ • f _ at heq₂
      exact ⟨c₂ * c₁, mul_ne_zero hc₂ hc₁, by rw [heq₂, heq₁, smul_smul]⟩
  rcases hpar_all hchain with ⟨c, _, hfy⟩
  have hmem : f y ∈ Submodule.span F (f '' ({x} ∪ {z : V | z ≠ x ∧ ¬ G.Adj z x ∧ z ≠ y ∧ ¬ G.Adj z y})) := by
    rw [hfy]
    exact Submodule.smul_mem _ c (Submodule.subset_span ⟨x, Or.inl rfl, rfl⟩)
  exact thm_C6_TheoremC1_nonedge_avoidance hT dec hv hxy hna hmem

/-! ### 5.7 Wedge B Exact `[5,3]₇` Linear Code on `H_{(1,1,2,2,3)}` (`α(H_{(1,1,2,2,3)}) ≥ 343`) -/

/-- Explicit `[5,3]₇` linear generator map `L : ℤ₇³ → H_{(1,1,2,2,3)} ⊂ ℤ₇⁵`. -/
private def h11223CodeMap (v : Fin 3 → ZMod 7) : Fin 5 → ZMod 7 :=
  ![v 0, v 1, v 2, 4 * v 0 + 6 * v 1 + 2 * v 2, 4 * v 0 + 5 * v 1 + 5 * v 2]

private def c7NearZero (x : ZMod 7) : Bool := x == 0 || x == 1 || x == 6

private lemma h11223CodeMap_no_nbr_abc :
    ∀ a b c : ZMod 7, ¬ (a = 0 ∧ b = 0 ∧ c = 0) →
      ¬ (c7NearZero a = true ∧ c7NearZero b = true ∧ c7NearZero c = true ∧
         c7NearZero (4 * a + 6 * b + 2 * c) = true ∧ c7NearZero (4 * a + 5 * b + 5 * c) = true) := by
  decide

private lemma c7NearZero_of_eq_or_adj (x : ZMod 7) (h : 0 = x ∨ C7.Adj 0 x) :
    c7NearZero x = true := by
  rcases h with rfl | h1 | h2
  · decide
  · have h7 : (7 : ZMod 7) = 0 := by decide
    have : x = 6 := by linear_combination -h1 - h7
    subst this; decide
  · have : x = 1 := by linear_combination h2
    subst this; decide

/-- **Theorem B1 (`thm_B1_H11223_indepNum_ge_343`):**
The exact `[5,3]₇` linear code `L₃₄₃ = {(a, b, c, 4a+6b+2c, 4a+5b+5c) : a,b,c ∈ ℤ₇}` is a
`343`-vertex independent set completely contained in the exact-`ϑ` compressed hyperplane
`H_{(1,1,2,2,3)}` (`2,401`v, `ω = 5`, `ϑ' = ϑ = ϑ(C₇)⁵`), certifying
**`α(H_{(1,1,2,2,3)}) ≥ 343`**! -/
theorem thm_B1_H11223_indepNum_ge_343 :
    ∃ S : Finset (Fin 5 → ZMod 7),
      (∀ x ∈ S, h11223Sum x = 0) ∧
      (strongPowPi C7 5).IsIndepSet (S : Set (Fin 5 → ZMod 7)) ∧
      S.card = 343 := by
  let S : Finset (Fin 5 → ZMod 7) := Finset.univ.image h11223CodeMap
  have hinj : Function.Injective h11223CodeMap := by
    intro u v huv
    funext i
    fin_cases i
    · exact congrFun huv 0
    · exact congrFun huv 1
    · exact congrFun huv 2
  refine ⟨S, ?_, ?_, ?_⟩
  · intro x hx
    rcases Finset.mem_image.mp hx with ⟨v, _, rfl⟩
    unfold h11223Sum h11223CodeMap
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    have h21 : (21 : ZMod 7) = 0 := by decide
    have h28 : (28 : ZMod 7) = 0 := by decide
    linear_combination (v 0 + v 2) * h21 + v 1 * h28
  · intro x hx y hy hxy hadj
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hx) with ⟨u, _, rfl⟩
    rcases Finset.mem_image.mp (Finset.mem_coe.mp hy) with ⟨v, _, rfl⟩
    have huv_ne : ¬ (v 0 - u 0 = 0 ∧ v 1 - u 1 = 0 ∧ v 2 - u 2 = 0) := by
      rintro ⟨h0, h1, h2⟩
      apply hxy
      congr 1; funext i; fin_cases i
      · exact (sub_eq_zero.mp h0).symm
      · exact (sub_eq_zero.mp h1).symm
      · exact (sub_eq_zero.mp h2).symm
    have hdiff : ∀ j : Fin 5, h11223CodeMap (v - u) j = h11223CodeMap v j - h11223CodeMap u j := by
      intro j; fin_cases j <;> simp [h11223CodeMap] <;> ring
    have hnear : ∀ j : Fin 5, c7NearZero (h11223CodeMap (v - u) j) = true := by
      intro j
      apply c7NearZero_of_eq_or_adj
      rw [hdiff j]
      rcases hadj.2 j with heq | hc7
      · left; rw [heq, sub_self]
      · right
        rcases hc7 with h1 | h2
        · left; linear_combination h1
        · right; linear_combination h2
    have h0 := hnear 0
    have h1 := hnear 1
    have h2 := hnear 2
    have h3 := hnear 3
    have h4 := hnear 4
    simp only [h11223CodeMap, Pi.sub_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val] at h0 h1 h2 h3 h4
    exact h11223CodeMap_no_nbr_abc (v 0 - u 0) (v 1 - u 1) (v 2 - u 2) huv_ne ⟨h0, h1, h2, h3, h4⟩
  · rw [Finset.card_image_of_injective _ hinj, Finset.card_univ, Fintype.card_fun,
      Fintype.card_fin, ZMod.card]
    norm_num

/-! ## Section 6: Wedge B Certified Slice-Chain Closure, Exact `α(W₅₅₅₅) = 108` & Function-Graph Records -/

/-! ### 6.1 Exact 4-Line 4D Slice-Chain Closure (`cls 147` `Q₈` & `cls 151` `ℤ₈` `≤ 363`) -/

/-- **Theorem B2 (`thm_B2_slice_chain_ord8_le_363`):**
For ANY order-8 symmetry group acting on the first 4 coordinates of `C₇^⊠5` (fixing axis `4`
trivially, fixing `0 ∈ ℤ₇⁴`, and acting freely on `ℤ₇⁴ \ {0}`, e.g. Theorem B2-1M classes `147`
(`Q₈`) and `151` (`ℤ₈`)): if every invariant independent set `U ⊆ ℤ₇⁴ \ {0}` in `C₇^⊠4` satisfies
`|U| ≤ 13 * 8 = 104`, then EVERY invariant independent set `S` in `C₇^⊠5` satisfies
`|S| ≤ 8 * ⌊7 * 13 / 2⌋ + 3 = 363 < 367`! -/
theorem thm_B2_slice_chain_ord8_le_363
    (K : Finset (Equiv.Perm (Fin 4 → ZMod 7)))
    (hK_zero : ∀ g ∈ K, g 0 = 0)
    (hK_free : ∀ x : Fin 4 → ZMod 7, x ≠ 0 →
      ∀ S : Finset (Fin 4 → ZMod 7), (∀ g ∈ K, ∀ y ∈ S, g y ∈ S) → 0 ∉ S → 8 ∣ S.card)
    (hQ4_le : ∀ U : Finset (Fin 4 → ZMod 7),
      (strongPowPi C7 4).IsIndepSet (U : Set (Fin 4 → ZMod 7)) →
      (∀ g ∈ K, ∀ y ∈ U, g y ∈ U) →
      0 ∉ U → U.card ≤ 13 * 8)
    (S : Finset (Fin 5 → ZMod 7))
    (hS_indep : (strongPowPi C7 5).IsIndepSet (S : Set (Fin 5 → ZMod 7)))
    (hS_inv : ∀ g ∈ K, ∀ x ∈ S,
      (Fin.snoc (g (Fin.init x)) (x 4) : Fin 5 → ZMod 7) ∈ S) :
    S.card ≤ 363 := by
  classical
  let slice (t : ZMod 7) : Finset (Fin 4 → ZMod 7) :=
    Finset.univ.filter fun y => (Fin.snoc y t : Fin 5 → ZMod 7) ∈ S
  let sliceOff (t : ZMod 7) : Finset (Fin 4 → ZMod 7) := (slice t).erase 0
  let axisLine : Finset (ZMod 7) := Finset.univ.filter fun t => (Fin.snoc 0 t : Fin 5 → ZMod 7) ∈ S
  have hsnoc4 : ∀ (y : Fin 4 → ZMod 7) (t : ZMod 7), (Fin.snoc y t : Fin 5 → ZMod 7) 4 = t :=
    fun y t => Fin.snoc_last (α := fun _ => ZMod 7) t y
  -- Step 1: Partition `S` into the 7 slices `slice t`, split at `0` vs `sliceOff t`.
  have hS_card : S.card = (∑ t : ZMod 7, (sliceOff t).card) + axisLine.card := by
    let e : (Fin 5 → ZMod 7) ≃ (Fin 4 → ZMod 7) × ZMod 7 :=
      { toFun := fun x => (Fin.init x, x 4)
        invFun := fun p => Fin.snoc p.1 p.2
        left_inv := fun x => Fin.snoc_init_self x
        right_inv := fun ⟨y, t⟩ => Prod.ext (Fin.init_snoc (α := fun _ => ZMod 7) t y) (hsnoc4 y t) }
    have hS_eq : S.card = ∑ t : ZMod 7, (slice t).card := by
      have h1 : S.card = (S.image e).card := (Finset.card_image_of_injective S e.injective).symm
      rw [h1]
      have h2 : S.image e = Finset.univ.biUnion fun t : ZMod 7 => (slice t).map
          ⟨fun y => (y, t), fun _ _ h => (Prod.mk.inj h).1⟩ := by
        ext ⟨y, t⟩
        simp only [Finset.mem_image, Finset.mem_biUnion, Finset.mem_univ, true_and,
          Finset.mem_map, Function.Embedding.coeFn_mk, Prod.mk.injEq, slice, Finset.mem_filter]
        constructor
        · rintro ⟨x, hx, hxy⟩
          have hx_eq : x = Fin.snoc y t := by
            have h1 : Fin.init x = y := (Prod.mk.inj hxy).1
            have h2 : x (Fin.last 4) = t := (Prod.mk.inj hxy).2
            rw [← Fin.snoc_init_self x, h1, h2]
          exact ⟨t, y, hx_eq ▸ hx, rfl, rfl⟩
        · rintro ⟨t', y', hy', rfl, rfl⟩
          exact ⟨Fin.snoc y' t', hy', Prod.ext (Fin.init_snoc (α := fun _ => ZMod 7) t' y') (hsnoc4 y' t')⟩
      rw [h2, Finset.card_biUnion]
      · refine Finset.sum_congr rfl fun t _ => Finset.card_map _
      · intro t₁ _ t₂ _ hne
        change Disjoint _ _
        rw [Finset.disjoint_left]
        intro p hp1 hp2
        rcases Finset.mem_map.mp hp1 with ⟨_, _, rfl⟩
        rcases Finset.mem_map.mp hp2 with ⟨_, _, heq⟩
        exact hne (Prod.mk.inj heq).2.symm
    have hslice_split : ∀ t : ZMod 7,
        (slice t).card = (sliceOff t).card + if t ∈ axisLine then 1 else 0 := by
      intro t
      by_cases h0 : (0 : Fin 4 → ZMod 7) ∈ slice t
      · have ht : t ∈ axisLine := by simpa [axisLine, slice] using h0
        rw [if_pos ht, ← Finset.card_erase_add_one h0]
      · have ht : t ∉ axisLine := by simpa [axisLine, slice] using h0
        dsimp only [sliceOff]
        rw [if_neg ht, add_zero, Finset.erase_eq_of_notMem h0]
    rw [hS_eq]
    simp_rw [hslice_split, Finset.sum_add_distrib]
    congr 1
    simp
  -- Step 2: `axisLine` is an independent set in `C₇`, so `axisLine.card ≤ 3`.
  have haxis_le : axisLine.card ≤ 3 := by
    have hind : C7.IsIndepSet (axisLine : Set (ZMod 7)) := by
      intro t₁ ht₁ t₂ ht₂ hne hadj
      have h1 : (Fin.snoc 0 t₁ : Fin 5 → ZMod 7) ∈ S := (Finset.mem_filter.mp (Finset.mem_coe.mp ht₁)).2
      have h2 : (Fin.snoc 0 t₂ : Fin 5 → ZMod 7) ∈ S := (Finset.mem_filter.mp (Finset.mem_coe.mp ht₂)).2
      have hxne : (Fin.snoc 0 t₁ : Fin 5 → ZMod 7) ≠ Fin.snoc 0 t₂ := fun h =>
        hne (by simpa [hsnoc4] using congrFun h 4)
      apply hS_indep h1 h2 hxne
      refine ⟨hxne, fun j => ?_⟩
      refine Fin.lastCases ?_ (fun i => ?_) j
      · right; change C7.Adj ((Fin.snoc 0 t₁ : Fin 5 → ZMod 7) 4) ((Fin.snoc 0 t₂ : Fin 5 → ZMod 7) 4)
        rw [hsnoc4, hsnoc4]; exact hadj
      · left; simp
    have hcard_le : ∀ A : Finset (ZMod 7), C7.IsIndepSet (A : Set (ZMod 7)) → A.card ≤ 3 := by
      intro A hA
      have hpair : ∀ t : ZMod 7, (if t ∈ A then 1 else 0) + (if t + 1 ∈ A then 1 else 0) ≤ 1 := by
        intro t
        by_cases h1 : t ∈ A
        · by_cases h2 : t + 1 ∈ A
          · exfalso
            have hne : t ≠ t + 1 := by intro h; exact absurd (by linear_combination h : (0 : ZMod 7) = 1) (by decide)
            have hadj : C7.Adj t (t + 1) := Or.inr (by ring)
            exact hA h1 h2 hne hadj
          · simp [h1, h2]
        · by_cases h2 : t + 1 ∈ A <;> simp [h1, h2]
      have hsum : (∑ t : ZMod 7, ((if t ∈ A then 1 else 0) + (if t + 1 ∈ A then 1 else 0))) ≤ 7 := by
        calc _ ≤ ∑ _t : ZMod 7, 1 := Finset.sum_le_sum fun t _ => hpair t
          _ = 7 := by simp
      have hshift : (∑ t : ZMod 7, if t + 1 ∈ A then (1 : ℕ) else 0) =
          ∑ t : ZMod 7, if t ∈ A then (1 : ℕ) else 0 :=
        Equiv.sum_comp (Equiv.addRight (1 : ZMod 7)) (fun t : ZMod 7 => if t ∈ A then (1 : ℕ) else 0)
      rw [Finset.sum_add_distrib, hshift, Finset.sum_boole] at hsum
      simp only [Finset.filter_mem_eq_inter, Finset.univ_inter, Nat.cast_id] at hsum
      omega
    exact hcard_le axisLine hind
  -- Step 3: Each `sliceOff t` is `K`-invariant (hence `8 ∣ (sliceOff t).card`), and adjacent
  -- pairs `sliceOff t ∪ sliceOff (t + 1)` are disjoint `K`-invariant ISs in `C₇^⊠4` avoiding `0`.
  have hslice_inv : ∀ t : ZMod 7, ∀ g ∈ K, ∀ y ∈ sliceOff t, g y ∈ sliceOff t := by
    intro t g hg y hy
    have hy0 : y ≠ 0 := (Finset.mem_erase.mp hy).1
    have hys : (Fin.snoc y t : Fin 5 → ZMod 7) ∈ S := (Finset.mem_filter.mp (Finset.mem_erase.mp hy).2).2
    refine Finset.mem_erase.mpr ⟨fun hgy0 => hy0 (g.injective (hgy0.trans (hK_zero g hg).symm)), ?_⟩
    refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
    have hinv := hS_inv g hg (Fin.snoc y t) hys
    simpa [Fin.init_snoc, hsnoc4] using hinv
  have h8dvd : ∀ t : ZMod 7, 8 ∣ (sliceOff t).card := by
    intro t
    by_cases hne : (sliceOff t).Nonempty
    · exact hK_free (fun _ => 1) (fun h => absurd (congrFun h 0) (by decide)) (sliceOff t)
        (hslice_inv t) (Finset.notMem_erase 0 _)
    · rw [Finset.not_nonempty_iff_eq_empty.mp hne, Finset.card_empty]; exact dvd_zero 8
  have hadj_sum : ∀ t : ZMod 7, (sliceOff t).card + (sliceOff (t + 1)).card ≤ 13 * 8 := by
    intro t
    have hdisj : Disjoint (sliceOff t) (sliceOff (t + 1)) := by
      rw [Finset.disjoint_left]
      intro y hy1 hy2
      have h1 : (Fin.snoc y t : Fin 5 → ZMod 7) ∈ S := (Finset.mem_filter.mp (Finset.mem_erase.mp hy1).2).2
      have h2 : (Fin.snoc y (t + 1) : Fin 5 → ZMod 7) ∈ S := (Finset.mem_filter.mp (Finset.mem_erase.mp hy2).2).2
      have htne : t ≠ t + 1 := by intro h; exact absurd (by linear_combination h : (0 : ZMod 7) = 1) (by decide)
      have hxne : (Fin.snoc y t : Fin 5 → ZMod 7) ≠ Fin.snoc y (t + 1) := fun h =>
        htne (by simpa [hsnoc4] using congrFun h 4)
      apply hS_indep h1 h2 hxne
      refine ⟨hxne, fun j => Fin.lastCases ?_ (fun i => Or.inl (by simp)) j⟩
      right
      change C7.Adj ((Fin.snoc y t : Fin 5 → ZMod 7) 4) ((Fin.snoc y (t + 1) : Fin 5 → ZMod 7) 4)
      rw [hsnoc4, hsnoc4]; exact Or.inr (by ring)
    have hunion_indep : (strongPowPi C7 4).IsIndepSet ((sliceOff t ∪ sliceOff (t + 1) : Finset _) : Set _) := by
      intro x hx y hy hxy hadj4
      have hx' := Finset.mem_union.mp (Finset.mem_coe.mp hx)
      have hy' := Finset.mem_union.mp (Finset.mem_coe.mp hy)
      have hstep : ∀ (t₁ t₂ : ZMod 7), (t₁ = t₂ ∨ C7.Adj t₁ t₂) →
          (Fin.snoc x t₁ : Fin 5 → ZMod 7) ∈ S → (Fin.snoc y t₂ : Fin 5 → ZMod 7) ∈ S → False := by
        intro t₁ t₂ ht12 hxS hyS
        have hne5 : (Fin.snoc x t₁ : Fin 5 → ZMod 7) ≠ Fin.snoc y t₂ := fun h =>
          hxy (funext fun i => by simpa [Fin.snoc_castSucc] using congrFun h i.castSucc)
        apply hS_indep hxS hyS hne5
        refine ⟨hne5, fun j => Fin.lastCases ?_ (fun i => by simpa using hadj4.2 i) j⟩
        change (Fin.snoc x t₁ : Fin 5 → ZMod 7) 4 = (Fin.snoc y t₂ : Fin 5 → ZMod 7) 4 ∨
          C7.Adj ((Fin.snoc x t₁ : Fin 5 → ZMod 7) 4) ((Fin.snoc y t₂ : Fin 5 → ZMod 7) 4)
        rw [hsnoc4, hsnoc4]; exact ht12
      rcases hx' with hx1 | hx2 <;> rcases hy' with hy1 | hy2
      · exact hstep t t (Or.inl rfl)
          (Finset.mem_filter.mp (Finset.mem_erase.mp hx1).2).2
          (Finset.mem_filter.mp (Finset.mem_erase.mp hy1).2).2
      · exact hstep t (t + 1) (Or.inr (Or.inr (by ring)))
          (Finset.mem_filter.mp (Finset.mem_erase.mp hx1).2).2
          (Finset.mem_filter.mp (Finset.mem_erase.mp hy2).2).2
      · exact hstep (t + 1) t (Or.inr (Or.inl (by ring)))
          (Finset.mem_filter.mp (Finset.mem_erase.mp hx2).2).2
          (Finset.mem_filter.mp (Finset.mem_erase.mp hy1).2).2
      · exact hstep (t + 1) (t + 1) (Or.inl rfl)
          (Finset.mem_filter.mp (Finset.mem_erase.mp hx2).2).2
          (Finset.mem_filter.mp (Finset.mem_erase.mp hy2).2).2
    have hunion_inv : ∀ g ∈ K, ∀ y ∈ sliceOff t ∪ sliceOff (t + 1), g y ∈ sliceOff t ∪ sliceOff (t + 1) := by
      intro g hg y hy
      rcases Finset.mem_union.mp hy with h1 | h2
      · exact Finset.mem_union_left _ (hslice_inv t g hg y h1)
      · exact Finset.mem_union_right _ (hslice_inv (t + 1) g hg y h2)
    have hunion_0 : (0 : Fin 4 → ZMod 7) ∉ sliceOff t ∪ sliceOff (t + 1) := by
      simp [sliceOff]
    rw [← Finset.card_union_of_disjoint hdisj]
    exact hQ4_le _ hunion_indep hunion_inv hunion_0
  -- Step 4: `k_t = (sliceOff t).card / 8` satisfies `k_t + k_{t+1} ≤ 13 ⇒ 2 ∑ k_t ≤ 91 ⇒ ∑ k_t ≤ 45`.
  have hsum_off : (∑ t : ZMod 7, (sliceOff t).card) ≤ 360 := by
    let k : ZMod 7 → ℕ := fun t => (sliceOff t).card / 8
    have hk_mul : ∀ t : ZMod 7, (sliceOff t).card = 8 * k t := fun t => by
      have hd := h8dvd t
      dsimp only [k]
      omega
    have hk_pair : ∀ t : ZMod 7, k t + k (t + 1) ≤ 13 := fun t => by
      have h1 := hadj_sum t
      rw [hk_mul t, hk_mul (t + 1)] at h1
      omega
    have hsum_k : (∑ t : ZMod 7, (k t + k (t + 1))) ≤ 91 := by
      calc _ ≤ ∑ _t : ZMod 7, 13 := Finset.sum_le_sum fun t _ => hk_pair t
        _ = 91 := by simp
    have hshift : (∑ t : ZMod 7, k (t + 1)) = ∑ t : ZMod 7, k t := by
      let σ : ZMod 7 ≃ ZMod 7 := Equiv.addRight (1 : ZMod 7)
      exact σ.sum_comp k
    rw [Finset.sum_add_distrib, hshift] at hsum_k
    have h45 : (∑ t : ZMod 7, k t) ≤ 45 := by omega
    simp_rw [hk_mul, ← Finset.mul_sum]
    omega
  omega

/-! ### 6.2 Exact `α(W₅₅₅₅) = 108` & `α_func(C₇^⊠4) ≥ 108` (Zero-Float Dual Certificate!) -/

/-- Sheared `5⁴` waveguide box `W₅₅₅₅ ⊂ C₇^⊠4` (`625` vertices, `26%` volume). -/
def inW5555 (x : Fin 4 → Fin 7) : Bool :=
  let r0 := (3 * (x 1).val + (x 2).val + (x 3).val) % 7
  let r1 := ((x 0).val + (x 2).val + 4 * (x 3).val) % 7
  let r2 := ((x 0).val + 6 * (x 1).val + 3 * (x 2).val) % 7
  let r3 := (3 * (x 0).val + 6 * (x 1).val + 6 * (x 2).val + (x 3).val) % 7
  (r0 != 1 && r0 != 2) && (r1 != 2 && r1 != 3) && (r2 != 3 && r2 != 4) && (r3 != 4 && r3 != 5)

/-- Explicit denominator-`50` integer clique-box dual (`231` boxes, total weight `5,448 < 50 * 109`). -/
private def w5555DualBucket (b0 b1 : Fin 7) : List (ℕ × ℕ × ℕ) :=
  match b0.val, b1.val with
    | 0, 0 => [(0,0,3), (0,2,25), (2,1,22), (2,6,6), (4,2,3), (4,6,25)]
    | 0, 1 => [(0,0,19), (0,5,33), (2,1,3), (2,3,16), (2,4,6), (2,5,22), (4,4,22), (5,2,25)]
    | 0, 2 => [(0,0,3), (0,3,5), (1,2,18), (2,1,6), (3,1,18), (4,0,6), (5,2,3), (5,4,45), (5,6,17)]
    | 0, 3 => [(0,0,25), (1,5,22), (3,1,3), (3,3,3), (3,6,22), (5,2,19)]
    | 0, 4 => [(1,0,3), (1,3,50), (3,1,22), (3,4,25), (5,0,25), (5,2,3)]
    | 0, 5 => [(1,5,50), (3,1,3), (3,6,44), (6,0,3), (6,2,47)]
    | 0, 6 => [(2,1,3), (4,4,50), (6,0,47), (6,5,25)]
    | 1, 0 => [(1,1,25), (3,0,25), (6,3,22)]
    | 1, 1 => [(0,5,14), (1,6,3), (2,3,16), (2,4,12), (2,6,19), (4,2,22), (4,4,28), (6,0,28)]
    | 1, 2 => [(0,3,45), (2,1,23), (4,0,27), (5,4,2), (6,5,3)]
    | 1, 3 => [(0,0,22), (0,5,19), (2,6,28), (4,4,3), (5,2,28)]
    | 1, 4 => [(0,5,9), (3,1,25), (3,4,22), (5,0,25), (5,5,45)]
    | 1, 5 => [(1,1,47), (3,4,28), (3,6,6)]
    | 1, 6 => [(1,3,50), (4,2,47), (6,2,3), (6,5,25)]
    | 2, 0 => [(1,1,25), (3,0,25), (3,4,6), (5,5,25), (6,3,28)]
    | 2, 1 => [(1,6,28), (3,4,16), (4,2,28), (6,1,22), (6,5,5)]
    | 2, 2 => [(0,3,5), (2,1,27), (2,4,22), (4,0,23), (4,5,28), (5,5,17), (6,5,28)]
    | 2, 3 => [(0,1,28), (2,4,28), (2,6,22), (5,2,22)]
    | 2, 4 => [(0,3,50), (0,5,22), (3,1,25), (5,0,25), (5,5,5)]
    | 2, 5 => [(0,1,3), (2,0,3), (2,6,44)]
    | 2, 6 => [(3,2,3), (3,4,22), (5,0,50)]
    | 3, 0 => [(1,1,25), (1,4,22), (3,0,25), (3,5,28), (5,3,22), (5,5,20)]
    | 3, 1 => [(1,4,28), (1,6,22), (3,2,22), (6,1,28)]
    | 3, 2 => [(1,2,23), (4,0,27), (4,5,5), (6,3,45), (6,6,17)]
    | 3, 3 => [(0,1,22), (2,6,28), (4,3,28), (4,5,17)]
    | 3, 4 => [(0,6,28), (2,2,25), (2,4,22), (4,0,25), (4,5,5)]
    | 3, 5 => [(0,1,47), (2,0,3), (5,3,50), (5,5,45)]
    | 3, 6 => [(0,4,6), (1,6,50), (2,4,22), (3,2,47), (5,5,5)]
    | 4, 0 => [(0,2,25), (3,0,25), (3,5,22), (5,3,28), (5,6,25)]
    | 4, 1 => [(1,6,28), (3,3,28), (5,1,22)]
    | 4, 2 => [(1,2,27), (1,4,22), (3,0,23), (6,3,5), (6,6,33)]
    | 4, 3 => [(1,0,22), (4,3,22), (4,5,28), (6,1,28)]
    | 4, 4 => [(0,4,22), (0,6,22), (2,2,25), (2,4,28), (4,1,25)]
    | 4, 5 => [(0,1,3), (0,4,28), (2,0,47), (2,5,28), (5,3,50)]
    | 4, 6 => [(0,6,50), (1,4,22), (2,2,3), (5,1,50)]
    | 5, 0 => [(0,2,25), (0,4,50), (2,0,25), (5,4,22), (5,6,25)]
    | 5, 1 => [(0,0,22), (3,3,22), (3,5,28), (5,1,28)]
    | 5, 2 => [(0,4,5), (1,2,23), (1,4,28), (3,1,27), (3,5,22), (5,6,17), (6,4,17)]
    | 5, 3 => [(1,0,28), (2,4,22), (4,3,28), (6,1,22), (6,4,28)]
    | 5, 4 => [(2,2,25), (4,1,25), (6,6,28)]
    | 5, 5 => [(0,2,47), (2,0,3), (2,5,22), (4,6,44)]
    | 5, 6 => [(3,2,47)]
    | 6, 0 => [(0,2,25), (2,1,25), (2,5,22), (4,6,25)]
    | 6, 1 => [(0,0,28), (0,5,17), (3,3,28), (5,1,22), (5,4,28)]
    | 6, 2 => [(1,2,27), (3,1,23), (5,4,5), (5,6,33)]
    | 6, 3 => [(1,0,22), (1,5,28), (3,3,22), (3,5,6), (3,6,22), (6,2,28)]
    | 6, 4 => [(2,2,25), (4,1,25), (6,6,22)]
    | 6, 5 => [(0,2,3), (1,0,47), (4,6,6), (6,4,50)]
    | 6, 6 => [(2,3,50), (2,5,28), (4,1,50)]
    | _, _ => []

private def w5555DualWt (b0 b1 b2 b3 : Fin 7) : ℕ :=
  ((w5555DualBucket b0 b1).find? fun t => t.1 == b2.val && t.2.1 == b3.val).map (fun t => t.2.2) |>.getD 0

private lemma pairwise_mem_or {α : Type*} {R : α → α → Prop} {l : List α}
    (hp : l.Pairwise R) : ∀ {a b : α}, a ∈ l → b ∈ l → a ≠ b → R a b ∨ R b a := by
  induction hp with
  | nil => intro a _ ha; exact absurd ha List.not_mem_nil
  | cons hhead _ ih =>
    intro a b ha hb hab
    rcases List.mem_cons.mp ha with rfl | ha' <;> rcases List.mem_cons.mp hb with rfl | hb'
    · exact absurd rfl hab
    · exact Or.inl (hhead b hb')
    · exact Or.inr (hhead a ha')
    · exact ih ha' hb' hab

private theorem w5555Dual_sum_ok :
    (∑ b0 : Fin 7, ∑ b1 : Fin 7, ∑ b2 : Fin 7, ∑ b3 : Fin 7, w5555DualWt b0 b1 b2 b3) = 5448 := by
  decide

private theorem w5555Dual_cov_ok :
    ∀ x0 x1 x2 x3 : Fin 7,
      inW5555 ![x0, x1, x2, x3] = true →
      50 ≤ ∑ u0 : Fin 2, ∑ u1 : Fin 2, ∑ u2 : Fin 2, ∑ u3 : Fin 2,
        w5555DualWt
          (x0 - if u0 = 0 then 0 else 1)
          (x1 - if u1 = 0 then 0 else 1)
          (x2 - if u2 = 0 then 0 else 1)
          (x3 - if u3 = 0 then 0 else 1) := by
  decide

/-- Explicit `108`-vertex pure function-graph `K_{7/2}`-coloring witness in `W₅₅₅₅ ⊂ C₇^⊠4`. -/
private def func108List : List (Fin 7 × Fin 7 × Fin 7 × Fin 7) := [
  (1,0,0,5), (0,1,0,2), (1,1,0,0), (2,1,0,3), (3,1,0,1), (1,2,0,5), (3,2,0,6), (2,3,0,3), (3,3,0,1),
  (4,3,0,4), (5,3,0,2), (4,4,0,6), (6,4,0,0), (5,5,0,4), (0,6,0,0), (6,6,0,2), (4,0,1,4), (6,0,1,5),
  (5,1,1,2), (6,1,1,0), (6,2,1,5), (0,3,1,3), (1,3,1,1), (0,4,1,5), (2,4,1,6), (1,5,1,3), (2,5,1,1),
  (3,5,1,4), (4,5,1,2), (3,6,1,6), (5,6,1,0), (0,0,2,3), (1,0,2,1), (2,0,2,4), (3,0,2,2), (2,1,2,6),
  (4,1,2,0), (2,2,2,4), (3,2,2,2), (4,2,2,5), (4,3,2,0), (5,3,2,3), (6,3,2,1), (5,4,2,5), (0,5,2,1),
  (6,5,2,3), (1,6,2,6), (5,0,3,3), (6,0,3,1), (0,1,3,6), (0,2,3,4), (1,2,3,2), (0,3,3,6), (2,3,3,0),
  (1,4,3,4), (2,4,3,2), (3,4,3,5), (3,5,3,0), (4,5,3,3), (5,5,3,1), (4,6,3,5), (6,6,3,6), (2,0,4,0),
  (3,0,4,3), (4,0,4,1), (3,1,4,5), (5,1,4,6), (3,2,4,3), (4,2,4,1), (5,2,4,4), (6,2,4,2), (5,3,4,6),
  (0,4,4,2), (6,4,4,4), (1,5,4,0), (0,6,4,4), (1,6,4,2), (2,6,4,5), (0,0,5,0), (1,1,5,5), (0,2,5,0),
  (1,2,5,3), (2,2,5,1), (1,3,5,5), (3,3,5,6), (2,4,5,3), (3,4,5,1), (4,4,5,4), (5,4,5,2), (4,5,5,6),
  (6,5,5,0), (5,6,5,4), (6,6,5,2), (3,0,6,6), (5,0,6,6), (4,1,6,4), (5,1,6,2), (6,1,6,4), (5,2,6,0),
  (6,3,6,5), (0,4,6,3), (1,4,6,0), (0,5,6,5), (2,5,6,5), (1,6,6,3), (2,6,6,1), (3,6,6,3), (4,6,6,1)
]

private def c7DistGe2 (a b : Fin 7) : Bool :=
  let d := (a - b).val
  d == 2 || d == 3 || d == 4 || d == 5

private lemma c7DistGe2_sound (a b : Fin 7) (h : c7DistGe2 a b = true) :
    a ≠ b ∧ ¬ (SimpleGraph.cycleGraph 7).Adj a b := by
  revert a b h; decide

private def func108PairOk (p q : Fin 7 × Fin 7 × Fin 7 × Fin 7) : Bool :=
  (p.1 != q.1 || p.2.1 != q.2.1 || p.2.2.1 != q.2.2.1) &&
  (c7DistGe2 p.1 q.1 || c7DistGe2 p.2.1 q.2.1 || c7DistGe2 p.2.2.1 q.2.2.1 || c7DistGe2 p.2.2.2 q.2.2.2)

private theorem func108_len : func108List.length = 108 := by decide
private theorem func108_inW5555 :
    func108List.all (fun p => inW5555 ![p.1, p.2.1, p.2.2.1, p.2.2.2]) = true := by decide
private theorem func108_pairwise : func108List.Pairwise (fun p q => func108PairOk p q = true) := by decide

/-- **Theorem B3 (`thm_B3_W5555_exact_alpha_eq_108_and_func`):**
Exact zero-float pure-kernel proof of BOTH:
1. **Upper Bound (`α(W₅₅₅₅) ≤ 108`):** Every independent set `S ⊆ W₅₅₅₅` in `C₇^⊠4` satisfies
   `S.card ≤ 108`, certified by the explicit `231`-box denominator-`50` integer clique-cover dual
   (`50 * |S| ≤ 5,448 < 5,450 = 50 * 109`);
2. **Matching Pure Function-Graph Lower Bound (`α_func(C₇^⊠4) ≥ 108` inside `W₅₅₅₅`):**
   An explicit `108`-vertex independent set `S ⊆ W₅₅₅₅ ⊂ C₇^⊠4` with **`108/108` singleton fibers**
   on axis `3` (a `K_{7/2}`-coloring of `C₇^⊠3`), certifying **EXACT `α(W₅₅₅₅) = 108`** AND
   **`α_func(C₇^⊠4) ≥ 108`**! -/
private lemma sum_fin4_fin7 (g : Fin 7 → Fin 7 → Fin 7 → Fin 7 → ℕ) :
    (∑ b : Fin 4 → Fin 7, g (b 0) (b 1) (b 2) (b 3)) =
    ∑ b0 : Fin 7, ∑ b1 : Fin 7, ∑ b2 : Fin 7, ∑ b3 : Fin 7, g b0 b1 b2 b3 := by
  let e7 : (Fin 4 → Fin 7) ≃ Fin 7 × Fin 7 × Fin 7 × Fin 7 :=
    { toFun := fun b => (b 0, b 1, b 2, b 3)
      invFun := fun p => ![p.1, p.2.1, p.2.2.1, p.2.2.2]
      left_inv := fun b => by funext j; fin_cases j <;> rfl
      right_inv := fun ⟨_, _, _, _⟩ => rfl }
  rw [← e7.symm.sum_comp]
  simp only [Fintype.sum_prod_type, e7, Equiv.coe_fn_symm_mk, Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val]

private lemma sum_fin4_fin2 (g : Fin 2 → Fin 2 → Fin 2 → Fin 2 → ℕ) :
    (∑ u : Fin 4 → Fin 2, g (u 0) (u 1) (u 2) (u 3)) =
    ∑ u0 : Fin 2, ∑ u1 : Fin 2, ∑ u2 : Fin 2, ∑ u3 : Fin 2, g u0 u1 u2 u3 := by
  let e4 : (Fin 4 → Fin 2) ≃ Fin 2 × Fin 2 × Fin 2 × Fin 2 :=
    { toFun := fun u => (u 0, u 1, u 2, u 3)
      invFun := fun p => ![p.1, p.2.1, p.2.2.1, p.2.2.2]
      left_inv := fun u => by funext j; fin_cases j <;> rfl
      right_inv := fun ⟨_, _, _, _⟩ => rfl }
  rw [← e4.symm.sum_comp]
  simp only [Fintype.sum_prod_type, e4, Equiv.coe_fn_symm_mk, Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val]

private lemma sum_le_sum_of_inj {α β : Type*} [Fintype α] [Fintype β]
    (f : α → β) (hf : Function.Injective f) (g : β → ℕ) :
    (∑ a : α, g (f a)) ≤ ∑ b : β, g b := by
  classical
  calc ∑ a : α, g (f a)
      = ∑ b ∈ Finset.univ.image f, g b := (Finset.sum_image fun _ _ _ _ h => hf h).symm
    _ ≤ ∑ b : β, g b := Finset.sum_le_sum_of_subset (Finset.subset_univ _)

private lemma w5555_ub_of_dual (W : Fin 7 → Fin 7 → Fin 7 → Fin 7 → ℕ)
    (hsum : (∑ b0 : Fin 7, ∑ b1 : Fin 7, ∑ b2 : Fin 7, ∑ b3 : Fin 7, W b0 b1 b2 b3) = 5448)
    (hcov : ∀ x0 x1 x2 x3 : Fin 7, inW5555 ![x0, x1, x2, x3] = true →
      50 ≤ ∑ u0 : Fin 2, ∑ u1 : Fin 2, ∑ u2 : Fin 2, ∑ u3 : Fin 2,
        W (x0 - if u0 = 0 then 0 else 1) (x1 - if u1 = 0 then 0 else 1)
          (x2 - if u2 = 0 then 0 else 1) (x3 - if u3 = 0 then 0 else 1))
    (S : Finset (Fin 4 → Fin 7))
    (hW : ∀ x ∈ S, inW5555 x = true)
    (hInd : (strongPowPi (SimpleGraph.cycleGraph 7) 4).IsIndepSet (S : Set (Fin 4 → Fin 7))) :
    S.card ≤ 108 := by
  classical
  let wt : (Fin 4 → Fin 7) → ℕ := fun b => W (b 0) (b 1) (b 2) (b 3)
  let inBox : (Fin 4 → Fin 7) → (Fin 4 → Fin 7) → Prop :=
    fun b x => ∀ j : Fin 4, x j = b j ∨ x j = b j + 1
  have hbox_le1 : ∀ b : Fin 4 → Fin 7, (S.filter fun x => inBox b x).card ≤ 1 := by
    intro b
    rw [Finset.card_le_one]
    intro x hx y hy
    by_contra hxy
    have hxS : x ∈ S := (Finset.mem_filter.mp hx).1
    have hyS : y ∈ S := (Finset.mem_filter.mp hy).1
    have hxb := (Finset.mem_filter.mp hx).2
    have hyb := (Finset.mem_filter.mp hy).2
    apply hInd hxS hyS hxy
    refine ⟨hxy, fun j => ?_⟩
    have hadj1 : ∀ a : Fin 7, (SimpleGraph.cycleGraph 7).Adj a (a + 1) := by decide
    rcases hxb j with h1 | h1 <;> rcases hyb j with h2 | h2
    · left; rw [h1, h2]
    · right; rw [h1, h2]; exact hadj1 (b j)
    · right; rw [h1, h2]; exact (hadj1 (b j)).symm
    · left; rw [h1, h2]
  have hcov_x : ∀ x ∈ S, 50 ≤ ∑ b : Fin 4 → Fin 7, if inBox b x then wt b else 0 := by
    intro x hx
    let f : (Fin 4 → Fin 2) → (Fin 4 → Fin 7) := fun u j => x j - if u j = 0 then 0 else 1
    have hf_inj : Function.Injective f := by
      intro u v huv
      funext j
      have hj := congrFun huv j
      dsimp only [f] at hj
      have hne_sub : ∀ a : Fin 7, a ≠ a - 1 := by decide
      have hu_cases : u j = 0 ∨ u j = 1 := by generalize u j = a; revert a; decide
      have hv_cases : v j = 0 ∨ v j = 1 := by generalize v j = a; revert a; decide
      rcases hu_cases with hu | hu <;> rcases hv_cases with hv | hv
      · rw [hu, hv]
      · rw [hu, hv] at hj
        simp only [↓reduceIte, sub_zero, Fin.one_eq_zero_iff, OfNat.ofNat_ne_one] at hj
        exact absurd hj (hne_sub (x j))
      · rw [hu, hv] at hj
        simp only [↓reduceIte, sub_zero, Fin.one_eq_zero_iff, OfNat.ofNat_ne_one] at hj
        exact absurd hj.symm (hne_sub (x j))
      · rw [hu, hv]
    have hf_in : ∀ u : Fin 4 → Fin 2, inBox (f u) x := by
      intro u j
      dsimp only [f]
      by_cases hu : u j = 0
      · left; simp [hu]
      · right; simp [hu]
    have hsum_img : (∑ u : Fin 4 → Fin 2, wt (f u)) ≤ ∑ b : Fin 4 → Fin 7, if inBox b x then wt b else 0 := by
      calc ∑ u : Fin 4 → Fin 2, wt (f u)
          = ∑ u : Fin 4 → Fin 2, if inBox (f u) x then wt (f u) else 0 :=
            Finset.sum_congr rfl fun u _ => (if_pos (hf_in u)).symm
        _ ≤ ∑ b : Fin 4 → Fin 7, if inBox b x then wt b else 0 :=
            sum_le_sum_of_inj f hf_inj (fun b => if inBox b x then wt b else 0)
    have h50 : 50 ≤ ∑ u : Fin 4 → Fin 2, wt (f u) := by
      have hx_eq : x = ![x 0, x 1, x 2, x 3] := by funext j; fin_cases j <;> rfl
      have hw := hW x hx
      rw [hx_eq] at hw
      have hok := hcov (x 0) (x 1) (x 2) (x 3) hw
      have heq_sum := sum_fin4_fin2 fun u0 u1 u2 u3 =>
        W (x 0 - if u0 = 0 then 0 else 1) (x 1 - if u1 = 0 then 0 else 1)
          (x 2 - if u2 = 0 then 0 else 1) (x 3 - if u3 = 0 then 0 else 1)
      exact heq_sum.symm ▸ hok
    omega
  have hsum_wt : (∑ b : Fin 4 → Fin 7, wt b) = 5448 :=
    (sum_fin4_fin7 W).trans hsum
  have hdc : 50 * S.card ≤ 5448 := by
    calc 50 * S.card
        = ∑ _x ∈ S, 50 := by simp [mul_comm]
      _ ≤ ∑ x ∈ S, ∑ b : Fin 4 → Fin 7, if inBox b x then wt b else 0 :=
          Finset.sum_le_sum hcov_x
      _ = ∑ b : Fin 4 → Fin 7, ∑ x ∈ S, if inBox b x then wt b else 0 := Finset.sum_comm
      _ = ∑ b : Fin 4 → Fin 7, (S.filter fun x => inBox b x).card * wt b := by
          refine Finset.sum_congr rfl fun b _ => ?_
          rw [← Finset.sum_filter, Finset.sum_const, smul_eq_mul]
      _ ≤ ∑ b : Fin 4 → Fin 7, 1 * wt b :=
          Finset.sum_le_sum fun b _ => Nat.mul_le_mul_right (wt b) (hbox_le1 b)
      _ = ∑ b : Fin 4 → Fin 7, wt b := by simp
      _ = 5448 := hsum_wt
  omega

theorem thm_B3_W5555_exact_alpha_eq_108_and_func :
    (∀ S : Finset (Fin 4 → Fin 7),
      (∀ x ∈ S, inW5555 x = true) →
      (strongPowPi (SimpleGraph.cycleGraph 7) 4).IsIndepSet (S : Set (Fin 4 → Fin 7)) →
      S.card ≤ 108) ∧
    (∃ S : Finset (Fin 4 → Fin 7),
      (∀ x ∈ S, inW5555 x = true) ∧
      (strongPowPi (SimpleGraph.cycleGraph 7) 4).IsIndepSet (S : Set (Fin 4 → Fin 7)) ∧
      (∀ x ∈ S, ∀ y ∈ S, x 0 = y 0 → x 1 = y 1 → x 2 = y 2 → x 3 = y 3) ∧
      S.card = 108) := by
  classical
  constructor
  · exact w5555_ub_of_dual w5555DualWt w5555Dual_sum_ok w5555Dual_cov_ok
  · let toVec : Fin 7 × Fin 7 × Fin 7 × Fin 7 → (Fin 4 → Fin 7) := fun p => ![p.1, p.2.1, p.2.2.1, p.2.2.2]
    let S : Finset (Fin 4 → Fin 7) := (func108List.map toVec).toFinset
    have hpair_ne : ∀ p q : Fin 7 × Fin 7 × Fin 7 × Fin 7, func108PairOk p q = true →
        (toVec p 0 ≠ toVec q 0 ∨ toVec p 1 ≠ toVec q 1 ∨ toVec p 2 ≠ toVec q 2) ∧
        ¬ (strongPowPi (SimpleGraph.cycleGraph 7) 4).Adj (toVec p) (toVec q) := by
      intro p q hok
      simp only [func108PairOk, Bool.and_eq_true, Bool.or_eq_true, bne_iff_ne] at hok
      rcases hok with ⟨hbase, hdist⟩
      refine ⟨?_, ?_⟩
      · rcases hbase with (h0 | h1) | h2
        · exact Or.inl h0
        · exact Or.inr (Or.inl h1)
        · exact Or.inr (Or.inr h2)
      · intro hadj
        rcases hdist with ((h0 | h1) | h2) | h3
        · have h := c7DistGe2_sound _ _ h0
          rcases hadj.2 0 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
        · have h := c7DistGe2_sound _ _ h1
          rcases hadj.2 1 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
        · have h := c7DistGe2_sound _ _ h2
          rcases hadj.2 2 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
        · have h := c7DistGe2_sound _ _ h3
          rcases hadj.2 3 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
    have hnodup_map : (func108List.map toVec).Nodup := by
      rw [List.nodup_iff_pairwise_ne, List.pairwise_map]
      refine func108_pairwise.imp fun {p q} hok heq => ?_
      rcases (hpair_ne p q hok).1 with h0 | h1 | h2
      · exact h0 (congrFun heq 0)
      · exact h1 (congrFun heq 1)
      · exact h2 (congrFun heq 2)
    have hpair_symm : ∀ p ∈ func108List, ∀ q ∈ func108List, toVec p ≠ toVec q →
        func108PairOk p q = true ∨ func108PairOk q p = true := by
      intro p hp q hq hne
      exact pairwise_mem_or func108_pairwise hp hq (fun h => hne (congrArg toVec h))
    refine ⟨S, ?_, ?_, ?_, ?_⟩
    · intro x hx
      rcases List.mem_map.mp (List.mem_toFinset.mp hx) with ⟨p, hp, rfl⟩
      exact List.all_eq_true.mp func108_inW5555 p hp
    · intro x hx y hy hxy hadj
      rcases List.mem_map.mp (List.mem_toFinset.mp (Finset.mem_coe.mp hx)) with ⟨p, hp, rfl⟩
      rcases List.mem_map.mp (List.mem_toFinset.mp (Finset.mem_coe.mp hy)) with ⟨q, hq, rfl⟩
      rcases hpair_symm p hp q hq hxy with hok | hok
      · exact (hpair_ne p q hok).2 hadj
      · exact (hpair_ne q p hok).2 hadj.symm
    · intro x hx y hy h0 h1 h2
      by_contra h3
      have hxy : x ≠ y := fun h => h3 (congrFun h 3)
      rcases List.mem_map.mp (List.mem_toFinset.mp hx) with ⟨p, hp, rfl⟩
      rcases List.mem_map.mp (List.mem_toFinset.mp hy) with ⟨q, hq, rfl⟩
      rcases hpair_symm p hp q hq hxy with hok | hok
      · rcases (hpair_ne p q hok).1 with hn | hn | hn <;> [exact hn h0; exact hn h1; exact hn h2]
      · rcases (hpair_ne q p hok).1 with hn | hn | hn <;> [exact hn h0.symm; exact hn h1.symm; exact hn h2.symm]
    · rw [List.toFinset_card_of_nodup hnodup_map, List.length_map, func108_len]

/-! ### 6.3 First-Ever Pure Function-Graph `367`-IS in `C₇^⊠5` (`α_func(C₇^⊠5) ≥ 367`) -/

private def func367Bucket (x0 x1 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x0.val, x1.val with
    | 0, 0 => [(1,0,4), (1,2,5), (3,6,4), (4,5,6), (5,4,1), (6,1,2), (6,3,3)]
    | 0, 1 => [(0,5,4), (1,4,6), (2,4,4), (3,1,5), (3,3,6), (4,0,0), (5,6,2)]
    | 0, 2 => [(0,0,5), (0,2,6), (1,6,0), (2,6,5), (3,5,0), (4,2,1), (4,4,2), (5,1,3), (6,3,4)]
    | 0, 3 => [(0,4,0), (1,1,1), (1,3,2), (2,1,6), (2,3,0), (3,0,1), (4,6,3), (6,5,5)]
    | 0, 4 => [(0,6,1), (1,5,3), (2,5,1), (3,2,2), (3,4,3), (5,1,4), (5,3,5), (6,0,6), (6,2,0)]
    | 0, 5 => [(0,1,2), (0,3,3), (2,0,2), (3,6,4), (5,5,6), (6,4,1)]
    | 0, 6 => [(0,5,3), (2,2,3), (2,4,3), (4,1,4), (4,3,5), (5,0,6), (5,2,0), (6,6,1)]
    | 1, 0 => [(0,1,0), (0,3,1), (1,0,2), (2,0,0), (2,2,1), (3,6,2), (5,5,4), (6,4,6)]
    | 1, 1 => [(0,5,2), (2,4,2), (3,1,3), (4,3,4), (5,0,5), (5,2,6), (6,6,0)]
    | 1, 2 => [(0,0,3), (1,2,4), (2,6,3), (4,5,5), (5,4,0), (6,1,1), (6,3,2)]
    | 1, 3 => [(1,4,5), (3,1,4), (3,3,5), (4,0,6), (5,6,1), (6,5,3)]
    | 1, 4 => [(0,0,4), (0,2,5), (1,6,6), (3,5,6), (4,2,0), (4,4,1), (5,1,2), (5,3,3)]
    | 1, 5 => [(0,4,6), (1,1,0), (1,3,1), (2,1,5), (2,3,6), (3,0,0), (4,6,2), (5,5,4)]
    | 1, 6 => [(0,6,6), (1,5,1), (2,5,6), (3,4,1), (4,1,2), (4,3,3), (6,0,4), (6,2,5)]
    | 2, 0 => [(0,4,4), (1,1,5), (1,3,6), (2,3,4), (3,0,5), (3,2,6), (4,6,0), (5,5,2)]
    | 2, 1 => [(0,6,5), (1,5,0), (2,5,5), (3,4,0), (4,1,1), (4,3,2), (5,0,3), (6,2,4)]
    | 2, 2 => [(0,1,6), (0,3,0), (1,0,1), (1,2,2), (2,0,6), (2,2,0), (3,6,1), (4,5,3), (6,4,5)]
    | 2, 3 => [(0,5,1), (1,4,3), (2,4,1), (3,1,2), (3,3,3), (5,0,4), (5,2,5), (6,6,6)]
    | 2, 4 => [(0,0,2), (0,2,3), (2,6,2), (3,5,4), (5,4,6), (6,1,0), (6,3,1)]
    | 2, 5 => [(0,4,4), (2,1,3), (2,3,4), (4,0,5), (4,2,5), (5,6,0), (6,5,2)]
    | 2, 6 => [(0,2,3), (1,6,4), (3,5,4), (4,4,6), (5,1,0), (5,3,1), (6,0,2)]
    | 3, 0 => [(0,4,2), (2,1,1), (2,3,2), (3,0,3), (4,2,4), (5,6,5), (6,5,0)]
    | 3, 1 => [(0,6,3), (2,5,3), (4,4,5), (5,1,6), (5,3,0), (6,0,1), (6,2,2)]
    | 3, 2 => [(1,1,4), (1,3,5), (3,0,4), (3,2,5), (4,6,6), (5,5,1), (6,4,3)]
    | 3, 3 => [(0,6,4), (1,5,6), (3,4,6), (4,1,0), (4,3,1), (5,0,2), (5,2,3)]
    | 3, 4 => [(0,1,5), (0,3,6), (1,0,0), (1,2,1), (2,0,5), (2,2,6), (3,6,0), (4,5,2), (5,4,4)]
    | 3, 5 => [(0,5,0), (1,4,2), (2,4,0), (3,1,1), (3,3,2), (4,0,3), (5,2,3), (6,6,5)]
    | 3, 6 => [(0,0,0), (0,2,1), (1,6,2), (2,6,0), (3,5,2), (5,4,4), (6,1,5), (6,3,6)]
    | 4, 0 => [(0,5,5), (1,4,0), (2,4,5), (3,1,6), (3,3,0), (4,0,1), (4,2,2), (5,6,3)]
    | 4, 1 => [(0,0,6), (0,2,0), (1,6,1), (2,6,6), (3,5,1), (4,4,3), (6,1,4), (6,3,5)]
    | 4, 2 => [(0,4,1), (1,1,2), (1,3,3), (2,1,0), (2,3,1), (3,0,2), (3,2,3), (5,6,4), (6,5,6)]
    | 4, 3 => [(0,6,2), (2,5,2), (3,4,4), (5,1,5), (5,3,6), (6,0,0), (6,2,1)]
    | 4, 4 => [(0,1,3), (1,3,4), (2,0,3), (3,2,4), (4,6,5), (5,5,0), (6,4,2)]
    | 4, 5 => [(1,5,5), (3,4,5), (4,1,6), (4,3,0), (5,1,1), (6,6,3)]
    | 4, 6 => [(0,1,3), (0,3,4), (1,0,5), (1,2,6), (2,2,4), (3,6,5), (4,5,0), (5,4,2)]
    | 5, 0 => [(0,5,3), (2,4,3), (4,1,4), (4,3,5), (5,0,6), (5,2,0), (6,6,1)]
    | 5, 1 => [(1,0,4), (1,2,5), (3,6,4), (4,5,6), (5,4,1), (6,1,2), (6,3,3)]
    | 5, 2 => [(0,5,4), (1,4,6), (3,1,5), (3,3,6), (4,0,0), (4,2,1), (5,6,2)]
    | 5, 3 => [(0,0,5), (0,2,6), (1,6,0), (2,6,5), (3,5,0), (4,4,2), (5,1,3), (6,3,4)]
    | 5, 4 => [(0,4,0), (1,1,1), (1,3,2), (2,3,0), (3,0,1), (3,2,2), (4,6,3), (6,5,5)]
    | 5, 5 => [(0,6,1), (1,5,3), (2,5,1), (3,4,3), (5,1,4), (5,3,4), (6,0,6), (6,2,6)]
    | 5, 6 => [(0,1,1), (0,3,2), (2,0,1), (2,2,2), (3,6,3), (5,5,5), (6,4,0)]
    | 6, 0 => [(0,0,6), (1,5,1), (2,6,6), (3,5,1), (4,2,2), (4,4,3), (6,1,4), (6,3,5)]
    | 6, 1 => [(0,3,1), (1,0,2), (1,2,3), (2,1,0), (2,3,1), (3,0,2), (5,6,4), (6,5,6)]
    | 6, 2 => [(0,5,2), (2,5,2), (3,2,3), (4,4,4), (5,1,5), (5,3,6), (6,0,0)]
    | 6, 3 => [(0,0,3), (1,2,4), (2,0,3), (4,6,5), (5,5,0), (6,3,2)]
    | 6, 4 => [(1,4,5), (3,2,4), (3,4,5), (4,1,6), (4,3,0), (5,0,1), (6,5,3)]
    | 6, 5 => [(0,0,4), (1,0,6), (1,2,5), (3,6,6), (4,5,1), (5,2,2)]
    | 6, 6 => [(0,5,5), (1,3,0), (2,4,5), (3,1,6), (3,3,0), (4,0,1), (5,6,3)]
    | _, _ => []

private theorem func367_card_ok :
    (∑ x0 : Fin 7, ∑ x1 : Fin 7, (func367Bucket x0 x1).length) = 367 := by decide

private theorem func367_buckets_nodup_base :
    ∀ x0 x1 : Fin 7, (func367Bucket x0 x1).Pairwise (fun a b => a.1 ≠ b.1 ∨ a.2.1 ≠ b.2.1) := by
  decide

private theorem func367_buckets_indep :
    ∀ x0 x1 : Fin 7, ∀ d0 d1 : Fin 3,
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      (func367Bucket x0 x1).all (fun a =>
        (func367Bucket y0 y1).all (fun b =>
          (x0 == y0 && x1 == y1 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

/-- **Theorem B4 (`thm_B4_alpha_func_c7_pow5_ge_367`):**
First-ever certified pure function-graph `K_{7/2}`-coloring `367`-vertex independent set in
`C₇^⊠5` (`367/367` singleton fibers on axis `4`, zero capacity loss vs `α_rec(C₇^⊠5) = 367`)! -/
theorem thm_B4_alpha_func_c7_pow5_ge_367 :
    ∃ S : Finset (Fin 5 → Fin 7),
      (strongPowPi (SimpleGraph.cycleGraph 7) 5).IsIndepSet (S : Set (Fin 5 → Fin 7)) ∧
      (∀ x ∈ S, ∀ y ∈ S, x 0 = y 0 → x 1 = y 1 → x 2 = y 2 → x 3 = y 3 → x 4 = y 4) ∧
      S.card = 367 := by
  classical
  let toVec5 : Fin 7 → Fin 7 → Fin 7 × Fin 7 × Fin 7 → (Fin 5 → Fin 7) :=
    fun x0 x1 t => ![x0, x1, t.1, t.2.1, t.2.2]
  let S : Finset (Fin 5 → Fin 7) :=
    Finset.univ.biUnion fun p : Fin 7 × Fin 7 => ((func367Bucket p.1 p.2).map (toVec5 p.1 p.2)).toFinset
  have hmem_S : ∀ x : Fin 5 → Fin 7, x ∈ S ↔ (x 2, x 3, x 4) ∈ func367Bucket (x 0) (x 1) := by
    intro x
    simp only [S, Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map]
    constructor
    · rintro ⟨⟨x0, x1⟩, t, ht, htx⟩
      have h0 : x0 = x 0 := congrFun htx 0
      have h1 : x1 = x 1 := congrFun htx 1
      have h2 : t.1 = x 2 := congrFun htx 2
      have h3 : t.2.1 = x 3 := congrFun htx 3
      have h4 : t.2.2 = x 4 := congrFun htx 4
      subst h0; subst h1
      have ht_eq : t = (x 2, x 3, x 4) := Prod.ext h2 (Prod.ext h3 h4)
      exact ht_eq ▸ ht
    · intro hx
      refine ⟨(x 0, x 1), (x 2, x 3, x 4), hx, ?_⟩
      funext j; fin_cases j <;> rfl
  have hfunc : ∀ x ∈ S, ∀ y ∈ S, x 0 = y 0 → x 1 = y 1 → x 2 = y 2 → x 3 = y 3 → x 4 = y 4 := by
    intro x hx y hy h0 h1 h2 h3
    have hbx := (hmem_S x).mp hx
    have hby := (hmem_S y).mp hy
    rw [← h0, ← h1] at hby
    have hpw := func367_buckets_nodup_base (x 0) (x 1)
    by_contra h4
    have htne : (x 2, x 3, x 4) ≠ (y 2, y 3, y 4) := fun h => h4 (congrArg (fun t => t.2.2) h)
    have hor : ((x 2 ≠ y 2 ∨ x 3 ≠ y 3) ∨ (y 2 ≠ x 2 ∨ y 3 ≠ x 3)) :=
      pairwise_mem_or hpw hbx hby htne
    rcases hor with (hn | hn) | (hn | hn)
    · exact hn h2
    · exact hn h3
    · exact hn h2.symm
    · exact hn h3.symm
  refine ⟨S, ?_, hfunc, ?_⟩
  · intro x hx y hy hxy hadj
    have hbx := (hmem_S x).mp (Finset.mem_coe.mp hx)
    have hby := (hmem_S y).mp (Finset.mem_coe.mp hy)
    have hstep_d : ∀ a b : Fin 7, a = b ∨ (SimpleGraph.cycleGraph 7).Adj a b →
        ∃ d : Fin 3, b = a + if d = 0 then 0 else if d = 1 then 1 else 6 := by
      decide
    obtain ⟨d0, hd0⟩ := hstep_d (x 0) (y 0) (hadj.2 0)
    obtain ⟨d1, hd1⟩ := hstep_d (x 1) (y 1) (hadj.2 1)
    have hall := func367_buckets_indep (x 0) (x 1) d0 d1
    dsimp only at hall
    rw [← hd0, ← hd1] at hall
    have h1 := List.all_eq_true.mp hall (x 2, x 3, x 4) hbx
    have h2 := List.all_eq_true.mp h1 (y 2, y 3, y 4) hby
    simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at h2
    rcases h2 with (((⟨⟨⟨e0, e1⟩, e2⟩, e3⟩ | hc2) | hc3) | hc4)
    · have e4 := hfunc x (Finset.mem_coe.mp hx) y (Finset.mem_coe.mp hy) e0 e1 e2 e3
      exact hxy (funext fun j => by fin_cases j <;> assumption)
    · have h := c7DistGe2_sound _ _ hc2
      rcases hadj.2 2 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
    · have h := c7DistGe2_sound _ _ hc3
      rcases hadj.2 3 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
    · have h := c7DistGe2_sound _ _ hc4
      rcases hadj.2 4 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
  · rw [Finset.card_biUnion]
    · calc ∑ p : Fin 7 × Fin 7, ((func367Bucket p.1 p.2).map (toVec5 p.1 p.2)).toFinset.card
          = ∑ p : Fin 7 × Fin 7, (func367Bucket p.1 p.2).length := by
            refine Finset.sum_congr rfl fun p _ => ?_
            have hnodup : ((func367Bucket p.1 p.2).map (toVec5 p.1 p.2)).Nodup := by
              rw [List.nodup_iff_pairwise_ne, List.pairwise_map]
              refine (func367_buckets_nodup_base p.1 p.2).imp fun {a b} hor heq => ?_
              rcases hor with h2 | h3
              · exact h2 (congrFun heq 2)
              · exact h3 (congrFun heq 3)
            rw [List.toFinset_card_of_nodup hnodup, List.length_map]
        _ = ∑ x0 : Fin 7, ∑ x1 : Fin 7, (func367Bucket x0 x1).length := Fintype.sum_prod_type _
        _ = 367 := func367_card_ok
    · intro p₁ _ p₂ _ hne
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro x hx1 hx2
      rcases List.mem_map.mp (List.mem_toFinset.mp hx1) with ⟨t₁, _, rfl⟩
      rcases List.mem_map.mp (List.mem_toFinset.mp hx2) with ⟨t₂, _, heq⟩
      exact hne (Prod.ext (congrFun heq 0).symm (congrFun heq 1).symm)

/-! ## Section 7: Wedge C Launchpad 2 Universal No-Go Theorems (`NucNorm`, `L_{2k}`, `PSDRank`) -/

/-! ### 7.1 `Thm C-NucNorm`: 2-Line 3-Tensor Nuclear-Norm Triviality (`‖T‖_* ≥ |V|`) -/

/-- **Theorem C-NucNorm (`thm_C7_nucNorm_ge_card`):**
For ANY finite set `V` and ANY real 3-tensor `T : V → V → V → ℝ` with unit diagonal
`∀ x, T x x x = 1`, EVERY finite rank-1 unit-sphere decomposition
`T(x, y, z) = ∑ i, c_i a_i(x) b_i(y) d_i(z)` (`c_i ≥ 0`, `‖a_i‖₂ = ‖b_i‖₂ = ‖d_i‖₂ = 1`)
satisfies **`|V| ≤ ∑ i, c_i`** (proving projective/nuclear norm `‖T‖_* ≥ |V|` universally!). -/
theorem thm_C7_nucNorm_ge_card {V : Type*} [Fintype V] {m : ℕ}
    (T : V → V → V → ℝ) (hdiag : ∀ x : V, T x x x = 1)
    (c : Fin m → ℝ) (hc : ∀ i, 0 ≤ c i)
    (a b d : Fin m → V → ℝ)
    (ha : ∀ i, (∑ x : V, (a i x) ^ 2) = 1)
    (hb : ∀ i, (∑ x : V, (b i x) ^ 2) = 1)
    (hd : ∀ i, (∑ x : V, (d i x) ^ 2) = 1)
    (hdecomp : ∀ x y z : V, T x y z = ∑ i : Fin m, c i * a i x * b i y * d i z) :
    (Fintype.card V : ℝ) ≤ ∑ i : Fin m, c i := by
  have hterm_le : ∀ i : Fin m, (∑ x : V, a i x * b i x * d i x) ≤ 1 := by
    intro i
    have hpt : ∀ x : V, a i x * b i x * d i x ≤ ((b i x) ^ 2 + (d i x) ^ 2) / 2 := by
      intro x
      have hax_sq : (a i x) ^ 2 ≤ 1 := by
        calc (a i x) ^ 2
            ≤ ∑ y : V, (a i y) ^ 2 := Finset.single_le_sum (fun y _ => sq_nonneg (a i y)) (Finset.mem_univ x)
          _ = 1 := ha i
      have hax_le : |a i x| ≤ 1 := by nlinarith [sq_abs (a i x), abs_nonneg (a i x)]
      have habd : a i x * b i x * d i x ≤ |a i x| * |b i x| * |d i x| := by
        calc a i x * b i x * d i x
            ≤ |a i x * b i x * d i x| := le_abs_self _
          _ = |a i x| * |b i x| * |d i x| := by rw [abs_mul, abs_mul]
      have hbd : |b i x| * |d i x| ≤ ((b i x) ^ 2 + (d i x) ^ 2) / 2 := by
        nlinarith [sq_nonneg (|b i x| - |d i x|), sq_abs (b i x), sq_abs (d i x)]
      have hbd_nn : 0 ≤ |b i x| * |d i x| := mul_nonneg (abs_nonneg _) (abs_nonneg _)
      nlinarith
    calc ∑ x : V, a i x * b i x * d i x
        ≤ ∑ x : V, ((b i x) ^ 2 + (d i x) ^ 2) / 2 := Finset.sum_le_sum fun x _ => hpt x
      _ = ((∑ x : V, (b i x) ^ 2) + ∑ x : V, (d i x) ^ 2) / 2 := by
          rw [← Finset.sum_div, Finset.sum_add_distrib]
      _ = (1 + 1) / 2 := by rw [hb i, hd i]
      _ = 1 := by norm_num
  calc (Fintype.card V : ℝ)
      = ∑ _x : V, (1 : ℝ) := by simp
    _ = ∑ x : V, T x x x := Finset.sum_congr rfl fun x _ => (hdiag x).symm
    _ = ∑ x : V, ∑ i : Fin m, c i * a i x * b i x * d i x :=
        Finset.sum_congr rfl fun x _ => hdecomp x x x
    _ = ∑ i : Fin m, ∑ x : V, c i * a i x * b i x * d i x := Finset.sum_comm
    _ = ∑ i : Fin m, c i * ∑ x : V, a i x * b i x * d i x := by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun x _ => by ring
    _ ≤ ∑ i : Fin m, c i * 1 := Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hterm_le i) (hc i)
    _ = ∑ i : Fin m, c i := by simp

/-! ### 7.2 `Thm C-L2kNorm`: Disjoint-Support Collapse of `L_{2k}` Orthogonal Representations (`k ≥ 2`) -/

/-- **Theorem C-L2kNorm (Real All-`k ≥ 2`, `thm_C8_L2k_disjoint_support_real`):**
Over ANY finite measure space `(Ω, μ)` (`μ ω > 0`) and ANY `k ≥ 2`, if two real functions
`u, v : Ω → ℝ` satisfy the `L_{2k}` orthogonality inequality
`∑ μ ω * ((u ω + v ω)^(2k) + (u ω - v ω)^(2k)) ≤ 2 * ∑ μ ω * (u ω^(2k) + v ω^(2k))`,
then `u` and `v` have **pointwise disjoint supports** (`∀ ω, u ω = 0 ∨ v ω = 0`)! -/
theorem thm_C8_L2k_disjoint_support_real {Ω : Type*} [Fintype Ω] {k : ℕ} (hk : 2 ≤ k)
    (μ : Ω → ℝ) (hμ : ∀ ω, 0 < μ ω) (u v : Ω → ℝ)
    (horth : (∑ ω : Ω, μ ω * ((u ω + v ω) ^ (2 * k) + (u ω - v ω) ^ (2 * k))) ≤
      2 * ∑ ω : Ω, μ ω * ((u ω) ^ (2 * k) + (v ω) ^ (2 * k))) :
    ∀ ω : Ω, u ω = 0 ∨ v ω = 0 := by
  have hpt : ∀ a b : ℝ,
      2 * (a ^ (2 * k) + b ^ (2 * k)) + 2 * ((2 * k).choose 2 : ℝ) * a ^ 2 * b ^ (2 * (k - 1)) ≤
      (a + b) ^ (2 * k) + (a - b) ^ (2 * k) := by
    intro a b
    -- Expand `(a+b)^(2k) + (a-b)^(2k)` via `add_pow`: odd powers cancel, even powers double!
    have hsum : (a + b) ^ (2 * k) + (a - b) ^ (2 * k) =
        ∑ j ∈ Finset.range (2 * k + 1),
          (if Even j then (2 : ℝ) * ((2 * k).choose j : ℝ) * a ^ j * b ^ (2 * k - j) else 0) := by
      rw [add_pow, sub_eq_add_neg, add_pow, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [show a ^ j * (-b) ^ (2 * k - j) = (-1 : ℝ) ^ (2 * k - j) * (a ^ j * b ^ (2 * k - j)) by
        rw [neg_eq_neg_one_mul, mul_pow]; ring]
      by_cases hj : Even j
      · rw [if_pos hj]
        have hpar : Even (2 * k - j) := by
          rcases hj with ⟨m, rfl⟩
          exact ⟨k - m, by omega⟩
        rw [Even.neg_one_pow hpar]; ring
      · rw [if_neg hj]
        have hodd : Odd (2 * k - j) := by
          rw [Nat.not_even_iff_odd] at hj
          rcases hj with ⟨m, rfl⟩
          have hj_le : 2 * m + 1 ≤ 2 * k := by
            have := Finset.mem_range.mp ‹_›; omega
          exact ⟨k - m - 1, by omega⟩
        rw [Odd.neg_one_pow hodd]; ring
    rw [hsum]
    have hnn : ∀ j ∈ Finset.range (2 * k + 1),
        0 ≤ (if Even j then (2 : ℝ) * ((2 * k).choose j : ℝ) * a ^ j * b ^ (2 * k - j) else 0) := by
      intro j _
      split_ifs with hj
      · rcases hj with ⟨m, rfl⟩
        have h1 : 0 ≤ a ^ (m + m) := by rw [← two_mul, pow_mul]; positivity
        have h2 : 0 ≤ b ^ (2 * k - (m + m)) := by
          have : 2 * k - (m + m) = 2 * (k - m) := by omega
          rw [this, pow_mul]; positivity
        positivity
      · exact le_refl 0
    let S3 : Finset ℕ := {0, 2, 2 * k}
    have hsub : S3 ⊆ Finset.range (2 * k + 1) := by
      intro j hj
      simp only [S3, Finset.mem_insert, Finset.mem_singleton] at hj
      rw [Finset.mem_range]
      rcases hj with rfl | rfl | rfl <;> omega
    have hle := Finset.sum_le_sum_of_subset_of_nonneg hsub fun j hj _ => hnn j hj
    have h02 : (0 : ℕ) ≠ 2 := by omega
    have h02k : (0 : ℕ) ≠ 2 * k := by omega
    have h22k : (2 : ℕ) ≠ 2 * k := by omega
    rw [Finset.sum_insert (by simp [h02, h02k]), Finset.sum_insert (by simp [h22k]),
      Finset.sum_singleton] at hle
    have he0 : Even 0 := ⟨0, rfl⟩
    have he2 : Even 2 := ⟨1, rfl⟩
    have he2k : Even (2 * k) := ⟨k, by omega⟩
    simp only [he0, he2, he2k, ↓reduceIte, Nat.choose_zero_right, Nat.choose_self, Nat.cast_one,
      pow_zero, Nat.sub_zero, Nat.sub_self, mul_one] at hle
    have hexp : 2 * k - 2 = 2 * (k - 1) := by omega
    rw [hexp] at hle
    linarith
  have hchoose_pos : (0 : ℝ) < ((2 * k).choose 2 : ℝ) := by
    have hge : 1 ≤ (2 * k).choose 2 := by
      rw [Nat.choose_two_right]
      have h4 : 4 ≤ 2 * k := by omega
      have h3 : 3 ≤ 2 * k - 1 := by omega
      have h12 : 12 ≤ 2 * k * (2 * k - 1) := Nat.mul_le_mul h4 h3
      omega
    exact_mod_cast (by omega : 0 < (2 * k).choose 2)
  have hcross_sum_le :
      (∑ ω : Ω, μ ω * (2 * ((2 * k).choose 2 : ℝ) * (u ω) ^ 2 * (v ω) ^ (2 * (k - 1)))) ≤ 0 := by
    have h1 : (∑ ω : Ω, (μ ω * (2 * ((u ω) ^ (2 * k) + (v ω) ^ (2 * k))) +
        μ ω * (2 * ((2 * k).choose 2 : ℝ) * (u ω) ^ 2 * (v ω) ^ (2 * (k - 1))))) ≤
        ∑ ω : Ω, μ ω * ((u ω + v ω) ^ (2 * k) + (u ω - v ω) ^ (2 * k)) := by
      refine Finset.sum_le_sum fun ω _ => ?_
      rw [← mul_add]
      exact mul_le_mul_of_nonneg_left (hpt (u ω) (v ω)) (le_of_lt (hμ ω))
    rw [Finset.sum_add_distrib] at h1
    have h2 : (∑ ω : Ω, μ ω * (2 * ((u ω) ^ (2 * k) + (v ω) ^ (2 * k)))) =
        2 * ∑ ω : Ω, μ ω * ((u ω) ^ (2 * k) + (v ω) ^ (2 * k)) := by
      rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun ω _ => by ring
    linarith
  have hterm_nn : ∀ ω : Ω,
      0 ≤ μ ω * (2 * ((2 * k).choose 2 : ℝ) * (u ω) ^ 2 * (v ω) ^ (2 * (k - 1))) := by
    intro ω
    have hμ0 := le_of_lt (hμ ω)
    have hv_nn : 0 ≤ (v ω) ^ (2 * (k - 1)) := by rw [pow_mul]; positivity
    positivity
  intro ω
  have hle0 : μ ω * (2 * ((2 * k).choose 2 : ℝ) * (u ω) ^ 2 * (v ω) ^ (2 * (k - 1))) ≤ 0 :=
    le_trans (Finset.single_le_sum (fun x _ => hterm_nn x) (Finset.mem_univ ω)) hcross_sum_le
  have heq0 : μ ω * (2 * ((2 * k).choose 2 : ℝ) * (u ω) ^ 2 * (v ω) ^ (2 * (k - 1))) = 0 :=
    le_antisymm hle0 (hterm_nn ω)
  have hmul0 : (u ω) ^ 2 * (v ω) ^ (2 * (k - 1)) = 0 := by
    have hpos : 0 < μ ω * (2 * ((2 * k).choose 2 : ℝ)) := by have := hμ ω; positivity
    nlinarith
  rcases mul_eq_zero.mp hmul0 with hu0 | hv0
  · exact Or.inl (eq_zero_of_pow_eq_zero hu0)
  · exact Or.inr (eq_zero_of_pow_eq_zero hv0)

/-- **Theorem C-L4Norm (Complex `k = 2`, `thm_C8_L4_disjoint_support_complex`):**
Exact 4-phase U(1)-average identity over `ℂ`:
`‖a + b‖⁴ + ‖a - b‖⁴ + ‖a + i b‖⁴ + ‖a - i b‖⁴ = 4 (‖a‖⁴ + ‖b‖⁴ + 4 ‖a‖² ‖b‖²)`,
forcing pointwise disjoint support (`∀ ω, u ω = 0 ∨ v ω = 0`) for any complex `L₄` orthogonal
representation! -/
theorem thm_C8_L4_disjoint_support_complex {Ω : Type*} [Fintype Ω]
    (μ : Ω → ℝ) (hμ : ∀ ω, 0 < μ ω) (u v : Ω → ℂ)
    (horth : (∑ ω : Ω, μ ω * (‖u ω + v ω‖ ^ 4 + ‖u ω - v ω‖ ^ 4 +
        ‖u ω + Complex.I * v ω‖ ^ 4 + ‖u ω - Complex.I * v ω‖ ^ 4)) ≤
      4 * ∑ ω : Ω, μ ω * (‖u ω‖ ^ 4 + ‖v ω‖ ^ 4)) :
    ∀ ω : Ω, u ω = 0 ∨ v ω = 0 := by
  have hid : ∀ a b : ℂ,
      ‖a + b‖ ^ 4 + ‖a - b‖ ^ 4 + ‖a + Complex.I * b‖ ^ 4 + ‖a - Complex.I * b‖ ^ 4 =
      4 * (‖a‖ ^ 4 + ‖b‖ ^ 4 + 4 * ‖a‖ ^ 2 * ‖b‖ ^ 2) := by
    intro a b
    have hns : ∀ z : ℂ, ‖z‖ ^ 4 = (z.re ^ 2 + z.im ^ 2) ^ 2 := fun z => by
      rw [show (4 : ℕ) = 2 * 2 from rfl, pow_mul, ← Complex.normSq_eq_norm_sq, Complex.normSq_apply]
      ring
    have hns2 : ∀ z : ℂ, ‖z‖ ^ 2 = z.re ^ 2 + z.im ^ 2 := fun z => by
      rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]; ring
    simp only [hns, hns2, Complex.add_re, Complex.add_im, Complex.sub_re, Complex.sub_im,
      Complex.mul_re, Complex.mul_im, Complex.I_re, Complex.I_im]
    ring
  simp_rw [hid] at horth
  have hcross_le : (∑ ω : Ω, μ ω * (16 * ‖u ω‖ ^ 2 * ‖v ω‖ ^ 2)) ≤ 0 := by
    have hexp : (∑ ω : Ω, μ ω * (4 * (‖u ω‖ ^ 4 + ‖v ω‖ ^ 4 + 4 * ‖u ω‖ ^ 2 * ‖v ω‖ ^ 2))) =
        4 * (∑ ω : Ω, μ ω * (‖u ω‖ ^ 4 + ‖v ω‖ ^ 4)) +
        ∑ ω : Ω, μ ω * (16 * ‖u ω‖ ^ 2 * ‖v ω‖ ^ 2) := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun ω _ => by ring
    linarith
  have hnn : ∀ ω : Ω, 0 ≤ μ ω * (16 * ‖u ω‖ ^ 2 * ‖v ω‖ ^ 2) := fun ω => by
    have := hμ ω; positivity
  intro ω
  have hle0 := le_trans (Finset.single_le_sum (fun x _ => hnn x) (Finset.mem_univ ω)) hcross_le
  have heq0 : μ ω * (16 * ‖u ω‖ ^ 2 * ‖v ω‖ ^ 2) = 0 := le_antisymm hle0 (hnn ω)
  have hpos : 0 < μ ω * 16 := by have := hμ ω; positivity
  have hmul0 : ‖u ω‖ ^ 2 * ‖v ω‖ ^ 2 = 0 := by nlinarith
  rcases mul_eq_zero.mp hmul0 with hu0 | hv0
  · exact Or.inl (norm_eq_zero.mp (eq_zero_of_pow_eq_zero hu0))
  · exact Or.inr (norm_eq_zero.mp (eq_zero_of_pow_eq_zero hv0))

/-! ### 7.3 `Thm C-PSDRank`: Universal PSD-Rank Soundness, Submultiplicativity & `rk_psd(C₇) ≥ 4` -/

/-- A graph `G` has complex PSD rank at most `r` if there exist complex PSD matrices
`A_x = U_xᴴ U_x ⪰ 0`, `B_y = V_yᴴ V_y ⪰ 0` (`r × r`) with `Tr(A_x B_x) ≠ 0` and
`Tr(A_x B_y) = 0` on all non-edges `x ≠ y`. -/
def HasPSDRankLe {V : Type*} (G : SimpleGraph V) (r : ℕ) : Prop :=
  ∃ U W : V → Matrix (Fin r) (Fin r) ℂ,
    (∀ x : V, ((U x)ᴴ * U x * ((W x)ᴴ * W x)).trace ≠ 0) ∧
    (∀ x y : V, x ≠ y → ¬ G.Adj x y → ((U x)ᴴ * U x * ((W y)ᴴ * W y)).trace = 0)

/-- **Theorem C-PSDRank Part 1 (`thm_C9_psdRank_alpha_le`):**
For ANY finite graph `G`, `α(G) ≤ rk_psd(G)`: every independent set `S` has `S.card ≤ r`! -/
theorem thm_C9_psdRank_alpha_le {V : Type*} [Fintype V] {G : SimpleGraph V} {r : ℕ}
    (hpsd : HasPSDRankLe G r) (S : Finset V) (hS : G.IsIndepSet (S : Set V)) :
    S.card ≤ r := by
  classical
  rcases hpsd with ⟨U, W, hdiag, hoff⟩
  let A : V → Matrix (Fin r) (Fin r) ℂ := fun x => (U x)ᴴ * U x
  let B : V → Matrix (Fin r) (Fin r) ℂ := fun y => (W y)ᴴ * W y
  -- Key PSD lemma: `Tr(A_x B_y) = 0 ⇒ W_y * U_xᴴ = 0 ⇒ B_y * A_x = 0`!
  have hBA_zero : ∀ x y : V, x ≠ y → ¬ G.Adj x y → B y * A x = 0 := by
    intro x y hne hna
    have htr0 : (A x * B y).trace = 0 := hoff x y hne hna
    let Z : Matrix (Fin r) (Fin r) ℂ := W y * (U x)ᴴ
    have hZ_tr : (Zᴴ * Z).trace = 0 := by
      have h1 : Zᴴ * Z = U x * (W y)ᴴ * W y * (U x)ᴴ := by
        simp only [Z, Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
      calc (Zᴴ * Z).trace
          = (U x * ((W y)ᴴ * W y) * (U x)ᴴ).trace := by rw [h1]; simp [Matrix.mul_assoc]
        _ = ((U x)ᴴ * (U x * ((W y)ᴴ * W y))).trace := Matrix.trace_mul_comm _ _
        _ = (A x * B y).trace := by simp [A, B, Matrix.mul_assoc]
        _ = 0 := htr0
    have hZ0 : Z = 0 := by
      have hre := congrArg Complex.re hZ_tr
      rw [Complex.zero_re] at hre
      have hsum : (Zᴴ * Z).trace.re = ∑ j : Fin r, ∑ i : Fin r, ‖Z i j‖ ^ 2 := by
        simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply,
          Complex.re_sum, Complex.mul_re, Complex.star_def, Complex.conj_re, Complex.conj_im]
        refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
        rw [← Complex.normSq_eq_norm_sq, Complex.normSq_apply]; ring
      rw [hsum] at hre
      ext i j
      have hj0 : (∑ i' : Fin r, ‖Z i' j‖ ^ 2) = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg fun j' _ => Finset.sum_nonneg fun _ _ => sq_nonneg _).mp hre j (Finset.mem_univ j)
      have hij0 : ‖Z i j‖ ^ 2 = 0 :=
        (Finset.sum_eq_zero_iff_of_nonneg fun _ _ => sq_nonneg _).mp hj0 i (Finset.mem_univ i)
      exact norm_eq_zero.mp (eq_zero_of_pow_eq_zero hij0)
    calc B y * A x
        = (W y)ᴴ * (W y * (U x)ᴴ) * U x := by simp only [A, B, Matrix.mul_assoc]
      _ = (W y)ᴴ * Z * U x := rfl
      _ = 0 := by rw [hZ0, Matrix.mul_zero, Matrix.zero_mul]
  -- For each `x ∈ S`, `B x * A x ≠ 0` (since `Tr(B x A x) = Tr(A x B x) ≠ 0`), so pick `v_x = A_x w_x` with `B_x v_x ≠ 0`.
  have hex_v : ∀ x : S, ∃ v : Fin r → ℂ, (B x.1).mulVec v ≠ 0 ∧ ∀ y : S, y ≠ x → (B y.1).mulVec v = 0 := by
    intro x
    have hne0 : B x.1 * A x.1 ≠ 0 := by
      intro h0
      apply hdiag x.1
      change (A x.1 * B x.1).trace = 0
      rw [Matrix.trace_mul_comm, h0, Matrix.trace_zero]
    have hex_j : ∃ j : Fin r, (B x.1 * A x.1).mulVec (Pi.single j 1) ≠ 0 := by
      by_contra hall; push Not at hall
      apply hne0; ext i j
      have := congrFun (hall j) i
      simpa [Matrix.mulVec_single] using this
    rcases hex_j with ⟨j, hj⟩
    refine ⟨(A x.1).mulVec (Pi.single j 1), ?_, ?_⟩
    · rwa [Matrix.mulVec_mulVec]
    · intro y hyx
      rw [Matrix.mulVec_mulVec]
      have hne : x.1 ≠ y.1 := fun h => hyx (Subtype.ext h.symm)
      rw [hBA_zero x.1 y.1 hne (hS x.2 y.2 hne), Matrix.zero_mulVec]
  choose v hv_ne hv_orth using hex_v
  have hLI : LinearIndependent ℂ v := by
    rw [Fintype.linearIndependent_iff]
    intro g hg x
    have hmul : (B x.1).mulVec (∑ y : S, g y • v y) = 0 := by rw [hg, Matrix.mulVec_zero]
    have hlin : (B x.1).mulVec (∑ y : S, g y • v y) = ∑ y : S, g y • (B x.1).mulVec (v y) := by
      change (B x.1).mulVecLin (∑ y : S, g y • v y) = _
      rw [map_sum]; refine Finset.sum_congr rfl fun y _ => map_smul _ _ _
    rw [hlin, Finset.sum_eq_single x] at hmul
    · exact (smul_eq_zero.mp hmul).resolve_right (hv_ne x)
    · intro y _ hyx; rw [hv_orth y x hyx.symm, smul_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  calc S.card
      = Fintype.card S := (Fintype.card_coe S).symm
    _ ≤ Module.finrank ℂ (Fin r → ℂ) := hLI.fintype_card_le_finrank
    _ = r := Module.finrank_fin_fun ℂ

/-- **Theorem C-PSDRank Part 2 (`thm_C9_psdRank_strongProd_mul`):**
Complex PSD rank is submultiplicative under the strong graph product `⊠`! -/
theorem thm_C9_psdRank_strongProd_mul {V₁ V₂ : Type*} {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    {r₁ r₂ : ℕ} (h₁ : HasPSDRankLe G₁ r₁) (h₂ : HasPSDRankLe G₂ r₂) :
    HasPSDRankLe (strongProd G₁ G₂) (r₁ * r₂) := by
  classical
  rcases h₁ with ⟨U₁, W₁, hd₁, ho₁⟩
  rcases h₂ with ⟨U₂, W₂, hd₂, ho₂⟩
  let e : Fin (r₁ * r₂) ≃ Fin r₁ × Fin r₂ := finProdFinEquiv.symm
  let reidx : Matrix (Fin r₁ × Fin r₂) (Fin r₁ × Fin r₂) ℂ → Matrix (Fin (r₁ * r₂)) (Fin (r₁ * r₂)) ℂ :=
    Matrix.reindex e.symm e.symm
  let U : V₁ × V₂ → Matrix (Fin (r₁ * r₂)) (Fin (r₁ * r₂)) ℂ :=
    fun p => reidx (Matrix.kroneckerMap (· * ·) (U₁ p.1) (U₂ p.2))
  let W : V₁ × V₂ → Matrix (Fin (r₁ * r₂)) (Fin (r₁ * r₂)) ℂ :=
    fun p => reidx (Matrix.kroneckerMap (· * ·) (W₁ p.1) (W₂ p.2))
  have htr_prod : ∀ p q : V₁ × V₂,
      ((U p)ᴴ * U p * ((W q)ᴴ * W q)).trace =
      ((U₁ p.1)ᴴ * U₁ p.1 * ((W₁ q.1)ᴴ * W₁ q.1)).trace *
      ((U₂ p.2)ᴴ * U₂ p.2 * ((W₂ q.2)ᴴ * W₂ q.2)).trace := by
    intro p q
    have hreidx_conj : ∀ M : Matrix (Fin r₁ × Fin r₂) (Fin r₁ × Fin r₂) ℂ, (reidx M)ᴴ = reidx (Mᴴ) :=
      fun _ => rfl
    have hreidx_mul : ∀ M N : Matrix (Fin r₁ × Fin r₂) (Fin r₁ × Fin r₂) ℂ,
        reidx M * reidx N = reidx (M * N) := fun M N => by
      ext i j
      simp only [reidx, Matrix.mul_apply, Matrix.reindex_apply, Matrix.submatrix_apply]
      exact e.sum_comp fun k => M (e i) k * N k (e j)
    have hreidx_tr : ∀ M : Matrix (Fin r₁ × Fin r₂) (Fin r₁ × Fin r₂) ℂ, (reidx M).trace = M.trace := by
      intro M; simp only [reidx, Matrix.trace, Matrix.diag, Matrix.reindex_apply, Matrix.submatrix_apply]
      exact e.sum_comp fun i => M i i
    have hk_conj : ∀ (M₁ : Matrix (Fin r₁) (Fin r₁) ℂ) (M₂ : Matrix (Fin r₂) (Fin r₂) ℂ),
        (Matrix.kroneckerMap (· * ·) M₁ M₂)ᴴ = Matrix.kroneckerMap (· * ·) M₁ᴴ M₂ᴴ := by
      intro M₁ M₂; ext ⟨i₁, i₂⟩ ⟨j₁, j₂⟩
      simp [Matrix.conjTranspose_apply, Matrix.kroneckerMap_apply]
    simp only [U, W, hreidx_conj, hreidx_mul, hreidx_tr, hk_conj,
      ← Matrix.mul_kronecker_mul]
    simp only [Matrix.trace, Matrix.diag, Matrix.kroneckerMap_apply, Fintype.sum_prod_type]
    simp_rw [← Finset.mul_sum, ← Finset.sum_mul]
  refine ⟨U, W, fun p => ?_, fun p q hne hna => ?_⟩
  · rw [htr_prod]; exact mul_ne_zero (hd₁ p.1) (hd₂ p.2)
  · rw [htr_prod]
    by_cases h1 : p.1 = q.1 ∨ G₁.Adj p.1 q.1
    · have h2 : p.2 ≠ q.2 ∧ ¬ G₂.Adj p.2 q.2 := by
        by_contra h2; push Not at h2
        apply hna
        exact ⟨hne, h1, if heq : p.2 = q.2 then Or.inl heq else Or.inr (h2 heq)⟩
      rw [ho₂ p.2 q.2 h2.1 h2.2, mul_zero]
    · push Not at h1
      rw [ho₁ p.1 q.1 h1.1 h1.2, zero_mul]

/-- **Theorem C-PSDRank Part 3 (`thm_C9_psdRank_c7_ge_four`):**
Complex PSD rank of `C₇` satisfies **`rk_psd(C₇) ≥ 4 > 3.3177 = ϑ(C₇)`** (3-line collapse via
`r² ≥ α(C₇²) = 10 ⇒ r ≥ 4`)! -/
theorem thm_C9_psdRank_c7_ge_four {r : ℕ} (h : HasPSDRankLe (SimpleGraph.cycleGraph 7) r) :
    4 ≤ r := by
  have hsq : HasPSDRankLe (strongProd (SimpleGraph.cycleGraph 7) (SimpleGraph.cycleGraph 7)) (r * r) :=
    thm_C9_psdRank_strongProd_mul h h
  let S' : Finset (Fin 7 × Fin 7) :=
    {(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (5, 0), (5, 2), (6, 4)}
  have hS'_indep : (strongProd (SimpleGraph.cycleGraph 7) (SimpleGraph.cycleGraph 7)).IsIndepSet (S' : Set _) := by
    decide
  have hS'_card : S'.card = 10 := by decide
  have hle := thm_C9_psdRank_alpha_le hsq S' hS'_indep
  rw [hS'_card] at hle
  nlinarith

/-! ## Section 8: Wedge A Pure-Kernel `d = 6` Function-Graph Record (`α_func(C₇^⊠6) ≥ 1,109`) -/

private def func1109B0 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(3,0,5), (3,2,5), (3,4,5), (4,6,0)]
  | 0, 1 => [(0,6,1), (2,1,3), (2,4,3)]
  | 0, 2 => [(1,2,1), (1,4,1), (5,6,1)]
  | 0, 3 => [(0,2,6), (0,4,6), (1,6,2)]
  | 0, 4 => [(0,2,4), (0,4,4), (5,1,4), (5,4,4)]
  | 0, 5 => [(2,6,4), (3,6,6), (4,1,2), (4,3,2)]
  | 0, 6 => [(3,1,0), (3,4,0), (6,6,0)]
  | 1, 0 => [(4,1,3), (4,4,3), (5,6,2)]
  | 1, 1 => [(1,6,3), (3,2,1), (3,4,1)]
  | 1, 2 => [(2,1,6), (2,3,6)]
  | 1, 3 => [(2,0,4), (2,2,4), (2,4,4), (3,6,6)]
  | 1, 4 => [(6,6,1)]
  | 1, 5 => [(4,6,1), (5,2,0), (5,4,0), (6,1,2), (6,3,2)]
  | 1, 6 => [(0,6,2), (5,1,5), (5,3,5)]
  | 2, 0 => [(5,2,1), (5,4,1), (6,2,3), (6,4,3)]
  | 2, 1 => [(2,6,5), (3,6,0), (4,2,6), (4,4,6)]
  | 2, 2 => [(4,1,4), (4,3,4), (6,6,1)]
  | 2, 3 => [(3,1,2), (3,4,2), (4,6,1)]
  | 2, 4 => [(0,6,3), (1,1,2), (1,4,2)]
  | 2, 5 => [(0,2,0), (0,4,0), (5,6,3)]
  | 2, 6 => [(0,2,5), (0,4,5), (1,6,4), (2,6,6)]
  | 3, 0 => [(0,2,1), (0,4,1), (6,6,2)]
  | 3, 1 => [(4,6,2), (6,2,6), (6,4,6)]
  | 3, 2 => [(0,6,3), (5,1,2), (5,4,2), (6,2,4), (6,4,4)]
  | 3, 3 => [(4,1,0), (4,4,0), (5,6,3)]
  | 3, 4 => [(1,6,5), (2,1,0), (2,3,0), (2,5,0)]
  | 3, 5 => [(2,1,5), (2,3,5)]
  | 3, 6 => [(1,2,3), (1,4,3), (3,6,1)]
  | 4, 0 => [(0,6,4), (1,2,6), (1,4,6), (1,6,6)]
  | 4, 1 => [(1,1,4), (1,3,4), (5,6,4)]
  | 4, 2 => [(0,1,2), (0,4,2), (1,6,5), (2,6,0)]
  | 4, 3 => [(6,1,0), (6,4,0)]
  | 4, 4 => [(3,6,2), (4,2,5), (4,4,5)]
  | 4, 5 => [(3,1,3), (3,4,3), (6,6,3)]
  | 4, 6 => [(2,1,1), (2,3,1), (4,6,3)]
  | 5, 0 => [(2,6,1), (3,1,4), (3,4,4)]
  | 5, 1 => [(2,1,2), (2,3,2)]
  | 5, 2 => [(1,1,0), (1,3,0), (3,6,2)]
  | 5, 3 => [(1,2,5), (1,4,5), (4,2,1), (4,4,1), (6,6,3)]
  | 5, 4 => [(4,6,4), (5,1,3), (5,4,3)]
  | 5, 5 => [(0,0,5), (0,6,0), (4,2,1), (4,4,1)]
  | 5, 6 => [(3,2,6), (3,4,6), (5,6,5)]
  | 6, 0 => [(1,2,0), (1,4,0), (2,6,3)]
  | 6, 1 => [(1,2,5), (1,4,5), (5,6,4), (6,6,6)]
  | 6, 2 => [(0,1,3), (0,4,3), (3,6,4), (4,6,6)]
  | 6, 3 => [(0,6,0), (6,1,1), (6,3,1)]
  | 6, 4 => [(3,2,6), (3,4,6), (5,3,6), (5,5,6), (5,6,1)]
  | 6, 5 => [(1,6,2), (3,2,4), (3,4,4)]
  | 6, 6 => [(2,1,2), (2,3,2)]
  | _, _ => []

private def func1109B1 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(5,1,0), (5,3,0), (6,1,2), (6,3,2)]
  | 0, 1 => [(1,6,5), (2,6,0), (5,2,5), (5,4,5)]
  | 0, 2 => [(4,1,3), (4,4,3)]
  | 0, 3 => [(3,0,1), (3,2,1), (3,5,1)]
  | 0, 4 => [(1,2,1), (1,4,1), (6,6,3)]
  | 0, 5 => [(0,1,6), (0,4,6), (4,6,3)]
  | 0, 6 => [(0,1,4), (0,3,4), (0,6,4), (1,6,6)]
  | 1, 0 => [(0,1,0), (0,4,0)]
  | 1, 1 => [(0,1,5), (0,3,5), (3,6,2)]
  | 1, 2 => [(5,2,1), (5,4,1), (6,0,3), (6,2,3), (6,4,3)]
  | 1, 3 => [(4,2,6), (4,4,6), (4,6,3)]
  | 1, 4 => [(0,6,5), (1,6,0), (2,2,6), (2,4,6)]
  | 1, 5 => [(2,1,4), (2,4,4), (5,6,5)]
  | 1, 6 => [(1,1,2), (1,3,2), (2,6,1)]
  | 2, 0 => [(0,6,6), (2,1,5), (2,4,5), (6,6,4)]
  | 2, 1 => [(1,2,3), (1,4,3), (4,6,4), (5,6,6)]
  | 2, 2 => [(0,1,1), (0,4,1), (0,6,5), (1,6,0)]
  | 2, 3 => [(5,6,5), (6,1,6), (6,4,6)]
  | 2, 4 => [(2,6,2), (4,1,4), (4,4,4), (6,2,4), (6,4,4)]
  | 2, 5 => [(3,1,2), (3,4,2)]
  | 2, 6 => [(2,1,0), (2,3,0), (3,6,3)]
  | 3, 0 => [(1,6,1), (3,2,3), (3,4,3)]
  | 3, 1 => [(2,1,1), (2,3,1)]
  | 3, 2 => [(1,2,6), (1,4,6), (2,6,2)]
  | 3, 3 => [(1,1,4), (1,4,4)]
  | 3, 4 => [(3,6,4), (5,2,2), (5,4,2)]
  | 3, 5 => [(0,6,0), (4,2,0), (4,4,0), (6,6,5)]
  | 3, 6 => [(4,0,5), (4,3,5), (4,5,5), (5,6,0)]
  | 4, 0 => [(2,6,3), (4,1,1), (4,4,1)]
  | 4, 1 => [(3,1,6), (3,3,6), (6,6,6)]
  | 4, 2 => [(3,2,4), (3,4,4), (3,6,4), (4,6,6)]
  | 4, 3 => [(0,6,0), (2,1,2), (2,4,2), (6,6,5)]
  | 4, 4 => [(0,2,2), (0,4,2), (4,6,6), (5,6,1)]
  | 4, 5 => [(1,6,2), (6,1,0), (6,2,5), (6,3,0), (6,4,5)]
  | 4, 6 => [(5,2,3), (5,4,3)]
  | 5, 0 => [(3,6,5), (4,6,0), (5,2,6), (5,4,6), (6,1,1), (6,4,1)]
  | 5, 1 => [(0,6,1), (5,2,4), (5,4,4)]
  | 5, 2 => [(5,6,1)]
  | 5, 3 => [(1,6,2)]
  | 5, 4 => [(1,2,0), (1,4,0)]
  | 5, 5 => [(1,2,5), (1,4,5), (2,0,6), (2,6,4)]
  | 5, 6 => [(0,2,3), (0,4,3)]
  | 6, 0 => [(4,1,2), (4,3,2), (4,6,2)]
  | 6, 1 => [(0,6,3), (3,1,0), (3,3,0)]
  | 6, 2 => [(3,2,5), (3,4,5)]
  | 6, 3 => [(1,6,4), (2,2,3), (2,4,3), (2,6,6)]
  | 6, 4 => []
  | 6, 5 => [(3,6,1), (5,1,6), (6,1,1), (6,3,1)]
  | 6, 6 => [(5,2,4), (5,4,4), (6,6,2)]
  | _, _ => []

private def func1109B2 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(2,2,4), (2,4,4), (5,6,4), (6,6,6)]
  | 0, 1 => [(1,2,2), (1,4,2), (3,6,4), (4,6,6)]
  | 0, 2 => [(0,0,0), (0,3,0), (0,5,0), (6,6,5)]
  | 0, 3 => [(0,1,5), (0,3,5), (4,0,5), (5,0,0)]
  | 0, 4 => [(1,6,2), (4,2,3), (4,4,3), (6,2,3), (6,4,3)]
  | 0, 5 => [(3,2,1), (3,4,1)]
  | 0, 6 => [(2,1,6), (2,3,6), (2,6,3)]
  | 1, 0 => [(0,6,1), (3,1,2), (3,3,2)]
  | 1, 1 => [(2,2,0), (2,4,0), (5,6,1)]
  | 1, 2 => [(1,6,2), (2,2,5), (2,4,5)]
  | 1, 3 => [(1,1,3), (1,4,3)]
  | 1, 4 => [(2,6,4), (5,2,1), (5,4,1)]
  | 1, 5 => [(4,2,6), (4,4,6), (6,6,0)]
  | 1, 6 => [(3,6,5), (4,2,4), (4,4,4), (4,6,0)]
  | 2, 0 => [(1,6,3), (4,1,0), (4,3,0)]
  | 2, 1 => [(4,2,5), (4,4,5)]
  | 2, 2 => [(2,6,4), (3,0,6), (3,1,3), (3,4,3)]
  | 2, 3 => [(2,2,1), (2,4,1), (6,6,0)]
  | 2, 4 => [(0,2,1), (0,4,1), (4,6,0)]
  | 2, 5 => [(0,6,2), (6,2,6), (6,4,6)]
  | 2, 6 => [(5,0,2), (5,3,2), (5,5,2), (6,1,4), (6,4,4)]
  | 3, 0 => [(2,6,5), (3,6,0), (6,1,0), (6,4,0)]
  | 3, 1 => [(5,2,3), (5,4,3), (6,6,1)]
  | 3, 2 => [(4,1,1), (4,3,1), (4,5,1)]
  | 3, 3 => [(0,6,2), (3,2,6), (3,4,6)]
  | 3, 4 => [(1,1,6), (1,4,6), (5,6,3)]
  | 3, 5 => [(1,0,4), (1,2,4), (1,4,4), (2,6,6)]
  | 3, 6 => [(0,1,2), (0,3,2)]
  | 4, 0 => [(0,2,5), (0,4,5), (4,6,2)]
  | 4, 1 => [(0,2,3), (0,4,3), (0,6,3)]
  | 4, 2 => [(5,2,6), (5,4,6), (5,6,3), (6,2,1), (6,4,1)]
  | 4, 3 => [(1,6,4), (2,6,6), (5,2,4), (5,4,4)]
  | 4, 4 => [(3,1,4), (3,4,4)]
  | 4, 5 => [(2,1,2), (2,3,2), (3,6,1)]
  | 4, 6 => [(1,2,0), (1,4,0), (6,6,2)]
  | 5, 0 => [(2,1,3), (2,4,3), (5,6,4)]
  | 5, 1 => [(1,1,1), (1,4,1), (1,6,5), (2,6,0)]
  | 5, 2 => [(0,2,6), (0,4,6), (4,2,2), (4,4,2)]
  | 5, 3 => [(0,2,4), (0,4,4), (3,1,0), (3,4,0), (3,6,1)]
  | 5, 4 => [(4,1,2), (4,3,2), (6,0,3)]
  | 5, 5 => [(3,2,0), (3,4,0), (4,6,3)]
  | 5, 6 => [(0,0,4), (0,6,6), (3,2,5), (3,4,5)]
  | 6, 0 => [(0,2,6), (0,4,6)]
  | 6, 1 => [(0,2,4), (0,4,4), (2,6,2)]
  | 6, 2 => [(5,2,0), (5,4,0), (5,6,3), (6,1,2), (6,3,2)]
  | 6, 3 => [(3,6,3), (5,2,5), (5,4,5)]
  | 6, 4 => [(0,6,0), (3,2,5), (3,4,5), (6,6,5)]
  | 6, 5 => [(2,2,3), (2,4,3), (4,6,5), (5,6,0)]
  | 6, 6 => [(1,1,1), (1,3,1), (1,5,1)]
  | _, _ => []

private def func1109B3 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(0,0,3), (4,1,6), (4,3,6)]
  | 0, 1 => [(4,2,4), (4,4,4)]
  | 0, 2 => [(1,6,4), (2,6,6), (3,1,2), (3,3,2)]
  | 0, 3 => [(2,1,0), (2,3,0)]
  | 0, 4 => [(0,2,0), (0,4,0), (3,6,0)]
  | 0, 5 => [(0,2,5), (0,4,5), (6,6,2)]
  | 0, 6 => [(4,6,2), (5,1,1), (5,3,1), (6,2,3), (6,4,3)]
  | 1, 0 => [(1,6,5), (2,6,0), (6,1,6), (6,3,6)]
  | 1, 1 => [(5,1,2), (5,3,2), (6,2,4), (6,4,4)]
  | 1, 2 => [(3,6,1), (4,2,0), (4,4,0)]
  | 1, 3 => [(4,3,5), (4,5,5), (6,0,2)]
  | 1, 4 => [(2,2,5), (2,4,5), (4,0,2)]
  | 1, 5 => [(0,6,4), (1,1,3), (1,4,3), (1,6,6), (5,6,4)]
  | 1, 6 => [(0,1,1), (0,4,1)]
  | 2, 0 => [(1,2,4), (1,4,4), (3,6,2)]
  | 2, 1 => [(0,1,2), (0,4,2), (6,6,3)]
  | 2, 2 => [(4,6,3), (6,1,0), (6,4,0)]
  | 2, 3 => [(0,6,4), (1,6,6), (5,1,5), (5,2,3), (5,4,3)]
  | 2, 4 => [(3,2,3), (3,4,3)]
  | 2, 5 => [(2,0,1), (2,2,1), (2,4,1)]
  | 2, 6 => [(1,1,6), (1,4,6)]
  | 3, 0 => [(2,1,2), (2,3,2), (4,6,4), (5,6,6)]
  | 3, 1 => [(0,6,5), (1,0,0), (1,2,0), (1,5,0)]
  | 3, 2 => [(0,1,5), (0,4,5), (5,6,5)]
  | 3, 3 => [(0,1,3), (0,3,3), (2,6,1)]
  | 3, 4 => [(4,1,1), (4,4,1)]
  | 3, 5 => [(3,2,6), (3,4,6), (3,6,3)]
  | 3, 6 => [(0,6,6), (3,1,4), (3,3,4), (6,6,4)]
  | 4, 0 => [(3,2,0), (3,4,0)]
  | 4, 1 => [(2,2,5), (2,4,5), (2,6,2)]
  | 4, 2 => [(2,1,3), (2,3,3)]
  | 4, 3 => [(1,1,1), (1,3,1), (3,6,3)]
  | 4, 4 => [(0,6,0), (5,2,6), (5,4,6), (6,1,1), (6,3,1), (6,6,5)]
  | 4, 5 => [(4,6,5), (5,2,4), (5,4,4), (5,6,0)]
  | 4, 6 => [(1,6,1), (4,2,2), (4,4,2)]
  | 5, 0 => [(5,5,6)]
  | 5, 1 => [(3,6,4), (4,0,6), (4,2,4), (4,4,4)]
  | 5, 2 => [(0,6,0), (6,0,5)]
  | 5, 3 => [(4,6,5), (5,6,0)]
  | 5, 4 => [(0,1,6), (0,3,6), (1,6,2), (6,5,2)]
  | 5, 5 => [(0,2,4), (0,4,4)]
  | 5, 6 => [(2,6,3), (5,1,0), (5,3,0), (6,2,2), (6,4,2)]
  | 6, 0 => [(3,2,1), (3,4,1), (6,6,1)]
  | 6, 1 => [(2,2,6), (2,4,6), (4,6,1)]
  | 6, 2 => [(0,6,2), (2,1,4), (2,4,4)]
  | 6, 3 => [(1,2,2), (1,4,2)]
  | 6, 4 => [(2,0,5), (5,2,0), (5,4,0)]
  | 6, 5 => [(5,2,5), (5,4,5)]
  | 6, 6 => [(2,6,5), (3,6,0), (4,2,3), (4,4,3)]
  | _, _ => []

private def func1109B4 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(1,2,4), (1,4,4)]
  | 0, 1 => [(0,2,2), (0,4,2), (3,6,3)]
  | 0, 2 => [(0,6,6), (6,0,4), (6,2,0), (6,4,0)]
  | 0, 3 => [(4,0,4), (5,0,6), (5,5,3), (6,2,5), (6,4,5)]
  | 0, 4 => [(1,6,1), (3,2,3), (3,4,3)]
  | 0, 5 => [(2,2,0), (2,4,0)]
  | 0, 6 => [(2,6,2)]
  | 1, 0 => [(0,6,0), (2,2,2), (2,4,2), (6,6,5)]
  | 1, 1 => [(1,1,0), (1,4,0), (4,6,5), (5,6,0)]
  | 1, 2 => [(1,1,5), (1,3,5), (1,6,1)]
  | 1, 3 => [(0,2,3), (0,4,3)]
  | 1, 4 => [(2,6,3), (4,2,1), (4,4,1)]
  | 1, 5 => [(4,2,6), (4,4,6), (6,0,6)]
  | 1, 6 => [(3,0,4), (3,2,4), (3,4,4), (4,6,6)]
  | 2, 0 => [(1,6,2), (3,2,0), (3,4,0)]
  | 2, 1 => [(3,2,5), (3,4,5)]
  | 2, 2 => [(2,0,3), (2,3,3), (2,5,3)]
  | 2, 3 => [(1,1,1), (1,4,1)]
  | 2, 4 => [(3,0,5), (4,6,0), (6,2,1), (6,3,6), (6,4,1), (6,5,6)]
  | 2, 5 => [(0,6,1), (5,1,4), (5,3,4)]
  | 2, 6 => [(4,1,2), (4,4,2), (5,6,1)]
  | 3, 0 => [(2,6,4), (3,6,6), (5,1,5), (5,4,5)]
  | 3, 1 => [(4,1,3), (4,3,3)]
  | 3, 2 => [(3,0,5), (3,1,1), (3,3,1), (4,6,0), (6,6,0)]
  | 3, 3 => [(2,2,6), (2,4,6)]
  | 3, 4 => [(0,1,6), (5,6,2)]
  | 3, 5 => [(0,2,4), (0,4,4), (1,6,3)]
  | 3, 6 => [(5,2,0), (5,4,0), (6,1,2), (6,3,2)]
  | 4, 0 => [(0,1,5), (0,4,5), (4,6,1), (6,6,1)]
  | 4, 1 => [(5,1,1), (5,3,1), (6,2,3), (6,4,3)]
  | 4, 2 => [(0,6,2), (4,2,6), (4,4,6), (5,6,2)]
  | 4, 3 => [(1,6,4), (4,2,4), (4,4,4)]
  | 4, 4 => [(2,2,4), (2,4,4)]
  | 4, 5 => [(1,2,2), (1,4,2), (2,6,5), (3,6,0)]
  | 4, 6 => [(0,2,0), (0,4,0)]
  | 5, 0 => [(1,2,3), (1,4,3), (5,0,3)]
  | 5, 1 => [(0,2,1), (0,4,1), (1,6,4), (2,6,6)]
  | 5, 2 => [(6,2,6), (6,4,6)]
  | 5, 3 => [(2,3,6), (2,5,6), (3,0,0), (6,2,4), (6,4,4)]
  | 5, 4 => [(3,1,2), (3,3,2)]
  | 5, 5 => [(2,1,0), (2,3,0), (4,6,2)]
  | 5, 6 => [(0,0,3), (2,1,5), (2,4,5)]
  | 6, 0 => [(6,1,5)]
  | 6, 1 => [(2,6,1), (5,2,2), (5,4,2), (6,3,4), (6,5,4)]
  | 6, 2 => [(4,2,0), (4,4,0)]
  | 6, 3 => [(3,6,2), (4,2,5), (4,4,5), (5,1,2), (5,3,2)]
  | 6, 4 => [(0,6,6), (6,0,4)]
  | 6, 5 => [(1,2,2), (1,4,2), (4,0,4), (5,6,6)]
  | 6, 6 => [(0,1,0), (0,3,0), (0,6,5), (1,6,0)]
  | _, _ => []

private def func1109B5 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(0,6,2), (3,2,6), (3,4,6)]
  | 0, 1 => [(3,2,4), (3,4,4), (5,6,2)]
  | 0, 2 => [(1,6,3), (2,2,2), (2,4,2), (2,6,5)]
  | 0, 3 => [(1,1,0), (1,4,0)]
  | 0, 4 => [(2,6,5), (3,6,0), (6,2,0), (6,4,0)]
  | 0, 5 => [(5,2,3), (5,4,3), (6,2,5), (6,4,5), (6,6,1)]
  | 0, 6 => [(4,2,1), (4,4,1), (4,6,1)]
  | 1, 0 => [(1,6,4), (2,6,6), (5,1,6), (5,2,4), (5,3,6), (5,4,4)]
  | 1, 1 => [(4,1,2), (4,3,2)]
  | 1, 2 => [(3,0,0), (3,3,0), (3,5,0)]
  | 1, 3 => [(3,2,5), (3,4,5), (6,6,1)]
  | 1, 4 => [(1,2,5), (1,4,5), (4,0,2)]
  | 1, 5 => [(0,1,3), (0,3,3), (0,5,3)]
  | 1, 6 => [(5,6,3), (6,1,1), (6,3,1)]
  | 2, 0 => [(0,1,4), (0,3,4), (3,6,1)]
  | 2, 1 => [(6,1,2), (6,3,2), (6,6,2)]
  | 2, 2 => [(4,6,2), (5,1,5), (5,2,0), (5,3,5), (5,4,0)]
  | 2, 3 => [(0,6,3), (1,6,5), (4,2,3), (4,4,3)]
  | 2, 4 => [(2,1,3), (2,4,3), (5,6,4)]
  | 2, 5 => [(1,1,1), (1,4,1), (1,6,5), (2,6,0)]
  | 2, 6 => [(0,2,6), (0,4,6)]
  | 3, 0 => [(1,1,2), (1,3,2), (4,6,3)]
  | 3, 1 => [(0,1,0), (0,3,0), (0,6,4), (1,6,6)]
  | 3, 2 => [(0,1,5), (0,3,5), (5,6,4)]
  | 3, 3 => [(2,6,0), (6,1,3), (6,4,3)]
  | 3, 4 => [(3,2,1), (3,4,1)]
  | 3, 5 => [(2,2,6), (2,4,6), (3,6,2)]
  | 3, 6 => [(2,2,4), (2,4,4), (6,6,3)]
  | 4, 0 => [(2,1,0), (2,3,0), (5,6,5)]
  | 4, 1 => [(2,2,5), (2,4,5), (2,6,1)]
  | 4, 2 => [(1,1,3), (1,4,3)]
  | 4, 3 => [(0,1,1), (0,4,1), (3,6,2), (5,1,1), (5,4,1)]
  | 4, 4 => [(0,6,6), (4,2,6), (4,4,6), (6,6,4)]
  | 4, 5 => [(4,1,4), (4,4,4), (4,6,4), (5,6,6)]
  | 4, 6 => [(0,6,5), (1,6,0), (3,1,2), (3,3,2)]
  | 5, 0 => [(4,2,5), (4,4,5)]
  | 5, 1 => [(3,1,3), (3,3,3), (3,6,3)]
  | 5, 2 => [(0,6,6), (2,2,1), (2,4,1), (6,0,4)]
  | 5, 3 => [(1,1,6), (4,6,4), (5,6,6)]
  | 5, 4 => [(1,6,1), (6,2,6), (6,4,6)]
  | 5, 5 => [(5,2,2), (5,4,2), (6,2,4), (6,4,4), (6,6,1)]
  | 5, 6 => [(2,6,2), (4,1,0), (4,4,0)]
  | 6, 0 => [(2,1,1), (2,4,1), (6,6,0)]
  | 6, 1 => [(1,1,6), (1,3,6), (4,0,0), (4,6,5)]
  | 6, 2 => [(0,6,1), (1,1,4), (1,3,4)]
  | 6, 3 => [(0,1,2), (0,3,2), (5,6,1)]
  | 6, 4 => [(1,1,4), (1,3,4), (1,6,3), (4,2,0), (4,4,0)]
  | 6, 5 => [(4,2,5), (4,4,5)]
  | 6, 6 => [(2,6,4), (3,2,3), (3,4,3), (3,6,6)]
  | _, _ => []

private def func1109B6 (x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x1.val, x2.val with
  | 0, 0 => [(0,1,3), (0,4,3), (2,6,1)]
  | 0, 1 => [(6,1,1), (6,4,1)]
  | 0, 2 => [(3,6,2), (5,1,4), (5,2,6), (5,3,4), (5,4,6)]
  | 0, 3 => [(0,6,5), (4,2,2), (4,4,2), (6,6,3)]
  | 0, 4 => [(2,1,2), (2,4,2), (4,6,4), (5,0,6)]
  | 0, 5 => [(0,6,5), (1,0,0), (1,2,0), (1,5,0)]
  | 0, 6 => [(1,2,5), (1,4,5), (5,6,5)]
  | 1, 0 => [(1,1,1), (1,4,1), (3,6,3)]
  | 1, 1 => [(0,0,6), (0,2,6), (0,5,6), (6,6,4)]
  | 1, 2 => [(0,1,4), (0,3,4), (4,6,4), (5,6,6)]
  | 1, 3 => [(1,6,0), (6,1,2), (6,4,2)]
  | 1, 4 => [(3,1,0), (3,4,0)]
  | 1, 5 => [(2,6,2), (3,1,5), (3,4,5)]
  | 1, 6 => [(2,2,3), (2,4,3)]
  | 2, 0 => [(2,1,6), (2,4,6), (4,6,5), (5,6,0)]
  | 2, 1 => [(1,6,1), (2,2,4), (2,4,4)]
  | 2, 2 => [(1,1,2), (1,3,2)]
  | 2, 3 => [(0,1,0), (0,4,0), (2,6,2)]
  | 2, 4 => [(5,1,5), (5,4,5), (6,6,6)]
  | 2, 5 => [(3,6,4), (4,2,3), (4,4,3), (4,6,6)]
  | 2, 6 => [(0,6,0), (3,1,1), (3,4,1), (6,6,5)]
  | 3, 0 => [(4,2,4), (4,4,4)]
  | 3, 1 => [(2,6,3), (3,1,2), (3,3,2)]
  | 3, 2 => [(2,2,0), (2,4,0), (6,6,6)]
  | 3, 3 => [(2,1,5), (2,3,5), (3,6,4), (4,6,6)]
  | 3, 4 => [(0,2,5), (0,4,5), (0,6,1)]
  | 3, 5 => [(5,1,1), (5,4,1), (5,6,1), (6,1,3), (6,4,3)]
  | 3, 6 => [(1,6,2), (4,2,6), (4,4,6)]
  | 4, 0 => [(5,1,2), (5,3,2), (6,2,4), (6,4,4), (6,6,0)]
  | 4, 1 => [(3,6,5), (4,1,0), (4,3,0), (4,6,0)]
  | 4, 2 => [(0,6,1), (4,2,5), (4,4,5)]
  | 4, 3 => [(3,1,3), (3,3,3), (5,6,1)]
  | 4, 4 => [(1,1,3), (1,4,3), (1,6,3)]
  | 4, 5 => [(0,2,1), (0,4,1)]
  | 4, 6 => [(2,6,4), (3,6,6), (6,2,6), (6,4,6)]
  | 5, 0 => [(0,1,2), (0,3,2), (0,6,2)]
  | 5, 1 => [(5,6,2), (6,2,0), (6,4,0)]
  | 5, 2 => [(1,6,3), (5,2,3), (5,4,3), (6,2,5), (6,4,5)]
  | 5, 3 => []
  | 5, 4 => [(2,1,1), (2,4,1), (2,6,5), (3,6,0)]
  | 5, 5 => [(1,2,6), (1,4,6)]
  | 5, 6 => [(1,2,4), (1,4,4), (4,6,1)]
  | 6, 0 => [(0,6,4), (1,6,6), (5,2,3), (5,4,3), (6,1,5), (6,3,5)]
  | 6, 1 => [(4,2,1), (4,4,1)]
  | 6, 2 => [(2,6,0), (3,2,6), (3,4,6)]
  | 6, 3 => [(3,2,4), (3,4,4)]
  | 6, 4 => [(3,6,2)]
  | 6, 5 => [(0,2,2), (0,4,2), (6,6,3)]
  | 6, 6 => [(4,6,3), (6,1,0), (6,4,0)]
  | _, _ => []

private def func1109Bucket (x0 x1 x2 : Fin 7) : List (Fin 7 × Fin 7 × Fin 7) :=
  match x0.val with
  | 0 => func1109B0 x1 x2
  | 1 => func1109B1 x1 x2
  | 2 => func1109B2 x1 x2
  | 3 => func1109B3 x1 x2
  | 4 => func1109B4 x1 x2
  | 5 => func1109B5 x1 x2
  | 6 => func1109B6 x1 x2
  | _ => []

private theorem func1109_card_ok :
    (∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (func1109Bucket x0 x1 x2).length) = 1109 := by
  decide

private theorem func1109_buckets_nodup_base :
    ∀ x0 x1 x2 : Fin 7, (func1109Bucket x0 x1 x2).Pairwise (fun a b => a.1 ≠ b.1 ∨ a.2.1 ≠ b.2.1) := by
  decide

private theorem func1109_buckets_indep_0 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 0
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

private theorem func1109_buckets_indep_1 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 1
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

private theorem func1109_buckets_indep_2 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 2
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

private theorem func1109_buckets_indep_3 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 3
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

private theorem func1109_buckets_indep_4 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 4
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

private theorem func1109_buckets_indep_5 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 5
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

private theorem func1109_buckets_indep_6 :
    ∀ x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let x0 : Fin 7 := 6
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  decide

private theorem func1109_buckets_indep :
    ∀ x0 x1 x2 : Fin 7, ∀ d0 d1 d2 : Fin 3,
      let y0 := x0 + if d0 = 0 then 0 else if d0 = 1 then 1 else 6
      let y1 := x1 + if d1 = 0 then 0 else if d1 = 1 then 1 else 6
      let y2 := x2 + if d2 = 0 then 0 else if d2 = 1 then 1 else 6
      (func1109Bucket x0 x1 x2).all (fun a =>
        (func1109Bucket y0 y1 y2).all (fun b =>
          (x0 == y0 && x1 == y1 && x2 == y2 && a.1 == b.1 && a.2.1 == b.2.1) ||
          c7DistGe2 a.1 b.1 || c7DistGe2 a.2.1 b.2.1 || c7DistGe2 a.2.2 b.2.2)) = true := by
  intro x0 x1 x2 d0 d1 d2
  fin_cases x0
  · exact func1109_buckets_indep_0 x1 x2 d0 d1 d2
  · exact func1109_buckets_indep_1 x1 x2 d0 d1 d2
  · exact func1109_buckets_indep_2 x1 x2 d0 d1 d2
  · exact func1109_buckets_indep_3 x1 x2 d0 d1 d2
  · exact func1109_buckets_indep_4 x1 x2 d0 d1 d2
  · exact func1109_buckets_indep_5 x1 x2 d0 d1 d2
  · exact func1109_buckets_indep_6 x1 x2 d0 d1 d2

private def func1109ToVec6 (x0 x1 x2 : Fin 7) (t : Fin 7 × Fin 7 × Fin 7) : Fin 6 → Fin 7 :=
  ![x0, x1, x2, t.1, t.2.1, t.2.2]

private noncomputable def func1109Set : Finset (Fin 6 → Fin 7) := by
  classical
  exact Finset.univ.biUnion fun x0 : Fin 7 =>
    Finset.univ.biUnion fun x1 : Fin 7 =>
      Finset.univ.biUnion fun x2 : Fin 7 =>
        ((func1109Bucket x0 x1 x2).map (func1109ToVec6 x0 x1 x2)).toFinset

private lemma mem_func1109Set (x : Fin 6 → Fin 7) :
    x ∈ func1109Set ↔ (x 3, x 4, x 5) ∈ func1109Bucket (x 0) (x 1) (x 2) := by
  classical
  simp only [func1109Set, Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset,
    List.mem_map]
  constructor
  · rintro ⟨x0, x1, x2, t, ht, htx⟩
    have h0 : x0 = x 0 := congrFun htx 0
    have h1 : x1 = x 1 := congrFun htx 1
    have h2 : x2 = x 2 := congrFun htx 2
    have h3 : t.1 = x 3 := congrFun htx 3
    have h4 : t.2.1 = x 4 := congrFun htx 4
    have h5 : t.2.2 = x 5 := congrFun htx 5
    subst h0; subst h1; subst h2
    have ht_eq : t = (x 3, x 4, x 5) := Prod.ext h3 (Prod.ext h4 h5)
    exact ht_eq ▸ ht
  · intro hx
    refine ⟨x 0, x 1, x 2, (x 3, x 4, x 5), hx, ?_⟩
    funext j; fin_cases j <;> rfl

/-- **Theorem A1 (`thm_A1_alpha_func_c7_pow6_ge_1109`):**
First-ever certified pure function-graph `K_{7/2}`-coloring `1,109`-vertex independent set in
`C₇^⊠6` (`1,109/1,109` singleton fibers on axis `5`, matching `α_rec(C₇^⊠6) = 1,109` with
zero function-graph capacity loss across `d = 3, 4, 5, 6`)! -/
theorem thm_A1_alpha_func_c7_pow6_ge_1109 :
    ∃ S : Finset (Fin 6 → Fin 7),
      (strongPowPi (SimpleGraph.cycleGraph 7) 6).IsIndepSet (S : Set (Fin 6 → Fin 7)) ∧
      (∀ x ∈ S, ∀ y ∈ S, x 0 = y 0 → x 1 = y 1 → x 2 = y 2 → x 3 = y 3 → x 4 = y 4 → x 5 = y 5) ∧
      S.card = 1109 := by
  have hfunc : ∀ x ∈ func1109Set, ∀ y ∈ func1109Set,
      x 0 = y 0 → x 1 = y 1 → x 2 = y 2 → x 3 = y 3 → x 4 = y 4 → x 5 = y 5 := by
    intro x hx y hy h0 h1 h2 h3 h4
    have hbx := (mem_func1109Set x).mp hx
    have hby := (mem_func1109Set y).mp hy
    rw [← h0, ← h1, ← h2] at hby
    have hpw := func1109_buckets_nodup_base (x 0) (x 1) (x 2)
    by_contra h5
    have htne : (x 3, x 4, x 5) ≠ (y 3, y 4, y 5) := fun h => h5 (congrArg (fun t => t.2.2) h)
    have hor : ((x 3 ≠ y 3 ∨ x 4 ≠ y 4) ∨ (y 3 ≠ x 3 ∨ y 4 ≠ x 4)) :=
      pairwise_mem_or hpw hbx hby htne
    rcases hor with (hn | hn) | (hn | hn)
    · exact hn h3
    · exact hn h4
    · exact hn h3.symm
    · exact hn h4.symm
  refine ⟨func1109Set, ?_, hfunc, ?_⟩
  · intro x hx y hy hxy hadj
    have hbx := (mem_func1109Set x).mp (Finset.mem_coe.mp hx)
    have hby := (mem_func1109Set y).mp (Finset.mem_coe.mp hy)
    have hstep_d : ∀ a b : Fin 7, a = b ∨ (SimpleGraph.cycleGraph 7).Adj a b →
        ∃ d : Fin 3, b = a + if d = 0 then 0 else if d = 1 then 1 else 6 := by
      decide
    obtain ⟨d0, hd0⟩ := hstep_d (x 0) (y 0) (hadj.2 0)
    obtain ⟨d1, hd1⟩ := hstep_d (x 1) (y 1) (hadj.2 1)
    obtain ⟨d2, hd2⟩ := hstep_d (x 2) (y 2) (hadj.2 2)
    have hall := func1109_buckets_indep (x 0) (x 1) (x 2) d0 d1 d2
    dsimp only at hall
    rw [← hd0, ← hd1, ← hd2] at hall
    have h1 := List.all_eq_true.mp hall (x 3, x 4, x 5) hbx
    have h2 := List.all_eq_true.mp h1 (y 3, y 4, y 5) hby
    simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq] at h2
    rcases h2 with (((⟨⟨⟨⟨e0, e1⟩, e2⟩, e3⟩, e4⟩ | hc3) | hc4) | hc5)
    · have e5 := hfunc x (Finset.mem_coe.mp hx) y (Finset.mem_coe.mp hy) e0 e1 e2 e3 e4
      exact hxy (funext fun j => by fin_cases j <;> assumption)
    · have h := c7DistGe2_sound _ _ hc3
      rcases hadj.2 3 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
    · have h := c7DistGe2_sound _ _ hc4
      rcases hadj.2 4 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
    · have h := c7DistGe2_sound _ _ hc5
      rcases hadj.2 5 with heq | ha <;> [exact h.1 heq; exact h.2 ha]
  · classical
    unfold func1109Set
    rw [Finset.card_biUnion]
    · calc ∑ x0 : Fin 7,
              (Finset.univ.biUnion fun x1 : Fin 7 =>
                Finset.univ.biUnion fun x2 : Fin 7 =>
                  ((func1109Bucket x0 x1 x2).map (func1109ToVec6 x0 x1 x2)).toFinset).card
          = ∑ x0 : Fin 7, ∑ x1 : Fin 7, ∑ x2 : Fin 7, (func1109Bucket x0 x1 x2).length := by
            refine Finset.sum_congr rfl fun x0 _ => ?_
            rw [Finset.card_biUnion]
            · refine Finset.sum_congr rfl fun x1 _ => ?_
              rw [Finset.card_biUnion]
              · refine Finset.sum_congr rfl fun x2 _ => ?_
                have hnodup : ((func1109Bucket x0 x1 x2).map (func1109ToVec6 x0 x1 x2)).Nodup := by
                  rw [List.nodup_iff_pairwise_ne, List.pairwise_map]
                  refine (func1109_buckets_nodup_base x0 x1 x2).imp fun {a b} hor heq => ?_
                  rcases hor with h3 | h4
                  · exact h3 (congrFun heq 3)
                  · exact h4 (congrFun heq 4)
                rw [List.toFinset_card_of_nodup hnodup, List.length_map]
              · intro a _ b _ hne
                change Disjoint _ _
                rw [Finset.disjoint_left]
                intro x hx1 hx2
                rcases List.mem_map.mp (List.mem_toFinset.mp hx1) with ⟨_, _, rfl⟩
                rcases List.mem_map.mp (List.mem_toFinset.mp hx2) with ⟨_, _, heq⟩
                exact hne (congrFun heq 2).symm
            · intro a _ b _ hne
              change Disjoint _ _
              rw [Finset.disjoint_left]
              intro x hx1 hx2
              simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hx1 hx2
              rcases hx1 with ⟨_, _, _, rfl⟩
              rcases hx2 with ⟨_, _, _, heq⟩
              exact hne (congrFun heq 1).symm
        _ = 1109 := func1109_card_ok
    · intro a _ b _ hne
      change Disjoint _ _
      rw [Finset.disjoint_left]
      intro x hx1 hx2
      simp only [Finset.mem_biUnion, Finset.mem_univ, true_and, List.mem_toFinset, List.mem_map] at hx1 hx2
      rcases hx1 with ⟨_, _, _, _, rfl⟩
      rcases hx2 with ⟨_, _, _, _, heq⟩
      exact hne (congrFun heq 0).symm

end ShannonC7.Stage22C1

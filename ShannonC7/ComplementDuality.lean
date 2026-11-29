import ShannonC7.StructuralBounds

/-!
# Complement Duality Bottleneck for Submultiplicative Graph Functionals on `C₇`

This module formalizes the complement-duality bottleneck for any submultiplicative
graph functional `F` upper-bounding the independence number (`α(G) ≤ F(G)` and
`F(G ⊠ H) ≤ F(G) * F(H)`):

Because `α(C₇ ⊠ C₇ᶜ) ≥ 7` (witnessed by the diagonal independent set) and
`ϑ(C₇) * ϑ(C₇ᶜ) = 7`, any submultiplicative functional achieving `F(C₇) < ϑ(C₇)`
is forced to satisfy `F(C₇ᶜ) > ϑ(C₇ᶜ)`. In particular, no submultiplicative
functional bounded above by `lovaszTheta` can improve on `ϑ(C₇)`.

## Main Results
- `SubmultGraphFunctional`: structure packaging a `Type`-level graph functional
  with `ge_indepNum` and `submult`.
- `indepNum_c7_prod_compl_ge_seven`: `7 ≤ (cycleGraph 7 ⊠ (cycleGraph 7)ᶜ).indepNum`.
- `complement_duality_bottleneck`: `F.val (cycleGraph 7) < lovaszThetaC7 →
  lovaszThetaC7Compl < F.val (cycleGraph 7)ᶜ`.
- `c7_compl_lovaszTheta_le`: `lovaszTheta (cycleGraph 7)ᶜ ≤ lovaszThetaC7Compl`.
- `no_functional_le_lovasz_beats_c7`: if `F.val G ≤ lovaszTheta G` for all nonempty
  finite graphs `G`, then `lovaszThetaC7 ≤ F.val (cycleGraph 7)`.
-/

namespace ShannonC7

open scoped BigOperators

set_option linter.unusedFintypeInType false in
/-- A graph functional on finite graphs (`V : Type`) that upper-bounds the independence
number and is submultiplicative under the strong graph product `⊠`. -/
structure SubmultGraphFunctional where
  val : ∀ {V : Type} [Fintype V], SimpleGraph V → ℝ
  ge_indepNum : ∀ {V : Type} [Fintype V] (G : SimpleGraph V), (G.indepNum : ℝ) ≤ val G
  submult : ∀ {V W : Type} [Fintype V] [Fintype W] (G : SimpleGraph V) (H : SimpleGraph W),
    val (G ⊠ H) ≤ val G * val H

/-- The diagonal witnesses `7 ≤ α(C₇ ⊠ C₇ᶜ)`. -/
theorem indepNum_c7_prod_compl_ge_seven :
    7 ≤ (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ).indepNum :=
  (card_le_prod_compl_indepNum (SimpleGraph.cycleGraph 7)).trans_eq'
    (by simp : Fintype.card (Fin 7) = 7)

/-- Complement duality bottleneck: any submultiplicative functional beating `ϑ(C₇)` on `C₇`
must strictly exceed `ϑ(C₇ᶜ)` on the complement `C₇ᶜ`. -/
theorem complement_duality_bottleneck (F : SubmultGraphFunctional)
    (hbeat : F.val (SimpleGraph.cycleGraph 7) < lovaszThetaC7) :
    lovaszThetaC7Compl < F.val (SimpleGraph.cycleGraph 7)ᶜ := by
  have h7_nat : (7 : ℝ) ≤ ((SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ).indepNum : ℝ) := by
    exact_mod_cast indepNum_c7_prod_compl_ge_seven
  have h7_F : (7 : ℝ) ≤ F.val (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) :=
    h7_nat.trans (F.ge_indepNum _)
  have hprod : (7 : ℝ) ≤ F.val (SimpleGraph.cycleGraph 7) * F.val (SimpleGraph.cycleGraph 7)ᶜ :=
    h7_F.trans (F.submult (SimpleGraph.cycleGraph 7) (SimpleGraph.cycleGraph 7)ᶜ)
  have hnn_c7 : 0 ≤ F.val (SimpleGraph.cycleGraph 7) :=
    (Nat.cast_nonneg _).trans (F.ge_indepNum (SimpleGraph.cycleGraph 7))
  have hnn_compl : 0 ≤ F.val (SimpleGraph.cycleGraph 7)ᶜ :=
    (Nat.cast_nonneg _).trans (F.ge_indepNum (SimpleGraph.cycleGraph 7)ᶜ)
  have hmul : lovaszThetaC7 * lovaszThetaC7Compl = 7 := lovaszThetaC7_mul_compl
  by_contra hle
  push Not at hle
  have h1 : F.val (SimpleGraph.cycleGraph 7) * F.val (SimpleGraph.cycleGraph 7)ᶜ ≤
      lovaszThetaC7 * F.val (SimpleGraph.cycleGraph 7)ᶜ :=
    mul_le_mul_of_nonneg_right hbeat.le hnn_compl
  have h2 : lovaszThetaC7 * F.val (SimpleGraph.cycleGraph 7)ᶜ ≤
      lovaszThetaC7 * lovaszThetaC7Compl :=
    mul_le_mul_of_nonneg_left hle (by linarith [lovaszThetaC7_gt_three])
  have h3 : lovaszThetaC7 * F.val (SimpleGraph.cycleGraph 7)ᶜ = 7 := by linarith
  have hpos_compl : 0 < F.val (SimpleGraph.cycleGraph 7)ᶜ := by
    by_contra h0
    have hzero : F.val (SimpleGraph.cycleGraph 7)ᶜ = 0 := le_antisymm (not_lt.mp h0) hnn_compl
    rw [hzero, mul_zero] at h3
    norm_num at h3
  have hlt : F.val (SimpleGraph.cycleGraph 7) * F.val (SimpleGraph.cycleGraph 7)ᶜ <
      lovaszThetaC7 * F.val (SimpleGraph.cycleGraph 7)ᶜ :=
    mul_lt_mul_of_pos_right hbeat hpos_compl
  linarith

/-- `ϑ(C₇ᶜ)` in the primal SDP formulation is bounded above by `lovaszThetaC7Compl`. -/
theorem c7_compl_lovaszTheta_le :
    lovaszTheta (SimpleGraph.cycleGraph 7)ᶜ ≤ lovaszThetaC7Compl := by
  have h := lovaszTheta_le_of_cert (oddCycleComplLovaszCert 3 (by norm_num))
  have hc_pos : 0 < Real.cos (Real.pi / 7) := by
    have hpi : 0 < Real.pi := Real.pi_pos
    apply Real.cos_pos_of_mem_Ioo
    constructor <;> linarith
  norm_num at h
  rw [add_div, div_self hc_pos.ne', one_div] at h
  have h7 : (1 + 2 * 3 : ℕ) = 7 := by decide
  rw [h7] at h
  exact h.trans_eq (by unfold lovaszThetaC7Compl; ring)

/-- Any submultiplicative functional bounded above by `lovaszThetaC7Compl` on `C₇ᶜ` satisfies
`lovaszThetaC7 ≤ F.val (cycleGraph 7)`. -/
theorem no_functional_le_lovaszC7Compl_beats_c7 (F : SubmultGraphFunctional)
    (hcompl : F.val (SimpleGraph.cycleGraph 7)ᶜ ≤ lovaszThetaC7Compl) :
    lovaszThetaC7 ≤ F.val (SimpleGraph.cycleGraph 7) := by
  by_contra hlt
  push Not at hlt
  have hgt := complement_duality_bottleneck F hlt
  linarith

/-- No submultiplicative functional dominated by `lovaszTheta` on finite nonempty graphs can
achieve a value strictly below `lovaszThetaC7` on `C₇`. -/
theorem no_functional_le_lovasz_beats_c7 (F : SubmultGraphFunctional)
    (hle : ∀ {V : Type} [Fintype V] [Nonempty V] (G : SimpleGraph V), F.val G ≤ lovaszTheta G) :
    lovaszThetaC7 ≤ F.val (SimpleGraph.cycleGraph 7) :=
  no_functional_le_lovaszC7Compl_beats_c7 F
    ((hle (SimpleGraph.cycleGraph 7)ᶜ).trans c7_compl_lovaszTheta_le)

end ShannonC7

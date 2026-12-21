import ShannonC7.Defs

/-!
# Abstract Complement-Duality Bottleneck

This scratch-only module re-proves the complement-duality bottleneck in the
abstract setting of a real-valued graph functional `F` that upper-bounds the
independence number and is submultiplicative under the strong graph product `⊠`.
It imports only `ShannonC7.Defs` and Mathlib (no `ShannonC7.StructuralBounds`,
no Lovász theta definitions).

## Main results

* `diag_isIndepSet`: the diagonal `{(v, v) : v ∈ V}` is independent in `G ⊠ Gᶜ`.
* `card_le_prod_compl_indepNum`: `|V| ≤ α(G ⊠ Gᶜ)` for every finite simple graph `G`.
* `AbstractSubmultFunctional`: a functional with `val`, `ge_indepNum`, `submult`.
* `val_nonneg`, `card_le_mul_val_compl`: `0 ≤ F.val G` and
  `|V| ≤ F.val G * F.val Gᶜ`.
* `card_lt_mul_of_val_lt`: if `F.val G < t` and `F.val Gᶜ ≤ t'`, then
  `|V| < t * t'` (so in particular `t * t' ≤ |V|` is contradictory).
* `card_div_lt_val_compl`: if `F.val G < t`, then `|V| / t < F.val Gᶜ`.
* `val_compl_gt_of_mul_le_card`: if `F.val G < t` and `t * t' ≤ |V|`, then
  `t' < F.val Gᶜ`.
* `complement_duality_squeeze`: the contradiction form of the squeeze.
* `fin_card_le_mul_val_compl`, `fin_card_div_lt_val_compl`: specializations to
  `Fin (n + 1)` (any positive size `n + 1`).
-/

namespace ShannonC7.ComplementDualityAbstract

/-! ## The diagonal independent set in `G ⊠ Gᶜ` -/

/-- In `G ⊠ Gᶜ`, the diagonal `{(v, v) : v ∈ V}` is an independent set. -/
theorem diag_isIndepSet {V : Type} [Fintype V] [DecidableEq V] (G : SimpleGraph V) :
    (G ⊠ Gᶜ).IsIndepSet
      ((Finset.univ.image (fun v : V => (v, v)) : Finset (V × V)) : Set (V × V)) := by
  classical
  intro x hx y hy hxy hadj
  simp only [Finset.coe_image, Finset.coe_univ, Set.image_univ, Set.mem_range] at hx hy
  rcases hx with ⟨u, rfl⟩
  rcases hy with ⟨v, rfl⟩
  have huv : u ≠ v := fun h => hxy (by subst h; rfl)
  rcases hadj.2 with ⟨h1, h2⟩
  rcases h1 with rfl | hG
  · exact huv rfl
  · rcases h2 with rfl | hGc
    · exact huv rfl
    · exact hGc.2 hG

/-- Every finite simple graph `G` satisfies `|V| ≤ α(G ⊠ Gᶜ)`. -/
theorem card_le_prod_compl_indepNum {V : Type} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) :
    Fintype.card V ≤ (G ⊠ Gᶜ).indepNum := by
  classical
  let diag : Finset (V × V) := Finset.univ.image fun v : V => (v, v)
  have hdiag : (G ⊠ Gᶜ).IsIndepSet (diag : Set (V × V)) := diag_isIndepSet G
  have hcard : diag.card = Fintype.card V := by
    rw [Finset.card_image_of_injective _ (fun u v h => congrArg Prod.fst h), Finset.card_univ]
  exact hcard ▸ hdiag.card_le_indepNum

/-! ## Abstract submultiplicative graph functionals -/

/-- A real-valued graph functional on finite graphs (`V : Type`) that upper-bounds
the independence number and is submultiplicative under the strong graph product. -/
structure AbstractSubmultFunctional where
  val : ∀ {V : Type} [Fintype V], SimpleGraph V → ℝ
  ge_indepNum : ∀ {V : Type} [Fintype V] (G : SimpleGraph V), (G.indepNum : ℝ) ≤ val G
  submult : ∀ {V W : Type} [Fintype V] [Fintype W] (G : SimpleGraph V) (H : SimpleGraph W),
    val (G ⊠ H) ≤ val G * val H

/-- Any abstract functional is nonnegative on every finite graph. -/
theorem val_nonneg (F : AbstractSubmultFunctional) {V : Type} [Fintype V]
    (G : SimpleGraph V) :
    0 ≤ F.val G :=
  (Nat.cast_nonneg _).trans (F.ge_indepNum G)

/-- The complement-duality product inequality: `|V| ≤ F(G) * F(Gᶜ)`. -/
theorem card_le_mul_val_compl (F : AbstractSubmultFunctional)
    {V : Type} [Fintype V] [DecidableEq V] (G : SimpleGraph V) :
    (Fintype.card V : ℝ) ≤ F.val G * F.val Gᶜ := by
  have hcard_nat : Fintype.card V ≤ (G ⊠ Gᶜ).indepNum :=
    card_le_prod_compl_indepNum G
  have hcard_real : (Fintype.card V : ℝ) ≤ ((G ⊠ Gᶜ).indepNum : ℝ) := by
    exact_mod_cast hcard_nat
  have h1 : ((G ⊠ Gᶜ).indepNum : ℝ) ≤ F.val (G ⊠ Gᶜ) := F.ge_indepNum (G ⊠ Gᶜ)
  have h2 : F.val (G ⊠ Gᶜ) ≤ F.val G * F.val Gᶜ := F.submult G Gᶜ
  exact hcard_real.trans (h1.trans h2)

/-! ## The squeeze -/

/-- Strict multiplication squeeze on a nonempty vertex type: if `F(G) < t` and
`F(Gᶜ) ≤ t'`, then `|V| < t * t'`. -/
theorem card_lt_mul_of_val_lt (F : AbstractSubmultFunctional)
    {V : Type} [Fintype V] [DecidableEq V] [Nonempty V]
    (G : SimpleGraph V) {t t' : ℝ}
    (ht : F.val G < t) (hcompl : F.val Gᶜ ≤ t') :
    (Fintype.card V : ℝ) < t * t' := by
  have hcard : (Fintype.card V : ℝ) ≤ F.val G * F.val Gᶜ :=
    card_le_mul_val_compl F G
  have hnnG : 0 ≤ F.val G := val_nonneg F G
  have htpos : 0 < t := hnnG.trans_lt ht
  have hnnC : 0 ≤ F.val Gᶜ := val_nonneg F Gᶜ
  have hposCard : (0 : ℝ) < Fintype.card V := by
    exact_mod_cast Fintype.card_pos
  have hposC : 0 < F.val Gᶜ := by
    by_contra h
    have h0 : F.val Gᶜ = 0 := le_antisymm (le_of_not_gt h) hnnC
    rw [h0, mul_zero] at hcard
    linarith
  have h1 : F.val G * F.val Gᶜ < t * F.val Gᶜ :=
    mul_lt_mul_of_pos_right ht hposC
  have h2 : t * F.val Gᶜ ≤ t * t' :=
    mul_le_mul_of_nonneg_left hcompl htpos.le
  linarith

/-- Strict lower bound on the complement value: if `F(G) < t` and `V` is nonempty,
then `|V| / t < F(Gᶜ)`. -/
theorem card_div_lt_val_compl (F : AbstractSubmultFunctional)
    {V : Type} [Fintype V] [DecidableEq V] [Nonempty V]
    (G : SimpleGraph V) {t : ℝ} (ht : F.val G < t) :
    (Fintype.card V : ℝ) / t < F.val Gᶜ := by
  have hcard : (Fintype.card V : ℝ) ≤ F.val G * F.val Gᶜ :=
    card_le_mul_val_compl F G
  have hnnG : 0 ≤ F.val G := val_nonneg F G
  have htpos : 0 < t := hnnG.trans_lt ht
  have hnnC : 0 ≤ F.val Gᶜ := val_nonneg F Gᶜ
  have hposCard : (0 : ℝ) < Fintype.card V := by
    exact_mod_cast Fintype.card_pos
  have hposC : 0 < F.val Gᶜ := by
    by_contra h
    have h0 : F.val Gᶜ = 0 := le_antisymm (le_of_not_gt h) hnnC
    rw [h0, mul_zero] at hcard
    linarith
  have hlt : (Fintype.card V : ℝ) < t * F.val Gᶜ := by
    have h1 : F.val G * F.val Gᶜ < t * F.val Gᶜ :=
      mul_lt_mul_of_pos_right ht hposC
    linarith
  rw [div_lt_iff₀ htpos]
  linarith

/-- Contrapositive squeeze: if `F(G) < t` and `t * t' ≤ |V|`, then `t' < F(Gᶜ)`. -/
theorem val_compl_gt_of_mul_le_card (F : AbstractSubmultFunctional)
    {V : Type} [Fintype V] [DecidableEq V] [Nonempty V]
    (G : SimpleGraph V) {t t' : ℝ}
    (ht : F.val G < t) (hcard : t * t' ≤ (Fintype.card V : ℝ)) :
    t' < F.val Gᶜ := by
  by_contra h
  exact absurd (card_lt_mul_of_val_lt F G ht (le_of_not_gt h)) (not_lt.mpr hcard)

/-- Contradiction form of the squeeze: `F(G) < t`, `F(Gᶜ) ≤ t'` and
`t * t' ≤ |V|` are jointly inconsistent for a nonempty finite graph. -/
theorem complement_duality_squeeze (F : AbstractSubmultFunctional)
    {V : Type} [Fintype V] [DecidableEq V] [Nonempty V]
    (G : SimpleGraph V) {t t' : ℝ}
    (ht : F.val G < t) (hcompl : F.val Gᶜ ≤ t')
    (hcard : t * t' ≤ (Fintype.card V : ℝ)) : False := by
  have hlt : (Fintype.card V : ℝ) < t * t' := card_lt_mul_of_val_lt F G ht hcompl
  linarith

/-! ## Specialization to abstract positive size `Fin (n + 1)` -/

/-- Size-specialized product inequality on `Fin (n + 1)`: `(n + 1) ≤ F(G) * F(Gᶜ)`. -/
theorem fin_card_le_mul_val_compl (F : AbstractSubmultFunctional) (n : ℕ)
    (G : SimpleGraph (Fin (n + 1))) :
    ((n + 1 : ℕ) : ℝ) ≤ F.val G * F.val Gᶜ := by
  simpa using card_le_mul_val_compl F G

/-- Size-specialized squeeze on `Fin (n + 1)`: if `F(G) < t`, then
`(n + 1) / t < F(Gᶜ)`. -/
theorem fin_card_div_lt_val_compl (F : AbstractSubmultFunctional) (n : ℕ)
    (G : SimpleGraph (Fin (n + 1))) {t : ℝ} (ht : F.val G < t) :
    ((n + 1 : ℕ) : ℝ) / t < F.val Gᶜ := by
  simpa using card_div_lt_val_compl F G ht

end ShannonC7.ComplementDualityAbstract

#print axioms ShannonC7.ComplementDualityAbstract.diag_isIndepSet
#print axioms ShannonC7.ComplementDualityAbstract.card_le_prod_compl_indepNum
#print axioms ShannonC7.ComplementDualityAbstract.val_nonneg
#print axioms ShannonC7.ComplementDualityAbstract.card_le_mul_val_compl
#print axioms ShannonC7.ComplementDualityAbstract.card_lt_mul_of_val_lt
#print axioms ShannonC7.ComplementDualityAbstract.card_div_lt_val_compl
#print axioms ShannonC7.ComplementDualityAbstract.val_compl_gt_of_mul_le_card
#print axioms ShannonC7.ComplementDualityAbstract.complement_duality_squeeze
#print axioms ShannonC7.ComplementDualityAbstract.fin_card_le_mul_val_compl
#print axioms ShannonC7.ComplementDualityAbstract.fin_card_div_lt_val_compl

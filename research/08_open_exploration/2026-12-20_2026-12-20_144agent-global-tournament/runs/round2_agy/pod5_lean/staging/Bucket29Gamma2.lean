/-!
# `Bucket29Gamma2.lean` — Unital State Compression, Schur-Product Positivity, and the Bucket 29 Collapse to `ϑ(G)`

Standalone pure Lean 4.32.2 module (`Init` only — zero Mathlib, zero external imports,
zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms).

## Mathematical Summary

This module proves algebraically over an arbitrary linearly ordered commutative ring `R`
(and, where division by `2` or `t > 0` is used, an ordered field `R`, instantiated concretely
for both `Int` and `Rat`) the two structural invariance theorems grounding **Bucket 29**'s
collapse of `M_k`-amplified Schur / Paulsen `γ₂`-dilation / `γ₂`-gap relaxations to Lovász `ϑ(G)`:

1. **Ordered ring / field & finite-sum algebra (`OrderedCommRing`, `OrderedField`, `sumL`):**
   Self-contained algebraic base with `Int` and `Rat` instances and complete `sumL` API
   (linearity, commutativity, monotonicity, `flatMap`, `prodList`, `sumList`, `single`).

2. **Gram-combination PSD (`IsPosCombPSD`) and quadratic-form PSD (`IsQuadPSD`):**
   `IsPosCombPSD A` asserts `A` is a finite nonnegative linear combination of rank-1 outer
   products `∑ w_r u_r u_rᵀ` (`w_r ≥ 0`) — avoiding square roots so every closure theorem holds
   verbatim over `ℤ`, `ℚ`, `ℤ[ρ]`, and `ℝ`. We prove:
   - `IsPosCombPSD` implies symmetry, nonnegative diagonal, `IsQuadPSD`, entrywise Cauchy–Schwarz
     `(A i j)² ≤ A i i · A j j`, and Fejér self-duality `0 ≤ ⟨A, B⟩_F`.
   - `IsPosCombPSD` is closed under addition, nonnegative scaling, congruence `Cᵀ A C`,
     reindexing, Kronecker product `⊗`, **Schur/Hadamard product `∘`** (`schur_product_isPosCombPSD`),
     arbitrary Schur powers `A^{\circ m}`, blockwise scalar Schur multiplication, and
     **unital state compression** `Φ_ρ(B)_{ij} = Tr(ρ B_{ij})`.
   - Unital state compression also preserves `IsQuadPSD` directly (without needing a Gram
     factorization of `B`).

3. **Simple graphs, orthonormal representations (`IsORGram`), and Lovász `ϑ(G)`:**
   - Weak duality `⟨J, X⟩ ≤ t · Tr(X)` and `|I| ≤ t` for both OR-Gram (`t·B - J ⪰ 0`) and
     fitting-matrix (`t·I - M ⪰ 0`) formulations, cleared of denominators.
   - Strong-product closure `ϑ(G ⊠ H) ≤ ϑ(G) · ϑ(H)` via
     `(t₁ t₂)(B₁ ⊗ B₂) - J = (t₁B₁ - J) ⊗ (t₂B₂) + J ⊗ (t₂B₂ - J)`.

4. **Unital state compression & `M_k`-amplified Schur collapse (`ϑ^(k)(G) = ϑ(G)`):**
   - `stateCompress_preserves_ORGram`: for any `UnitalState ys ρ` (`ρ ⪰ 0, Tr(ρ) = 1`) and any
     `M_k`-amplified OR-Gram `B` (`B ⪰ 0, B_{ii} = I_k, B_{ij} = 0_k` on non-edges),
     `Φ_ρ(B)` is a scalar OR-Gram of `G`.
   - `ampVecOR_pureState_preserves_OR`: operator-vector form (`V_iᵀ V_i = I_k, V_iᵀ V_j = 0`
     compressed by a unit vector `x` to `u_i = V_i x`).
   - `stateCompress_collapses_amp_lovasz` & `lift_lovasz_to_amp_lovasz`: exact equivalence
     between `M_k`-amplified Lovász feasibility and scalar Lovász feasibility at the same `t`.
   - `stateCompress_collapses_amp_fitting`: exact collapse of `M_k`-amplified fitting matrices.
   - `stateCompress_commutes_blockSchur`: `Φ_ρ((C ⊗ J_K) ∘ B) = C ∘ Φ_ρ(B)`.

5. **Schur-product positivity, Paulsen `2×2` dilation, and `γ₂`-gap collapse:**
   - `orGram_hadamard_corr`, `orGram_hadamard_orGram`, `orGram_schurPow`, `thPrimal_hadamard_corr`,
     and `blockSchur_preserves_amp_ORGram`.
   - `lovasz_weak_duality_via_schur`: `(t·B - J) ∘ X = t·diag(X) - X ⪰ 0 ⇒ ⟨J, X⟩ ≤ t`.
   - `IsGamma2Witness M t` (`[[P, M], [Mᵀ, Q]] ⪰ 0`, `P_{ii}, Q_{ii} ≤ t`):
     `gamma2_schur_corr_le`, `orGram_gamma2_le_one` (`γ₂(B) ≤ 1` for every OR-Gram `B`),
     `gamma2_diag_bound` (`M_{ii} = 1 ⇒ γ₂(M) ≥ 1`, Bucket 29 `H1`),
     `gamma2_allOnes_le_one` (`γ₂(J) ≤ 1`, Bucket 29 `H6`),
     `gamma2_gap_via_schur_duality`.
   - `paulsen_symmetrization_ring`, `paulsen_symmetrization_field`, `lovasz_to_paulsen`:
     exact collapse of asymmetric `(P, Q)` Paulsen `2×2` dilations of `J` to scalar Lovász `ϑ(G)`.
   - `paulsen_H2b_amgm_collapse`: cleared-denominator algebraic proof of `H2b ⊆ TH(Ḡ)` via
     the `2×2` PSD diagonal block inequality `2 b_i ≤ r_i + c_i` (no `sqrt` needed).
   - `amp_paulsen_collapses_to_lovasz` & `amp_paulsen_equiv_lovasz`: joint collapse of
     `M_k`-amplified asymmetric `(P, Q)` Paulsen dilations to scalar `ϑ(G)`.

6. **Concrete kernel-checked `Rat` witnesses & falsifiers:**
   - Asymmetric non-scalar `M_2`-amplified OR-Gram of `K_2` (`B_{0,1} = [[1/2, -1/3], [1/3, 1/2]]`)
     compressed by a non-pure mixed state `ρ = diag(1/3, 2/3)` to `[[1, 1/2], [1/2, 1]]`.
   - Non-scalar `M_2`-amplified OR-Gram of `K_2` (`B_{0,1} = diag(1/2, -1/2)`) compressed by
     `ρ = diag(1/3, 2/3)` to `[[1, -1/6], [-1/6, 1]]` and Schur-squared to `[[1, 1/36], [1/36, 1]]`.
   - Universal lower bounds `Kbar_2 ≥ 2`, `Kbar_3 ≥ 3`, `C_5 ≥ 2`, `C_7 ≥ 3` against ALL
     `M_k`-amplified Lovász witnesses (and falsifier `¬ IsLovaszFeasible Kbar_2 1 B`).
   - Exact `γ₂` witnesses on `K_2` (`J_2` and `[[1, 1/2], [1/2, 1]]` at `t = 1`).
-/

namespace Bucket29Gamma2

universe u v w

/-! ## 1. Self-Contained `OrderedCommRing` and `OrderedField` -/

/-- A linearly ordered commutative ring (zero external dependencies). -/
class OrderedCommRing (R : Type u) extends Add R, Mul R, Neg R, Sub R, Zero R, One R, LE R where
  add_assoc : ∀ a b c : R, (a + b) + c = a + (b + c)
  add_comm : ∀ a b : R, a + b = b + a
  zero_add : ∀ a : R, 0 + a = a
  add_neg_cancel : ∀ a : R, a + (-a) = 0
  sub_eq_add_neg : ∀ a b : R, a - b = a + (-b)
  mul_assoc : ∀ a b c : R, (a * b) * c = a * (b * c)
  mul_comm : ∀ a b : R, a * b = b * a
  one_mul : ∀ a : R, 1 * a = a
  mul_add : ∀ a b c : R, a * (b + c) = a * b + a * c
  le_refl : ∀ a : R, a ≤ a
  le_trans : ∀ {a b c : R}, a ≤ b → b ≤ c → a ≤ c
  le_antisymm : ∀ {a b : R}, a ≤ b → b ≤ a → a = b
  le_total : ∀ a b : R, a ≤ b ∨ b ≤ a
  add_le_add_left : ∀ {a b : R}, a ≤ b → ∀ c : R, c + a ≤ c + b
  mul_nonneg : ∀ {a b : R}, 0 ≤ a → 0 ≤ b → 0 ≤ a * b
  zero_le_one : (0 : R) ≤ 1

/-- A linearly ordered field extending `OrderedCommRing`. -/
class OrderedField (R : Type u) extends OrderedCommRing R, Inv R where
  mul_inv_cancel : ∀ {a : R}, a ≠ 0 → a * a⁻¹ = 1
  zero_ne_one : (0 : R) ≠ 1
  inv_nonneg : ∀ {a : R}, 0 ≤ a → 0 ≤ a⁻¹

section RingLemmas

variable {R : Type u} [OrderedCommRing R]

theorem add_zero' (a : R) : a + 0 = a := by
  rw [OrderedCommRing.add_comm, OrderedCommRing.zero_add]

theorem neg_add_cancel' (a : R) : -a + a = 0 := by
  rw [OrderedCommRing.add_comm, OrderedCommRing.add_neg_cancel]

theorem mul_one' (a : R) : a * 1 = a := by
  rw [OrderedCommRing.mul_comm, OrderedCommRing.one_mul]

theorem add_mul' (a b c : R) : (a + b) * c = a * c + b * c := by
  rw [OrderedCommRing.mul_comm, OrderedCommRing.mul_add,
      OrderedCommRing.mul_comm c a, OrderedCommRing.mul_comm c b]

theorem add_left_cancel' {a b c : R} (h : a + b = a + c) : b = c := by
  have h1 : -a + (a + b) = -a + (a + c) := congrArg (fun x => -a + x) h
  rw [← OrderedCommRing.add_assoc, ← OrderedCommRing.add_assoc,
      neg_add_cancel', OrderedCommRing.zero_add, OrderedCommRing.zero_add] at h1
  exact h1

theorem zero_mul' (a : R) : (0 : R) * a = 0 := by
  have h : (0 : R) * a + (0 : R) * a = (0 : R) * a + 0 := by
    rw [← add_mul', OrderedCommRing.zero_add, add_zero']
  exact add_left_cancel' h

theorem mul_zero' (a : R) : a * (0 : R) = 0 := by
  rw [OrderedCommRing.mul_comm, zero_mul']

theorem neg_eq_of_add_eq_zero {a b : R} (h : a + b = 0) : -a = b := by
  have h1 : a + (-a) = a + b := by rw [OrderedCommRing.add_neg_cancel, h]
  exact add_left_cancel' h1

theorem neg_zero' : -(0 : R) = 0 :=
  neg_eq_of_add_eq_zero (OrderedCommRing.zero_add 0)

theorem neg_neg' (a : R) : -(-a) = a :=
  neg_eq_of_add_eq_zero (neg_add_cancel' a)

theorem neg_add' (a b : R) : -(a + b) = -a + -b := by
  apply neg_eq_of_add_eq_zero
  calc (a + b) + (-a + -b)
      = a + (b + (-a + -b)) := OrderedCommRing.add_assoc _ _ _
    _ = a + ((b + -a) + -b) := by rw [← OrderedCommRing.add_assoc b (-a) (-b)]
    _ = a + ((-a + b) + -b) := by rw [OrderedCommRing.add_comm b (-a)]
    _ = a + (-a + (b + -b)) := by rw [OrderedCommRing.add_assoc (-a) b (-b)]
    _ = a + (-a + 0) := by rw [OrderedCommRing.add_neg_cancel]
    _ = a + -a := by rw [add_zero']
    _ = 0 := OrderedCommRing.add_neg_cancel _

theorem neg_mul' (a b : R) : (-a) * b = -(a * b) := by
  symm
  apply neg_eq_of_add_eq_zero
  rw [← add_mul', OrderedCommRing.add_neg_cancel, zero_mul']

theorem mul_neg' (a b : R) : a * (-b) = -(a * b) := by
  rw [OrderedCommRing.mul_comm, neg_mul', OrderedCommRing.mul_comm]

theorem neg_mul_neg' (a b : R) : (-a) * (-b) = a * b := by
  rw [neg_mul', mul_neg', neg_neg']

theorem mul_sub' (a b c : R) : a * (b - c) = a * b - a * c := by
  rw [OrderedCommRing.sub_eq_add_neg, OrderedCommRing.mul_add, mul_neg',
      ← OrderedCommRing.sub_eq_add_neg]

theorem sub_mul' (a b c : R) : (a - b) * c = a * c - b * c := by
  rw [OrderedCommRing.sub_eq_add_neg, add_mul', neg_mul',
      ← OrderedCommRing.sub_eq_add_neg]

theorem sub_self' (a : R) : a - a = 0 := by
  rw [OrderedCommRing.sub_eq_add_neg, OrderedCommRing.add_neg_cancel]

theorem sub_zero' (a : R) : a - 0 = a := by
  rw [OrderedCommRing.sub_eq_add_neg, neg_zero', add_zero']

theorem zero_sub' (a : R) : (0 : R) - a = -a := by
  rw [OrderedCommRing.sub_eq_add_neg, OrderedCommRing.zero_add]

theorem neg_sub' (a b : R) : -(a - b) = b - a := by
  rw [OrderedCommRing.sub_eq_add_neg, neg_add', neg_neg', OrderedCommRing.add_comm,
      ← OrderedCommRing.sub_eq_add_neg]

theorem add_left_comm' (a b c : R) : a + (b + c) = b + (a + c) := by
  rw [← OrderedCommRing.add_assoc, OrderedCommRing.add_comm a b, OrderedCommRing.add_assoc]

theorem mul_left_comm' (a b c : R) : a * (b * c) = b * (a * c) := by
  rw [← OrderedCommRing.mul_assoc, OrderedCommRing.mul_comm a b, OrderedCommRing.mul_assoc]

theorem add_le_add_right' {a b : R} (h : a ≤ b) (c : R) : a + c ≤ b + c := by
  rw [OrderedCommRing.add_comm a c, OrderedCommRing.add_comm b c]
  exact OrderedCommRing.add_le_add_left h c

theorem add_le_add' {a b c d : R} (h1 : a ≤ b) (h2 : c ≤ d) : a + c ≤ b + d :=
  OrderedCommRing.le_trans (add_le_add_right' h1 c) (OrderedCommRing.add_le_add_left h2 b)

theorem add_nonneg' {a b : R} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a + b := by
  have h := add_le_add' ha hb
  rw [OrderedCommRing.zero_add] at h
  exact h

theorem sub_nonneg_of_le {a b : R} (h : a ≤ b) : 0 ≤ b - a := by
  have h1 := add_le_add_right' h (-a)
  rw [OrderedCommRing.add_neg_cancel, ← OrderedCommRing.sub_eq_add_neg] at h1
  exact h1

theorem le_of_sub_nonneg {a b : R} (h : 0 ≤ b - a) : a ≤ b := by
  have h1 := add_le_add_right' h a
  rw [OrderedCommRing.zero_add, OrderedCommRing.sub_eq_add_neg,
      OrderedCommRing.add_assoc, neg_add_cancel', add_zero'] at h1
  exact h1

theorem neg_nonneg_of_le_zero {a : R} (h : a ≤ 0) : 0 ≤ -a := by
  have h1 := sub_nonneg_of_le h
  rw [zero_sub'] at h1
  exact h1

theorem le_zero_of_neg_nonneg {a : R} (h : 0 ≤ -a) : a ≤ 0 := by
  have h1 := add_le_add_right' h a
  rw [OrderedCommRing.zero_add, neg_add_cancel'] at h1
  exact h1

theorem sq_nonneg' (a : R) : 0 ≤ a * a := by
  cases OrderedCommRing.le_total 0 a with
  | inl h => exact OrderedCommRing.mul_nonneg h h
  | inr h =>
    have hn : 0 ≤ -a := neg_nonneg_of_le_zero h
    have hp := OrderedCommRing.mul_nonneg hn hn
    rw [neg_mul_neg'] at hp
    exact hp

theorem mul_le_mul_of_nonneg_right' {a b c : R} (hc : 0 ≤ c) (h : a ≤ b) : a * c ≤ b * c := by
  apply le_of_sub_nonneg
  rw [← sub_mul']
  exact OrderedCommRing.mul_nonneg (sub_nonneg_of_le h) hc

theorem mul_le_mul_of_nonneg_left' {a b c : R} (hc : 0 ≤ c) (h : a ≤ b) : c * a ≤ c * b := by
  rw [OrderedCommRing.mul_comm c a, OrderedCommRing.mul_comm c b]
  exact mul_le_mul_of_nonneg_right' hc h

theorem le_of_two_mul_le {a b : R} (h : a + a ≤ b + b) : a ≤ b := by
  cases OrderedCommRing.le_total a b with
  | inl hab => exact hab
  | inr hba =>
    have h1 : b + b ≤ a + b := add_le_add_right' hba b
    have h2 : a + b ≤ a + a := OrderedCommRing.add_le_add_left hba a
    have h3 : a + b = a + a :=
      OrderedCommRing.le_antisymm h2 (OrderedCommRing.le_trans h h1)
    have h4 : b = a := add_left_cancel' h3
    rw [h4]
    exact OrderedCommRing.le_refl a

theorem zero_le_of_two_mul_nonneg {a : R} (h : 0 ≤ a + a) : 0 ≤ a := by
  apply le_of_two_mul_le
  rw [OrderedCommRing.zero_add]
  exact h

/-- `2` written purely with addition (works in any `OrderedCommRing`). -/
def twoOf (R : Type u) [OrderedCommRing R] : R := (1 : R) + (1 : R)

theorem twoOf_mul (a : R) : twoOf R * a = a + a := by
  unfold twoOf
  rw [add_mul', OrderedCommRing.one_mul]

theorem mul_twoOf (a : R) : a * twoOf R = a + a := by
  rw [OrderedCommRing.mul_comm, twoOf_mul]

theorem twoOf_nonneg : (0 : R) ≤ twoOf R :=
  add_nonneg' OrderedCommRing.zero_le_one OrderedCommRing.zero_le_one

/-- Natural-number cast into an `OrderedCommRing`. -/
def natCastR (R : Type u) [OrderedCommRing R] : Nat → R
  | 0 => 0
  | n + 1 => natCastR R n + 1

theorem natCastR_nonneg (n : Nat) : (0 : R) ≤ natCastR R n := by
  induction n with
  | zero => exact OrderedCommRing.le_refl 0
  | succ k ih => exact add_nonneg' ih OrderedCommRing.zero_le_one

theorem natCastR_succ_ge_one (k : Nat) : (1 : R) ≤ natCastR R (k + 1) := by
  simp only [natCastR]
  have h := OrderedCommRing.add_le_add_left (natCastR_nonneg (R := R) k) (1 : R)
  rw [add_zero'] at h
  rwa [OrderedCommRing.add_comm] at h

theorem le_of_mul_sub_nonneg_of_ge_one {c t : R} (hc : (1 : R) ≤ c) (h : 0 ≤ c * (t - c)) :
    c ≤ t := by
  cases OrderedCommRing.le_total c t with
  | inl hle => exact hle
  | inr hge =>
    have hct : 0 ≤ c - t := sub_nonneg_of_le hge
    have h1 : c - t ≤ c * (c - t) := by
      have := mul_le_mul_of_nonneg_right' hct hc
      rwa [OrderedCommRing.one_mul] at this
    have h2 : c * (c - t) ≤ 0 := by
      have hneg : c * (c - t) = -(c * (t - c)) := by
        rw [← mul_neg', neg_sub']
      rw [hneg]
      exact le_zero_of_neg_nonneg (by rwa [neg_neg'])
    have hzero : c - t = 0 := OrderedCommRing.le_antisymm (OrderedCommRing.le_trans h1 h2) hct
    have heq : c = t := by
      have := congrArg (fun x => x + t) hzero
      simp only [OrderedCommRing.sub_eq_add_neg, OrderedCommRing.add_assoc,
                 neg_add_cancel', add_zero', OrderedCommRing.zero_add] at this
      exact this
    rw [heq]
    exact OrderedCommRing.le_refl t

end RingLemmas

section FieldLemmas

variable {R : Type u} [OrderedField R]

theorem twoOf_ne_zero : twoOf R ≠ (0 : R) := by
  intro h
  have h1 : (0 : R) ≤ (1 : R) := OrderedCommRing.zero_le_one
  have h2 : (1 : R) ≤ (1 : R) + (1 : R) := by
    have := OrderedCommRing.add_le_add_left h1 (1 : R)
    rw [add_zero'] at this
    exact this
  have h3 : (1 : R) ≤ 0 := by rw [← h]; exact h2
  exact OrderedField.zero_ne_one (OrderedCommRing.le_antisymm h1 h3)

theorem inv_mul_cancel' {a : R} (ha : a ≠ 0) : a⁻¹ * a = 1 := by
  rw [OrderedCommRing.mul_comm]
  exact OrderedField.mul_inv_cancel ha

theorem mul_ne_zero' {a b : R} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro h
  have h1 : a⁻¹ * (a * b) = 0 := by rw [h, mul_zero']
  rw [← OrderedCommRing.mul_assoc, inv_mul_cancel' ha, OrderedCommRing.one_mul] at h1
  exact hb h1

end FieldLemmas

section ConcreteInstances

/-- Concrete `OrderedCommRing` instance for `Int`. -/
instance instOrderedCommRingInt : OrderedCommRing Int where
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg_cancel := Int.add_right_neg
  sub_eq_add_neg := fun _ _ => Int.sub_eq_add_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  mul_add := Int.mul_add
  le_refl := Int.le_refl
  le_trans := Int.le_trans
  le_antisymm := Int.le_antisymm
  le_total := Int.le_total
  add_le_add_left := fun h c => Int.add_le_add_left h c
  mul_nonneg := fun ha hb => Int.mul_nonneg ha hb
  zero_le_one := by decide

private theorem rat_zero_le_one : (0 : Rat) ≤ 1 := by decide

/-- Concrete `OrderedCommRing` instance for `Rat`. -/
instance instOrderedCommRingRat : OrderedCommRing Rat where
  add_assoc := Rat.add_assoc
  add_comm := Rat.add_comm
  zero_add := Rat.zero_add
  add_neg_cancel := Rat.add_neg_cancel
  sub_eq_add_neg := Rat.sub_eq_add_neg
  mul_assoc := Rat.mul_assoc
  mul_comm := Rat.mul_comm
  one_mul := Rat.one_mul
  mul_add := Rat.mul_add
  le_refl := fun _ => Rat.le_refl
  le_trans := fun h1 h2 => Rat.le_trans h1 h2
  le_antisymm := fun h1 h2 => Rat.le_antisymm h1 h2
  le_total := fun _ _ => Rat.le_total
  add_le_add_left := fun h _ => (Rat.add_le_add_left).mpr h
  mul_nonneg := fun ha hb => Rat.mul_nonneg ha hb
  zero_le_one := rat_zero_le_one

/-- Concrete `OrderedField` instance for `Rat`. -/
instance instOrderedFieldRat : OrderedField Rat where
  mul_inv_cancel := fun h => Rat.mul_inv_cancel _ h
  zero_ne_one := by decide
  inv_nonneg := fun {a} ha => by
    by_cases hz : a = 0
    · rw [hz, Rat.inv_zero]; decide
    · cases (Rat.le_total (a := 0) (b := a⁻¹)) with
      | inl h => exact h
      | inr h =>
        have hdiff : 0 ≤ a * (0 - a⁻¹) :=
          Rat.mul_nonneg ha (by
            have h1 := (Rat.add_le_add_left (c := -a⁻¹)).mpr h
            rw [Rat.add_comm (-a⁻¹) a⁻¹, Rat.add_neg_cancel, Rat.add_zero] at h1
            rw [Rat.sub_eq_add_neg, Rat.zero_add]
            exact h1)
        rw [Rat.sub_eq_add_neg, Rat.zero_add, Rat.mul_neg, Rat.mul_inv_cancel a hz] at hdiff
        have h10 : (1 : Rat) ≤ 0 := by
          have h1 := (Rat.add_le_add_left (c := (1 : Rat))).mpr hdiff
          rw [Rat.add_zero, Rat.add_neg_cancel] at h1
          exact h1
        exact absurd (Rat.le_antisymm rat_zero_le_one h10) (by decide)

end ConcreteInstances

/-! ## 2. Finite Sums Over Lists (`sumL`) -/

section SumL

variable {α : Type u} {β : Type v} {R : Type w} [OrderedCommRing R]

/-- Sum of `f` over a list `xs` of indices (uniform across `Fin n`, products, and sums). -/
def sumL (xs : List α) (f : α → R) : R :=
  match xs with
  | [] => 0
  | a :: as => f a + sumL as f

@[simp] theorem sumL_nil (f : α → R) : sumL [] f = 0 := rfl
@[simp] theorem sumL_cons (a : α) (as : List α) (f : α → R) :
    sumL (a :: as) f = f a + sumL as f := rfl

theorem sumL_congr (xs : List α) {f g : α → R} (h : ∀ a ∈ xs, f a = g a) :
    sumL xs f = sumL xs g := by
  induction xs with
  | nil => rfl
  | cons a as ih =>
    simp only [sumL_cons]
    rw [h a (List.mem_cons_self ..), ih (fun x hx => h x (List.mem_cons_of_mem a hx))]

theorem sumL_zero (xs : List α) : sumL xs (fun _ => (0 : R)) = 0 := by
  induction xs with
  | nil => rfl
  | cons _ as ih => simp [ih, OrderedCommRing.zero_add]

theorem sumL_add (xs : List α) (f g : α → R) :
    sumL xs (fun a => f a + g a) = sumL xs f + sumL xs g := by
  induction xs with
  | nil => simp [OrderedCommRing.zero_add]
  | cons a as ih =>
    simp only [sumL_cons, ih]
    calc (f a + g a) + (sumL as f + sumL as g)
        = f a + (g a + (sumL as f + sumL as g)) := OrderedCommRing.add_assoc _ _ _
      _ = f a + (sumL as f + (g a + sumL as g)) := by
            congr 1
            exact add_left_comm' (g a) (sumL as f) (sumL as g)
      _ = (f a + sumL as f) + (g a + sumL as g) := (OrderedCommRing.add_assoc _ _ _).symm

theorem sumL_neg (xs : List α) (f : α → R) :
    sumL xs (fun a => -f a) = -sumL xs f := by
  induction xs with
  | nil => simp [neg_zero']
  | cons a as ih =>
    simp only [sumL_cons, ih, neg_add']

theorem sumL_sub (xs : List α) (f g : α → R) :
    sumL xs (fun a => f a - g a) = sumL xs f - sumL xs g := by
  simp only [OrderedCommRing.sub_eq_add_neg, sumL_add, sumL_neg]

theorem sumL_mul_left (xs : List α) (c : R) (f : α → R) :
    sumL xs (fun a => c * f a) = c * sumL xs f := by
  induction xs with
  | nil => simp [mul_zero']
  | cons a as ih =>
    simp only [sumL_cons, ih, OrderedCommRing.mul_add]

theorem sumL_mul_right (xs : List α) (f : α → R) (c : R) :
    sumL xs (fun a => f a * c) = sumL xs f * c := by
  induction xs with
  | nil => simp [zero_mul']
  | cons a as ih =>
    simp only [sumL_cons, ih, add_mul']

theorem sumL_comm (xs : List α) (ys : List β) (f : α → β → R) :
    sumL xs (fun a => sumL ys (fun b => f a b)) =
    sumL ys (fun b => sumL xs (fun a => f a b)) := by
  induction xs with
  | nil => simp [sumL_zero]
  | cons a as ih =>
    simp only [sumL_cons, ih, ← sumL_add]

theorem sumL_nonneg (xs : List α) {f : α → R} (h : ∀ a ∈ xs, 0 ≤ f a) :
    0 ≤ sumL xs f := by
  induction xs with
  | nil => exact OrderedCommRing.le_refl 0
  | cons a as ih =>
    exact add_nonneg' (h a (List.mem_cons_self ..))
      (ih (fun x hx => h x (List.mem_cons_of_mem a hx)))

theorem sumL_append (xs ys : List α) (f : α → R) :
    sumL (xs ++ ys) f = sumL xs f + sumL ys f := by
  induction xs with
  | nil => simp [OrderedCommRing.zero_add]
  | cons a as ih =>
    simp [ih, OrderedCommRing.add_assoc]

theorem sumL_map (xs : List α) (g : α → β) (f : β → R) :
    sumL (xs.map g) f = sumL xs (fun a => f (g a)) := by
  induction xs with
  | nil => rfl
  | cons a as ih => simp [ih]

theorem sumL_flatMap (xs : List α) (g : α → List β) (f : β → R) :
    sumL (xs.flatMap g) f = sumL xs (fun a => sumL (g a) f) := by
  induction xs with
  | nil => rfl
  | cons a as ih =>
    simp [List.flatMap_cons, sumL_append, ih]

theorem sumL_const (xs : List α) (c : R) :
    sumL xs (fun _ => c) = natCastR R xs.length * c := by
  induction xs with
  | nil => simp [natCastR, zero_mul']
  | cons _ as ih =>
    simp only [sumL_cons, ih, List.length_cons, natCastR, add_mul', OrderedCommRing.one_mul,
               OrderedCommRing.add_comm]

theorem sumL_eq_zero_of_not_mem [DecidableEq α] (xs : List α) (a : α) (ha : a ∉ xs) (v : R) :
    sumL xs (fun x => if x = a then v else 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons b bs ih =>
    have hba : b ≠ a := fun h => ha (h ▸ List.mem_cons_self ..)
    have hnot : a ∉ bs := fun h => ha (List.mem_cons_of_mem b h)
    simp [hba, ih hnot, OrderedCommRing.zero_add]

theorem sumL_single [DecidableEq α] {xs : List α} (hnd : xs.Nodup) {a : α} (ha : a ∈ xs) (v : R) :
    sumL xs (fun x => if x = a then v else 0) = v := by
  induction xs with
  | nil => cases ha
  | cons b bs ih =>
    cases hnd with
    | cons hnot hnd' =>
      simp only [sumL_cons]
      by_cases hba : b = a
      · subst hba
        have hz := sumL_eq_zero_of_not_mem bs b (fun hm => hnot b hm rfl) v
        simp [hz, add_zero']
      · have hab : a ∈ bs := by
          cases ha with
          | head => exact absurd rfl hba
          | tail _ h => exact h
        simp [hba, ih hnd' hab, OrderedCommRing.zero_add]

theorem sumL_single_rev [DecidableEq α] {xs : List α} (hnd : xs.Nodup) {a : α} (ha : a ∈ xs) (v : R) :
    sumL xs (fun x => if a = x then v else 0) = v := by
  rw [sumL_congr xs (g := fun x => if x = a then v else 0) (fun x _ => by
    by_cases h : x = a
    · subst h; simp
    · have h' : a ≠ x := fun hax => h hax.symm
      simp [h, h'])]
  exact sumL_single hnd ha v

/-- Cartesian product list `xs × ys`. -/
def prodList (xs : List α) (ys : List β) : List (α × β) :=
  xs.flatMap (fun a => ys.map (fun b => (a, b)))

theorem sumL_prodList (xs : List α) (ys : List β) (f : α × β → R) :
    sumL (prodList xs ys) f = sumL xs (fun a => sumL ys (fun b => f (a, b))) := by
  simp [prodList, sumL_flatMap, sumL_map]

theorem mem_prodList {xs : List α} {ys : List β} {p : α × β} :
    p ∈ prodList xs ys ↔ p.1 ∈ xs ∧ p.2 ∈ ys := by
  simp [prodList, List.mem_flatMap, List.mem_map]
  constructor
  · rintro ⟨a, ha, b, hb, h⟩; cases h; exact ⟨ha, hb⟩
  · rintro ⟨h1, h2⟩; exact ⟨p.1, h1, p.2, h2, rfl⟩

/-- Disjoint-union list `xs ⊕ ys`. -/
def sumList (xs : List α) (ys : List β) : List (α ⊕ β) :=
  xs.map Sum.inl ++ ys.map Sum.inr

theorem sumL_sumList (xs : List α) (ys : List β) (f : α ⊕ β → R) :
    sumL (sumList xs ys) f = sumL xs (fun a => f (Sum.inl a)) + sumL ys (fun b => f (Sum.inr b)) := by
  simp [sumList, sumL_append, sumL_map]

theorem mem_sumList {xs : List α} {ys : List β} {x : α ⊕ β} :
    x ∈ sumList xs ys ↔ match x with | Sum.inl a => a ∈ xs | Sum.inr b => b ∈ ys := by
  cases x <;> simp [sumList, List.mem_append, List.mem_map]

/-- Predicate expressing that `xs` enumerates every element of `α` without duplicates. -/
structure FullEnum (α : Type u) (xs : List α) : Prop where
  nodup : xs.Nodup
  mem_all : ∀ a : α, a ∈ xs

theorem nodup_prodList {xs : List α} {ys : List β} (hx : xs.Nodup) (hy : ys.Nodup) :
    (prodList xs ys).Nodup := by
  unfold prodList
  induction xs with
  | nil => exact List.Pairwise.nil
  | cons a as ih =>
    cases hx with
    | cons hnot hx' =>
      rw [List.flatMap_cons, List.nodup_append]
      refine ⟨?_, ih hx', ?_⟩
      · exact List.Pairwise.map (fun b => (a, b)) (fun _ _ hne heq => hne (Prod.mk.inj heq).2) hy
      · intro p hp1 q hp2 heq
        subst heq
        simp only [List.mem_map] at hp1
        rcases hp1 with ⟨b, _, rfl⟩
        rw [List.mem_flatMap] at hp2
        rcases hp2 with ⟨a', ha', hb'⟩
        simp only [List.mem_map] at hb'
        rcases hb' with ⟨b', _, heq2⟩
        exact hnot a' ha' (Prod.mk.inj heq2).1.symm

theorem nodup_sumList {xs : List α} {ys : List β} (hx : xs.Nodup) (hy : ys.Nodup) :
    (sumList xs ys).Nodup := by
  unfold sumList
  rw [List.nodup_append]
  refine ⟨List.Pairwise.map Sum.inl (fun _ _ hne heq => hne (Sum.inl.inj heq)) hx,
          List.Pairwise.map Sum.inr (fun _ _ hne heq => hne (Sum.inr.inj heq)) hy, ?_⟩
  intro x hx1 y hy2 hxy
  subst hxy
  simp only [List.mem_map] at hx1 hy2
  rcases hx1 with ⟨_, _, rfl⟩
  rcases hy2 with ⟨_, _, h⟩
  cases h

theorem FullEnum.prod {xs : List α} {ys : List β} (hx : FullEnum α xs) (hy : FullEnum β ys) :
    FullEnum (α × β) (prodList xs ys) where
  nodup := nodup_prodList hx.nodup hy.nodup
  mem_all p := mem_prodList.mpr ⟨hx.mem_all p.1, hy.mem_all p.2⟩

theorem FullEnum.sum {xs : List α} {ys : List β} (hx : FullEnum α xs) (hy : FullEnum β ys) :
    FullEnum (α ⊕ β) (sumList xs ys) where
  nodup := nodup_sumList hx.nodup hy.nodup
  mem_all x := by
    cases x with
    | inl a => exact mem_sumList.mpr (hx.mem_all a)
    | inr b => exact mem_sumList.mpr (hy.mem_all b)

/-- Canonical `FullEnum` list for `Fin n`. -/
def finList (n : Nat) : List (Fin n) := List.finRange n

private theorem finRange_nodup (n : Nat) : (List.finRange n).Nodup := by
  induction n with
  | zero => simp [List.finRange]
  | succ k ih =>
    rw [List.finRange_succ]
    refine List.Pairwise.cons ?_ (List.Pairwise.map Fin.succ (fun _ _ hne heq => hne (Fin.succ_inj.mp heq)) ih)
    intro x hx h0
    rcases List.mem_map.mp hx with ⟨j, _, rfl⟩
    exact Fin.succ_ne_zero j h0.symm

theorem fullEnum_finList (n : Nat) : FullEnum (Fin n) (finList n) where
  nodup := finRange_nodup n
  mem_all := List.mem_finRange

end SumL

/-! ## 3. Matrices, `IsPosCombPSD`, `IsQuadPSD`, and the Schur Product Theorem -/

/-- A square matrix indexed by `α` with entries in `R`. -/
abbrev Mat (α : Type u) (R : Type v) := α → α → R

namespace Mat

variable {α : Type u} {β : Type v} {R : Type w} [OrderedCommRing R]

def zero : Mat α R := fun _ _ => 0
def transpose (A : Mat α R) : Mat α R := fun i j => A j i
def add (A B : Mat α R) : Mat α R := fun i j => A i j + B i j
def neg (A : Mat α R) : Mat α R := fun i j => -A i j
def sub (A B : Mat α R) : Mat α R := fun i j => A i j - B i j
def smul (c : R) (A : Mat α R) : Mat α R := fun i j => c * A i j
def hadamard (A B : Mat α R) : Mat α R := fun i j => A i j * B i j
def kron (A : Mat α R) (B : Mat β R) : Mat (α × β) R :=
  fun p q => A p.1 q.1 * B p.2 q.2
def blockSchur (C : Mat α R) (B : Mat (α × β) R) : Mat (α × β) R :=
  fun p q => C p.1 q.1 * B p q
def allOnes : Mat α R := fun _ _ => 1
def idMat [DecidableEq α] : Mat α R := fun i j => if i = j then 1 else 0
def diagOf [DecidableEq α] (d : α → R) : Mat α R := fun i j => if i = j then d i else 0
def rankOne (u : α → R) : Mat α R := fun i j => u i * u j
def comap (φ : β → α) (A : Mat α R) : Mat β R := fun i j => A (φ i) (φ j)
def congr (xs : List α) (C : α → β → R) (A : Mat α R) : Mat β R :=
  fun j₁ j₂ => sumL xs (fun i₁ => sumL xs (fun i₂ => C i₁ j₁ * A i₁ i₂ * C i₂ j₂))

/-- Schur (Hadamard) power `A^{\circ m}`. -/
def schurPow (A : Mat α R) : Nat → Mat α R
  | 0 => allOnes
  | m + 1 => hadamard (schurPow A m) A

/-- Paulsen `2×2` block matrix `[[P, M], [Mᵀ, Q]]`. -/
def block2 (P M Q : Mat α R) : Mat (α ⊕ α) R
  | Sum.inl i, Sum.inl j => P i j
  | Sum.inl i, Sum.inr j => M i j
  | Sum.inr i, Sum.inl j => M j i
  | Sum.inr i, Sum.inr j => Q i j

def IsSymm (A : Mat α R) : Prop := ∀ i j, A i j = A j i

def quadForm (xs : List α) (A : Mat α R) (x : α → R) : R :=
  sumL xs (fun i => sumL xs (fun j => x i * A i j * x j))

def frobInner (xs : List α) (A B : Mat α R) : R :=
  sumL xs (fun i => sumL xs (fun j => A i j * B i j))

def matTrace (xs : List α) (A : Mat α R) : R :=
  sumL xs (fun i => A i i)

def IsQuadPSD (xs : List α) (A : Mat α R) : Prop :=
  IsSymm A ∧ ∀ x : α → R, 0 ≤ quadForm xs A x

end Mat

/-- **Gram-combination PSD:** `A` is a finite nonnegative linear combination of rank-1
    outer products `∑_r w_r u_r u_rᵀ` with `w_r ≥ 0`.
    Equivalent to real PSD over `ℝ`, while avoiding square roots so every closure theorem
    (Schur product, Kronecker product, unital state compression, congruence) holds verbatim
    over ANY linearly ordered commutative ring `R` (including `ℤ`, `ℚ`, `ℤ[ρ]`, `ℝ`). -/
def IsPosCombPSD {α : Type u} {R : Type w} [OrderedCommRing R] (A : Mat α R) : Prop :=
  ∃ factors : List (R × (α → R)),
    (∀ p ∈ factors, 0 ≤ p.1) ∧
    ∀ i j, A i j = sumL factors (fun p => p.1 * (p.2 i * p.2 j))

section PSDTheorems

variable {α : Type u} {β : Type v} {R : Type w} [OrderedCommRing R]

theorem isPosCombPSD_symm {A : Mat α R} (hA : IsPosCombPSD A) : Mat.IsSymm A := by
  rcases hA with ⟨fs, _, hEq⟩
  intro i j
  rw [hEq i j, hEq j i]
  apply sumL_congr
  intro p _
  rw [OrderedCommRing.mul_comm (p.2 i) (p.2 j)]

theorem isPosCombPSD_diag_nonneg {A : Mat α R} (hA : IsPosCombPSD A) (i : α) : 0 ≤ A i i := by
  rcases hA with ⟨fs, hw, hEq⟩
  rw [hEq i i]
  exact sumL_nonneg fs (fun p hp => OrderedCommRing.mul_nonneg (hw p hp) (sq_nonneg' (p.2 i)))

theorem isPosCombPSD_quadForm_nonneg (xs : List α) {A : Mat α R} (hA : IsPosCombPSD A)
    (x : α → R) : 0 ≤ Mat.quadForm xs A x := by
  rcases hA with ⟨fs, hw, hEq⟩
  unfold Mat.quadForm
  have hrewrite :
      sumL xs (fun i => sumL xs (fun j => x i * A i j * x j)) =
      sumL fs (fun p => p.1 * (sumL xs (fun i => p.2 i * x i) * sumL xs (fun j => p.2 j * x j))) := by
    calc sumL xs (fun i => sumL xs (fun j => x i * A i j * x j))
        = sumL xs (fun i => sumL xs (fun j =>
            x i * sumL fs (fun p => p.1 * (p.2 i * p.2 j)) * x j)) := by
            apply sumL_congr; intro i _; apply sumL_congr; intro j _; rw [hEq i j]
      _ = sumL xs (fun i => sumL xs (fun j =>
            sumL fs (fun p => p.1 * ((p.2 i * x i) * (p.2 j * x j))))) := by
            apply sumL_congr; intro i _; apply sumL_congr; intro j _
            rw [← sumL_mul_left, ← sumL_mul_right]
            apply sumL_congr; intro p _
            calc x i * (p.1 * (p.2 i * p.2 j)) * x j
                = p.1 * (x i * (p.2 i * p.2 j)) * x j := by rw [mul_left_comm']
              _ = p.1 * ((x i * (p.2 i * p.2 j)) * x j) := OrderedCommRing.mul_assoc _ _ _
              _ = p.1 * ((p.2 i * x i) * (p.2 j * x j)) := by
                  congr 1
                  rw [OrderedCommRing.mul_comm (x i), OrderedCommRing.mul_assoc (p.2 i) (p.2 j) (x i),
                      OrderedCommRing.mul_comm (p.2 j) (x i), ← OrderedCommRing.mul_assoc,
                      OrderedCommRing.mul_assoc (p.2 i * x i) (p.2 j) (x j)]
      _ = sumL xs (fun i => sumL fs (fun p =>
            sumL xs (fun j => p.1 * ((p.2 i * x i) * (p.2 j * x j))))) := by
            apply sumL_congr; intro i _; rw [sumL_comm]
      _ = sumL fs (fun p => sumL xs (fun i =>
            sumL xs (fun j => p.1 * ((p.2 i * x i) * (p.2 j * x j))))) := sumL_comm _ _ _
      _ = sumL fs (fun p => p.1 * (sumL xs (fun i => p.2 i * x i) * sumL xs (fun j => p.2 j * x j))) := by
            apply sumL_congr; intro p _
            calc sumL xs (fun i => sumL xs (fun j => p.1 * ((p.2 i * x i) * (p.2 j * x j))))
                = sumL xs (fun i => p.1 * sumL xs (fun j => (p.2 i * x i) * (p.2 j * x j))) := by
                    apply sumL_congr; intro i _; exact sumL_mul_left _ _ _
              _ = p.1 * sumL xs (fun i => sumL xs (fun j => (p.2 i * x i) * (p.2 j * x j))) :=
                    sumL_mul_left _ _ _
              _ = p.1 * (sumL xs (fun i => p.2 i * x i) * sumL xs (fun j => p.2 j * x j)) := by
                    congr 1
                    rw [← sumL_mul_right]
                    apply sumL_congr; intro i _
                    exact sumL_mul_left _ _ _
  rw [hrewrite]
  exact sumL_nonneg fs (fun p hp => OrderedCommRing.mul_nonneg (hw p hp) (sq_nonneg' _))

theorem isPosCombPSD_to_isQuadPSD (xs : List α) {A : Mat α R} (hA : IsPosCombPSD A) :
    Mat.IsQuadPSD xs A :=
  ⟨isPosCombPSD_symm hA, isPosCombPSD_quadForm_nonneg xs hA⟩

/-- Cleared-denominator `2×2` entry inequality from PSD: for any `i, j`,
    `A i j + A i j ≤ A i i + A j j`. Holds directly with ZERO square roots! -/
theorem isQuadPSD_two_entry_le [DecidableEq α] {xs : List α} (hnd : xs.Nodup)
    {A : Mat α R} (hA : Mat.IsQuadPSD xs A) {i j : α} (hi : i ∈ xs) (hj : j ∈ xs) :
    A i j + A i j ≤ A i i + A j j := by
  let x : α → R := fun k => (if k = i then (1 : R) else 0) - (if k = j then (1 : R) else 0)
  have hq : 0 ≤ Mat.quadForm xs A x := hA.2 x
  have heval : Mat.quadForm xs A x = (A i i + A j j) - (A i j + A i j) := by
    unfold Mat.quadForm
    have hinner : ∀ a : α, sumL xs (fun b => A a b * x b) = A a i - A a j := by
      intro a
      calc sumL xs (fun b => A a b * x b)
          = sumL xs (fun b => (if b = i then A a b else 0) - (if b = j then A a b else 0)) := by
              apply sumL_congr; intro b _
              dsimp [x]; rw [mul_sub']
              congr 1
              · by_cases h1 : b = i <;> simp [h1, mul_one', mul_zero']
              · by_cases h2 : b = j <;> simp [h2, mul_one', mul_zero']
        _ = sumL xs (fun b => if b = i then A a i else 0) -
            sumL xs (fun b => if b = j then A a j else 0) := by
              rw [sumL_sub]; congr 1
              · apply sumL_congr; intro b _; by_cases h : b = i
                · subst h; simp
                · simp [h]
              · apply sumL_congr; intro b _; by_cases h : b = j
                · subst h; simp
                · simp [h]
        _ = A a i - A a j := by
              rw [sumL_single hnd hi, sumL_single hnd hj]
    calc sumL xs (fun a => sumL xs (fun b => x a * A a b * x b))
        = sumL xs (fun a => x a * sumL xs (fun b => A a b * x b)) := by
            apply sumL_congr; intro a _
            rw [← sumL_mul_left]
            apply sumL_congr; intro b _
            rw [OrderedCommRing.mul_assoc]
      _ = sumL xs (fun a => x a * (A a i - A a j)) := by
            apply sumL_congr; intro a _; rw [hinner a]
      _ = sumL xs (fun a => (if a = i then A i i - A i j else 0) -
                            (if a = j then A j i - A j j else 0)) := by
            apply sumL_congr; intro a _
            dsimp [x]; rw [sub_mul']
            congr 1
            · by_cases h1 : a = i
              · subst h1; simp [OrderedCommRing.one_mul]
              · simp [h1, zero_mul']
            · by_cases h2 : a = j
              · subst h2; simp [OrderedCommRing.one_mul]
              · simp [h2, zero_mul']
      _ = (A i i - A i j) - (A j i - A j j) := by
            rw [sumL_sub, sumL_single hnd hi, sumL_single hnd hj]
      _ = (A i i + A j j) - (A i j + A i j) := by
            rw [hA.1 j i]
            simp only [OrderedCommRing.sub_eq_add_neg, neg_add', neg_neg', OrderedCommRing.add_assoc]
            congr 1
            rw [OrderedCommRing.add_comm (-(A i j)) (A j j), ← OrderedCommRing.add_assoc,
                OrderedCommRing.add_comm (-(A i j)) (A j j), OrderedCommRing.add_assoc]
  rw [heval] at hq
  exact le_of_sub_nonneg hq

/-- Entrywise Cauchy–Schwarz `(A i j)² ≤ A i i · A j j` for every `IsPosCombPSD` matrix
    (exact symmetrized Lagrange identity on `factors`, zero division!). -/
theorem isPosCombPSD_entry_cs {A : Mat α R} (hA : IsPosCombPSD A) (i j : α) :
    A i j * A i j ≤ A i i * A j j := by
  rcases hA with ⟨fs, hw, hEq⟩
  rw [hEq i j, hEq i i, hEq j j]
  apply le_of_sub_nonneg
  have hlagrange :
      sumL fs (fun p => p.1 * (p.2 i * p.2 i)) * sumL fs (fun q => q.1 * (q.2 j * q.2 j)) -
      sumL fs (fun p => p.1 * (p.2 i * p.2 j)) * sumL fs (fun q => q.1 * (q.2 i * q.2 j)) =
      sumL fs (fun p => sumL fs (fun q =>
        (p.1 * q.1) * ((p.2 i * q.2 j - p.2 j * q.2 i) * (p.2 i * q.2 j)))) := by
    rw [← sumL_mul_right, ← sumL_mul_right, ← sumL_sub]
    apply sumL_congr; intro p _
    rw [← sumL_mul_left, ← sumL_mul_left, ← sumL_sub]
    apply sumL_congr; intro q _
    rw [sub_mul']
    have h1 : p.1 * (p.2 i * p.2 i) * (q.1 * (q.2 j * q.2 j)) =
        p.1 * q.1 * (p.2 i * q.2 j * (p.2 i * q.2 j)) := by
      simp only [OrderedCommRing.mul_assoc]
      rw [mul_left_comm' (p.2 i) q.1, mul_left_comm' (p.2 i) q.1]
      congr 1; congr 1
      rw [mul_left_comm' (p.2 i) (q.2 j)]
    have h2 : p.1 * (p.2 i * p.2 j) * (q.1 * (q.2 i * q.2 j)) =
        p.1 * q.1 * (p.2 j * q.2 i * (p.2 i * q.2 j)) := by
      simp only [OrderedCommRing.mul_assoc]
      rw [mul_left_comm' (p.2 j) q.1, mul_left_comm' (p.2 i) q.1]
      congr 1; congr 1
      rw [mul_left_comm' (p.2 i) (p.2 j)]
      congr 1
      exact mul_left_comm' (p.2 i) (q.2 i) (q.2 j)
    rw [h1, h2, ← mul_sub']
  have h2eq :
      (sumL fs (fun p => p.1 * (p.2 i * p.2 i)) * sumL fs (fun q => q.1 * (q.2 j * q.2 j)) -
       sumL fs (fun p => p.1 * (p.2 i * p.2 j)) * sumL fs (fun q => q.1 * (q.2 i * q.2 j))) +
      (sumL fs (fun p => p.1 * (p.2 i * p.2 i)) * sumL fs (fun q => q.1 * (q.2 j * q.2 j)) -
       sumL fs (fun p => p.1 * (p.2 i * p.2 j)) * sumL fs (fun q => q.1 * (q.2 i * q.2 j))) =
      sumL fs (fun p => sumL fs (fun q =>
        (p.1 * q.1) * ((p.2 i * q.2 j - p.2 j * q.2 i) * (p.2 i * q.2 j - p.2 j * q.2 i)))) := by
    conv => lhs; rw [hlagrange]
    have hswap :
        sumL fs (fun p => sumL fs (fun q =>
          (p.1 * q.1) * ((p.2 i * q.2 j - p.2 j * q.2 i) * (p.2 i * q.2 j)))) =
        sumL fs (fun p => sumL fs (fun q =>
          (p.1 * q.1) * ((p.2 j * q.2 i - p.2 i * q.2 j) * (p.2 j * q.2 i)))) := by
      rw [sumL_comm]
      apply sumL_congr; intro p _; apply sumL_congr; intro q _
      rw [OrderedCommRing.mul_comm q.1 p.1,
          OrderedCommRing.mul_comm (q.2 i) (p.2 j),
          OrderedCommRing.mul_comm (q.2 j) (p.2 i)]
    conv => lhs; arg 2; rw [hswap]
    rw [← sumL_add]
    apply sumL_congr; intro p _
    rw [← sumL_add]
    apply sumL_congr; intro q _
    rw [← OrderedCommRing.mul_add]
    congr 1
    have hneg : p.2 j * q.2 i - p.2 i * q.2 j = -(p.2 i * q.2 j - p.2 j * q.2 i) :=
      (neg_sub' _ _).symm
    rw [hneg, neg_mul', ← OrderedCommRing.sub_eq_add_neg, ← mul_sub']
  apply zero_le_of_two_mul_nonneg
  rw [h2eq]
  exact sumL_nonneg fs (fun p hp =>
    sumL_nonneg fs (fun q hq =>
      OrderedCommRing.mul_nonneg
        (OrderedCommRing.mul_nonneg (hw p hp) (hw q hq))
        (sq_nonneg' _)))

theorem isPosCombPSD_zero : IsPosCombPSD (Mat.zero : Mat α R) :=
  ⟨[], fun _ h => False.elim (by cases h), fun _ _ => rfl⟩

theorem isPosCombPSD_rankOne (u : α → R) : IsPosCombPSD (Mat.rankOne u) :=
  ⟨[(1, u)],
   fun p hp => by
     simp only [List.mem_singleton] at hp; rw [hp]; exact OrderedCommRing.zero_le_one,
   fun i j => by simp [Mat.rankOne, OrderedCommRing.one_mul, add_zero']⟩

theorem isPosCombPSD_allOnes : IsPosCombPSD (Mat.allOnes : Mat α R) := by
  have h : (Mat.allOnes : Mat α R) = Mat.rankOne (fun _ => 1) := by
    funext i j; simp [Mat.allOnes, Mat.rankOne, OrderedCommRing.one_mul]
  rw [h]; exact isPosCombPSD_rankOne _

theorem isPosCombPSD_add {A B : Mat α R} (hA : IsPosCombPSD A) (hB : IsPosCombPSD B) :
    IsPosCombPSD (Mat.add A B) := by
  rcases hA with ⟨fA, hwA, hEqA⟩
  rcases hB with ⟨fB, hwB, hEqB⟩
  refine ⟨fA ++ fB, ?_, ?_⟩
  · intro p hp
    cases List.mem_append.mp hp with
    | inl h => exact hwA p h
    | inr h => exact hwB p h
  · intro i j
    simp [Mat.add, sumL_append, hEqA i j, hEqB i j]

theorem isPosCombPSD_smul {c : R} (hc : 0 ≤ c) {A : Mat α R} (hA : IsPosCombPSD A) :
    IsPosCombPSD (Mat.smul c A) := by
  rcases hA with ⟨fs, hw, hEq⟩
  refine ⟨fs.map (fun p => (c * p.1, p.2)), ?_, ?_⟩
  · intro q hq
    rcases List.mem_map.mp hq with ⟨p, hp, rfl⟩
    exact OrderedCommRing.mul_nonneg hc (hw p hp)
  · intro i j
    simp only [Mat.smul, sumL_map, hEq i j, ← sumL_mul_left]
    apply sumL_congr; intro p _
    exact (OrderedCommRing.mul_assoc c p.1 (p.2 i * p.2 j)).symm

theorem isPosCombPSD_comap (φ : β → α) {A : Mat α R} (hA : IsPosCombPSD A) :
    IsPosCombPSD (Mat.comap φ A) := by
  rcases hA with ⟨fs, hw, hEq⟩
  refine ⟨fs.map (fun p => (p.1, fun b => p.2 (φ b))), ?_, ?_⟩
  · intro q hq
    rcases List.mem_map.mp hq with ⟨p, hp, rfl⟩
    exact hw p hp
  · intro i j
    simp [Mat.comap, sumL_map, hEq (φ i) (φ j)]

theorem isPosCombPSD_diagOf [DecidableEq α] {xs : List α} (hE : FullEnum α xs)
    {d : α → R} (hd : ∀ i, 0 ≤ d i) : IsPosCombPSD (Mat.diagOf d) := by
  refine ⟨xs.map (fun k => (d k, fun i => if i = k then (1 : R) else 0)), ?_, ?_⟩
  · intro q hq
    rcases List.mem_map.mp hq with ⟨k, _, rfl⟩
    exact hd k
  · intro i j
    rw [sumL_map]
    unfold Mat.diagOf
    have hsimp :
        sumL xs (fun k => d k * ((if i = k then (1 : R) else 0) * (if j = k then (1 : R) else 0))) =
        sumL xs (fun k => if i = k then (if j = i then d i else 0) else 0) := by
      apply sumL_congr; intro k _
      by_cases h1 : i = k
      · subst h1
        by_cases h2 : j = i <;> simp [h2, mul_one', mul_zero']
      · simp [h1, zero_mul', mul_zero']
    rw [hsimp, sumL_single_rev hE.nodup (hE.mem_all i)]
    by_cases hij : i = j
    · subst hij; simp
    · have hji : j ≠ i := fun h => hij h.symm
      simp [hij, hji]

theorem isPosCombPSD_idMat [DecidableEq α] {xs : List α} (hE : FullEnum α xs) :
    IsPosCombPSD (Mat.idMat : Mat α R) := by
  have h : (Mat.idMat : Mat α R) = Mat.diagOf (fun _ => 1) := by
    funext i j; simp [Mat.idMat, Mat.diagOf]
  rw [h]
  exact isPosCombPSD_diagOf hE (fun _ => OrderedCommRing.zero_le_one)

/-- Congruence `Cᵀ A C` preserves `IsPosCombPSD`. -/
theorem isPosCombPSD_congr (xs : List α) (C : α → β → R) {A : Mat α R} (hA : IsPosCombPSD A) :
    IsPosCombPSD (Mat.congr xs C A) := by
  rcases hA with ⟨fs, hw, hEq⟩
  refine ⟨fs.map (fun p => (p.1, fun j => sumL xs (fun i => p.2 i * C i j))), ?_, ?_⟩
  · intro q hq
    rcases List.mem_map.mp hq with ⟨p, hp, rfl⟩
    exact hw p hp
  · intro j₁ j₂
    unfold Mat.congr
    rw [sumL_map]
    calc sumL xs (fun i₁ => sumL xs (fun i₂ => C i₁ j₁ * A i₁ i₂ * C i₂ j₂))
        = sumL xs (fun i₁ => sumL xs (fun i₂ =>
            sumL fs (fun p => p.1 * ((p.2 i₁ * C i₁ j₁) * (p.2 i₂ * C i₂ j₂))))) := by
            apply sumL_congr; intro i₁ _; apply sumL_congr; intro i₂ _
            rw [hEq i₁ i₂, ← sumL_mul_left, ← sumL_mul_right]
            apply sumL_congr; intro p _
            calc C i₁ j₁ * (p.1 * (p.2 i₁ * p.2 i₂)) * C i₂ j₂
                = p.1 * (C i₁ j₁ * (p.2 i₁ * p.2 i₂)) * C i₂ j₂ := by rw [mul_left_comm']
              _ = p.1 * ((C i₁ j₁ * (p.2 i₁ * p.2 i₂)) * C i₂ j₂) := OrderedCommRing.mul_assoc _ _ _
              _ = p.1 * ((p.2 i₁ * C i₁ j₁) * (p.2 i₂ * C i₂ j₂)) := by
                  congr 1
                  rw [OrderedCommRing.mul_comm (C i₁ j₁), OrderedCommRing.mul_assoc (p.2 i₁) (p.2 i₂),
                      OrderedCommRing.mul_comm (p.2 i₂) (C i₁ j₁), ← OrderedCommRing.mul_assoc,
                      OrderedCommRing.mul_assoc (p.2 i₁ * C i₁ j₁)]
      _ = sumL xs (fun i₁ => sumL fs (fun p =>
            sumL xs (fun i₂ => p.1 * ((p.2 i₁ * C i₁ j₁) * (p.2 i₂ * C i₂ j₂))))) := by
            apply sumL_congr; intro i₁ _; rw [sumL_comm]
      _ = sumL fs (fun p => sumL xs (fun i₁ =>
            sumL xs (fun i₂ => p.1 * ((p.2 i₁ * C i₁ j₁) * (p.2 i₂ * C i₂ j₂))))) := sumL_comm _ _ _
      _ = sumL fs (fun p => p.1 * (sumL xs (fun i₁ => p.2 i₁ * C i₁ j₁) *
                                    sumL xs (fun i₂ => p.2 i₂ * C i₂ j₂))) := by
            apply sumL_congr; intro p _
            calc sumL xs (fun i₁ => sumL xs (fun i₂ => p.1 * ((p.2 i₁ * C i₁ j₁) * (p.2 i₂ * C i₂ j₂))))
                = sumL xs (fun i₁ => p.1 * sumL xs (fun i₂ => (p.2 i₁ * C i₁ j₁) * (p.2 i₂ * C i₂ j₂))) := by
                    apply sumL_congr; intro i₁ _; exact sumL_mul_left _ _ _
              _ = p.1 * sumL xs (fun i₁ => sumL xs (fun i₂ => (p.2 i₁ * C i₁ j₁) * (p.2 i₂ * C i₂ j₂))) :=
                    sumL_mul_left _ _ _
              _ = p.1 * (sumL xs (fun i₁ => p.2 i₁ * C i₁ j₁) * sumL xs (fun i₂ => p.2 i₂ * C i₂ j₂)) := by
                    congr 1
                    rw [← sumL_mul_right]
                    apply sumL_congr; intro i₁ _
                    exact sumL_mul_left _ _ _

/-- **The Schur Product Theorem** (purely algebraic, zero spectral theorem):
    The Hadamard / Schur product `A ∘ B` of two `IsPosCombPSD` matrices is `IsPosCombPSD`,
    with explicit tensor-product rank-1 factor witness `(w_p · w_q, u_p ∘ v_q)`. -/
theorem schur_product_isPosCombPSD {A B : Mat α R}
    (hA : IsPosCombPSD A) (hB : IsPosCombPSD B) :
    IsPosCombPSD (Mat.hadamard A B) := by
  rcases hA with ⟨fA, hwA, hEqA⟩
  rcases hB with ⟨fB, hwB, hEqB⟩
  refine ⟨fA.flatMap (fun p => fB.map (fun q => (p.1 * q.1, fun i => p.2 i * q.2 i))), ?_, ?_⟩
  · intro r hr
    rcases List.mem_flatMap.mp hr with ⟨p, hp, hr'⟩
    rcases List.mem_map.mp hr' with ⟨q, hq, rfl⟩
    exact OrderedCommRing.mul_nonneg (hwA p hp) (hwB q hq)
  · intro i j
    unfold Mat.hadamard
    rw [hEqA i j, hEqB i j, sumL_flatMap, ← sumL_mul_right]
    apply sumL_congr; intro p _
    rw [sumL_map, ← sumL_mul_left]
    apply sumL_congr; intro q _
    calc p.1 * (p.2 i * p.2 j) * (q.1 * (q.2 i * q.2 j))
        = (p.1 * q.1) * ((p.2 i * p.2 j) * (q.2 i * q.2 j)) := by
            rw [OrderedCommRing.mul_assoc p.1, mul_left_comm' (p.2 i * p.2 j) q.1,
                ← OrderedCommRing.mul_assoc p.1 q.1]
      _ = (p.1 * q.1) * ((p.2 i * q.2 i) * (p.2 j * q.2 j)) := by
            congr 1
            rw [OrderedCommRing.mul_assoc (p.2 i), mul_left_comm' (p.2 j) (q.2 i),
                ← OrderedCommRing.mul_assoc (p.2 i) (q.2 i)]

/-- Arbitrary Schur powers `A^{\circ m}` preserve `IsPosCombPSD` for every `m : Nat`. -/
theorem schurPow_isPosCombPSD {A : Mat α R} (hA : IsPosCombPSD A) (m : Nat) :
    IsPosCombPSD (Mat.schurPow A m) := by
  induction m with
  | zero => exact isPosCombPSD_allOnes
  | succ k ih => exact schur_product_isPosCombPSD ih hA

/-- **Kronecker Product Positivity:** `A ⊗ B` preserves `IsPosCombPSD`. -/
theorem kron_isPosCombPSD {A : Mat α R} {B : Mat β R}
    (hA : IsPosCombPSD A) (hB : IsPosCombPSD B) :
    IsPosCombPSD (Mat.kron A B) := by
  rcases hA with ⟨fA, hwA, hEqA⟩
  rcases hB with ⟨fB, hwB, hEqB⟩
  refine ⟨fA.flatMap (fun p => fB.map (fun q => (p.1 * q.1, fun x => p.2 x.1 * q.2 x.2))), ?_, ?_⟩
  · intro r hr
    rcases List.mem_flatMap.mp hr with ⟨p, hp, hr'⟩
    rcases List.mem_map.mp hr' with ⟨q, hq, rfl⟩
    exact OrderedCommRing.mul_nonneg (hwA p hp) (hwB q hq)
  · intro x y
    unfold Mat.kron
    rw [hEqA x.1 y.1, hEqB x.2 y.2, sumL_flatMap, ← sumL_mul_right]
    apply sumL_congr; intro p _
    rw [sumL_map, ← sumL_mul_left]
    apply sumL_congr; intro q _
    calc p.1 * (p.2 x.1 * p.2 y.1) * (q.1 * (q.2 x.2 * q.2 y.2))
        = (p.1 * q.1) * ((p.2 x.1 * p.2 y.1) * (q.2 x.2 * q.2 y.2)) := by
            rw [OrderedCommRing.mul_assoc p.1, mul_left_comm' (p.2 x.1 * p.2 y.1) q.1,
                ← OrderedCommRing.mul_assoc p.1 q.1]
      _ = (p.1 * q.1) * ((p.2 x.1 * q.2 x.2) * (p.2 y.1 * q.2 y.2)) := by
            congr 1
            rw [OrderedCommRing.mul_assoc (p.2 x.1), mul_left_comm' (p.2 y.1) (q.2 x.2),
                ← OrderedCommRing.mul_assoc (p.2 x.1) (q.2 x.2)]

/-- Blockwise scalar Schur multiplication `(C ⊗ J_K) ∘ B` preserves `IsPosCombPSD`. -/
theorem blockSchur_isPosCombPSD {C : Mat α R} {B : Mat (α × β) R}
    (hC : IsPosCombPSD C) (hB : IsPosCombPSD B) :
    IsPosCombPSD (Mat.blockSchur C B) := by
  have h : Mat.blockSchur C B = Mat.hadamard (Mat.kron C (Mat.allOnes : Mat β R)) B := by
    funext p q
    simp [Mat.blockSchur, Mat.hadamard, Mat.kron, Mat.allOnes, mul_one']
  rw [h]
  exact schur_product_isPosCombPSD (kron_isPosCombPSD hC isPosCombPSD_allOnes) hB

/-- **Fejér Self-Duality:** For any two `IsPosCombPSD` matrices `A, B`, `0 ≤ ⟨A, B⟩_F`. -/
theorem isPosCombPSD_frobInner_nonneg (xs : List α) {A B : Mat α R}
    (hA : IsPosCombPSD A) (hB : IsPosCombPSD B) : 0 ≤ Mat.frobInner xs A B := by
  have h := isPosCombPSD_quadForm_nonneg xs (schur_product_isPosCombPSD hA hB) (fun _ => 1)
  unfold Mat.quadForm Mat.hadamard at h
  unfold Mat.frobInner
  have hEq : sumL xs (fun i => sumL xs (fun j => A i j * B i j)) =
      sumL xs (fun i => sumL xs (fun j => (1 : R) * (A i j * B i j) * 1)) := by
    apply sumL_congr; intro i _; apply sumL_congr; intro j _
    simp [OrderedCommRing.one_mul, mul_one']
  rw [hEq]
  exact h

/-- `IsPosCombPSD (A - B)` gives `⟨B, X⟩_F ≤ ⟨A, X⟩_F` for every `IsPosCombPSD` matrix `X`. -/
theorem frobInner_le_of_sub_psd (xs : List α) {A B X : Mat α R}
    (hAB : IsPosCombPSD (Mat.sub A B)) (hX : IsPosCombPSD X) :
    Mat.frobInner xs B X ≤ Mat.frobInner xs A X := by
  apply le_of_sub_nonneg
  have hEq : Mat.frobInner xs A X - Mat.frobInner xs B X = Mat.frobInner xs (Mat.sub A B) X := by
    unfold Mat.frobInner Mat.sub
    rw [← sumL_sub]
    apply sumL_congr; intro i _
    rw [← sumL_sub]
    apply sumL_congr; intro j _
    rw [← sub_mul']
  rw [hEq]
  exact isPosCombPSD_frobInner_nonneg xs hAB hX

end PSDTheorems

/-! ## 4. Simple Graphs, Orthonormal Representations, and Lovász `ϑ(G)` -/

/-- A simple (symmetric, irreflexive) graph on vertex type `V`. -/
structure SimpleGraph (V : Type u) where
  Adj : V → V → Prop
  symm : ∀ {a b : V}, Adj a b → Adj b a
  loopless : ∀ a : V, ¬ Adj a a

namespace SimpleGraph

/-- Strong graph product `G ⊠ H`. -/
def strongProd {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) :
    SimpleGraph (V × W) where
  Adj p q := (p.1 = q.1 ∧ H.Adj p.2 q.2) ∨ (G.Adj p.1 q.1 ∧ p.2 = q.2) ∨ (G.Adj p.1 q.1 ∧ H.Adj p.2 q.2)
  symm h := by
    rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact Or.inl ⟨h1.symm, H.symm h2⟩
    · exact Or.inr (Or.inl ⟨G.symm h1, h2.symm⟩)
    · exact Or.inr (Or.inr ⟨G.symm h1, H.symm h2⟩)
  loopless p h := by
    rcases h with ⟨_, h2⟩ | ⟨h1, _⟩ | ⟨h1, _⟩
    · exact H.loopless p.2 h2
    · exact G.loopless p.1 h1
    · exact G.loopless p.1 h1

/-- Edge-intersection graph `G₁ ∩ G₂` on the same vertex set. -/
def interGraph {V : Type u} (G₁ G₂ : SimpleGraph V) : SimpleGraph V where
  Adj a b := G₁.Adj a b ∧ G₂.Adj a b
  symm h := ⟨G₁.symm h.1, G₂.symm h.2⟩
  loopless a h := G₁.loopless a h.1

/-- Complete graph `K_n` on `Fin n`. -/
def complete (n : Nat) : SimpleGraph (Fin n) where
  Adj a b := a ≠ b
  symm h := h.symm
  loopless _ h := h rfl

/-- Empty (edgeless) graph `Kbar_n` on `Fin n`. -/
def empty (n : Nat) : SimpleGraph (Fin n) where
  Adj _ _ := False
  symm h := h
  loopless _ h := h

/-- Cycle graph `C_n` on `Fin n`. -/
def cycle (n : Nat) : SimpleGraph (Fin n) where
  Adj a b := a ≠ b ∧ ((a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val)
  symm h := ⟨h.1.symm, h.2.symm⟩
  loopless _ h := h.1 rfl

/-- A list-represented independent set of `G` (duplicate-free and pairwise non-adjacent). -/
structure IsIndepList {V : Type u} (G : SimpleGraph V) (I : List V) : Prop where
  nodup : I.Nodup
  indep : ∀ u ∈ I, ∀ v ∈ I, u ≠ v → ¬ G.Adj u v

end SimpleGraph

section LovaszDefs

variable {V : Type u} {W : Type v} {R : Type w} [OrderedCommRing R]

/-- A **correlation matrix**: `C ⪰ 0` and `C i i = 1` for all `i`. -/
structure IsCorrMat (C : Mat V R) : Prop where
  psd : IsPosCombPSD C
  diag_one : ∀ i, C i i = 1

/-- **Orthonormal representation (OR) Gram matrix** of `G`:
    `B = (⟨u_i, u_j⟩)` with `B ⪰ 0`, `‖u_i‖² = 1`, and `⟨u_i, u_j⟩ = 0` on non-edges. -/
structure IsORGram (G : SimpleGraph V) (B : Mat V R) : Prop where
  psd : IsPosCombPSD B
  diag_one : ∀ i, B i i = 1
  zero_nonadj : ∀ i j, i ≠ j → ¬ G.Adj i j → B i j = 0

/-- Scalar **Lovász `ϑ(G)` feasibility**: `B` is an OR-Gram of `G` and `t·B - J ⪰ 0`.
    Equivalently, `ϑ(G) = min { t : ∃ B, IsLovaszFeasible G t B }`. -/
structure IsLovaszFeasible (G : SimpleGraph V) (t : R) (B : Mat V R) : Prop where
  orGram : IsORGram G B
  handle_psd : IsPosCombPSD (Mat.sub (Mat.smul t B) Mat.allOnes)

/-- Primal `TH(G)` feasible matrix: `X ⪰ 0`, `Tr(X) = 1`, `X_{ij} = 0` on edges of `G`. -/
structure IsTHPrimal (G : SimpleGraph V) (xs : List V) (X : Mat V R) : Prop where
  psd : IsPosCombPSD X
  trace_one : Mat.matTrace xs X = 1
  zero_adj : ∀ i j, G.Adj i j → X i j = 0

/-- Dual **fitting matrix** of `G`: symmetric, `M_{ii} = 1`, `M_{ij} = 1` on non-edges. -/
structure IsFittingMat (G : SimpleGraph V) (M : Mat V R) : Prop where
  symm : Mat.IsSymm M
  diag_one : ∀ i, M i i = 1
  one_nonadj : ∀ i j, i ≠ j → ¬ G.Adj i j → M i j = 1

theorem IsORGram.toCorrMat {G : SimpleGraph V} {B : Mat V R} (hB : IsORGram G B) :
    IsCorrMat B := ⟨hB.psd, hB.diag_one⟩

/-- Every entry of an OR-Gram satisfies `(B i j)² ≤ 1`. -/
theorem orGram_entry_sq_le_one {G : SimpleGraph V} {B : Mat V R} (hB : IsORGram G B) (i j : V) :
    B i j * B i j ≤ 1 := by
  have h := isPosCombPSD_entry_cs hB.psd i j
  rw [hB.diag_one i, hB.diag_one j, OrderedCommRing.one_mul] at h
  exact h

/-- **Exact weak duality (cleared denominators):**
    For any Lovász-feasible `(t, B)` and any edge-supported-zero `X ⪰ 0`,
    `⟨J, X⟩_F ≤ t · Tr(X)`. -/
theorem lovasz_weak_duality [DecidableEq V] {G : SimpleGraph V} {xs : List V}
    (hE : FullEnum V xs) {t : R} {B X : Mat V R}
    (hL : IsLovaszFeasible G t B) (hX : IsPosCombPSD X)
    (hXedge : ∀ i j, G.Adj i j → X i j = 0) :
    Mat.frobInner xs Mat.allOnes X ≤ t * Mat.matTrace xs X := by
  have h := frobInner_le_of_sub_psd xs hL.handle_psd hX
  have hBX : Mat.frobInner xs (Mat.smul t B) X = t * Mat.matTrace xs X := by
    unfold Mat.frobInner Mat.smul Mat.matTrace
    rw [← sumL_mul_left]
    apply sumL_congr; intro i _
    calc sumL xs (fun j => t * B i j * X i j)
        = sumL xs (fun j => if j = i then t * X i i else 0) := by
            apply sumL_congr; intro j _
            by_cases hij : j = i
            · subst hij; simp [hL.orGram.diag_one, mul_one']
            · by_cases hadj : G.Adj i j
              · simp [hij, hXedge i j hadj, mul_zero']
              · simp [hij, hL.orGram.zero_nonadj i j (fun heq => hij heq.symm) hadj,
                      mul_zero', zero_mul']
      _ = t * X i i := sumL_single hE.nodup (hE.mem_all i) _
  rw [hBX] at h
  exact h

/-- Weak duality for the **fitting-matrix** formulation:
    `IsFittingMat G M ∧ t·I - M ⪰ 0 ∧ X ⪰ 0 ∧ X|_{E(G)} = 0 ⇒ ⟨J, X⟩_F ≤ t · Tr(X)`. -/
theorem fitting_weak_duality [DecidableEq V] {G : SimpleGraph V} {xs : List V}
    (hE : FullEnum V xs) {t : R} {M X : Mat V R}
    (hF : IsFittingMat G M) (hspec : IsPosCombPSD (Mat.sub (Mat.smul t Mat.idMat) M))
    (hX : IsPosCombPSD X) (hXedge : ∀ i j, G.Adj i j → X i j = 0) :
    Mat.frobInner xs Mat.allOnes X ≤ t * Mat.matTrace xs X := by
  have h := frobInner_le_of_sub_psd xs hspec hX
  have hJX : Mat.frobInner xs M X = Mat.frobInner xs Mat.allOnes X := by
    unfold Mat.frobInner Mat.allOnes
    apply sumL_congr; intro i _; apply sumL_congr; intro j _
    by_cases hij : i = j
    · subst hij; simp [hF.diag_one, OrderedCommRing.one_mul]
    · by_cases hadj : G.Adj i j
      · simp [hXedge i j hadj, mul_zero']
      · simp [hF.one_nonadj i j hij hadj, OrderedCommRing.one_mul]
  have hIX : Mat.frobInner xs (Mat.smul t Mat.idMat) X = t * Mat.matTrace xs X := by
    unfold Mat.frobInner Mat.smul Mat.idMat Mat.matTrace
    rw [← sumL_mul_left]
    apply sumL_congr; intro i _
    calc sumL xs (fun j => t * (if i = j then (1 : R) else 0) * X i j)
        = sumL xs (fun j => if i = j then t * X i i else 0) := by
            apply sumL_congr; intro j _
            by_cases hij : i = j
            · subst hij; simp [mul_one']
            · simp [hij, mul_zero', zero_mul']
      _ = t * X i i := sumL_single_rev hE.nodup (hE.mem_all i) _
  rw [hJX, hIX] at h
  exact h

/-- Primal `TH(G)` lower bound: `IsLovaszFeasible G t B → IsTHPrimal G xs X → ⟨J, X⟩_F ≤ t`. -/
theorem lovasz_ge_th_obj [DecidableEq V] {G : SimpleGraph V} {xs : List V}
    (hE : FullEnum V xs) {t : R} {B X : Mat V R}
    (hL : IsLovaszFeasible G t B) (hX : IsTHPrimal G xs X) :
    Mat.frobInner xs Mat.allOnes X ≤ t := by
  have h := lovasz_weak_duality hE hL hX.psd hX.zero_adj
  rw [hX.trace_one, mul_one'] at h
  exact h

/-- **Exact `α(G) ≤ ϑ(G)` sandwich (zero division, works in every `OrderedCommRing`!):**
    For any nonempty independent set `I` of `G` and any Lovász-feasible `(t, B)`, `|I| ≤ t`. -/
theorem lovasz_ge_indepSize [DecidableEq V] {G : SimpleGraph V} {I : List V}
    (hI : SimpleGraph.IsIndepList G I) (hne : I ≠ []) {t : R} {B : Mat V R}
    (hL : IsLovaszFeasible G t B) :
    natCastR R I.length ≤ t := by
  have hq : 0 ≤ Mat.quadForm I (Mat.sub (Mat.smul t B) Mat.allOnes) (fun _ => (1 : R)) :=
    isPosCombPSD_quadForm_nonneg I hL.handle_psd (fun _ => 1)
  have hBsum : sumL I (fun i => sumL I (fun j => B i j)) = natCastR R I.length := by
    calc sumL I (fun i => sumL I (fun j => B i j))
        = sumL I (fun i => sumL I (fun j => if j = i then (1 : R) else 0)) := by
            apply sumL_congr; intro i hi
            apply sumL_congr; intro j hj
            by_cases hij : j = i
            · subst hij; simp [hL.orGram.diag_one]
            · simp [hij, hL.orGram.zero_nonadj i j (fun h => hij h.symm)
                        (hI.indep i hi j hj (fun h => hij h.symm))]
      _ = sumL I (fun _ => (1 : R)) := by
            apply sumL_congr; intro i hi
            exact sumL_single hI.nodup hi 1
      _ = natCastR R I.length := by rw [sumL_const, mul_one']
  have hJsum : sumL I (fun _ => sumL I (fun _ => (1 : R))) = natCastR R I.length * natCastR R I.length := by
    rw [sumL_congr I (fun _ _ => by rw [sumL_const, mul_one']), sumL_const]
  have heval : Mat.quadForm I (Mat.sub (Mat.smul t B) Mat.allOnes) (fun _ => (1 : R)) =
      natCastR R I.length * (t - natCastR R I.length) := by
    unfold Mat.quadForm Mat.sub Mat.smul Mat.allOnes
    calc sumL I (fun i => sumL I (fun j => (1 : R) * (t * B i j - 1) * 1))
        = sumL I (fun i => sumL I (fun j => t * B i j - 1)) := by
            apply sumL_congr; intro i _; apply sumL_congr; intro j _
            simp [OrderedCommRing.one_mul, mul_one']
      _ = t * sumL I (fun i => sumL I (fun j => B i j)) -
          sumL I (fun _ => sumL I (fun _ => (1 : R))) := by
            simp only [sumL_sub, sumL_mul_left]
      _ = t * natCastR R I.length - natCastR R I.length * natCastR R I.length := by
            rw [hBsum, hJsum]
      _ = natCastR R I.length * (t - natCastR R I.length) := by
            rw [OrderedCommRing.mul_comm t, mul_sub']
  rw [heval] at hq
  cases hlen : I.length with
  | zero => exact absurd (List.eq_nil_of_length_eq_zero hlen) hne
  | succ k =>
    rw [hlen] at hq
    exact le_of_mul_sub_nonneg_of_ge_one (natCastR_succ_ge_one k) hq

/-- **OR-Gram closure under strong product `G ⊠ H`.** -/
theorem orGram_kron {G : SimpleGraph V} {H : SimpleGraph W}
    {B₁ : Mat V R} {B₂ : Mat W R} (h₁ : IsORGram G B₁) (h₂ : IsORGram H B₂) :
    IsORGram (SimpleGraph.strongProd G H) (Mat.kron B₁ B₂) where
  psd := kron_isPosCombPSD h₁.psd h₂.psd
  diag_one p := by simp [Mat.kron, h₁.diag_one, h₂.diag_one, OrderedCommRing.one_mul]
  zero_nonadj p q hne hna := by
    unfold Mat.kron
    by_cases h1 : p.1 = q.1
    · have h2ne : p.2 ≠ q.2 := fun h2 => hne (Prod.ext h1 h2)
      have h2na : ¬ H.Adj p.2 q.2 := fun ha => hna (Or.inl ⟨h1, ha⟩)
      rw [h₂.zero_nonadj p.2 q.2 h2ne h2na, mul_zero']
    · have h1na_or : ¬ G.Adj p.1 q.1 ∨ (p.2 ≠ q.2 ∧ ¬ H.Adj p.2 q.2) := by
        by_cases ha1 : G.Adj p.1 q.1
        · right
          refine ⟨fun h2 => hna (Or.inr (Or.inl ⟨ha1, h2⟩)),
                  fun ha2 => hna (Or.inr (Or.inr ⟨ha1, ha2⟩))⟩
        · exact Or.inl ha1
      rcases h1na_or with h1na | ⟨h2ne, h2na⟩
      · rw [h₁.zero_nonadj p.1 q.1 h1 h1na, zero_mul']
      · rw [h₂.zero_nonadj p.2 q.2 h2ne h2na, mul_zero']

/-- **Lovász strong-product submultiplicativity `ϑ(G ⊠ H) ≤ ϑ(G) · ϑ(H)`.**
    Proved by the exact 1-line algebraic identity
    `(t₁ t₂)(B₁ ⊗ B₂) - J = (t₁ B₁ - J) ⊗ (t₂ B₂) + J ⊗ (t₂ B₂ - J)`. -/
theorem lovaszFeasible_kron {G : SimpleGraph V} {H : SimpleGraph W}
    {t₁ t₂ : R} {B₁ : Mat V R} {B₂ : Mat W R}
    (ht₂ : 0 ≤ t₂)
    (h₁ : IsLovaszFeasible G t₁ B₁) (h₂ : IsLovaszFeasible H t₂ B₂)
    (hK : IsORGram (SimpleGraph.strongProd G H) (Mat.kron B₁ B₂)) :
    IsLovaszFeasible (SimpleGraph.strongProd G H) (t₁ * t₂) (Mat.kron B₁ B₂) where
  orGram := hK
  handle_psd := by
    have hsplit :
        Mat.sub (Mat.smul (t₁ * t₂) (Mat.kron B₁ B₂)) (Mat.allOnes : Mat (V × W) R) =
        Mat.add
          (Mat.kron (Mat.sub (Mat.smul t₁ B₁) Mat.allOnes) (Mat.smul t₂ B₂))
          (Mat.kron (Mat.allOnes : Mat V R) (Mat.sub (Mat.smul t₂ B₂) Mat.allOnes)) := by
      funext p q
      simp only [Mat.sub, Mat.smul, Mat.kron, Mat.allOnes, Mat.add,
                 sub_mul', mul_sub', OrderedCommRing.one_mul, mul_one']
      rw [OrderedCommRing.sub_eq_add_neg, OrderedCommRing.sub_eq_add_neg,
          OrderedCommRing.sub_eq_add_neg, OrderedCommRing.add_assoc]
      calc t₁ * t₂ * (B₁ p.1 q.1 * B₂ p.2 q.2) + (-1)
          = t₁ * B₁ p.1 q.1 * (t₂ * B₂ p.2 q.2) + (-1) := by
              congr 1
              rw [OrderedCommRing.mul_assoc t₁ t₂, mul_left_comm' t₂ (B₁ p.1 q.1),
                  ← OrderedCommRing.mul_assoc t₁ (B₁ p.1 q.1)]
        _ = t₁ * B₁ p.1 q.1 * (t₂ * B₂ p.2 q.2) + (-(t₂ * B₂ p.2 q.2) + (t₂ * B₂ p.2 q.2 + -1)) := by
              rw [← OrderedCommRing.add_assoc (-(t₂ * B₂ p.2 q.2)), neg_add_cancel', OrderedCommRing.zero_add]
    rw [hsplit]
    exact isPosCombPSD_add
      (kron_isPosCombPSD h₁.handle_psd (isPosCombPSD_smul ht₂ h₂.orGram.psd))
      (kron_isPosCombPSD isPosCombPSD_allOnes h₂.handle_psd)

end LovaszDefs

/-! ## 5. Unital State Compression & `M_k`-Amplified Schur Collapse (`ϑ^(k)(G) = ϑ(G)`) -/

section UnitalCompression

variable {V : Type u} {K : Type v} {R : Type w} [OrderedCommRing R]

/-- A **unital state** (density matrix) on `M_K(R)`: `ρ ⪰ 0` and `Tr(ρ) = 1`. -/
structure UnitalState (ys : List K) (ρ : Mat K R) : Prop where
  psd : IsPosCombPSD ρ
  trace_one : Mat.matTrace ys ρ = 1

/-- **Unital state compression** `Φ_ρ : M_V(M_K) → M_V`, defined entrywise by
    `Φ_ρ(B)_{ij} := Tr(ρ B_{ij}) = ∑_{a,b} ρ_{b,a} B_{(i,a),(j,b)}`. -/
def stateCompress (ys : List K) (ρ : Mat K R) (B : Mat (V × K) R) : Mat V R :=
  fun i j => sumL ys (fun a => sumL ys (fun b => ρ b a * B (i, a) (j, b)))

/-- Pure-state compression `Φ_x(B)_{ij} := xᵀ B_{ij} x`. -/
def pureStateCompress (ys : List K) (x : K → R) (B : Mat (V × K) R) : Mat V R :=
  fun i j => sumL ys (fun a => sumL ys (fun b => x a * B (i, a) (j, b) * x b))

/-- Pure-state compression is the rank-1 special case `ρ = x xᵀ` of unital state compression. -/
theorem stateCompress_rankOne_eq_pure (ys : List K) (x : K → R) (B : Mat (V × K) R) :
    stateCompress ys (Mat.rankOne x) B = pureStateCompress ys x B := by
  funext i j
  unfold stateCompress pureStateCompress Mat.rankOne
  apply sumL_congr; intro a _; apply sumL_congr; intro b _
  rw [OrderedCommRing.mul_comm (x b) (x a), OrderedCommRing.mul_assoc (x a) (x b),
      OrderedCommRing.mul_comm (x b) (B (i, a) (j, b)), ← OrderedCommRing.mul_assoc]

/-- **`M_k`-amplified OR-Gram matrix** of `G`: block matrix `B ∈ M_V(M_K)` with
    `B ⪰ 0`, `B_{ii} = I_K`, and `B_{ij} = 0_K` on non-edges. -/
structure IsAmpORGram [DecidableEq K] (G : SimpleGraph V) (B : Mat (V × K) R) : Prop where
  psd : IsPosCombPSD B
  diag_id : ∀ i a b, B (i, a) (i, b) = if a = b then 1 else 0
  zero_nonadj : ∀ i j a b, i ≠ j → ¬ G.Adj i j → B (i, a) (j, b) = 0

/-- **`M_k`-amplified Lovász feasibility** at value `t`:
    `B` is an `M_k`-amplified OR-Gram of `G` and `t·B - J_V ⊗ I_K ⪰ 0`. -/
structure IsAmpLovaszFeasible [DecidableEq K] (G : SimpleGraph V) (t : R) (B : Mat (V × K) R) : Prop where
  orGram : IsAmpORGram G B
  handle_psd : IsPosCombPSD (Mat.sub (Mat.smul t B) (Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)))

/-- **`M_k`-amplified fitting matrix** of `G`: `M_{ii} = I_K`, `M_{ij} = I_K` on non-edges. -/
structure IsAmpFittingMat [DecidableEq K] (G : SimpleGraph V) (M : Mat (V × K) R) : Prop where
  symm : Mat.IsSymm M
  diag_id : ∀ i a b, M (i, a) (i, b) = if a = b then 1 else 0
  id_nonadj : ∀ i j a b, i ≠ j → ¬ G.Adj i j → M (i, a) (j, b) = if a = b then 1 else 0

/-- **Unital state compression preserves `IsPosCombPSD`!**
    (Given `ρ = ∑ w_r x_r x_rᵀ` and `B = ∑ λ_p v_p v_pᵀ`, the compressed matrix has the
     explicit rank-1 factor witness `(w_r λ_p, i ↦ ∑_a x_{r,a} v_p(i,a))`.) -/
theorem stateCompress_preserves_isPosCombPSD (ys : List K) {ρ : Mat K R} {B : Mat (V × K) R}
    (hρ : IsPosCombPSD ρ) (hB : IsPosCombPSD B) :
    IsPosCombPSD (stateCompress ys ρ B) := by
  rcases hρ with ⟨fρ, hwρ, hEqρ⟩
  rcases hB with ⟨fB, hwB, hEqB⟩
  refine ⟨fρ.flatMap (fun r => fB.map (fun p =>
    (r.1 * p.1, fun i => sumL ys (fun a => r.2 a * p.2 (i, a))))), ?_, ?_⟩
  · intro q hq
    rcases List.mem_flatMap.mp hq with ⟨r, hr, hq'⟩
    rcases List.mem_map.mp hq' with ⟨p, hp, rfl⟩
    exact OrderedCommRing.mul_nonneg (hwρ r hr) (hwB p hp)
  · intro i j
    unfold stateCompress
    calc sumL ys (fun a => sumL ys (fun b => ρ b a * B (i, a) (j, b)))
        = sumL ys (fun a => sumL ys (fun b =>
            sumL fρ (fun r => r.1 * (r.2 b * r.2 a)) *
            sumL fB (fun p => p.1 * (p.2 (i, a) * p.2 (j, b))))) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [hEqρ b a, hEqB (i, a) (j, b)]
      _ = sumL ys (fun a => sumL ys (fun b =>
            sumL fρ (fun r => sumL fB (fun p =>
              (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b))))))) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [← sumL_mul_right]
            apply sumL_congr; intro r _
            rw [← sumL_mul_left]
            apply sumL_congr; intro p _
            calc r.1 * (r.2 b * r.2 a) * (p.1 * (p.2 (i, a) * p.2 (j, b)))
                = (r.1 * p.1) * ((r.2 b * r.2 a) * (p.2 (i, a) * p.2 (j, b))) := by
                    rw [OrderedCommRing.mul_assoc r.1, mul_left_comm' (r.2 b * r.2 a) p.1,
                        ← OrderedCommRing.mul_assoc r.1 p.1]
              _ = (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b))) := by
                    congr 1
                    rw [OrderedCommRing.mul_comm (r.2 b) (r.2 a),
                        OrderedCommRing.mul_assoc (r.2 a) (r.2 b),
                        mul_left_comm' (r.2 b) (p.2 (i, a)),
                        ← OrderedCommRing.mul_assoc (r.2 a) (p.2 (i, a))]
      _ = sumL fρ (fun r => sumL fB (fun p =>
            sumL ys (fun a => sumL ys (fun b =>
              (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b))))))) := by
            calc sumL ys (fun a => sumL ys (fun b =>
                    sumL fρ (fun r => sumL fB (fun p =>
                      (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b)))))))
                = sumL ys (fun a => sumL fρ (fun r => sumL ys (fun b =>
                    sumL fB (fun p => (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b))))))) := by
                    apply sumL_congr; intro a _; exact sumL_comm _ _ _
              _ = sumL fρ (fun r => sumL ys (fun a => sumL ys (fun b =>
                    sumL fB (fun p => (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b))))))) :=
                    sumL_comm _ _ _
              _ = sumL fρ (fun r => sumL ys (fun a => sumL fB (fun p =>
                    sumL ys (fun b => (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b))))))) := by
                    apply sumL_congr; intro r _; apply sumL_congr; intro a _; exact sumL_comm _ _ _
              _ = sumL fρ (fun r => sumL fB (fun p => sumL ys (fun a =>
                    sumL ys (fun b => (r.1 * p.1) * ((r.2 a * p.2 (i, a)) * (r.2 b * p.2 (j, b))))))) := by
                    apply sumL_congr; intro r _; exact sumL_comm _ _ _
      _ = sumL (fρ.flatMap (fun r => fB.map (fun p =>
            (r.1 * p.1, fun k => sumL ys (fun a => r.2 a * p.2 (k, a))))))
            (fun q => q.1 * (q.2 i * q.2 j)) := by
            rw [sumL_flatMap]
            apply sumL_congr; intro r _
            rw [sumL_map]
            apply sumL_congr; intro p _
            simp only [sumL_mul_left]
            rw [← sumL_mul_right]

/-- **Unital state compression preserves `IsQuadPSD` directly** (no Gram factorization of `B`
    required!): `vᵀ Φ_ρ(B) v = ∑_r w_r · (v ⊗ x_r)ᵀ B (v ⊗ x_r) ≥ 0`. -/
theorem stateCompress_preserves_isQuadPSD (xs : List V) (ys : List K)
    {ρ : Mat K R} {B : Mat (V × K) R}
    (hρ : IsPosCombPSD ρ) (hB : Mat.IsQuadPSD (prodList xs ys) B) :
    Mat.IsQuadPSD xs (stateCompress ys ρ B) := by
  refine ⟨?_, ?_⟩
  · intro i j
    unfold stateCompress
    rw [sumL_comm]
    apply sumL_congr; intro a _; apply sumL_congr; intro b _
    rw [isPosCombPSD_symm hρ a b, hB.1 (i, b) (j, a)]
  · intro v
    rcases hρ with ⟨fρ, hwρ, hEqρ⟩
    have hrewrite :
        Mat.quadForm xs (stateCompress ys ρ B) v =
        sumL fρ (fun r => r.1 * Mat.quadForm (prodList xs ys) B (fun p => v p.1 * r.2 p.2)) := by
      unfold Mat.quadForm stateCompress
      calc sumL xs (fun i => sumL xs (fun j =>
              v i * sumL ys (fun a => sumL ys (fun b => ρ b a * B (i, a) (j, b))) * v j))
          = sumL xs (fun i => sumL xs (fun j =>
              sumL ys (fun a => sumL ys (fun b =>
                sumL fρ (fun r => r.1 * ((v i * r.2 a) * B (i, a) (j, b) * (v j * r.2 b))))))) := by
              apply sumL_congr; intro i _; apply sumL_congr; intro j _
              rw [← sumL_mul_left, ← sumL_mul_right]
              apply sumL_congr; intro a _
              rw [← sumL_mul_left, ← sumL_mul_right]
              apply sumL_congr; intro b _
              rw [hEqρ b a, ← sumL_mul_right, ← sumL_mul_left, ← sumL_mul_right]
              apply sumL_congr; intro r _
              calc v i * (r.1 * (r.2 b * r.2 a) * B (i, a) (j, b)) * v j
                  = r.1 * (v i * ((r.2 b * r.2 a) * B (i, a) (j, b)) * v j) := by
                      rw [OrderedCommRing.mul_assoc r.1, mul_left_comm' (v i) r.1,
                          OrderedCommRing.mul_assoc r.1]
                _ = r.1 * ((v i * r.2 a) * B (i, a) (j, b) * (v j * r.2 b)) := by
                      congr 1
                      rw [OrderedCommRing.mul_comm (r.2 b) (r.2 a),
                          OrderedCommRing.mul_assoc (r.2 a) (r.2 b),
                          ← OrderedCommRing.mul_assoc (v i) (r.2 a),
                          OrderedCommRing.mul_comm (r.2 b) (B (i, a) (j, b)),
                          ← OrderedCommRing.mul_assoc (v i * r.2 a) (B (i, a) (j, b)) (r.2 b),
                          OrderedCommRing.mul_assoc (v i * r.2 a * B (i, a) (j, b)) (r.2 b) (v j),
                          OrderedCommRing.mul_comm (r.2 b) (v j)]
        _ = sumL fρ (fun r => r.1 *
              sumL xs (fun i => sumL ys (fun a =>
                sumL xs (fun j => sumL ys (fun b =>
                  (v i * r.2 a) * B (i, a) (j, b) * (v j * r.2 b)))))) := by
              have hswap :
                  ∀ f : V → V → K → K → (R × (K → R)) → R,
                  sumL xs (fun i => sumL xs (fun j => sumL ys (fun a => sumL ys (fun b => sumL fρ (f i j a b))))) =
                  sumL fρ (fun r => sumL xs (fun i => sumL ys (fun a => sumL xs (fun j => sumL ys (fun b => f i j a b r))))) := by
                intro f
                calc sumL xs (fun i => sumL xs (fun j => sumL ys (fun a => sumL ys (fun b => sumL fρ (f i j a b)))))
                    = sumL xs (fun i => sumL xs (fun j => sumL ys (fun a => sumL fρ (fun r => sumL ys (fun b => f i j a b r))))) := by
                        apply sumL_congr; intro i _; apply sumL_congr; intro j _; apply sumL_congr; intro a _; exact sumL_comm _ _ _
                  _ = sumL xs (fun i => sumL xs (fun j => sumL fρ (fun r => sumL ys (fun a => sumL ys (fun b => f i j a b r))))) := by
                        apply sumL_congr; intro i _; apply sumL_congr; intro j _; exact sumL_comm _ _ _
                  _ = sumL xs (fun i => sumL fρ (fun r => sumL xs (fun j => sumL ys (fun a => sumL ys (fun b => f i j a b r))))) := by
                        apply sumL_congr; intro i _; exact sumL_comm _ _ _
                  _ = sumL fρ (fun r => sumL xs (fun i => sumL xs (fun j => sumL ys (fun a => sumL ys (fun b => f i j a b r))))) :=
                        sumL_comm _ _ _
                  _ = sumL fρ (fun r => sumL xs (fun i => sumL ys (fun a => sumL xs (fun j => sumL ys (fun b => f i j a b r))))) := by
                        apply sumL_congr; intro r _; apply sumL_congr; intro i _; exact sumL_comm _ _ _
              rw [hswap]
              apply sumL_congr; intro r _
              simp only [sumL_mul_left]
        _ = sumL fρ (fun r => r.1 * sumL (prodList xs ys) (fun p =>
              sumL (prodList xs ys) (fun q => (v p.1 * r.2 p.2) * B p q * (v q.1 * r.2 q.2)))) := by
              apply sumL_congr; intro r _; congr 1
              rw [sumL_prodList]
              apply sumL_congr; intro i _; apply sumL_congr; intro a _
              rw [sumL_prodList]
    rw [hrewrite]
    exact sumL_nonneg fρ (fun r hr => OrderedCommRing.mul_nonneg (hwρ r hr) (hB.2 _))

/-- Evaluating `Φ_ρ` on `C ⊗ I_K` recovers `C` identically whenever `Tr(ρ) = 1`. -/
theorem stateCompress_kron_id [DecidableEq K] {ys : List K} (hE : FullEnum K ys)
    {ρ : Mat K R} (hρ : UnitalState ys ρ) (C : Mat V R) :
    stateCompress ys ρ (Mat.kron C (Mat.idMat : Mat K R)) = C := by
  funext i j
  unfold stateCompress Mat.kron Mat.idMat
  calc sumL ys (fun a => sumL ys (fun b => ρ b a * (C i j * if a = b then 1 else 0)))
      = sumL ys (fun a => sumL ys (fun b => if a = b then ρ a a * C i j else 0)) := by
          apply sumL_congr; intro a _; apply sumL_congr; intro b _
          by_cases hab : a = b
          · subst hab; simp [mul_one']
          · simp [hab, mul_zero']
    _ = sumL ys (fun a => ρ a a * C i j) := by
          apply sumL_congr; intro a _
          exact sumL_single_rev hE.nodup (hE.mem_all a) _
    _ = Mat.matTrace ys ρ * C i j := sumL_mul_right _ _ _
    _ = C i j := by rw [hρ.trace_one, OrderedCommRing.one_mul]

/-- Linearity of `stateCompress`: commutes with scalar multiplication. -/
theorem stateCompress_smul (ys : List K) (ρ : Mat K R) (c : R) (B : Mat (V × K) R) :
    stateCompress ys ρ (Mat.smul c B) = Mat.smul c (stateCompress ys ρ B) := by
  funext i j
  unfold stateCompress Mat.smul
  rw [← sumL_mul_left]
  apply sumL_congr; intro a _
  rw [← sumL_mul_left]
  apply sumL_congr; intro b _
  rw [mul_left_comm']

/-- Linearity of `stateCompress`: commutes with subtraction. -/
theorem stateCompress_sub (ys : List K) (ρ : Mat K R) (A B : Mat (V × K) R) :
    stateCompress ys ρ (Mat.sub A B) = Mat.sub (stateCompress ys ρ A) (stateCompress ys ρ B) := by
  funext i j
  unfold stateCompress Mat.sub
  simp only [mul_sub', sumL_sub]

/-- Linearity of `stateCompress`: commutes with addition. -/
theorem stateCompress_add (ys : List K) (ρ : Mat K R) (A B : Mat (V × K) R) :
    stateCompress ys ρ (Mat.add A B) = Mat.add (stateCompress ys ρ A) (stateCompress ys ρ B) := by
  funext i j
  unfold stateCompress Mat.add
  simp only [OrderedCommRing.mul_add, sumL_add]

/-- **Key Commutation Theorem:** Unital state compression commutes with blockwise scalar
    Schur multiplication: `Φ_ρ((C ⊗ J_K) ∘ B) = C ∘ Φ_ρ(B)`. -/
theorem stateCompress_commutes_blockSchur (ys : List K) (ρ : Mat K R)
    (C : Mat V R) (B : Mat (V × K) R) :
    stateCompress ys ρ (Mat.blockSchur C B) = Mat.hadamard C (stateCompress ys ρ B) := by
  funext i j
  unfold stateCompress Mat.blockSchur Mat.hadamard
  rw [← sumL_mul_left]
  apply sumL_congr; intro a _
  rw [← sumL_mul_left]
  apply sumL_congr; intro b _
  rw [mul_left_comm']

/-- **Theorem (Unital State Compression Preserves OR-Grams):**
    For any unital state `ρ` on `M_K(R)` and any `M_k`-amplified OR-Gram `B` of `G`,
    `Φ_ρ(B)` is a scalar OR-Gram of `G`. -/
theorem stateCompress_preserves_ORGram [DecidableEq K] {ys : List K} (hE : FullEnum K ys)
    {ρ : Mat K R} (hρ : UnitalState ys ρ) {G : SimpleGraph V} {B : Mat (V × K) R}
    (hB : IsAmpORGram G B) :
    IsORGram G (stateCompress ys ρ B) where
  psd := stateCompress_preserves_isPosCombPSD ys hρ.psd hB.psd
  diag_one i := by
    unfold stateCompress
    calc sumL ys (fun a => sumL ys (fun b => ρ b a * B (i, a) (i, b)))
        = sumL ys (fun a => sumL ys (fun b => if a = b then ρ a a else 0)) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [hB.diag_id i a b]
            by_cases hab : a = b
            · subst hab; simp [mul_one']
            · simp [hab, mul_zero']
      _ = sumL ys (fun a => ρ a a) := by
            apply sumL_congr; intro a _
            exact sumL_single_rev hE.nodup (hE.mem_all a) _
      _ = 1 := hρ.trace_one
  zero_nonadj i j hne hna := by
    unfold stateCompress
    apply sumL_zero_of_all
    intro a _
    apply sumL_zero_of_all
    intro b _
    rw [hB.zero_nonadj i j a b hne hna, mul_zero']
where
  sumL_zero_of_all {α : Type _} (zs : List α) (f : α → R) (h : ∀ z ∈ zs, f z = 0) :
      sumL zs f = 0 := by
    rw [sumL_congr zs h, sumL_zero]

/-- **Vector-form `M_k`-amplified orthonormal representation:**
    Operators `V_i : D → K → R` (`V_i ∈ M_{d×k}`) with `V_iᵀ V_i = I_K` and `V_iᵀ V_j = 0` on
    non-edges. Compressing by any unit vector `x : K → R` (`‖x‖² = 1`) produces a literal
    scalar orthonormal representation `u_i := V_i x : D → R` of `G`! -/
theorem ampVecOR_pureState_preserves_OR {D : Type _} [DecidableEq K]
    (ds : List D) (ys : List K) {G : SimpleGraph V}
    (U : V → D → K → R)
    (hdiag : ∀ i a b, sumL ds (fun d => U i d a * U i d b) = if a = b then 1 else 0)
    (horth : ∀ i j a b, i ≠ j → ¬ G.Adj i j → sumL ds (fun d => U i d a * U j d b) = 0)
    (x : K → R) (hunit : sumL ys (fun a => x a * x a) = 1) (hE : FullEnum K ys) :
    let u : V → D → R := fun i d => sumL ys (fun a => U i d a * x a)
    (∀ i, sumL ds (fun d => u i d * u i d) = 1) ∧
    (∀ i j, i ≠ j → ¬ G.Adj i j → sumL ds (fun d => u i d * u j d) = 0) := by
  intro u
  have hinner : ∀ i j, sumL ds (fun d => u i d * u j d) =
      sumL ys (fun a => sumL ys (fun b => x a * (sumL ds (fun d => U i d a * U j d b)) * x b)) := by
    intro i j
    dsimp [u]
    calc sumL ds (fun d => sumL ys (fun a => U i d a * x a) * sumL ys (fun b => U j d b * x b))
        = sumL ds (fun d => sumL ys (fun a => sumL ys (fun b =>
            x a * (U i d a * U j d b) * x b))) := by
            apply sumL_congr; intro d _
            rw [← sumL_mul_right]
            apply sumL_congr; intro a _
            rw [← sumL_mul_left]
            apply sumL_congr; intro b _
            calc U i d a * x a * (U j d b * x b)
                = x a * U i d a * (U j d b * x b) := by rw [OrderedCommRing.mul_comm (U i d a)]
              _ = x a * (U i d a * U j d b) * x b := by
                    simp only [OrderedCommRing.mul_assoc]
      _ = sumL ys (fun a => sumL ys (fun b => sumL ds (fun d =>
            x a * (U i d a * U j d b) * x b))) := by
            rw [sumL_comm]
            apply sumL_congr; intro a _
            rw [sumL_comm]
      _ = sumL ys (fun a => sumL ys (fun b => x a * sumL ds (fun d => U i d a * U j d b) * x b)) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [← sumL_mul_left, ← sumL_mul_right]
  refine ⟨?_, ?_⟩
  · intro i
    rw [hinner i i]
    calc sumL ys (fun a => sumL ys (fun b => x a * sumL ds (fun d => U i d a * U i d b) * x b))
        = sumL ys (fun a => sumL ys (fun b => if a = b then x a * x a else 0)) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [hdiag i a b]
            by_cases hab : a = b
            · subst hab; simp [mul_one']
            · simp [hab, mul_zero', zero_mul']
      _ = sumL ys (fun a => x a * x a) := by
            apply sumL_congr; intro a _
            exact sumL_single_rev hE.nodup (hE.mem_all a) _
      _ = 1 := hunit
  · intro i j hne hna
    rw [hinner i j]
    rw [sumL_congr ys (g := fun _ => (0 : R)) (fun a _ => by
      rw [sumL_congr ys (g := fun _ => (0 : R)) (fun b _ => by
        rw [horth i j a b hne hna, mul_zero', zero_mul']), sumL_zero]), sumL_zero]

/-- **Theorem (Bucket 29 `M_k`-Amplified Schur Collapse to `ϑ(G)`):**
    Every `M_k`-amplified Lovász-feasible `(t, B)` compresses under ANY unital state `ρ`
    to a scalar Lovász-feasible `(t, Φ_ρ(B))` at the **exact same value `t`**. -/
theorem stateCompress_collapses_amp_lovasz [DecidableEq K] {ys : List K} (hE : FullEnum K ys)
    {ρ : Mat K R} (hρ : UnitalState ys ρ) {G : SimpleGraph V} {t : R} {B : Mat (V × K) R}
    (hB : IsAmpLovaszFeasible G t B) :
    IsLovaszFeasible G t (stateCompress ys ρ B) where
  orGram := stateCompress_preserves_ORGram hE hρ hB.orGram
  handle_psd := by
    have hpsd := stateCompress_preserves_isPosCombPSD ys hρ.psd hB.handle_psd
    rw [stateCompress_sub, stateCompress_smul, stateCompress_kron_id hE hρ] at hpsd
    exact hpsd

/-- **Converse lifting (`B ↦ B ⊗ I_K`):** every scalar Lovász-feasible `(t, B)` lifts
    to an `M_k`-amplified Lovász-feasible witness at the **exact same `t`**.
    Together with `stateCompress_collapses_amp_lovasz`, this proves `ϑ^(k)(G) = ϑ(G)`! -/
theorem lift_lovasz_to_amp_lovasz [DecidableEq K] {ys : List K} (hEK : FullEnum K ys)
    {G : SimpleGraph V} {t : R} {B : Mat V R} (hL : IsLovaszFeasible G t B) :
    IsAmpLovaszFeasible G t (Mat.kron B (Mat.idMat : Mat K R)) where
  orGram := {
    psd := kron_isPosCombPSD hL.orGram.psd (isPosCombPSD_idMat hEK)
    diag_id := fun i a b => by
      simp [Mat.kron, Mat.idMat, hL.orGram.diag_one, OrderedCommRing.one_mul]
    zero_nonadj := fun i j a b hne hna => by
      simp [Mat.kron, hL.orGram.zero_nonadj i j hne hna, zero_mul']
  }
  handle_psd := by
    have hEq :
        Mat.sub (Mat.smul t (Mat.kron B (Mat.idMat : Mat K R)))
                (Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)) =
        Mat.kron (Mat.sub (Mat.smul t B) Mat.allOnes) (Mat.idMat : Mat K R) := by
      funext p q
      simp [Mat.sub, Mat.smul, Mat.kron, Mat.allOnes, sub_mul', OrderedCommRing.mul_assoc]
    rw [hEq]
    exact kron_isPosCombPSD hL.handle_psd (isPosCombPSD_idMat hEK)

/-- **Fitting-matrix collapse (`M_k`-amplified fitting → scalar fitting):**
    Unital state compression collapses any `M_k`-amplified fitting matrix `M` with
    `t·I_{V×K} - M ⪰ 0` to a scalar fitting matrix `Φ_ρ(M)` with `t·I_V - Φ_ρ(M) ⪰ 0`. -/
theorem stateCompress_collapses_amp_fitting [DecidableEq V] [DecidableEq K]
    {ys : List K} (hE : FullEnum K ys) {ρ : Mat K R} (hρ : UnitalState ys ρ)
    {G : SimpleGraph V} {t : R} {M : Mat (V × K) R}
    (hM : IsAmpFittingMat G M)
    (hspec : IsPosCombPSD (Mat.sub (Mat.smul t (Mat.kron (Mat.idMat : Mat V R) (Mat.idMat : Mat K R))) M)) :
    IsFittingMat G (stateCompress ys ρ M) ∧
    IsPosCombPSD (Mat.sub (Mat.smul t (Mat.idMat : Mat V R)) (stateCompress ys ρ M)) := by
  refine ⟨⟨?_, ?_, ?_⟩, ?_⟩
  · intro i j
    unfold stateCompress
    rw [sumL_comm]
    apply sumL_congr; intro a _; apply sumL_congr; intro b _
    rw [isPosCombPSD_symm hρ.psd a b, hM.symm (i, b) (j, a)]
  · intro i
    unfold stateCompress
    calc sumL ys (fun a => sumL ys (fun b => ρ b a * M (i, a) (i, b)))
        = sumL ys (fun a => sumL ys (fun b => if a = b then ρ a a else 0)) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [hM.diag_id i a b]
            by_cases hab : a = b
            · subst hab; simp [mul_one']
            · simp [hab, mul_zero']
      _ = sumL ys (fun a => ρ a a) := by
            apply sumL_congr; intro a _; exact sumL_single_rev hE.nodup (hE.mem_all a) _
      _ = 1 := hρ.trace_one
  · intro i j hne hna
    unfold stateCompress
    calc sumL ys (fun a => sumL ys (fun b => ρ b a * M (i, a) (j, b)))
        = sumL ys (fun a => sumL ys (fun b => if a = b then ρ a a else 0)) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [hM.id_nonadj i j a b hne hna]
            by_cases hab : a = b
            · subst hab; simp [mul_one']
            · simp [hab, mul_zero']
      _ = sumL ys (fun a => ρ a a) := by
            apply sumL_congr; intro a _; exact sumL_single_rev hE.nodup (hE.mem_all a) _
      _ = 1 := hρ.trace_one
  · have hpsd := stateCompress_preserves_isPosCombPSD ys hρ.psd hspec
    rw [stateCompress_sub, stateCompress_smul, stateCompress_kron_id hE hρ] at hpsd
    exact hpsd

/-- **Universal lower bound on `M_k`-amplified Lovász:**
    For ANY `k ≥ 1` (any nonempty `ys` with `FullEnum K ys`), ANY unital state `ρ`,
    ANY `M_k`-amplified Lovász-feasible `(t, B)`, and ANY nonempty independent set `I`, `|I| ≤ t`. -/
theorem amp_lovasz_ge_indepSize [DecidableEq V] [DecidableEq K]
    {ys : List K} (hE : FullEnum K ys) {ρ : Mat K R} (hρ : UnitalState ys ρ)
    {G : SimpleGraph V} {I : List V} (hI : SimpleGraph.IsIndepList G I) (hne : I ≠ [])
    {t : R} {B : Mat (V × K) R} (hB : IsAmpLovaszFeasible G t B) :
    natCastR R I.length ≤ t :=
  lovasz_ge_indepSize hI hne (stateCompress_collapses_amp_lovasz hE hρ hB)

end UnitalCompression

/-! ## 6. Schur-Product Positivity, Paulsen `2×2` Dilation, and `γ₂`-Gap Collapse -/

section SchurAndGamma2

variable {V : Type u} {K : Type v} {R : Type w} [OrderedCommRing R]

/-- **Schur product of an OR-Gram with any correlation matrix is an OR-Gram of the same graph.** -/
theorem orGram_hadamard_corr {G : SimpleGraph V} {B C : Mat V R}
    (hB : IsORGram G B) (hC : IsCorrMat C) : IsORGram G (Mat.hadamard B C) where
  psd := schur_product_isPosCombPSD hB.psd hC.psd
  diag_one i := by simp [Mat.hadamard, hB.diag_one, hC.diag_one, OrderedCommRing.one_mul]
  zero_nonadj i j hne hna := by simp [Mat.hadamard, hB.zero_nonadj i j hne hna, zero_mul']

/-- **Schur product of two OR-Grams yields an OR-Gram of the intersection graph `G₁ ∩ G₂`.** -/
theorem orGram_hadamard_orGram {G₁ G₂ : SimpleGraph V} {B₁ B₂ : Mat V R}
    (h₁ : IsORGram G₁ B₁) (h₂ : IsORGram G₂ B₂) :
    IsORGram (SimpleGraph.interGraph G₁ G₂) (Mat.hadamard B₁ B₂) where
  psd := schur_product_isPosCombPSD h₁.psd h₂.psd
  diag_one i := by simp [Mat.hadamard, h₁.diag_one, h₂.diag_one, OrderedCommRing.one_mul]
  zero_nonadj i j hne hna := by
    unfold Mat.hadamard
    by_cases ha1 : G₁.Adj i j
    · have ha2 : ¬ G₂.Adj i j := fun h => hna ⟨ha1, h⟩
      rw [h₂.zero_nonadj i j hne ha2, mul_zero']
    · rw [h₁.zero_nonadj i j hne ha1, zero_mul']

/-- **Self-Schur product:** `B₁, B₂` OR-Grams of `G` ⇒ `B₁ ∘ B₂` OR-Gram of `G`. -/
theorem orGram_hadamard_self {G : SimpleGraph V} {B₁ B₂ : Mat V R}
    (h₁ : IsORGram G B₁) (h₂ : IsORGram G B₂) : IsORGram G (Mat.hadamard B₁ B₂) :=
  orGram_hadamard_corr h₁ h₂.toCorrMat

/-- **All positive Schur powers `B^{\circ (m+1)}` preserve OR-Grams of `G`.** -/
theorem orGram_schurPow {G : SimpleGraph V} {B : Mat V R} (hB : IsORGram G B) :
    ∀ m : Nat, IsORGram G (Mat.schurPow B (m + 1))
  | 0 => by
    have hEq : Mat.schurPow B 1 = B := by
      funext i j; simp [Mat.schurPow, Mat.hadamard, Mat.allOnes, OrderedCommRing.one_mul]
    rw [hEq]; exact hB
  | m + 1 => orGram_hadamard_self (orGram_schurPow hB m) hB

/-- **Primal `TH(G)` is closed under Schur multiplication by any correlation matrix.** -/
theorem thPrimal_hadamard_corr {G : SimpleGraph V} {xs : List V} {X C : Mat V R}
    (hX : IsTHPrimal G xs X) (hC : IsCorrMat C) :
    IsTHPrimal G xs (Mat.hadamard X C) where
  psd := schur_product_isPosCombPSD hX.psd hC.psd
  trace_one := by
    unfold Mat.matTrace Mat.hadamard
    calc sumL xs (fun i => X i i * C i i)
        = sumL xs (fun i => X i i) := by
            apply sumL_congr; intro i _; rw [hC.diag_one, mul_one']
      _ = 1 := hX.trace_one
  zero_adj i j hadj := by simp [Mat.hadamard, hX.zero_adj i j hadj, zero_mul']

/-- **Blockwise scalar Schur multiplication preserves `M_k`-amplified OR-Grams.** -/
theorem blockSchur_preserves_amp_ORGram [DecidableEq K] {G : SimpleGraph V}
    {C : Mat V R} {B : Mat (V × K) R}
    (hC : IsCorrMat C) (hB : IsAmpORGram G B) :
    IsAmpORGram G (Mat.blockSchur C B) where
  psd := blockSchur_isPosCombPSD hC.psd hB.psd
  diag_id i a b := by
    simp [Mat.blockSchur, hC.diag_one, hB.diag_id, OrderedCommRing.one_mul]
  zero_nonadj i j a b hne hna := by
    simp [Mat.blockSchur, hB.zero_nonadj i j a b hne hna, mul_zero']

/-- **Direct Schur-product proof of `⟨J, X⟩ ≤ t · Tr(X)`:**
    Taking the Schur product `(t·B - J) ∘ X` collapses `B ∘ X` directly to `diag(X)`. -/
theorem lovasz_weak_duality_via_schur [DecidableEq V] {G : SimpleGraph V} {xs : List V}
    (hE : FullEnum V xs) {t : R} {B X : Mat V R}
    (hL : IsLovaszFeasible G t B) (hX : IsPosCombPSD X)
    (hXedge : ∀ i j, G.Adj i j → X i j = 0) :
    IsPosCombPSD (Mat.sub (Mat.smul t (Mat.diagOf (fun i => X i i))) X) ∧
    Mat.frobInner xs Mat.allOnes X ≤ t * Mat.matTrace xs X := by
  have hhad :
      Mat.hadamard (Mat.sub (Mat.smul t B) Mat.allOnes) X =
      Mat.sub (Mat.smul t (Mat.diagOf (fun i => X i i))) X := by
    funext i j
    simp only [Mat.hadamard, Mat.sub, Mat.smul, Mat.allOnes, Mat.diagOf,
               sub_mul', OrderedCommRing.one_mul]
    by_cases hij : i = j
    · subst hij; simp [hL.orGram.diag_one, mul_one']
    · by_cases hadj : G.Adj i j
      · simp [hij, hXedge i j hadj, mul_zero']
      · simp [hij, hL.orGram.zero_nonadj i j hij hadj, mul_zero', zero_mul']
  have hpsd : IsPosCombPSD (Mat.sub (Mat.smul t (Mat.diagOf (fun i => X i i))) X) := by
    rw [← hhad]; exact schur_product_isPosCombPSD hL.handle_psd hX
  refine ⟨hpsd, ?_⟩
  have hq := isPosCombPSD_quadForm_nonneg xs hpsd (fun _ => 1)
  have hval :
      Mat.quadForm xs (Mat.sub (Mat.smul t (Mat.diagOf (fun i => X i i))) X) (fun _ => 1) =
      t * Mat.matTrace xs X - Mat.frobInner xs Mat.allOnes X := by
    unfold Mat.quadForm Mat.sub Mat.smul Mat.diagOf Mat.matTrace Mat.frobInner Mat.allOnes
    calc sumL xs (fun i => sumL xs (fun j => (1 : R) * (t * (if i = j then X i i else 0) - X i j) * 1))
        = sumL xs (fun i => sumL xs (fun j => t * (if i = j then X i i else 0) - X i j)) := by
            apply sumL_congr; intro i _; apply sumL_congr; intro j _
            simp [OrderedCommRing.one_mul, mul_one']
      _ = sumL xs (fun i => sumL xs (fun j => if i = j then t * X i i else 0)) -
          sumL xs (fun i => sumL xs (fun j => (1 : R) * X i j)) := by
            simp only [sumL_sub, OrderedCommRing.one_mul]
            congr 1; apply sumL_congr; intro i _; apply sumL_congr; intro j _
            by_cases h : i = j <;> simp [h, mul_zero']
      _ = t * sumL xs (fun i => X i i) - sumL xs (fun i => sumL xs (fun j => (1 : R) * X i j)) := by
            congr 1
            rw [← sumL_mul_left]
            apply sumL_congr; intro i _
            exact sumL_single_rev hE.nodup (hE.mem_all i) _
  rw [hval] at hq
  exact le_of_sub_nonneg hq

/-- **Paulsen `2×2` factorization certificate for `γ₂(M) ≤ t`:**
    There exist matrices `P, Q` with `[[P, M], [Mᵀ, Q]] ⪰ 0` and `P_{ii}, Q_{ii} ≤ t`. -/
def IsGamma2Witness (M : Mat V R) (t : R) : Prop :=
  ∃ P Q : Mat V R,
    IsPosCombPSD (Mat.block2 P M Q) ∧
    (∀ i, P i i ≤ t) ∧
    (∀ i, Q i i ≤ t)

/-- `γ₂(M ∘ C) ≤ γ₂(M)` for every correlation matrix `C` (Schur-multiplier stability). -/
theorem gamma2_schur_corr_le {M C : Mat V R} {t : R}
    (hM : IsGamma2Witness M t) (hC : IsCorrMat C) :
    IsGamma2Witness (Mat.hadamard M C) t := by
  rcases hM with ⟨P, Q, hblock, hPd, hQd⟩
  refine ⟨Mat.hadamard P C, Mat.hadamard Q C, ?_,
          fun i => by simp [Mat.hadamard, hC.diag_one, mul_one', hPd],
          fun i => by simp [Mat.hadamard, hC.diag_one, mul_one', hQd]⟩
  have hJC : IsPosCombPSD (Mat.block2 C C C) := by
    have hEq : Mat.block2 C C C = Mat.comap (fun x : V ⊕ V => match x with | Sum.inl i => i | Sum.inr i => i) C := by
      funext x y; cases x <;> cases y <;> simp [Mat.block2, Mat.comap, isPosCombPSD_symm hC.psd _ _]
    rw [hEq]; exact isPosCombPSD_comap _ hC.psd
  have hEq :
      Mat.block2 (Mat.hadamard P C) (Mat.hadamard M C) (Mat.hadamard Q C) =
      Mat.hadamard (Mat.block2 P M Q) (Mat.block2 C C C) := by
    funext x y
    cases x <;> cases y <;> simp [Mat.block2, Mat.hadamard, isPosCombPSD_symm hC.psd _ _]
  rw [hEq]
  exact schur_product_isPosCombPSD hblock hJC

/-- **Every OR-Gram `B` satisfies `γ₂(B) ≤ 1` identically!**
    Thus adding the constraint `γ₂(B) ≤ 1` to Lovász's OR-Gram SDP never changes `ϑ(G)`. -/
theorem orGram_gamma2_le_one {G : SimpleGraph V} {B : Mat V R} (hB : IsORGram G B) :
    IsGamma2Witness B 1 := by
  refine ⟨B, B, ?_,
          fun i => by rw [hB.diag_one]; exact OrderedCommRing.le_refl 1,
          fun i => by rw [hB.diag_one]; exact OrderedCommRing.le_refl 1⟩
  have hEq : Mat.block2 B B B = Mat.comap (fun x : V ⊕ V => match x with | Sum.inl i => i | Sum.inr i => i) B := by
    funext x y; cases x <;> cases y <;> simp [Mat.block2, Mat.comap, isPosCombPSD_symm hB.psd _ _]
  rw [hEq]; exact isPosCombPSD_comap _ hB.psd

/-- **Bucket 29 `H1` collapse:** `M_{ii} = 1 ⇒ γ₂(M) ≥ 1`. -/
theorem gamma2_diag_bound {M : Mat V R} {t : R}
    (hM : IsGamma2Witness M t) (i : V) (h1 : M i i = 1) : (1 : R) ≤ t := by
  rcases hM with ⟨P, Q, hblock, hPd, hQd⟩
  let w : V ⊕ V → R := fun x => match x with | Sum.inl _ => 1 | Sum.inr _ => -1
  have h2 : 0 ≤ Mat.quadForm [Sum.inl i, Sum.inr i] (Mat.block2 P M Q) w :=
    isPosCombPSD_quadForm_nonneg [Sum.inl i, Sum.inr i] hblock w
  dsimp only [Mat.quadForm, w] at h2
  simp only [sumL_cons, sumL_nil, Mat.block2, add_zero',
             OrderedCommRing.one_mul, mul_one', neg_mul', mul_neg', neg_neg', h1] at h2
  have hlin : (P i i + -(1 : R)) + (-(1 : R) + Q i i) = (P i i + Q i i) - ((1 : R) + (1 : R)) := by
    simp only [OrderedCommRing.sub_eq_add_neg, neg_add', OrderedCommRing.add_assoc]
    congr 1
    rw [OrderedCommRing.add_comm (-(1 : R)) (Q i i), ← OrderedCommRing.add_assoc,
        OrderedCommRing.add_comm (-(1 : R)) (Q i i), OrderedCommRing.add_assoc]
  rw [hlin] at h2
  have hq : (1 : R) + (1 : R) ≤ P i i + Q i i := le_of_sub_nonneg h2
  exact le_of_two_mul_le (OrderedCommRing.le_trans hq (add_le_add' (hPd i) (hQd i)))

/-- **Bucket 29 `H6` collapse:** `γ₂(J_V) ≤ 1` (exact witness `P = Q = J_V`). -/
theorem gamma2_allOnes_le_one : IsGamma2Witness (Mat.allOnes : Mat V R) 1 := by
  refine ⟨Mat.allOnes, Mat.allOnes, ?_,
          fun _ => OrderedCommRing.le_refl 1,
          fun _ => OrderedCommRing.le_refl 1⟩
  have hEq : Mat.block2 (Mat.allOnes : Mat V R) Mat.allOnes Mat.allOnes = Mat.allOnes := by
    funext x y; cases x <;> cases y <;> rfl
  rw [hEq]; exact isPosCombPSD_allOnes

/-- **Paulsen `2×2` symmetrization (cleared denominators, over any `OrderedCommRing`):**
    Any asymmetric `(P, Q)` Paulsen dilation `[[P, J], [J, Q]] ⪰ 0` with `P, Q` supported on `G`
    and `P_{ii} = Q_{ii} = t` collapses via `S := P + Q` directly to a doubled OR-Gram of `G`
    satisfying `S - 2·J ⪰ 0`! -/
theorem paulsen_symmetrization_ring {G : SimpleGraph V} {t : R} {P Q : Mat V R}
    (hblock : IsPosCombPSD (Mat.block2 P Mat.allOnes Q))
    (hPdiag : ∀ i, P i i = t) (hQdiag : ∀ i, Q i i = t)
    (hPna : ∀ i j, i ≠ j → ¬ G.Adj i j → P i j = 0)
    (hQna : ∀ i j, i ≠ j → ¬ G.Adj i j → Q i j = 0) :
    let S := Mat.add P Q
    IsPosCombPSD S ∧
    (∀ i, S i i = t + t) ∧
    (∀ i j, i ≠ j → ¬ G.Adj i j → S i j = 0) ∧
    IsPosCombPSD (Mat.sub S (Mat.smul (twoOf R) Mat.allOnes)) := by
  intro S
  have hPpsd : IsPosCombPSD P := by
    have hEq : P = Mat.comap Sum.inl (Mat.block2 P Mat.allOnes Q) := rfl
    rw [hEq]; exact isPosCombPSD_comap _ hblock
  have hQpsd : IsPosCombPSD Q := by
    have hEq : Q = Mat.comap Sum.inr (Mat.block2 P Mat.allOnes Q) := rfl
    rw [hEq]; exact isPosCombPSD_comap _ hblock
  refine ⟨isPosCombPSD_add hPpsd hQpsd,
          fun i => by simp [S, Mat.add, hPdiag, hQdiag],
          fun i j hne hna => by simp [S, Mat.add, hPna i j hne hna, hQna i j hne hna, add_zero'],
          ?_⟩
  -- Congruence by `[I, -I]ᵀ` gives `(P + Q) - 2J ⪰ 0`!
  rcases hblock with ⟨fs, hw, hEq⟩
  refine ⟨fs.map (fun p => (p.1, fun i => p.2 (Sum.inl i) - p.2 (Sum.inr i))), ?_, ?_⟩
  · intro q hq
    rcases List.mem_map.mp hq with ⟨p, hp, rfl⟩
    exact hw p hp
  · intro i j
    rw [sumL_map]
    have hPij := hEq (Sum.inl i) (Sum.inl j)
    have hQij := hEq (Sum.inr i) (Sum.inr j)
    have hMij := hEq (Sum.inl i) (Sum.inr j)
    have hMji := hEq (Sum.inr i) (Sum.inl j)
    simp only [Mat.block2, Mat.allOnes] at hPij hQij hMij hMji
    simp only [S, Mat.sub, Mat.add, Mat.smul, Mat.allOnes, mul_one', twoOf]
    rw [OrderedCommRing.add_comm (1 : R) 1]
    rw [hPij, hQij]
    have hMsum : (1 : R) + 1 =
        sumL fs (fun p => p.1 * (p.2 (Sum.inl i) * p.2 (Sum.inr j))) +
        sumL fs (fun p => p.1 * (p.2 (Sum.inr i) * p.2 (Sum.inl j))) := by
      rw [← hMij, ← hMji]
    rw [hMsum, ← sumL_add, ← sumL_add, ← sumL_sub]
    apply sumL_congr; intro p _
    rw [← OrderedCommRing.mul_add, ← OrderedCommRing.mul_add, ← mul_sub']
    congr 1
    rw [sub_mul', mul_sub', mul_sub']
    simp only [OrderedCommRing.sub_eq_add_neg, neg_add', neg_neg', OrderedCommRing.add_assoc]
    congr 1
    rw [OrderedCommRing.add_comm (p.2 (Sum.inr i) * p.2 (Sum.inr j)), OrderedCommRing.add_assoc]

/-- **Paulsen `2×2` symmetrization over an `OrderedField`:**
    Any asymmetric `(P, Q)` Paulsen dilation of `J` with `0 < t` yields a literal
    scalar Lovász-feasible OR-Gram `B := (2t)⁻¹ • (P + Q)` at the **exact same `t`**. -/
theorem paulsen_symmetrization_field {R : Type w} [OrderedField R] {G : SimpleGraph V} {t : R} {P Q : Mat V R}
    (ht0 : 0 ≤ t) (htne : t ≠ 0)
    (hblock : IsPosCombPSD (Mat.block2 P Mat.allOnes Q))
    (hPdiag : ∀ i, P i i = t) (hQdiag : ∀ i, Q i i = t)
    (hPna : ∀ i j, i ≠ j → ¬ G.Adj i j → P i j = 0)
    (hQna : ∀ i j, i ≠ j → ¬ G.Adj i j → Q i j = 0) :
    IsLovaszFeasible G t (Mat.smul (twoOf R * t)⁻¹ (Mat.add P Q)) := by
  have hring := paulsen_symmetrization_ring hblock hPdiag hQdiag hPna hQna
  have h2t_nn : 0 ≤ twoOf R * t := OrderedCommRing.mul_nonneg twoOf_nonneg ht0
  have h2t_ne : twoOf R * t ≠ 0 := mul_ne_zero' twoOf_ne_zero htne
  have hinv_nn : (0 : R) ≤ (twoOf R * t)⁻¹ := OrderedField.inv_nonneg h2t_nn
  have hBpsd : IsPosCombPSD (Mat.smul (twoOf R * t)⁻¹ (Mat.add P Q)) :=
    isPosCombPSD_smul hinv_nn hring.1
  have hBdiag : ∀ i, Mat.smul (twoOf R * t)⁻¹ (Mat.add P Q) i i = 1 := by
    intro i
    simp only [Mat.smul, hring.2.1 i, ← twoOf_mul t]
    exact inv_mul_cancel' h2t_ne
  have hBna : ∀ i j, i ≠ j → ¬ G.Adj i j → Mat.smul (twoOf R * t)⁻¹ (Mat.add P Q) i j = 0 := by
    intro i j hne hna
    simp only [Mat.smul, hring.2.2.1 i j hne hna, mul_zero']
  refine ⟨⟨hBpsd, hBdiag, hBna⟩, ?_⟩
  · have hhalf : IsPosCombPSD (Mat.smul (twoOf R)⁻¹ (Mat.sub (Mat.add P Q) (Mat.smul (twoOf R) Mat.allOnes))) :=
      isPosCombPSD_smul (OrderedField.inv_nonneg twoOf_nonneg) hring.2.2.2
    have hEq :
        Mat.sub (Mat.smul t (Mat.smul (twoOf R * t)⁻¹ (Mat.add P Q))) Mat.allOnes =
        Mat.smul (twoOf R)⁻¹ (Mat.sub (Mat.add P Q) (Mat.smul (twoOf R) Mat.allOnes)) := by
      funext i j
      simp only [Mat.sub, Mat.smul, Mat.allOnes, mul_sub', mul_one']
      congr 1
      · rw [← OrderedCommRing.mul_assoc]
        congr 1
        have hinv : (twoOf R * t)⁻¹ = (twoOf R)⁻¹ * t⁻¹ := by
          apply add_left_cancel' (a := 0)
          rw [OrderedCommRing.zero_add, OrderedCommRing.zero_add]
          have h1 : (twoOf R * t) * ((twoOf R)⁻¹ * t⁻¹) = 1 := by
            calc (twoOf R * t) * ((twoOf R)⁻¹ * t⁻¹)
                = (twoOf R * (twoOf R)⁻¹) * (t * t⁻¹) := by
                    rw [OrderedCommRing.mul_assoc (twoOf R) t, mul_left_comm' t (twoOf R)⁻¹,
                        ← OrderedCommRing.mul_assoc (twoOf R) (twoOf R)⁻¹]
              _ = 1 * 1 := by rw [OrderedField.mul_inv_cancel twoOf_ne_zero,
                                  OrderedField.mul_inv_cancel htne]
              _ = 1 := OrderedCommRing.one_mul 1
          calc (twoOf R * t)⁻¹
              = (twoOf R * t)⁻¹ * 1 := (mul_one' _).symm
            _ = (twoOf R * t)⁻¹ * ((twoOf R * t) * ((twoOf R)⁻¹ * t⁻¹)) := by rw [h1]
            _ = ((twoOf R * t)⁻¹ * (twoOf R * t)) * ((twoOf R)⁻¹ * t⁻¹) := (OrderedCommRing.mul_assoc _ _ _).symm
            _ = 1 * ((twoOf R)⁻¹ * t⁻¹) := by rw [inv_mul_cancel' h2t_ne]
            _ = (twoOf R)⁻¹ * t⁻¹ := OrderedCommRing.one_mul _
        rw [hinv, OrderedCommRing.mul_comm (twoOf R)⁻¹ t⁻¹,
            ← OrderedCommRing.mul_assoc t t⁻¹,
            OrderedField.mul_inv_cancel htne, OrderedCommRing.one_mul]
      · exact (inv_mul_cancel' twoOf_ne_zero).symm
    rw [hEq]; exact hhalf

/-- **Converse (`IsLovaszFeasible → Paulsen 2×2 dilation`):**
    Take `P = Q = t·B`, `M = J`: `[[tB, J], [J, tB]] = J_2 ⊗ J + I_2 ⊗ (tB - J) ⪰ 0`. -/
theorem lovasz_to_paulsen {G : SimpleGraph V} {t : R} {B : Mat V R}
    (hL : IsLovaszFeasible G t B) :
    IsPosCombPSD (Mat.block2 (Mat.smul t B) Mat.allOnes (Mat.smul t B)) ∧
    (∀ i, Mat.smul t B i i = t) ∧
    (∀ i j, i ≠ j → ¬ G.Adj i j → Mat.smul t B i j = 0) := by
  refine ⟨?_,
          fun i => by simp [Mat.smul, hL.orGram.diag_one, mul_one'],
          fun i j hne hna => by simp [Mat.smul, hL.orGram.zero_nonadj i j hne hna, mul_zero']⟩
  have hdiag : IsPosCombPSD (Mat.block2 (Mat.sub (Mat.smul t B) Mat.allOnes) Mat.zero
                                         (Mat.sub (Mat.smul t B) Mat.allOnes)) := by
    have h1 : IsPosCombPSD (Mat.block2 (Mat.sub (Mat.smul t B) Mat.allOnes) Mat.zero Mat.zero) := by
      rcases hL.handle_psd with ⟨fs, hw, hEq⟩
      refine ⟨fs.map (fun p => (p.1, fun x => match x with | Sum.inl i => p.2 i | Sum.inr _ => 0)), ?_, ?_⟩
      · intro q hq; rcases List.mem_map.mp hq with ⟨p, hp, rfl⟩; exact hw p hp
      · intro x y; rw [sumL_map]
        cases x <;> cases y <;> simp [Mat.block2, Mat.zero, hEq, mul_zero', zero_mul', sumL_zero]
    have h2 : IsPosCombPSD (Mat.block2 Mat.zero Mat.zero (Mat.sub (Mat.smul t B) Mat.allOnes)) := by
      rcases hL.handle_psd with ⟨fs, hw, hEq⟩
      refine ⟨fs.map (fun p => (p.1, fun x => match x with | Sum.inl _ => 0 | Sum.inr i => p.2 i)), ?_, ?_⟩
      · intro q hq; rcases List.mem_map.mp hq with ⟨p, hp, rfl⟩; exact hw p hp
      · intro x y; rw [sumL_map]
        cases x <;> cases y <;> simp [Mat.block2, Mat.zero, hEq, mul_zero', zero_mul', sumL_zero]
    have hsum :
        Mat.block2 (Mat.sub (Mat.smul t B) Mat.allOnes) Mat.zero (Mat.sub (Mat.smul t B) Mat.allOnes) =
        Mat.add (Mat.block2 (Mat.sub (Mat.smul t B) Mat.allOnes) Mat.zero Mat.zero)
                (Mat.block2 Mat.zero Mat.zero (Mat.sub (Mat.smul t B) Mat.allOnes)) := by
      funext x y; cases x <;> cases y <;> simp [Mat.block2, Mat.add, Mat.zero, add_zero', OrderedCommRing.zero_add]
    rw [hsum]; exact isPosCombPSD_add h1 h2
  have hdecomp :
      Mat.block2 (Mat.smul t B) Mat.allOnes (Mat.smul t B) =
      Mat.add Mat.allOnes
              (Mat.block2 (Mat.sub (Mat.smul t B) Mat.allOnes) Mat.zero
                          (Mat.sub (Mat.smul t B) Mat.allOnes)) := by
    funext x y
    cases x <;> cases y
    · rename_i i j
      dsimp only [Mat.block2, Mat.add, Mat.allOnes, Mat.sub, Mat.smul]
      calc t * B i j = 0 + t * B i j := (OrderedCommRing.zero_add _).symm
        _ = (1 + -1) + t * B i j := by rw [OrderedCommRing.add_neg_cancel]
        _ = 1 + (t * B i j - 1) := by
              rw [OrderedCommRing.sub_eq_add_neg, OrderedCommRing.add_assoc,
                  OrderedCommRing.add_comm (-1)]
    · simp [Mat.block2, Mat.add, Mat.allOnes, Mat.zero, add_zero']
    · simp [Mat.block2, Mat.add, Mat.allOnes, Mat.zero, add_zero']
    · rename_i i j
      dsimp only [Mat.block2, Mat.add, Mat.allOnes, Mat.sub, Mat.smul]
      calc t * B i j = 0 + t * B i j := (OrderedCommRing.zero_add _).symm
        _ = (1 + -1) + t * B i j := by rw [OrderedCommRing.add_neg_cancel]
        _ = 1 + (t * B i j - 1) := by
              rw [OrderedCommRing.sub_eq_add_neg, OrderedCommRing.add_assoc,
                  OrderedCommRing.add_comm (-1)]
  rw [hdecomp]; exact isPosCombPSD_add isPosCombPSD_allOnes hdiag

/-- **Bucket 29 `H2b ⊆ TH(Ḡ)` collapse (cleared denominators, zero `sqrt`!):**
    For any `[[P, M], [Mᵀ, Q]] ⪰ 0` with `P, Q` vanishing on non-edges of `G`,
    the symmetrized matrix `S := P + Q` is PSD, vanishes on non-edges of `G`, and
    dominates `2 · diag(M)` entrywise (`M_{ii} + M_{ii} ≤ S_{ii}`). -/
theorem paulsen_H2b_amgm_collapse {G : SimpleGraph V} {P M Q : Mat V R}
    (hblock : IsPosCombPSD (Mat.block2 P M Q))
    (hPna : ∀ i j, i ≠ j → ¬ G.Adj i j → P i j = 0)
    (hQna : ∀ i j, i ≠ j → ¬ G.Adj i j → Q i j = 0) :
    let S := Mat.add P Q
    IsPosCombPSD S ∧
    (∀ i j, i ≠ j → ¬ G.Adj i j → S i j = 0) ∧
    (∀ i, M i i + M i i ≤ S i i) := by
  intro S
  have hPpsd : IsPosCombPSD P := by
    have hEq : P = Mat.comap Sum.inl (Mat.block2 P M Q) := rfl
    rw [hEq]; exact isPosCombPSD_comap _ hblock
  have hQpsd : IsPosCombPSD Q := by
    have hEq : Q = Mat.comap Sum.inr (Mat.block2 P M Q) := rfl
    rw [hEq]; exact isPosCombPSD_comap _ hblock
  refine ⟨isPosCombPSD_add hPpsd hQpsd,
          fun i j hne hna => by simp [S, Mat.add, hPna i j hne hna, hQna i j hne hna, add_zero'],
          ?_⟩
  intro i
  let w : V ⊕ V → R := fun x => match x with | Sum.inl _ => 1 | Sum.inr _ => -1
  have h2 : 0 ≤ Mat.quadForm [Sum.inl i, Sum.inr i] (Mat.block2 P M Q) w :=
    isPosCombPSD_quadForm_nonneg [Sum.inl i, Sum.inr i] hblock w
  dsimp only [Mat.quadForm, w] at h2
  simp only [sumL_cons, sumL_nil, Mat.block2, add_zero',
             OrderedCommRing.one_mul, mul_one', neg_mul', mul_neg', neg_neg'] at h2
  have hlin : (P i i + -(M i i)) + (-(M i i) + Q i i) =
      (P i i + Q i i) - (M i i + M i i) := by
    simp only [OrderedCommRing.sub_eq_add_neg, neg_add', OrderedCommRing.add_assoc]
    congr 1
    rw [OrderedCommRing.add_comm (-(M i i)) (Q i i), ← OrderedCommRing.add_assoc,
        OrderedCommRing.add_comm (-(M i i)) (Q i i), OrderedCommRing.add_assoc]
  rw [hlin] at h2
  exact le_of_sub_nonneg h2

/-- **Bucket 29 `γ₂`-gap primal-dual Schur theorem:**
    Given `[[P, M], [Mᵀ, Q]] ⪰ 0` with `P, Q` `t`-scaled OR-Grams of `G` and `M = 1` on
    diagonal and non-edges, taking the Schur product with `J₂ ⊗ X` (for any edge-zero `X ⪰ 0`)
    collapses `P ∘ X` and `Q ∘ X` to `t · diag(X)` and forces `⟨J, X⟩_F ≤ t · Tr(X)`. -/
theorem gamma2_gap_via_schur_duality [DecidableEq V] {G : SimpleGraph V} {xs : List V}
    (hE : FullEnum V xs) {t : R} {P M Q X : Mat V R}
    (hblock : IsPosCombPSD (Mat.block2 P M Q))
    (hPdiag : ∀ i, P i i = t) (hQdiag : ∀ i, Q i i = t)
    (hPna : ∀ i j, i ≠ j → ¬ G.Adj i j → P i j = 0)
    (hQna : ∀ i j, i ≠ j → ¬ G.Adj i j → Q i j = 0)
    (hMdiag : ∀ i, M i i = 1) (hMna : ∀ i j, i ≠ j → ¬ G.Adj i j → M i j = 1)
    (hX : IsPosCombPSD X) (hXedge : ∀ i j, G.Adj i j → X i j = 0) :
    Mat.frobInner xs Mat.allOnes X ≤ t * Mat.matTrace xs X := by
  have hJX : IsPosCombPSD (Mat.block2 X X X) := by
    have hEq : Mat.block2 X X X = Mat.comap (fun x : V ⊕ V => match x with | Sum.inl i => i | Sum.inr i => i) X := by
      funext x y; cases x <;> cases y <;> simp [Mat.block2, Mat.comap, isPosCombPSD_symm hX _ _]
    rw [hEq]; exact isPosCombPSD_comap _ hX
  have hSchur := schur_product_isPosCombPSD hblock hJX
  have hdiagX : ∀ i j, (if i = j then t * X i i else 0) = P i j * X i j := by
    intro i j
    by_cases hij : i = j
    · subst hij; simp [hPdiag]
    · by_cases hadj : G.Adj i j
      · simp [hij, hXedge i j hadj, mul_zero']
      · simp [hij, hPna i j hij hadj, zero_mul']
  have hdiagQ : ∀ i j, (if i = j then t * X i i else 0) = Q i j * X i j := by
    intro i j
    by_cases hij : i = j
    · subst hij; simp [hQdiag]
    · by_cases hadj : G.Adj i j
      · simp [hij, hXedge i j hadj, mul_zero']
      · simp [hij, hQna i j hij hadj, zero_mul']
  have hMX : ∀ i j, X i j = M i j * X i j := by
    intro i j
    by_cases hij : i = j
    · subst hij; simp [hMdiag, OrderedCommRing.one_mul]
    · by_cases hadj : G.Adj i j
      · simp [hXedge i j hadj, mul_zero']
      · simp [hMna i j hij hadj, OrderedCommRing.one_mul]
  -- Evaluate quadratic form on `(1, -1)`
  let w : V ⊕ V → R := fun x => match x with | Sum.inl _ => 1 | Sum.inr _ => -1
  have hq := isPosCombPSD_quadForm_nonneg (sumList xs xs) hSchur w
  have heval :
      Mat.quadForm (sumList xs xs) (Mat.hadamard (Mat.block2 P M Q) (Mat.block2 X X X)) w =
      (t * Mat.matTrace xs X - Mat.frobInner xs Mat.allOnes X) +
      (t * Mat.matTrace xs X - Mat.frobInner xs Mat.allOnes X) := by
    unfold Mat.quadForm; dsimp only [w]
    simp only [sumL_sumList, Mat.hadamard, Mat.block2,
               OrderedCommRing.one_mul, mul_one', neg_mul', mul_neg', neg_neg']
    have hsumP : sumL xs (fun i => sumL xs (fun j => P i j * X i j)) = t * Mat.matTrace xs X := by
      unfold Mat.matTrace
      rw [← sumL_mul_left]
      apply sumL_congr; intro i _
      calc sumL xs (fun j => P i j * X i j)
          = sumL xs (fun j => if i = j then t * X i i else 0) :=
              sumL_congr xs (fun j _ => (hdiagX i j).symm)
        _ = t * X i i := sumL_single_rev hE.nodup (hE.mem_all i) _
    have hsumQ : sumL xs (fun i => sumL xs (fun j => Q i j * X i j)) = t * Mat.matTrace xs X := by
      unfold Mat.matTrace
      rw [← sumL_mul_left]
      apply sumL_congr; intro i _
      calc sumL xs (fun j => Q i j * X i j)
          = sumL xs (fun j => if i = j then t * X i i else 0) :=
              sumL_congr xs (fun j _ => (hdiagQ i j).symm)
        _ = t * X i i := sumL_single_rev hE.nodup (hE.mem_all i) _
    have hsumM1 : sumL xs (fun i => sumL xs (fun j => -(M i j * X i j))) =
        -Mat.frobInner xs Mat.allOnes X := by
      unfold Mat.frobInner Mat.allOnes
      simp only [sumL_neg, OrderedCommRing.one_mul]
      congr 1; apply sumL_congr; intro i _; apply sumL_congr; intro j _; exact (hMX i j).symm
    have hsumM2 : sumL xs (fun i => sumL xs (fun j => -(M j i * X j i))) =
        -Mat.frobInner xs Mat.allOnes X := by
      rw [sumL_comm]
      exact hsumM1
    simp only [sumL_add]
    calc (sumL xs (fun i => sumL xs (fun j => P i j * X i j)) +
           sumL xs (fun i => sumL xs (fun j => -(M i j * X i j)))) +
         (sumL xs (fun i => sumL xs (fun j => -(M j i * X j i))) +
           sumL xs (fun i => sumL xs (fun j => Q i j * X i j)))
        = (t * Mat.matTrace xs X + -Mat.frobInner xs Mat.allOnes X) +
          (-Mat.frobInner xs Mat.allOnes X + t * Mat.matTrace xs X) := by
            rw [hsumP, hsumQ, hsumM1, hsumM2]
      _ = (t * Mat.matTrace xs X - Mat.frobInner xs Mat.allOnes X) +
          (t * Mat.matTrace xs X - Mat.frobInner xs Mat.allOnes X) := by
            rw [OrderedCommRing.add_comm (-Mat.frobInner xs Mat.allOnes X) (t * Mat.matTrace xs X),
                OrderedCommRing.sub_eq_add_neg]
  rw [heval] at hq
  exact le_of_sub_nonneg (zero_le_of_two_mul_nonneg hq)

end SchurAndGamma2

section SchurAndGamma2Field

variable {V : Type u} {K : Type v} {R : Type w} [OrderedField R]

/-- **Joint Bucket 29 Collapse Theorem (`M_k`-amplified asymmetric `(P, Q)` Paulsen dilation
    → scalar Lovász `ϑ(G)`):**
    Given ANY unital state `ρ` on `M_K(R)` and ANY `M_k`-amplified Paulsen `2×2` dilation
    `[[P, J_V ⊗ I_K], [J_V ⊗ I_K, Q]] ⪰ 0` with `P, Q` block-diagonal `t·I_K` and block-zero
    on non-edges of `G`, compressing by `ρ` and symmetrizing yields a scalar Lovász-feasible
    OR-Gram `B := (2t)⁻¹ • (Φ_ρ(P) + Φ_ρ(Q))` at the **exact same `t`**. -/
theorem amp_paulsen_collapses_to_lovasz [DecidableEq K]
    {ys : List K} (hEK : FullEnum K ys) {ρ : Mat K R} (hρ : UnitalState ys ρ)
    {G : SimpleGraph V} {t : R} (ht0 : 0 ≤ t) (htne : t ≠ 0)
    {P Q : Mat (V × K) R}
    (hblock : IsPosCombPSD (Mat.block2 P (Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)) Q))
    (hPdiag : ∀ i a b, P (i, a) (i, b) = if a = b then t else 0)
    (hQdiag : ∀ i a b, Q (i, a) (i, b) = if a = b then t else 0)
    (hPna : ∀ i j a b, i ≠ j → ¬ G.Adj i j → P (i, a) (j, b) = 0)
    (hQna : ∀ i j a b, i ≠ j → ¬ G.Adj i j → Q (i, a) (j, b) = 0) :
    IsLovaszFeasible G t (Mat.smul (twoOf R * t)⁻¹
      (Mat.add (stateCompress ys ρ P) (stateCompress ys ρ Q))) := by
  -- Reindex `((V × K) ⊕ (V × K))` to `((V ⊕ V) × K)` and apply `stateCompress`.
  let reidx : (V ⊕ V) × K → (V × K) ⊕ (V × K)
    | (Sum.inl i, a) => Sum.inl (i, a)
    | (Sum.inr i, a) => Sum.inr (i, a)
  have hreidx_psd : IsPosCombPSD (Mat.comap reidx
      (Mat.block2 P (Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)) Q)) :=
    isPosCombPSD_comap reidx hblock
  have hcomp_psd := stateCompress_preserves_isPosCombPSD ys hρ.psd hreidx_psd
  have hcomp_eq :
      stateCompress ys ρ (Mat.comap reidx
        (Mat.block2 P (Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)) Q)) =
      Mat.block2 (stateCompress ys ρ P) Mat.allOnes (stateCompress ys ρ Q) := by
    funext x y
    have hM : stateCompress ys ρ (Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)) = Mat.allOnes :=
      stateCompress_kron_id hEK hρ Mat.allOnes
    cases x <;> cases y
    · rfl
    · exact congrFun (congrFun hM _) _
    · -- `(inr i, inl j)` has `M_{j,i}` transposed in `block2`; `ρ` symmetric preserves `J = Jᵀ`.
      unfold stateCompress Mat.comap Mat.block2 Mat.kron Mat.allOnes Mat.idMat
      calc sumL ys (fun a => sumL ys (fun b => ρ b a * ((1 : R) * if b = a then 1 else 0)))
          = sumL ys (fun a => sumL ys (fun b => if b = a then ρ a a else 0)) := by
              apply sumL_congr; intro a _; apply sumL_congr; intro b _
              by_cases hba : b = a
              · subst hba; simp [mul_one']
              · simp [hba, mul_zero']
        _ = sumL ys (fun a => ρ a a) := by
              apply sumL_congr; intro a _; exact sumL_single hEK.nodup (hEK.mem_all a) _
        _ = 1 := hρ.trace_one
    · rfl
  rw [hcomp_eq] at hcomp_psd
  have hdiag_comp : ∀ (A : Mat (V × K) R),
      (∀ i a b, A (i, a) (i, b) = if a = b then t else 0) →
      ∀ i, stateCompress ys ρ A i i = t := by
    intro A hA i
    unfold stateCompress
    calc sumL ys (fun a => sumL ys (fun b => ρ b a * A (i, a) (i, b)))
        = sumL ys (fun a => sumL ys (fun b => if a = b then ρ a a * t else 0)) := by
            apply sumL_congr; intro a _; apply sumL_congr; intro b _
            rw [hA i a b]
            by_cases hab : a = b
            · subst hab; simp
            · simp [hab, mul_zero']
      _ = sumL ys (fun a => ρ a a * t) := by
            apply sumL_congr; intro a _; exact sumL_single_rev hEK.nodup (hEK.mem_all a) _
      _ = Mat.matTrace ys ρ * t := sumL_mul_right _ _ _
      _ = t := by rw [hρ.trace_one, OrderedCommRing.one_mul]
  have hna_comp : ∀ (A : Mat (V × K) R),
      (∀ i j a b, i ≠ j → ¬ G.Adj i j → A (i, a) (j, b) = 0) →
      ∀ i j, i ≠ j → ¬ G.Adj i j → stateCompress ys ρ A i j = 0 := by
    intro A hA i j hne hna
    unfold stateCompress
    rw [sumL_congr ys (g := fun _ => (0 : R)) (fun a _ => by
      rw [sumL_congr ys (g := fun _ => (0 : R)) (fun b _ => by
        rw [hA i j a b hne hna, mul_zero']), sumL_zero]), sumL_zero]
  exact paulsen_symmetrization_field ht0 htne hcomp_psd
    (hdiag_comp P hPdiag) (hdiag_comp Q hQdiag)
    (hna_comp P hPna) (hna_comp Q hQna)

/-- **Exact equivalence (`ϑ^(k)_Paulsen(G) = ϑ(G)`):**
    For any `0 < t` and any finite nonempty amplification size `K` (with `FullEnum K ys`),
    there exists an `M_k`-amplified asymmetric `(P, Q)` Paulsen `2×2` dilation of `J_V ⊗ I_K`
    at `t` **if and only if** there exists a scalar Lovász-feasible OR-Gram of `G` at `t`! -/
theorem amp_paulsen_equiv_lovasz [DecidableEq K]
    {ys : List K} (hEK : FullEnum K ys) (hneK : ys ≠ [])
    {G : SimpleGraph V} {t : R} (ht0 : 0 ≤ t) (htne : t ≠ 0) :
    (∃ P Q : Mat (V × K) R,
      IsPosCombPSD (Mat.block2 P (Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)) Q) ∧
      (∀ i a b, P (i, a) (i, b) = if a = b then t else 0) ∧
      (∀ i a b, Q (i, a) (i, b) = if a = b then t else 0) ∧
      (∀ i j a b, i ≠ j → ¬ G.Adj i j → P (i, a) (j, b) = 0) ∧
      (∀ i j a b, i ≠ j → ¬ G.Adj i j → Q (i, a) (j, b) = 0)) ↔
    (∃ B : Mat V R, IsLovaszFeasible G t B) := by
  constructor
  · rintro ⟨P, Q, hblock, hPd, hQd, hPna, hQna⟩
    -- Pick a concrete pure unital state `ρ = e_{a₀} e_{a₀}ᵀ` for the first element `a₀ ∈ ys`.
    cases ys with
    | nil => exact absurd rfl hneK
    | cons a₀ rest =>
      let e0 : K → R := fun a => if a = a₀ then 1 else 0
      have hρ : UnitalState (a₀ :: rest) (Mat.rankOne e0) := by
        refine ⟨isPosCombPSD_rankOne e0, ?_⟩
        unfold Mat.matTrace Mat.rankOne
        have hEq : sumL (a₀ :: rest) (fun a => e0 a * e0 a) =
            sumL (a₀ :: rest) (fun a => if a = a₀ then (1 : R) else 0) := by
          apply sumL_congr; intro a _
          by_cases h : a = a₀ <;> simp [e0, h, OrderedCommRing.one_mul, zero_mul']
        rw [hEq]
        exact sumL_single hEK.nodup (List.mem_cons_self ..) 1
      exact ⟨_, amp_paulsen_collapses_to_lovasz hEK hρ ht0 htne hblock hPd hQd hPna hQna⟩
  · rintro ⟨B, hL⟩
    have hP := lovasz_to_paulsen hL
    let A : Mat (V × K) R := Mat.kron (Mat.smul t B) (Mat.idMat : Mat K R)
    let M : Mat (V × K) R := Mat.kron (Mat.allOnes : Mat V R) (Mat.idMat : Mat K R)
    refine ⟨A, A, ?_, ?_, ?_, ?_, ?_⟩
    · have hkron := kron_isPosCombPSD hP.1 (isPosCombPSD_idMat hEK)
      let fwd : (V × K) ⊕ (V × K) → (V ⊕ V) × K
        | Sum.inl (i, a) => (Sum.inl i, a)
        | Sum.inr (i, a) => (Sum.inr i, a)
      have hEq : Mat.block2 A M A = Mat.comap fwd
          (Mat.kron (Mat.block2 (Mat.smul t B) Mat.allOnes (Mat.smul t B)) (Mat.idMat : Mat K R)) := by
        funext x y
        cases x with
        | inl p => cases y with
          | inl q => rfl
          | inr q => rfl
        | inr p => cases y with
          | inl q => simp [Mat.block2, Mat.comap, Mat.kron, Mat.allOnes, Mat.idMat, M, fwd, eq_comm]
          | inr q => rfl
      rw [hEq]; exact isPosCombPSD_comap fwd hkron
    · intro i a b; simp [A, Mat.kron, Mat.idMat, hP.2.1]; by_cases h : a = b <;> simp [h, mul_one', mul_zero']
    · intro i a b; simp [A, Mat.kron, Mat.idMat, hP.2.1]; by_cases h : a = b <;> simp [h, mul_one', mul_zero']
    · intro i j a b hne hna; simp [A, Mat.kron, hP.2.2 i j hne hna, zero_mul']
    · intro i j a b hne hna; simp [A, Mat.kron, hP.2.2 i j hne hna, zero_mul']

end SchurAndGamma2Field

/-! ## 7. Concrete Kernel-Checked `Rat` Witnesses & Falsifiers -/

section ConcreteExamples

/-! Helper lemmas turning `Rat.divInt` arithmetic into decidable `Int` checks. -/

private abbrev q (n d : Int) : Rat := Rat.divInt n d

private theorem q_eq_iff {n₁ d₁ n₂ d₂ : Int} (h₁ : d₁ ≠ 0) (h₂ : d₂ ≠ 0) :
    q n₁ d₁ = q n₂ d₂ ↔ n₁ * d₂ = n₂ * d₁ :=
  Rat.divInt_eq_divInt_iff h₁ h₂

private theorem q_add {n₁ d₁ n₂ d₂ : Int} (h₁ : d₁ ≠ 0) (h₂ : d₂ ≠ 0) :
    q n₁ d₁ + q n₂ d₂ = q (n₁ * d₂ + n₂ * d₁) (d₁ * d₂) :=
  Rat.divInt_add_divInt n₁ n₂ h₁ h₂

private theorem q_mul (n₁ d₁ n₂ d₂ : Int) :
    q n₁ d₁ * q n₂ d₂ = q (n₁ * n₂) (d₁ * d₂) :=
  Rat.divInt_mul_divInt n₁ n₂

private theorem q_sub {n₁ d₁ n₂ d₂ : Int} (h₁ : d₁ ≠ 0) (h₂ : d₂ ≠ 0) :
    q n₁ d₁ - q n₂ d₂ = q (n₁ * d₂ - n₂ * d₁) (d₁ * d₂) := by
  rw [Rat.sub_eq_add_neg]
  have hneg : -q n₂ d₂ = q (-n₂) d₂ := by
    change -(Rat.divInt n₂ d₂) = Rat.divInt (-n₂) d₂
    rw [Rat.divInt_eq_div, Rat.divInt_eq_div, Rat.div_def, Rat.div_def, Rat.intCast_neg, Rat.neg_mul]
  rw [hneg, q_add h₁ h₂]
  simp [Int.sub_eq_add_neg, Int.neg_mul]

private theorem q_intCast (z : Int) : (z : Rat) = q z 1 := by
  change (z : Rat) = Rat.divInt z 1
  rw [Rat.divInt_eq_div, Rat.div_def]
  have h1 : (1 : Rat)⁻¹ = 1 := by
    have := Rat.mul_inv_cancel (1 : Rat) (by decide)
    rwa [Rat.one_mul] at this
  rw [show ((1 : Int) : Rat) = 1 by rfl, h1, Rat.mul_one]

private theorem q_zero : (0 : Rat) = q 0 1 := by simp
private theorem q_one : (1 : Rat) = q 1 1 := by simpa using q_intCast 1
private theorem q_two : (2 : Rat) = q 2 1 := by simpa using q_intCast 2
private theorem q_three : (3 : Rat) = q 3 1 := by simpa using q_intCast 3

private theorem int_natCast_to_natCastR (m : Nat) : ((m : Int) : Rat) = natCastR Rat m := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp only [natCastR, ← ih]
    rw [show ((k + 1 : Nat) : Int) = (k : Int) + 1 by omega, Rat.intCast_add]
    rfl

private theorem q_nonneg_of_pos {n d : Int} (hn : 0 ≤ n) (hd : 0 < d) : 0 ≤ q n d := by
  have h1 : (0 : Rat) ≤ (d : Rat) := by
    cases d with
    | ofNat m =>
      change (0 : Rat) ≤ ((m : Int) : Rat)
      rw [int_natCast_to_natCastR]
      exact natCastR_nonneg m
    | negSucc m => exact absurd hd (by omega)
  have h2 : (0 : Rat) ≤ (n : Rat) := by
    cases n with
    | ofNat m =>
      change (0 : Rat) ≤ ((m : Int) : Rat)
      rw [int_natCast_to_natCastR]
      exact natCastR_nonneg m
    | negSucc m => exact absurd hn (by omega)
  have hq : q n d = (n : Rat) * ((d : Rat)⁻¹) := by
    change Rat.divInt n d = (n : Rat) * ((d : Rat)⁻¹)
    rw [Rat.divInt_eq_div, Rat.div_def]
  rw [hq]
  exact Rat.mul_nonneg h2 (OrderedField.inv_nonneg h1)

private theorem q_entry_sum4 {w1 d1 a1 da1 b1 db1 w2 d2 a2 da2 b2 db2
                               w3 d3 a3 da3 b3 db3 w4 d4 a4 da4 b4 db4 n d : Int}
    (hd1 : d1 * (da1 * db1) ≠ 0) (hd2 : d2 * (da2 * db2) ≠ 0)
    (hd3 : d3 * (da3 * db3) ≠ 0) (hd4 : d4 * (da4 * db4) ≠ 0)
    (hd : d ≠ 0)
    (h12 : d1 * (da1 * db1) * (d2 * (da2 * db2)) ≠ 0)
    (h34 : d3 * (da3 * db3) * (d4 * (da4 * db4)) ≠ 0)
    (heq :
      (((w1 * (a1 * b1)) * (d2 * (da2 * db2)) + (w2 * (a2 * b2)) * (d1 * (da1 * db1))) *
         (d3 * (da3 * db3) * (d4 * (da4 * db4))) +
       ((w3 * (a3 * b3)) * (d4 * (da4 * db4)) + (w4 * (a4 * b4)) * (d3 * (da3 * db3))) *
         (d1 * (da1 * db1) * (d2 * (da2 * db2)))) * d =
      n * ((d1 * (da1 * db1) * (d2 * (da2 * db2))) * (d3 * (da3 * db3) * (d4 * (da4 * db4))))) :
    (q w1 d1 * (q a1 da1 * q b1 db1) + q w2 d2 * (q a2 da2 * q b2 db2)) +
    (q w3 d3 * (q a3 da3 * q b3 db3) + q w4 d4 * (q a4 da4 * q b4 db4)) = q n d := by
  simp only [q_mul]
  rw [q_add hd1 hd2, q_add hd3 hd4, q_add h12 h34]
  exact (q_eq_iff (Int.mul_ne_zero h12 h34) hd).mpr heq

private theorem fin2_eq {P : Fin 2 → Prop} (h0 : P 0) (h1 : P 1) : ∀ i, P i
  | ⟨0, _⟩ => h0
  | ⟨1, _⟩ => h1

private theorem fin2_ne_10 : (1 : Fin 2) ≠ 0 := by decide
private theorem fin2_ne_01 : (0 : Fin 2) ≠ 1 := by decide

/-- Non-pure mixed unital state `ρ = diag(1/3, 2/3)` on `M_2(ℚ)`. -/
def mixedRho2 : Mat (Fin 2) Rat := Mat.diagOf (fun a => if a = 0 then q 1 3 else q 2 3)

theorem mixedRho2_unital : UnitalState (finList 2) mixedRho2 := by
  refine ⟨isPosCombPSD_diagOf (fullEnum_finList 2) (fin2_eq ?_ ?_), ?_⟩
  · show 0 ≤ if (0 : Fin 2) = 0 then q 1 3 else q 2 3
    rw [if_pos rfl]; exact q_nonneg_of_pos (by decide) (by decide)
  · show 0 ≤ if (1 : Fin 2) = 0 then q 1 3 else q 2 3
    rw [if_neg fin2_ne_10]; exact q_nonneg_of_pos (by decide) (by decide)
  · simp only [Mat.matTrace, finList, List.finRange_succ, List.finRange_zero, List.map_cons,
               List.map_nil, sumL_cons, sumL_nil, mixedRho2, Mat.diagOf, add_zero']
    show (if (0 : Fin 2) = 0 then if (0 : Fin 2) = 0 then q 1 3 else q 2 3 else 0) +
         (if (1 : Fin 2) = 1 then if (1 : Fin 2) = 0 then q 1 3 else q 2 3 else 0) = 1
    rw [if_pos rfl, if_pos rfl, if_pos rfl, if_neg fin2_ne_10, q_one, q_add (by decide) (by decide)]
    exact (q_eq_iff (by decide) (by decide)).mpr (by decide)

/-- Strictly **non-scalar, asymmetric** `M_2`-amplified OR-Gram of `K_2`:
    diagonal blocks `I_2`, off-diagonal block `A = [[1/2, -1/3], [1/3, 1/2]]`
    (`A ≠ Aᵀ`, `AᵀA = (13/36)I_2 ⪯ I_2`). -/
def ampK2Asym : Mat (Fin 2 × Fin 2) Rat
  | (0, 0), (0, 0) => q 1 1
  | (0, 1), (0, 1) => q 1 1
  | (1, 0), (1, 0) => q 1 1
  | (1, 1), (1, 1) => q 1 1
  | (0, 0), (1, 0) => q 1 2
  | (0, 0), (1, 1) => q (-1) 3
  | (0, 1), (1, 0) => q 1 3
  | (0, 1), (1, 1) => q 1 2
  | (1, 0), (0, 0) => q 1 2
  | (1, 1), (0, 0) => q (-1) 3
  | (1, 0), (0, 1) => q 1 3
  | (1, 1), (0, 1) => q 1 2
  | _, _ => q 0 1

theorem ampK2Asym_is_ampORGram : IsAmpORGram (SimpleGraph.complete 2) ampK2Asym where
  psd := by
    let v1 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 1 1 | (0, 1) => q 0 1 | (1, 0) => q 1 2 | (1, 1) => q (-1) 3
    let v2 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 0 1 | (0, 1) => q 1 1 | (1, 0) => q 1 3 | (1, 1) => q 1 2
    let v3 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 0 1 | (0, 1) => q 0 1 | (1, 0) => q 1 1 | (1, 1) => q 0 1
    let v4 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 0 1 | (0, 1) => q 0 1 | (1, 0) => q 0 1 | (1, 1) => q 1 1
    refine ⟨[(q 1 1, v1), (q 1 1, v2), (q 23 36, v3), (q 23 36, v4)], ?_, ?_⟩
    · intro p hp
      simp only [List.mem_cons, List.mem_nil_iff, or_false] at hp
      rcases hp with rfl | rfl | rfl | rfl <;> exact q_nonneg_of_pos (by decide) (by decide)
    · intro p q_idx
      rcases p with ⟨i, a⟩; rcases q_idx with ⟨j, b⟩
      revert i a j b
      apply fin2_eq <;> apply fin2_eq <;> apply fin2_eq <;> apply fin2_eq <;>
        (dsimp only [sumL_cons, sumL_nil, ampK2Asym, v1, v2, v3, v4]
         rw [add_zero', ← OrderedCommRing.add_assoc, ← OrderedCommRing.add_assoc,
             OrderedCommRing.add_assoc (_ + _)]
         symm
         exact q_entry_sum4 (by decide) (by decide) (by decide) (by decide)
           (by decide) (by decide) (by decide) (by decide))
  diag_id := by
    apply fin2_eq <;> apply fin2_eq <;> apply fin2_eq <;>
      first | (rw [if_pos rfl, q_one]; rfl) | (rw [if_neg (by decide), q_zero]; rfl)
  zero_nonadj _ _ _ _ hne hna := absurd hne hna

/-- Non-scalar `M_2`-amplified OR-Gram of `K_2` with off-diagonal block `diag(1/2, -1/2)`. -/
def ampK2Diag : Mat (Fin 2 × Fin 2) Rat
  | (0, 0), (0, 0) => q 1 1
  | (0, 1), (0, 1) => q 1 1
  | (1, 0), (1, 0) => q 1 1
  | (1, 1), (1, 1) => q 1 1
  | (0, 0), (1, 0) => q 1 2
  | (1, 0), (0, 0) => q 1 2
  | (0, 1), (1, 1) => q (-1) 2
  | (1, 1), (0, 1) => q (-1) 2
  | _, _ => q 0 1

theorem ampK2Diag_is_ampORGram : IsAmpORGram (SimpleGraph.complete 2) ampK2Diag where
  psd := by
    let v1 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 1 1 | (0, 1) => q 0 1 | (1, 0) => q 1 2 | (1, 1) => q 0 1
    let v2 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 0 1 | (0, 1) => q 1 1 | (1, 0) => q 0 1 | (1, 1) => q (-1) 2
    let v3 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 0 1 | (0, 1) => q 0 1 | (1, 0) => q 1 1 | (1, 1) => q 0 1
    let v4 : Fin 2 × Fin 2 → Rat
      | (0, 0) => q 0 1 | (0, 1) => q 0 1 | (1, 0) => q 0 1 | (1, 1) => q 1 1
    refine ⟨[(q 1 1, v1), (q 1 1, v2), (q 3 4, v3), (q 3 4, v4)], ?_, ?_⟩
    · intro p hp
      simp only [List.mem_cons, List.mem_nil_iff, or_false] at hp
      rcases hp with rfl | rfl | rfl | rfl <;> exact q_nonneg_of_pos (by decide) (by decide)
    · intro p q_idx
      rcases p with ⟨i, a⟩; rcases q_idx with ⟨j, b⟩
      revert i a j b
      apply fin2_eq <;> apply fin2_eq <;> apply fin2_eq <;> apply fin2_eq <;>
        (dsimp only [sumL_cons, sumL_nil, ampK2Diag, v1, v2, v3, v4]
         rw [add_zero', ← OrderedCommRing.add_assoc, ← OrderedCommRing.add_assoc,
             OrderedCommRing.add_assoc (_ + _)]
         symm
         exact q_entry_sum4 (by decide) (by decide) (by decide) (by decide)
           (by decide) (by decide) (by decide) (by decide))
  diag_id := by
    apply fin2_eq <;> apply fin2_eq <;> apply fin2_eq <;>
      first | (rw [if_pos rfl, q_one]; rfl) | (rw [if_neg (by decide), q_zero]; rfl)
  zero_nonadj _ _ _ _ hne hna := absurd hne hna

/-- Mixed-state compression of the asymmetric `M_2` OR-Gram gives `[[1, 1/2], [1/2, 1]]`
    (canceling the skew part `±1/3`), and is a verified scalar OR-Gram of `K_2`. -/
theorem compressed_ampK2Asym_val :
    stateCompress (finList 2) mixedRho2 ampK2Asym 0 1 = q 1 2 ∧
    IsORGram (SimpleGraph.complete 2) (stateCompress (finList 2) mixedRho2 ampK2Asym) := by
  refine ⟨?_, stateCompress_preserves_ORGram (fullEnum_finList 2) mixedRho2_unital ampK2Asym_is_ampORGram⟩
  have hfin2 : finList 2 = [0, 1] := rfl
  rw [hfin2]
  dsimp only [stateCompress, sumL_cons, sumL_nil, mixedRho2, Mat.diagOf]
  simp only [add_zero', ite_true, if_neg fin2_ne_10, if_neg fin2_ne_01,
             ampK2Asym, zero_mul', OrderedCommRing.zero_add]
  rw [q_mul, q_mul, q_add (by decide) (by decide)]
  exact (q_eq_iff (by decide) (by decide)).mpr (by decide)

/-- Mixed-state compression of `ampK2Diag` gives `[[1, -1/6], [-1/6, 1]]`, and its Schur square
    gives `[[1, 1/36], [1/36, 1]]` — both verified scalar OR-Grams of `K_2`. -/
theorem compressed_and_schur_sq_ampK2Diag :
    stateCompress (finList 2) mixedRho2 ampK2Diag 0 1 = q (-1) 6 ∧
    Mat.schurPow (stateCompress (finList 2) mixedRho2 ampK2Diag) 2 0 1 = q 1 36 ∧
    IsORGram (SimpleGraph.complete 2)
      (Mat.schurPow (stateCompress (finList 2) mixedRho2 ampK2Diag) 2) := by
  have hOR := stateCompress_preserves_ORGram (fullEnum_finList 2) mixedRho2_unital ampK2Diag_is_ampORGram
  have hval : stateCompress (finList 2) mixedRho2 ampK2Diag 0 1 = q (-1) 6 := by
    have hfin2 : finList 2 = [0, 1] := rfl
    rw [hfin2]
    dsimp only [stateCompress, sumL_cons, sumL_nil, mixedRho2, Mat.diagOf]
    simp only [add_zero', ite_true, if_neg fin2_ne_10, if_neg fin2_ne_01,
               ampK2Diag, zero_mul', OrderedCommRing.zero_add]
    rw [q_mul, q_mul, q_add (by decide) (by decide)]
    exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
  have hsq : Mat.schurPow (stateCompress (finList 2) mixedRho2 ampK2Diag) 2 0 1 = q 1 36 := by
    simp only [Mat.schurPow, Mat.hadamard, Mat.allOnes, OrderedCommRing.one_mul, hval, q_mul]
    exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
  exact ⟨hval, hsq, orGram_schurPow hOR 1⟩

/-- Verified `γ₂(B) ≤ 1` on the compressed asymmetric `K_2` OR-Gram (via `orGram_gamma2_le_one`). -/
theorem compressed_ampK2Asym_gamma2_le_one :
    IsGamma2Witness (stateCompress (finList 2) mixedRho2 ampK2Asym) 1 :=
  orGram_gamma2_le_one compressed_ampK2Asym_val.2

/-- Exact `Kbar_2` Lovász witness: `I_2` achieves `t = 2`. -/
theorem lovasz_Kbar2_eq_2 :
    IsLovaszFeasible (SimpleGraph.empty 2) (2 : Rat) (Mat.idMat : Mat (Fin 2) Rat) := by
  refine ⟨⟨isPosCombPSD_idMat (fullEnum_finList 2),
           fin2_eq (by simp [Mat.idMat]) (by simp [Mat.idMat]),
           fun i j hne _ => by simp [Mat.idMat, hne]⟩, ?_⟩
  let d : Fin 2 → Rat := fun i => if i = 0 then q 1 1 else q (-1) 1
  refine ⟨[(q 1 1, d)], ?_, ?_⟩
  · intro p hp; simp only [List.mem_singleton] at hp; rw [hp]; exact q_nonneg_of_pos (by decide) (by decide)
  · apply fin2_eq <;> apply fin2_eq
    · dsimp only [Mat.sub, Mat.smul, Mat.idMat, Mat.allOnes, d, sumL_cons, sumL_nil]
      rw [if_pos rfl, if_pos rfl, add_zero', q_two, q_one, q_mul, q_mul, q_mul,
          q_sub (by decide) (by decide)]
      exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
    · dsimp only [Mat.sub, Mat.smul, Mat.idMat, Mat.allOnes, d, sumL_cons, sumL_nil]
      rw [if_neg fin2_ne_01, if_pos rfl, if_neg fin2_ne_10, add_zero', q_two, q_zero, q_one,
          q_mul, q_mul, q_mul, q_sub (by decide) (by decide)]
      exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
    · dsimp only [Mat.sub, Mat.smul, Mat.idMat, Mat.allOnes, d, sumL_cons, sumL_nil]
      rw [if_neg fin2_ne_10, if_neg fin2_ne_10, if_pos rfl, add_zero', q_two, q_zero, q_one,
          q_mul, q_mul, q_mul, q_sub (by decide) (by decide)]
      exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
    · dsimp only [Mat.sub, Mat.smul, Mat.idMat, Mat.allOnes, d, sumL_cons, sumL_nil]
      rw [if_pos rfl, if_neg fin2_ne_10, add_zero', q_two, q_one, q_mul, q_mul, q_mul,
          q_sub (by decide) (by decide)]
      exact (q_eq_iff (by decide) (by decide)).mpr (by decide)

/-- Falsifier check: NO scalar OR-Gram of `Kbar_2` can achieve `t = 1`. -/
theorem not_lovasz_Kbar2_one (B : Mat (Fin 2) Rat) :
    ¬ IsLovaszFeasible (SimpleGraph.empty 2) (1 : Rat) B := by
  intro hL
  have hI : SimpleGraph.IsIndepList (SimpleGraph.empty 2) [0, 1] :=
    ⟨by decide, fun _ _ _ _ _ h => h⟩
  have hle : natCastR Rat 2 ≤ (1 : Rat) := lovasz_ge_indepSize hI (by decide) hL
  have hEq : natCastR Rat 2 = (2 : Rat) := by
    dsimp only [natCastR]
    rw [OrderedCommRing.zero_add, q_one, q_two, q_add (by decide) (by decide)]
    exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
  exact absurd (hEq ▸ hle) (by decide)

/-- Universal lower bound: EVERY `M_k`-amplified Lovász witness on `C_5` satisfies `t ≥ 2`. -/
theorem amp_lovasz_C5_ge_2 [DecidableEq K] {ys : List K} (hEK : FullEnum K ys)
    {ρ : Mat K Rat} (hρ : UnitalState ys ρ) {t : Rat} {B : Mat (Fin 5 × K) Rat}
    (hB : IsAmpLovaszFeasible (SimpleGraph.cycle 5) t B) : (2 : Rat) ≤ t := by
  have hI : SimpleGraph.IsIndepList (SimpleGraph.cycle 5) [0, 2] :=
    ⟨by decide, fun u hu v hv hne => by
      simp only [List.mem_cons, List.mem_nil_iff, or_false] at hu hv
      rcases hu with rfl | rfl <;> rcases hv with rfl | rfl <;>
        simp [SimpleGraph.cycle] at hne ⊢⟩
  have hle := amp_lovasz_ge_indepSize hEK hρ hI (by decide) hB
  have hEq : natCastR Rat 2 = (2 : Rat) := by
    dsimp only [natCastR]
    rw [OrderedCommRing.zero_add, q_one, q_two, q_add (by decide) (by decide)]
    exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
  exact hEq ▸ hle

/-- Universal lower bound: EVERY `M_k`-amplified Lovász witness on `C_7` satisfies `t ≥ 3`. -/
theorem amp_lovasz_C7_ge_3 [DecidableEq K] {ys : List K} (hEK : FullEnum K ys)
    {ρ : Mat K Rat} (hρ : UnitalState ys ρ) {t : Rat} {B : Mat (Fin 7 × K) Rat}
    (hB : IsAmpLovaszFeasible (SimpleGraph.cycle 7) t B) : (3 : Rat) ≤ t := by
  have hI : SimpleGraph.IsIndepList (SimpleGraph.cycle 7) [0, 2, 4] :=
    ⟨by decide, fun u hu v hv hne => by
      simp only [List.mem_cons, List.mem_nil_iff, or_false] at hu hv
      rcases hu with rfl | rfl | rfl <;> rcases hv with rfl | rfl | rfl <;>
        (simp [SimpleGraph.cycle] at hne ⊢; try decide)⟩
  have hle := amp_lovasz_ge_indepSize hEK hρ hI (by decide) hB
  have hEq : natCastR Rat 3 = (3 : Rat) := by
    dsimp only [natCastR]
    rw [OrderedCommRing.zero_add, q_one, q_three,
        q_add (by decide) (by decide), q_add (by decide) (by decide)]
    exact (q_eq_iff (by decide) (by decide)).mpr (by decide)
  exact hEq ▸ hle

end ConcreteExamples

end Bucket29Gamma2

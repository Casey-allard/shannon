/-!
# Pyramid Cap Reduction on `C_7` (Standalone Pure Lean 4.32.2)

Formalizes the exact algebraic pyramid-cap lemma on the 7-cycle `C_7`
(Obstruction Map §5 Target (b)), using zero external imports (Lean 4.32.2
core `Init` only), zero `sorry`, zero `admit`, and zero `native_decide`.

## Main Theorems

1. `indep_card_le_three` — Edge-packing proof that every independent set of `C_7`
   has cardinality at most `3`.
2. `indep_subset_indep3` — Every independent set of `C_7` is contained in one of
   the 7 maximal size-3 independent sets `I_k = {k+2, k+4, k+6} mod 7`.
3. `alphaW_spec` — For every non-negative weight vector `w : Fin 7 → Rat`,
   `alphaW w = max_{k : Fin 7} w(I_k)` is exact: it bounds `w(S)` for every
   independent set `S` of `C_7` and is attained by some `I_k`.
4. `weightOf_eq_lincomb` — `weightOf a b = a • 1_7 + ∑_{i : Fin 7} b_i • (e_i + e_{i+1})`.
5. `indepWeight_pyramid_le` and `alphaW_pyramid_le` — For `a ≥ 0` and `b_i ≥ 0`,
   every independent set `S` satisfies `w(S) ≤ 3 * a + ∑ b_i`, hence
   `alphaW (weightOf a b) ≤ 3 * a + ∑ b_i`.
6. `alphaW_pyramid_le_of_dom` — Monotone domination version: if `w(j) ≤ a + b_j + b_{j-1}`
   for all `j`, then `alphaW w ≤ 3 * a + ∑ b_i`.
7. `alphaW_pyramid_eq` and `alphaW_pyramid_eq_of_min_zero` — Exact tightness:
   `alphaW (weightOf a b) = 3 * a + ∑ b_i - min_i b_i`, so equality holds when `min_i b_i = 0`.
8. `weightOf_canon_eq`, `canonA_eq`, `min7_canonB_eq_zero`,
   `pyramid_bound_eq_alphaW`, `pyramid_decomp_unique` — Exact algebraic inversion
   and uniqueness of the canonical pyramid decomposition `w = canonA w • 1_7 + ∑ canonB w i • (e_i + e_{i+1})`.
9. `pyramid_cap_exists_of_sum_ge_two` and `pyramid_cap_base_eq_clique` — Exact
   converse on `STAB(C_7)°`: every `w` with `alphaW w ≤ 1` and `∑ w_j ≥ 2`
   lies in the pyramid `conv(CLIQUE(C_7) ∪ {(1/3) • 1_7})↓` with `canonA w ≥ 0`
   (and `canonA w ≥ ∑ w_j - 2 > 0` when `∑ w_j > 2`, and `canonA w = 0`,
   i.e., `w ∈ CLIQUE(C_7)`, when `∑ w_j = 2` and `alphaW w = 1`).
10. `phi_pyramid_subadd`, `alpha_le_phi_pyramid`, `pyramid_corner_valid`,
    `alphaFunctional`, `pyramid_sum_le`, `pyramid_in_antiBlocking`, and
    `pyramid_tensor_survival` — Linear subadditivity for any valid weighted
    functional `φ` with `φ ≥ α`, subadditivity, positive subhomogeneity, and
    `φ(e_i + e_{i+1}) ≤ 1`; plus anti-blocking corner validity for `K(r_0)` whenever
    `r_0 * φ(1_7) ≤ 1`, coordinate-sum bound `∑ b_j ≤ 7 * r_0`, and abstract
    self-power Kronecker survival.
-/

namespace ShannonC7.PyramidCap

/-! ## Section 1: Minimal `Rat` Helpers and Fixed 7-Element Operations -/

private local instance : Std.Associative (α := Rat) (· + ·) := ⟨Rat.add_assoc⟩
private local instance : Std.Commutative (α := Rat) (· + ·) := ⟨Rat.add_comm⟩
private local instance : Std.Associative (α := Rat) (· * ·) := ⟨Rat.mul_assoc⟩
private local instance : Std.Commutative (α := Rat) (· * ·) := ⟨Rat.mul_comm⟩

private theorem rat_add_le_add {a b c d : Rat} (h1 : a ≤ b) (h2 : c ≤ d) :
    a + c ≤ b + d :=
  Rat.le_trans (Rat.add_le_add_right.mpr h1) (Rat.add_le_add_left.mpr h2)

private theorem rat_add_nonneg {a b : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a + b := by
  have h := rat_add_le_add ha hb
  rwa [Rat.zero_add] at h

private theorem rat_mul_nonneg {a b : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b := by
  have h := Rat.mul_le_mul_of_nonneg_left hb ha
  rwa [Rat.mul_zero] at h

private theorem rat_sub_nonneg_iff {a b : Rat} : 0 ≤ b - a ↔ a ≤ b :=
  (Rat.le_iff_sub_nonneg a b).symm

private theorem rat_sub_le_sub_left {a b c : Rat} (h : a ≤ b) : c - b ≤ c - a := by
  rw [Rat.sub_eq_add_neg, Rat.sub_eq_add_neg]
  exact Rat.add_le_add_left.mpr (Rat.neg_le_neg h)

private theorem rat_sub_le_sub_right {a b c : Rat} (h : a ≤ b) : a - c ≤ b - c := by
  rw [Rat.sub_eq_add_neg, Rat.sub_eq_add_neg]
  exact Rat.add_le_add_right.mpr h

private theorem rat_nat_le (m n : Nat) (h : m ≤ n) : ((m : Nat) : Rat) ≤ ((n : Nat) : Rat) :=
  Rat.natCast_le_natCast.mpr h

private theorem rat_nat_lt (m n : Nat) (h : m < n) : ((m : Nat) : Rat) < ((n : Nat) : Rat) :=
  Rat.natCast_lt_natCast.mpr h

private theorem rat_zero_le_one : (0 : Rat) ≤ 1 := rat_nat_le 0 1 (by omega)
private theorem rat_zero_le_two : (0 : Rat) ≤ 2 := rat_nat_le 0 2 (by omega)
private theorem rat_zero_lt_two : (0 : Rat) < 2 := rat_nat_lt 0 2 (by omega)
private theorem rat_two_ne_zero : (2 : Rat) ≠ 0 := (Rat.lt_iff_le_and_ne.mp rat_zero_lt_two).2.symm
private theorem rat_inv_two_nonneg : (0 : Rat) ≤ (2 : Rat)⁻¹ :=
  Rat.le_of_lt (Rat.inv_pos.mpr rat_zero_lt_two)

private theorem rat_neg_add (a b : Rat) : -(a + b) = -a + -b := by
  have h1 : (a + b) + (-a + -b) = 0 := by
    have hr : (a + b) + (-a + -b) = (a + -a) + (b + -b) := by ac_rfl
    rw [hr, Rat.add_neg_cancel, Rat.add_neg_cancel, Rat.zero_add]
  have h2 : -(a + b) = -(a + b) + ((a + b) + (-a + -b)) := by rw [h1, Rat.add_zero]
  rw [h2, ← Rat.add_assoc, Rat.neg_add_cancel, Rat.zero_add]

private theorem rat_mul_neg (a b : Rat) : a * (-b) = -(a * b) := by
  have h1 : a * b + a * (-b) = 0 := by
    rw [← Rat.mul_add, Rat.add_neg_cancel, Rat.mul_zero]
  have h2 : a * (-b) = -(a * b) + (a * b + a * (-b)) := by
    rw [← Rat.add_assoc, Rat.neg_add_cancel, Rat.zero_add]
  rw [h2, h1, Rat.add_zero]

private theorem rat_mul_sub (a b c : Rat) : a * (b - c) = a * b - a * c := by
  rw [Rat.sub_eq_add_neg, Rat.sub_eq_add_neg, Rat.mul_add, rat_mul_neg]

private theorem rat_two_eq : (2 : Rat) = 1 + 1 := by
  change ((2 : Nat) : Rat) = ((1 : Nat) : Rat) + ((1 : Nat) : Rat)
  exact Rat.natCast_add 1 1

private theorem rat_six_eq : (6 : Rat) = (2 : Rat) * (3 : Rat) := by
  change ((6 : Nat) : Rat) = ((2 : Nat) : Rat) * ((3 : Nat) : Rat)
  exact Rat.natCast_mul 2 3

private theorem rat_seven_eq_one_add_six : (7 : Rat) = 1 + (6 : Rat) := by
  change ((7 : Nat) : Rat) = ((1 : Nat) : Rat) + ((6 : Nat) : Rat)
  exact Rat.natCast_add 1 6

private theorem rat_seven_eq_ones :
    (7 : Rat) = 1 + 1 + 1 + 1 + 1 + 1 + 1 := by
  change ((7 : Nat) : Rat) =
    ((1 : Nat) : Rat) + ((1 : Nat) : Rat) + ((1 : Nat) : Rat) + ((1 : Nat) : Rat) +
    ((1 : Nat) : Rat) + ((1 : Nat) : Rat) + ((1 : Nat) : Rat)
  simp only [← Rat.natCast_add]

private theorem rat_two_mul (a : Rat) : (2 : Rat) * a = a + a := by
  rw [rat_two_eq, Rat.add_mul, Rat.one_mul]

private theorem rat_mul_div_two (a : Rat) : (2 : Rat) * (a / 2) = a := by
  rw [Rat.div_def]
  calc (2 : Rat) * (a * (2 : Rat)⁻¹)
      = a * ((2 : Rat) * (2 : Rat)⁻¹) := by ac_rfl
    _ = a * 1 := by rw [Rat.mul_inv_cancel (2 : Rat) rat_two_ne_zero]
    _ = a := Rat.mul_one a

private theorem rat_div_two_nonneg {a : Rat} (ha : 0 ≤ a) : 0 ≤ a / 2 := by
  rw [Rat.div_def]
  exact rat_mul_nonneg ha rat_inv_two_nonneg

private theorem rat_div_two_le_div_two {a b : Rat} (h : a ≤ b) : a / 2 ≤ b / 2 := by
  rw [Rat.div_def, Rat.div_def]
  exact Rat.mul_le_mul_of_nonneg_right h rat_inv_two_nonneg

private theorem rat_eq_div_two_of_two_mul_eq {a b : Rat} (h : (2 : Rat) * a = b) :
    a = b / 2 := by
  rw [← h, Rat.div_def, Rat.mul_comm (2 : Rat) a, Rat.mul_assoc,
      Rat.mul_inv_cancel (2 : Rat) rat_two_ne_zero, Rat.mul_one]

private theorem rat_eq_of_two_mul_eq {a b : Rat} (h : (2 : Rat) * a = (2 : Rat) * b) :
    a = b := by
  have h1 := rat_eq_div_two_of_two_mul_eq h
  rw [h1, Rat.div_def, Rat.mul_comm (2 : Rat) b, Rat.mul_assoc,
      Rat.mul_inv_cancel (2 : Rat) rat_two_ne_zero, Rat.mul_one]

private theorem rat_add_sub_cancel (a b : Rat) : (a + b) - b = a := by
  rw [Rat.sub_eq_add_neg, Rat.add_assoc, Rat.add_neg_cancel, Rat.add_zero]

private theorem rat_sub_add_cancel (a b : Rat) : (a - b) + b = a := by
  rw [Rat.sub_eq_add_neg, Rat.add_assoc, Rat.neg_add_cancel, Rat.add_zero]

private theorem rat_zero_div_two : (0 : Rat) / 2 = 0 := by
  rw [Rat.div_def, Rat.zero_mul]

/-- Explicit sum over `Fin 7`. -/
def sum7 (f : Fin 7 → Rat) : Rat :=
  f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6

/-- Explicit sum of a `Nat`-valued function over `Fin 7`. -/
def sum7Nat (f : Fin 7 → Nat) : Nat :=
  f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6

/-- Minimum of two rationals. -/
def ratMin (a b : Rat) : Rat := if a ≤ b then a else b

/-- Maximum of two rationals. -/
def ratMax (a b : Rat) : Rat := if a ≤ b then b else a

theorem ratMin_le_left (a b : Rat) : ratMin a b ≤ a := by
  unfold ratMin
  split
  · exact Rat.le_refl
  · next h => exact (Rat.le_total (a := a) (b := b)).resolve_left h

theorem ratMin_le_right (a b : Rat) : ratMin a b ≤ b := by
  unfold ratMin
  split
  · next h => exact h
  · exact Rat.le_refl

theorem le_ratMin {c a b : Rat} (ha : c ≤ a) (hb : c ≤ b) : c ≤ ratMin a b := by
  unfold ratMin
  split
  · exact ha
  · exact hb

theorem ratMin_eq_or (a b : Rat) : ratMin a b = a ∨ ratMin a b = b := by
  unfold ratMin
  split
  · exact Or.inl rfl
  · exact Or.inr rfl

theorem left_le_ratMax (a b : Rat) : a ≤ ratMax a b := by
  unfold ratMax
  split
  · next h => exact h
  · exact Rat.le_refl

theorem right_le_ratMax (a b : Rat) : b ≤ ratMax a b := by
  unfold ratMax
  split
  · exact Rat.le_refl
  · next h => exact (Rat.le_total (a := a) (b := b)).resolve_left h

theorem ratMax_le {a b c : Rat} (ha : a ≤ c) (hb : b ≤ c) : ratMax a b ≤ c := by
  unfold ratMax
  split
  · exact hb
  · exact ha

theorem ratMax_eq_or (a b : Rat) : ratMax a b = a ∨ ratMax a b = b := by
  unfold ratMax
  split
  · exact Or.inr rfl
  · exact Or.inl rfl

/-- Minimum of a function on `Fin 7`. -/
def min7 (f : Fin 7 → Rat) : Rat :=
  ratMin (f 0) (ratMin (f 1) (ratMin (f 2) (ratMin (f 3) (ratMin (f 4) (ratMin (f 5) (f 6))))))

/-- Maximum of a function on `Fin 7`. -/
def max7 (f : Fin 7 → Rat) : Rat :=
  ratMax (f 0) (ratMax (f 1) (ratMax (f 2) (ratMax (f 3) (ratMax (f 4) (ratMax (f 5) (f 6))))))

theorem min7_le (f : Fin 7 → Rat) (i : Fin 7) : min7 f ≤ f i := by
  unfold min7
  match i with
  | ⟨0, _⟩ => exact ratMin_le_left _ _
  | ⟨1, _⟩ => exact Rat.le_trans (ratMin_le_right _ _) (ratMin_le_left _ _)
  | ⟨2, _⟩ =>
      exact Rat.le_trans (ratMin_le_right _ _)
        (Rat.le_trans (ratMin_le_right _ _) (ratMin_le_left _ _))
  | ⟨3, _⟩ =>
      exact Rat.le_trans (ratMin_le_right _ _)
        (Rat.le_trans (ratMin_le_right _ _)
          (Rat.le_trans (ratMin_le_right _ _) (ratMin_le_left _ _)))
  | ⟨4, _⟩ =>
      exact Rat.le_trans (ratMin_le_right _ _)
        (Rat.le_trans (ratMin_le_right _ _)
          (Rat.le_trans (ratMin_le_right _ _)
            (Rat.le_trans (ratMin_le_right _ _) (ratMin_le_left _ _))))
  | ⟨5, _⟩ =>
      exact Rat.le_trans (ratMin_le_right _ _)
        (Rat.le_trans (ratMin_le_right _ _)
          (Rat.le_trans (ratMin_le_right _ _)
            (Rat.le_trans (ratMin_le_right _ _)
              (Rat.le_trans (ratMin_le_right _ _) (ratMin_le_left _ _)))))
  | ⟨6, _⟩ =>
      exact Rat.le_trans (ratMin_le_right _ _)
        (Rat.le_trans (ratMin_le_right _ _)
          (Rat.le_trans (ratMin_le_right _ _)
            (Rat.le_trans (ratMin_le_right _ _)
              (Rat.le_trans (ratMin_le_right _ _) (ratMin_le_right _ _)))))

theorem le_min7 {f : Fin 7 → Rat} {c : Rat} (h : ∀ i : Fin 7, c ≤ f i) : c ≤ min7 f := by
  unfold min7
  exact le_ratMin (h 0)
    (le_ratMin (h 1)
      (le_ratMin (h 2)
        (le_ratMin (h 3)
          (le_ratMin (h 4)
            (le_ratMin (h 5) (h 6))))))

theorem exists_min7 (f : Fin 7 → Rat) : ∃ i : Fin 7, min7 f = f i := by
  unfold min7
  rcases ratMin_eq_or (f 0) _ with h0 | h0
  · exact ⟨0, h0⟩
  · rw [h0]
    rcases ratMin_eq_or (f 1) _ with h1 | h1
    · exact ⟨1, h1⟩
    · rw [h1]
      rcases ratMin_eq_or (f 2) _ with h2 | h2
      · exact ⟨2, h2⟩
      · rw [h2]
        rcases ratMin_eq_or (f 3) _ with h3 | h3
        · exact ⟨3, h3⟩
        · rw [h3]
          rcases ratMin_eq_or (f 4) _ with h4 | h4
          · exact ⟨4, h4⟩
          · rw [h4]
            rcases ratMin_eq_or (f 5) (f 6) with h5 | h6
            · exact ⟨5, h5⟩
            · exact ⟨6, h6⟩

theorem le_max7 (f : Fin 7 → Rat) (i : Fin 7) : f i ≤ max7 f := by
  unfold max7
  match i with
  | ⟨0, _⟩ => exact left_le_ratMax _ _
  | ⟨1, _⟩ => exact Rat.le_trans (left_le_ratMax _ _) (right_le_ratMax _ _)
  | ⟨2, _⟩ =>
      exact Rat.le_trans (left_le_ratMax _ _)
        (Rat.le_trans (right_le_ratMax _ _) (right_le_ratMax _ _))
  | ⟨3, _⟩ =>
      exact Rat.le_trans (left_le_ratMax _ _)
        (Rat.le_trans (right_le_ratMax _ _)
          (Rat.le_trans (right_le_ratMax _ _) (right_le_ratMax _ _)))
  | ⟨4, _⟩ =>
      exact Rat.le_trans (left_le_ratMax _ _)
        (Rat.le_trans (right_le_ratMax _ _)
          (Rat.le_trans (right_le_ratMax _ _)
            (Rat.le_trans (right_le_ratMax _ _) (right_le_ratMax _ _))))
  | ⟨5, _⟩ =>
      exact Rat.le_trans (left_le_ratMax _ _)
        (Rat.le_trans (right_le_ratMax _ _)
          (Rat.le_trans (right_le_ratMax _ _)
            (Rat.le_trans (right_le_ratMax _ _)
              (Rat.le_trans (right_le_ratMax _ _) (right_le_ratMax _ _)))))
  | ⟨6, _⟩ =>
      exact Rat.le_trans (right_le_ratMax _ _)
        (Rat.le_trans (right_le_ratMax _ _)
          (Rat.le_trans (right_le_ratMax _ _)
            (Rat.le_trans (right_le_ratMax _ _)
              (Rat.le_trans (right_le_ratMax _ _) (right_le_ratMax _ _)))))

theorem max7_le {f : Fin 7 → Rat} {c : Rat} (h : ∀ i : Fin 7, f i ≤ c) : max7 f ≤ c := by
  unfold max7
  exact ratMax_le (h 0)
    (ratMax_le (h 1)
      (ratMax_le (h 2)
        (ratMax_le (h 3)
          (ratMax_le (h 4)
            (ratMax_le (h 5) (h 6))))))

theorem exists_max7 (f : Fin 7 → Rat) : ∃ i : Fin 7, max7 f = f i := by
  unfold max7
  rcases ratMax_eq_or (f 0) _ with h0 | h0
  · exact ⟨0, h0⟩
  · rw [h0]
    rcases ratMax_eq_or (f 1) _ with h1 | h1
    · exact ⟨1, h1⟩
    · rw [h1]
      rcases ratMax_eq_or (f 2) _ with h2 | h2
      · exact ⟨2, h2⟩
      · rw [h2]
        rcases ratMax_eq_or (f 3) _ with h3 | h3
        · exact ⟨3, h3⟩
        · rw [h3]
          rcases ratMax_eq_or (f 4) _ with h4 | h4
          · exact ⟨4, h4⟩
          · rw [h4]
            rcases ratMax_eq_or (f 5) (f 6) with h5 | h6
            · exact ⟨5, h5⟩
            · exact ⟨6, h6⟩

theorem min7_const_sub (c : Rat) (f : Fin 7 → Rat) :
    min7 (fun i => c - f i) = c - max7 f := by
  apply Rat.le_antisymm
  · rcases exists_max7 f with ⟨i, hi⟩
    rw [hi]
    exact min7_le (fun j => c - f j) i
  · apply le_min7
    intro i
    exact rat_sub_le_sub_left (le_max7 f i)

theorem min7_sub_const (f : Fin 7 → Rat) (c : Rat) :
    min7 (fun i => f i - c) = min7 f - c := by
  apply Rat.le_antisymm
  · rcases exists_min7 f with ⟨i, hi⟩
    rw [hi]
    exact min7_le (fun j => f j - c) i
  · apply le_min7
    intro i
    exact rat_sub_le_sub_right (min7_le f i)

theorem min7_div_two (f : Fin 7 → Rat) :
    min7 (fun i => f i / 2) = min7 f / 2 := by
  apply Rat.le_antisymm
  · rcases exists_min7 f with ⟨i, hi⟩
    rw [hi]
    exact min7_le (fun j => f j / 2) i
  · apply le_min7
    intro i
    exact rat_div_two_le_div_two (min7_le f i)

theorem min7_self_sub_min7 (f : Fin 7 → Rat) :
    min7 (fun i => f i - min7 f) = 0 := by
  rw [min7_sub_const, Rat.sub_eq_add_neg, Rat.add_neg_cancel]

theorem sum7_nonneg {f : Fin 7 → Rat} (hf : ∀ i : Fin 7, 0 ≤ f i) : 0 ≤ sum7 f := by
  unfold sum7
  exact rat_add_nonneg
    (rat_add_nonneg
      (rat_add_nonneg
        (rat_add_nonneg
          (rat_add_nonneg
            (rat_add_nonneg (hf 0) (hf 1))
            (hf 2))
          (hf 3))
        (hf 4))
      (hf 5))
    (hf 6)

theorem sum7_le_sum7 {f g : Fin 7 → Rat} (h : ∀ i : Fin 7, f i ≤ g i) :
    sum7 f ≤ sum7 g := by
  unfold sum7
  exact rat_add_le_add
    (rat_add_le_add
      (rat_add_le_add
        (rat_add_le_add
          (rat_add_le_add
            (rat_add_le_add (h 0) (h 1))
            (h 2))
          (h 3))
        (h 4))
      (h 5))
    (h 6)

theorem sum7_const (c : Rat) : sum7 (fun _ => c) = (7 : Rat) * c := by
  unfold sum7
  rw [rat_seven_eq_ones]
  simp only [Rat.add_mul, Rat.one_mul]

theorem sum7_add (f g : Fin 7 → Rat) :
    sum7 (fun i => f i + g i) = sum7 f + sum7 g := by
  unfold sum7
  dsimp only
  ac_rfl

theorem sum7_mul_left (c : Rat) (f : Fin 7 → Rat) :
    sum7 (fun i => c * f i) = c * sum7 f := by
  unfold sum7
  simp only [Rat.mul_add]

theorem sum7_sub (f g : Fin 7 → Rat) :
    sum7 (fun i => f i - g i) = sum7 f - sum7 g := by
  unfold sum7
  simp only [Rat.sub_eq_add_neg, rat_neg_add]
  ac_rfl

/-! ## Section 2: Cyclic Shifts, `C_7` Adjacency, and Maximal Independent Sets -/

/-- Cyclic successor on `Fin 7`. -/
def next7 (i : Fin 7) : Fin 7 := ⟨(i.val + 1) % 7, Nat.mod_lt _ (by omega)⟩

/-- Cyclic predecessor on `Fin 7`. -/
def prev7 (i : Fin 7) : Fin 7 := ⟨(i.val + 6) % 7, Nat.mod_lt _ (by omega)⟩

@[simp] theorem prev7_next7 (i : Fin 7) : prev7 (next7 i) = i := by
  apply Fin.ext
  cases i with | mk v hv =>
  change ((v + 1) % 7 + 6) % 7 = v
  omega

@[simp] theorem next7_prev7 (i : Fin 7) : next7 (prev7 i) = i := by
  apply Fin.ext
  cases i with | mk v hv =>
  change ((v + 6) % 7 + 1) % 7 = v
  omega

theorem sum7_prev7 (f : Fin 7 → Rat) : sum7 (fun i => f (prev7 i)) = sum7 f := by
  unfold sum7
  change f 6 + f 0 + f 1 + f 2 + f 3 + f 4 + f 5 =
         f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6
  ac_rfl

/-- Adjacency relation on the 7-cycle `C_7`. -/
def C7Adj (i j : Fin 7) : Prop := j = next7 i ∨ i = next7 j

theorem C7Adj_symm {i j : Fin 7} (h : C7Adj i j) : C7Adj j i := h.symm

theorem C7Adj_irrefl (i : Fin 7) : ¬ C7Adj i i := by
  intro h
  cases i with | mk v hv =>
  rcases h with h | h <;> (have := congrArg Fin.val h; change v = (v + 1) % 7 at this; omega)

theorem C7Adj_next (i : Fin 7) : C7Adj i (next7 i) := Or.inl rfl

theorem C7Adj_prev (i : Fin 7) : C7Adj i (prev7 i) := Or.inr (next7_prev7 i).symm

/-- Predicate asserting that `s : Fin 7 → Bool` is an independent set of `C_7`. -/
def IsIndepC7 (s : Fin 7 → Bool) : Prop :=
  ∀ i j : Fin 7, s i = true → s j = true → ¬ C7Adj i j

theorem indep_edge_not_both {s : Fin 7 → Bool} (hs : IsIndepC7 s) (i : Fin 7) :
    ¬ (s i = true ∧ s (next7 i) = true) := by
  intro ⟨hi, hni⟩
  exact hs i (next7 i) hi hni (C7Adj_next i)

/-- Cardinality of a Boolean subset of `Fin 7`. -/
def card7 (s : Fin 7 → Bool) : Nat :=
  sum7Nat (fun i => if s i then 1 else 0)

theorem indep_edge_sum_le_one {s : Fin 7 → Bool} (hs : IsIndepC7 s) (i : Fin 7) :
    (if s i then 1 else 0) + (if s (next7 i) then 1 else 0) ≤ 1 := by
  have h := indep_edge_not_both hs i
  cases hi : s i <;> cases hni : s (next7 i) <;> simp_all

/-- Edge-packing proof that `α(C_7) ≤ 3`. -/
theorem indep_card_le_three {s : Fin 7 → Bool} (hs : IsIndepC7 s) : card7 s ≤ 3 := by
  have h0 := indep_edge_sum_le_one hs 0
  have h1 := indep_edge_sum_le_one hs 1
  have h2 := indep_edge_sum_le_one hs 2
  have h3 := indep_edge_sum_le_one hs 3
  have h4 := indep_edge_sum_le_one hs 4
  have h5 := indep_edge_sum_le_one hs 5
  have h6 := indep_edge_sum_le_one hs 6
  change (if s 0 then 1 else 0) + (if s 1 then 1 else 0) ≤ 1 at h0
  change (if s 1 then 1 else 0) + (if s 2 then 1 else 0) ≤ 1 at h1
  change (if s 2 then 1 else 0) + (if s 3 then 1 else 0) ≤ 1 at h2
  change (if s 3 then 1 else 0) + (if s 4 then 1 else 0) ≤ 1 at h3
  change (if s 4 then 1 else 0) + (if s 5 then 1 else 0) ≤ 1 at h4
  change (if s 5 then 1 else 0) + (if s 6 then 1 else 0) ≤ 1 at h5
  change (if s 6 then 1 else 0) + (if s 0 then 1 else 0) ≤ 1 at h6
  unfold card7 sum7Nat
  dsimp only
  omega

/-- Indicator of the edge vector `e_i + e_{i+1}` in `Rat^7`. -/
def edgeInd (i j : Fin 7) : Rat :=
  if j = i ∨ j = next7 i then 1 else 0

theorem edgeInd_nonneg (i j : Fin 7) : 0 ≤ edgeInd i j := by
  unfold edgeInd
  split
  · exact rat_zero_le_one
  · exact Rat.le_refl

theorem sum7_edgeInd (i : Fin 7) : sum7 (edgeInd i) = 2 := by
  have hcard : sum7Nat (fun j => if j = i ∨ j = next7 i then 1 else 0) = 2 := by
    revert i; decide
  unfold sum7 edgeInd
  unfold sum7Nat at hcard
  dsimp only at hcard ⊢
  have hcast : ∀ p : Prop, ∀ [Decidable p],
      (if p then (1 : Rat) else 0) = ((if p then 1 else 0 : Nat) : Rat) := by
    intro p _
    split <;> rfl
  simp only [hcast]
  have htot :
      ((if (0 : Fin 7) = i ∨ (0 : Fin 7) = next7 i then 1 else 0 : Nat) : Rat) +
      ((if (1 : Fin 7) = i ∨ (1 : Fin 7) = next7 i then 1 else 0 : Nat) : Rat) +
      ((if (2 : Fin 7) = i ∨ (2 : Fin 7) = next7 i then 1 else 0 : Nat) : Rat) +
      ((if (3 : Fin 7) = i ∨ (3 : Fin 7) = next7 i then 1 else 0 : Nat) : Rat) +
      ((if (4 : Fin 7) = i ∨ (4 : Fin 7) = next7 i then 1 else 0 : Nat) : Rat) +
      ((if (5 : Fin 7) = i ∨ (5 : Fin 7) = next7 i then 1 else 0 : Nat) : Rat) +
      ((if (6 : Fin 7) = i ∨ (6 : Fin 7) = next7 i then 1 else 0 : Nat) : Rat) =
      (((if (0 : Fin 7) = i ∨ (0 : Fin 7) = next7 i then 1 else 0) +
        (if (1 : Fin 7) = i ∨ (1 : Fin 7) = next7 i then 1 else 0) +
        (if (2 : Fin 7) = i ∨ (2 : Fin 7) = next7 i then 1 else 0) +
        (if (3 : Fin 7) = i ∨ (3 : Fin 7) = next7 i then 1 else 0) +
        (if (4 : Fin 7) = i ∨ (4 : Fin 7) = next7 i then 1 else 0) +
        (if (5 : Fin 7) = i ∨ (5 : Fin 7) = next7 i then 1 else 0) +
        (if (6 : Fin 7) = i ∨ (6 : Fin 7) = next7 i then 1 else 0) : Nat) : Rat) := by
    simp only [Rat.natCast_add]
  rw [htot, hcard]
  rfl

/-- The unique maximal size-3 independent set `I_k = {k+2, k+4, k+6} mod 7`
missing edge `e_k = {k, k+1}`. -/
def indep3 (k j : Fin 7) : Bool :=
  (j.val == (k.val + 2) % 7) ||
  (j.val == (k.val + 4) % 7) ||
  (j.val == (k.val + 6) % 7)

theorem isIndep_indep3 (k : Fin 7) : IsIndepC7 (indep3 k) := by
  intro i j hi hj hadj
  cases k with | mk kv hk =>
  cases i with | mk iv hiv =>
  cases j with | mk jv hjv =>
  rcases hadj with h | h
  · have hval : jv = (iv + 1) % 7 := congrArg Fin.val h
    unfold indep3 at hi hj
    simp only [Bool.or_eq_true, beq_iff_eq] at hi hj
    omega
  · have hval : iv = (jv + 1) % 7 := congrArg Fin.val h
    unfold indep3 at hi hj
    simp only [Bool.or_eq_true, beq_iff_eq] at hi hj
    omega

theorem card7_indep3 (k : Fin 7) : card7 (indep3 k) = 3 := by
  revert k; decide

private theorem indep3_hits_edge_bool (k i : Fin 7) :
    (if indep3 k i then 1 else 0) + (if indep3 k (next7 i) then 1 else 0) =
    if i = k then 0 else 1 := by
  revert k i; decide

theorem indep3_hits_edge (k i : Fin 7) :
    (if indep3 k i then (1 : Rat) else 0) + (if indep3 k (next7 i) then (1 : Rat) else 0) =
    if i = k then 0 else 1 := by
  have hb := indep3_hits_edge_bool k i
  cases hi : indep3 k i <;> cases hni : indep3 k (next7 i) <;>
    simp only [hi, hni, Bool.false_eq_true, ite_false, ite_true] at hb ⊢
  · by_cases heq : i = k
    · simp [heq, Rat.add_zero]
    · simp [heq] at hb
  · by_cases heq : i = k
    · simp [heq] at hb
    · simp [heq, Rat.zero_add]
  · by_cases heq : i = k
    · simp [heq] at hb
    · simp [heq, Rat.add_zero]
  · by_cases heq : i = k <;> simp [heq] at hb

/-- Bitmask representation of a subset `s : Fin 7 → Bool`. -/
private def maskOf (s : Fin 7 → Bool) : Nat :=
  (if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
  (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
  (if s 6 then 64 else 0)

private def maskBit (m : Nat) (j : Fin 7) : Bool := (m / (2 ^ j.val)) % 2 == 1

private theorem maskBit_maskOf (s : Fin 7 → Bool) (j : Fin 7) :
    maskBit (maskOf s) j = s j := by
  have hbeq_ite : ∀ (b : Bool), ((if b then 1 else 0) == 1) = b := by
    intro b; cases b <;> rfl
  unfold maskBit maskOf
  cases j with | mk jv hj =>
  match jv, hj with
  | 0, _ =>
      change (maskOf s / 1 % 2 == 1) = s 0
      unfold maskOf
      have : ((if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
              (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
              (if s 6 then 64 else 0)) / 1 % 2 = if s 0 then 1 else 0 := by
        cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> cases s 4 <;> cases s 5 <;> cases s 6 <;>
        simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega
      rw [this, hbeq_ite]
  | 1, _ =>
      change (maskOf s / 2 % 2 == 1) = s 1
      unfold maskOf
      have : ((if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
              (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
              (if s 6 then 64 else 0)) / 2 % 2 = if s 1 then 1 else 0 := by
        cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> cases s 4 <;> cases s 5 <;> cases s 6 <;>
        simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega
      rw [this, hbeq_ite]
  | 2, _ =>
      change (maskOf s / 4 % 2 == 1) = s 2
      unfold maskOf
      have : ((if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
              (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
              (if s 6 then 64 else 0)) / 4 % 2 = if s 2 then 1 else 0 := by
        cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> cases s 4 <;> cases s 5 <;> cases s 6 <;>
        simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega
      rw [this, hbeq_ite]
  | 3, _ =>
      change (maskOf s / 8 % 2 == 1) = s 3
      unfold maskOf
      have : ((if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
              (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
              (if s 6 then 64 else 0)) / 8 % 2 = if s 3 then 1 else 0 := by
        cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> cases s 4 <;> cases s 5 <;> cases s 6 <;>
        simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega
      rw [this, hbeq_ite]
  | 4, _ =>
      change (maskOf s / 16 % 2 == 1) = s 4
      unfold maskOf
      have : ((if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
              (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
              (if s 6 then 64 else 0)) / 16 % 2 = if s 4 then 1 else 0 := by
        cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> cases s 4 <;> cases s 5 <;> cases s 6 <;>
        simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega
      rw [this, hbeq_ite]
  | 5, _ =>
      change (maskOf s / 32 % 2 == 1) = s 5
      unfold maskOf
      have : ((if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
              (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
              (if s 6 then 64 else 0)) / 32 % 2 = if s 5 then 1 else 0 := by
        cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> cases s 4 <;> cases s 5 <;> cases s 6 <;>
        simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega
      rw [this, hbeq_ite]
  | 6, _ =>
      change (maskOf s / 64 % 2 == 1) = s 6
      unfold maskOf
      have : ((if s 0 then 1 else 0) + (if s 1 then 2 else 0) + (if s 2 then 4 else 0) +
              (if s 3 then 8 else 0) + (if s 4 then 16 else 0) + (if s 5 then 32 else 0) +
              (if s 6 then 64 else 0)) / 64 % 2 = if s 6 then 1 else 0 := by
        cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> cases s 4 <;> cases s 5 <;> cases s 6 <;>
        simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega
      rw [this, hbeq_ite]

private theorem maskOf_lt_128 (s : Fin 7 → Bool) : maskOf s < 128 := by
  unfold maskOf
  cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;>
  cases s 4 <;> cases s 5 <;> cases s 6 <;>
  simp only [Bool.false_eq_true, ite_false, ite_true] <;> omega

private def isIndepMask (m : Nat) : Bool :=
  (!(maskBit m 0 && maskBit m 1)) &&
  (!(maskBit m 1 && maskBit m 2)) &&
  (!(maskBit m 2 && maskBit m 3)) &&
  (!(maskBit m 3 && maskBit m 4)) &&
  (!(maskBit m 4 && maskBit m 5)) &&
  (!(maskBit m 5 && maskBit m 6)) &&
  (!(maskBit m 6 && maskBit m 0))

private def subsetIndep3 (m : Nat) (k : Fin 7) : Bool :=
  (!maskBit m 0 || indep3 k 0) &&
  (!maskBit m 1 || indep3 k 1) &&
  (!maskBit m 2 || indep3 k 2) &&
  (!maskBit m 3 || indep3 k 3) &&
  (!maskBit m 4 || indep3 k 4) &&
  (!maskBit m 5 || indep3 k 5) &&
  (!maskBit m 6 || indep3 k 6)

private def allCovered : Bool :=
  (List.range 128).all fun m =>
    !isIndepMask m || (List.finRange 7).any fun k => subsetIndep3 m k

private theorem allCovered_true : allCovered = true := by decide

/-- Every independent set of `C_7` is contained in at least one of the 7 maximal
size-3 independent sets `I_k`. -/
theorem indep_subset_indep3 {s : Fin 7 → Bool} (hs : IsIndepC7 s) :
    ∃ k : Fin 7, ∀ j : Fin 7, s j = true → indep3 k j = true := by
  let m := maskOf s
  have hm_lt : m < 128 := maskOf_lt_128 s
  have hmem_m : m ∈ List.range 128 := List.mem_range.mpr hm_lt
  have hind : isIndepMask m = true := by
    unfold isIndepMask
    simp only [m, maskBit_maskOf, Bool.and_eq_true, Bool.not_eq_true']
    have hnb : ∀ i : Fin 7, (s i && s (next7 i)) = false := by
      intro i
      have h := indep_edge_not_both hs i
      cases hi : s i <;> cases hni : s (next7 i) <;> simp_all
    refine ⟨⟨⟨⟨⟨⟨hnb 0, hnb 1⟩, hnb 2⟩, hnb 3⟩, hnb 4⟩, hnb 5⟩, hnb 6⟩
  have hcov : (!isIndepMask m || (List.finRange 7).any fun k => subsetIndep3 m k) = true :=
    List.all_eq_true.mp allCovered_true m hmem_m
  rw [hind] at hcov
  simp only [Bool.not_true, Bool.false_or, List.any_eq_true] at hcov
  rcases hcov with ⟨k, _, hk⟩
  refine ⟨k, fun j hj => ?_⟩
  unfold subsetIndep3 at hk
  simp only [m, maskBit_maskOf, Bool.and_eq_true, Bool.or_eq_true, Bool.not_eq_true'] at hk
  rcases hk with ⟨⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩
  cases j with | mk jv hjv =>
  match jv, hjv with
  | 0, _ => exact h0.resolve_left (by rw [show s 0 = true from hj]; decide)
  | 1, _ => exact h1.resolve_left (by rw [show s 1 = true from hj]; decide)
  | 2, _ => exact h2.resolve_left (by rw [show s 2 = true from hj]; decide)
  | 3, _ => exact h3.resolve_left (by rw [show s 3 = true from hj]; decide)
  | 4, _ => exact h4.resolve_left (by rw [show s 4 = true from hj]; decide)
  | 5, _ => exact h5.resolve_left (by rw [show s 5 = true from hj]; decide)
  | 6, _ => exact h6.resolve_left (by rw [show s 6 = true from hj]; decide)

/-! ## Section 3: Weighted Independence Number & Pyramid-Cap Lemma -/

/-- Pyramid decomposition `w = a • 1_7 + ∑_{i : Fin 7} b_i • (e_i + e_{i+1})`. -/
def weightOf (a : Rat) (b : Fin 7 → Rat) (j : Fin 7) : Rat :=
  a + b j + b (prev7 j)

private theorem sum7_ite_eq (k : Fin 7) (f : Fin 7 → Rat) :
    sum7 (fun i => if i = k then f i else 0) = f k := by
  have hstep : ∀ i : Fin 7, (if i = k then f i else 0) = (if i.val = k.val then f i else 0) := by
    intro i; by_cases h : i = k
    · simp [h]
    · have hv : i.val ≠ k.val := fun hv => h (Fin.ext hv)
      simp [h, hv]
  unfold sum7
  dsimp only
  simp only [hstep]
  cases k with | mk kv hk =>
  match kv, hk with
  | 0, _ =>
      change (if (0:Nat) = 0 then f 0 else 0) + (if (1:Nat) = 0 then f 1 else 0) +
             (if (2:Nat) = 0 then f 2 else 0) + (if (3:Nat) = 0 then f 3 else 0) +
             (if (4:Nat) = 0 then f 4 else 0) + (if (5:Nat) = 0 then f 5 else 0) +
             (if (6:Nat) = 0 then f 6 else 0) = f 0
      simp [Rat.add_zero]
  | 1, _ =>
      change (if (0:Nat) = 1 then f 0 else 0) + (if (1:Nat) = 1 then f 1 else 0) +
             (if (2:Nat) = 1 then f 2 else 0) + (if (3:Nat) = 1 then f 3 else 0) +
             (if (4:Nat) = 1 then f 4 else 0) + (if (5:Nat) = 1 then f 5 else 0) +
             (if (6:Nat) = 1 then f 6 else 0) = f 1
      simp [Rat.add_zero, Rat.zero_add]
  | 2, _ =>
      change (if (0:Nat) = 2 then f 0 else 0) + (if (1:Nat) = 2 then f 1 else 0) +
             (if (2:Nat) = 2 then f 2 else 0) + (if (3:Nat) = 2 then f 3 else 0) +
             (if (4:Nat) = 2 then f 4 else 0) + (if (5:Nat) = 2 then f 5 else 0) +
             (if (6:Nat) = 2 then f 6 else 0) = f 2
      simp [Rat.add_zero, Rat.zero_add]
  | 3, _ =>
      change (if (0:Nat) = 3 then f 0 else 0) + (if (1:Nat) = 3 then f 1 else 0) +
             (if (2:Nat) = 3 then f 2 else 0) + (if (3:Nat) = 3 then f 3 else 0) +
             (if (4:Nat) = 3 then f 4 else 0) + (if (5:Nat) = 3 then f 5 else 0) +
             (if (6:Nat) = 3 then f 6 else 0) = f 3
      simp [Rat.add_zero, Rat.zero_add]
  | 4, _ =>
      change (if (0:Nat) = 4 then f 0 else 0) + (if (1:Nat) = 4 then f 1 else 0) +
             (if (2:Nat) = 4 then f 2 else 0) + (if (3:Nat) = 4 then f 3 else 0) +
             (if (4:Nat) = 4 then f 4 else 0) + (if (5:Nat) = 4 then f 5 else 0) +
             (if (6:Nat) = 4 then f 6 else 0) = f 4
      simp [Rat.add_zero, Rat.zero_add]
  | 5, _ =>
      change (if (0:Nat) = 5 then f 0 else 0) + (if (1:Nat) = 5 then f 1 else 0) +
             (if (2:Nat) = 5 then f 2 else 0) + (if (3:Nat) = 5 then f 3 else 0) +
             (if (4:Nat) = 5 then f 4 else 0) + (if (5:Nat) = 5 then f 5 else 0) +
             (if (6:Nat) = 5 then f 6 else 0) = f 5
      simp [Rat.add_zero, Rat.zero_add]
  | 6, _ =>
      change (if (0:Nat) = 6 then f 0 else 0) + (if (1:Nat) = 6 then f 1 else 0) +
             (if (2:Nat) = 6 then f 2 else 0) + (if (3:Nat) = 6 then f 3 else 0) +
             (if (4:Nat) = 6 then f 4 else 0) + (if (5:Nat) = 6 then f 5 else 0) +
             (if (6:Nat) = 6 then f 6 else 0) = f 6
      simp [Rat.add_zero, Rat.zero_add]

private theorem edge_adj_iff : ∀ i j : Fin 7,
    (j = i ∨ j = next7 i) ↔ (i = j ∨ i = prev7 j) := by decide

private theorem ne_prev7 : ∀ j : Fin 7, j ≠ prev7 j := by decide

private theorem ne_next7 : ∀ i : Fin 7, i ≠ next7 i := by decide

/-- Exact equivalence between `weightOf a b` and `a • 1_7 + ∑ b_i (e_i + e_{i+1})`. -/
theorem weightOf_eq_lincomb (a : Rat) (b : Fin 7 → Rat) (j : Fin 7) :
    weightOf a b j = a * 1 + sum7 (fun i => b i * edgeInd i j) := by
  have hterm : ∀ i : Fin 7,
      b i * edgeInd i j =
      (if i = j then b i else 0) + (if i = prev7 j then b i else 0) := by
    intro i
    unfold edgeInd
    have heq := edge_adj_iff i j
    have hne := ne_prev7 j
    by_cases h1 : i = j
    · have h2 : i ≠ prev7 j := fun h => hne (h1.symm.trans h)
      have hdisj : j = i ∨ j = next7 i := heq.mpr (Or.inl h1)
      rw [if_pos hdisj, if_pos h1, if_neg h2, Rat.mul_one, Rat.add_zero]
    · by_cases h2 : i = prev7 j
      · have hdisj : j = i ∨ j = next7 i := heq.mpr (Or.inr h2)
        rw [if_pos hdisj, if_neg h1, if_pos h2, Rat.mul_one, Rat.zero_add]
      · have hndisj : ¬ (j = i ∨ j = next7 i) := fun h => (heq.mp h).elim h1 h2
        rw [if_neg hndisj, if_neg h1, if_neg h2, Rat.mul_zero, Rat.add_zero]
  have hsum : sum7 (fun i => b i * edgeInd i j) = b j + b (prev7 j) := by
    rw [show (fun i => b i * edgeInd i j) =
        (fun i => (if i = j then b i else 0) + (if i = prev7 j then b i else 0)) from funext hterm]
    rw [sum7_add, sum7_ite_eq, sum7_ite_eq]
  rw [hsum, Rat.mul_one]
  unfold weightOf
  ac_rfl

theorem sum7_weightOf (a : Rat) (b : Fin 7 → Rat) :
    sum7 (weightOf a b) = (7 : Rat) * a + (2 : Rat) * sum7 b := by
  have h : sum7 (weightOf a b) = sum7 (fun _ => a) + sum7 b + sum7 (fun j => b (prev7 j)) := by
    unfold weightOf sum7 prev7
    dsimp only
    ac_rfl
  rw [h, sum7_const, sum7_prev7, Rat.add_assoc, ← rat_two_mul]

/-- Total weight of a Boolean subset `s` under `w`. -/
def indepWeight (w : Fin 7 → Rat) (s : Fin 7 → Bool) : Rat :=
  sum7 (fun j => if s j then w j else 0)

theorem indepWeight_mono {u v : Fin 7 → Rat} (h : ∀ j : Fin 7, u j ≤ v j) (s : Fin 7 → Bool) :
    indepWeight u s ≤ indepWeight v s := by
  unfold indepWeight
  apply sum7_le_sum7
  intro j
  split
  · exact h j
  · exact Rat.le_refl

theorem indepWeight_subset_mono {w : Fin 7 → Rat} (hw : ∀ j : Fin 7, 0 ≤ w j)
    {s t : Fin 7 → Bool} (hst : ∀ j : Fin 7, s j = true → t j = true) :
    indepWeight w s ≤ indepWeight w t := by
  unfold indepWeight
  apply sum7_le_sum7
  intro j
  cases hsj : s j with
  | false =>
      cases htj : t j with
      | false => exact Rat.le_refl
      | true => exact hw j
  | true =>
      have htj := hst j hsj
      rw [htj]
      exact Rat.le_refl

/-- Exact weighted independence number `α(C_7, w) = max_{k : Fin 7} w(I_k)`. -/
def alphaW (w : Fin 7 → Rat) : Rat :=
  max7 (fun k => indepWeight w (indep3 k))

/-- Exactness of `alphaW`: it upper-bounds every independent set and is attained by
one of the 7 maximal size-3 independent sets `I_k`. -/
theorem alphaW_spec {w : Fin 7 → Rat} (hw : ∀ j : Fin 7, 0 ≤ w j) :
    (∀ s : Fin 7 → Bool, IsIndepC7 s → indepWeight w s ≤ alphaW w) ∧
    (∃ k : Fin 7, indepWeight w (indep3 k) = alphaW w ∧ IsIndepC7 (indep3 k)) := by
  constructor
  · intro s hs
    rcases indep_subset_indep3 hs with ⟨k, hk⟩
    exact Rat.le_trans (indepWeight_subset_mono hw hk) (le_max7 _ k)
  · rcases exists_max7 (fun k => indepWeight w (indep3 k)) with ⟨k, hk⟩
    exact ⟨k, hk.symm, isIndep_indep3 k⟩

theorem indepWeight_le_alphaW {w : Fin 7 → Rat} (hw : ∀ j : Fin 7, 0 ≤ w j)
    {s : Fin 7 → Bool} (hs : IsIndepC7 s) : indepWeight w s ≤ alphaW w :=
  (alphaW_spec hw).1 s hs

theorem alphaW_le_of_forall_indep3 {w : Fin 7 → Rat} {c : Rat}
    (h : ∀ k : Fin 7, indepWeight w (indep3 k) ≤ c) : alphaW w ≤ c :=
  max7_le h

theorem alphaW_mono {u v : Fin 7 → Rat} (h : ∀ j : Fin 7, u j ≤ v j) : alphaW u ≤ alphaW v := by
  apply alphaW_le_of_forall_indep3
  intro k
  exact Rat.le_trans (indepWeight_mono h (indep3 k)) (le_max7 _ k)

theorem indepWeight_edgeInd (i : Fin 7) (s : Fin 7 → Bool) :
    indepWeight (edgeInd i) s =
      (if s i then (1 : Rat) else 0) + (if s (next7 i) then (1 : Rat) else 0) := by
  have hsplit : ∀ j : Fin 7,
      (if s j then edgeInd i j else 0) =
      (if j = i then (if s j then (1 : Rat) else 0) else 0) +
      (if j = next7 i then (if s j then (1 : Rat) else 0) else 0) := by
    intro j
    unfold edgeInd
    have hne := ne_next7 i
    by_cases h1 : j = i
    · have h2 : j ≠ next7 i := fun h => hne (h1.symm.trans h)
      rw [if_pos (Or.inl h1), if_pos h1, if_neg h2, Rat.add_zero]
    · by_cases h2 : j = next7 i
      · rw [if_pos (Or.inr h2), if_neg h1, if_pos h2, Rat.zero_add]
      · rw [if_neg (fun h : j = i ∨ j = next7 i => h.elim h1 h2), if_neg h1, if_neg h2, ite_self, Rat.add_zero]
  unfold indepWeight
  have heq : (fun j => if s j then edgeInd i j else 0) =
      (fun j => (if j = i then (if s j then (1 : Rat) else 0) else 0) +
                (if j = next7 i then (if s j then (1 : Rat) else 0) else 0)) :=
    funext hsplit
  rw [heq, sum7_add, sum7_ite_eq, sum7_ite_eq]

theorem alphaW_edgeInd (i : Fin 7) : alphaW (edgeInd i) = 1 := by
  apply Rat.le_antisymm
  · apply alphaW_le_of_forall_indep3
    intro k
    rw [indepWeight_edgeInd, indep3_hits_edge]
    split
    · exact rat_zero_le_one
    · exact Rat.le_refl
  · let k : Fin 7 := next7 i
    have hne : i ≠ k := by revert i; decide
    have hval : indepWeight (edgeInd i) (indep3 k) = 1 := by
      rw [indepWeight_edgeInd, indep3_hits_edge, if_neg hne]
    rw [← hval]
    exact le_max7 _ k

private theorem indepWeight_const_indep3 (c : Rat) (k : Fin 7) :
    indepWeight (fun _ => c) (indep3 k) = (3 : Rat) * c := by
  unfold indepWeight sum7
  have hval : ∀ j : Fin 7, (if indep3 k j then c else 0) =
      (if indep3 k j then (1 : Rat) else 0) * c := by
    intro j; split <;> simp [Rat.one_mul, Rat.zero_mul]
  simp only [hval]
  rw [← Rat.add_mul, ← Rat.add_mul, ← Rat.add_mul, ← Rat.add_mul, ← Rat.add_mul, ← Rat.add_mul]
  congr 1
  have hc := card7_indep3 k
  unfold card7 sum7Nat at hc
  have hcast : ∀ b : Bool, (if b then (1 : Rat) else 0) = ((if b then 1 else 0 : Nat) : Rat) := by
    intro b; cases b <;> rfl
  simp only [hcast, ← Rat.natCast_add]
  exact congrArg (fun n : Nat => (n : Rat)) hc

theorem alphaW_ones : alphaW (fun _ => 1) = 3 := by
  apply Rat.le_antisymm
  · apply alphaW_le_of_forall_indep3
    intro k
    rw [indepWeight_const_indep3, Rat.mul_one]
    exact Rat.le_refl
  · have hval : indepWeight (fun _ => 1) (indep3 0) = 3 := by
      rw [indepWeight_const_indep3, Rat.mul_one]
    rw [← hval]
    exact le_max7 _ 0

theorem alphaW_zero : alphaW (fun _ => 0) = 0 := by
  apply Rat.le_antisymm
  · apply alphaW_le_of_forall_indep3
    intro k
    rw [indepWeight_const_indep3, Rat.mul_zero]
    exact Rat.le_refl
  · have hval : indepWeight (fun _ => 0) (indep3 0) = 0 := by
      rw [indepWeight_const_indep3, Rat.mul_zero]
    have hle : indepWeight (fun _ => 0) (indep3 0) ≤ alphaW (fun _ => 0) :=
      le_max7 (fun k => indepWeight (fun _ => 0) (indep3 k)) 0
    rwa [hval] at hle

theorem alphaW_subadd (u v : Fin 7 → Rat) :
    alphaW (fun j => u j + v j) ≤ alphaW u + alphaW v := by
  apply alphaW_le_of_forall_indep3
  intro k
  have hsplit : indepWeight (fun j => u j + v j) (indep3 k) =
      indepWeight u (indep3 k) + indepWeight v (indep3 k) := by
    unfold indepWeight
    have : ∀ j : Fin 7, (if indep3 k j then u j + v j else 0) =
        (if indep3 k j then u j else 0) + (if indep3 k j then v j else 0) := by
      intro j; split <;> simp [Rat.zero_add]
    simp only [this]
    exact sum7_add _ _
  rw [hsplit]
  exact rat_add_le_add (le_max7 _ k) (le_max7 _ k)

theorem alphaW_pos_homog {c : Rat} (hc : 0 ≤ c) (w : Fin 7 → Rat) :
    alphaW (fun j => c * w j) ≤ c * alphaW w := by
  apply alphaW_le_of_forall_indep3
  intro k
  have hscale : indepWeight (fun j => c * w j) (indep3 k) =
      c * indepWeight w (indep3 k) := by
    unfold indepWeight
    have : ∀ j : Fin 7, (if indep3 k j then c * w j else 0) =
        c * (if indep3 k j then w j else 0) := by
      intro j; split <;> simp [Rat.mul_zero]
    simp only [this]
    exact sum7_mul_left c _
  rw [hscale]
  exact Rat.mul_le_mul_of_nonneg_left (le_max7 _ k) hc

/-- Key algebraic identity for any subset `s : Fin 7 → Bool` under a pyramid decomposition:
`w(s) = |s| * a + ∑_{i : Fin 7} b_i * (1_s(i) + 1_s(i+1))`. -/
theorem indepWeight_weightOf (a : Rat) (b : Fin 7 → Rat) (s : Fin 7 → Bool) :
    indepWeight (weightOf a b) s =
      ((card7 s : Nat) : Rat) * a +
      sum7 (fun i => b i * ((if s i then (1 : Rat) else 0) +
                            (if s (next7 i) then (1 : Rat) else 0))) := by
  have hval : ∀ j : Fin 7,
      (if s j then weightOf a b j else 0) =
      ((if s j then 1 else 0 : Nat) : Rat) * a +
      b j * (if s j then (1 : Rat) else 0) +
      b (prev7 j) * (if s j then (1 : Rat) else 0) := by
    intro j
    unfold weightOf
    cases s j
    · change (0 : Rat) = (0 : Rat) * a + b j * 0 + b (prev7 j) * 0
      rw [Rat.zero_mul, Rat.mul_zero, Rat.mul_zero, Rat.add_zero, Rat.add_zero]
    · change a + b j + b (prev7 j) = (1 : Rat) * a + b j * 1 + b (prev7 j) * 1
      rw [Rat.one_mul, Rat.mul_one, Rat.mul_one]
  unfold indepWeight card7
  have heq : (fun j => if s j then weightOf a b j else 0) =
      (fun j => ((if s j then 1 else 0 : Nat) : Rat) * a +
                b j * (if s j then (1 : Rat) else 0) +
                b (prev7 j) * (if s j then (1 : Rat) else 0)) := funext hval
  rw [heq]
  have hrearr :
      sum7 (fun j => ((if s j then 1 else 0 : Nat) : Rat) * a +
                     b j * (if s j then (1 : Rat) else 0) +
                     b (prev7 j) * (if s j then (1 : Rat) else 0)) =
      sum7 (fun j => ((if s j then 1 else 0 : Nat) : Rat) * a) +
      sum7 (fun j => b j * (if s j then (1 : Rat) else 0)) +
      sum7 (fun j => b (prev7 j) * (if s j then (1 : Rat) else 0)) := by
    unfold sum7; dsimp only; ac_rfl
  rw [hrearr]
  have ha : sum7 (fun j => ((if s j then 1 else 0 : Nat) : Rat) * a) =
      ((sum7Nat (fun j => if s j then 1 else 0) : Nat) : Rat) * a := by
    unfold sum7 sum7Nat; dsimp only
    simp only [Rat.natCast_add, Rat.add_mul]
  have hb : sum7 (fun j => b j * (if s j then (1 : Rat) else 0)) +
            sum7 (fun j => b (prev7 j) * (if s j then (1 : Rat) else 0)) =
      sum7 (fun i => b i * ((if s i then (1 : Rat) else 0) + (if s (next7 i) then (1 : Rat) else 0))) := by
    have hshift : sum7 (fun j => b (prev7 j) * (if s j then (1 : Rat) else 0)) =
        sum7 (fun i => b i * (if s (next7 i) then (1 : Rat) else 0)) := by
      unfold sum7
      change b 6 * (if s 0 then (1 : Rat) else 0) + b 0 * (if s 1 then 1 else 0) +
             b 1 * (if s 2 then 1 else 0) + b 2 * (if s 3 then 1 else 0) +
             b 3 * (if s 4 then 1 else 0) + b 4 * (if s 5 then 1 else 0) +
             b 5 * (if s 6 then 1 else 0) =
             b 0 * (if s 1 then 1 else 0) + b 1 * (if s 2 then 1 else 0) +
             b 2 * (if s 3 then 1 else 0) + b 3 * (if s 4 then 1 else 0) +
             b 4 * (if s 5 then 1 else 0) + b 5 * (if s 6 then 1 else 0) +
             b 6 * (if s 0 then 1 else 0)
      ac_rfl
    rw [hshift, ← sum7_add]
    congr 1; funext i; exact (Rat.mul_add _ _ _).symm
  rw [ha, Rat.add_assoc, hb]

/-- Exact evaluation on each maximal size-3 independent set `I_k`:
`w(I_k) = 3 * a + ∑ b_i - b_k`. -/
theorem indepWeight_indep3_weightOf (a : Rat) (b : Fin 7 → Rat) (k : Fin 7) :
    indepWeight (weightOf a b) (indep3 k) = (3 : Rat) * a + sum7 b - b k := by
  rw [indepWeight_weightOf, card7_indep3]
  have hterm : ∀ i : Fin 7,
      b i * ((if indep3 k i then (1 : Rat) else 0) + (if indep3 k (next7 i) then (1 : Rat) else 0)) =
      b i - if i = k then b i else 0 := by
    intro i
    rw [indep3_hits_edge]
    split
    · rw [Rat.mul_zero, Rat.sub_eq_add_neg, Rat.add_neg_cancel]
    · rw [Rat.mul_one, Rat.sub_eq_add_neg, Rat.neg_zero, Rat.add_zero]
  simp only [hterm, sum7_sub, sum7_ite_eq]
  rw [Rat.sub_eq_add_neg, Rat.sub_eq_add_neg, Rat.add_assoc]
  rfl

/-- **Core Pyramid-Cap Upper Bound (pointwise for every independent set `s`):**
If `a ≥ 0` and `b_i ≥ 0`, then every independent set `s` of `C_7` satisfies
`∑_{j ∈ s} (a + b_j + b_{j-1}) ≤ 3 * a + ∑_{i : Fin 7} b_i`. -/
theorem indepWeight_pyramid_le {a : Rat} {b : Fin 7 → Rat}
    (ha : 0 ≤ a) (hb : ∀ i : Fin 7, 0 ≤ b i)
    {s : Fin 7 → Bool} (hs : IsIndepC7 s) :
    indepWeight (weightOf a b) s ≤ (3 : Rat) * a + sum7 b := by
  rw [indepWeight_weightOf]
  have hcard : ((card7 s : Nat) : Rat) ≤ (3 : Rat) :=
    rat_nat_le (card7 s) 3 (indep_card_le_three hs)
  have h1 : ((card7 s : Nat) : Rat) * a ≤ (3 : Rat) * a :=
    Rat.mul_le_mul_of_nonneg_right hcard ha
  have h2 : sum7 (fun i => b i * ((if s i then (1 : Rat) else 0) +
                                  (if s (next7 i) then (1 : Rat) else 0))) ≤ sum7 b := by
    apply sum7_le_sum7
    intro i
    have hedge : (if s i then (1 : Rat) else 0) + (if s (next7 i) then (1 : Rat) else 0) ≤ 1 := by
      have hnb := indep_edge_not_both hs i
      cases hi : s i <;> cases hni : s (next7 i)
      · simp only [Bool.false_eq_true, ite_false, Rat.add_zero]; exact rat_zero_le_one
      · simp only [Bool.false_eq_true, ite_false, ite_true, Rat.zero_add]; exact Rat.le_refl
      · simp only [Bool.false_eq_true, ite_false, ite_true, Rat.add_zero]; exact Rat.le_refl
      · exact False.elim (hnb ⟨hi, hni⟩)
    have hm := Rat.mul_le_mul_of_nonneg_left hedge (hb i)
    rwa [Rat.mul_one] at hm
  exact rat_add_le_add h1 h2

/-- **Core Pyramid-Cap Lemma on `C_7`:**
For any `a ≥ 0` and `b_i ≥ 0`,
`α(C_7, a • 1_7 + ∑ b_i (e_i + e_{i+1})) ≤ 3 * a + ∑ b_i`. -/
theorem alphaW_pyramid_le {a : Rat} {b : Fin 7 → Rat}
    (ha : 0 ≤ a) (hb : ∀ i : Fin 7, 0 ≤ b i) :
    alphaW (weightOf a b) ≤ (3 : Rat) * a + sum7 b := by
  apply alphaW_le_of_forall_indep3
  intro k
  exact indepWeight_pyramid_le ha hb (isIndep_indep3 k)

/-- Domination form: any weight vector `w ≤ a • 1_7 + ∑ b_i (e_i + e_{i+1})` with
`a ≥ 0, b_i ≥ 0` satisfies `α(C_7, w) ≤ 3 * a + ∑ b_i`. -/
theorem alphaW_pyramid_le_of_dom {w : Fin 7 → Rat} {a : Rat} {b : Fin 7 → Rat}
    (ha : 0 ≤ a) (hb : ∀ i : Fin 7, 0 ≤ b i)
    (hdom : ∀ j : Fin 7, w j ≤ weightOf a b j) :
    alphaW w ≤ (3 : Rat) * a + sum7 b :=
  Rat.le_trans (alphaW_mono hdom) (alphaW_pyramid_le ha hb)

/-- Exact weighted independence formula for any pyramid decomposition (even without
sign assumptions on `a` and `b`):
`α(C_7, weightOf a b) = 3 * a + ∑ b_i - min_i b_i`. -/
theorem alphaW_pyramid_eq (a : Rat) (b : Fin 7 → Rat) :
    alphaW (weightOf a b) = (3 : Rat) * a + sum7 b - min7 b := by
  unfold alphaW
  have hfun : (fun k => indepWeight (weightOf a b) (indep3 k)) =
      (fun k => (3 : Rat) * a + sum7 b - b k) := by
    funext k
    exact indepWeight_indep3_weightOf a b k
  rw [hfun]
  apply Rat.le_antisymm
  · apply max7_le
    intro k
    exact rat_sub_le_sub_left (min7_le b k)
  · rcases exists_min7 b with ⟨k, hk⟩
    rw [hk]
    exact le_max7 (fun i => (3 : Rat) * a + sum7 b - b i) k

/-- Tightness corollary: when `min_i b_i = 0`, the pyramid-cap bound is an exact equality
`α(C_7, weightOf a b) = 3 * a + ∑ b_i`. -/
theorem alphaW_pyramid_eq_of_min_zero (a : Rat) {b : Fin 7 → Rat} (hmin : min7 b = 0) :
    alphaW (weightOf a b) = (3 : Rat) * a + sum7 b := by
  rw [alphaW_pyramid_eq, hmin, Rat.sub_eq_add_neg, Rat.neg_zero, Rat.add_zero]

/-! ## Section 4: Exact Canonical Inversion & `STAB(C_7)°` Pyramid-Cap Converse -/

/-- Alternating sum `S_k(w) = ∑ w_j - 2 * w(I_k)`. -/
def altSum (w : Fin 7 → Rat) (k : Fin 7) : Rat :=
  sum7 w - (2 : Rat) * indepWeight w (indep3 k)

/-- Explicit formula: `S_k(w) = w_k + w_{k+1} + w_{k+3} + w_{k+5} - (w_{k+2} + w_{k+4} + w_{k+6})`. -/
theorem altSum_explicit (w : Fin 7 → Rat) (k : Fin 7) :
    altSum w k =
      w k + w ⟨(k.val + 1) % 7, Nat.mod_lt _ (by omega)⟩ +
      w ⟨(k.val + 3) % 7, Nat.mod_lt _ (by omega)⟩ +
      w ⟨(k.val + 5) % 7, Nat.mod_lt _ (by omega)⟩ -
      (w ⟨(k.val + 2) % 7, Nat.mod_lt _ (by omega)⟩ +
       w ⟨(k.val + 4) % 7, Nat.mod_lt _ (by omega)⟩ +
       w ⟨(k.val + 6) % 7, Nat.mod_lt _ (by omega)⟩) := by
  let k2 : Fin 7 := ⟨(k.val + 2) % 7, Nat.mod_lt _ (by omega)⟩
  let k4 : Fin 7 := ⟨(k.val + 4) % 7, Nat.mod_lt _ (by omega)⟩
  let k6 : Fin 7 := ⟨(k.val + 6) % 7, Nat.mod_lt _ (by omega)⟩
  have hdisj : ∀ j : Fin 7,
      (if indep3 k j then w j else 0) =
      (if j = k2 then w j else 0) + (if j = k4 then w j else 0) + (if j = k6 then w j else 0) := by
    intro j
    have h12 : k2 ≠ k4 := by unfold k2 k4; revert k; decide
    have h13 : k2 ≠ k6 := by unfold k2 k6; revert k; decide
    have h23 : k4 ≠ k6 := by unfold k4 k6; revert k; decide
    have hiff : indep3 k j = true ↔ (j = k2 ∨ j = k4 ∨ j = k6) := by
      unfold indep3 k2 k4 k6
      simp only [Bool.or_eq_true, beq_iff_eq, Fin.ext_iff, or_assoc]
    by_cases a : j = k2
    · have b : j ≠ k4 := fun h => h12 (a.symm.trans h)
      have c : j ≠ k6 := fun h => h13 (a.symm.trans h)
      rw [if_pos (hiff.mpr (Or.inl a)), if_pos a, if_neg b, if_neg c, Rat.add_zero, Rat.add_zero]
    · by_cases b : j = k4
      · have c : j ≠ k6 := fun h => h23 (b.symm.trans h)
        rw [if_pos (hiff.mpr (Or.inr (Or.inl b))), if_neg a, if_pos b, if_neg c, Rat.zero_add, Rat.add_zero]
      · by_cases c : j = k6
        · rw [if_pos (hiff.mpr (Or.inr (Or.inr c))), if_neg a, if_neg b, if_pos c, Rat.zero_add, Rat.zero_add]
        · have hn : ¬ indep3 k j = true := fun h =>
            (hiff.mp h).elim a (fun h' => h'.elim b c)
          rw [if_neg hn, if_neg a, if_neg b, if_neg c, Rat.add_zero, Rat.add_zero]
  have hind : indepWeight w (indep3 k) = w k2 + w k4 + w k6 := by
    unfold indepWeight
    rw [show (fun j => if indep3 k j then w j else 0) =
        (fun j => (if j = k2 then w j else 0) + (if j = k4 then w j else 0) + (if j = k6 then w j else 0))
        from funext hdisj]
    rw [sum7_add, sum7_add, sum7_ite_eq, sum7_ite_eq, sum7_ite_eq]
  have hsum : sum7 w =
      w k + w ⟨(k.val + 1) % 7, Nat.mod_lt _ (by omega)⟩ +
      w ⟨(k.val + 3) % 7, Nat.mod_lt _ (by omega)⟩ +
      w ⟨(k.val + 5) % 7, Nat.mod_lt _ (by omega)⟩ +
      (w k2 + w k4 + w k6) := by
    have hk_eq : ∀ v : Nat, ∀ hv : v < 7, k = ⟨v, hv⟩ →
        sum7 w =
        w ⟨v, hv⟩ + w ⟨(v + 1) % 7, Nat.mod_lt _ (by omega)⟩ +
        w ⟨(v + 3) % 7, Nat.mod_lt _ (by omega)⟩ +
        w ⟨(v + 5) % 7, Nat.mod_lt _ (by omega)⟩ +
        (w ⟨(v + 2) % 7, Nat.mod_lt _ (by omega)⟩ +
         w ⟨(v + 4) % 7, Nat.mod_lt _ (by omega)⟩ +
         w ⟨(v + 6) % 7, Nat.mod_lt _ (by omega)⟩) := by
      intro v hv _
      unfold sum7
      match v, hv with
      | 0, _ =>
          change w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 =
                 w 0 + w 1 + w 3 + w 5 + (w 2 + w 4 + w 6); ac_rfl
      | 1, _ =>
          change w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 =
                 w 1 + w 2 + w 4 + w 6 + (w 3 + w 5 + w 0); ac_rfl
      | 2, _ =>
          change w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 =
                 w 2 + w 3 + w 5 + w 0 + (w 4 + w 6 + w 1); ac_rfl
      | 3, _ =>
          change w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 =
                 w 3 + w 4 + w 6 + w 1 + (w 5 + w 0 + w 2); ac_rfl
      | 4, _ =>
          change w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 =
                 w 4 + w 5 + w 0 + w 2 + (w 6 + w 1 + w 3); ac_rfl
      | 5, _ =>
          change w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 =
                 w 5 + w 6 + w 1 + w 3 + (w 0 + w 2 + w 4); ac_rfl
      | 6, _ =>
          change w 0 + w 1 + w 2 + w 3 + w 4 + w 5 + w 6 =
                 w 6 + w 0 + w 2 + w 4 + (w 1 + w 3 + w 5); ac_rfl
    cases k with | mk kv hk => exact hk_eq kv hk rfl
  unfold altSum
  rw [hsum, hind, rat_two_mul, Rat.sub_eq_add_neg, Rat.sub_eq_add_neg, rat_neg_add]
  have hcancel : ∀ x y : Rat, (x + y) + (-y + -y) = x + -y := by
    intro x y
    have hr : (x + y) + (-y + -y) = (x + -y) + (y + -y) := by ac_rfl
    rw [hr, Rat.add_neg_cancel, Rat.add_zero]
  exact hcancel _ _

/-- Canonical apex coefficient `a = min_k S_k(w) = ∑ w_j - 2 * α(C_7, w)`. -/
def canonA (w : Fin 7 → Rat) : Rat :=
  min7 (altSum w)

/-- Canonical edge coefficients `b_k = (S_k(w) - a) / 2`. -/
def canonB (w : Fin 7 → Rat) (k : Fin 7) : Rat :=
  (altSum w k - canonA w) / 2

theorem canonB_nonneg (w : Fin 7 → Rat) (k : Fin 7) : 0 ≤ canonB w k := by
  unfold canonB canonA
  exact rat_div_two_nonneg (rat_sub_nonneg_iff.mpr (min7_le (altSum w) k))

theorem min7_canonB_eq_zero (w : Fin 7 → Rat) : min7 (canonB w) = 0 := by
  unfold canonB canonA
  rw [min7_div_two, min7_self_sub_min7, rat_zero_div_two]

private theorem altSum_add_prev_aux (x0 x1 x2 x3 x4 x5 x6 : Rat) :
    (x0 + x1 + x3 + x5 - (x2 + x4 + x6)) +
    (x6 + x0 + x2 + x4 - (x1 + x3 + x5)) = (2 : Rat) * x0 := by
  rw [rat_two_mul, Rat.sub_eq_add_neg, Rat.sub_eq_add_neg, rat_neg_add, rat_neg_add,
      rat_neg_add, rat_neg_add]
  have h : (x0 + x1 + x3 + x5 + (-x2 + -x4 + -x6)) +
           (x6 + x0 + x2 + x4 + (-x1 + -x3 + -x5)) =
           (x0 + x0) + (x1 + -x1) + (x2 + -x2) + (x3 + -x3) +
           (x4 + -x4) + (x5 + -x5) + (x6 + -x6) := by ac_rfl
  rw [h]
  simp only [Rat.add_neg_cancel, Rat.add_zero]

theorem altSum_add_prev (w : Fin 7 → Rat) (j : Fin 7) :
    altSum w j + altSum w (prev7 j) = (2 : Rat) * w j := by
  rw [altSum_explicit w j, altSum_explicit w (prev7 j)]
  unfold prev7
  match j with
  | ⟨0, _⟩ =>
      dsimp only; simp only [Nat.reduceAdd, Nat.reduceMod]
      exact altSum_add_prev_aux (w 0) (w 1) (w 2) (w 3) (w 4) (w 5) (w 6)
  | ⟨1, _⟩ =>
      dsimp only; simp only [Nat.reduceAdd, Nat.reduceMod]
      exact altSum_add_prev_aux (w 1) (w 2) (w 3) (w 4) (w 5) (w 6) (w 0)
  | ⟨2, _⟩ =>
      dsimp only; simp only [Nat.reduceAdd, Nat.reduceMod]
      exact altSum_add_prev_aux (w 2) (w 3) (w 4) (w 5) (w 6) (w 0) (w 1)
  | ⟨3, _⟩ =>
      dsimp only; simp only [Nat.reduceAdd, Nat.reduceMod]
      exact altSum_add_prev_aux (w 3) (w 4) (w 5) (w 6) (w 0) (w 1) (w 2)
  | ⟨4, _⟩ =>
      dsimp only; simp only [Nat.reduceAdd, Nat.reduceMod]
      exact altSum_add_prev_aux (w 4) (w 5) (w 6) (w 0) (w 1) (w 2) (w 3)
  | ⟨5, _⟩ =>
      dsimp only; simp only [Nat.reduceAdd, Nat.reduceMod]
      exact altSum_add_prev_aux (w 5) (w 6) (w 0) (w 1) (w 2) (w 3) (w 4)
  | ⟨6, _⟩ =>
      dsimp only; simp only [Nat.reduceAdd, Nat.reduceMod]
      exact altSum_add_prev_aux (w 6) (w 0) (w 1) (w 2) (w 3) (w 4) (w 5)

/-- **Exact Algebraic Inversion Theorem:**
Every vector `w : Fin 7 → Rat` equals `weightOf (canonA w) (canonB w)` identically,
with `canonB w ≥ 0` and `min_k (canonB w k) = 0`. -/
theorem weightOf_canon_eq (w : Fin 7 → Rat) (j : Fin 7) :
    weightOf (canonA w) (canonB w) j = w j := by
  apply rat_eq_of_two_mul_eq
  unfold weightOf canonB
  rw [Rat.mul_add, Rat.mul_add, rat_mul_div_two, rat_mul_div_two]
  have h1 : (2 : Rat) * canonA w + (altSum w j - canonA w) + (altSum w (prev7 j) - canonA w) =
      altSum w j + altSum w (prev7 j) := by
    rw [rat_two_mul, Rat.sub_eq_add_neg, Rat.sub_eq_add_neg]
    have hrearr : (canonA w + canonA w) + (altSum w j + -canonA w) +
        (altSum w (prev7 j) + -canonA w) =
        (altSum w j + altSum w (prev7 j)) +
        (canonA w + -canonA w) + (canonA w + -canonA w) := by ac_rfl
    rw [hrearr, Rat.add_neg_cancel, Rat.add_zero, Rat.add_zero]
  rw [h1, altSum_add_prev]

/-- Exact formula for the canonical apex coefficient: `canonA w = ∑ w_j - 2 * α(C_7, w)`. -/
theorem canonA_eq (w : Fin 7 → Rat) :
    canonA w = sum7 w - (2 : Rat) * alphaW w := by
  unfold canonA altSum alphaW
  rw [min7_const_sub]
  have hmax : max7 (fun k => (2 : Rat) * indepWeight w (indep3 k)) =
      (2 : Rat) * max7 (fun k => indepWeight w (indep3 k)) := by
    apply Rat.le_antisymm
    · apply max7_le
      intro k
      exact Rat.mul_le_mul_of_nonneg_left (le_max7 _ k) rat_zero_le_two
    · rcases exists_max7 (fun k => indepWeight w (indep3 k)) with ⟨k, hk⟩
      rw [hk]
      exact le_max7 (fun i => (2 : Rat) * indepWeight w (indep3 i)) k
  rw [hmax]

/-- The pyramid-cap bound evaluated at the canonical decomposition equals `α(C_7, w)` exactly. -/
theorem pyramid_bound_eq_alphaW (w : Fin 7 → Rat) :
    (3 : Rat) * canonA w + sum7 (canonB w) = alphaW w := by
  have heq : weightOf (canonA w) (canonB w) = w := funext (weightOf_canon_eq w)
  have h := alphaW_pyramid_eq_of_min_zero (canonA w) (min7_canonB_eq_zero w)
  rw [heq] at h
  exact h.symm

/-- **Uniqueness of the Pyramid Decomposition:**
For any `w = weightOf a b`, necessarily `canonA w = a + 2 * min7 b` and
`b k = canonB w k + min7 b`. In particular, when `min7 b = 0`, `(a, b) = (canonA w, canonB w)`. -/
theorem pyramid_decomp_unique (a : Rat) (b : Fin 7 → Rat) :
    let w := weightOf a b
    canonA w = a + (2 : Rat) * min7 b ∧
    ∀ k : Fin 7, b k = canonB w k + min7 b := by
  intro w
  have hcancel : ∀ x : Rat,
      ((7 : Rat) * a + (2 : Rat) * sum7 b) - (2 : Rat) * ((3 : Rat) * a + sum7 b - x) =
      a + (2 : Rat) * x := by
    intro x
    rw [rat_mul_sub, Rat.mul_add, ← Rat.mul_assoc, ← rat_six_eq,
        rat_seven_eq_one_add_six, Rat.add_mul, Rat.one_mul,
        Rat.sub_eq_add_neg, Rat.sub_eq_add_neg, rat_neg_add, rat_neg_add, Rat.neg_neg]
    have hrearr : (a + (6 : Rat) * a + (2 : Rat) * sum7 b) +
        (-((6 : Rat) * a) + -((2 : Rat) * sum7 b) + (2 : Rat) * x) =
        a + (2 : Rat) * x +
        ((6 : Rat) * a + -((6 : Rat) * a)) +
        ((2 : Rat) * sum7 b + -((2 : Rat) * sum7 b)) := by ac_rfl
    rw [hrearr, Rat.add_neg_cancel, Rat.add_neg_cancel, Rat.add_zero, Rat.add_zero]
  have ha : canonA w = a + (2 : Rat) * min7 b := by
    rw [canonA_eq, sum7_weightOf, alphaW_pyramid_eq]
    exact hcancel (min7 b)
  refine ⟨ha, fun k => ?_⟩
  have halt : altSum w k = a + (2 : Rat) * b k := by
    unfold altSum
    rw [sum7_weightOf, indepWeight_indep3_weightOf]
    exact hcancel (b k)
  unfold canonB
  rw [halt, ha]
  have hsub : (a + (2 : Rat) * b k) - (a + (2 : Rat) * min7 b) = (2 : Rat) * (b k - min7 b) := by
    rw [rat_mul_sub, Rat.sub_eq_add_neg, Rat.sub_eq_add_neg, rat_neg_add]
    have hrearr : (a + (2 : Rat) * b k) + (-a + -((2 : Rat) * min7 b)) =
        (2 : Rat) * b k + -((2 : Rat) * min7 b) + (a + -a) := by ac_rfl
    rw [hrearr, Rat.add_neg_cancel, Rat.add_zero]
  rw [hsub, Rat.div_def, Rat.mul_comm (2 : Rat) _, Rat.mul_assoc,
      Rat.mul_inv_cancel (2 : Rat) rat_two_ne_zero, Rat.mul_one, rat_sub_add_cancel]

/-- **Exact Pyramid-Cap Converse on `STAB(C_7)°`:**
Every `w ∈ STAB(C_7)°` (i.e. `w ≥ 0`, `α(C_7, w) ≤ 1`) with `∑ w_j ≥ 2` admits an
exact convex-corner decomposition
`w = (3 * a) • ((1/3) • 1_7) + ∑ b_i • (e_i + e_{i+1})`
with `a ≥ 0`, `b_i ≥ 0`, `min_i b_i = 0`, `3 * a + ∑ b_i ≤ 1`, and `∑ w_j - 2 ≤ a`. -/
theorem pyramid_cap_exists_of_sum_ge_two {w : Fin 7 → Rat}
    (hα : alphaW w ≤ 1) (hsum : (2 : Rat) ≤ sum7 w) :
    ∃ (a : Rat) (b : Fin 7 → Rat),
      0 ≤ a ∧
      (∀ i : Fin 7, 0 ≤ b i) ∧
      min7 b = 0 ∧
      (∀ j : Fin 7, w j = weightOf a b j) ∧
      (3 : Rat) * a + sum7 b ≤ 1 ∧
      sum7 w - 2 ≤ a := by
  have h2α : (2 : Rat) * alphaW w ≤ 2 := by
    have := Rat.mul_le_mul_of_nonneg_left hα rat_zero_le_two
    rwa [Rat.mul_one] at this
  refine ⟨canonA w, canonB w, ?_, canonB_nonneg w, min7_canonB_eq_zero w,
          fun j => (weightOf_canon_eq w j).symm, ?_, ?_⟩
  · rw [canonA_eq]
    exact rat_sub_nonneg_iff.mpr (Rat.le_trans h2α hsum)
  · rw [pyramid_bound_eq_alphaW]
    exact hα
  · rw [canonA_eq]
    exact rat_sub_le_sub_left h2α

/-- On the 7-edge base `∑ w_j = 2, α(C_7, w) = 1`, the canonical decomposition lies
exactly in `CLIQUE(C_7) = conv{e_i + e_{i+1}}`: `canonA w = 0`, `canonB w ≥ 0`,
and `∑ canonB w i = 1`. -/
theorem pyramid_cap_base_eq_clique {w : Fin 7 → Rat}
    (hα : alphaW w = 1) (hsum : sum7 w = 2) :
    canonA w = 0 ∧
    (∀ i : Fin 7, 0 ≤ canonB w i) ∧
    sum7 (canonB w) = 1 ∧
    (∀ j : Fin 7, w j = sum7 (fun i => canonB w i * edgeInd i j)) := by
  have ha0 : canonA w = 0 := by
    rw [canonA_eq, hsum, hα, Rat.mul_one, Rat.sub_eq_add_neg, Rat.add_neg_cancel]
  have hsb : sum7 (canonB w) = 1 := by
    have h := pyramid_bound_eq_alphaW w
    rw [ha0, Rat.mul_zero, Rat.zero_add, hα] at h
    exact h
  refine ⟨ha0, canonB_nonneg w, hsb, fun j => ?_⟩
  have h := (weightOf_canon_eq w j).symm
  rw [weightOf_eq_lincomb, ha0, Rat.zero_mul, Rat.zero_add] at h
  exact h

/-! ## Section 5: Linear Subadditivity for Any Valid Functional `φ ≥ α` -/

/-- A valid weighted functional on `C_7`: dominates `α(C_7, ·)`, is subadditive,
positively subhomogeneous, and assigns value at most `1` to each edge clique `e_i + e_{i+1}`.
(Satisfied by `α(C_7, ·)`, `ϑ(C_7, ·)`, `Θ(C_7, ·)`, and every valid anti-blocking corner
functional containing `CLIQUE(C_7)`.) -/
structure WeightedC7Functional where
  phi : (Fin 7 → Rat) → Rat
  valid : ∀ w : Fin 7 → Rat, (∀ j : Fin 7, 0 ≤ w j) → alphaW w ≤ phi w
  subadd : ∀ u v : Fin 7 → Rat, (∀ j : Fin 7, 0 ≤ u j) → (∀ j : Fin 7, 0 ≤ v j) →
    phi (fun j => u j + v j) ≤ phi u + phi v
  pos_homog : ∀ (c : Rat) (w : Fin 7 → Rat), 0 ≤ c → (∀ j : Fin 7, 0 ≤ w j) →
    phi (fun j => c * w j) ≤ c * phi w
  edge_le_one : ∀ i : Fin 7, phi (edgeInd i) ≤ 1

theorem WeightedC7Functional.phi_edge_eq_one (F : WeightedC7Functional) (i : Fin 7) :
    F.phi (edgeInd i) = 1 := by
  apply Rat.le_antisymm (F.edge_le_one i)
  have hv := F.valid (edgeInd i) (edgeInd_nonneg i)
  rwa [alphaW_edgeInd] at hv

theorem WeightedC7Functional.phi_ones_ge_three (F : WeightedC7Functional) :
    (3 : Rat) ≤ F.phi (fun _ => 1) := by
  have hv := F.valid (fun _ => 1) (fun _ => rat_zero_le_one)
  rwa [alphaW_ones] at hv

/-- Non-negativity of `weightOf a b` when `a ≥ 0` and `b_i ≥ 0`. -/
theorem weightOf_nonneg {a : Rat} {b : Fin 7 → Rat}
    (ha : 0 ≤ a) (hb : ∀ i : Fin 7, 0 ≤ b i) (j : Fin 7) : 0 ≤ weightOf a b j := by
  unfold weightOf
  exact rat_add_nonneg (rat_add_nonneg ha (hb j)) (hb (prev7 j))

/-- **Linear Subadditivity on the Pyramid Cap:**
For any valid functional `F` with `F.phi ≥ α`, and any non-negative decomposition
`w = a • 1_7 + ∑_{i : Fin 7} b_i • (e_i + e_{i+1})` (`a ≥ 0`, `b_i ≥ 0`),
`F.phi w ≤ a * F.phi(1_7) + ∑_{i : Fin 7} b_i`. -/
theorem phi_pyramid_subadd (F : WeightedC7Functional) {a : Rat} {b : Fin 7 → Rat}
    (ha : 0 ≤ a) (hb : ∀ i : Fin 7, 0 ≤ b i) :
    F.phi (weightOf a b) ≤ a * F.phi (fun _ => 1) + sum7 b := by
  let t0 : Fin 7 → Rat := fun _ => a * 1
  let e : Fin 7 → Fin 7 → Rat := fun i j => b i * edgeInd i j
  have ht0_nn : ∀ j, 0 ≤ t0 j := fun _ => rat_mul_nonneg ha rat_zero_le_one
  have he_nn : ∀ i j, 0 ≤ e i j := fun i j => rat_mul_nonneg (hb i) (edgeInd_nonneg i j)
  have hadd_nn : ∀ u v : Fin 7 → Rat, (∀ j, 0 ≤ u j) → (∀ j, 0 ≤ v j) →
      ∀ j, 0 ≤ u j + v j := fun _ _ hu hv j => rat_add_nonneg (hu j) (hv j)
  have heq : weightOf a b =
      fun j => t0 j + ((((((e 0 j + e 1 j) + e 2 j) + e 3 j) + e 4 j) + e 5 j) + e 6 j) := by
    funext j
    rw [weightOf_eq_lincomb]
    rfl
  rw [heq]
  have s0 := F.subadd t0 (fun j => ((((((e 0 j + e 1 j) + e 2 j) + e 3 j) + e 4 j) + e 5 j) + e 6 j)) ht0_nn
    (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (he_nn 0) (he_nn 1)) (he_nn 2)) (he_nn 3)) (he_nn 4)) (he_nn 5)) (he_nn 6))
  have s1 := F.subadd (fun j => (((((e 0 j + e 1 j) + e 2 j) + e 3 j) + e 4 j) + e 5 j)) (e 6)
    (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (he_nn 0) (he_nn 1)) (he_nn 2)) (he_nn 3)) (he_nn 4)) (he_nn 5)) (he_nn 6)
  have s2 := F.subadd (fun j => ((((e 0 j + e 1 j) + e 2 j) + e 3 j) + e 4 j)) (e 5)
    (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (he_nn 0) (he_nn 1)) (he_nn 2)) (he_nn 3)) (he_nn 4)) (he_nn 5)
  have s3 := F.subadd (fun j => (((e 0 j + e 1 j) + e 2 j) + e 3 j)) (e 4)
    (hadd_nn _ _ (hadd_nn _ _ (hadd_nn _ _ (he_nn 0) (he_nn 1)) (he_nn 2)) (he_nn 3)) (he_nn 4)
  have s4 := F.subadd (fun j => ((e 0 j + e 1 j) + e 2 j)) (e 3)
    (hadd_nn _ _ (hadd_nn _ _ (he_nn 0) (he_nn 1)) (he_nn 2)) (he_nn 3)
  have s5 := F.subadd (fun j => (e 0 j + e 1 j)) (e 2)
    (hadd_nn _ _ (he_nn 0) (he_nn 1)) (he_nn 2)
  have s6 := F.subadd (e 0) (e 1) (he_nn 0) (he_nn 1)
  have hstep_sum :
      F.phi (fun j => t0 j + ((((((e 0 j + e 1 j) + e 2 j) + e 3 j) + e 4 j) + e 5 j) + e 6 j)) ≤
      F.phi t0 + ((((((F.phi (e 0) + F.phi (e 1)) + F.phi (e 2)) + F.phi (e 3)) + F.phi (e 4)) + F.phi (e 5)) + F.phi (e 6)) :=
    Rat.le_trans s0 (Rat.add_le_add_left.mpr
      (Rat.le_trans s1 (Rat.add_le_add_right.mpr
        (Rat.le_trans s2 (Rat.add_le_add_right.mpr
          (Rat.le_trans s3 (Rat.add_le_add_right.mpr
            (Rat.le_trans s4 (Rat.add_le_add_right.mpr
              (Rat.le_trans s5 (Rat.add_le_add_right.mpr s6)))))))))))
  have hphi_t0 : F.phi t0 ≤ a * F.phi (fun _ => 1) :=
    F.pos_homog a (fun _ => 1) ha (fun _ => rat_zero_le_one)
  have hphi_e : ∀ i : Fin 7, F.phi (e i) ≤ b i := by
    intro i
    have h1 := F.pos_homog (b i) (edgeInd i) (hb i) (edgeInd_nonneg i)
    have h2 : b i * F.phi (edgeInd i) ≤ b i * 1 :=
      Rat.mul_le_mul_of_nonneg_left (F.edge_le_one i) (hb i)
    rw [Rat.mul_one] at h2
    exact Rat.le_trans h1 h2
  have hsum_e : sum7 (fun i => F.phi (e i)) ≤ sum7 b := sum7_le_sum7 hphi_e
  exact Rat.le_trans hstep_sum (rat_add_le_add hphi_t0 hsum_e)

/-- Combined validity + linear subadditivity sandwich:
`α(C_7, w) ≤ F.phi(w) ≤ a * F.phi(1_7) + ∑ b_i`. -/
theorem alpha_le_phi_pyramid (F : WeightedC7Functional) {a : Rat} {b : Fin 7 → Rat}
    (ha : 0 ≤ a) (hb : ∀ i : Fin 7, 0 ≤ b i) :
    alphaW (weightOf a b) ≤ F.phi (weightOf a b) ∧
    F.phi (weightOf a b) ≤ a * F.phi (fun _ => 1) + sum7 b :=
  ⟨F.valid (weightOf a b) (weightOf_nonneg ha hb), phi_pyramid_subadd F ha hb⟩

/-- **Anti-Blocking Pyramid Corner Validity:**
For any `r0 ≥ 0` with `r0 * F.phi(1_7) ≤ 1` (i.e. `r0 ≤ 1 / F.phi(1_7)`), every point
`b = (λ * r0) • 1_7 + ∑ μ_i • (e_i + e_{i+1})` with `λ, μ_i ≥ 0` and `λ + ∑ μ_i ≤ 1`
satisfies `F.phi(b) ≤ 1` and `α(C_7, b) ≤ 1`. -/
theorem pyramid_corner_valid (F : WeightedC7Functional) {r0 lam : Rat} {mu : Fin 7 → Rat}
    (hr0 : 0 ≤ r0) (hr0_le : r0 * F.phi (fun _ => 1) ≤ 1)
    (hlam : 0 ≤ lam) (hmu : ∀ i : Fin 7, 0 ≤ mu i)
    (hconv : lam + sum7 mu ≤ 1) :
    F.phi (weightOf (lam * r0) mu) ≤ 1 ∧
    alphaW (weightOf (lam * r0) mu) ≤ 1 := by
  have ha : 0 ≤ lam * r0 := rat_mul_nonneg hlam hr0
  have hphi := phi_pyramid_subadd F ha hmu
  have h1 : (lam * r0) * F.phi (fun _ => 1) ≤ lam := by
    rw [Rat.mul_assoc]
    have hm := Rat.mul_le_mul_of_nonneg_left hr0_le hlam
    rwa [Rat.mul_one] at hm
  have hbound : F.phi (weightOf (lam * r0) mu) ≤ 1 :=
    Rat.le_trans hphi (Rat.le_trans (Rat.add_le_add_right.mpr h1) hconv)
  exact ⟨hbound, Rat.le_trans (F.valid _ (weightOf_nonneg ha hmu)) hbound⟩

/-- Exact coordinate-sum bound for any point in the pyramid corner `K(r_0)` when `7 * r_0 ≥ 2`:
`∑ b_j ≤ 7 * r_0`. -/
theorem pyramid_sum_le {r0 lam : Rat} {mu : Fin 7 → Rat}
    (hr0_ge : (2 : Rat) ≤ (7 : Rat) * r0)
    (hmu : ∀ i : Fin 7, 0 ≤ mu i)
    (hconv : lam + sum7 mu ≤ 1) :
    sum7 (weightOf (lam * r0) mu) ≤ (7 : Rat) * r0 := by
  rw [sum7_weightOf]
  have hsmu_le : sum7 mu ≤ 1 - lam := by
    have h := rat_sub_le_sub_right (c := lam) hconv
    have hcancel : lam + sum7 mu - lam = sum7 mu := by
      rw [Rat.add_comm, rat_add_sub_cancel]
    rwa [hcancel] at h
  have h2mu : (2 : Rat) * sum7 mu ≤ (2 : Rat) * (1 - lam) :=
    Rat.mul_le_mul_of_nonneg_left hsmu_le rat_zero_le_two
  have hstep : (7 : Rat) * (lam * r0) + (2 : Rat) * sum7 mu ≤
      (7 : Rat) * (lam * r0) + (2 : Rat) * (1 - lam) :=
    Rat.add_le_add_left.mpr h2mu
  have hrew : (7 : Rat) * (lam * r0) + (2 : Rat) * (1 - lam) =
      lam * ((7 : Rat) * r0 - 2) + 2 := by
    rw [rat_mul_sub, Rat.mul_one, rat_mul_sub, Rat.sub_eq_add_neg, Rat.sub_eq_add_neg]
    have h7 : (7 : Rat) * (lam * r0) = lam * ((7 : Rat) * r0) := by ac_rfl
    have h2 : lam * (2 : Rat) = (2 : Rat) * lam := Rat.mul_comm _ _
    rw [h7, h2]
    ac_rfl
  rw [hrew] at hstep
  have hlam_le_one : lam ≤ 1 := by
    have hsmu_nn : 0 ≤ sum7 mu := sum7_nonneg hmu
    have : lam ≤ lam + sum7 mu := by
      have := (Rat.add_le_add_left (c := lam)).mpr hsmu_nn
      rwa [Rat.add_zero] at this
    exact Rat.le_trans this hconv
  have hd_nn : 0 ≤ (7 : Rat) * r0 - 2 := rat_sub_nonneg_iff.mpr hr0_ge
  have hlast : lam * ((7 : Rat) * r0 - 2) + 2 ≤ (7 : Rat) * r0 := by
    have hm := Rat.mul_le_mul_of_nonneg_right hlam_le_one hd_nn
    rw [Rat.one_mul] at hm
    have := (Rat.add_le_add_right (c := 2)).mpr hm
    rwa [rat_sub_add_cancel] at this
  exact Rat.le_trans hstep hlast

/-- Canonical instance: `α(C_7, ·)` itself is a `WeightedC7Functional` with `φ(1_7) = 3`. -/
def alphaFunctional : WeightedC7Functional where
  phi := alphaW
  valid _ _ := Rat.le_refl
  subadd u v _ _ := alphaW_subadd u v
  pos_homog c w hc _ := alphaW_pos_homog hc w
  edge_le_one i := by rw [alphaW_edgeInd]; exact Rat.le_refl

theorem alphaFunctional_ones : alphaFunctional.phi (fun _ => 1) = 3 := alphaW_ones

/-! ## Section 6: Abstract Self-Power Survival of the Minimal Pyramid `K(r_0)` -/

/-- A subset `K ⊆ Rat^7` is convex and downward-closed in `Rat_+^7`. -/
def IsAntiBlocking7 (K : (Fin 7 → Rat) → Prop) : Prop :=
  K (fun _ => 0) ∧
  (∀ u v, K u → K v → ∀ t : Rat, 0 ≤ t → t ≤ 1 → K (fun j => t * u j + (1 - t) * v j)) ∧
  (∀ u v, (∀ j, 0 ≤ u j) → (∀ j, u j ≤ v j) → K v → K u)

/-- Any anti-blocking body containing the apex `r_0 • 1_7` and all 7 edge vectors
`e_i + e_{i+1}` contains the entire pyramid `K(r_0)`. -/
theorem pyramid_in_antiBlocking {K : (Fin 7 → Rat) → Prop} (hK : IsAntiBlocking7 K)
    {r0 : Rat} (hr0 : 0 ≤ r0)
    (hApex : K (fun _ => r0)) (hEdge : ∀ i : Fin 7, K (edgeInd i)) :
    ∀ (lam : Rat) (mu : Fin 7 → Rat),
      0 ≤ lam → (∀ i, 0 ≤ mu i) → lam + sum7 mu ≤ 1 →
      K (weightOf (lam * r0) mu) := by
  have hscale : ∀ u, K u → ∀ t : Rat, 0 ≤ t → t ≤ 1 → K (fun j => t * u j) := by
    intro u hu t ht0 ht1
    have h := hK.2.1 u (fun _ => 0) hu hK.1 t ht0 ht1
    have heq : (fun j => t * u j + (1 - t) * 0) = (fun j => t * u j) := by
      funext j; rw [Rat.mul_zero, Rat.add_zero]
    rwa [heq] at h
  intro lam mu hlam hmu hconv
  have hsum_nn : 0 ≤ sum7 mu := sum7_nonneg hmu
  -- Maintain normalized membership `c⁻¹ • u ∈ K` as vertices are accumulated.
  have hbuild : ∀ (c : Rat) (u : Fin 7 → Rat), 0 ≤ c →
      (c = 0 → ∀ j, u j = 0) → (∀ j, 0 ≤ u j) →
      (c ≠ 0 → K (fun j => c⁻¹ * u j)) →
      ∀ (d : Rat) (e : Fin 7 → Rat), 0 ≤ d → (∀ j, 0 ≤ e j) → K e →
      ((c + d = 0 → ∀ j, u j + d * e j = 0) ∧
       (∀ j, 0 ≤ u j + d * e j) ∧
       (c + d ≠ 0 → K (fun j => (c + d)⁻¹ * (u j + d * e j)))) := by
    intro c u hc0 huz hu hku d e hd he hke
    refine ⟨?_, fun j => rat_add_nonneg (hu j) (rat_mul_nonneg hd (he j)), ?_⟩
    · intro h0 j
      have hc_eq : c = 0 := Rat.le_antisymm (by
        have hcle : c ≤ c + d := by
          have := (Rat.add_le_add_left (c := c)).mpr hd
          rwa [Rat.add_zero] at this
        rwa [h0] at hcle) hc0
      have hd_eq : d = 0 := by rw [hc_eq, Rat.zero_add] at h0; exact h0
      rw [huz hc_eq j, hd_eq, Rat.zero_mul, Rat.add_zero]
    · intro hne
      by_cases hcz : c = 0
      · have hd_eq : c + d = d := by rw [hcz, Rat.zero_add]
        rw [hd_eq] at hne ⊢
        have heq : (fun j => d⁻¹ * (u j + d * e j)) = e := by
          funext j
          rw [huz hcz j, Rat.zero_add, ← Rat.mul_assoc, Rat.inv_mul_cancel d hne, Rat.one_mul]
        rwa [heq]
      · have hpos : 0 < c + d :=
          (Rat.le_iff_lt_or_eq.mp (rat_add_nonneg hc0 hd)).resolve_right (Ne.symm hne)
        have hinv_nn : 0 ≤ (c + d)⁻¹ := Rat.le_of_lt (Rat.inv_pos.mpr hpos)
        have ht0 : 0 ≤ c * (c + d)⁻¹ := rat_mul_nonneg hc0 hinv_nn
        have ht1 : c * (c + d)⁻¹ ≤ 1 := by
          have hc_le : c ≤ c + d := by
            have := (Rat.add_le_add_left (c := c)).mpr hd
            rwa [Rat.add_zero] at this
          have hm := Rat.mul_le_mul_of_nonneg_right hc_le hinv_nn
          rwa [Rat.mul_inv_cancel (c + d) hne] at hm
        have h1mt : 1 - c * (c + d)⁻¹ = d * (c + d)⁻¹ := by
          have h1 : (c + d) * (c + d)⁻¹ = 1 := Rat.mul_inv_cancel (c + d) hne
          rw [← h1, Rat.add_mul, Rat.sub_eq_add_neg]
          have hrearr : c * (c + d)⁻¹ + d * (c + d)⁻¹ + -(c * (c + d)⁻¹) =
              d * (c + d)⁻¹ + (c * (c + d)⁻¹ + -(c * (c + d)⁻¹)) := by ac_rfl
          rw [hrearr, Rat.add_neg_cancel, Rat.add_zero]
        have hcv := hK.2.1 (fun j => c⁻¹ * u j) e (hku hcz) hke (c * (c + d)⁻¹) ht0 ht1
        have heq : (fun j => c * (c + d)⁻¹ * (c⁻¹ * u j) + (1 - c * (c + d)⁻¹) * e j) =
            (fun j => (c + d)⁻¹ * (u j + d * e j)) := by
          funext j
          rw [h1mt, Rat.mul_add]
          have hleft : c * (c + d)⁻¹ * (c⁻¹ * u j) = (c + d)⁻¹ * u j := by
            calc c * (c + d)⁻¹ * (c⁻¹ * u j)
                = (c * c⁻¹) * ((c + d)⁻¹ * u j) := by ac_rfl
              _ = 1 * ((c + d)⁻¹ * u j) := by rw [Rat.mul_inv_cancel c hcz]
              _ = (c + d)⁻¹ * u j := Rat.one_mul _
          have hright : d * (c + d)⁻¹ * e j = (c + d)⁻¹ * (d * e j) := by ac_rfl
          rw [hleft, hright]
        rwa [heq] at hcv
  have sA : (lam = 0 → ∀ _ : Fin 7, lam * r0 = 0) ∧ (∀ _ : Fin 7, 0 ≤ lam * r0) ∧
      (lam ≠ 0 → K (fun _ => lam⁻¹ * (lam * r0))) := by
    refine ⟨fun h _ => by rw [h, Rat.zero_mul], fun _ => rat_mul_nonneg hlam hr0, fun hne => ?_⟩
    have heq : (fun _ : Fin 7 => lam⁻¹ * (lam * r0)) = (fun _ => r0) := by
      funext _; rw [← Rat.mul_assoc, Rat.inv_mul_cancel lam hne, Rat.one_mul]
    rwa [heq]
  have s0 := hbuild lam (fun _ => lam * r0) hlam sA.1 sA.2.1 sA.2.2
    (mu 0) (edgeInd 0) (hmu 0) (edgeInd_nonneg 0) (hEdge 0)
  have s1 := hbuild (lam + mu 0) _ (rat_add_nonneg hlam (hmu 0)) s0.1 s0.2.1 s0.2.2
    (mu 1) (edgeInd 1) (hmu 1) (edgeInd_nonneg 1) (hEdge 1)
  have s2 := hbuild _ _ (rat_add_nonneg (rat_add_nonneg hlam (hmu 0)) (hmu 1)) s1.1 s1.2.1 s1.2.2
    (mu 2) (edgeInd 2) (hmu 2) (edgeInd_nonneg 2) (hEdge 2)
  have s3 := hbuild _ _ (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg hlam (hmu 0)) (hmu 1)) (hmu 2)) s2.1 s2.2.1 s2.2.2
    (mu 3) (edgeInd 3) (hmu 3) (edgeInd_nonneg 3) (hEdge 3)
  have s4 := hbuild _ _ (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg hlam (hmu 0)) (hmu 1)) (hmu 2)) (hmu 3)) s3.1 s3.2.1 s3.2.2
    (mu 4) (edgeInd 4) (hmu 4) (edgeInd_nonneg 4) (hEdge 4)
  have s5 := hbuild _ _ (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg hlam (hmu 0)) (hmu 1)) (hmu 2)) (hmu 3)) (hmu 4)) s4.1 s4.2.1 s4.2.2
    (mu 5) (edgeInd 5) (hmu 5) (edgeInd_nonneg 5) (hEdge 5)
  have s6 := hbuild _ _ (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg (rat_add_nonneg hlam (hmu 0)) (hmu 1)) (hmu 2)) (hmu 3)) (hmu 4)) (hmu 5)) s5.1 s5.2.1 s5.2.2
    (mu 6) (edgeInd 6) (hmu 6) (edgeInd_nonneg 6) (hEdge 6)
  let cTot : Rat := ((((((lam + mu 0) + mu 1) + mu 2) + mu 3) + mu 4) + mu 5) + mu 6
  have hcTot_eq : cTot = lam + sum7 mu := by unfold cTot sum7; ac_rfl
  have hcTot_nn : 0 ≤ cTot := by rw [hcTot_eq]; exact rat_add_nonneg hlam hsum_nn
  have hcTot_le : cTot ≤ 1 := by rw [hcTot_eq]; exact hconv
  have hw_eq : weightOf (lam * r0) mu =
      fun j => (((((((lam * r0 + mu 0 * edgeInd 0 j) + mu 1 * edgeInd 1 j) +
        mu 2 * edgeInd 2 j) + mu 3 * edgeInd 3 j) + mu 4 * edgeInd 4 j) +
        mu 5 * edgeInd 5 j) + mu 6 * edgeInd 6 j) := by
    funext j
    rw [weightOf_eq_lincomb, Rat.mul_one]
    unfold sum7
    ac_rfl
  rw [hw_eq]
  by_cases htz : cTot = 0
  · have hzero : (fun j => (((((((lam * r0 + mu 0 * edgeInd 0 j) + mu 1 * edgeInd 1 j) +
        mu 2 * edgeInd 2 j) + mu 3 * edgeInd 3 j) + mu 4 * edgeInd 4 j) +
        mu 5 * edgeInd 5 j) + mu 6 * edgeInd 6 j)) = (fun _ => 0) :=
      funext (s6.1 htz)
    rw [hzero]
    exact hK.1
  · have hkn := s6.2.2 htz
    have hsc := hscale _ hkn cTot hcTot_nn hcTot_le
    have heq : (fun j => cTot * (cTot⁻¹ * (((((((lam * r0 + mu 0 * edgeInd 0 j) + mu 1 * edgeInd 1 j) +
        mu 2 * edgeInd 2 j) + mu 3 * edgeInd 3 j) + mu 4 * edgeInd 4 j) +
        mu 5 * edgeInd 5 j) + mu 6 * edgeInd 6 j))) =
        (fun j => (((((((lam * r0 + mu 0 * edgeInd 0 j) + mu 1 * edgeInd 1 j) +
        mu 2 * edgeInd 2 j) + mu 3 * edgeInd 3 j) + mu 4 * edgeInd 4 j) +
        mu 5 * edgeInd 5 j) + mu 6 * edgeInd 6 j)) := by
      funext j
      rw [← Rat.mul_assoc, Rat.mul_inv_cancel cTot htz, Rat.one_mul]
    rwa [heq] at hsc

/-- **Self-Power Survival of the Minimal Pyramid `K(r_0)`:**
For any `d`-fold Kronecker-closed body family whose `C_7` slice is anti-blocking and
contains `r_0 • 1_7` and all 7 edge vectors `e_i + e_{i+1}`, every `d`-tuple of vectors
in the pyramid `K(r_0)` has its tensor product `b^{(1)} ⊗ ... ⊗ b^{(d)}` inside `C_d`. -/
theorem pyramid_tensor_survival
    {K : (Fin 7 → Rat) → Prop} (hK : IsAntiBlocking7 K)
    {r0 : Rat} (hr0 : 0 ≤ r0)
    (hApex : K (fun _ => r0)) (hEdge : ∀ i : Fin 7, K (edgeInd i))
    {d : Nat} (C_pow : (Fin d → Fin 7 → Rat) → Prop)
    (hKronecker : ∀ bs : Fin d → Fin 7 → Rat, (∀ t : Fin d, K (bs t)) → C_pow bs)
    (lam : Fin d → Rat) (mu : Fin d → Fin 7 → Rat)
    (hlam : ∀ t, 0 ≤ lam t) (hmu : ∀ t i, 0 ≤ mu t i)
    (hconv : ∀ t, lam t + sum7 (mu t) ≤ 1) :
    C_pow (fun t => weightOf (lam t * r0) (mu t)) :=
  hKronecker _ (fun t => pyramid_in_antiBlocking hK hr0 hApex hEdge (lam t) (mu t)
    (hlam t) (hmu t) (hconv t))

end ShannonC7.PyramidCap

/-! ## Kernel Axiom Audit -/
#print axioms ShannonC7.PyramidCap.indep_card_le_three
#print axioms ShannonC7.PyramidCap.indep_subset_indep3
#print axioms ShannonC7.PyramidCap.alphaW_spec
#print axioms ShannonC7.PyramidCap.indepWeight_pyramid_le
#print axioms ShannonC7.PyramidCap.alphaW_pyramid_le
#print axioms ShannonC7.PyramidCap.alphaW_pyramid_le_of_dom
#print axioms ShannonC7.PyramidCap.alphaW_pyramid_eq
#print axioms ShannonC7.PyramidCap.alphaW_pyramid_eq_of_min_zero
#print axioms ShannonC7.PyramidCap.weightOf_canon_eq
#print axioms ShannonC7.PyramidCap.canonA_eq
#print axioms ShannonC7.PyramidCap.pyramid_bound_eq_alphaW
#print axioms ShannonC7.PyramidCap.pyramid_decomp_unique
#print axioms ShannonC7.PyramidCap.pyramid_cap_exists_of_sum_ge_two
#print axioms ShannonC7.PyramidCap.pyramid_cap_base_eq_clique
#print axioms ShannonC7.PyramidCap.phi_pyramid_subadd
#print axioms ShannonC7.PyramidCap.alpha_le_phi_pyramid
#print axioms ShannonC7.PyramidCap.pyramid_corner_valid
#print axioms ShannonC7.PyramidCap.pyramid_sum_le
#print axioms ShannonC7.PyramidCap.alphaFunctional
#print axioms ShannonC7.PyramidCap.pyramid_in_antiBlocking
#print axioms ShannonC7.PyramidCap.pyramid_tensor_survival

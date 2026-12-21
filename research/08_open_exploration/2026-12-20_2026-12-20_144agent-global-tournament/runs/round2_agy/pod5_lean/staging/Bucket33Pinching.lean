/-
  Bucket33Pinching.lean
  Pure Init-only Lean 4.32.2 formalization (zero Mathlib, zero sorry, zero admit,
  zero native_decide).

  Round 2 AGY Tournament — Pod 5 (pod5_lean), Worker r2_p5_w16
  Bucket 33: Sign-flip pinching α(I_n) ≤ α(A)

  Main Results:
    1. Exact sign-vector orthogonality over all σ ∈ {±1}^n (length 2^n, nodup, exhaustive):
         ∑_{σ ∈ {±1}^n} σ_i σ_j = 2^n · δ_{i,j}   (both Int and Rat).
    2. Diagonal sign matrices D_σ are symmetric involutions (D_σ^T = D_σ, D_σ² = I_n),
       and conjugation acts entrywise as (D_σ A D_σ)_{i,j} = σ_i A_{i,j} σ_j.
    3. Exact pinching identities over Int and Rat:
         ∑_{σ ∈ {±1}^n} D_σ A D_σ = 2^n · diag(A)  (over Int and Rat),
         P(A) := (1/2^n) ∑_{σ ∈ {±1}^n} D_σ A D_σ = diag(A)  (over Rat).
       In particular, for every diagonal-1 matrix A (∀ i, A_{i,i} = 1):
         ∑_{σ ∈ {±1}^n} D_σ A D_σ = 2^n · I_n  and  P(A) = I_n.
    4. Operator properties of P: idempotence, linearity (add, scale), trace preservation,
       symmetry preservation, Frobenius self-adjointness, and Int→Rat compatibility.
    5. Abstract pinching contraction and norm-locking theorems:
       For every subadditive, positively homogeneous, D_σ-invariant functional α
       (in particular every D_σ-invariant seminorm/norm, and every left-right
       (D_σ, D_τ)-invariant seminorm/norm):
         α(diag(A)) ≤ α(A),   and for diagonal-1 A:   α(I_n) ≤ α(A).
       Whenever α(I_n) ≥ n (or α dominates trace, or α(I_n) ≥ Tr(I_n·I_n)),
       every diagonal-1 matrix A satisfies α(A) ≥ n.
       Analogous Int-valued theorem: id_le_of_diagOne_int.
    6. Graph-fitting (Bucket 33 Haemers) lock:
       For any simple graph G on n vertices and any fitting matrix A (diag 1, 0 on non-edges):
         α(I_n) ≤ α(A),  and α(A) ≥ n when α(I_n) ≥ n.
       Explicit corollaries for C_5 (≥ 5) and C_7 (≥ 7).
    7. Concrete unconditional instantiations over Rat:
       - Entrywise ℓ_1 norm: entryL1_idMat = n, entryL1_ge_n_of_diagOne.
       - Operator ℓ_∞ → ℓ_1 norm: infToOne_idMat = n, infToOne_ge_n_of_diagOne.
    8. Small concrete kernel-reduced sanity check (n = 3) + C_7 witness corollary.
-/

namespace Bucket33Pinching

/-! ## 1. Basic `Rat` Helpers and Finite Sums over `List` and `Fin n` -/

section RatHelpers

theorem rat_add_le_add {a b c d : Rat} (h1 : a ≤ b) (h2 : c ≤ d) : a + c ≤ b + d := by
  have h1' : a + c ≤ b + c := (Rat.add_le_add_right).mpr h1
  have h2' : b + c ≤ b + d := (Rat.add_le_add_left).mpr h2
  exact Rat.le_trans h1' h2'

theorem rat_mul_le_mul_of_nonneg_right {a b c : Rat} (h : a ≤ b) (hc : 0 ≤ c) :
    a * c ≤ b * c := by
  rw [Rat.mul_comm a c, Rat.mul_comm b c]
  exact Rat.mul_le_mul_of_nonneg_left h hc

theorem rat_mul_nonneg {a b : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a * b := by
  have h := Rat.mul_le_mul_of_nonneg_left hb ha
  rw [Rat.mul_zero] at h
  exact h

theorem rat_le_of_mul_le_mul_left {a b c : Rat} (hc : 0 < c) (h : c * a ≤ c * b) :
    a ≤ b := by
  have hne : c ≠ 0 := fun heq => by
    rw [heq] at hc
    exact absurd hc (by decide)
  have hinv_pos : 0 < c⁻¹ := (Rat.inv_pos).mpr hc
  have hinv_nn : 0 ≤ c⁻¹ := Rat.le_of_lt hinv_pos
  have h' := Rat.mul_le_mul_of_nonneg_left h hinv_nn
  rw [← Rat.mul_assoc, ← Rat.mul_assoc, Rat.mul_comm c⁻¹ c, Rat.mul_inv_cancel c hne,
      Rat.one_mul, Rat.one_mul] at h'
  exact h'

theorem rat_lt_of_lt_of_le {a b c : Rat} (h1 : a < b) (h2 : b ≤ c) : a < c := by
  have hab : a ≤ b := Rat.le_of_lt h1
  have hac : a ≤ c := Rat.le_trans hab h2
  refine Rat.lt_iff_le_and_ne.mpr ⟨hac, fun heq => ?_⟩
  subst heq
  have : a = b := Rat.le_antisymm hab h2
  exact (Rat.lt_iff_le_and_ne.mp h1).2 this

theorem rat_natCast_add (a b : Nat) : ((a + b : Nat) : Rat) = (a : Rat) + (b : Rat) :=
  Rat.natCast_add a b

theorem rat_natCast_mul (a b : Nat) : ((a * b : Nat) : Rat) = (a : Rat) * (b : Rat) :=
  Rat.natCast_mul a b

theorem rat_natCast_nonneg (a : Nat) : (0 : Rat) ≤ (a : Rat) := by
  induction a with
  | zero => exact Rat.le_refl
  | succ k ih =>
    rw [rat_natCast_add]
    have h1 : (0 : Rat) ≤ ((1 : Nat) : Rat) := by decide
    have := rat_add_le_add ih h1
    rw [Rat.add_zero] at this
    exact this

theorem rat_natCast_pos {a : Nat} (ha : 0 < a) : (0 : Rat) < (a : Rat) := by
  cases a with
  | zero => cases ha
  | succ k =>
    have hk : (0 : Rat) ≤ (k : Rat) := rat_natCast_nonneg k
    have h1 : (0 : Rat) < ((1 : Nat) : Rat) := by decide
    rw [rat_natCast_add]
    exact rat_lt_of_lt_of_le h1 (by
      have := (Rat.add_le_add_right (c := (1 : Rat))).mpr hk
      rw [Rat.zero_add] at this
      exact this)

theorem rat_pow2_pos (n : Nat) : (0 : Rat) < ((2 ^ n : Nat) : Rat) := by
  apply rat_natCast_pos
  induction n with
  | zero => decide
  | succ k ih =>
    change 0 < 2 ^ k * 2
    omega

theorem rat_pow2_nonneg (n : Nat) : (0 : Rat) ≤ ((2 ^ n : Nat) : Rat) :=
  Rat.le_of_lt (rat_pow2_pos n)

theorem rat_pow2_ne_zero (n : Nat) : ((2 ^ n : Nat) : Rat) ≠ 0 := by
  intro heq
  have hp := rat_pow2_pos n
  rw [heq] at hp
  exact absurd hp (by decide)

theorem rat_pow2_succ (n : Nat) :
    ((2 ^ (n + 1) : Nat) : Rat) = ((2 ^ n : Nat) : Rat) + ((2 ^ n : Nat) : Rat) := by
  have : 2 ^ (n + 1) = 2 ^ n + 2 ^ n := by
    rw [Nat.pow_succ]
    omega
  rw [this, rat_natCast_add]

theorem rat_intCast_pow2 (n : Nat) : (((2 : Int) ^ n : Int) : Rat) = ((2 ^ n : Nat) : Rat) := by
  induction n with
  | zero => decide
  | succ k ih =>
    have h1 : (2 : Int) ^ (k + 1) = (2 : Int) ^ k * 2 := by rw [Int.pow_succ]
    have h2 : (2 : Nat) ^ (k + 1) = (2 : Nat) ^ k * 2 := by rw [Nat.pow_succ]
    rw [h1, h2, Rat.intCast_mul, rat_natCast_mul, ih]
    rfl

theorem int_pow2_succ (n : Nat) : (2 : Int) ^ (n + 1) = (2 : Int) ^ n + (2 : Int) ^ n := by
  rw [Int.pow_succ]
  omega

theorem int_pow2_pos (n : Nat) : (0 : Int) < (2 : Int) ^ n := by
  induction n with
  | zero => decide
  | succ k ih =>
    rw [int_pow2_succ]
    omega

theorem int_natCast_pow2 (n : Nat) : ((2 ^ n : Nat) : Int) = (2 : Int) ^ n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    have h1 : 2 ^ (k + 1) = 2 ^ k * 2 := Nat.pow_succ 2 k
    rw [h1, Int.natCast_mul, ih, Int.pow_succ]
    rfl

theorem rat_neg_mul (a b : Rat) : (-a) * b = -(a * b) := by
  have h : (-a) * b + a * b = 0 := by
    rw [← Rat.add_mul, Rat.neg_add_cancel, Rat.zero_mul]
  calc (-a) * b
      = (-a) * b + 0 := (Rat.add_zero _).symm
    _ = (-a) * b + (a * b + -(a * b)) := by rw [Rat.add_neg_cancel]
    _ = ((-a) * b + a * b) + -(a * b) := (Rat.add_assoc _ _ _).symm
    _ = 0 + -(a * b) := by rw [h]
    _ = -(a * b) := Rat.zero_add _

theorem rat_mul_neg (a b : Rat) : a * (-b) = -(a * b) := by
  rw [Rat.mul_comm a (-b), rat_neg_mul, Rat.mul_comm]

theorem rat_neg_one_mul (a : Rat) : (-1 : Rat) * a = -a := by
  rw [rat_neg_mul, Rat.one_mul]

theorem rat_mul_neg_one (a : Rat) : a * (-1 : Rat) = -a := by
  rw [rat_mul_neg, Rat.mul_one]

theorem rat_abs_eq_if (x : Rat) : x.abs = if 0 ≤ x then x else -x := rfl

theorem rat_nonneg_neg_of_not_nonneg {x : Rat} (h : ¬ (0 ≤ x)) : 0 ≤ -x := by
  cases Rat.le_total (a := 0) (b := x) with
  | inl h0 => exact absurd h0 h
  | inr hx =>
    have := (Rat.add_le_add_right (c := -x)).mpr hx
    rw [Rat.add_neg_cancel, Rat.zero_add] at this
    exact this

theorem rat_le_abs (x : Rat) : x ≤ x.abs := by
  rw [rat_abs_eq_if]
  split
  · exact Rat.le_refl
  · rename_i h
    cases Rat.le_total (a := 0) (b := x) with
    | inl h0 => exact absurd h0 h
    | inr hx => exact Rat.le_trans hx (rat_nonneg_neg_of_not_nonneg h)

theorem rat_neg_le_abs (x : Rat) : -x ≤ x.abs := by
  rw [← Rat.abs_neg (x := x)]
  exact rat_le_abs (-x)

theorem rat_abs_le_of_bounds {x b : Rat} (h1 : x ≤ b) (h2 : -x ≤ b) : x.abs ≤ b := by
  rw [rat_abs_eq_if]
  split
  · exact h1
  · exact h2

theorem rat_abs_add_le (a b : Rat) : (a + b).abs ≤ a.abs + b.abs := by
  apply rat_abs_le_of_bounds
  · exact rat_add_le_add (rat_le_abs a) (rat_le_abs b)
  · have hneg : -(a + b) = (-a) + (-b) := by
      calc -(a + b)
          = (-1 : Rat) * (a + b) := (rat_neg_one_mul _).symm
        _ = (-1 : Rat) * a + (-1 : Rat) * b := Rat.mul_add _ _ _
        _ = (-a) + (-b) := by rw [rat_neg_one_mul, rat_neg_one_mul]
    rw [hneg]
    exact rat_add_le_add (rat_neg_le_abs a) (rat_neg_le_abs b)

theorem rat_abs_mul (a b : Rat) : (a * b).abs = a.abs * b.abs := by
  rw [rat_abs_eq_if a, rat_abs_eq_if b, rat_abs_eq_if (a * b)]
  by_cases ha : 0 ≤ a <;> by_cases hb : 0 ≤ b
  · rw [if_pos ha, if_pos hb, if_pos (rat_mul_nonneg ha hb)]
  · have hb' : 0 ≤ -b := rat_nonneg_neg_of_not_nonneg hb
    rw [if_pos ha, if_neg hb]
    by_cases hab : 0 ≤ a * b
    · rw [if_pos hab]
      have h1 : 0 ≤ a * (-b) := rat_mul_nonneg ha hb'
      rw [rat_mul_neg] at h1
      have h2 : a * b ≤ 0 := by
        have := (Rat.add_le_add_right (c := a * b)).mpr h1
        rw [Rat.neg_add_cancel, Rat.zero_add] at this
        exact this
      have h0 : a * b = 0 := Rat.le_antisymm h2 hab
      rw [h0, rat_mul_neg, h0]
      decide
    · rw [if_neg hab, rat_mul_neg]
  · have ha' : 0 ≤ -a := rat_nonneg_neg_of_not_nonneg ha
    rw [if_neg ha, if_pos hb]
    by_cases hab : 0 ≤ a * b
    · rw [if_pos hab]
      have h1 : 0 ≤ (-a) * b := rat_mul_nonneg ha' hb
      rw [rat_neg_mul] at h1
      have h2 : a * b ≤ 0 := by
        have := (Rat.add_le_add_right (c := a * b)).mpr h1
        rw [Rat.neg_add_cancel, Rat.zero_add] at this
        exact this
      have h0 : a * b = 0 := Rat.le_antisymm h2 hab
      rw [h0, rat_neg_mul, h0]
      decide
    · rw [if_neg hab, rat_neg_mul]
  · have ha' : 0 ≤ -a := rat_nonneg_neg_of_not_nonneg ha
    have hb' : 0 ≤ -b := rat_nonneg_neg_of_not_nonneg hb
    have hnegneg : (-a) * (-b) = a * b := by
      rw [rat_neg_mul, rat_mul_neg, Rat.neg_neg]
    have hab : 0 ≤ a * b := by
      rw [← hnegneg]
      exact rat_mul_nonneg ha' hb'
    rw [if_neg ha, if_neg hb, if_pos hab, hnegneg]

theorem rat_abs_of_nonneg {x : Rat} (h : 0 ≤ x) : x.abs = x := by
  rw [rat_abs_eq_if, if_pos h]

theorem rat_abs_zero : (0 : Rat).abs = 0 := by decide
theorem rat_abs_one : (1 : Rat).abs = 1 := by decide
theorem rat_abs_neg_one : (-1 : Rat).abs = 1 := by decide

theorem rat_max_le_left (a b : Rat) : a ≤ if a ≤ b then b else a := by
  split
  · assumption
  · exact Rat.le_refl

theorem rat_max_le_right (a b : Rat) : b ≤ if a ≤ b then b else a := by
  split
  · exact Rat.le_refl
  · rename_i h
    cases Rat.le_total (a := a) (b := b) with
    | inl h' => exact absurd h' h
    | inr h' => exact h'

theorem rat_max_le_of_le {a b c : Rat} (ha : a ≤ c) (hb : b ≤ c) :
    (if a ≤ b then b else a) ≤ c := by
  split <;> assumption

theorem rat_max_mul_nonneg (a b c : Rat) (hc : 0 ≤ c) :
    c * (if a ≤ b then b else a) = if c * a ≤ c * b then c * b else c * a := by
  by_cases h : a ≤ b
  · rw [if_pos h, if_pos (Rat.mul_le_mul_of_nonneg_left h hc)]
  · rw [if_neg h]
    by_cases hc0 : c = 0
    · subst hc0
      simp [Rat.zero_mul]
    · have hpos : 0 < c := by
        cases Rat.le_total (a := c) (b := 0) with
        | inl hle => exact absurd (Rat.le_antisymm hle hc) hc0
        | inr _ => exact Rat.lt_iff_le_and_ne.mpr ⟨hc, Ne.symm hc0⟩
      have hnot : ¬ (c * a ≤ c * b) := fun hmul =>
        h (rat_le_of_mul_le_mul_left hpos hmul)
      rw [if_neg hnot]

end RatHelpers

section FiniteSums

def sumListInt : List Int → Int
  | [] => 0
  | x :: xs => x + sumListInt xs

def sumListRat : List Rat → Rat
  | [] => 0
  | x :: xs => x + sumListRat xs

def maxListRat : List Rat → Rat
  | [] => 0
  | x :: xs => if x ≤ maxListRat xs then maxListRat xs else x

@[simp] theorem sumListInt_nil : sumListInt [] = 0 := rfl
@[simp] theorem sumListInt_cons (x : Int) (xs : List Int) :
    sumListInt (x :: xs) = x + sumListInt xs := rfl

theorem sumListInt_append (xs ys : List Int) :
    sumListInt (xs ++ ys) = sumListInt xs + sumListInt ys := by
  induction xs with
  | nil => simp [sumListInt]
  | cons x xs ih =>
    simp [sumListInt, ih, Int.add_assoc]

theorem sumListInt_map_zero {α : Type} (xs : List α) :
    sumListInt (xs.map (fun _ => (0 : Int))) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ih]

theorem sumListInt_map_const {α : Type} (xs : List α) (c : Int) :
    sumListInt (xs.map (fun _ => c)) = (xs.length : Int) * c := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, sumListInt_cons, ih, List.length_cons]
    have h1 : ((xs.length + 1 : Nat) : Int) = (xs.length : Int) + 1 := Int.natCast_add _ _
    rw [h1, Int.add_mul, Int.one_mul, Int.add_comm]

theorem sumListInt_map_add {α : Type} (xs : List α) (f g : α → Int) :
    sumListInt (xs.map (fun x => f x + g x)) =
      sumListInt (xs.map f) + sumListInt (xs.map g) := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, sumListInt_cons, ih]
    omega

theorem sumListInt_map_mul_left {α : Type} (xs : List α) (c : Int) (f : α → Int) :
    sumListInt (xs.map (fun x => c * f x)) = c * sumListInt (xs.map f) := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, sumListInt_cons, ih, Int.mul_add]

theorem sumListInt_map_mul_right {α : Type} (xs : List α) (f : α → Int) (c : Int) :
    sumListInt (xs.map (fun x => f x * c)) = sumListInt (xs.map f) * c := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, sumListInt_cons, ih, Int.add_mul]

theorem sumListInt_map_ext {α : Type} (xs : List α) {f g : α → Int}
    (h : ∀ x ∈ xs, f x = g x) :
    sumListInt (xs.map f) = sumListInt (xs.map g) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, sumListInt_cons]
    rw [h x (by simp), ih (fun y hy => h y (by simp [hy]))]

theorem sumListInt_map_le {α : Type} (xs : List α) {f g : α → Int}
    (h : ∀ x ∈ xs, f x ≤ g x) :
    sumListInt (xs.map f) ≤ sumListInt (xs.map g) := by
  induction xs with
  | nil => exact Int.le_refl _
  | cons x xs ih =>
    simp only [List.map_cons, sumListInt_cons]
    have hx := h x (by simp)
    have hxs := ih (fun y hy => h y (by simp [hy]))
    omega

theorem sumListInt_map_swap {α β : Type} (xs : List α) (ys : List β) (f : α → β → Int) :
    sumListInt (xs.map (fun x => sumListInt (ys.map (fun y => f x y)))) =
      sumListInt (ys.map (fun y => sumListInt (xs.map (fun x => f x y)))) := by
  induction xs with
  | nil =>
    simp only [List.map_nil, sumListInt_nil]
    exact (sumListInt_map_zero ys).symm
  | cons x xs ih =>
    simp only [List.map_cons, sumListInt_cons, ih]
    rw [← sumListInt_map_add]

@[simp] theorem sumListRat_nil : sumListRat [] = 0 := rfl
@[simp] theorem sumListRat_cons (x : Rat) (xs : List Rat) :
    sumListRat (x :: xs) = x + sumListRat xs := rfl

theorem sumListRat_append (xs ys : List Rat) :
    sumListRat (xs ++ ys) = sumListRat xs + sumListRat ys := by
  induction xs with
  | nil => simp [sumListRat, Rat.zero_add]
  | cons x xs ih =>
    simp only [List.cons_append, sumListRat_cons, ih, Rat.add_assoc]

theorem sumListRat_map_zero {α : Type} (xs : List α) :
    sumListRat (xs.map (fun _ => (0 : Rat))) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ih, Rat.zero_add]

theorem sumListRat_map_const {α : Type} (xs : List α) (c : Rat) :
    sumListRat (xs.map (fun _ => c)) = (xs.length : Rat) * c := by
  induction xs with
  | nil => simp [Rat.zero_mul]
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons, ih, List.length_cons]
    rw [rat_natCast_add, Rat.add_mul]
    have h1 : ((1 : Nat) : Rat) = 1 := by decide
    rw [h1, Rat.one_mul, Rat.add_comm]

theorem sumListRat_map_add {α : Type} (xs : List α) (f g : α → Rat) :
    sumListRat (xs.map (fun x => f x + g x)) =
      sumListRat (xs.map f) + sumListRat (xs.map g) := by
  induction xs with
  | nil => simp [Rat.zero_add]
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons, ih]
    calc (f x + g x) + (sumListRat (xs.map f) + sumListRat (xs.map g))
        = f x + (g x + (sumListRat (xs.map f) + sumListRat (xs.map g))) := Rat.add_assoc _ _ _
      _ = f x + ((g x + sumListRat (xs.map f)) + sumListRat (xs.map g)) := by rw [Rat.add_assoc]
      _ = f x + ((sumListRat (xs.map f) + g x) + sumListRat (xs.map g)) := by
            rw [Rat.add_comm (g x) (sumListRat (xs.map f))]
      _ = f x + (sumListRat (xs.map f) + (g x + sumListRat (xs.map g))) := by rw [Rat.add_assoc]
      _ = (f x + sumListRat (xs.map f)) + (g x + sumListRat (xs.map g)) := (Rat.add_assoc _ _ _).symm

theorem sumListRat_map_mul_left {α : Type} (xs : List α) (c : Rat) (f : α → Rat) :
    sumListRat (xs.map (fun x => c * f x)) = c * sumListRat (xs.map f) := by
  induction xs with
  | nil => simp [Rat.mul_zero]
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons, ih, Rat.mul_add]

theorem sumListRat_map_mul_right {α : Type} (xs : List α) (f : α → Rat) (c : Rat) :
    sumListRat (xs.map (fun x => f x * c)) = sumListRat (xs.map f) * c := by
  induction xs with
  | nil => simp [Rat.zero_mul]
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons, ih, Rat.add_mul]

theorem sumListRat_map_ext {α : Type} (xs : List α) {f g : α → Rat}
    (h : ∀ x ∈ xs, f x = g x) :
    sumListRat (xs.map f) = sumListRat (xs.map g) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons]
    rw [h x (by simp), ih (fun y hy => h y (by simp [hy]))]

theorem sumListRat_map_le {α : Type} (xs : List α) {f g : α → Rat}
    (h : ∀ x ∈ xs, f x ≤ g x) :
    sumListRat (xs.map f) ≤ sumListRat (xs.map g) := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons]
    exact rat_add_le_add (h x (by simp)) (ih (fun y hy => h y (by simp [hy])))

theorem sumListRat_map_swap {α β : Type} (xs : List α) (ys : List β) (f : α → β → Rat) :
    sumListRat (xs.map (fun x => sumListRat (ys.map (fun y => f x y)))) =
      sumListRat (ys.map (fun y => sumListRat (xs.map (fun x => f x y)))) := by
  induction xs with
  | nil =>
    simp only [List.map_nil, sumListRat_nil]
    exact (sumListRat_map_zero ys).symm
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons, ih]
    rw [← sumListRat_map_add]

theorem sumListRat_abs_le {α : Type} (xs : List α) (f : α → Rat) :
    (sumListRat (xs.map f)).abs ≤ sumListRat (xs.map (fun x => (f x).abs)) := by
  induction xs with
  | nil =>
    simp only [List.map_nil, sumListRat_nil, rat_abs_zero]
    exact Rat.le_refl
  | cons x xs ih =>
    simp only [List.map_cons, sumListRat_cons]
    exact Rat.le_trans (rat_abs_add_le _ _) (rat_add_le_add Rat.le_refl ih)

theorem maxListRat_nonneg {xs : List Rat} (h : ∀ x ∈ xs, 0 ≤ x) : 0 ≤ maxListRat xs := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons x xs ih =>
    simp only [maxListRat]
    exact Rat.le_trans (h x (by simp)) (rat_max_le_left _ _)

theorem le_maxListRat_of_mem {x : Rat} {xs : List Rat} (hm : x ∈ xs) :
    x ≤ maxListRat xs := by
  induction xs with
  | nil => cases hm
  | cons y ys ih =>
    simp only [maxListRat]
    rcases List.mem_cons.mp hm with rfl | hmem
    · exact rat_max_le_left _ _
    · exact Rat.le_trans (ih hmem) (rat_max_le_right _ _)

theorem maxListRat_le_of_forall {xs : List Rat} {b : Rat} (hb0 : 0 ≤ b)
    (h : ∀ x ∈ xs, x ≤ b) : maxListRat xs ≤ b := by
  induction xs with
  | nil => exact hb0
  | cons x xs ih =>
    simp only [maxListRat]
    exact rat_max_le_of_le (h x (by simp)) (ih (fun y hy => h y (by simp [hy])))

theorem maxListRat_map_scale {α : Type} (xs : List α) (c : Rat) (hc : 0 ≤ c) (f : α → Rat) :
    maxListRat (xs.map (fun x => c * f x)) = c * maxListRat (xs.map f) := by
  induction xs with
  | nil => simp [maxListRat, Rat.mul_zero]
  | cons x xs ih =>
    simp only [List.map_cons, maxListRat, ih]
    exact (rat_max_mul_nonneg (f x) (maxListRat (xs.map f)) c hc).symm

theorem maxListRat_map_le_map {α : Type} (xs : List α) {f g : α → Rat}
    (h : ∀ x ∈ xs, f x ≤ g x) (hnn : ∀ x ∈ xs, 0 ≤ g x) :
    maxListRat (xs.map f) ≤ maxListRat (xs.map g) := by
  apply maxListRat_le_of_forall
  · exact maxListRat_nonneg (fun y hy => by
      rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩
      exact hnn x hx)
  · intro y hy
    rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩
    exact Rat.le_trans (h x hx) (le_maxListRat_of_mem (List.mem_map.mpr ⟨x, hx, rfl⟩))

theorem maxListRat_map_add_le {α : Type} (xs : List α) (f g : α → Rat)
    (hf : ∀ x ∈ xs, 0 ≤ f x) (hg : ∀ x ∈ xs, 0 ≤ g x) :
    maxListRat (xs.map (fun x => f x + g x)) ≤
      maxListRat (xs.map f) + maxListRat (xs.map g) := by
  have hfn : 0 ≤ maxListRat (xs.map f) := maxListRat_nonneg (fun y hy => by
    rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩; exact hf x hx)
  have hgn : 0 ≤ maxListRat (xs.map g) := maxListRat_nonneg (fun y hy => by
    rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩; exact hg x hx)
  have hfgn : 0 ≤ maxListRat (xs.map f) + maxListRat (xs.map g) := by
    have := rat_add_le_add hfn hgn
    rw [Rat.add_zero] at this
    exact this
  apply maxListRat_le_of_forall hfgn
  intro y hy
  rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩
  exact rat_add_le_add
    (le_maxListRat_of_mem (List.mem_map.mpr ⟨x, hx, rfl⟩))
    (le_maxListRat_of_mem (List.mem_map.mpr ⟨x, hx, rfl⟩))

/-- Canonical list of all elements of `Fin n`. -/
def finList : (n : Nat) → List (Fin n)
  | 0 => []
  | n + 1 => ⟨0, Nat.zero_lt_succ n⟩ :: (finList n).map Fin.succ

theorem finList_length (n : Nat) : (finList n).length = n := by
  induction n with
  | zero => rfl
  | succ k ih => simp [finList, ih]

theorem finList_mem (n : Nat) (i : Fin n) : i ∈ finList n := by
  induction n with
  | zero => exact i.elim0
  | succ k ih =>
    cases i using Fin.cases with
    | zero => exact List.mem_cons_self
    | succ j =>
      exact List.mem_cons_of_mem _ (List.mem_map.mpr ⟨j, ih j, rfl⟩)

def sumFinInt (n : Nat) (f : Fin n → Int) : Int :=
  sumListInt ((finList n).map f)

def sumFinRat (n : Nat) (f : Fin n → Rat) : Rat :=
  sumListRat ((finList n).map f)

theorem sumFinInt_map_ext (n : Nat) {f g : Fin n → Int} (h : ∀ i, f i = g i) :
    sumFinInt n f = sumFinInt n g :=
  sumListInt_map_ext _ (fun i _ => h i)

theorem sumFinRat_map_ext (n : Nat) {f g : Fin n → Rat} (h : ∀ i, f i = g i) :
    sumFinRat n f = sumFinRat n g :=
  sumListRat_map_ext _ (fun i _ => h i)

theorem sumFinRat_const (n : Nat) (c : Rat) :
    sumFinRat n (fun _ => c) = (n : Rat) * c := by
  unfold sumFinRat
  rw [sumListRat_map_const, finList_length]

theorem sumFinInt_const (n : Nat) (c : Int) :
    sumFinInt n (fun _ => c) = (n : Int) * c := by
  unfold sumFinInt
  rw [sumListInt_map_const, finList_length]

theorem sumFinInt_ite_eq (n : Nat) (i : Fin n) (c : Int) :
    sumFinInt n (fun k => if k = i then c else 0) = c := by
  unfold sumFinInt
  induction n with
  | zero => exact i.elim0
  | succ k ih =>
    cases i using Fin.cases with
    | zero =>
      simp only [finList, List.map_cons, sumListInt_cons, List.map_map]
      have hzero : sumListInt ((finList k).map (fun j => if Fin.succ j = (0 : Fin (k + 1)) then c else 0)) = 0 := by
        rw [sumListInt_map_ext _ (g := fun _ => 0)]
        · exact sumListInt_map_zero _
        · intro j _
          exact if_neg (Fin.succ_ne_zero j)
      change c + sumListInt ((finList k).map (fun j => if Fin.succ j = (0 : Fin (k + 1)) then c else 0)) = c
      rw [hzero, Int.add_zero]
    | succ i' =>
      simp only [finList, List.map_cons, sumListInt_cons, List.map_map]
      have hhead : (if (0 : Fin (k + 1)) = Fin.succ i' then c else 0) = 0 :=
        if_neg (Ne.symm (Fin.succ_ne_zero i'))
      change (if (0 : Fin (k + 1)) = Fin.succ i' then c else 0) +
             sumListInt ((finList k).map (fun j => if Fin.succ j = Fin.succ i' then c else 0)) = c
      rw [hhead, Int.zero_add]
      rw [sumListInt_map_ext _ (g := fun j => if j = i' then c else 0)]
      · exact ih i'
      · intro j _
        by_cases hj : j = i'
        · subst hj; simp
        · simp [hj, Fin.succ_inj]

theorem sumFinRat_ite_eq (n : Nat) (i : Fin n) (c : Rat) :
    sumFinRat n (fun k => if k = i then c else 0) = c := by
  unfold sumFinRat
  induction n with
  | zero => exact i.elim0
  | succ k ih =>
    cases i using Fin.cases with
    | zero =>
      simp only [finList, List.map_cons, sumListRat_cons, List.map_map]
      have hzero : sumListRat ((finList k).map (fun j => if Fin.succ j = (0 : Fin (k + 1)) then c else 0)) = 0 := by
        rw [sumListRat_map_ext _ (g := fun _ => 0)]
        · exact sumListRat_map_zero _
        · intro j _
          exact if_neg (Fin.succ_ne_zero j)
      change c + sumListRat ((finList k).map (fun j => if Fin.succ j = (0 : Fin (k + 1)) then c else 0)) = c
      rw [hzero, Rat.add_zero]
    | succ i' =>
      simp only [finList, List.map_cons, sumListRat_cons, List.map_map]
      have hhead : (if (0 : Fin (k + 1)) = Fin.succ i' then c else 0) = 0 :=
        if_neg (Ne.symm (Fin.succ_ne_zero i'))
      change (if (0 : Fin (k + 1)) = Fin.succ i' then c else 0) +
             sumListRat ((finList k).map (fun j => if Fin.succ j = Fin.succ i' then c else 0)) = c
      rw [hhead, Rat.zero_add]
      rw [sumListRat_map_ext _ (g := fun j => if j = i' then c else 0)]
      · exact ih i'
      · intro j _
        by_cases hj : j = i'
        · subst hj; simp
        · simp [hj, Fin.succ_inj]

theorem sumFinInt_ite_eq_right (n : Nat) (i : Fin n) (c : Int) :
    sumFinInt n (fun k => if i = k then c else 0) = c := by
  have heq : (fun k => if i = k then c else 0) = (fun k => if k = i then c else 0) := by
    funext k
    by_cases h : k = i
    · subst h; simp
    · simp [h, Ne.symm h]
  rw [heq]
  exact sumFinInt_ite_eq n i c

theorem sumFinRat_ite_eq_right (n : Nat) (i : Fin n) (c : Rat) :
    sumFinRat n (fun k => if i = k then c else 0) = c := by
  have heq : (fun k => if i = k then c else 0) = (fun k => if k = i then c else 0) := by
    funext k
    by_cases h : k = i
    · subst h; simp
    · simp [h, Ne.symm h]
  rw [heq]
  exact sumFinRat_ite_eq n i c

end FiniteSums

/-! ## 2. Sign Vectors `σ ∈ {±1}^n` and Exact Orthogonality -/

section SignVectors

/-- Sign vectors in `{±1}^n` encoded as Boolean vectors (`true ↦ +1`, `false ↦ -1`). -/
abbrev SignVec (n : Nat) := Fin n → Bool

def signInt (b : Bool) : Int := if b then 1 else -1
def signRat (b : Bool) : Rat := if b then 1 else -1

@[simp] theorem signInt_true : signInt true = 1 := rfl
@[simp] theorem signInt_false : signInt false = -1 := rfl
@[simp] theorem signRat_true : signRat true = 1 := rfl
@[simp] theorem signRat_false : signRat false = -1 := rfl

theorem signInt_mul_self (b : Bool) : signInt b * signInt b = 1 := by
  cases b <;> decide

theorem rat_neg_one_mul_neg_one : (-1 : Rat) * (-1 : Rat) = 1 := by
  rw [rat_neg_mul, rat_mul_neg, Rat.neg_neg, Rat.one_mul]

theorem rat_neg_one_add_one : (-1 : Rat) + 1 = 0 :=
  Rat.neg_add_cancel 1

theorem signRat_mul_self (b : Bool) : signRat b * signRat b = 1 := by
  cases b
  · exact rat_neg_one_mul_neg_one
  · exact Rat.one_mul 1

theorem signRat_abs (b : Bool) : (signRat b).abs = 1 := by
  cases b <;> decide

theorem signInt_is_pm_one (b : Bool) : signInt b = 1 ∨ signInt b = -1 := by
  cases b <;> simp

theorem signRat_is_pm_one (b : Bool) : signRat b = 1 ∨ signRat b = -1 := by
  cases b <;> simp

theorem signRat_eq_cast (b : Bool) : signRat b = (signInt b : Rat) := by
  cases b
  · rfl
  · rfl

/-- Pointwise product of two sign vectors (sign multiplication on `{±1}^n`). -/
def mulSign {n : Nat} (σ τ : SignVec n) : SignVec n :=
  fun i => (σ i == τ i)

theorem signInt_mulSign {n : Nat} (σ τ : SignVec n) (i : Fin n) :
    signInt (mulSign σ τ i) = signInt (σ i) * signInt (τ i) := by
  unfold mulSign
  cases σ i <;> cases τ i <;> decide

theorem signRat_mulSign {n : Nat} (σ τ : SignVec n) (i : Fin n) :
    signRat (mulSign σ τ i) = signRat (σ i) * signRat (τ i) := by
  unfold mulSign
  cases σ i <;> cases τ i
  · exact rat_neg_one_mul_neg_one.symm
  · exact (rat_neg_one_mul 1).symm
  · exact (rat_mul_neg_one 1).symm
  · exact (Rat.one_mul 1).symm

/-- Constant `+1` sign vector. -/
def allPlus (n : Nat) : SignVec n := fun _ => true

/-- Prepend a Boolean sign to a length-`n` sign vector. -/
def consBool {n : Nat} (b : Bool) (σ : SignVec n) : SignVec (n + 1) :=
  Fin.cases b σ

@[simp] theorem consBool_zero {n : Nat} (b : Bool) (σ : SignVec n) :
    consBool b σ 0 = b := rfl

@[simp] theorem consBool_succ {n : Nat} (b : Bool) (σ : SignVec n) (i : Fin n) :
    consBool b σ i.succ = σ i := rfl

theorem consBool_inj {n : Nat} {b₁ b₂ : Bool} {σ₁ σ₂ : SignVec n}
    (h : consBool b₁ σ₁ = consBool b₂ σ₂) : b₁ = b₂ ∧ σ₁ = σ₂ := by
  constructor
  · exact congrFun h 0
  · funext i
    exact congrFun h i.succ

/-- Exhaustive enumeration of all `2^n` sign vectors in `{±1}^n`. -/
def allSigns : (n : Nat) → List (SignVec n)
  | 0 => [fun i => i.elim0]
  | n + 1 => (allSigns n).map (consBool false) ++ (allSigns n).map (consBool true)

theorem allSigns_length (n : Nat) : (allSigns n).length = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [allSigns, List.length_append, List.length_map, ih, Nat.pow_succ]
    omega

theorem allSigns_mem (n : Nat) (σ : SignVec n) : σ ∈ allSigns n := by
  induction n with
  | zero =>
    have heq : σ = (fun i => i.elim0) := by
      funext i
      exact i.elim0
    subst heq
    exact List.mem_cons_self
  | succ k ih =>
    let b : Bool := σ 0
    let τ : SignVec k := fun i => σ i.succ
    have hσ : σ = consBool b τ := by
      funext i
      cases i using Fin.cases with
      | zero => rfl
      | succ j => rfl
    rw [hσ]
    have hτ : τ ∈ allSigns k := ih τ
    unfold allSigns
    cases b
    · exact List.mem_append_left _ (List.mem_map.mpr ⟨τ, hτ, rfl⟩)
    · exact List.mem_append_right _ (List.mem_map.mpr ⟨τ, hτ, rfl⟩)

theorem nodup_map_of_inj {α β : Type} {f : α → β} {xs : List α}
    (hnd : xs.Nodup) (hinj : ∀ a b, f a = f b → a = b) : (xs.map f).Nodup := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.nodup_cons] at hnd
    simp only [List.map_cons, List.nodup_cons]
    refine ⟨?_, ih hnd.2⟩
    intro hm
    rcases List.mem_map.mp hm with ⟨y, hy, hfy⟩
    exact hnd.1 (hinj y x hfy ▸ hy)

theorem allSigns_nodup (n : Nat) : (allSigns n).Nodup := by
  induction n with
  | zero => simp [allSigns]
  | succ k ih =>
    unfold allSigns
    rw [List.nodup_append]
    refine ⟨?_, ?_, ?_⟩
    · exact nodup_map_of_inj ih (fun _ _ h => (consBool_inj h).2)
    · exact nodup_map_of_inj ih (fun _ _ h => (consBool_inj h).2)
    · intro x hx y hy hxy
      rcases List.mem_map.mp hx with ⟨τ₁, _, rfl⟩
      rcases List.mem_map.mp hy with ⟨τ₂, _, rfl⟩
      have hb := (consBool_inj hxy).1
      cases hb

/--
  Core sign-orthogonality theorem over `Int`:
    ∑_{σ ∈ {±1}^n} σ_i σ_j = 2^n · δ_{i,j}.
-/
theorem sum_signInt_pair (n : Nat) (i j : Fin n) :
    sumListInt ((allSigns n).map (fun σ => signInt (σ i) * signInt (σ j))) =
      if i = j then (2 : Int) ^ n else 0 := by
  induction n with
  | zero => exact i.elim0
  | succ k ih =>
    simp only [allSigns, List.map_append, sumListInt_append, List.map_map]
    cases i using Fin.cases with
    | zero =>
      cases j using Fin.cases with
      | zero =>
        simp only [if_true, Function.comp_def, consBool_zero, signInt_false, signInt_true]
        have h1 : ((-1 : Int) * (-1)) = 1 := by decide
        have h2 : ((1 : Int) * 1) = 1 := by decide
        rw [sumListInt_map_ext _ (g := fun _ => (1 : Int)) (fun _ _ => h1),
            sumListInt_map_ext _ (g := fun _ => (1 : Int)) (fun _ _ => h2),
            sumListInt_map_const, allSigns_length, Int.mul_one, int_natCast_pow2, int_pow2_succ]
      | succ j' =>
        simp only [Function.comp_def, consBool_zero, consBool_succ, signInt_false, signInt_true]
        have hne : (0 : Fin (k + 1)) ≠ Fin.succ j' := Ne.symm (Fin.succ_ne_zero j')
        rw [if_neg hne]
        rw [sumListInt_map_mul_left (allSigns k) (-1) (fun σ => signInt (σ j'))]
        rw [sumListInt_map_mul_left (allSigns k) 1 (fun σ => signInt (σ j'))]
        omega
    | succ i' =>
      cases j using Fin.cases with
      | zero =>
        simp only [Function.comp_def, consBool_zero, consBool_succ, signInt_false, signInt_true]
        have hne : Fin.succ i' ≠ (0 : Fin (k + 1)) := Fin.succ_ne_zero i'
        rw [if_neg hne]
        rw [sumListInt_map_mul_right (allSigns k) (fun σ => signInt (σ i')) (-1)]
        rw [sumListInt_map_mul_right (allSigns k) (fun σ => signInt (σ i')) 1]
        omega
      | succ j' =>
        simp only [Function.comp_def, consBool_succ]
        rw [ih i' j']
        by_cases h : i' = j'
        · subst h
          simp only [if_true, int_pow2_succ]
        · have hne : Fin.succ i' ≠ Fin.succ j' := fun heq => h (Fin.succ_inj.mp heq)
          simp [h, hne]

/--
  Core sign-orthogonality theorem over `Rat`:
    ∑_{σ ∈ {±1}^n} σ_i σ_j = 2^n · δ_{i,j}.
-/
theorem sum_signRat_pair (n : Nat) (i j : Fin n) :
    sumListRat ((allSigns n).map (fun σ => signRat (σ i) * signRat (σ j))) =
      if i = j then ((2 ^ n : Nat) : Rat) else 0 := by
  induction n with
  | zero => exact i.elim0
  | succ k ih =>
    simp only [allSigns, List.map_append, sumListRat_append, List.map_map]
    cases i using Fin.cases with
    | zero =>
      cases j using Fin.cases with
      | zero =>
        simp only [if_true, Function.comp_def, consBool_zero, signRat_false, signRat_true]
        rw [sumListRat_map_ext _ (g := fun _ => (1 : Rat)) (fun _ _ => rat_neg_one_mul_neg_one),
            sumListRat_map_ext _ (g := fun _ => (1 : Rat)) (fun _ _ => Rat.one_mul 1),
            sumListRat_map_const, allSigns_length, Rat.mul_one, rat_pow2_succ]
      | succ j' =>
        simp only [Function.comp_def, consBool_zero, consBool_succ, signRat_false, signRat_true]
        have hne : (0 : Fin (k + 1)) ≠ Fin.succ j' := Ne.symm (Fin.succ_ne_zero j')
        rw [if_neg hne]
        rw [sumListRat_map_mul_left (allSigns k) (-1) (fun σ => signRat (σ j'))]
        rw [sumListRat_map_mul_left (allSigns k) 1 (fun σ => signRat (σ j'))]
        rw [← Rat.add_mul, rat_neg_one_add_one, Rat.zero_mul]
    | succ i' =>
      cases j using Fin.cases with
      | zero =>
        simp only [Function.comp_def, consBool_zero, consBool_succ, signRat_false, signRat_true]
        have hne : Fin.succ i' ≠ (0 : Fin (k + 1)) := Fin.succ_ne_zero i'
        rw [if_neg hne]
        rw [sumListRat_map_mul_right (allSigns k) (fun σ => signRat (σ i')) (-1)]
        rw [sumListRat_map_mul_right (allSigns k) (fun σ => signRat (σ i')) 1]
        rw [← Rat.mul_add, rat_neg_one_add_one, Rat.mul_zero]
      | succ j' =>
        simp only [Function.comp_def, consBool_succ]
        rw [ih i' j']
        by_cases h : i' = j'
        · subst h
          simp only [if_true, rat_pow2_succ]
        · have hne : Fin.succ i' ≠ Fin.succ j' := fun heq => h (Fin.succ_inj.mp heq)
          simp [h, hne, Rat.add_zero]

end SignVectors

/-! ## 3. Matrices over `Int` and `Rat`, Diagonal Sign Matrices `D_σ`, and Conjugation -/

section Matrices

abbrev Mat (α : Type) (n : Nat) := Fin n → Fin n → α

def zeroMatInt (n : Nat) : Mat Int n := fun _ _ => 0
def idMatInt (n : Nat) : Mat Int n := fun i j => if i = j then 1 else 0
def addMatInt {n : Nat} (A B : Mat Int n) : Mat Int n := fun i j => A i j + B i j
def scaleMatInt {n : Nat} (c : Int) (A : Mat Int n) : Mat Int n := fun i j => c * A i j
def diagPartInt {n : Nat} (A : Mat Int n) : Mat Int n := fun i j => if i = j then A i i else 0
def transpose {α : Type} {n : Nat} (A : Mat α n) : Mat α n := fun i j => A j i
def traceInt {n : Nat} (A : Mat Int n) : Int := sumFinInt n (fun i => A i i)

def matMulInt {n : Nat} (A B : Mat Int n) : Mat Int n :=
  fun i j => sumFinInt n (fun k => A i k * B k j)

def sumMatListInt {n : Nat} : List (Mat Int n) → Mat Int n
  | [] => zeroMatInt n
  | M :: Ms => addMatInt M (sumMatListInt Ms)

def zeroMatRat (n : Nat) : Mat Rat n := fun _ _ => 0
def idMatRat (n : Nat) : Mat Rat n := fun i j => if i = j then 1 else 0
def addMatRat {n : Nat} (A B : Mat Rat n) : Mat Rat n := fun i j => A i j + B i j
def scaleMatRat {n : Nat} (c : Rat) (A : Mat Rat n) : Mat Rat n := fun i j => c * A i j
def diagPartRat {n : Nat} (A : Mat Rat n) : Mat Rat n := fun i j => if i = j then A i i else 0
def traceRat {n : Nat} (A : Mat Rat n) : Rat := sumFinRat n (fun i => A i i)

def matMulRat {n : Nat} (A B : Mat Rat n) : Mat Rat n :=
  fun i j => sumFinRat n (fun k => A i k * B k j)

def frobInnerRat {n : Nat} (A B : Mat Rat n) : Rat :=
  sumFinRat n (fun i => sumFinRat n (fun j => A i j * B i j))

def sumMatListRat {n : Nat} : List (Mat Rat n) → Mat Rat n
  | [] => zeroMatRat n
  | M :: Ms => addMatRat M (sumMatListRat Ms)

def castMat {n : Nat} (A : Mat Int n) : Mat Rat n := fun i j => (A i j : Rat)

/-- Diagonal-1 matrix predicates. -/
def IsDiagOneInt {n : Nat} (A : Mat Int n) : Prop := ∀ i, A i i = 1
def IsDiagOneRat {n : Nat} (A : Mat Rat n) : Prop := ∀ i, A i i = 1

/-- Entrywise characterization of `sumMatListInt` and `sumMatListRat`. -/
theorem sumMatListInt_map_entry {α : Type} {n : Nat} (xs : List α) (f : α → Mat Int n) (i j : Fin n) :
    sumMatListInt (xs.map f) i j = sumListInt (xs.map (fun x => f x i j)) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, sumMatListInt, addMatInt, sumListInt_cons, ih]

theorem sumMatListRat_map_entry {α : Type} {n : Nat} (xs : List α) (f : α → Mat Rat n) (i j : Fin n) :
    sumMatListRat (xs.map f) i j = sumListRat (xs.map (fun x => f x i j)) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, sumMatListRat, addMatRat, sumListRat_cons, ih]

/-- Diagonal sign matrices `D_σ`. -/
def diagSignInt {n : Nat} (σ : SignVec n) : Mat Int n :=
  fun i j => if i = j then signInt (σ i) else 0

def diagSignRat {n : Nat} (σ : SignVec n) : Mat Rat n :=
  fun i j => if i = j then signRat (σ i) else 0

/-- Direct entrywise conjugation `σ_i A_{i,j} σ_j`. -/
def conjSignInt {n : Nat} (σ : SignVec n) (A : Mat Int n) : Mat Int n :=
  fun i j => signInt (σ i) * A i j * signInt (σ j)

def conjSignRat {n : Nat} (σ : SignVec n) (A : Mat Rat n) : Mat Rat n :=
  fun i j => signRat (σ i) * A i j * signRat (σ j)

/-- Left-right conjugation `(D_σ A D_τ)_{i,j} = σ_i A_{i,j} τ_j`. -/
def conjLRRat {n : Nat} (σ τ : SignVec n) (A : Mat Rat n) : Mat Rat n :=
  fun i j => signRat (σ i) * A i j * signRat (τ j)

/-! Properties of diagonal sign matrices `D_σ` -/

theorem diagSignInt_isSignDiag {n : Nat} (σ : SignVec n) :
    (∀ i, diagSignInt σ i i = 1 ∨ diagSignInt σ i i = -1) ∧
    (∀ i j, i ≠ j → diagSignInt σ i j = 0) := by
  constructor
  · intro i
    simp [diagSignInt, signInt_is_pm_one]
  · intro i j h
    simp [diagSignInt, h]

theorem diagSignRat_isSignDiag {n : Nat} (σ : SignVec n) :
    (∀ i, diagSignRat σ i i = 1 ∨ diagSignRat σ i i = -1) ∧
    (∀ i j, i ≠ j → diagSignRat σ i j = 0) := by
  constructor
  · intro i
    simp [diagSignRat, signRat_is_pm_one]
  · intro i j h
    simp [diagSignRat, h]

theorem diagSignInt_symm {n : Nat} (σ : SignVec n) :
    transpose (diagSignInt σ) = diagSignInt σ := by
  funext i j
  unfold transpose diagSignInt
  by_cases h : i = j
  · subst h; simp
  · simp [h, Ne.symm h]

theorem diagSignRat_symm {n : Nat} (σ : SignVec n) :
    transpose (diagSignRat σ) = diagSignRat σ := by
  funext i j
  unfold transpose diagSignRat
  by_cases h : i = j
  · subst h; simp
  · simp [h, Ne.symm h]

theorem diagSignInt_mul_self {n : Nat} (σ : SignVec n) :
    matMulInt (diagSignInt σ) (diagSignInt σ) = idMatInt n := by
  funext i j
  unfold matMulInt diagSignInt idMatInt
  rw [sumFinInt_map_ext n (g := fun k => if i = k then (if i = j then (1 : Int) else 0) else 0)]
  · exact sumFinInt_ite_eq_right n i _
  · intro k
    by_cases hik : i = k
    · subst hik
      by_cases hij : i = j
      · subst hij; simp [signInt_mul_self]
      · simp [hij]
    · simp [hik]

theorem diagSignRat_mul_self {n : Nat} (σ : SignVec n) :
    matMulRat (diagSignRat σ) (diagSignRat σ) = idMatRat n := by
  funext i j
  unfold matMulRat diagSignRat idMatRat
  rw [sumFinRat_map_ext n (g := fun k => if i = k then (if i = j then (1 : Rat) else 0) else 0)]
  · exact sumFinRat_ite_eq_right n i _
  · intro k
    by_cases hik : i = k
    · subst hik
      by_cases hij : i = j
      · subst hij; simp [signRat_mul_self]
      · simp [hij]
    · simp [hik]

/-- Exact matrix-multiplication formula: `(D_σ A D_σ)_{i,j} = σ_i A_{i,j} σ_j` over `Int`. -/
theorem diagSignInt_mul_left {n : Nat} (σ : SignVec n) (A : Mat Int n) (i j : Fin n) :
    matMulInt (diagSignInt σ) A i j = signInt (σ i) * A i j := by
  unfold matMulInt diagSignInt
  rw [sumFinInt_map_ext n (g := fun k => if i = k then signInt (σ i) * A i j else 0)]
  · exact sumFinInt_ite_eq_right n i _
  · intro k
    by_cases h : i = k
    · subst h; simp
    · simp [h]

theorem mat_mul_diagSignInt_right {n : Nat} (A : Mat Int n) (σ : SignVec n) (i j : Fin n) :
    matMulInt A (diagSignInt σ) i j = A i j * signInt (σ j) := by
  unfold matMulInt diagSignInt
  rw [sumFinInt_map_ext n (g := fun k => if k = j then A i j * signInt (σ j) else 0)]
  · exact sumFinInt_ite_eq n j _
  · intro k
    by_cases h : k = j
    · subst h; simp
    · simp [h]

theorem conjSignInt_eq_mul {n : Nat} (σ : SignVec n) (A : Mat Int n) :
    conjSignInt σ A = matMulInt (matMulInt (diagSignInt σ) A) (diagSignInt σ) := by
  funext i j
  rw [mat_mul_diagSignInt_right, diagSignInt_mul_left]
  rfl

/-- Exact matrix-multiplication formula: `(D_σ A D_σ)_{i,j} = σ_i A_{i,j} σ_j` over `Rat`. -/
theorem diagSignRat_mul_left {n : Nat} (σ : SignVec n) (A : Mat Rat n) (i j : Fin n) :
    matMulRat (diagSignRat σ) A i j = signRat (σ i) * A i j := by
  unfold matMulRat diagSignRat
  rw [sumFinRat_map_ext n (g := fun k => if i = k then signRat (σ i) * A i j else 0)]
  · exact sumFinRat_ite_eq_right n i _
  · intro k
    by_cases h : i = k
    · subst h; simp
    · simp [h]

theorem mat_mul_diagSignRat_right {n : Nat} (A : Mat Rat n) (σ : SignVec n) (i j : Fin n) :
    matMulRat A (diagSignRat σ) i j = A i j * signRat (σ j) := by
  unfold matMulRat diagSignRat
  rw [sumFinRat_map_ext n (g := fun k => if k = j then A i j * signRat (σ j) else 0)]
  · exact sumFinRat_ite_eq n j _
  · intro k
    by_cases h : k = j
    · subst h; simp
    · simp [h]

theorem conjSignRat_eq_mul {n : Nat} (σ : SignVec n) (A : Mat Rat n) :
    conjSignRat σ A = matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat σ) := by
  funext i j
  rw [mat_mul_diagSignRat_right, diagSignRat_mul_left]
  rfl

theorem conjLRRat_eq_mul {n : Nat} (σ τ : SignVec n) (A : Mat Rat n) :
    conjLRRat σ τ A = matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat τ) := by
  funext i j
  rw [mat_mul_diagSignRat_right, diagSignRat_mul_left]
  rfl

theorem conjSignRat_diag_eq {n : Nat} (σ : SignVec n) (A : Mat Rat n) (i : Fin n) :
    conjSignRat σ A i i = A i i := by
  unfold conjSignRat
  rw [Rat.mul_assoc, Rat.mul_comm (A i i) (signRat (σ i)), ← Rat.mul_assoc,
      signRat_mul_self, Rat.one_mul]

theorem conjSignInt_diag_eq {n : Nat} (σ : SignVec n) (A : Mat Int n) (i : Fin n) :
    conjSignInt σ A i i = A i i := by
  unfold conjSignInt
  rw [Int.mul_assoc, Int.mul_comm (A i i) (signInt (σ i)), ← Int.mul_assoc,
      signInt_mul_self, Int.one_mul]

theorem conjSignRat_trace {n : Nat} (σ : SignVec n) (A : Mat Rat n) :
    traceRat (conjSignRat σ A) = traceRat A :=
  sumFinRat_map_ext n (fun i => conjSignRat_diag_eq σ A i)

theorem conjSignInt_trace {n : Nat} (σ : SignVec n) (A : Mat Int n) :
    traceInt (conjSignInt σ A) = traceInt A :=
  sumFinInt_map_ext n (fun i => conjSignInt_diag_eq σ A i)

theorem rat_sign_quad (a b x c d : Rat) :
    a * (b * x * c) * d = (a * b) * x * (c * d) := by
  rw [← Rat.mul_assoc a (b * x) c,
      Rat.mul_assoc (a * (b * x)) c d,
      ← Rat.mul_assoc a b x]

theorem conjSignRat_invol {n : Nat} (σ : SignVec n) (A : Mat Rat n) :
    conjSignRat σ (conjSignRat σ A) = A := by
  funext i j
  unfold conjSignRat
  rw [rat_sign_quad, signRat_mul_self, signRat_mul_self, Rat.one_mul, Rat.mul_one]

theorem conjSignRat_idMat {n : Nat} (σ : SignVec n) :
    conjSignRat σ (idMatRat n) = idMatRat n := by
  funext i j
  by_cases h : i = j
  · subst h
    rw [conjSignRat_diag_eq]
  · simp [conjSignRat, idMatRat, h, Rat.mul_zero, Rat.zero_mul]

theorem conjSignRat_comp {n : Nat} (σ τ : SignVec n) (A : Mat Rat n) :
    conjSignRat σ (conjSignRat τ A) = conjSignRat (mulSign σ τ) A := by
  funext i j
  unfold conjSignRat
  rw [signRat_mulSign σ τ i, signRat_mulSign σ τ j, rat_sign_quad,
      Rat.mul_comm (signRat (τ j)) (signRat (σ j))]

theorem castMat_conjSign {n : Nat} (σ : SignVec n) (A : Mat Int n) :
    castMat (conjSignInt σ A) = conjSignRat σ (castMat A) := by
  funext i j
  unfold castMat conjSignInt conjSignRat
  rw [Rat.intCast_mul, Rat.intCast_mul, ← signRat_eq_cast, ← signRat_eq_cast]

theorem traceRat_idMat (n : Nat) : traceRat (idMatRat n) = (n : Rat) := by
  unfold traceRat idMatRat
  rw [sumFinRat_map_ext n (g := fun _ => (1 : Rat)) (fun i => by simp)]
  rw [sumFinRat_const, Rat.mul_one]

theorem traceInt_idMat (n : Nat) : traceInt (idMatInt n) = (n : Int) := by
  unfold traceInt idMatInt
  rw [sumFinInt_map_ext n (g := fun _ => (1 : Int)) (fun i => by simp)]
  rw [sumFinInt_const, Int.mul_one]

theorem traceRat_diagOne {n : Nat} {A : Mat Rat n} (h : IsDiagOneRat A) :
    traceRat A = (n : Rat) := by
  unfold traceRat
  rw [sumFinRat_map_ext n (g := fun _ => (1 : Rat)) (fun i => h i)]
  rw [sumFinRat_const, Rat.mul_one]

theorem traceInt_diagOne {n : Nat} {A : Mat Int n} (h : IsDiagOneInt A) :
    traceInt A = (n : Int) := by
  unfold traceInt
  rw [sumFinInt_map_ext n (g := fun _ => (1 : Int)) (fun i => h i)]
  rw [sumFinInt_const, Int.mul_one]

theorem matMulRat_idMat_self (n : Nat) :
    matMulRat (idMatRat n) (idMatRat n) = idMatRat n := by
  funext i j
  unfold matMulRat idMatRat
  rw [sumFinRat_map_ext n (g := fun k => if i = k then (if i = j then (1 : Rat) else 0) else 0)]
  · exact sumFinRat_ite_eq_right n i _
  · intro k
    by_cases hik : i = k
    · subst hik
      by_cases hij : i = j <;> simp [hij]
    · simp [hik]

end Matrices

/-! ## 4. The Sign-Flip Pinching Operator `P(A) = (1/2^n) ∑_σ D_σ A D_σ` -/

section Pinching

/-- Unnormalized integer pinching sum `∑_{σ ∈ {±1}^n} D_σ A D_σ`. -/
def pinchSumInt {n : Nat} (A : Mat Int n) : Mat Int n :=
  sumMatListInt ((allSigns n).map (fun σ => matMulInt (matMulInt (diagSignInt σ) A) (diagSignInt σ)))

/-- Unnormalized rational pinching sum `∑_{σ ∈ {±1}^n} D_σ A D_σ`. -/
def pinchSumRat {n : Nat} (A : Mat Rat n) : Mat Rat n :=
  sumMatListRat ((allSigns n).map (fun σ => matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat σ)))

/-- Normalized rational pinching average `P(A) = (1 / 2^n) ∑_{σ ∈ {±1}^n} D_σ A D_σ`. -/
def pinchRat {n : Nat} (A : Mat Rat n) : Mat Rat n :=
  scaleMatRat ((2 ^ n : Nat) : Rat)⁻¹ (pinchSumRat A)

/--
  Exact unnormalized pinching theorem over `Int`:
    ∑_{σ ∈ {±1}^n} D_σ A D_σ = 2^n · diag(A).
-/
theorem pinchSumInt_eq_diag {n : Nat} (A : Mat Int n) :
    pinchSumInt A = scaleMatInt ((2 : Int) ^ n) (diagPartInt A) := by
  funext i j
  unfold pinchSumInt scaleMatInt diagPartInt
  rw [sumMatListInt_map_entry]
  have hfact : ∀ σ ∈ allSigns n,
      matMulInt (matMulInt (diagSignInt σ) A) (diagSignInt σ) i j =
        (signInt (σ i) * signInt (σ j)) * A i j := by
    intro σ _
    rw [← conjSignInt_eq_mul]
    unfold conjSignInt
    rw [Int.mul_assoc, Int.mul_comm (A i j) (signInt (σ j)), ← Int.mul_assoc]
  rw [sumListInt_map_ext _ hfact, sumListInt_map_mul_right, sum_signInt_pair]
  by_cases h : i = j
  · subst h; simp
  · simp [h]

/--
  Main `Int` theorem: for every diagonal-1 matrix `A`,
    ∑_{σ ∈ {±1}^n} D_σ A D_σ = 2^n · I_n.
-/
theorem pinchSumInt_diagOne {n : Nat} (A : Mat Int n) (hdiag : IsDiagOneInt A) :
    pinchSumInt A = scaleMatInt ((2 : Int) ^ n) (idMatInt n) := by
  rw [pinchSumInt_eq_diag]
  funext i j
  unfold scaleMatInt diagPartInt idMatInt
  by_cases h : i = j
  · subst h; simp [hdiag i]
  · simp [h]

/--
  Exact unnormalized pinching theorem over `Rat`:
    ∑_{σ ∈ {±1}^n} D_σ A D_σ = 2^n · diag(A).
-/
theorem pinchSumRat_eq_diag {n : Nat} (A : Mat Rat n) :
    pinchSumRat A = scaleMatRat ((2 ^ n : Nat) : Rat) (diagPartRat A) := by
  funext i j
  unfold pinchSumRat scaleMatRat diagPartRat
  rw [sumMatListRat_map_entry]
  have hfact : ∀ σ ∈ allSigns n,
      matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat σ) i j =
        (signRat (σ i) * signRat (σ j)) * A i j := by
    intro σ _
    rw [← conjSignRat_eq_mul]
    unfold conjSignRat
    rw [Rat.mul_assoc, Rat.mul_comm (A i j) (signRat (σ j)), ← Rat.mul_assoc]
  rw [sumListRat_map_ext _ hfact, sumListRat_map_mul_right, sum_signRat_pair]
  by_cases h : i = j
  · subst h; simp
  · simp [h, Rat.zero_mul, Rat.mul_zero]

/--
  Exact normalized pinching theorem over `Rat`:
    P(A) = (1 / 2^n) ∑_{σ ∈ {±1}^n} D_σ A D_σ = diag(A).
-/
theorem pinchRat_eq_diag {n : Nat} (A : Mat Rat n) :
    pinchRat A = diagPartRat A := by
  unfold pinchRat
  rw [pinchSumRat_eq_diag]
  funext i j
  unfold scaleMatRat
  rw [← Rat.mul_assoc, Rat.mul_comm _ ((2 ^ n : Nat) : Rat),
      Rat.mul_inv_cancel _ (rat_pow2_ne_zero n), Rat.one_mul]

/--
  Main `Rat` theorem: for every diagonal-1 matrix `A`,
    (1 / 2^n) ∑_{σ ∈ {±1}^n} D_σ A D_σ = I_n.
-/
theorem pinchRat_diagOne {n : Nat} (A : Mat Rat n) (hdiag : IsDiagOneRat A) :
    pinchRat A = idMatRat n := by
  rw [pinchRat_eq_diag]
  funext i j
  unfold diagPartRat idMatRat
  by_cases h : i = j
  · subst h; simp [hdiag i]
  · simp [h]

/-! Operator properties of `pinchRat` -/

theorem pinchRat_idempotent {n : Nat} (A : Mat Rat n) :
    pinchRat (pinchRat A) = pinchRat A := by
  rw [pinchRat_eq_diag, pinchRat_eq_diag]
  funext i j
  unfold diagPartRat
  by_cases h : i = j <;> simp [h]

theorem pinchRat_add {n : Nat} (A B : Mat Rat n) :
    pinchRat (addMatRat A B) = addMatRat (pinchRat A) (pinchRat B) := by
  rw [pinchRat_eq_diag, pinchRat_eq_diag, pinchRat_eq_diag]
  funext i j
  unfold diagPartRat addMatRat
  by_cases h : i = j
  · subst h; simp
  · simp [h, Rat.add_zero]

theorem pinchRat_scale {n : Nat} (c : Rat) (A : Mat Rat n) :
    pinchRat (scaleMatRat c A) = scaleMatRat c (pinchRat A) := by
  rw [pinchRat_eq_diag, pinchRat_eq_diag]
  funext i j
  unfold diagPartRat scaleMatRat
  by_cases h : i = j
  · subst h; simp
  · simp [h, Rat.mul_zero]

theorem pinchRat_trace {n : Nat} (A : Mat Rat n) :
    traceRat (pinchRat A) = traceRat A := by
  rw [pinchRat_eq_diag]
  exact sumFinRat_map_ext n (fun i => by simp [diagPartRat])

theorem pinchRat_preserves_symm {n : Nat} (A : Mat Rat n) :
    transpose (pinchRat A) = pinchRat A := by
  rw [pinchRat_eq_diag]
  funext i j
  unfold transpose diagPartRat
  by_cases h : i = j
  · subst h; simp
  · simp [h, Ne.symm h]

theorem pinchRat_selfAdjoint {n : Nat} (A B : Mat Rat n) :
    frobInnerRat (pinchRat A) B = frobInnerRat A (pinchRat B) := by
  rw [pinchRat_eq_diag, pinchRat_eq_diag]
  unfold frobInnerRat diagPartRat
  apply sumFinRat_map_ext n
  intro i
  apply sumFinRat_map_ext n
  intro j
  by_cases h : i = j
  · subst h; simp
  · simp [h, Rat.zero_mul, Rat.mul_zero]

theorem pinchRat_castMat {n : Nat} (A : Mat Int n) :
    pinchRat (castMat A) = castMat (diagPartInt A) := by
  rw [pinchRat_eq_diag]
  funext i j
  unfold diagPartRat diagPartInt castMat
  by_cases h : i = j
  · subst h; simp
  · simp [h]

theorem pinchRat_castMat_diagOne {n : Nat} (A : Mat Int n) (h : IsDiagOneInt A) :
    pinchRat (castMat A) = idMatRat n := by
  rw [pinchRat_castMat]
  funext i j
  unfold diagPartInt castMat idMatRat
  by_cases hij : i = j
  · subst hij; simp [h i]
  · simp [hij]

end Pinching

/-! ## 5. Locking Every `D_σ`-Invariant Norm / Seminorm (`α(I_n) ≤ α(A)` and `α(A) ≥ n`) -/

section NormLock

/--
  Minimal hypotheses needed for pinching contraction over `Rat`:
    - `val (0) = 0`
    - subadditivity: `val (A + B) ≤ val A + val B`
    - positive homogeneity: `val (c • A) = c · val A` for `c ≥ 0`
    - `D_σ`-contraction (weakest form of invariance): `val (D_σ A D_σ) ≤ val A`.
-/
structure SignInvSubadd (n : Nat) where
  val : Mat Rat n → Rat
  zero_val : val (zeroMatRat n) = 0
  add_le : ∀ A B, val (addMatRat A B) ≤ val A + val B
  scale_nonneg : ∀ c, 0 ≤ c → ∀ A, val (scaleMatRat c A) = c * val A
  sign_inv : ∀ σ A, val (conjSignRat σ A) ≤ val A

/-- Full `D_σ`-invariant matrix seminorm (every norm is a seminorm). -/
structure SignInvSeminorm (n : Nat) where
  val : Mat Rat n → Rat
  nonneg : ∀ A, 0 ≤ val A
  zero_val : val (zeroMatRat n) = 0
  add_le : ∀ A B, val (addMatRat A B) ≤ val A + val B
  scale_abs : ∀ c A, val (scaleMatRat c A) = c.abs * val A
  sign_inv_eq : ∀ σ A, val (conjSignRat σ A) = val A

def SignInvSeminorm.toSignInvSubadd {n : Nat} (α : SignInvSeminorm n) : SignInvSubadd n where
  val := α.val
  zero_val := α.zero_val
  add_le := α.add_le
  scale_nonneg := fun c hc A => by
    rw [α.scale_abs c A, rat_abs_of_nonneg hc]
  sign_inv := fun σ A => by
    rw [α.sign_inv_eq σ A]
    exact Rat.le_refl

/-- Left-right `(D_σ, D_τ)`-invariant matrix seminorm (e.g. operator ideals / `π_p` norms). -/
structure LRSignInvSeminorm (n : Nat) where
  val : Mat Rat n → Rat
  nonneg : ∀ A, 0 ≤ val A
  zero_val : val (zeroMatRat n) = 0
  add_le : ∀ A B, val (addMatRat A B) ≤ val A + val B
  scale_abs : ∀ c A, val (scaleMatRat c A) = c.abs * val A
  lr_sign_inv_eq : ∀ σ τ A, val (conjLRRat σ τ A) = val A

def LRSignInvSeminorm.toSignInvSeminorm {n : Nat} (α : LRSignInvSeminorm n) :
    SignInvSeminorm n where
  val := α.val
  nonneg := α.nonneg
  zero_val := α.zero_val
  add_le := α.add_le
  scale_abs := α.scale_abs
  sign_inv_eq := fun σ A => α.lr_sign_inv_eq σ σ A

/-- `Int`-valued subadditive, positively homogeneous, `D_σ`-invariant functional. -/
structure IntSignInvSubadd (n : Nat) where
  val : Mat Int n → Int
  zero_val : val (zeroMatInt n) = 0
  add_le : ∀ A B, val (addMatInt A B) ≤ val A + val B
  scale_nonneg : ∀ c, 0 ≤ c → ∀ A, val (scaleMatInt c A) = c * val A
  sign_inv : ∀ σ A, val (conjSignInt σ A) ≤ val A

theorem SignInvSubadd.sum_le {α : Type} {n : Nat} (φ : SignInvSubadd n)
    (xs : List α) (f : α → Mat Rat n) :
    φ.val (sumMatListRat (xs.map f)) ≤ sumListRat (xs.map (fun x => φ.val (f x))) := by
  induction xs with
  | nil =>
    simp only [List.map_nil, sumMatListRat, sumListRat_nil, φ.zero_val]
    exact Rat.le_refl
  | cons x xs ih =>
    simp only [List.map_cons, sumMatListRat, sumListRat_cons]
    exact Rat.le_trans (φ.add_le _ _) (rat_add_le_add Rat.le_refl ih)

theorem IntSignInvSubadd.sum_le {α : Type} {n : Nat} (φ : IntSignInvSubadd n)
    (xs : List α) (f : α → Mat Int n) :
    φ.val (sumMatListInt (xs.map f)) ≤ sumListInt (xs.map (fun x => φ.val (f x))) := by
  induction xs with
  | nil =>
    simp only [List.map_nil, sumMatListInt, sumListInt_nil, φ.zero_val]
    exact Int.le_refl _
  | cons x xs ih =>
    simp only [List.map_cons, sumMatListInt, sumListInt_cons]
    have h1 := φ.add_le (f x) (sumMatListInt (xs.map f))
    omega

/--
  **Pinching Contraction Theorem (over `Rat`):**
  Every `D_σ`-invariant subadditive positively homogeneous functional satisfies
    α(P(A)) ≤ α(A).
-/
theorem pinch_contractive {n : Nat} (α : SignInvSubadd n) (A : Mat Rat n) :
    α.val (pinchRat A) ≤ α.val A := by
  unfold pinchRat pinchSumRat
  have hinv_nn : (0 : Rat) ≤ ((2 ^ n : Nat) : Rat)⁻¹ :=
    Rat.le_of_lt ((Rat.inv_pos).mpr (rat_pow2_pos n))
  rw [α.scale_nonneg _ hinv_nn]
  have hsum :
      α.val (sumMatListRat ((allSigns n).map (fun σ => matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat σ)))) ≤
        ((2 ^ n : Nat) : Rat) * α.val A := by
    calc α.val (sumMatListRat ((allSigns n).map (fun σ => matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat σ))))
        ≤ sumListRat ((allSigns n).map (fun σ => α.val (matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat σ)))) :=
            α.sum_le _ _
      _ ≤ sumListRat ((allSigns n).map (fun _ => α.val A)) := by
            apply sumListRat_map_le
            intro σ _
            rw [← conjSignRat_eq_mul]
            exact α.sign_inv σ A
      _ = ((allSigns n).length : Rat) * α.val A := sumListRat_map_const _ _
      _ = ((2 ^ n : Nat) : Rat) * α.val A := by rw [allSigns_length]
  calc ((2 ^ n : Nat) : Rat)⁻¹ *
          α.val (sumMatListRat ((allSigns n).map (fun σ => matMulRat (matMulRat (diagSignRat σ) A) (diagSignRat σ))))
      ≤ ((2 ^ n : Nat) : Rat)⁻¹ * (((2 ^ n : Nat) : Rat) * α.val A) :=
          Rat.mul_le_mul_of_nonneg_left hsum hinv_nn
    _ = (((2 ^ n : Nat) : Rat)⁻¹ * ((2 ^ n : Nat) : Rat)) * α.val A := (Rat.mul_assoc _ _ _).symm
    _ = 1 * α.val A := by
          rw [Rat.mul_comm _ ((2 ^ n : Nat) : Rat), Rat.mul_inv_cancel _ (rat_pow2_ne_zero n)]
    _ = α.val A := Rat.one_mul _

/-- Diagonal extraction is contractive: `α(diag(A)) ≤ α(A)`. -/
theorem diag_le_of_signInv {n : Nat} (α : SignInvSubadd n) (A : Mat Rat n) :
    α.val (diagPartRat A) ≤ α.val A := by
  rw [← pinchRat_eq_diag]
  exact pinch_contractive α A

/--
  **Main Bucket 33 Theorem (over `Rat`):**
  For every diagonal-1 matrix `A` and every `D_σ`-invariant subadditive
  positively homogeneous functional `α`,
    α(I_n) ≤ α(A).
-/
theorem id_le_of_diagOne {n : Nat} (α : SignInvSubadd n) (A : Mat Rat n)
    (hdiag : IsDiagOneRat A) :
    α.val (idMatRat n) ≤ α.val A := by
  rw [← pinchRat_diagOne A hdiag]
  exact pinch_contractive α A

/-- Exact corollary for full `D_σ`-invariant seminorms/norms. -/
theorem seminorm_id_le_of_diagOne {n : Nat} (α : SignInvSeminorm n) (A : Mat Rat n)
    (hdiag : IsDiagOneRat A) :
    α.val (idMatRat n) ≤ α.val A :=
  id_le_of_diagOne α.toSignInvSubadd A hdiag

/-- Exact corollary for left-right `(D_σ, D_τ)`-invariant seminorms/norms. -/
theorem lr_seminorm_id_le_of_diagOne {n : Nat} (α : LRSignInvSeminorm n) (A : Mat Rat n)
    (hdiag : IsDiagOneRat A) :
    α.val (idMatRat n) ≤ α.val A :=
  seminorm_id_le_of_diagOne α.toSignInvSeminorm A hdiag

/--
  **Main Bucket 33 Theorem (over `Int`):**
  For every diagonal-1 integer matrix `A` and every `D_σ`-invariant subadditive
  positively homogeneous `Int`-valued functional `α`,
    α(I_n) ≤ α(A).
-/
theorem id_le_of_diagOne_int {n : Nat} (α : IntSignInvSubadd n) (A : Mat Int n)
    (hdiag : IsDiagOneInt A) :
    α.val (idMatInt n) ≤ α.val A := by
  have hpow_pos : (0 : Int) < (2 : Int) ^ n := int_pow2_pos n
  have hpow_nn : (0 : Int) ≤ (2 : Int) ^ n := Int.le_of_lt hpow_pos
  have hmul : (2 : Int) ^ n * α.val (idMatInt n) ≤ (2 : Int) ^ n * α.val A := by
    rw [← α.scale_nonneg ((2 : Int) ^ n) hpow_nn (idMatInt n)]
    rw [← pinchSumInt_diagOne A hdiag]
    unfold pinchSumInt
    calc α.val (sumMatListInt ((allSigns n).map (fun σ => matMulInt (matMulInt (diagSignInt σ) A) (diagSignInt σ))))
        ≤ sumListInt ((allSigns n).map (fun σ => α.val (matMulInt (matMulInt (diagSignInt σ) A) (diagSignInt σ)))) :=
            α.sum_le _ _
      _ ≤ sumListInt ((allSigns n).map (fun _ => α.val A)) := by
            apply sumListInt_map_le
            intro σ _
            rw [← conjSignInt_eq_mul]
            exact α.sign_inv σ A
      _ = ((allSigns n).length : Int) * α.val A := sumListInt_map_const _ _
      _ = (2 : Int) ^ n * α.val A := by rw [allSigns_length, int_natCast_pow2]
  exact Int.le_of_mul_le_mul_left hmul hpow_pos

/-- Locking at `≥ n` whenever `α(I_n) ≥ n`. -/
theorem ge_n_of_diagOne {n : Nat} (α : SignInvSubadd n) (A : Mat Rat n)
    (hdiag : IsDiagOneRat A) (hnorm : (n : Rat) ≤ α.val (idMatRat n)) :
    (n : Rat) ≤ α.val A :=
  Rat.le_trans hnorm (id_le_of_diagOne α A hdiag)

/-- Locking at `≥ n` whenever `α` dominates trace (`∀ X, Tr(X) ≤ α(X)`). -/
theorem ge_n_of_trace_dom {n : Nat} (α : SignInvSubadd n) (A : Mat Rat n)
    (hdiag : IsDiagOneRat A) (hdom : ∀ X, traceRat X ≤ α.val X) :
    (n : Rat) ≤ α.val A := by
  apply ge_n_of_diagOne α A hdiag
  rw [← traceRat_idMat n]
  exact hdom (idMatRat n)

/-- Locking at `≥ n` via dual identity pairing `Tr(I_n · I_n) ≤ α(I_n)`. -/
theorem ge_n_of_dual_id {n : Nat} (α : SignInvSubadd n) (A : Mat Rat n)
    (hdiag : IsDiagOneRat A)
    (hpair : traceRat (matMulRat (idMatRat n) (idMatRat n)) ≤ α.val (idMatRat n)) :
    (n : Rat) ≤ α.val A := by
  rw [matMulRat_idMat_self, traceRat_idMat] at hpair
  exact ge_n_of_diagOne α A hdiag hpair

/-- Locking at `≥ n` over `Int` whenever `α(I_n) ≥ n`. -/
theorem ge_n_of_diagOne_int {n : Nat} (α : IntSignInvSubadd n) (A : Mat Int n)
    (hdiag : IsDiagOneInt A) (hnorm : (n : Int) ≤ α.val (idMatInt n)) :
    (n : Int) ≤ α.val A :=
  Int.le_trans hnorm (id_le_of_diagOne_int α A hdiag)

end NormLock

/-! ## 6. Graph-Fitting (Bucket 33 Haemers) Lock and `C_5` / `C_7` Corollaries -/

section GraphFitting

structure SimpleGraph (n : Nat) where
  adj : Fin n → Fin n → Bool
  loopless : ∀ i, adj i i = false
  symm : ∀ i j, adj i j = adj j i

/-- A matrix `A` fits `G` (Haemers matrix) if `A_{ii} = 1` and `A_{ij} = 0` on non-edges. -/
def FitsGraph {n : Nat} (G : SimpleGraph n) (A : Mat Rat n) : Prop :=
  IsDiagOneRat A ∧ (∀ i j, i ≠ j → G.adj i j = false → A i j = 0)

theorem FitsGraph.toDiagOne {n : Nat} {G : SimpleGraph n} {A : Mat Rat n}
    (hfit : FitsGraph G A) : IsDiagOneRat A := hfit.1

/-- Every `D_σ`-invariant norm on any Haemers matrix fitting `G` is locked to `≥ α(I_n)` (and `≥ n`). -/
theorem bucket33_haemers_lock {n : Nat} (G : SimpleGraph n) (α : SignInvSubadd n)
    (A : Mat Rat n) (hfit : FitsGraph G A) (hnorm : (n : Rat) ≤ α.val (idMatRat n)) :
    (n : Rat) ≤ α.val A :=
  ge_n_of_diagOne α A hfit.toDiagOne hnorm

theorem bucket33_haemers_pinch {n : Nat} (G : SimpleGraph n) (A : Mat Rat n)
    (hfit : FitsGraph G A) :
    pinchRat A = idMatRat n :=
  pinchRat_diagOne A hfit.toDiagOne

/-- Cycle graph `C_n` on `Fin n` (for `n ≥ 3`). -/
def cycleAdj (n : Nat) (i j : Fin n) : Bool :=
  ((i.val + 1) % n == j.val) || ((j.val + 1) % n == i.val)

def C5 : SimpleGraph 5 where
  adj := cycleAdj 5
  loopless := by decide
  symm := by decide

def C7 : SimpleGraph 7 where
  adj := cycleAdj 7
  loopless := by decide
  symm := by decide

theorem bucket33_C5_lock (α : SignInvSubadd 5) (A : Mat Rat 5)
    (hfit : FitsGraph C5 A) (hnorm : (5 : Rat) ≤ α.val (idMatRat 5)) :
    (5 : Rat) ≤ α.val A :=
  bucket33_haemers_lock C5 α A hfit hnorm

theorem bucket33_C7_lock (α : SignInvSubadd 7) (A : Mat Rat 7)
    (hfit : FitsGraph C7 A) (hnorm : (7 : Rat) ≤ α.val (idMatRat 7)) :
    (7 : Rat) ≤ α.val A :=
  bucket33_haemers_lock C7 α A hfit hnorm

end GraphFitting

/-! ## 7. Concrete Unconditional `D_σ`-Invariant Matrix Norms over `Rat` -/

section ConcreteNorms

/-! ### Instance 1: Entrywise `ℓ_1` norm `‖A‖_{ℓ_1} = ∑_{i,j} |A_{i,j}|` -/

def entryL1Rat {n : Nat} (A : Mat Rat n) : Rat :=
  sumFinRat n (fun i => sumFinRat n (fun j => (A i j).abs))

theorem entryL1Rat_nonneg {n : Nat} (A : Mat Rat n) : 0 ≤ entryL1Rat A := by
  unfold entryL1Rat
  have h0 : sumFinRat n (fun _ => (0 : Rat)) = 0 := sumListRat_map_zero _
  rw [← h0]
  exact sumListRat_map_le _ (fun i _ => by
    have h0' : sumFinRat n (fun _ => (0 : Rat)) = 0 := sumListRat_map_zero _
    rw [← h0']
    exact sumListRat_map_le _ (fun j _ => Rat.abs_nonneg))

def entryL1Seminorm (n : Nat) : LRSignInvSeminorm n where
  val := entryL1Rat
  nonneg := entryL1Rat_nonneg
  zero_val := by
    unfold entryL1Rat zeroMatRat
    rw [sumFinRat_map_ext n (g := fun _ => (0 : Rat))]
    · exact sumListRat_map_zero _
    · intro i
      rw [sumFinRat_map_ext n (g := fun _ => (0 : Rat))]
      · exact sumListRat_map_zero _
      · intro j; exact rat_abs_zero
  add_le := fun A B => by
    unfold entryL1Rat addMatRat sumFinRat
    rw [← sumListRat_map_add]
    apply sumListRat_map_le
    intro i _
    rw [← sumListRat_map_add]
    apply sumListRat_map_le
    intro j _
    exact rat_abs_add_le (A i j) (B i j)
  scale_abs := fun c A => by
    unfold entryL1Rat scaleMatRat sumFinRat
    rw [← sumListRat_map_mul_left]
    apply sumListRat_map_ext
    intro i _
    rw [← sumListRat_map_mul_left]
    apply sumListRat_map_ext
    intro j _
    exact rat_abs_mul c (A i j)
  lr_sign_inv_eq := fun σ τ A => by
    unfold entryL1Rat conjLRRat
    apply sumFinRat_map_ext n
    intro i
    apply sumFinRat_map_ext n
    intro j
    rw [rat_abs_mul, rat_abs_mul, signRat_abs, signRat_abs, Rat.one_mul, Rat.mul_one]

theorem entryL1Rat_idMat (n : Nat) : entryL1Rat (idMatRat n) = (n : Rat) := by
  unfold entryL1Rat idMatRat
  rw [sumFinRat_map_ext n (g := fun _ => (1 : Rat))]
  · rw [sumFinRat_const, Rat.mul_one]
  · intro i
    rw [sumFinRat_map_ext n (g := fun j => if i = j then (1 : Rat) else 0)]
    · exact sumFinRat_ite_eq_right n i 1
    · intro j
      by_cases h : i = j
      · subst h; simp [rat_abs_one]
      · simp [h]

/-- Unconditional `≥ n` lock for entrywise `ℓ_1` norm via pinching. -/
theorem entryL1_ge_n_of_diagOne {n : Nat} (A : Mat Rat n) (h : IsDiagOneRat A) :
    (n : Rat) ≤ entryL1Rat A := by
  have := lr_seminorm_id_le_of_diagOne (entryL1Seminorm n) A h
  change entryL1Rat (idMatRat n) ≤ entryL1Rat A at this
  rw [entryL1Rat_idMat] at this
  exact this

/-! ### Instance 2: Operator `ℓ_∞ → ℓ_1` norm `‖A‖_{∞→1} = max_{ε,δ ∈ {±1}^n} |ε^T A δ|` -/

def bilinSignRat {n : Nat} (ε : SignVec n) (A : Mat Rat n) (δ : SignVec n) : Rat :=
  sumFinRat n (fun i => sumFinRat n (fun j => signRat (ε i) * A i j * signRat (δ j)))

def signPairs (n : Nat) : List (SignVec n × SignVec n) :=
  (allSigns n).flatMap (fun ε => (allSigns n).map (fun δ => (ε, δ)))

theorem signPairs_mem (n : Nat) (ε δ : SignVec n) : (ε, δ) ∈ signPairs n := by
  unfold signPairs
  exact List.mem_flatMap.mpr ⟨ε, allSigns_mem n ε, List.mem_map.mpr ⟨δ, allSigns_mem n δ, rfl⟩⟩

def infToOneRat {n : Nat} (A : Mat Rat n) : Rat :=
  maxListRat ((signPairs n).map (fun p => (bilinSignRat p.1 A p.2).abs))

theorem bilinSignRat_zero {n : Nat} (ε δ : SignVec n) :
    bilinSignRat ε (zeroMatRat n) δ = 0 := by
  unfold bilinSignRat zeroMatRat
  rw [sumFinRat_map_ext n (g := fun _ => (0 : Rat))]
  · exact sumListRat_map_zero _
  · intro i
    rw [sumFinRat_map_ext n (g := fun _ => (0 : Rat))]
    · exact sumListRat_map_zero _
    · intro j; rw [Rat.mul_zero, Rat.zero_mul]

theorem bilinSignRat_add {n : Nat} (ε δ : SignVec n) (A B : Mat Rat n) :
    bilinSignRat ε (addMatRat A B) δ = bilinSignRat ε A δ + bilinSignRat ε B δ := by
  unfold bilinSignRat addMatRat sumFinRat
  rw [← sumListRat_map_add]
  apply sumListRat_map_ext
  intro i _
  rw [← sumListRat_map_add]
  apply sumListRat_map_ext
  intro j _
  rw [Rat.mul_add, Rat.add_mul]

theorem bilinSignRat_scale {n : Nat} (ε δ : SignVec n) (c : Rat) (A : Mat Rat n) :
    bilinSignRat ε (scaleMatRat c A) δ = c * bilinSignRat ε A δ := by
  unfold bilinSignRat scaleMatRat sumFinRat
  rw [← sumListRat_map_mul_left]
  apply sumListRat_map_ext
  intro i _
  rw [← sumListRat_map_mul_left]
  apply sumListRat_map_ext
  intro j _
  calc signRat (ε i) * (c * A i j) * signRat (δ j)
      = (signRat (ε i) * c) * A i j * signRat (δ j) := by rw [← Rat.mul_assoc (signRat (ε i)) c]
    _ = (c * signRat (ε i)) * A i j * signRat (δ j) := by rw [Rat.mul_comm (signRat (ε i)) c]
    _ = c * (signRat (ε i) * A i j * signRat (δ j)) := by
          rw [Rat.mul_assoc c (signRat (ε i)) (A i j),
              Rat.mul_assoc c (signRat (ε i) * A i j)]

theorem bilinSignRat_conjLR {n : Nat} (ε δ σ τ : SignVec n) (A : Mat Rat n) :
    bilinSignRat ε (conjLRRat σ τ A) δ =
      bilinSignRat (mulSign ε σ) A (mulSign δ τ) := by
  unfold bilinSignRat conjLRRat
  apply sumFinRat_map_ext n
  intro i
  apply sumFinRat_map_ext n
  intro j
  rw [signRat_mulSign ε σ i, signRat_mulSign δ τ j, rat_sign_quad,
      Rat.mul_comm (signRat (τ j)) (signRat (δ j))]

/-- `‖·‖_{∞→1}` is a genuine left-right `(D_σ, D_τ)`-invariant matrix seminorm! -/
def infToOneSeminorm (n : Nat) : LRSignInvSeminorm n where
  val := infToOneRat
  nonneg := fun A =>
    maxListRat_nonneg (fun y hy => by
      rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
      exact Rat.abs_nonneg)
  zero_val := by
    unfold infToOneRat
    apply Rat.le_antisymm
    · apply maxListRat_le_of_forall Rat.le_refl
      intro y hy
      rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
      rw [bilinSignRat_zero, rat_abs_zero]
      exact Rat.le_refl
    · exact maxListRat_nonneg (fun y hy => by
        rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
        exact Rat.abs_nonneg)
  add_le := fun A B => by
    unfold infToOneRat
    have h1 : maxListRat ((signPairs n).map (fun p => (bilinSignRat p.1 (addMatRat A B) p.2).abs)) ≤
        maxListRat ((signPairs n).map (fun p => (bilinSignRat p.1 A p.2).abs + (bilinSignRat p.1 B p.2).abs)) := by
      apply maxListRat_map_le_map
      · intro p _
        rw [bilinSignRat_add]
        exact rat_abs_add_le _ _
      · intro p _
        have hsum := rat_add_le_add (Rat.abs_nonneg (x := bilinSignRat p.1 A p.2))
                                    (Rat.abs_nonneg (x := bilinSignRat p.1 B p.2))
        rw [Rat.add_zero] at hsum
        exact hsum
    have h2 := maxListRat_map_add_le (signPairs n)
      (fun p => (bilinSignRat p.1 A p.2).abs)
      (fun p => (bilinSignRat p.1 B p.2).abs)
      (fun _ _ => Rat.abs_nonneg)
      (fun _ _ => Rat.abs_nonneg)
    exact Rat.le_trans h1 h2
  scale_abs := fun c A => by
    unfold infToOneRat
    rw [← maxListRat_map_scale _ c.abs Rat.abs_nonneg]
    congr 1
    apply List.map_congr_left
    intro p _
    rw [bilinSignRat_scale, rat_abs_mul]
  lr_sign_inv_eq := fun σ τ A => by
    unfold infToOneRat
    apply Rat.le_antisymm
    · apply maxListRat_le_of_forall
      · exact maxListRat_nonneg (fun y hy => by
          rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
          exact Rat.abs_nonneg)
      · intro y hy
        rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
        rw [bilinSignRat_conjLR]
        exact le_maxListRat_of_mem
          (List.mem_map.mpr ⟨(mulSign p.1 σ, mulSign p.2 τ),
            signPairs_mem n _ _, rfl⟩)
    · apply maxListRat_le_of_forall
      · exact maxListRat_nonneg (fun y hy => by
          rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
          exact Rat.abs_nonneg)
      · intro y hy
        rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
        have hback : bilinSignRat (mulSign p.1 σ) (conjLRRat σ τ A) (mulSign p.2 τ) =
            bilinSignRat p.1 A p.2 := by
          rw [bilinSignRat_conjLR]
          have h1 : mulSign (mulSign p.1 σ) σ = p.1 := by
            funext i; unfold mulSign; cases p.1 i <;> cases σ i <;> rfl
          have h2 : mulSign (mulSign p.2 τ) τ = p.2 := by
            funext i; unfold mulSign; cases p.2 i <;> cases τ i <;> rfl
          rw [h1, h2]
        rw [← hback]
        exact le_maxListRat_of_mem
          (List.mem_map.mpr ⟨(mulSign p.1 σ, mulSign p.2 τ),
            signPairs_mem n _ _, rfl⟩)

/-- Exact evaluation: `‖I_n‖_{∞→1} = n`. -/
theorem infToOneRat_idMat (n : Nat) : infToOneRat (idMatRat n) = (n : Rat) := by
  have hbilin : ∀ ε δ : SignVec n,
      bilinSignRat ε (idMatRat n) δ = sumFinRat n (fun i => signRat (ε i) * signRat (δ i)) := by
    intro ε δ
    unfold bilinSignRat idMatRat
    apply sumFinRat_map_ext n
    intro i
    rw [sumFinRat_map_ext n (g := fun j => if i = j then signRat (ε i) * signRat (δ i) else 0)]
    · exact sumFinRat_ite_eq_right n i _
    · intro j
      by_cases h : i = j
      · subst h; simp
      · simp [h, Rat.mul_zero, Rat.zero_mul]
  apply Rat.le_antisymm
  · unfold infToOneRat
    apply maxListRat_le_of_forall (rat_natCast_nonneg n)
    intro y hy
    rcases List.mem_map.mp hy with ⟨p, _, rfl⟩
    rw [hbilin]
    calc (sumFinRat n (fun i => signRat (p.1 i) * signRat (p.2 i))).abs
        ≤ sumFinRat n (fun i => (signRat (p.1 i) * signRat (p.2 i)).abs) :=
            sumListRat_abs_le (finList n) _
      _ = sumFinRat n (fun _ => (1 : Rat)) := by
            apply sumFinRat_map_ext n
            intro i
            rw [rat_abs_mul, signRat_abs, signRat_abs, Rat.mul_one]
      _ = (n : Rat) := by rw [sumFinRat_const, Rat.mul_one]
  · have hplus : bilinSignRat (allPlus n) (idMatRat n) (allPlus n) = (n : Rat) := by
      rw [hbilin]
      rw [sumFinRat_map_ext n (g := fun _ => (1 : Rat)) (fun i => by simp [allPlus])]
      rw [sumFinRat_const, Rat.mul_one]
    have hnn : (n : Rat) = (bilinSignRat (allPlus n) (idMatRat n) (allPlus n)).abs := by
      rw [hplus, rat_abs_of_nonneg (rat_natCast_nonneg n)]
    rw [hnn]
    exact le_maxListRat_of_mem
      (List.mem_map.mpr ⟨(allPlus n, allPlus n), signPairs_mem n _ _, rfl⟩)

/--
  **Unconditional concrete norm lock:**
  For every diagonal-1 matrix `A` over `Rat`, `‖A‖_{∞→1} ≥ n`.
-/
theorem infToOne_ge_n_of_diagOne {n : Nat} (A : Mat Rat n) (h : IsDiagOneRat A) :
    (n : Rat) ≤ infToOneRat A := by
  have := lr_seminorm_id_le_of_diagOne (infToOneSeminorm n) A h
  change infToOneRat (idMatRat n) ≤ infToOneRat A at this
  rw [infToOneRat_idMat] at this
  exact this

end ConcreteNorms

/-! ## 8. Concrete Sanity Checks (`n = 3` kernel reduction & `C_7` witness) -/

section ConcreteExamples

/-- Non-symmetric diagonal-1 integer `3×3` matrix for direct kernel-reduced check. -/
def exMat3 : Mat Int 3
  | 0, 0 => 1 | 0, 1 => 3  | 0, 2 => -2
  | 1, 0 => 5 | 1, 1 => 1  | 1, 2 => 7
  | 2, 0 => -4 | 2, 1 => 1 | 2, 2 => 1

theorem exMat3_diagOne : IsDiagOneInt exMat3 := by
  intro i
  match i with
  | ⟨0, _⟩ => rfl
  | ⟨1, _⟩ => rfl
  | ⟨2, _⟩ => rfl

/-- Direct kernel-reduced check: `∑_{σ ∈ {±1}^3} D_σ exMat3 D_σ = 8 · I_3`. -/
theorem exMat3_pinchSum_kernel (i j : Fin 3) :
    pinchSumInt exMat3 i j = scaleMatInt 8 (idMatInt 3) i j := by
  match i, j with
  | ⟨0, _⟩, ⟨0, _⟩ => rfl | ⟨0, _⟩, ⟨1, _⟩ => rfl | ⟨0, _⟩, ⟨2, _⟩ => rfl
  | ⟨1, _⟩, ⟨0, _⟩ => rfl | ⟨1, _⟩, ⟨1, _⟩ => rfl | ⟨1, _⟩, ⟨2, _⟩ => rfl
  | ⟨2, _⟩, ⟨0, _⟩ => rfl | ⟨2, _⟩, ⟨1, _⟩ => rfl | ⟨2, _⟩, ⟨2, _⟩ => rfl

/-- Concrete `C_7` fitting matrix: `I_7 + A_{C_7}` over `Rat`. -/
def exC7Mat : Mat Rat 7 :=
  fun i j => if i = j then 1 else if C7.adj i j then 1 else 0

theorem exC7Mat_fits : FitsGraph C7 exC7Mat := by
  constructor
  · intro i; simp [exC7Mat]
  · intro i j hne hadj; simp [exC7Mat, hne, hadj]

/-- `P(I_7 + A_{C_7}) = I_7` and every normalized `D_σ`-invariant norm is `≥ 7`. -/
theorem exC7Mat_pinch : pinchRat exC7Mat = idMatRat 7 :=
  bucket33_haemers_pinch C7 exC7Mat exC7Mat_fits

theorem exC7Mat_infToOne_ge_7 : (7 : Rat) ≤ infToOneRat exC7Mat :=
  infToOne_ge_n_of_diagOne exC7Mat exC7Mat_fits.toDiagOne

theorem exC7Mat_entryL1_ge_7 : (7 : Rat) ≤ entryL1Rat exC7Mat :=
  entryL1_ge_n_of_diagOne exC7Mat exC7Mat_fits.toDiagOne

end ConcreteExamples

end Bucket33Pinching

/-! ## Axiom Certification -/

#print axioms Bucket33Pinching.allSigns_length
#print axioms Bucket33Pinching.allSigns_mem
#print axioms Bucket33Pinching.allSigns_nodup
#print axioms Bucket33Pinching.sum_signInt_pair
#print axioms Bucket33Pinching.sum_signRat_pair
#print axioms Bucket33Pinching.diagSignInt_mul_self
#print axioms Bucket33Pinching.diagSignRat_mul_self
#print axioms Bucket33Pinching.conjSignInt_eq_mul
#print axioms Bucket33Pinching.conjSignRat_eq_mul
#print axioms Bucket33Pinching.pinchSumInt_eq_diag
#print axioms Bucket33Pinching.pinchSumInt_diagOne
#print axioms Bucket33Pinching.pinchSumRat_eq_diag
#print axioms Bucket33Pinching.pinchRat_eq_diag
#print axioms Bucket33Pinching.pinchRat_diagOne
#print axioms Bucket33Pinching.pinchRat_idempotent
#print axioms Bucket33Pinching.pinchRat_selfAdjoint
#print axioms Bucket33Pinching.pinchRat_castMat_diagOne
#print axioms Bucket33Pinching.pinch_contractive
#print axioms Bucket33Pinching.id_le_of_diagOne
#print axioms Bucket33Pinching.seminorm_id_le_of_diagOne
#print axioms Bucket33Pinching.lr_seminorm_id_le_of_diagOne
#print axioms Bucket33Pinching.id_le_of_diagOne_int
#print axioms Bucket33Pinching.ge_n_of_diagOne
#print axioms Bucket33Pinching.ge_n_of_trace_dom
#print axioms Bucket33Pinching.ge_n_of_dual_id
#print axioms Bucket33Pinching.bucket33_haemers_lock
#print axioms Bucket33Pinching.bucket33_C5_lock
#print axioms Bucket33Pinching.bucket33_C7_lock
#print axioms Bucket33Pinching.entryL1Rat_idMat
#print axioms Bucket33Pinching.entryL1_ge_n_of_diagOne
#print axioms Bucket33Pinching.infToOneRat_idMat
#print axioms Bucket33Pinching.infToOne_ge_n_of_diagOne
#print axioms Bucket33Pinching.exMat3_pinchSum_kernel
#print axioms Bucket33Pinching.exC7Mat_pinch
#print axioms Bucket33Pinching.exC7Mat_infToOne_ge_7
#print axioms Bucket33Pinching.exC7Mat_entryL1_ge_7

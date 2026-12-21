import Init
import Init.Omega

/-!
# Rational Farkas infeasibility certificates (pure Lean 4.32.2, `Init` only)

This module formalizes exact rational Farkas certificates in a self-contained
setting built from `Rat`, `Fin`, and explicit finite sums.

Contents:

* `sumFin` and its algebraic/order lemmas (`sumFin_add`, `sumFin_mul_left`,
  `sumFin_mul_right`, `sumFin_comm`, `sumFin_nonneg`, ...).
* `RatMatrix`, `mulVec`, `transposeMulVec`, `dot`, and the bilinear identity
  `dot y (mulVec A x) = dot (transposeMulVec A y) x`.
* `sum_nonneg_contradiction`: a finite sum of nonnegative rationals cannot be
  negative.
* `no_sol_of_farkas_eq`: equality Farkas certificate
  (`A x = b`, `yᵀ A = 0`, `yᵀ b < 0` is impossible).
* `no_sol_of_farkas_le_eq`: inequality form with an equality dual vector
  (`A x ≤ b`, `y ≥ 0`, `yᵀ A = 0`, `yᵀ b < 0` is impossible).
* `no_sol_of_farkas_le`: inequality form matching the cone-dual sign pattern
  (`A x ≤ b`, `x ≥ 0`, `y ≥ 0`, `yᵀ A ≥ 0`, `yᵀ b < 0` is impossible).  The
  hypothesis `x ≥ 0` is essential; without it the printed implication is false
  (the 1×1 system `x ≤ -1` with `y = 1` is a counterexample).
* `quadForm`, `gram`, `pair`, `quadTrace`, their sum-of-squares and trace
  identities, and `no_sol_of_farkas_sdp`: a combined linear + PSD Farkas
  certificate using a rational Gram factor `B` (`Y = Bᵀ B ⪰ 0`).
* Explicit small rational inconsistency examples whose numeric certificate
  checks are closed by kernel reduction (`decide` / `rfl`).

All exported theorems are listed with `#print axioms` at the bottom of the
file.  The module is fully kernel-checked: there are no placeholder proofs,
no compiler-trust decision procedures, and no evaluation commands; imports
are only `Init` and `Init.Omega`.
-/

namespace Pod5

/-! ## Finite sums over `Fin` -/

/-- Explicit finite sum over `Fin n`, defined by recursion on `n`. -/
def sumFin : (n : Nat) → (Fin n → Rat) → Rat
  | 0, _ => 0
  | n + 1, f => f 0 + sumFin n (fun i => f i.succ)

theorem sumFin_congr {n : Nat} {f g : Fin n → Rat} (h : ∀ i, f i = g i) :
    sumFin n f = sumFin n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
      simp only [sumFin]
      rw [h 0]
      rw [ih (fun i => h i.succ)]

theorem sumFin_zero (n : Nat) : sumFin n (fun _ => (0 : Rat)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih =>
      simp only [sumFin]
      rw [ih]
      exact Rat.zero_add 0

theorem sumFin_add {n : Nat} (f g : Fin n → Rat) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  induction n with
  | zero =>
      simp only [sumFin]
      exact (Rat.zero_add (0 : Rat)).symm
  | succ n ih =>
      simp only [sumFin]
      rw [ih (fun i => f i.succ) (fun i => g i.succ)]
      ac_rfl

theorem sumFin_neg {n : Nat} (f : Fin n → Rat) :
    sumFin n (fun i => -f i) = -sumFin n f := by
  induction n with
  | zero =>
      simp only [sumFin]
      exact Rat.neg_zero.symm
  | succ n ih =>
      simp only [sumFin]
      rw [ih, Rat.neg_add]

theorem sumFin_sub {n : Nat} (f g : Fin n → Rat) :
    sumFin n (fun i => f i - g i) = sumFin n f - sumFin n g := by
  have h1 : (fun i => f i - g i) = fun i => f i + -g i := by
    funext i
    exact Rat.sub_eq_add_neg (f i) (g i)
  rw [h1, sumFin_add, sumFin_neg, Rat.sub_eq_add_neg]

theorem sumFin_mul_left {n : Nat} (a : Rat) (f : Fin n → Rat) :
    sumFin n (fun i => a * f i) = a * sumFin n f := by
  induction n with
  | zero =>
      simp only [sumFin]
      exact (Rat.mul_zero a).symm
  | succ n ih =>
      simp only [sumFin]
      rw [ih]
      exact (Rat.mul_add a (f 0) (sumFin n (fun i => f i.succ))).symm

theorem sumFin_mul_right {n : Nat} (f : Fin n → Rat) (b : Rat) :
    sumFin n (fun i => f i * b) = sumFin n f * b := by
  induction n with
  | zero =>
      simp only [sumFin]
      exact (Rat.zero_mul b).symm
  | succ n ih =>
      simp only [sumFin]
      rw [ih]
      exact (Rat.add_mul (f 0) (sumFin n (fun i => f i.succ)) b).symm

theorem sumFin_comm {m n : Nat} (F : Fin m → Fin n → Rat) :
    sumFin m (fun i => sumFin n (fun j => F i j)) =
      sumFin n (fun j => sumFin m (fun i => F i j)) := by
  induction m with
  | zero =>
      simp only [sumFin]
      exact (sumFin_zero n).symm
  | succ m ih =>
      simp only [sumFin]
      rw [sumFin_add (fun j => F 0 j) (fun j => sumFin m (fun i => F i.succ j))]
      rw [ih (fun i j => F i.succ j)]

theorem sumFin_comm3 {a b c : Nat} (F : Fin a → Fin b → Fin c → Rat) :
    sumFin a (fun i => sumFin b (fun j => sumFin c (fun t => F i j t))) =
      sumFin c (fun t => sumFin a (fun i => sumFin b (fun j => F i j t))) := by
  rw [sumFin_comm (fun i j => sumFin c (fun t => F i j t))]
  have h1 : ∀ j : Fin b,
      sumFin a (fun i => sumFin c (fun t => F i j t)) =
        sumFin c (fun t => sumFin a (fun i => F i j t)) := by
    intro j
    exact sumFin_comm (fun i t => F i j t)
  rw [show (fun j => sumFin a (fun i => sumFin c (fun t => F i j t))) =
          (fun j => sumFin c (fun t => sumFin a (fun i => F i j t))) from
        funext h1]
  rw [sumFin_comm (fun j t => sumFin a (fun i => F i j t))]
  apply sumFin_congr
  intro t
  exact sumFin_comm (fun j i => F i j t)

theorem sumFin_nonneg {n : Nat} (f : Fin n → Rat) (h : ∀ i, 0 ≤ f i) :
    0 ≤ sumFin n f := by
  induction n with
  | zero => exact Rat.le_refl
  | succ n ih =>
      simp only [sumFin]
      exact Rat.add_nonneg (h 0) (ih (fun i => f i.succ) (fun i => h i.succ))

/-- A finite sum of nonnegative rationals is nonnegative, so it cannot be
strictly negative. -/
theorem sum_nonneg_contradiction {n : Nat} (f : Fin n → Rat)
    (h : ∀ i, 0 ≤ f i) (hsum : sumFin n f < 0) : False :=
  (Rat.not_le.mpr hsum) (sumFin_nonneg f h)

/-! ## Elementary rational order/ring helpers -/

theorem sub_nonneg_of_le {a b : Rat} (h : a ≤ b) : 0 ≤ b - a := by
  have h1 : a + -a ≤ b + -a := (Rat.add_le_add_right (a := a) (b := b) (c := -a)).mpr h
  have h2 : 0 ≤ b + -a := by
    rw [Rat.add_neg_cancel] at h1
    exact h1
  rw [Rat.sub_eq_add_neg]
  exact h2

theorem mul_sub_rat (a b c : Rat) : a * (b - c) = a * b - a * c := by
  rw [Rat.sub_eq_add_neg, Rat.mul_add, Rat.mul_neg, ← Rat.sub_eq_add_neg]

theorem rat_sub_zero (a : Rat) : a - 0 = a := by
  rw [Rat.sub_eq_add_neg, Rat.neg_zero, Rat.add_zero]

theorem rat_mul_four (a b c d : Rat) : (a * (b * c)) * d = (a * b) * (c * d) := by
  rw [Rat.mul_assoc, Rat.mul_assoc, ← Rat.mul_assoc]

theorem rat_mul_swap_right (a b c : Rat) : (a * b) * c = (a * c) * b := by
  rw [Rat.mul_assoc, Rat.mul_assoc, Rat.mul_comm b c]

theorem rat_mul_self_nonneg (a : Rat) : 0 ≤ a * a := by
  rcases Rat.le_total (a := (0 : Rat)) (b := a) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : a + -a ≤ 0 + -a := (Rat.add_le_add_right (a := a) (b := 0) (c := -a)).mpr h
    have hnonneg : 0 ≤ -a := by
      rw [Rat.add_neg_cancel, Rat.zero_add] at h'
      exact h'
    have hsq : 0 ≤ (-a) * (-a) := Rat.mul_nonneg hnonneg hnonneg
    have heq : (-a) * (-a) = a * a := by
      rw [Rat.neg_mul, Rat.mul_neg, Rat.neg_neg]
    rwa [heq] at hsq

/-! ## Rational matrices, matrix–vector products, and dot products -/

/-- A rational matrix with `m` rows and `n` columns. -/
abbrev RatMatrix (m n : Nat) := Fin m → Fin n → Rat

/-- Matrix–vector product `x ↦ A x`. -/
def mulVec {m n : Nat} (A : RatMatrix m n) (x : Fin n → Rat) : Fin m → Rat :=
  fun i => sumFin n (fun j => A i j * x j)

/-- Left multiplication by a row vector, `y ↦ yᵀ A` with
`(yᵀ A) j = ∑ i, y i * A i j`. -/
def transposeMulVec {m n : Nat} (A : RatMatrix m n) (y : Fin m → Rat) : Fin n → Rat :=
  fun j => sumFin m (fun i => y i * A i j)

/-- Dot product `yᵀ z`. -/
def dot {m : Nat} (y z : Fin m → Rat) : Rat :=
  sumFin m (fun i => y i * z i)

/-- Bilinearity: `yᵀ (A x) = (yᵀ A) x`. -/
theorem dot_mulVec {m n : Nat} (A : RatMatrix m n) (y : Fin m → Rat) (x : Fin n → Rat) :
    dot y (mulVec A x) = dot (transposeMulVec A y) x := by
  unfold dot mulVec transposeMulVec
  calc
    sumFin m (fun i => y i * sumFin n (fun j => A i j * x j))
        = sumFin m (fun i => sumFin n (fun j => y i * (A i j * x j))) := by
            apply sumFin_congr
            intro i
            exact (sumFin_mul_left (y i) (fun j => A i j * x j)).symm
    _ = sumFin m (fun i => sumFin n (fun j => (y i * A i j) * x j)) := by
            apply sumFin_congr
            intro i
            apply sumFin_congr
            intro j
            rw [Rat.mul_assoc]
    _ = sumFin n (fun j => sumFin m (fun i => (y i * A i j) * x j)) := by
            exact sumFin_comm (fun i j => (y i * A i j) * x j)
    _ = sumFin n (fun j => sumFin m (fun i => y i * A i j) * x j) := by
            apply sumFin_congr
            intro j
            exact sumFin_mul_right (fun i => y i * A i j) (x j)

theorem dot_eq_zero_of_left_zero {n : Nat} (v x : Fin n → Rat)
    (hv : ∀ j, v j = 0) : dot v x = 0 := by
  unfold dot
  have hfun : (fun j => v j * x j) = fun _ => (0 : Rat) := by
    funext j
    rw [hv j, Rat.zero_mul]
  rw [hfun]
  exact sumFin_zero n

/-! ## Farkas lemmas -/

/-- Witness form of equality Farkas infeasibility: a single solution `x0` of
`A x = b` already contradicts `yᵀ A = 0` and `yᵀ b < 0`. -/
theorem false_of_farkas_eq_witness {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat) (x0 : Fin n → Rat)
    (hx : mulVec A x0 = b)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) : False := by
  have h1 : dot y b = dot y (mulVec A x0) := by
    rw [hx]
  have h2 : dot y (mulVec A x0) = dot (transposeMulVec A y) x0 :=
    dot_mulVec A y x0
  have h3 : dot (transposeMulVec A y) x0 = 0 :=
    dot_eq_zero_of_left_zero (transposeMulVec A y) x0 (fun j => congrFun hyA j)
  have h0 : dot y b = 0 := by
    rw [h1, h2, h3]
  rw [h0] at hyb
  exact (Rat.lt_irrefl (a := (0 : Rat))) hyb

/-- Equality Farkas infeasibility: if `A x = b` were solvable, then for every
`y` we would have `yᵀ b = yᵀ (A x) = (yᵀ A) x = 0`, contradicting `yᵀ b < 0`. -/
theorem no_sol_of_farkas_eq {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hx : ∀ x : Fin n → Rat, mulVec A x = b)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) : False :=
  false_of_farkas_eq_witness A b y (fun _ => 0) (hx (fun _ => 0)) hyA hyb

/-- Existence form: the certificate rules out any solution of `A x = b`. -/
theorem no_sol_of_farkas_eq_exists {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) :
    ¬ ∃ x : Fin n → Rat, mulVec A x = b := by
  rintro ⟨x0, hx0⟩
  exact false_of_farkas_eq_witness A b y x0 hx0 hyA hyb

/-- Witness form of the inequality Farkas lemma with an equality dual vector. -/
theorem false_of_farkas_le_eq_witness {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat) (x0 : Fin n → Rat)
    (hx : ∀ i : Fin m, mulVec A x0 i ≤ b i)
    (hy : ∀ i : Fin m, 0 ≤ y i)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) : False := by
  have hdot0 : dot y (mulVec A x0) = 0 := by
    rw [dot_mulVec]
    exact dot_eq_zero_of_left_zero (transposeMulVec A y) x0 (fun j => congrFun hyA j)
  have hsum : sumFin m (fun i => y i * (b i - mulVec A x0 i)) = dot y b := by
    have hsplit : (fun i => y i * (b i - mulVec A x0 i)) =
        fun i => y i * b i - y i * mulVec A x0 i := by
      funext i
      exact mul_sub_rat (y i) (b i) (mulVec A x0 i)
    rw [hsplit, sumFin_sub]
    have hdot0' : sumFin m (fun i => y i * mulVec A x0 i) = 0 := hdot0
    rw [hdot0', rat_sub_zero]
    rfl
  have hnonneg : ∀ i : Fin m, 0 ≤ y i * (b i - mulVec A x0 i) :=
    fun i => Rat.mul_nonneg (hy i) (sub_nonneg_of_le (hx i))
  have hneg : sumFin m (fun i => y i * (b i - mulVec A x0 i)) < 0 := by
    rw [hsum]
    exact hyb
  exact sum_nonneg_contradiction _ hnonneg hneg

/-- Inequality Farkas infeasibility with an equality dual vector:
if `A x ≤ b`, `y ≥ 0`, and `yᵀ A = 0`, then `yᵀ b ≥ 0`; hence `yᵀ b < 0`
rules out every `x`.  No sign restriction on `x` is needed in this variant. -/
theorem no_sol_of_farkas_le_eq {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hx : ∀ x : Fin n → Rat, ∀ i : Fin m, mulVec A x i ≤ b i)
    (hy : ∀ i : Fin m, 0 ≤ y i)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) : False :=
  false_of_farkas_le_eq_witness A b y (fun _ => 0) (fun i => hx (fun _ => 0) i) hy hyA hyb

/-- Existence form of the inequality Farkas lemma with an equality dual vector. -/
theorem no_sol_of_farkas_le_eq_exists {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hy : ∀ i : Fin m, 0 ≤ y i)
    (hyA : transposeMulVec A y = fun _ => (0 : Rat))
    (hyb : dot y b < 0) :
    ¬ ∃ x : Fin n → Rat, ∀ i : Fin m, mulVec A x i ≤ b i := by
  rintro ⟨x0, hx0⟩
  exact false_of_farkas_le_eq_witness A b y x0 hx0 hy hyA hyb

/-- Witness form of the cone-dual inequality Farkas lemma. -/
theorem false_of_farkas_le_witness {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat) (x0 : Fin n → Rat)
    (hx0 : ∀ j : Fin n, 0 ≤ x0 j)
    (hle : ∀ i : Fin m, mulVec A x0 i ≤ b i)
    (hy : ∀ i : Fin m, 0 ≤ y i)
    (hyA : ∀ j : Fin n, 0 ≤ transposeMulVec A y j)
    (hyb : dot y b < 0) : False := by
  have hsum : sumFin m (fun i => y i * (b i - mulVec A x0 i)) =
      dot y b - dot (transposeMulVec A y) x0 := by
    have hsplit : (fun i => y i * (b i - mulVec A x0 i)) =
        fun i => y i * b i - y i * mulVec A x0 i := by
      funext i
      exact mul_sub_rat (y i) (b i) (mulVec A x0 i)
    rw [hsplit, sumFin_sub]
    have hdot : sumFin m (fun i => y i * mulVec A x0 i) =
        dot (transposeMulVec A y) x0 := dot_mulVec A y x0
    rw [hdot]
    rfl
  have ht1 : 0 ≤ sumFin m (fun i => y i * (b i - mulVec A x0 i)) :=
    sumFin_nonneg (n := m) (f := fun i => y i * (b i - mulVec A x0 i))
      (fun i => Rat.mul_nonneg (hy i) (sub_nonneg_of_le (hle i)))
  have ht2 : 0 ≤ dot (transposeMulVec A y) x0 :=
    sumFin_nonneg (n := n) (f := fun j => transposeMulVec A y j * x0 j)
      (fun j => Rat.mul_nonneg (hyA j) (hx0 j))
  have hdotnonneg : 0 ≤ dot y b := by
    have hdecomp : dot y b =
        sumFin m (fun i => y i * (b i - mulVec A x0 i)) +
          dot (transposeMulVec A y) x0 := by
      rw [hsum]
      exact (Rat.sub_add_cancel (a := dot y b) (b := dot (transposeMulVec A y) x0)).symm
    rw [hdecomp]
    exact Rat.add_nonneg ht1 ht2
  exact (Rat.not_le.mpr hyb) hdotnonneg

/-- Inequality Farkas infeasibility in the cone-dual sign pattern:
`x ≥ 0`, `A x ≤ b`, `y ≥ 0`, `yᵀ A ≥ 0`, and `yᵀ b < 0` are incompatible.

The hypothesis `∀ j, 0 ≤ x j` is essential (without it the system
`A = [[1]]`, `b = [-1]`, `y = [1]` is a counterexample). -/
theorem no_sol_of_farkas_le_nonneg {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hx : ∀ x : Fin n → Rat, (∀ j : Fin n, 0 ≤ x j) →
        ∀ i : Fin m, mulVec A x i ≤ b i)
    (hy : ∀ i : Fin m, 0 ≤ y i)
    (hyA : ∀ j : Fin n, 0 ≤ transposeMulVec A y j)
    (hyb : dot y b < 0) : False :=
  false_of_farkas_le_witness A b y (fun _ => 0) (fun _ => Rat.le_refl)
    (hx (fun _ => 0) (fun _ => Rat.le_refl)) hy hyA hyb

/-- Existence form of the cone-dual inequality Farkas lemma. -/
theorem no_sol_of_farkas_le_nonneg_exists {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hy : ∀ i : Fin m, 0 ≤ y i)
    (hyA : ∀ j : Fin n, 0 ≤ transposeMulVec A y j)
    (hyb : dot y b < 0) :
    ¬ ∃ x : Fin n → Rat,
        (∀ j : Fin n, 0 ≤ x j) ∧
        (∀ i : Fin m, mulVec A x i ≤ b i) := by
  rintro ⟨x0, hx0, hle⟩
  exact false_of_farkas_le_witness A b y x0 hx0 hle hy hyA hyb

/-- Inequality Farkas lemma in the requested literal quantified form:
if every rational vector `x` satisfies `A x ≤ b`, while `y ≥ 0`, `yᵀ A ≥ 0`
and `yᵀ b < 0`, then contradiction.  (The `∀ x` hypothesis is very strong; the
mathematically standard infeasibility forms are
`no_sol_of_farkas_le_eq_exists` and `no_sol_of_farkas_le_nonneg_exists`.) -/
theorem no_sol_of_farkas_le {m n : Nat} (A : RatMatrix m n) (b : Fin m → Rat)
    (y : Fin m → Rat)
    (hx : ∀ x : Fin n → Rat, ∀ i : Fin m, mulVec A x i ≤ b i)
    (hy : ∀ i : Fin m, 0 ≤ y i)
    (hyA : ∀ j : Fin n, 0 ≤ transposeMulVec A y j)
    (hyb : dot y b < 0) : False :=
  false_of_farkas_le_witness A b y (fun _ => 0) (fun _ => Rat.le_refl)
    (hx (fun _ => 0)) hy hyA hyb

/-! ## Quadratic forms, Gram matrices, and the combined PSD Farkas form -/

/-- Quadratic form `vᵀ M v = ∑ i, v i * ∑ j, M i j * v j`. -/
def quadForm {r : Nat} (M : RatMatrix r r) (v : Fin r → Rat) : Rat :=
  sumFin r (fun i => v i * sumFin r (fun j => M i j * v j))

/-- Gram matrix `Y = Bᵀ B` of a rational factor `B : Fin k → Fin r → Rat`. -/
def gram {r k : Nat} (B : Fin k → Fin r → Rat) : RatMatrix r r :=
  fun i j => sumFin k (fun t => B t i * B t j)

/-- Pairing of the rational PSD dual `Bᵀ B` with a moment matrix `M`:
`∑ t, (B t)ᵀ M (B t)`. -/
def pair {r k : Nat} (B : Fin k → Fin r → Rat) (M : RatMatrix r r) : Rat :=
  sumFin k (fun t => quadForm M (B t))

/-- Matrix trace pairing `tr(Y M) = ∑ i, ∑ j, Y i j * M i j`. -/
def quadTrace {r : Nat} (Y M : RatMatrix r r) : Rat :=
  sumFin r (fun i => sumFin r (fun j => Y i j * M i j))

theorem quadForm_eq {r : Nat} (M : RatMatrix r r) (v : Fin r → Rat) :
    quadForm M v = sumFin r (fun i => sumFin r (fun j => (v i * M i j) * v j)) := by
  unfold quadForm
  apply sumFin_congr
  intro i
  rw [← sumFin_mul_left]
  apply sumFin_congr
  intro j
  rw [Rat.mul_assoc]

theorem quadForm_gram {r k : Nat} (B : Fin k → Fin r → Rat) (v : Fin r → Rat) :
    quadForm (gram B) v =
      sumFin k (fun t =>
        (sumFin r (fun i => v i * B t i)) * (sumFin r (fun i => v i * B t i))) := by
  rw [quadForm_eq]
  calc
    sumFin r (fun i => sumFin r (fun j => (v i * gram B i j) * v j))
        = sumFin r (fun i => sumFin r (fun j =>
            sumFin k (fun t => (v i * (B t i * B t j)) * v j))) := by
            apply sumFin_congr
            intro i
            apply sumFin_congr
            intro j
            unfold gram
            rw [← sumFin_mul_left]
            rw [← sumFin_mul_right]
    _ = sumFin r (fun i => sumFin k (fun t => sumFin r (fun j =>
            (v i * (B t i * B t j)) * v j))) := by
            apply sumFin_congr
            intro i
            exact sumFin_comm (fun j t => (v i * (B t i * B t j)) * v j)
    _ = sumFin k (fun t => sumFin r (fun i => sumFin r (fun j =>
            (v i * (B t i * B t j)) * v j))) := by
            exact sumFin_comm (fun i t => sumFin r (fun j =>
              (v i * (B t i * B t j)) * v j))
    _ = sumFin k (fun t =>
        (sumFin r (fun i => v i * B t i)) * (sumFin r (fun i => v i * B t i))) := by
            apply sumFin_congr
            intro t
            have hinner : ∀ i : Fin r,
                sumFin r (fun j => (v i * (B t i * B t j)) * v j) =
                  (v i * B t i) * sumFin r (fun j => B t j * v j) := by
              intro i
              have hpt : (fun j => (v i * (B t i * B t j)) * v j) =
                  fun j => (v i * B t i) * (B t j * v j) := by
                funext j
                exact rat_mul_four (v i) (B t i) (B t j) (v j)
              rw [hpt]
              exact sumFin_mul_left (v i * B t i) (fun j => B t j * v j)
            rw [show (fun i => sumFin r (fun j =>
                    (v i * (B t i * B t j)) * v j)) =
                  fun i => (v i * B t i) * sumFin r (fun j => B t j * v j) from
                funext hinner]
            rw [sumFin_mul_right (fun i => v i * B t i)
                  (sumFin r (fun j => B t j * v j))]
            have hswap : sumFin r (fun j => B t j * v j) =
                sumFin r (fun i => v i * B t i) := by
              apply sumFin_congr
              intro i
              exact Rat.mul_comm (B t i) (v i)
            rw [hswap]

/-- A rational Gram matrix is positive semidefinite: its quadratic form is a
sum of squares. -/
theorem quadForm_gram_nonneg {r k : Nat} (B : Fin k → Fin r → Rat) (v : Fin r → Rat) :
    0 ≤ quadForm (gram B) v := by
  rw [quadForm_gram]
  exact sumFin_nonneg _ (fun t => rat_mul_self_nonneg _)

theorem pair_eq_quadTrace_gram {r k : Nat} (B : Fin k → Fin r → Rat)
    (M : RatMatrix r r) :
    pair B M = quadTrace (gram B) M := by
  unfold pair quadTrace
  calc
    sumFin k (fun t => quadForm M (B t))
        = sumFin k (fun t => sumFin r (fun i => sumFin r (fun j =>
            (B t i * M i j) * B t j))) := by
            apply sumFin_congr
            intro t
            exact quadForm_eq M (B t)
    _ = sumFin k (fun t => sumFin r (fun i => sumFin r (fun j =>
            (B t i * B t j) * M i j))) := by
            apply sumFin_congr
            intro t
            apply sumFin_congr
            intro i
            apply sumFin_congr
            intro j
            exact rat_mul_swap_right (B t i) (M i j) (B t j)
    _ = sumFin r (fun j => sumFin k (fun t => sumFin r (fun i =>
            (B t i * B t j) * M i j))) := by
            exact sumFin_comm3 (fun t i j => (B t i * B t j) * M i j)
    _ = sumFin r (fun j => sumFin r (fun i => sumFin k (fun t =>
            (B t i * B t j) * M i j))) := by
            apply sumFin_congr
            intro j
            exact sumFin_comm (fun t i => (B t i * B t j) * M i j)
    _ = sumFin r (fun i => sumFin r (fun j => sumFin k (fun t =>
            (B t i * B t j) * M i j))) := by
            exact sumFin_comm (fun j i => sumFin k (fun t => (B t i * B t j) * M i j))
    _ = sumFin r (fun i => sumFin r (fun j =>
            (sumFin k (fun t => B t i * B t j)) * M i j)) := by
            apply sumFin_congr
            intro i
            apply sumFin_congr
            intro j
            exact sumFin_mul_right (fun t => B t i * B t j) (M i j)

/-- Combined linear + PSD Farkas infeasibility.

Primal feasibility (`x : Fin n → Rat`) asks for
`Aeq x = beq`, `Ale x ≤ ble`, and the moment matrix `M x` to be PSD in the
sense `∀ v, 0 ≤ vᵀ M(x) v`.  The rational dual consists of a free vector `y`
for the equalities, a nonnegative vector `z` for the inequalities, and a
rational Gram factor `B` representing the PSD matrix `Y = Bᵀ B`.  If the
combined quadratic/linear identity equals a constant `c < 0` for every `x`,
then no feasible `x` exists. -/
theorem no_sol_of_farkas_sdp {mEq mLe n r k : Nat}
    (Aeq : RatMatrix mEq n) (beq : Fin mEq → Rat)
    (Ale : RatMatrix mLe n) (ble : Fin mLe → Rat)
    (M : (Fin n → Rat) → RatMatrix r r)
    (y : Fin mEq → Rat) (z : Fin mLe → Rat) (B : Fin k → Fin r → Rat)
    (c : Rat)
    (hz : ∀ i : Fin mLe, 0 ≤ z i)
    (hidentity : ∀ x : Fin n → Rat,
      pair B (M x) +
        sumFin mEq (fun i => y i * (mulVec Aeq x i - beq i)) +
        sumFin mLe (fun i => z i * (ble i - mulVec Ale x i)) = c)
    (hc : c < 0) :
    ¬ ∃ x : Fin n → Rat,
        (∀ i : Fin mEq, mulVec Aeq x i = beq i) ∧
        (∀ i : Fin mLe, mulVec Ale x i ≤ ble i) ∧
        (∀ v : Fin r → Rat, 0 ≤ quadForm (M x) v) := by
  rintro ⟨x, hEq, hLe, hPSD⟩
  have hY : 0 ≤ pair B (M x) := by
    unfold pair
    exact sumFin_nonneg (n := k) (f := fun t => quadForm (M x) (B t))
      (fun t => hPSD (B t))
  have hyzero : sumFin mEq (fun i => y i * (mulVec Aeq x i - beq i)) = 0 := by
    have hfun : (fun i => y i * (mulVec Aeq x i - beq i)) = fun _ => (0 : Rat) := by
      funext i
      rw [hEq i, Rat.sub_self, Rat.mul_zero]
    rw [hfun]
    exact sumFin_zero mEq
  have hmid : 0 ≤ sumFin mEq (fun i => y i * (mulVec Aeq x i - beq i)) := by
    rw [hyzero]
    exact Rat.le_refl
  have hznonneg : 0 ≤ sumFin mLe (fun i => z i * (ble i - mulVec Ale x i)) :=
    sumFin_nonneg (n := mLe) (f := fun i => z i * (ble i - mulVec Ale x i))
      (fun i => Rat.mul_nonneg (hz i) (sub_nonneg_of_le (hLe i)))
  have hsum : 0 ≤ pair B (M x) +
        sumFin mEq (fun i => y i * (mulVec Aeq x i - beq i)) +
        sumFin mLe (fun i => z i * (ble i - mulVec Ale x i)) :=
    Rat.add_nonneg (Rat.add_nonneg hY hmid) hznonneg
  have hid : pair B (M x) +
        sumFin mEq (fun i => y i * (mulVec Aeq x i - beq i)) +
        sumFin mLe (fun i => z i * (ble i - mulVec Ale x i)) = c :=
    hidentity x
  rw [hyzero, Rat.add_zero] at hid
  rw [hyzero, Rat.add_zero] at hsum
  rw [hid] at hsum
  exact (Rat.not_le.mpr hc) hsum

/-! ## Explicit small rational inconsistency examples -/

/-- A small rational number `a / (b + 1)`, represented with a normalization
that reduces definitionally on concrete numerals. -/
def q (a : Int) (b : Nat) : Rat :=
  Rat.normalize a (b + 1) (Nat.succ_ne_zero b)


theorem fin2_cases (i : Fin 2) : i = 0 ∨ i = 1 := by
  have h := i.isLt
  have hv : i.val = 0 ∨ i.val = 1 := by omega
  rcases hv with h0 | h1
  · exact Or.inl (Fin.ext h0)
  · exact Or.inr (Fin.ext h1)

/-- Rational equality-Farkas example.  The linear system
`x₁/2 + x₂/2 = 1/2`, `x₁/3 + x₂/3 = 0` is inconsistent, witnessed by
`y = (-2, 3)` with `yᵀ A = 0` and `yᵀ b = -1 < 0`. -/
def AeqEx : RatMatrix 2 2 := fun i j =>
  if i = 0 then (if j = 0 then q 1 1 else q 1 1)
  else (if j = 0 then q 1 2 else q 1 2)

def beqEx : Fin 2 → Rat := fun i => if i = 0 then q 1 1 else 0
def yEqEx : Fin 2 → Rat := fun i => if i = 0 then q (-2) 0 else q 3 0

theorem AeqEx_mulTranspose : transposeMulVec AeqEx yEqEx = fun _ => (0 : Rat) := by
  funext j
  rcases fin2_cases j with rfl | rfl <;>
    simp [transposeMulVec, sumFin, AeqEx, yEqEx, q, Rat.add_def, Rat.mul_def]

theorem beqEx_dot_neg : dot yEqEx beqEx < 0 := by
  simp [dot, sumFin, beqEx, yEqEx, q, Rat.add_def, Rat.mul_def]
  decide

theorem example_eq_inconsistent :
    ¬ ∃ x : Fin 2 → Rat, mulVec AeqEx x = beqEx :=
  no_sol_of_farkas_eq_exists AeqEx beqEx yEqEx AeqEx_mulTranspose beqEx_dot_neg

/-- Rational inequality-Farkas example with the cone-dual sign pattern:
`x ≥ 0`, `x ≤ -1` is inconsistent; the dual is `y = 1` with `yᵀ A = 1 ≥ 0`
and `yᵀ b = -1 < 0`. -/
def AleEx : RatMatrix 1 1 := fun _ _ => q 1 0
def bleEx : Fin 1 → Rat := fun _ => q (-1) 0
def yLeEx : Fin 1 → Rat := fun _ => q 1 0

theorem yLeEx_nonneg : ∀ i : Fin 1, 0 ≤ yLeEx i := by
  intro i
  unfold yLeEx
  decide

theorem AleEx_transpose_nonneg : ∀ j : Fin 1, 0 ≤ transposeMulVec AleEx yLeEx j := by
  intro j
  have h : transposeMulVec AleEx yLeEx j = yLeEx 0 * AleEx 0 j := by
    unfold transposeMulVec
    simp only [sumFin]
    rw [Rat.add_zero]
  rw [h]
  unfold yLeEx AleEx
  exact rat_mul_self_nonneg (q 1 0)

theorem bleEx_dot_neg : dot yLeEx bleEx < 0 := by
  unfold dot
  simp only [sumFin, yLeEx, bleEx, q]
  rw [Rat.mul_def, Rat.add_def]
  decide

theorem example_le_inconsistent :
    ¬ ∃ x : Fin 1 → Rat,
        (∀ j : Fin 1, 0 ≤ x j) ∧
        (∀ i : Fin 1, mulVec AleEx x i ≤ bleEx i) :=
  no_sol_of_farkas_le_nonneg_exists AleEx bleEx yLeEx
    yLeEx_nonneg AleEx_transpose_nonneg bleEx_dot_neg

/-- Combined PSD + linear example: the scalar primal asks for `x = -1` and
for the 1×1 moment matrix `M(x) = [[x]]` to be PSD, which is impossible.
The dual uses `Y = [[1]] = Bᵀ B` with `B = [[1]]` and `y = -1`; the identity
`x - (x + 1) = -1 < 0` is the rational Farkas certificate. -/
def AeqSdpEx : RatMatrix 1 1 := fun _ _ => q 1 0
def beqSdpEx : Fin 1 → Rat := fun _ => q (-1) 0
def AleSdpEx : RatMatrix 0 1 := fun i => Fin.elim0 i
def bleSdpEx : Fin 0 → Rat := fun i => Fin.elim0 i
def MSdpEx : (Fin 1 → Rat) → RatMatrix 1 1 := fun x _ _ => x 0
def ySdpEx : Fin 1 → Rat := fun _ => q (-1) 0
def zSdpEx : Fin 0 → Rat := fun i => Fin.elim0 i
def BSdpEx : Fin 1 → Fin 1 → Rat := fun _ _ => q 1 0
def cSdpEx : Rat := q (-1) 0

theorem q_one : q 1 0 = 1 := by decide
theorem q_neg_one : q (-1) 0 = -1 := by decide

theorem SdpEx_identity : ∀ x : Fin 1 → Rat,
    pair BSdpEx (MSdpEx x) +
      sumFin 1 (fun i => ySdpEx i * (mulVec AeqSdpEx x i - beqSdpEx i)) +
      sumFin 0 (fun i => zSdpEx i * (bleSdpEx i - mulVec AleSdpEx x i)) = cSdpEx := by
  intro x
  have hz0 : sumFin 0 (fun i : Fin 0 => zSdpEx i * (bleSdpEx i - mulVec AleSdpEx x i)) = 0 :=
    sumFin_zero 0
  rw [hz0]
  simp only [pair, quadForm, sumFin, BSdpEx, MSdpEx, ySdpEx, AeqSdpEx, beqSdpEx,
    mulVec, cSdpEx]
  rw [q_one, q_neg_one]
  simp only [Rat.one_mul, Rat.mul_one, Rat.add_zero]
  rw [Rat.sub_eq_add_neg, Rat.neg_neg]
  rw [Rat.mul_add, Rat.mul_one, Rat.neg_mul, Rat.one_mul]
  rw [← Rat.add_assoc, Rat.add_neg_cancel, Rat.zero_add]

theorem zSdpEx_nonneg : ∀ i : Fin 0, 0 ≤ zSdpEx i := fun i => Fin.elim0 i

theorem cSdpEx_neg : cSdpEx < 0 := by
  unfold cSdpEx
  decide

theorem example_sdp_inconsistent :
    ¬ ∃ x : Fin 1 → Rat,
        (∀ i : Fin 1, mulVec AeqSdpEx x i = beqSdpEx i) ∧
        (∀ i : Fin 0, mulVec AleSdpEx x i ≤ bleSdpEx i) ∧
        (∀ v : Fin 1 → Rat, 0 ≤ quadForm (MSdpEx x) v) :=
  no_sol_of_farkas_sdp AeqSdpEx beqSdpEx AleSdpEx bleSdpEx MSdpEx
    ySdpEx zSdpEx BSdpEx cSdpEx zSdpEx_nonneg SdpEx_identity cSdpEx_neg

/-- Formal counterexample showing why the cone-dual inequality form needs
`x ≥ 0`: with `A = [[1]]`, `b = [-1]`, `y = [1]`, the vector `x = [-2]`
satisfies `A x ≤ b`, `y ≥ 0`, `yᵀ A ≥ 0`, and `yᵀ b < 0`. -/
theorem naive_cone_form_counterexample :
    ∃ (A : RatMatrix 1 1) (b y x : Fin 1 → Rat),
      (∀ i : Fin 1, mulVec A x i ≤ b i) ∧
      (∀ i : Fin 1, 0 ≤ y i) ∧
      (∀ j : Fin 1, 0 ≤ transposeMulVec A y j) ∧
      dot y b < 0 := by
  refine ⟨fun _ _ => 1, fun _ => -1, fun _ => 1, fun _ => -2, ?_, ?_, ?_, ?_⟩
  · intro i
    simp [mulVec, sumFin, Rat.add_def, Rat.mul_def]
    decide
  · intro i
    change (0 : Rat) ≤ 1
    decide
  · intro j
    simp [transposeMulVec, sumFin, Rat.add_def, Rat.mul_def]
    decide
  · simp [dot, sumFin, Rat.add_def, Rat.mul_def]
    decide

end Pod5

#print axioms Pod5.sumFin_congr
#print axioms Pod5.sumFin_zero
#print axioms Pod5.sumFin_add
#print axioms Pod5.sumFin_neg
#print axioms Pod5.sumFin_sub
#print axioms Pod5.sumFin_mul_left
#print axioms Pod5.sumFin_mul_right
#print axioms Pod5.sumFin_comm
#print axioms Pod5.sumFin_comm3
#print axioms Pod5.sumFin_nonneg
#print axioms Pod5.sum_nonneg_contradiction
#print axioms Pod5.sub_nonneg_of_le
#print axioms Pod5.mul_sub_rat
#print axioms Pod5.rat_sub_zero
#print axioms Pod5.rat_mul_four
#print axioms Pod5.rat_mul_swap_right
#print axioms Pod5.rat_mul_self_nonneg
#print axioms Pod5.dot_mulVec
#print axioms Pod5.dot_eq_zero_of_left_zero
#print axioms Pod5.false_of_farkas_eq_witness
#print axioms Pod5.no_sol_of_farkas_eq
#print axioms Pod5.no_sol_of_farkas_eq_exists
#print axioms Pod5.false_of_farkas_le_eq_witness
#print axioms Pod5.no_sol_of_farkas_le_eq
#print axioms Pod5.no_sol_of_farkas_le_eq_exists
#print axioms Pod5.false_of_farkas_le_witness
#print axioms Pod5.no_sol_of_farkas_le_nonneg
#print axioms Pod5.no_sol_of_farkas_le_nonneg_exists
#print axioms Pod5.no_sol_of_farkas_le
#print axioms Pod5.quadForm_eq
#print axioms Pod5.quadForm_gram
#print axioms Pod5.quadForm_gram_nonneg
#print axioms Pod5.pair_eq_quadTrace_gram
#print axioms Pod5.no_sol_of_farkas_sdp
#print axioms Pod5.fin2_cases
#print axioms Pod5.AeqEx_mulTranspose
#print axioms Pod5.beqEx_dot_neg
#print axioms Pod5.example_eq_inconsistent
#print axioms Pod5.yLeEx_nonneg
#print axioms Pod5.AleEx_transpose_nonneg
#print axioms Pod5.bleEx_dot_neg
#print axioms Pod5.example_le_inconsistent
#print axioms Pod5.q_one
#print axioms Pod5.q_neg_one
#print axioms Pod5.SdpEx_identity
#print axioms Pod5.zSdpEx_nonneg
#print axioms Pod5.cSdpEx_neg
#print axioms Pod5.example_sdp_inconsistent
#print axioms Pod5.naive_cone_form_counterexample

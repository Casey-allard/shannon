import Init

/-!
qd-p5-w15.lean — exact rational Gram / sum-of-squares positive-semidefiniteness
certificate library (Lean 4.32.2, `Init` only, no Mathlib).

Namespace `Pod5W15`.

Contents
1. `fsum`: self-contained finite sums over `Fin n` for `Rat` (no Finset needed).
2. Sum-of-squares nonnegativity: `term_sq_nonneg`, `fsum_nonneg`,
   `fsum_sq_nonneg`.
3. Rational matrices, bilinear form `bilin`, quadratic form `qform`,
   bilinearity and quadratic-form expansion identities.
4. Gram matrices `gram B` (i.e. `Bᵀ B`): `gram_symm`, quadratic identity
   `qform (gram B) x = Σ_k (Σ_i B_{k i} x_i)^2`, hence `gram_psd`.
5. Rank-one vectors `rankOne v = v vᵀ` and rank-one sums
   `rankOneSum V = Σ_k v_k v_kᵀ`: exact quadratic identities and PSD.
6. Congruence: `A` PSD implies `Bᵀ A B` PSD, together with the exact
   quadratic identity `qform (cong B A) x = qform A (B x)`.
7. Exact rational Cholesky factor helper: a lower-triangular rational `L`
   with `A = L Lᵀ` gives `A` symmetric and PSD.
8. Concrete rational sanity examples checked by `decide` (after unfolding).

All declarations are exported with `#print axioms` at the end of the file.
-/

namespace Pod5W15

/-- Auxiliary associativity-commutativity lemma for rational multiplication. -/
theorem rat_mul_left_comm (a b c : Rat) : a * (b * c) = b * (a * c) := by
  rw [← Rat.mul_assoc a b c, ← Rat.mul_assoc b a c, Rat.mul_comm a b]

/-! ## 1. Finite sums over `Fin n` -/

/-- Finite sum of a rational function over `Fin n`, defined by recursion on `n`. -/
def fsum : (n : Nat) → (Fin n → Rat) → Rat
  | 0, _ => 0
  | k + 1, f => fsum k (fun i => f i.castSucc) + f (Fin.last k)

theorem fsum_zero (f : Fin 0 → Rat) : fsum 0 f = 0 := rfl

theorem fsum_succ (n : Nat) (f : Fin (n + 1) → Rat) :
    fsum (n + 1) f = fsum n (fun i => f i.castSucc) + f (Fin.last n) := rfl

/-- Constant zero sum vanishes. -/
theorem fsum_const_zero (n : Nat) : fsum n (fun _ : Fin n => (0 : Rat)) = 0 := by
  induction n with
  | zero => rw [fsum_zero]
  | succ n ih =>
      rw [fsum_succ, ih, Rat.zero_add]

/-- Sums are congruent under pointwise equality. -/
theorem fsum_congr {n : Nat} {f g : Fin n → Rat} (h : ∀ i, f i = g i) :
    fsum n f = fsum n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
      rw [fsum_succ, fsum_succ]
      rw [ih (fun i => h i.castSucc), h (Fin.last n)]

/-- Sum of a pointwise sum splits. -/
theorem fsum_add {n : Nat} (f g : Fin n → Rat) :
    fsum n (fun i => f i + g i) = fsum n f + fsum n g := by
  induction n with
  | zero =>
      change (0 : Rat) = fsum 0 f + fsum 0 g
      rw [show fsum 0 f = (0 : Rat) from rfl, show fsum 0 g = (0 : Rat) from rfl,
        Rat.add_zero]
  | succ n ih =>
      rw [fsum_succ, fsum_succ, fsum_succ]
      rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
      ac_rfl

/-- Left constant multiplication pulls out of a sum. -/
theorem fsum_mul_left {n : Nat} (a : Rat) (f : Fin n → Rat) :
    fsum n (fun i => a * f i) = a * fsum n f := by
  induction n with
  | zero =>
      change (0 : Rat) = a * fsum 0 f
      rw [show fsum 0 f = (0 : Rat) from rfl, Rat.mul_zero]
  | succ n ih =>
      rw [fsum_succ, fsum_succ]
      rw [ih (fun i => f i.castSucc)]
      rw [Rat.mul_add]

/-- Right constant multiplication pulls out of a sum. -/
theorem fsum_mul_right {n : Nat} (a : Rat) (f : Fin n → Rat) :
    fsum n (fun i => f i * a) = fsum n f * a := by
  induction n with
  | zero =>
      change (0 : Rat) = fsum 0 f * a
      rw [show fsum 0 f = (0 : Rat) from rfl, Rat.zero_mul]
  | succ n ih =>
      rw [fsum_succ, fsum_succ]
      rw [ih (fun i => f i.castSucc)]
      rw [Rat.add_mul]

/-- Negation commutes with a finite sum. -/
theorem fsum_neg {n : Nat} (f : Fin n → Rat) :
    fsum n (fun i => -f i) = -fsum n f := by
  induction n with
  | zero =>
      change (0 : Rat) = -fsum 0 f
      rw [show fsum 0 f = (0 : Rat) from rfl, Rat.neg_zero]
  | succ n ih =>
      rw [fsum_succ, fsum_succ]
      rw [ih (fun i => f i.castSucc)]
      rw [Rat.neg_add]

/-- A one-term sum is the term. -/
theorem fsum_one (f : Fin 1 → Rat) : fsum 1 f = f 0 := by
  rw [fsum_succ, fsum_zero, Rat.zero_add]
  have hfin : Fin.last 0 = (0 : Fin 1) := by decide
  rw [hfin]

/-- Fubini / exchange of two finite sums. -/
theorem fsum_comm {m n : Nat} (M : Fin m → Fin n → Rat) :
    fsum m (fun i => fsum n (fun j => M i j)) =
      fsum n (fun j => fsum m (fun i => M i j)) := by
  induction m with
  | zero =>
      change (0 : Rat) = fsum n (fun j => fsum 0 (fun i => M i j))
      symm
      have h : fsum n (fun j => fsum 0 (fun i => M i j)) =
          fsum n (fun _ : Fin n => (0 : Rat)) := fsum_congr (fun j => rfl)
      rw [h, fsum_const_zero]
  | succ m ih =>
      rw [fsum_succ]
      rw [ih (fun i j => M i.castSucc j)]
      rw [← fsum_add]
      apply fsum_congr
      intro j
      rw [fsum_succ]

/-- Product of two sums distributes into a double sum. -/
theorem fsum_mul_fsum {m n : Nat} (a : Fin m → Rat) (b : Fin n → Rat) :
    fsum m a * fsum n b = fsum m (fun i => fsum n (fun j => a i * b j)) := by
  rw [← fsum_mul_right (fsum n b) a]
  apply fsum_congr
  intro i
  rw [fsum_mul_left]

/-- Product of a sum with a constant distributes into the sum. -/
theorem fsum_mul_fsum_left {m n : Nat} (a : Fin m → Rat) (b : Fin n → Rat) :
    fsum m (fun i => a i * fsum n b) = fsum m (fun i => fsum n (fun j => a i * b j)) := by
  apply fsum_congr
  intro i
  rw [fsum_mul_left]

/-! ## 2. Sum-of-squares nonnegativity -/

/-- A real/rational square is nonnegative. -/
theorem term_sq_nonneg (a : Rat) : 0 ≤ a * a := by
  rcases Rat.le_total (a := (0 : Rat)) (b := a) with hnonneg | hnonpos
  · exact Rat.mul_nonneg hnonneg hnonneg
  · have hneg : 0 ≤ -a := by
      have h0 : -0 ≤ -a := Rat.neg_le_neg hnonpos
      rw [Rat.neg_zero] at h0
      exact h0
    have hsq : 0 ≤ (-a) * (-a) := Rat.mul_nonneg hneg hneg
    have heq : (-a) * (-a) = a * a := by
      rw [Rat.neg_mul, Rat.mul_neg, Rat.neg_neg]
    rw [heq] at hsq
    exact hsq

/-- A pointwise nonnegative finite sum is nonnegative. -/
theorem fsum_nonneg {n : Nat} (f : Fin n → Rat) (h : ∀ i, 0 ≤ f i) :
    0 ≤ fsum n f := by
  induction n with
  | zero => rw [fsum_zero]; exact Rat.le_refl
  | succ n ih =>
      rw [fsum_succ]
      exact Rat.add_nonneg (ih (fun i => f i.castSucc) (fun i => h i.castSucc))
        (h (Fin.last n))

/-- Sum of squares of rational numbers is nonnegative. -/
theorem fsum_sq_nonneg {n : Nat} (g : Fin n → Rat) :
    0 ≤ fsum n (fun i => g i * g i) :=
  fsum_nonneg (fun i => g i * g i) (fun i => term_sq_nonneg (g i))


/-! ## 3. Rational matrices, bilinear and quadratic forms -/

/-- Matrix-vector product `(A x)_i = Σ_j A_{i j} x_j`. -/
def matVec {m n : Nat} (A : Fin m → Fin n → Rat) (x : Fin n → Rat) : Fin m → Rat :=
  fun i => fsum n (fun j => A i j * x j)

/-- Associated bilinear form of a rational square matrix. -/
def bilin {n : Nat} (A : Fin n → Fin n → Rat) (x y : Fin n → Rat) : Rat :=
  fsum n (fun i => fsum n (fun j => x i * A i j * y j))

/-- Quadratic form `xᵀ A x`. -/
def qform {n : Nat} (A : Fin n → Fin n → Rat) (x : Fin n → Rat) : Rat :=
  bilin A x x

/-- Bilinearity in the left argument (addition). -/
theorem bilin_add_left {n : Nat} (A : Fin n → Fin n → Rat)
    (x y z : Fin n → Rat) :
    bilin A (fun i => x i + y i) z = bilin A x z + bilin A y z := by
  unfold bilin
  rw [← fsum_add]
  apply fsum_congr
  intro i
  rw [← fsum_add]
  apply fsum_congr
  intro j
  rw [Rat.add_mul, Rat.add_mul]

/-- Bilinearity in the right argument (addition). -/
theorem bilin_add_right {n : Nat} (A : Fin n → Fin n → Rat)
    (x y z : Fin n → Rat) :
    bilin A x (fun i => y i + z i) = bilin A x y + bilin A x z := by
  unfold bilin
  rw [← fsum_add]
  apply fsum_congr
  intro i
  rw [← fsum_add]
  apply fsum_congr
  intro j
  rw [Rat.mul_add]

/-- Bilinearity in the left argument (scalar multiplication). -/
theorem bilin_smul_left {n : Nat} (A : Fin n → Fin n → Rat)
    (c : Rat) (x y : Fin n → Rat) :
    bilin A (fun i => c * x i) y = c * bilin A x y := by
  unfold bilin
  have h1 : ∀ i, fsum n (fun j => (c * x i) * A i j * y j) =
      c * fsum n (fun j => x i * A i j * y j) := by
    intro i
    rw [← fsum_mul_left c (fun j => x i * A i j * y j)]
    apply fsum_congr
    intro j
    simp only [Rat.mul_comm, rat_mul_left_comm]
  rw [fsum_congr h1]
  rw [fsum_mul_left]

/-- Bilinearity in the right argument (scalar multiplication). -/
theorem bilin_smul_right {n : Nat} (A : Fin n → Fin n → Rat)
    (c : Rat) (x y : Fin n → Rat) :
    bilin A x (fun i => c * y i) = c * bilin A x y := by
  unfold bilin
  have h1 : ∀ i, fsum n (fun j => x i * A i j * (c * y j)) =
      c * fsum n (fun j => x i * A i j * y j) := by
    intro i
    rw [← fsum_mul_left c (fun j => x i * A i j * y j)]
    apply fsum_congr
    intro j
    simp only [Rat.mul_comm, rat_mul_left_comm]
  rw [fsum_congr h1]
  rw [fsum_mul_left]

/-- The bilinear form vanishes when the left vector is zero. -/
theorem bilin_zero_left {n : Nat} (A : Fin n → Fin n → Rat)
    (y : Fin n → Rat) : bilin A (fun _ => (0 : Rat)) y = 0 := by
  unfold bilin
  have h1 : ∀ i, fsum n (fun j => (0 : Rat) * A i j * y j) = 0 := by
    intro i
    apply Eq.trans (fsum_congr (g := fun _ : Fin n => (0 : Rat)) ?_)
    · exact fsum_const_zero n
    · intro j
      rw [Rat.zero_mul, Rat.zero_mul]
  rw [fsum_congr h1]
  exact fsum_const_zero n

/-- The bilinear form vanishes when the right vector is zero. -/
theorem bilin_zero_right {n : Nat} (A : Fin n → Fin n → Rat)
    (x : Fin n → Rat) : bilin A x (fun _ => (0 : Rat)) = 0 := by
  unfold bilin
  have h1 : ∀ i, fsum n (fun j => x i * A i j * (0 : Rat)) = 0 := by
    intro i
    apply Eq.trans (fsum_congr (g := fun _ : Fin n => (0 : Rat)) ?_)
    · exact fsum_const_zero n
    · intro j
      rw [Rat.mul_zero]
  rw [fsum_congr h1]
  exact fsum_const_zero n

/-- Quadratic form of the zero vector vanishes. -/
theorem qform_zero {n : Nat} (A : Fin n → Fin n → Rat) :
    qform A (fun _ => (0 : Rat)) = 0 :=
  bilin_zero_left A (fun _ => (0 : Rat))

/-- Quadratic form is homogeneous of degree two. -/
theorem qform_smul {n : Nat} (A : Fin n → Fin n → Rat) (c : Rat)
    (x : Fin n → Rat) :
    qform A (fun i => c * x i) = c * (c * qform A x) := by
  unfold qform
  rw [bilin_smul_left, bilin_smul_right]

/-- Quadratic-form expansion under a vector sum. -/
theorem qform_add {n : Nat} (A : Fin n → Fin n → Rat)
    (x y : Fin n → Rat) :
    qform A (fun i => x i + y i) =
      qform A x + qform A y + bilin A x y + bilin A y x := by
  unfold qform
  rw [bilin_add_left, bilin_add_right, bilin_add_right]
  ac_rfl

/-- Matrix transposition. -/
def transpose {m n : Nat} (A : Fin m → Fin n → Rat) : Fin n → Fin m → Rat :=
  fun j i => A i j

/-- Matrix multiplication. -/
def matMul {m k n : Nat} (A : Fin m → Fin k → Rat) (B : Fin k → Fin n → Rat) :
    Fin m → Fin n → Rat :=
  fun i j => fsum k (fun t => A i t * B t j)

/-- Gram matrix `Bᵀ B` of a rational matrix `B`. -/
def gram {m n : Nat} (B : Fin m → Fin n → Rat) : Fin n → Fin n → Rat :=
  matMul (transpose B) B

/-- Right Gram matrix `C Cᵀ` of a rational matrix `C`. -/
def gramRight {m n : Nat} (C : Fin n → Fin m → Rat) : Fin n → Fin n → Rat :=
  matMul C (transpose C)

/-- Symmetry of a rational square matrix. -/
def IsSymm {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ i j, A i j = A j i

/-- Positive semidefiniteness over the rationals: all rational quadratic values ≥ 0. -/
def IsPSD {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ x : Fin n → Rat, 0 ≤ qform A x

/-- `A = Bᵀ B` for some rational matrix `B`. -/
def IsGram {m n : Nat} (B : Fin m → Fin n → Rat) (A : Fin n → Fin n → Rat) : Prop :=
  A = gram B

/-- `A` admits a rational Gram (sum-of-squares) factorisation. -/
def IsSumOfSquares {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∃ (m : Nat) (B : Fin m → Fin n → Rat), A = gram B

/-- The bilinear form of a symmetric matrix is symmetric. -/
theorem bilin_symm_of_symm {n : Nat} (A : Fin n → Fin n → Rat)
    (hA : IsSymm A) (x y : Fin n → Rat) : bilin A x y = bilin A y x := by
  unfold bilin
  calc
    fsum n (fun i => fsum n (fun j => x i * A i j * y j))
        = fsum n (fun i => fsum n (fun j => x i * A j i * y j)) := by
            apply fsum_congr
            intro i
            apply fsum_congr
            intro j
            rw [hA i j]
    _ = fsum n (fun j => fsum n (fun i => x i * A j i * y j)) :=
            fsum_comm (fun i j => x i * A j i * y j)
    _ = fsum n (fun j => fsum n (fun i => y j * A j i * x i)) := by
            apply fsum_congr
            intro j
            apply fsum_congr
            intro i
            simp only [Rat.mul_comm, rat_mul_left_comm]

/-! ## 4. Gram matrices `Bᵀ B` and their quadratic form -/

theorem gram_apply {m n : Nat} (B : Fin m → Fin n → Rat) (i j : Fin n) :
    gram B i j = fsum m (fun k => B k i * B k j) := rfl

/-- Every Gram matrix `Bᵀ B` is symmetric. -/
theorem gram_symm {m n : Nat} (B : Fin m → Fin n → Rat) : IsSymm (gram B) := by
  intro i j
  rw [gram_apply, gram_apply]
  apply fsum_congr
  intro k
  rw [Rat.mul_comm]

/-- Every right Gram matrix `C Cᵀ` is symmetric. -/
theorem gramRight_symm {m n : Nat} (C : Fin n → Fin m → Rat) :
    IsSymm (gramRight C) := by
  intro i j
  unfold gramRight matMul transpose
  apply fsum_congr
  intro k
  rw [Rat.mul_comm]

/-- Fundamental Gram quadratic identity: `xᵀ (Bᵀ B) x = Σ_k (Σ_i B_{k i} x_i)²`. -/
theorem gram_qform {m n : Nat} (B : Fin m → Fin n → Rat) (x : Fin n → Rat) :
    qform (gram B) x =
      fsum m (fun k => matVec B x k * matVec B x k) := by
  -- Step 1: expand the Gram entries into a triple sum.
  have hExpand : qform (gram B) x =
      fsum n (fun i => fsum n (fun j => fsum m (fun k =>
        x i * (B k i * B k j) * x j))) := by
    unfold qform bilin
    apply fsum_congr
    intro i
    apply fsum_congr
    intro j
    unfold gram matMul transpose
    rw [← fsum_mul_left (x i) (fun k => B k i * B k j)]
    rw [← fsum_mul_right (x j) (fun k => x i * (B k i * B k j))]
  -- Step 2: exchange the sums to put the column index `k` first.
  have hInner : ∀ i : Fin n,
      fsum n (fun j => fsum m (fun k => x i * (B k i * B k j) * x j)) =
        fsum m (fun k => fsum n (fun j => x i * (B k i * B k j) * x j)) := by
    intro i
    exact fsum_comm (fun j k => x i * (B k i * B k j) * x j)
  have hComm :
      fsum n (fun i => fsum n (fun j => fsum m (fun k =>
        x i * (B k i * B k j) * x j))) =
      fsum m (fun k => fsum n (fun i => fsum n (fun j =>
        x i * (B k i * B k j) * x j))) := by
    rw [fsum_congr hInner]
    exact fsum_comm (fun i k => fsum n (fun j => x i * (B k i * B k j) * x j))
  -- Step 3: each `k`-summand is the square of a row-dot-product.
  have hTerm : ∀ k : Fin m,
      fsum n (fun i => fsum n (fun j => x i * (B k i * B k j) * x j)) =
        matVec B x k * matVec B x k := by
    intro k
    unfold matVec
    rw [fsum_mul_fsum (fun i => B k i * x i) (fun i => B k i * x i)]
    apply fsum_congr
    intro i
    apply fsum_congr
    intro j
    simp only [Rat.mul_comm, rat_mul_left_comm]
  rw [hExpand, hComm]
  apply fsum_congr
  intro k
  exact hTerm k

/-- A Gram matrix is positive semidefinite. -/
theorem gram_psd {m n : Nat} (B : Fin m → Fin n → Rat) : IsPSD (gram B) := by
  intro x
  rw [gram_qform B x]
  exact fsum_sq_nonneg (fun k => matVec B x k)

/-- Any explicit factorisation `A = Bᵀ B` certifies `A` is PSD. -/
theorem factor_psd {m n : Nat} (B : Fin m → Fin n → Rat)
    (A : Fin n → Fin n → Rat) (h : A = gram B) : IsPSD A := by
  intro x
  rw [h]
  exact gram_psd B x

/-- Any explicit factorisation `A = Bᵀ B` certifies `A` is symmetric. -/
theorem factor_symm {m n : Nat} (B : Fin m → Fin n → Rat)
    (A : Fin n → Fin n → Rat) (h : A = gram B) : IsSymm A := by
  rw [h]
  exact gram_symm B

/-! ## 5. Rank-one vectors and rank-one sums -/

/-- The rank-one matrix `v vᵀ`. -/
def rankOne {n : Nat} (v : Fin n → Rat) : Fin n → Fin n → Rat :=
  fun i j => v i * v j

/-- Sum of rank-one matrices `Σ_k v_k v_kᵀ`. -/
def rankOneSum {r n : Nat} (V : Fin r → Fin n → Rat) : Fin n → Fin n → Rat :=
  fun i j => fsum r (fun k => V k i * V k j)

/-- `A` is an explicit finite sum of rational rank-one matrices. -/
def IsRankOneSum {r n : Nat} (V : Fin r → Fin n → Rat) (A : Fin n → Fin n → Rat) : Prop :=
  A = rankOneSum V

/-- A single rank-one matrix is a one-term rank-one sum. -/
theorem rankOne_eq_rankOneSum {n : Nat} (v : Fin n → Rat) :
    rankOne v = rankOneSum (fun (_ : Fin 1) => v) := by
  funext i j
  unfold rankOne rankOneSum
  rw [fsum_one]

/-- Rank-one matrices are symmetric. -/
theorem rankOne_symm {n : Nat} (v : Fin n → Rat) : IsSymm (rankOne v) := by
  intro i j
  unfold rankOne
  rw [Rat.mul_comm]

/-- Rank-one sums are symmetric. -/
theorem rankOneSum_symm {r n : Nat} (V : Fin r → Fin n → Rat) :
    IsSymm (rankOneSum V) := by
  intro i j
  unfold rankOneSum
  apply fsum_congr
  intro k
  rw [Rat.mul_comm]

/-- Exact quadratic form of a rank-one matrix: `xᵀ (v vᵀ) x = (vᵀ x)²`. -/
theorem rankOne_qform {n : Nat} (v x : Fin n → Rat) :
    qform (rankOne v) x =
      (fsum n (fun i => v i * x i)) * (fsum n (fun i => v i * x i)) := by
  rw [rankOne_eq_rankOneSum]
  have hq : qform (rankOneSum (fun (_ : Fin 1) => v)) x =
      fsum 1 (fun k => matVec (fun (_ : Fin 1) => v) x k *
        matVec (fun (_ : Fin 1) => v) x k) :=
    gram_qform (fun (_ : Fin 1) => v) x
  rw [hq, fsum_one]
  rfl

/-- Exact quadratic form of a rank-one sum:
`xᵀ (Σ_k v_k v_kᵀ) x = Σ_k (v_kᵀ x)²`. -/
theorem rankOneSum_qform {r n : Nat} (V : Fin r → Fin n → Rat)
    (x : Fin n → Rat) :
    qform (rankOneSum V) x =
      fsum r (fun k => matVec V x k * matVec V x k) :=
  gram_qform V x

/-- A rank-one matrix is positive semidefinite. -/
theorem rankOne_psd {n : Nat} (v : Fin n → Rat) : IsPSD (rankOne v) := by
  intro x
  rw [rankOne_qform]
  exact term_sq_nonneg _

/-- A sum of rank-one terms is positive semidefinite. -/
theorem rankOneSum_psd {r n : Nat} (V : Fin r → Fin n → Rat) :
    IsPSD (rankOneSum V) :=
  gram_psd V

/-- Each individual rank-one summand has nonnegative quadratic value. -/
theorem rankOneSum_term_nonneg {r n : Nat} (V : Fin r → Fin n → Rat)
    (k : Fin r) (x : Fin n → Rat) :
    0 ≤ qform (rankOne (V k)) x :=
  rankOne_psd (V k) x



/-! ## 6. Rational congruence `A ↦ Bᵀ A B` -/

/-- Congruence of a rational square matrix by a rectangular rational matrix. -/
def cong {p n : Nat} (B : Fin p → Fin n → Rat) (A : Fin p → Fin p → Rat) :
    Fin n → Fin n → Rat :=
  fun i j => fsum p (fun u => fsum p (fun v => B u i * A u v * B v j))

/-- Exchange four nested finite sums. -/
theorem fsum_comm4 {a b c d : Nat}
    (T : Fin a → Fin b → Fin c → Fin d → Rat) :
    fsum a (fun i => fsum b (fun j => fsum c (fun u => fsum d (fun v => T i j u v))))
      = fsum c (fun u => fsum d (fun v => fsum a (fun i => fsum b (fun j => T i j u v)))) := by
  calc
    fsum a (fun i => fsum b (fun j => fsum c (fun u => fsum d (fun v => T i j u v))))
        = fsum a (fun i => fsum c (fun u => fsum b (fun j => fsum d (fun v => T i j u v)))) := by
            apply fsum_congr
            intro i
            exact fsum_comm (fun j u => fsum d (fun v => T i j u v))
    _ = fsum a (fun i => fsum c (fun u => fsum d (fun v => fsum b (fun j => T i j u v)))) := by
            apply fsum_congr
            intro i
            apply fsum_congr
            intro u
            exact fsum_comm (fun j v => T i j u v)
    _ = fsum c (fun u => fsum a (fun i => fsum d (fun v => fsum b (fun j => T i j u v)))) := by
            exact fsum_comm (fun i u => fsum d (fun v => fsum b (fun j => T i j u v)))
    _ = fsum c (fun u => fsum d (fun v => fsum a (fun i => fsum b (fun j => T i j u v)))) := by
            apply fsum_congr
            intro u
            exact fsum_comm (fun i v => fsum b (fun j => T i j u v))

/-- Exact congruence quadratic identity: `xᵀ (Bᵀ A B) x = (B x)ᵀ A (B x)`. -/
theorem cong_qform {p n : Nat} (B : Fin p → Fin n → Rat)
    (A : Fin p → Fin p → Rat) (x : Fin n → Rat) :
    qform (cong B A) x = qform A (matVec B x) := by
  have hExpand : qform (cong B A) x =
      fsum n (fun i => fsum n (fun j => fsum p (fun u => fsum p (fun v =>
        x i * (B u i * A u v * B v j) * x j)))) := by
    unfold qform bilin cong
    apply fsum_congr
    intro i
    apply fsum_congr
    intro j
    rw [← fsum_mul_left (x i) (fun u => fsum p (fun v => B u i * A u v * B v j))]
    rw [← fsum_mul_right (x j) (fun u => x i * fsum p (fun v => B u i * A u v * B v j))]
    apply fsum_congr
    intro u
    rw [← fsum_mul_left (x i) (fun v => B u i * A u v * B v j)]
    rw [← fsum_mul_right (x j) (fun v => x i * (B u i * A u v * B v j))]
  have hTerm : ∀ u v : Fin p,
      fsum n (fun i => fsum n (fun j => x i * (B u i * A u v * B v j) * x j)) =
        matVec B x u * A u v * matVec B x v := by
    intro u v
    calc
      fsum n (fun i => fsum n (fun j => x i * (B u i * A u v * B v j) * x j))
          = fsum n (fun i => fsum n (fun j =>
              ((B u i * x i) * A u v) * (B v j * x j))) := by
              apply fsum_congr
              intro i
              apply fsum_congr
              intro j
              simp only [Rat.mul_comm, rat_mul_left_comm]
      _ = (fsum n (fun i => (B u i * x i) * A u v)) *
            (fsum n (fun j => B v j * x j)) := by
              rw [fsum_mul_fsum]
      _ = ((fsum n (fun i => B u i * x i)) * A u v) *
            (fsum n (fun j => B v j * x j)) := by
              rw [fsum_mul_right]
      _ = matVec B x u * A u v * matVec B x v := rfl
  rw [hExpand, fsum_comm4 (fun i j u v => x i * (B u i * A u v * B v j) * x j)]
  unfold qform bilin
  apply fsum_congr
  intro u
  apply fsum_congr
  intro v
  exact hTerm u v

/-- Positive semidefiniteness is preserved by rational congruence. -/
theorem cong_psd {p n : Nat} (B : Fin p → Fin n → Rat)
    (A : Fin p → Fin p → Rat) (hA : IsPSD A) : IsPSD (cong B A) := by
  intro x
  rw [cong_qform B A x]
  exact hA (matVec B x)

/-- Congruence preserves symmetry. -/
theorem cong_symm {p n : Nat} (B : Fin p → Fin n → Rat)
    (A : Fin p → Fin p → Rat) (hA : IsSymm A) : IsSymm (cong B A) := by
  intro i j
  unfold cong
  calc
    fsum p (fun u => fsum p (fun v => B u i * A u v * B v j))
        = fsum p (fun u => fsum p (fun v => B v j * A u v * B u i)) := by
            apply fsum_congr
            intro u
            apply fsum_congr
            intro v
            simp only [Rat.mul_comm, rat_mul_left_comm]
    _ = fsum p (fun u => fsum p (fun v => B v j * A v u * B u i)) := by
            apply fsum_congr
            intro u
            apply fsum_congr
            intro v
            rw [hA u v]
    _ = fsum p (fun v => fsum p (fun u => B v j * A v u * B u i)) :=
            fsum_comm (fun u v => B v j * A v u * B u i)
    _ = fsum p (fun u => fsum p (fun v => B u j * A u v * B v i)) := rfl

/-! ## 7. Exact rational Cholesky factor helper -/

/-- A rational matrix is lower triangular when entries above the diagonal vanish. -/
def IsLowerTriangular {n : Nat} (L : Fin n → Fin n → Rat) : Prop :=
  ∀ i j : Fin n, i.val < j.val → L i j = 0

/-- Exact rational Cholesky factor `L`: `L` is lower triangular and `A = L Lᵀ`. -/
def IsCholeskyFactor {n : Nat} (L A : Fin n → Fin n → Rat) : Prop :=
  IsLowerTriangular L ∧ ∀ i j : Fin n, A i j = fsum n (fun k => L i k * L j k)

/-- A Cholesky factorisation exhibits `A` as a Gram matrix `(Lᵀ)ᵀ (Lᵀ)`. -/
theorem cholesky_eq_gram {n : Nat} (L A : Fin n → Fin n → Rat)
    (h : IsCholeskyFactor L A) : A = gram (transpose L) := by
  funext i j
  rw [gram_apply]
  exact h.right i j

/-- A rational Cholesky factorisation certifies `A` is symmetric. -/
theorem cholesky_symm {n : Nat} (L A : Fin n → Fin n → Rat)
    (h : IsCholeskyFactor L A) : IsSymm A := by
  intro i j
  rw [h.right i j, h.right j i]
  apply fsum_congr
  intro k
  rw [Rat.mul_comm]

/-- A rational Cholesky factorisation certifies `A` is positive semidefinite. -/
theorem cholesky_psd {n : Nat} (L A : Fin n → Fin n → Rat)
    (h : IsCholeskyFactor L A) : IsPSD A := by
  rw [cholesky_eq_gram L A h]
  exact gram_psd (transpose L)

/-- A lower-triangular Cholesky factor gives symmetry and PSD together. -/
theorem cholesky_symm_and_psd {n : Nat} (L A : Fin n → Fin n → Rat)
    (h : IsCholeskyFactor L A) : IsSymm A ∧ IsPSD A :=
  ⟨cholesky_symm L A h, cholesky_psd L A h⟩

/-! ## 8. Sum-of-squares factorisation corollaries -/

/-- Any matrix admitting a rational sum-of-squares factorisation is PSD. -/
theorem sumOfSquares_psd {n : Nat} (A : Fin n → Fin n → Rat)
    (h : IsSumOfSquares A) : IsPSD A := by
  obtain ⟨m, B, rfl⟩ := h
  exact gram_psd B

/-- Any matrix admitting a rational sum-of-squares factorisation is symmetric. -/
theorem sumOfSquares_symm {n : Nat} (A : Fin n → Fin n → Rat)
    (h : IsSumOfSquares A) : IsSymm A := by
  obtain ⟨m, B, rfl⟩ := h
  exact gram_symm B

/-- Any rational matrix factorized by an arbitrary rational matrix and its transpose
is symmetric and PSD. -/
theorem gram_factor_symm_and_psd {m n : Nat} (B : Fin m → Fin n → Rat) :
    IsSymm (gram B) ∧ IsPSD (gram B) :=
  ⟨gram_symm B, gram_psd B⟩

/-- Right-factor version `C Cᵀ` is symmetric and PSD. -/
theorem gramRight_psd {m n : Nat} (C : Fin n → Fin m → Rat) :
    IsPSD (gramRight C) := by
  intro x
  have hEq : gramRight C = gram (transpose C) := by
    funext i j
    rfl
  rw [hEq]
  exact gram_psd (transpose C) x

theorem gramRight_symm_and_psd {m n : Nat} (C : Fin n → Fin m → Rat) :
    IsSymm (gramRight C) ∧ IsPSD (gramRight C) :=
  ⟨gramRight_symm C, gramRight_psd C⟩

/-- An explicit rank-one-sum decomposition is a PSD certificate. -/
theorem rankOneSum_factor_symm_and_psd {r n : Nat} (V : Fin r → Fin n → Rat) :
    IsSymm (rankOneSum V) ∧ IsPSD (rankOneSum V) :=
  ⟨rankOneSum_symm V, rankOneSum_psd V⟩

/-! ## 9. Concrete rational sanity checks (kernel `decide`) -/

/-- Concrete rational matrix `B = [[1/2, 1/2], [1, 0]]`. -/
def exB (i j : Fin 2) : Rat :=
  if i = 0 then (if j = 0 then mkRat 1 2 else mkRat 1 2)
  else (if j = 0 then 1 else 0)

/-- Concrete all-ones rational vector in dimension 2. -/
def exX : Fin 2 → Rat := fun _ => 1

/-- Concrete rank-one vector `(1/2, 1)`. -/
def exV (i : Fin 2) : Rat := if i = 0 then mkRat 1 2 else 1

/-- Sanity check: `gram exB` has the predicted rational entries. -/
theorem example_gram_entries :
    gram exB 0 0 = mkRat 5 4 ∧ gram exB 0 1 = mkRat 1 4 ∧
      gram exB 1 0 = mkRat 1 4 ∧ gram exB 1 1 = mkRat 1 4 := by
  unfold gram matMul transpose exB
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide

/-- Sanity check by `decide`: `xᵀ (Bᵀ B) x = 2` for the concrete data. -/
theorem example_gram_qform :
    qform (gram exB) exX = 2 := by
  unfold qform bilin gram matMul transpose exB exX
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide

/-- Sanity check by `decide`: the sum-of-squares value equals `2` as well. -/
theorem example_sum_of_squares_value :
    fsum 2 (fun k => matVec exB exX k * matVec exB exX k) = 2 := by
  unfold matVec exB exX
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide

/-- Sanity check by `decide`: `xᵀ (v vᵀ) x = (vᵀ x)² = 9/4`. -/
theorem example_rankOne_qform :
    qform (rankOne exV) exX = mkRat 9 4 := by
  unfold qform bilin rankOne exV exX
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide

/-- Concrete lower-triangular rational matrix `L = [[1/2, 0], [1/2, 1/2]]`. -/
def exL (i j : Fin 2) : Rat :=
  if i = 0 then (if j = 0 then mkRat 1 2 else 0)
  else (if j = 0 then mkRat 1 2 else mkRat 1 2)

/-- Sanity check by `decide`: `L Lᵀ = [[1/4, 1/4], [1/4, 1/2]]`. -/
theorem example_cholesky_entries :
    fsum 2 (fun k => exL 0 k * exL 0 k) = mkRat 1 4 ∧
      fsum 2 (fun k => exL 0 k * exL 1 k) = mkRat 1 4 ∧
      fsum 2 (fun k => exL 1 k * exL 0 k) = mkRat 1 4 ∧
      fsum 2 (fun k => exL 1 k * exL 1 k) = mkRat 1 2 := by
  unfold exL
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide

/-- Sanity check by `decide`: for `A = L Lᵀ`, `x = (1,1)` gives `xᵀ A x = 5/4`. -/
theorem example_cholesky_qform :
    qform (gram (transpose exL)) exX = mkRat 5 4 := by
  unfold qform bilin gram matMul transpose exL exX
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide


/-! ## 11. Round 2: exact rational_farkas `psd_factors` forms -/

/-- Exchange three nested finite sums (`i,j,k` to `k,i,j`). -/
theorem fsum_comm3 {a b c : Nat}
    (T : Fin a → Fin b → Fin c → Rat) :
    fsum a (fun i => fsum b (fun j => fsum c (fun k => T i j k)))
      = fsum c (fun k => fsum a (fun i => fsum b (fun j => T i j k))) := by
  calc
    fsum a (fun i => fsum b (fun j => fsum c (fun k => T i j k)))
        = fsum a (fun i => fsum c (fun k => fsum b (fun j => T i j k))) := by
            apply fsum_congr
            intro i
            exact fsum_comm (fun j k => T i j k)
    _ = fsum c (fun k => fsum a (fun i => fsum b (fun j => T i j k))) :=
            fsum_comm (fun i k => fsum b (fun j => T i j k))

/-- Weighted sum of rank-one matrices `Σ_k w_k v_k v_kᵀ` (weights may be signed;
PSD requires `w_k ≥ 0`). -/
def weightedRankOneSum {r n : Nat} (w : Fin r → Rat)
    (V : Fin r → Fin n → Rat) : Fin n → Fin n → Rat :=
  fun i j => fsum r (fun k => w k * (V k i * V k j))

/-- Exact quadratic identity for a weighted rank-one sum. -/
theorem weightedRankOneSum_qform {r n : Nat} (w : Fin r → Rat)
    (V : Fin r → Fin n → Rat) (x : Fin n → Rat) :
    qform (weightedRankOneSum w V) x =
      fsum r (fun k => w k *
        ((fsum n (fun i => V k i * x i)) * (fsum n (fun i => V k i * x i)))) := by
  have hExpand : qform (weightedRankOneSum w V) x =
      fsum n (fun i => fsum n (fun j => fsum r (fun k =>
        x i * (w k * (V k i * V k j)) * x j))) := by
    unfold qform bilin weightedRankOneSum
    apply fsum_congr
    intro i
    apply fsum_congr
    intro j
    rw [← fsum_mul_left (x i) (fun k => w k * (V k i * V k j))]
    rw [← fsum_mul_right (x j) (fun k => x i * (w k * (V k i * V k j)))]
  have hTerm : ∀ k : Fin r,
      fsum n (fun i => fsum n (fun j => x i * (w k * (V k i * V k j)) * x j)) =
        w k * ((fsum n (fun i => V k i * x i)) *
          (fsum n (fun i => V k i * x i))) := by
    intro k
    calc
      fsum n (fun i => fsum n (fun j => x i * (w k * (V k i * V k j)) * x j))
          = fsum n (fun i => fsum n (fun j =>
              w k * (x i * (V k i * V k j) * x j))) := by
              apply fsum_congr
              intro i
              apply fsum_congr
              intro j
              simp only [Rat.mul_comm, rat_mul_left_comm]
      _ = fsum n (fun i => w k * fsum n (fun j =>
              x i * (V k i * V k j) * x j)) := by
              apply fsum_congr
              intro i
              exact fsum_mul_left (w k) (fun j => x i * (V k i * V k j) * x j)
      _ = w k * fsum n (fun i => fsum n (fun j =>
              x i * (V k i * V k j) * x j)) :=
              fsum_mul_left (w k)
                (fun i => fsum n (fun j => x i * (V k i * V k j) * x j))
      _ = w k * ((fsum n (fun i => V k i * x i)) *
              (fsum n (fun i => V k i * x i))) := by
              rw [show fsum n (fun i => fsum n (fun j =>
                    x i * (V k i * V k j) * x j)) =
                  qform (rankOne (V k)) x from rfl, rankOne_qform]
  rw [hExpand, fsum_comm3 (fun i j k => x i * (w k * (V k i * V k j)) * x j)]
  apply fsum_congr
  intro k
  exact hTerm k

/-- A weighted rank-one sum with nonnegative rational weights is PSD. -/
theorem weightedRankOneSum_psd {r n : Nat} (w : Fin r → Rat)
    (V : Fin r → Fin n → Rat) (hw : ∀ k, 0 ≤ w k) :
    IsPSD (weightedRankOneSum w V) := by
  intro x
  rw [weightedRankOneSum_qform]
  apply fsum_nonneg
  intro k
  exact Rat.mul_nonneg (hw k) (term_sq_nonneg _)

/-- A weighted rank-one sum is symmetric. -/
theorem weightedRankOneSum_symm {r n : Nat} (w : Fin r → Rat)
    (V : Fin r → Fin n → Rat) : IsSymm (weightedRankOneSum w V) := by
  intro i j
  unfold weightedRankOneSum
  apply fsum_congr
  intro k
  rw [Rat.mul_comm (V k i) (V k j)]

/-- `psd_factors` weights/vectors form: `S = Σ_j w_j v_j v_jᵀ` with `w_j ≥ 0`. -/
theorem weightedFactor_psd {r n : Nat} (w : Fin r → Rat)
    (V : Fin r → Fin n → Rat) (S : Fin n → Fin n → Rat)
    (hw : ∀ k, 0 ≤ w k) (hS : S = weightedRankOneSum w V) : IsPSD S := by
  rw [hS]
  exact weightedRankOneSum_psd w V hw

/-- `psd_factors` `L diag(D) Lᵀ` matrix `S_{a b} = Σ_k L_{a k} D_k L_{b k}`. -/
def ldlMatrix {n : Nat} (L : Fin n → Fin n → Rat) (D : Fin n → Rat) :
    Fin n → Fin n → Rat :=
  fun a b => fsum n (fun k => L a k * D k * L b k)

/-- `L diag(D) Lᵀ` is a weighted rank-one sum over the columns of `L`. -/
theorem ldlMatrix_eq_weighted {n : Nat} (L : Fin n → Fin n → Rat)
    (D : Fin n → Rat) :
    ldlMatrix L D = weightedRankOneSum D (fun k i => L i k) := by
  funext a b
  unfold ldlMatrix weightedRankOneSum
  apply fsum_congr
  intro k
  simp only [Rat.mul_comm, rat_mul_left_comm]

/-- Exact quadratic identity for `L diag(D) Lᵀ`. -/
theorem ldlMatrix_qform {n : Nat} (L : Fin n → Fin n → Rat)
    (D : Fin n → Rat) (x : Fin n → Rat) :
    qform (ldlMatrix L D) x =
      fsum n (fun k => D k *
        ((fsum n (fun a => L a k * x a)) * (fsum n (fun a => L a k * x a)))) := by
  rw [ldlMatrix_eq_weighted, weightedRankOneSum_qform]

/-- `psd_factors` `L diag(D) Lᵀ` form with `D_k ≥ 0` is PSD. -/
theorem ldlMatrix_psd {n : Nat} (L : Fin n → Fin n → Rat)
    (D : Fin n → Rat) (hD : ∀ k, 0 ≤ D k) : IsPSD (ldlMatrix L D) := by
  rw [ldlMatrix_eq_weighted]
  exact weightedRankOneSum_psd D (fun k i => L i k) hD

/-- `L diag(D) Lᵀ` is symmetric. -/
theorem ldlMatrix_symm {n : Nat} (L : Fin n → Fin n → Rat)
    (D : Fin n → Rat) : IsSymm (ldlMatrix L D) := by
  rw [ldlMatrix_eq_weighted]
  exact weightedRankOneSum_symm D (fun k i => L i k)

/-- `psd_factors` L/D form certification: `S = L diag(D) Lᵀ`, `D ≥ 0` implies PSD. -/
theorem ldlFactor_psd {n : Nat} (L : Fin n → Fin n → Rat)
    (D : Fin n → Rat) (S : Fin n → Fin n → Rat)
    (hD : ∀ k, 0 ≤ D k) (hS : S = ldlMatrix L D) : IsPSD S := by
  rw [hS]
  exact ldlMatrix_psd L D hD

/-- `psd_factors` L/D form also certifies symmetry. -/
theorem ldlFactor_symm {n : Nat} (L : Fin n → Fin n → Rat)
    (D : Fin n → Rat) (S : Fin n → Fin n → Rat)
    (hS : S = ldlMatrix L D) : IsSymm S := by
  rw [hS]
  exact ldlMatrix_symm L D


/-! ## 12. Round 2: exact Frobenius pairing and rational Farkas bridge -/

/-- Exact Frobenius pairing `<S, X> = Σ_{i,j} S_{i j} X_{i j}` matching
`verify_rational_farkas.py` (`<C,X> = sum_{i,j} C_ij X_ij`). -/
def mpair {n : Nat} (S X : Fin n → Fin n → Rat) : Rat :=
  fsum n (fun i => fsum n (fun j => S i j * X i j))

/-- `mpair` is linear in the first matrix with rational weights. -/
theorem mpair_weighted_fsum_left {L n : Nat} (y : Fin L → Rat)
    (C : Fin L → Fin n → Fin n → Rat) (X : Fin n → Fin n → Rat) :
    mpair (fun i j => fsum L (fun k => y k * C k i j)) X
      = fsum L (fun k => y k * mpair (C k) X) := by
  unfold mpair
  have h1 : ∀ i j, (fsum L (fun k => y k * C k i j)) * X i j =
      fsum L (fun k => y k * (C k i j * X i j)) := by
    intro i j
    rw [← fsum_mul_right (X i j) (fun k => y k * C k i j)]
    apply fsum_congr
    intro k
    rw [Rat.mul_assoc]
  calc
    fsum n (fun i => fsum n (fun j =>
        (fsum L (fun k => y k * C k i j)) * X i j))
        = fsum n (fun i => fsum n (fun j =>
            fsum L (fun k => y k * (C k i j * X i j)))) := by
            apply fsum_congr
            intro i
            apply fsum_congr
            intro j
            exact h1 i j
    _ = fsum L (fun k => fsum n (fun i => fsum n (fun j =>
            y k * (C k i j * X i j)))) :=
            fsum_comm3 (fun i j k => y k * (C k i j * X i j))
    _ = fsum L (fun k => y k * mpair (C k) X) := by
            apply fsum_congr
            intro k
            rw [show mpair (C k) X =
              fsum n (fun i => fsum n (fun j => C k i j * X i j)) from rfl]
            rw [← fsum_mul_left (y k)
              (fun i => fsum n (fun j => C k i j * X i j))]
            apply fsum_congr
            intro i
            rw [← fsum_mul_left (y k) (fun j => C k i j * X i j)]

/-- Frobenius pairing with a Gram matrix is the sum of the quadratic-form
values on the rows of the Gram factor. -/
theorem mpair_gram {m n : Nat} (S : Fin n → Fin n → Rat)
    (G : Fin m → Fin n → Rat) :
    mpair S (gram G) = fsum m (fun k => qform S (fun i => G k i)) := by
  have hExpand : mpair S (gram G) =
      fsum n (fun i => fsum n (fun j => fsum m (fun k =>
        S i j * (G k i * G k j)))) := by
    unfold mpair gram matMul transpose
    apply fsum_congr
    intro i
    apply fsum_congr
    intro j
    rw [fsum_mul_left]
  rw [hExpand, fsum_comm3 (fun i j k => S i j * (G k i * G k j))]
  unfold qform bilin
  apply fsum_congr
  intro k
  apply fsum_congr
  intro i
  apply fsum_congr
  intro j
  simp only [Rat.mul_comm, rat_mul_left_comm]

/-- If `S` is PSD and `X` is an explicit rational Gram matrix, then
`<S, X> ≥ 0` exactly over `Q`. -/
theorem mpair_nonneg_of_gram {m n : Nat} (S : Fin n → Fin n → Rat)
    (hS : IsPSD S) (G : Fin m → Fin n → Rat) :
    0 ≤ mpair S (gram G) := by
  rw [mpair_gram]
  apply fsum_nonneg
  intro k
  exact hS (fun i => G k i)

/-- The Farkas slack block `S_b = Σ_k y_k C_{b,k}`. -/
def farkasSlack {B L : Nat} {nsize : Fin B → Nat}
    (C : (b : Fin B) → Fin L → Fin (nsize b) → Fin (nsize b) → Rat)
    (y : Fin L → Rat) (b : Fin B) :
    Fin (nsize b) → Fin (nsize b) → Rat :=
  fun i j => fsum L (fun k => y k * C b k i j)

/-- Exact Farkas dual objective `y · rhs`. -/
def farkasObjective {L : Nat} (y rhs : Fin L → Rat) : Rat :=
  fsum L (fun k => y k * rhs k)

/-- Exact rational Farkas bridge over `Q`: for a feasibility system with
blocks `X_b ≽ 0`, if some rational `y` gives PSD slacks `S_b = Σ_k y_k C_{b,k}`,
stationary free-variable coefficients `Σ_k y_k F_{v,k} = 0`, and strictly
negative dual objective `y·rhs < 0`, then no rational feasible point exists.
Here the primal PSD blocks are supplied by exact rational Gram factors
`X_b = G_bᵀ G_b` (matching the Gram witness format); the PSD slacks are
given by `hSlack` (e.g. from `psd_factors` via `weightedFactor_psd` or
`ldlFactor_psd`). -/
theorem farkas_bridge {B L F : Nat} {nsize : Fin B → Nat}
    (C : (b : Fin B) → Fin L → Fin (nsize b) → Fin (nsize b) → Rat)
    (rhs : Fin L → Rat) (Fcoef : Fin F → Fin L → Rat)
    (y : Fin L → Rat)
    (X : (b : Fin B) → Fin (nsize b) → Fin (nsize b) → Rat)
    (z : Fin F → Rat)
    (hFeas : ∀ k : Fin L,
      fsum B (fun b => mpair (C b k) (X b)) +
          fsum F (fun v => Fcoef v k * z v) = rhs k)
    (hSlack : ∀ b : Fin B, IsPSD (farkasSlack C y b))
    (hX : ∀ b : Fin B, ∃ m : Nat,
      ∃ G : Fin m → Fin (nsize b) → Rat, X b = gram G)
    (hStat : ∀ v : Fin F, fsum L (fun k => y k * Fcoef v k) = 0)
    (hNeg : farkasObjective y rhs < 0) : False := by
  have hBlock :
      fsum L (fun k => y k * fsum B (fun b => mpair (C b k) (X b)))
        = fsum B (fun b => mpair (farkasSlack C y b) (X b)) := by
    calc
      fsum L (fun k => y k * fsum B (fun b => mpair (C b k) (X b)))
          = fsum L (fun k => fsum B (fun b => y k * mpair (C b k) (X b))) := by
              apply fsum_congr
              intro k
              exact (fsum_mul_left (y k) (fun b => mpair (C b k) (X b))).symm
      _ = fsum B (fun b => fsum L (fun k => y k * mpair (C b k) (X b))) :=
              fsum_comm (fun k b => y k * mpair (C b k) (X b))
      _ = fsum B (fun b => mpair (farkasSlack C y b) (X b)) := by
              apply fsum_congr
              intro b
              exact (mpair_weighted_fsum_left (y := y)
                (C := fun k => C b k) (X := X b)).symm
  have hFree :
      fsum L (fun k => y k * fsum F (fun v => Fcoef v k * z v)) = 0 := by
    calc
      fsum L (fun k => y k * fsum F (fun v => Fcoef v k * z v))
          = fsum L (fun k => fsum F (fun v => y k * (Fcoef v k * z v))) := by
              apply fsum_congr
              intro k
              exact (fsum_mul_left (y k) (fun v => Fcoef v k * z v)).symm
      _ = fsum F (fun v => fsum L (fun k => y k * (Fcoef v k * z v))) :=
              fsum_comm (fun k v => y k * (Fcoef v k * z v))
      _ = fsum F (fun v => z v * fsum L (fun k => y k * Fcoef v k)) := by
              apply fsum_congr
              intro v
              rw [← fsum_mul_left (z v) (fun k => y k * Fcoef v k)]
              apply fsum_congr
              intro k
              simp only [Rat.mul_comm, rat_mul_left_comm]
      _ = 0 := by
              have hzero : fsum F (fun v => z v * fsum L (fun k => y k * Fcoef v k)) =
                  fsum F (fun _ : Fin F => (0 : Rat)) := by
                apply fsum_congr
                intro v
                rw [hStat v, Rat.mul_zero]
              rw [hzero]
              exact fsum_const_zero F
  have hPair : farkasObjective y rhs =
      fsum B (fun b => mpair (farkasSlack C y b) (X b)) := by
    unfold farkasObjective
    calc
      fsum L (fun k => y k * rhs k)
          = fsum L (fun k => y k * (fsum B (fun b => mpair (C b k) (X b)) +
              fsum F (fun v => Fcoef v k * z v))) := by
              apply fsum_congr
              intro k
              rw [hFeas k]
      _ = fsum L (fun k => y k * fsum B (fun b => mpair (C b k) (X b))) +
            fsum L (fun k => y k * fsum F (fun v => Fcoef v k * z v)) := by
              rw [← fsum_add]
              apply fsum_congr
              intro k
              rw [Rat.mul_add]
      _ = fsum B (fun b => mpair (farkasSlack C y b) (X b)) + 0 := by
              rw [hBlock, hFree]
      _ = fsum B (fun b => mpair (farkasSlack C y b) (X b)) := by
              rw [Rat.add_zero]
  have hNonneg : 0 ≤ fsum B (fun b => mpair (farkasSlack C y b) (X b)) := by
    apply fsum_nonneg
    intro b
    obtain ⟨m, G, hG⟩ := hX b
    rw [hG]
    exact mpair_nonneg_of_gram (farkasSlack C y b) (hSlack b) G
  have h0 : 0 ≤ farkasObjective y rhs := by
    rw [hPair]
    exact hNonneg
  exact absurd hNeg (Rat.not_lt.mpr h0)

/-! ## 13. Concrete rational fixtures from Pod 6 selftests (`decide`) -/

/-- Weights/vectors fixture `weights=[2], vectors=[[1,-1]]`:
matrix `2 * [1,-1]ᵀ[1,-1] = [[2,-2],[-2,2]]`. -/
def fxW : Fin 1 → Rat := fun _ => 2
def fxV : Fin 1 → Fin 2 → Rat := fun _ i => if i = 0 then 1 else mkRat (-1) 1
def fxS2 (i j : Fin 2) : Rat :=
  if i = 0 then (if j = 0 then 2 else mkRat (-2) 1)
  else (if j = 0 then mkRat (-2) 1 else 2)

theorem fixture_weights_factor_matrix :
    weightedRankOneSum fxW fxV 0 0 = 2 ∧
      weightedRankOneSum fxW fxV 0 1 = mkRat (-2) 1 ∧
      weightedRankOneSum fxW fxV 1 0 = mkRat (-2) 1 ∧
      weightedRankOneSum fxW fxV 1 1 = 2 := by
  unfold weightedRankOneSum fxW fxV
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide

theorem fixture_weights_factor_psd : IsPSD (weightedRankOneSum fxW fxV) := by
  apply weightedRankOneSum_psd
  intro k
  unfold fxW
  decide

/-- LDL fixture `L = [[1,0,0],[1/2,1,0],[1/2,1,1]]`, `D=[2,3/2,0]`:
`L diag(D) Lᵀ = [[2,1,1],[1,2,2],[1,2,2]]`. -/
def fxL (i j : Fin 3) : Rat :=
  if i = 0 then (if j = 0 then 1 else 0)
  else if i = 1 then
    (if j = 0 then mkRat 1 2 else if j = 1 then 1 else 0)
  else
    (if j = 0 then mkRat 1 2 else if j = 1 then 1 else 1)

def fxD (i : Fin 3) : Rat :=
  if i = 0 then 2 else if i = 1 then mkRat 3 2 else 0

def fxS3 (i j : Fin 3) : Rat :=
  if i = 0 then
    (if j = 0 then 2 else if j = 1 then 1 else 1)
  else if i = 1 then
    (if j = 0 then 1 else if j = 1 then 2 else 2)
  else
    (if j = 0 then 1 else if j = 1 then 2 else 2)

theorem fixture_ldl_matrix :
          ldlMatrix fxL fxD 0 0 = 2 ∧
      ldlMatrix fxL fxD 0 1 = 1 ∧
      ldlMatrix fxL fxD 0 2 = 1 ∧
      ldlMatrix fxL fxD 1 0 = 1 ∧
      ldlMatrix fxL fxD 1 1 = 2 ∧
      ldlMatrix fxL fxD 1 2 = 2 ∧
      ldlMatrix fxL fxD 2 0 = 1 ∧
      ldlMatrix fxL fxD 2 1 = 2 ∧
      ldlMatrix fxL fxD 2 2 = 2 := by
  unfold ldlMatrix fxL fxD
  simp only [fsum, Rat.add_def', Rat.mul_def']
  decide

theorem fixture_ldl_psd : IsPSD (ldlMatrix fxL fxD) := by
  apply ldlMatrix_psd
  intro k
  unfold fxD
  split
  · decide
  · split
    · decide
    · decide

end Pod5W15

/-! ## 14. Axiom export -/
#print axioms Pod5W15.IsCholeskyFactor
#print axioms Pod5W15.IsGram
#print axioms Pod5W15.IsLowerTriangular
#print axioms Pod5W15.IsPSD
#print axioms Pod5W15.IsRankOneSum
#print axioms Pod5W15.IsSumOfSquares
#print axioms Pod5W15.IsSymm
#print axioms Pod5W15.bilin
#print axioms Pod5W15.bilin_add_left
#print axioms Pod5W15.bilin_add_right
#print axioms Pod5W15.bilin_smul_left
#print axioms Pod5W15.bilin_smul_right
#print axioms Pod5W15.bilin_symm_of_symm
#print axioms Pod5W15.bilin_zero_left
#print axioms Pod5W15.bilin_zero_right
#print axioms Pod5W15.cholesky_eq_gram
#print axioms Pod5W15.cholesky_psd
#print axioms Pod5W15.cholesky_symm
#print axioms Pod5W15.cholesky_symm_and_psd
#print axioms Pod5W15.cong
#print axioms Pod5W15.cong_psd
#print axioms Pod5W15.cong_qform
#print axioms Pod5W15.cong_symm
#print axioms Pod5W15.exB
#print axioms Pod5W15.exL
#print axioms Pod5W15.exV
#print axioms Pod5W15.exX
#print axioms Pod5W15.example_cholesky_entries
#print axioms Pod5W15.example_cholesky_qform
#print axioms Pod5W15.example_gram_entries
#print axioms Pod5W15.example_gram_qform
#print axioms Pod5W15.example_rankOne_qform
#print axioms Pod5W15.example_sum_of_squares_value
#print axioms Pod5W15.factor_psd
#print axioms Pod5W15.factor_symm
#print axioms Pod5W15.farkasObjective
#print axioms Pod5W15.farkasSlack
#print axioms Pod5W15.farkas_bridge
#print axioms Pod5W15.fixture_ldl_matrix
#print axioms Pod5W15.fixture_ldl_psd
#print axioms Pod5W15.fixture_weights_factor_matrix
#print axioms Pod5W15.fixture_weights_factor_psd
#print axioms Pod5W15.fsum
#print axioms Pod5W15.fsum_add
#print axioms Pod5W15.fsum_comm
#print axioms Pod5W15.fsum_comm3
#print axioms Pod5W15.fsum_comm4
#print axioms Pod5W15.fsum_congr
#print axioms Pod5W15.fsum_const_zero
#print axioms Pod5W15.fsum_mul_fsum
#print axioms Pod5W15.fsum_mul_fsum_left
#print axioms Pod5W15.fsum_mul_left
#print axioms Pod5W15.fsum_mul_right
#print axioms Pod5W15.fsum_neg
#print axioms Pod5W15.fsum_nonneg
#print axioms Pod5W15.fsum_one
#print axioms Pod5W15.fsum_sq_nonneg
#print axioms Pod5W15.fsum_succ
#print axioms Pod5W15.fsum_zero
#print axioms Pod5W15.fxD
#print axioms Pod5W15.fxL
#print axioms Pod5W15.fxS2
#print axioms Pod5W15.fxS3
#print axioms Pod5W15.fxV
#print axioms Pod5W15.fxW
#print axioms Pod5W15.gram
#print axioms Pod5W15.gramRight
#print axioms Pod5W15.gramRight_psd
#print axioms Pod5W15.gramRight_symm
#print axioms Pod5W15.gramRight_symm_and_psd
#print axioms Pod5W15.gram_apply
#print axioms Pod5W15.gram_factor_symm_and_psd
#print axioms Pod5W15.gram_psd
#print axioms Pod5W15.gram_qform
#print axioms Pod5W15.gram_symm
#print axioms Pod5W15.ldlFactor_psd
#print axioms Pod5W15.ldlFactor_symm
#print axioms Pod5W15.ldlMatrix
#print axioms Pod5W15.ldlMatrix_eq_weighted
#print axioms Pod5W15.ldlMatrix_psd
#print axioms Pod5W15.ldlMatrix_qform
#print axioms Pod5W15.ldlMatrix_symm
#print axioms Pod5W15.matMul
#print axioms Pod5W15.matVec
#print axioms Pod5W15.mpair
#print axioms Pod5W15.mpair_gram
#print axioms Pod5W15.mpair_nonneg_of_gram
#print axioms Pod5W15.mpair_weighted_fsum_left
#print axioms Pod5W15.qform
#print axioms Pod5W15.qform_add
#print axioms Pod5W15.qform_smul
#print axioms Pod5W15.qform_zero
#print axioms Pod5W15.rankOne
#print axioms Pod5W15.rankOneSum
#print axioms Pod5W15.rankOneSum_factor_symm_and_psd
#print axioms Pod5W15.rankOneSum_psd
#print axioms Pod5W15.rankOneSum_qform
#print axioms Pod5W15.rankOneSum_symm
#print axioms Pod5W15.rankOneSum_term_nonneg
#print axioms Pod5W15.rankOne_eq_rankOneSum
#print axioms Pod5W15.rankOne_psd
#print axioms Pod5W15.rankOne_qform
#print axioms Pod5W15.rankOne_symm
#print axioms Pod5W15.rat_mul_left_comm
#print axioms Pod5W15.sumOfSquares_psd
#print axioms Pod5W15.sumOfSquares_symm
#print axioms Pod5W15.term_sq_nonneg
#print axioms Pod5W15.transpose
#print axioms Pod5W15.weightedFactor_psd
#print axioms Pod5W15.weightedRankOneSum
#print axioms Pod5W15.weightedRankOneSum_psd
#print axioms Pod5W15.weightedRankOneSum_qform
#print axioms Pod5W15.weightedRankOneSum_symm

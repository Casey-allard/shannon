import Init
import Init.Omega

/-!
# Rational matrix algebra core (plain `Init`, exact `Rat`)

Worker `qd-p5-w13`, Pod 5 Round 1.  This file develops an exact rational
matrix/vector algebra over Lean core's `Rat` and proves the algebraic laws
needed by the rational PSD/Cholesky Farkas verifier: finite sums over `Fin n`,
transpose, matrix/vector multiplication, matrix addition, scalar
multiplication, zero/identity, row/column extraction, sum of entries, trace,
dot/bilinear/quadratic forms, the adjoint identity `xᵀ Aᵀ y = yᵀ A x`, matrix
multiplication associativity and distributivity, transpose of a product, and
the Gram/sum-of-squares identity `xᵀ (Bᵀ B) x = ∑ᵢ (B x)ᵢ²`.

Matrices are functions `p5Mat m n = Fin m → Fin n → Rat`; this makes the
algebraic laws extensional and keeps every operation computable.
-/

namespace Pod5

/-! ## Finite sums over `Fin n` -/

/-- `p5Rsum n f = ∑_{i : Fin n} f i`, defined by recursion on `n` splitting
off the last index. -/
def p5Rsum : (n : Nat) → (Fin n → Rat) → Rat
  | 0, _ => 0
  | n + 1, f => p5Rsum n (fun i => f i.castSucc) + f (Fin.last n)

theorem p5Rsum_zero (n : Nat) : p5Rsum n (fun _ => (0 : Rat)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [p5Rsum]
    rw [ih, Rat.add_zero]

theorem p5Rsum_congr {n : Nat} {f g : Fin n → Rat} (h : ∀ i, f i = g i) :
    p5Rsum n f = p5Rsum n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [p5Rsum]
    rw [ih (fun i => h i.castSucc), h (Fin.last n)]

theorem p5Rsum_add {n : Nat} (f g : Fin n → Rat) :
    p5Rsum n (fun i => f i + g i) = p5Rsum n f + p5Rsum n g := by
  induction n with
  | zero =>
    simp only [p5Rsum]
    exact (Rat.zero_add 0).symm
  | succ n ih =>
    simp only [p5Rsum]
    rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
    simp only [Rat.add_assoc, Rat.add_left_comm, Rat.add_comm]

theorem p5Rsum_neg {n : Nat} (f : Fin n → Rat) :
    p5Rsum n (fun i => - f i) = - p5Rsum n f := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [p5Rsum]
    rw [ih (fun i => f i.castSucc), Rat.neg_add]

theorem p5Rsum_sub {n : Nat} (f g : Fin n → Rat) :
    p5Rsum n (fun i => f i - g i) = p5Rsum n f - p5Rsum n g := by
  simp only [Rat.sub_eq_add_neg]
  rw [p5Rsum_add, p5Rsum_neg]

theorem p5Rsum_mul_left {n : Nat} (c : Rat) (f : Fin n → Rat) :
    p5Rsum n (fun i => c * f i) = c * p5Rsum n f := by
  induction n with
  | zero =>
    simp only [p5Rsum]
    exact (Rat.mul_zero c).symm
  | succ n ih =>
    simp only [p5Rsum]
    rw [ih (fun i => f i.castSucc), Rat.mul_add]

theorem p5Rsum_mul_right {n : Nat} (f : Fin n → Rat) (c : Rat) :
    p5Rsum n (fun i => f i * c) = p5Rsum n f * c := by
  induction n with
  | zero =>
    simp only [p5Rsum]
    exact (Rat.zero_mul c).symm
  | succ n ih =>
    simp only [p5Rsum]
    rw [ih (fun i => f i.castSucc), Rat.add_mul]

/-- Fubini / exchange of summation order for `Fin`-indexed rational sums. -/
theorem p5Rsum_swap (m n : Nat) (f : Fin m → Fin n → Rat) :
    p5Rsum m (fun i => p5Rsum n (f i))
      = p5Rsum n (fun j => p5Rsum m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [p5Rsum]
    exact (p5Rsum_zero n).symm
  | succ m ih =>
    simp only [p5Rsum]
    rw [ih (fun i => f i.castSucc), p5Rsum_add]

/-- Sum of a single weighted index: `∑_j [j = i] x = x`. -/
theorem p5Rsum_ite_eq (n : Nat) (i : Fin n) (x : Rat) :
    p5Rsum n (fun j => if j = i then x else 0) = x := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    refine Fin.lastCases ?_ ?_ i
    · simp only [p5Rsum]
      have h0 : (fun j : Fin n => (if j.castSucc = Fin.last n then x else (0 : Rat)))
          = fun _ => 0 := by
        funext j
        rw [if_neg]
        exact Fin.ne_of_lt j.castSucc_lt_last
      rw [h0, p5Rsum_zero, Rat.zero_add]
      simp
    · intro i'
      simp only [p5Rsum]
      have h0 : (fun j : Fin n => (if j.castSucc = i'.castSucc then x else (0 : Rat)))
          = (fun j : Fin n => if j = i' then x else 0) := by
        funext j
        simp only [Fin.castSucc_inj]
      have h1 : (if Fin.last n = i'.castSucc then x else (0 : Rat)) = 0 := by
        rw [if_neg]
        intro h
        have hv : n = i'.val := congrArg Fin.val h
        have := i'.isLt
        omega
      rw [h0, ih i', h1, Rat.add_zero]

/-- Sum of an arbitrary function restricted to one index: `∑_j [j = i] f j = f i`. -/
theorem p5Rsum_ite_apply {n : Nat} (i : Fin n) (f : Fin n → Rat) :
    p5Rsum n (fun j => if j = i then f j else 0) = f i := by
  have h : (fun j : Fin n => if j = i then f j else 0)
      = (fun j : Fin n => if j = i then f i else 0) := by
    funext j
    by_cases hj : j = i
    · simp [hj]
    · simp [hj]
  rw [h]
  exact p5Rsum_ite_eq n i (f i)

theorem p5Rsum_one (n : Nat) : p5Rsum n (fun _ => (1 : Rat)) = (n : Rat) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [p5Rsum]
    rw [ih, Rat.natCast_add]
    simp

/-- `a * a ≥ 0` in the exact rational order. -/
theorem p5Rat_mul_self_nonneg (a : Rat) : 0 ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Rat.mul_nonneg h h
  · have hlt : a < 0 := Rat.not_le.mp h
    have hle : a ≤ 0 := Rat.le_of_lt hlt
    have h' : 0 ≤ -a := by
      simpa using Rat.neg_le_neg hle
    have heq : (-a) * (-a) = a * a := by
      rw [Rat.neg_mul, Rat.mul_neg, Rat.neg_neg]
    rw [← heq]
    exact Rat.mul_nonneg h' h'

theorem p5Rsum_nonneg {n : Nat} {f : Fin n → Rat} (h : ∀ i, 0 ≤ f i) :
    0 ≤ p5Rsum n f := by
  induction n with
  | zero => simp only [p5Rsum]; exact Rat.le_refl
  | succ n ih =>
    simp only [p5Rsum]
    exact Rat.add_nonneg (ih (fun i => h i.castSucc)) (h (Fin.last n))


/-! ## Vectors and the dot product -/

/-- Vectors over `Rat`, indexed by `Fin n`. -/
abbrev p5Vec (n : Nat) := Fin n → Rat

def p5VZero (n : Nat) : p5Vec n := fun _ => 0
def p5VAdd {n : Nat} (x y : p5Vec n) : p5Vec n := fun i => x i + y i
def p5VSmul {n : Nat} (c : Rat) (x : p5Vec n) : p5Vec n := fun i => c * x i
def p5VNeg {n : Nat} (x : p5Vec n) : p5Vec n := fun i => - x i
def p5VSub {n : Nat} (x y : p5Vec n) : p5Vec n := fun i => x i - y i

theorem p5VAdd_comm {n : Nat} (x y : p5Vec n) : p5VAdd x y = p5VAdd y x := by
  funext i; exact Rat.add_comm (x i) (y i)

theorem p5VAdd_assoc {n : Nat} (x y z : p5Vec n) :
    p5VAdd (p5VAdd x y) z = p5VAdd x (p5VAdd y z) := by
  funext i; exact Rat.add_assoc (x i) (y i) (z i)

theorem p5VZero_add {n : Nat} (x : p5Vec n) : p5VAdd (p5VZero n) x = x := by
  funext i; exact Rat.zero_add (x i)

theorem p5VAdd_zero {n : Nat} (x : p5Vec n) : p5VAdd x (p5VZero n) = x := by
  funext i; exact Rat.add_zero (x i)

theorem p5VNeg_add_cancel {n : Nat} (x : p5Vec n) :
    p5VAdd (p5VNeg x) x = p5VZero n := by
  funext i; exact Rat.neg_add_cancel (x i)

theorem p5VAdd_neg_cancel {n : Nat} (x : p5Vec n) :
    p5VAdd x (p5VNeg x) = p5VZero n := by
  funext i; exact Rat.add_neg_cancel (x i)

theorem p5VSub_eq_add_neg {n : Nat} (x y : p5Vec n) :
    p5VSub x y = p5VAdd x (p5VNeg y) := by
  funext i; exact Rat.sub_eq_add_neg (x i) (y i)

theorem p5VSmul_add {n : Nat} (c : Rat) (x y : p5Vec n) :
    p5VSmul c (p5VAdd x y) = p5VAdd (p5VSmul c x) (p5VSmul c y) := by
  funext i; exact Rat.mul_add c (x i) (y i)

theorem p5VAdd_smul {n : Nat} (c d : Rat) (x : p5Vec n) :
    p5VSmul (c + d) x = p5VAdd (p5VSmul c x) (p5VSmul d x) := by
  funext i; exact Rat.add_mul c d (x i)

theorem p5VSmul_smul {n : Nat} (c d : Rat) (x : p5Vec n) :
    p5VSmul c (p5VSmul d x) = p5VSmul (c * d) x := by
  funext i; exact (Rat.mul_assoc c d (x i)).symm

theorem p5VSmul_one {n : Nat} (x : p5Vec n) : p5VSmul 1 x = x := by
  funext i; exact Rat.one_mul (x i)

theorem p5VSmul_zero {n : Nat} (c : Rat) : p5VSmul c (p5VZero n) = p5VZero n := by
  funext i; exact Rat.mul_zero c

theorem p5VNeg_eq_smul {n : Nat} (x : p5Vec n) :
    p5VNeg x = p5VSmul (-1) x := by
  funext i
  show - x i = (-1 : Rat) * x i
  rw [Rat.neg_mul, Rat.one_mul]

/-- Dot product `xᵀ y = ∑ᵢ xᵢ yᵢ`. -/
def p5Dot {n : Nat} (x y : p5Vec n) : Rat := p5Rsum n (fun i => x i * y i)

theorem p5Dot_comm {n : Nat} (x y : p5Vec n) : p5Dot x y = p5Dot y x :=
  p5Rsum_congr (fun i => Rat.mul_comm (x i) (y i))

theorem p5Dot_add_left {n : Nat} (x x' y : p5Vec n) :
    p5Dot (p5VAdd x x') y = p5Dot x y + p5Dot x' y := by
  simp only [p5Dot, p5VAdd]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun i => Rat.add_mul (x i) (x' i) (y i))

theorem p5Dot_add_right {n : Nat} (x y y' : p5Vec n) :
    p5Dot x (p5VAdd y y') = p5Dot x y + p5Dot x y' := by
  simp only [p5Dot, p5VAdd]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun i => Rat.mul_add (x i) (y i) (y' i))

theorem p5Dot_smul_left {n : Nat} (c : Rat) (x y : p5Vec n) :
    p5Dot (p5VSmul c x) y = c * p5Dot x y := by
  simp only [p5Dot, p5VSmul]
  rw [← p5Rsum_mul_left c (fun i => x i * y i)]
  exact p5Rsum_congr (fun i => Rat.mul_assoc c (x i) (y i))

theorem p5Dot_smul_right {n : Nat} (c : Rat) (x y : p5Vec n) :
    p5Dot x (p5VSmul c y) = c * p5Dot x y := by
  simp only [p5Dot, p5VSmul]
  rw [← p5Rsum_mul_left c (fun i => x i * y i)]
  exact p5Rsum_congr (fun i => by
    rw [← Rat.mul_assoc (x i) c (y i), Rat.mul_comm (x i) c,
      Rat.mul_assoc c (x i) (y i)])

theorem p5Dot_zero_left {n : Nat} (y : p5Vec n) : p5Dot (p5VZero n) y = 0 := by
  simp only [p5Dot, p5VZero]
  rw [p5Rsum_congr (g := fun _ => (0 : Rat)) (fun i => Rat.zero_mul (y i))]
  exact p5Rsum_zero n

theorem p5Dot_zero_right {n : Nat} (x : p5Vec n) : p5Dot x (p5VZero n) = 0 := by
  rw [p5Dot_comm]
  exact p5Dot_zero_left x

theorem p5Dot_neg_left {n : Nat} (x y : p5Vec n) :
    p5Dot (p5VNeg x) y = - p5Dot x y := by
  simp only [p5Dot, p5VNeg]
  rw [← p5Rsum_neg (fun i => x i * y i)]
  exact p5Rsum_congr (fun i => Rat.neg_mul (x i) (y i))

theorem p5Dot_neg_right {n : Nat} (x y : p5Vec n) :
    p5Dot x (p5VNeg y) = - p5Dot x y := by
  rw [p5Dot_comm, p5Dot_neg_left, p5Dot_comm]

theorem p5Dot_self_nonneg {n : Nat} (x : p5Vec n) : 0 ≤ p5Dot x x :=
  p5Rsum_nonneg (fun i => p5Rat_mul_self_nonneg (x i))

/-! ## Matrices: basic operations -/

/-- Matrices over `Rat` with `m` rows and `n` columns. -/
abbrev p5Mat (m n : Nat) := Fin m → Fin n → Rat

def p5MZero (m n : Nat) : p5Mat m n := fun _ _ => 0
def p5MAdd {m n : Nat} (A B : p5Mat m n) : p5Mat m n := fun i j => A i j + B i j
def p5MSmul {m n : Nat} (c : Rat) (A : p5Mat m n) : p5Mat m n := fun i j => c * A i j
def p5MNeg {m n : Nat} (A : p5Mat m n) : p5Mat m n := fun i j => - A i j
def p5MSub {m n : Nat} (A B : p5Mat m n) : p5Mat m n := fun i j => A i j - B i j

/-- Matrix identity. -/
def p5MOne (n : Nat) : p5Mat n n := fun i j => if i = j then 1 else 0

/-- Matrix transpose: `p5Transpose A` has entries `(Aᵀ)ⱼᵢ = Aᵢⱼ`. -/
def p5Transpose {m n : Nat} (A : p5Mat m n) : p5Mat n m := fun j i => A i j

theorem p5MAdd_comm {m n : Nat} (A B : p5Mat m n) : p5MAdd A B = p5MAdd B A := by
  funext i j; exact Rat.add_comm (A i j) (B i j)

theorem p5MAdd_assoc {m n : Nat} (A B C : p5Mat m n) :
    p5MAdd (p5MAdd A B) C = p5MAdd A (p5MAdd B C) := by
  funext i j; exact Rat.add_assoc (A i j) (B i j) (C i j)

theorem p5MZero_add {m n : Nat} (A : p5Mat m n) : p5MAdd (p5MZero m n) A = A := by
  funext i j; exact Rat.zero_add (A i j)

theorem p5MAdd_zero {m n : Nat} (A : p5Mat m n) : p5MAdd A (p5MZero m n) = A := by
  funext i j; exact Rat.add_zero (A i j)

theorem p5MNeg_add_cancel {m n : Nat} (A : p5Mat m n) :
    p5MAdd (p5MNeg A) A = p5MZero m n := by
  funext i j; exact Rat.neg_add_cancel (A i j)

theorem p5MAdd_neg_cancel {m n : Nat} (A : p5Mat m n) :
    p5MAdd A (p5MNeg A) = p5MZero m n := by
  funext i j; exact Rat.add_neg_cancel (A i j)

theorem p5MSub_eq_add_neg {m n : Nat} (A B : p5Mat m n) :
    p5MSub A B = p5MAdd A (p5MNeg B) := by
  funext i j; exact Rat.sub_eq_add_neg (A i j) (B i j)

theorem p5MSmul_add {m n : Nat} (c : Rat) (A B : p5Mat m n) :
    p5MSmul c (p5MAdd A B) = p5MAdd (p5MSmul c A) (p5MSmul c B) := by
  funext i j; exact Rat.mul_add c (A i j) (B i j)

theorem p5MAdd_smul {m n : Nat} (c d : Rat) (A : p5Mat m n) :
    p5MSmul (c + d) A = p5MAdd (p5MSmul c A) (p5MSmul d A) := by
  funext i j; exact Rat.add_mul c d (A i j)

theorem p5MSmul_smul {m n : Nat} (c d : Rat) (A : p5Mat m n) :
    p5MSmul c (p5MSmul d A) = p5MSmul (c * d) A := by
  funext i j; exact (Rat.mul_assoc c d (A i j)).symm

theorem p5MSmul_one {m n : Nat} (A : p5Mat m n) : p5MSmul 1 A = A := by
  funext i j; exact Rat.one_mul (A i j)

theorem p5MSmul_zero {m n : Nat} (c : Rat) : p5MSmul c (p5MZero m n) = p5MZero m n := by
  funext i j; exact Rat.mul_zero c

theorem p5MSmul_neg {m n : Nat} (c : Rat) (A : p5Mat m n) :
    p5MSmul c (p5MNeg A) = p5MNeg (p5MSmul c A) := by
  funext i j; exact Rat.mul_neg c (A i j)

theorem p5MNeg_eq_smul {m n : Nat} (A : p5Mat m n) :
    p5MNeg A = p5MSmul (-1) A := by
  funext i j
  show - A i j = (-1 : Rat) * A i j
  rw [Rat.neg_mul, Rat.one_mul]

/-! ## Transpose -/

theorem p5Transpose_involutive {m n : Nat} (A : p5Mat m n) :
    p5Transpose (p5Transpose A) = A := by
  funext i j; rfl

theorem p5Transpose_add {m n : Nat} (A B : p5Mat m n) :
    p5Transpose (p5MAdd A B) = p5MAdd (p5Transpose A) (p5Transpose B) := by
  funext j i; rfl

theorem p5Transpose_smul {m n : Nat} (c : Rat) (A : p5Mat m n) :
    p5Transpose (p5MSmul c A) = p5MSmul c (p5Transpose A) := by
  funext j i; rfl

theorem p5Transpose_neg {m n : Nat} (A : p5Mat m n) :
    p5Transpose (p5MNeg A) = p5MNeg (p5Transpose A) := by
  funext j i; rfl

theorem p5Transpose_zero (m n : Nat) :
    p5Transpose (p5MZero m n) = p5MZero n m := by
  funext j i; rfl

theorem p5Transpose_one (n : Nat) :
    p5Transpose (p5MOne n) = p5MOne n := by
  funext i j
  show (if j = i then (1 : Rat) else 0) = if i = j then (1 : Rat) else 0
  by_cases h : i = j
  · simp [h]
  · have h' : j ≠ i := fun hh => h hh.symm
    simp [h, h']


/-! ## Matrix multiplication and matrix-vector multiplication -/

/-- Matrix product: `(A * B)ᵢₗ = ∑ⱼ Aᵢⱼ Bⱼₗ`. -/
def p5MMul {m n k : Nat} (A : p5Mat m n) (B : p5Mat n k) : p5Mat m k :=
  fun i l => p5Rsum n (fun j => A i j * B j l)

/-- Matrix-vector product: `(A x)ᵢ = ∑ⱼ Aᵢⱼ xⱼ`. -/
def p5MulVec {m n : Nat} (A : p5Mat m n) (x : p5Vec n) : p5Vec m :=
  fun i => p5Rsum n (fun j => A i j * x j)

/-- Rotate a product of three rationals: `a * (b * c) = c * (b * a)`. -/
theorem p5Rat_mul_rotate (a b c : Rat) : a * (b * c) = c * (b * a) := by
  rw [← Rat.mul_assoc a b c, Rat.mul_comm a b, Rat.mul_assoc b a c,
    Rat.mul_comm a c, ← Rat.mul_assoc b c a, Rat.mul_comm b c,
    Rat.mul_assoc c b a]

theorem p5MMul_assoc {m n k l : Nat} (A : p5Mat m n) (B : p5Mat n k) (C : p5Mat k l) :
    p5MMul (p5MMul A B) C = p5MMul A (p5MMul B C) := by
  funext i l'
  simp only [p5MMul]
  have h1 : (fun j2 : Fin k => (p5Rsum n (fun j => A i j * B j j2)) * C j2 l')
      = (fun j2 : Fin k => p5Rsum n (fun j => (A i j * B j j2) * C j2 l')) := by
    funext j2
    exact (p5Rsum_mul_right (fun j => A i j * B j j2) (C j2 l')).symm
  rw [h1]
  rw [p5Rsum_swap k n (fun j2 j => (A i j * B j j2) * C j2 l')]
  have h2 : (fun j : Fin n => p5Rsum k (fun j2 => (A i j * B j j2) * C j2 l'))
      = (fun j : Fin n => A i j * p5Rsum k (fun j2 => B j j2 * C j2 l')) := by
    funext j
    rw [← p5Rsum_mul_left (A i j) (fun j2 => B j j2 * C j2 l')]
    exact p5Rsum_congr (fun j2 => Rat.mul_assoc (A i j) (B j j2) (C j2 l'))
  rw [h2]

theorem p5MAdd_mul {m n k : Nat} (A B : p5Mat m n) (C : p5Mat n k) :
    p5MMul (p5MAdd A B) C = p5MAdd (p5MMul A C) (p5MMul B C) := by
  funext i l'
  simp only [p5MMul, p5MAdd]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun j => Rat.add_mul (A i j) (B i j) (C j l'))

theorem p5MMul_add {m n k : Nat} (A : p5Mat m n) (B C : p5Mat n k) :
    p5MMul A (p5MAdd B C) = p5MAdd (p5MMul A B) (p5MMul A C) := by
  funext i l'
  simp only [p5MMul, p5MAdd]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun j => Rat.mul_add (A i j) (B j l') (C j l'))

theorem p5MSmul_mul {m n k : Nat} (c : Rat) (A : p5Mat m n) (B : p5Mat n k) :
    p5MMul (p5MSmul c A) B = p5MSmul c (p5MMul A B) := by
  funext i l'
  simp only [p5MMul, p5MSmul]
  rw [← p5Rsum_mul_left c (fun j => A i j * B j l')]
  exact p5Rsum_congr (fun j => Rat.mul_assoc c (A i j) (B j l'))

theorem p5MMul_smul {m n k : Nat} (A : p5Mat m n) (c : Rat) (B : p5Mat n k) :
    p5MMul A (p5MSmul c B) = p5MSmul c (p5MMul A B) := by
  funext i l'
  simp only [p5MMul, p5MSmul]
  rw [← p5Rsum_mul_left c (fun j => A i j * B j l')]
  exact p5Rsum_congr (fun j => by
    rw [← Rat.mul_assoc (A i j) c (B j l'), Rat.mul_comm (A i j) c,
      Rat.mul_assoc c (A i j) (B j l')])

theorem p5Transpose_mul {m n k : Nat} (A : p5Mat m n) (B : p5Mat n k) :
    p5Transpose (p5MMul A B) = p5MMul (p5Transpose B) (p5Transpose A) := by
  funext k' i
  simp only [p5Transpose, p5MMul]
  exact p5Rsum_congr (fun j => Rat.mul_comm (A i j) (B j k'))

theorem p5MMul_zero_left {m n k : Nat} (B : p5Mat n k) :
    p5MMul (p5MZero m n) B = p5MZero m k := by
  funext i l'
  simp only [p5MMul, p5MZero]
  rw [p5Rsum_congr (g := fun _ => (0 : Rat)) (fun j => Rat.zero_mul (B j l'))]
  exact p5Rsum_zero n

theorem p5MMul_zero_right {m n k : Nat} (A : p5Mat m n) :
    p5MMul A (p5MZero n k) = p5MZero m k := by
  funext i l'
  simp only [p5MMul, p5MZero]
  rw [p5Rsum_congr (g := fun _ => (0 : Rat)) (fun j => Rat.mul_zero (A i j))]
  exact p5Rsum_zero n

theorem p5MMul_one_left {m n : Nat} (A : p5Mat m n) :
    p5MMul (p5MOne m) A = A := by
  funext i j
  simp only [p5MMul, p5MOne]
  have h : (fun k : Fin m => (if i = k then (1 : Rat) else 0) * A k j)
      = (fun k : Fin m => if k = i then A k j else 0) := by
    funext k
    by_cases hk : k = i
    · subst hk; simp
    · have hik : i ≠ k := fun hh => hk hh.symm
      simp [hk, hik]
  rw [h, p5Rsum_ite_apply i (fun k => A k j)]

theorem p5MMul_one_right {m n : Nat} (A : p5Mat m n) :
    p5MMul A (p5MOne n) = A := by
  funext i j
  simp only [p5MMul, p5MOne]
  have h : (fun k : Fin n => A i k * (if k = j then (1 : Rat) else 0))
      = (fun k : Fin n => if k = j then A i k else 0) := by
    funext k
    by_cases hk : k = j
    · subst hk; simp
    · simp [hk]
  rw [h, p5Rsum_ite_apply j (fun k => A i k)]

theorem p5MulVec_add {m n : Nat} (A : p5Mat m n) (x y : p5Vec n) :
    p5MulVec A (p5VAdd x y) = p5VAdd (p5MulVec A x) (p5MulVec A y) := by
  funext i
  simp only [p5MulVec, p5VAdd]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun j => Rat.mul_add (A i j) (x j) (y j))

theorem p5MulVec_smul {m n : Nat} (A : p5Mat m n) (c : Rat) (x : p5Vec n) :
    p5MulVec A (p5VSmul c x) = p5VSmul c (p5MulVec A x) := by
  funext i
  simp only [p5MulVec, p5VSmul]
  rw [← p5Rsum_mul_left c (fun j => A i j * x j)]
  exact p5Rsum_congr (fun j => by
    rw [← Rat.mul_assoc (A i j) c (x j), Rat.mul_comm (A i j) c,
      Rat.mul_assoc c (A i j) (x j)])

theorem p5MulVec_zero {m n : Nat} (A : p5Mat m n) :
    p5MulVec A (p5VZero n) = p5VZero m := by
  funext i
  simp only [p5MulVec, p5VZero]
  rw [p5Rsum_congr (g := fun _ => (0 : Rat)) (fun j => Rat.mul_zero (A i j))]
  exact p5Rsum_zero n

theorem p5MulVec_zero_mat {m n : Nat} (x : p5Vec n) :
    p5MulVec (p5MZero m n) x = p5VZero m := by
  funext i
  simp only [p5MulVec, p5MZero, p5VZero]
  rw [p5Rsum_congr (g := fun _ => (0 : Rat)) (fun j => Rat.zero_mul (x j))]
  exact p5Rsum_zero n

theorem p5MulVec_add_mat {m n : Nat} (A B : p5Mat m n) (x : p5Vec n) :
    p5MulVec (p5MAdd A B) x = p5VAdd (p5MulVec A x) (p5MulVec B x) := by
  funext i
  simp only [p5MulVec, p5MAdd, p5VAdd]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun j => Rat.add_mul (A i j) (B i j) (x j))

theorem p5MulVec_smul_mat {m n : Nat} (c : Rat) (A : p5Mat m n) (x : p5Vec n) :
    p5MulVec (p5MSmul c A) x = p5VSmul c (p5MulVec A x) := by
  funext i
  simp only [p5MulVec, p5MSmul, p5VSmul]
  rw [← p5Rsum_mul_left c (fun j => A i j * x j)]
  exact p5Rsum_congr (fun j => Rat.mul_assoc c (A i j) (x j))

theorem p5MulVec_one {n : Nat} (x : p5Vec n) :
    p5MulVec (p5MOne n) x = x := by
  funext i
  simp only [p5MulVec, p5MOne]
  have h : (fun j : Fin n => (if i = j then (1 : Rat) else 0) * x j)
      = (fun j : Fin n => if j = i then x j else 0) := by
    funext j
    by_cases hj : j = i
    · subst hj; simp
    · have hij : i ≠ j := fun hh => hj hh.symm
      simp [hj, hij]
  rw [h, p5Rsum_ite_apply i x]

theorem p5MulVec_mul {m n k : Nat} (A : p5Mat m n) (B : p5Mat n k) (x : p5Vec k) :
    p5MulVec (p5MMul A B) x = p5MulVec A (p5MulVec B x) := by
  funext i
  simp only [p5MulVec, p5MMul]
  have h1 : (fun l : Fin k => (p5Rsum n (fun j => A i j * B j l)) * x l)
      = (fun l : Fin k => p5Rsum n (fun j => (A i j * B j l) * x l)) := by
    funext l
    exact (p5Rsum_mul_right (fun j => A i j * B j l) (x l)).symm
  rw [h1]
  rw [p5Rsum_swap k n (fun l j => (A i j * B j l) * x l)]
  have h2 : (fun j : Fin n => p5Rsum k (fun l => (A i j * B j l) * x l))
      = (fun j : Fin n => A i j * p5Rsum k (fun l => B j l * x l)) := by
    funext j
    rw [← p5Rsum_mul_left (A i j) (fun l => B j l * x l)]
    exact p5Rsum_congr (fun l => Rat.mul_assoc (A i j) (B j l) (x l))
  rw [h2]

/-! ## Rows and columns -/

/-- Row `i` of a matrix, as a vector. -/
def p5Row {m n : Nat} (A : p5Mat m n) (i : Fin m) : p5Vec n := fun j => A i j

/-- Column `j` of a matrix, as a vector. -/
def p5Col {m n : Nat} (A : p5Mat m n) (j : Fin n) : p5Vec m := fun i => A i j

theorem p5Row_transpose {m n : Nat} (A : p5Mat m n) (j : Fin n) :
    p5Row (p5Transpose A) j = p5Col A j := rfl

theorem p5Col_transpose {m n : Nat} (A : p5Mat m n) (i : Fin m) :
    p5Col (p5Transpose A) i = p5Row A i := rfl

theorem p5Row_add {m n : Nat} (A B : p5Mat m n) (i : Fin m) :
    p5Row (p5MAdd A B) i = p5VAdd (p5Row A i) (p5Row B i) := rfl

theorem p5Col_add {m n : Nat} (A B : p5Mat m n) (j : Fin n) :
    p5Col (p5MAdd A B) j = p5VAdd (p5Col A j) (p5Col B j) := rfl

theorem p5Row_smul {m n : Nat} (c : Rat) (A : p5Mat m n) (i : Fin m) :
    p5Row (p5MSmul c A) i = p5VSmul c (p5Row A i) := rfl

theorem p5Col_smul {m n : Nat} (c : Rat) (A : p5Mat m n) (j : Fin n) :
    p5Col (p5MSmul c A) j = p5VSmul c (p5Col A j) := rfl

theorem p5MulVec_eq_dot_row {m n : Nat} (A : p5Mat m n) (x : p5Vec n) (i : Fin m) :
    p5MulVec A x i = p5Dot (p5Row A i) x := rfl

theorem p5MulVec_transpose_eq_dot_col {m n : Nat} (A : p5Mat m n) (x : p5Vec m) (j : Fin n) :
    p5MulVec (p5Transpose A) x j = p5Dot x (p5Col A j) := by
  simp only [p5MulVec, p5Dot, p5Transpose, p5Col]
  exact p5Rsum_congr (fun i => Rat.mul_comm (A i j) (x i))

theorem p5MMul_entry {m n k : Nat} (A : p5Mat m n) (B : p5Mat n k) (i : Fin m) (l : Fin k) :
    p5MMul A B i l = p5Dot (p5Row A i) (p5Col B l) := rfl

/-! ## Bilinear and quadratic forms -/

/-- Bilinear form `xᵀ A y`. -/
def p5Bilin {m n : Nat} (A : p5Mat m n) (x : p5Vec m) (y : p5Vec n) : Rat :=
  p5Dot x (p5MulVec A y)

/-- Quadratic form `xᵀ A x` of a square matrix. -/
def p5QuadForm {n : Nat} (A : p5Mat n n) (x : p5Vec n) : Rat :=
  p5Dot x (p5MulVec A x)

theorem p5Bilin_zero_left {m n : Nat} (A : p5Mat m n) (y : p5Vec n) :
    p5Bilin A (p5VZero m) y = 0 := by
  simp only [p5Bilin]
  exact p5Dot_zero_left (p5MulVec A y)

theorem p5Bilin_zero_right {m n : Nat} (A : p5Mat m n) (x : p5Vec m) :
    p5Bilin A x (p5VZero n) = 0 := by
  simp only [p5Bilin]
  rw [p5MulVec_zero, p5Dot_zero_right]

theorem p5Bilin_add_left {m n : Nat} (A : p5Mat m n) (x x' : p5Vec m) (y : p5Vec n) :
    p5Bilin A (p5VAdd x x') y = p5Bilin A x y + p5Bilin A x' y :=
  p5Dot_add_left x x' (p5MulVec A y)

theorem p5Bilin_add_right {m n : Nat} (A : p5Mat m n) (x : p5Vec m) (y y' : p5Vec n) :
    p5Bilin A x (p5VAdd y y') = p5Bilin A x y + p5Bilin A x y' := by
  simp only [p5Bilin]
  rw [p5MulVec_add, p5Dot_add_right]

theorem p5Bilin_smul_left {m n : Nat} (A : p5Mat m n) (c : Rat) (x : p5Vec m) (y : p5Vec n) :
    p5Bilin A (p5VSmul c x) y = c * p5Bilin A x y :=
  p5Dot_smul_left c x (p5MulVec A y)

theorem p5Bilin_smul_right {m n : Nat} (A : p5Mat m n) (c : Rat) (x : p5Vec m) (y : p5Vec n) :
    p5Bilin A x (p5VSmul c y) = c * p5Bilin A x y := by
  simp only [p5Bilin]
  rw [p5MulVec_smul, p5Dot_smul_right]

theorem p5Bilin_add_mat_left {m n : Nat} (A B : p5Mat m n) (x : p5Vec m) (y : p5Vec n) :
    p5Bilin (p5MAdd A B) x y = p5Bilin A x y + p5Bilin B x y := by
  simp only [p5Bilin]
  rw [p5MulVec_add_mat, p5Dot_add_right]

theorem p5Bilin_smul_mat_left {m n : Nat} (c : Rat) (A : p5Mat m n) (x : p5Vec m)
    (y : p5Vec n) :
    p5Bilin (p5MSmul c A) x y = c * p5Bilin A x y := by
  simp only [p5Bilin]
  rw [p5MulVec_smul_mat, p5Dot_smul_right]

/-- Adjoint identity `xᵀ Aᵀ y = yᵀ A x`. -/
theorem p5Bilin_transpose {m n : Nat} (A : p5Mat m n) (x : p5Vec n) (y : p5Vec m) :
    p5Bilin (p5Transpose A) x y = p5Bilin A y x := by
  simp only [p5Bilin, p5Dot, p5MulVec, p5Transpose]
  have h1 : (fun i : Fin n => x i * p5Rsum m (fun j => A j i * y j))
      = (fun i : Fin n => p5Rsum m (fun j => x i * (A j i * y j))) := by
    funext i
    exact (p5Rsum_mul_left (x i) (fun j => A j i * y j)).symm
  rw [h1]
  rw [p5Rsum_swap n m (fun i j => x i * (A j i * y j))]
  refine p5Rsum_congr (fun j => ?_)
  rw [← p5Rsum_mul_left (y j) (fun i => A j i * x i)]
  exact p5Rsum_congr (fun i => p5Rat_mul_rotate (x i) (A j i) (y j))

theorem p5QuadForm_add_mat {n : Nat} (A B : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MAdd A B) x = p5QuadForm A x + p5QuadForm B x :=
  p5Bilin_add_mat_left A B x x

theorem p5QuadForm_smul_mat {n : Nat} (c : Rat) (A : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MSmul c A) x = c * p5QuadForm A x :=
  p5Bilin_smul_mat_left c A x x

theorem p5QuadForm_zero_mat {n : Nat} (x : p5Vec n) :
    p5QuadForm (p5MZero n n) x = 0 := by
  simp only [p5QuadForm, p5MulVec_zero_mat, p5Dot_zero_right]

theorem p5QuadForm_neg_mat {n : Nat} (A : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MNeg A) x = - p5QuadForm A x := by
  rw [p5MNeg_eq_smul, p5QuadForm_smul_mat]
  show (-1 : Rat) * p5QuadForm A x = - p5QuadForm A x
  rw [Rat.neg_mul, Rat.one_mul]

theorem p5QuadForm_sub_mat {n : Nat} (A B : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5MSub A B) x = p5QuadForm A x - p5QuadForm B x := by
  rw [p5MSub_eq_add_neg, p5QuadForm_add_mat, p5QuadForm_neg_mat, Rat.sub_eq_add_neg]

theorem p5QuadForm_transpose {n : Nat} (A : p5Mat n n) (x : p5Vec n) :
    p5QuadForm (p5Transpose A) x = p5QuadForm A x :=
  p5Bilin_transpose A x x

/-- The Gram identity: `xᵀ (Bᵀ B) x = ∑ᵢ (B x)ᵢ²`. -/
theorem p5QuadForm_gram {m n : Nat} (B : p5Mat m n) (x : p5Vec n) :
    p5QuadForm (p5MMul (p5Transpose B) B) x
      = p5Rsum m (fun i => p5MulVec B x i * p5MulVec B x i) := by
  show p5Dot x (p5MulVec (p5MMul (p5Transpose B) B) x) = _
  rw [p5MulVec_mul]
  change p5Bilin (p5Transpose B) x (p5MulVec B x) = _
  rw [p5Bilin_transpose]
  rfl

/-- Every Gram matrix `Bᵀ B` has nonnegative quadratic form. -/
theorem p5QuadForm_gram_nonneg {m n : Nat} (B : p5Mat m n) (x : p5Vec n) :
    0 ≤ p5QuadForm (p5MMul (p5Transpose B) B) x := by
  rw [p5QuadForm_gram]
  exact p5Rsum_nonneg (fun i => p5Rat_mul_self_nonneg (p5MulVec B x i))

/-- Symmetry predicate for square matrices: `Aᵀ = A`. -/
def p5IsSymm {n : Nat} (A : p5Mat n n) : Prop := p5Transpose A = A

/-! ## Diagonal matrices and weighted Gram (LDLᵀ) forms -/

/-- Left-commutation for rational multiplication. -/
theorem p5Rat_mul_left_comm (a b c : Rat) : a * (b * c) = b * (a * c) := by
  rw [← Rat.mul_assoc a b c, Rat.mul_comm a b, Rat.mul_assoc b a c]

/-- Diagonal matrix with diagonal `d`. -/
def p5Diag {n : Nat} (d : p5Vec n) : p5Mat n n := fun i j => if i = j then d i else 0

theorem p5Diag_symm {n : Nat} (d : p5Vec n) : p5IsSymm (p5Diag d) := by
  funext i j
  simp only [p5Transpose, p5Diag]
  by_cases h : i = j
  · subst h; simp
  · have h' : j ≠ i := fun hh => h hh.symm
    simp [h, h']

theorem p5MulVec_diag {n : Nat} (d x : p5Vec n) (i : Fin n) :
    p5MulVec (p5Diag d) x i = d i * x i := by
  simp only [p5MulVec, p5Diag]
  have h : (fun j : Fin n => (if i = j then d i else (0 : Rat)) * x j)
      = (fun j : Fin n => if j = i then d i * x j else 0) := by
    funext j
    by_cases hj : j = i
    · subst hj; simp
    · have hij : i ≠ j := fun hh => hj hh.symm
      simp [hj, hij]
  rw [h, p5Rsum_ite_apply i (fun j => d i * x j)]

theorem p5QuadForm_diag {n : Nat} (d x : p5Vec n) :
    p5QuadForm (p5Diag d) x = p5Rsum n (fun i => d i * (x i * x i)) := by
  simp only [p5QuadForm, p5Dot]
  rw [p5Rsum_congr (fun i => by rw [p5MulVec_diag])]
  exact p5Rsum_congr (fun i => p5Rat_mul_left_comm (x i) (d i) (x i))

theorem p5QuadForm_diag_nonneg {n : Nat} (d x : p5Vec n) (hd : ∀ i, 0 ≤ d i) :
    0 ≤ p5QuadForm (p5Diag d) x := by
  rw [p5QuadForm_diag]
  exact p5Rsum_nonneg (fun i => Rat.mul_nonneg (hd i) (p5Rat_mul_self_nonneg (x i)))

/-- Congruence of a diagonal form: `xᵀ (Lᵀ D L) x = (L x)ᵀ D (L x)`. -/
theorem p5QuadForm_ldl {n : Nat} (L : p5Mat n n) (d x : p5Vec n) :
    p5QuadForm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) x
      = p5QuadForm (p5Diag d) (p5MulVec L x) := by
  show p5Dot x (p5MulVec (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) x)
      = p5Dot (p5MulVec L x) (p5MulVec (p5Diag d) (p5MulVec L x))
  rw [p5MulVec_mul, p5MulVec_mul]
  change p5Bilin (p5Transpose L) x (p5MulVec (p5Diag d) (p5MulVec L x))
      = p5Bilin (p5Diag d) (p5MulVec L x) (p5MulVec L x)
  rw [p5Bilin_transpose]
  exact p5Dot_comm (p5MulVec (p5Diag d) (p5MulVec L x)) (p5MulVec L x)

/-- Explicit weighted sum-of-squares expansion of an `Lᵀ D L` form. -/
theorem p5QuadForm_ldl_expand {n : Nat} (L : p5Mat n n) (d x : p5Vec n) :
    p5QuadForm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) x
      = p5Rsum n (fun i => d i * (p5MulVec L x i * p5MulVec L x i)) := by
  rw [p5QuadForm_ldl, p5QuadForm_diag]

/-- Every `Lᵀ D L` with nonnegative diagonal `D` has nonnegative quadratic form. -/
theorem p5QuadForm_ldl_nonneg {n : Nat} (L : p5Mat n n) (d x : p5Vec n)
    (hd : ∀ i, 0 ≤ d i) :
    0 ≤ p5QuadForm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) x := by
  rw [p5QuadForm_ldl]
  exact p5QuadForm_diag_nonneg d (p5MulVec L x) hd

/-- An `Lᵀ D L` matrix with diagonal `D` is symmetric. -/
theorem p5IsSymm_ldl {n : Nat} (L : p5Mat n n) (d : p5Vec n) :
    p5IsSymm (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) := by
  show p5Transpose (p5MMul (p5Transpose L) (p5MMul (p5Diag d) L)) = _
  rw [p5Transpose_mul, p5Transpose_mul, p5Transpose_involutive, p5Diag_symm d]
  rw [p5MMul_assoc]

/-! ## All-ones vector, sum of entries, trace -/

/-- All-ones vector. -/
def p5Ones (n : Nat) : p5Vec n := fun _ => 1

/-- Sum of all entries of a matrix. -/
def p5SumEntries {m n : Nat} (A : p5Mat m n) : Rat :=
  p5Rsum m (fun i => p5Rsum n (fun j => A i j))

/-- Trace of a square matrix. -/
def p5Trace {n : Nat} (A : p5Mat n n) : Rat := p5Rsum n (fun i => A i i)

theorem p5SumEntries_zero (m n : Nat) : p5SumEntries (p5MZero m n) = 0 := by
  simp only [p5SumEntries, p5MZero]
  rw [p5Rsum_congr (g := fun _ : Fin m => (0 : Rat)) (fun i => p5Rsum_zero n)]
  exact p5Rsum_zero m

theorem p5SumEntries_add {m n : Nat} (A B : p5Mat m n) :
    p5SumEntries (p5MAdd A B) = p5SumEntries A + p5SumEntries B := by
  simp only [p5SumEntries, p5MAdd]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun i => p5Rsum_add (fun j => A i j) (fun j => B i j))

theorem p5SumEntries_smul {m n : Nat} (c : Rat) (A : p5Mat m n) :
    p5SumEntries (p5MSmul c A) = c * p5SumEntries A := by
  simp only [p5SumEntries, p5MSmul]
  rw [← p5Rsum_mul_left c (fun i => p5Rsum n (fun j => A i j))]
  exact p5Rsum_congr (fun i => p5Rsum_mul_left c (fun j => A i j))

theorem p5SumEntries_neg {m n : Nat} (A : p5Mat m n) :
    p5SumEntries (p5MNeg A) = - p5SumEntries A := by
  simp only [p5SumEntries, p5MNeg]
  rw [← p5Rsum_neg (fun i => p5Rsum n (fun j => A i j))]
  exact p5Rsum_congr (fun i => p5Rsum_neg (fun j => A i j))

theorem p5SumEntries_transpose {m n : Nat} (A : p5Mat m n) :
    p5SumEntries (p5Transpose A) = p5SumEntries A := by
  simp only [p5SumEntries, p5Transpose]
  exact (p5Rsum_swap m n (fun i j => A i j)).symm

theorem p5SumEntries_eq_sum_cols {m n : Nat} (A : p5Mat m n) :
    p5SumEntries A = p5Rsum n (fun j => p5Rsum m (fun i => A i j)) := by
  simp only [p5SumEntries]
  exact p5Rsum_swap m n (fun i j => A i j)

theorem p5SumEntries_eq_dot_ones {m n : Nat} (A : p5Mat m n) :
    p5SumEntries A = p5Dot (p5Ones m) (p5MulVec A (p5Ones n)) := by
  simp only [p5SumEntries, p5Dot, p5MulVec, p5Ones]
  refine p5Rsum_congr (fun i => ?_)
  show p5Rsum n (fun j => A i j) = 1 * p5Rsum n (fun j => A i j * 1)
  rw [Rat.one_mul]
  exact (p5Rsum_congr (fun j => Rat.mul_one (A i j))).symm

theorem p5Trace_transpose {n : Nat} (A : p5Mat n n) :
    p5Trace (p5Transpose A) = p5Trace A := rfl

theorem p5Trace_add {n : Nat} (A B : p5Mat n n) :
    p5Trace (p5MAdd A B) = p5Trace A + p5Trace B := by
  simp only [p5Trace, p5MAdd]
  exact p5Rsum_add (fun i => A i i) (fun i => B i i)

theorem p5Trace_smul {n : Nat} (c : Rat) (A : p5Mat n n) :
    p5Trace (p5MSmul c A) = c * p5Trace A := by
  simp only [p5Trace, p5MSmul]
  exact p5Rsum_mul_left c (fun i => A i i)

theorem p5Trace_neg {n : Nat} (A : p5Mat n n) :
    p5Trace (p5MNeg A) = - p5Trace A := by
  simp only [p5Trace, p5MNeg]
  exact p5Rsum_neg (fun i => A i i)

theorem p5Trace_zero (n : Nat) : p5Trace (p5MZero n n) = 0 := by
  simp only [p5Trace, p5MZero]
  exact p5Rsum_zero n

theorem p5Trace_one (n : Nat) : p5Trace (p5MOne n) = (n : Rat) := by
  simp only [p5Trace, p5MOne]
  rw [p5Rsum_congr (g := fun _ : Fin n => (1 : Rat)) (fun i => by simp)]
  exact p5Rsum_one n

theorem p5Trace_mul_comm {m n : Nat} (A : p5Mat m n) (B : p5Mat n m) :
    p5Trace (p5MMul A B) = p5Trace (p5MMul B A) := by
  simp only [p5Trace, p5MMul]
  rw [p5Rsum_swap m n (fun i j => A i j * B j i)]
  exact p5Rsum_congr (fun j => p5Rsum_congr (fun i => Rat.mul_comm (A i j) (B j i)))

theorem p5Trace_gram {m n : Nat} (B : p5Mat m n) :
    p5Trace (p5MMul (p5Transpose B) B)
      = p5Rsum m (fun i => p5Rsum n (fun j => B i j * B i j)) := by
  simp only [p5Trace, p5MMul, p5Transpose]
  exact p5Rsum_swap n m (fun i j => B j i * B j i)

/-! ## Symmetry predicate -/

theorem p5IsSymm_iff {n : Nat} (A : p5Mat n n) :
    p5IsSymm A ↔ ∀ i j, A i j = A j i := by
  constructor
  · intro h i j
    exact (congrFun (congrFun h i) j).symm
  · intro h
    funext i j
    exact h j i

/-! ## Concrete kernel-computation sanity checks -/

/-- A concrete `2 × 2` rational matrix. -/
def p5Mat2 (a b c d : Rat) : p5Mat 2 2 :=
  fun i j => if i = 0 then (if j = 0 then a else b) else (if j = 0 then c else d)

/-- A concrete `2`-vector. -/
def p5Vec2 (a b : Rat) : p5Vec 2 := fun i => if i = 0 then a else b

theorem p5Sanity_quadForm :
    p5QuadForm (p5Mat2 1 2 3 4) (p5Vec2 1 1) = 10 := by
  simp only [p5QuadForm, p5Dot, p5MulVec, p5Rsum, p5Mat2, p5Vec2,
    Rat.mul_def', Rat.add_def']
  decide

theorem p5Sanity_gram_num :
    p5QuadForm (p5MMul (p5Transpose (p5Mat2 1 2 3 4)) (p5Mat2 1 2 3 4))
        (p5Vec2 1 1) = 58 := by
  simp only [p5QuadForm, p5Dot, p5MulVec, p5MMul, p5Transpose, p5Rsum, p5Mat2, p5Vec2,
    Rat.mul_def', Rat.add_def']
  decide

end Pod5

/-! # Round 2 extension: `rational_farkas` system algebra

Exact Frobenius pairing, dual slacks `S = sum_k y_k C_k`, dual objective
`y . rhs`, free-variable stationarity, reconstruction map `y = map @ u`,
and the symbolic Farkas identity

  `sum_b <S_b, X_b> = sum_k y_k * rhs_k`

for any system satisfying the primal equations and stationarity.  Also records
the compile-ready dimension/row/constraint counts of the corrected VQ model.
-/

namespace Pod5

/-! ## Full Frobenius pairing `<C, X> = sum_{i,j} C_ij X_ij` -/

/-- Full Frobenius (entrywise) pairing used by `verify_rational_farkas.py`. -/
def p5Pairing {m n : Nat} (C X : p5Mat m n) : Rat :=
  p5Rsum m (fun i => p5Rsum n (fun j => C i j * X i j))

theorem p5Pairing_zero_left {m n : Nat} (X : p5Mat m n) :
    p5Pairing (p5MZero m n) X = 0 := by
  simp only [p5Pairing, p5MZero]
  have h : (fun i : Fin m => p5Rsum n (fun j : Fin n => (0 : Rat) * X i j))
      = fun _ : Fin m => 0 := by
    funext i
    rw [p5Rsum_congr (g := fun _ : Fin n => (0 : Rat))
      (fun j => Rat.zero_mul (X i j))]
    exact p5Rsum_zero n
  rw [h]
  exact p5Rsum_zero m

theorem p5Pairing_zero_right {m n : Nat} (C : p5Mat m n) :
    p5Pairing C (p5MZero m n) = 0 := by
  simp only [p5Pairing, p5MZero]
  have h : (fun i : Fin m => p5Rsum n (fun j : Fin n => C i j * (0 : Rat)))
      = fun _ : Fin m => 0 := by
    funext i
    rw [p5Rsum_congr (g := fun _ : Fin n => (0 : Rat))
      (fun j => Rat.mul_zero (C i j))]
    exact p5Rsum_zero n
  rw [h]
  exact p5Rsum_zero m

theorem p5Pairing_add_left {m n : Nat} (C C' X : p5Mat m n) :
    p5Pairing (p5MAdd C C') X = p5Pairing C X + p5Pairing C' X := by
  simp only [p5Pairing, p5MAdd]
  rw [← p5Rsum_add]
  refine p5Rsum_congr (fun i => ?_)
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun j => Rat.add_mul (C i j) (C' i j) (X i j))

theorem p5Pairing_add_right {m n : Nat} (C X X' : p5Mat m n) :
    p5Pairing C (p5MAdd X X') = p5Pairing C X + p5Pairing C X' := by
  simp only [p5Pairing, p5MAdd]
  rw [← p5Rsum_add]
  refine p5Rsum_congr (fun i => ?_)
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun j => Rat.mul_add (C i j) (X i j) (X' i j))

theorem p5Pairing_smul_left {m n : Nat} (c : Rat) (C X : p5Mat m n) :
    p5Pairing (p5MSmul c C) X = c * p5Pairing C X := by
  simp only [p5Pairing, p5MSmul]
  rw [← p5Rsum_mul_left c (fun i => p5Rsum n (fun j => C i j * X i j))]
  refine p5Rsum_congr (fun i => ?_)
  rw [← p5Rsum_mul_left c (fun j => C i j * X i j)]
  exact p5Rsum_congr (fun j => Rat.mul_assoc c (C i j) (X i j))

theorem p5Pairing_smul_right {m n : Nat} (c : Rat) (C X : p5Mat m n) :
    p5Pairing C (p5MSmul c X) = c * p5Pairing C X := by
  simp only [p5Pairing, p5MSmul]
  rw [← p5Rsum_mul_left c (fun i => p5Rsum n (fun j => C i j * X i j))]
  refine p5Rsum_congr (fun i => ?_)
  rw [← p5Rsum_mul_left c (fun j => C i j * X i j)]
  exact p5Rsum_congr (fun j => p5Rat_mul_left_comm (C i j) c (X i j))

theorem p5Pairing_neg_left {m n : Nat} (C X : p5Mat m n) :
    p5Pairing (p5MNeg C) X = - p5Pairing C X := by
  simp only [p5Pairing, p5MNeg]
  rw [← p5Rsum_neg (fun i => p5Rsum n (fun j => C i j * X i j))]
  refine p5Rsum_congr (fun i => ?_)
  rw [← p5Rsum_neg (fun j => C i j * X i j)]
  exact p5Rsum_congr (fun j => Rat.neg_mul (C i j) (X i j))

theorem p5Pairing_comm {m n : Nat} (C X : p5Mat m n) :
    p5Pairing C X = p5Pairing X C :=
  p5Rsum_congr (fun i => p5Rsum_congr (fun j => Rat.mul_comm (C i j) (X i j)))

theorem p5Pairing_eq_sumEntries {m n : Nat} (C X : p5Mat m n) :
    p5Pairing C X = p5SumEntries (fun i j => C i j * X i j) := rfl

theorem p5Pairing_eq_trace_mul {m n : Nat} (C X : p5Mat m n) :
    p5Pairing C X = p5Trace (p5MMul C (p5Transpose X)) := rfl

theorem p5Pairing_transpose {m n : Nat} (C X : p5Mat m n) :
    p5Pairing (p5Transpose C) (p5Transpose X) = p5Pairing C X := by
  simp only [p5Pairing, p5Transpose]
  exact p5Rsum_swap n m (fun i j => C j i * X j i)

/-! ## Dual slacks, dual objective, free-variable stationarity -/

/-- Slack matrix `S(y) = sum_k y_k C_k` of a PSD block. -/
def p5Slack {L m n : Nat} (C : Fin L → p5Mat m n) (y : Fin L → Rat) : p5Mat m n :=
  fun i j => p5Rsum L (fun k => y k * C k i j)

/-- Dual objective pairing `y . rhs = sum_k y_k rhs_k`. -/
def p5DualObjective {L : Nat} (rhs y : Fin L → Rat) : Rat :=
  p5Rsum L (fun k => y k * rhs k)

/-- Free-variable stationarity `sum_k y_k F_{v,k} = 0` for every free variable `v`. -/
def p5FreeStationary {L V : Nat} (F : Fin V → Fin L → Rat) (y : Fin L → Rat) : Prop :=
  ∀ v : Fin V, p5Rsum L (fun k => y k * F v k) = 0

theorem p5Pairing_slack_left {L m n : Nat} (C : Fin L → p5Mat m n)
    (X : p5Mat m n) (y : Fin L → Rat) :
    p5Pairing (p5Slack C y) X = p5Rsum L (fun k => y k * p5Pairing (C k) X) := by
  induction L with
  | zero =>
    show p5Pairing (p5MZero m n) X = 0
    exact p5Pairing_zero_left X
  | succ L ih =>
    have hsplit : p5Slack C y
        = p5MAdd (p5Slack (fun k : Fin L => C k.castSucc) (fun k : Fin L => y k.castSucc))
                 (p5MSmul (y (Fin.last L)) (C (Fin.last L))) := by
      funext i j
      simp only [p5Slack, p5MAdd, p5MSmul, p5Rsum]
    rw [hsplit, p5Pairing_add_left, p5Pairing_smul_left]
    rw [ih (fun k : Fin L => C k.castSucc) (fun k : Fin L => y k.castSucc)]
    simp only [p5Rsum]

/-! ## Reconstruction map `y_full = map @ reduced_y` -/

/-- Apply the reconstruction map `M : L x R` to reduced multipliers `u`. -/
def p5Map {L R : Nat} (M : Fin L → Fin R → Rat) (u : Fin R → Rat) : Fin L → Rat :=
  fun k => p5Rsum R (fun r => M k r * u r)

theorem p5Map_add {L R : Nat} (M : Fin L → Fin R → Rat) (u v : Fin R → Rat) :
    p5Map M (fun r => u r + v r) = fun k => p5Map M u k + p5Map M v k := by
  funext k
  simp only [p5Map]
  rw [← p5Rsum_add]
  exact p5Rsum_congr (fun r => Rat.mul_add (M k r) (u r) (v r))

theorem p5Map_smul {L R : Nat} (M : Fin L → Fin R → Rat) (c : Rat)
    (u : Fin R → Rat) :
    p5Map M (fun r => c * u r) = fun k => c * p5Map M u k := by
  funext k
  simp only [p5Map]
  rw [← p5Rsum_mul_left c (fun r => M k r * u r)]
  exact p5Rsum_congr (fun r => p5Rat_mul_left_comm (M k r) c (u r))

theorem p5Map_zero {L R : Nat} (M : Fin L → Fin R → Rat) :
    p5Map M (fun _ => (0 : Rat)) = fun _ => (0 : Rat) := by
  funext k
  simp only [p5Map]
  rw [p5Rsum_congr (g := fun _ : Fin R => (0 : Rat))
    (fun r => Rat.mul_zero (M k r))]
  exact p5Rsum_zero R

theorem p5Map_id {L : Nat} (u : Fin L → Rat) :
    p5Map (fun k r : Fin L => if k = r then (1 : Rat) else 0) u = u := by
  funext k
  simp only [p5Map]
  have h : (fun r : Fin L => (if k = r then (1 : Rat) else 0) * u r)
      = (fun r : Fin L => if r = k then u r else 0) := by
    funext r
    by_cases hr : r = k
    · subst hr; simp
    · have hkr : k ≠ r := fun hh => hr hh.symm
      simp [hr, hkr]
  rw [h, p5Rsum_ite_apply k u]

theorem p5Map_comp {L M R : Nat} (A : Fin L → Fin M → Rat)
    (B : Fin M → Fin R → Rat) (u : Fin R → Rat) :
    p5Map A (p5Map B u)
      = p5Map (fun k r => p5Rsum M (fun s => A k s * B s r)) u := by
  funext k
  simp only [p5Map]
  have h1 : (fun s : Fin M => A k s * p5Rsum R (fun r => B s r * u r))
      = (fun s : Fin M => p5Rsum R (fun r => A k s * (B s r * u r))) := by
    funext s
    exact (p5Rsum_mul_left (A k s) (fun r => B s r * u r)).symm
  rw [h1, p5Rsum_swap M R (fun s r => A k s * (B s r * u r))]
  have h2 : (fun r : Fin R => p5Rsum M (fun s => A k s * B s r) * u r)
      = (fun r : Fin R => p5Rsum M (fun s => (A k s * B s r) * u r)) := by
    funext r
    exact (p5Rsum_mul_right (fun s => A k s * B s r) (u r)).symm
  rw [h2]
  exact p5Rsum_congr (fun r => p5Rsum_congr (fun s =>
    (Rat.mul_assoc (A k s) (B s r) (u r)).symm))

/-! ## Symbolic Farkas identity for a block system -/

theorem p5Farkas_slack_sum {L B : Nat} (size : Fin B → Nat)
    (C : (b : Fin B) → Fin L → p5Mat (size b) (size b))
    (X : (b : Fin B) → p5Mat (size b) (size b)) (y : Fin L → Rat) :
    p5Rsum B (fun b => p5Pairing (p5Slack (C b) y) (X b))
      = p5Rsum L (fun k => y k * p5Rsum B (fun b => p5Pairing (C b k) (X b))) := by
  rw [p5Rsum_congr (fun b => p5Pairing_slack_left (C b) (X b) y)]
  rw [p5Rsum_swap B L (fun b k => y k * p5Pairing (C b k) (X b))]
  exact p5Rsum_congr (fun k =>
    p5Rsum_mul_left (y k) (fun b => p5Pairing (C b k) (X b)))

/-- If the primal equations hold and `y` is free-variable-stationary, then the
weighted pairing of the computed slacks `S_b = sum_k y_k C_{b,k}` equals the
dual objective `y . rhs`. -/
theorem p5Farkas_identity {L B V : Nat} (size : Fin B → Nat)
    (C : (b : Fin B) → Fin L → p5Mat (size b) (size b))
    (X : (b : Fin B) → p5Mat (size b) (size b))
    (rhs : Fin L → Rat) (F : Fin V → Fin L → Rat) (z : Fin V → Rat) (y : Fin L → Rat)
    (hEq : ∀ k, p5Rsum B (fun b => p5Pairing (C b k) (X b))
        + p5Rsum V (fun v => F v k * z v) = rhs k)
    (hStat : p5FreeStationary F y) :
    p5Rsum B (fun b => p5Pairing (p5Slack (C b) y) (X b))
      = p5DualObjective rhs y := by
  rw [p5Farkas_slack_sum]
  have hterm : ∀ k, y k * p5Rsum B (fun b => p5Pairing (C b k) (X b))
      + y k * p5Rsum V (fun v => F v k * z v) = y k * rhs k := by
    intro k
    rw [← Rat.mul_add, hEq k]
  have hsum : p5Rsum L (fun k => y k * p5Rsum B (fun b => p5Pairing (C b k) (X b)))
      + p5Rsum L (fun k => y k * p5Rsum V (fun v => F v k * z v))
      = p5DualObjective rhs y := by
    rw [← p5Rsum_add]
    exact p5Rsum_congr (fun k => hterm k)
  have hzero : p5Rsum L (fun k => y k * p5Rsum V (fun v => F v k * z v)) = 0 := by
    rw [p5Rsum_congr (g := fun k => p5Rsum V (fun v => y k * (F v k * z v)))
      (fun k => (p5Rsum_mul_left (y k) (fun v => F v k * z v)).symm)]
    rw [p5Rsum_swap L V (fun k v => y k * (F v k * z v))]
    have hzero2 : ∀ v : Fin V, p5Rsum L (fun k => y k * (F v k * z v)) = 0 := by
      intro v
      have h1 : (fun k : Fin L => y k * (F v k * z v))
          = (fun k : Fin L => (y k * F v k) * z v) := by
        funext k
        exact (Rat.mul_assoc (y k) (F v k) (z v)).symm
      rw [h1, p5Rsum_mul_right (fun k => y k * F v k) (z v), hStat v, Rat.zero_mul]
    rw [p5Rsum_congr (g := fun _ : Fin V => (0 : Rat)) (fun v => hzero2 v)]
    exact p5Rsum_zero V
  rw [hzero, Rat.add_zero] at hsum
  exact hsum

/-! ## Corrected VQ model compile-ready interface data

These are *interface counts only* (no numerical model data, no certificate).
`p5VQBlockDims` lists the 32 realified symmetric block dimensions in the order
of the corrected `VQ_MODEL_INTERFACE.md`: 22 prior blocks followed by the 10
`VQ:*` blocks.  `p5VQBlockSvec n = n(n+1)/2` counts svec rows. -/

def p5VQOldDims : List Nat :=
  [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49,
   84, 40, 24, 12, 48, 24, 48, 24, 96, 48]

def p5VQVQDims : List Nat := [84, 40, 24, 12, 48, 24, 48, 24, 96, 48]

def p5VQBlockDims : List Nat := p5VQOldDims ++ p5VQVQDims

def p5VQBlockSvec (n : Nat) : Nat := n * (n + 1) / 2

def p5SvecTotal (L : List Nat) : Nat := (L.map p5VQBlockSvec).sum

def p5VQIneqCount : Nat := 44
def p5VQEqCount : Nat := 749

theorem p5VQOldDims_length : p5VQOldDims.length = 22 := by decide
theorem p5VQVQDims_length : p5VQVQDims.length = 10 := by decide
theorem p5VQBlockDims_length : p5VQBlockDims.length = 32 := by decide
theorem p5VQBlockDims_max_le_96 :
    p5VQBlockDims.all (fun n => decide (n ≤ 96)) = true := by decide
theorem p5VQOldDims_svec : p5SvecTotal p5VQOldDims = 19496 := by decide
theorem p5VQVQDims_svec : p5SvecTotal p5VQVQDims = 13552 := by decide
theorem p5VQBlockDims_svec : p5SvecTotal p5VQBlockDims = 33048 := by decide
theorem p5VQSystemBlockCount : p5VQBlockDims.length + p5VQIneqCount = 76 := by decide
theorem p5VQCountsTriple :
    p5VQBlockDims.length = 32 ∧ p5VQIneqCount = 44 ∧ p5VQEqCount = 749 := by decide

/-! ## Concrete rational_farkas arithmetic fixture (not model data)

A 2-block, 2-equation toy system over `Rat` with an explicit multiplier
`y = (1, 0)`, used only to kernel-check the arithmetic of `p5Pairing`,
`p5Slack`, `p5DualObjective` and `p5FreeStationary` on concrete numerals. -/

def p5FxRhs : Fin 2 → Rat := fun k => if k.val = 0 then -1 else 0

def p5FxF : Fin 1 → Fin 2 → Rat := fun _ k => if k.val = 0 then 0 else 1

def p5FxC : Fin 2 → p5Mat 2 2 :=
  fun k i j =>
    if k.val = 0 then (if i.val = 0 then (if j.val = 0 then 1 else 0) else 0)
    else (if i.val = 1 then (if j.val = 1 then 1 else 0) else 0)

def p5FxY : Fin 2 → Rat := fun k => if k.val = 0 then 1 else 0

theorem p5Fx_objective : p5DualObjective p5FxRhs p5FxY = -1 := by
  simp only [p5DualObjective, p5Rsum, p5FxRhs, p5FxY, Rat.mul_def', Rat.add_def']
  decide

theorem p5Fx_stationary : p5FreeStationary p5FxF p5FxY := by
  unfold p5FreeStationary
  intro v
  simp only [p5Rsum, p5FxF, p5FxY, Rat.mul_def', Rat.add_def']
  decide

theorem p5Fx_slack_00 : p5Slack p5FxC p5FxY 0 0 = 1 := by
  simp only [p5Slack, p5Rsum, p5FxC, p5FxY, Rat.mul_def', Rat.add_def']
  decide

theorem p5Fx_slack_11 : p5Slack p5FxC p5FxY 1 1 = 0 := by
  simp only [p5Slack, p5Rsum, p5FxC, p5FxY, Rat.mul_def', Rat.add_def']
  decide

theorem p5Fx_pairing_add :
    p5Pairing (p5Slack p5FxC p5FxY) (p5MOne 2)
      = p5Pairing (p5FxC 0) (p5MOne 2) := by
  simp only [p5Slack, p5Pairing, p5Rsum, p5MOne, p5FxC, p5FxY,
    Rat.mul_def', Rat.add_def']
  decide

end Pod5

/-! ## Axiom audit (Round 2) -/

#print axioms Pod5.p5Rsum_zero
#print axioms Pod5.p5Rsum_congr
#print axioms Pod5.p5Rsum_add
#print axioms Pod5.p5Rsum_neg
#print axioms Pod5.p5Rsum_sub
#print axioms Pod5.p5Rsum_mul_left
#print axioms Pod5.p5Rsum_mul_right
#print axioms Pod5.p5Rsum_swap
#print axioms Pod5.p5Rsum_ite_eq
#print axioms Pod5.p5Rsum_ite_apply
#print axioms Pod5.p5Rsum_one
#print axioms Pod5.p5Rat_mul_self_nonneg
#print axioms Pod5.p5Rsum_nonneg
#print axioms Pod5.p5VAdd_comm
#print axioms Pod5.p5VAdd_assoc
#print axioms Pod5.p5VZero_add
#print axioms Pod5.p5VAdd_zero
#print axioms Pod5.p5VNeg_add_cancel
#print axioms Pod5.p5VAdd_neg_cancel
#print axioms Pod5.p5VSub_eq_add_neg
#print axioms Pod5.p5VSmul_add
#print axioms Pod5.p5VAdd_smul
#print axioms Pod5.p5VSmul_smul
#print axioms Pod5.p5VSmul_one
#print axioms Pod5.p5VSmul_zero
#print axioms Pod5.p5VNeg_eq_smul
#print axioms Pod5.p5Dot_comm
#print axioms Pod5.p5Dot_add_left
#print axioms Pod5.p5Dot_add_right
#print axioms Pod5.p5Dot_smul_left
#print axioms Pod5.p5Dot_smul_right
#print axioms Pod5.p5Dot_zero_left
#print axioms Pod5.p5Dot_zero_right
#print axioms Pod5.p5Dot_neg_left
#print axioms Pod5.p5Dot_neg_right
#print axioms Pod5.p5Dot_self_nonneg
#print axioms Pod5.p5MAdd_comm
#print axioms Pod5.p5MAdd_assoc
#print axioms Pod5.p5MZero_add
#print axioms Pod5.p5MAdd_zero
#print axioms Pod5.p5MNeg_add_cancel
#print axioms Pod5.p5MAdd_neg_cancel
#print axioms Pod5.p5MSub_eq_add_neg
#print axioms Pod5.p5MSmul_add
#print axioms Pod5.p5MAdd_smul
#print axioms Pod5.p5MSmul_smul
#print axioms Pod5.p5MSmul_one
#print axioms Pod5.p5MSmul_zero
#print axioms Pod5.p5MSmul_neg
#print axioms Pod5.p5MNeg_eq_smul
#print axioms Pod5.p5Transpose_involutive
#print axioms Pod5.p5Transpose_add
#print axioms Pod5.p5Transpose_smul
#print axioms Pod5.p5Transpose_neg
#print axioms Pod5.p5Transpose_zero
#print axioms Pod5.p5Transpose_one
#print axioms Pod5.p5Rat_mul_rotate
#print axioms Pod5.p5MMul_assoc
#print axioms Pod5.p5MAdd_mul
#print axioms Pod5.p5MMul_add
#print axioms Pod5.p5MSmul_mul
#print axioms Pod5.p5MMul_smul
#print axioms Pod5.p5Transpose_mul
#print axioms Pod5.p5MMul_zero_left
#print axioms Pod5.p5MMul_zero_right
#print axioms Pod5.p5MMul_one_left
#print axioms Pod5.p5MMul_one_right
#print axioms Pod5.p5MulVec_add
#print axioms Pod5.p5MulVec_smul
#print axioms Pod5.p5MulVec_zero
#print axioms Pod5.p5MulVec_zero_mat
#print axioms Pod5.p5MulVec_add_mat
#print axioms Pod5.p5MulVec_smul_mat
#print axioms Pod5.p5MulVec_one
#print axioms Pod5.p5MulVec_mul
#print axioms Pod5.p5Row_transpose
#print axioms Pod5.p5Col_transpose
#print axioms Pod5.p5Row_add
#print axioms Pod5.p5Col_add
#print axioms Pod5.p5Row_smul
#print axioms Pod5.p5Col_smul
#print axioms Pod5.p5MulVec_eq_dot_row
#print axioms Pod5.p5MulVec_transpose_eq_dot_col
#print axioms Pod5.p5MMul_entry
#print axioms Pod5.p5Bilin_zero_left
#print axioms Pod5.p5Bilin_zero_right
#print axioms Pod5.p5Bilin_add_left
#print axioms Pod5.p5Bilin_add_right
#print axioms Pod5.p5Bilin_smul_left
#print axioms Pod5.p5Bilin_smul_right
#print axioms Pod5.p5Bilin_add_mat_left
#print axioms Pod5.p5Bilin_smul_mat_left
#print axioms Pod5.p5Bilin_transpose
#print axioms Pod5.p5QuadForm_add_mat
#print axioms Pod5.p5QuadForm_smul_mat
#print axioms Pod5.p5QuadForm_zero_mat
#print axioms Pod5.p5QuadForm_neg_mat
#print axioms Pod5.p5QuadForm_sub_mat
#print axioms Pod5.p5QuadForm_transpose
#print axioms Pod5.p5QuadForm_gram
#print axioms Pod5.p5QuadForm_gram_nonneg
#print axioms Pod5.p5Rat_mul_left_comm
#print axioms Pod5.p5Diag_symm
#print axioms Pod5.p5MulVec_diag
#print axioms Pod5.p5QuadForm_diag
#print axioms Pod5.p5QuadForm_diag_nonneg
#print axioms Pod5.p5QuadForm_ldl
#print axioms Pod5.p5QuadForm_ldl_expand
#print axioms Pod5.p5QuadForm_ldl_nonneg
#print axioms Pod5.p5IsSymm_ldl
#print axioms Pod5.p5SumEntries_zero
#print axioms Pod5.p5SumEntries_add
#print axioms Pod5.p5SumEntries_smul
#print axioms Pod5.p5SumEntries_neg
#print axioms Pod5.p5SumEntries_transpose
#print axioms Pod5.p5SumEntries_eq_sum_cols
#print axioms Pod5.p5SumEntries_eq_dot_ones
#print axioms Pod5.p5Trace_transpose
#print axioms Pod5.p5Trace_add
#print axioms Pod5.p5Trace_smul
#print axioms Pod5.p5Trace_neg
#print axioms Pod5.p5Trace_zero
#print axioms Pod5.p5Trace_one
#print axioms Pod5.p5Trace_mul_comm
#print axioms Pod5.p5Trace_gram
#print axioms Pod5.p5IsSymm_iff
#print axioms Pod5.p5Sanity_quadForm
#print axioms Pod5.p5Sanity_gram_num
#print axioms Pod5.p5Pairing_zero_left
#print axioms Pod5.p5Pairing_zero_right
#print axioms Pod5.p5Pairing_add_left
#print axioms Pod5.p5Pairing_add_right
#print axioms Pod5.p5Pairing_smul_left
#print axioms Pod5.p5Pairing_smul_right
#print axioms Pod5.p5Pairing_neg_left
#print axioms Pod5.p5Pairing_comm
#print axioms Pod5.p5Pairing_eq_sumEntries
#print axioms Pod5.p5Pairing_eq_trace_mul
#print axioms Pod5.p5Pairing_transpose
#print axioms Pod5.p5Pairing_slack_left
#print axioms Pod5.p5Map_add
#print axioms Pod5.p5Map_smul
#print axioms Pod5.p5Map_zero
#print axioms Pod5.p5Map_id
#print axioms Pod5.p5Map_comp
#print axioms Pod5.p5Farkas_slack_sum
#print axioms Pod5.p5Farkas_identity
#print axioms Pod5.p5VQOldDims_length
#print axioms Pod5.p5VQVQDims_length
#print axioms Pod5.p5VQBlockDims_length
#print axioms Pod5.p5VQBlockDims_max_le_96
#print axioms Pod5.p5VQOldDims_svec
#print axioms Pod5.p5VQVQDims_svec
#print axioms Pod5.p5VQBlockDims_svec
#print axioms Pod5.p5VQSystemBlockCount
#print axioms Pod5.p5VQCountsTriple
#print axioms Pod5.p5Fx_objective
#print axioms Pod5.p5Fx_stationary
#print axioms Pod5.p5Fx_slack_00
#print axioms Pod5.p5Fx_slack_11
#print axioms Pod5.p5Fx_pairing_add

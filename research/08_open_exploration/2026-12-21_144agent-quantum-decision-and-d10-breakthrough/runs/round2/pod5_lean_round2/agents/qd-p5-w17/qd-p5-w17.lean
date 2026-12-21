import Init
import Init.Omega

/-!
# Pod 5 worker qd-p5-w17 (Round 2): rational_farkas block PSD readiness

Reuses the Round-1 kernel-certified exact rational symmetric PSD checker
`p5PsdCheck` (fixed-order diagonal LDL^T / Schur complement with zero-row
dropping; `p5PsdCheck_sound : p5PsdCheck n A = true -> p5Symm A and p5PSD A`).

Round-2 additions connect this checker to `checks/verify_rational_farkas.py`
v1.0.1 block PSD obligations:
* `p5BlockPSD S := p5Symm S and p5PSD S` and `p5BlockPSD_of_check`;
* `p5Frob` (Frobenius pairing) and `p5Frob_rankOne` showing the
  rational_farkas pairing of a rank-one primal block `x x^T` with a dual block
  is exactly `p5QForm S x`;
* `p5DenseBlock` / `p5SparseBlock` embed JSON dense block matrices and
  `{"sparse": [[i,j,rat],...]}` upper-triangle blocks into matrices;
* exact rational fixtures (kernel `decide +kernel`):
  - dense PSD Pod4 `qd-p4-w14` blocks `proto_VQ_A2std_d6` (6x6) and
    `proto_VQ_A2_std_d12` (12x12) accepted;
  - dense rational PSD 3x3 with non-integer coefficients accepted;
  - sparse rational 8x8 tridiagonal PSD (`1/2` diag, `-1/4` offdiag) accepted;
  - dense indefinite 3x3 rejected;
  - symmetry-tampered copy of the 6x6 dense block (entry (0,1) -7 -> 7)
    rejected;
  - sparse `[[0,1],[1,0]]` (zero diag / nonzero offdiag) rejected.
The earlier Round-1 declarations (definitions, sum library, Schur identity,
soundness, examples, PD completeness) are retained unchanged.

All declaration axioms are exported at the end via `#print axioms`.
-/

namespace Pod5

def p5Sum : (n : Nat) → (Fin n → Rat) → Rat
  | 0, _ => 0
  | n + 1, f => f 0 + p5Sum n (fun i => f i.succ)

@[simp] theorem p5Sum_zero (f : Fin 0 → Rat) : p5Sum 0 f = 0 := rfl

@[simp] theorem p5Sum_succ (n : Nat) (f : Fin (n + 1) → Rat) :
    p5Sum (n + 1) f = f 0 + p5Sum n (fun i => f i.succ) := rfl

theorem p5Sum_congr {n : Nat} {f g : Fin n → Rat} (h : ∀ i, f i = g i) :
    p5Sum n f = p5Sum n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
      rw [p5Sum_succ, p5Sum_succ]
      rw [h 0]
      rw [ih (fun i => h i.succ)]

theorem p5Sum_add {n : Nat} (f g : Fin n → Rat) :
    p5Sum n (fun i => f i + g i) = p5Sum n f + p5Sum n g := by
  induction n with
  | zero =>
      simp only [p5Sum_zero]
      grind
  | succ n ih =>
      simp only [p5Sum_succ]
      rw [ih (fun i => f i.succ) (fun i => g i.succ)]
      grind

theorem p5Sum_sub {n : Nat} (f g : Fin n → Rat) :
    p5Sum n (fun i => f i - g i) = p5Sum n f - p5Sum n g := by
  induction n with
  | zero =>
      simp only [p5Sum_zero]
      grind
  | succ n ih =>
      simp only [p5Sum_succ]
      rw [ih (fun i => f i.succ) (fun i => g i.succ)]
      grind

theorem p5Sum_mul_left {n : Nat} (c : Rat) (f : Fin n → Rat) :
    p5Sum n (fun i => c * f i) = c * p5Sum n f := by
  induction n with
  | zero =>
      simp only [p5Sum_zero]
      simp
  | succ n ih =>
      simp only [p5Sum_succ]
      rw [ih (fun i => f i.succ)]
      rw [Rat.mul_add]

theorem p5Sum_mul_right {n : Nat} (f : Fin n → Rat) (c : Rat) :
    p5Sum n (fun i => f i * c) = p5Sum n f * c := by
  induction n with
  | zero =>
      simp only [p5Sum_zero]
      simp
  | succ n ih =>
      simp only [p5Sum_succ]
      rw [ih (fun i => f i.succ)]
      rw [Rat.add_mul]

theorem p5Sum_nonneg {n : Nat} {f : Fin n → Rat} (h : ∀ i, 0 ≤ f i) :
    0 ≤ p5Sum n f := by
  induction n with
  | zero => exact Rat.le_refl
  | succ n ih =>
      rw [p5Sum_succ]
      exact Rat.add_nonneg (h 0) (ih (fun i => h i.succ))

theorem p5Sum_mul_sum {n : Nat} (f g : Fin n → Rat) :
    p5Sum n f * p5Sum n g =
      p5Sum n (fun i => p5Sum n (fun j => f i * g j)) := by
  induction n with
  | zero =>
      simp only [p5Sum_zero]
      grind
  | succ n ih =>
      simp only [p5Sum_succ]
      rw [p5Sum_mul_left (f 0) (fun j => g j.succ)]
      rw [p5Sum_add]
      rw [p5Sum_mul_right (fun i => f i.succ) (g 0)]
      rw [← ih (fun i => f i.succ) (fun i => g i.succ)]
      grind


theorem p5Sum_comm {n : Nat} (F : Fin n → Fin n → Rat) :
    p5Sum n (fun i => p5Sum n (fun j => F i j)) =
      p5Sum n (fun j => p5Sum n (fun i => F i j)) := by
  induction n with
  | zero => rfl
  | succ n ih =>
      simp only [p5Sum_succ]
      rw [p5Sum_add (fun i => F i.succ 0)
        (fun i => p5Sum n (fun j => F i.succ j.succ))]
      rw [p5Sum_add (fun j => F 0 j.succ)
        (fun j => p5Sum n (fun i => F i.succ j.succ))]
      rw [ih (fun i j => F i.succ j.succ)]
      grind

/-! ## Boolean universal quantification over `Fin n` -/

def p5All : (n : Nat) → (Fin n → Bool) → Bool
  | 0, _ => true
  | n + 1, p => p 0 && p5All n (fun i => p i.succ)

theorem p5All_spec : (n : Nat) → (p : Fin n → Bool) →
    (p5All n p = true ↔ ∀ i : Fin n, p i = true)
  | 0, p => by
      constructor
      · intro _ i
        exact Fin.elim0 i
      · intro _; rfl
  | n + 1, p => by
      simp only [p5All, Bool.and_eq_true]
      rw [p5All_spec n (fun i => p i.succ)]
      constructor
      · rintro ⟨h0, hs⟩ i
        refine Fin.cases ?_ ?_ i
        · exact h0
        · intro k; exact hs k
      · intro h
        exact ⟨h 0, fun k => h k.succ⟩

/-! ## Matrices, symmetry, and the executable checker -/

def p5Symm {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ i j : Fin n, A i j = A j i

def p5SymmCheck {n : Nat} (A : Fin n → Fin n → Rat) : Bool :=
  p5All n (fun i => p5All n (fun j => decide (A i j = A j i)))

theorem p5SymmCheck_spec {n : Nat} {A : Fin n → Fin n → Rat}
    (h : p5SymmCheck A = true) : p5Symm A := by
  intro i j
  unfold p5SymmCheck at h
  have h1 : p5All n (fun j => decide (A i j = A j i)) = true :=
    (p5All_spec n (fun i => p5All n (fun j => decide (A i j = A j i)))).mp h i
  exact of_decide_eq_true ((p5All_spec n (fun j => decide (A i j = A j i))).mp h1 j)

theorem p5SymmCheck_true {n : Nat} {A : Fin n → Fin n → Rat} (h : p5Symm A) :
    p5SymmCheck A = true := by
  unfold p5SymmCheck
  rw [p5All_spec]
  intro i
  rw [p5All_spec]
  intro j
  exact decide_eq_true (h i j)

def p5RowZero {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat) : Bool :=
  p5All (n + 1) (fun j => decide (A 0 j = 0))

theorem p5RowZero_spec {n : Nat} {A : Fin (n + 1) → Fin (n + 1) → Rat}
    (h : p5RowZero A = true) : ∀ j, A 0 j = 0 := by
  intro j
  unfold p5RowZero at h
  exact of_decide_eq_true ((p5All_spec (n + 1) (fun j => decide (A 0 j = 0))).mp h j)

theorem p5RowZero_true {n : Nat} {A : Fin (n + 1) → Fin (n + 1) → Rat}
    (h : ∀ j, A 0 j = 0) : p5RowZero A = true := by
  unfold p5RowZero
  rw [p5All_spec]
  intro j
  exact decide_eq_true (h j)

/-- The Schur complement of a matrix `A` with pivot `A 0 0`. -/
def p5Schur {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat) :
    Fin n → Fin n → Rat :=
  fun i j => A i.succ j.succ - A i.succ 0 * A 0 j.succ / A 0 0

/-- The trailing `n × n` principal submatrix after deleting row/column 0. -/
def p5Rest {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat) :
    Fin n → Fin n → Rat :=
  fun i j => A i.succ j.succ

/-- Executable exact rational PSD checker: diagonal LDL^T elimination in
fixed order, dropping a zero diagonal row only after the whole row is
certified zero, and rejecting a negative diagonal. Structural recursion on
`n` makes it total. -/
def p5PsdCheck : (n : Nat) → (Fin n → Fin n → Rat) → Bool
  | 0, _ => true
  | n + 1, A =>
      p5SymmCheck A &&
        (if A 0 0 > 0 then
           p5PsdCheck n (p5Schur A)
         else if A 0 0 = 0 then
           p5RowZero A && p5PsdCheck n (p5Rest A)
         else false)

/-- Total by structural recursion on the matrix size. -/
theorem p5PsdCheck_total (n : Nat) (A : Fin n → Fin n → Rat) :
    p5PsdCheck n A = true ∨ p5PsdCheck n A = false := by
  cases h : p5PsdCheck n A <;> simp


/-! ## The quadratic form `x^T A x` and positive semidefiniteness -/

def p5QForm {n : Nat} (A : Fin n → Fin n → Rat) (x : Fin n → Rat) : Rat :=
  p5Sum n (fun i => x i * p5Sum n (fun j => A i j * x j))

def p5PSD {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ x : Fin n → Rat, 0 ≤ p5QForm A x

theorem p5Sum_const_zero (n : Nat) :
    p5Sum n (fun _ : Fin n => (0 : Rat)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih =>
      simp only [p5Sum_succ]
      rw [ih]
      grind

theorem p5SqNonneg (x : Rat) : 0 ≤ x * x := by
  rcases Rat.le_total (a := (0 : Rat)) (b := x) with h | h
  · exact Rat.mul_nonneg h h
  · have h' : 0 ≤ -x := by grind
    have hm := Rat.mul_nonneg h' h'
    have heq : (-x) * (-x) = x * x := by grind
    rw [← heq]
    exact hm

/-- Split the quadratic form at coordinate `0`. -/
theorem p5QForm_succ {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat)
    (x : Fin (n + 1) → Rat) :
    p5QForm A x =
      x 0 * (A 0 0 * x 0 + p5Sum n (fun j => A 0 j.succ * x j.succ))
      + p5Sum n (fun i => x i.succ *
          (A i.succ 0 * x 0 + p5Sum n (fun j => A i.succ j.succ * x j.succ))) := by
  unfold p5QForm
  simp only [p5Sum_succ]

/-- Symmetric split of the quadratic form at coordinate `0`, with
`L = Σ_j A_{0,j+1} x_{j+1}`. -/
theorem p5QForm_succ_symm {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat)
    (hsym : p5Symm A) (x : Fin (n + 1) → Rat) :
    p5QForm A x =
      A 0 0 * x 0 * x 0
      + x 0 * p5Sum n (fun j => A 0 j.succ * x j.succ)
      + p5Sum n (fun j => A 0 j.succ * x j.succ) * x 0
      + p5Sum n (fun i => x i.succ *
          p5Sum n (fun j => A i.succ j.succ * x j.succ)) := by
  rw [p5QForm_succ]
  -- expand the second block
  have hsplit : ∀ i : Fin n,
      x i.succ * (A i.succ 0 * x 0 + p5Sum n (fun j => A i.succ j.succ * x j.succ))
        = x i.succ * (A i.succ 0 * x 0)
          + x i.succ * p5Sum n (fun j => A i.succ j.succ * x j.succ) := by
    intro i
    rw [Rat.mul_add]
  rw [p5Sum_congr hsplit]
  rw [p5Sum_add]
  -- cross block: sum of x_{i+1} * (A_{i+1,0} * x_0)
  have hcross : ∀ i : Fin n,
      x i.succ * (A i.succ 0 * x 0) = (x i.succ * A 0 i.succ) * x 0 := by
    intro i
    rw [hsym i.succ 0]
    grind
  rw [p5Sum_congr hcross]
  rw [p5Sum_mul_right (fun i => x i.succ * A 0 i.succ) (x 0)]
  have hL : p5Sum n (fun i => x i.succ * A 0 i.succ)
      = p5Sum n (fun j => A 0 j.succ * x j.succ) := by
    apply p5Sum_congr
    intro i
    rw [Rat.mul_comm]
  rw [hL]
  rw [Rat.mul_add]
  grind


theorem p5Sum_div_right {n : Nat} (f : Fin n → Rat) (a : Rat) :
    p5Sum n (fun i => f i / a) = p5Sum n f / a := by
  simp only [Rat.div_def]
  exact p5Sum_mul_right f a⁻¹

/-- Quadratic form of the Schur complement: deleting the pivot row/column
removes the rank-one term `(1/a) L^2`. -/
theorem p5QForm_schur {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat)
    (hsym : p5Symm A) (y : Fin n → Rat) :
    p5QForm (p5Schur A) y =
      p5Sum n (fun i => y i * p5Sum n (fun j => A i.succ j.succ * y j))
      - (1 / A 0 0) *
          p5Sum n (fun j => A 0 j.succ * y j)
          * p5Sum n (fun j => A 0 j.succ * y j) := by
  unfold p5QForm p5Schur
  have hinner : ∀ i : Fin n,
      p5Sum n (fun j => (A i.succ j.succ - A i.succ 0 * A 0 j.succ / A 0 0) * y j)
        = p5Sum n (fun j => A i.succ j.succ * y j)
          - (A i.succ 0 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j) := by
    intro i
    rw [← p5Sum_mul_left (A i.succ 0 / A 0 0) (fun j => A 0 j.succ * y j)]
    rw [← p5Sum_sub (fun j => A i.succ j.succ * y j)
          (fun j => (A i.succ 0 / A 0 0) * (A 0 j.succ * y j))]
    apply p5Sum_congr
    intro j
    grind
  have houter : ∀ i : Fin n,
      y i * p5Sum n (fun j => (A i.succ j.succ - A i.succ 0 * A 0 j.succ / A 0 0) * y j)
      = y i * (p5Sum n (fun j => A i.succ j.succ * y j)
          - (A i.succ 0 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j)) := by
    intro i
    rw [hinner i]
  rw [p5Sum_congr houter]
  have hdist : ∀ i : Fin n,
      y i * (p5Sum n (fun j => A i.succ j.succ * y j)
          - (A i.succ 0 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j))
      = y i * p5Sum n (fun j => A i.succ j.succ * y j)
        - y i * ((A i.succ 0 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j)) := by
    intro i
    grind
  rw [p5Sum_congr hdist]
  rw [p5Sum_sub (fun i => y i * p5Sum n (fun j => A i.succ j.succ * y j))
        (fun i => y i * ((A i.succ 0 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j)))]
  have hS2 :
      p5Sum n (fun i => y i * ((A i.succ 0 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j)))
      = (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j)
          * p5Sum n (fun j => A 0 j.succ * y j) := by
    have h1 : ∀ i : Fin n,
        y i * ((A i.succ 0 / A 0 0) * p5Sum n (fun j => A 0 j.succ * y j))
        = (y i * (A i.succ 0 / A 0 0)) * p5Sum n (fun j => A 0 j.succ * y j) := by
      intro i
      grind
    rw [p5Sum_congr h1]
    rw [p5Sum_mul_right (fun i => y i * (A i.succ 0 / A 0 0))
          (p5Sum n (fun j => A 0 j.succ * y j))]
    have h2 : ∀ i : Fin n,
        y i * (A i.succ 0 / A 0 0) = (y i * A 0 i.succ) / A 0 0 := by
      intro i
      rw [hsym i.succ 0]
      grind
    rw [p5Sum_congr h2]
    rw [p5Sum_div_right (fun i => y i * A 0 i.succ) (A 0 0)]
    have h3 : p5Sum n (fun i => y i * A 0 i.succ)
        = p5Sum n (fun j => A 0 j.succ * y j) := by
      apply p5Sum_congr
      intro i
      rw [Rat.mul_comm]
    rw [h3]
    grind
  rw [hS2]

/-- Exact Schur-complement decomposition of the quadratic form. -/
theorem p5QForm_schur_decomp {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat)
    (hsym : p5Symm A) (ha : A 0 0 ≠ 0) (x : Fin (n + 1) → Rat) :
    p5QForm A x =
      A 0 0 * (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ)) *
          (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ))
      + p5QForm (p5Schur A) (fun i => x i.succ) := by
  rw [p5QForm_succ_symm A hsym x]
  rw [p5QForm_schur A hsym (fun i => x i.succ)]
  have hinv : A 0 0 * (1 / A 0 0) = 1 := by
    simp only [Rat.div_def, Rat.one_mul]
    exact Rat.mul_inv_cancel (A 0 0) ha
  grind

/-- Zero-pivot step: if the pivot diagonal entry and its entire row vanish,
the quadratic form is that of the trailing principal submatrix. -/
theorem p5QForm_zero_decomp {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat)
    (hsym : p5Symm A) (ha : A 0 0 = 0) (hrow : ∀ j, A 0 j = 0)
    (x : Fin (n + 1) → Rat) :
    p5QForm A x = p5QForm (p5Rest A) (fun i => x i.succ) := by
  rw [p5QForm_succ]
  have hzero1 : p5Sum n (fun j => A 0 j.succ * x j.succ) = 0 := by
    have hc : ∀ j : Fin n, A 0 j.succ * x j.succ = 0 := by
      intro j
      rw [hrow j.succ]
      grind
    rw [p5Sum_congr hc]
    exact p5Sum_const_zero n
  rw [hzero1]
  have hfirst : x 0 * (A 0 0 * x 0 + 0) = 0 := by
    rw [ha]
    grind
  rw [hfirst]
  have hblock2 : ∀ i : Fin n,
      x i.succ * (A i.succ 0 * x 0 + p5Sum n (fun j => A i.succ j.succ * x j.succ))
      = x i.succ * p5Sum n (fun j => A i.succ j.succ * x j.succ) := by
    intro i
    have hcol : A i.succ 0 = 0 := by
      rw [hsym i.succ 0]
      exact hrow i.succ
    rw [hcol]
    grind
  rw [p5Sum_congr hblock2]
  unfold p5QForm p5Rest
  grind


/-- Inductive Schur-complement PSD lemma (positive pivot at index `0`). -/
theorem p5Schur_step {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat)
    (hsym : p5Symm A) (hpos : 0 < A 0 0)
    (hS : p5PSD (p5Schur A)) : p5PSD A := by
  intro x
  have hdec := p5QForm_schur_decomp A hsym (Rat.ne_of_gt hpos) x
  rw [hdec]
  have hSx : 0 ≤ p5QForm (p5Schur A) (fun i => x i.succ) := hS (fun i => x i.succ)
  have hsq : 0 ≤ (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ)) *
      (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ)) :=
    p5SqNonneg _
  have hprod : 0 ≤ A 0 0 * (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ)) *
      (x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ)) := by
    rw [Rat.mul_assoc]
    exact Rat.mul_nonneg (Rat.le_of_lt hpos) hsq
  exact Rat.add_nonneg hprod hSx

/-- Zero-pivot PSD lemma: a zero diagonal with a zero row can be dropped. -/
theorem p5Zero_step {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat)
    (hsym : p5Symm A) (ha : A 0 0 = 0) (hrow : ∀ j, A 0 j = 0)
    (hR : p5PSD (p5Rest A)) : p5PSD A := by
  intro x
  rw [p5QForm_zero_decomp A hsym ha hrow x]
  exact hR (fun i => x i.succ)

/-- Soundness of the executable checker: if `p5PsdCheck n A = true`, then
`A` is symmetric and positive semidefinite. Proved by induction on the
matrix size; each step uses the Schur-complement or zero-row decomposition. -/
theorem p5PsdCheck_sound : (n : Nat) → (A : Fin n → Fin n → Rat) →
    p5PsdCheck n A = true → p5Symm A ∧ p5PSD A
  | 0, A, _ => by
      constructor
      · intro i
        exact Fin.elim0 i
      · intro x
        exact Rat.le_refl
  | n + 1, A, h => by
      unfold p5PsdCheck at h
      rw [Bool.and_eq_true] at h
      obtain ⟨hsymB, hrest⟩ := h
      have hsym : p5Symm A := p5SymmCheck_spec hsymB
      refine ⟨hsym, ?_⟩
      by_cases hpos : A 0 0 > 0
      · rw [if_pos hpos] at hrest
        have hS : p5PSD (p5Schur A) :=
          (p5PsdCheck_sound n (p5Schur A) hrest).2
        exact p5Schur_step A hsym hpos hS
      · rw [if_neg hpos] at hrest
        by_cases hzero : A 0 0 = 0
        · rw [if_pos hzero, Bool.and_eq_true] at hrest
          obtain ⟨hrowB, hrestB⟩ := hrest
          have hrow : ∀ j, A 0 j = 0 := p5RowZero_spec hrowB
          have hR : p5PSD (p5Rest A) :=
            (p5PsdCheck_sound n (p5Rest A) hrestB).2
          exact p5Zero_step A hsym hzero hrow hR
        · rw [if_neg hzero] at hrest
          cases hrest

/-- Main corollary: checker acceptance yields positive semidefiniteness. -/
theorem p5PsdCheck_psd {n : Nat} {A : Fin n → Fin n → Rat}
    (h : p5PsdCheck n A = true) : p5PSD A :=
  (p5PsdCheck_sound n A h).2

theorem p5PsdCheck_symm {n : Nat} {A : Fin n → Fin n → Rat}
    (h : p5PsdCheck n A = true) : p5Symm A :=
  (p5PsdCheck_sound n A h).1


/-! ## Concrete rational examples (kernel `decide`) -/

/-- `[[2,1],[1,2]]` (positive definite). -/
def p5Ex1 (i j : Fin 2) : Rat :=
  match i.val, j.val with
  | 0, 0 => 2
  | 0, _ => 1
  | _, 0 => 1
  | _, _ => 2

/-- `[[1,1],[1,1]]` (positive semidefinite, rank one). -/
def p5ExRank1 (_i _j : Fin 2) : Rat := 1

/-- `[[1,2],[2,1]]` (indefinite: eigenvalue `3` and `-1`). -/
def p5ExNeg (i j : Fin 2) : Rat :=
  match i.val, j.val with
  | 0, 0 => 1
  | 0, _ => 2
  | _, 0 => 2
  | _, _ => 1

/-- `[[0,1],[1,0]]` (indefinite with zero diagonal and nonzero row). -/
def p5ExZeroDiagBad (i j : Fin 2) : Rat :=
  if i = j then 0 else 1

/-- `[[-1]]` (negative pivot). -/
def p5ExNeg1 (_i _j : Fin 1) : Rat := -1

/-- `[[4,2,0],[2,3,1],[0,1,2]]` (positive definite, two elimination steps). -/
def p5Ex3 (i j : Fin 3) : Rat :=
  match i.val, j.val with
  | 0, 0 => 4
  | 0, 1 => 2
  | 0, _ => 0
  | 1, 0 => 2
  | 1, 1 => 3
  | 1, _ => 1
  | _, 0 => 0
  | _, 1 => 1
  | _, _ => 2

/-- `[[1/2,1/3],[1/3,1/4]]` (positive definite rational pivots `1/2`, `1/36`). -/
def p5ExRat (i j : Fin 2) : Rat :=
  match i.val, j.val with
  | 0, 0 => 1 / 2
  | 0, _ => 1 / 3
  | _, 0 => 1 / 3
  | _, _ => 1 / 4

theorem p5Ex1_check : p5PsdCheck 2 p5Ex1 = true := by decide +kernel

theorem p5Ex1_psd : p5PSD p5Ex1 := p5PsdCheck_psd p5Ex1_check

theorem p5ExRank1_check : p5PsdCheck 2 p5ExRank1 = true := by decide +kernel

theorem p5ExRank1_psd : p5PSD p5ExRank1 := p5PsdCheck_psd p5ExRank1_check

theorem p5ExNeg_reject : p5PsdCheck 2 p5ExNeg = false := by decide +kernel

theorem p5ExZeroDiagBad_reject : p5PsdCheck 2 p5ExZeroDiagBad = false := by decide +kernel

theorem p5ExNeg1_reject : p5PsdCheck 1 p5ExNeg1 = false := by decide +kernel

theorem p5Ex3_check : p5PsdCheck 3 p5Ex3 = true := by decide +kernel

theorem p5Ex3_psd : p5PSD p5Ex3 := p5PsdCheck_psd p5Ex3_check

theorem p5ExRat_check : p5PsdCheck 2 p5ExRat = true := by decide +kernel

theorem p5ExRat_psd : p5PSD p5ExRat := p5PsdCheck_psd p5ExRat_check

/-- The rejected negative example really is not PSD: `x = (1,-1)` gives
`x^T A x = -2 < 0`. -/
theorem p5ExNeg_not_psd : ¬ p5PSD p5ExNeg := by
  intro h
  have h0 := h (fun i : Fin 2 => if i.val = 0 then (1 : Rat) else -1)
  have hq : p5QForm p5ExNeg (fun i : Fin 2 => if i.val = 0 then (1 : Rat) else -1) = -2 := by
    decide +kernel
  rw [hq] at h0
  grind

/-- The rejected zero-diagonal example really is not PSD: `x = (1,-1)`
gives `x^T A x = -2 < 0`. -/
theorem p5ExZeroDiagBad_not_psd : ¬ p5PSD p5ExZeroDiagBad := by
  intro h
  have h0 := h (fun i : Fin 2 => if i.val = 0 then (1 : Rat) else -1)
  have hq : p5QForm p5ExZeroDiagBad (fun i : Fin 2 => if i.val = 0 then (1 : Rat) else -1) = -2 := by
    decide +kernel
  rw [hq] at h0
  grind


/-! ## The recursion step and completeness on positive-definite matrices -/

/-- Definitional unfolding lemma for the checker (documents the structural
recursion step). -/
theorem p5PsdCheck_succ (n : Nat) (A : Fin (n + 1) → Fin (n + 1) → Rat) :
    p5PsdCheck (n + 1) A =
      (p5SymmCheck A &&
        (if A 0 0 > 0 then p5PsdCheck n (p5Schur A)
         else if A 0 0 = 0 then p5RowZero A && p5PsdCheck n (p5Rest A)
         else false)) := rfl

/-- Positive definiteness of a rational quadratic form. -/
def p5PD {n : Nat} (A : Fin n → Fin n → Rat) : Prop :=
  ∀ x : Fin n → Rat, (∃ i, x i ≠ 0) → 0 < p5QForm A x

/-- The first standard basis vector. -/
def p5E0 {n : Nat} : Fin (n + 1) → Rat :=
  Fin.cases (motive := fun _ => Rat) 1 (fun _ => 0)

theorem p5E0_zero {n : Nat} : p5E0 (n := n) 0 = 1 := rfl

theorem p5E0_succ {n : Nat} (i : Fin n) : p5E0 (n := n) i.succ = 0 := rfl

theorem p5QForm_e0 {n : Nat} (A : Fin (n + 1) → Fin (n + 1) → Rat) :
    p5QForm A p5E0 = A 0 0 := by
  rw [p5QForm_succ]
  have h1 : p5Sum n (fun j => A 0 j.succ * p5E0 (n := n) j.succ) = 0 := by
    have hc : ∀ j : Fin n, A 0 j.succ * p5E0 (n := n) j.succ = 0 := by
      intro j
      rw [p5E0_succ]
      simp
    rw [p5Sum_congr hc, p5Sum_const_zero]
  have h2 : p5Sum n (fun i =>
      p5E0 (n := n) i.succ * (A i.succ 0 * p5E0 (n := n) 0 +
        p5Sum n (fun j => A i.succ j.succ * p5E0 (n := n) j.succ))) = 0 := by
    have hc : ∀ i : Fin n,
        p5E0 (n := n) i.succ * (A i.succ 0 * p5E0 (n := n) 0 +
          p5Sum n (fun j => A i.succ j.succ * p5E0 (n := n) j.succ)) = 0 := by
      intro i
      rw [p5E0_succ]
      simp
    rw [p5Sum_congr hc, p5Sum_const_zero]
  rw [h1, h2, p5E0_zero (n := n)]
  grind

theorem p5Schur_symm {n : Nat} {A : Fin (n + 1) → Fin (n + 1) → Rat}
    (hsym : p5Symm A) : p5Symm (p5Schur A) := by
  intro i j
  unfold p5Schur
  rw [hsym i.succ j.succ, hsym i.succ 0, hsym j.succ 0]
  grind

/-- The Schur complement of a positive-definite symmetric matrix is positive
definite. -/
theorem p5Schur_pd {n : Nat} {A : Fin (n + 1) → Fin (n + 1) → Rat}
    (hsym : p5Symm A) (hpos : 0 < A 0 0) (hpd : p5PD A) :
    p5PD (p5Schur A) := by
  intro y hy
  let L : Rat := p5Sum n (fun j => A 0 j.succ * y j)
  let x : Fin (n + 1) → Rat := fun i =>
    Fin.cases (motive := fun _ => Rat) (-(1 / A 0 0) * L) y i
  have hx0 : x 0 = -(1 / A 0 0) * L := rfl
  have hxsucc : ∀ i : Fin n, x i.succ = y i := fun i => rfl
  have hsum : p5Sum n (fun j => A 0 j.succ * x j.succ) = L := by
    apply p5Sum_congr
    intro j
    rw [hxsucc j]
  have hxne : ∃ i : Fin (n + 1), x i ≠ 0 := by
    obtain ⟨k, hk⟩ := hy
    exact ⟨k.succ, by rw [hxsucc k]; exact hk⟩
  have hA := hpd x hxne
  have hdec := p5QForm_schur_decomp A hsym (Rat.ne_of_gt hpos) x
  have hzero : x 0 + (1 / A 0 0) * p5Sum n (fun j => A 0 j.succ * x j.succ) = 0 := by
    rw [hx0, hsum]
    grind
  rw [hdec, hzero] at hA
  have hq : p5QForm (p5Schur A) (fun i => x i.succ) = p5QForm (p5Schur A) y := rfl
  rw [hq] at hA
  grind

/-- Completeness on the positive-definite subclass: every symmetric positive
definite rational matrix is accepted by the checker. -/
theorem p5PsdCheck_complete_pd : (n : Nat) → (A : Fin n → Fin n → Rat) →
    p5Symm A → p5PD A → p5PsdCheck n A = true
  | 0, A, _, _ => rfl
  | n + 1, A, hsym, hpd => by
      rw [p5PsdCheck_succ, Bool.and_eq_true]
      constructor
      · exact p5SymmCheck_true hsym
      · have hA00 : 0 < A 0 0 := by
          have hne : ∃ i : Fin (n + 1), p5E0 i ≠ 0 := by
            refine ⟨0, ?_⟩
            rw [p5E0_zero]
            decide
          have h := hpd p5E0 hne
          rw [p5QForm_e0] at h
          exact h
        rw [if_pos hA00]
        exact p5PsdCheck_complete_pd n (p5Schur A)
          (p5Schur_symm hsym) (p5Schur_pd hsym hA00 hpd)

/-! ## Round 2: rational_farkas block PSD obligations

`checks/verify_rational_farkas.py --schema` (v1.0.1) requires for an
`infeasibility_farkas` certificate that every dual block

    S_b = sum_k y_k C_{b,k}

is **symmetric positive semidefinite** over `Rat` (via the same fixed-order
symmetric Gaussian elimination / Schur-complement test as `p5PsdCheck`), that
`sum_k y_k F_{v,k} = 0`, and that `y . rhs < 0`.  The theorems below connect
that block-PSD obligation to the kernel-certified Round-1 checker.
-/

/-- Frobenius pairing `<C, X> = sum_{i,j} C_{i,j} X_{i,j}` used by
`verify_rational_farkas.py` for its linear equations and dual blocks. -/
def p5Frob {n : Nat} (C X : Fin n → Fin n → Rat) : Rat :=
  p5Sum n (fun i => p5Sum n (fun j => C i j * X i j))

/-- A `rational_farkas` block PSD obligation on a dual matrix `S_b`. -/
def p5BlockPSD {n : Nat} (S : Fin n → Fin n → Rat) : Prop :=
  p5Symm S ∧ p5PSD S

/-- Kernel acceptance of the rational PSD checker discharges a
`rational_farkas` block PSD obligation. -/
theorem p5BlockPSD_of_check {n : Nat} {S : Fin n → Fin n → Rat}
    (h : p5PsdCheck n S = true) : p5BlockPSD S :=
  p5PsdCheck_sound n S h

/-- For a rank-one primal block `X = x x^T`, the `rational_farkas` Frobenius
pairing against a dual block `S` is exactly the quadratic form `x^T S x` of
the Round-1 PSD checker. -/
theorem p5Frob_rankOne {n : Nat} (S : Fin n → Fin n → Rat) (x : Fin n → Rat) :
    p5Frob (fun i j => x i * x j) S = p5QForm S x := by
  unfold p5Frob p5QForm
  apply p5Sum_congr
  intro i
  rw [← p5Sum_mul_left (x i) (fun j => S i j * x j)]
  apply p5Sum_congr
  intro j
  grind

/-- Embed a JSON dense `n x n` rational block (`certificate.blocks[b]` or
`system.psd_blocks[b].constraint_coeffs[k]` dense form) as a matrix. -/
def p5DenseBlock (n : Nat) (rows : List (List Rat)) : Fin n → Fin n → Rat :=
  fun i j => ((rows.getD i.val []).getD j.val 0)

/-- Lookup in a `rational_farkas` sparse upper-triangle list
`[[i,j,rat], ...]`. -/
def p5SparseEntryAt (entries : List (Nat × Nat × Rat)) (a b : Nat) : Rat :=
  match entries.find? (fun e => e.1 == a && e.2.1 == b) with
  | some e => e.2.2
  | none => 0

/-- Embed a `rational_farkas` sparse symmetric block (upper-triangle entries,
symmetric completion) as a matrix. -/
def p5SparseBlock (n : Nat) (entries : List (Nat × Nat × Rat)) :
    Fin n → Fin n → Rat :=
  fun i j =>
    if i.val ≤ j.val then p5SparseEntryAt entries i.val j.val
    else p5SparseEntryAt entries j.val i.val

/-! ## Exact rational_farkas block fixtures (kernel `decide +kernel`) -/

/-- Pod4 `qd-p4-w14` exact dense PSD prototype block `proto_VQ_A2std_d6`
(6x6, JSON dense form, LDL pivots rational). -/
def p5FixtureDense6 : List (List Rat) :=
[
  [12, (-7 : Rat), 8, (-8 : Rat), 8, (-8 : Rat)],
  [(-7 : Rat), 19, (-7 : Rat), 8, (-8 : Rat), 8],
  [8, (-7 : Rat), 29, (-7 : Rat), 8, (-8 : Rat)],
  [(-8 : Rat), 8, (-7 : Rat), 43, (-7 : Rat), 8],
  [8, (-8 : Rat), 8, (-7 : Rat), 61, (-7 : Rat)],
  [(-8 : Rat), 8, (-8 : Rat), 8, (-7 : Rat), 83]
]

/-- Pod4 `qd-p4-w14` exact dense PSD prototype block `proto_VQ_A2_std_d12`
(12x12, JSON dense form). -/
def p5FixtureDense12 : List (List Rat) :=
[
  [18, (-13 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat)],
  [(-13 : Rat), 25, (-13 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14],
  [14, (-13 : Rat), 35, (-13 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat)],
  [(-14 : Rat), 14, (-13 : Rat), 49, (-13 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14],
  [14, (-14 : Rat), 14, (-13 : Rat), 67, (-13 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat)],
  [(-14 : Rat), 14, (-14 : Rat), 14, (-13 : Rat), 89, (-13 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14],
  [14, (-14 : Rat), 14, (-14 : Rat), 14, (-13 : Rat), 115, (-13 : Rat), 14, (-14 : Rat), 14, (-14 : Rat)],
  [(-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-13 : Rat), 145, (-13 : Rat), 14, (-14 : Rat), 14],
  [14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-13 : Rat), 179, (-13 : Rat), 14, (-14 : Rat)],
  [(-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-13 : Rat), 217, (-13 : Rat), 14],
  [14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-13 : Rat), 259, (-13 : Rat)],
  [(-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-14 : Rat), 14, (-13 : Rat), 305]
]

/-- Tampered copy of `p5FixtureDense6`: entry `(0,1)` changed from `-7` to `7`
only (breaks symmetry; not a valid symmetric block). -/
def p5FixtureDense6Asym : List (List Rat) :=
[
  [12, 7, 8, (-8 : Rat), 8, (-8 : Rat)],
  [(-7 : Rat), 19, (-7 : Rat), 8, (-8 : Rat), 8],
  [8, (-7 : Rat), 29, (-7 : Rat), 8, (-8 : Rat)],
  [(-8 : Rat), 8, (-7 : Rat), 43, (-7 : Rat), 8],
  [8, (-8 : Rat), 8, (-7 : Rat), 61, (-7 : Rat)],
  [(-8 : Rat), 8, (-8 : Rat), 8, (-7 : Rat), 83]
]

/-- Indefinite dense 3x3 rational block (eigenvalues 3,-1,1). -/
def p5FixtureDenseIndef3 : List (List Rat) :=
  [[1, 2, 0],
   [2, 1, 0],
   [0, 0, 1]]

/-- Dense rational PSD 3x3 block with non-integer coefficients. -/
def p5FixtureDenseRat3 : List (List Rat) :=
  [[(1 / 2 : Rat), (1 / 3 : Rat), 0],
   [(1 / 3 : Rat), (1 / 2 : Rat), (1 / 6 : Rat)],
   [0, (1 / 6 : Rat), (1 / 4 : Rat)]]

/-- Sparse rational_farkas upper-triangle block: 8x8 tridiagonal with
diagonal `1/2` and off-diagonal `-1/4` (strictly diagonally dominant ->
positive definite). -/
def p5FixtureSparse8 : List (Nat × Nat × Rat) :=
  [(0, 0, (1 / 2 : Rat)), (0, 1, (-1 / 4 : Rat)),
   (1, 1, (1 / 2 : Rat)), (1, 2, (-1 / 4 : Rat)),
   (2, 2, (1 / 2 : Rat)), (2, 3, (-1 / 4 : Rat)),
   (3, 3, (1 / 2 : Rat)), (3, 4, (-1 / 4 : Rat)),
   (4, 4, (1 / 2 : Rat)), (4, 5, (-1 / 4 : Rat)),
   (5, 5, (1 / 2 : Rat)), (5, 6, (-1 / 4 : Rat)),
   (6, 6, (1 / 2 : Rat)), (6, 7, (-1 / 4 : Rat)),
   (7, 7, (1 / 2 : Rat))]

/-- Sparse tampered block: `[[0,1],[1,0]]` given by the single upper entry
`(0,1) = 1`; zero diagonal with nonzero off-diagonal, hence rejected. -/
def p5FixtureSparseIndef2 : List (Nat × Nat × Rat) :=
  [(0, 1, (1 : Rat))]

theorem p5FixtureDense6_check :
    p5PsdCheck 6 (p5DenseBlock 6 p5FixtureDense6) = true := by decide +kernel

theorem p5FixtureDense6_blockPSD :
    p5BlockPSD (p5DenseBlock 6 p5FixtureDense6) :=
  p5BlockPSD_of_check p5FixtureDense6_check

theorem p5FixtureDense12_check :
    p5PsdCheck 12 (p5DenseBlock 12 p5FixtureDense12) = true := by decide +kernel

theorem p5FixtureDense12_blockPSD :
    p5BlockPSD (p5DenseBlock 12 p5FixtureDense12) :=
  p5BlockPSD_of_check p5FixtureDense12_check

theorem p5FixtureDenseIndef3_reject :
    p5PsdCheck 3 (p5DenseBlock 3 p5FixtureDenseIndef3) = false := by decide +kernel

theorem p5FixtureDenseRat3_check :
    p5PsdCheck 3 (p5DenseBlock 3 p5FixtureDenseRat3) = true := by decide +kernel

theorem p5FixtureDenseRat3_blockPSD :
    p5BlockPSD (p5DenseBlock 3 p5FixtureDenseRat3) :=
  p5BlockPSD_of_check p5FixtureDenseRat3_check

theorem p5FixtureDense6Asym_reject :
    p5PsdCheck 6 (p5DenseBlock 6 p5FixtureDense6Asym) = false := by decide +kernel

theorem p5FixtureSparse8_check :
    p5PsdCheck 8 (p5SparseBlock 8 p5FixtureSparse8) = true := by decide +kernel

theorem p5FixtureSparse8_blockPSD :
    p5BlockPSD (p5SparseBlock 8 p5FixtureSparse8) :=
  p5BlockPSD_of_check p5FixtureSparse8_check

theorem p5FixtureSparseIndef2_reject :
    p5PsdCheck 2 (p5SparseBlock 2 p5FixtureSparseIndef2) = false := by decide +kernel

end Pod5

/-! ## Axiom exports -/

#print axioms Pod5.p5Sum
#print axioms Pod5.p5Sum_zero
#print axioms Pod5.p5Sum_succ
#print axioms Pod5.p5Sum_congr
#print axioms Pod5.p5Sum_add
#print axioms Pod5.p5Sum_sub
#print axioms Pod5.p5Sum_mul_left
#print axioms Pod5.p5Sum_mul_right
#print axioms Pod5.p5Sum_nonneg
#print axioms Pod5.p5Sum_mul_sum
#print axioms Pod5.p5Sum_comm
#print axioms Pod5.p5All
#print axioms Pod5.p5All_spec
#print axioms Pod5.p5Symm
#print axioms Pod5.p5SymmCheck
#print axioms Pod5.p5SymmCheck_spec
#print axioms Pod5.p5SymmCheck_true
#print axioms Pod5.p5RowZero
#print axioms Pod5.p5RowZero_spec
#print axioms Pod5.p5RowZero_true
#print axioms Pod5.p5Schur
#print axioms Pod5.p5Rest
#print axioms Pod5.p5PsdCheck
#print axioms Pod5.p5PsdCheck_total
#print axioms Pod5.p5QForm
#print axioms Pod5.p5PSD
#print axioms Pod5.p5Sum_const_zero
#print axioms Pod5.p5SqNonneg
#print axioms Pod5.p5QForm_succ
#print axioms Pod5.p5QForm_succ_symm
#print axioms Pod5.p5Sum_div_right
#print axioms Pod5.p5QForm_schur
#print axioms Pod5.p5QForm_schur_decomp
#print axioms Pod5.p5QForm_zero_decomp
#print axioms Pod5.p5Schur_step
#print axioms Pod5.p5Zero_step
#print axioms Pod5.p5PsdCheck_sound
#print axioms Pod5.p5PsdCheck_psd
#print axioms Pod5.p5PsdCheck_symm
#print axioms Pod5.p5Ex1
#print axioms Pod5.p5ExRank1
#print axioms Pod5.p5ExNeg
#print axioms Pod5.p5ExZeroDiagBad
#print axioms Pod5.p5ExNeg1
#print axioms Pod5.p5Ex3
#print axioms Pod5.p5ExRat
#print axioms Pod5.p5Ex1_check
#print axioms Pod5.p5Ex1_psd
#print axioms Pod5.p5ExRank1_check
#print axioms Pod5.p5ExRank1_psd
#print axioms Pod5.p5ExNeg_reject
#print axioms Pod5.p5ExZeroDiagBad_reject
#print axioms Pod5.p5ExNeg1_reject
#print axioms Pod5.p5Ex3_check
#print axioms Pod5.p5Ex3_psd
#print axioms Pod5.p5ExRat_check
#print axioms Pod5.p5ExRat_psd
#print axioms Pod5.p5ExNeg_not_psd
#print axioms Pod5.p5ExZeroDiagBad_not_psd
#print axioms Pod5.p5PsdCheck_succ
#print axioms Pod5.p5PD
#print axioms Pod5.p5E0
#print axioms Pod5.p5E0_zero
#print axioms Pod5.p5E0_succ
#print axioms Pod5.p5QForm_e0
#print axioms Pod5.p5Schur_symm
#print axioms Pod5.p5Schur_pd
#print axioms Pod5.p5PsdCheck_complete_pd
#print axioms Pod5.p5Frob
#print axioms Pod5.p5BlockPSD
#print axioms Pod5.p5BlockPSD_of_check
#print axioms Pod5.p5Frob_rankOne
#print axioms Pod5.p5DenseBlock
#print axioms Pod5.p5SparseEntryAt
#print axioms Pod5.p5SparseBlock
#print axioms Pod5.p5FixtureDense6
#print axioms Pod5.p5FixtureDense12
#print axioms Pod5.p5FixtureDense6Asym
#print axioms Pod5.p5FixtureDenseIndef3
#print axioms Pod5.p5FixtureDenseRat3
#print axioms Pod5.p5FixtureSparse8
#print axioms Pod5.p5FixtureSparseIndef2
#print axioms Pod5.p5FixtureDense6_check
#print axioms Pod5.p5FixtureDense6_blockPSD
#print axioms Pod5.p5FixtureDense12_check
#print axioms Pod5.p5FixtureDense12_blockPSD
#print axioms Pod5.p5FixtureDenseIndef3_reject
#print axioms Pod5.p5FixtureDenseRat3_check
#print axioms Pod5.p5FixtureDenseRat3_blockPSD
#print axioms Pod5.p5FixtureDense6Asym_reject
#print axioms Pod5.p5FixtureSparse8_check
#print axioms Pod5.p5FixtureSparse8_blockPSD
#print axioms Pod5.p5FixtureSparseIndef2_reject

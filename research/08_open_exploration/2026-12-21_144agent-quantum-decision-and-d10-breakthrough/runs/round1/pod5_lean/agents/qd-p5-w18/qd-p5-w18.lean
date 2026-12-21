/-
  qd-p5-w18 — exact rational Cholesky / LDL and Gram PSD certificate checker
  ========================================================================

  Standalone Lean 4.32.2 module (`import Init`, `import Init.Omega` only).

  Certificate format checked (all arithmetic exact over `Rat`):

    * `checkLDL n A L D` accepts an `n × n` rational matrix `A` with a
      rational `n × n` factor `L` and rational diagonal `D` iff

        (a) `A` is symmetric entrywise,
        (b) `L` is lower triangular (`L i j = 0` for `i < j`),
        (c) `A = L D Lᵀ` entrywise, i.e. `A i j = Σ_k L i k * D k * L j k`,
        (d) `D k ≥ 0` for every `k`.

      `checkLDL_sound` proves: `checkLDL n A L D = true → PSD n A`, where
      `PSD n A := ∀ x : Fin n → Rat, 0 ≤ xᵀ A x`.

    * `checkGram m n A B` accepts `A` with a rational `m × n` Gram factor
      `B` iff `A` is symmetric and `A = Bᵀ B` entrywise, i.e.
      `A i j = Σ_k B k i * B k j`.  `checkGram_sound` proves it implies
      `PSD n A`.  (No diagonal `D` is needed in the Gram mode.)

  The mathematical core is the exact finite-sum identity

      xᵀ (L D Lᵀ) x = Σ_k D_k (Σ_i L_i k x_i)²   (`qf_ldl`)
      xᵀ (Bᵀ B)  x = Σ_k (Σ_i B_k i x_i)²        (`qf_gram`)

  proved over `Rat` with no real square roots and no approximation.  Hence
  the checker is applicable to arbitrary-size rationalizations of PSD dual
  matrices (e.g. Pod-1 Farkas/rationalized NPA blocks): a rational LDL or
  Gram factorization is a kernel-checkable certificate of rational PSD.

  Kernel evaluation: concrete examples are proved with `decide +kernel`
  because core `Rat.add`/`Rat.mul` are `[irreducible]`, so plain `decide`
  (instance transparency) cannot unfold them, while `decide +kernel`
  uses full kernel reduction.  No `native_decide` / `#eval` is used.
-/

import Init
import Init.Omega

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace Pod5

/-! ## Exact finite sums over lists of indices -/

/-- Exact rational sum of `f` over a list `l` (structural recursion). -/
def lsum {α : Type} : List α → (α → Rat) → Rat
  | [], _ => 0
  | a :: t, f => f a + lsum t f

theorem lsum_nil {α : Type} (f : α → Rat) : lsum [] f = 0 := rfl

theorem lsum_cons {α : Type} (a : α) (t : List α) (f : α → Rat) :
    lsum (a :: t) f = f a + lsum t f := rfl

theorem lsum_congr {α : Type} {l : List α} {f g : α → Rat}
    (h : ∀ a, a ∈ l → f a = g a) : lsum l f = lsum l g := by
  induction l with
  | nil => rfl
  | cons a t ih =>
    rw [lsum_cons, lsum_cons, h a (by simp)]
    rw [ih (fun b hb => h b (by simp [hb]))]

theorem lsum_add {α : Type} (l : List α) (f g : α → Rat) :
    lsum l (fun a => f a + g a) = lsum l f + lsum l g := by
  induction l with
  | nil =>
    rw [lsum_nil, lsum_nil, lsum_nil, Rat.zero_add]
  | cons a t ih =>
    rw [lsum_cons, lsum_cons, lsum_cons, ih]
    ac_rfl

theorem lsum_mul_left {α : Type} (l : List α) (c : Rat) (f : α → Rat) :
    lsum l (fun a => c * f a) = c * lsum l f := by
  induction l with
  | nil =>
    rw [lsum_nil, lsum_nil, Rat.mul_zero]
  | cons a t ih =>
    rw [lsum_cons, lsum_cons, ih, Rat.mul_add]

theorem lsum_mul_right {α : Type} (l : List α) (c : Rat) (f : α → Rat) :
    lsum l (fun a => f a * c) = lsum l f * c := by
  induction l with
  | nil =>
    rw [lsum_nil, lsum_nil, Rat.zero_mul]
  | cons a t ih =>
    rw [lsum_cons, lsum_cons, ih, Rat.add_mul]

theorem lsum_zero {α : Type} (l : List α) :
    lsum l (fun _ => (0 : Rat)) = 0 := by
  induction l with
  | nil => rfl
  | cons a t ih =>
    rw [lsum_cons, ih, Rat.zero_add]

theorem lsum_nonneg {α : Type} (l : List α) (f : α → Rat)
    (h : ∀ a, a ∈ l → 0 ≤ f a) : 0 ≤ lsum l f := by
  induction l with
  | nil => exact Rat.le_refl
  | cons a t ih =>
    rw [lsum_cons]
    exact Rat.add_nonneg (h a (by simp)) (ih (fun b hb => h b (by simp [hb])))

theorem lsum_comm {α β : Type} (l₁ : List α) (l₂ : List β)
    (f : α → β → Rat) :
    lsum l₁ (fun a => lsum l₂ (fun b => f a b)) =
      lsum l₂ (fun b => lsum l₁ (fun a => f a b)) := by
  induction l₁ with
  | nil =>
    have h0 : (fun b => lsum ([] : List α) (fun a => f a b)) = (fun _ => (0 : Rat)) := by
      funext b; rfl
    rw [lsum_nil, h0, lsum_zero]
  | cons a t ih =>
    rw [lsum_cons, ih]
    have hstep : (fun b => lsum (a :: t) (fun a' => f a' b)) =
        (fun b => f a b + lsum t (fun a' => f a' b)) := by
      funext b; rfl
    rw [hstep, lsum_add]

/-- Over `Rat`, a product of a number with itself is nonnegative. -/
theorem rat_mul_self_nonneg (a : Rat) : 0 ≤ a * a := by
  cases Rat.nonneg_total a with
  | inl h => exact Rat.mul_nonneg h h
  | inr h =>
    have h' : 0 ≤ (-a) * (-a) := Rat.mul_nonneg h h
    have heq : (-a) * (-a) = a * a := by grind
    rwa [heq] at h'

/-! ## Rational matrices, vectors, quadratic forms -/

/-- An `n × n` matrix of rationals, indexed by `Fin n`. -/
def Mat (n : Nat) : Type := Fin n → Fin n → Rat

/-- A length-`n` rational vector. -/
def Vec (n : Nat) : Type := Fin n → Rat

/-- The canonical index list `[0, 1, ..., n-1]`. -/
def idx (n : Nat) : List (Fin n) := List.finRange n

/-- Entrywise symmetry. -/
def MatSymm {n : Nat} (A : Mat n) : Prop := ∀ i j, A i j = A j i

/-- Lower-triangular zeros above the diagonal. -/
def MatLower {n : Nat} (L : Mat n) : Prop := ∀ i j, i < j → L i j = 0

/-- The quadratic form `xᵀ A x = Σᵢ Σⱼ xᵢ Aᵢⱼ xⱼ` over `Rat`. -/
def qf (n : Nat) (A : Mat n) (x : Vec n) : Rat :=
  lsum (idx n) (fun i => lsum (idx n) (fun j => x i * A i j * x j))

/-- Rational positive semidefiniteness: the quadratic form is nonnegative on
every rational vector. -/
def PSD (n : Nat) (A : Mat n) : Prop := ∀ x : Vec n, 0 ≤ qf n A x

/-- The `(i,j)` entry predicted by `L D Lᵀ` with rational `L`, `D`. -/
def ldlEntry (n : Nat) (L : Mat n) (D : Vec n) (i j : Fin n) : Rat :=
  lsum (idx n) (fun k => L i k * D k * L j k)

/-- The `(i,j)` entry predicted by `Bᵀ B` for an `m × n` rational factor `B`. -/
def gramEntry (m n : Nat) (B : Fin m → Fin n → Rat) (i j : Fin n) : Rat :=
  lsum (idx m) (fun k => B k i * B k j)

/-- Collect two quantifiers over `Fin n` into a single Bool conjunction. -/
def allPairs (n : Nat) (p : Fin n → Fin n → Bool) : Bool :=
  (idx n).all (fun i => (idx n).all (fun j => p i j))

theorem allPairs_spec {n : Nat} {p : Fin n → Fin n → Bool}
    (h : allPairs n p = true) : ∀ i j, p i j = true := by
  intro i j
  unfold allPairs at h
  have h1 : ∀ i, i ∈ idx n → (idx n).all (fun j => p i j) = true :=
    List.all_eq_true.mp h
  have h2 : (idx n).all (fun j => p i j) = true := h1 i (List.mem_finRange i)
  exact List.all_eq_true.mp h2 j (List.mem_finRange j)

/-! ## The quadratic-form identity for `L D Lᵀ` -/

/-- `xᵀ (L D Lᵀ) x = Σₖ Dₖ (Σᵢ Lᵢₖ xᵢ)²` over `Rat`, with all sums exact. -/
theorem qf_ldl (n : Nat) (L : Mat n) (D : Vec n) (x : Vec n) :
    qf n (fun i j => ldlEntry n L D i j) x
      = lsum (idx n) (fun k =>
          D k * (lsum (idx n) (fun i => L i k * x i)) *
                (lsum (idx n) (fun j => L j k * x j))) := by
  have hmul : ∀ i j : Fin n,
      x i * (lsum (idx n) (fun k => L i k * D k * L j k)) * x j
        = lsum (idx n) (fun k => x i * (L i k * D k * L j k) * x j) := by
    intro i j
    rw [← lsum_mul_left (idx n) (x i) (fun k => L i k * D k * L j k)]
    rw [← lsum_mul_right (idx n) (x j) (fun k => x i * (L i k * D k * L j k))]
  have h1 : qf n (fun i j => ldlEntry n L D i j) x
      = lsum (idx n) (fun i => lsum (idx n) (fun j =>
          lsum (idx n) (fun k => x i * (L i k * D k * L j k) * x j))) := by
    unfold qf ldlEntry
    apply lsum_congr
    intro i _
    apply lsum_congr
    intro j _
    exact hmul i j
  have h2 : lsum (idx n) (fun i => lsum (idx n) (fun j =>
          lsum (idx n) (fun k => x i * (L i k * D k * L j k) * x j)))
      = lsum (idx n) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
          x i * (L i k * D k * L j k) * x j))) := by
    calc lsum (idx n) (fun i => lsum (idx n) (fun j =>
            lsum (idx n) (fun k => x i * (L i k * D k * L j k) * x j)))
        = lsum (idx n) (fun i => lsum (idx n) (fun k => lsum (idx n) (fun j =>
            x i * (L i k * D k * L j k) * x j))) := by
          apply lsum_congr
          intro i _
          exact lsum_comm (idx n) (idx n)
            (fun j k => x i * (L i k * D k * L j k) * x j)
      _ = lsum (idx n) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
            x i * (L i k * D k * L j k) * x j))) := by
          exact lsum_comm (idx n) (idx n)
            (fun i k => lsum (idx n) (fun j => x i * (L i k * D k * L j k) * x j))
  have hterm : ∀ k i j : Fin n,
      x i * (L i k * D k * L j k) * x j
        = D k * (L i k * x i) * (L j k * x j) := by
    intro k i j
    grind
  have h3 : lsum (idx n) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
          x i * (L i k * D k * L j k) * x j)))
      = lsum (idx n) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
          D k * (L i k * x i) * (L j k * x j)))) := by
    apply lsum_congr
    intro k _
    apply lsum_congr
    intro i _
    apply lsum_congr
    intro j _
    exact hterm k i j
  have hinner : ∀ k : Fin n,
      lsum (idx n) (fun i => lsum (idx n) (fun j =>
          D k * (L i k * x i) * (L j k * x j)))
        = D k * (lsum (idx n) (fun i => L i k * x i)) *
              (lsum (idx n) (fun j => L j k * x j)) := by
    intro k
    have hb : ∀ i : Fin n,
        lsum (idx n) (fun j => D k * (L i k * x i) * (L j k * x j))
          = (D k * (L i k * x i)) * lsum (idx n) (fun j => L j k * x j) := by
      intro i
      exact lsum_mul_left (idx n) (D k * (L i k * x i))
        (fun j => L j k * x j)
    rw [lsum_congr (l := idx n) (f := fun i => lsum (idx n) (fun j =>
          D k * (L i k * x i) * (L j k * x j)))
        (g := fun i => (D k * (L i k * x i)) *
          lsum (idx n) (fun j => L j k * x j)) (fun i _ => hb i)]
    rw [lsum_mul_right (idx n) (lsum (idx n) (fun j => L j k * x j))
          (fun i => D k * (L i k * x i))]
    rw [lsum_mul_left (idx n) (D k) (fun i => L i k * x i)]
  rw [h1, h2, h3]
  exact lsum_congr (fun k _ => hinner k)

/-! ## Soundness: any `L D Lᵀ` factorization with `D ≥ 0` is PSD -/

theorem ldl_psd (n : Nat) (L : Mat n) (D : Vec n) (hD : ∀ k, 0 ≤ D k) :
    PSD n (fun i j => ldlEntry n L D i j) := by
  intro x
  rw [qf_ldl]
  apply lsum_nonneg
  intro k _
  rw [Rat.mul_assoc]
  exact Rat.mul_nonneg (hD k) (rat_mul_self_nonneg (lsum (idx n) (fun i => L i k * x i)))

/-! ## The quadratic-form identity for a Gram factor `Bᵀ B` -/

/-- `xᵀ (Bᵀ B) x = Σₖ (Σᵢ Bₖᵢ xᵢ)²` over `Rat`, with all sums exact. -/
theorem qf_gram (m n : Nat) (B : Fin m → Fin n → Rat) (x : Vec n) :
    qf n (fun i j => gramEntry m n B i j) x
      = lsum (idx m) (fun k =>
          lsum (idx n) (fun i => B k i * x i) *
          lsum (idx n) (fun j => B k j * x j)) := by
  have hmul : ∀ i j : Fin n,
      x i * (lsum (idx m) (fun k => B k i * B k j)) * x j
        = lsum (idx m) (fun k => x i * (B k i * B k j) * x j) := by
    intro i j
    rw [← lsum_mul_left (idx m) (x i) (fun k => B k i * B k j)]
    rw [← lsum_mul_right (idx m) (x j) (fun k => x i * (B k i * B k j))]
  have h1 : qf n (fun i j => gramEntry m n B i j) x
      = lsum (idx n) (fun i => lsum (idx n) (fun j =>
          lsum (idx m) (fun k => x i * (B k i * B k j) * x j))) := by
    unfold qf gramEntry
    apply lsum_congr
    intro i _
    apply lsum_congr
    intro j _
    exact hmul i j
  have h2 : lsum (idx n) (fun i => lsum (idx n) (fun j =>
          lsum (idx m) (fun k => x i * (B k i * B k j) * x j)))
      = lsum (idx m) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
          x i * (B k i * B k j) * x j))) := by
    calc lsum (idx n) (fun i => lsum (idx n) (fun j =>
            lsum (idx m) (fun k => x i * (B k i * B k j) * x j)))
        = lsum (idx n) (fun i => lsum (idx m) (fun k => lsum (idx n) (fun j =>
            x i * (B k i * B k j) * x j))) := by
          apply lsum_congr
          intro i _
          exact lsum_comm (idx n) (idx m)
            (fun j k => x i * (B k i * B k j) * x j)
      _ = lsum (idx m) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
            x i * (B k i * B k j) * x j))) := by
          exact lsum_comm (idx n) (idx m)
            (fun i k => lsum (idx n) (fun j => x i * (B k i * B k j) * x j))
  have hterm : ∀ k (i j : Fin n),
      x i * (B k i * B k j) * x j = (B k i * x i) * (B k j * x j) := by
    intro k i j
    grind
  have h3 : lsum (idx n) (fun i => lsum (idx n) (fun j =>
          lsum (idx m) (fun k => x i * (B k i * B k j) * x j)))
      = lsum (idx m) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
          x i * (B k i * B k j) * x j))) := h2
  have h4 : lsum (idx m) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
          x i * (B k i * B k j) * x j)))
      = lsum (idx m) (fun k => lsum (idx n) (fun i => lsum (idx n) (fun j =>
          (B k i * x i) * (B k j * x j)))) := by
    apply lsum_congr
    intro k _
    apply lsum_congr
    intro i _
    apply lsum_congr
    intro j _
    exact hterm k i j
  have hinner : ∀ k : Fin m,
      lsum (idx n) (fun i => lsum (idx n) (fun j =>
          (B k i * x i) * (B k j * x j)))
        = lsum (idx n) (fun i => B k i * x i) *
          lsum (idx n) (fun j => B k j * x j) := by
    intro k
    have hb : ∀ i : Fin n,
        lsum (idx n) (fun j => (B k i * x i) * (B k j * x j))
          = (B k i * x i) * lsum (idx n) (fun j => B k j * x j) := by
      intro i
      exact lsum_mul_left (idx n) (B k i * x i) (fun j => B k j * x j)
    rw [lsum_congr (l := idx n) (f := fun i => lsum (idx n) (fun j =>
          (B k i * x i) * (B k j * x j)))
        (g := fun i => (B k i * x i) * lsum (idx n) (fun j => B k j * x j))
        (fun i _ => hb i)]
    exact lsum_mul_right (idx n) (lsum (idx n) (fun j => B k j * x j))
      (fun i => B k i * x i)
  rw [h1, h2, h4]
  exact lsum_congr (fun k _ => hinner k)

/-- Any rational Gram factor `Bᵀ B` is PSD. -/
theorem gram_psd (m n : Nat) (B : Fin m → Fin n → Rat) :
    PSD n (fun i j => gramEntry m n B i j) := by
  intro x
  rw [qf_gram]
  apply lsum_nonneg
  intro k _
  exact rat_mul_self_nonneg (lsum (idx n) (fun i => B k i * x i))

/-! ## Executable exact-rational certificate checkers -/

/-- Bool check for entrywise symmetry of `A`. -/
def checkSymm (n : Nat) (A : Mat n) : Bool :=
  allPairs n (fun i j => decide (A i j = A j i))

theorem checkSymm_spec {n : Nat} {A : Mat n} (h : checkSymm n A = true) :
    MatSymm A := by
  intro i j
  exact of_decide_eq_true (allPairs_spec h i j)

/-- Bool check for the lower-triangular zeros of `L` (`Lᵢⱼ = 0` for `i < j`). -/
def checkLower (n : Nat) (L : Mat n) : Bool :=
  allPairs n (fun i j => decide (i < j → L i j = 0))

theorem checkLower_spec {n : Nat} {L : Mat n} (h : checkLower n L = true) :
    MatLower L := by
  intro i j hij
  exact (of_decide_eq_true (allPairs_spec h i j)) hij

/-- Bool check that every rational diagonal entry is nonnegative. -/
def checkDiagNonneg (n : Nat) (D : Vec n) : Bool :=
  (idx n).all (fun k => decide (0 ≤ D k))

theorem checkDiagNonneg_spec {n : Nat} {D : Vec n}
    (h : checkDiagNonneg n D = true) : ∀ k, 0 ≤ D k := by
  intro k
  exact of_decide_eq_true (List.all_eq_true.mp h k (List.mem_finRange k))

/-- Bool check of the entrywise factorization `A = L D Lᵀ`. -/
def checkLDLFactor (n : Nat) (A L : Mat n) (D : Vec n) : Bool :=
  allPairs n (fun i j => decide (A i j = ldlEntry n L D i j))

theorem checkLDLFactor_spec {n : Nat} {A L : Mat n} {D : Vec n}
    (h : checkLDLFactor n A L D = true) :
    ∀ i j, A i j = ldlEntry n L D i j := by
  intro i j
  exact of_decide_eq_true (allPairs_spec h i j)

/-- The executable exact-rational LDL Cholesky-certificate checker.  It
accepts `(A, L, D)` iff `A` is symmetric, `L` is lower triangular, `D ≥ 0`
entrywise, and `A = L D Lᵀ` holds entrywise over `Rat`. -/
def checkLDL (n : Nat) (A L : Mat n) (D : Vec n) : Bool :=
  checkSymm n A && checkLower n L && checkDiagNonneg n D &&
    checkLDLFactor n A L D

theorem checkLDL_spec {n : Nat} {A L : Mat n} {D : Vec n}
    (h : checkLDL n A L D = true) :
    MatSymm A ∧ MatLower L ∧ (∀ k, 0 ≤ D k) ∧
      (∀ i j, A i j = ldlEntry n L D i j) := by
  unfold checkLDL at h
  simp only [Bool.and_eq_true] at h
  exact ⟨checkSymm_spec h.1.1.1, checkLower_spec h.1.1.2,
    checkDiagNonneg_spec h.1.2, checkLDLFactor_spec h.2⟩

/-- **Soundness of the LDL checker.**  If `checkLDL n A L D = true` then
`A` is positive semidefinite on every rational vector. -/
theorem checkLDL_sound {n : Nat} {A L : Mat n} {D : Vec n}
    (h : checkLDL n A L D = true) : PSD n A := by
  have hspec := checkLDL_spec h
  have hD : ∀ k, 0 ≤ D k := hspec.2.2.1
  have hfac : ∀ i j, A i j = ldlEntry n L D i j := hspec.2.2.2
  have hq : qf n A = qf n (fun i j => ldlEntry n L D i j) := by
    funext x
    unfold qf
    apply lsum_congr
    intro i _
    apply lsum_congr
    intro j _
    rw [hfac i j]
  intro x
  rw [hq]
  exact ldl_psd n L D hD x

/-- Bool check of the entrywise Gram factorization `A = Bᵀ B`. -/
def checkGramFactor (m n : Nat) (A : Mat n) (B : Fin m → Fin n → Rat) : Bool :=
  allPairs n (fun i j => decide (A i j = gramEntry m n B i j))

theorem checkGramFactor_spec {m n : Nat} {A : Mat n}
    {B : Fin m → Fin n → Rat}
    (h : checkGramFactor m n A B = true) :
    ∀ i j, A i j = gramEntry m n B i j := by
  intro i j
  exact of_decide_eq_true (allPairs_spec h i j)

/-- The executable exact-rational Gram-factor checker (no diagonal `D`). -/
def checkGram (m n : Nat) (A : Mat n) (B : Fin m → Fin n → Rat) : Bool :=
  checkSymm n A && checkGramFactor m n A B

theorem checkGram_spec {m n : Nat} {A : Mat n} {B : Fin m → Fin n → Rat}
    (h : checkGram m n A B = true) :
    MatSymm A ∧ (∀ i j, A i j = gramEntry m n B i j) := by
  unfold checkGram at h
  simp only [Bool.and_eq_true] at h
  exact ⟨checkSymm_spec h.1, checkGramFactor_spec h.2⟩

/-- **Soundness of the Gram checker.**  If `checkGram m n A B = true` then
`A` is positive semidefinite on every rational vector. -/
theorem checkGram_sound {m n : Nat} {A : Mat n}
    {B : Fin m → Fin n → Rat} (h : checkGram m n A B = true) : PSD n A := by
  have hspec := checkGram_spec h
  have hfac : ∀ i j, A i j = gramEntry m n B i j := hspec.2
  have hq : qf n A = qf n (fun i j => gramEntry m n B i j) := by
    funext x
    unfold qf
    apply lsum_congr
    intro i _
    apply lsum_congr
    intro j _
    rw [hfac i j]
  intro x
  rw [hq]
  exact gram_psd m n B x

/-! ## Symmetry of the factorization entries and self-acceptance -/

theorem ldlEntry_symm (n : Nat) (L : Mat n) (D : Vec n) (i j : Fin n) :
    ldlEntry n L D i j = ldlEntry n L D j i := by
  unfold ldlEntry
  apply lsum_congr
  intro k _
  grind

theorem gramEntry_symm (m n : Nat) (B : Fin m → Fin n → Rat) (i j : Fin n) :
    gramEntry m n B i j = gramEntry m n B j i := by
  unfold gramEntry
  apply lsum_congr
  intro k _
  rw [Rat.mul_comm]

theorem allPairs_true {n : Nat} {p : Fin n → Fin n → Bool}
    (h : ∀ i j, p i j = true) : allPairs n p = true := by
  unfold allPairs
  apply List.all_eq_true.mpr
  intro i _
  apply List.all_eq_true.mpr
  intro j _
  exact h i j

/-- Every rational `L D Lᵀ` with lower-triangular `L` and nonnegative `D` is
accepted by the LDL checker. -/
theorem checkLDL_self {n : Nat} {L : Mat n} {D : Vec n}
    (hL : checkLower n L = true) (hD : checkDiagNonneg n D = true) :
    checkLDL n (fun i j => ldlEntry n L D i j) L D = true := by
  have hsym : checkSymm n (fun i j => ldlEntry n L D i j) = true := by
    unfold checkSymm
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr (ldlEntry_symm n L D i j)
  have hfac : checkLDLFactor n (fun i j => ldlEntry n L D i j) L D = true := by
    unfold checkLDLFactor
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr rfl
  unfold checkLDL
  rw [hsym, hL, hD, hfac]
  rfl

/-- Every rational Gram matrix `Bᵀ B` (with arbitrary `m × n` rational factor
`B`) is accepted by the Gram checker. -/
theorem checkGram_self (m n : Nat) (B : Fin m → Fin n → Rat) :
    checkGram m n (fun i j => gramEntry m n B i j) B = true := by
  have hsym : checkSymm n (fun i j => gramEntry m n B i j) = true := by
    unfold checkSymm
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr (gramEntry_symm m n B i j)
  have hfac : checkGramFactor m n (fun i j => gramEntry m n B i j) B = true := by
    unfold checkGramFactor
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr rfl
  unfold checkGram
  rw [hsym, hfac]
  rfl

/-! ## Small concrete rational matrices for kernel evaluation -/

def mat2 (a b c d : Rat) : Mat 2 := fun i j =>
  if i.val = 0 then (if j.val = 0 then a else b)
  else (if j.val = 0 then c else d)

def vec2 (a b : Rat) : Vec 2 := fun i => if i.val = 0 then a else b

def mat3 (a00 a01 a02 a10 a11 a12 a20 a21 a22 : Rat) : Mat 3 := fun i j =>
  if i.val = 0 then
    (if j.val = 0 then a00 else if j.val = 1 then a01 else a02)
  else if i.val = 1 then
    (if j.val = 0 then a10 else if j.val = 1 then a11 else a12)
  else
    (if j.val = 0 then a20 else if j.val = 1 then a21 else a22)

def vec3 (a b c : Rat) : Vec 3 := fun i =>
  if i.val = 0 then a else if i.val = 1 then b else c

/-! ### Accepted certificates -/

/-- `A = I₂`, `L = I₂`, `D = (1,1)`. -/
theorem ex_identity_check :
    checkLDL 2 (mat2 1 0 0 1) (mat2 1 0 0 1) (vec2 1 1) = true := by decide +kernel

theorem ex_identity_psd : PSD 2 (mat2 1 0 0 1) :=
  checkLDL_sound ex_identity_check

/-- Nontrivial rational LDL: `A = [[2,1],[1,2]]`,
`L = [[1,0],[1/2,1]]`, `D = diag(2,3/2)`. -/
theorem ex_nontrivial_check :
    checkLDL 2 (mat2 2 1 1 2) (mat2 1 0 (1/2) 1) (vec2 2 (3/2)) = true := by
  decide +kernel

theorem ex_nontrivial_psd : PSD 2 (mat2 2 1 1 2) :=
  checkLDL_sound ex_nontrivial_check

/-- General non-diagonal 3×3 rational PSD matrix:
`A = [[4,2,0],[2,5,1],[0,1,3]]`, `L = [[1,0,0],[1/2,1,0],[0,1/4,1]]`,
`D = (4,4,11/4)`. -/
theorem ex_general3_check :
    checkLDL 3 (mat3 4 2 0 2 5 1 0 1 3)
      (mat3 1 0 0 (1/2) 1 0 0 (1/4) 1) (vec3 4 4 (11/4)) = true := by
  decide +kernel

theorem ex_general3_psd : PSD 3 (mat3 4 2 0 2 5 1 0 1 3) :=
  checkLDL_sound ex_general3_check

/-- Rectangular rational Gram factor `B` (3×2) with `Bᵀ B = [[2,1],[1,2]]`. -/
def gramB : Fin 3 → Fin 2 → Rat := fun k i =>
  if k.val = 0 then (if i.val = 0 then 1 else 0)
  else if k.val = 1 then (if i.val = 0 then 1 else 1)
  else (if i.val = 0 then 0 else 1)

theorem ex_gram_check :
    checkGram 3 2 (mat2 2 1 1 2) gramB = true := by decide +kernel

theorem ex_gram_psd : PSD 2 (mat2 2 1 1 2) :=
  checkGram_sound ex_gram_check

/-! ### Rejected certificates -/

/-- `[[1,2],[2,1]]` with `L = I`, `D = (1,1)` fails the factorization check. -/
theorem ex_bad_factor_check :
    checkLDL 2 (mat2 1 2 2 1) (mat2 1 0 0 1) (vec2 1 1) = false := by decide +kernel

/-- The same matrix is not PSD (witness `x = (1,-1)` gives `xᵀ A x = -2`). -/
theorem ex_bad_not_psd : ¬ PSD 2 (mat2 1 2 2 1) := by
  intro h
  have hx := h (vec2 1 (-1))
  have hv : qf 2 (mat2 1 2 2 1) (vec2 1 (-1)) = -2 := by decide +kernel
  rw [hv] at hx
  exact absurd hx (by decide +kernel)

/-- `A = diag(1,-1)` with `L = I`, `D = (1,-1)` passes factorization but is
rejected because `D₂ < 0`. -/
theorem ex_negative_diag_check :
    checkLDL 2 (mat2 1 0 0 (-1)) (mat2 1 0 0 1) (vec2 1 (-1)) = false := by
  decide +kernel

/-- The factorization part of the previous example does hold. -/
theorem ex_negative_diag_factor :
    checkLDLFactor 2 (mat2 1 0 0 (-1)) (mat2 1 0 0 1) (vec2 1 (-1)) = true := by
  decide +kernel

/-- Only the nonnegativity check rejects the negative-diagonal example. -/
theorem ex_negative_diag_nonneg :
    checkDiagNonneg 2 (vec2 1 (-1)) = false := by decide +kernel

/-! ## Reflection: the checkers are exact decision procedures -/

theorem checkSymm_iff {n : Nat} {A : Mat n} :
    checkSymm n A = true ↔ MatSymm A := by
  constructor
  · exact checkSymm_spec
  · intro h
    unfold checkSymm
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr (h i j)

theorem checkLower_iff {n : Nat} {L : Mat n} :
    checkLower n L = true ↔ MatLower L := by
  constructor
  · exact checkLower_spec
  · intro h
    unfold checkLower
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr (fun hij => h i j hij)

theorem checkDiagNonneg_iff {n : Nat} {D : Vec n} :
    checkDiagNonneg n D = true ↔ ∀ k, 0 ≤ D k := by
  constructor
  · exact checkDiagNonneg_spec
  · intro h
    unfold checkDiagNonneg
    apply List.all_eq_true.mpr
    intro k _
    exact decide_eq_true_eq.mpr (h k)

theorem checkLDLFactor_iff {n : Nat} {A L : Mat n} {D : Vec n} :
    checkLDLFactor n A L D = true ↔
      ∀ i j, A i j = ldlEntry n L D i j := by
  constructor
  · exact checkLDLFactor_spec
  · intro h
    unfold checkLDLFactor
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr (h i j)

theorem checkGramFactor_iff {m n : Nat} {A : Mat n}
    {B : Fin m → Fin n → Rat} :
    checkGramFactor m n A B = true ↔
      ∀ i j, A i j = gramEntry m n B i j := by
  constructor
  · exact checkGramFactor_spec
  · intro h
    unfold checkGramFactor
    apply allPairs_true
    intro i j
    exact decide_eq_true_eq.mpr (h i j)

/-- Complete specification of the LDL checker: it returns `true` exactly when
the four certificate conditions hold. -/
theorem checkLDL_iff {n : Nat} {A L : Mat n} {D : Vec n} :
    checkLDL n A L D = true ↔
      MatSymm A ∧ MatLower L ∧ (∀ k, 0 ≤ D k) ∧
        (∀ i j, A i j = ldlEntry n L D i j) := by
  constructor
  · exact checkLDL_spec
  · rintro ⟨hsym, hlow, hnn, hfac⟩
    unfold checkLDL
    rw [checkSymm_iff.mpr hsym, checkLower_iff.mpr hlow,
      checkDiagNonneg_iff.mpr hnn, checkLDLFactor_iff.mpr hfac]
    rfl

/-- Complete specification of the Gram checker. -/
theorem checkGram_iff {m n : Nat} {A : Mat n} {B : Fin m → Fin n → Rat} :
    checkGram m n A B = true ↔
      MatSymm A ∧ (∀ i j, A i j = gramEntry m n B i j) := by
  constructor
  · exact checkGram_spec
  · rintro ⟨hsym, hfac⟩
    unfold checkGram
    rw [checkSymm_iff.mpr hsym, checkGramFactor_iff.mpr hfac]
    rfl

/-! ## A 4×4 rational semidefinite (boundary) example -/

def mat4 (a00 a01 a02 a03 a10 a11 a12 a13
          a20 a21 a22 a23 a30 a31 a32 a33 : Rat) : Mat 4 := fun i j =>
  if i.val = 0 then
    (if j.val = 0 then a00 else if j.val = 1 then a01
     else if j.val = 2 then a02 else a03)
  else if i.val = 1 then
    (if j.val = 0 then a10 else if j.val = 1 then a11
     else if j.val = 2 then a12 else a13)
  else if i.val = 2 then
    (if j.val = 0 then a20 else if j.val = 1 then a21
     else if j.val = 2 then a22 else a23)
  else
    (if j.val = 0 then a30 else if j.val = 1 then a31
     else if j.val = 2 then a32 else a33)

def vec4 (a b c d : Rat) : Vec 4 := fun i =>
  if i.val = 0 then a else if i.val = 1 then b
  else if i.val = 2 then c else d

/-- `A = L D Lᵀ` for a non-diagonal lower-triangular rational `L` and the
singular nonnegative diagonal `D = diag(1,0,3,4)`.  This is a boundary
(semidefinite, rank-3) rational PSD matrix. -/
theorem ex_general4_check :
    checkLDL 4
      (mat4 1 (1/2) (1/3) (1/4)
            (1/2) (1/4) (1/6) (1/8)
            (1/3) (1/6) (28/9) (19/12)
            (1/4) (1/8) (19/12) (77/16))
      (mat4 1 0 0 0
            (1/2) 1 0 0
            (1/3) (1/2) 1 0
            (1/4) (1/3) (1/2) 1)
      (vec4 1 0 3 4) = true := by decide +kernel

theorem ex_general4_psd :
    PSD 4
      (mat4 1 (1/2) (1/3) (1/4)
            (1/2) (1/4) (1/6) (1/8)
            (1/3) (1/6) (28/9) (19/12)
            (1/4) (1/8) (19/12) (77/16)) :=
  checkLDL_sound ex_general4_check

end Pod5

#print axioms Pod5.Mat
#print axioms Pod5.MatLower
#print axioms Pod5.MatSymm
#print axioms Pod5.PSD
#print axioms Pod5.Vec
#print axioms Pod5.allPairs
#print axioms Pod5.allPairs_spec
#print axioms Pod5.allPairs_true
#print axioms Pod5.checkDiagNonneg
#print axioms Pod5.checkDiagNonneg_iff
#print axioms Pod5.checkDiagNonneg_spec
#print axioms Pod5.checkGram
#print axioms Pod5.checkGramFactor
#print axioms Pod5.checkGramFactor_iff
#print axioms Pod5.checkGramFactor_spec
#print axioms Pod5.checkGram_iff
#print axioms Pod5.checkGram_self
#print axioms Pod5.checkGram_sound
#print axioms Pod5.checkGram_spec
#print axioms Pod5.checkLDL
#print axioms Pod5.checkLDLFactor
#print axioms Pod5.checkLDLFactor_iff
#print axioms Pod5.checkLDLFactor_spec
#print axioms Pod5.checkLDL_iff
#print axioms Pod5.checkLDL_self
#print axioms Pod5.checkLDL_sound
#print axioms Pod5.checkLDL_spec
#print axioms Pod5.checkLower
#print axioms Pod5.checkLower_iff
#print axioms Pod5.checkLower_spec
#print axioms Pod5.checkSymm
#print axioms Pod5.checkSymm_iff
#print axioms Pod5.checkSymm_spec
#print axioms Pod5.ex_bad_factor_check
#print axioms Pod5.ex_bad_not_psd
#print axioms Pod5.ex_general3_check
#print axioms Pod5.ex_general3_psd
#print axioms Pod5.ex_general4_check
#print axioms Pod5.ex_general4_psd
#print axioms Pod5.ex_gram_check
#print axioms Pod5.ex_gram_psd
#print axioms Pod5.ex_identity_check
#print axioms Pod5.ex_identity_psd
#print axioms Pod5.ex_negative_diag_check
#print axioms Pod5.ex_negative_diag_factor
#print axioms Pod5.ex_negative_diag_nonneg
#print axioms Pod5.ex_nontrivial_check
#print axioms Pod5.ex_nontrivial_psd
#print axioms Pod5.gramB
#print axioms Pod5.gramEntry
#print axioms Pod5.gramEntry_symm
#print axioms Pod5.gram_psd
#print axioms Pod5.idx
#print axioms Pod5.ldlEntry
#print axioms Pod5.ldlEntry_symm
#print axioms Pod5.ldl_psd
#print axioms Pod5.lsum
#print axioms Pod5.lsum_add
#print axioms Pod5.lsum_comm
#print axioms Pod5.lsum_congr
#print axioms Pod5.lsum_cons
#print axioms Pod5.lsum_mul_left
#print axioms Pod5.lsum_mul_right
#print axioms Pod5.lsum_nil
#print axioms Pod5.lsum_nonneg
#print axioms Pod5.lsum_zero
#print axioms Pod5.mat2
#print axioms Pod5.mat3
#print axioms Pod5.mat4
#print axioms Pod5.qf
#print axioms Pod5.qf_gram
#print axioms Pod5.qf_ldl
#print axioms Pod5.rat_mul_self_nonneg
#print axioms Pod5.vec2
#print axioms Pod5.vec3
#print axioms Pod5.vec4

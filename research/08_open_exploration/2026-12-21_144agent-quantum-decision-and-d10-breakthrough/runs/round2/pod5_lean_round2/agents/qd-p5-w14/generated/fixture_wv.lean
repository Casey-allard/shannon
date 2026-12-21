import Init
import Init.Omega

/-!
# `qd-p5-w14` (Round 2) — exact rational Farkas certificate kernel (LDL^T / Gram PSD)

Standalone Lean 4.32.2 module (`Init` only, no Mathlib, no `Finset`).
Pod 5, Round 1, of the 2026-12-21 quantum-decision / d10 campaign.

For a rational symmetric matrix `A : Fin n → Fin n → Rat`, `PSD A` means
`A` is symmetric and `x^T A x ≥ 0` for every rational vector `x`.
`psd_of_ldl` proves that any rational LDL^T factorization
`A i j = Σ_k L i k * D k * L j k` with lower-triangular `L` and
nonnegative diagonal `D` makes `A` PSD, via the exact algebraic identity
`x^T A x = Σ_k D k * (Σ_i L i k * x i)^2`.

The module also proves the PSD closure basics: zero, nonnegative diagonal,
sum, and congruence `B^T A B`, plus a concrete rational Cholesky example
checked by the kernel (`decide` / `rfl`).
-/

namespace Pod5

/-! ## List-based finite sums

`Init` has no `Finset`; finite sums over `Fin n` are implemented as
`List` sums over `List.finRange n`.  The generic `lsum` API below is
proved by `List` induction.
-/

/-- Sum of `f` over a list `l`, with values in `Rat`. -/
def lsum {α : Type} (l : List α) (f : α → Rat) : Rat :=
  (l.map f).sum

theorem lsum_nil {α : Type} (f : α → Rat) : lsum [] f = 0 := rfl

theorem lsum_cons {α : Type} (a : α) (l : List α) (f : α → Rat) :
    lsum (a :: l) f = f a + lsum l f := by
  rw [lsum, List.map_cons, List.sum_cons]
  rfl

theorem lsum_congr {α : Type} (l : List α) {f g : α → Rat}
    (h : ∀ a, f a = g a) : lsum l f = lsum l g := by
  induction l with
  | nil => rfl
  | cons a t ih => rw [lsum_cons, lsum_cons, h a, ih]

theorem lsum_zero {α : Type} (l : List α) :
    lsum l (fun _ => (0 : Rat)) = 0 := by
  induction l with
  | nil => rfl
  | cons a t ih => rw [lsum_cons, ih, Rat.add_zero]

theorem lsum_add {α : Type} (l : List α) (f g : α → Rat) :
    lsum l (fun a => f a + g a) = lsum l f + lsum l g := by
  induction l with
  | nil =>
      rw [lsum_nil, lsum_nil, lsum_nil]
      exact (Rat.zero_add 0).symm
  | cons a t ih =>
      rw [lsum_cons, lsum_cons, lsum_cons, ih]
      grind [Rat.add_assoc, Rat.add_comm, Rat.add_left_comm]

theorem lsum_neg {α : Type} (l : List α) (f : α → Rat) :
    lsum l (fun a => - f a) = - lsum l f := by
  induction l with
  | nil => rw [lsum_nil, lsum_nil, Rat.neg_zero]
  | cons a t ih =>
      rw [lsum_cons, lsum_cons, ih, Rat.neg_add]

theorem lsum_mul_left {α : Type} (l : List α) (c : Rat) (f : α → Rat) :
    lsum l (fun a => c * f a) = c * lsum l f := by
  induction l with
  | nil => rw [lsum_nil, lsum_nil, Rat.mul_zero]
  | cons a t ih =>
      rw [lsum_cons, lsum_cons, ih, Rat.mul_add]

theorem lsum_mul_right {α : Type} (l : List α) (f : α → Rat) (c : Rat) :
    lsum l (fun a => f a * c) = lsum l f * c := by
  induction l with
  | nil => rw [lsum_nil, lsum_nil, Rat.zero_mul]
  | cons a t ih =>
      rw [lsum_cons, lsum_cons, ih, Rat.add_mul]

theorem lsum_nonneg {α : Type} (l : List α) {f : α → Rat}
    (h : ∀ a ∈ l, 0 ≤ f a) : 0 ≤ lsum l f := by
  induction l with
  | nil => rw [lsum_nil]; exact (Rat.le_refl (a := (0 : Rat)))
  | cons a t ih =>
      rw [lsum_cons]
      exact Rat.add_nonneg (h a (by simp))
        (ih (fun b hb => h b (by simp [hb])))

theorem lsum_eq_zero_of_forall {α : Type} (l : List α) {f : α → Rat}
    (h : ∀ a ∈ l, f a = 0) : lsum l f = 0 := by
  induction l with
  | nil => rfl
  | cons a t ih =>
      rw [lsum_cons, h a (by simp), ih (fun b hb => h b (by simp [hb]))]
      exact Rat.zero_add 0

theorem lsum_eq_single {α : Type} [DecidableEq α] (l : List α) (i : α)
    (f : α → Rat) (v : Rat) (hmem : i ∈ l) (hnodup : l.Nodup)
    (hzero : ∀ j ∈ l, j ≠ i → f j = 0) (hi : f i = v) :
    lsum l f = v := by
  induction l with
  | nil => simp at hmem
  | cons a t ih =>
      rw [lsum_cons]
      by_cases hai : a = i
      · subst i
        have hnot : a ∉ t := (List.nodup_cons.mp hnodup).1
        have htail : lsum t f = 0 := by
          apply lsum_eq_zero_of_forall
          intro b hb
          exact hzero b (by simp [hb]) (fun h => hnot (h ▸ hb))
        rw [htail, hi, Rat.add_zero]
      · have hfa : f a = 0 := hzero a (by simp) (fun h => hai h)
        have hit : i ∈ t := by
          have hmem' : i = a ∨ i ∈ t := by
            simpa using (List.mem_cons.mp hmem : i = a ∨ i ∈ t)
          exact hmem'.resolve_left (fun h => hai h.symm)
        have htNodup : t.Nodup := (List.nodup_cons.mp hnodup).2
        rw [hfa, ih hit htNodup (fun b hb hbi => hzero b (by simp [hb]) hbi)]
        exact Rat.zero_add v

theorem lsum_comm {α β : Type} (l : List α) (m : List β)
    (f : α → β → Rat) :
    lsum l (fun a => lsum m (fun b => f a b))
      = lsum m (fun b => lsum l (fun a => f a b)) := by
  induction l with
  | nil =>
      have hzero : lsum m (fun b => lsum [] (fun a => f a b))
          = lsum m (fun _ => (0 : Rat)) := by
        apply lsum_congr; intro b; rfl
      rw [lsum_nil, hzero, lsum_zero]
  | cons a t ih =>
      rw [lsum_cons, ih]
      have hstep : lsum m (fun b => lsum (a :: t) (fun a' => f a' b))
          = lsum m (fun b => f a b + lsum t (fun a' => f a' b)) := by
        apply lsum_congr; intro b
        exact lsum_cons a t (fun a' => f a' b)
      rw [hstep, lsum_add]

/-- Finite sum of `f : Fin n → Rat`, via `List.finRange n`. -/
def rsum (n : Nat) (f : Fin n → Rat) : Rat :=
  lsum (List.finRange n) f

theorem rsum_congr {n : Nat} {f g : Fin n → Rat} (h : ∀ i, f i = g i) :
    rsum n f = rsum n g :=
  lsum_congr (List.finRange n) h

theorem rsum_zero (n : Nat) : rsum n (fun _ => (0 : Rat)) = 0 :=
  lsum_zero (List.finRange n)

theorem rsum_add {n : Nat} (f g : Fin n → Rat) :
    rsum n (fun i => f i + g i) = rsum n f + rsum n g :=
  lsum_add (List.finRange n) f g

theorem rsum_neg {n : Nat} (f : Fin n → Rat) :
    rsum n (fun i => - f i) = - rsum n f :=
  lsum_neg (List.finRange n) f

theorem rsum_mul_left {n : Nat} (c : Rat) (f : Fin n → Rat) :
    rsum n (fun i => c * f i) = c * rsum n f :=
  lsum_mul_left (List.finRange n) c f

theorem rsum_mul_right {n : Nat} (f : Fin n → Rat) (c : Rat) :
    rsum n (fun i => f i * c) = rsum n f * c :=
  lsum_mul_right (List.finRange n) f c

theorem rsum_nonneg {n : Nat} {f : Fin n → Rat} (h : ∀ i, 0 ≤ f i) :
    0 ≤ rsum n f :=
  lsum_nonneg (List.finRange n) (fun i _ => h i)

theorem rsum_comm {n m : Nat} (f : Fin n → Fin m → Rat) :
    rsum n (fun i => rsum m (fun j => f i j))
      = rsum m (fun j => rsum n (fun i => f i j)) :=
  lsum_comm (List.finRange n) (List.finRange m) f

theorem nodup_finRange (n : Nat) : (List.finRange n).Nodup := by
  induction n with
  | zero => exact List.nodup_nil
  | succ n ih =>
      rw [List.finRange_succ, List.nodup_cons]
      refine ⟨?_, ?_⟩
      · intro hmem
        rw [List.mem_map] at hmem
        obtain ⟨i, _, hi⟩ := hmem
        exact Fin.succ_ne_zero i hi
      · rw [List.nodup_iff_pairwise_ne] at ih ⊢
        exact ih.map Fin.succ (fun a b hab h => hab (Fin.succ_inj.mp h))

theorem rsum_eq_single {n : Nat} (i : Fin n) (f : Fin n → Rat) (v : Rat)
    (hzero : ∀ j, j ≠ i → f j = 0) (hi : f i = v) :
    rsum n f = v :=
  lsum_eq_single (List.finRange n) i f v (List.mem_finRange i)
    (nodup_finRange n) (fun j _ hj => hzero j hj) hi

/-- The square of a rational number is nonnegative. -/
theorem rat_sq_nonneg (a : Rat) : 0 ≤ a * a := by
  rcases Rat.nonneg_total a with h | h
  · exact Rat.mul_nonneg h h
  · have h2 : 0 ≤ (-a) * (-a) := Rat.mul_nonneg h h
    have heq : (-a) * (-a) = a * a := by
      grind [Rat.neg_mul, Rat.mul_neg, Rat.neg_neg]
    rwa [heq] at h2

/-! ## Rational matrices, quadratic forms and the exact PSD predicate -/

/-- Rational column vector of length `n`. -/
abbrev RVec (n : Nat) := Fin n → Rat

/-- Rational square matrix of size `n`. -/
abbrev RMat (n : Nat) := Fin n → Fin n → Rat

/-- Symmetry of a rational matrix. -/
def IsSymm {n : Nat} (A : RMat n) : Prop :=
  ∀ i j, A i j = A j i

/-- Quadratic form `x^T A x = Σ_i x i * (Σ_j A i j * x j)`. -/
def qform {n : Nat} (A : RMat n) (x : RVec n) : Rat :=
  rsum n (fun i => x i * rsum n (fun j => A i j * x j))

/-- Exact PSD predicate over `Rat`: symmetric and nonnegative on all
rational vectors. -/
def PSD {n : Nat} (A : RMat n) : Prop :=
  IsSymm A ∧ ∀ x : RVec n, 0 ≤ qform A x

/-- Entrywise nonnegative diagonal vector. -/
def DiagNonneg {n : Nat} (d : RVec n) : Prop :=
  ∀ i, 0 ≤ d i

/-- A general (not necessarily unit-diagonal) rational LDL^T
factorization of `A`: `L` is lower triangular, `D` is nonnegative
diagonal, and `A i j = Σ_k L i k * D k * L j k`. -/
structure LDL {n : Nat} (A : RMat n) where
  L : RMat n
  D : RVec n
  lower : ∀ i j, i < j → L i j = 0
  dnonneg : DiagNonneg D
  factor : ∀ i j, A i j = rsum n (fun k => L i k * D k * L j k)

/-- A unit-diagonal rational LDL^T factorization. -/
structure UnitLDL {n : Nat} (A : RMat n) extends LDL A where
  unit : ∀ i, L i i = 1

/-- The rank-one summation identity behind the LDL^T PSD proof:
`Σ_i Σ_j a_i ((b_i c b_j) a_j) = c (Σ_i b_i a_i) (Σ_j b_j a_j)`. -/
theorem rsum_rank1 {n : Nat} (c : Rat) (a b : Fin n → Rat) :
    rsum n (fun i => rsum n (fun j => a i * ((b i * c * b j) * a j)))
      = c * ((rsum n (fun i => b i * a i)) * (rsum n (fun j => b j * a j))) := by
  have e1 : rsum n (fun i => rsum n (fun j => a i * ((b i * c * b j) * a j)))
      = rsum n (fun i => rsum n (fun j => (c * (b i * a i)) * (b j * a j))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    grind [Rat.mul_comm, Rat.mul_assoc]
  rw [e1]
  have e2 : rsum n (fun i => rsum n (fun j => (c * (b i * a i)) * (b j * a j)))
      = rsum n (fun i => (c * (b i * a i)) * rsum n (fun j => b j * a j)) := by
    apply rsum_congr; intro i
    exact rsum_mul_left (c * (b i * a i)) (fun j => b j * a j)
  rw [e2]
  rw [rsum_mul_right (fun i => c * (b i * a i)) (rsum n (fun j => b j * a j))]
  rw [rsum_mul_left c (fun i => b i * a i)]
  grind [Rat.mul_assoc]

/-- The exact LDL^T quadratic-form identity: if `A i j = Σ_k L i k D k L j k`
then `x^T A x = Σ_k D k * (Σ_i L i k x i) * (Σ_j L j k x j)`. -/
theorem qform_ldl {n : Nat} {A : RMat n} (h : LDL A) (x : RVec n) :
    qform A x
      = rsum n (fun k => h.D k *
          ((rsum n (fun i => h.L i k * x i)) * (rsum n (fun j => h.L j k * x j)))) := by
  have hA : qform A x
      = rsum n (fun i => x i * rsum n (fun j => (rsum n (fun k => h.L i k * h.D k * h.L j k)) * x j)) := by
    unfold qform
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    apply rsum_congr; intro j
    rw [h.factor i j]
  have h1 : rsum n (fun i => x i * rsum n (fun j => (rsum n (fun k => h.L i k * h.D k * h.L j k)) * x j))
      = rsum n (fun i => x i * rsum n (fun j => rsum n (fun k => (h.L i k * h.D k * h.L j k) * x j))) := by
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    apply rsum_congr; intro j
    exact (rsum_mul_right (fun k => h.L i k * h.D k * h.L j k) (x j)).symm
  have h2 : rsum n (fun i => x i * rsum n (fun j => rsum n (fun k => (h.L i k * h.D k * h.L j k) * x j)))
      = rsum n (fun i => x i * rsum n (fun k => rsum n (fun j => (h.L i k * h.D k * h.L j k) * x j))) := by
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    exact rsum_comm (n := n) (m := n) (fun j k => (h.L i k * h.D k * h.L j k) * x j)
  have h3 : rsum n (fun i => x i * rsum n (fun k => rsum n (fun j => (h.L i k * h.D k * h.L j k) * x j)))
      = rsum n (fun i => rsum n (fun k => x i * rsum n (fun j => (h.L i k * h.D k * h.L j k) * x j))) := by
    apply rsum_congr; intro i
    exact (rsum_mul_left (x i) (fun k => rsum n (fun j => (h.L i k * h.D k * h.L j k) * x j))).symm
  have h4 : rsum n (fun i => rsum n (fun k => x i * rsum n (fun j => (h.L i k * h.D k * h.L j k) * x j)))
      = rsum n (fun i => rsum n (fun k => rsum n (fun j => x i * ((h.L i k * h.D k * h.L j k) * x j)))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro k
    exact (rsum_mul_left (x i) (fun j => (h.L i k * h.D k * h.L j k) * x j)).symm
  have h5 : rsum n (fun i => rsum n (fun k => rsum n (fun j => x i * ((h.L i k * h.D k * h.L j k) * x j))))
      = rsum n (fun k => rsum n (fun i => rsum n (fun j => x i * ((h.L i k * h.D k * h.L j k) * x j)))) := by
    exact rsum_comm (n := n) (m := n)
      (fun i k => rsum n (fun j => x i * ((h.L i k * h.D k * h.L j k) * x j)))
  have h6 : rsum n (fun k => rsum n (fun i => rsum n (fun j => x i * ((h.L i k * h.D k * h.L j k) * x j))))
      = rsum n (fun k => h.D k *
          ((rsum n (fun i => h.L i k * x i)) * (rsum n (fun j => h.L j k * x j)))) := by
    apply rsum_congr; intro k
    exact rsum_rank1 (h.D k) x (fun i => h.L i k)
  rw [hA, h1, h2, h3, h4, h5, h6]

/-- **Main theorem**: an exact rational LDL^T factorization with
nonnegative diagonal makes `A` PSD over `Rat`. -/
theorem psd_of_ldl {n : Nat} {A : RMat n} (h : LDL A) : PSD A := by
  refine ⟨?_, ?_⟩
  · intro i j
    rw [h.factor i j, h.factor j i]
    apply rsum_congr; intro k
    grind [Rat.mul_comm, Rat.mul_assoc]
  · intro x
    rw [qform_ldl h x]
    apply rsum_nonneg; intro k
    exact Rat.mul_nonneg (h.dnonneg k)
      (rat_sq_nonneg (rsum n (fun j => h.L j k * x j)))

/-- Unit-diagonal variant of `psd_of_ldl`. -/
theorem psd_of_unitLDL {n : Nat} {A : RMat n} (h : UnitLDL A) : PSD A :=
  psd_of_ldl h.toLDL

/-! ## PSD closure basics: zero, diagonal, sum, congruence -/

/-- The zero matrix is PSD. -/
theorem psd_zero (n : Nat) : PSD (fun _ _ : Fin n => (0 : Rat)) := by
  refine ⟨?_, ?_⟩
  · intro i j; rfl
  · intro x
    have hq : qform (fun _ _ : Fin n => (0 : Rat)) x = 0 := by
      unfold qform
      have h1 : rsum n (fun i => x i * rsum n (fun j => (0 : Rat) * x j))
          = rsum n (fun _ => (0 : Rat)) := by
        apply rsum_congr; intro i
        have h2 : rsum n (fun j => (0 : Rat) * x j) = 0 := by
          rw [show rsum n (fun j => (0 : Rat) * x j) = rsum n (fun _ => (0 : Rat)) from by
            apply rsum_congr; intro j; exact Rat.zero_mul (x j)]
          exact rsum_zero n
        rw [h2, Rat.mul_zero]
      rw [h1, rsum_zero]
    rw [hq]
    exact Rat.le_refl

/-- Quadratic form of a diagonal matrix. -/
theorem qform_diag {n : Nat} (d : RVec n) (x : RVec n) :
    qform (fun i j => if i = j then d i else (0 : Rat)) x
      = rsum n (fun i => d i * (x i * x i)) := by
  unfold qform
  apply rsum_congr; intro i
  have hinner : rsum n (fun j => (if i = j then d i else (0 : Rat)) * x j)
      = d i * x i := by
    apply rsum_eq_single i (fun j => (if i = j then d i else (0 : Rat)) * x j) (d i * x i)
    · intro j hj
      have hne : i ≠ j := fun h => hj h.symm
      rw [if_neg hne, Rat.zero_mul]
    · rw [if_pos rfl]
  rw [hinner]
  grind [Rat.mul_comm, Rat.mul_assoc]

/-- A diagonal matrix with nonnegative rational entries is PSD. -/
theorem psd_diag {n : Nat} (d : RVec n) (hd : DiagNonneg d) :
    PSD (fun i j => if i = j then d i else (0 : Rat)) := by
  refine ⟨?_, ?_⟩
  · intro i j
    dsimp only
    by_cases hij : i = j
    · subst j; rfl
    · have hji : j ≠ i := fun h => hij h.symm
      rw [if_neg hij, if_neg hji]
  · intro x
    rw [qform_diag]
    apply rsum_nonneg; intro i
    exact Rat.mul_nonneg (hd i) (rat_sq_nonneg (x i))

/-- The quadratic form is additive in the matrix. -/
theorem qform_add {n : Nat} (A B : RMat n) (x : RVec n) :
    qform (fun i j => A i j + B i j) x = qform A x + qform B x := by
  unfold qform
  rw [← rsum_add (f := fun i => x i * rsum n (fun j => A i j * x j))
                  (g := fun i => x i * rsum n (fun j => B i j * x j))]
  apply rsum_congr; intro i
  have hinner : rsum n (fun j => (A i j + B i j) * x j)
      = rsum n (fun j => A i j * x j) + rsum n (fun j => B i j * x j) := by
    rw [← rsum_add (f := fun j => A i j * x j) (g := fun j => B i j * x j)]
    apply rsum_congr; intro j
    exact Rat.add_mul (A i j) (B i j) (x j)
  rw [hinner, Rat.mul_add]

/-- Sum of two PSD rational matrices is PSD. -/
theorem psd_add {n : Nat} {A B : RMat n} (hA : PSD A) (hB : PSD B) :
    PSD (fun i j => A i j + B i j) := by
  refine ⟨?_, ?_⟩
  · intro i j
    dsimp only
    rw [hA.1 i j, hB.1 i j]
  · intro x
    rw [qform_add]
    exact Rat.add_nonneg (hA.2 x) (hB.2 x)

/-- Matrix-vector product `(B x) k = Σ_i B k i * x i`. -/
def matVec {n : Nat} (B : RMat n) (x : RVec n) : RVec n :=
  fun k => rsum n (fun i => B k i * x i)

/-- Congruence `B^T A B`, with entry
`(B^T A B) i j = Σ_k Σ_l B k i * (A k l * B l j)`. -/
def congrMat {n : Nat} (A B : RMat n) : RMat n :=
  fun i j => rsum n (fun k => rsum n (fun l => B k i * (A k l * B l j)))

/-- Product of two finite sums as a double sum. -/
theorem rsum_mul_rsum {n : Nat} (f g : Fin n → Rat) :
    rsum n f * rsum n g = rsum n (fun i => rsum n (fun j => f i * g j)) := by
  rw [← rsum_mul_right f (rsum n g)]
  apply rsum_congr; intro i
  exact (rsum_mul_left (f i) g).symm

/-- Quadratic form of the congruence `B^T A B`:
`x^T (B^T A B) x = (B x)^T A (B x)`. -/
theorem qform_congruence {n : Nat} (A B : RMat n) (x : RVec n) :
    qform (congrMat A B) x = qform A (matVec B x) := by
  -- Entry factor of `congrMat`: pull the vector inside the double sum.
  have hC : ∀ i j, (congrMat A B i j) * x j
      = rsum n (fun k => rsum n (fun l => (B k i * (A k l * B l j)) * x j)) := by
    intro i j
    unfold congrMat
    rw [← rsum_mul_right (fun k => rsum n (fun l => B k i * (A k l * B l j))) (x j)]
    apply rsum_congr; intro k
    exact (rsum_mul_right (fun l => B k i * (A k l * B l j)) (x j)).symm
  -- Left-hand side: expand `qform (congrMat A B) x`.
  have hL0 : qform (congrMat A B) x
      = rsum n (fun i => rsum n (fun j => x i * ((congrMat A B i j) * x j))) := by
    unfold qform
    apply rsum_congr; intro i
    exact (rsum_mul_left (x i) (fun j => (congrMat A B i j) * x j)).symm
  have hL : rsum n (fun i => rsum n (fun j => x i * ((congrMat A B i j) * x j)))
      = rsum n (fun i => rsum n (fun j => x i *
          rsum n (fun k => rsum n (fun l => (B k i * (A k l * B l j)) * x j)))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    rw [hC i j]
  have hL2 : rsum n (fun i => rsum n (fun j => x i *
        rsum n (fun k => rsum n (fun l => (B k i * (A k l * B l j)) * x j))))
      = rsum n (fun i => rsum n (fun j => rsum n (fun k => rsum n (fun l =>
          x i * ((B k i * (A k l * B l j)) * x j))))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    rw [← rsum_mul_left (x i)
      (fun k => rsum n (fun l => (B k i * (A k l * B l j)) * x j))]
    apply rsum_congr; intro k
    rw [← rsum_mul_left (x i) (fun l => (B k i * (A k l * B l j)) * x j)]
  -- Right-hand side: expand `qform A (matVec B x)`.
  have hR : qform A (matVec B x)
      = rsum n (fun k => rsum n (fun i => rsum n (fun l => rsum n (fun j =>
          (B k i * x i) * (A k l * (B l j * x j)))))) := by
    unfold qform matVec
    apply rsum_congr; intro k
    rw [rsum_mul_rsum (fun i => B k i * x i)
      (fun l => A k l * rsum n (fun j => B l j * x j))]
    apply rsum_congr; intro i
    apply rsum_congr; intro l
    rw [← rsum_mul_left (A k l) (fun j => B l j * x j)]
    exact (rsum_mul_left (B k i * x i) (fun j => A k l * (B l j * x j))).symm
  have hR1 : rsum n (fun k => rsum n (fun i => rsum n (fun l => rsum n (fun j =>
        (B k i * x i) * (A k l * (B l j * x j))))))
      = rsum n (fun i => rsum n (fun k => rsum n (fun l => rsum n (fun j =>
          (B k i * x i) * (A k l * (B l j * x j)))))) := by
    exact rsum_comm (n := n) (m := n) (fun k i => rsum n (fun l => rsum n (fun j =>
      (B k i * x i) * (A k l * (B l j * x j)))))
  have hR2 : rsum n (fun i => rsum n (fun k => rsum n (fun l => rsum n (fun j =>
        (B k i * x i) * (A k l * (B l j * x j))))))
      = rsum n (fun i => rsum n (fun k => rsum n (fun j => rsum n (fun l =>
          (B k i * x i) * (A k l * (B l j * x j)))))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro k
    exact rsum_comm (n := n) (m := n) (fun l j =>
      (B k i * x i) * (A k l * (B l j * x j)))
  have hR3 : rsum n (fun i => rsum n (fun k => rsum n (fun j => rsum n (fun l =>
        (B k i * x i) * (A k l * (B l j * x j))))))
      = rsum n (fun i => rsum n (fun j => rsum n (fun k => rsum n (fun l =>
          (B k i * x i) * (A k l * (B l j * x j)))))) := by
    apply rsum_congr; intro i
    exact rsum_comm (n := n) (m := n) (fun k j => rsum n (fun l =>
      (B k i * x i) * (A k l * (B l j * x j))))
  have hR4 : rsum n (fun i => rsum n (fun j => rsum n (fun k => rsum n (fun l =>
        (B k i * x i) * (A k l * (B l j * x j))))))
      = rsum n (fun i => rsum n (fun j => rsum n (fun k => rsum n (fun l =>
          x i * ((B k i * (A k l * B l j)) * x j))))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    apply rsum_congr; intro k
    apply rsum_congr; intro l
    grind [Rat.mul_comm, Rat.mul_assoc]
  rw [hL0, hL, hL2, hR, hR1, hR2, hR3, hR4]

/-- Congruence preserves symmetry. -/
theorem isSymm_congrMat {n : Nat} {A B : RMat n} (hA : IsSymm A) :
    IsSymm (congrMat A B) := by
  intro i j
  unfold congrMat
  rw [rsum_comm (n := n) (m := n) (fun k l => B k j * (A k l * B l i))]
  apply rsum_congr; intro k
  apply rsum_congr; intro l
  rw [hA l k]
  grind [Rat.mul_comm, Rat.mul_assoc]

/-- Congruence `B^T A B` of a PSD rational matrix is PSD. -/
theorem psd_congruence {n : Nat} {A B : RMat n} (hA : PSD A) :
    PSD (congrMat A B) := by
  refine ⟨isSymm_congrMat hA.1, ?_⟩
  intro x
  rw [qform_congruence A B x]
  exact hA.2 (matVec B x)

/-! ## Concrete rational Cholesky examples (kernel-checked by `decide`) -/

theorem rsum2 (f : Fin 2 → Rat) : rsum 2 f = f 0 + f 1 := by
  unfold rsum lsum
  rw [show List.finRange 2 = [0, 1] from by decide]
  simp [List.map, List.sum, Rat.add_zero]

theorem rsum3 (f : Fin 3 → Rat) : rsum 3 f = f 0 + (f 1 + f 2) := by
  unfold rsum lsum
  rw [show List.finRange 3 = [0, 1, 2] from by decide]
  simp [List.map, List.sum, Rat.add_zero]

theorem fin2_cases (i : Fin 2) : i = 0 ∨ i = 1 := by
  revert i
  decide

theorem fin3_cases (i : Fin 3) : i = 0 ∨ i = 1 ∨ i = 2 := by
  revert i
  decide

/-! ### Example 1: `A = [[4, 2], [2, 5]]`,
`L = [[1, 0], [1/2, 1]]`, `D = diag(4, 4)`. -/

def exA2Val (a b : Nat) : Rat :=
  if a = 0 ∧ b = 0 then 4
  else if a = 0 ∧ b = 1 then 2
  else if a = 1 ∧ b = 0 then 2
  else if a = 1 ∧ b = 1 then 5
  else 0

def exL2Val (a b : Nat) : Rat :=
  if a = 0 ∧ b = 0 then 1
  else if a = 1 ∧ b = 0 then mkRat 1 2
  else if a = 1 ∧ b = 1 then 1
  else 0

def exD2Val (_a : Nat) : Rat := 4

def exA2 : RMat 2 := fun i j => exA2Val i.val j.val
def exL2 : RMat 2 := fun i j => exL2Val i.val j.val
def exD2 : RVec 2 := fun i => exD2Val i.val

/-- The 2×2 rational factorization is checked by kernel reduction (`decide`). -/
theorem exA2_ldl_factor :
    ∀ i j : Fin 2, exA2 i j = rsum 2 (fun k => exL2 i k * exD2 k * exL2 j k) := by
  intro i j
  rcases fin2_cases i with rfl | rfl <;> rcases fin2_cases j with rfl | rfl <;>
    (rw [rsum2]
     simp only [exA2, exL2, exD2, exA2Val, exL2Val, exD2Val]
     simp only [Rat.mul_def', Rat.add_def']
     decide)

/-- The bundled `LDL` certificate for the 2×2 example. -/
def exLDL2 : LDL exA2 where
  L := exL2
  D := exD2
  lower := by decide
  dnonneg := by unfold DiagNonneg; decide
  factor := exA2_ldl_factor

theorem exA2_psd : PSD exA2 := psd_of_ldl exLDL2

/-! ### Example 2: the 3×3 rational matrix
`A = [[4, 2, 1], [2, 5, 2], [1, 2, 6]]` with
`L = [[1, 0, 0], [1/2, 1, 0], [1/4, 3/8, 1]]` and
`D = diag(4, 4, 83/16)`. -/

def exA3Val (a b : Nat) : Rat :=
  if a = 0 ∧ b = 0 then 4
  else if a = 0 ∧ b = 1 then 2
  else if a = 0 ∧ b = 2 then 1
  else if a = 1 ∧ b = 0 then 2
  else if a = 1 ∧ b = 1 then 5
  else if a = 1 ∧ b = 2 then 2
  else if a = 2 ∧ b = 0 then 1
  else if a = 2 ∧ b = 1 then 2
  else if a = 2 ∧ b = 2 then 6
  else 0

def exL3Val (a b : Nat) : Rat :=
  if a = b then 1
  else if a = 1 ∧ b = 0 then mkRat 1 2
  else if a = 2 ∧ b = 0 then mkRat 1 4
  else if a = 2 ∧ b = 1 then mkRat 3 8
  else 0

def exD3Val (a : Nat) : Rat :=
  if a = 0 then 4
  else if a = 1 then 4
  else mkRat 83 16

def exA3 : RMat 3 := fun i j => exA3Val i.val j.val
def exL3 : RMat 3 := fun i j => exL3Val i.val j.val
def exD3 : RVec 3 := fun i => exD3Val i.val

/-- The 3×3 rational Cholesky/LDL^T factorization is checked by `decide`. -/
theorem exA3_ldl_factor :
    ∀ i j : Fin 3, exA3 i j = rsum 3 (fun k => exL3 i k * exD3 k * exL3 j k) := by
  intro i j
  rcases fin3_cases i with rfl | rfl | rfl <;>
    rcases fin3_cases j with rfl | rfl | rfl <;>
    (rw [rsum3]
     simp only [exA3, exL3, exD3, exA3Val, exL3Val, exD3Val]
     simp only [Rat.mul_def', Rat.add_def']
     decide)

/-- The bundled `LDL` certificate for the 3×3 example. -/
def exLDL3 : LDL exA3 where
  L := exL3
  D := exD3
  lower := by decide
  dnonneg := by unfold DiagNonneg; decide
  factor := exA3_ldl_factor

theorem exA3_psd : PSD exA3 := psd_of_ldl exLDL3

/-- Unit-diagonal certificate for the 3×3 example (same factorization). -/
def exUnitLDL3 : UnitLDL exA3 where
  toLDL := exLDL3
  unit := by decide

theorem exA3_unit_psd : PSD exA3 := psd_of_unitLDL exUnitLDL3

/-! ## Round 2: Gram PSD certificates and Frobenius inner products -/

/-- Rational Gram factorization certificate:
`S i j = Σ_t w t * V t i * V t j` with `w t ≥ 0`. -/
structure GramCert (n r : Nat) (S : RMat n) where
  w : Fin r → Rat
  V : Fin r → Fin n → Rat
  w_nonneg : ∀ t, 0 ≤ w t
  factor : ∀ i j, S i j = rsum r (fun t => w t * V t i * V t j)

/-- Convert an `LDL` certificate into a `GramCert` (the columns of `L` are
the Gram vectors and `D` are the weights). -/
def LDL.toGram {n : Nat} {A : RMat n} (h : LDL A) : GramCert n n A where
  w := h.D
  V := fun t i => h.L i t
  w_nonneg := h.dnonneg
  factor := fun i j => by
    rw [h.factor i j]
    apply rsum_congr
    intro t
    grind [Rat.mul_comm, Rat.mul_assoc]

/-- Quadratic-form identity for a Gram certificate. -/
theorem qform_gram {n r : Nat} {S : RMat n} (h : GramCert n r S) (x : RVec n) :
    qform S x = rsum r (fun t => h.w t *
      ((rsum n (fun i => h.V t i * x i)) * (rsum n (fun j => h.V t j * x j)))) := by
  have hA : qform S x
      = rsum n (fun i => x i * rsum n (fun j => (rsum r (fun t => h.w t * h.V t i * h.V t j)) * x j)) := by
    unfold qform
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    apply rsum_congr; intro j
    rw [h.factor i j]
  have h1 : rsum n (fun i => x i * rsum n (fun j => (rsum r (fun t => h.w t * h.V t i * h.V t j)) * x j))
      = rsum n (fun i => x i * rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * x j))) := by
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    apply rsum_congr; intro j
    exact (rsum_mul_right (fun t => h.w t * h.V t i * h.V t j) (x j)).symm
  have h2 : rsum n (fun i => x i * rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * x j)))
      = rsum n (fun i => x i * rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j))) := by
    apply rsum_congr; intro i
    apply congrArg (fun z => x i * z)
    exact rsum_comm (n := n) (m := r) (fun j t => (h.w t * h.V t i * h.V t j) * x j)
  have h3 : rsum n (fun i => x i * rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j)))
      = rsum n (fun i => rsum r (fun t => x i * rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j))) := by
    apply rsum_congr; intro i
    exact (rsum_mul_left (x i) (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j))).symm
  have h4 : rsum n (fun i => rsum r (fun t => x i * rsum n (fun j => (h.w t * h.V t i * h.V t j) * x j)))
      = rsum n (fun i => rsum r (fun t => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))) := by
    apply rsum_congr; intro i
    apply rsum_congr; intro t
    exact (rsum_mul_left (x i) (fun j => (h.w t * h.V t i * h.V t j) * x j)).symm
  have h5 : rsum n (fun i => rsum r (fun t => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j))))
      = rsum r (fun t => rsum n (fun i => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))) := by
    exact rsum_comm (n := n) (m := r)
      (fun i t => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))
  have h6 : rsum r (fun t => rsum n (fun i => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j))))
      = rsum r (fun t => h.w t *
          ((rsum n (fun i => h.V t i * x i)) * (rsum n (fun j => h.V t j * x j)))) := by
    apply rsum_congr; intro t
    have hcongr : rsum n (fun i => rsum n (fun j => x i * ((h.w t * h.V t i * h.V t j) * x j)))
        = rsum n (fun i => rsum n (fun j => x i * ((h.V t i * h.w t * h.V t j) * x j))) := by
      apply rsum_congr; intro i
      apply rsum_congr; intro j
      grind [Rat.mul_comm, Rat.mul_assoc]
    rw [hcongr]
    exact rsum_rank1 (h.w t) x (h.V t)
  rw [hA, h1, h2, h3, h4, h5, h6]

/-- A rational Gram certificate makes the matrix PSD over `Rat`. -/
theorem psd_of_gram {n r : Nat} {S : RMat n} (h : GramCert n r S) : PSD S := by
  refine ⟨?_, ?_⟩
  · intro i j
    rw [h.factor i j, h.factor j i]
    apply rsum_congr; intro t
    grind [Rat.mul_comm, Rat.mul_assoc]
  · intro x
    rw [qform_gram h x]
    apply rsum_nonneg; intro t
    exact Rat.mul_nonneg (h.w_nonneg t) (rat_sq_nonneg (rsum n (fun j => h.V t j * x j)))

/-- Frobenius inner product of two rational matrices:
`<A, X> = Σ_i Σ_j A i j * X i j`. -/
def innerMat {n : Nat} (A X : RMat n) : Rat :=
  rsum n (fun i => rsum n (fun j => A i j * X i j))

/-- Weighted sum of coefficient matrices `Σ_k y k * C k`. -/
def weightedMat {n L : Nat} (y : Fin L → Rat) (C : Fin L → RMat n) : RMat n :=
  fun i j => rsum L (fun k => y k * C k i j)

/-- Linearity of the Frobenius inner product in a weighted sum:
`<Σ_k y_k C_k, X> = Σ_k y_k <C_k, X>`. -/
theorem innerMat_weighted {n L : Nat} (y : Fin L → Rat)
    (C : Fin L → RMat n) (X : RMat n) :
    innerMat (weightedMat y C) X = rsum L (fun k => y k * innerMat (C k) X) := by
  have e1 : innerMat (weightedMat y C) X
      = rsum n (fun i => rsum n (fun j => rsum L (fun k => (y k * C k i j) * X i j))) := by
    unfold innerMat weightedMat
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    exact (rsum_mul_right (fun k => y k * C k i j) (X i j)).symm
  have e2 : rsum n (fun i => rsum n (fun j => rsum L (fun k => (y k * C k i j) * X i j)))
      = rsum n (fun i => rsum L (fun k => rsum n (fun j => (y k * C k i j) * X i j))) := by
    apply rsum_congr; intro i
    exact rsum_comm (n := n) (m := L) (fun j k => (y k * C k i j) * X i j)
  have e3 : rsum n (fun i => rsum L (fun k => rsum n (fun j => (y k * C k i j) * X i j)))
      = rsum L (fun k => rsum n (fun i => rsum n (fun j => (y k * C k i j) * X i j))) := by
    exact rsum_comm (n := n) (m := L)
      (fun i k => rsum n (fun j => (y k * C k i j) * X i j))
  have e4 : rsum L (fun k => rsum n (fun i => rsum n (fun j => (y k * C k i j) * X i j)))
      = rsum L (fun k => y k * innerMat (C k) X) := by
    apply rsum_congr; intro k
    have hcongr : rsum n (fun i => rsum n (fun j => (y k * C k i j) * X i j))
        = rsum n (fun i => rsum n (fun j => y k * (C k i j * X i j))) := by
      apply rsum_congr; intro i
      apply rsum_congr; intro j
      grind [Rat.mul_comm, Rat.mul_assoc]
    rw [hcongr]
    have h1 : rsum n (fun i => rsum n (fun j => y k * (C k i j * X i j)))
        = rsum n (fun i => y k * rsum n (fun j => C k i j * X i j)) := by
      apply rsum_congr; intro i
      exact rsum_mul_left (y k) (fun j => C k i j * X i j)
    rw [h1, rsum_mul_left (y k) (fun i => rsum n (fun j => C k i j * X i j))]
    rfl
  rw [e1, e2, e3, e4]

/-- Inner product of a Gram-factored matrix with a PSD matrix:
`<S, X> = Σ_t w_t * qform X (V t)`. -/
theorem inner_gram {n r : Nat} {S X : RMat n} (h : GramCert n r S) :
    innerMat S X = rsum r (fun t => h.w t * qform X (h.V t)) := by
  have e1 : innerMat S X
      = rsum n (fun i => rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * X i j))) := by
    unfold innerMat
    apply rsum_congr; intro i
    apply rsum_congr; intro j
    rw [h.factor i j]
    exact (rsum_mul_right (fun t => h.w t * h.V t i * h.V t j) (X i j)).symm
  have e2 : rsum n (fun i => rsum n (fun j => rsum r (fun t => (h.w t * h.V t i * h.V t j) * X i j)))
      = rsum n (fun i => rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))) := by
    apply rsum_congr; intro i
    exact rsum_comm (n := n) (m := r) (fun j t => (h.w t * h.V t i * h.V t j) * X i j)
  have e3 : rsum n (fun i => rsum r (fun t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j)))
      = rsum r (fun t => rsum n (fun i => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))) := by
    exact rsum_comm (n := n) (m := r)
      (fun i t => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))
  have e4 : rsum r (fun t => rsum n (fun i => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j)))
      = rsum r (fun t => h.w t * qform X (h.V t)) := by
    apply rsum_congr; intro t
    have q1 : qform X (h.V t)
        = rsum n (fun i => rsum n (fun j => h.V t i * (X i j * h.V t j))) := by
      unfold qform
      apply rsum_congr; intro i
      exact (rsum_mul_left (h.V t i) (fun j => X i j * h.V t j)).symm
    rw [q1]
    have hterm : rsum n (fun i => rsum n (fun j => (h.w t * h.V t i * h.V t j) * X i j))
        = rsum n (fun i => rsum n (fun j => h.w t * (h.V t i * (X i j * h.V t j)))) := by
      apply rsum_congr; intro i
      apply rsum_congr; intro j
      grind [Rat.mul_comm, Rat.mul_assoc]
    rw [hterm]
    have hpull : rsum n (fun i => rsum n (fun j => h.w t * (h.V t i * (X i j * h.V t j))))
        = rsum n (fun i => h.w t * rsum n (fun j => h.V t i * (X i j * h.V t j))) := by
      apply rsum_congr; intro i
      exact rsum_mul_left (h.w t) (fun j => h.V t i * (X i j * h.V t j))
    rw [hpull, rsum_mul_left (h.w t) (fun i => rsum n (fun j => h.V t i * (X i j * h.V t j)))]
  rw [e1, e2, e3, e4]

/-- `<S, X> ≥ 0` when `S` has a nonnegative Gram certificate and `X` is PSD. -/
theorem innerMat_nonneg_of_gram {n r : Nat} {S X : RMat n}
    (h : GramCert n r S) (hX : PSD X) : 0 ≤ innerMat S X := by
  rw [inner_gram h]
  apply rsum_nonneg; intro t
  exact Rat.mul_nonneg (h.w_nonneg t) (hX.2 (h.V t))

/-! ## Round 2: exact rational Farkas contradiction -/

/-- Weighted-sum identity underlying Farkas infeasibility:
`Σ_b <Σ_k y_k C_{b,k}, X_b> = Σ_k y_k Σ_b <C_{b,k}, X_b>`. -/
theorem farkas_sum_identity {n B L : Nat} (y : Fin L → Rat)
    (C : Fin B → Fin L → RMat n) (X : Fin B → RMat n) :
    rsum B (fun b => innerMat (weightedMat y (C b)) (X b))
      = rsum L (fun k => y k * rsum B (fun b => innerMat (C b k) (X b))) := by
  have e1 : rsum B (fun b => innerMat (weightedMat y (C b)) (X b))
      = rsum B (fun b => rsum L (fun k => y k * innerMat (C b k) (X b))) := by
    apply rsum_congr; intro b
    exact innerMat_weighted y (C b) (X b)
  rw [e1]
  rw [rsum_comm (n := B) (m := L) (fun b k => y k * innerMat (C b k) (X b))]
  apply rsum_congr; intro k
  exact rsum_mul_left (y k) (fun b => innerMat (C b k) (X b))

/-- **Rational Farkas contradiction.**

Let `C b k` be the coefficient matrices of `B` PSD blocks in `L` equations,
`F v k` the coefficients of `V` free variables, `rhs k` the right-hand side.
Suppose:

* `y` is a multiplier vector with nonnegative `y`-combination of blocks:
  for every block `b`, `S_b := Σ_k y_k C_{b,k}` has a rational Gram
  certificate `GramCert N (W b) S_b` (nonnegative weights, exact equality);
* stationarity: `Σ_k y_k F_{v,k} = 0` for every free variable `v`;
* feasibility: `(X, z)` satisfies
  `Σ_b <C_{b,k}, X_b> + Σ_v F_{v,k} z_v = rhs_k` for every equation `k`,
  with every block `X_b` PSD over `Rat`;
* negative objective: `Σ_k y_k rhs_k < 0`.

Then `(X, z)` cannot exist; we derive `False` (equivalently, the system is
infeasible over `Rat`). -/
theorem farkas_contradiction
    {B L V N : Nat}
    (C : Fin B → Fin L → RMat N)
    (F : Fin V → Fin L → Rat)
    (rhs : Fin L → Rat)
    (y : Fin L → Rat)
    (z : Fin V → Rat)
    (X : Fin B → RMat N)
    (hX : ∀ b, PSD (X b))
    (W : Fin B → Nat)
    (gram : ∀ b, GramCert N (W b) (weightedMat y (C b)))
    (hstat : ∀ v, rsum L (fun k => y k * F v k) = 0)
    (hfeas : ∀ k, rsum B (fun b => innerMat (C b k) (X b)) + rsum V (fun v => F v k * z v) = rhs k)
    (hneg : rsum L (fun k => y k * rhs k) < 0) : False := by
  let A : Fin L → Rat := fun k => rsum B (fun b => innerMat (C b k) (X b))
  let Z : Fin L → Rat := fun k => rsum V (fun v => F v k * z v)
  have hT0 : 0 ≤ rsum B (fun b => innerMat (weightedMat y (C b)) (X b)) := by
    apply rsum_nonneg; intro b
    exact innerMat_nonneg_of_gram (gram b) (hX b)
  have hT : rsum B (fun b => innerMat (weightedMat y (C b)) (X b))
      = rsum L (fun k => y k * A k) := by
    rw [farkas_sum_identity y C X]
  have hAZ : rsum L (fun k => y k * A k) + rsum L (fun k => y k * Z k)
      = rsum L (fun k => y k * rhs k) := by
    rw [← rsum_add]
    apply rsum_congr; intro k
    have hk : A k + Z k = rhs k := hfeas k
    rw [← hk, Rat.mul_add]
  have hZ0 : rsum L (fun k => y k * Z k) = 0 := by
    have ez1 : rsum L (fun k => y k * Z k)
        = rsum L (fun k => rsum V (fun v => y k * (F v k * z v))) := by
      apply rsum_congr; intro k
      unfold Z
      exact (rsum_mul_left (y k) (fun v => F v k * z v)).symm
    rw [ez1]
    rw [rsum_comm (n := L) (m := V) (fun k v => y k * (F v k * z v))]
    have e2 : ∀ v, rsum L (fun k => y k * (F v k * z v)) = 0 := by
      intro v
      have ec : rsum L (fun k => y k * (F v k * z v))
          = rsum L (fun k => (y k * F v k) * z v) := by
        apply rsum_congr; intro k
        grind [Rat.mul_comm, Rat.mul_assoc]
      rw [ec, rsum_mul_right (fun k => y k * F v k) (z v), hstat v, Rat.zero_mul]
    have e3 : rsum V (fun v => rsum L (fun k => y k * (F v k * z v)))
        = rsum V (fun _ => (0 : Rat)) := by
      apply rsum_congr; intro v
      exact e2 v
    rw [e3, rsum_zero]
  have hnonneg : 0 ≤ rsum L (fun k => y k * rhs k) := by
    have hEq : rsum L (fun k => y k * rhs k)
        = rsum B (fun b => innerMat (weightedMat y (C b)) (X b)) := by
      rw [hT, ← hAZ, hZ0, Rat.add_zero]
    rw [hEq]
    exact hT0
  exact (Rat.not_le.mpr hneg) hnonneg

/-- Contrapositive packaging: a rational Farkas certificate rules out every
feasible rational primal point `(X, z)`. -/
theorem farkas_infeasible
    {B L V N : Nat}
    (C : Fin B → Fin L → RMat N)
    (F : Fin V → Fin L → Rat)
    (rhs : Fin L → Rat)
    (y : Fin L → Rat)
    (W : Fin B → Nat)
    (gram : ∀ b, GramCert N (W b) (weightedMat y (C b)))
    (hstat : ∀ v, rsum L (fun k => y k * F v k) = 0)
    (hneg : rsum L (fun k => y k * rhs k) < 0) :
    ¬ ∃ (X : Fin B → RMat N) (z : Fin V → Rat),
        (∀ b, PSD (X b)) ∧
        (∀ k, rsum B (fun b => innerMat (C b k) (X b)) + rsum V (fun v => F v k * z v) = rhs k) := by
  intro h
  obtain ⟨X, z, hX, hfeas⟩ := h
  exact farkas_contradiction C F rhs y z X hX W gram hstat hfeas hneg

/-! ## Small concrete finite sums and `Fin` case splits -/

theorem rsum0 (f : Fin 0 → Rat) : rsum 0 f = 0 := by
  unfold rsum lsum
  rw [show List.finRange 0 = ([] : List (Fin 0)) from by decide]
  rfl

theorem rsum1 (f : Fin 1 → Rat) : rsum 1 f = f 0 := by
  unfold rsum lsum
  rw [show List.finRange 1 = [0] from by decide]
  simp [List.map, List.sum, Rat.add_zero]

theorem fin1_cases (i : Fin 1) : i = 0 := by
  revert i
  decide

/-! ## Concrete certified rational Farkas instance

Manifest: fixtures/accepted_farkas_factors_wv.json
Manifest SHA-256: 37aa941ee427cd098b14445e0a204a0860373e23cf0eee43bb836cf47ebb1cae
System SHA-256: efc3e58b102f25240c4b9c0c6d385f4184c3caa45581db359c5f4fdf722e7db1
Blocks SHA-256: 429c2e9ea8db4a84b8d6ac536debf71a780316179dc66917c2eb67edff2e10b3
Equations SHA-256: 804c83f47c260302dd897cd5cb18fd70c2706158786dfc38992db63847acbc28
Dual objective y.rhs = -1 (margin 1)
Blocks: 2, equations: 2, free variables: 1, padded size: 2, Gram rank: 2
Factor source(s): supplied, supplied
-/

namespace Pod5Cert

def bindClaimId : String := "w19-fixture-farkas-factors-wv"
def bindManifestSha256 : String := "37aa941ee427cd098b14445e0a204a0860373e23cf0eee43bb836cf47ebb1cae"
def bindSystemSha256 : String := "efc3e58b102f25240c4b9c0c6d385f4184c3caa45581db359c5f4fdf722e7db1"
def bindBlocksSha256 : String := "429c2e9ea8db4a84b8d6ac536debf71a780316179dc66917c2eb67edff2e10b3"
def bindEquationsSha256 : String := "804c83f47c260302dd897cd5cb18fd70c2706158786dfc38992db63847acbc28"

def CVal (b : Nat) (k : Nat) (i : Nat) (j : Nat) : Rat :=
  (if b = 0 ∧ k = 0 ∧ i = 0 ∧ j = 0 then (mkRat (1) 1) else (if b = 0 ∧ k = 0 ∧ i = 1 ∧ j = 1 then (mkRat (1) 1) else (if b = 0 ∧ k = 1 ∧ i = 1 ∧ j = 1 then (mkRat (1) 1) else (if b = 1 ∧ k = 0 ∧ i = 0 ∧ j = 0 then (mkRat (1) 1) else 0))))

def FVal (v : Nat) (k : Nat) : Rat :=
  (if v = 0 ∧ k = 1 then (mkRat (1) 1) else 0)

def rhsVal (k : Nat) : Rat :=
  (if k = 0 then (mkRat (-1) 1) else 0)

def yVal (k : Nat) : Rat :=
  (if k = 0 then (mkRat (1) 1) else 0)

def wVal (b : Nat) (t : Nat) : Rat :=
  (if b = 0 ∧ t = 0 then (mkRat (1) 1) else (if b = 0 ∧ t = 1 then (mkRat (1) 1) else (if b = 1 ∧ t = 0 then (mkRat (1) 1) else 0)))

def vVal (b : Nat) (t : Nat) (i : Nat) : Rat :=
  (if b = 0 ∧ t = 0 ∧ i = 0 then (mkRat (1) 1) else (if b = 0 ∧ t = 1 ∧ i = 1 then (mkRat (1) 1) else (if b = 1 ∧ t = 0 ∧ i = 0 then (mkRat (1) 1) else 0)))

def C (b : Fin 2) (k : Fin 2) : RMat 2 := fun i j => CVal b.val k.val i.val j.val
def F (v : Fin 1) (k : Fin 2) : Rat := FVal v.val k.val
def rhs (k : Fin 2) : Rat := rhsVal k.val
def y (k : Fin 2) : Rat := yVal k.val
def wT (b : Fin 2) (t : Fin 2) : Rat := wVal b.val t.val
def VT (b : Fin 2) (t : Fin 2) : Fin 2 → Rat := fun i => vVal b.val t.val i.val

theorem binding_hashes_match :
    bindManifestSha256 = "37aa941ee427cd098b14445e0a204a0860373e23cf0eee43bb836cf47ebb1cae" ∧
    bindSystemSha256 = "efc3e58b102f25240c4b9c0c6d385f4184c3caa45581db359c5f4fdf722e7db1" ∧
    bindBlocksSha256 = "429c2e9ea8db4a84b8d6ac536debf71a780316179dc66917c2eb67edff2e10b3" ∧
    bindEquationsSha256 = "804c83f47c260302dd897cd5cb18fd70c2706158786dfc38992db63847acbc28" := by
  decide

theorem certFin1_cases (i : Fin 1) : i = 0 := by
  revert i
  decide


theorem certFin2_cases (i : Fin 2) : i = 0 ∨ i = 1 := by
  revert i
  decide


theorem gram_w_nonneg_all : ∀ (b : Fin 2) (t : Fin 2), 0 ≤ wT b t := by
  intro b t
  rcases certFin2_cases b with rfl | rfl <;> rcases certFin2_cases t with rfl | rfl <;>
    (simp only [wT, wVal]; decide)

theorem gram_factor_all : ∀ (b : Fin 2) (i j : Fin 2),
    (weightedMat y (C b)) i j = rsum 2 (fun t => wT b t * VT b t i * VT b t j) := by
  intro b i j
  rcases certFin2_cases b with rfl | rfl <;> rcases certFin2_cases i with rfl | rfl <;> rcases certFin2_cases j with rfl | rfl <;>
    (simp only [weightedMat, y, C, wT, VT, yVal, CVal, wVal, vVal, F, FVal, rhs, rhsVal, rsum2, rsum1, rsum3, rsum0]
     simp only [Rat.mul_def', Rat.add_def']
     decide)

theorem stationarity_all : ∀ v : Fin 1, rsum 2 (fun k => y k * F v k) = 0 := by
  intro v
  rcases certFin1_cases v with rfl <;>
    (simp only [weightedMat, y, C, wT, VT, yVal, CVal, wVal, vVal, F, FVal, rhs, rhsVal, rsum2, rsum1, rsum3, rsum0]
     simp only [Rat.mul_def', Rat.add_def']
     decide)

theorem objective_negative : rsum 2 (fun k => y k * rhs k) < 0 := by
  simp only [weightedMat, y, C, wT, VT, yVal, CVal, wVal, vVal, F, FVal, rhs, rhsVal, rsum2, rsum1, rsum3, rsum0]
  simp only [Rat.mul_def', Rat.add_def']
  decide

def gramCert (b : Fin 2) : GramCert 2 2 (weightedMat y (C b)) where
  w := wT b
  V := VT b
  w_nonneg := gram_w_nonneg_all b
  factor := gram_factor_all b

theorem blockPSD (b : Fin 2) : PSD (weightedMat y (C b)) := psd_of_gram (gramCert b)

theorem manifest_infeasible :
    ¬ ∃ (X : Fin 2 → RMat 2) (z : Fin 1 → Rat),
        (∀ b, PSD (X b)) ∧
        (∀ k : Fin 2, rsum 2 (fun b => innerMat (C b k) (X b)) + rsum 1 (fun v => F v k * z v) = rhs k) := by
  apply farkas_infeasible C F rhs y (fun _ : Fin 2 => 2) (fun b => gramCert b)
  · exact stationarity_all
  · exact objective_negative

end Pod5Cert

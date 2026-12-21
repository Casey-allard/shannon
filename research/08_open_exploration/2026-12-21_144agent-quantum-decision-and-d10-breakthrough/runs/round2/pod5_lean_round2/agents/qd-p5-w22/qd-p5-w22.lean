import Init
import Init.Omega

/-
  Pod 5 · worker qd-p5-w22 · exact rational Schur-complement and PSD library.

  Standalone Lean 4.32.2 module using only core Init and Init.Omega.
  It defines finite rational vectors and matrices as functions on `Fin`,
  finite sums via `List.finRange`, block matrices, Schur complements,
  LDL factorizations, and exact 2x2 quadratic-form criteria.  All field
  algebra is carried out over `Rat`, with kernel-checked equalities and
  inequalities.  No floating point values and no oracle evaluations are used.
-/

/-
  Pod 5 · worker qd-p5-w22 · Round 2: rational-Farkas / Schur-PSD bridge.

  Standalone Lean 4.32.2 module (Init + Init.Omega only).  It carries the
  Round-1 exact rational matrix/Schur/LDL library and adds a kernel-checked
  multi-block Farkas infeasibility theorem from exact rational rank-one
  factorizations, plus a concrete 2-block/3-equation/2-free-variable fixture.
-/

namespace Pod5

theorem list_sum_map_zero {α : Type} (l : List α) :
    (l.map (fun _ => (0 : Rat))).sum = 0 := by
  induction l with
  | nil => grind
  | cons a t ih => simp only [List.map_cons, List.sum_cons, ih]; grind

theorem list_sum_map_add {α : Type} (l : List α) (f g : α → Rat) :
    (l.map (fun x => f x + g x)).sum = (l.map f).sum + (l.map g).sum := by
  induction l with
  | nil => grind
  | cons a t ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      grind

theorem list_sum_map_sub {α : Type} (l : List α) (f g : α → Rat) :
    (l.map (fun x => f x - g x)).sum = (l.map f).sum - (l.map g).sum := by
  induction l with
  | nil => grind
  | cons a t ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      grind

theorem list_sum_map_neg {α : Type} (l : List α) (f : α → Rat) :
    (l.map (fun x => - f x)).sum = - (l.map f).sum := by
  induction l with
  | nil => grind
  | cons a t ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      grind

theorem list_sum_map_mul_left {α : Type} (a : Rat) (l : List α) (f : α → Rat) :
    (l.map (fun x => a * f x)).sum = a * (l.map f).sum := by
  induction l with
  | nil => grind
  | cons x t ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      grind

theorem list_sum_map_mul_right {α : Type} (a : Rat) (l : List α) (f : α → Rat) :
    (l.map (fun x => f x * a)).sum = (l.map f).sum * a := by
  induction l with
  | nil => grind
  | cons x t ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      grind

theorem list_sum_map_sum_comm {α β : Type} (l₁ : List α) (l₂ : List β) (g : α → β → Rat) :
    (l₁.map (fun a => (l₂.map (fun b => g a b)).sum)).sum =
      (l₂.map (fun b => (l₁.map (fun a => g a b)).sum)).sum := by
  induction l₁ with
  | nil =>
      simp only [List.map_nil, List.sum_nil]
      symm
      exact list_sum_map_zero l₂
  | cons a t ih =>
      simp only [List.map_cons, List.sum_cons]
      rw [ih]
      rw [← list_sum_map_add]

abbrev RVec (n : Nat) := Fin n → Rat
abbrev RMat (n m : Nat) := Fin n → Fin m → Rat

def fsum {n : Nat} (f : Fin n → Rat) : Rat :=
  ((List.finRange n).map f).sum

theorem finRange_map_eq_ofFn {α : Type} {n : Nat} (f : Fin n → α) :
    (List.finRange n).map f = List.ofFn f := by
  simp only [List.finRange, List.map_ofFn]
  rfl

theorem fsum_congr {n : Nat} {f g : Fin n → Rat} (h : ∀ i, f i = g i) : fsum f = fsum g := by
  unfold fsum
  have hf : f = g := funext h
  rw [hf]

theorem fsum_zero (n : Nat) : fsum (n := n) (fun _ => 0) = 0 := by
  unfold fsum
  exact list_sum_map_zero _

theorem fsum_add {n : Nat} (f g : Fin n → Rat) :
    fsum (fun i => f i + g i) = fsum f + fsum g := by
  unfold fsum
  exact list_sum_map_add _ f g

theorem fsum_sub {n : Nat} (f g : Fin n → Rat) :
    fsum (fun i => f i - g i) = fsum f - fsum g := by
  unfold fsum
  exact list_sum_map_sub _ f g

theorem fsum_neg {n : Nat} (f : Fin n → Rat) :
    fsum (fun i => -f i) = - fsum f := by
  unfold fsum
  exact list_sum_map_neg _ f

theorem fsum_mul_left {n : Nat} (a : Rat) (f : Fin n → Rat) :
    fsum (fun i => a * f i) = a * fsum f := by
  unfold fsum
  exact list_sum_map_mul_left a _ f

theorem fsum_mul_right {n : Nat} (a : Rat) (f : Fin n → Rat) :
    fsum (fun i => f i * a) = fsum f * a := by
  unfold fsum
  exact list_sum_map_mul_right a _ f

theorem fsum_comm {n m : Nat} (g : Fin n → Fin m → Rat) :
    fsum (fun i => fsum (fun j => g i j)) = fsum (fun j => fsum (fun i => g i j)) := by
  unfold fsum
  exact list_sum_map_sum_comm _ _ g

theorem fsum_succ {n : Nat} (f : Fin (n+1) → Rat) :
    fsum f = f 0 + fsum (fun i : Fin n => f i.succ) := by
  unfold fsum
  rw [List.finRange_succ]
  simp only [List.map_cons, List.map_map, List.sum_cons]
  rfl

theorem fsum_ite_eq {n : Nat} (a : Fin n) (w : Rat) :
    fsum (fun j : Fin n => if j = a then w else 0) = w := by
  induction n with
  | zero => exact Fin.elim0 a
  | succ k ih =>
      rw [fsum_succ]
      by_cases ha : a = 0
      · subst ha
        have hz : fsum (fun i : Fin k => if (i.succ : Fin (k+1)) = 0 then w else 0) = 0 := by
          apply Eq.trans (fsum_congr (g := fun _ => (0 : Rat)) ?_)
          · exact fsum_zero k
          · intro i
            rw [if_neg (Fin.succ_ne_zero i)]
        rw [if_pos rfl, hz]
        grind
      · cases a using Fin.cases with
        | zero => exact absurd rfl ha
        | succ j =>
            have h1 : (0 : Fin (k+1)) ≠ (j.succ : Fin (k+1)) := by
              intro h
              exact Fin.succ_ne_zero j h.symm
            rw [if_neg h1]
            have hcong : (fun i : Fin k => if (i.succ : Fin (k+1)) = j.succ then w else 0) =
                (fun i : Fin k => if i = j then w else 0) := by
              funext i
              simp [Fin.succ_inj]
            rw [hcong, ih j]
            grind

end Pod5

namespace Pod5

def vadd {n : Nat} (x y : RVec n) : RVec n := fun i => x i + y i
def vsub {n : Nat} (x y : RVec n) : RVec n := fun i => x i - y i
def vneg {n : Nat} (x : RVec n) : RVec n := fun i => - x i
def vzero (n : Nat) : RVec n := fun _ => 0

def madd {n m : Nat} (A B : RMat n m) : RMat n m := fun i j => A i j + B i j
def msub {n m : Nat} (A B : RMat n m) : RMat n m := fun i j => A i j - B i j
def mneg {n m : Nat} (A : RMat n m) : RMat n m := fun i j => - A i j

def dot {n : Nat} (x y : RVec n) : Rat :=
  fsum (fun i => x i * y i)

def matVec {n m : Nat} (A : RMat n m) (x : RVec m) : RVec n :=
  fun i => fsum (fun j => A i j * x j)

def matMul {n k m : Nat} (A : RMat n k) (B : RMat k m) : RMat n m :=
  fun i j => fsum (fun t => A i t * B t j)

def transpose {n m : Nat} (A : RMat n m) : RMat m n :=
  fun j i => A i j

def ident (n : Nat) : RMat n n :=
  fun i j => if i = j then 1 else 0

def diag {n : Nat} (d : Fin n → Rat) : RMat n n :=
  fun i j => if i = j then d i else 0

def quad {n : Nat} (A : RMat n n) (x : RVec n) : Rat :=
  dot x (matVec A x)

theorem fsum_single {n : Nat} (a : Fin n) (w : Rat) :
    fsum (fun j : Fin n => if j = a then w else 0) = w :=
  fsum_ite_eq a w

theorem fsum_single' {n : Nat} (a : Fin n) (w : Rat) :
    fsum (fun j : Fin n => if a = j then w else 0) = w := by
  apply Eq.trans (fsum_congr (g := fun j : Fin n => if j = a then w else 0) ?_) (fsum_ite_eq a w)
  intro j
  by_cases h : j = a
  · subst h; simp
  · have h' : ¬ a = j := fun e => h e.symm
    simp [h, h']

theorem dot_comm {n : Nat} (x y : RVec n) : dot x y = dot y x := by
  unfold dot
  apply fsum_congr
  intro i
  exact Rat.mul_comm (x i) (y i)

theorem dot_add_left {n : Nat} (x₁ x₂ y : RVec n) :
    dot (vadd x₁ x₂) y = dot x₁ y + dot x₂ y := by
  unfold dot vadd
  rw [← fsum_add]
  apply fsum_congr
  intro i
  grind

theorem dot_add_right {n : Nat} (x y₁ y₂ : RVec n) :
    dot x (vadd y₁ y₂) = dot x y₁ + dot x y₂ := by
  rw [dot_comm, dot_add_left, dot_comm x y₁, dot_comm x y₂]

theorem dot_sub_left {n : Nat} (x₁ x₂ y : RVec n) :
    dot (vsub x₁ x₂) y = dot x₁ y - dot x₂ y := by
  unfold dot vsub
  rw [← fsum_sub]
  apply fsum_congr
  intro i
  grind

theorem dot_sub_right {n : Nat} (x y₁ y₂ : RVec n) :
    dot x (vsub y₁ y₂) = dot x y₁ - dot x y₂ := by
  rw [dot_comm, dot_sub_left, dot_comm y₁ x, dot_comm y₂ x]

theorem dot_neg_left {n : Nat} (x y : RVec n) :
    dot (vneg x) y = - dot x y := by
  unfold dot vneg
  rw [← fsum_neg]
  apply fsum_congr
  intro i
  grind

theorem dot_neg_right {n : Nat} (x y : RVec n) :
    dot x (vneg y) = - dot x y := by
  rw [dot_comm, dot_neg_left, dot_comm y x]

theorem dot_zero_left {n : Nat} (y : RVec n) : dot (vzero n) y = 0 := by
  apply Eq.trans (fsum_congr (g := fun _ : Fin n => (0 : Rat)) ?_) (fsum_zero n)
  intro i
  unfold vzero
  grind

theorem dot_zero_right {n : Nat} (x : RVec n) : dot x (vzero n) = 0 := by
  rw [dot_comm, dot_zero_left]

theorem matVec_zero {n m : Nat} (A : RMat n m) : matVec A (vzero m) = vzero n := by
  unfold matVec vzero
  funext i
  apply Eq.trans (fsum_congr (g := fun _ : Fin m => (0 : Rat)) ?_) (fsum_zero m)
  intro j
  grind

theorem matVec_add {n m : Nat} (A : RMat n m) (x y : RVec m) :
    matVec A (vadd x y) = vadd (matVec A x) (matVec A y) := by
  unfold matVec vadd
  funext i
  rw [← fsum_add]
  apply fsum_congr
  intro j
  grind

theorem matVec_sub {n m : Nat} (A : RMat n m) (x y : RVec m) :
    matVec A (vsub x y) = vsub (matVec A x) (matVec A y) := by
  unfold matVec vsub
  funext i
  rw [← fsum_sub]
  apply fsum_congr
  intro j
  grind

theorem matVec_neg {n m : Nat} (A : RMat n m) (x : RVec m) :
    matVec A (vneg x) = vneg (matVec A x) := by
  unfold matVec vneg
  funext i
  rw [← fsum_neg]
  apply fsum_congr
  intro j
  grind

theorem matVec_add_mat {n m : Nat} (A B : RMat n m) (x : RVec m) :
    matVec (madd A B) x = vadd (matVec A x) (matVec B x) := by
  unfold matVec madd vadd
  funext i
  rw [← fsum_add]
  apply fsum_congr
  intro j
  grind

theorem matVec_sub_mat {n m : Nat} (A B : RMat n m) (x : RVec m) :
    matVec (msub A B) x = vsub (matVec A x) (matVec B x) := by
  unfold matVec msub vsub
  funext i
  rw [← fsum_sub]
  apply fsum_congr
  intro j
  grind

theorem fsum_add_cases {n m : Nat} (f : Fin (n + m) → Rat) :
    fsum f = fsum (fun i : Fin n => f (Fin.castAdd m i)) +
      fsum (fun j : Fin m => f (Fin.natAdd n j)) := by
  unfold fsum
  rw [finRange_map_eq_ofFn f, List.ofFn_add, List.sum_append]
  congr 1 <;> simp only [List.finRange, List.map_ofFn] <;> rfl

theorem matVec_mul {n k m : Nat} (A : RMat n k) (B : RMat k m) (x : RVec m) :
    matVec (matMul A B) x = matVec A (matVec B x) := by
  unfold matVec matMul
  funext i
  apply Eq.trans (b := fsum (fun j : Fin m => fsum (fun t : Fin k => (A i t * B t j) * x j)))
  · apply fsum_congr
    intro j
    exact (fsum_mul_right (x j) (fun t : Fin k => A i t * B t j)).symm
  apply Eq.trans (b := fsum (fun t : Fin k => fsum (fun j : Fin m => (A i t * B t j) * x j)))
  · exact fsum_comm (fun j t => (A i t * B t j) * x j)
  apply Eq.trans (b := fsum (fun t : Fin k => fsum (fun j : Fin m => A i t * (B t j * x j))))
  · apply fsum_congr
    intro t
    apply fsum_congr
    intro j
    grind
  apply fsum_congr
  intro t
  exact fsum_mul_left (A i t) (fun j : Fin m => B t j * x j)

theorem transpose_transpose {n m : Nat} (A : RMat n m) :
    transpose (transpose A) = A := rfl

theorem transpose_mul {n k m : Nat} (A : RMat n k) (B : RMat k m) :
    transpose (matMul A B) = matMul (transpose B) (transpose A) := by
  unfold transpose matMul
  funext i j
  apply fsum_congr
  intro t
  grind

theorem matMul_assoc {n k l m : Nat} (A : RMat n k) (B : RMat k l) (C : RMat l m) :
    matMul (matMul A B) C = matMul A (matMul B C) := by
  unfold matMul
  funext i j
  apply Eq.trans (b := fsum (fun t : Fin l => fsum (fun s : Fin k => (A i s * B s t) * C t j)))
  · apply fsum_congr
    intro t
    exact (fsum_mul_right (C t j) (fun s : Fin k => A i s * B s t)).symm
  apply Eq.trans (b := fsum (fun s : Fin k => fsum (fun t : Fin l => (A i s * B s t) * C t j)))
  · exact fsum_comm (fun t s => (A i s * B s t) * C t j)
  apply Eq.trans (b := fsum (fun s : Fin k => fsum (fun t : Fin l => A i s * (B s t * C t j))))
  · apply fsum_congr
    intro s
    apply fsum_congr
    intro t
    grind
  apply fsum_congr
  intro s
  exact fsum_mul_left (A i s) (fun t : Fin l => B s t * C t j)

theorem matMul_ident_right {n m : Nat} (A : RMat n m) :
    matMul A (ident m) = A := by
  unfold matMul ident
  funext i j
  apply Eq.trans (b := fsum (fun t : Fin m => if t = j then A i j else 0))
  · apply fsum_congr
    intro t
    by_cases h : t = j
    · subst h; simp
    · simp [h]
  · exact fsum_ite_eq j (A i j)

theorem matMul_ident_left {n m : Nat} (A : RMat n m) :
    matMul (ident n) A = A := by
  unfold matMul ident
  funext i j
  apply Eq.trans (b := fsum (fun t : Fin n => if t = i then A i j else 0))
  · apply fsum_congr
    intro t
    by_cases h : t = i
    · subst h; simp
    · have h' : i ≠ t := fun e => h e.symm
      simp [h, h']
  · exact fsum_ite_eq i (A i j)

theorem transpose_ident (n : Nat) : transpose (ident n) = ident n := by
  unfold transpose ident
  funext i j
  by_cases h : i = j
  · subst h; simp
  · have h' : j ≠ i := fun e => h e.symm
    simp [h, h']

theorem matVec_ident {n : Nat} (x : RVec n) : matVec (ident n) x = x := by
  unfold matVec ident
  funext i
  apply Eq.trans (b := fsum (fun j : Fin n => if i = j then x i else 0))
  · apply fsum_congr
    intro j
    by_cases h : i = j
    · subst h; simp
    · simp [h]
  · exact fsum_single' i (x i)

theorem transpose_diag {n : Nat} (d : Fin n → Rat) :
    transpose (diag d) = diag d := by
  unfold transpose diag
  funext i j
  by_cases h : i = j
  · subst h; simp
  · have h' : j ≠ i := fun e => h e.symm
    simp [h, h']

theorem matVec_diag {n : Nat} (d : Fin n → Rat) (x : RVec n) :
    matVec (diag d) x = fun i => d i * x i := by
  unfold matVec diag
  funext i
  apply Eq.trans (b := fsum (fun j : Fin n => if j = i then d i * x i else 0))
  · apply fsum_congr
    intro j
    by_cases h : i = j
    · subst h; simp
    · have h' : j ≠ i := fun e => h e.symm
      simp [h, h']
  · exact fsum_ite_eq i (d i * x i)

theorem diag_mul_diag {n : Nat} (d e : Fin n → Rat) :
    matMul (diag d) (diag e) = diag (fun i => d i * e i) := by
  unfold matMul diag
  funext i j
  by_cases hij : i = j
  · subst i
    apply Eq.trans (b := fsum (fun t : Fin n => if t = j then d j * e j else 0))
    · apply fsum_congr
      intro t
      by_cases h : t = j
      · subst h; simp
      · have h1 : j ≠ t := fun e => h e.symm
        simp [h, h1]
    · simpa using fsum_ite_eq j (d j * e j)
  · apply Eq.trans (b := (0 : Rat))
    · apply Eq.trans (b := fsum (fun _ : Fin n => (0 : Rat)))
      · apply fsum_congr
        intro t
        by_cases hti : i = t
        · subst hti
          simp [hij]
        · have h : ¬ i = t := hti
          simp [h]
      · exact fsum_zero n
    · simp [hij]

theorem diag_mul_inv {n : Nat} (d : Fin n → Rat) (hd : ∀ i, d i ≠ 0) :
    matMul (diag d) (diag (fun i => (d i)⁻¹)) = ident n := by
  rw [diag_mul_diag]
  unfold diag ident
  funext i j
  by_cases h : i = j
  · subst h
    simp [Rat.mul_inv_cancel (d i) (hd i)]
  · simp [h]

theorem dot_adjoint {n m : Nat} (M : RMat n m) (u : RVec m) (v : RVec n) :
    dot (matVec M u) v = dot u (matVec (transpose M) v) := by
  unfold dot matVec transpose
  apply Eq.trans
    (b := fsum (fun i : Fin n => fsum (fun j : Fin m => (M i j * u j) * v i)))
  · apply fsum_congr
    intro i
    exact (fsum_mul_right (v i) (fun j : Fin m => M i j * u j)).symm
  apply Eq.trans
    (b := fsum (fun j : Fin m => fsum (fun i : Fin n => (M i j * u j) * v i)))
  · exact fsum_comm (fun i j => (M i j * u j) * v i)
  apply Eq.trans
    (b := fsum (fun j : Fin m => u j * fsum (fun i : Fin n => M i j * v i)))
  · apply fsum_congr
    intro j
    apply Eq.trans
      (b := fsum (fun i : Fin n => u j * (M i j * v i)))
    · apply fsum_congr
      intro i
      grind
    · exact fsum_mul_left (u j) (fun i : Fin n => M i j * v i)
  rfl

theorem dot_matVec_symm {n : Nat} (A : RMat n n) (hA : transpose A = A)
    (x z : RVec n) :
    dot z (matVec A x) = dot x (matVec A z) := by
  rw [dot_comm z (matVec A x), dot_adjoint A x z, hA, dot_comm]

theorem quad_expand {n : Nat} (A : RMat n n) (x : RVec n) :
    quad A x = fsum (fun i : Fin n => fsum (fun j : Fin n => x i * (A i j * x j))) := by
  unfold quad dot matVec
  apply fsum_congr
  intro i
  exact (fsum_mul_left (x i) (fun j : Fin n => A i j * x j)).symm

theorem quad_add {n : Nat} (A : RMat n n) (x z : RVec n) :
    quad A (vadd x z) =
      quad A x + quad A z + dot x (matVec A z) + dot z (matVec A x) := by
  unfold quad
  rw [matVec_add, dot_add_left, dot_add_right, dot_add_right]
  grind

theorem quad_matVec_congruence {n m : Nat} (A : RMat n n) (M : RMat n m)
    (u : RVec m) :
    quad A (matVec M u) =
      quad (matMul (matMul (transpose M) A) M) u := by
  have h1 : matVec (transpose M) (matVec A (matVec M u)) =
      matVec (matMul (matMul (transpose M) A) M) u := by
    rw [← matVec_mul (transpose M) A (matVec M u)]
    rw [← matVec_mul (matMul (transpose M) A) M u]
  unfold quad
  rw [dot_adjoint M u (matVec A (matVec M u)), h1]

theorem quad_compress {n : Nat} (A Ainv : RMat n n)
    (hInv : matMul A Ainv = ident n) (u : RVec n) :
    quad A (matVec Ainv u) = quad Ainv u := by
  unfold quad
  rw [← matVec_mul A Ainv u, hInv, matVec_ident]
  exact (dot_comm u (matVec Ainv u)).symm

theorem quad_sub_mat {n : Nat} (M N : RMat n n) (y : RVec n) :
    quad (msub M N) y = quad M y - quad N y := by
  unfold quad
  rw [matVec_sub_mat, dot_sub_right]

theorem quad_add_mat {n : Nat} (M N : RMat n n) (y : RVec n) :
    quad (madd M N) y = quad M y + quad N y := by
  unfold quad
  rw [matVec_add_mat, dot_add_right]

def blockVec {n m : Nat} (x : RVec n) (y : RVec m) : RVec (n + m) :=
  fun i => Fin.addCases (motive := fun _ => Rat) (fun i' => x i') (fun j' => y j') i

def blockMat {n m : Nat} (A : RMat n n) (B : RMat n m) (D : RMat m m) :
    RMat (n + m) (n + m) :=
  fun i j =>
    Fin.addCases (motive := fun _ => Rat)
      (fun i' : Fin n =>
        Fin.addCases (motive := fun _ => Rat)
          (fun j' : Fin n => A i' j')
          (fun j' : Fin m => B i' j') j)
      (fun i' : Fin m =>
        Fin.addCases (motive := fun _ => Rat)
          (fun j' : Fin n => B j' i')
          (fun j' : Fin m => D i' j') j) i

@[simp] theorem blockVec_left {n m : Nat} (x : RVec n) (y : RVec m) (i : Fin n) :
    blockVec x y (Fin.castAdd m i) = x i := by
  unfold blockVec
  simp

@[simp] theorem blockVec_right {n m : Nat} (x : RVec n) (y : RVec m) (j : Fin m) :
    blockVec x y (Fin.natAdd n j) = y j := by
  unfold blockVec
  simp

@[simp] theorem blockMat_LL {n m : Nat} (A : RMat n n) (B : RMat n m) (D : RMat m m)
    (i j : Fin n) :
    blockMat A B D (Fin.castAdd m i) (Fin.castAdd m j) = A i j := by
  unfold blockMat
  simp

@[simp] theorem blockMat_LR {n m : Nat} (A : RMat n n) (B : RMat n m) (D : RMat m m)
    (i : Fin n) (j : Fin m) :
    blockMat A B D (Fin.castAdd m i) (Fin.natAdd n j) = B i j := by
  unfold blockMat
  simp

@[simp] theorem blockMat_RL {n m : Nat} (A : RMat n n) (B : RMat n m) (D : RMat m m)
    (i : Fin m) (j : Fin n) :
    blockMat A B D (Fin.natAdd n i) (Fin.castAdd m j) = B j i := by
  unfold blockMat
  simp

@[simp] theorem blockMat_RR {n m : Nat} (A : RMat n n) (B : RMat n m) (D : RMat m m)
    (i j : Fin m) :
    blockMat A B D (Fin.natAdd n i) (Fin.natAdd n j) = D i j := by
  unfold blockMat
  simp

theorem quad_block_expand {n m : Nat} (A : RMat n n) (B : RMat n m) (D : RMat m m)
    (x : RVec n) (y : RVec m) :
    quad (blockMat A B D) (blockVec x y) =
      quad A x + dot x (matVec B y) +
        dot y (matVec (transpose B) x) + quad D y := by
  apply Eq.trans
    (b := fsum (fun i : Fin (n + m) =>
      fsum (fun j : Fin (n + m) =>
        blockVec x y i * (blockMat A B D i j * blockVec x y j))))
  · exact quad_expand (blockMat A B D) (blockVec x y)
  have hLeft : fsum (fun i : Fin n =>
      fsum (fun j : Fin (n + m) =>
        blockVec x y (Fin.castAdd m i) *
          (blockMat A B D (Fin.castAdd m i) j * blockVec x y j))) =
      quad A x + dot x (matVec B y) := by
    apply Eq.trans
      (b := fsum (fun i : Fin n =>
        fsum (fun j : Fin n => x i * (A i j * x j)) +
        fsum (fun j : Fin m => x i * (B i j * y j))))
    · apply fsum_congr
      intro i
      rw [fsum_add_cases]
      simp only [blockVec_left, blockMat_LL, blockMat_LR, blockVec_right]
    · rw [fsum_add]
      congr 1
      · exact (quad_expand A x).symm
      · unfold dot matVec
        apply fsum_congr
        intro i
        exact fsum_mul_left (x i) (fun j : Fin m => B i j * y j)
  have hRight : fsum (fun i : Fin m =>
      fsum (fun j : Fin (n + m) =>
        blockVec x y (Fin.natAdd n i) *
          (blockMat A B D (Fin.natAdd n i) j * blockVec x y j))) =
      dot y (matVec (transpose B) x) + quad D y := by
    apply Eq.trans
      (b := fsum (fun i : Fin m =>
        fsum (fun j : Fin n => y i * (B j i * x j)) +
        fsum (fun j : Fin m => y i * (D i j * y j))))
    · apply fsum_congr
      intro i
      rw [fsum_add_cases]
      simp only [blockVec_right, blockMat_RL, blockMat_RR, blockVec_left]
    · rw [fsum_add]
      congr 1
      · unfold dot matVec transpose
        apply fsum_congr
        intro i
        exact fsum_mul_left (y i) (fun j : Fin n => B j i * x j)
      · exact (quad_expand D y).symm
  apply Eq.trans
    (b := fsum (fun i : Fin n =>
        fsum (fun j : Fin (n + m) =>
          blockVec x y (Fin.castAdd m i) *
            (blockMat A B D (Fin.castAdd m i) j * blockVec x y j))) +
      fsum (fun i : Fin m =>
        fsum (fun j : Fin (n + m) =>
          blockVec x y (Fin.natAdd n i) *
            (blockMat A B D (Fin.natAdd n i) j * blockVec x y j))))
  · exact fsum_add_cases _
  apply Eq.trans
    (b := (quad A x + dot x (matVec B y)) +
      (dot y (matVec (transpose B) x) + quad D y))
  · rw [hLeft, hRight]
  · grind

def schur {n m : Nat} (Ainv : RMat n n) (B : RMat n m) (D : RMat m m) : RMat m m :=
  msub D (matMul (matMul (transpose B) Ainv) B)

theorem block_completion {n m : Nat} (A Ainv : RMat n n) (B : RMat n m)
    (D : RMat m m) (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (x : RVec n) (y : RVec m) :
    quad (blockMat A B D) (blockVec x y) =
      quad A (vadd x (matVec Ainv (matVec B y))) + quad (schur Ainv B D) y := by
  let u : RVec n := matVec B y
  let z : RVec n := matVec Ainv u
  let M : RMat m m := matMul (matMul (transpose B) Ainv) B
  have hAz : matVec A z = u := by
    unfold z
    rw [← matVec_mul A Ainv u, hInv, matVec_ident]
  have hquadA : quad A (vadd x z) =
      quad A x + quad A z + dot x (matVec A z) + dot z (matVec A x) :=
    quad_add A x z
  have hcross : dot z (matVec A x) = dot x (matVec A z) :=
    dot_matVec_symm A hSymm x z
  have hcomp : quad A z = quad M y := by
    apply Eq.trans (quad_compress A Ainv hInv u)
    exact quad_matVec_congruence Ainv B y
  have hS : quad (schur Ainv B D) y = quad D y - quad M y := by
    unfold schur M
    exact quad_sub_mat D (matMul (matMul (transpose B) Ainv) B) y
  have hR : quad A (vadd x (matVec Ainv (matVec B y))) + quad (schur Ainv B D) y =
      quad A x + dot x (matVec B y) + dot x (matVec B y) + quad D y := by
    change quad A (vadd x z) + quad (schur Ainv B D) y = _
    rw [hquadA, hS, hcross, hcomp, hAz]
    grind
  rw [quad_block_expand]
  rw [hR]
  have hBT : dot y (matVec (transpose B) x) = dot x (matVec B y) := by
    rw [dot_comm x (matVec B y)]
    exact (dot_adjoint B y x).symm
  rw [hBT]

theorem quad_zero {n : Nat} (A : RMat n n) : quad A (vzero n) = 0 := by
  unfold quad
  rw [matVec_zero, dot_zero_right]

def IsPSD {n : Nat} (A : RMat n n) : Prop :=
  ∀ x : RVec n, 0 ≤ quad A x

def IsPD {n : Nat} (A : RMat n n) : Prop :=
  ∀ x : RVec n, x ≠ vzero n → 0 < quad A x

theorem psd_of_pd {n : Nat} {A : RMat n n} (hA : IsPD A) : IsPSD A := by
  intro x
  by_cases hx : x = vzero n
  · subst hx
    rw [quad_zero]
    exact Rat.le_refl
  · exact Rat.le_of_lt (hA x hx)

theorem blockVec_split {n m : Nat} (w : RVec (n + m)) :
    blockVec (fun i : Fin n => w (Fin.castAdd m i))
      (fun j : Fin m => w (Fin.natAdd n j)) = w := by
  funext i
  exact Fin.addCases (motive := fun i : Fin (n + m) =>
      blockVec (fun i' : Fin n => w (Fin.castAdd m i'))
        (fun j' : Fin m => w (Fin.natAdd n j')) i = w i)
    (fun i' => by simp [blockVec])
    (fun j' => by simp [blockVec]) i

theorem block_psd_of_schur {n m : Nat} (A Ainv : RMat n n) (B : RMat n m)
    (D : RMat m m) (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (hA : IsPSD A) (hS : IsPSD (schur Ainv B D)) :
    IsPSD (blockMat A B D) := by
  intro w
  let x : RVec n := fun i => w (Fin.castAdd m i)
  let y : RVec m := fun j => w (Fin.natAdd n j)
  have hw : blockVec x y = w := blockVec_split w
  rw [← hw, block_completion A Ainv B D hSymm hInv x y]
  exact Rat.add_nonneg (hA _) (hS y)

theorem block_psd_of_pd_and_schur {n m : Nat} (A Ainv : RMat n n) (B : RMat n m)
    (D : RMat m m) (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (hA : IsPD A) (hS : IsPSD (schur Ainv B D)) :
    IsPSD (blockMat A B D) :=
  block_psd_of_schur A Ainv B D hSymm hInv (psd_of_pd hA) hS

theorem schur_psd_of_block_psd {n m : Nat} (A Ainv : RMat n n) (B : RMat n m)
    (D : RMat m m) (hSymm : transpose A = A) (hInv : matMul A Ainv = ident n)
    (hBlock : IsPSD (blockMat A B D)) : IsPSD (schur Ainv B D) := by
  intro y
  let z : RVec n := matVec Ainv (matVec B y)
  let x : RVec n := vneg z
  have h := hBlock (blockVec x y)
  rw [block_completion A Ainv B D hSymm hInv x y] at h
  have hv : vadd x z = vzero n := by
    unfold x z
    funext i
    simp [vadd, vneg, vzero]
    grind
  rw [hv, quad_zero, Rat.zero_add] at h
  exact h

theorem rat_sq_nonneg (a : Rat) : 0 ≤ a * a := by
  rcases Rat.nonneg_total a with h | h
  · exact Rat.mul_nonneg h h
  · have hh : 0 ≤ (-a) * (-a) := Rat.mul_nonneg h h
    have heq : (-a) * (-a) = a * a := by grind
    rwa [heq] at hh

theorem list_sum_nonneg (l : List Rat) (h : ∀ x ∈ l, 0 ≤ x) : 0 ≤ l.sum := by
  induction l with
  | nil => grind
  | cons a t ih =>
      simp only [List.sum_cons]
      apply Rat.add_nonneg
      · exact h a (by simp)
      · apply ih
        intro x hx
        exact h x (by simp [hx])

theorem fsum_nonneg {n : Nat} {f : Fin n → Rat} (h : ∀ i, 0 ≤ f i) :
    0 ≤ fsum f := by
  unfold fsum
  apply list_sum_nonneg
  intro x hx
  simp only [List.mem_map] at hx
  rcases hx with ⟨i, hi, rfl⟩
  exact h i

theorem quad_diag {n : Nat} (d : Fin n → Rat) (u : RVec n) :
    quad (diag d) u = fsum (fun i : Fin n => d i * u i * u i) := by
  unfold quad
  rw [matVec_diag]
  unfold dot
  apply fsum_congr
  intro i
  grind

theorem quad_ldl {n : Nat} (L : RMat n n) (d : Fin n → Rat) (x : RVec n) :
    quad (matMul (matMul L (diag d)) (transpose L)) x =
      fsum (fun k : Fin n =>
        d k * (matVec (transpose L) x k) * (matVec (transpose L) x k)) := by
  have h := quad_matVec_congruence (diag d) (transpose L) x
  simp only [transpose_transpose] at h
  rw [← h, quad_diag]

theorem ldl_psd {n : Nat} (A L : RMat n n) (d : Fin n → Rat)
    (hFac : A = matMul (matMul L (diag d)) (transpose L))
    (hd : ∀ k : Fin n, 0 ≤ d k) : IsPSD A := by
  intro x
  rw [hFac, quad_ldl]
  apply fsum_nonneg
  intro k
  rw [Rat.mul_assoc]
  exact Rat.mul_nonneg (hd k) (rat_sq_nonneg (matVec (transpose L) x k))

theorem diag_inv_mul {n : Nat} (d : Fin n → Rat) (hd : ∀ i, d i ≠ 0) :
    matMul (diag (fun i => (d i)⁻¹)) (diag d) = ident n := by
  rw [diag_mul_diag]
  unfold diag ident
  funext i j
  by_cases h : i = j
  · subst h
    simp [Rat.inv_mul_cancel (d i) (hd i)]
  · simp [h]

def ldlMat {n : Nat} (L : RMat n n) (d : Fin n → Rat) : RMat n n :=
  matMul (matMul L (diag d)) (transpose L)

def ldlInv {n : Nat} (Linv : RMat n n) (d : Fin n → Rat) : RMat n n :=
  matMul (matMul (transpose Linv) (diag (fun i => (d i)⁻¹))) Linv

theorem ldl_symm {n : Nat} (L : RMat n n) (d : Fin n → Rat) :
    transpose (ldlMat L d) = ldlMat L d := by
  unfold ldlMat
  simp only [transpose_mul, transpose_transpose, transpose_diag, matMul_assoc]

theorem ldl_inverse {n : Nat} (L Linv : RMat n n) (d : Fin n → Rat)
    (hL : matMul L Linv = ident n) (hLinv : matMul Linv L = ident n)
    (hd : ∀ i, d i ≠ 0) :
    matMul (ldlMat L d) (ldlInv Linv d) = ident n ∧
      matMul (ldlInv Linv d) (ldlMat L d) = ident n := by
  constructor
  · unfold ldlMat ldlInv
    simp only [matMul_assoc]
    have hTT : matMul (transpose L) (transpose Linv) = ident n := by
      rw [← transpose_mul Linv L, hLinv, transpose_ident]
    rw [← matMul_assoc (transpose L) (transpose Linv)
      (matMul (diag (fun i => (d i)⁻¹)) Linv)]
    rw [hTT, matMul_ident_left]
    rw [← matMul_assoc (diag d) (diag (fun i => (d i)⁻¹)) Linv]
    rw [diag_mul_inv d hd, matMul_ident_left, hL]
  · unfold ldlMat ldlInv
    simp only [matMul_assoc]
    rw [← matMul_assoc Linv L (matMul (diag d) (transpose L))]
    rw [hLinv, matMul_ident_left]
    rw [← matMul_assoc (diag (fun i => (d i)⁻¹)) (diag d) (transpose L)]
    rw [diag_inv_mul d hd, matMul_ident_left]
    rw [← transpose_mul L Linv, hL, transpose_ident]

def mat2 (a b c : Rat) : RMat 2 2 :=
  fun i j =>
    if i = 0 then
      (if j = 0 then a else b)
    else
      (if j = 0 then b else c)

def vec2 (x y : Rat) : RVec 2 :=
  fun i => if i = 0 then x else y

def quad2 (a b c x y : Rat) : Rat :=
  quad (mat2 a b c) (vec2 x y)

theorem fsum_fin_zero (f : Fin 0 → Rat) : fsum f = 0 := by
  unfold fsum
  simp

theorem fsum_fin_one (f : Fin 1 → Rat) : fsum f = f 0 := by
  rw [fsum_succ, fsum_fin_zero, Rat.add_zero]

theorem fsum_fin_two (f : Fin 2 → Rat) : fsum f = f 0 + f 1 := by
  rw [fsum_succ]
  have h : fsum (fun i : Fin 1 => f i.succ) = f 1 := by
    rw [fsum_fin_one]
    rfl
  rw [h]

theorem quad2_eq (a b c x y : Rat) :
    quad2 a b c x y = a * x * x + b * x * y + b * y * x + c * y * y := by
  unfold quad2 quad dot matVec mat2 vec2
  simp only [fsum_fin_two]
  grind

theorem vec2_eta (v : RVec 2) : vec2 (v 0) (v 1) = v := by
  funext i
  have hi : i = 0 ∨ i = 1 := by
    have hval := i.isLt
    have hcases : i.val = 0 ∨ i.val = 1 := by omega
    rcases hcases with h | h
    · left; exact Fin.ext h
    · right; exact Fin.ext h
  rcases hi with rfl | rfl <;> rfl

theorem rat_eq_zero_of_sq_eq_zero {b : Rat} (h : b * b = 0) : b = 0 := by
  rcases Rat.mul_eq_zero.mp h with hb | hb
  · exact hb
  · exact hb

theorem quad2_nonneg {a b c x y : Rat} (ha : 0 ≤ a) (hc : 0 ≤ c)
    (hdet : 0 ≤ a * c - b * b) : 0 ≤ quad2 a b c x y := by
  by_cases hlt : 0 < a
  · have hprod : 0 ≤ a * quad2 a b c x y := by
      rw [quad2_eq]
      have hid : a * (a * x * x + b * x * y + b * y * x + c * y * y) =
          (a * x + b * y) * (a * x + b * y) + (a * c - b * b) * (y * y) := by
        grind
      rw [hid]
      apply Rat.add_nonneg
      · exact rat_sq_nonneg (a * x + b * y)
      · exact Rat.mul_nonneg hdet (rat_sq_nonneg y)
    have hz : a * 0 ≤ a * quad2 a b c x y := by
      simpa [Rat.mul_zero] using hprod
    exact Rat.le_of_mul_le_mul_left hz hlt
  · have ha0 : a = 0 := Rat.le_antisymm (Rat.not_lt.mp hlt) ha
    have hb0 : b = 0 := by
      have hneg : 0 ≤ -(b * b) := by
        have hdet' : a * c - b * b = -(b * b) := by
          rw [ha0]
          grind
        rwa [hdet'] at hdet
      have hzero : b * b = 0 := Rat.nonneg_antisymm (rat_sq_nonneg b) hneg
      exact rat_eq_zero_of_sq_eq_zero hzero
    have hq : quad2 a b c x y = c * y * y := by
      rw [quad2_eq, ha0, hb0]
      grind
    rw [hq, Rat.mul_assoc]
    exact Rat.mul_nonneg hc (rat_sq_nonneg y)

theorem psd2_iff (a b c : Rat) :
    IsPSD (mat2 a b c) ↔ 0 ≤ a ∧ 0 ≤ c ∧ 0 ≤ a * c - b * b := by
  constructor
  · intro h
    have ha : 0 ≤ a := by
      have hq := h (vec2 1 0)
      change 0 ≤ quad2 a b c 1 0 at hq
      rw [quad2_eq] at hq
      grind
    have hc : 0 ≤ c := by
      have hq := h (vec2 0 1)
      change 0 ≤ quad2 a b c 0 1 at hq
      rw [quad2_eq] at hq
      grind
    refine ⟨ha, hc, ?_⟩
    by_cases hlt : 0 < a
    · have hq := h (vec2 (-b) a)
      change 0 ≤ quad2 a b c (-b) a at hq
      rw [quad2_eq] at hq
      have hid : a * (-b) * (-b) + b * (-b) * a + b * a * (-b) + c * a * a =
          a * (a * c - b * b) := by
        grind
      rw [hid] at hq
      have hzero : a * 0 ≤ a * (a * c - b * b) := by
        simpa [Rat.mul_zero] using hq
      exact Rat.le_of_mul_le_mul_left hzero hlt
    · have ha0 : a = 0 := Rat.le_antisymm (Rat.not_lt.mp hlt) ha
      have hq := h (vec2 (-(c + 1)) (2 * b))
      change 0 ≤ quad2 a b c (-(c + 1)) (2 * b) at hq
      rw [quad2_eq] at hq
      have hid : a * (-(c + 1)) * (-(c + 1)) +
          b * (-(c + 1)) * (2 * b) + b * (2 * b) * (-(c + 1)) +
          c * (2 * b) * (2 * b) = -(4 * (b * b)) := by
        rw [ha0]
        grind
      rw [hid] at hq
      have h4nn : 0 ≤ (4 : Rat) * (b * b) :=
        Rat.mul_nonneg (by decide) (rat_sq_nonneg b)
      have hzero4 : 4 * (b * b) = 0 := Rat.nonneg_antisymm h4nn hq
      have hb0 : b = 0 := by
        rcases Rat.mul_eq_zero.mp hzero4 with h4 | hb
        · exact absurd h4 (by decide)
        · exact rat_eq_zero_of_sq_eq_zero hb
      rw [ha0, hb0]
      grind
  · rintro ⟨ha, hc, hdet⟩ v
    have hv : vec2 (v 0) (v 1) = v := vec2_eta v
    rw [← hv]
    change 0 ≤ quad2 a b c (v 0) (v 1)
    exact quad2_nonneg ha hc hdet

theorem psd2_iff_piecewise (a b c : Rat) :
    IsPSD (mat2 a b c) ↔
      0 ≤ a ∧ (a = 0 → b = 0 ∧ 0 ≤ c) ∧ (0 < a → 0 ≤ a * c - b * b) := by
  rw [psd2_iff]
  constructor
  · rintro ⟨ha, hc, hdet⟩
    refine ⟨ha, ?_, fun _ => hdet⟩
    intro ha0
    have hneg : 0 ≤ -(b * b) := by
      have hdet' : a * c - b * b = -(b * b) := by
        rw [ha0]
        grind
      rwa [hdet'] at hdet
    have hzero : b * b = 0 := Rat.nonneg_antisymm (rat_sq_nonneg b) hneg
    exact ⟨rat_eq_zero_of_sq_eq_zero hzero, hc⟩
  · rintro ⟨ha, hzero, hpos⟩
    by_cases hlt : 0 < a
    · have hdet := hpos hlt
      have hac : 0 ≤ a * c := by
        have heq : a * c = (a * c - b * b) + b * b := by grind
        rw [heq]
        exact Rat.add_nonneg hdet (rat_sq_nonneg b)
      have hc : 0 ≤ c := by
        apply Rat.le_of_mul_le_mul_left (c := a) ?_ hlt
        simpa [Rat.mul_zero] using hac
      exact ⟨ha, hc, hdet⟩
    · have ha0 : a = 0 := Rat.le_antisymm (Rat.not_lt.mp hlt) ha
      rcases hzero ha0 with ⟨hb0, hc⟩
      refine ⟨ha, hc, ?_⟩
      rw [ha0, hb0]
      grind

theorem not_psd2_literal :
    ¬ (∀ a b c : Rat, IsPSD (mat2 a b c) ↔
      0 ≤ a ∧ (0 < a → 0 ≤ a * c - b * b)) := by
  intro H
  have h := (H 0 1 0).mpr ?_
  · have hq := h (vec2 1 (-1))
    change 0 ≤ quad2 0 1 0 1 (-1) at hq
    rw [quad2_eq] at hq
    have hid : (0 : Rat) * 1 * 1 + 1 * 1 * (-1) + 1 * (-1) * 1 +
        0 * (-1) * (-1) = -2 := by
      grind
    rw [hid] at hq
    exact (by decide : ¬ ((0 : Rat) ≤ -2)) hq
  · exact ⟨Rat.le_refl, fun hpos => absurd hpos (by decide)⟩

def psd2DiagonalCert (a b c : Rat) : Bool :=
  decide (b = 0) && decide ((0 : Rat) ≤ a) && decide ((0 : Rat) ≤ c)

theorem psd2_of_diagonalCert {a b c : Rat} (h : psd2DiagonalCert a b c = true) :
    IsPSD (mat2 a b c) := by
  unfold psd2DiagonalCert at h
  simp only [Bool.and_eq_true, decide_eq_true_eq] at h
  rcases h with ⟨⟨hb, ha⟩, hc⟩
  apply (psd2_iff a b c).mpr
  refine ⟨ha, hc, ?_⟩
  have heq : a * c - b * b = a * c := by
    rw [hb]
    grind
  rw [heq]
  exact Rat.mul_nonneg ha hc

theorem psd2DiagonalCert_203 : psd2DiagonalCert 2 0 3 = true := by rfl

theorem example_psd2_203 : IsPSD (mat2 2 0 3) :=
  psd2_of_diagonalCert psd2DiagonalCert_203

theorem example_psd2_211 : IsPSD (mat2 2 1 1) := by
  apply (psd2_iff 2 1 1).mpr
  refine ⟨?_, ?_, ?_⟩
  · exact Rat.le_of_lt (by decide)
  · exact Rat.le_of_lt (by decide)
  · have heq : (2 : Rat) * 1 - 1 * 1 = 1 := by grind
    rw [heq]
    exact Rat.le_of_lt (by decide)

theorem ldl_transpose_mul_inv {n : Nat} (L Linv : RMat n n) (d : Fin n → Rat)
    (hLinv : matMul Linv L = ident n) :
    matMul (transpose L) (ldlInv Linv d) =
      matMul (diag (fun i => (d i)⁻¹)) Linv := by
  unfold ldlInv
  simp only [matMul_assoc]
  have hTL : matMul (transpose L) (transpose Linv) = ident n := by
    rw [← transpose_mul Linv L, hLinv, transpose_ident]
  rw [← matMul_assoc (transpose L) (transpose Linv)
    (matMul (diag (fun i => (d i)⁻¹)) Linv)]
  rw [hTL, matMul_ident_left]

theorem ldl_block_completion {n m : Nat} (L Linv : RMat n n) (d : Fin n → Rat)
    (B : RMat n m) (D : RMat m m)
    (hL : matMul L Linv = ident n) (hLinv : matMul Linv L = ident n)
    (hd : ∀ i, d i ≠ 0) (x : RVec n) (y : RVec m) :
    quad (blockMat (ldlMat L d) B D) (blockVec x y) =
      fsum (fun k : Fin n =>
        d k * (matVec (transpose L) x k +
            (d k)⁻¹ * matVec Linv (matVec B y) k) *
          (matVec (transpose L) x k +
            (d k)⁻¹ * matVec Linv (matVec B y) k)) +
      quad (schur (ldlInv Linv d) B D) y := by
  let A := ldlMat L d
  let Ainv := ldlInv Linv d
  let u := matVec B y
  have hAinv : matMul A Ainv = ident n := (ldl_inverse L Linv d hL hLinv hd).1
  have hSymm : transpose A = A := ldl_symm L d
  change quad (blockMat A B D) (blockVec x y) = _
  rw [block_completion A Ainv B D hSymm hAinv x y]
  have hLtAinv : matMul (transpose L) Ainv =
      matMul (diag (fun i => (d i)⁻¹)) Linv :=
    ldl_transpose_mul_inv L Linv d hLinv
  have hz : matVec (transpose L) (vadd x (matVec Ainv u)) =
      vadd (matVec (transpose L) x) (fun k => (d k)⁻¹ * matVec Linv u k) := by
    rw [matVec_add]
    congr 1
    have h1 : matVec (transpose L) (matVec Ainv u) =
        matVec (diag (fun i => (d i)⁻¹)) (matVec Linv u) := by
      rw [← matVec_mul (transpose L) Ainv u, hLtAinv, matVec_mul]
    rw [h1, matVec_diag]
  change quad A (vadd x (matVec Ainv u)) + _ = _
  change quad (matMul (matMul L (diag d)) (transpose L))
      (vadd x (matVec Ainv u)) + _ = _
  rw [quad_ldl]
  rw [hz]
  rfl

theorem ldl_block_psd {n m : Nat} (L Linv : RMat n n) (d : Fin n → Rat)
    (B : RMat n m) (D : RMat m m)
    (hL : matMul L Linv = ident n) (hLinv : matMul Linv L = ident n)
    (hd : ∀ i, 0 < d i) (hS : IsPSD (schur (ldlInv Linv d) B D)) :
    IsPSD (blockMat (ldlMat L d) B D) := by
  apply block_psd_of_schur (ldlMat L d) (ldlInv Linv d) B D
  · exact ldl_symm L d
  · exact (ldl_inverse L Linv d hL hLinv (fun i => Rat.ne_of_gt (hd i))).1
  · apply ldl_psd (ldlMat L d) L d rfl
    intro k
    exact Rat.le_of_lt (hd k)
  · exact hS



def inner {n : Nat} (A X : RMat n n) : Rat :=
  fsum (fun i : Fin n => fsum (fun j : Fin n => A i j * X i j))

def rankSum {n R : Nat} (w : Fin R → Rat) (v : Fin R → RVec n) : RMat n n :=
  fun i j => fsum (fun r : Fin R => w r * v r i * v r j)

def smat {n m : Nat} (c : Rat) (A : RMat n m) : RMat n m :=
  fun i j => c * A i j

theorem rankSum_nonneg {n R : Nat} (w : Fin R → Rat) (v : Fin R → RVec n) (X : RMat n n)
    (hw : ∀ r : Fin R, 0 ≤ w r) (hX : IsPSD X) :
    0 ≤ inner (rankSum w v) X := by
  have hinner : inner (rankSum w v) X = fsum (fun r : Fin R => w r * quad X (v r)) := by
    unfold inner rankSum
    apply Eq.trans
      (b := fsum (fun i : Fin n => fsum (fun j : Fin n =>
        fsum (fun r : Fin R => (w r * v r i * v r j) * X i j))))
    · apply fsum_congr
      intro i
      apply fsum_congr
      intro j
      exact (fsum_mul_right (X i j) (fun r : Fin R => w r * v r i * v r j)).symm
    apply Eq.trans
      (b := fsum (fun i : Fin n => fsum (fun r : Fin R => fsum (fun j : Fin n =>
        (w r * v r i * v r j) * X i j))))
    · apply fsum_congr
      intro i
      exact fsum_comm (fun j r => (w r * v r i * v r j) * X i j)
    apply Eq.trans
      (b := fsum (fun r : Fin R => fsum (fun i : Fin n => fsum (fun j : Fin n =>
        (w r * v r i * v r j) * X i j))))
    · exact fsum_comm (fun i r => fsum (fun j : Fin n => (w r * v r i * v r j) * X i j))
    apply fsum_congr
    intro r
    unfold quad dot matVec
    apply Eq.trans
      (b := fsum (fun i : Fin n => w r * fsum (fun j : Fin n => v r i * (X i j * v r j))))
    · apply fsum_congr
      intro i
      apply Eq.trans
        (b := fsum (fun j : Fin n => w r * (v r i * (X i j * v r j))))
      · apply fsum_congr
        intro j
        grind
      · exact fsum_mul_left (w r) (fun j : Fin n => v r i * (X i j * v r j))
    rw [← fsum_mul_left (w r)]
    apply fsum_congr
    intro i
    rw [fsum_mul_left (v r i)]
  rw [hinner]
  apply fsum_nonneg
  intro r
  exact Rat.mul_nonneg (hw r) (hX (v r))

def blockDual {B L : Nat} {size : Fin B → Nat}
    (C : ∀ b : Fin B, Fin L → RMat (size b) (size b)) (y : RVec L) (b : Fin B) :
    RMat (size b) (size b) :=
  fun i j => fsum (fun k : Fin L => y k * C b k i j)

def dualRhs {L : Nat} (y rhs : RVec L) : Rat :=
  fsum (fun k : Fin L => y k * rhs k)

def freeDual {V L : Nat} (F : Fin V → RVec L) (y : RVec L) (v : Fin V) : Rat :=
  fsum (fun k : Fin L => y k * F v k)

def FeasibleSystem {B L V : Nat} (size : Fin B → Nat)
    (C : ∀ b : Fin B, Fin L → RMat (size b) (size b))
    (F : Fin V → RVec L) (rhs : RVec L)
    (X : ∀ b : Fin B, RMat (size b) (size b)) (z : RVec V) : Prop :=
  (∀ b : Fin B, IsPSD (X b)) ∧
    ∀ k : Fin L,
      fsum (fun b : Fin B => inner (C b k) (X b)) +
        fsum (fun v : Fin V => F v k * z v) = rhs k

theorem inner_blockDual {n L : Nat} (Cs : Fin L → RMat n n) (y : RVec L)
    (X : RMat n n) :
    inner (fun i j => fsum (fun k : Fin L => y k * Cs k i j)) X =
      fsum (fun k : Fin L => y k * inner (Cs k) X) := by
  unfold inner
  apply Eq.trans
    (b := fsum (fun i : Fin n => fsum (fun j : Fin n =>
      fsum (fun k : Fin L => (y k * Cs k i j) * X i j))))
  · apply fsum_congr
    intro i
    apply fsum_congr
    intro j
    exact (fsum_mul_right (X i j) (fun k : Fin L => y k * Cs k i j)).symm
  apply Eq.trans
    (b := fsum (fun i : Fin n => fsum (fun k : Fin L => fsum (fun j : Fin n =>
      (y k * Cs k i j) * X i j))))
  · apply fsum_congr
    intro i
    exact fsum_comm (fun j k => (y k * Cs k i j) * X i j)
  apply Eq.trans
    (b := fsum (fun k : Fin L => fsum (fun i : Fin n => fsum (fun j : Fin n =>
      (y k * Cs k i j) * X i j))))
  · exact fsum_comm (fun i k => fsum (fun j : Fin n => (y k * Cs k i j) * X i j))
  apply fsum_congr
  intro k
  apply Eq.trans
    (b := fsum (fun i : Fin n => y k * fsum (fun j : Fin n => Cs k i j * X i j)))
  · apply fsum_congr
    intro i
    apply Eq.trans
      (b := fsum (fun j : Fin n => y k * (Cs k i j * X i j)))
    · apply fsum_congr
      intro j
      grind
    · exact fsum_mul_left (y k) (fun j : Fin n => Cs k i j * X i j)
  rw [← fsum_mul_left (y k)]

theorem weighted_block_part {B L : Nat} {size : Fin B → Nat}
    (C : ∀ b : Fin B, Fin L → RMat (size b) (size b))
    (X : ∀ b : Fin B, RMat (size b) (size b)) (y : RVec L) :
    fsum (fun k : Fin L => y k * fsum (fun b : Fin B => inner (C b k) (X b))) =
      fsum (fun b : Fin B => inner (blockDual C y b) (X b)) := by
  apply Eq.trans
    (b := fsum (fun k : Fin L => fsum (fun b : Fin B => y k * inner (C b k) (X b))))
  · apply fsum_congr
    intro k
    exact (fsum_mul_left (y k) (fun b : Fin B => inner (C b k) (X b))).symm
  apply Eq.trans
    (b := fsum (fun b : Fin B => fsum (fun k : Fin L => y k * inner (C b k) (X b))))
  · exact fsum_comm (fun k b => y k * inner (C b k) (X b))
  apply fsum_congr
  intro b
  exact (inner_blockDual (fun k : Fin L => C b k) y (X b)).symm

theorem weighted_free_part {L V : Nat} (F : Fin V → RVec L) (z : RVec V)
    (y : RVec L) :
    fsum (fun k : Fin L => y k * fsum (fun v : Fin V => F v k * z v)) =
      fsum (fun v : Fin V => z v * freeDual F y v) := by
  apply Eq.trans
    (b := fsum (fun k : Fin L => fsum (fun v : Fin V => y k * (F v k * z v))))
  · apply fsum_congr
    intro k
    exact (fsum_mul_left (y k) (fun v : Fin V => F v k * z v)).symm
  apply Eq.trans
    (b := fsum (fun v : Fin V => fsum (fun k : Fin L => y k * (F v k * z v))))
  · exact fsum_comm (fun k v => y k * (F v k * z v))
  apply fsum_congr
  intro v
  apply Eq.trans
    (b := fsum (fun k : Fin L => z v * (y k * F v k)))
  · apply fsum_congr
    intro k
    grind
  · unfold freeDual
    exact fsum_mul_left (z v) (fun k : Fin L => y k * F v k)

theorem dual_eq_block_free {B L V : Nat} {size : Fin B → Nat}
    (C : ∀ b : Fin B, Fin L → RMat (size b) (size b))
    (F : Fin V → RVec L) (rhs : RVec L)
    (X : ∀ b : Fin B, RMat (size b) (size b)) (z : RVec V) (y : RVec L)
    (hEq : FeasibleSystem size C F rhs X z) :
    dualRhs y rhs =
      fsum (fun b : Fin B => inner (blockDual C y b) (X b)) +
        fsum (fun v : Fin V => z v * freeDual F y v) := by
  unfold dualRhs
  apply Eq.trans
    (b := fsum (fun k : Fin L =>
      y k * (fsum (fun b : Fin B => inner (C b k) (X b)) +
        fsum (fun v : Fin V => F v k * z v))))
  · apply fsum_congr
    intro k
    rw [hEq.2 k]
  apply Eq.trans
    (b := fsum (fun k : Fin L =>
        y k * fsum (fun b : Fin B => inner (C b k) (X b))) +
      fsum (fun k : Fin L =>
        y k * fsum (fun v : Fin V => F v k * z v)))
  · apply Eq.trans
      (b := fsum (fun k : Fin L =>
        y k * fsum (fun b : Fin B => inner (C b k) (X b)) +
        y k * fsum (fun v : Fin V => F v k * z v)))
    · apply fsum_congr
      intro k
      grind
    · exact fsum_add
        (fun k : Fin L => y k * fsum (fun b : Fin B => inner (C b k) (X b)))
        (fun k : Fin L => y k * fsum (fun v : Fin V => F v k * z v))
  rw [weighted_block_part C X y, weighted_free_part F z y]

theorem rational_farkas_infeasible {B L V R : Nat} {size : Fin B → Nat}
    {C : ∀ b : Fin B, Fin L → RMat (size b) (size b)}
    {F : Fin V → RVec L} {rhs : RVec L}
    {X : ∀ b : Fin B, RMat (size b) (size b)} {z : RVec V}
    (hFeas : FeasibleSystem size C F rhs X z)
    (y : RVec L)
    (hFree : ∀ v : Fin V, freeDual F y v = 0)
    (w : Fin B → Fin R → Rat)
    (v : ∀ b : Fin B, Fin R → RVec (size b))
    (hw : ∀ (b : Fin B) (r : Fin R), 0 ≤ w b r)
    (hFac : ∀ b : Fin B, blockDual C y b = rankSum (w b) (v b))
    (hrhs : dualRhs y rhs < 0) : False := by
  have hEq := dual_eq_block_free C F rhs X z y hFeas
  have hblock : 0 ≤ fsum (fun b : Fin B => inner (blockDual C y b) (X b)) := by
    apply fsum_nonneg
    intro b
    rw [hFac b]
    exact rankSum_nonneg (w b) (v b) (X b) (hw b) (hFeas.1 b)
  have hfree : fsum (fun vv : Fin V => z vv * freeDual F y vv) = 0 := by
    apply Eq.trans
      (fsum_congr (g := fun _ : Fin V => (0 : Rat)) ?_) (fsum_zero V)
    intro vv
    rw [hFree vv]
    grind
  have hdual : 0 ≤ dualRhs y rhs := by
    rw [hEq, hfree, Rat.add_zero]
    exact hblock
  exact (Rat.not_lt.mpr hdual) hrhs

theorem fin2_cases (i : Fin 2) : i = 0 ∨ i = 1 := by
  have hval := i.isLt
  have hcases : i.val = 0 ∨ i.val = 1 := by omega
  rcases hcases with h | h
  · left; exact Fin.ext h
  · right; exact Fin.ext h

theorem fsum_fin_three (f : Fin 3 → Rat) : fsum f = f 0 + f 1 + f 2 := by
  rw [fsum_succ]
  have h : fsum (fun i : Fin 2 => f i.succ) = f 1 + f 2 := by
    rw [fsum_fin_two]
    rfl
  rw [h]
  rw [Rat.add_assoc]

-- Deterministic 2-block / 3-equation / 2-free-variable fixture over Q.
-- y=(1,1,1), rhs=(0,0,-1), F0=(1,-1,0), F1=(0,1,-1).
def fx_y : RVec 3 := fun _ => 1
def fx_rhs : RVec 3 := fun k => if k = 2 then -1 else 0
def fx_F : Fin 2 → RVec 3 := fun v k =>
  if v = 0 then
    (if k = 0 then 1 else if k = 1 then -1 else 0)
  else
    (if k = 0 then 0 else if k = 1 then 1 else -1)
def fx_C (b : Fin 2) (k : Fin 3) : RMat 2 2 :=
  if b = 0 then
    (if k = 0 then mat2 1 0 0 else if k = 1 then mat2 0 0 1 else mat2 1 0 0)
  else
    (if k = 0 then mat2 1 1 1 else if k = 1 then mat2 1 0 0 else mat2 0 0 0)
def fx_w (b : Fin 2) (r : Fin 2) : Rat :=
  if b = 0 then (if r = 0 then 2 else 1) else 1
def fx_v (b : Fin 2) (r : Fin 2) : RVec 2 :=
  if b = 0 then
    (if r = 0 then vec2 1 0 else vec2 0 1)
  else
    (if r = 0 then vec2 1 1 else vec2 1 0)

theorem fx_free_zero : ∀ v : Fin 2, freeDual fx_F fx_y v = 0 := by
  intro v
  unfold freeDual fx_F fx_y
  rw [fsum_fin_three]
  rcases fin2_cases v with rfl | rfl <;> simp <;> grind

theorem fx_rhs_negative : dualRhs fx_y fx_rhs < 0 := by
  unfold dualRhs fx_y fx_rhs
  rw [fsum_fin_three]
  simp
  grind

theorem fx_factors_nonneg : ∀ (b : Fin 2) (r : Fin 2), 0 ≤ fx_w b r := by
  intro b r
  unfold fx_w
  rcases fin2_cases b with rfl | rfl <;> rcases fin2_cases r with rfl | rfl <;> decide

theorem fx_factors : ∀ b : Fin 2, blockDual fx_C fx_y b = rankSum (fx_w b) (fx_v b) := by
  intro b
  rcases fin2_cases b with rfl | rfl <;>
    funext i j <;>
    unfold blockDual rankSum fx_C fx_y fx_w fx_v <;>
    rcases fin2_cases i with rfl | rfl <;> rcases fin2_cases j with rfl | rfl <;>
    simp [fsum_fin_three, fsum_fin_two, mat2, vec2] <;> grind

theorem fx_infeasible
    (X : Fin 2 → RMat 2 2) (z : RVec 2)
    (hX : ∀ b : Fin 2, IsPSD (X b))
    (hEq : ∀ k : Fin 3,
      fsum (fun b : Fin 2 => inner (fx_C b k) (X b)) +
        fsum (fun v : Fin 2 => fx_F v k * z v) = fx_rhs k) : False := by
  exact rational_farkas_infeasible (B := 2) (L := 3) (V := 2) (R := 2)
    (size := fun _ : Fin 2 => 2) (C := fx_C) (F := fx_F) (rhs := fx_rhs)
    (X := X) (z := z) ⟨hX, hEq⟩ fx_y fx_free_zero fx_w fx_v
    fx_factors_nonneg fx_factors fx_rhs_negative

end Pod5

-- Kernel audit for selected Round-1 and Round-2 declarations.
#print axioms Pod5.block_completion
#print axioms Pod5.quad_block_expand
#print axioms Pod5.block_psd_of_schur
#print axioms Pod5.block_psd_of_pd_and_schur
#print axioms Pod5.schur_psd_of_block_psd
#print axioms Pod5.ldl_inverse
#print axioms Pod5.quad_ldl
#print axioms Pod5.ldl_psd
#print axioms Pod5.ldl_block_completion
#print axioms Pod5.ldl_block_psd
#print axioms Pod5.quad2_eq
#print axioms Pod5.psd2_iff
#print axioms Pod5.psd2_iff_piecewise
#print axioms Pod5.not_psd2_literal
#print axioms Pod5.psd2DiagonalCert_203
#print axioms Pod5.example_psd2_203
#print axioms Pod5.example_psd2_211
#print axioms Pod5.fin2_cases
#print axioms Pod5.fsum_fin_three
#print axioms Pod5.fx_free_zero
#print axioms Pod5.fx_rhs_negative
#print axioms Pod5.fx_factors_nonneg
#print axioms Pod5.fx_factors
#print axioms Pod5.fx_infeasible
#print axioms Pod5.rational_farkas_infeasible
#print axioms Pod5.inner_blockDual
#print axioms Pod5.dual_eq_block_free
#print axioms Pod5.rankSum_nonneg
#print axioms Pod5.weighted_block_part
#print axioms Pod5.weighted_free_part

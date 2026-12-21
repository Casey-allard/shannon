import Init
import Init.Omega

/-!
# Exact rational Farkas semantics for `rational_farkas` manifests

Pure Lean 4.32.2 module (`Init` and `Init.Omega` only) formalizing the exact
soundness theorem of the campaign verifier `verify_rational_farkas.py`:

* There are `B` symmetric rational PSD blocks `X_b` of sizes `n b` and `V`
  free rational variables `z_v`.
* For `k = 0..L-1` the linear equations are
  `sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k`
  with the full Frobenius pairing
  `<C, X> = sum_i sum_j C_{i,j} X_{i,j}`.
* An infeasibility Farkas certificate is a vector `y : Fin L -> Rat` such that
  * `S_b := sum_k y_k C_{b,k}` is PSD for every block `b`; in the verifier
    this is checked through an exact rational certificate, here represented
    by either nonnegative weights and rational vectors
    (`S_b = sum_t w_{b,t} v_{b,t} v_{b,t}^T`) or by an exact rational
    `L diag(D) L^T` factorization with `D >= 0`,
  * `sum_k y_k F_{v,k} = 0` for every free variable `v`,
  * `sum_k y_k rhs_k < 0`.
* Conclusion: no feasible pair `(X, z)` exists
  (`Pod5.no_feasible_of_rational_farkas`, and the LDL-factor variant
  `Pod5.no_feasible_of_rational_farkas_ldl`).

The main algebraic bridge is `Pod5.matInner_weightedOuter`: the inner product
of a weighted sum of rank-one PSD terms with a PSD block is a nonnegative sum
of rational quadratic forms, so multiplying the equations by `y`, summing,
and using free-variable stationarity yields
`0 <= sum_b <S_b, X_b> = y.rhs < 0`, a contradiction.

Two concrete rational test fixtures are kernel-checked at the end of the
module.  No evaluation commands, no compiler-trust decision procedures, and
no placeholder proofs are used; all exported theorems are kernel-checked and
listed with `#print axioms`.
-/

namespace Pod5

/-! ## Finite sums over `Fin` -/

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

/-- A finite sum of nonnegative rationals is nonnegative and therefore cannot
be strictly negative. -/
theorem sum_nonneg_contradiction {n : Nat} (f : Fin n → Rat)
    (h : ∀ i, 0 ≤ f i) (hsum : sumFin n f < 0) : False :=
  (Rat.not_le.mpr hsum) (sumFin_nonneg f h)

/-! ## Small rational multiplication rearrangement lemmas -/

theorem rat_mul_three_swap (a b c : Rat) : (a * b) * c = a * (c * b) := by
  rw [Rat.mul_assoc, Rat.mul_comm b c]

theorem rat_mul_rotate_left (a b c : Rat) : a * b * c = b * (a * c) := by
  calc
    a * b * c = a * (b * c) := Rat.mul_assoc a b c
    _ = a * (c * b) := by rw [Rat.mul_comm b c]
    _ = (a * c) * b := by rw [← Rat.mul_assoc a c b]
    _ = b * (a * c) := Rat.mul_comm (a * c) b

/-! ## Matrices, Frobenius pairing, and quadratic forms -/

abbrev RatMatrix (m n : Nat) := Fin m → Fin n → Rat

/-- Full Frobenius pairing `<A, B> = sum_i sum_j A_{i,j} B_{i,j}`. -/
def matInner {m n : Nat} (A B : RatMatrix m n) : Rat :=
  sumFin m (fun i => sumFin n (fun j => A i j * B i j))

/-- Quadratic form `vᵀ M v = sum_i v_i sum_j M_{i,j} v_j`. -/
def quadForm {n : Nat} (M : RatMatrix n n) (v : Fin n → Rat) : Rat :=
  sumFin n (fun i => v i * sumFin n (fun j => M i j * v j))

/-- Rank-one outer product `v vᵀ`. -/
def outer {n : Nat} (v : Fin n → Rat) : RatMatrix n n :=
  fun i j => v i * v j

/-- Weighted sum of rank-one PSD terms `sum_t w_t v_t v_tᵀ`. -/
def weightedOuter {n k : Nat} (w : Fin k → Rat) (v : Fin k → Fin n → Rat) :
    RatMatrix n n :=
  fun i j => sumFin k (fun t => w t * (v t i * v t j))

/-- Rational `L diag(D) Lᵀ` factorization of a matrix. -/
def ldlMatrix {n k : Nat} (L : Fin n → Fin k → Rat) (D : Fin k → Rat) :
    RatMatrix n n :=
  fun i j => sumFin k (fun t => L i t * D t * L j t)

theorem matInner_comm {m n : Nat} (A B : RatMatrix m n) :
    matInner A B = matInner B A := by
  unfold matInner
  apply sumFin_congr
  intro i
  apply sumFin_congr
  intro j
  exact Rat.mul_comm (A i j) (B i j)

theorem matInner_outer_eq_quadForm {n : Nat} (M : RatMatrix n n) (v : Fin n → Rat) :
    matInner (outer v) M = quadForm M v := by
  unfold matInner outer quadForm
  apply sumFin_congr
  intro i
  rw [← sumFin_mul_left (v i) (fun j => M i j * v j)]
  apply sumFin_congr
  intro j
  exact rat_mul_three_swap (v i) (v j) (M i j)

theorem matInner_scale_left {m n : Nat} (a : Rat) (A B : RatMatrix m n) :
    matInner (fun i j => a * A i j) B = a * matInner A B := by
  unfold matInner
  rw [← sumFin_mul_left]
  apply sumFin_congr
  intro i
  rw [← sumFin_mul_left]
  apply sumFin_congr
  intro j
  rw [Rat.mul_assoc]

theorem matInner_sum_left {m n L : Nat} (C : Fin L → RatMatrix m n) (B : RatMatrix m n) :
    matInner (fun i j => sumFin L (fun k => C k i j)) B =
      sumFin L (fun k => matInner (C k) B) := by
  unfold matInner
  calc
    sumFin m (fun i => sumFin n (fun j => (sumFin L (fun k => C k i j)) * B i j))
        = sumFin m (fun i => sumFin n (fun j => sumFin L (fun k => C k i j * B i j))) := by
            apply sumFin_congr
            intro i
            apply sumFin_congr
            intro j
            exact (sumFin_mul_right (fun k => C k i j) (B i j)).symm
    _ = sumFin m (fun i => sumFin L (fun k => sumFin n (fun j => C k i j * B i j))) := by
            apply sumFin_congr
            intro i
            exact sumFin_comm (fun j k => C k i j * B i j)
    _ = sumFin L (fun k => sumFin m (fun i => sumFin n (fun j => C k i j * B i j))) := by
            exact sumFin_comm (fun i k => sumFin n (fun j => C k i j * B i j))

/-- Pairing a weighted rank-one PSD factor with `X` is the corresponding
weighted sum of quadratic forms of `X`. -/
theorem matInner_weightedOuter {m k : Nat} (w : Fin k → Rat)
    (v : Fin k → Fin m → Rat) (X : RatMatrix m m) :
    matInner (weightedOuter w v) X =
      sumFin k (fun t => w t * quadForm X (v t)) := by
  unfold matInner weightedOuter
  calc
    sumFin m (fun i => sumFin m (fun j =>
        (sumFin k (fun t => w t * (v t i * v t j))) * X i j))
        = sumFin m (fun i => sumFin m (fun j => sumFin k (fun t =>
            (w t * (v t i * v t j)) * X i j))) := by
            apply sumFin_congr
            intro i
            apply sumFin_congr
            intro j
            exact (sumFin_mul_right (fun t => w t * (v t i * v t j)) (X i j)).symm
    _ = sumFin k (fun t => sumFin m (fun i => sumFin m (fun j =>
            (w t * (v t i * v t j)) * X i j))) := by
            exact sumFin_comm3 (fun i j t => (w t * (v t i * v t j)) * X i j)
    _ = sumFin k (fun t => w t * quadForm X (v t)) := by
            apply sumFin_congr
            intro t
            have hinner : ∀ i : Fin m,
                sumFin m (fun j => (w t * (v t i * v t j)) * X i j) =
                   w t * sumFin m (fun j => (v t i * v t j) * X i j) := by
              intro i
              rw [← sumFin_mul_left (w t) (fun j => (v t i * v t j) * X i j)]
              apply sumFin_congr
              intro j
              exact Rat.mul_assoc (w t) (v t i * v t j) (X i j)
            rw [show (fun i => sumFin m (fun j =>
                    (w t * (v t i * v t j)) * X i j)) =
                  fun i => w t * sumFin m (fun j => (v t i * v t j) * X i j) from
                funext hinner]
            rw [sumFin_mul_left (w t)
                  (fun i => sumFin m (fun j => (v t i * v t j) * X i j))]
            rw [show sumFin m (fun i => sumFin m (fun j => (v t i * v t j) * X i j)) =
                    matInner (outer (v t)) X from rfl]
            rw [matInner_outer_eq_quadForm]

theorem matInner_weightedOuter_nonneg {m k : Nat} (w : Fin k → Rat)
    (v : Fin k → Fin m → Rat) (X : RatMatrix m m)
    (hw : ∀ t, 0 ≤ w t) (hX : ∀ u : Fin m → Rat, 0 ≤ quadForm X u) :
    0 ≤ matInner (weightedOuter w v) X := by
  rw [matInner_weightedOuter]
  exact sumFin_nonneg (n := k) (f := fun t => w t * quadForm X (v t))
    (fun t => Rat.mul_nonneg (hw t) (hX (v t)))

theorem ldlMatrix_eq_weightedOuter {m k : Nat} (L : Fin m → Fin k → Rat)
    (D : Fin k → Rat) :
    ldlMatrix L D = weightedOuter D (fun t i => L i t) := by
  funext i j
  unfold ldlMatrix weightedOuter
  apply sumFin_congr
  intro t
  exact rat_mul_rotate_left (L i t) (D t) (L j t)

/-! ## Farkas summation identity and main soundness theorems -/

/-- Multiplying the `L` equations by `y` and summing gives the dual pairing
with `S_b = sum_k y_k C_{b,k}` plus the free-variable stationarity pairing. -/
theorem farkas_sum_identity {B L V : Nat} {n : Fin B → Nat}
    (C : (b : Fin B) → Fin L → RatMatrix (n b) (n b))
    (F : Fin V → Fin L → Rat) (rhs : Fin L → Rat) (y : Fin L → Rat)
    (X : (b : Fin B) → RatMatrix (n b) (n b)) (z : Fin V → Rat)
    (heq : ∀ k : Fin L,
      sumFin B (fun b => matInner (C b k) (X b)) +
        sumFin V (fun vv => F vv k * z vv) = rhs k) :
    sumFin L (fun k => y k * rhs k) =
      sumFin B (fun b =>
          matInner (fun i j => sumFin L (fun k => y k * C b k i j)) (X b)) +
        sumFin V (fun vv => (sumFin L (fun k => y k * F vv k)) * z vv) := by
  have hmul : sumFin L (fun k => y k *
        (sumFin B (fun b => matInner (C b k) (X b)) +
          sumFin V (fun vv => F vv k * z vv))) =
      sumFin L (fun k => y k * rhs k) := by
    apply sumFin_congr
    intro k
    rw [heq k]
  rw [← hmul]
  have hsplit : (fun k => y k *
        (sumFin B (fun b => matInner (C b k) (X b)) +
          sumFin V (fun vv => F vv k * z vv))) =
      fun k => y k * sumFin B (fun b => matInner (C b k) (X b)) +
        y k * sumFin V (fun vv => F vv k * z vv) := by
    funext k
    rw [Rat.mul_add]
  rw [hsplit, sumFin_add]
  congr 1
  · calc
      sumFin L (fun k => y k * sumFin B (fun b => matInner (C b k) (X b)))
          = sumFin L (fun k => sumFin B (fun b => y k * matInner (C b k) (X b))) := by
              apply sumFin_congr
              intro k
              exact (sumFin_mul_left (y k)
                (fun b => matInner (C b k) (X b))).symm
      _ = sumFin B (fun b => sumFin L (fun k => y k * matInner (C b k) (X b))) := by
              exact sumFin_comm (fun k b => y k * matInner (C b k) (X b))
      _ = sumFin B (fun b =>
            matInner (fun i j => sumFin L (fun k => y k * C b k i j)) (X b)) := by
              apply sumFin_congr
              intro b
              calc
                sumFin L (fun k => y k * matInner (C b k) (X b))
                    = sumFin L (fun k =>
                        matInner (fun i j => y k * C b k i j) (X b)) := by
                        apply sumFin_congr
                        intro k
                        exact (matInner_scale_left (y k) (C b k) (X b)).symm
                _ = matInner (fun i j => sumFin L (fun k => y k * C b k i j)) (X b) := by
                        exact (matInner_sum_left
                          (fun k => fun i j => y k * C b k i j) (X b)).symm
  · calc
      sumFin L (fun k => y k * sumFin V (fun vv => F vv k * z vv))
          = sumFin L (fun k => sumFin V (fun vv => y k * (F vv k * z vv))) := by
              apply sumFin_congr
              intro k
              exact (sumFin_mul_left (y k) (fun vv => F vv k * z vv)).symm
      _ = sumFin V (fun vv => sumFin L (fun k => y k * (F vv k * z vv))) := by
              exact sumFin_comm (fun k vv => y k * (F vv k * z vv))
      _ = sumFin V (fun vv => sumFin L (fun k => (y k * F vv k) * z vv)) := by
              apply sumFin_congr
              intro vv
              apply sumFin_congr
              intro k
              exact (Rat.mul_assoc (y k) (F vv k) (z vv)).symm
      _ = sumFin V (fun vv => (sumFin L (fun k => y k * F vv k)) * z vv) := by
              apply sumFin_congr
              intro vv
              exact sumFin_mul_right (fun k => y k * F vv k) (z vv)

/-- Main soundness theorem for the `rational_farkas` infeasibility certificate
semantics, for general `B` PSD blocks with sizes `n b`, `L` equations and `V`
free variables, when each dual block `S_b = sum_k y_k C_{b,k}` is exhibited
by nonnegative weights and rational vectors (`S_b = sum_t w_{b,t} v_{b,t}
v_{b,t}^T`). -/
theorem no_feasible_of_rational_farkas {B L V : Nat} {n : Fin B → Nat}
    (C : (b : Fin B) → Fin L → RatMatrix (n b) (n b))
    (F : Fin V → Fin L → Rat) (rhs : Fin L → Rat) (y : Fin L → Rat)
    (K : Fin B → Nat)
    (w : (b : Fin B) → Fin (K b) → Rat)
    (v : (b : Fin B) → Fin (K b) → Fin (n b) → Rat)
    (hw : ∀ b t, 0 ≤ w b t)
    (hS : ∀ b i j,
      sumFin L (fun k => y k * C b k i j) =
        sumFin (K b) (fun t => w b t * (v b t i * v b t j)))
    (hstat : ∀ vv : Fin V, sumFin L (fun k => y k * F vv k) = 0)
    (hrhs : sumFin L (fun k => y k * rhs k) < 0) :
    ¬ ∃ (X : (b : Fin B) → RatMatrix (n b) (n b)) (z : Fin V → Rat),
        (∀ b u, 0 ≤ quadForm (X b) u) ∧
        (∀ k, sumFin B (fun b => matInner (C b k) (X b)) +
                sumFin V (fun vv => F vv k * z vv) = rhs k) := by
  rintro ⟨X, z, hX, heq⟩
  have hid := farkas_sum_identity C F rhs y X z heq
  have hfree : sumFin V (fun vv => (sumFin L (fun k => y k * F vv k)) * z vv) = 0 := by
    have hzero : (fun vv => (sumFin L (fun k => y k * F vv k)) * z vv) =
        fun _ => (0 : Rat) := by
      funext vv
      rw [hstat vv, Rat.zero_mul]
    rw [hzero]
    exact sumFin_zero V
  have hBlocks : 0 ≤ sumFin B (fun b =>
      matInner (fun i j => sumFin L (fun k => y k * C b k i j)) (X b)) := by
    apply sumFin_nonneg
    intro b
    have hSmat : (fun i j => sumFin L (fun k => y k * C b k i j)) =
        weightedOuter (w b) (v b) := by
      funext i j
      exact hS b i j
    rw [hSmat]
    exact matInner_weightedOuter_nonneg (w b) (v b) (X b) (hw b) (hX b)
  have hyr : sumFin L (fun k => y k * rhs k) =
      sumFin B (fun b =>
        matInner (fun i j => sumFin L (fun k => y k * C b k i j)) (X b)) := by
    rw [hid, hfree, Rat.add_zero]
  rw [← hyr] at hBlocks
  exact (Rat.not_le.mpr hrhs) hBlocks

/-- Variant of `no_feasible_of_rational_farkas` using the verifier's exact
`L diag(D) Lᵀ` PSD-factor form for every dual block `S_b`, with `D >= 0`. -/
theorem no_feasible_of_rational_farkas_ldl {B L V : Nat} {n : Fin B → Nat}
    (C : (b : Fin B) → Fin L → RatMatrix (n b) (n b))
    (F : Fin V → Fin L → Rat) (rhs : Fin L → Rat) (y : Fin L → Rat)
    (K : Fin B → Nat)
    (Lm : (b : Fin B) → Fin (n b) → Fin (K b) → Rat)
    (D : (b : Fin B) → Fin (K b) → Rat)
    (hD : ∀ b t, 0 ≤ D b t)
    (hS : ∀ b i j,
      sumFin L (fun k => y k * C b k i j) =
        sumFin (K b) (fun t => Lm b i t * D b t * Lm b j t))
    (hstat : ∀ vv : Fin V, sumFin L (fun k => y k * F vv k) = 0)
    (hrhs : sumFin L (fun k => y k * rhs k) < 0) :
    ¬ ∃ (X : (b : Fin B) → RatMatrix (n b) (n b)) (z : Fin V → Rat),
        (∀ b u, 0 ≤ quadForm (X b) u) ∧
        (∀ k, sumFin B (fun b => matInner (C b k) (X b)) +
                sumFin V (fun vv => F vv k * z vv) = rhs k) := by
  apply no_feasible_of_rational_farkas (n := n) C F rhs y K D
    (fun b t i => Lm b i t) hD
  · intro b i j
    rw [hS b i j]
    apply sumFin_congr
    intro t
    exact rat_mul_rotate_left (Lm b i t) (D b t) (Lm b j t)
  · exact hstat
  · exact hrhs

/-! ## Concrete rational test fixtures -/

theorem fin2_cases (i : Fin 2) : i = 0 ∨ i = 1 := by
  have h := i.isLt
  have hv : i.val = 0 ∨ i.val = 1 := by omega
  rcases hv with h0 | h1
  · exact Or.inl (Fin.ext h0)
  · exact Or.inr (Fin.ext h1)

theorem fin1_eq_zero (i : Fin 1) : i = 0 := by
  apply Fin.ext
  omega

/-- Fixture A: two scalar blocks `X_0, X_1 >= 0`, one free variable `z`, and
two equations
`2 X_0 + z = -2`, `3 X_1 - z = 1`.
Multiplying by `y = (1, 1)` gives `S_0 = 2 >= 0`, `S_1 = 3 >= 0`,
stationarity `1 - 1 = 0`, and `y.rhs = -1 < 0`. -/
def testN : Fin 2 → Nat := fun _ => 1

def testC : (b : Fin 2) → Fin 2 → RatMatrix (testN b) (testN b) :=
  fun b k _ _ =>
    if b = 0 then (if k = 0 then 2 else 0)
    else (if k = 0 then 0 else 3)

def testF : Fin 1 → Fin 2 → Rat := fun _ k => if k = 0 then 1 else -1
def testRhs : Fin 2 → Rat := fun k => if k = 0 then -2 else 1
def testY : Fin 2 → Rat := fun _ => 1
def testK : Fin 2 → Nat := fun _ => 1
def testW : (b : Fin 2) → Fin (testK b) → Rat :=
  fun b _ => if b = 0 then 2 else 3
def testV : (b : Fin 2) → Fin (testK b) → Fin (testN b) → Rat :=
  fun _ _ _ => 1

theorem test_hw : ∀ b t, 0 ≤ testW b t := by
  intro b t
  rcases fin2_cases b with rfl | rfl <;> decide +revert

theorem test_hS : ∀ b i j,
    sumFin 2 (fun k => testY k * testC b k i j) =
      sumFin (testK b) (fun t => testW b t * (testV b t i * testV b t j)) := by
  intro b i j
  rcases fin2_cases b with rfl | rfl <;>
    simp [sumFin, testY, testC, testK, testW, testV, Rat.add_def, Rat.mul_def] <;>
    decide +revert

theorem test_hstat : ∀ vv : Fin 1, sumFin 2 (fun k => testY k * testF vv k) = 0 := by
  intro vv
  simp [sumFin, testY, testF, Rat.add_def, Rat.mul_def]

theorem test_hrhs : sumFin 2 (fun k => testY k * testRhs k) < 0 := by
  simp [sumFin, testY, testRhs, Rat.add_def, Rat.mul_def]
  decide

theorem fixture_two_blocks_no_feasible :
    ¬ ∃ (X : (b : Fin 2) → RatMatrix (testN b) (testN b)) (z : Fin 1 → Rat),
        (∀ b u, 0 ≤ quadForm (X b) u) ∧
        (∀ k : Fin 2, sumFin 2 (fun b => matInner (testC b k) (X b)) +
            sumFin 1 (fun vv => testF vv k * z vv) = testRhs k) :=
  no_feasible_of_rational_farkas testC testF testRhs testY testK testW testV
    test_hw test_hS test_hstat test_hrhs

/-- Fixture B: one 2x2 PSD block `X`, one free variable `z`, and two equations
`<diag(2,0), X> + z = -2`, `<diag(0,3), X> - z = 1`.
The certificate `y = (1, 1)` has `S = diag(2,3)` factored as
`2 e_0 e_0^T + 3 e_1 e_1^T`, stationarity `1 - 1 = 0`, and `y.rhs = -1 < 0`. -/
def blockN : Fin 1 → Nat := fun _ => 2

def blockC : (b : Fin 1) → Fin 2 → RatMatrix (blockN b) (blockN b) :=
  fun _ k i j =>
    if k = 0 then
      (if i.val = 0 then (if j.val = 0 then 2 else 0) else 0)
    else
      (if i.val = 1 then (if j.val = 1 then 3 else 0) else 0)

def blockF : Fin 1 → Fin 2 → Rat := fun _ k => if k = 0 then 1 else -1
def blockRhs : Fin 2 → Rat := fun k => if k = 0 then -2 else 1
def blockY : Fin 2 → Rat := fun _ => 1
def blockK : Fin 1 → Nat := fun _ => 2
def blockW : (b : Fin 1) → Fin (blockK b) → Rat :=
  fun _ t => if t.val = 0 then 2 else 3
def blockV : (b : Fin 1) → Fin (blockK b) → Fin (blockN b) → Rat :=
  fun _ t i =>
    if t.val = 0 then (if i.val = 0 then 1 else 0)
    else (if i.val = 1 then 1 else 0)

theorem block_hw : ∀ b t, 0 ≤ blockW b t := by
  intro b t
  rcases fin2_cases t with rfl | rfl <;> decide +revert

theorem block_hS : ∀ b i j,
    sumFin 2 (fun k => blockY k * blockC b k i j) =
      sumFin (blockK b) (fun t => blockW b t * (blockV b t i * blockV b t j)) := by
  intro b i j
  rcases fin1_eq_zero b with rfl
  rcases fin2_cases i with rfl | rfl <;>
    rcases fin2_cases j with rfl | rfl <;>
    simp [sumFin, blockY, blockC, blockK, blockW, blockV, Rat.add_def, Rat.mul_def] <;>
    decide +revert

theorem block_hstat : ∀ vv : Fin 1, sumFin 2 (fun k => blockY k * blockF vv k) = 0 := by
  intro vv
  simp [sumFin, blockY, blockF, Rat.add_def, Rat.mul_def]

theorem block_hrhs : sumFin 2 (fun k => blockY k * blockRhs k) < 0 := by
  simp [sumFin, blockY, blockRhs, Rat.add_def, Rat.mul_def]
  decide

theorem fixture_block_no_feasible :
    ¬ ∃ (X : (b : Fin 1) → RatMatrix (blockN b) (blockN b)) (z : Fin 1 → Rat),
        (∀ b u, 0 ≤ quadForm (X b) u) ∧
        (∀ k : Fin 2, sumFin 1 (fun b => matInner (blockC b k) (X b)) +
            sumFin 1 (fun vv => blockF vv k * z vv) = blockRhs k) :=
  no_feasible_of_rational_farkas blockC blockF blockRhs blockY blockK blockW blockV
    block_hw block_hS block_hstat block_hrhs

/-- LDL-factor check of the same Fixture B certificate:
`S = diag(2,3) = I diag(2,3) Iᵀ`. -/
def blockLDL_L : (b : Fin 1) → Fin (blockN b) → Fin (blockK b) → Rat :=
  fun _ i j => if i.val = j.val then 1 else 0

def blockLDL_D : (b : Fin 1) → Fin (blockK b) → Rat :=
  fun _ t => if t.val = 0 then 2 else 3

theorem block_hD : ∀ b t, 0 ≤ blockLDL_D b t := by
  intro b t
  rcases fin2_cases t with rfl | rfl <;> decide +revert

theorem block_hS_ldl : ∀ b i j,
    sumFin 2 (fun k => blockY k * blockC b k i j) =
      sumFin (blockK b) (fun t => blockLDL_L b i t * blockLDL_D b t * blockLDL_L b j t) := by
  intro b i j
  rcases fin1_eq_zero b with rfl
  rcases fin2_cases i with rfl | rfl <;>
    rcases fin2_cases j with rfl | rfl <;>
    simp [sumFin, blockY, blockC, blockK, blockLDL_L, blockLDL_D, Rat.add_def, Rat.mul_def] <;>
    decide +revert

theorem fixture_block_no_feasible_ldl :
    ¬ ∃ (X : (b : Fin 1) → RatMatrix (blockN b) (blockN b)) (z : Fin 1 → Rat),
        (∀ b u, 0 ≤ quadForm (X b) u) ∧
        (∀ k : Fin 2, sumFin 1 (fun b => matInner (blockC b k) (X b)) +
            sumFin 1 (fun vv => blockF vv k * z vv) = blockRhs k) :=
  no_feasible_of_rational_farkas_ldl blockC blockF blockRhs blockY blockK
    blockLDL_L blockLDL_D block_hD block_hS_ldl block_hstat block_hrhs

end Pod5

#print axioms Pod5.sumFin_congr
#print axioms Pod5.sumFin_zero
#print axioms Pod5.sumFin_add
#print axioms Pod5.sumFin_mul_left
#print axioms Pod5.sumFin_mul_right
#print axioms Pod5.sumFin_comm
#print axioms Pod5.sumFin_comm3
#print axioms Pod5.sumFin_nonneg
#print axioms Pod5.sum_nonneg_contradiction
#print axioms Pod5.rat_mul_three_swap
#print axioms Pod5.rat_mul_rotate_left
#print axioms Pod5.matInner_comm
#print axioms Pod5.matInner_outer_eq_quadForm
#print axioms Pod5.matInner_scale_left
#print axioms Pod5.matInner_sum_left
#print axioms Pod5.matInner_weightedOuter
#print axioms Pod5.matInner_weightedOuter_nonneg
#print axioms Pod5.ldlMatrix_eq_weightedOuter
#print axioms Pod5.farkas_sum_identity
#print axioms Pod5.no_feasible_of_rational_farkas
#print axioms Pod5.no_feasible_of_rational_farkas_ldl
#print axioms Pod5.fin2_cases
#print axioms Pod5.fin1_eq_zero
#print axioms Pod5.test_hw
#print axioms Pod5.test_hS
#print axioms Pod5.test_hstat
#print axioms Pod5.test_hrhs
#print axioms Pod5.fixture_two_blocks_no_feasible
#print axioms Pod5.block_hw
#print axioms Pod5.block_hS
#print axioms Pod5.block_hstat
#print axioms Pod5.block_hrhs
#print axioms Pod5.fixture_block_no_feasible
#print axioms Pod5.block_hD
#print axioms Pod5.block_hS_ldl
#print axioms Pod5.fixture_block_no_feasible_ldl

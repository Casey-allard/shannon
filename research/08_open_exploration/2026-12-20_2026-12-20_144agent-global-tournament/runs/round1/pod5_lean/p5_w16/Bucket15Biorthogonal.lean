/-!
# Bucket 15: Biorthogonal Lovasz Collapse Lemma (Standalone Pure Lean 4.32.2)

Zero external imports (Lean core / `Init` only), zero `sorry`, zero axioms beyond
standard Lean kernel axioms.

## Context
Master Obstruction Map (2026-12-20), Bucket 15:
"Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz" (`exp107`).
For biorthogonal handle pairs `(u_k, v_k)` satisfying `<u_k, v_k> = 1` and
`||u_k||^2 * ||v_k||^2 <= 1`, Cauchy-Schwarz equality forces exact
proportionality `u_{k,i} * v_{k,j} = u_{k,j} * v_{k,i}` and collapses the
entire representation to symmetric Lovasz orthogonal handles.

## Contents
1. `Bucket15.IntVec`: exact Lagrange identity over `Int`, Cauchy-Schwarz,
   proportionality collapse, scalar identity `u_i = ||u||^2 * v_i`, integer
   unit collapse `||u||^2 = 1 /\ ||v||^2 = 1 /\ u_i = v_i`, non-edge
   orthogonality collapse, and direct `||u - v||^2` characterization.
2. `Bucket15.NatVec`: corollary lifting `Nat` vectors into `Int`.
3. `Bucket15.RatVec`: exact Lagrange identity over `Rat`, Cauchy-Schwarz,
   proportionality collapse `u_i * v_j = u_j * v_i`, positive norm and exact
   scaling `v_i = (||u||^2)^{-1} * u_i` (allowing arbitrary `||u||^2 = a > 0`,
   `||v||^2 = 1/a`), symmetric unit-handle equality when `||u||^2 = ||v||^2`,
   full graph-level `BiorthogonalRep` collapse to a symmetric orthogonal
   representation with exact umbrella invariance
   `<c, u_k> * <c, v_k> = (||u_k||^2)^{-1} * <c, u_k>^2`, and Bessel's
   inequality on independent sets (locking the handle objective to Lovasz
   `vartheta`).
4. `Bucket15.Examples`: kernel-checked witness of proportional non-equal
   rational handles `u = (2, 1), v = (2/5, 1/5)` and strict non-collapse
   counterexample `u = (1, 1), v = (1, 0)` when `||u||^2 * ||v||^2 = 2 > 1`.

## Scope & Honesty
This is a formal **collapse / barrier lemma** confirming Bucket 15's exact kill
of bounded biorthogonal Lovasz handles as a route below `vartheta(C_7)`. It
does NOT prove any new upper bound below `vartheta(C_7) = 3.3176672073940954`.
-/

namespace Bucket15

/-! ## Part 1: Abstract `Int` Vector Model -/

namespace IntVec

/-- Sum of `f 0 + f 1 + ... + f (n - 1)` in `Int`. -/
def sumNat (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => sumNat f n + f n

/-- Standard inner product `<u, v>` over the first `n` coordinates. -/
def dot (u v : Nat → Int) (n : Nat) : Int :=
  sumNat (fun i => u i * v i) n

/-- Squared Euclidean norm `||u||^2 = <u, u>`. -/
def normSq (u : Nat → Int) (n : Nat) : Int :=
  dot u u n

/-- 2x2 minor (wedge component) `u_i v_j - u_j v_i`. -/
def wedge (u v : Nat → Int) (i j : Nat) : Int :=
  u i * v j - u j * v i

/-- Sum of squared 2x2 minors `sum_{0 <= i < j < n} (u_i v_j - u_j v_i)^2`. -/
def lagrangeRHS (u v : Nat → Int) : Nat → Int
  | 0 => 0
  | n + 1 => lagrangeRHS u v n + sumNat (fun i => wedge u v i n * wedge u v i n) n

theorem sumNat_congr {f g : Nat → Int} {n : Nat} (h : ∀ i, i < n → f i = g i) :
    sumNat f n = sumNat g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumNat]
    rw [ih (fun i hi => h i (Nat.lt_trans hi (Nat.lt_succ_self n))),
        h n (Nat.lt_succ_self n)]

theorem sumNat_add (f g : Nat → Int) (n : Nat) :
    sumNat (fun i => f i + g i) n = sumNat f n + sumNat g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumNat, ih]
    omega

theorem sumNat_sub (f g : Nat → Int) (n : Nat) :
    sumNat (fun i => f i - g i) n = sumNat f n - sumNat g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumNat, ih]
    omega

theorem sumNat_mul_left (c : Int) (f : Nat → Int) (n : Nat) :
    sumNat (fun i => c * f i) n = c * sumNat f n := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp only [sumNat, ih, Int.mul_add]

theorem sumNat_mul_right (f : Nat → Int) (c : Int) (n : Nat) :
    sumNat (fun i => f i * c) n = sumNat f n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp only [sumNat, ih, Int.add_mul]

theorem sumNat_zero (n : Nat) : sumNat (fun _ => (0 : Int)) n = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumNat, ih]

theorem sumNat_nonneg {f : Nat → Int} {n : Nat} (h : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumNat f n := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    have h1 := ih (fun i hi => h i (Nat.lt_trans hi (Nat.lt_succ_self n)))
    have h2 := h n (Nat.lt_succ_self n)
    simp only [sumNat]
    omega

theorem sumNat_eq_zero_iff {f : Nat → Int} {n : Nat} (h : ∀ i, i < n → 0 ≤ f i) :
    sumNat f n = 0 ↔ ∀ i, i < n → f i = 0 := by
  induction n with
  | zero =>
    constructor
    · intro _ i hi; cases hi
    · intro _; rfl
  | succ n ih =>
    have hpre : ∀ i, i < n → 0 ≤ f i :=
      fun i hi => h i (Nat.lt_trans hi (Nat.lt_succ_self n))
    have hs : 0 ≤ sumNat f n := sumNat_nonneg hpre
    have hn : 0 ≤ f n := h n (Nat.lt_succ_self n)
    constructor
    · intro heq i hi
      simp only [sumNat] at heq
      have hsn : sumNat f n = 0 := by omega
      have hfn : f n = 0 := by omega
      by_cases hlt : i < n
      · exact (ih hpre).mp hsn i hlt
      · have : i = n := by omega
        subst this; exact hfn
    · intro hall
      simp only [sumNat]
      have h1 : sumNat f n = 0 := (ih hpre).mpr (fun i hi => hall i (Nat.lt_trans hi (Nat.lt_succ_self n)))
      have h2 : f n = 0 := hall n (Nat.lt_succ_self n)
      omega

theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hnx hnx
    rw [Int.neg_mul_neg] at hmul
    exact hmul

theorem sq_eq_zero_iff (x : Int) : x * x = 0 ↔ x = 0 := by
  constructor
  · intro h
    cases Int.mul_eq_zero.mp h with
    | inl h1 => exact h1
    | inr h2 => exact h2
  · intro h; simp [h]

theorem dot_comm (u v : Nat → Int) (n : Nat) : dot u v n = dot v u n := by
  apply sumNat_congr
  intro i _
  exact Int.mul_comm (u i) (v i)

theorem normSq_nonneg (u : Nat → Int) (n : Nat) : 0 ≤ normSq u n :=
  sumNat_nonneg (fun i _ => sq_nonneg (u i))

theorem wedge_self (u v : Nat → Int) (i : Nat) : wedge u v i i = 0 := by
  simp [wedge]

theorem wedge_swap (u v : Nat → Int) (i j : Nat) : wedge u v j i = -wedge u v i j := by
  simp only [wedge]
  omega

theorem wedge_sq_nonneg (u v : Nat → Int) (i j : Nat) :
    0 ≤ wedge u v i j * wedge u v i j :=
  sq_nonneg (wedge u v i j)

private theorem lagrange_step_term (a b c d : Int) :
    a * a * (d * d) + b * b * (c * c) - 2 * (a * b * (c * d)) =
      (a * d - c * b) * (a * d - c * b) := by
  have h1 : (a * d - c * b) * (a * d - c * b) =
      (a * d) * (a * d) - (a * d) * (c * b) - (c * b) * (a * d) + (c * b) * (c * b) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    omega
  have h2 : (a * d) * (a * d) = a * a * (d * d) := by
    calc (a * d) * (a * d) = a * (d * (a * d)) := Int.mul_assoc a d (a * d)
      _ = a * ((d * a) * d) := by rw [← Int.mul_assoc d a d]
      _ = a * ((a * d) * d) := by rw [Int.mul_comm d a]
      _ = a * (a * (d * d)) := by rw [Int.mul_assoc a d d]
      _ = (a * a) * (d * d) := by rw [← Int.mul_assoc a a (d * d)]
  have h3 : (c * b) * (c * b) = b * b * (c * c) := by
    calc (c * b) * (c * b) = b * (c * (b * c)) := by
          rw [Int.mul_comm c b, Int.mul_assoc b c (b * c)]
      _ = b * ((c * b) * c) := by rw [← Int.mul_assoc c b c]
      _ = b * ((b * c) * c) := by rw [Int.mul_comm c b]
      _ = b * (b * (c * c)) := by rw [Int.mul_assoc b c c]
      _ = (b * b) * (c * c) := by rw [← Int.mul_assoc b b (c * c)]
  have h4 : (a * d) * (c * b) = a * b * (c * d) := by
    calc (a * d) * (c * b) = a * (d * (c * b)) := Int.mul_assoc a d (c * b)
      _ = a * (d * (b * c)) := by rw [Int.mul_comm c b]
      _ = a * ((d * b) * c) := by rw [← Int.mul_assoc d b c]
      _ = a * ((b * d) * c) := by rw [Int.mul_comm d b]
      _ = a * (b * (d * c)) := by rw [Int.mul_assoc b d c]
      _ = a * (b * (c * d)) := by rw [Int.mul_comm d c]
      _ = (a * b) * (c * d) := by rw [← Int.mul_assoc a b (c * d)]
  have h5 : (c * b) * (a * d) = a * b * (c * d) := by
    rw [Int.mul_comm (c * b) (a * d), h4]
  omega

/-- Exact Lagrange identity over `Int`:
    `||u||^2 * ||v||^2 - <u, v>^2 = sum_{0 <= i < j < n} (u_i v_j - u_j v_i)^2`. -/
theorem lagrange_identity (u v : Nat → Int) (n : Nat) :
    normSq u n * normSq v n - dot u v n * dot u v n = lagrangeRHS u v n := by
  induction n with
  | zero =>
    simp [normSq, dot, sumNat, lagrangeRHS]
  | succ n ih =>
    have hstep :
        normSq u n * (v n * v n) + normSq v n * (u n * u n) - 2 * (dot u v n * (u n * v n)) =
          sumNat (fun i => wedge u v i n * wedge u v i n) n := by
      unfold normSq dot
      rw [← sumNat_mul_right (fun i => u i * u i) (v n * v n) n,
          ← sumNat_mul_right (fun i => v i * v i) (u n * u n) n,
          ← sumNat_mul_right (fun i => u i * v i) (u n * v n) n,
          ← sumNat_mul_left 2 (fun i => u i * v i * (u n * v n)) n,
          ← sumNat_add, ← sumNat_sub]
      apply sumNat_congr
      intro i _
      exact lagrange_step_term (u i) (v i) (u n) (v n)
    have hexpand :
        (normSq u n + u n * u n) * (normSq v n + v n * v n) -
          (dot u v n + u n * v n) * (dot u v n + u n * v n) =
        (normSq u n * normSq v n - dot u v n * dot u v n) +
          (normSq u n * (v n * v n) + normSq v n * (u n * u n) - 2 * (dot u v n * (u n * v n))) := by
      have hm1 : (normSq u n + u n * u n) * (normSq v n + v n * v n) =
          normSq u n * normSq v n + normSq u n * (v n * v n) +
            (u n * u n) * normSq v n + (u n * u n) * (v n * v n) := by
        rw [Int.add_mul, Int.mul_add, Int.mul_add]
        omega
      have hm2 : (dot u v n + u n * v n) * (dot u v n + u n * v n) =
          dot u v n * dot u v n + dot u v n * (u n * v n) +
            (u n * v n) * dot u v n + (u n * v n) * (u n * v n) := by
        rw [Int.add_mul, Int.mul_add, Int.mul_add]
        omega
      have hcomm1 : (u n * u n) * normSq v n = normSq v n * (u n * u n) :=
        Int.mul_comm _ _
      have hcomm2 : (u n * v n) * dot u v n = dot u v n * (u n * v n) :=
        Int.mul_comm _ _
      have hdiag : (u n * u n) * (v n * v n) = (u n * v n) * (u n * v n) := by
        calc (u n * u n) * (v n * v n) = u n * (u n * (v n * v n)) := Int.mul_assoc _ _ _
          _ = u n * ((u n * v n) * v n) := by rw [← Int.mul_assoc (u n) (v n) (v n)]
          _ = u n * (v n * (u n * v n)) := by rw [Int.mul_comm (u n * v n) (v n)]
          _ = (u n * v n) * (u n * v n) := by rw [← Int.mul_assoc (u n) (v n) (u n * v n)]
      omega
    simp only [normSq, dot, sumNat, lagrangeRHS] at *
    rw [hexpand, ih, hstep]

theorem lagrangeRHS_nonneg (u v : Nat → Int) (n : Nat) :
    0 ≤ lagrangeRHS u v n := by
  induction n with
  | zero => simp [lagrangeRHS]
  | succ n ih =>
    simp only [lagrangeRHS]
    have hsum : 0 ≤ sumNat (fun i => wedge u v i n * wedge u v i n) n :=
      sumNat_nonneg (fun i _ => wedge_sq_nonneg u v i n)
    omega

/-- Cauchy-Schwarz inequality over `Int`. -/
theorem cauchy_schwarz_int (u v : Nat → Int) (n : Nat) :
    dot u v n * dot u v n ≤ normSq u n * normSq v n := by
  have hlag := lagrange_identity u v n
  have hnn := lagrangeRHS_nonneg u v n
  omega

theorem lagrangeRHS_eq_zero_iff (u v : Nat → Int) (n : Nat) :
    lagrangeRHS u v n = 0 ↔ ∀ i j, i < j → j < n → wedge u v i j = 0 := by
  induction n with
  | zero =>
    constructor
    · intro _ i j _ hj; cases hj
    · intro _; rfl
  | succ n ih =>
    have hpre : 0 ≤ lagrangeRHS u v n := lagrangeRHS_nonneg u v n
    have hsum_nn : 0 ≤ sumNat (fun i => wedge u v i n * wedge u v i n) n :=
      sumNat_nonneg (fun i _ => wedge_sq_nonneg u v i n)
    constructor
    · intro heq i j hij hjn
      simp only [lagrangeRHS] at heq
      have h1 : lagrangeRHS u v n = 0 := by omega
      have h2 : sumNat (fun k => wedge u v k n * wedge u v k n) n = 0 := by omega
      by_cases hlt : j < n
      · exact ih.mp h1 i j hij hlt
      · have hj_eq : j = n := by omega
        have hi_lt : i < n := hj_eq ▸ hij
        have hsq := (sumNat_eq_zero_iff (fun k _ => wedge_sq_nonneg u v k n)).mp h2 i hi_lt
        rw [hj_eq]
        exact (sq_eq_zero_iff _).mp hsq
    · intro hall
      simp only [lagrangeRHS]
      have h1 : lagrangeRHS u v n = 0 :=
        ih.mpr (fun i j hij hjn => hall i j hij (Nat.lt_trans hjn (Nat.lt_succ_self n)))
      have h2 : sumNat (fun i => wedge u v i n * wedge u v i n) n = 0 :=
        (sumNat_eq_zero_iff (fun i _ => wedge_sq_nonneg u v i n)).mpr (fun i hi => by
          rw [hall i n hi (Nat.lt_succ_self n)]; simp)
      omega

/-- Extend vanishing of `u_i v_j - u_j v_i` from `i < j < n` to all pairs `i, j < n`. -/
theorem proportional_of_lagrangeRHS_zero {u v : Nat → Int} {n : Nat}
    (h : lagrangeRHS u v n = 0) :
    ∀ i j, i < n → j < n → u i * v j = u j * v i := by
  have hw := (lagrangeRHS_eq_zero_iff u v n).mp h
  intro i j hi hj
  by_cases hlt : i < j
  · have := hw i j hlt hj
    simp only [wedge] at this
    omega
  · by_cases hgt : j < i
    · have := hw j i hgt hi
      simp only [wedge] at this
      omega
    · have heq : i = j := by omega
      subst heq; rfl

/-- Universal scalar proportionality identity: if `u_i v_j = u_j v_i` for all `i, j < n`,
    then `u_i * <u, v> = ||u||^2 * v_i` for every `i < n`. -/
theorem mul_dot_eq_normSq_mul {u v : Nat → Int} {n : Nat}
    (hprop : ∀ i j, i < n → j < n → u i * v j = u j * v i) :
    ∀ i, i < n → u i * dot u v n = normSq u n * v i := by
  intro i hi
  unfold normSq dot
  rw [← sumNat_mul_left (u i) (fun j => u j * v j) n,
      ← sumNat_mul_right (fun j => u j * u j) (v i) n]
  apply sumNat_congr
  intro j hj
  calc u i * (u j * v j) = (u i * u j) * v j := by rw [← Int.mul_assoc]
    _ = (u j * u i) * v j := by rw [Int.mul_comm (u i) (u j)]
    _ = u j * (u i * v j) := by rw [Int.mul_assoc]
    _ = u j * (u j * v i) := by rw [hprop i j hi hj]
    _ = (u j * u j) * v i := by rw [← Int.mul_assoc]

/-- Direct norm-squared difference identity: `||u - v||^2 = ||u||^2 + ||v||^2 - 2 <u, v>`. -/
theorem normSq_sub (u v : Nat → Int) (n : Nat) :
    normSq (fun i => u i - v i) n = normSq u n + normSq v n - 2 * dot u v n := by
  unfold normSq dot
  rw [← sumNat_mul_left 2 (fun i => u i * v i) n, ← sumNat_add, ← sumNat_sub]
  apply sumNat_congr
  intro i _
  dsimp only
  have h1 : (u i - v i) * (u i - v i) =
      u i * u i - u i * v i - v i * u i + v i * v i := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have h2 : v i * u i = u i * v i := Int.mul_comm (v i) (u i)
  omega

/-- **Biorthogonal Lovasz Collapse Lemma (`Int`)**:
    `<u, v> = 1` and `||u||^2 * ||v||^2 <= 1` force:
    1. Exact Cauchy-Schwarz tightness `||u||^2 * ||v||^2 = 1`,
    2. Vanishing Lagrange residual `lagrangeRHS u v n = 0`,
    3. Exact proportionality `u_i * v_j = u_j * v_i` for all `i, j < n`,
    4. Exact unit-handle collapse `||u||^2 = 1`, `||v||^2 = 1`, and `u_i = v_i`. -/
theorem biorthogonal_collapse_int {u v : Nat → Int} {n : Nat}
    (hdot : dot u v n = 1) (hbound : normSq u n * normSq v n ≤ 1) :
    normSq u n * normSq v n = 1 ∧
    lagrangeRHS u v n = 0 ∧
    (∀ i j, i < n → j < n → u i * v j = u j * v i) ∧
    (normSq u n = 1 ∧ normSq v n = 1) ∧
    (∀ i, i < n → u i = v i) := by
  have hcs := cauchy_schwarz_int u v n
  rw [hdot] at hcs
  have htight : normSq u n * normSq v n = 1 := by omega
  have hlag : lagrangeRHS u v n = 0 := by
    have := lagrange_identity u v n
    rw [hdot, htight] at this
    omega
  have hprop := proportional_of_lagrangeRHS_zero hlag
  have hnu_nn : 0 ≤ normSq u n := normSq_nonneg u n
  have hnv_nn : 0 ≤ normSq v n := normSq_nonneg v n
  have hunits : normSq u n = 1 ∧ normSq v n = 1 := by
    by_cases h1 : normSq u n = 0
    · rw [h1] at htight; simp at htight
    · by_cases h2 : normSq u n = 1
      · rw [h2] at htight; exact ⟨h2, by omega⟩
      · have hge2 : 2 ≤ normSq u n := by omega
        by_cases hv0 : normSq v n = 0
        · rw [hv0] at htight; simp at htight
        · have hvge1 : 1 ≤ normSq v n := by omega
          have : 2 ≤ normSq u n * normSq v n := by
            calc (2 : Int) = 2 * 1 := by decide
              _ ≤ normSq u n * normSq v n := Int.mul_le_mul hge2 hvge1 (by decide) (by omega)
          omega
  have heq_vec : ∀ i, i < n → u i = v i := by
    intro i hi
    have hmul := mul_dot_eq_normSq_mul hprop i hi
    rw [hdot, hunits.1] at hmul
    simpa using hmul
  exact ⟨htight, hlag, hprop, hunits, heq_vec⟩

/-- Corollary: under the `Int` biorthogonal hypothesis, any non-edge orthogonality
    `<u, w> = 0` equals `<v, w> = 0` (exact symmetric Lovasz orthogonality). -/
theorem biorthogonal_nonedge_collapse_int {u v w : Nat → Int} {n : Nat}
    (hdot : dot u v n = 1) (hbound : normSq u n * normSq v n ≤ 1) :
    dot u w n = dot v w n := by
  have heq := (biorthogonal_collapse_int hdot hbound).2.2.2.2
  apply sumNat_congr
  intro i hi
  rw [heq i hi]

end IntVec

/-! ## Part 2: `Nat` Vector Model Corollary -/

namespace NatVec

def sumNat (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumNat f n + f n

def dot (u v : Nat → Nat) (n : Nat) : Nat :=
  sumNat (fun i => u i * v i) n

def normSq (u : Nat → Nat) (n : Nat) : Nat :=
  dot u u n

private theorem cast_sumNat (f : Nat → Nat) (n : Nat) :
    (sumNat f n : Int) = IntVec.sumNat (fun i => (f i : Int)) n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumNat, IntVec.sumNat, Int.natCast_add, ih]

private theorem cast_dot (u v : Nat → Nat) (n : Nat) :
    (dot u v n : Int) = IntVec.dot (fun i => (u i : Int)) (fun i => (v i : Int)) n := by
  unfold dot IntVec.dot
  rw [cast_sumNat]
  apply IntVec.sumNat_congr
  intro i _
  simp [Int.natCast_mul]

private theorem cast_normSq (u : Nat → Nat) (n : Nat) :
    (normSq u n : Int) = IntVec.normSq (fun i => (u i : Int)) n :=
  cast_dot u u n

/-- Exact Lagrange identity for `Nat` vectors (with `Int` squared minors). -/
theorem lagrange_identity_nat (u v : Nat → Nat) (n : Nat) :
    (normSq u n * normSq v n : Int) - (dot u v n * dot u v n : Int) =
      IntVec.lagrangeRHS (fun i => (u i : Int)) (fun i => (v i : Int)) n := by
  have h := IntVec.lagrange_identity (fun i => (u i : Int)) (fun i => (v i : Int)) n
  rw [← cast_normSq u n, ← cast_normSq v n, ← cast_dot u v n] at h
  exact h

/-- Biorthogonal collapse lemma for `Nat` vectors. -/
theorem biorthogonal_collapse_nat {u v : Nat → Nat} {n : Nat}
    (hdot : dot u v n = 1) (hbound : normSq u n * normSq v n ≤ 1) :
    normSq u n * normSq v n = 1 ∧
    (∀ i j, i < n → j < n → u i * v j = u j * v i) ∧
    (∀ i, i < n → u i = v i) := by
  have hdot' : IntVec.dot (fun i => (u i : Int)) (fun i => (v i : Int)) n = 1 := by
    rw [← cast_dot u v n, hdot]; rfl
  have hbound' : IntVec.normSq (fun i => (u i : Int)) n * IntVec.normSq (fun i => (v i : Int)) n ≤ 1 := by
    rw [← cast_normSq u n, ← cast_normSq v n]
    exact_mod_cast hbound
  have ⟨htight, _, hprop, _, heq⟩ := IntVec.biorthogonal_collapse_int hdot' hbound'
  refine ⟨?_, ?_, ?_⟩
  · rw [← cast_normSq u n, ← cast_normSq v n] at htight
    exact_mod_cast htight
  · intro i j hi hj
    have := hprop i j hi hj
    exact_mod_cast this
  · intro i hi
    have := heq i hi
    exact_mod_cast this

end NatVec

/-! ## Part 3: Abstract `Rat` Vector Model (Full Scaled Lovasz Handle Collapse) -/

namespace RatVec

def sumNat (f : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n + 1 => sumNat f n + f n

def dot (u v : Nat → Rat) (n : Nat) : Rat :=
  sumNat (fun i => u i * v i) n

def normSq (u : Nat → Rat) (n : Nat) : Rat :=
  dot u u n

def wedge (u v : Nat → Rat) (i j : Nat) : Rat :=
  u i * v j - u j * v i

def lagrangeRHS (u v : Nat → Rat) : Nat → Rat
  | 0 => 0
  | n + 1 => lagrangeRHS u v n + sumNat (fun i => wedge u v i n * wedge u v i n) n

private theorem rat_sub_mul (a b c : Rat) : (a - b) * c = a * c - b * c := by
  rw [Rat.sub_eq_add_neg, Rat.add_mul, Rat.neg_mul, ← Rat.sub_eq_add_neg]

private theorem rat_mul_sub (a b c : Rat) : a * (b - c) = a * b - a * c := by
  rw [Rat.sub_eq_add_neg, Rat.mul_add, Rat.mul_neg, ← Rat.sub_eq_add_neg]

private theorem rat_neg_mul_neg (a b : Rat) : (-a) * (-b) = a * b := by
  rw [Rat.neg_mul, Rat.mul_neg, Rat.neg_neg]

private theorem rat_sub_zero (a : Rat) : a - 0 = a := by
  rw [Rat.sub_eq_add_neg, Rat.neg_zero, Rat.add_zero]

private theorem rat_add_sub_cancel_right (a b : Rat) : a + b - b = a := by
  rw [Rat.sub_eq_add_neg, Rat.add_assoc, Rat.add_neg_cancel, Rat.add_zero]

private theorem rat_add_comm_left (a b c : Rat) : a + (b + c) = b + (a + c) := by
  rw [← Rat.add_assoc, Rat.add_comm a b, Rat.add_assoc]

private theorem rat_two_eq : (2 : Rat) = 1 + 1 := by
  show ((2 : Nat) : Rat) = ((1 : Nat) : Rat) + ((1 : Nat) : Rat)
  rw [← Rat.natCast_add]

theorem rat_five_eq : (5 : Rat) = (2 * 2) + 1 := by
  show ((5 : Nat) : Rat) = ((2 : Nat) : Rat) * ((2 : Nat) : Rat) + ((1 : Nat) : Rat)
  rw [← Rat.natCast_mul, ← Rat.natCast_add]

private theorem rat_one_ne_zero : (1 : Rat) ≠ 0 := by
  intro h
  have := congrArg Rat.num h
  simp at this

theorem rat_five_ne_zero : (5 : Rat) ≠ 0 := by
  intro h
  have := congrArg Rat.num h
  simp at this

private theorem rat_inv_one : (1 : Rat)⁻¹ = 1 := by
  calc (1 : Rat)⁻¹ = 1 * (1 : Rat)⁻¹ := by rw [Rat.one_mul]
    _ = 1 := Rat.mul_inv_cancel 1 rat_one_ne_zero

private theorem rat_zero_lt_one : (0 : Rat) < 1 := by
  have h01 : (0 : Rat) ≤ 1 := by
    have : ((0 : Nat) : Rat) ≤ ((1 : Nat) : Rat) := by
      exact Rat.natCast_le_natCast.mpr (Nat.zero_le 1)
    exact this
  exact Rat.lt_of_le_of_ne h01 (Ne.symm rat_one_ne_zero)

private theorem rat_sub_eq_zero_of_eq {a b : Rat} (h : a = b) : a - b = 0 := by
  rw [h, Rat.sub_eq_add_neg, Rat.add_neg_cancel]

private theorem rat_eq_of_sub_eq_zero {a b : Rat} (h : a - b = 0) : a = b := by
  calc a = a + 0 := by rw [Rat.add_zero]
    _ = a + (b + -b) := by rw [Rat.add_neg_cancel]
    _ = (a + -b) + b := by
        rw [Rat.add_comm b (-b), ← Rat.add_assoc]
    _ = (a - b) + b := by rw [← Rat.sub_eq_add_neg]
    _ = 0 + b := by rw [h]
    _ = b := by rw [Rat.zero_add]

private theorem rat_le_of_sub_nonneg {a b : Rat} (h : 0 ≤ a - b) : b ≤ a := by
  have h' : 0 + b ≤ (a - b) + b := (Rat.add_le_add_right (c := b)).mpr h
  rw [Rat.zero_add, Rat.sub_eq_add_neg, Rat.add_assoc, Rat.neg_add_cancel, Rat.add_zero] at h'
  exact h'

private theorem rat_add_eq_zero_of_nonneg {a b : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a + b = 0) : a = 0 ∧ b = 0 := by
  have ha_le : a ≤ 0 := by
    have h' : a + 0 ≤ a + b := (Rat.add_le_add_left (c := a)).mpr hb
    rw [Rat.add_zero, h] at h'
    exact h'
  have hb_le : b ≤ 0 := by
    have h' : 0 + b ≤ a + b := (Rat.add_le_add_right (c := b)).mpr ha
    rw [Rat.zero_add, h] at h'
    exact h'
  exact ⟨Rat.le_antisymm ha_le ha, Rat.le_antisymm hb_le hb⟩

private theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Rat.mul_nonneg hx hx
  · have hlt : x < 0 := Rat.not_le.mp hx
    have hnx : 0 ≤ -x := by
      have h' : x + -x ≤ 0 + -x := (Rat.add_le_add_right (c := -x)).mpr (Rat.le_of_lt hlt)
      rw [Rat.zero_add, Rat.add_neg_cancel] at h'
      exact h'
    have hmul : 0 ≤ (-x) * (-x) := Rat.mul_nonneg hnx hnx
    rw [rat_neg_mul_neg] at hmul
    exact hmul

private theorem rat_mul_eq_zero_of_ne_left {a b : Rat} (ha : a ≠ 0) (h : a * b = 0) : b = 0 := by
  calc b = 1 * b := by rw [Rat.one_mul]
    _ = (a⁻¹ * a) * b := by rw [Rat.inv_mul_cancel a ha]
    _ = a⁻¹ * (a * b) := by rw [Rat.mul_assoc]
    _ = a⁻¹ * 0 := by rw [h]
    _ = 0 := by rw [Rat.mul_zero]

private theorem rat_sq_eq_zero_iff (x : Rat) : x * x = 0 ↔ x = 0 := by
  constructor
  · intro h
    by_cases hx : x = 0
    · exact hx
    · exact rat_mul_eq_zero_of_ne_left hx h
  · intro h; simp [h]

theorem sumNat_congr {f g : Nat → Rat} {n : Nat} (h : ∀ i, i < n → f i = g i) :
    sumNat f n = sumNat g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumNat]
    rw [ih (fun i hi => h i (Nat.lt_trans hi (Nat.lt_succ_self n))),
        h n (Nat.lt_succ_self n)]

theorem sumNat_add (f g : Nat → Rat) (n : Nat) :
    sumNat (fun i => f i + g i) n = sumNat f n + sumNat g n := by
  induction n with
  | zero => simp [sumNat, Rat.add_zero]
  | succ n ih =>
    simp only [sumNat, ih]
    calc (sumNat f n + sumNat g n) + (f n + g n)
        = sumNat f n + (sumNat g n + (f n + g n)) := Rat.add_assoc _ _ _
      _ = sumNat f n + ((sumNat g n + f n) + g n) := by rw [← Rat.add_assoc (sumNat g n)]
      _ = sumNat f n + ((f n + sumNat g n) + g n) := by rw [Rat.add_comm (sumNat g n) (f n)]
      _ = sumNat f n + (f n + (sumNat g n + g n)) := by rw [Rat.add_assoc (f n)]
      _ = (sumNat f n + f n) + (sumNat g n + g n) := by rw [← Rat.add_assoc (sumNat f n)]

theorem sumNat_neg (f : Nat → Rat) (n : Nat) :
    sumNat (fun i => -f i) n = -sumNat f n := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp only [sumNat, ih, Rat.neg_add]

theorem sumNat_sub (f g : Nat → Rat) (n : Nat) :
    sumNat (fun i => f i - g i) n = sumNat f n - sumNat g n := by
  simp only [Rat.sub_eq_add_neg, sumNat_add, sumNat_neg]

theorem sumNat_mul_left (c : Rat) (f : Nat → Rat) (n : Nat) :
    sumNat (fun i => c * f i) n = c * sumNat f n := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp only [sumNat, ih, Rat.mul_add]

theorem sumNat_mul_right (f : Nat → Rat) (c : Rat) (n : Nat) :
    sumNat (fun i => f i * c) n = sumNat f n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp only [sumNat, ih, Rat.add_mul]

theorem sumNat_zero (n : Nat) : sumNat (fun _ => (0 : Rat)) n = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumNat, ih, Rat.add_zero]

theorem sumNat_nonneg {f : Nat → Rat} {n : Nat} (h : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumNat f n := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp only [sumNat]
    exact Rat.add_nonneg
      (ih (fun i hi => h i (Nat.lt_trans hi (Nat.lt_succ_self n))))
      (h n (Nat.lt_succ_self n))

theorem sumNat_eq_zero_iff {f : Nat → Rat} {n : Nat} (h : ∀ i, i < n → 0 ≤ f i) :
    sumNat f n = 0 ↔ ∀ i, i < n → f i = 0 := by
  induction n with
  | zero =>
    constructor
    · intro _ i hi; cases hi
    · intro _; rfl
  | succ n ih =>
    have hpre : ∀ i, i < n → 0 ≤ f i :=
      fun i hi => h i (Nat.lt_trans hi (Nat.lt_succ_self n))
    have hs : 0 ≤ sumNat f n := sumNat_nonneg hpre
    have hn : 0 ≤ f n := h n (Nat.lt_succ_self n)
    constructor
    · intro heq i hi
      simp only [sumNat] at heq
      have ⟨hsn, hfn⟩ := rat_add_eq_zero_of_nonneg hs hn heq
      by_cases hlt : i < n
      · exact (ih hpre).mp hsn i hlt
      · have : i = n := by omega
        subst this; exact hfn
    · intro hall
      simp only [sumNat]
      rw [(ih hpre).mpr (fun i hi => hall i (Nat.lt_trans hi (Nat.lt_succ_self n))),
          hall n (Nat.lt_succ_self n), Rat.add_zero]

theorem dot_comm (u v : Nat → Rat) (n : Nat) : dot u v n = dot v u n := by
  apply sumNat_congr
  intro i _
  exact Rat.mul_comm (u i) (v i)

theorem normSq_nonneg (u : Nat → Rat) (n : Nat) : 0 ≤ normSq u n :=
  sumNat_nonneg (fun i _ => rat_sq_nonneg (u i))

private theorem rat_sub_mul_sub (x y : Rat) :
    (x - y) * (x - y) = x * x + y * y - 2 * (x * y) := by
  have h1 : (x - y) * (x - y) = x * x - x * y - y * x + y * y := by
    rw [rat_sub_mul, rat_mul_sub, rat_mul_sub]
    simp only [Rat.sub_eq_add_neg, Rat.neg_add, Rat.neg_neg, Rat.add_assoc]
  have h2 : y * x = x * y := Rat.mul_comm y x
  have h3 : (2 : Rat) * (x * y) = x * y + x * y := by
    rw [rat_two_eq, Rat.add_mul, Rat.one_mul]
  rw [h1, h2, h3]
  simp only [Rat.sub_eq_add_neg, Rat.neg_add, Rat.add_assoc]
  congr 1
  calc -(x * y) + (-(x * y) + y * y)
      = -(x * y) + (y * y + -(x * y)) := by rw [Rat.add_comm (-(x * y)) (y * y)]
    _ = (y * y + -(x * y)) + -(x * y) := by rw [Rat.add_comm]
    _ = y * y + (-(x * y) + -(x * y)) := by rw [Rat.add_assoc]

private theorem rat_lagrange_step_term (a b c d : Rat) :
    a * a * (d * d) + b * b * (c * c) - 2 * (a * b * (c * d)) =
      (a * d - c * b) * (a * d - c * b) := by
  rw [rat_sub_mul_sub (a * d) (c * b)]
  have h2 : (a * d) * (a * d) = a * a * (d * d) := by
    calc (a * d) * (a * d) = a * (d * (a * d)) := Rat.mul_assoc a d (a * d)
      _ = a * ((d * a) * d) := by rw [← Rat.mul_assoc d a d]
      _ = a * ((a * d) * d) := by rw [Rat.mul_comm d a]
      _ = a * (a * (d * d)) := by rw [Rat.mul_assoc a d d]
      _ = (a * a) * (d * d) := by rw [← Rat.mul_assoc a a (d * d)]
  have h3 : (c * b) * (c * b) = b * b * (c * c) := by
    calc (c * b) * (c * b) = b * (c * (b * c)) := by
          rw [Rat.mul_comm c b, Rat.mul_assoc b c (b * c)]
      _ = b * ((c * b) * c) := by rw [← Rat.mul_assoc c b c]
      _ = b * ((b * c) * c) := by rw [Rat.mul_comm c b]
      _ = b * (b * (c * c)) := by rw [Rat.mul_assoc b c c]
      _ = (b * b) * (c * c) := by rw [← Rat.mul_assoc b b (c * c)]
  have h4 : (a * d) * (c * b) = a * b * (c * d) := by
    calc (a * d) * (c * b) = a * (d * (c * b)) := Rat.mul_assoc a d (c * b)
      _ = a * (d * (b * c)) := by rw [Rat.mul_comm c b]
      _ = a * ((d * b) * c) := by rw [← Rat.mul_assoc d b c]
      _ = a * ((b * d) * c) := by rw [Rat.mul_comm d b]
      _ = a * (b * (d * c)) := by rw [Rat.mul_assoc b d c]
      _ = a * (b * (c * d)) := by rw [Rat.mul_comm d c]
      _ = (a * b) * (c * d) := by rw [← Rat.mul_assoc a b (c * d)]
  rw [h2, h3, h4]

private theorem rat_expand_step (A B C x y z : Rat) (hdiag : x * y = z * z) :
    (A + x) * (B + y) - (C + z) * (C + z) =
      (A * B - C * C) + (A * y + B * x - 2 * (C * z)) := by
  have hm1 : (A + x) * (B + y) = A * B + A * y + (x * B + x * y) := by
    rw [Rat.add_mul, Rat.mul_add, Rat.mul_add, Rat.add_assoc]
  have hm2 : (C + z) * (C + z) = C * C + C * z + (z * C + z * z) := by
    rw [Rat.add_mul, Rat.mul_add, Rat.mul_add, Rat.add_assoc]
  have h2z : (2 : Rat) * (C * z) = C * z + C * z := by
    rw [rat_two_eq, Rat.add_mul, Rat.one_mul]
  rw [hm1, hm2, Rat.mul_comm x B, Rat.mul_comm z C, hdiag, h2z]
  simp only [Rat.sub_eq_add_neg, Rat.neg_add, Rat.add_assoc]
  have hcancel_mid : z * z + (-(C * C) + (-(C * z) + (-(C * z) + -(z * z)))) =
      -(C * C) + (-(C * z) + -(C * z)) := by
    calc z * z + (-(C * C) + (-(C * z) + (-(C * z) + -(z * z))))
        = z * z + (-(C * C) + (-(C * z) + (-(z * z) + -(C * z)))) := by
          rw [Rat.add_comm (-(C * z)) (-(z * z))]
      _ = z * z + (-(C * C) + (-(z * z) + (-(C * z) + -(C * z)))) := by
          rw [rat_add_comm_left (-(C * z)) (-(z * z))]
      _ = z * z + (-(z * z) + (-(C * C) + (-(C * z) + -(C * z)))) := by
          rw [rat_add_comm_left (-(C * C)) (-(z * z))]
      _ = (z * z + -(z * z)) + (-(C * C) + (-(C * z) + -(C * z))) := by
          rw [← Rat.add_assoc]
      _ = -(C * C) + (-(C * z) + -(C * z)) := by
          rw [Rat.add_neg_cancel, Rat.zero_add]
  rw [hcancel_mid]
  rw [rat_add_comm_left (B * x) (-(C * C))]
  rw [rat_add_comm_left (A * y) (-(C * C))]

/-- Exact Lagrange identity over `Rat`:
    `||u||^2 * ||v||^2 - <u, v>^2 = sum_{0 <= i < j < n} (u_i v_j - u_j v_i)^2`. -/
theorem lagrange_identity (u v : Nat → Rat) (n : Nat) :
    normSq u n * normSq v n - dot u v n * dot u v n = lagrangeRHS u v n := by
  induction n with
  | zero =>
    simp [normSq, dot, sumNat, lagrangeRHS, rat_sub_zero]
  | succ n ih =>
    have hstep :
        normSq u n * (v n * v n) + normSq v n * (u n * u n) - 2 * (dot u v n * (u n * v n)) =
          sumNat (fun i => wedge u v i n * wedge u v i n) n := by
      unfold normSq dot
      rw [← sumNat_mul_right (fun i => u i * u i) (v n * v n) n,
          ← sumNat_mul_right (fun i => v i * v i) (u n * u n) n,
          ← sumNat_mul_right (fun i => u i * v i) (u n * v n) n,
          ← sumNat_mul_left 2 (fun i => u i * v i * (u n * v n)) n,
          ← sumNat_add, ← sumNat_sub]
      apply sumNat_congr
      intro i _
      exact rat_lagrange_step_term (u i) (v i) (u n) (v n)
    have hdiag : (u n * u n) * (v n * v n) = (u n * v n) * (u n * v n) := by
      calc (u n * u n) * (v n * v n) = u n * (u n * (v n * v n)) := Rat.mul_assoc _ _ _
        _ = u n * ((u n * v n) * v n) := by rw [← Rat.mul_assoc (u n) (v n) (v n)]
        _ = u n * (v n * (u n * v n)) := by rw [Rat.mul_comm (u n * v n) (v n)]
        _ = (u n * v n) * (u n * v n) := by rw [← Rat.mul_assoc (u n) (v n) (u n * v n)]
    simp only [normSq, dot, sumNat, lagrangeRHS] at *
    rw [rat_expand_step _ _ _ _ _ _ hdiag, ih, hstep]

theorem lagrangeRHS_nonneg (u v : Nat → Rat) (n : Nat) :
    0 ≤ lagrangeRHS u v n := by
  induction n with
  | zero => simp [lagrangeRHS]
  | succ n ih =>
    simp only [lagrangeRHS]
    exact Rat.add_nonneg ih (sumNat_nonneg (fun i _ => rat_sq_nonneg _))

/-- Cauchy-Schwarz inequality over `Rat`. -/
theorem cauchy_schwarz_rat (u v : Nat → Rat) (n : Nat) :
    dot u v n * dot u v n ≤ normSq u n * normSq v n := by
  apply rat_le_of_sub_nonneg
  rw [lagrange_identity u v n]
  exact lagrangeRHS_nonneg u v n

theorem lagrangeRHS_eq_zero_iff (u v : Nat → Rat) (n : Nat) :
    lagrangeRHS u v n = 0 ↔ ∀ i j, i < j → j < n → wedge u v i j = 0 := by
  induction n with
  | zero =>
    constructor
    · intro _ i j _ hj; cases hj
    · intro _; rfl
  | succ n ih =>
    have hpre : 0 ≤ lagrangeRHS u v n := lagrangeRHS_nonneg u v n
    have hsum_nn : 0 ≤ sumNat (fun i => wedge u v i n * wedge u v i n) n :=
      sumNat_nonneg (fun i _ => rat_sq_nonneg _)
    constructor
    · intro heq i j hij hjn
      simp only [lagrangeRHS] at heq
      have ⟨h1, h2⟩ := rat_add_eq_zero_of_nonneg hpre hsum_nn heq
      by_cases hlt : j < n
      · exact ih.mp h1 i j hij hlt
      · have hj_eq : j = n := by omega
        subst hj_eq
        have hsq := (sumNat_eq_zero_iff (fun k _ => rat_sq_nonneg _)).mp h2 i hij
        exact (rat_sq_eq_zero_iff _).mp hsq
    · intro hall
      simp only [lagrangeRHS]
      rw [ih.mpr (fun i j hij hjn => hall i j hij (Nat.lt_trans hjn (Nat.lt_succ_self n))),
          (sumNat_eq_zero_iff (fun i _ => rat_sq_nonneg _)).mpr (fun i hi => by
            rw [hall i n hi (Nat.lt_succ_self n)]; simp),
          Rat.add_zero]

theorem proportional_of_lagrangeRHS_zero {u v : Nat → Rat} {n : Nat}
    (h : lagrangeRHS u v n = 0) :
    ∀ i j, i < n → j < n → u i * v j = u j * v i := by
  have hw := (lagrangeRHS_eq_zero_iff u v n).mp h
  intro i j hi hj
  by_cases hlt : i < j
  · exact rat_eq_of_sub_eq_zero (hw i j hlt hj)
  · by_cases hgt : j < i
    · exact (rat_eq_of_sub_eq_zero (hw j i hgt hi)).symm
    · have heq : i = j := by omega
      subst heq; rfl

theorem mul_dot_eq_normSq_mul {u v : Nat → Rat} {n : Nat}
    (hprop : ∀ i j, i < n → j < n → u i * v j = u j * v i) :
    ∀ i, i < n → u i * dot u v n = normSq u n * v i := by
  intro i hi
  unfold normSq dot
  rw [← sumNat_mul_left (u i) (fun j => u j * v j) n,
      ← sumNat_mul_right (fun j => u j * u j) (v i) n]
  apply sumNat_congr
  intro j hj
  calc u i * (u j * v j) = (u i * u j) * v j := by rw [← Rat.mul_assoc]
    _ = (u j * u i) * v j := by rw [Rat.mul_comm (u i) (u j)]
    _ = u j * (u i * v j) := by rw [Rat.mul_assoc]
    _ = u j * (u j * v i) := by rw [hprop i j hi hj]
    _ = (u j * u j) * v i := by rw [← Rat.mul_assoc]

/-- **Biorthogonal Lovasz Collapse Lemma (`Rat`)**:
    For rational vectors `u, v`, if `<u, v> = 1` and `||u||^2 * ||v||^2 <= 1`, then:
    1. `||u||^2 * ||v||^2 = 1` with `0 < ||u||^2` and `0 < ||v||^2`,
    2. `lagrangeRHS u v n = 0`,
    3. `∀ i j < n, u_i * v_j = u_j * v_i` (exact proportionality),
    4. `∀ i < n, v_i = (||u||^2)^{-1} * u_i` and `u_i = (||v||^2)^{-1} * v_i`. -/
theorem biorthogonal_collapse_rat {u v : Nat → Rat} {n : Nat}
    (hdot : dot u v n = 1) (hbound : normSq u n * normSq v n ≤ 1) :
    normSq u n * normSq v n = 1 ∧
    0 < normSq u n ∧
    0 < normSq v n ∧
    lagrangeRHS u v n = 0 ∧
    (∀ i j, i < n → j < n → u i * v j = u j * v i) ∧
    (∀ i, i < n → v i = (normSq u n)⁻¹ * u i) ∧
    (∀ i, i < n → u i = (normSq v n)⁻¹ * v i) := by
  have hcs := cauchy_schwarz_rat u v n
  rw [hdot, Rat.one_mul] at hcs
  have htight : normSq u n * normSq v n = 1 := Rat.le_antisymm hbound hcs
  have hnu_ne : normSq u n ≠ 0 := by
    intro h0; rw [h0, Rat.zero_mul] at htight; exact rat_one_ne_zero htight.symm
  have hnv_ne : normSq v n ≠ 0 := by
    intro h0; rw [h0, Rat.mul_zero] at htight; exact rat_one_ne_zero htight.symm
  have hnu_pos : 0 < normSq u n :=
    Rat.lt_of_le_of_ne (normSq_nonneg u n) (Ne.symm hnu_ne)
  have hnv_pos : 0 < normSq v n :=
    Rat.lt_of_le_of_ne (normSq_nonneg v n) (Ne.symm hnv_ne)
  have hlag : lagrangeRHS u v n = 0 := by
    have := lagrange_identity u v n
    rw [hdot, htight, Rat.one_mul] at this
    rw [← this]
    exact rat_sub_eq_zero_of_eq rfl
  have hprop := proportional_of_lagrangeRHS_zero hlag
  have hv_eq : ∀ i, i < n → v i = (normSq u n)⁻¹ * u i := by
    intro i hi
    have hmul := mul_dot_eq_normSq_mul hprop i hi
    rw [hdot, Rat.mul_one] at hmul
    calc v i = 1 * v i := by rw [Rat.one_mul]
      _ = ((normSq u n)⁻¹ * normSq u n) * v i := by rw [Rat.inv_mul_cancel _ hnu_ne]
      _ = (normSq u n)⁻¹ * (normSq u n * v i) := by rw [Rat.mul_assoc]
      _ = (normSq u n)⁻¹ * u i := by rw [← hmul]
  have hprop_sym : ∀ i j, i < n → j < n → v i * u j = v j * u i := by
    intro i j hi hj
    rw [Rat.mul_comm (v i) (u j), Rat.mul_comm (v j) (u i)]
    exact (hprop i j hi hj).symm
  have hu_eq : ∀ i, i < n → u i = (normSq v n)⁻¹ * v i := by
    intro i hi
    have hmul := mul_dot_eq_normSq_mul hprop_sym i hi
    rw [dot_comm v u n, hdot, Rat.mul_one] at hmul
    calc u i = 1 * u i := by rw [Rat.one_mul]
      _ = ((normSq v n)⁻¹ * normSq v n) * u i := by rw [Rat.inv_mul_cancel _ hnv_ne]
      _ = (normSq v n)⁻¹ * (normSq v n * u i) := by rw [Rat.mul_assoc]
      _ = (normSq v n)⁻¹ * v i := by rw [← hmul]
  exact ⟨htight, hnu_pos, hnv_pos, hlag, hprop, hv_eq, hu_eq⟩

/-- When a biorthogonal pair has equal norms `||u||^2 = ||v||^2` (in particular, unit
    handles `||u|| = ||v|| = 1`), the collapse gives exact equality `u_i = v_i`. -/
theorem biorthogonal_unit_collapse_rat {u v : Nat → Rat} {n : Nat}
    (hdot : dot u v n = 1) (hbound : normSq u n * normSq v n ≤ 1)
    (heq_norm : normSq u n = normSq v n) :
    normSq u n = 1 ∧ normSq v n = 1 ∧ ∀ i, i < n → u i = v i := by
  have ⟨htight, hnu_pos, _, _, _, hv_eq, _⟩ := biorthogonal_collapse_rat hdot hbound
  rw [← heq_norm] at htight
  have h1 : normSq u n = 1 := by
    have hsub : (normSq u n - 1) * (normSq u n + 1) = 0 := by
      rw [rat_sub_mul, Rat.mul_add, Rat.mul_add, Rat.mul_one, Rat.one_mul, Rat.one_mul]
      rw [htight]
      simp [Rat.sub_eq_add_neg, Rat.add_assoc, Rat.add_comm]
      rw [Rat.add_comm (normSq u n) (-(1 + normSq u n)), ← Rat.add_assoc,
          Rat.add_comm 1 (-(1 + normSq u n)), Rat.add_assoc, Rat.add_comm 1 (normSq u n),
          Rat.neg_add_cancel]
    have hpos : 0 < normSq u n + 1 := by
      have h1le : 1 ≤ normSq u n + 1 := by
        have h' : 0 + 1 ≤ normSq u n + 1 :=
          (Rat.add_le_add_right (c := 1)).mpr (Rat.le_of_lt hnu_pos)
        rw [Rat.zero_add] at h'
        exact h'
      have h0le : (0 : Rat) ≤ normSq u n + 1 := Rat.le_trans (Rat.le_of_lt rat_zero_lt_one) h1le
      have hne0 : (0 : Rat) ≠ normSq u n + 1 := by
        intro heq
        rw [← heq] at h1le
        exact absurd (Rat.le_antisymm h1le (Rat.le_of_lt rat_zero_lt_one)) rat_one_ne_zero
      exact Rat.lt_of_le_of_ne h0le hne0
    have hne : normSq u n + 1 ≠ 0 := Ne.symm (Rat.ne_of_lt hpos)
    have h0 : normSq u n - 1 = 0 := by
      rw [Rat.mul_comm] at hsub
      exact rat_mul_eq_zero_of_ne_left hne hsub
    exact rat_eq_of_sub_eq_zero h0
  have h2 : normSq v n = 1 := by rw [← heq_norm, h1]
  have hvec : ∀ i, i < n → u i = v i := by
    intro i hi
    have := hv_eq i hi
    rw [h1, rat_inv_one, Rat.one_mul] at this
    exact this.symm
  exact ⟨h1, h2, hvec⟩

/-- Exact invariance of the Lovasz umbrella product `<c, u><c, v>` under biorthogonal collapse:
    `<c, u> * <c, v> = (||u||^2)^{-1} * <c, u>^2` (identical to the symmetric unit-handle
    value `<c, u / ||u||>^2`). -/
theorem umbrella_invariant_rat {u v c : Nat → Rat} {n : Nat}
    (hdot : dot u v n = 1) (hbound : normSq u n * normSq v n ≤ 1) :
    dot c u n * dot c v n = (normSq u n)⁻¹ * (dot c u n * dot c u n) := by
  have hv_eq := (biorthogonal_collapse_rat hdot hbound).2.2.2.2.2.1
  have hcv : dot c v n = (normSq u n)⁻¹ * dot c u n := by
    unfold dot
    rw [← sumNat_mul_left (normSq u n)⁻¹ (fun i => c i * u i) n]
    apply sumNat_congr
    intro i hi
    rw [hv_eq i hi]
    calc c i * ((normSq u n)⁻¹ * u i)
        = (c i * (normSq u n)⁻¹) * u i := by rw [← Rat.mul_assoc]
      _ = ((normSq u n)⁻¹ * c i) * u i := by rw [Rat.mul_comm (c i)]
      _ = (normSq u n)⁻¹ * (c i * u i) := by rw [Rat.mul_assoc]
  rw [hcv]
  calc dot c u n * ((normSq u n)⁻¹ * dot c u n)
      = (dot c u n * (normSq u n)⁻¹) * dot c u n := by rw [← Rat.mul_assoc]
    _ = ((normSq u n)⁻¹ * dot c u n) * dot c u n := by rw [Rat.mul_comm (dot c u n)]
    _ = (normSq u n)⁻¹ * (dot c u n * dot c u n) := by rw [Rat.mul_assoc]

/-- A bounded biorthogonal Lovasz representation of a graph on `{0, ..., m - 1}` in `Rat^n`. -/
structure BiorthogonalRep (m n : Nat) (adj : Nat → Nat → Prop) where
  u : Nat → Nat → Rat
  v : Nat → Nat → Rat
  diag_one : ∀ k, k < m → dot (u k) (v k) n = 1
  norm_prod_le_one : ∀ k, k < m → normSq (u k) n * normSq (v k) n ≤ 1
  nonedge_orth : ∀ k ℓ, k < m → ℓ < m → k ≠ ℓ → ¬ adj k ℓ → dot (u k) (v ℓ) n = 0

/-- **Graph-level Biorthogonal Lovasz Collapse Theorem**:
    Every bounded biorthogonal representation collapses to a symmetric orthogonal
    representation `u` (`<u_k, u_l> = 0` for all non-edges) with strictly positive
    squared norms, `v_k = (||u_k||^2)^{-1} u_k`, and identical umbrella handle
    products `<c, u_k> <c, v_k> = <c, u_k>^2 / ||u_k||^2` for every handle `c`. -/
theorem biorthogonal_rep_collapse {m n : Nat} {adj : Nat → Nat → Prop}
    (rep : BiorthogonalRep m n adj) :
    (∀ k, k < m → 0 < normSq (rep.u k) n) ∧
    (∀ k, k < m → ∀ i, i < n → rep.v k i = (normSq (rep.u k) n)⁻¹ * rep.u k i) ∧
    (∀ k ℓ, k < m → ℓ < m → k ≠ ℓ → ¬ adj k ℓ → dot (rep.u k) (rep.u ℓ) n = 0) ∧
    (∀ k, k < m → ∀ c,
      dot c (rep.u k) n * dot c (rep.v k) n =
        (normSq (rep.u k) n)⁻¹ * (dot c (rep.u k) n * dot c (rep.u k) n)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro k hk
    exact (biorthogonal_collapse_rat (rep.diag_one k hk) (rep.norm_prod_le_one k hk)).2.1
  · intro k hk i hi
    exact (biorthogonal_collapse_rat (rep.diag_one k hk) (rep.norm_prod_le_one k hk)).2.2.2.2.2.1 i hi
  · intro k ℓ hk hℓ hne hna
    have hℓ_coll := biorthogonal_collapse_rat (rep.diag_one ℓ hℓ) (rep.norm_prod_le_one ℓ hℓ)
    have hnu_pos : 0 < normSq (rep.u ℓ) n := hℓ_coll.2.1
    have hnu_ne : normSq (rep.u ℓ) n ≠ 0 := Ne.symm (Rat.ne_of_lt hnu_pos)
    have hinv_ne : (normSq (rep.u ℓ) n)⁻¹ ≠ 0 := by
      have : 0 < (normSq (rep.u ℓ) n)⁻¹ := Rat.inv_pos.mpr hnu_pos
      exact Ne.symm (Rat.ne_of_lt this)
    have hv_eq := hℓ_coll.2.2.2.2.2.1
    have hscaled : (normSq (rep.u ℓ) n)⁻¹ * dot (rep.u k) (rep.u ℓ) n = 0 := by
      have h0 := rep.nonedge_orth k ℓ hk hℓ hne hna
      rw [← h0]
      unfold dot
      rw [← sumNat_mul_left (normSq (rep.u ℓ) n)⁻¹ (fun i => rep.u k i * rep.u ℓ i) n]
      apply sumNat_congr
      intro i hi
      rw [hv_eq i hi]
      calc (normSq (rep.u ℓ) n)⁻¹ * (rep.u k i * rep.u ℓ i)
          = ((normSq (rep.u ℓ) n)⁻¹ * rep.u k i) * rep.u ℓ i := by rw [← Rat.mul_assoc]
        _ = (rep.u k i * (normSq (rep.u ℓ) n)⁻¹) * rep.u ℓ i := by rw [Rat.mul_comm _ (rep.u k i)]
        _ = rep.u k i * ((normSq (rep.u ℓ) n)⁻¹ * rep.u ℓ i) := by rw [Rat.mul_assoc]
    exact rat_mul_eq_zero_of_ne_left hinv_ne hscaled
  · intro k hk c
    exact umbrella_invariant_rat (rep.diag_one k hk) (rep.norm_prod_le_one k hk)

/-- Sum of `f k` over a list of vertex indices `I`. -/
def sumList (f : Nat → Rat) : List Nat → Rat
  | [] => 0
  | k :: ks => f k + sumList f ks

/-- Residual vector `c - sum_{k in I} (<c, u_k> / ||u_k||^2) u_k`. -/
def projResidual (u : Nat → Nat → Rat) (n : Nat) (c : Nat → Rat) : List Nat → (Nat → Rat)
  | [] => c
  | k :: ks => fun i =>
      projResidual u n c ks i - ((normSq (u k) n)⁻¹ * dot c (u k) n) * u k i

private theorem dot_sub_scaled (r _c w : Nat → Rat) (s : Rat) (n : Nat) :
    dot (fun i => r i - s * w i) w n = dot r w n - s * normSq w n := by
  unfold normSq dot
  rw [← sumNat_mul_left s (fun i => w i * w i) n, ← sumNat_sub]
  apply sumNat_congr
  intro i _
  dsimp only
  rw [rat_sub_mul, Rat.mul_assoc]

private theorem dot_sub_orth (r w z : Nat → Rat) (s : Rat) (n : Nat)
    (horth : dot w z n = 0) :
    dot (fun i => r i - s * w i) z n = dot r z n := by
  unfold dot at horth ⊢
  have : sumNat (fun i => (r i - s * w i) * z i) n =
      sumNat (fun i => r i * z i) n - s * sumNat (fun i => w i * z i) n := by
    rw [← sumNat_mul_left s (fun i => w i * z i) n, ← sumNat_sub]
    apply sumNat_congr
    intro i _
    rw [rat_sub_mul, Rat.mul_assoc]
  rw [this, horth, Rat.mul_zero, rat_sub_zero]

private theorem normSq_sub_scaled (r w : Nat → Rat) (s : Rat) (n : Nat) :
    normSq (fun i => r i - s * w i) n =
      normSq r n - 2 * s * dot r w n + s * s * normSq w n := by
  unfold normSq dot
  rw [← sumNat_mul_left (2 * s) (fun i => r i * w i) n,
      ← sumNat_mul_left (s * s) (fun i => w i * w i) n,
      ← sumNat_sub, ← sumNat_add]
  apply sumNat_congr
  intro i _
  rw [rat_sub_mul_sub (r i) (s * w i)]
  have h1 : (s * w i) * (s * w i) = s * s * (w i * w i) := by
    calc (s * w i) * (s * w i) = s * (w i * (s * w i)) := Rat.mul_assoc _ _ _
      _ = s * ((w i * s) * w i) := by rw [← Rat.mul_assoc (w i)]
      _ = s * ((s * w i) * w i) := by rw [Rat.mul_comm (w i) s]
      _ = s * (s * (w i * w i)) := by rw [Rat.mul_assoc s]
      _ = (s * s) * (w i * w i) := by rw [← Rat.mul_assoc s s]
  have h2 : 2 * (r i * (s * w i)) = 2 * s * (r i * w i) := by
    calc 2 * (r i * (s * w i))
        = 2 * ((r i * s) * w i) := by rw [← Rat.mul_assoc (r i)]
      _ = 2 * ((s * r i) * w i) := by rw [Rat.mul_comm (r i) s]
      _ = 2 * (s * (r i * w i)) := by rw [Rat.mul_assoc s]
      _ = (2 * s) * (r i * w i) := by rw [← Rat.mul_assoc 2 s]
  rw [h1, h2]
  simp only [Rat.sub_eq_add_neg, Rat.add_assoc]
  rw [Rat.add_comm (s * s * (w i * w i)) (-(2 * s * (r i * w i)))]

private theorem dot_projResidual_of_orth {u : Nat → Nat → Rat} {n : Nat} {c : Nat → Rat}
    {k : Nat} {ks : List Nat} (horth : ∀ j ∈ ks, dot (u j) (u k) n = 0) :
    dot (projResidual u n c ks) (u k) n = dot c (u k) n := by
  induction ks with
  | nil => rfl
  | cons j js ih =>
    simp only [projResidual]
    rw [dot_sub_orth _ _ _ _ _ (horth j (by simp))]
    exact ih (fun j' hj' => horth j' (by simp [hj']))

private theorem bessel_identity_rat {u : Nat → Nat → Rat} {n : Nat} {c : Nat → Rat}
    {I : List Nat}
    (hpos : ∀ k ∈ I, 0 < normSq (u k) n)
    (hnd : I.Nodup)
    (horth : ∀ k ∈ I, ∀ j ∈ I, k ≠ j → dot (u k) (u j) n = 0) :
    normSq (projResidual u n c I) n =
      normSq c n - sumList (fun k => (normSq (u k) n)⁻¹ * (dot c (u k) n * dot c (u k) n)) I := by
  induction I with
  | nil => simp [projResidual, sumList, rat_sub_zero]
  | cons k ks ih =>
    have hnd' : k ∉ ks ∧ ks.Nodup := by
      cases hnd with
      | cons hk hks =>
        exact ⟨fun hmem => hk k hmem rfl, hks⟩
    have hpos_ks : ∀ j ∈ ks, 0 < normSq (u j) n :=
      fun j hj => hpos j (by simp [hj])
    have horth_ks : ∀ a ∈ ks, ∀ b ∈ ks, a ≠ b → dot (u a) (u b) n = 0 :=
      fun a ha b hb hne => horth a (by simp [ha]) b (by simp [hb]) hne
    have hres_dot : dot (projResidual u n c ks) (u k) n = dot c (u k) n :=
      dot_projResidual_of_orth (fun j hj =>
        horth j (by simp [hj]) k (by simp) (fun hjk => hnd'.1 (hjk ▸ hj)))
    have hnu_pos : 0 < normSq (u k) n := hpos k (by simp)
    have hnu_ne : normSq (u k) n ≠ 0 := Ne.symm (Rat.ne_of_lt hnu_pos)
    let s := (normSq (u k) n)⁻¹ * dot c (u k) n
    have hterm :
        2 * s * dot c (u k) n - s * s * normSq (u k) n =
          (normSq (u k) n)⁻¹ * (dot c (u k) n * dot c (u k) n) := by
      have hs_norm : s * normSq (u k) n = dot c (u k) n := by
        calc s * normSq (u k) n
            = dot c (u k) n * ((normSq (u k) n)⁻¹ * normSq (u k) n) := by
              change ((normSq (u k) n)⁻¹ * dot c (u k) n) * normSq (u k) n = _
              rw [Rat.mul_comm (normSq (u k) n)⁻¹, Rat.mul_assoc]
          _ = dot c (u k) n * 1 := by rw [Rat.inv_mul_cancel _ hnu_ne]
          _ = dot c (u k) n := Rat.mul_one _
      have hs2 : s * s * normSq (u k) n = s * dot c (u k) n := by
        rw [Rat.mul_assoc, hs_norm]
      have h2s : 2 * s * dot c (u k) n = s * dot c (u k) n + s * dot c (u k) n := by
        rw [rat_two_eq, Rat.add_mul, Rat.one_mul, Rat.add_mul]
      rw [hs2, h2s, rat_add_sub_cancel_right]
      change ((normSq (u k) n)⁻¹ * dot c (u k) n) * dot c (u k) n = _
      rw [Rat.mul_assoc]
    simp only [projResidual, sumList]
    rw [normSq_sub_scaled, hres_dot, ih hpos_ks hnd'.2 horth_ks]
    have hrearr :
        (normSq c n - sumList (fun j => (normSq (u j) n)⁻¹ * (dot c (u j) n * dot c (u j) n)) ks) -
          2 * s * dot c (u k) n + s * s * normSq (u k) n =
        normSq c n -
          ((2 * s * dot c (u k) n - s * s * normSq (u k) n) +
            sumList (fun j => (normSq (u j) n)⁻¹ * (dot c (u j) n * dot c (u j) n)) ks) := by
      simp only [Rat.sub_eq_add_neg, Rat.neg_add, Rat.neg_neg, Rat.add_assoc]
      congr 1
      rw [Rat.add_comm (-(sumList _ ks))]
      rw [Rat.add_assoc]
    rw [hrearr, hterm]

/-- **Biorthogonal Independent-Set Bessel Bound**:
    For any bounded biorthogonal representation `rep`, any handle `c`, and any
    independent set `I` (pairwise non-adjacent distinct vertices `< m`),
    `sum_{k in I} <c, u_k> * <c, v_k> <= ||c||^2`.
    This proves directly that bounded biorthogonal handles obey the exact same
    Lovasz umbrella bound as symmetric orthogonal representations. -/
theorem biorthogonal_indep_bessel_rat {m n : Nat} {adj : Nat → Nat → Prop}
    (rep : BiorthogonalRep m n adj) (c : Nat → Rat) (I : List Nat)
    (hsub : ∀ k ∈ I, k < m)
    (hnd : I.Nodup)
    (hindep : ∀ k ∈ I, ∀ j ∈ I, k ≠ j → ¬ adj k j) :
    sumList (fun k => dot c (rep.u k) n * dot c (rep.v k) n) I ≤ normSq c n := by
  have ⟨hpos_all, _, horth_all, humb_all⟩ := biorthogonal_rep_collapse rep
  have hsum_eq :
      sumList (fun k => dot c (rep.u k) n * dot c (rep.v k) n) I =
      sumList (fun k => (normSq (rep.u k) n)⁻¹ * (dot c (rep.u k) n * dot c (rep.u k) n)) I := by
    induction I with
    | nil => rfl
    | cons k ks ih =>
      simp only [sumList]
      rw [humb_all k (hsub k (by simp)) c,
          ih (fun j hj => hsub j (by simp [hj]))
             (by cases hnd; assumption)
             (fun a ha b hb hne => hindep a (by simp [ha]) b (by simp [hb]) hne)]
  rw [hsum_eq]
  apply rat_le_of_sub_nonneg
  rw [← bessel_identity_rat
        (fun k hk => hpos_all k (hsub k hk))
        hnd
        (fun a ha b hb hne => horth_all a b (hsub a ha) (hsub b hb) hne (hindep a ha b hb hne))]
  exact normSq_nonneg _ _

end RatVec

/-! ## Part 4: Kernel-Checked Witness & Tightness Counterexample -/

namespace Examples

/-- Scaled proportional rational pair: `u = (2, 1)`, `v = (2/5, 1/5)`.
    Here `u != v` yet `<u, v> = 1`, `||u||^2 = 5`, `||v||^2 = 1/5`,
    `||u||^2 * ||v||^2 = 1`, and `v = (1/5) * u` (exact collapse). -/
def uScaled : Nat → Rat
  | 0 => 2
  | 1 => 1
  | _ => 0

def vScaled : Nat → Rat
  | 0 => 2 / 5
  | 1 => 1 / 5
  | _ => 0

theorem scaled_dot_one : RatVec.dot uScaled vScaled 2 = 1 := by
  simp only [RatVec.dot, RatVec.sumNat, uScaled, vScaled, Rat.zero_add, Rat.div_def,
    Rat.one_mul]
  calc 2 * (2 * (5 : Rat)⁻¹) + (5 : Rat)⁻¹
      = (2 * 2) * (5 : Rat)⁻¹ + 1 * (5 : Rat)⁻¹ := by rw [← Rat.mul_assoc, Rat.one_mul]
    _ = ((2 * 2) + 1) * (5 : Rat)⁻¹ := by rw [← Rat.add_mul]
    _ = 5 * (5 : Rat)⁻¹ := by rw [← RatVec.rat_five_eq]
    _ = 1 := Rat.mul_inv_cancel 5 RatVec.rat_five_ne_zero

theorem scaled_normSq_u : RatVec.normSq uScaled 2 = 5 := by
  simp only [RatVec.normSq, RatVec.dot, RatVec.sumNat, uScaled, Rat.zero_add, Rat.mul_one]
  exact RatVec.rat_five_eq.symm

theorem scaled_normSq_v : RatVec.normSq vScaled 2 = 1 / 5 := by
  simp only [RatVec.normSq, RatVec.dot, RatVec.sumNat, vScaled, Rat.zero_add, Rat.div_def,
    Rat.one_mul]
  calc (2 * (5 : Rat)⁻¹) * (2 * (5 : Rat)⁻¹) + (5 : Rat)⁻¹ * (5 : Rat)⁻¹
      = ((2 * 2) * (5 : Rat)⁻¹) * (5 : Rat)⁻¹ + (1 * (5 : Rat)⁻¹) * (5 : Rat)⁻¹ := by
          rw [Rat.one_mul]
          congr 1
          calc (2 * (5 : Rat)⁻¹) * (2 * (5 : Rat)⁻¹)
              = 2 * ((5 : Rat)⁻¹ * (2 * (5 : Rat)⁻¹)) := Rat.mul_assoc _ _ _
            _ = 2 * (((5 : Rat)⁻¹ * 2) * (5 : Rat)⁻¹) := by rw [← Rat.mul_assoc (5 : Rat)⁻¹]
            _ = 2 * ((2 * (5 : Rat)⁻¹) * (5 : Rat)⁻¹) := by rw [Rat.mul_comm (5 : Rat)⁻¹ 2]
            _ = 2 * (2 * ((5 : Rat)⁻¹ * (5 : Rat)⁻¹)) := by rw [Rat.mul_assoc 2]
            _ = (2 * 2) * ((5 : Rat)⁻¹ * (5 : Rat)⁻¹) := by rw [← Rat.mul_assoc 2 2]
            _ = ((2 * 2) * (5 : Rat)⁻¹) * (5 : Rat)⁻¹ := by rw [← Rat.mul_assoc (2 * 2)]
    _ = (((2 * 2) + 1) * (5 : Rat)⁻¹) * (5 : Rat)⁻¹ := by
          rw [← Rat.add_mul, ← Rat.add_mul]
    _ = (5 * (5 : Rat)⁻¹) * (5 : Rat)⁻¹ := by rw [← RatVec.rat_five_eq]
    _ = 1 * (5 : Rat)⁻¹ := by rw [Rat.mul_inv_cancel 5 RatVec.rat_five_ne_zero]
    _ = (5 : Rat)⁻¹ := Rat.one_mul _

theorem scaled_norm_prod_one :
    RatVec.normSq uScaled 2 * RatVec.normSq vScaled 2 = 1 := by
  rw [scaled_normSq_u, scaled_normSq_v, Rat.div_def, Rat.one_mul]
  exact Rat.mul_inv_cancel 5 RatVec.rat_five_ne_zero

theorem scaled_proportional :
    ∀ i j, i < 2 → j < 2 → uScaled i * vScaled j = uScaled j * vScaled i :=
  (RatVec.biorthogonal_collapse_rat scaled_dot_one
    (by rw [scaled_norm_prod_one]; exact Rat.le_refl)).2.2.2.2.1

theorem scaled_not_equal : uScaled 0 ≠ vScaled 0 := by
  intro h
  simp only [uScaled, vScaled, Rat.div_def] at h
  have hmul : (2 : Rat) * 5 = (2 * (5 : Rat)⁻¹) * 5 := congrArg (· * 5) h
  rw [Rat.mul_assoc, Rat.inv_mul_cancel 5 RatVec.rat_five_ne_zero, Rat.mul_one] at hmul
  have hnum := congrArg Rat.num hmul
  have h10 : ((2 : Rat) * 5).num = 10 := by
    have : (2 : Rat) * 5 = ((10 : Nat) : Rat) := by
      show ((2 : Nat) : Rat) * ((5 : Nat) : Rat) = ((10 : Nat) : Rat)
      rw [← Rat.natCast_mul]
    rw [this, Rat.num_natCast]; rfl
  rw [h10] at hnum
  have h2 : (2 : Rat).num = 2 := by
    show ((2 : Nat) : Rat).num = 2
    rw [Rat.num_natCast]; rfl
  rw [h2] at hnum
  omega

/-- Strict counterexample when `||u||^2 * ||v||^2 > 1`:
    `u = (1, 1)`, `v = (1, 0)` satisfy `<u, v> = 1` but `||u||^2 * ||v||^2 = 2`,
    `lagrangeRHS = 1`, and `u_0 v_1 = 0 != 1 = u_1 v_0`. -/
def uNonColl : Nat → Int
  | 0 => 1
  | 1 => 1
  | _ => 0

def vNonColl : Nat → Int
  | 0 => 1
  | 1 => 0
  | _ => 0

theorem noncoll_dot_one : IntVec.dot uNonColl vNonColl 2 = 1 := by decide
theorem noncoll_norm_prod_two :
    IntVec.normSq uNonColl 2 * IntVec.normSq vNonColl 2 = 2 := by decide
theorem noncoll_lagrange_one : IntVec.lagrangeRHS uNonColl vNonColl 2 = 1 := by decide
theorem noncoll_not_proportional :
    uNonColl 0 * vNonColl 1 ≠ uNonColl 1 * vNonColl 0 := by decide

end Examples

end Bucket15

/-! ## Axiom Audit -/

#print axioms Bucket15.IntVec.lagrange_identity
#print axioms Bucket15.IntVec.cauchy_schwarz_int
#print axioms Bucket15.IntVec.biorthogonal_collapse_int
#print axioms Bucket15.IntVec.biorthogonal_nonedge_collapse_int
#print axioms Bucket15.NatVec.lagrange_identity_nat
#print axioms Bucket15.NatVec.biorthogonal_collapse_nat
#print axioms Bucket15.RatVec.lagrange_identity
#print axioms Bucket15.RatVec.cauchy_schwarz_rat
#print axioms Bucket15.RatVec.biorthogonal_collapse_rat
#print axioms Bucket15.RatVec.biorthogonal_unit_collapse_rat
#print axioms Bucket15.RatVec.umbrella_invariant_rat
#print axioms Bucket15.RatVec.biorthogonal_rep_collapse
#print axioms Bucket15.RatVec.biorthogonal_indep_bessel_rat
#print axioms Bucket15.Examples.scaled_proportional
#print axioms Bucket15.Examples.noncoll_not_proportional

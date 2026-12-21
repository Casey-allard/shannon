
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

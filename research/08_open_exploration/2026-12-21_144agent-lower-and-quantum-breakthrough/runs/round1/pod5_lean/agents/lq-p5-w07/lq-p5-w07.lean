/-
  lq-p5-w07 -- coordinate-concatenation infrastructure for strong-product
  Cartesian products in `Z_7^d` and on the rational continuous torus
  `(R / (7/2) Z)^d`.

  Pure Lean 4.32.2, `Init` only.  Kernel-checked proofs throughout.
-/

import Init
import Init.Omega

namespace Pod5

/-! ### Canonical vocabulary (WORKER_BRIEF §3) -/

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`: coordinate `u` means `u/(2q)`
modulo `7/2`; numerator range `0 .. 7q-1`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

/-- Conflict (cyclic `L∞` distance `< 1`) of two resolution-`q` torus points. -/
def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

/-- A list of resolution-`q` torus points with pairwise cyclic `L∞ ≥ 1`. -/
def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- Conflict in `C_7^{⊠d}`: equal or adjacent in every coordinate. -/
def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

/-- A list of pairwise non-conflicting points in `C_7^{⊠d}`. -/
def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! ### Coordinate concatenation -/

/-- Concatenate a `d1`-tuple and a `d2`-tuple over any type `α`
into a `(d1 + d2)`-tuple. -/
def p5Cat {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) :
    Fin (d1 + d2) → α :=
  fun i => Fin.addCases (motive := fun _ => α) (fun j => x j) (fun j => y j) i

/-- The concatenation agrees with `x` on the left block `Fin.castAdd d2 j`. -/
theorem p5Cat_left {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d1) :
    p5Cat x y (Fin.castAdd d2 j) = x j := by
  simp [p5Cat]

/-- The concatenation agrees with `y` on the right block `Fin.natAdd d1 j`. -/
theorem p5Cat_right {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d2) :
    p5Cat x y (Fin.natAdd d1 j) = y j := by
  simp [p5Cat]

/-- Coordinate concatenation is injective on pairs of tuples. -/
theorem p5Cat_inj {α : Type} {d1 d2 : Nat} {x x' : Fin d1 → α} {y y' : Fin d2 → α}
    (h : p5Cat x y = p5Cat x' y') : x = x' ∧ y = y' := by
  constructor
  · funext j
    have hj := congrFun h (Fin.castAdd d2 j)
    simpa [p5Cat] using hj
  · funext j
    have hj := congrFun h (Fin.natAdd d1 j)
    simpa [p5Cat] using hj

/-- Equality of concatenations iff the two pairs agree componentwise. -/
theorem p5Cat_eq_iff {α : Type} {d1 d2 : Nat} (x x' : Fin d1 → α) (y y' : Fin d2 → α) :
    p5Cat x y = p5Cat x' y' ↔ x = x' ∧ y = y' := by
  constructor
  · exact p5Cat_inj
  · intro h
    rw [h.1, h.2]

/-- `C_7`-conflict of concatenated tuples splits coordinatewise across the two blocks. -/
theorem p5Z7Conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    p5Z7Conflict (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
      p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y' := by
  constructor
  · intro h
    constructor
    · intro j
      have hj := h (Fin.castAdd d2 j)
      simpa [p5Z7Conflict, p5Cat] using hj
    · intro j
      have hj := h (Fin.natAdd d1 j)
      simpa [p5Z7Conflict, p5Cat] using hj
  · intro h i
    refine Fin.addCases (motive := fun i =>
      p5Cyc 7 ((p5Cat x y) i).val ((p5Cat x' y') i).val < 2) ?_ ?_ i
    · intro j
      simpa [p5Cat] using h.1 j
    · intro j
      simpa [p5Cat] using h.2 j

/-- Torus-conflict of concatenated tuples splits coordinatewise across the two blocks. -/
theorem p5TorusConflict_cat_iff (q d1 d2 : Nat)
    (x x' : TorusPoint q d1) (y y' : TorusPoint q d2) :
    p5TorusConflict q (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
      p5TorusConflict q d1 x x' ∧ p5TorusConflict q d2 y y' := by
  constructor
  · intro h
    constructor
    · intro j
      have hj := h (Fin.castAdd d2 j)
      simpa [p5TorusConflict, p5Cat] using hj
    · intro j
      have hj := h (Fin.natAdd d1 j)
      simpa [p5TorusConflict, p5Cat] using hj
  · intro h i
    refine Fin.addCases (motive := fun i =>
      p5Cyc (7 * q) ((p5Cat x y) i).val ((p5Cat x' y') i).val < 2 * q) ?_ ?_ i
    · intro j
      simpa [p5Cat] using h.1 j
    · intro j
      simpa [p5Cat] using h.2 j

end Pod5

#print axioms Pod5.p5Cat_left
#print axioms Pod5.p5Cat_right
#print axioms Pod5.p5Cat_inj
#print axioms Pod5.p5Cat_eq_iff
#print axioms Pod5.p5Z7Conflict_cat_iff
#print axioms Pod5.p5TorusConflict_cat_iff

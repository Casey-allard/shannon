/-
  lq-p5-w05 — discrete Z_7^d → resolution-q continuous-torus embedding.

  Self-contained pure Lean 4.32.2 file, `Init` only, all proofs kernel-checked.
  The continuous torus is T = R / (7/2) Z, represented at resolution q as
  integer numerators u in Fin (7*q) meaning u/(2q); cyclic L_inf distance
  between numerators u,v is p5Cyc (7*q) u v / (2q).

  The embedding of a discrete Z_7 point k is the torus numerator k*q
  (i.e. the real point k*q/(2q) = k/2 mod 7/2).  The key scaling identity is
      p5Cyc (7*q) (a*q) (b*q) = q * p5Cyc 7 a b
  for all a,b : Fin 7 and every q : Nat (no positivity needed for the
  identity itself).  For q > 0 this gives both directions of the threshold
  equivalence  p5Cyc (7*q) (a*q) (b*q) < 2*q  ↔  p5Cyc 7 a b < 2.

  NOTE (forced deviation from the literal prompt signature):
  `p5ScaleZ7` carries the hypothesis `hq : 0 < q`.  At q = 0 the codomain is
  `TorusPoint 0 d = Fin d → Fin 0`, which is empty whenever d > 0 while
  `Z7Point d` is nonempty, so no total function `Z7Point d → TorusPoint 0 d`
  exists.  All theorems below assume q > 0, exactly the stated scope.
-/

import Init
import Init.Omega

namespace Pod5

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Integer-scaled torus points at resolution `q`: coordinate `u` means `u/(2q)`
modulo `7/2`; numerator range `0 .. 7q-1`. -/
def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)

def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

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

/-! ### The scaling embedding -/

/-- Embed a discrete `Z_7` coordinate into resolution-`q` torus numerators:
`k ↦ k*q`.  Requires `q > 0` because `Fin (7*0) = Fin 0` is empty. -/
def p5ScaleZ7 (q : Nat) (hq : 0 < q) {d : Nat} (x : Z7Point d) : TorusPoint q d :=
  fun i => ⟨(x i).val * q, Nat.mul_lt_mul_of_pos_right (x i).isLt hq⟩

/-- Successor-resolution (q+1 > 0) specialization of `p5ScaleZ7`, with no
positivity side condition. -/
def p5ScaleZ7Succ (q : Nat) {d : Nat} (x : Z7Point d) : TorusPoint (q + 1) d :=
  p5ScaleZ7 (q + 1) (Nat.succ_pos q) x

/-- Coordinate value of the scaling embedding. -/
theorem p5ScaleZ7_val (q : Nat) (hq : 0 < q) {d : Nat} (x : Z7Point d) (i : Fin d) :
    ((p5ScaleZ7 q hq x) i).val = (x i).val * q := rfl

/-! ### Exact cyclic-distance scaling -/

/-- Exact scaling identity for the cyclic distance on `Z_7`:
`p5Cyc (7q) (a q) (b q) = q * p5Cyc 7 a b`.  Valid for every `q : Nat`. -/
theorem p5Cyc_mul_right (q : Nat) (a b : Fin 7) :
    p5Cyc (7 * q) (a.val * q) (b.val * q) = q * p5Cyc 7 a.val b.val := by
  unfold p5Cyc
  have hnum : a.val * q + 7 * q - b.val * q = (a.val + 7 - b.val) * q := by
    rw [← Nat.add_mul, ← Nat.sub_mul]
  rw [hnum, Nat.mul_mod_mul_right]
  change min (((a.val + 7 - b.val) % 7) * q)
      (7 * q - ((a.val + 7 - b.val) % 7) * q)
    = q * min ((a.val + 7 - b.val) % 7) (7 - ((a.val + 7 - b.val) % 7))
  rw [← Nat.sub_mul]
  rw [Nat.mul_min_mul_right]
  rw [Nat.mul_comm (min ((a.val + 7 - b.val) % 7)
    (7 - ((a.val + 7 - b.val) % 7))) q]

/-- Threshold scaling: for `q > 0`, a conflict pair at resolution `q`
maps to a conflict pair in `Z_7`. -/
theorem p5Cyc_scale_lt {q : Nat} (hq : 0 < q) (a b : Fin 7)
    (h : p5Cyc 7 a.val b.val < 2) :
    p5Cyc (7 * q) (a.val * q) (b.val * q) < 2 * q := by
  rw [p5Cyc_mul_right q a b]
  have h2 : q * p5Cyc 7 a.val b.val < q * 2 :=
    Nat.mul_lt_mul_of_pos_left h hq
  rw [Nat.mul_comm 2 q]
  exact h2

/-- Threshold scaling equivalence for `q > 0`. -/
theorem p5Cyc_scale_lt_iff {q : Nat} (hq : 0 < q) (a b : Fin 7) :
    p5Cyc (7 * q) (a.val * q) (b.val * q) < 2 * q ↔ p5Cyc 7 a.val b.val < 2 := by
  rw [p5Cyc_mul_right q a b, Nat.mul_comm q (p5Cyc 7 a.val b.val)]
  exact Nat.mul_lt_mul_right hq

/-! ### Injectivity and conflict transfer -/

/-- The scaling embedding is injective for `q > 0`. -/
theorem p5ScaleZ7_inj (q : Nat) (hq : 0 < q) (d : Nat) :
    Function.Injective (p5ScaleZ7 (d := d) q hq) := by
  intro x y hxy
  funext i
  apply Fin.ext
  have hv : (x i).val * q = (y i).val * q := by
    have := congrArg (fun z : TorusPoint q d => (z i).val) hxy
    exact this
  exact Nat.mul_right_cancel hq hv

/-- A discrete conflict embeds into a resolution-`q` torus conflict. -/
theorem p5Z7Conflict_imp_torusConflict (q : Nat) (hq : 0 < q) {d : Nat}
    {x y : Z7Point d} (h : p5Z7Conflict d x y) :
    p5TorusConflict q d (p5ScaleZ7 q hq x) (p5ScaleZ7 q hq y) := by
  intro i
  exact p5Cyc_scale_lt hq (x i) (y i) (h i)

/-- Conversely, a resolution-`q` torus conflict between two scaled points
comes from a discrete `Z_7` conflict. -/
theorem torusConflict_scale_imp_p5Z7Conflict (q : Nat) (hq : 0 < q) {d : Nat}
    {x y : Z7Point d}
    (h : p5TorusConflict q d (p5ScaleZ7 q hq x) (p5ScaleZ7 q hq y)) :
    p5Z7Conflict d x y := by
  intro i
  exact (p5Cyc_scale_lt_iff hq (x i) (y i)).mp (h i)

/-- Equivalence of conflicts on scaled points. -/
theorem p5Z7Conflict_scale_iff (q : Nat) (hq : 0 < q) {d : Nat}
    (x y : Z7Point d) :
    p5TorusConflict q d (p5ScaleZ7 q hq x) (p5ScaleZ7 q hq y) ↔
      p5Z7Conflict d x y :=
  ⟨torusConflict_scale_imp_p5Z7Conflict q hq,
   p5Z7Conflict_imp_torusConflict q hq⟩

/-! ### Packing embedding -/

/-- Every discrete `Z_7^d` packing embeds as a resolution-`q` torus packing
of the same cardinality, for every `q > 0`. -/
theorem p5Z7Packing_scale_torus (q : Nat) (hq : 0 < q) {d : Nat}
    {S : List (Z7Point d)} (h : p5Z7Packing d S) :
    p5TorusPacking q d (S.map (p5ScaleZ7 q hq)) ∧
      (S.map (p5ScaleZ7 q hq)).length = S.length := by
  constructor
  · constructor
    · -- Nodup is preserved because the embedding is injective.
      refine List.Pairwise.map (p5ScaleZ7 q hq) ?_ h.1
      intro a b hab heq
      exact hab (p5ScaleZ7_inj q hq d heq)
    · -- Any conflict between embedded points would pull back to a discrete one.
      intro x hx y hy hxy hconf
      rw [List.mem_map] at hx hy
      rcases hx with ⟨a, ha, rfl⟩
      rcases hy with ⟨b, hb, rfl⟩
      have hab : a ≠ b := by
        intro hab
        apply hxy
        rw [hab]
      exact h.2 a ha b hb hab
        ((p5Z7Conflict_scale_iff q hq a b).mp hconf)
  · -- The list map preserves length.
    exact List.length_map (f := p5ScaleZ7 q hq)

/-- Corollary: a discrete `Z_7^d` packing of size `M` yields a
resolution-`q` torus packing of size `M` for every `q > 0`. -/
theorem p5Z7Packing_exists_torus_packing (q d : Nat) (hq : 0 < q)
    {S : List (Z7Point d)} (h : p5Z7Packing d S) :
    ∃ T : List (TorusPoint q d), p5TorusPacking q d T ∧ T.length = S.length :=
  ⟨S.map (p5ScaleZ7 q hq),
   (p5Z7Packing_scale_torus q hq h).1,
   (p5Z7Packing_scale_torus q hq h).2⟩

end Pod5

#print axioms Pod5.p5ScaleZ7_val
#print axioms Pod5.p5Cyc_mul_right
#print axioms Pod5.p5Cyc_scale_lt
#print axioms Pod5.p5Cyc_scale_lt_iff
#print axioms Pod5.p5ScaleZ7_inj
#print axioms Pod5.p5Z7Conflict_imp_torusConflict
#print axioms Pod5.torusConflict_scale_imp_p5Z7Conflict
#print axioms Pod5.p5Z7Conflict_scale_iff
#print axioms Pod5.p5Z7Packing_scale_torus
#print axioms Pod5.p5Z7Packing_exists_torus_packing

import Init
import Init.Omega

namespace Pod5

/-! ## Canonical vocabulary (WORKER_BRIEF §3) -/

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

/-! ## Product of coordinates and of lists -/

/-- Concatenate a `Z_7^{d1}` point and a `Z_7^{d2}` point into a
`Z_7^{d1+d2}` point. The first `d1` coordinates come from `x`, the remaining
`d2` coordinates come from `y`. -/
def p5Cat {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) : Z7Point (d1 + d2) :=
  fun i => Fin.addCases (motive := fun _ => Fin 7) x y i

/-- Explicit Cartesian-product list: all concatenated tuples `(x, y)` with
`x ∈ S` (outer loop) and `y ∈ T` (inner loop). -/
def p5ProductList {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    List (Z7Point (d1 + d2)) :=
  S.flatMap fun x => T.map fun y => p5Cat x y

/-! ## Coordinate lemmas -/

theorem p5Cat_castAdd {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (i : Fin d1) :
    p5Cat x y (Fin.castAdd d2 i) = x i := by
  simp [p5Cat]

theorem p5Cat_natAdd {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (j : Fin d2) :
    p5Cat x y (Fin.natAdd d1 j) = y j := by
  simp [p5Cat]

/-- Conflict characterization: a pair of concatenated points conflicts in
`Z_7^{d1+d2}` exactly when both of its coordinate blocks conflict. -/
theorem p5Z7Conflict_p5Cat {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    p5Z7Conflict (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
      p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y' := by
  constructor
  · intro h
    constructor
    · intro i
      have hi := h (Fin.castAdd d2 i)
      simpa [p5Cat] using hi
    · intro j
      have hj := h (Fin.natAdd d1 j)
      simpa [p5Cat] using hj
  · intro h i
    exact Fin.addCases
      (motive := fun i => p5Cyc 7 ((p5Cat x y) i).val ((p5Cat x' y') i).val < 2)
      (fun a => by simpa [p5Cat] using h.1 a)
      (fun b => by simpa [p5Cat] using h.2 b) i

/-- Injectivity of `p5Cat` in both blocks. -/
theorem p5Cat_injective {d1 d2 : Nat} {x x' : Z7Point d1} {y y' : Z7Point d2}
    (h : p5Cat x y = p5Cat x' y') : x = x' ∧ y = y' := by
  constructor
  · funext i
    have hi := congrFun h (Fin.castAdd d2 i)
    simpa [p5Cat] using hi
  · funext j
    have hj := congrFun h (Fin.natAdd d1 j)
    simpa [p5Cat] using hj

/-! ## Length and membership of the product list -/

theorem p5ProductList_length {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    (p5ProductList S T).length = S.length * T.length := by
  induction S with
  | nil => simp [p5ProductList]
  | cons x xs ih =>
      have hstep : p5ProductList (x :: xs) T =
          (T.map fun y => p5Cat x y) ++ p5ProductList xs T := by
        simp [p5ProductList, List.flatMap_cons]
      rw [hstep, List.length_append, List.length_map, ih, List.length_cons,
        Nat.add_mul, Nat.one_mul]
      exact Nat.add_comm _ _

theorem p5ProductList_mem {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    {u : Z7Point (d1 + d2)} :
    u ∈ p5ProductList S T ↔ ∃ x ∈ S, ∃ y ∈ T, p5Cat x y = u := by
  simp [p5ProductList, List.mem_flatMap, List.mem_map]

/-! ## Nodup of the product list -/

/-- A single row `y ↦ p5Cat x y` is duplicate-free when `T` is. -/
theorem p5Row_nodup {d1 d2 : Nat} (x : Z7Point d1) {T : List (Z7Point d2)}
    (hT : T.Nodup) : (T.map fun y => p5Cat x y).Nodup := by
  rw [List.nodup_iff_pairwise_ne] at hT ⊢
  exact List.Pairwise.map (fun y => p5Cat x y)
    (fun a b hne heq => hne (p5Cat_injective heq).2) hT

/-- Every row of an element `x` not occurring in `xs` is disjoint from the
product list over `xs`. -/
theorem p5Row_disjoint_product {d1 d2 : Nat} {x : Z7Point d1}
    {xs : List (Z7Point d1)} {T : List (Z7Point d2)} (hx : x ∉ xs) :
    ∀ a ∈ (T.map fun y => p5Cat x y), ∀ b ∈ p5ProductList xs T, a ≠ b := by
  intro a ha b hb heq
  rcases List.mem_map.mp ha with ⟨y, hyT, hay⟩
  rcases p5ProductList_mem.mp hb with ⟨x', hx', y', hy'T, hbx'y'⟩
  subst hay
  subst hbx'y'
  have hxeq : x = x' := (p5Cat_injective heq).1
  exact hx (hxeq ▸ hx')

/-- The Cartesian product list of two duplicate-free lists is duplicate-free. -/
theorem p5ProductList_nodup {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : S.Nodup) (hT : T.Nodup) : (p5ProductList S T).Nodup := by
  induction S with
  | nil => simp [p5ProductList]
  | cons x xs ih =>
      have hcons := List.nodup_cons.mp hS
      have hxnot : x ∉ xs := hcons.1
      have hxs : xs.Nodup := hcons.2
      have hstep : p5ProductList (x :: xs) T =
          (T.map fun y => p5Cat x y) ++ p5ProductList xs T := by
        simp [p5ProductList, List.flatMap_cons]
      rw [hstep, List.nodup_append]
      exact ⟨p5Row_nodup x hT, ih hxs, fun a ha b hb => p5Row_disjoint_product hxnot a ha b hb⟩

/-! ## Pairwise non-conflict of the product list -/

/-- If `S` and `T` are packings, then distinct elements of the product list
never conflict. -/
theorem p5ProductList_noConflict {d1 d2 : Nat} {S : List (Z7Point d1)}
    {T : List (Z7Point d2)} (hS : p5Z7Packing d1 S) (hT : p5Z7Packing d2 T) :
    ∀ u ∈ p5ProductList S T, ∀ v ∈ p5ProductList S T, u ≠ v →
      ¬ p5Z7Conflict (d1 + d2) u v := by
  intro u hu v hv hne hconf
  rcases p5ProductList_mem.mp hu with ⟨x, hxS, y, hyT, huxy⟩
  rcases p5ProductList_mem.mp hv with ⟨x', hxS', y', hyT', hvxy⟩
  subst huxy
  subst hvxy
  have hsplit := (p5Z7Conflict_p5Cat x x' y y').mp hconf
  by_cases hxx : x = x'
  · subst hxx
    have hyy : y ≠ y' := by
      intro hyy
      subst hyy
      exact hne rfl
    exact hT.2 y hyT y' hyT' hyy hsplit.2
  · exact hS.2 x hxS x' hxS' hxx hsplit.1

/-! ## Main theorem: supermultiplicativity -/

/-- The Cartesian product of a `d1`-dimensional `Z_7` packing of size `|S|` and
a `d2`-dimensional `Z_7` packing of size `|T|` is a `(d1+d2)`-dimensional `Z_7`
packing of size `|S| * |T|`. -/
theorem p5Z7Packing_product {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : p5Z7Packing d1 S) (hT : p5Z7Packing d2 T) :
    p5Z7Packing (d1 + d2) (p5ProductList S T) ∧
      (p5ProductList S T).length = S.length * T.length := by
  constructor
  · exact ⟨p5ProductList_nodup hS.1 hT.1, p5ProductList_noConflict hS hT⟩
  · exact p5ProductList_length S T

end Pod5

#print axioms Pod5.p5Cat_castAdd
#print axioms Pod5.p5Cat_natAdd
#print axioms Pod5.p5Z7Conflict_p5Cat
#print axioms Pod5.p5Cat_injective
#print axioms Pod5.p5ProductList_length
#print axioms Pod5.p5ProductList_mem
#print axioms Pod5.p5Row_nodup
#print axioms Pod5.p5Row_disjoint_product
#print axioms Pod5.p5ProductList_nodup
#print axioms Pod5.p5ProductList_noConflict
#print axioms Pod5.p5Z7Packing_product

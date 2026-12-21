import Init
import Init.Omega

namespace Pod5

/-! ## Canonical definitions (from WORKER_BRIEF §3) -/

/-- Cyclic distance on `Z/n`: `min d (n-d)` with `d = (a + n - b) % n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- Two `Z_7^d` points conflict when all coordinates are equal or adjacent in `C_7`. -/
def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

/-- A `Z_7^d` packing: a duplicate-free list with no conflicting distinct pair. -/
def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Theta(C7) >= M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-! ## Joining coordinates -/

/-- Concatenate a `Z_7^d` function and a `Z_7^e` function into a `Z_7^(d+e)`
function (the first `d` coordinates are `x`, the last `e` coordinates are `y`). -/
def p5Join {d e : Nat} (x : Z7Point d) (y : Z7Point e) : Z7Point (d + e) :=
  fun i =>
    if h : i.val < d then x ⟨i.val, h⟩
    else y ⟨i.val - d, by have := i.isLt; omega⟩

/-- First-coordinate projection on `Z_7^(d+e)`. -/
def p5Left {d e : Nat} (z : Z7Point (d + e)) : Z7Point d :=
  fun i => z ⟨i.val, by have := i.isLt; omega⟩

/-- Last-coordinate projection on `Z_7^(d+e)`. -/
def p5Right {d e : Nat} (z : Z7Point (d + e)) : Z7Point e :=
  fun i => z ⟨d + i.val, by have := i.isLt; omega⟩

theorem p5Left_join {d e : Nat} (x : Z7Point d) (y : Z7Point e) :
    p5Left (p5Join x y) = x := by
  funext i
  simp only [p5Left, p5Join]
  have hi : i.val < d := i.isLt
  simp [hi]

theorem p5Right_join {d e : Nat} (x : Z7Point d) (y : Z7Point e) :
    p5Right (p5Join x y) = y := by
  funext i
  simp only [p5Right, p5Join]
  have hn : ¬ (d + i.val < d) := by omega
  simp [hn, Nat.add_sub_cancel_left]

/-- `p5Join` is injective (indeed a bijection onto `Z_7^(d+e)`). -/
theorem p5Join_inj {d e : Nat} {x₁ x₂ : Z7Point d} {y₁ y₂ : Z7Point e}
    (h : p5Join x₁ y₁ = p5Join x₂ y₂) : x₁ = x₂ ∧ y₁ = y₂ := by
  constructor
  · have hleft := congrArg p5Left h
    simpa [p5Left_join] using hleft
  · have hright := congrArg p5Right h
    simpa [p5Right_join] using hright

/-! ## Product of packings -/

/-- Cartesian product of lists of points, glued with `p5Join`. -/
def p5Prod {d e : Nat} (A : List (Z7Point d)) (B : List (Z7Point e)) :
    List (Z7Point (d + e)) :=
  A.flatMap (fun x => B.map (fun y => p5Join x y))

/-- Membership characterization of the product. -/
theorem mem_p5Prod {d e : Nat} {A : List (Z7Point d)} {B : List (Z7Point e)}
    {z : Z7Point (d + e)} :
    z ∈ p5Prod A B ↔ ∃ x ∈ A, ∃ y ∈ B, p5Join x y = z := by
  simp [p5Prod, List.mem_flatMap, List.mem_map]

/-- A map injective on distinct elements preserves `Nodup`. -/
theorem nodup_map_of_inj {α β : Type} {f : α → β}
    (hf : ∀ a b : α, f a = f b → a = b) {l : List α} (h : l.Nodup) :
    (l.map f).Nodup :=
  List.Pairwise.map f (fun a b hne heq => hne (hf a b heq)) h

theorem p5Prod_nodup {d e : Nat} {A : List (Z7Point d)} {B : List (Z7Point e)}
    (hA : A.Nodup) (hB : B.Nodup) : (p5Prod A B).Nodup := by
  unfold p5Prod
  unfold List.Nodup
  rw [List.pairwise_flatMap]
  constructor
  · intro x _hx
    exact nodup_map_of_inj (fun y₁ y₂ h => (p5Join_inj h).2) hB
  · refine hA.imp ?_
    intro x₁ x₂ hne z hz w hw
    rw [List.mem_map] at hz hw
    obtain ⟨y₁, _hy₁, rfl⟩ := hz
    obtain ⟨y₂, _hy₂, rfl⟩ := hw
    intro heq
    exact hne (p5Join_inj heq).1

/-- Length of the glued product. -/
theorem p5Prod_length {d e : Nat} (A : List (Z7Point d)) (B : List (Z7Point e)) :
    (p5Prod A B).length = A.length * B.length := by
  induction A with
  | nil => simp [p5Prod]
  | cons x xs ih =>
      have h : p5Prod (x :: xs) B =
          B.map (fun y => p5Join x y) ++ p5Prod xs B := rfl
      rw [h, List.length_append, List.length_map, ih]
      simp only [List.length_cons]
      rw [Nat.succ_mul, Nat.add_comm]

/-- Restricting a conflict on `d+e` coordinates gives conflicts on both halves. -/
theorem p5Z7Conflict_join {d e : Nat} {x₁ x₂ : Z7Point d} {y₁ y₂ : Z7Point e}
    (h : p5Z7Conflict (d + e) (p5Join x₁ y₁) (p5Join x₂ y₂)) :
    p5Z7Conflict d x₁ x₂ ∧ p5Z7Conflict e y₁ y₂ := by
  constructor
  · intro i
    have hi := h ⟨i.val, by have := i.isLt; omega⟩
    have hlt : i.val < d := i.isLt
    simpa [p5Join, hlt] using hi
  · intro i
    have hi := h ⟨d + i.val, by have := i.isLt; omega⟩
    have hn : ¬ (d + i.val < d) := by omega
    simpa [p5Join, hn, Nat.add_sub_cancel_left] using hi

/-- Product of two `Z_7` packings is a `Z_7` packing in the summed dimension. -/
theorem p5Prod_packing {d e : Nat} {A : List (Z7Point d)} {B : List (Z7Point e)}
    (hA : p5Z7Packing d A) (hB : p5Z7Packing e B) :
    p5Z7Packing (d + e) (p5Prod A B) := by
  refine ⟨p5Prod_nodup hA.1 hB.1, ?_⟩
  intro z hz w hw hne hconf
  obtain ⟨x, hx, y, hy, rfl⟩ := (mem_p5Prod.mp hz)
  obtain ⟨x', hx', y', hy', rfl⟩ := (mem_p5Prod.mp hw)
  have hc := p5Z7Conflict_join hconf
  by_cases hxx : x = x'
  · subst hxx
    have hyy : y ≠ y' := by
      intro hyy
      subst hyy
      exact hne rfl
    exact hB.2 y hy y' hy' hyy hc.2
  · exact hA.2 x hx x' hx' hxx hc.1

/-! ## The power theorem -/

/-- From one packing of size `M` in dimension `d`, one obtains packings of size
`M^k` in dimension `d*k` for every `k`. -/
theorem p5Z7Packing_pow {d : Nat} {S : List (Z7Point d)} (hS : p5Z7Packing d S) :
    ∀ k : Nat, ∃ T : List (Z7Point (d * k)),
      p5Z7Packing (d * k) T ∧ T.length = S.length ^ k := by
  intro k
  induction k with
  | zero =>
      refine ⟨[fun i => Fin.elim0 i], ?_, ?_⟩
      · constructor
        · simp
        · intro x hx y hy hne
          simp only [List.mem_singleton] at hx hy
          subst hx
          subst hy
          exact absurd rfl hne
      · simp
  | succ k ih =>
      obtain ⟨T, hT, hlen⟩ := ih
      refine ⟨p5Prod T S, ?_, ?_⟩
      · exact p5Prod_packing hT hS
      · rw [p5Prod_length, hlen, Nat.pow_succ]

/-- `ThetaGe M d` from a single `Z_7^d` packing of size `M`. -/
theorem p5ThetaGe_of_z7Packing {d : Nat} {S : List (Z7Point d)}
    (hS : p5Z7Packing d S) : ThetaGe S.length d := by
  intro k
  exact p5Z7Packing_pow hS k

/-- `ThetaGe M d` from any `Z_7^d` packing of size at least `M`, by passing to
the prefix of length `M^k` of the product packing. -/
theorem p5ThetaGe_of_z7PackingAtLeast {d M : Nat} {S : List (Z7Point d)}
    (hS : p5Z7Packing d S) (hM : M ≤ S.length) : ThetaGe M d := by
  intro k
  obtain ⟨T, hT, hlen⟩ := p5Z7Packing_pow hS k
  have hpow : M ^ k ≤ S.length ^ k := Nat.pow_le_pow_left hM k
  have hle : M ^ k ≤ T.length := by rw [hlen]; exact hpow
  refine ⟨T.take (M ^ k), ?_, ?_⟩
  · constructor
    · exact hT.1.take
    · intro x hx y hy hne
      exact hT.2 x (List.mem_of_mem_take hx) y (List.mem_of_mem_take hy) hne
  · rw [List.length_take, Nat.min_eq_left hle]

end Pod5

#print axioms Pod5.p5Left_join
#print axioms Pod5.p5Right_join
#print axioms Pod5.p5Join_inj
#print axioms Pod5.mem_p5Prod
#print axioms Pod5.nodup_map_of_inj
#print axioms Pod5.p5Prod_nodup
#print axioms Pod5.p5Prod_length
#print axioms Pod5.p5Z7Conflict_join
#print axioms Pod5.p5Prod_packing
#print axioms Pod5.p5Z7Packing_pow
#print axioms Pod5.p5ThetaGe_of_z7Packing
#print axioms Pod5.p5ThetaGe_of_z7PackingAtLeast

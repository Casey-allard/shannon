import Init
import Init.Omega

namespace Pod5

/-! Canonical vocabulary from `WORKER_BRIEF.md` §3. -/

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

/-! Grid refinement. -/

/-- Scaling the cyclic coordinate grid by a positive factor `r` scales the
cyclic distance by exactly `r`. -/
theorem p5Cyc_mul (n r : Nat) (_hn : 0 < n) (_hr : 0 < r)
    (a b : Fin n) :
    p5Cyc (n * r) (a.val * r) (b.val * r)
      = r * p5Cyc n a.val b.val := by
  unfold p5Cyc
  dsimp only
  have hsub : a.val * r + n * r - b.val * r = (a.val + n - b.val) * r := by
    rw [Nat.sub_mul, Nat.add_mul]
  rw [hsub]
  rw [Nat.mul_mod_mul_right]
  rw [← Nat.sub_mul]
  rw [Nat.mul_min_mul_right]
  exact Nat.mul_comm _ _

/-- Multiply every integer torus numerator by a positive factor `r`.
The positivity assumption is necessary for the codomain bound: when `r = 0`
no coordinate of `TorusPoint (q * 0) d` exists in positive dimension. -/
def p5ScaleTorus (q d r : Nat) (hr : 0 < r)
    (x : TorusPoint q d) : TorusPoint (q * r) d :=
  fun i =>
    ⟨(x i).val * r, by
      have hlt : (x i).val * r < (7 * q) * r :=
        Nat.mul_lt_mul_of_pos_right (x i).isLt hr
      simpa [Nat.mul_assoc] using hlt⟩

@[simp] theorem p5ScaleTorus_val (q d r : Nat) (hr : 0 < r)
    (x : TorusPoint q d) (i : Fin d) :
    ((p5ScaleTorus q d r hr x) i).val = (x i).val * r := rfl

/-- Grid scaling is injective for every positive refinement factor. -/
theorem p5ScaleTorus_inj (q d r : Nat) (hr : 0 < r) :
    Function.Injective (p5ScaleTorus q d r hr) := by
  intro x y hxy
  funext i
  apply Fin.ext
  have hi : p5ScaleTorus q d r hr x i = p5ScaleTorus q d r hr y i :=
    congrFun hxy i
  have hval : (x i).val * r = (y i).val * r := by
    simpa using congrArg Fin.val hi
  exact Nat.mul_right_cancel hr hval

/-- Scaling the grid by `r > 0` preserves and reflects torus conflicts. -/
theorem p5TorusConflict_scale_iff (q d r : Nat) (hr : 0 < r)
    (x y : TorusPoint q d) :
    p5TorusConflict (q * r) d
        (p5ScaleTorus q d r hr x) (p5ScaleTorus q d r hr y)
      ↔ p5TorusConflict q d x y := by
  by_cases hq : q = 0
  · subst q
    constructor
    · intro _ i
      exact absurd (x i).isLt (Nat.not_lt_zero _)
    · intro _ i
      exact absurd (x i).isLt (Nat.not_lt_zero _)
  · have hn : 0 < 7 * q := by omega
    unfold p5TorusConflict
    apply forall_congr'
    intro i
    have hcyc := p5Cyc_mul (7 * q) r hn hr (x i) (y i)
    have hcyc' :
        p5Cyc (7 * (q * r)) ((x i).val * r) ((y i).val * r)
          = r * p5Cyc (7 * q) (x i).val (y i).val := by
      simpa [Nat.mul_assoc] using hcyc
    rw [p5ScaleTorus_val, p5ScaleTorus_val, hcyc']
    rw [← Nat.mul_assoc 2 q r]
    constructor
    · intro h
      have h' :
          p5Cyc (7 * q) (x i).val (y i).val * r < (2 * q) * r := by
        rwa [Nat.mul_comm r (p5Cyc (7 * q) (x i).val (y i).val)] at h
      exact Nat.lt_of_mul_lt_mul_right h'
    · intro h
      have h' :
          p5Cyc (7 * q) (x i).val (y i).val * r < (2 * q) * r :=
        Nat.mul_lt_mul_of_pos_right h hr
      rwa [Nat.mul_comm (p5Cyc (7 * q) (x i).val (y i).val) r] at h'

/-- Refining the rational torus grid by `r > 0` preserves packings and their
cardinality. -/
theorem p5TorusPacking_scale_grid
    {q d r : Nat} {S : List (TorusPoint q d)}
    (hr : 0 < r) (h : p5TorusPacking q d S) :
    p5TorusPacking (q * r) d (S.map (p5ScaleTorus q d r hr)) ∧
      (S.map (p5ScaleTorus q d r hr)).length = S.length := by
  let f := p5ScaleTorus q d r hr
  have hinj : Function.Injective f := p5ScaleTorus_inj q d r hr
  have hnodup : (S.map f).Nodup :=
    h.1.map f (fun a b hne heq => hne (hinj heq))
  have hsep :
      ∀ x ∈ S.map f, ∀ y ∈ S.map f, x ≠ y →
        ¬ p5TorusConflict (q * r) d x y := by
    intro x hx y hy hne hconf
    rw [List.mem_map] at hx hy
    rcases hx with ⟨x0, hx0, hx_eq⟩
    rcases hy with ⟨y0, hy0, hy_eq⟩
    subst x
    subst y
    have hne0 : x0 ≠ y0 := by
      intro hxy
      apply hne
      rw [hxy]
    exact h.2 x0 hx0 y0 hy0 hne0
      ((p5TorusConflict_scale_iff q d r hr x0 y0).mp hconf)
  exact ⟨⟨hnodup, hsep⟩, List.length_map (p5ScaleTorus q d r hr)⟩

/-- Existence corollary: any packing at resolution `q` yields, for every
`r > 0`, a packing of the same cardinality at resolution `q * r`. -/
theorem p5TorusPacking_scale_grid_exists
    {q d : Nat} {S : List (TorusPoint q d)}
    (h : p5TorusPacking q d S) :
    ∀ r : Nat, 0 < r →
      ∃ T : List (TorusPoint (q * r) d),
        p5TorusPacking (q * r) d T ∧ T.length = S.length := by
  intro r hr
  refine ⟨S.map (p5ScaleTorus q d r hr), ?_, ?_⟩
  · exact (p5TorusPacking_scale_grid hr h).1
  · exact (p5TorusPacking_scale_grid hr h).2

#print axioms p5Cyc_mul
#print axioms p5ScaleTorus_val
#print axioms p5ScaleTorus_inj
#print axioms p5TorusConflict_scale_iff
#print axioms p5TorusPacking_scale_grid
#print axioms p5TorusPacking_scale_grid_exists

end Pod5

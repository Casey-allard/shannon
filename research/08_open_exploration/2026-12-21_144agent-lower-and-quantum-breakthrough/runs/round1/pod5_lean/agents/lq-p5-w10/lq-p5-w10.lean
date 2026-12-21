/-
  lq-p5-w10.lean
  Pure-integer lower-bound predicates for Theta(C_7), with their arithmetic
  calculus, in Lean 4.32.2 using only core `Init` (`Init` + `Init.Omega`).
  Kernel-checked throughout.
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

/-- Two resolution-`q` torus points conflict if every cyclic coordinate
distance is `< 1`, i.e. `< 2q` in the `1/(2q)`-scaled integer metric. -/
def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q

/-- A resolution-`q` torus packing: nodup list, no distinct pair conflicts. -/
def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- Two `Z_7^d` points conflict in `C_7^{⊠d}` iff every coordinate is equal or
adjacent in `C_7` (cyclic distance `< 2`). -/
def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

/-- A discrete `Z_7^d` packing (independent set of `C_7^{⊠d}`). -/
def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Θ(C_7) ≥ M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Θ(C_7) ≥ a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! ## Arithmetic calculus of the lower-bound predicates -/

/-- Monotonicity in the integer packing size: a packing of size `M^k` yields
one of size `N^k` for every `N ≤ M` by taking the first `N^k` elements. -/
theorem p5ThetaGe_mono {M N d : Nat} (h : ThetaGe M d) (hNM : N ≤ M) :
    ThetaGe N d := by
  intro k
  obtain ⟨S, hpack, hlen⟩ := h k
  refine ⟨S.take (N ^ k), ?_, ?_⟩
  · refine ⟨?_, ?_⟩
    · exact List.Pairwise.take hpack.1
    · intro x hx y hy hxy
      exact hpack.2 x (List.mem_of_mem_take hx) y (List.mem_of_mem_take hy) hxy
  · rw [List.length_take, hlen]
    exact Nat.min_eq_left (Nat.pow_le_pow_left hNM k)

/-- Rational lower-bound transfer: if `(a/b)^d ≤ M` (for `b > 0`) and
`Θ(C_7) ≥ M^(1/d)`, then `Θ(C_7) ≥ a/b`. -/
theorem p5ThetaGeRat_of_bound (a b M d : Nat) (_hb : 0 < b)
    (hbound : a ^ d ≤ M * b ^ d) (h : ThetaGe M d) :
    ThetaGeRat a b d := by
  intro k
  obtain ⟨S, hpack, hlen⟩ := h k
  refine ⟨S, hpack, ?_⟩
  rw [Nat.pow_mul a d k, hlen, Nat.mul_comm (b ^ (d * k)) (M ^ k)]
  have hp : (a ^ d) ^ k ≤ M ^ k * b ^ (d * k) := by
    have h0 := Nat.pow_le_pow_left hbound k
    rwa [Nat.mul_pow, ← Nat.pow_mul b d k] at h0
  exact hp

/-- Denominator-`1` special case (integer lower bound from `ThetaGe`):
from ` Θ(C_7) ≥ M^(1/d)` and `a^d ≤ M`, conclude `Θ(C_7) ≥ a`. -/
theorem p5ThetaGeRat_of_ThetaGe {a M d : Nat} (h : ThetaGe M d)
    (ha : a ^ d ≤ M) : ThetaGeRat a 1 d := by
  apply p5ThetaGeRat_of_bound a 1 M d (by decide) ?_ h
  simpa using ha

/-- Transporting an existential packing claim across equal dimensions and
equal target sizes. -/
theorem p5ExistsPacking_congr {n n' L L' : Nat} (hn : n = n') (hL : L = L')
    (h : ∃ S : List (Z7Point n), p5Z7Packing n S ∧ S.length = L) :
    ∃ S : List (Z7Point n'), p5Z7Packing n' S ∧ S.length = L' := by
  subst hn
  subst hL
  exact h

/-- Index-doubling / powering: a `Z_7^d` packing of size `M` (multiplicatively
lifted) gives `Θ(C_7) ≥ (M^a)^(1/(d*a)) = M^(1/d)`. -/
theorem p5ThetaGe_double_index {M d a : Nat} (h : ThetaGe M d) :
    ThetaGe (M ^ a) (d * a) := by
  intro k
  have hk := h (a * k)
  exact p5ExistsPacking_congr (Nat.mul_assoc d a k).symm (Nat.pow_mul M a k) hk

/-- The exact integer side inequality behind the `d = 5` baseline corollary:
`32588407547461085^5 ≤ 368 * (10^16)^5`.  Checked by kernel `decide`. -/
theorem p5BaselineSideInequality :
    32588407547461085 ^ 5 ≤ 368 * (10 ^ 16) ^ 5 := by
  decide

/-- Exact-arithmetic `d = 5` corollary: a packing of size `368` in `Z_7^5`
(one more than the current certified discrete record `367`) certifies the
certified baseline lower bound `Θ(C_7) ≥ 32588407547461085 / 10^16
= 3.2588407547461085`. -/
theorem p5ThetaGe368_implies_baseline (h : ThetaGe 368 5) :
    ThetaGeRat 32588407547461085 (10 ^ 16) 5 := by
  exact p5ThetaGeRat_of_bound 32588407547461085 (10 ^ 16) 368 5 (by decide)
    p5BaselineSideInequality h

/-! ## Additional arithmetic corollaries -/

/-- The trivial rational lower bound `Θ(C_7) ≥ 1` (singleton packings in every
dimension). -/
theorem p5ThetaGeRat_one (d : Nat) : ThetaGeRat 1 1 d := by
  intro k
  -- a singleton list with the all-zero point is a packing, length 1
  let z : Z7Point (d * k) := fun _ => (0 : Fin 7)
  refine ⟨[z], ?_, ?_⟩
  · refine ⟨?_, ?_⟩
    · simp
    · intro x hx y hy hxy
      rw [List.mem_singleton] at hx hy
      subst hx
      subst hy
      intro _
      exact hxy rfl
  · simp

/-- Monotonicity in the numerator of the rational lower bound. -/
theorem p5ThetaGeRat_mono_num {a a' b d : Nat} (h : ThetaGeRat a b d)
    (ha : a' ≤ a) : ThetaGeRat a' b d := by
  intro k
  obtain ⟨S, hpack, hle⟩ := h k
  refine ⟨S, hpack, ?_⟩
  exact Nat.le_trans (Nat.pow_le_pow_left ha (d * k)) hle

/-- Monotonicity in the denominator of the rational lower bound. -/
theorem p5ThetaGeRat_mono_den {a b b' d : Nat} (h : ThetaGeRat a b d)
    (hb : b ≤ b') : ThetaGeRat a b' d := by
  intro k
  obtain ⟨S, hpack, hle⟩ := h k
  refine ⟨S, hpack, ?_⟩
  exact Nat.le_trans hle
    (Nat.mul_le_mul_right S.length (Nat.pow_le_pow_left hb (d * k)))

/-- Scaling numerator and denominator by a common factor. -/
theorem p5ThetaGeRat_scale {a b c d : Nat} (h : ThetaGeRat a b d) :
    ThetaGeRat (a * c) (b * c) d := by
  intro k
  obtain ⟨S, hpack, hle⟩ := h k
  refine ⟨S, hpack, ?_⟩
  rw [Nat.mul_pow, Nat.mul_pow]
  have hm := Nat.mul_le_mul_right (c ^ (d * k)) hle
  -- hm : a^(d*k) * c^(d*k) ≤ (b^(d*k) * S.length) * c^(d*k)
  calc
    a ^ (d * k) * c ^ (d * k)
        ≤ (b ^ (d * k) * S.length) * c ^ (d * k) := hm
    _ = b ^ (d * k) * c ^ (d * k) * S.length := by
        rw [Nat.mul_assoc, Nat.mul_comm S.length (c ^ (d * k)),
            ← Nat.mul_assoc]

/-- Comparison transfer of rational lower bounds: if `Θ ≥ a/b` with `b > 0`
and `c * b ≤ a * e` (the cross-multiplied form of `c/e ≤ a/b` when `e > 0`),
then `Θ ≥ c/e`.  The formal implication does not require `e > 0`: at `e = 0`
the side condition forces `c = 0`, and the conclusion still holds. -/
theorem p5ThetaGeRat_of_le_ratio {a b c e d : Nat} (hb : 0 < b)
    (h : ThetaGeRat a b d) (hce : c * b ≤ a * e) :
    ThetaGeRat c e d := by
  intro k
  obtain ⟨S, hpack, hle⟩ := h k
  refine ⟨S, hpack, ?_⟩
  -- Raise cross-multiplied inequality to the k-th power.
  have hcross : (c * b) ^ (d * k) ≤ (a * e) ^ (d * k) :=
    Nat.pow_le_pow_left hce (d * k)
  rw [Nat.mul_pow, Nat.mul_pow] at hcross
  -- hcross : c^n * b^n ≤ a^n * e^n
  -- hle : a^n ≤ b^n * S.length
  have hstep : a ^ (d * k) * e ^ (d * k) ≤ b ^ (d * k) * S.length * e ^ (d * k) :=
    Nat.mul_le_mul_right (e ^ (d * k)) hle
  have hcomb : c ^ (d * k) * b ^ (d * k) ≤ b ^ (d * k) * S.length * e ^ (d * k) :=
    Nat.le_trans hcross hstep
  have hcomb' : c ^ (d * k) * b ^ (d * k) ≤
      (S.length * e ^ (d * k)) * b ^ (d * k) := by
    calc
      c ^ (d * k) * b ^ (d * k)
          ≤ b ^ (d * k) * S.length * e ^ (d * k) := hcomb
      _ = (S.length * e ^ (d * k)) * b ^ (d * k) := by
          rw [Nat.mul_assoc, Nat.mul_comm (b ^ (d * k))]
  -- cancel the positive factor b^(d*k)
  have hpos : 0 < b ^ (d * k) := Nat.pow_pos hb
  have hcancel : c ^ (d * k) ≤ S.length * e ^ (d * k) :=
    Nat.le_of_mul_le_mul_right hcomb' hpos
  rwa [Nat.mul_comm (e ^ (d * k)) S.length]

end Pod5

-- Axiom audit: every exported theorem is checked individually.
#print axioms Pod5.p5ThetaGe_mono
#print axioms Pod5.p5ThetaGeRat_of_bound
#print axioms Pod5.p5ThetaGeRat_of_ThetaGe
#print axioms Pod5.p5ExistsPacking_congr
#print axioms Pod5.p5ThetaGe_double_index
#print axioms Pod5.p5BaselineSideInequality
#print axioms Pod5.p5ThetaGe368_implies_baseline
#print axioms Pod5.p5ThetaGeRat_one
#print axioms Pod5.p5ThetaGeRat_mono_num
#print axioms Pod5.p5ThetaGeRat_mono_den
#print axioms Pod5.p5ThetaGeRat_scale
#print axioms Pod5.p5ThetaGeRat_of_le_ratio

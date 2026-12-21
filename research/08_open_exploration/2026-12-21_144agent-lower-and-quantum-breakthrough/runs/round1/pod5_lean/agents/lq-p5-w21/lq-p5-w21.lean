/-
  lq-p5-w21 — "rational_bound_implications"

  Self-contained Lean 4.32.2 (Init only) module turning packing / ThetaGe facts
  into exact decimal rational lower bounds.

  No Mathlib, no Std, no Lake.  No forbidden placeholder tactics or
  non-kernel declarations; every definition and theorem is contained in this
  file and type-checked by the Lean kernel.  All side inequalities are checked
  by the kernel `decide` tactic (no `Lean.ofReduceBool`).

  Canonical definitions `ThetaGe` and `ThetaGeRat` are copied verbatim from
  Pod 5 WORKER_BRIEF.md §3.
-/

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
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2   -- equal or adjacent in C7

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Pure-integer form of `Theta(C7) >= M^(1/d)`: for every `k` there is a
`Z_7^(d*k)` packing of size `M^k`. -/
def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k

/-- Pure-integer rational form: `Theta(C7) >= a/b`. -/
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length

/-! ## 1. General implication: one finite inequality lifts to all `k` -/

/-- If all `d`-th power inequalities are known at the seed level,
`a^d ≤ M * b^d`, then `ThetaGe M d` implies `ThetaGeRat a b d`.
The `k`-th case follows by raising `a^d ≤ M * b^d` to the `k`-th power and
using `S.length = M^k`.  `hb : 0 < b` is the denominator positivity side
condition required by the statement. -/
theorem p5ThetaGeRat_of_ineq {a b d M : Nat} (hb : 0 < b)
    (hineq : a ^ d ≤ M * b ^ d) (h : ThetaGe M d) : ThetaGeRat a b d := by
  intro k
  have _ : 0 < b ^ k := Nat.pow_pos hb
  obtain ⟨S, hpack, hlen⟩ := h k
  refine ⟨S, hpack, ?_⟩
  have h1 : (a ^ d) ^ k ≤ (M * b ^ d) ^ k := Nat.pow_le_pow_left hineq k
  rw [Nat.mul_pow, ← Nat.pow_mul, ← Nat.pow_mul] at h1
  -- h1 : a ^ (d * k) ≤ M ^ k * b ^ (d * k)
  rw [hlen, Nat.mul_comm (b ^ (d * k)) (M ^ k)]
  exact h1

/-! ## 2. Optional comparison wrapper without reals -/

/-- Monotonicity of the rational lower bound at a fixed dimension `d`.
If `a' / b' ≤ a / b` (cross-multiplied `a' * b ≤ a * b'`) and
`Theta(C7) ≥ a / b`, then `Theta(C7) ≥ a' / b'`.  Pure `Nat`, no reals. -/
theorem p5ThetaGeRat_mono {a b a' b' d : Nat} (hb : 0 < b) (hb' : 0 < b')
    (hle : a' * b ≤ a * b') (h : ThetaGeRat a b d) : ThetaGeRat a' b' d := by
  intro k
  have _ : 0 < b' ^ k := Nat.pow_pos hb'
  obtain ⟨S, hpack, hlen⟩ := h k
  refine ⟨S, hpack, ?_⟩
  have h1 : (a' * b) ^ (d * k) ≤ (a * b') ^ (d * k) :=
    Nat.pow_le_pow_left hle (d * k)
  rw [Nat.mul_pow, Nat.mul_pow] at h1
  have h2 : a ^ (d * k) ≤ b ^ (d * k) * S.length := hlen
  have h6 : a ^ (d * k) * b' ^ (d * k) ≤
      (b ^ (d * k) * S.length) * b' ^ (d * k) :=
    Nat.mul_le_mul_right (b' ^ (d * k)) h2
  have h7 : a' ^ (d * k) * b ^ (d * k) ≤
      (b ^ (d * k) * S.length) * b' ^ (d * k) :=
    Nat.le_trans h1 h6
  rw [Nat.mul_comm (a' ^ (d * k)) (b ^ (d * k))] at h7
  rw [Nat.mul_assoc] at h7
  have hpos : 0 < b ^ (d * k) := Nat.pow_pos hb
  have h8 : a' ^ (d * k) ≤ S.length * b' ^ (d * k) :=
    Nat.le_of_mul_le_mul_left h7 hpos
  rw [Nat.mul_comm (b' ^ (d * k)) S.length]
  exact h8

/-- Strict-comparison corollary ("root gt" in pure-integer form): if
`Theta(C7) ≥ a / b` and `c / e < a / b` (i.e. `c * b < a * e`), then in
particular `Theta(C7) ≥ c / e`.  No real numbers are used. -/
theorem p5ThetaGeRat_implies_root_gt {a b c e d : Nat} (hb : 0 < b) (he : 0 < e)
    (hlt : c * b < a * e) (h : ThetaGeRat a b d) : ThetaGeRat c e d :=
  p5ThetaGeRat_mono hb he (Nat.le_of_lt hlt) h

/-! ## 3. Seed-record decimal certificates (d = 4..8)

For each seed record `(d, M)` we take the largest integer `A_d` with
`A_d^d ≤ M * 1000^d`, i.e. `A_d = floor(1000 * M^(1/d))`:

| d | M     | A_d  |
|---|-------|------|
| 4 | 108   | 3223 |
| 5 | 367   | 3257 |
| 6 | 1118  | 3221 |
| 7 | 3686  | 3232 |
| 8 | 12143 | 3239 |
-/

def p5A4 : Nat := 3223
def p5A5 : Nat := 3257
def p5A6 : Nat := 3221
def p5A7 : Nat := 3232
def p5A8 : Nat := 3239

/-- Kernel-checked side inequality for d=4, M=108: `3223^4 ≤ 108 * 1000^4`. -/
theorem p5SeedD4_ineq : p5A4 ^ 4 ≤ 108 * 1000 ^ 4 := by decide

/-- Maximality of `A_4`: `108 * 1000^4 < 3224^4`. -/
theorem p5SeedD4_strict : 108 * 1000 ^ 4 < (p5A4 + 1) ^ 4 := by decide

theorem p5SeedD4_decimal : ThetaGe 108 4 → ThetaGeRat p5A4 1000 4 :=
  fun h => p5ThetaGeRat_of_ineq (by decide) p5SeedD4_ineq h

/-- Kernel-checked side inequality for d=5, M=367: `3257^5 ≤ 367 * 1000^5`. -/
theorem p5SeedD5_ineq : p5A5 ^ 5 ≤ 367 * 1000 ^ 5 := by decide

/-- Maximality of `A_5`: `367 * 1000^5 < 3258^5`. -/
theorem p5SeedD5_strict : 367 * 1000 ^ 5 < (p5A5 + 1) ^ 5 := by decide

theorem p5SeedD5_decimal : ThetaGe 367 5 → ThetaGeRat p5A5 1000 5 :=
  fun h => p5ThetaGeRat_of_ineq (by decide) p5SeedD5_ineq h

/-- Kernel-checked side inequality for d=6, M=1118: `3221^6 ≤ 1118 * 1000^6`. -/
theorem p5SeedD6_ineq : p5A6 ^ 6 ≤ 1118 * 1000 ^ 6 := by decide

/-- Maximality of `A_6`: `1118 * 1000^6 < 3222^6`. -/
theorem p5SeedD6_strict : 1118 * 1000 ^ 6 < (p5A6 + 1) ^ 6 := by decide

theorem p5SeedD6_decimal : ThetaGe 1118 6 → ThetaGeRat p5A6 1000 6 :=
  fun h => p5ThetaGeRat_of_ineq (by decide) p5SeedD6_ineq h

/-- Kernel-checked side inequality for d=7, M=3686: `3232^7 ≤ 3686 * 1000^7`. -/
theorem p5SeedD7_ineq : p5A7 ^ 7 ≤ 3686 * 1000 ^ 7 := by decide

/-- Maximality of `A_7`: `3686 * 1000^7 < 3233^7`. -/
theorem p5SeedD7_strict : 3686 * 1000 ^ 7 < (p5A7 + 1) ^ 7 := by decide

theorem p5SeedD7_decimal : ThetaGe 3686 7 → ThetaGeRat p5A7 1000 7 :=
  fun h => p5ThetaGeRat_of_ineq (by decide) p5SeedD7_ineq h

/-- Kernel-checked side inequality for d=8, M=12143: `3239^8 ≤ 12143 * 1000^8`. -/
theorem p5SeedD8_ineq : p5A8 ^ 8 ≤ 12143 * 1000 ^ 8 := by decide

/-- Maximality of `A_8`: `12143 * 1000^8 < 3240^8`. -/
theorem p5SeedD8_strict : 12143 * 1000 ^ 8 < (p5A8 + 1) ^ 8 := by decide

theorem p5SeedD8_decimal : ThetaGe 12143 8 → ThetaGeRat p5A8 1000 8 :=
  fun h => p5ThetaGeRat_of_ineq (by decide) p5SeedD8_ineq h

/-! ## 4. d=5 improvement certificate and 16-digit baseline

`368^(1/5) ≈ 3.259639438693`, so `floor(1000 * 368^(1/5)) = 3259`:

* `3259^5 = 367639191482300299 ≤ 368000000000000000 = 368 * 1000^5`;
* `3260^5 > 368 * 1000^5` (maximality).

The certified baseline decimal is `32588407547461085 / 10^16
= 3.2588407547461085`; it is weaker than `3259/1000` since
`32588407547461085 * 1000 = 32588407547461085000 < 32590000000000000000
= 3259 * 10^16`.
-/

def p5A5plus : Nat := 3259

/-- Kernel-checked side inequality for the d=5 improvement, M=368:
`3259^5 ≤ 368 * 1000^5`. -/
theorem p5D5_368_ineq : p5A5plus ^ 5 ≤ 368 * 1000 ^ 5 := by decide

/-- Maximality of `A5plus`: `368 * 1000^5 < 3260^5`. -/
theorem p5D5_368_strict : 368 * 1000 ^ 5 < (p5A5plus + 1) ^ 5 := by decide

theorem p5D5_368_decimal : ThetaGe 368 5 → ThetaGeRat p5A5plus 1000 5 :=
  fun h => p5ThetaGeRat_of_ineq (by decide) p5D5_368_ineq h

/-- Exact cross-multiplied comparison: `3259 / 1000 > 32588407547461085 / 10^16`. -/
theorem p5D5_368_beats_baseline :
    32588407547461085 * 1000 < p5A5plus * 10 ^ 16 := by decide

/-- Kernel-checked side inequality for the 16-digit baseline decimal:
`32588407547461085^5 ≤ 368 * (10^16)^5`. -/
theorem p5ThetaGe368_baseline_ineq :
    32588407547461085 ^ 5 ≤ 368 * (10 ^ 16) ^ 5 := by decide

theorem p5ThetaGe368_baseline :
    ThetaGe 368 5 → ThetaGeRat 32588407547461085 (10 ^ 16) 5 :=
  fun h => p5ThetaGeRat_of_ineq (by decide) p5ThetaGe368_baseline_ineq h

/-- The 16-digit baseline also follows from the sharper `3259 / 1000`
certificate by pure-integer monotonicity (no reals, no second `decide`). -/
theorem p5ThetaGe368_baseline_via_mono :
    ThetaGe 368 5 → ThetaGeRat 32588407547461085 (10 ^ 16) 5 :=
  fun h =>
    p5ThetaGeRat_implies_root_gt (by decide) (by decide)
      p5D5_368_beats_baseline (p5D5_368_decimal h)

end Pod5

#print axioms Pod5.p5ThetaGeRat_of_ineq
#print axioms Pod5.p5ThetaGeRat_mono
#print axioms Pod5.p5ThetaGeRat_implies_root_gt
#print axioms Pod5.p5SeedD4_ineq
#print axioms Pod5.p5SeedD4_strict
#print axioms Pod5.p5SeedD4_decimal
#print axioms Pod5.p5SeedD5_ineq
#print axioms Pod5.p5SeedD5_strict
#print axioms Pod5.p5SeedD5_decimal
#print axioms Pod5.p5SeedD6_ineq
#print axioms Pod5.p5SeedD6_strict
#print axioms Pod5.p5SeedD6_decimal
#print axioms Pod5.p5SeedD7_ineq
#print axioms Pod5.p5SeedD7_strict
#print axioms Pod5.p5SeedD7_decimal
#print axioms Pod5.p5SeedD8_ineq
#print axioms Pod5.p5SeedD8_strict
#print axioms Pod5.p5SeedD8_decimal
#print axioms Pod5.p5D5_368_ineq
#print axioms Pod5.p5D5_368_strict
#print axioms Pod5.p5D5_368_decimal
#print axioms Pod5.p5D5_368_beats_baseline
#print axioms Pod5.p5ThetaGe368_baseline_ineq
#print axioms Pod5.p5ThetaGe368_baseline
#print axioms Pod5.p5ThetaGe368_baseline_via_mono

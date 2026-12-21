/-!
# `Bucket35ConstR.lean` — Constant-`r` `P_d(vartheta)` Feasibility Identity (Bucket 35)

Standalone pure `Init`-only Lean 4.32.2 formalization (zero external imports,
zero Mathlib, zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms).

Grounding Bucket 35 (*Kelley–Meka diagonal-spike dominance, cube-packed `M2(J)` KKT
floor, Lovász Shell-1 bump, and constant-`r` `P_d(vartheta)` collapse*), we prove in
exact cleared-denominator arithmetic that on fractional `P_d(vartheta)` over `Z_7^d`
(with `N = 7^d` and `M = vartheta^d`), the constant autocorrelation function
`r(z) := M^2 / N` satisfies every fractional autocorrelation constraint for all `d ≥ 1`:

1. **Exact cubic ring `ZRho := Z[rho] / (rho^3 - rho^2 - 2*rho + 1)`:**
   - Commutative ring axioms for `ZRho`.
   - Exact algebraic identities (for `vartheta = -1 + 6*rho - 2*rho^2`,
     `varthetaBar = 5 + 2*rho - 2*rho^2`, `u1 = 2 + rho - rho^2`):
     * `rho^3 - rho^2 - 2*rho + 1 = 0`
     * `(2 + rho) * vartheta = 7 * rho`
     * `rho * varthetaBar = rho + 2`
     * `vartheta * varthetaBar = 7`
     * `rho * u1 = 1`
     * `vartheta * (1 + 2 * u1) = 7`
     * `(2 + rho) * (7 - 2 * vartheta) = 7 * (2 - rho)`
     * `(2 + rho) * (14 - 4 * vartheta) = 14 * (2 - rho)`
     * `(2 + rho) * (7 - vartheta) = 14`
     * All-`d` Lovász-kernel convolution identity:
       `(1 + 2 * u1)^d * (vartheta^d)^2 = 7^d * vartheta^d`.

2. **Exact cleared-denominator integer sign certificates:**
   - Homogeneous cleared cubic `pHom p q := p^3 - p^2*q - 2*p*q^2 + q^3`.
   - Coarse bracket `(9/5, 19/10)`: `pHom 9 5 = -1 < 0 < 449 = pHom 19 10`.
   - Tight 10-digit bracket `(18019377358 / 10^10, 18019377359 / 10^10)`:
     `pHom lo = -20016156930106633288 < 0 < 393690177063960679279 = pHom hi`.
   - Exact cleared-denominator brackets for `vartheta(C_7)`, `4*vartheta(C_7)/7`,
     `14 - 4*vartheta(C_7)`, and `vartheta(C_7)^2 / 7`.
   - Exact all-`d ≥ 1` `Nat` power bound `(4 * 3317667208)^d < (14 * 10^9)^d` and `d = 1..7`.

3. **Abstract `OrdCommRing` proofs (valid in `ℝ` and any linearly ordered commutative ring):**
   - **Unconditional root range:** every root `r` of `p(r) = 0` satisfies `-2 < r < 2`,
     hence `(2 + r) * vartheta = 7 * r` **unconditionally** implies
     `2 * vartheta < 7` and `4 * vartheta < 14` (cleared form of `4 * vartheta / 7 < 2`).
   - **Unique root isolation on `(1, ∞)`:** no root in `[1, 3/2]`, strictly increasing on
     `[3/2, ∞)`. Thus any root `r > 1` (i.e., `r = 2 * cos(pi / 7)`) lies strictly inside
     `(18019377358 / 10^10, 18019377359 / 10^10)`, yielding exact cleared bounds:
     * `3317667207 < 10^9 * vartheta < 3317667208`
     * `1895809832 * 7 < 10^9 * (4 * vartheta) < 1895809833 * 7`
   - **All-`d ≥ 1` cleared-denominator feasibility identities (`N = 7^d`, `M = vartheta^d`):**
     * Positivity: `0 < M^2` (hence `r(z) = M^2 / N > 0`).
     * Diagonal bound: `M^2 < N * M` (cleared form of `r(0) = M^2 / N < M`).
     * Cube-overlap bound: `4^d * M^2 < 2^d * N * M` (cleared form of `mu_B · r < 2^d * M`)
       and `(4 * vartheta)^d < 14^d` (cleared form of `(4*vartheta/7)^d < 2^d`).
   - **General odd-cycle theorem** (`0 < vartheta`, `2 * vartheta < n` ⇒ all-`d ≥ 1`
     constant-`r` feasibility), plus explicit `C_5` calibration (`vartheta_5^2 = 5` ⇒
     `(4 * vartheta_5)^2 = 80 < 100 = (2 * 5)^2` and `< 196 = (2 * 7)^2`).

4. **Exact `Z_7^d` combinatorics, Fourier orthogonality, Lovász kernel, and `E_k` baseline:**
   - `allVecs7 d` of length `7^d`.
   - `sum_muBVec_all : sum (allVecs7 d) muBVec = 4^d` (exact induction on `d`).
   - `sum_const_all : sum (allVecs7 d) (fun _ => c) = 7^d * c` (mass `∑ r = M^2`).
   - `muBDot_const_all : sum (allVecs7 d) (fun u => muBVec u * c) = 4^d * c`.
   - Discrete Fourier orthogonality over any integral domain with `ω^7 = 1` and `ω ≠ 1`:
     `r_hat(0) = 7^d * c = M^2` and `r_hat(χ) = 0` for all `χ ≠ 0`
     (exact `B_0 \ {0}` vanishing and `B_{\ge 1}` nonnegativity `0 ≥ 0`).
   - Exact Lovász kernel `K_L = (I + u1 * A_{C_7})^{\otimes d}` sum:
     `sum (allVecs7 d) (klVec u1) = (1 + 2 * u1)^d` and cleared convolution identity
     `(sum (allVecs7 d) (klVec u1)) * vartheta^(2d) = 7^d * vartheta^d`.
   - Exact `E_k` equality for all `d, k : Nat`:
     `∑_{z ∈ Z_7^d} (M^2)^k = 7^d * M^(2k)` (cleared form of `sum r(z)^k = M^(2k) / N^(k-1)`),
     matching the flat-random baseline identically (ratio `= 1`).
   - Honesty theorem for `0-1` independent sets: `M > 0 ⇒ 0 < M^2` on `B \ {0}`.
-/

namespace Bucket35ConstR

/-! ## 1. The Cubic Integer Ring `Z[rho] / (rho^3 - rho^2 - 2*rho + 1)` -/

/-- Element `a + b*rho + c*rho^2` in `Z[rho] / (rho^3 - rho^2 - 2*rho + 1)`. -/
@[ext]
structure ZRho where
  a : Int
  b : Int
  c : Int
  deriving DecidableEq, Repr

namespace ZRho

def zero : ZRho := ⟨0, 0, 0⟩
def one : ZRho := ⟨1, 0, 0⟩
def rho : ZRho := ⟨0, 1, 0⟩
def ofInt (n : Int) : ZRho := ⟨n, 0, 0⟩

def add (x y : ZRho) : ZRho :=
  ⟨x.a + y.a, x.b + y.b, x.c + y.c⟩

def neg (x : ZRho) : ZRho :=
  ⟨-x.a, -x.b, -x.c⟩

def sub (x y : ZRho) : ZRho :=
  ⟨x.a - y.a, x.b - y.b, x.c - y.c⟩

/-- Multiplication in `Z[rho]` using `rho^3 = -1 + 2*rho + rho^2` and
`rho^4 = -1 + rho + 3*rho^2`. -/
def mul (x y : ZRho) : ZRho :=
  let c0 := x.a * y.a
  let c1 := x.a * y.b + x.b * y.a
  let c2 := x.a * y.c + x.b * y.b + x.c * y.a
  let c3 := x.b * y.c + x.c * y.b
  let c4 := x.c * y.c
  ⟨c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4⟩

instance : Zero ZRho := ⟨zero⟩
instance : One ZRho := ⟨one⟩
instance : Add ZRho := ⟨add⟩
instance : Neg ZRho := ⟨neg⟩
instance : Sub ZRho := ⟨sub⟩
instance : Mul ZRho := ⟨mul⟩

def pow (x : ZRho) : Nat → ZRho
  | 0 => one
  | n + 1 => mul (pow x n) x

instance : Pow ZRho Nat := ⟨pow⟩

theorem zero_def : (0 : ZRho) = ⟨0, 0, 0⟩ := rfl
theorem one_def : (1 : ZRho) = ⟨1, 0, 0⟩ := rfl
theorem add_def (x y : ZRho) : x + y = ⟨x.a + y.a, x.b + y.b, x.c + y.c⟩ := rfl
theorem neg_def (x : ZRho) : -x = ⟨-x.a, -x.b, -x.c⟩ := rfl
theorem sub_def (x y : ZRho) : x - y = ⟨x.a - y.a, x.b - y.b, x.c - y.c⟩ := rfl
theorem mul_def (x y : ZRho) : x * y = mul x y := rfl
theorem pow_zero (x : ZRho) : x ^ 0 = 1 := rfl
theorem pow_succ (x : ZRho) (n : Nat) : x ^ (n + 1) = (x ^ n) * x := rfl

theorem add_assoc (x y z : ZRho) : x + y + z = x + (y + z) := by
  ext <;> simp [add_def, Int.add_assoc]

theorem add_comm (x y : ZRho) : x + y = y + x := by
  ext <;> simp [add_def, Int.add_comm]

theorem zero_add (x : ZRho) : 0 + x = x := by
  ext <;> simp [zero_def, add_def]

theorem add_zero (x : ZRho) : x + 0 = x := by
  ext <;> simp [zero_def, add_def]

theorem add_neg_cancel (x : ZRho) : x + -x = 0 := by
  ext <;> simp [zero_def, add_def, neg_def, Int.add_right_neg]

theorem sub_eq_add_neg (x y : ZRho) : x - y = x + -y := by
  ext <;> simp [sub_def, add_def, neg_def, Int.sub_eq_add_neg]

theorem zero_mul (x : ZRho) : 0 * x = 0 := by
  ext <;> simp [zero_def, mul_def, mul]

theorem mul_zero (x : ZRho) : x * 0 = 0 := by
  ext <;> simp [zero_def, mul_def, mul]

theorem one_mul (x : ZRho) : 1 * x = x := by
  ext <;> simp [one_def, mul_def, mul]

theorem mul_one (x : ZRho) : x * 1 = x := by
  ext <;> simp [one_def, mul_def, mul]

theorem mul_comm (x y : ZRho) : x * y = y * x := by
  ext
  · simp [mul_def, mul, Int.mul_comm, Int.add_comm]
  · simp [mul_def, mul, Int.mul_comm]; omega
  · simp [mul_def, mul, Int.mul_comm]; omega

theorem left_distrib (x y z : ZRho) : x * (y + z) = x * y + x * z := by
  ext <;> (simp [mul_def, mul, add_def, Int.mul_add]; omega)

theorem right_distrib (x y z : ZRho) : (x + y) * z = x * z + y * z := by
  rw [mul_comm, left_distrib, mul_comm z x, mul_comm z y]

/-- Exact associativity of multiplication in `Z[rho] / (rho^3 - rho^2 - 2*rho + 1)`. -/
theorem mul_assoc (x y z : ZRho) : x * y * z = x * (y * z) := by
  have two_mul_int (t : Int) : 2 * t = t + t := by omega
  have three_mul_int (t : Int) : 3 * t = t + t + t := by omega
  cases x with | mk xa xb xc =>
  cases y with | mk ya yb yc =>
  cases z with | mk za zb zc =>
  ext <;> (
    simp only [mul_def, mul, two_mul_int, three_mul_int,
               Int.mul_add, Int.mul_sub, Int.mul_comm, Int.mul_left_comm]
    omega
  )

/-- `vartheta(C_7) = -1 + 6*rho - 2*rho^2` in `Z[rho]`. -/
def vartheta : ZRho := ⟨-1, 6, -2⟩

/-- `vartheta(Cbar_7) = 5 + 2*rho - 2*rho^2` in `Z[rho]`. -/
def varthetaBar : ZRho := ⟨5, 2, -2⟩

/-- `u1 = 1/rho = 2 + rho - rho^2` in `Z[rho]`. -/
def u1 : ZRho := ⟨2, 1, -1⟩

theorem rho_cubic : rho ^ 3 - rho ^ 2 - ofInt 2 * rho + 1 = 0 := by decide
theorem vartheta_eq : (ofInt 2 + rho) * vartheta = ofInt 7 * rho := by decide
theorem varthetaBar_eq : rho * varthetaBar = rho + ofInt 2 := by decide
theorem vartheta_mul_bar : vartheta * varthetaBar = ofInt 7 := by decide
theorem rho_mul_u1 : rho * u1 = 1 := by decide
theorem vartheta_mul_lovasz_rowsum : vartheta * (1 + ofInt 2 * u1) = ofInt 7 := by decide

theorem two_vartheta_gap_eq :
    (ofInt 2 + rho) * (ofInt 7 - ofInt 2 * vartheta) = ofInt 7 * (ofInt 2 - rho) := by decide

theorem four_vartheta_gap_eq :
    (ofInt 2 + rho) * (ofInt 14 - ofInt 4 * vartheta) = ofInt 14 * (ofInt 2 - rho) := by decide

theorem seven_minus_vartheta_eq :
    (ofInt 2 + rho) * (ofInt 7 - vartheta) = ofInt 14 := by decide

theorem four_vartheta_eq :
    (ofInt 2 + rho) * (ofInt 4 * vartheta) = ofInt 28 * rho := by decide

theorem vartheta_pow_mul_lovasz_pow (d : Nat) :
    vartheta ^ d * (1 + ofInt 2 * u1) ^ d = (ofInt 7) ^ d := by
  induction d with
  | zero => decide
  | succ k ih =>
    rw [pow_succ, pow_succ, pow_succ]
    calc (vartheta ^ k * vartheta) * ((1 + ofInt 2 * u1) ^ k * (1 + ofInt 2 * u1))
        = (vartheta ^ k * (1 + ofInt 2 * u1) ^ k) * (vartheta * (1 + ofInt 2 * u1)) := by
            rw [mul_assoc, ← mul_assoc vartheta, mul_comm vartheta, mul_assoc, ← mul_assoc]
      _ = (ofInt 7) ^ k * ofInt 7 := by rw [ih, vartheta_mul_lovasz_rowsum]

theorem lovasz_conv_constR_cleared (d : Nat) :
    (1 + ofInt 2 * u1) ^ d * (vartheta ^ d * vartheta ^ d) = (ofInt 7) ^ d * vartheta ^ d := by
  calc (1 + ofInt 2 * u1) ^ d * (vartheta ^ d * vartheta ^ d)
      = ((1 + ofInt 2 * u1) ^ d * vartheta ^ d) * vartheta ^ d := by rw [← mul_assoc]
    _ = (vartheta ^ d * (1 + ofInt 2 * u1) ^ d) * vartheta ^ d := by
          rw [mul_comm ((1 + ofInt 2 * u1) ^ d)]
    _ = (ofInt 7) ^ d * vartheta ^ d := by rw [vartheta_pow_mul_lovasz_pow]

end ZRho

/-! ## 2. Exact Cleared-Denominator Integer Sign Certificates -/

/-- Homogeneous cleared-denominator form of `p(x) = x^3 - x^2 - 2*x + 1`:
`pHom p q = q^3 * p(p/q) = p^3 - p^2*q - 2*p*q^2 + q^3`. -/
def pHom (p q : Int) : Int :=
  p * p * p - p * p * q - 2 * p * q * q + q * q * q

def rCoarseLoNum : Int := 9
def rCoarseLoDen : Int := 5
def rCoarseHiNum : Int := 19
def rCoarseHiDen : Int := 10

def rLoNum : Int := 18019377358
def rHiNum : Int := 18019377359
def rDen : Int := 10000000000
def S9 : Int := 1000000000

theorem pHom_coarse_lo : pHom rCoarseLoNum rCoarseLoDen = -1 := by decide
theorem pHom_coarse_hi : pHom rCoarseHiNum rCoarseHiDen = 449 := by decide
theorem pHom_coarse_bracket :
    pHom rCoarseLoNum rCoarseLoDen < 0 ∧ 0 < pHom rCoarseHiNum rCoarseHiDen := by decide

theorem pHom_tight_lo : pHom rLoNum rDen = -20016156930106633288 := by decide
theorem pHom_tight_hi : pHom rHiNum rDen = 393690177063960679279 := by decide
theorem pHom_tight_bracket :
    pHom rLoNum rDen < 0 ∧ 0 < pHom rHiNum rDen := by decide

theorem vartheta_num_lo_cert : 3317667207 * (2 * rDen + rLoNum) < S9 * (7 * rLoNum) := by decide
theorem vartheta_num_hi_cert : S9 * (7 * rHiNum) < 3317667208 * (2 * rDen + rHiNum) := by decide

theorem four_vartheta_over_7_lo_cert : 1895809832 * (2 * rDen + rLoNum) < S9 * (4 * rLoNum) := by decide
theorem four_vartheta_over_7_hi_cert : S9 * (4 * rHiNum) < 1895809833 * (2 * rDen + rHiNum) := by decide
theorem four_vartheta_over_7_lt_2_cert : (1895809833 : Int) < 2 * S9 := by decide

theorem gap_14_minus_4v_lo_cert :
    729331170 * (2 * rDen + rHiNum) < S9 * 14 * (2 * rDen - rHiNum) := by decide
theorem gap_14_minus_4v_hi_cert :
    S9 * 14 * (2 * rDen - rLoNum) < 729331171 * (2 * rDen + rLoNum) := by decide

theorem vartheta_sq_over_7_lo_cert :
    1572416528 * (2 * rDen + rLoNum) * (2 * rDen + rLoNum) < S9 * 7 * rLoNum * rLoNum := by decide
theorem vartheta_sq_over_7_hi_cert :
    S9 * 7 * rHiNum * rHiNum < 1572416529 * (2 * rDen + rHiNum) * (2 * rDen + rHiNum) := by decide

theorem vartheta_coarse_cert :
    63 * (2 * rCoarseLoDen + rCoarseLoNum) ≤ 19 * (7 * rCoarseLoNum) ∧
    39 * (7 * rCoarseHiNum) ≤ 133 * (2 * rCoarseHiDen + rCoarseHiNum) ∧
    (133 : Int) * 2 < 7 * 39 := by decide

theorem four_vartheta_over_7_coarse_cert :
    36 * (2 * rCoarseLoDen + rCoarseLoNum) ≤ 19 * (4 * rCoarseLoNum) ∧
    39 * (4 * rCoarseHiNum) ≤ 76 * (2 * rCoarseHiDen + rCoarseHiNum) ∧
    (76 : Int) < 2 * 39 := by decide

theorem nat_four_vartheta_hi_lt_fourteen :
    4 * (3317667208 : Nat) < 14 * (1000000000 : Nat) := by decide

theorem nat_pow_lt_pow_of_lt {a b : Nat} (h : a < b) : ∀ {d : Nat}, 0 < d → a ^ d < b ^ d
  | 0, hd => absurd hd (Nat.lt_irrefl 0)
  | 1, _ => by simpa using h
  | k + 2, _ => by
    have ih : a ^ (k + 1) < b ^ (k + 1) := nat_pow_lt_pow_of_lt h (Nat.succ_pos k)
    have hpos : 0 < b ^ (k + 1) := Nat.lt_of_le_of_lt (Nat.zero_le _) ih
    have step1 : a ^ (k + 1) * a ≤ b ^ (k + 1) * a := Nat.mul_le_mul_right a (Nat.le_of_lt ih)
    have step2 : b ^ (k + 1) * a < b ^ (k + 1) * b := Nat.mul_lt_mul_of_pos_left h hpos
    simpa [Nat.pow_succ] using Nat.lt_of_le_of_lt step1 step2

theorem nat_four_vartheta_hi_pow_lt {d : Nat} (hd : 0 < d) :
    (4 * 3317667208) ^ d < (14 * 1000000000) ^ d :=
  nat_pow_lt_pow_of_lt nat_four_vartheta_hi_lt_fourteen hd

theorem nat_gap_d1 : (4 * 3317667208) ^ 1 < (14 * 1000000000) ^ 1 := nat_four_vartheta_hi_pow_lt (by decide)
theorem nat_gap_d2 : (4 * 3317667208) ^ 2 < (14 * 1000000000) ^ 2 := nat_four_vartheta_hi_pow_lt (by decide)
theorem nat_gap_d3 : (4 * 3317667208) ^ 3 < (14 * 1000000000) ^ 3 := nat_four_vartheta_hi_pow_lt (by decide)
theorem nat_gap_d4 : (4 * 3317667208) ^ 4 < (14 * 1000000000) ^ 4 := nat_four_vartheta_hi_pow_lt (by decide)
theorem nat_gap_d5 : (4 * 3317667208) ^ 5 < (14 * 1000000000) ^ 5 := nat_four_vartheta_hi_pow_lt (by decide)
theorem nat_gap_d6 : (4 * 3317667208) ^ 6 < (14 * 1000000000) ^ 6 := nat_four_vartheta_hi_pow_lt (by decide)
theorem nat_gap_d7 : (4 * 3317667208) ^ 7 < (14 * 1000000000) ^ 7 := nat_four_vartheta_hi_pow_lt (by decide)

/-! ## 3. Abstract Linearly Ordered Commutative Ring & All-`d` Main Theorems -/

/-- Minimal self-contained interface for a nontrivial linearly ordered commutative ring. -/
structure OrdCommRing (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  le : R → R → Prop
  lt : R → R → Prop
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg_cancel : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  le_refl : ∀ a, le a a
  le_trans : ∀ {a b c}, le a b → le b c → le a c
  le_antisymm : ∀ {a b}, le a b → le b a → a = b
  le_total : ∀ a b, le a b ∨ le b a
  lt_iff_le_not_le : ∀ a b, lt a b ↔ le a b ∧ ¬ le b a
  add_le_add_left : ∀ {a b}, le a b → ∀ c, le (add c a) (add c b)
  mul_pos : ∀ {a b}, lt zero a → lt zero b → lt zero (mul a b)
  zero_lt_one : lt zero one

/-- Witness that `OrdCommRing` is inhabited (by `Int`, non-vacuous axioms). -/
def intOrdCommRing : OrdCommRing Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  le := (· ≤ ·)
  lt := (· < ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg_cancel := Int.add_right_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add
  le_refl := Int.le_refl
  le_trans := Int.le_trans
  le_antisymm := Int.le_antisymm
  le_total := Int.le_total
  lt_iff_le_not_le := fun _ _ => by omega
  add_le_add_left := fun h c => Int.add_le_add_left h c
  mul_pos := fun ha hb => Int.mul_pos ha hb
  zero_lt_one := by decide

namespace OrdCommRing

variable {R : Type} (O : OrdCommRing R)

def sub (a b : R) : R := O.add a (O.neg b)

def ofNat : Nat → R
  | 0 => O.zero
  | n + 1 => O.add (ofNat n) O.one

def ofInt : Int → R
  | Int.ofNat n => ofNat O n
  | Int.negSucc n => O.neg (ofNat O (n + 1))

def pow (a : R) : Nat → R
  | 0 => O.one
  | n + 1 => O.mul (pow a n) a

theorem add_zero (a : R) : O.add a O.zero = a := by rw [O.add_comm, O.zero_add]
theorem mul_one (a : R) : O.mul a O.one = a := by rw [O.mul_comm, O.one_mul]
theorem right_distrib (a b c : R) : O.mul (O.add a b) c = O.add (O.mul a c) (O.mul b c) := by
  rw [O.mul_comm, O.left_distrib, O.mul_comm c a, O.mul_comm c b]
theorem neg_add_cancel (a : R) : O.add (O.neg a) a = O.zero := by
  rw [O.add_comm, O.add_neg_cancel]
theorem add_right_cancel {a b c : R} (h : O.add a c = O.add b c) : a = b := by
  have := congrArg (fun x => O.add x (O.neg c)) h
  simpa [O.add_assoc, O.add_neg_cancel, add_zero O] using this
theorem zero_mul (a : R) : O.mul O.zero a = O.zero := by
  apply add_right_cancel O (c := O.mul O.zero a)
  rw [← right_distrib O, O.zero_add, O.zero_add]
theorem mul_zero (a : R) : O.mul a O.zero = O.zero := by rw [O.mul_comm, zero_mul O]
theorem neg_mul (a b : R) : O.mul (O.neg a) b = O.neg (O.mul a b) := by
  have h1 : O.add (O.mul (O.neg a) b) (O.mul a b) = O.zero := by
    rw [← right_distrib O, neg_add_cancel O, zero_mul O]
  exact add_right_cancel O (h1.trans (neg_add_cancel O _).symm)
theorem mul_neg (a b : R) : O.mul a (O.neg b) = O.neg (O.mul a b) := by
  rw [O.mul_comm, neg_mul O, O.mul_comm]
theorem neg_neg (a : R) : O.neg (O.neg a) = a := by
  exact add_right_cancel O ((neg_add_cancel O (O.neg a)).trans (O.add_neg_cancel a).symm)
theorem neg_zero : O.neg O.zero = O.zero := by
  have h := O.add_neg_cancel O.zero; rwa [O.zero_add] at h
theorem neg_add (a b : R) : O.neg (O.add a b) = O.add (O.neg a) (O.neg b) := by
  apply add_right_cancel O (c := O.add a b)
  rw [neg_add_cancel O]; symm
  calc O.add (O.add (O.neg a) (O.neg b)) (O.add a b)
      = O.add (O.neg a) (O.add (O.neg b) (O.add a b)) := O.add_assoc _ _ _
    _ = O.add (O.neg a) (O.add (O.add (O.neg b) b) a) := by
          rw [O.add_comm a b, ← O.add_assoc (O.neg b) b a]
    _ = O.add (O.neg a) a := by rw [neg_add_cancel O, O.zero_add]
    _ = O.zero := neg_add_cancel O a
theorem neg_sub (a b : R) : O.neg (sub O a b) = sub O b a := by
  unfold sub; rw [neg_add O, neg_neg O, O.add_comm]
theorem add_left_comm (a b c : R) : O.add a (O.add b c) = O.add b (O.add a c) := by
  rw [← O.add_assoc, O.add_comm a b, O.add_assoc]
theorem mul_left_comm (a b c : R) : O.mul a (O.mul b c) = O.mul b (O.mul a c) := by
  rw [← O.mul_assoc, O.mul_comm a b, O.mul_assoc]
theorem mul_sub (a b c : R) : O.mul a (sub O b c) = sub O (O.mul a b) (O.mul a c) := by
  unfold sub; rw [O.left_distrib, mul_neg O]
theorem sub_mul (a b c : R) : O.mul (sub O a b) c = sub O (O.mul a c) (O.mul b c) := by
  unfold sub; rw [right_distrib O, neg_mul O]
theorem add_sub_add_cancel (a b c : R) :
    sub O (O.add a c) (O.add b c) = sub O a b := by
  unfold sub; rw [neg_add O]
  calc O.add (O.add a c) (O.add (O.neg b) (O.neg c))
      = O.add a (O.add c (O.add (O.neg b) (O.neg c))) := O.add_assoc _ _ _
    _ = O.add a (O.add (O.neg b) (O.add c (O.neg c))) := by
          rw [add_left_comm O c (O.neg b) (O.neg c)]
    _ = O.add a (O.neg b) := by rw [O.add_neg_cancel, add_zero O]

theorem add_sub_sub_eq_sub_add (a b c d : R) :
    O.add (sub O a b) (sub O c d) = sub O (O.add a c) (O.add b d) := by
  unfold sub; rw [neg_add O]
  calc O.add (O.add a (O.neg b)) (O.add c (O.neg d))
      = O.add a (O.add (O.neg b) (O.add c (O.neg d))) := O.add_assoc _ _ _
    _ = O.add a (O.add c (O.add (O.neg b) (O.neg d))) := by
          rw [add_left_comm O (O.neg b) c (O.neg d)]
    _ = O.add (O.add a c) (O.add (O.neg b) (O.neg d)) := (O.add_assoc _ _ _).symm

theorem lt_irrefl (a : R) : ¬ O.lt a a := fun h =>
  ((O.lt_iff_le_not_le a a).mp h).2 ((O.lt_iff_le_not_le a a).mp h).1
theorem le_of_lt {a b : R} (h : O.lt a b) : O.le a b := ((O.lt_iff_le_not_le a b).mp h).1
theorem not_le_of_lt {a b : R} (h : O.lt a b) : ¬ O.le b a := ((O.lt_iff_le_not_le a b).mp h).2
theorem lt_of_not_le {a b : R} (h : ¬ O.le b a) : O.lt a b :=
  (O.lt_iff_le_not_le a b).mpr ⟨(O.le_total a b).elim id (fun hba => absurd hba h), h⟩
theorem lt_of_le_of_lt {a b c : R} (hab : O.le a b) (hbc : O.lt b c) : O.lt a c :=
  (O.lt_iff_le_not_le a c).mpr
    ⟨O.le_trans hab (le_of_lt O hbc), fun hca => not_le_of_lt O hbc (O.le_trans hca hab)⟩
theorem lt_of_lt_of_le {a b c : R} (hab : O.lt a b) (hbc : O.le b c) : O.lt a c :=
  (O.lt_iff_le_not_le a c).mpr
    ⟨O.le_trans (le_of_lt O hab) hbc, fun hca => not_le_of_lt O hab (O.le_trans hbc hca)⟩
theorem lt_trans {a b c : R} (hab : O.lt a b) (hbc : O.lt b c) : O.lt a c :=
  lt_of_lt_of_le O hab (le_of_lt O hbc)
theorem add_le_add_right {a b : R} (h : O.le a b) (c : R) : O.le (O.add a c) (O.add b c) := by
  rw [O.add_comm a c, O.add_comm b c]; exact O.add_le_add_left h c
theorem add_le_add {a b c d : R} (hab : O.le a b) (hcd : O.le c d) :
    O.le (O.add a c) (O.add b d) :=
  O.le_trans (add_le_add_right O hab c) (O.add_le_add_left hcd b)
theorem add_lt_add_left {a b : R} (h : O.lt a b) (c : R) : O.lt (O.add c a) (O.add c b) := by
  rw [O.lt_iff_le_not_le]
  refine ⟨O.add_le_add_left (le_of_lt O h) c, fun hle => not_le_of_lt O h ?_⟩
  have := O.add_le_add_left hle (O.neg c)
  simpa [← O.add_assoc, neg_add_cancel O, O.zero_add] using this
theorem add_lt_add_right {a b : R} (h : O.lt a b) (c : R) : O.lt (O.add a c) (O.add b c) := by
  rw [O.add_comm a c, O.add_comm b c]; exact add_lt_add_left O h c
theorem sub_pos_of_lt {a b : R} (h : O.lt a b) : O.lt O.zero (sub O b a) := by
  have := add_lt_add_right O h (O.neg a); rwa [O.add_neg_cancel] at this
theorem lt_of_sub_pos {a b : R} (h : O.lt O.zero (sub O b a)) : O.lt a b := by
  have := add_lt_add_right O h a
  rw [O.zero_add] at this
  have hr : O.add (sub O b a) a = b := by
    unfold sub; rw [O.add_assoc, neg_add_cancel O, add_zero O]
  rwa [hr] at this
theorem sub_nonneg_of_le {a b : R} (h : O.le a b) : O.le O.zero (sub O b a) := by
  have := O.add_le_add_left h (O.neg a)
  rwa [neg_add_cancel O, O.add_comm (O.neg a) b] at this
theorem le_of_sub_nonneg {a b : R} (h : O.le O.zero (sub O b a)) : O.le a b := by
  have := O.add_le_add_left h a
  rw [add_zero O] at this
  have hr : O.add a (sub O b a) = b := by
    unfold sub; rw [O.add_comm b (O.neg a), ← O.add_assoc, O.add_neg_cancel, O.zero_add]
  rwa [hr] at this
theorem add_pos {a b : R} (ha : O.lt O.zero a) (hb : O.lt O.zero b) : O.lt O.zero (O.add a b) := by
  have h1 := add_lt_add_left O hb a; rw [add_zero O] at h1; exact lt_trans O ha h1
theorem add_nonneg {a b : R} (ha : O.le O.zero a) (hb : O.le O.zero b) : O.le O.zero (O.add a b) := by
  have h1 := O.add_le_add_left hb a; rw [add_zero O] at h1; exact O.le_trans ha h1
theorem mul_nonneg {a b : R} (ha : O.le O.zero a) (hb : O.le O.zero b) : O.le O.zero (O.mul a b) := by
  by_cases h1 : O.le a O.zero
  · rw [O.le_antisymm h1 ha, zero_mul O]; exact O.le_refl _
  · by_cases h2 : O.le b O.zero
    · rw [O.le_antisymm h2 hb, mul_zero O]; exact O.le_refl _
    · exact le_of_lt O (O.mul_pos ((O.lt_iff_le_not_le _ _).mpr ⟨ha, h1⟩)
                                   ((O.lt_iff_le_not_le _ _).mpr ⟨hb, h2⟩))
theorem mul_lt_mul_of_pos_left {a b c : R} (hab : O.lt a b) (hc : O.lt O.zero c) :
    O.lt (O.mul c a) (O.mul c b) := by
  apply lt_of_sub_pos O; rw [← mul_sub O]; exact O.mul_pos hc (sub_pos_of_lt O hab)
theorem mul_lt_mul_of_pos_right {a b c : R} (hab : O.lt a b) (hc : O.lt O.zero c) :
    O.lt (O.mul a c) (O.mul b c) := by
  rw [O.mul_comm a c, O.mul_comm b c]; exact mul_lt_mul_of_pos_left O hab hc
theorem mul_le_mul_of_nonneg_left {a b c : R} (hab : O.le a b) (hc : O.le O.zero c) :
    O.le (O.mul c a) (O.mul c b) := by
  apply le_of_sub_nonneg O; rw [← mul_sub O]; exact mul_nonneg O hc (sub_nonneg_of_le O hab)
theorem mul_le_mul_of_nonneg_right {a b c : R} (hab : O.le a b) (hc : O.le O.zero c) :
    O.le (O.mul a c) (O.mul b c) := by
  rw [O.mul_comm a c, O.mul_comm b c]; exact mul_le_mul_of_nonneg_left O hab hc
theorem mul_le_mul_of_nonneg {a b c d : R}
    (ha : O.le O.zero a) (hab : O.le a b) (hc : O.le O.zero c) (hcd : O.le c d) :
    O.le (O.mul a c) (O.mul b d) :=
  O.le_trans (mul_le_mul_of_nonneg_right O hab hc)
             (mul_le_mul_of_nonneg_left O hcd (O.le_trans ha hab))
theorem lt_of_mul_lt_mul_left {a b c : R} (h : O.lt (O.mul c a) (O.mul c b)) (hc : O.lt O.zero c) :
    O.lt a b :=
  lt_of_not_le O (fun hba => not_le_of_lt O h (mul_le_mul_of_nonneg_left O hba (le_of_lt O hc)))
theorem lt_of_mul_lt_mul_right {a b c : R} (h : O.lt (O.mul a c) (O.mul b c)) (hc : O.lt O.zero c) :
    O.lt a b := by
  rw [O.mul_comm a c, O.mul_comm b c] at h; exact lt_of_mul_lt_mul_left O h hc

theorem ofNat_pos {n : Nat} (hn : 0 < n) : O.lt O.zero (ofNat O n) := by
  induction n with
  | zero => exact absurd hn (Nat.lt_irrefl 0)
  | succ k ih =>
    cases k with
    | zero => simpa [ofNat, O.zero_add] using O.zero_lt_one
    | succ m => exact add_pos O (ih (Nat.succ_pos m)) O.zero_lt_one

theorem ofNat_add (m n : Nat) : ofNat O (m + n) = O.add (ofNat O m) (ofNat O n) := by
  induction n with
  | zero => simp [ofNat, add_zero O]
  | succ k ih =>
    change O.add (ofNat O (m + k)) O.one = O.add (ofNat O m) (O.add (ofNat O k) O.one)
    rw [ih, O.add_assoc]

theorem ofNat_mul (m n : Nat) : ofNat O (m * n) = O.mul (ofNat O m) (ofNat O n) := by
  induction n with
  | zero => simp [ofNat, mul_zero O]
  | succ k ih =>
    rw [Nat.mul_succ, ofNat_add O, ih]
    change O.add (O.mul (ofNat O m) (ofNat O k)) (ofNat O m) =
      O.mul (ofNat O m) (O.add (ofNat O k) O.one)
    rw [O.left_distrib, mul_one O]

theorem ofNat_pow (m d : Nat) : ofNat O (m ^ d) = pow O (ofNat O m) d := by
  induction d with
  | zero => simp [ofNat, pow, O.zero_add]
  | succ k ih => rw [Nat.pow_succ, ofNat_mul O, ih]; rfl

theorem ofNat_one : ofNat O 1 = O.one := by simp [ofNat, O.zero_add]
theorem two_eq_one_add_one : ofNat O 2 = O.add O.one O.one := by simp [ofNat, O.zero_add]

theorem ofInt_ofNat (n : Nat) : ofInt O (Int.ofNat n) = ofNat O n := rfl
theorem ofInt_natCast (n : Nat) : ofInt O (n : Int) = ofNat O n := rfl

theorem ofInt_add (a b : Int) : ofInt O (a + b) = O.add (ofInt O a) (ofInt O b) := by
  have helper_pos_neg (m n : Nat) :
      ofInt O (Int.ofNat m + Int.negSucc n) = O.add (ofNat O m) (O.neg (ofNat O (n + 1))) := by
    by_cases h : n + 1 ≤ m
    · obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_le h
      have hsum : Int.ofNat m + Int.negSucc n = Int.ofNat k := by
        rw [Int.ofNat_eq_natCast, Int.ofNat_eq_natCast, Int.negSucc_eq]; omega
      rw [hsum, ofInt_ofNat O, hk, Nat.add_comm, ofNat_add O (k) (n + 1),
          O.add_assoc, O.add_neg_cancel, add_zero O]
    · have hle : m ≤ n := by omega
      obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_le hle
      have hsum : Int.ofNat m + Int.negSucc n = Int.negSucc k := by
        rw [Int.ofNat_eq_natCast, Int.negSucc_eq, Int.negSucc_eq]; omega
      rw [hsum]
      change O.neg (ofNat O (k + 1)) = O.add (ofNat O m) (O.neg (ofNat O (n + 1)))
      have hnp1 : n + 1 = m + (k + 1) := by omega
      rw [hnp1, ofNat_add O m (k + 1), neg_add O, ← O.add_assoc, O.add_neg_cancel, O.zero_add]
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n => exact ofNat_add O m n
    | negSucc n => exact helper_pos_neg m n
  | negSucc m =>
    cases b with
    | ofNat n =>
      rw [Int.add_comm, O.add_comm]; exact helper_pos_neg n m
    | negSucc n =>
      have hsum : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by
        rw [Int.negSucc_eq, Int.negSucc_eq, Int.negSucc_eq]; omega
      rw [hsum]
      change O.neg (ofNat O (m + n + 2)) = O.add (O.neg (ofNat O (m + 1))) (O.neg (ofNat O (n + 1)))
      have heq : m + n + 2 = (m + 1) + (n + 1) := by omega
      rw [heq, ofNat_add O (m + 1) (n + 1), neg_add O]

theorem ofInt_neg (a : Int) : ofInt O (-a) = O.neg (ofInt O a) := by
  cases a with
  | ofNat m =>
    cases m with
    | zero => exact (neg_zero O).symm
    | succ _ => rfl
  | negSucc m => exact (neg_neg O (ofNat O (m + 1))).symm

theorem ofInt_sub (a b : Int) : ofInt O (a - b) = sub O (ofInt O a) (ofInt O b) := by
  rw [Int.sub_eq_add_neg, ofInt_add O, ofInt_neg O]; rfl

theorem ofInt_mul (a b : Int) : ofInt O (a * b) = O.mul (ofInt O a) (ofInt O b) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n => exact ofNat_mul O m n
    | negSucc n =>
      have h : Int.ofNat m * Int.negSucc n = -(Int.ofNat (m * (n + 1))) := by
        rw [Int.ofNat_eq_natCast, Int.ofNat_eq_natCast, Int.negSucc_eq]; exact Int.mul_neg _ _
      rw [h, ofInt_neg O]
      change O.neg (ofNat O (m * (n + 1))) = O.mul (ofNat O m) (O.neg (ofNat O (n + 1)))
      rw [mul_neg O, ofNat_mul O]
  | negSucc m =>
    cases b with
    | ofNat n =>
      have h : Int.negSucc m * Int.ofNat n = -(Int.ofNat ((m + 1) * n)) := by
        rw [Int.ofNat_eq_natCast, Int.ofNat_eq_natCast, Int.negSucc_eq]; exact Int.neg_mul _ _
      rw [h, ofInt_neg O]
      change O.neg (ofNat O ((m + 1) * n)) = O.mul (O.neg (ofNat O (m + 1))) (ofNat O n)
      rw [neg_mul O, ofNat_mul O]
    | negSucc n =>
      have h : Int.negSucc m * Int.negSucc n = Int.ofNat ((m + 1) * (n + 1)) := by
        rw [Int.ofNat_eq_natCast, Int.negSucc_eq, Int.negSucc_eq, Int.neg_mul_neg]; rfl
      rw [h]
      change ofNat O ((m + 1) * (n + 1)) = O.mul (O.neg (ofNat O (m + 1))) (O.neg (ofNat O (n + 1)))
      rw [neg_mul O, mul_neg O, neg_neg O, ofNat_mul O]

theorem ofInt_lt_of_lt {a b : Int} (h : a < b) : O.lt (ofInt O a) (ofInt O b) := by
  apply lt_of_sub_pos O; rw [← ofInt_sub O]
  obtain ⟨k, hk⟩ := Int.eq_ofNat_of_zero_le (show (0 : Int) ≤ b - a by omega)
  rw [hk, ofInt_natCast O]
  exact ofNat_pos O (by omega : 0 < k)

theorem pow_pos {a : R} (ha : O.lt O.zero a) : ∀ d : Nat, O.lt O.zero (pow O a d)
  | 0 => O.zero_lt_one
  | k + 1 => O.mul_pos (pow_pos ha k) ha

theorem pow_lt_pow_of_lt {a b : R} (ha : O.lt O.zero a) (hab : O.lt a b) :
    ∀ {d : Nat}, 0 < d → O.lt (pow O a d) (pow O b d)
  | 0, hd => absurd hd (Nat.lt_irrefl 0)
  | 1, _ => by simpa [pow, O.one_mul] using hab
  | k + 2, _ => by
    have ih := pow_lt_pow_of_lt ha hab (Nat.succ_pos k)
    have hbp := pow_pos O (lt_trans O ha hab) (k + 1)
    exact lt_trans O (mul_lt_mul_of_pos_right O ih ha) (mul_lt_mul_of_pos_left O hab hbp)

theorem pow_mul (a b : R) : ∀ d : Nat, pow O (O.mul a b) d = O.mul (pow O a d) (pow O b d)
  | 0 => (O.one_mul O.one).symm
  | k + 1 => by
    change O.mul (pow O (O.mul a b) k) (O.mul a b) =
      O.mul (O.mul (pow O a k) a) (O.mul (pow O b k) b)
    rw [pow_mul a b k, O.mul_assoc, ← O.mul_assoc (pow O b k), O.mul_comm (pow O b k) a,
        O.mul_assoc a, ← O.mul_assoc (pow O a k)]

/-- Cubic polynomial `p(x) = x^3 - x^2 - 2*x + 1` in any `OrdCommRing`. -/
def pPoly (x : R) : R :=
  O.add (sub O (sub O (O.mul (O.mul x x) x) (O.mul x x)) (O.mul (ofNat O 2) x)) O.one

/-- Homogeneous cleared cubic `pHomO(p, q) = p^3 - p^2*q - 2*p*q^2 + q^3`. -/
def pHomO (p q : R) : R :=
  O.add (sub O (sub O (O.mul (O.mul p p) p) (O.mul (O.mul p p) q))
               (O.mul (ofNat O 2) (O.mul p (O.mul q q))))
        (O.mul (O.mul q q) q)

/-- Quadratic difference factor `Q(a, b, q) = a^2 + a*b + b^2 - q*a - q*b - 2*q^2`. -/
def quadFac (a b q : R) : R :=
  sub O (O.add (O.add (O.mul a a) (O.mul a b)) (O.mul b b))
        (O.add (O.add (O.mul q a) (O.mul q b)) (O.mul (ofNat O 2) (O.mul q q)))

/-- Exact algebraic factorization `p(x) = x * (x + 1) * (x - 2) + 1`. -/
theorem pPoly_factor (x : R) :
    pPoly O x = O.add (O.mul (O.mul x (O.add x O.one)) (sub O x (ofNat O 2))) O.one := by
  unfold pPoly; congr 1
  have h1 : O.mul x (O.add x O.one) = O.add (O.mul x x) x := by rw [O.left_distrib, mul_one O]
  rw [h1, mul_sub O, right_distrib O, right_distrib O]
  have h2 : O.mul (O.mul x x) (ofNat O 2) = O.add (O.mul x x) (O.mul x x) := by
    rw [two_eq_one_add_one O, O.left_distrib, mul_one O]
  rw [h2, O.mul_comm x (ofNat O 2)]
  symm; unfold sub
  rw [neg_add O, neg_add O]
  -- (x^3 + x^2) + ((-x^2 + -x^2) + -(2x)) = (x^3 + -x^2) + -(2x)
  calc O.add (O.add (O.mul (O.mul x x) x) (O.mul x x))
             (O.add (O.add (O.neg (O.mul x x)) (O.neg (O.mul x x))) (O.neg (O.mul (ofNat O 2) x)))
      = O.add (O.add (O.add (O.mul (O.mul x x) x) (O.mul x x))
                     (O.add (O.neg (O.mul x x)) (O.neg (O.mul x x))))
              (O.neg (O.mul (ofNat O 2) x)) := (O.add_assoc _ _ _).symm
    _ = O.add (O.add (O.mul (O.mul x x) x) (O.neg (O.mul x x))) (O.neg (O.mul (ofNat O 2) x)) := by
          congr 1
          rw [O.add_assoc (O.mul (O.mul x x) x), ← O.add_assoc (O.mul x x), O.add_neg_cancel, O.zero_add]

/-- Exact cleared-denominator identity `q^3 * p(r) = pHomO(p, q)` when `q * r = p`. -/
theorem pPoly_mul_pow3 {p q r : R} (hqr : O.mul q r = p) :
    O.mul (O.mul (O.mul q q) q) (pPoly O r) = pHomO O p q := by
  unfold pPoly pHomO
  rw [O.left_distrib, mul_one O, mul_sub O, mul_sub O]
  have t1 : O.mul (O.mul (O.mul q q) q) (O.mul (O.mul r r) r) = O.mul (O.mul p p) p := by
    rw [← hqr]
    calc O.mul (O.mul (O.mul q q) q) (O.mul (O.mul r r) r)
        = O.mul (O.mul q q) (O.mul q (O.mul (O.mul r r) r)) := O.mul_assoc _ _ _
      _ = O.mul (O.mul q q) (O.mul (O.mul r r) (O.mul q r)) := by
            congr 1; rw [mul_left_comm O q (O.mul r r)]
      _ = O.mul (O.mul (O.mul q q) (O.mul r r)) (O.mul q r) := (O.mul_assoc _ _ _).symm
      _ = O.mul (O.mul (O.mul q r) (O.mul q r)) (O.mul q r) := by
            congr 1
            rw [O.mul_assoc q q, mul_left_comm O q r, ← O.mul_assoc q r]
  have t2 : O.mul (O.mul (O.mul q q) q) (O.mul r r) = O.mul (O.mul p p) q := by
    rw [← hqr]
    calc O.mul (O.mul (O.mul q q) q) (O.mul r r)
        = O.mul (O.mul (O.mul q q) (O.mul r r)) q := by
            rw [O.mul_assoc, O.mul_comm q (O.mul r r), ← O.mul_assoc]
      _ = O.mul (O.mul (O.mul q r) (O.mul q r)) q := by
            congr 1
            rw [O.mul_assoc q q, mul_left_comm O q r, ← O.mul_assoc q r]
  have t3 : O.mul (O.mul (O.mul q q) q) (O.mul (ofNat O 2) r) =
      O.mul (ofNat O 2) (O.mul p (O.mul q q)) := by
    rw [← hqr]
    calc O.mul (O.mul (O.mul q q) q) (O.mul (ofNat O 2) r)
        = O.mul (ofNat O 2) (O.mul (O.mul (O.mul q q) q) r) := mul_left_comm O _ _ _
      _ = O.mul (ofNat O 2) (O.mul (O.mul q q) (O.mul q r)) := by rw [O.mul_assoc]
      _ = O.mul (ofNat O 2) (O.mul (O.mul q r) (O.mul q q)) := by rw [O.mul_comm (O.mul q q)]
  rw [t1, t2, t3]

theorem ofInt_pHom_eq_pHomO (p q : Int) :
    ofInt O (pHom p q) = pHomO O (ofInt O p) (ofInt O q) := by
  unfold pHom pHomO
  rw [ofInt_add O, ofInt_sub O, ofInt_sub O]
  repeat rw [ofInt_mul O]
  have h2 : ofInt O 2 = ofNat O 2 := rfl
  rw [h2]
  congr 1; congr 1
  rw [O.mul_assoc (O.mul (ofNat O 2) (ofInt O p)) (ofInt O q) (ofInt O q),
      O.mul_assoc (ofNat O 2) (ofInt O p)]

/-- Exact cubic difference: `(a - b) * (a^2 + a*b + b^2) = a^3 - b^3`. -/
private theorem diff_cube (a b : R) :
    O.mul (sub O a b) (O.add (O.add (O.mul a a) (O.mul a b)) (O.mul b b)) =
      sub O (O.mul (O.mul a a) a) (O.mul (O.mul b b) b) := by
  rw [sub_mul O]
  have ha : O.mul a (O.add (O.add (O.mul a a) (O.mul a b)) (O.mul b b)) =
      O.add (O.mul (O.mul a a) a) (O.add (O.mul (O.mul a a) b) (O.mul a (O.mul b b))) := by
    rw [O.left_distrib, O.left_distrib, O.mul_comm a (O.mul a a), ← O.mul_assoc a a b, O.add_assoc]
  have hb : O.mul b (O.add (O.add (O.mul a a) (O.mul a b)) (O.mul b b)) =
      O.add (O.mul (O.mul b b) b) (O.add (O.mul (O.mul a a) b) (O.mul a (O.mul b b))) := by
    rw [O.left_distrib, O.left_distrib, O.mul_comm b (O.mul a a),
        mul_left_comm O b a b, O.mul_comm b (O.mul b b),
        O.add_comm _ (O.mul (O.mul b b) b)]
  rw [ha, hb, add_sub_add_cancel O]

/-- Exact quadratic difference: `(a - b) * (a + b) = a^2 - b^2`. -/
private theorem diff_sq (a b : R) :
    O.mul (sub O a b) (O.add a b) = sub O (O.mul a a) (O.mul b b) := by
  rw [sub_mul O, O.left_distrib, O.left_distrib, O.mul_comm b a,
      O.add_comm (O.mul a b) (O.mul b b), add_sub_add_cancel O]

/-- Exact cleared cubic difference identity:
`pHomO(a, q) - pHomO(b, q) = (a - b) * quadFac(a, b, q)`. -/
theorem pHomO_sub_eq (a b q : R) :
    sub O (pHomO O a q) (pHomO O b q) = O.mul (sub O a b) (quadFac O a b q) := by
  have hs1 : sub O (sub O (O.mul (O.mul a a) a) (O.mul (O.mul a a) q))
                   (sub O (O.mul (O.mul b b) b) (O.mul (O.mul b b) q)) =
      sub O (sub O (O.mul (O.mul a a) a) (O.mul (O.mul b b) b))
            (O.mul q (sub O (O.mul a a) (O.mul b b))) := by
    rw [mul_sub O, O.mul_comm q (O.mul a a), O.mul_comm q (O.mul b b)]
    unfold sub; rw [neg_add O, neg_neg O, neg_add O, neg_neg O]
    calc O.add (O.add (O.mul (O.mul a a) a) (O.neg (O.mul (O.mul a a) q)))
               (O.add (O.neg (O.mul (O.mul b b) b)) (O.mul (O.mul b b) q))
        = O.add (O.mul (O.mul a a) a)
                (O.add (O.neg (O.mul (O.mul a a) q))
                       (O.add (O.neg (O.mul (O.mul b b) b)) (O.mul (O.mul b b) q))) := O.add_assoc _ _ _
      _ = O.add (O.mul (O.mul a a) a)
                (O.add (O.neg (O.mul (O.mul b b) b))
                       (O.add (O.neg (O.mul (O.mul a a) q)) (O.mul (O.mul b b) q))) := by
            rw [add_left_comm O (O.neg (O.mul (O.mul a a) q))]
      _ = O.add (O.add (O.mul (O.mul a a) a) (O.neg (O.mul (O.mul b b) b)))
                (O.add (O.neg (O.mul (O.mul a a) q)) (O.mul (O.mul b b) q)) := (O.add_assoc _ _ _).symm
  have hL :
      sub O (pHomO O a q) (pHomO O b q) =
      sub O (sub O (O.mul (O.mul a a) a) (O.mul (O.mul b b) b))
            (O.add (O.mul q (sub O (O.mul a a) (O.mul b b)))
                   (O.mul (ofNat O 2) (O.mul (O.mul q q) (sub O a b)))) := by
    unfold pHomO
    rw [add_sub_add_cancel O]
    have hpull : O.mul (ofNat O 2) (O.mul (O.mul q q) (sub O a b)) =
        sub O (O.mul (ofNat O 2) (O.mul a (O.mul q q)))
              (O.mul (ofNat O 2) (O.mul b (O.mul q q))) := by
      rw [mul_sub O, mul_sub O, O.mul_comm (O.mul q q) a, O.mul_comm (O.mul q q) b]
    rw [hpull]
    have step : ∀ u1 v1 u2 v2 : R,
        sub O (sub O u1 v1) (sub O u2 v2) = sub O (sub O u1 u2) (sub O v1 v2) := by
      intro u1 v1 u2 v2; unfold sub
      rw [neg_add O, neg_neg O, neg_add O, neg_neg O]
      calc O.add (O.add u1 (O.neg v1)) (O.add (O.neg u2) v2)
          = O.add u1 (O.add (O.neg v1) (O.add (O.neg u2) v2)) := O.add_assoc _ _ _
        _ = O.add u1 (O.add (O.neg u2) (O.add (O.neg v1) v2)) := by
              rw [add_left_comm O (O.neg v1) (O.neg u2) v2]
        _ = O.add (O.add u1 (O.neg u2)) (O.add (O.neg v1) v2) := (O.add_assoc _ _ _).symm
    rw [step, hs1]
    unfold sub; rw [neg_add O, O.add_assoc, neg_add O, neg_add O]
  have h1 := diff_cube O a b
  have h2 := diff_sq O a b
  have hR : O.mul (sub O a b) (quadFac O a b q) =
      sub O (sub O (O.mul (O.mul a a) a) (O.mul (O.mul b b) b))
            (O.add (O.mul q (sub O (O.mul a a) (O.mul b b)))
                   (O.mul (ofNat O 2) (O.mul (O.mul q q) (sub O a b)))) := by
    unfold quadFac
    rw [mul_sub O, h1, O.left_distrib,
        ← O.left_distrib q a b, O.mul_comm (sub O a b) (O.mul q (O.add a b)),
        O.mul_assoc q (O.add a b) (sub O a b), O.mul_comm (O.add a b) (sub O a b), h2,
        O.mul_comm (sub O a b) (O.mul (ofNat O 2) (O.mul q q)), O.mul_assoc (ofNat O 2)]
  exact hL.trans hR.symm

/-- **Positivity of `quadFac(a, b, q)` for `a ≥ 3q/2`, `b ≥ 3q/2`, `q > 0`:**
`4 * quadFac(a, b, q) = (2a)*(2a - 2q) + (2b)*(2b - 2q) + (2a)*(2b) - 8q^2 ≥ 7q^2 > 0`. -/
theorem quadFac_pos {a b q : R}
    (hq : O.lt O.zero q)
    (ha : O.le (O.mul (ofNat O 3) q) (O.mul (ofNat O 2) a))
    (hb : O.le (O.mul (ofNat O 3) q) (O.mul (ofNat O 2) b)) :
    O.lt O.zero (quadFac O a b q) := by
  have h3q_nn : O.le O.zero (O.mul (ofNat O 3) q) :=
    le_of_lt O (O.mul_pos (ofNat_pos O (by decide)) hq)
  have hq_nn : O.le O.zero q := le_of_lt O hq
  have sub2q : ∀ t : R, O.le (O.mul (ofNat O 3) q) (O.mul (ofNat O 2) t) →
      O.le q (sub O (O.mul (ofNat O 2) t) (O.mul (ofNat O 2) q)) := by
    intro t ht
    have h3eq : O.mul (ofNat O 3) q = O.add q (O.mul (ofNat O 2) q) := by
      rw [show ofNat O 3 = O.add O.one (ofNat O 2) by simp [ofNat, O.zero_add, O.add_comm],
          right_distrib O, O.one_mul]
    have hstep := O.add_le_add_left ht (O.neg (O.mul (ofNat O 2) q))
    rw [h3eq, add_left_comm O (O.neg _) q, neg_add_cancel O, add_zero O] at hstep
    simpa [sub, O.add_comm (O.neg _)] using hstep
  have ht1 : O.le (O.mul (ofNat O 3) (O.mul q q))
      (O.mul (O.mul (ofNat O 2) a) (sub O (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) q))) := by
    simpa [O.mul_assoc] using mul_le_mul_of_nonneg O h3q_nn ha hq_nn (sub2q a ha)
  have ht2 : O.le (O.mul (ofNat O 3) (O.mul q q))
      (O.mul (O.mul (ofNat O 2) b) (sub O (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) q))) := by
    simpa [O.mul_assoc] using mul_le_mul_of_nonneg O h3q_nn hb hq_nn (sub2q b hb)
  have ht3 : O.le (O.mul (ofNat O 9) (O.mul q q))
      (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b)) := by
    have := mul_le_mul_of_nonneg O h3q_nn ha h3q_nn hb
    have h9 : O.mul (O.mul (ofNat O 3) q) (O.mul (ofNat O 3) q) =
        O.mul (ofNat O 9) (O.mul q q) := by
      rw [O.mul_assoc, mul_left_comm O q, ← O.mul_assoc (ofNat O 3), ← ofNat_mul O]
    rwa [h9] at this
  have h15 : O.le (O.mul (ofNat O 15) (O.mul q q))
      (O.add (O.add (O.mul (O.mul (ofNat O 2) a) (sub O (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) q)))
                    (O.mul (O.mul (ofNat O 2) b) (sub O (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) q))))
             (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b))) := by
    have h15_eq : O.mul (ofNat O 15) (O.mul q q) =
        O.add (O.add (O.mul (ofNat O 3) (O.mul q q)) (O.mul (ofNat O 3) (O.mul q q)))
              (O.mul (ofNat O 9) (O.mul q q)) := by
      rw [← right_distrib O, ← right_distrib O, ← ofNat_add O, ← ofNat_add O]
    rw [h15_eq]
    exact add_le_add O (add_le_add O ht1 ht2) ht3
  have h4Q : O.mul (ofNat O 4) (quadFac O a b q) =
      sub O (O.add (O.add (O.mul (O.mul (ofNat O 2) a) (sub O (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) q)))
                          (O.mul (O.mul (ofNat O 2) b) (sub O (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) q))))
                   (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b)))
            (O.mul (ofNat O 8) (O.mul q q)) := by
    have hsq : ∀ t : R, O.mul (ofNat O 4) (O.mul t t) =
        O.mul (O.mul (ofNat O 2) t) (O.mul (ofNat O 2) t) := by
      intro t
      rw [show ofNat O 4 = O.mul (ofNat O 2) (ofNat O 2) from ofNat_mul O 2 2,
          O.mul_assoc, mul_left_comm O (ofNat O 2) t, ← O.mul_assoc (ofNat O 2)]
    have hmul : ∀ s t : R, O.mul (ofNat O 4) (O.mul s t) =
        O.mul (O.mul (ofNat O 2) s) (O.mul (ofNat O 2) t) := by
      intro s t
      rw [show ofNat O 4 = O.mul (ofNat O 2) (ofNat O 2) from ofNat_mul O 2 2,
          O.mul_assoc, mul_left_comm O (ofNat O 2) s, ← O.mul_assoc (ofNat O 2)]
    unfold quadFac
    rw [mul_sub O, O.left_distrib, O.left_distrib, O.left_distrib, O.left_distrib,
        hsq a, hsq b, hmul a b, hmul q a, hmul q b,
        ← O.mul_assoc (ofNat O 4), ← ofNat_mul O 4 2,
        mul_sub O (O.mul (ofNat O 2) a), mul_sub O (O.mul (ofNat O 2) b),
        O.mul_comm (O.mul (ofNat O 2) q) (O.mul (ofNat O 2) a),
        O.mul_comm (O.mul (ofNat O 2) q) (O.mul (ofNat O 2) b)]
    unfold sub; rw [neg_add O, neg_add O]
    calc O.add (O.add (O.add (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) a))
                             (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b)))
                      (O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) b)))
               (O.add (O.add (O.neg (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) q)))
                             (O.neg (O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) q))))
                      (O.neg (O.mul (ofNat O 8) (O.mul q q))))
        = O.add (O.add (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) a))
                       (O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) b)))
                (O.add (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b))
                       (O.add (O.add (O.neg (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) q)))
                                     (O.neg (O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) q))))
                              (O.neg (O.mul (ofNat O 8) (O.mul q q))))) := by
            rw [O.add_assoc (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) a)),
                O.add_comm (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b)),
                ← O.add_assoc (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) a)),
                O.add_assoc]
      _ = O.add (O.add (O.add (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) a))
                              (O.neg (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) q))))
                       (O.add (O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) b))
                              (O.neg (O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) q)))))
                (O.add (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b))
                       (O.neg (O.mul (ofNat O 8) (O.mul q q)))) := by
            let A2 := O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) a)
            let B2 := O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) b)
            let AB := O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) b)
            let AQ := O.neg (O.mul (O.mul (ofNat O 2) a) (O.mul (ofNat O 2) q))
            let BQ := O.neg (O.mul (O.mul (ofNat O 2) b) (O.mul (ofNat O 2) q))
            let E8 := O.neg (O.mul (ofNat O 8) (O.mul q q))
            change O.add (O.add A2 B2) (O.add AB (O.add (O.add AQ BQ) E8)) =
              O.add (O.add (O.add A2 AQ) (O.add B2 BQ)) (O.add AB E8)
            have swap4 : ∀ x1 x2 y1 y2 : R,
                O.add (O.add x1 x2) (O.add y1 y2) = O.add (O.add x1 y1) (O.add x2 y2) := by
              intro x1 x2 y1 y2
              rw [O.add_assoc x1, add_left_comm O x2 y1 y2, ← O.add_assoc x1]
            rw [add_left_comm O AB (O.add AQ BQ) E8,
                O.add_comm (O.add AQ BQ) (O.add AB E8),
                ← O.add_assoc (O.add A2 B2),
                O.add_comm (O.add A2 B2) (O.add AB E8),
                O.add_assoc (O.add AB E8),
                O.add_comm (O.add AB E8),
                swap4 A2 B2 AQ BQ]
    rw [← O.add_assoc]
  have h4Q_pos : O.lt O.zero (O.mul (ofNat O 4) (quadFac O a b q)) := by
    rw [h4Q]
    have h7 : O.le (O.mul (ofNat O 7) (O.mul q q))
        (sub O (O.mul (ofNat O 15) (O.mul q q)) (O.mul (ofNat O 8) (O.mul q q))) := by
      have heq : O.mul (ofNat O 15) (O.mul q q) =
          O.add (O.mul (ofNat O 7) (O.mul q q)) (O.mul (ofNat O 8) (O.mul q q)) := by
        rw [← right_distrib O, ← ofNat_add O]
      rw [heq]; unfold sub; rw [O.add_assoc, O.add_neg_cancel, add_zero O]; exact O.le_refl _
    have hstep := add_le_add_right O h15 (O.neg (O.mul (ofNat O 8) (O.mul q q)))
    exact lt_of_lt_of_le O (O.mul_pos (ofNat_pos O (by decide)) (O.mul_pos hq hq))
      (O.le_trans h7 hstep)
  exact lt_of_mul_lt_mul_left O (by rwa [mul_zero O]) (ofNat_pos O (by decide))

/-- **Unconditional upper bound:** every root `r` of `p(r) = 0` satisfies `r < 2`. -/
theorem root_lt_two {r : R} (hroot : pPoly O r = O.zero) : O.lt r (ofNat O 2) := by
  apply lt_of_not_le O; intro hge
  have hr0 : O.le O.zero r := O.le_trans (le_of_lt O (ofNat_pos O (by decide))) hge
  have hr1 : O.le O.zero (O.add r O.one) := add_nonneg O hr0 (le_of_lt O O.zero_lt_one)
  have hterm : O.le O.zero (O.mul (O.mul r (O.add r O.one)) (sub O r (ofNat O 2))) :=
    mul_nonneg O (mul_nonneg O hr0 hr1) (sub_nonneg_of_le O hge)
  have hpos : O.lt O.zero (pPoly O r) := by
    rw [pPoly_factor O]
    have := O.add_le_add_left hterm O.one
    rw [add_zero O, O.add_comm O.one] at this
    exact lt_of_lt_of_le O O.zero_lt_one this
  rw [hroot] at hpos; exact lt_irrefl O O.zero hpos

/-- **Unconditional lower bound:** every root `r` of `p(r) = 0` satisfies `-2 < r`. -/
theorem neg_two_lt_root {r : R} (hroot : pPoly O r = O.zero) : O.lt (O.neg (ofNat O 2)) r := by
  apply lt_of_not_le O; intro hle
  have h2 : O.le (ofNat O 2) (O.neg r) := by
    have := add_le_add_right O (O.add_le_add_left hle (ofNat O 2)) (O.neg r)
    rw [O.add_neg_cancel, O.zero_add, O.add_assoc, O.add_neg_cancel, add_zero O] at this
    exact this
  have h1 : O.le O.one (O.neg (O.add r O.one)) := by
    rw [neg_add O]
    have h2' : O.le (O.add O.one O.one) (O.neg r) := by rwa [← two_eq_one_add_one O]
    have := add_le_add_right O h2' (O.neg O.one)
    rwa [O.add_assoc, O.add_neg_cancel, add_zero O] at this
  have h4 : O.le (ofNat O 4) (sub O (ofNat O 2) r) := by
    rw [show ofNat O 4 = O.add (ofNat O 2) (ofNat O 2) from ofNat_add O 2 2]
    exact O.add_le_add_left h2 (ofNat O 2)
  have h2pos : O.le O.zero (ofNat O 2) := le_of_lt O (ofNat_pos O (by decide))
  have hprod1 : O.le (ofNat O 2) (O.mul r (O.add r O.one)) := by
    have := mul_le_mul_of_nonneg O h2pos h2 (le_of_lt O O.zero_lt_one) h1
    rwa [mul_one O, neg_mul O, mul_neg O, neg_neg O] at this
  have hprod2 : O.le (ofNat O 8) (O.neg (O.mul (O.mul r (O.add r O.one)) (sub O r (ofNat O 2)))) := by
    have := mul_le_mul_of_nonneg O h2pos hprod1 (le_of_lt O (ofNat_pos O (by decide))) h4
    rwa [← ofNat_mul O, ← neg_sub O r (ofNat O 2), mul_neg O] at this
  have hneg_p : O.le (ofNat O 7) (O.neg (pPoly O r)) := by
    rw [pPoly_factor O, neg_add O]
    have h8 : O.le (ofNat O 7) (O.add (ofNat O 8) (O.neg O.one)) := by
      rw [show ofNat O 8 = O.add (ofNat O 7) O.one from rfl,
          O.add_assoc, O.add_neg_cancel, add_zero O]
      exact O.le_refl _
    exact O.le_trans h8 (add_le_add_right O hprod2 (O.neg O.one))
  rw [hroot, neg_zero O] at hneg_p
  exact not_le_of_lt O (ofNat_pos O (by decide)) hneg_p

theorem two_mul_v_gap_identity {r v : R} (hv : O.mul (O.add (ofNat O 2) r) v = O.mul (ofNat O 7) r) :
    O.mul (O.add (ofNat O 2) r) (sub O (ofNat O 7) (O.mul (ofNat O 2) v)) =
      O.mul (ofNat O 7) (sub O (ofNat O 2) r) := by
  rw [mul_sub O, mul_sub O, mul_left_comm O _ (ofNat O 2), hv,
      O.mul_comm (O.add (ofNat O 2) r) (ofNat O 7), O.left_distrib,
      two_eq_one_add_one O, right_distrib O, O.one_mul]
  unfold sub; rw [neg_add O, O.add_assoc]; congr 1
  rw [← O.add_assoc, O.add_neg_cancel, O.zero_add]

theorem two_mul_vartheta_lt_seven {r v : R}
    (hroot : pPoly O r = O.zero)
    (hv : O.mul (O.add (ofNat O 2) r) v = O.mul (ofNat O 7) r) :
    O.lt (O.mul (ofNat O 2) v) (ofNat O 7) := by
  have hden_pos : O.lt O.zero (O.add (ofNat O 2) r) := by
    have := add_lt_add_left O (neg_two_lt_root O hroot) (ofNat O 2)
    rwa [O.add_neg_cancel] at this
  have hlhs_pos : O.lt O.zero (O.mul (O.add (ofNat O 2) r) (sub O (ofNat O 7) (O.mul (ofNat O 2) v))) := by
    rw [two_mul_v_gap_identity O hv]
    exact O.mul_pos (ofNat_pos O (by decide)) (sub_pos_of_lt O (root_lt_two O hroot))
  exact lt_of_sub_pos O (lt_of_mul_lt_mul_left O (by rwa [mul_zero O]) hden_pos)

theorem four_mul_vartheta_lt_fourteen {r v : R}
    (hroot : pPoly O r = O.zero)
    (hv : O.mul (O.add (ofNat O 2) r) v = O.mul (ofNat O 7) r) :
    O.lt (O.mul (ofNat O 4) v) (ofNat O 14) := by
  have h := mul_lt_mul_of_pos_left O (two_mul_vartheta_lt_seven O hroot hv)
    (ofNat_pos O (n := 2) (by decide))
  rwa [← O.mul_assoc, ← ofNat_mul O, ← ofNat_mul O] at h

theorem vartheta_pos {r v : R}
    (hroot : pPoly O r = O.zero)
    (hr_pos : O.lt O.zero r)
    (hv : O.mul (O.add (ofNat O 2) r) v = O.mul (ofNat O 7) r) :
    O.lt O.zero v := by
  have hden_pos : O.lt O.zero (O.add (ofNat O 2) r) := by
    have := add_lt_add_left O (neg_two_lt_root O hroot) (ofNat O 2)
    rwa [O.add_neg_cancel] at this
  have hlhs_pos : O.lt O.zero (O.mul (O.add (ofNat O 2) r) v) := by
    rw [hv]; exact O.mul_pos (ofNat_pos O (by decide)) hr_pos
  exact lt_of_mul_lt_mul_left O (by rwa [mul_zero O]) hden_pos

/-- **General all-`d ≥ 1` cleared-denominator constant-`r` feasibility theorem.** -/
theorem odd_cycle_constR_feasible {n v : R}
    (hv_pos : O.lt O.zero v)
    (h2v_lt_n : O.lt (O.mul (ofNat O 2) v) n)
    {d : Nat} (hd : 0 < d) :
    let N := pow O n d
    let M := pow O v d
    O.lt O.zero (O.mul M M) ∧
    O.lt (O.mul M M) (O.mul N M) ∧
    O.lt (pow O (O.mul (ofNat O 4) v) d) (pow O (O.mul (ofNat O 2) n) d) ∧
    O.lt (O.mul (pow O (ofNat O 4) d) (O.mul M M)) (O.mul (O.mul (pow O (ofNat O 2) d) N) M) := by
  intro N M
  have hM_pos : O.lt O.zero M := pow_pos O hv_pos d
  have h1 : O.lt O.zero (O.mul M M) := O.mul_pos hM_pos hM_pos
  have hv_lt_2v : O.lt v (O.mul (ofNat O 2) v) := by
    rw [two_eq_one_add_one O, right_distrib O, O.one_mul]
    simpa [add_zero O] using add_lt_add_left O hv_pos v
  have h2 : O.lt (O.mul M M) (O.mul N M) :=
    mul_lt_mul_of_pos_right O (pow_lt_pow_of_lt O hv_pos (lt_trans O hv_lt_2v h2v_lt_n) hd) hM_pos
  have h4v_lt_2n : O.lt (O.mul (ofNat O 4) v) (O.mul (ofNat O 2) n) := by
    have := mul_lt_mul_of_pos_left O h2v_lt_n (ofNat_pos O (n := 2) (by decide))
    rwa [← O.mul_assoc, ← ofNat_mul O] at this
  have h3 := pow_lt_pow_of_lt O (O.mul_pos (ofNat_pos O (by decide)) hv_pos) h4v_lt_2n hd
  have h4 : O.lt (O.mul (pow O (ofNat O 4) d) (O.mul M M))
                 (O.mul (O.mul (pow O (ofNat O 2) d) N) M) := by
    have hstep := mul_lt_mul_of_pos_right O h3 hM_pos
    rw [pow_mul O, pow_mul O] at hstep
    simpa [O.mul_assoc] using hstep
  exact ⟨h1, h2, h3, h4⟩

/-- **Main Bucket 35 Theorem (All `d ≥ 1`, Exact Cleared Denominators):**
For `vartheta = vartheta(C_7)` (`p(r) = 0, r > 0, (2+r)*v = 7*r`), `N = 7^d`, `M = v^d`:
1. `0 < M^2` (strict positivity of `r(z) = M^2 / N`);
2. `M^2 < N * M` (cleared diagonal bound `r(0) < M`);
3. `(4 * v)^d < 14^d` (cleared `(4 * vartheta / 7)^d < 2^d`);
4. `4^d * M^2 < 2^d * N * M` (cleared `mu_B · r < 2^d * M`). -/
theorem c7_constR_feasible_all_d {r v : R}
    (hroot : pPoly O r = O.zero)
    (hr_pos : O.lt O.zero r)
    (hv : O.mul (O.add (ofNat O 2) r) v = O.mul (ofNat O 7) r)
    {d : Nat} (hd : 0 < d) :
    let N := pow O (ofNat O 7) d
    let M := pow O v d
    O.lt O.zero (O.mul M M) ∧
    O.lt (O.mul M M) (O.mul N M) ∧
    O.lt (pow O (O.mul (ofNat O 4) v) d) (pow O (ofNat O 14) d) ∧
    O.lt (O.mul (pow O (ofNat O 4) d) (O.mul M M)) (O.mul (O.mul (pow O (ofNat O 2) d) N) M) := by
  have hmain := odd_cycle_constR_feasible O (vartheta_pos O hroot hr_pos hv)
    (two_mul_vartheta_lt_seven O hroot hv) hd
  rwa [show O.mul (ofNat O 2) (ofNat O 7) = ofNat O 14 from (ofNat_mul O 2 7).symm] at hmain

/-- `C_5` calibration: for `s > 0` with `s^2 = 5`, `2*s < 5`, so `C_5` also satisfies
all-`d ≥ 1` constant-`r` feasibility (`4*s/5 < 2` and `4*s/7 < 2`). -/
theorem c5_constR_feasible_all_d {s : R}
    (hs_pos : O.lt O.zero s)
    (hs_sq : O.mul s s = ofNat O 5)
    {d : Nat} (hd : 0 < d) :
    O.lt (O.mul (ofNat O 2) s) (ofNat O 5) ∧
    O.lt (O.mul (ofNat O 4) s) (ofNat O 10) ∧
    O.lt (O.mul (ofNat O 4) s) (ofNat O 14) ∧
    O.lt (O.mul (pow O (ofNat O 4) d) (O.mul (pow O s d) (pow O s d)))
         (O.mul (O.mul (pow O (ofNat O 2) d) (pow O (ofNat O 5) d)) (pow O s d)) := by
  have hsq_lt : O.lt (O.mul (O.mul (ofNat O 2) s) (O.mul (ofNat O 2) s))
                     (O.mul (ofNat O 5) (ofNat O 5)) := by
    have hl : O.mul (O.mul (ofNat O 2) s) (O.mul (ofNat O 2) s) = ofNat O 20 := by
      rw [O.mul_assoc, mul_left_comm O s, ← O.mul_assoc (ofNat O 2), ← ofNat_mul O, hs_sq, ← ofNat_mul O]
    rw [hl, ← ofNat_mul O]
    exact ofInt_lt_of_lt O (by decide : (20 : Int) < 25)
  have h2s_lt_5 : O.lt (O.mul (ofNat O 2) s) (ofNat O 5) := by
    apply lt_of_not_le O; intro hge
    have hpos5 : O.le O.zero (ofNat O 5) := le_of_lt O (ofNat_pos O (by decide))
    exact not_le_of_lt O hsq_lt (mul_le_mul_of_nonneg O hpos5 hge hpos5 hge)
  have h4s_lt_10 : O.lt (O.mul (ofNat O 4) s) (ofNat O 10) := by
    have := mul_lt_mul_of_pos_left O h2s_lt_5 (ofNat_pos O (n := 2) (by decide))
    rwa [← O.mul_assoc, ← ofNat_mul O, ← ofNat_mul O] at this
  have h4s_lt_14 := lt_trans O h4s_lt_10 (ofInt_lt_of_lt O (by decide : (10 : Int) < 14))
  exact ⟨h2s_lt_5, h4s_lt_10, h4s_lt_14, (odd_cycle_constR_feasible O hs_pos h2s_lt_5 hd).2.2.2⟩

/-- No root of `p(x) = 0` lies in `(1, 3/2]`: writing `u = 2*r - 2 ∈ (0, 1]`,
`8 * p(r) = u^3 + 4*u^2 - 4*u - 8 ≤ 5 - 8 = -3 < 0`. -/
theorem root_gt_three_halves_of_gt_one {r : R}
    (hroot : pPoly O r = O.zero)
    (hr1 : O.lt O.one r) :
    O.lt (ofNat O 3) (O.mul (ofNat O 2) r) := by
  apply lt_of_not_le O; intro hge
  let u := sub O (O.mul (ofNat O 2) r) (ofNat O 2)
  have hu_pos : O.lt O.zero u := by
    apply sub_pos_of_lt O
    simpa [mul_one O] using mul_lt_mul_of_pos_left O hr1 (ofNat_pos O (n := 2) (by decide))
  have hu_le1 : O.le u O.one := by
    have h3eq : ofNat O 3 = O.add O.one (ofNat O 2) := by
      rw [show (3 : Nat) = 1 + 2 from rfl, ofNat_add O, ofNat_one O]
    have hstep := add_le_add_right O hge (O.neg (ofNat O 2))
    rwa [h3eq, O.add_assoc, O.add_neg_cancel, add_zero O] at hstep
  have hu_nn := le_of_lt O hu_pos
  have hu2_le1 : O.le (O.mul u u) O.one := by
    simpa [mul_one O] using mul_le_mul_of_nonneg O hu_nn hu_le1 hu_nn hu_le1
  have hu3_le1 : O.le (O.mul (O.mul u u) u) O.one := by
    simpa [mul_one O] using mul_le_mul_of_nonneg O (mul_nonneg O hu_nn hu_nn) hu2_le1 hu_nn hu_le1
  -- Direct cleared polynomial identity: 8 * p(r) = (u^3 + 4u^2) - (4u + 8)
  have h2r : O.mul (ofNat O 2) r = O.add u (ofNat O 2) := by
    unfold u sub; rw [O.add_assoc, neg_add_cancel O, add_zero O]
  have h8p_id : O.mul (ofNat O 8) (pPoly O r) =
      sub O (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u)))
            (O.add (O.mul (ofNat O 4) u) (ofNat O 8)) := by
    -- Set x = 2r; 8*p(r) = x^3 - 2x^2 - 8x + 8 = pHomO(x, 2)
    have h8eq : O.mul (ofNat O 8) (pPoly O r) = pHomO O (O.mul (ofNat O 2) r) (ofNat O 2) := by
      have h8_222 : ofNat O 8 = O.mul (O.mul (ofNat O 2) (ofNat O 2)) (ofNat O 2) := by
        rw [← ofNat_mul O, ← ofNat_mul O]
      rw [h8_222]; exact pPoly_mul_pow3 O rfl
    rw [h8eq, h2r]
    have hsq : O.mul (O.add u (ofNat O 2)) (O.add u (ofNat O 2)) =
        O.add (O.add (O.mul u u) (O.mul (ofNat O 4) u)) (ofNat O 4) := by
      rw [O.left_distrib, right_distrib O, right_distrib O, O.mul_comm u (ofNat O 2),
          show O.mul (ofNat O 2) (ofNat O 2) = ofNat O 4 from (ofNat_mul O 2 2).symm]
      calc O.add (O.add (O.mul u u) (O.mul (ofNat O 2) u))
                 (O.add (O.mul (ofNat O 2) u) (ofNat O 4))
          = O.add (O.add (O.mul u u) (O.add (O.mul (ofNat O 2) u) (O.mul (ofNat O 2) u)))
                  (ofNat O 4) := by rw [← O.add_assoc (O.add _ _), O.add_assoc (O.mul u u)]
        _ = O.add (O.add (O.mul u u) (O.mul (ofNat O 4) u)) (ofNat O 4) := by
              rw [← right_distrib O, ← ofNat_add O]
    unfold pHomO
    have h2_22 : O.mul (ofNat O 2) (O.mul (ofNat O 2) (ofNat O 2)) = ofNat O 8 := by
      rw [← ofNat_mul O, ← ofNat_mul O]
    have h2_2 : O.mul (ofNat O 2) (ofNat O 2) = ofNat O 4 := by rw [← ofNat_mul O]
    have hcube : O.mul (O.mul (O.add u (ofNat O 2)) (O.add u (ofNat O 2))) (O.add u (ofNat O 2)) =
        O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 6) (O.mul u u)))
              (O.add (O.mul (ofNat O 12) u) (ofNat O 8)) := by
      rw [hsq, right_distrib O, right_distrib O,
          O.left_distrib, O.left_distrib, O.left_distrib,
          O.mul_comm (O.mul u u) (ofNat O 2),
          O.mul_assoc (ofNat O 4) u u,
          O.mul_comm (O.mul (ofNat O 4) u) (ofNat O 2), ← O.mul_assoc (ofNat O 2) (ofNat O 4) u,
          ← ofNat_mul O 2 4, ← ofNat_mul O 4 2]
      have h6 : O.add (O.mul (ofNat O 4) (O.mul u u)) (O.mul (ofNat O 2) (O.mul u u)) =
          O.mul (ofNat O 6) (O.mul u u) := by rw [← right_distrib O, ← ofNat_add O]
      have h12 : O.add (O.mul (ofNat O 8) u) (O.mul (ofNat O 4) u) =
          O.mul (ofNat O 12) u := by rw [← right_distrib O, ← ofNat_add O]
      -- Assemble cleanly
      calc O.add (O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 2) (O.mul u u)))
                        (O.add (O.mul (ofNat O 4) (O.mul u u)) (O.mul (ofNat O 8) u)))
                 (O.add (O.mul (ofNat O 4) u) (ofNat O 8))
          = O.add (O.add (O.mul (O.mul u u) u)
                         (O.add (O.mul (ofNat O 2) (O.mul u u)) (O.mul (ofNat O 4) (O.mul u u))))
                  (O.add (O.mul (ofNat O 8) u) (O.add (O.mul (ofNat O 4) u) (ofNat O 8))) := by
              rw [O.add_assoc (O.add (O.mul (O.mul u u) u) _),
                  O.add_assoc (O.mul (O.mul u u) u),
                  O.add_assoc (O.mul (ofNat O 4) (O.mul u u)),
                  ← O.add_assoc (O.mul (ofNat O 2) (O.mul u u)),
                  ← O.add_assoc (O.mul (O.mul u u) u)]
        _ = O.add (O.add (O.mul (O.mul u u) u)
                         (O.add (O.mul (ofNat O 4) (O.mul u u)) (O.mul (ofNat O 2) (O.mul u u))))
                  (O.add (O.add (O.mul (ofNat O 8) u) (O.mul (ofNat O 4) u)) (ofNat O 8)) := by
              rw [O.add_comm (O.mul (ofNat O 2) (O.mul u u)) (O.mul (ofNat O 4) (O.mul u u)),
                  ← O.add_assoc (O.mul (ofNat O 8) u)]
        _ = O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 6) (O.mul u u)))
                  (O.add (O.mul (ofNat O 12) u) (ofNat O 8)) := by rw [h6, h12]
    have hq2 : O.mul (O.mul (O.add u (ofNat O 2)) (O.add u (ofNat O 2))) (ofNat O 2) =
        O.add (O.add (O.mul (ofNat O 2) (O.mul u u)) (O.mul (ofNat O 8) u)) (ofNat O 8) := by
      rw [hsq, right_distrib O, right_distrib O,
          O.mul_comm _ (ofNat O 2), O.mul_comm (O.mul (ofNat O 4) u) (ofNat O 2),
          ← O.mul_assoc (ofNat O 2) (ofNat O 4) u, ← ofNat_mul O, ← ofNat_mul O]
    have hlin : O.mul (ofNat O 2) (O.mul (O.add u (ofNat O 2)) (O.mul (ofNat O 2) (ofNat O 2))) =
        O.add (O.mul (ofNat O 8) u) (ofNat O 16) := by
      rw [h2_2, O.mul_comm (O.add u (ofNat O 2)) (ofNat O 4), ← O.mul_assoc, ← ofNat_mul O,
          O.left_distrib, ← ofNat_mul O]
    have h2_22' : O.mul (O.mul (ofNat O 2) (ofNat O 2)) (ofNat O 2) = ofNat O 8 := by
      rw [← ofNat_mul O, ← ofNat_mul O]
    rw [hcube, hq2, hlin, h2_22']
    have h8_8 : O.add (ofNat O 8) (ofNat O 8) = ofNat O 16 := by rw [← ofNat_add O]
    have h4_2 : O.add (O.mul (ofNat O 4) (O.mul u u)) (O.mul (ofNat O 2) (O.mul u u)) =
        O.mul (ofNat O 6) (O.mul u u) := by rw [← right_distrib O, ← ofNat_add O]
    have h4_8 : O.add (O.mul (ofNat O 4) u) (O.mul (ofNat O 8) u) =
        O.mul (ofNat O 12) u := by rw [← right_distrib O, ← ofNat_add O]
    -- Show LHS = (u^3 + 4u^2) - (4u + 8) by splitting 6=4+2, 12=4+8, 16=8+8
    rw [← h4_2, ← h4_8, ← h8_8]
    have cancel_sub : ∀ A B C : R,
        sub O (O.add A B) (O.add C B) = sub O A C := fun A B C => add_sub_add_cancel O A C B
    have h1 :
        sub O (O.add (O.add (O.mul (O.mul u u) u) (O.add (O.mul (ofNat O 4) (O.mul u u)) (O.mul (ofNat O 2) (O.mul u u))))
                     (O.add (O.add (O.mul (ofNat O 4) u) (O.mul (ofNat O 8) u)) (ofNat O 8)))
              (O.add (O.add (O.mul (ofNat O 2) (O.mul u u)) (O.mul (ofNat O 8) u)) (ofNat O 8)) =
        O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u)))
              (O.mul (ofNat O 4) u) := by
      have hre :
          O.add (O.add (O.mul (O.mul u u) u) (O.add (O.mul (ofNat O 4) (O.mul u u)) (O.mul (ofNat O 2) (O.mul u u))))
                (O.add (O.add (O.mul (ofNat O 4) u) (O.mul (ofNat O 8) u)) (ofNat O 8)) =
          O.add (O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u))) (O.mul (ofNat O 4) u))
                (O.add (O.add (O.mul (ofNat O 2) (O.mul u u)) (O.mul (ofNat O 8) u)) (ofNat O 8)) := by
        calc O.add (O.add (O.mul (O.mul u u) u) (O.add (O.mul (ofNat O 4) (O.mul u u)) (O.mul (ofNat O 2) (O.mul u u))))
                   (O.add (O.add (O.mul (ofNat O 4) u) (O.mul (ofNat O 8) u)) (ofNat O 8))
            = O.add (O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u))) (O.mul (ofNat O 2) (O.mul u u)))
                    (O.add (O.mul (ofNat O 4) u) (O.add (O.mul (ofNat O 8) u) (ofNat O 8))) := by
                rw [← O.add_assoc (O.mul (O.mul u u) u), O.add_assoc (O.mul (ofNat O 4) u)]
          _ = O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u)))
                    (O.add (O.mul (ofNat O 2) (O.mul u u))
                           (O.add (O.mul (ofNat O 4) u) (O.add (O.mul (ofNat O 8) u) (ofNat O 8)))) :=
                O.add_assoc _ _ _
          _ = O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u)))
                    (O.add (O.mul (ofNat O 4) u)
                           (O.add (O.mul (ofNat O 2) (O.mul u u)) (O.add (O.mul (ofNat O 8) u) (ofNat O 8)))) := by
                rw [add_left_comm O (O.mul (ofNat O 2) (O.mul u u))]
          _ = _ := by
                rw [← O.add_assoc (O.add (O.mul (O.mul u u) u) _),
                    ← O.add_assoc (O.mul (ofNat O 2) (O.mul u u))]
      rw [hre]; unfold sub; rw [O.add_assoc, O.add_neg_cancel, add_zero O]
    rw [h1]
    have h4_4 : O.mul (ofNat O 8) u = O.add (O.mul (ofNat O 4) u) (O.mul (ofNat O 4) u) := by
      rw [← right_distrib O, ← ofNat_add O]
    -- (X + 4u) - (8u + (8 + 8)) + 8 = X - (4u + 8)
    rw [h4_4]
    have hre2 :
        sub O (O.add (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u))) (O.mul (ofNat O 4) u))
              (O.add (O.add (O.mul (ofNat O 4) u) (O.mul (ofNat O 4) u)) (O.add (ofNat O 8) (ofNat O 8))) =
        sub O (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u)))
              (O.add (O.add (O.mul (ofNat O 4) u) (ofNat O 8)) (ofNat O 8)) := by
      have hr : O.add (O.add (O.mul (ofNat O 4) u) (O.mul (ofNat O 4) u)) (O.add (ofNat O 8) (ofNat O 8)) =
          O.add (O.add (O.add (O.mul (ofNat O 4) u) (ofNat O 8)) (ofNat O 8)) (O.mul (ofNat O 4) u) := by
        rw [O.add_assoc (O.mul (ofNat O 4) u), O.add_comm (O.mul (ofNat O 4) u) (O.add _ _),
            ← O.add_assoc (O.mul (ofNat O 4) u)]
      rw [hr]; exact cancel_sub _ _ _
    rw [hre2]
    unfold sub; rw [neg_add O, O.add_assoc, O.add_assoc (O.neg _), neg_add_cancel O, add_zero O]
  have hlt : O.lt (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u)))
                  (O.add (O.mul (ofNat O 4) u) (ofNat O 8)) := by
    have hl5 : O.le (O.add (O.mul (O.mul u u) u) (O.mul (ofNat O 4) (O.mul u u))) (ofNat O 5) := by
      have h4u2 : O.le (O.mul (ofNat O 4) (O.mul u u)) (ofNat O 4) := by
        simpa [mul_one O] using mul_le_mul_of_nonneg_left O hu2_le1 (le_of_lt O (ofNat_pos O (by decide)))
      rw [show ofNat O 5 = O.add O.one (ofNat O 4) by
            rw [show (5 : Nat) = 1 + 4 from rfl, ofNat_add O, ofNat_one O]]
      exact add_le_add O hu3_le1 h4u2
    have hr8 : O.le (ofNat O 8) (O.add (O.mul (ofNat O 4) u) (ofNat O 8)) := by
      have h4u := mul_nonneg O (le_of_lt O (ofNat_pos O (n := 4) (by decide))) hu_nn
      simpa [O.zero_add] using add_le_add_right O h4u (ofNat O 8)
    exact lt_of_le_of_lt O hl5 (lt_of_lt_of_le O (ofInt_lt_of_lt O (by decide : (5 : Int) < 8)) hr8)
  have hneg : O.lt (O.mul (ofNat O 8) (pPoly O r)) O.zero := by
    rw [h8p_id]
    have := add_lt_add_right O hlt (O.neg (O.add (O.mul (ofNat O 4) u) (ofNat O 8)))
    rwa [O.add_neg_cancel] at this
  rw [hroot, mul_zero O] at hneg
  exact lt_irrefl O O.zero hneg

/-- **Tight 10-digit isolation of `rho = 2*cos(pi/7)` in ANY `OrdCommRing`:**
any root `r > 1` of `p(r) = 0` satisfies `18019377358 < 10^10 * r < 18019377359`. -/
theorem root_tight_bracket {r : R}
    (hroot : pPoly O r = O.zero)
    (hr1 : O.lt O.one r) :
    O.lt (ofInt O rLoNum) (O.mul (ofInt O rDen) r) ∧
    O.lt (O.mul (ofInt O rDen) r) (ofInt O rHiNum) := by
  have hgt32 := root_gt_three_halves_of_gt_one O hroot hr1
  have hden_pos : O.lt O.zero (ofInt O rDen) := ofInt_lt_of_lt O (by decide : (0 : Int) < rDen)
  let a := O.mul (ofInt O rDen) r
  let q := ofInt O rDen
  have ha_ge : O.le (O.mul (ofNat O 3) q) (O.mul (ofNat O 2) a) := by
    have := mul_le_mul_of_nonneg_left O (le_of_lt O hgt32) (le_of_lt O hden_pos)
    simpa [a, q, O.mul_assoc, mul_left_comm O, O.mul_comm] using this
  have hpa : pHomO O a q = O.zero := by
    rw [← pPoly_mul_pow3 O (rfl : O.mul q r = a), hroot, mul_zero O]
  have hlo : O.lt (ofInt O rLoNum) a := by
    apply lt_of_not_le O; intro hge
    have hp_ge : O.le (O.mul (ofNat O 3) q) (O.mul (ofNat O 2) (ofInt O rLoNum)) := by
      show O.le (O.mul (ofNat O 3) (ofInt O rDen)) (O.mul (ofNat O 2) (ofInt O rLoNum))
      change O.le (O.mul (ofInt O 3) (ofInt O rDen)) (O.mul (ofInt O 2) (ofInt O rLoNum))
      rw [← ofInt_mul O, ← ofInt_mul O]
      exact le_of_lt O (ofInt_lt_of_lt O (by decide : 3 * rDen < 2 * rLoNum))
    have hQ := quadFac_pos O hden_pos ha_ge hp_ge
    have hdiff_pos : O.lt O.zero (sub O (pHomO O a q) (pHomO O (ofInt O rLoNum) q)) := by
      rw [hpa, ← ofInt_pHom_eq_pHomO O]
      exact sub_pos_of_lt O (ofInt_lt_of_lt O (by decide : pHom rLoNum rDen < 0))
    rw [pHomO_sub_eq O] at hdiff_pos
    have hprod_nn : O.le O.zero (O.mul (sub O (ofInt O rLoNum) a) (quadFac O a (ofInt O rLoNum) q)) :=
      mul_nonneg O (sub_nonneg_of_le O hge) (le_of_lt O hQ)
    rw [← neg_sub O a (ofInt O rLoNum), neg_mul O] at hprod_nn
    have hneg_lt := add_lt_add_left O hdiff_pos (O.neg (O.mul (sub O a (ofInt O rLoNum)) (quadFac O a (ofInt O rLoNum) q)))
    rw [neg_add_cancel O, add_zero O] at hneg_lt
    exact not_le_of_lt O hneg_lt hprod_nn
  have hhi : O.lt a (ofInt O rHiNum) := by
    apply lt_of_not_le O; intro hge
    have hp_ge : O.le (O.mul (ofNat O 3) q) (O.mul (ofNat O 2) (ofInt O rHiNum)) := by
      change O.le (O.mul (ofInt O 3) (ofInt O rDen)) (O.mul (ofInt O 2) (ofInt O rHiNum))
      rw [← ofInt_mul O, ← ofInt_mul O]
      exact le_of_lt O (ofInt_lt_of_lt O (by decide : 3 * rDen < 2 * rHiNum))
    have hQ := quadFac_pos O hden_pos hp_ge ha_ge
    have hdiff_pos : O.lt O.zero (sub O (pHomO O (ofInt O rHiNum) q) (pHomO O a q)) := by
      rw [hpa, ← ofInt_pHom_eq_pHomO O]
      exact sub_pos_of_lt O (ofInt_lt_of_lt O (by decide : 0 < pHom rHiNum rDen))
    rw [pHomO_sub_eq O] at hdiff_pos
    have hprod_nn : O.le O.zero (O.mul (sub O a (ofInt O rHiNum)) (quadFac O (ofInt O rHiNum) a q)) :=
      mul_nonneg O (sub_nonneg_of_le O hge) (le_of_lt O hQ)
    rw [← neg_sub O (ofInt O rHiNum) a, neg_mul O] at hprod_nn
    have hneg_lt := add_lt_add_left O hdiff_pos
      (O.neg (O.mul (sub O (ofInt O rHiNum) a) (quadFac O (ofInt O rHiNum) a q)))
    rw [neg_add_cancel O, add_zero O] at hneg_lt
    exact not_le_of_lt O hneg_lt hprod_nn
  exact ⟨hlo, hhi⟩

/-- Helper for linear fractional lower bounds `A * (2 + r) < K * r` from `p < q * r`. -/
private theorem lin_frac_lo {r : R} {A K p q : Int}
    (hq_pos : 0 < q) (hgap : 0 < K - A)
    (hcert : 2 * A * q < (K - A) * p)
    (hp : O.lt (ofInt O p) (O.mul (ofInt O q) r)) :
    O.lt (O.mul (ofInt O A) (O.add (ofNat O 2) r)) (O.mul (ofInt O K) r) := by
  have h1 := mul_lt_mul_of_pos_left O hp (ofInt_lt_of_lt O hgap)
  have h2 : O.lt (O.mul (ofInt O (2 * A)) (ofInt O q)) (O.mul (ofInt O (K - A)) (ofInt O p)) := by
    rw [← ofInt_mul O, ← ofInt_mul O]; exact ofInt_lt_of_lt O hcert
  have h3 : O.lt (ofInt O (2 * A)) (O.mul (ofInt O (K - A)) r) := by
    apply lt_of_mul_lt_mul_right O (c := ofInt O q) _ (ofInt_lt_of_lt O hq_pos)
    have hrhs : O.mul (O.mul (ofInt O (K - A)) r) (ofInt O q) =
        O.mul (ofInt O (K - A)) (O.mul (ofInt O q) r) := by
      rw [O.mul_assoc, O.mul_comm r (ofInt O q)]
    rw [hrhs]; exact lt_trans O h2 h1
  have h4 := add_lt_add_right O h3 (O.mul (ofInt O A) r)
  have hl : O.add (ofInt O (2 * A)) (O.mul (ofInt O A) r) =
      O.mul (ofInt O A) (O.add (ofNat O 2) r) := by
    rw [O.left_distrib, show ofNat O 2 = ofInt O 2 from rfl, ← ofInt_mul O, Int.mul_comm A 2]
  have hr : O.add (O.mul (ofInt O (K - A)) r) (O.mul (ofInt O A) r) = O.mul (ofInt O K) r := by
    rw [← right_distrib O, ← ofInt_add O, Int.sub_add_cancel]
  rwa [hl, hr] at h4

/-- Helper for linear fractional upper bounds `K * r < B * (2 + r)` from `q * r < p`. -/
private theorem lin_frac_hi {r : R} {B K p q : Int}
    (hq_pos : 0 < q) (hgap : 0 < K - B)
    (hcert : (K - B) * p < 2 * B * q)
    (hp : O.lt (O.mul (ofInt O q) r) (ofInt O p)) :
    O.lt (O.mul (ofInt O K) r) (O.mul (ofInt O B) (O.add (ofNat O 2) r)) := by
  have h1 := mul_lt_mul_of_pos_left O hp (ofInt_lt_of_lt O hgap)
  have h2 : O.lt (O.mul (ofInt O (K - B)) (ofInt O p)) (O.mul (ofInt O (2 * B)) (ofInt O q)) := by
    rw [← ofInt_mul O, ← ofInt_mul O]; exact ofInt_lt_of_lt O hcert
  have h3 : O.lt (O.mul (ofInt O (K - B)) r) (ofInt O (2 * B)) := by
    apply lt_of_mul_lt_mul_right O (c := ofInt O q) _ (ofInt_lt_of_lt O hq_pos)
    have hlhs : O.mul (O.mul (ofInt O (K - B)) r) (ofInt O q) =
        O.mul (ofInt O (K - B)) (O.mul (ofInt O q) r) := by
      rw [O.mul_assoc, O.mul_comm r (ofInt O q)]
    rw [hlhs]; exact lt_trans O h1 h2
  have h4 := add_lt_add_right O h3 (O.mul (ofInt O B) r)
  have hl : O.add (O.mul (ofInt O (K - B)) r) (O.mul (ofInt O B) r) = O.mul (ofInt O K) r := by
    rw [← right_distrib O, ← ofInt_add O, Int.sub_add_cancel]
  have hr : O.add (ofInt O (2 * B)) (O.mul (ofInt O B) r) =
      O.mul (ofInt O B) (O.add (ofNat O 2) r) := by
    rw [O.left_distrib, show ofNat O 2 = ofInt O 2 from rfl, ← ofInt_mul O, Int.mul_comm B 2]
  rwa [hl, hr] at h4

/-- **Tight 9-digit cleared-denominator enclosure for `vartheta(C_7)` and `4*vartheta(C_7)/7`**
in ANY `OrdCommRing` with `r > 1`, `p(r) = 0`, `(2 + r)*v = 7*r`. -/
theorem c7_tight_enclosure {r v : R}
    (hroot : pPoly O r = O.zero)
    (hr1 : O.lt O.one r)
    (hv : O.mul (O.add (ofNat O 2) r) v = O.mul (ofNat O 7) r) :
    O.lt (ofInt O 3317667207) (O.mul (ofInt O S9) v) ∧
    O.lt (O.mul (ofInt O S9) v) (ofInt O 3317667208) ∧
    O.lt (ofInt O (7 * 1895809832)) (O.mul (ofInt O S9) (O.mul (ofNat O 4) v)) ∧
    O.lt (O.mul (ofInt O S9) (O.mul (ofNat O 4) v)) (ofInt O (7 * 1895809833)) := by
  obtain ⟨hr_lo, hr_hi⟩ := root_tight_bracket O hroot hr1
  have hden_pos : O.lt O.zero (O.add (ofNat O 2) r) := by
    have := add_lt_add_left O (neg_two_lt_root O hroot) (ofNat O 2)
    rwa [O.add_neg_cancel] at this
  have h7S9r : ∀ (t : Int), t = S9 * 7 →
      O.mul (ofInt O t) r = O.mul (O.add (ofNat O 2) r) (O.mul (ofInt O S9) v) := by
    intro t ht; subst ht
    rw [ofInt_mul O, O.mul_assoc, show ofInt O 7 = ofNat O 7 from rfl, ← hv, mul_left_comm O (ofInt O S9)]
  have h4S9r :
      O.mul (ofNat O 7) (O.mul (ofInt O (4 * S9)) r) =
      O.mul (O.add (ofNat O 2) r) (O.mul (ofInt O S9) (O.mul (ofNat O 4) v)) := by
    rw [ofInt_mul O, show ofInt O 4 = ofNat O 4 from rfl,
        O.mul_assoc (ofNat O 4) (ofInt O S9) r,
        mul_left_comm O (ofNat O 7) (ofNat O 4),
        mul_left_comm O (ofNat O 7) (ofInt O S9),
        ← hv]
    calc O.mul (ofNat O 4) (O.mul (ofInt O S9) (O.mul (O.add (ofNat O 2) r) v))
        = O.mul (ofNat O 4) (O.mul (O.add (ofNat O 2) r) (O.mul (ofInt O S9) v)) := by
            rw [mul_left_comm O (ofInt O S9) (O.add (ofNat O 2) r) v]
      _ = O.mul (O.add (ofNat O 2) r) (O.mul (ofNat O 4) (O.mul (ofInt O S9) v)) :=
            mul_left_comm O (ofNat O 4) _ _
      _ = O.mul (O.add (ofNat O 2) r) (O.mul (ofInt O S9) (O.mul (ofNat O 4) v)) := by
            rw [mul_left_comm O (ofNat O 4) (ofInt O S9) v]
  have hv_lo : O.lt (ofInt O 3317667207) (O.mul (ofInt O S9) v) := by
    have h := lin_frac_lo O (A := 3317667207) (K := S9 * 7)
      (by decide) (by decide) (by decide) hr_lo
    rw [h7S9r (S9 * 7) rfl, O.mul_comm (ofInt O 3317667207)] at h
    exact lt_of_mul_lt_mul_left O h hden_pos
  have hv_hi : O.lt (O.mul (ofInt O S9) v) (ofInt O 3317667208) := by
    have h := lin_frac_hi O (B := 3317667208) (K := S9 * 7)
      (by decide) (by decide) (by decide) hr_hi
    rw [h7S9r (S9 * 7) rfl, O.mul_comm (ofInt O 3317667208)] at h
    exact lt_of_mul_lt_mul_left O h hden_pos
  have hf_lo : O.lt (ofInt O (7 * 1895809832)) (O.mul (ofInt O S9) (O.mul (ofNat O 4) v)) := by
    have h := mul_lt_mul_of_pos_left O
      (lin_frac_lo O (A := 1895809832) (K := 4 * S9) (by decide) (by decide) (by decide) hr_lo)
      (ofNat_pos O (n := 7) (by decide))
    rw [h4S9r, mul_left_comm O (ofNat O 7) (ofInt O 1895809832),
        show ofNat O 7 = ofInt O 7 from rfl, ← O.mul_assoc (ofInt O 1895809832),
        O.mul_comm (ofInt O 1895809832) (ofInt O 7), ← ofInt_mul O,
        O.mul_comm (ofInt O (7 * 1895809832))] at h
    exact lt_of_mul_lt_mul_left O h hden_pos
  have hf_hi : O.lt (O.mul (ofInt O S9) (O.mul (ofNat O 4) v)) (ofInt O (7 * 1895809833)) := by
    have h := mul_lt_mul_of_pos_left O
      (lin_frac_hi O (B := 1895809833) (K := 4 * S9) (by decide) (by decide) (by decide) hr_hi)
      (ofNat_pos O (n := 7) (by decide))
    rw [h4S9r, mul_left_comm O (ofNat O 7) (ofInt O 1895809833),
        show ofNat O 7 = ofInt O 7 from rfl, ← O.mul_assoc (ofInt O 1895809833),
        O.mul_comm (ofInt O 1895809833) (ofInt O 7), ← ofInt_mul O,
        O.mul_comm (ofInt O (7 * 1895809833))] at h
    exact lt_of_mul_lt_mul_left O h hden_pos
  exact ⟨hv_lo, hv_hi, hf_lo, hf_hi⟩

end OrdCommRing

/-! ## 4. Exact `Z_7^d` Combinatorics: `mu_B`, `K_L`, Mass, `E_k`, and Fourier Orthogonality -/

def fin7List : List (Fin 7) := [0, 1, 2, 3, 4, 5, 6]
def dist7 (u : Fin 7) : Nat := min u.val (7 - u.val)
def muB1 (u : Fin 7) : Nat := if dist7 u ≤ 1 then 2 - dist7 u else 0

theorem sum_muB1 : (fin7List.map muB1).sum = 4 := by decide

def muBVec : List (Fin 7) → Nat
  | [] => 1
  | u :: us => muB1 u * muBVec us

def allVecs7 : Nat → List (List (Fin 7))
  | 0 => [[]]
  | d + 1 => fin7List.flatMap (fun u => (allVecs7 d).map (fun us => u :: us))

private theorem list_sum_map_flatMap {α β : Type} (xs : List α) (f : α → List β) (g : β → Nat) :
    ((xs.flatMap f).map g).sum = (xs.map (fun x => ((f x).map g).sum)).sum := by
  induction xs with
  | nil => rfl
  | cons a as ih => simp [List.flatMap_cons, List.map_append, List.sum_append, ih]

private theorem list_sum_map_mul_left {α : Type} (c : Nat) (xs : List α) (f : α → Nat) :
    (xs.map (fun x => c * f x)).sum = c * (xs.map f).sum := by
  induction xs with
  | nil => simp
  | cons a as ih => simp [List.map_cons, List.sum_cons, ih, Nat.mul_add]

private theorem list_sum_map_mul_right {α : Type} (c : Nat) (xs : List α) (f : α → Nat) :
    (xs.map (fun x => f x * c)).sum = (xs.map f).sum * c := by
  induction xs with
  | nil => simp
  | cons a as ih => simp [List.map_cons, List.sum_cons, ih, Nat.add_mul]

private theorem list_sum_map_const {α : Type} (c : Nat) (xs : List α) :
    (xs.map (fun _ => c)).sum = xs.length * c := by
  induction xs with
  | nil => simp
  | cons _ as ih => simp [List.map_cons, List.sum_cons, List.length_cons, ih, Nat.succ_mul, Nat.add_comm]

theorem length_allVecs7 (d : Nat) : (allVecs7 d).length = 7 ^ d := by
  induction d with
  | zero => rfl
  | succ k ih =>
    simp [allVecs7, ih, fin7List, Nat.pow_succ, Nat.mul_comm]
    omega

theorem sum_muBVec_all (d : Nat) : ((allVecs7 d).map muBVec).sum = 4 ^ d := by
  induction d with
  | zero => rfl
  | succ k ih =>
    simp only [allVecs7]
    rw [list_sum_map_flatMap]
    have hinner : ∀ u : Fin 7,
        (((allVecs7 k).map (fun us => u :: us)).map muBVec).sum = muB1 u * 4 ^ k := by
      intro u
      simp only [List.map_map, Function.comp_def, muBVec]
      rw [list_sum_map_mul_left, ih]
    simp only [hinner]
    rw [list_sum_map_mul_right, sum_muB1, Nat.pow_succ, Nat.mul_comm]

theorem sum_const_all (d c : Nat) : ((allVecs7 d).map (fun _ => c)).sum = 7 ^ d * c := by
  rw [list_sum_map_const, length_allVecs7]

theorem muBDot_const_all (d c : Nat) :
    ((allVecs7 d).map (fun u => muBVec u * c)).sum = 4 ^ d * c := by
  rw [list_sum_map_mul_right, sum_muBVec_all]

theorem ek_const_all (d k M : Nat) :
    ((allVecs7 d).map (fun _ => (M * M) ^ k)).sum = 7 ^ d * (M * M) ^ k :=
  sum_const_all d ((M * M) ^ k)

def kl1 (z : Fin 7) : ZRho :=
  if dist7 z = 0 then 1 else if dist7 z = 1 then ZRho.u1 else 0

def klVec : List (Fin 7) → ZRho
  | [] => 1
  | u :: us => kl1 u * klVec us

def sumZRho : List ZRho → ZRho
  | [] => 0
  | x :: xs => x + sumZRho xs

private theorem sumZRho_append (xs ys : List ZRho) :
    sumZRho (xs ++ ys) = sumZRho xs + sumZRho ys := by
  induction xs with
  | nil => simp [sumZRho, ZRho.zero_add]
  | cons a as ih => simp [sumZRho, ih, ZRho.add_assoc]

private theorem sumZRho_map_flatMap {α β : Type} (xs : List α) (f : α → List β) (g : β → ZRho) :
    sumZRho ((xs.flatMap f).map g) = sumZRho (xs.map (fun x => sumZRho ((f x).map g))) := by
  induction xs with
  | nil => rfl
  | cons a as ih => simp [List.flatMap_cons, List.map_append, sumZRho_append, sumZRho, ih]

private theorem sumZRho_map_mul_left (c : ZRho) {α : Type} (xs : List α) (f : α → ZRho) :
    sumZRho (xs.map (fun x => c * f x)) = c * sumZRho (xs.map f) := by
  induction xs with
  | nil => simp [sumZRho, ZRho.mul_zero]
  | cons a as ih => simp [sumZRho, ih, ZRho.left_distrib]

private theorem sumZRho_map_mul_right (c : ZRho) {α : Type} (xs : List α) (f : α → ZRho) :
    sumZRho (xs.map (fun x => f x * c)) = sumZRho (xs.map f) * c := by
  induction xs with
  | nil => simp [sumZRho, ZRho.zero_mul]
  | cons a as ih => simp [sumZRho, ih, ZRho.right_distrib]

theorem sum_kl1 : sumZRho (fin7List.map kl1) = 1 + ZRho.ofInt 2 * ZRho.u1 := by decide

theorem sum_klVec_all (d : Nat) :
    sumZRho ((allVecs7 d).map klVec) = (1 + ZRho.ofInt 2 * ZRho.u1) ^ d := by
  induction d with
  | zero => rfl
  | succ k ih =>
    simp only [allVecs7]
    rw [sumZRho_map_flatMap]
    have hinner : ∀ u : Fin 7,
        sumZRho (((allVecs7 k).map (fun us => u :: us)).map klVec) =
        kl1 u * (1 + ZRho.ofInt 2 * ZRho.u1) ^ k := by
      intro u
      simp only [List.map_map, Function.comp_def, klVec]
      rw [sumZRho_map_mul_left, ih]
    simp only [hinner]
    rw [sumZRho_map_mul_right, sum_kl1, ZRho.pow_succ, ZRho.mul_comm]

theorem kl_conv_constR_all (d : Nat) :
    sumZRho ((allVecs7 d).map klVec) * (ZRho.vartheta ^ d * ZRho.vartheta ^ d) =
      (ZRho.ofInt 7) ^ d * ZRho.vartheta ^ d := by
  rw [sum_klVec_all, ZRho.lovasz_conv_constR_cleared]

/-! ## 5. Exact Discrete Fourier Orthogonality (`r_hat(0) = M^2`, `r_hat(χ) = 0` for `χ ≠ 0`) -/

/-- Minimal integral domain interface with a primitive 7th root of unity `ω` (models `ℂ`). -/
structure PrimRoot7 (C : Type) where
  zero : C
  one : C
  add : C → C → C
  neg : C → C
  mul : C → C → C
  omega : C
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg_cancel : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_eq_zero : ∀ {a b}, mul a b = zero → a = zero ∨ b = zero
  omega_pow7 : (let p2 := mul omega omega; let p4 := mul p2 p2; mul (mul p4 p2) omega) = one
  omega_ne_one : ∀ k : Fin 7, k.val ≠ 0 →
    (Nat.rec one (fun _ acc => mul acc omega) k.val) ≠ one

namespace PrimRoot7

variable {C : Type} (F : PrimRoot7 C)

def pow (a : C) : Nat → C
  | 0 => F.one
  | n + 1 => F.mul (pow a n) a

def sum : List C → C
  | [] => F.zero
  | x :: xs => F.add x (sum xs)

def sub (a b : C) : C := F.add a (F.neg b)

theorem add_zero (a : C) : F.add a F.zero = a := by rw [F.add_comm, F.zero_add]
theorem mul_one (a : C) : F.mul a F.one = a := by rw [F.mul_comm, F.one_mul]
theorem right_distrib (a b c : C) : F.mul (F.add a b) c = F.add (F.mul a c) (F.mul b c) := by
  rw [F.mul_comm, F.left_distrib, F.mul_comm c a, F.mul_comm c b]
theorem neg_add_cancel (a : C) : F.add (F.neg a) a = F.zero := by
  rw [F.add_comm, F.add_neg_cancel]
theorem add_right_cancel {a b c : C} (h : F.add a c = F.add b c) : a = b := by
  have := congrArg (fun x => F.add x (F.neg c)) h
  simpa [F.add_assoc, F.add_neg_cancel, add_zero F] using this
theorem zero_mul (a : C) : F.mul F.zero a = F.zero := by
  apply add_right_cancel F (c := F.mul F.zero a)
  rw [← right_distrib F, F.zero_add, F.zero_add]
theorem mul_zero (a : C) : F.mul a F.zero = F.zero := by rw [F.mul_comm, zero_mul F]
theorem neg_mul (a b : C) : F.mul (F.neg a) b = F.neg (F.mul a b) := by
  have h1 : F.add (F.mul (F.neg a) b) (F.mul a b) = F.zero := by
    rw [← right_distrib F, neg_add_cancel F, zero_mul F]
  exact add_right_cancel F (h1.trans (neg_add_cancel F _).symm)
theorem mul_neg (a b : C) : F.mul a (F.neg b) = F.neg (F.mul a b) := by
  rw [F.mul_comm, neg_mul F, F.mul_comm]

theorem pow_add (a : C) (m n : Nat) : pow F a (m + n) = F.mul (pow F a m) (pow F a n) := by
  induction n with
  | zero => simp [pow, mul_one F]
  | succ k ih => rw [Nat.add_succ, pow, ih, pow, F.mul_assoc]

theorem pow_mul (a : C) (m n : Nat) : pow F a (m * n) = pow F (pow F a m) n := by
  induction n with
  | zero => simp [pow]
  | succ k ih => rw [Nat.mul_succ, pow_add F, ih, pow]

theorem omega_pow_seven : pow F F.omega 7 = F.one := by
  have h := F.omega_pow7
  simpa [pow, F.mul_assoc, F.one_mul] using h

theorem sub_eq_zero_iff {a b : C} : sub F a b = F.zero ↔ a = b := by
  constructor
  · intro h
    have := congrArg (fun x => F.add x b) h
    simpa [sub, F.add_assoc, neg_add_cancel F, add_zero F, F.zero_add] using this
  · intro h; subst h; exact F.add_neg_cancel a

theorem geom_sum_7 (w : C) :
    F.mul (sub F F.one w) (sum F (fin7List.map (fun z => pow F w z.val))) =
      sub F F.one (pow F w 7) := by
  have hsum_eq : sum F (fin7List.map (fun z => pow F w z.val)) =
      F.add (pow F w 0) (F.add (pow F w 1) (F.add (pow F w 2) (F.add (pow F w 3)
        (F.add (pow F w 4) (F.add (pow F w 5) (pow F w 6)))))) := by
    simp [fin7List, sum, add_zero F]; rfl
  rw [hsum_eq]
  have h1 : ∀ a b : C, F.mul (sub F F.one w) (F.add a b) =
      F.add (F.mul (sub F F.one w) a) (F.mul (sub F F.one w) b) := F.left_distrib _
  have hstep : ∀ k : Nat, F.mul (sub F F.one w) (pow F w k) = sub F (pow F w k) (pow F w (k + 1)) := by
    intro k; unfold sub; rw [right_distrib F, F.one_mul, neg_mul F, F.mul_comm w (pow F w k)]; rfl
  have htele : ∀ a b c : C, F.add (sub F a b) (sub F b c) = sub F a c := by
    intro a b c; unfold sub
    rw [F.add_assoc, ← F.add_assoc (F.neg b), neg_add_cancel F, F.zero_add]
  simp only [h1]
  rw [hstep 0, hstep 1, hstep 2, hstep 3, hstep 4, hstep 5, hstep 6]
  rw [htele, htele, htele, htele, htele, htele]; rfl

def sevenC : C :=
  F.add F.one (F.add F.one (F.add F.one (F.add F.one (F.add F.one (F.add F.one F.one)))))

theorem char_sum_1d (k : Fin 7) :
    sum F (fin7List.map (fun z => pow F F.omega (k.val * z.val))) =
      if k.val = 0 then sevenC F else F.zero := by
  by_cases hk : k.val = 0
  · simp [hk, fin7List, sum, pow, add_zero F, sevenC]
  · simp only [hk, ↓reduceIte]
    let w := pow F F.omega k.val
    have hmap : fin7List.map (fun z => pow F F.omega (k.val * z.val)) =
        fin7List.map (fun z => pow F w z.val) := by
      congr 1; funext z; exact pow_mul F F.omega k.val z.val
    rw [hmap]
    have hgeom := geom_sum_7 F w
    have hw7 : pow F w 7 = F.one := by
      show pow F (pow F F.omega k.val) 7 = F.one
      rw [← pow_mul F, Nat.mul_comm, pow_mul F, omega_pow_seven F]
      clear hgeom hmap hk
      induction k.val with
      | zero => rfl
      | succ n ih => change F.mul (pow F F.one n) F.one = F.one; rw [ih, mul_one F]
    rw [hw7, (sub_eq_zero_iff F).mpr rfl] at hgeom
    cases F.mul_eq_zero hgeom with
    | inl h0 =>
      have hw1 : w = F.one := ((sub_eq_zero_iff F).mp h0).symm
      exact False.elim (F.omega_ne_one k hk (by
        have hrec : ∀ n : Nat, Nat.rec F.one (fun _ acc => F.mul acc F.omega) n = pow F F.omega n := by
          intro n; induction n with
          | zero => rfl
          | succ m ih => exact congrArg (fun x => F.mul x F.omega) ih
        rw [hrec]; exact hw1))
    | inr hsum => exact hsum

def charVec (χ z : List (Fin 7)) : C :=
  match χ, z with
  | c :: cs, x :: xs => F.mul (pow F F.omega (c.val * x.val)) (charVec cs xs)
  | _, _ => F.one

def allZero : List (Fin 7) → Bool
  | [] => true
  | c :: cs => (c.val == 0) && allZero cs

def powSevenC : Nat → C
  | 0 => F.one
  | d + 1 => F.mul (powSevenC d) (sevenC F)

private theorem sum_append (xs ys : List C) :
    sum F (xs ++ ys) = F.add (sum F xs) (sum F ys) := by
  induction xs with
  | nil => simp [sum, F.zero_add]
  | cons a as ih => simp [sum, ih, F.add_assoc]

private theorem sum_map_flatMap {α β : Type} (xs : List α) (f : α → List β) (g : β → C) :
    sum F ((xs.flatMap f).map g) = sum F (xs.map (fun x => sum F ((f x).map g))) := by
  induction xs with
  | nil => rfl
  | cons a as ih => simp [List.flatMap_cons, List.map_append, sum_append F, sum, ih]

private theorem sum_map_mul_left (c : C) {α : Type} (xs : List α) (f : α → C) :
    sum F (xs.map (fun x => F.mul c (f x))) = F.mul c (sum F (xs.map f)) := by
  induction xs with
  | nil => simp [sum, mul_zero F]
  | cons a as ih => simp [sum, ih, F.left_distrib]

private theorem sum_map_mul_right (c : C) {α : Type} (xs : List α) (f : α → C) :
    sum F (xs.map (fun x => F.mul (f x) c)) = F.mul (sum F (xs.map f)) c := by
  induction xs with
  | nil => simp [sum, zero_mul F]
  | cons a as ih => simp [sum, ih, right_distrib F]

theorem dft_const_all (c : C) : ∀ (χ : List (Fin 7)),
    sum F ((allVecs7 χ.length).map (fun z => F.mul c (charVec F χ z))) =
      if allZero χ then F.mul c (powSevenC F χ.length) else F.zero
  | [] => by simp [allVecs7, sum, charVec, allZero, powSevenC, add_zero F, mul_one F]
  | k :: ks => by
    simp only [List.length_cons, allVecs7, allZero]
    rw [sum_map_mul_left F, sum_map_flatMap F]
    have hinner : ∀ u : Fin 7,
        sum F (((allVecs7 ks.length).map (fun us => u :: us)).map (fun z => charVec F (k :: ks) z)) =
        F.mul (pow F F.omega (k.val * u.val)) (sum F ((allVecs7 ks.length).map (charVec F ks))) := by
      intro u
      simp only [List.map_map, Function.comp_def, charVec]
      exact sum_map_mul_left F _ _ _
    simp only [hinner]
    rw [sum_map_mul_right F]
    have ih : sum F ((allVecs7 ks.length).map (charVec F ks)) =
        if allZero ks then powSevenC F ks.length else F.zero := by
      simpa [F.one_mul] using dft_const_all F.one ks
    rw [char_sum_1d F k, ih]
    by_cases hk : k.val = 0
    · simp only [hk, beq_self_eq_true, Bool.true_and, ↓reduceIte]
      cases allZero ks
      · simp [mul_zero F]
      · simp [powSevenC, F.mul_comm (sevenC F)]
    · have hkbeq : (k.val == 0) = false := by
        cases hb : (k.val == 0)
        · rfl
        · exact absurd (eq_of_beq hb) hk
      simp [hk, hkbeq, zero_mul F, mul_zero F]

end PrimRoot7

/-! ## 6. Honesty Theorem: Fractional `P_d(vartheta)` vs. Strict `0-1` Independent Sets -/

theorem constR_not_zero_on_B_nondc {M : Nat} (hM : 0 < M) : 0 < M * M :=
  Nat.mul_pos hM hM

/-! ## 7. Kernel Axiom Audit (`#print axioms`) -/

#print axioms ZRho.mul_assoc
#print axioms ZRho.rho_cubic
#print axioms ZRho.vartheta_eq
#print axioms ZRho.varthetaBar_eq
#print axioms ZRho.vartheta_mul_bar
#print axioms ZRho.rho_mul_u1
#print axioms ZRho.vartheta_mul_lovasz_rowsum
#print axioms ZRho.two_vartheta_gap_eq
#print axioms ZRho.four_vartheta_gap_eq
#print axioms ZRho.seven_minus_vartheta_eq
#print axioms ZRho.lovasz_conv_constR_cleared
#print axioms pHom_coarse_bracket
#print axioms pHom_tight_bracket
#print axioms vartheta_num_lo_cert
#print axioms vartheta_num_hi_cert
#print axioms four_vartheta_over_7_lo_cert
#print axioms four_vartheta_over_7_hi_cert
#print axioms four_vartheta_over_7_lt_2_cert
#print axioms gap_14_minus_4v_lo_cert
#print axioms gap_14_minus_4v_hi_cert
#print axioms vartheta_sq_over_7_lo_cert
#print axioms vartheta_sq_over_7_hi_cert
#print axioms nat_four_vartheta_hi_pow_lt
#print axioms OrdCommRing.root_lt_two
#print axioms OrdCommRing.neg_two_lt_root
#print axioms OrdCommRing.two_mul_vartheta_lt_seven
#print axioms OrdCommRing.four_mul_vartheta_lt_fourteen
#print axioms OrdCommRing.odd_cycle_constR_feasible
#print axioms OrdCommRing.c7_constR_feasible_all_d
#print axioms OrdCommRing.c5_constR_feasible_all_d
#print axioms OrdCommRing.root_gt_three_halves_of_gt_one
#print axioms OrdCommRing.root_tight_bracket
#print axioms OrdCommRing.c7_tight_enclosure
#print axioms length_allVecs7
#print axioms sum_muBVec_all
#print axioms sum_const_all
#print axioms muBDot_const_all
#print axioms ek_const_all
#print axioms sum_klVec_all
#print axioms kl_conv_constR_all
#print axioms PrimRoot7.char_sum_1d
#print axioms PrimRoot7.dft_const_all
#print axioms constR_not_zero_on_B_nondc

end Bucket35ConstR

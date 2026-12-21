/-!
# Degree-3 Irrationality of `vartheta(C_7)^d` in `Z[rho]`

Pure `Init`-only Lean 4.32.2 formalization (zero Mathlib, zero `sorry`, zero `admit`,
zero `native_decide`, zero custom axioms).

Let `rho` be any root of the monic cubic polynomial
  `p(x) = x^3 - x^2 - 2*x + 1`
(in particular, `rho = 2 * cos(pi / 7)`).

We define the cubic integer ring `ZRho := Z[rho] / (rho^3 - rho^2 - 2*rho + 1)` with
`Z`-basis `(1, rho, rho^2)` and prove:

1. **Commutative ring axioms** for `ZRho`.
2. **Exact Lovasz theta identities** in `ZRho`:
   - `vartheta    := (-1, 6, -2)` satisfies `(2 + rho) * vartheta = 7 * rho`,
     matching `vartheta(C_7) = 7 * cos(pi/7) / (1 + cos(pi/7))`.
   - `varthetaBar := (5, 2, -2)` satisfies `rho * varthetaBar = rho + 2`,
     matching `vartheta(Cbar_7) = 1 + sec(pi/7)`.
   - `vartheta * varthetaBar = 7` (exact complement duality).
3. **Irreducibility of `p(x) = x^3 - x^2 - 2*x + 1`:**
   - Mod 2 (`x^3 + x^2 + 1`): no roots in `F_2` and no factorization
     `(x + a)(x^2 + b*x + c)` over `F_2`.
   - Over `Z` and `Q`: no integer root and no rational root
     `p^3 - p^2*q - 2*p*q^2 + q^3 = 0` for `q ≠ 0`.
4. **Multiplicative Galois norm** `norm : ZRho → Int` (determinant of left
   multiplication on `(1, rho, rho^2)`):
   - `norm (x * y) = norm x * norm y` (via `3×3` matrix `det_mul`).
   - `x * adjElem x = ofInt (norm x)`.
   - `norm x = 0 ↔ x = 0` (mod-2 anisotropy of `Z[rho]/(2) ≅ F_8` + descent).
   - `norm vartheta = -49`, `norm varthetaBar = -7`, `norm (vartheta ^ d) = (-49) ^ d`.
   - Independent Galois-norm `v_7` proof that `vartheta ^ d ≠ ofInt m` whenever `3 ∤ d`.
5. **General all-`d ≥ 1` irrationality (both in `ZRho` and in any char-0 ring `R`):**
   - Exact 2-adic lifting-the-exponent (LTE) proof showing:
     * For every odd `d`, `(vartheta ^ d).b % 4 = 2`, hence `.b ≠ 0`.
     * For every even `d = 2^(e+1) * (2*k + 1)`, `vartheta ^ d = 1 + 2^(e+2) * v`
       with `v.c % 2 = 1`, hence `.c ≠ 0`.
   - Therefore, for ALL `d ≥ 1` and ALL `p, q : Int` with `q ≠ 0`:
     `ofInt q * vartheta ^ d ≠ ofInt p` (so `vartheta(C_7)^d ∉ Q`, not merely `∉ Z`).
   - Via `x * adjElem x = ofInt (norm x)` and `norm_eq_zero_iff`, the evaluation
     homomorphism `eval r : ZRho → R` into any characteristic-0 commutative ring `R`
     with `r^3 - r^2 - 2*r + 1 = 0` is **injective**.
   - Hence `eval r (vartheta ^ d) ≠ intCast m` (and `∉ Q`) for ALL `d ≥ 1`.
   - Disqualification corollary for `P3-W23`'s literal Boolean premise `|I| = vartheta^d`:
     for every `d ≥ 1` and every `M : Nat`, `intCast (M : Int) ≠ eval r (vartheta ^ d)`.
6. **Explicit verified checks for `d = 1..7`:** exact coordinates, exact norms `(-49)^d`,
   and explicit non-integrality / non-rationality theorems.
-/

namespace VarthetaIrrational

/-! ## 1. The cubic integer ring `Z[rho] / (rho^3 - rho^2 - 2*rho + 1)` -/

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

def scale (k : Int) (x : ZRho) : ZRho :=
  ⟨k * x.a, k * x.b, k * x.c⟩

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

theorem ofInt_zero : ofInt 0 = 0 := rfl
theorem ofInt_one : ofInt 1 = 1 := rfl

theorem ofInt_add (m n : Int) : ofInt (m + n) = ofInt m + ofInt n := by
  ext <;> simp [ofInt, add_def]

theorem ofInt_mul (m n : Int) : ofInt (m * n) = ofInt m * ofInt n := by
  ext <;> simp [ofInt, mul_def, mul]

theorem ofInt_inj {m n : Int} (h : ofInt m = ofInt n) : m = n :=
  congrArg ZRho.a h

theorem rho_minPoly : rho ^ 3 - rho ^ 2 - ofInt 2 * rho + 1 = 0 := by
  decide

theorem add_comm (x y : ZRho) : x + y = y + x := by
  ext <;> simp only [add_def] <;> omega

theorem add_assoc (x y z : ZRho) : x + y + z = x + (y + z) := by
  ext <;> simp only [add_def] <;> omega

theorem zero_add (x : ZRho) : 0 + x = x := by
  ext <;> simp [zero_def, add_def]

theorem add_zero (x : ZRho) : x + 0 = x := by
  ext <;> simp [zero_def, add_def]

theorem add_neg (x : ZRho) : x + (-x) = 0 := by
  ext <;> simp only [zero_def, add_def, neg_def] <;> omega

theorem sub_eq_add_neg (x y : ZRho) : x - y = x + (-y) := by
  ext <;> simp only [sub_def, add_def, neg_def] <;> omega

theorem sub_self (x : ZRho) : x - x = 0 := by
  ext <;> simp [sub_def, zero_def]

theorem one_mul (x : ZRho) : 1 * x = x := by
  ext <;> simp [one_def, mul_def, mul]

theorem mul_one (x : ZRho) : x * 1 = x := by
  ext <;> simp [one_def, mul_def, mul]

theorem zero_mul (x : ZRho) : 0 * x = 0 := by
  ext <;> simp [zero_def, mul_def, mul]

theorem mul_zero (x : ZRho) : x * 0 = 0 := by
  ext <;> simp [zero_def, mul_def, mul]

theorem mul_comm (x y : ZRho) : x * y = y * x := by
  ext <;> simp only [mul_def, mul] <;> grind

theorem mul_add (x y z : ZRho) : x * (y + z) = x * y + x * z := by
  ext <;> simp only [mul_def, mul, add_def] <;> grind

theorem add_mul (x y z : ZRho) : (x + y) * z = x * z + y * z := by
  rw [mul_comm, mul_add, mul_comm z x, mul_comm z y]

theorem scale_eq_ofInt_mul (k : Int) (x : ZRho) : scale k x = ofInt k * x := by
  ext <;> simp [scale, ofInt, mul_def, mul]

theorem scale_mul_right (k : Int) (x y : ZRho) : x * scale k y = scale k (x * y) := by
  ext <;> simp only [mul_def, mul, scale] <;> grind

theorem scale_mul_left (k : Int) (x y : ZRho) : scale k x * y = scale k (x * y) := by
  rw [mul_comm, scale_mul_right, mul_comm]

theorem scale_scale (j k : Int) (x : ZRho) : scale j (scale k x) = scale (j * k) x := by
  ext <;> simp [scale, Int.mul_assoc]

theorem scale_add (k : Int) (x y : ZRho) : scale k (x + y) = scale k x + scale k y := by
  ext <;> simp [scale, add_def, Int.mul_add]

theorem mul_assoc (x y z : ZRho) : (x * y) * z = x * (y * z) := by
  have basis : ∀ u : ZRho, u = scale u.a ⟨1,0,0⟩ + scale u.b ⟨0,1,0⟩ + scale u.c ⟨0,0,1⟩ := by
    intro u; ext <;> simp [scale, add_def]
  have e : ∀ (p q r : ZRho),
      ((p.a = 1 ∧ p.b = 0 ∧ p.c = 0) ∨ (p.a = 0 ∧ p.b = 1 ∧ p.c = 0) ∨ (p.a = 0 ∧ p.b = 0 ∧ p.c = 1)) →
      ((q.a = 1 ∧ q.b = 0 ∧ q.c = 0) ∨ (q.a = 0 ∧ q.b = 1 ∧ q.c = 0) ∨ (q.a = 0 ∧ q.b = 0 ∧ q.c = 1)) →
      ((r.a = 1 ∧ r.b = 0 ∧ r.c = 0) ∨ (r.a = 0 ∧ r.b = 1 ∧ r.c = 0) ∨ (r.a = 0 ∧ r.b = 0 ∧ r.c = 1)) →
      (p * q) * r = p * (q * r) := by
    intro p q r hp hq hr
    cases p; cases q; cases r
    rcases hp with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;>
    rcases hq with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;>
    rcases hr with ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ | ⟨rfl, rfl, rfl⟩ <;>
    decide
  have h1 : ∀ (q r : ZRho),
      ((q.a = 1 ∧ q.b = 0 ∧ q.c = 0) ∨ (q.a = 0 ∧ q.b = 1 ∧ q.c = 0) ∨ (q.a = 0 ∧ q.b = 0 ∧ q.c = 1)) →
      ((r.a = 1 ∧ r.b = 0 ∧ r.c = 0) ∨ (r.a = 0 ∧ r.b = 1 ∧ r.c = 0) ∨ (r.a = 0 ∧ r.b = 0 ∧ r.c = 1)) →
      (x * q) * r = x * (q * r) := by
    intro q r hq hr
    conv => lhs; rw [basis x]
    conv => rhs; rw [basis x]
    simp only [add_mul, scale_mul_left,
      e ⟨1,0,0⟩ q r (Or.inl ⟨rfl, rfl, rfl⟩) hq hr,
      e ⟨0,1,0⟩ q r (Or.inr (Or.inl ⟨rfl, rfl, rfl⟩)) hq hr,
      e ⟨0,0,1⟩ q r (Or.inr (Or.inr ⟨rfl, rfl, rfl⟩)) hq hr]
  have h2 : ∀ (r : ZRho),
      ((r.a = 1 ∧ r.b = 0 ∧ r.c = 0) ∨ (r.a = 0 ∧ r.b = 1 ∧ r.c = 0) ∨ (r.a = 0 ∧ r.b = 0 ∧ r.c = 1)) →
      (x * y) * r = x * (y * r) := by
    intro r hr
    conv => lhs; rw [basis y]
    conv => rhs; rw [basis y]
    simp only [mul_add, add_mul, scale_mul_right, scale_mul_left,
      h1 ⟨1,0,0⟩ r (Or.inl ⟨rfl, rfl, rfl⟩) hr,
      h1 ⟨0,1,0⟩ r (Or.inr (Or.inl ⟨rfl, rfl, rfl⟩)) hr,
      h1 ⟨0,0,1⟩ r (Or.inr (Or.inr ⟨rfl, rfl, rfl⟩)) hr]
  conv => lhs; rw [basis z]
  conv => rhs; rw [basis z]
  simp only [mul_add, scale_mul_right,
    h2 ⟨1,0,0⟩ (Or.inl ⟨rfl, rfl, rfl⟩),
    h2 ⟨0,1,0⟩ (Or.inr (Or.inl ⟨rfl, rfl, rfl⟩)),
    h2 ⟨0,0,1⟩ (Or.inr (Or.inr ⟨rfl, rfl, rfl⟩))]

theorem pow_add (x : ZRho) (m n : Nat) : x ^ (m + n) = x ^ m * x ^ n := by
  induction n with
  | zero => simp [pow_zero, mul_one]
  | succ n ih =>
    rw [show m + (n + 1) = (m + n) + 1 by omega, pow_succ, ih, pow_succ, mul_assoc]

theorem pow_mul (x : ZRho) (m n : Nat) : x ^ (m * n) = (x ^ m) ^ n := by
  induction n with
  | zero => simp [pow_zero]
  | succ n ih =>
    rw [Nat.mul_succ, pow_add, ih, pow_succ]

theorem pow_two (x : ZRho) : x ^ 2 = x * x := by
  simp [pow_succ, pow_zero, one_mul]

/-! ## 2. Exact `vartheta(C_7)` and `vartheta(Cbar_7)` in `Z[rho]` -/

/-- `vartheta(C_7) = -1 + 6*rho - 2*rho^2` in `Z[rho]` (with `rho = 2*cos(pi/7)`). -/
def vartheta : ZRho := ⟨-1, 6, -2⟩

/-- `vartheta(Cbar_7) = 5 + 2*rho - 2*rho^2` in `Z[rho]`. -/
def varthetaBar : ZRho := ⟨5, 2, -2⟩

theorem vartheta_eq_fraction : (ofInt 2 + rho) * vartheta = ofInt 7 * rho := by
  decide

theorem varthetaBar_eq_fraction : rho * varthetaBar = rho + ofInt 2 := by
  decide

theorem complement_duality : vartheta * varthetaBar = ofInt 7 := by
  decide

theorem vartheta_sq : vartheta ^ 2 = ⟨21, -56, 28⟩ := by
  decide

theorem vartheta_sq_lift : vartheta ^ 2 = 1 + scale 4 ⟨5, -14, 7⟩ := by
  decide

/-! ## 3. Irreducibility of `x^3 - x^2 - 2*x + 1` over `F_2`, `Z`, and `Q` -/

/-- `p(x) = x^3 - x^2 - 2*x + 1` reduced mod 2 is `x^3 + x^2 + 1`. -/
def minPoly (x : Int) : Int :=
  x * x * x - x * x - 2 * x + 1

/-- Homogenized minimal polynomial `p(p/q)*q^3 = p^3 - p^2*q - 2*p*q^2 + q^3`. -/
def minPolyHom (p q : Int) : Int :=
  p * p * p - p * p * q - 2 * p * q * q + q * q * q

private theorem int_mul_emod_2 (a b : Int) : (a * b) % 2 = ((a % 2) * (b % 2)) % 2 :=
  Int.mul_emod a b 2

/-- Over `F_2`, `x^3 + x^2 + 1` has no root (0 and 1 both evaluate to 1 mod 2). -/
theorem minPoly_no_root_mod2 (x : Int) : minPoly x % 2 = 1 := by
  have hx : x % 2 = 0 ∨ x % 2 = 1 := by omega
  have h2 : (x * x) % 2 = x % 2 := by
    rw [int_mul_emod_2]; rcases hx with h | h <;> simp [h]
  have h3 : (x * x * x) % 2 = x % 2 := by
    rw [int_mul_emod_2, h2]; rcases hx with h | h <;> simp [h]
  simp only [minPoly]
  omega

/-- Exhaustive check: `x^3 + x^2 + 1` has no factorization `(x + a)(x^2 + b*x + c)` over `F_2`. -/
theorem minPoly_irreducible_mod2 :
    ∀ a b c : Bool,
      let f0 := a && c
      let f1 := xor (a && b) c
      let f2 := xor a b
      !(f0 == true && f1 == false && f2 == true) := by
  decide

/-- No rational number `p/q` (`q ≠ 0`) is a root of `x^3 - x^2 - 2*x + 1`. -/
theorem minPoly_no_rat_root_aux (n : Nat) :
    ∀ p q : Int, p.natAbs + q.natAbs ≤ n → (p ≠ 0 ∨ q ≠ 0) → minPolyHom p q ≠ 0 := by
  induction n with
  | zero =>
    intro p q hle hne
    omega
  | succ n ih =>
    intro p q hle hne hzero
    have hcases : (p % 2 = 0 ∧ q % 2 = 0) ∨ (minPolyHom p q % 2 = 1) := by
      have hp : p % 2 = 0 ∨ p % 2 = 1 := by omega
      have hq : q % 2 = 0 ∨ q % 2 = 1 := by omega
      have hp2 : (p * p) % 2 = p % 2 := by
        rw [int_mul_emod_2]; rcases hp with h | h <;> simp [h]
      have hp3 : (p * p * p) % 2 = p % 2 := by
        rw [int_mul_emod_2, hp2]; rcases hp with h | h <;> simp [h]
      have hq2 : (q * q) % 2 = q % 2 := by
        rw [int_mul_emod_2]; rcases hq with h | h <;> simp [h]
      have hq3 : (q * q * q) % 2 = q % 2 := by
        rw [int_mul_emod_2, hq2]; rcases hq with h | h <;> simp [h]
      have hp2q : (p * p * q) % 2 = ((p % 2) * (q % 2)) % 2 := by
        rw [int_mul_emod_2, hp2]
      have h2pqq : (2 * p * q * q) % 2 = 0 := by
        rw [show 2 * p * q * q = 2 * (p * q * q) by grind]; omega
      rcases hp with hp | hp <;> rcases hq with hq | hq
      · exact Or.inl ⟨hp, hq⟩
      · right; simp only [minPolyHom]; rw [hp] at hp3; rw [hp, hq] at hp2q; rw [hq] at hq3; omega
      · right; simp only [minPolyHom]; rw [hp] at hp3; rw [hp, hq] at hp2q; rw [hq] at hq3; omega
      · right; simp only [minPolyHom]; rw [hp] at hp3; rw [hp, hq] at hp2q; rw [hq] at hq3; omega
    rcases hcases with ⟨hp, hq⟩ | hodd
    · let p' : Int := p / 2
      let q' : Int := q / 2
      have hp_eq : p = 2 * p' := by omega
      have hq_eq : q = 2 * q' := by omega
      have hscale : minPolyHom p q = 8 * minPolyHom p' q' := by
        rw [hp_eq, hq_eq]
        grind [minPolyHom]
      have hz' : minPolyHom p' q' = 0 := by omega
      have hne' : p' ≠ 0 ∨ q' ≠ 0 := by omega
      have hle' : p'.natAbs + q'.natAbs ≤ n := by omega
      exact ih p' q' hle' hne' hz'
    · omega

theorem minPoly_no_rat_root (p q : Int) (hq : q ≠ 0) : minPolyHom p q ≠ 0 :=
  minPoly_no_rat_root_aux (p.natAbs + q.natAbs) p q (Nat.le_refl _) (Or.inr hq)

theorem minPoly_no_int_root (r : Int) : minPoly r ≠ 0 := by
  have h := minPoly_no_rat_root r 1 (by decide)
  have heq : minPoly r = minPolyHom r 1 := by
    simp [minPoly, minPolyHom]
  rw [heq]
  exact h

/-! ## 4. Exact 3×3 matrices, multiplicative Galois norm, and anisotropy -/

structure Mat3 where
  m00 : Int
  m01 : Int
  m02 : Int
  m10 : Int
  m11 : Int
  m12 : Int
  m20 : Int
  m21 : Int
  m22 : Int
  deriving DecidableEq, Repr

namespace Mat3

def mul (A B : Mat3) : Mat3 :=
  ⟨A.m00 * B.m00 + A.m01 * B.m10 + A.m02 * B.m20,
   A.m00 * B.m01 + A.m01 * B.m11 + A.m02 * B.m21,
   A.m00 * B.m02 + A.m01 * B.m12 + A.m02 * B.m22,
   A.m10 * B.m00 + A.m11 * B.m10 + A.m12 * B.m20,
   A.m10 * B.m01 + A.m11 * B.m11 + A.m12 * B.m21,
   A.m10 * B.m02 + A.m11 * B.m12 + A.m12 * B.m22,
   A.m20 * B.m00 + A.m21 * B.m10 + A.m22 * B.m20,
   A.m20 * B.m01 + A.m21 * B.m11 + A.m22 * B.m21,
   A.m20 * B.m02 + A.m21 * B.m12 + A.m22 * B.m22⟩

/-- 3×3 determinant as alternating trilinear form of columns `(c0, c1, c2)`. -/
def detCols (a0 a1 a2 b0 b1 b2 c0 c1 c2 : Int) : Int :=
  a0 * (b1 * c2 - b2 * c1) - b0 * (a1 * c2 - a2 * c1) + c0 * (a1 * b2 - a2 * b1)

def det (A : Mat3) : Int :=
  detCols A.m00 A.m10 A.m20 A.m01 A.m11 A.m21 A.m02 A.m12 A.m22

theorem detCols_add_0 (a0 a1 a2 a0' a1' a2' b0 b1 b2 c0 c1 c2 : Int) :
    detCols (a0 + a0') (a1 + a1') (a2 + a2') b0 b1 b2 c0 c1 c2 =
    detCols a0 a1 a2 b0 b1 b2 c0 c1 c2 + detCols a0' a1' a2' b0 b1 b2 c0 c1 c2 := by
  grind [detCols]

theorem detCols_add_1 (a0 a1 a2 b0 b1 b2 b0' b1' b2' c0 c1 c2 : Int) :
    detCols a0 a1 a2 (b0 + b0') (b1 + b1') (b2 + b2') c0 c1 c2 =
    detCols a0 a1 a2 b0 b1 b2 c0 c1 c2 + detCols a0 a1 a2 b0' b1' b2' c0 c1 c2 := by
  grind [detCols]

theorem detCols_add_2 (a0 a1 a2 b0 b1 b2 c0 c1 c2 c0' c1' c2' : Int) :
    detCols a0 a1 a2 b0 b1 b2 (c0 + c0') (c1 + c1') (c2 + c2') =
    detCols a0 a1 a2 b0 b1 b2 c0 c1 c2 + detCols a0 a1 a2 b0 b1 b2 c0' c1' c2' := by
  grind [detCols]

theorem detCols_scale_0 (k a0 a1 a2 b0 b1 b2 c0 c1 c2 : Int) :
    detCols (k * a0) (k * a1) (k * a2) b0 b1 b2 c0 c1 c2 =
    k * detCols a0 a1 a2 b0 b1 b2 c0 c1 c2 := by
  grind [detCols]

theorem detCols_scale_1 (k a0 a1 a2 b0 b1 b2 c0 c1 c2 : Int) :
    detCols a0 a1 a2 (k * b0) (k * b1) (k * b2) c0 c1 c2 =
    k * detCols a0 a1 a2 b0 b1 b2 c0 c1 c2 := by
  grind [detCols]

theorem detCols_scale_2 (k a0 a1 a2 b0 b1 b2 c0 c1 c2 : Int) :
    detCols a0 a1 a2 b0 b1 b2 (k * c0) (k * c1) (k * c2) =
    k * detCols a0 a1 a2 b0 b1 b2 c0 c1 c2 := by
  grind [detCols]

/-- `det (A * B) = det A * det B` via trilinearity and alternating property. -/
theorem det_mul (A B : Mat3) : det (mul A B) = det A * det B := by
  let col (i : Nat) : Int × Int × Int :=
    match i with
    | 0 => (A.m00, A.m10, A.m20)
    | 1 => (A.m01, A.m11, A.m21)
    | _ => (A.m02, A.m12, A.m22)
  let sgn (i j k : Nat) : Int :=
    match i, j, k with
    | 0, 1, 2 => 1 | 1, 2, 0 => 1 | 2, 0, 1 => 1
    | 0, 2, 1 => -1 | 2, 1, 0 => -1 | 1, 0, 2 => -1
    | _, _, _ => 0
  have hbasis : ∀ i j k : Nat, i < 3 → j < 3 → k < 3 →
      detCols (col i).1 (col i).2.1 (col i).2.2
              (col j).1 (col j).2.1 (col j).2.2
              (col k).1 (col k).2.1 (col k).2.2 = sgn i j k * det A := by
    intro i j k hi hj hk
    have ci : i = 0 ∨ i = 1 ∨ i = 2 := by omega
    have cj : j = 0 ∨ j = 1 ∨ j = 2 := by omega
    have ck : k = 0 ∨ k = 1 ∨ k = 2 := by omega
    rcases ci with rfl | rfl | rfl <;>
    rcases cj with rfl | rfl | rfl <;>
    rcases ck with rfl | rfl | rfl <;>
    simp only [col, sgn, det, detCols] <;> grind
  have d000 := hbasis 0 0 0 (by decide) (by decide) (by decide)
  have d001 := hbasis 0 0 1 (by decide) (by decide) (by decide)
  have d002 := hbasis 0 0 2 (by decide) (by decide) (by decide)
  have d010 := hbasis 0 1 0 (by decide) (by decide) (by decide)
  have d011 := hbasis 0 1 1 (by decide) (by decide) (by decide)
  have d012 := hbasis 0 1 2 (by decide) (by decide) (by decide)
  have d020 := hbasis 0 2 0 (by decide) (by decide) (by decide)
  have d021 := hbasis 0 2 1 (by decide) (by decide) (by decide)
  have d022 := hbasis 0 2 2 (by decide) (by decide) (by decide)
  have d100 := hbasis 1 0 0 (by decide) (by decide) (by decide)
  have d101 := hbasis 1 0 1 (by decide) (by decide) (by decide)
  have d102 := hbasis 1 0 2 (by decide) (by decide) (by decide)
  have d110 := hbasis 1 1 0 (by decide) (by decide) (by decide)
  have d111 := hbasis 1 1 1 (by decide) (by decide) (by decide)
  have d112 := hbasis 1 1 2 (by decide) (by decide) (by decide)
  have d120 := hbasis 1 2 0 (by decide) (by decide) (by decide)
  have d121 := hbasis 1 2 1 (by decide) (by decide) (by decide)
  have d122 := hbasis 1 2 2 (by decide) (by decide) (by decide)
  have d200 := hbasis 2 0 0 (by decide) (by decide) (by decide)
  have d201 := hbasis 2 0 1 (by decide) (by decide) (by decide)
  have d202 := hbasis 2 0 2 (by decide) (by decide) (by decide)
  have d210 := hbasis 2 1 0 (by decide) (by decide) (by decide)
  have d211 := hbasis 2 1 1 (by decide) (by decide) (by decide)
  have d212 := hbasis 2 1 2 (by decide) (by decide) (by decide)
  have d220 := hbasis 2 2 0 (by decide) (by decide) (by decide)
  have d221 := hbasis 2 2 1 (by decide) (by decide) (by decide)
  have d222 := hbasis 2 2 2 (by decide) (by decide) (by decide)
  simp only [col, sgn, Int.one_mul, Int.zero_mul, Int.neg_one_mul] at d000 d001 d002 d010 d011 d012 d020 d021 d022 d100 d101 d102 d110 d111 d112 d120 d121 d122 d200 d201 d202 d210 d211 d212 d220 d221 d222
  have expand : ∀ (a0 a1 a2 b0 b1 b2 c0 c1 c2 : Int),
      detCols (a0 * A.m00 + a1 * A.m01 + a2 * A.m02)
              (a0 * A.m10 + a1 * A.m11 + a2 * A.m12)
              (a0 * A.m20 + a1 * A.m21 + a2 * A.m22)
              (b0 * A.m00 + b1 * A.m01 + b2 * A.m02)
              (b0 * A.m10 + b1 * A.m11 + b2 * A.m12)
              (b0 * A.m20 + b1 * A.m21 + b2 * A.m22)
              (c0 * A.m00 + c1 * A.m01 + c2 * A.m02)
              (c0 * A.m10 + c1 * A.m11 + c2 * A.m12)
              (c0 * A.m20 + c1 * A.m21 + c2 * A.m22) =
      det A * detCols a0 a1 a2 b0 b1 b2 c0 c1 c2 := by
    intro a0 a1 a2 b0 b1 b2 c0 c1 c2
    simp only [detCols_add_0, detCols_add_1, detCols_add_2,
               detCols_scale_0, detCols_scale_1, detCols_scale_2]
    rw [d000, d001, d002, d010, d011, d012, d020, d021, d022,
        d100, d101, d102, d110, d111, d112, d120, d121, d122,
        d200, d201, d202, d210, d211, d212, d220, d221, d222]
    grind [detCols]
  have step := expand B.m00 B.m10 B.m20 B.m01 B.m11 B.m21 B.m02 B.m12 B.m22
  simpa only [det, mul, Int.mul_comm A.m00, Int.mul_comm A.m01, Int.mul_comm A.m02,
              Int.mul_comm A.m10, Int.mul_comm A.m11, Int.mul_comm A.m12,
              Int.mul_comm A.m20, Int.mul_comm A.m21, Int.mul_comm A.m22] using step

end Mat3

/-- Left-multiplication matrix of `x ∈ Z[rho]` on the basis `(1, rho, rho^2)`. -/
def leftMat (x : ZRho) : Mat3 :=
  let c0 := mul x ⟨1, 0, 0⟩
  let c1 := mul x ⟨0, 1, 0⟩
  let c2 := mul x ⟨0, 0, 1⟩
  ⟨c0.a, c1.a, c2.a,
   c0.b, c1.b, c2.b,
   c0.c, c1.c, c2.c⟩

theorem leftMat_mul (x y : ZRho) : leftMat (x * y) = Mat3.mul (leftMat x) (leftMat y) := by
  have col_eq : ∀ b : ZRho,
      (x * y) * b = scale (y * b).a (x * ⟨1, 0, 0⟩) +
                    scale (y * b).b (x * ⟨0, 1, 0⟩) +
                    scale (y * b).c (x * ⟨0, 0, 1⟩) := by
    intro b
    rw [mul_assoc]
    have hyb : y * b = scale (y * b).a ⟨1, 0, 0⟩ +
                       scale (y * b).b ⟨0, 1, 0⟩ +
                       scale (y * b).c ⟨0, 0, 1⟩ := by
      ext <;> simp [scale, add_def]
    conv => lhs; rw [hyb]
    simp only [mul_add, scale_mul_right]
  have h0 := col_eq ⟨1, 0, 0⟩
  have h1 := col_eq ⟨0, 1, 0⟩
  have h2 := col_eq ⟨0, 0, 1⟩
  simp only [leftMat, Mat3.mul, ← mul_def]
  have eq0a := congrArg ZRho.a h0; have eq0b := congrArg ZRho.b h0; have eq0c := congrArg ZRho.c h0
  have eq1a := congrArg ZRho.a h1; have eq1b := congrArg ZRho.b h1; have eq1c := congrArg ZRho.c h1
  have eq2a := congrArg ZRho.a h2; have eq2b := congrArg ZRho.b h2; have eq2c := congrArg ZRho.c h2
  simp only [add_def, scale] at eq0a eq0b eq0c eq1a eq1b eq1c eq2a eq2b eq2c
  rw [eq0a, eq0b, eq0c, eq1a, eq1b, eq1c, eq2a, eq2b, eq2c]
  grind

/-- Galois norm `N_{Q(rho)/Q}(x) := det(leftMat x)`. -/
def norm (x : ZRho) : Int :=
  Mat3.det (leftMat x)

theorem norm_eq_poly (x : ZRho) :
    norm x =
      x.a * x.a * x.a + x.a * x.a * x.b + 5 * x.a * x.a * x.c
      - 2 * x.a * x.b * x.b + x.a * x.b * x.c + 6 * x.a * x.c * x.c
      - x.b * x.b * x.b - x.b * x.b * x.c + 2 * x.b * x.c * x.c
      + x.c * x.c * x.c := by
  cases x
  simp only [norm, leftMat, mul, Mat3.det, Mat3.detCols]
  grind

theorem norm_mul (x y : ZRho) : norm (x * y) = norm x * norm y := by
  simp only [norm, leftMat_mul, Mat3.det_mul]

theorem norm_one : norm 1 = 1 := by
  decide

theorem norm_ofInt (m : Int) : norm (ofInt m) = m * m * m := by
  rw [norm_eq_poly]
  simp [ofInt]

theorem norm_pow (x : ZRho) (d : Nat) : norm (x ^ d) = norm x ^ d := by
  induction d with
  | zero => simp [pow_zero, norm_one]
  | succ d ih =>
    rw [pow_succ, norm_mul, ih, Int.pow_succ]

theorem norm_vartheta : norm vartheta = -49 := by
  decide

theorem norm_varthetaBar : norm varthetaBar = -7 := by
  decide

theorem norm_vartheta_pow (d : Nat) : norm (vartheta ^ d) = (-49 : Int) ^ d := by
  rw [norm_pow, norm_vartheta]

theorem norm_minPolyHom (p q : Int) : norm ⟨p, -q, 0⟩ = minPolyHom p q := by
  rw [norm_eq_poly]
  grind [minPolyHom]

/-- First column of the adjugate of `leftMat x`, satisfying `x * adjElem x = ofInt (norm x)`. -/
def adjElem (x : ZRho) : ZRho :=
  let M := leftMat x
  ⟨M.m11 * M.m22 - M.m12 * M.m21,
   -(M.m10 * M.m22 - M.m12 * M.m20),
   M.m10 * M.m21 - M.m11 * M.m20⟩

theorem mul_adjElem (x : ZRho) : x * adjElem x = ofInt (norm x) := by
  cases x
  ext <;> (simp only [mul_def, mul, adjElem, leftMat, ofInt, norm, Mat3.det, Mat3.detCols]; grind)

/-- Mod-2 anisotropy of `Z[rho]/(2) ≅ F_8`: if any coordinate is odd, `norm x` is odd. -/
theorem norm_odd_of_not_all_even (x : ZRho)
    (h : ¬ (x.a % 2 = 0 ∧ x.b % 2 = 0 ∧ x.c % 2 = 0)) : norm x % 2 = 1 := by
  have mod_sq : ∀ t : Int, (t * t) % 2 = t % 2 := by
    intro t
    have ht : t % 2 = 0 ∨ t % 2 = 1 := by omega
    rw [int_mul_emod_2]
    rcases ht with h | h <;> simp [h]
  have mod_cb : ∀ t : Int, (t * t * t) % 2 = t % 2 := by
    intro t
    rw [int_mul_emod_2, mod_sq]
    have ht : t % 2 = 0 ∨ t % 2 = 1 := by omega
    rcases ht with h | h <;> simp [h]
  have mod_sq_m : ∀ s t : Int, (s * s * t) % 2 = ((s % 2) * (t % 2)) % 2 := by
    intro s t; rw [int_mul_emod_2, mod_sq]
  have h1 := mod_cb x.a
  have h2 := mod_sq_m x.a x.b
  have h3 : (5 * x.a * x.a * x.c) % 2 = ((x.a % 2) * (x.c % 2)) % 2 := by
    rw [show 5 * x.a * x.a * x.c = 5 * (x.a * x.a * x.c) by grind,
        int_mul_emod_2, mod_sq_m]; omega
  have h4 : (2 * x.a * x.b * x.b) % 2 = 0 := by
    rw [show 2 * x.a * x.b * x.b = 2 * (x.a * x.b * x.b) by grind]; omega
  have h5 : (x.a * x.b * x.c) % 2 = (((x.a % 2) * (x.b % 2)) % 2 * (x.c % 2)) % 2 := by
    rw [int_mul_emod_2 (x.a * x.b) x.c, int_mul_emod_2 x.a x.b]
  have h6 : (6 * x.a * x.c * x.c) % 2 = 0 := by
    rw [show 6 * x.a * x.c * x.c = 2 * (3 * x.a * x.c * x.c) by grind]; omega
  have h7 := mod_cb x.b
  have h8 := mod_sq_m x.b x.c
  have h9 : (2 * x.b * x.c * x.c) % 2 = 0 := by
    rw [show 2 * x.b * x.c * x.c = 2 * (x.b * x.c * x.c) by grind]; omega
  have h10 := mod_cb x.c
  have ha : x.a % 2 = 0 ∨ x.a % 2 = 1 := by omega
  have hb : x.b % 2 = 0 ∨ x.b % 2 = 1 := by omega
  have hc : x.c % 2 = 0 ∨ x.c % 2 = 1 := by omega
  rw [norm_eq_poly]
  rcases ha with ha | ha <;> rcases hb with hb | hb <;> rcases hc with hc | hc
  · exact absurd ⟨ha, hb, hc⟩ h
  all_goals
    simp only [ha, hb, hc] at h1 h2 h3 h5 h7 h8 h10
    omega

theorem norm_scale (k : Int) (x : ZRho) : norm (scale k x) = k * k * k * norm x := by
  rw [scale_eq_ofInt_mul, norm_mul, norm_ofInt]

theorem norm_eq_zero_imp_aux (n : Nat) :
    ∀ x : ZRho, x.a.natAbs + x.b.natAbs + x.c.natAbs ≤ n → norm x = 0 → x = 0 := by
  induction n with
  | zero =>
    intro x hle _
    cases x with | mk xa xb xc =>
    dsimp only at hle
    have h1 : xa = 0 := by omega
    have h2 : xb = 0 := by omega
    have h3 : xc = 0 := by omega
    subst h1; subst h2; subst h3
    rfl
  | succ n ih =>
    intro x hle hzero
    by_cases hev : x.a % 2 = 0 ∧ x.b % 2 = 0 ∧ x.c % 2 = 0
    · rcases hev with ⟨ha, hb, hc⟩
      let x' : ZRho := ⟨x.a / 2, x.b / 2, x.c / 2⟩
      have hx : x = scale 2 x' := by
        ext <;> simp only [scale, x'] <;> omega
      have hsc : norm x = 8 * norm x' := by
        rw [hx, norm_scale]
        omega
      have hz' : norm x' = 0 := by omega
      have hle' : x'.a.natAbs + x'.b.natAbs + x'.c.natAbs ≤ n := by
        simp only [x']
        by_cases h0 : x = 0
        · subst h0; simp only [zero_def]; omega
        · have hnz : x.a ≠ 0 ∨ x.b ≠ 0 ∨ x.c ≠ 0 := by
            cases x with | mk xa xb xc =>
            simp only [zero_def] at h0 ⊢
            by_cases h1 : xa = 0
            · by_cases h2 : xb = 0
              · by_cases h3 : xc = 0
                · subst h1; subst h2; subst h3; exact absurd rfl h0
                · exact Or.inr (Or.inr h3)
              · exact Or.inr (Or.inl h2)
            · exact Or.inl h1
          omega
      have hx'0 : x' = 0 := ih x' hle' hz'
      rw [hx, hx'0]
      ext <;> simp [scale, zero_def]
    · have hodd := norm_odd_of_not_all_even x hev
      omega

/-- The Galois norm vanishes iff `x = 0` (so `Z[rho]` embeds into any char-0 ring
containing a root of `x^3 - x^2 - 2*x + 1`). -/
theorem norm_eq_zero_iff (x : ZRho) : norm x = 0 ↔ x = 0 := by
  constructor
  · exact norm_eq_zero_imp_aux (x.a.natAbs + x.b.natAbs + x.c.natAbs) x (Nat.le_refl _)
  · intro h; subst h; decide

/-- 7-adic valuation on nonzero integers (for the independent norm proof when `3 ∤ d`). -/
def v7 (n : Int) (hn : n ≠ 0) : Nat :=
  if h : n % 7 = 0 then
    v7 (n / 7) (by omega) + 1
  else
    0
termination_by n.natAbs
decreasing_by omega

theorem v7_mul_7 (n : Int) (hn : n ≠ 0) :
    v7 (7 * n) (by omega) = v7 n hn + 1 := by
  rw [v7.eq_def]
  have hdiv : (7 * n) % 7 = 0 := by omega
  simp only [hdiv, ↓reduceDIte]
  have hq : (7 * n) / 7 = n := by omega
  simp only [hq]

theorem v7_neg (m : Int) (hm : m ≠ 0) : v7 (-m) (by omega) = v7 m hm := by
  if hmod : m % 7 = 0 then
    have hmod' : (-m) % 7 = 0 := by omega
    have hq : (-m) / 7 = -(m / 7) := by omega
    have hm7 : m / 7 ≠ 0 := by omega
    rw [v7.eq_def, v7.eq_def]
    simp only [hmod, hmod', ↓reduceDIte]
    have ih := v7_neg (m / 7) hm7
    simpa only [hq] using congrArg (· + 1) ih
  else
    have hmod' : (-m) % 7 ≠ 0 := by omega
    rw [v7.eq_def, v7.eq_def]
    simp only [hmod, hmod', ↓reduceDIte]
termination_by m.natAbs
decreasing_by omega

theorem int_pow_neg49_ne_zero (d : Nat) : (-49 : Int) ^ d ≠ 0 := by
  induction d with
  | zero => decide
  | succ d ih => rw [Int.pow_succ]; exact Int.mul_ne_zero ih (by decide)

theorem v7_pow_neg49 (d : Nat) :
    v7 ((-49 : Int) ^ d) (int_pow_neg49_ne_zero d) = 2 * d := by
  induction d with
  | zero =>
    rw [v7.eq_def]
    simp
  | succ d ih =>
    have hne : (-49 : Int) ^ d ≠ 0 := int_pow_neg49_ne_zero d
    have hstep : (-49 : Int) ^ (d + 1) = 7 * (7 * (-((-49 : Int) ^ d))) := by
      rw [Int.pow_succ]; omega
    have hneg : -((-49 : Int) ^ d) ≠ 0 := by omega
    have h7n : 7 * (-((-49 : Int) ^ d)) ≠ 0 := by omega
    calc v7 ((-49 : Int) ^ (d + 1)) (int_pow_neg49_ne_zero (d + 1))
        = v7 (7 * (7 * (-((-49 : Int) ^ d)))) (by omega) := by congr 1
      _ = v7 (7 * (-((-49 : Int) ^ d))) h7n + 1 := v7_mul_7 _ h7n
      _ = v7 (-((-49 : Int) ^ d)) hneg + 1 + 1 := by rw [v7_mul_7 _ hneg]
      _ = v7 ((-49 : Int) ^ d) hne + 2 := by rw [v7_neg _ hne]
      _ = 2 * (d + 1) := by rw [ih]; omega

private theorem mod7_mul_ne_zero {a b : Int} (ha : a % 7 ≠ 0) (hb : b % 7 ≠ 0) :
    (a * b) % 7 ≠ 0 := by
  intro hc
  rw [Int.mul_emod] at hc
  have h1 : a % 7 = 1 ∨ a % 7 = 2 ∨ a % 7 = 3 ∨ a % 7 = 4 ∨ a % 7 = 5 ∨ a % 7 = 6 := by omega
  have h2 : b % 7 = 1 ∨ b % 7 = 2 ∨ b % 7 = 3 ∨ b % 7 = 4 ∨ b % 7 = 5 ∨ b % 7 = 6 := by omega
  rcases h1 with r | r | r | r | r | r <;>
  rcases h2 with s | s | s | s | s | s <;>
  (rw [r, s] at hc; omega)

theorem v7_mul_coprime (a y : Int) (ha : a ≠ 0) (hy : y ≠ 0) (ha7 : a % 7 ≠ 0) :
    v7 (a * y) (Int.mul_ne_zero ha hy) = v7 y hy := by
  if hy7 : y % 7 = 0 then
    have hy_eq : y = 7 * (y / 7) := by omega
    have hay7 : (a * y) % 7 = 0 := by rw [Int.mul_emod, hy7]; omega
    have hqy : (a * y) / 7 = a * (y / 7) := by
      have hmul : a * y = 7 * (a * (y / 7)) := by
        calc a * y = a * (7 * (y / 7)) := by rw [← hy_eq]
          _ = 7 * (a * (y / 7)) := Int.mul_left_comm a 7 (y / 7)
      rw [hmul]; omega
    have hy7ne : y / 7 ≠ 0 := by omega
    rw [v7.eq_def, v7.eq_def]
    simp only [hay7, hy7, ↓reduceDIte]
    have ih := v7_mul_coprime a (y / 7) ha hy7ne ha7
    simpa only [hqy] using congrArg (· + 1) ih
  else
    have hay7 : (a * y) % 7 ≠ 0 := mod7_mul_ne_zero ha7 hy7
    rw [v7.eq_def, v7.eq_def]
    simp only [hay7, hy7, ↓reduceDIte]
termination_by y.natAbs
decreasing_by omega

theorem v7_mul (a b : Int) (ha : a ≠ 0) (hb : b ≠ 0) :
    v7 (a * b) (Int.mul_ne_zero ha hb) = v7 a ha + v7 b hb := by
  if ha7 : a % 7 = 0 then
    have ha_eq : a = 7 * (a / 7) := by omega
    have hab7 : (a * b) % 7 = 0 := by rw [Int.mul_emod, ha7]; omega
    have hq_eq : (a * b) / 7 = (a / 7) * b := by
      have hmul : a * b = 7 * ((a / 7) * b) := by
        calc a * b = (7 * (a / 7)) * b := by rw [← ha_eq]
          _ = 7 * ((a / 7) * b) := Int.mul_assoc 7 (a / 7) b
      rw [hmul]; omega
    have ha7ne : a / 7 ≠ 0 := by omega
    rw [v7.eq_def, v7.eq_def]
    simp only [hab7, ha7, ↓reduceDIte]
    have ih := v7_mul (a / 7) b ha7ne hb
    have step : v7 ((a * b) / 7) (by rw [hq_eq]; exact Int.mul_ne_zero ha7ne hb) =
        v7 (a / 7) ha7ne + v7 b hb := by
      simpa only [hq_eq] using ih
    rw [step]
    omega
  else
    have hva0 : v7 a ha = 0 := by rw [v7.eq_def]; simp [ha7]
    rw [v7_mul_coprime a b ha hb ha7, hva0, Nat.zero_add]
termination_by a.natAbs
decreasing_by omega

/-- Galois-norm 7-adic proof: whenever `3 ∤ d`, `N(vartheta^d) = (-49)^d` cannot be a cube `m^3`. -/
theorem vartheta_pow_not_int_via_norm (d : Nat) (hnd : d % 3 ≠ 0) (m : Int) :
    vartheta ^ d ≠ ofInt m := by
  intro h
  have hnorm : norm (vartheta ^ d) = norm (ofInt m) := congrArg norm h
  rw [norm_vartheta_pow, norm_ofInt] at hnorm
  have h49ne : (-49 : Int) ^ d ≠ 0 := int_pow_neg49_ne_zero d
  have hmne : m ≠ 0 := by
    intro hm0; rw [hm0] at hnorm; simp at hnorm; exact h49ne hnorm
  have hv_eq : v7 ((-49 : Int) ^ d) h49ne =
      v7 (m * m * m) (Int.mul_ne_zero (Int.mul_ne_zero hmne hmne) hmne) := by
    congr 1
  rw [v7_pow_neg49 d, v7_mul (m * m) m (Int.mul_ne_zero hmne hmne) hmne,
      v7_mul m m hmne hmne] at hv_eq
  omega

/-! ## 5. General all-`d ≥ 1` 2-adic LTE proof that `vartheta(C_7)^d ∉ Q` -/

/-- `x = 1 + 2^s * v` with `v.c` odd. -/
def isEvenLift (s : Nat) (x : ZRho) : Prop :=
  ∃ v : ZRho, x = 1 + scale ((2 : Int) ^ s) v ∧ v.c % 2 = 1

theorem mul_one_plus_scale (x w : ZRho) (k : Int) :
    x * (1 + scale k w) = x + scale k (x * w) := by
  rw [mul_add, mul_one, scale_mul_right]

theorem evenLift_sq {s : Nat} (hs : s ≥ 2) {x : ZRho} (hx : isEvenLift s x) :
    isEvenLift (s + 1) (x * x) := by
  rcases hx with ⟨v, rfl, hvc⟩
  let v' : ZRho := v + scale ((2 : Int) ^ (s - 1)) (v * v)
  refine ⟨v', ?_, ?_⟩
  · have hpow1 : (2 : Int) ^ (s + 1) = 2 * (2 : Int) ^ s := by
      rw [Int.pow_succ]; omega
    have hpow2 : (2 : Int) ^ s * (2 : Int) ^ s =
        (2 : Int) ^ (s + 1) * (2 : Int) ^ (s - 1) := by
      have hss : s + s = (s + 1) + (s - 1) := by omega
      calc (2 : Int) ^ s * (2 : Int) ^ s
          = (2 : Int) ^ (s + s) := (Int.pow_add 2 s s).symm
        _ = (2 : Int) ^ ((s + 1) + (s - 1)) := by rw [hss]
        _ = (2 : Int) ^ (s + 1) * (2 : Int) ^ (s - 1) := Int.pow_add 2 (s + 1) (s - 1)
    rw [add_mul, mul_add, mul_add, one_mul, mul_one,
        scale_mul_left, scale_mul_right, scale_mul_right,
        scale_scale, scale_add, scale_scale, hpow2]
    let p : Int := (2 : Int) ^ s
    have hp1 : (2 : Int) ^ (s + 1) = 2 * p := hpow1
    ext <;> simp only [add_def, scale, hp1, one_mul] <;> grind
  · have h2dvd : (2 : Int) ∣ (2 : Int) ^ (s - 1) := by
      have hs1 : s - 1 = (s - 2) + 1 := by omega
      rw [hs1, Int.pow_succ]
      exact ⟨(2 : Int) ^ (s - 2), by omega⟩
    rcases h2dvd with ⟨q, hq⟩
    simp only [v', add_def, scale, hq]
    grind

theorem evenLift_mul_higher {s : Nat} {x y : ZRho} (hx : isEvenLift s x)
    (hy : ∃ w : ZRho, y = 1 + scale ((2 : Int) ^ (s + 1)) w) :
    isEvenLift s (x * y) := by
  rcases hx with ⟨v, rfl, hvc⟩
  rcases hy with ⟨w, rfl⟩
  let v' : ZRho := v + scale 2 w + scale ((2 : Int) ^ (s + 1)) (v * w)
  refine ⟨v', ?_, ?_⟩
  · have hpow : (2 : Int) ^ (s + 1) = (2 : Int) ^ s * 2 := by
      rw [Int.pow_succ]
    rw [mul_add, mul_one, add_mul, one_mul, scale_mul_left, scale_mul_right, scale_scale]
    ext <;> simp only [add_def, scale, v', one_def, hpow] <;> grind
  · have h2dvd : (2 : Int) ∣ (2 : Int) ^ (s + 1) := by
      rw [Int.pow_succ]
      exact ⟨(2 : Int) ^ s, by omega⟩
    rcases h2dvd with ⟨q, hq⟩
    simp only [v', add_def, scale, hq]
    grind

theorem vartheta_pow_two_pow_lift (e : Nat) :
    isEvenLift (e + 2) (vartheta ^ (2 ^ (e + 1))) := by
  induction e with
  | zero =>
    refine ⟨⟨5, -14, 7⟩, ?_, by decide⟩
    decide
  | succ e ih =>
    have hpow : 2 ^ (e + 2) = 2 ^ (e + 1) + 2 ^ (e + 1) := by
      rw [Nat.pow_succ]; omega
    rw [hpow, pow_add]
    exact evenLift_sq (by omega) ih

theorem evenLift_pow_odd {s : Nat} (hs : s ≥ 2) {x : ZRho} (hx : isEvenLift s x) (k : Nat) :
    isEvenLift s (x ^ (2 * k + 1)) := by
  induction k with
  | zero =>
    simpa [pow_succ, pow_zero, one_mul] using hx
  | succ k ih =>
    have hstep : 2 * (k + 1) + 1 = (2 * k + 1) + 2 := by omega
    rw [hstep, pow_add, pow_two]
    have hsq := evenLift_sq hs hx
    rcases hsq with ⟨w, hw, _⟩
    exact evenLift_mul_higher ih ⟨w, hw⟩

theorem oddPow_b_mod4 (k : Nat) : (vartheta ^ (2 * k + 1)).b % 4 = 2 := by
  induction k with
  | zero => decide
  | succ k ih =>
    have hstep : 2 * (k + 1) + 1 = (2 * k + 1) + 2 := by omega
    rw [hstep, pow_add, vartheta_sq_lift, mul_one_plus_scale]
    simp only [add_def, scale]
    omega

/-- Every positive integer factors as `2^s * (2*k + 1)`. -/
theorem factor_two (d : Nat) (hd : d ≥ 1) : ∃ s k : Nat, d = 2 ^ s * (2 * k + 1) := by
  induction d using Nat.strongRecOn with
  | ind d ih =>
    by_cases hodd : d % 2 = 1
    · exact ⟨0, d / 2, by simp; omega⟩
    · have hhalf_ge : d / 2 ≥ 1 := by omega
      have hhalf_lt : d / 2 < d := by omega
      rcases ih (d / 2) hhalf_lt hhalf_ge with ⟨s, k, hsk⟩
      refine ⟨s + 1, k, ?_⟩
      calc d = 2 * (d / 2) := by omega
        _ = 2 * (2 ^ s * (2 * k + 1)) := by rw [hsk]
        _ = (2 * 2 ^ s) * (2 * k + 1) := (Nat.mul_assoc 2 (2 ^ s) (2 * k + 1)).symm
        _ = (2 ^ s * 2) * (2 * k + 1) := by rw [Nat.mul_comm 2 (2 ^ s)]
        _ = 2 ^ (s + 1) * (2 * k + 1) := by rw [Nat.pow_succ]

theorem int_pow2_ne_zero (s : Nat) : ((2 : Int) ^ s) ≠ 0 := by
  induction s with
  | zero => decide
  | succ s ih =>
    rw [Int.pow_succ]
    exact Int.mul_ne_zero ih (by decide)

/-- Main structural theorem: for ALL `d ≥ 1`, either the `rho`-coefficient or the
`rho^2`-coefficient of `vartheta(C_7)^d` is nonzero. -/
theorem vartheta_pow_irrational_coord (d : Nat) (hd : d ≥ 1) :
    (vartheta ^ d).b ≠ 0 ∨ (vartheta ^ d).c ≠ 0 := by
  rcases factor_two d hd with ⟨s, k, rfl⟩
  cases s with
  | zero =>
    left
    simp only [Nat.pow_zero, Nat.one_mul]
    have hb := oddPow_b_mod4 k
    omega
  | succ e =>
    right
    rw [pow_mul]
    have hlift := evenLift_pow_odd (by omega) (vartheta_pow_two_pow_lift e) k
    rcases hlift with ⟨v, hv, hvc⟩
    have hc_eq : ((vartheta ^ 2 ^ (e + 1)) ^ (2 * k + 1)).c =
        (2 : Int) ^ (e + 2) * v.c := by
      have := congrArg ZRho.c hv
      simp only [add_def, one_def, scale, Int.zero_add] at this
      exact this
    rw [hc_eq]
    have hvne : v.c ≠ 0 := by omega
    exact Int.mul_ne_zero (int_pow2_ne_zero (e + 2)) hvne

/-- `vartheta(C_7)^d` is NOT a rational number (and in particular NOT an integer) in `Z[rho]`
for every `d ≥ 1`. -/
theorem vartheta_pow_not_rat (d : Nat) (hd : d ≥ 1) (p q : Int) (hq : q ≠ 0) :
    ofInt q * vartheta ^ d ≠ ofInt p := by
  intro heq
  rcases vartheta_pow_irrational_coord d hd with hb | hc
  · have h := congrArg ZRho.b heq
    simp only [ofInt, mul_def, mul, Int.zero_mul, Int.add_zero, Int.sub_zero] at h
    have h' : q * (vartheta ^ d).b = 0 := by omega
    exact Int.mul_ne_zero hq hb h'
  · have h := congrArg ZRho.c heq
    simp only [ofInt, mul_def, mul, Int.zero_mul, Int.add_zero, Int.sub_zero] at h
    have h' : q * (vartheta ^ d).c = 0 := by omega
    exact Int.mul_ne_zero hq hc h'

theorem vartheta_pow_not_int (d : Nat) (hd : d ≥ 1) (m : Int) :
    vartheta ^ d ≠ ofInt m := by
  intro h
  have := vartheta_pow_not_rat d hd m 1 (by decide)
  rw [ofInt_one, one_mul] at this
  exact this h

/-! ## 6. Embedding into ANY characteristic-0 commutative ring `R` (including `ℝ`) -/

/-- Minimal characteristic-0 commutative ring interface (no Mathlib required). -/
structure CharZeroCommRing where
  carrier : Type
  zero : carrier
  one : carrier
  add : carrier → carrier → carrier
  neg : carrier → carrier
  mul : carrier → carrier → carrier
  intCast : Int → carrier
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  zero_add : ∀ x, add zero x = x
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  mul_comm : ∀ x y, mul x y = mul y x
  one_mul : ∀ x, mul one x = x
  zero_mul : ∀ x, mul zero x = zero
  mul_add : ∀ x y z, mul x (add y z) = add (mul x y) (mul x z)
  mul_neg : ∀ x y, mul x (neg y) = neg (mul x y)
  intCast_zero : intCast 0 = zero
  intCast_one : intCast 1 = one
  intCast_add : ∀ m n, intCast (m + n) = add (intCast m) (intCast n)
  intCast_neg : ∀ m, intCast (-m) = neg (intCast m)
  intCast_mul : ∀ m n, intCast (m * n) = mul (intCast m) (intCast n)
  intCast_inj : ∀ {m n}, intCast m = intCast n → m = n

namespace CharZeroCommRing

variable (R : CharZeroCommRing)

def sub (x y : R.carrier) : R.carrier := R.add x (R.neg y)

def eval (r : R.carrier) (x : ZRho) : R.carrier :=
  R.add (R.add (R.intCast x.a) (R.mul (R.intCast x.b) r))
        (R.mul (R.intCast x.c) (R.mul r r))

theorem eval_zero (r : R.carrier) : eval R r 0 = R.zero := by
  simp [eval, zero_def, R.intCast_zero, R.zero_mul, R.zero_add]

theorem eval_ofInt (r : R.carrier) (m : Int) : eval R r (ofInt m) = R.intCast m := by
  simp [eval, ofInt, R.intCast_zero, R.zero_mul]
  rw [R.add_comm (R.intCast m) R.zero, R.zero_add]
  rw [R.add_comm (R.intCast m) R.zero, R.zero_add]

private theorem add_mul_r (x y z : R.carrier) :
    R.mul (R.add x y) z = R.add (R.mul x z) (R.mul y z) := by
  rw [R.mul_comm, R.mul_add, R.mul_comm z x, R.mul_comm z y]

private theorem add_zero_r (x : R.carrier) : R.add x R.zero = x := by
  rw [R.add_comm, R.zero_add]

private theorem add_neg_self_r (x : R.carrier) : R.add x (R.neg x) = R.zero := by
  have hx : x = R.mul x R.one := by rw [R.mul_comm, R.one_mul]
  conv => lhs; lhs; rw [hx]
  conv => lhs; rhs; rw [hx]
  rw [← R.mul_neg, ← R.mul_add, ← R.intCast_one, ← R.intCast_neg, ← R.intCast_add]
  have h0 : (1 : Int) + (-1 : Int) = 0 := by decide
  rw [h0, R.intCast_zero, R.mul_comm, R.zero_mul]

private theorem sw (a b c : R.carrier) : R.add a (R.add b c) = R.add b (R.add a c) := by
  rw [← R.add_assoc, R.add_comm a b, R.add_assoc]

private theorem eval_add (r : R.carrier) (x y : ZRho) :
    eval R r (x + y) = R.add (eval R r x) (eval R r y) := by
  simp only [eval, add_def, R.intCast_add, add_mul_r, R.add_assoc]
  rw [sw R (R.intCast y.a) (R.mul (R.intCast x.b) r),
      sw R (R.mul (R.intCast y.b) r) (R.mul (R.intCast x.c) (R.mul r r)),
      sw R (R.intCast y.a) (R.mul (R.intCast x.c) (R.mul r r))]

private theorem eval_sub (r : R.carrier) (x y : ZRho) :
    eval R r (x - y) = sub R (eval R r x) (eval R r y) := by
  have hneg : eval R r (-y) = R.neg (eval R r y) := by
    have h0 := eval_add R r y (-y)
    rw [add_neg, eval_zero] at h0
    have hsum := congrArg (R.add (R.neg (eval R r y))) h0
    rw [← R.add_assoc, R.add_comm (R.neg (eval R r y)) (eval R r y),
        add_neg_self_r, R.zero_add, add_zero_r] at hsum
    exact hsum.symm
  rw [sub_eq_add_neg, eval_add, hneg]
  rfl

/-- Evaluation homomorphism is multiplicative for any root `r` of `r^3 - r^2 - 2*r + 1 = 0`. -/
theorem eval_mul (r : R.carrier)
    (hr : R.add (R.add (R.add (R.mul (R.mul r r) r) (R.neg (R.mul r r)))
                       (R.neg (R.mul (R.intCast 2) r))) R.one = R.zero)
    (x y : ZRho) :
    eval R r (x * y) = R.mul (eval R r x) (eval R r y) := by
  -- From hr: r^3 = -1 + 2*r + r^2.
  let r2 := R.mul r r
  let r3 := R.mul r2 r
  let r4 := R.mul r2 r2
  have hr3 : r3 = R.add (R.add (R.intCast (-1)) (R.mul (R.intCast 2) r)) r2 := by
    let target := R.add (R.add (R.intCast (-1)) (R.mul (R.intCast 2) r)) r2
    have h1 := congrArg (fun t => R.add t target) hr
    rw [R.zero_add] at h1
    change r3 = target
    rw [← h1]
    simp only [target, r3, r2, R.intCast_neg, R.intCast_one, R.add_assoc]
    have c1 : R.add R.one (R.neg R.one) = R.zero := add_neg_self_r R R.one
    have c2 : R.add (R.neg (R.mul (R.intCast 2) r)) (R.mul (R.intCast 2) r) = R.zero := by
      rw [R.add_comm]; exact add_neg_self_r R _
    have c3 : R.add (R.neg (R.mul r r)) (R.mul r r) = R.zero := by
      rw [R.add_comm]; exact add_neg_self_r R _
    rw [← R.add_assoc R.one (R.neg R.one), c1, R.zero_add]
    rw [← R.add_assoc (R.neg (R.mul (R.intCast 2) r)) (R.mul (R.intCast 2) r), c2, R.zero_add]
    rw [c3, add_zero_r]
  -- r^4 = -1 + r + 3*r^2.
  have hr4 : r4 = R.add (R.add (R.intCast (-1)) r) (R.mul (R.intCast 3) r2) := by
    have hmul : r4 = R.mul r3 r := (R.mul_assoc r2 r r).symm
    rw [hmul, hr3, add_mul_r, add_mul_r, R.mul_assoc (R.intCast 2) r r,
        show R.mul r2 r = r3 from rfl, hr3]
    have h12 : R.add (R.mul (R.intCast (-1)) r) (R.mul (R.intCast 2) r) = r := by
      rw [← add_mul_r, ← R.intCast_add]
      have : (-1 : Int) + 2 = 1 := by decide
      rw [this, R.intCast_one, R.one_mul]
    have h21 : R.add (R.mul (R.intCast 2) r2) r2 = R.mul (R.intCast 3) r2 := by
      have : r2 = R.mul (R.intCast 1) r2 := by rw [R.intCast_one, R.one_mul]
      conv => lhs; rhs; rw [this]
      rw [← add_mul_r, ← R.intCast_add]
      have : (2 : Int) + 1 = 3 := by decide
      rw [this]
    have hr2_eq : R.mul r r = r2 := rfl
    rw [hr2_eq]
    calc R.add (R.add (R.mul (R.intCast (-1)) r) (R.mul (R.intCast 2) r2))
               (R.add (R.add (R.intCast (-1)) (R.mul (R.intCast 2) r)) r2)
        = R.add (R.intCast (-1))
                (R.add (R.add (R.mul (R.intCast (-1)) r) (R.mul (R.intCast 2) r))
                       (R.add (R.mul (R.intCast 2) r2) r2)) := by
            simp only [R.add_assoc]
            rw [sw R (R.mul (R.intCast 2) r2) (R.intCast (-1)),
                sw R (R.mul (R.intCast (-1)) r) (R.intCast (-1)),
                sw R (R.mul (R.intCast 2) r2) (R.mul (R.intCast 2) r)]
      _ = R.add (R.add (R.intCast (-1)) r) (R.mul (R.intCast 3) r2) := by
            rw [h12, h21, ← R.add_assoc]
  -- Expand eval(x) * eval(y) into powers 1, r, r2, r3, r4.
  have mr1 : ∀ (a b : R.carrier), R.mul a (R.mul b r) = R.mul (R.mul a b) r :=
    fun a b => (R.mul_assoc a b r).symm
  have mr2 : ∀ (a b : R.carrier), R.mul (R.mul a r) b = R.mul (R.mul a b) r := by
    intro a b; rw [R.mul_assoc, R.mul_comm r b, ← R.mul_assoc]
  have mr3 : ∀ (a b : R.carrier), R.mul (R.mul a r) (R.mul b r) = R.mul (R.mul a b) r2 := by
    intro a b
    rw [R.mul_assoc, R.mul_comm r, R.mul_assoc, R.mul_assoc, R.mul_comm b]
  have mr4 : ∀ (a b : R.carrier), R.mul (R.mul a r) (R.mul b r2) = R.mul (R.mul a b) r3 := by
    intro a b
    calc R.mul (R.mul a r) (R.mul b r2)
        = R.mul a (R.mul r (R.mul b r2)) := R.mul_assoc a r (R.mul b r2)
      _ = R.mul a (R.mul b (R.mul r r2)) := by rw [← R.mul_assoc r b r2, R.mul_comm r b, R.mul_assoc b r r2]
      _ = R.mul (R.mul a b) (R.mul r r2) := (R.mul_assoc a b (R.mul r r2)).symm
      _ = R.mul (R.mul a b) r3 := by rw [R.mul_comm r r2]
  have mr5 : ∀ (a b : R.carrier), R.mul (R.mul a r2) (R.mul b r) = R.mul (R.mul a b) r3 := by
    intro a b
    calc R.mul (R.mul a r2) (R.mul b r)
        = R.mul a (R.mul r2 (R.mul b r)) := R.mul_assoc a r2 (R.mul b r)
      _ = R.mul a (R.mul b (R.mul r2 r)) := by rw [← R.mul_assoc r2 b r, R.mul_comm r2 b, R.mul_assoc b r2 r]
      _ = R.mul (R.mul a b) r3 := (R.mul_assoc a b r3).symm
  have mr6 : ∀ (a b : R.carrier), R.mul (R.mul a r2) (R.mul b r2) = R.mul (R.mul a b) r4 := by
    intro a b; rw [R.mul_assoc, R.mul_comm r2, R.mul_assoc, ← R.mul_assoc a b]
  have mr7 : ∀ (a b : R.carrier), R.mul (R.mul a r2) b = R.mul (R.mul a b) r2 := by
    intro a b; rw [R.mul_assoc, R.mul_comm r2 b, ← R.mul_assoc]
  have mr8 : ∀ (a b : R.carrier), R.mul a (R.mul b r2) = R.mul (R.mul a b) r2 :=
    fun a b => (R.mul_assoc a b r2).symm
  let c0 := x.a * y.a
  let c1 := x.a * y.b + x.b * y.a
  let c2 := x.a * y.c + x.b * y.b + x.c * y.a
  let c3 := x.b * y.c + x.c * y.b
  let c4 := x.c * y.c
  have hexp :
      R.mul (eval R r x) (eval R r y) =
      R.add (R.intCast c0)
        (R.add (R.mul (R.intCast c1) r)
          (R.add (R.mul (R.intCast c2) r2)
            (R.add (R.mul (R.intCast c3) r3)
                   (R.mul (R.intCast c4) r4)))) := by
    change R.mul (R.add (R.add (R.intCast x.a) (R.mul (R.intCast x.b) r)) (R.mul (R.intCast x.c) r2))
                 (R.add (R.add (R.intCast y.a) (R.mul (R.intCast y.b) r)) (R.mul (R.intCast y.c) r2)) = _
    rw [add_mul_r, add_mul_r, R.mul_add, R.mul_add, R.mul_add, R.mul_add, R.mul_add, R.mul_add]
    rw [mr1, mr8, mr2, mr3, mr4, mr7, mr5, mr6]
    simp only [c0, c1, c2, c3, c4, R.intCast_add, R.intCast_mul, add_mul_r, R.add_assoc]
    rw [sw R (R.mul (R.mul (R.intCast x.a) (R.intCast y.c)) r2)
             (R.mul (R.mul (R.intCast x.b) (R.intCast y.a)) r),
        sw R (R.mul (R.mul (R.intCast x.a) (R.intCast y.c)) r2)
             (R.mul (R.mul (R.intCast x.b) (R.intCast y.b)) r2)]
    rw [sw R (R.mul (R.mul (R.intCast x.b) (R.intCast y.b)) r2)
             (R.mul (R.mul (R.intCast x.a) (R.intCast y.c)) r2)]
    rw [sw R (R.mul (R.mul (R.intCast x.b) (R.intCast y.c)) r3)
             (R.mul (R.mul (R.intCast x.c) (R.intCast y.a)) r2)]
  -- Substitute hr3 and hr4 and match coefficients with mul x y.
  rw [hexp, hr3, hr4]
  have hm_c : ∀ (u v : Int), R.mul (R.intCast u) (R.intCast v) = R.intCast (u * v) :=
    fun u v => (R.intCast_mul u v).symm
  have hsub_c : ∀ u v : Int, R.intCast (u - v) = R.add (R.intCast u) (R.neg (R.intCast v)) := by
    intro u v
    rw [show u - v = u + (-v) by omega, R.intCast_add, R.intCast_neg]
  have hneg1_c : ∀ u : Int, R.mul (R.intCast u) (R.intCast (-1)) = R.neg (R.intCast u) := by
    intro u; rw [hm_c, show u * (-1) = -u by omega, R.intCast_neg]
  have hmul_c : ∀ (u v : Int) (t : R.carrier),
      R.mul (R.intCast u) (R.mul (R.intCast v) t) = R.mul (R.intCast (u * v)) t := by
    intro u v t; rw [← R.mul_assoc, ← R.intCast_mul]
  change R.add (R.add (R.intCast (c0 - c3 - c4)) (R.mul (R.intCast (c1 + 2 * c3 + c4)) r))
               (R.mul (R.intCast (c2 + c3 + 3 * c4)) r2) = _
  rw [hsub_c (c0 - c3) c4, hsub_c c0 c3]
  simp only [R.mul_add, hneg1_c, hmul_c, R.intCast_add, add_mul_r]
  rw [show c3 * 2 = 2 * c3 by omega, show c4 * 3 = 3 * c4 by omega]
  simp only [R.add_assoc]
  -- Move each term cleanly using add_comm and add_assoc via small helper.
  let t0 := R.intCast c0
  let t1 := R.mul (R.intCast c1) r
  let t2 := R.mul (R.intCast c2) r2
  let n3 := R.neg (R.intCast c3)
  let p31 := R.mul (R.intCast (2 * c3)) r
  let p32 := R.mul (R.intCast c3) r2
  let n4 := R.neg (R.intCast c4)
  let p41 := R.mul (R.intCast c4) r
  let p42 := R.mul (R.intCast (3 * c4)) r2
  change R.add t0 (R.add n3 (R.add n4 (R.add t1 (R.add p31 (R.add p41 (R.add t2 (R.add p32 p42))))))) =
         R.add t0 (R.add t1 (R.add t2 (R.add n3 (R.add p31 (R.add p32 (R.add n4 (R.add p41 p42)))))))
  have swap1 : ∀ a b : R.carrier, R.add a b = R.add b a := R.add_comm
  have push2 : ∀ a b c : R.carrier, R.add a (R.add b c) = R.add b (R.add a c) := sw R
  have move_t1 :
      R.add n3 (R.add n4 (R.add t1 (R.add p31 (R.add p41 (R.add t2 (R.add p32 p42)))))) =
      R.add t1 (R.add n3 (R.add n4 (R.add p31 (R.add p41 (R.add t2 (R.add p32 p42)))))) := by
    rw [push2 n4 t1, push2 n3 t1]
  have move_t2 :
      R.add n3 (R.add n4 (R.add p31 (R.add p41 (R.add t2 (R.add p32 p42))))) =
      R.add t2 (R.add n3 (R.add n4 (R.add p31 (R.add p41 (R.add p32 p42))))) := by
    rw [push2 p41 t2, push2 p31 t2, push2 n4 t2, push2 n3 t2]
  have move_p31 :
      R.add n4 (R.add p31 (R.add p41 (R.add p32 p42))) =
      R.add p31 (R.add p32 (R.add n4 (R.add p41 p42))) := by
    rw [push2 p41 p32, push2 n4 p31, push2 n4 p32]
  rw [move_t1, move_t2, move_p31]

/-- Injectivity of `eval r : ZRho → R` for ANY root `r` of `r^3 - r^2 - 2*r + 1 = 0`
in ANY characteristic-0 commutative ring `R`. -/
theorem eval_injective (r : R.carrier)
    (hr : R.add (R.add (R.add (R.mul (R.mul r r) r) (R.neg (R.mul r r)))
                       (R.neg (R.mul (R.intCast 2) r))) R.one = R.zero)
    {x y : ZRho} (hxy : eval R r x = eval R r y) : x = y := by
  let z := x - y
  have hz : eval R r z = R.zero := by
    rw [eval_sub, hxy]
    exact add_neg_self_r R (eval R r y)
  have hnorm_cast : R.intCast (norm z) = R.zero := by
    calc R.intCast (norm z)
        = eval R r (ofInt (norm z)) := (eval_ofInt R r (norm z)).symm
      _ = eval R r (z * adjElem z) := by rw [← mul_adjElem]
      _ = R.mul (eval R r z) (eval R r (adjElem z)) := eval_mul R r hr z (adjElem z)
      _ = R.mul R.zero (eval R r (adjElem z)) := by rw [hz]
      _ = R.zero := R.zero_mul _
  have hnorm0 : norm z = 0 := R.intCast_inj (by rw [hnorm_cast, R.intCast_zero])
  have hz0 : z = 0 := (norm_eq_zero_iff z).mp hnorm0
  ext
  · have := congrArg ZRho.a hz0; simp only [z, sub_def, zero_def] at this; omega
  · have := congrArg ZRho.b hz0; simp only [z, sub_def, zero_def] at this; omega
  · have := congrArg ZRho.c hz0; simp only [z, sub_def, zero_def] at this; omega

/-- Main theorem in ANY characteristic-0 commutative ring `R` (in particular `ℝ`):
`vartheta(C_7)^d` is irrational (`∉ Q`) for every `d ≥ 1`. -/
theorem vartheta_pow_eval_not_rat (r : R.carrier)
    (hr : R.add (R.add (R.add (R.mul (R.mul r r) r) (R.neg (R.mul r r)))
                       (R.neg (R.mul (R.intCast 2) r))) R.one = R.zero)
    (d : Nat) (hd : d ≥ 1) (p q : Int) (hq : q ≠ 0) :
    R.mul (R.intCast q) (eval R r (vartheta ^ d)) ≠ R.intCast p := by
  intro heq
  have hlhs : eval R r (ofInt q * vartheta ^ d) = eval R r (ofInt p) := by
    rw [eval_mul R r hr, eval_ofInt, eval_ofInt]
    exact heq
  exact vartheta_pow_not_rat d hd p q hq (eval_injective R r hr hlhs)

/-- Main theorem: `vartheta(C_7)^d` is NOT a rational integer for any `d ≥ 1`. -/
theorem vartheta_pow_eval_not_int (r : R.carrier)
    (hr : R.add (R.add (R.add (R.mul (R.mul r r) r) (R.neg (R.mul r r)))
                       (R.neg (R.mul (R.intCast 2) r))) R.one = R.zero)
    (d : Nat) (hd : d ≥ 1) (m : Int) :
    eval R r (vartheta ^ d) ≠ R.intCast m := by
  intro heq
  have hlhs : eval R r (vartheta ^ d) = eval R r (ofInt m) := by
    rw [eval_ofInt]
    exact heq
  exact vartheta_pow_not_int d hd m (eval_injective R r hr hlhs)

/-- Disqualification of `P3-W23`'s literal Boolean premise `|I| = vartheta(C_7)^d`:
no finite set `I` of any cardinality `M : Nat` satisfies `M = vartheta(C_7)^d` for `d ≥ 1`. -/
theorem p3_w23_disqualified (r : R.carrier)
    (hr : R.add (R.add (R.add (R.mul (R.mul r r) r) (R.neg (R.mul r r)))
                       (R.neg (R.mul (R.intCast 2) r))) R.one = R.zero)
    (d : Nat) (hd : d ≥ 1) (M : Nat) :
    R.intCast (M : Int) ≠ eval R r (vartheta ^ d) := by
  intro h
  exact vartheta_pow_eval_not_int R r hr d hd (M : Int) h.symm

end CharZeroCommRing

/-! ## 7. Explicit verified certificates for `d = 1..7` -/

theorem vt_pow_1 : vartheta ^ 1 = ⟨-1, 6, -2⟩ := by decide
theorem vt_pow_2 : vartheta ^ 2 = ⟨21, -56, 28⟩ := by decide
theorem vt_pow_3 : vartheta ^ 3 = ⟨-245, 686, -294⟩ := by decide
theorem vt_pow_4 : vartheta ^ 4 = ⟨2793, -7840, 3528⟩ := by decide
theorem vt_pow_5 : vartheta ^ 5 = ⟨-32585, 91238, -40474⟩ := by decide
theorem vt_pow_6 : vartheta ^ 6 = ⟨376957, -1056440, 470596⟩ := by decide
theorem vt_pow_7 : vartheta ^ 7 = ⟨-4372221, 12249902, -5450270⟩ := by decide

theorem norm_vt_pow_1 : norm (vartheta ^ 1) = -49 := by decide
theorem norm_vt_pow_2 : norm (vartheta ^ 2) = 2401 := by decide
theorem norm_vt_pow_3 : norm (vartheta ^ 3) = -117649 := by decide
theorem norm_vt_pow_4 : norm (vartheta ^ 4) = 5764801 := by decide
theorem norm_vt_pow_5 : norm (vartheta ^ 5) = -282475249 := by decide
theorem norm_vt_pow_6 : norm (vartheta ^ 6) = 13841287201 := by decide
theorem norm_vt_pow_7 : norm (vartheta ^ 7) = -678223072849 := by decide

theorem vt_pow_not_int_1 : ∀ m : Int, vartheta ^ 1 ≠ ofInt m := vartheta_pow_not_int 1 (by decide)
theorem vt_pow_not_int_2 : ∀ m : Int, vartheta ^ 2 ≠ ofInt m := vartheta_pow_not_int 2 (by decide)
theorem vt_pow_not_int_3 : ∀ m : Int, vartheta ^ 3 ≠ ofInt m := vartheta_pow_not_int 3 (by decide)
theorem vt_pow_not_int_4 : ∀ m : Int, vartheta ^ 4 ≠ ofInt m := vartheta_pow_not_int 4 (by decide)
theorem vt_pow_not_int_5 : ∀ m : Int, vartheta ^ 5 ≠ ofInt m := vartheta_pow_not_int 5 (by decide)
theorem vt_pow_not_int_6 : ∀ m : Int, vartheta ^ 6 ≠ ofInt m := vartheta_pow_not_int 6 (by decide)
theorem vt_pow_not_int_7 : ∀ m : Int, vartheta ^ 7 ≠ ofInt m := vartheta_pow_not_int 7 (by decide)

theorem vt_pow_not_rat_1 : ∀ p q : Int, q ≠ 0 → ofInt q * vartheta ^ 1 ≠ ofInt p :=
  vartheta_pow_not_rat 1 (by decide)
theorem vt_pow_not_rat_2 : ∀ p q : Int, q ≠ 0 → ofInt q * vartheta ^ 2 ≠ ofInt p :=
  vartheta_pow_not_rat 2 (by decide)
theorem vt_pow_not_rat_3 : ∀ p q : Int, q ≠ 0 → ofInt q * vartheta ^ 3 ≠ ofInt p :=
  vartheta_pow_not_rat 3 (by decide)
theorem vt_pow_not_rat_4 : ∀ p q : Int, q ≠ 0 → ofInt q * vartheta ^ 4 ≠ ofInt p :=
  vartheta_pow_not_rat 4 (by decide)
theorem vt_pow_not_rat_5 : ∀ p q : Int, q ≠ 0 → ofInt q * vartheta ^ 5 ≠ ofInt p :=
  vartheta_pow_not_rat 5 (by decide)
theorem vt_pow_not_rat_6 : ∀ p q : Int, q ≠ 0 → ofInt q * vartheta ^ 6 ≠ ofInt p :=
  vartheta_pow_not_rat 6 (by decide)
theorem vt_pow_not_rat_7 : ∀ p q : Int, q ≠ 0 → ofInt q * vartheta ^ 7 ≠ ofInt p :=
  vartheta_pow_not_rat 7 (by decide)

end ZRho

/-! ## 8. Pure-kernel axiom audit -/

#print axioms ZRho.vartheta_eq_fraction
#print axioms ZRho.varthetaBar_eq_fraction
#print axioms ZRho.complement_duality
#print axioms ZRho.minPoly_irreducible_mod2
#print axioms ZRho.minPoly_no_rat_root
#print axioms ZRho.norm_mul
#print axioms ZRho.mul_adjElem
#print axioms ZRho.norm_eq_zero_iff
#print axioms ZRho.norm_vartheta_pow
#print axioms ZRho.vartheta_pow_not_int_via_norm
#print axioms ZRho.vartheta_pow_irrational_coord
#print axioms ZRho.vartheta_pow_not_rat
#print axioms ZRho.vartheta_pow_not_int
#print axioms ZRho.CharZeroCommRing.eval_injective
#print axioms ZRho.CharZeroCommRing.vartheta_pow_eval_not_rat
#print axioms ZRho.CharZeroCommRing.vartheta_pow_eval_not_int
#print axioms ZRho.CharZeroCommRing.p3_w23_disqualified
#print axioms ZRho.vt_pow_1
#print axioms ZRho.vt_pow_7
#print axioms ZRho.vt_pow_not_int_1
#print axioms ZRho.vt_pow_not_int_7

end VarthetaIrrational

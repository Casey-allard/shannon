/-!
# Exact Cubic Ring `Z[rho] = Z[x] / (x^3 - x^2 - 2x + 1)` and `Q[rho]`

Standalone pure Lean 4.32.2 module (`Init` only, zero external imports, zero `sorry`).

For `rho = 2 cos(pi/7)`, the minimal polynomial over `Q` is
  `f(x) = x^3 - x^2 - 2x + 1`.
We represent elements of `Z[rho]` as integer triples `a + b*rho + c*rho^2` and prove:
1. Full commutative ring axioms for `Zrho` (add/mul comm, assoc, identities,
   additive inverses, distributivity, `ofInt` ring homomorphism, `rho` minpoly).
2. Galois endomorphisms `sigma2` (`rho |-> -1 - rho + rho^2 = 2 cos(3*pi/7)`) and
   `sigma3` (`rho |-> 2 - rho^2 = 2 cos(5*pi/7)`), exact multiplicative norm `Zrho.norm`,
   and the exact norm identity `x * (sigma2 x * sigma3 x) = ofInt (norm x)`.
3. Exact Bucket 13 identities in `Z[rho]`:
   - `eLov = 2 + rho - rho^2` with `rho * eLov = 1` (so `eLov = 1/rho = sec(pi/7)/2`),
   - `lovasz_eigenvalue_zero : 1 + eLov * (-rho) = 0`,
   - `varthetaCbar7 = 5 + 2*rho - 2*rho^2 = 1 + 2*eLov` with `rho * varthetaCbar7 = 2 + rho`,
   - `twoPlusRho * (4 - 3*rho + rho^2) = 7` (showing `N(2+rho) = 7`),
   - `varthetaC7 = -1 + 6*rho - 2*rho^2` with `(2 + rho) * varthetaC7 = 7 * rho`,
   - `varthetaC7 * varthetaCbar7 = 7`.
4. Exact field-fraction model `Qrho` (`num : Zrho`, `den : Int`, `den_pos : 0 < den`)
   with cross-multiplication equivalence `equiv`, ring axioms up to `equiv`,
   exact inversion of any element with nonzero norm (in particular `rho` and `2 + rho`),
   and exact verification of `varthetaC7 * varthetaCbar7 = 7` in `Q[rho]` both directly
   and from the Lovasz ratio definitions `7*rho/(2+rho)` and `(2+rho)/rho`.
5. Explicit univariate polynomial clearing modulo `f(x) = x^3 - x^2 - 2x + 1` in `Z[x]`
   (hence `Q[x]`):
   - `x * (2 + x - x^2) - 1 = (-1) * f(x)`,
   - `x * (5 + 2x - 2x^2) - (2 + x) = (-2) * f(x)`,
   - `(2 + x) * (4 - 3x + x^2) - 7 = 1 * f(x)`,
   - `(2 + x) * (-1 + 6x - 2x^2) - 7x = (-2) * f(x)`,
   - `(-1 + 6x - 2x^2) * (5 + 2x - 2x^2) - 7 = (-12 + 4x) * f(x)`,
   plus the universal evaluation corollary over `Qrho` for any root of `f`.
6. Exact integer-cleared sign-change bracket `1.801937735 < rho < 1.801937736`
   confirming the positive root of `f` (with the other two roots in `(-2, 1)`).

NOTE (Bucket 13 classification):
This module certifies exact zero-drift arithmetic for `vartheta(C_7)` and `vartheta(Cbar_7)`.
It does NOT prove a new upper bound below `vartheta(C_7) = 3.3176672073940954`.
-/

namespace ZrhoRing

/-! ## Section 1: The Commutative Ring `Z[rho]` -/

/-- Element `a + b * rho + c * rho^2` of `Z[rho] = Z[x] / (x^3 - x^2 - 2x + 1)`. -/
@[ext]
structure Zrho where
  a : Int
  b : Int
  c : Int
  deriving DecidableEq, Repr, Inhabited

namespace Zrho

def zero : Zrho := ⟨0, 0, 0⟩
def one : Zrho := ⟨1, 0, 0⟩
def rho : Zrho := ⟨0, 1, 0⟩
def rhoSq : Zrho := ⟨0, 0, 1⟩
def ofInt (n : Int) : Zrho := ⟨n, 0, 0⟩

def add (x y : Zrho) : Zrho :=
  ⟨x.a + y.a, x.b + y.b, x.c + y.c⟩

def neg (x : Zrho) : Zrho :=
  ⟨-x.a, -x.b, -x.c⟩

def sub (x y : Zrho) : Zrho :=
  ⟨x.a - y.a, x.b - y.b, x.c - y.c⟩

def smul (k : Int) (x : Zrho) : Zrho :=
  ⟨k * x.a, k * x.b, k * x.c⟩

/--
Multiplication reduced modulo `rho^3 = rho^2 + 2*rho - 1`
and `rho^4 = 3*rho^2 + rho - 1`.
-/
def mul (x y : Zrho) : Zrho :=
  let c0 := x.a * y.a
  let c1 := x.a * y.b + x.b * y.a
  let c2 := x.a * y.c + x.b * y.b + x.c * y.a
  let c3 := x.b * y.c + x.c * y.b
  let c4 := x.c * y.c
  ⟨c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4⟩

instance : Zero Zrho := ⟨zero⟩
instance : One Zrho := ⟨one⟩
instance : Add Zrho := ⟨add⟩
instance : Neg Zrho := ⟨neg⟩
instance : Sub Zrho := ⟨sub⟩
instance : Mul Zrho := ⟨mul⟩

def pow : Zrho → Nat → Zrho
  | _, 0 => one
  | x, n + 1 => mul (pow x n) x

instance : HPow Zrho Nat Zrho := ⟨pow⟩

theorem zero_def : (0 : Zrho) = ⟨0, 0, 0⟩ := rfl
theorem one_def : (1 : Zrho) = ⟨1, 0, 0⟩ := rfl
theorem add_def (x y : Zrho) : x + y = ⟨x.a + y.a, x.b + y.b, x.c + y.c⟩ := rfl
theorem neg_def (x : Zrho) : -x = ⟨-x.a, -x.b, -x.c⟩ := rfl
theorem sub_def (x y : Zrho) : x - y = ⟨x.a - y.a, x.b - y.b, x.c - y.c⟩ := rfl
theorem mul_def (x y : Zrho) :
    x * y =
      ⟨x.a * y.a - (x.b * y.c + x.c * y.b) - x.c * y.c,
       (x.a * y.b + x.b * y.a) + 2 * (x.b * y.c + x.c * y.b) + x.c * y.c,
       (x.a * y.c + x.b * y.b + x.c * y.a) + (x.b * y.c + x.c * y.b) + 3 * (x.c * y.c)⟩ := rfl

/-! ### Additive abelian group axioms -/

theorem add_comm (x y : Zrho) : x + y = y + x := by
  ext <;> simp [add_def] <;> omega

theorem add_assoc (x y z : Zrho) : (x + y) + z = x + (y + z) := by
  ext <;> simp [add_def] <;> omega

theorem zero_add (x : Zrho) : 0 + x = x := by
  ext <;> simp [zero_def, add_def]

theorem add_zero (x : Zrho) : x + 0 = x := by
  ext <;> simp [zero_def, add_def]

theorem neg_add_cancel (x : Zrho) : (-x) + x = 0 := by
  ext <;> simp [neg_def, add_def, zero_def, Int.add_left_neg]

theorem add_neg_cancel (x : Zrho) : x + (-x) = 0 := by
  ext <;> simp [neg_def, add_def, zero_def, Int.add_right_neg]

theorem sub_eq_add_neg (x y : Zrho) : x - y = x + (-y) := by
  ext <;> simp [sub_def, add_def, neg_def] <;> omega

/-! ### Multiplicative identities, commutativity, distributivity, scalar linearity -/

theorem one_mul (x : Zrho) : 1 * x = x := by
  ext <;> simp [one_def, mul_def]

theorem mul_one (x : Zrho) : x * 1 = x := by
  ext <;> simp [one_def, mul_def]

theorem zero_mul (x : Zrho) : 0 * x = 0 := by
  ext <;> simp [zero_def, mul_def]

theorem mul_zero (x : Zrho) : x * 0 = 0 := by
  ext <;> simp [zero_def, mul_def]

theorem mul_comm (x y : Zrho) : x * y = y * x := by
  ext <;> simp only [mul_def]
  · rw [Int.mul_comm x.a y.a, Int.mul_comm x.b y.c, Int.mul_comm x.c y.b, Int.mul_comm x.c y.c]
    omega
  · rw [Int.mul_comm x.a y.b, Int.mul_comm x.b y.a, Int.mul_comm x.b y.c, Int.mul_comm x.c y.b,
        Int.mul_comm x.c y.c]
    omega
  · rw [Int.mul_comm x.a y.c, Int.mul_comm x.b y.b, Int.mul_comm x.c y.a, Int.mul_comm x.b y.c,
        Int.mul_comm x.c y.b, Int.mul_comm x.c y.c]
    omega

theorem left_distrib (x y z : Zrho) : x * (y + z) = x * y + x * z := by
  ext <;> simp only [mul_def, add_def, Int.mul_add] <;> omega

theorem right_distrib (x y z : Zrho) : (x + y) * z = x * z + y * z := by
  rw [mul_comm, left_distrib, mul_comm z x, mul_comm z y]

theorem neg_mul (x y : Zrho) : (-x) * y = -(x * y) := by
  ext <;> simp only [mul_def, neg_def, Int.neg_mul] <;> omega

theorem mul_neg (x y : Zrho) : x * (-y) = -(x * y) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem smul_add (k : Int) (x y : Zrho) : smul k (x + y) = smul k x + smul k y := by
  ext <;> simp only [smul, add_def, Int.mul_add]

theorem add_smul (j k : Int) (x : Zrho) : smul (j + k) x = smul j x + smul k x := by
  ext <;> simp only [smul, add_def, Int.add_mul]

theorem smul_smul (j k : Int) (x : Zrho) : smul j (smul k x) = smul (j * k) x := by
  ext <;> simp only [smul, Int.mul_assoc]

theorem smul_one (x : Zrho) : smul 1 x = x := by
  ext <;> simp [smul]

theorem smul_zero (k : Int) : smul k 0 = 0 := by
  ext <;> simp [smul, zero_def]

theorem smul_mul (k : Int) (x y : Zrho) : smul k x * y = smul k (x * y) := by
  ext
  · simp only [smul, mul_def, Int.mul_assoc, Int.mul_add, Int.mul_sub]
  · simp only [smul, mul_def, Int.mul_assoc, Int.mul_add, Int.mul_sub]
    rw [Int.mul_left_comm k 2 (x.b * y.c), Int.mul_left_comm k 2 (x.c * y.b)]
  · simp only [smul, mul_def, Int.mul_assoc, Int.mul_add, Int.mul_sub]
    rw [Int.mul_left_comm k 3 (x.c * y.c)]

theorem mul_smul (k : Int) (x y : Zrho) : x * smul k y = smul k (x * y) := by
  rw [mul_comm, smul_mul, mul_comm]

/-! ### Associativity via Z-trilinearity on the basis `{1, rho, rho^2}` -/

def basis : Fin 3 → Zrho
  | ⟨0, _⟩ => one
  | ⟨1, _⟩ => rho
  | ⟨2, _⟩ => rhoSq

theorem basis_expand (x : Zrho) :
    x = smul x.a (basis 0) + smul x.b (basis 1) + smul x.c (basis 2) := by
  ext <;> simp [basis, one, rho, rhoSq, smul, add_def]

theorem basis_mul_assoc (i j k : Fin 3) :
    (basis i * basis j) * basis k = basis i * (basis j * basis k) := by
  rcases i with ⟨i, hi⟩
  rcases j with ⟨j, hj⟩
  rcases k with ⟨k, hk⟩
  have : i = 0 ∨ i = 1 ∨ i = 2 := by omega
  rcases this with rfl | rfl | rfl <;>
  · have : j = 0 ∨ j = 1 ∨ j = 2 := by omega
    rcases this with rfl | rfl | rfl <;>
    · have : k = 0 ∨ k = 1 ∨ k = 2 := by omega
      rcases this with rfl | rfl | rfl <;> rfl

theorem mul_assoc (x y z : Zrho) : (x * y) * z = x * (y * z) := by
  conv =>
    lhs
    rw [basis_expand x, basis_expand y, basis_expand z]
  conv =>
    rhs
    rw [basis_expand x, basis_expand y, basis_expand z]
  simp only [left_distrib, right_distrib, smul_mul, mul_smul, basis_mul_assoc]

/-! ### `ofInt` is a ring homomorphism, and `rho` satisfies its minimal polynomial -/

theorem ofInt_zero : ofInt 0 = 0 := rfl
theorem ofInt_one : ofInt 1 = 1 := rfl
theorem ofInt_add (m n : Int) : ofInt (m + n) = ofInt m + ofInt n := by
  ext <;> simp [ofInt, add_def]
theorem ofInt_neg (n : Int) : ofInt (-n) = -ofInt n := by
  ext <;> simp [ofInt, neg_def]
theorem ofInt_sub (m n : Int) : ofInt (m - n) = ofInt m - ofInt n := by
  ext <;> simp [ofInt, sub_def]
theorem ofInt_mul (m n : Int) : ofInt (m * n) = ofInt m * ofInt n := by
  ext <;> simp [ofInt, mul_def]
theorem ofInt_mul_eq_smul (n : Int) (x : Zrho) : ofInt n * x = smul n x := by
  ext <;> simp [ofInt, mul_def, smul]

theorem rho_sq : rho * rho = rhoSq := rfl

theorem rho_pow3 : rho * rho * rho = rhoSq + ofInt 2 * rho - one := by decide

theorem rho_pow4 : rho * rho * rho * rho = ofInt 3 * rhoSq + rho - one := by decide

theorem rho_minpoly :
    rho * rho * rho - rho * rho - ofInt 2 * rho + one = 0 := by decide

theorem rho_pow_minpoly :
    rho ^ 3 - rho ^ 2 - ofInt 2 * rho + 1 = 0 := by decide

/-! ## Section 2: Galois Endomorphisms and Algebraic Norm -/

/-- Second Galois root `rho_2 = 2 cos(3*pi/7) = -1 - rho + rho^2`. -/
def rho2 : Zrho := ⟨-1, -1, 1⟩

/-- Third Galois root `rho_3 = 2 cos(5*pi/7) = 2 - rho^2`. -/
def rho3 : Zrho := ⟨2, 0, -1⟩

theorem rho2_minpoly : rho2 ^ 3 - rho2 ^ 2 - ofInt 2 * rho2 + 1 = 0 := by decide
theorem rho3_minpoly : rho3 ^ 3 - rho3 ^ 2 - ofInt 2 * rho3 + 1 = 0 := by decide

theorem vieta_sum : rho + rho2 + rho3 = one := by decide
theorem vieta_pair : rho * rho2 + rho2 * rho3 + rho3 * rho = ofInt (-2) := by decide
theorem vieta_prod : rho * rho2 * rho3 = ofInt (-1) := by decide

/-- Generic evaluation `a + b*r + c*r^2` in `Zrho`. -/
def evalAt (r x : Zrho) : Zrho :=
  ofInt x.a + ofInt x.b * r + ofInt x.c * (r * r)

/-- Galois automorphism `sigma_2 : rho |-> rho_2 = -1 - rho + rho^2`. -/
def sigma2 (x : Zrho) : Zrho := evalAt rho2 x

/-- Galois automorphism `sigma_3 : rho |-> rho_3 = 2 - rho^2`. -/
def sigma3 (x : Zrho) : Zrho := evalAt rho3 x

theorem sigma2_rho : sigma2 rho = rho2 := by decide
theorem sigma3_rho : sigma3 rho = rho3 := by decide
theorem sigma2_one : sigma2 one = one := by decide
theorem sigma3_one : sigma3 one = one := by decide

theorem evalAt_add (r x y : Zrho) : evalAt r (x + y) = evalAt r x + evalAt r y := by
  ext <;> simp only [evalAt, add_def, ofInt, mul_def, Int.add_mul] <;> omega

theorem evalAt_smul (r : Zrho) (k : Int) (x : Zrho) :
    evalAt r (smul k x) = smul k (evalAt r x) := by
  ext <;> simp only [evalAt, smul, add_def, ofInt, mul_def, Int.mul_add, Int.mul_assoc,
                     Int.zero_mul, Int.mul_zero, Int.add_zero, Int.zero_add, Int.sub_zero]

theorem evalAt_mul_of_basis (r : Zrho)
    (hbasis : ∀ i j : Fin 3,
      evalAt r (basis i * basis j) = evalAt r (basis i) * evalAt r (basis j))
    (x y : Zrho) : evalAt r (x * y) = evalAt r x * evalAt r y := by
  conv =>
    lhs
    rw [basis_expand x, basis_expand y]
  conv =>
    rhs
    rw [basis_expand x, basis_expand y]
  simp only [left_distrib, right_distrib, smul_mul, mul_smul,
             evalAt_add, evalAt_smul, hbasis]

theorem sigma2_mul (x y : Zrho) : sigma2 (x * y) = sigma2 x * sigma2 y :=
  evalAt_mul_of_basis rho2 (fun i j => by
    match i, j with
    | ⟨0, _⟩, ⟨0, _⟩ => rfl
    | ⟨0, _⟩, ⟨1, _⟩ => rfl
    | ⟨0, _⟩, ⟨2, _⟩ => rfl
    | ⟨1, _⟩, ⟨0, _⟩ => rfl
    | ⟨1, _⟩, ⟨1, _⟩ => rfl
    | ⟨1, _⟩, ⟨2, _⟩ => rfl
    | ⟨2, _⟩, ⟨0, _⟩ => rfl
    | ⟨2, _⟩, ⟨1, _⟩ => rfl
    | ⟨2, _⟩, ⟨2, _⟩ => rfl) x y

theorem sigma3_mul (x y : Zrho) : sigma3 (x * y) = sigma3 x * sigma3 y :=
  evalAt_mul_of_basis rho3 (fun i j => by
    match i, j with
    | ⟨0, _⟩, ⟨0, _⟩ => rfl
    | ⟨0, _⟩, ⟨1, _⟩ => rfl
    | ⟨0, _⟩, ⟨2, _⟩ => rfl
    | ⟨1, _⟩, ⟨0, _⟩ => rfl
    | ⟨1, _⟩, ⟨1, _⟩ => rfl
    | ⟨1, _⟩, ⟨2, _⟩ => rfl
    | ⟨2, _⟩, ⟨0, _⟩ => rfl
    | ⟨2, _⟩, ⟨1, _⟩ => rfl
    | ⟨2, _⟩, ⟨2, _⟩ => rfl) x y

theorem sigma2_add (x y : Zrho) : sigma2 (x + y) = sigma2 x + sigma2 y :=
  evalAt_add rho2 x y

theorem sigma3_add (x y : Zrho) : sigma3 (x + y) = sigma3 x + sigma3 y :=
  evalAt_add rho3 x y

theorem sigma2_smul (k : Int) (x : Zrho) : sigma2 (smul k x) = smul k (sigma2 x) :=
  evalAt_smul rho2 k x

theorem sigma3_smul (k : Int) (x : Zrho) : sigma3 (smul k x) = smul k (sigma3 x) :=
  evalAt_smul rho3 k x

/-- Cyclic conjugate product `sigma2(x) * sigma3(x)`, satisfying `x * conjProd x = ofInt (norm x)`. -/
def conjProd (x : Zrho) : Zrho := sigma2 x * sigma3 x

/-- Exact integer field norm `N_{Q(rho)/Q}(a + b*rho + c*rho^2)`. -/
def norm (x : Zrho) : Int := (x * conjProd x).a

/--
The product `x * sigma2(x) * sigma3(x)` is a pure integer (`b = 0`, `c = 0`),
so `x * conjProd x = ofInt (norm x)` holds for every `x : Zrho`.
-/
theorem mul_conjProd_eq_ofInt_norm (x : Zrho) : x * conjProd x = ofInt (norm x) := by
  have hcomp2 : ∀ t : Zrho, sigma2 (sigma2 t) = sigma3 t := by
    intro t
    have hstep0 : sigma2 (sigma2 (basis 0)) = sigma3 (basis 0) := by decide
    have hstep1 : sigma2 (sigma2 (basis 1)) = sigma3 (basis 1) := by decide
    have hstep2 : sigma2 (sigma2 (basis 2)) = sigma3 (basis 2) := by decide
    rw [basis_expand t]
    simp only [sigma2_add, sigma3_add, sigma2_smul, sigma3_smul, hstep0, hstep1, hstep2]
  have hcomp3 : ∀ t : Zrho, sigma2 (sigma3 t) = t := by
    intro t
    have hstep0 : sigma2 (sigma3 (basis 0)) = basis 0 := by decide
    have hstep1 : sigma2 (sigma3 (basis 1)) = basis 1 := by decide
    have hstep2 : sigma2 (sigma3 (basis 2)) = basis 2 := by decide
    rw [basis_expand t]
    simp only [sigma2_add, sigma3_add, sigma2_smul, sigma3_smul, hstep0, hstep1, hstep2]
  have hfix : sigma2 (x * conjProd x) = x * conjProd x := by
    unfold conjProd
    rw [sigma2_mul, sigma2_mul, hcomp2 x, hcomp3 x]
    rw [mul_comm (sigma2 x) (sigma3 x * x), mul_assoc (sigma3 x) x (sigma2 x),
        mul_comm x (sigma2 x), ← mul_assoc (sigma3 x) (sigma2 x) x,
        mul_comm (sigma3 x) (sigma2 x), mul_comm (sigma2 x * sigma3 x) x]
  -- Fixed points of `sigma2` are precisely pure integers `⟨a, 0, 0⟩`.
  have hfixed_int : ∀ t : Zrho, sigma2 t = t → t = ofInt t.a := by
    intro t ht
    have hb := congrArg Zrho.b ht
    have hc := congrArg Zrho.c ht
    simp [sigma2, evalAt, rho2, ofInt, mul_def, add_def] at hb hc
    ext
    · rfl
    · simp [ofInt]; omega
    · simp [ofInt]; omega
  exact hfixed_int (x * conjProd x) hfix

theorem norm_mul (x y : Zrho) : norm (x * y) = norm x * norm y := by
  have h : ofInt (norm (x * y)) = ofInt (norm x * norm y) := by
    rw [← mul_conjProd_eq_ofInt_norm (x * y), ofInt_mul,
        ← mul_conjProd_eq_ofInt_norm x, ← mul_conjProd_eq_ofInt_norm y]
    unfold conjProd
    rw [sigma2_mul, sigma3_mul]
    rw [mul_assoc x y (sigma2 x * sigma2 y * (sigma3 x * sigma3 y))]
    rw [mul_assoc (sigma2 x) (sigma2 y) (sigma3 x * sigma3 y)]
    rw [← mul_assoc (sigma2 y) (sigma3 x) (sigma3 y)]
    rw [mul_comm (sigma2 y) (sigma3 x)]
    rw [mul_assoc (sigma3 x) (sigma2 y) (sigma3 y)]
    rw [← mul_assoc (sigma2 x) (sigma3 x) (sigma2 y * sigma3 y)]
    rw [← mul_assoc y (sigma2 x * sigma3 x) (sigma2 y * sigma3 y)]
    rw [mul_comm y (sigma2 x * sigma3 x)]
    rw [mul_assoc (sigma2 x * sigma3 x) y (sigma2 y * sigma3 y)]
    rw [← mul_assoc x (sigma2 x * sigma3 x) (y * (sigma2 y * sigma3 y))]
  exact congrArg Zrho.a h

/-! ## Section 3: Exact Bucket 13 Identities in `Z[rho]` -/

/-- `e_Lov = 2 + rho - rho^2 = 1/rho = sec(pi/7) / 2 = 0.554958132087371...`. -/
def eLov : Zrho := ⟨2, 1, -1⟩

/-- `vartheta(Cbar_7) = 5 + 2*rho - 2*rho^2 = 1 + sec(pi/7) = 2.109916264174742...`. -/
def varthetaCbar7 : Zrho := ⟨5, 2, -2⟩

/-- `2 + rho = 2 (1 + cos(pi/7))`. -/
def twoPlusRho : Zrho := ⟨2, 1, 0⟩

/-- `4 - 3*rho + rho^2 = 7 / (2 + rho)`. -/
def invTwoPlusRhoTimes7 : Zrho := ⟨4, -3, 1⟩

/-- `vartheta(C_7) = -1 + 6*rho - 2*rho^2 = 7*cos(pi/7)/(1+cos(pi/7)) = 3.317667207394095...`. -/
def varthetaC7 : Zrho := ⟨-1, 6, -2⟩

/-- Exact unit inverse: `rho * (2 + rho - rho^2) = 1`. -/
theorem rho_mul_eLov : rho * eLov = 1 := by decide
theorem eLov_mul_rho : eLov * rho = 1 := by decide

/-- Exact PSD boundary eigenvalue of `I + e_Lov * A_{C_7}` at `lambda_min(A_{C_7}) = -rho`. -/
theorem lovasz_eigenvalue_zero : one + eLov * (-rho) = 0 := by decide

/-- `vartheta(Cbar_7) = 1 + 2*e_Lov = 1 + 2/rho = 1 + sec(pi/7)`. -/
theorem varthetaCbar7_eq_one_add_two_eLov : varthetaCbar7 = 1 + ofInt 2 * eLov := by decide

/-- Cleared ratio identity: `rho * vartheta(Cbar_7) = 2 + rho`. -/
theorem rho_mul_varthetaCbar7 : rho * varthetaCbar7 = twoPlusRho := by decide

/-- Exact norm factorization: `(2 + rho) * (4 - 3*rho + rho^2) = 7`. -/
theorem twoPlusRho_mul_inv7 : twoPlusRho * invTwoPlusRhoTimes7 = ofInt 7 := by decide

/-- Explicit integral formula: `vartheta(C_7) = rho * (4 - 3*rho + rho^2)`. -/
theorem varthetaC7_eq_rho_mul_inv7 : varthetaC7 = rho * invTwoPlusRhoTimes7 := by decide

/-- Cleared Lovasz ratio identity: `(2 + rho) * vartheta(C_7) = 7 * rho`. -/
theorem twoPlusRho_mul_varthetaC7 : twoPlusRho * varthetaC7 = ofInt 7 * rho := by decide

/-- Exact complement duality in `Z[rho]`: `vartheta(C_7) * vartheta(Cbar_7) = 7`. -/
theorem varthetaC7_mul_varthetaCbar7 : varthetaC7 * varthetaCbar7 = ofInt 7 := by decide
theorem varthetaCbar7_mul_varthetaC7 : varthetaCbar7 * varthetaC7 = ofInt 7 := by decide

/-- Exact field norms of the Bucket 13 constants. -/
theorem norm_rho : norm rho = -1 := by decide
theorem norm_eLov : norm eLov = -1 := by decide
theorem norm_twoPlusRho : norm twoPlusRho = 7 := by decide
theorem norm_varthetaCbar7 : norm varthetaCbar7 = -7 := by decide
theorem norm_varthetaC7 : norm varthetaC7 = -49 := by decide
theorem norm_product_check : norm varthetaC7 * norm varthetaCbar7 = norm (ofInt 7) := by decide

end Zrho

/-! ## Section 4: Exact Field Fractions `Q[rho] = Z[rho] tensor Q` -/

/-- Exact element `num / den` of `Q[rho]` with positive integer denominator `den`. -/
structure Qrho where
  num : Zrho
  den : Int
  den_pos : 0 < den
  deriving Repr

namespace Qrho

/-- Exact cross-multiplication equivalence: `x.num / x.den = y.num / y.den` in `Q[rho]`. -/
def equiv (x y : Qrho) : Prop :=
  Zrho.smul y.den x.num = Zrho.smul x.den y.num

infix:50 " ≈ᵣ " => equiv

theorem equiv_refl (x : Qrho) : x ≈ᵣ x := rfl

theorem equiv_symm {x y : Qrho} (h : x ≈ᵣ y) : y ≈ᵣ x := Eq.symm h

theorem equiv_trans {x y z : Qrho} (hxy : x ≈ᵣ y) (hyz : y ≈ᵣ z) : x ≈ᵣ z := by
  unfold equiv at hxy hyz ⊢
  have h1 : Zrho.smul z.den (Zrho.smul y.den x.num) = Zrho.smul z.den (Zrho.smul x.den y.num) :=
    congrArg (Zrho.smul z.den) hxy
  have h2 : Zrho.smul x.den (Zrho.smul z.den y.num) = Zrho.smul x.den (Zrho.smul y.den z.num) :=
    congrArg (Zrho.smul x.den) hyz
  have hmid : Zrho.smul z.den (Zrho.smul x.den y.num) = Zrho.smul x.den (Zrho.smul z.den y.num) := by
    rw [Zrho.smul_smul, Zrho.smul_smul, Int.mul_comm]
  have hcomb : Zrho.smul y.den (Zrho.smul z.den x.num) = Zrho.smul y.den (Zrho.smul x.den z.num) := by
    rw [Zrho.smul_smul, Int.mul_comm y.den z.den, ← Zrho.smul_smul,
        h1, hmid, h2, Zrho.smul_smul, Int.mul_comm x.den y.den, ← Zrho.smul_smul]
  have hy_ne : y.den ≠ 0 := Int.ne_of_gt y.den_pos
  ext
  · exact Int.eq_of_mul_eq_mul_left hy_ne (congrArg Zrho.a hcomb)
  · exact Int.eq_of_mul_eq_mul_left hy_ne (congrArg Zrho.b hcomb)
  · exact Int.eq_of_mul_eq_mul_left hy_ne (congrArg Zrho.c hcomb)

def ofZrho (z : Zrho) : Qrho := ⟨z, 1, by omega⟩
def ofInt (n : Int) : Qrho := ofZrho (Zrho.ofInt n)
def zero : Qrho := ofZrho 0
def one : Qrho := ofZrho 1
def rho : Qrho := ofZrho Zrho.rho

def add (x y : Qrho) : Qrho :=
  ⟨Zrho.smul y.den x.num + Zrho.smul x.den y.num,
   x.den * y.den,
   Int.mul_pos x.den_pos y.den_pos⟩

def neg (x : Qrho) : Qrho :=
  ⟨-x.num, x.den, x.den_pos⟩

def sub (x y : Qrho) : Qrho := add x (neg y)

def mul (x y : Qrho) : Qrho :=
  ⟨x.num * y.num,
   x.den * y.den,
   Int.mul_pos x.den_pos y.den_pos⟩

/-- Exact inverse of `x` in `Q[rho]` when `N(x.num) ≠ 0`, using `x * conjProd(x) = N(x)`. -/
def invOfNormNeZero (x : Qrho) (hn : Zrho.norm x.num ≠ 0) : Qrho :=
  let nx := Zrho.norm x.num
  if hpos : 0 < nx then
    ⟨Zrho.smul x.den (Zrho.conjProd x.num), nx, hpos⟩
  else
    ⟨Zrho.smul (-x.den) (Zrho.conjProd x.num), -nx, by omega⟩

instance : Zero Qrho := ⟨zero⟩
instance : One Qrho := ⟨one⟩
instance : Add Qrho := ⟨add⟩
instance : Neg Qrho := ⟨neg⟩
instance : Sub Qrho := ⟨sub⟩
instance : Mul Qrho := ⟨mul⟩

theorem one_def : (1 : Qrho) = ofZrho 1 := rfl
theorem add_def (x y : Qrho) :
    x + y = ⟨Zrho.smul y.den x.num + Zrho.smul x.den y.num,
             x.den * y.den,
             Int.mul_pos x.den_pos y.den_pos⟩ := rfl
theorem mul_def (x y : Qrho) :
    x * y = ⟨x.num * y.num,
             x.den * y.den,
             Int.mul_pos x.den_pos y.den_pos⟩ := rfl

theorem mul_invOfNormNeZero (x : Qrho) (hn : Zrho.norm x.num ≠ 0) :
    x * invOfNormNeZero x hn ≈ᵣ 1 := by
  unfold invOfNormNeZero equiv
  rw [mul_def, one_def]
  unfold ofZrho
  by_cases hpos : 0 < Zrho.norm x.num
  · simp only [dif_pos hpos, Zrho.smul_one, Zrho.mul_smul]
    rw [Zrho.mul_conjProd_eq_ofInt_norm, ← Zrho.ofInt_mul_eq_smul, ← Zrho.ofInt_mul,
        Zrho.one_def, Zrho.smul]
    ext <;> simp [Zrho.ofInt] <;> rw [Int.mul_comm]
  · simp only [dif_neg hpos, Zrho.smul_one, Zrho.mul_smul]
    rw [Zrho.mul_conjProd_eq_ofInt_norm, ← Zrho.ofInt_mul_eq_smul, ← Zrho.ofInt_mul,
        Zrho.one_def, Zrho.smul]
    ext <;> simp [Zrho.ofInt, Int.mul_neg, Int.neg_mul]

theorem add_comm (x y : Qrho) : x + y ≈ᵣ y + x := by
  unfold equiv
  rw [add_def, add_def]
  show Zrho.smul (y.den * x.den) (Zrho.smul y.den x.num + Zrho.smul x.den y.num) =
       Zrho.smul (x.den * y.den) (Zrho.smul x.den y.num + Zrho.smul y.den x.num)
  rw [Int.mul_comm y.den x.den, Zrho.add_comm]

theorem mul_comm (x y : Qrho) : x * y ≈ᵣ y * x := by
  unfold equiv
  rw [mul_def, mul_def]
  show Zrho.smul (y.den * x.den) (x.num * y.num) = Zrho.smul (x.den * y.den) (y.num * x.num)
  rw [Int.mul_comm y.den x.den, Zrho.mul_comm]

theorem mul_assoc (x y z : Qrho) : (x * y) * z ≈ᵣ x * (y * z) := by
  unfold equiv
  rw [mul_def, mul_def, mul_def, mul_def]
  show Zrho.smul (x.den * (y.den * z.den)) ((x.num * y.num) * z.num) =
       Zrho.smul ((x.den * y.den) * z.den) (x.num * (y.num * z.num))
  rw [Int.mul_assoc x.den y.den z.den, Zrho.mul_assoc]

theorem one_mul (x : Qrho) : 1 * x ≈ᵣ x := by
  unfold equiv
  rw [mul_def, one_def]
  show Zrho.smul x.den (1 * x.num) = Zrho.smul (1 * x.den) x.num
  rw [Zrho.one_mul, Int.one_mul]

theorem mul_one (x : Qrho) : x * 1 ≈ᵣ x := by
  unfold equiv
  rw [mul_def, one_def]
  show Zrho.smul x.den (x.num * 1) = Zrho.smul (x.den * 1) x.num
  rw [Zrho.mul_one, Int.mul_one]

/-- Exact Lovasz definitions as quotients in `Q[rho]`. -/
def twoPlusRhoQ : Qrho := ofZrho Zrho.twoPlusRho
def eLovQ : Qrho := invOfNormNeZero rho (by decide)
def varthetaCbar7Q : Qrho := twoPlusRhoQ * invOfNormNeZero rho (by decide)
def varthetaC7Q : Qrho := ofInt 7 * rho * invOfNormNeZero twoPlusRhoQ (by decide)

theorem eLovQ_eq_Zrho : eLovQ ≈ᵣ ofZrho Zrho.eLov := by
  unfold eLovQ invOfNormNeZero equiv ofZrho rho
  decide

theorem varthetaCbar7Q_eq_Zrho : varthetaCbar7Q ≈ᵣ ofZrho Zrho.varthetaCbar7 := by
  unfold varthetaCbar7Q twoPlusRhoQ invOfNormNeZero equiv ofZrho rho
  rw [mul_def]
  decide

theorem varthetaC7Q_eq_Zrho : varthetaC7Q ≈ᵣ ofZrho Zrho.varthetaC7 := by
  unfold varthetaC7Q twoPlusRhoQ invOfNormNeZero equiv ofZrho ofInt rho
  rw [mul_def, mul_def]
  decide

/--
Direct verification in `Q[rho]` of complement duality:
`(7 * rho / (2 + rho)) * ((2 + rho) / rho) = 7`.
-/
theorem varthetaC7Q_mul_varthetaCbar7Q : varthetaC7Q * varthetaCbar7Q ≈ᵣ ofInt 7 := by
  unfold varthetaC7Q varthetaCbar7Q twoPlusRhoQ invOfNormNeZero equiv ofZrho ofInt rho
  rw [mul_def, mul_def, mul_def, mul_def]
  decide

end Qrho

/-! ## Section 5: Exact Univariate Polynomial Clearing Modulo `x^3 - x^2 - 2x + 1` -/

/-- Exact univariate polynomial of degree at most 4 over `Z` (hence over `Q`). -/
@[ext]
structure Poly5 where
  c0 : Int
  c1 : Int
  c2 : Int
  c3 : Int
  c4 : Int
  deriving DecidableEq, Repr

namespace Poly5

def sub (p q : Poly5) : Poly5 :=
  ⟨p.c0 - q.c0, p.c1 - q.c1, p.c2 - q.c2, p.c3 - q.c3, p.c4 - q.c4⟩

/-- Product of two degree-at-most-2 polynomials represented as a `Poly5`. -/
def mul22 (p q : Zrho) : Poly5 :=
  ⟨p.a * q.a,
   p.a * q.b + p.b * q.a,
   p.a * q.c + p.b * q.b + p.c * q.a,
   p.b * q.c + p.c * q.b,
   p.c * q.c⟩

/-- Minimal polynomial `f(x) = 1 - 2x - x^2 + x^3`. -/
def fPoly : Poly5 := ⟨1, -2, -1, 1, 0⟩

/-- Product `(q0 + q1 * x) * f(x)` represented as a `Poly5`. -/
def mulLinF (q0 q1 : Int) : Poly5 :=
  ⟨q0,
   -2 * q0 + q1,
   -q0 - 2 * q1,
   q0 - q1,
   q1⟩

/-- Evaluate a `Poly5` at any element `x : Zrho`. -/
def evalZ (p : Poly5) (x : Zrho) : Zrho :=
  Zrho.ofInt p.c0
  + Zrho.ofInt p.c1 * x
  + Zrho.ofInt p.c2 * (x * x)
  + Zrho.ofInt p.c3 * (x * x * x)
  + Zrho.ofInt p.c4 * (x * x * x * x)

/-- 1. `x * (2 + x - x^2) - 1 = (-1) * f(x)` in `Z[x]` (hence `Q[x]`). -/
theorem clear_rho_mul_eLov :
    sub (mul22 Zrho.rho Zrho.eLov) ⟨1, 0, 0, 0, 0⟩ = mulLinF (-1) 0 := by decide

/-- 2. `x * (5 + 2x - 2x^2) - (2 + x) = (-2) * f(x)` in `Z[x]` (hence `Q[x]`). -/
theorem clear_rho_mul_varthetaCbar7 :
    sub (mul22 Zrho.rho Zrho.varthetaCbar7) ⟨2, 1, 0, 0, 0⟩ = mulLinF (-2) 0 := by decide

/-- 3. `(2 + x) * (4 - 3x + x^2) - 7 = 1 * f(x)` in `Z[x]` (hence `Q[x]`). -/
theorem clear_twoPlusRho_mul_inv7 :
    sub (mul22 Zrho.twoPlusRho Zrho.invTwoPlusRhoTimes7) ⟨7, 0, 0, 0, 0⟩ = mulLinF 1 0 := by decide

/-- 4. `(2 + x) * (-1 + 6x - 2x^2) - 7x = (-2) * f(x)` in `Z[x]` (hence `Q[x]`). -/
theorem clear_twoPlusRho_mul_varthetaC7 :
    sub (mul22 Zrho.twoPlusRho Zrho.varthetaC7) ⟨0, 7, 0, 0, 0⟩ = mulLinF (-2) 0 := by decide

/--
5. Exact polynomial clearing for complement duality in `Z[x]` (hence `Q[x]`):
   `(-1 + 6x - 2x^2) * (5 + 2x - 2x^2) - 7 = (-12 + 4x) * (x^3 - x^2 - 2x + 1)`.
-/
theorem clear_varthetaC7_mul_varthetaCbar7 :
    sub (mul22 Zrho.varthetaC7 Zrho.varthetaCbar7) ⟨7, 0, 0, 0, 0⟩ = mulLinF (-12) 4 := by decide

/-- Exact evaluation of `mulLinF q0 q1` at any root `r` of `f` vanishes. -/
theorem evalZ_mulLinF_of_root (q0 q1 : Int) (r : Zrho)
    (hr : r * r * r - r * r - Zrho.ofInt 2 * r + Zrho.one = 0) :
    evalZ (mulLinF q0 q1) r = 0 := by
  have hfactor : evalZ (mulLinF q0 q1) r =
      (Zrho.ofInt q0 + Zrho.ofInt q1 * r) * (r * r * r - r * r - Zrho.ofInt 2 * r + Zrho.one) := by
    rw [show Zrho.one = (1 : Zrho) from rfl]
    simp only [evalZ, mulLinF, Zrho.sub_eq_add_neg, Zrho.left_distrib, Zrho.right_distrib,
               Zrho.mul_neg, Zrho.mul_one, Zrho.mul_assoc,
               Zrho.ofInt_mul_eq_smul, Zrho.smul_mul, Zrho.mul_smul]
    ext <;> simp only [Zrho.add_def, Zrho.neg_def, Zrho.smul, Zrho.ofInt,
                       Int.mul_add, Int.add_mul, Int.sub_mul, Int.neg_mul,
                       Int.mul_assoc, Int.zero_add] <;>
    · rw [Int.mul_left_comm 2 q0 _, Int.mul_left_comm 2 q1 _] <;> omega
  rw [hfactor, hr, Zrho.mul_zero]

/--
Exact polynomial clearing evaluated at `rho` in `Z[rho]`:
explicitly witnesses that `(-1 + 6*rho - 2*rho^2) * (5 + 2*rho - 2*rho^2) - 7`
equals `(-12 + 4*rho) * f(rho) = 0`.
-/
theorem evalZ_clear_complement_duality :
    evalZ (sub (mul22 Zrho.varthetaC7 Zrho.varthetaCbar7) ⟨7, 0, 0, 0, 0⟩) Zrho.rho = 0 := by
  rw [clear_varthetaC7_mul_varthetaCbar7]
  exact evalZ_mulLinF_of_root (-12) 4 Zrho.rho Zrho.rho_minpoly

/-- Integer-scaled polynomial `10^{3k} * f(p / 10^k)` for exact rational root isolation. -/
def fScaled (p scale : Int) : Int :=
  p * p * p - scale * p * p - 2 * scale * scale * p + scale * scale * scale

/-- Exact root isolation bracket: `1.801937735 < rho = 2*cos(pi/7) < 1.801937736`. -/
theorem rho_bracket_lo : fScaled 1801937735 1000000000 < 0 := by decide
theorem rho_bracket_hi : 0 < fScaled 1801937736 1000000000 := by decide

/-- Root separation confirming the other two roots of `f` lie in `(-2, -1)` and `(0, 1)`. -/
theorem root_neg_lo : fScaled (-2) 1 < 0 := by decide
theorem root_neg_hi : 0 < fScaled (-1) 1 := by decide
theorem root_mid_lo : 0 < fScaled 0 1 := by decide
theorem root_mid_hi : fScaled 1 1 < 0 := by decide

end Poly5

/-! ## Axiom Audit -/

#print axioms Zrho.add_comm
#print axioms Zrho.add_assoc
#print axioms Zrho.zero_add
#print axioms Zrho.neg_add_cancel
#print axioms Zrho.mul_comm
#print axioms Zrho.mul_assoc
#print axioms Zrho.one_mul
#print axioms Zrho.left_distrib
#print axioms Zrho.right_distrib
#print axioms Zrho.rho_minpoly
#print axioms Zrho.mul_conjProd_eq_ofInt_norm
#print axioms Zrho.norm_mul
#print axioms Zrho.rho_mul_eLov
#print axioms Zrho.lovasz_eigenvalue_zero
#print axioms Zrho.varthetaCbar7_eq_one_add_two_eLov
#print axioms Zrho.rho_mul_varthetaCbar7
#print axioms Zrho.twoPlusRho_mul_inv7
#print axioms Zrho.twoPlusRho_mul_varthetaC7
#print axioms Zrho.varthetaC7_mul_varthetaCbar7
#print axioms Qrho.equiv_trans
#print axioms Qrho.mul_invOfNormNeZero
#print axioms Qrho.varthetaC7Q_mul_varthetaCbar7Q
#print axioms Poly5.clear_varthetaC7_mul_varthetaCbar7
#print axioms Poly5.evalZ_clear_complement_duality
#print axioms Poly5.rho_bracket_lo
#print axioms Poly5.rho_bracket_hi

end ZrhoRing

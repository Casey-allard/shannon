/-!
# `Species2V8Verifier.lean` — Standalone Pure Lean 4.32.2 Gate v8 Species 2 Rational Verifier

Zero external imports (Lean 4.32.2 `Init` only). Zero Mathlib, zero `sorry`,
zero `admit`, zero `native_decide`, zero custom axioms.

Formalizes **all 19 Gate v8 Species 2 graph keys** and **all 37 inequality
predicates** from `checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v8"`)
over self-contained exact arbitrary-precision rationals (`ExactRat`):

- **19 Species 2 keys (`Species2Key`, `Species2Cert`):**
  `K_2`, `Kbar_2`, `Kbar_3`, `Kbar_4`, `P3`, `C4`, `P6`, `C9`, `Cbar9`, `C13`,
  `Pet`, `Petbar`, `C5`, `C7`, `Cbar7`, `C5_sq`, `C7_sq`, `C9_sq`, `C7_x_Cbar7`.
- **18 lower-bound / validity checks (zero floating-point slack):**
  - `gate0.known_lower_bound`: `C7 ≥ 3258840066218353/10^15`, `K_2 ≥ 1`,
    `C5_sq ≥ 5`, `C7_sq ≥ 10`, `C7_x_Cbar7 ≥ 7`, `P3 ≥ 2`, `C4 ≥ 2`, `P6 ≥ 3`,
    `C9 ≥ √18` (`0 ≤ C9 ∧ 18 ≤ C9²`), `Cbar9 ≥ 2`, `C9_sq ≥ 18`,
    `C13 ≥ √39` (`0 ≤ C13 ∧ 39 ≤ C13²`), `Pet ≥ 4`, `Petbar ≥ 2`.
  - `gate1.validity`: `Kbar_2 ≥ 2`, `Kbar_3 ≥ 3`, `Kbar_4 ≥ 4`.
  - `gate2.C5`: `C5 ≥ √5` (`0 ≤ C5 ∧ 5 ≤ C5²`).
- **10 co-homomorphism monotonicities (exact):**
  `Cbar7 ≤ C5`, `C5 ≤ C7`, `K_2 ≤ Cbar9`, `Cbar9 ≤ Cbar7`, `C7 ≤ C9`,
  `C7 ≤ Pet`, `P3 ≤ Kbar_2`, `C4 ≤ Kbar_2`, `P6 ≤ Kbar_3`, `P6 ≤ C7`.
- **4 submultiplicativity checks (exact):**
  `C5_sq ≤ C5²`, `C7_sq ≤ C7²`, `C9_sq ≤ C9²`, `C7_x_Cbar7 ≤ C7 * Cbar7`.
- **2 Gate 3 strict-threshold checks (rigorous cubic-minimal-polynomial bracket):**
  - `varthetaC7Lo = 33176672073940953 / 10^16 < ϑ(C₇) < 33176672073940954 / 10^16 = varthetaC7Hi`
    (bracket verified on `p(x) = x³ + 7x² - 49x + 49`).
  - `varthetaC7CompLo = 21099162641747423 / 10^16 < ϑ(C̄₇) < 21099162641747424 / 10^16 = varthetaC7CompHi`
    (bracket verified on `q(x) = x³ - 7x² + 7x + 7`).
  - Gate v8 `10⁻⁹` relative margin enforced soundly via
    `C7 < varthetaC7Lo - (1/10⁹) * varthetaC7Hi` and
    `Cbar7 > varthetaC7CompHi + (1/10⁹) * varthetaC7CompHi`.
- **3 complement dualities (exact):**
  `C7 * Cbar7 ≥ 7`, `C9 * Cbar9 ≥ 9`, `Pet * Petbar ≥ 10`.

**Tolerance honesty note:** Unlike `verify_candidate.py` (which uses float64
tolerances `1e-14`, `1e-12`, and `1e-9` on non-strict inequalities), this Lean
verifier enforces **exact zero-slack rational inequalities** on all bounds,
monotonicities, submultiplicativities, and dualities, and sound rational
brackets for `ϑ(C₇)` and `ϑ(C̄₇)` accurate to `10⁻¹⁶`.

**Fixture honesty note:** `samplePassCert` and `slackPassCert` below are
**synthetic unit-test fixtures** verifying that the verifier accepts admissible
inputs. They are **not** mathematical graph functionals or tournament candidates.
-/

namespace Species2V8Verifier

/-! ## 1. Self-Contained Exact Rational Arithmetic (`ExactRat`) -/

/-- Exact rational `num / den` with strictly positive denominator `den > 0`.
Setoid-free: equality up to value is exact cross-multiplication `equiv`. -/
structure ExactRat where
  num : Int
  den : Nat
  den_pos : 0 < den
deriving Repr

namespace ExactRat

/-- Denominator cast to `Int`. -/
def denInt (a : ExactRat) : Int := Int.ofNat a.den

theorem denInt_pos (a : ExactRat) : (0 : Int) < a.denInt := by
  unfold denInt
  exact Int.natCast_pos.mpr a.den_pos

theorem denInt_nonneg (a : ExactRat) : (0 : Int) ≤ a.denInt :=
  Int.le_of_lt a.denInt_pos

theorem denInt_ne_zero (a : ExactRat) : a.denInt ≠ 0 :=
  Int.ne_of_gt a.denInt_pos

/-- Construct `n / d` from `Int` numerator and `Nat` denominator with proof `0 < d`. -/
def mkRat (n : Int) (d : Nat) (hd : 0 < d := by decide) : ExactRat :=
  ⟨n, d, hd⟩

/-- Construct `a / b` from natural numbers with proof `0 < b`. -/
def ofNatPair (a b : Nat) (hb : 0 < b := by decide) : ExactRat :=
  ⟨Int.ofNat a, b, hb⟩

/-- Embed a `Nat` as an exact rational. -/
def ofNat (n : Nat) : ExactRat :=
  ⟨Int.ofNat n, 1, Nat.zero_lt_one⟩

/-- Embed an `Int` as an exact rational. -/
def ofInt (n : Int) : ExactRat :=
  ⟨n, 1, Nat.zero_lt_one⟩

instance : OfNat ExactRat n := ⟨ofNat n⟩

def add (a b : ExactRat) : ExactRat :=
  ⟨a.num * b.denInt + b.num * a.denInt, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def neg (a : ExactRat) : ExactRat :=
  ⟨-a.num, a.den, a.den_pos⟩

def sub (a b : ExactRat) : ExactRat :=
  add a (neg b)

def mul (a b : ExactRat) : ExactRat :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def sq (a : ExactRat) : ExactRat := mul a a

def cube (a : ExactRat) : ExactRat := mul (mul a a) a

instance : Add ExactRat := ⟨add⟩
instance : Neg ExactRat := ⟨neg⟩
instance : Sub ExactRat := ⟨sub⟩
instance : Mul ExactRat := ⟨mul⟩

/-- Exact value equivalence via cross-multiplication. -/
def equiv (a b : ExactRat) : Prop :=
  a.num * b.denInt = b.num * a.denInt

/-- Exact rational `≤` via cross-multiplication (sound since `den > 0`). -/
def le (a b : ExactRat) : Prop :=
  a.num * b.denInt ≤ b.num * a.denInt

/-- Exact rational `<` via cross-multiplication (sound since `den > 0`). -/
def lt (a b : ExactRat) : Prop :=
  a.num * b.denInt < b.num * a.denInt

infixl:50 " ≈q " => equiv
infixl:50 " ≤q " => le
infixl:50 " <q " => lt

instance instDecidableEquiv (a b : ExactRat) : Decidable (a ≈q b) :=
  inferInstanceAs (Decidable (a.num * b.denInt = b.num * a.denInt))

instance instDecidableLe (a b : ExactRat) : Decidable (a ≤q b) :=
  inferInstanceAs (Decidable (a.num * b.denInt ≤ b.num * a.denInt))

instance instDecidableLt (a b : ExactRat) : Decidable (a <q b) :=
  inferInstanceAs (Decidable (a.num * b.denInt < b.num * a.denInt))

/-- Exact Boolean comparisons. -/
def leB (a b : ExactRat) : Bool := decide (a ≤q b)
def ltB (a b : ExactRat) : Bool := decide (a <q b)
def eqB (a b : ExactRat) : Bool := decide (a ≈q b)

@[simp] theorem leB_eq_true (a b : ExactRat) : leB a b = true ↔ a ≤q b := decide_eq_true_iff
@[simp] theorem ltB_eq_true (a b : ExactRat) : ltB a b = true ↔ a <q b := decide_eq_true_iff
@[simp] theorem eqB_eq_true (a b : ExactRat) : eqB a b = true ↔ a ≈q b := decide_eq_true_iff

@[simp] theorem num_add (a b : ExactRat) : (a + b).num = a.num * b.denInt + b.num * a.denInt := rfl
@[simp] theorem denInt_add (a b : ExactRat) : (a + b).denInt = a.denInt * b.denInt := by
  change Int.ofNat (a.den * b.den) = Int.ofNat a.den * Int.ofNat b.den
  exact Int.natCast_mul a.den b.den

@[simp] theorem num_mul (a b : ExactRat) : (a * b).num = a.num * b.num := rfl
@[simp] theorem denInt_mul (a b : ExactRat) : (a * b).denInt = a.denInt * b.denInt := by
  change Int.ofNat (a.den * b.den) = Int.ofNat a.den * Int.ofNat b.den
  exact Int.natCast_mul a.den b.den

@[simp] theorem num_zero : (0 : ExactRat).num = 0 := rfl
@[simp] theorem denInt_zero : (0 : ExactRat).denInt = 1 := rfl
@[simp] theorem num_ofNat (n : Nat) : (ofNat n).num = Int.ofNat n := rfl
@[simp] theorem denInt_ofNat (n : Nat) : (ofNat n).denInt = 1 := rfl

theorem le_refl (a : ExactRat) : a ≤q a := Int.le_refl _
theorem le_of_lt {a b : ExactRat} (h : a <q b) : a ≤q b := Int.le_of_lt h
theorem lt_of_le_of_lt {a b c : ExactRat} (hab : a ≤q b) (hbc : b <q c) : a <q c := by
  have hb_pos : (0 : Int) < b.denInt := b.denInt_pos
  have h1 : a.num * b.denInt * c.denInt ≤ b.num * a.denInt * c.denInt :=
    Int.mul_le_mul_of_nonneg_right hab c.denInt_nonneg
  have h2 : b.num * c.denInt * a.denInt < c.num * b.denInt * a.denInt :=
    Int.mul_lt_mul_of_pos_right hbc a.denInt_pos
  have hmid : b.num * a.denInt * c.denInt = b.num * c.denInt * a.denInt := by
    rw [Int.mul_assoc, Int.mul_comm a.denInt c.denInt, ← Int.mul_assoc]
  have h3 : a.num * c.denInt * b.denInt < c.num * a.denInt * b.denInt := by
    calc
      a.num * c.denInt * b.denInt = a.num * b.denInt * c.denInt := by
        rw [Int.mul_assoc, Int.mul_comm c.denInt b.denInt, ← Int.mul_assoc]
      _ ≤ b.num * a.denInt * c.denInt := h1
      _ = b.num * c.denInt * a.denInt := hmid
      _ < c.num * b.denInt * a.denInt := h2
      _ = c.num * a.denInt * b.denInt := by
        rw [Int.mul_assoc, Int.mul_comm b.denInt a.denInt, ← Int.mul_assoc]
  exact Int.lt_of_mul_lt_mul_right h3 (Int.le_of_lt hb_pos)

theorem lt_of_lt_of_le {a b c : ExactRat} (hab : a <q b) (hbc : b ≤q c) : a <q c := by
  have hb_pos : (0 : Int) < b.denInt := b.denInt_pos
  have h1 : a.num * b.denInt * c.denInt < b.num * a.denInt * c.denInt :=
    Int.mul_lt_mul_of_pos_right hab c.denInt_pos
  have h2 : b.num * c.denInt * a.denInt ≤ c.num * b.denInt * a.denInt :=
    Int.mul_le_mul_of_nonneg_right hbc a.denInt_nonneg
  have hmid : b.num * a.denInt * c.denInt = b.num * c.denInt * a.denInt := by
    rw [Int.mul_assoc, Int.mul_comm a.denInt c.denInt, ← Int.mul_assoc]
  have h3 : a.num * c.denInt * b.denInt < c.num * a.denInt * b.denInt := by
    calc
      a.num * c.denInt * b.denInt = a.num * b.denInt * c.denInt := by
        rw [Int.mul_assoc, Int.mul_comm c.denInt b.denInt, ← Int.mul_assoc]
      _ < b.num * a.denInt * c.denInt := h1
      _ = b.num * c.denInt * a.denInt := hmid
      _ ≤ c.num * b.denInt * a.denInt := h2
      _ = c.num * a.denInt * b.denInt := by
        rw [Int.mul_assoc, Int.mul_comm b.denInt a.denInt, ← Int.mul_assoc]
  exact Int.lt_of_mul_lt_mul_right h3 (Int.le_of_lt hb_pos)

theorem lt_trans {a b c : ExactRat} (hab : a <q b) (hbc : b <q c) : a <q c :=
  lt_of_lt_of_le hab (le_of_lt hbc)

theorem le_trans {a b c : ExactRat} (hab : a ≤q b) (hbc : b ≤q c) : a ≤q c := by
  have hb_pos : (0 : Int) < b.denInt := b.denInt_pos
  have h1 : a.num * b.denInt * c.denInt ≤ b.num * a.denInt * c.denInt :=
    Int.mul_le_mul_of_nonneg_right hab c.denInt_nonneg
  have h2 : b.num * c.denInt * a.denInt ≤ c.num * b.denInt * a.denInt :=
    Int.mul_le_mul_of_nonneg_right hbc a.denInt_nonneg
  have hmid : b.num * a.denInt * c.denInt = b.num * c.denInt * a.denInt := by
    rw [Int.mul_assoc, Int.mul_comm a.denInt c.denInt, ← Int.mul_assoc]
  have h3 : a.num * c.denInt * b.denInt ≤ c.num * a.denInt * b.denInt := by
    calc
      a.num * c.denInt * b.denInt = a.num * b.denInt * c.denInt := by
        rw [Int.mul_assoc, Int.mul_comm c.denInt b.denInt, ← Int.mul_assoc]
      _ ≤ b.num * a.denInt * c.denInt := h1
      _ = b.num * c.denInt * a.denInt := hmid
      _ ≤ c.num * b.denInt * a.denInt := h2
      _ = c.num * a.denInt * b.denInt := by
        rw [Int.mul_assoc, Int.mul_comm b.denInt a.denInt, ← Int.mul_assoc]
  exact Int.le_of_mul_le_mul_right h3 hb_pos

theorem nonneg_iff (a : ExactRat) : (0 : ExactRat) ≤q a ↔ 0 ≤ a.num := by
  unfold le; simp

theorem pos_iff (a : ExactRat) : (0 : ExactRat) <q a ↔ 0 < a.num := by
  unfold lt; simp

theorem mul_comm (a b : ExactRat) : a * b ≈q b * a := by
  unfold equiv
  simp only [num_mul, denInt_mul]
  rw [Int.mul_comm a.num b.num, Int.mul_comm a.denInt b.denInt]

theorem le_of_equiv {a b : ExactRat} (h : a ≈q b) : a ≤q b := by
  unfold le; rw [h]; exact Int.le_refl _

theorem mul_le_mul_of_nonneg_left {a b c : ExactRat} (hc : (0 : ExactRat) ≤q c) (hab : a ≤q b) :
    c * a ≤q c * b := by
  unfold le at hc hab ⊢
  simp only [num_mul, denInt_mul, num_zero, denInt_zero, Int.zero_mul, Int.mul_one] at hc hab ⊢
  have hmul : (c.num * c.denInt) * (a.num * b.denInt) ≤ (c.num * c.denInt) * (b.num * a.denInt) :=
    Int.mul_le_mul_of_nonneg_left hab (Int.mul_nonneg hc c.denInt_nonneg)
  calc
    c.num * a.num * (c.denInt * b.denInt) = c.num * (a.num * (c.denInt * b.denInt)) := Int.mul_assoc _ _ _
    _ = c.num * (c.denInt * (a.num * b.denInt)) := by rw [Int.mul_left_comm a.num c.denInt b.denInt]
    _ = (c.num * c.denInt) * (a.num * b.denInt) := (Int.mul_assoc _ _ _).symm
    _ ≤ (c.num * c.denInt) * (b.num * a.denInt) := hmul
    _ = c.num * (c.denInt * (b.num * a.denInt)) := Int.mul_assoc _ _ _
    _ = c.num * (b.num * (c.denInt * a.denInt)) := by rw [Int.mul_left_comm c.denInt b.num a.denInt]
    _ = c.num * b.num * (c.denInt * a.denInt) := (Int.mul_assoc _ _ _).symm

theorem mul_le_mul_of_nonneg_right {a b c : ExactRat} (hc : (0 : ExactRat) ≤q c) (hab : a ≤q b) :
    a * c ≤q b * c :=
  le_trans (le_of_equiv (mul_comm a c))
    (le_trans (mul_le_mul_of_nonneg_left hc hab) (le_of_equiv (mul_comm c b)))

theorem mul_lt_mul_of_pos_right {a b c : ExactRat} (hc : (0 : ExactRat) <q c) (hab : a <q b) :
    a * c <q b * c := by
  unfold lt at hc hab ⊢
  simp only [num_mul, denInt_mul, num_zero, denInt_zero, Int.zero_mul, Int.mul_one] at hc hab ⊢
  have hmul : (a.num * b.denInt) * (c.num * c.denInt) < (b.num * a.denInt) * (c.num * c.denInt) :=
    Int.mul_lt_mul_of_pos_right hab (Int.mul_pos hc c.denInt_pos)
  calc
    a.num * c.num * (b.denInt * c.denInt)
      = (a.num * b.denInt) * (c.num * c.denInt) := by
          rw [Int.mul_assoc, Int.mul_assoc, Int.mul_left_comm c.num b.denInt c.denInt]
    _ < (b.num * a.denInt) * (c.num * c.denInt) := hmul
    _ = b.num * c.num * (a.denInt * c.denInt) := by
          rw [Int.mul_assoc, Int.mul_assoc, Int.mul_left_comm a.denInt c.num c.denInt]

theorem le_of_sq_le_sq_nonneg {a b : ExactRat}
    (_ha : (0 : ExactRat) ≤q a) (hb : (0 : ExactRat) ≤q b) (hsq : sq a ≤q sq b) :
    a ≤q b := by
  by_cases h : a ≤q b
  · exact h
  · have hba : b <q a := Int.lt_of_not_ge h
    have hb_nn : 0 ≤ b.num := (nonneg_iff b).mp hb
    have hlt_sq : sq b <q sq a := by
      unfold lt at hba ⊢
      change (b.num * b.num) * (a.denInt * a.denInt) < (a.num * a.num) * (b.denInt * b.denInt)
      have h1 : (b.num * a.denInt) * (b.num * a.denInt) ≤ (b.num * a.denInt) * (a.num * b.denInt) :=
        Int.mul_le_mul_of_nonneg_left (Int.le_of_lt hba) (Int.mul_nonneg hb_nn a.denInt_nonneg)
      have ha_pos : 0 < a.num := by
        have hpos_lhs : 0 ≤ b.num * a.denInt := Int.mul_nonneg hb_nn a.denInt_nonneg
        have hpos_rhs : 0 < a.num * b.denInt := Int.lt_of_le_of_lt hpos_lhs hba
        by_cases h0 : 0 < a.num
        · exact h0
        · have : a.num * b.denInt ≤ 0 :=
            Int.mul_nonpos_of_nonpos_of_nonneg (by omega) b.denInt_nonneg
          omega
      have h2 : (b.num * a.denInt) * (a.num * b.denInt) < (a.num * b.denInt) * (a.num * b.denInt) :=
        Int.mul_lt_mul_of_pos_right hba (Int.mul_pos ha_pos b.denInt_pos)
      have h3 : (b.num * a.denInt) * (b.num * a.denInt) < (a.num * b.denInt) * (a.num * b.denInt) :=
        Int.lt_of_le_of_lt h1 h2
      have hlhs : (b.num * b.num) * (a.denInt * a.denInt) = (b.num * a.denInt) * (b.num * a.denInt) := by
        rw [Int.mul_assoc, Int.mul_assoc, Int.mul_left_comm b.num a.denInt a.denInt]
      have hrhs : (a.num * a.num) * (b.denInt * b.denInt) = (a.num * b.denInt) * (a.num * b.denInt) := by
        rw [Int.mul_assoc, Int.mul_assoc, Int.mul_left_comm a.num b.denInt b.denInt]
      rw [hlhs, hrhs]
      exact h3
    exact False.elim (Int.not_le_of_gt hlt_sq hsq)

/-- Exact rational certificate for `√m ≤ q`: `0 ≤ q ∧ m ≤ q²`. -/
def geSqrt (m : Nat) (q : ExactRat) : Prop :=
  (0 : ExactRat) ≤q q ∧ ofNat m ≤q sq q

instance instDecidableGeSqrt (m : Nat) (q : ExactRat) : Decidable (geSqrt m q) :=
  inferInstanceAs (Decidable ((0 : ExactRat) ≤q q ∧ ofNat m ≤q sq q))

def geSqrtB (m : Nat) (q : ExactRat) : Bool := decide (geSqrt m q)

@[simp] theorem geSqrtB_eq_true (m : Nat) (q : ExactRat) :
    geSqrtB m q = true ↔ geSqrt m q := decide_eq_true_iff

/-- Exact rational complement-duality certificate: `n ≤ a * b`. -/
def prodGe (a b : ExactRat) (n : Nat) : Prop :=
  ofNat n ≤q a * b

instance instDecidableProdGe (a b : ExactRat) (n : Nat) : Decidable (prodGe a b n) :=
  inferInstanceAs (Decidable (ofNat n ≤q a * b))

def prodGeB (a b : ExactRat) (n : Nat) : Bool := decide (prodGe a b n)

@[simp] theorem prodGeB_eq_true (a b : ExactRat) (n : Nat) :
    prodGeB a b n = true ↔ prodGe a b n := decide_eq_true_iff

end ExactRat

/-! ## 2. Exact Gate v8 Constants & Minimal-Polynomial Brackets for `ϑ(C₇)`, `ϑ(C̄₇)` -/

open ExactRat

/-- Certified Lean 4 lower bound `THETA_LOWER_LEAN = 3.258840066218353`. -/
def thetaLowerLean : ExactRat :=
  mkRat 3258840066218353 1000000000000000

/-- Rigorous `10⁻¹⁶` lower bracket of `ϑ(C₇) = 7 cos(π/7)/(1 + cos(π/7))`. -/
def varthetaC7Lo : ExactRat :=
  mkRat 33176672073940953 10000000000000000

/-- Rigorous `10⁻¹⁶` upper bracket of `ϑ(C₇)`. -/
def varthetaC7Hi : ExactRat :=
  mkRat 33176672073940954 10000000000000000

/-- Rigorous `10⁻¹⁶` lower bracket of `ϑ(C̄₇) = 7 / ϑ(C₇) = 1 + sec(π/7)`. -/
def varthetaC7CompLo : ExactRat :=
  mkRat 21099162641747423 10000000000000000

/-- Rigorous `10⁻¹⁶` upper bracket of `ϑ(C̄₇)`. -/
def varthetaC7CompHi : ExactRat :=
  mkRat 21099162641747424 10000000000000000

/-- Gate v8 `STRICT_MARGIN = 1e-9`. -/
def strictMargin : ExactRat :=
  mkRat 1 1000000000

/-- Sound Gate v8 strict upper threshold for `C7`:
`varthetaC7Lo - (1/10⁹) * varthetaC7Hi ≤ ϑ(C₇) - 10⁻⁹ · max(1, |ϑ(C₇)|)`. -/
def gate3C7Thresh : ExactRat :=
  varthetaC7Lo - strictMargin * varthetaC7Hi

/-- Sound Gate v8 strict lower threshold for `Cbar7`:
`varthetaC7CompHi + (1/10⁹) * varthetaC7CompHi ≥ ϑ(C̄₇) + 10⁻⁹ · max(1, |ϑ(C̄₇)|)`. -/
def gate3Cbar7Thresh : ExactRat :=
  varthetaC7CompHi + strictMargin * varthetaC7CompHi

/-- Minimal polynomial of `ϑ(C₇)`: `p(x) = x³ + 7x² - 49x + 49`.
Obtained by substituting `ρ = 2t/(7 - t)` into `ρ³ - ρ² - 2ρ + 1 = 0` and dividing by `7`. -/
def minpolyVarthetaC7 (x : ExactRat) : ExactRat :=
  cube x + ofNat 7 * sq x - ofNat 49 * x + ofNat 49

/-- Minimal polynomial of `ϑ(C̄₇)`: `q(x) = x³ - 7x² + 7x + 7`.
Obtained by substituting `ρ = 2/(s - 1)` into `ρ³ - ρ² - 2ρ + 1 = 0`. -/
def minpolyVarthetaC7Comp (x : ExactRat) : ExactRat :=
  cube x - ofNat 7 * sq x + ofNat 7 * x + ofNat 7

/-- Exact sign-change proof that `ϑ(C₇)` lies in `(varthetaC7Lo, varthetaC7Hi)`. -/
theorem minpoly_varthetaC7_bracket :
    minpolyVarthetaC7 varthetaC7Lo <q (0 : ExactRat) ∧
    (0 : ExactRat) <q minpolyVarthetaC7 varthetaC7Hi := by
  decide

/-- Exact sign-change proof that `ϑ(C̄₇)` lies in `(varthetaC7CompLo, varthetaC7CompHi)`. -/
theorem minpoly_varthetaC7Comp_bracket :
    (0 : ExactRat) <q minpolyVarthetaC7Comp varthetaC7CompLo ∧
    minpolyVarthetaC7Comp varthetaC7CompHi <q (0 : ExactRat) := by
  decide

/-- Bracket width of `ϑ(C₇)` is exactly `10⁻¹⁶`. -/
theorem varthetaC7_bracket_width :
    varthetaC7Hi - varthetaC7Lo ≈q mkRat 1 10000000000000000 := by
  decide

/-- Bracket width of `ϑ(C̄₇)` is exactly `10⁻¹⁶`. -/
theorem varthetaC7Comp_bracket_width :
    varthetaC7CompHi - varthetaC7CompLo ≈q mkRat 1 10000000000000000 := by
  decide

/-- Bracket ordering and certified corridor non-emptiness. -/
theorem vartheta_brackets_ordered :
    (0 : ExactRat) <q thetaLowerLean ∧
    thetaLowerLean <q gate3C7Thresh ∧
    gate3C7Thresh <q varthetaC7Lo ∧
    varthetaC7Lo <q varthetaC7Hi ∧
    (0 : ExactRat) <q varthetaC7CompLo ∧
    varthetaC7CompLo <q varthetaC7CompHi ∧
    varthetaC7CompHi <q gate3Cbar7Thresh := by
  decide

/-- Key upper bounds on `ϑ(C₇)` used to prove Gate v8 redundancies. -/
theorem varthetaC7Hi_sq_lt_18 : sq varthetaC7Hi <q ofNat 18 := by decide
theorem varthetaC7Hi_lt_4 : varthetaC7Hi <q ofNat 4 := by decide
theorem gate3C7Thresh_sq_lt_18 : sq gate3C7Thresh <q ofNat 18 := by decide
theorem gate3C7Thresh_lt_4 : gate3C7Thresh <q ofNat 4 := by decide
theorem gate3_product_lt_7 : gate3C7Thresh * gate3Cbar7Thresh <q ofNat 7 := by decide
theorem vartheta_bracket_product_encloses_7 :
    varthetaC7Lo * varthetaC7CompLo <q ofNat 7 ∧
    ofNat 7 <q varthetaC7Hi * varthetaC7CompHi := by
  decide

/-! ## 3. All 19 Gate v8 Species 2 Graph Keys & Certificate Record -/

/-- Exact enumeration of all 19 `SPECIES2_KEYS` in `checks/verify_candidate.py`. -/
inductive Species2Key where
  | K_2
  | Kbar_2
  | Kbar_3
  | Kbar_4
  | P3
  | C4
  | P6
  | C9
  | Cbar9
  | C13
  | Pet
  | Petbar
  | C5
  | C7
  | Cbar7
  | C5_sq
  | C7_sq
  | C9_sq
  | C7_x_Cbar7
deriving DecidableEq, Repr

namespace Species2Key

/-- Exact string key name matching `verify_candidate.py`. -/
def name : Species2Key → String
  | K_2        => "K_2"
  | Kbar_2     => "Kbar_2"
  | Kbar_3     => "Kbar_3"
  | Kbar_4     => "Kbar_4"
  | P3         => "P3"
  | C4         => "C4"
  | P6         => "P6"
  | C9         => "C9"
  | Cbar9      => "Cbar9"
  | C13        => "C13"
  | Pet        => "Pet"
  | Petbar     => "Petbar"
  | C5         => "C5"
  | C7         => "C7"
  | Cbar7      => "Cbar7"
  | C5_sq      => "C5_sq"
  | C7_sq      => "C7_sq"
  | C9_sq      => "C9_sq"
  | C7_x_Cbar7 => "C7_x_Cbar7"

/-- Complete list of all 19 Gate v8 Species 2 keys in canonical order. -/
def allKeys : List Species2Key :=
  [ K_2, Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Cbar9, C13,
    Pet, Petbar, C5, C7, Cbar7, C5_sq, C7_sq, C9_sq, C7_x_Cbar7 ]

theorem allKeys_length : allKeys.length = 19 := by decide
theorem allKeys_nodup : allKeys.Nodup := by decide

theorem mem_allKeys (k : Species2Key) : k ∈ allKeys := by
  cases k <;> decide

theorem keyNames_length : (allKeys.map name).length = 19 := by decide
theorem keyNames_nodup : (allKeys.map name).Nodup := by decide

/-- Missing keys from a list of supplied keys. -/
def missingKeys (present : List Species2Key) : List Species2Key :=
  allKeys.filter (fun k => !present.contains k)

/-- Boolean completeness check: all 19 required keys are present. -/
def hasAllKeysBool (present : List Species2Key) : Bool :=
  (missingKeys present).isEmpty

theorem hasAllKeysBool_eq_true_iff (present : List Species2Key) :
    hasAllKeysBool present = true ↔ ∀ k : Species2Key, k ∈ present := by
  unfold hasAllKeysBool missingKeys
  have aux : ∀ xs : List Species2Key,
      (xs.filter (fun k => !present.contains k)).isEmpty = true ↔
      ∀ k ∈ xs, k ∈ present := by
    intro xs
    induction xs with
    | nil => simp
    | cons x rest ih =>
      cases hc : present.contains x with
      | true =>
        have hx : x ∈ present := List.contains_iff_mem.mp hc
        simp [hx]
      | false =>
        have hnx : x ∉ present := fun hm => by
          rw [List.contains_iff_mem.mpr hm] at hc
          cases hc
        simp [hnx]
  rw [aux allKeys]
  exact ⟨fun h k => h k (mem_allKeys k), fun h k _ => h k⟩

end Species2Key

/-- Complete rational assignment for all 19 Gate v8 Species 2 graph keys. -/
structure Species2Cert where
  K_2        : ExactRat
  Kbar_2     : ExactRat
  Kbar_3     : ExactRat
  Kbar_4     : ExactRat
  P3         : ExactRat
  C4         : ExactRat
  P6         : ExactRat
  C9         : ExactRat
  Cbar9      : ExactRat
  C13        : ExactRat
  Pet        : ExactRat
  Petbar     : ExactRat
  C5         : ExactRat
  C7         : ExactRat
  Cbar7      : ExactRat
  C5_sq      : ExactRat
  C7_sq      : ExactRat
  C9_sq      : ExactRat
  C7_x_Cbar7 : ExactRat
deriving Repr

namespace Species2Cert

/-- Look up the value of any `Species2Key` in a certificate. -/
def get (c : Species2Cert) : Species2Key → ExactRat
  | .K_2        => c.K_2
  | .Kbar_2     => c.Kbar_2
  | .Kbar_3     => c.Kbar_3
  | .Kbar_4     => c.Kbar_4
  | .P3         => c.P3
  | .C4         => c.C4
  | .P6         => c.P6
  | .C9         => c.C9
  | .Cbar9      => c.Cbar9
  | .C13        => c.C13
  | .Pet        => c.Pet
  | .Petbar     => c.Petbar
  | .C5         => c.C5
  | .C7         => c.C7
  | .Cbar7      => c.Cbar7
  | .C5_sq      => c.C5_sq
  | .C7_sq      => c.C7_sq
  | .C9_sq      => c.C9_sq
  | .C7_x_Cbar7 => c.C7_x_Cbar7

/-- Lookup first entry for key `k` in an association list. -/
def lookupKey (entries : List (Species2Key × ExactRat)) (k : Species2Key) : Option ExactRat :=
  match entries with
  | [] => none
  | (k', v) :: rest => if k' = k then some v else lookupKey rest k

/-- Construct a `Species2Cert` from an association list; returns `none` if any
of the 19 required keys is absent. -/
def ofAssocList (entries : List (Species2Key × ExactRat)) : Option Species2Cert := do
  let K_2        ← lookupKey entries .K_2
  let Kbar_2     ← lookupKey entries .Kbar_2
  let Kbar_3     ← lookupKey entries .Kbar_3
  let Kbar_4     ← lookupKey entries .Kbar_4
  let P3         ← lookupKey entries .P3
  let C4         ← lookupKey entries .C4
  let P6         ← lookupKey entries .P6
  let C9         ← lookupKey entries .C9
  let Cbar9      ← lookupKey entries .Cbar9
  let C13        ← lookupKey entries .C13
  let Pet        ← lookupKey entries .Pet
  let Petbar     ← lookupKey entries .Petbar
  let C5         ← lookupKey entries .C5
  let C7         ← lookupKey entries .C7
  let Cbar7      ← lookupKey entries .Cbar7
  let C5_sq      ← lookupKey entries .C5_sq
  let C7_sq      ← lookupKey entries .C7_sq
  let C9_sq      ← lookupKey entries .C9_sq
  let C7_x_Cbar7 ← lookupKey entries .C7_x_Cbar7
  pure ⟨K_2, Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Cbar9, C13,
        Pet, Petbar, C5, C7, Cbar7, C5_sq, C7_sq, C9_sq, C7_x_Cbar7⟩

/-- Serialize a `Species2Cert` back to an association list of all 19 keys. -/
def toAssocList (c : Species2Cert) : List (Species2Key × ExactRat) :=
  Species2Key.allKeys.map (fun k => (k, c.get k))

end Species2Cert

/-! ## 4. Exact Gate v8 Species 2 Specification (All 37 Inequality Predicates) -/

/-- All 37 Gate v8 Species 2 inequality predicates with exact zero-slack rational
arithmetic and sound cubic-bracket Gate 3 thresholds (`10⁻⁹` relative margin). -/
structure VerifySpecies2 (c : Species2Cert) : Prop where
  -- 14 known lower bounds (`gate0.known_lower_bound.*`)
  lb_C7         : thetaLowerLean ≤q c.C7
  lb_K_2        : ofNat 1 ≤q c.K_2
  lb_C5_sq      : ofNat 5 ≤q c.C5_sq
  lb_C7_sq      : ofNat 10 ≤q c.C7_sq
  lb_C7_x_Cbar7 : ofNat 7 ≤q c.C7_x_Cbar7
  lb_P3         : ofNat 2 ≤q c.P3
  lb_C4         : ofNat 2 ≤q c.C4
  lb_P6         : ofNat 3 ≤q c.P6
  lb_C9         : geSqrt 18 c.C9
  lb_Cbar9      : ofNat 2 ≤q c.Cbar9
  lb_C9_sq      : ofNat 18 ≤q c.C9_sq
  lb_C13        : geSqrt 39 c.C13
  lb_Pet        : ofNat 4 ≤q c.Pet
  lb_Petbar     : ofNat 2 ≤q c.Petbar
  -- 10 verified co-homomorphism monotonicities (`gate0.monotonicity.*`)
  mono_Cbar7_C5   : c.Cbar7 ≤q c.C5
  mono_C5_C7      : c.C5 ≤q c.C7
  mono_K_2_Cbar9  : c.K_2 ≤q c.Cbar9
  mono_Cbar9_Cbar7 : c.Cbar9 ≤q c.Cbar7
  mono_C7_C9      : c.C7 ≤q c.C9
  mono_C7_Pet     : c.C7 ≤q c.Pet
  mono_P3_Kbar_2  : c.P3 ≤q c.Kbar_2
  mono_C4_Kbar_2  : c.C4 ≤q c.Kbar_2
  mono_P6_Kbar_3  : c.P6 ≤q c.Kbar_3
  mono_P6_C7      : c.P6 ≤q c.C7
  -- 3 validity checks (`gate1.validity.*`)
  valid_Kbar_2 : ofNat 2 ≤q c.Kbar_2
  valid_Kbar_3 : ofNat 3 ≤q c.Kbar_3
  valid_Kbar_4 : ofNat 4 ≤q c.Kbar_4
  -- 4 strong-product submultiplicativity checks (`gate1.submultiplicative.*`)
  sub_C5_sq      : c.C5_sq ≤q c.C5 * c.C5
  sub_C7_sq      : c.C7_sq ≤q c.C7 * c.C7
  sub_C9_sq      : c.C9_sq ≤q c.C9 * c.C9
  sub_C7_x_Cbar7 : c.C7_x_Cbar7 ≤q c.C7 * c.Cbar7
  -- Gate 2 (`gate2.C5`)
  gate2_C5 : geSqrt 5 c.C5
  -- Gate 3 (`gate3.*`, sound `10⁻⁹` relative margin)
  gate3_C7    : c.C7 <q gate3C7Thresh
  gate3_Cbar7 : gate3Cbar7Thresh <q c.Cbar7
  -- 3 complement dualities (`complement_duality.*`)
  dual_C7_Cbar7  : prodGe c.C7 c.Cbar7 7
  dual_C9_Cbar9  : prodGe c.C9 c.Cbar9 9
  dual_Pet_Petbar : prodGe c.Pet c.Petbar 10

/-- Zero-margin variant of Gate 3: `C7 < varthetaC7Lo < ϑ(C₇)` and
`ϑ(C̄₇) < varthetaC7CompHi < Cbar7`. -/
def Gate3NoMargin (c : Species2Cert) : Prop :=
  c.C7 <q varthetaC7Lo ∧ varthetaC7CompHi <q c.Cbar7

/-- Passing Gate v8's `10⁻⁹` relative margin strictly implies the zero-margin
algebraic inequalities `C7 < ϑ(C₇)` and `ϑ(C̄₇) < Cbar7`. -/
theorem verifySpecies2_implies_gate3_no_margin {c : Species2Cert} (h : VerifySpecies2 c) :
    Gate3NoMargin c := by
  refine ⟨?_, ?_⟩
  · exact lt_trans h.gate3_C7 (by decide : gate3C7Thresh <q varthetaC7Lo)
  · exact lt_trans (by decide : varthetaC7CompHi <q gate3Cbar7Thresh) h.gate3_Cbar7

/-- Canonical list of all 37 `(check_id, passed)` pairs matching `verify_candidate.py`. -/
def allCheckResults (c : Species2Cert) : List (String × Bool) :=
  [ ("gate0.known_lower_bound.C7",         leB thetaLowerLean c.C7)
  , ("gate0.known_lower_bound.K_2",        leB (ofNat 1) c.K_2)
  , ("gate0.known_lower_bound.C5_sq",      leB (ofNat 5) c.C5_sq)
  , ("gate0.known_lower_bound.C7_sq",      leB (ofNat 10) c.C7_sq)
  , ("gate0.known_lower_bound.C7_x_Cbar7", leB (ofNat 7) c.C7_x_Cbar7)
  , ("gate0.known_lower_bound.P3",         leB (ofNat 2) c.P3)
  , ("gate0.known_lower_bound.C4",         leB (ofNat 2) c.C4)
  , ("gate0.known_lower_bound.P6",         leB (ofNat 3) c.P6)
  , ("gate0.known_lower_bound.C9",         geSqrtB 18 c.C9)
  , ("gate0.known_lower_bound.Cbar9",      leB (ofNat 2) c.Cbar9)
  , ("gate0.known_lower_bound.C9_sq",      leB (ofNat 18) c.C9_sq)
  , ("gate0.known_lower_bound.C13",        geSqrtB 39 c.C13)
  , ("gate0.known_lower_bound.Pet",        leB (ofNat 4) c.Pet)
  , ("gate0.known_lower_bound.Petbar",     leB (ofNat 2) c.Petbar)
  , ("gate0.monotonicity.Cbar7_le_C5",     leB c.Cbar7 c.C5)
  , ("gate0.monotonicity.C5_le_C7",        leB c.C5 c.C7)
  , ("gate0.monotonicity.K_2_le_Cbar9",    leB c.K_2 c.Cbar9)
  , ("gate0.monotonicity.Cbar9_le_Cbar7",  leB c.Cbar9 c.Cbar7)
  , ("gate0.monotonicity.C7_le_C9",        leB c.C7 c.C9)
  , ("gate0.monotonicity.C7_le_Pet",       leB c.C7 c.Pet)
  , ("gate0.monotonicity.P3_le_Kbar_2",    leB c.P3 c.Kbar_2)
  , ("gate0.monotonicity.C4_le_Kbar_2",    leB c.C4 c.Kbar_2)
  , ("gate0.monotonicity.P6_le_Kbar_3",    leB c.P6 c.Kbar_3)
  , ("gate0.monotonicity.P6_le_C7",        leB c.P6 c.C7)
  , ("gate1.validity.Kbar_2",              leB (ofNat 2) c.Kbar_2)
  , ("gate1.validity.Kbar_3",              leB (ofNat 3) c.Kbar_3)
  , ("gate1.validity.Kbar_4",              leB (ofNat 4) c.Kbar_4)
  , ("gate1.submultiplicative.C5_sq",      leB c.C5_sq (c.C5 * c.C5))
  , ("gate1.submultiplicative.C7_sq",      leB c.C7_sq (c.C7 * c.C7))
  , ("gate1.submultiplicative.C9_sq",      leB c.C9_sq (c.C9 * c.C9))
  , ("gate1.submultiplicative.C7_x_Cbar7", leB c.C7_x_Cbar7 (c.C7 * c.Cbar7))
  , ("gate2.C5",                           geSqrtB 5 c.C5)
  , ("gate3.C7_below_vartheta",            ltB c.C7 gate3C7Thresh)
  , ("gate3.Cbar7_above_vartheta",         ltB gate3Cbar7Thresh c.Cbar7)
  , ("complement_duality.C7_Cbar7",        prodGeB c.C7 c.Cbar7 7)
  , ("complement_duality.C9_Cbar9",        prodGeB c.C9 c.Cbar9 9)
  , ("complement_duality.Pet_Petbar",      prodGeB c.Pet c.Petbar 10)
  ]

theorem allCheckResults_length (c : Species2Cert) : (allCheckResults c).length = 37 := by
  rfl

/-- List of exact check IDs that failed for `c`. -/
def failedChecks (c : Species2Cert) : List String :=
  (allCheckResults c).filterMap (fun p => if p.2 then none else some p.1)

/-- Computable Boolean verifier for all 37 Gate v8 Species 2 checks. -/
def verifySpecies2Bool (c : Species2Cert) : Bool :=
  (failedChecks c).isEmpty

/-- Generic soundness/completeness lemma for `failedChecks`. -/
theorem filterMap_failed_empty_iff (xs : List (String × Bool)) :
    (xs.filterMap (fun p => if p.2 then none else some p.1)).isEmpty = true ↔
    ∀ p ∈ xs, p.2 = true := by
  induction xs with
  | nil => simp
  | cons p rest ih =>
    cases hb : p.2 with
    | true =>
      simp [hb, ih]
    | false =>
      simp [hb]

/-- Soundness and completeness of `verifySpecies2Bool` against `VerifySpecies2`. -/
theorem verifySpecies2Bool_eq_true_iff (c : Species2Cert) :
    verifySpecies2Bool c = true ↔ VerifySpecies2 c := by
  unfold verifySpecies2Bool failedChecks
  rw [filterMap_failed_empty_iff]
  unfold allCheckResults
  simp only [List.mem_cons, List.not_mem_nil, or_false, forall_eq_or_imp, forall_eq,
             leB_eq_true, ltB_eq_true, geSqrtB_eq_true, prodGeB_eq_true]
  constructor
  · intro h
    exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.1, h.2.2.2.2.1,
           h.2.2.2.2.2.1, h.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1, h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.1,
           h.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2.2⟩
  · intro h
    exact ⟨h.lb_C7, h.lb_K_2, h.lb_C5_sq, h.lb_C7_sq, h.lb_C7_x_Cbar7,
           h.lb_P3, h.lb_C4, h.lb_P6, h.lb_C9, h.lb_Cbar9,
           h.lb_C9_sq, h.lb_C13, h.lb_Pet, h.lb_Petbar,
           h.mono_Cbar7_C5, h.mono_C5_C7, h.mono_K_2_Cbar9, h.mono_Cbar9_Cbar7,
           h.mono_C7_C9, h.mono_C7_Pet, h.mono_P3_Kbar_2, h.mono_C4_Kbar_2,
           h.mono_P6_Kbar_3, h.mono_P6_C7,
           h.valid_Kbar_2, h.valid_Kbar_3, h.valid_Kbar_4,
           h.sub_C5_sq, h.sub_C7_sq, h.sub_C9_sq, h.sub_C7_x_Cbar7,
           h.gate2_C5, h.gate3_C7, h.gate3_Cbar7,
           h.dual_C7_Cbar7, h.dual_C9_Cbar9, h.dual_Pet_Petbar⟩

theorem failedChecks_eq_nil_iff (c : Species2Cert) :
    failedChecks c = [] ↔ VerifySpecies2 c := by
  have h : (failedChecks c).isEmpty = true ↔ failedChecks c = [] := by
    cases failedChecks c <;> simp
  rw [← h]
  exact verifySpecies2Bool_eq_true_iff c

/-! ## 5. Kernel-Proved Structural Implications & Gate v8 Redundancies -/

/-- `P3 ≥ 2` and `P3 ≤ Kbar_2` force `Kbar_2 ≥ 2`. -/
theorem kbar2_valid_of_P3 {c : Species2Cert}
    (h1 : ofNat 2 ≤q c.P3) (h2 : c.P3 ≤q c.Kbar_2) : ofNat 2 ≤q c.Kbar_2 :=
  le_trans h1 h2

/-- `C4 ≥ 2` and `C4 ≤ Kbar_2` force `Kbar_2 ≥ 2`. -/
theorem kbar2_valid_of_C4 {c : Species2Cert}
    (h1 : ofNat 2 ≤q c.C4) (h2 : c.C4 ≤q c.Kbar_2) : ofNat 2 ≤q c.Kbar_2 :=
  le_trans h1 h2

/-- `P6 ≥ 3` and `P6 ≤ Kbar_3` force `Kbar_3 ≥ 3`. -/
theorem kbar3_valid_of_P6 {c : Species2Cert}
    (h1 : ofNat 3 ≤q c.P6) (h2 : c.P6 ≤q c.Kbar_3) : ofNat 3 ≤q c.Kbar_3 :=
  le_trans h1 h2

/-- `C5_sq ≥ 5` and `C5_sq ≤ C5²` with `0 ≤ C5` force `C5 ≥ √5`. -/
theorem c5_geSqrt_of_submult {c : Species2Cert}
    (hnn : (0 : ExactRat) ≤q c.C5) (hlb : ofNat 5 ≤q c.C5_sq) (hsub : c.C5_sq ≤q c.C5 * c.C5) :
    geSqrt 5 c.C5 :=
  ⟨hnn, le_trans hlb hsub⟩

/-- `C9_sq ≥ 18` and `C9_sq ≤ C9²` with `0 ≤ C9` force `C9 ≥ √18`. -/
theorem c9_geSqrt_of_submult {c : Species2Cert}
    (hnn : (0 : ExactRat) ≤q c.C9) (hlb : ofNat 18 ≤q c.C9_sq) (hsub : c.C9_sq ≤q c.C9 * c.C9) :
    geSqrt 18 c.C9 :=
  ⟨hnn, le_trans hlb hsub⟩

/-- `C7_x_Cbar7 ≥ 7` and `C7_x_Cbar7 ≤ C7 * Cbar7` force `C7 * Cbar7 ≥ 7`. -/
theorem c7_cbar7_duality_of_submult {c : Species2Cert}
    (hlb : ofNat 7 ≤q c.C7_x_Cbar7) (hsub : c.C7_x_Cbar7 ≤q c.C7 * c.Cbar7) :
    prodGe c.C7 c.Cbar7 7 :=
  le_trans hlb hsub

/-- `C7 < gate3C7Thresh` and `C9 ≥ √18` force `C7 ≤ C9` (since `gate3C7Thresh² < 18`). -/
theorem c7_le_c9_of_bounds {c : Species2Cert}
    (hc7_nn : (0 : ExactRat) ≤q c.C7)
    (hc7 : c.C7 <q gate3C7Thresh)
    (hc9 : geSqrt 18 c.C9) : c.C7 ≤q c.C9 := by
  have hg_nn : (0 : ExactRat) ≤q gate3C7Thresh := by decide
  have hc7_le_g : c.C7 ≤q gate3C7Thresh := le_of_lt hc7
  have hsq_le : sq c.C7 ≤q sq gate3C7Thresh :=
    le_trans (mul_le_mul_of_nonneg_left hc7_nn hc7_le_g)
             (mul_le_mul_of_nonneg_right hg_nn hc7_le_g)
  have hsq_lt_18 : sq c.C7 <q ofNat 18 := lt_of_le_of_lt hsq_le gate3C7Thresh_sq_lt_18
  have hsq_lt_c9 : sq c.C7 ≤q sq c.C9 := le_of_lt (lt_of_lt_of_le hsq_lt_18 hc9.2)
  exact le_of_sq_le_sq_nonneg hc7_nn hc9.1 hsq_lt_c9

/-- `C7 < gate3C7Thresh` and `Pet ≥ 4` force `C7 ≤ Pet` (since `gate3C7Thresh < 4`). -/
theorem c7_le_pet_of_bounds {c : Species2Cert}
    (hc7 : c.C7 <q gate3C7Thresh) (hpet : ofNat 4 ≤q c.Pet) : c.C7 ≤q c.Pet :=
  le_of_lt (lt_of_lt_of_le (lt_trans hc7 gate3C7Thresh_lt_4) hpet)

/-- `0 < C7 < gate3C7Thresh` and `7 ≤ C7 * Cbar7` strictly force `gate3Cbar7Thresh < Cbar7`. -/
theorem cbar7_gt_gate3_of_c7_duality {c : Species2Cert}
    (hc7_pos : (0 : ExactRat) <q c.C7)
    (hc7 : c.C7 <q gate3C7Thresh)
    (hdual : prodGe c.C7 c.Cbar7 7) :
    gate3Cbar7Thresh <q c.Cbar7 := by
  by_cases h : gate3Cbar7Thresh <q c.Cbar7
  · exact h
  · have hcb_le : c.Cbar7 ≤q gate3Cbar7Thresh := Int.le_of_not_gt h
    have hgb_pos : (0 : ExactRat) <q gate3Cbar7Thresh := by decide
    have h1 : c.C7 * c.Cbar7 ≤q c.C7 * gate3Cbar7Thresh :=
      mul_le_mul_of_nonneg_left (le_of_lt hc7_pos) hcb_le
    have h2 : c.C7 * gate3Cbar7Thresh <q gate3C7Thresh * gate3Cbar7Thresh :=
      mul_lt_mul_of_pos_right hgb_pos hc7
    have hlt7 : c.C7 * c.Cbar7 <q ofNat 7 :=
      lt_trans (lt_of_le_of_lt h1 h2) gate3_product_lt_7
    exact False.elim (Int.not_le_of_gt hlt7 hdual)

/-- `Cbar7 ≤ C5` and `7 ≤ C7 * Cbar7` imply `7 ≤ C7 * C5`. -/
theorem c7_c5_product_ge_7 {c : Species2Cert}
    (hc7_nn : (0 : ExactRat) ≤q c.C7)
    (hmono : c.Cbar7 ≤q c.C5)
    (hdual : prodGe c.C7 c.Cbar7 7) :
    prodGe c.C7 c.C5 7 :=
  le_trans hdual (mul_le_mul_of_nonneg_left hc7_nn hmono)

/-! ## 6. Passing & Failing `decide` Test Suite -/

/-! ### 6.1 Synthetic Unit-Test Passing Fixtures (NOT graph-functional candidates!) -/

/-- Synthetic unit-test fixture with small exact rationals and tight dualities
(`C9 * Cbar9 = 9`, `Pet * Petbar = 10`). **Test fixture only.** -/
def samplePassCert : Species2Cert where
  K_2        := ofNat 1
  Kbar_2     := ofNat 2
  Kbar_3     := ofNat 3
  Kbar_4     := ofNat 4
  P3         := ofNat 2
  C4         := ofNat 2
  P6         := ofNat 3
  C9         := ofNatPair 9 2
  Cbar9      := ofNat 2
  C13        := ofNatPair 25 4
  Pet        := ofNat 5
  Petbar     := ofNat 2
  C5         := ofNatPair 9 4
  C7         := ofNatPair 329 100
  Cbar7      := ofNatPair 213 100
  C5_sq      := ofNat 5
  C7_sq      := ofNat 10
  C9_sq      := ofNat 18
  C7_x_Cbar7 := ofNat 7

/-- Interior synthetic unit-test fixture allowing isolated single-check mutation tests. -/
def slackPassCert : Species2Cert where
  K_2        := ofNatPair 3 2
  Kbar_2     := ofNatPair 5 2
  Kbar_3     := ofNatPair 7 2
  Kbar_4     := ofNatPair 9 2
  P3         := ofNatPair 11 5
  C4         := ofNatPair 11 5
  P6         := ofNatPair 16 5
  C9         := ofNat 5
  Cbar9      := ofNat 2
  C13        := ofNat 7
  Pet        := ofNat 6
  Petbar     := ofNat 2
  C5         := ofNatPair 5 2
  C7         := ofNatPair 329 100
  Cbar7      := ofNatPair 215 100
  C5_sq      := ofNatPair 11 2
  C7_sq      := ofNatPair 21 2
  C9_sq      := ofNat 19
  C7_x_Cbar7 := ofNatPair 705 100

theorem test_samplePass_passes : verifySpecies2Bool samplePassCert = true := by decide
theorem test_samplePass_no_fails : failedChecks samplePassCert = [] := by decide
theorem test_samplePass_verified : VerifySpecies2 samplePassCert :=
  (verifySpecies2Bool_eq_true_iff samplePassCert).mp test_samplePass_passes
theorem test_samplePass_tight_C9_dual : samplePassCert.C9 * samplePassCert.Cbar9 ≈q ofNat 9 := by decide
theorem test_samplePass_tight_Pet_dual : samplePassCert.Pet * samplePassCert.Petbar ≈q ofNat 10 := by decide

theorem test_slackPass_passes : verifySpecies2Bool slackPassCert = true := by decide
theorem test_slackPass_no_fails : failedChecks slackPassCert = [] := by decide

theorem test_allKeys_present : Species2Key.hasAllKeysBool Species2Key.allKeys = true := by decide
theorem test_assoc_roundtrip : (Species2Cert.ofAssocList samplePassCert.toAssocList).isSome = true := by decide

/-! ### 6.2 Key Completeness Negative Tests (Missing New Gate v8 Keys) -/

theorem test_missing_K_2 :
    Species2Key.missingKeys (Species2Key.allKeys.erase .K_2) = [.K_2] := by decide
theorem test_missing_Cbar9 :
    Species2Key.missingKeys (Species2Key.allKeys.erase .Cbar9) = [.Cbar9] := by decide
theorem test_missing_C9_sq :
    Species2Key.missingKeys (Species2Key.allKeys.erase .C9_sq) = [.C9_sq] := by decide
theorem test_missing_C13 :
    Species2Key.missingKeys (Species2Key.allKeys.erase .C13) = [.C13] := by decide
theorem test_missing_Petbar :
    Species2Key.missingKeys (Species2Key.allKeys.erase .Petbar) = [.Petbar] := by decide
theorem test_ofAssoc_missing_Cbar9_none :
    Species2Cert.ofAssocList (samplePassCert.toAssocList.filter (fun p => p.1 != .Cbar9)) = none := by decide

/-! ### 6.3 Historical & Precision-Trap Failing Tests -/

/-- Tight Lovász `ϑ` rational bracket (`C7 > ϑ(C₇)`, `Cbar7 < ϑ(C̄₇)`). -/
def lovaszThetaFail : Species2Cert :=
  { slackPassCert with
    C7         := varthetaC7Hi
    Cbar7      := varthetaC7CompLo
    C7_x_Cbar7 := ofNat 7 }

/-- `P2-W22-MS-QUAD-47` exact refutation value `φ(P6) = 201/61 > 3` (Bucket 37). -/
def p2w22ExactFail : Species2Cert :=
  { samplePassCert with P6 := ofNatPair 201 61 }

/-- `P2-W04-CLOSEDWALK-FCC` exact LP values (`P3=2.436977, C4=2.068510, P6=3.373721`). -/
def p2w04ExactFail : Species2Cert :=
  { samplePassCert with
    P3 := ofNatPair 2436977 1000000
    C4 := ofNatPair 206851 100000
    P6 := ofNatPair 3373721 1000000 }

/-- `p2_w11` (`T_7(1.75)`) style violations: `P6 = 3.266140 > 3`, `Cbar7 > C5`, `Cbar9 > Cbar7`. -/
def p2w11StyleFail : Species2Cert :=
  { samplePassCert with
    P6    := ofNatPair 326614 100000
    Cbar7 := ofNatPair 226 100
    Cbar9 := ofNatPair 24 10 }

/-- Relative-margin trap: `C7 = 3.317667205 < ϑ(C₇)` yet fails Gate v8 `10⁻⁹` margin. -/
def marginTrapC7 : Species2Cert :=
  { slackPassCert with C7 := ofNatPair 3317667205 1000000000 }

/-- Relative-margin trap: `Cbar7 = 2.109916266 > ϑ(C̄₇)` yet fails Gate v8 `10⁻⁹` margin. -/
def marginTrapCbar7 : Species2Cert :=
  { slackPassCert with Cbar7 := ofNatPair 2109916266 1000000000 }

theorem test_lovaszTheta_fails_gate3 :
    failedChecks lovaszThetaFail =
      [ "gate1.submultiplicative.C7_x_Cbar7"
      , "gate3.C7_below_vartheta"
      , "gate3.Cbar7_above_vartheta"
      , "complement_duality.C7_Cbar7" ] := by decide

theorem test_p2w22_exact_fails :
    failedChecks p2w22ExactFail =
      [ "gate0.monotonicity.P6_le_Kbar_3"
      , "gate0.monotonicity.P6_le_C7" ] := by decide

theorem test_p2w04_exact_fails :
    failedChecks p2w04ExactFail =
      [ "gate0.monotonicity.P3_le_Kbar_2"
      , "gate0.monotonicity.C4_le_Kbar_2"
      , "gate0.monotonicity.P6_le_Kbar_3"
      , "gate0.monotonicity.P6_le_C7" ] := by decide

theorem test_p2w11_style_fails :
    failedChecks p2w11StyleFail =
      [ "gate0.monotonicity.Cbar7_le_C5"
      , "gate0.monotonicity.Cbar9_le_Cbar7"
      , "gate0.monotonicity.P6_le_Kbar_3" ] := by decide

theorem test_marginTrapC7_strict_below_exact :
    marginTrapC7.C7 <q varthetaC7Lo := by decide
theorem test_marginTrapC7_fails_margin :
    failedChecks marginTrapC7 = [ "gate3.C7_below_vartheta" ] := by decide

theorem test_marginTrapCbar7_strict_above_exact :
    varthetaC7CompHi <q marginTrapCbar7.Cbar7 := by decide
theorem test_marginTrapCbar7_fails_margin :
    "gate3.Cbar7_above_vartheta" ∈ failedChecks marginTrapCbar7 := by decide

/-! ### 6.4 Complete Coverage of ALL 37 Gate v8 Species 2 Predicates (`decide`) -/

-- 1. gate0.known_lower_bound.C7
theorem fail_01_lb_C7 :
    failedChecks { slackPassCert with C7 := ofNatPair 325 100, Cbar7 := ofNatPair 216 100 } =
      [ "gate0.known_lower_bound.C7", "gate1.submultiplicative.C7_x_Cbar7" ] := by decide
-- 2. gate0.known_lower_bound.K_2
theorem fail_02_lb_K_2 :
    failedChecks { slackPassCert with K_2 := ofNatPair 9 10 } =
      [ "gate0.known_lower_bound.K_2" ] := by decide
-- 3. gate0.known_lower_bound.C5_sq
theorem fail_03_lb_C5_sq :
    failedChecks { slackPassCert with C5_sq := ofNatPair 49 10 } =
      [ "gate0.known_lower_bound.C5_sq" ] := by decide
-- 4. gate0.known_lower_bound.C7_sq
theorem fail_04_lb_C7_sq :
    failedChecks { slackPassCert with C7_sq := ofNatPair 99 10 } =
      [ "gate0.known_lower_bound.C7_sq" ] := by decide
-- 5. gate0.known_lower_bound.C7_x_Cbar7
theorem fail_05_lb_C7_x_Cbar7 :
    failedChecks { slackPassCert with C7_x_Cbar7 := ofNatPair 69 10 } =
      [ "gate0.known_lower_bound.C7_x_Cbar7" ] := by decide
-- 6. gate0.known_lower_bound.P3
theorem fail_06_lb_P3 :
    failedChecks { slackPassCert with P3 := ofNatPair 19 10 } =
      [ "gate0.known_lower_bound.P3" ] := by decide
-- 7. gate0.known_lower_bound.C4
theorem fail_07_lb_C4 :
    failedChecks { slackPassCert with C4 := ofNatPair 19 10 } =
      [ "gate0.known_lower_bound.C4" ] := by decide
-- 8. gate0.known_lower_bound.P6
theorem fail_08_lb_P6 :
    failedChecks { slackPassCert with P6 := ofNatPair 29 10 } =
      [ "gate0.known_lower_bound.P6" ] := by decide
-- 9. gate0.known_lower_bound.C9 (precision trap: 4.24264² = 17.9999941696 < 18)
theorem fail_09_lb_C9_sqrt_trap :
    failedChecks { slackPassCert with
      C9 := ofNatPair 424264 100000, Cbar9 := ofNatPair 213 100,
      C9_sq := ofNat 18, Cbar7 := ofNatPair 220 100 } =
      [ "gate0.known_lower_bound.C9", "gate1.submultiplicative.C9_sq" ] := by decide
-- 10. gate0.known_lower_bound.Cbar9
theorem fail_10_lb_Cbar9 :
    failedChecks { slackPassCert with Cbar9 := ofNatPair 19 10 } =
      [ "gate0.known_lower_bound.Cbar9" ] := by decide
-- 11. gate0.known_lower_bound.C9_sq
theorem fail_11_lb_C9_sq :
    failedChecks { slackPassCert with C9_sq := ofNatPair 179 10 } =
      [ "gate0.known_lower_bound.C9_sq" ] := by decide
-- 12. gate0.known_lower_bound.C13 (precision trap: 6.24499² = 38.9999001001 < 39)
theorem fail_12_lb_C13_sqrt_trap :
    failedChecks { slackPassCert with C13 := ofNatPair 624499 100000 } =
      [ "gate0.known_lower_bound.C13" ] := by decide
-- 13. gate0.known_lower_bound.Pet
theorem fail_13_lb_Pet :
    failedChecks { slackPassCert with Pet := ofNatPair 39 10, Petbar := ofNat 3 } =
      [ "gate0.known_lower_bound.Pet" ] := by decide
-- 14. gate0.known_lower_bound.Petbar
theorem fail_14_lb_Petbar :
    failedChecks { slackPassCert with Petbar := ofNatPair 19 10 } =
      [ "gate0.known_lower_bound.Petbar" ] := by decide
-- 15. gate0.monotonicity.Cbar7_le_C5
theorem fail_15_mono_Cbar7_C5 :
    failedChecks { slackPassCert with Cbar7 := ofNatPair 26 10, C5 := ofNatPair 25 10 } =
      [ "gate0.monotonicity.Cbar7_le_C5" ] := by decide
-- 16. gate0.monotonicity.C5_le_C7
theorem fail_16_mono_C5_C7 :
    failedChecks { slackPassCert with C5 := ofNatPair 34 10 } =
      [ "gate0.monotonicity.C5_le_C7" ] := by decide
-- 17. gate0.monotonicity.K_2_le_Cbar9
theorem fail_17_mono_K_2_Cbar9 :
    failedChecks { slackPassCert with K_2 := ofNatPair 21 10, Cbar9 := ofNat 2 } =
      [ "gate0.monotonicity.K_2_le_Cbar9" ] := by decide
-- 18. gate0.monotonicity.Cbar9_le_Cbar7
theorem fail_18_mono_Cbar9_Cbar7 :
    failedChecks { slackPassCert with Cbar9 := ofNatPair 216 100, Cbar7 := ofNatPair 215 100 } =
      [ "gate0.monotonicity.Cbar9_le_Cbar7" ] := by decide
-- 19. gate0.monotonicity.C7_le_C9 (coupled with lb_C9, lb_C9_sq, dual_C9_Cbar9)
theorem fail_19_mono_C7_C9 :
    failedChecks { slackPassCert with C9 := ofNatPair 328 100, C9_sq := ofNat 10 } =
      [ "gate0.known_lower_bound.C9"
      , "gate0.known_lower_bound.C9_sq"
      , "gate0.monotonicity.C7_le_C9"
      , "complement_duality.C9_Cbar9" ] := by decide
-- 20. gate0.monotonicity.C7_le_Pet (coupled with lb_Pet, dual_Pet_Petbar)
theorem fail_20_mono_C7_Pet :
    failedChecks { slackPassCert with Pet := ofNatPair 328 100 } =
      [ "gate0.known_lower_bound.Pet"
      , "gate0.monotonicity.C7_le_Pet"
      , "complement_duality.Pet_Petbar" ] := by decide
-- 21. gate0.monotonicity.P3_le_Kbar_2
theorem fail_21_mono_P3_Kbar_2 :
    failedChecks { slackPassCert with P3 := ofNatPair 26 10 } =
      [ "gate0.monotonicity.P3_le_Kbar_2" ] := by decide
-- 22. gate0.monotonicity.C4_le_Kbar_2
theorem fail_22_mono_C4_Kbar_2 :
    failedChecks { slackPassCert with C4 := ofNatPair 26 10 } =
      [ "gate0.monotonicity.C4_le_Kbar_2" ] := by decide
-- 23. gate0.monotonicity.P6_le_Kbar_3
theorem fail_23_mono_P6_Kbar_3 :
    failedChecks { slackPassCert with P6 := ofNatPair 328 100, Kbar_3 := ofNatPair 31 10 } =
      [ "gate0.monotonicity.P6_le_Kbar_3" ] := by decide
-- 24. gate0.monotonicity.P6_le_C7
theorem fail_24_mono_P6_C7 :
    failedChecks { slackPassCert with P6 := ofNatPair 33 10, Kbar_3 := ofNatPair 35 10 } =
      [ "gate0.monotonicity.P6_le_C7" ] := by decide
-- 25. gate1.validity.Kbar_2 (coupled via kbar2_valid_of_P3 / kbar2_valid_of_C4)
theorem fail_25_valid_Kbar_2 :
    failedChecks { slackPassCert with Kbar_2 := ofNatPair 19 10, P3 := ofNatPair 19 10 } =
      [ "gate0.known_lower_bound.P3"
      , "gate0.monotonicity.C4_le_Kbar_2"
      , "gate1.validity.Kbar_2" ] := by decide
-- 26. gate1.validity.Kbar_3 (coupled via kbar3_valid_of_P6)
theorem fail_26_valid_Kbar_3 :
    failedChecks { slackPassCert with Kbar_3 := ofNatPair 29 10 } =
      [ "gate0.monotonicity.P6_le_Kbar_3"
      , "gate1.validity.Kbar_3" ] := by decide
-- 27. gate1.validity.Kbar_4
theorem fail_27_valid_Kbar_4 :
    failedChecks { slackPassCert with Kbar_4 := ofNatPair 39 10 } =
      [ "gate1.validity.Kbar_4" ] := by decide
-- 28. gate1.submultiplicative.C5_sq
theorem fail_28_sub_C5_sq :
    failedChecks { slackPassCert with C5_sq := ofNat 7 } =
      [ "gate1.submultiplicative.C5_sq" ] := by decide
-- 29. gate1.submultiplicative.C7_sq
theorem fail_29_sub_C7_sq :
    failedChecks { slackPassCert with C7_sq := ofNat 11 } =
      [ "gate1.submultiplicative.C7_sq" ] := by decide
-- 30. gate1.submultiplicative.C9_sq
theorem fail_30_sub_C9_sq :
    failedChecks { slackPassCert with C9_sq := ofNat 26 } =
      [ "gate1.submultiplicative.C9_sq" ] := by decide
-- 31. gate1.submultiplicative.C7_x_Cbar7
theorem fail_31_sub_C7_x_Cbar7 :
    failedChecks { slackPassCert with C7_x_Cbar7 := ofNat 8 } =
      [ "gate1.submultiplicative.C7_x_Cbar7" ] := by decide
-- 32. gate2.C5 (precision trap: 2.23606² = 4.9999643236 < 5)
theorem fail_32_gate2_C5_sqrt_trap :
    failedChecks { slackPassCert with
      C5 := ofNatPair 223606 100000, Cbar7 := ofNatPair 215 100, C5_sq := ofNat 5 } =
      [ "gate1.submultiplicative.C5_sq", "gate2.C5" ] := by decide
-- 33. gate3.C7_below_vartheta (also tested above in test_marginTrapC7_fails_margin)
theorem fail_33_gate3_C7 :
    verifySpecies2Bool marginTrapC7 = false := by decide
-- 34. gate3.Cbar7_above_vartheta (coupled with sub_C7_x_Cbar7, dual_C7_Cbar7)
theorem fail_34_gate3_Cbar7 :
    failedChecks marginTrapCbar7 =
      [ "gate1.submultiplicative.C7_x_Cbar7"
      , "gate3.Cbar7_above_vartheta"
      , "complement_duality.C7_Cbar7" ] := by decide
-- 35. complement_duality.C7_Cbar7 (coupled via c7_cbar7_duality_of_submult)
theorem fail_35_dual_C7_Cbar7 :
    failedChecks { slackPassCert with C7 := ofNatPair 326 100, Cbar7 := ofNatPair 214 100 } =
      [ "gate1.submultiplicative.C7_x_Cbar7"
      , "complement_duality.C7_Cbar7" ] := by decide
-- 36. complement_duality.C9_Cbar9
theorem fail_36_dual_C9_Cbar9 :
    failedChecks { slackPassCert with
      C9 := ofNatPair 44 10, Cbar9 := ofNat 2, C9_sq := ofNat 19 } =
      [ "complement_duality.C9_Cbar9" ] := by decide
-- 37. complement_duality.Pet_Petbar
theorem fail_37_dual_Pet_Petbar :
    failedChecks { slackPassCert with Pet := ofNatPair 49 10, Petbar := ofNat 2 } =
      [ "complement_duality.Pet_Petbar" ] := by decide

-- Also verify negative `C9`, `C13`, `C5` are rejected even though their squares exceed 18, 39, 5!
theorem fail_neg_C5_rejected :
    ExactRat.geSqrtB 5 (mkRat (-9) 4) = false := by decide
theorem fail_neg_C9_rejected :
    ExactRat.geSqrtB 18 (mkRat (-9) 2) = false := by decide
theorem fail_neg_C13_rejected :
    ExactRat.geSqrtB 39 (mkRat (-25) 4) = false := by decide

end Species2V8Verifier

/-! ## 7. Pure-Kernel Axiom Audit -/

#print axioms Species2V8Verifier.minpoly_varthetaC7_bracket
#print axioms Species2V8Verifier.minpoly_varthetaC7Comp_bracket
#print axioms Species2V8Verifier.vartheta_brackets_ordered
#print axioms Species2V8Verifier.Species2Key.allKeys_length
#print axioms Species2V8Verifier.Species2Key.allKeys_nodup
#print axioms Species2V8Verifier.Species2Key.mem_allKeys
#print axioms Species2V8Verifier.Species2Key.hasAllKeysBool_eq_true_iff
#print axioms Species2V8Verifier.verifySpecies2Bool_eq_true_iff
#print axioms Species2V8Verifier.failedChecks_eq_nil_iff
#print axioms Species2V8Verifier.verifySpecies2_implies_gate3_no_margin
#print axioms Species2V8Verifier.c7_le_c9_of_bounds
#print axioms Species2V8Verifier.c7_le_pet_of_bounds
#print axioms Species2V8Verifier.cbar7_gt_gate3_of_c7_duality
#print axioms Species2V8Verifier.test_samplePass_passes
#print axioms Species2V8Verifier.test_lovaszTheta_fails_gate3
#print axioms Species2V8Verifier.test_p2w22_exact_fails
#print axioms Species2V8Verifier.test_p2w04_exact_fails
#print axioms Species2V8Verifier.test_p2w11_style_fails
#print axioms Species2V8Verifier.fail_09_lb_C9_sqrt_trap
#print axioms Species2V8Verifier.fail_12_lb_C13_sqrt_trap
#print axioms Species2V8Verifier.fail_32_gate2_C5_sqrt_trap
#print axioms Species2V8Verifier.fail_34_gate3_Cbar7
#print axioms Species2V8Verifier.fail_36_dual_C9_Cbar9
#print axioms Species2V8Verifier.fail_37_dual_Pet_Petbar

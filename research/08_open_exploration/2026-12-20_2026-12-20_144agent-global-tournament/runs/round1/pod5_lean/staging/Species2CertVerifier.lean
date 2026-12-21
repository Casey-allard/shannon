/-!
# Species 2 Finite-Poset Rational Certificate Verifier (Pure Lean 4.32.2)

Standalone, zero-dependency (core/`Init` only) Lean 4 rational-arithmetic verifier
for the Species 2 tournament gates plus complement duality:

1. **Gate 1 (Validity & Submultiplicativity on finite poset):**
   - `K̄_m ≥ m` for `m ∈ {2, 3, 4}`
   - `0 ≤ C₅`, `0 ≤ C₇`, `0 ≤ C̄₇`
   - `C₅² ≤ C₅ · C₅`, `C₇² ≤ C₇ · C₇`, `C₇⊠C̄₇ ≤ C₇ · C̄₇`
2. **Gate 2 (`C₅` Calibration):**
   - `5 ≤ C₅ · C₅` (with `0 ≤ C₅`, exact rational equivalent of `C₅ ≥ √5`)
3. **Gate 3 (Strict beat of Lovász `ϑ` thresholds):**
   - `C₇ < vtUB`
   - `vtCompLB < C̄₇`
4. **Complement Duality:**
   - `7 ≤ C₇ · C̄₇`

Also included:
- Parameterized `checkSpecies2Cert cert vtUB vtCompLB` with two concrete wrappers:
  * `checkSpecies2CertDefault` using the tournament prompt thresholds
    `vtUB = 33176672073940954 / 10^16` (`3.3176672073940954 > ϑ(C₇)`) and
    `vtCompLB = 2109916264174742 / 10^15` (`2.109916264174742 < ϑ(C̄₇)`).
  * `checkSpecies2CertSound` using strictly inner-safe rational thresholds
    `varthetaC7LB = 33176672073940953 / 10^16` (`< ϑ(C₇)`) and
    `varthetaCbar7UB = 2109916264174743 / 10^15` (`> ϑ(C̄₇)`),
    so passing guarantees strict separation from the true algebraic `ϑ(C₇)` and `ϑ(C̄₇)`.
- Extended `Species2CertV7` and `checkSpecies2CertV7` mirroring Gate v7's known
  `α` lower bounds and co-homomorphism monotonicities (`P₃`, `C₄`, `P₆`, `C₉`, `Pet`,
  `C̄₇ ≤ C₅ ≤ C₇`).
- Exact integer-polynomial enclosure of `cos(π/7)` via `P(c) = 8c³ - 4c² - 4c + 1`
  on `(900968867902419126/10^18, 900968867902419127/10^18)` and rational monotonicity
  lemmas placing `7r/(1+r)` strictly inside `(varthetaC7LB, varthetaC7UB)` and
  `(1+r)/r` strictly inside `(varthetaCbar7LB, varthetaCbar7UB)`.
- Pure-kernel `decide` unit tests:
  * **SYNTHETIC** positive certificate (unit test only — NOT a candidate for `Θ(C₇)`!).
  * Negative controls catching every gate failure, sign trap, complement-duality
    failure, and Lovász-boundary equality.

Note on scope: passing `checkSpecies2Cert` verifies the *finite* rational
inequalities on the certificate fields only. It does NOT establish global
`G ⊠ H` submultiplicativity or global co-homomorphism monotonicity of an
underlying graph functional.

Verification discipline: zero `sorry`, zero `admit`, zero `native_decide`,
zero external imports.
-/

namespace Species2CertVerifier

/-! ## 1. Exact Unreduced Rationals `RatQ` over Core `Int` / `Nat` -/

/-- An exact rational number `num / den` with strictly positive denominator `den`. -/
structure RatQ where
  num : Int
  den : Nat
  den_pos : 0 < den
  deriving Repr

namespace RatQ

def ofInt (n : Int) : RatQ :=
  ⟨n, 1, Nat.zero_lt_one⟩

def ofNat (n : Nat) : RatQ :=
  ⟨(n : Int), 1, Nat.zero_lt_one⟩

def ofFrac (num : Int) (den : Nat) (h : 0 < den := by decide) : RatQ :=
  ⟨num, den, h⟩

def zero : RatQ := ofNat 0
def one : RatQ := ofNat 1

def neg (a : RatQ) : RatQ :=
  ⟨-a.num, a.den, a.den_pos⟩

def add (a b : RatQ) : RatQ :=
  ⟨a.num * (b.den : Int) + b.num * (a.den : Int), a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def sub (a b : RatQ) : RatQ :=
  ⟨a.num * (b.den : Int) - b.num * (a.den : Int), a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def mul (a b : RatQ) : RatQ :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

/-- Cross-multiplied rational equality. -/
def eqv (a b : RatQ) : Prop :=
  a.num * (b.den : Int) = b.num * (a.den : Int)

/-- Cross-multiplied rational `≤`. -/
def le (a b : RatQ) : Prop :=
  a.num * (b.den : Int) ≤ b.num * (a.den : Int)

/-- Cross-multiplied rational `<`. -/
def lt (a b : RatQ) : Prop :=
  a.num * (b.den : Int) < b.num * (a.den : Int)

instance : DecidableRel eqv := fun a b =>
  inferInstanceAs (Decidable (a.num * (b.den : Int) = b.num * (a.den : Int)))

instance : DecidableRel le := fun a b =>
  inferInstanceAs (Decidable (a.num * (b.den : Int) ≤ b.num * (a.den : Int)))

instance : DecidableRel lt := fun a b =>
  inferInstanceAs (Decidable (a.num * (b.den : Int) < b.num * (a.den : Int)))

def eqvB (a b : RatQ) : Bool := decide (eqv a b)
def leB (a b : RatQ) : Bool := decide (le a b)
def ltB (a b : RatQ) : Bool := decide (lt a b)

theorem eqvB_eq_true_iff (a b : RatQ) : eqvB a b = true ↔ eqv a b := by
  simp [eqvB]

theorem leB_eq_true_iff (a b : RatQ) : leB a b = true ↔ le a b := by
  simp [leB]

theorem ltB_eq_true_iff (a b : RatQ) : ltB a b = true ↔ lt a b := by
  simp [ltB]

theorem den_int_pos (a : RatQ) : (0 : Int) < (a.den : Int) :=
  Int.natCast_pos.mpr a.den_pos

theorem zero_le_iff (a : RatQ) : le zero a ↔ 0 ≤ a.num := by
  simp [le, zero, ofNat]

theorem zero_lt_iff (a : RatQ) : lt zero a ↔ 0 < a.num := by
  simp [lt, zero, ofNat]

theorem le_refl (a : RatQ) : le a a :=
  Int.le_refl _

theorem le_of_lt {a b : RatQ} (h : lt a b) : le a b :=
  Int.le_of_lt h

theorem eqv_refl (a : RatQ) : eqv a a := rfl

theorem eqv_symm {a b : RatQ} (h : eqv a b) : eqv b a := h.symm

theorem le_trans {a b c : RatQ} (hab : le a b) (hbc : le b c) : le a c := by
  unfold le at hab hbc ⊢
  have hb : (0 : Int) < (b.den : Int) := den_int_pos b
  have ha : (0 : Int) ≤ (a.den : Int) := Int.le_of_lt (den_int_pos a)
  have hc : (0 : Int) ≤ (c.den : Int) := Int.le_of_lt (den_int_pos c)
  have h1 : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hab hc
  have h2 : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hbc ha
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : (a.num * (c.den : Int)) * (b.den : Int) ≤ (c.num * (a.den : Int)) * (b.den : Int) := by
    have hl : (a.num * (c.den : Int)) * (b.den : Int) = a.num * (b.den : Int) * (c.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
    have hr : (c.num * (a.den : Int)) * (b.den : Int) = c.num * (b.den : Int) * (a.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (b.den : Int), ← Int.mul_assoc]
    rw [hl, hr]
    exact Int.le_trans h1 (hmid ▸ h2)
  exact Int.le_of_mul_le_mul_right h3 hb

theorem lt_of_lt_of_le {a b c : RatQ} (hab : lt a b) (hbc : le b c) : lt a c := by
  unfold lt at hab ⊢
  unfold le at hbc
  have hb : (0 : Int) < (b.den : Int) := den_int_pos b
  have ha : (0 : Int) ≤ (a.den : Int) := Int.le_of_lt (den_int_pos a)
  have hc : (0 : Int) < (c.den : Int) := den_int_pos c
  have h1 : a.num * (b.den : Int) * (c.den : Int) < b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_lt_mul_of_pos_right hab hc
  have h2 : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hbc ha
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : (a.num * (c.den : Int)) * (b.den : Int) < (c.num * (a.den : Int)) * (b.den : Int) := by
    have hl : (a.num * (c.den : Int)) * (b.den : Int) = a.num * (b.den : Int) * (c.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
    have hr : (c.num * (a.den : Int)) * (b.den : Int) = c.num * (b.den : Int) * (a.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (b.den : Int), ← Int.mul_assoc]
    rw [hl, hr]
    exact Int.lt_of_lt_of_le h1 (hmid ▸ h2)
  exact Int.lt_of_mul_lt_mul_right h3 (Int.le_of_lt hb)

theorem lt_of_le_of_lt {a b c : RatQ} (hab : le a b) (hbc : lt b c) : lt a c := by
  unfold le at hab
  unfold lt at hbc ⊢
  have hb : (0 : Int) < (b.den : Int) := den_int_pos b
  have ha : (0 : Int) < (a.den : Int) := den_int_pos a
  have hc : (0 : Int) ≤ (c.den : Int) := Int.le_of_lt (den_int_pos c)
  have h1 : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hab hc
  have h2 : b.num * (c.den : Int) * (a.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_lt_mul_of_pos_right hbc ha
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : (a.num * (c.den : Int)) * (b.den : Int) < (c.num * (a.den : Int)) * (b.den : Int) := by
    have hl : (a.num * (c.den : Int)) * (b.den : Int) = a.num * (b.den : Int) * (c.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
    have hr : (c.num * (a.den : Int)) * (b.den : Int) = c.num * (b.den : Int) * (a.den : Int) := by
      rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (b.den : Int), ← Int.mul_assoc]
    rw [hl, hr]
    exact Int.lt_of_le_of_lt h1 (hmid ▸ h2)
  exact Int.lt_of_mul_lt_mul_right h3 (Int.le_of_lt hb)

theorem lt_trans {a b c : RatQ} (hab : lt a b) (hbc : lt b c) : lt a c :=
  lt_of_lt_of_le hab (le_of_lt hbc)

theorem lt_irrefl (a : RatQ) : ¬ lt a a :=
  Int.lt_irrefl _

theorem not_le_of_lt {a b : RatQ} (h : lt a b) : ¬ le b a := by
  intro hba
  exact lt_irrefl a (lt_of_lt_of_le h hba)

theorem le_of_eqv {a b : RatQ} (h : eqv a b) : le a b := by
  unfold le
  exact Int.le_of_eq h

theorem mul_comm (a b : RatQ) : eqv (mul a b) (mul b a) := by
  unfold eqv mul
  have hnum : a.num * b.num = b.num * a.num := Int.mul_comm _ _
  have hden : ((b.den * a.den : Nat) : Int) = ((a.den * b.den : Nat) : Int) := by
    rw [Nat.mul_comm]
  rw [hnum, hden]

theorem mul_le_mul_of_nonneg_right {a b c : RatQ} (hab : le a b) (hc : le zero c) :
    le (mul a c) (mul b c) := by
  unfold le mul
  have hc_num : 0 ≤ c.num := (zero_le_iff c).mp hc
  have hprod_nn : 0 ≤ c.num * (c.den : Int) :=
    Int.mul_nonneg hc_num (Int.le_of_lt (den_int_pos c))
  have hstep : (a.num * (b.den : Int)) * (c.num * (c.den : Int)) ≤
      (b.num * (a.den : Int)) * (c.num * (c.den : Int)) :=
    Int.mul_le_mul_of_nonneg_right hab hprod_nn
  have hl : a.num * c.num * ((b.den * c.den : Nat) : Int) =
      (a.num * (b.den : Int)) * (c.num * (c.den : Int)) := by
    rw [Int.natCast_mul]
    simp only [Int.mul_assoc, Int.mul_left_comm]
  have hr : b.num * c.num * ((a.den * c.den : Nat) : Int) =
      (b.num * (a.den : Int)) * (c.num * (c.den : Int)) := by
    rw [Int.natCast_mul]
    simp only [Int.mul_assoc, Int.mul_left_comm]
  rw [hl, hr]
  exact hstep

theorem mul_le_mul_of_nonneg_left {a b c : RatQ} (ha : le zero a) (hbc : le b c) :
    le (mul a b) (mul a c) := by
  have h := mul_le_mul_of_nonneg_right hbc ha
  exact le_trans (le_of_eqv (mul_comm a b)) (le_trans h (le_of_eqv (mul_comm c a)))

theorem mul_lt_mul_of_pos_right {a b c : RatQ} (hab : lt a b) (hc : lt zero c) :
    lt (mul a c) (mul b c) := by
  unfold lt mul
  have hc_num : 0 < c.num := (zero_lt_iff c).mp hc
  have hprod_pos : 0 < c.num * (c.den : Int) :=
    Int.mul_pos hc_num (den_int_pos c)
  have hstep : (a.num * (b.den : Int)) * (c.num * (c.den : Int)) <
      (b.num * (a.den : Int)) * (c.num * (c.den : Int)) :=
    Int.mul_lt_mul_of_pos_right hab hprod_pos
  have hl : a.num * c.num * ((b.den * c.den : Nat) : Int) =
      (a.num * (b.den : Int)) * (c.num * (c.den : Int)) := by
    rw [Int.natCast_mul]
    simp only [Int.mul_assoc, Int.mul_left_comm]
  have hr : b.num * c.num * ((a.den * c.den : Nat) : Int) =
      (b.num * (a.den : Int)) * (c.num * (c.den : Int)) := by
    rw [Int.natCast_mul]
    simp only [Int.mul_assoc, Int.mul_left_comm]
  rw [hl, hr]
  exact hstep

theorem mul_zero_eqv (a : RatQ) : eqv (mul a zero) zero := by
  simp [eqv, mul, zero, ofNat]

theorem eq_zero_of_nonneg_of_le_zero {a : RatQ} (hnn : le zero a) (hle : le a zero) :
    eqv a zero := by
  have h1 : 0 ≤ a.num := (zero_le_iff a).mp hnn
  have h2 : a.num ≤ 0 := by
    simpa [le, zero, ofNat, ofInt] using hle
  have h0 : a.num = 0 := Int.le_antisymm h2 h1
  simp [eqv, zero, ofNat, h0]

theorem le_of_le_eqv_left {a b c : RatQ} (h : eqv a b) (hbc : le b c) : le a c :=
  le_trans (le_of_eqv h) hbc

theorem lt_of_eqv_lt {a b c : RatQ} (h : eqv a b) (hbc : lt b c) : lt a c :=
  lt_of_le_of_lt (le_of_eqv h) hbc

theorem lt_of_lt_eqv {a b c : RatQ} (hab : lt a b) (h : eqv b c) : lt a c :=
  lt_of_lt_of_le hab (le_of_eqv h)

theorem mul_eqv_congr_right {a b c : RatQ} (h : eqv b c) : eqv (mul a b) (mul a c) := by
  unfold eqv at h
  unfold eqv mul
  rw [Int.natCast_mul, Int.natCast_mul]
  calc
    a.num * b.num * ((a.den : Int) * (c.den : Int))
        = (a.num * (a.den : Int)) * (b.num * (c.den : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm]
    _ = (a.num * (a.den : Int)) * (c.num * (b.den : Int)) := by rw [h]
    _ = a.num * c.num * ((a.den : Int) * (b.den : Int)) := by
            simp only [Int.mul_assoc, Int.mul_left_comm]

theorem eqv_trans {a b c : RatQ} (hab : eqv a b) (hbc : eqv b c) : eqv a c := by
  unfold eqv at hab hbc ⊢
  have hb : (b.den : Int) ≠ 0 := Int.ne_of_gt (den_int_pos b)
  have h1 : a.num * (b.den : Int) * (c.den : Int) = b.num * (a.den : Int) * (c.den : Int) := by
    rw [hab]
  have h2 : b.num * (c.den : Int) * (a.den : Int) = c.num * (b.den : Int) * (a.den : Int) := by
    rw [hbc]
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    rw [Int.mul_assoc, Int.mul_comm (a.den : Int) (c.den : Int), ← Int.mul_assoc]
  have h3 : (a.num * (c.den : Int)) * (b.den : Int) = (c.num * (a.den : Int)) * (b.den : Int) := by
    calc
      (a.num * (c.den : Int)) * (b.den : Int)
          = a.num * (b.den : Int) * (c.den : Int) := by
              rw [Int.mul_assoc, Int.mul_comm (c.den : Int) (b.den : Int), ← Int.mul_assoc]
      _ = b.num * (a.den : Int) * (c.den : Int) := h1
      _ = b.num * (c.den : Int) * (a.den : Int) := hmid
      _ = c.num * (b.den : Int) * (a.den : Int) := h2
      _ = (c.num * (a.den : Int)) * (b.den : Int) := by
              rw [Int.mul_assoc, Int.mul_comm (b.den : Int) (a.den : Int), ← Int.mul_assoc]
  exact Int.eq_of_mul_eq_mul_right hb h3

end RatQ

/-! ## 2. Exact `ϑ(C₇)` and `ϑ(C̄₇)` Rational Endpoints & Cubic Enclosure -/

/-- Exact rational upper bound matching prompt threshold `3.3176672073940954` (`> ϑ(C₇)` by ~7.27e-18). -/
def varthetaC7UB : RatQ :=
  RatQ.ofFrac 33176672073940954 (10 ^ 16)

/-- Strictly conservative rational lower bound `3.3176672073940953` (`< ϑ(C₇)` by ~9.27e-17).
Any `C₇ < varthetaC7LB` is rigorously proved `< ϑ(C₇)`. -/
def varthetaC7LB : RatQ :=
  RatQ.ofFrac 33176672073940953 (10 ^ 16)

/-- Exact rational lower bound matching prompt threshold `2.109916264174742` (`< ϑ(C̄₇)` by ~3.83e-16). -/
def varthetaCbar7LB : RatQ :=
  RatQ.ofFrac 2109916264174742 (10 ^ 15)

/-- Strictly conservative rational upper bound `2.109916264174743` (`> ϑ(C̄₇)` by ~6.17e-16).
Any `C̄₇ > varthetaCbar7UB` is rigorously proved `> ϑ(C̄₇)`. -/
def varthetaCbar7UB : RatQ :=
  RatQ.ofFrac 2109916264174743 (10 ^ 15)

/-- Common denominator `10^18` for the rational enclosure of `cos(π/7)`. -/
def cosPi7Den : Nat := 10 ^ 18

/-- Lower endpoint numerator for `cos(π/7) ∈ (cosPi7Lo / 10^18, cosPi7Hi / 10^18)`. -/
def cosPi7LoNum : Int := 900968867902419126

/-- Upper endpoint numerator for `cos(π/7) ∈ (cosPi7Lo / 10^18, cosPi7Hi / 10^18)`. -/
def cosPi7HiNum : Int := 900968867902419127

def cosPi7Lo : RatQ := RatQ.ofFrac cosPi7LoNum cosPi7Den (by decide)
def cosPi7Hi : RatQ := RatQ.ofFrac cosPi7HiNum cosPi7Den (by decide)

/-- Homogenized minimal polynomial of `cos(π/7)`: `q³ · (8(p/q)³ - 4(p/q)² - 4(p/q) + 1)`. -/
def cosPi7PolyHom (p q : Int) : Int :=
  8 * p * p * p - 4 * p * p * q - 4 * p * q * q + q * q * q

theorem cosPi7_bracket_neg : cosPi7PolyHom cosPi7LoNum (cosPi7Den : Int) < 0 := by
  decide

theorem cosPi7_bracket_pos : 0 < cosPi7PolyHom cosPi7HiNum (cosPi7Den : Int) := by
  decide

theorem cosPi7_endpoints_ordered : 0 < cosPi7LoNum ∧ cosPi7LoNum < cosPi7HiNum ∧ cosPi7HiNum < (cosPi7Den : Int) := by
  decide

/-- Cross-multiplied certificate that `7 * cosPi7Lo / (1 + cosPi7Lo) > varthetaC7LB`
and `7 * cosPi7Hi / (1 + cosPi7Hi) < varthetaC7UB`. -/
theorem varthetaC7_enclosure_endpoints :
    varthetaC7LB.num * ((cosPi7Den : Int) + cosPi7LoNum) < 7 * cosPi7LoNum * (varthetaC7LB.den : Int) ∧
    7 * cosPi7HiNum * (varthetaC7UB.den : Int) < varthetaC7UB.num * ((cosPi7Den : Int) + cosPi7HiNum) := by
  decide

/-- Cross-multiplied certificate that `(1 + cosPi7Hi) / cosPi7Hi > varthetaCbar7LB`
and `(1 + cosPi7Lo) / cosPi7Lo < varthetaCbar7UB`. -/
theorem varthetaCbar7_enclosure_endpoints :
    varthetaCbar7LB.num * cosPi7HiNum < ((cosPi7Den : Int) + cosPi7HiNum) * (varthetaCbar7LB.den : Int) ∧
    ((cosPi7Den : Int) + cosPi7LoNum) * (varthetaCbar7UB.den : Int) < varthetaCbar7UB.num * cosPi7LoNum := by
  decide

/-- The inner and outer rational bounds bracket `7` cleanly. -/
theorem vartheta_product_brackets_seven :
    RatQ.lt (RatQ.mul varthetaC7LB varthetaCbar7LB) (RatQ.ofNat 7) ∧
    RatQ.lt (RatQ.ofNat 7) (RatQ.mul varthetaC7UB varthetaCbar7UB) := by
  decide

/-- Rational `ϑ(c) = 7c / (1 + c)` for `c > 0`. -/
def thetaFromCos (c : RatQ) (hc : 0 < c.num) : RatQ :=
  ⟨7 * c.num, c.den + c.num.toNat, by omega⟩

/-- Rational `ϑ̄(c) = (1 + c) / c` for `c > 0`. -/
def thetaCompFromCos (c : RatQ) (hc : 0 < c.num) : RatQ :=
  ⟨(c.den : Int) + c.num, c.num.toNat, by omega⟩

/-- For any rational `c` in `(cosPi7Lo, cosPi7Hi)`, `thetaFromCos c` lies strictly in
`(varthetaC7LB, varthetaC7UB)` and `thetaCompFromCos c` lies strictly in
`(varthetaCbar7LB, varthetaCbar7UB)`. -/
theorem theta_enclosure_for_rational_in_bracket (c : RatQ) (hc : 0 < c.num)
    (hlo : RatQ.lt cosPi7Lo c) (hhi : RatQ.lt c cosPi7Hi) :
    RatQ.lt varthetaC7LB (thetaFromCos c hc) ∧
    RatQ.lt (thetaFromCos c hc) varthetaC7UB ∧
    RatQ.lt varthetaCbar7LB (thetaCompFromCos c hc) ∧
    RatQ.lt (thetaCompFromCos c hc) varthetaCbar7UB := by
  have hc_toNat : (c.num.toNat : Int) = c.num := Int.toNat_of_nonneg (Int.le_of_lt hc)
  have hden_pos : (0 : Int) < (c.den : Int) := RatQ.den_int_pos c
  have hlo_num_pos : (0 : Int) < cosPi7LoNum := cosPi7_endpoints_ordered.1
  have hhi_num_pos : (0 : Int) < cosPi7HiNum :=
    Int.lt_trans hlo_num_pos cosPi7_endpoints_ordered.2.1
  have hq_pos : (0 : Int) < (cosPi7Den : Int) := by decide
  have hvt_lo := varthetaC7_enclosure_endpoints.1
  have hvt_hi := varthetaC7_enclosure_endpoints.2
  have hvtc_lo := varthetaCbar7_enclosure_endpoints.1
  have hvtc_hi := varthetaCbar7_enclosure_endpoints.2
  -- Monotonicity of 7c/(1+c): a < b (both > 0) implies 7a/(1+a) < 7b/(1+b)
  have hmono_up : ∀ (a b : RatQ) (ha : 0 < a.num) (hb : 0 < b.num),
      RatQ.lt a b → RatQ.lt (thetaFromCos a ha) (thetaFromCos b hb) := by
    intro a b ha hb hab
    unfold RatQ.lt thetaFromCos
    have ha_t : (a.num.toNat : Int) = a.num := Int.toNat_of_nonneg (Int.le_of_lt ha)
    have hb_t : (b.num.toNat : Int) = b.num := Int.toNat_of_nonneg (Int.le_of_lt hb)
    have hab' : a.num * (b.den : Int) < b.num * (a.den : Int) := hab
    have h7 : 0 < (7 : Int) := by decide
    have hstep : 7 * a.num * (b.den : Int) < 7 * b.num * (a.den : Int) := by
      have h1 := Int.mul_lt_mul_of_pos_left hab' h7
      simpa only [Int.mul_assoc] using h1
    rw [Int.natCast_add, Int.natCast_add, ha_t, hb_t]
    have hl : 7 * a.num * ((b.den : Int) + b.num) = 7 * a.num * (b.den : Int) + 7 * a.num * b.num :=
      Int.mul_add _ _ _
    have hr : 7 * b.num * ((a.den : Int) + a.num) = 7 * b.num * (a.den : Int) + 7 * b.num * a.num :=
      Int.mul_add _ _ _
    rw [hl, hr, Int.mul_assoc 7 b.num a.num, Int.mul_comm b.num a.num, ← Int.mul_assoc 7 a.num b.num]
    omega
  -- Antitonicity of (1+c)/c: a < b (both > 0) implies (1+b)/b < (1+a)/a
  have hmono_dn : ∀ (a b : RatQ) (ha : 0 < a.num) (hb : 0 < b.num),
      RatQ.lt a b → RatQ.lt (thetaCompFromCos b hb) (thetaCompFromCos a ha) := by
    intro a b ha hb hab
    unfold RatQ.lt thetaCompFromCos
    have ha_t : (a.num.toNat : Int) = a.num := Int.toNat_of_nonneg (Int.le_of_lt ha)
    have hb_t : (b.num.toNat : Int) = b.num := Int.toNat_of_nonneg (Int.le_of_lt hb)
    have hab' : a.num * (b.den : Int) < b.num * (a.den : Int) := hab
    rw [ha_t, hb_t]
    have hl : ((b.den : Int) + b.num) * a.num = a.num * (b.den : Int) + b.num * a.num := by
      rw [Int.add_mul, Int.mul_comm (b.den : Int) a.num]
    have hr : ((a.den : Int) + a.num) * b.num = b.num * (a.den : Int) + b.num * a.num := by
      rw [Int.add_mul, Int.mul_comm (a.den : Int) b.num, Int.mul_comm a.num b.num]
    rw [hl, hr]
    omega
  have h1 : RatQ.lt varthetaC7LB (thetaFromCos cosPi7Lo hlo_num_pos) := by
    unfold RatQ.lt thetaFromCos
    have hlt_t : (cosPi7LoNum.toNat : Int) = cosPi7LoNum :=
      Int.toNat_of_nonneg (Int.le_of_lt hlo_num_pos)
    simpa [cosPi7Lo, RatQ.ofFrac, Int.natCast_add, hlt_t] using hvt_lo
  have h2 : RatQ.lt (thetaFromCos cosPi7Hi hhi_num_pos) varthetaC7UB := by
    unfold RatQ.lt thetaFromCos
    have hht_t : (cosPi7HiNum.toNat : Int) = cosPi7HiNum :=
      Int.toNat_of_nonneg (Int.le_of_lt hhi_num_pos)
    simpa [cosPi7Hi, RatQ.ofFrac, Int.natCast_add, hht_t] using hvt_hi
  have h3 : RatQ.lt varthetaCbar7LB (thetaCompFromCos cosPi7Hi hhi_num_pos) := by
    unfold RatQ.lt thetaCompFromCos
    have hht_t : (cosPi7HiNum.toNat : Int) = cosPi7HiNum :=
      Int.toNat_of_nonneg (Int.le_of_lt hhi_num_pos)
    simpa [cosPi7Hi, RatQ.ofFrac, hht_t] using hvtc_lo
  have h4 : RatQ.lt (thetaCompFromCos cosPi7Lo hlo_num_pos) varthetaCbar7UB := by
    unfold RatQ.lt thetaCompFromCos
    have hlt_t : (cosPi7LoNum.toNat : Int) = cosPi7LoNum :=
      Int.toNat_of_nonneg (Int.le_of_lt hlo_num_pos)
    simpa [cosPi7Lo, RatQ.ofFrac, hlt_t] using hvtc_hi
  exact ⟨
    RatQ.lt_trans h1 (hmono_up cosPi7Lo c hlo_num_pos hc hlo),
    RatQ.lt_trans (hmono_up c cosPi7Hi hc hhi_num_pos hhi) h2,
    RatQ.lt_trans h3 (hmono_dn c cosPi7Hi hc hhi_num_pos hhi),
    RatQ.lt_trans (hmono_dn cosPi7Lo c hlo_num_pos hc hlo) h4
  ⟩

/-! ## 3. Species 2 Certificate Record, Checker, and Soundness Theorem -/

/-- The 9 required rational values of a Species 2 finite-poset certificate. -/
structure Species2Cert where
  Kbar2 : RatQ
  Kbar3 : RatQ
  Kbar4 : RatQ
  C5 : RatQ
  C7 : RatQ
  Cbar7 : RatQ
  C5sq : RatQ
  C7sq : RatQ
  C7xCbar7 : RatQ
  deriving Repr

/-- Mathematical specification of Gate 1, Gate 2, Gate 3, and complement duality. -/
structure Species2Spec (cert : Species2Cert) (vtUB vtCompLB : RatQ) : Prop where
  kbar2_valid : RatQ.le (RatQ.ofNat 2) cert.Kbar2
  kbar3_valid : RatQ.le (RatQ.ofNat 3) cert.Kbar3
  kbar4_valid : RatQ.le (RatQ.ofNat 4) cert.Kbar4
  c5_nonneg : RatQ.le RatQ.zero cert.C5
  c7_nonneg : RatQ.le RatQ.zero cert.C7
  cbar7_nonneg : RatQ.le RatQ.zero cert.Cbar7
  c5_sq_submult : RatQ.le cert.C5sq (RatQ.mul cert.C5 cert.C5)
  c7_sq_submult : RatQ.le cert.C7sq (RatQ.mul cert.C7 cert.C7)
  c7_cbar7_submult : RatQ.le cert.C7xCbar7 (RatQ.mul cert.C7 cert.Cbar7)
  c5_gate2 : RatQ.le (RatQ.ofNat 5) (RatQ.mul cert.C5 cert.C5)
  c7_gate3 : RatQ.lt cert.C7 vtUB
  cbar7_gate3 : RatQ.lt vtCompLB cert.Cbar7
  complement_duality : RatQ.le (RatQ.ofNat 7) (RatQ.mul cert.C7 cert.Cbar7)

/-- Reusable boolean rational-arithmetic verifier for all 3 Species 2 gates
plus complement duality. -/
def checkSpecies2Cert (cert : Species2Cert) (vtUB vtCompLB : RatQ) : Bool :=
  RatQ.leB (RatQ.ofNat 2) cert.Kbar2 &&
  RatQ.leB (RatQ.ofNat 3) cert.Kbar3 &&
  RatQ.leB (RatQ.ofNat 4) cert.Kbar4 &&
  RatQ.leB RatQ.zero cert.C5 &&
  RatQ.leB RatQ.zero cert.C7 &&
  RatQ.leB RatQ.zero cert.Cbar7 &&
  RatQ.leB cert.C5sq (RatQ.mul cert.C5 cert.C5) &&
  RatQ.leB cert.C7sq (RatQ.mul cert.C7 cert.C7) &&
  RatQ.leB cert.C7xCbar7 (RatQ.mul cert.C7 cert.Cbar7) &&
  RatQ.leB (RatQ.ofNat 5) (RatQ.mul cert.C5 cert.C5) &&
  RatQ.ltB cert.C7 vtUB &&
  RatQ.ltB vtCompLB cert.Cbar7 &&
  RatQ.leB (RatQ.ofNat 7) (RatQ.mul cert.C7 cert.Cbar7)

/-- Convenience wrapper using the tournament prompt thresholds
(`3.3176672073940954` and `2.109916264174742`). -/
def checkSpecies2CertDefault (cert : Species2Cert) : Bool :=
  checkSpecies2Cert cert varthetaC7UB varthetaCbar7LB

/-- Strictly conservative wrapper guaranteeing separation from true algebraic
`ϑ(C₇)` and `ϑ(C̄₇)` (`3.3176672073940953` and `2.109916264174743`). -/
def checkSpecies2CertSound (cert : Species2Cert) : Bool :=
  checkSpecies2Cert cert varthetaC7LB varthetaCbar7UB

/-- Exact soundness theorem: `checkSpecies2Cert` returns `true` if and only if
every inequality in `Species2Spec` holds over `ℚ`. -/
theorem checkSpecies2Cert_sound {cert : Species2Cert} {vtUB vtCompLB : RatQ}
    (h : checkSpecies2Cert cert vtUB vtCompLB = true) :
    Species2Spec cert vtUB vtCompLB := by
  simp only [checkSpecies2Cert, Bool.and_eq_true, RatQ.leB_eq_true_iff, RatQ.ltB_eq_true_iff] at h
  rcases h with
    ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨h1, h2⟩, h3⟩, h4⟩, h5⟩, h6⟩, h7⟩, h8⟩, h9⟩, h10⟩, h11⟩, h12⟩, h13⟩
  exact ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13⟩

/-- Completeness direction: `Species2Spec` implies `checkSpecies2Cert = true`. -/
theorem checkSpecies2Cert_complete {cert : Species2Cert} {vtUB vtCompLB : RatQ}
    (h : Species2Spec cert vtUB vtCompLB) :
    checkSpecies2Cert cert vtUB vtCompLB = true := by
  simp only [checkSpecies2Cert, Bool.and_eq_true, RatQ.leB_eq_true_iff, RatQ.ltB_eq_true_iff]
  exact ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨h.kbar2_valid, h.kbar3_valid⟩, h.kbar4_valid⟩, h.c5_nonneg⟩,
    h.c7_nonneg⟩, h.cbar7_nonneg⟩, h.c5_sq_submult⟩, h.c7_sq_submult⟩,
    h.c7_cbar7_submult⟩, h.c5_gate2⟩, h.c7_gate3⟩, h.cbar7_gate3⟩, h.complement_duality⟩

/-- Passing the conservative checker implies passing the default prompt-threshold checker. -/
theorem checkSpecies2CertSound_implies_default {cert : Species2Cert}
    (h : checkSpecies2CertSound cert = true) :
    checkSpecies2CertDefault cert = true := by
  have hs := checkSpecies2Cert_sound h
  have hvt : RatQ.lt varthetaC7LB varthetaC7UB := by decide
  have hvtc : RatQ.lt varthetaCbar7LB varthetaCbar7UB := by decide
  exact checkSpecies2Cert_complete {
    hs with
    c7_gate3 := RatQ.lt_trans hs.c7_gate3 hvt
    cbar7_gate3 := RatQ.lt_trans hvtc hs.cbar7_gate3
  }

/-- Pure-rational complement-duality bottleneck theorem (mirrors `ComplementDuality.lean`):
if `0 ≤ C̄₇`, `7 ≤ C₇ · C̄₇`, `0 < vt`, and `vt · vtc = 7`, then `C₇ < vt → vtc < C̄₇`. -/
theorem complement_duality_forces_comp_gt (cert : Species2Cert)
    (hnn_compl : RatQ.le RatQ.zero cert.Cbar7)
    (hprod : RatQ.le (RatQ.ofNat 7) (RatQ.mul cert.C7 cert.Cbar7))
    (vt vtc : RatQ) (hvt_pos : RatQ.lt RatQ.zero vt)
    (hmul : RatQ.eqv (RatQ.mul vt vtc) (RatQ.ofNat 7))
    (hbeat : RatQ.lt cert.C7 vt) :
    RatQ.lt vtc cert.Cbar7 := by
  by_cases hcmp : RatQ.lt vtc cert.Cbar7
  · exact hcmp
  · exfalso
    have hle : RatQ.le cert.Cbar7 vtc := by
      unfold RatQ.lt at hcmp
      unfold RatQ.le
      omega
    have h1 : RatQ.le (RatQ.mul cert.C7 cert.Cbar7) (RatQ.mul vt cert.Cbar7) :=
      RatQ.mul_le_mul_of_nonneg_right (RatQ.le_of_lt hbeat) hnn_compl
    have h2 : RatQ.le (RatQ.mul vt cert.Cbar7) (RatQ.mul vt vtc) :=
      RatQ.mul_le_mul_of_nonneg_left (RatQ.le_of_lt hvt_pos) hle
    have h3 : RatQ.le (RatQ.ofNat 7) (RatQ.mul vt cert.Cbar7) :=
      RatQ.le_trans hprod h1
    have h4 : RatQ.le (RatQ.mul vt vtc) (RatQ.mul vt cert.Cbar7) :=
      RatQ.le_of_le_eqv_left hmul h3
    have hpos_compl : RatQ.lt RatQ.zero cert.Cbar7 := by
      by_cases hp : RatQ.lt RatQ.zero cert.Cbar7
      · exact hp
      · exfalso
        have hle0 : RatQ.le cert.Cbar7 RatQ.zero := by
          unfold RatQ.lt at hp
          unfold RatQ.le
          have : (RatQ.zero.num) = 0 := rfl
          omega
        have hz : RatQ.eqv cert.Cbar7 RatQ.zero := RatQ.eq_zero_of_nonneg_of_le_zero hnn_compl hle0
        have hm0 : RatQ.eqv (RatQ.mul vt cert.Cbar7) RatQ.zero :=
          RatQ.eqv_trans (RatQ.mul_eqv_congr_right hz) (RatQ.mul_zero_eqv vt)
        have h70 : RatQ.le (RatQ.ofNat 7) RatQ.zero :=
          RatQ.le_trans h3 (RatQ.le_of_eqv hm0)
        have hbad : ¬ RatQ.le (RatQ.ofNat 7) RatQ.zero := by decide
        exact hbad h70
    have hstrict : RatQ.lt (RatQ.mul cert.C7 cert.Cbar7) (RatQ.mul vt cert.Cbar7) :=
      RatQ.mul_lt_mul_of_pos_right hbeat hpos_compl
    have h5 : RatQ.lt (RatQ.ofNat 7) (RatQ.mul vt cert.Cbar7) :=
      RatQ.lt_of_le_of_lt hprod hstrict
    have h6 : RatQ.lt (RatQ.mul vt vtc) (RatQ.mul vt cert.Cbar7) :=
      RatQ.lt_of_eqv_lt hmul h5
    exact RatQ.not_le_of_lt h6 h2

/-- Any certificate passing `checkSpecies2CertSound` strictly beats BOTH `7c/(1+c)`
and `(1+c)/c` for every rational `c` in the certified `cos(π/7)` bracket. -/
theorem sound_cert_beats_c7_bracket {cert : Species2Cert}
    (h : checkSpecies2CertSound cert = true)
    (c : RatQ) (hc : 0 < c.num)
    (hlo : RatQ.lt cosPi7Lo c) (hhi : RatQ.lt c cosPi7Hi) :
    RatQ.lt cert.C7 (thetaFromCos c hc) ∧
    RatQ.lt (thetaCompFromCos c hc) cert.Cbar7 := by
  have hs := checkSpecies2Cert_sound h
  have hbr := theta_enclosure_for_rational_in_bracket c hc hlo hhi
  exact ⟨RatQ.lt_trans hs.c7_gate3 hbr.1, RatQ.lt_trans hbr.2.2.2 hs.cbar7_gate3⟩

/-! ## 4. Optional Gate-v7 Extended Checker (Known `α` Lower Bounds & Co-homomorphisms) -/

/-- Extended Species 2 certificate matching the full 14-graph Gate v7 surface. -/
structure Species2CertV7 where
  base : Species2Cert
  P3 : RatQ
  C4 : RatQ
  P6 : RatQ
  C9 : RatQ
  Pet : RatQ
  deriving Repr

/-- Gate v7 checker extending `checkSpecies2Cert` with known `α` lower bounds
and verified co-homomorphism monotonicities. -/
def checkSpecies2CertV7 (cert : Species2CertV7) (vtUB vtCompLB : RatQ) : Bool :=
  checkSpecies2Cert cert.base vtUB vtCompLB &&
  RatQ.leB (RatQ.ofNat 5) cert.base.C5sq &&
  RatQ.leB (RatQ.ofNat 10) cert.base.C7sq &&
  RatQ.leB (RatQ.ofNat 7) cert.base.C7xCbar7 &&
  RatQ.leB (RatQ.ofNat 2) cert.P3 &&
  RatQ.leB (RatQ.ofNat 2) cert.C4 &&
  RatQ.leB (RatQ.ofNat 3) cert.P6 &&
  RatQ.leB (RatQ.ofNat 4) cert.C9 &&
  RatQ.leB (RatQ.ofNat 4) cert.Pet &&
  RatQ.leB cert.base.Cbar7 cert.base.C5 &&
  RatQ.leB cert.base.C5 cert.base.C7 &&
  RatQ.leB cert.P3 cert.base.Kbar2 &&
  RatQ.leB cert.C4 cert.base.Kbar2 &&
  RatQ.leB cert.P6 cert.base.Kbar3 &&
  RatQ.leB cert.P6 cert.base.C7

/-! ## 5. Instantiated Synthetic Positive Test & Negative Controls (`decide`) -/

/-- **SYNTHETIC UNIT TEST ONLY** — NOT a mathematical candidate for `Θ(C₇)`!
Values: `K̄₂ = 2`, `K̄₃ = 3`, `K̄₄ = 4`, `C₅ = 9/4 = 2.25` (`C₅² = 81/16 ≥ 5`),
`C₇ = 33/10 = 3.30`, `C̄₇ = 213/100 = 2.13` (`C₇·C̄₇ = 7029/1000 = 7.029 ≥ 7`),
`C₅⊠C₅ = 5`, `C₇⊠C₇ = 10`, `C₇⊠C̄₇ = 7`. -/
def syntheticPassCert : Species2Cert := {
  Kbar2 := RatQ.ofNat 2
  Kbar3 := RatQ.ofNat 3
  Kbar4 := RatQ.ofNat 4
  C5 := RatQ.ofFrac 9 4
  C7 := RatQ.ofFrac 33 10
  Cbar7 := RatQ.ofFrac 213 100
  C5sq := RatQ.ofNat 5
  C7sq := RatQ.ofNat 10
  C7xCbar7 := RatQ.ofNat 7
}

def syntheticPassCertV7 : Species2CertV7 := {
  base := syntheticPassCert
  P3 := RatQ.ofNat 2
  C4 := RatQ.ofNat 2
  P6 := RatQ.ofNat 3
  C9 := RatQ.ofNat 4
  Pet := RatQ.ofNat 4
}

/-- Synthetic positive test passes the conservative sound checker by pure-kernel `decide`. -/
theorem syntheticPassCert_sound_ok :
    checkSpecies2CertSound syntheticPassCert = true := by
  decide

/-- Synthetic positive test passes the default prompt-threshold checker by pure-kernel `decide`. -/
theorem syntheticPassCert_default_ok :
    checkSpecies2CertDefault syntheticPassCert = true := by
  decide

/-- Synthetic positive test satisfies the full mathematical `Species2Spec` proposition. -/
theorem syntheticPassCert_spec :
    Species2Spec syntheticPassCert varthetaC7LB varthetaCbar7UB :=
  checkSpecies2Cert_sound syntheticPassCert_sound_ok

/-- Synthetic positive test passes the extended Gate v7 checker by pure-kernel `decide`. -/
theorem syntheticPassCertV7_ok :
    checkSpecies2CertV7 syntheticPassCertV7 varthetaC7LB varthetaCbar7UB = true := by
  decide

/-- Negative control 1: Gate 1 validity failure (`K̄₂ = 19/10 < 2`). -/
theorem neg_kbar2_invalid :
    checkSpecies2CertDefault { syntheticPassCert with Kbar2 := RatQ.ofFrac 19 10 } = false := by
  decide

/-- Negative control 2: Gate 1 submultiplicativity failure (`C₇² = 11 > 1089/100 = (33/10)²`). -/
theorem neg_c7_sq_submult_fail :
    checkSpecies2CertDefault { syntheticPassCert with C7sq := RatQ.ofNat 11 } = false := by
  decide

/-- Negative control 3: Gate 2 `C₅` calibration failure (`C₅ = 223/100`, `C₅² = 49729/10000 < 5`). -/
theorem neg_c5_below_sqrt5 :
    checkSpecies2CertDefault { syntheticPassCert with C5 := RatQ.ofFrac 223 100 } = false := by
  decide

/-- Negative control 4: Sign trap (`C₅ = -9/4` has `C₅² = 81/16 ≥ 5` but fails `0 ≤ C₅`). -/
theorem neg_c5_negative_sign_trap :
    checkSpecies2CertDefault { syntheticPassCert with C5 := RatQ.ofFrac (-9) 4 } = false := by
  decide

/-- Negative control 5: Gate 3 `C₇` failure (`C₇ = 332/100 > varthetaC7UB`). -/
theorem neg_c7_above_vartheta :
    checkSpecies2CertDefault { syntheticPassCert with C7 := RatQ.ofFrac 332 100 } = false := by
  decide

/-- Negative control 6: Gate 3 `C̄₇` failure (`C̄₇ = 210/100 < varthetaCbar7LB`). -/
theorem neg_cbar7_below_vartheta :
    checkSpecies2CertDefault { syntheticPassCert with Cbar7 := RatQ.ofFrac 210 100 } = false := by
  decide

/-- Negative control 7: Complement duality failure (`3.30 * 2.12 = 6.996 < 7`),
even though both `C₇ < varthetaC7LB` and `C̄₇ > varthetaCbar7UB` hold individually. -/
theorem neg_complement_duality_fail :
    checkSpecies2CertSound { syntheticPassCert with Cbar7 := RatQ.ofFrac 212 100 } = false := by
  decide

/-- Negative control 8: Lovász-boundary rejection (`C₇ = varthetaC7UB`, `C̄₇ = varthetaCbar7LB`). -/
theorem neg_lovasz_boundary_rejected :
    checkSpecies2CertDefault {
      syntheticPassCert with
      C7 := varthetaC7UB
      Cbar7 := varthetaCbar7LB
    } = false := by
  decide

/-- Negative control 9: Extended Gate v7 catches `P₆ > K̄₃` monotonicity violation. -/
theorem neg_v7_p6_gt_kbar3 :
    checkSpecies2CertV7 { syntheticPassCertV7 with P6 := RatQ.ofFrac 31 10 }
      varthetaC7LB varthetaCbar7UB = false := by
  decide

end Species2CertVerifier

/-! ## Axiom Audit -/
#print axioms Species2CertVerifier.checkSpecies2Cert_sound
#print axioms Species2CertVerifier.checkSpecies2Cert_complete
#print axioms Species2CertVerifier.complement_duality_forces_comp_gt
#print axioms Species2CertVerifier.theta_enclosure_for_rational_in_bracket
#print axioms Species2CertVerifier.sound_cert_beats_c7_bracket
#print axioms Species2CertVerifier.cosPi7_bracket_neg
#print axioms Species2CertVerifier.cosPi7_bracket_pos
#print axioms Species2CertVerifier.varthetaC7_enclosure_endpoints
#print axioms Species2CertVerifier.varthetaCbar7_enclosure_endpoints
#print axioms Species2CertVerifier.syntheticPassCert_sound_ok
#print axioms Species2CertVerifier.syntheticPassCert_default_ok
#print axioms Species2CertVerifier.syntheticPassCert_spec
#print axioms Species2CertVerifier.syntheticPassCertV7_ok
#print axioms Species2CertVerifier.neg_kbar2_invalid
#print axioms Species2CertVerifier.neg_c7_sq_submult_fail
#print axioms Species2CertVerifier.neg_c5_below_sqrt5
#print axioms Species2CertVerifier.neg_c5_negative_sign_trap
#print axioms Species2CertVerifier.neg_c7_above_vartheta
#print axioms Species2CertVerifier.neg_cbar7_below_vartheta
#print axioms Species2CertVerifier.neg_complement_duality_fail
#print axioms Species2CertVerifier.neg_lovasz_boundary_rejected
#print axioms Species2CertVerifier.neg_v7_p6_gt_kbar3

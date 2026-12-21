/-
  Species1CertVerifier.lean

  Standalone pure Lean 4.32.2 module (core/Init only, zero external imports,
  zero `sorry`, zero `native_decide`) providing a reusable exact
  rational-arithmetic certificate verifier for Species 1 obstruction margins
  against the Bucket 27 `(3/7)^d` local-conditioning decay baseline.

  What this module formally proves:
  1. `RatCert`: exact unreduced rational pairs `(num, den) : Int × Int` with
     strict positivity validity guard `den > 0` (rejecting division by zero and
     negative-denominator sign flips).
  2. Exact cross-multiplication checkers `eqRat`, `leRat`, `beatsFrac`,
     `beatsDecay`, `beatsScaledDecay`, and `beatsDecayWithMargin`, together
     with complete `Bool ↔ Prop` soundness-and-completeness (`iff`) theorems
     in exact `Int` arithmetic (no floating point, no GCD normalization needed).
  3. Scale invariance (`beatsFrac_equiv`, `beatsFrac_scale_cert_pos`,
     `beatsFrac_scale_rhs_pos`), lower-bound monotonicity (`beatsFrac_of_le`,
     `beatsDecay_of_le`), strict monotonicity of `(3/7)^d` (`decay37_strict_anti`),
     margin strengthening (`beatsDecay_of_beatsDecayWithMargin`), and Bucket 27
     scaled-decay strengthening (`beatsDecay_of_beatsScaledDecay`).
  4. `Species1Cert` (margins at `d = 4, 5, 6, 7`) and the reusable checker
     `checkSpecies1BeatDecay`, verifying:
       - `m4` is a valid rational (`m4.den > 0`; beating `(3/7)^4` is advisory,
         matching `checks/verify_candidate.py` v7 `advisory.d4_above_local_decay`),
       - `m5 > (3/7)^5 = 243/16807`,
       - `m6 > (3/7)^6 = 729/117649`,
       - `m7 > (3/7)^7 = 2187/823543`,
     plus stricter variants `checkSpecies1BeatDecayAll4` (also requiring
     `m4 > 81/2401`) and `checkSpecies1BeatDecayMargin` (requiring strict
     relative margin `> (3/7)^d * (1 + 1/10^9)` at `d = 5, 6, 7`), monotonicity
     theorem `checkSpecies1BeatDecay_mono`, and an arbitrary-dimension list
     checker `checkSpecies1List`.
     Note on `verify_candidate.py` v7: Python's `Fraction(1e-9)` is the exact
     IEEE-754 binary rational `4835703278458517 / 4835703278458516698824704`,
     which is strictly larger than `1 / 10^9`.
  5. Instantiated positive and negative `decide` test suites covering razor-sharp
     `±1` numerator boundaries, exact equality rejection, unreduced equivalent
     fractions, zero/negative denominators, single-coordinate failures at each
     of `d = 5, 6, 7`, advisory `d = 4` behavior, relative `1/10^9` margin
     boundary separation, scaled-decay `(k-1)*(3/7)^d` checks, list checks,
     and non-vacuity (`∃ c, true` and `∃ c, false`).

  Scope / Honesty Boundary:
  - This module verifies ONLY exact rational arithmetic inequalities on
    supplied `(m4, m5, m6, m7)` values against `(3/7)^d`.
  - It does NOT prove that any supplied rational is a valid all-`7^d`-coordinate
    lower bound on an actual obstruction metric on `C_7^{⊠ d}`, and it does NOT
    prove `Θ(C_7) < ϑ(C_7)`.

  Obstruction Map reference:
  - `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
    (Bucket 27: fixed-level Terwilliger / Lasserre-k local-conditioning decay
    `(3/7)^d`, and §6 E1 erratum).
-/

namespace Species1CertVerifier

/-! ## Section 1: Exact Rational Certificates (`Int × Int`, `den > 0`) -/

/-- Exact rational certificate represented as an unreduced pair `num / den`.
    Validity requires strictly positive denominator `den > 0`. -/
structure RatCert where
  num : Int
  den : Int
  deriving Repr, DecidableEq

/-- Construct a `RatCert` from numerator and denominator. -/
def mkRat (num den : Int) : RatCert := { num := num, den := den }

/-- Denominator positivity guard (`Prop`). -/
def RatCert.Valid (q : RatCert) : Prop := q.den > 0

/-- Decidable denominator positivity guard (`Bool`). -/
def RatCert.isValid (q : RatCert) : Bool := decide (q.den > 0)

theorem RatCert.isValid_eq_true_iff (q : RatCert) :
    q.isValid = true ↔ q.Valid := by
  simp [RatCert.isValid, RatCert.Valid]

/-- Cross-multiplied rational equivalence (`Prop`). -/
def EqRat (a b : RatCert) : Prop :=
  a.Valid ∧ b.Valid ∧ a.num * b.den = b.num * a.den

/-- Cross-multiplied rational equivalence (`Bool`). -/
def eqRat (a b : RatCert) : Bool :=
  a.isValid && b.isValid && decide (a.num * b.den = b.num * a.den)

theorem eqRat_eq_true_iff (a b : RatCert) :
    eqRat a b = true ↔ EqRat a b := by
  simp [eqRat, EqRat, RatCert.isValid_eq_true_iff, Bool.and_eq_true, and_assoc]

/-- Cross-multiplied non-strict rational order `a ≤ b` (`Prop`). -/
def LeRat (a b : RatCert) : Prop :=
  a.Valid ∧ b.Valid ∧ a.num * b.den ≤ b.num * a.den

/-- Cross-multiplied non-strict rational order `a ≤ b` (`Bool`). -/
def leRat (a b : RatCert) : Bool :=
  a.isValid && b.isValid && decide (a.num * b.den ≤ b.num * a.den)

theorem leRat_eq_true_iff (a b : RatCert) :
    leRat a b = true ↔ LeRat a b := by
  simp [leRat, LeRat, RatCert.isValid_eq_true_iff, Bool.and_eq_true, and_assoc]

/-- Cross-multiplied strict inequality `m > num / den` (`Prop`). -/
def BeatsFrac (m : RatCert) (num den : Int) : Prop :=
  m.Valid ∧ den > 0 ∧ m.num * den > num * m.den

/-- Cross-multiplied strict inequality `m > num / den` (`Bool`). -/
def beatsFrac (m : RatCert) (num den : Int) : Bool :=
  m.isValid && decide (den > 0) && decide (m.num * den > num * m.den)

theorem beatsFrac_eq_true_iff (m : RatCert) (num den : Int) :
    beatsFrac m num den = true ↔ BeatsFrac m num den := by
  simp [beatsFrac, BeatsFrac, RatCert.isValid_eq_true_iff, Bool.and_eq_true, and_assoc]

/-- Monotonicity: if `a ≤ b` and `a > num / den`, then `b > num / den`. -/
theorem beatsFrac_of_le {a b : RatCert} {num den : Int}
    (hle : LeRat a b) (hb : BeatsFrac a num den) : BeatsFrac b num den := by
  rcases hle with ⟨haV, hbV, hleAB⟩
  rcases hb with ⟨_, hden, hgtA⟩
  refine ⟨hbV, hden, ?_⟩
  have h1 : (num * b.den) * a.den < (a.num * b.den) * den := by
    have hmul : (num * a.den) * b.den < (a.num * den) * b.den :=
      Int.mul_lt_mul_of_pos_right hgtA hbV
    have hL : (num * a.den) * b.den = (num * b.den) * a.den := by
      rw [Int.mul_assoc, Int.mul_comm a.den b.den, ← Int.mul_assoc]
    have hR : (a.num * den) * b.den = (a.num * b.den) * den := by
      rw [Int.mul_assoc, Int.mul_comm den b.den, ← Int.mul_assoc]
    rw [hL, hR] at hmul
    exact hmul
  have h2 : (a.num * b.den) * den ≤ (b.num * den) * a.den := by
    have hmul : (a.num * b.den) * den ≤ (b.num * a.den) * den :=
      Int.mul_le_mul_of_nonneg_right hleAB (Int.le_of_lt hden)
    have hR : (b.num * a.den) * den = (b.num * den) * a.den := by
      rw [Int.mul_assoc, Int.mul_comm a.den den, ← Int.mul_assoc]
    rw [hR] at hmul
    exact hmul
  have h3 : (num * b.den) * a.den < (b.num * den) * a.den :=
    Int.lt_of_lt_of_le h1 h2
  exact Int.lt_of_mul_lt_mul_right h3 (Int.le_of_lt haV)

/-- Equivalence invariance: equal unreduced rationals satisfy the exact same
    `BeatsFrac` predicate. -/
theorem beatsFrac_equiv {a b : RatCert} {num den : Int}
    (heq : EqRat a b) : BeatsFrac a num den ↔ BeatsFrac b num den := by
  rcases heq with ⟨haV, hbV, h⟩
  exact ⟨beatsFrac_of_le ⟨haV, hbV, Int.le_of_eq h⟩,
         beatsFrac_of_le ⟨hbV, haV, Int.le_of_eq h.symm⟩⟩

/-- Scaling a `RatCert` by a strictly positive integer preserves `BeatsFrac`. -/
theorem beatsFrac_scale_cert_pos {m : RatCert} {num den k : Int}
    (hk : k > 0) :
    BeatsFrac (mkRat (k * m.num) (k * m.den)) num den ↔ BeatsFrac m num den := by
  constructor
  · intro ⟨hdenM, hden, hgt⟩
    have hmV : m.Valid := by
      have : 0 < k * m.den := hdenM
      have hk_ne : 0 < k := hk
      have hmul : k * 0 < k * m.den := by
        rw [Int.mul_zero]; exact this
      exact Int.lt_of_mul_lt_mul_left hmul (Int.le_of_lt hk_ne)
    refine (beatsFrac_equiv (a := mkRat (k * m.num) (k * m.den)) (b := m) ?_).mp
      ⟨hdenM, hden, hgt⟩
    refine ⟨hdenM, hmV, ?_⟩
    simp [mkRat]
    rw [Int.mul_assoc, Int.mul_left_comm]
  · intro hb
    have hmV : m.Valid := hb.1
    have hdenM : (mkRat (k * m.num) (k * m.den)).Valid := Int.mul_pos hk hmV
    refine (beatsFrac_equiv (a := m) (b := mkRat (k * m.num) (k * m.den)) ?_).mp hb
    refine ⟨hmV, hdenM, ?_⟩
    simp [mkRat]
    rw [Int.mul_left_comm, Int.mul_assoc]

/-- Scaling the right-hand target fraction `(num, den)` by a strictly positive
    integer preserves `BeatsFrac`. -/
theorem beatsFrac_scale_rhs_pos {m : RatCert} {num den k : Int}
    (hk : k > 0) :
    BeatsFrac m (k * num) (k * den) ↔ BeatsFrac m num den := by
  constructor
  · intro ⟨hmV, hkd, hgt⟩
    have hden : den > 0 := by
      have : k * 0 < k * den := by rw [Int.mul_zero]; exact hkd
      exact Int.lt_of_mul_lt_mul_left this (Int.le_of_lt hk)
    have hgt' : k * (num * m.den) < k * (m.num * den) := by
      have hL : (k * num) * m.den = k * (num * m.den) := Int.mul_assoc k num m.den
      have hR : m.num * (k * den) = k * (m.num * den) := by
        rw [← Int.mul_assoc, Int.mul_comm m.num k, Int.mul_assoc]
      rw [← hL, ← hR]
      exact hgt
    exact ⟨hmV, hden, Int.lt_of_mul_lt_mul_left hgt' (Int.le_of_lt hk)⟩
  · intro ⟨hmV, hden, hgt⟩
    have hkd : k * den > 0 := Int.mul_pos hk hden
    have hgt' : k * (num * m.den) < k * (m.num * den) :=
      Int.mul_lt_mul_of_pos_left hgt hk
    have hL : (k * num) * m.den = k * (num * m.den) := Int.mul_assoc k num m.den
    have hR : m.num * (k * den) = k * (m.num * den) := by
      rw [← Int.mul_assoc, Int.mul_comm m.num k, Int.mul_assoc]
    exact ⟨hmV, hkd, by rw [hL, hR]; exact hgt'⟩

/-! ## Section 2: Exact `(3/7)^d` Decay Constants (Bucket 27 Baseline) -/

/-- Exact integer `3^d`. -/
def pow3 (d : Nat) : Int := Int.ofNat (3 ^ d)

/-- Exact integer `7^d`. -/
def pow7 (d : Nat) : Int := Int.ofNat (7 ^ d)

/-- Exact rational baseline `(3/7)^d`. -/
def decay37 (d : Nat) : RatCert := mkRat (pow3 d) (pow7 d)

theorem pow3_pos (d : Nat) : pow3 d > 0 :=
  Int.ofNat_lt.mpr (Nat.pow_pos (by decide : 0 < 3))

theorem pow7_pos (d : Nat) : pow7 d > 0 :=
  Int.ofNat_lt.mpr (Nat.pow_pos (by decide : 0 < 7))

theorem decay37_valid (d : Nat) : (decay37 d).Valid :=
  pow7_pos d

theorem pow3_4 : pow3 4 = 81 := by decide
theorem pow7_4 : pow7 4 = 2401 := by decide
theorem pow3_5 : pow3 5 = 243 := by decide
theorem pow7_5 : pow7 5 = 16807 := by decide
theorem pow3_6 : pow3 6 = 729 := by decide
theorem pow7_6 : pow7 6 = 117649 := by decide
theorem pow3_7 : pow3 7 = 2187 := by decide
theorem pow7_7 : pow7 7 = 823543 := by decide

theorem pow3_succ (d : Nat) : pow3 (d + 1) = pow3 d * 3 := by
  simp [pow3, Nat.pow_succ]

theorem pow7_succ (d : Nat) : pow7 (d + 1) = pow7 d * 7 := by
  simp [pow7, Nat.pow_succ]

/-- `(3/7)^d` is strictly decreasing in `d` (exact `Int` proof for all `d`). -/
theorem decay37_strict_anti (d : Nat) :
    BeatsFrac (decay37 d) (pow3 (d + 1)) (pow7 (d + 1)) := by
  refine ⟨decay37_valid d, pow7_pos (d + 1), ?_⟩
  simp [decay37, mkRat]
  rw [pow3_succ, pow7_succ]
  have hp : pow3 d * pow7 d > 0 := Int.mul_pos (pow3_pos d) (pow7_pos d)
  have h37 : (3 : Int) < 7 := by decide
  have hmul : (pow3 d * pow7 d) * 3 < (pow3 d * pow7 d) * 7 :=
    Int.mul_lt_mul_of_pos_left h37 hp
  have hL : (pow3 d * 3) * pow7 d = (pow3 d * pow7 d) * 3 := by
    rw [Int.mul_assoc, Int.mul_comm 3 (pow7 d), ← Int.mul_assoc]
  have hR : pow3 d * (pow7 d * 7) = (pow3 d * pow7 d) * 7 := by
    rw [← Int.mul_assoc]
  rw [hL, hR]
  exact hmul

/-- Predicate: `m` strictly exceeds `(3/7)^d` via exact `Int`
    cross-multiplication `m.num * 7^d > 3^d * m.den` with `m.den > 0`. -/
def BeatsDecay (d : Nat) (m : RatCert) : Prop :=
  m.Valid ∧ m.num * pow7 d > pow3 d * m.den

/-- Decidable checker: `m > (3/7)^d` via exact `Int` cross-multiplication. -/
def beatsDecay (d : Nat) (m : RatCert) : Bool :=
  m.isValid && decide (m.num * pow7 d > pow3 d * m.den)

theorem beatsDecay_eq_true_iff (d : Nat) (m : RatCert) :
    beatsDecay d m = true ↔ BeatsDecay d m := by
  simp [beatsDecay, BeatsDecay, RatCert.isValid_eq_true_iff, Bool.and_eq_true]

theorem beatsDecay_iff_beatsFrac (d : Nat) (m : RatCert) :
    BeatsDecay d m ↔ BeatsFrac m (pow3 d) (pow7 d) := by
  constructor
  · intro ⟨hmV, hgt⟩; exact ⟨hmV, pow7_pos d, hgt⟩
  · intro ⟨hmV, _, hgt⟩; exact ⟨hmV, hgt⟩

theorem beatsDecay_of_le {d : Nat} {a b : RatCert}
    (hle : LeRat a b) (hb : BeatsDecay d a) : BeatsDecay d b :=
  (beatsDecay_iff_beatsFrac d b).mpr
    (beatsFrac_of_le hle ((beatsDecay_iff_beatsFrac d a).mp hb))

/-- Self-check: `(3/7)^d` never strictly beats itself. -/
theorem decay37_not_beatsDecay (d : Nat) : ¬ BeatsDecay d (decay37 d) := by
  intro ⟨_, hgt⟩
  simp [decay37, mkRat] at hgt

/-! ## Section 3: Relative Margin & Bucket 27 Scaled-Decay Variants -/

/-- Exact relative margin `m > (3/7)^d * (1 + epsNum / epsDen)` (`Prop`). -/
def BeatsDecayWithMargin (d : Nat) (m : RatCert) (epsNum epsDen : Int) : Prop :=
  m.Valid ∧ epsDen > 0 ∧ epsNum ≥ 0 ∧
    m.num * (pow7 d * epsDen) > (pow3 d * (epsDen + epsNum)) * m.den

/-- Decidable checker for `m > (3/7)^d * (1 + epsNum / epsDen)`. -/
def beatsDecayWithMargin (d : Nat) (m : RatCert) (epsNum epsDen : Int) : Bool :=
  m.isValid && decide (epsDen > 0) && decide (epsNum ≥ 0) &&
    decide (m.num * (pow7 d * epsDen) > (pow3 d * (epsDen + epsNum)) * m.den)

theorem beatsDecayWithMargin_eq_true_iff (d : Nat) (m : RatCert) (epsNum epsDen : Int) :
    beatsDecayWithMargin d m epsNum epsDen = true ↔
      BeatsDecayWithMargin d m epsNum epsDen := by
  simp [beatsDecayWithMargin, BeatsDecayWithMargin,
        RatCert.isValid_eq_true_iff, Bool.and_eq_true, and_assoc]

/-- Beating `(3/7)^d * (1 + epsNum / epsDen)` with `epsNum ≥ 0, epsDen > 0`
    strictly implies beating `(3/7)^d`. -/
theorem beatsDecay_of_beatsDecayWithMargin {d : Nat} {m : RatCert}
    {epsNum epsDen : Int}
    (h : BeatsDecayWithMargin d m epsNum epsDen) : BeatsDecay d m := by
  rcases h with ⟨hmV, hEpsDen, hEpsNum, hgt⟩
  refine ⟨hmV, ?_⟩
  have h1 : (pow3 d * epsDen) * m.den ≤ (pow3 d * (epsDen + epsNum)) * m.den := by
    have hle1 : epsDen ≤ epsDen + epsNum := Int.le_add_of_nonneg_right hEpsNum
    have hle2 : pow3 d * epsDen ≤ pow3 d * (epsDen + epsNum) :=
      Int.mul_le_mul_of_nonneg_left hle1 (Int.le_of_lt (pow3_pos d))
    exact Int.mul_le_mul_of_nonneg_right hle2 (Int.le_of_lt hmV)
  have h2 : (pow3 d * epsDen) * m.den < m.num * (pow7 d * epsDen) :=
    Int.lt_of_le_of_lt h1 hgt
  have hL : (pow3 d * epsDen) * m.den = (pow3 d * m.den) * epsDen := by
    rw [Int.mul_assoc, Int.mul_comm epsDen m.den, ← Int.mul_assoc]
  have hR : m.num * (pow7 d * epsDen) = (m.num * pow7 d) * epsDen := by
    rw [← Int.mul_assoc]
  rw [hL, hR] at h2
  exact Int.lt_of_mul_lt_mul_right h2 (Int.le_of_lt hEpsDen)

/-- Standard decimal tournament relative margin `1 / 10^9`.
    (Strictly smaller than Python IEEE-754 `Fraction(1e-9)` =
    `4835703278458517 / 4835703278458516698824704`.) -/
def strictMarginNum : Int := 1
def strictMarginDen : Int := 1000000000

/-- Bucket 27 scaled-decay check: `m > (k - 1) * (3/7)^d` for fixed level `k`. -/
def BeatsScaledDecay (k d : Nat) (m : RatCert) : Prop :=
  m.Valid ∧ m.num * pow7 d > Int.ofNat (k - 1) * pow3 d * m.den

/-- Decidable Bucket 27 scaled-decay checker: `m > (k - 1) * (3/7)^d`. -/
def beatsScaledDecay (k d : Nat) (m : RatCert) : Bool :=
  m.isValid && decide (m.num * pow7 d > Int.ofNat (k - 1) * pow3 d * m.den)

theorem beatsScaledDecay_eq_true_iff (k d : Nat) (m : RatCert) :
    beatsScaledDecay k d m = true ↔ BeatsScaledDecay k d m := by
  simp [beatsScaledDecay, BeatsScaledDecay, RatCert.isValid_eq_true_iff, Bool.and_eq_true]

/-- For any fixed hierarchy level `k ≥ 2`, beating `(k - 1) * (3/7)^d`
    implies beating the baseline `(3/7)^d`. -/
theorem beatsDecay_of_beatsScaledDecay {k d : Nat} {m : RatCert}
    (hk : k ≥ 2) (h : BeatsScaledDecay k d m) : BeatsDecay d m := by
  rcases h with ⟨hmV, hgt⟩
  refine ⟨hmV, ?_⟩
  have hk1 : (1 : Int) ≤ Int.ofNat (k - 1) := by
    have : 1 ≤ k - 1 := by omega
    exact Int.ofNat_le.mpr this
  have hle1 : pow3 d ≤ Int.ofNat (k - 1) * pow3 d := by
    have hmul : 1 * pow3 d ≤ Int.ofNat (k - 1) * pow3 d :=
      Int.mul_le_mul_of_nonneg_right hk1 (Int.le_of_lt (pow3_pos d))
    rw [Int.one_mul] at hmul
    exact hmul
  have hle2 : pow3 d * m.den ≤ (Int.ofNat (k - 1) * pow3 d) * m.den :=
    Int.mul_le_mul_of_nonneg_right hle1 (Int.le_of_lt hmV)
  exact Int.lt_of_le_of_lt hle2 hgt

/-! ## Section 4: `Species1Cert` and `checkSpecies1BeatDecay` -/

/-- A Species 1 rational margin certificate covering dimensions `d = 4, 5, 6, 7`. -/
structure Species1Cert where
  m4 : RatCert
  m5 : RatCert
  m6 : RatCert
  m7 : RatCert
  deriving Repr, DecidableEq

/-- `Prop` specification for `checkSpecies1BeatDecay`:
    `m4` is a valid rational (beating `(3/7)^4` is advisory, matching
    `verify_candidate.py` v7), and `m5, m6, m7` strictly exceed `(3/7)^d`
    at `d = 5, 6, 7` via exact `Int` cross-multiplication. -/
def Species1BeatDecaySpec (c : Species1Cert) : Prop :=
  c.m4.Valid ∧ BeatsDecay 5 c.m5 ∧ BeatsDecay 6 c.m6 ∧ BeatsDecay 7 c.m7

/-- Reusable Species 1 rational-arithmetic certificate checker:
    checks denominator validity at `d = 4, 5, 6, 7` and exact strict beats
    `m_d > (3/7)^d` at `d = 5, 6, 7`. -/
def checkSpecies1BeatDecay (c : Species1Cert) : Bool :=
  c.m4.isValid &&
  beatsDecay 5 c.m5 &&
  beatsDecay 6 c.m6 &&
  beatsDecay 7 c.m7

/-- Soundness and completeness of `checkSpecies1BeatDecay`. -/
theorem checkSpecies1BeatDecay_iff (c : Species1Cert) :
    checkSpecies1BeatDecay c = true ↔ Species1BeatDecaySpec c := by
  simp [checkSpecies1BeatDecay, Species1BeatDecaySpec,
        RatCert.isValid_eq_true_iff, beatsDecay_eq_true_iff,
        Bool.and_eq_true, and_assoc]

/-- Advisory check at `d = 4`: `m4 > (3/7)^4 = 81/2401`. -/
def d4AdvisoryBeats (c : Species1Cert) : Bool :=
  beatsDecay 4 c.m4

/-- Stricter checker requiring `m_d > (3/7)^d` at ALL four dims `d = 4, 5, 6, 7`. -/
def checkSpecies1BeatDecayAll4 (c : Species1Cert) : Bool :=
  beatsDecay 4 c.m4 &&
  beatsDecay 5 c.m5 &&
  beatsDecay 6 c.m6 &&
  beatsDecay 7 c.m7

theorem checkSpecies1BeatDecay_of_all4 {c : Species1Cert}
    (h : checkSpecies1BeatDecayAll4 c = true) :
    checkSpecies1BeatDecay c = true := by
  simp [checkSpecies1BeatDecayAll4, Bool.and_eq_true, beatsDecay_eq_true_iff] at h
  rw [checkSpecies1BeatDecay_iff]
  exact ⟨h.1.1.1.1, h.1.1.2, h.1.2, h.2⟩

/-- Stricter checker requiring `m_d > (3/7)^d * (1 + 1/10^9)` at `d = 5, 6, 7`
    (with valid `m4.den > 0`). -/
def checkSpecies1BeatDecayMargin (c : Species1Cert) : Bool :=
  c.m4.isValid &&
  beatsDecayWithMargin 5 c.m5 strictMarginNum strictMarginDen &&
  beatsDecayWithMargin 6 c.m6 strictMarginNum strictMarginDen &&
  beatsDecayWithMargin 7 c.m7 strictMarginNum strictMarginDen

theorem checkSpecies1BeatDecay_of_margin {c : Species1Cert}
    (h : checkSpecies1BeatDecayMargin c = true) :
    checkSpecies1BeatDecay c = true := by
  simp [checkSpecies1BeatDecayMargin, Bool.and_eq_true,
        RatCert.isValid_eq_true_iff, beatsDecayWithMargin_eq_true_iff] at h
  rw [checkSpecies1BeatDecay_iff]
  exact ⟨h.1.1.1,
         beatsDecay_of_beatsDecayWithMargin h.1.1.2,
         beatsDecay_of_beatsDecayWithMargin h.1.2,
         beatsDecay_of_beatsDecayWithMargin h.2⟩

/-- Componentwise monotonicity: if `c1` passes `checkSpecies1BeatDecay`, `c2.m4`
    is valid, and `c1.m_d ≤ c2.m_d` for `d = 5, 6, 7`, then `c2` also passes. -/
theorem checkSpecies1BeatDecay_mono {c1 c2 : Species1Cert}
    (h1 : checkSpecies1BeatDecay c1 = true)
    (hm4 : c2.m4.Valid)
    (hle5 : LeRat c1.m5 c2.m5)
    (hle6 : LeRat c1.m6 c2.m6)
    (hle7 : LeRat c1.m7 c2.m7) :
    checkSpecies1BeatDecay c2 = true := by
  rw [checkSpecies1BeatDecay_iff] at h1 ⊢
  exact ⟨hm4,
         beatsDecay_of_le hle5 h1.2.1,
         beatsDecay_of_le hle6 h1.2.2.1,
         beatsDecay_of_le hle7 h1.2.2.2⟩

/-- Generalized checker for arbitrary lists of `(dimension, margin)` pairs. -/
def checkSpecies1List (pairs : List (Nat × RatCert)) : Bool :=
  pairs.all (fun p => beatsDecay p.1 p.2)

theorem checkSpecies1List_iff (pairs : List (Nat × RatCert)) :
    checkSpecies1List pairs = true ↔ ∀ p ∈ pairs, BeatsDecay p.1 p.2 := by
  simp [checkSpecies1List, List.all_eq_true, beatsDecay_eq_true_iff]

/-! ## Section 5: Instantiated Positive and Negative `decide` Tests -/

/-- Exact `+1` numerator beat above `(3/7)^d` at `d = 5, 6, 7`, with exact
    equality `81/2401` at advisory dimension `d = 4`. -/
def certTightPlusOne : Species1Cert :=
  { m4 := mkRat 81 2401
    m5 := mkRat 244 16807
    m6 := mkRat 730 117649
    m7 := mkRat 2188 823543 }

/-- Constant `1/10` margin across `d = 4, 5, 6, 7`. -/
def certConstantTenth : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat 1 10
    m6 := mkRat 1 10
    m7 := mkRat 1 10 }

/-- Slower-decaying `(1/2)^d` margins (`1/2 > 3/7`). -/
def certHalfPow : Species1Cert :=
  { m4 := mkRat 1 16
    m5 := mkRat 1 32
    m6 := mkRat 1 64
    m7 := mkRat 1 128 }

/-- Unreduced equivalent of `certTightPlusOne` (tests cross-multiplication
    without GCD normalization). -/
def certUnreducedEquiv : Species1Cert :=
  { m4 := mkRat 162 4802
    m5 := mkRat 488 33614
    m6 := mkRat 2190 352947
    m7 := mkRat 4376 1647086 }

/-- Zero margin at advisory `d = 4`, beating decay at `d = 5, 6, 7`. -/
def certZeroD4 : Species1Cert :=
  { m4 := mkRat 0 1
    m5 := mkRat 1 50
    m6 := mkRat 1 100
    m7 := mkRat 1 200 }

/-- Exact `(3/7)^d * (1 + 1/10^9)` boundary at `d = 5, 6, 7`:
    passes `checkSpecies1BeatDecay`, fails `checkSpecies1BeatDecayMargin`. -/
def certExactMarginBoundary : Species1Cert :=
  { m4 := mkRat 81 2401
    m5 := mkRat 34714285749 2401000000000
    m6 := mkRat 104142857247 16807000000000
    m7 := mkRat 312428571741 117649000000000 }

/-- Exact `+1` above `(3/7)^d * (1 + 1/10^9)` at `d = 5, 6, 7`:
    passes `checkSpecies1BeatDecayMargin`. -/
def certMarginPlusOne : Species1Cert :=
  { m4 := mkRat 81 2401
    m5 := mkRat 34714285750 2401000000000
    m6 := mkRat 104142857248 16807000000000
    m7 := mkRat 312428571742 117649000000000 }

-- Negative test fixtures --

/-- Exact equality `m_d = (3/7)^d` at all four dimensions (must fail). -/
def certExactDecay : Species1Cert :=
  { m4 := decay37 4
    m5 := decay37 5
    m6 := decay37 6
    m7 := decay37 7 }

/-- Single-coordinate failure at `d = 5` only. -/
def certFailD5 : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat 243 16807
    m6 := mkRat 1 10
    m7 := mkRat 1 10 }

/-- Single-coordinate failure at `d = 6` only. -/
def certFailD6 : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat 1 10
    m6 := mkRat 729 117649
    m7 := mkRat 1 10 }

/-- Single-coordinate failure at `d = 7` only. -/
def certFailD7 : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat 1 10
    m6 := mkRat 1 10
    m7 := mkRat 2187 823543 }

/-- Exact `-1` numerator deficit at `d = 7`. -/
def certMinusOneD7 : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat 1 10
    m6 := mkRat 1 10
    m7 := mkRat 2186 823543 }

/-- Zero denominator at `d = 4` (invalid rational). -/
def certZeroDenD4 : Species1Cert :=
  { m4 := mkRat 1 0
    m5 := mkRat 1 10
    m6 := mkRat 1 10
    m7 := mkRat 1 10 }

/-- Zero denominator at `d = 5` (invalid rational). -/
def certZeroDenD5 : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat 1 0
    m6 := mkRat 1 10
    m7 := mkRat 1 10 }

/-- Negative denominator at `d = 5` (mathematically positive `(-244)/(-16807)`
    if sign were flipped, rejected by strict `den > 0` validity guard). -/
def certNegDenD5 : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat (-244) (-16807)
    m6 := mkRat 1 10
    m7 := mkRat 1 10 }

/-- Negative margin at `d = 5`. -/
def certNegMarginD5 : Species1Cert :=
  { m4 := mkRat 1 10
    m5 := mkRat (-1) 1
    m6 := mkRat 1 10
    m7 := mkRat 1 10 }

/-- Faster decay `162/12005 ≈ 0.013494 < 243/16807 ≈ 0.014458` at `d = 5`. -/
def certFasterDecayD5 : Species1Cert :=
  { m4 := mkRat 81 2401
    m5 := mkRat 162 12005
    m6 := mkRat 730 117649
    m7 := mkRat 2188 823543 }

-- Positive `decide` theorems --

theorem pos_tightPlusOne : checkSpecies1BeatDecay certTightPlusOne = true := by decide
theorem pos_tightPlusOne_advisory_d4_false : d4AdvisoryBeats certTightPlusOne = false := by decide
theorem pos_constantTenth : checkSpecies1BeatDecay certConstantTenth = true := by decide
theorem pos_constantTenth_all4 : checkSpecies1BeatDecayAll4 certConstantTenth = true := by decide
theorem pos_constantTenth_margin : checkSpecies1BeatDecayMargin certConstantTenth = true := by decide
theorem pos_halfPow : checkSpecies1BeatDecay certHalfPow = true := by decide
theorem pos_halfPow_all4 : checkSpecies1BeatDecayAll4 certHalfPow = true := by decide
theorem pos_halfPow_margin : checkSpecies1BeatDecayMargin certHalfPow = true := by decide
theorem pos_unreducedEquiv : checkSpecies1BeatDecay certUnreducedEquiv = true := by decide
theorem pos_unreducedEquiv_eq_m5 : eqRat certTightPlusOne.m5 certUnreducedEquiv.m5 = true := by decide
theorem pos_zeroD4 : checkSpecies1BeatDecay certZeroD4 = true := by decide
theorem pos_exactMarginBoundary_base : checkSpecies1BeatDecay certExactMarginBoundary = true := by decide
theorem pos_marginPlusOne_margin : checkSpecies1BeatDecayMargin certMarginPlusOne = true := by decide
theorem pos_marginPlusOne_base : checkSpecies1BeatDecay certMarginPlusOne = true :=
  checkSpecies1BeatDecay_of_margin pos_marginPlusOne_margin
theorem pos_scaledDecay_k3_d5 : beatsScaledDecay 3 5 (mkRat 487 16807) = true := by decide
theorem pos_list_d5_to_d8 :
    checkSpecies1List [(5, mkRat 1 50), (6, mkRat 1 100), (7, mkRat 1 200), (8, mkRat 1 400)] = true := by
  decide

-- Negative `decide` theorems --

theorem neg_exactDecay : checkSpecies1BeatDecay certExactDecay = false := by decide
theorem neg_failD5 : checkSpecies1BeatDecay certFailD5 = false := by decide
theorem neg_failD6 : checkSpecies1BeatDecay certFailD6 = false := by decide
theorem neg_failD7 : checkSpecies1BeatDecay certFailD7 = false := by decide
theorem neg_minusOneD7 : checkSpecies1BeatDecay certMinusOneD7 = false := by decide
theorem neg_zeroDenD4 : checkSpecies1BeatDecay certZeroDenD4 = false := by decide
theorem neg_zeroDenD5 : checkSpecies1BeatDecay certZeroDenD5 = false := by decide
theorem neg_negDenD5 : checkSpecies1BeatDecay certNegDenD5 = false := by decide
theorem neg_negMarginD5 : checkSpecies1BeatDecay certNegMarginD5 = false := by decide
theorem neg_fasterDecayD5 : checkSpecies1BeatDecay certFasterDecayD5 = false := by decide
theorem neg_exactMarginBoundary_margin : checkSpecies1BeatDecayMargin certExactMarginBoundary = false := by decide
theorem neg_tightPlusOne_all4 : checkSpecies1BeatDecayAll4 certTightPlusOne = false := by decide
theorem neg_zeroD4_all4 : checkSpecies1BeatDecayAll4 certZeroD4 = false := by decide
theorem neg_scaledDecay_k3_d5_eq : beatsScaledDecay 3 5 (mkRat 486 16807) = false := by decide
theorem neg_list_d8_eq :
    checkSpecies1List [(5, mkRat 1 50), (8, decay37 8)] = false := by decide

-- Non-vacuity witness --

theorem checkSpecies1BeatDecay_nonvacuous :
    (∃ c, checkSpecies1BeatDecay c = true) ∧ (∃ c, checkSpecies1BeatDecay c = false) :=
  ⟨⟨certTightPlusOne, pos_tightPlusOne⟩, ⟨certExactDecay, neg_exactDecay⟩⟩

-- Axiom audit (compiled output captured in compile_axioms.log) --

#print axioms checkSpecies1BeatDecay_iff
#print axioms beatsFrac_of_le
#print axioms beatsFrac_equiv
#print axioms beatsFrac_scale_cert_pos
#print axioms beatsFrac_scale_rhs_pos
#print axioms decay37_strict_anti
#print axioms beatsDecay_of_beatsDecayWithMargin
#print axioms beatsDecay_of_beatsScaledDecay
#print axioms checkSpecies1BeatDecay_of_all4
#print axioms checkSpecies1BeatDecay_of_margin
#print axioms checkSpecies1BeatDecay_mono
#print axioms checkSpecies1List_iff
#print axioms pos_tightPlusOne
#print axioms pos_marginPlusOne_margin
#print axioms neg_exactDecay
#print axioms neg_negDenD5
#print axioms neg_exactMarginBoundary_margin
#print axioms checkSpecies1BeatDecay_nonvacuous

end Species1CertVerifier

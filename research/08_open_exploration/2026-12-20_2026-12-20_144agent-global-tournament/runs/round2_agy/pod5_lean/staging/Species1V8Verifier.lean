/-!
# `Species1V8Verifier.lean` — Gate v8 Species 1 Verifier in Pure Lean 4.32.2

Zero external imports (Lean 4.32.2 `Init` only). Zero Mathlib, zero `sorry`,
zero `admit`, zero `native_decide`, zero custom axioms.

Formalizes the exact Gate v8 Species 1 verification specification from
`checks/verify_candidate.py` (`GATE_VERSION = "2026-12-20-v8"`), extended with
explicit integer-`M` cardinality validity for `C_7^{⊠ d}` (`d = 4, 5, 6, 7`):

1. **Exact rational arithmetic (`Q`)**: cross-multiplication equivalence,
   order (`le`, `lt`), field operations (`add`, `sub`, `mul`, `neg`, `pow`),
   Boolean checkers (`leBool`, `ltBool`, `eqBool`) with proved `iff`
   soundness & completeness, and core order lemmas.
2. **Gate v8 exact constants & local-decay thresholds**:
   - `strictMargin = 1 / 10^9` (`1e-9`)
   - `localDecayBase d = (3 / 7)^d`
   - `requiredThreshold d = (3 / 7)^d * (1 + 1 / 10^9)`
   - Kernel-proved exact rational forms for `d = 4, 5, 6, 7`.
3. **Kernel-certified `vartheta(C_7)^d` brackets & integer-`M` validity**:
   - Cubic minimal polynomial `p(x) = x^3 - x^2 - 2x + 1` of `rho = 2 cos(pi/7)`
   - Compact rational root bracket `rhoLo = 373/207 < rho < 182/101 = rhoHi`
     with `p(rhoLo) = -197/8869743 < 0 < 181/1030301 = p(rhoHi)` and
     `p'(x) = 3x^2 - 2x - 2 > 0` for all `x >= rhoLo`
   - Lovasz theta rational images `vtLo = 2611/787` and `vtHi = 637/192`
     satisfying `7 * rho / (2 + rho)` strictly monotonically for `rho > 0`
   - Kernel-checked floor brackets `floor_d < vtLo^d < vtHi^d < floor_d + 1`
     for all `d = 1..7` yielding `[3, 11, 36, 121, 401, 1333, 4424]`
   - Proof that no integer `M` lies in `[vtLo^d, vtHi^d]` for `d = 1..7`
   - `ValidIntM d M := 1 ≤ M ∧ M ≤ varthetaFloor d` and record-window
     `ValidIntMRecord d M := recordM d ≤ M ∧ M ≤ varthetaFloor d`
     (`recordM`: `d=4: 108`, `d=5: 367`, `d=6: 1118`, `d=7: 3686`).
4. **Gate v8 Species 1 verifier (`verifySpecies1V8`)**:
   - Direction must be `higherIsBetter`
   - Margins at `d = 5, 6, 7` must strictly exceed `(3/7)^d * (1 + 1e-9)`
     (`d = 4` is advisory only, matching `verify_candidate.py`)
   - `C_5 @ sqrt(5)` control values at `d = 4, 5, 6, 7` must all be `<= tol`
     (Gate v8 sets `tol = strictMargin = 1e-9`)
   - Explicit certification flags: `isCertifiedAllCoords = true` and
     `assumesIrrationalIntegerSize = false`
   - Integer-`M` validity at `d = 4, 5, 6, 7`: `1 ≤ M_d ≤ floor(vartheta(C_7)^d)`
   - Full `verifySpecies1V8_iff` soundness & completeness theorem,
     tolerance monotonicity, `d=4` advisory independence, and individual
     rejection theorems for every failure mode.
5. **Kernel-verified `decide` test suite**: 5 passing and 20 failing tests
   covering every Gate v8 check, exact threshold boundaries, `C_5 @ sqrt(5)`
   control boundaries, flag violations, direction violation, integer-`M`
   violations, and the separation between `verifyGateV8Only` and
   `verifySpecies1V8Strict`.

Note on scope: passing `verifySpecies1V8` certifies eligibility under the
Gate v8 numerical/flag/integer-`M` specification; it does not prove an
asymptotic `Theta(C_7)` bound.
-/

namespace Species1V8Verifier

/-! ## 1. Exact Rational Arithmetic (`Q`) -/

/-- Setoid-free exact rational numbers `num / den` with `den > 0`. -/
structure Q where
  num : Int
  den : Nat
  den_pos : 0 < den
deriving Repr

namespace Q

/-- Cross-multiplication equality relation. -/
def equiv (a b : Q) : Prop :=
  a.num * (b.den : Int) = b.num * (a.den : Int)

/-- Cross-multiplication non-strict order `a ≤ b`. -/
def le (a b : Q) : Prop :=
  a.num * (b.den : Int) ≤ b.num * (a.den : Int)

/-- Cross-multiplication strict order `a < b`. -/
def lt (a b : Q) : Prop :=
  a.num * (b.den : Int) < b.num * (a.den : Int)

/-- Embed an integer `z` as `z / 1`. -/
def ofInt (z : Int) : Q :=
  ⟨z, 1, by decide⟩

/-- Embed a natural number `n` as `n / 1`. -/
def ofNat (n : Nat) : Q :=
  ⟨(n : Int), 1, by decide⟩

/-- Rational `0 = 0 / 1`. -/
def zero : Q := ofInt 0

/-- Rational `1 = 1 / 1`. -/
def one : Q := ofInt 1

/-- Exact negation. -/
def neg (a : Q) : Q :=
  ⟨-a.num, a.den, a.den_pos⟩

/-- Exact addition. -/
def add (a b : Q) : Q :=
  ⟨a.num * (b.den : Int) + b.num * (a.den : Int), a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

/-- Exact subtraction. -/
def sub (a b : Q) : Q :=
  ⟨a.num * (b.den : Int) - b.num * (a.den : Int), a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

/-- Exact multiplication. -/
def mul (a b : Q) : Q :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

/-- Exact natural-number exponentiation. -/
def pow (a : Q) : Nat → Q
  | 0 => one
  | n + 1 => mul a (pow a n)

/-- Exact Boolean equality checker. -/
def eqBool (a b : Q) : Bool :=
  decide (a.num * (b.den : Int) = b.num * (a.den : Int))

/-- Exact Boolean `≤` checker. -/
def leBool (a b : Q) : Bool :=
  decide (a.num * (b.den : Int) ≤ b.num * (a.den : Int))

/-- Exact Boolean `<` checker. -/
def ltBool (a b : Q) : Bool :=
  decide (a.num * (b.den : Int) < b.num * (a.den : Int))

instance instDecidableEquiv (a b : Q) : Decidable (equiv a b) :=
  inferInstanceAs (Decidable (a.num * (b.den : Int) = b.num * (a.den : Int)))

instance instDecidableLe (a b : Q) : Decidable (le a b) :=
  inferInstanceAs (Decidable (a.num * (b.den : Int) ≤ b.num * (a.den : Int)))

instance instDecidableLt (a b : Q) : Decidable (lt a b) :=
  inferInstanceAs (Decidable (a.num * (b.den : Int) < b.num * (a.den : Int)))

@[simp]
theorem eqBool_eq_true_iff (a b : Q) : eqBool a b = true ↔ equiv a b := by
  simp [eqBool, equiv]

@[simp]
theorem leBool_eq_true_iff (a b : Q) : leBool a b = true ↔ le a b := by
  simp [leBool, le]

@[simp]
theorem ltBool_eq_true_iff (a b : Q) : ltBool a b = true ↔ lt a b := by
  simp [ltBool, lt]

theorem den_pos_int (a : Q) : (0 : Int) < (a.den : Int) :=
  Int.ofNat_lt.mpr a.den_pos

theorem den_ne_zero_int (a : Q) : (a.den : Int) ≠ 0 :=
  Int.ne_of_gt (den_pos_int a)

theorem equiv_refl (a : Q) : equiv a a := rfl

theorem equiv_symm {a b : Q} (h : equiv a b) : equiv b a := h.symm

theorem le_refl (a : Q) : le a a := Int.le_refl _

theorem lt_irrefl (a : Q) : ¬ lt a a := Int.lt_irrefl _

theorem le_of_lt {a b : Q} (h : lt a b) : le a b := Int.le_of_lt h

theorem not_le_of_lt {a b : Q} (h : lt b a) : ¬ le a b := by
  intro hle
  exact Int.lt_irrefl _ (Int.lt_of_le_of_lt hle h)

theorem not_lt_of_le {a b : Q} (h : le b a) : ¬ lt a b := by
  intro hlt
  exact Int.lt_irrefl _ (Int.lt_of_le_of_lt h hlt)

theorem not_lt_of_equiv {a b : Q} (h : equiv a b) : ¬ lt a b := by
  intro hlt
  unfold equiv at h
  unfold lt at hlt
  rw [h] at hlt
  exact Int.lt_irrefl _ hlt

theorem lt_of_le_of_not_equiv {a b : Q} (hle : le a b) (hne : ¬ equiv a b) : lt a b := by
  unfold le at hle
  unfold equiv at hne
  unfold lt
  omega

theorem le_trans {a b c : Q} (hab : le a b) (hbc : le b c) : le a c := by
  unfold le at hab hbc ⊢
  have hb : (0 : Int) < (b.den : Int) := den_pos_int b
  have h1 : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hab (Int.le_of_lt (den_pos_int c))
  have h2 : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hbc (Int.le_of_lt (den_pos_int a))
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    ac_rfl
  have h3 : a.num * (b.den : Int) * (c.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.le_trans h1 (hmid ▸ h2)
  have hlhs : a.num * (b.den : Int) * (c.den : Int) = (b.den : Int) * (a.num * (c.den : Int)) := by
    ac_rfl
  have hrhs : c.num * (b.den : Int) * (a.den : Int) = (b.den : Int) * (c.num * (a.den : Int)) := by
    ac_rfl
  rw [hlhs, hrhs] at h3
  exact Int.le_of_mul_le_mul_left h3 hb

theorem lt_of_lt_of_le {a b c : Q} (hab : lt a b) (hbc : le b c) : lt a c := by
  unfold lt at hab ⊢
  unfold le at hbc
  have hb : (0 : Int) < (b.den : Int) := den_pos_int b
  have h1 : a.num * (b.den : Int) * (c.den : Int) < b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_lt_mul_of_pos_right hab (den_pos_int c)
  have h2 : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hbc (Int.le_of_lt (den_pos_int a))
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    ac_rfl
  have h3 : a.num * (b.den : Int) * (c.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.lt_of_lt_of_le h1 (hmid ▸ h2)
  have hlhs : a.num * (b.den : Int) * (c.den : Int) = (b.den : Int) * (a.num * (c.den : Int)) := by
    ac_rfl
  have hrhs : c.num * (b.den : Int) * (a.den : Int) = (b.den : Int) * (c.num * (a.den : Int)) := by
    ac_rfl
  rw [hlhs, hrhs] at h3
  exact Int.lt_of_mul_lt_mul_left h3 (Int.le_of_lt hb)

theorem lt_of_le_of_lt {a b c : Q} (hab : le a b) (hbc : lt b c) : lt a c := by
  unfold le at hab
  unfold lt at hbc ⊢
  have hb : (0 : Int) < (b.den : Int) := den_pos_int b
  have h1 : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right hab (Int.le_of_lt (den_pos_int c))
  have h2 : b.num * (c.den : Int) * (a.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_lt_mul_of_pos_right hbc (den_pos_int a)
  have hmid : b.num * (a.den : Int) * (c.den : Int) = b.num * (c.den : Int) * (a.den : Int) := by
    ac_rfl
  have h3 : a.num * (b.den : Int) * (c.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.lt_of_le_of_lt h1 (hmid ▸ h2)
  have hlhs : a.num * (b.den : Int) * (c.den : Int) = (b.den : Int) * (a.num * (c.den : Int)) := by
    ac_rfl
  have hrhs : c.num * (b.den : Int) * (a.den : Int) = (b.den : Int) * (c.num * (a.den : Int)) := by
    ac_rfl
  rw [hlhs, hrhs] at h3
  exact Int.lt_of_mul_lt_mul_left h3 (Int.le_of_lt hb)

theorem lt_trans {a b c : Q} (hab : lt a b) (hbc : lt b c) : lt a c :=
  lt_of_lt_of_le hab (le_of_lt hbc)

theorem lt_add_of_pos_right (a : Q) {ε : Q} (hε : lt zero ε) : lt a (add a ε) := by
  unfold lt zero ofInt at hε
  have hεnum : (0 : Int) < ε.num := by
    simpa [Int.mul_one, Int.zero_mul] using hε
  unfold lt add
  simp only [Int.natCast_mul]
  have hda : (0 : Int) < (a.den : Int) := den_pos_int a
  have hpos : (0 : Int) < ε.num * (a.den : Int) * (a.den : Int) :=
    Int.mul_pos (Int.mul_pos hεnum hda) hda
  have hlhs : a.num * ((a.den : Int) * (ε.den : Int)) = a.num * (ε.den : Int) * (a.den : Int) := by
    ac_rfl
  have hrhs : (a.num * (ε.den : Int) + ε.num * (a.den : Int)) * (a.den : Int) =
      a.num * (ε.den : Int) * (a.den : Int) + ε.num * (a.den : Int) * (a.den : Int) := by
    rw [Int.add_mul]
  rw [hlhs, hrhs]
  omega

end Q

/-! ## 2. Gate v8 Exact Constants & Local-Decay Thresholds -/

/-- Gate v8 `STRICT_MARGIN = 1e-9 = 1 / 10^9`. -/
def strictMargin : Q :=
  ⟨1, 1000000000, by decide⟩

/-- Multiplicative factor `1 + STRICT_MARGIN = 1000000001 / 1000000000`. -/
def onePlusMargin : Q :=
  Q.add Q.one strictMargin

/-- Local-decay ratio `3 / 7`. -/
def threeSevenths : Q :=
  ⟨3, 7, by decide⟩

/-- Exact local-decay baseline `(3 / 7)^d`. -/
def localDecayBase (d : Nat) : Q :=
  threeSevenths.pow d

/-- Exact Gate v8 Species 1 strict threshold `(3 / 7)^d * (1 + 1e-9)`. -/
def requiredThreshold (d : Nat) : Q :=
  Q.mul (localDecayBase d) onePlusMargin

theorem strictMargin_pos : Q.lt Q.zero strictMargin := by decide

theorem onePlusMargin_equiv :
    Q.equiv onePlusMargin ⟨1000000001, 1000000000, by decide⟩ := by decide

theorem localDecayBase_4_equiv :
    Q.equiv (localDecayBase 4) ⟨81, 2401, by decide⟩ := by decide

theorem localDecayBase_5_equiv :
    Q.equiv (localDecayBase 5) ⟨243, 16807, by decide⟩ := by decide

theorem localDecayBase_6_equiv :
    Q.equiv (localDecayBase 6) ⟨729, 117649, by decide⟩ := by decide

theorem localDecayBase_7_equiv :
    Q.equiv (localDecayBase 7) ⟨2187, 823543, by decide⟩ := by decide

theorem requiredThreshold_4_equiv :
    Q.equiv (requiredThreshold 4) ⟨11571428583, 343000000000, by decide⟩ := by decide

theorem requiredThreshold_5_equiv :
    Q.equiv (requiredThreshold 5) ⟨34714285749, 2401000000000, by decide⟩ := by decide

theorem requiredThreshold_6_equiv :
    Q.equiv (requiredThreshold 6) ⟨104142857247, 16807000000000, by decide⟩ := by decide

theorem requiredThreshold_7_equiv :
    Q.equiv (requiredThreshold 7) ⟨312428571741, 117649000000000, by decide⟩ := by decide

theorem localDecayBase_lt_requiredThreshold_5 :
    Q.lt (localDecayBase 5) (requiredThreshold 5) := by decide

theorem localDecayBase_lt_requiredThreshold_6 :
    Q.lt (localDecayBase 6) (requiredThreshold 6) := by decide

theorem localDecayBase_lt_requiredThreshold_7 :
    Q.lt (localDecayBase 7) (requiredThreshold 7) := by decide

/-! ## 3. Exact `vartheta(C_7)^d` Rational Brackets & Integer-`M` Validity -/

/-- Minimal polynomial `p(x) = x^3 - x^2 - 2x + 1` of `rho = 2 cos(pi/7)`. -/
def cubicP (x : Q) : Q :=
  Q.add (Q.sub (Q.sub (x.pow 3) (x.pow 2)) (Q.mul (Q.ofInt 2) x)) Q.one

/-- Derivative `p'(x) = 3x^2 - 2x - 2` of `cubicP`. -/
def cubicPDeriv (x : Q) : Q :=
  Q.sub (Q.sub (Q.mul (Q.ofInt 3) (x.pow 2)) (Q.mul (Q.ofInt 2) x)) (Q.ofInt 2)

/-- Compact rational lower bound `373 / 207 < 2 cos(pi/7)`. -/
def rhoLo : Q := ⟨373, 207, by decide⟩

/-- Compact rational upper bound `2 cos(pi/7) < 182 / 101`. -/
def rhoHi : Q := ⟨182, 101, by decide⟩

/-- Rational image `7 * rhoLo / (2 + rhoLo) = 2611 / 787`. -/
def vtLo : Q := ⟨2611, 787, by decide⟩

/-- Rational image `7 * rhoHi / (2 + rhoHi) = 637 / 192`. -/
def vtHi : Q := ⟨637, 192, by decide⟩

/-- Sign change of `p` across `[rhoLo, rhoHi]`. -/
theorem rhoLo_lt_rhoHi : Q.lt rhoLo rhoHi := by decide

theorem cubicP_rhoLo_equiv :
    Q.equiv (cubicP rhoLo) ⟨-197, 8869743, by decide⟩ := by decide

theorem cubicP_rhoHi_equiv :
    Q.equiv (cubicP rhoHi) ⟨181, 1030301, by decide⟩ := by decide

theorem cubicP_rhoLo_neg : Q.lt (cubicP rhoLo) Q.zero := by decide

theorem cubicP_rhoHi_pos : Q.lt Q.zero (cubicP rhoHi) := by decide

/-- Exact rational cross-check: `vtLo * (2 + rhoLo) = 7 * rhoLo`. -/
theorem vtLo_eq_vartheta_rhoLo :
    Q.equiv (Q.mul vtLo (Q.add (Q.ofInt 2) rhoLo)) (Q.mul (Q.ofInt 7) rhoLo) := by decide

/-- Exact rational cross-check: `vtHi * (2 + rhoHi) = 7 * rhoHi`. -/
theorem vtHi_eq_vartheta_rhoHi :
    Q.equiv (Q.mul vtHi (Q.add (Q.ofInt 2) rhoHi)) (Q.mul (Q.ofInt 7) rhoHi) := by decide

theorem vtLo_lt_vtHi : Q.lt vtLo vtHi := by decide

/-- `p'(x) = 3x^2 - 2x - 2 = x(3x - 2) - 2 > 0` for all `x ≥ 3/2`, hence on `[rhoLo, rhoHi]`. -/
theorem cubicPDeriv_pos_of_ge_rhoLo (x : Q) (hx : Q.le rhoLo x) :
    Q.lt Q.zero (cubicPDeriv x) := by
  have hx1 : Q.le ⟨3, 2, by decide⟩ x := Q.le_trans (by decide) hx
  unfold Q.le at hx1
  have hd : (0 : Int) < (x.den : Int) := Q.den_pos_int x
  have h1 : (3 : Int) * (x.den : Int) ≤ 2 * x.num := by
    simpa [Int.mul_comm] using hx1
  -- Direct integer proof: 4 * (3n^2 - 2nd - 2d^2) = (2n - 3d) * (6n + 5d) + 7d^2 > 0.
  have ha : (0 : Int) ≤ 2 * x.num - 3 * (x.den : Int) := by omega
  have hb : (0 : Int) ≤ 6 * x.num + 5 * (x.den : Int) := by omega
  have hprod : (0 : Int) ≤ (2 * x.num - 3 * (x.den : Int)) * (6 * x.num + 5 * (x.den : Int)) :=
    Int.mul_nonneg ha hb
  have hd2 : (0 : Int) < (x.den : Int) * (x.den : Int) := Int.mul_pos hd hd
  have hfac :
      4 * (3 * (x.num * x.num) - 2 * (x.num * (x.den : Int)) - 2 * ((x.den : Int) * (x.den : Int))) =
      (2 * x.num - 3 * (x.den : Int)) * (6 * x.num + 5 * (x.den : Int)) +
      7 * ((x.den : Int) * (x.den : Int)) := by
    grind
  have hcore :
      (0 : Int) <
      3 * (x.num * x.num) - 2 * (x.num * (x.den : Int)) - 2 * ((x.den : Int) * (x.den : Int)) := by
    omega
  simp only [Q.lt, Q.zero, cubicPDeriv, Q.sub, Q.mul, Q.pow, Q.one, Q.ofInt,
    Int.natCast_mul, Int.natCast_one, Int.zero_mul, Int.mul_one, Int.one_mul]
  have hfull :
      3 * (x.num * x.num) * (x.den : Int) - 2 * x.num * ((x.den : Int) * (x.den : Int)) -
        2 * ((x.den : Int) * (x.den : Int) * (x.den : Int)) =
      (x.den : Int) *
        (3 * (x.num * x.num) - 2 * (x.num * (x.den : Int)) - 2 * ((x.den : Int) * (x.den : Int))) := by
    grind
  rw [hfull]
  exact Int.mul_pos hd hcore

/-- Strict monotonicity of `f(r) = 7r / (2 + r)` in cross-multiplied form:
    if `0 < r₁ < r₂`, `v₁(2 + r₁) = 7r₁`, and `v₂(2 + r₂) = 7r₂`, then `v₁ < v₂`. -/
theorem vartheta_strict_mono_rat {r₁ r₂ v₁ v₂ : Q}
    (hr1 : Q.lt Q.zero r₁) (h12 : Q.lt r₁ r₂)
    (hv1 : Q.equiv (Q.mul v₁ (Q.add (Q.ofInt 2) r₁)) (Q.mul (Q.ofInt 7) r₁))
    (hv2 : Q.equiv (Q.mul v₂ (Q.add (Q.ofInt 2) r₂)) (Q.mul (Q.ofInt 7) r₂)) :
    Q.lt v₁ v₂ := by
  have h1pos : (0 : Int) < r₁.num := by
    unfold Q.lt Q.zero Q.ofInt at hr1
    simpa [Int.mul_one, Int.zero_mul] using hr1
  have hd1 : (0 : Int) < (r₁.den : Int) := Q.den_pos_int r₁
  have hd2 : (0 : Int) < (r₂.den : Int) := Q.den_pos_int r₂
  have hdv1 : (0 : Int) < (v₁.den : Int) := Q.den_pos_int v₁
  have hdv2 : (0 : Int) < (v₂.den : Int) := Q.den_pos_int v₂
  have h2r1 : (0 : Int) < 2 * (r₁.den : Int) + r₁.num := by omega
  have hr2pos : (0 : Int) < r₂.num := by
    unfold Q.lt at h12
    have hprod : (0 : Int) < r₁.num * (r₂.den : Int) := Int.mul_pos h1pos hd2
    have htmp : (0 : Int) < r₂.num * (r₁.den : Int) := Int.lt_trans hprod h12
    exact Int.lt_of_not_ge (fun hle =>
      Int.not_lt_of_ge (Int.mul_nonpos_of_nonpos_of_nonneg hle (Int.le_of_lt hd1)) htmp)
  have h2r2 : (0 : Int) < 2 * (r₂.den : Int) + r₂.num := by omega
  unfold Q.equiv Q.mul Q.add Q.ofInt at hv1 hv2
  simp only [Int.natCast_mul, Int.natCast_one, Int.mul_one, Int.one_mul] at hv1 hv2
  have hv1' : v₁.num * (2 * (r₁.den : Int) + r₁.num) = 7 * r₁.num * (v₁.den : Int) := by
    have hcancel : (v₁.num * (2 * (r₁.den : Int) + r₁.num)) * (r₁.den : Int) =
        (7 * r₁.num * (v₁.den : Int)) * (r₁.den : Int) := by grind
    exact Int.eq_of_mul_eq_mul_right (Int.ne_of_gt hd1) hcancel
  have hv2' : v₂.num * (2 * (r₂.den : Int) + r₂.num) = 7 * r₂.num * (v₂.den : Int) := by
    have hcancel : (v₂.num * (2 * (r₂.den : Int) + r₂.num)) * (r₂.den : Int) =
        (7 * r₂.num * (v₂.den : Int)) * (r₂.den : Int) := by grind
    exact Int.eq_of_mul_eq_mul_right (Int.ne_of_gt hd2) hcancel
  have hden_pos : (0 : Int) < (2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num) :=
    Int.mul_pos h2r1 h2r2
  have hdiff_pos : (0 : Int) < 14 * (r₂.num * (r₁.den : Int) - r₁.num * (r₂.den : Int)) *
      ((v₁.den : Int) * (v₂.den : Int)) := by
    unfold Q.lt at h12
    have hsub : (0 : Int) < r₂.num * (r₁.den : Int) - r₁.num * (r₂.den : Int) := by omega
    exact Int.mul_pos (Int.mul_pos (by decide) hsub) (Int.mul_pos hdv1 hdv2)
  have hgap :
      v₂.num * (v₁.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num)) -
      v₁.num * (v₂.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num)) =
      14 * (r₂.num * (r₁.den : Int) - r₁.num * (r₂.den : Int)) *
      ((v₁.den : Int) * (v₂.den : Int)) := by
    have hL :
        v₁.num * (v₂.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num)) =
        7 * r₁.num * (2 * (r₂.den : Int) + r₂.num) * ((v₁.den : Int) * (v₂.den : Int)) := by
      calc v₁.num * (v₂.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num))
          = (v₁.num * (2 * (r₁.den : Int) + r₁.num)) * ((v₂.den : Int) * (2 * (r₂.den : Int) + r₂.num)) := by ac_rfl
        _ = (7 * r₁.num * (v₁.den : Int)) * ((v₂.den : Int) * (2 * (r₂.den : Int) + r₂.num)) := by rw [hv1']
        _ = 7 * r₁.num * (2 * (r₂.den : Int) + r₂.num) * ((v₁.den : Int) * (v₂.den : Int)) := by ac_rfl
    have hR :
        v₂.num * (v₁.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num)) =
        7 * r₂.num * (2 * (r₁.den : Int) + r₁.num) * ((v₁.den : Int) * (v₂.den : Int)) := by
      calc v₂.num * (v₁.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num))
          = (v₂.num * (2 * (r₂.den : Int) + r₂.num)) * ((v₁.den : Int) * (2 * (r₁.den : Int) + r₁.num)) := by ac_rfl
        _ = (7 * r₂.num * (v₂.den : Int)) * ((v₁.den : Int) * (2 * (r₁.den : Int) + r₁.num)) := by rw [hv2']
        _ = 7 * r₂.num * (2 * (r₁.den : Int) + r₁.num) * ((v₁.den : Int) * (v₂.den : Int)) := by ac_rfl
    rw [hL, hR]
    grind
  have hlt_scaled :
      v₁.num * (v₂.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num)) <
      v₂.num * (v₁.den : Int) * ((2 * (r₁.den : Int) + r₁.num) * (2 * (r₂.den : Int) + r₂.num)) := by
    omega
  unfold Q.lt
  exact Int.lt_of_mul_lt_mul_right hlt_scaled (Int.le_of_lt hden_pos)

/-- Exact rational floors `floor(vartheta(C_7)^d)` for `d = 0..7` (matches `MASTER_OBSTRUCTION_MAP` §6 E3). -/
def varthetaFloor : Nat → Nat
  | 0 => 1
  | 1 => 3
  | 2 => 11
  | 3 => 36
  | 4 => 121
  | 5 => 401
  | 6 => 1333
  | 7 => 4424
  | _ => 0

/-- Verified record independent-set sizes on `C_7^{⊠ d}` (`d = 4, 5, 6, 7`). -/
def recordM : Nat → Nat
  | 4 => 108
  | 5 => 367
  | 6 => 1118
  | 7 => 3686
  | _ => 0

/-- Exact kernel-checked bracket `floor_d < vtLo^d ∧ vtHi^d < floor_d + 1` for `d = 1..7`. -/
def varthetaBracketOk (d : Nat) : Bool :=
  Q.ltBool (Q.ofNat (varthetaFloor d)) (vtLo.pow d) &&
  Q.ltBool (vtHi.pow d) (Q.ofNat (varthetaFloor d + 1))

theorem varthetaBracket_d1 : varthetaBracketOk 1 = true := by decide
theorem varthetaBracket_d2 : varthetaBracketOk 2 = true := by decide
theorem varthetaBracket_d3 : varthetaBracketOk 3 = true := by decide
theorem varthetaBracket_d4 : varthetaBracketOk 4 = true := by decide
theorem varthetaBracket_d5 : varthetaBracketOk 5 = true := by decide
theorem varthetaBracket_d6 : varthetaBracketOk 6 = true := by decide
theorem varthetaBracket_d7 : varthetaBracketOk 7 = true := by decide

theorem varthetaFloor_le_seven_pow_d4 : varthetaFloor 4 ≤ 7 ^ 4 := by decide
theorem varthetaFloor_le_seven_pow_d5 : varthetaFloor 5 ≤ 7 ^ 5 := by decide
theorem varthetaFloor_le_seven_pow_d6 : varthetaFloor 6 ≤ 7 ^ 6 := by decide
theorem varthetaFloor_le_seven_pow_d7 : varthetaFloor 7 ≤ 7 ^ 7 := by decide

/-- No integer `M` lies inside the certified rational bracket `[vtLo^d, vtHi^d]`
    for any `d ∈ {1, ..., 7}` (formalizes Gate v8's non-integer `vartheta(C_7)^d` rule). -/
theorem no_int_in_vartheta_bracket (d : Nat) (h1 : 1 ≤ d) (h7 : d ≤ 7) (M : Nat) :
    ¬ (Q.le (vtLo.pow d) (Q.ofNat M) ∧ Q.le (Q.ofNat M) (vtHi.pow d)) := by
  have hbr : varthetaBracketOk d = true := by
    match d, h1, h7 with
    | 1, _, _ => exact varthetaBracket_d1
    | 2, _, _ => exact varthetaBracket_d2
    | 3, _, _ => exact varthetaBracket_d3
    | 4, _, _ => exact varthetaBracket_d4
    | 5, _, _ => exact varthetaBracket_d5
    | 6, _, _ => exact varthetaBracket_d6
    | 7, _, _ => exact varthetaBracket_d7
  simp only [varthetaBracketOk, Bool.and_eq_true, Q.ltBool_eq_true_iff] at hbr
  intro ⟨hlo, hhi⟩
  have hgt : Q.lt (Q.ofNat (varthetaFloor d)) (Q.ofNat M) := Q.lt_of_lt_of_le hbr.1 hlo
  have hlt : Q.lt (Q.ofNat M) (Q.ofNat (varthetaFloor d + 1)) := Q.lt_of_le_of_lt hhi hbr.2
  unfold Q.lt Q.ofNat at hgt hlt
  simp only [Int.natCast_one, Int.mul_one] at hgt hlt
  omega

/-- Valid integer cardinality `M` of a non-empty independent set in `C_7^{⊠ d}`:
    `1 ≤ M ≤ floor(vartheta(C_7)^d)`. -/
def ValidIntM (d M : Nat) : Prop :=
  1 ≤ M ∧ M ≤ varthetaFloor d

def isValidIntMBool (d M : Nat) : Bool :=
  decide (1 ≤ M) && decide (M ≤ varthetaFloor d)

@[simp]
theorem isValidIntMBool_eq_true_iff (d M : Nat) :
    isValidIntMBool d M = true ↔ ValidIntM d M := by
  simp [isValidIntMBool, ValidIntM]

/-- Valid integer cardinality `M` in the active record window `[recordM d, floor(vartheta(C_7)^d)]`. -/
def ValidIntMRecord (d M : Nat) : Prop :=
  recordM d ≤ M ∧ M ≤ varthetaFloor d

def isValidIntMRecordBool (d M : Nat) : Bool :=
  decide (recordM d ≤ M) && decide (M ≤ varthetaFloor d)

@[simp]
theorem isValidIntMRecordBool_eq_true_iff (d M : Nat) :
    isValidIntMRecordBool d M = true ↔ ValidIntMRecord d M := by
  simp [isValidIntMRecordBool, ValidIntMRecord]

/-! ## 4. Gate v8 Species 1 Verifier -/

/-- Metric direction tag (`verify_candidate.py` requires `higher_is_better`). -/
inductive Direction where
  | higherIsBetter
  | lowerIsBetter
  | unknown
deriving DecidableEq, Repr

/-- Indexed tuple over Gate v8 Species 1 dimensions `d = 4, 5, 6, 7`. -/
structure Dim4to7 (α : Type) where
  d4 : α
  d5 : α
  d6 : α
  d7 : α
deriving Repr

/-- Structured representation of a Gate v8 Species 1 submission plus integer-`M` witnesses. -/
structure Species1Submission where
  direction : Direction
  margins : Dim4to7 Q
  c5Control : Dim4to7 Q
  isCertifiedAllCoords : Bool
  assumesIrrationalIntegerSize : Bool
  intM : Dim4to7 Nat
deriving Repr

/-! ### Individual Predicate Specs & Boolean Checkers -/

def DirectionOk (s : Species1Submission) : Prop :=
  s.direction = Direction.higherIsBetter

def directionOkBool (s : Species1Submission) : Bool :=
  s.direction == Direction.higherIsBetter

@[simp]
theorem directionOkBool_eq_true_iff (s : Species1Submission) :
    directionOkBool s = true ↔ DirectionOk s := by
  simp [directionOkBool, DirectionOk]

/-- Strict local-decay beat at dimension `d`: `x > (3/7)^d * (1 + 1e-9)`. -/
def BeatsLocalDecayAt (d : Nat) (x : Q) : Prop :=
  Q.lt (requiredThreshold d) x

def beatsLocalDecayAtBool (d : Nat) (x : Q) : Bool :=
  Q.ltBool (requiredThreshold d) x

@[simp]
theorem beatsLocalDecayAtBool_eq_true_iff (d : Nat) (x : Q) :
    beatsLocalDecayAtBool d x = true ↔ BeatsLocalDecayAt d x := by
  simp [beatsLocalDecayAtBool, BeatsLocalDecayAt]

/-- Required Species 1 beats at `d = 5, 6, 7` (`d = 4` is advisory only in Gate v8). -/
def BeatsLocalDecay567 (s : Species1Submission) : Prop :=
  BeatsLocalDecayAt 5 s.margins.d5 ∧
  BeatsLocalDecayAt 6 s.margins.d6 ∧
  BeatsLocalDecayAt 7 s.margins.d7

def beatsLocalDecay567Bool (s : Species1Submission) : Bool :=
  beatsLocalDecayAtBool 5 s.margins.d5 &&
  beatsLocalDecayAtBool 6 s.margins.d6 &&
  beatsLocalDecayAtBool 7 s.margins.d7

@[simp]
theorem beatsLocalDecay567Bool_eq_true_iff (s : Species1Submission) :
    beatsLocalDecay567Bool s = true ↔ BeatsLocalDecay567 s := by
  simp [beatsLocalDecay567Bool, BeatsLocalDecay567, and_assoc]

/-- Advisory-only `d = 4` beat against `(3/7)^4` (`verify_candidate.py` lines 602–611). -/
def AdvisoryD4Beats (s : Species1Submission) : Prop :=
  Q.lt (localDecayBase 4) s.margins.d4

/-- `C_5 @ sqrt(5)` null-separation control check: all `d = 4..7` values `<= tol`. -/
def C5ControlWithinTol (tol : Q) (s : Species1Submission) : Prop :=
  Q.le s.c5Control.d4 tol ∧
  Q.le s.c5Control.d5 tol ∧
  Q.le s.c5Control.d6 tol ∧
  Q.le s.c5Control.d7 tol

def c5ControlWithinTolBool (tol : Q) (s : Species1Submission) : Bool :=
  Q.leBool s.c5Control.d4 tol &&
  Q.leBool s.c5Control.d5 tol &&
  Q.leBool s.c5Control.d6 tol &&
  Q.leBool s.c5Control.d7 tol

@[simp]
theorem c5ControlWithinTolBool_eq_true_iff (tol : Q) (s : Species1Submission) :
    c5ControlWithinTolBool tol s = true ↔ C5ControlWithinTol tol s := by
  simp [c5ControlWithinTolBool, C5ControlWithinTol, and_assoc]

/-- Explicit Gate v8 Species 1 certification flags. -/
def CertifiedFlagsOk (s : Species1Submission) : Prop :=
  s.isCertifiedAllCoords = true ∧ s.assumesIrrationalIntegerSize = false

def certifiedFlagsOkBool (s : Species1Submission) : Bool :=
  s.isCertifiedAllCoords && !s.assumesIrrationalIntegerSize

@[simp]
theorem certifiedFlagsOkBool_eq_true_iff (s : Species1Submission) :
    certifiedFlagsOkBool s = true ↔ CertifiedFlagsOk s := by
  cases s.isCertifiedAllCoords <;> cases s.assumesIrrationalIntegerSize <;>
    simp [certifiedFlagsOkBool, CertifiedFlagsOk]

/-- Integer-`M` validity across all Species 1 dimensions `d = 4, 5, 6, 7`. -/
def IntMValidAll (s : Species1Submission) : Prop :=
  ValidIntM 4 s.intM.d4 ∧
  ValidIntM 5 s.intM.d5 ∧
  ValidIntM 6 s.intM.d6 ∧
  ValidIntM 7 s.intM.d7

def intMValidAllBool (s : Species1Submission) : Bool :=
  isValidIntMBool 4 s.intM.d4 &&
  isValidIntMBool 5 s.intM.d5 &&
  isValidIntMBool 6 s.intM.d6 &&
  isValidIntMBool 7 s.intM.d7

@[simp]
theorem intMValidAllBool_eq_true_iff (s : Species1Submission) :
    intMValidAllBool s = true ↔ IntMValidAll s := by
  simp [intMValidAllBool, IntMValidAll, and_assoc]

/-- Gate v8 specification *without* the extra integer-`M` field check. -/
def GateV8OnlySpec (tol : Q) (s : Species1Submission) : Prop :=
  DirectionOk s ∧
  BeatsLocalDecay567 s ∧
  C5ControlWithinTol tol s ∧
  CertifiedFlagsOk s

def verifyGateV8Only (tol : Q) (s : Species1Submission) : Bool :=
  directionOkBool s &&
  beatsLocalDecay567Bool s &&
  c5ControlWithinTolBool tol s &&
  certifiedFlagsOkBool s

@[simp]
theorem verifyGateV8Only_iff (tol : Q) (s : Species1Submission) :
    verifyGateV8Only tol s = true ↔ GateV8OnlySpec tol s := by
  simp [verifyGateV8Only, GateV8OnlySpec, and_assoc]

/-- Full Species 1 Gate v8 specification including integer-`M` validity (`d = 4..7`). -/
def Species1V8Spec (tol : Q) (s : Species1Submission) : Prop :=
  GateV8OnlySpec tol s ∧ IntMValidAll s

def verifySpecies1V8 (tol : Q) (s : Species1Submission) : Bool :=
  verifyGateV8Only tol s && intMValidAllBool s

/-- Gate v8 strict verifier pinned to `tol = strictMargin = 1 / 10^9`. -/
def verifySpecies1V8Strict (s : Species1Submission) : Bool :=
  verifySpecies1V8 strictMargin s

/-! ### Main Soundness, Completeness & Structural Theorems -/

@[simp]
theorem verifySpecies1V8_iff (tol : Q) (s : Species1Submission) :
    verifySpecies1V8 tol s = true ↔ Species1V8Spec tol s := by
  simp [verifySpecies1V8, Species1V8Spec]

theorem verifySpecies1V8Strict_iff (s : Species1Submission) :
    verifySpecies1V8Strict s = true ↔ Species1V8Spec strictMargin s :=
  verifySpecies1V8_iff strictMargin s

theorem verifySpecies1V8_implies_gateV8Only {tol : Q} {s : Species1Submission}
    (h : verifySpecies1V8 tol s = true) : verifyGateV8Only tol s = true := by
  rw [verifySpecies1V8_iff] at h
  rw [verifyGateV8Only_iff]
  exact h.1

theorem verifySpecies1V8_monotone_tol {tol₁ tol₂ : Q} {s : Species1Submission}
    (htol : Q.le tol₁ tol₂) (h : verifySpecies1V8 tol₁ s = true) :
    verifySpecies1V8 tol₂ s = true := by
  rw [verifySpecies1V8_iff] at h ⊢
  refine ⟨⟨h.1.1, h.1.2.1, ?_, h.1.2.2.2⟩, h.2⟩
  rcases h.1.2.2.1 with ⟨h4, h5, h6, h7⟩
  exact ⟨Q.le_trans h4 htol, Q.le_trans h5 htol, Q.le_trans h6 htol, Q.le_trans h7 htol⟩

/-- Changing the advisory `d = 4` margin never changes the verifier verdict. -/
theorem verifySpecies1V8_advisory_d4_independent (tol : Q) (s : Species1Submission) (m4 : Q) :
    verifySpecies1V8 tol { s with margins := { s.margins with d4 := m4 } } =
    verifySpecies1V8 tol s := by
  rfl

theorem reject_if_wrong_direction {tol : Q} {s : Species1Submission}
    (h : s.direction ≠ Direction.higherIsBetter) :
    verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact h hb.1.1

theorem reject_if_d5_at_or_below_threshold {tol : Q} {s : Species1Submission}
    (h : Q.le s.margins.d5 (requiredThreshold 5)) :
    verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact Q.not_lt_of_le h hb.1.2.1.1

theorem reject_if_d6_at_or_below_threshold {tol : Q} {s : Species1Submission}
    (h : Q.le s.margins.d6 (requiredThreshold 6)) :
    verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact Q.not_lt_of_le h hb.1.2.1.2.1

theorem reject_if_d7_at_or_below_threshold {tol : Q} {s : Species1Submission}
    (h : Q.le s.margins.d7 (requiredThreshold 7)) :
    verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact Q.not_lt_of_le h hb.1.2.1.2.2

theorem reject_if_c5_above_tol_d4 {tol : Q} {s : Species1Submission}
    (h : Q.lt tol s.c5Control.d4) : verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact Q.not_le_of_lt h hb.1.2.2.1.1

theorem reject_if_c5_above_tol_d5 {tol : Q} {s : Species1Submission}
    (h : Q.lt tol s.c5Control.d5) : verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact Q.not_le_of_lt h hb.1.2.2.1.2.1

theorem reject_if_c5_above_tol_d6 {tol : Q} {s : Species1Submission}
    (h : Q.lt tol s.c5Control.d6) : verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact Q.not_le_of_lt h hb.1.2.2.1.2.2.1

theorem reject_if_c5_above_tol_d7 {tol : Q} {s : Species1Submission}
    (h : Q.lt tol s.c5Control.d7) : verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact Q.not_le_of_lt h hb.1.2.2.1.2.2.2

theorem reject_if_not_certified_all_coords {tol : Q} {s : Species1Submission}
    (h : s.isCertifiedAllCoords = false) : verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    have ht := hb.1.2.2.2.1
    rw [h] at ht
    cases ht

theorem reject_if_assumes_irrational_size {tol : Q} {s : Species1Submission}
    (h : s.assumesIrrationalIntegerSize = true) : verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    have hf := hb.1.2.2.2.2
    rw [h] at hf
    cases hf

theorem reject_if_intM_invalid_d7 {tol : Q} {s : Species1Submission}
    (h : ¬ ValidIntM 7 s.intM.d7) : verifySpecies1V8 tol s = false := by
  cases hb : verifySpecies1V8 tol s
  · rfl
  · exfalso
    rw [verifySpecies1V8_iff] at hb
    exact h hb.2.2.2.2

/-! ## 5. Passing & Failing `decide` Test Suite -/

private def epsTiny : Q := ⟨1, 1000000000000000, by decide⟩ -- 1e-15

/-- Canonical passing submission: margins `2 * (3/7)^d`, zero `C_5` controls,
    and verified current record integer sizes `(108, 367, 1118, 3686)`. -/
def subCanonicalPass : Species1Submission where
  direction := Direction.higherIsBetter
  margins := {
    d4 := Q.mul (Q.ofInt 2) (localDecayBase 4)
    d5 := Q.mul (Q.ofInt 2) (localDecayBase 5)
    d6 := Q.mul (Q.ofInt 2) (localDecayBase 6)
    d7 := Q.mul (Q.ofInt 2) (localDecayBase 7)
  }
  c5Control := { d4 := Q.zero, d5 := Q.zero, d6 := Q.zero, d7 := Q.zero }
  isCertifiedAllCoords := true
  assumesIrrationalIntegerSize := false
  intM := { d4 := 108, d5 := 367, d6 := 1118, d7 := 3686 }

/-- Passing submission with advisory `d = 4` below `(3/7)^4` and `C_5` controls
    sitting exactly at the `1e-9` upper tolerance boundary. -/
def subAdvisoryD4ZeroAndBoundaryC5 : Species1Submission :=
  { subCanonicalPass with
    margins := { subCanonicalPass.margins with d4 := Q.zero }
    c5Control := {
      d4 := strictMargin
      d5 := strictMargin
      d6 := strictMargin
      d7 := strictMargin
    }
  }

/-- Passing submission clearing each `d = 5, 6, 7` threshold by `1e-15`,
    with maximum valid integer code sizes `(121, 401, 1333, 4424)`. -/
def subTightMarginMaxIntM : Species1Submission :=
  { subCanonicalPass with
    margins := {
      d4 := localDecayBase 4
      d5 := Q.add (requiredThreshold 5) epsTiny
      d6 := Q.add (requiredThreshold 6) epsTiny
      d7 := Q.add (requiredThreshold 7) epsTiny
    }
    intM := { d4 := 121, d5 := 401, d6 := 1333, d7 := 4424 }
  }

/-- Submission with `C_5` control `5e-7` (passes looser `tol = 1e-6`, fails strict `1e-9`). -/
def subMidC5Control : Species1Submission :=
  { subCanonicalPass with
    c5Control := {
      d4 := Q.neg epsTiny
      d5 := ⟨5, 10000000, by decide⟩
      d6 := Q.zero
      d7 := Q.neg strictMargin
    }
  }

/-! ### Passing `decide` Tests (5) -/

theorem test_pass_canonical :
    verifySpecies1V8Strict subCanonicalPass = true := by decide

theorem test_pass_advisory_d4_zero_and_boundary_c5 :
    verifySpecies1V8Strict subAdvisoryD4ZeroAndBoundaryC5 = true := by decide

theorem test_pass_tight_margin_max_intM :
    verifySpecies1V8Strict subTightMarginMaxIntM = true := by decide

theorem test_pass_custom_tol_1e6 :
    verifySpecies1V8 ⟨1, 1000000, by decide⟩ subMidC5Control = true := by decide

theorem test_pass_record_window_and_legacy_sizes :
    (isValidIntMRecordBool 4 108 && isValidIntMRecordBool 5 367 &&
     isValidIntMRecordBool 6 1118 && isValidIntMRecordBool 7 3686 &&
     isValidIntMBool 6 1109 && isValidIntMBool 7 3670) = true := by decide

/-! ### Failing `decide` Tests (20) -/

theorem test_fail_exact_local_decay_base_d5 :
    verifySpecies1V8Strict
      { subCanonicalPass with margins := { subCanonicalPass.margins with d5 := localDecayBase 5 } }
    = false := by decide

theorem test_fail_exact_local_decay_base_d6 :
    verifySpecies1V8Strict
      { subCanonicalPass with margins := { subCanonicalPass.margins with d6 := localDecayBase 6 } }
    = false := by decide

theorem test_fail_exact_local_decay_base_d7 :
    verifySpecies1V8Strict
      { subCanonicalPass with margins := { subCanonicalPass.margins with d7 := localDecayBase 7 } }
    = false := by decide

theorem test_fail_exact_threshold_d5 :
    verifySpecies1V8Strict
      { subCanonicalPass with margins := { subCanonicalPass.margins with d5 := requiredThreshold 5 } }
    = false := by decide

theorem test_fail_exact_threshold_d6 :
    verifySpecies1V8Strict
      { subCanonicalPass with margins := { subCanonicalPass.margins with d6 := requiredThreshold 6 } }
    = false := by decide

theorem test_fail_exact_threshold_d7 :
    verifySpecies1V8Strict
      { subCanonicalPass with margins := { subCanonicalPass.margins with d7 := requiredThreshold 7 } }
    = false := by decide

theorem test_fail_c5_control_d4_above_tol :
    verifySpecies1V8Strict
      { subCanonicalPass with c5Control := { subCanonicalPass.c5Control with d4 := Q.add strictMargin epsTiny } }
    = false := by decide

theorem test_fail_c5_control_d5_above_tol :
    verifySpecies1V8Strict
      { subCanonicalPass with c5Control := { subCanonicalPass.c5Control with d5 := ⟨2, 1000000000, by decide⟩ } }
    = false := by decide

theorem test_fail_c5_control_d6_above_tol :
    verifySpecies1V8Strict
      { subCanonicalPass with c5Control := { subCanonicalPass.c5Control with d6 := ⟨1, 100000000, by decide⟩ } }
    = false := by decide

theorem test_fail_c5_control_d7_above_tol :
    verifySpecies1V8Strict
      { subCanonicalPass with c5Control := { subCanonicalPass.c5Control with d7 := Q.add strictMargin epsTiny } }
    = false := by decide

theorem test_fail_mid_c5_control_under_strict_tol :
    verifySpecies1V8Strict subMidC5Control = false := by decide

theorem test_fail_not_certified_all_coords :
    verifySpecies1V8Strict { subCanonicalPass with isCertifiedAllCoords := false }
    = false := by decide

theorem test_fail_assumes_irrational_integer_size :
    verifySpecies1V8Strict { subCanonicalPass with assumesIrrationalIntegerSize := true }
    = false := by decide

theorem test_fail_wrong_direction_lower :
    verifySpecies1V8Strict { subCanonicalPass with direction := Direction.lowerIsBetter }
    = false := by decide

theorem test_fail_wrong_direction_unknown :
    verifySpecies1V8Strict { subCanonicalPass with direction := Direction.unknown }
    = false := by decide

theorem test_fail_intM_zero_d4 :
    verifySpecies1V8Strict { subCanonicalPass with intM := { subCanonicalPass.intM with d4 := 0 } }
    = false := by decide

theorem test_fail_intM_above_floor_d4 :
    verifySpecies1V8Strict { subCanonicalPass with intM := { subCanonicalPass.intM with d4 := 122 } }
    = false := by decide

theorem test_fail_intM_above_floor_d5 :
    verifySpecies1V8Strict { subCanonicalPass with intM := { subCanonicalPass.intM with d5 := 402 } }
    = false := by decide

theorem test_fail_intM_above_floor_d6 :
    verifySpecies1V8Strict { subCanonicalPass with intM := { subCanonicalPass.intM with d6 := 1334 } }
    = false := by decide

theorem test_fail_intM_above_floor_d7_and_separates_gateV8Only :
    let bad := { subCanonicalPass with intM := { subCanonicalPass.intM with d7 := 4425 } }
    verifySpecies1V8Strict bad = false ∧ verifyGateV8Only strictMargin bad = true := by decide

end Species1V8Verifier

/-! ## 6. Kernel Axiom Audit -/

#print axioms Species1V8Verifier.verifySpecies1V8_iff
#print axioms Species1V8Verifier.verifySpecies1V8Strict_iff
#print axioms Species1V8Verifier.verifySpecies1V8_monotone_tol
#print axioms Species1V8Verifier.no_int_in_vartheta_bracket
#print axioms Species1V8Verifier.cubicPDeriv_pos_of_ge_rhoLo
#print axioms Species1V8Verifier.vartheta_strict_mono_rat
#print axioms Species1V8Verifier.test_pass_canonical
#print axioms Species1V8Verifier.test_pass_advisory_d4_zero_and_boundary_c5
#print axioms Species1V8Verifier.test_pass_tight_margin_max_intM
#print axioms Species1V8Verifier.test_fail_exact_threshold_d5
#print axioms Species1V8Verifier.test_fail_exact_threshold_d6
#print axioms Species1V8Verifier.test_fail_exact_threshold_d7
#print axioms Species1V8Verifier.test_fail_c5_control_d4_above_tol
#print axioms Species1V8Verifier.test_fail_intM_above_floor_d7_and_separates_gateV8Only

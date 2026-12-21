/-!
# Bucket 36 — Exact Algebraic Polar-Paired Reciprocal Law (Pure `Init`-only Lean 4.32.2)

Formalizes the polar-paired reciprocal identity from Obstruction Bucket 36
(`p2_w19` Family 5 / `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §8):

  For any graph `G` on `n` vertices and any functional `f` satisfying exact
  complement pairing `f(G) * f(Ḡ) = n` and `f(G⊠2) * f(G⊠2̄) = n^2` (and more
  generally `f(G⊠k) * f(G⊠k̄) = n^k`), over any commutative field `F`:

    (f(G⊠k) / f(G)^k) * (f(G⊠k̄) / f(Ḡ)^k) = 1.

  Over any linearly ordered commutative field `F` (e.g. `ℚ`, `ℝ`):
    * `f(G⊠k̄) < f(Ḡ)^k  ↔  f(G⊠k) > f(G)^k`,
    * `f(G⊠k̄) ≤ f(Ḡ)^k  ↔  f(G⊠k) ≥ f(G)^k`,
    * `f(G⊠k̄) = f(Ḡ)^k  ↔  f(G⊠k) = f(G)^k`,
    * Either both ratios equal `1`, or one strictly exceeds `1`.

  **Exact graph-theoretic distinction (`G⊠2̄` vs `Ḡ⊠2`):**
  For the strong product `⊠`, the complement `(G ⊠ H).compl` equals the
  *disjunctive (OR) product* `G.compl * H.compl`, NOT the strong product
  `G.compl ⊠ H.compl`. We prove unconditionally for all graphs `G, H` that
  `id : (G ⊠ H).compl → G.compl ⊠ H.compl` is a Shannon co-homomorphism
  (`E(Ḡ ⊠ H̄) ⊆ E((G ⊠ H)̄)`), and exhibit explicit witnesses on both `C_7`
  and `C_5` showing `(G⊠2).compl ≠ G.compl⊠2` (vertex-0 degrees on `C_7`:
  `deg(C_7⊠2) = 8`, `deg((C_7⊠2).compl) = 40`, `deg(C_7.compl⊠2) = 24`).
  Consequently, for any polar-paired co-homomorphism-monotone functional `f`:

    (f(G⊠2) / f(G)^2) * (f(Ḡ⊠2) / f(Ḡ)^2) ≥ 1,

  so strict submultiplicativity on `Ḡ⊠2` (`f(Ḡ⊠2) < f(Ḡ)^2`) *a fortiori*
  forces a strong-product submultiplicativity violation `f(G⊠2) > f(G)^2`.

  This module is 100% standalone, pure `Init`-only Lean 4.32.2 with:
  - zero `sorry`, zero `admit`, zero `native_decide`, zero custom axioms.
-/

namespace Bucket36PolarRecip

/-! ## Section 1: Minimal Commutative Ring / Field / Ordered Field Classes -/

class CommRing (F : Type u) extends Add F, Mul F, Neg F, Zero F, One F where
  add_assoc     : ∀ a b c : F, (a + b) + c = a + (b + c)
  add_comm      : ∀ a b : F, a + b = b + a
  zero_add      : ∀ a : F, 0 + a = a
  neg_add_cancel : ∀ a : F, (-a) + a = 0
  mul_assoc     : ∀ a b c : F, (a * b) * c = a * (b * c)
  mul_comm      : ∀ a b : F, a * b = b * a
  one_mul       : ∀ a : F, 1 * a = a
  left_distrib  : ∀ a b c : F, a * (b + c) = a * b + a * c

class CommField (F : Type u) extends CommRing F, Inv F, Div F where
  div_eq_mul_inv : ∀ a b : F, a / b = a * b⁻¹
  mul_inv_cancel : ∀ a : F, a ≠ 0 → a * a⁻¹ = 1
  one_ne_zero    : (1 : F) ≠ 0

class OrderedCommField (F : Type u) extends CommField F, LT F, LE F where
  le_iff_lt_or_eq : ∀ a b : F, a ≤ b ↔ a < b ∨ a = b
  lt_irrefl       : ∀ a : F, ¬ (a < a)
  lt_trans        : ∀ a b c : F, a < b → b < c → a < c
  lt_trichotomy   : ∀ a b : F, a < b ∨ a = b ∨ b < a
  add_lt_add_left : ∀ a b c : F, a < b → c + a < c + b
  mul_pos         : ∀ a b : F, 0 < a → 0 < b → 0 < a * b
  zero_lt_one     : (0 : F) < 1

section FieldBasics

variable {F : Type u}

def npow [One F] [Mul F] (a : F) : Nat → F
  | 0     => 1
  | k + 1 => npow a k * a

@[simp] theorem npow_zero [One F] [Mul F] (a : F) : npow a 0 = 1 := rfl
@[simp] theorem npow_succ [One F] [Mul F] (a : F) (k : Nat) :
    npow a (k + 1) = npow a k * a := rfl

theorem mul_one' [CommRing F] (a : F) : a * 1 = a := by
  rw [CommRing.mul_comm, CommRing.one_mul]

theorem add_zero' [CommRing F] (a : F) : a + 0 = a := by
  rw [CommRing.add_comm, CommRing.zero_add]

theorem add_neg_cancel' [CommRing F] (a : F) : a + (-a) = 0 := by
  rw [CommRing.add_comm, CommRing.neg_add_cancel]

theorem mul_zero' [CommRing F] (a : F) : a * 0 = 0 := by
  have h1 : a * 0 + a * 0 = a * 0 := by
    rw [← CommRing.left_distrib, CommRing.zero_add]
  have h2 : (-(a * 0)) + (a * 0 + a * 0) = (-(a * 0)) + a * 0 := congrArg (fun x => (-(a * 0)) + x) h1
  rw [← CommRing.add_assoc, CommRing.neg_add_cancel, CommRing.zero_add] at h2
  exact h2

theorem zero_mul' [CommRing F] (a : F) : 0 * a = 0 := by
  rw [CommRing.mul_comm, mul_zero']

theorem right_distrib' [CommRing F] (a b c : F) : (a + b) * c = a * c + b * c := by
  rw [CommRing.mul_comm, CommRing.left_distrib, CommRing.mul_comm c a, CommRing.mul_comm c b]

theorem mul_neg' [CommRing F] (a b : F) : a * (-b) = -(a * b) := by
  have h : a * b + a * (-b) = 0 := by
    rw [← CommRing.left_distrib, add_neg_cancel', mul_zero']
  have h2 : (-(a * b)) + (a * b + a * (-b)) = (-(a * b)) + 0 := congrArg (fun x => (-(a * b)) + x) h
  rw [← CommRing.add_assoc, CommRing.neg_add_cancel, CommRing.zero_add, add_zero'] at h2
  exact h2

theorem npow_one [CommRing F] (a : F) : npow a 1 = a := by
  simp [npow, CommRing.one_mul]

theorem npow_two [CommRing F] (a : F) : npow a 2 = a * a := by
  simp [npow, CommRing.one_mul]

/-- Exact cleared-denominator polar-paired law (valid in every commutative ring). -/
theorem npow_mul_npow [CommRing F] (a b : F) : ∀ k : Nat,
    npow a k * npow b k = npow (a * b) k
  | 0     => by simp [npow, CommRing.one_mul]
  | k + 1 => by
    simp only [npow]
    calc
      (npow a k * a) * (npow b k * b)
          = npow a k * (a * (npow b k * b)) := by rw [CommRing.mul_assoc]
      _   = npow a k * ((npow b k * b) * a) := by rw [CommRing.mul_comm a (npow b k * b)]
      _   = npow a k * (npow b k * (b * a)) := by rw [CommRing.mul_assoc]
      _   = (npow a k * npow b k) * (a * b) := by
              rw [← CommRing.mul_assoc, CommRing.mul_comm b a]
      _   = npow (a * b) k * (a * b) := by rw [npow_mul_npow a b k]

theorem inv_mul_cancel' [CommField F] (a : F) (ha : a ≠ 0) : a⁻¹ * a = 1 := by
  rw [CommRing.mul_comm, CommField.mul_inv_cancel a ha]

theorem mul_ne_zero' [CommField F] {a b : F} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro hab
  have h : a⁻¹ * ((a * b) * b⁻¹) = a⁻¹ * (0 * b⁻¹) :=
    congrArg (fun x => a⁻¹ * (x * b⁻¹)) hab
  rw [CommRing.mul_assoc a b b⁻¹, CommField.mul_inv_cancel b hb, mul_one',
      inv_mul_cancel' a ha, zero_mul', mul_zero'] at h
  exact CommField.one_ne_zero h

theorem npow_ne_zero [CommField F] {a : F} (ha : a ≠ 0) : ∀ k : Nat, npow a k ≠ 0
  | 0     => by simpa [npow] using CommField.one_ne_zero
  | k + 1 => mul_ne_zero' (npow_ne_zero ha k) ha

theorem inv_unique [CommField F] {a b : F} (ha : a ≠ 0) (h : a * b = 1) : b = a⁻¹ := by
  calc
    b = 1 * b       := (CommRing.one_mul b).symm
    _ = (a⁻¹ * a) * b := by rw [inv_mul_cancel' a ha]
    _ = a⁻¹ * (a * b) := CommRing.mul_assoc a⁻¹ a b
    _ = a⁻¹ * 1     := by rw [h]
    _ = a⁻¹         := mul_one' a⁻¹

theorem mul_inv_eq [CommField F] {a b : F} (ha : a ≠ 0) (hb : b ≠ 0) :
    (a * b)⁻¹ = a⁻¹ * b⁻¹ := by
  symm
  apply inv_unique (mul_ne_zero' ha hb)
  calc
    (a * b) * (a⁻¹ * b⁻¹)
        = a * (b * (a⁻¹ * b⁻¹)) := CommRing.mul_assoc a b (a⁻¹ * b⁻¹)
    _   = a * ((a⁻¹ * b⁻¹) * b) := by rw [CommRing.mul_comm b (a⁻¹ * b⁻¹)]
    _   = a * (a⁻¹ * (b⁻¹ * b)) := by rw [CommRing.mul_assoc a⁻¹ b⁻¹ b]
    _   = a * (a⁻¹ * 1)         := by rw [inv_mul_cancel' b hb]
    _   = a * a⁻¹               := by rw [mul_one' a⁻¹]
    _   = 1                     := CommField.mul_inv_cancel a ha

theorem div_self' [CommField F] {a : F} (ha : a ≠ 0) : a / a = 1 := by
  rw [CommField.div_eq_mul_inv, CommField.mul_inv_cancel a ha]

theorem div_mul_div' [CommField F] (a b c d : F) (hb : b ≠ 0) (hd : d ≠ 0) :
    (a / b) * (c / d) = (a * c) / (b * d) := by
  simp only [CommField.div_eq_mul_inv]
  rw [mul_inv_eq hb hd]
  calc
    (a * b⁻¹) * (c * d⁻¹)
        = a * (b⁻¹ * (c * d⁻¹)) := CommRing.mul_assoc a b⁻¹ (c * d⁻¹)
    _   = a * ((c * d⁻¹) * b⁻¹) := by rw [CommRing.mul_comm b⁻¹ (c * d⁻¹)]
    _   = a * (c * (d⁻¹ * b⁻¹)) := by rw [CommRing.mul_assoc c d⁻¹ b⁻¹]
    _   = (a * c) * (b⁻¹ * d⁻¹) := by
            rw [← CommRing.mul_assoc, CommRing.mul_comm d⁻¹ b⁻¹]

theorem eq_inv_of_mul_eq_one [CommField F] {x y : F} (h : x * y = 1) :
    x = y⁻¹ := by
  have hy : y ≠ 0 := by
    intro hy0
    rw [hy0, mul_zero'] at h
    exact CommField.one_ne_zero h.symm
  exact inv_unique hy (by rw [CommRing.mul_comm]; exact h)

theorem ne_zero_of_pos [OrderedCommField F] {a : F} (ha : 0 < a) : a ≠ 0 := by
  intro h
  rw [h] at ha
  exact OrderedCommField.lt_irrefl 0 ha

theorem inv_pos [OrderedCommField F] {a : F} (ha : 0 < a) : 0 < a⁻¹ := by
  have ha0 : a ≠ 0 := ne_zero_of_pos ha
  cases OrderedCommField.lt_trichotomy 0 a⁻¹ with
  | inl hpos => exact hpos
  | inr hrest =>
    cases hrest with
    | inl hzero =>
      have h1 : a * a⁻¹ = 0 := by rw [← hzero, mul_zero']
      rw [CommField.mul_inv_cancel a ha0] at h1
      exact absurd h1 CommField.one_ne_zero
    | inr hneg =>
      have hpos_neg : 0 < -a⁻¹ := by
        have h := OrderedCommField.add_lt_add_left a⁻¹ 0 (-a⁻¹) hneg
        rw [CommRing.neg_add_cancel, add_zero'] at h
        exact h
      have hprod : 0 < a * (-a⁻¹) := OrderedCommField.mul_pos a (-a⁻¹) ha hpos_neg
      rw [mul_neg', CommField.mul_inv_cancel a ha0] at hprod
      have hadd := OrderedCommField.add_lt_add_left 0 (-1) 1 hprod
      rw [add_zero', add_neg_cancel'] at hadd
      exact absurd (OrderedCommField.lt_trans 0 1 0 OrderedCommField.zero_lt_one hadd)
        (OrderedCommField.lt_irrefl 0)

theorem div_pos' [OrderedCommField F] {a b : F} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  rw [CommField.div_eq_mul_inv]
  exact OrderedCommField.mul_pos a b⁻¹ ha (inv_pos hb)

theorem npow_pos [OrderedCommField F] {a : F} (ha : 0 < a) : ∀ k : Nat, 0 < npow a k
  | 0     => OrderedCommField.zero_lt_one
  | k + 1 => OrderedCommField.mul_pos (npow a k) a (npow_pos ha k) ha

theorem lt_iff_div_lt_one [OrderedCommField F] {a b : F} (hb : 0 < b) :
    a < b ↔ a / b < 1 := by
  constructor
  · intro hab
    have hmul : 0 < (b + (-a)) * b⁻¹ := by
      have hpos : 0 < b + (-a) := by
        have h := OrderedCommField.add_lt_add_left a b (-a) hab
        rw [CommRing.neg_add_cancel, CommRing.add_comm (-a) b] at h
        exact h
      exact OrderedCommField.mul_pos (b + (-a)) b⁻¹ hpos (inv_pos hb)
    rw [right_distrib', CommField.mul_inv_cancel b (ne_zero_of_pos hb),
        CommRing.mul_comm (-a) b⁻¹, mul_neg', CommRing.mul_comm b⁻¹ a,
        ← CommField.div_eq_mul_inv] at hmul
    have h := OrderedCommField.add_lt_add_left 0 (1 + -(a / b)) (a / b) hmul
    rw [add_zero', CommRing.add_comm 1 (-(a / b)), ← CommRing.add_assoc,
        add_neg_cancel', CommRing.zero_add] at h
    exact h
  · intro hdiv
    have hmul : 0 < (1 + -(a / b)) * b := by
      have hpos : 0 < 1 + -(a / b) := by
        have h := OrderedCommField.add_lt_add_left (a / b) 1 (-(a / b)) hdiv
        rw [CommRing.neg_add_cancel, CommRing.add_comm (-(a / b)) 1] at h
        exact h
      exact OrderedCommField.mul_pos (1 + -(a / b)) b hpos hb
    rw [right_distrib', CommRing.one_mul, CommRing.mul_comm (-(a / b)) b, mul_neg',
        CommField.div_eq_mul_inv, CommRing.mul_comm b (a * b⁻¹),
        CommRing.mul_assoc a b⁻¹ b, inv_mul_cancel' b (ne_zero_of_pos hb), mul_one'] at hmul
    have h := OrderedCommField.add_lt_add_left 0 (b + (-a)) a hmul
    rw [add_zero', CommRing.add_comm b (-a), ← CommRing.add_assoc,
        add_neg_cancel', CommRing.zero_add] at h
    exact h

theorem mul_lt_mul_left_pos [OrderedCommField F] {a b c : F} (hc : 0 < c) (hab : a < b) :
    c * a < c * b := by
  have hpos : 0 < b + (-a) := by
    have h := OrderedCommField.add_lt_add_left a b (-a) hab
    rw [CommRing.neg_add_cancel, CommRing.add_comm (-a) b] at h
    exact h
  have hmul : 0 < c * (b + (-a)) := OrderedCommField.mul_pos c (b + (-a)) hc hpos
  rw [CommRing.left_distrib, mul_neg'] at hmul
  have h := OrderedCommField.add_lt_add_left 0 (c * b + -(c * a)) (c * a) hmul
  rw [add_zero', CommRing.add_comm (c * b) (-(c * a)), ← CommRing.add_assoc,
      add_neg_cancel', CommRing.zero_add] at h
  exact h

theorem mul_le_mul_left_pos [OrderedCommField F] {a b c : F} (hc : 0 < c) (hab : a ≤ b) :
    c * a ≤ c * b := by
  rw [OrderedCommField.le_iff_lt_or_eq] at hab ⊢
  cases hab with
  | inl hlt => exact Or.inl (mul_lt_mul_left_pos hc hlt)
  | inr heq => exact Or.inr (congrArg (fun x => c * x) heq)

theorem prod_eq_one_lt_iff_gt [OrderedCommField F] {x y : F}
    (hx : 0 < x) (hy : 0 < y) (hxy : x * y = 1) :
    y < 1 ↔ 1 < x := by
  constructor
  · intro hy1
    have h := mul_lt_mul_left_pos hx hy1
    rw [hxy, mul_one'] at h
    exact h
  · intro h1x
    have h := mul_lt_mul_left_pos hy h1x
    rw [mul_one', CommRing.mul_comm y x, hxy] at h
    exact h

theorem prod_eq_one_le_iff_ge [OrderedCommField F] {x y : F}
    (hx : 0 < x) (hy : 0 < y) (hxy : x * y = 1) :
    y ≤ 1 ↔ 1 ≤ x := by
  constructor
  · intro hy1
    have h := mul_le_mul_left_pos hx hy1
    rw [hxy, mul_one'] at h
    exact h
  · intro h1x
    have h := mul_le_mul_left_pos hy h1x
    rw [mul_one', CommRing.mul_comm y x, hxy] at h
    exact h

theorem prod_eq_one_eq_iff_eq [OrderedCommField F] {x y : F}
    (hxy : x * y = 1) :
    y = 1 ↔ x = 1 := by
  constructor
  · intro hy1
    rw [hy1, mul_one'] at hxy
    exact hxy
  · intro hx1
    rw [hx1, CommRing.one_mul] at hxy
    exact hxy

theorem le_antisymm' [OrderedCommField F] {a b : F} (hab : a ≤ b) (hba : b ≤ a) : a = b := by
  rw [OrderedCommField.le_iff_lt_or_eq] at hab hba
  cases hab with
  | inr h => exact h
  | inl hlt1 =>
    cases hba with
    | inr h => exact h.symm
    | inl hlt2 => exact absurd (OrderedCommField.lt_trans a b a hlt1 hlt2) (OrderedCommField.lt_irrefl a)

end FieldBasics

/-! ## Section 2: Headline Theorems — Exact Polar-Paired Reciprocal Law -/

section PolarReciprocal

variable {F : Type u}

/-- **Cleared-denominator polar-paired law (every `CommRing`).**
If `a * b = n` and `a_k * b_k = n^k`, then `a_k * b_k = a^k * b^k`. -/
theorem polar_paired_cleared_k [CommRing F] {n a b a_k b_k : F} {k : Nat}
    (h1 : a * b = n) (hk : a_k * b_k = npow n k) :
    a_k * b_k = npow a k * npow b k := by
  rw [hk, ← h1, npow_mul_npow]

/-- **General polar-paired reciprocal law (every `CommField`, all powers `k : Nat`).**
If `f(G) * f(Ḡ) = n` and `f(G⊠k) * f(G⊠k̄) = n^k` with `f(G), f(Ḡ) ≠ 0`, then:
  `(f(G⊠k) / f(G)^k) * (f(G⊠k̄) / f(Ḡ)^k) = 1`. -/
theorem polar_paired_ratio_prod_eq_one_k [CommField F] {n a b a_k b_k : F} {k : Nat}
    (ha : a ≠ 0) (hb : b ≠ 0)
    (h1 : a * b = n) (hk : a_k * b_k = npow n k) :
    (a_k / npow a k) * (b_k / npow b k) = 1 := by
  have hak : npow a k ≠ 0 := npow_ne_zero ha k
  have hbk : npow b k ≠ 0 := npow_ne_zero hb k
  rw [div_mul_div' a_k (npow a k) b_k (npow b k) hak hbk]
  rw [polar_paired_cleared_k h1 hk]
  exact div_self' (mul_ne_zero' hak hbk)

/-- **Square specialization (`k = 2`):**
`(f(G⊠2) / f(G)^2) * (f(G⊠2̄) / f(Ḡ)^2) = 1`. -/
theorem polar_paired_reciprocal_sq [CommField F] {n fG fGbar fG2 fG2bar : F}
    (hfG : fG ≠ 0) (hfGbar : fGbar ≠ 0)
    (h1 : fG * fGbar = n) (h2 : fG2 * fG2bar = n * n) :
    (fG2 / (fG * fG)) * (fG2bar / (fGbar * fGbar)) = 1 := by
  have h := polar_paired_ratio_prod_eq_one_k (k := 2) (a_k := fG2) (b_k := fG2bar)
    hfG hfGbar h1 (by rw [npow_two]; exact h2)
  rw [npow_two, npow_two] at h
  exact h

/-- **Exact `C_7` statement (`n = 7 = 1+1+1+1+1+1+1`):**
Whenever `f(C_7) * f(C̄_7) = 7` and `f(C_7⊠2) * f(C_7⊠2̄) = 49`,
  `(f(C_7⊠2) / f(C_7)^2) * (f(C_7⊠2̄) / f(C̄_7)^2) = 1`. -/
def natCast [CommRing F] : Nat → F
  | 0     => 0
  | n + 1 => natCast n + 1

theorem polar_paired_c7_sq [CommField F] {fC7 fCbar7 fC7sq fC7sqBar : F}
    (hC7 : fC7 ≠ 0) (hCbar7 : fCbar7 ≠ 0)
    (h1 : fC7 * fCbar7 = natCast 7)
    (h2 : fC7sq * fC7sqBar = natCast 7 * natCast 7) :
    (fC7sq / (fC7 * fC7)) * (fC7sqBar / (fCbar7 * fCbar7)) = 1 :=
  polar_paired_reciprocal_sq hC7 hCbar7 h1 h2

/-- **Reciprocal rewrite:** the `G⊠2` ratio is the exact multiplicative inverse of the `G⊠2̄` ratio. -/
theorem polar_paired_ratio_eq_inv [CommField F] {n fG fGbar fG2 fG2bar : F}
    (hfG : fG ≠ 0) (hfGbar : fGbar ≠ 0)
    (h1 : fG * fGbar = n) (h2 : fG2 * fG2bar = n * n) :
    fG2 / (fG * fG) = (fG2bar / (fGbar * fGbar))⁻¹ :=
  eq_inv_of_mul_eq_one (polar_paired_reciprocal_sq hfG hfGbar h1 h2)

/-- **Mixed strong-product polar-paired reciprocal law (`G ⊠ H`, e.g. `C_5 ⊠ C_7`):**
If `f(G) * f(Ḡ) = nG`, `f(H) * f(H̄) = nH`, and `f(G⊠H) * f(G⊠H̄) = nG * nH`, then
  `(f(G⊠H) / (f(G) * f(H))) * (f(G⊠H̄) / (f(Ḡ) * f(H̄))) = 1`. -/
theorem polar_paired_mixed_prod [CommField F]
    {nG nH fG fGbar fH fHbar fGH fGHbar : F}
    (hfG : fG ≠ 0) (hfGbar : fGbar ≠ 0) (hfH : fH ≠ 0) (hfHbar : fHbar ≠ 0)
    (hG : fG * fGbar = nG) (hH : fH * fHbar = nH)
    (hGH : fGH * fGHbar = nG * nH) :
    (fGH / (fG * fH)) * (fGHbar / (fGbar * fHbar)) = 1 := by
  have hd1 : fG * fH ≠ 0 := mul_ne_zero' hfG hfH
  have hd2 : fGbar * fHbar ≠ 0 := mul_ne_zero' hfGbar hfHbar
  rw [div_mul_div' fGH (fG * fH) fGHbar (fGbar * fHbar) hd1 hd2, hGH, ← hG, ← hH]
  have hden : (fG * fH) * (fGbar * fHbar) = (fG * fGbar) * (fH * fHbar) := by
    calc
      (fG * fH) * (fGbar * fHbar)
          = fG * (fH * (fGbar * fHbar)) := CommRing.mul_assoc _ _ _
      _   = fG * ((fGbar * fHbar) * fH) := by rw [CommRing.mul_comm fH _]
      _   = fG * (fGbar * (fHbar * fH)) := by rw [CommRing.mul_assoc _ _ _]
      _   = (fG * fGbar) * (fH * fHbar) := by
              rw [← CommRing.mul_assoc, CommRing.mul_comm fHbar fH]
  rw [hden]
  exact div_self' (mul_ne_zero' (mul_ne_zero' hfG hfGbar) (mul_ne_zero' hfH hfHbar))

/-- **Canonical polar-paired construction (as in `p2_w19` Family 5 `polar_kl_c`):**
Setting `f(G) = g`, `f(Ḡ) = n / g`, `f(G⊠2) = g2`, `f(G⊠2̄) = n^2 / g2`
automatically satisfies the exact polar-paired reciprocal law. -/
theorem polar_paired_from_base [CommField F] {n g g2 : F}
    (hn : n ≠ 0) (hg : g ≠ 0) (hg2 : g2 ≠ 0) :
    let fG     := g
    let fGbar  := n / g
    let fG2    := g2
    let fG2bar := (n * n) / g2
    fG * fGbar = n ∧
    fG2 * fG2bar = n * n ∧
    (fG2 / (fG * fG)) * (fG2bar / (fGbar * fGbar)) = 1 := by
  have h1 : g * (n / g) = n := by
    rw [CommField.div_eq_mul_inv, CommRing.mul_comm n g⁻¹, ← CommRing.mul_assoc,
        CommField.mul_inv_cancel g hg, CommRing.one_mul]
  have h2 : g2 * ((n * n) / g2) = n * n := by
    rw [CommField.div_eq_mul_inv, CommRing.mul_comm (n * n) g2⁻¹, ← CommRing.mul_assoc,
        CommField.mul_inv_cancel g2 hg2, CommRing.one_mul]
  have hgbar_ne : n / g ≠ 0 := by
    rw [CommField.div_eq_mul_inv]
    exact mul_ne_zero' hn (by
      intro hinv
      have h := congrArg (fun x => g * x) hinv
      rw [CommField.mul_inv_cancel g hg, mul_zero'] at h
      exact CommField.one_ne_zero h)
  exact ⟨h1, h2, polar_paired_reciprocal_sq hg hgbar_ne h1 h2⟩

/-! ### Ordered-Field Consequence: Dichotomy & Forced Submultiplicativity Violation -/

/-- **Strict dichotomy at any power `k`:**
For any positive polar-paired functional, strict submultiplicativity on `G⊠k̄`
is *equivalent* to a submultiplicativity violation on `G⊠k`. -/
theorem strict_submult_iff_violation_k [OrderedCommField F] {n a b a_k b_k : F} {k : Nat}
    (ha : 0 < a) (hb : 0 < b) (hak : 0 < a_k) (hbk : 0 < b_k)
    (h1 : a * b = n) (hk : a_k * b_k = npow n k) :
    b_k < npow b k ↔ npow a k < a_k := by
  have hpa : 0 < npow a k := npow_pos ha k
  have hpb : 0 < npow b k := npow_pos hb k
  have hprod : (a_k / npow a k) * (b_k / npow b k) = 1 :=
    polar_paired_ratio_prod_eq_one_k (ne_zero_of_pos ha) (ne_zero_of_pos hb) h1 hk
  have hr1 : 0 < a_k / npow a k := div_pos' hak hpa
  have hr2 : 0 < b_k / npow b k := div_pos' hbk hpb
  rw [lt_iff_div_lt_one hpb, prod_eq_one_lt_iff_gt hr1 hr2 hprod]
  constructor
  · intro h
    have hm := mul_lt_mul_left_pos hpa h
    rw [mul_one', CommField.div_eq_mul_inv, CommRing.mul_comm a_k (npow a k)⁻¹,
        ← CommRing.mul_assoc, CommField.mul_inv_cancel _ (ne_zero_of_pos hpa),
        CommRing.one_mul] at hm
    exact hm
  · intro h
    have hm := mul_lt_mul_left_pos (inv_pos hpa) h
    rw [inv_mul_cancel' _ (ne_zero_of_pos hpa), CommRing.mul_comm (npow a k)⁻¹ a_k,
        ← CommField.div_eq_mul_inv] at hm
    exact hm

/-- **Non-strict equivalence at any power `k`:** `b_k ≤ b^k ↔ a^k ≤ a_k`. -/
theorem submult_iff_supermult_k [OrderedCommField F] {n a b a_k b_k : F} {k : Nat}
    (ha : 0 < a) (hb : 0 < b) (hak : 0 < a_k) (hbk : 0 < b_k)
    (h1 : a * b = n) (hk : a_k * b_k = npow n k) :
    b_k ≤ npow b k ↔ npow a k ≤ a_k := by
  have hpa : 0 < npow a k := npow_pos ha k
  have hpb : 0 < npow b k := npow_pos hb k
  rw [OrderedCommField.le_iff_lt_or_eq, OrderedCommField.le_iff_lt_or_eq]
  rw [strict_submult_iff_violation_k ha hb hak hbk h1 hk]
  constructor
  · intro h
    cases h with
    | inl hlt => exact Or.inl hlt
    | inr heq =>
      right
      have hprod := polar_paired_ratio_prod_eq_one_k (ne_zero_of_pos ha) (ne_zero_of_pos hb) h1 hk
      rw [heq, div_self' (ne_zero_of_pos hpb), mul_one'] at hprod
      have hm := congrArg (fun x => npow a k * x) hprod
      rw [mul_one', CommField.div_eq_mul_inv, CommRing.mul_comm a_k (npow a k)⁻¹,
          ← CommRing.mul_assoc, CommField.mul_inv_cancel _ (ne_zero_of_pos hpa),
          CommRing.one_mul] at hm
      exact hm.symm
  · intro h
    cases h with
    | inl hlt => exact Or.inl hlt
    | inr heq =>
      right
      have hprod := polar_paired_ratio_prod_eq_one_k (ne_zero_of_pos ha) (ne_zero_of_pos hb) h1 hk
      rw [← heq, div_self' (ne_zero_of_pos hpa), CommRing.one_mul] at hprod
      have hm := congrArg (fun x => npow b k * x) hprod
      rw [mul_one', CommField.div_eq_mul_inv, CommRing.mul_comm b_k (npow b k)⁻¹,
          ← CommRing.mul_assoc, CommField.mul_inv_cancel _ (ne_zero_of_pos hpb),
          CommRing.one_mul] at hm
      exact hm

/-- **Simultaneous submultiplicativity forces exact multiplicativity on both `G⊠k` and `G⊠k̄`.** -/
theorem dual_submult_forces_multiplicative [OrderedCommField F] {n a b a_k b_k : F} {k : Nat}
    (ha : 0 < a) (hb : 0 < b) (hak : 0 < a_k) (hbk : 0 < b_k)
    (h1 : a * b = n) (hk : a_k * b_k = npow n k)
    (hsubA : a_k ≤ npow a k) (hsubB : b_k ≤ npow b k) :
    a_k = npow a k ∧ b_k = npow b k := by
  have hgeA : npow a k ≤ a_k := (submult_iff_supermult_k ha hb hak hbk h1 hk).mp hsubB
  have heqA : a_k = npow a k := le_antisymm' hsubA hgeA
  have hprod := polar_paired_ratio_prod_eq_one_k (ne_zero_of_pos ha) (ne_zero_of_pos hb) h1 hk
  rw [heqA, div_self' (ne_zero_of_pos (npow_pos ha k)), CommRing.one_mul] at hprod
  have hpb : 0 < npow b k := npow_pos hb k
  have hm := congrArg (fun x => npow b k * x) hprod
  rw [mul_one', CommField.div_eq_mul_inv, CommRing.mul_comm b_k (npow b k)⁻¹,
      ← CommRing.mul_assoc, CommField.mul_inv_cancel _ (ne_zero_of_pos hpb),
      CommRing.one_mul] at hm
  exact ⟨heqA, hm⟩

/-- **Exact Bridge from `G⊠2̄` to the Strong Product `Ḡ⊠2`:**
For any co-homomorphism-monotone polar-paired functional, since
`id : (G⊠2).compl → G.compl⊠2` is a co-homomorphism, we have `f(G⊠2̄) ≤ f(Ḡ⊠2)`.
Therefore:
1. `(f(G⊠2) / f(G)^2) * (f(Ḡ⊠2) / f(Ḡ)^2) ≥ 1`, and
2. Strict submultiplicativity `f(Ḡ⊠2) < f(Ḡ)^2` forces `f(G⊠2) > f(G)^2`. -/
theorem strong_compl_ratio_ge_one [OrderedCommField F]
    {n fG fGbar fG2 fG2bar fGbar2 : F}
    (hfG : 0 < fG) (hfGbar : 0 < fGbar) (hfG2 : 0 < fG2)
    (h1 : fG * fGbar = n) (h2 : fG2 * fG2bar = n * n)
    (hmono : fG2bar ≤ fGbar2) :
    1 ≤ (fG2 / (fG * fG)) * (fGbar2 / (fGbar * fGbar)) := by
  have heq : (fG2 / (fG * fG)) * (fG2bar / (fGbar * fGbar)) = 1 :=
    polar_paired_reciprocal_sq (ne_zero_of_pos hfG) (ne_zero_of_pos hfGbar) h1 h2
  have hfac : 0 < (fG2 / (fG * fG)) * (fGbar * fGbar)⁻¹ :=
    OrderedCommField.mul_pos _ _
      (div_pos' hfG2 (OrderedCommField.mul_pos fG fG hfG hfG))
      (inv_pos (OrderedCommField.mul_pos fGbar fGbar hfGbar hfGbar))
  have hle := mul_le_mul_left_pos hfac hmono
  have hrew : ∀ x : F,
      ((fG2 / (fG * fG)) * (fGbar * fGbar)⁻¹) * x =
      (fG2 / (fG * fG)) * (x / (fGbar * fGbar)) := by
    intro x
    rw [CommRing.mul_assoc, CommRing.mul_comm (fGbar * fGbar)⁻¹ x, ← CommField.div_eq_mul_inv]
  rw [hrew fG2bar, hrew fGbar2, heq] at hle
  exact hle

theorem strong_compl_strict_submult_forces_violation [OrderedCommField F]
    {n fG fGbar fG2 fG2bar fGbar2 : F}
    (hfG : 0 < fG) (hfGbar : 0 < fGbar) (hfG2 : 0 < fG2) (hfG2bar : 0 < fG2bar)
    (h1 : fG * fGbar = n) (h2 : fG2 * fG2bar = n * n)
    (hmono : fG2bar ≤ fGbar2)
    (hstrict : fGbar2 < fGbar * fGbar) :
    fG * fG < fG2 := by
  have hlt : fG2bar < fGbar * fGbar := by
    rw [OrderedCommField.le_iff_lt_or_eq] at hmono
    cases hmono with
    | inl h => exact OrderedCommField.lt_trans fG2bar fGbar2 (fGbar * fGbar) h hstrict
    | inr h => rw [h]; exact hstrict
  have h := (strict_submult_iff_violation_k (k := 2) hfG hfGbar hfG2 hfG2bar h1
    (by rw [npow_two]; exact h2)).mp (by rw [npow_two]; exact hlt)
  rw [npow_two] at h
  exact h

/-- **Complement Squeeze Law (`f(G) < t ↔ n/t < f(Ḡ)`):**
Connects `f(C_7) < ϑ(C_7)` directly to `f(C̄_7) > 7 / ϑ(C_7) = ϑ(C̄_7)`. -/
theorem complement_squeeze [OrderedCommField F] {n fG fGbar t : F}
    (hfGbar : 0 < fGbar) (ht : 0 < t)
    (h1 : fG * fGbar = n) :
    fG < t ↔ n / t < fGbar := by
  constructor
  · intro hlt
    have hm := mul_lt_mul_left_pos hfGbar hlt
    rw [CommRing.mul_comm fGbar fG, h1] at hm
    have hm2 := mul_lt_mul_left_pos (inv_pos ht) hm
    rw [CommRing.mul_comm t⁻¹ n, ← CommField.div_eq_mul_inv,
        ← CommRing.mul_assoc, CommRing.mul_comm t⁻¹ fGbar,
        CommRing.mul_assoc, inv_mul_cancel' t (ne_zero_of_pos ht), mul_one'] at hm2
    exact hm2
  · intro hgt
    have hm := mul_lt_mul_left_pos ht hgt
    rw [CommField.div_eq_mul_inv, CommRing.mul_comm n t⁻¹, ← CommRing.mul_assoc,
        CommField.mul_inv_cancel t (ne_zero_of_pos ht), CommRing.one_mul, ← h1] at hm
    have hm2 := mul_lt_mul_left_pos (inv_pos hfGbar) hm
    rw [CommRing.mul_comm fGbar⁻¹ (fG * fGbar), CommRing.mul_assoc,
        CommField.mul_inv_cancel fGbar (ne_zero_of_pos hfGbar), mul_one',
        ← CommRing.mul_assoc, CommRing.mul_comm fGbar⁻¹ t,
        CommRing.mul_assoc, inv_mul_cancel' fGbar (ne_zero_of_pos hfGbar), mul_one'] at hm2
    exact hm2

/-- **Dichotomy corollary:** For any positive polar-paired functional at power `k`,
either both ratios equal `1` or at least one strictly exceeds `1`. -/
theorem polar_paired_dichotomy_k [OrderedCommField F] {n a b a_k b_k : F} {k : Nat}
    (ha : 0 < a) (hb : 0 < b) (hak : 0 < a_k) (hbk : 0 < b_k)
    (h1 : a * b = n) (hk : a_k * b_k = npow n k) :
    (a_k = npow a k ∧ b_k = npow b k) ∨ npow a k < a_k ∨ npow b k < b_k := by
  cases OrderedCommField.lt_trichotomy a_k (npow a k) with
  | inl hlt =>
    have hgt : npow b k < b_k := by
      have hpa : 0 < npow a k := npow_pos ha k
      have hpb : 0 < npow b k := npow_pos hb k
      have hprod := polar_paired_ratio_prod_eq_one_k (ne_zero_of_pos ha) (ne_zero_of_pos hb) h1 hk
      have hlt1 : a_k / npow a k < 1 := (lt_iff_div_lt_one hpa).mp hlt
      have hgt1 : 1 < b_k / npow b k :=
        (prod_eq_one_lt_iff_gt (div_pos' hbk hpb) (div_pos' hak hpa)
          (by rw [CommRing.mul_comm]; exact hprod)).mp hlt1
      have hm := mul_lt_mul_left_pos hpb hgt1
      rw [mul_one', CommField.div_eq_mul_inv, CommRing.mul_comm b_k (npow b k)⁻¹,
          ← CommRing.mul_assoc, CommField.mul_inv_cancel _ (ne_zero_of_pos hpb),
          CommRing.one_mul] at hm
      exact hm
    exact Or.inr (Or.inr hgt)
  | inr hrest =>
    cases hrest with
    | inl heq =>
      have hprod := polar_paired_ratio_prod_eq_one_k (ne_zero_of_pos ha) (ne_zero_of_pos hb) h1 hk
      rw [heq, div_self' (ne_zero_of_pos (npow_pos ha k)), CommRing.one_mul] at hprod
      have hpb : 0 < npow b k := npow_pos hb k
      have hm := congrArg (fun x => npow b k * x) hprod
      rw [mul_one', CommField.div_eq_mul_inv, CommRing.mul_comm b_k (npow b k)⁻¹,
          ← CommRing.mul_assoc, CommField.mul_inv_cancel _ (ne_zero_of_pos hpb),
          CommRing.one_mul] at hm
      exact Or.inl ⟨heq, hm⟩
    | inr hgt => exact Or.inr (Or.inl hgt)

end PolarReciprocal

/-! ## Section 3: Exact Graph Theory — `compl (G ⊠ H) = Ḡ * H̄` vs `Ḡ ⊠ H̄` -/

structure SimpleGraph (V : Type u) where
  adj   : V → V → Prop
  symm  : ∀ {u v : V}, adj u v → adj v u
  loopless : ∀ u : V, ¬ adj u u

def SimpleGraph.compl (G : SimpleGraph V) : SimpleGraph V where
  adj u v := u ≠ v ∧ ¬ G.adj u v
  symm h := ⟨h.1.symm, fun ha => h.2 (G.symm ha)⟩
  loopless _ h := h.1 rfl

def SimpleGraph.closedAdj (G : SimpleGraph V) (u v : V) : Prop :=
  u = v ∨ G.adj u v

/-- Strong product `G ⊠ H`. -/
def strongProd (G : SimpleGraph V) (H : SimpleGraph W) : SimpleGraph (V × W) where
  adj p q := p ≠ q ∧ G.closedAdj p.1 q.1 ∧ H.closedAdj p.2 q.2
  symm h := by
    refine ⟨h.1.symm, ?_, ?_⟩
    · cases h.2.1 with
      | inl he => exact Or.inl he.symm
      | inr ha => exact Or.inr (G.symm ha)
    · cases h.2.2 with
      | inl he => exact Or.inl he.symm
      | inr ha => exact Or.inr (H.symm ha)
  loopless p h := h.1 rfl

/-- Disjunctive (OR / co-normal) product `G * H`. -/
def disjProd (G : SimpleGraph V) (H : SimpleGraph W) : SimpleGraph (V × W) where
  adj p q := G.adj p.1 q.1 ∨ H.adj p.2 q.2
  symm h := by
    cases h with
    | inl hg => exact Or.inl (G.symm hg)
    | inr hh => exact Or.inr (H.symm hh)
  loopless p h := by
    cases h with
    | inl hg => exact G.loopless p.1 hg
    | inr hh => exact H.loopless p.2 hh

abbrev strongPow2 (G : SimpleGraph V) : SimpleGraph (V × V) := strongProd G G

/-- Shannon co-homomorphism `G ≤ H` (a homomorphism `Ḡ → H̄`, preserving non-edges). -/
def IsCoHom (G : SimpleGraph V) (H : SimpleGraph W) (φ : V → W) : Prop :=
  ∀ u v : V, u ≠ v → ¬ G.adj u v → φ u ≠ φ v ∧ ¬ H.adj (φ u) (φ v)

/-- **Exact graph identity:** `(G ⊠ H).compl` is identically `G.compl * H.compl`. -/
theorem compl_strongProd_iff_disjProd (G : SimpleGraph V) (H : SimpleGraph W)
    (p q : V × W) :
    (strongProd G H).compl.adj p q ↔ (disjProd G.compl H.compl).adj p q := by
  constructor
  · intro ⟨hne, hna⟩
    have hnotboth : ¬ (G.closedAdj p.1 q.1 ∧ H.closedAdj p.2 q.2) :=
      fun hb => hna ⟨hne, hb⟩
    by_cases h1 : p.1 = q.1
    · right
      have hnot2 : ¬ H.closedAdj p.2 q.2 := fun h2 => hnotboth ⟨Or.inl h1, h2⟩
      exact ⟨fun he2 => hnot2 (Or.inl he2), fun ha2 => hnot2 (Or.inr ha2)⟩
    · by_cases hg : G.adj p.1 q.1
      · right
        have hnot2 : ¬ H.closedAdj p.2 q.2 := fun h2 => hnotboth ⟨Or.inr hg, h2⟩
        exact ⟨fun he2 => hnot2 (Or.inl he2), fun ha2 => hnot2 (Or.inr ha2)⟩
      · left
        exact ⟨h1, hg⟩
  · intro h
    cases h with
    | inl h1 =>
      refine ⟨fun he => h1.1 (congrArg Prod.fst he), ?_⟩
      intro ⟨_, hc1, _⟩
      cases hc1 with
      | inl he1 => exact h1.1 he1
      | inr ha1 => exact h1.2 ha1
    | inr h2 =>
      refine ⟨fun he => h2.1 (congrArg Prod.snd he), ?_⟩
      intro ⟨_, _, hc2⟩
      cases hc2 with
      | inl he2 => exact h2.1 he2
      | inr ha2 => exact h2.2 ha2

/-- **Universal edge inclusion:** `E(Ḡ ⊠ H̄) ⊆ E((G ⊠ H)̄)`. -/
theorem strongProd_compl_adj_imp_compl_strongProd (G : SimpleGraph V) (H : SimpleGraph W)
    {p q : V × W} (h : (strongProd G.compl H.compl).adj p q) :
    (strongProd G H).compl.adj p q := by
  rw [compl_strongProd_iff_disjProd]
  cases h.2.1 with
  | inl he1 =>
    cases h.2.2 with
    | inl he2 => exact absurd (Prod.ext he1 he2) h.1
    | inr ha2 => exact Or.inr ha2
  | inr ha1 => exact Or.inl ha1

/-- **Universal co-homomorphism:** `id : (G ⊠ H).compl ≤ G.compl ⊠ H.compl`. -/
theorem id_isCoHom_compl_strongProd (G : SimpleGraph V) (H : SimpleGraph W) :
    IsCoHom (strongProd G H).compl (strongProd G.compl H.compl) id := by
  intro p q hne hna
  refine ⟨hne, ?_⟩
  intro hb
  exact hna (strongProd_compl_adj_imp_compl_strongProd G H hb)

/-! ### Concrete Odd-Cycle Definitions `C_5` and `C_7` -/

def cycleAdj (n : Nat) (u v : Fin n) : Bool :=
  (u.val + 1) % n == v.val || (v.val + 1) % n == u.val

def mkCycle (n : Nat) (hn : 3 ≤ n) : SimpleGraph (Fin n) where
  adj u v := cycleAdj n u v = true
  symm := by
    intro u v h
    simp only [cycleAdj, Bool.or_eq_true, beq_iff_eq] at h ⊢
    exact h.symm
  loopless := by
    intro u h
    simp only [cycleAdj, Bool.or_eq_true, beq_iff_eq] at h
    have hu : u.val < n := u.isLt
    have hmod : (u.val + 1) % n ≠ u.val := by
      by_cases hlt : u.val + 1 < n
      · rw [Nat.mod_eq_of_lt hlt]
        omega
      · have heq : u.val + 1 = n := by omega
        rw [heq, Nat.mod_self]
        omega
    cases h with
    | inl hl => exact hmod hl
    | inr hr => exact hmod hr

def C5 : SimpleGraph (Fin 5) := mkCycle 5 (by omega)
def C7 : SimpleGraph (Fin 7) := mkCycle 7 (by omega)

/-- Concrete witness separating `(C_7⊠2).compl` from `C_7.compl⊠2`. -/
theorem C7_compl_strongPow2_ne_strongPow2_compl :
    ∃ u v : Fin 7 × Fin 7,
      (strongPow2 C7).compl.adj u v ∧ ¬ (strongPow2 C7.compl).adj u v := by
  refine ⟨(⟨0, by omega⟩, ⟨0, by omega⟩), (⟨1, by omega⟩, ⟨2, by omega⟩), ?_, ?_⟩
  · constructor
    · intro h
      have := congrArg (fun p => p.1.val) h
      simp at this
    · intro h
      have h2 := h.2.2
      cases h2 with
      | inl he =>
        have := congrArg Fin.val he
        simp at this
      | inr ha =>
        simp [C7, mkCycle, cycleAdj] at ha
  · intro h
    have h1 := h.2.1
    cases h1 with
    | inl he =>
      have := congrArg Fin.val he
      simp at this
    | inr ha =>
      apply ha.2
      simp [C7, mkCycle, cycleAdj]

/-- `id : C_7.compl⊠2 → (C_7⊠2).compl` is NOT a co-homomorphism. -/
theorem C7_not_coHom_strongPow2_compl_to_compl_strongPow2 :
    ¬ IsCoHom (strongPow2 C7.compl) (strongPow2 C7).compl id := by
  intro hco
  obtain ⟨u, v, h1, h2⟩ := C7_compl_strongPow2_ne_strongPow2_compl
  have hne : u ≠ v := h1.1
  exact (hco u v hne h2).2 h1

/-- Concrete witness separating `(C_5⊠2).compl` from `C_5.compl⊠2`. -/
theorem C5_compl_strongPow2_ne_strongPow2_compl :
    ∃ u v : Fin 5 × Fin 5,
      (strongPow2 C5).compl.adj u v ∧ ¬ (strongPow2 C5.compl).adj u v := by
  refine ⟨(⟨0, by omega⟩, ⟨0, by omega⟩), (⟨1, by omega⟩, ⟨2, by omega⟩), ?_, ?_⟩
  · constructor
    · intro h
      have := congrArg (fun p => p.1.val) h
      simp at this
    · intro h
      have h2 := h.2.2
      cases h2 with
      | inl he =>
        have := congrArg Fin.val he
        simp at this
      | inr ha =>
        simp [C5, mkCycle, cycleAdj] at ha
  · intro h
    have h1 := h.2.1
    cases h1 with
    | inl he =>
      have := congrArg Fin.val he
      simp at this
    | inr ha =>
      apply ha.2
      simp [C5, mkCycle, cycleAdj]

/-- Concrete witness separating `(C_5 ⊠ C_7).compl` from `C_5.compl ⊠ C_7.compl`. -/
theorem C5_x_C7_compl_strongProd_ne_strongProd_compl :
    ∃ u v : Fin 5 × Fin 7,
      (strongProd C5 C7).compl.adj u v ∧ ¬ (strongProd C5.compl C7.compl).adj u v := by
  refine ⟨(⟨0, by omega⟩, ⟨0, by omega⟩), (⟨1, by omega⟩, ⟨2, by omega⟩), ?_, ?_⟩
  · constructor
    · intro h
      have := congrArg (fun p => p.1.val) h
      simp at this
    · intro h
      have h2 := h.2.2
      cases h2 with
      | inl he =>
        have := congrArg Fin.val he
        simp at this
      | inr ha =>
        simp [C7, mkCycle, cycleAdj] at ha
  · intro h
    have h1 := h.2.1
    cases h1 with
    | inl he =>
      have := congrArg Fin.val he
      simp at this
    | inr ha =>
      apply ha.2
      simp [C5, mkCycle, cycleAdj]

/-- Exact vertex-0 degrees on the 49-vertex graphs `C_7⊠2`, `(C_7⊠2).compl`, `C_7.compl⊠2`. -/
private def allFin7Pairs : List (Fin 7 × Fin 7) :=
  (List.finRange 7).flatMap fun a => (List.finRange 7).map fun b => (a, b)

private def c7sqAdjB (p q : Fin 7 × Fin 7) : Bool :=
  p != q &&
  (p.1 == q.1 || cycleAdj 7 p.1 q.1) &&
  (p.2 == q.2 || cycleAdj 7 p.2 q.2)

private def c7barSqAdjB (p q : Fin 7 × Fin 7) : Bool :=
  p != q &&
  (p.1 == q.1 || (p.1 != q.1 && !cycleAdj 7 p.1 q.1)) &&
  (p.2 == q.2 || (p.2 != q.2 && !cycleAdj 7 p.2 q.2))

private def c7sqComplAdjB (p q : Fin 7 × Fin 7) : Bool :=
  p != q && !c7sqAdjB p q

private def v0 : Fin 7 × Fin 7 := (⟨0, by omega⟩, ⟨0, by omega⟩)

theorem C7_strongPow2_deg_zero :
    (allFin7Pairs.filter (c7sqAdjB v0)).length = 8 := by decide

theorem C7_compl_strongPow2_deg_zero :
    (allFin7Pairs.filter (c7sqComplAdjB v0)).length = 40 := by decide

theorem C7_strongPow2_compl_deg_zero :
    (allFin7Pairs.filter (c7barSqAdjB v0)).length = 24 := by decide

theorem C7_strongPow2_edge_gap_at_zero :
    (allFin7Pairs.filter (c7sqComplAdjB v0)).length -
    (allFin7Pairs.filter (c7barSqAdjB v0)).length = 16 := by decide

/-- Exact `C_5` independent 5-set witness in `C_5.compl⊠2` that is NOT independent in `(C_5⊠2).compl`. -/
def c5Ind5 : List (Fin 5 × Fin 5) :=
  [(⟨0, by omega⟩, ⟨0, by omega⟩),
   (⟨1, by omega⟩, ⟨2, by omega⟩),
   (⟨2, by omega⟩, ⟨4, by omega⟩),
   (⟨3, by omega⟩, ⟨1, by omega⟩),
   (⟨4, by omega⟩, ⟨3, by omega⟩)]

private def c5barSqAdjB (p q : Fin 5 × Fin 5) : Bool :=
  p != q &&
  (p.1 == q.1 || (p.1 != q.1 && !cycleAdj 5 p.1 q.1)) &&
  (p.2 == q.2 || (p.2 != q.2 && !cycleAdj 5 p.2 q.2))

theorem c5Ind5_length : c5Ind5.length = 5 := by rfl

theorem c5Ind5_independent_in_C5bar_sq :
    c5Ind5.all (fun p => c5Ind5.all (fun q => !c5barSqAdjB p q)) = true := by decide

theorem c5Ind5_not_independent_in_compl_C5sq :
    (strongPow2 C5).compl.adj (⟨0, by omega⟩, ⟨0, by omega⟩) (⟨1, by omega⟩, ⟨2, by omega⟩) := by
  constructor
  · intro h
    have := congrArg (fun p => p.1.val) h
    simp at this
  · intro h
    cases h.2.2 with
    | inl he =>
      have := congrArg Fin.val he
      simp at this
    | inr ha =>
      simp [C5, mkCycle, cycleAdj] at ha

/-! ## Section 4: Pure-`Init` Exact Rational Instance (`RatQ`) & `F5` Verification -/

/-- Exact unreduced rational with positive denominator (pure `Init`, zero axioms). -/
structure QRaw where
  num : Int
  den : Nat
  pos : 0 < den

def QRaw.eqv (x y : QRaw) : Prop :=
  x.num * Int.ofNat y.den = y.num * Int.ofNat x.den

def QRaw.lt (x y : QRaw) : Prop :=
  x.num * Int.ofNat y.den < y.num * Int.ofNat x.den

def QRaw.le (x y : QRaw) : Prop :=
  x.num * Int.ofNat y.den ≤ y.num * Int.ofNat x.den

def QRaw.mul (x y : QRaw) : QRaw :=
  ⟨x.num * y.num, x.den * y.den, Nat.mul_pos x.pos y.pos⟩

def QRaw.div (x y : QRaw) (hy : y.num ≠ 0) : QRaw :=
  if h : 0 < y.num then
    ⟨x.num * Int.ofNat y.den, x.den * y.num.toNat, by
      have : 0 < y.num.toNat := by omega
      exact Nat.mul_pos x.pos this⟩
  else
    ⟨-(x.num * Int.ofNat y.den), x.den * (-y.num).toNat, by
      have : 0 < (-y.num).toNat := by omega
      exact Nat.mul_pos x.pos this⟩

def QRaw.one : QRaw := ⟨1, 1, by omega⟩
def QRaw.ofNat (n : Nat) : QRaw := ⟨Int.ofNat n, 1, by omega⟩

/-- Exact `F5_polar_KL` saturation point (`κ = 0.05`):
`f(C_7) = 3`, `f(C̄_7) = 7/3`, `f(C_7⊠2) = 10`, `f(C_7⊠2̄) = 49/10`. -/
def f5_c7        : QRaw := ⟨3, 1, by omega⟩
def f5_cbar7     : QRaw := ⟨7, 3, by omega⟩
def f5_c7_sq     : QRaw := ⟨10, 1, by omega⟩
def f5_c7bar_sq  : QRaw := ⟨49, 10, by omega⟩

def f5_c7_sq_ratio : QRaw :=
  QRaw.div f5_c7_sq (QRaw.mul f5_c7 f5_c7) (by decide)

def f5_c7bar_sq_ratio : QRaw :=
  QRaw.div f5_c7bar_sq (QRaw.mul f5_cbar7 f5_cbar7) (by decide)

theorem f5_k005_complement_duality :
    QRaw.eqv (QRaw.mul f5_c7 f5_cbar7) (QRaw.ofNat 7) := by
  unfold QRaw.eqv; decide

theorem f5_k005_sq_complement_duality :
    QRaw.eqv (QRaw.mul f5_c7_sq f5_c7bar_sq) (QRaw.ofNat 49) := by
  unfold QRaw.eqv; decide

theorem f5_k005_reciprocal_law :
    QRaw.eqv (QRaw.mul f5_c7_sq_ratio f5_c7bar_sq_ratio) QRaw.one := by
  unfold QRaw.eqv; decide

theorem f5_k005_cbar7_strict_submult :
    QRaw.lt f5_c7bar_sq (QRaw.mul f5_cbar7 f5_cbar7) := by
  unfold QRaw.lt; decide

theorem f5_k005_c7_forced_violation :
    QRaw.lt (QRaw.mul f5_c7 f5_c7) f5_c7_sq := by
  unfold QRaw.lt; decide

/-- Exact rational bracket verification of `F5_polar_KL` at `κ = 0.0005`
(exact integer-ratio rounding bounds matching `p2_w19/output.json`:
`C7 = 3.2672422958`, `Cbar7 = 2.1424796101`, `C7_sq = 10.8079184454`,
`Cbar7_sq_pol = 4.5337129668`, `Cbar7^2 = 4.5902188796`, `C7^2 = 10.6748722197`). -/
def f5_0005_c7_hi        : QRaw := ⟨32672423, 10000000, by omega⟩
def f5_0005_c7sq_lo      : QRaw := ⟨108079184, 10000000, by omega⟩
def f5_0005_cbar7_lo     : QRaw := ⟨21424796, 10000000, by omega⟩
def f5_0005_cbar7sq_hi   : QRaw := ⟨45337130, 10000000, by omega⟩

theorem f5_0005_bracket_c7_violation :
    QRaw.lt (QRaw.mul f5_0005_c7_hi f5_0005_c7_hi) f5_0005_c7sq_lo := by
  unfold QRaw.lt; decide

theorem f5_0005_bracket_cbar7_strict_submult :
    QRaw.lt f5_0005_cbar7sq_hi (QRaw.mul f5_0005_cbar7_lo f5_0005_cbar7_lo) := by
  unfold QRaw.lt; decide

/-- Pure-`Init` verification that `F1` barycentric pure-`STAB°` corner on `C_5`
violates `C_5⊠2 ≤ C_5^2` by exact ratio `5/4 > 1`. -/
theorem f1_stab_c5_sq_excess :
    QRaw.lt QRaw.one (QRaw.div (QRaw.ofNat 5) (QRaw.mul (QRaw.ofNat 2) (QRaw.ofNat 2)) (by decide)) := by
  unfold QRaw.lt; decide

end Bucket36PolarRecip

/-! ## Section 5: Pure-Kernel Axiom Audit -/

#print axioms Bucket36PolarRecip.polar_paired_cleared_k
#print axioms Bucket36PolarRecip.polar_paired_ratio_prod_eq_one_k
#print axioms Bucket36PolarRecip.polar_paired_reciprocal_sq
#print axioms Bucket36PolarRecip.polar_paired_c7_sq
#print axioms Bucket36PolarRecip.polar_paired_ratio_eq_inv
#print axioms Bucket36PolarRecip.polar_paired_mixed_prod
#print axioms Bucket36PolarRecip.polar_paired_from_base
#print axioms Bucket36PolarRecip.strict_submult_iff_violation_k
#print axioms Bucket36PolarRecip.submult_iff_supermult_k
#print axioms Bucket36PolarRecip.dual_submult_forces_multiplicative
#print axioms Bucket36PolarRecip.strong_compl_ratio_ge_one
#print axioms Bucket36PolarRecip.strong_compl_strict_submult_forces_violation
#print axioms Bucket36PolarRecip.complement_squeeze
#print axioms Bucket36PolarRecip.polar_paired_dichotomy_k
#print axioms Bucket36PolarRecip.compl_strongProd_iff_disjProd
#print axioms Bucket36PolarRecip.strongProd_compl_adj_imp_compl_strongProd
#print axioms Bucket36PolarRecip.id_isCoHom_compl_strongProd
#print axioms Bucket36PolarRecip.C7_compl_strongPow2_ne_strongPow2_compl
#print axioms Bucket36PolarRecip.C7_not_coHom_strongPow2_compl_to_compl_strongPow2
#print axioms Bucket36PolarRecip.C5_compl_strongPow2_ne_strongPow2_compl
#print axioms Bucket36PolarRecip.C5_x_C7_compl_strongProd_ne_strongProd_compl
#print axioms Bucket36PolarRecip.C7_strongPow2_deg_zero
#print axioms Bucket36PolarRecip.C7_compl_strongPow2_deg_zero
#print axioms Bucket36PolarRecip.C7_strongPow2_compl_deg_zero
#print axioms Bucket36PolarRecip.C7_strongPow2_edge_gap_at_zero
#print axioms Bucket36PolarRecip.c5Ind5_independent_in_C5bar_sq
#print axioms Bucket36PolarRecip.c5Ind5_not_independent_in_compl_C5sq
#print axioms Bucket36PolarRecip.f5_k005_complement_duality
#print axioms Bucket36PolarRecip.f5_k005_sq_complement_duality
#print axioms Bucket36PolarRecip.f5_k005_reciprocal_law
#print axioms Bucket36PolarRecip.f5_k005_cbar7_strict_submult
#print axioms Bucket36PolarRecip.f5_k005_c7_forced_violation
#print axioms Bucket36PolarRecip.f5_0005_bracket_c7_violation
#print axioms Bucket36PolarRecip.f5_0005_bracket_cbar7_strict_submult
#print axioms Bucket36PolarRecip.f1_stab_c5_sq_excess

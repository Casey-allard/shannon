/-!
# Complement Duality & Exact W32.3 Rational Window (`ComplementDualityW32.lean`)

Standalone pure Lean 4.32.2 module (`Init` only — zero external imports, zero `sorry`,
zero `native_decide`).

Formalizes:
1. Exact rational representation `QRat` (cross-multiplied `Int`/`Nat`, zero quotients).
2. Exact integer, natural-number, and rational complement duality theorems:
   - If `n ≤ a * b` and `a < ub` (with `0 < n`), then `n < ub * b`, hence
     `n / ub < b` (over `Nat` via integer floor division, and exact over `QRat`).
   - Self-complementary specialization: if `n ≤ a * a` and `lb * lb < n`, then `lb < a`.
3. Pure finite-graph (`Fin n`) diagonal independence witness `{(i, i) | i : Fin n}`
   in `G ⊠ Gᶜ`, yielding `phi G * phi Gᶜ ≥ n` for any valid submultiplicative
   graph functional `phi` (no Mathlib required).
4. Exact cubic minimal polynomial certificates over `Int` for
   `ϑ(C₇)` (`t³ + 7 t² - 49 t + 49 = 0`) and `ϑ(C₇ᶜ)` (`u³ - 7 u² + 7 u + 7 = 0`),
   their exact algebraic duality identity `polyC7Num (7 * d) u = 49 * polyCbar7Num u d`,
   strict monotonicity/antitonicity on the bracket intervals, and exact 15- and
   16-digit rational brackets.
5. Exact `C₇` W32.3 complement-sacrifice rational window verification, including:
   - `3317667207394096 * 2109916264174741 < 7 * 10^30` (gap `3306535404270864`),
   - `3317667207394095 * 2109916264174742 < 7 * 10^30` (gap `2098784461051510`),
   - `3317667207394096 * 2109916264174742 > 7 * 10^30` (excess `11131803123232`),
   - `3317667207394095 * 2109916264174743 > 7 * 10^30` (excess `1218882746342585`),
   - 16-digit gate-threshold duality (`33176672073940954 / 10^16` vs `21099162641747423 / 10^16`),
   - Corridor-boundary lower bound `3.258840066218353` forcing `φ(C₇ᶜ) > 2.148003540450817`.
6. Exact `C₅` control:
   - Explicit graph isomorphism `i ↦ (2 * i) mod 5` proving `C₅ ≅ C₅ᶜ`.
   - Exact rational bracket `2236067977499789² < 5 * 10^30 < 2236067977499790²`.
   - Exact `C₅` complement-duality corollary `φ(C₅) > 2236067977499789 / 10^15`.
   - Explicit homomorphism `C₇ → C₅` (`[0, 1, 0, 1, 2, 3, 4]`), yielding the
     co-homomorphism `C₇ᶜ ≤ C₅` that caps the upper edge of W32.3 at `√5`.
   - Explicit size-5 independent set `{(t, 2t mod 5)}` in `C₅ ⊠ C₅`.
-/

namespace ComplementDualityW32

/-! ## Section 0: Small `Int` Helpers (Constructive, `Init` Only) -/

private theorem int_natCast_pos {n : Nat} (h : 0 < n) : (0 : Int) < (n : Int) := by
  omega

private theorem int_pos_right_of_mul_pos {a b : Int} (_ha : 0 ≤ a) (hb : 0 ≤ b)
    (hmul : 0 < a * b) : 0 < b := by
  cases Int.lt_or_eq_of_le hb with
  | inl h => exact h
  | inr h =>
    subst h
    simp at hmul

private theorem int_mul_rearr4 (a b c d : Int) :
    (a * b) * (c * d) = (a * c) * (b * d) := by
  rw [Int.mul_assoc, Int.mul_assoc,
      ← Int.mul_assoc b c d, Int.mul_comm b c,
      Int.mul_assoc c b d, ← Int.mul_assoc]

private theorem int_mul_pull_mid (a b c : Int) :
    (a * b) * c = b * (a * c) := by
  rw [Int.mul_assoc, Int.mul_comm a (b * c), Int.mul_assoc, Int.mul_comm c a, ← Int.mul_assoc]

private theorem int_mul_swap_right (a b c : Int) :
    a * b * c = a * c * b := by
  rw [Int.mul_assoc, Int.mul_comm b c, ← Int.mul_assoc]

private theorem int_square_scale (k x : Int) :
    (k * x) * (k * x) = (k * k) * (x * x) :=
  int_mul_rearr4 k x k x

private theorem int_le_trans_mul_cancel {x y z c : Int} (hc : 0 < c)
    (h1 : x * c ≤ y * c) (h2 : y ≤ z) : x ≤ z :=
  Int.le_trans (Int.le_of_mul_le_mul_right h1 hc) h2

/-! ## Section 1: Minimal Exact Rational Arithmetic (`QRat`) -/

/-- Exact rational `num / den` with strictly positive natural denominator. -/
structure QRat where
  num : Int
  den : Nat
  den_pos : 0 < den

namespace QRat

def ofNat (n : Nat) : QRat :=
  ⟨Int.ofNat n, 1, Nat.zero_lt_one⟩

def ofInt (z : Int) : QRat :=
  ⟨z, 1, Nat.zero_lt_one⟩

def ofFrac (num : Int) (den : Nat) (h : 0 < den) : QRat :=
  ⟨num, den, h⟩

def mul (a b : QRat) : QRat :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def le (a b : QRat) : Prop :=
  a.num * (b.den : Int) ≤ b.num * (a.den : Int)

def lt (a b : QRat) : Prop :=
  a.num * (b.den : Int) < b.num * (a.den : Int)

def eqv (a b : QRat) : Prop :=
  a.num * (b.den : Int) = b.num * (a.den : Int)

/-- Exact quotient `n / b` for `n : Nat` and strictly positive `b : QRat`. -/
def divNatPos (n : Nat) (b : QRat) (hb : 0 < b.num) : QRat :=
  ⟨Int.ofNat n * Int.ofNat b.den, b.num.toNat, by omega⟩

theorem den_int_pos (a : QRat) : (0 : Int) < (a.den : Int) :=
  int_natCast_pos a.den_pos

theorem le_refl (a : QRat) : a.le a :=
  Int.le_refl _

theorem le_trans {a b c : QRat} (h1 : a.le b) (h2 : b.le c) : a.le c := by
  unfold le at h1 h2 ⊢
  have h1' : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right h1 (Int.le_of_lt c.den_int_pos)
  have h2' : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right h2 (Int.le_of_lt a.den_int_pos)
  rw [int_mul_swap_right b.num (a.den : Int) (c.den : Int)] at h1'
  have htr : a.num * (b.den : Int) * (c.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.le_trans h1' h2'
  rw [int_mul_pull_mid a.num (b.den : Int) (c.den : Int),
      int_mul_pull_mid c.num (b.den : Int) (a.den : Int)] at htr
  exact Int.le_of_mul_le_mul_left htr b.den_int_pos

theorem lt_of_le_of_lt {a b c : QRat} (h1 : a.le b) (h2 : b.lt c) : a.lt c := by
  unfold le at h1
  unfold lt at h2 ⊢
  have h1' : a.num * (b.den : Int) * (c.den : Int) ≤ b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_le_mul_of_nonneg_right h1 (Int.le_of_lt c.den_int_pos)
  have h2' : b.num * (c.den : Int) * (a.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_lt_mul_of_pos_right h2 a.den_int_pos
  rw [int_mul_swap_right b.num (a.den : Int) (c.den : Int)] at h1'
  have hlt : a.num * (b.den : Int) * (c.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.lt_of_le_of_lt h1' h2'
  rw [int_mul_pull_mid a.num (b.den : Int) (c.den : Int),
      int_mul_pull_mid c.num (b.den : Int) (a.den : Int)] at hlt
  exact Int.lt_of_mul_lt_mul_left hlt (Int.le_of_lt b.den_int_pos)

theorem lt_of_lt_of_le {a b c : QRat} (h1 : a.lt b) (h2 : b.le c) : a.lt c := by
  unfold lt at h1 ⊢
  unfold le at h2
  have h1' : a.num * (b.den : Int) * (c.den : Int) < b.num * (a.den : Int) * (c.den : Int) :=
    Int.mul_lt_mul_of_pos_right h1 c.den_int_pos
  have h2' : b.num * (c.den : Int) * (a.den : Int) ≤ c.num * (b.den : Int) * (a.den : Int) :=
    Int.mul_le_mul_of_nonneg_right h2 (Int.le_of_lt a.den_int_pos)
  rw [int_mul_swap_right b.num (a.den : Int) (c.den : Int)] at h1'
  have hlt : a.num * (b.den : Int) * (c.den : Int) < c.num * (b.den : Int) * (a.den : Int) :=
    Int.lt_of_lt_of_le h1' h2'
  rw [int_mul_pull_mid a.num (b.den : Int) (c.den : Int),
      int_mul_pull_mid c.num (b.den : Int) (a.den : Int)] at hlt
  exact Int.lt_of_mul_lt_mul_left hlt (Int.le_of_lt b.den_int_pos)

theorem mul_lt_mul_of_pos_right {a b c : QRat} (h : a.lt b) (hc : 0 < c.num) :
    (a.mul c).lt (b.mul c) := by
  unfold lt at h ⊢
  show (a.num * c.num) * ((b.den * c.den : Nat) : Int) <
       (b.num * c.num) * ((a.den * c.den : Nat) : Int)
  rw [Int.natCast_mul, Int.natCast_mul,
      int_mul_rearr4 a.num c.num (b.den : Int) (c.den : Int),
      int_mul_rearr4 b.num c.num (a.den : Int) (c.den : Int)]
  exact Int.mul_lt_mul_of_pos_right h (Int.mul_pos hc c.den_int_pos)

theorem lt_of_mul_lt_mul_left {a b c : QRat} (hc : 0 < c.num)
    (h : (c.mul a).lt (c.mul b)) : a.lt b := by
  unfold lt at h ⊢
  have h' : (c.num * a.num) * ((c.den * b.den : Nat) : Int) <
            (c.num * b.num) * ((c.den * a.den : Nat) : Int) := h
  rw [Int.natCast_mul, Int.natCast_mul,
      int_mul_rearr4 c.num a.num (c.den : Int) (b.den : Int),
      int_mul_rearr4 c.num b.num (c.den : Int) (a.den : Int)] at h'
  exact Int.lt_of_mul_lt_mul_left h' (Int.le_of_lt (Int.mul_pos hc c.den_int_pos))

theorem mul_pos_of_le_ofNat {n : Nat} {a b : QRat}
    (hn : 0 < n) (ha : 0 ≤ a.num) (hb : 0 ≤ b.num)
    (hprod : (ofNat n).le (a.mul b)) : 0 < b.num := by
  unfold le ofNat at hprod
  have hprod' : (Int.ofNat n) * ((a.den * b.den : Nat) : Int) ≤ (a.num * b.num) * (1 : Int) := hprod
  rw [Int.mul_one] at hprod'
  have hlhs_pos : (0 : Int) < (n : Int) * ((a.den * b.den : Nat) : Int) :=
    Int.mul_pos (int_natCast_pos hn) (int_natCast_pos (Nat.mul_pos a.den_pos b.den_pos))
  exact int_pos_right_of_mul_pos ha hb (Int.lt_of_lt_of_le hlhs_pos hprod')

theorem mul_eqv_divNatPos (n : Nat) (ub : QRat) (hub : 0 < ub.num) :
    (ub.mul (divNatPos n ub hub)).eqv (ofNat n) := by
  unfold eqv ofNat
  show (ub.num * ((n : Int) * (ub.den : Int))) * (1 : Int) =
       (n : Int) * ((ub.den * ub.num.toNat : Nat) : Int)
  rw [Int.mul_one, Int.natCast_mul, Int.toNat_of_nonneg (Int.le_of_lt hub),
      Int.mul_comm ub.num ((n : Int) * (ub.den : Int)),
      Int.mul_assoc (n : Int) (ub.den : Int) ub.num]

end QRat

/-! ## Section 2: General Exact Complement Duality (`Nat`, `Int`, `QRat`) -/

/-- Over `Nat`: `n ≤ a * b` and `a < ub` with `0 < n` imply `n < ub * b`. -/
theorem nat_complement_duality_mul {n a b ub : Nat}
    (hn : 0 < n) (hprod : n ≤ a * b) (hlt : a < ub) :
    n < ub * b := by
  have hb : 0 < b := by
    cases b with
    | zero => simp at hprod; omega
    | succ k => exact Nat.succ_pos k
  exact Nat.lt_of_le_of_lt hprod (Nat.mul_lt_mul_of_pos_right hlt hb)

/-- Over `Nat`: `n ≤ a * b`, `a < ub`, `0 < n` imply exact floor quotient `n / ub < b`. -/
theorem nat_complement_duality_div {n a b ub : Nat}
    (hn : 0 < n) (hprod : n ≤ a * b) (hlt : a < ub) :
    n / ub < b := by
  have hmul : n < ub * b := nat_complement_duality_mul hn hprod hlt
  have hdiv : ub * (n / ub) ≤ n := Nat.mul_div_le n ub
  exact Nat.lt_of_mul_lt_mul_left (Nat.lt_of_le_of_lt hdiv hmul)

/-- Over `Nat`: lower bound witness `ub * lb ≤ n` forces `lb < b`. -/
theorem nat_complement_duality_lb {n a b ub lb : Nat}
    (hn : 0 < n) (hprod : n ≤ a * b) (hlt : a < ub) (hlb : ub * lb ≤ n) :
    lb < b := by
  have hmul : n < ub * b := nat_complement_duality_mul hn hprod hlt
  exact Nat.lt_of_mul_lt_mul_left (Nat.lt_of_le_of_lt hlb hmul)

/-- Over `Nat`: self-complementary case `n ≤ a * a` and `lb * lb < n` forces `lb < a`. -/
theorem nat_self_compl_lb {n a lb : Nat}
    (hprod : n ≤ a * a) (hlb : lb * lb < n) : lb < a := by
  have hsq : lb * lb < a * a := Nat.lt_of_lt_of_le hlb hprod
  cases Nat.lt_or_ge lb a with
  | inl h => exact h
  | inr hge =>
    have hle : a * a ≤ lb * lb := Nat.mul_le_mul hge hge
    exact absurd hsq (Nat.not_lt_of_ge hle)

/-- Over `Int` (scaled representation `n * scale ≤ a * b`): `a < ub` forces `n * scale < ub * b`. -/
theorem int_complement_duality_scaled {n scale a b ub : Int}
    (hn : 0 < n) (hs : 0 < scale) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hprod : n * scale ≤ a * b) (hlt : a < ub) :
    n * scale < ub * b := by
  have hpos_ns : 0 < n * scale := Int.mul_pos hn hs
  have hb_pos : 0 < b := int_pos_right_of_mul_pos ha hb (Int.lt_of_lt_of_le hpos_ns hprod)
  exact Int.lt_of_le_of_lt hprod (Int.mul_lt_mul_of_pos_right hlt hb_pos)

/-- Over `Int` (scaled): `ub * lb ≤ n * scale` forces strict lower bound `lb < b`. -/
theorem int_complement_duality_scaled_lb {n scale a b ub lb : Int}
    (hn : 0 < n) (hs : 0 < scale) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hub : 0 < ub) (hprod : n * scale ≤ a * b) (hlt : a < ub)
    (hlb : ub * lb ≤ n * scale) : lb < b := by
  have hmul : n * scale < ub * b := int_complement_duality_scaled hn hs ha hb hprod hlt
  exact Int.lt_of_mul_lt_mul_left (Int.lt_of_le_of_lt hlb hmul) (Int.le_of_lt hub)

/-- Over `Int` (scaled): `a ≤ ub` (non-strict) and strict `ub * lb < n * scale` still forces `lb < b`. -/
theorem int_complement_duality_scaled_lb_of_le {n scale a b ub lb : Int}
    (hb : 0 ≤ b) (hub : 0 < ub)
    (hprod : n * scale ≤ a * b) (hle : a ≤ ub)
    (hlb : ub * lb < n * scale) : lb < b := by
  have h1 : a * b ≤ ub * b := Int.mul_le_mul_of_nonneg_right hle hb
  have h2 : ub * lb < ub * b := Int.lt_of_lt_of_le hlb (Int.le_trans hprod h1)
  exact Int.lt_of_mul_lt_mul_left h2 (Int.le_of_lt hub)

/-- Over `Int` (scaled self-complementary case): `lb * lb < n * scale ≤ a * a` forces `lb < a`. -/
theorem int_self_compl_scaled_lb {n scale a lb : Int}
    (ha : 0 ≤ a) (hlb0 : 0 ≤ lb) (hprod : n * scale ≤ a * a) (hlb : lb * lb < n * scale) :
    lb < a := by
  have hsq : lb * lb < a * a := Int.lt_of_lt_of_le hlb hprod
  by_cases h : lb < a
  · exact h
  · have hge : a ≤ lb := by omega
    have h1 : a * a ≤ lb * lb := Int.mul_le_mul hge hge ha hlb0
    exact absurd hsq (by omega)

/-- Over `QRat`: `n ≤ a * b` and `a < ub` with `0 < n` imply `n < ub * b`. -/
theorem qrat_complement_duality_mul {n : Nat} {a b ub : QRat}
    (hn : 0 < n) (ha : 0 ≤ a.num) (hb : 0 ≤ b.num)
    (hprod : (QRat.ofNat n).le (a.mul b)) (hlt : a.lt ub) :
    (QRat.ofNat n).lt (ub.mul b) := by
  have hb_pos : 0 < b.num := QRat.mul_pos_of_le_ofNat hn ha hb hprod
  exact QRat.lt_of_le_of_lt hprod (QRat.mul_lt_mul_of_pos_right hlt hb_pos)

/-- Over `QRat`: `n ≤ a * b` and `a < ub` with `0 < n`, `0 < ub` imply exact `n / ub < b`. -/
theorem qrat_complement_duality_div {n : Nat} {a b ub : QRat}
    (hn : 0 < n) (ha : 0 ≤ a.num) (hb : 0 ≤ b.num) (hub : 0 < ub.num)
    (hprod : (QRat.ofNat n).le (a.mul b)) (hlt : a.lt ub) :
    (QRat.divNatPos n ub hub).lt b := by
  have hmul : (QRat.ofNat n).lt (ub.mul b) :=
    qrat_complement_duality_mul hn ha hb hprod hlt
  have heqv : (ub.mul (QRat.divNatPos n ub hub)).eqv (QRat.ofNat n) :=
    QRat.mul_eqv_divNatPos n ub hub
  have hle : (ub.mul (QRat.divNatPos n ub hub)).le (QRat.ofNat n) := by
    unfold QRat.le; unfold QRat.eqv at heqv; exact Int.le_of_eq heqv
  exact QRat.lt_of_mul_lt_mul_left hub (QRat.lt_of_le_of_lt hle hmul)

/-- Over `QRat`: `n ≤ a * b`, `a < ub`, and `ub * lb ≤ n` imply `lb < b`. -/
theorem qrat_complement_duality_pair {n : Nat} {a b ub lb : QRat}
    (hn : 0 < n) (ha : 0 ≤ a.num) (hb : 0 ≤ b.num) (hub : 0 < ub.num)
    (hprod : (QRat.ofNat n).le (a.mul b)) (hlt : a.lt ub)
    (hlb : (ub.mul lb).le (QRat.ofNat n)) : lb.lt b :=
  QRat.lt_of_mul_lt_mul_left hub
    (QRat.lt_of_le_of_lt hlb (qrat_complement_duality_mul hn ha hb hprod hlt))

/-! ## Section 3: Pure Finite-Graph Diagonal Independence (`Fin n`, zero Mathlib) -/

/-- Minimal finite simple graph on `Fin n` (irreflexive, symmetric). -/
structure SimpleGraphFin (n : Nat) where
  adj : Fin n → Fin n → Bool
  loopless : ∀ i, adj i i = false
  symm : ∀ i j, adj i j = adj j i

namespace SimpleGraphFin

private theorem div_lt_left {n m : Nat} (x : Fin (n * m)) (_hm : 0 < m) : x.val / m < n := by
  have hx : x.val < m * n := Nat.mul_comm n m ▸ x.isLt
  exact Nat.div_lt_of_lt_mul hx

/-- Graph complement `Gᶜ` on `Fin n`. -/
def compl {n : Nat} (G : SimpleGraphFin n) : SimpleGraphFin n where
  adj i j := decide (i ≠ j) && !(G.adj i j)
  loopless i := by simp
  symm i j := by
    by_cases h : i = j
    · subst h; simp
    · have h' : j ≠ i := fun he => h he.symm
      simp [h, h', G.symm i j]

/-- Strong graph product `G ⊠ H` on `Fin (n * m)` (pair `(i, j) ↦ i * m + j`). -/
def strongProd {n m : Nat} (G : SimpleGraphFin n) (H : SimpleGraphFin m) :
    SimpleGraphFin (n * m) where
  adj x y :=
    if x = y then false
    else
      match Nat.decLt 0 m with
      | isFalse _ => false
      | isTrue hm =>
        let gx : Fin n := ⟨x.val / m, div_lt_left x hm⟩
        let gy : Fin n := ⟨y.val / m, div_lt_left y hm⟩
        let hx : Fin m := ⟨x.val % m, Nat.mod_lt x.val hm⟩
        let hy : Fin m := ⟨y.val % m, Nat.mod_lt y.val hm⟩
        (decide (gx = gy) || G.adj gx gy) && (decide (hx = hy) || H.adj hx hy)
  loopless x := by simp
  symm x y := by
    by_cases h : x = y
    · subst h; simp
    · have h' : y ≠ x := fun he => h he.symm
      rw [if_neg h, if_neg h']
      cases Nat.decLt 0 m with
      | isFalse _ => rfl
      | isTrue hm =>
        dsimp only
        have e1 : decide ((⟨x.val / m, div_lt_left x hm⟩ : Fin n) = ⟨y.val / m, div_lt_left y hm⟩) =
                  decide ((⟨y.val / m, div_lt_left y hm⟩ : Fin n) = ⟨x.val / m, div_lt_left x hm⟩) := by
          cases eq_comm : (⟨x.val / m, div_lt_left x hm⟩ : Fin n) == ⟨y.val / m, div_lt_left y hm⟩
          · have hne : (⟨x.val / m, div_lt_left x hm⟩ : Fin n) ≠ ⟨y.val / m, div_lt_left y hm⟩ := by
              intro he; simp [he] at eq_comm
            have hne' : (⟨y.val / m, div_lt_left y hm⟩ : Fin n) ≠ ⟨x.val / m, div_lt_left x hm⟩ :=
              fun he => hne he.symm
            simp [hne, hne']
          · have he : (⟨x.val / m, div_lt_left x hm⟩ : Fin n) = ⟨y.val / m, div_lt_left y hm⟩ := by
              simpa using eq_comm
            simp [he]
        have e2 : decide ((⟨x.val % m, Nat.mod_lt x.val hm⟩ : Fin m) = ⟨y.val % m, Nat.mod_lt y.val hm⟩) =
                  decide ((⟨y.val % m, Nat.mod_lt y.val hm⟩ : Fin m) = ⟨x.val % m, Nat.mod_lt x.val hm⟩) := by
          cases eq_comm : (⟨x.val % m, Nat.mod_lt x.val hm⟩ : Fin m) == ⟨y.val % m, Nat.mod_lt y.val hm⟩
          · have hne : (⟨x.val % m, Nat.mod_lt x.val hm⟩ : Fin m) ≠ ⟨y.val % m, Nat.mod_lt y.val hm⟩ := by
              intro he; simp [he] at eq_comm
            have hne' : (⟨y.val % m, Nat.mod_lt y.val hm⟩ : Fin m) ≠ ⟨x.val % m, Nat.mod_lt x.val hm⟩ :=
              fun he => hne he.symm
            simp [hne, hne']
          · have he : (⟨x.val % m, Nat.mod_lt x.val hm⟩ : Fin m) = ⟨y.val % m, Nat.mod_lt y.val hm⟩ := by
              simpa using eq_comm
            simp [he]
        rw [e1, e2, G.symm, H.symm]

/-- A duplicate-free list of vertices forming an independent set in `G`. -/
def IsIndepList {n : Nat} (G : SimpleGraphFin n) (S : List (Fin n)) : Prop :=
  S.Nodup ∧ ∀ u ∈ S, ∀ v ∈ S, G.adj u v = false

/-- Diagonal vertex index `(i, i) ↦ i * n + i` inside `G ⊠ Gᶜ`. -/
def diagIndex (n : Nat) (i : Fin n) : Fin (n * n) :=
  ⟨i.val * n + i.val, by
    have hi : i.val + 1 ≤ n := i.isLt
    have h1 : i.val * n + n = (i.val + 1) * n := by
      rw [Nat.add_mul, Nat.one_mul]
    have h2 : (i.val + 1) * n ≤ n * n := Nat.mul_le_mul_right n hi
    omega⟩

theorem diagIndex_div (n : Nat) (i : Fin n) : (diagIndex n i).val / n = i.val := by
  show (i.val * n + i.val) / n = i.val
  have hn : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le _) i.isLt
  rw [Nat.add_comm, Nat.add_mul_div_right _ _ hn, Nat.div_eq_of_lt i.isLt, Nat.zero_add]

theorem diagIndex_mod (n : Nat) (i : Fin n) : (diagIndex n i).val % n = i.val := by
  show (i.val * n + i.val) % n = i.val
  rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt i.isLt]

theorem diagIndex_inj {n : Nat} {i j : Fin n} (h : diagIndex n i = diagIndex n j) : i = j := by
  have hd : (diagIndex n i).val / n = (diagIndex n j).val / n := by rw [h]
  rw [diagIndex_div, diagIndex_div] at hd
  exact Fin.ext hd

/-- Every pair of vertices on the diagonal of `G ⊠ Gᶜ` is non-adjacent. -/
theorem diag_not_adj_prod_compl {n : Nat} (G : SimpleGraphFin n) (i j : Fin n) :
    (G.strongProd G.compl).adj (diagIndex n i) (diagIndex n j) = false := by
  unfold strongProd
  dsimp only
  by_cases hij : diagIndex n i = diagIndex n j
  · exact if_pos hij
  · rw [if_neg hij]
    have hn : 0 < n := Nat.lt_of_le_of_lt (Nat.zero_le _) i.isLt
    cases hdm : Nat.decLt 0 n with
    | isFalse hnot => exact absurd hn hnot
    | isTrue hm =>
      dsimp only
      have hne : i ≠ j := fun h => hij (by rw [h])
      have hg_i : (⟨(diagIndex n i).val / n, div_lt_left (diagIndex n i) hm⟩ : Fin n) = i :=
        Fin.ext (diagIndex_div n i)
      have hg_j : (⟨(diagIndex n j).val / n, div_lt_left (diagIndex n j) hm⟩ : Fin n) = j :=
        Fin.ext (diagIndex_div n j)
      have hh_i : (⟨(diagIndex n i).val % n, Nat.mod_lt (diagIndex n i).val hm⟩ : Fin n) = i :=
        Fin.ext (diagIndex_mod n i)
      have hh_j : (⟨(diagIndex n j).val % n, Nat.mod_lt (diagIndex n j).val hm⟩ : Fin n) = j :=
        Fin.ext (diagIndex_mod n j)
      rw [hg_i, hg_j, hh_i, hh_j]
      unfold compl
      simp [hne]

/-- The diagonal yields an explicit independent list of length `n` in `G ⊠ Gᶜ`. -/
def diagList (n : Nat) : List (Fin (n * n)) :=
  (List.finRange n).map (diagIndex n)

theorem diagList_length (n : Nat) : (diagList n).length = n := by
  simp [diagList]

theorem diagList_nodup (n : Nat) : (diagList n).Nodup := by
  unfold diagList List.Nodup
  refine List.pairwise_iff_getElem.mpr ?_
  intro i j hi hj hij
  simp only [List.getElem_map, List.getElem_finRange]
  intro heq
  have hfin := diagIndex_inj heq
  have := congrArg Fin.val hfin
  dsimp at this
  omega

theorem diagList_isIndep {n : Nat} (G : SimpleGraphFin n) :
    (G.strongProd G.compl).IsIndepList (diagList n) := by
  refine ⟨diagList_nodup n, ?_⟩
  intro u hu v hv
  simp only [diagList, List.mem_map] at hu hv
  rcases hu with ⟨i, _, rfl⟩
  rcases hv with ⟨j, _, rfl⟩
  exact diag_not_adj_prod_compl G i j

/-- Cycle graph `C_n` on `Fin n` (for `n ≥ 3`). -/
def cycleGraph (n : Nat) : SimpleGraphFin n where
  adj i j :=
    decide (i ≠ j) &&
    (decide ((i.val + 1) % n = j.val) || decide ((j.val + 1) % n = i.val))
  loopless i := by simp
  symm i j := by
    by_cases h : i = j
    · subst h; simp
    · have h' : j ≠ i := fun he => h he.symm
      simp [h, h', Bool.or_comm]

/-- A rational-valued submultiplicative graph functional valid against independent sets. -/
structure RatSubmultFunctional where
  val : ∀ {n : Nat}, SimpleGraphFin n → QRat
  nonneg : ∀ {n : Nat} (G : SimpleGraphFin n), 0 ≤ (val G).num
  ge_indep_list : ∀ {n : Nat} (G : SimpleGraphFin n) (S : List (Fin n)),
    G.IsIndepList S → (QRat.ofNat S.length).le (val G)
  submult : ∀ {n m : Nat} (G : SimpleGraphFin n) (H : SimpleGraphFin m),
    (val (G.strongProd H)).le ((val G).mul (val H))

theorem product_compl_ge_n (F : RatSubmultFunctional) {n : Nat} (G : SimpleGraphFin n) :
    (QRat.ofNat n).le ((F.val G).mul (F.val G.compl)) := by
  have h1 : (QRat.ofNat n).le (F.val (G.strongProd G.compl)) := by
    have hi := F.ge_indep_list (G.strongProd G.compl) (diagList n) (diagList_isIndep G)
    rwa [diagList_length] at hi
  exact QRat.le_trans h1 (F.submult G G.compl)

/-- Graph-level complement duality: for any `G` on `n > 0` vertices,
if `F(G) < ub` then `n / ub < F(Gᶜ)`. -/
theorem graph_complement_duality (F : RatSubmultFunctional) {n : Nat} (hn : 0 < n)
    (G : SimpleGraphFin n) {ub : QRat} (hub : 0 < ub.num) (hlt : (F.val G).lt ub) :
    (QRat.divNatPos n ub hub).lt (F.val G.compl) :=
  qrat_complement_duality_div hn (F.nonneg G) (F.nonneg G.compl) hub
    (product_compl_ge_n F G) hlt

/-- Graph-level pair form: if `F(G) < ub` and `ub * lb ≤ n`, then `lb < F(Gᶜ)`. -/
theorem graph_complement_duality_pair (F : RatSubmultFunctional) {n : Nat} (hn : 0 < n)
    (G : SimpleGraphFin n) {ub lb : QRat} (hub : 0 < ub.num)
    (hlt : (F.val G).lt ub) (hlb : (ub.mul lb).le (QRat.ofNat n)) :
    lb.lt (F.val G.compl) :=
  qrat_complement_duality_pair hn (F.nonneg G) (F.nonneg G.compl) hub
    (product_compl_ge_n F G) hlt hlb

end SimpleGraphFin

/-! ## Section 4: Exact Cubic Minimal Polynomials for `ϑ(C₇)` and `ϑ(C₇ᶜ)` -/

/-- Homogenized minimal cubic of `ϑ(C₇)`: `den³ · (t³ + 7 t² - 49 t + 49)` at `t = num / den`. -/
def polyC7Num (num den : Int) : Int :=
  num * num * num + 7 * num * num * den - 49 * num * den * den + 49 * den * den * den

/-- Homogenized minimal cubic of `ϑ(C₇ᶜ)`: `den³ · (u³ - 7 u² + 7 u + 7)` at `u = num / den`. -/
def polyCbar7Num (num den : Int) : Int :=
  num * num * num - 7 * num * num * den + 7 * num * den * den + 7 * den * den * den

/-- Exact algebraic duality identity linking `ϑ(C₇)` and `ϑ(C₇ᶜ) = 7 / ϑ(C₇)` over `Int`. -/
theorem polyC7_duality_identity (u d : Int) :
    polyC7Num (7 * d) u = 49 * polyCbar7Num u d := by
  unfold polyC7Num polyCbar7Num
  grind

/-- Exact monotonicity of `polyC7Num · d` for `a ≥ 3d`, via the exact difference factorization
`P(b) - P(a) = (b - a) · (b² + ab + a² + 7d(a + b) - 49d²)`. -/
theorem polyC7Num_strict_mono {a b d : Int}
    (hd : 0 < d) (ha : 3 * d ≤ a) (hab : a < b) :
    polyC7Num a d < polyC7Num b d := by
  have hdiff : polyC7Num b d - polyC7Num a d =
      (b - a) * (b * b + a * b + a * a + 7 * d * (a + b) - 49 * d * d) := by
    unfold polyC7Num; grind
  have hba : 0 < b - a := by omega
  have hb_ge : 3 * d ≤ b := by omega
  have ha2 : 9 * (d * d) ≤ a * a := by
    have h1 := Int.mul_le_mul ha ha (by omega) (by omega)
    have h2 : (3 * d) * (3 * d) = 9 * (d * d) := by grind
    rwa [h2] at h1
  have hab2 : 9 * (d * d) ≤ a * b := by
    have h1 := Int.mul_le_mul ha hb_ge (by omega) (by omega)
    have h2 : (3 * d) * (3 * d) = 9 * (d * d) := by grind
    rwa [h2] at h1
  have hb2 : 9 * (d * d) ≤ b * b := by
    have h1 := Int.mul_le_mul hb_ge hb_ge (by omega) (by omega)
    have h2 : (3 * d) * (3 * d) = 9 * (d * d) := by grind
    rwa [h2] at h1
  have hlin : 42 * (d * d) ≤ 7 * d * (a + b) := by
    have h1 := Int.mul_le_mul_of_nonneg_left (show 6 * d ≤ a + b by omega) (by omega : 0 ≤ 7 * d)
    have h2 : (7 * d) * (6 * d) = 42 * (d * d) := by grind
    rwa [h2] at h1
  have hdd_pos : 0 < d * d := Int.mul_pos hd hd
  have hfac_pos : 0 < b * b + a * b + a * a + 7 * d * (a + b) - 49 * d * d := by
    have h49 : 49 * d * d = 49 * (d * d) := Int.mul_assoc 49 d d
    rw [h49]; omega
  have hprod_pos := Int.mul_pos hba hfac_pos
  omega

/-- Exact antitonicity of `polyCbar7Num · d` on the W32.3 window `[2d, 7d/3]`:
since `P_bar(b) - P_bar(a) = (b - a) · (b² + ab + a² - 7d(a + b) + 7d²) < 0`. -/
theorem polyCbar7Num_strict_anti {a b d : Int}
    (hd : 0 < d) (ha : 2 * d ≤ a) (hab : a < b) (hb : 3 * b ≤ 7 * d) :
    polyCbar7Num b d < polyCbar7Num a d := by
  have hdiff : polyCbar7Num b d - polyCbar7Num a d =
      (b - a) * (b * b + a * b + a * a - 7 * d * (a + b) + 7 * d * d) := by
    unfold polyCbar7Num; grind
  have hba : 0 < b - a := by omega
  have ha_ub : 3 * a ≤ 7 * d := by omega
  have hdd_pos : 0 < d * d := Int.mul_pos hd hd
  have h9_a2 : 9 * (a * a) ≤ 49 * (d * d) := by
    have h1 := Int.mul_le_mul ha_ub ha_ub (by omega) (by omega)
    have hL : (3 * a) * (3 * a) = 9 * (a * a) := by grind
    have hR : (7 * d) * (7 * d) = 49 * (d * d) := by grind
    rw [hL, hR] at h1; exact h1
  have h9_b2 : 9 * (b * b) ≤ 49 * (d * d) := by
    have h1 := Int.mul_le_mul hb hb (by omega) (by omega)
    have hL : (3 * b) * (3 * b) = 9 * (b * b) := by grind
    have hR : (7 * d) * (7 * d) = 49 * (d * d) := by grind
    rw [hL, hR] at h1; exact h1
  have h9_ab : 9 * (a * b) ≤ 49 * (d * d) := by
    have h1 := Int.mul_le_mul ha_ub hb (by omega) (by omega)
    have hL : (3 * a) * (3 * b) = 9 * (a * b) := by grind
    have hR : (7 * d) * (7 * d) = 49 * (d * d) := by grind
    rw [hL, hR] at h1; exact h1
  have hlin : 28 * (d * d) ≤ 7 * d * (a + b) := by
    have h1 := Int.mul_le_mul_of_nonneg_left (show 4 * d ≤ a + b by omega) (by omega : 0 ≤ 7 * d)
    have h2 : (7 * d) * (4 * d) = 28 * (d * d) := by grind
    rwa [h2] at h1
  have hfac_neg : b * b + a * b + a * a - 7 * d * (a + b) + 7 * d * d < 0 := by
    have h7 : 7 * d * d = 7 * (d * d) := Int.mul_assoc 7 d d
    rw [h7]; omega
  have hprod_neg : (b - a) * (b * b + a * b + a * a - 7 * d * (a + b) + 7 * d * d) < 0 := by
    have h1 := Int.mul_pos hba (show 0 < -(b * b + a * b + a * a - 7 * d * (a + b) + 7 * d * d) by omega)
    rw [Int.mul_neg] at h1
    omega
  omega

/-! ## Section 5: Exact W32.3 Rational Bracket Constants & Verification -/

def D15 : Int := 1000000000000000
def D16 : Int := 10000000000000000
def D15_nat : Nat := 1000000000000000
def D16_nat : Nat := 10000000000000000

-- 15-digit brackets
def c7Lo15 : Int := 3317667207394095
def c7Hi15 : Int := 3317667207394096
def cbSub15 : Int := 2109916264174741
def cbLo15 : Int := 2109916264174742
def cbHi15 : Int := 2109916264174743
def c7LeanLB15 : Int := 3258840066218353
def cbAtLBFloor15 : Int := 2148003540450817
def cbAtLBCeil15 : Int := 2148003540450818
def c5Lo15 : Int := 2236067977499789
def c5Hi15 : Int := 2236067977499790

-- 16-digit brackets (matching `verify_candidate.py` threshold)
def c7Lo16 : Int := 33176672073940953
def c7Hi16 : Int := 33176672073940954
def cbLo16 : Int := 21099162641747423
def cbHi16 : Int := 21099162641747424

-- Exact cubic sign-change certificates for `ϑ(C₇)` and `ϑ(C₇ᶜ)` at 15 digits
theorem polyC7_lo15_neg : polyC7Num c7Lo15 D15 < 0 := by decide
theorem polyC7_hi15_pos : 0 < polyC7Num c7Hi15 D15 := by decide
theorem polyCbar7_lo15_pos : 0 < polyCbar7Num cbLo15 D15 := by decide
theorem polyCbar7_hi15_neg : polyCbar7Num cbHi15 D15 < 0 := by decide

-- Exact cubic sign-change certificates at 16 digits
theorem polyC7_lo16_neg : polyC7Num c7Lo16 D16 < 0 := by decide
theorem polyC7_hi16_pos : 0 < polyC7Num c7Hi16 D16 := by decide
theorem polyCbar7_lo16_pos : 0 < polyCbar7Num cbLo16 D16 := by decide
theorem polyCbar7_hi16_neg : polyCbar7Num cbHi16 D16 < 0 := by decide

-- Exact cubic evaluations at 15 digits
theorem polyC7_exact_values_15 :
    polyC7Num c7Lo15 D15 = -11965829951172539084073546592625 ∧
    polyC7Num c7Hi15 D15 = 18502258049399206764049998196736 := by
  constructor <;> decide

theorem polyCbar7_exact_values_15 :
    polyCbar7Num cbLo15 D15 = 3515885056580733112696866926488 ∧
    polyCbar7Num cbHi15 D15 = -5667702716378356542639408249593 := by
  constructor <;> decide

-- Exact product inequalities defining the W32.3 rational bracket at scale `10^30`
theorem w32_prod_hi15_sub15_lt :
    c7Hi15 * cbSub15 < 7 * (D15 * D15) := by decide

theorem w32_prod_hi15_sub15_exact_gap :
    7 * (D15 * D15) - c7Hi15 * cbSub15 = 3306535404270864 := by decide

theorem w32_prod_lo15_lo15_lt :
    c7Lo15 * cbLo15 < 7 * (D15 * D15) := by decide

theorem w32_prod_lo15_lo15_exact_gap :
    7 * (D15 * D15) - c7Lo15 * cbLo15 = 2098784461051510 := by decide

theorem w32_prod_hi15_lo15_gt :
    7 * (D15 * D15) < c7Hi15 * cbLo15 := by decide

theorem w32_prod_hi15_lo15_exact_excess :
    c7Hi15 * cbLo15 - 7 * (D15 * D15) = 11131803123232 := by decide

theorem w32_prod_lo15_hi15_gt :
    7 * (D15 * D15) < c7Lo15 * cbHi15 := by decide

theorem w32_prod_lo15_hi15_exact_excess :
    c7Lo15 * cbHi15 - 7 * (D15 * D15) = 1218882746342585 := by decide

-- Exact 16-digit gate-threshold product inequalities at scale `10^32`
theorem w32_prod_hi16_lo16_lt :
    c7Hi16 * cbLo16 < 7 * (D16 * D16) := by decide

theorem w32_prod_hi16_hi16_gt :
    7 * (D16 * D16) < c7Hi16 * cbHi16 := by decide

-- Exact Lean-corridor lower-bound complement push: `7 / 3.258840066218353`
theorem w32_corridor_lb_bracket :
    c7LeanLB15 * cbAtLBFloor15 < 7 * (D15 * D15) ∧
    7 * (D15 * D15) < c7LeanLB15 * cbAtLBCeil15 := by
  constructor <;> decide

-- Exact W32.3 window ordering (all scaled by `10^15`):
theorem w32_window_ordering_15 :
    cbSub15 < cbLo15 ∧
    cbLo15 < cbHi15 ∧
    cbHi15 < cbAtLBFloor15 ∧
    cbAtLBFloor15 < cbAtLBCeil15 ∧
    cbAtLBCeil15 < c5Lo15 ∧
    c5Lo15 < c5Hi15 := by
  refine ⟨by decide, by decide, by decide, by decide, by decide, by decide⟩

-- Applied rational complement duality theorems on `C₇`
theorem c7_duality_forces_cbSub15 (F : SimpleGraphFin.RatSubmultFunctional)
    (hbeat : (F.val (SimpleGraphFin.cycleGraph 7)).lt (QRat.ofFrac c7Hi15 D15_nat (by decide))) :
    (QRat.ofFrac cbSub15 D15_nat (by decide)).lt (F.val (SimpleGraphFin.cycleGraph 7).compl) := by
  refine SimpleGraphFin.graph_complement_duality_pair F (by decide)
    (SimpleGraphFin.cycleGraph 7) (by decide) hbeat ?_
  unfold QRat.le QRat.mul QRat.ofFrac QRat.ofNat
  change (c7Hi15 * cbSub15) * 1 ≤ Int.ofNat 7 * Int.ofNat (D15_nat * D15_nat)
  decide

theorem c7_duality_forces_cbLo16 (F : SimpleGraphFin.RatSubmultFunctional)
    (hbeat : (F.val (SimpleGraphFin.cycleGraph 7)).lt (QRat.ofFrac c7Hi16 D16_nat (by decide))) :
    (QRat.ofFrac cbLo16 D16_nat (by decide)).lt (F.val (SimpleGraphFin.cycleGraph 7).compl) := by
  refine SimpleGraphFin.graph_complement_duality_pair F (by decide)
    (SimpleGraphFin.cycleGraph 7) (by decide) hbeat ?_
  unfold QRat.le QRat.mul QRat.ofFrac QRat.ofNat
  change (c7Hi16 * cbLo16) * 1 ≤ Int.ofNat 7 * Int.ofNat (D16_nat * D16_nat)
  decide

theorem c7_corridor_boundary_forces_cbAtLBFloor15 (F : SimpleGraphFin.RatSubmultFunctional)
    (hbeat : (F.val (SimpleGraphFin.cycleGraph 7)).lt (QRat.ofFrac c7LeanLB15 D15_nat (by decide))) :
    (QRat.ofFrac cbAtLBFloor15 D15_nat (by decide)).lt (F.val (SimpleGraphFin.cycleGraph 7).compl) := by
  refine SimpleGraphFin.graph_complement_duality_pair F (by decide)
    (SimpleGraphFin.cycleGraph 7) (by decide) hbeat ?_
  unfold QRat.le QRat.mul QRat.ofFrac QRat.ofNat
  change (c7LeanLB15 * cbAtLBFloor15) * 1 ≤ Int.ofNat 7 * Int.ofNat (D15_nat * D15_nat)
  decide

-- Exact scaled-integer form directly matching `3317667207394096 * 2109916264174741 < 7 * 10^30`
theorem w32_scaled_duality_c7 {a b : Int}
    (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hprod : 7 * (D15 * D15) ≤ a * b)
    (hbeat : a < c7Hi15) :
    cbSub15 < b :=
  int_complement_duality_scaled_lb (by decide) (by decide) ha hb (by decide)
    hprod hbeat (Int.le_of_lt w32_prod_hi15_sub15_lt)

/-! ## Section 6: Exact `C₅` Control & `C₇ᶜ ≤ C₅` Co-homomorphism -/

/-- Exact rational bracket for `√5 = 2.23606797749978969...` at scale `10^15`. -/
theorem c5_sqrt5_bracket_15 :
    c5Lo15 * c5Lo15 < 5 * (D15 * D15) ∧
    5 * (D15 * D15) < c5Hi15 * c5Hi15 := by
  constructor <;> decide

theorem c5_sqrt5_exact_gaps_15 :
    5 * (D15 * D15) - c5Lo15 * c5Lo15 = 3114436504955479 ∧
    c5Hi15 * c5Hi15 - 5 * (D15 * D15) = 1357699450044100 := by
  constructor <;> decide

/-- For any self-complementary scaled pair `(a, a)` with `5 * 10^30 ≤ a²`,
`a > 2236067977499789` (i.e. `φ(C₅) > 2.236067977499789`). -/
theorem c5_self_compl_lower_bound {a : Int} (ha : 0 ≤ a)
    (hprod : 5 * (D15 * D15) ≤ a * a) : c5Lo15 < a :=
  int_self_compl_scaled_lb ha (by decide) hprod c5_sqrt5_bracket_15.1

/-- Explicit bijection `i ↦ (2 * i) mod 5` witnessing `C₅ ≅ C₅ᶜ`. -/
def c5SelfComplMap (i : Fin 5) : Fin 5 :=
  ⟨(2 * i.val) % 5, Nat.mod_lt _ (by decide)⟩

def c5SelfComplInv (i : Fin 5) : Fin 5 :=
  ⟨(3 * i.val) % 5, Nat.mod_lt _ (by decide)⟩

theorem c5SelfCompl_left_inv : ∀ i : Fin 5, c5SelfComplInv (c5SelfComplMap i) = i := by
  decide

theorem c5SelfCompl_right_inv : ∀ i : Fin 5, c5SelfComplMap (c5SelfComplInv i) = i := by
  decide

theorem c5SelfCompl_adj : ∀ i j : Fin 5,
    (SimpleGraphFin.cycleGraph 5).compl.adj (c5SelfComplMap i) (c5SelfComplMap j) =
    (SimpleGraphFin.cycleGraph 5).adj i j := by
  decide

/-- Explicit homomorphism `C₇ → C₅`: `[0, 1, 0, 1, 2, 3, 4]`.
Composed with `C₅ ≅ C₅ᶜ`, this is the co-homomorphism `C₇ᶜ ≤ C₅` capping W32.3 at `√5`. -/
def homC7toC5 (i : Fin 7) : Fin 5 :=
  match i.val with
  | 0 => ⟨0, by decide⟩
  | 1 => ⟨1, by decide⟩
  | 2 => ⟨0, by decide⟩
  | 3 => ⟨1, by decide⟩
  | 4 => ⟨2, by decide⟩
  | 5 => ⟨3, by decide⟩
  | _ => ⟨4, by decide⟩

theorem homC7toC5_preserves_edges : ∀ i j : Fin 7,
    (SimpleGraphFin.cycleGraph 7).adj i j = true →
    (SimpleGraphFin.cycleGraph 5).adj (homC7toC5 i) (homC7toC5 j) = true := by
  decide

/-- Explicit co-homomorphism `C₇ᶜ ≤ C₅`: edges of `C₇ = (C₇ᶜ)ᶜ` map to edges of `C₅ᶜ`. -/
def cohomCbar7toC5 (i : Fin 7) : Fin 5 :=
  c5SelfComplMap (homC7toC5 i)

theorem cohomCbar7toC5_valid : ∀ i j : Fin 7,
    (SimpleGraphFin.cycleGraph 7).adj i j = true →
    (SimpleGraphFin.cycleGraph 5).compl.adj (cohomCbar7toC5 i) (cohomCbar7toC5 j) = true := by
  decide

/-- Optimal size-5 independent set `{(t, 2t mod 5) | t : Fin 5}` in `C₅ ⊠ C₅`
(witnessing `α(C₅ ⊠ C₅) ≥ 5` and hence `Θ(C₅) ≥ √5`). -/
def c5SqIndep : List (Fin (5 * 5)) :=
  (List.finRange 5).map fun t =>
    ⟨t.val * 5 + (2 * t.val) % 5, by
      have ht : t.val < 5 := t.isLt
      have hm : (2 * t.val) % 5 < 5 := Nat.mod_lt _ (by decide)
      omega⟩

theorem c5SqIndep_length : c5SqIndep.length = 5 := by decide

theorem c5SqIndep_isIndep :
    ((SimpleGraphFin.cycleGraph 5).strongProd (SimpleGraphFin.cycleGraph 5)).IsIndepList c5SqIndep := by
  constructor
  · decide
  · decide

/-- `C₅` functional corollary: any valid submultiplicative `QRat` functional satisfies
`φ(C₅)² ≥ 5`. -/
theorem c5_functional_sq_ge_five (F : SimpleGraphFin.RatSubmultFunctional) :
    (QRat.ofNat 5).le ((F.val (SimpleGraphFin.cycleGraph 5)).mul (F.val (SimpleGraphFin.cycleGraph 5))) := by
  have h1 : (QRat.ofNat 5).le
      (F.val ((SimpleGraphFin.cycleGraph 5).strongProd (SimpleGraphFin.cycleGraph 5))) := by
    have hi := F.ge_indep_list _ c5SqIndep c5SqIndep_isIndep
    rwa [c5SqIndep_length] at hi
  exact QRat.le_trans h1 (F.submult (SimpleGraphFin.cycleGraph 5) (SimpleGraphFin.cycleGraph 5))

/-! ## Section 7: Axiom Audit -/

#print axioms nat_complement_duality_mul
#print axioms nat_complement_duality_div
#print axioms nat_complement_duality_lb
#print axioms nat_self_compl_lb
#print axioms int_complement_duality_scaled
#print axioms int_complement_duality_scaled_lb
#print axioms int_self_compl_scaled_lb
#print axioms qrat_complement_duality_mul
#print axioms qrat_complement_duality_div
#print axioms qrat_complement_duality_pair
#print axioms SimpleGraphFin.diagList_isIndep
#print axioms SimpleGraphFin.product_compl_ge_n
#print axioms SimpleGraphFin.graph_complement_duality
#print axioms SimpleGraphFin.graph_complement_duality_pair
#print axioms polyC7_duality_identity
#print axioms polyC7Num_strict_mono
#print axioms polyCbar7Num_strict_anti
#print axioms polyC7_lo15_neg
#print axioms polyC7_hi15_pos
#print axioms polyCbar7_lo15_pos
#print axioms polyCbar7_hi15_neg
#print axioms polyC7_lo16_neg
#print axioms polyC7_hi16_pos
#print axioms polyCbar7_lo16_pos
#print axioms polyCbar7_hi16_neg
#print axioms w32_prod_hi15_sub15_lt
#print axioms w32_prod_hi15_sub15_exact_gap
#print axioms w32_prod_lo15_lo15_lt
#print axioms w32_prod_hi15_lo15_gt
#print axioms w32_prod_lo15_hi15_gt
#print axioms w32_prod_hi16_lo16_lt
#print axioms w32_prod_hi16_hi16_gt
#print axioms w32_corridor_lb_bracket
#print axioms w32_window_ordering_15
#print axioms c7_duality_forces_cbSub15
#print axioms c7_duality_forces_cbLo16
#print axioms c7_corridor_boundary_forces_cbAtLBFloor15
#print axioms w32_scaled_duality_c7
#print axioms c5_sqrt5_bracket_15
#print axioms c5_sqrt5_exact_gaps_15
#print axioms c5_self_compl_lower_bound
#print axioms c5SelfCompl_adj
#print axioms homC7toC5_preserves_edges
#print axioms cohomCbar7toC5_valid
#print axioms c5SqIndep_isIndep
#print axioms c5_functional_sq_ge_five

end ComplementDualityW32

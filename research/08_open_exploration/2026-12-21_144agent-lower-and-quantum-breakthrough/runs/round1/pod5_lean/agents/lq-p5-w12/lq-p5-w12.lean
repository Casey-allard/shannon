import Init
import Init.Omega

/-!
# `lq-p5-w12`: exact-rational witness interface and the integer-scaled torus model

Pure `Init` Lean 4.32.2 development.  It relates the exact-rational witness
format of `WITNESS_FORMAT.md` §2 (coordinates `u_i / D` in `[0, 7/2)` with a
common even denominator `D = 2q`) to the canonical integer-scaled torus model
`TorusPoint q d = Fin d -> Fin (7*q)` of `WORKER_BRIEF.md` §3.
-/

namespace Pod5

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
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- Exact-rational packing in normalized even-denominator coordinates.

`D = 2*q`; `x i` is the integer numerator `U_i` of the coordinate `U_i / D`, and
the range condition `2 * (x i) < 14 * q = 7 * D` is exactly `0 <= U_i/D < 7/2`.
Two distinct points must have some coordinate whose exact cyclic `L_inf`
distance is at least `1`, i.e. `p5Cyc (7*q) (x i) (y i) >= 2*q`. -/
def p5EvenRatPacking (q d : Nat) (P : List (Fin d → Nat)) : Prop :=
  P.Nodup ∧ (∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) ∧
    ∀ x ∈ P, ∀ y ∈ P, x ≠ y → ∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i)

/-! ## Basic cyclic-distance arithmetic -/

theorem p5Cyc_self (n a : Nat) : p5Cyc n a a = 0 := by
  unfold p5Cyc
  have h : a + n - a = n := by omega
  rw [h, Nat.mod_self]
  exact Nat.min_eq_left (Nat.zero_le n)

/-- Formula for the cyclic distance when `b <= a < n`. -/
theorem p5Cyc_eq_min_sub_of_le {n a b : Nat} (hn : 0 < n) (ha : a < n)
    (h : b ≤ a) : p5Cyc n a b = min (a - b) (n - (a - b)) := by
  unfold p5Cyc
  dsimp only
  have h1 : a + n - b = n + (a - b) := by omega
  rw [h1]
  have hx : a - b < n := by omega
  have hmod : (n + (a - b)) % n = a - b := by
    rw [Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]
    exact Nat.mod_eq_of_lt hx
  rw [hmod]

/-- Formula for the cyclic distance when `a < b < n`. -/
theorem p5Cyc_eq_min_sub_of_lt {n a b : Nat} (hn : 0 < n) (hb : b < n)
    (h : a < b) : p5Cyc n a b = min (b - a) (n - (b - a)) := by
  unfold p5Cyc
  dsimp only
  have h1 : a + n - b = n - (b - a) := by omega
  rw [h1]
  have hx : n - (b - a) < n := by omega
  have hmod : (n - (b - a)) % n = n - (b - a) := Nat.mod_eq_of_lt hx
  rw [hmod]
  have h2 : n - (n - (b - a)) = b - a := by omega
  rw [h2, Nat.min_comm]

/-- Symmetry of the cyclic distance. -/
theorem p5Cyc_comm {n a b : Nat} (hn : 0 < n) (ha : a < n) (hb : b < n) :
    p5Cyc n a b = p5Cyc n b a := by
  by_cases h : b ≤ a
  · by_cases hba : a = b
    · subst hba; rfl
    · have hlt : b < a := by omega
      rw [p5Cyc_eq_min_sub_of_le hn ha h, p5Cyc_eq_min_sub_of_lt hn ha hlt]
  · have hlt : a < b := by omega
    rw [p5Cyc_eq_min_sub_of_lt hn hb hlt, p5Cyc_eq_min_sub_of_le hn hb (by omega)]

/-- Upper bound: the cyclic distance never exceeds the ordinary absolute
difference of two representatives in `[0, n)`. -/
theorem p5Cyc_le_abs_sub {n a b : Nat} (hn : 0 < n) (ha : a < n) (hb : b < n) :
    p5Cyc n a b ≤ (if a ≤ b then b - a else a - b) := by
  by_cases hab : a ≤ b
  · rw [if_pos hab]
    by_cases heq : a = b
    · subst heq; rw [p5Cyc_self, Nat.sub_self]; exact Nat.le_refl 0
    · have hlt : a < b := by omega
      rw [p5Cyc_eq_min_sub_of_lt hn hb hlt]
      exact Nat.min_le_left _ _
  · rw [if_neg hab]
    have hlt : b < a := by omega
    rw [p5Cyc_eq_min_sub_of_le hn ha (by omega)]
    exact Nat.min_le_left _ _

/-- Upper bound: the cyclic distance never exceeds `n` minus the ordinary
absolute difference of two representatives in `[0, n)`. -/
theorem p5Cyc_le_sub_abs_sub {n a b : Nat} (hn : 0 < n) (ha : a < n) (hb : b < n) :
    p5Cyc n a b ≤ n - (if a ≤ b then b - a else a - b) := by
  by_cases hab : a ≤ b
  · rw [if_pos hab]
    by_cases heq : a = b
    · subst heq; rw [p5Cyc_self, Nat.sub_self]; exact Nat.zero_le n
    · have hlt : a < b := by omega
      rw [p5Cyc_eq_min_sub_of_lt hn hb hlt]
      exact Nat.min_le_right _ _
  · rw [if_neg hab]
    have hlt : b < a := by omega
    rw [p5Cyc_eq_min_sub_of_le hn ha (by omega)]
    exact Nat.min_le_right _ _

/-! ## The conversion from even-denominator rational points to torus points -/

/-- A rational point with numerator vector `x` and range bound `hx` is sent to
the torus point `(x i) / (2q)` represented as `(x i) : Fin (7q)`. -/
def p5EvenRatToPoint (q d : Nat) (x : Fin d → Nat)
    (hx : ∀ i, 2 * (x i) < 14 * q) : TorusPoint q d :=
  fun i => ⟨x i, by have := hx i; omega⟩

/-- Convert a whole list of numerator vectors at once, using the common range
proof. -/
def p5EvenRatToTorus (q d : Nat) (P : List (Fin d → Nat))
    (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) : List (TorusPoint q d) :=
  List.pmap (P := fun x : Fin d → Nat => ∀ i, 2 * (x i) < 14 * q)
    (fun x hx => p5EvenRatToPoint q d x hx) P h

theorem p5EvenRatToPoint_val (q d : Nat) (x : Fin d → Nat)
    (hx : ∀ i, 2 * (x i) < 14 * q) (i : Fin d) :
    (p5EvenRatToPoint q d x hx i).val = x i := rfl

/-- The conversion is injective on points. -/
theorem p5EvenRatToPoint_inj (q d : Nat) {x y : Fin d → Nat}
    (hx : ∀ i, 2 * (x i) < 14 * q) (hy : ∀ i, 2 * (y i) < 14 * q) :
    p5EvenRatToPoint q d x hx = p5EvenRatToPoint q d y hy ↔ x = y := by
  constructor
  · intro h
    funext i
    exact congrArg (fun z : Fin (7 * q) => z.val) (congrFun h i)
  · intro h
    subst h
    rfl

theorem p5EvenRatToTorus_mem (q d : Nat) (P : List (Fin d → Nat))
    (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) (X : TorusPoint q d) :
    X ∈ p5EvenRatToTorus q d P h ↔
      ∃ x, ∃ hx : x ∈ P, p5EvenRatToPoint q d x (h x hx) = X := by
  unfold p5EvenRatToTorus
  rw [List.mem_pmap]

theorem p5EvenRatToTorus_length (q d : Nat) (P : List (Fin d → Nat))
    (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) :
    (p5EvenRatToTorus q d P h).length = P.length := by
  unfold p5EvenRatToTorus
  exact List.length_pmap

/-- A generic `pmap`-`Nodup` criterion: if the dependent map is injective on the
list, it preserves and reflects `Nodup`. -/
theorem p5_pmap_nodup_iff {α β : Type} {p : α → Prop} {f : (a : α) → p a → β}
    {l : List α} (H : ∀ a ∈ l, p a)
    (hinj : ∀ (a b : α), a ∈ l → b ∈ l → ∀ (ha : p a) (hb : p b),
      f a ha = f b hb → a = b) :
    (List.pmap f l H).Nodup ↔ l.Nodup := by
  induction l with
  | nil =>
      rw [List.pmap_nil]
      exact iff_of_true List.nodup_nil List.nodup_nil
  | cons a as ih =>
      rw [List.pmap_cons, List.nodup_cons, List.nodup_cons]
      have hmem : f a (H a List.mem_cons_self) ∈
          List.pmap f as (fun b hb => H b (List.mem_cons_of_mem a hb)) ↔ a ∈ as := by
        rw [List.mem_pmap]
        constructor
        · rintro ⟨b, hb, heq⟩
          have hba := hinj b a (List.mem_cons_of_mem a hb) List.mem_cons_self
            (H b (List.mem_cons_of_mem a hb)) (H a List.mem_cons_self) heq
          subst hba
          exact hb
        · intro ha
          exact ⟨a, ha, rfl⟩
      have hnot : f a (H a List.mem_cons_self) ∉
          List.pmap f as (fun b hb => H b (List.mem_cons_of_mem a hb)) ↔ a ∉ as := by
        constructor
        · intro h ha
          exact h (hmem.mpr ha)
        · intro h ha
          exact h (hmem.mp ha)
      have hnod : (List.pmap f as
            (fun b hb => H b (List.mem_cons_of_mem a hb))).Nodup ↔ as.Nodup := by
        apply ih
        intro b c hb hc
        exact hinj b c (List.mem_cons_of_mem a hb) (List.mem_cons_of_mem a hc)
      rw [hnot, hnod]

theorem p5EvenRatToTorus_nodup (q d : Nat) (P : List (Fin d → Nat))
    (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) (hP : P.Nodup) :
    (p5EvenRatToTorus q d P h).Nodup := by
  unfold p5EvenRatToTorus
  rw [p5_pmap_nodup_iff h]
  · exact hP
  · intro a b ha hb pa pb heq
    exact (p5EvenRatToPoint_inj q d pa pb).mp heq

/-- A non-conflict condition in torus form is exactly the integer-inequality
separation condition for the numerators. -/
theorem p5EvenRatToTorus_sep (q d : Nat) (P : List (Fin d → Nat))
    (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) :
    (∀ X ∈ p5EvenRatToTorus q d P h, ∀ Y ∈ p5EvenRatToTorus q d P h,
        X ≠ Y → ¬ p5TorusConflict q d X Y) ↔
      (∀ x ∈ P, ∀ y ∈ P, x ≠ y → ∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i)) := by
  constructor
  · intro hsep x hx y hy hxy
    have hX : p5EvenRatToPoint q d x (h x hx) ∈ p5EvenRatToTorus q d P h := by
      rw [p5EvenRatToTorus_mem]
      exact ⟨x, hx, rfl⟩
    have hY : p5EvenRatToPoint q d y (h y hy) ∈ p5EvenRatToTorus q d P h := by
      rw [p5EvenRatToTorus_mem]
      exact ⟨y, hy, rfl⟩
    have hne : p5EvenRatToPoint q d x (h x hx) ≠ p5EvenRatToPoint q d y (h y hy) := by
      intro heq
      exact hxy ((p5EvenRatToPoint_inj q d (h x hx) (h y hy)).mp heq)
    have hnc := hsep _ hX _ hY hne
    unfold p5TorusConflict at hnc
    rw [Classical.not_forall] at hnc
    obtain ⟨i, hi⟩ := hnc
    exact ⟨i, Nat.le_of_not_lt hi⟩
  · intro hsep X hX Y hY hXY hconf
    rw [p5EvenRatToTorus_mem] at hX hY
    obtain ⟨x, hx, rfl⟩ := hX
    obtain ⟨y, hy, rfl⟩ := hY
    have hxy : x ≠ y := by
      intro heq
      apply hXY
      subst heq
      rfl
    obtain ⟨i, hi⟩ := hsep x hx y hy hxy
    exact Nat.not_le.mpr (hconf i) hi

/-- **Main interface theorem**: with the common range proof supplied, the exact
even-denominator rational packing predicate is equivalent to the canonical
integer-scaled torus packing predicate on the converted list. -/
theorem p5EvenRatPacking_iff_torusPacking (q d : Nat)
    (P : List (Fin d → Nat)) (h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q) :
    p5EvenRatPacking q d P ↔ p5TorusPacking q d (p5EvenRatToTorus q d P h) := by
  unfold p5EvenRatPacking p5TorusPacking
  constructor
  · rintro ⟨hnodup, hrange, hsep⟩
    exact ⟨p5EvenRatToTorus_nodup q d P h hnodup,
      (p5EvenRatToTorus_sep q d P h).mpr hsep⟩
  · rintro ⟨hnodup, hsep⟩
    refine ⟨?_, h, (p5EvenRatToTorus_sep q d P h).mp hsep⟩
    unfold p5EvenRatToTorus at hnodup
    exact (p5_pmap_nodup_iff h (by
      intro a b ha hb pa pb heq
      exact (p5EvenRatToPoint_inj q d pa pb).mp heq)).mp hnodup

/-- Range-free / existential form of the interface theorem: a list of natural
numerator vectors is an even-denominator rational packing iff there is a range
proof making its canonical torus image a torus packing. -/
theorem p5EvenRatPacking_iff_exists_torusPacking (q d : Nat)
    (P : List (Fin d → Nat)) :
    p5EvenRatPacking q d P ↔
      ∃ h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q,
        p5TorusPacking q d (p5EvenRatToTorus q d P h) := by
  constructor
  · intro hP
    exact ⟨hP.2.1, (p5EvenRatPacking_iff_torusPacking q d P hP.2.1).mp hP⟩
  · rintro ⟨h, ht⟩
    exact (p5EvenRatPacking_iff_torusPacking q d P h).mpr ht

/-- If a minimum of two naturals is below `k`, one of them is below `k`. -/
theorem p5_min_lt {x y k : Nat} (h : min x y < k) : x < k ∨ y < k := by
  by_cases hxy : x ≤ y
  · rw [Nat.min_eq_left hxy] at h
    exact Or.inl h
  · rw [Nat.min_eq_right (by omega)] at h
    exact Or.inr h

/-- Complete case analysis for `p5Cyc 7 a b < 2`: the two residues are equal,
differ by one cyclically, or are the opposite pair `{0, 6}`. -/
theorem p5Cyc7_lt_two_cases {a b : Nat} (ha : a < 7) (hb : b < 7)
    (h : p5Cyc 7 a b < 2) :
    a = b ∨ a + 1 = b ∨ b + 1 = a ∨ (a = 0 ∧ b = 6) ∨ (a = 6 ∧ b = 0) := by
  by_cases hba : b ≤ a
  · rw [p5Cyc_eq_min_sub_of_le (by omega : 0 < 7) ha hba] at h
    rcases p5_min_lt h with hlt | hlt
    · have : a = b ∨ b + 1 = a := by omega
      rcases this with h1 | h2
      · exact Or.inl h1
      · exact Or.inr (Or.inr (Or.inl h2))
    · have : a = 6 ∧ b = 0 := by omega
      exact Or.inr (Or.inr (Or.inr (Or.inr this)))
  · have hlt : a < b := by omega
    rw [p5Cyc_eq_min_sub_of_lt (by omega : 0 < 7) hb hlt] at h
    rcases p5_min_lt h with hlt2 | hlt2
    · have : a = b ∨ a + 1 = b := by omega
      rcases this with h1 | h2
      · exact Or.inl h1
      · exact Or.inr (Or.inl h2)
    · have : a = 0 ∧ b = 6 := by omega
      exact Or.inr (Or.inr (Or.inr (Or.inl this)))

/-- **Floor transfer (single coordinate)**: if the floor-divided residues are at
cyclic distance `< 2` in `Z/7`, then the original numerators at resolution `q`
are at cyclic distance `< 2q` in `Z/(7q)`.  Contrapositively, a packing at
resolution `q` descends to a `Z_7^d` packing by coordinatewise floor division. -/
theorem p5Cyc_floor_lt {q u v : Nat} (hq : 0 < q) (hu : u < 7 * q)
    (hv : v < 7 * q) (h : p5Cyc 7 (u / q) (v / q) < 2) :
    p5Cyc (7 * q) u v < 2 * q := by
  have ha7 : u / q < 7 := by
    have : u < q * 7 := by rw [Nat.mul_comm]; exact hu
    exact Nat.div_lt_of_lt_mul this
  have hb7 : v / q < 7 := by
    have : v < q * 7 := by rw [Nat.mul_comm]; exact hv
    exact Nat.div_lt_of_lt_mul this
  have hq7 : 0 < 7 * q := by omega
  have hu' : q * (u / q) + u % q = u := Nat.div_add_mod u q
  have hv' : q * (v / q) + v % q = v := Nat.div_add_mod v q
  have hr : u % q < q := Nat.mod_lt u hq
  have hs : v % q < q := Nat.mod_lt v hq
  rcases p5Cyc7_lt_two_cases ha7 hb7 h with heq | h1 | h2 | h3 | h4
  · -- a = b
    rw [heq] at hu'
    by_cases hvu : v ≤ u
    · rw [p5Cyc_eq_min_sub_of_le hq7 hu hvu]
      have hb : u - v < 2 * q := by omega
      exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) hb
    · have huv : u < v := by omega
      rw [p5Cyc_eq_min_sub_of_lt hq7 hv huv]
      have hb : v - u < 2 * q := by omega
      exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) hb
  · -- a + 1 = b
    rw [← h1] at hv'
    rw [Nat.mul_add, Nat.mul_one] at hv'
    have huv : u < v := by omega
    rw [p5Cyc_eq_min_sub_of_lt hq7 hv huv]
    have hb : v - u < 2 * q := by omega
    exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) hb
  · -- b + 1 = a
    rw [← h2] at hu'
    rw [Nat.mul_add, Nat.mul_one] at hu'
    have hvu : v ≤ u := by omega
    rw [p5Cyc_eq_min_sub_of_le hq7 hu hvu]
    have hb : u - v < 2 * q := by omega
    exact Nat.lt_of_le_of_lt (Nat.min_le_left _ _) hb
  · -- a = 0, b = 6
    obtain ⟨ha0, hb6⟩ := h3
    rw [ha0] at hu'
    rw [hb6] at hv'
    simp only [Nat.mul_zero, Nat.zero_add] at hu'
    have huv : u < v := by omega
    rw [p5Cyc_eq_min_sub_of_lt hq7 hv huv]
    have hb : 7 * q - (v - u) < 2 * q := by omega
    exact Nat.lt_of_le_of_lt (Nat.min_le_right _ _) hb
  · -- a = 6, b = 0
    obtain ⟨ha6, hb0⟩ := h4
    rw [ha6] at hu'
    rw [hb0] at hv'
    simp only [Nat.mul_zero, Nat.zero_add] at hv'
    have hvu : v ≤ u := by omega
    rw [p5Cyc_eq_min_sub_of_le hq7 hu hvu]
    have hb : 7 * q - (u - v) < 2 * q := by omega
    exact Nat.lt_of_le_of_lt (Nat.min_le_right _ _) hb

/-- Coordinatewise floor map from the even-denominator numerator list to a
`Z_7^d` point. -/
def p5NumToZ7Point (q d : Nat) (_hq : 0 < q) (x : Fin d → Nat)
    (hx : ∀ i, 2 * (x i) < 14 * q) : Z7Point d :=
  fun i => ⟨x i / q, by
    have h1 := hx i
    have h2 : x i < q * 7 := by rw [Nat.mul_comm]; omega
    exact Nat.div_lt_of_lt_mul h2⟩

theorem p5NumToZ7Point_val (q d : Nat) (hq : 0 < q) (x : Fin d → Nat)
    (hx : ∀ i, 2 * (x i) < 14 * q) (i : Fin d) :
    (p5NumToZ7Point q d hq x hx i).val = x i / q := rfl

/-- **Floor transfer to discrete `Z_7^d` packing**: every even-denominator
rational packing of length `M` at resolution `q > 0` yields a `Z_7^d` packing
of the same length, via coordinatewise floor division `(x i) / q`. -/
theorem p5EvenRatPacking_exists_z7 (q d : Nat) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    ∃ T : List (Z7Point d), p5Z7Packing d T ∧ T.length = P.length := by
  let h : ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q := hP.2.1
  let T : List (Z7Point d) :=
    List.pmap (P := fun x : Fin d → Nat => ∀ i, 2 * (x i) < 14 * q)
      (fun x hx => p5NumToZ7Point q d hq x hx) P h
  refine ⟨T, ?_, ?_⟩
  · constructor
    · -- `Nodup` descends because the floor map is injective on the packing.
      have hinj : ∀ a b, a ∈ P → b ∈ P →
          ∀ (pa : ∀ i, 2 * (a i) < 14 * q) (pb : ∀ i, 2 * (b i) < 14 * q),
            p5NumToZ7Point q d hq a pa = p5NumToZ7Point q d hq b pb → a = b := by
        intro a b ha hb pa pb heq
        by_cases hab : a = b
        · exact hab
        · exfalso
          obtain ⟨i, hi⟩ := hP.2.2 a ha b hb hab
          have hiEq : a i / q = b i / q := by
            have hv := congrArg (fun z : Z7Point d => (z i).val) heq
            rw [p5NumToZ7Point_val, p5NumToZ7Point_val] at hv
            exact hv
          have h0 : p5Cyc 7 (a i / q) (b i / q) < 2 := by
            rw [hiEq, p5Cyc_self]
            omega
          have hlt := p5Cyc_floor_lt hq (by have := pa i; omega)
            (by have := pb i; omega) h0
          omega
      unfold T
      exact (p5_pmap_nodup_iff h hinj).mpr hP.1
    · -- pairwise non-conflict follows from the contrapositive floor transfer
      intro X hX Y hY hXY hconf
      have hX' : X ∈ T := hX
      have hY' : Y ∈ T := hY
      unfold T at hX' hY'
      rw [List.mem_pmap] at hX' hY'
      obtain ⟨x, hx, rfl⟩ := hX'
      obtain ⟨y, hy, rfl⟩ := hY'
      have hxy : x ≠ y := by
        intro heq
        apply hXY
        subst heq
        rfl
      obtain ⟨i, hi⟩ := hP.2.2 x hx y hy hxy
      have h0 : p5Cyc 7 (x i / q) (y i / q) < 2 := hconf i
      have hlt := p5Cyc_floor_lt hq (by have := h x hx i; omega)
        (by have := h y hy i; omega) h0
      omega
  · unfold T
    rw [List.length_pmap]

/-! ## Denominator scaling -/

/-- The cyclic distance on `Z/(k n)` of the scaled representatives `k a, k b`
is exactly `k` times the cyclic distance on `Z/n`. -/
theorem p5Cyc_mul {k n a b : Nat} (hk : 0 < k) (hn : 0 < n) :
    p5Cyc (k * n) (k * a) (k * b) = k * p5Cyc n a b := by
  unfold p5Cyc
  dsimp only
  have hmul : k * a + k * n - k * b = k * (a + n - b) := by
    by_cases hb : b ≤ a + n
    · rw [← Nat.mul_add, Nat.mul_sub_left_distrib]
    · have hzero : a + n - b = 0 := Nat.sub_eq_zero_of_le (by omega)
      rw [hzero, Nat.mul_zero]
      have hlt : k * (a + n) < k * b :=
        Nat.mul_lt_mul_of_pos_left (by omega) hk
      rw [Nat.mul_add] at hlt
      exact Nat.sub_eq_zero_of_le (Nat.le_of_lt hlt)
  rw [hmul, Nat.mul_mod_mul_left]
  have hd : (a + n - b) % n < n := Nat.mod_lt _ hn
  have hsub : k * n - k * ((a + n - b) % n) = k * (n - (a + n - b) % n) := by
    rw [Nat.mul_sub_left_distrib]
  rw [hsub, Nat.mul_min_mul_left]

/-- **Denominator scaling**: multiplying all numerators by `k > 0` and replacing
`q` by `k*q` (denominator `D = 2q` replaced by `k*D = 2(kq)`) preserves the exact
even-denominator packing predicate. -/
theorem p5EvenRatPacking_scale (k q d : Nat) (hk : 0 < k) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    p5EvenRatPacking (k * q) d (P.map (fun x i => k * x i)) ∧
      (P.map (fun x i => k * x i)).length = P.length := by
  let f : (Fin d → Nat) → (Fin d → Nat) := fun x i => k * x i
  have hnod : (P.map f).Nodup := by
    refine List.Pairwise.map f ?_ hP.1
    intro a b hne hfeq
    exact hne (funext fun i => Nat.mul_left_cancel hk (congrFun hfeq i))
  have hrange : ∀ x ∈ P.map f, ∀ i, 2 * (x i) < 14 * (k * q) := by
    intro x hx i
    rw [List.mem_map] at hx
    obtain ⟨y, hy, rfl⟩ := hx
    change 2 * (k * y i) < 14 * (k * q)
    have hh := hP.2.1 y hy i
    rw [Nat.mul_comm k (y i), ← Nat.mul_assoc 2 (y i) k,
      Nat.mul_comm k q, ← Nat.mul_assoc 14 q k]
    exact Nat.mul_lt_mul_of_pos_right hh hk
  have hsep : ∀ x ∈ P.map f, ∀ y ∈ P.map f, x ≠ y →
      ∃ i, 2 * (k * q) ≤ p5Cyc (7 * (k * q)) (x i) (y i) := by
    intro x hx y hy hxy
    rw [List.mem_map] at hx hy
    obtain ⟨a, ha, rfl⟩ := hx
    obtain ⟨b, hb, rfl⟩ := hy
    have hab : a ≠ b := by
      intro heq
      apply hxy
      subst heq
      rfl
    obtain ⟨i, hi⟩ := hP.2.2 a ha b hb hab
    refine ⟨i, ?_⟩
    change 2 * (k * q) ≤ p5Cyc (7 * (k * q)) (k * a i) (k * b i)
    have h1 : 7 * (k * q) = k * (7 * q) := by
      rw [Nat.mul_comm 7 (k * q), Nat.mul_assoc k q 7, Nat.mul_comm q 7]
    have hmul : p5Cyc (7 * (k * q)) (k * a i) (k * b i)
        = k * p5Cyc (7 * q) (a i) (b i) := by
      rw [h1]
      exact p5Cyc_mul hk (by omega : 0 < 7 * q)
    have hrw : 2 * (k * q) = k * (2 * q) := by
      rw [Nat.mul_comm 2 (k * q), Nat.mul_assoc k q 2, Nat.mul_comm q 2]
    rw [hmul, hrw]
    exact Nat.mul_le_mul_left k hi
  refine ⟨⟨?_, hrange, hsep⟩, ?_⟩
  · exact hnod
  · exact List.length_map f

/-- **Double the denominator**: an exact rational packing with denominator
`D = 2q` is re-expressed with denominator `2D = 4q` by doubling every integer
numerator. -/
theorem p5RatPacking_denom_double (q d : Nat) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    p5EvenRatPacking (2 * q) d (P.map (fun x i => 2 * x i)) :=
  (p5EvenRatPacking_scale 2 q d (by omega) hq P hP).1

theorem p5RatPacking_denom_double_length (q d : Nat) (hq : 0 < q)
    (P : List (Fin d → Nat)) (hP : p5EvenRatPacking q d P) :
    (P.map (fun x i => 2 * x i)).length = P.length :=
  (p5EvenRatPacking_scale 2 q d (by omega) hq P hP).2

/-! ## A computable checker for the concrete examples

`Init` has no `DecidableEq` instance for function types such as
`Fin d → Nat`, so the propositions above are not directly `Decidable` as a
whole.  We mirror them with a Boolean checker that compares coordinates through
`List.finRange d`, and prove the checker is sound and complete. -/

def p5VecEqB (d : Nat) (x y : Fin d → Nat) : Bool :=
  (List.finRange d).all (fun i => x i == y i)

def p5VecRangeB (q d : Nat) (x : Fin d → Nat) : Bool :=
  (List.finRange d).all (fun i => decide (2 * x i < 14 * q))

def p5SepB (q d : Nat) (x y : Fin d → Nat) : Bool :=
  (List.finRange d).any (fun i => decide (2 * q ≤ p5Cyc (7 * q) (x i) (y i)))

def p5NodupB (d : Nat) : List (Fin d → Nat) → Bool
  | [] => true
  | x :: xs => !(xs.any (fun y => p5VecEqB d x y)) && p5NodupB d xs

def p5RangeAllB (q d : Nat) : List (Fin d → Nat) → Bool
  | [] => true
  | x :: xs => p5VecRangeB q d x && p5RangeAllB q d xs

def p5PairsB (q d : Nat) : List (Fin d → Nat) → Bool
  | [] => true
  | x :: xs =>
      (xs.all (fun y => p5VecEqB d x y ||
        (p5SepB q d x y && p5SepB q d y x))) && p5PairsB q d xs

def p5EvenRatPackingB (q d : Nat) (P : List (Fin d → Nat)) : Bool :=
  p5NodupB d P && p5RangeAllB q d P && p5PairsB q d P

theorem p5VecEqB_spec (d : Nat) (x y : Fin d → Nat) :
    p5VecEqB d x y = true ↔ x = y := by
  unfold p5VecEqB
  rw [List.all_eq_true]
  constructor
  · intro h
    funext i
    exact (beq_iff_eq).mp (h i (List.mem_finRange i))
  · intro h i _
    exact (beq_iff_eq).mpr (congrFun h i)

theorem p5VecRangeB_spec (q d : Nat) (x : Fin d → Nat) :
    p5VecRangeB q d x = true ↔ ∀ i, 2 * (x i) < 14 * q := by
  unfold p5VecRangeB
  rw [List.all_eq_true]
  constructor
  · intro h i
    have hh := h i (List.mem_finRange i)
    rwa [decide_eq_true_eq] at hh
  · intro h i _
    rw [decide_eq_true_eq]
    exact h i

theorem p5SepB_spec (q d : Nat) (x y : Fin d → Nat) :
    p5SepB q d x y = true ↔ ∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i) := by
  unfold p5SepB
  rw [List.any_eq_true]
  constructor
  · rintro ⟨i, _, hi⟩
    rw [decide_eq_true_eq] at hi
    exact ⟨i, hi⟩
  · rintro ⟨i, hi⟩
    refine ⟨i, List.mem_finRange i, ?_⟩
    rw [decide_eq_true_eq]
    exact hi

theorem p5NodupB_spec (d : Nat) (P : List (Fin d → Nat)) :
    p5NodupB d P = true ↔ P.Nodup := by
  induction P with
  | nil => simp [p5NodupB, List.nodup_nil]
  | cons x xs ih =>
      simp only [p5NodupB]
      rw [Bool.and_eq_true, Bool.not_eq_true', List.any_eq_false, ih]
      simp only [Bool.not_eq_true]
      -- goal: (∀ y ∈ xs, p5VecEqB d x y = false) ∧ xs.Nodup ↔ (x :: xs).Nodup
      rw [List.nodup_cons]
      have hmem : ∀ y ∈ xs, p5VecEqB d x y = false ↔ x ≠ y := by
        intro y hy
        rw [Bool.eq_false_iff]
        constructor
        · intro h heq
          exact h ((p5VecEqB_spec d x y).mpr heq)
        · intro h heq2
          exact h ((p5VecEqB_spec d x y).mp heq2)
      have hnot : (∀ y ∈ xs, p5VecEqB d x y = false) ↔ x ∉ xs := by
        constructor
        · intro h hx
          have hh : p5VecEqB d x x = false := h x hx
          have ht : p5VecEqB d x x = true := (p5VecEqB_spec d x x).mpr rfl
          rw [ht] at hh
          exact Bool.noConfusion hh
        · intro h y hy
          exact (hmem y hy).mpr (fun heq => h (by rw [heq]; exact hy))
      constructor
      · rintro ⟨h1, h2⟩
        exact ⟨hnot.mp h1, h2⟩
      · rintro ⟨h1, h2⟩
        exact ⟨hnot.mpr h1, h2⟩

theorem p5RangeAllB_spec (q d : Nat) (P : List (Fin d → Nat)) :
    p5RangeAllB q d P = true ↔ ∀ x ∈ P, ∀ i, 2 * (x i) < 14 * q := by
  induction P with
  | nil => simp [p5RangeAllB]
  | cons x xs ih =>
      simp only [p5RangeAllB]
      rw [Bool.and_eq_true, p5VecRangeB_spec, ih]
      constructor
      · rintro ⟨hx, hxs⟩ y hy
        rw [List.mem_cons] at hy
        rcases hy with rfl | hy
        · exact hx
        · exact hxs y hy
      · intro h
        exact ⟨h x List.mem_cons_self,
          fun y hy => h y (List.mem_cons_of_mem x hy)⟩

theorem p5PairStepB_spec (q d : Nat) (x y : Fin d → Nat) :
    (p5VecEqB d x y || (p5SepB q d x y && p5SepB q d y x)) = true ↔
      (x = y ∨ ((∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i)) ∧
        (∃ i, 2 * q ≤ p5Cyc (7 * q) (y i) (x i)))) := by
  rw [Bool.or_eq_true, Bool.and_eq_true, p5VecEqB_spec, p5SepB_spec, p5SepB_spec]

theorem p5PairsB_spec (q d : Nat) (P : List (Fin d → Nat)) :
    p5PairsB q d P = true ↔
      ∀ x ∈ P, ∀ y ∈ P, x ≠ y → ∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i) := by
  induction P with
  | nil => simp [p5PairsB]
  | cons x xs ih =>
      simp only [p5PairsB]
      rw [Bool.and_eq_true, List.all_eq_true, ih]
      have hstep : (∀ y, y ∈ xs →
          (p5VecEqB d x y || (p5SepB q d x y && p5SepB q d y x)) = true) ↔
          ∀ y ∈ xs, x = y ∨
            ((∃ i, 2 * q ≤ p5Cyc (7 * q) (x i) (y i)) ∧
              (∃ i, 2 * q ≤ p5Cyc (7 * q) (y i) (x i))) := by
        constructor
        · intro h y hy
          exact (p5PairStepB_spec q d x y).mp (h y hy)
        · intro h y hy
          exact (p5PairStepB_spec q d x y).mpr (h y hy)
      rw [hstep]
      constructor
      · rintro ⟨hst, hxs⟩ a ha b hb hab
        rw [List.mem_cons] at ha hb
        rcases ha with rfl | ha
        · rcases hb with rfl | hb
          · exact absurd rfl hab
          · rcases hst b hb with heq | ⟨h1, _⟩
            · exact absurd heq hab
            · exact h1
        · rcases hb with rfl | hb
          · rcases hst a ha with heq | ⟨_, h2⟩
            · exact absurd heq.symm hab
            · exact h2
          · exact hxs a ha b hb hab
      · intro h
        constructor
        · intro y hy
          by_cases heq : x = y
          · exact Or.inl heq
          · exact Or.inr ⟨h x List.mem_cons_self y (List.mem_cons_of_mem x hy) heq,
              h y (List.mem_cons_of_mem x hy) x List.mem_cons_self
                (fun h' => heq h'.symm)⟩
        · intro a ha b hb hab
          exact h a (List.mem_cons_of_mem x ha) b (List.mem_cons_of_mem x hb) hab

theorem p5EvenRatPackingB_spec (q d : Nat) (P : List (Fin d → Nat)) :
    p5EvenRatPackingB q d P = true ↔ p5EvenRatPacking q d P := by
  unfold p5EvenRatPackingB p5EvenRatPacking
  rw [Bool.and_eq_true, Bool.and_eq_true, p5NodupB_spec, p5RangeAllB_spec, p5PairsB_spec]
  exact and_assoc

/-! ## Concrete passing and failing examples -/

/-- `q = 2`, `d = 2`: numerators `(0,0)` and `(4,4)` represent the rational
torus points `(0,0)` and `(1,1)`, whose cyclic `L_inf` distance is `1`. -/
def p5ExampleZero : Fin 2 → Nat := fun _ => 0
def p5ExampleFour : Fin 2 → Nat := fun _ => 4
def p5ExampleThree : Fin 2 → Nat := fun _ => 3

def p5PassExample : List (Fin 2 → Nat) := [p5ExampleZero, p5ExampleFour]

/-- `q = 2`, `d = 2`: numerators `(0,0)` and `(3,3)` represent `(0,0)` and
`(3/4,3/4)`, whose cyclic distance is `3/4 < 1`; this is a near-conflict. -/
def p5FailExample : List (Fin 2 → Nat) := [p5ExampleZero, p5ExampleThree]

#eval p5EvenRatPackingB 2 2 p5PassExample
#eval p5EvenRatPackingB 2 2 p5FailExample

theorem p5EvenRatPackingB_pass : p5EvenRatPackingB 2 2 p5PassExample = true := by
  decide

theorem p5EvenRatPackingB_fail : p5EvenRatPackingB 2 2 p5FailExample = false := by
  decide

/-- The small concrete passing example, kernel checked through
`p5EvenRatPackingB_spec` and `decide`. -/
theorem p5EvenRatPacking_pass_example :
    p5EvenRatPacking 2 2 p5PassExample := by
  rw [← p5EvenRatPackingB_spec]
  decide

/-- The small concrete failing example (distance `3/4 < 1` in every
coordinate), kernel checked. -/
theorem p5EvenRatPacking_fail_example :
    ¬ p5EvenRatPacking 2 2 p5FailExample := by
  rw [← p5EvenRatPackingB_spec]
  decide

end Pod5

#print axioms Pod5.p5Cyc_self
#print axioms Pod5.p5Cyc_eq_min_sub_of_le
#print axioms Pod5.p5Cyc_eq_min_sub_of_lt
#print axioms Pod5.p5Cyc_comm
#print axioms Pod5.p5Cyc_le_abs_sub
#print axioms Pod5.p5Cyc_le_sub_abs_sub
#print axioms Pod5.p5EvenRatToPoint_val
#print axioms Pod5.p5EvenRatToPoint_inj
#print axioms Pod5.p5EvenRatToTorus_mem
#print axioms Pod5.p5EvenRatToTorus_length
#print axioms Pod5.p5_pmap_nodup_iff
#print axioms Pod5.p5EvenRatToTorus_nodup
#print axioms Pod5.p5EvenRatToTorus_sep
#print axioms Pod5.p5EvenRatPacking_iff_torusPacking
#print axioms Pod5.p5EvenRatPacking_iff_exists_torusPacking
#print axioms Pod5.p5_min_lt
#print axioms Pod5.p5Cyc7_lt_two_cases
#print axioms Pod5.p5Cyc_floor_lt
#print axioms Pod5.p5NumToZ7Point_val
#print axioms Pod5.p5EvenRatPacking_exists_z7
#print axioms Pod5.p5Cyc_mul
#print axioms Pod5.p5EvenRatPacking_scale
#print axioms Pod5.p5RatPacking_denom_double
#print axioms Pod5.p5RatPacking_denom_double_length
#print axioms Pod5.p5VecEqB_spec
#print axioms Pod5.p5VecRangeB_spec
#print axioms Pod5.p5SepB_spec
#print axioms Pod5.p5NodupB_spec
#print axioms Pod5.p5RangeAllB_spec
#print axioms Pod5.p5PairStepB_spec
#print axioms Pod5.p5PairsB_spec
#print axioms Pod5.p5EvenRatPackingB_spec
#print axioms Pod5.p5EvenRatPackingB_pass
#print axioms Pod5.p5EvenRatPackingB_fail
#print axioms Pod5.p5EvenRatPacking_pass_example
#print axioms Pod5.p5EvenRatPacking_fail_example

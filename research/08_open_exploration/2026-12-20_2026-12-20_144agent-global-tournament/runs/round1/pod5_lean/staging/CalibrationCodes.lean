/-
  CalibrationCodes.lean
  Standalone pure Lean 4.32.2 (core/Init only, zero external imports, zero sorry).

  Kernel-verifies (via `decide` — NOT `native_decide`):
    1. Exact zero-conflict independence, pairwise distinctness, and exact cardinality for:
       - C_5^1  (size 2)   : [0, 2]
       - C_5^2  (size 5)   : [(t, 2t mod 5) | t ∈ Fin 5]
       - C_5^4  (size 25)  : nonlinear keyed-flat code matching scripts/calibration_suite.py
                             `c5_nonlinear_keyed_flat_4d()`
                             (u, 2u mod 5, (v + u^2) mod 5, 2v mod 5) for u, v ∈ Fin 5
       - C_7^1  (size 3)   : [0, 2, 4]
       - C_7^2  (size 10)  : [(0,0), (0,2), (1,4), (2,0), (2,2), (3,4), (4,1), (4,6), (5,3), (6,5)]
    2. Exact equivalence between the fast Bool kernel checker and the standard Prop-level
       strong-product cycle independence definition (using `cycleAdj n a b`).
    3. Exact non-linearity and non-affinity of the C_5^4 keyed-flat code over Z_5^4
       (witnesses `a, b ∈ C` with `a + b ∉ C` and `a, b, c ∈ C` with `a + b - c ∉ C`).
    4. Exact finite optimality upper bounds (pure Init, zero axioms):
       - For any independent set L in C_n^1: 2 * L.length ≤ n
         (hence α(C_5^1) ≤ 2 and α(C_7^1) ≤ 3, matching sizes 2 and 3).
       - For any odd n ≥ 3 and any independent set L in C_n^2: 4 * L.length ≤ n * (n - 1)
         (1-D row parity defect; hence α(C_5^2) ≤ 5 and α(C_7^2) ≤ 10, matching sizes 5 and 10).
-/

namespace CalibrationCodes

/-! ## 1. Cycle distance, adjacency, and strong-product conflict relations -/

/-- Cyclic distance between two vertices modulo `n`. -/
def cycleDist (n a b : Nat) : Nat :=
  let d1 := (a + n - b % n) % n
  let d2 := (b + n - a % n) % n
  min d1 d2

/-- Standard undirected cycle adjacency on `Fin n` (valid for `n ≥ 3`). -/
def cycleAdj {n : Nat} (a b : Fin n) : Prop :=
  (a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val

/-- Closed adjacency in `C_n`: equal or adjacent on the cycle. -/
def closedAdj {n : Nat} (a b : Fin n) : Prop :=
  a = b ∨ cycleAdj a b

/-- Bool test for two coordinates in `Fin n` being strictly non-adjacent and distinct
    (i.e. cyclic distance ≥ 2). -/
def farApartB {n : Nat} (a b : Fin n) : Bool :=
  decide (cycleDist n a.val b.val ≥ 2)

/-- Prop-level separation: cyclic distance ≥ 2. -/
def farApart {n : Nat} (a b : Fin n) : Prop :=
  cycleDist n a.val b.val ≥ 2

/-- Equivalence between `cycleDist ≥ 2` and `¬ closedAdj` for `Fin n` (n ≥ 3). -/
theorem farApart_iff_not_closedAdj {n : Nat} (hn : n ≥ 3) (a b : Fin n) :
    farApart a b ↔ ¬ closedAdj a b := by
  unfold farApart cycleDist closedAdj cycleAdj
  dsimp only
  have ha : a.val < n := a.isLt
  have hb : b.val < n := b.isLt
  rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb]
  constructor
  · intro hdist hcl
    rcases hcl with rfl | h1 | h2
    · have : min ((a.val + n - a.val) % n) ((a.val + n - a.val) % n) = 0 := by
        have hsub : a.val + n - a.val = n := by omega
        rw [hsub, Nat.mod_self, Nat.min_self]
      omega
    · have hsub : b.val = (a.val + 1) % n := h1.symm
      by_cases hwrap : a.val + 1 < n
      · have hbv : b.val = a.val + 1 := by
          rw [hsub, Nat.mod_eq_of_lt hwrap]
        have hd2 : (b.val + n - a.val) % n = 1 := by
          have : b.val + n - a.val = n + 1 := by omega
          rw [this, show n + 1 = 1 + n by omega, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
        rw [hd2] at hdist
        exact absurd hdist (by omega)
      · have hav : a.val = n - 1 := by omega
        have hbv : b.val = 0 := by
          rw [hsub, show a.val + 1 = n by omega, Nat.mod_self]
        have hd2 : (b.val + n - a.val) % n = 1 := by
          have : b.val + n - a.val = 1 := by omega
          rw [this, Nat.mod_eq_of_lt (by omega)]
        rw [hd2] at hdist
        exact absurd hdist (by omega)
    · have hsub : a.val = (b.val + 1) % n := h2.symm
      by_cases hwrap : b.val + 1 < n
      · have hav : a.val = b.val + 1 := by
          rw [hsub, Nat.mod_eq_of_lt hwrap]
        have hd1 : (a.val + n - b.val) % n = 1 := by
          have : a.val + n - b.val = n + 1 := by omega
          rw [this, show n + 1 = 1 + n by omega, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
        rw [hd1] at hdist
        exact absurd hdist (by omega)
      · have hbv : b.val = n - 1 := by omega
        have hav : a.val = 0 := by
          rw [hsub, show b.val + 1 = n by omega, Nat.mod_self]
        have hd1 : (a.val + n - b.val) % n = 1 := by
          have : a.val + n - b.val = 1 := by omega
          rw [this, Nat.mod_eq_of_lt (by omega)]
        rw [hd1] at hdist
        exact absurd hdist (by omega)
  · intro hncl
    have hne : a.val ≠ b.val := fun heq => hncl (Or.inl (Fin.ext heq))
    have hne1 : (a.val + 1) % n ≠ b.val := fun h => hncl (Or.inr (Or.inl h))
    have hne2 : (b.val + 1) % n ≠ a.val := fun h => hncl (Or.inr (Or.inr h))
    have hd1 : (a.val + n - b.val) % n ≥ 2 := by
      by_cases hlt : b.val < a.val
      · have heq : (a.val + n - b.val) % n = a.val - b.val := by
          have : a.val + n - b.val = (a.val - b.val) + n := by omega
          rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
        rw [heq]
        by_cases h1 : a.val - b.val = 1
        · exfalso; apply hne2
          rw [show b.val + 1 = a.val by omega, Nat.mod_eq_of_lt ha]
        · omega
      · have hgt : a.val < b.val := by omega
        have heq : (a.val + n - b.val) % n = a.val + n - b.val :=
          Nat.mod_eq_of_lt (by omega)
        rw [heq]
        by_cases h1 : a.val + n - b.val = 1
        · exfalso; apply hne2
          rw [show b.val + 1 = n by omega, Nat.mod_self]
          omega
        · omega
    have hd2 : (b.val + n - a.val) % n ≥ 2 := by
      by_cases hlt : a.val < b.val
      · have heq : (b.val + n - a.val) % n = b.val - a.val := by
          have : b.val + n - a.val = (b.val - a.val) + n := by omega
          rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
        rw [heq]
        by_cases h1 : b.val - a.val = 1
        · exfalso; apply hne1
          rw [show a.val + 1 = b.val by omega, Nat.mod_eq_of_lt hb]
        · omega
      · have hgt : b.val < a.val := by omega
        have heq : (b.val + n - a.val) % n = b.val + n - a.val :=
          Nat.mod_eq_of_lt (by omega)
        rw [heq]
        by_cases h1 : b.val + n - a.val = 1
        · exfalso; apply hne1
          rw [show a.val + 1 = n by omega, Nat.mod_self]
          omega
        · omega
    exact Nat.le_min.mpr ⟨hd1, hd2⟩

/-- Strong-product vertex types for dimensions 1, 2, 4. -/
abbrev V1 (n : Nat) := Fin n
abbrev V2 (n : Nat) := Fin n × Fin n
abbrev V4 (n : Nat) := Fin n × Fin n × Fin n × Fin n

/-- Strong-product non-conflict (distinct and non-adjacent in `C_n^{⊠ d}`). -/
def nc1 {n : Nat} (a b : V1 n) : Prop :=
  ¬ closedAdj a b

def nc2 {n : Nat} (a b : V2 n) : Prop :=
  ¬ (closedAdj a.1 b.1 ∧ closedAdj a.2 b.2)

def nc4 {n : Nat} (a b : V4 n) : Prop :=
  ¬ (closedAdj a.1 b.1 ∧ closedAdj a.2.1 b.2.1 ∧
     closedAdj a.2.2.1 b.2.2.1 ∧ closedAdj a.2.2.2 b.2.2.2)

/-- Fast Bool checkers for non-conflict (using cyclic distance ≥ 2). -/
def nc1B {n : Nat} (a b : V1 n) : Bool :=
  farApartB a b

def nc2B {n : Nat} (a b : V2 n) : Bool :=
  farApartB a.1 b.1 || farApartB a.2 b.2

def nc4B {n : Nat} (a b : V4 n) : Bool :=
  farApartB a.1 b.1 || farApartB a.2.1 b.2.1 ||
  farApartB a.2.2.1 b.2.2.1 || farApartB a.2.2.2 b.2.2.2

/-- Soundness of fast Bool checkers relative to Prop-level strong-product non-conflict. -/
theorem nc1_of_nc1B {n : Nat} (hn : n ≥ 3) {a b : V1 n} (h : nc1B a b = true) :
    a ≠ b ∧ nc1 a b := by
  have hf : farApart a b := by
    simpa [nc1B, farApartB, farApart] using h
  have hnc : ¬ closedAdj a b := (farApart_iff_not_closedAdj hn a b).mp hf
  exact ⟨fun heq => hnc (Or.inl heq), hnc⟩

theorem nc2_of_nc2B {n : Nat} (hn : n ≥ 3) {a b : V2 n} (h : nc2B a b = true) :
    a ≠ b ∧ nc2 a b := by
  simp only [nc2B, Bool.or_eq_true] at h
  have hnc : nc2 a b := by
    intro ⟨h1, h2⟩
    rcases h with hb1 | hb2
    · exact (farApart_iff_not_closedAdj hn a.1 b.1).mp (by simpa [farApartB, farApart] using hb1) h1
    · exact (farApart_iff_not_closedAdj hn a.2 b.2).mp (by simpa [farApartB, farApart] using hb2) h2
  refine ⟨?_, hnc⟩
  intro heq; subst heq
  exact hnc ⟨Or.inl rfl, Or.inl rfl⟩

theorem nc4_of_nc4B {n : Nat} (hn : n ≥ 3) {a b : V4 n} (h : nc4B a b = true) :
    a ≠ b ∧ nc4 a b := by
  simp only [nc4B, Bool.or_eq_true] at h
  have hnc : nc4 a b := by
    intro ⟨h1, h2, h3, h4⟩
    rcases h with ((hb1 | hb2) | hb3) | hb4
    · exact (farApart_iff_not_closedAdj hn a.1 b.1).mp (by simpa [farApartB, farApart] using hb1) h1
    · exact (farApart_iff_not_closedAdj hn a.2.1 b.2.1).mp (by simpa [farApartB, farApart] using hb2) h2
    · exact (farApart_iff_not_closedAdj hn a.2.2.1 b.2.2.1).mp (by simpa [farApartB, farApart] using hb3) h3
    · exact (farApart_iff_not_closedAdj hn a.2.2.2 b.2.2.2).mp (by simpa [farApartB, farApart] using hb4) h4
  refine ⟨?_, hnc⟩
  intro heq; subst heq
  exact hnc ⟨Or.inl rfl, Or.inl rfl, Or.inl rfl, Or.inl rfl⟩

/-! ## 2. Fast generic pairwise Bool checker and soundness bridge -/

/-- Returns `true` iff `r x y = true` for all distinct positions `i < j` in the list. -/
def pairwiseB {α : Type} (r : α → α → Bool) : List α → Bool
  | [] => true
  | x :: xs => xs.all (fun y => r x y) && pairwiseB r xs

/-- Soundness: `pairwiseB r L = true` yields `List.Pairwise (fun x y => r x y = true) L`. -/
theorem pairwise_of_pairwiseB {α : Type} {r : α → α → Bool} {L : List α}
    (h : pairwiseB r L = true) : List.Pairwise (fun x y => r x y = true) L := by
  induction L with
  | nil => exact List.Pairwise.nil
  | cons x xs ih =>
    simp only [pairwiseB, Bool.and_eq_true, List.all_eq_true] at h
    exact List.Pairwise.cons h.1 (ih h.2)

/-- A list is a valid zero-conflict independent set for symmetric relation `nc` iff
    it has no duplicates and every pair of distinct entries satisfies `nc`. -/
def IsIndepCode {α : Type} (nc : α → α → Prop) (L : List α) : Prop :=
  L.Nodup ∧ List.Pairwise nc L

theorem isIndepCode_of_pairwiseB {α : Type} {r : α → α → Bool} {nc : α → α → Prop}
    {L : List α}
    (hsound : ∀ {a b}, r a b = true → a ≠ b ∧ nc a b)
    (h : pairwiseB r L = true) : IsIndepCode nc L := by
  have hp := pairwise_of_pairwiseB h
  refine ⟨?_, ?_⟩
  · exact hp.imp (fun hr => (hsound hr).1)
  · exact hp.imp (fun hr => (hsound hr).2)

/-- Indexed corollary: for all `i < j < L.length`, `L[i]` and `L[j]` are distinct and non-conflicting. -/
theorem indexed_indep_of_isIndepCode {α : Type} {nc : α → α → Prop} {L : List α}
    (h : IsIndepCode nc L) :
    ∀ (i j : Nat) (hi : i < L.length) (hj : j < L.length),
      i < j → L[i] ≠ L[j] ∧ nc L[i] L[j] := by
  intro i j hi hj hij
  exact ⟨(List.pairwise_iff_getElem.mp h.1) i j hi hj hij,
         (List.pairwise_iff_getElem.mp h.2) i j hi hj hij⟩

/-! ## 3. Exact calibration codes -/

/-- Optimal size-2 independent set in `C_5^1`. -/
def codeC5_1 : List (V1 5) :=
  [⟨0, by decide⟩, ⟨2, by decide⟩]

/-- Optimal size-5 independent set in `C_5^2`: `{(t, 2t mod 5) | t ∈ Fin 5}`. -/
def codeC5_2 : List (V2 5) :=
  [ (⟨0, by decide⟩, ⟨0, by decide⟩)
  , (⟨1, by decide⟩, ⟨2, by decide⟩)
  , (⟨2, by decide⟩, ⟨4, by decide⟩)
  , (⟨3, by decide⟩, ⟨1, by decide⟩)
  , (⟨4, by decide⟩, ⟨3, by decide⟩) ]

/-- Exact 25-vertex nonlinear keyed-flat independent set in `C_5^4`,
    matching `c5_nonlinear_keyed_flat_4d()` in `scripts/calibration_suite.py`:
    for `u ∈ 0..4`, `shift = u^2 mod 5`, for `v ∈ 0..4`:
      `(u, 2u mod 5, (v + shift) mod 5, 2v mod 5)`. -/
def codeC5_4_kf : List (V4 5) :=
  [ (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨0, by decide⟩, ⟨0, by decide⟩)
  , (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨1, by decide⟩, ⟨2, by decide⟩)
  , (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩)
  , (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨3, by decide⟩, ⟨1, by decide⟩)
  , (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨4, by decide⟩, ⟨3, by decide⟩)
  , (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩)
  , (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨2, by decide⟩, ⟨2, by decide⟩)
  , (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨3, by decide⟩, ⟨4, by decide⟩)
  , (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩, ⟨1, by decide⟩)
  , (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨0, by decide⟩, ⟨3, by decide⟩)
  , (⟨2, by decide⟩, ⟨4, by decide⟩, ⟨4, by decide⟩, ⟨0, by decide⟩)
  , (⟨2, by decide⟩, ⟨4, by decide⟩, ⟨0, by decide⟩, ⟨2, by decide⟩)
  , (⟨2, by decide⟩, ⟨4, by decide⟩, ⟨1, by decide⟩, ⟨4, by decide⟩)
  , (⟨2, by decide⟩, ⟨4, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩)
  , (⟨2, by decide⟩, ⟨4, by decide⟩, ⟨3, by decide⟩, ⟨3, by decide⟩)
  , (⟨3, by decide⟩, ⟨1, by decide⟩, ⟨4, by decide⟩, ⟨0, by decide⟩)
  , (⟨3, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩, ⟨2, by decide⟩)
  , (⟨3, by decide⟩, ⟨1, by decide⟩, ⟨1, by decide⟩, ⟨4, by decide⟩)
  , (⟨3, by decide⟩, ⟨1, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩)
  , (⟨3, by decide⟩, ⟨1, by decide⟩, ⟨3, by decide⟩, ⟨3, by decide⟩)
  , (⟨4, by decide⟩, ⟨3, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩)
  , (⟨4, by decide⟩, ⟨3, by decide⟩, ⟨2, by decide⟩, ⟨2, by decide⟩)
  , (⟨4, by decide⟩, ⟨3, by decide⟩, ⟨3, by decide⟩, ⟨4, by decide⟩)
  , (⟨4, by decide⟩, ⟨3, by decide⟩, ⟨4, by decide⟩, ⟨1, by decide⟩)
  , (⟨4, by decide⟩, ⟨3, by decide⟩, ⟨0, by decide⟩, ⟨3, by decide⟩) ]

/-- Generative formula for `codeC5_4_kf`, verified equal to the explicit table. -/
def codeC5_4_kf_gen : List (V4 5) :=
  (List.finRange 5).flatMap fun u =>
    let shift := (u.val * u.val) % 5
    (List.finRange 5).map fun v =>
      ( u
      , ⟨(2 * u.val) % 5, by omega⟩
      , ⟨(v.val + shift) % 5, by omega⟩
      , ⟨(2 * v.val) % 5, by omega⟩ )

theorem codeC5_4_kf_eq_gen : codeC5_4_kf = codeC5_4_kf_gen := by decide

/-- Optimal size-3 independent set in `C_7^1`. -/
def codeC7_1 : List (V1 7) :=
  [⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩]

/-- Optimal size-10 independent set in `C_7^2`. -/
def codeC7_2 : List (V2 7) :=
  [ (⟨0, by decide⟩, ⟨0, by decide⟩)
  , (⟨0, by decide⟩, ⟨2, by decide⟩)
  , (⟨1, by decide⟩, ⟨4, by decide⟩)
  , (⟨2, by decide⟩, ⟨0, by decide⟩)
  , (⟨2, by decide⟩, ⟨2, by decide⟩)
  , (⟨3, by decide⟩, ⟨4, by decide⟩)
  , (⟨4, by decide⟩, ⟨1, by decide⟩)
  , (⟨4, by decide⟩, ⟨6, by decide⟩)
  , (⟨5, by decide⟩, ⟨3, by decide⟩)
  , (⟨6, by decide⟩, ⟨5, by decide⟩) ]

/-! ## 4. Kernel-verified (`decide`) cardinality & zero-conflict independence theorems -/

theorem codeC5_1_len : codeC5_1.length = 2 := by decide
theorem codeC5_2_len : codeC5_2.length = 5 := by decide
theorem codeC5_4_kf_len : codeC5_4_kf.length = 25 := by decide
theorem codeC7_1_len : codeC7_1.length = 3 := by decide
theorem codeC7_2_len : codeC7_2.length = 10 := by decide

theorem codeC5_1_check : pairwiseB nc1B codeC5_1 = true := by decide
theorem codeC5_2_check : pairwiseB nc2B codeC5_2 = true := by decide
theorem codeC5_4_kf_check : pairwiseB nc4B codeC5_4_kf = true := by decide
theorem codeC7_1_check : pairwiseB nc1B codeC7_1 = true := by decide
theorem codeC7_2_check : pairwiseB nc2B codeC7_2 = true := by decide

theorem codeC5_1_indep : IsIndepCode nc1 codeC5_1 :=
  isIndepCode_of_pairwiseB (nc1_of_nc1B (by omega)) codeC5_1_check

theorem codeC5_2_indep : IsIndepCode nc2 codeC5_2 :=
  isIndepCode_of_pairwiseB (nc2_of_nc2B (by omega)) codeC5_2_check

theorem codeC5_4_kf_indep : IsIndepCode nc4 codeC5_4_kf :=
  isIndepCode_of_pairwiseB (nc4_of_nc4B (by omega)) codeC5_4_kf_check

theorem codeC7_1_indep : IsIndepCode nc1 codeC7_1 :=
  isIndepCode_of_pairwiseB (nc1_of_nc1B (by omega)) codeC7_1_check

theorem codeC7_2_indep : IsIndepCode nc2 codeC7_2 :=
  isIndepCode_of_pairwiseB (nc2_of_nc2B (by omega)) codeC7_2_check

/-! ## 5. Exact non-linearity and non-affinity of `codeC5_4_kf` over `Z_5^4` -/

def addV4 (a b : V4 5) : V4 5 :=
  ( ⟨(a.1.val + b.1.val) % 5, by omega⟩
  , ⟨(a.2.1.val + b.2.1.val) % 5, by omega⟩
  , ⟨(a.2.2.1.val + b.2.2.1.val) % 5, by omega⟩
  , ⟨(a.2.2.2.val + b.2.2.2.val) % 5, by omega⟩ )

def affCombV4 (a b c : V4 5) : V4 5 :=
  ( ⟨(a.1.val + b.1.val + 5 - c.1.val) % 5, by omega⟩
  , ⟨(a.2.1.val + b.2.1.val + 5 - c.2.1.val) % 5, by omega⟩
  , ⟨(a.2.2.1.val + b.2.2.1.val + 5 - c.2.2.1.val) % 5, by omega⟩
  , ⟨(a.2.2.2.val + b.2.2.2.val + 5 - c.2.2.2.val) % 5, by omega⟩ )

/-- `codeC5_4_kf` is NOT closed under addition mod 5 (not a linear subspace of `F_5^4`). -/
theorem codeC5_4_kf_not_linear :
    ∃ a ∈ codeC5_4_kf, ∃ b ∈ codeC5_4_kf, addV4 a b ∉ codeC5_4_kf := by
  refine ⟨(⟨1, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩), by decide,
          (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩), by decide,
          by decide⟩

/-- `codeC5_4_kf` is NOT closed under `a + b - c` mod 5 (not even an affine coset in `F_5^4`). -/
theorem codeC5_4_kf_not_affine :
    ∃ a ∈ codeC5_4_kf, ∃ b ∈ codeC5_4_kf, ∃ c ∈ codeC5_4_kf,
      affCombV4 a b c ∉ codeC5_4_kf := by
  refine ⟨(⟨1, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩), by decide,
          (⟨1, by decide⟩, ⟨2, by decide⟩, ⟨1, by decide⟩, ⟨0, by decide⟩), by decide,
          (⟨0, by decide⟩, ⟨0, by decide⟩, ⟨0, by decide⟩, ⟨0, by decide⟩), by decide,
          by decide⟩

/-! ## 6. Exact finite optimality upper bounds (pure Init, 1-D parity defect) -/

/-- Helper: cyclic successor in `Fin n`. -/
def nextFin {n : Nat} (hn : n > 0) (x : Fin n) : Fin n :=
  ⟨(x.val + 1) % n, Nat.mod_lt _ hn⟩

theorem nextFin_ne_self {n : Nat} (hn : n ≥ 2) (x : Fin n) : nextFin (by omega) x ≠ x := by
  intro h
  have hv : (x.val + 1) % n = x.val := congrArg Fin.val h
  by_cases hlt : x.val + 1 < n
  · rw [Nat.mod_eq_of_lt hlt] at hv; omega
  · have : x.val + 1 = n := by omega
    rw [this, Nat.mod_self] at hv; omega

theorem closedAdj_of_eq_or_next {n : Nat} (hn : n > 0) (x y : Fin n)
    (h : y = x ∨ y = nextFin hn x) : closedAdj x y := by
  rcases h with rfl | rfl
  · exact Or.inl rfl
  · exact Or.inr (Or.inl rfl)

/-- Pure-`Init` pigeonhole bound: a `Nodup` list contained in `t` has length `≤ t.length`. -/
theorem nodup_length_le_of_subset {α : Type} [BEq α] [LawfulBEq α]
    {s t : List α} (hs : s.Nodup) (hsub : ∀ x ∈ s, x ∈ t) : s.length ≤ t.length := by
  induction s generalizing t with
  | nil => simp
  | cons a s ih =>
    rw [List.nodup_cons] at hs
    have hat : a ∈ t := hsub a (List.mem_cons_self ..)
    have hsub' : ∀ x ∈ s, x ∈ t.erase a := by
      intro x hx
      have hne : x ≠ a := fun h => hs.1 (h ▸ hx)
      exact List.mem_erase_of_ne hne |>.mpr (hsub x (List.mem_cons_of_mem a hx))
    have hle : s.length ≤ (t.erase a).length := ih hs.2 hsub'
    have her : (t.erase a).length = t.length - 1 := List.length_erase_of_mem hat
    have hpos : t.length ≥ 1 := List.length_pos_of_mem hat
    simp only [List.length_cons]
    omega

/-- Pure-`Init` proof that `List.finRange n` has no duplicates. -/
theorem finRange_nodup (n : Nat) : (List.finRange n).Nodup := by
  unfold List.Nodup
  rw [List.pairwise_iff_getElem]
  intro i j hi hj hij h
  have hval : ((List.finRange n)[i]).val = ((List.finRange n)[j]).val := congrArg Fin.val h
  simp only [List.getElem_finRange, Fin.val_cast] at hval
  omega

theorem closedAdj_of_mem_pair {n : Nat} (hn : n > 0) {u v : Fin n} (w : Fin n)
    (hu : w = u ∨ w = nextFin hn u) (hv : w = v ∨ w = nextFin hn v) : closedAdj u v := by
  rcases hu with rfl | rfl <;> rcases hv with h | h
  · exact Or.inl h
  · exact Or.inr (Or.inr (congrArg Fin.val h).symm)
  · exact Or.inr (Or.inl (congrArg Fin.val h))
  · have hmod : (u.val + 1) % n = (v.val + 1) % n := congrArg Fin.val h
    have heq : u.val = v.val := by
      by_cases hu1 : u.val + 1 < n <;> by_cases hv1 : v.val + 1 < n
      · rw [Nat.mod_eq_of_lt hu1, Nat.mod_eq_of_lt hv1] at hmod; omega
      · rw [Nat.mod_eq_of_lt hu1, show v.val + 1 = n by omega, Nat.mod_self] at hmod; omega
      · rw [show u.val + 1 = n by omega, Nat.mod_self, Nat.mod_eq_of_lt hv1] at hmod; omega
      · omega
    exact Or.inl (Fin.ext heq)

theorem not_mem_pair_of_closedAdj {n : Nat} (hn : n > 0) {u v : Fin n}
    (hnc : ¬ closedAdj u v) (w : Fin n)
    (hu : w = u ∨ w = nextFin hn u) (hv : w = v ∨ w = nextFin hn v) : False :=
  hnc (closedAdj_of_mem_pair hn w hu hv)

private theorem pairs_length {n : Nat} (hn : n > 0) (L : List (V1 n)) :
    (L.flatMap fun u => [u, nextFin hn u]).length = 2 * L.length := by
  induction L with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.flatMap_cons, List.length_append, List.length_cons, List.length_nil]
    omega

private theorem pairs_nodup {n : Nat} (hn : n ≥ 2) (L : List (V1 n))
    (hp : List.Pairwise nc1 L) :
    (L.flatMap fun u => [u, nextFin (by omega) u]).Nodup := by
  induction L with
  | nil => exact List.Pairwise.nil
  | cons u us ih =>
    rw [List.pairwise_cons] at hp
    have hhead : (u :: us).flatMap (fun x => [x, nextFin (by omega) x]) =
                 u :: nextFin (by omega) u :: us.flatMap (fun x => [x, nextFin (by omega) x]) := by
      simp [List.flatMap_cons]
    rw [hhead]
    have hrest : (us.flatMap fun x => [x, nextFin (by omega) x]).Nodup := ih hp.2
    have hnot_in : ∀ w, (w = u ∨ w = nextFin (by omega) u) →
        w ∉ us.flatMap (fun x => [x, nextFin (by omega) x]) := by
      intro w hw hmem
      rw [List.mem_flatMap] at hmem
      rcases hmem with ⟨v, hv, hwv⟩
      simp only [List.mem_cons, List.not_mem_nil, or_false] at hwv
      exact not_mem_pair_of_closedAdj (by omega) (hp.1 v hv) w hw hwv
    have hnu_not : u ≠ nextFin (by omega) u := (nextFin_ne_self hn u).symm
    refine List.Pairwise.cons ?_ (List.Pairwise.cons ?_ hrest)
    · intro w hw
      simp only [List.mem_cons] at hw
      rcases hw with rfl | hw
      · exact hnu_not
      · intro heq; subst heq; exact hnot_in u (Or.inl rfl) hw
    · intro w hw heq; subst heq; exact hnot_in _ (Or.inr rfl) hw

/-- Disjoint 2-element sets `{u, u+1}` yield `2 * |L| ≤ n` for any independent set in `C_n^1`. -/
theorem alpha_C1_le {n : Nat} (hn : n ≥ 2) (L : List (V1 n))
    (hI : IsIndepCode nc1 L) : 2 * L.length ≤ n := by
  have hlen := pairs_length (by omega) L
  have hnd := pairs_nodup hn L hI.2
  have hcard := nodup_length_le_of_subset hnd (t := List.finRange n) (fun x _ => List.mem_finRange x)
  rw [hlen, List.length_finRange] at hcard
  exact hcard

theorem alpha_C5_1_le_2 : ∀ L : List (V1 5), IsIndepCode nc1 L → L.length ≤ 2 := by
  intro L hI
  have := alpha_C1_le (by omega) L hI
  omega

theorem alpha_C7_1_le_3 : ∀ L : List (V1 7), IsIndepCode nc1 L → L.length ≤ 3 := by
  intro L hI
  have := alpha_C1_le (by omega) L hI
  omega

/-- Row slice of the `2 × 2` square packing `L + {0,1}^2` at row `y ∈ Fin n`. -/
def rowSlice {n : Nat} (hn : n > 0) (y : Fin n) (L : List (V2 n)) : List (Fin n) :=
  L.flatMap fun v =>
    if y = v.2 ∨ y = nextFin hn v.2 then [v.1, nextFin hn v.1] else []

theorem rowSlice_even {n : Nat} (hn : n > 0) (y : Fin n) (L : List (V2 n)) :
    (rowSlice hn y L).length % 2 = 0 := by
  induction L with
  | nil => simp [rowSlice]
  | cons v vs ih =>
    unfold rowSlice at ih ⊢
    rw [List.flatMap_cons, List.length_append]
    by_cases h : y = v.2 ∨ y = nextFin hn v.2
    · simp only [if_pos h, List.length_cons, List.length_nil]
      omega
    · simp only [if_neg h, List.length_nil, Nat.zero_add]
      exact ih

theorem rowSlice_nodup {n : Nat} (hn : n ≥ 2) (y : Fin n) (L : List (V2 n))
    (hp : List.Pairwise nc2 L) : (rowSlice (by omega) y L).Nodup := by
  induction L with
  | nil => simp [rowSlice]
  | cons u us ih =>
    rw [List.pairwise_cons] at hp
    have hrest : (rowSlice (by omega) y us).Nodup := ih hp.2
    unfold rowSlice at hrest ⊢
    rw [List.flatMap_cons]
    by_cases hyu : y = u.2 ∨ y = nextFin (by omega) u.2
    · simp only [if_pos hyu, List.cons_append, List.nil_append]
      have hnot : ∀ w, (w = u.1 ∨ w = nextFin (by omega) u.1) →
          w ∉ us.flatMap (fun v => if y = v.2 ∨ y = nextFin (by omega) v.2 then [v.1, nextFin (by omega) v.1] else []) := by
        intro w hw hmem
        rw [List.mem_flatMap] at hmem
        rcases hmem with ⟨v, hv, hwv⟩
        by_cases hyv : y = v.2 ∨ y = nextFin (by omega) v.2
        · simp only [if_pos hyv, List.mem_cons, List.not_mem_nil, or_false] at hwv
          apply hp.1 v hv
          exact ⟨closedAdj_of_mem_pair (by omega) w hw hwv,
                 closedAdj_of_mem_pair (by omega) y hyu hyv⟩
        · simp [if_neg hyv] at hwv
      refine List.Pairwise.cons ?_ (List.Pairwise.cons ?_ hrest)
      · intro w hw
        simp only [List.mem_cons] at hw
        rcases hw with rfl | hw
        · exact (nextFin_ne_self hn u.1).symm
        · intro heq; subst heq; exact hnot u.1 (Or.inl rfl) hw
      · intro w hw heq; subst heq; exact hnot _ (Or.inr rfl) hw
    · simp only [if_neg hyu]
      exact hrest

theorem rowSlice_length_le_pred {n : Nat} (hn : n ≥ 3) (hodd : n % 2 = 1)
    (y : Fin n) (L : List (V2 n)) (hI : IsIndepCode nc2 L) :
    (rowSlice (by omega) y L).length ≤ n - 1 := by
  have hnd := rowSlice_nodup (by omega) y L hI.2
  have hle : (rowSlice (by omega) y L).length ≤ n := by
    have := nodup_length_le_of_subset hnd (t := List.finRange n) (fun x _ => List.mem_finRange x)
    simpa [List.length_finRange] using this
  have hev : (rowSlice (by omega) y L).length % 2 = 0 := rowSlice_even (by omega) y L
  omega

/-- Double-counting: summing `|rowSlice y L|` over all `y ∈ Fin n` gives `4 * L.length`. -/
def sumRowSlices {n : Nat} (hn : n > 0) (ys : List (Fin n)) (L : List (V2 n)) : Nat :=
  ys.foldl (fun acc y => acc + (rowSlice hn y L).length) 0

theorem foldl_add_init {α : Type} (f : α → Nat) (xs : List α) (init : Nat) :
    xs.foldl (fun acc x => acc + f x) init = init + xs.foldl (fun acc x => acc + f x) 0 := by
  induction xs generalizing init with
  | nil => simp
  | cons x xs ih =>
    simp only [List.foldl_cons, Nat.zero_add]
    rw [ih (init + f x), ih (f x)]
    omega

theorem sumRowSlices_cons_L {n : Nat} (hn : n ≥ 2) (ys : List (Fin n))
    (u : V2 n) (us : List (V2 n)) :
    ys.foldl (fun acc y => acc + (rowSlice (by omega) y (u :: us)).length) 0 =
    ys.foldl (fun acc y => acc + if y = u.2 ∨ y = nextFin (by omega) u.2 then 2 else 0) 0 +
    ys.foldl (fun acc y => acc + (rowSlice (by omega) y us).length) 0 := by
  induction ys with
  | nil => simp
  | cons y ys ih =>
    have hsplit : (rowSlice (by omega) y (u :: us)).length =
        (if y = u.2 ∨ y = nextFin (by omega) u.2 then 2 else 0) +
        (rowSlice (by omega) y us).length := by
      unfold rowSlice
      rw [List.flatMap_cons, List.length_append]
      by_cases h : y = u.2 ∨ y = nextFin (by omega) u.2
      · simp [if_pos h]
      · simp [if_neg h]
    simp only [List.foldl_cons, Nat.zero_add]
    rw [foldl_add_init (fun y => (rowSlice (by omega) y (u :: us)).length) ys _,
        foldl_add_init (fun y => if y = u.2 ∨ y = nextFin (by omega) u.2 then 2 else 0) ys _,
        foldl_add_init (fun y => (rowSlice (by omega) y us).length) ys _,
        ih, hsplit]
    omega

theorem count_two_rows {n : Nat} (hn : n ≥ 2) (a : Fin n) (ys : List (Fin n))
    (hnd : ys.Nodup) (ha : a ∈ ys) (hb : nextFin (by omega) a ∈ ys) :
    ys.foldl (fun acc y => acc + if y = a ∨ y = nextFin (by omega) a then 2 else 0) 0 = 4 := by
  have hne : nextFin (by omega) a ≠ a := nextFin_ne_self hn a
  have hzero : ∀ (xs : List (Fin n)), a ∉ xs → nextFin (by omega) a ∉ xs →
      xs.foldl (fun acc y => acc + if y = a ∨ y = nextFin (by omega) a then 2 else 0) 0 = 0 := by
    intro xs ha' hb'
    induction xs with
    | nil => rfl
    | cons x xs ih =>
      simp only [List.mem_cons, not_or] at ha' hb'
      simp only [List.foldl_cons, Nat.zero_add]
      have hf : ¬ (x = a ∨ x = nextFin (by omega) a) := fun h => by
        rcases h with h | h
        · exact ha'.1 h.symm
        · exact hb'.1 h.symm
      simp only [if_neg hf]
      exact ih ha'.2 hb'.2
  have hone : ∀ (xs : List (Fin n)) (t : Fin n), xs.Nodup → t ∈ xs →
      (t = a ∨ t = nextFin (by omega) a) →
      (∀ z, (z = a ∨ z = nextFin (by omega) a) → z ≠ t → z ∉ xs) →
      xs.foldl (fun acc y => acc + if y = a ∨ y = nextFin (by omega) a then 2 else 0) 0 = 2 := by
    intro xs t hnd' ht htor hother
    induction xs with
    | nil => cases ht
    | cons x xs ih =>
      rw [List.nodup_cons] at hnd'
      simp only [List.foldl_cons, Nat.zero_add]
      rw [foldl_add_init]
      by_cases hxt : x = t
      · subst hxt
        simp only [if_pos htor]
        have hz : xs.foldl (fun acc y => acc + if y = a ∨ y = nextFin (by omega) a then 2 else 0) 0 = 0 := by
          apply hzero
          · intro ham
            by_cases hta : a = x
            · subst hta; exact hnd'.1 ham
            · exact hother a (Or.inl rfl) hta (List.mem_cons_of_mem x ham)
          · intro hbm
            by_cases htb : nextFin (by omega) a = x
            · subst htb; exact hnd'.1 hbm
            · exact hother (nextFin (by omega) a) (Or.inr rfl) htb (List.mem_cons_of_mem x hbm)
        omega
      · have hxnot : ¬ (x = a ∨ x = nextFin (by omega) a) := by
          intro hx; exact hother x hx hxt (List.mem_cons_self ..)
        simp only [if_neg hxnot, Nat.zero_add]
        have ht' : t ∈ xs := (List.mem_cons.mp ht).resolve_left (Ne.symm hxt)
        exact ih hnd'.2 ht' (fun z hz hzt hzin => hother z hz hzt (List.mem_cons_of_mem x hzin))
  induction ys with
  | nil => cases ha
  | cons y ys ih =>
    rw [List.nodup_cons] at hnd
    simp only [List.foldl_cons, Nat.zero_add]
    rw [foldl_add_init]
    by_cases hya : y = a
    · subst hya
      have hb' : nextFin (by omega) y ∈ ys :=
        (List.mem_cons.mp hb).resolve_left hne
      simp only [true_or, ↓reduceIte]
      have h2 := hone ys (nextFin (by omega) y) hnd.2 hb' (Or.inr rfl)
        (fun z hz hzne hzin => by
          rcases hz with rfl | rfl
          · exact hnd.1 hzin
          · exact hzne rfl)
      omega
    · by_cases hyb : y = nextFin (by omega) a
      · subst hyb
        have ha' : a ∈ ys :=
          (List.mem_cons.mp ha).resolve_left (Ne.symm hne)
        simp only [or_true, ↓reduceIte]
        have h2 := hone ys a hnd.2 ha' (Or.inl rfl)
          (fun z hz hzne hzin => by
            rcases hz with rfl | rfl
            · exact hzne rfl
            · exact hnd.1 hzin)
        omega
      · have ha' : a ∈ ys := (List.mem_cons.mp ha).resolve_left (Ne.symm hya)
        have hb' : nextFin (by omega) a ∈ ys := (List.mem_cons.mp hb).resolve_left (Ne.symm hyb)
        have hynot : ¬ (y = a ∨ y = nextFin (by omega) a) := fun h => h.elim hya hyb
        simp only [if_neg hynot, Nat.zero_add]
        exact ih hnd.2 ha' hb'

theorem sumRowSlices_eq {n : Nat} (hn : n ≥ 2) (L : List (V2 n)) :
    sumRowSlices (by omega) (List.finRange n) L = 4 * L.length := by
  unfold sumRowSlices
  induction L with
  | nil =>
    simp only [rowSlice, List.flatMap_nil, List.length_nil, Nat.mul_zero]
    have : ∀ (ys : List (Fin n)), ys.foldl (fun acc _ => acc + 0) 0 = 0 := by
      intro ys; induction ys with
      | nil => rfl
      | cons _ ys ih => simpa [List.foldl_cons] using ih
    exact this (List.finRange n)
  | cons u us ih =>
    rw [sumRowSlices_cons_L hn (List.finRange n) u us, ih]
    rw [count_two_rows hn u.2 (List.finRange n) (finRange_nodup n)
          (List.mem_finRange _) (List.mem_finRange _)]
    simp only [List.length_cons]
    omega

theorem foldl_le_mul {α : Type} (f : α → Nat) (M : Nat) (xs : List α)
    (h : ∀ x ∈ xs, f x ≤ M) :
    xs.foldl (fun acc x => acc + f x) 0 ≤ xs.length * M := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.foldl_cons, Nat.zero_add, List.length_cons]
    rw [foldl_add_init]
    have hx : f x ≤ M := h x (List.mem_cons_self ..)
    have hxs : xs.foldl (fun acc y => acc + f y) 0 ≤ xs.length * M :=
      ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    rw [Nat.add_mul, Nat.one_mul]
    omega

/-- Exact 1-D parity-defect upper bound: for any odd `n ≥ 3`, `4 * |L| ≤ n * (n - 1)`. -/
theorem alpha_C2_odd_le {n : Nat} (hn : n ≥ 3) (hodd : n % 2 = 1)
    (L : List (V2 n)) (hI : IsIndepCode nc2 L) :
    4 * L.length ≤ n * (n - 1) := by
  have heq := sumRowSlices_eq (by omega) L
  have hle : sumRowSlices (by omega) (List.finRange n) L ≤ (List.finRange n).length * (n - 1) :=
    foldl_le_mul (fun y => (rowSlice (by omega) y L).length) (n - 1) (List.finRange n)
      (fun y _ => rowSlice_length_le_pred hn hodd y L hI)
  rw [heq, List.length_finRange] at hle
  exact hle

theorem alpha_C5_2_le_5 : ∀ L : List (V2 5), IsIndepCode nc2 L → L.length ≤ 5 := by
  intro L hI
  have := alpha_C2_odd_le (by omega) (by decide) L hI
  omega

theorem alpha_C7_2_le_10 : ∀ L : List (V2 7), IsIndepCode nc2 L → L.length ≤ 10 := by
  intro L hI
  have := alpha_C2_odd_le (by omega) (by decide) L hI
  omega

/-! ## 7. Axiom audit -/

#print axioms codeC5_1_indep
#print axioms codeC5_2_indep
#print axioms codeC5_4_kf_indep
#print axioms codeC5_4_kf_eq_gen
#print axioms codeC5_4_kf_not_linear
#print axioms codeC5_4_kf_not_affine
#print axioms codeC7_1_indep
#print axioms codeC7_2_indep
#print axioms alpha_C5_1_le_2
#print axioms alpha_C7_1_le_3
#print axioms alpha_C5_2_le_5
#print axioms alpha_C7_2_le_10

end CalibrationCodes

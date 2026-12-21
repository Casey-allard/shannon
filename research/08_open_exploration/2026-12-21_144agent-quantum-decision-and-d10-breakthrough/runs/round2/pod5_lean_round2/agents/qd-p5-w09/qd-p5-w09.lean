import Init
import Init.Omega

set_option maxHeartbeats 0
set_option maxRecDepth 1000000
set_option linter.unusedVariables false

namespace W09

/-- cyclic distance on Z_7 -/
def cyc7 (a b : Nat) : Nat :=
  let d := if a ≤ b then b - a else a - b
  min d (7 - d)

theorem cyc7_comm (a b : Nat) : cyc7 a b = cyc7 b a := by
  unfold cyc7
  by_cases h : a ≤ b <;> by_cases h' : b ≤ a <;> simp [h, h'] <;> omega

abbrev Z7Point (d : Nat) := Fin d → Fin 7

def Conf (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, cyc7 (x i).val (y i).val < 2

theorem Conf_symm {d : Nat} {x y : Z7Point d} (h : Conf d x y) : Conf d y x := by
  intro i
  rw [cyc7_comm]
  exact h i

def Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Conf d x y

def NoConf (d : Nat) (S : List (Z7Point d)) : Prop :=
  ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Conf d x y

def CrossNoConf (d : Nat) (S T : List (Z7Point d)) : Prop :=
  ∀ x ∈ S, ∀ y ∈ T, ¬ Conf d x y

def Disj {α : Type} (S T : List α) : Prop :=
  ∀ x ∈ S, ∀ y ∈ T, x ≠ y

/-- base-13 encoding of a point of Z_7^5 -/
def enc5 (x : Z7Point 5) : Nat :=
  (x 0).val + 13 * ((x 1).val + 13 * ((x 2).val + 13 * ((x 3).val + 13 * (x 4).val)))

theorem val_lt13 (x : Z7Point 5) (i : Fin 5) : (x i).val < 13 :=
  Nat.lt_trans (x i).isLt (by decide)

theorem enc5_zero (x : Z7Point 5) :
    enc5 x = (x 0).val + 13 * ((x 1).val + 13 * ((x 2).val + 13 * ((x 3).val + 13 * (x 4).val))) := rfl

theorem enc5_d0 (x : Z7Point 5) : enc5 x % 13 = (x 0).val := by
  unfold enc5
  have h13 : 0 < 13 := by decide
  rw [Nat.add_mul_mod_self_left]
  exact Nat.mod_eq_of_lt (val_lt13 x 0)

theorem enc5_q1 (x : Z7Point 5) :
    enc5 x / 13 = (x 1).val + 13 * ((x 2).val + 13 * ((x 3).val + 13 * (x 4).val)) := by
  unfold enc5
  have h13 : 0 < 13 := by decide
  rw [Nat.add_mul_div_left _ _ h13]
  rw [Nat.div_eq_of_lt (val_lt13 x 0)]
  omega

theorem enc5_d1 (x : Z7Point 5) : enc5 x / 13 % 13 = (x 1).val := by
  rw [enc5_q1]
  rw [Nat.add_mul_mod_self_left]
  exact Nat.mod_eq_of_lt (val_lt13 x 1)

theorem enc5_q2 (x : Z7Point 5) :
    enc5 x / 13 / 13 = (x 2).val + 13 * ((x 3).val + 13 * (x 4).val) := by
  rw [enc5_q1]
  have h13 : 0 < 13 := by decide
  rw [Nat.add_mul_div_left _ _ h13]
  rw [Nat.div_eq_of_lt (val_lt13 x 1)]
  omega

theorem enc5_d2 (x : Z7Point 5) : enc5 x / 13 / 13 % 13 = (x 2).val := by
  rw [enc5_q2]
  rw [Nat.add_mul_mod_self_left]
  exact Nat.mod_eq_of_lt (val_lt13 x 2)

theorem enc5_q3 (x : Z7Point 5) :
    enc5 x / 13 / 13 / 13 = (x 3).val + 13 * (x 4).val := by
  rw [enc5_q2]
  have h13 : 0 < 13 := by decide
  rw [Nat.add_mul_div_left _ _ h13]
  rw [Nat.div_eq_of_lt (val_lt13 x 2)]
  omega

theorem enc5_d3 (x : Z7Point 5) : enc5 x / 13 / 13 / 13 % 13 = (x 3).val := by
  rw [enc5_q3]
  rw [Nat.add_mul_mod_self_left]
  exact Nat.mod_eq_of_lt (val_lt13 x 3)

theorem enc5_q4 (x : Z7Point 5) :
    enc5 x / 13 / 13 / 13 / 13 = (x 4).val := by
  rw [enc5_q3]
  have h13 : 0 < 13 := by decide
  rw [Nat.add_mul_div_left _ _ h13]
  rw [Nat.div_eq_of_lt (val_lt13 x 3)]
  omega

theorem enc5_d4 (x : Z7Point 5) : enc5 x / 13 / 13 / 13 / 13 % 13 = (x 4).val := by
  rw [enc5_q4]
  exact Nat.mod_eq_of_lt (val_lt13 x 4)

theorem enc5_inj {x y : Z7Point 5} (h : enc5 x = enc5 y) : x = y := by
  funext i
  have h0 := enc5_d0 x
  have h1 := enc5_d1 x
  have h2 := enc5_d2 x
  have h3 := enc5_d3 x
  have h4 := enc5_d4 x
  rw [h] at h0 h1 h2 h3 h4
  have h0' := enc5_d0 y
  have h1' := enc5_d1 y
  have h2' := enc5_d2 y
  have h3' := enc5_d3 y
  have h4' := enc5_d4 y
  rw [h0'] at h0
  rw [h1'] at h1
  rw [h2'] at h2
  rw [h3'] at h3
  rw [h4'] at h4
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 := by omega
  rcases hi with h | h | h | h | h
  · exact Fin.ext (by rw [show i = (0 : Fin 5) from Fin.ext h]; exact h0.symm)
  · exact Fin.ext (by rw [show i = (1 : Fin 5) from Fin.ext h]; exact h1.symm)
  · exact Fin.ext (by rw [show i = (2 : Fin 5) from Fin.ext h]; exact h2.symm)
  · exact Fin.ext (by rw [show i = (3 : Fin 5) from Fin.ext h]; exact h3.symm)
  · exact Fin.ext (by rw [show i = (4 : Fin 5) from Fin.ext h]; exact h4.symm)


/-! ### bit masks -/

def maskOf : List Nat → Nat
  | [] => 0
  | k :: ks => (1 <<< k) ||| maskOf ks

theorem testBit_one_shiftLeft (k j : Nat) :
    ((1 <<< k).testBit j) = decide (j = k) := by
  rw [Nat.shiftLeft_eq, Nat.one_mul, Nat.testBit_two_pow]
  by_cases h : j = k
  · subst h; simp
  · have h' : k ≠ j := fun hh => h hh.symm
    simp [h, h']

theorem testBit_maskOf (ks : List Nat) (j : Nat) :
    (maskOf ks).testBit j = true ↔ j ∈ ks := by
  induction ks with
  | nil => simp [maskOf]
  | cons k ks ih =>
      simp only [maskOf, Nat.testBit_or, testBit_one_shiftLeft, ih, List.mem_cons, Bool.or_eq_true]
      constructor
      · intro h
        rcases h with h | h
        · exact Or.inl (by simpa using h)
        · exact Or.inr h
      · intro h
        rcases h with h | h
        · exact Or.inl (by simpa using h)
        · exact Or.inr h

def checkAux (m : Nat) : List Nat → Bool
  | [] => true
  | d :: ds => ((m &&& (m >>> d)) == 0) && checkAux m ds

theorem checkAux_eq_true : ∀ (m : Nat) (ds : List Nat), checkAux m ds = true →
    ∀ d ∈ ds, (m &&& (m >>> d)) = 0 := by
  intro m ds
  induction ds with
  | nil => intro h d hd; cases hd
  | cons d ds ih =>
      intro h d' hd'
      rw [checkAux] at h
      rw [Bool.and_eq_true] at h
      rcases h with ⟨h1, h2⟩
      rcases List.mem_cons.mp hd' with rfl | hmem
      · exact beq_iff_eq.mp h1
      · exact ih h2 d' hmem

theorem testBit_shiftRight_apply (m d a : Nat) :
    ((m >>> d).testBit a) = m.testBit (d + a) := Nat.testBit_shiftRight m

theorem checkAux_no_pair (m : Nat) (ds : List Nat) (h : checkAux m ds = true)
    {a b : Nat} (ha : m.testBit a = true) (hb : m.testBit b = true)
    {d : Nat} (hd : d ∈ ds) (hba : b = a + d) : False := by
  have h0 : (m &&& (m >>> d)) = 0 := checkAux_eq_true m ds h d hd
  have hbit : ((m &&& (m >>> d)).testBit a) = true := by
    rw [Nat.testBit_and, ha, Nat.testBit_shiftRight]
    have h2 : m.testBit (d + a) = true := by
      rw [show d + a = b by omega]
      exact hb
    rw [h2]
    rfl
  rw [h0] at hbit
  simp at hbit

theorem checkAux_no_pair' (m : Nat) (ds : List Nat) (h : checkAux m ds = true)
    {a b : Nat} (ha : m.testBit a = true) (hb : m.testBit b = true)
    {d : Nat} (hd : d ∈ ds) (hab : a = b + d) : False := by
  have h0 : (m &&& (m >>> d)) = 0 := checkAux_eq_true m ds h d hd
  have hbit : ((m &&& (m >>> d)).testBit b) = true := by
    rw [Nat.testBit_and, hb, Nat.testBit_shiftRight]
    have h2 : m.testBit (d + b) = true := by
      rw [show d + b = a by omega]
      exact ha
    rw [h2]
    rfl
  rw [h0] at hbit
  simp at hbit

/-! ### offsets -/

def offVal : List Int → Int
  | [a,b,c,d,e] => a + 13*b + 169*c + 2197*d + 28561*e
  | _ => 0

def diff5 (x y : Z7Point 5) : List Int :=
  [ ((y 0).val : Int) - ((x 0).val : Int),
    ((y 1).val : Int) - ((x 1).val : Int),
    ((y 2).val : Int) - ((x 2).val : Int),
    ((y 3).val : Int) - ((x 3).val : Int),
    ((y 4).val : Int) - ((x 4).val : Int) ]

theorem enc5_diff (x y : Z7Point 5) :
    ((enc5 y : Int) - (enc5 x : Int)) = offVal (diff5 x y) := by
  unfold enc5 offVal diff5
  push_cast
  omega

theorem conf_diff_mem (x y : Z7Point 5) (i : Fin 5) (h : Conf 5 x y) :
    ((y i).val : Int) - ((x i).val : Int) = -6 ∨
    ((y i).val : Int) - ((x i).val : Int) = -1 ∨
    ((y i).val : Int) - ((x i).val : Int) = 0 ∨
    ((y i).val : Int) - ((x i).val : Int) = 1 ∨
    ((y i).val : Int) - ((x i).val : Int) = 6 := by
  have hh := h i
  unfold cyc7 at hh
  dsimp only at hh
  have hx : (x i).val < 7 := (x i).isLt
  have hy : (y i).val < 7 := (y i).isLt
  rw [Nat.min_def] at hh
  split at hh
  · split at hh <;> omega
  · split at hh <;> omega


/-! ### positive offset set -/

def Svals : List Int := [-6, -1, 0, 1, 6]

def enum5 : List (List Int) :=
  Svals.flatMap (fun a =>
    Svals.flatMap (fun b =>
      Svals.flatMap (fun c =>
        Svals.flatMap (fun d => Svals.map (fun e => [a, b, c, d, e])))))

def DposEnum : List Nat :=
  (enum5.filter (fun cs => decide (0 < offVal cs))).map (fun cs => (offVal cs).toNat)

theorem mem_Svals {z : Int} (h : z = -6 ∨ z = -1 ∨ z = 0 ∨ z = 1 ∨ z = 6) : z ∈ Svals := by
  rcases h with h | h | h | h | h <;> simp [Svals, h]

theorem mem_enum5 {c0 c1 c2 c3 c4 : Int}
    (h0 : c0 ∈ Svals) (h1 : c1 ∈ Svals) (h2 : c2 ∈ Svals)
    (h3 : c3 ∈ Svals) (h4 : c4 ∈ Svals) :
    [c0, c1, c2, c3, c4] ∈ enum5 := by
  simp only [enum5, List.mem_flatMap, List.mem_map]
  refine ⟨c0, h0, c1, h1, c2, h2, c3, h3, c4, h4, ?_⟩
  simp

theorem offVal_mem_Dpos {cs : List Int} (hcs : cs ∈ enum5) (hpos : 0 < offVal cs) :
    (offVal cs).toNat ∈ DposEnum := by
  unfold DposEnum
  rw [List.mem_map]
  refine ⟨cs, ?_, rfl⟩
  rw [List.mem_filter]
  exact ⟨hcs, decide_eq_true hpos⟩

theorem diff5_mem_enum5 (x y : Z7Point 5) (h : Conf 5 x y) : diff5 x y ∈ enum5 := by
  have h0 := conf_diff_mem x y 0 h
  have h1 := conf_diff_mem x y 1 h
  have h2 := conf_diff_mem x y 2 h
  have h3 := conf_diff_mem x y 3 h
  have h4 := conf_diff_mem x y 4 h
  exact mem_enum5 (mem_Svals h0) (mem_Svals h1) (mem_Svals h2) (mem_Svals h3) (mem_Svals h4)

theorem conf_key_offset_lt (x y : Z7Point 5) (h : Conf 5 x y) (hlt : enc5 x < enc5 y) :
    ∃ d, d ∈ DposEnum ∧ enc5 y = enc5 x + d := by
  have hcs : diff5 x y ∈ enum5 := diff5_mem_enum5 x y h
  have hdiff := enc5_diff x y
  have hpos : 0 < offVal (diff5 x y) := by
    have : (enc5 x : Int) < (enc5 y : Int) := by omega
    omega
  have hmem := offVal_mem_Dpos hcs hpos
  refine ⟨(offVal (diff5 x y)).toNat, hmem, ?_⟩
  have hcast : (((offVal (diff5 x y)).toNat : Int)) = (offVal (diff5 x y) : Int) :=
    Int.toNat_of_nonneg (by omega)
  omega

theorem conf_key_offset (x y : Z7Point 5) (h : Conf 5 x y) (hne : enc5 x ≠ enc5 y) :
    (enc5 x < enc5 y ∧ ∃ d, d ∈ DposEnum ∧ enc5 y = enc5 x + d) ∨
    (enc5 y < enc5 x ∧ ∃ d, d ∈ DposEnum ∧ enc5 x = enc5 y + d) := by
  have hneInt : (enc5 x : Int) ≠ (enc5 y : Int) := by
    intro hh; apply hne; omega
  by_cases hlt : enc5 x < enc5 y
  · exact Or.inl ⟨hlt, conf_key_offset_lt x y h hlt⟩
  · have hgt : enc5 y < enc5 x := by omega
    exact Or.inr ⟨hgt, conf_key_offset_lt y x (Conf_symm h) hgt⟩

/-! ### sorted keys -> Nodup -/

def sortedB : List Nat → Bool
  | [] => true
  | a :: [] => true
  | a :: b :: rest => decide (a < b) && sortedB (b :: rest)

theorem sortedB_head_lt : ∀ (a : Nat) (rest : List Nat), sortedB (a :: rest) = true →
    ∀ x ∈ rest, a < x := by
  intro a rest
  induction rest generalizing a with
  | nil => intro h x hx; cases hx
  | cons b bs ih =>
      intro h x hx
      change sortedB (a :: b :: bs) = true at h
      rw [sortedB] at h
      rw [Bool.and_eq_true, decide_eq_true_eq] at h
      rcases h with ⟨hab, htail⟩
      rcases List.mem_cons.mp hx with rfl | hmem
      · exact hab
      · exact Nat.lt_trans hab (ih b htail x hmem)

theorem sortedB_tail {a : Nat} {rest : List Nat} (h : sortedB (a :: rest) = true) :
    sortedB rest = true := by
  cases rest with
  | nil => simp [sortedB]
  | cons b bs =>
      change sortedB (a :: b :: bs) = true at h
      rw [sortedB] at h
      rw [Bool.and_eq_true] at h
      exact h.2

theorem nodup_of_sortedB : ∀ (l : List Nat), sortedB l = true → l.Nodup := by
  intro l
  induction l with
  | nil => intro h; simp
  | cons a rest ih =>
      intro h
      rw [List.nodup_cons]
      refine ⟨?_, ih (sortedB_tail h)⟩
      intro hmem
      have hlt := sortedB_head_lt a rest h a hmem
      omega

theorem nodup_map_of_inj {α β : Type} {f : α → β} {l : List α}
    (hf : ∀ x y, f x = f y → x = y) (h : (l.map f).Nodup) : l.Nodup := by
  induction l with
  | nil => simp
  | cons a rest ih =>
      rw [List.map_cons, List.nodup_cons] at h
      rw [List.nodup_cons]
      refine ⟨?_, ih h.2⟩
      intro hmem
      apply h.1
      rw [List.mem_map]
      exact ⟨a, hmem, rfl⟩

/-! ### key-level independence -> Packing 5 -/

theorem noConf_of_check (A : List (Z7Point 5))
    (h : checkAux (maskOf (A.map enc5)) DposEnum = true) :
    NoConf 5 A := by
  intro x hx y hy hxy hconf
  have hmask : maskOf (A.map enc5) = maskOf (A.map enc5) := rfl
  have hx' : enc5 x ∈ A.map enc5 := List.mem_map.mpr ⟨x, hx, rfl⟩
  have hy' : enc5 y ∈ A.map enc5 := List.mem_map.mpr ⟨y, hy, rfl⟩
  have ha : (maskOf (A.map enc5)).testBit (enc5 x) = true :=
    (testBit_maskOf (A.map enc5) (enc5 x)).mpr hx'
  have hb : (maskOf (A.map enc5)).testBit (enc5 y) = true :=
    (testBit_maskOf (A.map enc5) (enc5 y)).mpr hy'
  have hne : enc5 x ≠ enc5 y := by
    intro hh; exact hxy (enc5_inj hh)
  rcases conf_key_offset x y hconf hne with ⟨hlt, d, hd, hba⟩ | ⟨hlt, d, hd, hab⟩
  · exact checkAux_no_pair (maskOf (A.map enc5)) DposEnum h ha hb hd hba
  · exact checkAux_no_pair' (maskOf (A.map enc5)) DposEnum h ha hb hd hab

theorem packing_of_check (A : List (Z7Point 5))
    (h : checkAux (maskOf (A.map enc5)) DposEnum = true)
    (hs : sortedB (A.map enc5) = true) : Packing 5 A := by
  refine ⟨?_, noConf_of_check A h⟩
  exact nodup_map_of_inj (fun x y hh => enc5_inj hh) (nodup_of_sortedB _ hs)



/-! ### generic product and block lemmas -/

theorem nodup_map_of_injOn {α β : Type} {f : α → β} {l : List α}
    (hl : l.Nodup) (hinj : ∀ x ∈ l, ∀ y ∈ l, f x = f y → x = y) : (l.map f).Nodup := by
  induction l with
  | nil => simp
  | cons a rest ih =>
      rw [List.nodup_cons] at hl
      rw [List.map_cons, List.nodup_cons]
      refine ⟨?_, ih hl.2 (fun x hx y hy => hinj x (List.mem_cons_of_mem a hx) y (List.mem_cons_of_mem a hy))⟩
      intro hmem
      rcases List.mem_map.mp hmem with ⟨b, hb, hfb⟩
      have hab : a = b := hinj a List.mem_cons_self b (List.mem_cons_of_mem a hb) hfb.symm
      subst hab
      exact hl.1 hb

theorem disj_of_mask_zero (A B : List (Z7Point 5))
    (h : (maskOf (A.map enc5) &&& maskOf (B.map enc5)) == 0) : Disj A B := by
  intro x hx y hy hxy
  have hmemX : enc5 x ∈ A.map enc5 := List.mem_map.mpr ⟨x, hx, rfl⟩
  have hmemY : enc5 y ∈ B.map enc5 := List.mem_map.mpr ⟨y, hy, rfl⟩
  have hxbit : (maskOf (A.map enc5)).testBit (enc5 x) = true :=
    (testBit_maskOf (A.map enc5) (enc5 x)).mpr hmemX
  have hybit : (maskOf (B.map enc5)).testBit (enc5 y) = true :=
    (testBit_maskOf (B.map enc5) (enc5 y)).mpr hmemY
  have h0 : (maskOf (A.map enc5) &&& maskOf (B.map enc5)) = 0 := beq_iff_eq.mp h
  have hbit : ((maskOf (A.map enc5) &&& maskOf (B.map enc5)).testBit (enc5 x)) = true := by
    rw [Nat.testBit_and, hxbit]
    have hxy' : enc5 x = enc5 y := by rw [hxy]
    rw [hxy']
    simp [hybit]
  rw [h0] at hbit
  simp at hbit

def cat {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) : Fin (d1 + d2) → α :=
  fun i => Fin.addCases (fun j => x j) (fun j => y j) i

theorem cat_left {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) (j : Fin d1) :
    cat x y (Fin.castAdd d2 j) = x j := by
  unfold cat
  exact Fin.addCases_left j

theorem cat_right {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) (j : Fin d2) :
    cat x y (Fin.natAdd d1 j) = y j := by
  unfold cat
  exact Fin.addCases_right j

theorem cat_inj {α : Type} {d1 d2 : Nat} {x x' : Fin d1 → α} {y y' : Fin d2 → α}
    (h : cat x y = cat x' y') : x = x' ∧ y = y' := by
  constructor
  · funext j
    have hj : cat x y (Fin.castAdd d2 j) = cat x' y' (Fin.castAdd d2 j) := by rw [h]
    rw [cat_left, cat_left] at hj
    exact hj
  · funext j
    have hj : cat x y (Fin.natAdd d1 j) = cat x' y' (Fin.natAdd d1 j) := by rw [h]
    rw [cat_right, cat_right] at hj
    exact hj

theorem Conf_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    Conf (d1 + d2) (cat x y) (cat x' y') ↔ Conf d1 x x' ∧ Conf d2 y y' := by
  constructor
  · intro h
    constructor
    · intro j
      have := h (Fin.castAdd d2 j)
      simpa [cat, Fin.addCases_left] using this
    · intro j
      have := h (Fin.natAdd d1 j)
      simpa [cat, Fin.addCases_right] using this
  · intro h i
    exact Fin.addCases
      (motive := fun i => cyc7 ((cat x y) i).val ((cat x' y') i).val < 2)
      (fun j => by simpa [cat, Fin.addCases_left] using h.1 j)
      (fun j => by simpa [cat, Fin.addCases_right] using h.2 j) i

def pairList {α β : Type} : List α → List β → List (α × β)
  | [], _ => []
  | x :: xs, T => T.map (fun y => (x, y)) ++ pairList xs T

theorem pairList_mem {α β : Type} {S : List α} {T : List β} {a : α} {b : β} :
    (a, b) ∈ pairList S T ↔ a ∈ S ∧ b ∈ T := by
  induction S with
  | nil => simp [pairList]
  | cons x xs ih =>
      rw [pairList]
      simp only [List.mem_append, List.mem_map, Prod.mk.injEq, List.mem_cons, ih]
      constructor
      · intro h
        rcases h with ⟨y, hy, hxa, hyb⟩ | ⟨haxs, hbT⟩
        · subst hxa; subst hyb
          exact ⟨Or.inl rfl, hy⟩
        · exact ⟨Or.inr haxs, hbT⟩
      · intro h
        rcases h with ⟨hx | hxs, hbT⟩
        · refine Or.inl ⟨b, hbT, ?_, rfl⟩
          exact hx.symm
        · exact Or.inr ⟨hxs, hbT⟩

theorem pairList_length {α β : Type} (S : List α) (T : List β) :
    (pairList S T).length = S.length * T.length := by
  induction S with
  | nil => simp [pairList]
  | cons x xs ih =>
      rw [pairList, List.length_append, List.length_map, ih, List.length_cons]
      rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem pairList_nodup {α β : Type} {S : List α} {T : List β}
    (hS : S.Nodup) (hT : T.Nodup) : (pairList S T).Nodup := by
  induction S with
  | nil => simp [pairList]
  | cons x xs ih =>
      rw [List.nodup_cons] at hS
      rw [pairList, List.nodup_append]
      refine ⟨?_, ih hS.2, ?_⟩
      · exact List.Pairwise.map (fun y => (x, y))
          (fun a b hab heq => hab (Prod.mk.inj heq).2) hT
      · intro p hp q hq
        rcases p with ⟨a1, b1⟩
        rcases q with ⟨a2, b2⟩
        have hp1 : a1 = x := by
          rcases List.mem_map.mp hp with ⟨y, _, hy⟩
          exact (Prod.mk.inj hy).1.symm
        have hq1 : a2 ∈ xs := ((pairList_mem).mp hq).1
        intro hpq
        have h12 : a1 = a2 := (Prod.mk.inj hpq).1
        have hax : a2 = x := by rw [← h12, hp1]
        exact hS.1 (hax ▸ hq1)

def prodList {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    List (Z7Point (d1 + d2)) :=
  (pairList S T).map (fun p => cat p.1 p.2)

theorem prodList_length {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    (prodList S T).length = S.length * T.length := by
  unfold prodList
  rw [List.length_map, pairList_length]

theorem prodList_nodup {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : S.Nodup) (hT : T.Nodup) : (prodList S T).Nodup := by
  unfold prodList
  apply nodup_map_of_injOn (pairList_nodup hS hT)
  intro p hp q hq heq
  have hp' := (pairList_mem).mp hp
  have hq' := (pairList_mem).mp hq
  have hinj := cat_inj heq
  exact Prod.ext hinj.1 hinj.2

theorem prodList_packing {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : Packing d1 S) (hT : Packing d2 T) :
    Packing (d1 + d2) (prodList S T) := by
  constructor
  · exact prodList_nodup hS.1 hT.1
  · intro a ha b hb hab hconf
    unfold prodList at ha hb
    rcases List.mem_map.mp ha with ⟨p, hp, rfl⟩
    rcases List.mem_map.mp hb with ⟨q, hq, rfl⟩
    have hpq : p ≠ q := fun h => hab (by rw [h])
    have hconf' := (Conf_cat_iff p.1 q.1 p.2 q.2).mp hconf
    have hmp := (pairList_mem).mp hp
    have hmq := (pairList_mem).mp hq
    by_cases h1 : p.1 = q.1
    · have h2 : p.2 ≠ q.2 := by
        intro h2
        apply hpq
        rcases p with ⟨p1, p2⟩; rcases q with ⟨q1, q2⟩
        simp only at h1 h2 ⊢
        rw [h1, h2]
      exact hT.2 p.2 hmp.2 q.2 hmq.2 h2 hconf'.2
    · exact hS.2 p.1 hmp.1 q.1 hmq.1 h1 hconf'.1

theorem prodList_cross {d1 d2 : Nat} {A A' : List (Z7Point d1)} {C C' : List (Z7Point d2)}
    (h : CrossNoConf d1 A A' ∨ CrossNoConf d2 C C') :
    CrossNoConf (d1 + d2) (prodList A C) (prodList A' C') := by
  intro a ha b hb hconf
  unfold prodList at ha hb
  rcases List.mem_map.mp ha with ⟨p, hp, rfl⟩
  rcases List.mem_map.mp hb with ⟨q, hq, rfl⟩
  have hc := (Conf_cat_iff p.1 q.1 p.2 q.2).mp hconf
  have hmp := (pairList_mem).mp hp
  have hmq := (pairList_mem).mp hq
  rcases h with h1 | h2
  · exact h1 p.1 hmp.1 q.1 hmq.1 hc.1
  · exact h2 p.2 hmp.2 q.2 hmq.2 hc.2

theorem prodList_disj {d1 d2 : Nat} {A A' : List (Z7Point d1)} {C C' : List (Z7Point d2)}
    (h : Disj A A' ∨ Disj C C') :
    Disj (prodList A C) (prodList A' C') := by
  intro a ha b hb hab
  unfold prodList at ha hb
  rcases List.mem_map.mp ha with ⟨p, hp, rfl⟩
  rcases List.mem_map.mp hb with ⟨q, hq, rfl⟩
  have hinj := cat_inj hab
  have hmp := (pairList_mem).mp hp
  have hmq := (pairList_mem).mp hq
  rcases h with h1 | h2
  · exact h1 p.1 hmp.1 q.1 hmq.1 hinj.1
  · exact h2 p.2 hmp.2 q.2 hmq.2 hinj.2

theorem crossNoConf_symm {d : Nat} {S T : List (Z7Point d)} (h : CrossNoConf d S T) :
    CrossNoConf d T S := by
  intro y hy x hx hc
  exact h x hx y hy (Conf_symm hc)

theorem disj_symm {α : Type} {S T : List α} (h : Disj S T) : Disj T S := by
  intro y hy x hx hxy
  exact h x hx y hy hxy.symm

theorem crossNoConf_append_left {d : Nat} {A B C : List (Z7Point d)}
    (hA : CrossNoConf d A C) (hB : CrossNoConf d B C) :
    CrossNoConf d (A ++ B) C := by
  intro x hx y hy
  rcases List.mem_append.mp hx with hx' | hx'
  · exact hA x hx' y hy
  · exact hB x hx' y hy

theorem disj_append_left {α : Type} {A B C : List α}
    (hA : Disj A C) (hB : Disj B C) : Disj (A ++ B) C := by
  intro x hx y hy
  rcases List.mem_append.mp hx with hx' | hx'
  · exact hA x hx' y hy
  · exact hB x hx' y hy

theorem packing_append {d : Nat} {A B : List (Z7Point d)}
    (hA : Packing d A) (hB : Packing d B) (hc : CrossNoConf d A B) (hd : Disj A B) :
    Packing d (A ++ B) := by
  constructor
  · rw [List.nodup_append]
    exact ⟨hA.1, hB.1, fun a ha b hb => hd a ha b hb⟩
  · intro x hx y hy hxy hconf
    rcases List.mem_append.mp hx with hx' | hx' <;> rcases List.mem_append.mp hy with hy' | hy'
    · exact hA.2 x hx' y hy' hxy hconf
    · exact hc x hx' y hy' hconf
    · exact hc y hy' x hx' (Conf_symm hconf)
    · exact hB.2 x hx' y hy' hxy hconf

theorem packing_append_left {d : Nat} {A B : List (Z7Point d)} (h : Packing d (A ++ B)) :
    Packing d A := by
  constructor
  · have hn := h.1
    rw [List.nodup_append] at hn
    exact hn.1
  · intro x hx y hy hxy hc
    exact h.2 x (List.mem_append.mpr (Or.inl hx)) y (List.mem_append.mpr (Or.inl hy)) hxy hc

theorem packing_append_right {d : Nat} {A B : List (Z7Point d)} (h : Packing d (A ++ B)) :
    Packing d B := by
  constructor
  · have hn := h.1
    rw [List.nodup_append] at hn
    exact hn.2.1
  · intro x hx y hy hxy hc
    exact h.2 x (List.mem_append.mpr (Or.inr hx)) y (List.mem_append.mpr (Or.inr hy)) hxy hc

theorem disj_of_packing_append {d : Nat} {A B : List (Z7Point d)} (h : Packing d (A ++ B)) :
    Disj A B := by
  have hn := h.1
  rw [List.nodup_append] at hn
  exact fun a ha b hb => hn.2.2 a ha b hb

theorem crossNoConf_of_packing_append {d : Nat} {A B : List (Z7Point d)}
    (h : Packing d (A ++ B)) : CrossNoConf d A B := by
  intro x hx y hy hc
  have hd := disj_of_packing_append h x hx y hy
  exact h.2 x (List.mem_append.mpr (Or.inl hx)) y (List.mem_append.mpr (Or.inr hy)) hd hc


theorem crossNoConf_append_left_elim {d : Nat} {A B C : List (Z7Point d)}
    (h : CrossNoConf d (A ++ B) C) : CrossNoConf d A C := by
  intro x hx y hy
  exact h x (List.mem_append.mpr (Or.inl hx)) y hy

theorem crossNoConf_append_right_elim {d : Nat} {A B C : List (Z7Point d)}
    (h : CrossNoConf d (A ++ B) C) : CrossNoConf d B C := by
  intro x hx y hy
  exact h x (List.mem_append.mpr (Or.inr hx)) y hy


/-! ### linear sorted-key disjointness checker -/

def memNat (a : Nat) : List Nat → Bool
  | [] => false
  | b :: bs => if a = b then true else if a < b then false else memNat a bs

theorem memNat_sound (a : Nat) : ∀ (ys : List Nat), memNat a ys = true → a ∈ ys := by
  intro ys
  induction ys with
  | nil => intro h; simp [memNat] at h
  | cons b bs ih =>
      intro h
      change (if a = b then true else if a < b then false else memNat a bs) = true at h
      by_cases hab : a = b
      · subst hab
        exact List.mem_cons_self
      · rw [if_neg hab] at h
        by_cases hlt : a < b
        · rw [if_pos hlt] at h
          simp at h
        · rw [if_neg hlt] at h
          exact List.mem_cons_of_mem b (ih h)

theorem memNat_complete (a : Nat) : ∀ (ys : List Nat), sortedB ys = true →
    a ∈ ys → memNat a ys = true := by
  intro ys
  induction ys with
  | nil => intro hs hm; cases hm
  | cons b bs ih =>
      intro hs hm
      have hbs : sortedB bs = true := sortedB_tail hs
      change (if a = b then true else if a < b then false else memNat a bs) = true
      by_cases hab : a = b
      · subst hab
        simp
      · rw [if_neg hab]
        by_cases hlt : a < b
        · exfalso
          rcases List.mem_cons.mp hm with h | hmem
          · exact hab h
          · have hb := sortedB_head_lt b bs hs a hmem
            omega
        · rw [if_neg hlt]
          rcases List.mem_cons.mp hm with h | hmem
          · exact absurd h hab
          · exact ih hbs hmem

def disjSorted (xs ys : List Nat) : Bool := xs.all (fun a => !memNat a ys)

theorem disj_of_disjSorted (A B : List (Z7Point 5))
    (hA : sortedB (A.map enc5) = true) (hB : sortedB (B.map enc5) = true)
    (hd : disjSorted (A.map enc5) (B.map enc5) = true) : Disj A B := by
  intro x hx y hy hxy
  have hx' : enc5 x ∈ A.map enc5 := List.mem_map.mpr ⟨x, hx, rfl⟩
  have hy' : enc5 y ∈ B.map enc5 := List.mem_map.mpr ⟨y, hy, rfl⟩
  have hall := List.all_eq_true.mp hd
  have hneg := hall (enc5 x) hx'
  have hfalse : memNat (enc5 x) (B.map enc5) = false := by
    cases h : memNat (enc5 x) (B.map enc5) <;> simp [h] at hneg ⊢
  have htrue : memNat (enc5 x) (B.map enc5) = true := by
    apply memNat_complete
    · exact hB
    · rw [hxy]; exact hy'
  rw [hfalse] at htrue
  contradiction

theorem crossNoConf_append_right_both {d : Nat} {A B C : List (Z7Point d)}
    (hCA : CrossNoConf d C A) (hCB : CrossNoConf d C B) :
    CrossNoConf d C (A ++ B) := by
  intro x hx y hy
  rcases List.mem_append.mp hy with hy' | hy'
  · exact hCA x hx y hy'
  · exact hCB x hx y hy'


theorem noConf_of_mem {d : Nat} {K A : List (Z7Point d)} (h : NoConf d K)
    (hKA : ∀ x ∈ A, x ∈ K) : NoConf d A := by
  intro x hx y hy hne hc
  exact h x (hKA x hx) y (hKA y hy) hne hc

theorem crossNoConf_of_noConf_mem {d : Nat} {K A B : List (Z7Point d)}
    (h : NoConf d K) (hA : ∀ x ∈ A, x ∈ K) (hB : ∀ y ∈ B, y ∈ K) (hd : Disj A B) :
    CrossNoConf d A B := by
  intro x hx y hy hc
  have hne := hd x hx y hy
  exact h x (hA x hx) y (hB y hy) hne hc

theorem mem_append_left' {α : Type} {A B : List α} {x : α} (h : x ∈ A) : x ∈ A ++ B :=
  List.mem_append.mpr (Or.inl h)

theorem mem_append_right' {α : Type} {A B : List α} {x : α} (h : x ∈ B) : x ∈ A ++ B :=
  List.mem_append.mpr (Or.inr h)

end W09

#print axioms W09.cyc7_comm
#print axioms W09.packing_append_right
#print axioms W09.disj_of_packing_append
#print axioms W09.crossNoConf_of_packing_append
#print axioms W09.crossNoConf_append_left_elim
#print axioms W09.memNat_sound
#print axioms W09.memNat_complete
#print axioms W09.disj_of_disjSorted
#print axioms W09.crossNoConf_append_right_both
#print axioms W09.noConf_of_mem
#print axioms W09.crossNoConf_of_noConf_mem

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

def Dpos : List Nat :=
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
    (offVal cs).toNat ∈ Dpos := by
  unfold Dpos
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
    ∃ d, d ∈ Dpos ∧ enc5 y = enc5 x + d := by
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
    (enc5 x < enc5 y ∧ ∃ d, d ∈ Dpos ∧ enc5 y = enc5 x + d) ∨
    (enc5 y < enc5 x ∧ ∃ d, d ∈ Dpos ∧ enc5 x = enc5 y + d) := by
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
    (h : checkAux (maskOf (A.map enc5)) Dpos = true) :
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
  · exact checkAux_no_pair (maskOf (A.map enc5)) Dpos h ha hb hd hba
  · exact checkAux_no_pair' (maskOf (A.map enc5)) Dpos h ha hb hd hab

theorem packing_of_check (A : List (Z7Point 5))
    (h : checkAux (maskOf (A.map enc5)) Dpos = true)
    (hs : sortedB (A.map enc5) = true) : Packing 5 A := by
  refine ⟨?_, noConf_of_check A h⟩
  exact nodup_map_of_inj (fun x y hh => enc5_inj hh) (nodup_of_sortedB _ hs)

def mk5 (a b c d e : Fin 7) : Z7Point 5 := fun i =>
  match i.val with
  | 0 => a | 1 => b | 2 => c | 3 => d | _ => e

def Btest : List (Z7Point 5) :=
  [mk5 0 0 1 0 4,
   mk5 0 0 1 2 5,
   mk5 0 0 3 6 4,
   mk5 0 0 4 5 6,
   mk5 0 0 5 4 1,
   mk5 0 0 6 1 2,
   mk5 0 0 6 3 3,
   mk5 0 1 0 5 4,
   mk5 0 1 1 4 6,
   mk5 0 1 2 4 4,
   mk5 0 1 3 1 5,
   mk5 0 1 3 3 6,
   mk5 0 1 4 0 0,
   mk5 0 1 5 6 2,
   mk5 0 2 0 0 5,
   mk5 0 2 0 2 6,
   mk5 0 2 1 6 0,
   mk5 0 2 2 6 5,
   mk5 0 2 3 5 0,
   mk5 0 2 4 2 1,
   mk5 0 2 4 4 2,
   mk5 0 2 5 1 3,
   mk5 0 2 6 3 4,
   mk5 0 3 0 4 0,
   mk5 0 3 1 1 1,
   mk5 0 3 1 3 2,
   mk5 0 3 2 1 6,
   mk5 0 3 2 3 0,
   mk5 0 3 3 0 1,
   mk5 0 3 4 6 3,
   mk5 0 3 6 5 5,
   mk5 0 4 0 6 1,
   mk5 0 4 1 5 3,
   mk5 0 4 2 5 1,
   mk5 0 4 3 2 2,
   mk5 0 4 3 4 3,
   mk5 0 4 5 1 4,
   mk5 0 4 5 3 5,
   mk5 0 4 6 0 6,
   mk5 0 4 6 2 0,
   mk5 0 5 0 1 2,
   mk5 0 5 0 3 3,
   mk5 0 5 2 0 2,
   mk5 0 5 3 6 4,
   mk5 0 5 5 5 6,
   mk5 0 5 6 4 1,
   mk5 0 6 0 5 3,
   mk5 0 6 2 2 3,
   mk5 0 6 2 4 3,
   mk5 0 6 4 1 4,
   mk5 0 6 4 3 5,
   mk5 0 6 5 0 6,
   mk5 0 6 5 2 0,
   mk5 0 6 6 6 1,
   mk5 1 0 0 1 0,
   mk5 1 0 0 3 1,
   mk5 1 0 1 0 2,
   mk5 1 0 2 0 0,
   mk5 1 0 2 2 1,
   mk5 1 0 3 6 2,
   mk5 1 0 5 5 4,
   mk5 1 0 6 4 6,
   mk5 1 1 0 5 2,
   mk5 1 1 2 4 2,
   mk5 1 1 3 1 3,
   mk5 1 1 4 3 4,
   mk5 1 1 5 0 5,
   mk5 1 1 5 2 6,
   mk5 1 1 6 6 0,
   mk5 1 2 0 0 3,
   mk5 1 2 1 2 4,
   mk5 1 2 2 6 3,
   mk5 1 2 4 5 5,
   mk5 1 2 5 4 0,
   mk5 1 2 6 1 1,
   mk5 1 2 6 3 2,
   mk5 1 3 1 4 5,
   mk5 1 3 3 1 4,
   mk5 1 3 3 3 5,
   mk5 1 3 4 0 6,
   mk5 1 3 5 6 1,
   mk5 1 3 6 5 3,
   mk5 1 4 0 0 4,
   mk5 1 4 0 2 5,
   mk5 1 4 1 6 6,
   mk5 1 4 3 5 6,
   mk5 1 4 4 2 0,
   mk5 1 4 4 4 1,
   mk5 1 4 5 1 2,
   mk5 1 4 5 3 3,
   mk5 1 5 0 4 6,
   mk5 1 5 1 1 0,
   mk5 1 5 1 3 1,
   mk5 1 5 2 1 5,
   mk5 1 5 2 3 6,
   mk5 1 5 3 0 0,
   mk5 1 5 4 6 2,
   mk5 1 5 5 5 4,
   mk5 1 6 0 6 6,
   mk5 1 6 1 5 1,
   mk5 1 6 2 5 6,
   mk5 1 6 3 4 1,
   mk5 1 6 4 1 2,
   mk5 1 6 4 3 3,
   mk5 1 6 6 0 4,
   mk5 1 6 6 2 5,
   mk5 2 0 0 4 4,
   mk5 2 0 1 1 5,
   mk5 2 0 1 3 6,
   mk5 2 0 2 3 4,
   mk5 2 0 3 0 5,
   mk5 2 0 3 2 6,
   mk5 2 0 4 6 0,
   mk5 2 0 5 5 2,
   mk5 2 1 0 6 5,
   mk5 2 1 1 5 0,
   mk5 2 1 2 5 5,
   mk5 2 1 3 4 0,
   mk5 2 1 4 1 1,
   mk5 2 1 4 3 2,
   mk5 2 1 5 0 3,
   mk5 2 1 6 2 4,
   mk5 2 2 0 1 6,
   mk5 2 2 0 3 0,
   mk5 2 2 1 0 1,
   mk5 2 2 1 2 2,
   mk5 2 2 2 0 6,
   mk5 2 2 2 2 0,
   mk5 2 2 3 6 1,
   mk5 2 2 4 5 3,
   mk5 2 2 6 4 5,
   mk5 2 3 0 5 1,
   mk5 2 3 1 4 3,
   mk5 2 3 2 4 1,
   mk5 2 3 3 1 2,
   mk5 2 3 3 3 3,
   mk5 2 3 5 0 4,
   mk5 2 3 5 2 5,
   mk5 2 3 6 6 6,
   mk5 2 4 0 0 2,
   mk5 2 4 0 2 3,
   mk5 2 4 2 6 2,
   mk5 2 4 3 5 4,
   mk5 2 4 5 4 6,
   mk5 2 4 6 1 0,
   mk5 2 4 6 3 1,
   mk5 2 5 0 4 4,
   mk5 2 5 2 1 3,
   mk5 2 5 2 3 4,
   mk5 2 5 4 0 5,
   mk5 2 5 4 2 5,
   mk5 2 5 5 6 0,
   mk5 2 5 6 5 2,
   mk5 2 6 1 6 4,
   mk5 2 6 3 5 4,
   mk5 2 6 4 4 6,
   mk5 2 6 5 1 0,
   mk5 2 6 5 3 1,
   mk5 2 6 6 0 2,
   mk5 2 6 6 2 3,
   mk5 3 0 0 4 2,
   mk5 3 0 1 1 3,
   mk5 3 0 2 1 1,
   mk5 3 0 2 3 2,
   mk5 3 0 3 0 3,
   mk5 3 0 4 2 4,
   mk5 3 0 5 6 5,
   mk5 3 0 6 5 0,
   mk5 3 1 0 6 3,
   mk5 3 1 2 5 3,
   mk5 3 1 4 4 5,
   mk5 3 1 5 1 6,
   mk5 3 1 5 3 0,
   mk5 3 1 6 0 1,
   mk5 3 1 6 2 2,
   mk5 3 2 1 1 4,
   mk5 3 2 1 3 5,
   mk5 3 2 3 0 4,
   mk5 3 2 3 2 5,
   mk5 3 2 4 6 6,
   mk5 3 2 5 5 1,
   mk5 3 2 6 4 3,
   mk5 3 3 0 6 4,
   mk5 3 3 1 5 6,
   mk5 3 3 3 4 6,
   mk5 3 3 4 1 0,
   mk5 3 3 4 3 1,
   mk5 3 3 5 0 2,
   mk5 3 3 5 2 3,
   mk5 3 4 0 1 5,
   mk5 3 4 0 3 6,
   mk5 3 4 1 0 0,
   mk5 3 4 1 2 1,
   mk5 3 4 2 0 5,
   mk5 3 4 2 2 6,
   mk5 3 4 3 6 0,
   mk5 3 4 4 5 2,
   mk5 3 4 5 4 4,
   mk5 3 5 0 5 0,
   mk5 3 5 1 4 2,
   mk5 3 5 2 4 0,
   mk5 3 5 3 1 1,
   mk5 3 5 3 3 2,
   mk5 3 5 4 0 3,
   mk5 3 5 6 6 5,
   mk5 3 6 0 0 0,
   mk5 3 6 0 2 1,
   mk5 3 6 1 6 2,
   mk5 3 6 2 6 0,
   mk5 3 6 3 5 2,
   mk5 3 6 5 4 4,
   mk5 3 6 6 1 5,
   mk5 3 6 6 3 6,
   mk5 4 0 0 5 5,
   mk5 4 0 1 4 0,
   mk5 4 0 2 4 5,
   mk5 4 0 3 1 6,
   mk5 4 0 3 3 0,
   mk5 4 0 4 0 1,
   mk5 4 0 4 2 2,
   mk5 4 0 5 6 3,
   mk5 4 1 0 0 6,
   mk5 4 1 0 2 0,
   mk5 4 1 1 6 1,
   mk5 4 1 2 6 6,
   mk5 4 1 3 5 1,
   mk5 4 1 4 4 3,
   mk5 4 1 6 1 4,
   mk5 4 1 6 3 5,
   mk5 4 2 0 4 1,
   mk5 4 2 1 1 2,
   mk5 4 2 1 3 3,
   mk5 4 2 2 1 0,
   mk5 4 2 2 3 1,
   mk5 4 2 3 0 2,
   mk5 4 2 3 2 3,
   mk5 4 2 5 6 4,
   mk5 4 2 6 5 6,
   mk5 4 3 0 6 2,
   mk5 4 3 2 5 2,
   mk5 4 3 5 1 5,
   mk5 4 3 5 3 6,
   mk5 4 3 6 0 0,
   mk5 4 3 6 2 1,
   mk5 4 4 0 1 3,
   mk5 4 4 1 3 4,
   mk5 4 4 2 0 3,
   mk5 4 4 3 2 4,
   mk5 4 4 4 6 5,
   mk5 4 4 5 5 0,
   mk5 4 4 6 4 2,
   mk5 4 5 1 5 5,
   mk5 4 5 3 4 5,
   mk5 4 5 4 1 6,
   mk5 4 5 4 3 0,
   mk5 4 5 5 0 1,
   mk5 4 5 5 2 2,
   mk5 4 5 6 6 3,
   mk5 4 6 0 3 4,
   mk5 4 6 1 0 5,
   mk5 4 6 1 2 6,
   mk5 4 6 3 6 5,
   mk5 4 6 4 5 0,
   mk5 4 6 5 4 2,
   mk5 5 0 0 5 3,
   mk5 5 0 2 4 3,
   mk5 5 0 4 1 4,
   mk5 5 0 4 3 5,
   mk5 5 0 5 0 6,
   mk5 5 0 5 2 0,
   mk5 5 0 6 6 1,
   mk5 5 1 1 0 4,
   mk5 5 1 1 2 5,
   mk5 5 1 3 6 4,
   mk5 5 1 4 5 6,
   mk5 5 1 5 4 1,
   mk5 5 1 6 1 2,
   mk5 5 1 6 3 3,
   mk5 5 2 0 5 4,
   mk5 5 2 1 4 6,
   mk5 5 2 3 1 5,
   mk5 5 2 3 3 6,
   mk5 5 2 4 0 0,
   mk5 5 2 4 2 1,
   mk5 5 2 5 6 2,
   mk5 5 3 0 2 6,
   mk5 5 3 1 0 5,
   mk5 5 3 1 6 0,
   mk5 5 3 3 5 0,
   mk5 5 3 4 4 2,
   mk5 5 3 5 1 3,
   mk5 5 3 6 3 4,
   mk5 5 4 0 4 0,
   mk5 5 4 1 1 1,
   mk5 5 4 1 3 2,
   mk5 5 4 3 0 1,
   mk5 5 4 3 2 2,
   mk5 5 4 4 6 3,
   mk5 5 4 6 5 5,
   mk5 5 5 0 6 1,
   mk5 5 5 1 5 3,
   mk5 5 5 2 5 1,
   mk5 5 5 3 4 3,
   mk5 5 5 5 1 4,
   mk5 5 5 5 3 5,
   mk5 5 5 6 0 6,
   mk5 5 5 6 2 0,
   mk5 5 6 0 1 2,
   mk5 5 6 0 3 2,
   mk5 5 6 2 0 1,
   mk5 5 6 2 2 2,
   mk5 5 6 2 2 4,
   mk5 5 6 5 5 5,
   mk5 5 6 6 4 0,
   mk5 6 0 0 0 6,
   mk5 6 0 1 5 1,
   mk5 6 0 2 6 6,
   mk5 6 0 3 5 1,
   mk5 6 0 4 2 2,
   mk5 6 0 4 4 3,
   mk5 6 0 6 1 4,
   mk5 6 0 6 3 5,
   mk5 6 1 0 3 1,
   mk5 6 1 1 0 2,
   mk5 6 1 1 2 3,
   mk5 6 1 2 1 0,
   mk5 6 1 2 3 1,
   mk5 6 1 3 0 2,
   mk5 6 1 5 6 4,
   mk5 6 1 6 5 6,
   mk5 6 2 0 5 2,
   mk5 6 2 2 5 2,
   mk5 6 2 3 2 3,
   mk5 6 2 4 4 4,
   mk5 6 2 5 1 5,
   mk5 6 2 5 3 6,
   mk5 6 2 6 0 0,
   mk5 6 3 0 1 3,
   mk5 6 3 1 3 4,
   mk5 6 3 2 0 3,
   mk5 6 3 4 6 5,
   mk5 6 3 5 5 0,
   mk5 6 3 6 3 2,
   mk5 6 4 1 5 5,
   mk5 6 4 3 2 4,
   mk5 6 4 3 4 5,
   mk5 6 4 4 1 6,
   mk5 6 4 4 3 0,
   mk5 6 4 5 0 1,
   mk5 6 4 6 6 3,
   mk5 6 5 0 1 4,
   mk5 6 5 0 3 5,
   mk5 6 5 1 0 6,
   mk5 6 5 3 6 6,
   mk5 6 5 4 5 1,
   mk5 6 5 5 2 2,
   mk5 6 5 5 4 3,
   mk5 6 6 0 5 5,
   mk5 6 6 2 4 5,
   mk5 6 6 3 1 6,
   mk5 6 6 3 3 0,
   mk5 6 6 4 0 1,
   mk5 6 6 5 6 3]

def Rtest : List (Z7Point 5) :=
  [mk5 4 3 3 4 4,
   mk5 5 4 2 2 6,
   mk5 5 6 3 6 3,
   mk5 6 6 1 2 0]


theorem test_check : checkAux (maskOf ((Btest ++ Rtest).map enc5)) Dpos = true := by decide

end W09

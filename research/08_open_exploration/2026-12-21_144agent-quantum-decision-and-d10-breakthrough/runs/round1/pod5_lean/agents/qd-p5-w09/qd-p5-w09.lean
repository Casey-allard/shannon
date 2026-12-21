import Init
import Init.Omega

/-!
qd-p5-w09.lean — independent pure-Lean 4.32.2 (`Init` only) kernel certificate for the
d=10, M=134705 packing.

Structure (all inside namespace W09):
  * generic reflection library: base-13 encoding enc5, bit-mask membership
    (testBit_maskOf), offset check soundness (noConf_of_check), sorted-key
    Nodup, product/rectangle packing composition (prodList_packing,
    prodList_cross, prodList_disj, packing_append);
  * concrete d=5 factor sets F_B,F_R,F_Q,F_X0,F_XH,F_XV and their 7 product
    blocks blk1..blk7 in Z7^10;
  * five kernel bit-mask checks checkU1..checkU5 (1562 positive base-13
    offsets each), six sorted-key checks and nine factor-disjointness
    bit-mask checks;
  * `w09_d10_packing` : Packing 10 d10Points
    and `w09_d10_length` : d10Points.length = 134705.
-/

set_option maxHeartbeats 0
set_option maxRecDepth 1000000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false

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


/-! ## concrete data -/

def mk5 (a b c d e : Fin 7) : Z7Point 5 := fun i =>
  match i.val with
  | 0 => a | 1 => b | 2 => c | 3 => d | _ => e

def Dpos : List Nat :=
  [14281,
   157086,
   25266,
   168071,
   27463,
   170268,
   1099,
   29660,
   172465,
   12084,
   40645,
   183450,
   15126,
   157931,
   26111,
   168916,
   28308,
   171113,
   1944,
   30505,
   173310,
   12929,
   41490,
   184295,
   15295,
   158100,
   26280,
   169085,
   28477,
   171282,
   2113,
   30674,
   173479,
   13098,
   41659,
   184464,
   15464,
   158269,
   26449,
   169254,
   85,
   28646,
   171451,
   2282,
   30843,
   173648,
   13267,
   41828,
   184633,
   16309,
   159114,
   27294,
   170099,
   930,
   29491,
   172296,
   3127,
   31688,
   174493,
   14112,
   42673,
   185478,
   14346,
   157151,
   25331,
   168136,
   27528,
   170333,
   1164,
   29725,
   172530,
   12149,
   40710,
   183515,
   15191,
   157996,
   26176,
   168981,
   28373,
   171178,
   2009,
   30570,
   173375,
   12994,
   41555,
   184360,
   15360,
   158165,
   26345,
   169150,
   28542,
   171347,
   2178,
   30739,
   173544,
   13163,
   41724,
   184529,
   15529,
   158334,
   26514,
   169319,
   150,
   28711,
   171516,
   2347,
   30908,
   173713,
   13332,
   41893,
   184698,
   16374,
   159179,
   27359,
   170164,
   995,
   29556,
   172361,
   3192,
   31753,
   174558,
   14177,
   42738,
   185543,
   14359,
   157164,
   25344,
   168149,
   27541,
   170346,
   1177,
   29738,
   172543,
   12162,
   40723,
   183528,
   15204,
   158009,
   26189,
   168994,
   28386,
   171191,
   2022,
   30583,
   173388,
   13007,
   41568,
   184373,
   15373,
   158178,
   26358,
   169163,
   28555,
   171360,
   2191,
   30752,
   173557,
   13176,
   41737,
   184542,
   15542,
   158347,
   26527,
   169332,
   163,
   28724,
   171529,
   2360,
   30921,
   173726,
   13345,
   41906,
   184711,
   16387,
   159192,
   27372,
   170177,
   1008,
   29569,
   172374,
   3205,
   31766,
   174571,
   14190,
   42751,
   185556,
   14372,
   157177,
   25357,
   168162,
   27554,
   170359,
   1190,
   29751,
   172556,
   12175,
   40736,
   183541,
   15217,
   158022,
   26202,
   169007,
   28399,
   171204,
   2035,
   30596,
   173401,
   13020,
   41581,
   184386,
   15386,
   158191,
   26371,
   169176,
   7,
   28568,
   171373,
   2204,
   30765,
   173570,
   13189,
   41750,
   184555,
   15555,
   158360,
   26540,
   169345,
   176,
   28737,
   171542,
   2373,
   30934,
   173739,
   13358,
   41919,
   184724,
   16400,
   159205,
   27385,
   170190,
   1021,
   29582,
   172387,
   3218,
   31779,
   174584,
   14203,
   42764,
   185569,
   14437,
   157242,
   25422,
   168227,
   27619,
   170424,
   1255,
   29816,
   172621,
   12240,
   40801,
   183606,
   15282,
   158087,
   26267,
   169072,
   28464,
   171269,
   2100,
   30661,
   173466,
   13085,
   41646,
   184451,
   15451,
   158256,
   26436,
   169241,
   72,
   28633,
   171438,
   2269,
   30830,
   173635,
   13254,
   41815,
   184620,
   15620,
   158425,
   26605,
   169410,
   241,
   28802,
   171607,
   2438,
   30999,
   173804,
   13423,
   41984,
   184789,
   16465,
   159270,
   27450,
   170255,
   1086,
   29647,
   172452,
   3283,
   31844,
   174649,
   14268,
   42829,
   185634,
   14286,
   157091,
   25271,
   168076,
   27468,
   170273,
   1104,
   29665,
   172470,
   12089,
   40650,
   183455,
   15131,
   157936,
   26116,
   168921,
   28313,
   171118,
   1949,
   30510,
   173315,
   12934,
   41495,
   184300,
   15300,
   158105,
   26285,
   169090,
   28482,
   171287,
   2118,
   30679,
   173484,
   13103,
   41664,
   184469,
   15469,
   158274,
   26454,
   169259,
   90,
   28651,
   171456,
   2287,
   30848,
   173653,
   13272,
   41833,
   184638,
   16314,
   159119,
   27299,
   170104,
   935,
   29496,
   172301,
   3132,
   31693,
   174498,
   14117,
   42678,
   185483,
   14351,
   157156,
   25336,
   168141,
   27533,
   170338,
   1169,
   29730,
   172535,
   12154,
   40715,
   183520,
   15196,
   158001,
   26181,
   168986,
   28378,
   171183,
   2014,
   30575,
   173380,
   12999,
   41560,
   184365,
   15365,
   158170,
   26350,
   169155,
   28547,
   171352,
   2183,
   30744,
   173549,
   13168,
   41729,
   184534,
   15534,
   158339,
   26519,
   169324,
   155,
   28716,
   171521,
   2352,
   30913,
   173718,
   13337,
   41898,
   184703,
   16379,
   159184,
   27364,
   170169,
   1000,
   29561,
   172366,
   3197,
   31758,
   174563,
   14182,
   42743,
   185548,
   14364,
   157169,
   25349,
   168154,
   27546,
   170351,
   1182,
   29743,
   172548,
   12167,
   40728,
   183533,
   15209,
   158014,
   26194,
   168999,
   28391,
   171196,
   2027,
   30588,
   173393,
   13012,
   41573,
   184378,
   15378,
   158183,
   26363,
   169168,
   28560,
   171365,
   2196,
   30757,
   173562,
   13181,
   41742,
   184547,
   15547,
   158352,
   26532,
   169337,
   168,
   28729,
   171534,
   2365,
   30926,
   173731,
   13350,
   41911,
   184716,
   16392,
   159197,
   27377,
   170182,
   1013,
   29574,
   172379,
   3210,
   31771,
   174576,
   14195,
   42756,
   185561,
   14377,
   157182,
   25362,
   168167,
   27559,
   170364,
   1195,
   29756,
   172561,
   12180,
   40741,
   183546,
   15222,
   158027,
   26207,
   169012,
   28404,
   171209,
   2040,
   30601,
   173406,
   13025,
   41586,
   184391,
   15391,
   158196,
   26376,
   169181,
   12,
   28573,
   171378,
   2209,
   30770,
   173575,
   13194,
   41755,
   184560,
   15560,
   158365,
   26545,
   169350,
   181,
   28742,
   171547,
   2378,
   30939,
   173744,
   13363,
   41924,
   184729,
   16405,
   159210,
   27390,
   170195,
   1026,
   29587,
   172392,
   3223,
   31784,
   174589,
   14208,
   42769,
   185574,
   14442,
   157247,
   25427,
   168232,
   27624,
   170429,
   1260,
   29821,
   172626,
   12245,
   40806,
   183611,
   15287,
   158092,
   26272,
   169077,
   28469,
   171274,
   2105,
   30666,
   173471,
   13090,
   41651,
   184456,
   15456,
   158261,
   26441,
   169246,
   77,
   28638,
   171443,
   2274,
   30835,
   173640,
   13259,
   41820,
   184625,
   15625,
   158430,
   26610,
   169415,
   246,
   28807,
   171612,
   2443,
   31004,
   173809,
   13428,
   41989,
   184794,
   16470,
   159275,
   27455,
   170260,
   1091,
   29652,
   172457,
   3288,
   31849,
   174654,
   14273,
   42834,
   185639,
   14287,
   157092,
   25272,
   168077,
   27469,
   170274,
   1105,
   29666,
   172471,
   12090,
   40651,
   183456,
   15132,
   157937,
   26117,
   168922,
   28314,
   171119,
   1950,
   30511,
   173316,
   12935,
   41496,
   184301,
   15301,
   158106,
   26286,
   169091,
   28483,
   171288,
   2119,
   30680,
   173485,
   13104,
   41665,
   184470,
   15470,
   158275,
   26455,
   169260,
   91,
   28652,
   171457,
   2288,
   30849,
   173654,
   13273,
   41834,
   184639,
   16315,
   159120,
   27300,
   170105,
   936,
   29497,
   172302,
   3133,
   31694,
   174499,
   14118,
   42679,
   185484,
   14352,
   157157,
   25337,
   168142,
   27534,
   170339,
   1170,
   29731,
   172536,
   12155,
   40716,
   183521,
   15197,
   158002,
   26182,
   168987,
   28379,
   171184,
   2015,
   30576,
   173381,
   13000,
   41561,
   184366,
   15366,
   158171,
   26351,
   169156,
   28548,
   171353,
   2184,
   30745,
   173550,
   13169,
   41730,
   184535,
   15535,
   158340,
   26520,
   169325,
   156,
   28717,
   171522,
   2353,
   30914,
   173719,
   13338,
   41899,
   184704,
   16380,
   159185,
   27365,
   170170,
   1001,
   29562,
   172367,
   3198,
   31759,
   174564,
   14183,
   42744,
   185549,
   14365,
   157170,
   25350,
   168155,
   27547,
   170352,
   1183,
   29744,
   172549,
   12168,
   40729,
   183534,
   15210,
   158015,
   26195,
   169000,
   28392,
   171197,
   2028,
   30589,
   173394,
   13013,
   41574,
   184379,
   15379,
   158184,
   26364,
   169169,
   28561,
   171366,
   2197,
   30758,
   173563,
   13182,
   41743,
   184548,
   15548,
   158353,
   26533,
   169338,
   169,
   28730,
   171535,
   2366,
   30927,
   173732,
   13351,
   41912,
   184717,
   16393,
   159198,
   27378,
   170183,
   1014,
   29575,
   172380,
   3211,
   31772,
   174577,
   14196,
   42757,
   185562,
   14378,
   157183,
   25363,
   168168,
   27560,
   170365,
   1196,
   29757,
   172562,
   12181,
   40742,
   183547,
   15223,
   158028,
   26208,
   169013,
   28405,
   171210,
   2041,
   30602,
   173407,
   13026,
   41587,
   184392,
   15392,
   158197,
   26377,
   169182,
   13,
   28574,
   171379,
   2210,
   30771,
   173576,
   13195,
   41756,
   184561,
   15561,
   158366,
   26546,
   169351,
   182,
   28743,
   171548,
   2379,
   30940,
   173745,
   13364,
   41925,
   184730,
   16406,
   159211,
   27391,
   170196,
   1027,
   29588,
   172393,
   3224,
   31785,
   174590,
   14209,
   42770,
   185575,
   14443,
   157248,
   25428,
   168233,
   27625,
   170430,
   1261,
   29822,
   172627,
   12246,
   40807,
   183612,
   15288,
   158093,
   26273,
   169078,
   28470,
   171275,
   2106,
   30667,
   173472,
   13091,
   41652,
   184457,
   15457,
   158262,
   26442,
   169247,
   78,
   28639,
   171444,
   2275,
   30836,
   173641,
   13260,
   41821,
   184626,
   15626,
   158431,
   26611,
   169416,
   247,
   28808,
   171613,
   2444,
   31005,
   173810,
   13429,
   41990,
   184795,
   16471,
   159276,
   27456,
   170261,
   1092,
   29653,
   172458,
   3289,
   31850,
   174655,
   14274,
   42835,
   185640,
   14288,
   157093,
   25273,
   168078,
   27470,
   170275,
   1106,
   29667,
   172472,
   12091,
   40652,
   183457,
   15133,
   157938,
   26118,
   168923,
   28315,
   171120,
   1951,
   30512,
   173317,
   12936,
   41497,
   184302,
   15302,
   158107,
   26287,
   169092,
   28484,
   171289,
   2120,
   30681,
   173486,
   13105,
   41666,
   184471,
   15471,
   158276,
   26456,
   169261,
   92,
   28653,
   171458,
   2289,
   30850,
   173655,
   13274,
   41835,
   184640,
   16316,
   159121,
   27301,
   170106,
   937,
   29498,
   172303,
   3134,
   31695,
   174500,
   14119,
   42680,
   185485,
   14353,
   157158,
   25338,
   168143,
   27535,
   170340,
   1171,
   29732,
   172537,
   12156,
   40717,
   183522,
   15198,
   158003,
   26183,
   168988,
   28380,
   171185,
   2016,
   30577,
   173382,
   13001,
   41562,
   184367,
   15367,
   158172,
   26352,
   169157,
   28549,
   171354,
   2185,
   30746,
   173551,
   13170,
   41731,
   184536,
   15536,
   158341,
   26521,
   169326,
   157,
   28718,
   171523,
   2354,
   30915,
   173720,
   13339,
   41900,
   184705,
   16381,
   159186,
   27366,
   170171,
   1002,
   29563,
   172368,
   3199,
   31760,
   174565,
   14184,
   42745,
   185550,
   14366,
   157171,
   25351,
   168156,
   27548,
   170353,
   1184,
   29745,
   172550,
   12169,
   40730,
   183535,
   15211,
   158016,
   26196,
   169001,
   28393,
   171198,
   2029,
   30590,
   173395,
   13014,
   41575,
   184380,
   15380,
   158185,
   26365,
   169170,
   1,
   28562,
   171367,
   2198,
   30759,
   173564,
   13183,
   41744,
   184549,
   15549,
   158354,
   26534,
   169339,
   170,
   28731,
   171536,
   2367,
   30928,
   173733,
   13352,
   41913,
   184718,
   16394,
   159199,
   27379,
   170184,
   1015,
   29576,
   172381,
   3212,
   31773,
   174578,
   14197,
   42758,
   185563,
   14379,
   157184,
   25364,
   168169,
   27561,
   170366,
   1197,
   29758,
   172563,
   12182,
   40743,
   183548,
   15224,
   158029,
   26209,
   169014,
   28406,
   171211,
   2042,
   30603,
   173408,
   13027,
   41588,
   184393,
   15393,
   158198,
   26378,
   169183,
   14,
   28575,
   171380,
   2211,
   30772,
   173577,
   13196,
   41757,
   184562,
   15562,
   158367,
   26547,
   169352,
   183,
   28744,
   171549,
   2380,
   30941,
   173746,
   13365,
   41926,
   184731,
   16407,
   159212,
   27392,
   170197,
   1028,
   29589,
   172394,
   3225,
   31786,
   174591,
   14210,
   42771,
   185576,
   14444,
   157249,
   25429,
   168234,
   27626,
   170431,
   1262,
   29823,
   172628,
   12247,
   40808,
   183613,
   15289,
   158094,
   26274,
   169079,
   28471,
   171276,
   2107,
   30668,
   173473,
   13092,
   41653,
   184458,
   15458,
   158263,
   26443,
   169248,
   79,
   28640,
   171445,
   2276,
   30837,
   173642,
   13261,
   41822,
   184627,
   15627,
   158432,
   26612,
   169417,
   248,
   28809,
   171614,
   2445,
   31006,
   173811,
   13430,
   41991,
   184796,
   16472,
   159277,
   27457,
   170262,
   1093,
   29654,
   172459,
   3290,
   31851,
   174656,
   14275,
   42836,
   185641,
   14293,
   157098,
   25278,
   168083,
   27475,
   170280,
   1111,
   29672,
   172477,
   12096,
   40657,
   183462,
   15138,
   157943,
   26123,
   168928,
   28320,
   171125,
   1956,
   30517,
   173322,
   12941,
   41502,
   184307,
   15307,
   158112,
   26292,
   169097,
   28489,
   171294,
   2125,
   30686,
   173491,
   13110,
   41671,
   184476,
   15476,
   158281,
   26461,
   169266,
   97,
   28658,
   171463,
   2294,
   30855,
   173660,
   13279,
   41840,
   184645,
   16321,
   159126,
   27306,
   170111,
   942,
   29503,
   172308,
   3139,
   31700,
   174505,
   14124,
   42685,
   185490,
   14358,
   157163,
   25343,
   168148,
   27540,
   170345,
   1176,
   29737,
   172542,
   12161,
   40722,
   183527,
   15203,
   158008,
   26188,
   168993,
   28385,
   171190,
   2021,
   30582,
   173387,
   13006,
   41567,
   184372,
   15372,
   158177,
   26357,
   169162,
   28554,
   171359,
   2190,
   30751,
   173556,
   13175,
   41736,
   184541,
   15541,
   158346,
   26526,
   169331,
   162,
   28723,
   171528,
   2359,
   30920,
   173725,
   13344,
   41905,
   184710,
   16386,
   159191,
   27371,
   170176,
   1007,
   29568,
   172373,
   3204,
   31765,
   174570,
   14189,
   42750,
   185555,
   14371,
   157176,
   25356,
   168161,
   27553,
   170358,
   1189,
   29750,
   172555,
   12174,
   40735,
   183540,
   15216,
   158021,
   26201,
   169006,
   28398,
   171203,
   2034,
   30595,
   173400,
   13019,
   41580,
   184385,
   15385,
   158190,
   26370,
   169175,
   6,
   28567,
   171372,
   2203,
   30764,
   173569,
   13188,
   41749,
   184554,
   15554,
   158359,
   26539,
   169344,
   175,
   28736,
   171541,
   2372,
   30933,
   173738,
   13357,
   41918,
   184723,
   16399,
   159204,
   27384,
   170189,
   1020,
   29581,
   172386,
   3217,
   31778,
   174583,
   14202,
   42763,
   185568,
   14384,
   157189,
   25369,
   168174,
   27566,
   170371,
   1202,
   29763,
   172568,
   12187,
   40748,
   183553,
   15229,
   158034,
   26214,
   169019,
   28411,
   171216,
   2047,
   30608,
   173413,
   13032,
   41593,
   184398,
   15398,
   158203,
   26383,
   169188,
   19,
   28580,
   171385,
   2216,
   30777,
   173582,
   13201,
   41762,
   184567,
   15567,
   158372,
   26552,
   169357,
   188,
   28749,
   171554,
   2385,
   30946,
   173751,
   13370,
   41931,
   184736,
   16412,
   159217,
   27397,
   170202,
   1033,
   29594,
   172399,
   3230,
   31791,
   174596,
   14215,
   42776,
   185581,
   14449,
   157254,
   25434,
   168239,
   27631,
   170436,
   1267,
   29828,
   172633,
   12252,
   40813,
   183618,
   15294,
   158099,
   26279,
   169084,
   28476,
   171281,
   2112,
   30673,
   173478,
   13097,
   41658,
   184463,
   15463,
   158268,
   26448,
   169253,
   84,
   28645,
   171450,
   2281,
   30842,
   173647,
   13266,
   41827,
   184632,
   15632,
   158437,
   26617,
   169422,
   253,
   28814,
   171619,
   2450,
   31011,
   173816,
   13435,
   41996,
   184801,
   16477,
   159282,
   27462,
   170267,
   1098,
   29659,
   172464,
   3295,
   31856,
   174661,
   14280,
   42841,
   185646]

theorem Dpos_eq : Dpos = DposEnum := by decide


abbrev F_B : List (Z7Point 5) :=
  [mk5 3 6 0 0 0,
   mk5 3 4 1 0 0,
   mk5 1 0 2 0 0,
   mk5 1 5 3 0 0,
   mk5 0 1 4 0 0,
   mk5 5 2 4 0 0,
   mk5 6 2 6 0 0,
   mk5 4 3 6 0 0,
   mk5 1 0 0 1 0,
   mk5 1 5 1 1 0,
   mk5 6 1 2 1 0,
   mk5 4 2 2 1 0,
   mk5 3 3 4 1 0,
   mk5 2 6 5 1 0,
   mk5 2 4 6 1 0,
   mk5 4 1 0 2 0,
   mk5 2 2 2 2 0,
   mk5 1 4 4 2 0,
   mk5 5 0 5 2 0,
   mk5 0 6 5 2 0,
   mk5 0 4 6 2 0,
   mk5 5 5 6 2 0,
   mk5 2 2 0 3 0,
   mk5 0 3 2 3 0,
   mk5 4 0 3 3 0,
   mk5 6 6 3 3 0,
   mk5 6 4 4 3 0,
   mk5 4 5 4 3 0,
   mk5 3 1 5 3 0,
   mk5 0 3 0 4 0,
   mk5 5 4 0 4 0,
   mk5 4 0 1 4 0,
   mk5 3 5 2 4 0,
   mk5 2 1 3 4 0,
   mk5 1 2 5 4 0,
   mk5 5 6 6 4 0,
   mk5 3 5 0 5 0,
   mk5 2 1 1 5 0,
   mk5 0 2 3 5 0,
   mk5 5 3 3 5 0,
   mk5 4 6 4 5 0,
   mk5 6 3 5 5 0,
   mk5 4 4 5 5 0,
   mk5 3 0 6 5 0,
   mk5 0 2 1 6 0,
   mk5 5 3 1 6 0,
   mk5 3 6 2 6 0,
   mk5 3 4 3 6 0,
   mk5 2 0 4 6 0,
   mk5 2 5 5 6 0,
   mk5 1 1 6 6 0,
   mk5 2 2 1 0 1,
   mk5 5 6 2 0 1,
   mk5 0 3 3 0 1,
   mk5 5 4 3 0 1,
   mk5 4 0 4 0 1,
   mk5 6 6 4 0 1,
   mk5 6 4 5 0 1,
   mk5 4 5 5 0 1,
   mk5 3 1 6 0 1,
   mk5 0 3 1 1 1,
   mk5 5 4 1 1 1,
   mk5 3 0 2 1 1,
   mk5 3 5 3 1 1,
   mk5 2 1 4 1 1,
   mk5 1 2 6 1 1,
   mk5 3 6 0 2 1,
   mk5 3 4 1 2 1,
   mk5 1 0 2 2 1,
   mk5 0 2 4 2 1,
   mk5 5 2 4 2 1,
   mk5 4 3 6 2 1,
   mk5 1 0 0 3 1,
   mk5 6 1 0 3 1,
   mk5 1 5 1 3 1,
   mk5 6 1 2 3 1,
   mk5 4 2 2 3 1,
   mk5 3 3 4 3 1,
   mk5 2 6 5 3 1,
   mk5 2 4 6 3 1,
   mk5 4 2 0 4 1,
   mk5 2 3 2 4 1,
   mk5 1 6 3 4 1,
   mk5 1 4 4 4 1,
   mk5 0 0 5 4 1,
   mk5 5 1 5 4 1,
   mk5 0 5 6 4 1,
   mk5 2 3 0 5 1,
   mk5 6 0 1 5 1,
   mk5 1 6 1 5 1,
   mk5 0 4 2 5 1,
   mk5 5 5 2 5 1,
   mk5 6 0 3 5 1,
   mk5 4 1 3 5 1,
   mk5 6 5 4 5 1,
   mk5 3 2 5 5 1,
   mk5 0 4 0 6 1,
   mk5 5 5 0 6 1,
   mk5 4 1 1 6 1,
   mk5 2 2 3 6 1,
   mk5 1 3 5 6 1,
   mk5 5 0 6 6 1,
   mk5 0 6 6 6 1,
   mk5 2 4 0 0 2,
   mk5 1 0 1 0 2,
   mk5 6 1 1 0 2,
   mk5 0 5 2 0 2,
   mk5 6 1 3 0 2,
   mk5 4 2 3 0 2,
   mk5 3 3 5 0 2,
   mk5 2 6 6 0 2,
   mk5 0 5 0 1 2,
   mk5 5 6 0 1 2,
   mk5 4 2 1 1 2,
   mk5 2 3 3 1 2,
   mk5 1 6 4 1 2,
   mk5 1 4 5 1 2,
   mk5 0 0 6 1 2,
   mk5 5 1 6 1 2,
   mk5 2 2 1 2 2,
   mk5 5 6 2 2 2,
   mk5 0 4 3 2 2,
   mk5 5 4 3 2 2,
   mk5 4 0 4 2 2,
   mk5 6 0 4 2 2,
   mk5 4 5 5 2 2,
   mk5 6 5 5 2 2,
   mk5 3 1 6 2 2,
   mk5 5 6 0 3 2,
   mk5 0 3 1 3 2,
   mk5 5 4 1 3 2,
   mk5 3 0 2 3 2,
   mk5 3 5 3 3 2,
   mk5 2 1 4 3 2,
   mk5 1 2 6 3 2,
   mk5 6 3 6 3 2,
   mk5 3 0 0 4 2,
   mk5 3 5 1 4 2,
   mk5 1 1 2 4 2,
   mk5 0 2 4 4 2,
   mk5 5 3 4 4 2,
   mk5 4 6 5 4 2,
   mk5 4 4 6 4 2,
   mk5 1 1 0 5 2,
   mk5 6 2 0 5 2,
   mk5 6 2 2 5 2,
   mk5 4 3 2 5 2,
   mk5 3 6 3 5 2,
   mk5 3 4 4 5 2,
   mk5 2 0 5 5 2,
   mk5 2 5 6 5 2,
   mk5 4 3 0 6 2,
   mk5 3 6 1 6 2,
   mk5 2 4 2 6 2,
   mk5 1 0 3 6 2,
   mk5 1 5 4 6 2,
   mk5 0 1 5 6 2,
   mk5 5 2 5 6 2,
   mk5 1 2 0 0 3,
   mk5 6 3 2 0 3,
   mk5 4 4 2 0 3,
   mk5 3 0 3 0 3,
   mk5 3 5 4 0 3,
   mk5 2 1 5 0 3,
   mk5 6 3 0 1 3,
   mk5 4 4 0 1 3,
   mk5 3 0 1 1 3,
   mk5 2 5 2 1 3,
   mk5 1 1 3 1 3,
   mk5 0 2 5 1 3,
   mk5 5 3 5 1 3,
   mk5 2 4 0 2 3,
   mk5 6 1 1 2 3,
   mk5 0 6 2 2 3,
   mk5 4 2 3 2 3,
   mk5 6 2 3 2 3,
   mk5 3 3 5 2 3,
   mk5 2 6 6 2 3,
   mk5 0 5 0 3 3,
   mk5 4 2 1 3 3,
   mk5 2 3 3 3 3,
   mk5 1 6 4 3 3,
   mk5 1 4 5 3 3,
   mk5 0 0 6 3 3,
   mk5 5 1 6 3 3,
   mk5 2 3 1 4 3,
   mk5 5 0 2 4 3,
   mk5 0 6 2 4 3,
   mk5 0 4 3 4 3,
   mk5 5 5 3 4 3,
   mk5 6 0 4 4 3,
   mk5 4 1 4 4 3,
   mk5 6 5 5 4 3,
   mk5 3 2 6 4 3,
   mk5 5 0 0 5 3,
   mk5 0 6 0 5 3,
   mk5 0 4 1 5 3,
   mk5 5 5 1 5 3,
   mk5 3 1 2 5 3,
   mk5 2 2 4 5 3,
   mk5 1 3 6 5 3,
   mk5 3 1 0 6 3,
   mk5 1 2 2 6 3,
   mk5 0 3 4 6 3,
   mk5 5 4 4 6 3,
   mk5 4 0 5 6 3,
   mk5 6 6 5 6 3,
   mk5 6 4 6 6 3,
   mk5 4 5 6 6 3,
   mk5 1 4 0 0 4,
   mk5 0 0 1 0 4,
   mk5 5 1 1 0 4,
   mk5 3 2 3 0 4,
   mk5 2 3 5 0 4,
   mk5 1 6 6 0 4,
   mk5 6 5 0 1 4,
   mk5 3 2 1 1 4,
   mk5 1 3 3 1 4,
   mk5 5 0 4 1 4,
   mk5 0 6 4 1 4,
   mk5 0 4 5 1 4,
   mk5 5 5 5 1 4,
   mk5 6 0 6 1 4,
   mk5 4 1 6 1 4,
   mk5 1 2 1 2 4,
   mk5 5 6 2 2 4,
   mk5 4 4 3 2 4,
   mk5 6 4 3 2 4,
   mk5 3 0 4 2 4,
   mk5 2 1 6 2 4,
   mk5 4 6 0 3 4,
   mk5 6 3 1 3 4,
   mk5 4 4 1 3 4,
   mk5 2 0 2 3 4,
   mk5 2 5 2 3 4,
   mk5 1 1 4 3 4,
   mk5 0 2 6 3 4,
   mk5 5 3 6 3 4,
   mk5 2 0 0 4 4,
   mk5 2 5 0 4 4,
   mk5 0 1 2 4 4,
   mk5 6 2 4 4 4,
   mk5 3 4 5 4 4,
   mk5 3 6 5 4 4,
   mk5 0 1 0 5 4,
   mk5 5 2 0 5 4,
   mk5 2 4 3 5 4,
   mk5 2 6 3 5 4,
   mk5 1 0 5 5 4,
   mk5 1 5 5 5 4,
   mk5 3 3 0 6 4,
   mk5 2 6 1 6 4,
   mk5 0 0 3 6 4,
   mk5 5 1 3 6 4,
   mk5 0 5 3 6 4,
   mk5 6 1 5 6 4,
   mk5 4 2 5 6 4,
   mk5 0 2 0 0 5,
   mk5 5 3 1 0 5,
   mk5 4 6 1 0 5,
   mk5 3 4 2 0 5,
   mk5 2 0 3 0 5,
   mk5 2 5 4 0 5,
   mk5 1 1 5 0 5,
   mk5 3 4 0 1 5,
   mk5 2 0 1 1 5,
   mk5 1 5 2 1 5,
   mk5 0 1 3 1 5,
   mk5 5 2 3 1 5,
   mk5 6 2 5 1 5,
   mk5 4 3 5 1 5,
   mk5 3 6 6 1 5,
   mk5 1 4 0 2 5,
   mk5 0 0 1 2 5,
   mk5 5 1 1 2 5,
   mk5 3 2 3 2 5,
   mk5 2 5 4 2 5,
   mk5 2 3 5 2 5,
   mk5 1 6 6 2 5,
   mk5 6 5 0 3 5,
   mk5 3 2 1 3 5,
   mk5 1 3 3 3 5,
   mk5 5 0 4 3 5,
   mk5 0 6 4 3 5,
   mk5 0 4 5 3 5,
   mk5 5 5 5 3 5,
   mk5 6 0 6 3 5,
   mk5 4 1 6 3 5,
   mk5 1 3 1 4 5,
   mk5 4 0 2 4 5,
   mk5 6 6 2 4 5,
   mk5 6 4 3 4 5,
   mk5 4 5 3 4 5,
   mk5 3 1 4 4 5,
   mk5 2 2 6 4 5,
   mk5 4 0 0 5 5,
   mk5 6 6 0 5 5,
   mk5 6 4 1 5 5,
   mk5 4 5 1 5 5,
   mk5 2 1 2 5 5,
   mk5 1 2 4 5 5,
   mk5 5 6 5 5 5,
   mk5 0 3 6 5 5,
   mk5 5 4 6 5 5,
   mk5 2 1 0 6 5,
   mk5 0 2 2 6 5,
   mk5 4 6 3 6 5,
   mk5 6 3 4 6 5,
   mk5 4 4 4 6 5,
   mk5 3 0 5 6 5,
   mk5 3 5 6 6 5,
   mk5 6 0 0 0 6,
   mk5 4 1 0 0 6,
   mk5 6 5 1 0 6,
   mk5 2 2 2 0 6,
   mk5 1 3 4 0 6,
   mk5 5 0 5 0 6,
   mk5 0 6 5 0 6,
   mk5 0 4 6 0 6,
   mk5 5 5 6 0 6,
   mk5 2 2 0 1 6,
   mk5 0 3 2 1 6,
   mk5 4 0 3 1 6,
   mk5 6 6 3 1 6,
   mk5 6 4 4 1 6,
   mk5 4 5 4 1 6,
   mk5 3 1 5 1 6,
   mk5 0 2 0 2 6,
   mk5 5 3 0 2 6,
   mk5 4 6 1 2 6,
   mk5 3 4 2 2 6,
   mk5 2 0 3 2 6,
   mk5 1 1 5 2 6,
   mk5 3 4 0 3 6,
   mk5 2 0 1 3 6,
   mk5 1 5 2 3 6,
   mk5 0 1 3 3 6,
   mk5 5 2 3 3 6,
   mk5 6 2 5 3 6,
   mk5 4 3 5 3 6,
   mk5 3 6 6 3 6,
   mk5 1 5 0 4 6,
   mk5 0 1 1 4 6,
   mk5 5 2 1 4 6,
   mk5 3 3 3 4 6,
   mk5 2 6 4 4 6,
   mk5 2 4 5 4 6,
   mk5 1 0 6 4 6,
   mk5 3 3 1 5 6,
   mk5 1 6 2 5 6,
   mk5 1 4 3 5 6,
   mk5 0 0 4 5 6,
   mk5 5 1 4 5 6,
   mk5 0 5 5 5 6,
   mk5 6 1 6 5 6,
   mk5 4 2 6 5 6,
   mk5 1 6 0 6 6,
   mk5 1 4 1 6 6,
   mk5 6 0 2 6 6,
   mk5 4 1 2 6 6,
   mk5 6 5 3 6 6,
   mk5 3 2 4 6 6,
   mk5 2 3 6 6 6]


abbrev F_R : List (Z7Point 5) :=
  [mk5 6 6 1 2 0,
   mk5 5 6 3 6 3,
   mk5 4 3 3 4 4,
   mk5 5 4 2 2 6]


abbrev F_Q : List (Z7Point 5) :=
  [mk5 6 6 1 3 0,
   mk5 5 4 2 3 0,
   mk5 5 6 2 0 3,
   mk5 4 3 2 5 4]


abbrev F_X0 : List (Z7Point 5) :=
  [mk5 1 0 0 0 0,
   mk5 1 5 1 0 0,
   mk5 6 1 2 0 0,
   mk5 4 2 2 0 0,
   mk5 3 3 4 0 0,
   mk5 2 6 5 0 0,
   mk5 2 4 6 0 0,
   mk5 4 1 0 1 0,
   mk5 2 2 2 1 0,
   mk5 1 4 4 1 0,
   mk5 5 0 5 1 0,
   mk5 0 6 5 1 0,
   mk5 0 4 6 1 0,
   mk5 5 5 6 1 0,
   mk5 2 2 0 2 0,
   mk5 0 3 2 2 0,
   mk5 4 0 3 2 0,
   mk5 6 6 3 2 0,
   mk5 6 4 4 2 0,
   mk5 4 5 4 2 0,
   mk5 3 1 5 2 0,
   mk5 0 3 0 3 0,
   mk5 5 4 0 3 0,
   mk5 4 0 1 3 0,
   mk5 3 5 2 3 0,
   mk5 2 1 3 3 0,
   mk5 1 2 5 3 0,
   mk5 5 6 6 3 0,
   mk5 3 5 0 4 0,
   mk5 2 1 1 4 0,
   mk5 0 2 3 4 0,
   mk5 4 6 4 4 0,
   mk5 6 3 5 4 0,
   mk5 4 4 5 4 0,
   mk5 3 0 6 4 0,
   mk5 0 2 1 5 0,
   mk5 5 3 1 5 0,
   mk5 3 6 2 5 0,
   mk5 3 4 3 5 0,
   mk5 2 0 4 5 0,
   mk5 2 5 5 5 0,
   mk5 1 1 6 5 0,
   mk5 3 6 0 6 0,
   mk5 3 4 1 6 0,
   mk5 1 0 2 6 0,
   mk5 1 5 3 6 0,
   mk5 0 1 4 6 0,
   mk5 5 2 4 6 0,
   mk5 6 2 6 6 0,
   mk5 4 3 6 6 0,
   mk5 0 3 1 0 1,
   mk5 5 4 1 0 1,
   mk5 3 0 2 0 1,
   mk5 3 5 3 0 1,
   mk5 2 1 4 0 1,
   mk5 1 2 6 0 1,
   mk5 3 6 0 1 1,
   mk5 3 4 1 1 1,
   mk5 1 0 2 1 1,
   mk5 0 2 4 1 1,
   mk5 5 2 4 1 1,
   mk5 4 3 6 1 1,
   mk5 1 0 0 2 1,
   mk5 6 1 0 2 1,
   mk5 1 5 1 2 1,
   mk5 6 1 2 2 1,
   mk5 4 2 2 2 1,
   mk5 3 3 4 2 1,
   mk5 2 6 5 2 1,
   mk5 2 4 6 2 1,
   mk5 4 2 0 3 1,
   mk5 2 3 2 3 1,
   mk5 1 6 3 3 1,
   mk5 1 4 4 3 1,
   mk5 0 0 5 3 1,
   mk5 5 1 5 3 1,
   mk5 0 5 6 3 1,
   mk5 2 3 0 4 1,
   mk5 1 6 1 4 1,
   mk5 0 4 2 4 1,
   mk5 6 0 3 4 1,
   mk5 4 1 3 4 1,
   mk5 6 5 4 4 1,
   mk5 3 2 5 4 1,
   mk5 0 4 0 5 1,
   mk5 5 5 0 5 1,
   mk5 4 1 1 5 1,
   mk5 2 2 3 5 1,
   mk5 1 3 5 5 1,
   mk5 5 0 6 5 1,
   mk5 0 6 6 5 1,
   mk5 2 2 1 6 1,
   mk5 5 6 2 6 1,
   mk5 0 3 3 6 1,
   mk5 5 4 3 6 1,
   mk5 4 0 4 6 1,
   mk5 6 6 4 6 1,
   mk5 6 4 5 6 1,
   mk5 4 5 5 6 1,
   mk5 3 1 6 6 1,
   mk5 0 5 0 0 2,
   mk5 5 6 0 0 2,
   mk5 4 2 1 0 2,
   mk5 2 3 3 0 2,
   mk5 1 6 4 0 2,
   mk5 1 4 5 0 2,
   mk5 0 0 6 0 2,
   mk5 5 1 6 0 2,
   mk5 2 2 1 1 2,
   mk5 0 4 3 1 2,
   mk5 5 4 3 1 2,
   mk5 4 0 4 1 2,
   mk5 6 0 4 1 2,
   mk5 4 5 5 1 2,
   mk5 6 5 5 1 2,
   mk5 3 1 6 1 2,
   mk5 5 6 0 2 2,
   mk5 0 3 1 2 2,
   mk5 5 4 1 2 2,
   mk5 3 0 2 2 2,
   mk5 3 5 3 2 2,
   mk5 2 1 4 2 2,
   mk5 1 2 6 2 2,
   mk5 6 3 6 2 2,
   mk5 3 0 0 3 2,
   mk5 3 5 1 3 2,
   mk5 1 1 2 3 2,
   mk5 0 2 4 3 2,
   mk5 5 3 4 3 2,
   mk5 4 6 5 3 2,
   mk5 4 4 6 3 2,
   mk5 1 1 0 4 2,
   mk5 6 2 0 4 2,
   mk5 6 2 2 4 2,
   mk5 4 3 2 4 2,
   mk5 3 6 3 4 2,
   mk5 3 4 4 4 2,
   mk5 2 0 5 4 2,
   mk5 2 5 6 4 2,
   mk5 4 3 0 5 2,
   mk5 3 6 1 5 2,
   mk5 2 4 2 5 2,
   mk5 1 0 3 5 2,
   mk5 1 5 4 5 2,
   mk5 0 1 5 5 2,
   mk5 5 2 5 5 2,
   mk5 2 4 0 6 2,
   mk5 1 0 1 6 2,
   mk5 6 1 1 6 2,
   mk5 0 5 2 6 2,
   mk5 6 1 3 6 2,
   mk5 4 2 3 6 2,
   mk5 3 3 5 6 2,
   mk5 2 6 6 6 2,
   mk5 6 3 0 0 3,
   mk5 4 4 0 0 3,
   mk5 3 0 1 0 3,
   mk5 2 5 2 0 3,
   mk5 1 1 3 0 3,
   mk5 0 2 5 0 3,
   mk5 5 3 5 0 3,
   mk5 2 4 0 1 3,
   mk5 6 1 1 1 3,
   mk5 0 6 2 1 3,
   mk5 4 2 3 1 3,
   mk5 6 2 3 1 3,
   mk5 3 3 5 1 3,
   mk5 2 6 6 1 3,
   mk5 0 5 0 2 3,
   mk5 4 2 1 2 3,
   mk5 2 3 3 2 3,
   mk5 1 6 4 2 3,
   mk5 1 4 5 2 3,
   mk5 0 0 6 2 3,
   mk5 5 1 6 2 3,
   mk5 2 3 1 3 3,
   mk5 5 0 2 3 3,
   mk5 0 6 2 3 3,
   mk5 0 4 3 3 3,
   mk5 5 5 3 3 3,
   mk5 6 0 4 3 3,
   mk5 4 1 4 3 3,
   mk5 6 5 5 3 3,
   mk5 3 2 6 3 3,
   mk5 5 0 0 4 3,
   mk5 0 6 0 4 3,
   mk5 0 4 1 4 3,
   mk5 5 5 1 4 3,
   mk5 3 1 2 4 3,
   mk5 2 2 4 4 3,
   mk5 1 3 6 4 3,
   mk5 3 1 0 5 3,
   mk5 1 2 2 5 3,
   mk5 0 3 4 5 3,
   mk5 4 0 5 5 3,
   mk5 6 6 5 5 3,
   mk5 6 4 6 5 3,
   mk5 4 5 6 5 3,
   mk5 1 2 0 6 3,
   mk5 6 3 2 6 3,
   mk5 3 0 3 6 3,
   mk5 3 5 4 6 3,
   mk5 2 1 5 6 3,
   mk5 6 5 0 0 4,
   mk5 3 2 1 0 4,
   mk5 1 3 3 0 4,
   mk5 0 6 4 0 4,
   mk5 0 4 5 0 4,
   mk5 5 5 5 0 4,
   mk5 6 0 6 0 4,
   mk5 4 1 6 0 4,
   mk5 1 2 1 1 4,
   mk5 4 4 3 1 4,
   mk5 6 4 3 1 4,
   mk5 3 0 4 1 4,
   mk5 2 1 6 1 4,
   mk5 4 6 0 2 4,
   mk5 6 3 1 2 4,
   mk5 4 4 1 2 4,
   mk5 2 0 2 2 4,
   mk5 2 5 2 2 4,
   mk5 1 1 4 2 4,
   mk5 0 2 6 2 4,
   mk5 5 3 6 2 4,
   mk5 2 0 0 3 4,
   mk5 2 5 0 3 4,
   mk5 0 1 2 3 4,
   mk5 6 2 4 3 4,
   mk5 3 4 5 3 4,
   mk5 3 6 5 3 4,
   mk5 0 1 0 4 4,
   mk5 5 2 0 4 4,
   mk5 2 4 3 4 4,
   mk5 2 6 3 4 4,
   mk5 1 0 5 4 4,
   mk5 1 5 5 4 4,
   mk5 3 3 0 5 4,
   mk5 2 6 1 5 4,
   mk5 0 0 3 5 4,
   mk5 5 1 3 5 4,
   mk5 0 5 3 5 4,
   mk5 6 1 5 5 4,
   mk5 4 2 5 5 4,
   mk5 1 4 0 6 4,
   mk5 0 0 1 6 4,
   mk5 5 1 1 6 4,
   mk5 2 3 5 6 4,
   mk5 1 6 6 6 4,
   mk5 3 4 0 0 5,
   mk5 2 0 1 0 5,
   mk5 1 5 2 0 5,
   mk5 0 1 3 0 5,
   mk5 5 2 3 0 5,
   mk5 6 2 5 0 5,
   mk5 4 3 5 0 5,
   mk5 3 6 6 0 5,
   mk5 1 4 0 1 5,
   mk5 0 0 1 1 5,
   mk5 5 1 1 1 5,
   mk5 3 2 3 1 5,
   mk5 2 5 4 1 5,
   mk5 2 3 5 1 5,
   mk5 1 6 6 1 5,
   mk5 6 5 0 2 5,
   mk5 3 2 1 2 5,
   mk5 1 3 3 2 5,
   mk5 5 0 4 2 5,
   mk5 0 6 4 2 5,
   mk5 0 4 5 2 5,
   mk5 5 5 5 2 5,
   mk5 6 0 6 2 5,
   mk5 4 1 6 2 5,
   mk5 1 3 1 3 5,
   mk5 4 0 2 3 5,
   mk5 6 6 2 3 5,
   mk5 3 1 4 3 5,
   mk5 2 2 6 3 5,
   mk5 4 0 0 4 5,
   mk5 6 6 0 4 5,
   mk5 6 4 1 4 5,
   mk5 4 5 1 4 5,
   mk5 2 1 2 4 5,
   mk5 1 2 4 4 5,
   mk5 5 6 5 4 5,
   mk5 0 3 6 4 5,
   mk5 5 4 6 4 5,
   mk5 2 1 0 5 5,
   mk5 0 2 2 5 5,
   mk5 4 6 3 5 5,
   mk5 6 3 4 5 5,
   mk5 3 0 5 5 5,
   mk5 3 5 6 5 5,
   mk5 0 2 0 6 5,
   mk5 4 6 1 6 5,
   mk5 2 0 3 6 5,
   mk5 2 5 4 6 5,
   mk5 1 1 5 6 5,
   mk5 2 2 0 0 6,
   mk5 0 3 2 0 6,
   mk5 4 0 3 0 6,
   mk5 6 6 3 0 6,
   mk5 6 4 4 0 6,
   mk5 4 5 4 0 6,
   mk5 3 1 5 0 6,
   mk5 0 2 0 1 6,
   mk5 5 3 0 1 6,
   mk5 4 6 1 1 6,
   mk5 3 4 2 1 6,
   mk5 2 0 3 1 6,
   mk5 1 1 5 1 6,
   mk5 3 4 0 2 6,
   mk5 2 0 1 2 6,
   mk5 1 5 2 2 6,
   mk5 0 1 3 2 6,
   mk5 5 2 3 2 6,
   mk5 6 2 5 2 6,
   mk5 4 3 5 2 6,
   mk5 3 6 6 2 6,
   mk5 1 5 0 3 6,
   mk5 0 1 1 3 6,
   mk5 5 2 1 3 6,
   mk5 3 3 3 3 6,
   mk5 2 6 4 3 6,
   mk5 2 4 5 3 6,
   mk5 1 0 6 3 6,
   mk5 3 3 1 4 6,
   mk5 1 6 2 4 6,
   mk5 1 4 3 4 6,
   mk5 0 0 4 4 6,
   mk5 5 1 4 4 6,
   mk5 0 5 5 4 6,
   mk5 6 1 6 4 6,
   mk5 4 2 6 4 6,
   mk5 1 6 0 5 6,
   mk5 1 4 1 5 6,
   mk5 6 0 2 5 6,
   mk5 4 1 2 5 6,
   mk5 6 5 3 5 6,
   mk5 3 2 4 5 6,
   mk5 2 3 6 5 6,
   mk5 6 0 0 6 6,
   mk5 4 1 0 6 6,
   mk5 6 5 1 6 6,
   mk5 2 2 2 6 6,
   mk5 1 3 4 6 6,
   mk5 5 0 5 6 6,
   mk5 0 6 5 6 6,
   mk5 0 4 6 6 6,
   mk5 5 5 6 6 6]


abbrev F_XH : List (Z7Point 5) :=
  [mk5 6 6 1 1 0,
   mk5 5 6 3 5 3,
   mk5 5 4 4 5 3,
   mk5 5 0 4 0 4,
   mk5 4 3 3 3 4,
   mk5 6 4 3 3 5,
   mk5 4 5 3 3 5,
   mk5 4 4 4 5 5,
   mk5 5 4 2 1 6]


abbrev F_XV : List (Z7Point 5) :=
  [mk5 5 3 3 4 0,
   mk5 6 0 1 4 1,
   mk5 5 5 2 4 1,
   mk5 5 6 2 1 2,
   mk5 4 4 2 6 3,
   mk5 5 6 2 1 4,
   mk5 3 2 3 6 4,
   mk5 5 3 1 6 5,
   mk5 3 4 2 6 5]


abbrev U1 : List (Z7Point 5) := F_B ++ F_R

abbrev U2 : List (Z7Point 5) := F_B ++ F_Q

abbrev U3 : List (Z7Point 5) := F_XH ++ F_XV

abbrev U4 : List (Z7Point 5) := (F_R ++ F_X0) ++ F_XV

abbrev U5 : List (Z7Point 5) := (F_Q ++ F_X0) ++ F_XH


/-! ## kernel bit-mask checks (the only non-linear computations) -/


theorem checkU1 : checkAux (maskOf (U1.map enc5)) Dpos = true := by decide


theorem checkU2 : checkAux (maskOf (U2.map enc5)) Dpos = true := by decide


theorem checkU3 : checkAux (maskOf (U3.map enc5)) Dpos = true := by decide


theorem checkU4 : checkAux (maskOf (U4.map enc5)) Dpos = true := by decide


theorem checkU5 : checkAux (maskOf (U5.map enc5)) Dpos = true := by decide


theorem sb_B : sortedB (F_B.map enc5) = true := by decide

theorem sb_R : sortedB (F_R.map enc5) = true := by decide

theorem sb_Q : sortedB (F_Q.map enc5) = true := by decide

theorem sb_X0 : sortedB (F_X0.map enc5) = true := by decide

theorem sb_XH : sortedB (F_XH.map enc5) = true := by decide

theorem sb_XV : sortedB (F_XV.map enc5) = true := by decide



theorem dm_B_R : (maskOf (F_B.map enc5) &&& maskOf (F_R.map enc5)) == 0 := by decide

theorem dm_B_Q : (maskOf (F_B.map enc5) &&& maskOf (F_Q.map enc5)) == 0 := by decide

theorem dm_X0_XH : (maskOf (F_X0.map enc5) &&& maskOf (F_XH.map enc5)) == 0 := by decide

theorem dm_X0_XV : (maskOf (F_X0.map enc5) &&& maskOf (F_XV.map enc5)) == 0 := by decide

theorem dm_R_X0 : (maskOf (F_R.map enc5) &&& maskOf (F_X0.map enc5)) == 0 := by decide

theorem dm_X0_Q : (maskOf (F_X0.map enc5) &&& maskOf (F_Q.map enc5)) == 0 := by decide

theorem dm_R_XV : (maskOf (F_R.map enc5) &&& maskOf (F_XV.map enc5)) == 0 := by decide

theorem dm_XH_XV : (maskOf (F_XH.map enc5) &&& maskOf (F_XV.map enc5)) == 0 := by decide

theorem dm_XH_Q : (maskOf (F_XH.map enc5) &&& maskOf (F_Q.map enc5)) == 0 := by decide



/-! ## component facts -/


theorem nd_B : F_B.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_B)

theorem nd_R : F_R.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_R)

theorem nd_Q : F_Q.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_Q)

theorem nd_X0 : F_X0.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_X0)

theorem nd_XH : F_XH.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_XH)

theorem nd_XV : F_XV.Nodup := nodup_map_of_inj (fun x y h => enc5_inj h) (nodup_of_sortedB _ sb_XV)

theorem dj_B_R : Disj F_B F_R := disj_of_mask_zero _ _ dm_B_R

theorem dj_B_Q : Disj F_B F_Q := disj_of_mask_zero _ _ dm_B_Q

theorem dj_X0_XH : Disj F_X0 F_XH := disj_of_mask_zero _ _ dm_X0_XH

theorem dj_X0_XV : Disj F_X0 F_XV := disj_of_mask_zero _ _ dm_X0_XV

theorem dj_R_X0 : Disj F_R F_X0 := disj_of_mask_zero _ _ dm_R_X0

theorem dj_X0_Q : Disj F_X0 F_Q := disj_of_mask_zero _ _ dm_X0_Q

theorem dj_R_XV : Disj F_R F_XV := disj_of_mask_zero _ _ dm_R_XV

theorem dj_XH_XV : Disj F_XH F_XV := disj_of_mask_zero _ _ dm_XH_XV

theorem dj_XH_Q : Disj F_XH F_Q := disj_of_mask_zero _ _ dm_XH_Q

theorem dj_R_B : Disj F_R F_B := disj_symm dj_B_R

theorem dj_Q_B : Disj F_Q F_B := disj_symm dj_B_Q

theorem dj_XH_X0 : Disj F_XH F_X0 := disj_symm dj_X0_XH

theorem dj_XV_X0 : Disj F_XV F_X0 := disj_symm dj_X0_XV

theorem dj_X0_R : Disj F_X0 F_R := disj_symm dj_R_X0

theorem dj_Q_X0 : Disj F_Q F_X0 := disj_symm dj_X0_Q

theorem dj_XV_R : Disj F_XV F_R := disj_symm dj_R_XV

theorem dj_XV_XH : Disj F_XV F_XH := disj_symm dj_XH_XV

theorem dj_Q_XH : Disj F_Q F_XH := disj_symm dj_XH_Q



theorem nc_U1 : NoConf 5 U1 := by
  apply noConf_of_check
  have h := checkU1
  rw [Dpos_eq] at h
  exact h


theorem nc_U2 : NoConf 5 U2 := by
  apply noConf_of_check
  have h := checkU2
  rw [Dpos_eq] at h
  exact h


theorem nc_U3 : NoConf 5 U3 := by
  apply noConf_of_check
  have h := checkU3
  rw [Dpos_eq] at h
  exact h


theorem nc_U4 : NoConf 5 U4 := by
  apply noConf_of_check
  have h := checkU4
  rw [Dpos_eq] at h
  exact h


theorem nc_U5 : NoConf 5 U5 := by
  apply noConf_of_check
  have h := checkU5
  rw [Dpos_eq] at h
  exact h


theorem nd_U1 : U1.Nodup := by
  change (F_B ++ F_R).Nodup
  rw [List.nodup_append]
  exact ⟨nd_B, nd_R, dj_B_R⟩

theorem pk_U1 : Packing 5 U1 := ⟨nd_U1, nc_U1⟩

theorem nd_U2 : U2.Nodup := by
  change (F_B ++ F_Q).Nodup
  rw [List.nodup_append]
  exact ⟨nd_B, nd_Q, dj_B_Q⟩

theorem pk_U2 : Packing 5 U2 := ⟨nd_U2, nc_U2⟩

theorem nd_U3 : U3.Nodup := by
  change (F_XH ++ F_XV).Nodup
  rw [List.nodup_append]
  exact ⟨nd_XH, nd_XV, dj_XH_XV⟩

theorem pk_U3 : Packing 5 U3 := ⟨nd_U3, nc_U3⟩

theorem nd_U4 : U4.Nodup := by
  change ((F_R ++ F_X0) ++ F_XV).Nodup
  rw [List.nodup_append]
  refine ⟨?_, nd_XV, ?_⟩
  · rw [List.nodup_append]; exact ⟨nd_R, nd_X0, dj_R_X0⟩
  · exact disj_append_left dj_R_XV dj_X0_XV

theorem pk_U4 : Packing 5 U4 := ⟨nd_U4, nc_U4⟩

theorem nd_U5 : U5.Nodup := by
  change ((F_Q ++ F_X0) ++ F_XH).Nodup
  rw [List.nodup_append]
  refine ⟨?_, nd_XH, ?_⟩
  · rw [List.nodup_append]; exact ⟨nd_Q, nd_X0, dj_Q_X0⟩
  · exact disj_append_left dj_Q_XH dj_X0_XH

theorem pk_U5 : Packing 5 U5 := ⟨nd_U5, nc_U5⟩


theorem pkF_B : Packing 5 F_B := packing_append_left pk_U1

theorem pkF_R : Packing 5 F_R := packing_append_right pk_U1

theorem pkF_Q : Packing 5 F_Q := packing_append_right pk_U2

theorem cx_B_R : CrossNoConf 5 F_B F_R := crossNoConf_of_packing_append pk_U1

theorem cx_B_Q : CrossNoConf 5 F_B F_Q := crossNoConf_of_packing_append pk_U2

theorem cx_XH_XV : CrossNoConf 5 F_XH F_XV := crossNoConf_of_packing_append pk_U3

theorem pkF_RX0 : Packing 5 (F_R ++ F_X0) := packing_append_left pk_U4

theorem pkF_XV : Packing 5 F_XV := packing_append_right pk_U4

theorem pkF_R' : Packing 5 F_R := packing_append_left pkF_RX0

theorem pkF_X0 : Packing 5 F_X0 := packing_append_right pkF_RX0

theorem cx_R_X0 : CrossNoConf 5 F_R F_X0 := crossNoConf_of_packing_append pkF_RX0

theorem cx_RX0_XV : CrossNoConf 5 (F_R ++ F_X0) F_XV := crossNoConf_of_packing_append pk_U4

theorem cx_R_XV : CrossNoConf 5 F_R F_XV := crossNoConf_append_left_elim cx_RX0_XV

theorem cx_X0_XV : CrossNoConf 5 F_X0 F_XV := crossNoConf_append_right_elim cx_RX0_XV

theorem pkF_QX0 : Packing 5 (F_Q ++ F_X0) := packing_append_left pk_U5

theorem pkF_XH : Packing 5 F_XH := packing_append_right pk_U5

theorem pkF_Q' : Packing 5 F_Q := packing_append_left pkF_QX0

theorem pkF_X0' : Packing 5 F_X0 := packing_append_right pkF_QX0

theorem cx_Q_X0 : CrossNoConf 5 F_Q F_X0 := crossNoConf_of_packing_append pkF_QX0

theorem cx_QX0_XH : CrossNoConf 5 (F_Q ++ F_X0) F_XH := crossNoConf_of_packing_append pk_U5

theorem cx_Q_XH : CrossNoConf 5 F_Q F_XH := crossNoConf_append_left_elim cx_QX0_XH

theorem cx_X0_XH : CrossNoConf 5 F_X0 F_XH := crossNoConf_append_right_elim cx_QX0_XH

theorem cx_R_B : CrossNoConf 5 F_R F_B := crossNoConf_symm cx_B_R

theorem cx_Q_B : CrossNoConf 5 F_Q F_B := crossNoConf_symm cx_B_Q

theorem cx_XV_XH : CrossNoConf 5 F_XV F_XH := crossNoConf_symm cx_XH_XV

theorem cx_X0_R : CrossNoConf 5 F_X0 F_R := crossNoConf_symm cx_R_X0

theorem cx_XV_R : CrossNoConf 5 F_XV F_R := crossNoConf_symm cx_R_XV

theorem cx_XV_X0 : CrossNoConf 5 F_XV F_X0 := crossNoConf_symm cx_X0_XV

theorem cx_X0_Q : CrossNoConf 5 F_X0 F_Q := crossNoConf_symm cx_Q_X0

theorem cx_XH_Q : CrossNoConf 5 F_XH F_Q := crossNoConf_symm cx_Q_XH

theorem cx_XH_X0 : CrossNoConf 5 F_XH F_X0 := crossNoConf_symm cx_X0_XH



abbrev blk1 : List (Z7Point 10) := prodList F_B F_B

abbrev blk2 : List (Z7Point 10) := prodList F_R F_X0

abbrev blk3 : List (Z7Point 10) := prodList F_R F_XH

abbrev blk4 : List (Z7Point 10) := prodList F_Q F_XV

abbrev blk5 : List (Z7Point 10) := prodList F_X0 F_R

abbrev blk6 : List (Z7Point 10) := prodList F_XH F_Q

abbrev blk7 : List (Z7Point 10) := prodList F_XV F_R


theorem pk_blk1 : Packing 10 blk1 := prodList_packing pkF_B pkF_B

theorem pk_blk2 : Packing 10 blk2 := prodList_packing pkF_R pkF_X0

theorem pk_blk3 : Packing 10 blk3 := prodList_packing pkF_R pkF_XH

theorem pk_blk4 : Packing 10 blk4 := prodList_packing pkF_Q pkF_XV

theorem pk_blk5 : Packing 10 blk5 := prodList_packing pkF_X0 pkF_R

theorem pk_blk6 : Packing 10 blk6 := prodList_packing pkF_XH pkF_Q

theorem pk_blk7 : Packing 10 blk7 := prodList_packing pkF_XV pkF_R


theorem cx_blk1_2 : CrossNoConf 10 blk1 blk2 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_B_R)

theorem dj_blk1_2 : Disj blk1 blk2 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_B_R)

theorem cx_blk1_3 : CrossNoConf 10 blk1 blk3 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_B_R)

theorem dj_blk1_3 : Disj blk1 blk3 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_B_R)

theorem cx_blk1_4 : CrossNoConf 10 blk1 blk4 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_B_Q)

theorem dj_blk1_4 : Disj blk1 blk4 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_B_Q)

theorem cx_blk1_5 : CrossNoConf 10 blk1 blk5 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_B_R)

theorem dj_blk1_5 : Disj blk1 blk5 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_B_R)

theorem cx_blk1_6 : CrossNoConf 10 blk1 blk6 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_B_Q)

theorem dj_blk1_6 : Disj blk1 blk6 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_B_Q)

theorem cx_blk1_7 : CrossNoConf 10 blk1 blk7 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_B_R)

theorem dj_blk1_7 : Disj blk1 blk7 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_B_R)

theorem cx_blk2_3 : CrossNoConf 10 blk2 blk3 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_X0_XH)

theorem dj_blk2_3 : Disj blk2 blk3 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_X0_XH)

theorem cx_blk2_4 : CrossNoConf 10 blk2 blk4 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_X0_XV)

theorem dj_blk2_4 : Disj blk2 blk4 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_X0_XV)

theorem cx_blk2_5 : CrossNoConf 10 blk2 blk5 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_R_X0)

theorem dj_blk2_5 : Disj blk2 blk5 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_R_X0)

theorem cx_blk2_6 : CrossNoConf 10 blk2 blk6 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_X0_Q)

theorem dj_blk2_6 : Disj blk2 blk6 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_X0_Q)

theorem cx_blk2_7 : CrossNoConf 10 blk2 blk7 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_R_XV)

theorem dj_blk2_7 : Disj blk2 blk7 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_R_XV)

theorem cx_blk3_4 : CrossNoConf 10 blk3 blk4 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_XH_XV)

theorem dj_blk3_4 : Disj blk3 blk4 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_XH_XV)

theorem cx_blk3_5 : CrossNoConf 10 blk3 blk5 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_R_X0)

theorem dj_blk3_5 : Disj blk3 blk5 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_R_X0)

theorem cx_blk3_6 : CrossNoConf 10 blk3 blk6 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_XH_Q)

theorem dj_blk3_6 : Disj blk3 blk6 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_XH_Q)

theorem cx_blk3_7 : CrossNoConf 10 blk3 blk7 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_R_XV)

theorem dj_blk3_7 : Disj blk3 blk7 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_R_XV)

theorem cx_blk4_5 : CrossNoConf 10 blk4 blk5 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_Q_X0)

theorem dj_blk4_5 : Disj blk4 blk5 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_Q_X0)

theorem cx_blk4_6 : CrossNoConf 10 blk4 blk6 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_Q_XH)

theorem dj_blk4_6 : Disj blk4 blk6 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_Q_XH)

theorem cx_blk4_7 : CrossNoConf 10 blk4 blk7 := prodList_cross (d1 := 5) (d2 := 5) (Or.inr cx_XV_R)

theorem dj_blk4_7 : Disj blk4 blk7 := prodList_disj (d1 := 5) (d2 := 5) (Or.inr dj_XV_R)

theorem cx_blk5_6 : CrossNoConf 10 blk5 blk6 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_X0_XH)

theorem dj_blk5_6 : Disj blk5 blk6 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_X0_XH)

theorem cx_blk5_7 : CrossNoConf 10 blk5 blk7 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_X0_XV)

theorem dj_blk5_7 : Disj blk5 blk7 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_X0_XV)

theorem cx_blk6_7 : CrossNoConf 10 blk6 blk7 := prodList_cross (d1 := 5) (d2 := 5) (Or.inl cx_XH_XV)

theorem dj_blk6_7 : Disj blk6 blk7 := prodList_disj (d1 := 5) (d2 := 5) (Or.inl dj_XH_XV)



abbrev acc2 : List (Z7Point 10) := blk1 ++ blk2

theorem pk_acc2 : Packing 10 acc2 := packing_append pk_blk1 pk_blk2 cx_blk1_2 dj_blk1_2

abbrev acc3 : List (Z7Point 10) := acc2 ++ blk3

theorem pk_acc3 : Packing 10 acc3 := packing_append pk_acc2 pk_blk3 (crossNoConf_append_left cx_blk1_3 cx_blk2_3) (disj_append_left dj_blk1_3 dj_blk2_3)

abbrev acc4 : List (Z7Point 10) := acc3 ++ blk4

theorem pk_acc4 : Packing 10 acc4 := packing_append pk_acc3 pk_blk4 ((crossNoConf_append_left (crossNoConf_append_left cx_blk1_4 cx_blk2_4) cx_blk3_4)) ((disj_append_left (disj_append_left dj_blk1_4 dj_blk2_4) dj_blk3_4))

abbrev acc5 : List (Z7Point 10) := acc4 ++ blk5

theorem pk_acc5 : Packing 10 acc5 := packing_append pk_acc4 pk_blk5 ((crossNoConf_append_left ((crossNoConf_append_left (crossNoConf_append_left cx_blk1_5 cx_blk2_5) cx_blk3_5)) cx_blk4_5)) ((disj_append_left ((disj_append_left (disj_append_left dj_blk1_5 dj_blk2_5) dj_blk3_5)) dj_blk4_5))

abbrev acc6 : List (Z7Point 10) := acc5 ++ blk6

theorem pk_acc6 : Packing 10 acc6 := packing_append pk_acc5 pk_blk6 ((crossNoConf_append_left ((crossNoConf_append_left ((crossNoConf_append_left (crossNoConf_append_left cx_blk1_6 cx_blk2_6) cx_blk3_6)) cx_blk4_6)) cx_blk5_6)) ((disj_append_left ((disj_append_left ((disj_append_left (disj_append_left dj_blk1_6 dj_blk2_6) dj_blk3_6)) dj_blk4_6)) dj_blk5_6))

abbrev acc7 : List (Z7Point 10) := acc6 ++ blk7

theorem pk_acc7 : Packing 10 acc7 := packing_append pk_acc6 pk_blk7 ((crossNoConf_append_left ((crossNoConf_append_left ((crossNoConf_append_left ((crossNoConf_append_left (crossNoConf_append_left cx_blk1_7 cx_blk2_7) cx_blk3_7)) cx_blk4_7)) cx_blk5_7)) cx_blk6_7)) ((disj_append_left ((disj_append_left ((disj_append_left ((disj_append_left (disj_append_left dj_blk1_7 dj_blk2_7) dj_blk3_7)) dj_blk4_7)) dj_blk5_7)) dj_blk6_7))


abbrev d10Points : List (Z7Point 10) := acc7

theorem w09_d10_packing : Packing 10 d10Points := pk_acc7


theorem len_B : F_B.length = 363 := rfl

theorem len_R : F_R.length = 4 := rfl

theorem len_Q : F_Q.length = 4 := rfl

theorem len_X0 : F_X0.length = 349 := rfl

theorem len_XH : F_XH.length = 9 := rfl

theorem len_XV : F_XV.length = 9 := rfl


theorem w09_d10_length : d10Points.length = 134705 := by
  simp only [d10Points, acc7, acc6, acc5, acc4, acc3, acc2, blk1, blk2, blk3, blk4,
    blk5, blk6, blk7, List.length_append, prodList_length, len_B, len_R, len_Q,
    len_X0, len_XH, len_XV]
  decide

theorem w09_d10_certificate : Packing 10 d10Points ∧ d10Points.length = 134705 :=
  ⟨w09_d10_packing, w09_d10_length⟩

end W09


-- Axiom audit

#print axioms W09.cyc7_comm

#print axioms W09.Conf_symm

#print axioms W09.val_lt13

#print axioms W09.enc5_zero

#print axioms W09.enc5_d0

#print axioms W09.enc5_q1

#print axioms W09.enc5_d1

#print axioms W09.enc5_q2

#print axioms W09.enc5_d2

#print axioms W09.enc5_q3

#print axioms W09.enc5_d3

#print axioms W09.enc5_q4

#print axioms W09.enc5_d4

#print axioms W09.enc5_inj

#print axioms W09.testBit_one_shiftLeft

#print axioms W09.testBit_maskOf

#print axioms W09.checkAux_eq_true

#print axioms W09.testBit_shiftRight_apply

#print axioms W09.checkAux_no_pair

#print axioms W09.checkAux_no_pair'

#print axioms W09.enc5_diff

#print axioms W09.conf_diff_mem

#print axioms W09.mem_Svals

#print axioms W09.mem_enum5

#print axioms W09.offVal_mem_Dpos

#print axioms W09.diff5_mem_enum5

#print axioms W09.conf_key_offset_lt

#print axioms W09.conf_key_offset

#print axioms W09.sortedB_head_lt

#print axioms W09.sortedB_tail

#print axioms W09.nodup_of_sortedB

#print axioms W09.nodup_map_of_inj

#print axioms W09.noConf_of_check

#print axioms W09.packing_of_check

#print axioms W09.nodup_map_of_injOn

#print axioms W09.disj_of_mask_zero

#print axioms W09.cat_left

#print axioms W09.cat_right

#print axioms W09.cat_inj

#print axioms W09.Conf_cat_iff

#print axioms W09.pairList_mem

#print axioms W09.pairList_length

#print axioms W09.pairList_nodup

#print axioms W09.prodList_length

#print axioms W09.prodList_nodup

#print axioms W09.prodList_packing

#print axioms W09.prodList_cross

#print axioms W09.prodList_disj

#print axioms W09.crossNoConf_symm

#print axioms W09.disj_symm

#print axioms W09.crossNoConf_append_left

#print axioms W09.disj_append_left

#print axioms W09.packing_append

#print axioms W09.packing_append_left

#print axioms W09.packing_append_right

#print axioms W09.disj_of_packing_append

#print axioms W09.crossNoConf_of_packing_append

#print axioms W09.crossNoConf_append_left_elim

#print axioms W09.crossNoConf_append_right_elim

#print axioms W09.Dpos_eq

#print axioms W09.checkU1

#print axioms W09.checkU2

#print axioms W09.checkU3

#print axioms W09.checkU4

#print axioms W09.checkU5

#print axioms W09.sb_B

#print axioms W09.sb_R

#print axioms W09.sb_Q

#print axioms W09.sb_X0

#print axioms W09.sb_XH

#print axioms W09.sb_XV

#print axioms W09.dm_B_R

#print axioms W09.dm_B_Q

#print axioms W09.dm_X0_XH

#print axioms W09.dm_X0_XV

#print axioms W09.dm_R_X0

#print axioms W09.dm_X0_Q

#print axioms W09.dm_R_XV

#print axioms W09.dm_XH_XV

#print axioms W09.dm_XH_Q

#print axioms W09.nd_B

#print axioms W09.nd_R

#print axioms W09.nd_Q

#print axioms W09.nd_X0

#print axioms W09.nd_XH

#print axioms W09.nd_XV

#print axioms W09.dj_B_R

#print axioms W09.dj_B_Q

#print axioms W09.dj_X0_XH

#print axioms W09.dj_X0_XV

#print axioms W09.dj_R_X0

#print axioms W09.dj_X0_Q

#print axioms W09.dj_R_XV

#print axioms W09.dj_XH_XV

#print axioms W09.dj_XH_Q

#print axioms W09.dj_R_B

#print axioms W09.dj_Q_B

#print axioms W09.dj_XH_X0

#print axioms W09.dj_XV_X0

#print axioms W09.dj_X0_R

#print axioms W09.dj_Q_X0

#print axioms W09.dj_XV_R

#print axioms W09.dj_XV_XH

#print axioms W09.dj_Q_XH

#print axioms W09.nc_U1

#print axioms W09.nc_U2

#print axioms W09.nc_U3

#print axioms W09.nc_U4

#print axioms W09.nc_U5

#print axioms W09.nd_U1

#print axioms W09.pk_U1

#print axioms W09.nd_U2

#print axioms W09.pk_U2

#print axioms W09.nd_U3

#print axioms W09.pk_U3

#print axioms W09.nd_U4

#print axioms W09.pk_U4

#print axioms W09.nd_U5

#print axioms W09.pk_U5

#print axioms W09.pkF_B

#print axioms W09.pkF_R

#print axioms W09.pkF_Q

#print axioms W09.cx_B_R

#print axioms W09.cx_B_Q

#print axioms W09.cx_XH_XV

#print axioms W09.pkF_RX0

#print axioms W09.pkF_XV

#print axioms W09.pkF_R'

#print axioms W09.pkF_X0

#print axioms W09.cx_R_X0

#print axioms W09.cx_RX0_XV

#print axioms W09.cx_R_XV

#print axioms W09.cx_X0_XV

#print axioms W09.pkF_QX0

#print axioms W09.pkF_XH

#print axioms W09.pkF_Q'

#print axioms W09.pkF_X0'

#print axioms W09.cx_Q_X0

#print axioms W09.cx_QX0_XH

#print axioms W09.cx_Q_XH

#print axioms W09.cx_X0_XH

#print axioms W09.cx_R_B

#print axioms W09.cx_Q_B

#print axioms W09.cx_XV_XH

#print axioms W09.cx_X0_R

#print axioms W09.cx_XV_R

#print axioms W09.cx_XV_X0

#print axioms W09.cx_X0_Q

#print axioms W09.cx_XH_Q

#print axioms W09.cx_XH_X0

#print axioms W09.pk_blk1

#print axioms W09.pk_blk2

#print axioms W09.pk_blk3

#print axioms W09.pk_blk4

#print axioms W09.pk_blk5

#print axioms W09.pk_blk6

#print axioms W09.pk_blk7

#print axioms W09.cx_blk1_2

#print axioms W09.dj_blk1_2

#print axioms W09.cx_blk1_3

#print axioms W09.dj_blk1_3

#print axioms W09.cx_blk1_4

#print axioms W09.dj_blk1_4

#print axioms W09.cx_blk1_5

#print axioms W09.dj_blk1_5

#print axioms W09.cx_blk1_6

#print axioms W09.dj_blk1_6

#print axioms W09.cx_blk1_7

#print axioms W09.dj_blk1_7

#print axioms W09.cx_blk2_3

#print axioms W09.dj_blk2_3

#print axioms W09.cx_blk2_4

#print axioms W09.dj_blk2_4

#print axioms W09.cx_blk2_5

#print axioms W09.dj_blk2_5

#print axioms W09.cx_blk2_6

#print axioms W09.dj_blk2_6

#print axioms W09.cx_blk2_7

#print axioms W09.dj_blk2_7

#print axioms W09.cx_blk3_4

#print axioms W09.dj_blk3_4

#print axioms W09.cx_blk3_5

#print axioms W09.dj_blk3_5

#print axioms W09.cx_blk3_6

#print axioms W09.dj_blk3_6

#print axioms W09.cx_blk3_7

#print axioms W09.dj_blk3_7

#print axioms W09.cx_blk4_5

#print axioms W09.dj_blk4_5

#print axioms W09.cx_blk4_6

#print axioms W09.dj_blk4_6

#print axioms W09.cx_blk4_7

#print axioms W09.dj_blk4_7

#print axioms W09.cx_blk5_6

#print axioms W09.dj_blk5_6

#print axioms W09.cx_blk5_7

#print axioms W09.dj_blk5_7

#print axioms W09.cx_blk6_7

#print axioms W09.dj_blk6_7

#print axioms W09.pk_acc2

#print axioms W09.pk_acc3

#print axioms W09.pk_acc4

#print axioms W09.pk_acc5

#print axioms W09.pk_acc6

#print axioms W09.pk_acc7

#print axioms W09.w09_d10_packing

#print axioms W09.len_B

#print axioms W09.len_R

#print axioms W09.len_Q

#print axioms W09.len_X0

#print axioms W09.len_XH

#print axioms W09.len_XV

#print axioms W09.w09_d10_length

#print axioms W09.w09_d10_certificate

import Init
import Init.Omega

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace QdP5W03

def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

def p5Z7 (a : Nat) : Fin 7 := ⟨a % 7, Nat.mod_lt a (by decide)⟩

def p5Pt5 (a b c d e : Nat) : Z7Point 5 :=
  fun i =>
    if i.val = 0 then p5Z7 a
    else if i.val = 1 then p5Z7 b
    else if i.val = 2 then p5Z7 c
    else if i.val = 3 then p5Z7 d
    else if i.val = 4 then p5Z7 e
    else p5Z7 0

def p5Enc (x : Z7Point 5) : Nat :=
  (x 0).val + 7 * (x 1).val + 49 * (x 2).val + 343 * (x 3).val + 2401 * (x 4).val

def p5AllowedLo (d : Nat) : Nat := if d = 0 then 6 else d - 1
def p5AllowedHi (d : Nat) : Nat := if d = 6 then 0 else d + 1

def p5Step (m d w : Nat) : Nat :=
  (m <<< (p5AllowedLo d * w)) ||| (m <<< (d * w)) ||| (m <<< (p5AllowedHi d * w))

def p5Mask1 (x : Z7Point 5) : Nat := p5Step 1 (x 0).val 1
def p5Mask2 (x : Z7Point 5) : Nat := p5Step (p5Mask1 x) (x 1).val 7
def p5Mask3 (x : Z7Point 5) : Nat := p5Step (p5Mask2 x) (x 2).val 49
def p5Mask4 (x : Z7Point 5) : Nat := p5Step (p5Mask3 x) (x 3).val 343
def p5Ball (x : Z7Point 5) : Nat := p5Step (p5Mask4 x) (x 4).val 2401

def p5Enc1 (y : Z7Point 5) : Nat := (y 0).val
def p5Enc2 (y : Z7Point 5) : Nat := (y 0).val + 7 * (y 1).val
def p5Enc3 (y : Z7Point 5) : Nat := (y 0).val + 7 * (y 1).val + 49 * (y 2).val
def p5Enc4 (y : Z7Point 5) : Nat :=
  (y 0).val + 7 * (y 1).val + 49 * (y 2).val + 343 * (y 3).val

theorem p5Allowed_iff (d e : Fin 7) :
    (e.val = p5AllowedLo d.val ∨ e.val = d.val ∨ e.val = p5AllowedHi d.val)
      ↔ p5Cyc 7 d.val e.val < 2 := by
  revert d e
  decide

theorem p5AllowedLo_lt {d : Nat} (hd : d < 7) : p5AllowedLo d < 7 := by
  unfold p5AllowedLo
  split <;> omega

theorem p5AllowedHi_lt {d : Nat} (hd : d < 7) : p5AllowedHi d < 7 := by
  unfold p5AllowedHi
  split <;> omega

theorem shiftBit {m e q r w : Nat}
    (hw : w = 1 ∨ w = 7 ∨ w = 49 ∨ w = 343 ∨ w = 2401)
    (hr : r < w) (hm : ∀ t, m.testBit t = true → t < w) :
    ((m <<< (e * w)).testBit (q * w + r) = true) ↔ (q = e ∧ m.testBit r = true) := by
  rw [Nat.testBit_shiftLeft]
  constructor
  · intro h
    rcases Bool.and_eq_true _ _ |>.mp h with ⟨h1, h2⟩
    have hge : q * w + r ≥ e * w := of_decide_eq_true h1
    have hlt : q * w + r - e * w < w := hm _ h2
    have heq : q = e := by
      rcases hw with hw | hw | hw | hw | hw
      · rw [hw] at hr hge hlt; omega
      · rw [hw] at hr hge hlt; omega
      · rw [hw] at hr hge hlt; omega
      · rw [hw] at hr hge hlt; omega
      · rw [hw] at hr hge hlt; omega
    have hsub : q * w + r - e * w = r := by rw [heq]; omega
    rw [hsub] at h2
    exact ⟨heq, h2⟩
  · intro h
    rcases h with ⟨hqe, h2⟩
    rw [← hqe]
    have hge : q * w + r ≥ q * w := by omega
    have hsub : q * w + r - q * w = r := by omega
    rw [hsub]
    exact (Bool.and_eq_true _ _).mpr ⟨decide_eq_true hge, h2⟩

theorem stepBit {m d w q r : Nat}
    (hw : w = 1 ∨ w = 7 ∨ w = 49 ∨ w = 343 ∨ w = 2401)
    (hr : r < w) (hm : ∀ t, m.testBit t = true → t < w) :
    (p5Step m d w).testBit (q * w + r) = true ↔
      (q = p5AllowedLo d ∨ q = d ∨ q = p5AllowedHi d) ∧ m.testBit r = true := by
  unfold p5Step
  rw [Nat.testBit_or, Nat.testBit_or]
  simp only [Bool.or_eq_true]
  rw [shiftBit (e := p5AllowedLo d) hw hr hm,
      shiftBit (e := d) hw hr hm,
      shiftBit (e := p5AllowedHi d) hw hr hm]
  constructor
  · intro h
    rcases h with (⟨h1,h2⟩ | ⟨h1,h2⟩) | ⟨h1,h2⟩
    · exact ⟨Or.inl h1, h2⟩
    · exact ⟨Or.inr (Or.inl h1), h2⟩
    · exact ⟨Or.inr (Or.inr h1), h2⟩
  · intro h
    rcases h with ⟨(h1|h1|h1), h2⟩
    · exact Or.inl (Or.inl ⟨h1,h2⟩)
    · exact Or.inl (Or.inr ⟨h1,h2⟩)
    · exact Or.inr ⟨h1,h2⟩

theorem shiftBound {m e w t : Nat} (he : e < 7)
    (hm : ∀ t, m.testBit t = true → t < w)
    (ht : (m <<< (e * w)).testBit t = true) : t < 7 * w := by
  rw [Nat.testBit_shiftLeft] at ht
  rcases Bool.and_eq_true _ _ |>.mp ht with ⟨h1, h2⟩
  have hle : t ≥ e * w := of_decide_eq_true h1
  have hlt : t - e * w < w := hm _ h2
  have h1' : e * w + (t - e * w) < e * w + w := Nat.add_lt_add_left hlt (e * w)
  have h2' : e * w + (t - e * w) = t := Nat.add_sub_cancel' hle
  have h3' : e * w + w = (e + 1) * w := by rw [Nat.add_mul, Nat.one_mul]
  have h4' : (e + 1) * w ≤ 7 * w := Nat.mul_le_mul_right w (by omega)
  omega

theorem stepBound {m d w : Nat} (hd : d < 7)
    (hm : ∀ t, m.testBit t = true → t < w) :
    ∀ t, (p5Step m d w).testBit t = true → t < 7 * w := by
  intro t ht
  unfold p5Step at ht
  rw [Nat.testBit_or, Nat.testBit_or] at ht
  simp only [Bool.or_eq_true] at ht
  rcases ht with (ht | ht) | ht
  · exact shiftBound (p5AllowedLo_lt hd) hm ht
  · exact shiftBound hd hm ht
  · exact shiftBound (p5AllowedHi_lt hd) hm ht


theorem p5Cyc7_self (a : Fin 7) : p5Cyc 7 a.val a.val < 2 := by
  revert a
  decide

theorem one_testBit {t : Nat} (h : (1 : Nat).testBit t = true) : t < 1 := by
  have hh : (2 ^ 0 : Nat).testBit t = true := h
  rw [Nat.testBit_two_pow] at hh
  have : 0 = t := of_decide_eq_true hh
  omega

theorem p5Mask1_bound (x : Z7Point 5) :
    ∀ t, (p5Mask1 x).testBit t = true → t < 7 := by
  intro t ht
  unfold p5Mask1 at ht
  exact stepBound (x 0).isLt (fun t ht => one_testBit ht) t ht

theorem p5Mask2_bound (x : Z7Point 5) :
    ∀ t, (p5Mask2 x).testBit t = true → t < 49 := by
  intro t ht
  unfold p5Mask2 at ht
  exact stepBound (x 1).isLt (p5Mask1_bound x) t ht

theorem p5Mask3_bound (x : Z7Point 5) :
    ∀ t, (p5Mask3 x).testBit t = true → t < 343 := by
  intro t ht
  unfold p5Mask3 at ht
  exact stepBound (x 2).isLt (p5Mask2_bound x) t ht

theorem p5Mask4_bound (x : Z7Point 5) :
    ∀ t, (p5Mask4 x).testBit t = true → t < 2401 := by
  intro t ht
  unfold p5Mask4 at ht
  exact stepBound (x 3).isLt (p5Mask3_bound x) t ht

theorem p5Enc_split4 (y : Z7Point 5) : p5Enc y = (y 4).val * 2401 + p5Enc4 y := by
  unfold p5Enc p5Enc4; omega

theorem p5Enc_split3 (y : Z7Point 5) : p5Enc4 y = (y 3).val * 343 + p5Enc3 y := by
  unfold p5Enc4 p5Enc3; omega

theorem p5Enc_split2 (y : Z7Point 5) : p5Enc3 y = (y 2).val * 49 + p5Enc2 y := by
  unfold p5Enc3 p5Enc2; omega

theorem p5Enc_split1 (y : Z7Point 5) : p5Enc2 y = (y 1).val * 7 + p5Enc1 y := by
  unfold p5Enc2 p5Enc1; omega

theorem p5Enc4_lt (y : Z7Point 5) : p5Enc4 y < 2401 := by
  have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt
  unfold p5Enc4; omega

theorem p5Enc3_lt (y : Z7Point 5) : p5Enc3 y < 343 := by
  have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt
  unfold p5Enc3; omega

theorem p5Enc2_lt (y : Z7Point 5) : p5Enc2 y < 49 := by
  have := (y 0).isLt; have := (y 1).isLt
  unfold p5Enc2; omega

theorem p5Enc1_lt (y : Z7Point 5) : p5Enc1 y < 7 := by
  have := (y 0).isLt
  unfold p5Enc1; omega

theorem p5Ball_testBit_five (x y : Z7Point 5) :
    (p5Ball x).testBit (p5Enc y) = true ↔
      (p5Cyc 7 (x 0).val (y 0).val < 2 ∧
       p5Cyc 7 (x 1).val (y 1).val < 2 ∧
       p5Cyc 7 (x 2).val (y 2).val < 2 ∧
       p5Cyc 7 (x 3).val (y 3).val < 2 ∧
       p5Cyc 7 (x 4).val (y 4).val < 2) := by
  have hw1 : (1 : Nat) = 1 ∨ (1 : Nat) = 7 ∨ (1 : Nat) = 49 ∨ (1 : Nat) = 343 ∨ (1 : Nat) = 2401 := Or.inl rfl
  have hw7 : (7 : Nat) = 1 ∨ (7 : Nat) = 7 ∨ (7 : Nat) = 49 ∨ (7 : Nat) = 343 ∨ (7 : Nat) = 2401 := Or.inr (Or.inl rfl)
  have hw49 : (49 : Nat) = 1 ∨ (49 : Nat) = 7 ∨ (49 : Nat) = 49 ∨ (49 : Nat) = 343 ∨ (49 : Nat) = 2401 := Or.inr (Or.inr (Or.inl rfl))
  have hw343 : (343 : Nat) = 1 ∨ (343 : Nat) = 7 ∨ (343 : Nat) = 49 ∨ (343 : Nat) = 343 ∨ (343 : Nat) = 2401 := Or.inr (Or.inr (Or.inr (Or.inl rfl)))
  have hw2401 : (2401 : Nat) = 1 ∨ (2401 : Nat) = 7 ∨ (2401 : Nat) = 49 ∨ (2401 : Nat) = 343 ∨ (2401 : Nat) = 2401 := Or.inr (Or.inr (Or.inr (Or.inr rfl)))
  unfold p5Ball
  rw [p5Enc_split4]
  rw [stepBit (m := p5Mask4 x) (d := (x 4).val) (w := 2401) (q := (y 4).val) (r := p5Enc4 y)
      hw2401 (p5Enc4_lt y) (p5Mask4_bound x)]
  unfold p5Mask4
  rw [p5Enc_split3]
  rw [stepBit (m := p5Mask3 x) (d := (x 3).val) (w := 343) (q := (y 3).val) (r := p5Enc3 y)
      hw343 (p5Enc3_lt y) (p5Mask3_bound x)]
  unfold p5Mask3
  rw [p5Enc_split2]
  rw [stepBit (m := p5Mask2 x) (d := (x 2).val) (w := 49) (q := (y 2).val) (r := p5Enc2 y)
      hw49 (p5Enc2_lt y) (p5Mask2_bound x)]
  unfold p5Mask2
  rw [p5Enc_split1]
  rw [stepBit (m := p5Mask1 x) (d := (x 1).val) (w := 7) (q := (y 1).val) (r := p5Enc1 y)
      hw7 (p5Enc1_lt y) (p5Mask1_bound x)]
  unfold p5Mask1
  -- bit at (y 0).val * 1 + 0
  have hone : p5Enc1 y = (y 0).val * 1 + 0 := by unfold p5Enc1; omega
  rw [hone]
  rw [stepBit (m := 1) (d := (x 0).val) (w := 1) (q := (y 0).val) (r := 0)
      hw1 (by omega) (fun t ht => one_testBit ht)]
  have h10 : (1 : Nat).testBit 0 = true := by decide
  simp only [h10, and_true]
  rw [p5Allowed_iff (x 0) (y 0), p5Allowed_iff (x 1) (y 1), p5Allowed_iff (x 2) (y 2),
      p5Allowed_iff (x 3) (y 3), p5Allowed_iff (x 4) (y 4)]
  constructor
  · intro h
    rcases h with ⟨h4, h3, h2, h1, h0⟩
    exact ⟨h0, h1, h2, h3, h4⟩
  · intro h
    rcases h with ⟨h0, h1, h2, h3, h4⟩
    exact ⟨h4, h3, h2, h1, h0⟩

theorem p5Z7Conflict_five (x y : Z7Point 5) :
    p5Z7Conflict 5 x y ↔
      (p5Cyc 7 (x 0).val (y 0).val < 2 ∧
       p5Cyc 7 (x 1).val (y 1).val < 2 ∧
       p5Cyc 7 (x 2).val (y 2).val < 2 ∧
       p5Cyc 7 (x 3).val (y 3).val < 2 ∧
       p5Cyc 7 (x 4).val (y 4).val < 2) := by
  constructor
  · intro h
    exact ⟨h 0, h 1, h 2, h 3, h 4⟩
  · intro h i
    have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 := by
      have := i.isLt; omega
    rcases hi with hi | hi | hi | hi | hi
    · have hie : i = 0 := Fin.ext hi
      rw [hie]; exact h.1
    · have hie : i = 1 := Fin.ext hi
      rw [hie]; exact h.2.1
    · have hie : i = 2 := Fin.ext hi
      rw [hie]; exact h.2.2.1
    · have hie : i = 3 := Fin.ext hi
      rw [hie]; exact h.2.2.2.1
    · have hie : i = 4 := Fin.ext hi
      rw [hie]; exact h.2.2.2.2

theorem p5Ball_testBit (x y : Z7Point 5) :
    (p5Ball x).testBit (p5Enc y) = true ↔ p5Z7Conflict 5 x y := by
  rw [p5Ball_testBit_five, p5Z7Conflict_five]


theorem p5Enc_inj (x y : Z7Point 5) (h : p5Enc x = p5Enc y) : x = y := by
  have h0 : (x 0).val = (y 0).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5Enc] at h
    omega
  have h1 : (x 1).val = (y 1).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5Enc] at h
    omega
  have h2 : (x 2).val = (y 2).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5Enc] at h
    omega
  have h3 : (x 3).val = (y 3).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5Enc] at h
    omega
  have h4 : (x 4).val = (y 4).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5Enc] at h
    omega
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 := by
    have := i.isLt; omega
  rcases hi with hi | hi | hi | hi | hi
  · have hie : i = 0 := Fin.ext hi
    rw [hie]; exact Fin.ext h0
  · have hie : i = 1 := Fin.ext hi
    rw [hie]; exact Fin.ext h1
  · have hie : i = 2 := Fin.ext hi
    rw [hie]; exact Fin.ext h2
  · have hie : i = 3 := Fin.ext hi
    rw [hie]; exact Fin.ext h3
  · have hie : i = 4 := Fin.ext hi
    rw [hie]; exact Fin.ext h4

def p5SelfBit (x : Z7Point 5) : Nat := 1 <<< p5Enc x

def p5Bits (S : List (Z7Point 5)) : Nat :=
  S.foldl (fun acc x => acc ||| p5SelfBit x) 0

def p5Conflicts (S : List (Z7Point 5)) : Nat :=
  S.foldl (fun acc x => acc ||| (p5Ball x ^^^ p5SelfBit x)) 0

/-- Lexicographic encoding (first coordinate most significant) used only to
certify distinctness of the seed list, which is stored in lexicographic order. -/
def p5EncSort (x : Z7Point 5) : Nat :=
  2401 * (x 0).val + 343 * (x 1).val + 49 * (x 2).val + 7 * (x 3).val + (x 4).val

theorem p5EncSort_inj (x y : Z7Point 5) (h : p5EncSort x = p5EncSort y) : x = y := by
  have h0 : (x 0).val = (y 0).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5EncSort] at h
    omega
  have h1 : (x 1).val = (y 1).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5EncSort] at h
    omega
  have h2 : (x 2).val = (y 2).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5EncSort] at h
    omega
  have h3 : (x 3).val = (y 3).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5EncSort] at h
    omega
  have h4 : (x 4).val = (y 4).val := by
    have := (x 0).isLt; have := (x 1).isLt; have := (x 2).isLt; have := (x 3).isLt; have := (x 4).isLt
    have := (y 0).isLt; have := (y 1).isLt; have := (y 2).isLt; have := (y 3).isLt; have := (y 4).isLt
    simp only [p5EncSort] at h
    omega
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 := by
    have := i.isLt; omega
  rcases hi with hi | hi | hi | hi | hi
  · have hie : i = 0 := Fin.ext hi
    rw [hie]; exact Fin.ext h0
  · have hie : i = 1 := Fin.ext hi
    rw [hie]; exact Fin.ext h1
  · have hie : i = 2 := Fin.ext hi
    rw [hie]; exact Fin.ext h2
  · have hie : i = 3 := Fin.ext hi
    rw [hie]; exact Fin.ext h3
  · have hie : i = 4 := Fin.ext hi
    rw [hie]; exact Fin.ext h4

def p5Sorted : List Nat → Bool
  | [] => true
  | [_] => true
  | a :: b :: rest => decide (a < b) && p5Sorted (b :: rest)

def p5FastCheck (S : List (Z7Point 5)) : Bool :=
  p5Sorted (S.map p5EncSort) && ((p5Conflicts S &&& p5Bits S) == 0)

theorem foldl_or_testBit (f : Z7Point 5 → Nat) (S : List (Z7Point 5)) (a j : Nat) :
    (S.foldl (fun acc x => acc ||| f x) a).testBit j = true ↔
      (a.testBit j = true ∨ ∃ x ∈ S, (f x).testBit j = true) := by
  induction S generalizing a with
  | nil => simp
  | cons x xs ih =>
      simp only [List.foldl_cons]
      rw [ih (a ||| f x)]
      rw [Nat.testBit_or]
      simp only [Bool.or_eq_true]
      constructor
      · intro h
        rcases h with h | h
        · rcases h with h | h
          · exact Or.inl h
          · exact Or.inr ⟨x, List.mem_cons.mpr (Or.inl rfl), h⟩
        · rcases h with ⟨y, hy, hyb⟩
          exact Or.inr ⟨y, List.mem_cons.mpr (Or.inr hy), hyb⟩
      · intro h
        rcases h with h | ⟨y, hy, hyb⟩
        · exact Or.inl (Or.inl h)
        · rcases List.mem_cons.mp hy with rfl | hy'
          · exact Or.inl (Or.inr hyb)
          · exact Or.inr ⟨y, hy', hyb⟩

theorem selfBit_testBit_eq (x : Z7Point 5) (j : Nat) :
    (p5SelfBit x).testBit j = decide (p5Enc x = j) := by
  unfold p5SelfBit
  have hsq : (1 : Nat) <<< p5Enc x = 2 ^ p5Enc x := by
    rw [Nat.shiftLeft_eq]
    simp
  rw [hsq, Nat.testBit_two_pow]

theorem p5Bits_spec (S : List (Z7Point 5)) (j : Nat) :
    (p5Bits S).testBit j = true ↔ ∃ x ∈ S, p5Enc x = j := by
  unfold p5Bits
  rw [foldl_or_testBit (fun x => p5SelfBit x) S 0 j]
  simp only [Nat.zero_testBit, Bool.false_eq_true, false_or]
  constructor
  · intro h
    rcases h with ⟨x, hx, hb⟩
    exact ⟨x, hx, of_decide_eq_true (by rw [← selfBit_testBit_eq x j]; exact hb)⟩
  · intro h
    rcases h with ⟨x, hx, he⟩
    exact ⟨x, hx, by rw [selfBit_testBit_eq x j]; exact decide_eq_true he⟩

theorem p5Ball_self (x : Z7Point 5) : (p5Ball x).testBit (p5Enc x) = true := by
  rw [p5Ball_testBit]
  intro i
  exact p5Cyc7_self (x i)

theorem conflictElem_testBit (x : Z7Point 5) (j : Nat) :
    (p5Ball x ^^^ p5SelfBit x).testBit j = true ↔
      ((p5Ball x).testBit j = true ∧ p5Enc x ≠ j) := by
  rw [Nat.testBit_xor, selfBit_testBit_eq]
  by_cases h : p5Enc x = j
  · have hbj : (p5Ball x).testBit j = true := by
      rw [← h]; exact p5Ball_self x
    rw [hbj]
    simp [h]
  · simp [h]

theorem p5Conflicts_spec (S : List (Z7Point 5)) (j : Nat) :
    (p5Conflicts S).testBit j = true ↔
      ∃ x ∈ S, (p5Ball x).testBit j = true ∧ p5Enc x ≠ j := by
  unfold p5Conflicts
  rw [foldl_or_testBit (fun x => p5Ball x ^^^ p5SelfBit x) S 0 j]
  simp only [Nat.zero_testBit, Bool.false_eq_true, false_or]
  constructor
  · intro h
    rcases h with ⟨x, hx, hb⟩
    exact ⟨x, hx, (conflictElem_testBit x j).mp hb⟩
  · intro h
    rcases h with ⟨x, hx, hb⟩
    exact ⟨x, hx, (conflictElem_testBit x j).mpr hb⟩

theorem p5Sorted_lt_all : ∀ {a : Nat} {l : List Nat},
    p5Sorted (a :: l) = true → ∀ b ∈ l, a < b := by
  intro a l
  induction l generalizing a with
  | nil =>
      intro h b hb
      cases hb
  | cons c rest ih =>
      intro h b hb
      simp only [p5Sorted] at h
      rcases Bool.and_eq_true _ _ |>.mp h with ⟨hac, hrest⟩
      have hac' : a < c := of_decide_eq_true hac
      rcases List.mem_cons.mp hb with rfl | hb'
      · exact hac'
      · exact Nat.lt_trans hac' (ih hrest b hb')

theorem p5Sorted_nodup : ∀ l : List Nat, p5Sorted l = true → l.Nodup
  | [], _ => List.nodup_nil
  | [a], _ => List.nodup_cons.mpr ⟨List.not_mem_nil, List.nodup_nil⟩
  | a :: b :: rest, h => by
      simp only [p5Sorted] at h
      rcases Bool.and_eq_true _ _ |>.mp h with ⟨hab, hrest⟩
      have ih := p5Sorted_nodup (b :: rest) hrest
      rw [List.nodup_cons]
      refine ⟨?_, ih⟩
      intro hmem
      have hlt := p5Sorted_lt_all (a := a) (l := b :: rest) (by simp only [p5Sorted]; exact Bool.and_eq_true _ _ |>.mpr ⟨hab, hrest⟩) a hmem
      exact Nat.lt_irrefl a hlt

theorem nodup_map_inj : ∀ S : List (Z7Point 5), (S.map p5Enc).Nodup → S.Nodup
  | [], _ => List.nodup_nil
  | x :: xs, h => by
      rw [List.map_cons] at h
      rw [List.nodup_cons] at h
      rw [List.nodup_cons]
      refine ⟨?_, nodup_map_inj xs h.2⟩
      intro hx
      apply h.1
      rw [List.mem_map]
      exact ⟨x, hx, rfl⟩

theorem nodup_map_inj_sort : ∀ S : List (Z7Point 5), (S.map p5EncSort).Nodup → S.Nodup
  | [], _ => List.nodup_nil
  | x :: xs, h => by
      rw [List.map_cons] at h
      rw [List.nodup_cons] at h
      rw [List.nodup_cons]
      refine ⟨?_, nodup_map_inj_sort xs h.2⟩
      intro hx
      apply h.1
      rw [List.mem_map]
      exact ⟨x, hx, rfl⟩

theorem p5FastCheck_sound (S : List (Z7Point 5)) (h : p5FastCheck S = true) :
    p5Z7Packing 5 S := by
  unfold p5FastCheck at h
  rcases Bool.and_eq_true _ _ |>.mp h with ⟨hsorted, hzero⟩
  have hz : p5Conflicts S &&& p5Bits S = 0 := beq_iff_eq.mp hzero
  constructor
  · exact nodup_map_inj_sort S (p5Sorted_nodup (S.map p5EncSort) hsorted)
  · intro x hx y hy hne hconf
    have hconfbit : (p5Ball x).testBit (p5Enc y) = true := (p5Ball_testBit x y).mpr hconf
    have hneenc : p5Enc x ≠ p5Enc y := by
      intro he
      exact hne (p5Enc_inj x y he)
    have hcb : (p5Conflicts S).testBit (p5Enc y) = true := by
      rw [p5Conflicts_spec]
      exact ⟨x, hx, hconfbit, hneenc⟩
    have hbb : (p5Bits S).testBit (p5Enc y) = true := by
      rw [p5Bits_spec]
      exact ⟨y, hy, rfl⟩
    have hand : (p5Conflicts S &&& p5Bits S).testBit (p5Enc y) = true := by
      rw [Nat.testBit_and, hcb, hbb]
      rfl
    rw [hz] at hand
    rw [Nat.zero_testBit] at hand
    exact Bool.noConfusion hand

/-! ## The full seed: all 367 rows of `seeds/d5_M367.txt` -/

def p5Seed367 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 1 0 4,
    p5Pt5 0 0 1 2 5,
    p5Pt5 0 0 3 6 4,
    p5Pt5 0 0 4 5 6,
    p5Pt5 0 0 5 4 1,
    p5Pt5 0 0 6 1 2,
    p5Pt5 0 0 6 3 3,
    p5Pt5 0 1 0 5 4,
    p5Pt5 0 1 1 4 6,
    p5Pt5 0 1 2 4 4,
    p5Pt5 0 1 3 1 5,
    p5Pt5 0 1 3 3 6,
    p5Pt5 0 1 4 0 0,
    p5Pt5 0 1 5 6 2,
    p5Pt5 0 2 0 0 5,
    p5Pt5 0 2 0 2 6,
    p5Pt5 0 2 1 6 0,
    p5Pt5 0 2 2 6 5,
    p5Pt5 0 2 3 5 0,
    p5Pt5 0 2 4 2 1,
    p5Pt5 0 2 4 4 2,
    p5Pt5 0 2 5 1 3,
    p5Pt5 0 2 6 3 4,
    p5Pt5 0 3 0 4 0,
    p5Pt5 0 3 1 1 1,
    p5Pt5 0 3 1 3 2,
    p5Pt5 0 3 2 1 6,
    p5Pt5 0 3 2 3 0,
    p5Pt5 0 3 3 0 1,
    p5Pt5 0 3 4 6 3,
    p5Pt5 0 3 6 5 5,
    p5Pt5 0 4 0 6 1,
    p5Pt5 0 4 1 5 3,
    p5Pt5 0 4 2 5 1,
    p5Pt5 0 4 3 2 2,
    p5Pt5 0 4 3 4 3,
    p5Pt5 0 4 5 1 4,
    p5Pt5 0 4 5 3 5,
    p5Pt5 0 4 6 0 6,
    p5Pt5 0 4 6 2 0,
    p5Pt5 0 5 0 1 2,
    p5Pt5 0 5 0 3 3,
    p5Pt5 0 5 2 0 2,
    p5Pt5 0 5 3 6 4,
    p5Pt5 0 5 5 5 6,
    p5Pt5 0 5 6 4 1,
    p5Pt5 0 6 0 5 3,
    p5Pt5 0 6 2 2 3,
    p5Pt5 0 6 2 4 3,
    p5Pt5 0 6 4 1 4,
    p5Pt5 0 6 4 3 5,
    p5Pt5 0 6 5 0 6,
    p5Pt5 0 6 5 2 0,
    p5Pt5 0 6 6 6 1,
    p5Pt5 1 0 0 1 0,
    p5Pt5 1 0 0 3 1,
    p5Pt5 1 0 1 0 2,
    p5Pt5 1 0 2 0 0,
    p5Pt5 1 0 2 2 1,
    p5Pt5 1 0 3 6 2,
    p5Pt5 1 0 5 5 4,
    p5Pt5 1 0 6 4 6,
    p5Pt5 1 1 0 5 2,
    p5Pt5 1 1 2 4 2,
    p5Pt5 1 1 3 1 3,
    p5Pt5 1 1 4 3 4,
    p5Pt5 1 1 5 0 5,
    p5Pt5 1 1 5 2 6,
    p5Pt5 1 1 6 6 0,
    p5Pt5 1 2 0 0 3,
    p5Pt5 1 2 1 2 4,
    p5Pt5 1 2 2 6 3,
    p5Pt5 1 2 4 5 5,
    p5Pt5 1 2 5 4 0,
    p5Pt5 1 2 6 1 1,
    p5Pt5 1 2 6 3 2,
    p5Pt5 1 3 1 4 5,
    p5Pt5 1 3 3 1 4,
    p5Pt5 1 3 3 3 5,
    p5Pt5 1 3 4 0 6,
    p5Pt5 1 3 5 6 1,
    p5Pt5 1 3 6 5 3,
    p5Pt5 1 4 0 0 4,
    p5Pt5 1 4 0 2 5,
    p5Pt5 1 4 1 6 6,
    p5Pt5 1 4 3 5 6,
    p5Pt5 1 4 4 2 0,
    p5Pt5 1 4 4 4 1,
    p5Pt5 1 4 5 1 2,
    p5Pt5 1 4 5 3 3,
    p5Pt5 1 5 0 4 6,
    p5Pt5 1 5 1 1 0,
    p5Pt5 1 5 1 3 1,
    p5Pt5 1 5 2 1 5,
    p5Pt5 1 5 2 3 6,
    p5Pt5 1 5 3 0 0,
    p5Pt5 1 5 4 6 2,
    p5Pt5 1 5 5 5 4,
    p5Pt5 1 6 0 6 6,
    p5Pt5 1 6 1 5 1,
    p5Pt5 1 6 2 5 6,
    p5Pt5 1 6 3 4 1,
    p5Pt5 1 6 4 1 2,
    p5Pt5 1 6 4 3 3,
    p5Pt5 1 6 6 0 4,
    p5Pt5 1 6 6 2 5,
    p5Pt5 2 0 0 4 4,
    p5Pt5 2 0 1 1 5,
    p5Pt5 2 0 1 3 6,
    p5Pt5 2 0 2 3 4,
    p5Pt5 2 0 3 0 5,
    p5Pt5 2 0 3 2 6,
    p5Pt5 2 0 4 6 0,
    p5Pt5 2 0 5 5 2,
    p5Pt5 2 1 0 6 5,
    p5Pt5 2 1 1 5 0,
    p5Pt5 2 1 2 5 5,
    p5Pt5 2 1 3 4 0,
    p5Pt5 2 1 4 1 1,
    p5Pt5 2 1 4 3 2,
    p5Pt5 2 1 5 0 3,
    p5Pt5 2 1 6 2 4,
    p5Pt5 2 2 0 1 6,
    p5Pt5 2 2 0 3 0,
    p5Pt5 2 2 1 0 1,
    p5Pt5 2 2 1 2 2,
    p5Pt5 2 2 2 0 6,
    p5Pt5 2 2 2 2 0,
    p5Pt5 2 2 3 6 1,
    p5Pt5 2 2 4 5 3,
    p5Pt5 2 2 6 4 5,
    p5Pt5 2 3 0 5 1,
    p5Pt5 2 3 1 4 3,
    p5Pt5 2 3 2 4 1,
    p5Pt5 2 3 3 1 2,
    p5Pt5 2 3 3 3 3,
    p5Pt5 2 3 5 0 4,
    p5Pt5 2 3 5 2 5,
    p5Pt5 2 3 6 6 6,
    p5Pt5 2 4 0 0 2,
    p5Pt5 2 4 0 2 3,
    p5Pt5 2 4 2 6 2,
    p5Pt5 2 4 3 5 4,
    p5Pt5 2 4 5 4 6,
    p5Pt5 2 4 6 1 0,
    p5Pt5 2 4 6 3 1,
    p5Pt5 2 5 0 4 4,
    p5Pt5 2 5 2 1 3,
    p5Pt5 2 5 2 3 4,
    p5Pt5 2 5 4 0 5,
    p5Pt5 2 5 4 2 5,
    p5Pt5 2 5 5 6 0,
    p5Pt5 2 5 6 5 2,
    p5Pt5 2 6 1 6 4,
    p5Pt5 2 6 3 5 4,
    p5Pt5 2 6 4 4 6,
    p5Pt5 2 6 5 1 0,
    p5Pt5 2 6 5 3 1,
    p5Pt5 2 6 6 0 2,
    p5Pt5 2 6 6 2 3,
    p5Pt5 3 0 0 4 2,
    p5Pt5 3 0 1 1 3,
    p5Pt5 3 0 2 1 1,
    p5Pt5 3 0 2 3 2,
    p5Pt5 3 0 3 0 3,
    p5Pt5 3 0 4 2 4,
    p5Pt5 3 0 5 6 5,
    p5Pt5 3 0 6 5 0,
    p5Pt5 3 1 0 6 3,
    p5Pt5 3 1 2 5 3,
    p5Pt5 3 1 4 4 5,
    p5Pt5 3 1 5 1 6,
    p5Pt5 3 1 5 3 0,
    p5Pt5 3 1 6 0 1,
    p5Pt5 3 1 6 2 2,
    p5Pt5 3 2 1 1 4,
    p5Pt5 3 2 1 3 5,
    p5Pt5 3 2 3 0 4,
    p5Pt5 3 2 3 2 5,
    p5Pt5 3 2 4 6 6,
    p5Pt5 3 2 5 5 1,
    p5Pt5 3 2 6 4 3,
    p5Pt5 3 3 0 6 4,
    p5Pt5 3 3 1 5 6,
    p5Pt5 3 3 3 4 6,
    p5Pt5 3 3 4 1 0,
    p5Pt5 3 3 4 3 1,
    p5Pt5 3 3 5 0 2,
    p5Pt5 3 3 5 2 3,
    p5Pt5 3 4 0 1 5,
    p5Pt5 3 4 0 3 6,
    p5Pt5 3 4 1 0 0,
    p5Pt5 3 4 1 2 1,
    p5Pt5 3 4 2 0 5,
    p5Pt5 3 4 2 2 6,
    p5Pt5 3 4 3 6 0,
    p5Pt5 3 4 4 5 2,
    p5Pt5 3 4 5 4 4,
    p5Pt5 3 5 0 5 0,
    p5Pt5 3 5 1 4 2,
    p5Pt5 3 5 2 4 0,
    p5Pt5 3 5 3 1 1,
    p5Pt5 3 5 3 3 2,
    p5Pt5 3 5 4 0 3,
    p5Pt5 3 5 6 6 5,
    p5Pt5 3 6 0 0 0,
    p5Pt5 3 6 0 2 1,
    p5Pt5 3 6 1 6 2,
    p5Pt5 3 6 2 6 0,
    p5Pt5 3 6 3 5 2,
    p5Pt5 3 6 5 4 4,
    p5Pt5 3 6 6 1 5,
    p5Pt5 3 6 6 3 6,
    p5Pt5 4 0 0 5 5,
    p5Pt5 4 0 1 4 0,
    p5Pt5 4 0 2 4 5,
    p5Pt5 4 0 3 1 6,
    p5Pt5 4 0 3 3 0,
    p5Pt5 4 0 4 0 1,
    p5Pt5 4 0 4 2 2,
    p5Pt5 4 0 5 6 3,
    p5Pt5 4 1 0 0 6,
    p5Pt5 4 1 0 2 0,
    p5Pt5 4 1 1 6 1,
    p5Pt5 4 1 2 6 6,
    p5Pt5 4 1 3 5 1,
    p5Pt5 4 1 4 4 3,
    p5Pt5 4 1 6 1 4,
    p5Pt5 4 1 6 3 5,
    p5Pt5 4 2 0 4 1,
    p5Pt5 4 2 1 1 2,
    p5Pt5 4 2 1 3 3,
    p5Pt5 4 2 2 1 0,
    p5Pt5 4 2 2 3 1,
    p5Pt5 4 2 3 0 2,
    p5Pt5 4 2 3 2 3,
    p5Pt5 4 2 5 6 4,
    p5Pt5 4 2 6 5 6,
    p5Pt5 4 3 0 6 2,
    p5Pt5 4 3 2 5 2,
    p5Pt5 4 3 3 4 4,
    p5Pt5 4 3 5 1 5,
    p5Pt5 4 3 5 3 6,
    p5Pt5 4 3 6 0 0,
    p5Pt5 4 3 6 2 1,
    p5Pt5 4 4 0 1 3,
    p5Pt5 4 4 1 3 4,
    p5Pt5 4 4 2 0 3,
    p5Pt5 4 4 3 2 4,
    p5Pt5 4 4 4 6 5,
    p5Pt5 4 4 5 5 0,
    p5Pt5 4 4 6 4 2,
    p5Pt5 4 5 1 5 5,
    p5Pt5 4 5 3 4 5,
    p5Pt5 4 5 4 1 6,
    p5Pt5 4 5 4 3 0,
    p5Pt5 4 5 5 0 1,
    p5Pt5 4 5 5 2 2,
    p5Pt5 4 5 6 6 3,
    p5Pt5 4 6 0 3 4,
    p5Pt5 4 6 1 0 5,
    p5Pt5 4 6 1 2 6,
    p5Pt5 4 6 3 6 5,
    p5Pt5 4 6 4 5 0,
    p5Pt5 4 6 5 4 2,
    p5Pt5 5 0 0 5 3,
    p5Pt5 5 0 2 4 3,
    p5Pt5 5 0 4 1 4,
    p5Pt5 5 0 4 3 5,
    p5Pt5 5 0 5 0 6,
    p5Pt5 5 0 5 2 0,
    p5Pt5 5 0 6 6 1,
    p5Pt5 5 1 1 0 4,
    p5Pt5 5 1 1 2 5,
    p5Pt5 5 1 3 6 4,
    p5Pt5 5 1 4 5 6,
    p5Pt5 5 1 5 4 1,
    p5Pt5 5 1 6 1 2,
    p5Pt5 5 1 6 3 3,
    p5Pt5 5 2 0 5 4,
    p5Pt5 5 2 1 4 6,
    p5Pt5 5 2 3 1 5,
    p5Pt5 5 2 3 3 6,
    p5Pt5 5 2 4 0 0,
    p5Pt5 5 2 4 2 1,
    p5Pt5 5 2 5 6 2,
    p5Pt5 5 3 0 2 6,
    p5Pt5 5 3 1 0 5,
    p5Pt5 5 3 1 6 0,
    p5Pt5 5 3 3 5 0,
    p5Pt5 5 3 4 4 2,
    p5Pt5 5 3 5 1 3,
    p5Pt5 5 3 6 3 4,
    p5Pt5 5 4 0 4 0,
    p5Pt5 5 4 1 1 1,
    p5Pt5 5 4 1 3 2,
    p5Pt5 5 4 2 2 6,
    p5Pt5 5 4 3 0 1,
    p5Pt5 5 4 3 2 2,
    p5Pt5 5 4 4 6 3,
    p5Pt5 5 4 6 5 5,
    p5Pt5 5 5 0 6 1,
    p5Pt5 5 5 1 5 3,
    p5Pt5 5 5 2 5 1,
    p5Pt5 5 5 3 4 3,
    p5Pt5 5 5 5 1 4,
    p5Pt5 5 5 5 3 5,
    p5Pt5 5 5 6 0 6,
    p5Pt5 5 5 6 2 0,
    p5Pt5 5 6 0 1 2,
    p5Pt5 5 6 0 3 2,
    p5Pt5 5 6 2 0 1,
    p5Pt5 5 6 2 2 2,
    p5Pt5 5 6 2 2 4,
    p5Pt5 5 6 3 6 3,
    p5Pt5 5 6 5 5 5,
    p5Pt5 5 6 6 4 0,
    p5Pt5 6 0 0 0 6,
    p5Pt5 6 0 1 5 1,
    p5Pt5 6 0 2 6 6,
    p5Pt5 6 0 3 5 1,
    p5Pt5 6 0 4 2 2,
    p5Pt5 6 0 4 4 3,
    p5Pt5 6 0 6 1 4,
    p5Pt5 6 0 6 3 5,
    p5Pt5 6 1 0 3 1,
    p5Pt5 6 1 1 0 2,
    p5Pt5 6 1 1 2 3,
    p5Pt5 6 1 2 1 0,
    p5Pt5 6 1 2 3 1,
    p5Pt5 6 1 3 0 2,
    p5Pt5 6 1 5 6 4,
    p5Pt5 6 1 6 5 6,
    p5Pt5 6 2 0 5 2,
    p5Pt5 6 2 2 5 2,
    p5Pt5 6 2 3 2 3,
    p5Pt5 6 2 4 4 4,
    p5Pt5 6 2 5 1 5,
    p5Pt5 6 2 5 3 6,
    p5Pt5 6 2 6 0 0,
    p5Pt5 6 3 0 1 3,
    p5Pt5 6 3 1 3 4,
    p5Pt5 6 3 2 0 3,
    p5Pt5 6 3 4 6 5,
    p5Pt5 6 3 5 5 0,
    p5Pt5 6 3 6 3 2,
    p5Pt5 6 4 1 5 5,
    p5Pt5 6 4 3 2 4,
    p5Pt5 6 4 3 4 5,
    p5Pt5 6 4 4 1 6,
    p5Pt5 6 4 4 3 0,
    p5Pt5 6 4 5 0 1,
    p5Pt5 6 4 6 6 3,
    p5Pt5 6 5 0 1 4,
    p5Pt5 6 5 0 3 5,
    p5Pt5 6 5 1 0 6,
    p5Pt5 6 5 3 6 6,
    p5Pt5 6 5 4 5 1,
    p5Pt5 6 5 5 2 2,
    p5Pt5 6 5 5 4 3,
    p5Pt5 6 6 0 5 5,
    p5Pt5 6 6 1 2 0,
    p5Pt5 6 6 2 4 5,
    p5Pt5 6 6 3 1 6,
    p5Pt5 6 6 3 3 0,
    p5Pt5 6 6 4 0 1,
    p5Pt5 6 6 5 6 3
  ]

theorem p5Seed367_length : p5Seed367.length = 367 := rfl

/-- The fast O(M) bitset checker accepts the full 367-point seed by kernel
reduction (`decide`). -/
theorem p5Seed367_check : p5FastCheck p5Seed367 = true := by decide

/-- Full packing theorem for the 367 explicit points of `Z_7^5`. -/
theorem p5Seed367_packing : p5Z7Packing 5 p5Seed367 :=
  p5FastCheck_sound p5Seed367 p5Seed367_check

/-- `Packing d=5 M=367`: there is a 367-point code in `Z_7^5` with pairwise
cyclic `L_infinity` distance at least 2 in at least one coordinate. -/
theorem p5M367_packing : ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 367 :=
  ⟨p5Seed367, p5Seed367_packing, p5Seed367_length⟩


#print axioms QdP5W03.p5Allowed_iff
#print axioms QdP5W03.p5AllowedLo_lt
#print axioms QdP5W03.p5AllowedHi_lt
#print axioms QdP5W03.shiftBit
#print axioms QdP5W03.stepBit
#print axioms QdP5W03.shiftBound
#print axioms QdP5W03.stepBound
#print axioms QdP5W03.p5Cyc7_self
#print axioms QdP5W03.one_testBit
#print axioms QdP5W03.p5Mask1_bound
#print axioms QdP5W03.p5Mask2_bound
#print axioms QdP5W03.p5Mask3_bound
#print axioms QdP5W03.p5Mask4_bound
#print axioms QdP5W03.p5Enc_split4
#print axioms QdP5W03.p5Enc_split3
#print axioms QdP5W03.p5Enc_split2
#print axioms QdP5W03.p5Enc_split1
#print axioms QdP5W03.p5Enc4_lt
#print axioms QdP5W03.p5Enc3_lt
#print axioms QdP5W03.p5Enc2_lt
#print axioms QdP5W03.p5Enc1_lt
#print axioms QdP5W03.p5Ball_testBit_five
#print axioms QdP5W03.p5Z7Conflict_five
#print axioms QdP5W03.p5Ball_testBit
#print axioms QdP5W03.p5Enc_inj
#print axioms QdP5W03.foldl_or_testBit
#print axioms QdP5W03.selfBit_testBit_eq
#print axioms QdP5W03.p5Bits_spec
#print axioms QdP5W03.p5EncSort_inj
#print axioms QdP5W03.p5Ball_self
#print axioms QdP5W03.conflictElem_testBit
#print axioms QdP5W03.p5Conflicts_spec
#print axioms QdP5W03.p5Sorted_lt_all
#print axioms QdP5W03.p5Sorted_nodup
#print axioms QdP5W03.nodup_map_inj
#print axioms QdP5W03.nodup_map_inj_sort
#print axioms QdP5W03.p5FastCheck_sound
#print axioms QdP5W03.p5Seed367_length
#print axioms QdP5W03.p5Seed367_check
#print axioms QdP5W03.p5Seed367_packing
#print axioms QdP5W03.p5M367_packing

end QdP5W03

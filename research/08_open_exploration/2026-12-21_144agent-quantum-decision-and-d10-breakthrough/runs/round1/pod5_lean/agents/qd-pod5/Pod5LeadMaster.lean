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

end QdP5W03

namespace QdLead

open QdP5W03

/-! ### Exact rational-free Bool conflict test and list helpers -/

def adjB (a b : Nat) : Bool := decide (p5Cyc 7 a b < 2)

theorem adjB_iff (a b : Nat) : adjB a b = true ↔ p5Cyc 7 a b < 2 := by
  simp [adjB]

def confB (x y : Z7Point 5) : Bool :=
  adjB (x 0).val (y 0).val && adjB (x 1).val (y 1).val &&
  adjB (x 2).val (y 2).val && adjB (x 3).val (y 3).val &&
  adjB (x 4).val (y 4).val

theorem confB_iff (x y : Z7Point 5) :
    confB x y = true ↔ p5Z7Conflict 5 x y := by
  rw [p5Z7Conflict_five]
  simp [confB, adjB_iff, Bool.and_eq_true, and_assoc]

theorem confB_eq_false_iff (x y : Z7Point 5) :
    confB x y = false ↔ ¬ p5Z7Conflict 5 x y := by
  constructor
  · intro h hc
    have h1 : confB x y = true := (confB_iff x y).mpr hc
    rw [h] at h1
    exact Bool.noConfusion h1
  · intro hc
    cases h : confB x y with
    | false => rfl
    | true => exact absurd ((confB_iff x y).mp h) hc

def allB5 {α : Type} (p : α → Bool) : List α → Bool
  | [] => true
  | a :: as => p a && allB5 p as

theorem allB5_iff {α : Type} (p : α → Bool) (l : List α) :
    allB5 p l = true ↔ ∀ x ∈ l, p x = true := by
  induction l with
  | nil => simp [allB5]
  | cons a as ih =>
      constructor
      · intro h x hx
        rw [allB5] at h
        have h2 := (Bool.and_eq_true _ _).mp h
        rcases List.mem_cons.mp hx with rfl | hmem
        · exact h2.1
        · exact (ih.mp h2.2) x hmem
      · intro h
        rw [allB5]
        refine (Bool.and_eq_true _ _).mpr ⟨h a ?_, ?_⟩
        · simp
        · exact ih.mpr (fun x hx => h x (List.mem_cons_of_mem a hx))

def crossOK (S T : List (Z7Point 5)) : Bool :=
  allB5 (fun x => allB5 (fun y => !confB x y) T) S

theorem crossOK_iff (S T : List (Z7Point 5)) :
    crossOK S T = true ↔ ∀ x ∈ S, ∀ y ∈ T, ¬ p5Z7Conflict 5 x y := by
  simp [crossOK, allB5_iff, confB_eq_false_iff]

theorem p5Cyc_comm_fin (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b
  decide

theorem p5Z7Conflict_comm {d : Nat} (x y : Z7Point d) :
    p5Z7Conflict d x y ↔ p5Z7Conflict d y x := by
  constructor
  · intro h i
    rw [← p5Cyc_comm_fin (x i) (y i)]
    exact h i
  · intro h i
    rw [p5Cyc_comm_fin (x i) (y i)]
    exact h i

theorem p5Z7Conflict_self {d : Nat} (x : Z7Point d) : p5Z7Conflict d x x := by
  intro i
  exact p5Cyc7_self (x i)

/-! ### Concatenation of Z7^5 points into Z7^10 -/

def catZ {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) : Z7Point (d1 + d2) :=
  fun i => Fin.addCases (fun j => x j) (fun j => y j) i

theorem catZ_left {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (j : Fin d1) :
    catZ x y (Fin.castAdd d2 j) = x j := by
  unfold catZ
  exact Fin.addCases_left j

theorem catZ_right {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (j : Fin d2) :
    catZ x y (Fin.natAdd d1 j) = y j := by
  unfold catZ
  exact Fin.addCases_right j

theorem catZ_inj {d1 d2 : Nat} {x x' : Z7Point d1} {y y' : Z7Point d2}
    (h : catZ x y = catZ x' y') : x = x' ∧ y = y' := by
  constructor
  · funext j
    have hj : catZ x y (Fin.castAdd d2 j) = catZ x' y' (Fin.castAdd d2 j) := by rw [h]
    rw [catZ_left, catZ_left] at hj
    exact hj
  · funext j
    have hj : catZ x y (Fin.natAdd d1 j) = catZ x' y' (Fin.natAdd d1 j) := by rw [h]
    rw [catZ_right, catZ_right] at hj
    exact hj

theorem conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    p5Z7Conflict (d1 + d2) (catZ x y) (catZ x' y') ↔
      p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y' := by
  constructor
  · intro h
    constructor
    · intro j
      have := h (Fin.castAdd d2 j)
      simpa [catZ, Fin.addCases_left] using this
    · intro j
      have := h (Fin.natAdd d1 j)
      simpa [catZ, Fin.addCases_right] using this
  · intro h i
    exact Fin.addCases
      (motive := fun i => p5Cyc 7 ((catZ x y) i).val ((catZ x' y') i).val < 2)
      (fun j => by simpa [catZ, Fin.addCases_left] using h.1 j)
      (fun j => by simpa [catZ, Fin.addCases_right] using h.2 j) i

/-! ### Cartesian product rectangles in Z7^10 -/

def rectList (X Y : List (Z7Point 5)) : List (Z7Point 10) :=
  X.flatMap (fun x => Y.map (fun y => catZ x y))

theorem mem_rectList {X Y : List (Z7Point 5)} {z : Z7Point 10} :
    z ∈ rectList X Y ↔ ∃ x ∈ X, ∃ y ∈ Y, z = catZ x y := by
  simp [rectList, List.mem_flatMap, List.mem_map]
  constructor
  · rintro ⟨x, hx, y, hy, h⟩
    exact ⟨x, hx, y, hy, h.symm⟩
  · rintro ⟨x, hx, y, hy, rfl⟩
    exact ⟨x, hx, y, hy, rfl⟩

theorem length_rectList (X Y : List (Z7Point 5)) :
    (rectList X Y).length = X.length * Y.length := by
  induction X with
  | nil => simp [rectList]
  | cons a as ih =>
      simp only [rectList] at ih ⊢
      rw [List.flatMap_cons, List.length_append, List.length_map, ih, List.length_cons, Nat.succ_mul]
      omega

theorem nodup_rectList {X Y : List (Z7Point 5)} (hX : X.Nodup) (hY : Y.Nodup) :
    (rectList X Y).Nodup := by
  induction X with
  | nil => simp [rectList]
  | cons a as ih =>
      rw [List.nodup_cons] at hX
      rw [rectList]
      rw [List.flatMap_cons]
      rw [List.nodup_append]
      refine ⟨?_, ih hX.2, ?_⟩
      · exact List.Pairwise.map (fun y => catZ a y)
          (fun u v hne heq => hne (catZ_inj heq).2) hY
      · intro p hp q hq hpq
        rcases List.mem_map.mp hp with ⟨u, hu, rfl⟩
        rcases mem_rectList.mp hq with ⟨x, hx, v, hv, hqv⟩
        have hax : a = x := (catZ_inj (by rw [← hqv]; exact hpq)).1
        exact hX.1 (hax ▸ hx)

theorem rectPacking {X Y : List (Z7Point 5)}
    (hX : p5Z7Packing 5 X) (hY : p5Z7Packing 5 Y) :
    p5Z7Packing 10 (rectList X Y) := by
  constructor
  · exact nodup_rectList hX.1 hY.1
  · intro z hz w hw hzw hconf
    rcases mem_rectList.mp hz with ⟨x, hx, y, hy, rfl⟩
    rcases mem_rectList.mp hw with ⟨x', hx', y', hy', rfl⟩
    have hc := (conflict_cat_iff x x' y y').mp hconf
    by_cases hxx : x = x'
    · subst hxx
      have hyy : y ≠ y' := fun h => hzw (by rw [h])
      exact hY.2 y hy y' hy' hyy hc.2
    · exact hX.2 x hx x' hx' hxx hc.1

theorem rectCross {X1 Y1 X2 Y2 : List (Z7Point 5)}
    (h : crossOK X1 X2 = true ∨ crossOK Y1 Y2 = true) :
    ∀ z ∈ rectList X1 Y1, ∀ w ∈ rectList X2 Y2,
      ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw hconf
  rcases mem_rectList.mp hz with ⟨x, hx, y, hy, rfl⟩
  rcases mem_rectList.mp hw with ⟨x', hx', y', hy', rfl⟩
  have hc := (conflict_cat_iff x x' y y').mp hconf
  rcases h with hx12 | hy12
  · exact (crossOK_iff X1 X2).mp hx12 x hx x' hx' hc.1
  · exact (crossOK_iff Y1 Y2).mp hy12 y hy y' hy' hc.2

theorem unionPacking {S T : List (Z7Point 10)}
    (hS : p5Z7Packing 10 S) (hT : p5Z7Packing 10 T)
    (hcross : ∀ z ∈ S, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w) :
    p5Z7Packing 10 (S ++ T) := by
  constructor
  · rw [List.nodup_append]
    refine ⟨hS.1, hT.1, ?_⟩
    intro z hz w hw heq
    subst heq
    exact hcross z hz z hw (p5Z7Conflict_self z)
  · intro z hz w hw hzw hconf
    rcases List.mem_append.mp hz with hz | hz <;>
      rcases List.mem_append.mp hw with hw | hw
    · exact hS.2 z hz w hw hzw hconf
    · exact hcross z hz w hw hconf
    · exact hcross w hw z hz ((p5Z7Conflict_comm w z).mpr hconf)
    · exact hT.2 z hz w hw hzw hconf

theorem cross_append_left {S1 S2 T : List (Z7Point 10)}
    (h1 : ∀ z ∈ S1, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w)
    (h2 : ∀ z ∈ S2, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w) :
    ∀ z ∈ S1 ++ S2, ∀ w ∈ T, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  rcases List.mem_append.mp hz with hz | hz
  · exact h1 z hz w hw
  · exact h2 z hz w hw

theorem cross_append_right {S T1 T2 : List (Z7Point 10)}
    (h1 : ∀ z ∈ S, ∀ w ∈ T1, ¬ p5Z7Conflict 10 z w)
    (h2 : ∀ z ∈ S, ∀ w ∈ T2, ¬ p5Z7Conflict 10 z w) :
    ∀ z ∈ S, ∀ w ∈ T1 ++ T2, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  rcases List.mem_append.mp hw with hw | hw
  · exact h1 z hz w hw
  · exact h2 z hz w hw

/-! ### Concrete exact factor sets from the d10 M=134705 seed -/

def LH : List (Z7Point 5) :=
  [p5Pt5 0 0 1 0 4,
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
    p5Pt5 6 6 2 4 5,
    p5Pt5 6 6 3 1 6,
    p5Pt5 6 6 3 3 0,
    p5Pt5 6 6 4 0 1,
    p5Pt5 6 6 5 6 3]

theorem LH_length : LH.length = 363 := rfl

def LE : List (Z7Point 5) :=
  [p5Pt5 4 3 3 4 4,
    p5Pt5 5 4 2 2 6,
    p5Pt5 5 6 3 6 3,
    p5Pt5 6 6 1 2 0]

theorem LE_length : LE.length = 4 := rfl

def LB0 : List (Z7Point 5) :=
  [p5Pt5 0 0 1 1 5,
    p5Pt5 0 0 1 6 4,
    p5Pt5 0 0 3 5 4,
    p5Pt5 0 0 4 4 6,
    p5Pt5 0 0 5 3 1,
    p5Pt5 0 0 6 0 2,
    p5Pt5 0 0 6 2 3,
    p5Pt5 0 1 0 4 4,
    p5Pt5 0 1 1 3 6,
    p5Pt5 0 1 2 3 4,
    p5Pt5 0 1 3 0 5,
    p5Pt5 0 1 3 2 6,
    p5Pt5 0 1 4 6 0,
    p5Pt5 0 1 5 5 2,
    p5Pt5 0 2 0 1 6,
    p5Pt5 0 2 0 6 5,
    p5Pt5 0 2 1 5 0,
    p5Pt5 0 2 2 5 5,
    p5Pt5 0 2 3 4 0,
    p5Pt5 0 2 4 1 1,
    p5Pt5 0 2 4 3 2,
    p5Pt5 0 2 5 0 3,
    p5Pt5 0 2 6 2 4,
    p5Pt5 0 3 0 3 0,
    p5Pt5 0 3 1 0 1,
    p5Pt5 0 3 1 2 2,
    p5Pt5 0 3 2 0 6,
    p5Pt5 0 3 2 2 0,
    p5Pt5 0 3 3 6 1,
    p5Pt5 0 3 4 5 3,
    p5Pt5 0 3 6 4 5,
    p5Pt5 0 4 0 5 1,
    p5Pt5 0 4 1 4 3,
    p5Pt5 0 4 2 4 1,
    p5Pt5 0 4 3 1 2,
    p5Pt5 0 4 3 3 3,
    p5Pt5 0 4 5 0 4,
    p5Pt5 0 4 5 2 5,
    p5Pt5 0 4 6 1 0,
    p5Pt5 0 4 6 6 6,
    p5Pt5 0 5 0 0 2,
    p5Pt5 0 5 0 2 3,
    p5Pt5 0 5 2 6 2,
    p5Pt5 0 5 3 5 4,
    p5Pt5 0 5 5 4 6,
    p5Pt5 0 5 6 3 1,
    p5Pt5 0 6 0 4 3,
    p5Pt5 0 6 2 1 3,
    p5Pt5 0 6 2 3 3,
    p5Pt5 0 6 4 0 4,
    p5Pt5 0 6 4 2 5,
    p5Pt5 0 6 5 1 0,
    p5Pt5 0 6 5 6 6,
    p5Pt5 0 6 6 5 1,
    p5Pt5 1 0 0 0 0,
    p5Pt5 1 0 0 2 1,
    p5Pt5 1 0 1 6 2,
    p5Pt5 1 0 2 1 1,
    p5Pt5 1 0 2 6 0,
    p5Pt5 1 0 3 5 2,
    p5Pt5 1 0 5 4 4,
    p5Pt5 1 0 6 3 6,
    p5Pt5 1 1 0 4 2,
    p5Pt5 1 1 2 3 2,
    p5Pt5 1 1 3 0 3,
    p5Pt5 1 1 4 2 4,
    p5Pt5 1 1 5 1 6,
    p5Pt5 1 1 5 6 5,
    p5Pt5 1 1 6 5 0,
    p5Pt5 1 2 0 6 3,
    p5Pt5 1 2 1 1 4,
    p5Pt5 1 2 2 5 3,
    p5Pt5 1 2 4 4 5,
    p5Pt5 1 2 5 3 0,
    p5Pt5 1 2 6 0 1,
    p5Pt5 1 2 6 2 2,
    p5Pt5 1 3 1 3 5,
    p5Pt5 1 3 3 0 4,
    p5Pt5 1 3 3 2 5,
    p5Pt5 1 3 4 6 6,
    p5Pt5 1 3 5 5 1,
    p5Pt5 1 3 6 4 3,
    p5Pt5 1 4 0 1 5,
    p5Pt5 1 4 0 6 4,
    p5Pt5 1 4 1 5 6,
    p5Pt5 1 4 3 4 6,
    p5Pt5 1 4 4 1 0,
    p5Pt5 1 4 4 3 1,
    p5Pt5 1 4 5 0 2,
    p5Pt5 1 4 5 2 3,
    p5Pt5 1 5 0 3 6,
    p5Pt5 1 5 1 0 0,
    p5Pt5 1 5 1 2 1,
    p5Pt5 1 5 2 0 5,
    p5Pt5 1 5 2 2 6,
    p5Pt5 1 5 3 6 0,
    p5Pt5 1 5 4 5 2,
    p5Pt5 1 5 5 4 4,
    p5Pt5 1 6 0 5 6,
    p5Pt5 1 6 1 4 1,
    p5Pt5 1 6 2 4 6,
    p5Pt5 1 6 3 3 1,
    p5Pt5 1 6 4 0 2,
    p5Pt5 1 6 4 2 3,
    p5Pt5 1 6 6 1 5,
    p5Pt5 1 6 6 6 4,
    p5Pt5 2 0 0 3 4,
    p5Pt5 2 0 1 0 5,
    p5Pt5 2 0 1 2 6,
    p5Pt5 2 0 2 2 4,
    p5Pt5 2 0 3 1 6,
    p5Pt5 2 0 3 6 5,
    p5Pt5 2 0 4 5 0,
    p5Pt5 2 0 5 4 2,
    p5Pt5 2 1 0 5 5,
    p5Pt5 2 1 1 4 0,
    p5Pt5 2 1 2 4 5,
    p5Pt5 2 1 3 3 0,
    p5Pt5 2 1 4 0 1,
    p5Pt5 2 1 4 2 2,
    p5Pt5 2 1 5 6 3,
    p5Pt5 2 1 6 1 4,
    p5Pt5 2 2 0 0 6,
    p5Pt5 2 2 0 2 0,
    p5Pt5 2 2 1 1 2,
    p5Pt5 2 2 1 6 1,
    p5Pt5 2 2 2 1 0,
    p5Pt5 2 2 2 6 6,
    p5Pt5 2 2 3 5 1,
    p5Pt5 2 2 4 4 3,
    p5Pt5 2 2 6 3 5,
    p5Pt5 2 3 0 4 1,
    p5Pt5 2 3 1 3 3,
    p5Pt5 2 3 2 3 1,
    p5Pt5 2 3 3 0 2,
    p5Pt5 2 3 3 2 3,
    p5Pt5 2 3 5 1 5,
    p5Pt5 2 3 5 6 4,
    p5Pt5 2 3 6 5 6,
    p5Pt5 2 4 0 1 3,
    p5Pt5 2 4 0 6 2,
    p5Pt5 2 4 2 5 2,
    p5Pt5 2 4 3 4 4,
    p5Pt5 2 4 5 3 6,
    p5Pt5 2 4 6 0 0,
    p5Pt5 2 4 6 2 1,
    p5Pt5 2 5 0 3 4,
    p5Pt5 2 5 2 0 3,
    p5Pt5 2 5 2 2 4,
    p5Pt5 2 5 4 1 5,
    p5Pt5 2 5 4 6 5,
    p5Pt5 2 5 5 5 0,
    p5Pt5 2 5 6 4 2,
    p5Pt5 2 6 1 5 4,
    p5Pt5 2 6 3 4 4,
    p5Pt5 2 6 4 3 6,
    p5Pt5 2 6 5 0 0,
    p5Pt5 2 6 5 2 1,
    p5Pt5 2 6 6 1 3,
    p5Pt5 2 6 6 6 2,
    p5Pt5 3 0 0 3 2,
    p5Pt5 3 0 1 0 3,
    p5Pt5 3 0 2 0 1,
    p5Pt5 3 0 2 2 2,
    p5Pt5 3 0 3 6 3,
    p5Pt5 3 0 4 1 4,
    p5Pt5 3 0 5 5 5,
    p5Pt5 3 0 6 4 0,
    p5Pt5 3 1 0 5 3,
    p5Pt5 3 1 2 4 3,
    p5Pt5 3 1 4 3 5,
    p5Pt5 3 1 5 0 6,
    p5Pt5 3 1 5 2 0,
    p5Pt5 3 1 6 1 2,
    p5Pt5 3 1 6 6 1,
    p5Pt5 3 2 1 0 4,
    p5Pt5 3 2 1 2 5,
    p5Pt5 3 2 3 1 5,
    p5Pt5 3 2 3 6 4,
    p5Pt5 3 2 4 5 6,
    p5Pt5 3 2 5 4 1,
    p5Pt5 3 2 6 3 3,
    p5Pt5 3 3 0 5 4,
    p5Pt5 3 3 1 4 6,
    p5Pt5 3 3 3 3 6,
    p5Pt5 3 3 4 0 0,
    p5Pt5 3 3 4 2 1,
    p5Pt5 3 3 5 1 3,
    p5Pt5 3 3 5 6 2,
    p5Pt5 3 4 0 0 5,
    p5Pt5 3 4 0 2 6,
    p5Pt5 3 4 1 1 1,
    p5Pt5 3 4 1 6 0,
    p5Pt5 3 4 2 1 6,
    p5Pt5 3 4 2 6 5,
    p5Pt5 3 4 3 5 0,
    p5Pt5 3 4 4 4 2,
    p5Pt5 3 4 5 3 4,
    p5Pt5 3 5 0 4 0,
    p5Pt5 3 5 1 3 2,
    p5Pt5 3 5 2 3 0,
    p5Pt5 3 5 3 0 1,
    p5Pt5 3 5 3 2 2,
    p5Pt5 3 5 4 6 3,
    p5Pt5 3 5 6 5 5,
    p5Pt5 3 6 0 1 1,
    p5Pt5 3 6 0 6 0,
    p5Pt5 3 6 1 5 2,
    p5Pt5 3 6 2 5 0,
    p5Pt5 3 6 3 4 2,
    p5Pt5 3 6 5 3 4,
    p5Pt5 3 6 6 0 5,
    p5Pt5 3 6 6 2 6,
    p5Pt5 4 0 0 4 5,
    p5Pt5 4 0 1 3 0,
    p5Pt5 4 0 2 3 5,
    p5Pt5 4 0 3 0 6,
    p5Pt5 4 0 3 2 0,
    p5Pt5 4 0 4 1 2,
    p5Pt5 4 0 4 6 1,
    p5Pt5 4 0 5 5 3,
    p5Pt5 4 1 0 1 0,
    p5Pt5 4 1 0 6 6,
    p5Pt5 4 1 1 5 1,
    p5Pt5 4 1 2 5 6,
    p5Pt5 4 1 3 4 1,
    p5Pt5 4 1 4 3 3,
    p5Pt5 4 1 6 0 4,
    p5Pt5 4 1 6 2 5,
    p5Pt5 4 2 0 3 1,
    p5Pt5 4 2 1 0 2,
    p5Pt5 4 2 1 2 3,
    p5Pt5 4 2 2 0 0,
    p5Pt5 4 2 2 2 1,
    p5Pt5 4 2 3 1 3,
    p5Pt5 4 2 3 6 2,
    p5Pt5 4 2 5 5 4,
    p5Pt5 4 2 6 4 6,
    p5Pt5 4 3 0 5 2,
    p5Pt5 4 3 2 4 2,
    p5Pt5 4 3 5 0 5,
    p5Pt5 4 3 5 2 6,
    p5Pt5 4 3 6 1 1,
    p5Pt5 4 3 6 6 0,
    p5Pt5 4 4 0 0 3,
    p5Pt5 4 4 1 2 4,
    p5Pt5 4 4 2 6 3,
    p5Pt5 4 4 3 1 4,
    p5Pt5 4 4 5 4 0,
    p5Pt5 4 4 6 3 2,
    p5Pt5 4 5 1 4 5,
    p5Pt5 4 5 4 0 6,
    p5Pt5 4 5 4 2 0,
    p5Pt5 4 5 5 1 2,
    p5Pt5 4 5 5 6 1,
    p5Pt5 4 5 6 5 3,
    p5Pt5 4 6 0 2 4,
    p5Pt5 4 6 1 1 6,
    p5Pt5 4 6 1 6 5,
    p5Pt5 4 6 3 5 5,
    p5Pt5 4 6 4 4 0,
    p5Pt5 4 6 5 3 2,
    p5Pt5 5 0 0 4 3,
    p5Pt5 5 0 2 3 3,
    p5Pt5 5 0 4 2 5,
    p5Pt5 5 0 5 1 0,
    p5Pt5 5 0 5 6 6,
    p5Pt5 5 0 6 5 1,
    p5Pt5 5 1 1 1 5,
    p5Pt5 5 1 1 6 4,
    p5Pt5 5 1 3 5 4,
    p5Pt5 5 1 4 4 6,
    p5Pt5 5 1 5 3 1,
    p5Pt5 5 1 6 0 2,
    p5Pt5 5 1 6 2 3,
    p5Pt5 5 2 0 4 4,
    p5Pt5 5 2 1 3 6,
    p5Pt5 5 2 3 0 5,
    p5Pt5 5 2 3 2 6,
    p5Pt5 5 2 4 1 1,
    p5Pt5 5 2 4 6 0,
    p5Pt5 5 2 5 5 2,
    p5Pt5 5 3 0 1 6,
    p5Pt5 5 3 1 5 0,
    p5Pt5 5 3 1 6 5,
    p5Pt5 5 3 3 4 0,
    p5Pt5 5 3 4 3 2,
    p5Pt5 5 3 5 0 3,
    p5Pt5 5 3 6 2 4,
    p5Pt5 5 4 0 3 0,
    p5Pt5 5 4 1 0 1,
    p5Pt5 5 4 1 2 2,
    p5Pt5 5 4 3 1 2,
    p5Pt5 5 4 3 6 1,
    p5Pt5 5 4 6 4 5,
    p5Pt5 5 5 0 5 1,
    p5Pt5 5 5 1 4 3,
    p5Pt5 5 5 2 4 1,
    p5Pt5 5 5 3 3 3,
    p5Pt5 5 5 5 0 4,
    p5Pt5 5 5 5 2 5,
    p5Pt5 5 5 6 1 0,
    p5Pt5 5 5 6 6 6,
    p5Pt5 5 6 0 0 2,
    p5Pt5 5 6 0 2 2,
    p5Pt5 5 6 2 1 2,
    p5Pt5 5 6 2 1 4,
    p5Pt5 5 6 2 6 1,
    p5Pt5 5 6 5 4 5,
    p5Pt5 5 6 6 3 0,
    p5Pt5 6 0 0 6 6,
    p5Pt5 6 0 1 4 1,
    p5Pt5 6 0 2 5 6,
    p5Pt5 6 0 3 4 1,
    p5Pt5 6 0 4 1 2,
    p5Pt5 6 0 4 3 3,
    p5Pt5 6 0 6 0 4,
    p5Pt5 6 0 6 2 5,
    p5Pt5 6 1 0 2 1,
    p5Pt5 6 1 1 1 3,
    p5Pt5 6 1 1 6 2,
    p5Pt5 6 1 2 0 0,
    p5Pt5 6 1 2 2 1,
    p5Pt5 6 1 3 6 2,
    p5Pt5 6 1 5 5 4,
    p5Pt5 6 1 6 4 6,
    p5Pt5 6 2 0 4 2,
    p5Pt5 6 2 2 4 2,
    p5Pt5 6 2 3 1 3,
    p5Pt5 6 2 4 3 4,
    p5Pt5 6 2 5 0 5,
    p5Pt5 6 2 5 2 6,
    p5Pt5 6 2 6 6 0,
    p5Pt5 6 3 0 0 3,
    p5Pt5 6 3 1 2 4,
    p5Pt5 6 3 2 6 3,
    p5Pt5 6 3 4 5 5,
    p5Pt5 6 3 5 4 0,
    p5Pt5 6 3 6 2 2,
    p5Pt5 6 4 1 4 5,
    p5Pt5 6 4 3 1 4,
    p5Pt5 6 4 4 0 6,
    p5Pt5 6 4 4 2 0,
    p5Pt5 6 4 5 6 1,
    p5Pt5 6 4 6 5 3,
    p5Pt5 6 5 0 0 4,
    p5Pt5 6 5 0 2 5,
    p5Pt5 6 5 1 6 6,
    p5Pt5 6 5 3 5 6,
    p5Pt5 6 5 4 4 1,
    p5Pt5 6 5 5 1 2,
    p5Pt5 6 5 5 3 3,
    p5Pt5 6 6 0 4 5,
    p5Pt5 6 6 2 3 5,
    p5Pt5 6 6 3 0 6,
    p5Pt5 6 6 3 2 0,
    p5Pt5 6 6 4 6 1,
    p5Pt5 6 6 5 5 3]

theorem LB0_length : LB0.length = 358 := rfl

def LC1 : List (Z7Point 5) :=
  [p5Pt5 0 0 1 1 5,
    p5Pt5 0 0 1 6 4,
    p5Pt5 0 0 3 5 4,
    p5Pt5 0 0 4 4 6,
    p5Pt5 0 0 5 3 1,
    p5Pt5 0 0 6 0 2,
    p5Pt5 0 0 6 2 3,
    p5Pt5 0 1 0 4 4,
    p5Pt5 0 1 1 3 6,
    p5Pt5 0 1 2 3 4,
    p5Pt5 0 1 3 0 5,
    p5Pt5 0 1 3 2 6,
    p5Pt5 0 1 4 6 0,
    p5Pt5 0 1 5 5 2,
    p5Pt5 0 2 0 1 6,
    p5Pt5 0 2 0 6 5,
    p5Pt5 0 2 1 5 0,
    p5Pt5 0 2 2 5 5,
    p5Pt5 0 2 3 4 0,
    p5Pt5 0 2 4 1 1,
    p5Pt5 0 2 4 3 2,
    p5Pt5 0 2 5 0 3,
    p5Pt5 0 2 6 2 4,
    p5Pt5 0 3 0 3 0,
    p5Pt5 0 3 1 0 1,
    p5Pt5 0 3 1 2 2,
    p5Pt5 0 3 2 0 6,
    p5Pt5 0 3 2 2 0,
    p5Pt5 0 3 3 6 1,
    p5Pt5 0 3 4 5 3,
    p5Pt5 0 3 6 4 5,
    p5Pt5 0 4 0 5 1,
    p5Pt5 0 4 1 4 3,
    p5Pt5 0 4 2 4 1,
    p5Pt5 0 4 3 1 2,
    p5Pt5 0 4 3 3 3,
    p5Pt5 0 4 5 0 4,
    p5Pt5 0 4 5 2 5,
    p5Pt5 0 4 6 1 0,
    p5Pt5 0 4 6 6 6,
    p5Pt5 0 5 0 0 2,
    p5Pt5 0 5 0 2 3,
    p5Pt5 0 5 2 6 2,
    p5Pt5 0 5 3 5 4,
    p5Pt5 0 5 5 4 6,
    p5Pt5 0 5 6 3 1,
    p5Pt5 0 6 0 4 3,
    p5Pt5 0 6 2 1 3,
    p5Pt5 0 6 2 3 3,
    p5Pt5 0 6 4 0 4,
    p5Pt5 0 6 4 2 5,
    p5Pt5 0 6 5 1 0,
    p5Pt5 0 6 5 6 6,
    p5Pt5 0 6 6 5 1,
    p5Pt5 1 0 0 0 0,
    p5Pt5 1 0 0 2 1,
    p5Pt5 1 0 1 6 2,
    p5Pt5 1 0 2 1 1,
    p5Pt5 1 0 2 6 0,
    p5Pt5 1 0 3 5 2,
    p5Pt5 1 0 5 4 4,
    p5Pt5 1 0 6 3 6,
    p5Pt5 1 1 0 4 2,
    p5Pt5 1 1 2 3 2,
    p5Pt5 1 1 3 0 3,
    p5Pt5 1 1 4 2 4,
    p5Pt5 1 1 5 1 6,
    p5Pt5 1 1 5 6 5,
    p5Pt5 1 1 6 5 0,
    p5Pt5 1 2 0 6 3,
    p5Pt5 1 2 1 1 4,
    p5Pt5 1 2 2 5 3,
    p5Pt5 1 2 4 4 5,
    p5Pt5 1 2 5 3 0,
    p5Pt5 1 2 6 0 1,
    p5Pt5 1 2 6 2 2,
    p5Pt5 1 3 1 3 5,
    p5Pt5 1 3 3 0 4,
    p5Pt5 1 3 3 2 5,
    p5Pt5 1 3 4 6 6,
    p5Pt5 1 3 5 5 1,
    p5Pt5 1 3 6 4 3,
    p5Pt5 1 4 0 1 5,
    p5Pt5 1 4 0 6 4,
    p5Pt5 1 4 1 5 6,
    p5Pt5 1 4 3 4 6,
    p5Pt5 1 4 4 1 0,
    p5Pt5 1 4 4 3 1,
    p5Pt5 1 4 5 0 2,
    p5Pt5 1 4 5 2 3,
    p5Pt5 1 5 0 3 6,
    p5Pt5 1 5 1 0 0,
    p5Pt5 1 5 1 2 1,
    p5Pt5 1 5 2 0 5,
    p5Pt5 1 5 2 2 6,
    p5Pt5 1 5 3 6 0,
    p5Pt5 1 5 4 5 2,
    p5Pt5 1 5 5 4 4,
    p5Pt5 1 6 0 5 6,
    p5Pt5 1 6 1 4 1,
    p5Pt5 1 6 2 4 6,
    p5Pt5 1 6 3 3 1,
    p5Pt5 1 6 4 0 2,
    p5Pt5 1 6 4 2 3,
    p5Pt5 1 6 6 1 5,
    p5Pt5 1 6 6 6 4,
    p5Pt5 2 0 0 3 4,
    p5Pt5 2 0 1 0 5,
    p5Pt5 2 0 1 2 6,
    p5Pt5 2 0 2 2 4,
    p5Pt5 2 0 3 1 6,
    p5Pt5 2 0 3 6 5,
    p5Pt5 2 0 4 5 0,
    p5Pt5 2 0 5 4 2,
    p5Pt5 2 1 0 5 5,
    p5Pt5 2 1 1 4 0,
    p5Pt5 2 1 2 4 5,
    p5Pt5 2 1 3 3 0,
    p5Pt5 2 1 4 0 1,
    p5Pt5 2 1 4 2 2,
    p5Pt5 2 1 5 6 3,
    p5Pt5 2 1 6 1 4,
    p5Pt5 2 2 0 0 6,
    p5Pt5 2 2 0 2 0,
    p5Pt5 2 2 1 1 2,
    p5Pt5 2 2 1 6 1,
    p5Pt5 2 2 2 1 0,
    p5Pt5 2 2 2 6 6,
    p5Pt5 2 2 3 5 1,
    p5Pt5 2 2 4 4 3,
    p5Pt5 2 2 6 3 5,
    p5Pt5 2 3 0 4 1,
    p5Pt5 2 3 1 3 3,
    p5Pt5 2 3 2 3 1,
    p5Pt5 2 3 3 0 2,
    p5Pt5 2 3 3 2 3,
    p5Pt5 2 3 5 1 5,
    p5Pt5 2 3 5 6 4,
    p5Pt5 2 3 6 5 6,
    p5Pt5 2 4 0 1 3,
    p5Pt5 2 4 0 6 2,
    p5Pt5 2 4 2 5 2,
    p5Pt5 2 4 3 4 4,
    p5Pt5 2 4 5 3 6,
    p5Pt5 2 4 6 0 0,
    p5Pt5 2 4 6 2 1,
    p5Pt5 2 5 0 3 4,
    p5Pt5 2 5 2 0 3,
    p5Pt5 2 5 2 2 4,
    p5Pt5 2 5 4 1 5,
    p5Pt5 2 5 4 6 5,
    p5Pt5 2 5 5 5 0,
    p5Pt5 2 5 6 4 2,
    p5Pt5 2 6 1 5 4,
    p5Pt5 2 6 3 4 4,
    p5Pt5 2 6 4 3 6,
    p5Pt5 2 6 5 0 0,
    p5Pt5 2 6 5 2 1,
    p5Pt5 2 6 6 1 3,
    p5Pt5 2 6 6 6 2,
    p5Pt5 3 0 0 3 2,
    p5Pt5 3 0 1 0 3,
    p5Pt5 3 0 2 0 1,
    p5Pt5 3 0 2 2 2,
    p5Pt5 3 0 3 6 3,
    p5Pt5 3 0 4 1 4,
    p5Pt5 3 0 5 5 5,
    p5Pt5 3 0 6 4 0,
    p5Pt5 3 1 0 5 3,
    p5Pt5 3 1 2 4 3,
    p5Pt5 3 1 4 3 5,
    p5Pt5 3 1 5 0 6,
    p5Pt5 3 1 5 2 0,
    p5Pt5 3 1 6 1 2,
    p5Pt5 3 1 6 6 1,
    p5Pt5 3 2 1 0 4,
    p5Pt5 3 2 1 2 5,
    p5Pt5 3 2 3 1 5,
    p5Pt5 3 2 4 5 6,
    p5Pt5 3 2 5 4 1,
    p5Pt5 3 2 6 3 3,
    p5Pt5 3 3 0 5 4,
    p5Pt5 3 3 1 4 6,
    p5Pt5 3 3 3 3 6,
    p5Pt5 3 3 4 0 0,
    p5Pt5 3 3 4 2 1,
    p5Pt5 3 3 5 1 3,
    p5Pt5 3 3 5 6 2,
    p5Pt5 3 4 0 0 5,
    p5Pt5 3 4 0 2 6,
    p5Pt5 3 4 1 1 1,
    p5Pt5 3 4 1 6 0,
    p5Pt5 3 4 2 1 6,
    p5Pt5 3 4 3 5 0,
    p5Pt5 3 4 4 4 2,
    p5Pt5 3 4 5 3 4,
    p5Pt5 3 5 0 4 0,
    p5Pt5 3 5 1 3 2,
    p5Pt5 3 5 2 3 0,
    p5Pt5 3 5 3 0 1,
    p5Pt5 3 5 3 2 2,
    p5Pt5 3 5 4 6 3,
    p5Pt5 3 5 6 5 5,
    p5Pt5 3 6 0 1 1,
    p5Pt5 3 6 0 6 0,
    p5Pt5 3 6 1 5 2,
    p5Pt5 3 6 2 5 0,
    p5Pt5 3 6 3 4 2,
    p5Pt5 3 6 5 3 4,
    p5Pt5 3 6 6 0 5,
    p5Pt5 3 6 6 2 6,
    p5Pt5 4 0 0 4 5,
    p5Pt5 4 0 1 3 0,
    p5Pt5 4 0 2 3 5,
    p5Pt5 4 0 3 0 6,
    p5Pt5 4 0 3 2 0,
    p5Pt5 4 0 4 1 2,
    p5Pt5 4 0 4 6 1,
    p5Pt5 4 0 5 5 3,
    p5Pt5 4 1 0 1 0,
    p5Pt5 4 1 0 6 6,
    p5Pt5 4 1 1 5 1,
    p5Pt5 4 1 2 5 6,
    p5Pt5 4 1 3 4 1,
    p5Pt5 4 1 4 3 3,
    p5Pt5 4 1 6 0 4,
    p5Pt5 4 1 6 2 5,
    p5Pt5 4 2 0 3 1,
    p5Pt5 4 2 1 0 2,
    p5Pt5 4 2 1 2 3,
    p5Pt5 4 2 2 0 0,
    p5Pt5 4 2 2 2 1,
    p5Pt5 4 2 3 1 3,
    p5Pt5 4 2 3 6 2,
    p5Pt5 4 2 5 5 4,
    p5Pt5 4 2 6 4 6,
    p5Pt5 4 3 0 5 2,
    p5Pt5 4 3 2 4 2,
    p5Pt5 4 3 3 3 4,
    p5Pt5 4 3 5 0 5,
    p5Pt5 4 3 5 2 6,
    p5Pt5 4 3 6 1 1,
    p5Pt5 4 3 6 6 0,
    p5Pt5 4 4 0 0 3,
    p5Pt5 4 4 1 2 4,
    p5Pt5 4 4 3 1 4,
    p5Pt5 4 4 4 5 5,
    p5Pt5 4 4 5 4 0,
    p5Pt5 4 4 6 3 2,
    p5Pt5 4 5 1 4 5,
    p5Pt5 4 5 3 3 5,
    p5Pt5 4 5 4 0 6,
    p5Pt5 4 5 4 2 0,
    p5Pt5 4 5 5 1 2,
    p5Pt5 4 5 5 6 1,
    p5Pt5 4 5 6 5 3,
    p5Pt5 4 6 0 2 4,
    p5Pt5 4 6 1 1 6,
    p5Pt5 4 6 1 6 5,
    p5Pt5 4 6 3 5 5,
    p5Pt5 4 6 4 4 0,
    p5Pt5 4 6 5 3 2,
    p5Pt5 5 0 0 4 3,
    p5Pt5 5 0 2 3 3,
    p5Pt5 5 0 4 0 4,
    p5Pt5 5 0 4 2 5,
    p5Pt5 5 0 5 1 0,
    p5Pt5 5 0 5 6 6,
    p5Pt5 5 0 6 5 1,
    p5Pt5 5 1 1 1 5,
    p5Pt5 5 1 1 6 4,
    p5Pt5 5 1 3 5 4,
    p5Pt5 5 1 4 4 6,
    p5Pt5 5 1 5 3 1,
    p5Pt5 5 1 6 0 2,
    p5Pt5 5 1 6 2 3,
    p5Pt5 5 2 0 4 4,
    p5Pt5 5 2 1 3 6,
    p5Pt5 5 2 3 0 5,
    p5Pt5 5 2 3 2 6,
    p5Pt5 5 2 4 1 1,
    p5Pt5 5 2 4 6 0,
    p5Pt5 5 2 5 5 2,
    p5Pt5 5 3 0 1 6,
    p5Pt5 5 3 1 5 0,
    p5Pt5 5 3 4 3 2,
    p5Pt5 5 3 5 0 3,
    p5Pt5 5 3 6 2 4,
    p5Pt5 5 4 0 3 0,
    p5Pt5 5 4 1 0 1,
    p5Pt5 5 4 1 2 2,
    p5Pt5 5 4 2 1 6,
    p5Pt5 5 4 3 1 2,
    p5Pt5 5 4 3 6 1,
    p5Pt5 5 4 4 5 3,
    p5Pt5 5 4 6 4 5,
    p5Pt5 5 5 0 5 1,
    p5Pt5 5 5 1 4 3,
    p5Pt5 5 5 3 3 3,
    p5Pt5 5 5 5 0 4,
    p5Pt5 5 5 5 2 5,
    p5Pt5 5 5 6 1 0,
    p5Pt5 5 5 6 6 6,
    p5Pt5 5 6 0 0 2,
    p5Pt5 5 6 0 2 2,
    p5Pt5 5 6 2 6 1,
    p5Pt5 5 6 3 5 3,
    p5Pt5 5 6 5 4 5,
    p5Pt5 5 6 6 3 0,
    p5Pt5 6 0 0 6 6,
    p5Pt5 6 0 2 5 6,
    p5Pt5 6 0 3 4 1,
    p5Pt5 6 0 4 1 2,
    p5Pt5 6 0 4 3 3,
    p5Pt5 6 0 6 0 4,
    p5Pt5 6 0 6 2 5,
    p5Pt5 6 1 0 2 1,
    p5Pt5 6 1 1 1 3,
    p5Pt5 6 1 1 6 2,
    p5Pt5 6 1 2 0 0,
    p5Pt5 6 1 2 2 1,
    p5Pt5 6 1 3 6 2,
    p5Pt5 6 1 5 5 4,
    p5Pt5 6 1 6 4 6,
    p5Pt5 6 2 0 4 2,
    p5Pt5 6 2 2 4 2,
    p5Pt5 6 2 3 1 3,
    p5Pt5 6 2 4 3 4,
    p5Pt5 6 2 5 0 5,
    p5Pt5 6 2 5 2 6,
    p5Pt5 6 2 6 6 0,
    p5Pt5 6 3 0 0 3,
    p5Pt5 6 3 1 2 4,
    p5Pt5 6 3 2 6 3,
    p5Pt5 6 3 4 5 5,
    p5Pt5 6 3 5 4 0,
    p5Pt5 6 3 6 2 2,
    p5Pt5 6 4 1 4 5,
    p5Pt5 6 4 3 1 4,
    p5Pt5 6 4 3 3 5,
    p5Pt5 6 4 4 0 6,
    p5Pt5 6 4 4 2 0,
    p5Pt5 6 4 5 6 1,
    p5Pt5 6 4 6 5 3,
    p5Pt5 6 5 0 0 4,
    p5Pt5 6 5 0 2 5,
    p5Pt5 6 5 1 6 6,
    p5Pt5 6 5 3 5 6,
    p5Pt5 6 5 4 4 1,
    p5Pt5 6 5 5 1 2,
    p5Pt5 6 5 5 3 3,
    p5Pt5 6 6 0 4 5,
    p5Pt5 6 6 1 1 0,
    p5Pt5 6 6 2 3 5,
    p5Pt5 6 6 3 0 6,
    p5Pt5 6 6 3 2 0,
    p5Pt5 6 6 4 6 1,
    p5Pt5 6 6 5 5 3]

theorem LC1_length : LC1.length = 358 := rfl

def LF : List (Z7Point 5) :=
  [p5Pt5 4 3 2 5 4,
    p5Pt5 5 4 2 3 0,
    p5Pt5 5 6 2 0 3,
    p5Pt5 6 6 1 3 0]

theorem LF_length : LF.length = 4 := rfl

def LG : List (Z7Point 5) :=
  [p5Pt5 3 2 3 6 4,
    p5Pt5 3 4 2 6 5,
    p5Pt5 4 4 2 6 3,
    p5Pt5 5 3 1 6 5,
    p5Pt5 5 3 3 4 0,
    p5Pt5 5 5 2 4 1,
    p5Pt5 5 6 2 1 2,
    p5Pt5 5 6 2 1 4,
    p5Pt5 6 0 1 4 1]

theorem LG_length : LG.length = 9 := rfl

def LGp : List (Z7Point 5) :=
  [p5Pt5 4 3 3 3 4,
    p5Pt5 4 4 4 5 5,
    p5Pt5 4 5 3 3 5,
    p5Pt5 5 0 4 0 4,
    p5Pt5 5 4 2 1 6,
    p5Pt5 5 4 4 5 3,
    p5Pt5 5 6 3 5 3,
    p5Pt5 6 4 3 3 5,
    p5Pt5 6 6 1 1 0]

theorem LGp_length : LGp.length = 9 := rfl


/-! ### Kernel-checked factor packings -/

theorem LH_check : p5FastCheck LH = true := by decide
theorem LH_packing : p5Z7Packing 5 LH := p5FastCheck_sound LH LH_check
theorem LE_check : p5FastCheck LE = true := by decide
theorem LE_packing : p5Z7Packing 5 LE := p5FastCheck_sound LE LE_check
theorem LB0_check : p5FastCheck LB0 = true := by decide
theorem LB0_packing : p5Z7Packing 5 LB0 := p5FastCheck_sound LB0 LB0_check
theorem LC1_check : p5FastCheck LC1 = true := by decide
theorem LC1_packing : p5Z7Packing 5 LC1 := p5FastCheck_sound LC1 LC1_check
theorem LF_check : p5FastCheck LF = true := by decide
theorem LF_packing : p5Z7Packing 5 LF := p5FastCheck_sound LF LF_check
theorem LG_check : p5FastCheck LG = true := by decide
theorem LG_packing : p5Z7Packing 5 LG := p5FastCheck_sound LG LG_check
theorem LGp_check : p5FastCheck LGp = true := by decide
theorem LGp_packing : p5Z7Packing 5 LGp := p5FastCheck_sound LGp LGp_check

/-! ### Kernel-checked cross-nonconflict facts -/

theorem cross_HE : crossOK LH LE = true := by decide
theorem cross_HF : crossOK LH LF = true := by decide
theorem cross_EB0 : crossOK LE LB0 = true := by decide
theorem cross_C1G : crossOK LC1 LG = true := by decide
theorem cross_C1F : crossOK LC1 LF = true := by decide
theorem cross_EG : crossOK LE LG = true := by decide
theorem cross_B0Gp : crossOK LB0 LGp = true := by decide
theorem cross_FGp : crossOK LF LGp = true := by decide

/-! ### Five-rectangle assembly -/

def rectHH : List (Z7Point 10) := rectList LH LH
def rectEC1 : List (Z7Point 10) := rectList LE LC1
def rectB0E : List (Z7Point 10) := rectList LB0 LE
def rectFG : List (Z7Point 10) := rectList LF LG
def rectGpF : List (Z7Point 10) := rectList LGp LF

theorem rectHH_packing : p5Z7Packing 10 rectHH :=
  rectPacking LH_packing LH_packing
theorem rectEC1_packing : p5Z7Packing 10 rectEC1 :=
  rectPacking LE_packing LC1_packing
theorem rectB0E_packing : p5Z7Packing 10 rectB0E :=
  rectPacking LB0_packing LE_packing
theorem rectFG_packing : p5Z7Packing 10 rectFG :=
  rectPacking LF_packing LG_packing
theorem rectGpF_packing : p5Z7Packing 10 rectGpF :=
  rectPacking LGp_packing LF_packing

theorem rc_1_2 : ∀ z ∈ rectHH, ∀ w ∈ rectEC1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_HE)
theorem rc_1_3 : ∀ z ∈ rectHH, ∀ w ∈ rectB0E, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_HE)
theorem rc_1_4 : ∀ z ∈ rectHH, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_HF)
theorem rc_1_5 : ∀ z ∈ rectHH, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_HF)
theorem rc_2_3 : ∀ z ∈ rectEC1, ∀ w ∈ rectB0E, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_EB0)
theorem rc_2_4 : ∀ z ∈ rectEC1, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_C1G)
theorem rc_2_5 : ∀ z ∈ rectEC1, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_C1F)
theorem rc_3_4 : ∀ z ∈ rectB0E, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr cross_EG)
theorem rc_3_5 : ∀ z ∈ rectB0E, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_B0Gp)
theorem rc_4_5 : ∀ z ∈ rectFG, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl cross_FGp)

def U12 : List (Z7Point 10) := rectHH ++ rectEC1
theorem U12_packing : p5Z7Packing 10 U12 :=
  unionPacking rectHH_packing rectEC1_packing rc_1_2

theorem U12_cross_3 : ∀ z ∈ U12, ∀ w ∈ rectB0E, ¬ p5Z7Conflict 10 z w :=
  cross_append_left rc_1_3 rc_2_3
def U123 : List (Z7Point 10) := U12 ++ rectB0E
theorem U123_packing : p5Z7Packing 10 U123 :=
  unionPacking U12_packing rectB0E_packing U12_cross_3

theorem U123_cross_4 : ∀ z ∈ U123, ∀ w ∈ rectFG, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  have hz' : z ∈ (rectHH ++ rectEC1) ++ rectB0E := hz
  rcases List.mem_append.mp hz' with hz12 | hz3
  · rcases List.mem_append.mp hz12 with hz1 | hz2
    · exact rc_1_4 z hz1 w hw
    · exact rc_2_4 z hz2 w hw
  · exact rc_3_4 z hz3 w hw
def U1234 : List (Z7Point 10) := U123 ++ rectFG
theorem U1234_packing : p5Z7Packing 10 U1234 :=
  unionPacking U123_packing rectFG_packing U123_cross_4

theorem U1234_cross_5 : ∀ z ∈ U1234, ∀ w ∈ rectGpF, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw
  have hz' : z ∈ ((rectHH ++ rectEC1) ++ rectB0E) ++ rectFG := hz
  rcases List.mem_append.mp hz' with hz123 | hz4
  · rcases List.mem_append.mp hz123 with hz12 | hz3
    · rcases List.mem_append.mp hz12 with hz1 | hz2
      · exact rc_1_5 z hz1 w hw
      · exact rc_2_5 z hz2 w hw
    · exact rc_3_5 z hz3 w hw
  · exact rc_4_5 z hz4 w hw
def d10List : List (Z7Point 10) := U1234 ++ rectGpF
theorem d10_packing : p5Z7Packing 10 d10List :=
  unionPacking U1234_packing rectGpF_packing U1234_cross_5

theorem d10List_length : d10List.length = 134705 := by
  simp [d10List, U1234, U123, U12, rectHH, rectEC1, rectB0E, rectFG, rectGpF,
    length_rectList, List.length_append,
    LH_length, LE_length, LB0_length, LC1_length, LF_length, LG_length, LGp_length]

theorem d10_M134705_exists :
    ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 134705 :=
  ⟨d10List, d10_packing, d10List_length⟩

/-! ### Axiom audit for lead-selected declarations -/

#print axioms QdLead.crossOK_iff
#print axioms QdLead.conflict_cat_iff
#print axioms QdLead.rectPacking
#print axioms QdLead.rectCross
#print axioms QdLead.unionPacking
#print axioms QdLead.LH_check
#print axioms QdLead.LE_check
#print axioms QdLead.LB0_check
#print axioms QdLead.LC1_check
#print axioms QdLead.LF_check
#print axioms QdLead.LG_check
#print axioms QdLead.LGp_check
#print axioms QdLead.LH_packing
#print axioms QdLead.LE_packing
#print axioms QdLead.LB0_packing
#print axioms QdLead.LC1_packing
#print axioms QdLead.LF_packing
#print axioms QdLead.LG_packing
#print axioms QdLead.LGp_packing
#print axioms QdLead.cross_HE
#print axioms QdLead.cross_HF
#print axioms QdLead.cross_EB0
#print axioms QdLead.cross_C1G
#print axioms QdLead.cross_C1F
#print axioms QdLead.cross_EG
#print axioms QdLead.cross_B0Gp
#print axioms QdLead.cross_FGp
#print axioms QdLead.rectHH_packing
#print axioms QdLead.rectEC1_packing
#print axioms QdLead.rectB0E_packing
#print axioms QdLead.rectFG_packing
#print axioms QdLead.rectGpF_packing
#print axioms QdLead.U12_packing
#print axioms QdLead.U123_packing
#print axioms QdLead.U1234_packing
#print axioms QdLead.d10_packing
#print axioms QdLead.d10List_length
#print axioms QdLead.d10_M134705_exists

end QdLead

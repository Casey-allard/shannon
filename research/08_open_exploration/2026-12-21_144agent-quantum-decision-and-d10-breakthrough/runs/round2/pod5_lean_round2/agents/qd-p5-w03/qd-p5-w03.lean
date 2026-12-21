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

/-! ## Round 2: generic bitset cross-free criterion -/

/-- Union of the conflict balls of all points of `X`. -/
def p5BallUnion (X : List (Z7Point 5)) : Nat :=
  X.foldl (fun acc x => acc ||| p5Ball x) 0

/-- Bitset cross-free test: the union of the conflict balls of `X` is
disjoint from the point-set bits of `Y`. -/
def p5CrossFast (X Y : List (Z7Point 5)) : Bool :=
  (p5BallUnion X &&& p5Bits Y) == 0

theorem p5Cyc7_symm (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b
  decide

theorem p5Z7Conflict_symm (x y : Z7Point 5) :
    p5Z7Conflict 5 x y ↔ p5Z7Conflict 5 y x := by
  constructor
  · intro h i
    rw [p5Cyc7_symm (y i) (x i)]
    exact h i
  · intro h i
    rw [p5Cyc7_symm (x i) (y i)]
    exact h i

theorem p5BallUnion_spec (X : List (Z7Point 5)) (j : Nat) :
    (p5BallUnion X).testBit j = true ↔ ∃ x ∈ X, (p5Ball x).testBit j = true := by
  unfold p5BallUnion
  rw [foldl_or_testBit (fun x => p5Ball x) X 0 j]
  simp only [Nat.zero_testBit, Bool.false_eq_true, false_or]

/-- Generic cross-free criterion: bitset disjointness of the `p5Ball` union
of `X` and the point-set bits of `Y` implies that no point of `X` conflicts
with any point of `Y`. -/
theorem p5CrossFast_sound (X Y : List (Z7Point 5))
    (h : p5CrossFast X Y = true) :
    ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  intro x hx y hy hconf
  unfold p5CrossFast at h
  have hz : p5BallUnion X &&& p5Bits Y = 0 := beq_iff_eq.mp h
  have hbx : (p5Ball x).testBit (p5Enc y) = true := (p5Ball_testBit x y).mpr hconf
  have hbu : (p5BallUnion X).testBit (p5Enc y) = true := by
    rw [p5BallUnion_spec]
    exact ⟨x, hx, hbx⟩
  have hby : (p5Bits Y).testBit (p5Enc y) = true := by
    rw [p5Bits_spec]
    exact ⟨y, hy, rfl⟩
  have hand : (p5BallUnion X &&& p5Bits Y).testBit (p5Enc y) = true := by
    rw [Nat.testBit_and, hbu, hby]
    rfl
  rw [hz] at hand
  rw [Nat.zero_testBit] at hand
  exact Bool.noConfusion hand

/-- Completeness of the bitset cross-free test. -/
theorem p5CrossFast_eq_true_iff (X Y : List (Z7Point 5)) :
    p5CrossFast X Y = true ↔ ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  constructor
  · exact p5CrossFast_sound X Y
  · intro hfree
    unfold p5CrossFast
    have hz : p5BallUnion X &&& p5Bits Y = 0 := by
      apply Nat.eq_of_testBit_eq
      intro j
      rw [Nat.zero_testBit]
      cases h1 : (p5BallUnion X).testBit j
      · simp [Nat.testBit_and, h1]
      · cases h2 : (p5Bits Y).testBit j
        · simp [Nat.testBit_and, h1, h2]
        · exfalso
          rw [p5BallUnion_spec] at h1
          rw [p5Bits_spec] at h2
          rcases h1 with ⟨x, hx, hxb⟩
          rcases h2 with ⟨y, hy, hyj⟩
          have hconf : p5Z7Conflict 5 x y :=
            (p5Ball_testBit x y).mp (by rw [hyj]; exact hxb)
          exact hfree x hx y hy hconf
    rw [hz]
    rfl

theorem p5CrossFast_symm (X Y : List (Z7Point 5)) :
    p5CrossFast X Y = p5CrossFast Y X := by
  by_cases h : p5CrossFast X Y = true
  · have h2 : p5CrossFast Y X = true := by
      rw [p5CrossFast_eq_true_iff]
      intro y hy x hx hc
      exact (p5CrossFast_eq_true_iff X Y).mp h x hx y hy ((p5Z7Conflict_symm x y).mpr hc)
    rw [h, h2]
  · have hY : p5CrossFast Y X ≠ true := by
      intro h2
      apply h
      rw [p5CrossFast_eq_true_iff]
      intro x hx y hy hc
      exact (p5CrossFast_eq_true_iff Y X).mp h2 y hy x hx ((p5Z7Conflict_symm x y).mp hc)
    have hXf : p5CrossFast X Y = false := by
      cases hv : p5CrossFast X Y <;> simp_all
    have hYf : p5CrossFast Y X = false := by
      cases hv : p5CrossFast Y X <;> simp_all
    rw [hXf, hYf]

theorem p5CrossFast_swap_free (X Y : List (Z7Point 5))
    (h : p5CrossFast Y X = true) :
    ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  intro x hx y hy hc
  exact p5CrossFast_sound Y X h y hy x hx ((p5Z7Conflict_symm x y).mp hc)

/-! ## The 18 exact d=5 factor sets of the M=134753 witness

`p5R i` is the row class `R_i` (first-coordinate values, `RC` size) and
`p5F i` is the common row fiber `F_i` (second-coordinate values, `F` size).
The witness is the disjoint union of the nine rectangles `R_i x F_i`.
All lists are in increasing `p5EncSort` (lexicographic coordinate) order.
-/
def p5R0 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 3 4 2,
    p5Pt5 0 2 0 2 0,
    p5Pt5 0 3 3 1 1,
    p5Pt5 0 5 1 2 3,
    p5Pt5 0 6 0 5 1,
    p5Pt5 0 6 4 1 4,
    p5Pt5 1 1 0 3 3,
    p5Pt5 1 2 3 2 4,
    p5Pt5 1 2 6 6 1,
    p5Pt5 1 3 2 5 2,
    p5Pt5 1 5 0 6 4,
    p5Pt5 1 6 3 5 5,
    p5Pt5 2 1 6 0 4,
    p5Pt5 2 2 2 6 5,
    p5Pt5 2 5 2 1 6,
    p5Pt5 2 6 5 0 0,
    p5Pt5 3 1 1 2 6,
    p5Pt5 3 2 4 1 0,
    p5Pt5 3 4 2 2 2,
    p5Pt5 3 5 1 5 0,
    p5Pt5 3 5 5 1 3,
    p5Pt5 3 6 4 4 1,
    p5Pt5 4 0 1 3 2,
    p5Pt5 4 1 0 6 0,
    p5Pt5 4 1 4 2 3,
    p5Pt5 4 2 3 5 1,
    p5Pt5 4 4 1 6 3,
    p5Pt5 4 5 4 5 4,
    p5Pt5 5 0 0 0 3,
    p5Pt5 5 1 3 6 4,
    p5Pt5 6 0 4 0 1,
    p5Pt5 6 6 1 1 0
  ]
def p5R1 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 6 3,
    p5Pt5 0 0 1 5 5,
    p5Pt5 0 0 2 5 0,
    p5Pt5 0 0 3 3 4,
    p5Pt5 0 0 4 3 6,
    p5Pt5 0 0 5 2 1,
    p5Pt5 0 0 6 0 1,
    p5Pt5 0 1 0 0 5,
    p5Pt5 0 1 1 0 0,
    p5Pt5 0 1 2 6 2,
    p5Pt5 0 1 3 5 4,
    p5Pt5 0 1 4 5 6,
    p5Pt5 0 1 5 4 1,
    p5Pt5 0 1 6 1 3,
    p5Pt5 0 2 1 1 2,
    p5Pt5 0 2 2 0 4,
    p5Pt5 0 2 3 0 6,
    p5Pt5 0 2 4 6 1,
    p5Pt5 0 2 5 3 3,
    p5Pt5 0 2 5 5 3,
    p5Pt5 0 2 6 2 5,
    p5Pt5 0 3 0 3 2,
    p5Pt5 0 3 0 4 0,
    p5Pt5 0 3 1 2 4,
    p5Pt5 0 3 2 2 6,
    p5Pt5 0 3 4 0 3,
    p5Pt5 0 3 6 4 5,
    p5Pt5 0 4 0 2 6,
    p5Pt5 0 4 0 5 2,
    p5Pt5 0 4 1 1 1,
    p5Pt5 0 4 2 0 3,
    p5Pt5 0 4 3 6 5,
    p5Pt5 0 4 4 6 0,
    p5Pt5 0 4 5 5 2,
    p5Pt5 0 4 6 2 4,
    p5Pt5 0 4 6 6 0,
    p5Pt5 0 5 0 3 1,
    p5Pt5 0 5 0 4 6,
    p5Pt5 0 5 2 2 5,
    p5Pt5 0 5 3 1 0,
    p5Pt5 0 5 4 0 2,
    p5Pt5 0 5 5 6 4,
    p5Pt5 0 5 6 4 4,
    p5Pt5 0 6 1 4 3,
    p5Pt5 0 6 2 3 0,
    p5Pt5 0 6 3 2 2,
    p5Pt5 0 6 5 1 6,
    p5Pt5 0 6 6 6 6,
    p5Pt5 1 0 0 2 1,
    p5Pt5 1 0 1 1 3,
    p5Pt5 1 0 2 0 5,
    p5Pt5 1 0 3 0 0,
    p5Pt5 1 0 4 6 2,
    p5Pt5 1 0 5 3 4,
    p5Pt5 1 0 5 5 4,
    p5Pt5 1 0 6 3 6,
    p5Pt5 1 1 0 4 1,
    p5Pt5 1 1 1 2 5,
    p5Pt5 1 1 2 2 0,
    p5Pt5 1 1 3 1 2,
    p5Pt5 1 1 4 0 4,
    p5Pt5 1 1 5 0 6,
    p5Pt5 1 1 6 5 6,
    p5Pt5 1 2 0 5 3,
    p5Pt5 1 2 1 4 5,
    p5Pt5 1 2 2 3 2,
    p5Pt5 1 2 2 4 0,
    p5Pt5 1 2 4 2 6,
    p5Pt5 1 2 5 1 1,
    p5Pt5 1 3 0 6 5,
    p5Pt5 1 3 1 6 0,
    p5Pt5 1 3 3 4 4,
    p5Pt5 1 3 4 3 1,
    p5Pt5 1 3 6 0 3,
    p5Pt5 1 4 1 4 4,
    p5Pt5 1 4 2 3 1,
    p5Pt5 1 4 2 4 6,
    p5Pt5 1 4 3 2 3,
    p5Pt5 1 4 4 1 5,
    p5Pt5 1 4 5 1 0,
    p5Pt5 1 5 1 6 6,
    p5Pt5 1 5 2 5 1,
    p5Pt5 1 5 3 4 3,
    p5Pt5 1 5 4 3 0,
    p5Pt5 1 5 4 3 5,
    p5Pt5 1 5 5 2 2,
    p5Pt5 1 5 6 0 2,
    p5Pt5 1 6 0 1 6,
    p5Pt5 1 6 1 0 1,
    p5Pt5 1 6 2 6 3,
    p5Pt5 1 6 4 5 0,
    p5Pt5 1 6 5 4 2,
    p5Pt5 1 6 6 1 4,
    p5Pt5 2 0 0 5 4,
    p5Pt5 2 0 1 5 6,
    p5Pt5 2 0 2 3 3,
    p5Pt5 2 0 2 4 1,
    p5Pt5 2 0 3 2 5,
    p5Pt5 2 0 4 2 0,
    p5Pt5 2 0 5 1 2,
    p5Pt5 2 0 6 6 2,
    p5Pt5 2 1 0 0 6,
    p5Pt5 2 1 1 6 1,
    p5Pt5 2 1 2 5 3,
    p5Pt5 2 1 3 4 5,
    p5Pt5 2 1 4 3 2,
    p5Pt5 2 1 4 4 0,
    p5Pt5 2 2 0 1 1,
    p5Pt5 2 2 1 0 3,
    p5Pt5 2 2 3 6 0,
    p5Pt5 2 2 4 5 2,
    p5Pt5 2 2 5 2 4,
    p5Pt5 2 2 5 4 4,
    p5Pt5 2 2 6 2 6,
    p5Pt5 2 3 0 2 3,
    p5Pt5 2 3 1 1 5,
    p5Pt5 2 3 2 1 0,
    p5Pt5 2 3 3 0 2,
    p5Pt5 2 3 4 6 4,
    p5Pt5 2 3 5 6 6,
    p5Pt5 2 3 6 3 1,
    p5Pt5 2 4 0 1 0,
    p5Pt5 2 4 1 0 2,
    p5Pt5 2 4 2 6 4,
    p5Pt5 2 4 3 6 6,
    p5Pt5 2 4 4 5 1,
    p5Pt5 2 4 5 4 3,
    p5Pt5 2 4 6 1 5,
    p5Pt5 2 4 6 5 1,
    p5Pt5 2 5 0 2 2,
    p5Pt5 2 5 1 1 4,
    p5Pt5 2 5 3 0 1,
    p5Pt5 2 5 4 6 3,
    p5Pt5 2 5 5 5 5,
    p5Pt5 2 5 6 3 0,
    p5Pt5 2 6 0 3 4,
    p5Pt5 2 6 0 4 2,
    p5Pt5 2 6 1 3 6,
    p5Pt5 2 6 2 2 1,
    p5Pt5 2 6 3 1 3,
    p5Pt5 2 6 4 0 5,
    p5Pt5 2 6 6 5 0,
    p5Pt5 3 0 0 1 2,
    p5Pt5 3 0 1 0 4,
    p5Pt5 3 0 2 0 6,
    p5Pt5 3 0 3 6 1,
    p5Pt5 3 0 4 5 3,
    p5Pt5 3 0 5 4 5,
    p5Pt5 3 0 6 2 0,
    p5Pt5 3 1 0 2 4,
    p5Pt5 3 1 2 1 1,
    p5Pt5 3 1 3 0 3,
    p5Pt5 3 1 4 6 5,
    p5Pt5 3 1 5 6 0,
    p5Pt5 3 1 6 3 2,
    p5Pt5 3 2 0 4 4,
    p5Pt5 3 2 0 4 6,
    p5Pt5 3 2 1 3 1,
    p5Pt5 3 2 2 2 3,
    p5Pt5 3 2 3 1 5,
    p5Pt5 3 2 5 0 2,
    p5Pt5 3 2 6 5 2,
    p5Pt5 3 3 0 6 6,
    p5Pt5 3 3 1 5 1,
    p5Pt5 3 3 2 3 5,
    p5Pt5 3 3 2 4 3,
    p5Pt5 3 3 3 3 0,
    p5Pt5 3 3 4 2 2,
    p5Pt5 3 3 6 6 4,
    p5Pt5 3 4 0 4 3,
    p5Pt5 3 4 1 3 0,
    p5Pt5 3 4 3 1 4,
    p5Pt5 3 4 4 1 6,
    p5Pt5 3 4 5 0 1,
    p5Pt5 3 5 0 5 5,
    p5Pt5 3 5 2 3 4,
    p5Pt5 3 5 2 4 2,
    p5Pt5 3 5 3 3 6,
    p5Pt5 3 5 4 2 1,
    p5Pt5 3 5 6 6 3,
    p5Pt5 3 6 0 0 0,
    p5Pt5 3 6 1 6 2,
    p5Pt5 3 6 2 5 4,
    p5Pt5 3 6 3 5 6,
    p5Pt5 3 6 4 3 3,
    p5Pt5 3 6 5 2 5,
    p5Pt5 3 6 6 0 5,
    p5Pt5 4 0 0 4 0,
    p5Pt5 4 0 0 4 5,
    p5Pt5 4 0 2 2 4,
    p5Pt5 4 0 3 2 6,
    p5Pt5 4 0 4 1 1,
    p5Pt5 4 0 5 0 3,
    p5Pt5 4 0 6 5 3,
    p5Pt5 4 1 1 5 2,
    p5Pt5 4 1 2 4 4,
    p5Pt5 4 1 2 4 6,
    p5Pt5 4 1 3 3 1,
    p5Pt5 4 1 5 1 5,
    p5Pt5 4 1 6 6 5,
    p5Pt5 4 2 0 0 2,
    p5Pt5 4 2 1 6 4,
    p5Pt5 4 2 2 6 6,
    p5Pt5 4 2 4 3 5,
    p5Pt5 4 2 4 4 3,
    p5Pt5 4 2 5 3 0,
    p5Pt5 4 2 6 1 0,
    p5Pt5 4 3 0 1 4,
    p5Pt5 4 3 1 1 6,
    p5Pt5 4 3 2 0 1,
    p5Pt5 4 3 3 6 3,
    p5Pt5 4 3 4 5 5,
    p5Pt5 4 3 5 1 4,
    p5Pt5 4 3 5 5 0,
    p5Pt5 4 3 6 2 2,
    p5Pt5 4 4 0 0 1,
    p5Pt5 4 4 2 5 5,
    p5Pt5 4 4 3 5 0,
    p5Pt5 4 4 4 3 4,
    p5Pt5 4 4 4 4 2,
    p5Pt5 4 4 5 3 6,
    p5Pt5 4 5 0 1 3,
    p5Pt5 4 5 1 0 5,
    p5Pt5 4 5 2 0 0,
    p5Pt5 4 5 3 6 2,
    p5Pt5 4 5 5 5 6,
    p5Pt5 4 5 6 2 1,
    p5Pt5 4 5 6 4 1,
    p5Pt5 4 6 0 2 5,
    p5Pt5 4 6 1 2 0,
    p5Pt5 4 6 2 1 2,
    p5Pt5 4 6 3 0 4,
    p5Pt5 4 6 4 0 6,
    p5Pt5 4 6 5 6 1,
    p5Pt5 4 6 6 3 3,
    p5Pt5 5 0 1 6 5,
    p5Pt5 5 0 2 6 0,
    p5Pt5 5 0 3 5 2,
    p5Pt5 5 0 4 4 4,
    p5Pt5 5 0 5 3 1,
    p5Pt5 5 0 6 1 1,
    p5Pt5 5 1 0 1 5,
    p5Pt5 5 1 1 1 0,
    p5Pt5 5 1 2 0 2,
    p5Pt5 5 1 4 5 6,
    p5Pt5 5 1 5 5 1,
    p5Pt5 5 1 6 2 3,
    p5Pt5 5 2 0 3 0,
    p5Pt5 5 2 1 2 2,
    p5Pt5 5 2 2 1 4,
    p5Pt5 5 2 4 0 0,
    p5Pt5 5 2 5 6 3,
    p5Pt5 5 2 6 3 5,
    p5Pt5 5 2 6 4 3,
    p5Pt5 5 3 0 5 0,
    p5Pt5 5 3 1 4 2,
    p5Pt5 5 3 3 2 0,
    p5Pt5 5 3 4 1 2,
    p5Pt5 5 3 6 5 5,
    p5Pt5 5 4 0 3 6,
    p5Pt5 5 4 1 2 1,
    p5Pt5 5 4 2 1 3,
    p5Pt5 5 4 3 0 5,
    p5Pt5 5 4 4 0 0,
    p5Pt5 5 4 5 6 2,
    p5Pt5 5 4 6 3 4,
    p5Pt5 5 5 0 5 6,
    p5Pt5 5 5 1 3 3,
    p5Pt5 5 5 1 4 1,
    p5Pt5 5 5 2 2 5,
    p5Pt5 5 5 3 2 0,
    p5Pt5 5 5 4 1 2,
    p5Pt5 5 5 5 0 4,
    p5Pt5 5 5 6 5 4,
    p5Pt5 5 6 0 6 1,
    p5Pt5 5 6 1 5 3,
    p5Pt5 5 6 2 4 5,
    p5Pt5 5 6 3 3 2,
    p5Pt5 5 6 3 4 0,
    p5Pt5 5 6 4 2 4,
    p5Pt5 5 6 5 2 6,
    p5Pt5 5 6 6 0 6,
    p5Pt5 6 0 0 3 0,
    p5Pt5 6 0 1 2 2,
    p5Pt5 6 0 2 1 4,
    p5Pt5 6 0 3 1 6,
    p5Pt5 6 0 5 6 3,
    p5Pt5 6 0 6 4 3,
    p5Pt5 6 1 0 5 0,
    p5Pt5 6 1 1 3 4,
    p5Pt5 6 1 1 4 2,
    p5Pt5 6 1 2 3 6,
    p5Pt5 6 1 3 2 1,
    p5Pt5 6 1 4 1 3,
    p5Pt5 6 1 5 0 5,
    p5Pt5 6 2 0 6 2,
    p5Pt5 6 2 1 5 4,
    p5Pt5 6 2 2 5 6,
    p5Pt5 6 2 3 3 3,
    p5Pt5 6 2 3 4 1,
    p5Pt5 6 2 4 2 5,
    p5Pt5 6 2 5 2 0,
    p5Pt5 6 2 6 0 0,
    p5Pt5 6 3 0 0 4,
    p5Pt5 6 3 1 0 6,
    p5Pt5 6 3 2 6 1,
    p5Pt5 6 3 3 5 3,
    p5Pt5 6 3 4 4 5,
    p5Pt5 6 3 5 4 0,
    p5Pt5 6 3 6 1 2,
    p5Pt5 6 4 1 5 4,
    p5Pt5 6 4 3 3 2,
    p5Pt5 6 4 4 2 4,
    p5Pt5 6 4 5 2 6,
    p5Pt5 6 5 0 0 3,
    p5Pt5 6 5 1 0 5,
    p5Pt5 6 5 2 6 0,
    p5Pt5 6 5 3 5 2,
    p5Pt5 6 5 4 4 4,
    p5Pt5 6 5 5 4 6,
    p5Pt5 6 5 6 1 1,
    p5Pt5 6 6 0 2 5,
    p5Pt5 6 6 2 0 2,
    p5Pt5 6 6 3 6 4,
    p5Pt5 6 6 4 6 6,
    p5Pt5 6 6 5 5 1,
    p5Pt5 6 6 6 2 3
  ]
def p5R2 : List (Z7Point 5) :=
  [
    p5Pt5 0 3 5 6 5,
    p5Pt5 1 3 4 4 6,
    p5Pt5 6 4 3 4 0
  ]
def p5R3 : List (Z7Point 5) :=
  [
    p5Pt5 3 4 0 3 5,
    p5Pt5 4 4 6 1 6,
    p5Pt5 5 3 1 3 4,
    p5Pt5 6 0 6 4 5,
    p5Pt5 6 4 5 3 2
  ]
def p5R4 : List (Z7Point 5) :=
  [
    p5Pt5 2 4 6 3 5,
    p5Pt5 5 3 2 3 5,
    p5Pt5 5 4 6 0 6,
    p5Pt5 6 1 6 5 5,
    p5Pt5 6 5 5 3 1
  ]
def p5R5 : List (Z7Point 5) :=
  [
    p5Pt5 2 3 5 4 6,
    p5Pt5 6 3 5 0 5,
    p5Pt5 6 4 2 4 6
  ]
def p5R6 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 0 4,
    p5Pt5 0 0 2 1 3,
    p5Pt5 0 0 4 2 2,
    p5Pt5 0 0 5 5 0,
    p5Pt5 0 0 6 3 0,
    p5Pt5 0 1 0 1 2,
    p5Pt5 0 1 1 4 1,
    p5Pt5 0 1 2 2 1,
    p5Pt5 0 1 3 5 0,
    p5Pt5 0 1 3 6 5,
    p5Pt5 0 1 4 3 0,
    p5Pt5 0 1 5 0 4,
    p5Pt5 0 2 0 3 5,
    p5Pt5 0 2 1 5 6,
    p5Pt5 0 2 1 6 4,
    p5Pt5 0 2 2 3 6,
    p5Pt5 0 2 2 4 4,
    p5Pt5 0 2 3 0 3,
    p5Pt5 0 2 5 1 2,
    p5Pt5 0 2 6 4 0,
    p5Pt5 0 3 0 4 3,
    p5Pt5 0 3 1 0 2,
    p5Pt5 0 3 5 2 0,
    p5Pt5 0 3 6 6 3,
    p5Pt5 0 4 1 0 0,
    p5Pt5 0 4 1 1 5,
    p5Pt5 0 4 2 4 4,
    p5Pt5 0 4 3 2 4,
    p5Pt5 0 4 3 2 6,
    p5Pt5 0 4 4 5 3,
    p5Pt5 0 4 6 6 1,
    p5Pt5 0 5 0 4 3,
    p5Pt5 0 5 2 5 2,
    p5Pt5 0 5 3 3 2,
    p5Pt5 0 5 4 6 1,
    p5Pt5 0 5 6 0 6,
    p5Pt5 0 5 6 1 4,
    p5Pt5 0 6 1 3 1,
    p5Pt5 0 6 2 0 5,
    p5Pt5 0 6 2 6 0,
    p5Pt5 0 6 4 0 6,
    p5Pt5 0 6 5 4 3,
    p5Pt5 1 0 0 1 0,
    p5Pt5 1 0 0 2 5,
    p5Pt5 1 0 1 4 6,
    p5Pt5 1 0 1 5 4,
    p5Pt5 1 0 2 2 6,
    p5Pt5 1 0 2 3 4,
    p5Pt5 1 0 3 6 3,
    p5Pt5 1 0 5 0 2,
    p5Pt5 1 0 6 4 5,
    p5Pt5 1 1 1 6 2,
    p5Pt5 1 1 3 0 1,
    p5Pt5 1 1 4 4 5,
    p5Pt5 1 1 5 1 0,
    p5Pt5 1 1 5 2 5,
    p5Pt5 1 1 6 5 3,
    p5Pt5 1 2 1 0 0,
    p5Pt5 1 2 1 1 5,
    p5Pt5 1 2 3 1 6,
    p5Pt5 1 2 4 5 3,
    p5Pt5 1 2 5 3 3,
    p5Pt5 1 3 1 2 3,
    p5Pt5 1 3 3 3 2,
    p5Pt5 1 3 4 6 1,
    p5Pt5 1 3 6 1 4,
    p5Pt5 1 4 0 4 1,
    p5Pt5 1 4 1 2 1,
    p5Pt5 1 4 2 5 0,
    p5Pt5 1 4 2 6 5,
    p5Pt5 1 4 6 1 2,
    p5Pt5 1 5 0 5 6,
    p5Pt5 1 5 1 3 6,
    p5Pt5 1 5 2 0 3,
    p5Pt5 1 5 4 1 2,
    p5Pt5 1 5 5 4 1,
    p5Pt5 1 5 5 5 6,
    p5Pt5 1 5 6 2 0,
    p5Pt5 1 6 0 0 2,
    p5Pt5 1 6 2 1 1,
    p5Pt5 1 6 3 4 0,
    p5Pt5 1 6 4 2 0,
    p5Pt5 1 6 4 3 5,
    p5Pt5 1 6 5 6 4,
    p5Pt5 2 0 0 3 1,
    p5Pt5 2 0 1 0 5,
    p5Pt5 2 0 1 6 0,
    p5Pt5 2 0 3 0 6,
    p5Pt5 2 0 3 1 4,
    p5Pt5 2 0 4 4 3,
    p5Pt5 2 0 5 2 3,
    p5Pt5 2 0 6 5 1,
    p5Pt5 2 1 1 1 3,
    p5Pt5 2 1 2 4 2,
    p5Pt5 2 1 3 2 2,
    p5Pt5 2 1 4 5 1,
    p5Pt5 2 1 5 3 1,
    p5Pt5 2 1 6 6 6,
    p5Pt5 2 2 0 4 1,
    p5Pt5 2 2 1 2 1,
    p5Pt5 2 2 2 5 0,
    p5Pt5 2 2 4 0 4,
    p5Pt5 2 2 4 6 6,
    p5Pt5 2 2 6 1 2,
    p5Pt5 2 3 0 5 6,
    p5Pt5 2 3 0 6 4,
    p5Pt5 2 3 2 0 3,
    p5Pt5 2 3 4 1 2,
    p5Pt5 2 3 5 4 1,
    p5Pt5 2 3 6 2 0,
    p5Pt5 2 4 0 6 2,
    p5Pt5 2 4 2 0 1,
    p5Pt5 2 4 4 2 0,
    p5Pt5 2 4 4 2 5,
    p5Pt5 2 4 5 5 4,
    p5Pt5 2 4 6 3 3,
    p5Pt5 2 5 0 0 0,
    p5Pt5 2 5 0 1 5,
    p5Pt5 2 5 2 2 4,
    p5Pt5 2 5 3 5 3,
    p5Pt5 2 5 4 3 3,
    p5Pt5 2 5 5 6 2,
    p5Pt5 2 6 0 2 3,
    p5Pt5 2 6 1 5 2,
    p5Pt5 2 6 2 3 2,
    p5Pt5 2 6 3 6 1,
    p5Pt5 2 6 5 1 5,
    p5Pt5 2 6 6 4 3,
    p5Pt5 3 0 1 1 1,
    p5Pt5 3 0 2 4 0,
    p5Pt5 3 0 2 5 5,
    p5Pt5 3 0 3 2 0,
    p5Pt5 3 0 3 3 5,
    p5Pt5 3 0 4 5 6,
    p5Pt5 3 0 4 6 4,
    p5Pt5 3 0 5 3 6,
    p5Pt5 3 0 6 0 2,
    p5Pt5 3 1 0 4 6,
    p5Pt5 3 1 0 5 4,
    p5Pt5 3 1 1 3 4,
    p5Pt5 3 1 2 6 3,
    p5Pt5 3 1 4 0 2,
    p5Pt5 3 1 6 1 0,
    p5Pt5 3 2 0 6 2,
    p5Pt5 3 2 2 0 1,
    p5Pt5 3 2 3 4 5,
    p5Pt5 3 2 4 2 5,
    p5Pt5 3 2 5 5 4,
    p5Pt5 3 2 6 2 5,
    p5Pt5 3 2 6 3 3,
    p5Pt5 3 3 2 1 6,
    p5Pt5 3 3 2 2 4,
    p5Pt5 3 3 3 5 3,
    p5Pt5 3 3 4 3 3,
    p5Pt5 3 3 5 6 2,
    p5Pt5 3 4 0 1 3,
    p5Pt5 3 4 1 4 2,
    p5Pt5 3 4 3 5 1,
    p5Pt5 3 4 5 6 0,
    p5Pt5 3 5 0 2 1,
    p5Pt5 3 5 1 6 5,
    p5Pt5 3 5 2 3 0,
    p5Pt5 3 5 3 0 4,
    p5Pt5 3 5 3 6 6,
    p5Pt5 3 5 6 4 1,
    p5Pt5 3 6 0 3 6,
    p5Pt5 3 6 1 0 3,
    p5Pt5 3 6 3 1 2,
    p5Pt5 3 6 5 2 1,
    p5Pt5 3 6 6 5 6,
    p5Pt5 3 6 6 6 4,
    p5Pt5 4 0 0 5 2,
    p5Pt5 4 0 2 6 1,
    p5Pt5 4 0 4 0 0,
    p5Pt5 4 0 4 1 5,
    p5Pt5 4 0 5 4 4,
    p5Pt5 4 0 6 1 5,
    p5Pt5 4 0 6 2 3,
    p5Pt5 4 1 2 0 6,
    p5Pt5 4 1 2 1 4,
    p5Pt5 4 1 3 4 3,
    p5Pt5 4 1 5 5 2,
    p5Pt5 4 1 6 3 1,
    p5Pt5 4 2 0 0 5,
    p5Pt5 4 2 0 1 3,
    p5Pt5 4 2 1 4 2,
    p5Pt5 4 2 2 2 2,
    p5Pt5 4 2 4 3 1,
    p5Pt5 4 2 5 0 5,
    p5Pt5 4 2 5 6 0,
    p5Pt5 4 3 0 2 1,
    p5Pt5 4 3 1 5 0,
    p5Pt5 4 3 1 5 5,
    p5Pt5 4 3 2 3 0,
    p5Pt5 4 3 3 0 4,
    p5Pt5 4 3 3 6 6,
    p5Pt5 4 3 5 1 3,
    p5Pt5 4 3 6 4 1,
    p5Pt5 4 4 3 0 2,
    p5Pt5 4 4 4 3 1,
    p5Pt5 4 4 5 1 1,
    p5Pt5 4 4 6 5 4,
    p5Pt5 4 5 1 0 1,
    p5Pt5 4 5 2 4 5,
    p5Pt5 4 5 3 1 0,
    p5Pt5 4 5 3 2 5,
    p5Pt5 4 5 4 4 6,
    p5Pt5 4 5 5 3 4,
    p5Pt5 4 5 6 6 2,
    p5Pt5 4 6 0 4 4,
    p5Pt5 4 6 1 1 6,
    p5Pt5 4 6 1 2 4,
    p5Pt5 4 6 2 5 3,
    p5Pt5 4 6 3 3 3,
    p5Pt5 4 6 4 6 2,
    p5Pt5 4 6 6 0 0,
    p5Pt5 5 0 2 1 2,
    p5Pt5 5 0 3 4 1,
    p5Pt5 5 0 4 2 1,
    p5Pt5 5 0 5 5 0,
    p5Pt5 5 1 0 1 1,
    p5Pt5 5 1 1 4 0,
    p5Pt5 5 1 1 5 5,
    p5Pt5 5 1 2 2 0,
    p5Pt5 5 1 2 3 5,
    p5Pt5 5 1 3 5 6,
    p5Pt5 5 1 4 3 6,
    p5Pt5 5 1 5 0 3,
    p5Pt5 5 2 0 2 6,
    p5Pt5 5 2 1 6 3,
    p5Pt5 5 2 3 0 2,
    p5Pt5 5 2 5 1 1,
    p5Pt5 5 3 1 0 1,
    p5Pt5 5 3 3 1 0,
    p5Pt5 5 3 4 5 4,
    p5Pt5 5 3 5 3 4,
    p5Pt5 5 3 6 6 2,
    p5Pt5 5 4 1 0 6,
    p5Pt5 5 4 1 1 4,
    p5Pt5 5 4 3 2 3,
    p5Pt5 5 4 4 5 2,
    p5Pt5 5 5 0 2 2,
    p5Pt5 5 5 0 4 2,
    p5Pt5 5 5 4 0 5,
    p5Pt5 5 5 4 6 0,
    p5Pt5 5 5 6 1 4,
    p5Pt5 5 6 0 3 0,
    p5Pt5 5 6 0 5 0,
    p5Pt5 5 6 0 6 5,
    p5Pt5 5 6 2 0 4,
    p5Pt5 5 6 2 6 6,
    p5Pt5 5 6 4 1 3,
    p5Pt5 6 0 0 5 3,
    p5Pt5 6 0 1 3 3,
    p5Pt5 6 0 2 6 2,
    p5Pt5 6 0 6 1 6,
    p5Pt5 6 0 6 2 4,
    p5Pt5 6 1 0 6 1,
    p5Pt5 6 1 2 0 0,
    p5Pt5 6 1 2 1 5,
    p5Pt5 6 1 4 1 6,
    p5Pt5 6 1 4 2 4,
    p5Pt5 6 1 4 4 4,
    p5Pt5 6 1 5 5 2,
    p5Pt5 6 1 6 3 2,
    p5Pt5 6 2 0 0 6,
    p5Pt5 6 2 0 1 4,
    p5Pt5 6 2 3 5 2,
    p5Pt5 6 2 4 3 2,
    p5Pt5 6 2 5 6 0,
    p5Pt5 6 3 0 2 2,
    p5Pt5 6 3 1 5 1,
    p5Pt5 6 3 3 0 5,
    p5Pt5 6 3 3 6 0,
    p5Pt5 6 4 0 2 0,
    p5Pt5 6 4 1 6 4,
    p5Pt5 6 4 3 0 3,
    p5Pt5 6 4 5 1 2,
    p5Pt5 6 5 1 0 2,
    p5Pt5 6 5 3 1 1,
    p5Pt5 6 5 4 5 5,
    p5Pt5 6 5 5 3 5,
    p5Pt5 6 5 6 6 3,
    p5Pt5 6 6 1 2 5,
    p5Pt5 6 6 2 4 6,
    p5Pt5 6 6 2 5 4,
    p5Pt5 6 6 3 2 6,
    p5Pt5 6 6 3 3 4,
    p5Pt5 6 6 4 6 3,
    p5Pt5 6 6 6 0 1
  ]
def p5R7 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 6 6,
    p5Pt5 0 2 6 5 5,
    p5Pt5 0 3 4 4 0,
    p5Pt5 0 3 4 5 5,
    p5Pt5 0 3 5 3 5,
    p5Pt5 0 6 6 2 2,
    p5Pt5 1 3 6 0 6,
    p5Pt5 1 4 4 0 4,
    p5Pt5 1 4 4 0 6,
    p5Pt5 1 5 6 3 5,
    p5Pt5 2 2 3 3 0,
    p5Pt5 2 4 3 4 5,
    p5Pt5 5 0 5 6 5,
    p5Pt5 5 2 6 4 6,
    p5Pt5 5 2 6 5 4,
    p5Pt5 5 3 3 2 5,
    p5Pt5 5 3 4 4 6,
    p5Pt5 5 4 6 6 0,
    p5Pt5 5 5 2 3 1,
    p5Pt5 5 5 2 5 1,
    p5Pt5 5 6 5 4 2,
    p5Pt5 6 3 2 3 1,
    p5Pt5 6 4 6 4 0,
    p5Pt5 6 4 6 5 5,
    p5Pt5 6 5 4 4 0,
    p5Pt5 6 5 5 2 0
  ]
def p5R8 : List (Z7Point 5) :=
  [
    p5Pt5 0 4 5 3 3,
    p5Pt5 2 3 1 3 6,
    p5Pt5 2 3 1 4 4,
    p5Pt5 2 5 1 4 4,
    p5Pt5 3 2 5 4 6,
    p5Pt5 3 3 0 0 0,
    p5Pt5 3 4 5 0 5,
    p5Pt5 4 4 0 2 6,
    p5Pt5 4 4 0 3 4,
    p5Pt5 4 4 6 4 6,
    p5Pt5 4 5 5 2 6,
    p5Pt5 5 2 0 3 4,
    p5Pt5 5 3 5 2 6,
    p5Pt5 5 4 2 4 3,
    p5Pt5 6 2 2 2 3,
    p5Pt5 6 3 5 1 4,
    p5Pt5 6 4 0 3 5,
    p5Pt5 6 4 1 5 6,
    p5Pt5 6 6 0 4 5
  ]
def p5F0 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 6 3,
    p5Pt5 0 0 1 5 5,
    p5Pt5 0 0 2 5 0,
    p5Pt5 0 0 3 3 4,
    p5Pt5 0 0 3 4 2,
    p5Pt5 0 0 4 3 6,
    p5Pt5 0 0 5 2 1,
    p5Pt5 0 0 6 0 1,
    p5Pt5 0 1 0 0 5,
    p5Pt5 0 1 1 0 0,
    p5Pt5 0 1 2 6 2,
    p5Pt5 0 1 3 5 4,
    p5Pt5 0 1 4 5 6,
    p5Pt5 0 1 5 4 1,
    p5Pt5 0 1 6 1 3,
    p5Pt5 0 2 0 2 0,
    p5Pt5 0 2 1 1 2,
    p5Pt5 0 2 2 0 4,
    p5Pt5 0 2 3 0 6,
    p5Pt5 0 2 4 6 1,
    p5Pt5 0 2 5 3 3,
    p5Pt5 0 2 5 5 3,
    p5Pt5 0 2 6 2 5,
    p5Pt5 0 3 0 3 2,
    p5Pt5 0 3 0 4 0,
    p5Pt5 0 3 1 2 4,
    p5Pt5 0 3 2 2 6,
    p5Pt5 0 3 3 1 1,
    p5Pt5 0 3 4 0 3,
    p5Pt5 0 3 5 6 5,
    p5Pt5 0 3 6 4 5,
    p5Pt5 0 4 0 2 6,
    p5Pt5 0 4 0 5 2,
    p5Pt5 0 4 1 1 1,
    p5Pt5 0 4 2 0 3,
    p5Pt5 0 4 3 6 5,
    p5Pt5 0 4 4 6 0,
    p5Pt5 0 4 5 5 2,
    p5Pt5 0 4 6 2 4,
    p5Pt5 0 4 6 6 0,
    p5Pt5 0 5 0 3 1,
    p5Pt5 0 5 0 4 6,
    p5Pt5 0 5 1 2 3,
    p5Pt5 0 5 2 2 5,
    p5Pt5 0 5 3 1 0,
    p5Pt5 0 5 4 0 2,
    p5Pt5 0 5 5 6 4,
    p5Pt5 0 5 6 4 4,
    p5Pt5 0 6 0 5 1,
    p5Pt5 0 6 1 4 3,
    p5Pt5 0 6 2 3 0,
    p5Pt5 0 6 3 2 2,
    p5Pt5 0 6 4 1 4,
    p5Pt5 0 6 5 1 6,
    p5Pt5 0 6 6 6 6,
    p5Pt5 1 0 0 2 1,
    p5Pt5 1 0 1 1 3,
    p5Pt5 1 0 2 0 5,
    p5Pt5 1 0 3 0 0,
    p5Pt5 1 0 4 6 2,
    p5Pt5 1 0 5 3 4,
    p5Pt5 1 0 5 5 4,
    p5Pt5 1 0 6 3 6,
    p5Pt5 1 1 0 3 3,
    p5Pt5 1 1 0 4 1,
    p5Pt5 1 1 1 2 5,
    p5Pt5 1 1 2 2 0,
    p5Pt5 1 1 3 1 2,
    p5Pt5 1 1 4 0 4,
    p5Pt5 1 1 5 0 6,
    p5Pt5 1 1 6 5 6,
    p5Pt5 1 2 0 5 3,
    p5Pt5 1 2 1 4 5,
    p5Pt5 1 2 2 3 2,
    p5Pt5 1 2 2 4 0,
    p5Pt5 1 2 3 2 4,
    p5Pt5 1 2 4 2 6,
    p5Pt5 1 2 5 1 1,
    p5Pt5 1 2 6 6 1,
    p5Pt5 1 3 0 6 5,
    p5Pt5 1 3 1 6 0,
    p5Pt5 1 3 2 5 2,
    p5Pt5 1 3 3 4 4,
    p5Pt5 1 3 4 3 1,
    p5Pt5 1 3 4 4 6,
    p5Pt5 1 3 6 0 3,
    p5Pt5 1 4 1 4 4,
    p5Pt5 1 4 2 3 1,
    p5Pt5 1 4 2 4 6,
    p5Pt5 1 4 3 2 3,
    p5Pt5 1 4 4 1 5,
    p5Pt5 1 4 5 1 0,
    p5Pt5 1 5 0 6 4,
    p5Pt5 1 5 1 6 6,
    p5Pt5 1 5 2 5 1,
    p5Pt5 1 5 3 4 3,
    p5Pt5 1 5 4 3 0,
    p5Pt5 1 5 4 3 5,
    p5Pt5 1 5 5 2 2,
    p5Pt5 1 5 6 0 2,
    p5Pt5 1 6 0 1 6,
    p5Pt5 1 6 1 0 1,
    p5Pt5 1 6 2 6 3,
    p5Pt5 1 6 3 5 5,
    p5Pt5 1 6 4 5 0,
    p5Pt5 1 6 5 4 2,
    p5Pt5 1 6 6 1 4,
    p5Pt5 2 0 0 5 4,
    p5Pt5 2 0 1 5 6,
    p5Pt5 2 0 2 3 3,
    p5Pt5 2 0 2 4 1,
    p5Pt5 2 0 3 2 5,
    p5Pt5 2 0 4 2 0,
    p5Pt5 2 0 5 1 2,
    p5Pt5 2 0 6 6 2,
    p5Pt5 2 1 0 0 6,
    p5Pt5 2 1 1 6 1,
    p5Pt5 2 1 2 5 3,
    p5Pt5 2 1 3 4 5,
    p5Pt5 2 1 4 3 2,
    p5Pt5 2 1 4 4 0,
    p5Pt5 2 1 6 0 4,
    p5Pt5 2 2 0 1 1,
    p5Pt5 2 2 1 0 3,
    p5Pt5 2 2 2 6 5,
    p5Pt5 2 2 3 6 0,
    p5Pt5 2 2 4 5 2,
    p5Pt5 2 2 5 2 4,
    p5Pt5 2 2 5 4 4,
    p5Pt5 2 2 6 2 6,
    p5Pt5 2 3 0 2 3,
    p5Pt5 2 3 1 1 5,
    p5Pt5 2 3 2 1 0,
    p5Pt5 2 3 3 0 2,
    p5Pt5 2 3 4 6 4,
    p5Pt5 2 3 5 6 6,
    p5Pt5 2 3 6 3 1,
    p5Pt5 2 4 0 1 0,
    p5Pt5 2 4 1 0 2,
    p5Pt5 2 4 2 6 4,
    p5Pt5 2 4 3 6 6,
    p5Pt5 2 4 4 5 1,
    p5Pt5 2 4 5 4 3,
    p5Pt5 2 4 6 1 5,
    p5Pt5 2 4 6 5 1,
    p5Pt5 2 5 0 2 2,
    p5Pt5 2 5 1 1 4,
    p5Pt5 2 5 2 1 6,
    p5Pt5 2 5 3 0 1,
    p5Pt5 2 5 4 6 3,
    p5Pt5 2 5 5 5 5,
    p5Pt5 2 5 6 3 0,
    p5Pt5 2 6 0 3 4,
    p5Pt5 2 6 0 4 2,
    p5Pt5 2 6 1 3 6,
    p5Pt5 2 6 2 2 1,
    p5Pt5 2 6 3 1 3,
    p5Pt5 2 6 4 0 5,
    p5Pt5 2 6 5 0 0,
    p5Pt5 2 6 6 5 0,
    p5Pt5 3 0 0 1 2,
    p5Pt5 3 0 1 0 4,
    p5Pt5 3 0 2 0 6,
    p5Pt5 3 0 3 6 1,
    p5Pt5 3 0 4 5 3,
    p5Pt5 3 0 5 4 5,
    p5Pt5 3 0 6 2 0,
    p5Pt5 3 1 0 2 4,
    p5Pt5 3 1 1 2 6,
    p5Pt5 3 1 2 1 1,
    p5Pt5 3 1 3 0 3,
    p5Pt5 3 1 4 6 5,
    p5Pt5 3 1 5 6 0,
    p5Pt5 3 1 6 3 2,
    p5Pt5 3 2 0 4 4,
    p5Pt5 3 2 0 4 6,
    p5Pt5 3 2 1 3 1,
    p5Pt5 3 2 2 2 3,
    p5Pt5 3 2 3 1 5,
    p5Pt5 3 2 4 1 0,
    p5Pt5 3 2 5 0 2,
    p5Pt5 3 2 6 5 2,
    p5Pt5 3 3 0 6 6,
    p5Pt5 3 3 1 5 1,
    p5Pt5 3 3 2 3 5,
    p5Pt5 3 3 2 4 3,
    p5Pt5 3 3 3 3 0,
    p5Pt5 3 3 4 2 2,
    p5Pt5 3 3 6 6 4,
    p5Pt5 3 4 0 3 5,
    p5Pt5 3 4 0 4 3,
    p5Pt5 3 4 1 3 0,
    p5Pt5 3 4 2 2 2,
    p5Pt5 3 4 3 1 4,
    p5Pt5 3 4 4 1 6,
    p5Pt5 3 4 5 0 1,
    p5Pt5 3 5 0 5 5,
    p5Pt5 3 5 1 5 0,
    p5Pt5 3 5 2 3 4,
    p5Pt5 3 5 2 4 2,
    p5Pt5 3 5 3 3 6,
    p5Pt5 3 5 4 2 1,
    p5Pt5 3 5 5 1 3,
    p5Pt5 3 5 6 6 3,
    p5Pt5 3 6 0 0 0,
    p5Pt5 3 6 1 6 2,
    p5Pt5 3 6 2 5 4,
    p5Pt5 3 6 3 5 6,
    p5Pt5 3 6 4 3 3,
    p5Pt5 3 6 4 4 1,
    p5Pt5 3 6 5 2 5,
    p5Pt5 3 6 6 0 5,
    p5Pt5 4 0 0 4 0,
    p5Pt5 4 0 0 4 5,
    p5Pt5 4 0 1 3 2,
    p5Pt5 4 0 2 2 4,
    p5Pt5 4 0 3 2 6,
    p5Pt5 4 0 4 1 1,
    p5Pt5 4 0 5 0 3,
    p5Pt5 4 0 6 5 3,
    p5Pt5 4 1 0 6 0,
    p5Pt5 4 1 1 5 2,
    p5Pt5 4 1 2 4 4,
    p5Pt5 4 1 2 4 6,
    p5Pt5 4 1 3 3 1,
    p5Pt5 4 1 4 2 3,
    p5Pt5 4 1 5 1 5,
    p5Pt5 4 1 6 6 5,
    p5Pt5 4 2 0 0 2,
    p5Pt5 4 2 1 6 4,
    p5Pt5 4 2 2 6 6,
    p5Pt5 4 2 3 5 1,
    p5Pt5 4 2 4 3 5,
    p5Pt5 4 2 4 4 3,
    p5Pt5 4 2 5 3 0,
    p5Pt5 4 2 6 1 0,
    p5Pt5 4 3 0 1 4,
    p5Pt5 4 3 1 1 6,
    p5Pt5 4 3 2 0 1,
    p5Pt5 4 3 3 6 3,
    p5Pt5 4 3 4 5 5,
    p5Pt5 4 3 5 1 4,
    p5Pt5 4 3 5 5 0,
    p5Pt5 4 3 6 2 2,
    p5Pt5 4 4 0 0 1,
    p5Pt5 4 4 1 6 3,
    p5Pt5 4 4 2 5 5,
    p5Pt5 4 4 3 5 0,
    p5Pt5 4 4 4 3 4,
    p5Pt5 4 4 4 4 2,
    p5Pt5 4 4 5 3 6,
    p5Pt5 4 4 6 1 6,
    p5Pt5 4 5 0 1 3,
    p5Pt5 4 5 1 0 5,
    p5Pt5 4 5 2 0 0,
    p5Pt5 4 5 3 6 2,
    p5Pt5 4 5 4 5 4,
    p5Pt5 4 5 5 5 6,
    p5Pt5 4 5 6 2 1,
    p5Pt5 4 5 6 4 1,
    p5Pt5 4 6 0 2 5,
    p5Pt5 4 6 1 2 0,
    p5Pt5 4 6 2 1 2,
    p5Pt5 4 6 3 0 4,
    p5Pt5 4 6 4 0 6,
    p5Pt5 4 6 5 6 1,
    p5Pt5 4 6 6 3 3,
    p5Pt5 5 0 0 0 3,
    p5Pt5 5 0 1 6 5,
    p5Pt5 5 0 2 6 0,
    p5Pt5 5 0 3 5 2,
    p5Pt5 5 0 4 4 4,
    p5Pt5 5 0 5 3 1,
    p5Pt5 5 0 6 1 1,
    p5Pt5 5 1 0 1 5,
    p5Pt5 5 1 1 1 0,
    p5Pt5 5 1 2 0 2,
    p5Pt5 5 1 3 6 4,
    p5Pt5 5 1 4 5 6,
    p5Pt5 5 1 5 5 1,
    p5Pt5 5 1 6 2 3,
    p5Pt5 5 2 0 3 0,
    p5Pt5 5 2 1 2 2,
    p5Pt5 5 2 2 1 4,
    p5Pt5 5 2 4 0 0,
    p5Pt5 5 2 5 6 3,
    p5Pt5 5 2 6 3 5,
    p5Pt5 5 2 6 4 3,
    p5Pt5 5 3 0 5 0,
    p5Pt5 5 3 1 3 4,
    p5Pt5 5 3 1 4 2,
    p5Pt5 5 3 3 2 0,
    p5Pt5 5 3 4 1 2,
    p5Pt5 5 3 6 5 5,
    p5Pt5 5 4 0 3 6,
    p5Pt5 5 4 1 2 1,
    p5Pt5 5 4 2 1 3,
    p5Pt5 5 4 3 0 5,
    p5Pt5 5 4 4 0 0,
    p5Pt5 5 4 5 6 2,
    p5Pt5 5 4 6 3 4,
    p5Pt5 5 5 0 5 6,
    p5Pt5 5 5 1 3 3,
    p5Pt5 5 5 1 4 1,
    p5Pt5 5 5 2 2 5,
    p5Pt5 5 5 3 2 0,
    p5Pt5 5 5 4 1 2,
    p5Pt5 5 5 5 0 4,
    p5Pt5 5 5 6 5 4,
    p5Pt5 5 6 0 6 1,
    p5Pt5 5 6 1 5 3,
    p5Pt5 5 6 2 4 5,
    p5Pt5 5 6 3 3 2,
    p5Pt5 5 6 3 4 0,
    p5Pt5 5 6 4 2 4,
    p5Pt5 5 6 5 2 6,
    p5Pt5 5 6 6 0 6,
    p5Pt5 6 0 0 3 0,
    p5Pt5 6 0 1 2 2,
    p5Pt5 6 0 2 1 4,
    p5Pt5 6 0 3 1 6,
    p5Pt5 6 0 4 0 1,
    p5Pt5 6 0 5 6 3,
    p5Pt5 6 0 6 4 3,
    p5Pt5 6 0 6 4 5,
    p5Pt5 6 1 0 5 0,
    p5Pt5 6 1 1 3 4,
    p5Pt5 6 1 1 4 2,
    p5Pt5 6 1 2 3 6,
    p5Pt5 6 1 3 2 1,
    p5Pt5 6 1 4 1 3,
    p5Pt5 6 1 5 0 5,
    p5Pt5 6 2 0 6 2,
    p5Pt5 6 2 1 5 4,
    p5Pt5 6 2 2 5 6,
    p5Pt5 6 2 3 3 3,
    p5Pt5 6 2 3 4 1,
    p5Pt5 6 2 4 2 5,
    p5Pt5 6 2 5 2 0,
    p5Pt5 6 2 6 0 0,
    p5Pt5 6 3 0 0 4,
    p5Pt5 6 3 1 0 6,
    p5Pt5 6 3 2 6 1,
    p5Pt5 6 3 3 5 3,
    p5Pt5 6 3 4 4 5,
    p5Pt5 6 3 5 4 0,
    p5Pt5 6 3 6 1 2,
    p5Pt5 6 4 1 5 4,
    p5Pt5 6 4 3 3 2,
    p5Pt5 6 4 3 4 0,
    p5Pt5 6 4 4 2 4,
    p5Pt5 6 4 5 2 6,
    p5Pt5 6 4 5 3 2,
    p5Pt5 6 5 0 0 3,
    p5Pt5 6 5 1 0 5,
    p5Pt5 6 5 2 6 0,
    p5Pt5 6 5 3 5 2,
    p5Pt5 6 5 4 4 4,
    p5Pt5 6 5 5 4 6,
    p5Pt5 6 5 6 1 1,
    p5Pt5 6 6 0 2 5,
    p5Pt5 6 6 1 1 0,
    p5Pt5 6 6 2 0 2,
    p5Pt5 6 6 3 6 4,
    p5Pt5 6 6 4 6 6,
    p5Pt5 6 6 5 5 1,
    p5Pt5 6 6 6 2 3
  ]
def p5F1 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 6 3,
    p5Pt5 0 0 1 5 5,
    p5Pt5 0 0 2 5 0,
    p5Pt5 0 0 3 3 4,
    p5Pt5 0 0 3 4 2,
    p5Pt5 0 0 4 3 6,
    p5Pt5 0 0 5 2 1,
    p5Pt5 0 0 6 0 1,
    p5Pt5 0 1 0 0 5,
    p5Pt5 0 1 1 0 0,
    p5Pt5 0 1 2 6 2,
    p5Pt5 0 1 3 5 4,
    p5Pt5 0 1 4 5 6,
    p5Pt5 0 1 5 4 1,
    p5Pt5 0 1 6 1 3,
    p5Pt5 0 2 0 2 0,
    p5Pt5 0 2 1 1 2,
    p5Pt5 0 2 2 0 4,
    p5Pt5 0 2 3 0 6,
    p5Pt5 0 2 4 6 1,
    p5Pt5 0 2 5 3 3,
    p5Pt5 0 2 5 5 3,
    p5Pt5 0 2 6 2 5,
    p5Pt5 0 3 0 3 2,
    p5Pt5 0 3 0 4 0,
    p5Pt5 0 3 1 2 4,
    p5Pt5 0 3 2 2 6,
    p5Pt5 0 3 3 1 1,
    p5Pt5 0 3 4 0 3,
    p5Pt5 0 3 6 4 5,
    p5Pt5 0 4 0 2 6,
    p5Pt5 0 4 0 5 2,
    p5Pt5 0 4 1 1 1,
    p5Pt5 0 4 2 0 3,
    p5Pt5 0 4 3 6 5,
    p5Pt5 0 4 4 6 0,
    p5Pt5 0 4 5 5 2,
    p5Pt5 0 4 6 2 4,
    p5Pt5 0 4 6 6 0,
    p5Pt5 0 5 0 3 1,
    p5Pt5 0 5 0 4 6,
    p5Pt5 0 5 1 2 3,
    p5Pt5 0 5 2 2 5,
    p5Pt5 0 5 3 1 0,
    p5Pt5 0 5 4 0 2,
    p5Pt5 0 5 5 6 4,
    p5Pt5 0 5 6 4 4,
    p5Pt5 0 6 0 5 1,
    p5Pt5 0 6 1 4 3,
    p5Pt5 0 6 2 3 0,
    p5Pt5 0 6 3 2 2,
    p5Pt5 0 6 4 1 4,
    p5Pt5 0 6 5 1 6,
    p5Pt5 0 6 6 6 6,
    p5Pt5 1 0 0 2 1,
    p5Pt5 1 0 1 1 3,
    p5Pt5 1 0 2 0 5,
    p5Pt5 1 0 3 0 0,
    p5Pt5 1 0 4 6 2,
    p5Pt5 1 0 5 3 4,
    p5Pt5 1 0 5 5 4,
    p5Pt5 1 0 6 3 6,
    p5Pt5 1 1 0 3 3,
    p5Pt5 1 1 0 4 1,
    p5Pt5 1 1 1 2 5,
    p5Pt5 1 1 2 2 0,
    p5Pt5 1 1 3 1 2,
    p5Pt5 1 1 4 0 4,
    p5Pt5 1 1 5 0 6,
    p5Pt5 1 1 6 5 6,
    p5Pt5 1 2 0 5 3,
    p5Pt5 1 2 1 4 5,
    p5Pt5 1 2 2 3 2,
    p5Pt5 1 2 2 4 0,
    p5Pt5 1 2 3 2 4,
    p5Pt5 1 2 4 2 6,
    p5Pt5 1 2 5 1 1,
    p5Pt5 1 2 6 6 1,
    p5Pt5 1 3 0 6 5,
    p5Pt5 1 3 1 6 0,
    p5Pt5 1 3 2 5 2,
    p5Pt5 1 3 3 4 4,
    p5Pt5 1 3 4 3 1,
    p5Pt5 1 3 6 0 3,
    p5Pt5 1 4 1 4 4,
    p5Pt5 1 4 2 3 1,
    p5Pt5 1 4 2 4 6,
    p5Pt5 1 4 3 2 3,
    p5Pt5 1 4 4 1 5,
    p5Pt5 1 4 5 1 0,
    p5Pt5 1 5 0 6 4,
    p5Pt5 1 5 1 6 6,
    p5Pt5 1 5 2 5 1,
    p5Pt5 1 5 3 4 3,
    p5Pt5 1 5 4 3 0,
    p5Pt5 1 5 4 3 5,
    p5Pt5 1 5 5 2 2,
    p5Pt5 1 5 6 0 2,
    p5Pt5 1 6 0 1 6,
    p5Pt5 1 6 1 0 1,
    p5Pt5 1 6 2 6 3,
    p5Pt5 1 6 3 5 5,
    p5Pt5 1 6 4 5 0,
    p5Pt5 1 6 5 4 2,
    p5Pt5 1 6 6 1 4,
    p5Pt5 2 0 0 5 4,
    p5Pt5 2 0 1 5 6,
    p5Pt5 2 0 2 3 3,
    p5Pt5 2 0 2 4 1,
    p5Pt5 2 0 3 2 5,
    p5Pt5 2 0 4 2 0,
    p5Pt5 2 0 5 1 2,
    p5Pt5 2 0 6 6 2,
    p5Pt5 2 1 0 0 6,
    p5Pt5 2 1 1 6 1,
    p5Pt5 2 1 2 5 3,
    p5Pt5 2 1 3 4 5,
    p5Pt5 2 1 4 3 2,
    p5Pt5 2 1 4 4 0,
    p5Pt5 2 1 6 0 4,
    p5Pt5 2 2 0 1 1,
    p5Pt5 2 2 1 0 3,
    p5Pt5 2 2 2 6 5,
    p5Pt5 2 2 3 6 0,
    p5Pt5 2 2 4 5 2,
    p5Pt5 2 2 5 2 4,
    p5Pt5 2 2 5 4 4,
    p5Pt5 2 2 6 2 6,
    p5Pt5 2 3 0 2 3,
    p5Pt5 2 3 1 1 5,
    p5Pt5 2 3 2 1 0,
    p5Pt5 2 3 3 0 2,
    p5Pt5 2 3 4 6 4,
    p5Pt5 2 3 5 6 6,
    p5Pt5 2 3 6 3 1,
    p5Pt5 2 4 0 1 0,
    p5Pt5 2 4 1 0 2,
    p5Pt5 2 4 2 6 4,
    p5Pt5 2 4 3 6 6,
    p5Pt5 2 4 4 5 1,
    p5Pt5 2 4 5 4 3,
    p5Pt5 2 4 6 1 5,
    p5Pt5 2 4 6 5 1,
    p5Pt5 2 5 0 2 2,
    p5Pt5 2 5 1 1 4,
    p5Pt5 2 5 2 1 6,
    p5Pt5 2 5 3 0 1,
    p5Pt5 2 5 4 6 3,
    p5Pt5 2 5 5 5 5,
    p5Pt5 2 5 6 3 0,
    p5Pt5 2 6 0 3 4,
    p5Pt5 2 6 0 4 2,
    p5Pt5 2 6 1 3 6,
    p5Pt5 2 6 2 2 1,
    p5Pt5 2 6 3 1 3,
    p5Pt5 2 6 4 0 5,
    p5Pt5 2 6 5 0 0,
    p5Pt5 2 6 6 5 0,
    p5Pt5 3 0 0 1 2,
    p5Pt5 3 0 1 0 4,
    p5Pt5 3 0 2 0 6,
    p5Pt5 3 0 3 6 1,
    p5Pt5 3 0 4 5 3,
    p5Pt5 3 0 5 4 5,
    p5Pt5 3 0 6 2 0,
    p5Pt5 3 1 0 2 4,
    p5Pt5 3 1 1 2 6,
    p5Pt5 3 1 2 1 1,
    p5Pt5 3 1 3 0 3,
    p5Pt5 3 1 4 6 5,
    p5Pt5 3 1 5 6 0,
    p5Pt5 3 1 6 3 2,
    p5Pt5 3 2 0 4 4,
    p5Pt5 3 2 0 4 6,
    p5Pt5 3 2 1 3 1,
    p5Pt5 3 2 2 2 3,
    p5Pt5 3 2 3 1 5,
    p5Pt5 3 2 4 1 0,
    p5Pt5 3 2 5 0 2,
    p5Pt5 3 2 6 5 2,
    p5Pt5 3 3 0 6 6,
    p5Pt5 3 3 1 5 1,
    p5Pt5 3 3 2 3 5,
    p5Pt5 3 3 2 4 3,
    p5Pt5 3 3 3 3 0,
    p5Pt5 3 3 4 2 2,
    p5Pt5 3 3 6 6 4,
    p5Pt5 3 4 0 4 3,
    p5Pt5 3 4 1 3 0,
    p5Pt5 3 4 2 2 2,
    p5Pt5 3 4 3 1 4,
    p5Pt5 3 4 4 1 6,
    p5Pt5 3 4 5 0 1,
    p5Pt5 3 5 0 5 5,
    p5Pt5 3 5 1 5 0,
    p5Pt5 3 5 2 3 4,
    p5Pt5 3 5 2 4 2,
    p5Pt5 3 5 3 3 6,
    p5Pt5 3 5 4 2 1,
    p5Pt5 3 5 5 1 3,
    p5Pt5 3 5 6 6 3,
    p5Pt5 3 6 0 0 0,
    p5Pt5 3 6 1 6 2,
    p5Pt5 3 6 2 5 4,
    p5Pt5 3 6 3 5 6,
    p5Pt5 3 6 4 3 3,
    p5Pt5 3 6 4 4 1,
    p5Pt5 3 6 5 2 5,
    p5Pt5 3 6 6 0 5,
    p5Pt5 4 0 0 4 0,
    p5Pt5 4 0 0 4 5,
    p5Pt5 4 0 1 3 2,
    p5Pt5 4 0 2 2 4,
    p5Pt5 4 0 3 2 6,
    p5Pt5 4 0 4 1 1,
    p5Pt5 4 0 5 0 3,
    p5Pt5 4 0 6 5 3,
    p5Pt5 4 1 0 6 0,
    p5Pt5 4 1 1 5 2,
    p5Pt5 4 1 2 4 4,
    p5Pt5 4 1 2 4 6,
    p5Pt5 4 1 3 3 1,
    p5Pt5 4 1 4 2 3,
    p5Pt5 4 1 5 1 5,
    p5Pt5 4 1 6 6 5,
    p5Pt5 4 2 0 0 2,
    p5Pt5 4 2 1 6 4,
    p5Pt5 4 2 2 6 6,
    p5Pt5 4 2 3 5 1,
    p5Pt5 4 2 4 3 5,
    p5Pt5 4 2 4 4 3,
    p5Pt5 4 2 5 3 0,
    p5Pt5 4 2 6 1 0,
    p5Pt5 4 3 0 1 4,
    p5Pt5 4 3 1 1 6,
    p5Pt5 4 3 2 0 1,
    p5Pt5 4 3 3 6 3,
    p5Pt5 4 3 4 5 5,
    p5Pt5 4 3 5 1 4,
    p5Pt5 4 3 5 5 0,
    p5Pt5 4 3 6 2 2,
    p5Pt5 4 4 0 0 1,
    p5Pt5 4 4 1 6 3,
    p5Pt5 4 4 2 5 5,
    p5Pt5 4 4 3 5 0,
    p5Pt5 4 4 4 3 4,
    p5Pt5 4 4 4 4 2,
    p5Pt5 4 4 5 3 6,
    p5Pt5 4 5 0 1 3,
    p5Pt5 4 5 1 0 5,
    p5Pt5 4 5 2 0 0,
    p5Pt5 4 5 3 6 2,
    p5Pt5 4 5 4 5 4,
    p5Pt5 4 5 5 5 6,
    p5Pt5 4 5 6 2 1,
    p5Pt5 4 5 6 4 1,
    p5Pt5 4 6 0 2 5,
    p5Pt5 4 6 1 2 0,
    p5Pt5 4 6 2 1 2,
    p5Pt5 4 6 3 0 4,
    p5Pt5 4 6 4 0 6,
    p5Pt5 4 6 5 6 1,
    p5Pt5 4 6 6 3 3,
    p5Pt5 5 0 0 0 3,
    p5Pt5 5 0 1 6 5,
    p5Pt5 5 0 2 6 0,
    p5Pt5 5 0 3 5 2,
    p5Pt5 5 0 4 4 4,
    p5Pt5 5 0 5 3 1,
    p5Pt5 5 0 6 1 1,
    p5Pt5 5 1 0 1 5,
    p5Pt5 5 1 1 1 0,
    p5Pt5 5 1 2 0 2,
    p5Pt5 5 1 3 6 4,
    p5Pt5 5 1 4 5 6,
    p5Pt5 5 1 5 5 1,
    p5Pt5 5 1 6 2 3,
    p5Pt5 5 2 0 3 0,
    p5Pt5 5 2 1 2 2,
    p5Pt5 5 2 2 1 4,
    p5Pt5 5 2 4 0 0,
    p5Pt5 5 2 5 6 3,
    p5Pt5 5 2 6 3 5,
    p5Pt5 5 2 6 4 3,
    p5Pt5 5 3 0 5 0,
    p5Pt5 5 3 1 4 2,
    p5Pt5 5 3 3 2 0,
    p5Pt5 5 3 4 1 2,
    p5Pt5 5 3 6 5 5,
    p5Pt5 5 4 0 3 6,
    p5Pt5 5 4 1 2 1,
    p5Pt5 5 4 2 1 3,
    p5Pt5 5 4 3 0 5,
    p5Pt5 5 4 4 0 0,
    p5Pt5 5 4 5 6 2,
    p5Pt5 5 4 6 3 4,
    p5Pt5 5 5 0 5 6,
    p5Pt5 5 5 1 3 3,
    p5Pt5 5 5 1 4 1,
    p5Pt5 5 5 2 2 5,
    p5Pt5 5 5 3 2 0,
    p5Pt5 5 5 4 1 2,
    p5Pt5 5 5 5 0 4,
    p5Pt5 5 5 6 5 4,
    p5Pt5 5 6 0 6 1,
    p5Pt5 5 6 1 5 3,
    p5Pt5 5 6 2 4 5,
    p5Pt5 5 6 3 3 2,
    p5Pt5 5 6 3 4 0,
    p5Pt5 5 6 4 2 4,
    p5Pt5 5 6 5 2 6,
    p5Pt5 5 6 6 0 6,
    p5Pt5 6 0 0 3 0,
    p5Pt5 6 0 1 2 2,
    p5Pt5 6 0 2 1 4,
    p5Pt5 6 0 3 1 6,
    p5Pt5 6 0 4 0 1,
    p5Pt5 6 0 5 6 3,
    p5Pt5 6 0 6 4 3,
    p5Pt5 6 1 0 5 0,
    p5Pt5 6 1 1 3 4,
    p5Pt5 6 1 1 4 2,
    p5Pt5 6 1 2 3 6,
    p5Pt5 6 1 3 2 1,
    p5Pt5 6 1 4 1 3,
    p5Pt5 6 1 5 0 5,
    p5Pt5 6 2 0 6 2,
    p5Pt5 6 2 1 5 4,
    p5Pt5 6 2 2 5 6,
    p5Pt5 6 2 3 3 3,
    p5Pt5 6 2 3 4 1,
    p5Pt5 6 2 4 2 5,
    p5Pt5 6 2 5 2 0,
    p5Pt5 6 2 6 0 0,
    p5Pt5 6 3 0 0 4,
    p5Pt5 6 3 1 0 6,
    p5Pt5 6 3 2 6 1,
    p5Pt5 6 3 3 5 3,
    p5Pt5 6 3 4 4 5,
    p5Pt5 6 3 5 4 0,
    p5Pt5 6 3 6 1 2,
    p5Pt5 6 4 1 5 4,
    p5Pt5 6 4 3 3 2,
    p5Pt5 6 4 4 2 4,
    p5Pt5 6 4 5 2 6,
    p5Pt5 6 5 0 0 3,
    p5Pt5 6 5 1 0 5,
    p5Pt5 6 5 2 6 0,
    p5Pt5 6 5 3 5 2,
    p5Pt5 6 5 4 4 4,
    p5Pt5 6 5 5 4 6,
    p5Pt5 6 5 6 1 1,
    p5Pt5 6 6 0 2 5,
    p5Pt5 6 6 1 1 0,
    p5Pt5 6 6 2 0 2,
    p5Pt5 6 6 3 6 4,
    p5Pt5 6 6 4 6 6,
    p5Pt5 6 6 5 5 1,
    p5Pt5 6 6 6 2 3
  ]
def p5F2 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 0 4,
    p5Pt5 0 0 0 6 6,
    p5Pt5 0 0 2 1 3,
    p5Pt5 0 0 3 4 2,
    p5Pt5 0 0 4 2 2,
    p5Pt5 0 0 5 5 0,
    p5Pt5 0 0 6 3 0,
    p5Pt5 0 1 0 1 2,
    p5Pt5 0 1 1 4 1,
    p5Pt5 0 1 2 2 1,
    p5Pt5 0 1 3 5 0,
    p5Pt5 0 1 3 6 5,
    p5Pt5 0 1 4 3 0,
    p5Pt5 0 1 5 0 4,
    p5Pt5 0 2 0 2 0,
    p5Pt5 0 2 0 3 5,
    p5Pt5 0 2 1 5 6,
    p5Pt5 0 2 1 6 4,
    p5Pt5 0 2 2 3 6,
    p5Pt5 0 2 2 4 4,
    p5Pt5 0 2 3 0 3,
    p5Pt5 0 2 5 1 2,
    p5Pt5 0 2 6 4 0,
    p5Pt5 0 2 6 5 5,
    p5Pt5 0 3 0 4 3,
    p5Pt5 0 3 1 0 2,
    p5Pt5 0 3 3 1 1,
    p5Pt5 0 3 4 4 0,
    p5Pt5 0 3 4 5 5,
    p5Pt5 0 3 5 2 0,
    p5Pt5 0 3 5 3 5,
    p5Pt5 0 3 6 6 3,
    p5Pt5 0 4 1 0 0,
    p5Pt5 0 4 1 1 5,
    p5Pt5 0 4 2 4 4,
    p5Pt5 0 4 3 2 4,
    p5Pt5 0 4 3 2 6,
    p5Pt5 0 4 4 5 3,
    p5Pt5 0 4 6 6 1,
    p5Pt5 0 5 0 4 3,
    p5Pt5 0 5 1 2 3,
    p5Pt5 0 5 2 5 2,
    p5Pt5 0 5 3 3 2,
    p5Pt5 0 5 4 6 1,
    p5Pt5 0 5 6 0 6,
    p5Pt5 0 5 6 1 4,
    p5Pt5 0 6 0 5 1,
    p5Pt5 0 6 1 3 1,
    p5Pt5 0 6 2 0 5,
    p5Pt5 0 6 2 6 0,
    p5Pt5 0 6 4 0 6,
    p5Pt5 0 6 4 1 4,
    p5Pt5 0 6 5 4 3,
    p5Pt5 0 6 6 2 2,
    p5Pt5 1 0 0 1 0,
    p5Pt5 1 0 0 2 5,
    p5Pt5 1 0 1 4 6,
    p5Pt5 1 0 1 5 4,
    p5Pt5 1 0 2 2 6,
    p5Pt5 1 0 2 3 4,
    p5Pt5 1 0 3 6 3,
    p5Pt5 1 0 5 0 2,
    p5Pt5 1 0 6 4 5,
    p5Pt5 1 1 0 3 3,
    p5Pt5 1 1 1 6 2,
    p5Pt5 1 1 3 0 1,
    p5Pt5 1 1 4 4 5,
    p5Pt5 1 1 5 1 0,
    p5Pt5 1 1 5 2 5,
    p5Pt5 1 1 6 5 3,
    p5Pt5 1 2 1 0 0,
    p5Pt5 1 2 1 1 5,
    p5Pt5 1 2 3 1 6,
    p5Pt5 1 2 3 2 4,
    p5Pt5 1 2 4 5 3,
    p5Pt5 1 2 5 3 3,
    p5Pt5 1 2 6 6 1,
    p5Pt5 1 3 1 2 3,
    p5Pt5 1 3 2 5 2,
    p5Pt5 1 3 3 3 2,
    p5Pt5 1 3 4 6 1,
    p5Pt5 1 3 6 0 6,
    p5Pt5 1 3 6 1 4,
    p5Pt5 1 4 0 4 1,
    p5Pt5 1 4 1 2 1,
    p5Pt5 1 4 2 5 0,
    p5Pt5 1 4 2 6 5,
    p5Pt5 1 4 4 0 4,
    p5Pt5 1 4 4 0 6,
    p5Pt5 1 4 6 1 2,
    p5Pt5 1 5 0 5 6,
    p5Pt5 1 5 0 6 4,
    p5Pt5 1 5 1 3 6,
    p5Pt5 1 5 2 0 3,
    p5Pt5 1 5 4 1 2,
    p5Pt5 1 5 5 4 1,
    p5Pt5 1 5 5 5 6,
    p5Pt5 1 5 6 2 0,
    p5Pt5 1 5 6 3 5,
    p5Pt5 1 6 0 0 2,
    p5Pt5 1 6 2 1 1,
    p5Pt5 1 6 3 4 0,
    p5Pt5 1 6 3 5 5,
    p5Pt5 1 6 4 2 0,
    p5Pt5 1 6 4 3 5,
    p5Pt5 1 6 5 6 4,
    p5Pt5 2 0 0 3 1,
    p5Pt5 2 0 1 0 5,
    p5Pt5 2 0 1 6 0,
    p5Pt5 2 0 3 0 6,
    p5Pt5 2 0 3 1 4,
    p5Pt5 2 0 4 4 3,
    p5Pt5 2 0 5 2 3,
    p5Pt5 2 0 6 5 1,
    p5Pt5 2 1 1 1 3,
    p5Pt5 2 1 2 4 2,
    p5Pt5 2 1 3 2 2,
    p5Pt5 2 1 4 5 1,
    p5Pt5 2 1 5 3 1,
    p5Pt5 2 1 6 0 4,
    p5Pt5 2 1 6 6 6,
    p5Pt5 2 2 0 4 1,
    p5Pt5 2 2 1 2 1,
    p5Pt5 2 2 2 5 0,
    p5Pt5 2 2 2 6 5,
    p5Pt5 2 2 3 3 0,
    p5Pt5 2 2 4 0 4,
    p5Pt5 2 2 4 6 6,
    p5Pt5 2 2 6 1 2,
    p5Pt5 2 3 0 5 6,
    p5Pt5 2 3 0 6 4,
    p5Pt5 2 3 2 0 3,
    p5Pt5 2 3 4 1 2,
    p5Pt5 2 3 5 4 1,
    p5Pt5 2 3 6 2 0,
    p5Pt5 2 4 0 6 2,
    p5Pt5 2 4 2 0 1,
    p5Pt5 2 4 3 4 5,
    p5Pt5 2 4 4 2 0,
    p5Pt5 2 4 4 2 5,
    p5Pt5 2 4 5 5 4,
    p5Pt5 2 4 6 3 3,
    p5Pt5 2 5 0 0 0,
    p5Pt5 2 5 0 1 5,
    p5Pt5 2 5 2 1 6,
    p5Pt5 2 5 2 2 4,
    p5Pt5 2 5 3 5 3,
    p5Pt5 2 5 4 3 3,
    p5Pt5 2 5 5 6 2,
    p5Pt5 2 6 0 2 3,
    p5Pt5 2 6 1 5 2,
    p5Pt5 2 6 2 3 2,
    p5Pt5 2 6 3 6 1,
    p5Pt5 2 6 5 0 0,
    p5Pt5 2 6 5 1 5,
    p5Pt5 2 6 6 4 3,
    p5Pt5 3 0 1 1 1,
    p5Pt5 3 0 2 4 0,
    p5Pt5 3 0 2 5 5,
    p5Pt5 3 0 3 2 0,
    p5Pt5 3 0 3 3 5,
    p5Pt5 3 0 4 5 6,
    p5Pt5 3 0 4 6 4,
    p5Pt5 3 0 5 3 6,
    p5Pt5 3 0 6 0 2,
    p5Pt5 3 1 0 4 6,
    p5Pt5 3 1 0 5 4,
    p5Pt5 3 1 1 2 6,
    p5Pt5 3 1 1 3 4,
    p5Pt5 3 1 2 6 3,
    p5Pt5 3 1 4 0 2,
    p5Pt5 3 1 6 1 0,
    p5Pt5 3 2 0 6 2,
    p5Pt5 3 2 2 0 1,
    p5Pt5 3 2 3 4 5,
    p5Pt5 3 2 4 1 0,
    p5Pt5 3 2 4 2 5,
    p5Pt5 3 2 5 5 4,
    p5Pt5 3 2 6 2 5,
    p5Pt5 3 2 6 3 3,
    p5Pt5 3 3 2 1 6,
    p5Pt5 3 3 2 2 4,
    p5Pt5 3 3 3 5 3,
    p5Pt5 3 3 4 3 3,
    p5Pt5 3 3 5 6 2,
    p5Pt5 3 4 0 1 3,
    p5Pt5 3 4 1 4 2,
    p5Pt5 3 4 2 2 2,
    p5Pt5 3 4 3 5 1,
    p5Pt5 3 4 5 6 0,
    p5Pt5 3 5 0 2 1,
    p5Pt5 3 5 1 5 0,
    p5Pt5 3 5 1 6 5,
    p5Pt5 3 5 2 3 0,
    p5Pt5 3 5 3 0 4,
    p5Pt5 3 5 3 6 6,
    p5Pt5 3 5 5 1 3,
    p5Pt5 3 5 6 4 1,
    p5Pt5 3 6 0 3 6,
    p5Pt5 3 6 1 0 3,
    p5Pt5 3 6 3 1 2,
    p5Pt5 3 6 4 4 1,
    p5Pt5 3 6 5 2 1,
    p5Pt5 3 6 6 5 6,
    p5Pt5 3 6 6 6 4,
    p5Pt5 4 0 0 5 2,
    p5Pt5 4 0 1 3 2,
    p5Pt5 4 0 2 6 1,
    p5Pt5 4 0 4 0 0,
    p5Pt5 4 0 4 1 5,
    p5Pt5 4 0 5 4 4,
    p5Pt5 4 0 6 1 5,
    p5Pt5 4 0 6 2 3,
    p5Pt5 4 1 0 6 0,
    p5Pt5 4 1 2 0 6,
    p5Pt5 4 1 2 1 4,
    p5Pt5 4 1 3 4 3,
    p5Pt5 4 1 4 2 3,
    p5Pt5 4 1 5 5 2,
    p5Pt5 4 1 6 3 1,
    p5Pt5 4 2 0 0 5,
    p5Pt5 4 2 0 1 3,
    p5Pt5 4 2 1 4 2,
    p5Pt5 4 2 2 2 2,
    p5Pt5 4 2 3 5 1,
    p5Pt5 4 2 4 3 1,
    p5Pt5 4 2 5 0 5,
    p5Pt5 4 2 5 6 0,
    p5Pt5 4 3 0 2 1,
    p5Pt5 4 3 1 5 0,
    p5Pt5 4 3 1 5 5,
    p5Pt5 4 3 2 3 0,
    p5Pt5 4 3 3 0 4,
    p5Pt5 4 3 3 6 6,
    p5Pt5 4 3 5 1 3,
    p5Pt5 4 3 6 4 1,
    p5Pt5 4 4 1 6 3,
    p5Pt5 4 4 3 0 2,
    p5Pt5 4 4 4 3 1,
    p5Pt5 4 4 5 1 1,
    p5Pt5 4 4 6 5 4,
    p5Pt5 4 5 1 0 1,
    p5Pt5 4 5 2 4 5,
    p5Pt5 4 5 3 1 0,
    p5Pt5 4 5 3 2 5,
    p5Pt5 4 5 4 4 6,
    p5Pt5 4 5 4 5 4,
    p5Pt5 4 5 5 3 4,
    p5Pt5 4 5 6 6 2,
    p5Pt5 4 6 0 4 4,
    p5Pt5 4 6 1 1 6,
    p5Pt5 4 6 1 2 4,
    p5Pt5 4 6 2 5 3,
    p5Pt5 4 6 3 3 3,
    p5Pt5 4 6 4 6 2,
    p5Pt5 4 6 6 0 0,
    p5Pt5 5 0 0 0 3,
    p5Pt5 5 0 2 1 2,
    p5Pt5 5 0 3 4 1,
    p5Pt5 5 0 4 2 1,
    p5Pt5 5 0 5 5 0,
    p5Pt5 5 0 5 6 5,
    p5Pt5 5 1 0 1 1,
    p5Pt5 5 1 1 4 0,
    p5Pt5 5 1 1 5 5,
    p5Pt5 5 1 2 2 0,
    p5Pt5 5 1 2 3 5,
    p5Pt5 5 1 3 5 6,
    p5Pt5 5 1 3 6 4,
    p5Pt5 5 1 4 3 6,
    p5Pt5 5 1 5 0 3,
    p5Pt5 5 2 0 2 6,
    p5Pt5 5 2 1 6 3,
    p5Pt5 5 2 3 0 2,
    p5Pt5 5 2 5 1 1,
    p5Pt5 5 2 6 4 6,
    p5Pt5 5 2 6 5 4,
    p5Pt5 5 3 1 0 1,
    p5Pt5 5 3 3 1 0,
    p5Pt5 5 3 3 2 5,
    p5Pt5 5 3 4 4 6,
    p5Pt5 5 3 4 5 4,
    p5Pt5 5 3 5 3 4,
    p5Pt5 5 3 6 6 2,
    p5Pt5 5 4 1 0 6,
    p5Pt5 5 4 1 1 4,
    p5Pt5 5 4 3 2 3,
    p5Pt5 5 4 4 5 2,
    p5Pt5 5 4 6 6 0,
    p5Pt5 5 5 0 2 2,
    p5Pt5 5 5 0 4 2,
    p5Pt5 5 5 2 3 1,
    p5Pt5 5 5 2 5 1,
    p5Pt5 5 5 4 0 5,
    p5Pt5 5 5 4 6 0,
    p5Pt5 5 5 6 1 4,
    p5Pt5 5 6 0 3 0,
    p5Pt5 5 6 0 5 0,
    p5Pt5 5 6 0 6 5,
    p5Pt5 5 6 2 0 4,
    p5Pt5 5 6 2 6 6,
    p5Pt5 5 6 4 1 3,
    p5Pt5 5 6 5 4 2,
    p5Pt5 6 0 0 5 3,
    p5Pt5 6 0 1 3 3,
    p5Pt5 6 0 2 6 2,
    p5Pt5 6 0 4 0 1,
    p5Pt5 6 0 6 1 6,
    p5Pt5 6 0 6 2 4,
    p5Pt5 6 1 0 6 1,
    p5Pt5 6 1 2 0 0,
    p5Pt5 6 1 2 1 5,
    p5Pt5 6 1 4 1 6,
    p5Pt5 6 1 4 2 4,
    p5Pt5 6 1 4 4 4,
    p5Pt5 6 1 5 5 2,
    p5Pt5 6 1 6 3 2,
    p5Pt5 6 2 0 0 6,
    p5Pt5 6 2 0 1 4,
    p5Pt5 6 2 3 5 2,
    p5Pt5 6 2 4 3 2,
    p5Pt5 6 2 5 6 0,
    p5Pt5 6 3 0 2 2,
    p5Pt5 6 3 1 5 1,
    p5Pt5 6 3 2 3 1,
    p5Pt5 6 3 3 0 5,
    p5Pt5 6 3 3 6 0,
    p5Pt5 6 4 0 2 0,
    p5Pt5 6 4 1 6 4,
    p5Pt5 6 4 3 0 3,
    p5Pt5 6 4 5 1 2,
    p5Pt5 6 4 6 4 0,
    p5Pt5 6 4 6 5 5,
    p5Pt5 6 5 1 0 2,
    p5Pt5 6 5 3 1 1,
    p5Pt5 6 5 4 4 0,
    p5Pt5 6 5 4 5 5,
    p5Pt5 6 5 5 2 0,
    p5Pt5 6 5 5 3 5,
    p5Pt5 6 5 6 6 3,
    p5Pt5 6 6 1 1 0,
    p5Pt5 6 6 1 2 5,
    p5Pt5 6 6 2 4 6,
    p5Pt5 6 6 2 5 4,
    p5Pt5 6 6 3 2 6,
    p5Pt5 6 6 3 3 4,
    p5Pt5 6 6 4 6 3,
    p5Pt5 6 6 6 0 1
  ]
def p5F3 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 0 4,
    p5Pt5 0 0 2 1 3,
    p5Pt5 0 0 3 4 2,
    p5Pt5 0 0 4 2 2,
    p5Pt5 0 0 5 5 0,
    p5Pt5 0 0 6 3 0,
    p5Pt5 0 1 0 1 2,
    p5Pt5 0 1 1 4 1,
    p5Pt5 0 1 2 2 1,
    p5Pt5 0 1 3 5 0,
    p5Pt5 0 1 3 6 5,
    p5Pt5 0 1 4 3 0,
    p5Pt5 0 1 5 0 4,
    p5Pt5 0 2 0 2 0,
    p5Pt5 0 2 0 3 5,
    p5Pt5 0 2 1 5 6,
    p5Pt5 0 2 1 6 4,
    p5Pt5 0 2 2 3 6,
    p5Pt5 0 2 2 4 4,
    p5Pt5 0 2 3 0 3,
    p5Pt5 0 2 5 1 2,
    p5Pt5 0 2 6 4 0,
    p5Pt5 0 3 0 4 3,
    p5Pt5 0 3 1 0 2,
    p5Pt5 0 3 3 1 1,
    p5Pt5 0 3 5 2 0,
    p5Pt5 0 3 6 6 3,
    p5Pt5 0 4 1 0 0,
    p5Pt5 0 4 1 1 5,
    p5Pt5 0 4 2 4 4,
    p5Pt5 0 4 3 2 4,
    p5Pt5 0 4 3 2 6,
    p5Pt5 0 4 4 5 3,
    p5Pt5 0 4 5 3 3,
    p5Pt5 0 4 6 6 1,
    p5Pt5 0 5 0 4 3,
    p5Pt5 0 5 1 2 3,
    p5Pt5 0 5 2 5 2,
    p5Pt5 0 5 3 3 2,
    p5Pt5 0 5 4 6 1,
    p5Pt5 0 5 6 0 6,
    p5Pt5 0 5 6 1 4,
    p5Pt5 0 6 0 5 1,
    p5Pt5 0 6 1 3 1,
    p5Pt5 0 6 2 0 5,
    p5Pt5 0 6 2 6 0,
    p5Pt5 0 6 4 0 6,
    p5Pt5 0 6 4 1 4,
    p5Pt5 0 6 5 4 3,
    p5Pt5 1 0 0 1 0,
    p5Pt5 1 0 0 2 5,
    p5Pt5 1 0 1 4 6,
    p5Pt5 1 0 1 5 4,
    p5Pt5 1 0 2 2 6,
    p5Pt5 1 0 2 3 4,
    p5Pt5 1 0 3 6 3,
    p5Pt5 1 0 5 0 2,
    p5Pt5 1 0 6 4 5,
    p5Pt5 1 1 0 3 3,
    p5Pt5 1 1 1 6 2,
    p5Pt5 1 1 3 0 1,
    p5Pt5 1 1 4 4 5,
    p5Pt5 1 1 5 1 0,
    p5Pt5 1 1 5 2 5,
    p5Pt5 1 1 6 5 3,
    p5Pt5 1 2 1 0 0,
    p5Pt5 1 2 1 1 5,
    p5Pt5 1 2 3 1 6,
    p5Pt5 1 2 3 2 4,
    p5Pt5 1 2 4 5 3,
    p5Pt5 1 2 5 3 3,
    p5Pt5 1 2 6 6 1,
    p5Pt5 1 3 1 2 3,
    p5Pt5 1 3 2 5 2,
    p5Pt5 1 3 3 3 2,
    p5Pt5 1 3 4 6 1,
    p5Pt5 1 3 6 1 4,
    p5Pt5 1 4 0 4 1,
    p5Pt5 1 4 1 2 1,
    p5Pt5 1 4 2 5 0,
    p5Pt5 1 4 2 6 5,
    p5Pt5 1 4 6 1 2,
    p5Pt5 1 5 0 5 6,
    p5Pt5 1 5 0 6 4,
    p5Pt5 1 5 1 3 6,
    p5Pt5 1 5 2 0 3,
    p5Pt5 1 5 4 1 2,
    p5Pt5 1 5 5 4 1,
    p5Pt5 1 5 5 5 6,
    p5Pt5 1 5 6 2 0,
    p5Pt5 1 6 0 0 2,
    p5Pt5 1 6 2 1 1,
    p5Pt5 1 6 3 4 0,
    p5Pt5 1 6 3 5 5,
    p5Pt5 1 6 4 2 0,
    p5Pt5 1 6 4 3 5,
    p5Pt5 1 6 5 6 4,
    p5Pt5 2 0 0 3 1,
    p5Pt5 2 0 1 0 5,
    p5Pt5 2 0 1 6 0,
    p5Pt5 2 0 3 0 6,
    p5Pt5 2 0 3 1 4,
    p5Pt5 2 0 4 4 3,
    p5Pt5 2 0 5 2 3,
    p5Pt5 2 0 6 5 1,
    p5Pt5 2 1 1 1 3,
    p5Pt5 2 1 2 4 2,
    p5Pt5 2 1 3 2 2,
    p5Pt5 2 1 4 5 1,
    p5Pt5 2 1 5 3 1,
    p5Pt5 2 1 6 0 4,
    p5Pt5 2 1 6 6 6,
    p5Pt5 2 2 0 4 1,
    p5Pt5 2 2 1 2 1,
    p5Pt5 2 2 2 5 0,
    p5Pt5 2 2 2 6 5,
    p5Pt5 2 2 4 0 4,
    p5Pt5 2 2 4 6 6,
    p5Pt5 2 2 6 1 2,
    p5Pt5 2 3 0 5 6,
    p5Pt5 2 3 0 6 4,
    p5Pt5 2 3 1 3 6,
    p5Pt5 2 3 1 4 4,
    p5Pt5 2 3 2 0 3,
    p5Pt5 2 3 4 1 2,
    p5Pt5 2 3 5 4 1,
    p5Pt5 2 3 6 2 0,
    p5Pt5 2 4 0 6 2,
    p5Pt5 2 4 2 0 1,
    p5Pt5 2 4 4 2 0,
    p5Pt5 2 4 4 2 5,
    p5Pt5 2 4 5 5 4,
    p5Pt5 2 4 6 3 3,
    p5Pt5 2 5 0 0 0,
    p5Pt5 2 5 0 1 5,
    p5Pt5 2 5 1 4 4,
    p5Pt5 2 5 2 1 6,
    p5Pt5 2 5 2 2 4,
    p5Pt5 2 5 3 5 3,
    p5Pt5 2 5 4 3 3,
    p5Pt5 2 5 5 6 2,
    p5Pt5 2 6 0 2 3,
    p5Pt5 2 6 1 5 2,
    p5Pt5 2 6 2 3 2,
    p5Pt5 2 6 3 6 1,
    p5Pt5 2 6 5 0 0,
    p5Pt5 2 6 5 1 5,
    p5Pt5 2 6 6 4 3,
    p5Pt5 3 0 1 1 1,
    p5Pt5 3 0 2 4 0,
    p5Pt5 3 0 2 5 5,
    p5Pt5 3 0 3 2 0,
    p5Pt5 3 0 3 3 5,
    p5Pt5 3 0 4 5 6,
    p5Pt5 3 0 4 6 4,
    p5Pt5 3 0 5 3 6,
    p5Pt5 3 0 6 0 2,
    p5Pt5 3 1 0 4 6,
    p5Pt5 3 1 0 5 4,
    p5Pt5 3 1 1 2 6,
    p5Pt5 3 1 1 3 4,
    p5Pt5 3 1 2 6 3,
    p5Pt5 3 1 4 0 2,
    p5Pt5 3 1 6 1 0,
    p5Pt5 3 2 0 6 2,
    p5Pt5 3 2 2 0 1,
    p5Pt5 3 2 3 4 5,
    p5Pt5 3 2 4 1 0,
    p5Pt5 3 2 4 2 5,
    p5Pt5 3 2 5 4 6,
    p5Pt5 3 2 5 5 4,
    p5Pt5 3 2 6 2 5,
    p5Pt5 3 2 6 3 3,
    p5Pt5 3 3 0 0 0,
    p5Pt5 3 3 2 1 6,
    p5Pt5 3 3 2 2 4,
    p5Pt5 3 3 3 5 3,
    p5Pt5 3 3 4 3 3,
    p5Pt5 3 3 5 6 2,
    p5Pt5 3 4 0 1 3,
    p5Pt5 3 4 1 4 2,
    p5Pt5 3 4 2 2 2,
    p5Pt5 3 4 3 5 1,
    p5Pt5 3 4 5 0 5,
    p5Pt5 3 4 5 6 0,
    p5Pt5 3 5 0 2 1,
    p5Pt5 3 5 1 5 0,
    p5Pt5 3 5 1 6 5,
    p5Pt5 3 5 2 3 0,
    p5Pt5 3 5 3 0 4,
    p5Pt5 3 5 3 6 6,
    p5Pt5 3 5 5 1 3,
    p5Pt5 3 5 6 4 1,
    p5Pt5 3 6 0 3 6,
    p5Pt5 3 6 1 0 3,
    p5Pt5 3 6 3 1 2,
    p5Pt5 3 6 4 4 1,
    p5Pt5 3 6 5 2 1,
    p5Pt5 3 6 6 5 6,
    p5Pt5 3 6 6 6 4,
    p5Pt5 4 0 0 5 2,
    p5Pt5 4 0 1 3 2,
    p5Pt5 4 0 2 6 1,
    p5Pt5 4 0 4 0 0,
    p5Pt5 4 0 4 1 5,
    p5Pt5 4 0 5 4 4,
    p5Pt5 4 0 6 1 5,
    p5Pt5 4 0 6 2 3,
    p5Pt5 4 1 0 6 0,
    p5Pt5 4 1 2 0 6,
    p5Pt5 4 1 2 1 4,
    p5Pt5 4 1 3 4 3,
    p5Pt5 4 1 4 2 3,
    p5Pt5 4 1 5 5 2,
    p5Pt5 4 1 6 3 1,
    p5Pt5 4 2 0 0 5,
    p5Pt5 4 2 0 1 3,
    p5Pt5 4 2 1 4 2,
    p5Pt5 4 2 2 2 2,
    p5Pt5 4 2 3 5 1,
    p5Pt5 4 2 4 3 1,
    p5Pt5 4 2 5 0 5,
    p5Pt5 4 2 5 6 0,
    p5Pt5 4 3 0 2 1,
    p5Pt5 4 3 1 5 0,
    p5Pt5 4 3 1 5 5,
    p5Pt5 4 3 2 3 0,
    p5Pt5 4 3 3 0 4,
    p5Pt5 4 3 3 6 6,
    p5Pt5 4 3 5 1 3,
    p5Pt5 4 3 6 4 1,
    p5Pt5 4 4 0 2 6,
    p5Pt5 4 4 0 3 4,
    p5Pt5 4 4 1 6 3,
    p5Pt5 4 4 3 0 2,
    p5Pt5 4 4 4 3 1,
    p5Pt5 4 4 5 1 1,
    p5Pt5 4 4 6 4 6,
    p5Pt5 4 4 6 5 4,
    p5Pt5 4 5 1 0 1,
    p5Pt5 4 5 2 4 5,
    p5Pt5 4 5 3 1 0,
    p5Pt5 4 5 3 2 5,
    p5Pt5 4 5 4 4 6,
    p5Pt5 4 5 4 5 4,
    p5Pt5 4 5 5 2 6,
    p5Pt5 4 5 5 3 4,
    p5Pt5 4 5 6 6 2,
    p5Pt5 4 6 0 4 4,
    p5Pt5 4 6 1 1 6,
    p5Pt5 4 6 1 2 4,
    p5Pt5 4 6 2 5 3,
    p5Pt5 4 6 3 3 3,
    p5Pt5 4 6 4 6 2,
    p5Pt5 4 6 6 0 0,
    p5Pt5 5 0 0 0 3,
    p5Pt5 5 0 2 1 2,
    p5Pt5 5 0 3 4 1,
    p5Pt5 5 0 4 2 1,
    p5Pt5 5 0 5 5 0,
    p5Pt5 5 1 0 1 1,
    p5Pt5 5 1 1 4 0,
    p5Pt5 5 1 1 5 5,
    p5Pt5 5 1 2 2 0,
    p5Pt5 5 1 2 3 5,
    p5Pt5 5 1 3 5 6,
    p5Pt5 5 1 3 6 4,
    p5Pt5 5 1 4 3 6,
    p5Pt5 5 1 5 0 3,
    p5Pt5 5 2 0 2 6,
    p5Pt5 5 2 0 3 4,
    p5Pt5 5 2 1 6 3,
    p5Pt5 5 2 3 0 2,
    p5Pt5 5 2 5 1 1,
    p5Pt5 5 3 1 0 1,
    p5Pt5 5 3 3 1 0,
    p5Pt5 5 3 4 5 4,
    p5Pt5 5 3 5 2 6,
    p5Pt5 5 3 5 3 4,
    p5Pt5 5 3 6 6 2,
    p5Pt5 5 4 1 0 6,
    p5Pt5 5 4 1 1 4,
    p5Pt5 5 4 2 4 3,
    p5Pt5 5 4 3 2 3,
    p5Pt5 5 4 4 5 2,
    p5Pt5 5 5 0 2 2,
    p5Pt5 5 5 0 4 2,
    p5Pt5 5 5 4 0 5,
    p5Pt5 5 5 4 6 0,
    p5Pt5 5 5 6 1 4,
    p5Pt5 5 6 0 3 0,
    p5Pt5 5 6 0 5 0,
    p5Pt5 5 6 0 6 5,
    p5Pt5 5 6 2 0 4,
    p5Pt5 5 6 2 6 6,
    p5Pt5 5 6 4 1 3,
    p5Pt5 6 0 0 5 3,
    p5Pt5 6 0 1 3 3,
    p5Pt5 6 0 2 6 2,
    p5Pt5 6 0 4 0 1,
    p5Pt5 6 0 6 1 6,
    p5Pt5 6 0 6 2 4,
    p5Pt5 6 1 0 6 1,
    p5Pt5 6 1 2 0 0,
    p5Pt5 6 1 2 1 5,
    p5Pt5 6 1 4 1 6,
    p5Pt5 6 1 4 2 4,
    p5Pt5 6 1 4 4 4,
    p5Pt5 6 1 5 5 2,
    p5Pt5 6 1 6 3 2,
    p5Pt5 6 2 0 0 6,
    p5Pt5 6 2 0 1 4,
    p5Pt5 6 2 2 2 3,
    p5Pt5 6 2 3 5 2,
    p5Pt5 6 2 4 3 2,
    p5Pt5 6 2 5 6 0,
    p5Pt5 6 3 0 2 2,
    p5Pt5 6 3 1 5 1,
    p5Pt5 6 3 3 0 5,
    p5Pt5 6 3 3 6 0,
    p5Pt5 6 3 5 1 4,
    p5Pt5 6 4 0 2 0,
    p5Pt5 6 4 0 3 5,
    p5Pt5 6 4 1 5 6,
    p5Pt5 6 4 1 6 4,
    p5Pt5 6 4 3 0 3,
    p5Pt5 6 4 5 1 2,
    p5Pt5 6 5 1 0 2,
    p5Pt5 6 5 3 1 1,
    p5Pt5 6 5 4 5 5,
    p5Pt5 6 5 5 3 5,
    p5Pt5 6 5 6 6 3,
    p5Pt5 6 6 0 4 5,
    p5Pt5 6 6 1 1 0,
    p5Pt5 6 6 1 2 5,
    p5Pt5 6 6 2 4 6,
    p5Pt5 6 6 2 5 4,
    p5Pt5 6 6 3 2 6,
    p5Pt5 6 6 3 3 4,
    p5Pt5 6 6 4 6 3,
    p5Pt5 6 6 6 0 1
  ]
def p5F4 : List (Z7Point 5) :=
  [
    p5Pt5 0 0 0 6 6,
    p5Pt5 0 2 6 5 5,
    p5Pt5 0 3 4 4 0,
    p5Pt5 0 3 4 5 5,
    p5Pt5 0 3 5 3 5,
    p5Pt5 0 6 6 2 2,
    p5Pt5 1 3 6 0 6,
    p5Pt5 1 4 4 0 4,
    p5Pt5 1 4 4 0 6,
    p5Pt5 1 5 6 3 5,
    p5Pt5 2 2 3 3 0,
    p5Pt5 2 4 3 4 5,
    p5Pt5 5 0 5 6 5,
    p5Pt5 5 2 6 4 6,
    p5Pt5 5 2 6 5 4,
    p5Pt5 5 3 3 2 5,
    p5Pt5 5 3 4 4 6,
    p5Pt5 5 4 6 6 0,
    p5Pt5 5 5 2 3 1,
    p5Pt5 5 5 2 5 1,
    p5Pt5 5 6 5 4 2,
    p5Pt5 6 3 2 3 1,
    p5Pt5 6 4 6 4 0,
    p5Pt5 6 4 6 5 5,
    p5Pt5 6 5 4 4 0,
    p5Pt5 6 5 5 2 0
  ]
def p5F5 : List (Z7Point 5) :=
  [
    p5Pt5 0 4 5 3 3,
    p5Pt5 2 3 1 3 6,
    p5Pt5 2 3 1 4 4,
    p5Pt5 2 5 1 4 4,
    p5Pt5 3 2 5 4 6,
    p5Pt5 3 3 0 0 0,
    p5Pt5 3 4 5 0 5,
    p5Pt5 4 4 0 2 6,
    p5Pt5 4 4 0 3 4,
    p5Pt5 4 4 6 4 6,
    p5Pt5 4 5 5 2 6,
    p5Pt5 5 2 0 3 4,
    p5Pt5 5 3 5 2 6,
    p5Pt5 5 4 2 4 3,
    p5Pt5 6 2 2 2 3,
    p5Pt5 6 3 5 1 4,
    p5Pt5 6 4 0 3 5,
    p5Pt5 6 4 1 5 6,
    p5Pt5 6 6 0 4 5
  ]
def p5F6 : List (Z7Point 5) :=
  [
    p5Pt5 0 3 5 6 5,
    p5Pt5 1 3 4 4 6,
    p5Pt5 3 4 0 3 5,
    p5Pt5 4 4 6 1 6,
    p5Pt5 5 3 1 3 4,
    p5Pt5 6 0 6 4 5,
    p5Pt5 6 4 3 4 0,
    p5Pt5 6 4 5 3 2
  ]
def p5F7 : List (Z7Point 5) :=
  [
    p5Pt5 2 3 5 4 6,
    p5Pt5 3 4 0 3 5,
    p5Pt5 4 4 6 1 6,
    p5Pt5 5 3 1 3 4,
    p5Pt5 6 0 6 4 5,
    p5Pt5 6 3 5 0 5,
    p5Pt5 6 4 2 4 6,
    p5Pt5 6 4 5 3 2
  ]
def p5F8 : List (Z7Point 5) :=
  [
    p5Pt5 0 3 5 6 5,
    p5Pt5 1 3 4 4 6,
    p5Pt5 2 4 6 3 5,
    p5Pt5 5 3 2 3 5,
    p5Pt5 5 4 6 0 6,
    p5Pt5 6 1 6 5 5,
    p5Pt5 6 4 3 4 0,
    p5Pt5 6 5 5 3 1
  ]

/-! ## The 18 factor sets are Z7^5 packings (kernel check) -/
theorem p5R0_length : p5R0.length = 32 := rfl

theorem p5R0_check : p5FastCheck p5R0 = true := by decide

theorem p5R0_packing : p5Z7Packing 5 p5R0 :=
  p5FastCheck_sound p5R0 p5R0_check

theorem p5R1_length : p5R1.length = 327 := rfl

theorem p5R1_check : p5FastCheck p5R1 = true := by decide

theorem p5R1_packing : p5Z7Packing 5 p5R1 :=
  p5FastCheck_sound p5R1 p5R1_check

theorem p5R2_length : p5R2.length = 3 := rfl

theorem p5R2_check : p5FastCheck p5R2 = true := by decide

theorem p5R2_packing : p5Z7Packing 5 p5R2 :=
  p5FastCheck_sound p5R2 p5R2_check

theorem p5R3_length : p5R3.length = 5 := rfl

theorem p5R3_check : p5FastCheck p5R3 = true := by decide

theorem p5R3_packing : p5Z7Packing 5 p5R3 :=
  p5FastCheck_sound p5R3 p5R3_check

theorem p5R4_length : p5R4.length = 5 := rfl

theorem p5R4_check : p5FastCheck p5R4 = true := by decide

theorem p5R4_packing : p5Z7Packing 5 p5R4 :=
  p5FastCheck_sound p5R4 p5R4_check

theorem p5R5_length : p5R5.length = 3 := rfl

theorem p5R5_check : p5FastCheck p5R5 = true := by decide

theorem p5R5_packing : p5Z7Packing 5 p5R5 :=
  p5FastCheck_sound p5R5 p5R5_check

theorem p5R6_length : p5R6.length = 290 := rfl

theorem p5R6_check : p5FastCheck p5R6 = true := by decide

theorem p5R6_packing : p5Z7Packing 5 p5R6 :=
  p5FastCheck_sound p5R6 p5R6_check

theorem p5R7_length : p5R7.length = 26 := rfl

theorem p5R7_check : p5FastCheck p5R7 = true := by decide

theorem p5R7_packing : p5Z7Packing 5 p5R7 :=
  p5FastCheck_sound p5R7 p5R7_check

theorem p5R8_length : p5R8.length = 19 := rfl

theorem p5R8_check : p5FastCheck p5R8 = true := by decide

theorem p5R8_packing : p5Z7Packing 5 p5R8 :=
  p5FastCheck_sound p5R8 p5R8_check

theorem p5F0_length : p5F0.length = 367 := rfl

theorem p5F0_check : p5FastCheck p5F0 = true := by decide

theorem p5F0_packing : p5Z7Packing 5 p5F0 :=
  p5FastCheck_sound p5F0 p5F0_check

theorem p5F1_length : p5F1.length = 359 := rfl

theorem p5F1_check : p5FastCheck p5F1 = true := by decide

theorem p5F1_packing : p5Z7Packing 5 p5F1 :=
  p5FastCheck_sound p5F1 p5F1_check

theorem p5F2_length : p5F2.length = 348 := rfl

theorem p5F2_check : p5FastCheck p5F2 = true := by decide

theorem p5F2_packing : p5Z7Packing 5 p5F2 :=
  p5FastCheck_sound p5F2 p5F2_check

theorem p5F3_length : p5F3.length = 341 := rfl

theorem p5F3_check : p5FastCheck p5F3 = true := by decide

theorem p5F3_packing : p5Z7Packing 5 p5F3 :=
  p5FastCheck_sound p5F3 p5F3_check

theorem p5F4_length : p5F4.length = 26 := rfl

theorem p5F4_check : p5FastCheck p5F4 = true := by decide

theorem p5F4_packing : p5Z7Packing 5 p5F4 :=
  p5FastCheck_sound p5F4 p5F4_check

theorem p5F5_length : p5F5.length = 19 := rfl

theorem p5F5_check : p5FastCheck p5F5 = true := by decide

theorem p5F5_packing : p5Z7Packing 5 p5F5 :=
  p5FastCheck_sound p5F5 p5F5_check

theorem p5F6_length : p5F6.length = 8 := rfl

theorem p5F6_check : p5FastCheck p5F6 = true := by decide

theorem p5F6_packing : p5Z7Packing 5 p5F6 :=
  p5FastCheck_sound p5F6 p5F6_check

theorem p5F7_length : p5F7.length = 8 := rfl

theorem p5F7_check : p5FastCheck p5F7 = true := by decide

theorem p5F7_packing : p5Z7Packing 5 p5F7 :=
  p5FastCheck_sound p5F7 p5F7_check

theorem p5F8_length : p5F8.length = 8 := rfl

theorem p5F8_check : p5FastCheck p5F8 = true := by decide

theorem p5F8_packing : p5Z7Packing 5 p5F8 :=
  p5FastCheck_sound p5F8 p5F8_check


/-! ## The 36 cross-free pairs of the 9 rectangles -/
/-- For every pair of distinct row classes `i < j`, one of the two
factor sets is cross-free: either `R_i` is cross-free with `R_j` (first
coordinate separates the rectangles) or `F_i` is cross-free with `F_j`
(second coordinate separates).  The `_check` theorems below are the bitset
verifications; the `_free` theorems are in canonical `i < j` order. -/
theorem p5CrossR01_check : p5CrossFast p5R0 p5R1 = true := by decide

theorem p5CrossR01_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R1, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R0 p5R1 p5CrossR01_check

theorem p5CrossR20_check : p5CrossFast p5R2 p5R0 = true := by decide

theorem p5CrossR02_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R2, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R0 p5R2 p5CrossR20_check

theorem p5CrossR30_check : p5CrossFast p5R3 p5R0 = true := by decide

theorem p5CrossR03_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R3, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R0 p5R3 p5CrossR30_check

theorem p5CrossR40_check : p5CrossFast p5R4 p5R0 = true := by decide

theorem p5CrossR04_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R4, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R0 p5R4 p5CrossR40_check

theorem p5CrossR50_check : p5CrossFast p5R5 p5R0 = true := by decide

theorem p5CrossR05_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R5, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R0 p5R5 p5CrossR50_check

theorem p5CrossR06_check : p5CrossFast p5R0 p5R6 = true := by decide

theorem p5CrossR06_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R6, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R0 p5R6 p5CrossR06_check

theorem p5CrossR70_check : p5CrossFast p5R7 p5R0 = true := by decide

theorem p5CrossR07_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R7, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R0 p5R7 p5CrossR70_check

theorem p5CrossR80_check : p5CrossFast p5R8 p5R0 = true := by decide

theorem p5CrossR08_free :
    ∀ x ∈ p5R0, ∀ y ∈ p5R8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R0 p5R8 p5CrossR80_check

theorem p5CrossR21_check : p5CrossFast p5R2 p5R1 = true := by decide

theorem p5CrossR12_free :
    ∀ x ∈ p5R1, ∀ y ∈ p5R2, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R1 p5R2 p5CrossR21_check

theorem p5CrossR31_check : p5CrossFast p5R3 p5R1 = true := by decide

theorem p5CrossR13_free :
    ∀ x ∈ p5R1, ∀ y ∈ p5R3, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R1 p5R3 p5CrossR31_check

theorem p5CrossR41_check : p5CrossFast p5R4 p5R1 = true := by decide

theorem p5CrossR14_free :
    ∀ x ∈ p5R1, ∀ y ∈ p5R4, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R1 p5R4 p5CrossR41_check

theorem p5CrossR51_check : p5CrossFast p5R5 p5R1 = true := by decide

theorem p5CrossR15_free :
    ∀ x ∈ p5R1, ∀ y ∈ p5R5, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R1 p5R5 p5CrossR51_check

theorem p5CrossF61_check : p5CrossFast p5F6 p5F1 = true := by decide

theorem p5CrossF16_free :
    ∀ x ∈ p5F1, ∀ y ∈ p5F6, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F1 p5F6 p5CrossF61_check

theorem p5CrossF71_check : p5CrossFast p5F7 p5F1 = true := by decide

theorem p5CrossF17_free :
    ∀ x ∈ p5F1, ∀ y ∈ p5F7, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F1 p5F7 p5CrossF71_check

theorem p5CrossF81_check : p5CrossFast p5F8 p5F1 = true := by decide

theorem p5CrossF18_free :
    ∀ x ∈ p5F1, ∀ y ∈ p5F8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F1 p5F8 p5CrossF81_check

theorem p5CrossR23_check : p5CrossFast p5R2 p5R3 = true := by decide

theorem p5CrossR23_free :
    ∀ x ∈ p5R2, ∀ y ∈ p5R3, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R2 p5R3 p5CrossR23_check

theorem p5CrossR24_check : p5CrossFast p5R2 p5R4 = true := by decide

theorem p5CrossR24_free :
    ∀ x ∈ p5R2, ∀ y ∈ p5R4, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R2 p5R4 p5CrossR24_check

theorem p5CrossF52_check : p5CrossFast p5F5 p5F2 = true := by decide

theorem p5CrossF25_free :
    ∀ x ∈ p5F2, ∀ y ∈ p5F5, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F2 p5F5 p5CrossF52_check

theorem p5CrossR26_check : p5CrossFast p5R2 p5R6 = true := by decide

theorem p5CrossR26_free :
    ∀ x ∈ p5R2, ∀ y ∈ p5R6, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R2 p5R6 p5CrossR26_check

theorem p5CrossF72_check : p5CrossFast p5F7 p5F2 = true := by decide

theorem p5CrossF27_free :
    ∀ x ∈ p5F2, ∀ y ∈ p5F7, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F2 p5F7 p5CrossF72_check

theorem p5CrossR28_check : p5CrossFast p5R2 p5R8 = true := by decide

theorem p5CrossR28_free :
    ∀ x ∈ p5R2, ∀ y ∈ p5R8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R2 p5R8 p5CrossR28_check

theorem p5CrossF43_check : p5CrossFast p5F4 p5F3 = true := by decide

theorem p5CrossF34_free :
    ∀ x ∈ p5F3, ∀ y ∈ p5F4, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F3 p5F4 p5CrossF43_check

theorem p5CrossR53_check : p5CrossFast p5R5 p5R3 = true := by decide

theorem p5CrossR35_free :
    ∀ x ∈ p5R3, ∀ y ∈ p5R5, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R3 p5R5 p5CrossR53_check

theorem p5CrossR36_check : p5CrossFast p5R3 p5R6 = true := by decide

theorem p5CrossR36_free :
    ∀ x ∈ p5R3, ∀ y ∈ p5R6, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R3 p5R6 p5CrossR36_check

theorem p5CrossR37_check : p5CrossFast p5R3 p5R7 = true := by decide

theorem p5CrossR37_free :
    ∀ x ∈ p5R3, ∀ y ∈ p5R7, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R3 p5R7 p5CrossR37_check

theorem p5CrossF83_check : p5CrossFast p5F8 p5F3 = true := by decide

theorem p5CrossF38_free :
    ∀ x ∈ p5F3, ∀ y ∈ p5F8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F3 p5F8 p5CrossF83_check

theorem p5CrossF54_check : p5CrossFast p5F5 p5F4 = true := by decide

theorem p5CrossF45_free :
    ∀ x ∈ p5F4, ∀ y ∈ p5F5, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F4 p5F5 p5CrossF54_check

theorem p5CrossR46_check : p5CrossFast p5R4 p5R6 = true := by decide

theorem p5CrossR46_free :
    ∀ x ∈ p5R4, ∀ y ∈ p5R6, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R4 p5R6 p5CrossR46_check

theorem p5CrossF74_check : p5CrossFast p5F7 p5F4 = true := by decide

theorem p5CrossF47_free :
    ∀ x ∈ p5F4, ∀ y ∈ p5F7, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F4 p5F7 p5CrossF74_check

theorem p5CrossR48_check : p5CrossFast p5R4 p5R8 = true := by decide

theorem p5CrossR48_free :
    ∀ x ∈ p5R4, ∀ y ∈ p5R8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R4 p5R8 p5CrossR48_check

theorem p5CrossR56_check : p5CrossFast p5R5 p5R6 = true := by decide

theorem p5CrossR56_free :
    ∀ x ∈ p5R5, ∀ y ∈ p5R6, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R5 p5R6 p5CrossR56_check

theorem p5CrossR57_check : p5CrossFast p5R5 p5R7 = true := by decide

theorem p5CrossR57_free :
    ∀ x ∈ p5R5, ∀ y ∈ p5R7, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_sound p5R5 p5R7 p5CrossR57_check

theorem p5CrossF85_check : p5CrossFast p5F8 p5F5 = true := by decide

theorem p5CrossF58_free :
    ∀ x ∈ p5F5, ∀ y ∈ p5F8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5F5 p5F8 p5CrossF85_check

theorem p5CrossR76_check : p5CrossFast p5R7 p5R6 = true := by decide

theorem p5CrossR67_free :
    ∀ x ∈ p5R6, ∀ y ∈ p5R7, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R6 p5R7 p5CrossR76_check

theorem p5CrossR86_check : p5CrossFast p5R8 p5R6 = true := by decide

theorem p5CrossR68_free :
    ∀ x ∈ p5R6, ∀ y ∈ p5R8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R6 p5R8 p5CrossR86_check

theorem p5CrossR87_check : p5CrossFast p5R8 p5R7 = true := by decide

theorem p5CrossR78_free :
    ∀ x ∈ p5R7, ∀ y ∈ p5R8, ¬ p5Z7Conflict 5 x y :=
  p5CrossFast_swap_free p5R7 p5R8 p5CrossR87_check

#print axioms QdP5W03.p5Ball_testBit
#print axioms QdP5W03.foldl_or_testBit
#print axioms QdP5W03.p5Bits_spec
#print axioms QdP5W03.p5Ball_self
#print axioms QdP5W03.p5FastCheck_sound
#print axioms QdP5W03.p5BallUnion_spec
#print axioms QdP5W03.p5CrossFast_sound
#print axioms QdP5W03.p5CrossFast_eq_true_iff
#print axioms QdP5W03.p5CrossFast_symm
#print axioms QdP5W03.p5R0_length
#print axioms QdP5W03.p5R0_check
#print axioms QdP5W03.p5R0_packing
#print axioms QdP5W03.p5R1_length
#print axioms QdP5W03.p5R1_check
#print axioms QdP5W03.p5R1_packing
#print axioms QdP5W03.p5R2_length
#print axioms QdP5W03.p5R2_check
#print axioms QdP5W03.p5R2_packing
#print axioms QdP5W03.p5R3_length
#print axioms QdP5W03.p5R3_check
#print axioms QdP5W03.p5R3_packing
#print axioms QdP5W03.p5R4_length
#print axioms QdP5W03.p5R4_check
#print axioms QdP5W03.p5R4_packing
#print axioms QdP5W03.p5R5_length
#print axioms QdP5W03.p5R5_check
#print axioms QdP5W03.p5R5_packing
#print axioms QdP5W03.p5R6_length
#print axioms QdP5W03.p5R6_check
#print axioms QdP5W03.p5R6_packing
#print axioms QdP5W03.p5R7_length
#print axioms QdP5W03.p5R7_check
#print axioms QdP5W03.p5R7_packing
#print axioms QdP5W03.p5R8_length
#print axioms QdP5W03.p5R8_check
#print axioms QdP5W03.p5R8_packing
#print axioms QdP5W03.p5F0_length
#print axioms QdP5W03.p5F0_check
#print axioms QdP5W03.p5F0_packing
#print axioms QdP5W03.p5F1_length
#print axioms QdP5W03.p5F1_check
#print axioms QdP5W03.p5F1_packing
#print axioms QdP5W03.p5F2_length
#print axioms QdP5W03.p5F2_check
#print axioms QdP5W03.p5F2_packing
#print axioms QdP5W03.p5F3_length
#print axioms QdP5W03.p5F3_check
#print axioms QdP5W03.p5F3_packing
#print axioms QdP5W03.p5F4_length
#print axioms QdP5W03.p5F4_check
#print axioms QdP5W03.p5F4_packing
#print axioms QdP5W03.p5F5_length
#print axioms QdP5W03.p5F5_check
#print axioms QdP5W03.p5F5_packing
#print axioms QdP5W03.p5F6_length
#print axioms QdP5W03.p5F6_check
#print axioms QdP5W03.p5F6_packing
#print axioms QdP5W03.p5F7_length
#print axioms QdP5W03.p5F7_check
#print axioms QdP5W03.p5F7_packing
#print axioms QdP5W03.p5F8_length
#print axioms QdP5W03.p5F8_check
#print axioms QdP5W03.p5F8_packing
#print axioms QdP5W03.p5CrossR01_free
#print axioms QdP5W03.p5CrossR02_free
#print axioms QdP5W03.p5CrossR03_free
#print axioms QdP5W03.p5CrossR04_free
#print axioms QdP5W03.p5CrossR05_free
#print axioms QdP5W03.p5CrossR06_free
#print axioms QdP5W03.p5CrossR07_free
#print axioms QdP5W03.p5CrossR08_free
#print axioms QdP5W03.p5CrossR12_free
#print axioms QdP5W03.p5CrossR13_free
#print axioms QdP5W03.p5CrossR14_free
#print axioms QdP5W03.p5CrossR15_free
#print axioms QdP5W03.p5CrossF16_free
#print axioms QdP5W03.p5CrossF17_free
#print axioms QdP5W03.p5CrossF18_free
#print axioms QdP5W03.p5CrossR23_free
#print axioms QdP5W03.p5CrossR24_free
#print axioms QdP5W03.p5CrossF25_free
#print axioms QdP5W03.p5CrossR26_free
#print axioms QdP5W03.p5CrossF27_free
#print axioms QdP5W03.p5CrossR28_free
#print axioms QdP5W03.p5CrossF34_free
#print axioms QdP5W03.p5CrossR35_free
#print axioms QdP5W03.p5CrossR36_free
#print axioms QdP5W03.p5CrossR37_free
#print axioms QdP5W03.p5CrossF38_free
#print axioms QdP5W03.p5CrossF45_free
#print axioms QdP5W03.p5CrossR46_free
#print axioms QdP5W03.p5CrossF47_free
#print axioms QdP5W03.p5CrossR48_free
#print axioms QdP5W03.p5CrossR56_free
#print axioms QdP5W03.p5CrossR57_free
#print axioms QdP5W03.p5CrossF58_free
#print axioms QdP5W03.p5CrossR67_free
#print axioms QdP5W03.p5CrossR68_free
#print axioms QdP5W03.p5CrossR78_free

end QdP5W03

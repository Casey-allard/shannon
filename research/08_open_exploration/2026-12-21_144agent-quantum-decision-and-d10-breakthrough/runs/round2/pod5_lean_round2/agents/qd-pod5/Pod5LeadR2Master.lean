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


/-! ### Bitset cross-free checker (adds fast zero-conflict tests to the generic layer) -/

def p5BallUnion (X : List (Z7Point 5)) : Nat :=
  X.foldl (fun acc x => acc ||| p5Ball x) 0

theorem p5BallUnion_spec (X : List (Z7Point 5)) (j : Nat) :
    (p5BallUnion X).testBit j = true ↔ ∃ x ∈ X, (p5Ball x).testBit j = true := by
  unfold p5BallUnion
  rw [foldl_or_testBit (fun x => p5Ball x) X 0 j]
  simp only [Nat.zero_testBit, Bool.false_eq_true, false_or]

def p5CrossFast (X Y : List (Z7Point 5)) : Bool :=
  (p5BallUnion X &&& p5Bits Y) == 0

theorem p5CrossFast_sound (X Y : List (Z7Point 5))
    (h : p5CrossFast X Y = true) :
    ∀ x ∈ X, ∀ y ∈ Y, ¬ p5Z7Conflict 5 x y := by
  intro x hx y hy hc
  have hz : (p5BallUnion X &&& p5Bits Y) = 0 := by
    unfold p5CrossFast at h
    exact beq_iff_eq.mp h
  have hb : (p5Ball x).testBit (p5Enc y) = true := (p5Ball_testBit x y).mpr hc
  have hu : (p5BallUnion X).testBit (p5Enc y) = true := by
    rw [p5BallUnion_spec]
    exact ⟨x, hx, hb⟩
  have hv : (p5Bits Y).testBit (p5Enc y) = true := by
    rw [p5Bits_spec]
    exact ⟨y, hy, rfl⟩
  have hand : (p5BallUnion X &&& p5Bits Y).testBit (p5Enc y) = true := by
    rw [Nat.testBit_and, hu, hv]
    rfl
  rw [hz] at hand
  rw [Nat.zero_testBit] at hand
  exact Bool.noConfusion hand

theorem rectCrossFast {X1 Y1 X2 Y2 : List (Z7Point 5)}
    (h : p5CrossFast X1 X2 = true ∨ p5CrossFast Y1 Y2 = true) :
    ∀ z ∈ rectList X1 Y1, ∀ w ∈ rectList X2 Y2,
      ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw hconf
  rcases mem_rectList.mp hz with ⟨x, hx, y, hy, rfl⟩
  rcases mem_rectList.mp hw with ⟨x', hx', y', hy', rfl⟩
  have hc := (conflict_cat_iff x x' y y').mp hconf
  rcases h with hx12 | hy12
  · exact p5CrossFast_sound X1 X2 hx12 x hx x' hx' hc.1
  · exact p5CrossFast_sound Y1 Y2 hy12 y hy y' hy' hc.2

theorem crossFlip {A B : List (Z7Point 10)}
    (h : ∀ z ∈ A, ∀ w ∈ B, ¬ p5Z7Conflict 10 z w) :
    ∀ z ∈ B, ∀ w ∈ A, ¬ p5Z7Conflict 10 z w := by
  intro z hz w hw hconf
  exact h w hw z hz ((p5Z7Conflict_comm w z).mpr hconf)

/-! ### Concrete exact M=134753 data: 9 row classes, 9 fibers -/

def C0 : List (Z7Point 5) :=
  [p5Pt5 0 0 3 4 2,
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
    p5Pt5 6 6 1 1 0]

theorem C0_length : C0.length = 32 := rfl

def C1 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 6 3,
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
    p5Pt5 6 6 6 2 3]

theorem C1_length : C1.length = 327 := rfl

def C2 : List (Z7Point 5) :=
  [p5Pt5 3 4 0 3 5,
    p5Pt5 4 4 6 1 6,
    p5Pt5 5 3 1 3 4,
    p5Pt5 6 0 6 4 5,
    p5Pt5 6 4 5 3 2]

theorem C2_length : C2.length = 5 := rfl

def C3 : List (Z7Point 5) :=
  [p5Pt5 0 3 5 6 5,
    p5Pt5 1 3 4 4 6,
    p5Pt5 6 4 3 4 0]

theorem C3_length : C3.length = 3 := rfl

def C4 : List (Z7Point 5) :=
  [p5Pt5 2 3 5 4 6,
    p5Pt5 6 3 5 0 5,
    p5Pt5 6 4 2 4 6]

theorem C4_length : C4.length = 3 := rfl

def C5 : List (Z7Point 5) :=
  [p5Pt5 2 4 6 3 5,
    p5Pt5 5 3 2 3 5,
    p5Pt5 5 4 6 0 6,
    p5Pt5 6 1 6 5 5,
    p5Pt5 6 5 5 3 1]

theorem C5_length : C5.length = 5 := rfl

def C6 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 0 4,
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
    p5Pt5 6 6 6 0 1]

theorem C6_length : C6.length = 290 := rfl

def C7 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 6 6,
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
    p5Pt5 6 5 5 2 0]

theorem C7_length : C7.length = 26 := rfl

def C8 : List (Z7Point 5) :=
  [p5Pt5 0 4 5 3 3,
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
    p5Pt5 6 6 0 4 5]

theorem C8_length : C8.length = 19 := rfl

def F0 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 6 3,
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
    p5Pt5 6 6 6 2 3]

theorem F0_length : F0.length = 367 := rfl

def F1 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 6 3,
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
    p5Pt5 6 6 6 2 3]

theorem F1_length : F1.length = 359 := rfl

def F2 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 0 4,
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
    p5Pt5 6 6 6 0 1]

theorem F2_length : F2.length = 348 := rfl

def F3 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 0 4,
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
    p5Pt5 6 6 6 0 1]

theorem F3_length : F3.length = 341 := rfl

def F4 : List (Z7Point 5) :=
  [p5Pt5 0 0 0 6 6,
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
    p5Pt5 6 5 5 2 0]

theorem F4_length : F4.length = 26 := rfl

def F5 : List (Z7Point 5) :=
  [p5Pt5 0 4 5 3 3,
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
    p5Pt5 6 6 0 4 5]

theorem F5_length : F5.length = 19 := rfl

def F6 : List (Z7Point 5) :=
  [p5Pt5 0 3 5 6 5,
    p5Pt5 1 3 4 4 6,
    p5Pt5 3 4 0 3 5,
    p5Pt5 4 4 6 1 6,
    p5Pt5 5 3 1 3 4,
    p5Pt5 6 0 6 4 5,
    p5Pt5 6 4 3 4 0,
    p5Pt5 6 4 5 3 2]

theorem F6_length : F6.length = 8 := rfl

def F7 : List (Z7Point 5) :=
  [p5Pt5 2 3 5 4 6,
    p5Pt5 3 4 0 3 5,
    p5Pt5 4 4 6 1 6,
    p5Pt5 5 3 1 3 4,
    p5Pt5 6 0 6 4 5,
    p5Pt5 6 3 5 0 5,
    p5Pt5 6 4 2 4 6,
    p5Pt5 6 4 5 3 2]

theorem F7_length : F7.length = 8 := rfl

def F8 : List (Z7Point 5) :=
  [p5Pt5 0 3 5 6 5,
    p5Pt5 1 3 4 4 6,
    p5Pt5 2 4 6 3 5,
    p5Pt5 5 3 2 3 5,
    p5Pt5 5 4 6 0 6,
    p5Pt5 6 1 6 5 5,
    p5Pt5 6 4 3 4 0,
    p5Pt5 6 5 5 3 1]

theorem F8_length : F8.length = 8 := rfl

/-! ### Kernel-checked factor packings -/

theorem C0_check : p5FastCheck C0 = true := by decide
theorem C0_pack : p5Z7Packing 5 C0 := p5FastCheck_sound C0 C0_check
theorem C1_check : p5FastCheck C1 = true := by decide
theorem C1_pack : p5Z7Packing 5 C1 := p5FastCheck_sound C1 C1_check
theorem C2_check : p5FastCheck C2 = true := by decide
theorem C2_pack : p5Z7Packing 5 C2 := p5FastCheck_sound C2 C2_check
theorem C3_check : p5FastCheck C3 = true := by decide
theorem C3_pack : p5Z7Packing 5 C3 := p5FastCheck_sound C3 C3_check
theorem C4_check : p5FastCheck C4 = true := by decide
theorem C4_pack : p5Z7Packing 5 C4 := p5FastCheck_sound C4 C4_check
theorem C5_check : p5FastCheck C5 = true := by decide
theorem C5_pack : p5Z7Packing 5 C5 := p5FastCheck_sound C5 C5_check
theorem C6_check : p5FastCheck C6 = true := by decide
theorem C6_pack : p5Z7Packing 5 C6 := p5FastCheck_sound C6 C6_check
theorem C7_check : p5FastCheck C7 = true := by decide
theorem C7_pack : p5Z7Packing 5 C7 := p5FastCheck_sound C7 C7_check
theorem C8_check : p5FastCheck C8 = true := by decide
theorem C8_pack : p5Z7Packing 5 C8 := p5FastCheck_sound C8 C8_check
theorem F0_check : p5FastCheck F0 = true := by decide
theorem F0_pack : p5Z7Packing 5 F0 := p5FastCheck_sound F0 F0_check
theorem F1_check : p5FastCheck F1 = true := by decide
theorem F1_pack : p5Z7Packing 5 F1 := p5FastCheck_sound F1 F1_check
theorem F2_check : p5FastCheck F2 = true := by decide
theorem F2_pack : p5Z7Packing 5 F2 := p5FastCheck_sound F2 F2_check
theorem F3_check : p5FastCheck F3 = true := by decide
theorem F3_pack : p5Z7Packing 5 F3 := p5FastCheck_sound F3 F3_check
theorem F4_check : p5FastCheck F4 = true := by decide
theorem F4_pack : p5Z7Packing 5 F4 := p5FastCheck_sound F4 F4_check
theorem F5_check : p5FastCheck F5 = true := by decide
theorem F5_pack : p5Z7Packing 5 F5 := p5FastCheck_sound F5 F5_check
theorem F6_check : p5FastCheck F6 = true := by decide
theorem F6_pack : p5Z7Packing 5 F6 := p5FastCheck_sound F6 F6_check
theorem F7_check : p5FastCheck F7 = true := by decide
theorem F7_pack : p5Z7Packing 5 F7 := p5FastCheck_sound F7 F7_check
theorem F8_check : p5FastCheck F8 = true := by decide
theorem F8_pack : p5Z7Packing 5 F8 := p5FastCheck_sound F8 F8_check
def rowL0 : List (Z7Point 5) := C0
def rowL1 : List (Z7Point 5) := C1
def rowL2 : List (Z7Point 5) := C3
def rowL3 : List (Z7Point 5) := C2
def rowL4 : List (Z7Point 5) := C5
def rowL5 : List (Z7Point 5) := C4
def rowL6 : List (Z7Point 5) := C6
def rowL7 : List (Z7Point 5) := C7
def rowL8 : List (Z7Point 5) := C8
/-! ### Rectangles and 36 kernel-checked cross-free pairs -/

def R1 : List (Z7Point 10) := rectList rowL0 F0
def R2 : List (Z7Point 10) := rectList rowL1 F1
def R3 : List (Z7Point 10) := rectList rowL2 F2
def R4 : List (Z7Point 10) := rectList rowL3 F3
def R5 : List (Z7Point 10) := rectList rowL4 F4
def R6 : List (Z7Point 10) := rectList rowL5 F5
def R7 : List (Z7Point 10) := rectList rowL6 F6
def R8 : List (Z7Point 10) := rectList rowL7 F7
def R9 : List (Z7Point 10) := rectList rowL8 F8
theorem R1_pack : p5Z7Packing 10 R1 := rectPacking C0_pack F0_pack
theorem R2_pack : p5Z7Packing 10 R2 := rectPacking C1_pack F1_pack
theorem R3_pack : p5Z7Packing 10 R3 := rectPacking C3_pack F2_pack
theorem R4_pack : p5Z7Packing 10 R4 := rectPacking C2_pack F3_pack
theorem R5_pack : p5Z7Packing 10 R5 := rectPacking C5_pack F4_pack
theorem R6_pack : p5Z7Packing 10 R6 := rectPacking C4_pack F5_pack
theorem R7_pack : p5Z7Packing 10 R7 := rectPacking C6_pack F6_pack
theorem R8_pack : p5Z7Packing 10 R8 := rectPacking C7_pack F7_pack
theorem R9_pack : p5Z7Packing 10 R9 := rectPacking C8_pack F8_pack
theorem chk_2_1 : crossOK rowL1 rowL0 = true := by decide
theorem x_2_1 : ∀ z ∈ R2, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_2_1)
theorem chk_3_1 : crossOK rowL2 rowL0 = true := by decide
theorem x_3_1 : ∀ z ∈ R3, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_3_1)
theorem chk_3_2 : crossOK rowL2 rowL1 = true := by decide
theorem x_3_2 : ∀ z ∈ R3, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_3_2)
theorem chk_4_1 : crossOK rowL3 rowL0 = true := by decide
theorem x_4_1 : ∀ z ∈ R4, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_4_1)
theorem chk_4_2 : crossOK rowL3 rowL1 = true := by decide
theorem x_4_2 : ∀ z ∈ R4, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_4_2)
theorem chk_4_3 : crossOK rowL3 rowL2 = true := by decide
theorem x_4_3 : ∀ z ∈ R4, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_4_3)
theorem chk_5_1 : crossOK rowL4 rowL0 = true := by decide
theorem x_5_1 : ∀ z ∈ R5, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_5_1)
theorem chk_5_2 : crossOK rowL4 rowL1 = true := by decide
theorem x_5_2 : ∀ z ∈ R5, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_5_2)
theorem chk_5_3 : crossOK rowL4 rowL2 = true := by decide
theorem x_5_3 : ∀ z ∈ R5, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_5_3)
theorem chk_5_4 : crossOK F4 F3 = true := by decide
theorem x_5_4 : ∀ z ∈ R5, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_5_4)
theorem chk_6_1 : crossOK rowL5 rowL0 = true := by decide
theorem x_6_1 : ∀ z ∈ R6, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_6_1)
theorem chk_6_2 : crossOK rowL5 rowL1 = true := by decide
theorem x_6_2 : ∀ z ∈ R6, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_6_2)
theorem chk_6_3 : crossOK F5 F2 = true := by decide
theorem x_6_3 : ∀ z ∈ R6, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_6_3)
theorem chk_6_4 : crossOK rowL5 rowL3 = true := by decide
theorem x_6_4 : ∀ z ∈ R6, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_6_4)
theorem chk_6_5 : crossOK F5 F4 = true := by decide
theorem x_6_5 : ∀ z ∈ R6, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_6_5)
theorem chk_7_1 : crossOK rowL6 rowL0 = true := by decide
theorem x_7_1 : ∀ z ∈ R7, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_7_1)
theorem chk_7_2 : crossOK F6 F1 = true := by decide
theorem x_7_2 : ∀ z ∈ R7, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_7_2)
theorem chk_7_3 : crossOK rowL6 rowL2 = true := by decide
theorem x_7_3 : ∀ z ∈ R7, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_7_3)
theorem chk_7_4 : crossOK rowL6 rowL3 = true := by decide
theorem x_7_4 : ∀ z ∈ R7, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_7_4)
theorem chk_7_5 : crossOK rowL6 rowL4 = true := by decide
theorem x_7_5 : ∀ z ∈ R7, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_7_5)
theorem chk_7_6 : crossOK rowL6 rowL5 = true := by decide
theorem x_7_6 : ∀ z ∈ R7, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_7_6)
theorem chk_8_1 : crossOK rowL7 rowL0 = true := by decide
theorem x_8_1 : ∀ z ∈ R8, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_8_1)
theorem chk_8_2 : crossOK F7 F1 = true := by decide
theorem x_8_2 : ∀ z ∈ R8, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_8_2)
theorem chk_8_3 : crossOK F7 F2 = true := by decide
theorem x_8_3 : ∀ z ∈ R8, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_8_3)
theorem chk_8_4 : crossOK rowL7 rowL3 = true := by decide
theorem x_8_4 : ∀ z ∈ R8, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_8_4)
theorem chk_8_5 : crossOK F7 F4 = true := by decide
theorem x_8_5 : ∀ z ∈ R8, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_8_5)
theorem chk_8_6 : crossOK rowL7 rowL5 = true := by decide
theorem x_8_6 : ∀ z ∈ R8, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_8_6)
theorem chk_8_7 : crossOK rowL7 rowL6 = true := by decide
theorem x_8_7 : ∀ z ∈ R8, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_8_7)
theorem chk_9_1 : crossOK rowL8 rowL0 = true := by decide
theorem x_9_1 : ∀ z ∈ R9, ∀ w ∈ R1, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_9_1)
theorem chk_9_2 : crossOK F8 F1 = true := by decide
theorem x_9_2 : ∀ z ∈ R9, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_9_2)
theorem chk_9_3 : crossOK rowL8 rowL2 = true := by decide
theorem x_9_3 : ∀ z ∈ R9, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_9_3)
theorem chk_9_4 : crossOK F8 F3 = true := by decide
theorem x_9_4 : ∀ z ∈ R9, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_9_4)
theorem chk_9_5 : crossOK rowL8 rowL4 = true := by decide
theorem x_9_5 : ∀ z ∈ R9, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_9_5)
theorem chk_9_6 : crossOK F8 F5 = true := by decide
theorem x_9_6 : ∀ z ∈ R9, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inr chk_9_6)
theorem chk_9_7 : crossOK rowL8 rowL6 = true := by decide
theorem x_9_7 : ∀ z ∈ R9, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_9_7)
theorem chk_9_8 : crossOK rowL8 rowL7 = true := by decide
theorem x_9_8 : ∀ z ∈ R9, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  rectCross (Or.inl chk_9_8)
def U1 : List (Z7Point 10) := R1
theorem U1_pack : p5Z7Packing 10 U1 := R1_pack
theorem crossU_1_2 : ∀ z ∈ U1, ∀ w ∈ R2, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_2_1
def U2 : List (Z7Point 10) := U1 ++ R2
theorem U2_pack : p5Z7Packing 10 U2 :=
  unionPacking U1_pack R2_pack crossU_1_2
theorem crossU_1_3 : ∀ z ∈ U1, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_3_1
theorem crossU_2_3 : ∀ z ∈ U2, ∀ w ∈ R3, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_1_3 (crossFlip x_3_2)
def U3 : List (Z7Point 10) := U2 ++ R3
theorem U3_pack : p5Z7Packing 10 U3 :=
  unionPacking U2_pack R3_pack crossU_2_3
theorem crossU_1_4 : ∀ z ∈ U1, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_4_1
theorem crossU_2_4 : ∀ z ∈ U2, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_1_4 (crossFlip x_4_2)
theorem crossU_3_4 : ∀ z ∈ U3, ∀ w ∈ R4, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_2_4 (crossFlip x_4_3)
def U4 : List (Z7Point 10) := U3 ++ R4
theorem U4_pack : p5Z7Packing 10 U4 :=
  unionPacking U3_pack R4_pack crossU_3_4
theorem crossU_1_5 : ∀ z ∈ U1, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_5_1
theorem crossU_2_5 : ∀ z ∈ U2, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_1_5 (crossFlip x_5_2)
theorem crossU_3_5 : ∀ z ∈ U3, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_2_5 (crossFlip x_5_3)
theorem crossU_4_5 : ∀ z ∈ U4, ∀ w ∈ R5, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_3_5 (crossFlip x_5_4)
def U5 : List (Z7Point 10) := U4 ++ R5
theorem U5_pack : p5Z7Packing 10 U5 :=
  unionPacking U4_pack R5_pack crossU_4_5
theorem crossU_1_6 : ∀ z ∈ U1, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_6_1
theorem crossU_2_6 : ∀ z ∈ U2, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_1_6 (crossFlip x_6_2)
theorem crossU_3_6 : ∀ z ∈ U3, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_2_6 (crossFlip x_6_3)
theorem crossU_4_6 : ∀ z ∈ U4, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_3_6 (crossFlip x_6_4)
theorem crossU_5_6 : ∀ z ∈ U5, ∀ w ∈ R6, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_4_6 (crossFlip x_6_5)
def U6 : List (Z7Point 10) := U5 ++ R6
theorem U6_pack : p5Z7Packing 10 U6 :=
  unionPacking U5_pack R6_pack crossU_5_6
theorem crossU_1_7 : ∀ z ∈ U1, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_7_1
theorem crossU_2_7 : ∀ z ∈ U2, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_1_7 (crossFlip x_7_2)
theorem crossU_3_7 : ∀ z ∈ U3, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_2_7 (crossFlip x_7_3)
theorem crossU_4_7 : ∀ z ∈ U4, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_3_7 (crossFlip x_7_4)
theorem crossU_5_7 : ∀ z ∈ U5, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_4_7 (crossFlip x_7_5)
theorem crossU_6_7 : ∀ z ∈ U6, ∀ w ∈ R7, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_5_7 (crossFlip x_7_6)
def U7 : List (Z7Point 10) := U6 ++ R7
theorem U7_pack : p5Z7Packing 10 U7 :=
  unionPacking U6_pack R7_pack crossU_6_7
theorem crossU_1_8 : ∀ z ∈ U1, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_8_1
theorem crossU_2_8 : ∀ z ∈ U2, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_1_8 (crossFlip x_8_2)
theorem crossU_3_8 : ∀ z ∈ U3, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_2_8 (crossFlip x_8_3)
theorem crossU_4_8 : ∀ z ∈ U4, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_3_8 (crossFlip x_8_4)
theorem crossU_5_8 : ∀ z ∈ U5, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_4_8 (crossFlip x_8_5)
theorem crossU_6_8 : ∀ z ∈ U6, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_5_8 (crossFlip x_8_6)
theorem crossU_7_8 : ∀ z ∈ U7, ∀ w ∈ R8, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_6_8 (crossFlip x_8_7)
def U8 : List (Z7Point 10) := U7 ++ R8
theorem U8_pack : p5Z7Packing 10 U8 :=
  unionPacking U7_pack R8_pack crossU_7_8
theorem crossU_1_9 : ∀ z ∈ U1, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  crossFlip x_9_1
theorem crossU_2_9 : ∀ z ∈ U2, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_1_9 (crossFlip x_9_2)
theorem crossU_3_9 : ∀ z ∈ U3, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_2_9 (crossFlip x_9_3)
theorem crossU_4_9 : ∀ z ∈ U4, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_3_9 (crossFlip x_9_4)
theorem crossU_5_9 : ∀ z ∈ U5, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_4_9 (crossFlip x_9_5)
theorem crossU_6_9 : ∀ z ∈ U6, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_5_9 (crossFlip x_9_6)
theorem crossU_7_9 : ∀ z ∈ U7, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_6_9 (crossFlip x_9_7)
theorem crossU_8_9 : ∀ z ∈ U8, ∀ w ∈ R9, ¬ p5Z7Conflict 10 z w :=
  cross_append_left crossU_7_9 (crossFlip x_9_8)
def U9 : List (Z7Point 10) := U8 ++ R9
theorem U9_pack : p5Z7Packing 10 U9 :=
  unionPacking U8_pack R9_pack crossU_8_9
def d10List : List (Z7Point 10) := U9
theorem d10_packing : p5Z7Packing 10 d10List := U9_pack
theorem d10List_length : d10List.length = 134753 := by
  simp [d10List, U1, rowL0, rowL1, rowL2, rowL3, rowL4, rowL5, rowL6, rowL7, rowL8, U9, U8, U7, U6, U5, U4, U3, U2, R9, R8, R7, R6, R5, R4, R3, R2, R1, C0_length, C1_length, C2_length, C3_length, C4_length, C5_length, C6_length, C7_length, C8_length, F0_length, F1_length, F2_length, F3_length, F4_length, F5_length, F6_length, F7_length, F8_length, List.length_append, length_rectList]

theorem d10_M134753_exists :
    ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 134753 :=
  ⟨d10List, d10_packing, d10List_length⟩
/-! ### Axiom audit -/

#print axioms QdLead.p5CrossFast_sound
#print axioms QdLead.rectCrossFast
#print axioms QdLead.crossFlip
#print axioms QdLead.C0_check
#print axioms QdLead.C0_pack
#print axioms QdLead.F0_check
#print axioms QdLead.F0_pack
#print axioms QdLead.C1_check
#print axioms QdLead.C1_pack
#print axioms QdLead.F1_check
#print axioms QdLead.F1_pack
#print axioms QdLead.C2_check
#print axioms QdLead.C2_pack
#print axioms QdLead.F2_check
#print axioms QdLead.F2_pack
#print axioms QdLead.C3_check
#print axioms QdLead.C3_pack
#print axioms QdLead.F3_check
#print axioms QdLead.F3_pack
#print axioms QdLead.C4_check
#print axioms QdLead.C4_pack
#print axioms QdLead.F4_check
#print axioms QdLead.F4_pack
#print axioms QdLead.C5_check
#print axioms QdLead.C5_pack
#print axioms QdLead.F5_check
#print axioms QdLead.F5_pack
#print axioms QdLead.C6_check
#print axioms QdLead.C6_pack
#print axioms QdLead.F6_check
#print axioms QdLead.F6_pack
#print axioms QdLead.C7_check
#print axioms QdLead.C7_pack
#print axioms QdLead.F7_check
#print axioms QdLead.F7_pack
#print axioms QdLead.C8_check
#print axioms QdLead.C8_pack
#print axioms QdLead.F8_check
#print axioms QdLead.F8_pack
#print axioms QdLead.chk_2_1
#print axioms QdLead.x_2_1
#print axioms QdLead.chk_3_1
#print axioms QdLead.x_3_1
#print axioms QdLead.chk_3_2
#print axioms QdLead.x_3_2
#print axioms QdLead.chk_4_1
#print axioms QdLead.x_4_1
#print axioms QdLead.chk_4_2
#print axioms QdLead.x_4_2
#print axioms QdLead.chk_4_3
#print axioms QdLead.x_4_3
#print axioms QdLead.chk_5_1
#print axioms QdLead.x_5_1
#print axioms QdLead.chk_5_2
#print axioms QdLead.x_5_2
#print axioms QdLead.chk_5_3
#print axioms QdLead.x_5_3
#print axioms QdLead.chk_5_4
#print axioms QdLead.x_5_4
#print axioms QdLead.chk_6_1
#print axioms QdLead.x_6_1
#print axioms QdLead.chk_6_2
#print axioms QdLead.x_6_2
#print axioms QdLead.chk_6_3
#print axioms QdLead.x_6_3
#print axioms QdLead.chk_6_4
#print axioms QdLead.x_6_4
#print axioms QdLead.chk_6_5
#print axioms QdLead.x_6_5
#print axioms QdLead.chk_7_1
#print axioms QdLead.x_7_1
#print axioms QdLead.chk_7_2
#print axioms QdLead.x_7_2
#print axioms QdLead.chk_7_3
#print axioms QdLead.x_7_3
#print axioms QdLead.chk_7_4
#print axioms QdLead.x_7_4
#print axioms QdLead.chk_7_5
#print axioms QdLead.x_7_5
#print axioms QdLead.chk_7_6
#print axioms QdLead.x_7_6
#print axioms QdLead.chk_8_1
#print axioms QdLead.x_8_1
#print axioms QdLead.chk_8_2
#print axioms QdLead.x_8_2
#print axioms QdLead.chk_8_3
#print axioms QdLead.x_8_3
#print axioms QdLead.chk_8_4
#print axioms QdLead.x_8_4
#print axioms QdLead.chk_8_5
#print axioms QdLead.x_8_5
#print axioms QdLead.chk_8_6
#print axioms QdLead.x_8_6
#print axioms QdLead.chk_8_7
#print axioms QdLead.x_8_7
#print axioms QdLead.chk_9_1
#print axioms QdLead.x_9_1
#print axioms QdLead.chk_9_2
#print axioms QdLead.x_9_2
#print axioms QdLead.chk_9_3
#print axioms QdLead.x_9_3
#print axioms QdLead.chk_9_4
#print axioms QdLead.x_9_4
#print axioms QdLead.chk_9_5
#print axioms QdLead.x_9_5
#print axioms QdLead.chk_9_6
#print axioms QdLead.x_9_6
#print axioms QdLead.chk_9_7
#print axioms QdLead.x_9_7
#print axioms QdLead.chk_9_8
#print axioms QdLead.x_9_8
#print axioms QdLead.R1_pack
#print axioms QdLead.U1_pack
#print axioms QdLead.R2_pack
#print axioms QdLead.U2_pack
#print axioms QdLead.R3_pack
#print axioms QdLead.U3_pack
#print axioms QdLead.R4_pack
#print axioms QdLead.U4_pack
#print axioms QdLead.R5_pack
#print axioms QdLead.U5_pack
#print axioms QdLead.R6_pack
#print axioms QdLead.U6_pack
#print axioms QdLead.R7_pack
#print axioms QdLead.U7_pack
#print axioms QdLead.R8_pack
#print axioms QdLead.U8_pack
#print axioms QdLead.R9_pack
#print axioms QdLead.U9_pack
#print axioms QdLead.d10_packing
#print axioms QdLead.d10List_length
#print axioms QdLead.d10_M134753_exists

end QdLead

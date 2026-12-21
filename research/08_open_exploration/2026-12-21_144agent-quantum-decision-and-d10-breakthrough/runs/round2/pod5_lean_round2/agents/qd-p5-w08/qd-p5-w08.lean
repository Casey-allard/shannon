import Init
import Init.Omega

/-!
qd-p5-w08.lean — Round-2 scoped fast-compiling Lean 4.32.2 certificate for the
d10 M=134753 canonical-PS seed using its exact 9-rectangle decomposition.

Seed: runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json
sha256 661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94.
Exact disjoint cover S = union_i (sHi x sFi), i=0..8, sizes
32*367 + 327*359 + 3*348 + 5*341 + 5*26 + 3*19 + 290*8 + 26*8 + 19*8 = 134753.

Kernel-proved here: all 18 factor lengths, the exact total length 134753, the
small factors (sizes <= 9) are Z7^5 packings via the QdP5W03 bitset checker,
and a conditional reduction theorem: if all 18 factors are packings and all
rectangle pairs are cross-nonconflicting then the five... nine-rectangle union
is a Z7^10 packing of length 134753. Only Init/Init.Omega imported; sorry-free.
-/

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

/-!
qd-p5-w06.lean — standalone pure-Lean 4.32.2 composition library for
Z7^d cyclic-L_infinity packings, written for the d10 M=134705 certificate
and new records in the 2026-12-21 quantum-decision / d10 campaign.

Namespace: Pod5Comp.  Only Init and Init.Omega are imported.

Main exported results:
  Pod5Comp.z7Packing_product          Cartesian product of packing lists
  Pod5Comp.z7Conflict_cat_iff         product conflict iff conflict in both factors
  Pod5Comp.z7Packing_append           union of two packing lists with cross exclusion
  Pod5Comp.z7Packing_rectPair         binary union of two product rectangles
  Pod5Comp.z7Packing_rectUnion        pairwise-checked union of many rectangles
  Pod5Comp.rectNonconflict_of_left_crossFree / _right_crossFree
  Pod5Comp.rectNonconflict_of_crossFree_both  factor-level crossFree criteria
  Pod5Comp.z7Packing_base_add_extras  base packing plus checked extras
  Pod5Comp.z7Packing_snoc             append one extra point
  Pod5Comp.z7Packing_shiftedProduct   product with a translated second factor
-/

set_option linter.unusedVariables false

namespace Pod5Comp

/-! ## Cyclic distance and Z7 packing definitions -/

def absDiff (a b : Nat) : Nat := if a ≤ b then b - a else a - b

def cyc (n a b : Nat) : Nat := min (absDiff a b) (n - absDiff a b)

theorem absDiff_comm (a b : Nat) : absDiff a b = absDiff b a := by
  unfold absDiff
  by_cases h : a ≤ b
  · by_cases h' : b ≤ a
    · have hab : a = b := Nat.le_antisymm h h'
      subst hab
      simp
    · have hlt : a < b := Nat.lt_of_not_le h'
      simp [h, h']
  · have hlt : b < a := Nat.lt_of_not_le h
    have hba : b ≤ a := Nat.le_of_lt hlt
    simp [h, hba]

theorem cyc_comm (n a b : Nat) : cyc n a b = cyc n b a := by
  unfold cyc
  rw [absDiff_comm a b]

theorem cyc_self (n a : Nat) : cyc n a a = 0 := by
  simp [cyc, absDiff]

/-- A point of the discrete torus `Z_7^d`, same representation as Pod5.Z7Point. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- Closed-neighbourhood conflict in `C_7^{⊠ d}` (cyclic L_infinity distance < 2). -/
def z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, cyc 7 (x i).val (y i).val < 2

/-- A list of points is a packing iff it is duplicate-free and has no conflicting pair. -/
def z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ z7Conflict d x y

theorem z7Conflict_comm {d : Nat} {x y : Z7Point d}
    (h : z7Conflict d x y) : z7Conflict d y x := by
  intro i
  rw [cyc_comm]
  exact h i

theorem z7Conflict_self {d : Nat} (x : Z7Point d) : z7Conflict d x x := by
  intro i
  rw [cyc_self]
  decide

theorem z7Packing_nil (d : Nat) : z7Packing d [] := by
  constructor
  · simp
  · intro x hx
    simp at hx

theorem z7Packing_singleton {d : Nat} (x : Z7Point d) : z7Packing d [x] := by
  constructor
  · simp
  · intro a ha b hb hab
    simp only [List.mem_singleton] at ha hb
    subst ha
    subst hb
    exact absurd rfl hab

/-! ## Union / append theorem -/

theorem z7Packing_append {d : Nat} {S T : List (Z7Point d)}
    (hS : z7Packing d S) (hT : z7Packing d T)
    (hcross : ∀ s ∈ S, ∀ t ∈ T, ¬ z7Conflict d s t) :
    z7Packing d (S ++ T) := by
  constructor
  · rw [List.nodup_append]
    refine ⟨hS.1, hT.1, ?_⟩
    intro a ha b hb hab
    exact hcross a ha b hb (hab ▸ z7Conflict_self b)
  · intro x hx y hy hxy
    rcases List.mem_append.mp hx with hxS | hxT
    · rcases List.mem_append.mp hy with hyS | hyT
      · exact hS.2 x hxS y hyS hxy
      · exact hcross x hxS y hyT
    · rcases List.mem_append.mp hy with hyS | hyT
      · intro hc
        exact hcross y hyS x hxT (z7Conflict_comm hc)
      · exact hT.2 x hxT y hyT hxy

/-- Append variant with explicit disjointness and cross exclusion only for distinct pairs. -/
theorem z7Packing_append_of_disjoint {d : Nat} {S T : List (Z7Point d)}
    (hS : z7Packing d S) (hT : z7Packing d T)
    (hdisj : ∀ s ∈ S, ∀ t ∈ T, s ≠ t)
    (hcross : ∀ s ∈ S, ∀ t ∈ T, s ≠ t → ¬ z7Conflict d s t) :
    z7Packing d (S ++ T) := by
  constructor
  · rw [List.nodup_append]
    exact ⟨hS.1, hT.1, hdisj⟩
  · intro x hx y hy hxy
    rcases List.mem_append.mp hx with hxS | hxT
    · rcases List.mem_append.mp hy with hyS | hyT
      · exact hS.2 x hxS y hyS hxy
      · exact hcross x hxS y hyT (hdisj x hxS y hyT)
    · rcases List.mem_append.mp hy with hyS | hyT
      · intro hc
        exact hcross y hyS x hxT (hdisj y hyS x hxT) (z7Conflict_comm hc)
      · exact hT.2 x hxT y hyT hxy

/-! ## Generic injective-map nodup helper -/

theorem nodup_map_of_injOn {α β : Type} {f : α → β} {S : List α}
    (hinj : ∀ x ∈ S, ∀ y ∈ S, f x = f y → x = y) (hS : S.Nodup) :
    (S.map f).Nodup := by
  induction S with
  | nil => simp
  | cons a l ih =>
      rw [List.nodup_cons] at hS
      rw [List.map_cons, List.nodup_cons]
      constructor
      · intro hmem
        rcases List.mem_map.mp hmem with ⟨b, hb, hfb⟩
        have haS : a ∈ a :: l := List.mem_cons_self
        have hbS : b ∈ a :: l := List.mem_cons_of_mem a hb
        have hab : a = b := hinj a haS b hbS hfb.symm
        subst hab
        exact hS.1 hb
      · exact ih (fun x hx y hy => hinj x (List.mem_cons_of_mem a hx) y (List.mem_cons_of_mem a hy)) hS.2

/-! ## Product theorem -/

/-- Concatenate coordinates of two points (the product point). -/
def catPoint {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) :
    Fin (d1 + d2) → α :=
  fun i => Fin.addCases (fun j => x j) (fun j => y j) i

theorem catPoint_left {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d1) : catPoint x y (Fin.castAdd d2 j) = x j := by
  unfold catPoint
  exact Fin.addCases_left j

theorem catPoint_right {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d2) : catPoint x y (Fin.natAdd d1 j) = y j := by
  unfold catPoint
  exact Fin.addCases_right j

theorem catPoint_inj {α : Type} {d1 d2 : Nat} {x x' : Fin d1 → α} {y y' : Fin d2 → α}
    (h : catPoint x y = catPoint x' y') : x = x' ∧ y = y' := by
  constructor
  · funext j
    have hj : catPoint x y (Fin.castAdd d2 j) = catPoint x' y' (Fin.castAdd d2 j) := by rw [h]
    rw [catPoint_left, catPoint_left] at hj
    exact hj
  · funext j
    have hj : catPoint x y (Fin.natAdd d1 j) = catPoint x' y' (Fin.natAdd d1 j) := by rw [h]
    rw [catPoint_right, catPoint_right] at hj
    exact hj

/-- Product conflict is the conjunction of the two factor conflicts. -/
theorem z7Conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    z7Conflict (d1 + d2) (catPoint x y) (catPoint x' y') ↔
      z7Conflict d1 x x' ∧ z7Conflict d2 y y' := by
  constructor
  · intro h
    constructor
    · intro j
      have := h (Fin.castAdd d2 j)
      simpa [catPoint, Fin.addCases_left] using this
    · intro j
      have := h (Fin.natAdd d1 j)
      simpa [catPoint, Fin.addCases_right] using this
  · intro h i
    exact Fin.addCases
      (motive := fun i => cyc 7 ((catPoint x y) i).val ((catPoint x' y') i).val < 2)
      (fun j => by simpa [catPoint, Fin.addCases_left] using h.1 j)
      (fun j => by simpa [catPoint, Fin.addCases_right] using h.2 j) i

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

/-- All pairs `(x,y)` from `S × T`, mapped to concatenated `Z7` points. -/
def prodList {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    List (Z7Point (d1 + d2)) :=
  (pairList S T).map (fun p => catPoint p.1 p.2)

theorem prodList_length {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    (prodList S T).length = S.length * T.length := by
  unfold prodList
  rw [List.length_map, pairList_length]

theorem prodList_mem_iff {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    {z : Z7Point (d1 + d2)} :
    z ∈ prodList S T ↔ ∃ x ∈ S, ∃ y ∈ T, z = catPoint x y := by
  unfold prodList
  rw [List.mem_map]
  constructor
  · rintro ⟨p, hp, hpz⟩
    rcases p with ⟨x, y⟩
    have h := (pairList_mem).mp hp
    exact ⟨x, h.1, y, h.2, hpz.symm⟩
  · rintro ⟨x, hx, y, hy, rfl⟩
    exact ⟨(x, y), (pairList_mem).mpr ⟨hx, hy⟩, rfl⟩

theorem prodList_nodup {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : S.Nodup) (hT : T.Nodup) : (prodList S T).Nodup := by
  unfold prodList
  apply nodup_map_of_injOn
  · intro p hp q hq heq
    exact Prod.ext (catPoint_inj heq).1 (catPoint_inj heq).2
  · exact pairList_nodup hS hT

theorem z7Packing_product {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : z7Packing d1 S) (hT : z7Packing d2 T) :
    z7Packing (d1 + d2) (prodList S T) ∧
      (prodList S T).length = S.length * T.length := by
  constructor
  · constructor
    · exact prodList_nodup hS.1 hT.1
    · intro a ha b hb hab hc
      rcases (prodList_mem_iff).mp ha with ⟨x, hx, y, hy, rfl⟩
      rcases (prodList_mem_iff).mp hb with ⟨x', hx', y', hy', rfl⟩
      have hne : (x, y) ≠ (x', y') := by
        intro h
        apply hab
        cases h
        rfl
      have hconf := (z7Conflict_cat_iff x x' y y').mp hc
      by_cases hxx : x = x'
      · have hyy : y ≠ y' := by
          intro hyy
          exact hne (Prod.ext hxx hyy)
        exact hT.2 y hy y' hy' hyy hconf.2
      · exact hS.2 x hx x' hx' hxx hconf.1
  · exact prodList_length S T

/-! ## Rectangle-union / fiber criterion -/

/-- The product piece `A × B` as a list of points in dimension `d1 + d2`. -/
def rectList {d1 d2 : Nat}
    (p : List (Z7Point d1) × List (Z7Point d2)) : List (Z7Point (d1 + d2)) :=
  prodList p.1 p.2

/-- Flattened union of a list of product pieces. -/
def rectUnion {d1 d2 : Nat}
    (pieces : List (List (Z7Point d1) × List (Z7Point d2))) : List (Z7Point (d1 + d2)) :=
  (pieces.map rectList).flatten

/-- Every point of piece `p` is nonconflicting with every point of piece `q`. -/
def rectNonconflict {d1 d2 : Nat}
    (p q : List (Z7Point d1) × List (Z7Point d2)) : Prop :=
  ∀ x ∈ rectList p, ∀ y ∈ rectList q, ¬ z7Conflict (d1 + d2) x y

/-- Weak cross-conflict-freeness between two factor lists: distinct cross pairs
are nonconflicting; equal cross pairs are allowed by the predicate itself. -/
def crossFree (d : Nat) (S T : List (Z7Point d)) : Prop :=
  ∀ s ∈ S, ∀ t ∈ T, s ≠ t → ¬ z7Conflict d s t

theorem z7Nonconflict_of_crossFree_disjoint {d : Nat} {S T : List (Z7Point d)}
    (hcf : crossFree d S T) (hdisj : ∀ s ∈ S, ∀ t ∈ T, s ≠ t) :
    ∀ s ∈ S, ∀ t ∈ T, ¬ z7Conflict d s t := by
  intro s hs t ht
  by_cases hst : s = t
  · exact absurd hst (hdisj s hs t ht)
  · exact hcf s hs t ht hst

/-- If the first-factor sets are strongly cross-nonconflicting (including equal
pairs), every cross pair of the two product pieces is nonconflicting. -/
theorem rectNonconflict_of_left {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hX : ∀ x ∈ X1, ∀ x' ∈ X2, ¬ z7Conflict d1 x x') :
    rectNonconflict (X1, Y1) (X2, Y2) := by
  intro z hz w hw hc
  rcases (prodList_mem_iff).mp hz with ⟨x, hx, y, hy, rfl⟩
  rcases (prodList_mem_iff).mp hw with ⟨x', hx', y', hy', rfl⟩
  have hconf := (z7Conflict_cat_iff x x' y y').mp hc
  exact hX x hx x' hx' hconf.1

/-- Symmetric version using the second-factor sets. -/
theorem rectNonconflict_of_right {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hY : ∀ y ∈ Y1, ∀ y' ∈ Y2, ¬ z7Conflict d2 y y') :
    rectNonconflict (X1, Y1) (X2, Y2) := by
  intro z hz w hw hc
  rcases (prodList_mem_iff).mp hz with ⟨x, hx, y, hy, rfl⟩
  rcases (prodList_mem_iff).mp hw with ⟨x', hx', y', hy', rfl⟩
  have hconf := (z7Conflict_cat_iff x x' y y').mp hc
  exact hY y hy y' hy' hconf.2

/-- Weak crossFree on one factor plus disjointness of that factor pair gives
strong cross-nonconflict, hence product-piece nonconflict. -/
theorem rectNonconflict_of_left_crossFree {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hX : crossFree d1 X1 X2) (hXdisj : ∀ x ∈ X1, ∀ x' ∈ X2, x ≠ x') :
    rectNonconflict (X1, Y1) (X2, Y2) :=
  rectNonconflict_of_left (z7Nonconflict_of_crossFree_disjoint hX hXdisj)

theorem rectNonconflict_of_right_crossFree {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hY : crossFree d2 Y1 Y2) (hYdisj : ∀ y ∈ Y1, ∀ y' ∈ Y2, y ≠ y') :
    rectNonconflict (X1, Y1) (X2, Y2) :=
  rectNonconflict_of_right (z7Nonconflict_of_crossFree_disjoint hY hYdisj)

/-- With weak crossFree on both factors and disjoint product point sets, every
cross pair of the two product pieces is nonconflicting. This allows overlapping
factor sets across pieces. -/
theorem rectNonconflict_of_crossFree_both {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hX : crossFree d1 X1 X2) (hY : crossFree d2 Y1 Y2)
    (hdisj : ∀ z ∈ rectList (X1, Y1), ∀ w ∈ rectList (X2, Y2), z ≠ w) :
    rectNonconflict (X1, Y1) (X2, Y2) := by
  intro z hz w hw hc
  have hzw : z ≠ w := hdisj z hz w hw
  rcases (prodList_mem_iff).mp hz with ⟨x, hx, y, hy, rfl⟩
  rcases (prodList_mem_iff).mp hw with ⟨x', hx', y', hy', rfl⟩
  have hconf := (z7Conflict_cat_iff x x' y y').mp hc
  by_cases hxx : x = x'
  · have hyy : y ≠ y' := by
      intro hyy
      apply hzw
      cases hxx
      cases hyy
      rfl
    exact hY y hy y' hy' hyy hconf.2
  · exact hX x hx x' hx' hxx hconf.1

theorem mem_rectUnion {d1 d2 : Nat}
    {pieces : List (List (Z7Point d1) × List (Z7Point d2))}
    {z : Z7Point (d1 + d2)} :
    z ∈ rectUnion pieces ↔ ∃ p, p ∈ pieces ∧ z ∈ rectList p := by
  unfold rectUnion
  rw [List.mem_flatten]
  constructor
  · rintro ⟨l, hl, hz⟩
    rcases List.mem_map.mp hl with ⟨p, hp, hpl⟩
    cases hpl
    exact ⟨p, hp, hz⟩
  · rintro ⟨p, hp, hz⟩
    exact ⟨rectList p, List.mem_map.mpr ⟨p, hp, rfl⟩, hz⟩

/-- Binary union of two product rectangles with cross exclusion. -/
theorem z7Packing_rectPair {d1 d2 : Nat}
    {p q : List (Z7Point d1) × List (Z7Point d2)}
    (hp : z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hq : z7Packing d1 q.1 ∧ z7Packing d2 q.2)
    (hcross : rectNonconflict p q) :
    z7Packing (d1 + d2) (rectList p ++ rectList q) := by
  apply z7Packing_append (z7Packing_product hp.1 hp.2).1 (z7Packing_product hq.1 hq.2).1
  exact hcross

/-- Pairwise-checked union of any finite list of product rectangles. -/
theorem z7Packing_rectUnion {d1 d2 : Nat}
    (pieces : List (List (Z7Point d1) × List (Z7Point d2)))
    (hpiece : ∀ p ∈ pieces, z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hcross : pieces.Pairwise rectNonconflict) :
    z7Packing (d1 + d2) (rectUnion pieces) := by
  revert hpiece hcross
  induction pieces with
  | nil =>
      intro _ _
      exact z7Packing_nil (d1 + d2)
  | cons p rest ih =>
      intro hpiece hcross
      rw [List.pairwise_cons] at hcross
      have hp : z7Packing d1 p.1 ∧ z7Packing d2 p.2 := hpiece p (by simp)
      have hhead : z7Packing (d1 + d2) (rectList p) :=
        (z7Packing_product hp.1 hp.2).1
      have htail : z7Packing (d1 + d2) (rectUnion rest) := by
        apply ih
        · intro q hq
          exact hpiece q (by simp [hq])
        · exact hcross.2
      have hunion : rectUnion (p :: rest) = rectList p ++ rectUnion rest := by
        simp [rectUnion]
      rw [hunion]
      apply z7Packing_append hhead htail
      intro x hx y hy
      rcases (mem_rectUnion).mp hy with ⟨q, hq, hyq⟩
      exact hcross.1 q hq x hx y hyq

/-! ## Base + extras corollary -/

theorem z7Packing_base_add_extras {d : Nat} {Base Extras : List (Z7Point d)}
    (hBase : z7Packing d Base) (hExtras : z7Packing d Extras)
    (hcross : ∀ b ∈ Base, ∀ e ∈ Extras, ¬ z7Conflict d b e) :
    z7Packing d (Base ++ Extras) :=
  z7Packing_append hBase hExtras hcross

/-- Append a single checked extra point. -/
theorem z7Packing_snoc {d : Nat} {S : List (Z7Point d)} (hS : z7Packing d S)
    {e : Z7Point d} (he : ∀ s ∈ S, ¬ z7Conflict d s e) :
    z7Packing d (S ++ [e]) := by
  apply z7Packing_append hS (z7Packing_singleton e)
  intro s hs t ht
  have ht' : t = e := by simpa using ht
  subst ht'
  exact he s hs

/-! ## Shifted product (translation of the second factor) -/

/-- Coordinatewise addition modulo 7 on `Z7Point d`. -/
def z7Translate {d : Nat} (t x : Z7Point d) : Z7Point d :=
  fun i => ⟨((x i).val + (t i).val) % 7, Nat.mod_lt _ (by decide)⟩

theorem cyc7_translate : ∀ a b t : Fin 7,
    cyc 7 ((a.val + t.val) % 7) ((b.val + t.val) % 7) = cyc 7 a.val b.val := by
  decide

theorem addMod7_left_cancel (a b t : Fin 7)
    (h : (a.val + t.val) % 7 = (b.val + t.val) % 7) : a = b := by
  revert a b t
  decide

theorem z7Conflict_translate_iff {d : Nat} (t x y : Z7Point d) :
    z7Conflict d (z7Translate t x) (z7Translate t y) ↔ z7Conflict d x y := by
  constructor
  · intro h i
    have hi := h i
    have hcy := cyc7_translate (x i) (y i) (t i)
    simp only [z7Translate] at hi
    rw [hcy] at hi
    exact hi
  · intro h i
    have hcy := cyc7_translate (x i) (y i) (t i)
    simp only [z7Translate]
    rw [hcy]
    exact h i

theorem z7Translate_inj {d : Nat} (t : Z7Point d) :
    ∀ x y : Z7Point d, z7Translate t x = z7Translate t y → x = y := by
  intro x y h
  funext i
  apply addMod7_left_cancel (x i) (y i) (t i)
  have hi := congrFun h i
  have hval := congrArg Fin.val hi
  simpa [z7Translate] using hval

theorem z7Packing_translate {d : Nat} (t : Z7Point d) {S : List (Z7Point d)}
    (hS : z7Packing d S) : z7Packing d (S.map (z7Translate t)) := by
  constructor
  · exact nodup_map_of_injOn (fun x _ y _ hxy => z7Translate_inj t x y hxy) hS.1
  · intro x hx y hy hxy hc
    rcases List.mem_map.mp hx with ⟨a, ha, rfl⟩
    rcases List.mem_map.mp hy with ⟨b, hb, rfl⟩
    have hab : a ≠ b := fun h => hxy (by rw [h])
    exact hS.2 a ha b hb hab ((z7Conflict_translate_iff t a b).mp hc)

/-- `S × (T + t)` in dimension `d1 + d2`: the second factor is translated by `t`. -/
def shiftedProdList {d1 d2 : Nat} (t : Z7Point d2)
    (S : List (Z7Point d1)) (T : List (Z7Point d2)) : List (Z7Point (d1 + d2)) :=
  prodList S (T.map (z7Translate t))

theorem z7Packing_shiftedProduct {d1 d2 : Nat} (t : Z7Point d2)
    {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : z7Packing d1 S) (hT : z7Packing d2 T) :
    z7Packing (d1 + d2) (shiftedProdList t S T) ∧
      (shiftedProdList t S T).length = S.length * T.length := by
  have hT' : z7Packing d2 (T.map (z7Translate t)) := z7Packing_translate t hT
  have hprod := z7Packing_product hS hT'
  constructor
  · exact hprod.1
  · rw [shiftedProdList, hprod.2, List.length_map]

end Pod5Comp


namespace QdP5W08

abbrev Z5 := Pod5Comp.Z7Point 5

theorem cyc7_eq (a b : Fin 7) :
    QdP5W03.p5Cyc 7 a.val b.val = Pod5Comp.cyc 7 a.val b.val := by
  revert a b
  decide

theorem conflict_iff_comp (d : Nat) (x y : Fin d → Fin 7) :
    QdP5W03.p5Z7Conflict d x y ↔ Pod5Comp.z7Conflict d x y := by
  unfold QdP5W03.p5Z7Conflict Pod5Comp.z7Conflict
  constructor
  · intro h i
    have hi := h i
    rw [cyc7_eq (x i) (y i)] at hi
    exact hi
  · intro h i
    have hi := h i
    rw [← cyc7_eq (x i) (y i)] at hi
    exact hi

theorem packing_of_w03 {d : Nat} {S : List (Fin d → Fin 7)}
    (h : QdP5W03.p5Z7Packing d S) : Pod5Comp.z7Packing d S := by
  refine ⟨h.1, ?_⟩
  intro x hx y hy hne hc
  exact h.2 x hx y hy hne ((conflict_iff_comp d x y).mpr hc)

def sH0 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 3 4 2,
    QdP5W03.p5Pt5 0 2 0 2 0,
    QdP5W03.p5Pt5 0 3 3 1 1,
    QdP5W03.p5Pt5 0 5 1 2 3,
    QdP5W03.p5Pt5 0 6 0 5 1,
    QdP5W03.p5Pt5 0 6 4 1 4,
    QdP5W03.p5Pt5 1 1 0 3 3,
    QdP5W03.p5Pt5 1 2 3 2 4,
    QdP5W03.p5Pt5 1 2 6 6 1,
    QdP5W03.p5Pt5 1 3 2 5 2,
    QdP5W03.p5Pt5 1 5 0 6 4,
    QdP5W03.p5Pt5 1 6 3 5 5,
    QdP5W03.p5Pt5 2 1 6 0 4,
    QdP5W03.p5Pt5 2 2 2 6 5,
    QdP5W03.p5Pt5 2 5 2 1 6,
    QdP5W03.p5Pt5 2 6 5 0 0,
    QdP5W03.p5Pt5 3 1 1 2 6,
    QdP5W03.p5Pt5 3 2 4 1 0,
    QdP5W03.p5Pt5 3 4 2 2 2,
    QdP5W03.p5Pt5 3 5 1 5 0,
    QdP5W03.p5Pt5 3 5 5 1 3,
    QdP5W03.p5Pt5 3 6 4 4 1,
    QdP5W03.p5Pt5 4 0 1 3 2,
    QdP5W03.p5Pt5 4 1 0 6 0,
    QdP5W03.p5Pt5 4 1 4 2 3,
    QdP5W03.p5Pt5 4 2 3 5 1,
    QdP5W03.p5Pt5 4 4 1 6 3,
    QdP5W03.p5Pt5 4 5 4 5 4,
    QdP5W03.p5Pt5 5 0 0 0 3,
    QdP5W03.p5Pt5 5 1 3 6 4,
    QdP5W03.p5Pt5 6 0 4 0 1,
    QdP5W03.p5Pt5 6 6 1 1 0
  ]
def sF0 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 6 3,
    QdP5W03.p5Pt5 0 0 1 5 5,
    QdP5W03.p5Pt5 0 0 2 5 0,
    QdP5W03.p5Pt5 0 0 3 3 4,
    QdP5W03.p5Pt5 0 0 3 4 2,
    QdP5W03.p5Pt5 0 0 4 3 6,
    QdP5W03.p5Pt5 0 0 5 2 1,
    QdP5W03.p5Pt5 0 0 6 0 1,
    QdP5W03.p5Pt5 0 1 0 0 5,
    QdP5W03.p5Pt5 0 1 1 0 0,
    QdP5W03.p5Pt5 0 1 2 6 2,
    QdP5W03.p5Pt5 0 1 3 5 4,
    QdP5W03.p5Pt5 0 1 4 5 6,
    QdP5W03.p5Pt5 0 1 5 4 1,
    QdP5W03.p5Pt5 0 1 6 1 3,
    QdP5W03.p5Pt5 0 2 0 2 0,
    QdP5W03.p5Pt5 0 2 1 1 2,
    QdP5W03.p5Pt5 0 2 2 0 4,
    QdP5W03.p5Pt5 0 2 3 0 6,
    QdP5W03.p5Pt5 0 2 4 6 1,
    QdP5W03.p5Pt5 0 2 5 3 3,
    QdP5W03.p5Pt5 0 2 5 5 3,
    QdP5W03.p5Pt5 0 2 6 2 5,
    QdP5W03.p5Pt5 0 3 0 3 2,
    QdP5W03.p5Pt5 0 3 0 4 0,
    QdP5W03.p5Pt5 0 3 1 2 4,
    QdP5W03.p5Pt5 0 3 2 2 6,
    QdP5W03.p5Pt5 0 3 3 1 1,
    QdP5W03.p5Pt5 0 3 4 0 3,
    QdP5W03.p5Pt5 0 3 5 6 5,
    QdP5W03.p5Pt5 0 3 6 4 5,
    QdP5W03.p5Pt5 0 4 0 2 6,
    QdP5W03.p5Pt5 0 4 0 5 2,
    QdP5W03.p5Pt5 0 4 1 1 1,
    QdP5W03.p5Pt5 0 4 2 0 3,
    QdP5W03.p5Pt5 0 4 3 6 5,
    QdP5W03.p5Pt5 0 4 4 6 0,
    QdP5W03.p5Pt5 0 4 5 5 2,
    QdP5W03.p5Pt5 0 4 6 2 4,
    QdP5W03.p5Pt5 0 4 6 6 0,
    QdP5W03.p5Pt5 0 5 0 3 1,
    QdP5W03.p5Pt5 0 5 0 4 6,
    QdP5W03.p5Pt5 0 5 1 2 3,
    QdP5W03.p5Pt5 0 5 2 2 5,
    QdP5W03.p5Pt5 0 5 3 1 0,
    QdP5W03.p5Pt5 0 5 4 0 2,
    QdP5W03.p5Pt5 0 5 5 6 4,
    QdP5W03.p5Pt5 0 5 6 4 4,
    QdP5W03.p5Pt5 0 6 0 5 1,
    QdP5W03.p5Pt5 0 6 1 4 3,
    QdP5W03.p5Pt5 0 6 2 3 0,
    QdP5W03.p5Pt5 0 6 3 2 2,
    QdP5W03.p5Pt5 0 6 4 1 4,
    QdP5W03.p5Pt5 0 6 5 1 6,
    QdP5W03.p5Pt5 0 6 6 6 6,
    QdP5W03.p5Pt5 1 0 0 2 1,
    QdP5W03.p5Pt5 1 0 1 1 3,
    QdP5W03.p5Pt5 1 0 2 0 5,
    QdP5W03.p5Pt5 1 0 3 0 0,
    QdP5W03.p5Pt5 1 0 4 6 2,
    QdP5W03.p5Pt5 1 0 5 3 4,
    QdP5W03.p5Pt5 1 0 5 5 4,
    QdP5W03.p5Pt5 1 0 6 3 6,
    QdP5W03.p5Pt5 1 1 0 3 3,
    QdP5W03.p5Pt5 1 1 0 4 1,
    QdP5W03.p5Pt5 1 1 1 2 5,
    QdP5W03.p5Pt5 1 1 2 2 0,
    QdP5W03.p5Pt5 1 1 3 1 2,
    QdP5W03.p5Pt5 1 1 4 0 4,
    QdP5W03.p5Pt5 1 1 5 0 6,
    QdP5W03.p5Pt5 1 1 6 5 6,
    QdP5W03.p5Pt5 1 2 0 5 3,
    QdP5W03.p5Pt5 1 2 1 4 5,
    QdP5W03.p5Pt5 1 2 2 3 2,
    QdP5W03.p5Pt5 1 2 2 4 0,
    QdP5W03.p5Pt5 1 2 3 2 4,
    QdP5W03.p5Pt5 1 2 4 2 6,
    QdP5W03.p5Pt5 1 2 5 1 1,
    QdP5W03.p5Pt5 1 2 6 6 1,
    QdP5W03.p5Pt5 1 3 0 6 5,
    QdP5W03.p5Pt5 1 3 1 6 0,
    QdP5W03.p5Pt5 1 3 2 5 2,
    QdP5W03.p5Pt5 1 3 3 4 4,
    QdP5W03.p5Pt5 1 3 4 3 1,
    QdP5W03.p5Pt5 1 3 4 4 6,
    QdP5W03.p5Pt5 1 3 6 0 3,
    QdP5W03.p5Pt5 1 4 1 4 4,
    QdP5W03.p5Pt5 1 4 2 3 1,
    QdP5W03.p5Pt5 1 4 2 4 6,
    QdP5W03.p5Pt5 1 4 3 2 3,
    QdP5W03.p5Pt5 1 4 4 1 5,
    QdP5W03.p5Pt5 1 4 5 1 0,
    QdP5W03.p5Pt5 1 5 0 6 4,
    QdP5W03.p5Pt5 1 5 1 6 6,
    QdP5W03.p5Pt5 1 5 2 5 1,
    QdP5W03.p5Pt5 1 5 3 4 3,
    QdP5W03.p5Pt5 1 5 4 3 0,
    QdP5W03.p5Pt5 1 5 4 3 5,
    QdP5W03.p5Pt5 1 5 5 2 2,
    QdP5W03.p5Pt5 1 5 6 0 2,
    QdP5W03.p5Pt5 1 6 0 1 6,
    QdP5W03.p5Pt5 1 6 1 0 1,
    QdP5W03.p5Pt5 1 6 2 6 3,
    QdP5W03.p5Pt5 1 6 3 5 5,
    QdP5W03.p5Pt5 1 6 4 5 0,
    QdP5W03.p5Pt5 1 6 5 4 2,
    QdP5W03.p5Pt5 1 6 6 1 4,
    QdP5W03.p5Pt5 2 0 0 5 4,
    QdP5W03.p5Pt5 2 0 1 5 6,
    QdP5W03.p5Pt5 2 0 2 3 3,
    QdP5W03.p5Pt5 2 0 2 4 1,
    QdP5W03.p5Pt5 2 0 3 2 5,
    QdP5W03.p5Pt5 2 0 4 2 0,
    QdP5W03.p5Pt5 2 0 5 1 2,
    QdP5W03.p5Pt5 2 0 6 6 2,
    QdP5W03.p5Pt5 2 1 0 0 6,
    QdP5W03.p5Pt5 2 1 1 6 1,
    QdP5W03.p5Pt5 2 1 2 5 3,
    QdP5W03.p5Pt5 2 1 3 4 5,
    QdP5W03.p5Pt5 2 1 4 3 2,
    QdP5W03.p5Pt5 2 1 4 4 0,
    QdP5W03.p5Pt5 2 1 6 0 4,
    QdP5W03.p5Pt5 2 2 0 1 1,
    QdP5W03.p5Pt5 2 2 1 0 3,
    QdP5W03.p5Pt5 2 2 2 6 5,
    QdP5W03.p5Pt5 2 2 3 6 0,
    QdP5W03.p5Pt5 2 2 4 5 2,
    QdP5W03.p5Pt5 2 2 5 2 4,
    QdP5W03.p5Pt5 2 2 5 4 4,
    QdP5W03.p5Pt5 2 2 6 2 6,
    QdP5W03.p5Pt5 2 3 0 2 3,
    QdP5W03.p5Pt5 2 3 1 1 5,
    QdP5W03.p5Pt5 2 3 2 1 0,
    QdP5W03.p5Pt5 2 3 3 0 2,
    QdP5W03.p5Pt5 2 3 4 6 4,
    QdP5W03.p5Pt5 2 3 5 6 6,
    QdP5W03.p5Pt5 2 3 6 3 1,
    QdP5W03.p5Pt5 2 4 0 1 0,
    QdP5W03.p5Pt5 2 4 1 0 2,
    QdP5W03.p5Pt5 2 4 2 6 4,
    QdP5W03.p5Pt5 2 4 3 6 6,
    QdP5W03.p5Pt5 2 4 4 5 1,
    QdP5W03.p5Pt5 2 4 5 4 3,
    QdP5W03.p5Pt5 2 4 6 1 5,
    QdP5W03.p5Pt5 2 4 6 5 1,
    QdP5W03.p5Pt5 2 5 0 2 2,
    QdP5W03.p5Pt5 2 5 1 1 4,
    QdP5W03.p5Pt5 2 5 2 1 6,
    QdP5W03.p5Pt5 2 5 3 0 1,
    QdP5W03.p5Pt5 2 5 4 6 3,
    QdP5W03.p5Pt5 2 5 5 5 5,
    QdP5W03.p5Pt5 2 5 6 3 0,
    QdP5W03.p5Pt5 2 6 0 3 4,
    QdP5W03.p5Pt5 2 6 0 4 2,
    QdP5W03.p5Pt5 2 6 1 3 6,
    QdP5W03.p5Pt5 2 6 2 2 1,
    QdP5W03.p5Pt5 2 6 3 1 3,
    QdP5W03.p5Pt5 2 6 4 0 5,
    QdP5W03.p5Pt5 2 6 5 0 0,
    QdP5W03.p5Pt5 2 6 6 5 0,
    QdP5W03.p5Pt5 3 0 0 1 2,
    QdP5W03.p5Pt5 3 0 1 0 4,
    QdP5W03.p5Pt5 3 0 2 0 6,
    QdP5W03.p5Pt5 3 0 3 6 1,
    QdP5W03.p5Pt5 3 0 4 5 3,
    QdP5W03.p5Pt5 3 0 5 4 5,
    QdP5W03.p5Pt5 3 0 6 2 0,
    QdP5W03.p5Pt5 3 1 0 2 4,
    QdP5W03.p5Pt5 3 1 1 2 6,
    QdP5W03.p5Pt5 3 1 2 1 1,
    QdP5W03.p5Pt5 3 1 3 0 3,
    QdP5W03.p5Pt5 3 1 4 6 5,
    QdP5W03.p5Pt5 3 1 5 6 0,
    QdP5W03.p5Pt5 3 1 6 3 2,
    QdP5W03.p5Pt5 3 2 0 4 4,
    QdP5W03.p5Pt5 3 2 0 4 6,
    QdP5W03.p5Pt5 3 2 1 3 1,
    QdP5W03.p5Pt5 3 2 2 2 3,
    QdP5W03.p5Pt5 3 2 3 1 5,
    QdP5W03.p5Pt5 3 2 4 1 0,
    QdP5W03.p5Pt5 3 2 5 0 2,
    QdP5W03.p5Pt5 3 2 6 5 2,
    QdP5W03.p5Pt5 3 3 0 6 6,
    QdP5W03.p5Pt5 3 3 1 5 1,
    QdP5W03.p5Pt5 3 3 2 3 5,
    QdP5W03.p5Pt5 3 3 2 4 3,
    QdP5W03.p5Pt5 3 3 3 3 0,
    QdP5W03.p5Pt5 3 3 4 2 2,
    QdP5W03.p5Pt5 3 3 6 6 4,
    QdP5W03.p5Pt5 3 4 0 3 5,
    QdP5W03.p5Pt5 3 4 0 4 3,
    QdP5W03.p5Pt5 3 4 1 3 0,
    QdP5W03.p5Pt5 3 4 2 2 2,
    QdP5W03.p5Pt5 3 4 3 1 4,
    QdP5W03.p5Pt5 3 4 4 1 6,
    QdP5W03.p5Pt5 3 4 5 0 1,
    QdP5W03.p5Pt5 3 5 0 5 5,
    QdP5W03.p5Pt5 3 5 1 5 0,
    QdP5W03.p5Pt5 3 5 2 3 4,
    QdP5W03.p5Pt5 3 5 2 4 2,
    QdP5W03.p5Pt5 3 5 3 3 6,
    QdP5W03.p5Pt5 3 5 4 2 1,
    QdP5W03.p5Pt5 3 5 5 1 3,
    QdP5W03.p5Pt5 3 5 6 6 3,
    QdP5W03.p5Pt5 3 6 0 0 0,
    QdP5W03.p5Pt5 3 6 1 6 2,
    QdP5W03.p5Pt5 3 6 2 5 4,
    QdP5W03.p5Pt5 3 6 3 5 6,
    QdP5W03.p5Pt5 3 6 4 3 3,
    QdP5W03.p5Pt5 3 6 4 4 1,
    QdP5W03.p5Pt5 3 6 5 2 5,
    QdP5W03.p5Pt5 3 6 6 0 5,
    QdP5W03.p5Pt5 4 0 0 4 0,
    QdP5W03.p5Pt5 4 0 0 4 5,
    QdP5W03.p5Pt5 4 0 1 3 2,
    QdP5W03.p5Pt5 4 0 2 2 4,
    QdP5W03.p5Pt5 4 0 3 2 6,
    QdP5W03.p5Pt5 4 0 4 1 1,
    QdP5W03.p5Pt5 4 0 5 0 3,
    QdP5W03.p5Pt5 4 0 6 5 3,
    QdP5W03.p5Pt5 4 1 0 6 0,
    QdP5W03.p5Pt5 4 1 1 5 2,
    QdP5W03.p5Pt5 4 1 2 4 4,
    QdP5W03.p5Pt5 4 1 2 4 6,
    QdP5W03.p5Pt5 4 1 3 3 1,
    QdP5W03.p5Pt5 4 1 4 2 3,
    QdP5W03.p5Pt5 4 1 5 1 5,
    QdP5W03.p5Pt5 4 1 6 6 5,
    QdP5W03.p5Pt5 4 2 0 0 2,
    QdP5W03.p5Pt5 4 2 1 6 4,
    QdP5W03.p5Pt5 4 2 2 6 6,
    QdP5W03.p5Pt5 4 2 3 5 1,
    QdP5W03.p5Pt5 4 2 4 3 5,
    QdP5W03.p5Pt5 4 2 4 4 3,
    QdP5W03.p5Pt5 4 2 5 3 0,
    QdP5W03.p5Pt5 4 2 6 1 0,
    QdP5W03.p5Pt5 4 3 0 1 4,
    QdP5W03.p5Pt5 4 3 1 1 6,
    QdP5W03.p5Pt5 4 3 2 0 1,
    QdP5W03.p5Pt5 4 3 3 6 3,
    QdP5W03.p5Pt5 4 3 4 5 5,
    QdP5W03.p5Pt5 4 3 5 1 4,
    QdP5W03.p5Pt5 4 3 5 5 0,
    QdP5W03.p5Pt5 4 3 6 2 2,
    QdP5W03.p5Pt5 4 4 0 0 1,
    QdP5W03.p5Pt5 4 4 1 6 3,
    QdP5W03.p5Pt5 4 4 2 5 5,
    QdP5W03.p5Pt5 4 4 3 5 0,
    QdP5W03.p5Pt5 4 4 4 3 4,
    QdP5W03.p5Pt5 4 4 4 4 2,
    QdP5W03.p5Pt5 4 4 5 3 6,
    QdP5W03.p5Pt5 4 4 6 1 6,
    QdP5W03.p5Pt5 4 5 0 1 3,
    QdP5W03.p5Pt5 4 5 1 0 5,
    QdP5W03.p5Pt5 4 5 2 0 0,
    QdP5W03.p5Pt5 4 5 3 6 2,
    QdP5W03.p5Pt5 4 5 4 5 4,
    QdP5W03.p5Pt5 4 5 5 5 6,
    QdP5W03.p5Pt5 4 5 6 2 1,
    QdP5W03.p5Pt5 4 5 6 4 1,
    QdP5W03.p5Pt5 4 6 0 2 5,
    QdP5W03.p5Pt5 4 6 1 2 0,
    QdP5W03.p5Pt5 4 6 2 1 2,
    QdP5W03.p5Pt5 4 6 3 0 4,
    QdP5W03.p5Pt5 4 6 4 0 6,
    QdP5W03.p5Pt5 4 6 5 6 1,
    QdP5W03.p5Pt5 4 6 6 3 3,
    QdP5W03.p5Pt5 5 0 0 0 3,
    QdP5W03.p5Pt5 5 0 1 6 5,
    QdP5W03.p5Pt5 5 0 2 6 0,
    QdP5W03.p5Pt5 5 0 3 5 2,
    QdP5W03.p5Pt5 5 0 4 4 4,
    QdP5W03.p5Pt5 5 0 5 3 1,
    QdP5W03.p5Pt5 5 0 6 1 1,
    QdP5W03.p5Pt5 5 1 0 1 5,
    QdP5W03.p5Pt5 5 1 1 1 0,
    QdP5W03.p5Pt5 5 1 2 0 2,
    QdP5W03.p5Pt5 5 1 3 6 4,
    QdP5W03.p5Pt5 5 1 4 5 6,
    QdP5W03.p5Pt5 5 1 5 5 1,
    QdP5W03.p5Pt5 5 1 6 2 3,
    QdP5W03.p5Pt5 5 2 0 3 0,
    QdP5W03.p5Pt5 5 2 1 2 2,
    QdP5W03.p5Pt5 5 2 2 1 4,
    QdP5W03.p5Pt5 5 2 4 0 0,
    QdP5W03.p5Pt5 5 2 5 6 3,
    QdP5W03.p5Pt5 5 2 6 3 5,
    QdP5W03.p5Pt5 5 2 6 4 3,
    QdP5W03.p5Pt5 5 3 0 5 0,
    QdP5W03.p5Pt5 5 3 1 3 4,
    QdP5W03.p5Pt5 5 3 1 4 2,
    QdP5W03.p5Pt5 5 3 3 2 0,
    QdP5W03.p5Pt5 5 3 4 1 2,
    QdP5W03.p5Pt5 5 3 6 5 5,
    QdP5W03.p5Pt5 5 4 0 3 6,
    QdP5W03.p5Pt5 5 4 1 2 1,
    QdP5W03.p5Pt5 5 4 2 1 3,
    QdP5W03.p5Pt5 5 4 3 0 5,
    QdP5W03.p5Pt5 5 4 4 0 0,
    QdP5W03.p5Pt5 5 4 5 6 2,
    QdP5W03.p5Pt5 5 4 6 3 4,
    QdP5W03.p5Pt5 5 5 0 5 6,
    QdP5W03.p5Pt5 5 5 1 3 3,
    QdP5W03.p5Pt5 5 5 1 4 1,
    QdP5W03.p5Pt5 5 5 2 2 5,
    QdP5W03.p5Pt5 5 5 3 2 0,
    QdP5W03.p5Pt5 5 5 4 1 2,
    QdP5W03.p5Pt5 5 5 5 0 4,
    QdP5W03.p5Pt5 5 5 6 5 4,
    QdP5W03.p5Pt5 5 6 0 6 1,
    QdP5W03.p5Pt5 5 6 1 5 3,
    QdP5W03.p5Pt5 5 6 2 4 5,
    QdP5W03.p5Pt5 5 6 3 3 2,
    QdP5W03.p5Pt5 5 6 3 4 0,
    QdP5W03.p5Pt5 5 6 4 2 4,
    QdP5W03.p5Pt5 5 6 5 2 6,
    QdP5W03.p5Pt5 5 6 6 0 6,
    QdP5W03.p5Pt5 6 0 0 3 0,
    QdP5W03.p5Pt5 6 0 1 2 2,
    QdP5W03.p5Pt5 6 0 2 1 4,
    QdP5W03.p5Pt5 6 0 3 1 6,
    QdP5W03.p5Pt5 6 0 4 0 1,
    QdP5W03.p5Pt5 6 0 5 6 3,
    QdP5W03.p5Pt5 6 0 6 4 3,
    QdP5W03.p5Pt5 6 0 6 4 5,
    QdP5W03.p5Pt5 6 1 0 5 0,
    QdP5W03.p5Pt5 6 1 1 3 4,
    QdP5W03.p5Pt5 6 1 1 4 2,
    QdP5W03.p5Pt5 6 1 2 3 6,
    QdP5W03.p5Pt5 6 1 3 2 1,
    QdP5W03.p5Pt5 6 1 4 1 3,
    QdP5W03.p5Pt5 6 1 5 0 5,
    QdP5W03.p5Pt5 6 2 0 6 2,
    QdP5W03.p5Pt5 6 2 1 5 4,
    QdP5W03.p5Pt5 6 2 2 5 6,
    QdP5W03.p5Pt5 6 2 3 3 3,
    QdP5W03.p5Pt5 6 2 3 4 1,
    QdP5W03.p5Pt5 6 2 4 2 5,
    QdP5W03.p5Pt5 6 2 5 2 0,
    QdP5W03.p5Pt5 6 2 6 0 0,
    QdP5W03.p5Pt5 6 3 0 0 4,
    QdP5W03.p5Pt5 6 3 1 0 6,
    QdP5W03.p5Pt5 6 3 2 6 1,
    QdP5W03.p5Pt5 6 3 3 5 3,
    QdP5W03.p5Pt5 6 3 4 4 5,
    QdP5W03.p5Pt5 6 3 5 4 0,
    QdP5W03.p5Pt5 6 3 6 1 2,
    QdP5W03.p5Pt5 6 4 1 5 4,
    QdP5W03.p5Pt5 6 4 3 3 2,
    QdP5W03.p5Pt5 6 4 3 4 0,
    QdP5W03.p5Pt5 6 4 4 2 4,
    QdP5W03.p5Pt5 6 4 5 2 6,
    QdP5W03.p5Pt5 6 4 5 3 2,
    QdP5W03.p5Pt5 6 5 0 0 3,
    QdP5W03.p5Pt5 6 5 1 0 5,
    QdP5W03.p5Pt5 6 5 2 6 0,
    QdP5W03.p5Pt5 6 5 3 5 2,
    QdP5W03.p5Pt5 6 5 4 4 4,
    QdP5W03.p5Pt5 6 5 5 4 6,
    QdP5W03.p5Pt5 6 5 6 1 1,
    QdP5W03.p5Pt5 6 6 0 2 5,
    QdP5W03.p5Pt5 6 6 1 1 0,
    QdP5W03.p5Pt5 6 6 2 0 2,
    QdP5W03.p5Pt5 6 6 3 6 4,
    QdP5W03.p5Pt5 6 6 4 6 6,
    QdP5W03.p5Pt5 6 6 5 5 1,
    QdP5W03.p5Pt5 6 6 6 2 3
  ]

def sH1 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 6 3,
    QdP5W03.p5Pt5 0 0 1 5 5,
    QdP5W03.p5Pt5 0 0 2 5 0,
    QdP5W03.p5Pt5 0 0 3 3 4,
    QdP5W03.p5Pt5 0 0 4 3 6,
    QdP5W03.p5Pt5 0 0 5 2 1,
    QdP5W03.p5Pt5 0 0 6 0 1,
    QdP5W03.p5Pt5 0 1 0 0 5,
    QdP5W03.p5Pt5 0 1 1 0 0,
    QdP5W03.p5Pt5 0 1 2 6 2,
    QdP5W03.p5Pt5 0 1 3 5 4,
    QdP5W03.p5Pt5 0 1 4 5 6,
    QdP5W03.p5Pt5 0 1 5 4 1,
    QdP5W03.p5Pt5 0 1 6 1 3,
    QdP5W03.p5Pt5 0 2 1 1 2,
    QdP5W03.p5Pt5 0 2 2 0 4,
    QdP5W03.p5Pt5 0 2 3 0 6,
    QdP5W03.p5Pt5 0 2 4 6 1,
    QdP5W03.p5Pt5 0 2 5 3 3,
    QdP5W03.p5Pt5 0 2 5 5 3,
    QdP5W03.p5Pt5 0 2 6 2 5,
    QdP5W03.p5Pt5 0 3 0 3 2,
    QdP5W03.p5Pt5 0 3 0 4 0,
    QdP5W03.p5Pt5 0 3 1 2 4,
    QdP5W03.p5Pt5 0 3 2 2 6,
    QdP5W03.p5Pt5 0 3 4 0 3,
    QdP5W03.p5Pt5 0 3 6 4 5,
    QdP5W03.p5Pt5 0 4 0 2 6,
    QdP5W03.p5Pt5 0 4 0 5 2,
    QdP5W03.p5Pt5 0 4 1 1 1,
    QdP5W03.p5Pt5 0 4 2 0 3,
    QdP5W03.p5Pt5 0 4 3 6 5,
    QdP5W03.p5Pt5 0 4 4 6 0,
    QdP5W03.p5Pt5 0 4 5 5 2,
    QdP5W03.p5Pt5 0 4 6 2 4,
    QdP5W03.p5Pt5 0 4 6 6 0,
    QdP5W03.p5Pt5 0 5 0 3 1,
    QdP5W03.p5Pt5 0 5 0 4 6,
    QdP5W03.p5Pt5 0 5 2 2 5,
    QdP5W03.p5Pt5 0 5 3 1 0,
    QdP5W03.p5Pt5 0 5 4 0 2,
    QdP5W03.p5Pt5 0 5 5 6 4,
    QdP5W03.p5Pt5 0 5 6 4 4,
    QdP5W03.p5Pt5 0 6 1 4 3,
    QdP5W03.p5Pt5 0 6 2 3 0,
    QdP5W03.p5Pt5 0 6 3 2 2,
    QdP5W03.p5Pt5 0 6 5 1 6,
    QdP5W03.p5Pt5 0 6 6 6 6,
    QdP5W03.p5Pt5 1 0 0 2 1,
    QdP5W03.p5Pt5 1 0 1 1 3,
    QdP5W03.p5Pt5 1 0 2 0 5,
    QdP5W03.p5Pt5 1 0 3 0 0,
    QdP5W03.p5Pt5 1 0 4 6 2,
    QdP5W03.p5Pt5 1 0 5 3 4,
    QdP5W03.p5Pt5 1 0 5 5 4,
    QdP5W03.p5Pt5 1 0 6 3 6,
    QdP5W03.p5Pt5 1 1 0 4 1,
    QdP5W03.p5Pt5 1 1 1 2 5,
    QdP5W03.p5Pt5 1 1 2 2 0,
    QdP5W03.p5Pt5 1 1 3 1 2,
    QdP5W03.p5Pt5 1 1 4 0 4,
    QdP5W03.p5Pt5 1 1 5 0 6,
    QdP5W03.p5Pt5 1 1 6 5 6,
    QdP5W03.p5Pt5 1 2 0 5 3,
    QdP5W03.p5Pt5 1 2 1 4 5,
    QdP5W03.p5Pt5 1 2 2 3 2,
    QdP5W03.p5Pt5 1 2 2 4 0,
    QdP5W03.p5Pt5 1 2 4 2 6,
    QdP5W03.p5Pt5 1 2 5 1 1,
    QdP5W03.p5Pt5 1 3 0 6 5,
    QdP5W03.p5Pt5 1 3 1 6 0,
    QdP5W03.p5Pt5 1 3 3 4 4,
    QdP5W03.p5Pt5 1 3 4 3 1,
    QdP5W03.p5Pt5 1 3 6 0 3,
    QdP5W03.p5Pt5 1 4 1 4 4,
    QdP5W03.p5Pt5 1 4 2 3 1,
    QdP5W03.p5Pt5 1 4 2 4 6,
    QdP5W03.p5Pt5 1 4 3 2 3,
    QdP5W03.p5Pt5 1 4 4 1 5,
    QdP5W03.p5Pt5 1 4 5 1 0,
    QdP5W03.p5Pt5 1 5 1 6 6,
    QdP5W03.p5Pt5 1 5 2 5 1,
    QdP5W03.p5Pt5 1 5 3 4 3,
    QdP5W03.p5Pt5 1 5 4 3 0,
    QdP5W03.p5Pt5 1 5 4 3 5,
    QdP5W03.p5Pt5 1 5 5 2 2,
    QdP5W03.p5Pt5 1 5 6 0 2,
    QdP5W03.p5Pt5 1 6 0 1 6,
    QdP5W03.p5Pt5 1 6 1 0 1,
    QdP5W03.p5Pt5 1 6 2 6 3,
    QdP5W03.p5Pt5 1 6 4 5 0,
    QdP5W03.p5Pt5 1 6 5 4 2,
    QdP5W03.p5Pt5 1 6 6 1 4,
    QdP5W03.p5Pt5 2 0 0 5 4,
    QdP5W03.p5Pt5 2 0 1 5 6,
    QdP5W03.p5Pt5 2 0 2 3 3,
    QdP5W03.p5Pt5 2 0 2 4 1,
    QdP5W03.p5Pt5 2 0 3 2 5,
    QdP5W03.p5Pt5 2 0 4 2 0,
    QdP5W03.p5Pt5 2 0 5 1 2,
    QdP5W03.p5Pt5 2 0 6 6 2,
    QdP5W03.p5Pt5 2 1 0 0 6,
    QdP5W03.p5Pt5 2 1 1 6 1,
    QdP5W03.p5Pt5 2 1 2 5 3,
    QdP5W03.p5Pt5 2 1 3 4 5,
    QdP5W03.p5Pt5 2 1 4 3 2,
    QdP5W03.p5Pt5 2 1 4 4 0,
    QdP5W03.p5Pt5 2 2 0 1 1,
    QdP5W03.p5Pt5 2 2 1 0 3,
    QdP5W03.p5Pt5 2 2 3 6 0,
    QdP5W03.p5Pt5 2 2 4 5 2,
    QdP5W03.p5Pt5 2 2 5 2 4,
    QdP5W03.p5Pt5 2 2 5 4 4,
    QdP5W03.p5Pt5 2 2 6 2 6,
    QdP5W03.p5Pt5 2 3 0 2 3,
    QdP5W03.p5Pt5 2 3 1 1 5,
    QdP5W03.p5Pt5 2 3 2 1 0,
    QdP5W03.p5Pt5 2 3 3 0 2,
    QdP5W03.p5Pt5 2 3 4 6 4,
    QdP5W03.p5Pt5 2 3 5 6 6,
    QdP5W03.p5Pt5 2 3 6 3 1,
    QdP5W03.p5Pt5 2 4 0 1 0,
    QdP5W03.p5Pt5 2 4 1 0 2,
    QdP5W03.p5Pt5 2 4 2 6 4,
    QdP5W03.p5Pt5 2 4 3 6 6,
    QdP5W03.p5Pt5 2 4 4 5 1,
    QdP5W03.p5Pt5 2 4 5 4 3,
    QdP5W03.p5Pt5 2 4 6 1 5,
    QdP5W03.p5Pt5 2 4 6 5 1,
    QdP5W03.p5Pt5 2 5 0 2 2,
    QdP5W03.p5Pt5 2 5 1 1 4,
    QdP5W03.p5Pt5 2 5 3 0 1,
    QdP5W03.p5Pt5 2 5 4 6 3,
    QdP5W03.p5Pt5 2 5 5 5 5,
    QdP5W03.p5Pt5 2 5 6 3 0,
    QdP5W03.p5Pt5 2 6 0 3 4,
    QdP5W03.p5Pt5 2 6 0 4 2,
    QdP5W03.p5Pt5 2 6 1 3 6,
    QdP5W03.p5Pt5 2 6 2 2 1,
    QdP5W03.p5Pt5 2 6 3 1 3,
    QdP5W03.p5Pt5 2 6 4 0 5,
    QdP5W03.p5Pt5 2 6 6 5 0,
    QdP5W03.p5Pt5 3 0 0 1 2,
    QdP5W03.p5Pt5 3 0 1 0 4,
    QdP5W03.p5Pt5 3 0 2 0 6,
    QdP5W03.p5Pt5 3 0 3 6 1,
    QdP5W03.p5Pt5 3 0 4 5 3,
    QdP5W03.p5Pt5 3 0 5 4 5,
    QdP5W03.p5Pt5 3 0 6 2 0,
    QdP5W03.p5Pt5 3 1 0 2 4,
    QdP5W03.p5Pt5 3 1 2 1 1,
    QdP5W03.p5Pt5 3 1 3 0 3,
    QdP5W03.p5Pt5 3 1 4 6 5,
    QdP5W03.p5Pt5 3 1 5 6 0,
    QdP5W03.p5Pt5 3 1 6 3 2,
    QdP5W03.p5Pt5 3 2 0 4 4,
    QdP5W03.p5Pt5 3 2 0 4 6,
    QdP5W03.p5Pt5 3 2 1 3 1,
    QdP5W03.p5Pt5 3 2 2 2 3,
    QdP5W03.p5Pt5 3 2 3 1 5,
    QdP5W03.p5Pt5 3 2 5 0 2,
    QdP5W03.p5Pt5 3 2 6 5 2,
    QdP5W03.p5Pt5 3 3 0 6 6,
    QdP5W03.p5Pt5 3 3 1 5 1,
    QdP5W03.p5Pt5 3 3 2 3 5,
    QdP5W03.p5Pt5 3 3 2 4 3,
    QdP5W03.p5Pt5 3 3 3 3 0,
    QdP5W03.p5Pt5 3 3 4 2 2,
    QdP5W03.p5Pt5 3 3 6 6 4,
    QdP5W03.p5Pt5 3 4 0 4 3,
    QdP5W03.p5Pt5 3 4 1 3 0,
    QdP5W03.p5Pt5 3 4 3 1 4,
    QdP5W03.p5Pt5 3 4 4 1 6,
    QdP5W03.p5Pt5 3 4 5 0 1,
    QdP5W03.p5Pt5 3 5 0 5 5,
    QdP5W03.p5Pt5 3 5 2 3 4,
    QdP5W03.p5Pt5 3 5 2 4 2,
    QdP5W03.p5Pt5 3 5 3 3 6,
    QdP5W03.p5Pt5 3 5 4 2 1,
    QdP5W03.p5Pt5 3 5 6 6 3,
    QdP5W03.p5Pt5 3 6 0 0 0,
    QdP5W03.p5Pt5 3 6 1 6 2,
    QdP5W03.p5Pt5 3 6 2 5 4,
    QdP5W03.p5Pt5 3 6 3 5 6,
    QdP5W03.p5Pt5 3 6 4 3 3,
    QdP5W03.p5Pt5 3 6 5 2 5,
    QdP5W03.p5Pt5 3 6 6 0 5,
    QdP5W03.p5Pt5 4 0 0 4 0,
    QdP5W03.p5Pt5 4 0 0 4 5,
    QdP5W03.p5Pt5 4 0 2 2 4,
    QdP5W03.p5Pt5 4 0 3 2 6,
    QdP5W03.p5Pt5 4 0 4 1 1,
    QdP5W03.p5Pt5 4 0 5 0 3,
    QdP5W03.p5Pt5 4 0 6 5 3,
    QdP5W03.p5Pt5 4 1 1 5 2,
    QdP5W03.p5Pt5 4 1 2 4 4,
    QdP5W03.p5Pt5 4 1 2 4 6,
    QdP5W03.p5Pt5 4 1 3 3 1,
    QdP5W03.p5Pt5 4 1 5 1 5,
    QdP5W03.p5Pt5 4 1 6 6 5,
    QdP5W03.p5Pt5 4 2 0 0 2,
    QdP5W03.p5Pt5 4 2 1 6 4,
    QdP5W03.p5Pt5 4 2 2 6 6,
    QdP5W03.p5Pt5 4 2 4 3 5,
    QdP5W03.p5Pt5 4 2 4 4 3,
    QdP5W03.p5Pt5 4 2 5 3 0,
    QdP5W03.p5Pt5 4 2 6 1 0,
    QdP5W03.p5Pt5 4 3 0 1 4,
    QdP5W03.p5Pt5 4 3 1 1 6,
    QdP5W03.p5Pt5 4 3 2 0 1,
    QdP5W03.p5Pt5 4 3 3 6 3,
    QdP5W03.p5Pt5 4 3 4 5 5,
    QdP5W03.p5Pt5 4 3 5 1 4,
    QdP5W03.p5Pt5 4 3 5 5 0,
    QdP5W03.p5Pt5 4 3 6 2 2,
    QdP5W03.p5Pt5 4 4 0 0 1,
    QdP5W03.p5Pt5 4 4 2 5 5,
    QdP5W03.p5Pt5 4 4 3 5 0,
    QdP5W03.p5Pt5 4 4 4 3 4,
    QdP5W03.p5Pt5 4 4 4 4 2,
    QdP5W03.p5Pt5 4 4 5 3 6,
    QdP5W03.p5Pt5 4 5 0 1 3,
    QdP5W03.p5Pt5 4 5 1 0 5,
    QdP5W03.p5Pt5 4 5 2 0 0,
    QdP5W03.p5Pt5 4 5 3 6 2,
    QdP5W03.p5Pt5 4 5 5 5 6,
    QdP5W03.p5Pt5 4 5 6 2 1,
    QdP5W03.p5Pt5 4 5 6 4 1,
    QdP5W03.p5Pt5 4 6 0 2 5,
    QdP5W03.p5Pt5 4 6 1 2 0,
    QdP5W03.p5Pt5 4 6 2 1 2,
    QdP5W03.p5Pt5 4 6 3 0 4,
    QdP5W03.p5Pt5 4 6 4 0 6,
    QdP5W03.p5Pt5 4 6 5 6 1,
    QdP5W03.p5Pt5 4 6 6 3 3,
    QdP5W03.p5Pt5 5 0 1 6 5,
    QdP5W03.p5Pt5 5 0 2 6 0,
    QdP5W03.p5Pt5 5 0 3 5 2,
    QdP5W03.p5Pt5 5 0 4 4 4,
    QdP5W03.p5Pt5 5 0 5 3 1,
    QdP5W03.p5Pt5 5 0 6 1 1,
    QdP5W03.p5Pt5 5 1 0 1 5,
    QdP5W03.p5Pt5 5 1 1 1 0,
    QdP5W03.p5Pt5 5 1 2 0 2,
    QdP5W03.p5Pt5 5 1 4 5 6,
    QdP5W03.p5Pt5 5 1 5 5 1,
    QdP5W03.p5Pt5 5 1 6 2 3,
    QdP5W03.p5Pt5 5 2 0 3 0,
    QdP5W03.p5Pt5 5 2 1 2 2,
    QdP5W03.p5Pt5 5 2 2 1 4,
    QdP5W03.p5Pt5 5 2 4 0 0,
    QdP5W03.p5Pt5 5 2 5 6 3,
    QdP5W03.p5Pt5 5 2 6 3 5,
    QdP5W03.p5Pt5 5 2 6 4 3,
    QdP5W03.p5Pt5 5 3 0 5 0,
    QdP5W03.p5Pt5 5 3 1 4 2,
    QdP5W03.p5Pt5 5 3 3 2 0,
    QdP5W03.p5Pt5 5 3 4 1 2,
    QdP5W03.p5Pt5 5 3 6 5 5,
    QdP5W03.p5Pt5 5 4 0 3 6,
    QdP5W03.p5Pt5 5 4 1 2 1,
    QdP5W03.p5Pt5 5 4 2 1 3,
    QdP5W03.p5Pt5 5 4 3 0 5,
    QdP5W03.p5Pt5 5 4 4 0 0,
    QdP5W03.p5Pt5 5 4 5 6 2,
    QdP5W03.p5Pt5 5 4 6 3 4,
    QdP5W03.p5Pt5 5 5 0 5 6,
    QdP5W03.p5Pt5 5 5 1 3 3,
    QdP5W03.p5Pt5 5 5 1 4 1,
    QdP5W03.p5Pt5 5 5 2 2 5,
    QdP5W03.p5Pt5 5 5 3 2 0,
    QdP5W03.p5Pt5 5 5 4 1 2,
    QdP5W03.p5Pt5 5 5 5 0 4,
    QdP5W03.p5Pt5 5 5 6 5 4,
    QdP5W03.p5Pt5 5 6 0 6 1,
    QdP5W03.p5Pt5 5 6 1 5 3,
    QdP5W03.p5Pt5 5 6 2 4 5,
    QdP5W03.p5Pt5 5 6 3 3 2,
    QdP5W03.p5Pt5 5 6 3 4 0,
    QdP5W03.p5Pt5 5 6 4 2 4,
    QdP5W03.p5Pt5 5 6 5 2 6,
    QdP5W03.p5Pt5 5 6 6 0 6,
    QdP5W03.p5Pt5 6 0 0 3 0,
    QdP5W03.p5Pt5 6 0 1 2 2,
    QdP5W03.p5Pt5 6 0 2 1 4,
    QdP5W03.p5Pt5 6 0 3 1 6,
    QdP5W03.p5Pt5 6 0 5 6 3,
    QdP5W03.p5Pt5 6 0 6 4 3,
    QdP5W03.p5Pt5 6 1 0 5 0,
    QdP5W03.p5Pt5 6 1 1 3 4,
    QdP5W03.p5Pt5 6 1 1 4 2,
    QdP5W03.p5Pt5 6 1 2 3 6,
    QdP5W03.p5Pt5 6 1 3 2 1,
    QdP5W03.p5Pt5 6 1 4 1 3,
    QdP5W03.p5Pt5 6 1 5 0 5,
    QdP5W03.p5Pt5 6 2 0 6 2,
    QdP5W03.p5Pt5 6 2 1 5 4,
    QdP5W03.p5Pt5 6 2 2 5 6,
    QdP5W03.p5Pt5 6 2 3 3 3,
    QdP5W03.p5Pt5 6 2 3 4 1,
    QdP5W03.p5Pt5 6 2 4 2 5,
    QdP5W03.p5Pt5 6 2 5 2 0,
    QdP5W03.p5Pt5 6 2 6 0 0,
    QdP5W03.p5Pt5 6 3 0 0 4,
    QdP5W03.p5Pt5 6 3 1 0 6,
    QdP5W03.p5Pt5 6 3 2 6 1,
    QdP5W03.p5Pt5 6 3 3 5 3,
    QdP5W03.p5Pt5 6 3 4 4 5,
    QdP5W03.p5Pt5 6 3 5 4 0,
    QdP5W03.p5Pt5 6 3 6 1 2,
    QdP5W03.p5Pt5 6 4 1 5 4,
    QdP5W03.p5Pt5 6 4 3 3 2,
    QdP5W03.p5Pt5 6 4 4 2 4,
    QdP5W03.p5Pt5 6 4 5 2 6,
    QdP5W03.p5Pt5 6 5 0 0 3,
    QdP5W03.p5Pt5 6 5 1 0 5,
    QdP5W03.p5Pt5 6 5 2 6 0,
    QdP5W03.p5Pt5 6 5 3 5 2,
    QdP5W03.p5Pt5 6 5 4 4 4,
    QdP5W03.p5Pt5 6 5 5 4 6,
    QdP5W03.p5Pt5 6 5 6 1 1,
    QdP5W03.p5Pt5 6 6 0 2 5,
    QdP5W03.p5Pt5 6 6 2 0 2,
    QdP5W03.p5Pt5 6 6 3 6 4,
    QdP5W03.p5Pt5 6 6 4 6 6,
    QdP5W03.p5Pt5 6 6 5 5 1,
    QdP5W03.p5Pt5 6 6 6 2 3
  ]
def sF1 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 6 3,
    QdP5W03.p5Pt5 0 0 1 5 5,
    QdP5W03.p5Pt5 0 0 2 5 0,
    QdP5W03.p5Pt5 0 0 3 3 4,
    QdP5W03.p5Pt5 0 0 3 4 2,
    QdP5W03.p5Pt5 0 0 4 3 6,
    QdP5W03.p5Pt5 0 0 5 2 1,
    QdP5W03.p5Pt5 0 0 6 0 1,
    QdP5W03.p5Pt5 0 1 0 0 5,
    QdP5W03.p5Pt5 0 1 1 0 0,
    QdP5W03.p5Pt5 0 1 2 6 2,
    QdP5W03.p5Pt5 0 1 3 5 4,
    QdP5W03.p5Pt5 0 1 4 5 6,
    QdP5W03.p5Pt5 0 1 5 4 1,
    QdP5W03.p5Pt5 0 1 6 1 3,
    QdP5W03.p5Pt5 0 2 0 2 0,
    QdP5W03.p5Pt5 0 2 1 1 2,
    QdP5W03.p5Pt5 0 2 2 0 4,
    QdP5W03.p5Pt5 0 2 3 0 6,
    QdP5W03.p5Pt5 0 2 4 6 1,
    QdP5W03.p5Pt5 0 2 5 3 3,
    QdP5W03.p5Pt5 0 2 5 5 3,
    QdP5W03.p5Pt5 0 2 6 2 5,
    QdP5W03.p5Pt5 0 3 0 3 2,
    QdP5W03.p5Pt5 0 3 0 4 0,
    QdP5W03.p5Pt5 0 3 1 2 4,
    QdP5W03.p5Pt5 0 3 2 2 6,
    QdP5W03.p5Pt5 0 3 3 1 1,
    QdP5W03.p5Pt5 0 3 4 0 3,
    QdP5W03.p5Pt5 0 3 6 4 5,
    QdP5W03.p5Pt5 0 4 0 2 6,
    QdP5W03.p5Pt5 0 4 0 5 2,
    QdP5W03.p5Pt5 0 4 1 1 1,
    QdP5W03.p5Pt5 0 4 2 0 3,
    QdP5W03.p5Pt5 0 4 3 6 5,
    QdP5W03.p5Pt5 0 4 4 6 0,
    QdP5W03.p5Pt5 0 4 5 5 2,
    QdP5W03.p5Pt5 0 4 6 2 4,
    QdP5W03.p5Pt5 0 4 6 6 0,
    QdP5W03.p5Pt5 0 5 0 3 1,
    QdP5W03.p5Pt5 0 5 0 4 6,
    QdP5W03.p5Pt5 0 5 1 2 3,
    QdP5W03.p5Pt5 0 5 2 2 5,
    QdP5W03.p5Pt5 0 5 3 1 0,
    QdP5W03.p5Pt5 0 5 4 0 2,
    QdP5W03.p5Pt5 0 5 5 6 4,
    QdP5W03.p5Pt5 0 5 6 4 4,
    QdP5W03.p5Pt5 0 6 0 5 1,
    QdP5W03.p5Pt5 0 6 1 4 3,
    QdP5W03.p5Pt5 0 6 2 3 0,
    QdP5W03.p5Pt5 0 6 3 2 2,
    QdP5W03.p5Pt5 0 6 4 1 4,
    QdP5W03.p5Pt5 0 6 5 1 6,
    QdP5W03.p5Pt5 0 6 6 6 6,
    QdP5W03.p5Pt5 1 0 0 2 1,
    QdP5W03.p5Pt5 1 0 1 1 3,
    QdP5W03.p5Pt5 1 0 2 0 5,
    QdP5W03.p5Pt5 1 0 3 0 0,
    QdP5W03.p5Pt5 1 0 4 6 2,
    QdP5W03.p5Pt5 1 0 5 3 4,
    QdP5W03.p5Pt5 1 0 5 5 4,
    QdP5W03.p5Pt5 1 0 6 3 6,
    QdP5W03.p5Pt5 1 1 0 3 3,
    QdP5W03.p5Pt5 1 1 0 4 1,
    QdP5W03.p5Pt5 1 1 1 2 5,
    QdP5W03.p5Pt5 1 1 2 2 0,
    QdP5W03.p5Pt5 1 1 3 1 2,
    QdP5W03.p5Pt5 1 1 4 0 4,
    QdP5W03.p5Pt5 1 1 5 0 6,
    QdP5W03.p5Pt5 1 1 6 5 6,
    QdP5W03.p5Pt5 1 2 0 5 3,
    QdP5W03.p5Pt5 1 2 1 4 5,
    QdP5W03.p5Pt5 1 2 2 3 2,
    QdP5W03.p5Pt5 1 2 2 4 0,
    QdP5W03.p5Pt5 1 2 3 2 4,
    QdP5W03.p5Pt5 1 2 4 2 6,
    QdP5W03.p5Pt5 1 2 5 1 1,
    QdP5W03.p5Pt5 1 2 6 6 1,
    QdP5W03.p5Pt5 1 3 0 6 5,
    QdP5W03.p5Pt5 1 3 1 6 0,
    QdP5W03.p5Pt5 1 3 2 5 2,
    QdP5W03.p5Pt5 1 3 3 4 4,
    QdP5W03.p5Pt5 1 3 4 3 1,
    QdP5W03.p5Pt5 1 3 6 0 3,
    QdP5W03.p5Pt5 1 4 1 4 4,
    QdP5W03.p5Pt5 1 4 2 3 1,
    QdP5W03.p5Pt5 1 4 2 4 6,
    QdP5W03.p5Pt5 1 4 3 2 3,
    QdP5W03.p5Pt5 1 4 4 1 5,
    QdP5W03.p5Pt5 1 4 5 1 0,
    QdP5W03.p5Pt5 1 5 0 6 4,
    QdP5W03.p5Pt5 1 5 1 6 6,
    QdP5W03.p5Pt5 1 5 2 5 1,
    QdP5W03.p5Pt5 1 5 3 4 3,
    QdP5W03.p5Pt5 1 5 4 3 0,
    QdP5W03.p5Pt5 1 5 4 3 5,
    QdP5W03.p5Pt5 1 5 5 2 2,
    QdP5W03.p5Pt5 1 5 6 0 2,
    QdP5W03.p5Pt5 1 6 0 1 6,
    QdP5W03.p5Pt5 1 6 1 0 1,
    QdP5W03.p5Pt5 1 6 2 6 3,
    QdP5W03.p5Pt5 1 6 3 5 5,
    QdP5W03.p5Pt5 1 6 4 5 0,
    QdP5W03.p5Pt5 1 6 5 4 2,
    QdP5W03.p5Pt5 1 6 6 1 4,
    QdP5W03.p5Pt5 2 0 0 5 4,
    QdP5W03.p5Pt5 2 0 1 5 6,
    QdP5W03.p5Pt5 2 0 2 3 3,
    QdP5W03.p5Pt5 2 0 2 4 1,
    QdP5W03.p5Pt5 2 0 3 2 5,
    QdP5W03.p5Pt5 2 0 4 2 0,
    QdP5W03.p5Pt5 2 0 5 1 2,
    QdP5W03.p5Pt5 2 0 6 6 2,
    QdP5W03.p5Pt5 2 1 0 0 6,
    QdP5W03.p5Pt5 2 1 1 6 1,
    QdP5W03.p5Pt5 2 1 2 5 3,
    QdP5W03.p5Pt5 2 1 3 4 5,
    QdP5W03.p5Pt5 2 1 4 3 2,
    QdP5W03.p5Pt5 2 1 4 4 0,
    QdP5W03.p5Pt5 2 1 6 0 4,
    QdP5W03.p5Pt5 2 2 0 1 1,
    QdP5W03.p5Pt5 2 2 1 0 3,
    QdP5W03.p5Pt5 2 2 2 6 5,
    QdP5W03.p5Pt5 2 2 3 6 0,
    QdP5W03.p5Pt5 2 2 4 5 2,
    QdP5W03.p5Pt5 2 2 5 2 4,
    QdP5W03.p5Pt5 2 2 5 4 4,
    QdP5W03.p5Pt5 2 2 6 2 6,
    QdP5W03.p5Pt5 2 3 0 2 3,
    QdP5W03.p5Pt5 2 3 1 1 5,
    QdP5W03.p5Pt5 2 3 2 1 0,
    QdP5W03.p5Pt5 2 3 3 0 2,
    QdP5W03.p5Pt5 2 3 4 6 4,
    QdP5W03.p5Pt5 2 3 5 6 6,
    QdP5W03.p5Pt5 2 3 6 3 1,
    QdP5W03.p5Pt5 2 4 0 1 0,
    QdP5W03.p5Pt5 2 4 1 0 2,
    QdP5W03.p5Pt5 2 4 2 6 4,
    QdP5W03.p5Pt5 2 4 3 6 6,
    QdP5W03.p5Pt5 2 4 4 5 1,
    QdP5W03.p5Pt5 2 4 5 4 3,
    QdP5W03.p5Pt5 2 4 6 1 5,
    QdP5W03.p5Pt5 2 4 6 5 1,
    QdP5W03.p5Pt5 2 5 0 2 2,
    QdP5W03.p5Pt5 2 5 1 1 4,
    QdP5W03.p5Pt5 2 5 2 1 6,
    QdP5W03.p5Pt5 2 5 3 0 1,
    QdP5W03.p5Pt5 2 5 4 6 3,
    QdP5W03.p5Pt5 2 5 5 5 5,
    QdP5W03.p5Pt5 2 5 6 3 0,
    QdP5W03.p5Pt5 2 6 0 3 4,
    QdP5W03.p5Pt5 2 6 0 4 2,
    QdP5W03.p5Pt5 2 6 1 3 6,
    QdP5W03.p5Pt5 2 6 2 2 1,
    QdP5W03.p5Pt5 2 6 3 1 3,
    QdP5W03.p5Pt5 2 6 4 0 5,
    QdP5W03.p5Pt5 2 6 5 0 0,
    QdP5W03.p5Pt5 2 6 6 5 0,
    QdP5W03.p5Pt5 3 0 0 1 2,
    QdP5W03.p5Pt5 3 0 1 0 4,
    QdP5W03.p5Pt5 3 0 2 0 6,
    QdP5W03.p5Pt5 3 0 3 6 1,
    QdP5W03.p5Pt5 3 0 4 5 3,
    QdP5W03.p5Pt5 3 0 5 4 5,
    QdP5W03.p5Pt5 3 0 6 2 0,
    QdP5W03.p5Pt5 3 1 0 2 4,
    QdP5W03.p5Pt5 3 1 1 2 6,
    QdP5W03.p5Pt5 3 1 2 1 1,
    QdP5W03.p5Pt5 3 1 3 0 3,
    QdP5W03.p5Pt5 3 1 4 6 5,
    QdP5W03.p5Pt5 3 1 5 6 0,
    QdP5W03.p5Pt5 3 1 6 3 2,
    QdP5W03.p5Pt5 3 2 0 4 4,
    QdP5W03.p5Pt5 3 2 0 4 6,
    QdP5W03.p5Pt5 3 2 1 3 1,
    QdP5W03.p5Pt5 3 2 2 2 3,
    QdP5W03.p5Pt5 3 2 3 1 5,
    QdP5W03.p5Pt5 3 2 4 1 0,
    QdP5W03.p5Pt5 3 2 5 0 2,
    QdP5W03.p5Pt5 3 2 6 5 2,
    QdP5W03.p5Pt5 3 3 0 6 6,
    QdP5W03.p5Pt5 3 3 1 5 1,
    QdP5W03.p5Pt5 3 3 2 3 5,
    QdP5W03.p5Pt5 3 3 2 4 3,
    QdP5W03.p5Pt5 3 3 3 3 0,
    QdP5W03.p5Pt5 3 3 4 2 2,
    QdP5W03.p5Pt5 3 3 6 6 4,
    QdP5W03.p5Pt5 3 4 0 4 3,
    QdP5W03.p5Pt5 3 4 1 3 0,
    QdP5W03.p5Pt5 3 4 2 2 2,
    QdP5W03.p5Pt5 3 4 3 1 4,
    QdP5W03.p5Pt5 3 4 4 1 6,
    QdP5W03.p5Pt5 3 4 5 0 1,
    QdP5W03.p5Pt5 3 5 0 5 5,
    QdP5W03.p5Pt5 3 5 1 5 0,
    QdP5W03.p5Pt5 3 5 2 3 4,
    QdP5W03.p5Pt5 3 5 2 4 2,
    QdP5W03.p5Pt5 3 5 3 3 6,
    QdP5W03.p5Pt5 3 5 4 2 1,
    QdP5W03.p5Pt5 3 5 5 1 3,
    QdP5W03.p5Pt5 3 5 6 6 3,
    QdP5W03.p5Pt5 3 6 0 0 0,
    QdP5W03.p5Pt5 3 6 1 6 2,
    QdP5W03.p5Pt5 3 6 2 5 4,
    QdP5W03.p5Pt5 3 6 3 5 6,
    QdP5W03.p5Pt5 3 6 4 3 3,
    QdP5W03.p5Pt5 3 6 4 4 1,
    QdP5W03.p5Pt5 3 6 5 2 5,
    QdP5W03.p5Pt5 3 6 6 0 5,
    QdP5W03.p5Pt5 4 0 0 4 0,
    QdP5W03.p5Pt5 4 0 0 4 5,
    QdP5W03.p5Pt5 4 0 1 3 2,
    QdP5W03.p5Pt5 4 0 2 2 4,
    QdP5W03.p5Pt5 4 0 3 2 6,
    QdP5W03.p5Pt5 4 0 4 1 1,
    QdP5W03.p5Pt5 4 0 5 0 3,
    QdP5W03.p5Pt5 4 0 6 5 3,
    QdP5W03.p5Pt5 4 1 0 6 0,
    QdP5W03.p5Pt5 4 1 1 5 2,
    QdP5W03.p5Pt5 4 1 2 4 4,
    QdP5W03.p5Pt5 4 1 2 4 6,
    QdP5W03.p5Pt5 4 1 3 3 1,
    QdP5W03.p5Pt5 4 1 4 2 3,
    QdP5W03.p5Pt5 4 1 5 1 5,
    QdP5W03.p5Pt5 4 1 6 6 5,
    QdP5W03.p5Pt5 4 2 0 0 2,
    QdP5W03.p5Pt5 4 2 1 6 4,
    QdP5W03.p5Pt5 4 2 2 6 6,
    QdP5W03.p5Pt5 4 2 3 5 1,
    QdP5W03.p5Pt5 4 2 4 3 5,
    QdP5W03.p5Pt5 4 2 4 4 3,
    QdP5W03.p5Pt5 4 2 5 3 0,
    QdP5W03.p5Pt5 4 2 6 1 0,
    QdP5W03.p5Pt5 4 3 0 1 4,
    QdP5W03.p5Pt5 4 3 1 1 6,
    QdP5W03.p5Pt5 4 3 2 0 1,
    QdP5W03.p5Pt5 4 3 3 6 3,
    QdP5W03.p5Pt5 4 3 4 5 5,
    QdP5W03.p5Pt5 4 3 5 1 4,
    QdP5W03.p5Pt5 4 3 5 5 0,
    QdP5W03.p5Pt5 4 3 6 2 2,
    QdP5W03.p5Pt5 4 4 0 0 1,
    QdP5W03.p5Pt5 4 4 1 6 3,
    QdP5W03.p5Pt5 4 4 2 5 5,
    QdP5W03.p5Pt5 4 4 3 5 0,
    QdP5W03.p5Pt5 4 4 4 3 4,
    QdP5W03.p5Pt5 4 4 4 4 2,
    QdP5W03.p5Pt5 4 4 5 3 6,
    QdP5W03.p5Pt5 4 5 0 1 3,
    QdP5W03.p5Pt5 4 5 1 0 5,
    QdP5W03.p5Pt5 4 5 2 0 0,
    QdP5W03.p5Pt5 4 5 3 6 2,
    QdP5W03.p5Pt5 4 5 4 5 4,
    QdP5W03.p5Pt5 4 5 5 5 6,
    QdP5W03.p5Pt5 4 5 6 2 1,
    QdP5W03.p5Pt5 4 5 6 4 1,
    QdP5W03.p5Pt5 4 6 0 2 5,
    QdP5W03.p5Pt5 4 6 1 2 0,
    QdP5W03.p5Pt5 4 6 2 1 2,
    QdP5W03.p5Pt5 4 6 3 0 4,
    QdP5W03.p5Pt5 4 6 4 0 6,
    QdP5W03.p5Pt5 4 6 5 6 1,
    QdP5W03.p5Pt5 4 6 6 3 3,
    QdP5W03.p5Pt5 5 0 0 0 3,
    QdP5W03.p5Pt5 5 0 1 6 5,
    QdP5W03.p5Pt5 5 0 2 6 0,
    QdP5W03.p5Pt5 5 0 3 5 2,
    QdP5W03.p5Pt5 5 0 4 4 4,
    QdP5W03.p5Pt5 5 0 5 3 1,
    QdP5W03.p5Pt5 5 0 6 1 1,
    QdP5W03.p5Pt5 5 1 0 1 5,
    QdP5W03.p5Pt5 5 1 1 1 0,
    QdP5W03.p5Pt5 5 1 2 0 2,
    QdP5W03.p5Pt5 5 1 3 6 4,
    QdP5W03.p5Pt5 5 1 4 5 6,
    QdP5W03.p5Pt5 5 1 5 5 1,
    QdP5W03.p5Pt5 5 1 6 2 3,
    QdP5W03.p5Pt5 5 2 0 3 0,
    QdP5W03.p5Pt5 5 2 1 2 2,
    QdP5W03.p5Pt5 5 2 2 1 4,
    QdP5W03.p5Pt5 5 2 4 0 0,
    QdP5W03.p5Pt5 5 2 5 6 3,
    QdP5W03.p5Pt5 5 2 6 3 5,
    QdP5W03.p5Pt5 5 2 6 4 3,
    QdP5W03.p5Pt5 5 3 0 5 0,
    QdP5W03.p5Pt5 5 3 1 4 2,
    QdP5W03.p5Pt5 5 3 3 2 0,
    QdP5W03.p5Pt5 5 3 4 1 2,
    QdP5W03.p5Pt5 5 3 6 5 5,
    QdP5W03.p5Pt5 5 4 0 3 6,
    QdP5W03.p5Pt5 5 4 1 2 1,
    QdP5W03.p5Pt5 5 4 2 1 3,
    QdP5W03.p5Pt5 5 4 3 0 5,
    QdP5W03.p5Pt5 5 4 4 0 0,
    QdP5W03.p5Pt5 5 4 5 6 2,
    QdP5W03.p5Pt5 5 4 6 3 4,
    QdP5W03.p5Pt5 5 5 0 5 6,
    QdP5W03.p5Pt5 5 5 1 3 3,
    QdP5W03.p5Pt5 5 5 1 4 1,
    QdP5W03.p5Pt5 5 5 2 2 5,
    QdP5W03.p5Pt5 5 5 3 2 0,
    QdP5W03.p5Pt5 5 5 4 1 2,
    QdP5W03.p5Pt5 5 5 5 0 4,
    QdP5W03.p5Pt5 5 5 6 5 4,
    QdP5W03.p5Pt5 5 6 0 6 1,
    QdP5W03.p5Pt5 5 6 1 5 3,
    QdP5W03.p5Pt5 5 6 2 4 5,
    QdP5W03.p5Pt5 5 6 3 3 2,
    QdP5W03.p5Pt5 5 6 3 4 0,
    QdP5W03.p5Pt5 5 6 4 2 4,
    QdP5W03.p5Pt5 5 6 5 2 6,
    QdP5W03.p5Pt5 5 6 6 0 6,
    QdP5W03.p5Pt5 6 0 0 3 0,
    QdP5W03.p5Pt5 6 0 1 2 2,
    QdP5W03.p5Pt5 6 0 2 1 4,
    QdP5W03.p5Pt5 6 0 3 1 6,
    QdP5W03.p5Pt5 6 0 4 0 1,
    QdP5W03.p5Pt5 6 0 5 6 3,
    QdP5W03.p5Pt5 6 0 6 4 3,
    QdP5W03.p5Pt5 6 1 0 5 0,
    QdP5W03.p5Pt5 6 1 1 3 4,
    QdP5W03.p5Pt5 6 1 1 4 2,
    QdP5W03.p5Pt5 6 1 2 3 6,
    QdP5W03.p5Pt5 6 1 3 2 1,
    QdP5W03.p5Pt5 6 1 4 1 3,
    QdP5W03.p5Pt5 6 1 5 0 5,
    QdP5W03.p5Pt5 6 2 0 6 2,
    QdP5W03.p5Pt5 6 2 1 5 4,
    QdP5W03.p5Pt5 6 2 2 5 6,
    QdP5W03.p5Pt5 6 2 3 3 3,
    QdP5W03.p5Pt5 6 2 3 4 1,
    QdP5W03.p5Pt5 6 2 4 2 5,
    QdP5W03.p5Pt5 6 2 5 2 0,
    QdP5W03.p5Pt5 6 2 6 0 0,
    QdP5W03.p5Pt5 6 3 0 0 4,
    QdP5W03.p5Pt5 6 3 1 0 6,
    QdP5W03.p5Pt5 6 3 2 6 1,
    QdP5W03.p5Pt5 6 3 3 5 3,
    QdP5W03.p5Pt5 6 3 4 4 5,
    QdP5W03.p5Pt5 6 3 5 4 0,
    QdP5W03.p5Pt5 6 3 6 1 2,
    QdP5W03.p5Pt5 6 4 1 5 4,
    QdP5W03.p5Pt5 6 4 3 3 2,
    QdP5W03.p5Pt5 6 4 4 2 4,
    QdP5W03.p5Pt5 6 4 5 2 6,
    QdP5W03.p5Pt5 6 5 0 0 3,
    QdP5W03.p5Pt5 6 5 1 0 5,
    QdP5W03.p5Pt5 6 5 2 6 0,
    QdP5W03.p5Pt5 6 5 3 5 2,
    QdP5W03.p5Pt5 6 5 4 4 4,
    QdP5W03.p5Pt5 6 5 5 4 6,
    QdP5W03.p5Pt5 6 5 6 1 1,
    QdP5W03.p5Pt5 6 6 0 2 5,
    QdP5W03.p5Pt5 6 6 1 1 0,
    QdP5W03.p5Pt5 6 6 2 0 2,
    QdP5W03.p5Pt5 6 6 3 6 4,
    QdP5W03.p5Pt5 6 6 4 6 6,
    QdP5W03.p5Pt5 6 6 5 5 1,
    QdP5W03.p5Pt5 6 6 6 2 3
  ]

def sH2 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 3 5 6 5,
    QdP5W03.p5Pt5 1 3 4 4 6,
    QdP5W03.p5Pt5 6 4 3 4 0
  ]
def sF2 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 0 4,
    QdP5W03.p5Pt5 0 0 0 6 6,
    QdP5W03.p5Pt5 0 0 2 1 3,
    QdP5W03.p5Pt5 0 0 3 4 2,
    QdP5W03.p5Pt5 0 0 4 2 2,
    QdP5W03.p5Pt5 0 0 5 5 0,
    QdP5W03.p5Pt5 0 0 6 3 0,
    QdP5W03.p5Pt5 0 1 0 1 2,
    QdP5W03.p5Pt5 0 1 1 4 1,
    QdP5W03.p5Pt5 0 1 2 2 1,
    QdP5W03.p5Pt5 0 1 3 5 0,
    QdP5W03.p5Pt5 0 1 3 6 5,
    QdP5W03.p5Pt5 0 1 4 3 0,
    QdP5W03.p5Pt5 0 1 5 0 4,
    QdP5W03.p5Pt5 0 2 0 2 0,
    QdP5W03.p5Pt5 0 2 0 3 5,
    QdP5W03.p5Pt5 0 2 1 5 6,
    QdP5W03.p5Pt5 0 2 1 6 4,
    QdP5W03.p5Pt5 0 2 2 3 6,
    QdP5W03.p5Pt5 0 2 2 4 4,
    QdP5W03.p5Pt5 0 2 3 0 3,
    QdP5W03.p5Pt5 0 2 5 1 2,
    QdP5W03.p5Pt5 0 2 6 4 0,
    QdP5W03.p5Pt5 0 2 6 5 5,
    QdP5W03.p5Pt5 0 3 0 4 3,
    QdP5W03.p5Pt5 0 3 1 0 2,
    QdP5W03.p5Pt5 0 3 3 1 1,
    QdP5W03.p5Pt5 0 3 4 4 0,
    QdP5W03.p5Pt5 0 3 4 5 5,
    QdP5W03.p5Pt5 0 3 5 2 0,
    QdP5W03.p5Pt5 0 3 5 3 5,
    QdP5W03.p5Pt5 0 3 6 6 3,
    QdP5W03.p5Pt5 0 4 1 0 0,
    QdP5W03.p5Pt5 0 4 1 1 5,
    QdP5W03.p5Pt5 0 4 2 4 4,
    QdP5W03.p5Pt5 0 4 3 2 4,
    QdP5W03.p5Pt5 0 4 3 2 6,
    QdP5W03.p5Pt5 0 4 4 5 3,
    QdP5W03.p5Pt5 0 4 6 6 1,
    QdP5W03.p5Pt5 0 5 0 4 3,
    QdP5W03.p5Pt5 0 5 1 2 3,
    QdP5W03.p5Pt5 0 5 2 5 2,
    QdP5W03.p5Pt5 0 5 3 3 2,
    QdP5W03.p5Pt5 0 5 4 6 1,
    QdP5W03.p5Pt5 0 5 6 0 6,
    QdP5W03.p5Pt5 0 5 6 1 4,
    QdP5W03.p5Pt5 0 6 0 5 1,
    QdP5W03.p5Pt5 0 6 1 3 1,
    QdP5W03.p5Pt5 0 6 2 0 5,
    QdP5W03.p5Pt5 0 6 2 6 0,
    QdP5W03.p5Pt5 0 6 4 0 6,
    QdP5W03.p5Pt5 0 6 4 1 4,
    QdP5W03.p5Pt5 0 6 5 4 3,
    QdP5W03.p5Pt5 0 6 6 2 2,
    QdP5W03.p5Pt5 1 0 0 1 0,
    QdP5W03.p5Pt5 1 0 0 2 5,
    QdP5W03.p5Pt5 1 0 1 4 6,
    QdP5W03.p5Pt5 1 0 1 5 4,
    QdP5W03.p5Pt5 1 0 2 2 6,
    QdP5W03.p5Pt5 1 0 2 3 4,
    QdP5W03.p5Pt5 1 0 3 6 3,
    QdP5W03.p5Pt5 1 0 5 0 2,
    QdP5W03.p5Pt5 1 0 6 4 5,
    QdP5W03.p5Pt5 1 1 0 3 3,
    QdP5W03.p5Pt5 1 1 1 6 2,
    QdP5W03.p5Pt5 1 1 3 0 1,
    QdP5W03.p5Pt5 1 1 4 4 5,
    QdP5W03.p5Pt5 1 1 5 1 0,
    QdP5W03.p5Pt5 1 1 5 2 5,
    QdP5W03.p5Pt5 1 1 6 5 3,
    QdP5W03.p5Pt5 1 2 1 0 0,
    QdP5W03.p5Pt5 1 2 1 1 5,
    QdP5W03.p5Pt5 1 2 3 1 6,
    QdP5W03.p5Pt5 1 2 3 2 4,
    QdP5W03.p5Pt5 1 2 4 5 3,
    QdP5W03.p5Pt5 1 2 5 3 3,
    QdP5W03.p5Pt5 1 2 6 6 1,
    QdP5W03.p5Pt5 1 3 1 2 3,
    QdP5W03.p5Pt5 1 3 2 5 2,
    QdP5W03.p5Pt5 1 3 3 3 2,
    QdP5W03.p5Pt5 1 3 4 6 1,
    QdP5W03.p5Pt5 1 3 6 0 6,
    QdP5W03.p5Pt5 1 3 6 1 4,
    QdP5W03.p5Pt5 1 4 0 4 1,
    QdP5W03.p5Pt5 1 4 1 2 1,
    QdP5W03.p5Pt5 1 4 2 5 0,
    QdP5W03.p5Pt5 1 4 2 6 5,
    QdP5W03.p5Pt5 1 4 4 0 4,
    QdP5W03.p5Pt5 1 4 4 0 6,
    QdP5W03.p5Pt5 1 4 6 1 2,
    QdP5W03.p5Pt5 1 5 0 5 6,
    QdP5W03.p5Pt5 1 5 0 6 4,
    QdP5W03.p5Pt5 1 5 1 3 6,
    QdP5W03.p5Pt5 1 5 2 0 3,
    QdP5W03.p5Pt5 1 5 4 1 2,
    QdP5W03.p5Pt5 1 5 5 4 1,
    QdP5W03.p5Pt5 1 5 5 5 6,
    QdP5W03.p5Pt5 1 5 6 2 0,
    QdP5W03.p5Pt5 1 5 6 3 5,
    QdP5W03.p5Pt5 1 6 0 0 2,
    QdP5W03.p5Pt5 1 6 2 1 1,
    QdP5W03.p5Pt5 1 6 3 4 0,
    QdP5W03.p5Pt5 1 6 3 5 5,
    QdP5W03.p5Pt5 1 6 4 2 0,
    QdP5W03.p5Pt5 1 6 4 3 5,
    QdP5W03.p5Pt5 1 6 5 6 4,
    QdP5W03.p5Pt5 2 0 0 3 1,
    QdP5W03.p5Pt5 2 0 1 0 5,
    QdP5W03.p5Pt5 2 0 1 6 0,
    QdP5W03.p5Pt5 2 0 3 0 6,
    QdP5W03.p5Pt5 2 0 3 1 4,
    QdP5W03.p5Pt5 2 0 4 4 3,
    QdP5W03.p5Pt5 2 0 5 2 3,
    QdP5W03.p5Pt5 2 0 6 5 1,
    QdP5W03.p5Pt5 2 1 1 1 3,
    QdP5W03.p5Pt5 2 1 2 4 2,
    QdP5W03.p5Pt5 2 1 3 2 2,
    QdP5W03.p5Pt5 2 1 4 5 1,
    QdP5W03.p5Pt5 2 1 5 3 1,
    QdP5W03.p5Pt5 2 1 6 0 4,
    QdP5W03.p5Pt5 2 1 6 6 6,
    QdP5W03.p5Pt5 2 2 0 4 1,
    QdP5W03.p5Pt5 2 2 1 2 1,
    QdP5W03.p5Pt5 2 2 2 5 0,
    QdP5W03.p5Pt5 2 2 2 6 5,
    QdP5W03.p5Pt5 2 2 3 3 0,
    QdP5W03.p5Pt5 2 2 4 0 4,
    QdP5W03.p5Pt5 2 2 4 6 6,
    QdP5W03.p5Pt5 2 2 6 1 2,
    QdP5W03.p5Pt5 2 3 0 5 6,
    QdP5W03.p5Pt5 2 3 0 6 4,
    QdP5W03.p5Pt5 2 3 2 0 3,
    QdP5W03.p5Pt5 2 3 4 1 2,
    QdP5W03.p5Pt5 2 3 5 4 1,
    QdP5W03.p5Pt5 2 3 6 2 0,
    QdP5W03.p5Pt5 2 4 0 6 2,
    QdP5W03.p5Pt5 2 4 2 0 1,
    QdP5W03.p5Pt5 2 4 3 4 5,
    QdP5W03.p5Pt5 2 4 4 2 0,
    QdP5W03.p5Pt5 2 4 4 2 5,
    QdP5W03.p5Pt5 2 4 5 5 4,
    QdP5W03.p5Pt5 2 4 6 3 3,
    QdP5W03.p5Pt5 2 5 0 0 0,
    QdP5W03.p5Pt5 2 5 0 1 5,
    QdP5W03.p5Pt5 2 5 2 1 6,
    QdP5W03.p5Pt5 2 5 2 2 4,
    QdP5W03.p5Pt5 2 5 3 5 3,
    QdP5W03.p5Pt5 2 5 4 3 3,
    QdP5W03.p5Pt5 2 5 5 6 2,
    QdP5W03.p5Pt5 2 6 0 2 3,
    QdP5W03.p5Pt5 2 6 1 5 2,
    QdP5W03.p5Pt5 2 6 2 3 2,
    QdP5W03.p5Pt5 2 6 3 6 1,
    QdP5W03.p5Pt5 2 6 5 0 0,
    QdP5W03.p5Pt5 2 6 5 1 5,
    QdP5W03.p5Pt5 2 6 6 4 3,
    QdP5W03.p5Pt5 3 0 1 1 1,
    QdP5W03.p5Pt5 3 0 2 4 0,
    QdP5W03.p5Pt5 3 0 2 5 5,
    QdP5W03.p5Pt5 3 0 3 2 0,
    QdP5W03.p5Pt5 3 0 3 3 5,
    QdP5W03.p5Pt5 3 0 4 5 6,
    QdP5W03.p5Pt5 3 0 4 6 4,
    QdP5W03.p5Pt5 3 0 5 3 6,
    QdP5W03.p5Pt5 3 0 6 0 2,
    QdP5W03.p5Pt5 3 1 0 4 6,
    QdP5W03.p5Pt5 3 1 0 5 4,
    QdP5W03.p5Pt5 3 1 1 2 6,
    QdP5W03.p5Pt5 3 1 1 3 4,
    QdP5W03.p5Pt5 3 1 2 6 3,
    QdP5W03.p5Pt5 3 1 4 0 2,
    QdP5W03.p5Pt5 3 1 6 1 0,
    QdP5W03.p5Pt5 3 2 0 6 2,
    QdP5W03.p5Pt5 3 2 2 0 1,
    QdP5W03.p5Pt5 3 2 3 4 5,
    QdP5W03.p5Pt5 3 2 4 1 0,
    QdP5W03.p5Pt5 3 2 4 2 5,
    QdP5W03.p5Pt5 3 2 5 5 4,
    QdP5W03.p5Pt5 3 2 6 2 5,
    QdP5W03.p5Pt5 3 2 6 3 3,
    QdP5W03.p5Pt5 3 3 2 1 6,
    QdP5W03.p5Pt5 3 3 2 2 4,
    QdP5W03.p5Pt5 3 3 3 5 3,
    QdP5W03.p5Pt5 3 3 4 3 3,
    QdP5W03.p5Pt5 3 3 5 6 2,
    QdP5W03.p5Pt5 3 4 0 1 3,
    QdP5W03.p5Pt5 3 4 1 4 2,
    QdP5W03.p5Pt5 3 4 2 2 2,
    QdP5W03.p5Pt5 3 4 3 5 1,
    QdP5W03.p5Pt5 3 4 5 6 0,
    QdP5W03.p5Pt5 3 5 0 2 1,
    QdP5W03.p5Pt5 3 5 1 5 0,
    QdP5W03.p5Pt5 3 5 1 6 5,
    QdP5W03.p5Pt5 3 5 2 3 0,
    QdP5W03.p5Pt5 3 5 3 0 4,
    QdP5W03.p5Pt5 3 5 3 6 6,
    QdP5W03.p5Pt5 3 5 5 1 3,
    QdP5W03.p5Pt5 3 5 6 4 1,
    QdP5W03.p5Pt5 3 6 0 3 6,
    QdP5W03.p5Pt5 3 6 1 0 3,
    QdP5W03.p5Pt5 3 6 3 1 2,
    QdP5W03.p5Pt5 3 6 4 4 1,
    QdP5W03.p5Pt5 3 6 5 2 1,
    QdP5W03.p5Pt5 3 6 6 5 6,
    QdP5W03.p5Pt5 3 6 6 6 4,
    QdP5W03.p5Pt5 4 0 0 5 2,
    QdP5W03.p5Pt5 4 0 1 3 2,
    QdP5W03.p5Pt5 4 0 2 6 1,
    QdP5W03.p5Pt5 4 0 4 0 0,
    QdP5W03.p5Pt5 4 0 4 1 5,
    QdP5W03.p5Pt5 4 0 5 4 4,
    QdP5W03.p5Pt5 4 0 6 1 5,
    QdP5W03.p5Pt5 4 0 6 2 3,
    QdP5W03.p5Pt5 4 1 0 6 0,
    QdP5W03.p5Pt5 4 1 2 0 6,
    QdP5W03.p5Pt5 4 1 2 1 4,
    QdP5W03.p5Pt5 4 1 3 4 3,
    QdP5W03.p5Pt5 4 1 4 2 3,
    QdP5W03.p5Pt5 4 1 5 5 2,
    QdP5W03.p5Pt5 4 1 6 3 1,
    QdP5W03.p5Pt5 4 2 0 0 5,
    QdP5W03.p5Pt5 4 2 0 1 3,
    QdP5W03.p5Pt5 4 2 1 4 2,
    QdP5W03.p5Pt5 4 2 2 2 2,
    QdP5W03.p5Pt5 4 2 3 5 1,
    QdP5W03.p5Pt5 4 2 4 3 1,
    QdP5W03.p5Pt5 4 2 5 0 5,
    QdP5W03.p5Pt5 4 2 5 6 0,
    QdP5W03.p5Pt5 4 3 0 2 1,
    QdP5W03.p5Pt5 4 3 1 5 0,
    QdP5W03.p5Pt5 4 3 1 5 5,
    QdP5W03.p5Pt5 4 3 2 3 0,
    QdP5W03.p5Pt5 4 3 3 0 4,
    QdP5W03.p5Pt5 4 3 3 6 6,
    QdP5W03.p5Pt5 4 3 5 1 3,
    QdP5W03.p5Pt5 4 3 6 4 1,
    QdP5W03.p5Pt5 4 4 1 6 3,
    QdP5W03.p5Pt5 4 4 3 0 2,
    QdP5W03.p5Pt5 4 4 4 3 1,
    QdP5W03.p5Pt5 4 4 5 1 1,
    QdP5W03.p5Pt5 4 4 6 5 4,
    QdP5W03.p5Pt5 4 5 1 0 1,
    QdP5W03.p5Pt5 4 5 2 4 5,
    QdP5W03.p5Pt5 4 5 3 1 0,
    QdP5W03.p5Pt5 4 5 3 2 5,
    QdP5W03.p5Pt5 4 5 4 4 6,
    QdP5W03.p5Pt5 4 5 4 5 4,
    QdP5W03.p5Pt5 4 5 5 3 4,
    QdP5W03.p5Pt5 4 5 6 6 2,
    QdP5W03.p5Pt5 4 6 0 4 4,
    QdP5W03.p5Pt5 4 6 1 1 6,
    QdP5W03.p5Pt5 4 6 1 2 4,
    QdP5W03.p5Pt5 4 6 2 5 3,
    QdP5W03.p5Pt5 4 6 3 3 3,
    QdP5W03.p5Pt5 4 6 4 6 2,
    QdP5W03.p5Pt5 4 6 6 0 0,
    QdP5W03.p5Pt5 5 0 0 0 3,
    QdP5W03.p5Pt5 5 0 2 1 2,
    QdP5W03.p5Pt5 5 0 3 4 1,
    QdP5W03.p5Pt5 5 0 4 2 1,
    QdP5W03.p5Pt5 5 0 5 5 0,
    QdP5W03.p5Pt5 5 0 5 6 5,
    QdP5W03.p5Pt5 5 1 0 1 1,
    QdP5W03.p5Pt5 5 1 1 4 0,
    QdP5W03.p5Pt5 5 1 1 5 5,
    QdP5W03.p5Pt5 5 1 2 2 0,
    QdP5W03.p5Pt5 5 1 2 3 5,
    QdP5W03.p5Pt5 5 1 3 5 6,
    QdP5W03.p5Pt5 5 1 3 6 4,
    QdP5W03.p5Pt5 5 1 4 3 6,
    QdP5W03.p5Pt5 5 1 5 0 3,
    QdP5W03.p5Pt5 5 2 0 2 6,
    QdP5W03.p5Pt5 5 2 1 6 3,
    QdP5W03.p5Pt5 5 2 3 0 2,
    QdP5W03.p5Pt5 5 2 5 1 1,
    QdP5W03.p5Pt5 5 2 6 4 6,
    QdP5W03.p5Pt5 5 2 6 5 4,
    QdP5W03.p5Pt5 5 3 1 0 1,
    QdP5W03.p5Pt5 5 3 3 1 0,
    QdP5W03.p5Pt5 5 3 3 2 5,
    QdP5W03.p5Pt5 5 3 4 4 6,
    QdP5W03.p5Pt5 5 3 4 5 4,
    QdP5W03.p5Pt5 5 3 5 3 4,
    QdP5W03.p5Pt5 5 3 6 6 2,
    QdP5W03.p5Pt5 5 4 1 0 6,
    QdP5W03.p5Pt5 5 4 1 1 4,
    QdP5W03.p5Pt5 5 4 3 2 3,
    QdP5W03.p5Pt5 5 4 4 5 2,
    QdP5W03.p5Pt5 5 4 6 6 0,
    QdP5W03.p5Pt5 5 5 0 2 2,
    QdP5W03.p5Pt5 5 5 0 4 2,
    QdP5W03.p5Pt5 5 5 2 3 1,
    QdP5W03.p5Pt5 5 5 2 5 1,
    QdP5W03.p5Pt5 5 5 4 0 5,
    QdP5W03.p5Pt5 5 5 4 6 0,
    QdP5W03.p5Pt5 5 5 6 1 4,
    QdP5W03.p5Pt5 5 6 0 3 0,
    QdP5W03.p5Pt5 5 6 0 5 0,
    QdP5W03.p5Pt5 5 6 0 6 5,
    QdP5W03.p5Pt5 5 6 2 0 4,
    QdP5W03.p5Pt5 5 6 2 6 6,
    QdP5W03.p5Pt5 5 6 4 1 3,
    QdP5W03.p5Pt5 5 6 5 4 2,
    QdP5W03.p5Pt5 6 0 0 5 3,
    QdP5W03.p5Pt5 6 0 1 3 3,
    QdP5W03.p5Pt5 6 0 2 6 2,
    QdP5W03.p5Pt5 6 0 4 0 1,
    QdP5W03.p5Pt5 6 0 6 1 6,
    QdP5W03.p5Pt5 6 0 6 2 4,
    QdP5W03.p5Pt5 6 1 0 6 1,
    QdP5W03.p5Pt5 6 1 2 0 0,
    QdP5W03.p5Pt5 6 1 2 1 5,
    QdP5W03.p5Pt5 6 1 4 1 6,
    QdP5W03.p5Pt5 6 1 4 2 4,
    QdP5W03.p5Pt5 6 1 4 4 4,
    QdP5W03.p5Pt5 6 1 5 5 2,
    QdP5W03.p5Pt5 6 1 6 3 2,
    QdP5W03.p5Pt5 6 2 0 0 6,
    QdP5W03.p5Pt5 6 2 0 1 4,
    QdP5W03.p5Pt5 6 2 3 5 2,
    QdP5W03.p5Pt5 6 2 4 3 2,
    QdP5W03.p5Pt5 6 2 5 6 0,
    QdP5W03.p5Pt5 6 3 0 2 2,
    QdP5W03.p5Pt5 6 3 1 5 1,
    QdP5W03.p5Pt5 6 3 2 3 1,
    QdP5W03.p5Pt5 6 3 3 0 5,
    QdP5W03.p5Pt5 6 3 3 6 0,
    QdP5W03.p5Pt5 6 4 0 2 0,
    QdP5W03.p5Pt5 6 4 1 6 4,
    QdP5W03.p5Pt5 6 4 3 0 3,
    QdP5W03.p5Pt5 6 4 5 1 2,
    QdP5W03.p5Pt5 6 4 6 4 0,
    QdP5W03.p5Pt5 6 4 6 5 5,
    QdP5W03.p5Pt5 6 5 1 0 2,
    QdP5W03.p5Pt5 6 5 3 1 1,
    QdP5W03.p5Pt5 6 5 4 4 0,
    QdP5W03.p5Pt5 6 5 4 5 5,
    QdP5W03.p5Pt5 6 5 5 2 0,
    QdP5W03.p5Pt5 6 5 5 3 5,
    QdP5W03.p5Pt5 6 5 6 6 3,
    QdP5W03.p5Pt5 6 6 1 1 0,
    QdP5W03.p5Pt5 6 6 1 2 5,
    QdP5W03.p5Pt5 6 6 2 4 6,
    QdP5W03.p5Pt5 6 6 2 5 4,
    QdP5W03.p5Pt5 6 6 3 2 6,
    QdP5W03.p5Pt5 6 6 3 3 4,
    QdP5W03.p5Pt5 6 6 4 6 3,
    QdP5W03.p5Pt5 6 6 6 0 1
  ]

def sH3 : List Z5 :=
  [
    QdP5W03.p5Pt5 3 4 0 3 5,
    QdP5W03.p5Pt5 4 4 6 1 6,
    QdP5W03.p5Pt5 5 3 1 3 4,
    QdP5W03.p5Pt5 6 0 6 4 5,
    QdP5W03.p5Pt5 6 4 5 3 2
  ]
def sF3 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 0 4,
    QdP5W03.p5Pt5 0 0 2 1 3,
    QdP5W03.p5Pt5 0 0 3 4 2,
    QdP5W03.p5Pt5 0 0 4 2 2,
    QdP5W03.p5Pt5 0 0 5 5 0,
    QdP5W03.p5Pt5 0 0 6 3 0,
    QdP5W03.p5Pt5 0 1 0 1 2,
    QdP5W03.p5Pt5 0 1 1 4 1,
    QdP5W03.p5Pt5 0 1 2 2 1,
    QdP5W03.p5Pt5 0 1 3 5 0,
    QdP5W03.p5Pt5 0 1 3 6 5,
    QdP5W03.p5Pt5 0 1 4 3 0,
    QdP5W03.p5Pt5 0 1 5 0 4,
    QdP5W03.p5Pt5 0 2 0 2 0,
    QdP5W03.p5Pt5 0 2 0 3 5,
    QdP5W03.p5Pt5 0 2 1 5 6,
    QdP5W03.p5Pt5 0 2 1 6 4,
    QdP5W03.p5Pt5 0 2 2 3 6,
    QdP5W03.p5Pt5 0 2 2 4 4,
    QdP5W03.p5Pt5 0 2 3 0 3,
    QdP5W03.p5Pt5 0 2 5 1 2,
    QdP5W03.p5Pt5 0 2 6 4 0,
    QdP5W03.p5Pt5 0 3 0 4 3,
    QdP5W03.p5Pt5 0 3 1 0 2,
    QdP5W03.p5Pt5 0 3 3 1 1,
    QdP5W03.p5Pt5 0 3 5 2 0,
    QdP5W03.p5Pt5 0 3 6 6 3,
    QdP5W03.p5Pt5 0 4 1 0 0,
    QdP5W03.p5Pt5 0 4 1 1 5,
    QdP5W03.p5Pt5 0 4 2 4 4,
    QdP5W03.p5Pt5 0 4 3 2 4,
    QdP5W03.p5Pt5 0 4 3 2 6,
    QdP5W03.p5Pt5 0 4 4 5 3,
    QdP5W03.p5Pt5 0 4 5 3 3,
    QdP5W03.p5Pt5 0 4 6 6 1,
    QdP5W03.p5Pt5 0 5 0 4 3,
    QdP5W03.p5Pt5 0 5 1 2 3,
    QdP5W03.p5Pt5 0 5 2 5 2,
    QdP5W03.p5Pt5 0 5 3 3 2,
    QdP5W03.p5Pt5 0 5 4 6 1,
    QdP5W03.p5Pt5 0 5 6 0 6,
    QdP5W03.p5Pt5 0 5 6 1 4,
    QdP5W03.p5Pt5 0 6 0 5 1,
    QdP5W03.p5Pt5 0 6 1 3 1,
    QdP5W03.p5Pt5 0 6 2 0 5,
    QdP5W03.p5Pt5 0 6 2 6 0,
    QdP5W03.p5Pt5 0 6 4 0 6,
    QdP5W03.p5Pt5 0 6 4 1 4,
    QdP5W03.p5Pt5 0 6 5 4 3,
    QdP5W03.p5Pt5 1 0 0 1 0,
    QdP5W03.p5Pt5 1 0 0 2 5,
    QdP5W03.p5Pt5 1 0 1 4 6,
    QdP5W03.p5Pt5 1 0 1 5 4,
    QdP5W03.p5Pt5 1 0 2 2 6,
    QdP5W03.p5Pt5 1 0 2 3 4,
    QdP5W03.p5Pt5 1 0 3 6 3,
    QdP5W03.p5Pt5 1 0 5 0 2,
    QdP5W03.p5Pt5 1 0 6 4 5,
    QdP5W03.p5Pt5 1 1 0 3 3,
    QdP5W03.p5Pt5 1 1 1 6 2,
    QdP5W03.p5Pt5 1 1 3 0 1,
    QdP5W03.p5Pt5 1 1 4 4 5,
    QdP5W03.p5Pt5 1 1 5 1 0,
    QdP5W03.p5Pt5 1 1 5 2 5,
    QdP5W03.p5Pt5 1 1 6 5 3,
    QdP5W03.p5Pt5 1 2 1 0 0,
    QdP5W03.p5Pt5 1 2 1 1 5,
    QdP5W03.p5Pt5 1 2 3 1 6,
    QdP5W03.p5Pt5 1 2 3 2 4,
    QdP5W03.p5Pt5 1 2 4 5 3,
    QdP5W03.p5Pt5 1 2 5 3 3,
    QdP5W03.p5Pt5 1 2 6 6 1,
    QdP5W03.p5Pt5 1 3 1 2 3,
    QdP5W03.p5Pt5 1 3 2 5 2,
    QdP5W03.p5Pt5 1 3 3 3 2,
    QdP5W03.p5Pt5 1 3 4 6 1,
    QdP5W03.p5Pt5 1 3 6 1 4,
    QdP5W03.p5Pt5 1 4 0 4 1,
    QdP5W03.p5Pt5 1 4 1 2 1,
    QdP5W03.p5Pt5 1 4 2 5 0,
    QdP5W03.p5Pt5 1 4 2 6 5,
    QdP5W03.p5Pt5 1 4 6 1 2,
    QdP5W03.p5Pt5 1 5 0 5 6,
    QdP5W03.p5Pt5 1 5 0 6 4,
    QdP5W03.p5Pt5 1 5 1 3 6,
    QdP5W03.p5Pt5 1 5 2 0 3,
    QdP5W03.p5Pt5 1 5 4 1 2,
    QdP5W03.p5Pt5 1 5 5 4 1,
    QdP5W03.p5Pt5 1 5 5 5 6,
    QdP5W03.p5Pt5 1 5 6 2 0,
    QdP5W03.p5Pt5 1 6 0 0 2,
    QdP5W03.p5Pt5 1 6 2 1 1,
    QdP5W03.p5Pt5 1 6 3 4 0,
    QdP5W03.p5Pt5 1 6 3 5 5,
    QdP5W03.p5Pt5 1 6 4 2 0,
    QdP5W03.p5Pt5 1 6 4 3 5,
    QdP5W03.p5Pt5 1 6 5 6 4,
    QdP5W03.p5Pt5 2 0 0 3 1,
    QdP5W03.p5Pt5 2 0 1 0 5,
    QdP5W03.p5Pt5 2 0 1 6 0,
    QdP5W03.p5Pt5 2 0 3 0 6,
    QdP5W03.p5Pt5 2 0 3 1 4,
    QdP5W03.p5Pt5 2 0 4 4 3,
    QdP5W03.p5Pt5 2 0 5 2 3,
    QdP5W03.p5Pt5 2 0 6 5 1,
    QdP5W03.p5Pt5 2 1 1 1 3,
    QdP5W03.p5Pt5 2 1 2 4 2,
    QdP5W03.p5Pt5 2 1 3 2 2,
    QdP5W03.p5Pt5 2 1 4 5 1,
    QdP5W03.p5Pt5 2 1 5 3 1,
    QdP5W03.p5Pt5 2 1 6 0 4,
    QdP5W03.p5Pt5 2 1 6 6 6,
    QdP5W03.p5Pt5 2 2 0 4 1,
    QdP5W03.p5Pt5 2 2 1 2 1,
    QdP5W03.p5Pt5 2 2 2 5 0,
    QdP5W03.p5Pt5 2 2 2 6 5,
    QdP5W03.p5Pt5 2 2 4 0 4,
    QdP5W03.p5Pt5 2 2 4 6 6,
    QdP5W03.p5Pt5 2 2 6 1 2,
    QdP5W03.p5Pt5 2 3 0 5 6,
    QdP5W03.p5Pt5 2 3 0 6 4,
    QdP5W03.p5Pt5 2 3 1 3 6,
    QdP5W03.p5Pt5 2 3 1 4 4,
    QdP5W03.p5Pt5 2 3 2 0 3,
    QdP5W03.p5Pt5 2 3 4 1 2,
    QdP5W03.p5Pt5 2 3 5 4 1,
    QdP5W03.p5Pt5 2 3 6 2 0,
    QdP5W03.p5Pt5 2 4 0 6 2,
    QdP5W03.p5Pt5 2 4 2 0 1,
    QdP5W03.p5Pt5 2 4 4 2 0,
    QdP5W03.p5Pt5 2 4 4 2 5,
    QdP5W03.p5Pt5 2 4 5 5 4,
    QdP5W03.p5Pt5 2 4 6 3 3,
    QdP5W03.p5Pt5 2 5 0 0 0,
    QdP5W03.p5Pt5 2 5 0 1 5,
    QdP5W03.p5Pt5 2 5 1 4 4,
    QdP5W03.p5Pt5 2 5 2 1 6,
    QdP5W03.p5Pt5 2 5 2 2 4,
    QdP5W03.p5Pt5 2 5 3 5 3,
    QdP5W03.p5Pt5 2 5 4 3 3,
    QdP5W03.p5Pt5 2 5 5 6 2,
    QdP5W03.p5Pt5 2 6 0 2 3,
    QdP5W03.p5Pt5 2 6 1 5 2,
    QdP5W03.p5Pt5 2 6 2 3 2,
    QdP5W03.p5Pt5 2 6 3 6 1,
    QdP5W03.p5Pt5 2 6 5 0 0,
    QdP5W03.p5Pt5 2 6 5 1 5,
    QdP5W03.p5Pt5 2 6 6 4 3,
    QdP5W03.p5Pt5 3 0 1 1 1,
    QdP5W03.p5Pt5 3 0 2 4 0,
    QdP5W03.p5Pt5 3 0 2 5 5,
    QdP5W03.p5Pt5 3 0 3 2 0,
    QdP5W03.p5Pt5 3 0 3 3 5,
    QdP5W03.p5Pt5 3 0 4 5 6,
    QdP5W03.p5Pt5 3 0 4 6 4,
    QdP5W03.p5Pt5 3 0 5 3 6,
    QdP5W03.p5Pt5 3 0 6 0 2,
    QdP5W03.p5Pt5 3 1 0 4 6,
    QdP5W03.p5Pt5 3 1 0 5 4,
    QdP5W03.p5Pt5 3 1 1 2 6,
    QdP5W03.p5Pt5 3 1 1 3 4,
    QdP5W03.p5Pt5 3 1 2 6 3,
    QdP5W03.p5Pt5 3 1 4 0 2,
    QdP5W03.p5Pt5 3 1 6 1 0,
    QdP5W03.p5Pt5 3 2 0 6 2,
    QdP5W03.p5Pt5 3 2 2 0 1,
    QdP5W03.p5Pt5 3 2 3 4 5,
    QdP5W03.p5Pt5 3 2 4 1 0,
    QdP5W03.p5Pt5 3 2 4 2 5,
    QdP5W03.p5Pt5 3 2 5 4 6,
    QdP5W03.p5Pt5 3 2 5 5 4,
    QdP5W03.p5Pt5 3 2 6 2 5,
    QdP5W03.p5Pt5 3 2 6 3 3,
    QdP5W03.p5Pt5 3 3 0 0 0,
    QdP5W03.p5Pt5 3 3 2 1 6,
    QdP5W03.p5Pt5 3 3 2 2 4,
    QdP5W03.p5Pt5 3 3 3 5 3,
    QdP5W03.p5Pt5 3 3 4 3 3,
    QdP5W03.p5Pt5 3 3 5 6 2,
    QdP5W03.p5Pt5 3 4 0 1 3,
    QdP5W03.p5Pt5 3 4 1 4 2,
    QdP5W03.p5Pt5 3 4 2 2 2,
    QdP5W03.p5Pt5 3 4 3 5 1,
    QdP5W03.p5Pt5 3 4 5 0 5,
    QdP5W03.p5Pt5 3 4 5 6 0,
    QdP5W03.p5Pt5 3 5 0 2 1,
    QdP5W03.p5Pt5 3 5 1 5 0,
    QdP5W03.p5Pt5 3 5 1 6 5,
    QdP5W03.p5Pt5 3 5 2 3 0,
    QdP5W03.p5Pt5 3 5 3 0 4,
    QdP5W03.p5Pt5 3 5 3 6 6,
    QdP5W03.p5Pt5 3 5 5 1 3,
    QdP5W03.p5Pt5 3 5 6 4 1,
    QdP5W03.p5Pt5 3 6 0 3 6,
    QdP5W03.p5Pt5 3 6 1 0 3,
    QdP5W03.p5Pt5 3 6 3 1 2,
    QdP5W03.p5Pt5 3 6 4 4 1,
    QdP5W03.p5Pt5 3 6 5 2 1,
    QdP5W03.p5Pt5 3 6 6 5 6,
    QdP5W03.p5Pt5 3 6 6 6 4,
    QdP5W03.p5Pt5 4 0 0 5 2,
    QdP5W03.p5Pt5 4 0 1 3 2,
    QdP5W03.p5Pt5 4 0 2 6 1,
    QdP5W03.p5Pt5 4 0 4 0 0,
    QdP5W03.p5Pt5 4 0 4 1 5,
    QdP5W03.p5Pt5 4 0 5 4 4,
    QdP5W03.p5Pt5 4 0 6 1 5,
    QdP5W03.p5Pt5 4 0 6 2 3,
    QdP5W03.p5Pt5 4 1 0 6 0,
    QdP5W03.p5Pt5 4 1 2 0 6,
    QdP5W03.p5Pt5 4 1 2 1 4,
    QdP5W03.p5Pt5 4 1 3 4 3,
    QdP5W03.p5Pt5 4 1 4 2 3,
    QdP5W03.p5Pt5 4 1 5 5 2,
    QdP5W03.p5Pt5 4 1 6 3 1,
    QdP5W03.p5Pt5 4 2 0 0 5,
    QdP5W03.p5Pt5 4 2 0 1 3,
    QdP5W03.p5Pt5 4 2 1 4 2,
    QdP5W03.p5Pt5 4 2 2 2 2,
    QdP5W03.p5Pt5 4 2 3 5 1,
    QdP5W03.p5Pt5 4 2 4 3 1,
    QdP5W03.p5Pt5 4 2 5 0 5,
    QdP5W03.p5Pt5 4 2 5 6 0,
    QdP5W03.p5Pt5 4 3 0 2 1,
    QdP5W03.p5Pt5 4 3 1 5 0,
    QdP5W03.p5Pt5 4 3 1 5 5,
    QdP5W03.p5Pt5 4 3 2 3 0,
    QdP5W03.p5Pt5 4 3 3 0 4,
    QdP5W03.p5Pt5 4 3 3 6 6,
    QdP5W03.p5Pt5 4 3 5 1 3,
    QdP5W03.p5Pt5 4 3 6 4 1,
    QdP5W03.p5Pt5 4 4 0 2 6,
    QdP5W03.p5Pt5 4 4 0 3 4,
    QdP5W03.p5Pt5 4 4 1 6 3,
    QdP5W03.p5Pt5 4 4 3 0 2,
    QdP5W03.p5Pt5 4 4 4 3 1,
    QdP5W03.p5Pt5 4 4 5 1 1,
    QdP5W03.p5Pt5 4 4 6 4 6,
    QdP5W03.p5Pt5 4 4 6 5 4,
    QdP5W03.p5Pt5 4 5 1 0 1,
    QdP5W03.p5Pt5 4 5 2 4 5,
    QdP5W03.p5Pt5 4 5 3 1 0,
    QdP5W03.p5Pt5 4 5 3 2 5,
    QdP5W03.p5Pt5 4 5 4 4 6,
    QdP5W03.p5Pt5 4 5 4 5 4,
    QdP5W03.p5Pt5 4 5 5 2 6,
    QdP5W03.p5Pt5 4 5 5 3 4,
    QdP5W03.p5Pt5 4 5 6 6 2,
    QdP5W03.p5Pt5 4 6 0 4 4,
    QdP5W03.p5Pt5 4 6 1 1 6,
    QdP5W03.p5Pt5 4 6 1 2 4,
    QdP5W03.p5Pt5 4 6 2 5 3,
    QdP5W03.p5Pt5 4 6 3 3 3,
    QdP5W03.p5Pt5 4 6 4 6 2,
    QdP5W03.p5Pt5 4 6 6 0 0,
    QdP5W03.p5Pt5 5 0 0 0 3,
    QdP5W03.p5Pt5 5 0 2 1 2,
    QdP5W03.p5Pt5 5 0 3 4 1,
    QdP5W03.p5Pt5 5 0 4 2 1,
    QdP5W03.p5Pt5 5 0 5 5 0,
    QdP5W03.p5Pt5 5 1 0 1 1,
    QdP5W03.p5Pt5 5 1 1 4 0,
    QdP5W03.p5Pt5 5 1 1 5 5,
    QdP5W03.p5Pt5 5 1 2 2 0,
    QdP5W03.p5Pt5 5 1 2 3 5,
    QdP5W03.p5Pt5 5 1 3 5 6,
    QdP5W03.p5Pt5 5 1 3 6 4,
    QdP5W03.p5Pt5 5 1 4 3 6,
    QdP5W03.p5Pt5 5 1 5 0 3,
    QdP5W03.p5Pt5 5 2 0 2 6,
    QdP5W03.p5Pt5 5 2 0 3 4,
    QdP5W03.p5Pt5 5 2 1 6 3,
    QdP5W03.p5Pt5 5 2 3 0 2,
    QdP5W03.p5Pt5 5 2 5 1 1,
    QdP5W03.p5Pt5 5 3 1 0 1,
    QdP5W03.p5Pt5 5 3 3 1 0,
    QdP5W03.p5Pt5 5 3 4 5 4,
    QdP5W03.p5Pt5 5 3 5 2 6,
    QdP5W03.p5Pt5 5 3 5 3 4,
    QdP5W03.p5Pt5 5 3 6 6 2,
    QdP5W03.p5Pt5 5 4 1 0 6,
    QdP5W03.p5Pt5 5 4 1 1 4,
    QdP5W03.p5Pt5 5 4 2 4 3,
    QdP5W03.p5Pt5 5 4 3 2 3,
    QdP5W03.p5Pt5 5 4 4 5 2,
    QdP5W03.p5Pt5 5 5 0 2 2,
    QdP5W03.p5Pt5 5 5 0 4 2,
    QdP5W03.p5Pt5 5 5 4 0 5,
    QdP5W03.p5Pt5 5 5 4 6 0,
    QdP5W03.p5Pt5 5 5 6 1 4,
    QdP5W03.p5Pt5 5 6 0 3 0,
    QdP5W03.p5Pt5 5 6 0 5 0,
    QdP5W03.p5Pt5 5 6 0 6 5,
    QdP5W03.p5Pt5 5 6 2 0 4,
    QdP5W03.p5Pt5 5 6 2 6 6,
    QdP5W03.p5Pt5 5 6 4 1 3,
    QdP5W03.p5Pt5 6 0 0 5 3,
    QdP5W03.p5Pt5 6 0 1 3 3,
    QdP5W03.p5Pt5 6 0 2 6 2,
    QdP5W03.p5Pt5 6 0 4 0 1,
    QdP5W03.p5Pt5 6 0 6 1 6,
    QdP5W03.p5Pt5 6 0 6 2 4,
    QdP5W03.p5Pt5 6 1 0 6 1,
    QdP5W03.p5Pt5 6 1 2 0 0,
    QdP5W03.p5Pt5 6 1 2 1 5,
    QdP5W03.p5Pt5 6 1 4 1 6,
    QdP5W03.p5Pt5 6 1 4 2 4,
    QdP5W03.p5Pt5 6 1 4 4 4,
    QdP5W03.p5Pt5 6 1 5 5 2,
    QdP5W03.p5Pt5 6 1 6 3 2,
    QdP5W03.p5Pt5 6 2 0 0 6,
    QdP5W03.p5Pt5 6 2 0 1 4,
    QdP5W03.p5Pt5 6 2 2 2 3,
    QdP5W03.p5Pt5 6 2 3 5 2,
    QdP5W03.p5Pt5 6 2 4 3 2,
    QdP5W03.p5Pt5 6 2 5 6 0,
    QdP5W03.p5Pt5 6 3 0 2 2,
    QdP5W03.p5Pt5 6 3 1 5 1,
    QdP5W03.p5Pt5 6 3 3 0 5,
    QdP5W03.p5Pt5 6 3 3 6 0,
    QdP5W03.p5Pt5 6 3 5 1 4,
    QdP5W03.p5Pt5 6 4 0 2 0,
    QdP5W03.p5Pt5 6 4 0 3 5,
    QdP5W03.p5Pt5 6 4 1 5 6,
    QdP5W03.p5Pt5 6 4 1 6 4,
    QdP5W03.p5Pt5 6 4 3 0 3,
    QdP5W03.p5Pt5 6 4 5 1 2,
    QdP5W03.p5Pt5 6 5 1 0 2,
    QdP5W03.p5Pt5 6 5 3 1 1,
    QdP5W03.p5Pt5 6 5 4 5 5,
    QdP5W03.p5Pt5 6 5 5 3 5,
    QdP5W03.p5Pt5 6 5 6 6 3,
    QdP5W03.p5Pt5 6 6 0 4 5,
    QdP5W03.p5Pt5 6 6 1 1 0,
    QdP5W03.p5Pt5 6 6 1 2 5,
    QdP5W03.p5Pt5 6 6 2 4 6,
    QdP5W03.p5Pt5 6 6 2 5 4,
    QdP5W03.p5Pt5 6 6 3 2 6,
    QdP5W03.p5Pt5 6 6 3 3 4,
    QdP5W03.p5Pt5 6 6 4 6 3,
    QdP5W03.p5Pt5 6 6 6 0 1
  ]

def sH4 : List Z5 :=
  [
    QdP5W03.p5Pt5 2 4 6 3 5,
    QdP5W03.p5Pt5 5 3 2 3 5,
    QdP5W03.p5Pt5 5 4 6 0 6,
    QdP5W03.p5Pt5 6 1 6 5 5,
    QdP5W03.p5Pt5 6 5 5 3 1
  ]
def sF4 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 6 6,
    QdP5W03.p5Pt5 0 2 6 5 5,
    QdP5W03.p5Pt5 0 3 4 4 0,
    QdP5W03.p5Pt5 0 3 4 5 5,
    QdP5W03.p5Pt5 0 3 5 3 5,
    QdP5W03.p5Pt5 0 6 6 2 2,
    QdP5W03.p5Pt5 1 3 6 0 6,
    QdP5W03.p5Pt5 1 4 4 0 4,
    QdP5W03.p5Pt5 1 4 4 0 6,
    QdP5W03.p5Pt5 1 5 6 3 5,
    QdP5W03.p5Pt5 2 2 3 3 0,
    QdP5W03.p5Pt5 2 4 3 4 5,
    QdP5W03.p5Pt5 5 0 5 6 5,
    QdP5W03.p5Pt5 5 2 6 4 6,
    QdP5W03.p5Pt5 5 2 6 5 4,
    QdP5W03.p5Pt5 5 3 3 2 5,
    QdP5W03.p5Pt5 5 3 4 4 6,
    QdP5W03.p5Pt5 5 4 6 6 0,
    QdP5W03.p5Pt5 5 5 2 3 1,
    QdP5W03.p5Pt5 5 5 2 5 1,
    QdP5W03.p5Pt5 5 6 5 4 2,
    QdP5W03.p5Pt5 6 3 2 3 1,
    QdP5W03.p5Pt5 6 4 6 4 0,
    QdP5W03.p5Pt5 6 4 6 5 5,
    QdP5W03.p5Pt5 6 5 4 4 0,
    QdP5W03.p5Pt5 6 5 5 2 0
  ]

def sH5 : List Z5 :=
  [
    QdP5W03.p5Pt5 2 3 5 4 6,
    QdP5W03.p5Pt5 6 3 5 0 5,
    QdP5W03.p5Pt5 6 4 2 4 6
  ]
def sF5 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 4 5 3 3,
    QdP5W03.p5Pt5 2 3 1 3 6,
    QdP5W03.p5Pt5 2 3 1 4 4,
    QdP5W03.p5Pt5 2 5 1 4 4,
    QdP5W03.p5Pt5 3 2 5 4 6,
    QdP5W03.p5Pt5 3 3 0 0 0,
    QdP5W03.p5Pt5 3 4 5 0 5,
    QdP5W03.p5Pt5 4 4 0 2 6,
    QdP5W03.p5Pt5 4 4 0 3 4,
    QdP5W03.p5Pt5 4 4 6 4 6,
    QdP5W03.p5Pt5 4 5 5 2 6,
    QdP5W03.p5Pt5 5 2 0 3 4,
    QdP5W03.p5Pt5 5 3 5 2 6,
    QdP5W03.p5Pt5 5 4 2 4 3,
    QdP5W03.p5Pt5 6 2 2 2 3,
    QdP5W03.p5Pt5 6 3 5 1 4,
    QdP5W03.p5Pt5 6 4 0 3 5,
    QdP5W03.p5Pt5 6 4 1 5 6,
    QdP5W03.p5Pt5 6 6 0 4 5
  ]

def sH6 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 0 4,
    QdP5W03.p5Pt5 0 0 2 1 3,
    QdP5W03.p5Pt5 0 0 4 2 2,
    QdP5W03.p5Pt5 0 0 5 5 0,
    QdP5W03.p5Pt5 0 0 6 3 0,
    QdP5W03.p5Pt5 0 1 0 1 2,
    QdP5W03.p5Pt5 0 1 1 4 1,
    QdP5W03.p5Pt5 0 1 2 2 1,
    QdP5W03.p5Pt5 0 1 3 5 0,
    QdP5W03.p5Pt5 0 1 3 6 5,
    QdP5W03.p5Pt5 0 1 4 3 0,
    QdP5W03.p5Pt5 0 1 5 0 4,
    QdP5W03.p5Pt5 0 2 0 3 5,
    QdP5W03.p5Pt5 0 2 1 5 6,
    QdP5W03.p5Pt5 0 2 1 6 4,
    QdP5W03.p5Pt5 0 2 2 3 6,
    QdP5W03.p5Pt5 0 2 2 4 4,
    QdP5W03.p5Pt5 0 2 3 0 3,
    QdP5W03.p5Pt5 0 2 5 1 2,
    QdP5W03.p5Pt5 0 2 6 4 0,
    QdP5W03.p5Pt5 0 3 0 4 3,
    QdP5W03.p5Pt5 0 3 1 0 2,
    QdP5W03.p5Pt5 0 3 5 2 0,
    QdP5W03.p5Pt5 0 3 6 6 3,
    QdP5W03.p5Pt5 0 4 1 0 0,
    QdP5W03.p5Pt5 0 4 1 1 5,
    QdP5W03.p5Pt5 0 4 2 4 4,
    QdP5W03.p5Pt5 0 4 3 2 4,
    QdP5W03.p5Pt5 0 4 3 2 6,
    QdP5W03.p5Pt5 0 4 4 5 3,
    QdP5W03.p5Pt5 0 4 6 6 1,
    QdP5W03.p5Pt5 0 5 0 4 3,
    QdP5W03.p5Pt5 0 5 2 5 2,
    QdP5W03.p5Pt5 0 5 3 3 2,
    QdP5W03.p5Pt5 0 5 4 6 1,
    QdP5W03.p5Pt5 0 5 6 0 6,
    QdP5W03.p5Pt5 0 5 6 1 4,
    QdP5W03.p5Pt5 0 6 1 3 1,
    QdP5W03.p5Pt5 0 6 2 0 5,
    QdP5W03.p5Pt5 0 6 2 6 0,
    QdP5W03.p5Pt5 0 6 4 0 6,
    QdP5W03.p5Pt5 0 6 5 4 3,
    QdP5W03.p5Pt5 1 0 0 1 0,
    QdP5W03.p5Pt5 1 0 0 2 5,
    QdP5W03.p5Pt5 1 0 1 4 6,
    QdP5W03.p5Pt5 1 0 1 5 4,
    QdP5W03.p5Pt5 1 0 2 2 6,
    QdP5W03.p5Pt5 1 0 2 3 4,
    QdP5W03.p5Pt5 1 0 3 6 3,
    QdP5W03.p5Pt5 1 0 5 0 2,
    QdP5W03.p5Pt5 1 0 6 4 5,
    QdP5W03.p5Pt5 1 1 1 6 2,
    QdP5W03.p5Pt5 1 1 3 0 1,
    QdP5W03.p5Pt5 1 1 4 4 5,
    QdP5W03.p5Pt5 1 1 5 1 0,
    QdP5W03.p5Pt5 1 1 5 2 5,
    QdP5W03.p5Pt5 1 1 6 5 3,
    QdP5W03.p5Pt5 1 2 1 0 0,
    QdP5W03.p5Pt5 1 2 1 1 5,
    QdP5W03.p5Pt5 1 2 3 1 6,
    QdP5W03.p5Pt5 1 2 4 5 3,
    QdP5W03.p5Pt5 1 2 5 3 3,
    QdP5W03.p5Pt5 1 3 1 2 3,
    QdP5W03.p5Pt5 1 3 3 3 2,
    QdP5W03.p5Pt5 1 3 4 6 1,
    QdP5W03.p5Pt5 1 3 6 1 4,
    QdP5W03.p5Pt5 1 4 0 4 1,
    QdP5W03.p5Pt5 1 4 1 2 1,
    QdP5W03.p5Pt5 1 4 2 5 0,
    QdP5W03.p5Pt5 1 4 2 6 5,
    QdP5W03.p5Pt5 1 4 6 1 2,
    QdP5W03.p5Pt5 1 5 0 5 6,
    QdP5W03.p5Pt5 1 5 1 3 6,
    QdP5W03.p5Pt5 1 5 2 0 3,
    QdP5W03.p5Pt5 1 5 4 1 2,
    QdP5W03.p5Pt5 1 5 5 4 1,
    QdP5W03.p5Pt5 1 5 5 5 6,
    QdP5W03.p5Pt5 1 5 6 2 0,
    QdP5W03.p5Pt5 1 6 0 0 2,
    QdP5W03.p5Pt5 1 6 2 1 1,
    QdP5W03.p5Pt5 1 6 3 4 0,
    QdP5W03.p5Pt5 1 6 4 2 0,
    QdP5W03.p5Pt5 1 6 4 3 5,
    QdP5W03.p5Pt5 1 6 5 6 4,
    QdP5W03.p5Pt5 2 0 0 3 1,
    QdP5W03.p5Pt5 2 0 1 0 5,
    QdP5W03.p5Pt5 2 0 1 6 0,
    QdP5W03.p5Pt5 2 0 3 0 6,
    QdP5W03.p5Pt5 2 0 3 1 4,
    QdP5W03.p5Pt5 2 0 4 4 3,
    QdP5W03.p5Pt5 2 0 5 2 3,
    QdP5W03.p5Pt5 2 0 6 5 1,
    QdP5W03.p5Pt5 2 1 1 1 3,
    QdP5W03.p5Pt5 2 1 2 4 2,
    QdP5W03.p5Pt5 2 1 3 2 2,
    QdP5W03.p5Pt5 2 1 4 5 1,
    QdP5W03.p5Pt5 2 1 5 3 1,
    QdP5W03.p5Pt5 2 1 6 6 6,
    QdP5W03.p5Pt5 2 2 0 4 1,
    QdP5W03.p5Pt5 2 2 1 2 1,
    QdP5W03.p5Pt5 2 2 2 5 0,
    QdP5W03.p5Pt5 2 2 4 0 4,
    QdP5W03.p5Pt5 2 2 4 6 6,
    QdP5W03.p5Pt5 2 2 6 1 2,
    QdP5W03.p5Pt5 2 3 0 5 6,
    QdP5W03.p5Pt5 2 3 0 6 4,
    QdP5W03.p5Pt5 2 3 2 0 3,
    QdP5W03.p5Pt5 2 3 4 1 2,
    QdP5W03.p5Pt5 2 3 5 4 1,
    QdP5W03.p5Pt5 2 3 6 2 0,
    QdP5W03.p5Pt5 2 4 0 6 2,
    QdP5W03.p5Pt5 2 4 2 0 1,
    QdP5W03.p5Pt5 2 4 4 2 0,
    QdP5W03.p5Pt5 2 4 4 2 5,
    QdP5W03.p5Pt5 2 4 5 5 4,
    QdP5W03.p5Pt5 2 4 6 3 3,
    QdP5W03.p5Pt5 2 5 0 0 0,
    QdP5W03.p5Pt5 2 5 0 1 5,
    QdP5W03.p5Pt5 2 5 2 2 4,
    QdP5W03.p5Pt5 2 5 3 5 3,
    QdP5W03.p5Pt5 2 5 4 3 3,
    QdP5W03.p5Pt5 2 5 5 6 2,
    QdP5W03.p5Pt5 2 6 0 2 3,
    QdP5W03.p5Pt5 2 6 1 5 2,
    QdP5W03.p5Pt5 2 6 2 3 2,
    QdP5W03.p5Pt5 2 6 3 6 1,
    QdP5W03.p5Pt5 2 6 5 1 5,
    QdP5W03.p5Pt5 2 6 6 4 3,
    QdP5W03.p5Pt5 3 0 1 1 1,
    QdP5W03.p5Pt5 3 0 2 4 0,
    QdP5W03.p5Pt5 3 0 2 5 5,
    QdP5W03.p5Pt5 3 0 3 2 0,
    QdP5W03.p5Pt5 3 0 3 3 5,
    QdP5W03.p5Pt5 3 0 4 5 6,
    QdP5W03.p5Pt5 3 0 4 6 4,
    QdP5W03.p5Pt5 3 0 5 3 6,
    QdP5W03.p5Pt5 3 0 6 0 2,
    QdP5W03.p5Pt5 3 1 0 4 6,
    QdP5W03.p5Pt5 3 1 0 5 4,
    QdP5W03.p5Pt5 3 1 1 3 4,
    QdP5W03.p5Pt5 3 1 2 6 3,
    QdP5W03.p5Pt5 3 1 4 0 2,
    QdP5W03.p5Pt5 3 1 6 1 0,
    QdP5W03.p5Pt5 3 2 0 6 2,
    QdP5W03.p5Pt5 3 2 2 0 1,
    QdP5W03.p5Pt5 3 2 3 4 5,
    QdP5W03.p5Pt5 3 2 4 2 5,
    QdP5W03.p5Pt5 3 2 5 5 4,
    QdP5W03.p5Pt5 3 2 6 2 5,
    QdP5W03.p5Pt5 3 2 6 3 3,
    QdP5W03.p5Pt5 3 3 2 1 6,
    QdP5W03.p5Pt5 3 3 2 2 4,
    QdP5W03.p5Pt5 3 3 3 5 3,
    QdP5W03.p5Pt5 3 3 4 3 3,
    QdP5W03.p5Pt5 3 3 5 6 2,
    QdP5W03.p5Pt5 3 4 0 1 3,
    QdP5W03.p5Pt5 3 4 1 4 2,
    QdP5W03.p5Pt5 3 4 3 5 1,
    QdP5W03.p5Pt5 3 4 5 6 0,
    QdP5W03.p5Pt5 3 5 0 2 1,
    QdP5W03.p5Pt5 3 5 1 6 5,
    QdP5W03.p5Pt5 3 5 2 3 0,
    QdP5W03.p5Pt5 3 5 3 0 4,
    QdP5W03.p5Pt5 3 5 3 6 6,
    QdP5W03.p5Pt5 3 5 6 4 1,
    QdP5W03.p5Pt5 3 6 0 3 6,
    QdP5W03.p5Pt5 3 6 1 0 3,
    QdP5W03.p5Pt5 3 6 3 1 2,
    QdP5W03.p5Pt5 3 6 5 2 1,
    QdP5W03.p5Pt5 3 6 6 5 6,
    QdP5W03.p5Pt5 3 6 6 6 4,
    QdP5W03.p5Pt5 4 0 0 5 2,
    QdP5W03.p5Pt5 4 0 2 6 1,
    QdP5W03.p5Pt5 4 0 4 0 0,
    QdP5W03.p5Pt5 4 0 4 1 5,
    QdP5W03.p5Pt5 4 0 5 4 4,
    QdP5W03.p5Pt5 4 0 6 1 5,
    QdP5W03.p5Pt5 4 0 6 2 3,
    QdP5W03.p5Pt5 4 1 2 0 6,
    QdP5W03.p5Pt5 4 1 2 1 4,
    QdP5W03.p5Pt5 4 1 3 4 3,
    QdP5W03.p5Pt5 4 1 5 5 2,
    QdP5W03.p5Pt5 4 1 6 3 1,
    QdP5W03.p5Pt5 4 2 0 0 5,
    QdP5W03.p5Pt5 4 2 0 1 3,
    QdP5W03.p5Pt5 4 2 1 4 2,
    QdP5W03.p5Pt5 4 2 2 2 2,
    QdP5W03.p5Pt5 4 2 4 3 1,
    QdP5W03.p5Pt5 4 2 5 0 5,
    QdP5W03.p5Pt5 4 2 5 6 0,
    QdP5W03.p5Pt5 4 3 0 2 1,
    QdP5W03.p5Pt5 4 3 1 5 0,
    QdP5W03.p5Pt5 4 3 1 5 5,
    QdP5W03.p5Pt5 4 3 2 3 0,
    QdP5W03.p5Pt5 4 3 3 0 4,
    QdP5W03.p5Pt5 4 3 3 6 6,
    QdP5W03.p5Pt5 4 3 5 1 3,
    QdP5W03.p5Pt5 4 3 6 4 1,
    QdP5W03.p5Pt5 4 4 3 0 2,
    QdP5W03.p5Pt5 4 4 4 3 1,
    QdP5W03.p5Pt5 4 4 5 1 1,
    QdP5W03.p5Pt5 4 4 6 5 4,
    QdP5W03.p5Pt5 4 5 1 0 1,
    QdP5W03.p5Pt5 4 5 2 4 5,
    QdP5W03.p5Pt5 4 5 3 1 0,
    QdP5W03.p5Pt5 4 5 3 2 5,
    QdP5W03.p5Pt5 4 5 4 4 6,
    QdP5W03.p5Pt5 4 5 5 3 4,
    QdP5W03.p5Pt5 4 5 6 6 2,
    QdP5W03.p5Pt5 4 6 0 4 4,
    QdP5W03.p5Pt5 4 6 1 1 6,
    QdP5W03.p5Pt5 4 6 1 2 4,
    QdP5W03.p5Pt5 4 6 2 5 3,
    QdP5W03.p5Pt5 4 6 3 3 3,
    QdP5W03.p5Pt5 4 6 4 6 2,
    QdP5W03.p5Pt5 4 6 6 0 0,
    QdP5W03.p5Pt5 5 0 2 1 2,
    QdP5W03.p5Pt5 5 0 3 4 1,
    QdP5W03.p5Pt5 5 0 4 2 1,
    QdP5W03.p5Pt5 5 0 5 5 0,
    QdP5W03.p5Pt5 5 1 0 1 1,
    QdP5W03.p5Pt5 5 1 1 4 0,
    QdP5W03.p5Pt5 5 1 1 5 5,
    QdP5W03.p5Pt5 5 1 2 2 0,
    QdP5W03.p5Pt5 5 1 2 3 5,
    QdP5W03.p5Pt5 5 1 3 5 6,
    QdP5W03.p5Pt5 5 1 4 3 6,
    QdP5W03.p5Pt5 5 1 5 0 3,
    QdP5W03.p5Pt5 5 2 0 2 6,
    QdP5W03.p5Pt5 5 2 1 6 3,
    QdP5W03.p5Pt5 5 2 3 0 2,
    QdP5W03.p5Pt5 5 2 5 1 1,
    QdP5W03.p5Pt5 5 3 1 0 1,
    QdP5W03.p5Pt5 5 3 3 1 0,
    QdP5W03.p5Pt5 5 3 4 5 4,
    QdP5W03.p5Pt5 5 3 5 3 4,
    QdP5W03.p5Pt5 5 3 6 6 2,
    QdP5W03.p5Pt5 5 4 1 0 6,
    QdP5W03.p5Pt5 5 4 1 1 4,
    QdP5W03.p5Pt5 5 4 3 2 3,
    QdP5W03.p5Pt5 5 4 4 5 2,
    QdP5W03.p5Pt5 5 5 0 2 2,
    QdP5W03.p5Pt5 5 5 0 4 2,
    QdP5W03.p5Pt5 5 5 4 0 5,
    QdP5W03.p5Pt5 5 5 4 6 0,
    QdP5W03.p5Pt5 5 5 6 1 4,
    QdP5W03.p5Pt5 5 6 0 3 0,
    QdP5W03.p5Pt5 5 6 0 5 0,
    QdP5W03.p5Pt5 5 6 0 6 5,
    QdP5W03.p5Pt5 5 6 2 0 4,
    QdP5W03.p5Pt5 5 6 2 6 6,
    QdP5W03.p5Pt5 5 6 4 1 3,
    QdP5W03.p5Pt5 6 0 0 5 3,
    QdP5W03.p5Pt5 6 0 1 3 3,
    QdP5W03.p5Pt5 6 0 2 6 2,
    QdP5W03.p5Pt5 6 0 6 1 6,
    QdP5W03.p5Pt5 6 0 6 2 4,
    QdP5W03.p5Pt5 6 1 0 6 1,
    QdP5W03.p5Pt5 6 1 2 0 0,
    QdP5W03.p5Pt5 6 1 2 1 5,
    QdP5W03.p5Pt5 6 1 4 1 6,
    QdP5W03.p5Pt5 6 1 4 2 4,
    QdP5W03.p5Pt5 6 1 4 4 4,
    QdP5W03.p5Pt5 6 1 5 5 2,
    QdP5W03.p5Pt5 6 1 6 3 2,
    QdP5W03.p5Pt5 6 2 0 0 6,
    QdP5W03.p5Pt5 6 2 0 1 4,
    QdP5W03.p5Pt5 6 2 3 5 2,
    QdP5W03.p5Pt5 6 2 4 3 2,
    QdP5W03.p5Pt5 6 2 5 6 0,
    QdP5W03.p5Pt5 6 3 0 2 2,
    QdP5W03.p5Pt5 6 3 1 5 1,
    QdP5W03.p5Pt5 6 3 3 0 5,
    QdP5W03.p5Pt5 6 3 3 6 0,
    QdP5W03.p5Pt5 6 4 0 2 0,
    QdP5W03.p5Pt5 6 4 1 6 4,
    QdP5W03.p5Pt5 6 4 3 0 3,
    QdP5W03.p5Pt5 6 4 5 1 2,
    QdP5W03.p5Pt5 6 5 1 0 2,
    QdP5W03.p5Pt5 6 5 3 1 1,
    QdP5W03.p5Pt5 6 5 4 5 5,
    QdP5W03.p5Pt5 6 5 5 3 5,
    QdP5W03.p5Pt5 6 5 6 6 3,
    QdP5W03.p5Pt5 6 6 1 2 5,
    QdP5W03.p5Pt5 6 6 2 4 6,
    QdP5W03.p5Pt5 6 6 2 5 4,
    QdP5W03.p5Pt5 6 6 3 2 6,
    QdP5W03.p5Pt5 6 6 3 3 4,
    QdP5W03.p5Pt5 6 6 4 6 3,
    QdP5W03.p5Pt5 6 6 6 0 1
  ]
def sF6 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 3 5 6 5,
    QdP5W03.p5Pt5 1 3 4 4 6,
    QdP5W03.p5Pt5 3 4 0 3 5,
    QdP5W03.p5Pt5 4 4 6 1 6,
    QdP5W03.p5Pt5 5 3 1 3 4,
    QdP5W03.p5Pt5 6 0 6 4 5,
    QdP5W03.p5Pt5 6 4 3 4 0,
    QdP5W03.p5Pt5 6 4 5 3 2
  ]

def sH7 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 0 0 6 6,
    QdP5W03.p5Pt5 0 2 6 5 5,
    QdP5W03.p5Pt5 0 3 4 4 0,
    QdP5W03.p5Pt5 0 3 4 5 5,
    QdP5W03.p5Pt5 0 3 5 3 5,
    QdP5W03.p5Pt5 0 6 6 2 2,
    QdP5W03.p5Pt5 1 3 6 0 6,
    QdP5W03.p5Pt5 1 4 4 0 4,
    QdP5W03.p5Pt5 1 4 4 0 6,
    QdP5W03.p5Pt5 1 5 6 3 5,
    QdP5W03.p5Pt5 2 2 3 3 0,
    QdP5W03.p5Pt5 2 4 3 4 5,
    QdP5W03.p5Pt5 5 0 5 6 5,
    QdP5W03.p5Pt5 5 2 6 4 6,
    QdP5W03.p5Pt5 5 2 6 5 4,
    QdP5W03.p5Pt5 5 3 3 2 5,
    QdP5W03.p5Pt5 5 3 4 4 6,
    QdP5W03.p5Pt5 5 4 6 6 0,
    QdP5W03.p5Pt5 5 5 2 3 1,
    QdP5W03.p5Pt5 5 5 2 5 1,
    QdP5W03.p5Pt5 5 6 5 4 2,
    QdP5W03.p5Pt5 6 3 2 3 1,
    QdP5W03.p5Pt5 6 4 6 4 0,
    QdP5W03.p5Pt5 6 4 6 5 5,
    QdP5W03.p5Pt5 6 5 4 4 0,
    QdP5W03.p5Pt5 6 5 5 2 0
  ]
def sF7 : List Z5 :=
  [
    QdP5W03.p5Pt5 2 3 5 4 6,
    QdP5W03.p5Pt5 3 4 0 3 5,
    QdP5W03.p5Pt5 4 4 6 1 6,
    QdP5W03.p5Pt5 5 3 1 3 4,
    QdP5W03.p5Pt5 6 0 6 4 5,
    QdP5W03.p5Pt5 6 3 5 0 5,
    QdP5W03.p5Pt5 6 4 2 4 6,
    QdP5W03.p5Pt5 6 4 5 3 2
  ]

def sH8 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 4 5 3 3,
    QdP5W03.p5Pt5 2 3 1 3 6,
    QdP5W03.p5Pt5 2 3 1 4 4,
    QdP5W03.p5Pt5 2 5 1 4 4,
    QdP5W03.p5Pt5 3 2 5 4 6,
    QdP5W03.p5Pt5 3 3 0 0 0,
    QdP5W03.p5Pt5 3 4 5 0 5,
    QdP5W03.p5Pt5 4 4 0 2 6,
    QdP5W03.p5Pt5 4 4 0 3 4,
    QdP5W03.p5Pt5 4 4 6 4 6,
    QdP5W03.p5Pt5 4 5 5 2 6,
    QdP5W03.p5Pt5 5 2 0 3 4,
    QdP5W03.p5Pt5 5 3 5 2 6,
    QdP5W03.p5Pt5 5 4 2 4 3,
    QdP5W03.p5Pt5 6 2 2 2 3,
    QdP5W03.p5Pt5 6 3 5 1 4,
    QdP5W03.p5Pt5 6 4 0 3 5,
    QdP5W03.p5Pt5 6 4 1 5 6,
    QdP5W03.p5Pt5 6 6 0 4 5
  ]
def sF8 : List Z5 :=
  [
    QdP5W03.p5Pt5 0 3 5 6 5,
    QdP5W03.p5Pt5 1 3 4 4 6,
    QdP5W03.p5Pt5 2 4 6 3 5,
    QdP5W03.p5Pt5 5 3 2 3 5,
    QdP5W03.p5Pt5 5 4 6 0 6,
    QdP5W03.p5Pt5 6 1 6 5 5,
    QdP5W03.p5Pt5 6 4 3 4 0,
    QdP5W03.p5Pt5 6 5 5 3 1
  ]

theorem sH0_length : sH0.length = 32 := rfl
theorem sF0_length : sF0.length = 367 := rfl
theorem sH1_length : sH1.length = 327 := rfl
theorem sF1_length : sF1.length = 359 := rfl
theorem sH2_length : sH2.length = 3 := rfl
theorem sF2_length : sF2.length = 348 := rfl
theorem sH3_length : sH3.length = 5 := rfl
theorem sF3_length : sF3.length = 341 := rfl
theorem sH4_length : sH4.length = 5 := rfl
theorem sF4_length : sF4.length = 26 := rfl
theorem sH5_length : sH5.length = 3 := rfl
theorem sF5_length : sF5.length = 19 := rfl
theorem sH6_length : sH6.length = 290 := rfl
theorem sF6_length : sF6.length = 8 := rfl
theorem sH7_length : sH7.length = 26 := rfl
theorem sF7_length : sF7.length = 8 := rfl
theorem sH8_length : sH8.length = 19 := rfl
theorem sF8_length : sF8.length = 8 := rfl
theorem sH2_check : QdP5W03.p5FastCheck sH2 = true := by decide
theorem sH3_check : QdP5W03.p5FastCheck sH3 = true := by decide
theorem sH4_check : QdP5W03.p5FastCheck sH4 = true := by decide
theorem sH5_check : QdP5W03.p5FastCheck sH5 = true := by decide
theorem sF6_check : QdP5W03.p5FastCheck sF6 = true := by decide
theorem sF7_check : QdP5W03.p5FastCheck sF7 = true := by decide
theorem sF8_check : QdP5W03.p5FastCheck sF8 = true := by decide
theorem sH2_pack : Pod5Comp.z7Packing 5 sH2 :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sH2 sH2_check)
theorem sH3_pack : Pod5Comp.z7Packing 5 sH3 :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sH3 sH3_check)
theorem sH4_pack : Pod5Comp.z7Packing 5 sH4 :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sH4 sH4_check)
theorem sH5_pack : Pod5Comp.z7Packing 5 sH5 :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sH5 sH5_check)
theorem sF6_pack : Pod5Comp.z7Packing 5 sF6 :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sF6 sF6_check)
theorem sF7_pack : Pod5Comp.z7Packing 5 sF7 :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sF7 sF7_check)
theorem sF8_pack : Pod5Comp.z7Packing 5 sF8 :=
  packing_of_w03 (QdP5W03.p5FastCheck_sound sF8 sF8_check)

theorem flatten_nine_length {α : Type} (a b c d e f g h i : List α) :
    ([a,b,c,d,e,f,g,h,i] : List (List α)).flatten.length =
      a.length + b.length + c.length + d.length + e.length + f.length +
      g.length + h.length + i.length := by
  simp [List.flatten]
  omega

def pieces9 : List (List (Pod5Comp.Z7Point 5) × List (Pod5Comp.Z7Point 5)) :=
  [(sH0,sF0),(sH1,sF1),(sH2,sF2),(sH3,sF3),(sH4,sF4),
   (sH5,sF5),(sH6,sF6),(sH7,sF7),(sH8,sF8)]

theorem rectUnion_nine_length (H0 F0 H1 F1 H2 F2 H3 F3 H4 F4 H5 F5 H6 F6 H7 F7 H8 F8 : List (Pod5Comp.Z7Point 5)) :
    (Pod5Comp.rectUnion
      [(H0,F0),(H1,F1),(H2,F2),(H3,F3),(H4,F4),(H5,F5),(H6,F6),(H7,F7),(H8,F8)]).length =
      H0.length*F0.length + H1.length*F1.length + H2.length*F2.length +
      H3.length*F3.length + H4.length*F4.length + H5.length*F5.length +
      H6.length*F6.length + H7.length*F7.length + H8.length*F8.length := by
  have hm : ([(H0,F0),(H1,F1),(H2,F2),(H3,F3),(H4,F4),(H5,F5),(H6,F6),(H7,F7),(H8,F8)].map Pod5Comp.rectList) =
      [Pod5Comp.prodList H0 F0, Pod5Comp.prodList H1 F1, Pod5Comp.prodList H2 F2,
       Pod5Comp.prodList H3 F3, Pod5Comp.prodList H4 F4, Pod5Comp.prodList H5 F5,
       Pod5Comp.prodList H6 F6, Pod5Comp.prodList H7 F7, Pod5Comp.prodList H8 F8] := rfl
  rw [Pod5Comp.rectUnion, hm, flatten_nine_length,
      Pod5Comp.prodList_length H0 F0, Pod5Comp.prodList_length H1 F1,
      Pod5Comp.prodList_length H2 F2, Pod5Comp.prodList_length H3 F3,
      Pod5Comp.prodList_length H4 F4, Pod5Comp.prodList_length H5 F5,
      Pod5Comp.prodList_length H6 F6, Pod5Comp.prodList_length H7 F7,
      Pod5Comp.prodList_length H8 F8]

theorem sD10_length : (Pod5Comp.rectUnion pieces9).length = 134753 := by
  have h : (Pod5Comp.rectUnion pieces9).length =
      sH0.length*sF0.length + sH1.length*sF1.length + sH2.length*sF2.length +
      sH3.length*sF3.length + sH4.length*sF4.length + sH5.length*sF5.length +
      sH6.length*sF6.length + sH7.length*sF7.length + sH8.length*sF8.length :=
    rectUnion_nine_length sH0 sF0 sH1 sF1 sH2 sF2 sH3 sF3 sH4 sF4 sH5 sF5 sH6 sF6 sH7 sF7 sH8 sF8
  rw [h, sH0_length, sF0_length, sH1_length, sF1_length, sH2_length, sF2_length,
      sH3_length, sF3_length, sH4_length, sF4_length, sH5_length, sF5_length,
      sH6_length, sF6_length, sH7_length, sF7_length, sH8_length, sF8_length]

/-- Conditional reduction theorem for the exact 9-rectangle decomposition. -/
theorem qdP5W08_d10_reduction
    (hpack : ∀ p ∈ pieces9, Pod5Comp.z7Packing 5 p.1 ∧ Pod5Comp.z7Packing 5 p.2)
    (hcross : pieces9.Pairwise Pod5Comp.rectNonconflict) :
    Pod5Comp.z7Packing 10 (Pod5Comp.rectUnion pieces9) ∧
    (Pod5Comp.rectUnion pieces9).length = 134753 :=
  ⟨Pod5Comp.z7Packing_rectUnion pieces9 hpack hcross, sD10_length⟩

theorem qdP5W08_d10_exists_of
    (hpack : ∀ p ∈ pieces9, Pod5Comp.z7Packing 5 p.1 ∧ Pod5Comp.z7Packing 5 p.2)
    (hcross : pieces9.Pairwise Pod5Comp.rectNonconflict) :
    ∃ S : List (Pod5Comp.Z7Point 10),
      Pod5Comp.z7Packing 10 S ∧ S.length = 134753 :=
  ⟨Pod5Comp.rectUnion pieces9, qdP5W08_d10_reduction hpack hcross⟩

end QdP5W08

#print axioms QdP5W08.conflict_iff_comp
#print axioms QdP5W08.packing_of_w03
#print axioms QdP5W08.flatten_nine_length
#print axioms QdP5W08.rectUnion_nine_length
#print axioms QdP5W08.sD10_length
#print axioms QdP5W08.qdP5W08_d10_reduction
#print axioms QdP5W08.qdP5W08_d10_exists_of
#print axioms QdP5W08.sH2_check
#print axioms QdP5W08.sH3_check
#print axioms QdP5W08.sH4_check
#print axioms QdP5W08.sH5_check
#print axioms QdP5W08.sF6_check
#print axioms QdP5W08.sF7_check
#print axioms QdP5W08.sF8_check
#print axioms QdP5W08.sH2_pack
#print axioms QdP5W08.sH3_pack
#print axioms QdP5W08.sH4_pack
#print axioms QdP5W08.sH5_pack
#print axioms QdP5W08.sF6_pack
#print axioms QdP5W08.sF7_pack
#print axioms QdP5W08.sF8_pack

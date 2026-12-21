import Init
import Init.Omega
set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace Pod5

def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

def okV (v : Nat) : Bool := ((0x21C2 >>> v) &&& 1) == 1

def close3 (x y : Nat) : Bool :=
  let z := x + (0x777 - y)
  okV (z &&& 15) && okV ((z >>> 4) &&& 15) && okV ((z >>> 8) &&& 15)

def enc3 (a b c : Fin 7) : Nat := a.val + 16*b.val + 256*c.val

theorem land15 (x : Nat) : x &&& 15 = x % 16 := by
  simpa using (Nat.and_two_pow_sub_one_eq_mod x 4)

theorem shr4 (x : Nat) : x >>> 4 = x / 16 := by
  simpa using (Nat.shiftRight_eq_div_pow x 4)

theorem shr8 (x : Nat) : x >>> 8 = x / 256 := by
  simpa using (Nat.shiftRight_eq_div_pow x 8)

theorem coord_close (a b : Fin 7) :
    okV (a.val + 7 - b.val) = true ↔ p5Cyc 7 a.val b.val < 2 := by
  revert a b
  decide

theorem close3_enc3 (a b c d e f : Fin 7) :
    close3 (enc3 a b c) (enc3 d e f) = true ↔
      (p5Cyc 7 a.val d.val < 2 ∧ p5Cyc 7 b.val e.val < 2 ∧ p5Cyc 7 c.val f.val < 2) := by
  have ha := a.isLt; have hb := b.isLt; have hc := c.isLt
  have hd := d.isLt; have he := e.isLt; have hf := f.isLt
  have hz : enc3 a b c + (0x777 - enc3 d e f)
      = (a.val + 7 - d.val) + 16*(b.val + 7 - e.val) + 256*(c.val + 7 - f.val) := by
    simp only [enc3]; omega
  have h0 : (enc3 a b c + (0x777 - enc3 d e f)) &&& 15 = a.val + 7 - d.val := by
    rw [hz, land15]; omega
  have h4 : ((enc3 a b c + (0x777 - enc3 d e f)) >>> 4) &&& 15 = b.val + 7 - e.val := by
    rw [hz, shr4, land15]; omega
  have h8 : ((enc3 a b c + (0x777 - enc3 d e f)) >>> 8) &&& 15 = c.val + 7 - f.val := by
    rw [hz, shr8, land15]; omega
  simp only [close3]
  rw [h0, h4, h8]
  rw [Bool.and_eq_true, Bool.and_eq_true, coord_close, coord_close, coord_close]
  constructor
  · intro ⟨⟨h1,h2⟩,h3⟩; exact ⟨h1,h2,h3⟩
  · intro ⟨h1,h2,h3⟩; exact ⟨⟨h1,h2⟩,h3⟩

def Valid3 (x : Nat) : Prop := x < 4096 ∧ x % 16 ≤ 6 ∧ (x / 16) % 16 ≤ 6 ∧ (x / 256) % 16 ≤ 6

theorem close3_iff_valid (x y : Nat) (hx : Valid3 x) (hy : Valid3 y) :
    close3 x y = true ↔
      p5Cyc 7 (x % 16) (y % 16) < 2 ∧ p5Cyc 7 ((x / 16) % 16) ((y / 16) % 16) < 2 ∧
      p5Cyc 7 ((x / 256) % 16) ((y / 256) % 16) < 2 := by
  obtain ⟨hx1, hx2, hx3, hx4⟩ := hx
  obtain ⟨hy1, hy2, hy3, hy4⟩ := hy
  have hx0 : x % 16 < 7 := by omega
  have hx1' : (x / 16) % 16 < 7 := by omega
  have hx2' : (x / 256) % 16 < 7 := by omega
  have hy0 : y % 16 < 7 := by omega
  have hy1' : (y / 16) % 16 < 7 := by omega
  have hy2' : (y / 256) % 16 < 7 := by omega
  let a0 : Fin 7 := ⟨x % 16, hx0⟩
  let a1 : Fin 7 := ⟨(x / 16) % 16, hx1'⟩
  let a2 : Fin 7 := ⟨(x / 256) % 16, hx2'⟩
  let b0 : Fin 7 := ⟨y % 16, hy0⟩
  let b1 : Fin 7 := ⟨(y / 16) % 16, hy1'⟩
  let b2 : Fin 7 := ⟨(y / 256) % 16, hy2'⟩
  have hxeq : x = enc3 a0 a1 a2 := by
    simp only [enc3, a0, a1, a2]; omega
  have hyeq : y = enc3 b0 b1 b2 := by
    simp only [enc3, b0, b1, b2]; omega
  have hlhs : close3 x y = close3 (enc3 a0 a1 a2) (enc3 b0 b1 b2) := by rw [hxeq, hyeq]
  rw [hlhs, close3_enc3]



/-! ## Cyclic neighbours on `Fin 7` and finite closeness facts -/

def next7 : Fin 7 → Fin 7 := fun a =>
  match a.val with
  | 0 => 1 | 1 => 2 | 2 => 3 | 3 => 4 | 4 => 5 | 5 => 6 | _ => 0

def prev7 : Fin 7 → Fin 7 := fun a =>
  match a.val with
  | 0 => 6 | 1 => 0 | 2 => 1 | 3 => 2 | 4 => 3 | 5 => 4 | _ => 5

def idx7 : List (Fin 7) := [0, 1, 2, 3, 4, 5, 6]

theorem mem_idx7 (a : Fin 7) : a ∈ idx7 := by
  have h : ∀ b : Fin 7, b ∈ idx7 := by decide
  exact h a

theorem p5Cyc7_symm_fin (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b; decide

theorem p5Cyc7_self_fin (a : Fin 7) : p5Cyc 7 a.val a.val < 2 := by
  revert a; decide

theorem p5Cyc7_symm_nat (a b : Nat) (ha : a < 7) (hb : b < 7) :
    p5Cyc 7 a b = p5Cyc 7 b a := by
  have := p5Cyc7_symm_fin ⟨a, ha⟩ ⟨b, hb⟩
  simpa using this

theorem fin_close_cases (a b : Fin 7) (h : p5Cyc 7 a.val b.val < 2) :
    b = a ∨ b = next7 a ∨ b = prev7 a := by
  revert a b
  decide

theorem close3_comm_valid (x y : Nat) (hx : Valid3 x) (hy : Valid3 y) :
    close3 x y = close3 y x := by
  have h1 : p5Cyc 7 (x % 16) (y % 16) < 2 ↔ p5Cyc 7 (y % 16) (x % 16) < 2 := by
    have hx0 : x % 16 < 7 := by have := hx.2.1; omega
    have hy0 : y % 16 < 7 := by have := hy.2.1; omega
    rw [p5Cyc7_symm_nat _ _ hx0 hy0]
  have h2 : p5Cyc 7 ((x / 16) % 16) ((y / 16) % 16) < 2 ↔
      p5Cyc 7 ((y / 16) % 16) ((x / 16) % 16) < 2 := by
    have hx1 : (x / 16) % 16 < 7 := by have := hx.2.2.1; omega
    have hy1 : (y / 16) % 16 < 7 := by have := hy.2.2.1; omega
    rw [p5Cyc7_symm_nat _ _ hx1 hy1]
  have h3 : p5Cyc 7 ((x / 256) % 16) ((y / 256) % 16) < 2 ↔
      p5Cyc 7 ((y / 256) % 16) ((x / 256) % 16) < 2 := by
    have hx2 : (x / 256) % 16 < 7 := by have := hx.2.2.2; omega
    have hy2 : (y / 256) % 16 < 7 := by have := hy.2.2.2; omega
    rw [p5Cyc7_symm_nat _ _ hx2 hy2]
  have hiff : (close3 x y = true) ↔ (close3 y x = true) := by
    rw [close3_iff_valid x y hx hy, close3_iff_valid y x hy hx, h1, h2, h3]
  cases hc1 : close3 x y <;> cases hc2 : close3 y x <;> simp_all

/-! ## Boolean checker primitives -/

theorem bool_and_left {a b : Bool} (h : (a && b) = true) : a = true := by
  cases a <;> simp_all

theorem bool_and_right {a b : Bool} (h : (a && b) = true) : b = true := by
  cases a <;> simp_all

theorem bool_not_true {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

def sameLeaf : List Nat → Bool
  | [] => true
  | x :: xs => xs.all (fun y => !close3 x y) && sameLeaf xs

def crossLeaf (xs ys : List Nat) : Bool :=
  xs.all (fun x => ys.all (fun y => !close3 x y))

theorem sameLeaf_sound : ∀ xs : List Nat,
    sameLeaf xs = true → xs.Pairwise (fun x y => close3 x y = false)
  | [], _ => List.Pairwise.nil
  | x :: xs, h => by
      have h1 : xs.all (fun y => !close3 x y) = true := bool_and_left h
      have h2 : sameLeaf xs = true := bool_and_right h
      rw [List.pairwise_cons]
      refine ⟨?_, sameLeaf_sound xs h2⟩
      intro y hy
      exact bool_not_true ((List.all_eq_true.mp h1) y hy)

theorem crossLeaf_sound (xs ys : List Nat) (h : crossLeaf xs ys = true) :
    ∀ x ∈ xs, ∀ y ∈ ys, close3 x y = false := by
  intro x hx y hy
  have h1 : ys.all (fun y => !close3 x y) = true := (List.all_eq_true.mp h) x hx
  exact bool_not_true ((List.all_eq_true.mp h1) y hy)

/-! ## Depth-2 nodes: children indexed by the third prefix coordinate -/

def checkSame2 (t : Fin 7 → List Nat) : Bool :=
  idx7.all (fun a => sameLeaf (t a)) &&
  idx7.all (fun a => crossLeaf (t a) (t (next7 a)))

def checkCross2 (t1 t2 : Fin 7 → List Nat) : Bool :=
  idx7.all (fun a =>
    crossLeaf (t1 a) (t2 a) &&
    crossLeaf (t1 a) (t2 (prev7 a)) &&
    crossLeaf (t1 a) (t2 (next7 a)))

abbrev Ann2 := Fin 7 × Nat
abbrev Ann1 := Fin 7 × Fin 7 × Nat
abbrev Ann0 := Fin 7 × Fin 7 × Fin 7 × Nat

def ann2 (t : Fin 7 → List Nat) : List Ann2 :=
  idx7.flatMap (fun a => (t a).map (fun s => (a, s)))

def rel2 (p q : Ann2) : Prop :=
  ¬ (p5Cyc 7 p.1.val q.1.val < 2 ∧ close3 p.2 q.2 = true)

theorem rel2_symm {p q : Ann2} (hp : Valid3 p.2) (hq : Valid3 q.2)
    (h : rel2 p q) : rel2 q p := by
  intro ⟨hc, hcl⟩
  apply h
  refine ⟨?_, ?_⟩
  · rw [p5Cyc7_symm_fin p.1 q.1]; exact hc
  · rw [close3_comm_valid p.2 q.2 hp hq]; exact hcl

theorem mem_map_ann2 {t : Fin 7 → List Nat} {a : Fin 7} {p : Ann2} :
    p ∈ (t a).map (fun s => (a, s)) ↔ p.1 = a ∧ p.2 ∈ t a := by
  simp only [List.mem_map]
  constructor
  · rintro ⟨s, hs, rfl⟩; exact ⟨rfl, hs⟩
  · rintro ⟨h1, h2⟩
    refine ⟨p.2, h2, ?_⟩
    cases p with
    | mk a' s => simp_all

theorem mem_ann2 {t : Fin 7 → List Nat} {p : Ann2} :
    p ∈ ann2 t ↔ p.1 ∈ idx7 ∧ p.2 ∈ t p.1 := by
  simp only [ann2, List.mem_flatMap, mem_map_ann2]
  constructor
  · rintro ⟨a, ha, h1, h2⟩; subst h1; exact ⟨ha, h2⟩
  · rintro ⟨ha, h2⟩; exact ⟨p.1, ha, rfl, h2⟩

theorem idx7_pairwise {P : Fin 7 → Fin 7 → Prop}
    (h : ∀ a b : Fin 7, a.val < b.val → P a b) : idx7.Pairwise P := by
  simp only [idx7, List.pairwise_cons, List.mem_cons, List.mem_nil_iff, or_false,
    forall_eq_or_imp, forall_eq]
  repeat' apply And.intro
  all_goals first
    | exact h _ _ (by decide)
    | exact fun _ hf => False.elim hf
    | exact List.Pairwise.nil

theorem checkSame2_sound (t : Fin 7 → List Nat)
    (hval : ∀ a s, s ∈ t a → Valid3 s)
    (h : checkSame2 t = true) : (ann2 t).Pairwise rel2 := by
  rw [checkSame2, Bool.and_eq_true] at h
  obtain ⟨h1, h2⟩ := h
  rw [ann2, List.pairwise_flatMap]
  constructor
  · intro a ha
    rw [List.pairwise_map]
    have hs : sameLeaf (t a) = true := (List.all_eq_true.mp h1) a ha
    refine (sameLeaf_sound (t a) hs).imp ?_
    intro x y hxy hrel
    rw [hxy] at hrel
    exact Bool.noConfusion hrel.2
  · refine idx7_pairwise (fun a1 a2 hlt => ?_)
    intro x hx y hy
    rcases x with ⟨x1, s⟩
    rcases y with ⟨y1, s'⟩
    rw [mem_map_ann2] at hx hy
    obtain ⟨hx1, hs⟩ := hx
    obtain ⟨hy1, hs'⟩ := hy
    intro ⟨hc, hcl⟩
    rw [hx1] at hc
    rw [hy1] at hc
    have hcs := fin_close_cases a1 a2 hc
    rcases hcs with heq | hnext | hprev
    · rw [heq] at hlt; omega
    · subst hnext
      have hc2 : crossLeaf (t a1) (t (next7 a1)) = true :=
        (List.all_eq_true.mp h2) a1 (mem_idx7 a1)
      have hfalse : close3 s s' = false := crossLeaf_sound _ _ hc2 _ hs _ hs'
      rw [hcl] at hfalse
      exact Bool.noConfusion hfalse
    · have hc2 : crossLeaf (t a2) (t (next7 a2)) = true :=
        (List.all_eq_true.mp h2) a2 (mem_idx7 a2)
      have hnext' : next7 a2 = a1 := by
        rw [hprev]
        have hpp : ∀ x : Fin 7, next7 (prev7 x) = x := by decide
        exact hpp a1
      rw [hnext'] at hc2
      have hcc : close3 s' s = false := crossLeaf_sound _ _ hc2 _ hs' _ hs
      rw [← close3_comm_valid s s' (hval a1 s hs) (hval a2 s' hs')] at hcc
      rw [hcl] at hcc
      exact Bool.noConfusion hcc

theorem checkCross2_sound (t1 t2 : Fin 7 → List Nat)
    (h : checkCross2 t1 t2 = true) :
    ∀ p ∈ ann2 t1, ∀ q ∈ ann2 t2, rel2 p q := by
  intro p hp q hq
  rcases p with ⟨a, s⟩
  rcases q with ⟨b, s'⟩
  rw [mem_ann2] at hp hq
  obtain ⟨ha, hs⟩ := hp
  obtain ⟨hb, hs'⟩ := hq
  intro ⟨hc, hcl⟩
  have hF : (idx7.all (fun a =>
      crossLeaf (t1 a) (t2 a) &&
      crossLeaf (t1 a) (t2 (prev7 a)) &&
      crossLeaf (t1 a) (t2 (next7 a)))) = true := h
  have hFa := (List.all_eq_true.mp hF) a (mem_idx7 a)
  rw [Bool.and_eq_true, Bool.and_eq_true] at hFa
  obtain ⟨⟨hsame, hprev⟩, hnext⟩ := hFa
  have hcs := fin_close_cases a b hc
  rcases hcs with heq | hne | hpv
  · subst heq
    have hf : close3 s s' = false := crossLeaf_sound _ _ hsame _ hs _ hs'
    rw [hcl] at hf
    exact Bool.noConfusion hf
  · subst hne
    have hf : close3 s s' = false := crossLeaf_sound _ _ hnext _ hs _ hs'
    rw [hcl] at hf
    exact Bool.noConfusion hf
  · subst hpv
    have hf : close3 s s' = false := crossLeaf_sound _ _ hprev _ hs _ hs'
    rw [hcl] at hf
    exact Bool.noConfusion hf


/-! ## Depth-1 nodes: children indexed by the first two prefix coordinates and second -/

def checkSame1 (t : Fin 7 → Fin 7 → List Nat) : Bool :=
  idx7.all (fun a => checkSame2 (t a)) &&
  idx7.all (fun a => checkCross2 (t a) (t (next7 a)))

def checkCross1 (t1 t2 : Fin 7 → Fin 7 → List Nat) : Bool :=
  idx7.all (fun a =>
    checkCross2 (t1 a) (t2 a) &&
    checkCross2 (t1 a) (t2 (prev7 a)) &&
    checkCross2 (t1 a) (t2 (next7 a)))

def ann1 (t : Fin 7 → Fin 7 → List Nat) : List Ann1 :=
  idx7.flatMap (fun a => (ann2 (t a)).map (fun q => (a, q)))

def rel1 (p q : Ann1) : Prop :=
  ¬ (p5Cyc 7 p.1.val q.1.val < 2 ∧ p5Cyc 7 p.2.1.val q.2.1.val < 2 ∧
      close3 p.2.2 q.2.2 = true)

theorem rel1_symm {p q : Ann1} (hp : Valid3 p.2.2) (hq : Valid3 q.2.2)
    (h : rel1 p q) : rel1 q p := by
  intro ⟨h1, h2, h3⟩
  apply h
  refine ⟨?_, ?_, ?_⟩
  · rw [p5Cyc7_symm_fin p.1 q.1]; exact h1
  · rw [p5Cyc7_symm_fin p.2.1 q.2.1]; exact h2
  · rw [close3_comm_valid p.2.2 q.2.2 hp hq]; exact h3

theorem mem_map_ann1 {t : Fin 7 → Fin 7 → List Nat} {a : Fin 7} {p : Ann1} :
    p ∈ (ann2 (t a)).map (fun q => (a, q)) ↔ p.1 = a ∧ p.2 ∈ ann2 (t a) := by
  simp only [List.mem_map]
  constructor
  · rintro ⟨q, hq, rfl⟩; exact ⟨rfl, hq⟩
  · rintro ⟨h1, h2⟩
    refine ⟨p.2, h2, ?_⟩
    cases p with
    | mk a' q => simp_all

theorem mem_ann1 {t : Fin 7 → Fin 7 → List Nat} {p : Ann1} :
    p ∈ ann1 t ↔ p.1 ∈ idx7 ∧ p.2 ∈ ann2 (t p.1) := by
  simp only [ann1, List.mem_flatMap, mem_map_ann1]
  constructor
  · rintro ⟨a, ha, h1, h2⟩; subst h1; exact ⟨ha, h2⟩
  · rintro ⟨ha, h2⟩; exact ⟨p.1, ha, rfl, h2⟩

theorem checkSame1_sound (t : Fin 7 → Fin 7 → List Nat)
    (hval : ∀ a b s, s ∈ t a b → Valid3 s)
    (h : checkSame1 t = true) : (ann1 t).Pairwise rel1 := by
  rw [checkSame1, Bool.and_eq_true] at h
  obtain ⟨h1, h2⟩ := h
  rw [ann1, List.pairwise_flatMap]
  constructor
  · intro a ha
    rw [List.pairwise_map]
    have hs : checkSame2 (t a) = true := (List.all_eq_true.mp h1) a ha
    have hpa := checkSame2_sound (t a) (fun b s hmem => hval a b s hmem) hs
    refine hpa.imp ?_
    intro p q hpq hrel
    exact hpq ⟨hrel.2.1, hrel.2.2⟩
  · refine idx7_pairwise (fun a1 a2 hlt => ?_)
    intro x hx y hy
    rcases x with ⟨x1, p⟩
    rcases y with ⟨y1, q⟩
    rw [mem_map_ann1] at hx hy
    obtain ⟨hx1, hp⟩ := hx
    obtain ⟨hy1, hq⟩ := hy
    dsimp only at hx1 hy1 hp hq
    rw [hx1, hy1]
    intro ⟨hc, hrest⟩
    have hcs := fin_close_cases a1 a2 hc
    rcases hcs with heq | hnext | hprev
    · rw [heq] at hlt; omega
    · subst hnext
      have hc2 : checkCross2 (t a1) (t (next7 a1)) = true :=
        (List.all_eq_true.mp h2) a1 (mem_idx7 a1)
      exact checkCross2_sound _ _ hc2 p hp q hq hrest
    · have hc2 : checkCross2 (t a2) (t (next7 a2)) = true :=
        (List.all_eq_true.mp h2) a2 (mem_idx7 a2)
      have hnext' : next7 a2 = a1 := by
        rw [hprev]
        have hpp : ∀ x : Fin 7, next7 (prev7 x) = x := by decide
        exact hpp a1
      rw [hnext'] at hc2
      have hv_p : Valid3 p.2 := by
        have hm1 := (mem_ann2.mp hp).2
        exact hval a1 p.1 p.2 hm1
      have hv_q : Valid3 q.2 := by
        have hm1 := (mem_ann2.mp hq).2
        exact hval a2 q.1 q.2 hm1
      have hrelq : rel2 q p := checkCross2_sound _ _ hc2 q hq p hp
      have hrel : rel2 p q := rel2_symm hv_q hv_p hrelq
      exact hrel hrest

theorem checkCross1_sound (t1 t2 : Fin 7 → Fin 7 → List Nat)
    (h : checkCross1 t1 t2 = true) :
    ∀ p ∈ ann1 t1, ∀ q ∈ ann1 t2, rel1 p q := by
  intro p hp q hq
  rcases p with ⟨a, p2⟩
  rcases q with ⟨b, q2⟩
  rw [mem_ann1] at hp hq
  obtain ⟨ha, hp2⟩ := hp
  obtain ⟨hb, hq2⟩ := hq
  intro ⟨hc, hrest⟩
  have hFa := (List.all_eq_true.mp h) a (mem_idx7 a)
  rw [Bool.and_eq_true, Bool.and_eq_true] at hFa
  obtain ⟨⟨hsame, hprev⟩, hnext⟩ := hFa
  have hcs := fin_close_cases a b hc
  rcases hcs with heq | hne | hpv
  · subst heq
    exact checkCross2_sound _ _ hsame p2 hp2 q2 hq2 hrest
  · subst hne
    exact checkCross2_sound _ _ hnext p2 hp2 q2 hq2 hrest
  · subst hpv
    exact checkCross2_sound _ _ hprev p2 hp2 q2 hq2 hrest

/-! ## Depth-0 root: children indexed by the first prefix coordinate -/

def checkTrie (t : Fin 7 → Fin 7 → Fin 7 → List Nat) : Bool :=
  idx7.all (fun a => checkSame1 (t a)) &&
  idx7.all (fun a => checkCross1 (t a) (t (next7 a)))

def ann0 (t : Fin 7 → Fin 7 → Fin 7 → List Nat) : List Ann0 :=
  idx7.flatMap (fun a => (ann1 (t a)).map (fun q => (a, q)))

def rel0 (p q : Ann0) : Prop :=
  ¬ (p5Cyc 7 p.1.val q.1.val < 2 ∧ p5Cyc 7 p.2.1.val q.2.1.val < 2 ∧
      p5Cyc 7 p.2.2.1.val q.2.2.1.val < 2 ∧ close3 p.2.2.2 q.2.2.2 = true)

theorem rel0_symm {p q : Ann0} (hp : Valid3 p.2.2.2) (hq : Valid3 q.2.2.2)
    (h : rel0 p q) : rel0 q p := by
  intro ⟨h1, h2, h3, h4⟩
  apply h
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [p5Cyc7_symm_fin p.1 q.1]; exact h1
  · rw [p5Cyc7_symm_fin p.2.1 q.2.1]; exact h2
  · rw [p5Cyc7_symm_fin p.2.2.1 q.2.2.1]; exact h3
  · rw [close3_comm_valid p.2.2.2 q.2.2.2 hp hq]; exact h4

theorem mem_map_ann0 {t : Fin 7 → Fin 7 → Fin 7 → List Nat} {a : Fin 7} {p : Ann0} :
    p ∈ (ann1 (t a)).map (fun q => (a, q)) ↔ p.1 = a ∧ p.2 ∈ ann1 (t a) := by
  simp only [List.mem_map]
  constructor
  · rintro ⟨q, hq, rfl⟩; exact ⟨rfl, hq⟩
  · rintro ⟨h1, h2⟩
    refine ⟨p.2, h2, ?_⟩
    cases p with
    | mk a' q => simp_all

theorem mem_ann0 {t : Fin 7 → Fin 7 → Fin 7 → List Nat} {p : Ann0} :
    p ∈ ann0 t ↔ p.1 ∈ idx7 ∧ p.2 ∈ ann1 (t p.1) := by
  simp only [ann0, List.mem_flatMap, mem_map_ann0]
  constructor
  · rintro ⟨a, ha, h1, h2⟩; subst h1; exact ⟨ha, h2⟩
  · rintro ⟨ha, h2⟩; exact ⟨p.1, ha, rfl, h2⟩

theorem checkTrie_sound (t : Fin 7 → Fin 7 → Fin 7 → List Nat)
    (hval : ∀ a b c s, s ∈ t a b c → Valid3 s)
    (h : checkTrie t = true) : (ann0 t).Pairwise rel0 := by
  rw [checkTrie, Bool.and_eq_true] at h
  obtain ⟨h1, h2⟩ := h
  rw [ann0, List.pairwise_flatMap]
  constructor
  · intro a ha
    rw [List.pairwise_map]
    have hs : checkSame1 (t a) = true := (List.all_eq_true.mp h1) a ha
    have hpa := checkSame1_sound (t a) (fun b c s hmem => hval a b c s hmem) hs
    refine hpa.imp ?_
    intro p q hpq hrel
    exact hpq ⟨hrel.2.1, hrel.2.2.1, hrel.2.2.2⟩
  · refine idx7_pairwise (fun a1 a2 hlt => ?_)
    intro x hx y hy
    rcases x with ⟨x1, p⟩
    rcases y with ⟨y1, q⟩
    rw [mem_map_ann0] at hx hy
    obtain ⟨hx1, hp⟩ := hx
    obtain ⟨hy1, hq⟩ := hy
    dsimp only at hx1 hy1 hp hq
    rw [hx1, hy1]
    intro ⟨hc, hrest⟩
    have hcs := fin_close_cases a1 a2 hc
    rcases hcs with heq | hnext | hprev
    · rw [heq] at hlt; omega
    · subst hnext
      have hc2 : checkCross1 (t a1) (t (next7 a1)) = true :=
        (List.all_eq_true.mp h2) a1 (mem_idx7 a1)
      exact checkCross1_sound _ _ hc2 p hp q hq hrest
    · have hc2 : checkCross1 (t a2) (t (next7 a2)) = true :=
        (List.all_eq_true.mp h2) a2 (mem_idx7 a2)
      have hnext' : next7 a2 = a1 := by
        rw [hprev]
        have hpp : ∀ x : Fin 7, next7 (prev7 x) = x := by decide
        exact hpp a1
      rw [hnext'] at hc2
      have hv_p : Valid3 p.2.2 := by
        have hm1 := (mem_ann1.mp hp).2
        have hm2 := (mem_ann2.mp hm1).2
        exact hval a1 p.1 p.2.1 p.2.2 hm2
      have hv_q : Valid3 q.2.2 := by
        have hm1 := (mem_ann1.mp hq).2
        have hm2 := (mem_ann2.mp hm1).2
        exact hval a2 q.1 q.2.1 q.2.2 hm2
      have hrelq : rel1 q p := checkCross1_sound _ _ hc2 q hq p hp
      have hrel : rel1 p q := rel1_symm hv_q hv_p hrelq
      exact hrel hrest

/-! ## Decoding an annotated trie entry to a point of `Z7^6` -/

def nib7 (v : Nat) : Fin 7 :=
  if h : v < 7 then ⟨v, h⟩ else ⟨0, by decide⟩

theorem nib7_val (v : Nat) (hv : v < 7) : (nib7 v).val = v := by
  simp [nib7, hv]

def annPoint (p : Ann0) : Z7Point 6 := fun i =>
  if i.val = 0 then p.1
  else if i.val = 1 then p.2.1
  else if i.val = 2 then p.2.2.1
  else if i.val = 3 then nib7 (p.2.2.2 &&& 15)
  else if i.val = 4 then nib7 ((p.2.2.2 >>> 4) &&& 15)
  else nib7 ((p.2.2.2 >>> 8) &&& 15)

theorem annPoint_0 (p : Ann0) : annPoint p 0 = p.1 := by
  simp only [annPoint]
  repeat' (first | rw [if_neg (by decide)] | rw [if_pos (by decide)])
theorem annPoint_1 (p : Ann0) : annPoint p 1 = p.2.1 := by
  simp only [annPoint]
  repeat' (first | rw [if_neg (by decide)] | rw [if_pos (by decide)])
theorem annPoint_2 (p : Ann0) : annPoint p 2 = p.2.2.1 := by
  simp only [annPoint]
  repeat' (first | rw [if_neg (by decide)] | rw [if_pos (by decide)])
theorem annPoint_3 (p : Ann0) : annPoint p 3 = nib7 (p.2.2.2 &&& 15) := by
  simp only [annPoint]
  repeat' (first | rw [if_neg (by decide)] | rw [if_pos (by decide)])
theorem annPoint_4 (p : Ann0) : annPoint p 4 = nib7 ((p.2.2.2 >>> 4) &&& 15) := by
  simp only [annPoint]
  repeat' (first | rw [if_neg (by decide)] | rw [if_pos (by decide)])
theorem annPoint_5 (p : Ann0) : annPoint p 5 = nib7 ((p.2.2.2 >>> 8) &&& 15) := by
  simp only [annPoint]
  repeat' (first | rw [if_neg (by decide)] | rw [if_pos (by decide)])

theorem annPoint_val_3 (p : Ann0) (hp : Valid3 p.2.2.2) :
    (annPoint p 3).val = p.2.2.2 % 16 := by
  have hlt : p.2.2.2 &&& 15 < 7 := by
    rw [land15]; have := hp.2.1; omega
  rw [annPoint_3, nib7_val _ hlt, land15]

theorem annPoint_val_4 (p : Ann0) (hp : Valid3 p.2.2.2) :
    (annPoint p 4).val = (p.2.2.2 / 16) % 16 := by
  have hlt : (p.2.2.2 >>> 4) &&& 15 < 7 := by
    rw [shr4, land15]; have := hp.2.2.1; omega
  rw [annPoint_4, nib7_val _ hlt, shr4, land15]

theorem annPoint_val_5 (p : Ann0) (hp : Valid3 p.2.2.2) :
    (annPoint p 5).val = (p.2.2.2 / 256) % 16 := by
  have hlt : (p.2.2.2 >>> 8) &&& 15 < 7 := by
    rw [shr8, land15]; have := hp.2.2.2; omega
  rw [annPoint_5, nib7_val _ hlt, shr8, land15]

theorem p5Z7Conflict_iff_coords (x y : Z7Point 6) :
    p5Z7Conflict 6 x y ↔
      p5Cyc 7 (x 0).val (y 0).val < 2 ∧
      p5Cyc 7 (x 1).val (y 1).val < 2 ∧
      p5Cyc 7 (x 2).val (y 2).val < 2 ∧
      p5Cyc 7 (x 3).val (y 3).val < 2 ∧
      p5Cyc 7 (x 4).val (y 4).val < 2 ∧
      p5Cyc 7 (x 5).val (y 5).val < 2 := by
  constructor
  · intro h
    exact ⟨h 0, h 1, h 2, h 3, h 4, h 5⟩
  · intro h i
    have hi := i.isLt
    have hd : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 ∨ i.val = 5 := by omega
    rcases hd with h0 | h1 | h2 | h3 | h4 | h5
    · have hi0 : i = 0 := Fin.ext (by rw [h0]; decide)
      subst hi0; exact h.1
    · have hi1 : i = 1 := Fin.ext (by rw [h1]; decide)
      subst hi1; exact h.2.1
    · have hi2 : i = 2 := Fin.ext (by rw [h2]; decide)
      subst hi2; exact h.2.2.1
    · have hi3 : i = 3 := Fin.ext (by rw [h3]; decide)
      subst hi3; exact h.2.2.2.1
    · have hi4 : i = 4 := Fin.ext (by rw [h4]; decide)
      subst hi4; exact h.2.2.2.2.1
    · have hi5 : i = 5 := Fin.ext (by rw [h5]; decide)
      subst hi5; exact h.2.2.2.2.2

theorem rel0_noConflict (p q : Ann0) (hp : Valid3 p.2.2.2) (hq : Valid3 q.2.2.2)
    (h : rel0 p q) : ¬ p5Z7Conflict 6 (annPoint p) (annPoint q) := by
  intro hc
  have hc' := (p5Z7Conflict_iff_coords (annPoint p) (annPoint q)).mp hc
  have h0 : p5Cyc 7 p.1.val q.1.val < 2 := by
    have := hc'.1; rw [annPoint_0] at this; exact this
  have h1 : p5Cyc 7 p.2.1.val q.2.1.val < 2 := by
    have := hc'.2.1; rw [annPoint_1] at this; exact this
  have h2 : p5Cyc 7 p.2.2.1.val q.2.2.1.val < 2 := by
    have := hc'.2.2.1; rw [annPoint_2] at this; exact this
  have h3 : p5Cyc 7 (p.2.2.2 % 16) (q.2.2.2 % 16) < 2 := by
    have := hc'.2.2.2.1
    rw [annPoint_val_3 p hp, annPoint_val_3 q hq] at this; exact this
  have h4 : p5Cyc 7 ((p.2.2.2 / 16) % 16) ((q.2.2.2 / 16) % 16) < 2 := by
    have := hc'.2.2.2.2.1
    rw [annPoint_val_4 p hp, annPoint_val_4 q hq] at this; exact this
  have h5 : p5Cyc 7 ((p.2.2.2 / 256) % 16) ((q.2.2.2 / 256) % 16) < 2 := by
    have := hc'.2.2.2.2.2
    rw [annPoint_val_5 p hp, annPoint_val_5 q hq] at this; exact this
  have hclose : close3 p.2.2.2 q.2.2.2 = true :=
    (close3_iff_valid p.2.2.2 q.2.2.2 hp hq).mpr ⟨h3, h4, h5⟩
  exact h ⟨h0, h1, h2, hclose⟩

/-! ## Flattening and validity -/

def flat2 (t : Fin 7 → List Nat) : List Nat := idx7.flatMap (fun a => t a)
def flat1 (t : Fin 7 → Fin 7 → List Nat) : List Nat := idx7.flatMap (fun a => flat2 (t a))
def flat0 (t : Fin 7 → Fin 7 → Fin 7 → List Nat) : List Nat := idx7.flatMap (fun a => flat1 (t a))

theorem mem_flat0 {t : Fin 7 → Fin 7 → Fin 7 → List Nat} {a b c : Fin 7} {s : Nat}
    (h : s ∈ t a b c) : s ∈ flat0 t := by
  simp only [flat0, flat1, flat2, List.mem_flatMap]
  exact ⟨a, mem_idx7 a, b, mem_idx7 b, c, mem_idx7 c, h⟩

def valid3B (x : Nat) : Bool :=
  Nat.ble x 4095 && Nat.ble (x % 16) 6 && Nat.ble ((x / 16) % 16) 6 &&
    Nat.ble ((x / 256) % 16) 6

theorem valid3B_iff (x : Nat) : valid3B x = true ↔ Valid3 x := by
  simp only [valid3B, Bool.and_eq_true, Nat.ble_eq, Valid3]
  constructor
  · rintro ⟨⟨⟨h1, h2⟩, h3⟩, h4⟩
    exact ⟨by omega, h2, h3, h4⟩
  · rintro ⟨h1, h2, h3, h4⟩
    exact ⟨⟨⟨by omega, h2⟩, h3⟩, h4⟩

/-! ## Turning pairwise nonconflict into a packing -/

theorem p5Z7Conflict_symm (x y : Z7Point 6) :
    p5Z7Conflict 6 x y ↔ p5Z7Conflict 6 y x := by
  constructor
  · intro h i
    rw [p5Cyc7_symm_fin (y i) (x i)]
    exact h i
  · intro h i
    rw [p5Cyc7_symm_fin (x i) (y i)]
    exact h i

theorem p5Z7Conflict_self (x : Z7Point 6) : p5Z7Conflict 6 x x :=
  fun i => p5Cyc7_self_fin (x i)

theorem pairwise_mem {R : α → α → Prop} (hsym : ∀ {x y}, R x y → R y x) :
    ∀ {l : List α}, l.Pairwise R → ∀ {x y}, x ∈ l → y ∈ l → x ≠ y → R x y
  | [], _, _, _, hx, _, _ => by cases hx
  | a :: l, h, x, y, hx, hy, hne => by
      rw [List.pairwise_cons] at h
      rcases List.mem_cons.mp hx with rfl | hx'
      · rcases List.mem_cons.mp hy with rfl | hy'
        · exact absurd rfl hne
        · exact h.1 y hy'
      · rcases List.mem_cons.mp hy with rfl | hy'
        · exact hsym (h.1 x hx')
        · exact pairwise_mem hsym h.2 hx' hy' hne

theorem pairwise_to_packing {S : List (Z7Point 6)}
    (h : S.Pairwise (fun x y => ¬ p5Z7Conflict 6 x y)) :
    p5Z7Packing 6 S := by
  have hsym : ∀ {x y : Z7Point 6}, (¬ p5Z7Conflict 6 x y) → ¬ p5Z7Conflict 6 y x := by
    intro x y hxy hyx
    exact hxy ((p5Z7Conflict_symm x y).mpr hyx)
  refine ⟨?_, ?_⟩
  · induction S with
    | nil => exact List.nodup_nil
    | cons x xs ih =>
      rw [List.pairwise_cons] at h
      obtain ⟨hhead, htail⟩ := h
      refine List.nodup_cons.mpr ⟨?_, ih htail⟩
      intro hmem
      exact hhead x hmem (p5Z7Conflict_self x)
  · intro x hx y hy hne
    exact pairwise_mem hsym h hx hy hne

theorem pairwise_map_of_forall_mem {α β : Type} {R : α → α → Prop} {S : β → β → Prop}
    {f : α → β} {l : List α}
    (h : l.Pairwise R)
    (himp : ∀ a ∈ l, ∀ b ∈ l, R a b → S (f a) (f b)) :
    (l.map f).Pairwise S := by
  rw [List.pairwise_map]
  induction l with
  | nil => exact List.Pairwise.nil
  | cons x xs ih =>
    rw [List.pairwise_cons] at h ⊢
    obtain ⟨hh, ht⟩ := h
    refine ⟨?_, ?_⟩
    · intro y hy
      exact himp x List.mem_cons_self y (List.mem_cons_of_mem _ hy) (hh y hy)
    · refine ih ht ?_
      intro a ha b hb hR
      exact himp a (List.mem_cons_of_mem _ ha) b (List.mem_cons_of_mem _ hb) hR

/-! ## Literal depth-3 prefix trie for the d6 M=1120 witness -/

def trie : Fin 7 → Fin 7 → Fin 7 → List Nat :=
  fun a =>
    match a.val with
    | 0 =>
      fun b =>
        match b.val with
        | 0 =>
          fun c =>
            match c.val with
            | 0 => [80, 101, 1557]
            | 1 => [68, 595, 1122, 1333]
            | 2 => [259, 562, 1110, 1300, 1636]
            | 3 => [529, 865, 1062, 1603]
            | 4 => [561, 1109, 1299]
            | 5 => [337, 358, 549, 773, 864, 1076, 1602]
            | 6 => [304, 852, 1043, 1378]
            | _ => []
        | 1 =>
          fun c =>
            match c.val with
            | 0 => [278, 593, 784, 1029, 1331]
            | 1 => [54, 560, 581, 1108, 1298]
            | 2 => [21, 357, 1075]
            | 3 => [0, 324, 851, 1041, 1377, 1568, 1589]
            | 4 => [20, 1074, 1621]
            | 5 => [323, 850, 1041, 1285, 1376, 1588]
            | 6 => [99, 514, 817, 1555]
            | _ => []
        | 2 =>
          fun c =>
            match c.val with
            | 0 => [52, 579, 1106, 1296, 1541, 1632]
            | 1 => [19, 770, 1073, 1620]
            | 2 => [534, 870, 1284, 1587]
            | 3 => [98, 310, 816, 1363, 1554]
            | 4 => [533, 869, 1027, 1586]
            | 5 => [97, 309, 1363, 1553]
            | 6 => [85, 276, 1027, 1329]
            | _ => []
        | 3 =>
          fun c =>
            match c.val with
            | 0 => [17, 262, 353, 544, 565]
            | 1 => [320, 532, 868, 1585, 1606]
            | 2 => [5, 96, 308, 1361, 1382, 1552, 1573]
            | 3 => [275, 802, 1328]
            | 4 => [307, 1361, 1382]
            | 5 => [83, 274, 822]
            | 6 => [50, 789, 1104, 1125]
            | _ => []
        | 4 =>
          fun c =>
            match c.val with
            | 0 => [530, 1078]
            | 1 => [306, 833, 1045, 1380]
            | 2 => [82, 273, 294, 518, 609, 821]
            | 3 => [70, 576, 788, 1124]
            | 4 => [81, 820]
            | 5 => [48, 69, 787]
            | 6 => [563, 1616, 1637]
            | _ => []
        | 5 =>
          fun c =>
            match c.val with
            | 0 => [320, 1569]
            | 1 => [96, 101, 835, 1361]
            | 2 => [68, 1328, 1552]
            | 3 => [578, 1105, 1110, 1636]
            | 4 => [258, 1334]
            | 5 => [577, 582, 1104]
            | 6 => [22, 353, 358, 1092, 1602]
            | _ => []
        | 6 =>
          fun c =>
            match c.val with
            | 0 => [833, 1366]
            | 1 => [82, 273, 609, 821, 1347]
            | 2 => [49, 788, 1124, 1538]
            | 3 => [352, 564, 1617]
            | 4 => [48, 69, 787, 1123]
            | 5 => [1090, 1301, 1616]
            | 6 => [339, 530, 866, 1078, 1604]
            | _ => []
        | _ => fun _ => []
    | 1 =>
      fun b =>
        match b.val with
        | 0 =>
          fun c =>
            match c.val with
            | 0 => [292, 819, 1345]
            | 1 => [786, 1312, 1536]
            | 2 => [1089]
            | 3 => [338, 550, 774]
            | 4 => [34, 582, 1088, 1635]
            | 5 => [22, 528]
            | 6 => [325, 1569, 1590]
            | _ => []
        | 1 =>
          fun c =>
            match c.val with
            | 0 => [805, 1120]
            | 1 => [33, 257, 1634]
            | 2 => [336, 548, 772, 1601, 1622]
            | 3 => [1286]
            | 4 => [356, 1600]
            | 5 => [1062]
            | 6 => [838, 1365]
            | _ => []
        | 2 =>
          fun c =>
            match c.val with
            | 0 => [1317]
            | 1 => [355, 546, 1094]
            | 2 => [322, 1061]
            | 3 => [289, 513, 837]
            | 4 => [321, 342, 1060]
            | 5 => [6, 288, 512, 836, 1574]
            | 6 => [64, 803]
            | _ => []
        | 3 =>
          fun c =>
            match c.val with
            | 0 => [38, 768, 1618]
            | 1 => [1059, 1282]
            | 2 => [835]
            | 3 => [1025, 1349]
            | 4 => [834, 1046]
            | 5 => [801, 1025, 1349]
            | 6 => [577, 598, 1315, 1539]
            | _ => []
        | 4 =>
          fun c =>
            match c.val with
            | 0 => [866, 1057, 1280, 1604]
            | 1 => [3, 1571]
            | 2 => [800, 1347]
            | 3 => [49, 1314, 1538]
            | 4 => [102, 272, 293, 608, 1347, 1558]
            | 5 => [596, 1123, 1313, 1537]
            | 6 => [36, 260, 1090, 1301]
            | _ => []
        | 5 =>
          fun c =>
            match c.val with
            | 0 => [325, 868, 1059, 1282, 1590]
            | 1 => [292, 1557]
            | 2 => [611, 802, 1026, 1333]
            | 3 => [35, 1030, 1300]
            | 4 => [67, 801, 806, 1025]
            | 5 => [34, 1125, 1315, 1539]
            | 6 => [544, 549, 768]
            | _ => []
        | 6 =>
          fun c =>
            match c.val with
            | 0 => [3, 854, 1045, 1380, 1571]
            | 1 => [294, 518, 800, 1024]
            | 2 => [70, 597, 1314]
            | 3 => [37, 261, 1091]
            | 4 => [596, 1313, 1537]
            | 5 => [36, 260, 563, 1637]
            | 6 => [1057, 1280]
            | _ => []
        | _ => fun _ => []
    | 2 =>
      fun b =>
        match b.val with
        | 0 =>
          fun c =>
            match c.val with
            | 0 => [80, 101, 516, 1557]
            | 1 => [68, 595, 1122, 1333]
            | 2 => [35, 259, 562, 1110, 1636]
            | 3 => [785, 865, 1077, 1603]
            | 4 => [258, 561, 1109, 1299]
            | 5 => [337, 358, 549, 773, 864, 1076, 1602]
            | 6 => [1, 304, 852, 1043, 1378]
            | _ => []
        | 1 =>
          fun c =>
            match c.val with
            | 0 => [66, 278, 593, 614, 784, 1029, 1331]
            | 1 => [54, 560, 581, 1108, 1298]
            | 2 => [21, 357, 1075]
            | 3 => [324, 851, 1297, 1377, 1589]
            | 4 => [547, 771, 1074, 1621]
            | 5 => [323, 850, 1041, 1285, 1376, 1588]
            | 6 => [99, 290, 514, 817, 1555]
            | _ => []
        | 2 =>
          fun c =>
            match c.val with
            | 0 => [52, 579, 1106, 1296, 1541, 1632]
            | 1 => [19, 770, 1073, 1620]
            | 2 => [534, 849, 870, 1284, 1587]
            | 3 => [98, 310, 816, 1363]
            | 4 => [848, 869, 1283, 1586]
            | 5 => [97, 309, 1363, 1553]
            | 6 => [85, 276, 612, 1027, 1329]
            | _ => []
        | 3 =>
          fun c =>
            match c.val with
            | 0 => [17, 262, 353, 544, 565, 1092]
            | 1 => [320, 341, 532, 868, 1585, 1606]
            | 2 => [5, 96, 308, 1361, 1382, 1573]
            | 3 => [84, 531, 611]
            | 4 => [4, 307, 1361, 1382, 1572]
            | 5 => [83, 274, 610, 822]
            | 6 => [50, 789, 1104, 1125]
            | _ => []
        | 4 =>
          fun c =>
            match c.val with
            | 0 => [339, 530, 1078]
            | 1 => [306, 833, 854, 1380]
            | 2 => [82, 273, 294, 518, 609, 821]
            | 3 => [70, 576, 597, 1124]
            | 4 => [81, 517, 820]
            | 5 => [48, 69, 787]
            | 6 => [563, 1616, 1637]
            | _ => []
        | 5 =>
          fun c =>
            match c.val with
            | 0 => [320]
            | 1 => [96, 101, 835, 1361, 1366]
            | 2 => [68, 1552]
            | 3 => [578, 1105, 1110, 1636]
            | 4 => [610, 1333]
            | 5 => [577, 582, 1104]
            | 6 => [353, 358, 1092, 1618]
            | _ => []
        | 6 =>
          fun c =>
            match c.val with
            | 0 => [306, 833]
            | 1 => [82, 273, 609, 821, 1347]
            | 2 => [49, 576, 788, 1124, 1538]
            | 3 => [352, 564, 1617, 1638]
            | 4 => [48, 69, 787, 1123]
            | 5 => [1090, 1616]
            | 6 => [339, 530, 866, 1078, 1604]
            | _ => []
        | _ => fun _ => []
    | 3 =>
      fun b =>
        match b.val with
        | 0 =>
          fun c =>
            match c.val with
            | 1 => [1296]
            | 2 => [1072, 1300]
            | 3 => [790, 1302]
            | 4 => [1072, 1635]
            | 5 => [22, 528]
            | 6 => [1590]
            | _ => []
        | 1 =>
          fun c =>
            match c.val with
            | 0 => [1104]
            | 1 => [17]
            | 2 => [1585]
            | 3 => [16, 96]
            | 4 => [20, 356, 1584]
            | 6 => [1365]
            | _ => []
        | 2 =>
          fun c =>
            match c.val with
            | 1 => [1078]
            | 2 => [306, 1046]
            | 3 => [18, 529, 821]
            | 4 => [305, 533]
            | 6 => [1334]
            | _ => []
        | 3 =>
          fun c =>
            match c.val with
            | 2 => [819, 1552]
            | 3 => [1041, 1328]
            | 4 => [818, 1046]
            | 5 => [785]
            | _ => []
        | 4 =>
          fun c =>
            match c.val with
            | 0 => [1040, 1588]
            | 1 => [1044, 1555]
            | 2 => [1046]
            | 3 => [49, 1044, 1554]
            | 4 => [102, 272, 608, 1330, 1558]
            | 5 => [1297, 1328]
            | 6 => [1301]
            | _ => []
        | 5 =>
          fun c =>
            match c.val with
            | 0 => [309, 868, 1042, 1553, 1590]
            | 1 => [1329, 1557]
            | 2 => [611, 1333]
            | 3 => [275, 1072, 1556]
            | 4 => [51]
            | 5 => [18, 1125, 1299]
            | 6 => [22, 528, 1586]
            | _ => []
        | 6 =>
          fun c =>
            match c.val with
            | 0 => [1045, 1380, 1555]
            | 1 => [278, 614, 784]
            | 3 => [272, 277, 357, 1074]
            | 4 => [1297]
            | 5 => [1301, 1637]
            | 6 => [1040]
            | _ => []
        | _ => fun _ => []
    | 4 =>
      fun b =>
        match b.val with
        | 0 =>
          fun c =>
            match c.val with
            | 0 => [85, 276, 612, 803, 1329]
            | 1 => [52, 579, 770, 1106, 1632]
            | 2 => [19, 355, 546]
            | 3 => [322, 849, 870, 1587]
            | 4 => [18, 354, 566]
            | 5 => [342, 533, 848, 869, 1586]
            | 6 => [97, 309, 836, 1362, 1553]
            | _ => []
        | 1 =>
          fun c =>
            match c.val with
            | 0 => [50, 262, 598, 768, 789]
            | 1 => [353, 565, 1092, 1282, 1618]
            | 2 => [320, 532, 868, 1058, 1606]
            | 3 => [308, 1361, 1382]
            | 4 => [531, 867]
            | 5 => [307, 1046, 1360]
            | 6 => [83, 274, 610, 822]
            | _ => []
        | 2 =>
          fun c =>
            match c.val with
            | 0 => [36, 563, 1280, 1301, 1616]
            | 1 => [3, 339, 530, 866, 1604]
            | 2 => [833, 854, 1044]
            | 3 => [82, 609]
            | 4 => [326, 832, 853, 1044, 1379]
            | 5 => [81, 102, 272, 608, 820, 1537, 1558]
            | 6 => [48, 260, 596, 787, 1123, 1313]
            | _ => []
        | 3 =>
          fun c =>
            match c.val with
            | 0 => [22, 337, 358, 528, 549, 864, 1076, 1602]
            | 1 => [304, 325, 516, 852, 1042, 1378, 1590]
            | 2 => [80, 101, 1366, 1557]
            | 3 => [68, 515, 595, 1121, 1333]
            | 4 => [100, 1365, 1556]
            | 5 => [67, 258, 594, 1121, 1332]
            | 6 => [34, 561, 582, 773, 1109, 1299, 1635]
            | _ => []
        | 4 =>
          fun c =>
            match c.val with
            | 0 => [323, 514, 850, 1376]
            | 1 => [99, 290, 817, 838, 1364]
            | 2 => [257, 278, 614, 1331]
            | 3 => [54, 560, 581, 1107, 1634]
            | 4 => [277, 613]
            | 5 => [53, 580, 771, 1107, 1633]
            | 6 => [20, 356, 547, 1074, 1621]
            | _ => []
        | 5 =>
          fun c =>
            match c.val with
            | 0 => [304, 1378]
            | 1 => [80, 85, 276, 819]
            | 2 => [52, 786, 1121, 1536]
            | 3 => [562, 1126, 1620]
            | 4 => [594, 785, 790, 1121, 1332]
            | 5 => [561, 566, 1635]
            | 6 => [337, 342, 533, 864, 1076]
            | _ => []
        | 6 =>
          fun c =>
            match c.val with
            | 0 => [99, 290, 817, 838]
            | 1 => [66, 593, 1126, 1331]
            | 2 => [54, 560, 581, 1108, 1298, 1634]
            | 3 => [336, 1622]
            | 4 => [53, 580, 771, 1107, 1633]
            | 5 => [20, 356, 547, 1074]
            | 6 => [323, 1376, 1588]
            | _ => []
        | _ => fun _ => []
    | 5 =>
      fun b =>
        match b.val with
        | 0 =>
          fun c =>
            match c.val with
            | 0 => [64, 1541]
            | 1 => [1317]
            | 2 => [1094, 1284, 1620]
            | 3 => [769, 1060, 1062]
            | 4 => [545, 1093, 1283, 1619]
            | 5 => [6, 321, 512, 1060]
            | 6 => [288, 1027]
            | _ => []
        | 1 =>
          fun c =>
            match c.val with
            | 0 => [577, 1125, 1315]
            | 1 => [38, 544]
            | 2 => [5, 341]
            | 3 => [0, 835, 1281, 1568, 1573]
            | 4 => [4, 340, 1058, 1605]
            | 5 => [834, 1025, 1381, 1572]
            | 6 => [801, 1348, 1539]
            | _ => []
        | 2 =>
          fun c =>
            match c.val with
            | 0 => [1090, 1637]
            | 1 => [1056]
            | 2 => [518, 1380, 1571]
            | 3 => [2, 289, 294, 800, 1347]
            | 4 => [517, 1570]
            | 5 => [293, 1346]
            | 6 => [69]
            | _ => []
        | 3 =>
          fun c =>
            match c.val with
            | 0 => [1]
            | 1 => [1569]
            | 2 => [292, 1030, 1345, 1536]
            | 3 => [802, 1312]
            | 4 => [291, 1030, 1344]
            | 5 => [806]
            | 6 => [1088]
            | _ => []
        | 4 =>
          fun c =>
            match c.val with
            | 0 => [1062]
            | 1 => [1028]
            | 2 => [66, 593, 805]
            | 3 => [33, 1028]
            | 4 => [65, 86, 592, 804, 1542]
            | 5 => [32]
            | 6 => [1285, 1600]
            | _ => []
        | 5 =>
          fun c =>
            match c.val with
            | 0 => [1, 852, 1569]
            | 1 => [1345, 1541]
            | 2 => [595, 1312]
            | 3 => [259, 1089, 1094, 1540]
            | 4 => [257, 1318]
            | 5 => [34, 1088, 1109, 1299]
            | 6 => [6, 1602]
            | _ => []
        | 6 =>
          fun c =>
            match c.val with
            | 0 => [1350, 1364]
            | 1 => [805]
            | 2 => [33, 257, 772]
            | 3 => [261, 548, 1601]
            | 4 => [32]
            | 5 => [1285, 1600, 1621]
            | 6 => [514, 850, 1062, 1574]
            | _ => []
        | _ => fun _ => []
    | 6 =>
      fun b =>
        match b.val with
        | 0 =>
          fun c =>
            match c.val with
            | 0 => [292, 516, 819, 1345]
            | 1 => [786, 1312, 1536]
            | 2 => [35, 1089]
            | 3 => [338, 550, 774]
            | 4 => [2, 34, 582, 1088]
            | 6 => [1, 325, 1569]
            | _ => []
        | 1 =>
          fun c =>
            match c.val with
            | 0 => [66, 614, 805, 1120]
            | 1 => [33, 257, 1634]
            | 2 => [336, 548, 772, 1601, 1622]
            | 3 => [1286]
            | 4 => [515, 547, 1600]
            | 5 => [1062, 1574]
            | 6 => [290, 838, 1350]
            | _ => []
        | 2 =>
          fun c =>
            match c.val with
            | 0 => [1317]
            | 1 => [355, 546, 1094]
            | 2 => [322, 849, 1061]
            | 3 => [513, 837]
            | 4 => [321, 342, 848, 1060]
            | 5 => [6, 288, 512, 836]
            | 6 => [64, 612, 803]
            | _ => []
        | 3 =>
          fun c =>
            match c.val with
            | 0 => [38, 768, 1092, 1618]
            | 1 => [341, 1059, 1282]
            | 2 => [835]
            | 3 => [84, 611, 1025, 1349]
            | 4 => [834, 1540, 1572]
            | 5 => [610, 801, 1025, 1318, 1349]
            | 6 => [577, 598, 1315, 1539]
            | _ => []
        | 4 =>
          fun c =>
            match c.val with
            | 0 => [339, 866, 1057, 1280, 1604]
            | 1 => [3, 854, 1571]
            | 2 => [800, 1347]
            | 3 => [597, 1314, 1538]
            | 4 => [262, 293, 1347]
            | 5 => [260, 596, 1123, 1313, 1537]
            | 6 => [36, 1090]
            | _ => []
        | 5 =>
          fun c =>
            match c.val with
            | 0 => [325, 516, 1059, 1282]
            | 1 => [292, 1573]
            | 2 => [802, 1026]
            | 3 => [35, 1030, 1316]
            | 4 => [67, 769, 801, 806]
            | 5 => [773, 1635]
            | 6 => [544, 549, 768]
            | _ => []
        | 6 =>
          fun c =>
            match c.val with
            | 0 => [3, 306, 854, 1029, 1571]
            | 1 => [294, 518, 800, 1024]
            | 2 => [70, 576, 597, 1314]
            | 3 => [37, 1091, 1638]
            | 4 => [596, 1281, 1313]
            | 5 => [36, 260, 563]
            | 6 => [1057, 1280]
            | _ => []
        | _ => fun _ => []
    | _ => fun _ _ => []

theorem trie_check : checkTrie trie = true := by decide

theorem flat0_valid : (flat0 trie).all valid3B = true := by decide

theorem trie_valid : ∀ a b c s, s ∈ trie a b c → Valid3 s := by
  intro a b c s hs
  have hmem : s ∈ flat0 trie := mem_flat0 hs
  have h := (List.all_eq_true.mp flat0_valid) s hmem
  exact (valid3B_iff s).mp h

theorem ann0_valid : ∀ p ∈ ann0 trie, Valid3 p.2.2.2 := by
  intro p hp
  have hm := (mem_ann0.mp hp).2
  have hm1 := (mem_ann1.mp hm).2
  have hm2 := (mem_ann2.mp hm1).2
  exact trie_valid p.1 p.2.1 p.2.2.1 p.2.2.2 hm2

theorem ann0_length : (ann0 trie).length = 1120 := by decide

theorem annPoint_pairwise :
    ((ann0 trie).map annPoint).Pairwise (fun x y => ¬ p5Z7Conflict 6 x y) := by
  have hpair : (ann0 trie).Pairwise rel0 := checkTrie_sound trie trie_valid trie_check
  exact pairwise_map_of_forall_mem hpair (fun p hp q hq hrel =>
    rel0_noConflict p q (ann0_valid p hp) (ann0_valid q hq) hrel)

theorem qdP5W05_d6_M1120_packing :
    p5Z7Packing 6 ((ann0 trie).map annPoint) ∧ ((ann0 trie).map annPoint).length = 1120 :=
  ⟨pairwise_to_packing annPoint_pairwise, ann0_length⟩

theorem qdP5W05_d6_M1120_exists :
    ∃ S : List (Z7Point 6), p5Z7Packing 6 S ∧ S.length = 1120 :=
  ⟨_, qdP5W05_d6_M1120_packing⟩

end Pod5

#print axioms Pod5.close3_enc3
#print axioms Pod5.close3_comm_valid
#print axioms Pod5.checkSame2_sound
#print axioms Pod5.checkCross2_sound
#print axioms Pod5.checkSame1_sound
#print axioms Pod5.checkCross1_sound
#print axioms Pod5.checkTrie_sound
#print axioms Pod5.rel0_noConflict
#print axioms Pod5.pairwise_to_packing
#print axioms Pod5.trie_check
#print axioms Pod5.flat0_valid
#print axioms Pod5.trie_valid
#print axioms Pod5.ann0_valid
#print axioms Pod5.ann0_length
#print axioms Pod5.annPoint_pairwise
#print axioms Pod5.qdP5W05_d6_M1120_packing
#print axioms Pod5.qdP5W05_d6_M1120_exists

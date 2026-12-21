import Init

/-!
# qd-p5-w07.lean (Round 2) — rectangle-union packing criterion and decomposition reduction

Self-contained Lean 4.32.2 (`Init` only, no Mathlib/Std) module for Pod 5,
Round 2 of the 2026-12-21 campaign, worker `qd-p5-w07`.

## Main results

`Pod5W07R2.rectangleUnion_packing` (proof: `Pod5W07R2.blocksPoints_packing`):
Given a duplicate-free list `bs` of rectangles `(A_i, B_i)` in
`Z7^d1 × Z7^d2`, if every factor is a packing, every pair of distinct
rectangles is separated in one half by a cross-independent factor pair, and
every pair of distinct rectangles has a disjoint factor pair, then the union
`blocksPoints bs` of the Cartesian-product rectangles is a `Packing (d1+d2)`
and its length is exactly `blocksWeight bs = ∑ |A_i| * |B_i|`.

Round 2 additionally exports decomposition-reduction lemmas:

* `decomposition_packing` / `decomposition_packing_length`: a duplicate-free
  point list `S : List (Z7Point (d1+d2))` with the same members as
  `blocksPoints bs` is itself a packing (with the exact length count);
* `packing_subset` / `packing_of_mem_iff`: packing is inherited by
  duplicate-free sub-lists and by lists with equal membership;
* `crossIndep_mono_left/right`, `crossIndep_append_left/right`: monotonicity
  and union rules for cross-independence.

This matches the exact decomposition of the verified Round-2 d=10 M=134753
witness found by `analyze_d10_M134753_structure.py`:

* nine disjoint column classes `C0..C8` in `Z7^5` of sizes
  `[32,327,5,3,3,5,290,26,19]`, total 710 half-values (also the row classes
  up to the permutation `σ = [0,1,3,2,5,4,6,7,8]`);
* row fibers `F0..F8` of sizes `[367,359,348,341,26,19,8,8,8]` given by
  `F0=C0+C1+C2+C3`, `F1=C0+C1`, `F2=C0+C6+C7`, `F3=C0+C6+C8`, `F4=C7`,
  `F5=C8`, `F6=C2+C3`, `F7=C2+C4`, `F8=C3+C5`;
* `S = ⊔_{i=0}^{8} RC_i × F_i` with `RC_i = C_{σ(i)}`; total
  `32·367 + 327·359 + 3·348 + 5·341 + 5·26 + 3·19 + 290·8 + 26·8 + 19·8 = 134753`.

All exported theorems are audited by `#print axioms` at the end of this file.
-/

namespace Pod5W07R2

/-! ## Cyclic distance on `Z/7Z` -/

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

/-! ## Points, conflicts, packings, cross-independence -/

/-- Integer points of the discrete 7-cycle torus `Z_7^d`. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- `x` and `y` conflict iff they are at cyclic Chebyshev distance `≤ 1`
in every coordinate (equal or adjacent in `C_7`). -/
def Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, cyc 7 (x i).val (y i).val < 2

theorem conflict_symm {d : Nat} {x y : Z7Point d} (h : Conflict d x y) :
    Conflict d y x := by
  intro i
  rw [cyc_comm]
  exact h i

/-- A list of points is a packing if it is duplicate-free and no two distinct
members conflict. -/
def Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Conflict d x y

/-- Every point of `A` is conflict-free with every point of `B`. -/
def CrossIndep (d : Nat) (A B : List (Z7Point d)) : Prop :=
  ∀ a ∈ A, ∀ b ∈ B, ¬ Conflict d a b

theorem crossIndep_symm {d : Nat} {A B : List (Z7Point d)}
    (h : CrossIndep d A B) : CrossIndep d B A := by
  intro b hb a ha hc
  exact h a ha b hb (conflict_symm hc)

/-! ## Concatenation of two `Z_7`-coordinate blocks -/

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

theorem conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    Conflict (d1 + d2) (cat x y) (cat x' y') ↔
      Conflict d1 x x' ∧ Conflict d2 y y' := by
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
      (motive := fun i => cyc 7 ((cat x y) i).val ((cat x' y') i).val < 2)
      (fun j => by simpa [cat, Fin.addCases_left] using h.1 j)
      (fun j => by simpa [cat, Fin.addCases_right] using h.2 j) i

/-! ## List plumbing -/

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
        · subst hxa
          subst hyb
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
      · exact ih
          (fun x hx y hy => hinj x (List.mem_cons_of_mem a hx) y (List.mem_cons_of_mem a hy))
          hS.2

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
        have hq1 : a2 ∈ xs := (pairList_mem.mp hq).1
        intro hpq
        have h12 : a1 = a2 := (Prod.mk.inj hpq).1
        have hax : a2 = x := by rw [← h12, hp1]
        exact hS.1 (hax ▸ hq1)

/-! ## Cartesian products in `Z_7^(d1+d2)` -/

def prodZ7 {d1 d2 : Nat} (A : List (Z7Point d1)) (B : List (Z7Point d2)) :
    List (Z7Point (d1 + d2)) :=
  (pairList A B).map (fun p => cat p.1 p.2)

theorem prodZ7_mem_iff {d1 d2 : Nat} {A : List (Z7Point d1)} {B : List (Z7Point d2)}
    {z : Z7Point (d1 + d2)} :
    z ∈ prodZ7 A B ↔ ∃ a ∈ A, ∃ b ∈ B, z = cat a b := by
  unfold prodZ7
  constructor
  · intro h
    rcases List.mem_map.mp h with ⟨p, hp, rfl⟩
    rcases p with ⟨a, b⟩
    exact ⟨a, (pairList_mem.mp hp).1, b, (pairList_mem.mp hp).2, rfl⟩
  · intro h
    rcases h with ⟨a, ha, b, hb, rfl⟩
    exact List.mem_map.mpr ⟨(a, b), pairList_mem.mpr ⟨ha, hb⟩, rfl⟩

theorem prodZ7_length {d1 d2 : Nat} (A : List (Z7Point d1)) (B : List (Z7Point d2)) :
    (prodZ7 A B).length = A.length * B.length := by
  unfold prodZ7
  rw [List.length_map, pairList_length]

theorem prodZ7_nodup {d1 d2 : Nat} {A : List (Z7Point d1)} {B : List (Z7Point d2)}
    (hA : A.Nodup) (hB : B.Nodup) : (prodZ7 A B).Nodup := by
  unfold prodZ7
  apply nodup_map_of_injOn
  · intro p hp q hq heq
    have hinj := cat_inj heq
    exact Prod.ext hinj.1 hinj.2
  · exact pairList_nodup hA hB

theorem prodZ7_packing {d1 d2 : Nat} {A : List (Z7Point d1)} {B : List (Z7Point d2)}
    (hA : Packing d1 A) (hB : Packing d2 B) : Packing (d1 + d2) (prodZ7 A B) := by
  constructor
  · exact prodZ7_nodup hA.1 hB.1
  · intro x hx y hy hxy hc
    rcases (prodZ7_mem_iff).mp hx with ⟨a, ha, b, hb, rfl⟩
    rcases (prodZ7_mem_iff).mp hy with ⟨a', ha', b', hb', rfl⟩
    have hcc := (conflict_cat_iff a a' b b').mp hc
    by_cases h : a = a'
    · subst h
      have hbb' : b ≠ b' := by
        intro hbb
        apply hxy
        rw [hbb]
      exact hB.2 b hb b' hb' hbb' hcc.2
    · exact hA.2 a ha a' ha' h hcc.1

/-- If either the first-half or the second-half factors are cross-independent,
then every point of one product is conflict-free with every point of the other. -/
theorem prodZ7_cross {d1 d2 : Nat} {A A' : List (Z7Point d1)} {B B' : List (Z7Point d2)}
    (h : CrossIndep d1 A A' ∨ CrossIndep d2 B B') :
    ∀ x ∈ prodZ7 A B, ∀ y ∈ prodZ7 A' B', ¬ Conflict (d1 + d2) x y := by
  intro x hx y hy hc
  rcases (prodZ7_mem_iff).mp hx with ⟨a, ha, b, hb, rfl⟩
  rcases (prodZ7_mem_iff).mp hy with ⟨a', ha', b', hb', rfl⟩
  have hcc := (conflict_cat_iff a a' b b').mp hc
  rcases h with hA | hB
  · exact hA a ha a' ha' hcc.1
  · exact hB b hb b' hb' hcc.2

/-- If either factor pair is disjoint, the two Cartesian products are disjoint. -/
theorem prodZ7_disjoint {d1 d2 : Nat} {A A' : List (Z7Point d1)} {B B' : List (Z7Point d2)}
    (h : (∀ a ∈ A, ∀ a' ∈ A', a ≠ a') ∨ (∀ b ∈ B, ∀ b' ∈ B', b ≠ b')) :
    ∀ x ∈ prodZ7 A B, ∀ y ∈ prodZ7 A' B', x ≠ y := by
  intro x hx y hy heq
  rcases (prodZ7_mem_iff).mp hx with ⟨a, ha, b, hb, rfl⟩
  rcases (prodZ7_mem_iff).mp hy with ⟨a', ha', b', hb', rfl⟩
  have hinj := cat_inj heq
  rcases h with hA | hB
  · exact hA a ha a' ha' hinj.1
  · exact hB b hb b' hb' hinj.2

/-! ## Packings under concatenation -/

theorem packing_nil (d : Nat) : Packing d [] := by
  constructor
  · simp
  · intro x hx
    cases hx

theorem packing_append {d : Nat} {S T : List (Z7Point d)}
    (hS : Packing d S) (hT : Packing d T)
    (hdisj : ∀ x ∈ S, ∀ y ∈ T, x ≠ y)
    (hcross : ∀ x ∈ S, ∀ y ∈ T, ¬ Conflict d x y) :
    Packing d (S ++ T) := by
  constructor
  · rw [List.nodup_append]
    exact ⟨hS.1, hT.1, hdisj⟩
  · intro x hx y hy hxy hc
    rw [List.mem_append] at hx hy
    rcases hx with hxS | hxT
    · rcases hy with hyS | hyT
      · exact hS.2 x hxS y hyS hxy hc
      · exact hcross x hxS y hyT hc
    · rcases hy with hyS | hyT
      · exact hcross y hyS x hxT (conflict_symm hc)
      · exact hT.2 x hxT y hyT hxy hc

/-! ## Unions of rectangle blocks -/

/-- Union of the product lists of a list of rectangle blocks. -/
def blocksPoints {d1 d2 : Nat} :
    List (List (Z7Point d1) × List (Z7Point d2)) → List (Z7Point (d1 + d2))
  | [] => []
  | (A, B) :: rest => prodZ7 A B ++ blocksPoints rest

/-- Exact total length `∑ |A_i| * |B_i|` of a list of blocks. -/
def blocksWeight {d1 d2 : Nat} :
    List (List (Z7Point d1) × List (Z7Point d2)) → Nat
  | [] => 0
  | (A, B) :: rest => A.length * B.length + blocksWeight rest

theorem blocksPoints_mem_iff {d1 d2 : Nat}
    {bs : List (List (Z7Point d1) × List (Z7Point d2))} {z : Z7Point (d1 + d2)} :
    z ∈ blocksPoints bs ↔ ∃ b ∈ bs, z ∈ prodZ7 b.1 b.2 := by
  induction bs with
  | nil => simp [blocksPoints]
  | cons b rest ih =>
      simp only [blocksPoints, List.mem_append, ih, List.mem_cons]
      constructor
      · intro h
        rcases h with h | ⟨c, hc, hzc⟩
        · exact ⟨b, Or.inl rfl, h⟩
        · exact ⟨c, Or.inr hc, hzc⟩
      · intro h
        rcases h with ⟨c, hc, hzc⟩
        rcases hc with hc | hc
        · subst hc
          exact Or.inl hzc
        · exact Or.inr ⟨c, hc, hzc⟩

theorem blocksPoints_length {d1 d2 : Nat}
    (bs : List (List (Z7Point d1) × List (Z7Point d2))) :
    (blocksPoints bs).length = blocksWeight bs := by
  induction bs with
  | nil => simp [blocksPoints, blocksWeight]
  | cons b rest ih =>
      rcases b with ⟨A, B⟩
      simp [blocksPoints, List.length_append, prodZ7_length, blocksWeight, ih]

/-- **Generic rectangle-union packing criterion.**

`blocksPoints_packing` proves that if every block factor is a packing, every
pair of distinct blocks is separated in at least one half by cross-independence,
every pair of distinct blocks has a disjoint factor, and the block list has no
duplicates, then the union of all product rectangles is a packing in
`Z_7^(d1+d2)` of size exactly `∑ |A_i| * |B_i|`. -/
theorem blocksPoints_packing {d1 d2 : Nat}
    (bs : List (List (Z7Point d1) × List (Z7Point d2)))
    (hnd : bs.Nodup)
    (hpack : ∀ b ∈ bs, Packing d1 b.1 ∧ Packing d2 b.2)
    (hsep : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        CrossIndep d1 b.1 c.1 ∨ CrossIndep d2 b.2 c.2)
    (hdisj : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        (∀ a ∈ b.1, ∀ a' ∈ c.1, a ≠ a') ∨
          (∀ x ∈ b.2, ∀ y ∈ c.2, x ≠ y)) :
    Packing (d1 + d2) (blocksPoints bs) ∧
      (blocksPoints bs).length = blocksWeight bs := by
  induction bs with
  | nil =>
      constructor
      · exact packing_nil _
      · simp [blocksPoints, blocksWeight]
  | cons b rest ih =>
      rw [List.nodup_cons] at hnd
      have hb_mem : b ∈ b :: rest := List.mem_cons_self
      have hp_b : Packing d1 b.1 ∧ Packing d2 b.2 := hpack b hb_mem
      have hpack_rest : ∀ c ∈ rest, Packing d1 c.1 ∧ Packing d2 c.2 := by
        intro c hc
        exact hpack c (List.mem_cons_of_mem b hc)
      have hsep_rest : ∀ c ∈ rest, ∀ e ∈ rest, c ≠ e →
          CrossIndep d1 c.1 e.1 ∨ CrossIndep d2 c.2 e.2 := by
        intro c hc e he hce
        exact hsep c (List.mem_cons_of_mem b hc) e (List.mem_cons_of_mem b he) hce
      have hdisj_rest : ∀ c ∈ rest, ∀ e ∈ rest, c ≠ e →
          (∀ a ∈ c.1, ∀ a' ∈ e.1, a ≠ a') ∨
            (∀ x ∈ c.2, ∀ y ∈ e.2, x ≠ y) := by
        intro c hc e he hce
        exact hdisj c (List.mem_cons_of_mem b hc) e (List.mem_cons_of_mem b he) hce
      obtain ⟨hpack_rest', hlen_rest⟩ := ih hnd.2 hpack_rest hsep_rest hdisj_rest
      have hpack_bprod : Packing (d1 + d2) (prodZ7 b.1 b.2) :=
        prodZ7_packing hp_b.1 hp_b.2
      have hcross : ∀ x ∈ prodZ7 b.1 b.2, ∀ y ∈ blocksPoints rest,
          ¬ Conflict (d1 + d2) x y := by
        intro x hx y hy hc
        rcases blocksPoints_mem_iff.mp hy with ⟨c, hc_rest, hyc⟩
        have hbc : b ≠ c := by
          intro heq
          exact hnd.1 (heq.symm ▸ hc_rest)
        have hs := hsep b hb_mem c (List.mem_cons_of_mem b hc_rest) hbc
        exact prodZ7_cross hs x hx y hyc hc
      have hdisjb : ∀ x ∈ prodZ7 b.1 b.2, ∀ y ∈ blocksPoints rest, x ≠ y := by
        intro x hx y hy heq
        rcases blocksPoints_mem_iff.mp hy with ⟨c, hc_rest, hyc⟩
        have hbc : b ≠ c := by
          intro heqbc
          exact hnd.1 (heqbc.symm ▸ hc_rest)
        have hd := hdisj b hb_mem c (List.mem_cons_of_mem b hc_rest) hbc
        exact prodZ7_disjoint hd x hx y hyc heq
      have hpack_all := packing_append hpack_bprod hpack_rest' hdisjb hcross
      constructor
      · simpa [blocksPoints] using hpack_all
      · simp [blocksPoints, List.length_append, prodZ7_length, blocksWeight, hlen_rest]

/-- Primary exported name for the generic rectangle-union packing criterion. -/
theorem rectangleUnion_packing {d1 d2 : Nat}
    (bs : List (List (Z7Point d1) × List (Z7Point d2)))
    (hnd : bs.Nodup)
    (hpack : ∀ b ∈ bs, Packing d1 b.1 ∧ Packing d2 b.2)
    (hsep : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        CrossIndep d1 b.1 c.1 ∨ CrossIndep d2 b.2 c.2)
    (hdisj : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        (∀ a ∈ b.1, ∀ a' ∈ c.1, a ≠ a') ∨
          (∀ x ∈ b.2, ∀ y ∈ c.2, x ≠ y)) :
    Packing (d1 + d2) (blocksPoints bs) ∧
      (blocksPoints bs).length = blocksWeight bs :=
  blocksPoints_packing bs hnd hpack hsep hdisj

/-! ## Decomposition reduction lemmas (Round 2) -/

/-- Cross-independence is inherited by subsets of its left factor. -/
theorem crossIndep_mono_left {d : Nat} {A A' B : List (Z7Point d)}
    (hsub : ∀ a ∈ A', a ∈ A) (h : CrossIndep d A B) : CrossIndep d A' B := by
  intro a ha b hb hc
  exact h a (hsub a ha) b hb hc

/-- Cross-independence is inherited by subsets of its right factor. -/
theorem crossIndep_mono_right {d : Nat} {A B B' : List (Z7Point d)}
    (hsub : ∀ b ∈ B', b ∈ B) (h : CrossIndep d A B) : CrossIndep d A B' := by
  intro a ha b hb hc
  exact h a ha b (hsub b hb) hc

/-- Cross-independence of a concatenated left factor follows from its parts. -/
theorem crossIndep_append_left {d : Nat} {A A' B : List (Z7Point d)}
    (h1 : CrossIndep d A B) (h2 : CrossIndep d A' B) :
    CrossIndep d (A ++ A') B := by
  intro a ha b hb hc
  rcases List.mem_append.mp ha with ha | ha
  · exact h1 a ha b hb hc
  · exact h2 a ha b hb hc

/-- Cross-independence of a concatenated right factor follows from its parts. -/
theorem crossIndep_append_right {d : Nat} {A B B' : List (Z7Point d)}
    (h1 : CrossIndep d A B) (h2 : CrossIndep d A B') :
    CrossIndep d A (B ++ B') := by
  intro a ha b hb hc
  rcases List.mem_append.mp hb with hb | hb
  · exact h1 a ha b hb hc
  · exact h2 a ha b hb hc

/-- Packing is inherited by a duplicate-free sub-list. -/
theorem packing_subset {d : Nat} {S T : List (Z7Point d)}
    (hS : S.Nodup) (hsub : ∀ x ∈ S, x ∈ T) (hT : Packing d T) : Packing d S :=
  ⟨hS, fun x hx y hy hxy hc => hT.2 x (hsub x hx) y (hsub y hy) hxy hc⟩

/-- Packing is invariant under replacing a list by a duplicate-free list with
the same members. -/
theorem packing_of_mem_iff {d : Nat} {S T : List (Z7Point d)}
    (hS : S.Nodup) (hmem : ∀ z, z ∈ S ↔ z ∈ T) (hT : Packing d T) : Packing d S :=
  packing_subset hS (fun z hz => (hmem z).mp hz) hT

/-- **Decomposition reduction theorem.**

A duplicate-free point list `S` in `Z_7^(d1+d2)` whose members are exactly the
members of the rectangle union `blocksPoints bs` is itself a packing whenever
the rectangle-union side conditions of `blocksPoints_packing` hold. -/
theorem decomposition_packing {d1 d2 : Nat}
    (bs : List (List (Z7Point d1) × List (Z7Point d2)))
    (S : List (Z7Point (d1 + d2)))
    (hS : S.Nodup)
    (hmem : ∀ z, z ∈ S ↔ z ∈ blocksPoints bs)
    (hnd : bs.Nodup)
    (hpack : ∀ b ∈ bs, Packing d1 b.1 ∧ Packing d2 b.2)
    (hsep : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        CrossIndep d1 b.1 c.1 ∨ CrossIndep d2 b.2 c.2)
    (hdisj : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        (∀ a ∈ b.1, ∀ a' ∈ c.1, a ≠ a') ∨
          (∀ x ∈ b.2, ∀ y ∈ c.2, x ≠ y)) :
    Packing (d1 + d2) S :=
  packing_of_mem_iff hS hmem (blocksPoints_packing bs hnd hpack hsep hdisj).1

/-- Decomposition reduction with the exact length count. -/
theorem decomposition_packing_length {d1 d2 : Nat}
    (bs : List (List (Z7Point d1) × List (Z7Point d2)))
    (S : List (Z7Point (d1 + d2)))
    (hS : S.Nodup)
    (hmem : ∀ z, z ∈ S ↔ z ∈ blocksPoints bs)
    (hlen : S.length = blocksWeight bs)
    (hnd : bs.Nodup)
    (hpack : ∀ b ∈ bs, Packing d1 b.1 ∧ Packing d2 b.2)
    (hsep : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        CrossIndep d1 b.1 c.1 ∨ CrossIndep d2 b.2 c.2)
    (hdisj : ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c →
        (∀ a ∈ b.1, ∀ a' ∈ c.1, a ≠ a') ∨
          (∀ x ∈ b.2, ∀ y ∈ c.2, x ≠ y)) :
    Packing (d1 + d2) S ∧ S.length = blocksWeight bs :=
  ⟨decomposition_packing bs S hS hmem hnd hpack hsep hdisj, hlen⟩

end Pod5W07R2

-- Axiom audit
#print axioms Pod5W07R2.absDiff_comm
#print axioms Pod5W07R2.cyc_comm
#print axioms Pod5W07R2.conflict_symm
#print axioms Pod5W07R2.crossIndep_symm
#print axioms Pod5W07R2.cat_left
#print axioms Pod5W07R2.cat_right
#print axioms Pod5W07R2.cat_inj
#print axioms Pod5W07R2.conflict_cat_iff
#print axioms Pod5W07R2.pairList_mem
#print axioms Pod5W07R2.pairList_length
#print axioms Pod5W07R2.nodup_map_of_injOn
#print axioms Pod5W07R2.pairList_nodup
#print axioms Pod5W07R2.prodZ7_mem_iff
#print axioms Pod5W07R2.prodZ7_length
#print axioms Pod5W07R2.prodZ7_nodup
#print axioms Pod5W07R2.prodZ7_packing
#print axioms Pod5W07R2.prodZ7_cross
#print axioms Pod5W07R2.prodZ7_disjoint
#print axioms Pod5W07R2.packing_nil
#print axioms Pod5W07R2.packing_append
#print axioms Pod5W07R2.blocksPoints_mem_iff
#print axioms Pod5W07R2.blocksPoints_length
#print axioms Pod5W07R2.blocksPoints_packing
#print axioms Pod5W07R2.rectangleUnion_packing
#print axioms Pod5W07R2.crossIndep_mono_left
#print axioms Pod5W07R2.crossIndep_mono_right
#print axioms Pod5W07R2.crossIndep_append_left
#print axioms Pod5W07R2.crossIndep_append_right
#print axioms Pod5W07R2.packing_subset
#print axioms Pod5W07R2.packing_of_mem_iff
#print axioms Pod5W07R2.decomposition_packing
#print axioms Pod5W07R2.decomposition_packing_length

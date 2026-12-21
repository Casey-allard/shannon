import Init
import Init.Omega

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

-- Axiom audit for every exported theorem
#print axioms Pod5Comp.absDiff_comm
#print axioms Pod5Comp.cyc_comm
#print axioms Pod5Comp.cyc_self
#print axioms Pod5Comp.z7Conflict_comm
#print axioms Pod5Comp.z7Conflict_self
#print axioms Pod5Comp.z7Packing_nil
#print axioms Pod5Comp.z7Packing_singleton
#print axioms Pod5Comp.z7Packing_append
#print axioms Pod5Comp.z7Packing_append_of_disjoint
#print axioms Pod5Comp.nodup_map_of_injOn
#print axioms Pod5Comp.catPoint_left
#print axioms Pod5Comp.catPoint_right
#print axioms Pod5Comp.catPoint_inj
#print axioms Pod5Comp.z7Conflict_cat_iff
#print axioms Pod5Comp.pairList_mem
#print axioms Pod5Comp.pairList_length
#print axioms Pod5Comp.pairList_nodup
#print axioms Pod5Comp.prodList_length
#print axioms Pod5Comp.prodList_mem_iff
#print axioms Pod5Comp.prodList_nodup
#print axioms Pod5Comp.z7Packing_product
#print axioms Pod5Comp.z7Nonconflict_of_crossFree_disjoint
#print axioms Pod5Comp.rectNonconflict_of_left
#print axioms Pod5Comp.rectNonconflict_of_right
#print axioms Pod5Comp.rectNonconflict_of_left_crossFree
#print axioms Pod5Comp.rectNonconflict_of_right_crossFree
#print axioms Pod5Comp.rectNonconflict_of_crossFree_both
#print axioms Pod5Comp.mem_rectUnion
#print axioms Pod5Comp.z7Packing_rectPair
#print axioms Pod5Comp.z7Packing_rectUnion
#print axioms Pod5Comp.z7Packing_base_add_extras
#print axioms Pod5Comp.z7Packing_snoc
#print axioms Pod5Comp.cyc7_translate
#print axioms Pod5Comp.addMod7_left_cancel
#print axioms Pod5Comp.z7Conflict_translate_iff
#print axioms Pod5Comp.z7Translate_inj
#print axioms Pod5Comp.z7Packing_translate
#print axioms Pod5Comp.z7Packing_shiftedProduct

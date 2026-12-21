/- Lean certificate compiled by tools/lean_cert_compiler.py
   witness: scratch/witness_d10_sub512.json
   witness sha256: 3ad3b64b070145b3096ef6fe82aacdf1b5e2ae4bcbe2bbdfe2e0878e8539b903
   d = 10, M = 512, checker = tree, prefix k = 10
   No #eval, no native_decide, no sorry/admit/axiom. -/

import Init
import Init.Omega

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace Pod5

/-! ## Canonical definitions (same conventions as Pod 5 Round-2 modules) -/

def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-! ## Fast coordinate-level conflict test on `List Nat` rows -/

/-- Cyclic closeness on digits `0..6`: difference of `max` and `min` in
`{0,1,6}`. -/
def qdCloseNat (a b : Nat) : Bool :=
  let raw := max a b - min a b
  raw == 1 || raw == 0 || raw == 6

/-- Digit test with `% 7` applied to both arguments (total on all `Nat`). -/
def qdCloseDigit (a b : Nat) : Bool :=
  qdCloseNat (a % 7) (b % 7)

theorem qdCloseNat_iff_fin (a b : Fin 7) :
    qdCloseNat a.val b.val = true ↔ p5Cyc 7 a.val b.val < 2 := by
  revert a b
  decide

theorem qdCloseDigit_iff (a b : Nat) :
    qdCloseDigit a b = true ↔ p5Cyc 7 (a % 7) (b % 7) < 2 := by
  have h := qdCloseNat_iff_fin ⟨a % 7, Nat.mod_lt a (by decide)⟩
    ⟨b % 7, Nat.mod_lt b (by decide)⟩
  simpa [qdCloseDigit] using h

theorem qdCloseDigit_self (a : Nat) : qdCloseDigit a a = true := by
  simp [qdCloseDigit, qdCloseNat]

/-- Coordinate-wise conflict test on two coordinate lists of equal length. -/
def qdConfList : List Nat → List Nat → Bool
  | [], [] => true
  | [], _ :: _ => false
  | _ :: _, [] => false
  | a :: as, b :: bs => qdCloseDigit a b && qdConfList as bs

theorem qdConfList_self : ∀ (r : List Nat), qdConfList r r = true
  | [] => rfl
  | a :: as => by
      simp [qdConfList, qdCloseDigit_self, qdConfList_self as]

theorem qdConfList_append (a b c d : List Nat) (hlen : a.length = b.length) :
    qdConfList (a ++ c) (b ++ d) =
      (qdConfList a b && qdConfList c d) := by
  induction a generalizing b with
  | nil =>
      cases b with
      | nil => simp [qdConfList]
      | cons _ _ => simp at hlen
  | cons x xs ih =>
      cases b with
      | nil => simp at hlen
      | cons y ys =>
          simp only [List.length_cons, Nat.succ.injEq] at hlen
          simp only [List.cons_append, qdConfList]
          rw [ih ys hlen]
          simp [Bool.and_assoc]

theorem qdConfList_iff (r s : List Nat) (hlen : r.length = s.length) :
    qdConfList r s = true ↔
      (∀ i : Nat, i < r.length →
        p5Cyc 7 (r.getD i 0 % 7) (s.getD i 0 % 7) < 2) := by
  induction r generalizing s with
  | nil =>
      cases s with
      | nil => simp [qdConfList]
      | cons _ _ => simp at hlen
  | cons a as ih =>
      cases s with
      | nil => simp at hlen
      | cons b bs =>
          have hlen' : as.length = bs.length := by simpa using hlen
          have hcons : qdConfList (a :: as) (b :: bs) = true ↔
              (qdCloseDigit a b = true ∧ qdConfList as bs = true) := by
            simp [qdConfList]
          rw [hcons, qdCloseDigit_iff, ih bs hlen']
          constructor
          · intro hp i hi
            rcases hp with ⟨h0, hrest⟩
            cases i with
            | zero => simpa using h0
            | succ j =>
                have hj : j < as.length := by
                  simp only [List.length_cons] at hi
                  omega
                have hh := hrest j hj
                simpa using hh
          · intro h
            constructor
            · have h0 := h 0 (by simp)
              simpa using h0
            · intro j hj
              have h' := h (j + 1) (by simp; omega)
              simpa using h'

/-! ## Bounded rows and conversion to the canonical `Z7Point` predicate -/

def qdRowToZ7 (d : Nat) (r : List Nat) : Z7Point d :=
  fun i => ⟨r.getD i.val 0 % 7, Nat.mod_lt _ (by decide)⟩

theorem qdConfList_iff_z7 (d : Nat) (r s : List Nat)
    (hr : r.length = d) (hs : s.length = d) :
    qdConfList r s = true ↔ p5Z7Conflict d (qdRowToZ7 d r) (qdRowToZ7 d s) := by
  have hiff := qdConfList_iff r s (by omega)
  constructor
  · intro hc i
    have hi := hiff.mp hc i.val (by omega)
    simpa [p5Z7Conflict, qdRowToZ7] using hi
  · intro hconf
    apply hiff.mpr
    intro i hi
    have h' := hconf ⟨i, by omega⟩
    simpa [p5Z7Conflict, qdRowToZ7] using h'

theorem qdRowToZ7_inj (d : Nat) (r s : List Nat)
    (hr : r.length = d) (hs : s.length = d)
    (hbr : ∀ x ∈ r, x < 7) (hbs : ∀ x ∈ s, x < 7)
    (h : qdRowToZ7 d r = qdRowToZ7 d s) : r = s := by
  apply List.ext_getElem
  · omega
  · intro i h1 h2
    have hi : i < d := by omega
    have hfun := congrFun h ⟨i, hi⟩
    have hval := congrArg Fin.val hfun
    have hgr : r.getD i 0 = r[i]'h1 := by simp [List.getD, h1]
    have hgs : s.getD i 0 = s[i]'h2 := by simp [List.getD, h2]
    have hbr7 : r[i]'h1 < 7 := hbr _ (List.getElem_mem h1)
    have hbs7 : s[i]'h2 < 7 := hbs _ (List.getElem_mem h2)
    simp only [qdRowToZ7] at hval
    rw [hgr, hgs, Nat.mod_eq_of_lt hbr7, Nat.mod_eq_of_lt hbs7] at hval
    exact hval

/-! ## Generic row-list checker -/

def qdOkWith (r : List Nat) (rs : List (List Nat)) : Bool :=
  rs.all (fun s => ! qdConfList r s)

def qdCheckRows : List (List Nat) → Bool
  | [] => true
  | r :: rs => qdOkWith r rs && qdCheckRows rs

theorem qdBoolAndLeft {a b : Bool} (h : (a && b) = true) : a = true := by
  cases a <;> simp_all

theorem qdBoolAndRight {a b : Bool} (h : (a && b) = true) : b = true := by
  cases a <;> simp_all

theorem qdBoolNotTrue {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

theorem qdOkWith_spec {r : List Nat} {s : List Nat} {rs : List (List Nat)}
    (h : qdOkWith r rs = true) (hs : s ∈ rs) : qdConfList r s = false := by
  have h1 := (List.all_eq_true.mp h) s hs
  exact qdBoolNotTrue h1

theorem qdCloseDigit_comm (a b : Nat) : qdCloseDigit a b = qdCloseDigit b a := by
  simp only [qdCloseDigit, qdCloseNat, Nat.max_comm (a % 7) (b % 7),
    Nat.min_comm (a % 7) (b % 7)]

theorem qdConfList_symm : ∀ {a b : List Nat},
    qdConfList a b = true → qdConfList b a = true := by
  intro a
  induction a with
  | nil =>
      intro b h
      cases b with
      | nil => rfl
      | cons _ _ => simp [qdConfList] at h
  | cons x xs ih =>
      intro b h
      cases b with
      | nil => simp [qdConfList] at h
      | cons y ys =>
          simp only [qdConfList, Bool.and_eq_true] at h
          obtain ⟨h0, hrest⟩ := h
          simp only [qdConfList, Bool.and_eq_true]
          exact ⟨by rw [qdCloseDigit_comm y x]; exact h0, ih hrest⟩

theorem qdCheckRows_sound (rows : List (List Nat)) (h : qdCheckRows rows = true) :
    rows.Nodup ∧ ∀ r ∈ rows, ∀ s ∈ rows, r ≠ s → qdConfList r s = false := by
  induction rows with
  | nil =>
      exact ⟨List.nodup_nil, by intro r hr; cases hr⟩
  | cons r rs ih =>
      change (qdOkWith r rs && qdCheckRows rs) = true at h
      have h1 : qdOkWith r rs = true := qdBoolAndLeft h
      have h2 : qdCheckRows rs = true := qdBoolAndRight h
      obtain ⟨hnd_rs, hconf_rs⟩ := ih h2
      have hrnotmem : r ∉ rs := by
        intro hmem
        have hs := qdOkWith_spec h1 hmem
        rw [qdConfList_self r] at hs
        exact Bool.noConfusion hs
      refine ⟨List.nodup_cons.mpr ⟨hrnotmem, hnd_rs⟩, ?_⟩
      intro a ha b hb hne
      rcases List.mem_cons.mp ha with ha0 | ha'
      · subst a
        rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          exact absurd rfl hne
        · exact qdOkWith_spec h1 hb'
      · rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          cases hc : qdConfList a r with
          | false => rfl
          | true =>
              exfalso
              have hsym : qdConfList r a = true := qdConfList_symm hc
              have hs := qdOkWith_spec h1 ha'
              rw [hsym] at hs
              exact Bool.noConfusion hs
        · exact hconf_rs a ha' b hb' hne


/-! ## Prefix-bucket checker -/

structure QdBucket where
  key : List Nat
  suffs : List (List Nat)

def qdCrossOk (as bs : List (List Nat)) : Bool :=
  as.all (fun a => bs.all (fun b => ! qdConfList a b))

def qdBucketRows (b : QdBucket) : List (List Nat) :=
  b.suffs.map (fun s => b.key ++ s)

def qdFlatten (bs : List QdBucket) : List (List Nat) :=
  bs.flatMap qdBucketRows

def qdCrossCheck (b c : QdBucket) : Bool :=
  (! qdConfList b.key c.key) || qdCrossOk b.suffs c.suffs

def qdCheckBucketsAux : List QdBucket → Bool
  | [] => true
  | b :: rest =>
      qdCheckRows b.suffs &&
      qdCheckBucketsAux rest &&
      rest.all (fun c => qdCrossCheck b c)

theorem qdAllAnd {α : Type} (f g : α → Bool) : ∀ (l : List α),
    l.all (fun a => f a && g a) = (l.all f && l.all g)
  | [] => rfl
  | a :: as => by
      simp only [List.all_cons, qdAllAnd f g as]
      cases f a <;> cases g a <;> simp [Bool.and_comm]

theorem qdAllSwap {α β : Type} (p : α → β → Bool) :
    ∀ (xs : List α) (ys : List β),
      xs.all (fun x => ys.all (fun y => p x y)) =
        ys.all (fun y => xs.all (fun x => p x y))
  | [], ys => by simp
  | x :: xs, ys => by
      simp only [List.all_cons]
      rw [qdAllSwap p xs ys]
      rw [qdAllAnd (fun y => p x y) (fun y => xs.all fun x => p x y) ys]

theorem qdCheckRows_append (xs ys : List (List Nat)) :
    qdCheckRows (xs ++ ys) =
      (qdCheckRows xs && qdCheckRows ys && qdCrossOk xs ys) := by
  induction xs with
  | nil => simp [qdCheckRows, qdCrossOk]
  | cons x xs ih =>
      have h1 : qdOkWith x (xs ++ ys) = (qdOkWith x xs && qdOkWith x ys) := by
        simp [qdOkWith, List.all_append]
      have h2 : qdCrossOk (x :: xs) ys = (qdOkWith x ys && qdCrossOk xs ys) := by
        simp [qdCrossOk, qdOkWith, List.all_cons]
      simp only [List.cons_append, qdCheckRows, ih, h1, h2]
      cases qdOkWith x xs <;> cases qdCheckRows xs <;> cases qdOkWith x ys <;>
        cases qdCrossOk xs ys <;> simp [Bool.and_comm]

theorem qdCrossOk_flatMap (xs : List (List Nat)) (bs : List QdBucket) :
    qdCrossOk xs (qdFlatten bs) = bs.all (fun b => qdCrossOk xs (qdBucketRows b)) := by
  unfold qdFlatten qdCrossOk
  simp only [List.all_flatMap]
  exact qdAllSwap (fun a c => (qdBucketRows c).all (fun b => ! qdConfList a b)) xs bs

theorem qdConfList_append_left (key r s : List Nat) :
    qdConfList (key ++ r) (key ++ s) = qdConfList r s := by
  rw [qdConfList_append key key r s (by simp), qdConfList_self key]
  rfl

theorem qdCheckRows_map_append (key : List Nat) (suffs : List (List Nat)) :
    qdCheckRows (suffs.map (fun s => key ++ s)) = qdCheckRows suffs := by
  have aux : ∀ (r : List Nat) (rs : List (List Nat)),
      qdOkWith (key ++ r) (rs.map (fun s => key ++ s)) = qdOkWith r rs := by
    intro r rs
    induction rs with
    | nil => rfl
    | cons s ss ih =>
        simp only [qdOkWith, List.map_cons, List.all_cons]
        rw [qdConfList_append_left]
        simp [Function.comp_def, qdConfList_append_left]
  induction suffs with
  | nil => rfl
  | cons s ss ih =>
      simp only [List.map_cons, qdCheckRows]
      rw [aux s ss, ih]

theorem qdCrossCheck_sound (b c : QdBucket) (hlen : b.key.length = c.key.length)
    (h : qdCrossCheck b c = true) :
    qdCrossOk (qdBucketRows b) (qdBucketRows c) = true := by
  have hor : (! qdConfList b.key c.key) = true ∨ qdCrossOk b.suffs c.suffs = true := by
    unfold qdCrossCheck at h
    cases hk : qdConfList b.key c.key with
    | false => simp_all
    | true => simp_all
  apply List.all_eq_true.mpr
  intro x hx
  apply List.all_eq_true.mpr
  intro y hy
  rcases List.mem_map.mp hx with ⟨s, hs, rfl⟩
  rcases List.mem_map.mp hy with ⟨t, ht, rfl⟩
  have happ := qdConfList_append b.key c.key s t hlen
  rcases hor with hk | hc
  · have hfalse : qdConfList b.key c.key = false := qdBoolNotTrue hk
    simp [happ, hfalse]
  · have hraw := (List.all_eq_true.mp ((List.all_eq_true.mp hc) s hs)) t ht
    have hfalse : qdConfList s t = false := qdBoolNotTrue hraw
    simp [happ, hfalse]

theorem qdCheckBucketsAux_sound (bs : List QdBucket)
    (hklen : ∀ b ∈ bs, ∀ c ∈ bs, b.key.length = c.key.length)
    (h : qdCheckBucketsAux bs = true) :
    qdCheckRows (qdFlatten bs) = true := by
  induction bs with
  | nil => rfl
  | cons b rest ih =>
      simp only [qdCheckBucketsAux, Bool.and_eq_true, List.all_eq_true] at h
      obtain ⟨⟨hwithin, hrest⟩, hcall⟩ := h
      have hb : qdCheckRows (qdBucketRows b) = true := by
        rw [qdBucketRows, qdCheckRows_map_append]
        exact hwithin
      have hr : qdCheckRows (qdFlatten rest) = true := by
        apply ih
        · intro x hx y hy
          exact hklen x (by simp [hx]) y (by simp [hy])
        · exact hrest
      have hcross : qdCrossOk (qdBucketRows b) (qdFlatten rest) = true := by
        rw [qdCrossOk_flatMap]
        apply List.all_eq_true.mpr
        intro c hc
        have hcc : qdCrossCheck b c = true := hcall c hc
        exact qdCrossCheck_sound b c (hklen b (by simp) c (by simp [hc])) hcc
      have hflat : qdFlatten (b :: rest) = qdBucketRows b ++ qdFlatten rest := by
        simp [qdFlatten]
      rw [hflat, qdCheckRows_append, hb, hr, hcross]
      rfl

/-! ## Shape checks and final soundness theorem -/

def qdShapeOk (d k : Nat) (bs : List QdBucket) : Bool :=
  decide (k ≤ d) &&
  bs.all (fun b =>
    decide (b.key.length = k) &&
    b.key.all (fun x => decide (x < 7)) &&
    b.suffs.all (fun s =>
      decide (s.length = d - k) && s.all (fun x => decide (x < 7))))

def qdCheckBuckets (d k : Nat) (bs : List QdBucket) : Bool :=
  qdShapeOk d k bs && qdCheckBucketsAux bs

theorem qdShapeOk_spec (d k : Nat) (bs : List QdBucket) (h : qdShapeOk d k bs = true) :
    k ≤ d ∧ ∀ b ∈ bs,
      b.key.length = k ∧ (∀ x ∈ b.key, x < 7) ∧
      (∀ s ∈ b.suffs, s.length = d - k ∧ ∀ x ∈ s, x < 7) := by
  unfold qdShapeOk at h
  rw [Bool.and_eq_true] at h
  obtain ⟨hk_le, hbs⟩ := h
  have hkd : k ≤ d := of_decide_eq_true hk_le
  refine ⟨hkd, ?_⟩
  intro b hb
  have hb1 := (List.all_eq_true.mp hbs) b hb
  rw [Bool.and_eq_true, Bool.and_eq_true] at hb1
  obtain ⟨⟨hkey, hkeyb⟩, hs⟩ := hb1
  have hk : b.key.length = k := of_decide_eq_true hkey
  have hkb : ∀ x ∈ b.key, x < 7 := by
    intro x hx
    exact of_decide_eq_true ((List.all_eq_true.mp hkeyb) x hx)
  refine ⟨hk, hkb, ?_⟩
  intro s hs'
  have hs1 := (List.all_eq_true.mp hs) s hs'
  rw [Bool.and_eq_true] at hs1
  obtain ⟨hsl, hsb⟩ := hs1
  exact ⟨of_decide_eq_true hsl,
    fun x hx => of_decide_eq_true ((List.all_eq_true.mp hsb) x hx)⟩

theorem qdFlatten_rows_props (d k : Nat) (bs : List QdBucket) (h : qdShapeOk d k bs = true) :
    ∀ r ∈ qdFlatten bs, r.length = d ∧ ∀ x ∈ r, x < 7 := by
  obtain ⟨hkd, hspec⟩ := qdShapeOk_spec d k bs h
  intro r hr
  rcases List.mem_flatMap.mp hr with ⟨b, hb, hrb⟩
  rcases List.mem_map.mp hrb with ⟨s, hs, rfl⟩
  obtain ⟨hk, hkb, hsall⟩ := hspec b hb
  obtain ⟨hsk, hsb7⟩ := hsall s hs
  constructor
  · simp only [List.length_append, hk, hsk]
    omega
  · intro x hx
    rcases List.mem_append.mp hx with hx1 | hx2
    · exact hkb x hx1
    · exact hsb7 x hx2

theorem qdNodupMap {α β : Type} (f : α → β) (l : List α)
    (hnd : l.Nodup) (hinj : ∀ a ∈ l, ∀ b ∈ l, f a = f b → a = b) :
    (l.map f).Nodup := by
  induction l with
  | nil => exact List.nodup_nil
  | cons a as ih =>
      rw [List.nodup_cons] at hnd
      obtain ⟨hanot, hndas⟩ := hnd
      rw [List.map_cons, List.nodup_cons]
      constructor
      · intro hmem
        rcases List.mem_map.mp hmem with ⟨b, hb, hfb⟩
        have hab := hinj a (by simp) b (by simp [hb]) hfb.symm
        subst hab
        exact hanot hb
      · apply ih hndas
        intro x hx y hy
        exact hinj x (by simp [hx]) y (by simp [hy])

theorem qdCheckBuckets_sound (d k : Nat) (bs : List QdBucket)
    (h : qdCheckBuckets d k bs = true) :
    ∃ S : List (Z7Point d),
      p5Z7Packing d S ∧ S.length = (qdFlatten bs).length := by
  have hshape : qdShapeOk d k bs = true := qdBoolAndLeft h
  have haux : qdCheckBucketsAux bs = true := qdBoolAndRight h
  have hprops := qdFlatten_rows_props d k bs hshape
  have hspec := qdShapeOk_spec d k bs hshape
  have hrows : qdCheckRows (qdFlatten bs) = true := by
    apply qdCheckBucketsAux_sound bs _ haux
    intro b hb c hc
    rw [(hspec.2 b hb).1, (hspec.2 c hc).1]
  obtain ⟨hrownd, hrowconf⟩ := qdCheckRows_sound _ hrows
  refine ⟨(qdFlatten bs).map (qdRowToZ7 d), ?_, ?_⟩
  · refine ⟨?_, ?_⟩
    · apply qdNodupMap
      · exact hrownd
      · intro r hr s hs heq
        exact qdRowToZ7_inj d r s (hprops r hr).1 (hprops s hs).1
          (hprops r hr).2 (hprops s hs).2 heq
    · intro x hx y hy hne hconf
      rcases List.mem_map.mp hx with ⟨r, hr, hxr⟩
      rcases List.mem_map.mp hy with ⟨s, hs, hys⟩
      subst hxr
      subst hys
      have hne_rs : r ≠ s := by
        intro hrs
        subst hrs
        exact hne rfl
      have htrue : qdConfList r s = true :=
        (qdConfList_iff_z7 d r s (hprops r hr).1 (hprops s hs).1).mpr hconf
      have hfalse := hrowconf r hr s hs hne_rs
      rw [htrue] at hfalse
      exact Bool.noConfusion hfalse
  · simp

/-! ## Recursive prefix-trie checker (higher-depth bucket refinement) -/

structure QdNode where
  key : Nat
  suffs : List (List Nat)
  children : List QdNode

def qdConsRows (k : Nat) (rs : List (List Nat)) : List (List Nat) :=
  rs.map (fun r => k :: r)

/-- Local rows of a trie node with `r` remaining prefix digits: the remaining
prefix digits of each path are prepended to the stored suffix rows. -/
def qdLocalRows : Nat → QdNode → List (List Nat)
  | 0, node => node.suffs
  | r + 1, node => node.children.flatMap (fun c => qdConsRows c.key (qdLocalRows r c))

def qdTreeSelf : Nat → QdNode → Bool
  | 0, node => qdCheckRows node.suffs
  | r + 1, node =>
      node.children.all (fun c => qdTreeSelf r c) &&
      qdTreeChildPairs r node.children
where
  qdTreeChildPairs : Nat → List QdNode → Bool
    | _, [] => true
    | r, c :: cs =>
        cs.all (fun d => (! qdCloseDigit c.key d.key) || qdTreePair r c d) &&
        qdTreeChildPairs r cs
  qdTreePair : Nat → QdNode → QdNode → Bool
    | 0, a, b => qdCrossOk a.suffs b.suffs
    | r + 1, a, b =>
        a.children.all (fun ca => b.children.all (fun cb =>
          (! qdCloseDigit ca.key cb.key) || qdTreePair r ca cb))

theorem qdConfList_symm_bool (a b : List Nat) : qdConfList a b = qdConfList b a := by
  cases h : qdConfList a b with
  | false =>
      cases h2 : qdConfList b a with
      | false => rfl
      | true =>
          have hh := qdConfList_symm h2
          rw [h] at hh
          exact Bool.noConfusion hh
  | true => exact (qdConfList_symm h).symm

theorem qdCrossOk_symm (xs ys : List (List Nat)) :
    qdCrossOk xs ys = qdCrossOk ys xs := by
  unfold qdCrossOk
  rw [qdAllSwap (fun x y => ! qdConfList x y) xs ys]
  simp [qdConfList_symm_bool]

theorem qdConfList_cons (k : Nat) (r s : List Nat) :
    qdConfList (k :: r) (k :: s) = qdConfList r s := by
  simp [qdConfList, qdCloseDigit_self]

theorem qdCheckRows_consRows (k : Nat) (rows : List (List Nat)) :
    qdCheckRows (rows.map (fun r => k :: r)) = qdCheckRows rows := by
  have aux : ∀ (r : List Nat) (rs : List (List Nat)),
      qdOkWith (k :: r) (rs.map (fun s => k :: s)) = qdOkWith r rs := by
    intro r rs
    induction rs with
    | nil => rfl
    | cons s ss ih =>
        simp only [qdOkWith, List.map_cons, List.all_cons]
        simp [Function.comp_def, qdConfList_cons]
  induction rows with
  | nil => rfl
  | cons r rs ih =>
      simp only [List.map_cons, qdCheckRows] at ih ⊢
      rw [aux r rs, ih]

theorem qdCrossOk_consRows (k l : Nat) (as bs : List (List Nat)) :
    qdCrossOk (as.map (fun a => k :: a)) (bs.map (fun b => l :: b)) =
      ((! qdCloseDigit k l) || qdCrossOk as bs) := by
  have hhead : ∀ (a : List Nat),
      (bs.map (fun b => l :: b)).all (fun y => ! qdConfList (k :: a) y) =
        ((! qdCloseDigit k l) || qdOkWith a bs) := by
    intro a
    induction bs with
    | nil => simp [qdOkWith]
    | cons b bs' ih =>
        simp only [List.map_cons, List.all_cons, qdOkWith] at ih ⊢
        rw [ih]
        simp only [qdConfList]
        cases qdCloseDigit k l <;> simp
  induction as with
  | nil => simp [qdCrossOk]
  | cons a as' ih =>
      simp only [List.map_cons, qdCrossOk, List.all_cons] at ih ⊢
      rw [hhead a, ih]
      cases qdCloseDigit k l <;> simp [qdOkWith]

theorem qdCrossOk_flatMapGen {α : Type} (xs : List (List Nat)) (l : List α)
    (f : α → List (List Nat)) :
    qdCrossOk xs (l.flatMap f) = l.all (fun a => qdCrossOk xs (f a)) := by
  unfold qdCrossOk
  simp only [List.all_flatMap]
  exact qdAllSwap (fun a c => (f c).all (fun b => ! qdConfList a b)) xs l

theorem qdCrossOk_flatMapGen_left {α : Type} (ys : List (List Nat)) (l : List α)
    (f : α → List (List Nat)) :
    qdCrossOk (l.flatMap f) ys = l.all (fun a => qdCrossOk (f a) ys) := by
  rw [qdCrossOk_symm, qdCrossOk_flatMapGen]
  apply congrArg (fun g => l.all g)
  funext a
  exact qdCrossOk_symm ys (f a)

theorem qdTreeChildren_self (r : Nat) (cs : List QdNode)
    (hself : ∀ c ∈ cs, qdCheckRows (qdLocalRows r c) = true)
    (hpairs : qdTreeSelf.qdTreeChildPairs r cs = true)
    (hpairSound : ∀ a b : QdNode, qdTreeSelf.qdTreePair r a b = true →
      qdCrossOk (qdLocalRows r a) (qdLocalRows r b) = true) :
    qdCheckRows (cs.flatMap (fun c => qdConsRows c.key (qdLocalRows r c))) = true := by
  induction cs with
  | nil => rfl
  | cons c rest ih =>
      simp only [List.flatMap_cons]
      have hp := hpairs
      simp only [qdTreeSelf.qdTreeChildPairs, Bool.and_eq_true, List.all_eq_true] at hp
      obtain ⟨hpc, hprest⟩ := hp
      have hc0 : qdCheckRows (qdConsRows c.key (qdLocalRows r c)) =
          qdCheckRows (qdLocalRows r c) := qdCheckRows_consRows c.key _
      have hc : qdCheckRows (qdConsRows c.key (qdLocalRows r c)) = true := by
        rw [hc0]
        exact hself c (by simp)
      have hrest : qdCheckRows (rest.flatMap (fun d => qdConsRows d.key (qdLocalRows r d))) = true := by
        apply ih
        · intro d hd
          exact hself d (by simp [hd])
        · exact hprest
      have hcross : qdCrossOk (qdConsRows c.key (qdLocalRows r c))
          (rest.flatMap (fun d => qdConsRows d.key (qdLocalRows r d))) = true := by
        rw [qdCrossOk_flatMapGen]
        apply List.all_eq_true.mpr
        intro d hd
        have hcr : qdCrossOk (qdConsRows c.key (qdLocalRows r c))
            (qdConsRows d.key (qdLocalRows r d)) =
            ((! qdCloseDigit c.key d.key) || qdCrossOk (qdLocalRows r c) (qdLocalRows r d)) :=
          qdCrossOk_consRows c.key d.key _ _
        rw [hcr]
        have hcd := hpc d hd
        cases hclose : qdCloseDigit c.key d.key with
        | false => simp
        | true =>
            have hpair : qdTreeSelf.qdTreePair r c d = true := by
              simpa [hclose] using hcd
            exact hpairSound c d hpair
      rw [qdCheckRows_append, hc, hrest, hcross]
      rfl

theorem qdTree_sound_mutual :
    ∀ r : Nat,
      (∀ node : QdNode, qdTreeSelf r node = true →
        qdCheckRows (qdLocalRows r node) = true) ∧
      (∀ a b : QdNode, qdTreeSelf.qdTreePair r a b = true →
        qdCrossOk (qdLocalRows r a) (qdLocalRows r b) = true) := by
  intro r
  induction r with
  | zero =>
      constructor
      · intro node h
        exact h
      · intro a b h
        exact h
  | succ r ih =>
      obtain ⟨ihself, ihpair⟩ := ih
      constructor
      · intro node h
        simp only [qdTreeSelf, Bool.and_eq_true, List.all_eq_true] at h
        obtain ⟨hchildren, hpairs⟩ := h
        have hselfc : ∀ c ∈ node.children, qdCheckRows (qdLocalRows r c) = true := by
          intro c hc
          exact ihself c (hchildren c hc)
        have hres := qdTreeChildren_self r node.children hselfc hpairs ihpair
        simpa [qdLocalRows] using hres
      · intro a b h
        simp only [qdTreeSelf.qdTreePair, List.all_eq_true] at h
        simp only [qdLocalRows]
        rw [qdCrossOk_flatMapGen_left]
        apply List.all_eq_true.mpr
        intro ca hca
        rw [qdCrossOk_flatMapGen]
        apply List.all_eq_true.mpr
        intro cb hcb
        have hcr : qdCrossOk (qdConsRows ca.key (qdLocalRows r ca))
            (qdConsRows cb.key (qdLocalRows r cb)) =
            ((! qdCloseDigit ca.key cb.key) || qdCrossOk (qdLocalRows r ca) (qdLocalRows r cb)) :=
          qdCrossOk_consRows ca.key cb.key _ _
        rw [hcr]
        have hpair := h ca hca cb hcb
        cases hclose : qdCloseDigit ca.key cb.key with
        | false => simp
        | true =>
            have htp : qdTreeSelf.qdTreePair r ca cb = true := by
              simpa [hclose] using hpair
            have hh := ihpair ca cb htp
            simp [hh]

/-! ## Trie shape checks and final tree soundness theorem -/

def qdNodeShape (d k : Nat) : Nat → QdNode → Bool
  | 0, node =>
      node.suffs.all (fun s => decide (s.length = d - k) &&
        s.all (fun x => decide (x < 7)))
  | r + 1, node =>
      node.children.all (fun c => decide (c.key < 7) && qdNodeShape d k r c)

theorem qdNodeShape_succ (d k r : Nat) (node : QdNode) :
    qdNodeShape d k (r + 1) node =
      node.children.all (fun c => decide (c.key < 7) && qdNodeShape d k r c) := rfl

theorem qdLocalRows_shape (d k : Nat) :
    ∀ (r : Nat) (node : QdNode), qdNodeShape d k r node = true →
      ∀ row ∈ qdLocalRows r node,
        row.length = r + (d - k) ∧ ∀ x ∈ row, x < 7 := by
  intro r
  induction r with
  | zero =>
      intro node h row hrow
      simp only [qdNodeShape, List.all_eq_true] at h
      have hrow' := h row hrow
      rw [Bool.and_eq_true] at hrow'
      obtain ⟨hl, hb⟩ := hrow'
      refine ⟨by simpa using of_decide_eq_true hl, ?_⟩
      intro x hx
      exact of_decide_eq_true ((List.all_eq_true.mp hb) x hx)
  | succ r ih =>
      intro node h row hrow
      simp only [qdNodeShape, List.all_eq_true] at h
      rcases List.mem_flatMap.mp hrow with ⟨c, hc, hrowc⟩
      rcases List.mem_map.mp hrowc with ⟨row', hrow', rfl⟩
      have hc' := h c hc
      rw [Bool.and_eq_true] at hc'
      obtain ⟨hck, hcshape⟩ := hc'
      have hck7 : c.key < 7 := of_decide_eq_true hck
      obtain ⟨hlen, hbounds⟩ := ih c hcshape row' hrow'
      constructor
      · simp only [List.length_cons, hlen]
        omega
      · intro x hx
        rcases List.mem_cons.mp hx with rfl | hx'
        · exact hck7
        · exact hbounds x hx'

theorem qdRows_to_packing (d : Nat) (rows : List (List Nat))
    (hcheck : qdCheckRows rows = true)
    (hprops : ∀ r ∈ rows, r.length = d ∧ ∀ x ∈ r, x < 7) :
    ∃ S : List (Z7Point d), p5Z7Packing d S ∧ S.length = rows.length := by
  obtain ⟨hrownd, hrowconf⟩ := qdCheckRows_sound rows hcheck
  refine ⟨rows.map (qdRowToZ7 d), ?_, ?_⟩
  · refine ⟨?_, ?_⟩
    · apply qdNodupMap
      · exact hrownd
      · intro r hr s hs heq
        exact qdRowToZ7_inj d r s (hprops r hr).1 (hprops s hs).1
          (hprops r hr).2 (hprops s hs).2 heq
    · intro x hx y hy hne hconf
      rcases List.mem_map.mp hx with ⟨r, hr, hxr⟩
      rcases List.mem_map.mp hy with ⟨s, hs, hys⟩
      subst hxr
      subst hys
      have hne_rs : r ≠ s := by
        intro hrs
        subst hrs
        exact hne rfl
      have htrue : qdConfList r s = true :=
        (qdConfList_iff_z7 d r s (hprops r hr).1 (hprops s hs).1).mpr hconf
      have hfalse := hrowconf r hr s hs hne_rs
      rw [htrue] at hfalse
      exact Bool.noConfusion hfalse
  · simp

def qdCheckTree (d k : Nat) (root : QdNode) : Bool :=
  decide (k ≤ d) && qdNodeShape d k k root && qdTreeSelf k root

theorem qdCheckTree_sound (d k : Nat) (root : QdNode)
    (h : qdCheckTree d k root = true) :
    ∃ S : List (Z7Point d),
      p5Z7Packing d S ∧ S.length = (qdLocalRows k root).length := by
  unfold qdCheckTree at h
  rw [Bool.and_eq_true, Bool.and_eq_true] at h
  obtain ⟨⟨hkle, hshape⟩, hself⟩ := h
  have hkd : k ≤ d := of_decide_eq_true hkle
  have hrows : qdCheckRows (qdLocalRows k root) = true :=
    (qdTree_sound_mutual k).1 root hself
  have hprops : ∀ r ∈ qdLocalRows k root, r.length = d ∧ ∀ x ∈ r, x < 7 := by
    intro row hrow
    obtain ⟨hlen, hb⟩ := qdLocalRows_shape d k k root hshape row hrow
    refine ⟨?_, hb⟩
    rw [hlen]
    omega
  exact qdRows_to_packing d (qdLocalRows k root) hrows hprops

/-! ## Concrete witness data (512 points in `Z_7^10`, recursive prefix trie) -/

/-! Source: `scratch/witness_d10_sub512.json` sha256 `3ad3b64b070145b3096ef6fe82aacdf1b5e2ae4bcbe2bbdfe2e0878e8539b903`.
Prefix/trie depth `k = 10`; 512 nonempty prefix buckets
at depth k; 0 candidate point pairs at depth k
(prefix-close in all k prefix coordinates); 0 conflicts verified separately by
the exact full-coordinate check below. -/

def d10Sub512Root : QdNode :=
  { key := 0, suffs := [], children := [
      { key := 0, suffs := [], children := [
          { key := 0, suffs := [], children := [
              { key := 0, suffs := [], children := [
                  { key := 0, suffs := [], children := [
                      { key := 4, suffs := [], children := [
                          { key := 0, suffs := [], children := [
                              { key := 3, suffs := [], children := [
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 1, suffs := [], children := [
                              { key := 3, suffs := [], children := [
                                  { key := 4, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 3, suffs := [], children := [
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 4, suffs := [], children := [
                              { key := 4, suffs := [], children := [
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 5, suffs := [], children := [
                              { key := 3, suffs := [], children := [
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 6, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 6, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 3, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] }
                        ] }
                    ] },
                  { key := 6, suffs := [], children := [
                      { key := 3, suffs := [], children := [
                          { key := 0, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 1, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 1, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] },
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 2, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 3, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] },
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 4, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] },
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] },
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 5, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 6, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] }
                        ] },
                      { key := 6, suffs := [], children := [
                          { key := 2, suffs := [], children := [
                              { key := 3, suffs := [], children := [
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 3, suffs := [], children := [
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 4, suffs := [], children := [
                              { key := 4, suffs := [], children := [
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 5, suffs := [], children := [
                              { key := 3, suffs := [], children := [
                                  { key := 1, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 6, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 6, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 2, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] }
                        ] }
                    ] }
                ] },
              { key := 1, suffs := [], children := [
                  { key := 5, suffs := [], children := [
                      { key := 5, suffs := [], children := [
                          { key := 0, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 1, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 1, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 5, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] },
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 6, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] },
                          { key := 2, suffs := [], children := [
                              { key := 0, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 1, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 4, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 2, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 5, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] },
                                      { key := 4, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 3, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 2, suffs := [], children := [
                                          { key := 3, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 5, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 2, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 3, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 4, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 4, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 5, suffs := [], children := [
                                      { key := 6, suffs := [], children := [
                                          { key := 6, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 6, suffs := [], children := [
                                      { key := 3, suffs := [], children := [
                                          { key := 1, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] },
                              { key := 4, suffs := [], children := [
                                  { key := 0, suffs := [], children := [
                                      { key := 1, suffs := [], children := [
                                          { key := 0, suffs := [[]], children := [] }
                                        ] }
                                    ] },
                                  { key := 1, suffs := [], children := [
                                      { key := 0, suffs := [], children := [
                                          { key := 2, suffs := [[]], children := [] }
                                        ] }
                                    ] }
                                ] }
                            ] }
                        ] }
                    ] }
                ] }
            ] }
        ] }
    ] }

theorem d10Sub512_check : qdCheckTree 10 10 d10Sub512Root = true := by decide

theorem d10Sub512_length : (qdLocalRows 10 d10Sub512Root).length = 512 := by decide

theorem d10Sub512_packing :
    ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 512 := by
  obtain ⟨S, hP, hL⟩ := qdCheckTree_sound 10 10 d10Sub512Root d10Sub512_check
  exact ⟨S, hP, by rw [hL, d10Sub512_length]⟩

end Pod5

#print axioms Pod5.qdCloseNat_iff_fin
#print axioms Pod5.qdCloseDigit_iff
#print axioms Pod5.qdConfList_append
#print axioms Pod5.qdConfList_iff
#print axioms Pod5.qdConfList_iff_z7
#print axioms Pod5.qdRowToZ7_inj
#print axioms Pod5.qdCheckRows_sound
#print axioms Pod5.qdCheckBucketsAux_sound
#print axioms Pod5.qdShapeOk_spec
#print axioms Pod5.qdFlatten_rows_props
#print axioms Pod5.qdCheckBuckets_sound
#print axioms Pod5.qdConfList_symm_bool
#print axioms Pod5.qdCrossOk_symm
#print axioms Pod5.qdConfList_cons
#print axioms Pod5.qdCheckRows_consRows
#print axioms Pod5.qdCrossOk_consRows
#print axioms Pod5.qdCrossOk_flatMapGen
#print axioms Pod5.qdCrossOk_flatMapGen_left
#print axioms Pod5.qdTreeChildren_self
#print axioms Pod5.qdTree_sound_mutual
#print axioms Pod5.qdNodeShape_succ
#print axioms Pod5.qdLocalRows_shape
#print axioms Pod5.qdRows_to_packing
#print axioms Pod5.qdCheckTree_sound
#print axioms Pod5.d10Sub512_check
#print axioms Pod5.d10Sub512_length
#print axioms Pod5.d10Sub512_packing

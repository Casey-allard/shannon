/- Lean certificate compiled by tools/lean_cert_compiler.py
   witness: scratch/subsets/d8_sub1000.json
   witness sha256: 81bd28004e69d721fbbeef7f4a1c61249172c8dcbfb9aaf3f5c84179062800ac
   d = 8, M = 1000, prefix k = 4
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

/-! ## Concrete witness data (1000 points in `Z_7^8`) -/

/-! Source: `scratch/subsets/d8_sub1000.json` sha256 `81bd28004e69d721fbbeef7f4a1c61249172c8dcbfb9aaf3f5c84179062800ac`.
Prefix length `k = 4`; 20 nonempty prefix buckets;
73797 candidate point pairs after prefix pruning
(25055 within-bucket + 48742
prefix-close cross-bucket); 0 conflicting candidates by `decide` below. -/

def sub1000Buckets : List QdBucket :=
  [ { key := [0, 2, 1, 0], suffs := [
        [0, 0, 6, 3]
      , [0, 1, 5, 5]
      , [0, 2, 5, 0]
      , [0, 3, 3, 4]
      , [0, 3, 4, 2]
      , [0, 4, 3, 6]
      , [0, 5, 2, 1]
      , [0, 6, 0, 1]
      , [1, 0, 0, 5]
      , [1, 1, 0, 0]
      , [1, 2, 6, 2]
      , [1, 3, 5, 4]
      , [1, 4, 5, 6]
      , [1, 5, 4, 1]
      , [1, 6, 1, 3]
      , [2, 0, 2, 0]
      , [2, 1, 1, 2]
      , [2, 2, 0, 4]
      , [2, 3, 0, 6]
      , [2, 4, 6, 1]
      , [2, 5, 3, 3]
      , [2, 5, 5, 3]
      , [2, 6, 2, 5]
      , [3, 0, 3, 2]
      , [3, 0, 4, 0]
      , [3, 1, 2, 4]
      , [3, 2, 2, 6]
      , [3, 3, 1, 1]
      , [3, 4, 0, 3]
      , [3, 6, 4, 5]
      , [4, 0, 2, 6]
      , [4, 0, 5, 2]
      , [4, 1, 1, 1]
      , [4, 2, 0, 3]
      , [4, 3, 6, 5]
      , [4, 4, 6, 0]
      , [4, 5, 5, 2]
      , [4, 6, 2, 4]
      , [4, 6, 6, 0]
      , [5, 0, 3, 1]
      , [5, 0, 4, 6]
      , [5, 1, 2, 3]
      , [5, 2, 2, 5]
      , [5, 3, 1, 0]
      , [5, 4, 0, 2]
      , [5, 5, 6, 4]
      , [5, 6, 4, 4]
      , [6, 0, 5, 1]
      , [6, 1, 4, 3]
      , [6, 2, 3, 0]
      , [6, 3, 2, 2]
      , [6, 4, 1, 4]
      , [6, 5, 1, 6]
      , [6, 6, 6, 6]
      ] }
  , { key := [0, 2, 1, 1], suffs := [
        [0, 0, 2, 1]
      , [0, 1, 1, 3]
      , [0, 2, 0, 5]
      , [0, 3, 0, 0]
      , [0, 4, 6, 2]
      , [0, 5, 3, 4]
      , [0, 5, 5, 4]
      , [0, 6, 3, 6]
      , [1, 0, 3, 3]
      , [1, 0, 4, 1]
      , [1, 1, 2, 5]
      , [1, 2, 2, 0]
      , [1, 3, 1, 2]
      , [1, 4, 0, 4]
      , [1, 5, 0, 6]
      , [1, 6, 5, 6]
      , [2, 0, 5, 3]
      , [2, 1, 4, 5]
      , [2, 2, 3, 2]
      , [2, 2, 4, 0]
      , [2, 3, 2, 4]
      , [2, 4, 2, 6]
      , [2, 5, 1, 1]
      , [2, 6, 6, 1]
      , [3, 0, 6, 5]
      , [3, 1, 6, 0]
      , [3, 2, 5, 2]
      , [3, 3, 4, 4]
      , [3, 4, 3, 1]
      , [3, 6, 0, 3]
      , [4, 1, 4, 4]
      , [4, 2, 3, 1]
      , [4, 2, 4, 6]
      , [4, 3, 2, 3]
      , [4, 4, 1, 5]
      , [4, 5, 1, 0]
      , [5, 0, 6, 4]
      , [5, 1, 6, 6]
      , [5, 2, 5, 1]
      , [5, 3, 4, 3]
      , [5, 4, 3, 0]
      , [5, 4, 3, 5]
      , [5, 5, 2, 2]
      , [5, 6, 0, 2]
      , [6, 0, 1, 6]
      , [6, 1, 0, 1]
      , [6, 2, 6, 3]
      , [6, 3, 5, 5]
      , [6, 4, 5, 0]
      , [6, 5, 4, 2]
      , [6, 6, 1, 4]
      ] }
  , { key := [0, 2, 1, 2], suffs := [
        [0, 0, 5, 4]
      , [0, 1, 5, 6]
      , [0, 2, 3, 3]
      , [0, 2, 4, 1]
      , [0, 3, 2, 5]
      , [0, 4, 2, 0]
      , [0, 5, 1, 2]
      , [0, 6, 6, 2]
      , [1, 0, 0, 6]
      , [1, 1, 6, 1]
      , [1, 2, 5, 3]
      , [1, 3, 4, 5]
      , [1, 4, 3, 2]
      , [1, 4, 4, 0]
      , [1, 6, 0, 4]
      , [2, 0, 1, 1]
      , [2, 1, 0, 3]
      , [2, 2, 6, 5]
      , [2, 3, 6, 0]
      , [2, 4, 5, 2]
      , [2, 5, 2, 4]
      , [2, 5, 4, 4]
      , [2, 6, 2, 6]
      , [3, 0, 2, 3]
      , [3, 1, 1, 5]
      , [3, 2, 1, 0]
      , [3, 3, 0, 2]
      , [3, 4, 6, 4]
      , [3, 5, 6, 6]
      , [3, 6, 3, 1]
      , [4, 0, 1, 0]
      , [4, 1, 0, 2]
      , [4, 2, 6, 4]
      , [4, 3, 6, 6]
      , [4, 4, 5, 1]
      , [4, 5, 4, 3]
      , [4, 6, 1, 5]
      , [4, 6, 5, 1]
      , [5, 0, 2, 2]
      , [5, 1, 1, 4]
      , [5, 2, 1, 6]
      , [5, 3, 0, 1]
      , [5, 4, 6, 3]
      , [5, 5, 5, 5]
      , [5, 6, 3, 0]
      , [6, 0, 3, 4]
      , [6, 0, 4, 2]
      , [6, 1, 3, 6]
      , [6, 2, 2, 1]
      , [6, 3, 1, 3]
      , [6, 4, 0, 5]
      , [6, 5, 0, 0]
      , [6, 6, 5, 0]
      ] }
  , { key := [0, 2, 1, 3], suffs := [
        [0, 0, 1, 2]
      , [0, 1, 0, 4]
      , [0, 2, 0, 6]
      , [0, 3, 6, 1]
      , [0, 4, 5, 3]
      , [0, 5, 4, 5]
      , [0, 6, 2, 0]
      , [1, 0, 2, 4]
      , [1, 1, 2, 6]
      , [1, 2, 1, 1]
      , [1, 3, 0, 3]
      , [1, 4, 6, 5]
      , [1, 5, 6, 0]
      , [1, 6, 3, 2]
      , [2, 0, 4, 4]
      , [2, 0, 4, 6]
      , [2, 1, 3, 1]
      , [2, 2, 2, 3]
      , [2, 3, 1, 5]
      , [2, 4, 1, 0]
      , [2, 5, 0, 2]
      , [2, 6, 5, 2]
      , [3, 0, 6, 6]
      , [3, 1, 5, 1]
      , [3, 2, 3, 5]
      , [3, 2, 4, 3]
      , [3, 3, 3, 0]
      , [3, 4, 2, 2]
      , [3, 6, 6, 4]
      , [4, 0, 4, 3]
      , [4, 1, 3, 0]
      , [4, 2, 2, 2]
      , [4, 3, 1, 4]
      , [4, 4, 1, 6]
      , [4, 5, 0, 1]
      , [5, 0, 5, 5]
      , [5, 1, 5, 0]
      , [5, 2, 3, 4]
      , [5, 2, 4, 2]
      , [5, 3, 3, 6]
      , [5, 4, 2, 1]
      , [5, 5, 1, 3]
      , [5, 6, 6, 3]
      , [6, 0, 0, 0]
      , [6, 1, 6, 2]
      , [6, 2, 5, 4]
      , [6, 3, 5, 6]
      , [6, 4, 3, 3]
      , [6, 4, 4, 1]
      , [6, 5, 2, 5]
      , [6, 6, 0, 5]
      ] }
  , { key := [0, 2, 1, 4], suffs := [
        [0, 0, 4, 0]
      , [0, 0, 4, 5]
      , [0, 1, 3, 2]
      , [0, 2, 2, 4]
      , [0, 3, 2, 6]
      , [0, 4, 1, 1]
      , [0, 5, 0, 3]
      , [0, 6, 5, 3]
      , [1, 0, 6, 0]
      , [1, 1, 5, 2]
      , [1, 2, 4, 4]
      , [1, 2, 4, 6]
      , [1, 3, 3, 1]
      , [1, 4, 2, 3]
      , [1, 5, 1, 5]
      , [1, 6, 6, 5]
      , [2, 0, 0, 2]
      , [2, 1, 6, 4]
      , [2, 2, 6, 6]
      , [2, 3, 5, 1]
      , [2, 4, 3, 5]
      , [2, 4, 4, 3]
      , [2, 5, 3, 0]
      , [2, 6, 1, 0]
      , [3, 0, 1, 4]
      , [3, 1, 1, 6]
      , [3, 2, 0, 1]
      , [3, 3, 6, 3]
      , [3, 4, 5, 5]
      , [3, 5, 1, 4]
      , [3, 5, 5, 0]
      , [3, 6, 2, 2]
      , [4, 0, 0, 1]
      , [4, 1, 6, 3]
      , [4, 2, 5, 5]
      , [4, 3, 5, 0]
      , [4, 4, 3, 4]
      , [4, 4, 4, 2]
      , [4, 5, 3, 6]
      , [5, 0, 1, 3]
      , [5, 1, 0, 5]
      , [5, 2, 0, 0]
      , [5, 3, 6, 2]
      , [5, 4, 5, 4]
      , [5, 5, 5, 6]
      , [5, 6, 2, 1]
      , [5, 6, 4, 1]
      , [6, 0, 2, 5]
      , [6, 1, 2, 0]
      , [6, 2, 1, 2]
      , [6, 3, 0, 4]
      , [6, 4, 0, 6]
      , [6, 5, 6, 1]
      , [6, 6, 3, 3]
      ] }
  , { key := [0, 2, 1, 5], suffs := [
        [0, 0, 0, 3]
      , [0, 1, 6, 5]
      , [0, 2, 6, 0]
      , [0, 3, 5, 2]
      , [0, 4, 4, 4]
      , [0, 5, 3, 1]
      , [0, 6, 1, 1]
      , [1, 0, 1, 5]
      , [1, 1, 1, 0]
      , [1, 2, 0, 2]
      , [1, 3, 6, 4]
      , [1, 4, 5, 6]
      , [1, 5, 5, 1]
      , [1, 6, 2, 3]
      , [2, 0, 3, 0]
      , [2, 1, 2, 2]
      , [2, 2, 1, 4]
      , [2, 4, 0, 0]
      , [2, 5, 6, 3]
      , [2, 6, 3, 5]
      , [2, 6, 4, 3]
      , [3, 0, 5, 0]
      , [3, 1, 4, 2]
      , [3, 3, 2, 0]
      , [3, 4, 1, 2]
      , [3, 6, 5, 5]
      , [4, 0, 3, 6]
      , [4, 1, 2, 1]
      , [4, 2, 1, 3]
      , [4, 3, 0, 5]
      , [4, 4, 0, 0]
      , [4, 5, 6, 2]
      , [4, 6, 3, 4]
      , [5, 0, 5, 6]
      , [5, 1, 3, 3]
      , [5, 1, 4, 1]
      , [5, 2, 2, 5]
      , [5, 3, 2, 0]
      , [5, 4, 1, 2]
      , [5, 5, 0, 4]
      , [5, 6, 5, 4]
      , [6, 0, 6, 1]
      , [6, 1, 5, 3]
      , [6, 2, 4, 5]
      , [6, 3, 3, 2]
      , [6, 3, 4, 0]
      , [6, 4, 2, 4]
      , [6, 5, 2, 6]
      , [6, 6, 0, 6]
      ] }
  , { key := [0, 2, 1, 6], suffs := [
        [0, 0, 3, 0]
      , [0, 1, 2, 2]
      , [0, 2, 1, 4]
      , [0, 3, 1, 6]
      , [0, 4, 0, 1]
      , [0, 5, 6, 3]
      , [0, 6, 4, 3]
      , [1, 0, 5, 0]
      , [1, 1, 3, 4]
      , [1, 1, 4, 2]
      , [1, 2, 3, 6]
      , [1, 3, 2, 1]
      , [1, 4, 1, 3]
      , [1, 5, 0, 5]
      , [2, 0, 6, 2]
      , [2, 1, 5, 4]
      , [2, 2, 5, 6]
      , [2, 3, 3, 3]
      , [2, 3, 4, 1]
      , [2, 4, 2, 5]
      , [2, 5, 2, 0]
      , [2, 6, 0, 0]
      , [3, 0, 0, 4]
      , [3, 1, 0, 6]
      , [3, 2, 6, 1]
      , [3, 3, 5, 3]
      , [3, 4, 4, 5]
      , [3, 5, 4, 0]
      , [3, 6, 1, 2]
      , [4, 1, 5, 4]
      , [4, 3, 3, 2]
      , [4, 4, 2, 4]
      , [4, 5, 2, 6]
      , [5, 0, 0, 3]
      , [5, 1, 0, 5]
      , [5, 2, 6, 0]
      , [5, 3, 5, 2]
      , [5, 4, 4, 4]
      , [5, 5, 4, 6]
      , [5, 6, 1, 1]
      , [6, 0, 2, 5]
      , [6, 1, 1, 0]
      , [6, 2, 0, 2]
      , [6, 3, 6, 4]
      , [6, 4, 6, 6]
      , [6, 5, 5, 1]
      , [6, 6, 2, 3]
      ] }
  , { key := [0, 2, 6, 0], suffs := [
        [0, 0, 6, 3]
      , [0, 1, 5, 5]
      , [0, 2, 5, 0]
      , [0, 3, 3, 4]
      , [0, 3, 4, 2]
      , [0, 4, 3, 6]
      , [0, 5, 2, 1]
      , [0, 6, 0, 1]
      , [1, 0, 0, 5]
      , [1, 1, 0, 0]
      , [1, 2, 6, 2]
      , [1, 3, 5, 4]
      , [1, 4, 5, 6]
      , [1, 5, 4, 1]
      , [1, 6, 1, 3]
      , [2, 0, 2, 0]
      , [2, 1, 1, 2]
      , [2, 2, 0, 4]
      , [2, 3, 0, 6]
      , [2, 4, 6, 1]
      , [2, 5, 3, 3]
      , [2, 5, 5, 3]
      , [2, 6, 2, 5]
      , [3, 0, 3, 2]
      , [3, 0, 4, 0]
      , [3, 1, 2, 4]
      , [3, 2, 2, 6]
      , [3, 3, 1, 1]
      , [3, 4, 0, 3]
      , [3, 6, 4, 5]
      , [4, 0, 2, 6]
      , [4, 0, 5, 2]
      , [4, 1, 1, 1]
      , [4, 2, 0, 3]
      , [4, 3, 6, 5]
      , [4, 4, 6, 0]
      , [4, 5, 5, 2]
      , [4, 6, 2, 4]
      , [4, 6, 6, 0]
      , [5, 0, 3, 1]
      , [5, 0, 4, 6]
      , [5, 1, 2, 3]
      , [5, 2, 2, 5]
      , [5, 3, 1, 0]
      , [5, 4, 0, 2]
      , [5, 5, 6, 4]
      , [5, 6, 4, 4]
      , [6, 0, 5, 1]
      , [6, 1, 4, 3]
      , [6, 2, 3, 0]
      , [6, 3, 2, 2]
      , [6, 4, 1, 4]
      , [6, 5, 1, 6]
      , [6, 6, 6, 6]
      ] }
  , { key := [0, 2, 6, 1], suffs := [
        [0, 0, 2, 1]
      , [0, 1, 1, 3]
      , [0, 2, 0, 5]
      , [0, 3, 0, 0]
      , [0, 4, 6, 2]
      , [0, 5, 3, 4]
      , [0, 5, 5, 4]
      , [0, 6, 3, 6]
      , [1, 0, 3, 3]
      , [1, 0, 4, 1]
      , [1, 1, 2, 5]
      , [1, 2, 2, 0]
      , [1, 3, 1, 2]
      , [1, 4, 0, 4]
      , [1, 5, 0, 6]
      , [1, 6, 5, 6]
      , [2, 0, 5, 3]
      , [2, 1, 4, 5]
      , [2, 2, 3, 2]
      , [2, 2, 4, 0]
      , [2, 3, 2, 4]
      , [2, 4, 2, 6]
      , [2, 5, 1, 1]
      , [2, 6, 6, 1]
      , [3, 0, 6, 5]
      , [3, 1, 6, 0]
      , [3, 2, 5, 2]
      , [3, 3, 4, 4]
      , [3, 4, 3, 1]
      , [3, 6, 0, 3]
      , [4, 1, 4, 4]
      , [4, 2, 3, 1]
      , [4, 2, 4, 6]
      , [4, 3, 2, 3]
      , [4, 4, 1, 5]
      , [4, 5, 1, 0]
      , [5, 0, 6, 4]
      , [5, 1, 6, 6]
      , [5, 2, 5, 1]
      , [5, 3, 4, 3]
      , [5, 4, 3, 0]
      , [5, 4, 3, 5]
      , [5, 5, 2, 2]
      , [5, 6, 0, 2]
      , [6, 0, 1, 6]
      , [6, 1, 0, 1]
      , [6, 2, 6, 3]
      , [6, 3, 5, 5]
      , [6, 4, 5, 0]
      , [6, 5, 4, 2]
      , [6, 6, 1, 4]
      ] }
  , { key := [0, 2, 6, 2], suffs := [
        [0, 0, 5, 4]
      , [0, 1, 5, 6]
      , [0, 2, 3, 3]
      , [0, 2, 4, 1]
      , [0, 3, 2, 5]
      , [0, 4, 2, 0]
      , [0, 5, 1, 2]
      , [0, 6, 6, 2]
      , [1, 0, 0, 6]
      , [1, 1, 6, 1]
      , [1, 2, 5, 3]
      , [1, 3, 4, 5]
      , [1, 4, 3, 2]
      , [1, 4, 4, 0]
      , [1, 6, 0, 4]
      , [2, 0, 1, 1]
      , [2, 1, 0, 3]
      , [2, 2, 6, 5]
      , [2, 3, 6, 0]
      , [2, 4, 5, 2]
      , [2, 5, 2, 4]
      , [2, 5, 4, 4]
      , [2, 6, 2, 6]
      , [3, 0, 2, 3]
      , [3, 1, 1, 5]
      , [3, 2, 1, 0]
      , [3, 3, 0, 2]
      , [3, 4, 6, 4]
      , [3, 5, 6, 6]
      , [3, 6, 3, 1]
      , [4, 0, 1, 0]
      , [4, 1, 0, 2]
      , [4, 2, 6, 4]
      , [4, 3, 6, 6]
      , [4, 4, 5, 1]
      , [4, 5, 4, 3]
      , [4, 6, 1, 5]
      , [4, 6, 5, 1]
      , [5, 0, 2, 2]
      , [5, 1, 1, 4]
      , [5, 2, 1, 6]
      , [5, 3, 0, 1]
      , [5, 4, 6, 3]
      , [5, 5, 5, 5]
      , [5, 6, 3, 0]
      , [6, 0, 3, 4]
      , [6, 0, 4, 2]
      , [6, 1, 3, 6]
      , [6, 2, 2, 1]
      , [6, 3, 1, 3]
      , [6, 4, 0, 5]
      , [6, 5, 0, 0]
      , [6, 6, 5, 0]
      ] }
  , { key := [0, 2, 6, 3], suffs := [
        [0, 0, 1, 2]
      , [0, 1, 0, 4]
      , [0, 2, 0, 6]
      , [0, 3, 6, 1]
      , [0, 4, 5, 3]
      , [0, 5, 4, 5]
      , [0, 6, 2, 0]
      , [1, 0, 2, 4]
      , [1, 1, 2, 6]
      , [1, 2, 1, 1]
      , [1, 3, 0, 3]
      , [1, 4, 6, 5]
      , [1, 5, 6, 0]
      , [1, 6, 3, 2]
      , [2, 0, 4, 4]
      , [2, 0, 4, 6]
      , [2, 1, 3, 1]
      , [2, 2, 2, 3]
      , [2, 3, 1, 5]
      , [2, 4, 1, 0]
      , [2, 5, 0, 2]
      , [2, 6, 5, 2]
      , [3, 0, 6, 6]
      , [3, 1, 5, 1]
      , [3, 2, 3, 5]
      , [3, 2, 4, 3]
      , [3, 3, 3, 0]
      , [3, 4, 2, 2]
      , [3, 6, 6, 4]
      , [4, 0, 4, 3]
      , [4, 1, 3, 0]
      , [4, 2, 2, 2]
      , [4, 3, 1, 4]
      , [4, 4, 1, 6]
      , [4, 5, 0, 1]
      , [5, 0, 5, 5]
      , [5, 1, 5, 0]
      , [5, 2, 3, 4]
      , [5, 2, 4, 2]
      , [5, 3, 3, 6]
      , [5, 4, 2, 1]
      , [5, 5, 1, 3]
      , [5, 6, 6, 3]
      , [6, 0, 0, 0]
      , [6, 1, 6, 2]
      , [6, 2, 5, 4]
      , [6, 3, 5, 6]
      , [6, 4, 3, 3]
      , [6, 4, 4, 1]
      , [6, 5, 2, 5]
      , [6, 6, 0, 5]
      ] }
  , { key := [0, 2, 6, 4], suffs := [
        [0, 0, 4, 0]
      , [0, 0, 4, 5]
      , [0, 1, 3, 2]
      , [0, 2, 2, 4]
      , [0, 3, 2, 6]
      , [0, 4, 1, 1]
      , [0, 5, 0, 3]
      , [0, 6, 5, 3]
      , [1, 0, 6, 0]
      , [1, 1, 5, 2]
      , [1, 2, 4, 4]
      , [1, 2, 4, 6]
      , [1, 3, 3, 1]
      , [1, 4, 2, 3]
      , [1, 5, 1, 5]
      , [1, 6, 6, 5]
      , [2, 0, 0, 2]
      , [2, 1, 6, 4]
      , [2, 2, 6, 6]
      , [2, 3, 5, 1]
      , [2, 4, 3, 5]
      , [2, 4, 4, 3]
      , [2, 5, 3, 0]
      , [2, 6, 1, 0]
      , [3, 0, 1, 4]
      , [3, 1, 1, 6]
      , [3, 2, 0, 1]
      , [3, 3, 6, 3]
      , [3, 4, 5, 5]
      , [3, 5, 1, 4]
      , [3, 5, 5, 0]
      , [3, 6, 2, 2]
      , [4, 0, 0, 1]
      , [4, 1, 6, 3]
      , [4, 2, 5, 5]
      , [4, 3, 5, 0]
      , [4, 4, 3, 4]
      , [4, 4, 4, 2]
      , [4, 5, 3, 6]
      , [5, 0, 1, 3]
      , [5, 1, 0, 5]
      , [5, 2, 0, 0]
      , [5, 3, 6, 2]
      , [5, 4, 5, 4]
      , [5, 5, 5, 6]
      , [5, 6, 2, 1]
      , [5, 6, 4, 1]
      , [6, 0, 2, 5]
      , [6, 1, 2, 0]
      , [6, 2, 1, 2]
      , [6, 3, 0, 4]
      , [6, 4, 0, 6]
      , [6, 5, 6, 1]
      , [6, 6, 3, 3]
      ] }
  , { key := [0, 2, 6, 5], suffs := [
        [0, 0, 0, 3]
      , [0, 1, 6, 5]
      , [0, 2, 6, 0]
      , [0, 3, 5, 2]
      , [0, 4, 4, 4]
      , [0, 5, 3, 1]
      , [0, 6, 1, 1]
      , [1, 0, 1, 5]
      , [1, 1, 1, 0]
      , [1, 2, 0, 2]
      , [1, 3, 6, 4]
      , [1, 4, 5, 6]
      , [1, 5, 5, 1]
      , [1, 6, 2, 3]
      , [2, 0, 3, 0]
      , [2, 1, 2, 2]
      , [2, 2, 1, 4]
      , [2, 4, 0, 0]
      , [2, 5, 6, 3]
      , [2, 6, 3, 5]
      , [2, 6, 4, 3]
      , [3, 0, 5, 0]
      , [3, 1, 4, 2]
      , [3, 3, 2, 0]
      , [3, 4, 1, 2]
      , [3, 6, 5, 5]
      , [4, 0, 3, 6]
      , [4, 1, 2, 1]
      , [4, 2, 1, 3]
      , [4, 3, 0, 5]
      , [4, 4, 0, 0]
      , [4, 5, 6, 2]
      , [4, 6, 3, 4]
      , [5, 0, 5, 6]
      , [5, 1, 3, 3]
      , [5, 1, 4, 1]
      , [5, 2, 2, 5]
      , [5, 3, 2, 0]
      , [5, 4, 1, 2]
      , [5, 5, 0, 4]
      , [5, 6, 5, 4]
      , [6, 0, 6, 1]
      , [6, 1, 5, 3]
      , [6, 2, 4, 5]
      , [6, 3, 3, 2]
      , [6, 3, 4, 0]
      , [6, 4, 2, 4]
      , [6, 5, 2, 6]
      , [6, 6, 0, 6]
      ] }
  , { key := [0, 2, 6, 6], suffs := [
        [0, 0, 3, 0]
      , [0, 1, 2, 2]
      , [0, 2, 1, 4]
      , [0, 3, 1, 6]
      , [0, 4, 0, 1]
      , [0, 5, 6, 3]
      , [0, 6, 4, 3]
      , [1, 0, 5, 0]
      , [1, 1, 3, 4]
      , [1, 1, 4, 2]
      , [1, 2, 3, 6]
      , [1, 3, 2, 1]
      , [1, 4, 1, 3]
      , [1, 5, 0, 5]
      , [2, 0, 6, 2]
      , [2, 1, 5, 4]
      , [2, 2, 5, 6]
      , [2, 3, 3, 3]
      , [2, 3, 4, 1]
      , [2, 4, 2, 5]
      , [2, 5, 2, 0]
      , [2, 6, 0, 0]
      , [3, 0, 0, 4]
      , [3, 1, 0, 6]
      , [3, 2, 6, 1]
      , [3, 3, 5, 3]
      , [3, 4, 4, 5]
      , [3, 5, 4, 0]
      , [3, 6, 1, 2]
      , [4, 1, 5, 4]
      , [4, 3, 3, 2]
      , [4, 4, 2, 4]
      , [4, 5, 2, 6]
      , [5, 0, 0, 3]
      , [5, 1, 0, 5]
      , [5, 2, 6, 0]
      , [5, 3, 5, 2]
      , [5, 4, 4, 4]
      , [5, 5, 4, 6]
      , [5, 6, 1, 1]
      , [6, 0, 2, 5]
      , [6, 1, 1, 0]
      , [6, 2, 0, 2]
      , [6, 3, 6, 4]
      , [6, 4, 6, 6]
      , [6, 5, 5, 1]
      , [6, 6, 2, 3]
      ] }
  , { key := [1, 2, 3, 0], suffs := [
        [0, 0, 6, 3]
      , [0, 1, 5, 5]
      , [0, 2, 5, 0]
      , [0, 3, 3, 4]
      , [0, 3, 4, 2]
      , [0, 4, 3, 6]
      , [0, 5, 2, 1]
      , [0, 6, 0, 1]
      , [1, 0, 0, 5]
      , [1, 1, 0, 0]
      , [1, 2, 6, 2]
      , [1, 3, 5, 4]
      , [1, 4, 5, 6]
      , [1, 5, 4, 1]
      , [1, 6, 1, 3]
      , [2, 0, 2, 0]
      , [2, 1, 1, 2]
      , [2, 2, 0, 4]
      , [2, 3, 0, 6]
      , [2, 4, 6, 1]
      , [2, 5, 3, 3]
      , [2, 5, 5, 3]
      , [2, 6, 2, 5]
      , [3, 0, 3, 2]
      , [3, 0, 4, 0]
      , [3, 1, 2, 4]
      , [3, 2, 2, 6]
      , [3, 3, 1, 1]
      , [3, 4, 0, 3]
      , [3, 6, 4, 5]
      , [4, 0, 2, 6]
      , [4, 0, 5, 2]
      , [4, 1, 1, 1]
      , [4, 2, 0, 3]
      , [4, 3, 6, 5]
      , [4, 4, 6, 0]
      , [4, 5, 5, 2]
      , [4, 6, 2, 4]
      , [4, 6, 6, 0]
      , [5, 0, 3, 1]
      , [5, 0, 4, 6]
      , [5, 1, 2, 3]
      , [5, 2, 2, 5]
      , [5, 3, 1, 0]
      , [5, 4, 0, 2]
      , [5, 5, 6, 4]
      , [5, 6, 4, 4]
      , [6, 0, 5, 1]
      , [6, 1, 4, 3]
      , [6, 2, 3, 0]
      , [6, 3, 2, 2]
      , [6, 4, 1, 4]
      , [6, 5, 1, 6]
      , [6, 6, 6, 6]
      ] }
  , { key := [1, 2, 3, 1], suffs := [
        [0, 0, 2, 1]
      , [0, 1, 1, 3]
      , [0, 2, 0, 5]
      , [0, 3, 0, 0]
      , [0, 4, 6, 2]
      , [0, 5, 3, 4]
      , [0, 5, 5, 4]
      , [0, 6, 3, 6]
      , [1, 0, 3, 3]
      , [1, 0, 4, 1]
      , [1, 1, 2, 5]
      , [1, 2, 2, 0]
      , [1, 3, 1, 2]
      , [1, 4, 0, 4]
      , [1, 5, 0, 6]
      , [1, 6, 5, 6]
      , [2, 0, 5, 3]
      , [2, 1, 4, 5]
      , [2, 2, 3, 2]
      , [2, 2, 4, 0]
      , [2, 3, 2, 4]
      , [2, 4, 2, 6]
      , [2, 5, 1, 1]
      , [2, 6, 6, 1]
      , [3, 0, 6, 5]
      , [3, 1, 6, 0]
      , [3, 2, 5, 2]
      , [3, 3, 4, 4]
      , [3, 4, 3, 1]
      , [3, 6, 0, 3]
      , [4, 1, 4, 4]
      , [4, 2, 3, 1]
      , [4, 2, 4, 6]
      , [4, 3, 2, 3]
      , [4, 4, 1, 5]
      , [4, 5, 1, 0]
      , [5, 0, 6, 4]
      , [5, 1, 6, 6]
      , [5, 2, 5, 1]
      , [5, 3, 4, 3]
      , [5, 4, 3, 0]
      , [5, 4, 3, 5]
      , [5, 5, 2, 2]
      , [5, 6, 0, 2]
      , [6, 0, 1, 6]
      , [6, 1, 0, 1]
      , [6, 2, 6, 3]
      , [6, 3, 5, 5]
      , [6, 4, 5, 0]
      , [6, 5, 4, 2]
      , [6, 6, 1, 4]
      ] }
  , { key := [1, 2, 3, 2], suffs := [
        [0, 0, 5, 4]
      , [0, 1, 5, 6]
      , [0, 2, 3, 3]
      , [0, 2, 4, 1]
      , [0, 3, 2, 5]
      , [0, 4, 2, 0]
      , [0, 5, 1, 2]
      , [0, 6, 6, 2]
      , [1, 0, 0, 6]
      , [1, 1, 6, 1]
      , [1, 2, 5, 3]
      , [1, 3, 4, 5]
      , [1, 4, 3, 2]
      , [1, 4, 4, 0]
      , [1, 6, 0, 4]
      , [2, 0, 1, 1]
      , [2, 1, 0, 3]
      , [2, 2, 6, 5]
      , [2, 3, 6, 0]
      , [2, 4, 5, 2]
      , [2, 5, 2, 4]
      , [2, 5, 4, 4]
      , [2, 6, 2, 6]
      , [3, 0, 2, 3]
      , [3, 1, 1, 5]
      , [3, 2, 1, 0]
      , [3, 3, 0, 2]
      , [3, 4, 6, 4]
      , [3, 5, 6, 6]
      , [3, 6, 3, 1]
      , [4, 0, 1, 0]
      , [4, 1, 0, 2]
      , [4, 2, 6, 4]
      , [4, 3, 6, 6]
      , [4, 4, 5, 1]
      , [4, 5, 4, 3]
      , [4, 6, 1, 5]
      , [4, 6, 5, 1]
      , [5, 0, 2, 2]
      , [5, 1, 1, 4]
      , [5, 2, 1, 6]
      , [5, 3, 0, 1]
      , [5, 4, 6, 3]
      , [5, 5, 5, 5]
      , [5, 6, 3, 0]
      , [6, 0, 3, 4]
      , [6, 0, 4, 2]
      , [6, 1, 3, 6]
      , [6, 2, 2, 1]
      , [6, 3, 1, 3]
      , [6, 4, 0, 5]
      , [6, 5, 0, 0]
      , [6, 6, 5, 0]
      ] }
  , { key := [1, 2, 3, 3], suffs := [
        [0, 0, 1, 2]
      , [0, 1, 0, 4]
      , [0, 2, 0, 6]
      , [0, 3, 6, 1]
      , [0, 4, 5, 3]
      , [0, 5, 4, 5]
      , [0, 6, 2, 0]
      , [1, 0, 2, 4]
      , [1, 1, 2, 6]
      , [1, 2, 1, 1]
      , [1, 3, 0, 3]
      , [1, 4, 6, 5]
      , [1, 5, 6, 0]
      , [1, 6, 3, 2]
      , [2, 0, 4, 4]
      , [2, 0, 4, 6]
      , [2, 1, 3, 1]
      , [2, 2, 2, 3]
      , [2, 3, 1, 5]
      , [2, 4, 1, 0]
      , [2, 5, 0, 2]
      , [2, 6, 5, 2]
      , [3, 0, 6, 6]
      , [3, 1, 5, 1]
      , [3, 2, 3, 5]
      , [3, 2, 4, 3]
      , [3, 3, 3, 0]
      , [3, 4, 2, 2]
      , [3, 6, 6, 4]
      , [4, 0, 4, 3]
      , [4, 1, 3, 0]
      , [4, 2, 2, 2]
      , [4, 3, 1, 4]
      , [4, 4, 1, 6]
      , [4, 5, 0, 1]
      , [5, 0, 5, 5]
      , [5, 1, 5, 0]
      , [5, 2, 3, 4]
      , [5, 2, 4, 2]
      , [5, 3, 3, 6]
      , [5, 4, 2, 1]
      , [5, 5, 1, 3]
      , [5, 6, 6, 3]
      , [6, 0, 0, 0]
      , [6, 1, 6, 2]
      , [6, 2, 5, 4]
      , [6, 3, 5, 6]
      , [6, 4, 3, 3]
      , [6, 4, 4, 1]
      , [6, 5, 2, 5]
      , [6, 6, 0, 5]
      ] }
  , { key := [1, 2, 3, 4], suffs := [
        [0, 0, 4, 0]
      , [0, 0, 4, 5]
      , [0, 1, 3, 2]
      , [0, 2, 2, 4]
      , [0, 3, 2, 6]
      , [0, 4, 1, 1]
      , [0, 5, 0, 3]
      , [0, 6, 5, 3]
      , [1, 0, 6, 0]
      , [1, 1, 5, 2]
      , [1, 2, 4, 4]
      , [1, 2, 4, 6]
      , [1, 3, 3, 1]
      , [1, 4, 2, 3]
      , [1, 5, 1, 5]
      , [1, 6, 6, 5]
      , [2, 0, 0, 2]
      , [2, 1, 6, 4]
      , [2, 2, 6, 6]
      , [2, 3, 5, 1]
      , [2, 4, 3, 5]
      , [2, 4, 4, 3]
      , [2, 5, 3, 0]
      , [2, 6, 1, 0]
      , [3, 0, 1, 4]
      , [3, 1, 1, 6]
      , [3, 2, 0, 1]
      , [3, 3, 6, 3]
      , [3, 4, 5, 5]
      , [3, 5, 1, 4]
      , [3, 5, 5, 0]
      , [3, 6, 2, 2]
      , [4, 0, 0, 1]
      , [4, 1, 6, 3]
      , [4, 2, 5, 5]
      , [4, 3, 5, 0]
      , [4, 4, 3, 4]
      , [4, 4, 4, 2]
      , [4, 5, 3, 6]
      , [5, 0, 1, 3]
      , [5, 1, 0, 5]
      , [5, 2, 0, 0]
      , [5, 3, 6, 2]
      , [5, 4, 5, 4]
      , [5, 5, 5, 6]
      , [5, 6, 2, 1]
      , [5, 6, 4, 1]
      , [6, 0, 2, 5]
      , [6, 1, 2, 0]
      , [6, 2, 1, 2]
      , [6, 3, 0, 4]
      , [6, 4, 0, 6]
      , [6, 5, 6, 1]
      , [6, 6, 3, 3]
      ] }
  , { key := [1, 2, 3, 5], suffs := [
        [0, 0, 0, 3]
      , [0, 1, 6, 5]
      , [0, 2, 6, 0]
      , [0, 3, 5, 2]
      , [0, 4, 4, 4]
      , [0, 5, 3, 1]
      , [0, 6, 1, 1]
      , [1, 0, 1, 5]
      , [1, 1, 1, 0]
      , [1, 2, 0, 2]
      , [1, 3, 6, 4]
      , [1, 4, 5, 6]
      , [1, 5, 5, 1]
      , [1, 6, 2, 3]
      , [2, 0, 3, 0]
      , [2, 1, 2, 2]
      , [2, 2, 1, 4]
      , [2, 4, 0, 0]
      , [2, 5, 6, 3]
      ] }
  ]

theorem sub1000_check : qdCheckBuckets 8 4 sub1000Buckets = true := by decide

theorem sub1000_length : (qdFlatten sub1000Buckets).length = 1000 := by decide

theorem sub1000_packing :
    ∃ S : List (Z7Point 8), p5Z7Packing 8 S ∧ S.length = 1000 := by
  obtain ⟨S, hP, hL⟩ := qdCheckBuckets_sound 8 4 sub1000Buckets sub1000_check
  exact ⟨S, hP, by rw [hL, sub1000_length]⟩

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
#print axioms Pod5.sub1000_check
#print axioms Pod5.sub1000_length
#print axioms Pod5.sub1000_packing

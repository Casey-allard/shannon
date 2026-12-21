import Init
import Init.Omega

/-!
qd-p5-w01.lean -- generic spatial-bucket checker for Z7^d packings, Lean 4.32.2, Init only.

Representation.  A point of Z7^d is `Point d := Fin d → Fin 7`; its first k
coordinates form the bucket key `keyOf hk x : Point k` for `hk : k ≤ d`.

Conflict.  `Conflict d x y` says every coordinate has cyclic distance < 2 in
Z7 (i.e. coordinates differ by 0, +1 or -1 mod 7).  `conflictB` is its
Bool-valued structural-recursion mirror.

Checker.  `group hk S` inserts every point of S into the bucket of its first k
coordinates (computed from the coordinates themselves by `bucketAdd`).
`bucketsOK` checks all ordered bucket pairs: whenever two bucket keys are
coordinatewise within cyclic distance < 2 (`keyNear`), every cross pair of
points in those buckets must be non-conflicting up to equality
(`nonconflictB`).  `checker hk S` additionally requires `nodupB S`.

Main theorem.  `checker_sound` : `checker hk S = true → Packing d S`, where
`Packing d S` is `S.Nodup` plus absence of conflicting distinct pairs.
`checker_complete` and `checker_iff_packing` show the checker is exact.

All results are proved by structural recursion and kernel reduction; no
well-founded recursion is used.  The small examples at the bottom are closed
`by decide` checks on concrete Point 2 values.  The last lines print the
kernel axiom dependencies of every exported theorem.
-/

namespace QDP5

abbrev Point (d : Nat) := Fin d → Fin 7

def cyc7 (a b : Fin 7) : Nat :=
  let d := if a.val ≤ b.val then b.val - a.val else a.val - b.val
  min d (7 - d)

theorem cyc7_comm (a b : Fin 7) : cyc7 a b = cyc7 b a := by
  unfold cyc7
  by_cases h : a.val ≤ b.val <;> by_cases h' : b.val ≤ a.val
  · have heq : a.val = b.val := Nat.le_antisymm h h'
    simp [heq]
  · simp [h, h']
  · simp [h, h']
  · exfalso; omega

theorem cyc7_self (a : Fin 7) : cyc7 a a = 0 := by
  unfold cyc7; simp

theorem cyc7_self_lt_two (a : Fin 7) : cyc7 a a < 2 := by
  rw [cyc7_self]; decide

theorem cyc7_lt_two_of_eq {a b : Fin 7} (h : a = b) : cyc7 a b < 2 := by
  subst h; exact cyc7_self_lt_two a

def allB : (d : Nat) → (Fin d → Bool) → Bool
  | 0, _ => true
  | d + 1, f => f ⟨0, Nat.succ_pos d⟩ && allB d (fun i => f i.succ)

theorem allB_eq_true_iff (d : Nat) (f : Fin d → Bool) :
    allB d f = true ↔ ∀ i : Fin d, f i = true := by
  induction d with
  | zero =>
      simp [allB]
  | succ d ih =>
      simp only [allB, Bool.and_eq_true, ih, Fin.forall_fin_succ]
      constructor
      · intro h
        exact ⟨h.1, fun i => h.2 i⟩
      · intro h
        exact ⟨h.1, fun i => h.2 i⟩

def pointEqB (d : Nat) (x y : Point d) : Bool :=
  allB d (fun i => decide (x i = y i))

theorem pointEqB_eq_true_iff (d : Nat) (x y : Point d) :
    pointEqB d x y = true ↔ x = y := by
  unfold pointEqB
  rw [allB_eq_true_iff]
  constructor
  · intro h
    funext i
    exact of_decide_eq_true (h i)
  · intro h i
    rw [h]
    exact decide_eq_true rfl

def Conflict (d : Nat) (x y : Point d) : Prop :=
  ∀ i : Fin d, cyc7 (x i) (y i) < 2

theorem conflict_comm (d : Nat) (x y : Point d) :
    Conflict d x y ↔ Conflict d y x := by
  constructor
  · intro h i
    rw [cyc7_comm (y i) (x i)]
    exact h i
  · intro h i
    rw [cyc7_comm (x i) (y i)]
    exact h i

def conflictB (d : Nat) (x y : Point d) : Bool :=
  allB d (fun i => decide (cyc7 (x i) (y i) < 2))

theorem conflictB_eq_true_iff (d : Nat) (x y : Point d) :
    conflictB d x y = true ↔ Conflict d x y := by
  unfold conflictB Conflict
  rw [allB_eq_true_iff]
  constructor
  · intro h i
    exact of_decide_eq_true (h i)
  · intro h i
    exact decide_eq_true (h i)

theorem conflictB_comm (d : Nat) (x y : Point d) :
    conflictB d x y = conflictB d y x := by
  rw [Bool.eq_iff_iff, conflictB_eq_true_iff, conflictB_eq_true_iff, conflict_comm]

def memB {d : Nat} (x : Point d) : List (Point d) → Bool
  | [] => false
  | y :: ys => pointEqB d x y || memB x ys

theorem memB_eq_true_iff {d : Nat} (x : Point d) (S : List (Point d)) :
    memB x S = true ↔ x ∈ S := by
  induction S with
  | nil => simp [memB]
  | cons y ys ih =>
      simp only [memB, List.mem_cons, Bool.or_eq_true, pointEqB_eq_true_iff, ih]

def nodupB {d : Nat} : List (Point d) → Bool
  | [] => true
  | x :: xs => !memB x xs && nodupB xs

theorem nodupB_eq_true_iff {d : Nat} (S : List (Point d)) :
    nodupB S = true ↔ S.Nodup := by
  induction S with
  | nil => simp [nodupB]
  | cons x xs ih =>
      unfold nodupB
      rw [Bool.and_eq_true, ih, List.nodup_cons]
      constructor
      · intro h
        refine ⟨?_, h.2⟩
        intro hmem
        have hb : memB x xs = true := (memB_eq_true_iff x xs).mpr hmem
        rw [hb] at h
        simp at h
      · intro h
        refine ⟨?_, h.2⟩
        have hnot : memB x xs ≠ true := by
          intro hb
          exact h.1 ((memB_eq_true_iff x xs).mp hb)
        cases hb : memB x xs with
        | false => simp
        | true => exact absurd hb hnot

def Packing (d : Nat) (S : List (Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Conflict d x y

def keyOf {d k : Nat} (hk : k ≤ d) (x : Point d) : Point k :=
  fun i => x (Fin.castLE hk i)

def keyNear {k : Nat} (a b : Point k) : Bool :=
  allB k (fun i => decide (cyc7 (a i) (b i) < 2))

theorem keyNear_eq_true_iff {k : Nat} (a b : Point k) :
    keyNear a b = true ↔ ∀ i : Fin k, cyc7 (a i) (b i) < 2 := by
  unfold keyNear
  rw [allB_eq_true_iff]
  constructor
  · intro h i
    exact of_decide_eq_true (h i)
  · intro h i
    exact decide_eq_true (h i)

theorem keyNear_self {k : Nat} (a : Point k) : keyNear a a = true := by
  rw [keyNear_eq_true_iff]
  intro i
  exact cyc7_self_lt_two (a i)

theorem keyNear_comm {k : Nat} (a b : Point k) : keyNear a b = keyNear b a := by
  rw [Bool.eq_iff_iff, keyNear_eq_true_iff, keyNear_eq_true_iff]
  constructor
  · intro h i
    rw [cyc7_comm (b i) (a i)]
    exact h i
  · intro h i
    rw [cyc7_comm (a i) (b i)]
    exact h i

theorem keyNear_of_conflict {d k : Nat} (hk : k ≤ d) {x y : Point d}
    (h : Conflict d x y) :
    keyNear (keyOf hk x) (keyOf hk y) = true := by
  rw [keyNear_eq_true_iff]
  intro i
  exact h (Fin.castLE hk i)

def checkList {d k : Nat} (hk : k ≤ d) (x : Point d) : List (Point d) → Bool
  | [] => true
  | y :: ys =>
      (!keyNear (keyOf hk x) (keyOf hk y) || !conflictB d x y) && checkList hk x ys

def checkAll {d k : Nat} (hk : k ≤ d) : List (Point d) → Bool
  | [] => true
  | x :: xs => checkList hk x xs && checkAll hk xs

def directChecker {d k : Nat} (hk : k ≤ d) (S : List (Point d)) : Bool :=
  nodupB S && checkAll hk S

theorem checkList_sound {d k : Nat} (hk : k ≤ d) (x : Point d) (ys : List (Point d))
    (h : checkList hk x ys = true) :
    ∀ y ∈ ys, ¬ Conflict d x y := by
  induction ys with
  | nil => intro y hy; cases hy
  | cons y ys ih =>
      simp only [checkList, Bool.and_eq_true] at h
      rcases h with ⟨hhead, htail⟩
      intro z hz
      simp only [List.mem_cons] at hz
      rcases hz with rfl | hz
      · intro hc
        have hnear : keyNear (keyOf hk x) (keyOf hk z) = true := keyNear_of_conflict hk hc
        have hconf : conflictB d x z = true := (conflictB_eq_true_iff d x z).mpr hc
        simp only [hnear, hconf, Bool.not_true, Bool.or_self] at hhead
        cases hhead
      · exact ih htail z hz

theorem checkAll_sound {d k : Nat} (hk : k ≤ d) (S : List (Point d))
    (h : checkAll hk S = true) :
    ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ Conflict d x y := by
  induction S with
  | nil => intro x hx; cases hx
  | cons a as ih =>
      simp only [checkAll, Bool.and_eq_true] at h
      rcases h with ⟨hhead, htail⟩
      have ha : ∀ y ∈ as, ¬ Conflict d a y := checkList_sound hk a as hhead
      have has : ∀ x ∈ as, ∀ y ∈ as, x ≠ y → ¬ Conflict d x y := ih htail
      intro x hx y hy hxy
      simp only [List.mem_cons] at hx hy
      rcases hx with hxa | hx <;> rcases hy with hya | hy
      · exact absurd (hxa.trans hya.symm) hxy
      · rw [hxa]; exact ha y hy
      · rw [hya]
        intro hc
        exact ha x hx ((conflict_comm d a x).mpr hc)
      · exact has x hx y hy hxy

theorem directChecker_sound {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (h : directChecker hk S = true) : Packing d S := by
  unfold directChecker at h
  rw [Bool.and_eq_true] at h
  rcases h with ⟨hnodup, hcheck⟩
  exact ⟨(nodupB_eq_true_iff S).mp hnodup, checkAll_sound hk S hcheck⟩


def nonconflictB (d : Nat) (x y : Point d) : Bool :=
  !conflictB d x y || pointEqB d x y

theorem nonconflictB_true_of_ne {d : Nat} {x y : Point d} (hne : x ≠ y)
    (h : nonconflictB d x y = true) : ¬ Conflict d x y := by
  unfold nonconflictB at h
  rw [Bool.or_eq_true] at h
  rcases h with h | h
  · intro hc
    have hb : conflictB d x y = true := (conflictB_eq_true_iff d x y).mpr hc
    rw [hb] at h
    simp at h
  · intro _
    have heq : x = y := (pointEqB_eq_true_iff d x y).mp h
    exact absurd heq hne

def bucketAdd {d k : Nat} (hk : k ≤ d) (x : Point d) :
    List (Point k × List (Point d)) → List (Point k × List (Point d))
  | [] => [(keyOf hk x, [x])]
  | (a, xs) :: rest =>
      match pointEqB k a (keyOf hk x) with
      | true => (a, x :: xs) :: rest
      | false => (a, xs) :: bucketAdd hk x rest

theorem mem_bucketAdd_self {d k : Nat} (hk : k ≤ d) (x : Point d) :
    ∀ bs : List (Point k × List (Point d)),
      ∃ ys, (keyOf hk x, ys) ∈ bucketAdd hk x bs ∧ x ∈ ys := by
  intro bs
  induction bs with
  | nil => exact ⟨[x], by simp [bucketAdd], by simp⟩
  | cons b bs ih =>
      rcases b with ⟨a, ws⟩
      unfold bucketAdd
      cases hpq : pointEqB k a (keyOf hk x) with
      | true =>
          have hkeq : a = keyOf hk x := (pointEqB_eq_true_iff k a (keyOf hk x)).mp hpq
          refine ⟨x :: ws, ?_, by simp⟩
          rw [← hkeq]
          simp
      | false =>
          rcases ih with ⟨ys, hmem, hx⟩
          exact ⟨ys, List.mem_cons_of_mem (a, ws) hmem, hx⟩

theorem bucketAdd_preserves {d k : Nat} (hk : k ≤ d) (x : Point d) :
    ∀ (bs : List (Point k × List (Point d))) {a : Point k} {ys : List (Point d)},
      (a, ys) ∈ bs →
      ∃ zs, (a, zs) ∈ bucketAdd hk x bs ∧ ∀ y ∈ ys, y ∈ zs := by
  intro bs
  induction bs with
  | nil => intro a ys h; cases h
  | cons b bs ih =>
      intro a ys h
      rcases b with ⟨bkey, ws⟩
      unfold bucketAdd
      cases hpq : pointEqB k bkey (keyOf hk x) with
      | true =>
          dsimp only
          simp only [List.mem_cons] at h
          rcases h with hhead | htail
          · obtain ⟨ha, hys⟩ := Prod.mk.inj hhead
            refine ⟨x :: ws, ?_, ?_⟩
            · rw [← ha]; simp
            · intro y hy
              rw [hys] at hy
              exact List.mem_cons_of_mem x hy
          · exact ⟨ys, List.mem_cons_of_mem (bkey, x :: ws) htail, fun y hy => hy⟩
      | false =>
          dsimp only
          simp only [List.mem_cons] at h
          rcases h with hhead | htail
          · obtain ⟨ha, hys⟩ := Prod.mk.inj hhead
            refine ⟨ws, ?_, ?_⟩
            · rw [← ha]; simp
            · intro y hy
              rw [hys] at hy
              exact hy
          · rcases ih htail with ⟨zs, hzs, hsub⟩
            exact ⟨zs, List.mem_cons_of_mem (bkey, ws) hzs, hsub⟩

theorem bucketAdd_members {d k : Nat} (hk : k ≤ d) (x : Point d) :
    ∀ (bs : List (Point k × List (Point d))) {a : Point k} {ys : List (Point d)},
      (a, ys) ∈ bucketAdd hk x bs →
      ∀ y ∈ ys, (y = x ∧ a = keyOf hk x) ∨ ∃ ws, (a, ws) ∈ bs ∧ y ∈ ws := by
  intro bs
  induction bs with
  | nil =>
      intro a ys h
      unfold bucketAdd at h
      simp at h
      obtain ⟨ha, hys⟩ := h
      intro y hy
      rw [hys] at hy
      simp at hy
      exact Or.inl ⟨hy, ha⟩
  | cons b bs ih =>
      intro a ys h
      rcases b with ⟨bkey, ws⟩
      unfold bucketAdd at h
      cases hpq : pointEqB k bkey (keyOf hk x) with
      | true =>
          have hkeq : bkey = keyOf hk x := (pointEqB_eq_true_iff k bkey (keyOf hk x)).mp hpq
          rw [hpq] at h
          dsimp only at h
          simp only [List.mem_cons] at h
          rcases h with hhead | htail
          · obtain ⟨ha, hys⟩ := Prod.mk.inj hhead
            intro y hy
            rw [hys] at hy
            simp only [List.mem_cons] at hy
            rcases hy with hyx | hyw
            · exact Or.inl ⟨hyx, ha.trans hkeq⟩
            · exact Or.inr ⟨ws, by rw [← ha]; simp, hyw⟩
          · intro y hy
            exact Or.inr ⟨ys, List.mem_cons_of_mem (bkey, ws) htail, hy⟩
      | false =>
          rw [hpq] at h
          dsimp only at h
          simp only [List.mem_cons] at h
          rcases h with hhead | htail
          · obtain ⟨ha, hys⟩ := Prod.mk.inj hhead
            intro y hy
            rw [hys] at hy
            exact Or.inr ⟨ws, by rw [← ha]; simp, hy⟩
          · intro y hy
            rcases ih htail y hy with hleft | ⟨ws', hmem, hyw⟩
            · exact Or.inl hleft
            · exact Or.inr ⟨ws', List.mem_cons_of_mem (bkey, ws) hmem, hyw⟩

def group {d k : Nat} (hk : k ≤ d) : List (Point d) → List (Point k × List (Point d))
  | [] => []
  | x :: xs => bucketAdd hk x (group hk xs)

theorem group_members {d k : Nat} (hk : k ≤ d) :
    ∀ (S : List (Point d)) {a : Point k} {ys : List (Point d)},
      (a, ys) ∈ group hk S → ∀ y ∈ ys, y ∈ S ∧ keyOf hk y = a := by
  intro S
  induction S with
  | nil =>
      intro a ys h
      simp [group] at h
  | cons x xs ih =>
      intro a ys h
      unfold group at h
      have hb := bucketAdd_members hk x (group hk xs) h
      intro y hy
      rcases hb y hy with ⟨rfl, hka⟩ | ⟨ws, hws, hyw⟩
      · exact ⟨by simp, hka.symm⟩
      · rcases ih hws y hyw with ⟨hyxs, hky⟩
        exact ⟨List.mem_cons_of_mem x hyxs, hky⟩

theorem mem_group_of_mem {d k : Nat} (hk : k ≤ d) :
    ∀ {S : List (Point d)} {y : Point d}, y ∈ S →
      ∃ ys, (keyOf hk y, ys) ∈ group hk S ∧ y ∈ ys := by
  intro S
  induction S with
  | nil => intro y hy; cases hy
  | cons x xs ih =>
      intro y hy
      simp only [List.mem_cons] at hy
      rcases hy with hxy | hyxs
      · rw [hxy]
        exact mem_bucketAdd_self hk x (group hk xs)
      · rcases ih hyxs with ⟨ys, hmem, hy⟩
        rcases bucketAdd_preserves hk x (group hk xs) hmem with ⟨zs, hzs, hsub⟩
        exact ⟨zs, hzs, hsub y hy⟩

def bucketOK {d k : Nat} (b1 b2 : Point k × List (Point d)) : Bool :=
  !keyNear b1.1 b2.1 || b1.2.all (fun x => b2.2.all (fun y => nonconflictB d x y))

def bucketsOK {d k : Nat} (bs : List (Point k × List (Point d))) : Bool :=
  bs.all (fun b1 => bs.all (fun b2 => bucketOK b1 b2))

def checker {d k : Nat} (hk : k ≤ d) (S : List (Point d)) : Bool :=
  nodupB S && bucketsOK (group hk S)

theorem bucketsOK_pair {d k : Nat} {bs : List (Point k × List (Point d))}
    (h : bucketsOK bs = true) {b1 b2 : Point k × List (Point d)}
    (h1 : b1 ∈ bs) (h2 : b2 ∈ bs) : bucketOK b1 b2 = true := by
  unfold bucketsOK at h
  rw [List.all_eq_true] at h
  have h' := h b1 h1
  rw [List.all_eq_true] at h'
  exact h' b2 h2

theorem bucketOK_true {d k : Nat} {b1 b2 : Point k × List (Point d)}
    (h : bucketOK b1 b2 = true) (hnear : keyNear b1.1 b2.1 = true) :
    ∀ x ∈ b1.2, ∀ y ∈ b2.2, nonconflictB d x y = true := by
  unfold bucketOK at h
  cases hkn : keyNear b1.1 b2.1 with
  | false =>
      rw [hkn] at hnear
      cases hnear
  | true =>
      simp only [hkn, Bool.not_true, Bool.false_or, List.all_eq_true] at h
      intro x hx y hy
      exact h x hx y hy

theorem checker_pair_coverage {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (h : checker hk S = true) {x y : Point d} (hx : x ∈ S) (hy : y ∈ S)
    (hxy : x ≠ y) (hc : Conflict d x y) : False := by
  unfold checker at h
  rw [Bool.and_eq_true] at h
  rcases h with ⟨_, hok⟩
  rcases mem_group_of_mem hk hx with ⟨xs, hxb, hxx⟩
  rcases mem_group_of_mem hk hy with ⟨ys, hyb, hyy⟩
  have hb := bucketsOK_pair hok hxb hyb
  have hnear : keyNear (keyOf hk x) (keyOf hk y) = true := keyNear_of_conflict hk hc
  have hnc := bucketOK_true hb hnear x hxx y hyy
  exact nonconflictB_true_of_ne hxy hnc hc

theorem checker_sound {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (h : checker hk S = true) : Packing d S := by
  unfold checker at h
  rw [Bool.and_eq_true] at h
  constructor
  · exact (nodupB_eq_true_iff S).mp h.1
  · intro x hx y hy hxy hc
    have hs : checker hk S = true := by
      unfold checker
      rw [Bool.and_eq_true]
      exact ⟨h.1, h.2⟩
    exact checker_pair_coverage hk hs hx hy hxy hc


theorem bucketOK_true_of_packing {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (hS : Packing d S) {b1 b2 : Point k × List (Point d)}
    (hb1 : b1 ∈ group hk S) (hb2 : b2 ∈ group hk S) :
    bucketOK b1 b2 = true := by
  unfold bucketOK
  cases hkn : keyNear b1.1 b2.1 with
  | false => simp
  | true =>
      simp only [Bool.not_true, Bool.false_or, List.all_eq_true]
      intro x hx y hy
      have hxS := (group_members hk S hb1 x hx).1
      have hyS := (group_members hk S hb2 y hy).1
      unfold nonconflictB
      rw [Bool.or_eq_true]
      by_cases hxy : x = y
      · exact Or.inr ((pointEqB_eq_true_iff d x y).mpr hxy)
      · refine Or.inl ?_
        have hnc : ¬ Conflict d x y := hS.2 x hxS y hyS hxy
        cases hb : conflictB d x y with
        | false => rfl
        | true => exact absurd ((conflictB_eq_true_iff d x y).mp hb) hnc

theorem bucketsOK_of_packing {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (hS : Packing d S) : bucketsOK (group hk S) = true := by
  unfold bucketsOK
  rw [List.all_eq_true]
  intro b1 hb1
  rw [List.all_eq_true]
  intro b2 hb2
  exact bucketOK_true_of_packing hk hS hb1 hb2

theorem checker_complete {d k : Nat} (hk : k ≤ d) {S : List (Point d)}
    (hS : Packing d S) : checker hk S = true := by
  unfold checker
  rw [Bool.and_eq_true]
  exact ⟨(nodupB_eq_true_iff S).mpr hS.1, bucketsOK_of_packing hk hS⟩

theorem checker_iff_packing {d k : Nat} (hk : k ≤ d) (S : List (Point d)) :
    checker hk S = true ↔ Packing d S :=
  ⟨fun h => checker_sound hk h, fun h => checker_complete hk h⟩

def exPt2 (a b : Fin 7) : Point 2 :=
  fun i => if i.val = 0 then a else b

def exA : Point 2 := exPt2 0 0
def exB : Point 2 := exPt2 2 2
def exC : Point 2 := exPt2 0 2
def exD : Point 2 := exPt2 1 0

theorem example_good_direct :
    directChecker (by decide : 1 ≤ 2) [exA, exB] = true := by decide

theorem example_good_bucket :
    checker (by decide : 1 ≤ 2) [exA, exB] = true := by decide

theorem example_same_bucket_ok :
    checker (by decide : 1 ≤ 2) [exA, exC] = true := by decide

theorem example_bad_conflict :
    checker (by decide : 1 ≤ 2) [exA, exD] = false := by decide

theorem example_good_packing : Packing 2 [exA, exB] :=
  checker_sound (by decide : 1 ≤ 2) example_good_bucket

theorem example_k2_good :
    checker (by decide : 2 ≤ 2) [exA, exB] = true := by decide

theorem example_k2_bad :
    checker (by decide : 2 ≤ 2) [exA, exD] = false := by decide

theorem example_bad_not_packing : ¬ Packing 2 [exA, exD] := by
  intro hp
  have htrue : checker (by decide : 1 ≤ 2) [exA, exD] = true :=
    checker_complete (by decide : 1 ≤ 2) hp
  rw [example_bad_conflict] at htrue
  cases htrue

end QDP5


-- Axiom audit for every exported theorem

/-!
Round-2 qd-p5-w01 module (Lean 4.32.2, Init/Init.Omega only).

It contains (i) the complete Round-1 generic spatial-bucket checker
`checker`/`checker_sound`/`checker_complete`/`checker_iff_packing`, (ii)
closed d=10 prefix-bucket instantiation corollaries for every k <= 10, and
(iii) a scoped 9-point subset extracted from the d=10 M=134753 witness
`runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`
(sha256 661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94),
kernel-proved to be a packing.  The full M=134753 kernel certificate is not
claimed in this module; see README.md.
-/


namespace QDP5

/-! ### d=10 prefix-bucket checker instantiations -/

theorem checker_sound_d10 (k : Nat) (hk : k ≤ 10) {S : List (Point 10)}
    (h : checker hk S = true) : Packing 10 S := checker_sound hk h

theorem checker_complete_d10 (k : Nat) (hk : k ≤ 10) {S : List (Point 10)}
    (hS : Packing 10 S) : checker hk S = true := checker_complete hk hS

theorem checker_iff_packing_d10 (k : Nat) (hk : k ≤ 10) (S : List (Point 10)) :
    checker hk S = true ↔ Packing 10 S := checker_iff_packing hk S

theorem directChecker_sound_d10 (k : Nat) (hk : k ≤ 10) {S : List (Point 10)}
    (h : directChecker hk S = true) : Packing 10 S := directChecker_sound hk h

/-! ### Scoped 9-point subset of the M=134753 witness -/

def mk10 (a b c d e f g h i j : Fin 7) : Point 10 :=
  fun t => match t.val with
  | 0 => a | 1 => b | 2 => c | 3 => d | 4 => e
  | 5 => f | 6 => g | 7 => h | 8 => i | _ => j

def witnessScoped : List (Point 10) :=
  [
    mk10 0 0 0 0 4 0 3 5 6 5,
    mk10 0 0 0 0 4 1 3 4 4 6,
    mk10 0 0 0 0 4 3 4 0 3 5,
    mk10 0 0 0 0 4 4 4 6 1 6,
    mk10 0 0 0 0 4 5 3 1 3 4,
    mk10 0 0 0 0 4 6 0 6 4 5,
    mk10 0 0 0 0 4 6 4 3 4 0,
    mk10 0 0 0 0 4 6 4 5 3 2,
    mk10 0 0 0 6 3 0 0 0 6 3
  ]

theorem witnessScoped_length : witnessScoped.length = 9 := rfl

theorem witnessScoped_check :
    checker (by decide : 2 ≤ 10) witnessScoped = true := by decide

theorem witnessScoped_packing : Packing 10 witnessScoped :=
  checker_sound (by decide : 2 ≤ 10) witnessScoped_check

theorem witnessScoped_check_iff :
    checker (by decide : 2 ≤ 10) witnessScoped = true ↔ Packing 10 witnessScoped :=
  checker_iff_packing _ witnessScoped

end QDP5

-- Axiom audit for every exported theorem
#print axioms QDP5.cyc7_comm
#print axioms QDP5.cyc7_self
#print axioms QDP5.cyc7_self_lt_two
#print axioms QDP5.cyc7_lt_two_of_eq
#print axioms QDP5.allB_eq_true_iff
#print axioms QDP5.pointEqB_eq_true_iff
#print axioms QDP5.conflict_comm
#print axioms QDP5.conflictB_eq_true_iff
#print axioms QDP5.conflictB_comm
#print axioms QDP5.memB_eq_true_iff
#print axioms QDP5.nodupB_eq_true_iff
#print axioms QDP5.keyNear_eq_true_iff
#print axioms QDP5.keyNear_self
#print axioms QDP5.keyNear_comm
#print axioms QDP5.keyNear_of_conflict
#print axioms QDP5.checkList_sound
#print axioms QDP5.checkAll_sound
#print axioms QDP5.directChecker_sound
#print axioms QDP5.nonconflictB_true_of_ne
#print axioms QDP5.mem_bucketAdd_self
#print axioms QDP5.bucketAdd_preserves
#print axioms QDP5.bucketAdd_members
#print axioms QDP5.group_members
#print axioms QDP5.mem_group_of_mem
#print axioms QDP5.bucketsOK_pair
#print axioms QDP5.bucketOK_true
#print axioms QDP5.checker_pair_coverage
#print axioms QDP5.checker_sound
#print axioms QDP5.bucketOK_true_of_packing
#print axioms QDP5.bucketsOK_of_packing
#print axioms QDP5.checker_complete
#print axioms QDP5.checker_iff_packing
#print axioms QDP5.example_good_direct
#print axioms QDP5.example_good_bucket
#print axioms QDP5.example_same_bucket_ok
#print axioms QDP5.example_bad_conflict
#print axioms QDP5.example_good_packing
#print axioms QDP5.example_k2_good
#print axioms QDP5.example_k2_bad
#print axioms QDP5.example_bad_not_packing
#print axioms QDP5.checker_sound_d10
#print axioms QDP5.checker_complete_d10
#print axioms QDP5.checker_iff_packing_d10
#print axioms QDP5.directChecker_sound_d10
#print axioms QDP5.witnessScoped_length
#print axioms QDP5.witnessScoped_check
#print axioms QDP5.witnessScoped_packing
#print axioms QDP5.witnessScoped_check_iff

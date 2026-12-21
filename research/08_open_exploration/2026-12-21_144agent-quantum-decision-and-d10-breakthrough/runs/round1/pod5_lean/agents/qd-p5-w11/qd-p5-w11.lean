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

def p5CloseB (a b : Fin 7) : Bool :=
  decide (p5Cyc 7 a.val b.val < 2)

def p5ConflictB (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all (fun i => p5CloseB (x i) (y i))

theorem p5Cyc7_self (a : Fin 7) : p5Cyc 7 a.val a.val < 2 := by
  revert a
  decide

theorem p5Cyc7_symm (a b : Fin 7) : p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val := by
  revert a b
  decide

theorem p5CloseB_self (a : Fin 7) : p5CloseB a a = true := by
  unfold p5CloseB
  rw [decide_eq_true_eq]
  exact p5Cyc7_self a

theorem p5CloseB_symm (a b : Fin 7) : p5CloseB a b = p5CloseB b a := by
  revert a b
  decide

theorem p5ConflictB_iff (d : Nat) (x y : Z7Point d) :
    p5ConflictB d x y = true ↔ p5Z7Conflict d x y := by
  unfold p5ConflictB p5Z7Conflict
  rw [List.all_eq_true]
  constructor
  · intro h i
    have h1 := h i (List.mem_finRange i)
    unfold p5CloseB at h1
    exact of_decide_eq_true h1
  · intro h i _
    unfold p5CloseB
    exact decide_eq_true (h i)

theorem p5Z7Conflict_symm (d : Nat) (x y : Z7Point d) :
    p5Z7Conflict d x y ↔ p5Z7Conflict d y x := by
  constructor
  · intro h i
    rw [p5Cyc7_symm]
    exact h i
  · intro h i
    rw [p5Cyc7_symm]
    exact h i

theorem p5ConflictB_symm (d : Nat) (x y : Z7Point d) :
    p5ConflictB d x y = p5ConflictB d y x := by
  have hiff : p5ConflictB d x y = true ↔ p5ConflictB d y x = true := by
    rw [p5ConflictB_iff, p5ConflictB_iff]
    exact p5Z7Conflict_symm d x y
  cases hx : p5ConflictB d x y <;> cases hy : p5ConflictB d y x <;> simp_all

theorem p5ConflictB_self (d : Nat) (x : Z7Point d) :
    p5ConflictB d x x = true := by
  rw [p5ConflictB_iff]
  intro i
  exact p5Cyc7_self (x i)

def p5PrefixKey (d k : Nat) (x : Z7Point d) : Fin k → Fin 7 :=
  fun i => if h : i.val < d then x ⟨i.val, h⟩ else ⟨0, by decide⟩

theorem p5Prefix_close_of_conflict (d k : Nat) (x y : Z7Point d)
    (h : p5Z7Conflict d x y) :
    p5ConflictB k (p5PrefixKey d k x) (p5PrefixKey d k y) = true := by
  rw [p5ConflictB_iff]
  intro i
  unfold p5PrefixKey
  by_cases hlt : i.val < d
  · simp only [dif_pos hlt]
    exact h ⟨i.val, hlt⟩
  · simp only [dif_neg hlt]
    exact p5Cyc7_self ⟨0, by decide⟩

theorem p5Separated_nonconflict (d k : Nat) (x y : Z7Point d)
    (h : p5ConflictB k (p5PrefixKey d k x) (p5PrefixKey d k y) = false) :
    ¬ p5Z7Conflict d x y := by
  intro hc
  have ht := p5Prefix_close_of_conflict d k x y hc
  rw [h] at ht
  exact Bool.noConfusion ht

def p5KeyEq {k : Nat} (a b : Fin k → Fin 7) : Bool :=
  (List.finRange k).all (fun i => decide (a i = b i))

theorem p5KeyEq_iff {k : Nat} (a b : Fin k → Fin 7) :
    p5KeyEq a b = true ↔ a = b := by
  unfold p5KeyEq
  rw [List.all_eq_true]
  constructor
  · intro h
    funext i
    exact of_decide_eq_true (h i (List.mem_finRange i))
  · intro h i _
    subst h
    exact decide_eq_true rfl

theorem p5KeyEq_symm {k : Nat} (a b : Fin k → Fin 7) :
    p5KeyEq a b = p5KeyEq b a := by
  have hiff : p5KeyEq a b = true ↔ p5KeyEq b a = true := by
    rw [p5KeyEq_iff, p5KeyEq_iff, eq_comm]
  cases ha : p5KeyEq a b <;> cases hb : p5KeyEq b a <;> simp_all

theorem p5And_left {a b : Bool} (h : (a && b) = true) : a = true := by
  cases a <;> cases b <;> simp_all

theorem p5And_right {a b : Bool} (h : (a && b) = true) : b = true := by
  cases a <;> cases b <;> simp_all

theorem p5Not_true {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

structure Bucket (d k : Nat) where
  key : Fin k → Fin 7
  pts : List (Z7Point d)

def p5OkWith (d : Nat) (x : Z7Point d) (ys : List (Z7Point d)) : Bool :=
  ys.all (fun y => ! p5ConflictB d x y)

def p5PairwiseOk (d : Nat) : List (Z7Point d) → Bool
  | [] => true
  | x :: xs => p5OkWith d x xs && p5PairwiseOk d xs

theorem p5OkWith_spec {d : Nat} {x y : Z7Point d} {ys : List (Z7Point d)}
    (h : p5OkWith d x ys = true) (hy : y ∈ ys) :
    p5ConflictB d x y = false := by
  have h1 := (List.all_eq_true.mp h) y hy
  exact p5Not_true h1

theorem p5PairwiseOk_sound (d : Nat) : ∀ (xs : List (Z7Point d)),
    p5PairwiseOk d xs = true →
    xs.Nodup ∧ ∀ x ∈ xs, ∀ y ∈ xs, x ≠ y → ¬ p5Z7Conflict d x y := by
  intro xs
  induction xs with
  | nil =>
      intro _
      exact ⟨List.nodup_nil, by intro x hx; cases hx⟩
  | cons x xs ih =>
      intro h
      change (p5OkWith d x xs && p5PairwiseOk d xs) = true at h
      have h1 : p5OkWith d x xs = true := p5And_left h
      have h2 : p5PairwiseOk d xs = true := p5And_right h
      obtain ⟨hnd_xs, hconf_xs⟩ := ih h2
      have hxnotmem : x ∉ xs := by
        intro hmem
        have hs := p5OkWith_spec h1 hmem
        rw [p5ConflictB_self d x] at hs
        exact Bool.noConfusion hs
      refine ⟨List.nodup_cons.mpr ⟨hxnotmem, hnd_xs⟩, ?_⟩
      intro a ha b hb hne
      rcases List.mem_cons.mp ha with ha0 | ha'
      · subst a
        rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          exact absurd rfl hne
        · intro hconf
          have hs := p5OkWith_spec h1 hb'
          have ht : p5ConflictB d x b = true := (p5ConflictB_iff d x b).mpr hconf
          rw [hs] at ht
          exact Bool.noConfusion ht
      · rcases List.mem_cons.mp hb with hb0 | hb'
        · subst b
          intro hconf
          have hs := p5OkWith_spec h1 ha'
          have hsym := (p5Z7Conflict_symm d a x).mp hconf
          have ht : p5ConflictB d x a = true := (p5ConflictB_iff d x a).mpr hsym
          rw [hs] at ht
          exact Bool.noConfusion ht
        · exact hconf_xs a ha' b hb' hne

def p5BucketKeyOk (d k : Nat) (b : Bucket d k) : Bool :=
  b.pts.all (fun x => p5KeyEq (p5PrefixKey d k x) b.key)

theorem p5BucketKeyOk_spec {d k : Nat} {b : Bucket d k} {x : Z7Point d}
    (h : p5BucketKeyOk d k b = true) (hx : x ∈ b.pts) :
    p5PrefixKey d k x = b.key := by
  have h1 := (List.all_eq_true.mp h) x hx
  exact (p5KeyEq_iff _ _).mp h1

def p5CrossOk (d k : Nat) (b c : Bucket d k) : Bool :=
  b.pts.all (fun x => c.pts.all (fun y => ! p5ConflictB d x y))

theorem p5CrossOk_spec {d k : Nat} {b c : Bucket d k} {x y : Z7Point d}
    (h : p5CrossOk d k b c = true) (hx : x ∈ b.pts) (hy : y ∈ c.pts) :
    p5ConflictB d x y = false := by
  have h1 := (List.all_eq_true.mp h) x hx
  have h2 := (List.all_eq_true.mp h1) y hy
  exact p5Not_true h2

def p5BucketKeysDistinct {d k : Nat} : List (Bucket d k) → Bool
  | [] => true
  | b :: bs => bs.all (fun c => ! p5KeyEq b.key c.key) && p5BucketKeysDistinct bs

theorem p5BucketKeysDistinct_spec {d k : Nat} :
    (bs : List (Bucket d k)) → p5BucketKeysDistinct bs = true →
    ∀ b ∈ bs, ∀ c ∈ bs, b ≠ c → p5KeyEq b.key c.key = false := by
  intro bs
  induction bs with
  | nil =>
      intro _ b hb
      cases hb
  | cons h t ih =>
      intro hd b hb c hc hne
      change (t.all (fun c => ! p5KeyEq h.key c.key) && p5BucketKeysDistinct t) = true at hd
      have h1 : t.all (fun c => ! p5KeyEq h.key c.key) = true := p5And_left hd
      have h2 : p5BucketKeysDistinct t = true := p5And_right hd
      rcases List.mem_cons.mp hb with hb0 | hb'
      · cases hb0
        rcases List.mem_cons.mp hc with hc0 | hc'
        · cases hc0
          exact absurd rfl hne
        · have hh := (List.all_eq_true.mp h1) c hc'
          exact p5Not_true hh
      · rcases List.mem_cons.mp hc with hc0 | hc'
        · cases hc0
          have hh := (List.all_eq_true.mp h1) b hb'
          have hbf : p5KeyEq h.key b.key = false := p5Not_true hh
          rw [p5KeyEq_symm b.key h.key]
          exact hbf
        · exact ih h2 b hb' c hc' hne


def p5BucketsCrossAll (d k : Nat) (bs : List (Bucket d k)) : Bool :=
  bs.all (fun b => bs.all (fun c =>
    (! p5ConflictB k b.key c.key) || p5KeyEq b.key c.key || p5CrossOk d k b c))

theorem p5BucketsCrossAll_spec {d k : Nat} {bs : List (Bucket d k)}
    (hcross : p5BucketsCrossAll d k bs = true)
    (hdist : p5BucketKeysDistinct bs = true)
    {b c : Bucket d k} (hb : b ∈ bs) (hc : c ∈ bs)
    (hne : b ≠ c) (hclose : p5ConflictB k b.key c.key = true) :
    p5CrossOk d k b c = true := by
  have hrow : (bs.all (fun c => (! p5ConflictB k b.key c.key) || p5KeyEq b.key c.key || p5CrossOk d k b c)) = true :=
    (List.all_eq_true.mp hcross) b hb
  have hinner : ((! p5ConflictB k b.key c.key) || p5KeyEq b.key c.key || p5CrossOk d k b c) = true :=
    (List.all_eq_true.mp hrow) c hc
  have hke : p5KeyEq b.key c.key = false :=
    p5BucketKeysDistinct_spec bs hdist b hb c hc hne
  rw [hclose, hke] at hinner
  simpa using hinner

def p5Flat {d k : Nat} (bs : List (Bucket d k)) : List (Z7Point d) :=
  bs.flatMap (fun b => b.pts)

def p5PointEq (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all (fun i => decide (x i = y i))

theorem p5PointEq_iff (d : Nat) (x y : Z7Point d) :
    p5PointEq d x y = true ↔ x = y := by
  unfold p5PointEq
  rw [List.all_eq_true]
  constructor
  · intro h
    funext i
    exact of_decide_eq_true (h i (List.mem_finRange i))
  · intro h i _
    subst h
    exact decide_eq_true rfl

def p5ListEq (d : Nat) : List (Z7Point d) → List (Z7Point d) → Bool
  | [], [] => true
  | x :: xs, y :: ys => p5PointEq d x y && p5ListEq d xs ys
  | [], _ :: _ => false
  | _ :: _, [] => false

theorem p5ListEq_iff (d : Nat) : ∀ (xs ys : List (Z7Point d)),
    p5ListEq d xs ys = true ↔ xs = ys := by
  intro xs
  induction xs with
  | nil =>
      intro ys
      cases ys with
      | nil => simp [p5ListEq]
      | cons y ys => simp [p5ListEq]
  | cons x xs ih =>
      intro ys
      cases ys with
      | nil => simp [p5ListEq]
      | cons y ys =>
          simp only [p5ListEq]
          rw [Bool.and_eq_true, p5PointEq_iff, ih]
          constructor
          · intro h
            rw [h.1, h.2]
          · intro h
            injection h with h1 h2
            exact ⟨h1, h2⟩

def p5BucketNonempty {d k : Nat} (b : Bucket d k) : Bool :=
  decide (0 < b.pts.length)

theorem p5BucketNonempty_spec {d k : Nat} {b : Bucket d k}
    (h : p5BucketNonempty b = true) : 0 < b.pts.length :=
  of_decide_eq_true h

def p5CertCheck (d k : Nat) (points : List (Z7Point d)) (bs : List (Bucket d k)) : Bool :=
  bs.all (fun b => p5BucketNonempty b) &&
  bs.all (fun b => p5BucketKeyOk d k b) &&
  bs.all (fun b => p5PairwiseOk d b.pts) &&
  p5BucketKeysDistinct bs &&
  p5BucketsCrossAll d k bs &&
  p5ListEq d (p5Flat bs) points

theorem p5Flat_cons {d k : Nat} (b : Bucket d k) (bs : List (Bucket d k)) :
    p5Flat (b :: bs) = b.pts ++ p5Flat bs := by
  simp [p5Flat]

theorem p5Flat_nodup {d k : Nat} :
    (bs : List (Bucket d k)) →
    (∀ b ∈ bs, p5PairwiseOk d b.pts = true) →
    (∀ b ∈ bs, p5BucketKeyOk d k b = true) →
    p5BucketKeysDistinct bs = true →
    (p5Flat bs).Nodup := by
  intro bs
  induction bs with
  | nil =>
      intro _ _ _
      simp [p5Flat]
  | cons h t ih =>
      intro hpair hkey hdist
      change (t.all (fun c => ! p5KeyEq h.key c.key) && p5BucketKeysDistinct t) = true at hdist
      have hd1 : t.all (fun c => ! p5KeyEq h.key c.key) = true := p5And_left hdist
      have hd2 : p5BucketKeysDistinct t = true := p5And_right hdist
      have hhpair : p5PairwiseOk d h.pts = true := hpair h (List.mem_cons_self ..)
      have hhkey : p5BucketKeyOk d k h = true := hkey h (List.mem_cons_self ..)
      have htailpair : ∀ b ∈ t, p5PairwiseOk d b.pts = true := by
        intro b hb
        exact hpair b (List.mem_cons_of_mem h hb)
      have htailkey : ∀ b ∈ t, p5BucketKeyOk d k b = true := by
        intro b hb
        exact hkey b (List.mem_cons_of_mem h hb)
      have htail : (p5Flat t).Nodup := ih htailpair htailkey hd2
      have hhead : h.pts.Nodup := (p5PairwiseOk_sound d h.pts hhpair).1
      rw [p5Flat_cons]
      rw [List.nodup_append]
      refine ⟨hhead, htail, ?_⟩
      intro a ha b hb hab
      have hbflat : b ∈ p5Flat t := hb
      have hbmem : ∃ c, c ∈ t ∧ b ∈ c.pts := by
        rcases List.mem_flatMap.mp hbflat with ⟨c, hc, hbc⟩
        exact ⟨c, hc, hbc⟩
      rcases hbmem with ⟨c, hc, hbc⟩
      have hka : p5PrefixKey d k a = h.key := p5BucketKeyOk_spec hhkey ha
      have hkc : p5PrefixKey d k b = c.key := p5BucketKeyOk_spec (htailkey c hc) hbc
      have hkeys : p5KeyEq h.key c.key = true := by
        rw [p5KeyEq_iff]
        rw [← hka, ← hkc, hab]
      have hnot : (! p5KeyEq h.key c.key) = true := (List.all_eq_true.mp hd1) c hc
      rw [hkeys] at hnot
      exact Bool.noConfusion hnot

theorem p5CertCheck_sound (d k : Nat) (points : List (Z7Point d))
    (bs : List (Bucket d k))
    (h : p5CertCheck d k points bs = true) :
    p5Z7Packing d points := by
  unfold p5CertCheck at h
  rw [Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at h
  rcases h with ⟨⟨⟨⟨⟨hne, hkey⟩, hpair⟩, hdist⟩, hcross⟩, hlist⟩
  have hflat : p5Flat bs = points := (p5ListEq_iff d (p5Flat bs) points).mp hlist
  have hpairAll : ∀ b ∈ bs, p5PairwiseOk d b.pts = true := by
    intro b hb
    exact (List.all_eq_true.mp hpair) b hb
  have hkeyAll : ∀ b ∈ bs, p5BucketKeyOk d k b = true := by
    intro b hb
    exact (List.all_eq_true.mp hkey) b hb
  have hneAll : ∀ b ∈ bs, p5BucketNonempty b = true := by
    intro b hb
    exact (List.all_eq_true.mp hne) b hb
  have hnodup : points.Nodup := by
    rw [← hflat]
    exact p5Flat_nodup bs hpairAll hkeyAll hdist
  refine ⟨hnodup, ?_⟩
  intro x hx y hy hxy hconf
  rw [← hflat] at hx hy
  rcases List.mem_flatMap.mp hx with ⟨b, hb, hxb⟩
  rcases List.mem_flatMap.mp hy with ⟨c, hc, hyc⟩
  by_cases hbc : b = c
  · subst hbc
    exact (p5PairwiseOk_sound d b.pts (hpairAll b hb)).2 x hxb y hyc hxy hconf
  · by_cases hclose : p5ConflictB k b.key c.key = true
    · have hck : p5CrossOk d k b c = true :=
        p5BucketsCrossAll_spec hcross hdist hb hc hbc hclose
      have hfalse : p5ConflictB d x y = false := p5CrossOk_spec hck hxb hyc
      have htrue : p5ConflictB d x y = true := (p5ConflictB_iff d x y).mpr hconf
      rw [hfalse] at htrue
      exact Bool.noConfusion htrue
    · have hclosef : p5ConflictB k b.key c.key = false := by
        cases hbval : p5ConflictB k b.key c.key <;> simp_all
      have hkb : p5PrefixKey d k x = b.key := p5BucketKeyOk_spec (hkeyAll b hb) hxb
      have hkc : p5PrefixKey d k y = c.key := p5BucketKeyOk_spec (hkeyAll c hc) hyc
      have hpf : p5ConflictB k (p5PrefixKey d k x) (p5PrefixKey d k y) = false := by
        rw [hkb, hkc]
        exact hclosef
      exact p5Separated_nonconflict d k x y hpf hconf


/-! ## Complexity accounting: pair counts, bucket counts and neighbour keys -/

def p5Tri : Nat → Nat
  | 0 => 0
  | n + 1 => n + p5Tri n

def p5PairChecks (d : Nat) : List (Z7Point d) → Nat
  | [] => 0
  | _ :: xs => xs.length + p5PairChecks d xs

theorem p5PairChecks_eq_tri (d : Nat) : ∀ (xs : List (Z7Point d)),
    p5PairChecks d xs = p5Tri xs.length := by
  intro xs
  induction xs with
  | nil => rfl
  | cons x xs ih =>
      simp only [p5PairChecks, List.length_cons, p5Tri, ih]

def p5CandidatePairs (d k : Nat) : List (Bucket d k) → Nat
  | [] => 0
  | b :: bs =>
      p5Tri b.pts.length
      + bs.foldl (fun acc c =>
          (if p5ConflictB k b.key c.key then acc + b.pts.length * c.pts.length else acc)) 0
      + p5CandidatePairs d k bs

theorem p5CandidatePairs_cons (d k : Nat) (b : Bucket d k) (bs : List (Bucket d k)) :
    p5CandidatePairs d k (b :: bs) =
      p5Tri b.pts.length
      + bs.foldl (fun acc c =>
          (if p5ConflictB k b.key c.key then acc + b.pts.length * c.pts.length else acc)) 0
      + p5CandidatePairs d k bs := rfl

theorem p5Flat_length (d k : Nat) (bs : List (Bucket d k)) :
    (p5Flat bs).length = (bs.map (fun b => b.pts.length)).sum := by
  unfold p5Flat
  exact List.length_flatMap

theorem p5Buckets_length_le_flat_length (d k : Nat) :
    (bs : List (Bucket d k)) → (∀ b ∈ bs, 0 < b.pts.length) →
    bs.length ≤ (p5Flat bs).length := by
  intro bs
  induction bs with
  | nil =>
      intro _
      simp [p5Flat]
  | cons b bs ih =>
      intro h
      have hb : 0 < b.pts.length := h b (List.mem_cons_self ..)
      have htail : bs.length ≤ (p5Flat bs).length :=
        ih (fun c hc => h c (List.mem_cons_of_mem b hc))
      rw [p5Flat_cons, List.length_append]
      simp only [List.length_cons]
      omega

theorem p5CertCheck_unpack (d k : Nat) (points : List (Z7Point d))
    (bs : List (Bucket d k))
    (h : p5CertCheck d k points bs = true) :
    (∀ b ∈ bs, 0 < b.pts.length) ∧
    (∀ b ∈ bs, p5BucketKeyOk d k b = true) ∧
    (∀ b ∈ bs, p5PairwiseOk d b.pts = true) ∧
    p5BucketKeysDistinct bs = true ∧
    p5BucketsCrossAll d k bs = true ∧
    p5Flat bs = points := by
  unfold p5CertCheck at h
  rw [Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true, Bool.and_eq_true] at h
  rcases h with ⟨⟨⟨⟨⟨hne, hkey⟩, hpair⟩, hdist⟩, hcross⟩, hlist⟩
  refine ⟨?_, ?_, ?_, hdist, hcross, ?_⟩
  · intro b hb
    exact p5BucketNonempty_spec ((List.all_eq_true.mp hne) b hb)
  · intro b hb
    exact (List.all_eq_true.mp hkey) b hb
  · intro b hb
    exact (List.all_eq_true.mp hpair) b hb
  · exact (p5ListEq_iff d (p5Flat bs) points).mp hlist

theorem p5CertCheck_buckets_le (d k : Nat) (points : List (Z7Point d))
    (bs : List (Bucket d k))
    (h : p5CertCheck d k points bs = true) :
    bs.length ≤ points.length := by
  obtain ⟨hne, _hk, _hp, _hd, _hc, hflat⟩ := p5CertCheck_unpack d k points bs h
  rw [← hflat]
  exact p5Buckets_length_le_flat_length d k bs hne

/-! ### Neighbour enumeration: at most `3^k` keys can be prefix-close -/

def p5Z7 (a : Nat) : Fin 7 := ⟨a % 7, Nat.mod_lt a (by decide)⟩

def p5Around (a : Fin 7) : List (Fin 7) :=
  [p5Z7 (a.val + 6), a, p5Z7 (a.val + 1)]

theorem p5Around_length (a : Fin 7) : (p5Around a).length = 3 := rfl

theorem p5CloseB_mem_around (a b : Fin 7) :
    p5CloseB a b = true → b ∈ p5Around a := by
  revert a b
  decide

def p5Neighbors : (k : Nat) → (Fin k → Fin 7) → List (Fin k → Fin 7)
  | 0, a => [a]
  | m + 1, a =>
      (p5Neighbors m (fun i => a (Fin.castSucc i))).flatMap (fun bprefix =>
        (p5Around (a (Fin.last m))).map (fun v =>
          (fun i : Fin (m + 1) =>
            if h : i.val < m then bprefix ⟨i.val, h⟩ else v)))

theorem p5SumMapConst {α : Type} (l : List α) (c : Nat) :
    (l.map (fun _ => c)).sum = c * l.length := by
  induction l with
  | nil => simp
  | cons a t ih =>
      rw [List.map_cons, List.sum_cons, List.length_cons, ih, Nat.mul_succ]
      omega

theorem p5Neighbors_length : ∀ (k : Nat) (a : Fin k → Fin 7),
    (p5Neighbors k a).length = 3 ^ k := by
  intro k
  induction k with
  | zero =>
      intro a
      rfl
  | succ m ih =>
      intro a
      unfold p5Neighbors
      rw [List.length_flatMap]
      have hmap :
          (List.map (fun bprefix =>
            ((p5Around (a (Fin.last m))).map (fun v =>
              (fun i : Fin (m + 1) =>
                if h : i.val < m then bprefix ⟨i.val, h⟩ else v))).length)
            (p5Neighbors m (fun i => a (Fin.castSucc i))))
          = (List.map (fun _ => 3) (p5Neighbors m (fun i => a (Fin.castSucc i)))) := by
        apply List.map_congr_left
        intro bprefix _
        rw [List.length_map, p5Around_length]
      rw [hmap, p5SumMapConst, ih, Nat.pow_succ, Nat.mul_comm]

theorem p5Neighbors_complete : ∀ (k : Nat) (a b : Fin k → Fin 7),
    p5ConflictB k a b = true → b ∈ p5Neighbors k a := by
  intro k
  induction k with
  | zero =>
      intro a b _
      have hb : b = a := by
        funext i
        exact Fin.elim0 i
      simp [p5Neighbors, hb]
  | succ m ih =>
      intro a b h
      have hcoord : ∀ i : Fin (m + 1), p5CloseB (a i) (b i) = true := by
        intro i
        exact (List.all_eq_true.mp h) i (List.mem_finRange i)
      have hpre : p5ConflictB m (fun i => a (Fin.castSucc i)) (fun i => b (Fin.castSucc i)) = true := by
        apply List.all_eq_true.mpr
        intro i _
        exact hcoord (Fin.castSucc i)
      have hlast : p5CloseB (a (Fin.last m)) (b (Fin.last m)) = true := hcoord (Fin.last m)
      have hbpre : (fun i => b (Fin.castSucc i)) ∈
          p5Neighbors m (fun i => a (Fin.castSucc i)) := ih _ _ hpre
      have hblast : b (Fin.last m) ∈ p5Around (a (Fin.last m)) :=
        p5CloseB_mem_around _ _ hlast
      unfold p5Neighbors
      rw [List.mem_flatMap]
      refine ⟨fun i => b (Fin.castSucc i), hbpre, ?_⟩
      rw [List.mem_map]
      refine ⟨b (Fin.last m), hblast, ?_⟩
      funext i
      by_cases hi : i.val < m
      · have hcast : Fin.castSucc (⟨i.val, hi⟩ : Fin m) = i := Fin.ext rfl
        simp only [dif_pos hi]
        rw [hcast]
      · have hlasti : i = Fin.last m := by
          apply Fin.ext
          exact Nat.le_antisymm (Nat.le_of_lt_succ i.isLt) (Nat.le_of_not_lt hi)
        simp only [dif_neg hi]
        rw [hlasti]

theorem p5BucketKeysDistinct_map_nodup {d k : Nat} :
    (bs : List (Bucket d k)) → p5BucketKeysDistinct bs = true →
    (bs.map (fun b => b.key)).Nodup := by
  intro bs
  induction bs with
  | nil =>
      intro _
      simp
  | cons h t ih =>
      intro hd
      change (t.all (fun c => ! p5KeyEq h.key c.key) && p5BucketKeysDistinct t) = true at hd
      have h1 : t.all (fun c => ! p5KeyEq h.key c.key) = true := p5And_left hd
      have h2 : p5BucketKeysDistinct t = true := p5And_right hd
      rw [List.map_cons, List.nodup_cons]
      refine ⟨?_, ih h2⟩
      intro hmem
      rcases List.mem_map.mp hmem with ⟨c, hc, hckey⟩
      have hh := (List.all_eq_true.mp h1) c hc
      have hpk : p5KeyEq h.key c.key = true := by
        rw [p5KeyEq_iff]
        exact hckey.symm
      rw [hpk] at hh
      exact Bool.noConfusion hh

theorem p5MapFilterNodup {d k : Nat} (p : Bucket d k → Bool) :
    ∀ (bs : List (Bucket d k)),
    (bs.map (fun b => b.key)).Nodup →
    ((bs.filter p).map (fun b => b.key)).Nodup := by
  intro bs
  induction bs with
  | nil =>
      intro _
      simp
  | cons h t ih =>
      intro hnd
      rw [List.map_cons, List.nodup_cons] at hnd
      obtain ⟨hnot, hndtail⟩ := hnd
      rw [List.filter_cons]
      cases hp : p h with
      | false =>
          simp only [Bool.false_eq_true, if_false]
          exact ih hndtail
      | true =>
          simp only [if_true]
          rw [List.map_cons, List.nodup_cons]
          refine ⟨?_, ih hndtail⟩
          intro hmem
          rcases List.mem_map.mp hmem with ⟨c, hc, hckey⟩
          have hct : c ∈ t := (List.mem_filter.mp hc).1
          apply hnot
          rw [List.mem_map]
          exact ⟨c, hct, hckey⟩

instance p5KeyBEq {k : Nat} : BEq (Fin k → Fin 7) := ⟨fun a b => p5KeyEq a b⟩

instance p5KeyLawfulBEq {k : Nat} : LawfulBEq (Fin k → Fin 7) where
  rfl := by
    intro a
    exact (p5KeyEq_iff a a).mpr rfl
  eq_of_beq := by
    intro a b h
    exact (p5KeyEq_iff a b).mp h

theorem p5Nodup_length_le_of_subset {α : Type} [BEq α] [LawfulBEq α] :
    ∀ (l L : List α), l.Nodup → (∀ x ∈ l, x ∈ L) → l.length ≤ L.length := by
  intro l L
  revert l
  induction L with
  | nil =>
      intro l hnd hsub
      cases l with
      | nil => simp
      | cons x xs =>
          exact absurd (hsub x (List.mem_cons_self ..)) List.not_mem_nil
  | cons a t ih =>
      intro l hnd hsub
      by_cases ha : a ∈ l
      · have hnd' : (l.erase a).Nodup := List.Nodup.erase a hnd
        have hsub' : ∀ x ∈ l.erase a, x ∈ t := by
          intro x hx
          have hxl : x ∈ l := List.mem_of_mem_erase hx
          have hxne : x ≠ a := by
            intro hxa
            subst hxa
            exact List.Nodup.not_mem_erase hnd hx
          rcases List.mem_cons.mp (hsub x hxl) with hxa | hxt
          · exact absurd hxa hxne
          · exact hxt
        have hle := ih (l.erase a) hnd' hsub'
        have hlen := List.length_erase_of_mem ha
        have hpos : 0 < l.length := List.length_pos_of_mem ha
        simp only [List.length_cons]
        omega
      · have hsub' : ∀ x ∈ l, x ∈ t := by
          intro x hx
          rcases List.mem_cons.mp (hsub x hx) with hxa | hxt
          · subst hxa
            exact absurd hx ha
          · exact hxt
        have hle := ih l hnd hsub'
        simp only [List.length_cons]
        omega

def p5CloseBucketCount (d k : Nat) (a : Fin k → Fin 7) (bs : List (Bucket d k)) : Nat :=
  (bs.filter (fun c => p5ConflictB k a c.key)).length

def p5NeighborBucketCount (d k : Nat) (bs : List (Bucket d k)) : Nat :=
  (bs.map (fun b => p5CloseBucketCount d k b.key bs)).sum

theorem p5CloseBucketCount_le (d k : Nat) (bs : List (Bucket d k))
    (hdist : p5BucketKeysDistinct bs = true)
    (a : Bucket d k) (_ha : a ∈ bs) :
    p5CloseBucketCount d k a.key bs ≤ 3 ^ k := by
  let l : List (Fin k → Fin 7) :=
    (bs.filter (fun c => p5ConflictB k a.key c.key)).map (fun c => c.key)
  have hlen : l.length = p5CloseBucketCount d k a.key bs := by
    simp [l, p5CloseBucketCount]
  have hnd_all : (bs.map (fun b => b.key)).Nodup := p5BucketKeysDistinct_map_nodup bs hdist
  have hnd_l : l.Nodup := p5MapFilterNodup (fun c => p5ConflictB k a.key c.key) bs hnd_all
  have hsub : ∀ x ∈ l, x ∈ p5Neighbors k a.key := by
    intro x hx
    rcases List.mem_map.mp hx with ⟨c, hc, hcx⟩
    have hcf : c ∈ bs.filter (fun c => p5ConflictB k a.key c.key) := hc
    have hclose : p5ConflictB k a.key c.key = true := (List.mem_filter.mp hcf).2
    rw [← hcx]
    exact p5Neighbors_complete k a.key c.key hclose
  have hle := p5Nodup_length_le_of_subset l (p5Neighbors k a.key) hnd_l hsub
  rw [p5Neighbors_length] at hle
  rw [← hlen]
  exact hle

theorem p5Sum_le_const {α : Type} (l : List α) (f : α → Nat) (c : Nat)
    (h : ∀ x ∈ l, f x ≤ c) : (l.map f).sum ≤ c * l.length := by
  induction l with
  | nil => simp
  | cons a t ih =>
      rw [List.map_cons, List.sum_cons, List.length_cons]
      have ha : f a ≤ c := h a (List.mem_cons_self ..)
      have ht : ∀ x ∈ t, f x ≤ c := fun x hx => h x (List.mem_cons_of_mem a hx)
      have hle := ih ht
      calc f a + (t.map f).sum ≤ c + c * t.length := Nat.add_le_add ha hle
        _ = c * t.length + c := Nat.add_comm _ _
        _ = c * (t.length + 1) := (Nat.mul_succ c t.length).symm

theorem p5NeighborBucketCount_le (d k : Nat) (bs : List (Bucket d k))
    (hdist : p5BucketKeysDistinct bs = true) :
    p5NeighborBucketCount d k bs ≤ bs.length * 3 ^ k := by
  unfold p5NeighborBucketCount
  have h := p5Sum_le_const bs (fun b => p5CloseBucketCount d k b.key bs) (3 ^ k)
    (fun b hb => p5CloseBucketCount_le d k bs hdist b hb)
  rw [Nat.mul_comm (3 ^ k) bs.length] at h
  exact h

theorem p5CertCheck_neighbor_count_le (d k : Nat) (points : List (Z7Point d))
    (bs : List (Bucket d k))
    (h : p5CertCheck d k points bs = true) :
    p5NeighborBucketCount d k bs ≤ points.length * 3 ^ k := by
  obtain ⟨_hne, _hk, _hp, hdist, _hc, _hflat⟩ := p5CertCheck_unpack d k points bs h
  have hle := p5NeighborBucketCount_le d k bs hdist
  have hb := p5CertCheck_buckets_le d k points bs h
  have h3 : bs.length * 3 ^ k ≤ points.length * 3 ^ k :=
    Nat.mul_le_mul_right (3 ^ k) hb
  exact Nat.le_trans hle h3


/-! ## Concrete small instantiated certificate (d = 3, k = 2, M = 12)

The data below is a 12-point packing in `Z_7^3` with 8 prefix buckets of
length 2.  It contains both same-bucket pairs (buckets of size 2 and 3) and
close distinct prefix bucket pairs, so every branch of `p5CertCheck` is
exercised.  Only data and `decide` are needed. -/

def p5Pt3 (a b c : Nat) : Z7Point 3 :=
  fun i =>
    if i.val = 0 then p5Z7 a
    else if i.val = 1 then p5Z7 b
    else p5Z7 c

def p5Key2 (a b : Nat) : Fin 2 → Fin 7 :=
  fun i => if i.val = 0 then p5Z7 a else p5Z7 b

def p5ExamplePoints : List (Z7Point 3) :=
  [ p5Pt3 0 0 0, p5Pt3 0 1 2, p5Pt3 1 0 4, p5Pt3 0 2 4, p5Pt3 0 2 0
  , p5Pt3 2 0 0, p5Pt3 2 0 2, p5Pt3 0 3 2, p5Pt3 2 2 0, p5Pt3 2 2 2
  , p5Pt3 2 2 4, p5Pt3 3 0 4 ]

def p5ExampleBuckets : List (Bucket 3 2) :=
  [ ⟨p5Key2 0 0, [p5Pt3 0 0 0]⟩
  , ⟨p5Key2 0 1, [p5Pt3 0 1 2]⟩
  , ⟨p5Key2 1 0, [p5Pt3 1 0 4]⟩
  , ⟨p5Key2 0 2, [p5Pt3 0 2 4, p5Pt3 0 2 0]⟩
  , ⟨p5Key2 2 0, [p5Pt3 2 0 0, p5Pt3 2 0 2]⟩
  , ⟨p5Key2 0 3, [p5Pt3 0 3 2]⟩
  , ⟨p5Key2 2 2, [p5Pt3 2 2 0, p5Pt3 2 2 2, p5Pt3 2 2 4]⟩
  , ⟨p5Key2 3 0, [p5Pt3 3 0 4]⟩ ]

theorem p5Example_candidatePairs :
    p5CandidatePairs 3 2 p5ExampleBuckets = 16 := by decide

theorem p5Example_check :
    p5CertCheck 3 2 p5ExamplePoints p5ExampleBuckets = true := by decide

theorem p5Example_packing : p5Z7Packing 3 p5ExamplePoints :=
  p5CertCheck_sound 3 2 p5ExamplePoints p5ExampleBuckets p5Example_check

theorem p5Example_length : p5ExamplePoints.length = 12 := by decide

theorem p5Example_exists :
    ∃ S : List (Z7Point 3), p5Z7Packing 3 S ∧ S.length = 12 :=
  ⟨p5ExamplePoints, p5Example_packing, p5Example_length⟩


theorem p5Tri_add (a b : Nat) : p5Tri (a + b) = p5Tri a + p5Tri b + a * b := by
  induction b with
  | zero => simp [p5Tri]
  | succ b ih =>
      rw [← Nat.add_assoc, p5Tri, ih, p5Tri, Nat.mul_succ]
      omega

theorem p5Foldl_close_le_gen (d k : Nat) (key : Fin k → Fin 7) (a : Nat) :
    ∀ (bs : List (Bucket d k)) (acc : Nat),
    bs.foldl (fun acc c =>
      (if p5ConflictB k key c.key then acc + a * c.pts.length else acc)) acc
      ≤ acc + a * (p5Flat bs).length := by
  intro bs
  induction bs with
  | nil =>
      intro acc
      simp [p5Flat]
  | cons c cs ih =>
      intro acc
      have hfold : (c :: cs).foldl (fun acc c =>
          (if p5ConflictB k key c.key then acc + a * c.pts.length else acc)) acc
          = cs.foldl (fun acc c =>
          (if p5ConflictB k key c.key then acc + a * c.pts.length else acc))
          (if p5ConflictB k key c.key then acc + a * c.pts.length else acc) := rfl
      rw [hfold]
      have hih := ih (if p5ConflictB k key c.key then acc + a * c.pts.length else acc)
      have hstep : (if p5ConflictB k key c.key then acc + a * c.pts.length else acc)
            + a * (p5Flat cs).length
            ≤ acc + a * (c.pts.length + (p5Flat cs).length) := by
        rw [Nat.mul_add]
        by_cases hb : p5ConflictB k key c.key = true
        · rw [if_pos hb]
          omega
        · have hbf : p5ConflictB k key c.key = false := by
            cases hv : p5ConflictB k key c.key <;> simp_all
          rw [if_neg (by simp [hbf])]
          omega
      have hfin := Nat.le_trans hih hstep
      rw [p5Flat_cons, List.length_append]
      exact hfin

theorem p5CandidatePairs_le_tri_flat (d k : Nat) :
    ∀ (bs : List (Bucket d k)),
    p5CandidatePairs d k bs ≤ p5Tri (p5Flat bs).length := by
  intro bs
  induction bs with
  | nil =>
      simp [p5CandidatePairs, p5Flat, p5Tri]
  | cons b bs ih =>
      rw [p5CandidatePairs_cons]
      have hfold := p5Foldl_close_le_gen d k b.key b.pts.length bs 0
      rw [p5Flat_cons, List.length_append, p5Tri_add]
      omega

theorem p5CertCheck_candidatePairs_le (d k : Nat) (points : List (Z7Point d))
    (bs : List (Bucket d k))
    (h : p5CertCheck d k points bs = true) :
    p5CandidatePairs d k bs ≤ p5Tri points.length := by
  obtain ⟨_hne, _hk, _hp, _hd, _hc, hflat⟩ := p5CertCheck_unpack d k points bs h
  rw [← hflat]
  exact p5CandidatePairs_le_tri_flat d k bs

end Pod5

/-! ## Axiom audit for every exported declaration -/

#print axioms Pod5.p5Cyc
#print axioms Pod5.Z7Point
#print axioms Pod5.p5Z7Conflict
#print axioms Pod5.p5Z7Packing
#print axioms Pod5.p5CloseB
#print axioms Pod5.p5ConflictB
#print axioms Pod5.p5Cyc7_self
#print axioms Pod5.p5Cyc7_symm
#print axioms Pod5.p5CloseB_self
#print axioms Pod5.p5CloseB_symm
#print axioms Pod5.p5ConflictB_iff
#print axioms Pod5.p5Z7Conflict_symm
#print axioms Pod5.p5ConflictB_symm
#print axioms Pod5.p5ConflictB_self
#print axioms Pod5.p5PrefixKey
#print axioms Pod5.p5Prefix_close_of_conflict
#print axioms Pod5.p5Separated_nonconflict
#print axioms Pod5.p5KeyEq
#print axioms Pod5.p5KeyEq_iff
#print axioms Pod5.p5KeyEq_symm
#print axioms Pod5.p5And_left
#print axioms Pod5.p5And_right
#print axioms Pod5.p5Not_true
#print axioms Pod5.Bucket
#print axioms Pod5.p5OkWith
#print axioms Pod5.p5PairwiseOk
#print axioms Pod5.p5OkWith_spec
#print axioms Pod5.p5PairwiseOk_sound
#print axioms Pod5.p5BucketKeyOk
#print axioms Pod5.p5BucketKeyOk_spec
#print axioms Pod5.p5CrossOk
#print axioms Pod5.p5CrossOk_spec
#print axioms Pod5.p5BucketKeysDistinct
#print axioms Pod5.p5BucketKeysDistinct_spec
#print axioms Pod5.p5BucketsCrossAll
#print axioms Pod5.p5BucketsCrossAll_spec
#print axioms Pod5.p5Flat
#print axioms Pod5.p5PointEq
#print axioms Pod5.p5PointEq_iff
#print axioms Pod5.p5ListEq
#print axioms Pod5.p5ListEq_iff
#print axioms Pod5.p5BucketNonempty
#print axioms Pod5.p5BucketNonempty_spec
#print axioms Pod5.p5CertCheck
#print axioms Pod5.p5Flat_cons
#print axioms Pod5.p5Flat_nodup
#print axioms Pod5.p5CertCheck_sound
#print axioms Pod5.p5Tri
#print axioms Pod5.p5PairChecks
#print axioms Pod5.p5PairChecks_eq_tri
#print axioms Pod5.p5CandidatePairs
#print axioms Pod5.p5CandidatePairs_cons
#print axioms Pod5.p5Flat_length
#print axioms Pod5.p5Buckets_length_le_flat_length
#print axioms Pod5.p5CertCheck_unpack
#print axioms Pod5.p5CertCheck_buckets_le
#print axioms Pod5.p5Z7
#print axioms Pod5.p5Around
#print axioms Pod5.p5Around_length
#print axioms Pod5.p5CloseB_mem_around
#print axioms Pod5.p5Neighbors
#print axioms Pod5.p5SumMapConst
#print axioms Pod5.p5Neighbors_length
#print axioms Pod5.p5Neighbors_complete
#print axioms Pod5.p5BucketKeysDistinct_map_nodup
#print axioms Pod5.p5MapFilterNodup
#print axioms Pod5.p5KeyBEq
#print axioms Pod5.p5KeyLawfulBEq
#print axioms Pod5.p5Nodup_length_le_of_subset
#print axioms Pod5.p5CloseBucketCount
#print axioms Pod5.p5NeighborBucketCount
#print axioms Pod5.p5CloseBucketCount_le
#print axioms Pod5.p5Sum_le_const
#print axioms Pod5.p5NeighborBucketCount_le
#print axioms Pod5.p5CertCheck_neighbor_count_le
#print axioms Pod5.p5Pt3
#print axioms Pod5.p5Key2
#print axioms Pod5.p5ExamplePoints
#print axioms Pod5.p5ExampleBuckets
#print axioms Pod5.p5Example_candidatePairs
#print axioms Pod5.p5Example_check
#print axioms Pod5.p5Example_packing
#print axioms Pod5.p5Example_length
#print axioms Pod5.p5Example_exists
#print axioms Pod5.p5Tri_add
#print axioms Pod5.p5Foldl_close_le_gen
#print axioms Pod5.p5CandidatePairs_le_tri_flat
#print axioms Pod5.p5CertCheck_candidatePairs_le

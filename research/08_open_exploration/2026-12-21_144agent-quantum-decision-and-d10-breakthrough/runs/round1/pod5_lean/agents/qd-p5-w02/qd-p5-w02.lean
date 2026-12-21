import Init
import Init.Omega

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

/-! Base canonical definitions: cyclic L-infty conflict on Z_7^d. -/

def p5AbsDiff (a b : Nat) : Nat := if a ≤ b then b - a else a - b

def p5Cyc (n a b : Nat) : Nat := min (p5AbsDiff a b) (n - p5AbsDiff a b)

def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

abbrev Packing {d : Nat} (S : List (Z7Point d)) : Prop := p5Z7Packing d S

/-! Boolean coordinate-neighbour test on `Fin 7`. -/

def near7 (a b : Fin 7) : Bool :=
  (a.val == b.val) || (a.val + 1 == b.val) || (b.val + 1 == a.val) ||
    (a.val == 0 && b.val == 6) || (a.val == 6 && b.val == 0)

theorem near7_iff (a b : Fin 7) :
    near7 a b = true ↔ p5Cyc 7 a.val b.val < 2 := by
  revert a b
  decide

theorem near7_symm (a b : Fin 7) : near7 a b = near7 b a := by
  revert a b
  decide

theorem near7_self (a : Fin 7) : near7 a a = true := by
  revert a
  decide

/-! Tuple encoding of a point of Z_7^5. -/

abbrev Pt := Fin 7 × Fin 7 × Fin 7 × Fin 7 × Fin 7

def Pt.c0 (p : Pt) : Fin 7 := p.1
def Pt.c1 (p : Pt) : Fin 7 := p.2.1
def Pt.c2 (p : Pt) : Fin 7 := p.2.2.1
def Pt.c3 (p : Pt) : Fin 7 := p.2.2.2.1
def Pt.c4 (p : Pt) : Fin 7 := p.2.2.2.2

def ptToZ7 (p : Pt) : Z7Point 5 :=
  fun i =>
    if i.val = 0 then p.c0
    else if i.val = 1 then p.c1
    else if i.val = 2 then p.c2
    else if i.val = 3 then p.c3
    else p.c4

theorem ptToZ7_apply0 (x : Pt) : ptToZ7 x (0 : Fin 5) = x.c0 := rfl
theorem ptToZ7_apply1 (x : Pt) : ptToZ7 x (1 : Fin 5) = x.c1 := rfl
theorem ptToZ7_apply2 (x : Pt) : ptToZ7 x (2 : Fin 5) = x.c2 := rfl
theorem ptToZ7_apply3 (x : Pt) : ptToZ7 x (3 : Fin 5) = x.c3 := rfl
theorem ptToZ7_apply4 (x : Pt) : ptToZ7 x (4 : Fin 5) = x.c4 := rfl

def prefCompat (k1 k2 : Fin 7 × Fin 7) : Bool :=
  near7 k1.1 k2.1 && near7 k1.2 k2.2

def suffixConflict (x y : Pt) : Bool :=
  near7 x.c2 y.c2 && near7 x.c3 y.c3 && near7 x.c4 y.c4

def rawConflict (x y : Pt) : Bool :=
  prefCompat (x.c0, x.c1) (y.c0, y.c1) && suffixConflict x y

theorem prefCompat_refl (k : Fin 7 × Fin 7) : prefCompat k k = true := by
  unfold prefCompat
  rw [near7_self k.1, near7_self k.2]
  rfl

theorem prefCompat_symm (k1 k2 : Fin 7 × Fin 7) :
    prefCompat k1 k2 = prefCompat k2 k1 := by
  unfold prefCompat
  rw [near7_symm k1.1 k2.1, near7_symm k1.2 k2.2]

theorem suffixConflict_symm (x y : Pt) :
    suffixConflict x y = suffixConflict y x := by
  unfold suffixConflict
  rw [near7_symm x.c2 y.c2, near7_symm x.c3 y.c3, near7_symm x.c4 y.c4]

theorem suffixConflict_self (x : Pt) : suffixConflict x x = true := by
  unfold suffixConflict
  rw [near7_self x.c2, near7_self x.c3, near7_self x.c4]
  rfl

theorem rawConflict_iff_near (x y : Pt) :
    rawConflict x y = true ↔
      near7 x.c0 y.c0 = true ∧ near7 x.c1 y.c1 = true ∧
      near7 x.c2 y.c2 = true ∧ near7 x.c3 y.c3 = true ∧ near7 x.c4 y.c4 = true := by
  unfold rawConflict prefCompat suffixConflict
  simp [Bool.and_eq_true, and_assoc]

theorem near_all_iff_p5 (x y : Pt) :
    (near7 x.c0 y.c0 = true ∧ near7 x.c1 y.c1 = true ∧
      near7 x.c2 y.c2 = true ∧ near7 x.c3 y.c3 = true ∧ near7 x.c4 y.c4 = true) ↔
    p5Z7Conflict 5 (ptToZ7 x) (ptToZ7 y) := by
  constructor
  · rintro ⟨h0, h1, h2, h3, h4⟩ i
    have hcases : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 := by
      have := i.isLt
      omega
    rcases hcases with h | h | h | h | h
    · simpa [ptToZ7, Pt.c0, h] using (near7_iff x.c0 y.c0).mp h0
    · simpa [ptToZ7, Pt.c1, h] using (near7_iff x.c1 y.c1).mp h1
    · simpa [ptToZ7, Pt.c2, h] using (near7_iff x.c2 y.c2).mp h2
    · simpa [ptToZ7, Pt.c3, h] using (near7_iff x.c3 y.c3).mp h3
    · simpa [ptToZ7, Pt.c4, h] using (near7_iff x.c4 y.c4).mp h4
  · intro h
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · rw [near7_iff]
      simpa only [ptToZ7_apply0] using h (0 : Fin 5)
    · rw [near7_iff]
      simpa only [ptToZ7_apply1] using h (1 : Fin 5)
    · rw [near7_iff]
      simpa only [ptToZ7_apply2] using h (2 : Fin 5)
    · rw [near7_iff]
      simpa only [ptToZ7_apply3] using h (3 : Fin 5)
    · rw [near7_iff]
      simpa only [ptToZ7_apply4] using h (4 : Fin 5)

theorem rawConflict_iff_p5 (x y : Pt) :
    rawConflict x y = true ↔ p5Z7Conflict 5 (ptToZ7 x) (ptToZ7 y) :=
  (rawConflict_iff_near x y).trans (near_all_iff_p5 x y)

theorem ptToZ7_inj {x y : Pt} (h : ptToZ7 x = ptToZ7 y) : x = y := by
  have h0 : x.c0 = y.c0 := by
    have := congrFun h (0 : Fin 5)
    simpa only [ptToZ7_apply0] using this
  have h1 : x.c1 = y.c1 := by
    have := congrFun h (1 : Fin 5)
    simpa only [ptToZ7_apply1] using this
  have h2 : x.c2 = y.c2 := by
    have := congrFun h (2 : Fin 5)
    simpa only [ptToZ7_apply2] using this
  have h3 : x.c3 = y.c3 := by
    have := congrFun h (3 : Fin 5)
    simpa only [ptToZ7_apply3] using this
  have h4 : x.c4 = y.c4 := by
    have := congrFun h (4 : Fin 5)
    simpa only [ptToZ7_apply4] using this
  rcases x with ⟨x0, x1, x2, x3, x4⟩
  rcases y with ⟨y0, y1, y2, y3, y4⟩
  simp only [Pt.c0, Pt.c1, Pt.c2, Pt.c3, Pt.c4] at h0 h1 h2 h3 h4
  rw [h0, h1, h2, h3, h4]

/-! Spatial prefix-bucket checker over the first two coordinates. -/

abbrev Key := Fin 7 × Fin 7

def keyOf (p : Pt) : Key := (p.c0, p.c1)

def bucketOk (b : Key × List Pt) : Bool :=
  b.2.all (fun p => keyOf p == b.1)

theorem bucketOk_key {b : Key × List Pt} {p : Pt}
    (hb : bucketOk b = true) (hp : p ∈ b.2) : keyOf p = b.1 := by
  have h := (List.all_eq_true.mp hb) p hp
  exact beq_iff_eq.mp h

theorem not_true_of_not_eq_true {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

def noConfList : List Pt → Bool
  | [] => true
  | x :: xs => xs.all (fun y => !suffixConflict x y) && noConfList xs

theorem noConfList_spec : ∀ (l : List Pt), noConfList l = true →
    l.Nodup ∧ ∀ x ∈ l, ∀ y ∈ l, x ≠ y → suffixConflict x y = false := by
  intro l
  induction l with
  | nil =>
      intro _
      exact ⟨List.nodup_nil, by intro x hx; cases hx⟩
  | cons x xs ih =>
      intro h
      unfold noConfList at h
      rw [Bool.and_eq_true_iff] at h
      have hxall : xs.all (fun y => !suffixConflict x y) = true := h.1
      have hxs : noConfList xs = true := h.2
      have ihn := ih hxs
      constructor
      · rw [List.nodup_cons]
        constructor
        · intro hmem
          have hfalse := (List.all_eq_true.mp hxall) x hmem
          have hself := suffixConflict_self x
          rw [hself] at hfalse
          cases hfalse
        · exact ihn.1
      · intro a ha b hb hab
        rcases List.mem_cons.mp ha with hxa | ha'
        · rcases List.mem_cons.mp hb with hxb | hb'
          · exact absurd (hxa.trans hxb.symm) hab
          · rw [hxa]
            exact not_true_of_not_eq_true ((List.all_eq_true.mp hxall) b hb')
        · rcases List.mem_cons.mp hb with hxb | hb'
          · rw [hxb, suffixConflict_symm a x]
            exact not_true_of_not_eq_true ((List.all_eq_true.mp hxall) a ha')
          · exact ihn.2 a ha' b hb' hab

def crossCheck (b1 b2 : List Pt) : Bool :=
  b1.all (fun x => b2.all (fun y => !suffixConflict x y))

theorem crossCheck_spec {b1 b2 : List Pt} (h : crossCheck b1 b2 = true)
    {x y : Pt} (hx : x ∈ b1) (hy : y ∈ b2) : suffixConflict x y = false := by
  have h1 : b2.all (fun y => !suffixConflict x y) = true :=
    (List.all_eq_true.mp h) x hx
  have h2 : (!suffixConflict x y) = true :=
    (List.all_eq_true.mp h1) y hy
  exact not_true_of_not_eq_true h2

def pairwiseCheck {α : Type} (f : α → α → Bool) : List α → Bool
  | [] => true
  | x :: xs => xs.all (fun y => f x y) && pairwiseCheck f xs

theorem pairwiseCheck_iff {α : Type} (f : α → α → Bool) :
    ∀ (l : List α),
      pairwiseCheck f l = true ↔ List.Pairwise (fun a b => f a b = true) l := by
  intro l
  induction l with
  | nil => simp [pairwiseCheck]
  | cons x xs ih =>
      unfold pairwiseCheck
      rw [Bool.and_eq_true_iff, ih, List.pairwise_cons, List.all_eq_true]

theorem pairwiseCheck_spec {α : Type} (f : α → α → Bool) {l : List α}
    (h : pairwiseCheck f l = true) {i j : Nat} (hi : i < l.length) (hj : j < l.length)
    (hij : i < j) : f l[i] l[j] = true := by
  have hp : List.Pairwise (fun a b => f a b = true) l := (pairwiseCheck_iff f l).mp h
  exact (List.pairwise_iff_getElem.mp hp) i j hi hj hij

def bucketCheck (bs : List (Key × List Pt)) : Bool :=
  bs.all (fun b => bucketOk b && noConfList b.2) &&
  pairwiseCheck (fun b1 b2 => if prefCompat b1.1 b2.1 then crossCheck b1.2 b2.2 else true) bs

theorem bucketCheck_bucket {bs : List (Key × List Pt)} (h : bucketCheck bs = true)
    {b : Key × List Pt} (hb : b ∈ bs) :
    bucketOk b = true ∧ noConfList b.2 = true := by
  unfold bucketCheck at h
  rw [Bool.and_eq_true_iff] at h
  have h1 : (bucketOk b && noConfList b.2) = true := (List.all_eq_true.mp h.1) b hb
  exact Bool.and_eq_true_iff.mp h1

theorem mem_map_snd_flatten {bs : List (Key × List Pt)} {x : Pt} :
    x ∈ (bs.map Prod.snd).flatten ↔ ∃ i, ∃ hi : i < bs.length, x ∈ (bs[i]).2 := by
  constructor
  · intro hx
    rcases List.mem_flatten.mp hx with ⟨l, hl, hxl⟩
    rcases List.mem_map.mp hl with ⟨b, hb, rfl⟩
    rcases List.mem_iff_getElem.mp hb with ⟨i, hi, rfl⟩
    exact ⟨i, hi, by simpa using hxl⟩
  · rintro ⟨i, hi, hx⟩
    rw [List.mem_flatten]
    refine ⟨(bs[i]).2, ?_, hx⟩
    exact List.mem_map.mpr ⟨bs[i], List.getElem_mem hi, rfl⟩

def RawPacking (S : List Pt) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → rawConflict x y = false

theorem bucketCheck_nodup : ∀ (bs : List (Key × List Pt)), bucketCheck bs = true →
    (bs.map Prod.snd).flatten.Nodup := by
  intro bs
  induction bs with
  | nil => intro _; simp
  | cons b bs ih =>
      intro h
      unfold bucketCheck at h
      rw [Bool.and_eq_true_iff] at h
      have hball : (b :: bs).all (fun b => bucketOk b && noConfList b.2) = true := h.1
      have hpair : pairwiseCheck (fun b1 b2 => if prefCompat b1.1 b2.1 then crossCheck b1.2 b2.2 else true) (b :: bs) = true := h.2
      have hbb : bucketOk b = true ∧ noConfList b.2 = true := by
        have h1 : (bucketOk b && noConfList b.2) = true := (List.all_eq_true.mp hball) b (List.mem_cons_self ..)
        exact Bool.and_eq_true_iff.mp h1
      have hnb : b.2.Nodup := (noConfList_spec b.2 hbb.2).1
      unfold pairwiseCheck at hpair
      rw [Bool.and_eq_true_iff] at hpair
      have hpall : bs.all (fun y => if prefCompat b.1 y.1 then crossCheck b.2 y.2 else true) = true := hpair.1
      have hpairtail : pairwiseCheck (fun b1 b2 => if prefCompat b1.1 b2.1 then crossCheck b1.2 b2.2 else true) bs = true := hpair.2
      have htailall : bs.all (fun b' => bucketOk b' && noConfList b'.2) = true := by
        rw [List.all_eq_true]
        intro b' hb'
        exact (List.all_eq_true.mp hball) b' (List.mem_cons_of_mem b hb')
      have htailcheck : bucketCheck bs = true := by
        unfold bucketCheck
        rw [Bool.and_eq_true_iff]
        exact ⟨htailall, hpairtail⟩
      have ihtail := ih htailcheck
      have htail_b : ∀ b' ∈ bs, bucketOk b' = true ∧ noConfList b'.2 = true := by
        intro b' hb'
        have h1 : (bucketOk b' && noConfList b'.2) = true := (List.all_eq_true.mp htailall) b' hb'
        exact Bool.and_eq_true_iff.mp h1
      rw [List.map_cons, List.flatten_cons, List.nodup_append]
      refine ⟨hnb, ihtail, ?_⟩
      intro x hx y hy
      rcases mem_map_snd_flatten.mp hy with ⟨i, hi, hyi⟩
      have hbi := htail_b (bs[i]) (List.getElem_mem hi)
      intro heq
      subst heq
      have hkx : keyOf x = b.1 := bucketOk_key hbb.1 hx
      have hki : keyOf x = (bs[i]).1 := bucketOk_key hbi.1 hyi
      have hpc : prefCompat b.1 (bs[i]).1 = true := by
        rw [← hkx, ← hki]
        exact prefCompat_refl (keyOf x)
      have hf : (if prefCompat b.1 (bs[i]).1 then crossCheck b.2 (bs[i]).2 else true) = true :=
        (List.all_eq_true.mp hpall) (bs[i]) (List.getElem_mem hi)
      rw [if_pos hpc] at hf
      have hsc := crossCheck_spec hf hx hyi
      have hself := suffixConflict_self x
      rw [hself] at hsc
      cases hsc

theorem bucketCheck_noconflict (bs : List (Key × List Pt)) (h : bucketCheck bs = true)
    {x : Pt} (hx : x ∈ (bs.map Prod.snd).flatten)
    {y : Pt} (hy : y ∈ (bs.map Prod.snd).flatten)
    (hxy : x ≠ y) : rawConflict x y = false := by
  unfold bucketCheck at h
  rw [Bool.and_eq_true_iff] at h
  have hpairfull : pairwiseCheck (fun b1 b2 => if prefCompat b1.1 b2.1 then crossCheck b1.2 b2.2 else true) bs = true := h.2
  have hbuckets : ∀ b ∈ bs, bucketOk b = true ∧ noConfList b.2 = true := by
    intro b hb
    have h1 : (bucketOk b && noConfList b.2) = true := (List.all_eq_true.mp h.1) b hb
    exact Bool.and_eq_true_iff.mp h1
  rcases mem_map_snd_flatten.mp hx with ⟨i, hi, hxi⟩
  rcases mem_map_snd_flatten.mp hy with ⟨j, hj, hyj⟩
  have hbi := hbuckets (bs[i]) (List.getElem_mem hi)
  have hbj := hbuckets (bs[j]) (List.getElem_mem hj)
  have hkx : keyOf x = (bs[i]).1 := bucketOk_key hbi.1 hxi
  have hky : keyOf y = (bs[j]).1 := bucketOk_key hbj.1 hyj
  unfold rawConflict
  change (prefCompat (keyOf x) (keyOf y) && suffixConflict x y) = false
  rw [hkx, hky]
  by_cases hij : i = j
  · subst hij
    have hsc := (noConfList_spec (bs[i]).2 hbi.2).2 x hxi y hyj hxy
    rw [hsc]
    simp
  · by_cases hlt : i < j
    · have hf := pairwiseCheck_spec _ hpairfull hi hj hlt
      by_cases hpc : prefCompat (bs[i]).1 (bs[j]).1 = true
      · rw [if_pos hpc] at hf
        have hsc := crossCheck_spec hf hxi hyj
        rw [hpc, hsc]
        rfl
      · have hpcfalse : prefCompat (bs[i]).1 (bs[j]).1 = false := by
          cases h' : prefCompat (bs[i]).1 (bs[j]).1 <;> simp_all
        rw [hpcfalse]
        rfl
    · have hji : j < i := by omega
      have hf := pairwiseCheck_spec _ hpairfull hj hi hji
      by_cases hpc : prefCompat (bs[j]).1 (bs[i]).1 = true
      · rw [if_pos hpc] at hf
        have hsc : suffixConflict y x = false := crossCheck_spec hf hyj hxi
        have hsc' : suffixConflict x y = false := by
          rw [suffixConflict_symm x y]
          exact hsc
        have hpc' : prefCompat (bs[i]).1 (bs[j]).1 = true := by
          rw [prefCompat_symm (bs[i]).1 (bs[j]).1]
          exact hpc
        rw [hpc', hsc']
        rfl
      · have hpcfalse : prefCompat (bs[i]).1 (bs[j]).1 = false := by
          have hf2 : prefCompat (bs[j]).1 (bs[i]).1 = false := by
            cases h' : prefCompat (bs[j]).1 (bs[i]).1 <;> simp_all
          rw [prefCompat_symm]
          exact hf2
        rw [hpcfalse]
        rfl

theorem bucketCheck_sound (bs : List (Key × List Pt)) (h : bucketCheck bs = true) :
    RawPacking (bs.map Prod.snd).flatten :=
  ⟨bucketCheck_nodup bs h, fun _ hx _ hy hxy => bucketCheck_noconflict bs h hx hy hxy⟩

theorem nodup_map_of_inj {α β : Type} (f : α → β)
    (hinj : ∀ {a b : α}, f a = f b → a = b) :
    ∀ {l : List α}, l.Nodup → (l.map f).Nodup := by
  intro l
  induction l with
  | nil => intro _; simp
  | cons a l ih =>
      intro h
      rw [List.nodup_cons] at h
      rw [List.map_cons, List.nodup_cons]
      constructor
      · intro hmem
        rcases List.mem_map.mp hmem with ⟨b, hb, hfb⟩
        have hab : a = b := hinj hfb.symm
        subst hab
        exact h.1 hb
      · exact ih h.2

theorem raw_to_packing {S : List Pt} (h : RawPacking S) :
    Packing (S.map ptToZ7) := by
  constructor
  · exact nodup_map_of_inj ptToZ7 (fun {_ _} heq => ptToZ7_inj heq) h.1
  · intro x hx y hy hxy
    rcases List.mem_map.mp hx with ⟨px, hpx, rfl⟩
    rcases List.mem_map.mp hy with ⟨py, hpy, rfl⟩
    have hpne : px ≠ py := by
      intro heq
      apply hxy
      rw [heq]
    have hrf := h.2 px hpx py hpy hpne
    intro hconf
    have htrue : rawConflict px py = true := (rawConflict_iff_p5 px py).mpr hconf
    rw [htrue] at hrf
    cases hrf

/-! ## Concrete d5 seed: 367 points of Z_7^5, partitioned into 49 prefix buckets
(the first two coordinates are the bucket key; each point is a 5-digit base-7 tuple). -/

def d5_M367_buckets : List (Key × List Pt) := [
  ((0,0), [(0,0,1,0,4), (0,0,1,2,5), (0,0,3,6,4), (0,0,4,5,6), (0,0,5,4,1), (0,0,6,1,2), (0,0,6,3,3)]),
  ((0,1), [(0,1,0,5,4), (0,1,1,4,6), (0,1,2,4,4), (0,1,3,1,5), (0,1,3,3,6), (0,1,4,0,0), (0,1,5,6,2)]),
  ((0,2), [(0,2,0,0,5), (0,2,0,2,6), (0,2,1,6,0), (0,2,2,6,5), (0,2,3,5,0), (0,2,4,2,1), (0,2,4,4,2), (0,2,5,1,3), (0,2,6,3,4)]),
  ((0,3), [(0,3,0,4,0), (0,3,1,1,1), (0,3,1,3,2), (0,3,2,1,6), (0,3,2,3,0), (0,3,3,0,1), (0,3,4,6,3), (0,3,6,5,5)]),
  ((0,4), [(0,4,0,6,1), (0,4,1,5,3), (0,4,2,5,1), (0,4,3,2,2), (0,4,3,4,3), (0,4,5,1,4), (0,4,5,3,5), (0,4,6,0,6), (0,4,6,2,0)]),
  ((0,5), [(0,5,0,1,2), (0,5,0,3,3), (0,5,2,0,2), (0,5,3,6,4), (0,5,5,5,6), (0,5,6,4,1)]),
  ((0,6), [(0,6,0,5,3), (0,6,2,2,3), (0,6,2,4,3), (0,6,4,1,4), (0,6,4,3,5), (0,6,5,0,6), (0,6,5,2,0), (0,6,6,6,1)]),
  ((1,0), [(1,0,0,1,0), (1,0,0,3,1), (1,0,1,0,2), (1,0,2,0,0), (1,0,2,2,1), (1,0,3,6,2), (1,0,5,5,4), (1,0,6,4,6)]),
  ((1,1), [(1,1,0,5,2), (1,1,2,4,2), (1,1,3,1,3), (1,1,4,3,4), (1,1,5,0,5), (1,1,5,2,6), (1,1,6,6,0)]),
  ((1,2), [(1,2,0,0,3), (1,2,1,2,4), (1,2,2,6,3), (1,2,4,5,5), (1,2,5,4,0), (1,2,6,1,1), (1,2,6,3,2)]),
  ((1,3), [(1,3,1,4,5), (1,3,3,1,4), (1,3,3,3,5), (1,3,4,0,6), (1,3,5,6,1), (1,3,6,5,3)]),
  ((1,4), [(1,4,0,0,4), (1,4,0,2,5), (1,4,1,6,6), (1,4,3,5,6), (1,4,4,2,0), (1,4,4,4,1), (1,4,5,1,2), (1,4,5,3,3)]),
  ((1,5), [(1,5,0,4,6), (1,5,1,1,0), (1,5,1,3,1), (1,5,2,1,5), (1,5,2,3,6), (1,5,3,0,0), (1,5,4,6,2), (1,5,5,5,4)]),
  ((1,6), [(1,6,0,6,6), (1,6,1,5,1), (1,6,2,5,6), (1,6,3,4,1), (1,6,4,1,2), (1,6,4,3,3), (1,6,6,0,4), (1,6,6,2,5)]),
  ((2,0), [(2,0,0,4,4), (2,0,1,1,5), (2,0,1,3,6), (2,0,2,3,4), (2,0,3,0,5), (2,0,3,2,6), (2,0,4,6,0), (2,0,5,5,2)]),
  ((2,1), [(2,1,0,6,5), (2,1,1,5,0), (2,1,2,5,5), (2,1,3,4,0), (2,1,4,1,1), (2,1,4,3,2), (2,1,5,0,3), (2,1,6,2,4)]),
  ((2,2), [(2,2,0,1,6), (2,2,0,3,0), (2,2,1,0,1), (2,2,1,2,2), (2,2,2,0,6), (2,2,2,2,0), (2,2,3,6,1), (2,2,4,5,3), (2,2,6,4,5)]),
  ((2,3), [(2,3,0,5,1), (2,3,1,4,3), (2,3,2,4,1), (2,3,3,1,2), (2,3,3,3,3), (2,3,5,0,4), (2,3,5,2,5), (2,3,6,6,6)]),
  ((2,4), [(2,4,0,0,2), (2,4,0,2,3), (2,4,2,6,2), (2,4,3,5,4), (2,4,5,4,6), (2,4,6,1,0), (2,4,6,3,1)]),
  ((2,5), [(2,5,0,4,4), (2,5,2,1,3), (2,5,2,3,4), (2,5,4,0,5), (2,5,4,2,5), (2,5,5,6,0), (2,5,6,5,2)]),
  ((2,6), [(2,6,1,6,4), (2,6,3,5,4), (2,6,4,4,6), (2,6,5,1,0), (2,6,5,3,1), (2,6,6,0,2), (2,6,6,2,3)]),
  ((3,0), [(3,0,0,4,2), (3,0,1,1,3), (3,0,2,1,1), (3,0,2,3,2), (3,0,3,0,3), (3,0,4,2,4), (3,0,5,6,5), (3,0,6,5,0)]),
  ((3,1), [(3,1,0,6,3), (3,1,2,5,3), (3,1,4,4,5), (3,1,5,1,6), (3,1,5,3,0), (3,1,6,0,1), (3,1,6,2,2)]),
  ((3,2), [(3,2,1,1,4), (3,2,1,3,5), (3,2,3,0,4), (3,2,3,2,5), (3,2,4,6,6), (3,2,5,5,1), (3,2,6,4,3)]),
  ((3,3), [(3,3,0,6,4), (3,3,1,5,6), (3,3,3,4,6), (3,3,4,1,0), (3,3,4,3,1), (3,3,5,0,2), (3,3,5,2,3)]),
  ((3,4), [(3,4,0,1,5), (3,4,0,3,6), (3,4,1,0,0), (3,4,1,2,1), (3,4,2,0,5), (3,4,2,2,6), (3,4,3,6,0), (3,4,4,5,2), (3,4,5,4,4)]),
  ((3,5), [(3,5,0,5,0), (3,5,1,4,2), (3,5,2,4,0), (3,5,3,1,1), (3,5,3,3,2), (3,5,4,0,3), (3,5,6,6,5)]),
  ((3,6), [(3,6,0,0,0), (3,6,0,2,1), (3,6,1,6,2), (3,6,2,6,0), (3,6,3,5,2), (3,6,5,4,4), (3,6,6,1,5), (3,6,6,3,6)]),
  ((4,0), [(4,0,0,5,5), (4,0,1,4,0), (4,0,2,4,5), (4,0,3,1,6), (4,0,3,3,0), (4,0,4,0,1), (4,0,4,2,2), (4,0,5,6,3)]),
  ((4,1), [(4,1,0,0,6), (4,1,0,2,0), (4,1,1,6,1), (4,1,2,6,6), (4,1,3,5,1), (4,1,4,4,3), (4,1,6,1,4), (4,1,6,3,5)]),
  ((4,2), [(4,2,0,4,1), (4,2,1,1,2), (4,2,1,3,3), (4,2,2,1,0), (4,2,2,3,1), (4,2,3,0,2), (4,2,3,2,3), (4,2,5,6,4), (4,2,6,5,6)]),
  ((4,3), [(4,3,0,6,2), (4,3,2,5,2), (4,3,3,4,4), (4,3,5,1,5), (4,3,5,3,6), (4,3,6,0,0), (4,3,6,2,1)]),
  ((4,4), [(4,4,0,1,3), (4,4,1,3,4), (4,4,2,0,3), (4,4,3,2,4), (4,4,4,6,5), (4,4,5,5,0), (4,4,6,4,2)]),
  ((4,5), [(4,5,1,5,5), (4,5,3,4,5), (4,5,4,1,6), (4,5,4,3,0), (4,5,5,0,1), (4,5,5,2,2), (4,5,6,6,3)]),
  ((4,6), [(4,6,0,3,4), (4,6,1,0,5), (4,6,1,2,6), (4,6,3,6,5), (4,6,4,5,0), (4,6,5,4,2)]),
  ((5,0), [(5,0,0,5,3), (5,0,2,4,3), (5,0,4,1,4), (5,0,4,3,5), (5,0,5,0,6), (5,0,5,2,0), (5,0,6,6,1)]),
  ((5,1), [(5,1,1,0,4), (5,1,1,2,5), (5,1,3,6,4), (5,1,4,5,6), (5,1,5,4,1), (5,1,6,1,2), (5,1,6,3,3)]),
  ((5,2), [(5,2,0,5,4), (5,2,1,4,6), (5,2,3,1,5), (5,2,3,3,6), (5,2,4,0,0), (5,2,4,2,1), (5,2,5,6,2)]),
  ((5,3), [(5,3,0,2,6), (5,3,1,0,5), (5,3,1,6,0), (5,3,3,5,0), (5,3,4,4,2), (5,3,5,1,3), (5,3,6,3,4)]),
  ((5,4), [(5,4,0,4,0), (5,4,1,1,1), (5,4,1,3,2), (5,4,2,2,6), (5,4,3,0,1), (5,4,3,2,2), (5,4,4,6,3), (5,4,6,5,5)]),
  ((5,5), [(5,5,0,6,1), (5,5,1,5,3), (5,5,2,5,1), (5,5,3,4,3), (5,5,5,1,4), (5,5,5,3,5), (5,5,6,0,6), (5,5,6,2,0)]),
  ((5,6), [(5,6,0,1,2), (5,6,0,3,2), (5,6,2,0,1), (5,6,2,2,2), (5,6,2,2,4), (5,6,3,6,3), (5,6,5,5,5), (5,6,6,4,0)]),
  ((6,0), [(6,0,0,0,6), (6,0,1,5,1), (6,0,2,6,6), (6,0,3,5,1), (6,0,4,2,2), (6,0,4,4,3), (6,0,6,1,4), (6,0,6,3,5)]),
  ((6,1), [(6,1,0,3,1), (6,1,1,0,2), (6,1,1,2,3), (6,1,2,1,0), (6,1,2,3,1), (6,1,3,0,2), (6,1,5,6,4), (6,1,6,5,6)]),
  ((6,2), [(6,2,0,5,2), (6,2,2,5,2), (6,2,3,2,3), (6,2,4,4,4), (6,2,5,1,5), (6,2,5,3,6), (6,2,6,0,0)]),
  ((6,3), [(6,3,0,1,3), (6,3,1,3,4), (6,3,2,0,3), (6,3,4,6,5), (6,3,5,5,0), (6,3,6,3,2)]),
  ((6,4), [(6,4,1,5,5), (6,4,3,2,4), (6,4,3,4,5), (6,4,4,1,6), (6,4,4,3,0), (6,4,5,0,1), (6,4,6,6,3)]),
  ((6,5), [(6,5,0,1,4), (6,5,0,3,5), (6,5,1,0,6), (6,5,3,6,6), (6,5,4,5,1), (6,5,5,2,2), (6,5,5,4,3)]),
  ((6,6), [(6,6,0,5,5), (6,6,1,2,0), (6,6,2,4,5), (6,6,3,1,6), (6,6,3,3,0), (6,6,4,0,1), (6,6,5,6,3)])
]

def d5_M367_pts : List Pt := (d5_M367_buckets.map Prod.snd).flatten

def d5_M367 : List (Z7Point 5) := d5_M367_pts.map ptToZ7

theorem qd5_seed367_bucketCheck : bucketCheck d5_M367_buckets = true := by decide

theorem qd5_seed367_pts_length : d5_M367_pts.length = 367 := by decide

theorem qd5_seed367_length : d5_M367.length = 367 := by decide

theorem qd5_seed367_raw_packing : RawPacking d5_M367_pts :=
  bucketCheck_sound d5_M367_buckets qd5_seed367_bucketCheck

theorem qd5_seed367_packing : Packing d5_M367 :=
  raw_to_packing qd5_seed367_raw_packing

theorem qd5_seed367_p5Z7Packing : p5Z7Packing 5 d5_M367 :=
  qd5_seed367_packing

theorem qd5_seed367_M :
    ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 367 :=
  ⟨d5_M367, qd5_seed367_packing, qd5_seed367_length⟩


-- Axiom audit for every exported theorem.
#print axioms near7_iff
#print axioms near7_symm
#print axioms near7_self
#print axioms ptToZ7_apply0
#print axioms ptToZ7_apply1
#print axioms ptToZ7_apply2
#print axioms ptToZ7_apply3
#print axioms ptToZ7_apply4
#print axioms prefCompat_refl
#print axioms prefCompat_symm
#print axioms suffixConflict_symm
#print axioms suffixConflict_self
#print axioms rawConflict_iff_near
#print axioms near_all_iff_p5
#print axioms rawConflict_iff_p5
#print axioms ptToZ7_inj
#print axioms bucketOk_key
#print axioms not_true_of_not_eq_true
#print axioms noConfList_spec
#print axioms crossCheck_spec
#print axioms pairwiseCheck_iff
#print axioms pairwiseCheck_spec
#print axioms bucketCheck_bucket
#print axioms mem_map_snd_flatten
#print axioms bucketCheck_nodup
#print axioms bucketCheck_noconflict
#print axioms bucketCheck_sound
#print axioms nodup_map_of_inj
#print axioms raw_to_packing
#print axioms qd5_seed367_bucketCheck
#print axioms qd5_seed367_pts_length
#print axioms qd5_seed367_length
#print axioms qd5_seed367_raw_packing
#print axioms qd5_seed367_packing
#print axioms qd5_seed367_p5Z7Packing
#print axioms qd5_seed367_M

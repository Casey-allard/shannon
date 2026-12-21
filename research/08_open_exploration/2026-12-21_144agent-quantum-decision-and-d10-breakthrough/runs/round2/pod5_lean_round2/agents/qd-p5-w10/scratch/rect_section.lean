
/-! ## Cartesian rectangle (factor-list) checker -/

structure QdRect where
  first : List (List Nat)
  second : List (List Nat)
deriving DecidableEq

def qdRectRows (b : QdRect) : List (List Nat) :=
  b.first.flatMap (fun a => b.second.map (fun c => a ++ c))

theorem qdConfList_append_false_left (a a' c c' : List Nat)
    (hlen : a.length = a'.length) (h : qdConfList a a' = false) :
    qdConfList (a ++ c) (a' ++ c') = false := by
  rw [qdConfList_append a a' c c' hlen, h]
  simp

theorem qdConfList_append_false_right (a a' c c' : List Nat)
    (hlen : a.length = a'.length) (h : qdConfList c c' = false) :
    qdConfList (a ++ c) (a' ++ c') = false := by
  rw [qdConfList_append a a' c c' hlen, h]
  simp

theorem qdCrossOk_rectBlock (a a' : List Nat) (C : List (List Nat))
    (hlen : a.length = a'.length) (h : qdConfList a a' = false) :
    qdCrossOk (C.map (fun c => a ++ c)) (C.map (fun c => a' ++ c)) = true := by
  unfold qdCrossOk
  apply List.all_eq_true.mpr
  intro x hx
  apply List.all_eq_true.mpr
  intro y hy
  rcases List.mem_map.mp hx with ⟨c, hc, rfl⟩
  rcases List.mem_map.mp hy with ⟨c', hc', rfl⟩
  have hf := qdConfList_append_false_left a a' c c' hlen h
  simp [hf]

theorem qdCheckRows_flatMap_nodup {α : Type} (l : List α) (f : α → List (List Nat))
    (hnd : l.Nodup)
    (hself : ∀ a ∈ l, qdCheckRows (f a) = true)
    (hcross : ∀ a ∈ l, ∀ b ∈ l, a ≠ b → qdCrossOk (f a) (f b) = true) :
    qdCheckRows (l.flatMap f) = true := by
  induction l with
  | nil => rfl
  | cons a as ih =>
      rw [List.nodup_cons] at hnd
      obtain ⟨hanot, hndas⟩ := hnd
      have hfa : qdCheckRows (f a) = true := hself a (by simp)
      have hrest : qdCheckRows (as.flatMap f) = true := by
        apply ih hndas
        · intro b hb
          exact hself b (by simp [hb])
        · intro b hb c hc hne
          exact hcross b (by simp [hb]) c (by simp [hc]) hne
      have hcr : qdCrossOk (f a) (as.flatMap f) = true := by
        rw [qdCrossOk_flatMapGen]
        apply List.all_eq_true.mpr
        intro b hb
        apply hcross a (by simp) b (by simp [hb])
        intro hab
        subst hab
        exact hanot hb
      rw [show (a :: as).flatMap f = f a ++ as.flatMap f by simp,
        qdCheckRows_append, hfa, hrest, hcr]
      rfl

theorem qdCheckRows_rectRows (b : QdRect)
    (hfirst : qdCheckRows b.first = true)
    (hsecond : qdCheckRows b.second = true)
    (hlen : ∀ a ∈ b.first, ∀ a' ∈ b.first, a.length = a'.length) :
    qdCheckRows (qdRectRows b) = true := by
  unfold qdRectRows
  apply qdCheckRows_flatMap_nodup b.first
  · exact (qdCheckRows_sound b.first hfirst).1
  · intro a ha
    rw [qdCheckRows_map_append a b.second]
    exact hsecond
  · intro a ha a' ha' hne
    have hconf := (qdCheckRows_sound b.first hfirst).2 a ha a' ha' hne
    exact qdCrossOk_rectBlock a a' b.second (hlen a ha a' ha') hconf

theorem qdCrossOk_rectRows_left (b c : QdRect)
    (hlen : ∀ a ∈ b.first, ∀ a' ∈ c.first, a.length = a'.length)
    (h : qdCrossOk b.first c.first = true) :
    qdCrossOk (qdRectRows b) (qdRectRows c) = true := by
  unfold qdCrossOk at h ⊢
  apply List.all_eq_true.mpr
  intro x hx
  apply List.all_eq_true.mpr
  intro y hy
  rcases List.mem_flatMap.mp hx with ⟨a, ha, hxa⟩
  rcases List.mem_map.mp hxa with ⟨cx, hcx, rfl⟩
  rcases List.mem_flatMap.mp hy with ⟨a', ha', hya⟩
  rcases List.mem_map.mp hya with ⟨cy, hcy, rfl⟩
  have hconf_aa' : qdConfList a a' = false :=
    qdBoolNotTrue ((List.all_eq_true.mp ((List.all_eq_true.mp h) a ha)) a' ha')
  have hf := qdConfList_append_false_left a a' cx cy (hlen a ha a' ha') hconf_aa'
  simp [hf]

theorem qdCrossOk_rectRows_right (b c : QdRect)
    (hlen : ∀ a ∈ b.first, ∀ a' ∈ c.first, a.length = a'.length)
    (h : qdCrossOk b.second c.second = true) :
    qdCrossOk (qdRectRows b) (qdRectRows c) = true := by
  unfold qdCrossOk at h ⊢
  apply List.all_eq_true.mpr
  intro x hx
  apply List.all_eq_true.mpr
  intro y hy
  rcases List.mem_flatMap.mp hx with ⟨a, ha, hxa⟩
  rcases List.mem_map.mp hxa with ⟨cx, hcx, rfl⟩
  rcases List.mem_flatMap.mp hy with ⟨a', ha', hya⟩
  rcases List.mem_map.mp hya with ⟨cy, hcy, rfl⟩
  have hconf_cc' : qdConfList cx cy = false :=
    qdBoolNotTrue ((List.all_eq_true.mp ((List.all_eq_true.mp h) cx hcx)) cy hcy)
  have hf := qdConfList_append_false_right a a' cx cy (hlen a ha a' ha') hconf_cc'
  simp [hf]

def qdRectPairwise : List QdRect → Bool
  | [] => true
  | b :: rest =>
      rest.all (fun c => qdCrossOk b.first c.first || qdCrossOk b.second c.second) &&
      qdRectPairwise rest

theorem qdRectSep_symm (b c : QdRect) :
    (qdCrossOk b.first c.first || qdCrossOk b.second c.second) =
      (qdCrossOk c.first b.first || qdCrossOk c.second b.second) := by
  rw [qdCrossOk_symm b.first c.first, qdCrossOk_symm b.second c.second]

theorem qdRectPairwise_spec (rs : List QdRect)
    (h : qdRectPairwise rs = true) :
    ∀ b ∈ rs, ∀ c ∈ rs, b ≠ c →
      (qdCrossOk b.first c.first || qdCrossOk b.second c.second) = true := by
  induction rs with
  | nil =>
      intro b hb
      cases hb
  | cons a as ih =>
      unfold qdRectPairwise at h
      rw [Bool.and_eq_true, List.all_eq_true] at h
      obtain ⟨hsep, hprest⟩ := h
      intro b hb c hc hne
      rcases List.mem_cons.mp hb with rfl | hb'
      · rcases List.mem_cons.mp hc with rfl | hc'
        · exact absurd rfl hne
        · exact hsep c hc'
      · rcases List.mem_cons.mp hc with rfl | hc'
        · rw [qdRectSep_symm b a]
          exact hsep b hb'
        · exact ih hprest b hb' c hc' hne

def qdRectShape (d k : Nat) (b : QdRect) : Bool :=
  b.first.all (fun a => decide (a.length = k) &&
      a.all (fun x => decide (x < 7))) &&
  b.second.all (fun c => decide (c.length = d - k) &&
      c.all (fun x => decide (x < 7)))

theorem qdRectShape_spec (d k : Nat) (b : QdRect) (h : qdRectShape d k b = true) :
    (∀ a ∈ b.first, a.length = k ∧ ∀ x ∈ a, x < 7) ∧
    (∀ c ∈ b.second, c.length = d - k ∧ ∀ x ∈ c, x < 7) := by
  unfold qdRectShape at h
  rw [Bool.and_eq_true] at h
  obtain ⟨hf, hs⟩ := h
  constructor
  · intro a ha
    have ha' := (List.all_eq_true.mp hf) a ha
    rw [Bool.and_eq_true] at ha'
    exact ⟨of_decide_eq_true ha'.1,
      fun x hx => of_decide_eq_true ((List.all_eq_true.mp ha'.2) x hx)⟩
  · intro c hc
    have hc' := (List.all_eq_true.mp hs) c hc
    rw [Bool.and_eq_true] at hc'
    exact ⟨of_decide_eq_true hc'.1,
      fun x hx => of_decide_eq_true ((List.all_eq_true.mp hc'.2) x hx)⟩

def qdCheckRects (d k : Nat) (rs : List QdRect) : Bool :=
  decide (k ≤ d) &&
  decide (rs.Nodup) &&
  rs.all (fun b => qdRectShape d k b && qdCheckRows b.first && qdCheckRows b.second) &&
  qdRectPairwise rs

theorem qdCheckRects_sound (d k : Nat) (rs : List QdRect)
    (h : qdCheckRects d k rs = true) :
    ∃ S : List (Z7Point d),
      p5Z7Packing d S ∧ S.length = (rs.flatMap qdRectRows).length := by
  unfold qdCheckRects at h
  simp only [Bool.and_eq_true] at h
  obtain ⟨⟨⟨hkle, hnd⟩, hall⟩, hpairs⟩ := h
  have hkd : k ≤ d := of_decide_eq_true hkle
  have hnd' : rs.Nodup := of_decide_eq_true hnd
  have hshape : ∀ b ∈ rs,
      qdRectShape d k b = true ∧ qdCheckRows b.first = true ∧
        qdCheckRows b.second = true := by
    intro b hb
    have hb' := (List.all_eq_true.mp hall) b hb
    simp only [Bool.and_eq_true] at hb'
    obtain ⟨⟨hs, hf⟩, hsec⟩ := hb'
    exact ⟨hs, hf, hsec⟩
  have hlen_of : ∀ b ∈ rs, ∀ a ∈ b.first, a.length = k := by
    intro b hb a ha
    exact (qdRectShape_spec d k b (hshape b hb).1).1 a ha |>.1
  have hrect_self : ∀ b ∈ rs, qdCheckRows (qdRectRows b) = true := by
    intro b hb
    obtain ⟨hs, hf, hsec⟩ := hshape b hb
    apply qdCheckRows_rectRows b hf hsec
    intro a ha a' ha'
    rw [hlen_of b hb a ha, hlen_of b hb a' ha']
  have hcross_free : ∀ b ∈ rs, ∀ c ∈ rs, b ≠ c →
      qdCrossOk (qdRectRows b) (qdRectRows c) = true := by
    intro b hb c hc hne
    have hs := qdRectPairwise_spec rs hpairs b hb c hc hne
    have hlen : ∀ a ∈ b.first, ∀ a' ∈ c.first, a.length = a'.length := by
      intro a ha a' ha'
      rw [hlen_of b hb a ha, hlen_of c hc a' ha']
    cases hff : qdCrossOk b.first c.first with
    | true => exact qdCrossOk_rectRows_left b c hlen hff
    | false =>
        have hss : qdCrossOk b.second c.second = true := by
          have hh := hs
          rw [hff] at hh
          simpa using hh
        exact qdCrossOk_rectRows_right b c hlen hss
  have hrows : qdCheckRows (rs.flatMap qdRectRows) = true :=
    qdCheckRows_flatMap_nodup rs qdRectRows hnd' hrect_self hcross_free
  have hprops : ∀ r ∈ rs.flatMap qdRectRows, r.length = d ∧ ∀ x ∈ r, x < 7 := by
    intro r hr
    rcases List.mem_flatMap.mp hr with ⟨b, hb, hrb⟩
    rcases List.mem_flatMap.mp hrb with ⟨a, ha, hra⟩
    rcases List.mem_map.mp hra with ⟨c, hc, rfl⟩
    obtain ⟨hfspec, hsspec⟩ := qdRectShape_spec d k b (hshape b hb).1
    obtain ⟨halen, hab⟩ := hfspec a ha
    obtain ⟨hclen, hcb⟩ := hsspec c hc
    constructor
    · simp only [List.length_append, halen, hclen]
      omega
    · intro x hx
      rcases List.mem_append.mp hx with hx1 | hx2
      · exact hab x hx1
      · exact hcb x hx2
  exact qdRows_to_packing d (rs.flatMap qdRectRows) hrows hprops

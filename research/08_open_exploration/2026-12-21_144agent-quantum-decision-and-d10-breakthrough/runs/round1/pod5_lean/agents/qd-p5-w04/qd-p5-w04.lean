import Init
import Init.Omega

set_option maxRecDepth 1000000
set_option maxHeartbeats 0

namespace Pod5

/-! ## Canonical Z_7^d packing definitions (same interface as prior Pod 5 work) -/

/-- Cyclic distance on `Z/n`. -/
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

/-- Discrete `Z_7^d` points. -/
def Z7Point (d : Nat) := Fin d → Fin 7

/-- Two discrete points conflict if every coordinate is cyclically within 2. -/
def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

/-- A cyclic-L-infinity packing in `Z_7^d`. -/
def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

/-- A canonical `Fin 7` element from a natural number. -/
def z7 (a : Nat) : Fin 7 := ⟨a % 7, Nat.mod_lt a (by decide)⟩

/-! ## Fast integer conflict test and its finite correctness lemma -/

/-- Fast cyclic-close test on values known to lie in `0..6`. -/
def close (a b : Nat) : Bool :=
  a == b || a + 1 == b || b + 1 == a || (a == 0 && b == 6) || (a == 6 && b == 0)

/-- Absolute-difference formulation of cyclic closeness (symmetric by construction). -/
def natAbs (a b : Nat) : Nat := if a ≥ b then a - b else b - a

def CClose (a b : Nat) : Prop := natAbs a b ≤ 1 ∨ natAbs a b = 6

theorem natAbs_symm (a b : Nat) : natAbs a b = natAbs b a := by
  unfold natAbs
  split <;> split <;> omega

theorem CClose_symm (a b : Nat) : CClose a b ↔ CClose b a := by
  unfold CClose
  rw [natAbs_symm a b]

theorem CClose_refl (a : Nat) : CClose a a := by
  unfold CClose natAbs
  simp

theorem close_true_iff (a b : Nat) : close a b = true ↔
    ((((a = b ∨ a + 1 = b) ∨ b + 1 = a) ∨ a = 0 ∧ b = 6) ∨ a = 6 ∧ b = 0) := by
  unfold close
  simp [Bool.or_eq_true, beq_iff_eq]

theorem close_symm_bool (a b : Nat) : close a b = close b a := by
  apply Bool.eq_iff_iff.mpr
  rw [close_true_iff, close_true_iff]
  constructor <;> intro h <;> rcases h with (h | h | h | h) <;> omega

theorem close_fin_CClose (a b : Fin 7) :
    close a.val b.val = true ↔ CClose a.val b.val := by
  unfold CClose natAbs
  revert a b
  decide

theorem close_iff_CClose {a b : Nat} (ha : a < 7) (hb : b < 7) :
    close a b = true ↔ CClose a b := by
  have h := close_fin_CClose ⟨a, ha⟩ ⟨b, hb⟩
  simpa using h

theorem CClose_fin_cyc (a b : Fin 7) :
    CClose a.val b.val ↔ p5Cyc 7 a.val b.val < 2 := by
  unfold CClose natAbs p5Cyc
  revert a b
  decide

theorem CClose_iff_cyc {a b : Nat} (ha : a < 7) (hb : b < 7) :
    CClose a b ↔ p5Cyc 7 a b < 2 := by
  have h := CClose_fin_cyc ⟨a, ha⟩ ⟨b, hb⟩
  simpa using h

theorem p5Cyc_self (n a : Nat) (hn : 0 < n) : p5Cyc n a a < 2 := by
  unfold p5Cyc
  have h1 : a + n - a = n := by omega
  rw [h1, Nat.mod_self]
  simp

/-! ## Coordinate vectors, indexed by their number of coordinates -/

/-- `CV n` is a vector of `n` natural coordinates; the head is the highest
coordinate, the tail holds the lower coordinates. -/
inductive CV : Nat → Type
  | nil : CV 0
  | cons : {n : Nat} → Nat → CV n → CV (n + 1)

/-- Componentwise cyclic-close relation on coordinate vectors. -/
def CV.close : {n : Nat} → CV n → CV n → Prop
  | 0, .nil, .nil => True
  | _ + 1, .cons a x, .cons b y => CClose a b ∧ CV.close x y

theorem CV.close_self : {n : Nat} → (x : CV n) → CV.close x x
  | 0, .nil => trivial
  | _ + 1, .cons a x => ⟨CClose_refl a, CV.close_self x⟩

theorem CV.close_symm : {n : Nat} → (x y : CV n) → (CV.close x y ↔ CV.close y x)
  | 0, .nil, .nil => Iff.rfl
  | _ + 1, .cons a x, .cons b y => by
      constructor
      · intro h
        exact ⟨(CClose_symm a b).mp h.1, (CV.close_symm x y).mp h.2⟩
      · intro h
        exact ⟨(CClose_symm a b).mpr h.1, (CV.close_symm x y).mpr h.2⟩

/-- Read coordinate `i` of a vector (higher coordinates are the outer conses). -/
def cvGet : {n : Nat} → CV n → Fin n → Nat
  | 0, .nil, i => Fin.elim0 i
  | _ + 1, .cons a x, i =>
      Fin.cases (motive := fun _ => Nat) a (fun j => cvGet x j) i

/-- Prop: every coordinate of a vector lies in `0..6`. -/
def CVBound : {n : Nat} → CV n → Prop
  | 0, .nil => True
  | _ + 1, .cons a x => a < 7 ∧ CVBound x

theorem cvGet_lt : {n : Nat} → (x : CV n) → CVBound x → ∀ i : Fin n, cvGet x i < 7
  | 0, .nil, _, i => Fin.elim0 i
  | _ + 1, .cons a x, hb, i =>
      Fin.cases (motive := fun i => cvGet (CV.cons a x) i < 7)
        hb.1 (fun j => cvGet_lt x hb.2 j) i

/-- The `Z_7^n` point represented by a bounded vector. -/
def cvToPoint : {n : Nat} → CV n → Z7Point n
  | _, x => fun i => z7 (cvGet x i)

theorem cvClose_iff_get : {n : Nat} → (x y : CV n) →
    (CV.close x y ↔ ∀ i : Fin n, CClose (cvGet x i) (cvGet y i))
  | 0, .nil, .nil => by
      constructor
      · intro _ i; exact Fin.elim0 i
      · intro _; trivial
  | k + 1, .cons a x, .cons b y => by
      constructor
      · intro h i
        refine Fin.cases (motive := fun i => CClose (cvGet (CV.cons a x) i) (cvGet (CV.cons b y) i)) ?_ ?_ i
        · exact h.1
        · intro j
          exact (cvClose_iff_get x y).mp h.2 j
      · intro h
        constructor
        · have h0 := h 0
          simpa [cvGet] using h0
        · apply (cvClose_iff_get x y).mpr
          intro j
          have hj := h j.succ
          simpa [cvGet] using hj

theorem cvClose_iff_point {n : Nat} (x y : CV n) (hx : CVBound x) (hy : CVBound y) :
    CV.close x y ↔ p5Z7Conflict n (cvToPoint x) (cvToPoint y) := by
  rw [cvClose_iff_get]
  constructor
  · intro h i
    have hltx : cvGet x i < 7 := cvGet_lt x hx i
    have hlty : cvGet y i < 7 := cvGet_lt y hy i
    have hcyc : p5Cyc 7 (cvGet x i) (cvGet y i) < 2 :=
      (CClose_iff_cyc hltx hlty).mp (h i)
    have hxm : (cvGet x i) % 7 = cvGet x i := Nat.mod_eq_of_lt hltx
    have hym : (cvGet y i) % 7 = cvGet y i := Nat.mod_eq_of_lt hlty
    simpa [p5Z7Conflict, cvToPoint, z7, hxm, hym] using hcyc
  · intro h i
    have hltx : cvGet x i < 7 := cvGet_lt x hx i
    have hlty : cvGet y i < 7 := cvGet_lt y hy i
    have hxm : (cvGet x i) % 7 = cvGet x i := Nat.mod_eq_of_lt hltx
    have hym : (cvGet y i) % 7 = cvGet y i := Nat.mod_eq_of_lt hlty
    have hcyc : p5Cyc 7 (cvGet x i) (cvGet y i) < 2 := by
      have hi := h i
      simpa [p5Z7Conflict, cvToPoint, z7, hxm, hym] using hi
    exact (CClose_iff_cyc hltx hlty).mpr hcyc

theorem cv_eq_of_toPoint_eq : {n : Nat} → (x y : CV n) →
    CVBound x → CVBound y → cvToPoint x = cvToPoint y → x = y := by
  intro n
  induction n with
  | zero =>
      intro x y _ _ _
      cases x
      cases y
      rfl
  | succ k ih =>
      intro x y hx hy heq
      cases x with
      | cons a xs =>
        cases y with
        | cons b ys =>
          have hval : ∀ i : Fin (k + 1),
              (cvToPoint (CV.cons a xs) i).val = (cvToPoint (CV.cons b ys) i).val := by
            intro i
            rw [heq]
          have h0 := hval 0
          have ha : a = b := by
            have hxm : a % 7 = a := Nat.mod_eq_of_lt hx.1
            have hym : b % 7 = b := Nat.mod_eq_of_lt hy.1
            simpa [cvToPoint, z7, cvGet, hxm, hym] using h0
          subst ha
          have hrest : cvToPoint xs = cvToPoint ys := by
            funext j
            apply Fin.ext
            have hj := hval j.succ
            have hxlt : cvGet xs j < 7 := cvGet_lt xs hx.2 j
            have hylt : cvGet ys j < 7 := cvGet_lt ys hy.2 j
            have hxm : (cvGet xs j) % 7 = cvGet xs j := Nat.mod_eq_of_lt hxlt
            have hym : (cvGet ys j) % 7 = cvGet ys j := Nat.mod_eq_of_lt hylt
            simpa [cvToPoint, z7, cvGet, hxm, hym] using hj
          have hxy := ih xs ys hx.2 hy.2 hrest
          subst hxy
          rfl

/-! ## Packing predicate and list lemmas -/

def PackCV {n : Nat} (l : List (CV n)) : Prop :=
  l.Nodup ∧ ∀ x ∈ l, ∀ y ∈ l, x ≠ y → ¬ CV.close x y

theorem pack_nil {n : Nat} : PackCV ([] : List (CV n)) :=
  ⟨List.nodup_nil, by intro x hx; cases hx⟩

theorem pack_append {n : Nat} {l1 l2 : List (CV n)}
    (h1 : PackCV l1) (h2 : PackCV l2)
    (hc : ∀ x ∈ l1, ∀ y ∈ l2, ¬ CV.close x y) : PackCV (l1 ++ l2) := by
  obtain ⟨hnd1, hpw1⟩ := h1
  obtain ⟨hnd2, hpw2⟩ := h2
  constructor
  · rw [List.nodup_append]
    refine ⟨hnd1, hnd2, ?_⟩
    intro a ha b hb heq
    subst heq
    exact hc a ha a hb (CV.close_self a)
  · intro a ha b hb hne hcl
    rw [List.mem_append] at ha hb
    rcases ha with ha | ha <;> rcases hb with hb | hb
    · exact hpw1 a ha b hb hne hcl
    · exact hc a ha b hb hcl
    · exact hc b hb a ha ((CV.close_symm a b).mp hcl)
    · exact hpw2 a ha b hb hne hcl

theorem nodup_map_of_inj_on {α β : Type} {f : α → β} {l : List α}
    (hinj : ∀ a ∈ l, ∀ b ∈ l, f a = f b → a = b) (hnd : l.Nodup) :
    (l.map f).Nodup := by
  induction l with
  | nil => exact List.nodup_nil
  | cons x xs ih =>
      rw [List.nodup_cons] at hnd
      obtain ⟨hxnot, hxs⟩ := hnd
      rw [List.map_cons, List.nodup_cons]
      refine ⟨?_, ih (fun a ha b hb => hinj a (by simp [ha]) b (by simp [hb])) hxs⟩
      intro hmem
      obtain ⟨y, hy, hyeq⟩ := List.mem_map.mp hmem
      have hyx : y = x := hinj y (by simp [hy]) x (by simp) hyeq
      subst hyx
      exact hxnot hy

theorem pack_map_cons {n : Nat} (v : Nat) {l : List (CV n)} (h : PackCV l) :
    PackCV (l.map (CV.cons v)) := by
  obtain ⟨hnd, hpw⟩ := h
  constructor
  · apply nodup_map_of_inj_on (l := l) (f := fun x => CV.cons v x)
    · intro a ha b hb heq
      cases heq
      rfl
    · exact hnd
  · intro a ha b hb hne hcl
    obtain ⟨x, hx, rfl⟩ := List.mem_map.mp ha
    obtain ⟨y, hy, rfl⟩ := List.mem_map.mp hb
    have hxy : x ≠ y := by
      intro hxy
      subst hxy
      exact hne rfl
    exact hpw x hx y hy hxy hcl.2


/-! ## Fast leaf checks and their specifications -/

def okPairs : List Nat → Bool
  | [] => true
  | x :: xs => xs.all (fun y => !close x y) && okPairs xs

def okCrossLeaf : List Nat → List Nat → Bool
  | [], _ => true
  | x :: xs, ys => ys.all (fun y => !close x y) && okCrossLeaf xs ys

theorem bool_and_left {a b : Bool} (h : (a && b) = true) : a = true := by
  cases a <;> simp_all

theorem bool_and_right {a b : Bool} (h : (a && b) = true) : b = true := by
  cases a <;> simp_all

theorem bool_not_true {b : Bool} (h : (!b) = true) : b = false := by
  cases b <;> simp_all

theorem okPairs_spec : ∀ xs : List Nat, okPairs xs = true →
    xs.Nodup ∧ ∀ a ∈ xs, ∀ b ∈ xs, a ≠ b → close a b = false := by
  intro xs
  induction xs with
  | nil =>
      intro _
      exact ⟨List.nodup_nil, by intro a ha; cases ha⟩
  | cons x xs ih =>
      intro h
      simp only [okPairs] at h
      have h1 : xs.all (fun y => !close x y) = true := bool_and_left h
      have h2 : okPairs xs = true := bool_and_right h
      obtain ⟨hnd, hpw⟩ := ih h2
      have hxall : ∀ y ∈ xs, close x y = false := by
        intro y hy
        have hy' := (List.all_eq_true.mp h1) y hy
        exact bool_not_true hy'
      have hxnot : x ∉ xs := by
        intro hmem
        have hc := hxall x hmem
        rw [show close x x = true from by unfold close; simp] at hc
        exact Bool.noConfusion hc
      refine ⟨List.nodup_cons.mpr ⟨hxnot, hnd⟩, ?_⟩
      intro a ha b hb hne
      rcases List.mem_cons.mp ha with rfl | ha'
      · rcases List.mem_cons.mp hb with rfl | hb'
        · exact absurd rfl hne
        · exact hxall b hb'
      · rcases List.mem_cons.mp hb with rfl | hb'
        · rw [close_symm_bool]
          exact hxall a ha'
        · exact hpw a ha' b hb' hne

theorem okCrossLeaf_spec : ∀ xs ys : List Nat, okCrossLeaf xs ys = true →
    ∀ a ∈ xs, ∀ b ∈ ys, close a b = false := by
  intro xs
  induction xs with
  | nil =>
      intro ys _ a ha
      cases ha
  | cons x xs ih =>
      intro ys h a ha b hb
      simp only [okCrossLeaf] at h
      have h1 : ys.all (fun y => !close x y) = true := bool_and_left h
      have h2 : okCrossLeaf xs ys = true := bool_and_right h
      rcases List.mem_cons.mp ha with rfl | ha'
      · have hy := (List.all_eq_true.mp h1) b hb
        exact bool_not_true hy
      · exact ih ys h2 a ha' b hb

/-! ## Depth-indexed spatial-bucket trees and their semantics -/

abbrev T0 := List Nat
abbrev T1 := List (Nat × T0)
abbrev T2 := List (Nat × T1)
abbrev T3 := List (Nat × T2)
abbrev T4 := List (Nat × T3)
abbrev T5 := List (Nat × T4)

/-- Semantic points of a depth-0 leaf bucket (suffix coordinate values). -/
def pts0 (xs : T0) : List (CV 1) := xs.map (fun s => CV.cons s CV.nil)

/-- Lift a family of semantic point lists by prepending a higher coordinate. -/
def lift {α : Type} {k : Nat} (pa : α → List (CV k)) (xs : List (Nat × α)) :
    List (CV (k + 1)) :=
  xs.flatMap (fun p => (pa p.2).map (fun vec => CV.cons p.1 vec))

def pts1 : T1 → List (CV 2) := lift pts0
def pts2 : T2 → List (CV 3) := lift pts1
def pts3 : T3 → List (CV 4) := lift pts2
def pts4 : T4 → List (CV 5) := lift pts3
def pts5 : T5 → List (CV 6) := lift pts4

theorem mem_lift {α : Type} {k : Nat} (pa : α → List (CV k))
    (xs : List (Nat × α)) (z : CV (k + 1)) :
    z ∈ lift pa xs ↔ ∃ p ∈ xs, ∃ u ∈ pa p.2, z = CV.cons p.1 u := by
  unfold lift
  rw [List.mem_flatMap]
  constructor
  · rintro ⟨p, hp, hz⟩
    rw [List.mem_map] at hz
    obtain ⟨u, hu, huz⟩ := hz
    exact ⟨p, hp, u, hu, huz.symm⟩
  · rintro ⟨p, hp, u, hu, rfl⟩
    exact ⟨p, hp, List.mem_map.mpr ⟨u, hu, rfl⟩⟩

/-! ## Well-formedness (bounded values and distinct child keys) -/

def AllLt7 (xs : List Nat) : Prop := ∀ x ∈ xs, x < 7

/-- All first components in a list of (key, child) pairs are distinct. -/
def KeysNodup {α : Type} : List (Nat × α) → Prop
  | [] => True
  | (k, _) :: rest => (∀ p ∈ rest, p.1 ≠ k) ∧ KeysNodup rest

def keysNodupB {α : Type} : List (Nat × α) → Bool
  | [] => true
  | (k, _) :: rest => rest.all (fun p => decide (p.1 ≠ k)) && keysNodupB rest

theorem keysNodupB_sound {α : Type} : ∀ xs : List (Nat × α),
    keysNodupB xs = true → KeysNodup xs := by
  intro xs
  induction xs with
  | nil => intro _; trivial
  | cons pair rest ih =>
      obtain ⟨k, t⟩ := pair
      intro h
      simp only [keysNodupB] at h
      have h1 : rest.all (fun p => decide (p.1 ≠ k)) = true := bool_and_left h
      have h2 : keysNodupB rest = true := bool_and_right h
      refine ⟨?_, ih h2⟩
      intro p hp
      exact of_decide_eq_true ((List.all_eq_true.mp h1) p hp)

def WF0 (xs : T0) : Prop := AllLt7 xs
def WF1 (xs : T1) : Prop := KeysNodup xs ∧ ∀ p ∈ xs, p.1 < 7 ∧ WF0 p.2
def WF2 (xs : T2) : Prop := KeysNodup xs ∧ ∀ p ∈ xs, p.1 < 7 ∧ WF1 p.2
def WF3 (xs : T3) : Prop := KeysNodup xs ∧ ∀ p ∈ xs, p.1 < 7 ∧ WF2 p.2
def WF4 (xs : T4) : Prop := KeysNodup xs ∧ ∀ p ∈ xs, p.1 < 7 ∧ WF3 p.2
def WF5 (xs : T5) : Prop := KeysNodup xs ∧ ∀ p ∈ xs, p.1 < 7 ∧ WF4 p.2

def allLt7B : List Nat → Bool
  | [] => true
  | x :: xs => decide (x < 7) && allLt7B xs

def WFb0 (xs : T0) : Bool := allLt7B xs
def WFb1 (xs : T1) : Bool :=
  keysNodupB xs && xs.all (fun p => decide (p.1 < 7) && WFb0 p.2)
def WFb2 (xs : T2) : Bool :=
  keysNodupB xs && xs.all (fun p => decide (p.1 < 7) && WFb1 p.2)
def WFb3 (xs : T3) : Bool :=
  keysNodupB xs && xs.all (fun p => decide (p.1 < 7) && WFb2 p.2)
def WFb4 (xs : T4) : Bool :=
  keysNodupB xs && xs.all (fun p => decide (p.1 < 7) && WFb3 p.2)
def WFb5 (xs : T5) : Bool :=
  keysNodupB xs && xs.all (fun p => decide (p.1 < 7) && WFb4 p.2)

theorem allLt7B_sound : ∀ xs : List Nat, allLt7B xs = true → AllLt7 xs := by
  intro xs
  induction xs with
  | nil => intro _ x hx; cases hx
  | cons x xs ih =>
      intro h y hy
      simp only [allLt7B] at h
      have h1 : decide (x < 7) = true := bool_and_left h
      have h2 : allLt7B xs = true := bool_and_right h
      rcases List.mem_cons.mp hy with rfl | hy'
      · exact of_decide_eq_true h1
      · exact ih h2 y hy'

theorem WFb0_sound {xs : T0} (h : WFb0 xs = true) : WF0 xs :=
  allLt7B_sound xs h

theorem WFb1_sound {xs : T1} (h : WFb1 xs = true) : WF1 xs := by
  unfold WFb1 at h
  have h1 := bool_and_left h
  have h2 := bool_and_right h
  refine ⟨keysNodupB_sound xs h1, ?_⟩
  intro p hp
  have hp' := (List.all_eq_true.mp h2) p hp
  refine ⟨of_decide_eq_true (bool_and_left hp'), WFb0_sound (bool_and_right hp')⟩

theorem WFb2_sound {xs : T2} (h : WFb2 xs = true) : WF2 xs := by
  unfold WFb2 at h
  have h1 := bool_and_left h
  have h2 := bool_and_right h
  refine ⟨keysNodupB_sound xs h1, ?_⟩
  intro p hp
  have hp' := (List.all_eq_true.mp h2) p hp
  refine ⟨of_decide_eq_true (bool_and_left hp'), WFb1_sound (bool_and_right hp')⟩

theorem WFb3_sound {xs : T3} (h : WFb3 xs = true) : WF3 xs := by
  unfold WFb3 at h
  have h1 := bool_and_left h
  have h2 := bool_and_right h
  refine ⟨keysNodupB_sound xs h1, ?_⟩
  intro p hp
  have hp' := (List.all_eq_true.mp h2) p hp
  refine ⟨of_decide_eq_true (bool_and_left hp'), WFb2_sound (bool_and_right hp')⟩

theorem WFb4_sound {xs : T4} (h : WFb4 xs = true) : WF4 xs := by
  unfold WFb4 at h
  have h1 := bool_and_left h
  have h2 := bool_and_right h
  refine ⟨keysNodupB_sound xs h1, ?_⟩
  intro p hp
  have hp' := (List.all_eq_true.mp h2) p hp
  refine ⟨of_decide_eq_true (bool_and_left hp'), WFb3_sound (bool_and_right hp')⟩

theorem WFb5_sound {xs : T5} (h : WFb5 xs = true) : WF5 xs := by
  unfold WFb5 at h
  have h1 := bool_and_left h
  have h2 := bool_and_right h
  refine ⟨keysNodupB_sound xs h1, ?_⟩
  intro p hp
  have hp' := (List.all_eq_true.mp h2) p hp
  refine ⟨of_decide_eq_true (bool_and_left hp'), WFb4_sound (bool_and_right hp')⟩

/-! ## O(M) spatial-bucket checkers, one specialized pair per depth -/

def checkW0 (xs : T0) : Bool := okPairs xs
def checkC0 (xs ys : T0) : Bool := okCrossLeaf xs ys

def crossOne1 (v : Nat) (t : T0) : T1 -> Bool
  | [] => true
  | (w, u) :: rest => (if close v w then checkC0 t u else true) && crossOne1 v t rest

def withinChildren1 : T1 -> Bool
  | [] => true
  | (v, t) :: rest => checkW0 t && crossOne1 v t rest && withinChildren1 rest

def checkW1 (xs : T1) : Bool := withinChildren1 xs

def crossTwo1 : T1 -> T1 -> Bool
  | [], _ => true
  | (v, t) :: cs, ds => crossOne1 v t ds && crossTwo1 cs ds

def checkC1 (xs ys : T1) : Bool := crossTwo1 xs ys

def crossOne2 (v : Nat) (t : T1) : T2 -> Bool
  | [] => true
  | (w, u) :: rest => (if close v w then checkC1 t u else true) && crossOne2 v t rest

def withinChildren2 : T2 -> Bool
  | [] => true
  | (v, t) :: rest => checkW1 t && crossOne2 v t rest && withinChildren2 rest

def checkW2 (xs : T2) : Bool := withinChildren2 xs

def crossTwo2 : T2 -> T2 -> Bool
  | [], _ => true
  | (v, t) :: cs, ds => crossOne2 v t ds && crossTwo2 cs ds

def checkC2 (xs ys : T2) : Bool := crossTwo2 xs ys

def crossOne3 (v : Nat) (t : T2) : T3 -> Bool
  | [] => true
  | (w, u) :: rest => (if close v w then checkC2 t u else true) && crossOne3 v t rest

def withinChildren3 : T3 -> Bool
  | [] => true
  | (v, t) :: rest => checkW2 t && crossOne3 v t rest && withinChildren3 rest

def checkW3 (xs : T3) : Bool := withinChildren3 xs

def crossTwo3 : T3 -> T3 -> Bool
  | [], _ => true
  | (v, t) :: cs, ds => crossOne3 v t ds && crossTwo3 cs ds

def checkC3 (xs ys : T3) : Bool := crossTwo3 xs ys

def crossOne4 (v : Nat) (t : T3) : T4 -> Bool
  | [] => true
  | (w, u) :: rest => (if close v w then checkC3 t u else true) && crossOne4 v t rest

def withinChildren4 : T4 -> Bool
  | [] => true
  | (v, t) :: rest => checkW3 t && crossOne4 v t rest && withinChildren4 rest

def checkW4 (xs : T4) : Bool := withinChildren4 xs

def crossTwo4 : T4 -> T4 -> Bool
  | [], _ => true
  | (v, t) :: cs, ds => crossOne4 v t ds && crossTwo4 cs ds

def checkC4 (xs ys : T4) : Bool := crossTwo4 xs ys

def crossOne5 (v : Nat) (t : T4) : T5 -> Bool
  | [] => true
  | (w, u) :: rest => (if close v w then checkC4 t u else true) && crossOne5 v t rest

def withinChildren5 : T5 -> Bool
  | [] => true
  | (v, t) :: rest => checkW4 t && crossOne5 v t rest && withinChildren5 rest

def checkW5 (xs : T5) : Bool := withinChildren5 xs

def crossTwo5 : T5 -> T5 -> Bool
  | [], _ => true
  | (v, t) :: cs, ds => crossOne5 v t ds && crossTwo5 cs ds

def checkC5 (xs ys : T5) : Bool := crossTwo5 xs ys


/-! ## Soundness of the checkers -/

theorem checkW0_sound {xs : T0} (hwf : WF0 xs) (h : checkW0 xs = true) :
    PackCV (pts0 xs) := by
  obtain ⟨hnd, hpw⟩ := okPairs_spec xs h
  constructor
  · apply nodup_map_of_inj_on (l := xs) (f := fun s => CV.cons s CV.nil)
    · intro a ha b hb heq
      cases heq
      rfl
    · exact hnd
  · intro x hx y hy hne hcl
    obtain ⟨a, ha, rfl⟩ := List.mem_map.mp hx
    obtain ⟨b, hb, rfl⟩ := List.mem_map.mp hy
    have hab : a ≠ b := by
      intro hab
      subst hab
      exact hne rfl
    have hclb : close a b = false := hpw a ha b hb hab
    have ha7 : a < 7 := hwf a ha
    have hb7 : b < 7 := hwf b hb
    have hC : CClose a b := hcl.1
    have ht : close a b = true := (close_iff_CClose ha7 hb7).mpr hC
    rw [hclb] at ht
    exact Bool.noConfusion ht

theorem checkC0_sound {xs ys : T0} (hwx : WF0 xs) (hwy : WF0 ys)
    (h : checkC0 xs ys = true) :
    ∀ x ∈ pts0 xs, ∀ y ∈ pts0 ys, ¬ CV.close x y := by
  intro x hx y hy hcl
  obtain ⟨a, ha, rfl⟩ := List.mem_map.mp hx
  obtain ⟨b, hb, rfl⟩ := List.mem_map.mp hy
  have hclb : close a b = false := okCrossLeaf_spec xs ys h a ha b hb
  have ha7 : a < 7 := hwx a ha
  have hb7 : b < 7 := hwy b hb
  have hC : CClose a b := hcl.1
  have ht : close a b = true := (close_iff_CClose ha7 hb7).mpr hC
  rw [hclb] at ht
  exact Bool.noConfusion ht

theorem crossOne1_sound : ∀ (v : Nat) (t : T0) (rest : T1),
    v < 7 → WF0 t → WF1 rest →
    crossOne1 v t rest = true →
    ∀ q ∈ rest, CClose v q.1 →
      ∀ u ∈ pts0 t, ∀ w ∈ pts0 q.2, ¬ CV.close u w := by
  intro v t rest hv hwt hwrest hcheck
  induction rest with
  | nil =>
      intro q hq
      cases hq
  | cons pair rest' ih =>
      obtain ⟨w0, u0⟩ := pair
      simp only [crossOne1] at hcheck
      have hfirst : (if close v w0 then checkC0 t u0 else true) = true := bool_and_left hcheck
      have htail : crossOne1 v t rest' = true := bool_and_right hcheck
      have hw0 : w0 < 7 ∧ WF0 u0 := hwrest.2 (w0, u0) (by simp)
      have hwf_rest : WF1 rest' := by
        refine ⟨hwrest.1.2, ?_⟩
        intro p hp
        exact hwrest.2 p (by simp [hp])
      intro q hq hC u hu w hw
      rcases List.mem_cons.mp hq with hqeq | hq'
      · cases hqeq
        have hcw : close v w0 = true := (close_iff_CClose hv hw0.1).mpr hC
        rw [hcw] at hfirst
        have hcc : checkC0 t u0 = true := by simpa using hfirst
        exact checkC0_sound hwt hw0.2 hcc u hu w hw
      · exact ih hwf_rest htail q hq' hC u hu w hw

theorem withinChildren1_sound : ∀ xs : T1,
    WF1 xs → withinChildren1 xs = true → PackCV (pts1 xs) := by
  intro xs
  induction xs with
  | nil =>
      intro _ _
      exact pack_nil
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro hwf hcheck
      simp only [withinChildren1] at hcheck
      have h12 := bool_and_left hcheck
      have hrest : withinChildren1 rest = true := bool_and_right hcheck
      have htcheck : checkW0 t = true := bool_and_left h12
      have hcrossOne : crossOne1 v t rest = true := bool_and_right h12
      have hv : v < 7 := (hwf.2 (v, t) (by simp)).1
      have hwt : WF0 t := (hwf.2 (v, t) (by simp)).2
      have hwf_rest : WF1 rest := by
        refine ⟨hwf.1.2, ?_⟩
        intro p hp
        exact hwf.2 p (by simp [hp])
      have hpack_t : PackCV (pts0 t) := checkW0_sound hwt htcheck
      have hpack_rest : PackCV (pts1 rest) := ih hwf_rest hrest
      have hsplit : pts1 ((v, t) :: rest) =
          (pts0 t).map (fun vec => CV.cons v vec) ++ pts1 rest := by
        show lift pts0 ((v, t) :: rest) = _
        unfold lift
        rw [List.flatMap_cons]
        rfl
      rw [hsplit]
      apply pack_append (pack_map_cons v hpack_t) hpack_rest
      intro x hx y hy
      rw [List.mem_map] at hx
      obtain ⟨u, hu, rfl⟩ := hx
      have hy' : y ∈ lift pts0 rest := hy
      rw [mem_lift] at hy'
      obtain ⟨q, hq, w, hw, rfl⟩ := hy'
      intro hcl
      exact (crossOne1_sound v t rest hv hwt hwf_rest hcrossOne q hq hcl.1 u hu w hw) hcl.2

theorem checkW1_sound {xs : T1} (hwf : WF1 xs) (h : checkW1 xs = true) :
    PackCV (pts1 xs) :=
  withinChildren1_sound xs hwf h

theorem crossTwo1_sound : ∀ xs ys : T1,
    WF1 xs → WF1 ys → crossTwo1 xs ys = true →
      ∀ a ∈ pts1 xs, ∀ b ∈ pts1 ys, ¬ CV.close a b := by
  intro xs
  induction xs with
  | nil =>
      intro ys _ _ _ a ha
      have ha' : a ∈ lift pts0 ([] : T1) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      cases hp
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro ys hwfx hwfy hcheck a ha b hb
      simp only [crossTwo1] at hcheck
      have hco : crossOne1 v t ys = true := bool_and_left hcheck
      have hrestcheck : crossTwo1 rest ys = true := bool_and_right hcheck
      have hv : v < 7 := (hwfx.2 (v, t) (by simp)).1
      have hwt : WF0 t := (hwfx.2 (v, t) (by simp)).2
      have hwf_rest : WF1 rest := by
        refine ⟨hwfx.1.2, ?_⟩
        intro p hp
        exact hwfx.2 p (by simp [hp])
      have ha' : a ∈ lift pts0 ((v, t) :: rest) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      subst a
      have hb' : b ∈ lift pts0 ys := hb
      rw [mem_lift] at hb'
      obtain ⟨q, hq, w, hw, hbeq⟩ := hb'
      subst b
      intro hcl
      rcases List.mem_cons.mp hp with hpeq | hp'
      · cases hpeq
        exact (crossOne1_sound v t ys hv hwt hwfy hco q hq hcl.1 u hu w hw) hcl.2
      · have hmem : CV.cons p.1 u ∈ pts1 rest := by
          have hmem' : CV.cons p.1 u ∈ lift pts0 rest :=
            (mem_lift pts0 rest (CV.cons p.1 u)).mpr ⟨p, hp', u, hu, rfl⟩
          exact hmem'
        exact ih ys hwf_rest hwfy hrestcheck (CV.cons p.1 u) hmem (CV.cons q.1 w) hb hcl

theorem checkC1_sound {xs ys : T1} (hwx : WF1 xs) (hwy : WF1 ys)
    (h : checkC1 xs ys = true) :
    ∀ a ∈ pts1 xs, ∀ b ∈ pts1 ys, ¬ CV.close a b :=
  crossTwo1_sound xs ys hwx hwy h

theorem crossOne2_sound : ∀ (v : Nat) (t : T1) (rest : T2),
    v < 7 → WF1 t → WF2 rest →
    crossOne2 v t rest = true →
    ∀ q ∈ rest, CClose v q.1 →
      ∀ u ∈ pts1 t, ∀ w ∈ pts1 q.2, ¬ CV.close u w := by
  intro v t rest hv hwt hwrest hcheck
  induction rest with
  | nil =>
      intro q hq
      cases hq
  | cons pair rest' ih =>
      obtain ⟨w0, u0⟩ := pair
      simp only [crossOne2] at hcheck
      have hfirst : (if close v w0 then checkC1 t u0 else true) = true := bool_and_left hcheck
      have htail : crossOne2 v t rest' = true := bool_and_right hcheck
      have hw0 : w0 < 7 ∧ WF1 u0 := hwrest.2 (w0, u0) (by simp)
      have hwf_rest : WF2 rest' := by
        refine ⟨hwrest.1.2, ?_⟩
        intro p hp
        exact hwrest.2 p (by simp [hp])
      intro q hq hC u hu w hw
      rcases List.mem_cons.mp hq with hqeq | hq'
      · cases hqeq
        have hcw : close v w0 = true := (close_iff_CClose hv hw0.1).mpr hC
        rw [hcw] at hfirst
        have hcc : checkC1 t u0 = true := by simpa using hfirst
        exact checkC1_sound hwt hw0.2 hcc u hu w hw
      · exact ih hwf_rest htail q hq' hC u hu w hw

theorem withinChildren2_sound : ∀ xs : T2,
    WF2 xs → withinChildren2 xs = true → PackCV (pts2 xs) := by
  intro xs
  induction xs with
  | nil =>
      intro _ _
      exact pack_nil
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro hwf hcheck
      simp only [withinChildren2] at hcheck
      have h12 := bool_and_left hcheck
      have hrest : withinChildren2 rest = true := bool_and_right hcheck
      have htcheck : checkW1 t = true := bool_and_left h12
      have hcrossOne : crossOne2 v t rest = true := bool_and_right h12
      have hv : v < 7 := (hwf.2 (v, t) (by simp)).1
      have hwt : WF1 t := (hwf.2 (v, t) (by simp)).2
      have hwf_rest : WF2 rest := by
        refine ⟨hwf.1.2, ?_⟩
        intro p hp
        exact hwf.2 p (by simp [hp])
      have hpack_t : PackCV (pts1 t) := checkW1_sound hwt htcheck
      have hpack_rest : PackCV (pts2 rest) := ih hwf_rest hrest
      have hsplit : pts2 ((v, t) :: rest) =
          (pts1 t).map (fun vec => CV.cons v vec) ++ pts2 rest := by
        show lift pts1 ((v, t) :: rest) = _
        unfold lift
        rw [List.flatMap_cons]
        rfl
      rw [hsplit]
      apply pack_append (pack_map_cons v hpack_t) hpack_rest
      intro x hx y hy
      rw [List.mem_map] at hx
      obtain ⟨u, hu, rfl⟩ := hx
      have hy' : y ∈ lift pts1 rest := hy
      rw [mem_lift] at hy'
      obtain ⟨q, hq, w, hw, rfl⟩ := hy'
      intro hcl
      exact (crossOne2_sound v t rest hv hwt hwf_rest hcrossOne q hq hcl.1 u hu w hw) hcl.2

theorem checkW2_sound {xs : T2} (hwf : WF2 xs) (h : checkW2 xs = true) :
    PackCV (pts2 xs) :=
  withinChildren2_sound xs hwf h

theorem crossTwo2_sound : ∀ xs ys : T2,
    WF2 xs → WF2 ys → crossTwo2 xs ys = true →
      ∀ a ∈ pts2 xs, ∀ b ∈ pts2 ys, ¬ CV.close a b := by
  intro xs
  induction xs with
  | nil =>
      intro ys _ _ _ a ha
      have ha' : a ∈ lift pts1 ([] : T2) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      cases hp
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro ys hwfx hwfy hcheck a ha b hb
      simp only [crossTwo2] at hcheck
      have hco : crossOne2 v t ys = true := bool_and_left hcheck
      have hrestcheck : crossTwo2 rest ys = true := bool_and_right hcheck
      have hv : v < 7 := (hwfx.2 (v, t) (by simp)).1
      have hwt : WF1 t := (hwfx.2 (v, t) (by simp)).2
      have hwf_rest : WF2 rest := by
        refine ⟨hwfx.1.2, ?_⟩
        intro p hp
        exact hwfx.2 p (by simp [hp])
      have ha' : a ∈ lift pts1 ((v, t) :: rest) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      subst a
      have hb' : b ∈ lift pts1 ys := hb
      rw [mem_lift] at hb'
      obtain ⟨q, hq, w, hw, hbeq⟩ := hb'
      subst b
      intro hcl
      rcases List.mem_cons.mp hp with hpeq | hp'
      · cases hpeq
        exact (crossOne2_sound v t ys hv hwt hwfy hco q hq hcl.1 u hu w hw) hcl.2
      · have hmem : CV.cons p.1 u ∈ pts2 rest := by
          have hmem' : CV.cons p.1 u ∈ lift pts1 rest :=
            (mem_lift pts1 rest (CV.cons p.1 u)).mpr ⟨p, hp', u, hu, rfl⟩
          exact hmem'
        exact ih ys hwf_rest hwfy hrestcheck (CV.cons p.1 u) hmem (CV.cons q.1 w) hb hcl

theorem checkC2_sound {xs ys : T2} (hwx : WF2 xs) (hwy : WF2 ys)
    (h : checkC2 xs ys = true) :
    ∀ a ∈ pts2 xs, ∀ b ∈ pts2 ys, ¬ CV.close a b :=
  crossTwo2_sound xs ys hwx hwy h

theorem crossOne3_sound : ∀ (v : Nat) (t : T2) (rest : T3),
    v < 7 → WF2 t → WF3 rest →
    crossOne3 v t rest = true →
    ∀ q ∈ rest, CClose v q.1 →
      ∀ u ∈ pts2 t, ∀ w ∈ pts2 q.2, ¬ CV.close u w := by
  intro v t rest hv hwt hwrest hcheck
  induction rest with
  | nil =>
      intro q hq
      cases hq
  | cons pair rest' ih =>
      obtain ⟨w0, u0⟩ := pair
      simp only [crossOne3] at hcheck
      have hfirst : (if close v w0 then checkC2 t u0 else true) = true := bool_and_left hcheck
      have htail : crossOne3 v t rest' = true := bool_and_right hcheck
      have hw0 : w0 < 7 ∧ WF2 u0 := hwrest.2 (w0, u0) (by simp)
      have hwf_rest : WF3 rest' := by
        refine ⟨hwrest.1.2, ?_⟩
        intro p hp
        exact hwrest.2 p (by simp [hp])
      intro q hq hC u hu w hw
      rcases List.mem_cons.mp hq with hqeq | hq'
      · cases hqeq
        have hcw : close v w0 = true := (close_iff_CClose hv hw0.1).mpr hC
        rw [hcw] at hfirst
        have hcc : checkC2 t u0 = true := by simpa using hfirst
        exact checkC2_sound hwt hw0.2 hcc u hu w hw
      · exact ih hwf_rest htail q hq' hC u hu w hw

theorem withinChildren3_sound : ∀ xs : T3,
    WF3 xs → withinChildren3 xs = true → PackCV (pts3 xs) := by
  intro xs
  induction xs with
  | nil =>
      intro _ _
      exact pack_nil
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro hwf hcheck
      simp only [withinChildren3] at hcheck
      have h12 := bool_and_left hcheck
      have hrest : withinChildren3 rest = true := bool_and_right hcheck
      have htcheck : checkW2 t = true := bool_and_left h12
      have hcrossOne : crossOne3 v t rest = true := bool_and_right h12
      have hv : v < 7 := (hwf.2 (v, t) (by simp)).1
      have hwt : WF2 t := (hwf.2 (v, t) (by simp)).2
      have hwf_rest : WF3 rest := by
        refine ⟨hwf.1.2, ?_⟩
        intro p hp
        exact hwf.2 p (by simp [hp])
      have hpack_t : PackCV (pts2 t) := checkW2_sound hwt htcheck
      have hpack_rest : PackCV (pts3 rest) := ih hwf_rest hrest
      have hsplit : pts3 ((v, t) :: rest) =
          (pts2 t).map (fun vec => CV.cons v vec) ++ pts3 rest := by
        show lift pts2 ((v, t) :: rest) = _
        unfold lift
        rw [List.flatMap_cons]
        rfl
      rw [hsplit]
      apply pack_append (pack_map_cons v hpack_t) hpack_rest
      intro x hx y hy
      rw [List.mem_map] at hx
      obtain ⟨u, hu, rfl⟩ := hx
      have hy' : y ∈ lift pts2 rest := hy
      rw [mem_lift] at hy'
      obtain ⟨q, hq, w, hw, rfl⟩ := hy'
      intro hcl
      exact (crossOne3_sound v t rest hv hwt hwf_rest hcrossOne q hq hcl.1 u hu w hw) hcl.2

theorem checkW3_sound {xs : T3} (hwf : WF3 xs) (h : checkW3 xs = true) :
    PackCV (pts3 xs) :=
  withinChildren3_sound xs hwf h

theorem crossTwo3_sound : ∀ xs ys : T3,
    WF3 xs → WF3 ys → crossTwo3 xs ys = true →
      ∀ a ∈ pts3 xs, ∀ b ∈ pts3 ys, ¬ CV.close a b := by
  intro xs
  induction xs with
  | nil =>
      intro ys _ _ _ a ha
      have ha' : a ∈ lift pts2 ([] : T3) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      cases hp
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro ys hwfx hwfy hcheck a ha b hb
      simp only [crossTwo3] at hcheck
      have hco : crossOne3 v t ys = true := bool_and_left hcheck
      have hrestcheck : crossTwo3 rest ys = true := bool_and_right hcheck
      have hv : v < 7 := (hwfx.2 (v, t) (by simp)).1
      have hwt : WF2 t := (hwfx.2 (v, t) (by simp)).2
      have hwf_rest : WF3 rest := by
        refine ⟨hwfx.1.2, ?_⟩
        intro p hp
        exact hwfx.2 p (by simp [hp])
      have ha' : a ∈ lift pts2 ((v, t) :: rest) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      subst a
      have hb' : b ∈ lift pts2 ys := hb
      rw [mem_lift] at hb'
      obtain ⟨q, hq, w, hw, hbeq⟩ := hb'
      subst b
      intro hcl
      rcases List.mem_cons.mp hp with hpeq | hp'
      · cases hpeq
        exact (crossOne3_sound v t ys hv hwt hwfy hco q hq hcl.1 u hu w hw) hcl.2
      · have hmem : CV.cons p.1 u ∈ pts3 rest := by
          have hmem' : CV.cons p.1 u ∈ lift pts2 rest :=
            (mem_lift pts2 rest (CV.cons p.1 u)).mpr ⟨p, hp', u, hu, rfl⟩
          exact hmem'
        exact ih ys hwf_rest hwfy hrestcheck (CV.cons p.1 u) hmem (CV.cons q.1 w) hb hcl

theorem checkC3_sound {xs ys : T3} (hwx : WF3 xs) (hwy : WF3 ys)
    (h : checkC3 xs ys = true) :
    ∀ a ∈ pts3 xs, ∀ b ∈ pts3 ys, ¬ CV.close a b :=
  crossTwo3_sound xs ys hwx hwy h

theorem crossOne4_sound : ∀ (v : Nat) (t : T3) (rest : T4),
    v < 7 → WF3 t → WF4 rest →
    crossOne4 v t rest = true →
    ∀ q ∈ rest, CClose v q.1 →
      ∀ u ∈ pts3 t, ∀ w ∈ pts3 q.2, ¬ CV.close u w := by
  intro v t rest hv hwt hwrest hcheck
  induction rest with
  | nil =>
      intro q hq
      cases hq
  | cons pair rest' ih =>
      obtain ⟨w0, u0⟩ := pair
      simp only [crossOne4] at hcheck
      have hfirst : (if close v w0 then checkC3 t u0 else true) = true := bool_and_left hcheck
      have htail : crossOne4 v t rest' = true := bool_and_right hcheck
      have hw0 : w0 < 7 ∧ WF3 u0 := hwrest.2 (w0, u0) (by simp)
      have hwf_rest : WF4 rest' := by
        refine ⟨hwrest.1.2, ?_⟩
        intro p hp
        exact hwrest.2 p (by simp [hp])
      intro q hq hC u hu w hw
      rcases List.mem_cons.mp hq with hqeq | hq'
      · cases hqeq
        have hcw : close v w0 = true := (close_iff_CClose hv hw0.1).mpr hC
        rw [hcw] at hfirst
        have hcc : checkC3 t u0 = true := by simpa using hfirst
        exact checkC3_sound hwt hw0.2 hcc u hu w hw
      · exact ih hwf_rest htail q hq' hC u hu w hw

theorem withinChildren4_sound : ∀ xs : T4,
    WF4 xs → withinChildren4 xs = true → PackCV (pts4 xs) := by
  intro xs
  induction xs with
  | nil =>
      intro _ _
      exact pack_nil
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro hwf hcheck
      simp only [withinChildren4] at hcheck
      have h12 := bool_and_left hcheck
      have hrest : withinChildren4 rest = true := bool_and_right hcheck
      have htcheck : checkW3 t = true := bool_and_left h12
      have hcrossOne : crossOne4 v t rest = true := bool_and_right h12
      have hv : v < 7 := (hwf.2 (v, t) (by simp)).1
      have hwt : WF3 t := (hwf.2 (v, t) (by simp)).2
      have hwf_rest : WF4 rest := by
        refine ⟨hwf.1.2, ?_⟩
        intro p hp
        exact hwf.2 p (by simp [hp])
      have hpack_t : PackCV (pts3 t) := checkW3_sound hwt htcheck
      have hpack_rest : PackCV (pts4 rest) := ih hwf_rest hrest
      have hsplit : pts4 ((v, t) :: rest) =
          (pts3 t).map (fun vec => CV.cons v vec) ++ pts4 rest := by
        show lift pts3 ((v, t) :: rest) = _
        unfold lift
        rw [List.flatMap_cons]
        rfl
      rw [hsplit]
      apply pack_append (pack_map_cons v hpack_t) hpack_rest
      intro x hx y hy
      rw [List.mem_map] at hx
      obtain ⟨u, hu, rfl⟩ := hx
      have hy' : y ∈ lift pts3 rest := hy
      rw [mem_lift] at hy'
      obtain ⟨q, hq, w, hw, rfl⟩ := hy'
      intro hcl
      exact (crossOne4_sound v t rest hv hwt hwf_rest hcrossOne q hq hcl.1 u hu w hw) hcl.2

theorem checkW4_sound {xs : T4} (hwf : WF4 xs) (h : checkW4 xs = true) :
    PackCV (pts4 xs) :=
  withinChildren4_sound xs hwf h

theorem crossTwo4_sound : ∀ xs ys : T4,
    WF4 xs → WF4 ys → crossTwo4 xs ys = true →
      ∀ a ∈ pts4 xs, ∀ b ∈ pts4 ys, ¬ CV.close a b := by
  intro xs
  induction xs with
  | nil =>
      intro ys _ _ _ a ha
      have ha' : a ∈ lift pts3 ([] : T4) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      cases hp
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro ys hwfx hwfy hcheck a ha b hb
      simp only [crossTwo4] at hcheck
      have hco : crossOne4 v t ys = true := bool_and_left hcheck
      have hrestcheck : crossTwo4 rest ys = true := bool_and_right hcheck
      have hv : v < 7 := (hwfx.2 (v, t) (by simp)).1
      have hwt : WF3 t := (hwfx.2 (v, t) (by simp)).2
      have hwf_rest : WF4 rest := by
        refine ⟨hwfx.1.2, ?_⟩
        intro p hp
        exact hwfx.2 p (by simp [hp])
      have ha' : a ∈ lift pts3 ((v, t) :: rest) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      subst a
      have hb' : b ∈ lift pts3 ys := hb
      rw [mem_lift] at hb'
      obtain ⟨q, hq, w, hw, hbeq⟩ := hb'
      subst b
      intro hcl
      rcases List.mem_cons.mp hp with hpeq | hp'
      · cases hpeq
        exact (crossOne4_sound v t ys hv hwt hwfy hco q hq hcl.1 u hu w hw) hcl.2
      · have hmem : CV.cons p.1 u ∈ pts4 rest := by
          have hmem' : CV.cons p.1 u ∈ lift pts3 rest :=
            (mem_lift pts3 rest (CV.cons p.1 u)).mpr ⟨p, hp', u, hu, rfl⟩
          exact hmem'
        exact ih ys hwf_rest hwfy hrestcheck (CV.cons p.1 u) hmem (CV.cons q.1 w) hb hcl

theorem checkC4_sound {xs ys : T4} (hwx : WF4 xs) (hwy : WF4 ys)
    (h : checkC4 xs ys = true) :
    ∀ a ∈ pts4 xs, ∀ b ∈ pts4 ys, ¬ CV.close a b :=
  crossTwo4_sound xs ys hwx hwy h

theorem crossOne5_sound : ∀ (v : Nat) (t : T4) (rest : T5),
    v < 7 → WF4 t → WF5 rest →
    crossOne5 v t rest = true →
    ∀ q ∈ rest, CClose v q.1 →
      ∀ u ∈ pts4 t, ∀ w ∈ pts4 q.2, ¬ CV.close u w := by
  intro v t rest hv hwt hwrest hcheck
  induction rest with
  | nil =>
      intro q hq
      cases hq
  | cons pair rest' ih =>
      obtain ⟨w0, u0⟩ := pair
      simp only [crossOne5] at hcheck
      have hfirst : (if close v w0 then checkC4 t u0 else true) = true := bool_and_left hcheck
      have htail : crossOne5 v t rest' = true := bool_and_right hcheck
      have hw0 : w0 < 7 ∧ WF4 u0 := hwrest.2 (w0, u0) (by simp)
      have hwf_rest : WF5 rest' := by
        refine ⟨hwrest.1.2, ?_⟩
        intro p hp
        exact hwrest.2 p (by simp [hp])
      intro q hq hC u hu w hw
      rcases List.mem_cons.mp hq with hqeq | hq'
      · cases hqeq
        have hcw : close v w0 = true := (close_iff_CClose hv hw0.1).mpr hC
        rw [hcw] at hfirst
        have hcc : checkC4 t u0 = true := by simpa using hfirst
        exact checkC4_sound hwt hw0.2 hcc u hu w hw
      · exact ih hwf_rest htail q hq' hC u hu w hw

theorem withinChildren5_sound : ∀ xs : T5,
    WF5 xs → withinChildren5 xs = true → PackCV (pts5 xs) := by
  intro xs
  induction xs with
  | nil =>
      intro _ _
      exact pack_nil
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro hwf hcheck
      simp only [withinChildren5] at hcheck
      have h12 := bool_and_left hcheck
      have hrest : withinChildren5 rest = true := bool_and_right hcheck
      have htcheck : checkW4 t = true := bool_and_left h12
      have hcrossOne : crossOne5 v t rest = true := bool_and_right h12
      have hv : v < 7 := (hwf.2 (v, t) (by simp)).1
      have hwt : WF4 t := (hwf.2 (v, t) (by simp)).2
      have hwf_rest : WF5 rest := by
        refine ⟨hwf.1.2, ?_⟩
        intro p hp
        exact hwf.2 p (by simp [hp])
      have hpack_t : PackCV (pts4 t) := checkW4_sound hwt htcheck
      have hpack_rest : PackCV (pts5 rest) := ih hwf_rest hrest
      have hsplit : pts5 ((v, t) :: rest) =
          (pts4 t).map (fun vec => CV.cons v vec) ++ pts5 rest := by
        show lift pts4 ((v, t) :: rest) = _
        unfold lift
        rw [List.flatMap_cons]
        rfl
      rw [hsplit]
      apply pack_append (pack_map_cons v hpack_t) hpack_rest
      intro x hx y hy
      rw [List.mem_map] at hx
      obtain ⟨u, hu, rfl⟩ := hx
      have hy' : y ∈ lift pts4 rest := hy
      rw [mem_lift] at hy'
      obtain ⟨q, hq, w, hw, rfl⟩ := hy'
      intro hcl
      exact (crossOne5_sound v t rest hv hwt hwf_rest hcrossOne q hq hcl.1 u hu w hw) hcl.2

theorem checkW5_sound {xs : T5} (hwf : WF5 xs) (h : checkW5 xs = true) :
    PackCV (pts5 xs) :=
  withinChildren5_sound xs hwf h

theorem crossTwo5_sound : ∀ xs ys : T5,
    WF5 xs → WF5 ys → crossTwo5 xs ys = true →
      ∀ a ∈ pts5 xs, ∀ b ∈ pts5 ys, ¬ CV.close a b := by
  intro xs
  induction xs with
  | nil =>
      intro ys _ _ _ a ha
      have ha' : a ∈ lift pts4 ([] : T5) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      cases hp
  | cons pair rest ih =>
      obtain ⟨v, t⟩ := pair
      intro ys hwfx hwfy hcheck a ha b hb
      simp only [crossTwo5] at hcheck
      have hco : crossOne5 v t ys = true := bool_and_left hcheck
      have hrestcheck : crossTwo5 rest ys = true := bool_and_right hcheck
      have hv : v < 7 := (hwfx.2 (v, t) (by simp)).1
      have hwt : WF4 t := (hwfx.2 (v, t) (by simp)).2
      have hwf_rest : WF5 rest := by
        refine ⟨hwfx.1.2, ?_⟩
        intro p hp
        exact hwfx.2 p (by simp [hp])
      have ha' : a ∈ lift pts4 ((v, t) :: rest) := ha
      rw [mem_lift] at ha'
      obtain ⟨p, hp, u, hu, haeq⟩ := ha'
      subst a
      have hb' : b ∈ lift pts4 ys := hb
      rw [mem_lift] at hb'
      obtain ⟨q, hq, w, hw, hbeq⟩ := hb'
      subst b
      intro hcl
      rcases List.mem_cons.mp hp with hpeq | hp'
      · cases hpeq
        exact (crossOne5_sound v t ys hv hwt hwfy hco q hq hcl.1 u hu w hw) hcl.2
      · have hmem : CV.cons p.1 u ∈ pts5 rest := by
          have hmem' : CV.cons p.1 u ∈ lift pts4 rest :=
            (mem_lift pts4 rest (CV.cons p.1 u)).mpr ⟨p, hp', u, hu, rfl⟩
          exact hmem'
        exact ih ys hwf_rest hwfy hrestcheck (CV.cons p.1 u) hmem (CV.cons q.1 w) hb hcl

theorem checkC5_sound {xs ys : T5} (hwx : WF5 xs) (hwy : WF5 ys)
    (h : checkC5 xs ys = true) :
    ∀ a ∈ pts5 xs, ∀ b ∈ pts5 ys, ¬ CV.close a b :=
  crossTwo5_sound xs ys hwx hwy h


/-! ## Seed data (literal bucket tree) and kernel-checked packing -/

def buckets : T5 :=
[(0, [(0, [(0, [(3, [(1, [0, 5])])]), (1, [(0, [(3, [5]), (5, [5])]), (6, [(0, [2, 6])])]), (2, [(3, [(2, [5])]), (4, [(0, [6])])]), (3, [(0, [(6, [1, 6])]), (1, [(2, [4]), (4, [1, 6])])]), (4, [(4, [(1, [5]), (3, [2])])]), (5, [(2, [(1, [5]), (3, [0, 2])])]), (6, [(5, [(0, [5]), (2, [1, 6])]), (6, [(5, [5])])])]), (1, [(0, [(3, [(1, [3])])]), (1, [(0, [(3, [0, 2])]), (1, [(1, [3])])]), (2, [(3, [(2, [3])]), (4, [(0, [4])]), (5, [(5, [3])])]), (3, [(1, [(2, [0, 2])]), (2, [(0, [4])])]), (4, [(4, [(1, [0, 3])]), (5, [(6, [4])]), (6, [(4, [4])])]), (5, [(2, [(1, [0, 2])])]), (6, [(0, [(3, [4])]), (5, [(0, [1, 3])]), (6, [(5, [0, 3])])])]), (2, [(0, [(4, [(6, [5])]), (5, [(4, [5])])]), (1, [(1, [(1, [1, 6])]), (2, [(6, [5])]), (3, [(4, [5])])]), (2, [(4, [(0, [1, 6])]), (5, [(5, [1, 5])]), (6, [(3, [4])])]), (3, [(2, [(0, [2, 6])]), (3, [(5, [1, 6])])]), (4, [(0, [(2, [4])]), (5, [(6, [1, 6])]), (6, [(4, [1, 6])])]), (5, [(3, [(6, [1, 6])])]), (6, [(0, [(3, [1, 6])]), (1, [(1, [5])])])]), (3, [(0, [(4, [(6, [0, 2])]), (5, [(4, [0, 2])]), (6, [(2, [4])])]), (1, [(2, [(6, [0, 2])]), (3, [(4, [1, 3])])]), (2, [(0, [(1, [4])]), (6, [(3, [0, 2])])]), (3, [(4, [(5, [3])])]), (4, [(0, [(2, [0, 2])]), (1, [(0, [4])]), (2, [(5, [4])])]), (5, [(4, [(6, [4])]), (5, [(4, [4])])]), (6, [(1, [(1, [0, 2])]), (2, [(6, [4])]), (3, [(4, [4])])])]), (4, [(0, [(0, [(0, [5])]), (6, [(2, [1, 6])])]), (1, [(4, [(4, [5])])]), (2, [(0, [(1, [2, 6])]), (1, [(6, [4])]), (2, [(4, [5])])]), (3, [(4, [(5, [1, 6])]), (5, [(3, [4])])]), (4, [(1, [(0, [0, 2])]), (2, [(5, [0, 2])]), (3, [(3, [4])])]), (5, [(4, [(6, [0, 2])]), (5, [(4, [0, 2])]), (6, [(2, [5])])]), (6, [(2, [(6, [1, 6])]), (3, [(4, [0, 2])])])]), (5, [(0, [(0, [(0, [0, 2])]), (1, [(5, [4])]), (2, [(3, [4])])]), (1, [(4, [(4, [0, 2])]), (5, [(2, [4])])]), (2, [(1, [(6, [0, 2])]), (2, [(4, [0, 2])]), (3, [(2, [4])])]), (3, [(5, [(3, [0, 2])]), (6, [(1, [4])])]), (4, [(3, [(3, [2, 6])])]), (5, [(0, [(0, [4])]), (1, [(5, [4])]), (6, [(2, [0, 2])])]), (6, [(4, [(4, [5])])])]), (6, [(0, [(1, [(5, [0, 2])]), (2, [(3, [0, 2])]), (3, [(1, [3])])]), (1, [(5, [(2, [0, 2])]), (6, [(0, [4])])]), (2, [(3, [(2, [0, 2])])]), (3, [(0, [(6, [4])]), (1, [(4, [4])]), (6, [(1, [0, 2])])]), (4, [(4, [(3, [4])])]), (5, [(0, [(0, [0, 2])]), (1, [(5, [0, 2])]), (2, [(3, [4])])]), (6, [(4, [(4, [1, 3])]), (5, [(2, [4])])])])]), (1, [(0, [(1, [(1, [(1, [1, 6])]), (2, [(4, [4]), (6, [5])]), (4, [(5, [5])])]), (2, [(4, [(0, [2]), (5, [0])]), (5, [(3, [4])])]), (3, [(2, [(0, [0, 2])]), (3, [(5, [5])])]), (4, [(5, [(4, [6]), (6, [1, 6])]), (6, [(2, [4]), (4, [1])])]), (5, [(3, [(6, [1, 5])])]), (6, [(0, [(1, [4]), (3, [0, 2])]), (4, [(4, [6])])])]), (1, [(0, [(3, [(6, [3])]), (4, [(4, [1, 3])]), (5, [(2, [4])])]), (1, [(1, [(6, [0, 2])]), (2, [(4, [0, 2])])]), (2, [(5, [(3, [0, 2])]), (6, [(1, [4])])]), (3, [(3, [(3, [0]), (5, [3])])]), (4, [(0, [(0, [4])]), (1, [(5, [4])]), (6, [(2, [0, 2])])]), (5, [(3, [(6, [3])]), (4, [(4, [4])])]), (6, [(0, [(1, [0, 2])]), (1, [(6, [3])]), (2, [(4, [4])])])]), (2, [(0, [(5, [(2, [1, 6])]), (6, [(0, [5])])]), (1, [(3, [(2, [1, 5])])]), (2, [(0, [(6, [4])]), (1, [(4, [4])]), (6, [(1, [2, 6])])]), (3, [(4, [(3, [5])])]), (4, [(0, [(0, [1, 6])]), (1, [(5, [1, 6])]), (2, [(3, [5])])]), (5, [(4, [(4, [1, 6])]), (5, [(2, [5])])]), (6, [(1, [(6, [1, 6])]), (2, [(4, [0, 2])]), (3, [(2, [5])])])]), (3, [(0, [(0, [(5, [4])]), (1, [(3, [4])]), (6, [(0, [0, 2])])]), (1, [(4, [(2, [3])])]), (2, [(0, [(6, [2, 6])]), (1, [(4, [0, 2])]), (2, [(2, [3])])]), (3, [(4, [(3, [0, 2])]), (5, [(1, [4])])]), (4, [(2, [(3, [0, 2])]), (3, [(1, [4])])]), (5, [(0, [(5, [3])]), (5, [(2, [0, 2])]), (6, [(0, [4])])]), (6, [(3, [(2, [0, 2])])])]), (4, [(0, [(0, [(5, [0, 2])]), (1, [(3, [0, 2])]), (2, [(1, [4])])]), (1, [(4, [(2, [1, 6])]), (5, [(0, [5])])]), (2, [(2, [(2, [1, 6])]), (3, [(0, [4])])]), (3, [(0, [(4, [4])]), (5, [(1, [0, 2])]), (6, [(6, [4])])]), (4, [(3, [(1, [0, 2])])]), (5, [(0, [(5, [1, 6])]), (1, [(3, [4])]), (6, [(0, [1, 6])])]), (6, [(4, [(2, [4])])])]), (5, [(0, [(2, [(1, [1, 6])]), (3, [(6, [4])])]), (1, [(0, [(3, [4])]), (5, [(0, [0, 2])]), (6, [(5, [4])])]), (2, [(3, [(0, [1, 6])])]), (3, [(0, [(4, [2, 6])]), (1, [(2, [4])]), (6, [(6, [0, 2])])]), (4, [(4, [(1, [5])])]), (5, [(1, [(3, [2, 6])]), (2, [(1, [5])])]), (6, [(4, [(2, [1, 6])]), (5, [(0, [4])]), (6, [(5, [4])])])]), (6, [(0, [(3, [(6, [0, 2])])]), (1, [(0, [(3, [0, 2])]), (1, [(1, [4])]), (6, [(5, [0, 2])])]), (2, [(4, [(0, [4])])]), (3, [(1, [(2, [1, 6])]), (2, [(0, [4])])]), (4, [(4, [(1, [1, 3])]), (5, [(6, [4])]), (6, [(4, [4])])]), (5, [(2, [(1, [0, 2])]), (3, [(6, [3])])]), (6, [(0, [(3, [4])]), (5, [(0, [0, 2])]), (6, [(5, [0, 2])])])])]), (2, [(0, [(0, [(5, [(0, [5]), (2, [1, 6])])]), (1, [(3, [(2, [1, 6])])]), (2, [(0, [(4, [4])]), (6, [(1, [0, 2]), (6, [5])])]), (3, [(3, [(3, [4])]), (4, [(1, [6])])]), (4, [(0, [(0, [2, 6]), (5, [6])]), (1, [(3, [4])])]), (5, [(4, [(2, [5]), (4, [2])])]), (6, [(1, [(6, [1, 6])]), (2, [(2, [5]), (4, [0, 2])])])]), (1, [(0, [(0, [(3, [4])]), (5, [(0, [1, 3])]), (6, [(5, [3])])]), (1, [(3, [(0, [0]), (2, [3])])]), (2, [(0, [(4, [0, 2])]), (1, [(2, [4])]), (6, [(6, [0, 2])])]), (3, [(3, [(3, [2])]), (4, [(1, [4])])]), (4, [(1, [(3, [0, 2])]), (2, [(1, [4])])]), (5, [(4, [(2, [0, 3])]), (5, [(0, [4])]), (6, [(5, [4])])]), (6, [(2, [(2, [0, 2])])])]), (2, [(0, [(0, [(3, [0, 2])]), (1, [(1, [5])]), (6, [(5, [1, 6])])]), (1, [(4, [(0, [5])])]), (2, [(1, [(2, [1, 6])]), (2, [(0, [4])])]), (3, [(4, [(1, [2, 6])]), (5, [(6, [4])]), (6, [(4, [4])])]), (4, [(2, [(1, [1, 6])]), (3, [(6, [5])])]), (5, [(0, [(3, [4])]), (5, [(0, [0, 2])]), (6, [(5, [1, 6])])]), (6, [(3, [(0, [1, 6])])])]), (3, [(0, [(1, [(1, [0, 2])]), (2, [(6, [4])]), (3, [(4, [4])])]), (1, [(4, [(0, [0, 2])]), (5, [(5, [4])]), (6, [(3, [4])])]), (2, [(2, [(0, [0, 2])]), (3, [(5, [4])])]), (3, [(0, [(2, [4])]), (5, [(6, [1, 6])]), (6, [(4, [0, 2])])]), (4, [(3, [(6, [0, 2])])]), (5, [(0, [(3, [0, 2])]), (1, [(1, [4])])]), (6, [(4, [(0, [4])]), (5, [(5, [4])])])]), (4, [(0, [(2, [(6, [2, 6])]), (3, [(4, [0, 2])])]), (1, [(0, [(1, [5])]), (5, [(5, [0, 2])]), (6, [(3, [1, 6])])]), (2, [(3, [(5, [0, 2])])]), (3, [(0, [(2, [0, 2])]), (1, [(0, [4])])]), (4, [(4, [(6, [4])]), (5, [(4, [4])])]), (5, [(1, [(1, [0, 2])]), (2, [(6, [4])]), (3, [(4, [4])])]), (6, [(4, [(0, [1, 6])]), (5, [(5, [0, 2])]), (6, [(3, [4])])])]), (5, [(0, [(4, [(4, [5])])]), (1, [(0, [(1, [0, 2])]), (1, [(6, [4])]), (2, [(4, [5])])]), (2, [(4, [(5, [4])]), (5, [(3, [4])])]), (3, [(1, [(0, [0, 2])]), (2, [(5, [5])]), (3, [(3, [4])])]), (4, [(4, [(6, [1, 6])]), (5, [(4, [1, 6])]), (6, [(2, [4])])]), (5, [(2, [(6, [1, 6])]), (3, [(4, [2, 6])])]), (6, [(0, [(1, [4])]), (6, [(3, [1, 6])])])]), (6, [(0, [(4, [(4, [1, 3])]), (5, [(2, [4])])]), (1, [(1, [(6, [0, 2])]), (2, [(4, [0, 2])]), (3, [(2, [4])])]), (2, [(4, [(5, [2])]), (5, [(3, [2, 6])]), (6, [(1, [4])])]), (3, [(2, [(5, [1, 3])]), (3, [(3, [2, 6])])]), (4, [(0, [(0, [4])]), (6, [(2, [2, 6])])]), (5, [(4, [(4, [4])])]), (6, [(0, [(1, [2, 6])]), (1, [(6, [3])]), (2, [(4, [4])])])])]), (3, [(0, [(0, [(0, [(1, [4]), (3, [1, 6])]), (6, [(5, [1, 6])])]), (1, [(3, [(0, [5])]), (4, [(5, [6])])]), (2, [(1, [(0, [4]), (2, [0, 2])])]), (3, [(4, [(1, [2]), (6, [4])]), (5, [(4, [4])])]), (4, [(2, [(1, [1, 6]), (6, [5])])]), (5, [(5, [(0, [0, 2]), (5, [6])]), (6, [(3, [4])])]), (6, [(3, [(0, [1, 6])])])]), (1, [(0, [(0, [(1, [0, 2])]), (1, [(6, [3])])]), (1, [(3, [(0, [2])]), (4, [(5, [4])]), (5, [(3, [3])])]), (2, [(1, [(0, [1, 6])]), (2, [(5, [4])])]), (3, [(4, [(6, [0, 2])]), (5, [(4, [0, 2])]), (6, [(2, [4])])]), (4, [(2, [(6, [0, 2])]), (3, [(4, [0])])]), (5, [(0, [(1, [4])]), (6, [(3, [0, 2])])]), (6, [(3, [(0, [3])]), (4, [(5, [4])])])]), (2, [(0, [(1, [(6, [1, 6])]), (2, [(4, [1, 6])]), (3, [(2, [5])])]), (1, [(4, [(5, [1, 6])]), (5, [(3, [1, 6])]), (6, [(1, [5])])]), (2, [(2, [(5, [1, 6])]), (3, [(3, [0, 5])])]), (3, [(0, [(0, [4])]), (6, [(2, [1, 6])])]), (4, [(4, [(4, [5])])]), (5, [(0, [(1, [1, 6])]), (1, [(6, [5])]), (2, [(4, [5])])]), (6, [(4, [(5, [1, 6])]), (5, [(3, [5])])])]), (3, [(0, [(3, [(2, [0, 2])])]), (1, [(0, [(6, [4])]), (1, [(4, [4])]), (6, [(1, [0, 2])])]), (2, [(4, [(3, [3])])]), (3, [(0, [(0, [1, 6])]), (1, [(5, [4])]), (2, [(3, [3])])]), (4, [(4, [(4, [0, 2])]), (5, [(2, [4])])]), (5, [(1, [(6, [0, 2])]), (2, [(4, [0, 2])]), (3, [(2, [3])])]), (6, [(5, [(3, [0, 2])]), (6, [(1, [4])])])]), (4, [(0, [(4, [(2, [4])])]), (1, [(0, [(6, [0, 2])]), (1, [(4, [0, 2])]), (2, [(2, [4])])]), (2, [(4, [(3, [1, 6])]), (5, [(1, [5])])]), (3, [(1, [(5, [0, 2])]), (2, [(3, [1, 6])]), (3, [(1, [5])])]), (4, [(5, [(2, [1, 6])]), (6, [(0, [4])])]), (5, [(3, [(2, [1, 6])])]), (6, [(0, [(6, [4])]), (1, [(4, [4])]), (6, [(1, [1, 6])])])]), (5, [(0, [(4, [(2, [2, 6])]), (5, [(0, [4])])]), (1, [(2, [(2, [2, 6])]), (3, [(0, [4])])]), (2, [(0, [(4, [4])]), (5, [(1, [0, 2])]), (6, [(6, [5])])]), (3, [(3, [(1, [0, 2])])]), (4, [(0, [(5, [5])]), (1, [(3, [4])]), (6, [(0, [0, 2])])]), (5, [(4, [(2, [4])])]), (6, [(0, [(6, [1, 6])]), (1, [(4, [2, 6])]), (2, [(2, [4])])])]), (6, [(0, [(0, [(3, [4])]), (5, [(0, [0, 2])]), (6, [(5, [4])])]), (1, [(3, [(0, [0, 2])])]), (2, [(0, [(4, [1, 6])]), (1, [(2, [4])]), (6, [(6, [0, 2])])]), (3, [(4, [(1, [4])])]), (4, [(0, [(5, [1, 3])]), (1, [(3, [0, 2])]), (2, [(1, [4])])]), (5, [(4, [(2, [0, 2])]), (5, [(0, [4])])]), (6, [(2, [(2, [0, 2])]), (3, [(0, [4])])])])]), (4, [(0, [(0, [(1, [(6, [1, 6])])]), (1, [(3, [(3, [1, 6])]), (4, [(5, [1])]), (5, [(1, [5]), (3, [1, 6])])]), (2, [(2, [(5, [1, 6])])]), (3, [(4, [(2, [0])]), (6, [(0, [5]), (2, [0, 2])])]), (4, [(1, [(4, [5])]), (3, [(4, [5])])]), (5, [(0, [(1, [0, 2]), (6, [6])])]), (6, [(2, [(3, [5])]), (3, [(5, [1, 6])]), (4, [(3, [5])])])]), (1, [(0, [(0, [(4, [3])]), (6, [(6, [3])])]), (1, [(3, [(1, [0]), (3, [3])]), (5, [(1, [0, 2])])]), (2, [(0, [(5, [3])]), (1, [(3, [4])])]), (3, [(6, [(0, [0, 2])])]), (4, [(1, [(4, [3])]), (2, [(2, [4])]), (3, [(4, [3])]), (4, [(2, [4])])]), (5, [(0, [(6, [1, 3])]), (1, [(4, [0])])]), (6, [(2, [(2, [3]), (4, [3])]), (4, [(3, [1, 3])]), (5, [(1, [4])])])]), (2, [(0, [(1, [(2, [5])])]), (1, [(0, [(4, [1, 6])]), (6, [(6, [1, 6])])]), (2, [(2, [(1, [4])]), (4, [(1, [5])])]), (3, [(0, [(5, [1, 6])]), (1, [(3, [1, 6])])]), (4, [(3, [(0, [5])]), (4, [(2, [1, 6])]), (5, [(0, [5])])]), (5, [(2, [(2, [1, 6])])]), (6, [(0, [(4, [5])]), (3, [(0, [0, 5])]), (5, [(1, [1, 6])]), (6, [(6, [5])])])]), (3, [(0, [(2, [(0, [3])]), (3, [(5, [3])]), (4, [(0, [3])])]), (1, [(1, [(2, [0, 2])])]), (2, [(3, [(6, [3])]), (4, [(1, [0, 2])]), (5, [(6, [4])]), (6, [(4, [4])])]), (3, [(2, [(1, [0, 2])])]), (4, [(0, [(3, [4])]), (5, [(0, [0, 2])]), (6, [(5, [4])])]), (5, [(3, [(0, [2])])]), (6, [(0, [(4, [0, 2])]), (1, [(2, [3])]), (6, [(6, [0, 2])])])]), (4, [(0, [(4, [(0, [1, 6])]), (5, [(5, [5])]), (6, [(3, [5])])]), (1, [(2, [(0, [1, 6])]), (3, [(5, [5])])]), (2, [(0, [(2, [5])]), (5, [(6, [0, 2])]), (6, [(4, [1, 6])])]), (3, [(3, [(6, [1, 6])])]), (4, [(0, [(3, [2, 6])]), (1, [(1, [4])]), (6, [(5, [0, 2])])]), (5, [(4, [(0, [5])])]), (6, [(1, [(2, [1, 6])]), (2, [(0, [5])]), (3, [(5, [5])])])]), (5, [(0, [(0, [(1, [3])]), (5, [(5, [0, 2])]), (6, [(3, [0, 2])])]), (1, [(3, [(5, [0, 2])])]), (2, [(0, [(2, [0, 2])]), (1, [(0, [4])])]), (3, [(3, [(4, [4])]), (4, [(6, [4])]), (5, [(4, [4])])]), (4, [(1, [(1, [0, 2])]), (2, [(6, [4])])]), (5, [(4, [(0, [0, 2])]), (5, [(5, [5])]), (6, [(3, [4])])]), (6, [(2, [(0, [0, 2])]), (3, [(5, [0, 2])])])]), (6, [(0, [(0, [(1, [1, 6])])]), (1, [(2, [(5, [4])]), (3, [(3, [4])]), (4, [(5, [4])]), (5, [(3, [4])])]), (2, [(1, [(0, [0, 2])])]), (3, [(4, [(6, [0, 2])]), (5, [(4, [1, 6])]), (6, [(2, [4])])]), (4, [(2, [(6, [0, 2])]), (3, [(4, [0, 2])])]), (5, [(0, [(1, [5])]), (5, [(5, [1, 3])]), (6, [(3, [0, 2])])]), (6, [(1, [(6, [4])]), (3, [(5, [4])])])])]), (5, [(0, [(0, [(0, [(2, [4]), (4, [1, 6])]), (6, [(6, [1, 6])])]), (1, [(3, [(1, [5])]), (4, [(6, [6])])]), (2, [(0, [(5, [1, 6])]), (1, [(1, [4]), (3, [1, 6])])]), (3, [(4, [(0, [5]), (2, [2])])]), (4, [(2, [(0, [5]), (2, [0, 2])])]), (5, [(5, [(1, [0, 2]), (6, [5])]), (6, [(4, [5])])]), (6, [(3, [(1, [1, 6])])])]), (1, [(0, [(0, [(2, [0, 2])]), (1, [(0, [3])])]), (1, [(3, [(1, [2])]), (4, [(6, [3])]), (5, [(4, [3])])]), (2, [(1, [(1, [0, 2])]), (2, [(6, [4])])]), (3, [(4, [(0, [0, 2])]), (5, [(5, [3, 5])]), (6, [(3, [4])])]), (4, [(2, [(0, [0, 3])]), (3, [(5, [1])])]), (5, [(0, [(2, [4])]), (5, [(6, [0, 3])]), (6, [(4, [1, 3])])]), (6, [(3, [(0, [3])])])]), (2, [(0, [(1, [(0, [1, 6])]), (2, [(5, [5])]), (3, [(3, [5])])]), (1, [(4, [(6, [1, 6])]), (5, [(4, [1, 6])]), (6, [(2, [4])])]), (2, [(2, [(6, [1, 6])]), (3, [(4, [1, 6])])]), (3, [(0, [(1, [5])]), (5, [(5, [1])]), (6, [(3, [1, 6])])]), (4, [(3, [(5, [6])])]), (5, [(0, [(2, [1, 6])]), (1, [(0, [5])])]), (6, [(4, [(5, [5])]), (5, [(3, [6])])])]), (3, [(0, [(2, [(5, [0])]), (3, [(3, [0, 3])]), (5, [(4, [3])])]), (1, [(0, [(0, [4])]), (1, [(5, [3])]), (6, [(2, [0, 2])])]), (2, [(4, [(4, [3])])]), (3, [(0, [(1, [0, 2])]), (1, [(6, [4])]), (2, [(4, [4])])]), (4, [(4, [(5, [4])]), (5, [(3, [4])])]), (5, [(1, [(0, [0, 2])]), (2, [(5, [1, 3])]), (3, [(3, [4])]), (4, [(5, [2])])]), (6, [(4, [(5, [0])]), (6, [(2, [3])])])]), (4, [(0, [(4, [(3, [5])])]), (1, [(0, [(0, [1, 6])]), (1, [(5, [5])]), (2, [(3, [5])])]), (2, [(5, [(2, [5])])]), (3, [(1, [(6, [0, 2])]), (2, [(4, [1, 6])]), (3, [(2, [5])]), (4, [(4, [1, 6])])]), (4, [(6, [(1, [5])])]), (5, [(3, [(3, [1, 6])]), (5, [(3, [1, 6])])]), (6, [(0, [(6, [5])]), (6, [(1, [6])])])]), (5, [(0, [(5, [(1, [4])])]), (1, [(1, [(5, [0, 2])]), (2, [(3, [0, 2])]), (3, [(1, [4])]), (4, [(3, [0, 2])])]), (2, [(6, [(0, [4])])]), (3, [(3, [(2, [0, 2])]), (5, [(2, [0, 2])])]), (4, [(0, [(6, [5])]), (1, [(4, [4])])]), (5, [(4, [(3, [4])]), (6, [(1, [1, 3])])]), (6, [(0, [(6, [0])]), (1, [(5, [2])]), (2, [(3, [4])])])]), (6, [(0, [(0, [(4, [4])]), (5, [(1, [0, 2])]), (6, [(6, [4])])]), (1, [(3, [(1, [0, 2])])]), (2, [(0, [(5, [4])]), (1, [(3, [4])]), (6, [(0, [0, 2])])]), (3, [(4, [(2, [4])])]), (4, [(0, [(6, [1, 3])]), (1, [(4, [0, 2])]), (2, [(2, [5])])]), (5, [(5, [(1, [5])])]), (6, [(2, [(3, [0, 2])]), (3, [(1, [4])]), (4, [(3, [0, 2])])])])]), (6, [(0, [(0, [(1, [(0, [1, 6])]), (2, [(3, [5]), (5, [4])])]), (1, [(4, [(6, [1])]), (5, [(2, [4]), (4, [1, 6])])]), (2, [(2, [(6, [0, 2])]), (3, [(4, [1, 6])])]), (3, [(5, [(5, [1])]), (6, [(1, [5]), (3, [1, 6])])]), (4, [(3, [(5, [5])]), (4, [(3, [6])])]), (5, [(0, [(0, [5]), (2, [0, 2])]), (1, [(5, [5])])]), (6, [(4, [(4, [5])])])]), (1, [(0, [(2, [(3, [0, 3]), (5, [0, 2])])]), (1, [(0, [(5, [3])]), (5, [(2, [0, 2])]), (6, [(0, [4])])]), (2, [(3, [(2, [0]), (4, [3])])]), (3, [(0, [(6, [3])]), (1, [(4, [3])]), (6, [(1, [0, 2])])]), (4, [(3, [(5, [3])]), (4, [(3, [4])])]), (5, [(0, [(0, [0, 2])]), (1, [(5, [1, 3])]), (2, [(3, [4])])]), (6, [(4, [(4, [1, 3])]), (5, [(2, [4])])])]), (2, [(0, [(3, [(1, [0, 5])])]), (1, [(0, [(5, [0, 5])]), (1, [(3, [5])]), (6, [(0, [1, 6])])]), (2, [(4, [(2, [5])])]), (3, [(0, [(6, [1, 6])]), (1, [(4, [1, 6])]), (2, [(2, [5])])]), (4, [(4, [(3, [2, 6])]), (5, [(1, [5])])]), (5, [(1, [(5, [6])]), (2, [(3, [0, 2])]), (3, [(1, [5])])]), (6, [(5, [(1, [6]), (2, [1])]), (6, [(6, [5])])])]), (3, [(0, [(4, [(1, [3])])]), (1, [(1, [(3, [0, 2])]), (2, [(1, [3])])]), (2, [(4, [(2, [0, 2])]), (5, [(0, [4])]), (6, [(5, [3])])]), (3, [(2, [(2, [0, 2])]), (3, [(0, [4])])]), (4, [(0, [(4, [3])]), (5, [(1, [0, 2])]), (6, [(6, [4])])]), (5, [(3, [(1, [0, 2])])]), (6, [(0, [(5, [1, 3])]), (1, [(3, [4])]), (6, [(0, [1, 3])])])]), (4, [(0, [(4, [(1, [1, 6])]), (5, [(6, [5])]), (6, [(4, [5])])]), (1, [(2, [(1, [1, 6])]), (3, [(6, [5])])]), (2, [(0, [(3, [4])]), (5, [(0, [0, 2])]), (6, [(5, [0, 5])])]), (3, [(3, [(0, [0, 2])])]), (4, [(0, [(4, [1, 6])]), (1, [(2, [4])]), (6, [(6, [0, 2])])]), (5, [(4, [(1, [5])])]), (6, [(1, [(3, [0, 2])]), (2, [(1, [4])])])]), (5, [(0, [(0, [(2, [4])]), (5, [(6, [0, 2])]), (6, [(4, [0, 2])])]), (1, [(3, [(6, [0, 2])])]), (2, [(0, [(3, [1, 6])]), (1, [(1, [4])]), (6, [(5, [2])])]), (3, [(4, [(0, [5])])]), (4, [(1, [(2, [0, 2])]), (2, [(0, [5])]), (3, [(5, [4])])]), (5, [(4, [(1, [0, 2])]), (5, [(6, [5])]), (6, [(4, [4])])]), (6, [(2, [(1, [1, 6])]), (3, [(6, [4])])])]), (6, [(0, [(0, [(2, [0, 2])]), (1, [(0, [4])])]), (1, [(4, [(6, [4])]), (5, [(4, [4])])]), (2, [(1, [(1, [1, 6])]), (2, [(6, [4])]), (3, [(4, [4])])]), (3, [(4, [(0, [1, 3])]), (5, [(5, [4, 6])]), (6, [(3, [4])])]), (4, [(2, [(0, [0, 2])]), (3, [(5, [0, 2])])]), (5, [(0, [(2, [5])]), (5, [(6, [1, 3])]), (6, [(4, [0, 2])])]), (6, [(3, [(6, [2, 6])])])])])]

theorem seedWFb : WFb5 buckets = true := by decide

theorem seedWF : WF5 buckets := WFb5_sound seedWFb

theorem seedCheck : checkW5 buckets = true := by decide

theorem seedCV_pack : PackCV (pts5 buckets) :=
  checkW5_sound seedWF seedCheck

def seedCV : List (CV 6) := pts5 buckets

def seedPoints : List (Z7Point 6) := seedCV.map (fun x => cvToPoint x)

theorem pts0_bound {xs : T0} (h : WF0 xs) : ∀ x ∈ pts0 xs, CVBound x := by
  intro x hx
  obtain ⟨s, hs, rfl⟩ := List.mem_map.mp hx
  exact ⟨h s hs, trivial⟩

theorem pts1_bound {xs : T1} (h : WF1 xs) : ∀ x ∈ pts1 xs, CVBound x := by
  intro x hx
  have hx' : x ∈ lift pts0 xs := hx
  rw [mem_lift] at hx'
  obtain ⟨p, hp, u, hu, rfl⟩ := hx'
  exact ⟨(h.2 p hp).1, pts0_bound (h.2 p hp).2 u hu⟩

theorem pts2_bound {xs : T2} (h : WF2 xs) : ∀ x ∈ pts2 xs, CVBound x := by
  intro x hx
  have hx' : x ∈ lift pts1 xs := hx
  rw [mem_lift] at hx'
  obtain ⟨p, hp, u, hu, rfl⟩ := hx'
  exact ⟨(h.2 p hp).1, pts1_bound (h.2 p hp).2 u hu⟩

theorem pts3_bound {xs : T3} (h : WF3 xs) : ∀ x ∈ pts3 xs, CVBound x := by
  intro x hx
  have hx' : x ∈ lift pts2 xs := hx
  rw [mem_lift] at hx'
  obtain ⟨p, hp, u, hu, rfl⟩ := hx'
  exact ⟨(h.2 p hp).1, pts2_bound (h.2 p hp).2 u hu⟩

theorem pts4_bound {xs : T4} (h : WF4 xs) : ∀ x ∈ pts4 xs, CVBound x := by
  intro x hx
  have hx' : x ∈ lift pts3 xs := hx
  rw [mem_lift] at hx'
  obtain ⟨p, hp, u, hu, rfl⟩ := hx'
  exact ⟨(h.2 p hp).1, pts3_bound (h.2 p hp).2 u hu⟩

theorem pts5_bound {xs : T5} (h : WF5 xs) : ∀ x ∈ pts5 xs, CVBound x := by
  intro x hx
  have hx' : x ∈ lift pts4 xs := hx
  rw [mem_lift] at hx'
  obtain ⟨p, hp, u, hu, rfl⟩ := hx'
  exact ⟨(h.2 p hp).1, pts4_bound (h.2 p hp).2 u hu⟩


theorem seedCV_bound : ∀ x ∈ seedCV, CVBound x :=
  pts5_bound seedWF

theorem seedPoints_nodup : seedPoints.Nodup := by
  apply nodup_map_of_inj_on (l := seedCV) (f := fun x : CV 6 => cvToPoint x)
  · intro a ha b hb heq
    exact cv_eq_of_toPoint_eq a b (seedCV_bound a ha) (seedCV_bound b hb) heq
  · exact seedCV_pack.1

theorem seedPoints_packing : p5Z7Packing 6 seedPoints := by
  constructor
  · exact seedPoints_nodup
  · intro x hx y hy hne hconf
    have hx' : x ∈ seedCV.map (fun a : CV 6 => cvToPoint a) := hx
    have hy' : y ∈ seedCV.map (fun a : CV 6 => cvToPoint a) := hy
    obtain ⟨u, hu, rfl⟩ := List.mem_map.mp hx'
    obtain ⟨v, hv, rfl⟩ := List.mem_map.mp hy'
    have huv : u ≠ v := by
      intro huv
      subst huv
      exact hne rfl
    have hcl : CV.close u v :=
      (cvClose_iff_point u v (seedCV_bound u hu) (seedCV_bound v hv)).mpr hconf
    exact seedCV_pack.2 u hu v hv huv hcl

theorem seedPoints_length : seedPoints.length = 1120 := by
  decide

theorem p5SeedD6_packing :
    ∃ S : List (Z7Point 6), p5Z7Packing 6 S ∧ S.length = 1120 :=
  ⟨seedPoints, seedPoints_packing, seedPoints_length⟩

end Pod5

#print axioms Pod5.p5Cyc_self
#print axioms Pod5.close_iff_CClose
#print axioms Pod5.CV.close_self
#print axioms Pod5.CV.close_symm
#print axioms Pod5.cvClose_iff_point
#print axioms Pod5.pack_append
#print axioms Pod5.pack_map_cons
#print axioms Pod5.okPairs_spec
#print axioms Pod5.okCrossLeaf_spec
#print axioms Pod5.WFb5_sound
#print axioms Pod5.checkW0_sound
#print axioms Pod5.checkC0_sound
#print axioms Pod5.checkW1_sound
#print axioms Pod5.checkC1_sound
#print axioms Pod5.checkW2_sound
#print axioms Pod5.checkC2_sound
#print axioms Pod5.checkW3_sound
#print axioms Pod5.checkC3_sound
#print axioms Pod5.checkW4_sound
#print axioms Pod5.checkC4_sound
#print axioms Pod5.checkW5_sound
#print axioms Pod5.checkC5_sound
#print axioms Pod5.seedWFb
#print axioms Pod5.seedWF
#print axioms Pod5.seedCheck
#print axioms Pod5.seedCV_pack
#print axioms Pod5.seedPoints_nodup
#print axioms Pod5.seedPoints_packing
#print axioms Pod5.seedPoints_length
#print axioms Pod5.p5SeedD6_packing

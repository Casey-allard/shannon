/-!
# `BaseV8.lean` — Standalone Pure Lean 4.32.2 Staging Foundation (Gate v8)

Zero external imports (Lean 4.32.2 `Init` only). Zero Mathlib, zero `sorry`,
zero `admit`, zero `native_decide`, zero custom axioms.

Provides reusable definitions and kernel-checked lemmas for Round-2 Pod 5
(Gate v8) formalizations:

1. `SimpleGraph V` — symmetric, irreflexive relation with extensionality,
   `bot`, `top`, `ofBoolAdj`, `DecidableRel` instances.
2. `IsIndepSet`, `IsClique`, `IsIndepList`, `isIndepListBool` (sound & complete),
   and `Nat`-bitmask checker `isIndepMaskBool` (sound).
3. Graph complement (`ᶜ`), strong product (`⊠`), strong power (`StrongPowV`,
   `strongPow`), and disjoint union (`disjointUnion`, `⊕g`), with
   commutativity, associativity, congruence, and diagonal independent set in
   `G ⊠ Gᶜ`.
4. `GraphHom`, `GraphIso` (`≃g`), and co-homomorphism `CoHom G H := GraphHom Gᶜ Hᶜ`
   (`G ≤g H`) with reflexivity, transitivity, strong-product monotonicity,
   independent-set preservation, injectivity on independent sets, and
   decidable Boolean checkers.
5. Standard Gate v8 graphs (`Kbar`, `K`, `K1`, `K2`, `pathGraph`, `P3`, `P6`,
   `cycleGraph`, `C4`, `C5`, `C7`, `C9`, `C11`, `C13`, `C7bar`, `C9bar`,
   `C7barUnionK1`, `petersenGraph` / `Pet`, `Petbar`, `paleyGraph17`) with
   kernel-checked co-homomorphism witnesses (`P3 ≤g Kbar 2`, `C4 ≤g Kbar 2`,
   `P6 ≤g Kbar 3`, `Kbar 3 ≤g P6`, `P6 ≤g C7`, `C7bar ≤g C5`, `C9bar ≤g C7bar`,
   `K2 ≤g C9bar`, `C7 ≤g C9`, `Kbar 4 ≤g Pet`, `Kbar 2 ≤g Petbar`,
   `C7bar ≤g C7barUnionK1`, `K1 ≤g C7barUnionK1`).
6. `ExactRat` — self-contained arbitrary-precision rational arithmetic
   (`num : Int`, `den : Nat`, `den_pos : 0 < den`) with setoid-free exact
   cross-multiplication equivalence `equiv`, order `le`/`lt`, field laws,
   list summation / dot product helpers, `sqrt`-bound certificate helpers
   (`0 ≤ q ∧ m ≤ q²`), and Vrana anti-blocking weight-validity helpers.
-/

namespace BaseV8

universe u v w z

/-! ## 1. Core `SimpleGraph` Structure -/

/-- A simple (undirected, loopless) graph on vertex type `V`. -/
@[ext]
structure SimpleGraph (V : Type u) where
  Adj : V → V → Prop
  symm : ∀ {a b : V}, Adj a b → Adj b a
  loopless : ∀ a : V, ¬ Adj a a

namespace SimpleGraph

theorem adj_symm {V : Type u} (G : SimpleGraph V) {a b : V} (h : G.Adj a b) : G.Adj b a :=
  G.symm h

theorem adj_comm {V : Type u} (G : SimpleGraph V) (a b : V) : G.Adj a b ↔ G.Adj b a :=
  ⟨G.symm, G.symm⟩

theorem not_adj_self {V : Type u} (G : SimpleGraph V) (a : V) : ¬ G.Adj a a :=
  G.loopless a

theorem irrefl {V : Type u} (G : SimpleGraph V) {a : V} : ¬ G.Adj a a :=
  G.loopless a

theorem ne_of_adj {V : Type u} (G : SimpleGraph V) {a b : V} (h : G.Adj a b) : a ≠ b := by
  intro hab
  subst hab
  exact G.loopless a h

theorem ne_of_adj_symm {V : Type u} (G : SimpleGraph V) {a b : V} (h : G.Adj a b) : b ≠ a :=
  (G.ne_of_adj h).symm

/-- Empty (edgeless) simple graph on `V`. -/
def bot (V : Type u) : SimpleGraph V where
  Adj _ _ := False
  symm h := h
  loopless _ h := h

/-- Complete simple graph on `V`. -/
def top (V : Type u) : SimpleGraph V where
  Adj a b := a ≠ b
  symm h := h.symm
  loopless _ h := h rfl

@[simp]
theorem bot_adj {V : Type u} (a b : V) : (bot V).Adj a b ↔ False := Iff.rfl

@[simp]
theorem top_adj {V : Type u} (a b : V) : (top V).Adj a b ↔ a ≠ b := Iff.rfl

instance instDecidableRelBot {V : Type u} : DecidableRel (bot V).Adj :=
  fun _ _ => isFalse id

instance instDecidableRelTop {V : Type u} [DecidableEq V] : DecidableRel (top V).Adj :=
  fun a b => inferInstanceAs (Decidable (a ≠ b))

/-- Construct a `SimpleGraph (Fin n)` from a symmetric, irreflexive Boolean function. -/
def ofBoolAdj {n : Nat} (f : Fin n → Fin n → Bool)
    (hsymm : ∀ a b : Fin n, f a b = f b a)
    (hloop : ∀ a : Fin n, f a a = false) : SimpleGraph (Fin n) where
  Adj a b := f a b = true
  symm h := by rw [hsymm]; exact h
  loopless a h := by rw [hloop a] at h; cases h

instance instDecidableRelOfBoolAdj {n : Nat} (f : Fin n → Fin n → Bool)
    (hsymm : ∀ a b : Fin n, f a b = f b a)
    (hloop : ∀ a : Fin n, f a a = false) : DecidableRel (ofBoolAdj f hsymm hloop).Adj :=
  fun a b => inferInstanceAs (Decidable (f a b = true))

/-! ## 2. Independent Sets and Cliques -/

/-- A predicate `s : V → Prop` is an independent set of `G`. -/
def IsIndepSet {V : Type u} (G : SimpleGraph V) (s : V → Prop) : Prop :=
  ∀ ⦃a b : V⦄, s a → s b → a ≠ b → ¬ G.Adj a b

/-- A predicate `s : V → Prop` is a clique of `G`. -/
def IsClique {V : Type u} (G : SimpleGraph V) (s : V → Prop) : Prop :=
  ∀ ⦃a b : V⦄, s a → s b → a ≠ b → G.Adj a b

theorem isIndepSet_iff {V : Type u} (G : SimpleGraph V) (s : V → Prop) :
    G.IsIndepSet s ↔ ∀ ⦃a b : V⦄, s a → s b → G.Adj a b → False := by
  constructor
  · intro h a b ha hb hadj
    exact h ha hb (G.ne_of_adj hadj) hadj
  · intro h a b ha hb _ hadj
    exact h ha hb hadj

theorem isIndepSet_empty {V : Type u} (G : SimpleGraph V) : G.IsIndepSet (fun _ => False) :=
  fun _ _ ha => False.elim ha

theorem isClique_empty {V : Type u} (G : SimpleGraph V) : G.IsClique (fun _ => False) :=
  fun _ _ ha => False.elim ha

theorem isIndepSet_singleton {V : Type u} (G : SimpleGraph V) (x : V) :
    G.IsIndepSet (fun v => v = x) := by
  intro a b ha hb hne
  subst ha
  subst hb
  exact False.elim (hne rfl)

theorem isClique_singleton {V : Type u} (G : SimpleGraph V) (x : V) :
    G.IsClique (fun v => v = x) := by
  intro a b ha hb hne
  subst ha
  subst hb
  exact False.elim (hne rfl)

theorem isIndepSet_mono {V : Type u} (G : SimpleGraph V) {s t : V → Prop}
    (hst : ∀ v, s v → t v) (ht : G.IsIndepSet t) : G.IsIndepSet s :=
  fun _ _ ha hb hne => ht (hst _ ha) (hst _ hb) hne

theorem isClique_mono {V : Type u} (G : SimpleGraph V) {s t : V → Prop}
    (hst : ∀ v, s v → t v) (ht : G.IsClique t) : G.IsClique s :=
  fun _ _ ha hb hne => ht (hst _ ha) (hst _ hb) hne

theorem isIndepSet_bot {V : Type u} (s : V → Prop) : (bot V).IsIndepSet s :=
  fun _ _ _ _ _ h => h

theorem isClique_top {V : Type u} (s : V → Prop) : (top V).IsClique s :=
  fun _ _ _ _ hne => hne

/-- A list of distinct, pairwise non-adjacent vertices of `G`. -/
def IsIndepList {V : Type u} (G : SimpleGraph V) (xs : List V) : Prop :=
  xs.Nodup ∧ xs.Pairwise (fun a b => ¬ G.Adj a b)

theorem isIndepList_to_isIndepSet {V : Type u} (G : SimpleGraph V) {xs : List V}
    (h : G.IsIndepList xs) : G.IsIndepSet (fun v => v ∈ xs) := by
  intro a b ha hb hne hadj
  have hpw := h.2
  clear h
  induction xs with
  | nil => cases ha
  | cons x rest ih =>
    rw [List.pairwise_cons] at hpw
    rcases List.mem_cons.mp ha with rfl | ha'
    · rcases List.mem_cons.mp hb with rfl | hb'
      · exact hne rfl
      · exact hpw.1 b hb' hadj
    · rcases List.mem_cons.mp hb with rfl | hb'
      · exact hpw.1 a ha' (G.symm hadj)
      · exact ih ha' hb' hpw.2

/-- Boolean checker for non-adjacency to every element of a list. -/
def allNonAdjBool {V : Type u} (G : SimpleGraph V) [DecidableEq V] [DecidableRel G.Adj]
    (x : V) : List V → Bool
  | [] => true
  | y :: rest => decide (x ≠ y) && decide (¬ G.Adj x y) && allNonAdjBool G x rest

theorem allNonAdjBool_eq_true_iff {V : Type u} (G : SimpleGraph V)
    [DecidableEq V] [DecidableRel G.Adj] (x : V) (ys : List V) :
    allNonAdjBool G x ys = true ↔ ∀ y ∈ ys, x ≠ y ∧ ¬ G.Adj x y := by
  induction ys with
  | nil => simp [allNonAdjBool]
  | cons y rest ih =>
    simp [allNonAdjBool, Bool.and_eq_true, ih]

/-- Decidable Boolean checker for `IsIndepList`. -/
def isIndepListBool {V : Type u} (G : SimpleGraph V) [DecidableEq V] [DecidableRel G.Adj] :
    List V → Bool
  | [] => true
  | x :: rest => allNonAdjBool G x rest && isIndepListBool G rest

theorem isIndepListBool_sound {V : Type u} (G : SimpleGraph V)
    [DecidableEq V] [DecidableRel G.Adj] {xs : List V}
    (h : isIndepListBool G xs = true) : G.IsIndepList xs := by
  induction xs with
  | nil => exact ⟨List.Pairwise.nil, List.Pairwise.nil⟩
  | cons x rest ih =>
    simp only [isIndepListBool, Bool.and_eq_true] at h
    have hall := (allNonAdjBool_eq_true_iff G x rest).mp h.1
    have hrest := ih h.2
    refine ⟨?_, ?_⟩
    · rw [List.Nodup, List.pairwise_cons]
      exact ⟨fun y hy => (hall y hy).1, hrest.1⟩
    · rw [List.pairwise_cons]
      exact ⟨fun y hy => (hall y hy).2, hrest.2⟩

theorem isIndepListBool_complete {V : Type u} (G : SimpleGraph V)
    [DecidableEq V] [DecidableRel G.Adj] {xs : List V}
    (h : G.IsIndepList xs) : isIndepListBool G xs = true := by
  rcases h with ⟨hnodup, hpw⟩
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    rw [List.Nodup, List.pairwise_cons] at hnodup
    rw [List.pairwise_cons] at hpw
    simp only [isIndepListBool, Bool.and_eq_true]
    refine ⟨?_, ih hnodup.2 hpw.2⟩
    exact (allNonAdjBool_eq_true_iff G x rest).mpr (fun y hy => ⟨hnodup.1 y hy, hpw.1 y hy⟩)

theorem isIndepListBool_iff {V : Type u} (G : SimpleGraph V)
    [DecidableEq V] [DecidableRel G.Adj] (xs : List V) :
    isIndepListBool G xs = true ↔ G.IsIndepList xs :=
  ⟨isIndepListBool_sound G, isIndepListBool_complete G⟩

/-- Bitmask membership predicate for `Nat` masks over `Fin n`. -/
def maskMem {n : Nat} (mask : Nat) (v : Fin n) : Prop :=
  mask.testBit v.val = true

/-- Check whether `mask` has no pair of distinct adjacent vertices in `G`. -/
def isIndepMaskAux {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    (mask : Nat) (a : Nat) : Nat → Bool
  | 0 => true
  | b + 1 =>
    let ok :=
      if ha : a < n then
        if hb : b < n then
          if a = b then true
          else if mask.testBit a && mask.testBit b then decide (¬ G.Adj ⟨a, ha⟩ ⟨b, hb⟩)
          else true
        else true
      else true
    ok && isIndepMaskAux G mask a b

def isIndepMaskRows {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    (mask : Nat) : Nat → Bool
  | 0 => true
  | a + 1 => isIndepMaskAux G mask a n && isIndepMaskRows G mask a

def isIndepMaskBool {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    (mask : Nat) : Bool :=
  isIndepMaskRows G mask n

private theorem isIndepMaskAux_sound {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    (mask a k : Nat) (ha : a < n)
    (h : isIndepMaskAux G mask a k = true) :
    ∀ (b : Nat) (hb : b < n), b < k → a ≠ b →
      mask.testBit a = true → mask.testBit b = true → ¬ G.Adj ⟨a, ha⟩ ⟨b, hb⟩ := by
  induction k with
  | zero => intro _ _ hlt; cases hlt
  | succ k ih =>
    simp only [isIndepMaskAux, Bool.and_eq_true] at h
    intro b hb hlt hne hta htb
    by_cases hbk : b = k
    · subst hbk
      have h1 := h.1
      rw [dif_pos ha, dif_pos hb, if_neg hne, hta, htb] at h1
      simpa using h1
    · exact ih h.2 b hb (Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hlt) hbk) hne hta htb

private theorem isIndepMaskRows_sound {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    (mask k : Nat) (h : isIndepMaskRows G mask k = true) :
    ∀ (a b : Fin n), a.val < k → a ≠ b →
      mask.testBit a.val = true → mask.testBit b.val = true → ¬ G.Adj a b := by
  induction k with
  | zero => intro a _ hlt; cases hlt
  | succ k ih =>
    simp only [isIndepMaskRows, Bool.and_eq_true] at h
    intro a b hlt hne hta htb
    by_cases hak : a.val = k
    · have hne' : a.val ≠ b.val := fun heq => hne (Fin.ext heq)
      have := isIndepMaskAux_sound G mask k n (by omega) h.1 b.val b.isLt b.isLt
        (by rw [← hak]; exact hne') (by rw [← hak]; exact hta) htb
      have hfa : (⟨k, by omega⟩ : Fin n) = a := Fin.ext hak.symm
      rw [hfa] at this
      exact this
    · exact ih h.2 a b (Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hlt) hak) hne hta htb

theorem isIndepMaskBool_sound {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    {mask : Nat} (h : isIndepMaskBool G mask = true) :
    G.IsIndepSet (maskMem mask) := by
  intro a b ha hb hne
  exact isIndepMaskRows_sound G mask n h a b a.isLt hne ha hb

/-- Count the number of set bits in `mask` over `{0, …, n-1}`. -/
def maskPopCount (mask : Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => (if mask.testBit k then 1 else 0) + maskPopCount mask k

/-! ## 3. Complement, Strong Product, Strong Power, Disjoint Union -/

/-- Graph complement `Gᶜ`: distinct vertices are adjacent iff non-adjacent in `G`. -/
def compl {V : Type u} (G : SimpleGraph V) : SimpleGraph V where
  Adj a b := a ≠ b ∧ ¬ G.Adj a b
  symm := fun ⟨hne, hna⟩ => ⟨hne.symm, fun h => hna (G.symm h)⟩
  loopless := fun _ ⟨hne, _⟩ => hne rfl

postfix:max "ᶜ" => SimpleGraph.compl

@[simp]
theorem compl_adj {V : Type u} (G : SimpleGraph V) (a b : V) :
    Gᶜ.Adj a b ↔ a ≠ b ∧ ¬ G.Adj a b := Iff.rfl

instance instDecidableRelCompl {V : Type u} (G : SimpleGraph V)
    [DecidableEq V] [DecidableRel G.Adj] : DecidableRel Gᶜ.Adj :=
  fun a b => inferInstanceAs (Decidable (a ≠ b ∧ ¬ G.Adj a b))

theorem compl_compl {V : Type u} (G : SimpleGraph V) : Gᶜᶜ = G := by
  ext a b
  simp only [compl_adj]
  constructor
  · intro ⟨hne, h⟩
    by_cases hadj : G.Adj a b
    · exact hadj
    · exact False.elim (h ⟨hne, hadj⟩)
  · intro hadj
    exact ⟨G.ne_of_adj hadj, fun ⟨_, hna⟩ => hna hadj⟩

@[simp]
theorem compl_bot {V : Type u} : (bot V)ᶜ = top V := by
  ext a b
  simp [compl_adj, bot_adj, top_adj]

@[simp]
theorem compl_top {V : Type u} : (top V)ᶜ = bot V := by
  ext a b
  simp only [compl_adj, top_adj, bot_adj]
  constructor
  · intro ⟨hne, h⟩; exact h hne
  · intro h; exact False.elim h

theorem isIndepSet_compl_iff_isClique {V : Type u} (G : SimpleGraph V) (s : V → Prop) :
    Gᶜ.IsIndepSet s ↔ G.IsClique s := by
  constructor
  · intro h a b ha hb hne
    by_cases hadj : G.Adj a b
    · exact hadj
    · exact False.elim (h ha hb hne ⟨hne, hadj⟩)
  · intro h a b ha hb hne ⟨_, hna⟩
    exact hna (h ha hb hne)

theorem isClique_compl_iff_isIndepSet {V : Type u} (G : SimpleGraph V) (s : V → Prop) :
    Gᶜ.IsClique s ↔ G.IsIndepSet s := by
  constructor
  · intro h a b ha hb hne
    exact (h ha hb hne).2
  · intro h a b ha hb hne
    exact ⟨hne, h ha hb hne⟩

/-- Strong graph product `G ⊠ H` on `V × W`. -/
def strongProd {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) : SimpleGraph (V × W) where
  Adj p q :=
    p ≠ q ∧ (G.Adj p.1 q.1 ∨ p.1 = q.1) ∧ (H.Adj p.2 q.2 ∨ p.2 = q.2)
  symm := by
    rintro p q ⟨hne, h1, h2⟩
    refine ⟨hne.symm, ?_, ?_⟩
    · rcases h1 with h1 | h1
      · exact Or.inl (G.symm h1)
      · exact Or.inr h1.symm
    · rcases h2 with h2 | h2
      · exact Or.inl (H.symm h2)
      · exact Or.inr h2.symm
  loopless := fun _ ⟨hne, _⟩ => hne rfl

infixl:70 " ⊠ " => SimpleGraph.strongProd

@[simp]
theorem strongProd_adj {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) (p q : V × W) :
    (G ⊠ H).Adj p q ↔
      p ≠ q ∧ (G.Adj p.1 q.1 ∨ p.1 = q.1) ∧ (H.Adj p.2 q.2 ∨ p.2 = q.2) := Iff.rfl

instance instDecidableRelStrongProd {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W)
    [DecidableEq V] [DecidableEq W] [DecidableRel G.Adj] [DecidableRel H.Adj] :
    DecidableRel (G ⊠ H).Adj :=
  fun p q => inferInstanceAs
    (Decidable (p ≠ q ∧ (G.Adj p.1 q.1 ∨ p.1 = q.1) ∧ (H.Adj p.2 q.2 ∨ p.2 = q.2)))

theorem strongProd_isIndepSet_prod {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W)
    {s : V → Prop} {t : W → Prop}
    (hs : G.IsIndepSet s) (ht : H.IsIndepSet t) :
    (G ⊠ H).IsIndepSet (fun p => s p.1 ∧ t p.2) := by
  intro p q hp hq hne ⟨_, h1, h2⟩
  rcases h1 with h1 | h1
  · exact hs hp.1 hq.1 (G.ne_of_adj h1) h1
  · rcases h2 with h2 | h2
    · exact ht hp.2 hq.2 (H.ne_of_adj h2) h2
    · exact hne (Prod.ext h1 h2)

/-- Complement duality diagonal witness: `{(v, v) | v : V}` is independent in `G ⊠ Gᶜ`. -/
theorem diag_isIndepSet_strongProd_compl {V : Type u} (G : SimpleGraph V) :
    (G ⊠ Gᶜ).IsIndepSet (fun p => p.1 = p.2) := by
  intro p q hp hq hne ⟨_, h1, h2⟩
  rcases p with ⟨a, a'⟩
  rcases q with ⟨b, b'⟩
  dsimp at hp hq h1 h2
  subst hp
  subst hq
  have hab : a ≠ b := fun h => hne (by subst h; rfl)
  rcases h1 with h1 | h1
  · rcases h2 with ⟨_, hna⟩ | h2
    · exact hna h1
    · exact hab h2
  · exact hab h1

/-- Disjoint union `G ⊕g H` on `Sum V W` (for graphs such as `Cbar_7 ⊔ K_1`). -/
def disjointUnion {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) : SimpleGraph (Sum V W) where
  Adj
    | .inl a, .inl b => G.Adj a b
    | .inr a, .inr b => H.Adj a b
    | .inl _, .inr _ => False
    | .inr _, .inl _ => False
  symm := by
    intro a b h
    cases a <;> cases b <;> first | exact G.symm h | exact H.symm h | exact h
  loopless := by
    intro a h
    cases a with
    | inl v => exact G.loopless v h
    | inr w => exact H.loopless w h

infixl:65 " ⊕g " => SimpleGraph.disjointUnion

instance instDecidableRelDisjointUnion {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W)
    [DecidableRel G.Adj] [DecidableRel H.Adj] :
    DecidableRel (G ⊕g H).Adj := by
  intro a b
  cases a <;> cases b <;> dsimp [disjointUnion] <;> infer_instance

theorem isIndepSet_disjointUnion {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W)
    {s : V → Prop} {t : W → Prop}
    (hs : G.IsIndepSet s) (ht : H.IsIndepSet t) :
    (G ⊕g H).IsIndepSet (fun x => match x with | .inl a => s a | .inr b => t b) := by
  intro a b ha hb hne hadj
  cases a with
  | inl a =>
    cases b with
    | inl b => exact hs ha hb (fun h => hne (congrArg Sum.inl h)) hadj
    | inr _ => exact hadj
  | inr a =>
    cases b with
    | inl _ => exact hadj
    | inr b => exact ht ha hb (fun h => hne (congrArg Sum.inr h)) hadj

/-- `d`-fold strong product vertex type. -/
def StrongPowV (V : Type u) : Nat → Type u
  | 0 => PUnit
  | d + 1 => V × StrongPowV V d

/-- `d`-fold strong product graph `G^{⊠ d}`. -/
def strongPow {V : Type u} (G : SimpleGraph V) : (d : Nat) → SimpleGraph (StrongPowV V d)
  | 0 => bot PUnit
  | d + 1 => G ⊠ strongPow G d

/-- `d`-fold strong product directly on `Fin d → V` (coordinatewise form). -/
def strongPowPi {V : Type u} (G : SimpleGraph V) (d : Nat) : SimpleGraph (Fin d → V) where
  Adj x y := x ≠ y ∧ ∀ i : Fin d, G.Adj (x i) (y i) ∨ x i = y i
  symm := by
    rintro x y ⟨hne, h⟩
    refine ⟨hne.symm, fun i => ?_⟩
    rcases h i with hi | hi
    · exact Or.inl (G.symm hi)
    · exact Or.inr hi.symm
  loopless := fun _ ⟨hne, _⟩ => hne rfl

/-! ## 4. Graph Homomorphisms, Isomorphisms, and Co-Homomorphisms -/

/-- A graph homomorphism `f : G →g H` preserves adjacency. -/
structure GraphHom {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  map_adj : ∀ {a b : V}, G.Adj a b → H.Adj (toFun a) (toFun b)

infixr:25 " →g " => SimpleGraph.GraphHom

namespace GraphHom

def id {V : Type u} (G : SimpleGraph V) : G →g G where
  toFun v := v
  map_adj h := h

def comp {V : Type u} {W : Type v} {X : Type w}
    {G : SimpleGraph V} {H : SimpleGraph W} {K : SimpleGraph X}
    (g : H →g K) (f : G →g H) : G →g K where
  toFun v := g.toFun (f.toFun v)
  map_adj h := g.map_adj (f.map_adj h)

/-- Construct a `GraphHom` on finite graphs by checking a Boolean predicate. -/
def checkBool {n m : Nat} (G : SimpleGraph (Fin n)) (H : SimpleGraph (Fin m))
    [DecidableRel G.Adj] [DecidableRel H.Adj] (f : Fin n → Fin m) : Bool :=
  (List.finRange n).all fun a =>
    (List.finRange n).all fun b =>
      !decide (G.Adj a b) || decide (H.Adj (f a) (f b))

theorem checkBool_sound {n m : Nat} (G : SimpleGraph (Fin n)) (H : SimpleGraph (Fin m))
    [DecidableRel G.Adj] [DecidableRel H.Adj] (f : Fin n → Fin m)
    (h : checkBool G H f = true) :
    ∀ {a b : Fin n}, G.Adj a b → H.Adj (f a) (f b) := by
  intro a b hab
  simp only [checkBool, List.all_eq_true, Bool.or_eq_true, Bool.not_eq_true',
    decide_eq_false_iff_not, decide_eq_true_eq] at h
  have := h a (List.mem_finRange a) b (List.mem_finRange b)
  rcases this with hna | hok
  · exact False.elim (hna hab)
  · exact hok

def ofCheckBool {n m : Nat} (G : SimpleGraph (Fin n)) (H : SimpleGraph (Fin m))
    [DecidableRel G.Adj] [DecidableRel H.Adj] (f : Fin n → Fin m)
    (h : checkBool G H f = true) : G →g H where
  toFun := f
  map_adj := checkBool_sound G H f h

end GraphHom

/-- A graph isomorphism `G ≃g H`. -/
structure GraphIso {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  invFun : W → V
  left_inv : ∀ v : V, invFun (toFun v) = v
  right_inv : ∀ w : W, toFun (invFun w) = w
  map_adj_iff : ∀ a b : V, H.Adj (toFun a) (toFun b) ↔ G.Adj a b

infix:25 " ≃g " => SimpleGraph.GraphIso

namespace GraphIso

def refl {V : Type u} (G : SimpleGraph V) : G ≃g G where
  toFun v := v
  invFun v := v
  left_inv _ := rfl
  right_inv _ := rfl
  map_adj_iff _ _ := Iff.rfl

def symm {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) : H ≃g G where
  toFun := e.invFun
  invFun := e.toFun
  left_inv := e.right_inv
  right_inv := e.left_inv
  map_adj_iff a b := by
    have := e.map_adj_iff (e.invFun a) (e.invFun b)
    rw [e.right_inv a, e.right_inv b] at this
    exact this.symm

def trans {V : Type u} {W : Type v} {X : Type w}
    {G : SimpleGraph V} {H : SimpleGraph W} {K : SimpleGraph X}
    (e₁ : G ≃g H) (e₂ : H ≃g K) : G ≃g K where
  toFun v := e₂.toFun (e₁.toFun v)
  invFun x := e₁.invFun (e₂.invFun x)
  left_inv v := by rw [e₂.left_inv, e₁.left_inv]
  right_inv x := by rw [e₁.right_inv, e₂.right_inv]
  map_adj_iff a b := (e₂.map_adj_iff _ _).trans (e₁.map_adj_iff a b)

end GraphIso

/-- Strong-product commutativity isomorphism `G ⊠ H ≃g H ⊠ G`. -/
def strongProdComm {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) : (G ⊠ H) ≃g (H ⊠ G) where
  toFun p := (p.2, p.1)
  invFun q := (q.2, q.1)
  left_inv _ := rfl
  right_inv _ := rfl
  map_adj_iff p q := by
    simp only [strongProd_adj]
    constructor
    · rintro ⟨hne, h2, h1⟩
      exact ⟨fun heq => hne (by subst heq; rfl), h1, h2⟩
    · rintro ⟨hne, h1, h2⟩
      exact ⟨fun heq => hne (Prod.ext (congrArg Prod.snd heq) (congrArg Prod.fst heq)), h2, h1⟩

/-- Strong-product associativity isomorphism `(G ⊠ H) ⊠ K ≃g G ⊠ (H ⊠ K)`. -/
def strongProdAssoc {V : Type u} {W : Type v} {X : Type w}
    (G : SimpleGraph V) (H : SimpleGraph W) (K : SimpleGraph X) :
    ((G ⊠ H) ⊠ K) ≃g (G ⊠ (H ⊠ K)) where
  toFun p := (p.1.1, (p.1.2, p.2))
  invFun q := ((q.1, q.2.1), q.2.2)
  left_inv _ := rfl
  right_inv _ := rfl
  map_adj_iff p q := by
    rcases p with ⟨⟨a1, b1⟩, c1⟩
    rcases q with ⟨⟨a2, b2⟩, c2⟩
    simp only [strongProd_adj]
    constructor
    · rintro ⟨hne, ha, hbc⟩
      have h1 : G.Adj a1 a2 ∨ a1 = a2 := ha
      have h2 : H.Adj b1 b2 ∨ b1 = b2 := by
        rcases hbc with ⟨_, hb, _⟩ | heq
        · exact hb
        · exact Or.inr (congrArg Prod.fst heq)
      have h3 : K.Adj c1 c2 ∨ c1 = c2 := by
        rcases hbc with ⟨_, _, hc⟩ | heq
        · exact hc
        · exact Or.inr (congrArg Prod.snd heq)
      refine ⟨fun heq => hne (by cases heq; rfl), ?_, h3⟩
      by_cases hab : (a1, b1) = (a2, b2)
      · exact Or.inr hab
      · exact Or.inl ⟨hab, h1, h2⟩
    · rintro ⟨hne, hab, h3⟩
      have h1 : G.Adj a1 a2 ∨ a1 = a2 := by
        rcases hab with ⟨_, ha, _⟩ | heq
        · exact ha
        · exact Or.inr (congrArg Prod.fst heq)
      have h2 : H.Adj b1 b2 ∨ b1 = b2 := by
        rcases hab with ⟨_, _, hb⟩ | heq
        · exact hb
        · exact Or.inr (congrArg Prod.snd heq)
      refine ⟨fun heq => hne (by cases heq; rfl), h1, ?_⟩
      by_cases hbc : (b1, c1) = (b2, c2)
      · exact Or.inr hbc
      · exact Or.inl ⟨hbc, h2, h3⟩

/-- Co-homomorphism `G ≤g H` in the Shannon/Vrana preorder: a graph homomorphism `Gᶜ →g Hᶜ`.
Equivalently, distinct non-adjacent vertices of `G` map to distinct non-adjacent vertices of `H`,
so `f` maps independent sets of `G` injectively to independent sets of `H`. -/
def CoHom {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) : Type (max u v) :=
  Gᶜ →g Hᶜ

infix:50 " ≤g " => SimpleGraph.CoHom

namespace CoHom

def refl {V : Type u} (G : SimpleGraph V) : G ≤g G :=
  GraphHom.id Gᶜ

def comp {V : Type u} {W : Type v} {X : Type w}
    {G : SimpleGraph V} {H : SimpleGraph W} {K : SimpleGraph X}
    (g : H ≤g K) (f : G ≤g H) : G ≤g K :=
  GraphHom.comp g f

def ofIso {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) : G ≤g H where
  toFun := e.toFun
  map_adj := fun ⟨hne, hna⟩ =>
    ⟨fun heq => hne (by
        have := congrArg e.invFun heq
        rw [e.left_inv, e.left_inv] at this
        exact this),
     fun hadj => hna ((e.map_adj_iff _ _).mp hadj)⟩

theorem map_ne_of_nonadj {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {a b : V} (hne : a ≠ b) (hna : ¬ G.Adj a b) : f.toFun a ≠ f.toFun b :=
  (f.map_adj ⟨hne, hna⟩).1

theorem map_nonadj {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {a b : V} (hne : a ≠ b) (hna : ¬ G.Adj a b) : ¬ H.Adj (f.toFun a) (f.toFun b) :=
  (f.map_adj ⟨hne, hna⟩).2

theorem injective_on_indep {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {s : V → Prop} (hs : G.IsIndepSet s)
    {a b : V} (ha : s a) (hb : s b) (heq : f.toFun a = f.toFun b) : a = b := by
  by_cases hab : a = b
  · exact hab
  · exact False.elim (f.map_ne_of_nonadj hab (hs ha hb hab) heq)

/-- Image of an independent set under a co-homomorphism is an independent set. -/
theorem map_isIndepSet {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {s : V → Prop} (hs : G.IsIndepSet s) :
    H.IsIndepSet (fun w => ∃ v, s v ∧ f.toFun v = w) := by
  rintro w₁ w₂ ⟨a, ha, rfl⟩ ⟨b, hb, rfl⟩ hne
  have hab : a ≠ b := fun h => hne (congrArg f.toFun h)
  exact f.map_nonadj hab (hs ha hb hab)

/-- Mapping an `IsIndepList` through a co-homomorphism preserves `IsIndepList` and length. -/
theorem map_isIndepList {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : G ≤g H) {xs : List V} (h : G.IsIndepList xs) :
    H.IsIndepList (xs.map f.toFun) := by
  rcases h with ⟨hnodup, hpw⟩
  induction xs with
  | nil => exact ⟨List.Pairwise.nil, List.Pairwise.nil⟩
  | cons x rest ih =>
    rw [List.Nodup, List.pairwise_cons] at hnodup
    rw [List.pairwise_cons] at hpw
    have hrest := ih hnodup.2 hpw.2
    refine ⟨?_, ?_⟩
    · rw [List.map_cons, List.Nodup, List.pairwise_cons]
      refine ⟨?_, hrest.1⟩
      intro w hw
      rcases List.mem_map.mp hw with ⟨y, hy, rfl⟩
      exact f.map_ne_of_nonadj (hnodup.1 y hy) (hpw.1 y hy)
    · rw [List.map_cons, List.pairwise_cons]
      refine ⟨?_, hrest.2⟩
      intro w hw
      rcases List.mem_map.mp hw with ⟨y, hy, rfl⟩
      exact f.map_nonadj (hnodup.1 y hy) (hpw.1 y hy)

/-- Strong-product functoriality of co-homomorphisms: `G₁ ≤g H₁` and `G₂ ≤g H₂` imply
`G₁ ⊠ G₂ ≤g H₁ ⊠ H₂`. -/
def strongProdMap {V₁ : Type u} {V₂ : Type v} {W₁ : Type w} {W₂ : Type z}
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    {H₁ : SimpleGraph W₁} {H₂ : SimpleGraph W₂}
    (f₁ : G₁ ≤g H₁) (f₂ : G₂ ≤g H₂) : (G₁ ⊠ G₂) ≤g (H₁ ⊠ H₂) where
  toFun p := (f₁.toFun p.1, f₂.toFun p.2)
  map_adj := by
    rintro ⟨a1, b1⟩ ⟨a2, b2⟩ ⟨hne, hna⟩
    by_cases ha : a1 = a2
    · subst ha
      have hb : b1 ≠ b2 := fun h => hne (by subst h; rfl)
      have hnb : ¬ G₂.Adj b1 b2 := fun h => hna ⟨hne, Or.inr rfl, Or.inl h⟩
      have hfb := f₂.map_adj ⟨hb, hnb⟩
      exact ⟨fun h => hfb.1 (congrArg Prod.snd h),
             fun ⟨_, _, hh2⟩ => by
               rcases hh2 with hh2 | hh2
               · exact hfb.2 hh2
               · exact hfb.1 hh2⟩
    · by_cases hga : G₁.Adj a1 a2
      · by_cases hb : b1 = b2
        · subst hb
          -- Wait: if G₁.Adj a1 a2 and b1=b2, then (a1,b1) and (a2,b1) ARE adjacent in G₁⊠G₂!
          exact False.elim (hna ⟨hne, Or.inl hga, Or.inr rfl⟩)
        · have hnb : ¬ G₂.Adj b1 b2 := fun h => hna ⟨hne, Or.inl hga, Or.inl h⟩
          have hfb := f₂.map_adj ⟨hb, hnb⟩
          exact ⟨fun h => hfb.1 (congrArg Prod.snd h),
                 fun ⟨_, _, hh2⟩ => by
                   rcases hh2 with hh2 | hh2
                   · exact hfb.2 hh2
                   · exact hfb.1 hh2⟩
      · have hfa := f₁.map_adj ⟨ha, hga⟩
        exact ⟨fun h => hfa.1 (congrArg Prod.fst h),
               fun ⟨_, hh1, _⟩ => by
                 rcases hh1 with hh1 | hh1
                 · exact hfa.2 hh1
                 · exact hfa.1 hh1⟩

/-- Disjoint-union copairing of co-homomorphisms. -/
def inl {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) : G ≤g (G ⊕g H) where
  toFun := Sum.inl
  map_adj := fun ⟨hne, hna⟩ => ⟨fun h => hne (Sum.inl.inj h), hna⟩

def inr {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) : H ≤g (G ⊕g H) where
  toFun := Sum.inr
  map_adj := fun ⟨hne, hna⟩ => ⟨fun h => hne (Sum.inr.inj h), hna⟩

/-- Boolean checker for co-homomorphism `G ≤g H` on `Fin n → Fin m`. -/
def checkBool {n m : Nat} (G : SimpleGraph (Fin n)) (H : SimpleGraph (Fin m))
    [DecidableRel G.Adj] [DecidableRel H.Adj] (f : Fin n → Fin m) : Bool :=
  GraphHom.checkBool Gᶜ Hᶜ f

def ofCheckBool {n m : Nat} (G : SimpleGraph (Fin n)) (H : SimpleGraph (Fin m))
    [DecidableRel G.Adj] [DecidableRel H.Adj] (f : Fin n → Fin m)
    (h : checkBool G H f = true) : G ≤g H :=
  GraphHom.ofCheckBool Gᶜ Hᶜ f h

end CoHom

end SimpleGraph

/-! ## 5. Standard Gate v8 Graphs & Kernel-Checked Co-Homomorphisms -/

/-- Empty graph `Kbar n` (edgeless graph on `n` vertices). -/
def Kbar (n : Nat) : SimpleGraph (Fin n) := SimpleGraph.bot (Fin n)

/-- Complete graph `K n` on `n` vertices. -/
def K (n : Nat) : SimpleGraph (Fin n) := SimpleGraph.top (Fin n)

def K1 : SimpleGraph (Fin 1) := K 1
def K2 : SimpleGraph (Fin 2) := K 2

instance instDecidableRelKbar (n : Nat) : DecidableRel (Kbar n).Adj :=
  SimpleGraph.instDecidableRelBot

instance instDecidableRelK (n : Nat) : DecidableRel (K n).Adj :=
  SimpleGraph.instDecidableRelTop

instance : DecidableRel K1.Adj := instDecidableRelK 1
instance : DecidableRel K2.Adj := instDecidableRelK 2

/-- Path graph `P_n` on `Fin n`. -/
def pathGraph (n : Nat) : SimpleGraph (Fin n) where
  Adj a b := a.val + 1 = b.val ∨ b.val + 1 = a.val
  symm h := h.symm
  loopless a h := by rcases h with h | h <;> omega

instance instDecidableRelPathGraph (n : Nat) : DecidableRel (pathGraph n).Adj :=
  fun a b => inferInstanceAs (Decidable (a.val + 1 = b.val ∨ b.val + 1 = a.val))

/-- Cycle graph `C_n` on `Fin n` (for `n ≥ 3` this is the usual undirected `n`-cycle). -/
def cycleGraph (n : Nat) : SimpleGraph (Fin n) where
  Adj a b := a ≠ b ∧ ((a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val)
  symm := fun ⟨hne, h⟩ => ⟨hne.symm, h.symm⟩
  loopless := fun _ ⟨hne, _⟩ => hne rfl

instance instDecidableRelCycleGraph (n : Nat) : DecidableRel (cycleGraph n).Adj :=
  fun a b => inferInstanceAs
    (Decidable (a ≠ b ∧ ((a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val)))

def P3 : SimpleGraph (Fin 3) := pathGraph 3
def C4 : SimpleGraph (Fin 4) := cycleGraph 4
def P6 : SimpleGraph (Fin 6) := pathGraph 6
def C5 : SimpleGraph (Fin 5) := cycleGraph 5
def C7 : SimpleGraph (Fin 7) := cycleGraph 7
def C9 : SimpleGraph (Fin 9) := cycleGraph 9
def C11 : SimpleGraph (Fin 11) := cycleGraph 11
def C13 : SimpleGraph (Fin 13) := cycleGraph 13
def C7bar : SimpleGraph (Fin 7) := SimpleGraph.compl C7
def C9bar : SimpleGraph (Fin 9) := SimpleGraph.compl C9
def C7barUnionK1 : SimpleGraph (Sum (Fin 7) (Fin 1)) := SimpleGraph.disjointUnion C7bar K1

instance : DecidableRel P3.Adj := instDecidableRelPathGraph 3
instance : DecidableRel C4.Adj := instDecidableRelCycleGraph 4
instance : DecidableRel P6.Adj := instDecidableRelPathGraph 6
instance : DecidableRel C5.Adj := instDecidableRelCycleGraph 5
instance : DecidableRel C7.Adj := instDecidableRelCycleGraph 7
instance : DecidableRel C9.Adj := instDecidableRelCycleGraph 9
instance : DecidableRel C11.Adj := instDecidableRelCycleGraph 11
instance : DecidableRel C13.Adj := instDecidableRelCycleGraph 13
instance : DecidableRel C7bar.Adj := SimpleGraph.instDecidableRelCompl C7
instance : DecidableRel C9bar.Adj := SimpleGraph.instDecidableRelCompl C9
instance : DecidableRel C7barUnionK1.Adj := SimpleGraph.instDecidableRelDisjointUnion C7bar K1

/-- Standard Petersen graph `Pet` on `Fin 10`:
outer 5-cycle `0-1-2-3-4-0`, inner star `5-7-9-6-8-5`, spokes `i-(i+5)`. -/
def petersenAdjBool (a b : Fin 10) : Bool :=
  let i := a.val
  let j := b.val
  if i == j then false
  else if i < 5 && j < 5 then
    ((i + 1) % 5 == j) || ((j + 1) % 5 == i)
  else if i >= 5 && j >= 5 then
    let i' := i - 5
    let j' := j - 5
    ((i' + 2) % 5 == j') || ((j' + 2) % 5 == i')
  else if i < 5 then i + 5 == j
  else j + 5 == i

private theorem petersenAdjBool_symm : ∀ a b : Fin 10, petersenAdjBool a b = petersenAdjBool b a := by
  decide

private theorem petersenAdjBool_loop : ∀ a : Fin 10, petersenAdjBool a a = false := by
  decide

def Pet : SimpleGraph (Fin 10) :=
  SimpleGraph.ofBoolAdj petersenAdjBool petersenAdjBool_symm petersenAdjBool_loop

def Petbar : SimpleGraph (Fin 10) := SimpleGraph.compl Pet

instance : DecidableRel Pet.Adj :=
  SimpleGraph.instDecidableRelOfBoolAdj petersenAdjBool petersenAdjBool_symm petersenAdjBool_loop

instance : DecidableRel Petbar.Adj := SimpleGraph.instDecidableRelCompl Pet

/-- Paley graph `Paley(17)` on `Fin 17`: adjacent iff `a ≠ b` and `(b - a) mod 17` is a
nonzero quadratic residue (`{1, 2, 4, 8, 9, 13, 15, 16}`). -/
def isQR17 (x : Nat) : Bool :=
  let r := x % 17
  r == 1 || r == 2 || r == 4 || r == 8 || r == 9 || r == 13 || r == 15 || r == 16

def paley17AdjBool (a b : Fin 17) : Bool :=
  if a.val == b.val then false
  else isQR17 (b.val + 17 - a.val)

private theorem paley17AdjBool_symm : ∀ a b : Fin 17, paley17AdjBool a b = paley17AdjBool b a := by
  decide

private theorem paley17AdjBool_loop : ∀ a : Fin 17, paley17AdjBool a a = false := by
  decide

def Paley17 : SimpleGraph (Fin 17) :=
  SimpleGraph.ofBoolAdj paley17AdjBool paley17AdjBool_symm paley17AdjBool_loop

instance : DecidableRel Paley17.Adj :=
  SimpleGraph.instDecidableRelOfBoolAdj paley17AdjBool paley17AdjBool_symm paley17AdjBool_loop

/-! ### Kernel-checked Gate v8 Co-Homomorphisms -/

private def finMap {n m : Nat} (xs : List (Fin m)) (h : xs.length = n) (i : Fin n) : Fin m :=
  xs.get (i.cast h.symm)

def P3_coHom_Kbar2 : SimpleGraph.CoHom P3 (Kbar 2) :=
  SimpleGraph.CoHom.ofCheckBool P3 (Kbar 2) (finMap [0, 0, 1] rfl) (by decide)

def C4_coHom_Kbar2 : SimpleGraph.CoHom C4 (Kbar 2) :=
  SimpleGraph.CoHom.ofCheckBool C4 (Kbar 2) (finMap [0, 0, 1, 1] rfl) (by decide)

def P6_coHom_Kbar3 : SimpleGraph.CoHom P6 (Kbar 3) :=
  SimpleGraph.CoHom.ofCheckBool P6 (Kbar 3) (finMap [0, 0, 1, 1, 2, 2] rfl) (by decide)

def Kbar3_coHom_P6 : SimpleGraph.CoHom (Kbar 3) P6 :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 3) P6 (finMap [0, 2, 4] rfl) (by decide)

def P6_coHom_C7 : SimpleGraph.CoHom P6 C7 :=
  SimpleGraph.CoHom.ofCheckBool P6 C7 (finMap [0, 0, 2, 2, 4, 4] rfl) (by decide)

def C7bar_coHom_C5 : SimpleGraph.CoHom C7bar C5 :=
  SimpleGraph.CoHom.ofCheckBool C7bar C5 (finMap [0, 2, 4, 1, 3, 0, 2] rfl) (by decide)

def C9bar_coHom_C7bar : SimpleGraph.CoHom C9bar C7bar :=
  SimpleGraph.CoHom.ofCheckBool C9bar C7bar (finMap [0, 1, 2, 3, 4, 5, 6, 0, 6] rfl) (by decide)

def K2_coHom_C9bar : SimpleGraph.CoHom K2 C9bar :=
  SimpleGraph.CoHom.ofCheckBool K2 C9bar (finMap [0, 1] rfl) (by decide)

def C7_coHom_C9 : SimpleGraph.CoHom C7 C9 :=
  SimpleGraph.CoHom.ofCheckBool C7 C9 (finMap [0, 1, 2, 3, 4, 5, 6] rfl) (by decide)

def Kbar4_coHom_Pet : SimpleGraph.CoHom (Kbar 4) Pet :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 4) Pet (finMap [0, 2, 8, 9] rfl) (by decide)

def Kbar2_coHom_Petbar : SimpleGraph.CoHom (Kbar 2) Petbar :=
  SimpleGraph.CoHom.ofCheckBool (Kbar 2) Petbar (finMap [0, 1] rfl) (by decide)

def C7bar_coHom_C7barUnionK1 : SimpleGraph.CoHom C7bar C7barUnionK1 :=
  SimpleGraph.CoHom.inl C7bar K1

def K1_coHom_C7barUnionK1 : SimpleGraph.CoHom K1 C7barUnionK1 :=
  SimpleGraph.CoHom.inr C7bar K1

/-! ## 6. Exact Rational Arithmetic Helpers (`ExactRat`) -/

/-- Unreduced exact rational number `num / den` with strictly positive denominator `den > 0`.
Zero-dependency, pure `Init`, setoid-free via cross-multiplication equivalence `equiv`. -/
structure ExactRat where
  num : Int
  den : Nat
  den_pos : 0 < den
deriving Repr

namespace ExactRat

def ofInt (n : Int) : ExactRat := ⟨n, 1, Nat.zero_lt_one⟩
def ofNat (n : Nat) : ExactRat := ⟨Int.ofNat n, 1, Nat.zero_lt_one⟩
def zero : ExactRat := ofNat 0
def one : ExactRat := ofNat 1

instance : OfNat ExactRat n := ⟨ofNat n⟩

def mkPos (num : Int) (den : Nat) (h : 0 < den) : ExactRat := ⟨num, den, h⟩

def denInt (q : ExactRat) : Int := Int.ofNat q.den

theorem denInt_pos (q : ExactRat) : (0 : Int) < q.denInt :=
  Int.ofNat_lt.mpr q.den_pos

theorem denInt_nonneg (q : ExactRat) : (0 : Int) ≤ q.denInt :=
  Int.le_of_lt q.denInt_pos

theorem denInt_ne_zero (q : ExactRat) : q.denInt ≠ 0 :=
  Int.ne_of_gt q.denInt_pos

/-- Mathematical equality via cross-multiplication. -/
def equiv (a b : ExactRat) : Prop :=
  a.num * b.denInt = b.num * a.denInt

infix:50 " ≈q " => ExactRat.equiv

/-- Non-strict order via cross-multiplication (valid because `den > 0`). -/
def le (a b : ExactRat) : Prop :=
  a.num * b.denInt ≤ b.num * a.denInt

/-- Strict order via cross-multiplication. -/
def lt (a b : ExactRat) : Prop :=
  a.num * b.denInt < b.num * a.denInt

infix:50 " ≤q " => ExactRat.le
infix:50 " <q " => ExactRat.lt

instance instDecidableEquiv (a b : ExactRat) : Decidable (a ≈q b) :=
  inferInstanceAs (Decidable (a.num * b.denInt = b.num * a.denInt))

instance instDecidableLe (a b : ExactRat) : Decidable (a ≤q b) :=
  inferInstanceAs (Decidable (a.num * b.denInt ≤ b.num * a.denInt))

instance instDecidableLt (a b : ExactRat) : Decidable (a <q b) :=
  inferInstanceAs (Decidable (a.num * b.denInt < b.num * a.denInt))

def neg (a : ExactRat) : ExactRat :=
  ⟨-a.num, a.den, a.den_pos⟩

def add (a b : ExactRat) : ExactRat :=
  ⟨a.num * b.denInt + b.num * a.denInt, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def sub (a b : ExactRat) : ExactRat :=
  add a (neg b)

def mul (a b : ExactRat) : ExactRat :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def abs (a : ExactRat) : ExactRat :=
  if a.num < 0 then neg a else a

def pow (a : ExactRat) : Nat → ExactRat
  | 0 => one
  | k + 1 => mul a (pow a k)

def sq (a : ExactRat) : ExactRat := mul a a

/-- Totalized inverse (returns `0` when `a.num = 0`). -/
def inv (a : ExactRat) : ExactRat :=
  if h : a.num > 0 then
    ⟨a.denInt, a.num.toNat, by omega⟩
  else if h2 : a.num < 0 then
    ⟨-a.denInt, (-a.num).toNat, by omega⟩
  else
    zero

def div (a b : ExactRat) : ExactRat :=
  mul a (inv b)

instance : Neg ExactRat := ⟨neg⟩
instance : Add ExactRat := ⟨add⟩
instance : Sub ExactRat := ⟨sub⟩
instance : Mul ExactRat := ⟨mul⟩
instance : Div ExactRat := ⟨div⟩

@[simp]
theorem denInt_add (a b : ExactRat) : (a + b).denInt = a.denInt * b.denInt := by
  change Int.ofNat (a.den * b.den) = Int.ofNat a.den * Int.ofNat b.den
  exact Int.natCast_mul a.den b.den

@[simp]
theorem denInt_mul (a b : ExactRat) : (a * b).denInt = a.denInt * b.denInt := by
  change Int.ofNat (a.den * b.den) = Int.ofNat a.den * Int.ofNat b.den
  exact Int.natCast_mul a.den b.den

@[simp]
theorem denInt_neg (a : ExactRat) : (-a).denInt = a.denInt := rfl

@[simp]
theorem num_add (a b : ExactRat) : (a + b).num = a.num * b.denInt + b.num * a.denInt := rfl

@[simp]
theorem num_mul (a b : ExactRat) : (a * b).num = a.num * b.num := rfl

@[simp]
theorem num_neg (a : ExactRat) : (-a).num = -a.num := rfl

@[simp]
theorem num_zero : (0 : ExactRat).num = 0 := rfl

@[simp]
theorem denInt_zero : (0 : ExactRat).denInt = 1 := rfl

@[simp]
theorem num_one : (1 : ExactRat).num = 1 := rfl

@[simp]
theorem denInt_one : (1 : ExactRat).denInt = 1 := rfl

theorem equiv_refl (a : ExactRat) : a ≈q a := rfl

theorem equiv_symm {a b : ExactRat} (h : a ≈q b) : b ≈q a := h.symm

theorem equiv_trans {a b c : ExactRat} (hab : a ≈q b) (hbc : b ≈q c) : a ≈q c := by
  have hb_ne : b.denInt ≠ 0 := b.denInt_ne_zero
  apply Int.eq_of_mul_eq_mul_right hb_ne
  calc
    a.num * c.denInt * b.denInt = (a.num * b.denInt) * c.denInt := by
      rw [Int.mul_assoc, Int.mul_comm c.denInt b.denInt, ← Int.mul_assoc]
    _ = (b.num * a.denInt) * c.denInt := by rw [hab]
    _ = (b.num * c.denInt) * a.denInt := by
      rw [Int.mul_assoc, Int.mul_comm a.denInt c.denInt, ← Int.mul_assoc]
    _ = (c.num * b.denInt) * a.denInt := by rw [hbc]
    _ = c.num * a.denInt * b.denInt := by
      rw [Int.mul_assoc, Int.mul_comm b.denInt a.denInt, ← Int.mul_assoc]

theorem le_refl (a : ExactRat) : a ≤q a := Int.le_refl _

theorem le_of_equiv {a b : ExactRat} (h : a ≈q b) : a ≤q b := by
  unfold le; rw [h]; exact Int.le_refl _

theorem le_antisymm_equiv {a b : ExactRat} (hab : a ≤q b) (hba : b ≤q a) : a ≈q b :=
  Int.le_antisymm hab hba

theorem le_total (a b : ExactRat) : a ≤q b ∨ b ≤q a :=
  Int.le_total _ _

theorem lt_iff_le_and_not_le (a b : ExactRat) : a <q b ↔ a ≤q b ∧ ¬ b ≤q a :=
  ⟨fun h => ⟨Int.le_of_lt h, Int.not_le_of_gt h⟩,
   fun ⟨_, h2⟩ => Int.lt_of_not_ge h2⟩

theorem le_trans {a b c : ExactRat} (hab : a ≤q b) (hbc : b ≤q c) : a ≤q c := by
  have hb_pos : (0 : Int) < b.denInt := b.denInt_pos
  have hb_nn : (0 : Int) ≤ b.denInt := Int.le_of_lt hb_pos
  have h1 : a.num * b.denInt * c.denInt ≤ b.num * a.denInt * c.denInt :=
    Int.mul_le_mul_of_nonneg_right hab c.denInt_nonneg
  have h2 : b.num * c.denInt * a.denInt ≤ c.num * b.denInt * a.denInt :=
    Int.mul_le_mul_of_nonneg_right hbc a.denInt_nonneg
  have hmid : b.num * a.denInt * c.denInt = b.num * c.denInt * a.denInt := by
    rw [Int.mul_assoc, Int.mul_comm a.denInt c.denInt, ← Int.mul_assoc]
  have h3 : a.num * c.denInt * b.denInt ≤ c.num * a.denInt * b.denInt := by
    calc
      a.num * c.denInt * b.denInt = a.num * b.denInt * c.denInt := by
        rw [Int.mul_assoc, Int.mul_comm c.denInt b.denInt, ← Int.mul_assoc]
      _ ≤ b.num * a.denInt * c.denInt := h1
      _ = b.num * c.denInt * a.denInt := hmid
      _ ≤ c.num * b.denInt * a.denInt := h2
      _ = c.num * a.denInt * b.denInt := by
        rw [Int.mul_assoc, Int.mul_comm b.denInt a.denInt, ← Int.mul_assoc]
  exact Int.le_of_mul_le_mul_right h3 hb_pos

theorem nonneg_iff (a : ExactRat) : (0 : ExactRat) ≤q a ↔ 0 ≤ a.num := by
  unfold le
  simp

theorem pos_iff (a : ExactRat) : (0 : ExactRat) <q a ↔ 0 < a.num := by
  unfold lt
  simp

theorem add_comm (a b : ExactRat) : a + b ≈q b + a := by
  unfold equiv
  simp only [num_add, denInt_add]
  rw [Int.add_comm (a.num * b.denInt) (b.num * a.denInt),
      Int.mul_comm a.denInt b.denInt]

theorem mul_comm (a b : ExactRat) : a * b ≈q b * a := by
  unfold equiv
  simp only [num_mul, denInt_mul]
  rw [Int.mul_comm a.num b.num, Int.mul_comm a.denInt b.denInt]

theorem add_zero (a : ExactRat) : a + 0 ≈q a := by
  unfold equiv
  simp

theorem mul_one (a : ExactRat) : a * 1 ≈q a := by
  unfold equiv
  simp

theorem add_le_add_right {a b : ExactRat} (c : ExactRat) (h : a ≤q b) :
    a + c ≤q b + c := by
  unfold le at h ⊢
  simp only [num_add, denInt_add]
  have h1 : a.num * b.denInt * (c.denInt * c.denInt) ≤ b.num * a.denInt * (c.denInt * c.denInt) :=
    Int.mul_le_mul_of_nonneg_right h (Int.mul_nonneg c.denInt_nonneg c.denInt_nonneg)
  rw [Int.add_mul, Int.add_mul]
  have hl1 : a.num * c.denInt * (b.denInt * c.denInt) = a.num * b.denInt * (c.denInt * c.denInt) := by
    calc
      a.num * c.denInt * (b.denInt * c.denInt) = a.num * (c.denInt * (b.denInt * c.denInt)) := Int.mul_assoc _ _ _
      _ = a.num * (b.denInt * (c.denInt * c.denInt)) := by rw [Int.mul_left_comm c.denInt b.denInt c.denInt]
      _ = a.num * b.denInt * (c.denInt * c.denInt) := (Int.mul_assoc _ _ _).symm
  have hr1 : b.num * c.denInt * (a.denInt * c.denInt) = b.num * a.denInt * (c.denInt * c.denInt) := by
    calc
      b.num * c.denInt * (a.denInt * c.denInt) = b.num * (c.denInt * (a.denInt * c.denInt)) := Int.mul_assoc _ _ _
      _ = b.num * (a.denInt * (c.denInt * c.denInt)) := by rw [Int.mul_left_comm c.denInt a.denInt c.denInt]
      _ = b.num * a.denInt * (c.denInt * c.denInt) := (Int.mul_assoc _ _ _).symm
  have heq : c.num * a.denInt * (b.denInt * c.denInt) = c.num * b.denInt * (a.denInt * c.denInt) := by
    calc
      c.num * a.denInt * (b.denInt * c.denInt) = c.num * (a.denInt * (b.denInt * c.denInt)) := Int.mul_assoc _ _ _
      _ = c.num * (b.denInt * (a.denInt * c.denInt)) := by rw [Int.mul_left_comm a.denInt b.denInt c.denInt]
      _ = c.num * b.denInt * (a.denInt * c.denInt) := (Int.mul_assoc _ _ _).symm
  rw [hl1, hr1, heq]
  exact Int.add_le_add_right h1 _

theorem mul_le_mul_of_nonneg_left {a b c : ExactRat} (hc : 0 ≤q c) (hab : a ≤q b) :
    c * a ≤q c * b := by
  unfold le at hc hab ⊢
  simp only [num_mul, denInt_mul, num_zero, denInt_zero, Int.zero_mul, Int.mul_one] at hc hab ⊢
  have hmul : (c.num * c.denInt) * (a.num * b.denInt) ≤ (c.num * c.denInt) * (b.num * a.denInt) :=
    Int.mul_le_mul_of_nonneg_left hab (Int.mul_nonneg hc c.denInt_nonneg)
  calc
    c.num * a.num * (c.denInt * b.denInt) = c.num * (a.num * (c.denInt * b.denInt)) := Int.mul_assoc _ _ _
    _ = c.num * (c.denInt * (a.num * b.denInt)) := by rw [Int.mul_left_comm a.num c.denInt b.denInt]
    _ = (c.num * c.denInt) * (a.num * b.denInt) := (Int.mul_assoc _ _ _).symm
    _ ≤ (c.num * c.denInt) * (b.num * a.denInt) := hmul
    _ = c.num * (c.denInt * (b.num * a.denInt)) := Int.mul_assoc _ _ _
    _ = c.num * (b.num * (c.denInt * a.denInt)) := by rw [Int.mul_left_comm c.denInt b.num a.denInt]
    _ = c.num * b.num * (c.denInt * a.denInt) := (Int.mul_assoc _ _ _).symm

theorem mul_le_mul_of_nonneg_right {a b c : ExactRat} (hc : 0 ≤q c) (hab : a ≤q b) :
    a * c ≤q b * c := by
  have h := mul_le_mul_of_nonneg_left hc hab
  have hl : a * c ≤q c * a := le_of_equiv (mul_comm a c)
  have hr : c * b ≤q b * c := le_of_equiv (mul_comm c b)
  exact le_trans hl (le_trans h hr)

theorem add_nonneg {a b : ExactRat} (ha : 0 ≤q a) (hb : 0 ≤q b) : 0 ≤q a + b := by
  rw [nonneg_iff] at ha hb ⊢
  exact Int.add_nonneg (Int.mul_nonneg ha b.denInt_nonneg) (Int.mul_nonneg hb a.denInt_nonneg)

theorem mul_nonneg {a b : ExactRat} (ha : 0 ≤q a) (hb : 0 ≤q b) : 0 ≤q a * b := by
  rw [nonneg_iff] at ha hb ⊢
  exact Int.mul_nonneg ha hb

theorem sq_nonneg (a : ExactRat) : 0 ≤q sq a := by
  rw [nonneg_iff]
  change 0 ≤ a.num * a.num
  by_cases h : 0 ≤ a.num
  · exact Int.mul_nonneg h h
  · have hlt : a.num ≤ 0 := by omega
    have := Int.mul_nonneg (Int.neg_nonneg_of_nonpos hlt) (Int.neg_nonneg_of_nonpos hlt)
    rw [Int.neg_mul_neg] at this
    exact this

/-- Exact rational certificate for `√m ≤ q`: `0 ≤ q` and `m ≤ q²`. -/
def geSqrt (m : Nat) (q : ExactRat) : Prop :=
  0 ≤q q ∧ ofNat m ≤q sq q

instance instDecidableGeSqrt (m : Nat) (q : ExactRat) : Decidable (geSqrt m q) :=
  inferInstanceAs (Decidable (0 ≤q q ∧ ofNat m ≤q sq q))

/-- Exact rational sum of a list. -/
def sumList : List ExactRat → ExactRat
  | [] => 0
  | x :: xs => x + sumList xs

theorem sumList_nonneg {xs : List ExactRat} (h : ∀ x ∈ xs, 0 ≤q x) : 0 ≤q sumList xs := by
  induction xs with
  | nil => exact le_refl 0
  | cons x rest ih =>
    exact add_nonneg (h x List.mem_cons_self) (ih (fun y hy => h y (List.mem_cons_of_mem x hy)))

/-- Exact rational dot product of two lists (stops at shorter list). -/
def dotList : List ExactRat → List ExactRat → ExactRat
  | x :: xs, y :: ys => x * y + dotList xs ys
  | _, _ => 0

theorem dotList_nonneg {xs ys : List ExactRat}
    (hx : ∀ x ∈ xs, 0 ≤q x) (hy : ∀ y ∈ ys, 0 ≤q y) :
    0 ≤q dotList xs ys := by
  induction xs generalizing ys with
  | nil => exact le_refl 0
  | cons x rest ih =>
    cases ys with
    | nil => exact le_refl 0
    | cons y rest' =>
      exact add_nonneg
        (mul_nonneg (hx x List.mem_cons_self) (hy y List.mem_cons_self))
        (ih (fun a ha => hx a (List.mem_cons_of_mem x ha))
            (fun b hb => hy b (List.mem_cons_of_mem y hb)))

/-- Exact rational weight sum over a vertex list `xs`. -/
def weightSum {V : Type u} (w : V → ExactRat) (xs : List V) : ExactRat :=
  sumList (xs.map w)

/-- Valid anti-blocking weight check on a finite list of vertices `xs` (e.g. an independent set):
all weights are nonnegative and their sum is `≤ 1`. -/
def isValidOnList {V : Type u} (w : V → ExactRat) (xs : List V) : Prop :=
  (∀ v ∈ xs, 0 ≤q w v) ∧ weightSum w xs ≤q 1

/-- Exact rational complement-duality check: `1 ≤ a * b / n` expressed as `n ≤ a * b`. -/
def prodGe (a b : ExactRat) (n : Nat) : Prop :=
  ofNat n ≤q a * b

instance instDecidableProdGe (a b : ExactRat) (n : Nat) : Decidable (prodGe a b n) :=
  inferInstanceAs (Decidable (ofNat n ≤q a * b))

end ExactRat

end BaseV8

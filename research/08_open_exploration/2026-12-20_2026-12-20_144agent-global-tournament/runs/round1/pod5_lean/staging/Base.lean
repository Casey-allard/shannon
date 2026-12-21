/-!
# Standalone Core Definitions for Shannon Capacity (Lean 4.32.2, `Init` only)

This module is a zero-Mathlib, zero-`sorry`, zero-`native_decide` standalone Lean 4.32.2
staging foundation mirroring the core definitions of `ShannonC7/Defs.lean`:

- `SimpleGraph` with symmetry/irreflexivity/extensionality lemmas
- `GraphHom` and `GraphIso` (`≃g`)
- `emptyGraph` (`⊥`), `completeGraph` (`⊤`), `Kbar`, `K`, `complement` (`ᶜ`)
- `strongProd` (`⊠`) with commutativity, associativity, and congruence isomorphisms
- `cycleGraph`, `C5`, `C7`, `C7bar`
- `IsIndepSet`, `IsClique`, complement duality, and diagonal independent set in `G ⊠ Gᶜ`
- `StrongPowV`, `strongPow`, `strongPowPi`, `strongPower`, and `strongPowEquivPi`
- Decidable finite-graph helpers (`Fin n`, `List`, `Bool`, and `Nat` bitmask checkers)
  with soundness and completeness proofs, plus small kernel-checked witnesses for `C5`, `C7`,
  `C7bar`, and `Kbar`.

Zero external imports: depends exclusively on Lean 4.32.2 core (`Init`).
-/

namespace ShannonC7

universe u v w z

/-! ## Core `SimpleGraph` Structure -/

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

/-- Construct a `SimpleGraph (Fin n)` from a symmetric, irreflexive Boolean adjacency function. -/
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

/-! ## Independent Sets and Cliques -/

/-- A vertex predicate `s` is an independent set of `G` if no two distinct vertices in `s`
are adjacent. -/
def IsIndepSet {V : Type u} (G : SimpleGraph V) (s : V → Prop) : Prop :=
  ∀ ⦃a b : V⦄, s a → s b → a ≠ b → ¬ G.Adj a b

/-- A vertex predicate `s` is a clique of `G` if every two distinct vertices in `s`
are adjacent. -/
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
  exact False.elim (hne (ha.trans hb.symm))

theorem isClique_singleton {V : Type u} (G : SimpleGraph V) (x : V) :
    G.IsClique (fun v => v = x) := by
  intro a b ha hb hne
  exact False.elim (hne (ha.trans hb.symm))

theorem isIndepSet_mono {V : Type u} {G : SimpleGraph V} {s t : V → Prop}
    (hst : ∀ v, s v → t v) (ht : G.IsIndepSet t) : G.IsIndepSet s :=
  fun _ _ ha hb hne => ht (hst _ ha) (hst _ hb) hne

theorem isClique_mono {V : Type u} {G : SimpleGraph V} {s t : V → Prop}
    (hst : ∀ v, s v → t v) (ht : G.IsClique t) : G.IsClique s :=
  fun _ _ ha hb hne => ht (hst _ ha) (hst _ hb) hne

theorem isIndepSet_bot {V : Type u} (s : V → Prop) : (bot V).IsIndepSet s :=
  fun _ _ _ _ _ h => h

theorem isClique_top {V : Type u} (s : V → Prop) : (top V).IsClique s :=
  fun _ _ _ _ hne => hne

end SimpleGraph

/-- Top-level alias mirroring `SimpleGraph.IsIndepSet`. -/
abbrev IsIndepSet {V : Type u} (G : SimpleGraph V) (s : V → Prop) : Prop :=
  G.IsIndepSet s

/-- Top-level alias mirroring `SimpleGraph.IsClique`. -/
abbrev IsClique {V : Type u} (G : SimpleGraph V) (s : V → Prop) : Prop :=
  G.IsClique s

/-! ## Graph Homomorphisms and Isomorphisms -/

/-- A graph homomorphism `G → H` sends adjacent vertices to adjacent vertices. -/
structure GraphHom {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  map_adj : ∀ {a b : V}, G.Adj a b → H.Adj (toFun a) (toFun b)

/-- A graph isomorphism `G ≃g H` is a bijection preserving and reflecting adjacency. -/
structure GraphIso {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  invFun : W → V
  left_inv : ∀ a : V, invFun (toFun a) = a
  right_inv : ∀ b : W, toFun (invFun b) = b
  map_adj_iff : ∀ {a b : V}, H.Adj (toFun a) (toFun b) ↔ G.Adj a b

infix:25 " ≃g " => GraphIso

namespace GraphIso

def refl {V : Type u} (G : SimpleGraph V) : G ≃g G where
  toFun := id
  invFun := id
  left_inv _ := rfl
  right_inv _ := rfl
  map_adj_iff := Iff.rfl

def symm {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) : H ≃g G where
  toFun := e.invFun
  invFun := e.toFun
  left_inv := e.right_inv
  right_inv := e.left_inv
  map_adj_iff {a b} := by
    have h := e.map_adj_iff (a := e.invFun a) (b := e.invFun b)
    rw [e.right_inv a, e.right_inv b] at h
    exact h.symm

def trans {V : Type u} {W : Type v} {X : Type w}
    {G : SimpleGraph V} {H : SimpleGraph W} {K : SimpleGraph X}
    (e₁ : G ≃g H) (e₂ : H ≃g K) : G ≃g K where
  toFun a := e₂.toFun (e₁.toFun a)
  invFun c := e₁.invFun (e₂.invFun c)
  left_inv a := by rw [e₂.left_inv, e₁.left_inv]
  right_inv c := by rw [e₁.right_inv, e₂.right_inv]
  map_adj_iff := e₂.map_adj_iff.trans e₁.map_adj_iff

theorem injective {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) {a b : V} (h : e.toFun a = e.toFun b) : a = b := by
  have := congrArg e.invFun h
  rwa [e.left_inv, e.left_inv] at this

theorem eq_iff {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) {a b : V} : e.toFun a = e.toFun b ↔ a = b :=
  ⟨e.injective, congrArg e.toFun⟩

theorem ne_iff {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) {a b : V} : e.toFun a ≠ e.toFun b ↔ a ≠ b :=
  not_congr e.eq_iff

theorem isIndepSet_map {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H)
    {s : V → Prop} (hs : G.IsIndepSet s) :
    H.IsIndepSet (fun w => ∃ v, s v ∧ e.toFun v = w) := by
  rintro x y ⟨a, ha, rfl⟩ ⟨b, hb, rfl⟩ hne hadj
  exact hs ha hb (e.ne_iff.mp hne) (e.map_adj_iff.mp hadj)

theorem isClique_map {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H)
    {s : V → Prop} (hs : G.IsClique s) :
    H.IsClique (fun w => ∃ v, s v ∧ e.toFun v = w) := by
  rintro x y ⟨a, ha, rfl⟩ ⟨b, hb, rfl⟩ hne
  exact e.map_adj_iff.mpr (hs ha hb (e.ne_iff.mp hne))

end GraphIso

/-! ## Complement Graph and Duality -/

/-- The complement graph `Gᶜ`: two distinct vertices are adjacent iff they are non-adjacent in `G`. -/
def complement {V : Type u} (G : SimpleGraph V) : SimpleGraph V where
  Adj a b := a ≠ b ∧ ¬ G.Adj a b
  symm := fun ⟨hne, hna⟩ => ⟨hne.symm, fun h => hna (G.symm h)⟩
  loopless := fun _ ⟨hne, _⟩ => hne rfl

@[simp]
theorem complement_adj {V : Type u} (G : SimpleGraph V) (a b : V) :
    (complement G).Adj a b ↔ a ≠ b ∧ ¬ G.Adj a b :=
  Iff.rfl

instance instDecidableRelComplement {V : Type u} [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] :
    DecidableRel (complement G).Adj :=
  fun a b => inferInstanceAs (Decidable (a ≠ b ∧ ¬ G.Adj a b))

/-- Constructive involution `Gᶜᶜ = G` whenever `G.Adj` is decidable. -/
theorem complement_complement_of_decidable {V : Type u} (G : SimpleGraph V)
    [DecidableRel G.Adj] : complement (complement G) = G := by
  apply SimpleGraph.ext
  funext a b
  apply propext
  constructor
  · rintro ⟨hne, hnot⟩
    by_cases h : G.Adj a b
    · exact h
    · exact False.elim (hnot ⟨hne, h⟩)
  · intro h
    exact ⟨G.ne_of_adj h, fun ⟨_, hna⟩ => hna h⟩

/-- Classical involution `Gᶜᶜ = G` for arbitrary simple graphs. -/
theorem complement_complement {V : Type u} (G : SimpleGraph V) :
    complement (complement G) = G := by
  apply SimpleGraph.ext
  funext a b
  apply propext
  constructor
  · rintro ⟨hne, hnot⟩
    exact Classical.byContradiction fun h => hnot ⟨hne, h⟩
  · intro h
    exact ⟨G.ne_of_adj h, fun ⟨_, hna⟩ => hna h⟩

theorem complement_bot {V : Type u} : complement (SimpleGraph.bot V) = SimpleGraph.top V := by
  apply SimpleGraph.ext
  funext a b
  apply propext
  simp [complement, SimpleGraph.bot, SimpleGraph.top]

theorem complement_top_of_decidable {V : Type u} [DecidableEq V] :
    complement (SimpleGraph.top V) = SimpleGraph.bot V := by
  apply SimpleGraph.ext
  funext a b
  apply propext
  simp [complement, SimpleGraph.bot, SimpleGraph.top]

theorem isIndepSet_complement_iff_isClique {V : Type u} (G : SimpleGraph V) (s : V → Prop) :
    (complement G).IsIndepSet s ↔ G.IsClique s := by
  constructor
  · intro h a b ha hb hne
    exact Classical.byContradiction fun hna => h ha hb hne ⟨hne, hna⟩
  · intro h a b ha hb hne ⟨_, hna⟩
    exact hna (h ha hb hne)

/-- Constructive version of `isIndepSet_complement_iff_isClique` under `[DecidableRel G.Adj]`. -/
theorem isIndepSet_complement_iff_isClique_dec {V : Type u} (G : SimpleGraph V)
    [DecidableRel G.Adj] (s : V → Prop) :
    (complement G).IsIndepSet s ↔ G.IsClique s := by
  constructor
  · intro h a b ha hb hne
    by_cases hadj : G.Adj a b
    · exact hadj
    · exact False.elim (h ha hb hne ⟨hne, hadj⟩)
  · intro h a b ha hb hne ⟨_, hna⟩
    exact hna (h ha hb hne)

theorem isClique_complement_iff_isIndepSet {V : Type u} (G : SimpleGraph V) (s : V → Prop) :
    (complement G).IsClique s ↔ G.IsIndepSet s := by
  constructor
  · intro h a b ha hb hne hadj
    exact (h ha hb hne).2 hadj
  · intro h a b ha hb hne
    exact ⟨hne, h ha hb hne⟩

def complementCongr {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) : complement G ≃g complement H where
  toFun := e.toFun
  invFun := e.invFun
  left_inv := e.left_inv
  right_inv := e.right_inv
  map_adj_iff := by
    intro a b
    simp only [complement_adj, e.ne_iff, e.map_adj_iff]

/-! ## Strong Graph Product (`⊠`) -/

/-- The strong product `G ⊠ H` of two simple graphs. Two distinct pairs `(u₁, v₁)` and
`(u₂, v₂)` are adjacent iff in each coordinate the vertices are equal or adjacent. -/
def strongProd {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) :
    SimpleGraph (V × W) where
  Adj x y := x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2)
  symm := fun ⟨hne, h1, h2⟩ =>
    ⟨hne.symm, h1.imp Eq.symm G.symm, h2.imp Eq.symm H.symm⟩
  loopless := fun _ ⟨hne, _, _⟩ => hne rfl

infixl:70 " ⊠ " => strongProd

@[simp]
theorem strongProd_adj {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W)
    (x y : V × W) :
    (G ⊠ H).Adj x y ↔
      x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) :=
  Iff.rfl

theorem eq_or_strongProd_adj {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} {x y : V × W} :
    x = y ∨ (G ⊠ H).Adj x y ↔
      (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) := by
  constructor
  · rintro (rfl | h)
    · exact ⟨Or.inl rfl, Or.inl rfl⟩
    · exact h.2
  · rintro ⟨h1, h2⟩
    by_cases hxy : x = y
    · exact Or.inl hxy
    · exact Or.inr ⟨hxy, h1, h2⟩

/-- Classical version of `eq_or_strongProd_adj` requiring no `DecidableEq`. -/
theorem eq_or_strongProd_adj_classical {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} {x y : V × W} :
    x = y ∨ (G ⊠ H).Adj x y ↔
      (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) := by
  constructor
  · rintro (rfl | h)
    · exact ⟨Or.inl rfl, Or.inl rfl⟩
    · exact h.2
  · rintro ⟨h1, h2⟩
    exact match Classical.em (x = y) with
      | Or.inl hxy => Or.inl hxy
      | Or.inr hxy => Or.inr ⟨hxy, h1, h2⟩

instance instDecidableRelStrongProd {V : Type u} {W : Type v}
    [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W)
    [DecidableRel G.Adj] [DecidableRel H.Adj] :
    DecidableRel (G ⊠ H).Adj :=
  fun x y => inferInstanceAs (Decidable
    (x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2)))

/-- Congruence of the strong product under graph isomorphisms. -/
def strongProdCongr {V₁ : Type u} {V₂ : Type v} {W₁ : Type w} {W₂ : Type z}
    {G₁ : SimpleGraph V₁} {G₂ : SimpleGraph V₂}
    {H₁ : SimpleGraph W₁} {H₂ : SimpleGraph W₂}
    (eG : G₁ ≃g G₂) (eH : H₁ ≃g H₂) :
    G₁ ⊠ H₁ ≃g G₂ ⊠ H₂ where
  toFun p := (eG.toFun p.1, eH.toFun p.2)
  invFun q := (eG.invFun q.1, eH.invFun q.2)
  left_inv p := by simp [eG.left_inv, eH.left_inv]
  right_inv q := by simp [eG.right_inv, eH.right_inv]
  map_adj_iff := by
    intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩
    have hne : (eG.toFun a₁, eH.toFun b₁) ≠ (eG.toFun a₂, eH.toFun b₂) ↔
        (a₁, b₁) ≠ (a₂, b₂) := by
      apply not_congr
      constructor
      · intro h
        have h1 := congrArg Prod.fst h
        have h2 := congrArg Prod.snd h
        exact Prod.ext (eG.injective h1) (eH.injective h2)
      · intro h
        cases h; rfl
    simp only [strongProd_adj, hne, eG.eq_iff, eH.eq_iff, eG.map_adj_iff, eH.map_adj_iff]

/-- Associativity isomorphism `(G ⊠ H) ⊠ K ≃g G ⊠ (H ⊠ K)`. -/
def strongProdAssoc {V : Type u} {W : Type v} {X : Type w}
    (G : SimpleGraph V) (H : SimpleGraph W) (K : SimpleGraph X) :
    (G ⊠ H) ⊠ K ≃g G ⊠ (H ⊠ K) where
  toFun p := (p.1.1, (p.1.2, p.2))
  invFun q := ((q.1, q.2.1), q.2.2)
  left_inv _ := rfl
  right_inv _ := rfl
  map_adj_iff := by
    intro ⟨⟨a₁, b₁⟩, c₁⟩ ⟨⟨a₂, b₂⟩, c₂⟩
    have hne : (a₁, (b₁, c₁)) ≠ (a₂, (b₂, c₂)) ↔ ((a₁, b₁), c₁) ≠ ((a₂, b₂), c₂) :=
      not_congr ⟨fun h => by cases h; rfl, fun h => by cases h; rfl⟩
    simp only [strongProd_adj, hne]
    refine and_congr_right fun _ => ?_
    change ((a₁ = a₂ ∨ G.Adj a₁ a₂) ∧
      ((b₁, c₁) = (b₂, c₂) ∨ (H ⊠ K).Adj (b₁, c₁) (b₂, c₂))) ↔
      (((a₁, b₁) = (a₂, b₂) ∨ (G ⊠ H).Adj (a₁, b₁) (a₂, b₂)) ∧
      (c₁ = c₂ ∨ K.Adj c₁ c₂))
    rw [eq_or_strongProd_adj_classical (G := H) (H := K),
        eq_or_strongProd_adj_classical (G := G) (H := H), and_assoc]

/-- Commutativity isomorphism `G ⊠ H ≃g H ⊠ G`. -/
def strongProdComm {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) : G ⊠ H ≃g H ⊠ G where
  toFun p := (p.2, p.1)
  invFun q := (q.2, q.1)
  left_inv _ := rfl
  right_inv _ := rfl
  map_adj_iff := by
    intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩
    have hne : (b₁, a₁) ≠ (b₂, a₂) ↔ (a₁, b₁) ≠ (a₂, b₂) := by
      apply not_congr
      constructor
      · intro h; exact Prod.ext (congrArg Prod.snd h) (congrArg Prod.fst h)
      · intro h; exact Prod.ext (congrArg Prod.snd h) (congrArg Prod.fst h)
    simp only [strongProd_adj, hne, and_comm]

/-- Product of two independent sets is an independent set in the strong product `G ⊠ H`. -/
theorem isIndepSet_strongProd_prod {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W}
    {s : V → Prop} {t : W → Prop}
    (hs : G.IsIndepSet s) (ht : H.IsIndepSet t) :
    (G ⊠ H).IsIndepSet (fun p => s p.1 ∧ t p.2) := by
  intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩ ⟨ha₁, hb₁⟩ ⟨ha₂, hb₂⟩ hne ⟨_, hG, hH⟩
  cases hG with
  | inl ha =>
    subst ha
    have hb : b₁ ≠ b₂ := fun h => hne (by rw [h])
    cases hH with
    | inl hbeq => exact hb hbeq
    | inr hHadj => exact ht hb₁ hb₂ hb hHadj
  | inr hGadj =>
    exact hs ha₁ ha₂ (G.ne_of_adj hGadj) hGadj

/-- Complement-duality diagonal witness: `{(v, v) | v : V}` is always an independent set
in `G ⊠ Gᶜ` (witnessing `α(G ⊠ Gᶜ) ≥ |V|`). -/
theorem isIndepSet_diag_prod_complement {V : Type u} (G : SimpleGraph V) :
    (G ⊠ complement G).IsIndepSet (fun p => p.1 = p.2) := by
  intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩ h₁ h₂ hne ⟨_, hG, hC⟩
  dsimp at h₁ h₂
  subst h₁; subst h₂
  have ha : a₁ ≠ a₂ := fun h => hne (by rw [h])
  cases hG with
  | inl heq => exact ha heq
  | inr hGadj =>
    cases hC with
    | inl heq => exact ha heq
    | inr hCadj => exact hCadj.2 hGadj

/-! ## Canonical Graph Families: `Kbar`, `K`, `cycleGraph`, `C5`, `C7`, `C7bar` -/

/-- The edgeless graph `K̄ₘ` on `Fin m`. -/
def Kbar (m : Nat) : SimpleGraph (Fin m) :=
  SimpleGraph.bot (Fin m)

/-- The complete graph `Kₘ` on `Fin m`. -/
def K (m : Nat) : SimpleGraph (Fin m) :=
  SimpleGraph.top (Fin m)

@[simp]
theorem kbar_adj (m : Nat) (a b : Fin m) : (Kbar m).Adj a b ↔ False := Iff.rfl

@[simp]
theorem k_adj (m : Nat) (a b : Fin m) : (K m).Adj a b ↔ a ≠ b := Iff.rfl

instance instDecidableRelKbar (m : Nat) : DecidableRel (Kbar m).Adj :=
  SimpleGraph.instDecidableRelBot

instance instDecidableRelK (m : Nat) : DecidableRel (K m).Adj :=
  SimpleGraph.instDecidableRelTop

theorem isIndepSet_kbar_univ (m : Nat) : (Kbar m).IsIndepSet (fun _ => True) :=
  SimpleGraph.isIndepSet_bot _

theorem complement_kbar (m : Nat) : complement (Kbar m) = K m :=
  complement_bot

theorem complement_k (m : Nat) : complement (K m) = Kbar m :=
  complement_top_of_decidable

/-- The cycle graph `Cₙ` on `Fin n`, loopless and symmetric for every `n : Nat`.
Two distinct vertices `u, v : Fin n` are adjacent iff `(u + 1) mod n = v` or `(v + 1) mod n = u`. -/
def cycleGraph (n : Nat) : SimpleGraph (Fin n) where
  Adj u v := u ≠ v ∧ ((u.val + 1) % n = v.val ∨ (v.val + 1) % n = u.val)
  symm := fun ⟨hne, h⟩ => ⟨hne.symm, h.symm⟩
  loopless := fun _ ⟨hne, _⟩ => hne rfl

@[simp]
theorem cycleGraph_adj (n : Nat) (u v : Fin n) :
    (cycleGraph n).Adj u v ↔ u ≠ v ∧ ((u.val + 1) % n = v.val ∨ (v.val + 1) % n = u.val) :=
  Iff.rfl

instance instDecidableRelCycleGraph (n : Nat) : DecidableRel (cycleGraph n).Adj :=
  fun u v => inferInstanceAs
    (Decidable (u ≠ v ∧ ((u.val + 1) % n = v.val ∨ (v.val + 1) % n = u.val)))

/-- The 5-cycle `C₅` on `Fin 5`. -/
def C5 : SimpleGraph (Fin 5) := cycleGraph 5

/-- The 7-cycle `C₇` on `Fin 7`. -/
def C7 : SimpleGraph (Fin 7) := cycleGraph 7

/-- The complement 7-cycle `C₇ᶜ` on `Fin 7`. -/
def C7bar : SimpleGraph (Fin 7) := complement C7

instance instDecidableRelC5 : DecidableRel C5.Adj := instDecidableRelCycleGraph 5
instance instDecidableRelC7 : DecidableRel C7.Adj := instDecidableRelCycleGraph 7
instance instDecidableRelC7bar : DecidableRel C7bar.Adj := instDecidableRelComplement C7

/-! ## Nested Strong Powers (`StrongPowV`, `strongPow`) -/

/-- Universe-preserving nested tuple vertex type for `strongPow`. -/
def StrongPowV (V : Type u) : Nat → Type u
  | 0 => PUnit.{u + 1}
  | d + 1 => V × StrongPowV V d

instance instDecidableEqStrongPowV {V : Type u} [DecidableEq V] :
    ∀ d : Nat, DecidableEq (StrongPowV V d)
  | 0 => fun a b => isTrue (by cases a; cases b; rfl)
  | d + 1 =>
    letI : DecidableEq (StrongPowV V d) := instDecidableEqStrongPowV d
    fun ⟨a₁, u₁⟩ ⟨a₂, u₂⟩ =>
      match decEq a₁ a₂, decEq u₁ u₂ with
      | isTrue ha, isTrue hu => isTrue (by rw [ha, hu])
      | isFalse ha, _ => isFalse (fun h => ha (congrArg Prod.fst h))
      | _, isFalse hu => isFalse (fun h => hu (congrArg Prod.snd h))

/-- The `d`-fold iterated strong power of `G` on `StrongPowV V d`. -/
def strongPow {V : Type u} (G : SimpleGraph V) : (d : Nat) → SimpleGraph (StrongPowV V d)
  | 0 => SimpleGraph.bot PUnit.{u + 1}
  | d + 1 => G ⊠ strongPow G d

instance instDecidableRelStrongPow {V : Type u} [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ d : Nat, DecidableRel (strongPow G d).Adj
  | 0 => fun _ _ => isFalse id
  | d + 1 =>
    letI : DecidableEq (StrongPowV V d) := instDecidableEqStrongPowV d
    letI : DecidableRel (strongPow G d).Adj := instDecidableRelStrongPow G d
    instDecidableRelStrongProd G (strongPow G d)

/-- Congruence of nested strong powers under a graph isomorphism. -/
def strongPowCongr {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) :
    (d : Nat) → strongPow G d ≃g strongPow H d
  | 0 =>
    { toFun := fun _ => PUnit.unit
      invFun := fun _ => PUnit.unit
      left_inv := fun a => by cases a; rfl
      right_inv := fun b => by cases b; rfl
      map_adj_iff := Iff.rfl }
  | d + 1 => strongProdCongr e (strongPowCongr e d)

/-! ## Textbook `Fin d → V` Strong Power (`strongPowPi` / `strongPower`) -/

/-- Textbook `d`-fold strong power on `Fin d → V`. -/
def strongPowPi {V : Type u} (G : SimpleGraph V) (d : Nat) : SimpleGraph (Fin d → V) where
  Adj x y := x ≠ y ∧ ∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i)
  symm := fun ⟨hne, h⟩ =>
    ⟨hne.symm, fun i => (h i).imp Eq.symm G.symm⟩
  loopless := fun _ ⟨hne, _⟩ => hne rfl

/-- Alias matching the `strongPower` name. -/
abbrev strongPower {V : Type u} (G : SimpleGraph V) (d : Nat) : SimpleGraph (Fin d → V) :=
  strongPowPi G d

@[simp]
theorem strongPowPi_adj {V : Type u} (G : SimpleGraph V) (d : Nat) (x y : Fin d → V) :
    (strongPowPi G d).Adj x y ↔ x ≠ y ∧ ∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i) :=
  Iff.rfl

theorem eq_or_strongPowPi_adj {V : Type u} {G : SimpleGraph V} {d : Nat} {x y : Fin d → V} :
    x = y ∨ (strongPowPi G d).Adj x y ↔ ∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i) := by
  constructor
  · rintro (rfl | ⟨_, h⟩) i
    · exact Or.inl rfl
    · exact h i
  · intro h
    exact match Classical.em (x = y) with
      | Or.inl hxy => Or.inl hxy
      | Or.inr hxy => Or.inr ⟨hxy, h⟩

/-- Decidable equality on `Fin d → V` given `[DecidableEq V]`. -/
def decEqFinFun {V : Type u} [DecidableEq V] : ∀ {d : Nat}, DecidableEq (Fin d → V)
  | 0, _, _ => isTrue (funext fun i => Fin.elim0 i)
  | d + 1, f, g =>
    match decEq (f 0) (g 0), decEqFinFun (d := d) (fun i => f i.succ) (fun i => g i.succ) with
    | isTrue h0, isTrue ht =>
      isTrue (funext fun i => Fin.cases h0 (fun j => congrFun ht j) i)
    | isFalse h0, _ => isFalse (fun h => h0 (congrFun h 0))
    | _, isFalse ht => isFalse (fun h => ht (funext fun j => congrFun h j.succ))

instance instDecidableEqFinFun {V : Type u} [DecidableEq V] (d : Nat) :
    DecidableEq (Fin d → V) :=
  decEqFinFun

/-- Decidable universal quantifier over `Fin d`. -/
def decForallFin : ∀ {d : Nat} (p : Fin d → Prop) [DecidablePred p], Decidable (∀ i : Fin d, p i)
  | 0, _, _ => isTrue (fun i => Fin.elim0 i)
  | d + 1, p, hp =>
    letI : DecidablePred (fun j : Fin d => p j.succ) := fun j => hp j.succ
    match hp 0, decForallFin (d := d) (fun j : Fin d => p j.succ) with
    | isTrue h0, isTrue ht => isTrue (fun i => Fin.cases h0 ht i)
    | isFalse h0, _ => isFalse (fun h => h0 (h 0))
    | _, isFalse ht => isFalse (fun h => ht (fun j : Fin d => h j.succ))

instance instDecidableRelStrongPowPi {V : Type u} [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] (d : Nat) :
    DecidableRel (strongPowPi G d).Adj := fun x y => by
  haveI : Decidable (x ≠ y) := inferInstance
  haveI : Decidable (∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i)) :=
    decForallFin (fun i => x i = y i ∨ G.Adj (x i) (y i))
  exact inferInstanceAs (Decidable (x ≠ y ∧ ∀ i : Fin d, x i = y i ∨ G.Adj (x i) (y i)))

/-- Helper: prepend a head coordinate to a `Fin d → V` tuple. -/
def finCons {V : Type u} {d : Nat} (x : V) (f : Fin d → V) : Fin (d + 1) → V :=
  Fin.cases x f

/-- Helper: drop the head coordinate of a `Fin (d + 1) → V` tuple. -/
def finTail {V : Type u} {d : Nat} (f : Fin (d + 1) → V) : Fin d → V :=
  fun i => f i.succ

/-- Convert a nested strong-power vertex to a function `Fin d → V`. -/
def strongPowToPi {V : Type u} : ∀ {d : Nat}, StrongPowV V d → (Fin d → V)
  | 0, _ => Fin.elim0
  | _ + 1, (x, u) => finCons x (strongPowToPi u)

/-- Convert a function `Fin d → V` to a nested strong-power vertex. -/
def piToStrongPow {V : Type u} : ∀ {d : Nat}, (Fin d → V) → StrongPowV V d
  | 0, _ => PUnit.unit
  | _ + 1, f => (f 0, piToStrongPow (finTail f))

theorem piToStrongPow_toPi {V : Type u} :
    ∀ {d : Nat} (u : StrongPowV V d), piToStrongPow (strongPowToPi u) = u
  | 0, PUnit.unit => rfl
  | _ + 1, (x, u) => by
    change (x, piToStrongPow (finTail (finCons x (strongPowToPi u)))) = (x, u)
    have htail : finTail (finCons x (strongPowToPi u)) = strongPowToPi u := by
      funext i; rfl
    rw [htail, piToStrongPow_toPi u]

theorem strongPowToPi_fromPi {V : Type u} :
    ∀ {d : Nat} (f : Fin d → V), strongPowToPi (piToStrongPow f) = f
  | 0, _ => funext fun i => Fin.elim0 i
  | _ + 1, f => by
    funext i
    refine Fin.cases rfl (fun j => ?_) i
    change strongPowToPi (piToStrongPow (finTail f)) j = f j.succ
    rw [strongPowToPi_fromPi (finTail f)]
    rfl

theorem strongPowToPi_injective {V : Type u} {d : Nat} {u v : StrongPowV V d}
    (h : strongPowToPi u = strongPowToPi v) : u = v := by
  have := congrArg piToStrongPow h
  rwa [piToStrongPow_toPi, piToStrongPow_toPi] at this

theorem strongPowToPi_ne_iff {V : Type u} {d : Nat} {u v : StrongPowV V d} :
    strongPowToPi u ≠ strongPowToPi v ↔ u ≠ v :=
  not_congr ⟨strongPowToPi_injective, congrArg strongPowToPi⟩

theorem strongPowEquivPi_adj_iff {V : Type u} (G : SimpleGraph V) :
    ∀ (d : Nat) (u v : StrongPowV V d),
      (strongPowPi G d).Adj (strongPowToPi u) (strongPowToPi v) ↔ (strongPow G d).Adj u v
  | 0, PUnit.unit, PUnit.unit => by
    constructor
    · intro ⟨hne, _⟩
      exact False.elim (hne (funext fun i => Fin.elim0 i))
    · intro h; exact False.elim h
  | d + 1, (a, u), (b, v) => by
    change (strongPowPi G (d + 1)).Adj
        (finCons a (strongPowToPi u)) (finCons b (strongPowToPi v)) ↔
      (G ⊠ strongPow G d).Adj (a, u) (b, v)
    rw [strongPowPi_adj, strongProd_adj,
      show (finCons a (strongPowToPi u) ≠ finCons b (strongPowToPi v)) ↔ ((a, u) ≠ (b, v))
        from strongPowToPi_ne_iff (d := d + 1) (u := (a, u)) (v := (b, v))]
    refine and_congr_right fun _ => ?_
    constructor
    · intro hall
      refine ⟨hall 0, ?_⟩
      have htail : ∀ j : Fin d,
          strongPowToPi u j = strongPowToPi v j ∨ G.Adj (strongPowToPi u j) (strongPowToPi v j) :=
        fun j => hall j.succ
      have hor : strongPowToPi u = strongPowToPi v ∨
          (strongPowPi G d).Adj (strongPowToPi u) (strongPowToPi v) :=
        eq_or_strongPowPi_adj.mpr htail
      cases hor with
      | inl heq => exact Or.inl (strongPowToPi_injective heq)
      | inr hadj => exact Or.inr ((strongPowEquivPi_adj_iff G d u v).mp hadj)
    · rintro ⟨hhead, htail⟩ i
      refine Fin.cases hhead (fun j => ?_) i
      have hor : strongPowToPi u = strongPowToPi v ∨
          (strongPowPi G d).Adj (strongPowToPi u) (strongPowToPi v) := by
        cases htail with
        | inl heq => exact Or.inl (congrArg strongPowToPi heq)
        | inr hadj => exact Or.inr ((strongPowEquivPi_adj_iff G d u v).mpr hadj)
      exact eq_or_strongPowPi_adj.mp hor j

/-- Canonical graph isomorphism between nested `strongPow G d` and textbook `strongPowPi G d`. -/
def strongPowEquivPi {V : Type u} (G : SimpleGraph V) (d : Nat) :
    strongPow G d ≃g strongPowPi G d where
  toFun := strongPowToPi
  invFun := piToStrongPow
  left_inv := piToStrongPow_toPi
  right_inv := strongPowToPi_fromPi
  map_adj_iff {u v} := strongPowEquivPi_adj_iff G d u v

/-! ## Decidable Finite-Graph Helpers (`List`, `Bool`, `Nat` Bitmask) -/

/-- Check pairwise non-adjacency between a vertex `u` and every vertex in `xs`. -/
def checkNonAdjFrom {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (u : V) : List V → Bool
  | [] => true
  | v :: vs => decide (u = v ∨ ¬ G.Adj u v) && checkNonAdjFrom G u vs

/-- Check pairwise adjacency (when distinct) between a vertex `u` and every vertex in `xs`. -/
def checkAdjFrom {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (u : V) : List V → Bool
  | [] => true
  | v :: vs => decide (u = v ∨ G.Adj u v) && checkAdjFrom G u vs

/-- Check that a list contains no duplicate vertices. -/
def checkNodup {V : Type u} [DecidableEq V] : List V → Bool
  | [] => true
  | u :: us => !us.contains u && checkNodup us

/-- Check that every pair of distinct vertices in `xs` is non-adjacent in `G`. -/
def checkIndepList {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    List V → Bool
  | [] => true
  | u :: us => checkNonAdjFrom G u us && checkIndepList G us

/-- Check that `xs` is duplicate-free and an independent set of `G`. -/
def checkIndepNodupList {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (xs : List V) : Bool :=
  checkNodup xs && checkIndepList G xs

/-- Check that every pair of distinct vertices in `xs` is adjacent in `G`. -/
def checkCliqueList {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    List V → Bool
  | [] => true
  | u :: us => checkAdjFrom G u us && checkCliqueList G us

/-- Check that `xs` is duplicate-free and a clique of `G`. -/
def checkCliqueNodupList {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (xs : List V) : Bool :=
  checkNodup xs && checkCliqueList G xs

theorem checkNonAdjFrom_sound {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (u : V) : ∀ {xs : List V}, checkNonAdjFrom G u xs = true →
      ∀ v ∈ xs, u ≠ v → ¬ G.Adj u v
  | [], _, _, hv, _ => nomatch hv
  | w :: ws, h, v, hv, hne => by
    simp only [checkNonAdjFrom, Bool.and_eq_true, decide_eq_true_eq] at h
    cases hv with
    | head =>
      cases h.1 with
      | inl heq => exact False.elim (hne heq)
      | inr hna => exact hna
    | tail _ hmem =>
      exact checkNonAdjFrom_sound G u h.2 v hmem hne

theorem checkNonAdjFrom_complete {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (u : V) : ∀ {xs : List V}, (∀ v ∈ xs, u ≠ v → ¬ G.Adj u v) →
      checkNonAdjFrom G u xs = true
  | [], _ => rfl
  | w :: ws, h => by
    simp only [checkNonAdjFrom, Bool.and_eq_true, decide_eq_true_eq]
    constructor
    · by_cases heq : u = w
      · exact Or.inl heq
      · exact Or.inr (h w (List.Mem.head ws) heq)
    · exact checkNonAdjFrom_complete G u (fun v hv => h v (List.Mem.tail w hv))

theorem checkAdjFrom_sound {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj]
    (u : V) : ∀ {xs : List V}, checkAdjFrom G u xs = true →
      ∀ v ∈ xs, u ≠ v → G.Adj u v
  | [], _, _, hv, _ => nomatch hv
  | w :: ws, h, v, hv, hne => by
    simp only [checkAdjFrom, Bool.and_eq_true, decide_eq_true_eq] at h
    cases hv with
    | head =>
      cases h.1 with
      | inl heq => exact False.elim (hne heq)
      | inr hadj => exact hadj
    | tail _ hmem =>
      exact checkAdjFrom_sound G u h.2 v hmem hne

theorem checkIndepList_sound {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ {xs : List V}, checkIndepList G xs = true → G.IsIndepSet (fun v => v ∈ xs)
  | [], _, _, _, ha, _, _, _ => nomatch ha
  | u :: us, h, a, b, ha, hb, hne, hadj => by
    simp only [checkIndepList, Bool.and_eq_true] at h
    cases ha with
    | head =>
      cases hb with
      | head => exact hne rfl
      | tail _ hmem => exact checkNonAdjFrom_sound G u h.1 b hmem hne hadj
    | tail _ hma =>
      cases hb with
      | head => exact checkNonAdjFrom_sound G u h.1 a hma hne.symm (G.symm hadj)
      | tail _ hmb => exact checkIndepList_sound G h.2 hma hmb hne hadj

theorem checkIndepList_complete {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ {xs : List V}, G.IsIndepSet (fun v => v ∈ xs) → checkIndepList G xs = true
  | [], _ => rfl
  | u :: us, h => by
    simp only [checkIndepList, Bool.and_eq_true]
    constructor
    · exact checkNonAdjFrom_complete G u (fun v hv => h (List.Mem.head us) (List.Mem.tail u hv))
    · exact checkIndepList_complete G (fun _ _ ha hb => h (List.Mem.tail u ha) (List.Mem.tail u hb))

theorem checkCliqueList_sound {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ {xs : List V}, checkCliqueList G xs = true → G.IsClique (fun v => v ∈ xs)
  | [], _, _, _, ha, _, _ => nomatch ha
  | u :: us, h, a, b, ha, hb, hne => by
    simp only [checkCliqueList, Bool.and_eq_true] at h
    cases ha with
    | head =>
      cases hb with
      | head => exact False.elim (hne rfl)
      | tail _ hmem => exact checkAdjFrom_sound G u h.1 b hmem hne
    | tail _ hma =>
      cases hb with
      | head => exact G.symm (checkAdjFrom_sound G u h.1 a hma hne.symm)
      | tail _ hmb => exact checkCliqueList_sound G h.2 hma hmb hne

theorem checkNodup_sound {V : Type u} [DecidableEq V] :
    ∀ {xs : List V}, checkNodup xs = true → xs.Nodup
  | [], _ => List.Pairwise.nil
  | u :: us, h => by
    simp only [checkNodup, Bool.and_eq_true, Bool.not_eq_true'] at h
    refine List.Pairwise.cons ?_ (checkNodup_sound h.2)
    intro v hv heq
    subst heq
    have hcont : us.contains u = true := List.contains_iff_mem.mpr hv
    rw [h.1] at hcont
    cases hcont

theorem checkIndepNodupList_sound {V : Type u} [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] {xs : List V}
    (h : checkIndepNodupList G xs = true) :
    xs.Nodup ∧ G.IsIndepSet (fun v => v ∈ xs) := by
  simp only [checkIndepNodupList, Bool.and_eq_true] at h
  exact ⟨checkNodup_sound h.1, checkIndepList_sound G h.2⟩

theorem checkCliqueNodupList_sound {V : Type u} [DecidableEq V]
    (G : SimpleGraph V) [DecidableRel G.Adj] {xs : List V}
    (h : checkCliqueNodupList G xs = true) :
    xs.Nodup ∧ G.IsClique (fun v => v ∈ xs) := by
  simp only [checkCliqueNodupList, Bool.and_eq_true] at h
  exact ⟨checkNodup_sound h.1, checkCliqueList_sound G h.2⟩

/-! ### `Nat` Bitmask Checkers for `Fin n` Graphs -/

/-- Test whether vertex `u : Fin n` belongs to the bitmask `mask : Nat`. -/
def maskMem {n : Nat} (mask : Nat) (u : Fin n) : Prop :=
  mask.testBit u.val = true

/-- Count the number of set bits in positions `0, ..., n - 1` of `mask`. -/
def popcountMask : Nat → Nat → Nat
  | 0, _ => 0
  | k + 1, mask => (if mask.testBit k then 1 else 0) + popcountMask k mask

/-- Check that every pair of distinct vertices `u, v < n` in `mask` is non-adjacent in `G`. -/
def checkIndepMask {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj] (mask : Nat) : Bool :=
  (List.finRange n).all fun u =>
    if mask.testBit u.val then
      (List.finRange n).all fun v =>
        if mask.testBit v.val then
          decide (u = v ∨ ¬ G.Adj u v)
        else true
    else true

theorem checkIndepMask_sound {n : Nat} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj]
    {mask : Nat} (h : checkIndepMask G mask = true) :
    G.IsIndepSet (maskMem mask) := by
  intro u v hu hv hne hadj
  have h1 := List.all_eq_true.mp h u (List.mem_finRange u)
  rw [hu] at h1
  simp only [↓reduceIte] at h1
  have h2 := List.all_eq_true.mp h1 v (List.mem_finRange v)
  rw [hv] at h2
  simp only [↓reduceIte, decide_eq_true_eq] at h2
  cases h2 with
  | inl heq => exact hne heq
  | inr hna => exact hna hadj

/-- Check whether `f : Fin n → Fin n → Bool` is symmetric on `Fin n`. -/
def isSymmBool {n : Nat} (f : Fin n → Fin n → Bool) : Bool :=
  (List.finRange n).all fun u =>
    (List.finRange n).all fun v =>
      f u v == f v u

/-- Check whether `f : Fin n → Fin n → Bool` is irreflexive on `Fin n`. -/
def isLooplessBool {n : Nat} (f : Fin n → Fin n → Bool) : Bool :=
  (List.finRange n).all fun u => !(f u u)

theorem isSymmBool_sound {n : Nat} {f : Fin n → Fin n → Bool}
    (h : isSymmBool f = true) : ∀ u v : Fin n, f u v = f v u := by
  intro u v
  have h1 := List.all_eq_true.mp h u (List.mem_finRange u)
  have h2 := List.all_eq_true.mp h1 v (List.mem_finRange v)
  exact beq_iff_eq.mp h2

theorem isLooplessBool_sound {n : Nat} {f : Fin n → Fin n → Bool}
    (h : isLooplessBool f = true) : ∀ u : Fin n, f u u = false := by
  intro u
  have h1 := List.all_eq_true.mp h u (List.mem_finRange u)
  exact Bool.not_eq_true' _ |>.mp (by simpa using h1)

/-! ### Bitwise Word Conflict Checker for `G^{⊠d}` -/

/-- Two coordinate lists of length `d` conflict in `G^{⊠d}` iff every coordinate is equal
or adjacent in `G`. -/
def wordClose {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    List V → List V → Bool
  | [], [] => true
  | x :: xs, y :: ys => decide (x = y ∨ G.Adj x y) && wordClose G xs ys
  | _, _ => false

/-- Check whether a list of words (representing elements of `V^d`) has no distinct
conflicting pair in `G^{⊠d}`. -/
def checkIndepWords {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    List (List V) → Bool
  | [] => true
  | w :: ws => ws.all (fun w' => decide (w = w') || !wordClose G w w') && checkIndepWords G ws

theorem wordClose_iff_getElem {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ {xs ys : List V}, xs.length = ys.length →
      (wordClose G xs ys = true ↔
        ∀ (i : Nat) (h1 : i < xs.length) (h2 : i < ys.length),
          xs[i]'h1 = ys[i]'h2 ∨ G.Adj (xs[i]'h1) (ys[i]'h2))
  | [], [], _ => by
    simp only [wordClose, true_iff]
    intro i h1; cases h1
  | x :: xs, y :: ys, hlen => by
    have hlen' : xs.length = ys.length := Nat.succ.inj hlen
    simp only [wordClose, Bool.and_eq_true, decide_eq_true_eq, wordClose_iff_getElem G hlen']
    constructor
    · rintro ⟨h0, htail⟩ i h1 h2
      cases i with
      | zero => exact h0
      | succ j => exact htail j (Nat.lt_of_succ_lt_succ h1) (Nat.lt_of_succ_lt_succ h2)
    · intro hall
      refine ⟨hall 0 (Nat.zero_lt_succ _) (Nat.zero_lt_succ _), fun j hj1 hj2 => ?_⟩
      exact hall (j + 1) (Nat.succ_lt_succ hj1) (Nat.succ_lt_succ hj2)

theorem wordClose_symm {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ {xs ys : List V}, wordClose G xs ys = wordClose G ys xs
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | x :: xs, y :: ys => by
    simp only [wordClose, wordClose_symm G (xs := xs) (ys := ys)]
    have h0 : decide (x = y ∨ G.Adj x y) = decide (y = x ∨ G.Adj y x) := by
      apply Bool.eq_iff_iff.mpr
      simp only [decide_eq_true_eq]
      exact ⟨fun h => h.imp Eq.symm G.symm, fun h => h.imp Eq.symm G.symm⟩
    rw [h0]

theorem checkIndepWords_sound {V : Type u} [DecidableEq V] (G : SimpleGraph V) [DecidableRel G.Adj] :
    ∀ {ws : List (List V)}, checkIndepWords G ws = true →
      ∀ w₁ ∈ ws, ∀ w₂ ∈ ws, w₁ ≠ w₂ → wordClose G w₁ w₂ = false
  | [], _, _, h1, _, _, _ => nomatch h1
  | w :: ws, h, w₁, h1, w₂, h2, hne => by
    simp only [checkIndepWords, Bool.and_eq_true] at h
    cases h1 with
    | head =>
      cases h2 with
      | head => exact False.elim (hne rfl)
      | tail _ hm2 =>
        have hp := List.all_eq_true.mp h.1 w₂ hm2
        simp only [Bool.or_eq_true, decide_eq_true_eq, Bool.not_eq_true'] at hp
        exact hp.resolve_left hne
    | tail _ hm1 =>
      cases h2 with
      | head =>
        have hp := List.all_eq_true.mp h.1 w₁ hm1
        simp only [Bool.or_eq_true, decide_eq_true_eq, Bool.not_eq_true'] at hp
        rw [wordClose_symm]
        exact hp.resolve_left hne.symm
      | tail _ hm2 =>
        exact checkIndepWords_sound G h.2 w₁ hm1 w₂ hm2 hne

/-! ## Kernel-Verified Sanity Theorems (`decide`, Zero `native_decide`) -/

theorem checkNodup_complete {V : Type u} [DecidableEq V] :
    ∀ {xs : List V}, xs.Nodup → checkNodup xs = true
  | [], _ => rfl
  | u :: us, hnod => by
    cases hnod with
    | cons hnot hrest =>
      simp only [checkNodup, Bool.and_eq_true, Bool.not_eq_true']
      refine ⟨?_, checkNodup_complete hrest⟩
      cases hc : us.contains u with
      | false => rfl
      | true => exact False.elim (hnot u (List.contains_iff_mem.mp hc) rfl)

theorem nodup_finRange_pure (m : Nat) : (List.finRange m).Nodup := by
  exact List.pairwise_iff_getElem.mpr fun i j hi hj hij => by
    intro heq
    have hval := congrArg Fin.val heq
    simp only [List.getElem_finRange] at hval
    exact Nat.ne_of_lt hij hval

theorem kbar_all_indep_check (m : Nat) :
    checkIndepNodupList (Kbar m) (List.finRange m) = true := by
  simp only [checkIndepNodupList, Bool.and_eq_true]
  exact ⟨checkNodup_complete (nodup_finRange_pure m),
    checkIndepList_complete (Kbar m) (SimpleGraph.isIndepSet_bot _)⟩

theorem c5_indep_0_2 :
    checkIndepNodupList C5 [⟨0, by decide⟩, ⟨2, by decide⟩] = true := by decide

theorem c7_indep_0_2_4 :
    checkIndepNodupList C7 [⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩] = true := by decide

theorem c7bar_clique_0_2_4 :
    checkCliqueNodupList C7bar [⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩] = true := by decide

theorem c7bar_indep_0_1 :
    checkIndepNodupList C7bar [⟨0, by decide⟩, ⟨1, by decide⟩] = true := by decide

theorem c7_adj_0_1 : C7.Adj ⟨0, by decide⟩ ⟨1, by decide⟩ := by decide
theorem c7_adj_0_6 : C7.Adj ⟨0, by decide⟩ ⟨6, by decide⟩ := by decide
theorem c7_not_adj_0_2 : ¬ C7.Adj ⟨0, by decide⟩ ⟨2, by decide⟩ := by decide
theorem c7_not_adj_0_3 : ¬ C7.Adj ⟨0, by decide⟩ ⟨3, by decide⟩ := by decide

theorem c7_mask_0_2_4_indep : checkIndepMask C7 0b0010101 = true := by decide
theorem c7_mask_0_2_4_size : popcountMask 7 0b0010101 = 3 := by decide
theorem c5_mask_0_2_indep : checkIndepMask C5 0b00101 = true := by decide
theorem c5_mask_0_2_size : popcountMask 5 0b00101 = 2 := by decide

/-- Exhaustive kernel proof that `α(C₅) ≤ 2` over all `2^5 = 32` subsets. -/
theorem c5_alpha_le_two :
    (List.range 32).all (fun m => !checkIndepMask C5 m || decide (popcountMask 5 m ≤ 2)) = true := by
  decide

/-- Exhaustive kernel proof that `α(C₇) ≤ 3` over all `2^7 = 128` subsets. -/
theorem c7_alpha_le_three :
    (List.range 128).all (fun m => !checkIndepMask C7 m || decide (popcountMask 7 m ≤ 3)) = true := by
  decide

/-- Exhaustive kernel proof that `α(C₇ᶜ) ≤ 2` over all `2^7 = 128` subsets. -/
theorem c7bar_alpha_le_two :
    (List.range 128).all (fun m => !checkIndepMask C7bar m || decide (popcountMask 7 m ≤ 2)) = true := by
  decide

/-- Verified diagonal independent set of size 7 in `C₇ ⊠ C₇ᶜ`. -/
theorem c7_prod_c7bar_diag_indep :
    checkIndepNodupList (C7 ⊠ C7bar)
      ((List.finRange 7).map fun i => (i, i)) = true := by
  decide

theorem c7_prod_c7bar_diag_length :
    ((List.finRange 7).map fun i => (i, i)).length = 7 := by
  decide

theorem c5_indep_0_2_sound :
    ([⟨0, by decide⟩, ⟨2, by decide⟩] : List (Fin 5)).Nodup ∧
      C5.IsIndepSet (fun v => v ∈ [⟨0, by decide⟩, ⟨2, by decide⟩]) :=
  checkIndepNodupList_sound C5 c5_indep_0_2

theorem c7_indep_0_2_4_sound :
    ([⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩] : List (Fin 7)).Nodup ∧
      C7.IsIndepSet (fun v => v ∈ [⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩]) :=
  checkIndepNodupList_sound C7 c7_indep_0_2_4

theorem c7_mask_0_2_4_sound : C7.IsIndepSet (maskMem 0b0010101) :=
  checkIndepMask_sound C7 c7_mask_0_2_4_indep

theorem c7bar_clique_0_2_4_sound :
    ([⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩] : List (Fin 7)).Nodup ∧
      C7bar.IsClique (fun v => v ∈ [⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩]) :=
  checkCliqueNodupList_sound C7bar c7bar_clique_0_2_4

theorem c7bar_indep_0_1_sound :
    ([⟨0, by decide⟩, ⟨1, by decide⟩] : List (Fin 7)).Nodup ∧
      C7bar.IsIndepSet (fun v => v ∈ [⟨0, by decide⟩, ⟨1, by decide⟩]) :=
  checkIndepNodupList_sound C7bar c7bar_indep_0_1

theorem c7_prod_c7bar_diag_sound :
    ((List.finRange 7).map fun i => (i, i)).Nodup ∧
      (C7 ⊠ C7bar).IsIndepSet (fun p => p ∈ (List.finRange 7).map fun i => (i, i)) :=
  checkIndepNodupList_sound (C7 ⊠ C7bar) c7_prod_c7bar_diag_indep

end ShannonC7

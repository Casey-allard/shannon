/-!
# Vrana Axiom 3: Graph Co-Homomorphism Contravariance Monotonicity

Standalone pure Lean 4.32.2 module (`Init` only; zero Mathlib, zero `sorry`,
zero `admit`, zero `native_decide`).

This module formalizes Vrana's Axiom 3 for anti-blocking convex corners
`C(G) ⊆ STAB(G)°` (Target (b) in `MASTER_OBSTRUCTION_MAP_2026-12-20.md`):

1. **Simple graphs, complements, and strong product** (`SimpleGraph`,
   `SimpleGraph.compl`, `SimpleGraph.closedAdj`, `SimpleGraph.strongProd`).
2. **Co-homomorphisms** (`CoHom G H`), i.e., functions `f : V → W` preserving
   distinct non-adjacency:
   `∀ {u v}, u ≠ v → ¬ G.adj u v → f u ≠ f v ∧ ¬ H.adj (f u) (f v)`.
   Equivalences proved:
   - graph homomorphisms of complements `Gᶜ → Hᶜ` (`toComplHom` / `ofComplHom`),
   - closed-adjacency reflection `H.closedAdj (f u) (f v) → G.closedAdj u v`
     (`closedAdj_reflect` / `ofClosedAdjReflect`).
   Preorder/category laws (`id`, `comp`, `id_comp`, `comp_id`, `comp_assoc`) and
   strong-product functoriality (`strongProdMap`).
3. **Independent-set preservation & injectivity**:
   `IsIndep G I → (∀ u ∈ I, ∀ v ∈ I, f u = f v → u = v) ∧ IsIndep H (I.map f) ∧
   (I.map f).length = I.length`.
4. **Anti-blocking polar `STAB(G)°` & contravariance (Vrana Axiom 3)**:
   Parameterized over any `OrderedBudgetMonoid α`, plus exact unnormalized
   nonnegative rationals `NNRat` (`num : Nat`, `den : Nat`, `den_pos : 0 < den`).
   - `InStabPolar.pullback`: `b ∈ STAB(H)° → (b ∘ f) ∈ STAB(G)°`.
   - `VranaCorner`: Axioms 1–3 (`valid`, `kronecker`, `cohom_contravariant`) and
     uniform-radius monotonicity (`uniform_le_of_cohom`).
   - `stabPolar_fails_kronecker_C5`: `STAB°` satisfies Axioms 1 & 3, yet fails
     Axiom 2 on `C_5 ⊠ C_5` (witnessed by `[(0,0),(1,2),(2,4),(3,1),(4,3)]`).
5. **Explicit kernel-verified co-homomorphisms** (via `allFin` + `decide`):
   - `C_5 ≤ C_7` (`[0, 1, 2, 3, 4]`)
   - `C̄_7 ≤ C_5` (`[0, 2, 4, 2, 4, 1, 3]`)
   - `C̄_7 ≤ C_7` (composition `C̄_7 ≤ C_5 ≤ C_7`)
   - `P_6 ≤ C_7` (`[0, 0, 2, 2, 4, 4]`)
   - `P_6 ≤ K̄_3` (`[0, 0, 1, 1, 2, 2]`) and `K̄_3 ≤ P_6` (`[0, 2, 4]`)
   - `P_3 ≤ K̄_2` (`[0, 0, 1]`) and `K̄_2 ≤ P_3` (`[0, 2]`)
   - `C_4 ≤ K̄_2` (`[0, 0, 1, 1]`) and `K̄_2 ≤ C_4` (`[0, 2]`)
6. **Non-triviality, independence bounds, and impossibility proofs**:
   - `alpha_C5_le_2`, `alpha_C7_le_3`
   - `no_cohom_C7_C5`: `CoHom C_7 C_5 → False`
   - `no_cohom_C5_Kbar2`: `CoHom C_5 K̄_2 → False`
   - Pullbacks of `(1/3)·1_7 ∈ STAB(C_7)°` and `(1/2)·1_5 ∈ STAB(C_5)°`
   - `VranaCorner` radius chain `C_7 → C_5 → C̄_7`, `K̄_3 ↔ P_6 → C_7`,
     `K̄_2 ↔ P_3 ↔ C_4`, plus exact radius upper bounds (`1/3`, `1/2`).
-/

namespace VranaCohom

/-! ## 1. Simple graphs, complements, and strong product -/

/-- A loopless symmetric simple graph on vertex type `V`. -/
structure SimpleGraph (V : Type u) where
  adj : V → V → Prop
  symm : ∀ {u v : V}, adj u v → adj v u
  loopless : ∀ (v : V), ¬ adj v v

namespace SimpleGraph

/-- Graph complement `Gᶜ`: distinct non-adjacent vertices of `G`. -/
def compl {V : Type u} (G : SimpleGraph V) : SimpleGraph V where
  adj u v := u ≠ v ∧ ¬ G.adj u v
  symm := fun ⟨hne, hna⟩ => ⟨hne.symm, fun h => hna (G.symm h)⟩
  loopless := fun _ ⟨hne, _⟩ => hne rfl

/-- Closed adjacency (confusability) relation: equal or adjacent. -/
def closedAdj {V : Type u} (G : SimpleGraph V) (u v : V) : Prop :=
  u = v ∨ G.adj u v

/-- Strong (confusability) product `G ⊠ H`. -/
def strongProd {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) :
    SimpleGraph (V × W) where
  adj p q := p ≠ q ∧ G.closedAdj p.1 q.1 ∧ H.closedAdj p.2 q.2
  symm := by
    intro p q ⟨hne, h1, h2⟩
    refine ⟨hne.symm, ?_, ?_⟩
    · cases h1 with
      | inl e => exact Or.inl e.symm
      | inr a => exact Or.inr (G.symm a)
    · cases h2 with
      | inl e => exact Or.inl e.symm
      | inr a => exact Or.inr (H.symm a)
  loopless := fun _ ⟨hne, _⟩ => hne rfl

/-- Graph homomorphism `G → H` preserving adjacency. -/
structure Hom {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  map_adj : ∀ {u v : V}, G.adj u v → H.adj (toFun u) (toFun v)

/-- Construct a `SimpleGraph (Fin n)` from a symmetric irreflexive `Bool` adjacency matrix. -/
def ofBool {n : Nat} (adjB : Fin n → Fin n → Bool)
    (hsymm : ∀ u v : Fin n, adjB u v = true → adjB v u = true)
    (hloop : ∀ v : Fin n, adjB v v = false) : SimpleGraph (Fin n) where
  adj u v := adjB u v = true
  symm := fun h => hsymm _ _ h
  loopless := fun v h => by rw [hloop v] at h; cases h

end SimpleGraph

infixl:70 " ⊠ " => SimpleGraph.strongProd

/-! ## 2. Graph co-homomorphisms (`G ≤ H`, i.e., `Gᶜ → Hᶜ`) -/

/-- A graph co-homomorphism `f : G ≤ H` maps distinct non-adjacent vertices of `G`
to distinct non-adjacent vertices of `H` (equivalently, a homomorphism `Gᶜ → Hᶜ`). -/
structure CoHom {V : Type u} {W : Type v} (G : SimpleGraph V) (H : SimpleGraph W) where
  toFun : V → W
  map_nonadj : ∀ {u v : V}, u ≠ v → ¬ G.adj u v →
    toFun u ≠ toFun v ∧ ¬ H.adj (toFun u) (toFun v)

namespace CoHom

instance {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W} :
    CoeFun (CoHom G H) (fun _ => V → W) := ⟨CoHom.toFun⟩

@[ext]
theorem ext {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    {f g : CoHom G H} (h : ∀ v : V, f v = g v) : f = g := by
  cases f; cases g; simp only [mk.injEq]; exact funext h

/-- A co-homomorphism `G ≤ H` is a graph homomorphism `Gᶜ → Hᶜ`. -/
def toComplHom {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : CoHom G H) : SimpleGraph.Hom G.compl H.compl where
  toFun := f.toFun
  map_adj := fun ⟨hne, hna⟩ => f.map_nonadj hne hna

/-- Every graph homomorphism `Gᶜ → Hᶜ` gives a co-homomorphism `G ≤ H`. -/
def ofComplHom {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (f : SimpleGraph.Hom G.compl H.compl) : CoHom G H where
  toFun := f.toFun
  map_nonadj := fun hne hna => f.map_adj ⟨hne, hna⟩

theorem toComplHom_ofComplHom {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : SimpleGraph.Hom G.compl H.compl) :
    (ofComplHom f).toComplHom = f := rfl

theorem ofComplHom_toComplHom {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) :
    ofComplHom f.toComplHom = f := rfl

/-- Closed-adjacency reflection: if `f u` and `f v` are equal or adjacent in `H`,
then `u` and `v` are equal or adjacent in `G`. -/
theorem closedAdj_reflect {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H)
    {u v : V} (heq_or_adj : H.closedAdj (f u) (f v))
    [Decidable (u = v)] [Decidable (G.adj u v)] :
    G.closedAdj u v := by
  by_cases huv : u = v
  · exact Or.inl huv
  · by_cases hadj : G.adj u v
    · exact Or.inr hadj
    · exfalso
      have ⟨hfne, hfna⟩ := f.map_nonadj huv hadj
      cases heq_or_adj with
      | inl hfe => exact hfne hfe
      | inr hfa => exact hfna hfa

/-- Conversely, reflecting closed adjacency implies `CoHom` constructively. -/
def ofClosedAdjReflect {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : V → W)
    (hrefl : ∀ {u v : V}, H.closedAdj (f u) (f v) → G.closedAdj u v) :
    CoHom G H where
  toFun := f
  map_nonadj := by
    intro u v hne hna
    constructor
    · intro hfe
      cases hrefl (Or.inl hfe) with
      | inl e => exact hne e
      | inr a => exact hna a
    · intro hfa
      cases hrefl (Or.inr hfa) with
      | inl e => exact hne e
      | inr a => exact hna a

/-- Identity co-homomorphism `G ≤ G`. -/
def id {V : Type u} (G : SimpleGraph V) : CoHom G G where
  toFun := fun v => v
  map_nonadj := fun hne hna => ⟨hne, hna⟩

/-- Composition of co-homomorphisms: `G ≤ H` and `H ≤ K` yield `G ≤ K`. -/
def comp {V : Type u} {W : Type v} {X : Type w}
    {G : SimpleGraph V} {H : SimpleGraph W} {K : SimpleGraph X}
    (g : CoHom H K) (f : CoHom G H) : CoHom G K where
  toFun := fun v => g (f v)
  map_nonadj := by
    intro u v hne hna
    have ⟨hfne, hfna⟩ := f.map_nonadj hne hna
    exact g.map_nonadj hfne hfna

@[simp] theorem id_comp {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) :
    comp (id H) f = f := rfl

@[simp] theorem comp_id {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) :
    comp f (id G) = f := rfl

theorem comp_assoc {V : Type u} {W : Type v} {X : Type w} {Y : Type z}
    {G : SimpleGraph V} {H : SimpleGraph W} {K : SimpleGraph X} {L : SimpleGraph Y}
    (h : CoHom K L) (g : CoHom H K) (f : CoHom G H) :
    comp h (comp g f) = comp (comp h g) f := rfl

/-- Transport a co-homomorphism along graph equality of the domain. -/
def castLeft {V : Type u} {W : Type v} {G₁ G₂ : SimpleGraph V} {H : SimpleGraph W}
    (h : G₁ = G₂) (f : CoHom G₁ H) : CoHom G₂ H :=
  h ▸ f

/-- Strong-product functoriality: `G₁ ≤ H₁` and `G₂ ≤ H₂` imply `G₁ ⊠ G₂ ≤ H₁ ⊠ H₂`. -/
def strongProdMap {V₁ : Type u} {W₁ : Type v} {V₂ : Type w} {W₂ : Type z}
    {G₁ : SimpleGraph V₁} {H₁ : SimpleGraph W₁}
    {G₂ : SimpleGraph V₂} {H₂ : SimpleGraph W₂}
    [DecidableEq V₁] [∀ u v : V₁, Decidable (G₁.adj u v)]
    (f₁ : CoHom G₁ H₁) (f₂ : CoHom G₂ H₂) : CoHom (G₁ ⊠ G₂) (H₁ ⊠ H₂) where
  toFun := fun p => (f₁ p.1, f₂ p.2)
  map_nonadj := by
    intro p q hne hna
    by_cases h1eq : p.1 = q.1
    · have h2ne : p.2 ≠ q.2 := by
        intro h2eq
        exact hne (Prod.ext h1eq h2eq)
      have h2na : ¬ G₂.adj p.2 q.2 := by
        intro h2a
        exact hna ⟨hne, Or.inl h1eq, Or.inr h2a⟩
      have ⟨hf2ne, hf2na⟩ := f₂.map_nonadj h2ne h2na
      constructor
      · intro hpeq; exact hf2ne (congrArg Prod.snd hpeq)
      · intro hpadj
        cases hpadj.2.2 with
        | inl e => exact hf2ne e
        | inr a => exact hf2na a
    · by_cases h1a : G₁.adj p.1 q.1
      · -- First coord is adjacent, so second coord must fail closedAdj.
        have h2fail : ¬ G₂.closedAdj p.2 q.2 := fun h2c => hna ⟨hne, Or.inr h1a, h2c⟩
        have h2ne : p.2 ≠ q.2 := fun e => h2fail (Or.inl e)
        have h2na : ¬ G₂.adj p.2 q.2 := fun a => h2fail (Or.inr a)
        have ⟨hf2ne, hf2na⟩ := f₂.map_nonadj h2ne h2na
        constructor
        · intro hpeq; exact hf2ne (congrArg Prod.snd hpeq)
        · intro hpadj
          cases hpadj.2.2 with
          | inl e => exact hf2ne e
          | inr a => exact hf2na a
      · have ⟨hf1ne, hf1na⟩ := f₁.map_nonadj h1eq h1a
        constructor
        · intro hpeq; exact hf1ne (congrArg Prod.fst hpeq)
        · intro hpadj
          cases hpadj.2.1 with
          | inl e => exact hf1ne e
          | inr a => exact hf1na a

end CoHom

/-! ## 3. Independent sets: injectivity & preservation under co-homomorphisms -/

/-- A duplicate-free list `I` is an independent set of `G` when no two vertices in `I`
are adjacent. -/
def IsIndep {V : Type u} (G : SimpleGraph V) (I : List V) : Prop :=
  I.Nodup ∧ ∀ u ∈ I, ∀ v ∈ I, ¬ G.adj u v

theorem CoHom.injOn_indep {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H)
    {I : List V} (hI : IsIndep G I)
    {u v : V} (hu : u ∈ I) (hv : v ∈ I) (heq : f u = f v)
    [Decidable (u = v)] : u = v := by
  by_cases huv : u = v
  · exact huv
  · exfalso
    have hna : ¬ G.adj u v := hI.2 u hu v hv
    exact (f.map_nonadj huv hna).1 heq

/-- Helper: `f` maps a duplicate-free independent list to a duplicate-free list
(completely constructive — zero decidability assumptions needed). -/
theorem CoHom.nodup_map_of_indep {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) :
    ∀ {I : List V}, IsIndep G I → (I.map f).Nodup
  | [], _ => List.nodup_nil
  | u :: rest, ⟨hnodup, hna⟩ => by
    have ⟨hu_notin, hrest_nodup⟩ := List.nodup_cons.mp hnodup
    have hrest_indep : IsIndep G rest :=
      ⟨hrest_nodup, fun x hx y hy =>
        hna x (List.mem_cons_of_mem u hx) y (List.mem_cons_of_mem u hy)⟩
    have hrest_map_nodup : (rest.map f).Nodup := f.nodup_map_of_indep hrest_indep
    refine List.nodup_cons.mpr ⟨?_, hrest_map_nodup⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨v, hv_rest, hfvu⟩
    have huv : u ≠ v := fun e => hu_notin (e ▸ hv_rest)
    have hna_uv : ¬ G.adj u v :=
      hna u (List.mem_cons_self) v (List.mem_cons_of_mem u hv_rest)
    exact (f.map_nonadj huv hna_uv).1 hfvu.symm

/-- Every co-homomorphism `f : G ≤ H` maps independent sets of `G` to independent
sets of `H` (completely constructive — zero `Classical.choice` or `DecidableEq`). -/
theorem CoHom.map_indep {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H)
    {I : List V} (hI : IsIndep G I) : IsIndep H (I.map f) := by
  refine ⟨f.nodup_map_of_indep hI, ?_⟩
  intro x hx y hy
  rcases List.mem_map.mp hx with ⟨u, huI, rfl⟩
  rcases List.mem_map.mp hy with ⟨v, hvI, rfl⟩
  intro hadj
  have hnot_ne : ¬ (u ≠ v) := fun huv => (f.map_nonadj huv (hI.2 u huI v hvI)).2 hadj
  exact hnot_ne (fun heq => H.loopless (f u) (heq ▸ hadj))

/-- Fully constructive version of `map_indep` with `[DecidableEq V]` (zero `Classical.choice`). -/
theorem CoHom.map_indep' {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) [DecidableEq V]
    {I : List V} (hI : IsIndep G I) : IsIndep H (I.map f) := by
  refine ⟨f.nodup_map_of_indep hI, ?_⟩
  intro x hx y hy
  rcases List.mem_map.mp hx with ⟨u, huI, rfl⟩
  rcases List.mem_map.mp hy with ⟨v, hvI, rfl⟩
  by_cases huv : u = v
  · subst huv; exact H.loopless (f u)
  · exact (f.map_nonadj huv (hI.2 u huI v hvI)).2

theorem CoHom.map_indep_length {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) (I : List V) :
    (I.map f).length = I.length :=
  List.length_map f

/-- Any co-homomorphism `f : G ≤ H` preserves every independent-set cardinality witness
(so `α(G) ≤ α(H)`). -/
theorem CoHom.exists_indep_of_length {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) [DecidableEq V]
    {I : List V} (hI : IsIndep G I) :
    ∃ J : List W, IsIndep H J ∧ J.length = I.length :=
  ⟨I.map f, f.map_indep' hI, f.map_indep_length I⟩

/-! ## 4. Anti-blocking polar `STAB(G)°`, contravariance (Vrana Axiom 3), and `VranaCorner` -/

/-- Minimal ordered commutative additive monoid with a unit budget `one`
(captures `Nat` scaled by a denominator, exact `NNRat`, `ℚ`, `ℝ`). -/
structure OrderedBudgetMonoid (α : Type u) where
  zero : α
  one : α
  add : α → α → α
  le : α → α → Prop

/-- Sum of weights `b` over a vertex list `I`. -/
def listSum {α : Type u} {V : Type v} (M : OrderedBudgetMonoid α)
    (b : V → α) : List V → α
  | [] => M.zero
  | v :: rest => M.add (b v) (listSum M b rest)

@[simp]
theorem listSum_map {α : Type u} {V : Type v} {W : Type w}
    (M : OrderedBudgetMonoid α) (b : W → α) (f : V → W) :
    ∀ (I : List V), listSum M b (I.map f) = listSum M (fun v => b (f v)) I
  | [] => rfl
  | _ :: rest => congrArg (M.add _) (listSum_map M b f rest)

/-- Membership in the anti-blocking polar `STAB(G)° = {b ≥ 0 : ∑_{v ∈ I} b(v) ≤ 1 ∀ I ∈ I(G)}`. -/
structure InStabPolar {α : Type u} {V : Type v} (M : OrderedBudgetMonoid α)
    (G : SimpleGraph V) (b : V → α) : Prop where
  nonneg : ∀ v : V, M.le M.zero (b v)
  indep_sum_le : ∀ I : List V, IsIndep G I → M.le (listSum M b I) M.one

/-- **Vrana Axiom 3 (Contravariance of `STAB(G)°`):**
For any co-homomorphism `f : G ≤ H` and any weight vector `b ∈ STAB(H)°`,
the pullback `b ∘ f` lies in `STAB(G)°`.
(Note: uses `map_indep'` so it is 100% constructive with zero `Classical.choice`.) -/
theorem InStabPolar.pullback {α : Type u} {V : Type v} {W : Type w}
    (M : OrderedBudgetMonoid α)
    {G : SimpleGraph V} {H : SimpleGraph W} [DecidableEq V]
    (f : CoHom G H) {b : W → α} (hb : InStabPolar M H b) :
    InStabPolar M G (fun v => b (f v)) where
  nonneg := fun v => hb.nonneg (f v)
  indep_sum_le := by
    intro I hI
    rw [← listSum_map M b f I]
    exact hb.indep_sum_le (I.map f) (f.map_indep' hI)

/-- Uniform-radius contravariance on `STAB(G)°`:
if `c · 1_H ∈ STAB(H)°` and `f : G ≤ H`, then `c · 1_G ∈ STAB(G)°`. -/
theorem InStabPolar.uniform_pullback {α : Type u} {V : Type v} {W : Type w}
    (M : OrderedBudgetMonoid α)
    {G : SimpleGraph V} {H : SimpleGraph W} [DecidableEq V]
    (f : CoHom G H) {c : α} (hc : InStabPolar M H (fun _ => c)) :
    InStabPolar M G (fun _ => c) :=
  hc.pullback M f

/-- Exact unnormalized nonnegative rationals `num / den` (`den > 0`), pure `Init`. -/
structure NNRat where
  num : Nat
  den : Nat
  den_pos : 0 < den

namespace NNRat

def zero : NNRat := ⟨0, 1, by decide⟩
def one : NNRat := ⟨1, 1, by decide⟩
def ofNat (n : Nat) : NNRat := ⟨n, 1, by decide⟩
def inv (n : Nat) (hn : 0 < n) : NNRat := ⟨1, n, hn⟩

def add (a b : NNRat) : NNRat :=
  ⟨a.num * b.den + b.num * a.den, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def mul (a b : NNRat) : NNRat :=
  ⟨a.num * b.num, a.den * b.den, Nat.mul_pos a.den_pos b.den_pos⟩

def le (a b : NNRat) : Prop :=
  a.num * b.den ≤ b.num * a.den

def budgetMonoid : OrderedBudgetMonoid NNRat where
  zero := zero
  one := one
  add := add
  le := le

theorem zero_le (a : NNRat) : le zero a := by
  simp [le, zero]

theorem sum_const_eq {V : Type u} (c : NNRat) :
    ∀ (I : List V),
      (listSum budgetMonoid (fun _ => c) I).num * c.den =
        I.length * c.num * (listSum budgetMonoid (fun _ => c) I).den := by
  intro I
  induction I with
  | nil =>
    simp [listSum, budgetMonoid, zero]
  | cons v rest ih =>
    have hstep :
        listSum budgetMonoid (fun _ => c) (v :: rest) =
        add c (listSum budgetMonoid (fun _ => c) rest) := rfl
    rw [hstep]
    generalize listSum budgetMonoid (fun _ => c) rest = r at ih ⊢
    simp only [add, List.length_cons]
    have h1 : (c.num * r.den + r.num * c.den) * c.den =
        c.num * r.den * c.den + r.num * c.den * c.den := Nat.add_mul _ _ _
    rw [h1, ih]
    have h2 : c.num * r.den * c.den = 1 * c.num * (c.den * r.den) := by
      rw [Nat.one_mul, Nat.mul_assoc, Nat.mul_comm r.den c.den]
    have h3 : rest.length * c.num * r.den * c.den =
        rest.length * c.num * (c.den * r.den) := by
      rw [Nat.mul_assoc, Nat.mul_comm r.den c.den]
    rw [h2, h3, ← Nat.add_mul, ← Nat.add_mul, Nat.add_comm 1 rest.length]

/-- Exact criterion for a constant weight `c` to satisfy `∑_{v ∈ I} c ≤ 1`. -/
theorem const_sum_le_one_iff {V : Type u} (c : NNRat) (I : List V) :
    le (listSum budgetMonoid (fun _ => c) I) one ↔ I.length * c.num ≤ c.den := by
  have hscale := sum_const_eq c I
  simp only [le, one, Nat.mul_one, Nat.one_mul]
  generalize listSum budgetMonoid (fun _ => c) I = s at hscale ⊢
  have hd : 0 < c.den := c.den_pos
  have hs : 0 < s.den := s.den_pos
  constructor
  · intro h
    have h1 : s.num * c.den ≤ s.den * c.den := Nat.mul_le_mul_right c.den h
    rw [hscale, Nat.mul_comm s.den c.den] at h1
    exact Nat.le_of_mul_le_mul_right h1 hs
  · intro h
    have h1 : (I.length * c.num) * s.den ≤ c.den * s.den := Nat.mul_le_mul_right s.den h
    rw [← hscale, Nat.mul_comm c.den s.den] at h1
    exact Nat.le_of_mul_le_mul_right h1 hd

/-- Constant weight `c` lies in `STAB(G)°` iff `|I| · c.num ≤ c.den` for every
independent set `I` of `G`. -/
theorem const_in_stabPolar_iff {V : Type u} (G : SimpleGraph V) (c : NNRat) :
    InStabPolar budgetMonoid G (fun _ => c) ↔
      ∀ I : List V, IsIndep G I → I.length * c.num ≤ c.den := by
  constructor
  · intro hb I hI
    exact (const_sum_le_one_iff c I).mp (hb.indep_sum_le I hI)
  · intro h
    refine ⟨fun _ => zero_le c, fun I hI => ?_⟩
    exact (const_sum_le_one_iff c I).mpr (h I hI)

end NNRat

/-- Concrete `NNRat` instance of Vrana Axiom 3 on `STAB(G)°`. -/
theorem inStabPolar_pullback_nnrat {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} [DecidableEq V]
    (f : CoHom G H) {b : W → NNRat} (hb : InStabPolar NNRat.budgetMonoid H b) :
    InStabPolar NNRat.budgetMonoid G (fun v => b (f v)) :=
  hb.pullback NNRat.budgetMonoid f

/-- Vrana's Axioms 1–3 for an anti-blocking convex corner family `C(G) ⊆ STAB(G)°`
over exact `NNRat` weights (Target (b), `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5). -/
structure VranaCorner where
  mem : ∀ {V : Type}, [DecidableEq V] → SimpleGraph V → (V → NNRat) → Prop
  /-- Axiom 1 (Validity): `C(G) ⊆ STAB(G)°`. -/
  valid : ∀ {V : Type} [DecidableEq V] (G : SimpleGraph V) (b : V → NNRat),
    mem G b → InStabPolar NNRat.budgetMonoid G b
  /-- Axiom 2 (Kronecker closure): `C(G) ⊗ C(H) ⊆ C(G ⊠ H)`. -/
  kronecker : ∀ {V W : Type} [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W)
    (bG : V → NNRat) (bH : W → NNRat),
    mem G bG → mem H bH → mem (G ⊠ H) (fun p => NNRat.mul (bG p.1) (bH p.2))
  /-- Axiom 3 (Co-homomorphism contravariance): `f : G ≤ H → b ∈ C(H) → b ∘ f ∈ C(G)`. -/
  cohom_contravariant : ∀ {V W : Type} [DecidableEq V] [DecidableEq W]
    (G : SimpleGraph V) (H : SimpleGraph W)
    (f : CoHom G H) (b : W → NNRat),
    mem H b → mem G (fun v => b (f v))

namespace VranaCorner

/-- Combining Axiom 1 and Axiom 3: any pullback of `b ∈ C(H)` along `f : G ≤ H`
is valid in `STAB(G)°`. -/
theorem valid_pullback (C : VranaCorner) {V W : Type} [DecidableEq V] [DecidableEq W]
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) {b : W → NNRat}
    (hb : C.mem H b) : InStabPolar NNRat.budgetMonoid G (fun v => b (f v)) :=
  C.valid G (fun v => b (f v)) (C.cohom_contravariant G H f b hb)

/-- Uniform radius monotonicity: if `f : G ≤ H` and `c · 1_H ∈ C(H)`, then `c · 1_G ∈ C(G)`.
In terms of the spectral point `φ_C(G) = 1 / r_C(G)`, this states `φ_C(G) ≤ φ_C(H)`. -/
theorem uniform_le_of_cohom (C : VranaCorner) {V W : Type} [DecidableEq V] [DecidableEq W]
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) {c : NNRat}
    (hc : C.mem H (fun _ => c)) : C.mem G (fun _ => c) :=
  C.cohom_contravariant G H f (fun _ => c) hc

/-- Any uniform radius `c` admitted on `H` upper-bounds every independent set of `G`
whenever `f : G ≤ H`: `|I| · c.num ≤ c.den`. -/
theorem indep_bound_of_cohom (C : VranaCorner) {V W : Type} [DecidableEq V] [DecidableEq W]
    {G : SimpleGraph V} {H : SimpleGraph W} (f : CoHom G H) {c : NNRat}
    (hc : C.mem H (fun _ => c)) {I : List V} (hI : IsIndep G I) :
    I.length * c.num ≤ c.den :=
  (NNRat.const_in_stabPolar_iff G c).mp (C.valid G _ (C.uniform_le_of_cohom f hc)) I hI

end VranaCorner

/-! ## 5. Kernel-decidable checker and standard graphs (`K̄_n`, `P_n`, `C_n`, `C̄_n`) -/

/-- Pure `Init` universal quantifier over `Fin n` (for fast kernel `decide`). -/
def allFin : (n : Nat) → (Fin n → Bool) → Bool
  | 0, _ => true
  | n + 1, p =>
      allFin n (fun i => p ⟨i.val, Nat.lt_trans i.isLt (Nat.lt_succ_self n)⟩) &&
      p ⟨n, Nat.lt_succ_self n⟩

theorem allFin_eq_true_iff :
    ∀ {n : Nat} {p : Fin n → Bool}, allFin n p = true ↔ ∀ i : Fin n, p i = true
  | 0, _ => by
    constructor
    · intro _ i; exact absurd i.isLt (Nat.not_lt_zero _)
    · intro _; rfl
  | n + 1, p => by
    simp only [allFin, Bool.and_eq_true]
    rw [allFin_eq_true_iff]
    constructor
    · intro ⟨hprev, hlast⟩ i
      by_cases h : i.val < n
      · exact hprev ⟨i.val, h⟩
      · have heq : i.val = n := Nat.le_antisymm (Nat.le_of_lt_succ i.isLt) (Nat.not_lt.mp h)
        have hi : i = ⟨n, Nat.lt_succ_self n⟩ := Fin.ext heq
        rw [hi]; exact hlast
    · intro hall
      exact ⟨fun i => hall ⟨i.val, Nat.lt_trans i.isLt (Nat.lt_succ_self n)⟩,
             hall ⟨n, Nat.lt_succ_self n⟩⟩

/-- Boolean check that `f : Fin m → Fin n` is a co-homomorphism `(adjG) ≤ (adjH)`. -/
def checkCoHom {m n : Nat} (adjG : Fin m → Fin m → Bool) (adjH : Fin n → Fin n → Bool)
    (f : Fin m → Fin n) : Bool :=
  allFin m fun u =>
    allFin m fun v =>
      if (u != v) && !(adjG u v) then
        (f u != f v) && !(adjH (f u) (f v))
      else true

/-- Build a `CoHom` from a kernel-checked `checkCoHom = true` proof. -/
def mkBoolCoHom {m n : Nat}
    {adjG : Fin m → Fin m → Bool} {adjH : Fin n → Fin n → Bool}
    (hsymG : ∀ u v, adjG u v = true → adjG v u = true)
    (hloopG : ∀ v, adjG v v = false)
    (hsymH : ∀ u v, adjH u v = true → adjH v u = true)
    (hloopH : ∀ v, adjH v v = false)
    (f : Fin m → Fin n)
    (hcheck : checkCoHom adjG adjH f = true) :
    CoHom (SimpleGraph.ofBool adjG hsymG hloopG) (SimpleGraph.ofBool adjH hsymH hloopH) where
  toFun := f
  map_nonadj := by
    intro u v hne hna
    have hu := (allFin_eq_true_iff.mp hcheck) u
    have huv := (allFin_eq_true_iff.mp hu) v
    have hneB : (u != v) = true := by
      simp [bne_iff_ne, hne]
    have hnaB : adjG u v = false := by
      cases h : adjG u v with
      | false => rfl
      | true => exact absurd h hna
    simp only [hneB, hnaB, Bool.not_false, Bool.and_self, ite_true, Bool.and_eq_true] at huv
    constructor
    · exact bne_iff_ne.mp huv.1
    · intro hH
      have hHt : adjH (f u) (f v) = true := hH
      have hHf : adjH (f u) (f v) = false := by
        cases hb : adjH (f u) (f v) with
        | false => rfl
        | true => rw [hb] at huv; cases huv.2
      rw [hHf] at hHt
      cases hHt

/-- Empty graph `K̄_n` adjacency matrix. -/
def emptyAdjB (n : Nat) (_ _ : Fin n) : Bool := false

theorem emptyAdjB_symm (n : Nat) (u v : Fin n) (h : emptyAdjB n u v = true) :
    emptyAdjB n v u = true := by cases h

theorem emptyAdjB_loop (n : Nat) (v : Fin n) : emptyAdjB n v v = false := rfl

def emptyGraph (n : Nat) : SimpleGraph (Fin n) :=
  SimpleGraph.ofBool (emptyAdjB n) (emptyAdjB_symm n) (emptyAdjB_loop n)

/-- Path graph `P_n` adjacency matrix. -/
def pathAdjB (n : Nat) (u v : Fin n) : Bool :=
  (u.val + 1 == v.val) || (v.val + 1 == u.val)

theorem pathAdjB_symm (n : Nat) (u v : Fin n) (h : pathAdjB n u v = true) :
    pathAdjB n v u = true := by
  simp only [pathAdjB, Bool.or_eq_true] at h ⊢
  exact h.symm

theorem pathAdjB_loop (n : Nat) (v : Fin n) : pathAdjB n v v = false := by
  simp [pathAdjB]

def pathGraph (n : Nat) : SimpleGraph (Fin n) :=
  SimpleGraph.ofBool (pathAdjB n) (pathAdjB_symm n) (pathAdjB_loop n)

/-- Cycle graph `C_n` adjacency matrix. -/
def cycleAdjB (n : Nat) (u v : Fin n) : Bool :=
  (u != v) && (((u.val + 1) % n == v.val) || ((v.val + 1) % n == u.val))

theorem cycleAdjB_symm (n : Nat) (u v : Fin n) (h : cycleAdjB n u v = true) :
    cycleAdjB n v u = true := by
  simp only [cycleAdjB, Bool.and_eq_true, Bool.or_eq_true] at h ⊢
  refine ⟨?_, h.2.symm⟩
  exact bne_iff_ne.mpr (bne_iff_ne.mp h.1).symm

theorem cycleAdjB_loop (n : Nat) (v : Fin n) : cycleAdjB n v v = false := by
  simp [cycleAdjB]

def cycleGraph (n : Nat) : SimpleGraph (Fin n) :=
  SimpleGraph.ofBool (cycleAdjB n) (cycleAdjB_symm n) (cycleAdjB_loop n)

/-- Complement of `C_n` as a `Bool` matrix (`C̄_n`). -/
def cycleComplAdjB (n : Nat) (u v : Fin n) : Bool :=
  (u != v) && !(cycleAdjB n u v)

theorem cycleComplAdjB_symm (n : Nat) (u v : Fin n) (h : cycleComplAdjB n u v = true) :
    cycleComplAdjB n v u = true := by
  simp only [cycleComplAdjB, Bool.and_eq_true, Bool.not_eq_true'] at h ⊢
  refine ⟨bne_iff_ne.mpr (bne_iff_ne.mp h.1).symm, ?_⟩
  cases h2 : cycleAdjB n v u with
  | false => rfl
  | true =>
    have := cycleAdjB_symm n v u h2
    rw [h.2] at this; cases this

theorem cycleComplAdjB_loop (n : Nat) (v : Fin n) : cycleComplAdjB n v v = false := by
  simp [cycleComplAdjB]

def cycleCompl (n : Nat) : SimpleGraph (Fin n) :=
  SimpleGraph.ofBool (cycleComplAdjB n) (cycleComplAdjB_symm n) (cycleComplAdjB_loop n)

/-- `cycleCompl n` agrees identically with `(cycleGraph n).compl`. -/
theorem cycleCompl_eq_compl (n : Nat) : cycleCompl n = (cycleGraph n).compl := by
  have hadj : (cycleCompl n).adj = (cycleGraph n).compl.adj := by
    funext u v
    apply propext
    simp only [cycleCompl, cycleGraph, SimpleGraph.compl, SimpleGraph.ofBool,
               cycleComplAdjB, Bool.and_eq_true, bne_iff_ne, Bool.not_eq_true']
    constructor
    · rintro ⟨hne, hf⟩
      exact ⟨hne, fun ht => by rw [ht] at hf; cases hf⟩
    · rintro ⟨hne, hnt⟩
      refine ⟨hne, ?_⟩
      cases hb : cycleAdjB n u v with
      | false => rfl
      | true => exact absurd hb hnt
  cases h1 : cycleCompl n
  cases h2 : (cycleGraph n).compl
  rw [h1, h2] at hadj
  dsimp only at hadj
  subst hadj
  rfl

/-! ## 6. Explicit kernel-verified co-homomorphisms (`decide`) -/

/-- `C_5 ≤ C_7` via the identity embedding `i ↦ i` (`[0, 1, 2, 3, 4]`). -/
def f_C5_C7 (i : Fin 5) : Fin 7 := ⟨i.val, Nat.lt_trans i.isLt (by decide)⟩

def cohom_C5_C7 : CoHom (cycleGraph 5) (cycleGraph 7) :=
  mkBoolCoHom (cycleAdjB_symm 5) (cycleAdjB_loop 5)
              (cycleAdjB_symm 7) (cycleAdjB_loop 7)
              f_C5_C7 (by decide)

/-- `C̄_7 ≤ C_5` via `[0, 2, 4, 2, 4, 1, 3]` (i.e., `C_7 → C_5` composed with `C_5 ≅ C̄_5`). -/
def f_Cbar7_C5 : Fin 7 → Fin 5
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩
  | ⟨2, _⟩ => ⟨4, by decide⟩
  | ⟨3, _⟩ => ⟨2, by decide⟩
  | ⟨4, _⟩ => ⟨4, by decide⟩
  | ⟨5, _⟩ => ⟨1, by decide⟩
  | ⟨6, _⟩ => ⟨3, by decide⟩

def cohom_Cbar7_C5 : CoHom (cycleCompl 7) (cycleGraph 5) :=
  mkBoolCoHom (cycleComplAdjB_symm 7) (cycleComplAdjB_loop 7)
              (cycleAdjB_symm 5) (cycleAdjB_loop 5)
              f_Cbar7_C5 (by decide)

/-- `C̄_7 ≤ C_5` phrased directly on `(cycleGraph 7).compl`. -/
def cohom_C7compl_C5 : CoHom (cycleGraph 7).compl (cycleGraph 5) :=
  CoHom.castLeft (cycleCompl_eq_compl 7) cohom_Cbar7_C5

/-- `C̄_7 ≤ C_7` by composing `C̄_7 ≤ C_5 ≤ C_7`. -/
def cohom_Cbar7_C7 : CoHom (cycleCompl 7) (cycleGraph 7) :=
  CoHom.comp cohom_C5_C7 cohom_Cbar7_C5

/-- `P_6 ≤ C_7` via `[0, 0, 2, 2, 4, 4]`. -/
def f_P6_C7 : Fin 6 → Fin 7
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨2, by decide⟩
  | ⟨3, _⟩ => ⟨2, by decide⟩
  | ⟨4, _⟩ => ⟨4, by decide⟩
  | ⟨5, _⟩ => ⟨4, by decide⟩

def cohom_P6_C7 : CoHom (pathGraph 6) (cycleGraph 7) :=
  mkBoolCoHom (pathAdjB_symm 6) (pathAdjB_loop 6)
              (cycleAdjB_symm 7) (cycleAdjB_loop 7)
              f_P6_C7 (by decide)

/-- `P_6 ≤ K̄_3` via `[0, 0, 1, 1, 2, 2]`. -/
def f_P6_Kbar3 : Fin 6 → Fin 3
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨1, by decide⟩
  | ⟨3, _⟩ => ⟨1, by decide⟩
  | ⟨4, _⟩ => ⟨2, by decide⟩
  | ⟨5, _⟩ => ⟨2, by decide⟩

def cohom_P6_Kbar3 : CoHom (pathGraph 6) (emptyGraph 3) :=
  mkBoolCoHom (pathAdjB_symm 6) (pathAdjB_loop 6)
              (emptyAdjB_symm 3) (emptyAdjB_loop 3)
              f_P6_Kbar3 (by decide)

/-- `K̄_3 ≤ P_6` via `[0, 2, 4]`. -/
def f_Kbar3_P6 : Fin 3 → Fin 6
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩
  | ⟨2, _⟩ => ⟨4, by decide⟩

def cohom_Kbar3_P6 : CoHom (emptyGraph 3) (pathGraph 6) :=
  mkBoolCoHom (emptyAdjB_symm 3) (emptyAdjB_loop 3)
              (pathAdjB_symm 6) (pathAdjB_loop 6)
              f_Kbar3_P6 (by decide)

/-- `P_3 ≤ K̄_2` via `[0, 0, 1]`. -/
def f_P3_Kbar2 : Fin 3 → Fin 2
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨1, by decide⟩

def cohom_P3_Kbar2 : CoHom (pathGraph 3) (emptyGraph 2) :=
  mkBoolCoHom (pathAdjB_symm 3) (pathAdjB_loop 3)
              (emptyAdjB_symm 2) (emptyAdjB_loop 2)
              f_P3_Kbar2 (by decide)

/-- `K̄_2 ≤ P_3` via `[0, 2]`. -/
def f_Kbar2_P3 : Fin 2 → Fin 3
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩

def cohom_Kbar2_P3 : CoHom (emptyGraph 2) (pathGraph 3) :=
  mkBoolCoHom (emptyAdjB_symm 2) (emptyAdjB_loop 2)
              (pathAdjB_symm 3) (pathAdjB_loop 3)
              f_Kbar2_P3 (by decide)

/-- `C_4 ≤ K̄_2` via `[0, 0, 1, 1]`. -/
def f_C4_Kbar2 : Fin 4 → Fin 2
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨0, by decide⟩
  | ⟨2, _⟩ => ⟨1, by decide⟩
  | ⟨3, _⟩ => ⟨1, by decide⟩

def cohom_C4_Kbar2 : CoHom (cycleGraph 4) (emptyGraph 2) :=
  mkBoolCoHom (cycleAdjB_symm 4) (cycleAdjB_loop 4)
              (emptyAdjB_symm 2) (emptyAdjB_loop 2)
              f_C4_Kbar2 (by decide)

/-- `K̄_2 ≤ C_4` via `[0, 2]`. -/
def f_Kbar2_C4 : Fin 2 → Fin 4
  | ⟨0, _⟩ => ⟨0, by decide⟩
  | ⟨1, _⟩ => ⟨2, by decide⟩

def cohom_Kbar2_C4 : CoHom (emptyGraph 2) (cycleGraph 4) :=
  mkBoolCoHom (emptyAdjB_symm 2) (emptyAdjB_loop 2)
              (cycleAdjB_symm 4) (cycleAdjB_loop 4)
              f_Kbar2_C4 (by decide)

/-! ## 7. Independence bounds, non-existence proofs, and exact pullbacks -/

/-- No triple of distinct vertices in `C_5` is pairwise non-adjacent. -/
def checkNoIndep3 (adjB : Fin n → Fin n → Bool) : Bool :=
  allFin n fun a =>
    allFin n fun b =>
      if a.val < b.val && !(adjB a b) then
        allFin n fun c =>
          if b.val < c.val then
            adjB a c || adjB b c
          else true
      else true

theorem noIndep3_C5_check : checkNoIndep3 (cycleAdjB 5) = true := by decide

/-- No quadruple of distinct vertices in `C_7` is pairwise non-adjacent. -/
def checkNoIndep4 (adjB : Fin n → Fin n → Bool) : Bool :=
  allFin n fun a =>
    allFin n fun b =>
      if a.val < b.val && !(adjB a b) then
        allFin n fun c =>
          if b.val < c.val && !(adjB a c) && !(adjB b c) then
            allFin n fun d =>
              if c.val < d.val then
                adjB a d || adjB b d || adjB c d
              else true
          else true
      else true

theorem noIndep4_C7_check : checkNoIndep4 (cycleAdjB 7) = true := by decide

/-- Helper: ordered triple exclusion from `checkNoIndep3`. -/
private theorem noIndep3_ordered {n : Nat} {adjB : Fin n → Fin n → Bool}
    (hchk : checkNoIndep3 adjB = true)
    {a b c : Fin n} (hab : a.val < b.val) (hbc : b.val < c.val)
    (h1 : adjB a b = false) (h2 : adjB a c = false) (h3 : adjB b c = false) :
    False := by
  have ha := (allFin_eq_true_iff.mp hchk) a
  have hb := (allFin_eq_true_iff.mp ha) b
  simp only [hab, h1, decide_true, Bool.not_false, Bool.and_self, ite_true] at hb
  have hc := (allFin_eq_true_iff.mp hb) c
  simp only [hbc, ite_true, h2, h3, Bool.or_self] at hc
  cases hc

/-- Helper: given 3 pairwise distinct non-adjacent vertices in a graph passing `checkNoIndep3`. -/
private theorem noIndep3_any {n : Nat} {adjB : Fin n → Fin n → Bool}
    (hsym : ∀ u v, adjB u v = true → adjB v u = true)
    (hchk : checkNoIndep3 adjB = true)
    {x y z : Fin n} (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z)
    (h1 : adjB x y = false) (h2 : adjB x z = false) (h3 : adjB y z = false) :
    False := by
  have symF : ∀ {u v}, adjB u v = false → adjB v u = false := by
    intro u v h
    cases hv : adjB v u with
    | false => rfl
    | true => rw [hsym v u hv] at h; cases h
  have lt_of_ne : ∀ {u v : Fin n}, u ≠ v → u.val < v.val ∨ v.val < u.val := by
    intro u v h
    cases Nat.lt_trichotomy u.val v.val with
    | inl hlt => exact Or.inl hlt
    | inr hr =>
      cases hr with
      | inl heq => exact absurd (Fin.ext heq) h
      | inr hgt => exact Or.inr hgt
  -- Case order: `x < y < z`, `x < z < y`, `y < x < z`, `y < z < x`, `z < x < y`, `z < y < x`
  rcases lt_of_ne hxy with hxyL | hyxL <;>
  rcases lt_of_ne hxz with hxzL | hzxL <;>
  rcases lt_of_ne hyz with hyzL | hzyL
  · exact noIndep3_ordered hchk hxyL hyzL h1 h2 h3
  · exact noIndep3_ordered hchk hxzL hzyL h2 h1 (symF h3)
  · exact absurd (Nat.lt_trans hyzL hzxL) (Nat.lt_asymm hxyL)
  · exact noIndep3_ordered hchk hzxL hxyL (symF h2) (symF h3) h1
  · exact noIndep3_ordered hchk hyxL hxzL (symF h1) h3 h2
  · exact absurd (Nat.lt_trans hzyL hyxL) (Nat.lt_asymm hxzL)
  · exact noIndep3_ordered hchk hyzL hzxL h3 (symF h1) (symF h2)
  · exact noIndep3_ordered hchk hzyL hyxL (symF h3) (symF h2) (symF h1)

/-- Every independent set in `C_5` has size at most `2` (`α(C_5) ≤ 2`). -/
theorem alpha_C5_le_2 : ∀ (I : List (Fin 5)), IsIndep (cycleGraph 5) I → I.length ≤ 2 := by
  intro I ⟨hnodup, hna⟩
  match I with
  | [] => simp
  | [_] => simp
  | [_, _] => simp
  | x :: y :: z :: rest =>
    exfalso
    have hxy : x ≠ y := fun e => (List.nodup_cons.mp hnodup).1 (by simp [e])
    have hxz : x ≠ z := fun e => (List.nodup_cons.mp hnodup).1 (by simp [e])
    have hnodup' := (List.nodup_cons.mp hnodup).2
    have hyz : y ≠ z := fun e => (List.nodup_cons.mp hnodup').1 (by simp [e])
    have toF : ∀ {u v : Fin 5}, ¬ (cycleGraph 5).adj u v → cycleAdjB 5 u v = false := by
      intro u v h
      cases hb : cycleAdjB 5 u v with
      | false => rfl
      | true => exact absurd hb h
    exact noIndep3_any (cycleAdjB_symm 5) noIndep3_C5_check hxy hxz hyz
      (toF (hna x (by simp) y (by simp)))
      (toF (hna x (by simp) z (by simp)))
      (toF (hna y (by simp) z (by simp)))

/-- Helper: ordered quadruple exclusion from `checkNoIndep4`. -/
private theorem noIndep4_ordered {n : Nat} {adjB : Fin n → Fin n → Bool}
    (hchk : checkNoIndep4 adjB = true)
    {a b c d : Fin n}
    (hab : a.val < b.val) (hbc : b.val < c.val) (hcd : c.val < d.val)
    (h1 : adjB a b = false) (h2 : adjB a c = false) (h3 : adjB a d = false)
    (h4 : adjB b c = false) (h5 : adjB b d = false) (h6 : adjB c d = false) :
    False := by
  have ha := (allFin_eq_true_iff.mp hchk) a
  have hb := (allFin_eq_true_iff.mp ha) b
  simp only [hab, h1, decide_true, Bool.not_false, Bool.and_self, ite_true] at hb
  have hc := (allFin_eq_true_iff.mp hb) c
  simp only [hbc, h2, h4, decide_true, Bool.not_false, Bool.and_self, ite_true] at hc
  have hd := (allFin_eq_true_iff.mp hc) d
  simp only [hcd, ite_true, h3, h5, h6, Bool.or_self] at hd
  cases hd

/-- Insert a `Fin n` into a sorted list preserving length and membership. -/
private def insertSorted {n : Nat} (x : Fin n) : List (Fin n) → List (Fin n)
  | [] => [x]
  | y :: ys => if x.val ≤ y.val then x :: y :: ys else y :: insertSorted x ys

private def insertionSort {n : Nat} : List (Fin n) → List (Fin n)
  | [] => []
  | u :: us => insertSorted u (insertionSort us)

private theorem mem_insertSorted {n : Nat} (x z : Fin n) :
    ∀ (l : List (Fin n)), z ∈ insertSorted x l ↔ z = x ∨ z ∈ l
  | [] => by simp [insertSorted]
  | y :: ys => by
    simp only [insertSorted]
    split
    · simp
    · simp [mem_insertSorted x z ys, or_left_comm]

private theorem length_insertSorted {n : Nat} (x : Fin n) :
    ∀ (l : List (Fin n)), (insertSorted x l).length = l.length + 1
  | [] => rfl
  | y :: ys => by
    simp only [insertSorted]
    split
    · rfl
    · simp [length_insertSorted x ys]

private theorem nodup_single {α : Type u} (x : α) : [x].Nodup :=
  List.nodup_cons.mpr ⟨by simp, List.nodup_nil⟩

private theorem sortList_sorted {n : Nat} (x y z w : Fin n)
    (h : List.Nodup [x, y, z, w]) :
    ∃ a b c d : Fin n,
      a.val < b.val ∧ b.val < c.val ∧ c.val < d.val ∧
      (∀ u ∈ [a, b, c, d], u ∈ [x, y, z, w]) := by
  have hsorted : ∀ (l : List (Fin n)), l.Pairwise (fun u v => u.val ≤ v.val) →
      ∀ u, (insertSorted u l).Pairwise (fun a b => a.val ≤ b.val) := by
    intro l hp u
    induction l with
    | nil => exact List.pairwise_singleton _ _
    | cons v vs ih =>
      simp only [insertSorted]
      split
      case isTrue hle =>
        refine List.pairwise_cons.mpr ⟨?_, hp⟩
        intro t ht
        rcases List.mem_cons.mp ht with rfl | htv
        · exact hle
        · exact Nat.le_trans hle ((List.pairwise_cons.mp hp).1 t htv)
      case isFalse hnot =>
        have hgt : v.val ≤ u.val := Nat.le_of_lt (Nat.not_le.mp hnot)
        refine List.pairwise_cons.mpr ⟨?_, ih (List.pairwise_cons.mp hp).2⟩
        intro t ht
        rcases (mem_insertSorted u t vs).mp ht with rfl | htv
        · exact hgt
        · exact (List.pairwise_cons.mp hp).1 t htv
  have hnd_ins : ∀ (l : List (Fin n)) (u : Fin n),
      l.Nodup → u ∉ l → (insertSorted u l).Nodup := by
    intro l u hnd hni
    induction l with
    | nil => exact nodup_single u
    | cons v vs ih =>
      simp only [insertSorted]
      have ⟨hvni, hvsnd⟩ := List.nodup_cons.mp hnd
      have huv : u ≠ v := fun e => hni (by simp [e])
      have huni : u ∉ vs := fun hm => hni (List.mem_cons_of_mem v hm)
      split
      · exact List.nodup_cons.mpr ⟨hni, hnd⟩
      · refine List.nodup_cons.mpr ⟨?_, ih hvsnd huni⟩
        intro hm
        rcases (mem_insertSorted u v vs).mp hm with rfl | hvm
        · exact huv rfl
        · exact hvni hvm
  have hmem_s : ∀ u, u ∈ insertionSort [x, y, z, w] ↔ u ∈ [x, y, z, w] := by
    intro u
    simp only [insertionSort, mem_insertSorted, List.mem_cons, List.not_mem_nil, or_false]
  have hlen_s : (insertionSort [x, y, z, w]).length = 4 := by
    simp [insertionSort, length_insertSorted]
  have hp_s : (insertionSort [x, y, z, w]).Pairwise (fun a b => a.val ≤ b.val) :=
    hsorted _ (hsorted _ (hsorted _ (List.pairwise_singleton _ _) z) y) x
  have hnd_s : (insertionSort [x, y, z, w]).Nodup := by
    have ⟨hx, h1⟩ := List.nodup_cons.mp h
    have ⟨hy, h2⟩ := List.nodup_cons.mp h1
    have ⟨hz, _⟩ := List.nodup_cons.mp h2
    have hni_z : z ∉ [w] := hz
    have hni_y : y ∉ insertSorted z [w] := by
      intro hm
      rcases (mem_insertSorted z y [w]).mp hm with rfl | hmw
      · exact hy (by simp)
      · exact hy (List.mem_cons_of_mem z hmw)
    have hni_x : x ∉ insertSorted y (insertSorted z [w]) := by
      intro hm
      rcases (mem_insertSorted y x _).mp hm with rfl | hm'
      · exact hx (by simp)
      · rcases (mem_insertSorted z x [w]).mp hm' with rfl | hmw
        · exact hx (by simp)
        · exact hx (by simp at hmw; simp [hmw])
    exact hnd_ins _ x (hnd_ins _ y (hnd_ins _ z (nodup_single w) hni_z) hni_y) hni_x
  match hs : insertionSort [x, y, z, w] with
  | [a, b, c, d] =>
    rw [hs] at hp_s hnd_s
    have h_ab_le : a.val ≤ b.val := (List.pairwise_cons.mp hp_s).1 b (by simp)
    have h_bc_le : b.val ≤ c.val :=
      (List.pairwise_cons.mp (List.pairwise_cons.mp hp_s).2).1 c (by simp)
    have h_cd_le : c.val ≤ d.val :=
      (List.pairwise_cons.mp (List.pairwise_cons.mp (List.pairwise_cons.mp hp_s).2).2).1 d (by simp)
    have h_ab_ne : a ≠ b := fun e => (List.nodup_cons.mp hnd_s).1 (by simp [e])
    have h_bc_ne : b ≠ c :=
      fun e => (List.nodup_cons.mp (List.nodup_cons.mp hnd_s).2).1 (by simp [e])
    have h_cd_ne : c ≠ d :=
      fun e => (List.nodup_cons.mp (List.nodup_cons.mp (List.nodup_cons.mp hnd_s).2).2).1 (by simp [e])
    refine ⟨a, b, c, d,
      Nat.lt_of_le_of_ne h_ab_le (fun e => h_ab_ne (Fin.ext e)),
      Nat.lt_of_le_of_ne h_bc_le (fun e => h_bc_ne (Fin.ext e)),
      Nat.lt_of_le_of_ne h_cd_le (fun e => h_cd_ne (Fin.ext e)), ?_⟩
    intro u hu
    rw [← hs] at hu
    exact (hmem_s u).mp hu
  | [] => simp [hs] at hlen_s
  | [_] => simp [hs] at hlen_s
  | [_, _] => simp [hs] at hlen_s
  | [_, _, _] => simp [hs] at hlen_s
  | _ :: _ :: _ :: _ :: _ :: _ => simp [hs] at hlen_s

/-- Every independent set in `C_7` has size at most `3` (`α(C_7) ≤ 3`). -/
theorem alpha_C7_le_3 : ∀ (I : List (Fin 7)), IsIndep (cycleGraph 7) I → I.length ≤ 3 := by
  intro I ⟨hnodup, hna⟩
  match I with
  | [] => simp
  | [_] => simp
  | [_, _] => simp
  | [_, _, _] => simp
  | x :: y :: z :: w :: rest =>
    exfalso
    have hnd4 : List.Nodup [x, y, z, w] := by
      have ⟨hx, h1⟩ := List.nodup_cons.mp hnodup
      have ⟨hy, h2⟩ := List.nodup_cons.mp h1
      have ⟨hz, _⟩ := List.nodup_cons.mp h2
      refine List.nodup_cons.mpr ⟨fun hm => hx (by simp at hm ⊢; rcases hm with rfl | rfl | rfl <;> simp), ?_⟩
      refine List.nodup_cons.mpr ⟨fun hm => hy (by simp at hm ⊢; rcases hm with rfl | rfl <;> simp), ?_⟩
      refine List.nodup_cons.mpr ⟨fun hm => hz (by simp at hm ⊢; simp [hm]), ?_⟩
      exact nodup_single w
    rcases sortList_sorted x y z w hnd4 with ⟨a, b, c, d, hab, hbc, hcd, hsub⟩
    have memI : ∀ u ∈ [a, b, c, d], u ∈ (x :: y :: z :: w :: rest) := by
      intro u hu
      have h4 := hsub u hu
      simp only [List.mem_cons, List.not_mem_nil, or_false] at h4 ⊢
      rcases h4 with rfl | rfl | rfl | rfl <;> simp
    have toF : ∀ {u v : Fin 7}, ¬ (cycleGraph 7).adj u v → cycleAdjB 7 u v = false := by
      intro u v h
      cases hb : cycleAdjB 7 u v with
      | false => rfl
      | true => exact absurd hb h
    exact noIndep4_ordered noIndep4_C7_check hab hbc hcd
      (toF (hna a (memI a (by simp)) b (memI b (by simp))))
      (toF (hna a (memI a (by simp)) c (memI c (by simp))))
      (toF (hna a (memI a (by simp)) d (memI d (by simp))))
      (toF (hna b (memI b (by simp)) c (memI c (by simp))))
      (toF (hna b (memI b (by simp)) d (memI d (by simp))))
      (toF (hna c (memI c (by simp)) d (memI d (by simp))))

/-- Explicit witness independent set of size `3` in `C_7`: `{0, 2, 4}`. -/
def indep3_C7 : List (Fin 7) := [⟨0, by decide⟩, ⟨2, by decide⟩, ⟨4, by decide⟩]

theorem indep3_C7_isIndep : IsIndep (cycleGraph 7) indep3_C7 := by
  refine ⟨by decide, ?_⟩
  intro u hu v hv
  simp only [indep3_C7, List.mem_cons, List.not_mem_nil, or_false] at hu hv
  simp only [cycleGraph, SimpleGraph.ofBool]
  rcases hu with rfl | rfl | rfl <;> rcases hv with rfl | rfl | rfl <;> decide

/-- Explicit witness independent set of size `2` in `C_5`: `{0, 2}`. -/
def indep2_C5 : List (Fin 5) := [⟨0, by decide⟩, ⟨2, by decide⟩]

theorem indep2_C5_isIndep : IsIndep (cycleGraph 5) indep2_C5 := by
  refine ⟨by decide, ?_⟩
  intro u hu v hv
  simp only [indep2_C5, List.mem_cons, List.not_mem_nil, or_false] at hu hv
  simp only [cycleGraph, SimpleGraph.ofBool]
  rcases hu with rfl | rfl <;> rcases hv with rfl | rfl <;> decide

/-- Explicit witness independent set of size `2` in `C̄_7`: `{0, 1}`. -/
def indep2_Cbar7 : List (Fin 7) := [⟨0, by decide⟩, ⟨1, by decide⟩]

theorem indep2_Cbar7_isIndep : IsIndep (cycleCompl 7) indep2_Cbar7 := by
  refine ⟨by decide, ?_⟩
  intro u hu v hv
  simp only [indep2_Cbar7, List.mem_cons, List.not_mem_nil, or_false] at hu hv
  simp only [cycleCompl, SimpleGraph.ofBool]
  rcases hu with rfl | rfl <;> rcases hv with rfl | rfl <;> decide

/-- **Direction sanity check:** NO co-homomorphism `C_7 ≤ C_5` exists,
because `indep3_C7 = [0, 2, 4]` would map to an independent set of size `3` in `C_5`,
contradicting `alpha_C5_le_2`. -/
theorem no_cohom_C7_C5 (f : CoHom (cycleGraph 7) (cycleGraph 5)) : False := by
  have hmap : IsIndep (cycleGraph 5) (indep3_C7.map f) := f.map_indep' indep3_C7_isIndep
  have hle : (indep3_C7.map f).length ≤ 2 := alpha_C5_le_2 _ hmap
  simp [indep3_C7] at hle

/-- **Odd-cycle impossibility:** NO co-homomorphism `C_5 ≤ K̄_2` exists, because the
non-edge 5-cycle `0 - 2 - 4 - 1 - 3 - 0` in `C_5` cannot be 2-colored. -/
theorem no_cohom_C5_Kbar2 (f : CoHom (cycleGraph 5) (emptyGraph 2)) : False := by
  have h02 : f ⟨0, by decide⟩ ≠ f ⟨2, by decide⟩ :=
    (f.map_nonadj (by decide) (by simp only [cycleGraph, SimpleGraph.ofBool]; decide)).1
  have h24 : f ⟨2, by decide⟩ ≠ f ⟨4, by decide⟩ :=
    (f.map_nonadj (by decide) (by simp only [cycleGraph, SimpleGraph.ofBool]; decide)).1
  have h41 : f ⟨4, by decide⟩ ≠ f ⟨1, by decide⟩ :=
    (f.map_nonadj (by decide) (by simp only [cycleGraph, SimpleGraph.ofBool]; decide)).1
  have h13 : f ⟨1, by decide⟩ ≠ f ⟨3, by decide⟩ :=
    (f.map_nonadj (by decide) (by simp only [cycleGraph, SimpleGraph.ofBool]; decide)).1
  have h30 : f ⟨3, by decide⟩ ≠ f ⟨0, by decide⟩ :=
    (f.map_nonadj (by decide) (by simp only [cycleGraph, SimpleGraph.ofBool]; decide)).1
  have fin2_ne : ∀ (a b : Fin 2), a ≠ b → (a.val = 0 ∧ b.val = 1) ∨ (a.val = 1 ∧ b.val = 0) := by
    intro a b h
    have ha := a.isLt; have hb := b.isLt
    match a, b with
    | ⟨0, _⟩, ⟨0, _⟩ => exact absurd rfl h
    | ⟨0, _⟩, ⟨1, _⟩ => exact Or.inl ⟨rfl, rfl⟩
    | ⟨1, _⟩, ⟨0, _⟩ => exact Or.inr ⟨rfl, rfl⟩
    | ⟨1, _⟩, ⟨1, _⟩ => exact absurd rfl h
  rcases fin2_ne _ _ h02 with ⟨e0, e2⟩ | ⟨e0, e2⟩ <;>
  rcases fin2_ne _ _ h24 with ⟨e2', e4⟩ | ⟨e2', e4⟩ <;>
  rcases fin2_ne _ _ h41 with ⟨e4', e1⟩ | ⟨e4', e1⟩ <;>
  rcases fin2_ne _ _ h13 with ⟨e1', e3⟩ | ⟨e1', e3⟩ <;>
  rcases fin2_ne _ _ h30 with ⟨e3', e0'⟩ | ⟨e3', e0'⟩ <;>
  omega

/-- Concrete rational certificate: `(1/3) · 1_7 ∈ STAB(C_7)°`. -/
theorem uniform_third_in_stabPolar_C7 :
    InStabPolar NNRat.budgetMonoid (cycleGraph 7) (fun _ => NNRat.inv 3 (by decide)) := by
  rw [NNRat.const_in_stabPolar_iff]
  intro I hI
  have := alpha_C7_le_3 I hI
  simpa [NNRat.inv] using this

/-- Pullback along `cohom_C5_C7`: `(1/3) · 1_5 ∈ STAB(C_5)°`. -/
theorem uniform_third_in_stabPolar_C5_via_cohom :
    InStabPolar NNRat.budgetMonoid (cycleGraph 5) (fun _ => NNRat.inv 3 (by decide)) :=
  inStabPolar_pullback_nnrat cohom_C5_C7 uniform_third_in_stabPolar_C7

/-- Pullback along `cohom_P6_C7`: `(1/3) · 1_6 ∈ STAB(P_6)°`. -/
theorem uniform_third_in_stabPolar_P6_via_cohom :
    InStabPolar NNRat.budgetMonoid (pathGraph 6) (fun _ => NNRat.inv 3 (by decide)) :=
  inStabPolar_pullback_nnrat cohom_P6_C7 uniform_third_in_stabPolar_C7

/-- Pullback along `cohom_Cbar7_C7`: `(1/3) · 1_7 ∈ STAB(C̄_7)°`. -/
theorem uniform_third_in_stabPolar_Cbar7_via_cohom :
    InStabPolar NNRat.budgetMonoid (cycleCompl 7) (fun _ => NNRat.inv 3 (by decide)) :=
  inStabPolar_pullback_nnrat cohom_Cbar7_C7 uniform_third_in_stabPolar_C7

/-- Concrete rational certificate: `(1/2) · 1_5 ∈ STAB(C_5)°`. -/
theorem uniform_half_in_stabPolar_C5 :
    InStabPolar NNRat.budgetMonoid (cycleGraph 5) (fun _ => NNRat.inv 2 (by decide)) := by
  rw [NNRat.const_in_stabPolar_iff]
  intro I hI
  have := alpha_C5_le_2 I hI
  simpa [NNRat.inv] using this

/-- Pullback along `cohom_Cbar7_C5`: `(1/2) · 1_7 ∈ STAB(C̄_7)°`. -/
theorem uniform_half_in_stabPolar_Cbar7_via_cohom :
    InStabPolar NNRat.budgetMonoid (cycleCompl 7) (fun _ => NNRat.inv 2 (by decide)) :=
  inStabPolar_pullback_nnrat cohom_Cbar7_C5 uniform_half_in_stabPolar_C5

/-- Witness independent set of size `5` in `C_5 ⊠ C_5`: `{(0,0),(1,2),(2,4),(3,1),(4,3)}`. -/
def indep5_C5_sq : List (Fin 5 × Fin 5) :=
  [(⟨0, by decide⟩, ⟨0, by decide⟩),
   (⟨1, by decide⟩, ⟨2, by decide⟩),
   (⟨2, by decide⟩, ⟨4, by decide⟩),
   (⟨3, by decide⟩, ⟨1, by decide⟩),
   (⟨4, by decide⟩, ⟨3, by decide⟩)]

private def isIndepC5SqPair (p q : Fin 5 × Fin 5) : Bool :=
  !(decide (p ≠ q) &&
    ((p.1 == q.1) || cycleAdjB 5 p.1 q.1) &&
    ((p.2 == q.2) || cycleAdjB 5 p.2 q.2))

private theorem indep5_C5_sq_check :
    indep5_C5_sq.all (fun p => indep5_C5_sq.all (fun q => isIndepC5SqPair p q)) = true := by
  decide

theorem indep5_C5_sq_isIndep : IsIndep (cycleGraph 5 ⊠ cycleGraph 5) indep5_C5_sq := by
  refine ⟨by decide, ?_⟩
  intro p hp q hq ⟨hne, h1, h2⟩
  have hpair : isIndepC5SqPair p q = true :=
    List.all_eq_true.mp (List.all_eq_true.mp indep5_C5_sq_check p hp) q hq
  simp only [isIndepC5SqPair, Bool.not_eq_true', Bool.and_eq_false_iff,
             Bool.or_eq_false_iff, decide_eq_false_iff_not] at hpair
  rcases hpair with (h | h) | h
  · exact h hne
  · cases h1 with
    | inl e => have : (p.1 == q.1) = true := beq_iff_eq.mpr e; rw [h.1] at this; cases this
    | inr a => rw [cycleGraph, SimpleGraph.ofBool] at a; dsimp only at a; rw [h.2] at a; cases a
  · cases h2 with
    | inl e => have : (p.2 == q.2) = true := beq_iff_eq.mpr e; rw [h.1] at this; cases this
    | inr a => rw [cycleGraph, SimpleGraph.ofBool] at a; dsimp only at a; rw [h.2] at a; cases a

/-- `STAB°` satisfies Vrana Axioms 1 and 3 (`valid` and `pullback`), yet FAILS
Axiom 2 (`kronecker`) on `C_5 ⊠ C_5`: `(1/2)·1_5 ⊗ (1/2)·1_5 = (1/4)·1_25` gives
weight `5/4 > 1` on `indep5_C5_sq`. -/
theorem stabPolar_fails_kronecker_C5 :
    ¬ InStabPolar NNRat.budgetMonoid (cycleGraph 5 ⊠ cycleGraph 5)
        (fun _ => NNRat.mul (NNRat.inv 2 (by decide)) (NNRat.inv 2 (by decide))) := by
  intro h
  have hb := (NNRat.const_in_stabPolar_iff _ _).mp h indep5_C5_sq indep5_C5_sq_isIndep
  simp [indep5_C5_sq, NNRat.mul, NNRat.inv] at hb

/-! ## 8. Consequences inside any `VranaCorner` -/

/-- Exact uniform-radius chain in any `VranaCorner`:
`c · 1 ∈ C(C_7) → c · 1 ∈ C(C_5) → c · 1 ∈ C(C̄_7)` (so `φ_C(C̄_7) ≤ φ_C(C_5) ≤ φ_C(C_7)`). -/
theorem VranaCorner.chain_Cbar7_C5_C7 (C : VranaCorner) {c : NNRat}
    (hc : C.mem (cycleGraph 7) (fun _ => c)) :
    C.mem (cycleGraph 5) (fun _ => c) ∧ C.mem (cycleCompl 7) (fun _ => c) := by
  have hc5 : C.mem (cycleGraph 5) (fun _ => c) := C.uniform_le_of_cohom cohom_C5_C7 hc
  have hcb7 : C.mem (cycleCompl 7) (fun _ => c) := C.uniform_le_of_cohom cohom_Cbar7_C5 hc5
  exact ⟨hc5, hcb7⟩

/-- In any `VranaCorner`, `P_6` and `K̄_3` have identical admissible uniform radii
(and both receive every uniform radius admitted by `C_7`). -/
theorem VranaCorner.P6_iff_Kbar3 (C : VranaCorner) {c : NNRat} :
    C.mem (pathGraph 6) (fun _ => c) ↔ C.mem (emptyGraph 3) (fun _ => c) :=
  ⟨C.uniform_le_of_cohom cohom_Kbar3_P6, C.uniform_le_of_cohom cohom_P6_Kbar3⟩

theorem VranaCorner.P3_iff_Kbar2 (C : VranaCorner) {c : NNRat} :
    C.mem (pathGraph 3) (fun _ => c) ↔ C.mem (emptyGraph 2) (fun _ => c) :=
  ⟨C.uniform_le_of_cohom cohom_Kbar2_P3, C.uniform_le_of_cohom cohom_P3_Kbar2⟩

theorem VranaCorner.C4_iff_Kbar2 (C : VranaCorner) {c : NNRat} :
    C.mem (cycleGraph 4) (fun _ => c) ↔ C.mem (emptyGraph 2) (fun _ => c) :=
  ⟨C.uniform_le_of_cohom cohom_Kbar2_C4, C.uniform_le_of_cohom cohom_C4_Kbar2⟩

/-- In any `VranaCorner`, `C_7` uniform radius satisfies `c ≤ 1/3` (`3 * c.num ≤ c.den`). -/
theorem VranaCorner.C7_radius_le_third (C : VranaCorner) {c : NNRat}
    (hc : C.mem (cycleGraph 7) (fun _ => c)) : 3 * c.num ≤ c.den := by
  have := (NNRat.const_in_stabPolar_iff _ _).mp (C.valid _ _ hc) indep3_C7 indep3_C7_isIndep
  simpa [indep3_C7] using this

/-- In any `VranaCorner`, `C_5` uniform radius satisfies `c ≤ 1/2` (`2 * c.num ≤ c.den`). -/
theorem VranaCorner.C5_radius_le_half (C : VranaCorner) {c : NNRat}
    (hc : C.mem (cycleGraph 5) (fun _ => c)) : 2 * c.num ≤ c.den := by
  have := (NNRat.const_in_stabPolar_iff _ _).mp (C.valid _ _ hc) indep2_C5 indep2_C5_isIndep
  simpa [indep2_C5] using this

/-- In any `VranaCorner`, `C̄_7` uniform radius satisfies `c ≤ 1/2` (`2 * c.num ≤ c.den`). -/
theorem VranaCorner.Cbar7_radius_le_half (C : VranaCorner) {c : NNRat}
    (hc : C.mem (cycleCompl 7) (fun _ => c)) : 2 * c.num ≤ c.den := by
  have := (NNRat.const_in_stabPolar_iff _ _).mp (C.valid _ _ hc) indep2_Cbar7 indep2_Cbar7_isIndep
  simpa [indep2_Cbar7] using this

end VranaCohom

/-! ## Axiom audit -/
#print axioms VranaCohom.CoHom.toComplHom_ofComplHom
#print axioms VranaCohom.CoHom.ofComplHom_toComplHom
#print axioms VranaCohom.CoHom.closedAdj_reflect
#print axioms VranaCohom.CoHom.ofClosedAdjReflect
#print axioms VranaCohom.CoHom.strongProdMap
#print axioms VranaCohom.CoHom.map_indep
#print axioms VranaCohom.CoHom.map_indep'
#print axioms VranaCohom.InStabPolar.pullback
#print axioms VranaCohom.inStabPolar_pullback_nnrat
#print axioms VranaCohom.VranaCorner.uniform_le_of_cohom
#print axioms VranaCohom.VranaCorner.chain_Cbar7_C5_C7
#print axioms VranaCohom.VranaCorner.P6_iff_Kbar3
#print axioms VranaCohom.VranaCorner.P3_iff_Kbar2
#print axioms VranaCohom.VranaCorner.C4_iff_Kbar2
#print axioms VranaCohom.cycleCompl_eq_compl
#print axioms VranaCohom.cohom_C5_C7
#print axioms VranaCohom.cohom_Cbar7_C5
#print axioms VranaCohom.cohom_C7compl_C5
#print axioms VranaCohom.cohom_Cbar7_C7
#print axioms VranaCohom.cohom_P6_C7
#print axioms VranaCohom.cohom_P6_Kbar3
#print axioms VranaCohom.cohom_Kbar3_P6
#print axioms VranaCohom.cohom_P3_Kbar2
#print axioms VranaCohom.cohom_Kbar2_P3
#print axioms VranaCohom.cohom_C4_Kbar2
#print axioms VranaCohom.cohom_Kbar2_C4
#print axioms VranaCohom.alpha_C5_le_2
#print axioms VranaCohom.alpha_C7_le_3
#print axioms VranaCohom.no_cohom_C7_C5
#print axioms VranaCohom.no_cohom_C5_Kbar2
#print axioms VranaCohom.uniform_third_in_stabPolar_C7
#print axioms VranaCohom.uniform_third_in_stabPolar_C5_via_cohom
#print axioms VranaCohom.uniform_third_in_stabPolar_P6_via_cohom
#print axioms VranaCohom.uniform_third_in_stabPolar_Cbar7_via_cohom
#print axioms VranaCohom.uniform_half_in_stabPolar_C5
#print axioms VranaCohom.uniform_half_in_stabPolar_Cbar7_via_cohom
#print axioms VranaCohom.stabPolar_fails_kronecker_C5
#print axioms VranaCohom.VranaCorner.C7_radius_le_third
#print axioms VranaCohom.VranaCorner.C5_radius_le_half
#print axioms VranaCohom.VranaCorner.Cbar7_radius_le_half

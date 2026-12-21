import ShannonC7.Defs

/-!
# Basic Structural Lemmas for the Textbook Strong Power `strongPowPi`

This module is self-contained (it imports only `ShannonC7.Defs` and Mathlib via
that module) and proves small, reusable facts about
`ShannonC7.strongPowPi G d` on `Fin d → V`:

* `strongPowPiZeroIndepNum` : `(strongPowPi G 0).indepNum = 1` (for every `V`,
  including `V` empty: `Fin 0 → V` is always a singleton).
* `strongPowPiOneIso` : `strongPowPi G 1 ≃g G`.
* `strongPowPiSuccIso` : `strongPowPi G (d + 1) ≃g G ⊠ strongPowPi G d`
  (the recursive prefix step, built with `Fin.cons` / `Fin.tail`).
* `strongPowPiCongr` : graph-isomorphism congruence
  `G ≃g H → strongPowPi G d ≃g strongPowPi H d`.
* `strongPowPiBotIndepNum` : `(strongPowPi (⊥ : SimpleGraph V) d).indepNum = |V|^d`.

The product commutativity/associativity/unit isomorphisms and the additive
splitting of nested strong powers already live in `ShannonC7/Fekete.lean`
(`strongProdComm`, `strongProdAssoc`, `strongProdPUnitRight`,
`strongPowAddEquiv`), and the `C₇`-specific `d = 2` isomorphism lives in
`ShannonC7/MinrankLower.lean` (`strongPowPi2IsoProd`). Those are not claimed as
new here; this file supplies the `d = 0`, `d = 1`, general successor and
congruence infrastructure that `ShannonC7/Defs.lean` leaves implicit.
-/

namespace ShannonC7

universe u v

/-! ## Edgeless graph independence number -/

/-- The independence number of the edgeless graph on a finite type is the number
of vertices. -/
theorem indepNum_bot_eq_card {α : Type*} [Fintype α] :
    (⊥ : SimpleGraph α).indepNum = Fintype.card α := by
  apply le_antisymm
  · exact indepNum_le_card (⊥ : SimpleGraph α)
  · have huniv : (⊥ : SimpleGraph α).IsIndepSet ((Finset.univ : Finset α) : Set α) := by
      intro x _ y _ _ hadj
      simp at hadj
    have h := huniv.card_le_indepNum
    simpa using h

/-! ## Degree-zero strong power -/

/-- The edgeless graph on `Fin 0 → V` has independence number one. No
nonemptiness or finiteness assumption on `V` is needed: `Fin 0 → V` is always a
singleton, even when `V` is empty. -/
theorem strongPowPiZeroIndepNum {V : Type u} (G : SimpleGraph V) :
    (strongPowPi G 0).indepNum = 1 := by
  have hsub : Subsingleton (Fin 0 → V) :=
    ⟨fun f g => funext fun i => i.elim0⟩
  have hbot : strongPowPi G 0 = ⊥ := by
    ext x y
    simp only [strongPowPi_adj, SimpleGraph.bot_adj, iff_false]
    intro h
    exact h.1 (hsub.elim x y)
  have e : (Fin 0 → V) ≃ PUnit.{u + 1} :=
    { toFun := fun _ => PUnit.unit
      invFun := fun _ => Fin.elim0
      left_inv := fun f => funext fun i => i.elim0
      right_inv := fun _ => rfl }
  rw [hbot, indepNum_bot_eq_card]
  calc Fintype.card (Fin 0 → V) = Fintype.card PUnit.{u + 1} :=
        Fintype.card_congr e
    _ = 1 := Fintype.card_punit

/-! ## Degree-one strong power -/

/-- The one-fold textbook strong power of `G` is graph-isomorphic to `G`. -/
def strongPowPiOneIso {V : Type u} (G : SimpleGraph V) :
    strongPowPi G 1 ≃g G where
  toEquiv :=
    { toFun := fun f => f 0
      invFun := fun x => fun _ => x
      left_inv := fun f => by
        funext i
        fin_cases i
        rfl
      right_inv := fun _ => rfl }
  map_rel_iff' := by
    intro f g
    simp only [Equiv.coe_fn_mk, strongPowPi_adj, ne_eq, Fin.forall_fin_one]
    constructor
    · intro h
      exact ⟨fun heq => G.ne_of_adj h (congrFun heq 0), Or.inr h⟩
    · rintro ⟨hne, h0 | h0⟩
      · exact absurd (funext fun i => by fin_cases i; exact h0) hne
      · exact h0

/-- Independence-number form of `strongPowPiOneIso`. -/
theorem strongPowPiOneIndepNum {V : Type u} (G : SimpleGraph V) :
    (strongPowPi G 1).indepNum = G.indepNum :=
  iso_indepNum_eq (strongPowPiOneIso G)

/-! ## Successor (recursive) isomorphism -/

/-- The recursive prefix step: a `(d + 1)`-tuple is the head vertex together
with its `d`-tail, and adjacency in `strongPowPi` splits accordingly. -/
def strongPowPiSuccIso {V : Type u} (G : SimpleGraph V) (d : ℕ) :
    strongPowPi G (d + 1) ≃g G ⊠ strongPowPi G d where
  toEquiv :=
    { toFun := fun f => (f 0, Fin.tail f)
      invFun := fun p => Fin.cons p.1 p.2
      left_inv := fun f => by
        show Fin.cons (f 0) (Fin.tail f) = f
        exact Fin.cons_self_tail f
      right_inv := fun p => by
        rcases p with ⟨x, u⟩
        simp }
  map_rel_iff' := by
    intro f g
    have hpair : ((f 0, Fin.tail f) = (g 0, Fin.tail g)) ↔ f = g := by
      constructor
      · intro hpairEq
        have h0 : f 0 = g 0 := congrArg Prod.fst hpairEq
        have ht : Fin.tail f = Fin.tail g := congrArg Prod.snd hpairEq
        rw [← Fin.cons_self_tail f, ← Fin.cons_self_tail g]
        exact Fin.cons_inj.mpr ⟨h0, ht⟩
      · intro h
        rw [h]
    have htail : ((Fin.tail f = Fin.tail g) ∨
        (strongPowPi G d).Adj (Fin.tail f) (Fin.tail g)) ↔
        ∀ i : Fin d, f i.succ = g i.succ ∨ G.Adj (f i.succ) (g i.succ) := by
      rw [eq_or_strongPowPi_adj]
      simp only [Fin.tail]
    have hall : (∀ i : Fin (d + 1), f i = g i ∨ G.Adj (f i) (g i)) ↔
        (f 0 = g 0 ∨ G.Adj (f 0) (g 0)) ∧
          ∀ i : Fin d, f i.succ = g i.succ ∨ G.Adj (f i.succ) (g i.succ) := by
      rw [Fin.forall_fin_succ]
    simp only [Equiv.coe_fn_mk]
    rw [strongProd_adj]
    rw [htail]
    rw [strongPowPi_adj]
    rw [hall]
    simp only [ne_eq]
    rw [not_congr hpair]

/-- Swapped successor step: peel off the head on the right instead of the left. -/
def strongPowPiSuccIsoRight {V : Type u} (G : SimpleGraph V) (d : ℕ) :
    strongPowPi G (d + 1) ≃g strongPowPi G d ⊠ G :=
  (strongPowPiSuccIso G d).trans
    { toEquiv := Equiv.prodComm V (Fin d → V)
      map_rel_iff' := by
        rintro ⟨v, u⟩ ⟨w, z⟩
        simp only [Equiv.prodComm_apply, Prod.swap_prod_mk, strongProd_adj, ne_eq,
          Prod.mk.injEq]
        tauto }

/-- Independence-number recursion from the successor step isomorphism. -/
theorem strongPowPiSuccIndepNum {V : Type u} (G : SimpleGraph V) (d : ℕ) :
    (strongPowPi G (d + 1)).indepNum = (G ⊠ strongPowPi G d).indepNum :=
  iso_indepNum_eq (strongPowPiSuccIso G d)

/-- Independence-number recursion with the tail on the left. -/
theorem strongPowPiSuccIndepNumRight {V : Type u} (G : SimpleGraph V) (d : ℕ) :
    (strongPowPi G (d + 1)).indepNum = (strongPowPi G d ⊠ G).indepNum :=
  iso_indepNum_eq (strongPowPiSuccIsoRight G d)

/-! ## Isomorphism congruence -/

/-- Post-composition with a graph isomorphism is a graph isomorphism between
textbook strong powers; adjacency transports coordinatewise. -/
def strongPowPiCongr {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}
    (e : G ≃g H) (d : ℕ) : strongPowPi G d ≃g strongPowPi H d where
  toEquiv :=
    { toFun := fun f i => e (f i)
      invFun := fun g i => e.symm (g i)
      left_inv := fun f => by
        funext i
        exact e.symm_apply_apply (f i)
      right_inv := fun g => by
        funext i
        exact e.apply_symm_apply (g i) }
  map_rel_iff' := by
    intro f g
    simp only [Equiv.coe_fn_mk, strongPowPi_adj, ne_eq]
    constructor
    · rintro ⟨hne, h⟩
      refine ⟨fun heq => hne (funext fun i => congrArg e (congrFun heq i)), fun i => ?_⟩
      rcases h i with hfi | hadj
      · have := congrArg e.symm hfi
        exact Or.inl (by simpa using this)
      · exact Or.inr (e.map_adj_iff.mp hadj)
    · rintro ⟨hne, h⟩
      refine ⟨fun heq => hne (funext fun i => ?_), fun i => ?_⟩
      · have hfi : e (f i) = e (g i) := congrFun heq i
        have := congrArg e.symm hfi
        simpa using this
      rcases h i with hfi | hadj
      · exact Or.inl (congrArg e hfi)
      · exact Or.inr (e.map_adj_iff.mpr hadj)

/-- The underlying function of `strongPowPiCongr` is coordinatewise application. -/
@[simp]
theorem strongPowPiCongr_apply {V : Type u} {W : Type v} {G : SimpleGraph V}
    {H : SimpleGraph W} (e : G ≃g H) (d : ℕ) (f : Fin d → V) :
    strongPowPiCongr e d f = fun i => e (f i) :=
  rfl

/-! ## Edgeless base graph stretch -/

/-- If the base graph is edgeless, the `d`-fold strong power is edgeless and its
independence number is the total number of tuples `|V|^d`. -/
theorem strongPowPiBotIndepNum {V : Type u} [Fintype V] (d : ℕ) :
    (strongPowPi (⊥ : SimpleGraph V) d).indepNum = (Fintype.card V) ^ d := by
  have hcard : Fintype.card (Fin d → V) = (Fintype.card V) ^ d := by
    rw [Fintype.card_fun, Fintype.card_fin]
  apply le_antisymm
  · calc (strongPowPi (⊥ : SimpleGraph V) d).indepNum
        ≤ Fintype.card (Fin d → V) := indepNum_le_card _
      _ = (Fintype.card V) ^ d := hcard
  · have huniv : (strongPowPi (⊥ : SimpleGraph V) d).IsIndepSet
        ((Finset.univ : Finset (Fin d → V)) : Set (Fin d → V)) := by
      intro x _ y _ hxy hadj
      simp only [strongPowPi_adj, SimpleGraph.bot_adj, or_false] at hadj
      exact hxy (funext hadj.2)
    have hle : Fintype.card (Fin d → V) ≤
        (strongPowPi (⊥ : SimpleGraph V) d).indepNum := by
      simpa using huniv.card_le_indepNum
    rw [← hcard]
    exact hle

end ShannonC7

/-! ## Axiom audit -/

#print axioms ShannonC7.indepNum_bot_eq_card
#print axioms ShannonC7.strongPowPiZeroIndepNum
#print axioms ShannonC7.strongPowPiOneIso
#print axioms ShannonC7.strongPowPiOneIndepNum
#print axioms ShannonC7.strongPowPiSuccIso
#print axioms ShannonC7.strongPowPiSuccIsoRight
#print axioms ShannonC7.strongPowPiSuccIndepNum
#print axioms ShannonC7.strongPowPiSuccIndepNumRight
#print axioms ShannonC7.strongPowPiCongr
#print axioms ShannonC7.strongPowPiCongr_apply
#print axioms ShannonC7.strongPowPiBotIndepNum

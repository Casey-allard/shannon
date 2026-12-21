import ShannonC7.Defs

/-!
# StrongProductAlgebra: new strong-product algebraic infrastructure

This module imports only `ShannonC7.Defs` and adds missing, reusable strong-product
isomorphism/adjacency infrastructure.

## Prior art already in `ShannonC7/` (NOT re-proved or claimed as new here)

* `ShannonC7.strongProdComm` (`ShannonC7/Fekete.lean`) : `G ⊠ H ≃g H ⊠ G`.
* `ShannonC7.strongProdAssoc` (`ShannonC7/Fekete.lean`) :
  `(G ⊠ H) ⊠ K ≃g G ⊠ (H ⊠ K)`.
* `ShannonC7.strongProdPUnitRight` (`ShannonC7/Fekete.lean`) :
  `G ≃g G ⊠ (⊥ : SimpleGraph PUnit.{v+1})`.
* `ShannonC7.strongProdCongr` (`ShannonC7/Defs.lean`) : functoriality of `⊠` in
  both graph arguments.
* `ShannonC7.strongPowCongr` (`ShannonC7/Defs.lean`) : iso congruence for the
  nested `strongPow`.
* `ShannonC7.strongPowEquivPi` (`ShannonC7/Defs.lean`) : nested power ≃
  textbook `strongPowPi`.
* A *private* duplicate `Stage21Records.strongPowPiCongr21`
  (`ShannonC7/Stage21Records.lean`) exists for `strongPowPi`; the public
  `strongPowPiCongr` below is new public API with the same content.

## New contributions of this file

* `strongProdBotRightIso` / `strongProdBotLeftIso` : right and left unit
  isomorphisms `G ⊠ ⊥ ≃g G` and `⊥ ⊠ G ≃g G` for an arbitrary nonempty
  subsingleton vertex type (hence for every one-vertex type, without fixing
  `PUnit` or a universe).
* `strongProdPUnitLeft` : the missing left unit
  `(⊥ : SimpleGraph PUnit) ⊠ G ≃g G` (the right unit already exists in
  `Fekete.lean`).
* `strongProdPUnitBotRight` : the inverse-oriented right unit
  `G ⊠ (⊥ : SimpleGraph PUnit) ≃g G`.
* `strongProd_bot_adj`, `strongProd_bot_adj_left` : `@[simp]` adjacency normal
  forms for products with an edgeless one-vertex graph.
* `strongPowPiCongr` : public graph-isomorphism congruence for the textbook
  strong power `strongPowPi`, together with its pointwise `@[simp]` lemmas.
* Independence-number corollaries for all of the above.

All proofs are pure kernel proofs; no `sorry`, `admit`, `native_decide`, or
custom axioms are used.
-/

namespace ShannonC7

universe u v

/-! ## Units for the strong product with an edgeless one-vertex graph -/

/-- Right unit isomorphism `G ⊠ (⊥ : SimpleGraph W) ≃g G` for any nonempty
subsingleton vertex type `W`. This generalizes the `PUnit` right unitor. -/
noncomputable def strongProdBotRightIso {V : Type u} {W : Type v}
    [Subsingleton W] [Nonempty W] (G : SimpleGraph V) :
    G ⊠ (⊥ : SimpleGraph W) ≃g G :=
  letI : Unique W :=
    { default := Classical.arbitrary W
      uniq := fun _ => Subsingleton.elim _ _ }
  { toEquiv := Equiv.prodUnique V W
    map_rel_iff' := by
      intro x y
      change G.Adj (Equiv.prodUnique V W x) (Equiv.prodUnique V W y) ↔
        (G ⊠ (⊥ : SimpleGraph W)).Adj x y
      rw [Equiv.prodUnique_apply, Equiv.prodUnique_apply, strongProd_adj]
      constructor
      · intro h
        exact ⟨fun hxy => h.ne (congrArg Prod.fst hxy), Or.inr h, Or.inl (Subsingleton.elim x.2 y.2)⟩
      · rintro ⟨hne, h | h, _⟩
        · exact absurd (Prod.ext h (Subsingleton.elim x.2 y.2)) hne
        · exact h }

/-- Left unit isomorphism `(⊥ : SimpleGraph V) ⊠ G ≃g G` for any nonempty
subsingleton vertex type `V`. -/
noncomputable def strongProdBotLeftIso {V : Type u} {W : Type v}
    [Subsingleton V] [Nonempty V] (G : SimpleGraph W) :
    (⊥ : SimpleGraph V) ⊠ G ≃g G :=
  letI : Unique V :=
    { default := Classical.arbitrary V
      uniq := fun _ => Subsingleton.elim _ _ }
  { toEquiv := Equiv.uniqueProd W V
    map_rel_iff' := by
      intro x y
      change G.Adj (Equiv.uniqueProd W V x) (Equiv.uniqueProd W V y) ↔
        ((⊥ : SimpleGraph V) ⊠ G).Adj x y
      rw [Equiv.uniqueProd_apply, Equiv.uniqueProd_apply, strongProd_adj]
      constructor
      · intro h
        exact ⟨fun hxy => h.ne (congrArg Prod.snd hxy), Or.inl (Subsingleton.elim x.1 y.1), Or.inr h⟩
      · rintro ⟨hne, _, h | h⟩
        · exact absurd (Prod.ext (Subsingleton.elim x.1 y.1) h) hne
        · exact h }

/-- The missing left unit isomorphism with the one-vertex edgeless graph:
`(⊥ : SimpleGraph PUnit) ⊠ G ≃g G`. (The right unit `G ≃g G ⊠ ⊥` is
`ShannonC7.strongProdPUnitRight` in `Fekete.lean`.) -/
noncomputable def strongProdPUnitLeft {V : Type u} (G : SimpleGraph V) :
    (⊥ : SimpleGraph PUnit.{v + 1}) ⊠ G ≃g G :=
  strongProdBotLeftIso (V := PUnit.{v + 1}) G

/-- Right unit isomorphism in the orientation `G ⊠ (⊥ : SimpleGraph PUnit) ≃g G`
(inverse to `ShannonC7.strongProdPUnitRight`). -/
noncomputable def strongProdPUnitBotRight {V : Type u} (G : SimpleGraph V) :
    G ⊠ (⊥ : SimpleGraph PUnit.{v + 1}) ≃g G :=
  strongProdBotRightIso (W := PUnit.{v + 1}) G

/-! ## Adjacency normal forms for products with an edgeless one-vertex graph -/

@[simp]
theorem strongProd_bot_adj {V : Type u} {W : Type v} [Subsingleton W]
    (G : SimpleGraph V) (x y : V × W) :
    (G ⊠ (⊥ : SimpleGraph W)).Adj x y ↔ G.Adj x.1 y.1 := by
  rw [strongProd_adj]
  constructor
  · rintro ⟨hne, h | h, _⟩
    · exact absurd (Prod.ext h (Subsingleton.elim x.2 y.2)) hne
    · exact h
  · intro h
    exact ⟨fun hxy => h.ne (congrArg Prod.fst hxy), Or.inr h, Or.inl (Subsingleton.elim x.2 y.2)⟩

@[simp]
theorem strongProd_bot_adj_left {V : Type u} {W : Type v} [Subsingleton V]
    (G : SimpleGraph W) (x y : V × W) :
    ((⊥ : SimpleGraph V) ⊠ G).Adj x y ↔ G.Adj x.2 y.2 := by
  rw [strongProd_adj]
  constructor
  · rintro ⟨hne, _, h | h⟩
    · exact absurd (Prod.ext (Subsingleton.elim x.1 y.1) h) hne
    · exact h
  · intro h
    exact ⟨fun hxy => h.ne (congrArg Prod.snd hxy), Or.inl (Subsingleton.elim x.1 y.1), Or.inr h⟩

/-! ## Public isomorphism congruence for `strongPowPi` -/

/-- Graph-isomorphism congruence for the textbook `d`-fold strong power
`strongPowPi`: `G ≃g H` induces `strongPowPi G d ≃g strongPowPi H d` by
post-composition in every coordinate. -/
def strongPowPiCongr {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) (d : ℕ) :
    strongPowPi G d ≃g strongPowPi H d where
  toEquiv := Equiv.piCongrRight (fun _ => e.toEquiv)
  map_rel_iff' := by
    intro f g
    constructor
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by funext i; exact congrArg e (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (e.injective heq)
      · exact Or.inr ((e.map_rel_iff).mp hadj)
    · intro ⟨hne, hall⟩
      refine ⟨fun h => hne (by funext i; exact e.injective (congrFun h i)), fun i => ?_⟩
      rcases hall i with heq | hadj
      · exact Or.inl (congrArg e heq)
      · exact Or.inr ((e.map_rel_iff).mpr hadj)

@[simp]
theorem strongPowPiCongr_apply {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) (d : ℕ) (x : Fin d → V) :
    strongPowPiCongr e d x = fun i => e (x i) :=
  rfl

@[simp]
theorem strongPowPiCongr_symm_apply {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) (d : ℕ) (y : Fin d → W) :
    (strongPowPiCongr e d).symm y = fun i => e.symm (y i) :=
  rfl

/-! ## Independence-number corollaries -/

/-- Independence number is invariant under the textbook strong-power congruence. -/
theorem indepNum_strongPowPi_congr {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (e : G ≃g H) (d : ℕ) :
    (strongPowPi G d).indepNum = (strongPowPi H d).indepNum :=
  iso_indepNum_eq (strongPowPiCongr e d)

/-- Right unit invariance of the independence number, for any nonempty
subsingleton vertex type. -/
theorem indepNum_strongProdBot_right {V : Type u} {W : Type v}
    [Subsingleton W] [Nonempty W] (G : SimpleGraph V) :
    (G ⊠ (⊥ : SimpleGraph W)).indepNum = G.indepNum :=
  iso_indepNum_eq (strongProdBotRightIso G)

/-- Left unit invariance of the independence number, for any nonempty
subsingleton vertex type. -/
theorem indepNum_strongProdBot_left {V : Type u} {W : Type v}
    [Subsingleton V] [Nonempty V] (G : SimpleGraph W) :
    ((⊥ : SimpleGraph V) ⊠ G).indepNum = G.indepNum :=
  iso_indepNum_eq (strongProdBotLeftIso G)

/-- PUnit left unit invariance of the independence number. -/
theorem indepNum_strongProdPUnit_left {V : Type u} (G : SimpleGraph V) :
    ((⊥ : SimpleGraph PUnit.{v + 1}) ⊠ G).indepNum = G.indepNum :=
  indepNum_strongProdBot_left G

/-- PUnit right unit invariance of the independence number. -/
theorem indepNum_strongProdPUnit_botRight {V : Type u} (G : SimpleGraph V) :
    (G ⊠ (⊥ : SimpleGraph PUnit.{v + 1})).indepNum = G.indepNum :=
  indepNum_strongProdBot_right G

/-! ## Axiom audit -/

#print axioms strongProdBotRightIso
#print axioms strongProdBotLeftIso
#print axioms strongProdPUnitLeft
#print axioms strongProdPUnitBotRight
#print axioms strongProd_bot_adj
#print axioms strongProd_bot_adj_left
#print axioms strongPowPiCongr
#print axioms strongPowPiCongr_apply
#print axioms strongPowPiCongr_symm_apply
#print axioms indepNum_strongPowPi_congr
#print axioms indepNum_strongProdBot_right
#print axioms indepNum_strongProdBot_left
#print axioms indepNum_strongProdPUnit_left
#print axioms indepNum_strongProdPUnit_botRight

end ShannonC7

import ShannonC7.Defs

/-!
# `DefsSmoke` — small new wrappers for the `ShannonC7.Defs` API

Worker `p5-w01` (Pod 5: Lean 4 formalizer & lemma library).

This file imports only `ShannonC7.Defs` and proves seven elementary but new
lemmas about its exported strong-product API:

* `strongProd_adj_iff_of_fst_adj`, `strongProd_adj_iff_of_snd_adj`: one-sided
  adjacency characterizations of `G ⊠ H`;
* `strongProd_adj_of_fst_adj`, `strongProd_adj_of_snd_adj`: the corresponding
  introduction rules;
* `strongProd_not_adj_iff`: a case-split characterization of non-adjacency;
* `strongProd_isClique_product`: a product of cliques is a clique;
* `strongProd_isIndepSet_fst_slice`: a fixed-`H`-coordinate slice of an
  independent set of `G` is independent in `G ⊠ H`.

All declarations live in the worker-local namespace `ShannonC7.Pod5W01` so that
they cannot collide with declarations in the read-only `ShannonC7/` library.
They rely only on the kernel axioms `propext`, `Classical.choice`, and
`Quot.sound`; `#print axioms` checks are at the bottom of the file.
-/

namespace ShannonC7.Pod5W01

universe u v

/-! ## One-sided adjacency characterizations -/

/-- If the first coordinates are adjacent in `G`, then the pairs are adjacent
in `G ⊠ H` exactly when the second coordinates are equal or adjacent in `H`. -/
theorem strongProd_adj_iff_of_fst_adj {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} {u₁ u₂ : V} {v₁ v₂ : W}
    (hu : G.Adj u₁ u₂) :
    (G ⊠ H).Adj (u₁, v₁) (u₂, v₂) ↔ v₁ = v₂ ∨ H.Adj v₁ v₂ := by
  rw [strongProd_adj]
  constructor
  · exact fun h => h.2.2
  · intro hv
    refine ⟨?_, Or.inr hu, hv⟩
    rintro h
    exact hu.ne (congrArg Prod.fst h)

/-- If the second coordinates are adjacent in `H`, then the pairs are adjacent
in `G ⊠ H` exactly when the first coordinates are equal or adjacent in `G`. -/
theorem strongProd_adj_iff_of_snd_adj {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} {u₁ u₂ : V} {v₁ v₂ : W}
    (hv : H.Adj v₁ v₂) :
    (G ⊠ H).Adj (u₁, v₁) (u₂, v₂) ↔ u₁ = u₂ ∨ G.Adj u₁ u₂ := by
  rw [strongProd_adj]
  constructor
  · exact fun h => h.2.1
  · intro hu
    refine ⟨?_, hu, Or.inr hv⟩
    rintro h
    exact hv.ne (congrArg Prod.snd h)

/-- First-coordinate adjacency yields strong-product adjacency as soon as the
second coordinates are equal or adjacent. -/
theorem strongProd_adj_of_fst_adj {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} {u₁ u₂ : V} {v₁ v₂ : W}
    (hu : G.Adj u₁ u₂) (hv : v₁ = v₂ ∨ H.Adj v₁ v₂) :
    (G ⊠ H).Adj (u₁, v₁) (u₂, v₂) :=
  (strongProd_adj_iff_of_fst_adj hu).mpr hv

/-- Second-coordinate adjacency yields strong-product adjacency as soon as the
first coordinates are equal or adjacent. -/
theorem strongProd_adj_of_snd_adj {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} {u₁ u₂ : V} {v₁ v₂ : W}
    (hu : u₁ = u₂ ∨ G.Adj u₁ u₂) (hv : H.Adj v₁ v₂) :
    (G ⊠ H).Adj (u₁, v₁) (u₂, v₂) :=
  (strongProd_adj_iff_of_snd_adj hv).mpr hu

/-! ## Non-adjacency and clique/independent-set consequences -/

/-- Two pairs are non-adjacent in `G ⊠ H` iff they are equal, or they differ
in a coordinate in which they are non-adjacent. -/
theorem strongProd_not_adj_iff {V : Type u} {W : Type v}
    (G : SimpleGraph V) (H : SimpleGraph W) (x y : V × W) :
    ¬ (G ⊠ H).Adj x y ↔
      x = y ∨ (x.1 ≠ y.1 ∧ ¬ G.Adj x.1 y.1) ∨ (x.2 ≠ y.2 ∧ ¬ H.Adj x.2 y.2) := by
  rcases x with ⟨u₁, v₁⟩
  rcases y with ⟨u₂, v₂⟩
  simp only [strongProd_adj, ne_eq, Prod.ext_iff]
  tauto

/-- The strong product of a clique of `G` and a clique of `H` is a clique of
`G ⊠ H`. -/
theorem strongProd_isClique_product {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} {s : Set V} {t : Set W}
    (hs : G.IsClique s) (ht : H.IsClique t) :
    (G ⊠ H).IsClique (s ×ˢ t) := by
  change Set.Pairwise (s ×ˢ t) (G ⊠ H).Adj
  rintro ⟨u₁, v₁⟩ hu ⟨u₂, v₂⟩ hv hne
  rw [Set.mem_prod] at hu hv
  refine ⟨hne, ?_, ?_⟩
  · by_cases h : u₁ = u₂
    · exact Or.inl h
    · exact Or.inr (hs hu.1 hv.1 h)
  · by_cases h : v₁ = v₂
    · exact Or.inl h
    · exact Or.inr (ht hu.2 hv.2 h)

/-- Placing an independent set of `G` on a fixed second-coordinate slice gives
an independent set of `G ⊠ H`. -/
theorem strongProd_isIndepSet_fst_slice {V : Type u} {W : Type v}
    {G : SimpleGraph V} {H : SimpleGraph W} (v : W) {s : Set V}
    (hs : G.IsIndepSet s) :
    (G ⊠ H).IsIndepSet (s ×ˢ ({v} : Set W)) := by
  rintro ⟨a₁, b₁⟩ h₁ ⟨a₂, b₂⟩ h₂ hne ⟨_, hG, _⟩
  rw [Set.mem_prod, Set.mem_singleton_iff] at h₁ h₂
  obtain ⟨ha₁, hb₁⟩ := h₁
  obtain ⟨ha₂, hb₂⟩ := h₂
  subst hb₁
  subst hb₂
  rcases hG with h | h
  · exact hne (Prod.ext h rfl)
  · exact hs ha₁ ha₂ h.ne h

end ShannonC7.Pod5W01

#print axioms ShannonC7.Pod5W01.strongProd_adj_iff_of_fst_adj
#print axioms ShannonC7.Pod5W01.strongProd_adj_iff_of_snd_adj
#print axioms ShannonC7.Pod5W01.strongProd_adj_of_fst_adj
#print axioms ShannonC7.Pod5W01.strongProd_adj_of_snd_adj
#print axioms ShannonC7.Pod5W01.strongProd_not_adj_iff
#print axioms ShannonC7.Pod5W01.strongProd_isClique_product
#print axioms ShannonC7.Pod5W01.strongProd_isIndepSet_fst_slice

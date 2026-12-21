import ShannonC7.Defs
import Mathlib.Combinatorics.SimpleGraph.Clique
import Mathlib.Combinatorics.SimpleGraph.Maps

/-!
# Graph complement basics (`GraphComplementBasics.lean`)

Reusable complement-API infrastructure for the Θ(C₇) formalization library.
`ShannonC7.Defs` works with `SimpleGraph.compl` (written `Gᶜ`) in the
complement-duality and clique/independent-set reductions.  This module packages
the small, kernel-checked interface consistently inside namespace `ShannonC7`:

* adjacency and involutivity of `SimpleGraph.compl`;
* clique ↔ independent-set transfer in both directions;
* `cliqueNum` ↔ `indepNum` transfer and finite bound transfer;
* complement congruence for graph isomorphisms (`complIso`);
* compatibility with induced subgraphs (`compl_induce`).

## Provenance and novelty

Mathlib v4.32.2 already proves `SimpleGraph.compl_adj` (a `@[simp]` lemma),
`isClique_compl` / `isIndepSet_compl` (`@[simp]`), and
`cliqueNum_compl` / `indepNum_compl` (`@[simp]`).  The four named wrappers
`compl_adj_iff`, `compl_compl_eq`, `isIndepSet_compl_iff_isClique`,
`cliqueNum_compl_eq_indepNum` and `indepNum_compl_eq_cliqueNum` expose those
facts under stable, project-local names (without re-registering simp attributes).
The following additional small lemmas are packaged here for reuse:
`indepNum_le_iff_cliqueNum_compl_le`, `cliqueNum_le_iff_indepNum_compl_le`,
`cliqueNum_le_card`, `complIso`, `iso_cliqueNum_eq`, and `compl_induce`.

All proofs are pure kernel proofs using only Lean's standard axioms
(`propext`, `Classical.choice`, `Quot.sound`); no forbidden proof shortcuts
are used.
-/

namespace ShannonC7

universe u v

section Basic

variable {V : Type u} (G : SimpleGraph V)

/-- Adjacency in the complement: two vertices are adjacent in `Gᶜ` iff they are
distinct and nonadjacent in `G`.  Wrapper around `SimpleGraph.compl_adj`. -/
theorem compl_adj_iff (v w : V) :
    Gᶜ.Adj v w ↔ v ≠ w ∧ ¬ G.Adj v w :=
  SimpleGraph.compl_adj G v w

/-- Double complement of a simple graph is the original graph.
Wrapper around the Boolean-algebra identity `compl_compl`. -/
theorem compl_compl_eq : Gᶜᶜ = G := by
  ext v w
  simp only [SimpleGraph.compl_adj]
  constructor
  · rintro ⟨hne, h⟩
    by_contra hadj
    exact h ⟨hne, hadj⟩
  · intro hadj
    exact ⟨G.ne_of_adj hadj, fun h => h.2 hadj⟩

/-- An independent set of `Gᶜ` is exactly a clique of `G`.
Wrapper around `SimpleGraph.isIndepSet_compl`. -/
theorem isIndepSet_compl_iff_isClique {s : Set V} :
    Gᶜ.IsIndepSet s ↔ G.IsClique s :=
  SimpleGraph.isIndepSet_compl G

/-- A clique of `Gᶜ` is exactly an independent set of `G`.
Wrapper around `SimpleGraph.isClique_compl`. -/
theorem isClique_compl_iff_isIndepSet {s : Set V} :
    Gᶜ.IsClique s ↔ G.IsIndepSet s :=
  SimpleGraph.isClique_compl G

/-- Clique number of the complement equals the independence number.
Wrapper around `SimpleGraph.cliqueNum_compl`. -/
theorem cliqueNum_compl_eq_indepNum : Gᶜ.cliqueNum = G.indepNum :=
  SimpleGraph.cliqueNum_compl

/-- Independence number of the complement equals the clique number.
Wrapper around `SimpleGraph.indepNum_compl`. -/
theorem indepNum_compl_eq_cliqueNum : Gᶜ.indepNum = G.cliqueNum :=
  SimpleGraph.indepNum_compl

variable {G}

/-- Finite bound transfer: `G.indepNum ≤ k` iff `Gᶜ.cliqueNum ≤ k`. -/
theorem indepNum_le_iff_cliqueNum_compl_le (k : ℕ) :
    G.indepNum ≤ k ↔ Gᶜ.cliqueNum ≤ k := by
  rw [cliqueNum_compl_eq_indepNum]

/-- Finite bound transfer: `G.cliqueNum ≤ k` iff `Gᶜ.indepNum ≤ k`. -/
theorem cliqueNum_le_iff_indepNum_compl_le (k : ℕ) :
    G.cliqueNum ≤ k ↔ Gᶜ.indepNum ≤ k := by
  rw [indepNum_compl_eq_cliqueNum]

variable (G)

/-- The clique number of a finite simple graph is at most the number of vertices. -/
theorem cliqueNum_le_card [Fintype V] : G.cliqueNum ≤ Fintype.card V := by
  obtain ⟨s, hs⟩ := G.exists_isNClique_cliqueNum
  calc G.cliqueNum = s.card := hs.card_eq.symm
    _ ≤ Fintype.card V := Finset.card_le_univ s

/-- Complement commutes with induced subgraphs:
`(G.induce s)ᶜ = Gᶜ.induce s`. -/
theorem compl_induce (s : Set V) : (G.induce s)ᶜ = Gᶜ.induce s := by
  ext x y
  simp [SimpleGraph.compl_adj, Subtype.ext_iff]

end Basic

section Isomorphism

variable {V : Type u} {W : Type v} {G : SimpleGraph V} {H : SimpleGraph W}

/-- A graph isomorphism induces an isomorphism between the complements,
with the same underlying equivalence. -/
def complIso (e : G ≃g H) : Gᶜ ≃g Hᶜ where
  toEquiv := e.toEquiv
  map_rel_iff' := by
    intro v w
    change Hᶜ.Adj (e v) (e w) ↔ Gᶜ.Adj v w
    simp only [SimpleGraph.compl_adj, e.map_adj_iff, e.injective.ne_iff]

/-- Isomorphic graphs have equal clique numbers. -/
theorem iso_cliqueNum_eq (e : G ≃g H) : G.cliqueNum = H.cliqueNum := by
  rw [← indepNum_compl_eq_cliqueNum G, ← indepNum_compl_eq_cliqueNum H]
  exact iso_indepNum_eq (complIso e)

end Isomorphism

end ShannonC7

#print axioms ShannonC7.compl_adj_iff
#print axioms ShannonC7.compl_compl_eq
#print axioms ShannonC7.isIndepSet_compl_iff_isClique
#print axioms ShannonC7.isClique_compl_iff_isIndepSet
#print axioms ShannonC7.cliqueNum_compl_eq_indepNum
#print axioms ShannonC7.indepNum_compl_eq_cliqueNum
#print axioms ShannonC7.indepNum_le_iff_cliqueNum_compl_le
#print axioms ShannonC7.cliqueNum_le_iff_indepNum_compl_le
#print axioms ShannonC7.cliqueNum_le_card
#print axioms ShannonC7.compl_induce
#print axioms ShannonC7.complIso
#print axioms ShannonC7.iso_cliqueNum_eq

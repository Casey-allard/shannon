import Mathlib

/-!
# A self-contained finite Haemers rank bound

Let `G` be a finite simple graph on a vertex type `V` and let `K` be a field.
Call a matrix `M : Matrix V V K` a *fitting matrix* of `G` if every diagonal
entry is nonzero and every entry between two distinct non-adjacent vertices
vanishes (`IsFittingMatrix G M`).

The main theorem `card_le_rank_of_fitting` proves that for every independent set
`s` of `G`, the principal submatrix of `M` on `s` is diagonal with nonzero
diagonal entries, hence has rank `s.card`, and therefore

  `s.card ≤ M.rank`.

Consequently `indepNum_le_rank_of_fitting` gives `G.indepNum ≤ M.rank`.

We also record Kronecker-product rank submultiplicativity
`(M ⊗ₖ N).rank ≤ M.rank * N.rank`, the fact that fitting matrices are closed
under Kronecker products with respect to the strong graph product, and the
finite consequence `(G ⊠ H).indepNum ≤ M.rank * N.rank`.

This module is self-contained (Mathlib only). It is a standalone replay of the
finite rank-bound core of the read-only repository module `ShannonC7/Haemers.lean`.
-/

namespace HaemersFiniteBound

open scoped Kronecker

universe u v w

/-- A matrix `M` over `K` fits a simple graph `G` if every diagonal entry is nonzero and
every off-diagonal entry between two non-adjacent vertices vanishes. -/
structure IsFittingMatrix {V : Type u} {K : Type v} [Zero K]
    (G : SimpleGraph V) (M : Matrix V V K) : Prop where
  diag_ne_zero : ∀ i : V, M i i ≠ 0
  nonadj_zero : ∀ i j : V, i ≠ j → ¬ G.Adj i j → M i j = 0

/-- The principal submatrix of a fitting matrix on an independent set is diagonal. -/
theorem principal_submatrix_eq_diagonal {V : Type u} {K : Type v} [Zero K] [DecidableEq V]
    {G : SimpleGraph V} {M : Matrix V V K} (hM : IsFittingMatrix G M)
    {s : Finset V} (hs : G.IsIndepSet (s : Set V)) :
    M.submatrix (Subtype.val : {x // x ∈ s} → V) (Subtype.val : {x // x ∈ s} → V) =
      Matrix.diagonal (fun i : {x // x ∈ s} => M i.1 i.1) := by
  classical
  ext i j
  by_cases hij : i = j
  · subst hij
    simp
  · have hval : i.1 ≠ j.1 := fun h => hij (Subtype.ext h)
    simp only [Matrix.submatrix_apply, Matrix.diagonal_apply, hij, ↓reduceIte]
    exact hM.nonadj_zero i.1 j.1 hval (hs i.2 j.2 hval)

/-- The principal submatrix of a fitting matrix on an independent set has rank `s.card`. -/
theorem rank_principal_submatrix_eq_card {V : Type u} [Fintype V] {K : Type v} [Field K]
    {G : SimpleGraph V} {M : Matrix V V K} (hM : IsFittingMatrix G M)
    {s : Finset V} (hs : G.IsIndepSet (s : Set V)) :
    (M.submatrix (Subtype.val : {x // x ∈ s} → V) (Subtype.val : {x // x ∈ s} → V)).rank
      = s.card := by
  classical
  rw [principal_submatrix_eq_diagonal hM hs, Matrix.rank_diagonal]
  have heq : {i : {x // x ∈ s} // M i.1 i.1 ≠ 0} ≃ {x // x ∈ s} :=
    Equiv.subtypeUnivEquiv (p := fun i : {x // x ∈ s} => M i.1 i.1 ≠ 0)
      (fun i => hM.diag_ne_zero i.1)
  rw [Fintype.card_congr heq, Fintype.card_coe]

/-- Any independent set in `G` has cardinality at most the rank of any fitting matrix. -/
theorem card_le_rank_of_fitting {V : Type u} [Fintype V] {K : Type v} [Field K]
    {G : SimpleGraph V} {M : Matrix V V K} (hM : IsFittingMatrix G M)
    {s : Finset V} (hs : G.IsIndepSet (s : Set V)) :
    s.card ≤ M.rank := by
  classical
  calc s.card
      = (M.submatrix (Subtype.val : {x // x ∈ s} → V)
          (Subtype.val : {x // x ∈ s} → V)).rank :=
          (rank_principal_submatrix_eq_card hM hs).symm
    _ ≤ M.rank := Matrix.rank_submatrix_le M Subtype.val Subtype.val

/-- The independence number of `G` is at most the rank of any fitting matrix. -/
theorem indepNum_le_rank_of_fitting {V : Type u} [Fintype V] {K : Type v} [Field K]
    {G : SimpleGraph V} {M : Matrix V V K} (hM : IsFittingMatrix G M) :
    G.indepNum ≤ M.rank := by
  obtain ⟨s, hs_indep, hs_card⟩ := G.exists_isNIndepSet_indepNum
  rw [← hs_card]
  exact card_le_rank_of_fitting hM hs_indep

/-! ## Kronecker products and the strong graph product -/

/-- Rank factorization: every matrix `A` over a field `K` factors as `L * R` through
`Fin A.rank`. -/
theorem exists_mul_eq_of_rank {m n K : Type*} [Fintype n] [Field K]
    (A : Matrix m n K) :
    ∃ (L : Matrix m (Fin A.rank) K) (R : Matrix (Fin A.rank) n K), L * R = A := by
  classical
  haveI : Module.Finite K (LinearMap.range A.mulVecLin) :=
    Module.Finite.range A.mulVecLin
  let b : Module.Basis (Fin A.rank) K (LinearMap.range A.mulVecLin) :=
    Module.finBasis K (LinearMap.range A.mulVecLin)
  have hcol : ∀ j : n, A.col j ∈ LinearMap.range A.mulVecLin := fun j => by
    rw [Matrix.range_mulVecLin]
    exact Submodule.subset_span ⟨j, rfl⟩
  refine ⟨Matrix.of fun i k => (b k : m → K) i,
          Matrix.of fun k j => b.repr ⟨A.col j, hcol j⟩ k, ?_⟩
  ext i j
  have hrepr :
      ((∑ k : Fin A.rank, (b.repr ⟨A.col j, hcol j⟩ k) • b k : LinearMap.range A.mulVecLin) :
          m → K) i = A i j :=
    congr_fun (congr_arg Subtype.val (b.sum_repr ⟨A.col j, hcol j⟩)) i
  simp only [AddSubmonoidClass.coe_finsetSum, SetLike.val_smul, Finset.sum_apply,
    Pi.smul_apply, smul_eq_mul] at hrepr
  simpa only [Matrix.mul_apply, Matrix.of_apply, mul_comm] using hrepr

/-- Submultiplicativity of matrix rank under Kronecker products over any field `K`. -/
theorem rank_kronecker_le {l m n p K : Type*} [Fintype m] [Fintype p] [Field K]
    (M : Matrix l m K) (N : Matrix n p K) :
    (M ⊗ₖ N).rank ≤ M.rank * N.rank := by
  obtain ⟨A, B, hM⟩ := exists_mul_eq_of_rank M
  obtain ⟨C, D, hN⟩ := exists_mul_eq_of_rank N
  calc (M ⊗ₖ N).rank
      = ((A * B) ⊗ₖ (C * D)).rank := by rw [hM, hN]
    _ = ((A ⊗ₖ C) * (B ⊗ₖ D)).rank := by rw [Matrix.mul_kronecker_mul]
    _ ≤ (A ⊗ₖ C).rank := Matrix.rank_mul_le_left _ _
    _ ≤ Fintype.card (Fin M.rank × Fin N.rank) := Matrix.rank_le_card_width _
    _ = M.rank * N.rank := by simp

/-- The strong graph product `G ⊠ H`: two distinct pairs are adjacent iff in each
coordinate the vertices are equal or adjacent. -/
def strongProd {V : Type u} {W : Type w} (G : SimpleGraph V) (H : SimpleGraph W) :
    SimpleGraph (V × W) where
  Adj x y := x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2)
  symm := ⟨by
    rintro ⟨u₁, v₁⟩ ⟨u₂, v₂⟩ ⟨hne, h1, h2⟩
    exact ⟨hne.symm, h1.imp Eq.symm SimpleGraph.Adj.symm, h2.imp Eq.symm SimpleGraph.Adj.symm⟩⟩
  loopless := ⟨by
    rintro ⟨u, v⟩ ⟨hne, _, _⟩
    exact hne rfl⟩

/-- Adjacency characterization of the strong graph product. -/
@[simp]
theorem strongProd_adj {V : Type u} {W : Type w} (G : SimpleGraph V) (H : SimpleGraph W)
    (x y : V × W) :
    (strongProd G H).Adj x y ↔
      x ≠ y ∧ (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) :=
  Iff.rfl

/-- `x = y` or `G ⊠ H`-adjacency is equivalent to coordinatewise equality-or-adjacency. -/
theorem eq_or_strongProd_adj {V : Type u} {W : Type w}
    {G : SimpleGraph V} {H : SimpleGraph W} {x y : V × W} :
    x = y ∨ (strongProd G H).Adj x y ↔
      (x.1 = y.1 ∨ G.Adj x.1 y.1) ∧ (x.2 = y.2 ∨ H.Adj x.2 y.2) := by
  constructor
  · rintro (rfl | h)
    · exact ⟨Or.inl rfl, Or.inl rfl⟩
    · exact h.2
  · rintro ⟨h1, h2⟩
    by_cases hxy : x = y
    · exact Or.inl hxy
    · exact Or.inr ⟨hxy, h1, h2⟩

/-- Fitting matrices are closed under Kronecker products with respect to the strong
graph product. -/
theorem IsFittingMatrix.kronecker {V : Type u} {W : Type w} {K : Type v}
    [MulZeroClass K] [NoZeroDivisors K]
    {G : SimpleGraph V} {H : SimpleGraph W}
    {M : Matrix V V K} {N : Matrix W W K}
    (hM : IsFittingMatrix G M) (hN : IsFittingMatrix H N) :
    IsFittingMatrix (strongProd G H) (M ⊗ₖ N) where
  diag_ne_zero := fun ⟨i, j⟩ =>
    mul_ne_zero (hM.diag_ne_zero i) (hN.diag_ne_zero j)
  nonadj_zero := by
    rintro ⟨u₁, v₁⟩ ⟨u₂, v₂⟩ hne hnadj
    have hnot : ¬ ((u₁, v₁) = (u₂, v₂) ∨ (strongProd G H).Adj (u₁, v₁) (u₂, v₂)) :=
      not_or.mpr ⟨hne, hnadj⟩
    rw [eq_or_strongProd_adj] at hnot
    simp only [Matrix.kronecker_apply]
    rcases not_and_or.mp hnot with hu | hv
    · rcases not_or.mp hu with ⟨hune, hunadj⟩
      rw [hM.nonadj_zero u₁ u₂ hune hunadj, zero_mul]
    · rcases not_or.mp hv with ⟨hvne, hvnadj⟩
      rw [hN.nonadj_zero v₁ v₂ hvne hvnadj, mul_zero]

/-- Finite strong-product submultiplicativity: if `M` fits `G` and `N` fits `H`,
then `α(G ⊠ H) ≤ rank M · rank N`. -/
theorem indepNum_strongProd_le_rank_mul {V : Type u} {W : Type w}
    [Fintype V] [Fintype W] {K : Type v} [Field K]
    {G : SimpleGraph V} {H : SimpleGraph W}
    {M : Matrix V V K} {N : Matrix W W K}
    (hM : IsFittingMatrix G M) (hN : IsFittingMatrix H N) :
    (strongProd G H).indepNum ≤ M.rank * N.rank := by
  have hfit : IsFittingMatrix (strongProd G H) (M ⊗ₖ N) := hM.kronecker hN
  exact (indepNum_le_rank_of_fitting hfit).trans (rank_kronecker_le M N)

end HaemersFiniteBound

#print axioms HaemersFiniteBound.principal_submatrix_eq_diagonal
#print axioms HaemersFiniteBound.rank_principal_submatrix_eq_card
#print axioms HaemersFiniteBound.card_le_rank_of_fitting
#print axioms HaemersFiniteBound.indepNum_le_rank_of_fitting
#print axioms HaemersFiniteBound.rank_kronecker_le
#print axioms HaemersFiniteBound.IsFittingMatrix.kronecker
#print axioms HaemersFiniteBound.indepNum_strongProd_le_rank_mul

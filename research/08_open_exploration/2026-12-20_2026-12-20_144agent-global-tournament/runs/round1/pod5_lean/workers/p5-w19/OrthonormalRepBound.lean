import Mathlib

/-!
# Orthonormal-representation upper bound on independence number

This is a self-contained, Mathlib-only core of the orthonormal-representation
(`ϑ`) upper bound.  It proves:

* `OrthonormalRepBound.linearIndependent_of_pairwise_orthogonal`:
  a finite family of nonzero, pairwise-orthogonal vectors in a real inner
  product space is linearly independent;
* `OrthonormalRepBound.card_le_euclidean_of_pairwise_orthogonal`: a finite
  pairwise-orthogonal family of nonzero vectors in `EuclideanSpace ℝ (Fin n)`
  has cardinal at most `n`;
* `OrthonormalRepBound.OrthonormalRep`: an orthonormal representation of a
  finite simple graph `G` into `EuclideanSpace ℝ (Fin n)`;
* `OrthonormalRepBound.indepSet_card_le_of_orthonormalRep` and
  `OrthonormalRepBound.indepNum_le_of_orthonormalRep`: every independent set
  has size at most `n`, hence `G.indepNum ≤ n`;
* `OrthonormalRepBound.indepNum_le_of_orthonormalRep_real`:
  `(G.indepNum : ℝ) ≤ n`.

This is a standalone reproof of the finite-dimensional cardinality core behind
the existing umbrella bridge in `ShannonC7/Lovasz.lean`
(`ShannonC7.LovaszCert.ofOrthonormalRep`,
`ShannonC7.shannonCapacity_le_of_orthonormalRep`), which works over any real
inner product space (and uses a unit handle).  No handle is needed for the
cardinality bound `α(G) ≤ n`; only unit vectors and orthogonality of
independent vertices are used.
-/

open scoped RealInnerProductSpace

namespace OrthonormalRepBound

universe u

/-! ## Core linear-algebra fact -/

/-- Any finite family of nonzero, pairwise-orthogonal vectors in a real inner
product space is linearly independent. -/
theorem linearIndependent_of_pairwise_orthogonal
    {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    {ι : Type*} [Fintype ι] {u : ι → E}
    (hne : ∀ i, u i ≠ 0)
    (horth : ∀ i j, i ≠ j → inner ℝ (u i) (u j) = 0) :
    LinearIndependent ℝ u := by
  classical
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have hinner : inner ℝ (∑ j, g j • u j) (u i) = 0 := by
    rw [hg]
    simp
  rw [sum_inner] at hinner
  have hsum : ∑ j, inner ℝ (g j • u j) (u i) = g i * inner ℝ (u i) (u i) := by
    rw [Fintype.sum_eq_single i]
    · rw [real_inner_smul_left]
    · intro j hji
      rw [real_inner_smul_left, horth j i hji, mul_zero]
  rw [hsum] at hinner
  have hself : inner ℝ (u i) (u i) ≠ 0 := by
    rw [inner_self_ne_zero]
    exact hne i
  exact (mul_eq_zero.mp hinner).resolve_right hself

/-! ## Cardinality bound in `EuclideanSpace ℝ (Fin n)` -/

/-- A pairwise-orthogonal family of nonzero vectors in
`Fin n → ℝ` (with the standard `PiLp 2` inner product, i.e.
`EuclideanSpace ℝ (Fin n)`) has cardinality at most `n`. -/
theorem card_le_euclidean_of_pairwise_orthogonal
    {ι : Type*} [Fintype ι] {n : ℕ}
    (u : ι → EuclideanSpace ℝ (Fin n))
    (hne : ∀ i, u i ≠ 0)
    (horth : ∀ i j, i ≠ j → inner ℝ (u i) (u j) = 0) :
    Fintype.card ι ≤ n := by
  have hli : LinearIndependent ℝ u :=
    linearIndependent_of_pairwise_orthogonal hne horth
  have h := hli.fintype_card_le_finrank
  rwa [finrank_euclideanSpace_fin] at h

/-- Same cardinality bound for a family of unit vectors that are pairwise
orthogonal. -/
theorem card_le_euclidean_of_unit_pairwise_orthogonal
    {ι : Type*} [Fintype ι] {n : ℕ}
    (u : ι → EuclideanSpace ℝ (Fin n))
    (hunit : ∀ i, ‖u i‖ ^ 2 = 1)
    (horth : ∀ i j, i ≠ j → inner ℝ (u i) (u j) = 0) :
    Fintype.card ι ≤ n := by
  refine card_le_euclidean_of_pairwise_orthogonal u ?_ horth
  intro i hi
  have h := hunit i
  rw [hi, norm_zero] at h
  norm_num at h

/-! ## Orthonormal representations of graphs -/

/-- An orthonormal representation of a simple graph `G` on a vertex type `V`
into `EuclideanSpace ℝ (Fin n)` (the `PiLp 2` inner-product structure on
`Fin n → ℝ`): each vertex is assigned a unit vector, and distinct non-adjacent
vertices receive orthogonal vectors. -/
structure OrthonormalRep {V : Type u} (G : SimpleGraph V) (n : ℕ) where
  u : V → EuclideanSpace ℝ (Fin n)
  unit : ∀ v, ‖u v‖ ^ 2 = 1
  orth : ∀ v w, v ≠ w → ¬ G.Adj v w → inner ℝ (u v) (u w) = 0

namespace OrthonormalRep

variable {V : Type u} {G : SimpleGraph V} {n : ℕ}

/-- In an orthonormal representation, every independent set has at most `n`
vertices. -/
theorem indepSet_card_le (r : OrthonormalRep G n)
    {s : Finset V} (hs : G.IsIndepSet (s : Set V)) :
    s.card ≤ n := by
  classical
  -- Restrict the representation to the subtype `s`.
  let u : s → EuclideanSpace ℝ (Fin n) := fun i => r.u (i : V)
  have hunit : ∀ i : s, ‖u i‖ ^ 2 = 1 := fun i => r.unit (i : V)
  have horth : ∀ i j : s, i ≠ j → inner ℝ (u i) (u j) = 0 := by
    intro i j hij
    refine r.orth (i : V) (j : V) ?_ ?_
    · intro h
      exact hij (Subtype.ext h)
    · exact hs i.2 j.2 (fun h => hij (Subtype.ext h))
  have hcard : Fintype.card s ≤ n :=
    card_le_euclidean_of_unit_pairwise_orthogonal u hunit horth
  rwa [Fintype.card_coe] at hcard

/-- The independence number of a graph admitting an orthonormal representation
in `EuclideanSpace ℝ (Fin n)` is at most `n`. -/
theorem indepNum_le (r : OrthonormalRep G n) :
    G.indepNum ≤ n := by
  obtain ⟨s, hs⟩ := G.exists_isNIndepSet_indepNum
  have hcard : G.indepNum = s.card := hs.card_eq.symm
  rw [hcard]
  exact r.indepSet_card_le hs.isIndepSet

/-- Real-valued form: `(G.indepNum : ℝ) ≤ n`. -/
theorem indepNum_le_real (r : OrthonormalRep G n) :
    (G.indepNum : ℝ) ≤ n := by
  exact_mod_cast r.indepNum_le

end OrthonormalRep

end OrthonormalRepBound

-- Axiom audit: each of these must depend only on the standard Lean axioms.
#print axioms OrthonormalRepBound.linearIndependent_of_pairwise_orthogonal
#print axioms OrthonormalRepBound.card_le_euclidean_of_pairwise_orthogonal
#print axioms OrthonormalRepBound.card_le_euclidean_of_unit_pairwise_orthogonal
#print axioms OrthonormalRepBound.OrthonormalRep.indepSet_card_le
#print axioms OrthonormalRepBound.OrthonormalRep.indepNum_le
#print axioms OrthonormalRepBound.OrthonormalRep.indepNum_le_real

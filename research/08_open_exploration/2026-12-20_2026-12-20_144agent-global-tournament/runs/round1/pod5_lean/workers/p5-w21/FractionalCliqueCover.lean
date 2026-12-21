import Mathlib.Combinatorics.SimpleGraph.CycleGraph
import Mathlib.Combinatorics.SimpleGraph.Clique
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-!
# Self-contained fractional clique-cover bound

This staging module proves the finite weak-duality inequality for an indexed
fractional clique cover directly in Mathlib, then specializes it to the seven
edge 2-cliques of `SimpleGraph.cycleGraph 7` with weight `1/2`.

The repository's read-only `ShannonC7/StructuralBounds.lean` already contains
the fractional clique-cover API (`ShannonC7.FracCliqueCover`,
`ShannonC7.indepNum_le_fracCliqueCoverNum`) and the cycle bound
(`ShannonC7.c7_upper_fracCliqueCover`).  This file is a self-contained staging
reproof/reusable finite lemma, not a claim of first formalization.

The only kernel axioms used are the standard Lean/Mathlib axioms
`propext`, `Classical.choice`, and `Quot.sound`, as checked at the end of the
file by `#print axioms`.
-/

set_option linter.unusedVariables false

namespace FractionalCliqueCover

open Classical

/-- **Fractional clique-cover bound.**  If a finite family of cliques
`K : C → Finset V` with nonnegative weights `w` covers every vertex to weight
at least `1`, then the independence number of `G` is at most the total weight.

This version asks for `[DecidableEq V]` so the coverage `if` is computational. -/
theorem indepNum_le_sum_of_fractionalCliqueCover
    {V C : Type*} [Fintype V] [DecidableEq V] [Fintype C]
    {G : SimpleGraph V} (K : C → Finset V) (w : C → ℝ)
    (hw : ∀ c, 0 ≤ w c)
    (hK : ∀ c, G.IsClique (K c : Set V))
    (hcover : ∀ v : V, 1 ≤ ∑ c : C, if v ∈ K c then w c else 0) :
    (G.indepNum : ℝ) ≤ ∑ c : C, w c := by
  obtain ⟨s, hs_indep, hs_card⟩ := G.exists_isNIndepSet_indepNum
  -- Every maximum independent set `s` satisfies
  -- `|s| = Σ_{v ∈ s} 1 ≤ Σ_{v ∈ s} Σ_c w_c [v ∈ K_c]`.
  have hpoint : ∀ v ∈ s, (1 : ℝ) ≤ ∑ c : C, if v ∈ K c then w c else 0 :=
    fun v _ => hcover v
  have h1 : (∑ v ∈ s, (1 : ℝ)) ≤
      ∑ v ∈ s, ∑ c : C, if v ∈ K c then w c else 0 :=
    Finset.sum_le_sum hpoint
  -- Interchange the two finite sums.
  have hswap :
      (∑ v ∈ s, ∑ c : C, if v ∈ K c then w c else 0)
        = ∑ c : C, ∑ v ∈ s, if v ∈ K c then w c else 0 := by
    rw [Finset.sum_comm]
  -- Each clique meets the independent set `s` in at most one vertex.
  have hclique_step : ∀ c : C,
      (∑ v ∈ s, if v ∈ K c then w c else 0) ≤ w c := by
    intro c
    let t : Finset V := s.filter (fun v : V => v ∈ K c)
    have ht_one : t.card ≤ 1 := by
      rw [Finset.card_le_one]
      intro a ha b hb
      rw [Finset.mem_filter] at ha hb
      by_contra hne
      exact hs_indep ha.1 hb.1 hne (hK c ha.2 hb.2 hne)
    have hsum_filter :
        (∑ v ∈ s, if v ∈ K c then w c else 0) = (t.card : ℝ) * w c := by
      change (∑ v ∈ s, if v ∈ K c then w c else 0) =
        ((s.filter (fun v : V => v ∈ K c)).card : ℝ) * w c
      rw [← Finset.sum_filter]
      rw [Finset.sum_const]
      simp [nsmul_eq_mul]
    have ht_real : (t.card : ℝ) ≤ 1 := by exact_mod_cast ht_one
    calc
      (∑ v ∈ s, if v ∈ K c then w c else 0) = (t.card : ℝ) * w c := hsum_filter
      _ ≤ 1 * w c := mul_le_mul_of_nonneg_right ht_real (hw c)
      _ = w c := one_mul (w c)
  calc
    (G.indepNum : ℝ) = (s.card : ℝ) := by rw [hs_card]
    _ = ∑ v ∈ s, (1 : ℝ) := by
      rw [Finset.card_eq_sum_ones]
      norm_num
    _ ≤ ∑ v ∈ s, ∑ c : C, if v ∈ K c then w c else 0 := h1
    _ = ∑ c : C, ∑ v ∈ s, if v ∈ K c then w c else 0 := hswap
    _ ≤ ∑ c : C, w c := Finset.sum_le_sum fun c _ => hclique_step c

/-- Fintype-only variant of `indepNum_le_sum_of_fractionalCliqueCover`: the
decidability of vertex membership is supplied classically. -/
theorem indepNum_le_sum_of_fractionalCliqueCover_of_fintype
    {V C : Type*} [Fintype V] [Fintype C]
    {G : SimpleGraph V} (K : C → Finset V) (w : C → ℝ)
    (hw : ∀ c, 0 ≤ w c)
    (hK : ∀ c, G.IsClique (K c : Set V))
    (hcover : ∀ v : V, 1 ≤ ∑ c : C, if v ∈ K c then w c else 0) :
    (G.indepNum : ℝ) ≤ ∑ c : C, w c := by
  classical
  exact indepNum_le_sum_of_fractionalCliqueCover (G := G) K w hw hK hcover

/-! ## The 7-cycle specialization -/

/-- Successor in the cyclic order on `Fin 7`. -/
def next7 (i : Fin 7) : Fin 7 :=
  ⟨(i.val + 1) % 7, Nat.mod_lt _ (by norm_num)⟩

/-- The seven edge 2-cliques of the 7-cycle, indexed by their first endpoint. -/
def edge7 (i : Fin 7) : Finset (Fin 7) := {i, next7 i}

/-- Every indexed edge `{i, next7 i}` is a clique in `SimpleGraph.cycleGraph 7`. -/
lemma cycle7_edge_isClique (i : Fin 7) :
    (SimpleGraph.cycleGraph 7).IsClique (edge7 i : Set (Fin 7)) := by
  fin_cases i <;> decide

/-- Each vertex of the 7-cycle has weighted edge coverage exactly `1` when each
of the seven edges has weight `1/2`. -/
lemma cycle7_edge_cover (v : Fin 7) :
    1 ≤ ∑ i : Fin 7, if v ∈ edge7 i then ((1 : ℝ) / 2) else 0 := by
  fin_cases v <;> rw [Finset.sum_fin_eq_sum_range] <;>
    simp [edge7, next7, Finset.sum_range_succ] <;> norm_num

/-- The fractional edge cover of weight `1/2` on the seven cycle edges gives
`(SimpleGraph.cycleGraph 7).indepNum ≤ 7/2`. -/
theorem cycle7_indepNum_le_seven_halves :
    ((SimpleGraph.cycleGraph 7).indepNum : ℝ) ≤ (7 : ℝ) / 2 := by
  have h := indepNum_le_sum_of_fractionalCliqueCover
    (G := SimpleGraph.cycleGraph 7) (C := Fin 7) (K := edge7)
    (w := fun _ : Fin 7 => ((1 : ℝ) / 2))
    (by norm_num) cycle7_edge_isClique cycle7_edge_cover
  have hsum : (∑ _c : Fin 7, ((1 : ℝ) / 2)) = (7 : ℝ) / 2 := by
    simp [Finset.sum_const, nsmul_eq_mul]
    norm_num
  rw [← hsum]
  exact h

#print axioms indepNum_le_sum_of_fractionalCliqueCover
#print axioms indepNum_le_sum_of_fractionalCliqueCover_of_fintype
#print axioms cycle7_edge_isClique
#print axioms cycle7_edge_cover
#print axioms cycle7_indepNum_le_seven_halves

end FractionalCliqueCover

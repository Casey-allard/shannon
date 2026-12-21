import ShannonC7.CycleC7

/-!
# Independence number of the 7-cycle

A lightweight, self-contained proof that every independent set in the 7-cycle
`ShannonC7.C7` on `ZMod 7` has at most 3 vertices, and that
`ShannonC7.C7.indepNum = 3`.

* Upper bound (`c7_indepSet_card_le_three`): if `S` is independent, then `S` and
  its translate `S + 1` are disjoint — otherwise `S` contains two consecutive
  vertices of the cycle. Hence `2 * |S| = |S ∪ (S + 1)| ≤ 7`, so `|S| ≤ 3`.
* Lower bound (`c7_witness_isIndepSet`, `c7_witness_card`): the explicit set
  `{0, 2, 4} ⊂ ZMod 7` is independent and has 3 elements.
-/

namespace OddCycleIndependence

open ShannonC7

/-- An independent set of the 7-cycle is disjoint from its translate by `1`. -/
theorem c7_disjoint_translate (s : Finset (ZMod 7))
    (hs : C7.IsIndepSet (s : Set (ZMod 7))) :
    Disjoint s (s.image (fun x : ZMod 7 => x + 1)) := by
  rw [Finset.disjoint_left]
  intro z hz hzt
  rw [Finset.mem_image] at hzt
  obtain ⟨y, hy, hyz⟩ := hzt
  have hzy : z = y + 1 := hyz.symm
  have hne : z ≠ y := by
    intro h
    rw [h] at hzy
    have h01 : (0 : ZMod 7) = 1 := by
      have h' := congrArg (fun w : ZMod 7 => w - y) hzy
      simpa using h'
    exact absurd h01 (by decide)
  have hadj : C7.Adj z y := by
    rw [ShannonC7.c7_adj, hzy]
    exact Or.inl (add_sub_cancel_left y 1)
  exact hs hz hy hne hadj

/-- Every independent `Finset` in the 7-cycle has at most 3 vertices. -/
theorem c7_indepSet_card_le_three (s : Finset (ZMod 7))
    (hs : C7.IsIndepSet (s : Set (ZMod 7))) : s.card ≤ 3 := by
  have hdisj : Disjoint s (s.image (fun x : ZMod 7 => x + 1)) :=
    c7_disjoint_translate s hs
  have hcard : (s ∪ s.image (fun x : ZMod 7 => x + 1)).card = 2 * s.card := by
    rw [Finset.card_union_of_disjoint hdisj,
      Finset.card_image_of_injective s (fun x y h => add_right_cancel h)]
    ring
  have hle : (s ∪ s.image (fun x : ZMod 7 => x + 1)).card ≤ 7 := by
    calc (s ∪ s.image (fun x : ZMod 7 => x + 1)).card
        ≤ Fintype.card (ZMod 7) := Finset.card_le_univ _
      _ = 7 := ZMod.card 7
  omega

/-- The explicit set `{0, 2, 4}` is an independent set in the 7-cycle. -/
theorem c7_witness_isIndepSet :
    C7.IsIndepSet (({0, 2, 4} : Finset (ZMod 7)) : Set (ZMod 7)) := by
  intro u hu v hv huv hadj
  simp only [Finset.mem_coe, Finset.mem_insert, Finset.mem_singleton] at hu hv
  rcases hu with rfl | rfl | rfl <;> rcases hv with rfl | rfl | rfl
  · exact huv rfl
  · revert hadj; decide
  · revert hadj; decide
  · revert hadj; decide
  · exact huv rfl
  · revert hadj; decide
  · revert hadj; decide
  · revert hadj; decide
  · exact huv rfl

/-- The witness set `{0, 2, 4}` has cardinality 3. -/
theorem c7_witness_card : ({0, 2, 4} : Finset (ZMod 7)).card = 3 := by
  decide

/-- The 7-cycle has an independent set of size 3. -/
theorem c7_indepNum_ge_three : 3 ≤ C7.indepNum := by
  have h := c7_witness_isIndepSet.card_le_indepNum
  rw [c7_witness_card] at h
  exact h

/-- The 7-cycle has no independent set larger than 3. -/
theorem c7_indepNum_le_three : C7.indepNum ≤ 3 := by
  obtain ⟨s, hs⟩ := C7.exists_isNIndepSet_indepNum
  have h := c7_indepSet_card_le_three s hs.isIndepSet
  rw [hs.card_eq] at h
  exact h

/-- Exact independence number of the 7-cycle: `α(C7) = 3`. -/
theorem c7_indepNum_eq_three : C7.indepNum = 3 :=
  le_antisymm c7_indepNum_le_three c7_indepNum_ge_three

/-- Bridge of the exact value to Mathlib's canonical `cycleGraph 7`. -/
theorem cycleGraph7_indepNum_eq_three :
    (SimpleGraph.cycleGraph 7).indepNum = 3 := by
  rw [← ShannonC7.iso_indepNum_eq ShannonC7.c7IsoCycleGraph, c7_indepNum_eq_three]

end OddCycleIndependence

#print axioms OddCycleIndependence.c7_disjoint_translate
#print axioms OddCycleIndependence.c7_indepSet_card_le_three
#print axioms OddCycleIndependence.c7_witness_isIndepSet
#print axioms OddCycleIndependence.c7_witness_card
#print axioms OddCycleIndependence.c7_indepNum_ge_three
#print axioms OddCycleIndependence.c7_indepNum_le_three
#print axioms OddCycleIndependence.c7_indepNum_eq_three
#print axioms OddCycleIndependence.cycleGraph7_indepNum_eq_three

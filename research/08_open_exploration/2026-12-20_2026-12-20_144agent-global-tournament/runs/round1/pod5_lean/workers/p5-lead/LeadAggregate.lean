import ShannonC7.CycleC7

/-!
# Pod 5 lead aggregate smoke module (scratch staging only)

Demonstrates that the staged read-only `ShannonC7.Defs` + `ShannonC7.CycleC7`
modules compile with Mathlib v4.32.2 and proves a small explicit lower bound
`3 ≤ α(C7)` using the kernel-computable 7-cycle `ShannonC7.C7` on `ZMod 7`.
This is a staging/aggregation artifact, not a new Θ(C7) result: the value
`α(C7) = 3` is already certified in `ShannonC7/SmallPowers.lean`.
-/

namespace Pod5Lead

open ShannonC7

/-- The explicit 3-vertex set `{0, 2, 4} ⊆ ZMod 7` is independent in `C7`. -/
theorem lead_c7_indepSet :
    C7.IsIndepSet (({0, 2, 4} : Finset (ZMod 7)) : Set (ZMod 7)) := by
  decide

/-- Consequently `3 ≤ α(C7)` for the kernel-computable 7-cycle. -/
theorem lead_c7_indepNum_ge_three : 3 ≤ C7.indepNum := by
  have h := lead_c7_indepSet.card_le_indepNum
  have hcard : (({0, 2, 4} : Finset (ZMod 7))).card = 3 := by decide
  rwa [← hcard]

/-- Sanity wrapper: the staged graph isomorphism to Mathlib's cycle graph yields
equality of the corresponding independence numbers. -/
theorem lead_c7_indepNum_eq_cycleGraph_indepNum :
    C7.indepNum = (SimpleGraph.cycleGraph 7).indepNum :=
  iso_indepNum_eq c7IsoCycleGraph

end Pod5Lead

#print axioms Pod5Lead.lead_c7_indepSet
#print axioms Pod5Lead.lead_c7_indepNum_ge_three
#print axioms Pod5Lead.lead_c7_indepNum_eq_cycleGraph_indepNum

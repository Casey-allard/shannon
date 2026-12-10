import CapacityBridge
import Stage26AppendedPhysical.ReleaseGate

namespace ShannonC7

/-- A physical 700-coordinate witness with six enlarged side books. -/
theorem mixed700_appended_lower :
    (3.258840750512030026069398059684 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rw [shannonCapacity_eq_shannonBounds]
  exact FalsifaiC7.Mixed700.AppendedPhysical.certifiedLowerBound

#print axioms mixed700_appended_lower

end ShannonC7

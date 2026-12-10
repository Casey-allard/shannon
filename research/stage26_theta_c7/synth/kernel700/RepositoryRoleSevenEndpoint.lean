import CapacityBridge
import Stage26RoleSeven.ReleaseGate

namespace ShannonC7

/-- The width-seven role-specific witness in this repository's capacity convention. -/
theorem mixed700_role_seven_lower :
    (3.258840750499041103495688991451 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rw [shannonCapacity_eq_shannonBounds]
  exact FalsifaiC7.Mixed700.RoleSeven.certifiedLowerBound

#print axioms mixed700_role_seven_lower

end ShannonC7

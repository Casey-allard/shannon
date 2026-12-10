import CapacityBridge
import FalsifaiC7.Mixed700.ReleaseGate

namespace ShannonC7

/-- The mixed length-700 physical certificate in the repository's capacity convention. -/
theorem mixed700_lower :
    (3.258840750499006377651695167198 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7) := by
  rw [shannonCapacity_eq_shannonBounds]
  exact FalsifaiC7.Mixed700.certifiedLowerBound

#print axioms mixed700_lower

end ShannonC7

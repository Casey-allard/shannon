import ShannonC7.AlphaC7Quad
import ShannonC7.FinitePowerUpper
import ShannonC7.AlphaC7Cube
import ShannonC7.SmallPowers
import ShannonC7.Defs
import ShannonC7.CycleC7

/-!
# Quartet Upper Bound Tests (`ShannonC7/Tests/AlphaC7QuadTests.lean`)

Validates the pure-kernel proofs of:
- `ShannonC7.alpha_c7_pow4_le_114 : (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114`
- `ShannonC7.alpha_c7_pow5_le_399 : (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399`
along with strict improvements over the baseline `≤ 115` / `≤ 401` bounds and explicit
`#print axioms` audits confirming standard axioms only (`{propext, Classical.choice, Quot.sound}`).
-/

namespace ShannonC7.Tests

theorem alpha_c7_pow4_le_114_contract :
    (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 :=
  ShannonC7.alpha_c7_pow4_le_114

theorem alpha_c7_pow5_le_399_contract :
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 :=
  ShannonC7.alpha_c7_pow5_le_399

theorem alpha_c7_pow4_lt_115 :
    (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum < 115 :=
  Nat.lt_succ_of_le ShannonC7.alpha_c7_pow4_le_114

theorem alpha_c7_pow5_lt_401 :
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum < 401 :=
  Nat.lt_of_le_of_lt ShannonC7.alpha_c7_pow5_le_399 (by decide)

theorem alpha_c7_pow5_via_pow4_lifting :
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 :=
  ShannonC7.alpha_c7_pow5_le_of_pow4 ShannonC7.alpha_c7_pow4_le_114

example : 108 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ∧
    (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 :=
  ⟨ShannonC7.alpha_c7_pow4_ge, ShannonC7.alpha_c7_pow4_le_114⟩

#print axioms ShannonC7.alpha_c7_pow4_le_114
#print axioms ShannonC7.alpha_c7_pow5_le_399

end ShannonC7.Tests

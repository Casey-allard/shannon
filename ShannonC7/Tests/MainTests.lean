import ShannonC7.Main

/-!
# Public Integration Tests (`ShannonC7/Tests/MainTests.lean`)

Validates the integrated public API of `ShannonC7.Main` across M1–M3 upgrades,
`PortfolioLower` coexistence, complement `ComplementLower` exports, finite-power
sandwiches, key `StructuralBounds` theorems, and pure-kernel `#print axioms` checks.
-/

namespace ShannonC7.Tests

-- 1. Main.lean upgraded sandwiches & hierarchy contracts
example :
    (ShannonC7.c7_lower_num_w25 : ℝ) / (ShannonC7.c7_lower_den_w25 : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) ≤ ShannonC7.lovaszThetaC7 :=
  ShannonC7.c7_shannonCapacity_sandwich

example :
    (3258839180620259 : ℝ) / (1000000000000000 : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    (ShannonC7.c7_lower_num_w24 : ℝ) / (ShannonC7.c7_lower_den_w24 : ℝ) <
      (ShannonC7.c7_lower_num_w25 : ℝ) / (ShannonC7.c7_lower_den_w25 : ℝ) ∧
    ShannonC7.c7_lower_den_w25 ^ 330 * ShannonC7.m330Card_w25 < (ShannonC7.c7_lower_num_w25 + 1) ^ 330 :=
  ShannonC7.c7_lower_w25_tight

example :
    (3258839177505738 : ℝ) / (1000000000000000 : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    (ShannonC7.c7_lower_num_w23 : ℝ) / (ShannonC7.c7_lower_den_w23 : ℝ) <
      (ShannonC7.c7_lower_num_w24 : ℝ) / (ShannonC7.c7_lower_den_w24 : ℝ) ∧
    ShannonC7.c7_lower_den_w24 ^ 330 * ShannonC7.m330Card_w24 < (ShannonC7.c7_lower_num_w24 + 1) ^ 330 :=
  ShannonC7.c7_lower_w24_tight

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) :=
  ShannonC7.c7_lower_hierarchy

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) :=
  ShannonC7.c7_lower_hierarchy_extended

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) :=
  ShannonC7.c7_lower_hierarchy_w2b

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ∧
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) <
      (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) :=
  ShannonC7.c7_lower_hierarchy_s3b

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ∧
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) <
      (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) ∧
    (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) <
      (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) :=
  ShannonC7.c7_lower_hierarchy_w18

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ∧
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) <
      (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) ∧
    (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) <
      (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) ∧
    (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) <
      (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) :=
  ShannonC7.c7_lower_hierarchy_w20

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ∧
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) <
      (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) ∧
    (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) <
      (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) ∧
    (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) <
      (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) ∧
    (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) <
      (ShannonC7.c7_lower_num_w21 : ℝ) / (ShannonC7.c7_lower_den_w21 : ℝ) :=
  ShannonC7.c7_lower_hierarchy_w21

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ∧
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) <
      (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) ∧
    (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) <
      (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) ∧
    (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) <
      (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) ∧
    (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) <
      (ShannonC7.c7_lower_num_w21 : ℝ) / (ShannonC7.c7_lower_den_w21 : ℝ) ∧
    (ShannonC7.c7_lower_num_w21 : ℝ) / (ShannonC7.c7_lower_den_w21 : ℝ) <
      (ShannonC7.c7_lower_num_w22 : ℝ) / (ShannonC7.c7_lower_den_w22 : ℝ) :=
  ShannonC7.c7_lower_hierarchy_w22

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ∧
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) <
      (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) ∧
    (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) <
      (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) ∧
    (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) <
      (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) ∧
    (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) <
      (ShannonC7.c7_lower_num_w21 : ℝ) / (ShannonC7.c7_lower_den_w21 : ℝ) ∧
    (ShannonC7.c7_lower_num_w21 : ℝ) / (ShannonC7.c7_lower_den_w21 : ℝ) <
      (ShannonC7.c7_lower_num_w22 : ℝ) / (ShannonC7.c7_lower_den_w22 : ℝ) ∧
    (ShannonC7.c7_lower_num_w22 : ℝ) / (ShannonC7.c7_lower_den_w22 : ℝ) <
      (ShannonC7.c7_lower_num_w23 : ℝ) / (ShannonC7.c7_lower_den_w23 : ℝ) ∧
    (ShannonC7.c7_lower_num_w23 : ℝ) / (ShannonC7.c7_lower_den_w23 : ℝ) <
      (ShannonC7.c7_lower_num_w24 : ℝ) / (ShannonC7.c7_lower_den_w24 : ℝ) ∧
    (ShannonC7.c7_lower_num_w24 : ℝ) / (ShannonC7.c7_lower_den_w24 : ℝ) <
      (ShannonC7.c7_lower_num_w25 : ℝ) / (ShannonC7.c7_lower_den_w25 : ℝ) :=
  ShannonC7.c7_lower_hierarchy_w25

example :
    (ShannonC7.c7_compl_lower_num : ℝ) / (ShannonC7.c7_compl_lower_den : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧
    ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤
      1 + (Real.cos (Real.pi / 7))⁻¹ :=
  ShannonC7.c7_compl_sandwich

example :
    (17 : ℝ) ^ (1 / 4 : ℝ) < ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧
    ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤
      1 + (Real.cos (Real.pi / 7))⁻¹ :=
  ShannonC7.c7_compl_sandwich_gt_bh

example :
    108 ≤ (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ∧
    (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 :=
  ShannonC7.c7_pow4_sandwich

example :
    367 ≤ (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ∧
    (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 :=
  ShannonC7.c7_pow5_sandwich

example :
    1109 ≤ (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 6).indepNum :=
  ShannonC7.alpha_c7_pow6_ge_1109

-- 2. Re-exported M1, M2, M3 & PortfolioLower contracts via Main
example :
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) :=
  ShannonC7.c7_lower_m1

example :
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) :=
  ShannonC7.c7_lower_portfolio

example : (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 :=
  ShannonC7.alpha_c7_pow4_le_114

example : (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 :=
  ShannonC7.alpha_c7_pow5_le_399

example : 35 ≤ (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7)ᶜ 5).indepNum :=
  ShannonC7.alpha_c7_compl_pow5_ge_35

example : (35 : ℝ) ^ (1 / 5 : ℝ) ≤ ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ :=
  ShannonC7.c7_compl_lower_35

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ∧
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) <
      (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ∧
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ∧
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) <
      (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) ∧
    (ShannonC7.c7_lower_num_s3b : ℝ) / (ShannonC7.c7_lower_den_s3b : ℝ) <
      (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) ∧
    (ShannonC7.c7_lower_num_w18 : ℝ) / (ShannonC7.c7_lower_den_w18 : ℝ) <
      (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) ∧
    (ShannonC7.c7_lower_num_w20 : ℝ) / (ShannonC7.c7_lower_den_w20 : ℝ) <
      (ShannonC7.c7_lower_num_w21 : ℝ) / (ShannonC7.c7_lower_den_w21 : ℝ) ∧
    (ShannonC7.c7_lower_num_w21 : ℝ) / (ShannonC7.c7_lower_den_w21 : ℝ) <
      (ShannonC7.c7_lower_num_w22 : ℝ) / (ShannonC7.c7_lower_den_w22 : ℝ) ∧
    (ShannonC7.c7_lower_num_w22 : ℝ) / (ShannonC7.c7_lower_den_w22 : ℝ) <
      (ShannonC7.c7_lower_num_w23 : ℝ) / (ShannonC7.c7_lower_den_w23 : ℝ) ∧
    (ShannonC7.c7_lower_num_w23 : ℝ) / (ShannonC7.c7_lower_den_w23 : ℝ) <
      (ShannonC7.c7_lower_num_w24 : ℝ) / (ShannonC7.c7_lower_den_w24 : ℝ) ∧
    (ShannonC7.c7_lower_num_w24 : ℝ) / (ShannonC7.c7_lower_den_w24 : ℝ) <
      (ShannonC7.c7_lower_num_w25 : ℝ) / (ShannonC7.c7_lower_den_w25 : ℝ) :=
  ShannonC7.c7_lower_hierarchy_w25

example :
    (ShannonC7.c7_compl_lower_num : ℝ) / (ShannonC7.c7_compl_lower_den : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ :=
  ShannonC7.c7_compl_lower_frontier

example : (17 : ℝ) ^ (1 / 4 : ℝ) < ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ :=
  ShannonC7.c7_compl_lower_gt_bh

example : (35 : ℝ) ^ (1 / 5 : ℝ) < ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ :=
  ShannonC7.c7_compl_lower_gt_35

-- 3. Key StructuralBounds re-exports via Main
example (k : ℕ) (hk : 1 ≤ k) :
    (ShannonC7.strongPowPi (SimpleGraph.cycleGraph (2 * k + 1)) 2).indepNum =
      k ^ 2 + k / 2 :=
  ShannonC7.oddCycle_pow2_indepNum k hk

example : ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) ≤ 7 / 2 :=
  ShannonC7.c7_upper_fracCliqueCover

example : ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 7 / 3 :=
  ShannonC7.c7_compl_upper_fracCliqueCover

example : ShannonC7.lovaszThetaC7 * ShannonC7.lovaszThetaC7Compl = 7 :=
  ShannonC7.lovaszThetaC7_mul_compl

example :
    ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) *
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 7 :=
  ShannonC7.c7_shannonCapacity_mul_compl_le

example :
    (7 : ℝ) ≤ ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7 ⊠ (SimpleGraph.cycleGraph 7)ᶜ) :=
  ShannonC7.c7_prod_compl_shannonCapacity_ge_seven

example :
    ShannonC7.schrijverTheta ShannonC7.gilbert32 ^ 2 <
      ((ShannonC7.strongPowPi ShannonC7.gilbert32 2).indepNum : ℝ) ∧
    ShannonC7.schrijverTheta ShannonC7.gilbert32 < Real.sqrt 20 ∧
    Real.sqrt 20 ≤ ShannonC7.shannonCapacity ShannonC7.gilbert32 :=
  ShannonC7.gilbert32_schrijver_fails_submult

example :
    (6 : ℝ) ≤ (ShannonC7.haemers27.indepNum : ℝ) ∧
    (ShannonC7.haemers27.indepNum : ℝ) ≤ ShannonC7.shannonCapacity ShannonC7.haemers27 ∧
    ShannonC7.shannonCapacity ShannonC7.haemers27 ≤ 7 ∧
    (7 : ℝ) < ShannonC7.lovaszTheta ShannonC7.haemers27 :=
  ShannonC7.haemers27_haemers_beats_lovasz

example :
    ShannonC7.schlafli27.indepNum = 3 ∧
    ShannonC7.shannonCapacity ShannonC7.schlafli27 = 3 ∧
    ShannonC7.lovaszTheta ShannonC7.schlafli27 = 3 :=
  ShannonC7.schlafli27_exact

example :
    ShannonC7.shannonCapacity ShannonC7.haemers27 *
      ShannonC7.shannonCapacity ShannonC7.schlafli27 ≤ 21 ∧
    (21 : ℝ) < ShannonC7.lovaszTheta ShannonC7.haemers27 *
      ShannonC7.lovaszTheta ShannonC7.schlafli27 :=
  ShannonC7.haemers27_schlafli27_gate_g3

example : ShannonC7.fracHaemers ℚ (SimpleGraph.cycleGraph 7) = 7 / 2 :=
  ShannonC7.fracHaemers_c7 ℚ

example : ShannonC7.lovaszThetaC7 < ShannonC7.fracHaemers ℚ (SimpleGraph.cycleGraph 7) :=
  ShannonC7.lovaszThetaC7_lt_fracHaemers_c7 ℚ

-- 4. ParityPeakLower, W2BLower, SlicePotentialBarrier, MinrankLower & AsymptoticSpectrumProbe exports via Main
example :
    (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) :=
  ShannonC7.shannon_capacity_c7_lower_w2b

example :
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) <
      (ShannonC7.c7_lower_num_w2b : ℝ) / (ShannonC7.c7_lower_den_w2b : ℝ) :=
  ShannonC7.c7_lower_w2b_gt_parity_peak

example :
    ShannonC7.c7_lower_den_w2b ^ 660 * ShannonC7.m660Card_w2b <
      (ShannonC7.c7_lower_num_w2b + 1) ^ 660 :=
  ShannonC7.c7_lower_w2b_sharp

example :
    (ShannonC7.c7_lower_num_parity_peak : ℝ) / (ShannonC7.c7_lower_den_parity_peak : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) :=
  ShannonC7.shannon_capacity_c7_lower_parity_peak

example :
    ShannonC7.ParityPeakData.t4B5.card = 359 :=
  ShannonC7.ParityPeakData.t4B5_card_eq

example {α : Type*} [Fintype α] (G : SimpleGraph α)
    {p : ℕ} [NeZero p] (V : Fin p → Finset α → ℝ) (μ : ℝ)
    (hV : ∀ (t : Fin p) (S S' : Finset α), ShannonC7.SliceCompat G S S' →
      (S.card : ℝ) + V (t + 1) S' - V t S ≤ μ) :
    ((p : ℝ) / 2) * (G.indepNum : ℝ) ≤ (p : ℝ) * μ :=
  ShannonC7.slicePotential_barrier G V μ hV

example {F : Type*} [Field F]
    (M : Matrix (Fin 2 → Fin 7) (Fin 2 → Fin 7) F)
    (hM : ShannonC7.IsFittingMatrix (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 2) M) :
    ShannonC7.lovaszThetaC7 ^ 2 < (M.rank : ℝ) :=
  ShannonC7.haemers_c7_pow2_exceeds_lovasz M hM

example {F : Type*} [Field F]
    (M : Matrix (Fin 3 → Fin 7) (Fin 3 → Fin 7) F)
    (hM : ShannonC7.IsFittingMatrix (ShannonC7.strongPowPi (SimpleGraph.cycleGraph 7) 3) M) :
    35 ≤ M.rank :=
  ShannonC7.haemers_minrank_c7_pow3_ge_thirtyfive M hM

example {V : Type*} [Fintype V] [Nonempty V] (G : SimpleGraph V) {s : ℕ} (hs : 0 < s) :
    ShannonC7.lovaszTheta (ShannonC7.lexIndepBlowup G s) = (s : ℝ) * ShannonC7.lovaszTheta G :=
  ShannonC7.lovaszTheta_lexIndepBlowup G hs

example (d : ℕ) :
    ShannonC7.schrijverTheta (ShannonC7.strongPow (SimpleGraph.cycleGraph 7) d) =
      ShannonC7.lovaszThetaC7 ^ d :=
  ShannonC7.c7_pow_schrijverTheta_eq d

-- 5. Axiom audits for Main.lean, ComplementLower, and M5.2/M6.1-M6.3 exports
#print axioms ShannonC7.c7_shannonCapacity_sandwich
#print axioms ShannonC7.c7_lower_hierarchy
#print axioms ShannonC7.c7_lower_hierarchy_extended
#print axioms ShannonC7.c7_lower_num_parity_peak
#print axioms ShannonC7.c7_lower_den_parity_peak
#print axioms ShannonC7.shannon_capacity_c7_lower_parity_peak
#print axioms ShannonC7.c7_lower_parity_peak_gt_m1
#print axioms ShannonC7.c7_lower_parity_peak_gt_bundle_m660
#print axioms ShannonC7.c7_lower_parity_peak_sharp
#print axioms ShannonC7.c7_lower_num_w2b
#print axioms ShannonC7.c7_lower_den_w2b
#print axioms ShannonC7.shannon_capacity_c7_lower_w2b
#print axioms ShannonC7.c7_lower_w2b_gt_parity_peak
#print axioms ShannonC7.c7_lower_w2b_sharp
#print axioms ShannonC7.c7_lower_hierarchy_w2b
#print axioms ShannonC7.c7_lower_num_s3b
#print axioms ShannonC7.c7_lower_den_s3b
#print axioms ShannonC7.shannon_capacity_c7_lower_s3b
#print axioms ShannonC7.c7_lower_s3b_gt_w2b
#print axioms ShannonC7.c7_lower_s3b_sharp
#print axioms ShannonC7.c7_lower_hierarchy_s3b
#print axioms ShannonC7.c7_lower_num_w18
#print axioms ShannonC7.c7_lower_den_w18
#print axioms ShannonC7.shannon_capacity_c7_lower_w18
#print axioms ShannonC7.c7_lower_w18_gt_s3b
#print axioms ShannonC7.c7_lower_w18_sharp
#print axioms ShannonC7.c7_lower_hierarchy_w18
#print axioms ShannonC7.c7_lower_num_w20
#print axioms ShannonC7.c7_lower_den_w20
#print axioms ShannonC7.shannon_capacity_c7_lower_w20
#print axioms ShannonC7.c7_lower_w20_gt_w18
#print axioms ShannonC7.c7_lower_w20_sharp
#print axioms ShannonC7.c7_lower_hierarchy_w20
#print axioms ShannonC7.c7_lower_num_w21
#print axioms ShannonC7.c7_lower_den_w21
#print axioms ShannonC7.shannon_capacity_c7_lower_w21
#print axioms ShannonC7.c7_lower_w21_gt_w20
#print axioms ShannonC7.c7_lower_w21_sharp
#print axioms ShannonC7.c7_lower_hierarchy_w21
#print axioms ShannonC7.c7_lower_num_w22
#print axioms ShannonC7.c7_lower_den_w22
#print axioms ShannonC7.shannon_capacity_c7_lower_w22
#print axioms ShannonC7.c7_lower_w22_gt_w21
#print axioms ShannonC7.c7_lower_w22_sharp
#print axioms ShannonC7.c7_lower_hierarchy_w22
#print axioms ShannonC7.c7_lower_num_w23
#print axioms ShannonC7.c7_lower_den_w23
#print axioms ShannonC7.shannon_capacity_c7_lower_w23
#print axioms ShannonC7.c7_lower_w23_gt_w22
#print axioms ShannonC7.c7_lower_w23_sharp
#print axioms ShannonC7.c7_lower_hierarchy_w23
#print axioms ShannonC7.c7_lower_num_w24
#print axioms ShannonC7.c7_lower_den_w24
#print axioms ShannonC7.shannon_capacity_c7_lower_w24
#print axioms ShannonC7.c7_lower_w24_gt_w23
#print axioms ShannonC7.c7_lower_w24_sharp
#print axioms ShannonC7.c7_lower_w24_tight
#print axioms ShannonC7.c7_lower_hierarchy_w24
#print axioms ShannonC7.c7_lower_num_w25
#print axioms ShannonC7.c7_lower_den_w25
#print axioms ShannonC7.shannon_capacity_c7_lower_w25
#print axioms ShannonC7.c7_lower_w25_gt_w24
#print axioms ShannonC7.c7_lower_w25_sharp
#print axioms ShannonC7.c7_lower_w25_tight
#print axioms ShannonC7.c7_lower_hierarchy_w25
#print axioms ShannonC7.c7_shannonCapacity_sandwich
#print axioms ShannonC7.c7_compl_sandwich
#print axioms ShannonC7.c7_compl_sandwich_gt_bh
#print axioms ShannonC7.c7_pow4_sandwich
#print axioms ShannonC7.c7_pow5_sandwich
#print axioms ShannonC7.c7_pow6_lower
#print axioms ShannonC7.alpha_c7_pow6_ge_1109
#print axioms ShannonC7.alpha_c7_compl_pow5_ge_35
#print axioms ShannonC7.c7_compl_lower_35
#print axioms ShannonC7.c7_compl_lower_frontier
#print axioms ShannonC7.c7_compl_lower_gt_bh
#print axioms ShannonC7.c7_compl_lower_gt_35
#print axioms ShannonC7.slicePotential_barrier
#print axioms ShannonC7.c7_slicePotential_barrier
#print axioms ShannonC7.c7_slicePotential_barrier_pow3
#print axioms ShannonC7.haemers_minrank_c7_pow2_ge_twelve
#print axioms ShannonC7.haemers_c7_pow2_exceeds_lovasz
#print axioms ShannonC7.haemers_minrank_c7_pow3_ge_thirtyfive
#print axioms ShannonC7.lovaszTheta_lexIndepBlowup
#print axioms ShannonC7.projRank_c7_ge_seven_halves
#print axioms ShannonC7.c7_pow_schrijverTheta_eq
#print axioms ShannonC7.vrana_vt_simplex_collapse

end ShannonC7.Tests

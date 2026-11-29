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
    (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) ≤
      ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7) ≤ ShannonC7.lovaszThetaC7 :=
  ShannonC7.c7_shannonCapacity_sandwich

example :
    (ShannonC7.c7_lower_num : ℝ) / (ShannonC7.c7_lower_den : ℝ) <
      (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) ∧
    (ShannonC7.c7_portfolio_num : ℝ) / (ShannonC7.c7_portfolio_den : ℝ) <
      (ShannonC7.c7_lower_num_m1 : ℝ) / (ShannonC7.c7_lower_den_m1 : ℝ) :=
  ShannonC7.c7_lower_hierarchy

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

-- 4. Axiom audits for Main.lean and ComplementLower exports
#print axioms ShannonC7.c7_shannonCapacity_sandwich
#print axioms ShannonC7.c7_lower_hierarchy
#print axioms ShannonC7.c7_compl_sandwich
#print axioms ShannonC7.c7_compl_sandwich_gt_bh
#print axioms ShannonC7.c7_pow4_sandwich
#print axioms ShannonC7.c7_pow5_sandwich
#print axioms ShannonC7.alpha_c7_compl_pow5_ge_35
#print axioms ShannonC7.c7_compl_lower_35
#print axioms ShannonC7.c7_compl_lower_frontier
#print axioms ShannonC7.c7_compl_lower_gt_bh
#print axioms ShannonC7.c7_compl_lower_gt_35

end ShannonC7.Tests

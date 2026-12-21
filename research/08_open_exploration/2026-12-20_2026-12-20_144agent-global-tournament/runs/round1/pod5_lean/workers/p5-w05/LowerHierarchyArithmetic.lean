import Mathlib.Data.Rat.Defs
import Mathlib.Tactic.NormNum

/-!
# Exact rational arithmetic for the `Θ(C₇)` lower-bound hierarchy

Standalone, Mathlib-only, pure-kernel arithmetic mirroring the 14 rational lower
bounds in `ShannonC7.Main` (`c7_lower_hierarchy` through `c7_lower_hierarchy_w26`)
and the complement-`C₇` `c7_compl_lower_s20` comparisons.

Every lower-bound value has denominator `10^15`. All strict inequalities are
stated over `ℚ` and proved by `norm_num`/`decide` alone. No `sorry`, `admit`,
custom axiom, `native_decide`, or `partial`.
-/

namespace LowerHierarchyArithmetic

/-! ## Numerators and denominators (verbatim from the read-only `ShannonC7` modules) -/

def c7_lower_num : ℕ := 3258822357711717
def c7_lower_den : ℕ := 1000000000000000

def c7_portfolio_num : ℕ := 3258827798879807
def c7_portfolio_den : ℕ := 1000000000000000

def c7_lower_num_m1 : ℕ := 3258835618853760
def c7_lower_den_m1 : ℕ := 1000000000000000

def c7_lower_num_parity_peak : ℕ := 3258838085571675
def c7_lower_den_parity_peak : ℕ := 1000000000000000

def c7_lower_num_w2b : ℕ := 3258838151461088
def c7_lower_den_w2b : ℕ := 1000000000000000

def c7_lower_num_s3b : ℕ := 3258838602444507
def c7_lower_den_s3b : ℕ := 1000000000000000

def c7_lower_num_w18 : ℕ := 3258838605574037
def c7_lower_den_w18 : ℕ := 1000000000000000

def c7_lower_num_w20 : ℕ := 3258838605588745
def c7_lower_den_w20 : ℕ := 1000000000000000

def c7_lower_num_w21 : ℕ := 3258838752429883
def c7_lower_den_w21 : ℕ := 1000000000000000

def c7_lower_num_w22 : ℕ := 3258838754499826
def c7_lower_den_w22 : ℕ := 1000000000000000

def c7_lower_num_w23 : ℕ := 3258838754551849
def c7_lower_den_w23 : ℕ := 1000000000000000

def c7_lower_num_w24 : ℕ := 3258839177505738
def c7_lower_den_w24 : ℕ := 1000000000000000

def c7_lower_num_w25 : ℕ := 3258839180620259
def c7_lower_den_w25 : ℕ := 1000000000000000

def c7_lower_num_w26 : ℕ := 3258840066218353
def c7_lower_den_w26 : ℕ := 1000000000000000

def c7_compl_lower_num : ℕ := 2036699207167477
def c7_compl_lower_den : ℕ := 1000000000000000

def c7_compl_lower_num_s20 : ℕ := 2056599295491104
def c7_compl_lower_den_s20 : ℕ := 1000000000000000

/-! ## Exact rational values -/

def frontierQ : ℚ := (c7_lower_num : ℚ) / (c7_lower_den : ℚ)
def portfolioQ : ℚ := (c7_portfolio_num : ℚ) / (c7_portfolio_den : ℚ)
def tandonQ : ℚ := (c7_lower_num_m1 : ℚ) / (c7_lower_den_m1 : ℚ)
def parityPeakQ : ℚ := (c7_lower_num_parity_peak : ℚ) / (c7_lower_den_parity_peak : ℚ)
def w2bQ : ℚ := (c7_lower_num_w2b : ℚ) / (c7_lower_den_w2b : ℚ)
def s3bQ : ℚ := (c7_lower_num_s3b : ℚ) / (c7_lower_den_s3b : ℚ)
def w18Q : ℚ := (c7_lower_num_w18 : ℚ) / (c7_lower_den_w18 : ℚ)
def w20Q : ℚ := (c7_lower_num_w20 : ℚ) / (c7_lower_den_w20 : ℚ)
def w21Q : ℚ := (c7_lower_num_w21 : ℚ) / (c7_lower_den_w21 : ℚ)
def w22Q : ℚ := (c7_lower_num_w22 : ℚ) / (c7_lower_den_w22 : ℚ)
def w23Q : ℚ := (c7_lower_num_w23 : ℚ) / (c7_lower_den_w23 : ℚ)
def w24Q : ℚ := (c7_lower_num_w24 : ℚ) / (c7_lower_den_w24 : ℚ)
def w25Q : ℚ := (c7_lower_num_w25 : ℚ) / (c7_lower_den_w25 : ℚ)
def w26Q : ℚ := (c7_lower_num_w26 : ℚ) / (c7_lower_den_w26 : ℚ)

def complFrontierQ : ℚ := (c7_compl_lower_num : ℚ) / (c7_compl_lower_den : ℚ)
def complS20Q : ℚ := (c7_compl_lower_num_s20 : ℚ) / (c7_compl_lower_den_s20 : ℚ)

/-! ## Denominator normalization -/

theorem all_den_eq_ten_pow_fifteen :
    c7_lower_den = 10 ^ 15 ∧ c7_portfolio_den = 10 ^ 15 ∧
    c7_lower_den_m1 = 10 ^ 15 ∧ c7_lower_den_parity_peak = 10 ^ 15 ∧
    c7_lower_den_w2b = 10 ^ 15 ∧ c7_lower_den_s3b = 10 ^ 15 ∧
    c7_lower_den_w18 = 10 ^ 15 ∧ c7_lower_den_w20 = 10 ^ 15 ∧
    c7_lower_den_w21 = 10 ^ 15 ∧ c7_lower_den_w22 = 10 ^ 15 ∧
    c7_lower_den_w23 = 10 ^ 15 ∧ c7_lower_den_w24 = 10 ^ 15 ∧
    c7_lower_den_w25 = 10 ^ 15 ∧ c7_lower_den_w26 = 10 ^ 15 ∧
    c7_compl_lower_den = 10 ^ 15 ∧ c7_compl_lower_den_s20 = 10 ^ 15 := by
  decide

/-! ## Adjacent strict comparisons -/

theorem frontier_lt_portfolio : frontierQ < portfolioQ := by
  norm_num [frontierQ, portfolioQ, c7_lower_num, c7_lower_den,
    c7_portfolio_num, c7_portfolio_den]

theorem portfolio_lt_tandon : portfolioQ < tandonQ := by
  norm_num [portfolioQ, tandonQ, c7_portfolio_num, c7_portfolio_den,
    c7_lower_num_m1, c7_lower_den_m1]

theorem tandon_lt_parityPeak : tandonQ < parityPeakQ := by
  norm_num [tandonQ, parityPeakQ, c7_lower_num_m1, c7_lower_den_m1,
    c7_lower_num_parity_peak, c7_lower_den_parity_peak]

theorem parityPeak_lt_w2b : parityPeakQ < w2bQ := by
  norm_num [parityPeakQ, w2bQ, c7_lower_num_parity_peak, c7_lower_den_parity_peak,
    c7_lower_num_w2b, c7_lower_den_w2b]

theorem w2b_lt_s3b : w2bQ < s3bQ := by
  norm_num [w2bQ, s3bQ, c7_lower_num_w2b, c7_lower_den_w2b,
    c7_lower_num_s3b, c7_lower_den_s3b]

theorem s3b_lt_w18 : s3bQ < w18Q := by
  norm_num [s3bQ, w18Q, c7_lower_num_s3b, c7_lower_den_s3b,
    c7_lower_num_w18, c7_lower_den_w18]

theorem w18_lt_w20 : w18Q < w20Q := by
  norm_num [w18Q, w20Q, c7_lower_num_w18, c7_lower_den_w18,
    c7_lower_num_w20, c7_lower_den_w20]

theorem w20_lt_w21 : w20Q < w21Q := by
  norm_num [w20Q, w21Q, c7_lower_num_w20, c7_lower_den_w20,
    c7_lower_num_w21, c7_lower_den_w21]

theorem w21_lt_w22 : w21Q < w22Q := by
  norm_num [w21Q, w22Q, c7_lower_num_w21, c7_lower_den_w21,
    c7_lower_num_w22, c7_lower_den_w22]

theorem w22_lt_w23 : w22Q < w23Q := by
  norm_num [w22Q, w23Q, c7_lower_num_w22, c7_lower_den_w22,
    c7_lower_num_w23, c7_lower_den_w23]

theorem w23_lt_w24 : w23Q < w24Q := by
  norm_num [w23Q, w24Q, c7_lower_num_w23, c7_lower_den_w23,
    c7_lower_num_w24, c7_lower_den_w24]

theorem w24_lt_w25 : w24Q < w25Q := by
  norm_num [w24Q, w25Q, c7_lower_num_w24, c7_lower_den_w24,
    c7_lower_num_w25, c7_lower_den_w25]

theorem w25_lt_w26 : w25Q < w26Q := by
  norm_num [w25Q, w26Q, c7_lower_num_w25, c7_lower_den_w25,
    c7_lower_num_w26, c7_lower_den_w26]

/-! ## Full prefix hierarchy theorems mirroring `ShannonC7.Main` -/

theorem c7_lower_hierarchy :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon⟩

theorem c7_lower_hierarchy_extended :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak⟩

theorem c7_lower_hierarchy_w2b :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b⟩

theorem c7_lower_hierarchy_s3b :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b⟩

theorem c7_lower_hierarchy_w18 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18⟩

theorem c7_lower_hierarchy_w20 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q ∧ w18Q < w20Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18, w18_lt_w20⟩

theorem c7_lower_hierarchy_w21 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q ∧ w18Q < w20Q ∧
      w20Q < w21Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18, w18_lt_w20, w20_lt_w21⟩

theorem c7_lower_hierarchy_w22 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q ∧ w18Q < w20Q ∧
      w20Q < w21Q ∧ w21Q < w22Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18, w18_lt_w20, w20_lt_w21, w21_lt_w22⟩

theorem c7_lower_hierarchy_w23 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q ∧ w18Q < w20Q ∧
      w20Q < w21Q ∧ w21Q < w22Q ∧ w22Q < w23Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18, w18_lt_w20, w20_lt_w21, w21_lt_w22, w22_lt_w23⟩

theorem c7_lower_hierarchy_w24 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q ∧ w18Q < w20Q ∧
      w20Q < w21Q ∧ w21Q < w22Q ∧ w22Q < w23Q ∧ w23Q < w24Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18, w18_lt_w20, w20_lt_w21, w21_lt_w22, w22_lt_w23, w23_lt_w24⟩

theorem c7_lower_hierarchy_w25 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q ∧ w18Q < w20Q ∧
      w20Q < w21Q ∧ w21Q < w22Q ∧ w22Q < w23Q ∧ w23Q < w24Q ∧ w24Q < w25Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18, w18_lt_w20, w20_lt_w21, w21_lt_w22, w22_lt_w23, w23_lt_w24,
    w24_lt_w25⟩

theorem c7_lower_hierarchy_w26 :
    frontierQ < portfolioQ ∧ portfolioQ < tandonQ ∧ tandonQ < parityPeakQ ∧
      parityPeakQ < w2bQ ∧ w2bQ < s3bQ ∧ s3bQ < w18Q ∧ w18Q < w20Q ∧
      w20Q < w21Q ∧ w21Q < w22Q ∧ w22Q < w23Q ∧ w23Q < w24Q ∧ w24Q < w25Q ∧
      w25Q < w26Q :=
  ⟨frontier_lt_portfolio, portfolio_lt_tandon, tandon_lt_parityPeak, parityPeak_lt_w2b,
    w2b_lt_s3b, s3b_lt_w18, w18_lt_w20, w20_lt_w21, w21_lt_w22, w22_lt_w23, w23_lt_w24,
    w24_lt_w25, w25_lt_w26⟩

/-! ## `c7_compl_lower_s20` comparisons -/

theorem c7_compl_lower_s20_gt_baseline :
    complFrontierQ < complS20Q := by
  norm_num [complFrontierQ, complS20Q, c7_compl_lower_num, c7_compl_lower_den,
    c7_compl_lower_num_s20, c7_compl_lower_den_s20]

theorem c7_compl_lower_s20_gt_two : (2 : ℚ) < complS20Q := by
  norm_num [complS20Q, c7_compl_lower_num_s20, c7_compl_lower_den_s20]

theorem c7_compl_lower_s20_gt_205 :
    (205 : ℚ) / 100 < complS20Q := by
  norm_num [complS20Q, c7_compl_lower_num_s20, c7_compl_lower_den_s20]

theorem c7_compl_lower_s20_lt_206 :
    complS20Q < (206 : ℚ) / 100 := by
  norm_num [complS20Q, c7_compl_lower_num_s20, c7_compl_lower_den_s20]

theorem c7_compl_lower_s20_lt_c7_frontier :
    complS20Q < frontierQ := by
  norm_num [complS20Q, frontierQ, c7_compl_lower_num_s20, c7_compl_lower_den_s20,
    c7_lower_num, c7_lower_den]

/-- `17^(1/4) < c7_compl_lower_s20`, in exact rational fourth-power form. -/
theorem c7_compl_lower_s20_pow4_gt_17 :
    (17 : ℚ) < complS20Q ^ 4 := by
  norm_num [complS20Q, c7_compl_lower_num_s20, c7_compl_lower_den_s20]

/-- `35^(1/5) < c7_compl_lower_s20`, in exact rational fifth-power form. -/
theorem c7_compl_lower_s20_pow5_gt_35 :
    (35 : ℚ) < complS20Q ^ 5 := by
  norm_num [complS20Q, c7_compl_lower_num_s20, c7_compl_lower_den_s20]

#print axioms LowerHierarchyArithmetic.c7_lower_hierarchy_w26
#print axioms LowerHierarchyArithmetic.frontier_lt_portfolio
#print axioms LowerHierarchyArithmetic.c7_compl_lower_s20_gt_baseline
#print axioms LowerHierarchyArithmetic.c7_compl_lower_s20_pow4_gt_17
#print axioms LowerHierarchyArithmetic.c7_compl_lower_s20_pow5_gt_35

end LowerHierarchyArithmetic

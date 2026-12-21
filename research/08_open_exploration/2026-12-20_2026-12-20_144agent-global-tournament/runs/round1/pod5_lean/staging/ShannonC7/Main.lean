import ShannonC7.Defs
import ShannonC7.Fekete
import ShannonC7.CycleC7
import ShannonC7.Lovasz
import ShannonC7.LovaszC7
import ShannonC7.CubicBounds
import ShannonC7.Haemers
import ShannonC7.TrieVerifier
import ShannonC7.Decimal
import ShannonC7.SmallPowers
import ShannonC7.ValidTuple
import ShannonC7.HeteroLayered
import ShannonC7.FrontierLower
import ShannonC7.PortfolioLower
import ShannonC7.TandonLower
import ShannonC7.ParityPeakDataLower
import ShannonC7.ParityPeakLower
import ShannonC7.W2BLower
import ShannonC7.S3bJ45Lower
import ShannonC7.Wave18Lower
import ShannonC7.Wave20Lower
import ShannonC7.Wave21Lower
import ShannonC7.Wave22Lower
import ShannonC7.Wave23Lower
import ShannonC7.Wave24Lower
import ShannonC7.Wave25Lower
import ShannonC7.Wave26Lower
import ShannonC7.AlphaC7Cube
import ShannonC7.FinitePowerUpper
import ShannonC7.AlphaC7Quad
import ShannonC7.Pow6Lower
import ShannonC7.ComplementLower
import ShannonC7.StructuralBounds
import ShannonC7.SlicePotentialBarrier
import ShannonC7.MinrankLower
import ShannonC7.AsymptoticSpectrumProbe
import ShannonC7.Pow8Lower
import ShannonC7.Pow9Lower
import ShannonC7.Pow20Lower
import ShannonC7.NonPerronBarrier
import ShannonC7.ComplementDuality
import ShannonC7.HigherOrderPartitionRank
import ShannonC7.SheafAndSFTBarriers
import ShannonC7.ConicSubmultCollapse
import ShannonC7.Pow15to19Lower
import ShannonC7.ContinuousTorusAndCatalytic
import ShannonC7.UniversalSOSAndTensorBarriers
import ShannonC7.ConvexCornerAndQuad113Reduction
import ShannonC7.LinearPrimeCayley
import ShannonC7.Stage20Records
import ShannonC7.Stage21Records
import ShannonC7.Stage21C2Records

/-!
# Shannon Capacity of the 7-Cycle (`ShannonC7.Main`)

Canonical public entry point unifying the pure-kernel Lean 4 formalization of the Shannon
capacity of the 7-cycle `SimpleGraph.cycleGraph 7`:

- **Core & Fekete limit:** `shannonCapacity`, `strongPowPi`, `c7_shannonCapacity_tendsto`.
- **Exact small powers & finite-power records:** `alpha_c7_pow1` (`= 3`),
  `alpha_c7_pow2` (`= 10`), `alpha_c7_pow3` (`= 33`), `c7_pow4_sandwich`
  (`108 ≤ α(C₇^⊠4) ≤ 114` via `alpha_c7_pow4_ge` and `alpha_c7_pow4_le_114`),
  `c7_pow5_sandwich` (`367 ≤ α(C₇^⊠5) ≤ 399` via `alpha_c7_pow5_ge_367` and
  `alpha_c7_pow5_le_399`), baseline `alpha_c7_pow4_le_115` / `alpha_c7_pow5_le_401`,
  `c7_pow6_lower` (`≥ 1,109` via `Pow6Lower`), `c7_pow8_lower` (`≥ 12,119` via `Pow8Lower`;
  `c7_pow8_lower_s21` `≥ 12,143`), `c7_pow9_lower` (`≥ 39,652` via `Pow9Lower`;
  `c7_pow9_lower_s21` `≥ 39,676`; `c7_pow9_lower_s21c2` `≥ 39,684` via `Stage21C2Records`),
  `c7_pow10_lower` (`≥ 134,753` via `Pow20Lower`),
  `c7_pow18_lower_s21c2` (`≥ 1,643,048,719`), `c7_pow19_lower_s21c2` (`≥ 5,359,696,580`),
  and `c7_pow20_lower` (`≥ 18,184,254,657` via `Pow20Lower`).
- **Upper bounds, obstructions & structural theorems:** `lovaszThetaC7`, `c7_upper_lovasz`,
  `c7_upper_rational` (`< 3317667207395 / 10^12`), `c7_lovasz_unattainable` (Galois cubic
  unattainability), `shannonCapacity_le_haemers_rank`, `haemers_minrank_c7_ge_four`,
  `NonPerronBarrier` (`lovaszThetaC7_pow_not_perron`, `lovaszThetaC7_not_perron`,
  `no_int_matrix_dominant_eigenvalue_lovaszThetaC7_pow`), `ComplementDuality`
  (`complement_duality_bottleneck`, `no_functional_le_lovaszC7Compl_beats_c7`,
  `no_functional_le_lovasz_beats_c7`), `MinrankLower` (`haemers_minrank_c7_pow2_ge_twelve`,
  `haemers_c7_pow2_exceeds_lovasz`, `haemers_minrank_c7_pow3_ge_thirtyfive` over every field `F`),
  `HigherOrderPartitionRank` (`cliqueTensor_partitionRank_ge_minrank_algClosure`,
  `cliqueTensor_sliceRank_ge_minrank_algClosure`, `c7_cliqueTensor_partitionRank_ge_four`,
  `c7_pow2_cliqueTensor_partitionRank_ge_twelve`, `c7_pow3_cliqueTensor_partitionRank_ge_thirtyfive`),
  `SheafAndSFTBarriers` (`sheaf_block_psd_lovasz_collapse`, `octonion_nonassoc_witness`,
  `octonion_I3_in_O2_exact`, `sft_two_state_perron_le_indepWeight`,
  `sft_two_state_min_row_sum_le_indepWeight`, `sft_two_state_charpoly_abs_le_indepWeight`),
  `ConicSubmultCollapse` (`tensor_closed_copositive_collapse`, `conic_family_collapse_c7_ge_lovasz`,
  `tensor_power_copositive_iff`, `c7_fitting_all_tensor_powers_copositive_ge_lovasz`,
  `asymmetric_tensor_power_copositive_collapse`,
  `c7_asymmetric_fitting_all_tensor_powers_copositive_ge_lovasz`,
  `a3_psd_plus_nn_copositive`, `a3_kronecker_not_copositive`),
  `SlicePotentialBarrier` (`slicePotential_barrier`, `c7_slicePotential_barrier`,
  `c7_slicePotential_barrier_pow1..3`), `AsymptoticSpectrumProbe` (`lovaszTheta_lexIndepBlowup`,
  `projRank_ge_lovaszTheta`, `projRank_c7_ge_seven_halves`, `c7_pow_schrijverTheta_eq`,
  `vrana_vt_simplex_collapse`), and `StructuralBounds` (`oddCycle_pow2_indepNum`,
  `c7_upper_fracCliqueCover`, `c7_compl_upper_fracCliqueCover`, `lovaszThetaC7_mul_compl`,
  `c7_shannonCapacity_mul_compl_le`, `c7_prod_compl_shannonCapacity_ge_seven`,
  `gilbert32_schrijver_fails_submult`, `haemers27_haemers_beats_lovasz`, `schlafli27_exact`,
  `haemers27_schlafli27_gate_g3`, `fracHaemers_c7`, `lovaszThetaC7_lt_fracHaemers_c7`).
- **SOS & tensor barriers:** `UniversalSOSAndTensorBarriers`
  (`submult_bound_c7_pow2_gt_tier1`, `submult_bound_c7_pow_ge_shannonCapacity_pow`,
  `tier1a_c7_pow4_exact_collapse`, `tier1a_c7_pow_4q_exact_collapse`,
  `no_low_degree_clique_tensor`, `cwTensor_hasSliceRankLe_three`,
  `c7_no_cwTensor_restriction`, `c7_pow2_no_cwTensor_restriction`,
  `c7_pow3_no_cwTensor_restriction`), and `ConvexCornerAndQuad113Reduction`
  (`shiftAvg_mem`, `polarCorner_uniform_mul_le`, `vrana_convex_interp_uniform_ge`,
  `vrana_log_interp_uniform_ge`, `below_lovasz_forces_complement_gt`,
  `deficit3_two_consecutive_33`, `alpha_c7_pow5_le_395_of_pow4_le_113`).
- **Frontier lower-bound hierarchy (pure kernel):**
  - `shannon_capacity_c7_lower_w26` (`Wave26Lower`, `d = 340`, `S₃b(R40_w26, R75_w26, R55_w26)` with `Vec4` `s2aProd` chains and asymmetric `inp20_s1_w26`, ZERO new trie/`Vec16` tables):
    `c7_lower_num_w26 = 3258840066218353`,
    `c7_lower_den_w26 = 1000000000000000`, `c7_shannonCapacity_sandwich`
  - `shannon_capacity_c7_lower_w25` (`Wave25Lower`, `d = 330`, `R45L_w24` + cross-slot swapped `J45_w25` `(w.1, w.2.2.σ, w.2.1.σ)` `(T₁₅_444, T₁₅_444, T₁₅_5532_swap)`):
    `c7_lower_num_w25 = 3258839180620259`,
    `c7_lower_den_w25 = 1000000000000000`
  - `shannon_capacity_c7_lower_w24` (`Wave24Lower`, `d = 330`, `R20L_w24 -> R30L_w24 -> R45L_w24` tower with `J20_w24` `T₄⁴`, `J30_w24` `T₄⁶`, `J45_w24` `(T₁₅_444, T₁₅_444, T₁₅_5532_swap)`):
    `c7_lower_num_w24 = 3258839177505738`,
    `c7_lower_den_w24 = 1000000000000000`
  - `shannon_capacity_c7_lower_w23` (`Wave23Lower`, `d = 330`, `R₁₀ᴬ × R₁₀ᴬ × R₁₀ᴬ.σ` `[T₄⁴, T₅²_swap]` on `J₃₀` + `J₄₅` `(T₁₅_444, T₁₅_5532_swap²)`):
    `c7_lower_num_w23 = 3258838754551849`,
    `c7_lower_den_w23 = 1000000000000000`
  - `shannon_capacity_c7_lower_w22` (`Wave22Lower`, `d = 330`, `J30_w21` + Slot-2 `10D` swap `T10_swap_T5_pi_iso` on `J45` `C₂₁`):
    `c7_lower_num_w22 = 3258838754499826`,
    `c7_lower_den_w22 = 1000000000000000`
  - `shannon_capacity_c7_lower_w21` (`Wave21Lower`, `d = 330`, cross-block `C₂₁(R10A, R10.sigma, R10A.sigma)` aligned across `R30L_w2b` via `[T₄, T₄, T₄, T₅, T₅, T₅]` + `J45_w18`):
    `c7_lower_num_w21 = 3258838752429883`,
    `c7_lower_den_w21 = 1000000000000000`
  - `shannon_capacity_c7_lower_w20` (`Wave20Lower`, `d = 330`, `J30_w20` (`L=(T₄,T₄,T₃₂), R=(T₅,T₅,T₃₂)`) + `J45_w18`):
    `c7_lower_num_w20 = 3258838605588745`,
    `c7_lower_den_w20 = 1000000000000000`
  - `shannon_capacity_c7_lower_w18` (`Wave18Lower`, `d = 330`, `C21List` + `U₀=(T₄,T₄,T₄), U₁=U₂=(T₅,T₅,T₃₂)`):
    `c7_lower_num_w18 = 3258838605574037`,
    `c7_lower_den_w18 = 1000000000000000`
  - `shannon_capacity_c7_lower_s3b` (`S3bJ45Lower`, `d = 330`, `C21List` + `S3b` + `C2`):
    `c7_lower_num_s3b = 3258838602444507`,
    `c7_lower_den_s3b = 1000000000000000`
  - `shannon_capacity_c7_lower_w2b` (`W2BLower`, `d = 660`, `J₁₀^{W2B}` + `J₁₅^{W2B}` `Γ₁₅³`):
    `c7_lower_num_w2b = 3258838151461088`,
    `c7_lower_den_w2b = 1000000000000000`
  - `shannon_capacity_c7_lower_parity_peak` (`ParityPeakLower`, `d = 660`, `J₁₀^{++}`, uniform `T₅`):
    `c7_lower_num_parity_peak = 3258838085571675`,
    `c7_lower_den_parity_peak = 1000000000000000`
  - `c7_lower_m1` (`TandonLower`, `d = 620`): `c7_lower_num_m1 = 3258835618853760`,
    `c7_lower_den_m1 = 1000000000000000`
  - `c7_lower_portfolio` (`PortfolioLower`, `d = 220`): `c7_portfolio_num = 3258827798879807`
  - `c7_lower_frontier` (`FrontierLower`, `d = 220`): `c7_lower_num = 3258822357711717`
  - Strict hierarchy theorems `c7_lower_hierarchy`, `c7_lower_hierarchy_extended`,
    `c7_lower_hierarchy_w2b`, `c7_lower_hierarchy_s3b`, `c7_lower_hierarchy_w18`,
    `c7_lower_hierarchy_w20`, `c7_lower_hierarchy_w21`, `c7_lower_hierarchy_w22`,
    `c7_lower_hierarchy_w23`, `c7_lower_hierarchy_w24`, and `c7_lower_hierarchy_w25`.
- **Complement & odd-cycle generalizations:** `c7_compl_lower_frontier` (`d = 140`,
  `c7_compl_lower_num = 2036699207167477 / 10^15`), `c7_compl_lower_gt_bh`,
  `alpha_c7_compl_pow5_ge_35`, `c7_compl_lower_35`, `c7_compl_sandwich`,
  `c7_compl_sandwich_gt_bh`, `c5_shannonCapacity_eq_sqrt_five`, `oddCycle_upper_lovasz`.
- **Linear prime-Cayley Shannon capacity (`LinearPrimeCayley`, Theorems G13, G15 & Cor G15b):**
  `subspace_vanishing_degree_bound`, `primeCayley_linearIndepNum_le`,
  `primeCayley_linearShannonCapacity_le`, `primeCayley_linearShannonCapacity_mul_compl_le`,
  `primeCycleCompl_linearIndepNum_eq`, `primeCycleCompl_linearShannonCapacity_eq`,
  `c7_compl_linearIndepNum_eq`, `c7_compl_linearShannonCapacity_eq`,
  `c7_compl_linear_strict_gap`, `c5_linearShannonCapacity_eq_sqrt_five`,
  `primeCayley_linear_lt_alpha`, `primeCycleCompl_linear_lt_alpha`,
  `cor_g15b_c7_compl`, `cor_g15b_c11_compl`, `cor_g15b_G19_7`.
- **Open-problem propositions:** `OpenQuestion_StrictGap`, `OpenQuestion_ExactValue`.

All theorems verify in the pure Lean 4 kernel with axioms strictly within
`{propext, Classical.choice, Quot.sound}` (zero `sorry`, zero `native_decide`, zero `partial`).
-/

namespace ShannonC7

/-! ## 1. Fekete Limit for `C₇` -/

/-- Fekete limit theorem specialized to Mathlib's `SimpleGraph.cycleGraph 7`. -/
theorem c7_shannonCapacity_tendsto :
    Filter.Tendsto
      (fun d : ℕ => ((strongPowPi (SimpleGraph.cycleGraph 7) d).indepNum : ℝ) ^ (1 / (d : ℝ)))
      Filter.atTop (nhds (shannonCapacity (SimpleGraph.cycleGraph 7))) :=
  shannonCapacity_tendsto (SimpleGraph.cycleGraph 7)

/-! ## 2. Canonical Sandwiches & Hierarchies for `C₇` and `C₇ᶜ` -/

/-- Canonical pure-kernel sandwich for `Θ(C₇)` (`d = 340`, `Wave26Lower` `S₃b(R40_w26, R75_w26, R55_w26)` with `Vec4` `s2aProd` chains and asymmetric `inp20_s1_w26`):
`3258840066218353 / 10^15 ≤ shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7`. -/
theorem c7_shannonCapacity_sandwich :
    (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7) ∧
    shannonCapacity (SimpleGraph.cycleGraph 7) ≤ lovaszThetaC7 :=
  ⟨shannon_capacity_c7_lower_w26, c7_upper_lovasz⟩

/-- Strict lower-bound progression across our pure-kernel modules:
`FrontierLower (d=220) < PortfolioLower (d=220) < TandonLower (d=620)`. -/
theorem c7_lower_hierarchy :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio⟩

/-- Extended strict lower-bound progression across our pure-kernel modules:
`FrontierLower (d=220) < PortfolioLower (d=220) < TandonLower (d=620) < ParityPeakLower (d=660)`. -/
theorem c7_lower_hierarchy_extended :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio, c7_lower_parity_peak_gt_m1⟩

/-- Full W2-B strict lower-bound progression across our pure-kernel modules:
`FrontierLower (d=220) < PortfolioLower (d=220) < TandonLower (d=620) < ParityPeakLower (d=660) < W2BLower (d=660)`. -/
theorem c7_lower_hierarchy_w2b :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak⟩

/-- Full S3b + C21 strict lower-bound progression across our pure-kernel modules:
`FrontierLower (d=220) < PortfolioLower (d=220) < TandonLower (d=620) < ParityPeakLower (d=660) < W2BLower (d=660) < S3bJ45Lower (d=330)`. -/
theorem c7_lower_hierarchy_s3b :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b⟩

/-- Full Wave 18 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower`. -/
theorem c7_lower_hierarchy_w18 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b⟩

/-- Full Wave 20 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower < Wave20Lower`. -/
theorem c7_lower_hierarchy_w20 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ∧
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b, c7_lower_w20_gt_w18⟩

/-- Full Wave 21 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower < Wave20Lower < Wave21Lower`. -/
theorem c7_lower_hierarchy_w21 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ∧
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) ∧
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) <
      (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b, c7_lower_w20_gt_w18, c7_lower_w21_gt_w20⟩

/-- Full Wave 22 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower < Wave20Lower < Wave21Lower < Wave22Lower`. -/
theorem c7_lower_hierarchy_w22 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ∧
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) ∧
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) <
      (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) ∧
    (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) <
      (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b, c7_lower_w20_gt_w18, c7_lower_w21_gt_w20, c7_lower_w22_gt_w21⟩

/-- Full Wave 23 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower < Wave20Lower < Wave21Lower < Wave22Lower < Wave23Lower`. -/
theorem c7_lower_hierarchy_w23 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ∧
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) ∧
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) <
      (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) ∧
    (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) <
      (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) ∧
    (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) <
      (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b, c7_lower_w20_gt_w18, c7_lower_w21_gt_w20, c7_lower_w22_gt_w21,
    c7_lower_w23_gt_w22⟩

/-- Full Wave 24 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower < Wave20Lower < Wave21Lower < Wave22Lower < Wave23Lower < Wave24Lower`. -/
theorem c7_lower_hierarchy_w24 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ∧
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) ∧
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) <
      (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) ∧
    (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) <
      (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) ∧
    (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) <
      (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) ∧
    (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) <
      (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b, c7_lower_w20_gt_w18, c7_lower_w21_gt_w20, c7_lower_w22_gt_w21,
    c7_lower_w23_gt_w22, c7_lower_w24_gt_w23⟩

/-- Full Wave 25 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower < Wave20Lower < Wave21Lower < Wave22Lower < Wave23Lower < Wave24Lower < Wave25Lower`. -/
theorem c7_lower_hierarchy_w25 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ∧
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) ∧
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) <
      (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) ∧
    (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) <
      (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) ∧
    (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) <
      (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) ∧
    (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) <
      (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) ∧
    (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) <
      (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b, c7_lower_w20_gt_w18, c7_lower_w21_gt_w20, c7_lower_w22_gt_w21,
    c7_lower_w23_gt_w22, c7_lower_w24_gt_w23, c7_lower_w25_gt_w24⟩

/-- Full Wave 26 strict lower-bound progression across our pure-kernel modules:
`FrontierLower < PortfolioLower < TandonLower < ParityPeakLower < W2BLower < S3bJ45Lower < Wave18Lower < Wave20Lower < Wave21Lower < Wave22Lower < Wave23Lower < Wave24Lower < Wave25Lower < Wave26Lower`. -/
theorem c7_lower_hierarchy_w26 :
    (c7_lower_num : ℝ) / (c7_lower_den : ℝ) <
      (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) ∧
    (c7_portfolio_num : ℝ) / (c7_portfolio_den : ℝ) <
      (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) ∧
    (c7_lower_num_m1 : ℝ) / (c7_lower_den_m1 : ℝ) <
      (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) ∧
    (c7_lower_num_parity_peak : ℝ) / (c7_lower_den_parity_peak : ℝ) <
      (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) ∧
    (c7_lower_num_w2b : ℝ) / (c7_lower_den_w2b : ℝ) <
      (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) ∧
    (c7_lower_num_s3b : ℝ) / (c7_lower_den_s3b : ℝ) <
      (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) ∧
    (c7_lower_num_w18 : ℝ) / (c7_lower_den_w18 : ℝ) <
      (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) ∧
    (c7_lower_num_w20 : ℝ) / (c7_lower_den_w20 : ℝ) <
      (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) ∧
    (c7_lower_num_w21 : ℝ) / (c7_lower_den_w21 : ℝ) <
      (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) ∧
    (c7_lower_num_w22 : ℝ) / (c7_lower_den_w22 : ℝ) <
      (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) ∧
    (c7_lower_num_w23 : ℝ) / (c7_lower_den_w23 : ℝ) <
      (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) ∧
    (c7_lower_num_w24 : ℝ) / (c7_lower_den_w24 : ℝ) <
      (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) ∧
    (c7_lower_num_w25 : ℝ) / (c7_lower_den_w25 : ℝ) <
      (c7_lower_num_w26 : ℝ) / (c7_lower_den_w26 : ℝ) :=
  ⟨c7_lower_portfolio_gt_frontier, c7_lower_m1_gt_portfolio,
    c7_lower_parity_peak_gt_m1, c7_lower_w2b_gt_parity_peak, c7_lower_s3b_gt_w2b,
    c7_lower_w18_gt_s3b, c7_lower_w20_gt_w18, c7_lower_w21_gt_w20, c7_lower_w22_gt_w21,
    c7_lower_w23_gt_w22, c7_lower_w24_gt_w23, c7_lower_w25_gt_w24, c7_lower_w26_gt_w25⟩

/-- Canonical pure-kernel sandwich for the complement `C₇ᶜ` (`d = 140` `PartGadget` record):
`2036699207167477 / 10^15 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (cos (π / 7))⁻¹`. -/
theorem c7_compl_sandwich :
    (c7_compl_lower_num : ℝ) / (c7_compl_lower_den : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧
    shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹ :=
  ⟨c7_compl_lower_frontier, c7_compl_upper_lovasz⟩

/-- Complement sandwich strictly surpassing the Bohman–Holzman `17^(1/4)` benchmark:
`17^(1/4) < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (cos (π / 7))⁻¹`. -/
theorem c7_compl_sandwich_gt_bh :
    (17 : ℝ) ^ (1 / 4 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧
    shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹ :=
  ⟨c7_compl_lower_gt_bh, c7_compl_upper_lovasz⟩

/-- Pure-kernel 4th-power sandwich: `108 ≤ α(C₇^⊠4) ≤ 114`. -/
theorem c7_pow4_sandwich :
    108 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ∧
    (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 :=
  ⟨alpha_c7_pow4_ge, alpha_c7_pow4_le_114⟩

/-- Pure-kernel 5th-power sandwich: `367 ≤ α(C₇^⊠5) ≤ 399`. -/
theorem c7_pow5_sandwich :
    367 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ∧
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 :=
  ⟨alpha_c7_pow5_ge_367, alpha_c7_pow5_le_399⟩

/-- Pure-kernel 6th-power lower bound: `1109 ≤ α(C₇^⊠6)`. -/
theorem c7_pow6_lower :
    1109 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 6).indepNum :=
  alpha_c7_pow6_ge_1109

/-- Pure-kernel 8th-power lower bound: `12,119 ≤ α(C₇^⊠8)`. -/
theorem c7_pow8_lower :
    12119 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 8).indepNum :=
  alpha_c7_pow8_ge_12119

/-- Pure-kernel 9th-power lower bound: `39,652 ≤ α(C₇^⊠9)`. -/
theorem c7_pow9_lower :
    39652 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum :=
  alpha_c7_pow9_ge_39652

/-- Stage 21 upgraded pure-kernel 8th-power lower bound (`+24` over `Pow8Lower`):
`12,143 ≤ α(C₇^⊠8)`. -/
theorem c7_pow8_lower_s21 :
    12143 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 8).indepNum :=
  Stage21Records.alpha_c7_pow8_ge_12143

/-- Stage 21 upgraded pure-kernel 9th-power lower bound (`+24` over `Pow9Lower`):
`39,676 ≤ α(C₇^⊠9)`. -/
theorem c7_pow9_lower_s21 :
    39676 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum :=
  Stage21Records.alpha_c7_pow9_ge_39676

/-- Stage 21 Cycle 2 upgraded pure-kernel 9th-power lower bound (`+8` over `Stage21Records`, `+32` over `Pow9Lower`):
`39,684 ≤ α(C₇^⊠9)`. -/
theorem c7_pow9_lower_s21c2 :
    39684 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 9).indepNum :=
  Stage21C2Records.alpha_c7_pow9_ge_39684

/-- Pure-kernel 10th-power lower bound: `134,753 ≤ α(C₇^⊠10)`. -/
theorem c7_pow10_lower :
    134753 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 10).indepNum :=
  alpha_c7_pow10_ge_134753

/-- Pure-kernel 15th-power lower bound: `49,496,279 ≤ α(C₇^⊠15)`. -/
theorem c7_pow15_lower :
    49496279 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 15).indepNum :=
  alpha_c7_pow15_ge_49496279

/-- Pure-kernel 16th-power lower bound: `150,928,469 ≤ α(C₇^⊠16)`. -/
theorem c7_pow16_lower :
    150928469 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 16).indepNum :=
  alpha_c7_pow16_ge_150928469

/-- Pure-kernel 17th-power lower bound: `499,837,158 ≤ α(C₇^⊠17)`. -/
theorem c7_pow17_lower :
    499837158 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 17).indepNum :=
  alpha_c7_pow17_ge_499837158

/-- Pure-kernel 18th-power lower bound: `1,638,223,423 ≤ α(C₇^⊠18)`. -/
theorem c7_pow18_lower :
    1638223423 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 18).indepNum :=
  alpha_c7_pow18_ge_1638223423

/-- Stage 21 Cycle 2 upgraded pure-kernel 18th-power lower bound (`+4,825,296` over `Pow15to19Lower`):
`1,643,048,719 ≤ α(C₇^⊠18)`. -/
theorem c7_pow18_lower_s21c2 :
    1643048719 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 18).indepNum :=
  Stage21C2Records.alpha_c7_pow18_ge_1643048719

/-- Pure-kernel 19th-power lower bound: `5,352,795,852 ≤ α(C₇^⊠19)`. -/
theorem c7_pow19_lower :
    5352795852 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 19).indepNum :=
  alpha_c7_pow19_ge_5352795852

/-- Stage 21 Cycle 2 upgraded pure-kernel 19th-power lower bound (`+6,900,728` over `Pow15to19Lower`):
`5,359,696,580 ≤ α(C₇^⊠19)`. -/
theorem c7_pow19_lower_s21c2 :
    5359696580 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 19).indepNum :=
  Stage21C2Records.alpha_c7_pow19_ge_5359696580

/-- Pure-kernel 20th-power lower bound: `18,184,254,657 ≤ α(C₇^⊠20)`. -/
theorem c7_pow20_lower :
    18184254657 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum :=
  alpha_c7_pow20_ge_18184254657

/-- Upgraded pure-kernel Wave 26 20th-power lower bound (`C21(R10A, baseR5, baseR5)`):
`18,184,849,857 ≤ α(C₇^⊠20)`. -/
theorem c7_pow20_lower_w26 :
    18184849857 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 20).indepNum :=
  alpha_c7_pow20_ge_18184849857

/-- Pure-kernel catalytic strong-product separation: `23 ≤ α(C₇^⊠2 ⊠ C₅)`. -/
theorem c7_pow2_prod_c5_lower :
    23 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 2) ⊠ SimpleGraph.cycleGraph 5).indepNum :=
  alpha_c7_pow2_prod_c5_ge_23

/-- Stage 20 upgraded complement sandwich:
`2056599295491104 / 10^15 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (cos (π / 7))⁻¹`. -/
theorem c7_compl_sandwich_s20 :
    (c7_compl_lower_num_s20 : ℝ) / (c7_compl_lower_den_s20 : ℝ) ≤
      shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ∧
    shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ ≤ 1 + (Real.cos (Real.pi / 7))⁻¹ :=
  ⟨c7_compl_lower_s20, c7_compl_upper_lovasz⟩

/-- Strict complement capacity improvement over `ComplementLower.lean`:
`2036699207167477 / 10^15 < 2056599295491104 / 10^15`. -/
theorem c7_compl_lower_s20_strict_improvement :
    (c7_compl_lower_num : ℝ) / (c7_compl_lower_den : ℝ) <
      (c7_compl_lower_num_s20 : ℝ) / (c7_compl_lower_den_s20 : ℝ) :=
  c7_compl_lower_s20_gt_baseline

/-- Pure-kernel 3rd-power catalytic strong-product record (`Stage20Records`): `74 ≤ α(C₇^⊠3 ⊠ C₅)`. -/
theorem c7_pow3_prod_c5_lower :
    74 ≤ ((strongPowPi (SimpleGraph.cycleGraph 7) 3) ⊠ SimpleGraph.cycleGraph 5).indepNum :=
  alpha_c7_pow3_prod_c5_ge_74

/-- Pure-kernel 4th-power catalytic strong-product record (`Stage20Records`): `236 ≤ α(C₅ ⊠ C₇^⊠4)`. -/
theorem c5_prod_c7_pow4_lower :
    236 ≤ (SimpleGraph.cycleGraph 5 ⊠ strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum :=
  alpha_c5_prod_c7_pow4_ge_236

/-- Pure-kernel linear-vs-nonlinear Shannon capacity separation on `C₇ᶜ` (Theorem G13 + `ComplementLower`):
`Θ_lin(C₇ᶜ) = 7^(1/3) < Θ(C₇ᶜ) = Θ((SimpleGraph.cycleGraph 7)ᶜ)`. -/
theorem c7_compl_linear_vs_nonlinear_gap :
    linearShannonCapacity C7ᶜ = (7 : ℝ) ^ ((1 : ℝ) / 3) ∧
    linearShannonCapacity C7ᶜ < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ := by
  rw [← shannonCapacity_congr (isoCompl c7IsoCycleGraph)]
  exact c7_compl_linear_strict_gap

/-! ## 3. Formal Open-Problem Statements -/

/-- Open question (70 years since Shannon 1956): is `Θ(C₇)` strictly smaller than `ϑ(C₇)`? -/
def OpenQuestion_StrictGap : Prop :=
  shannonCapacity (SimpleGraph.cycleGraph 7) < lovaszThetaC7

/-- Open question: determining the exact real value of `Θ(C₇)`. -/
def OpenQuestion_ExactValue : Prop :=
  ∃ c : ℝ, shannonCapacity (SimpleGraph.cycleGraph 7) = c

end ShannonC7
